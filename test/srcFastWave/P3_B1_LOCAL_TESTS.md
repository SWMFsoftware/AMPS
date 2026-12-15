# Local P3 B1 accuracy and field-space tests

These body-free numerical experiments implement the local cards in the
[bounded AMR proposal](../../src/pic/ecsim/P3_BOUNDED_AMR_REVIEW_PROPOSAL.md).
The AMPS C++ program exports its production corner constraints and
cell-average curl. Python reconstructs the element forms and advances
the candidate field spaces in Gaussian NORM with (c=1), Cartesian
coordinates and fixed walls in the box frame. No observations or random
particle loading enter the experiment.

| Card | Configuration and independent reference | Acceptance and controls |
|---|---|---|
| B1.0 | Compile `nodal_preconditioner_check.cpp` as C++17. Reproduce the archived PEC, prescribed-path and electrostatic resolution results. | The three output files must match on the recorded numerical environment. |
| B1.1 | Box ([-16,16]^3), coarse widths 4, 2 and 1, uniform and three patch locations. Solve the Q1 electrostatic problem for both signs of all four manufactured potentials. Compare actual gathered force with the analytic continuum derivative. A separate element assembly uses tensor moments for the stiffness and manufactured load. | Every global and fixed interface-band RMS and peak factor on the last halving must reach 1.5 after allowances. Compare free residual, affine gather and wall reaction against (10^{-11}). Inject layer, derivative-scale, transpose and band faults. |
| B1.2 | Both widths 8 and 4, both signs and directions. Trace fixed charges through faces, edges and corners. Use radial probes near radius 4 and prescribed points on both walls. Compare with exact tensor stiffness, potential differences for an independent witness, and a matching uniform-fine chart. | Force and integrated self-work must agree with the discrete potential reference at (10^{-11}). A reported uniform-fine difference is an accuracy diagnostic. |
| B1.3 | Both widths, both timesteps and both signs. One prescribed path-current impulse followed by eight quiet steps. Compare curl-range, divergence-constrained and pinned representations against the exact endpoint charge and independently integrated field equations at each step. | Original rows, field midpoint and work must meet (10^{-11}). The pinned reference must miss full charge while satisfying its restricted equation. |
| B1.4 | Drive Maxwell for one period of 64 at (Delta t=1/8,1/16). Rotate the prescribed polynomial vector potential and its asymmetric factor independently. Use the analytic solenoidal current integrated in time, exact polynomial moments for the initial field and exact magnetic leaf averages. | At least 1.5 reduction in both time-integrated error norms and the best-fit electric error on halving (h_c). Compare the Schur recurrence with the independently quadrature-assembled midpoint equations, check Gauss and work, and reject excess slow modes relative to the uniform control. Independent row checks must detect missing current and mixed mass terms. |

The scripts score only the local numerical evidence. Inlet and escape
callbacks, linked field advance, sparse constraint implementation, wind-wall
reflection, charged bodies and physical duration budgets belong to later
cards. A completed resolution test below its threshold is FAIL. Missing
coverage is SKIPPED and failed execution is ERROR.

## Reproduce

Run from the AMPS root in Bash. The recorded environment used GCC 9.4,
Python 3.8, NumPy 1.24 and SciPy 1.10. Use one BLAS worker for an exact
replay of the archived controls. The geometry exports occupy about
0.6 GiB. The four chart runs may execute in parallel.

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
oracle=test/srcFastWave/oracle
baseline=test_output/gc_pic/p3-b1-wind-wall.aAfTPIFL
out=$(mktemp -d "$PWD/test_output/gc_pic/p3-b1-local.XXXXXXXX")
mkdir "$out/exports" "$out/static-final" "$out/recheck"
c++ -std=c++17 -O2 -I src/pic test/srcFastWave/nodal_preconditioner_check.cpp -o "$out/export"
for count in 4 8 16 32; do
  for geometry in uniform central shifted wall; do
    "$out/export" "$count" "$out/exports/$geometry-$count.tsv" "$geometry" --charge-study
  done
done
(cd "$out/exports" && sha256sum *.tsv > SHA256SUMS)
bash "$baseline/replay.sh" "$out/b1-replay" > "$out/b1-replay.log" 2>&1
pids=()
for geometry in uniform central shifted wall; do
  /usr/bin/python3 -B "$oracle/p3_b1_accuracy.py" "$out/exports" "$geometry" \
    > "$out/static-final/$geometry.json" 2> "$out/static-final/$geometry.err" &
  pids+=("$!")
  /usr/bin/python3 -B "$oracle/p3_b1_dynamics.py" "$out/exports" "$geometry" \
    > "$out/recheck/dynamics-$geometry.json" 2> "$out/recheck/dynamics-$geometry.err" &
  pids+=("$!")
done
/usr/bin/python3 -B "$oracle/p3_b1_point_forces.py" "$out/exports" \
  > "$out/points.json" 2> "$out/points.err" &
pids+=("$!")
for pid in "${pids[@]}"; do wait "$pid"; done
/usr/bin/python3 -B "$oracle/score_p3_b1_local.py" "$out" "$baseline" > "$out/result.json"
for geometry in uniform central shifted wall; do
  /usr/bin/python3 -B "$oracle/p3_b1_sparse.py" "$out" "$geometry" \
    > "$out/sparse-$geometry.json" 2> "$out/sparse-$geometry.err"
done
```

Preserve raw output and stderr. Record the AMPS revision, compiler and
Python library versions, executable and source hashes, and the mesh
manifest before opening the score. The scorer writes every individual
case and separates fault-test verdicts from candidate admission. A
healthy algebra test may pass even when its field space fails accuracy.
