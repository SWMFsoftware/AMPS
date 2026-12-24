# Controlled GOCE force benchmark, publication Round 2

## Protocol frozen before the first force run

This is a direct numerical comparison on the [common 300-triangle geometry](GOCE_COMMON_GEOMETRY.md).
The [TU Delft lookup comparison](GOCE_SPARTA_REFERENCE.md) remains skipped.
There is no flight input or observation score. This experiment does not
determine the physical wall properties or qualify a production configuration.

Use the [verified V5 oxygen control](GOCE_SPARTA_CONTROL.md) on the entire
closed, concave spacecraft, retaining shadowing and every subsequent wall
impact. Use no gas collisions, chemistry, gravity or imposed fields. The
unscaled BDF and its ordered SPARTA export share the original signed
Cartesian axes, origin and metre units. The slab's 45° incidence describes
that slab alone. Use the same signed gas velocity directly in the BDF axes.

| Quantity | Fixed input |
| --- | --- |
| Neutral O mass and number density | 2.6567628751341245 × 10⁻²⁶ kg and 10¹⁴ m⁻³ |
| Gas minus body velocity, m/s | (−2731.4754344206167, 312.16862107664184, 234.12646580748148) |
| Gas and fixed wall temperatures | 293 K and 300 K in AMPS. Multiply both by 1.3806503/1.380649 for equal thermal energies in SPARTA. |
| Uniform CLL | Normal energy 0.76, tangential momentum σ = 0.5101020514433644 in AMPS, tangential energy σ(2−σ) = 0.76 in SPARTA. No internal degrees of freedom. |
| Domain, m | [−5.05324995, 5.56774985] × [−2.02559996, 2.02559996] × [−2.36599994, 2.36599994]. Half the body span added at both ends of each axis. |
| External faces | Open, drifting Maxwellian reservoir with inward normal flux on all six faces. Compare the two native sampling algorithms, including their distinct normal tail truncations. |
| AMPS | Archived V5 single-species normal-flux Mersenne Twister build, one MPI rank, 500 expected injections per move, reference speed 8,000 m/s. |
| SPARTA | Pinned serial CPU build, 17 × 9 × 9 cells. Set nominal particle weight from Maxwellian influx and the AMPS step to target 500 injections per move. |

Use the AMPS global time step predicted from 0.3 times the finest cell
diagonal divided by the reference speed, approximately 4.809761 μs.
Check both native time step and particle weight against their printed
precision. Start with both boxes empty. Discard 2,574 moves and then
measure three consecutive windows of 1,000 moves in each trajectory.
The first AMPS output slot precedes motion. Discard sample lengths
25, 50, 100, 200, 400, 800 and 1,000, covering 2,574 moves. SPARTA
resets only its step counter after burn-in. The zero initialization
row is outside the measured windows. Check startup by reporting the
within-seed first-minus-last contrast and its pointwise 95% Student
interval by solver. A Gaussian direct-arrival probability bound does
not bound the force from delayed returns.

Freeze eight independent seeds per solver, i = 0 through 7, before
launch. Use 2016200100 + 100i in AMPS and 216210100 + 100i in SPARTA
(within its native range up to 900,000,000). Use physical cores 15–17.
Preserve any interrupted attempts. Retry the identical input from empty
in a clean directory. Count a completed trajectory once. No early
stopping or substitution based on force values.

Report force **on the body** in N, positive drag along the imposed gas
velocity, and corresponding dimensionless coefficients obtained using
½nm|U|² × 1 m². Exclude the raster-normalized native Cd. Average the
three windows per seed, then report equal-weight means, sample SD and
SE across eight seeds. Compare AMPS minus SPARTA for each signed
Cartesian component and drag using the quadrature sum of independent
seed-mean SEs. Keep the [slab screens](GOCE_SPARTA_CONTROL.md) of
4 combined SE per component and 1.96 combined SE for drag. Also report
two-sided pointwise 95% Welch intervals. These screens do not demonstrate
equivalence or control a familywise error rate. The primary comparison
requires all 16 completed and audited trajectories. Preserve failures,
including any unsuccessful screen. An incomplete cohort is unscored.

## Launch record and present limits

The [campaign](../test_output/srcOrbiter/goce-publication-r2c-20261223/)
started at 12:56:47 CST on 23 December 2026 from AMPS checkout
`75c7fa247267e033244bde0abf4bb1f5ee601c16`. The [frozen protocol](../test_output/srcOrbiter/goce-publication-r2c-20261223/frozen/GOCE_COMMON_FORCE.md)
and [plan](../test_output/srcOrbiter/goce-publication-r2c-20261223/plan.json)
precede the first launch. Plan SHA-256 is
`fe61e4fe58d923e937aa11209ba96480b478c2dd3c8e883b0d177e1e448cd5f8`.
The previous GOCE plans, seed ledgers and input decks had no matching
seed declarations in the two selected intervals. The integrated
[Round 2 reader](tool/goce_publication_round2.py) also checked uniqueness
across the three new streams.

The [launcher](test/goce_common_force.py) verifies the original V5
reference material and compiled sources, regenerates both inputs from
the common geometry, and checks executable and input hashes before
each launch. The archived AMPS executable came from
`079617526077489cacb81b1ac7ac6034b56f854c` with GCC 9.4.0, Open MPI
4.0.3, one rank, one thread, free-flight cut-surface mover, corrected
normal flux and collisions off. The pinned SPARTA serial Release build
came from `d45cd118e48c77190e32be8163a63e692d91a3e0`.
[Build evidence](../test_output/srcOrbiter/goce-publication-r2c-20261223/frozen/build-O_NRLMSIS.json)
and [V5 hashes](../test_output/srcOrbiter/goce-publication-r2c-20261223/frozen/plan.json)
identify the binaries, upstream deck, native records and SPARTA source
archive. Production physics and reference data were unchanged.

The normal thermal velocity samplers in AMPS and SPARTA extend to
±10 and ±3 most-probable thermal speeds respectively. SPARTA suppresses
the face when the inward drift is below −3 thermal speeds. At this
velocity the low X face contributes about 1.49 × 10⁻¹⁴ of total influx.
Integrating the inward flux on all six faces puts **5.36 × 10⁻⁵** of
the full incident rate outside SPARTA's normal sampling support. Its
other faces use the full mean flux with conditional velocity sampling.
The two codes also draw injection counts differently, AMPS by a Poisson
process and SPARTA by stochastic rounding. The discarded probability
is not a bound on force bias. Neither solver's force was adjusted for it.
[SPARTA face rate](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/fix_emit.cpp#L182-L190)
and [sampling law](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/fix_emit_face.cpp#L589-L624).

Both solvers use a nominal weight of 8.51376844 × 10¹⁰ molecules per
simulation particle. The empty-box burn lasts 12.380 ms and the measured
exposure lasts 14.429 ms. For an unscattered molecule still crossing
the box after burn-in, |vₓ| must be below the full X span divided by
burn time. The corresponding reservoir probability is at most
7.88 × 10⁻⁷. This is a kinematic check only. A common startup shift in
both codes can escape a solver contrast. This single flow, wall and
discretization do not establish convergence or validate GOCE drag.

At 13:02 CST, one SPARTA trajectory had finished, three AMPS runs
were active and twelve jobs remained queued. **Comparison unscored.**
The first SPARTA trajectory completed in 32.49 s, with 132,246 late
surface impacts, zero gas collision attempts and zero stuck particles.
The two native exterior-volume estimates agreed with the independent
199.874954342443 m³ value to 4.41 × 10⁻¹² m³. The inlet warning is
expected with all six faces enabled. AMPS wrote `No protocol specified`
on stderr at startup and continued sampling. In the three initial
AMPS runs, native time step and particle weight matched their predicted
values to printed precision. The volume mesh files were identical, all
300 initialized normals agreed to 2.22 × 10⁻¹⁶ per component, and force
identities closed through the first 1,574 startup moves.
[First SPARTA audit](../test_output/srcOrbiter/goce-publication-r2c-20261223/initial-audit.json)
and [AMPS startup checks](../test_output/srcOrbiter/goce-publication-r2c-20261223/amps-startup.json).

## Reproduction and completion

From the AMPS root, use the named V5 and SPARTA archives, Python 3.8,
NumPy, SciPy, Matplotlib, Open MPI and the mounted raw SPARTA tarball.
The [offline tests](test/test_goce_common_force.py) check normal-flux
tails, signs, window exposure, seed allocation, hit and collision
accounting, incomplete data rejection, Welch intervals against an
independent test inversion, and rendering. [Seven tests passed](../test_output/srcOrbiter/goce-publication-r2c-20261223/tests.log).
The first test invocation used a newer SciPy confidence-interval API
than available locally. The final test inverts the two-sided Welch test
at the reported interval endpoints.

```bash
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p test_goce_common_force.py -v
out=test_output/srcOrbiter/goce-publication-r2c-20261223
(cd "$out" && sha256sum -c plan.sha256 && sha256sum -c analysis-sha256.txt)
reader=$out/analysis-source/srcOrbiter/test/goce_common_force_report.py
/usr/bin/python3 -B "$reader" "$out"
```

The [native service log](../test_output/srcOrbiter/goce-publication-r2c-20261223/supervisor.log)
records worker PIDs and exit times. Each named job keeps its inputs,
stdout, stderr, native files and a hashed exit receipt. A second
[service](../test_output/srcOrbiter/goce-publication-r2c-20261223/report.log)
waits on the supervisor's file lock and requires the matching
`jobs-finished.json` marker. It then runs the [auditor](test/goce_common_force_report.py)
from the frozen analysis tree, checks all 16 receipts and writes
`$out/report-exit.json`. The primary output is
`$out/report/comparison.json`. Its partners are `windows.csv`,
`estimates.csv`, `contrasts.csv` and `force-comparison.png` and
`.eps` in the same report directory. A failed numerical screen returns
1 and preserves the report. Missing data or audit errors prevent scoring.
For an independent regeneration after completion, use a fresh destination.

```bash
/usr/bin/python3 -B "$reader" "$out" --report "$out/recheck"
```

The following commands reproduce the service launches. Use a fresh
directory, unused service names and available cores 15–17. The frozen
launcher checks the plan, input and executable identities. When resumed
on an interrupted archive after its service exits, it verifies completed
receipts, retains any incomplete directories and restarts those seeds from
empty. A nonzero exit receipt requires diagnosis before retry. Preserve
any previous report exit record before restarting the analysis.

```bash
out=test_output/srcOrbiter/goce-publication-r2c-replay
/usr/bin/python3 -B srcOrbiter/test/goce_common_force.py prepare "$out"
mkdir -p "$out/analysis-source/srcOrbiter/"{test,tool}
cp srcOrbiter/test/{goce_common_force.py,goce_common_force_report.py,test_goce_common_force.py} "$out/analysis-source/srcOrbiter/test/"
cp srcOrbiter/tool/{audit_goce_sparta_reference.py,convert_goce_sparta_mesh.py,goce_drag_area_decomposition.py,prepare_goce_common_geometry.py} "$out/analysis-source/srcOrbiter/tool/"
(cd "$out" && sha256sum analysis-source/srcOrbiter/{test,tool}/*.py > analysis-sha256.txt)
unit=goce-publication-r2c-replay
systemd-run --user --unit="$unit" --working-directory="$PWD" \
  --property="StandardOutput=append:$PWD/$out/supervisor.log" --property=StandardError=inherit \
  /usr/bin/taskset -c 15-17 /usr/bin/python3 -B -u "$out/frozen/goce_common_force.py" run "$out"
# Start the reader once the supervisor has acquired its lock and logged its first worker.
until test -s "$out/supervisor.log"; do sleep 1; done
reader=$out/analysis-source/srcOrbiter/test/goce_common_force_report.py
systemd-run --user --unit="$unit-report" --working-directory="$PWD" \
  --property="StandardOutput=append:$PWD/$out/report.log" --property=StandardError=inherit \
  --setenv=OPENBLAS_NUM_THREADS=1 /usr/bin/taskset -c 15-17 /usr/bin/python3 -B -u \
  "$reader" "$out" --report "$out/report" --after-native "$(cut -d ' ' -f 1 "$out/plan.sha256")"
```
