# B1.3 sparse timing and linked prescribed-current verification

This experiment follows the local admission in
[P3_B1_LOCAL_TESTS.md](P3_B1_LOCAL_TESTS.md). It verifies the divergence-constrained
electric space on a fixed AMPS mesh before it is used for live particle fields.

## Compact sparse timing

Use the frozen B1 chart exports at both widths (8 and 4 in Gaussian NORM),
both timesteps (1/8 and 1/16), and the uniform and centred geometries.
The two numerical realizations use the same integrated positive unit
current on the face path and advance nine successive endpoints from a
zero perturbation. Time from reading the chart through the nine updates.
Record factor setup, nine-step time, peak process RSS, sparse storage,
projection calls, and the original physical residual after the timed section.

Use five alternating pairs on one physical CPU with one BLAS thread
and no concurrent campaign workloads. Check pinned-core foreign usage
from Linux CPU tick and child process CPU counts. A pair needs both
original residual checks and less than 2% foreign CPU usage. Assign a
winner only with five valid pairs, a median gain of at least 10% and
the same time ordering in both directions. A short trial can have a
CPU counter uncertainty of one scheduler tick. Treat a timing result
with inadequate valid pairs as descriptive. Compilation and linked
MPI runs have their own logs and are outside the timing interval.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B test/srcFastWave/oracle/time_p3_b1_sparse.py \
  test_output/gc_pic/p3-b1-local.ABFjlqoj --cpu "$b1_cpu" > timing.json
```

## Linked pulse

Build the standalone NORM `fo-application-screen-norm` application from
a private source tree with `BlockCells=2,2,2`, one ghost cell per axis,
nonperiodic fixed AMR, a global timestep and the Lapenta2017 mover.
Enable `AMPS_LINKED_COCHAIN_PUSH` and `AMPS_B1_PRESCRIBED_PULSE` in
the copied deck. Eigen 3.3 supplies the compact sparse QR and factor
operations in this opt-in build. Generate the tree using `Config.pl`
and compile with `make amps`. The AMPS full-orbit driver owns initialization
and calls `PIC::TimeStep()`. A signed prescribed pulse replaces material
current in the compact field experiment. The mover runs with an empty
particle buffer. Gauss relocation, particle sources, sphere and magnetic
diffusion are off.

Use a physical cube of side 32 with (h_c=4). The mixed mesh refines the
centred cube of side 16 once. The actual AMPS coordinates are in
([0,32]^3), and exports use the existing centred B1 chart. Check all
real cell owners, slave trace records, widths and constraint ranks.
There are 512 uniform and 960 mixed leaves. Run the face, edge and wall
entry paths with both signs from the local test, at both timesteps
and on one and four ranks. Each advance has one pulse and eight quiet
steps. Save the real chart, full impulse and endpoint charge, wall
scalar lift, scaled electric and magnetic coefficients, solve
residuals and all command logs.

The electric trial field is (E'=N D^{-1/2}u+G_f p).
The free vector trace is zero at the wall, and free scalar hats have
zero Dirichlet values. Cell-average divergence constrains only the
vector part on leaves whose corners all lie inside the wall. Exact
three-point path quadrature deposits into both parts of the electric
test space. The owner sums local contributions with MPI. The compiled
AMPS solver uses the actual production hanging corner trace and curl.
The native route assembles owner contributions and solves a reduced
saddle system on rank zero. The composite route uses owner-local
mass and curl factors with a fixed projection and replicated Krylov
vectors. Its Krylov operator is (PAP+(I-P)) and its symmetric
diagonal preconditioner includes the same unit action on excluded
directions. This keeps roundoff in the constrained directions from
entering a numerical null space. The code refreshes the original
residual periodically and before accepting a solve. Both routines
are compact development realizations.

A homogeneous guide magnetic field of zero and a constant affine
electric lift are fixed for all cases. The lift is retained separately
from the dynamic perturbation and recorded as a scalar wall trace.
The enriched electric coefficients live in scratch storage. The
legacy mover buffers cannot represent their cellwise gradient trace.
Consequently this experiment certifies bounded field dispatch,
current equilibration and discrete work on the real mesh. Live
particle gathers, retained sphere charge, distributed sparse scaling
and a continuously driven open boundary remain separate work.

Use the independent `score_p3_b1_linked.py` checker. It constructs the
reference pulse and endpoint deposit from the registered path, and
checks the original Ampère and Faraday rows, held charge, full signed
charge, affine lift, work, divergence constraint and all nine fields
in their physical norms. Each declared discrepancy must meet
(10^{-11}). Deliberately omit a mixed mass block, the first impulse,
a nonzero hanging-node current term or the affine lift. Check the
specified detector while retaining the other receipts. A deliberate
fault earns PASS only when the independent checker identifies it.
A runtime error still earns ERROR.

For an individual case, create a fresh working directory and launch
the compiled executable with
`mpirun -np RANKS --wdir RUN_DIR AMPS --fo-b1-pulse native|composite
uniform|central face|edge|entry SIGN DT none`.
The checker expects a case manifest `cases.json` and subdirectory
`runs/NAME` with `b1-chart.tsv`, `b1-history.tsv` and a zero-valued
`status` file on successful completion. Run from the repository root.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcFastWave/oracle/score_p3_b1_linked.py "$b1_campaign" > linked-score.json
```
