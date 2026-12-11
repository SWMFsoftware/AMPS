# Fast-wave native regression and performance

The composite-nodal preconditioner study replays the weak and signed interface
launches on identical particle states. It also runs a loaded PEC cavity and
an absorbing sphere on one and four ranks. The run guide includes the method
file, Galerkin hierarchy setup, independent residual tests and the measured
iteration and elapsed-time results. [Run the preconditioner experiments](NODAL_PRECONDITIONERS.md)

## Run the nightly analytic wave

From a configured AMPS checkout, run the following targets successively.
Each builds the analytic application, launches four MPI ranks, and scores
the positive, four-period coarse case against its method's independent
discrete wave history. The build stage shares the checkout configuration.

```sh
make test_analytic_fast_wave_native
make test_analytic_fast_wave_edge_face
make test_analytic_fast_wave_composite_nodal
make test_analytic_fast_wave_whole_edge_reconstructed
```

For the reconstructed solver the runtime block is

```text
#begin ecsim_method: full_orbit
  method = whole-edge-reconstructed
#end ecsim_method
```

The four-rank case advances a full 3-D circulation vector for 512 steps.
Its scorer independently integrates the cubic nodal and quadratic integral
basis at the Gauss sites, constructs the linearized wave propagator, and
compares every stored carrier coefficient, including the marker velocities.

Each `run_test_analytic_fast_wave_*/` contains the effective `method.in`,
the linked history in `run.log`, and the numerical results in `score.json`.
The nightly summary shows a separate family for each solver. The scorer
checks the requested method and run parameters against the executable's
receipt. It uses NumPy and SciPy with `/usr/bin/python3`; set
`FAST_WAVE_PYTHON=/path/to/python` on the make command line for another
installation. The four-rank launcher can be set with `TESTMPIRUN4`.
The mesh, equations, reference values and limits are in the
[ECSIM field-method guide](../../src/pic/ecsim/README.md#analytic-fast-wave-in-the-nightly-report).

## Run the nightly AMR wave

Run the three Table targets successively in a configured checkout with
an up-to-date generated `Makefile.test`. They share the build tree.

```sh
make test_analytic_fast_wave_amr_edge_face
make test_analytic_fast_wave_amr_composite_nodal
make test_analytic_fast_wave_amr_whole_edge_reconstructed
```

All three use the `test/fast-wave-analytic-compact` deck and four MPI
ranks. They start a cold plasma packet in the periodic $256\times8\times8$
box with the 2:1 slab at $64\le x<128$, then advance four steps of
`T/128`. The Table checker binds the backend, physical leaf counts,
electric and magnetic dimensions, and timestep to the run. It checks
the startup particle moments, particle population, true solver residual
and wave work. It checks magnetic divergence for the two edge methods
and periodic cut fluxes for the reconstructed method. The maximum
six-component probe discrepancy from the method's independent discrete
prediction must be at most `1e-4` in incident carrier units. The closest
probe inside the slab is at `x=96`. A full-flight reflection or
transmission measurement requires the longer development runs below.

Each run directory contains `method.in`, `run.log`, `fw-amr.jsonl` and
`score.json`. Use the same `FAST_WAVE_PYTHON` and `TESTMPIRUN4` overrides
as for the uniform tests. [Compact AMR packet comparison](#compact-periodic-amr-packet-comparison)

### Run the Table preconditioner comparison

After regenerating `Makefile.test` from `MakefileTest/Table`, run the
composite-nodal preconditioner target from the AMPS root.

```sh
make test_analytic_fast_wave_amr_composite_nodal_preconditioners FAST_WAVE_CXXFLAGS=-std=c++17
```

The target builds the compact executable once and runs the four-step slab
separately with the staged `volume`, `vacuum-diagonal`, `scalar-jacobi`,
`point-jacobi` and `identity` inputs on four ranks. The shared compact
scorer checks the same physics gates as the default AMR test. The
preconditioner check also requires an applied-arm record and a positive
application count equal to the Arnoldi column count on every step.

For a local run of just one or more named choices, pass `NODAL_PC_ARMS`.

```sh
make test_analytic_fast_wave_amr_composite_nodal_preconditioners \
  FAST_WAVE_CXXFLAGS=-std=c++17 NODAL_PC_ARMS='volume point-jacobi'
```

Per-arm receipts and scores are under
`run_test_analytic_fast_wave_amr_composite_nodal_preconditioners/cases/<arm>/`.
The receipt records the executable and method-file hashes, the actual
loaded arm, and the applications at each solve. Use the full target to
recreate its run directories between invocations. The existing uniform
and mixed-AMR baseline targets continue to cover their default Fourier
and volume inverses. [Method inputs and algorithms](../../src/pic/ecsim/README.md#composite-nodal-preconditioning)

## Fixed periodic refinement wave

The central-box, original quarter-period slab and full compact packet
flights are opt-in development fixtures.
The box uses the existing `test/fast-wave-analytic` deck. The slab uses
`test/fast-wave-analytic-slab`, whose wider blocks keep the 2:1 patch
aligned while giving cubic cells. Build each in an isolated configured
checkout with the same compiler and MPI settings as the uniform case.
The runtime argument format is

```text
amps --analytic-fast-wave-amr method.in box|box-reverse|slab|vacuum coarse|mixed|fine|mixed-fine|bad-image steps_per_period amplitude_index steps [solve_budget]
```

For the central-box launch, set `method = composite-nodal` in the
`ecsim_method: full_orbit` block of `method.in`. From a fresh run directory
containing this file, run the box executable and point the scorer at the log.

```sh
mkdir -p PT/plots
OMP_NUM_THREADS=1 mpiexec -n 4 /path/to/box/amps --analytic-fast-wave-amr method.in box mixed 128 2 8 > linked.log 2>&1
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B /path/to/AMPS/test/srcFastWave/oracle/score_amr_wave.py linked.log --reference
```

`mixed` refines the declared patch by 2:1. `fine` halves the spacing
uniformly. `mixed-fine` halves both widths on the same physical patch.
`bad-image` leaves a single periodic image coarse and must terminate with
the incongruent-image error before field exchange. Native accepts the
uniform companion meshes. The edge/face and composite-nodal variants
also accept the fixed mixed mesh. The optional budget controls how many
GMRES applications the alternative backend can use for one solve.
The relative target is $4.5\times10^{-13}$ for this development fixture.

The positive-amplitude example emits a linked trajectory and a score.
At the nominal amplitude, the quadratic contribution exceeds the
uniform reference's development ceiling at individual probes. A
`--reference` raw history comparison reports that breach. The
linked solve and work diagnostics have their own checks.

The amplitude index is multiplied by $1.25\times10^{-5} B_0$. Run
`0` to check quiet equilibrium and the per-species density and
constant-E response, and `-2` and `1` for the signed and half-amplitude
companions to `+2`. `--signed positive.log negative.log half.log --reference`
reports the even part and compares the odd part with the linearized
composite-nodal reference. `--reference --finite-amplitude` also advances
the independent moving-particle reference on the full nodal box. It
provides the nonlinear contribution used in the history uncertainty
budget. It measures finite-amplitude terms that
survive at a spatial probe. The uniform Bloch check uses
`--reference-control` and the co-arrival observer control uses
`--observer-controls`. `--packet-control` runs the sampled nodal observer
on a planted packet with simultaneous forward and backward arrivals.
Use the same launcher to archive a run, linked binary and oracle hashes,
resources and scores. Set the timeout from the measured layout cost.

```sh
/usr/bin/python3 -B test/srcFastWave/run_analytic_wave.py \
  --exe /path/to/box/amps --output /new/run/directory \
  --method composite-nodal --ranks 4 --amr-geometry box --amr-mesh mixed \
  --per 128 --steps 8 --reference --timeout 1800
```

Rank zero writes tagged JSON records to `fw-amr.jsonl` in the run
directory. The scorer locates it beside the MPI log. This keeps output
from other ranks out of the probe histories. `FW_AMR_RUN` receipts
identify the mesh, method, launch and sampling points. `FW_AMR` rows record all three Cartesian electric components
and the three magnetic perturbations, physical marker counts and
weights, the wave-scale field and particle work, and solver diagnostics.
The plasma and vacuum slab trajectories use their own periods and time
labels. Start with slabs of two steps to size allocation and solve cost.
Directional packet qualification requires a complete trace spanning the
arrival windows and calibrated numerical impedance for each probe.
The current scorer reports development results and leaves formal
qualification SKIPPED pending the method-specific history and reflection
budgets. A supplied `--budget` must include the scorer's `run` receipt,
ordered `probes`, and a `windows` mapping from window names to inclusive
first and last sample indices. The `complex_probe_limits` arrays follow
the same probe order and the recorded six field channels. Freeze these
values with the reference before qualification.
[AMR test design](ANALYTIC_FAST_WAVE_AMR_PROPOSAL.md)

## Warm native regression

The [analytic cold-plasma fast-wave proposal](ANALYTIC_FAST_WAVE_PROPOSAL.md) specifies a separate three-solver comparison against a perpendicular traveling eigenmode, with independent phase-speed, polarization and damping measurements.

Run from an idle AMPS root:

```sh
make test_fast-wave -j
```

Keep other native campaigns and make invocations, including `make PDF`, out
of this interval: the native process guard conservatively rejects competing
make processes in the checkout before configuration/build work starts.

The maintained recipe is the `Name=test/fast-wave` block in
`MakefileTest/Table`; `Makefile.test` is its host-generated counterpart.
The target performs native preflight (root/idle check and removal of only
`build/`), selects the application through `Config.pl`, regenerates production
hooks, compiles through the top-level workflow with at most 16 build jobs,
creates `run_test_fast-wave`, runs the configured MPI launcher, and compares
the proton and electron outputs. The passion configuration uses four ranks.
The driver actually advances 60 iterations and produces three sampling files
per species. The timestep, weights, particles and sampling controls remain
defined by the existing driver and `input/test/fast-wave.input`.

When the driver generates a mesh, rank zero publishes its cache with a checked
file rename to `amr.sig=0x<signature>.mesh.bin`. A failed rename reports the
destination and operating-system error through AMPS' nonzero MPI-abort path,
so the run cannot silently continue with a failed cache operation. All ranks
still participate in signature computation and the following synchronization.

## Implemented algorithm improvements

The subsequent P0–P4 implementation batches eligible periodic ghost records
per peer, builds complete uniform pointer stencils directly, reuses per-call
deposition geometry/live node addresses, accelerates the exact legacy CRC and
canonical particle copy, and scopes a compact scalar sparse view to each
linear solve. Arithmetic order, solver settings, repeatability checks,
physical workload and references remain unchanged. Custom/uncertain periodic
copies, incomplete/adaptive stencils and other backend paths retain their
documented general implementations.

The final exact native command passes in **79.387 s**, including **26.326 s**
simulation, compared with the already optimized 87.082 / 35.043 s baseline:
8.8% less complete-command time and 24.9% less simulation time. Every measured
stage reproduces all six full sampled files byte-for-byte. A second frozen
binary control takes 26.410 s. These are measured host-specific timings;
performance is not a numerical acceptance gate.

Detailed production contracts, per-stage evidence, the 18 permanent new test
cases, complete-core campaign status and limitations are in
[`STATUS.md`](STATUS.md). The implementation is documented beside the
[`periodic transport`](../../src/pic/parallel/README.md),
[`stencils`](../../src/pic/interpolation/README.md),
[`deposition`](../../src/pic/README.md),
[`CRC`](../../src/general/README.md) and
[`sparse solver`](../../srcInterface/README.md).

## Compiler fallback

The top-level Makefile defines `FAST_WAVE_CXXFLAGS`. For GCC host builds
with no explicit optimization level in the effective C/C++ flags, its default
is `-O1`. The recipe adds this through `FLAGC_EXTRA` only to its native AMPS
build. Debug symbols remain enabled when selected by the site. No site
configuration file, shared Fortran-library flags, other test recipe, input,
physics algorithm, comparison column or tolerance is changed.

Existing `-O0`, `-Og`, `-O1`, `-O2`, `-O3`, etc. choices are respected. There is
no automatic fallback for NVCC or another compiler family. To retain the
previous unoptimized policy, or use another explicitly selected extra flag:

```sh
make test_fast-wave -j FAST_WAVE_CXXFLAGS=
make test_fast-wave -j FAST_WAVE_CXXFLAGS=-O2
```

An explicit site optimization level can take precedence over extra flags;
these switches do not rewrite that site policy. The target prints its
additional flags and compiler invocations record the actual effective flags.
This change does not enable fast math, relaxed floating-point semantics,
additional MPI ranks, or reduced scientific work.

## Measured validation on passion, 2026-11-10

GNU C++ on an Intel Core i9-10980XE, four MPI ranks, clean native builds:

| Build policy | Preflight/configure/build/setup (s) | Simulation (s) | Comparison (s) | Total (s) |
|---|---:|---:|---:|---:|
| Original site flags, debug symbols and no optimization | 39.26 | 77.58 | 2.20 | 119.04 |
| Explicit `-O1` trial | 49.61 | 35.17 | 2.22 | 86.99 |
| Explicit `-O2` trial | 57.10 | 32.51 | 2.18 | 91.79 |
| Exact command with the new default | 49.84 | 35.04 | 2.20 | 87.08 |

The implemented default reduces complete command time by **26.8% (1.37x)**;
the simulation phase improves by **2.21x**. `-O2` runs slightly faster but
costs more compilation time for this mandatory clean-build workload.
The two `-O1` measurements agree within 0.1 s. These are host/load-dependent
observations, not a portable timing acceptance threshold. Phase boundaries
come from monotonic timestamps of stdout markers and are approximate.
Existing internal cumulative timers overlap; do not add them to obtain wall
time or interpret their inclusive labels as exclusive MPI costs.

All four completed native runs PASS: 60 iterations, four rank logs, empty
proton/electron/combined diff files under the unchanged `DiffNum.pl -a=2.0E-14`
contract. All **six** full sampled species files are byte-identical across
the baseline and candidates, including the column excluded by the historical
comparison. Twelve separate make probes PASS for fallback selection, explicit
site flags, compiler-family exclusions and user overrides. This validation
does not rerun the full core campaign or qualify other wave configurations.

Evidence directory:
`test_output/fast-wave-performance-20261110/`, including `summary.json`,
`optimization-policy-validation.json` and per-run `run.log`, `lines.jsonl`,
`time.txt`, `result.json`, sampled files, binary and diff files. An initial
sandbox attempt failed at MPI socket setup and is excluded from native
performance/physics results. The native runs then used normal local MPI.

The evidence driver copies references into the workspace, temporarily
redirects the legacy output symlink, and restores it after execution; original
reference hashes remain unchanged. The historical check recipe still edits
its reference files temporarily and can ignore child comparison failures.
For any future run, inspect both species diff files and the combined diff,
required output/rank logs and actual completion, alongside the make return
code. Missing files or a failed process are not agreement with the reference.

## Original individual-function profile

The subsequent four-rank function profile uses the same frozen validated
executable without an AMPS rebuild. A 100 Hz main-thread CPU sampler and PMPI
interposer collected 14,313 samples with no drops. The isolated control and
profile runs took 35.191 and 36.419 s; both passed the original comparisons
and reproduced all six sampled files byte-for-byte. Instrumentation overhead
was 3.49% in this measurement.

The leading measured targets are deposition, interpolation, sparse
matrix-vector multiplication, deterministic particle signatures, and periodic
ghost-block exchange. Timing-report collectives are low priority after actual
call-site measurement. That original profiling step changed no production
algorithm; the later implementation and validation are recorded above.

- [Measured findings and optimization strategy](PERFORMANCE_OPTIMIZATION_PLAN.md).
- [Profiler commands, machine requirements and interpretation](profiling/README.md).
- Raw measurements, JSON and plots:
  `test_output/fast-wave-function-profile-20261110/`.

### Checking the initial electric field

From a fresh run directory, run the executable from the desired fast-wave deck.

```bash
OMP_NUM_THREADS=1 mpiexec -n 4 /absolute/path/to/amps --check-fastwave-ic
```

This periodic, non-restart test stops immediately after the production
`ECSIM::Init_IC()` callback and its periodic exchange. Both stored E vectors
must be zero at this fast-wave launch. Before initialization the witness
writes six distinct finite values into the three components of the integer
and midpoint buffers. It checks all locally owned physical unknowns and the
half-open image ranges defined by `Periodic::BlockPairTable`. Each image
value is compared with the measured value at its corresponding physical
corner after reducing the owners across MPI ranks. The receipt reports
errors by component and time level, storage aliases, and distinct remote
buffers. A missing write to midpoint Ey or Ez therefore fails before a
field solve can overwrite it. Use the ordinary Table targets `fast-wave`,
`fast-wave--legacy-ecsim` and `fast-wave__correction` for the evolved-field
reference comparisons.

## Optional full-orbit field-method comparison

Configure a private scalar host build with
`input/test/fast-wave-periodic-methods.input` to enable the
runtime dispatch. Install using the same SPICE-free compiler and MPI
configuration as the Table build. The same initialization, 60-step
particle schedule and sampling are used. Start each method in a fresh
run directory containing `PT/plots`. The runtime file contains just
the method block.

```bash
./Config.pl -application=test/fast-wave-periodic-methods -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
make -j8 amps
```

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
#end ecsim_method
```

```bash
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --ecsim-method method.in
```

Use `edge-face` for the compatible integral solver and `native` for
the ordinary ECSIM advance. Omitting the method file also uses native.
The usual Table regression uses its native build deck and stored
references. Both experimental methods cache the field geometry and
buffer addresses for a fixed ownership layout. Their application
dispatch disables dynamic load redistribution, including the sampling
break, and rejects an unexpected mesh change before using the cache.
For the two experimental advances a compact receipt reports
the achieved midpoint residual, Krylov iterations, field energy and
particle work defects, global marker count and complex Fourier amplitude
of the seeded (B_y). Compare these with the method-specific verification
contracts in addition to running the application. The usual sampled
point values are produced from the selected field state.
[Algorithms and numerical scope](../../src/pic/ecsim/README.md#full-orbit-electromagnetic-field-solvers) ·
[Periodic comparison and qualification](../../src/pic/ecsim/PERIODIC_EDGE_FACE_AND_COMPOSITE_NODAL_PROPOSAL.md)

On the same binary, `--check-native-nodal-vacuum` checks the vacuum Schur
coefficients and the magnetic Ampère RHS coefficients at every physical
row against unit-impulse actions of the nodal method. It checks the
actual periodic row assembly and terminates before the first step.
`--check-native-nodal-loaded` adds an initial explicit-current
comparison and two mass-response probes after giving both solvers the
same uniform old magnetic field. The normal fast-wave runs retain the
sinusoidal magnetic launch and measure particle count, field work and
kinetic work after each exchange.

## Cold analytic perpendicular fast wave

The cold deck is `input/test/fast-wave-analytic.input`. It uses the
periodic scalar method dispatch with 16 × 4 × 2 cells per block, so the
physical box has cubic cells at all three grid levels. In a private
configured tree, select this deck and rebuild the generated sources.

```bash
./Config.pl -application=test/fast-wave-analytic -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
make -j8 amps
```

After subsequent source edits, update the mtime of the selected deck in
the private build root before rebuilding. AMPS keys generated-tree reuse
on the input file and its mtime. Save a frozen executable for each
campaign. Keep the method file in each run directory and use the same
three-line method selection block as for the warm case.

```bash
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" \
  --analytic-fast-wave method.in 2 128 2 8 2 0 0
```

The seven arguments after `method.in` select physical blocks per axis
(2, 4 or 8), steps per continuum period (128, 256 or 512), signed amplitude
index (−2, −1, 0, 1 or 2, in units of `1.25e-5`), steps to advance, Gauss
sites per dimension (2 or 4), tighter solve (0 or 1), and the omitted
longitudinal-electric-field control (0 or 1). The linked scorer checks
the expected launch, step count, particle count, discrete history,
work defects and solver residual. It reads the `FW_ANALYTIC_RUN` and
`FW_ANALYTIC` records from stdout. NumPy and SciPy are required.

```bash
OPENBLAS_NUM_THREADS=1 python3 -B test/srcFastWave/run_analytic_wave.py \
  --exe "$AMPS_EXE" --output "$CAMPAIGN/smoke" --stage smoke --jobs 1
OPENBLAS_NUM_THREADS=1 python3 -B test/srcFastWave/run_analytic_wave.py \
  --exe "$AMPS_EXE" --output "$CAMPAIGN/launch-fault" --stage launch-fault --jobs 1
```

For a single existing stdout file, run
`OPENBLAS_NUM_THREADS=1 python3 -B test/srcFastWave/oracle/score_analytic_wave.py run.log`.
The campaign driver also provides the calibration, refinement and
sensitivity matrices. Use the optional `--blocks` and `--method` selectors
for resource sizing pilots. A smoke PASS establishes the short linked
launch and measurement gates. The finest-point transfer, independent
accuracy allowances and per-period convergence are required for formal
wave qualification. See the [analytic case specification](ANALYTIC_FAST_WAVE_PROPOSAL.md).

Use the scorer's `--self-test` to replay the analytic observer and
transfer-rule faults. Use `--pair positive.log negative.log` to measure
the largest signed-pair even component. The `--calibrate` mode takes
four logs in order `full+ full- half+ half-` at the finest calibration
point. It reports measured nonlinear corrections from the paired
histories. Formal transfer also requires `--uncertainty budget.json`
with the independently supported `M`, `u_M`, `u_L`, `u_even_full`
and `u_even_half` entries. Optional `secondary` entries are keyed by
the reported metric name and supply that metric's `M`, `u_M`, `u_L`
and target `floor`. The scorer checks the raw factor-of-two window
before qualifying any secondary allowance. The score records unresolved
or missing budgets as SKIPPED.

### Compact periodic AMR packet comparison

The `fast-wave-analytic-compact` deck gives a three-dimensional periodic
`256 × 8 × 8` box with four coarse blocks per axis. The slab occupies
`64 ≤ x < 128` and spans the transverse section. The mode keeps wavelength
32, the original cold plasma and two Gauss sites per axis per species.
The narrower box uses **two** cells per block in each transverse direction
to meet the mesh's one-ghost-cell constraint. The experiment uses the same
mover, physical ownership, midpoint field update and particle exchange as
the registered analytic wave. Native ECSIM runs on the uniform companions.
Composite nodal and both edge/face spaces can be exercised on the mixed
mesh. The whole-edge and condensed experiments use the isolated variants
from the [edge/face study](EDGE_FACE_REDUCTION_STUDY.md).

In a private configured AMPS tree, build the compact input with
`./Config.pl -application=test/fast-wave-analytic-compact -amps-test=off`
using the normal workstation or cluster flags. Then run a short connected
case with the comparison launcher and score it independently. Paths in
this example are relative to the AMPS source tree.

```sh
python3 test/srcFastWave/run_amr_decision.py /path/to/amps \
  test_output/gc_pic/compact-nodal-short composite-nodal plasma mixed 128 4
OPENBLAS_NUM_THREADS=1 python3 -B test/srcFastWave/oracle/score_amr_decision.py \
  test_output/gc_pic/compact-nodal-short
```

Omitting the final step count advances the packet to a continuum group
travel distance of at least 288. The output directory must be fresh.
A four-rank comparison records setup and shutdown in total wall time
and reports the mean interval between solve endpoints separately.
The compact reference rebuilds the cold linear response from the nodal
or integral basis on each leaf and factors the one-dimensional midpoint
system. It observes the actual pointwise field reconstruction. For the
slab, the right and left travelling templates use the local complex
magnetic-to-electric impedance at each probe. For example, the
whole-edge magnetic basis is constant within each cell along x, so its
point probe can carry a phase relative to the electric node even on a
uniform mesh. Using the continuum real impedance there can misclassify
some of the incident signal as reflection.
[Comparison launcher](run_amr_decision.py) ·
[Reference and observer](oracle/compact_packet.py) ·
[Scorer](oracle/score_amr_decision.py)

### Whole-edge accuracy at fixed system size

The [whole-edge accuracy investigation](WHOLE_EDGE_ACCURACY.md) compares point
recovery, a change to the electric mass matrix, and a field reconstruction used
consistently in Maxwell's equations and the particle coupling. It includes a
four-rank AMPS observer test, continuum plasma and vacuum packets, oblique wave
frequencies, and a 2:1 interface flux check. Reproduce the independent calculations
from the root using an unused output filename.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B test/srcFastWave/oracle/check_whole_edge_accuracy.py /tmp/whole-edge-accuracy.json
```

### Reconstructed whole edges on the compact periodic slab

Select `whole-edge-reconstructed` in the uniform or compact fast-wave application's runtime method file to advance the three-dimensional electric circulations and magnetic fluxes. The supplied method file selects a previous-field start. [Example input](../../input/test/ecsim-method/whole-edge-reconstructed.in). The three components can vary independently in all three directions. The AMPS particle buffer, eight Gauss sites per species per physical leaf, per-marker weights, Lapenta2017 full-orbit mover and MPI particle exchange are the same as in the other compact plasma runs. The field geometry supports uniform periodic cells and planar 2:1 refinement normal to x. The compact AMR fixture requires a nonzero launch. The uniform analytic command also accepts the quiet equilibrium control. Intersecting refinement planes, bounded bodies, dynamic regridding and application restart have no qualification with this prototype.

```text
#begin ecsim_method: full_orbit
method = whole-edge-reconstructed
initial_guess = previous
#end ecsim_method
```

`previous` is the default initial guess for this method. The full-dimensional GMRES starts at the previous electric state, uses the exact diagonal of the reconstructed electric mass matrix for right preconditioning, and tests the true residual after each cycle. The optional `axial-predictor` first solves the transverse-invariant packet equations with the actual particles. It lifts their midpoint field to the full mesh, evaluates the complete three-dimensional residual and performs full-dimensional corrections until it meets the same tolerance. `RECONSTRUCTED_3D` logs the step, the axial iterations, the additional full-space iterations and the full initial and final relative residuals, in that order. The separately selectable `whole-edge-reconstructed-slab` solves the reduced equations only and serves as an independent wiring comparison. Its smaller dimension and runtime need to be indicated whenever reporting it.

One field unknown represents the circulation along each independent electric edge. One magnetic coefficient represents each independent oriented face flux. The interval interpolant fits three consecutive integrals in physical coordinates. Its compatible nodal partner is the cubic interpolant of the primitive, so differentiating a nodal field gives the integral interpolant of its differences. Tensor products give the pointwise vector fields, including the particle force. Four Gauss sites per coordinate integrate products of cubics for the metric. These are integration sites for Maxwell's equations, separate from the particle sites.

At a coarse–fine plane, coarse cubic traces and fine-grid cubic interpolants reconstructed independently from child moments can disagree between nodes. Here the coarse-to-fine map $P$ samples midpoints or integrates half-intervals according to the form degree. Its left inverse $S$ selects original nodes or adds child integrals. The fine reconstruction is $R_f=R_f^0+(R_c-R_f^0P)S$. It reproduces the shared coarse polynomial whenever the input is a prolonged coarse field. It preserves each independent fine degree of freedom because the correction has zero fine nodal values or zero fine interval integrals, respectively. The upper and lower x faces of a leaf therefore see common tangential E and normal B. Temporary fine transverse arrays implement the tensor products. The Krylov solve acts on independent physical edges.

With $a=\Delta t/2$, the field system is $(M_E+a^2 C^T M_B C+4\pi a K)E^{n+1/2}=M_E E^n+a C^T M_B(B^n-B_0)-4\pi a J_0$ in Gaussian solver units with $c=1$. The particle response uses the reconstructed total old magnetic field, the charge-to-mass ratio of the species and the actual represented weight. If $H_p$ evaluates E at the particle, then $J_0$ and $K$ use $H_p^T$ to scatter its rotated velocity and electric response. The mover uses the same $H_p E^{n+1/2}$ and old B. Applying the signed edge-to-face incidence in $B^{n+1}=B^n-\Delta t\, C E^{n+1/2}$ preserves the flux-divergence identity. The scorer records periodic cut fluxes, true residuals and the separate field and particle work defects. The compact run's PASS applies to the evaluated numerical checks. Reflection and transmission require a complete flight.

Build with the compact deck described above. Reproduce the local plasma comparison from the repository root with a new output path for each run.

```sh
/usr/bin/python3 -B test/srcFastWave/run_amr_decision.py ./amps /tmp/fw-new-mixed whole-edge-reconstructed plasma mixed 128 4
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B test/srcFastWave/oracle/score_amr_decision.py /tmp/fw-new-mixed
/usr/bin/python3 -B test/srcFastWave/run_amr_decision.py ./amps /tmp/fw-new-coarse whole-edge-reconstructed plasma coarse 128 8
g++ -std=c++17 -O2 test/srcFastWave/whole_edge_slab_test.cpp -o /tmp/test-whole-edge-slab
/tmp/test-whole-edge-slab
```

For the vacuum flight use `whole-edge-reconstructed vacuum mixed 64 576 --initial-guess axial-predictor`. The measured field history is compared with the independent discrete reference using the reconstructed probe impedance for both wave directions. The standalone spatial test also exercises fields varying transversely, including an incompatible-trace control, cell/cut fluxes, the pointwise curl, the electric mass diagonal, and gather/scatter adjointness.
