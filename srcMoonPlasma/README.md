# AMPS lunar plasma pilot

This application advances full-orbit protons and electrons past an
absorbing sphere with the bounded ECSIM field solvers. The simulation
uses a Moon-centred Cartesian frame. The mesh may include a fixed
central 2:1 refinement patch. The sphere absorbs a particle at the
analytic intersection of its trajectory with the surface when
`particle_geometry = trajectory` is selected. Absorbed charge is
recorded for diagnostics. The pilot uses the field-through material
model and keeps Gauss particle relocation off.

## Build and run

From the root of a configured AMPS checkout with the usual MPI compiler
and SHARE library, configure the application and build the executable.

```sh
./Config.pl -application=moon-plasma -amps-test=off -openmp=off \
  -spice-path=nospice -spice-kernels=nospice
make -j4 amps
```

Launch in a fresh directory so each run has its own diagnostics.

```sh
repo=$(pwd)
mkdir -p run/moon-plasma-smoke
cd run/moon-plasma-smoke
mpiexec -n 4 "$repo/amps" -i "$repo/input/moon-plasma.in" > lunar.log 2>&1
```

The example deck is a short numerical smoke with reduced plasma
parameters. The executable creates `PT/plots` at startup. The compile
deck selects three spatial dimensions, Gaussian NORM field units,
global time stepping, local representative particle weights and
host-scalar Lapenta2017. The mesh and particle buffer settings in
`input/moon-plasma.input` apply to the generated build. Increase
`RequestedParticleBufferLength` and rebuild if the largest owner rank
needs more storage for the selected mesh, upstream population and MPI
layout.

The runtime deck selects the field solver in `ecsim_method: full_orbit`.
For composite nodal set `method = composite-nodal` and remove the
`native_source: ecsim` block. Both routes use the comoving source in
the example comparison. For a hybrid build use `-openmp=on` and select
the existing OpenMP and GMRES solver blocks. With Open MPI and the GNU
OpenMP runtime the tested launch uses `OMP_NUM_THREADS=2`,
`OMP_DYNAMIC=false`, `OMP_MAX_ACTIVE_LEVELS=1` and
`OMP_PROC_BIND=false` with `mpiexec -n 2 --map-by slot:PE=2 --bind-to core`.
MPI assigns two cores to each rank for its worker team.
[Execution settings](../src/pic/ecsim/SETTINGS_OPTIMIZATIONS.md)

The application reuses the wind adapter from the linked verification
driver. That adapter initializes the common AMPS mesh and mover,
specifies the initial and reservoir distributions, and advances the
state through `PIC::TimeStep`. The two bounded solver routes share the
production particle exchange and analytic surface callback.
[Shared adapter](../test/srcGCUniformOscillation/bounded_wind_comparison.h)

Use `field_boundary = characteristic` for steady incident fields with
outgoing perturbations and `reservoir_faces` to select the active particle
reservoirs. `characteristic_faces` restricts the characteristic closure
to a list of faces and fixes the electric field on the others. The
`bounded_magnetic: ecsim` block selects the magnetic field the particles
see at the box wall (`boundary`, `ghost`). Optional wall treatments
(`refill_*`, `relax_*`, `periodic_axes`) stop the field growth next to
fixed side faces; they are experimental and off by default. The shipped
smoke uses pinned fields and the x-max reservoir.
[Boundary equations and configuration](BOUNDARIES.md) ·
[which combination to use](BOUNDARIES.md#choosing-the-set-up) ·
[wall treatments](BOUNDARIES.md#wall-treatment-library-experimental-added-2026-12-28)

Run the sampling arithmetic checks from the repository root. The checks
use two marker weights, a large common drift, known surface and histogram
bins, and a prescribed virtual track.

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror \
  srcMoonPlasma/tools/check_sampling.cpp -o /tmp/moon-plasma-check-sampling
/tmp/moon-plasma-check-sampling
```

## Physical runtime parameters

Set these keys inside `#begin lunar_wind: setup`. Vectors contain three
space-separated components in the fixed, right-handed Moon-centred
simulation frame. The sphere and the refinement cube share the box
centre. The defaults represent the reduced numerical benchmark.

| Key | Default | Meaning |
|---|---:|---|
| `body` | `on` | Absorbing sphere. Select `off` for an empty-domain control. |
| `radius_km` | 1,737.4 | Radius of the sphere in km. |
| `box_width_km` | 13,584 | Side length of the cubic simulation domain in km. |
| `refined_width_km` | 6,792 | Side length of the central 2:1 patch in km. Zero selects a uniform grid. A patch side must span an even number of whole coarse blocks and leave coarse cells at the walls. A sphere in the patch needs clearance for the charge deposition stencil. |
| `base_cells` | 16 | Coarse cells per axis. Must be a power of two from 16 through 512 and fit the shared signed-index range after refinement. Larger runs require enough memory for fields and particles. |
| `steps` | 20 | Number of complete field and particle advances. |
| `population_observer_steps` | 0 | Last physical push recorded by the read-only particle and field replay in an MPI-only development run. Use an integer from 0 through `steps`. Zero disables the observer. Keep population control and charge relocation off. Use trajectory absorption for a sphere. See the [recorder and audit guide](../test/particle_population/wind_observer.md) for file sizes, limits and checks. |
| `population_observer_start_state` | 0 | Completed physical state used as the first snapshot. Zero records from launch. A positive value must precede `population_observer_steps`. Either a body-free run or a trajectory absorber can supply a late tape. Each rank records the physical bounds in its `population_window_v1` receipt. |
| `step_s` | 0.1 | Fixed global timestep in seconds. |
| `density_cm3` | 0.00020027698558307638 | Upstream number density per species in cm⁻³. Protons and electrons start with equal represented number. |
| `wind_km_s` | `-300 0 0` | Common bulk solar-wind velocity in km/s. |
| `imf_nt` | `0 1.5 0` | Ambient magnetic field in nT. |
| `electron_temperature_k`, `ion_temperature_k` | 60,000 each | Isotropic Maxwellian temperatures in kelvin. Each velocity component has standard deviation `sqrt(k_B T / m)`. Zero gives a cold distribution. |
| `ion_electron_mass_ratio` | 16 | Proton-to-electron mass ratio. The simulation electron mass is the physical proton mass divided by this value. |
| `light_speed_km_s` | 3,000 | Electromagnetic propagation speed. Use 299,792.458 km/s for physical light speed. |
| `markers_per_fine_cell` | 8 | Initial markers per species per fine-cell volume. A coarse cell in the AMR run carries eight times this number at the same particle weight. |
| `seed` | 8054 | Unsigned 64-bit launch and injection key. |

The solver cube spans four dimensionless length units, so the length
unit is the box side divided by four. The speed unit equals the chosen
light speed and the time unit is their ratio. For singly charged
protons with normalized charge and mass both equal to one, construct
the scales from the SI gyrofrequency and plasma frequency using
`t0 = L0 / c_sim`.

```text
B_code = (e B_SI / m_p) t0
4π n_code = (ω_pi t0)^2
ω_pi^2 = n_SI e^2 / (ε0 m_p)
E_SI = −U_SI × B_SI
```

The electric scale is the magnetic scale times the light speed used
in the simulation. Particle weights carry normalized number density
times normalized volume. Multiply a weight by the density unit times
the cubed length unit to recover represented physical particle number.
The startup receipt records these scales, the resolved model inputs,
the time step in code units, plasma and gyro frequencies, the physical
and simulated inertial lengths, thermal travel, thermal gyroradius
and Debye length relative to the fine-cell width. Use these to plan
resolution studies. The nonrelativistic configuration guard requires
the bulk speed plus six times the larger thermal standard deviation
to be below the selected light speed.

## Verification scope

Published comparison and spacecraft validation require their own
physical input, resolution and instrument checks. The runtime example
is a numerical setup test. The existing exosphere application,
`srcMoon`, uses a separate configuration and qualification roadmap.
[Development evidence](../test/srcFastWave/P3_LUNAR_DEVELOPMENT.md) ·
[Event validation plan](../src/pic/ecsim/ARTEMIS_LUNAR_WAKE_VALIDATION_PROPOSAL.md)

## Scientific output

The executable writes samples at startup, every `sample_every` pushes
and the last accepted step. Coordinates use metres relative to the
Moon's centre in the fixed model frame. Velocities use m/s, fields use T
and V/m, and times count seconds from launch. Density is the represented
particle number divided by the full cell volume, including in a cut
exterior cell. Electron and proton temperatures use the weighted
variance about their own bulk velocity. The parallel variance uses the
local centre B direction. The perpendicular result is the average of
the other two degrees of freedom. An empty population has zero density
and undefined bulk velocity and temperature. Zero B makes the parallel
and perpendicular temperatures undefined.

| Output | Quantity |
|---|---|
| `plasma-STEP-rRANK.csv` | One row per owned leaf cell. Includes the simulation's centre B, corner-mean E, species moments, laboratory particle current and charge, and retained charge where enabled. |
| `plane-z0-STEP-rRANK.csv` | Same columns for cells containing the z = 0 plane. Enable with `sample_planes = on` in the lunar wind block. |
| `science-history.csv` | Global species kinetic energy and separate E and B energies at sample times. Uses the reduced-light-speed energy coefficient ε₀c² for B and the solver's corner-lumped quadrature for E. |
| `surface-STEP.csv` | Trajectory contacts accumulated in 24 longitude × 12 equal-`z/r` bins. Fluence is the integrated represented number per unit area per species. Difference two sampled fluences and divide by elapsed time for the mean collection flux. |
| `spectrum-STEP.csv` | Whole-domain distribution of velocity along the nominal wind, with 64 bins and two overflow bins. Specify the positive half-range in km/s using `histogram_max_km_s`. Zero disables the spectrum. |
| `probe-STEP-rRANK.csv` | Virtual trajectory sample in its owning physical cell. Set `probe_file` to a whitespace-delimited file of `t_s x_m y_m z_m` with strictly increasing model time. Paths are relative to the run directory. The position is linearly interpolated inside the specified time interval. Values are from the containing cell, and out-of-domain samples are marked in the science history. |
| `boundary-flux.tsv` | Inward and outward per-step particle counts, solver weights, signed charge, momentum and kinetic energy by species and face. |
| `field-boundary-work.tsv` | Outgoing perturbation field work by face in Gaussian solver units. |

The snapshot Gauss column uses the area-integrated corner field,
ε₀∇·E, minus cell-binned mobile charge and the available retained
charge. The mobile charge uses a cell histogram. The solve residual and
the field and source work checks use their own discrete operators and
are recorded in the run log. The surface store is a diagnostic source.

Convert a snapshot to VTK for ParaView or extract a line at fixed
`y,z`. Use the position and velocity columns directly for numerical
profiles. The virtual observer reports model moments in the fixed frame.
It has no instrument response or spacecraft calibration.

```sh
python3 srcMoonPlasma/tools/view_snapshot.py run/moon-plasma-smoke 5 wake.vtu
python3 srcMoonPlasma/tools/view_snapshot.py run/moon-plasma-smoke 5 centreline.csv
```

## Compact verification

`verify_pilot.py` launches a trajectory-absorber case through both
solvers with each field closure. It also checks rejection of a patch
whose faces do not lie on coarse block boundaries. The scorer checks
the true residual, work balance, snapshot density scale, particle
census across contacts and outer boundaries, volume coverage, surface
fluence and velocity histograms. It saves each command, run log and
the hashes of the runtime deck, executable and virtual trajectory file.

```sh
python3 srcMoonPlasma/tools/verify_pilot.py ./amps input/moon-plasma.in \
  test_output/gc_pic/lunar-pilot-verification --revision "$(git rev-parse HEAD)" --ranks 4
```

## Long-duration fixed AMR campaign

The campaign uses the reduced C16 inputs, a 2:1 central patch in the
13,584 km box, steady characteristic fields, and thermal reservoirs on
all six faces. All streams share a 0.1 s step and seed 8054. The full run
covers 1,800 pushes and samples every 20. The four MPI jobs use separate
four-core affinity masks. The launcher checks source and executable
hashes and preserves the exact runtime decks.

| Stream | Field path | Sphere | Markers per fine cell per species |
|---|---|---|---:|
| A | Constrained native ECSIM | Absorbing | 8 |
| B | Composite nodal | Absorbing | 8 |
| C | Constrained native ECSIM | Absent | 8 |
| D | Constrained native ECSIM | Absorbing | 16 |

Prepare and run from the AMPS root. The build directory must contain the
verified `amps`, `amps.sha256`, `source-revision`,
`source-overlay.sha256` and assembled compile deck. The launcher reads
the tested Linux CPU topology and starts the four local Open MPI jobs
concurrently. An output path is single use.

```sh
build=test_output/gc_pic/moon-plasma-pilot.fqJ0A75S
campaign=test_output/gc_pic/new-moon-wake-campaign
python3 -B srcMoonPlasma/tools/run_wake_campaign.py prepare "$build" input/moon-plasma.in "$campaign"
python3 -B srcMoonPlasma/tools/run_wake_campaign.py run "$campaign"
```

The supervisor records per-stream exit statuses, then runs the analysis
under `analysis/`. To read the completed prefix of active streams or
replay completed streams, use the same analyzer.

```sh
python3 -B srcMoonPlasma/tools/analyze_wake_campaign.py "$campaign" --partial
python3 -B srcMoonPlasma/tools/analyze_wake_campaign.py "$campaign"
```

The analyzer uses the verification limits of 1e-10 for scaled solver
residual and 2e-11 for both work defects. It checks the exact fixed
mesh and snapshot cadence, face and surface particle accounting, the
constant represented weight, and the spectrum total at every analyzed
sample. The report includes regional density, wind-aligned velocity,
temperature and field histories, plus per-stream comparisons with A
at the same saved time. Downstream profiles use plane cuts perpendicular
to x. The half-density area radius is the radius of a circle with the
same area as selected cells below half the incident ion density within
1.5 lunar radii of the wind axis. The final two windows each span a
45.28 s wind transit. Their means and time spread are descriptive.
Record the wake ion marker census alongside density. A field-solver
comparison and an 8-to-16 marker sensitivity run give numerical evidence
for the reduced case.

## Nightly lunar wake regression

The nightly case advances the absorbing Moon for 60 simulated seconds
with a 0.1 s step and saves a sample every 10 s. It uses the common
fixed-AMR comparison geometry, outgoing perturbation fields, thermal
reservoirs on all six faces, and analytic trajectory absorption. Each run
uses eight markers per fine-cell volume per species and one worker per
MPI rank, with deterministic ordering of received particles. The deck
is [moon-plasma-nightly.in](../input/test/moon-plasma-nightly.in).

| Make target | Field solver | References (MPI ranks) |
|---|---|---|
| `test_moon-plasma-native` | Constrained native ECSIM | 4, 8 |
| `test_moon-plasma-nodal` | Composite nodal | 4, 8 |

As in the other nightly tests, the run uses the launcher `$(MPIRUN)`,
and the check selects the reference by the number N of MPI processes
that ran (the `wake/PT/thread=*.log` files):
`output/test_moon-plasma-<solver>/verified_series.json.ref_np<N>` in
SWMF_data. References exist for 4 and 8 ranks. Another rank count
gives a "reference ... is missing" result. In a normal configured
nightly checkout, generate `Makefile.test` from `MakefileTest/Table`
if the target is missing, then run, for example,
`make test_moon-plasma-native MPIRUN="mpirun -np 4"`.
The run saves its input, launch manifest, exit status, solver log and
sampled fields and particles under the target's `wake/` directory.
Each check writes a nonempty `.diff` on failure.

The checker verifies all 600 solves, each saved mesh and marker
census, outgoing field work, and the absorption, boundary flux,
represented weight and spectrum budgets. It compares the 10 s sample,
three consecutive 20 s means and cumulative impacts against the
[rank-specific reference](test/reference/README.md). These references
track a numerical regression for the reduced benchmark. Observational
validation requires its own evidence.

## Experimental control of the wind ion population

Keep `particle_population = none` for ordinary lunar runs. The [Phase 5 comparison](../test/particle_population/phase5.md) uses this application with the sphere disabled, fixed central refinement, both field solvers, conservative AMR weight transport, a relative current and prescribed boundary data. Only an explicit `population_experiment: ecsim` block can authorize the restricted live ion operation. The run records both physical boundary flux and controller activity. Changing the number of markers can leave the represented density unchanged. See the [body-free settings](../src/pic/ecsim/SETTINGS.md#7-body-free-wind-experiment).

The [Phase 6 experiment](../src/pic/particle_population/README.md#phase-6--trajectory-absorber)
uses the C16 nightly geometry. Explicitly set `body = on` in the setup
block and `particle_geometry = trajectory` in the sphere material block.
Use the 1,737.4 km absorbing sphere with relative permittivity 1. Select
`sphere-baseline` for a read-only census with `particle_population = none`.
Only the two active modes accept the restricted adaptive ion policy.
`sphere-continuous` attempts a merge sweep after every push and
`sphere-impulse` stops after the first globally successful sweep. Use
one worker per MPI rank. Keep Gauss relocation and the detailed replay
observer off during these experiments.

A late OFF recording takes its first snapshot after the selected physical push. For example `population_observer_start_state = 400` and `population_observer_steps = 401` in the setup block save state 400, one full transport interval, and state 401. The replay numbers the two states 0 and 1. Check `population_window_v1-rN.tsv` on each rank to recover their physical labels. Sampling, solver clocks, seed keys and the dynamics continue from launch with no restart.

To record that window, omit the experiment block and use the ordinary
`none` policy. With a trajectory sphere, state 0 on the tape includes the
charge retained in the first 400 pushes. Compare each centre's change
in `retained_density` times its full Cartesian cell volume with the signed
tap sum in `population_contact_v1-rN.tsv` for the new interval. Use solver
units in this identity. The cumulative `WIND_SPHERE_STEP` log keeps its
physical push numbers throughout.
