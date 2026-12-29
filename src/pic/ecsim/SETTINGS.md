# Setting up an ECSIM or GC+ECSIM model in AMPS

This guide is a complete walk-through for setting up, building and running a simulation with the ECSIM implicit
field solver. It covers two models:
- **ECSIM:** all particles are full-orbit.
- **GC+ECSIM:** some species, normally the electrons, are guiding centres.

It covers every setting the user controls, where each one is made, the required order of calls in the driver
program, and the checks that stop a misconfigured run.

Companion documents:
- [README.md](README.md): the discrete equations (§1), internal units (§2), the deposit contract and the GC
  response (§3), the linear-solver control (§5), and the theory of the spatial filters;
- [../gyro/README.md](../gyro/README.md) and [../gyro/STATUS.md](../gyro/STATUS.md): the guiding-centre model and
  its verification status.

Notation: `ECSIM::` stands for `PIC::FieldSolver::Electromagnetic::ECSIM::`. File references are relative to the
AMPS root unless they start with a name from this directory (for example `spatial_filter.cpp`) or from `src/pic`
(for example `pic_field_solver_ecsim.cpp`).

> **Status.** The production full-orbit solver defaults to the laboratory current. Its optional
> comoving current is experimental and has been tested in a periodic, uniformly loaded solar wind.
> GC+ECSIM is also experimental and requires explicit permission at the first deposit (section 10.3).
> For moving-plasma results and the scope of each configuration, see section 15 and the
> [full-orbit current comparison](#measured-sw-1-operating-point).

For the current choice of field discretizations, runtime blocks and supported
geometries, see [Field solver components and selection](#18-field-solver-components-and-selection).

## Contents

1. [The model](#1-the-model)
2. [Workflow at a glance](#2-workflow-at-a-glance)
3. [Where each setting lives](#3-where-each-setting-lives)
4. [The application input file](#4-the-application-input-file)
5. [The application source directory](#5-the-application-source-directory)
6. [Configuring and building](#6-configuring-and-building)
7. [The driver program, step by step](#7-the-driver-program-step-by-step)
8. [Guiding-centre species](#8-guiding-centre-species)
9. [What one time step does](#9-what-one-time-step-does)
10. [Running](#10-running)
11. [Output and diagnostics](#11-output-and-diagnostics)
12. [Optional GC features: lagged dB/dt, inlet, marker identifiers](#12-optional-gc-features-lagged-dbdt-inlet-marker-identifiers)
13. [Coupled operation (FLUID coupler)](#13-coupled-operation-fluid-coupler)
14. [Checks that stop a run](#14-checks-that-stop-a-run)
15. [Limitations and status](#15-limitations-and-status)
16. [Checklists and common mistakes](#16-checklists-and-common-mistakes)
17. [Reference set-ups](#17-reference-set-ups)
18. [Field solver components and selection](#18-field-solver-components-and-selection)
    - [Select the method and executable](#182-select-the-field-method-in-a-supported-driver)
    - [Tune GMRES and preconditioning](#183-linear-solvers-and-preconditioners)
    - [Run a controlled tuning comparison](#186-tune-a-run-with-controlled-comparisons)
    - [Configure the bounded native AMR wind](#experimental-fixed-amr-native-assembly)
    - [Set up particle number control](#setting-up-particle-number-control)
    - [Set the boundary conditions of a bounded wind: field solver and particles](#boundary-conditions-of-a-bounded-wind-field-solver-and-particles)

[Optional full-orbit comoving current](#optional-full-orbit-comoving-current)

[Four full-orbit SW-1 setups: moving or at rest, laboratory or comoving current](#four-full-orbit-sw-1-setups)

[SW-1 with a prescribed charge perturbation, comparing advective and local-smoothed currents](#prescribed-charge-perturbation-for-the-full-orbit-wind-test)

[Unseeded SW-1 wind: setting up the six runs and measuring work by wavelength](#recording-the-work-at-every-wavelength)

---

## 1. The model

ECSIM solves the θ-implicit Maxwell system for the electric field at t^{n+θ}, using a current and a mass matrix
deposited from the particles ([README.md](README.md) §1).

**Native grid:** E lives on cell corners and the default B layout uses cell centres. GC requires centre-based B.
The verification backends use their own field spaces, described in [section 18](#18-field-solver-components-and-selection).

**One time step** (section 9 gives the exact order):
1. Solve for E^{n+θ} with GMRES.
2. Advance B to B^{n+1}, then E to E^{n+1}.
3. Push the particles with E^{n+θ} and B^n.
4. Deposit the new current Ĵ and mass matrix M for the next step.

**Two kinds of species:**

| Species kind | Marker state | Push | Deposit |
|---|---|---|---|
| Full-orbit | x, v (x half a step ahead of v) | `PIC::Mover::Lapenta2017` | the rotation α of that push |
| Guiding centre (GC) | X, v∥, μ | `PIC::GYROKINETIC::Mover_ECSIM_Implicit` | the implicit GC response V̂ + A·E^{n+θ} ([README.md](README.md) §3.1) |

**What makes a run GC+ECSIM.** GC+ECSIM is the same ECSIM solver in a build that compiles the GC code
(`_PIC_GYROKINETIC_MODEL_MODE_` ON), with one or more species flagged as GC. The flag of a species selects both its
push and its deposit, so for GC species the two always match. For full-orbit species, the push comes from the input
file and must be `Lapenta2017` (section 4.2).

---

## 2. Workflow at a glance

1. **Write or copy an application input file** `input/test/<name>.input` (section 4). It selects ECSIM, the units,
   the domain topology, the mover, the species and, for GC, the GC build options.
2. **Write the application source directory** named by `ProjectSourceDirectory=` (section 5): a `makefile`,
   `main.cpp` (the driver), `main_lib.cpp` and an optional `.dfn` header.
3. **Configure and build** (section 6):
   ```bash
   ./Config.pl -application=test/<name> -amps-test=off -spice-path=nospice -spice-kernels=nospice \
               -link-option=./share/lib/libSHARE.a
   make share_lib
   make -j16 amps
   ```
4. **In the driver** (section 7): build the mesh; set the time step, the boundaries and the particle weights; choose
   the GC species; set the solver options; set the initial fields; load the particles; optionally install a spatial
   filter; then call `PIC::TimeStep()` in a loop.
5. **Run** from a separate run directory (section 10): `mpiexec -n 4 ./amps`. For GC, allow the experimental
   coupling.
6. **Check the start-up lines and the per-step output** (section 11).

The quickest start is to copy a reference set-up (section 17) and change it.

---

## 3. Where each setting lives

**Kinds of setting.** Settings come in five kinds:
- **application input file:** applied when the code is configured; changing one needs a re-configure and rebuild;
- **`Config.pl` options:** also applied at configure time;
- **driver code:** needs a rebuild;
- **run-time filter file:** read by a driver that supports it;
- **environment variables.**

**Model settings:**

| Setting | Where | Default |
|---|---|---|
| ECSIM field solver | input file: `define _PIC_FIELD_SOLVER_MODE_ _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_` | field solver off |
| Storage units (SI or normalized) | input file: `define _PIC_FIELD_SOLVER_INPUT_UNIT_ …` | SI |
| Periodic or bounded domain | input file: `define _PIC_BC__PERIODIC_MODE_ …` | — |
| Full-orbit mover | input file, `#main`: `MoverIntegratorMode=` | `Direct` (field-free) |
| Current used by Maxwell's equations | build input or collective driver override through `ECSIM::ComovingCurrent::Configure` | laboratory current ([selection and requirements](#optional-full-orbit-comoving-current)) |
| Time-step mode | input file, `#main`: `TimeStepMode=` | species-dependent **local** step |
| Species and their masses and charges | input file, `#main`: `SpeciesList=`; `input/species.input` | — |
| Mesh block size, ghost cells, mesh type | input file, `#General`: `BlockCells=`, `GhostCells=`, `MeshType=` | 5 cells, 2 ghost cells, non-uniform |
| GC code compiled in | input file: `define _PIC_GYROKINETIC_MODEL_MODE_ _PIC_MODE_ON_` | OFF |
| GC magnetic pair, lagged dB/dt, inlet, marker IDs | input file: `define _PIC_GC_BM_PAIR_MODE_ …`, `_PIC_GC_DBDT_MODE_`, `_PIC_GC_INLET_MODE_`, `_PIC_GC_MARKER_ID_MODE_` | `PHASE1_P1_E`, OFF, OFF, OFF |
| ECSIM assembly, B location, grad-div stencil | input file: `define _PIC_ECSIM_MODE_ …`, `define _PIC_FIELD_SOLVER_B_MODE_ …`, `DivEDiscretization=`, `CorrectionFactorDivE=` | NEW assembly, centre B, 81-point stencil, `corrCoeff = 0` |

**Build settings:**

| Setting | Where | Default |
|---|---|---|
| AVX, CUDA, OpenMP (hybrid) | `Config.pl`: `-avx=`, `-cuda`, `-openmp=` | none, none, MPI only |

**Driver settings:**

| Setting | Where | Default |
|---|---|---|
| Domain, resolution, time step, particle weights | driver | — |
| Field boundary conditions (bounded domain) | driver: `PIC::FieldSolver::Electromagnetic::DomainBC`, `ECSIM::set*_BC` callbacks | faces unspecified, no callbacks |
| Initial fields | driver: `ECSIM::SetIC` callback | zero fields |
| Which species are GC | driver: `PIC::GYROKINETIC::SetGuidingCenterSpecies` | in a GC build: the electron species |
| GC polarization term | driver: `PIC::GYROKINETIC::Implicit::PolarizationEnabled` | `true` |
| θ | driver: `ECSIM::theta` | 0.5 |
| Native linear solver | `linear_solver: ecsim` selects the GMRES implementation and sets iteration and restart limits where the driver reads it. The driver sets tolerance, preconditioner and residual policy through `ECSIM::LinearSolverSettings`. | GMRES, 1e-6, 30, 0, none, report |
| div E correction | driver: `ECSIM::DoDivECorrection`. **FLUID coupler only**; it stops any other run | `false` |
| Permission for GC with ECSIM | driver: `ECSIM::AllowExperimentalGuidingCenterCoupling`, or environment `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1` | not allowed |
| Spatial filter | driver: `ECSIM::SpatialFilter::Configure`; a run-time file only if the driver reads one | `off` |

**Fixed in the native code:**

| Setting | Value |
|---|---|
| Spatial order of the field stencils | second order; cannot be selected (section 4.5) |
| Particle shape | cloud-in-cell corner weights; with `S2_CENTRE`, quadratic B-spline for the GC magnetic gather |

---

## 4. The application input file

### 4.1 How the file is found and processed

- **Selection and copying.** `./Config.pl -application=test/<name>` selects `input/test/<name>.input`.
  - The name is **lower-cased** (`Config.pl:185`), so use lower-case file names.
  - `Config.pl` copies `input/test/<name>.*` and `input/species.input` into the AMPS root (`Config.pl:220`). The
    build reads those root copies.
  - Edit the files under `input/`, not the root copies, which are overwritten.
- **Assembly.** `make amps` runs `ampsConfig.pl`. It assembles the input, resolving `#include`, and writes the
  result to `<name>.input.Assembled` in the root. Read that file to see exactly what was parsed.
- **`#include <path>`** opens the path relative to the AMPS root, not relative to the including file
  (`ampsConfig.pl:555-563`). For example, `#include input/test/gc-application-screen-norm.input`.
- **Section order.** `#main` must come first, then `#include species.input`, then `#General` and the other
  blocks. Several `#General` blocks are allowed; later `define` lines win.
- **Syntax.** Keys are case-insensitive, `!` starts a comment, and in `#General` the characters `= , : ( )` act
  as separators. An unrecognized key in `#main` or `#General` stops configuration.

### 4.2 `#main` keys

| Key | Values | Notes for ECSIM |
|---|---|---|
| `SpeciesList=` | species names from `species.input`, comma-separated | The position becomes the species index `_<NAME>_SPEC_`. In a GC build only the species named `ELECTRON` is GC by default |
| `MoverIntegratorMode=` | `Direct`, `ForceFreeCutSurface`, `ForceCutSurfaceFirstOrder`, `ForceCutSurfaceSecondOrder`, `Boris`, `Boris-relativistic`, **`Lapenta2017`**, `Markidis2010`, `GuidingCenter`, `FieldLine` | Use `Lapenta2017` for the full-orbit ECSIM deposit. The comoving source and opt-in solver audit check the actual mover dispatch. Ordinary laboratory runs outside that scope still depend on the application selecting a compatible push. `GuidingCenter` selects the legacy explicit GC mover. |
| `TimeStepMode=` | `SingleGlobalTimeStep`, `SpeciesGlobalTimeStep`, `SingleLocalTimeStep`, `SpeciesLocalTimeStep` | **Use `SingleGlobalTimeStep`.** The default is species-dependent local stepping. The GC push requires its interval to equal `ECSIM::dtTotal` (`gyro/gyro_mover.cpp:1156-1160`); the spatial filter and the threaded and GPU movers require one global step |
| `ParticleWeightMode=` | `SingleGlobalParticleWeight`, `SpeciesGlobalParticleWeight`, `SingleLocalParticleWeight`, `SpeciesLocalParticleWeight` | `SpeciesGlobalParticleWeight` (the default) is used by all ECSIM decks |
| `ParticleWeightCorrectionMode=` | `on`, `off` | `on` (the default) enables per-marker weight corrections; the GC inlet requires it |
| `CouplerMode=` | `off`, `fluid`, `swmf`, … | `off` for stand-alone runs. `fluid` is the SWMF fluid–PIC coupling (section 13) |
| `ProjectSourceDirectory=` | path from the AMPS root | the application source directory (section 5). A missing directory is copied silently as nothing |
| `makefile VAR=value` | any `Makefile.local` variable | The decks use `SOURCES`, `RUNDIR`, `MPIRUN` and `LINK_SWMF_SHARED_LIB=on`. Existing values are **not** overwritten, so they persist from earlier applications |
| `ExcludeModule=` | `ELECTRON_IMPACT`, `SPUTTERING`, `DUST`, `CHARGE_EXCHANGE`, `PHOTOLYTIC_REACTIONS`, `EXOSPHERE`, `SURFACE`, `RESONANCE_FLUORESCENCE` | The ECSIM decks exclude all physics modules they do not use |
| `DebuggerMode=` | `on`, `off` | `off` for production runs |
| `ForceRepeatableSimulationPath=` | `on`, `off` | `on` fixes the particle exchange order and the load balancing for reproducible runs |
| `ErrorLog=`, `Prefix=`, `DiagnosticStream=`, `OutputDirectory=` | file and directory names | error-log file, message prefix, log directory (`PT` in the decks) and output directory (`PT/plots`). **The contents of the log and output directories are deleted at start-up** (section 10.1) |
| `StdoutErrorLog=` | `on`, `off` | print error messages on the screen |
| `TrajectoryIntersectionWithBlockFaces=` | `on`, `off` | the decks set `on` |
| `WorkingSourceDirectory=`, `SourceDirectory=` | — | **ignored**. The build tree is always `build/` (`ampsConfig.pl:23`, `:917-931`) |

### 4.3 `species.input`: masses and charges

`input/species.input` holds one block per species:

```text
#species
#component=ELECTRON
  mass=_ELECTRON__MASS_        ! C++ expression in kg; _AMU_ and _ELECTRON__MASS_ are predefined
  charge=-1                    ! in elementary charges
...
#endspecies
```

- Names are matched to `SpeciesList` without regard to case.
- A listed species without a block stops configuration ("Cannot find physical parameters").
- To add a species, add a block to `input/species.input` and re-run `Config.pl -application`. An example is
  `25thELECTRON` (mass `0.04*_AMU_`), used by `input/test/fast-wave.input`.
- A driver may still change a mass at run time with `PIC::MolecularData::SetMass(m, spec)` before
  `PIC::Mover::Init()`. The SW-1 driver does this to set a reduced mass ratio.
- In a GC build only the species named `ELECTRON` is GC by default. A differently named electron species is
  full-orbit unless the driver flags it.

### 4.4 `#General` keys

| Key | Values | Notes |
|---|---|---|
| `define MACRO VALUE` | any macro of `src/pic/picGlobal.dfn` | appends `#undef/#define` (`ampsConfig.pl:2119`). **Names are not checked**: a misspelled macro is accepted silently and the intended switch keeps its default |
| `MeshType=` | `uniform`, `non_uniform` | **Use `uniform`.** The deck comment `!uniform,non-uniform` is wrong; `non-uniform` stops configuration. Default: non-uniform |
| `BlockCells=x,y,z` | cells per block per axis | default 5. Each must be even when `#interface` sets `cell_centered_linear_interpolation_mode=amps`. Choose it so that the domain is 2 blocks per axis (section 7.2) |
| `GhostCells=x,y,z` | ghost cells per side | the decks use `1,1,1`; `S2_CENTRE` needs at least 1 |
| `MaxMeshRefinmentLevel=` | integer | the decks use 12 |
| `EnforceRequestedMeshResolution=` | `on`, `off` | the decks use `off` |
| `RequestedParticleBufferLength=` | markers per rank | the per-rank particle buffer. **It must hold every marker of the rank**; the decks use 200000–600000 |
| `DivEDiscretization=` | `default`, `YuXi` | the grad-div stencil: 81 or 375 points (`_PIC_STENCIL_NUMBER_`) |
| `CorrectionFactorDivE=` | finite number in [0,1] | Sets the weight of the extended grad-div taps. Default 0. At matrix assembly a value above 1e−6 requires the 375-point layout. The small allowance follows the FLUID convention. The full-orbit comparison checks the assembled coefficient for exactly zero. |
| `MultiThread ThreadNumber=N` | integer | `_PIC_NUMBER_STD_THREADS_` (default 4) for the threaded mover and deposit |
| `DomainBoundaryParticleIntersection=` | `delete`, `SpecularReflection`, `PeriodicCondition`, `user-defined` | what happens to a particle leaving a bounded domain. **Keep `delete`** (the default): `Lapenta2017` and the GC push accept only deletion (section 7.10) |
| `InitialSampleLength=`, `FirstPrintedOutputFile=` | integers | sampling-cycle length and the first output file written (section 11.3) |
| `ReferenceInjectionParticleNumber=`, `TestRunTotalIteration=` | integers | not used by ECSIM drivers |

### 4.5 Field-solver macros (`define` in `#General`)

| Macro | Values (default first) | Meaning |
|---|---|---|
| `_PIC_FIELD_SOLVER_MODE_` | `_PIC_FIELD_SOLVER_MODE__OFF_`, `_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_` | selects ECSIM |
| `_PIC_FIELD_SOLVER_INPUT_UNIT_` | `_PIC_FIELD_SOLVER_INPUT_UNIT_SI_`, `_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_` | storage units (section 7.3) |
| `_PIC_BC__PERIODIC_MODE_` | `_PIC_BC__PERIODIC_MODE_ON_`, `_PIC_BC__PERIODIC_MODE_OFF_` | periodic or bounded domain |
| `_PIC_ECSIM_MODE_` | `_PIC_ECSIM_MODE_NEW_`, `_PIC_ECSIM_MODE_LEGACY_` | matrix and RHS assembly. NEW is required by the spatial filter. LEGACY exists for comparison (`input/test/fast-wave--legacy-ecsim.input`) |
| `_PIC_ECSIM_COMOVING_CURRENT_` | `_PIC_MODE_OFF_`, `_PIC_MODE_ON_` | default Maxwell current at startup. OFF selects laboratory current and ON selects the smoothed local comoving current for full-orbit particles. Both NEW and LEGACY RHS assembly implement the selection |
| `_PIC_FIELD_SOLVER_B_MODE_` | `_PIC_FIELD_SOLVER_B_CENTER_BASED_`, `_PIC_FIELD_SOLVER_B_CORNER_BASED_` | where particles read B. GC and `S2_CENTRE` require centre-based B. The fluid-coupler decks use corner-based B |
| `_PIC_MOVER__MPI_MULTITHREAD_` | `_PIC_MODE_OFF_`, `_PIC_MODE_ON_` | threaded mover (section 7.10) |
| `_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_` | `_PIC_MODE_OFF_`, `_PIC_MODE_ON_` | threaded deposit; uniform mesh only |
| `_PIC_MATMUL_MPI_MULTITHREAD_` | `_PIC_MODE_OFF_`, `_PIC_MODE_ON_` | threaded matrix–vector product |
| `_PIC_PARTICLE_MOVER_LEGACY_SETTINGS_` | `_PIC_MODE_ON_`, `_PIC_MODE_OFF_` | ON: the full-orbit mover is the `MoverIntegratorMode` macro. OFF: the driver installs a mover callback |
| `_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_` | `_PIC_MODE_OFF_`, `_PIC_MODE_ON_` | per-species corner moments (used by the fluid decks) |
| `_PIC_SAMPLING_MODE_` | ON, OFF | the ECSIM decks turn the generic sampling OFF; it is needed for the automatic field output (section 11.3) |
| `_PIC_EMERGENCY_LOAD_REBALANCING_MODE_` | ON, OFF | the decks turn it OFF to keep the decomposition fixed. GC centre halos and the spatial filter assume a fixed decomposition |
| `_PIC_LINEAR_SOLVER_MODE_` | — | **no effect** (its only use is commented out). The decks set it ON; it can be omitted |

**The spatial order cannot be selected.** The field operator uses the compact second-order Laplacian and grad-div
stencils, optionally blended with the 375-point grad-div stencil, and a face-averaged curl. The higher-order stencil
files in this directory (`curl_b_*_order.cpp`, `grad_div_e_*_order.cpp`, `laplacian_all_orders.cpp`) are built
but used only by `test/srcStencilTest`.

AMPS ECSIM has no input switch for an upwind electric or magnetic field update.
The comoving-current option selects the Maxwell source. It retains the existing Faraday curl.

### 4.6 GC macros

**Required for GC+ECSIM:**

```text
  define _PIC_GYROKINETIC_MODEL_MODE_ _PIC_MODE_ON_
  define _USE_PARTICLE_V_PARALLEL_NORM_ _PIC_MODE_ON_
  define _USE_MAGNETIC_MOMENT_ _PIC_MODE_ON_
```

- `_PIC_GYROKINETIC_MODEL_MODE_` compiles the GC branches. When it is OFF, every species is full-orbit.
- Without the v∥ slot, compilation stops with an `#error` (`pic_field_solver_ecsim.cpp:2252`). Without the μ slot,
  the GC push stops the run (`gyro/gyro_mover.cpp:1114-1117`).

**`_PIC_GC_BM_PAIR_MODE_`** selects how GC markers see B and how their magnetization current is deposited:

| Value | Magnetic gather at the marker | Magnetization current | Use |
|---|---|---|---|
| `_PIC_GC_BM_PAIR_MODE__PHASE1_P1_E_` (default) | trilinear B from centres; ∇B by centred half-cell differences, one-sided at domain faces | corner cloud-in-cell dipole deposit inside `ProcessCell` | Phase-1 legacy pair. ∇B is not the adjoint of the deposit, so the pointwise work mismatch is first order in h |
| `_PIC_GC_BM_PAIR_MODE__S2_CENTRE_` | quadratic B-spline on the 27 nearest centres, with its exact derivative (`gyro/gc_bm_stencil.h`) | the same weights deposit the centre moment −μwb; a centre halo reduces it, and J_M = c Cᵀ M is scattered to corners (`gc_magnetization.h`) | Second order and energy-consistent. **Required** by every active spatial filter, by lagged dB/dt and by the inlet |

`S2_CENTRE` requires:
- a 3-D mesh;
- at least one ghost cell per side;
- centre-based B;
- no CUDA;
- the GC model;
- a uniform mesh with equal-width blocks (`gc_magnetization.h:85-88`, `pic_field_solver_ecsim.cpp:31`).

The design documents recommend S₂ on uniform meshes, and the GCV-02, GCV-01 v2 and GCV-04 gates pass with it. The
default remains the legacy pair until a decision changes it (`gyro/PHASE2_DESIGN.md`, `gyro/STATUS.md`). **For new
GC runs use `S2_CENTRE`.**

**Optional GC macros:**

| Macro | Values | Section |
|---|---|---|
| `_PIC_GC_DBDT_MODE_` | `_PIC_GC_DBDT_MODE__OFF_` (default), `_PIC_GC_DBDT_MODE__LAGGED_` | 12.1. Needs `S2_CENTRE` and the host deposit without AVX |
| `_PIC_GC_INLET_MODE_` | `_PIC_MODE_OFF_` (default), `_PIC_MODE_ON_` | 12.2. Needs a bounded domain and `S2_CENTRE` |
| `_PIC_GC_MARKER_ID_MODE_` | `_PIC_MODE_OFF_` (default), `_PIC_MODE_ON_` | 12.3 |

### 4.7 `#interface` and `#block`

The ECSIM decks contain:

```text
#interface
  cell_centered_linear_interpolation_mode=amps
  cell_centered_linear_interpolation_src=default
#endinterface

#block ../exosphere.pl
  SPICE=off
  define _TARGET_ _TARGET_NONE_
  addPhysicalModelHeader=<Application>.dfn
#endblock
```

- `addPhysicalModelHeader=` inserts `#include "<Application>.dfn"` at the end of `pic.h`, so every source file
  sees the application macros (section 5).
- `define` lines inside this block go to the exosphere model header, not to `picGlobal.dfn`.
- `_TARGET_NONE_` means no planetary target. With it, `Lapenta2017` uses the first registered internal sphere for
  particle absorption (section 7.9).

### 4.8 Complete examples

**Example A: full-orbit ECSIM, periodic, normalized units.**
[input/test/ecsim-uniform-oscillation-norm.input](../../../input/test/ecsim-uniform-oscillation-norm.input), driver
`test/srcECSIMUniformOscillation/`:

```text
#main
SpeciesList=H_PLUS,ELECTRON
DebuggerMode=off
ForceRepeatableSimulationPath=on
MoverIntegratorMode=Lapenta2017

makefile  SOURCES=src
makefile  RUNDIR=run
makefile  MPIRUN=mpirun -np 4
makefile LINK_SWMF_SHARED_LIB=on

ExcludeModule=ELECTRON_IMPACT
ExcludeModule=SPUTTERING
ExcludeModule=DUST
ExcludeModule=CHARGE_EXCHANGE
ExcludeModule=PHOTOLYTIC_REACTIONS
ExcludeModule=EXOSPHERE
ExcludeModule=SURFACE

ProjectSourceDirectory=test/srcECSIMUniformOscillation
TrajectoryIntersectionWithBlockFaces=on

ErrorLog=PT/amps_error.log
Prefix=AMPS
DiagnosticStream=PT
OutputDirectory=PT/plots
StdoutErrorLog=off

TimeStepMode=SingleGlobalTimeStep
ParticleWeightMode=SpeciesGlobalParticleWeight
ParticleWeightCorrectionMode=on
CouplerMode=off
#endmain

#include species.input

#General
  RequestedParticleBufferLength=200000
  FirstPrintedOutputFile=1000000
  define _PIC_SAMPLING_MODE_ _PIC_MODE_OFF_
  define _PIC_EMERGENCY_LOAD_REBALANCING_MODE_ _PIC_MODE_OFF_
  define _PIC_BC__PERIODIC_MODE_ _PIC_BC__PERIODIC_MODE_ON_

  MeshType=uniform
  BlockCells=4,4,4
  GhostCells=1,1,1
  MaxMeshRefinmentLevel=12
  EnforceRequestedMeshResolution=off

  define _TEST_MESH_MODE_ _UNIFORM_MESH_
  define _PIC_FIELD_SOLVER_MODE_ _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  define _PIC_FIELD_SOLVER_INPUT_UNIT_ _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
#endGeneral

#interface
  cell_centered_linear_interpolation_mode=amps
  cell_centered_linear_interpolation_src=default
#endinterface

#block ../exosphere.pl
  SPICE=off
  define _TARGET_ _TARGET_NONE_
  addPhysicalModelHeader=ECSIMUniformOscillation.dfn
#endblock
```

For SI storage units, change only the `_PIC_FIELD_SOLVER_INPUT_UNIT_` line (as in
`input/test/ecsim-uniform-oscillation-si.input`). The original deck also contains a few unused keys
(`WorkingSourceDirectory`, `SourceDirectory`, Nastran and trajectory settings) that are omitted here.

**Example B: GC electrons and full-orbit protons, periodic.**
[input/test/gc-application-screen-norm.input](../../../input/test/gc-application-screen-norm.input) is Example A
with its own source directory (`test/srcGCUniformOscillation`, header `GCUniformOscillation.dfn`), a larger
buffer, larger blocks, and these lines in `#General`:

```text
  RequestedParticleBufferLength=600000
  define _PIC_GC_BM_PAIR_MODE_ _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  define _USE_MAGNETIC_MOMENT_ _PIC_MODE_ON_
  define _USE_PARTICLE_V_PARALLEL_NORM_ _PIC_MODE_ON_
  define _PIC_GYROKINETIC_MODEL_MODE_ _PIC_MODE_ON_
  BlockCells=16,16,8             ! 2 blocks per axis: 32 x 32 x 16 cells
```

`MoverIntegratorMode=Lapenta2017` stays: it pushes the protons, and the GC electrons are routed to their own push.

**Example C: the same model in a bounded box.**
[input/test/gc-application-screen-bounded.input](../../../input/test/gc-application-screen-bounded.input):

```text
#include input/test/gc-application-screen-norm.input

#General
  define _PIC_BC__PERIODIC_MODE_ _PIC_BC__PERIODIC_MODE_OFF_
#endGeneral
```

The driver then sets the field boundary conditions (section 7.5).

---

## 5. The application source directory

`ProjectSourceDirectory=` names a directory that `ampsConfig.pl` copies into `build/main`. It holds:

| File | Required | Content |
|---|---|---|
| `makefile` | yes | Builds `mainlib.a` from `main_lib.o` (default target `lib`) and `main.a` from `main.o` (target `amps`); the top `Makefile` links `amps` from `main.a` and the AMPS library. It includes `../../Makefile.conf`. Add further `.cpp` files to its object lists; headers need nothing. Per-file flags are possible (`main.o: FLAGC_EXTRA += …`) |
| `main.cpp` | yes | the driver, with `main()` (section 7) |
| `main_lib.cpp` | yes (the makefile archives it) | In the ECSIM examples it holds only `Exosphere::` stub functions, which nothing links when `ExcludeModule=EXOSPHERE`. Copy it from an example |
| `<Application>.dfn` | if `addPhysicalModelHeader=` names it | application macros visible to every source file, for example `_UNIFORM_MESH_` and `_TEST_MESH_MODE_` in `ECSIMUniformOscillation.dfn` |
| other headers | no | included by `main.cpp`; found through `-I build/main` |

**Start from a copy** of `test/srcECSIMUniformOscillation/` (full-orbit) or `test/srcGCUniformOscillation/` (GC):
rename the `.dfn`, and keep the `makefile` and `main_lib.cpp`.

**Driver switches through the input file.** A `define NAME VALUE` line in `#General` can select code in the driver,
for example `define AMPS_APPLICATION_SCREEN 1`, which makes `test/srcGCUniformOscillation/main.cpp` run the SW-1
application screen.

---

## 6. Configuring and building

### 6.1 Commands

```bash
cd <AMPS root>
./Config.pl -install -compiler=gfortran,gcc        # once per checkout: Makefile.conf, Makefile.def, Makefile.test
./Config.pl -application=test/<name> -amps-test=off -spice-path=nospice -spice-kernels=nospice \
            -link-option=./share/lib/libSHARE.a
make share_lib                                     # share/lib/libSHARE.a
make -j16 amps                                     # writes ./amps in the AMPS root
```

### 6.2 `Config.pl` options

| Option | Effect |
|---|---|
| `-application=test/<name>` | selects and copies the input file (section 4.1) and writes `.amps.conf` and `Makefile.local` |
| `-amps-test=off` | normal build. `on` compiles in the nightly-test mode, which forces the debugger on |
| `-spice-path=nospice -spice-kernels=nospice` | no SPICE library; required unless SPICE is installed |
| `-link-option=./share/lib/libSHARE.a` | extra link input (the default value already) |
| `-avx=256`, `-avx=512`, `-avx=off` | AVX kernels. **GC runs need `off`**: the AVX deposit stops a run with GC species. `-no-avx-mover` disables only the AVX `Lapenta2017` path |
| `-cuda` | CUDA build. **Not for GC**: the device deposit and the GPU mover stop a run with GC species |
| `-openmp=on`, `-openmp=off` | hybrid MPI+OpenMP or MPI only (the default) |
| `-cpp-compiler=…`, `-compiler-option=…` | C++ compiler and extra compiler options |

### 6.3 What persists between configurations

- **`.general.conf`** (AMPS root) is an append-only list of macro overrides written by `-avx`, `-cuda` and similar
  options; the last definition wins. **A stale `-avx=256` from an earlier configuration stays in effect.**
  Inspect the file before building a GC application, or pass `-avx=off`.
- **`Makefile.local`** collects `makefile VAR=value` lines and option values. Existing values are not overwritten.
- **`make allclean`** removes `build/`, `amps`, the root input copies, `Makefile.local`, `Makefile.test`,
  `.amps.conf` and `.general.conf`. After it, run `./Config.pl -install` again.

### 6.4 When the build tree is regenerated

- `make amps` regenerates `build/` (fresh copy of `src/` and of the application source directory, full input parse)
  **only** when `build/` or `.last_input_info` is missing, or when the root input file's name or modification time
  changed (`ampsConfig.pl:49-67`, `:152-172`).
- **Edits to `input/test/<name>.input`** take effect only after `Config.pl -application` copies the file again.
- **Edits to `src/`, to included input files or to the application source directory** are not propagated into an
  existing `build/`. Remove it (`rm -rf build amps`) or re-run `Config.pl -application` and touch the input file.
- **Several applications from one checkout:** the tree holds one configuration at a time. Each
  `Config.pl -application=…` followed by `make amps` replaces `build/` and `./amps`.

---

## 7. The driver program, step by step

### 7.1 The complete call order

Lines marked `[GC]` are needed only for GC+ECSIM; `[bounded]` and `[periodic]` mark topology-specific calls.
Everything else applies to both models.

```cpp
#include "pic.h"
namespace ECSIM = PIC::FieldSolver::Electromagnetic::ECSIM;

double Resolution(double* x) { return 1.05*sqrt(3.0)*h; }    // requested cell diagonal (section 7.2)
double TimeStep(int spec, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) { return dt; }
void SetIC();                                                // initial fields (section 7.6)

int main(int argc, char** argv) {
  // 0. Optional, before Init_BeforeParser: a user normalization (section 7.3)
  // PIC::Units::Factors = picunits::build({L0_m, U0_mps, M0_kg});

  // 1. Start AMPS. Init_BeforeParser also initializes ECSIM (buffer offsets) and,
  //    in a GC build, makes the ELECTRON species GC by default.
  PIC::InitMPI();
  PIC::Init_BeforeParser();

  // 2. [bounded] Register an internal sphere here, before mesh->init (section 7.9)

  // 3. Mesh (section 7.2)
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,Resolution);     // [periodic]
  // PIC::Mesh::mesh->init(xmin,xmax,Resolution);                      // [bounded]
  if (PIC::ThisThread==0) { PIC::Mesh::mesh->buildMesh(); PIC::Mesh::mesh->saveMeshFile("run.mesh"); }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("run.mesh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();

  // 4. Particle machinery
  PIC::Init_AfterParser();
  // PIC::MolecularData::SetMass(m,spec);                    // optional mass change, before Mover::Init
  PIC::Mover::Init();

  // 5. [GC] Choose the GC species (section 8.1)
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iElectron,true);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iIon,false);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;

  // 6. Time step, boundaries, particle weights (sections 7.4, 7.5)
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();          // [periodic]
  // PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);   // [bounded]
  // PIC::FieldSolver::Electromagnetic::DomainBC.RecomputeBCType();                    // [bounded]
  for (int s=0;s<PIC::nTotalSpecies;s++)
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,n0*h*h*h/markersPerCell);
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();                            // [periodic]

  // 7. Field-solver settings (section 7.11). Fix them now; do not change them later.
  ECSIM::theta=0.5;
  ECSIM::LinearSolverSettings.Tol=1e-10;
  ECSIM::AllowExperimentalGuidingCenterCoupling=true;                 // [GC] section 10.3

  // 8. Initial fields. Init_IC fixes dtTotal from the time step set in step 6.
  ECSIM::SetIC=SetIC;
  ECSIM::Init_IC();
  // PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(dt);              // [GC, lagged dB/dt] section 12.1

  // 9. Load particles (sections 7.7, 8.2). [GC] All GC markers must exist before the first time step.
  LoadParticles();
  PIC::BC::ExternalBoundary::UpdateData();                            // [periodic]

  // 10. Optional: spatial filter (section 10.2) and GC inlet (section 12.2), on every rank
  // ECSIM::SpatialFilter::Configure(selection);

  // 11. Time loop
  for (int n=1;n<=nSteps;n++) {
    PIC::TimeStep();
    // Diagnostics(n);                                               // section 11
  }

  MPI_Finalize();
  return EXIT_SUCCESS;
}
```

### 7.2 Mesh

- **Periodic:** `PIC::BC::ExternalBoundary::Periodic::Init(xmin, xmax, Resolution)`.
  - It adds a layer of image blocks around the box `[xmin, xmax]` and builds the mesh on the extended box. It stops
    if it cannot find a consistent refinement level.
  - The examples use **2 real blocks per axis**: choose `BlockCells` as half the wanted cell count per axis, for
    example 16,16,8 for 32×32×16 cells.
  - Call `InitBlockPairTable()` after `initTimeStep()`, and `UpdateData()` after `UpdateBlockTable()`, after
    `SetIC` and after the particle load. `UpdateData()` exchanges periodic particles and refreshes the image
    blocks.
- **Bounded:** `PIC::Mesh::mesh->init(xmin, xmax, Resolution)`. Register any internal sphere before this call.
- **Resolution callback.** `double Resolution(double* x)` returns the requested cell diagonal √(dx²+dy²+dz²)
  at x. A block is refined while the request is smaller than its cell diagonal. For a uniform mesh with cell size h,
  return slightly more than √3·h; the examples return `1.05*sqrt(3.0)*h`.
- **Mesh files.** Rank 0 builds and saves the mesh; the other ranks read the file.
- **Real and image blocks.** In periodic runs, image blocks are marked by `node->IsGhostNodeFlag`. Load particles
  and compute diagnostics only on real blocks owned by the rank (`node->Thread==PIC::ThisThread`).
- **Uniform meshes only.**
  - Full-orbit ECSIM on meshes with refinement jumps is not verified: the field operator assumes neighbours of the
    same resolution.
  - In any GC build, `BuildMatrix` stops on a refinement jump ("GC ECSIM NonUniformResolution").
  - The drivers check after the build that every cell has the declared size and that each cell is owned once.

### 7.3 Units and normalization

| Quantity the driver supplies | SI build (`_SI_`, default) | NORM build (`_NORM_`) |
|---|---|---|
| positions, cell size | m | code length |
| velocities | m/s | code velocity (c = 1) |
| time step | s | code time |
| E, B | V/m, T | normalized E, B |
| number density (for the weights) | m⁻³ | per code volume |
| particle charge and mass | C, kg (from `species.input`) | `species.input` values converted with `PIC::Units::Factors` |
| magnetic moment μ = m v⊥²/(2|B|) | J/T | code units |

- **Inside the solver.** ECSIM works in Gaussian units. In SI builds `LightSpeed` = 2.99792458e10 cm/s and fixed
  conversions apply; in NORM builds `LightSpeed` = 1 and the conversions are 1 ([README.md](README.md) §2).
  **Do not change `ECSIM::LightSpeed`.** A reduced speed of light is obtained through the normalization.
- **Code charge and mass.** `ECSIM::Units::ParticleChargeMass(spec)` returns `qCode`, `mCode`, `qGaussian` and
  `mGaussian`. In NORM builds `qCode` and `mCode` are the normalized charge and mass to use in the driver's plasma
  formulas.
- **Normalization factors (NORM builds).**
  - The default is set by `PIC::Units::InitializeAMUChargeNormalization()`: charge in elementary charges, mass in
    atomic mass units.
  - A user normalization is set with `PIC::Units::Factors = picunits::build({L0_m, U0_mps, M0_kg});`, either
    before `Init_BeforeParser()` (`test/srcGCCenterHalo/main.cpp:48-54`) or after it
    (`test/srcGCMagnetizationCurrent/main.cpp:568`).
  - In normalized units c = 1 represents U0, so U0 below the physical c gives a reduced speed of light. Declare and
    justify that per run ([README.md](README.md) §2).
- **Recipe: ion inertial length as the length unit** (SW-1 driver, `test/srcGCUniformOscillation/application_screen.h:1627-1641`):

  ```cpp
  const auto p=ECSIM::Units::ParticleChargeMass(iIon);
  n0 = p.mCode/(4*pi*p.qCode*p.qCode);   // d_i = 1:  4 pi n q^2 / m = 1
  omegaI = vA_over_c;                    // Omega_i = v_A/d_i with c = 1
  b0 = omegaI*p.mCode/p.qCode;           // Omega_i = q B / m
  dt = dtOmega/omegaI;                   // time step as a fraction of 1/Omega_i
  E0 = b0*cross(b, U);                   // E0 = -U x B0 for a plasma flowing at U
  ```

- **Recipe: given densities and fields.** With the default normalization, choose n, |B| and dt so that
  ω_p² = 4πnq²/m and Ω = qB/m (code charge and mass) give the wanted ω_p·dt and Ω·dt. See
  `test/srcECSIMUniformOscillation/gcv03a_params_norm.txt`.

### 7.4 Time step and particle weights

- **`PIC::ParticleWeightTimeStep::LocalTimeStep`** has the signature
  `double (*)(int spec, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node)`. Return the same dt everywhere.
- **`initTimeStep()`** evaluates it. With `SingleGlobalTimeStep` the step is `GlobalTimeStep[0]`.
- **`ECSIM::Init_IC()`** copies that step into `ECSIM::dtTotal` and sets `cDt = LightSpeed·dtTotal`. So call
  `initTimeStep()` before `Init_IC()`, and **keep dt fixed for the whole run**. The matrix built at the first step
  freezes θ and c·dt, and the GC push stops when its interval differs from `dtTotal`. Changing
  `corrCoeff` invalidates the assembled rows and triggers a rebuild at the next field step.
- **`SetGlobalParticleWeight(spec, w)`** sets the physical particles per marker, w = n·h³ / (markers per cell). It
  only **lowers** an existing weight, so set it once, after `Init_AfterParser()`.

### 7.5 Field boundary conditions (bounded domain)

**Face types.** Set every face of `PIC::FieldSolver::Electromagnetic::DomainBC`, then call `RecomputeBCType()`:

```cpp
auto& bc=PIC::FieldSolver::Electromagnetic::DomainBC;
bc.SetAll(PIC::Mesh::BCTypeDirichlet);           // or per face: bc.SetFace(f,type)
bc.RecomputeBCType();                            // faces 0..5 = -x,+x,-y,+y,-z,+z
```

| Type | E (corner rows) | B (centres) |
|---|---|---|
| `PIC::Mesh::BCTypeDirichlet` (1) | the increment is zero: E keeps the values written by `SetIC` and the callbacks | B^{n+1} := B^n in the first cell layer at the face |
| `PIC::Mesh::BCTypeNeumann` (0) | zero normal derivative of the increment | copied from the inner cells |
| unset (−1) | treated as a prescribed row; the application must supply the values | — |

**Boundary callbacks.** These are optional `void (*)()` functions, called only in bounded builds. Each loops over
its own boundary nodes:

| Callback | Called (inside `ECSIM::TimeStep`) | Sets |
|---|---|---|
| `ECSIM::setB_center_BC` | at the start (B^n), and after `UpdateB` (B^{n+1}) | centre B on the faces |
| `ECSIM::setB_corner_BC` | at the start, and after the B update | corner B (corner-B builds) |
| `ECSIM::setE_curr_BC` | at the start (E^n), and after `UpdateE` (E^{n+1}) | corner E |
| `ECSIM::setE_half_BC` | after the solve, and before `UpdateE` | E^{n+θ} |
| `ECSIM::setParticle_BC` (returns `long`) | after the particle exchange, before the deposit | inject or remove particles |

**Without callbacks.** A Dirichlet box keeps the static initial fields on its faces; this is what the SW-1 bounded
runs do. Examples with callbacks: `test/srcGCBoundaryConsistency/main.cpp`, `test/srcCDAP/main.cpp`.

**Bounded wind advances.** The `native-constrained-amr` and `composite-nodal` bounded advances close the outer
faces themselves. They stop at start-up if one of the four field callbacks above is set
(`ECSIM_COMPOSITE_NODAL_UNSUPPORTED_EVOLUTION_OR_BOUNDARY_CALLBACK`). Their electric closure (fixed or
characteristic, per face) and the wall sample of B seen by the particles are selected in their own settings:
[Boundary conditions of a bounded wind](#boundary-conditions-of-a-bounded-wind-field-solver-and-particles).

### 7.6 Initial fields

`ECSIM::SetIC` is a `void (*)()` callback that writes four buffers. The default writes zero fields.

| Node | Buffer | Holds at start-up |
|---|---|---|
| corner | `CurrentEOffset` | E⁰ |
| corner | `OffsetE_HalfTimeStep` | E at −Δt/2 (overwritten by the first solve) |
| centre | `CurrentBOffset` | B⁰ |
| centre | `PrevBOffset` | B at −Δt (read at the first deposit only with lagged dB/dt) |

For a static start, write the same E to both E buffers and the same B to both B buffers. Pattern from
`test/srcECSIMUniformOscillation/main.cpp:229-263`:

```cpp
void SetIC() {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  for (int nb=0;nb<PIC::DomainBlockDecomposition::nLocalBlocks;nb++) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[nb];
    if (node->block==NULL) continue;
    // corners: -G..N+G inclusive
    for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++)
    for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++)
    for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
      auto* c=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
      if (c==NULL) continue;
      char* p=c->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      for (int d=0;d<3;d++) ((double*)(p+CurrentEOffset))[d]=((double*)(p+OffsetE_HalfTimeStep))[d]=E0[d];
    }
    // centres: -G..N+G-1
    for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++)
    for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++)
    for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
      auto* c=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
      if (c==NULL) continue;
      char* p=c->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
      double* b=(double*)(p+CurrentBOffset); double* bp=(double*)(p+PrevBOffset);
      b[BxOffsetIndex]=bp[BxOffsetIndex]=B0[0];
      b[ByOffsetIndex]=bp[ByOffsetIndex]=B0[1];
      b[BzOffsetIndex]=bp[BzOffsetIndex]=B0[2];
    }
  }
  PIC::BC::ExternalBoundary::UpdateData();       // [periodic]
}
```

- **Units.** Values are in the storage units: V/m and T in SI builds, normalized in NORM builds.
- **Validity of the offsets.** The offsets are byte offsets, valid after `PIC::Init_BeforeParser()`.
  `CurrentBOffset` and `PrevBOffset` are **swapped every step**, so never cache them.
- **`Init_IC()`** fixes `dtTotal`, invalidates any lagged-dB/dt history and calls `SetIC()`. It does not call the
  boundary callbacks.
- **Bad example.** `test/srcFastWave/main.cpp:408-410` writes `ExOffsetIndex` three times on the half-step buffer;
  do not copy that.

### 7.7 Loading full-orbit particles

- **Time levels.** ECSIM stores positions half a step ahead of velocities. At load, give **x at t^{1/2} and v at
  t⁰**. Each push reads E^{n+θ} and B^n at x^{n+1/2}, then sets x^{n+3/2} = x^{n+1/2} + Δt·v^{n+1}.
- **Creation:**

  ```cpp
  long ptr=PIC::ParticleBuffer::InitiateParticle(x,v,NULL,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
  ```

  - `node` must be the block that contains x.
  - **Do not use `_PIC_INIT_PARTICLE_MODE__MOVE_`**: it pushes the particle over a random fraction of a step.
- **Quiet start.** `PrepopulateDomain()` in `test/srcECSIMUniformOscillation/main.cpp:265-303` places a regular
  lattice of markers per cell with a fixed velocity.

### 7.8 Particle exits at the domain boundary

- **Default.** A particle leaving a bounded domain is deleted (`DomainBoundaryParticleIntersection=delete`).
- **Restrictions.** `Lapenta2017` accepts only deletion; reflection ends in "not implemented". The GC push accepts
  deletion or a user function, and that function must delete the marker.
- **No reservoir.** There is no default injection at the faces. Inject through `ECSIM::setParticle_BC`
  (full-orbit), or through the GC inlet (section 12.2).
- **Load margin.** The SW-1 bounded runs load markers with a half-cell margin at the outer faces.
- **Bounded wind.** The lunar wind application injects its drifting-Maxwellian reservoir through
  `ECSIM::setParticle_BC`, on the faces named by `reservoir_faces`:
  [Boundary conditions of a bounded wind](#boundary-conditions-of-a-bounded-wind-field-solver-and-particles).

### 7.9 An absorbing internal sphere

Register the sphere **before** `mesh->init()` (SW-1 driver, `application_screen.h:315-327`):

```cpp
cInternalSphericalData::SetGeneralSurfaceMeshParameters(8,16);
PIC::BC::InternalBoundary::Sphere::Init();
auto d=PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere();
auto* s=(cInternalSphericalData*)d.BoundaryElement;
s->SetSphereGeometricalParameters(center,R);
s->ParticleSphereInteraction=Absorb;        // int Absorb(int spec,long ptr,double* x,double* v,double& dt,void* node,void* sphere)
s->InjectionRate=nullptr; s->InjectionBoundaryCondition=nullptr; s->localResolution=nullptr;
```

- **Callback.** It must return `_PARTICLE_DELETED_ON_THE_FACE_`; GC markers stop the run otherwise.
- **Contact test.** With `_TARGET_NONE_`, `Lapenta2017` tests the whole step segment against the first registered
  sphere. A GC marker is absorbed when its guiding centre touches the sphere; finite Larmor radius is not modelled.
- **Fields.** Blocks inside the body are kept, so the fields are solved through it. This is a particle-absorbing,
  field-through-body model, not a conductor.
- **Loading.** Do not load markers inside the sphere.

### 7.10 The particle mover loop

`PIC::Mover::MoveParticles()` (`pic_mover.cpp:1456`) uses the first case that applies:

| Condition | Loop | Full-orbit push | GC push |
|---|---|---|---|
| driver set `PIC::Mover::UserDefinedMoverManager` | the driver's loop | — | — |
| `-cuda` build | `LapentaMultiThreadedMoverGPU` | `Lapenta2017` | stops the run |
| `_PIC_MOVER__MPI_MULTITHREAD_` ON | `LapentaMultiThreadedMover` | always `Lapenta2017` | `Mover_ECSIM_Implicit` |
| default | `DispatchParticleMover` per particle (`pic_mover.cpp:450`) | the `MoverIntegratorMode` macro, or the callback from `SetUserDefinedParticleMover` when `_PIC_PARTICLE_MOVER_LEGACY_SETTINGS_` is OFF | `Mover_ECSIM_Implicit` |

### 7.11 Field-solver settings

Set these before the first `PIC::TimeStep()` and do not change them afterwards:

| Setting | Default | Notes |
|---|---|---|
| `ECSIM::theta` | 0.5 | implicitness. With GC species it must lie in [1/2, 1]; the spatial filter requires 0.5 |
| `ECSIM::LinearSolverSettings.Tol` | −1, meaning `PIC::CPLR::FLUID::EFieldTol` = 1e-6 | relative GMRES tolerance. An active filter caps it at 9e-13 |
| `ECSIM::LinearSolverSettings.MaxIterPerCall` | −1, inheriting `EFieldIter` (default 30) | iterations per GMRES call |
| `ECSIM::LinearSolverSettings.MaxRestarts` | 0 | extra GMRES correction calls, initialized by `ECSIMMaxRestarts` in a build deck |
| `ECSIM::LinearSolverSettings.Preconditioner` | `None` | `BlockJacobiMass` uses the local mass response and `BlockJacobiFull` uses the full diagonal block. The SW-1 driver selects `BlockJacobiMass`. Its iteration cost depends on loading and on the relative sizes of the mass and curl terms. Compare against `None` at the same true-residual target for a new application |
| `ECSIM::LinearSolverSettings.ResidualPolicy` | `Report` | `Warn` prints, `Error` stops when a solve ends above `Tol` |
| `ECSIM::DoDivECorrection` | `false` | **Only with `CouplerMode=fluid`**; any other run stops ("the divE correction is implemented for the FLUID coupler only", `pic_field_solver_ecsim.cpp:954-958`) |
| `ECSIM::corrCoeff` | 0 | set through `CorrectionFactorDivE=` (section 4.4). The spatial filter requires 0 |

- **Details.** The linear-solver settings are described in [README.md](README.md) §5.2. The older
  `PIC::CPLR::FLUID::EFieldTol` and `EFieldIter` still work when `Tol` and `MaxIterPerCall` are left at −1.
- **Periodic net charge.** When `ComputeNetCharge` runs, it deposits charge directly to cell centres with
  linear weights, adds periodic image contributions to their owners in all three dimensions, then
  publishes the sum to the replicas. This exchange carries one charge-density scalar per centre.
  The periodic build selects this behaviour automatically, including with `DoDivECorrection=false`.
  `DoDivECorrection` controls the separate correction of particle positions. [Charge implementation](../pic_field_solver_ecsim.cpp)
- **Complete GC example.** The SW-1 driver (`application_screen.h:1668-1679`) uses θ = 0.5, no div E correction,
  `BlockJacobiMass`, policy `Error`, 3 restarts, tolerance 1e-12 and the configured iteration budget (default 30).

### 7.12 Between time steps

- **Exchanges.** `PIC::TimeStep()` exchanges periodic particles and publishes the B and E halos itself. Older
  drivers also call `PIC::BC::ExternalBoundary::UpdateData()` after each step. This is harmless, but it can hide
  halo defects; the SW-1 driver omits it on purpose.
- **State after step n:** `CurrentEOffset` holds Eⁿ, `OffsetE_HalfTimeStep` holds E^{n−1+θ}, `CurrentBOffset` holds
  Bⁿ, `PrevBOffset` holds B^{n−1}. Particles hold x^{n+1/2} and vⁿ.

---

## 8. Guiding-centre species

### 8.1 Choosing the GC species

- **Default.** In a GC build, `PIC::GYROKINETIC::Init()` (called at the end of `PIC::Init_BeforeParser()`) makes
  every species full-orbit except `ELECTRON`, which becomes GC (`src/pic/pic_gyrokinetic.cpp:41-48`).
- **Override.** Call `PIC::GYROKINETIC::SetGuidingCenterSpecies(spec, flag)` or `SetGuidingCenterAllSpecies(flag)`
  after `PIC::Init_BeforeParser()` and before loading particles. There is no input-file key for this choice.
- **One flag selects both halves:** the deposit (`use_gc_species` in `ProcessCell`,
  `pic_field_solver_ecsim.cpp:2480`) and the push (`pic_mover.cpp:466`, `:781`).
- **Full-orbit electrons from a GC build:** call `SetGuidingCenterSpecies(iElectron,false)`. With no GC species
  the coupling guard does not apply. The SLAB-EQ fixture switches this way
  (`test/srcGCUniformOscillation/slab_eq_fixture.h:719`).
- **Polarization.** `PIC::GYROKINETIC::Implicit::PolarizationEnabled` (default `true`) switches the polarization
  term of the GC response. Change it only before the first deposit or between complete steps.

### 8.2 Loading GC markers

A GC marker stores its guiding-centre position X, v∥ and μ:

```cpp
// X: guiding-centre position at t^{1/2}
// v: the stored velocity v_par*b + E x B/|B|^2 (used only by diagnostics and moments)
long ptr=PIC::ParticleBuffer::InitiateParticle(X,v,NULL,&iElectron,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
auto* data=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
PIC::ParticleBuffer::SetVParallel(vParallel,data);          // required: v_par at t^0
PIC::ParticleBuffer::SetMagneticMoment(mu,data);            // required: mu = m v_perp^2/(2|B|) >= 0
PIC::ParticleBuffer::SetVNormal(sqrt(2*mu*B/m),data);       // optional (diagnostics)
// [lagged dB/dt] PIC::GYROKINETIC::Dbdt::CommitGCVelocity(data,v);   section 12.1
```

- **Rules:**
  - Use the build's code units, for example `mCode` from `ParticleChargeMass`.
  - μ < 0 stops the run.
  - `InitiateParticle` already zeroes the drift slot in GC builds.
- **All GC markers must be created before the first time step.** Creating a GC marker after time advance has
  started stops the run with "GC inlet LateLegacyCreation". The only exception is the GC inlet (section 12.2).
- **Complete example:** `Load()` in `test/srcGCUniformOscillation/application_screen.h:329-419` loads a drifting
  Maxwellian.

### 8.3 Time-step limits for GC markers

- **No stability limit, but checks that stop the run.** The implicit GC push has no ω_pe·dt or Ω_e·dt stability
  limit and no automatic CFL check. The run stops when:
  - the predictor or end point of a GC push falls in a block that is not allocated on the rank ("most probably the
    time step is too large"), so keep |V|·Δt well inside one block layer;
  - B*∥ ≤ 0 at a marker (status `NonPositiveBstarPar`). This is a physical validity limit of the GC model, and SW-1
    reached it without a filter.
- **Monitor.** The per-step line `max cfl number for spec N` (section 11.1) uses the GC transport speed and is the
  practical monitor of v·Δt/Δx.

### 8.4 GC energy and moments

- **Energy.** A GC marker contributes w(½ m v∥² + μ|B|) to "Total Particle Energy". With polarization on it also
  contributes ½ m |v_E|², where v_E = Eⁿ×b/|B|.
- **Moments.** The corner density and flux moments use the stored velocity. The second moments add the gyrotropic
  part wμ|B|(I−bb).

---

## 9. What one time step does

Order inside `PIC::TimeStep()` for ECSIM (`pic_time_step.cpp:523-691`, `ECSIM::TimeStep` in
`pic_field_solver_ecsim.cpp:7743-7922`):

1. **Periodic only:** exchange particles and refresh the image blocks.
2. **Field solve, `ECSIM::TimeStep`:**
   1. **First step only:** deposit (`UpdateJMassMatrix`), then build the matrix (`BuildMatrix`). The matrix is
      rebuilt only when the mesh changes.
   2. **Bounded only:** `setB_center_BC`, `setB_corner_BC`, `setE_curr_BC`.
   3. **Assemble and solve:** if the comoving current is active, prepare its explicit source once from the most
      recent deposit before building the RHS. GMRES uses this source throughout the solve.
      Assemble the right-hand side, update the mass-matrix coefficients, then solve with
      GMRES from a zero initial guess. E^{n+θ} = Eⁿ + x goes to `OffsetE_HalfTimeStep`.
   4. **Advance B:** `setE_half_BC`, then `UpdateB`, which writes B^{n+1} and swaps `CurrentBOffset` and
      `PrevBOffset`. Then `setB_center_BC`, the B exchange and `setB_corner_BC`.
   5. **Advance E:** `setE_half_BC`, then `UpdateE`: E^{n+1} = (E^{n+θ} − (1−θ)Eⁿ)/θ goes to `CurrentEOffset`.
      Then `setE_curr_BC`.
3. **Push:** `MoveParticles` (section 7.10), with E^{n+θ} and Bⁿ.
4. **Particle exchange** between ranks.
5. **After the exchange:** the GC inlet resolution (if configured), `setParticle_BC` (bounded runs), and the div E
   correction (FLUID coupler only).
6. **Periodic only:** exchange particles again.
7. **Deposit:** `UpdateJMassMatrix`, with B^{n+1} at the new positions. In GC builds it first saves E^{n+1} for the
   next GC push, checks the coupling guard and θ, and records the start of time advance.
8. **Output:** coupler output and the per-step diagnostics (section 11.1).

---

## 10. Running

### 10.1 Run directory and launch

```bash
mkdir -p run && cp amps run/ && cd run
# copy the driver's own input files here (for example application-screen.params)
OMP_NUM_THREADS=1 mpiexec -n 4 ./amps
```

- **Start-up deletes old output.** At start-up the executable creates the log directory (`DiagnosticStream`, `PT`
  in the decks) and the output directory. **It deletes their contents unless `PT/restartIN` or `PT/restartOUT`
  exists** (`pic.cpp:2081-2087`). Do not keep results in `PT/`.
- **Logs.** Per-rank logs go to `PT/thread=<rank>.log`, and errors to the `ErrorLog` file.
- **Settings are compiled in.** Nothing generic is read at run time: species and build settings are fixed in the
  executable. Each driver reads its own parameter files, for example `gcv03a.params` or `application-screen.params`.
- **Mesh files.** Rank 0 writes the mesh file named by the driver; the other ranks read it.

### 10.2 Spatial filter

The spatial filter is chosen at run time, through the driver.

- **Choosing it in the driver.** Call `Configure` on every rank, after `Init_IC()` and the particle load and
  before the first `PIC::TimeStep()`:

  ```cpp
  #include "ecsim/filter_library.h"
  namespace Filter = PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter;
  Filter::Configure({Filter::Kind::FlatSeam, Filter::Axis::Y});   // or {Filter::Kind::FullPeriodic}, {Filter::Kind::BoundedBody}
  ```

- **Reading it from a file.** Call `ReadInputFile` on every rank after `PIC::InitMPI()`, and pass the result to
  `Configure` at the same point:

  ```cpp
  auto selected = Filter::ReadInputFile(path);
  Filter::Configure(selected);
  ```

  The file grammar:

  ```text
  #begin field_solver: ecsim
    filter = flat-seam          ! off | full-periodic | flat-seam | bounded-body
    seam_axis = y               ! x | y | z; only for flat-seam
  #end field_solver
  ```

- **Generic AMPS start-up never reads such a file.** The SW-1 driver does: `./amps -i FILE`, or
  `./amps -i sw1-filter-cases.in -case NAME` (files in `test/srcGCUniformOscillation/filters/`).
- **An active filter requires** (`spatial_filter.cpp:214`, `:491-527`; `pic_field_solver_ecsim.cpp:152`):
  - ECSIM with the NEW assembly, centre-based B and `CouplerMode=off`;
  - `SingleGlobalTimeStep`;
  - `S2_CENTRE`;
  - a host build without AVX or CUDA;
  - a 3-D GC build with at least one GC species and at least one full-orbit species;
  - θ = 0.5, `corrCoeff` = 0 and no div E correction;
  - `full-periodic` or `flat-seam` only in a periodic build, `bounded-body` only in a bounded one;
  - the same selection on every rank, installed once, after the field initialization and before the first
    deposit;
  - a mesh and decomposition that do not change during the run.

  `filter = off` is accepted in any build.
- **Theory.** The operators are described in the "Spatial filter library" section of [README.md](README.md).

### 10.3 Allowing the GC coupling

At every deposit, `UpdateJMassMatrix()` calls `CheckGuidingCenterCouplingAllowed()`
(`pic_field_solver_ecsim.cpp:4054`). If any species is GC, the run stops ("guiding-centre species with ECSIM are
blocked") unless one of these is set:
- `ECSIM::AllowExperimentalGuidingCenterCoupling=true` in the driver;
- `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1` in the environment.

An allowed run prints one `WARNING: EXPERIMENTAL guiding-centre + ECSIM coupling explicitly allowed` line.

### 10.4 Environment variables read by production code

| Variable | Effect |
|---|---|
| `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1` | allows GC species with ECSIM |
| `AMPS_ECSIM_SURFACE_LOSS=1` | prints the per-step GC surface-loss ledger (section 11.4) |
| `AMPS_ECSIM_BOUNDARY_REPORT=1` | prints the per-step report of field changes made by the boundary callbacks |
| `AMPS_SW1_DEPOSIT_FAILURE_WITNESS=1` | dumps the fields when a GC deposit fails with B*∥ ≤ 0 |
| `AMPS_PERIODIC_EXCHANGE_REFERENCE` (any value) | forces the unbatched periodic exchange (diagnostic) |
| `AMPS_PERIODIC_EXCHANGE_DIAGNOSTICS` | prints periodic-exchange statistics once |
| `AMPS_INTERPOLATION_STENCIL_CACHE=0` | disables the interpolation stencil cache |

---

## 11. Output and diagnostics

### 11.1 Per-step lines on rank 0

Every step prints:
- the line `---------------Solving E field-----------`;
- the energies: `Total Wave Energy`, `Total Particle Energy` and `Total Energy`;
- the line `max cfl number for spec N`;
- the timers of `ECSIM::CumulativeTiming`.

The energies are also available in the driver, on rank 0, after each step:

```cpp
extern double TotalParticleEnergy, TotalWaveEnergy;   // defined in pic_field_solver_ecsim.cpp
```

The units are Gaussian in SI builds and normalized in NORM builds.

With the comoving current active, rank 0 also prints `ECSIM_COMOVING_WORK <solve> <step_work> <cumulative_work>`
after the field solve. The signed values are in erg for SI storage and code energy for NORM. The driver can
read the step value on every rank with `ECSIM::ComovingCurrent::LastWork()`.

### 11.2 Linear-solver report

`ECSIM::LinearSolverReport` is identical on every rank.
- **Last solve:** `Status`, `nGmresIterations`, `nGmresCalls`, `RelativeResidual`, `RhsNorm`, `ResidualNorm`,
  `Tol`.
- **Whole run:** `nSolves`, `MaxRelativeResidual`, `nNotConverged`.

The full list is in [README.md](README.md) §5.3. Non-default solver settings are printed once at the first solve.

### 11.3 Field and particle output

- **Automatic output.** ECSIM registers centre B and corner E with the AMPS Tecplot writers. They are written at
  the end of each sampling cycle (`InitialSampleLength=` steps) to the output directory, but only when
  `_PIC_SAMPLING_MODE_` is ON and the file number is at least `FirstPrintedOutputFile=`. The ECSIM decks turn
  sampling off.
- **On demand.** A driver can call `PIC::Mesh::mesh->outputMeshDataTECPLOT(fname, spec)` at any time (see
  `test/srcFastWave/main.cpp`).
- **Reading particles.** Walk `node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)]` with
  `PIC::ParticleBuffer::GetNext`, `GetV`, `GetI` and `GetX`, over real blocks only.
- **Reading fields.** Use the buffers of section 7.6.

### 11.4 GC-specific diagnostics

- **Surface loss.** The surface-loss ledger (`gc_surface_loss.h`) is always compiled into GC+ECSIM builds. It
  books every GC marker absorbed by the sphere: charge, energy and momentum per stage.
  - Print it with `AMPS_ECSIM_SURFACE_LOSS=1`.
  - Read it with `SurfaceLoss::StepReport()` and `CumulativeReport()`.
  - Face exits and full-orbit losses are not booked.
- **Magnetization current.** `ECSIM::Magnetization::KeepMagnetizationCurrent=true`, set before
  `PIC::Init_BeforeParser()`, keeps a diagnostic copy of the GC magnetization current per corner.
- **Optional observers.** The hooks in `boundary_diagnostics.h` are used by the tests.

---

## 12. Optional GC features: lagged dB/dt, inlet, marker identifiers

### 12.1 Lagged dB/dt (`_PIC_GC_DBDT_MODE__LAGGED_`)

- **What it adds.** The tangent rate of the magnetic direction, ṡ = P_b[bⁿ − b^{n−1}]/Δt, to the GC response,
  together with the moving magnetization it implies.
- **Requirements.**
  - At build time: `S2_CENTRE` and the host deposit without AVX or CUDA (`#error` in `gyro/gyro_mover.h:44-48`).
  - In the driver:
    1. `SetIC` writes both B levels.
    2. After `Init_IC()`, call `PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(dt)`.
    3. For every GC marker, call `PIC::GYROKINETIC::Dbdt::CommitGCVelocity(data, V)`. Otherwise the deposit stops
       with "MissingCommittedVelocity".
- **dt is fixed.** A time step that differs by more than 1e-12 relative from the declared one stops the run.
- **Status.** Experimental; only the planar GCV-17 case passes.

### 12.2 GC inlet (`_PIC_GC_INLET_MODE_`)

The inlet injects GC markers across the outer faces of a bounded domain after time advance has started.

- **Requirements.**
  - A bounded build with `S2_CENTRE` and no CUDA.
  - Individual particle weights (`ParticleWeightCorrectionMode=on`).
  - The v∥ and μ slots.
  - `CouplerMode=off` and no div E correction.
- **Driver order** (from `test/srcGCInletStatistics/main.cpp:457-485`):
  1. Mesh, `Init_AfterParser`, `Mover::Init`, `UpdateBlockTable`.
  2. With marker IDs: `ECSIM::Inlet::SetIdentifierRanges(locations, steps, ordinals)` once, on every rank.
  3. GC species, time step, `DomainBC`, `SetIC`, `Init_IC()`; with lagged dB/dt, `DeclareMagneticHistory(dt)`.
  4. `ECSIM::Inlet::Configure(scope, callback, B0)` on every rank, with the same scope everywhere. A rank without
     inlet faces may pass a null callback.
  5. Inside the callback only: `GatherFace(x, outward, block)` on an owned face block, then
     `Submit(Crossing{…}, faceBlock)` exactly once per event.
- **Scopes:**
  - `Inlet::Scope::StaticMatchingFields`: static fields;
  - `Inlet::Scope::HomogeneousFdB0`: all six faces Dirichlet, uniform nonzero `B0` and zero E on the faces.
- **Sampling.** `gyro/gc_inlet_sampler.h` samples crossings from a joint (v∥, μ) law.
- **Status.** Experimental. Application driving and the GCV-18 statistical gate are open.

### 12.3 Marker identifiers (`_PIC_GC_MARKER_ID_MODE_`)

- **What it provides.** One persistent 64-bit identifier per marker, carried through exchange and restart. It has
  no effect on the physics.
- **API** (`gc_inlet.h`):
  - `Inlet::SetIdentifierRanges(...)` once;
  - `Inlet::MakeIdentifier(Origin::Initial, location, 0, ordinal)`;
  - `Inlet::SetIdentifier(data, id)`;
  - `Inlet::Identifier(data)`.
- **Tagging.** Inlet births are tagged automatically. Initially loaded markers must be tagged by the driver.

---

## 13. Coupled operation (FLUID coupler)

**Selection.** `CouplerMode=fluid` couples ECSIM to an SWMF fluid model. Examples:
- `input/fluid-pic-coupler.input` (corner B, species moments on corners);
- `input/fluid-pic-coupler-with-correction.input` (375-point grad-div);
- `input/fluid-pic-coupler-dynamic.input` (dynamically allocated blocks).

**`PARAM.in` commands.** In this mode the solver settings come from `PARAM.in` (`PIC::CPLR::FLUID::read_param`,
`src/pic/pic_fluid.cpp`):

| Command | Parameters | Sets |
|---|---|---|
| `#DISCRETIZATION` | θ, gradRhoRatio, cDiff, ratioDivC2C | `ECSIM::theta` and `ECSIM::corrCoeff` (ratioDivC2C in [0,1]; above 1e-6 requires the 375-point stencil). gradRhoRatio and cDiff are read but unused |
| `#DIVE` | divECleanType | `F` turns the div E correction off; any other value turns it on |
| `#EFIELDSOLVER` | EFieldTol, EFieldIter | the GMRES tolerance and iteration limit |
| `#TIMESTEPPING` | useSWMFDt, useFixedDt, fixedDt (s) | the PIC time step `FLUID::dt` |
| `#PARTICLES` | particles per cell per direction | the particle numbers |
| `#ELECTRON` | qom | the electron charge-to-mass ratio |
| `#RESTART` | IsRestart | restart from files |
| `#SAVEIDL`, `#SAVEBINARY` | output settings | coupled-mode output |

**Constraints.**
- Exactly two species are supported.
- The spatial filter and the GC inlet are not available with the coupler.
- GC species have not been qualified in coupled runs.

---

## 14. Checks that stop a run

| Condition | Where | Effect |
|---|---|---|
| GC+ECSIM build without `_USE_PARTICLE_V_PARALLEL_NORM_` | `pic_field_solver_ecsim.cpp:2252` | compile error |
| `S2_CENTRE` without the GC model | `pic_field_solver_ecsim.cpp:31` | compile error |
| `S2_CENTRE` in 2-D, without ghost cells, with corner B, or with CUDA | `gc_magnetization.h:85-88` | compile error |
| lagged dB/dt without `S2_CENTRE` on the host deposit without AVX | `gyro/gyro_mover.h:46` | compile error |
| unknown input key, `MeshType` value or `MoverIntegratorMode` value | `ampsConfig.pl` | configuration stops |
| GC push without the μ and v∥ slots | `gyro/gyro_mover.cpp:1114-1117` | run stops |
| a GC species present and the coupling not allowed | `pic_field_solver_ecsim.cpp:4054` | run stops at the first deposit |
| a GC species with the AVX deposit, the CUDA deposit or the GPU mover | `pic_field_solver_ecsim.cpp:4152`, `:5265`; `pic_mover.cpp:849` | run stops |
| a GC species with θ outside [1/2, 1] | `CheckGuidingCenterTheta` | run stops |
| a refinement jump in a GC build | `pic_field_solver_ecsim.cpp:7524`; `gc_magnetization.h` | run stops ("NonUniformResolution") |
| a GC push over an interval other than `ECSIM::dtTotal` | `gyro/gyro_mover.cpp:1156-1160` | run stops |
| a GC marker created after time advance started (without the inlet) | `gc_inlet.cpp:444-447` | run stops ("LateLegacyCreation") |
| an invalid GC response (|B| = 0, B*∥ ≤ 0, non-finite values, μ < 0) | GC deposit and push | run stops |
| a GC push whose end point is outside the rank's allocated blocks | `gyro/gyro_mover.cpp` | run stops ("most probably the time step is too large") |
| a sphere callback that does not delete a GC marker | `gyro/gyro_mover.cpp:1053-1087` | run stops |
| a domain-boundary rule that keeps a GC marker | `gyro/gyro_mover.cpp:1484-1499` | run stops |
| `DoDivECorrection=true` without the FLUID coupler | `pic_field_solver_ecsim.cpp:954-958` | run stops |
| an active filter in an unsupported build, species mix or solver setting | `spatial_filter.cpp:214`, `:491-527` | run stops |
| an active filter installed after the first deposit or before the fields exist | `pic_field_solver_ecsim.cpp:152` | run stops |
| linear-solver residual above `Tol` with `ResidualPolicy=Error` | `pic_field_solver_ecsim.cpp` | run stops |

The full-orbit study checks the effective mover, including callback dispatch,
and compares the solver's first-solve settings against the frozen build. Set
`AMPS_STRICT_DEFINE_MANIFEST` to the path of the study manifest when configuring
a strict deck. That manifest binds the input SHA-256 and project directory.
The registry checks define names against the headers and declarations selected
by their handler. Ordinary configurations continue to use their usual define
handling. The grad-div range and stencil check runs in the matrix builder for
both stand-alone and coupled runs.
[Application declarations](../../../test/srcGCUniformOscillation/amps-defines.json) · [Guard tests](../../../test/srcGCUniformOscillation/README.md#reproducing-the-full-orbit-configuration-guards)

---

## 15. Limitations and status

- **Mesh.**
  - Uniform meshes only. ECSIM on meshes with refinement jumps is not verified; GC builds stop on them.
  - 3-D only: the ECSIM stencils, `UpdateE` and `ProcessCell` stop in 1-D and 2-D builds.
- **Hardware.** GC requires the host deposit without AVX, with no CUDA.
- **Linear solver.** Each GMRES call builds one Krylov basis. The first call starts from a zero field increment.
  Optional correction calls carry forward the current estimate and build a fresh basis. The block-Jacobi
  preconditioners cover only the 3×3 self block. [GMRES budgets](#setting-the-gmres-iteration-budget) · [Solver design](README.md#52-ecsim-linear-solver-settings)
- **div E correction.** FLUID coupler only.
- **GC+ECSIM is experimental.** The coupling guard stays until every roadmap gate passes on one revision.
  - Phase 1 passed K1, GCV-01, GCV-03a, GCV-03, GCV-04, the GCV-05 Phase-1 gate and GCV-11. GCV-06 (whistler)
    failed and moved to Phase 3.
  - Phase 2 passed GCV-02, GCV-19 and GCV-24.
  - Open: GCV-10, SLAB-EQ, GCV-12, general lag in GCV-17, GCV-22(b), GCV-13 A and the formal GCV-18.
  - In the 45° SW-1 moving control the unfiltered GC predictor stopped with `NonPositiveBstarPar` at step 13.
    The matched full-periodic filter completed 32 steps, with a 106.31% rise in electron parallel temperature.
    The available bounded-body filter applies to the particle–field coupling. The sphere setup in section 7.9
    absorbs particles and evolves fields through the body. A radiation boundary, wave sponge or material surface
    field model needs separate implementation and verification for the intended application.
    [SW-1 application and boundary plan](../gyro/APPLICATION_SCREEN_PROPOSAL_v2.md)
  - There is no GC validity monitor yet.

  Details: [../gyro/STATUS.md](../gyro/STATUS.md), [../gyro/README.md](../gyro/README.md).

---

## 16. Checklists and common mistakes

**Full-orbit ECSIM input file:**
- [ ] `define _PIC_FIELD_SOLVER_MODE_ _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_`
- [ ] `define _PIC_FIELD_SOLVER_INPUT_UNIT_ …` chosen deliberately
- [ ] `define _PIC_BC__PERIODIC_MODE_ …`
- [ ] `MoverIntegratorMode=Lapenta2017`
- [ ] `TimeStepMode=SingleGlobalTimeStep`
- [ ] `MeshType=uniform`, `BlockCells` for 2 blocks per axis, `GhostCells=1,1,1`
- [ ] `RequestedParticleBufferLength` at least the markers per rank
- [ ] `ProjectSourceDirectory=` with `makefile`, `main.cpp`, `main_lib.cpp` and the `.dfn`

**Additional for GC+ECSIM:**
- [ ] `_PIC_GYROKINETIC_MODEL_MODE_`, `_USE_PARTICLE_V_PARALLEL_NORM_`, `_USE_MAGNETIC_MOMENT_` ON
- [ ] `define _PIC_GC_BM_PAIR_MODE_ _PIC_GC_BM_PAIR_MODE__S2_CENTRE_`
- [ ] no `-avx=256|512` or `-cuda` in `.general.conf`
- [ ] driver: GC species chosen explicitly; markers loaded with v∥ and μ before the first step; coupling allowed;
      θ in [1/2, 1]

**Common mistakes:**

| Mistake | Consequence |
|---|---|
| no `MoverIntegratorMode` | `Direct` mover, which ignores the fields; nothing reports it |
| no `TimeStepMode` | species-dependent local steps; GC pushes and the filter stop the run |
| `MeshType=non-uniform` (hyphen) | configuration stops; the valid spelling is `non_uniform` |
| editing `input/test/<name>.input` without re-running `Config.pl -application` | the old configuration is built |
| editing source files with an existing `build/` | the edits are not compiled; remove `build/` |
| `DoDivECorrection=true` in a stand-alone run | the run stops |
| GC macros added but the driver unchanged | electrons become GC by default and the run stops at the coupling guard |
| GC markers added after the first step | "LateLegacyCreation" |
| filter with the default `PHASE1_P1_E` pair, or θ ≠ 0.5 | the filter refuses to install |
| results kept in `PT/` | deleted at the next start-up |
| `SetGlobalParticleWeight` called twice with a larger value | the larger value is ignored |
| changing dt, θ or c after the first step | inconsistent matrix; GC pushes stop |

---

## 17. Reference set-ups

| Model | Input file | Driver |
|---|---|---|
| Full-orbit ECSIM, periodic, normalized or SI units, quiet start | `input/test/ecsim-uniform-oscillation-norm.input`, `-si.input` | `test/srcECSIMUniformOscillation/main.cpp` |
| Full-orbit ECSIM, fast wave, cached mesh, Tecplot output | `input/test/fast-wave.input` | `test/srcFastWave/main.cpp` |
| Full-orbit ECSIM, LEGACY assembly | `input/test/fast-wave--legacy-ecsim.input` | `test/srcFastWave/main.cpp` |
| Bounded GC+ECSIM with field boundary callbacks | `input/test/gc-boundary-consistency-norm.input` | `test/srcGCBoundaryConsistency/main.cpp` |
| GC electrons and full-orbit protons, periodic, spatial filters, `S2_CENTRE` | `input/test/gc-application-screen-norm.input` | `test/srcGCUniformOscillation/application_screen.h` |
| The same in a bounded box with an optional absorbing sphere | `input/test/gc-application-screen-bounded.input` | the same driver |
| GC magnetization current, user normalization | `input/test/gc-magnetization-norm.input` | `test/srcGCMagnetizationCurrent/main.cpp` |
| GC inlet | — | `test/srcGCInletStatistics/main.cpp` |
| FLUID-coupled ECSIM | `input/fluid-pic-coupler.input` | `srcFluidPicCoupler/` |

**Table tests** (`MakefileTest/Table`): `test/gc-filter-library`, `test/gc-filter-periodic` and
`test/gc-filter-bounded` build and run the GC filter set-ups; `make test_<name>` from the AMPS root.

## 18. Field solver components and selection

An AMPS run makes three independent choices. The **build deck** enables
Maxwell's equations and sets the topology, units, mover and mesh. The **field
method** determines where electric and magnetic degrees of freedom live and
how Maxwell's equations and the particle response are assembled. **Run
options** control such pieces as GMRES, filtering, boundary handling and
particle transport. A `.in` file is read by a particular executable's startup
code. The presence of a parser or kernel in the tree alone does not expose its
options to every AMPS application.

### 18.1 Electromagnetic field methods

The full-orbit methods use electric and magnetic fields coupled to a
particle current and response. The supported comparison fixtures use the host
Lapenta2017 midpoint mover. Each spatial method has one electric system across
its physical mesh. On a mixed mesh the alternative methods impose the coarse–fine
trace constraints before solving. The electric solve couples leaves on both levels
and the update advances B from that solution.

| `method` | Unknowns and numerical distinction | Use and current scope |
|---|---|---|
| `native` | Cartesian E at AMPS corners and, by default, Cartesian B at cell centres. Corner cloud-in-cell gathering and the corresponding particle deposit produce the current and mass response for the assembled sparse E system. The native advance calls the AMPS linear solver and updates the stored field levels. | Production ECSIM path once the application enables ECSIM. Use for existing full-orbit or FLUID-coupled applications and for the experimental GC+ECSIM species coupling. Periodic and application-defined bounded field conditions are available. The comparison drivers use native on their uniform controls. |
| `native-constrained-amr` | Same master-node E and leaf-centre B representation as composite nodal. The native step assembles one distributed sparse electric system with three Cartesian components per free master and exchanges only required column values during GMRES. The two methods share the coarse–fine trace and particle coupling on the bounded wind case. | Experimental standalone full-orbit mode for the fixed bounded wind fixture. Select laboratory or bounded-relative current. The comparison uses a central 2:1 patch without a body. Geometry, drift preparation and the factored residual still use replicated data. |
| `composite-nodal` | Cartesian E at independent master corners, B at each physical leaf centre. Hanging corner values are interpolated from coarse master nodes. The electric gather, curl and transpose scatter use that same trace, and volume-weighted rows combine the field and particle terms. | Host full-orbit verification on periodic uniform and fixed refined meshes and bounded crossing/cavity fixtures. The small bounded absorbing-sphere case exercises particle loss and a field-through mesh. A self-consistent electric response to retained body charge across a refinement interface remains open. |
| `edge-face` | Oriented E line integrals on half edges and B flux integrals on quarter faces. The discrete gradient, curl and divergence act by incidence, with compatible coarse–fine traces and separate metric operators. Faraday preserves the compatible magnetic divergence. The uniform periodic fixture has 24 independent electric unknowns per physical cell, compared with 3 for nodal. | Host full-orbit verification on periodic uniform and fixed refined meshes and bounded crossing fixtures. Use for compatible flux and interface comparisons. The bounded charged-cavity control also uses this space with independently prescribed charge and current histories. |
| `whole-edge-reconstructed` | Oriented E integrals on whole edges and B fluxes on whole faces. The reconstructed basis supplies the profiles inside each leaf and preserves the integral curl/flux update. The uniform periodic fixture has 3 electric unknowns per physical cell. The full 3-D solve includes transverse variation. | Host full-orbit verification on periodic uniform meshes and supported fixed planar 2:1 slabs. Use to compare wave accuracy, flux preservation and solve cost at the lower unknown count. Bounded walls, spheres and intersecting refinement planes have no qualified path in this backend. |

The composite-nodal, edge/face and reconstructed whole-edge verification
backends keep the field vectors replicated across MPI
ranks and use owner-local particle work. Their timings describe those
implementations. The mixed-mesh fixtures use fixed mesh geometry and ownership.
Periodic refinement also requires congruent refinement of periodic images, which
the comparison drivers check. A standalone application can opt into the
bounded, body-free composite-nodal advance with
`BoundedCompositeNodal::Enable` after startup. The full-orbit wind driver
exposes that entry as `--bounded-wind composite-nodal`. Live regridding and
application restart are separate qualifications for these backends. The reduced
`whole-edge-reconstructed-slab` option is a transverse-invariant control for the
nonzero compact periodic slab, with a smaller system than the full 3-D method.
[Field equations and implementation](README.md#full-orbit-electromagnetic-field-solvers) ·
[Bounded nodal startup and wind fixture](README.md#standalone-bounded-composite-nodal-advance) ·
[AMR coverage and release gates](AMR_RESOLUTION_CHANGE_CLOSURE.md)

### 18.2 Select the field method in a supported driver

Choose the executable for the geometry first. For native application use,
enable ECSIM in the build deck and choose the ordinary application advance.
The build controls are in [section 4.5](#45-field-solver-macros-define-in-general).
Periodicity, mesh capability, units and mover come from that build. For
example, the periodic wave build and the bounded wind build require
different executables. Select the method only after choosing a compatible
build. The driver decides which runtime blocks and keys it consumes.

| What you want to run | Method and entry point |
|---|---|
| An existing ECSIM or GC+ECSIM application | Use the application's native ECSIM step. Select GC species and their settings separately under [section 8](#8-guiding-centre-species). |
| Uniform periodic fast wave | Use `native`, `composite-nodal`, `edge-face` or `whole-edge-reconstructed` with `--ecsim-method` or `--analytic-fast-wave`. |
| Periodic wave crossing a fixed refinement patch | Use `composite-nodal` or `edge-face` with `--analytic-fast-wave-amr`. For a nonzero compact slab packet, `whole-edge-reconstructed` is also available. Use native on the uniform companions. |
| Bounded crossing and field work checks | Use the centre-halo fixture with `-i method.in`. Mixed mesh selection accepts `composite-nodal` or `edge-face`. Its native control uses equal spacing. |
| Bounded wind with a central refinement patch and no body | Use the wind fixture's `--bounded-wind -i native.in` for `native-constrained-amr` or its positional `--bounded-wind composite-nodal` and `composite-nodal-lab` choices. See [the wind setup](#experimental-fixed-amr-native-assembly). |
| Bounded wind with an absorbing sphere | Use `body` on a uniform mesh or `mixed-body` with the fixed fine patch. Select analytic first contact or cell-mask endpoint absorption in `material: sphere`. See [the uniform fixture](#uniform-bounded-wind-with-an-absorbing-sphere) and [the refined fixture](#bounded-wind-with-a-refined-patch-around-the-sphere). |

For the fast-wave and centre-halo method parsers, the minimal runtime
`method.in` looks like this. Replace `composite-nodal` with a method
accepted by that entry point. Spatial filtering has its own
`field_solver: ecsim` block in the drivers that expose it.

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
#end ecsim_method
```

Run each command from a fresh case directory containing `PT/plots`, with
`AMPS_EXE` set to the absolute path to the executable built for that row.
The fixed refinement geometry comes from the selected fixture and build deck.

| Build deck under `input/test/` | Invocation after `mkdir -p PT/plots` | Scope |
|---|---|---|
| `fast-wave-periodic-methods.input` | `OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --ecsim-method method.in` | Warm periodic uniform comparison. With no method argument the driver uses native ECSIM. |
| `fast-wave-analytic.input` | `OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --analytic-fast-wave method.in 2 128 2 8 2 0 0` | Cold periodic uniform analytic comparison. The seven numeric arguments specify blocks per axis, steps per period, signed amplitude index, advance steps, quadrature sites per axis, tight solve and omitted-field fault. |
| `fast-wave-analytic-compact.input` | `OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --analytic-fast-wave-amr method.in compact-slab mixed 128 2 4 1200` | Compact, nonzero periodic slab packet at fixed refinement. The numeric arguments are steps per period, signed amplitude index, steps to advance and the alternative solver's GMRES column budget per solve. Use `coarse` or `fine` for native uniform companions. |
| `gc-coupled-amr-norm.input` | `OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" -i method.in` | Bounded centre-halo crossing. Accepts `native`, `edge-face` and `composite-nodal`. Add the fixture block below for a mixed mesh with either alternative method. |

Fast wave reads a file containing exactly one method block. Some of the
centre-halo examples include a mesh block. Copy just their method block
for fast wave. For a bounded centre-halo mixed crossing, append the
following to the method block. `mesh = coarse` and `mesh = fine` make
uniform comparisons. Use `composite-nodal` or `edge-face` for
`mesh = mixed`. To run the separately configured periodic centre-halo
fixture, use `gc-coupled-amr-periodic-norm.input` and change `topology`
to `periodic-xyz`. [Example inputs](../../../input/test/ecsim-method)

```text
#begin amr_crossing: fixture
  mesh = mixed
  topology = bounded
#end amr_crossing
```

Check the effective selection before interpreting any result. Use
`FW_ANALYTIC_RUN` in the uniform analytic log, `FW_AMR_RUN` in
`fw-amr.jsonl`, or `FO_AMR_ECSIM_METHOD` in the centre-halo log.
Build commands and Table targets are in the [fast-wave test guide](../../../test/srcFastWave/README.md)
and the [centre-halo guide](../../../test/srcGCCenterHalo/COUPLED_AMR_CROSSING.md#select-a-solver-with-a-runtime-input-file).

### 18.3 Linear solvers and preconditioners

#### Native ECSIM

The production defaults are 30 GMRES columns per call and zero additional
calls. Use `ECSIMMaxIterPerCall` and `ECSIMMaxRestarts` in the build deck
or `max_iter_per_call` and `max_restarts` in `linear_solver: ecsim` on a
driver that reads the runtime block. Each restart solves for a correction
to the accumulated midpoint increment. For example, a cap of 60 and two
restarts allow up to 180 columns across three calls. Increasing the per-call
cap holds more Krylov vectors in memory. Increasing the restart count
retains the existing solution estimate and starts a fresh Krylov basis.
[Runtime syntax, precedence and counters](#setting-the-gmres-iteration-budget)

In a native application, set tolerance, block-Jacobi mode and residual
policy in the C++ driver before the first solve. For example, use the
following as a starting point for an unfiltered accuracy comparison. A
driver that reads a runtime solver file can apply its two budget overrides
after setting these defaults.

```cpp
namespace ECSIM = PIC::FieldSolver::Electromagnetic::ECSIM;
auto& solver = ECSIM::LinearSolverSettings;
solver.Tol = 1e-10;
solver.MaxIterPerCall = 60;
solver.MaxRestarts = 2;
solver.Preconditioner = ECSIM::LinearSolverPreconditioner::None;
solver.ResidualPolicy = ECSIM::LinearSolverResidualPolicy::Error;
```

For a performance pair, keep the same tolerance and try
`BlockJacobiMass`, which adds the local mass response to the identity,
or `BlockJacobiFull`, which extracts the full diagonal block. Keep
whichever reduces elapsed time with comparable residuals and physical
outputs. These values belong to the native driver API. The runtime
`linear_solver: ecsim` parser also accepts a GMRES implementation and
its arithmetic controls. With
the native matched spatial filter active, the code uses the smaller of
the requested tolerance and `9e-13`. Check the effective preconditioner,
`Tol`, `RelativeResidual`, `nGmresIterations` and `nRestarts` in the
native settings receipt and `ECSIM::LinearSolverReport`.
[Native solver and filter interactions](#711-field-solver-settings)

#### Selecting SHARE or AMPS GMRES

The ordinary host native ECSIM, constrained native AMR, and bounded
composite-nodal Maxwell solves share the `linear_solver: ecsim` block.
The default is the Fortran GMRES in the linked SWMF SHARE library.
Omitting the block or supplying only iteration budgets selects SHARE.
To request it explicitly and emit a backend receipt, use this block.

```ini
#begin linear_solver: ecsim
  gmres_implementation = share
#end linear_solver
```

Replace that block with the following one to select the optimized
C++ GMRES in [`src/utilities/gmres`](../../utilities/gmres/README.md).
One runtime file may contain one linear solver block. Add the settings
to an existing block when the deck already sets the iteration budget.

```ini
#begin linear_solver: ecsim
  gmres_implementation = amps
  orthogonalization = cgs2_block4
  gmres_threads = 1
  initial_guess = previous_field
#end linear_solver
```

| Property | `share` | `amps` |
|---|---|---|
| Arnoldi arithmetic | Existing Fortran SHARE GMRES with its historical single-pass Gram–Schmidt and double-precision reductions | Two-pass classical Gram–Schmidt with groups of four dot products, or two-pass modified Gram–Schmidt |
| Krylov workers per rank | One | One by default. The two classical passes can use a fixed OpenMP team through `gmres_threads`. |
| Native and constrained native AMR | Owns the rank-local rows and uses the field operator's existing value exchange | Uses the same rank-local rows and exchange. Classical Gram–Schmidt batches the coefficients into one MPI reduction per pass. |
| Bounded composite nodal | Stores rank-owned Krylov slices and gathers each trial field to every rank for the factored operator | Replicates the Krylov vectors on each rank and computes its dot products locally. The factored particle-response reduction still runs. |
| Compatibility | Use this setting for the historical ordinary-native Table results | Matching tolerance can produce a different iteration count and rounding-level field differences. Score the true residual and physics checks. |

The selector changes the linear algebra kernel. The application supplies
the Maxwell operator, field units, preconditioner, timestep and true
residual test to each backend. Both start from the previous accepted
electric field, represented as a zero increment when the operator uses
increment coordinates. A restart updates that estimate by solving for a
correction to the true residual. See [iteration and restart budgets](#setting-the-gmres-iteration-budget).

| Key | Values and effect |
|---|---|
| `gmres_implementation` | `share` (default) or `amps`. |
| `orthogonalization` | AMPS only. `cgs2_block4` (default) batches classical projections. `mgs2` immediately subtracts each projection and repeats the sweep. |
| `krylov_dot` | For `mgs2`, `original` uses the original ascending sum. `ordered_chunks` merges fixed 1,024-element partials in order. `interleaved4` advances four of those partials together with the same merge order. |
| `gmres_threads` | AMPS only. A positive integer, default `1`. Values above one require `cgs2_block4`, a host OpenMP build, a fixed team and rank bindings large enough for that team. |
| `initial_guess` | `previous_field` (default). `zero_perturbation` is admitted only by `native-constrained-amr`. |
| `native_preconditioner` | `native-constrained-amr` only. `none` (default), `block_jacobi_mass` or `block_jacobi_full`. See the [ECSIM README](README.md#native_preconditioner). |
| `max_iter_per_call`, `max_restarts` | Optional integer budgets shared by both implementations. Omitted keys inherit the application's settings. Bounded composite nodal also caps the entire solve at 250 Krylov columns. |
| `gmres_diagnostics` | `off` by default. `on` prints solve receipts and requests the extra first-residual and extrapolation screen on bounded solvers. Use `off` for timing. |

For the bounded wind driver, place the block in the case file passed to
`./amps --bounded-wind -i FILE.in ...`. Ordinary and analytic native
fast-wave accept a solver-only file with
`./amps --linear-solver FILE.in`. SW-1 accepts the block in its
application runtime input. The specialized periodic composite nodal,
edge/face and reconstructed whole-edge wave drivers use their own
solver controls. Other applications can call
`ECSIM::SolverConfig::ConfigureLinearSolverFromFile(path)` collectively
after `InitMPI` and before solving. A driver that already owns the input
document can call `ParseLinearSolverBlock`, `BroadcastLinearSolverInput`
and `ApplyLinearSolverInput`.

With an explicit implementation, look for `ECSIM_GMRES_V1` and check
`backend`, `orthogonalization`, `workers`, `columns`, `restarts` and
`status`. A GMRES team above one also emits `ECSIM_GMRES_OPENMP` on
each rank at startup. Compare the printed residual to its target or
use the independent physical residual in the bounded solve record.
A budget, timing, or thread-count request does not change which
backend the deck selects.

#### Composite nodal and edge/face fast wave

The **analytic fast-wave driver** accepts this method file for a
periodic mixed-mesh nodal test.

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
  preconditioner = volume
#end ecsim_method
```

| Nodal preconditioner | What it applies and when to try it |
|---|---|
| `archived` or omitted | Fourier inverse on the uniform analytic wave and electric-volume inverse on the AMR entry. Use for the baseline of the corresponding test. |
| `identity` | Unpreconditioned control for measuring the benefit of other options. |
| `volume` | Divides by the lumped electric volume of each master. This is the initial choice for the compact mixed test. |
| `vacuum-diagonal` | Includes the diagonal of the curl term along with electric volume. Compare with `volume` at the same timestep when the curl term is large. |
| `scalar-jacobi` | Adds the diagonal of a frozen, loaded plasma reference. Try it when the response of the plasma is important to the solve. |
| `point-jacobi` | Inverts the frozen reference's local Cartesian $3\times3$ blocks. Check whether the added setup and application cost is offset by fewer calls to the field operator. |

The selected inverse changes the search directions while GMRES still
solves the full particle-loaded equations. In a diagnostic run add
`dump_pre_solve = on` for replay data at steps 1 and 4. An explicit
non-archived preconditioner or an enabled dump produces a
`FW_NODAL_PC` receipt with actual columns, operator calls, true
residual and timings. Time normal runs with dumps disabled. Edge/face
uses the built-in Fourier-block inverse on the uniform wave and the
diagonal electric metric in the periodic AMR fixture. Its method file
contains just `method = edge-face`. The nodal preconditioner keys are
specific to the analytic-wave driver and the nodal method.
[Inverse formulas and example inputs](README.md#composite-nodal-preconditioning)

The analytic wave's seventh numeric argument is the omitted-field
fault switch. Leave it at `0` for an ordinary run. In the uniform
command, the sixth numeric argument `tight` switches the residual
target from `4.5e-13` to `4.5e-14` when set to `1`. The compact AMR
command ends with an optional **total** GMRES column budget for the
alternative solver. It defaults to 240, with a range of 1 to 2000.
For example, `1200` permits multiple Krylov cycles and keeps the wave's
original residual target. This positional argument and the native
per-call and restart input refer to different solver paths.
[Wave commands and scores](../../../test/srcFastWave/README.md)

#### Reconstructed whole edge

In the fast-wave runtime file set `method = whole-edge-reconstructed`.
Omit `initial_guess` or set it to `previous` to start from the old
three-dimensional electric field. In a nonzero compact AMR packet,
`initial_guess = axial-predictor` first computes a transverse-invariant
estimate and lifts it onto the full mesh. GMRES still solves and checks
the full three-dimensional rows. The method uses its own electric-mass
diagonal. Compare the predictor using the axial and full-space columns
and time together. Inspect `RECONSTRUCTED_3D` in the AMR history for
the initial and final residuals. Use `whole-edge-reconstructed-slab`
only for the reduced reference, where the solution is invariant in the
transverse directions. [Reconstructed method controls](../../../test/srcFastWave/README.md#reconstructed-whole-edges-on-the-compact-periodic-slab)

#### Bounded composite nodal

The bounded wind commands select either the laboratory or the relative
current. The wind driver uses volume-scaled, unpreconditioned GMRES
with a 60-column cycle, a 250-column total budget and a volume-weighted
certificate of `1e-10`. The wind solver has its own defaults. The
analytic-wave `preconditioner` key applies only to the wave inputs.
For the small bounded cavity fixture, use `AMPS_CAVITY_PC=volume`
(default), `C-point` or `C-patch`. The cycles need the matching
hierarchy file through `AMPS_CAVITY_CYCLE_FILE`. They reduced columns
in some archived cases but added more cost per solve. The two weighted
point sweeps and separate Schwarz arms are offline tests. Those
measurements cover the stated fixtures.
[Bounded cavity setup and results](../../../test/srcFastWave/NODAL_PRECONDITIONERS.md#bounded-cavity-and-absorbing-sphere)

### 18.4 Native ECSIM extensions and boundary policies

These controls configure the named portions of the update. Use each option
on its declared topology and mover path and check the effective startup
receipt. The examples illustrate individual selections.

| Component | Effect and appropriate use | Selection |
|---|---|---|
| Species model | Full-orbit tracks $x,v$. GC evolves $X,v_\parallel,\mu$ and contributes its own polarization and magnetization terms to native ECSIM. GC is an experimental species coupling on the native field grid. | Enable `_PIC_GYROKINETIC_MODEL_MODE_`, select GC species in the driver and allow the experimental coupling. See [GC species](#8-guiding-centre-species) and [permission](#103-allowing-the-gc-coupling). |
| Laboratory and comoving current | Laboratory current is the production default. Comoving current uses a smoothed mass-weighted flow and its motional field in the particle response. The baseline `LocalSmoothed` estimator requires positive plasma mass at every corner and a periodic, uniform, standalone full-orbit mesh. The other estimators are development controls with their own gates. | Set `_PIC_ECSIM_COMOVING_CURRENT_` in the build deck or use the collective `ComovingCurrent::Configure(...)` API before the first solve. See [requirements and modes](#optional-full-orbit-comoving-current). |
| Matched spatial filter | `full-periodic` wraps all filter directions. `flat-seam` cuts filter links across one seam of a periodic mesh. `bounded-body` uses a bounded uniform static-Dirichlet box with an optional stationary sphere. In the supported mixed GC/full-orbit build, the gather and current scatter are paired and the filter participates in the electric operator. | `field_solver: ecsim` with `filter = off`, `full-periodic`, `flat-seam`, or `bounded-body`. Add `seam_axis` for `flat-seam`. Use SW-1 `-i FILE` or the collective `SpatialFilter::Configure` API. See [build constraints and startup order](#102-spatial-filter). |
| Magnetic diffusion | Adds an EMF inside Faraday's curl. Lagged constant/minmod reconstructions use old B. Midpoint constant diffusion enters the electric solve. Use the supported uniform periodic full-orbit development build to measure front smoothing and wave damping. Default is off. | Call `MagneticDiffusion::ConfigureFromFile` in the driver or use the typed API. The standalone `magnetic_diffusion` block accepts `time`, `space` and `fixed_speed_over_c`. See [supported combinations and example](#runtime-reconstruction-file-and-typed-startup-api). |
| Outer field and particle boundaries | Periodicity is selected in the build and governs the whole box. Native bounded drivers configure field faces and field callbacks separately from particle exits and injection. Bounded alternative-method fixtures use their own wall rows and lifts. | Use `_PIC_BC__PERIODIC_MODE_` for topology, and `DomainBC`, `ECSIM::set*_BC` and the particle boundary machinery for a native bounded case. See [field faces](#75-field-boundary-conditions-bounded-domain) and [particle exits](#78-particle-exits-at-the-domain-boundary). For the bounded wind advances (`native-constrained-amr`, `composite-nodal`) the electric closure, the wall sample of B and the reservoirs are chosen per face: see [field solver and particles](#boundary-conditions-of-a-bounded-wind-field-solver-and-particles). |
| Internal sphere | The particle callback handles absorption, reflection or local charge-limited ambipolar collection. The full-orbit material-policy path supports analytic trajectory contact and its endpoint alternatives. The field-through mesh uses homogeneous Maxwell coefficients with `relative_permittivity = 1`. | In the bounded full-orbit SW-1 driver use `-i FILE` with `material: sphere`, or register the geometry and configure the policy through the API. See [particle geometry, policies and restrictions](#spherical-particle-collection-in-full-orbit-ecsim). |
| Fixed-hierarchy AMR particle transport | Conservative transport preserves represented particle number when the base weight changes across blocks. `collective` and `neighbors` choose how owner weights arrive. `interface-presplit` adds samples on the supported bounded body-free fixture. These choices affect particle bookkeeping or sampling. Mesh construction determines where refinement occurs. | Use `amr: ecsim` with `weight_transport`, `weight_exchange` and `particle_population` in a supported driver, or call `AMRPolicies::ConfigureFromFile`. See [settings and restrictions](#fixed-hierarchy-amr-policies). |
| Charge and Gauss controls | The native FLUID correction, experimental full-orbit particle relocation, and periodic projection diagnostics are separate operations. The constrained relocation changes particle positions and has bounded/uniform and periodic test configurations. Per-cell continuity and prescribed-trajectory ledgers measure the error of a selected update. | Use `#DIVE` in coupled mode, or `GaussCorrection::Configure(...)` in the dedicated full-orbit experiments. The face-cloud verification has its own `--fo-charge-cloud` selection. See [coupled mode](#13-coupled-operation-fluid-coupler), [relocation](#time-evolved-constrained-charge-correction) and [charge transport](#selecting-the-full-orbit-charge-transport-experiment). |

### 18.5 Charged-sphere and S1 verification paths

The bounded `gc-coupled-amr-norm` executable also accepts
`--linked-charge-cavity-uniform`, `--linked-charge-cavity-amr`,
`--linked-charge-shell-uniform`, and `--linked-charge-shell-amr`. These
flags run the compatible edge/face reference with a prescribed source.
It solves a Dirichlet potential problem on the selected mesh, scatters a
specified impact path to its contact point, and checks retained weak charge
and field work. The shell variants measure the monopole and dipole fields
from prescribed surface charge. Live contact-time feedback, a persistent
mixed-mesh charge source in composite nodal, and a charged composite-nodal
restart remain open. The bounded composite-nodal `--nodal-cavity-central`
with `AMPS_CAVITY_BODY=absorb` exercises a separate particle-loss fixture.
[Launches and checks](../../../test/srcGCCenterHalo/README.md#compatible-charged-cavity-on-the-fixed-amps-hierarchy) ·
[Charged-sphere verification status](CHARGED_SPHERE_AMR_VERIFICATION_PROPOSAL.md)

S1 is a paused research prototype with its own trajectory-current and
particle-work pairing. There is no supported application `.in` selection
for S1. Its development state is preserved in the [S1 handoff](../../../S1/handoff.md).

### 18.6 Tune a run with controlled comparisons

1. **Establish a short baseline.** Use the closest supported fixture.
   Save its input and effective startup receipt, timestep, mesh, particle
   weights and seed. In a paired test keep the current law, physical
   duration and marker loading fixed. A change from laboratory to
   comoving current changes the Maxwell source and needs its own comparison.
2. **Size the linear solve.** Check the returned residual on the original
   equations. If the residual is still falling at the cap and memory
   permits, try a longer GMRES call. If basis storage limits the call
   length, try additional restarts and check the reduction per cycle.
   For a residual that stalls, check units, boundary rows and the chosen
   preconditioner before spending a larger budget. Use each method's own
   residual definition. A plain native residual and the weighted
   native constrained residual have different normalizations.
3. **Time a successful solve.** Compare setup plus advance time in separate
   runs with the same rank layout, output cadence and residual target.
   Record actual GMRES columns, restarts and operator calls. Include
   preconditioner setup and application, or axial predictor work, where
   applicable. Smaller iteration counts can take longer when each
   iteration costs more.
4. **Check discretization and sampling independently.** First halve the
   timestep at fixed mesh, then change the mesh at fixed timestep over
   the same physical interval. Match represented weights when using a
   uniform mesh to judge a refinement interface. For waves compare
   phase, polarization, damping and reflection with the discrete
   reference. For wind compare magnetic fluctuations, species drift
   and temperature, particle occupancy and the work ledger. Apply the
   charge and surface checks separately when those effects are part
   of the intended application.

## Optional full-orbit comoving current

The Maxwell current and the species mover are independent selections. For the experimental
full-orbit comoving current, keep `MoverIntegratorMode=Lapenta2017`. To make this current the
executable's default on a periodic mesh, put the following in the AMPS build input,
reconfigure and rebuild.
The default in `picGlobal.dfn` is `_PIC_MODE_OFF_` (laboratory current).

```text
#General
  define _PIC_ECSIM_COMOVING_CURRENT_ _PIC_MODE_ON_
#endGeneral
```

The driver can override either build default. Call the collective API with the same mode on
every rank after MPI initialization and before the first ECSIM solve. Choose `Mode::Laboratory`
for a baseline using the same executable.

```cpp
#include "ecsim/comoving_current.h"
namespace Current = PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent;
Current::Configure(Current::Mode::LocalSmoothed);
```

| Configuration | Required selection for `LocalSmoothed` |
|---|---|
| Domain and hardware | A uniform 3-D periodic mesh on the CPU, with no registered internal surface or cut-cell boundary triangles |
| Species and weights | All species flags full-orbit. In a GC-capable build, clear the flags before loading markers (section 8.1). Charged markers must have positive finite represented weight and mass. Neutral markers do not contribute to the plasma velocity |
| Fields and timestep | Centre-based B, `TimeStepMode=SingleGlobalTimeStep`, finite positive `ECSIM::dtTotal`, `ECSIM::theta=0.5`, nonrelativistic mover |
| Coupling and corrections | `CouplerMode=off`, `DoDivECorrection=false`, `CorrectionFactorDivE=0`, matched spatial filter `off` |

Every physical corner must receive finite positive represented mass from the charged markers
at **each** solve, before velocity smoothing. A corner can receive contributions from several
neighbouring cells. If its total is zero, the solve stops. There is no configurable vacuum
velocity or density floor. This matters in an emptying wake even when the upstream loading
satisfies the check. [Current API](comoving_current.h) · [Startup and mass checks](comoving_current.cpp)

The SW-1 test runner exposes `--full-orbit --comoving-current` on the `application_screen.py run`
command. The driver uses `AMPS_SCREEN_FULL_ORBIT=1` to select the movers and
`AMPS_SCREEN_COMOVING_CURRENT=1` to call the production API. These switches belong to that test
driver. The `filter =` key in a runtime `.in` file selects the separate particle–field filter
in section 10.2. [Regression command and input](../../../test/srcGCUniformOscillation/README.md#full-orbit-comoving-current-regression)

### Native full orbit on a bounded mesh

The standalone native full-orbit deposit and matrix check actual leaf
contacts in a non-uniform-capable build. A mixed-level contact produces
`ECSIM_NATIVE_MIXED_LEVEL_UNSUPPORTED` before field deposition or
matrix assembly, including on one rank. An equal-level mesh can use the
ordinary laboratory-current advance in that build. The optional native
bounded corner publication and the bounded-relative setup documented
below use a uniform build. For the fixed central 2:1 wind patch, the
fixture uses the composite-nodal bounded advance. [Details of the guard and moment exchange](README.md#native-full-orbit-mixed-level-guard)

**Scope of the refusal.** The [contact check](../pic_field_solver_ecsim.cpp#L511)
requires a 3-D non-uniform build with GC compiled out, periodicity off
and the coupler off. A standalone **periodic** full-orbit build with
GC compiled out can bypass that check. Treat legacy native mixed
resolution as unsupported there too. The crossing and analytic-wave
drivers reject native mixed cases separately. GC-enabled builds have
a distinct [matrix resolution check](gc_magnetization.h#L45).

**Known limitation of the default magnetic gather.** In the bounded
uniform 32³ laboratory-current wind at 0.10 s per step, the interior
magnetic fluctuation grew faster with centre-trilinear B than in a
private experiment that first volume-projected B to corners and then
used CIC in the response and push. The effective e-folding times over
steps 10–30 were 8.12 and 11.75 steps. At 5 s the RMS departures from
the 1.5 nT guide were 7.44 and 3.27 nT, respectively. Both runs slowed
and heated the plasma. Growth slowed after step 30. These interval
rates apply only to this uniform laboratory-current launch. Native
centre-trilinear B remains the default. The projected gather in this
comparison has no native runtime switch. Selecting relative current
changes the Maxwell source separately.
[Uniform experiment](../../../test_output/gc_pic/native-amr-closure.7dHMDrH0/REPORT.md) ·
[Interior RMS calculation](../../../test_output/gc_pic/native-amr-revision4.fYzB5WMr/growth.py)

### Experimental fixed-AMR native assembly

Use the standalone, scalar host MPI full-orbit wind build with
`AMPS_LINKED_COCHAIN_PUSH`, Lapenta2017, Gaussian NORM, centre-based B,
one global timestep and midpoint centering. For the mixed fixture the
build deck sets `MeshType=non_uniform`, `BlockCells=4,4,4` and
`_PIC_BC__PERIODIC_MODE_` to `_PIC_BC__PERIODIC_MODE_OFF_`. The
fixture supplies uniform initial fields, fixed electric wall values
and exterior drift. Use this path for a fixed patch. The absorbing
sphere has an additional [fine-cell clearance rule](#bounded-wind-with-a-refined-patch-around-the-sphere).
Live regridding,
general wall callbacks, charged-body field coupling, restart, magnetic
diffusion, spatial filtering and Gauss correction are outside the tested
configuration. [Build used for the comparison](../../../test_output/gc_pic/native-amr-implementation.RP7QPp2g/configured-wind-build.input)

Save the following as `native.in` for the wind driver. Its method
and source blocks are required. The other blocks supply the tested
weight exchange and solver budgets. [Copyable test deck](../../../input/test/ecsim-method/native-constrained-amr-wind.in)

```text
#begin ecsim_method: full_orbit
  method = native-constrained-amr
#end ecsim_method
#begin native_source: ecsim
  current = bounded-relative
  compare_reference = off
#end native_source
#begin amr: ecsim
  weight_transport = conservative
  weight_exchange = neighbors
  particle_population = none
#end amr
#begin linear_solver: ecsim
  max_iter_per_call = 60
  max_restarts = 4
#end linear_solver
```

| Key | What you can change |
|---|---|
| `current` | `laboratory` deposits the laboratory current. `bounded-relative` removes a source constructed from the smoothed local drift and its motional field. Both use the same particle force in the box frame. Relative current can omit advection of net charge, so use a charge-transport test before applying it to a charged wake. The relative-current AMR fixture uses the prescribed central 2:1 cube. |
| `compare_reference` | `on` adds a matrix-free solve on the frozen state, compares both operator actions and checks the stored field update. Use it for a short verification run. `off` is the default and the setting for timing. |
| `max_iter_per_call`, `max_restarts` | The driver defaults to 60 columns per call and four additional calls. For example, `30` and `12` exercised the restart path in a two-step control. Start from the 60/4 baseline for the wind. Tune the cap and restart count at the same physical residual target. |
| `weight_transport` | Set `conservative`. On crossing a block interface, the new correction preserves the marker's represented weight. The wind driver defaults to this policy when the AMR block is absent. |
| `weight_exchange` | `neighbors` uses cached peer requests and `collective` uses the collective exchange. Both publish the owner block weights used during a crossing. |
| `particle_population` | Set `none`. The fixture selects the upstream sampling with its own `original` or `fine` argument. |

The native constrained solve uses the identity preconditioner unless
`native_preconditioner` selects block Jacobi. Its
internal target is `9e-11` and its free-row certificate is `1e-10`,
based on the original midpoint equations weighted by inverse square
root of master volume. These values are fixed in this mode. The
iteration and restart keys control the budget. An application using
the typed API calls `ECSIM::NativeAMR::Enable(settings, compareReference)`
collectively after the mesh, fields and mover are initialized and
before the first step. Set the supported linear-solver controls before
calling `Enable`. [Implementation and equations](README.md#experimental-native-ecsim-assembly-on-a-fixed-bounded-21-mesh)

Run each command in a fresh directory with `PT/plots`. Set `AMPS_EXE`
to the absolute path to the bounded wind executable. Put `native.in`
in the first case directory.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i native.in mixed-wind 16 50 .1 fine 8054
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind composite-nodal mixed-wind 16 50 .1 fine 8054
```

These are matched comoving-current arms. For a laboratory pair, set
`current = laboratory` in the first deck and use `composite-nodal-lab`
in the second command. The arguments after the method select the
scenario, base cells per axis, number of steps, timestep in seconds,
loading and seed. The example uses a 16³ base, 7,680 physical leaves
and a 5 s duration. To halve the timestep at the same duration and
grid, replace `16 50 .1` with `16 100 .05`. This investigates
timestep sensitivity. For a uniform fine companion to the example,
use `wind 32` in place of `mixed-wind 16`.

`original` loads eight markers per species per leaf with weights
proportional to leaf volume. `fine` uses the represented weight of a
fine-cell marker throughout the box. It loads eight per species in a
fine cell and 64 in a coarse cell, using independent samples. Inspect
`LUNAR_PARTITION` for the per-rank particle capacity before scaling
this test. The launch requires more than 1.25 times the planned
per-rank count, and incoming particles consume additional slots.
The four-rank runs with `fine` passed the local capacity check. The
one-rank check used `original` to fit the same build. Compare solver
variants with the same population and seed and verify their
`WIND_TUPLES` launch and inlet receipts.

Look for `ECSIM_NATIVE_CONSTRAINED_AMR_V1` to confirm the row count,
current law, shadow check, timestep and GMRES budget that ran.
`WIND_NATIVE_AMR_SOLVE` reports the step, weighted residual,
GMRES columns, field and source work defects, push count, restarts,
operator calls, and the three reference diagnostics in that order.
With `compare_reference = off` the three reference entries are zero.
`ECSIM_COMPOSITE_NODAL_V1` and `WIND_NODAL_SOLVE` identify the
composite-nodal control and its per-step results. [Scored comparison and exact build commands](../../../test_output/gc_pic/native-amr-implementation.RP7QPp2g/REPORT.md)

### Uniform bounded wind with an absorbing sphere

Use the same bounded host build with internal-boundary support and the
runtime `native.in` deck above. For the composite-nodal arm, save the
following as `nodal.in`. The bounded wind driver selects the comoving
current for this composite-nodal deck and uses its standard solver
budget. The existing positional `composite-nodal` selector is also
available with the default trajectory geometry.

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
#end ecsim_method
```

Append this material block to either deck to select absorption by
endpoint cell. Use `particle_geometry = trajectory`, or omit the
material block, to select the default analytic sphere.

```text
#begin material: sphere
  particle_boundary = absorb
  particle_geometry = endpoint
  relative_permittivity = 1
#end material
```

Run each command in a separate directory with `PT/plots`. This fixture
puts a sphere of radius 1,737.4 km at the centre of a fixed Cartesian
box.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i native.in body 32 100 .1 fine 8054
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i nodal.in body 32 100 .1 fine 8054
```

For the corresponding empty-box control, remove the material block
and replace `body` with `wind`.
The arguments set 32 cells per axis, 100 steps of 0.1 s, eight markers
per species per cell before geometric exclusion, and the launch/inflow
seed. The tested current setting is comoving for both solvers.

The driver uses the selected solid when it loads plasma. With
`trajectory`, it excludes marker positions on or inside the sphere.
With `endpoint`, it leaves every cell whose centre is strictly inside
the radius empty. Each solver uses the same loading rule for a given
geometry. [Contact equations and numerical effects](#spherical-particle-collection-in-full-orbit-ecsim)

The `WIND_SPHERE` receipt confirms the radius, collision geometry and
vacuum material assumption. `WIND_SPHERE_STEP` reports the cumulative
absorbed electron and ion counts and their signed charges in Gaussian
NORM. Its last field is the integrated retained charge for trajectory
geometry and `unavailable` for endpoint geometry.
`WIND_SPHERE_ANALYTIC_INTERIOR` counts live markers inside the analytic
radius at each snapshot. A nonzero count is allowed only from untagged
cells in endpoint mode.

An application using either bounded solver can set
`BoundedCompositeNodal::Settings::fieldThroughAbsorbingSphere = true`.
Select `Absorb` and either `Trajectory` or `Endpoint` via
`SphereMaterial::Configure`, then register one stationary interior sphere
with a callback that uses the sphere policy. For trajectory mode,
register `InsulatingBodyCharge` before centre allocation and initialize
it after mesh setup. Leave the store disabled for endpoint mode.
Enable the chosen field advance after those steps. Both solvers require
the bounded host Lapenta2017 mover and unit relative permittivity. Their
full-cell field grid extends through the sphere.
The field equations contain no source from the collected charge.
[Field and contact equations](README.md#standalone-bounded-composite-nodal-advance)

### Bounded wind with a refined patch around the sphere

Use the same `native.in` and `nodal.in` decks and the same material
selection as for the [uniform wind fixture](#uniform-bounded-wind-with-an-absorbing-sphere).
The `mixed-body` command builds the central 2:1 patch before the mesh
is allocated and distributed. Use the non-uniform mesh build with
conservative particle-weight transport. The matched empty-box controls
take `mixed-wind` with the material block omitted.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i native.in mixed-body 16 100 .1 fine 8054
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i nodal.in mixed-body 16 100 .1 fine 8054
```

The base spacing is 849 km. The central 6,792 km cube has 424.5 km
cells, the same spacing as the uniform 32³ companion. With `fine`,
the launch uses the same represented weight on both levels, with
64 candidate markers per species in a coarse cell and eight in a
fine cell. Absorption and initial exclusion use the selected solid.

The solver checks that the sphere's bounding box, padded by one
fine cell in each direction, lies entirely in the fine region. This
keeps the endpoint cell and the trajectory deposition stencil away
from the coarse–fine transition. In trajectory mode the fixture
registers the uniform fine region with
`InsulatingBodyCharge::RegisterUniformRegion` before centre
allocation. Initialization checks that the region is aligned with
its cell lattice and that one owner supplies each centre. The
solver deposits each accepted contact on that lattice, then sums the
retained charge over those centres using the fine cell volume.
Endpoint mode uses the signed impact tally. These fixed-patch runs
qualify absorption and charge accounting with the surface inside
the fine region. The collected charge is diagnostic in both modes.

### Boundary conditions of a bounded wind: field solver and particles

This section shows how to close the six outer faces of a bounded wind
run (`native-constrained-amr` or `composite-nodal` advance, with or
without an absorbing sphere). Three choices are made separately, each
per face, and they have to fit each other:

1. the **electric closure of the field solve**: the wall electric field
   is fixed, or the wall rows stay in the solve with an outgoing
   (characteristic) condition;
2. the **wall sample of old B that the particles see**: interior
   average, prescribed background, or background ghost cells;
3. the **particle boundaries**: reservoir injection, removal at the
   faces, absorption at the body.

Faces are named in box coordinates, `x-min x-max y-min y-max z-min
z-max`, whatever the direction of the flow. In the API a set of faces is
a bit mask with bit `2*axis+high`: x-min 1, x-max 2, y-min 4, y-max 8,
z-min 16, z-max 32, all six 63.

#### Where each choice is made

| Choice | Runtime key and block | API field | Default |
|---|---|---|---|
| Electric closure | `field_boundary` = `pinned` or `characteristic`, in `lunar_wind: setup` | `BoundedCompositeNodal::Settings::openFields` | `pinned`: E fixed on the six faces |
| Faces that use the characteristic closure | `characteristic_faces` = `all` or a list of faces, in `lunar_wind: setup` | `BoundedCompositeNodal::Settings::openFaces` | `all` (63) |
| Faces with prescribed wall B | `boundary` = `interior-average`, `prescribed` or a list of faces, in `bounded_magnetic: ecsim` | `BoundedMagnetic::Settings::prescribedFaces` | `interior-average` (0) |
| Faces with background ghost cells | `ghost` = `none`, `all` or a list of faces, in `bounded_magnetic: ecsim` | `BoundedMagnetic::Settings::ghostFaces` | `none` (0) |
| Faces with a particle reservoir | `reservoir_faces` = `x-max`, `all`, `none` or a list of faces, in `lunar_wind: setup` | `MoonPlasma::Parameters::reservoirFaces` | `x-max` |
| Absorbing body | `particle_boundary`, `particle_geometry` in `material: sphere` | `SphereMaterial::Configure` | no body |
| Optional wall treatments | `refill_faces`, `refill_layers`; `relax_faces`, `relax_layers`, `relax_electric`, `relax_magnetic`; `periodic_axes`, in `lunar_wind: setup` | `BoundedCompositeNodal::Settings::relaxFaces`, `relaxLayers`, `relaxElectric`, `relaxMagnetic`, `periodicAxes`; refill has no solver field | off |

The `lunar_wind: setup` block belongs to the application `srcMoonPlasma`
([key reference and equations](../../../srcMoonPlasma/BOUNDARIES.md)).
The `--bounded-wind` verification fixture run without that block always
fixes E on the six faces. Another application sets the two electric
fields in the settings it passes to `BoundedCompositeNodal::Enable` or
`NativeAMR::Enable`, and the magnetic ones in the member
`magneticGather` of those settings:

```cpp
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
FS::BoundedCompositeNodal::Settings s;   // electric, magnetic, exteriorDrift: the uniform background
s.openFields=true;                       // characteristic closure ...
s.openFaces=1u;                          // ... on x-min only; E fixed on the other five faces
s.magneticGather.ghostFaces=62u;         // background ghost cells behind the five fixed faces
s.magneticGather.reconstruction=FS::BoundedMagnetic::Reconstruction::LevelLocal;
```

`characteristic_faces` needs `field_boundary = characteristic`; an empty
set is refused (use `field_boundary = pinned`). `characteristic_faces`
with a subset of the faces and `ghost` are experimental (added
2026-12-27).

#### 1. Electric closure of the field solve

The solve is for the midpoint electric field on the corner nodes. Write
$e=E-E_0$ and $b=B-B_0$ for the departures from the uniform background.

- **Fixed (`pinned`).** On an outer face the three components of E keep
  $E_0$, so $e=0$ there and those rows are not part of the linear
  system. A field perturbation that reaches the face is reflected. The
  boundary-work table `field-boundary-work.tsv` is zero on such a face.
- **Characteristic.** The wall nodes are unknowns of the solve. The
  incoming perturbation characteristic $e_t+n\times b$ is set to zero
  ($n$ the outward normal, $e_t$ the tangential part of $e$). This adds
  the positive trace term $s\Gamma$ to the matrix, which becomes
  $D+s^2L^TV_BL+4\pi sK+s\Gamma$ with $s=\Delta t/2$. The condition
  matches a normally incident vacuum wave. Oblique incidence and the
  plasma can still give reflection.
- **Per face.** With a list in `characteristic_faces`, $\Gamma$ is built
  from the listed faces only. Every node on a face that is not listed is
  fixed. This includes the nodes on an edge or a corner that the fixed
  face shares with a listed face.

Both closures take $E_0$ and $B_0$ as the steady incident state. A
time-dependent incident field is not covered.

#### 2. Wall sample of B seen by the particles

B is stored at the cell centres and the particles interpolate it from
corner values. A corner on the box wall has cells on one side only, so
it needs a rule. The rule changes the field used by the deposit and the
mover. It does not change the Maxwell step or the stored B.

- **`interior-average`.** The volume average of the interior cells at
  the node.
- **`prescribed`.** $B_0$ at the node, i.e. a zero perturbation.
- **`ghost`.** One mirror layer of ghost cells behind the face holds
  $B_0$. The node averages over its interior cells and their ghost
  images: the interior average of the perturbation times 1/2 for every
  ghost face the node lies on. Nothing is stored.

The ghost sample is the one that agrees with the field solve on a face
where E is fixed: with $e=0$ on the wall, Faraday's law leaves the ghost
cells at $B_0$, and the divergence of the cell field at the wall nodes,
counted with the ghost cells, stays zero. In the runs below the
divergence of the field seen by the particles in the cells touching the
side walls was below 1e-7 nT with ghost cells on fixed faces (MU5, MU6),
against 0.09 to 2.6 nT with the other two samples (MU1, MU3, MU4). On a
characteristic face the wall E changes, so a ghost layer at $B_0$ there
is an imposed value. The keys, their combinations and the receipt are in
[Bounded magnetic sampling](#bounded-magnetic-sampling).

#### 3. Particle boundaries

- **Removal.** The Lapenta mover deletes every particle that crosses an
  outer face. There is no reflection.
- **Reservoir.** Each face in `reservoir_faces` injects the drifting
  Maxwellian of the undisturbed wind, with the one-sided flux of that
  distribution through the face
  ([formula and sampling](../../../srcMoonPlasma/BOUNDARIES.md#particle-reservoirs-and-budgets)).
  `x-max` alone feeds only the inflow face of a wind along negative x.
  `all` adds the thermal influx through the side faces and the exit
  face. The reservoir is the undisturbed wind everywhere, also where the
  wake crosses the exit face.
- **Body.** `material: sphere` with `particle_boundary = absorb`
  ([sphere set-up](#uniform-bounded-wind-with-an-absorbing-sphere)).
- **Budget.** `boundary-flux.tsv` lists per step, face, species and
  direction the particles that crossed.

The reservoir choice is independent of the two field choices. Removing
the reservoir of the exit face did not change the field at that face in
a test without a body (run X3 below).

#### 4. Optional wall treatments

With E fixed on the side faces of a flowing wind, the magnetic
fluctuations in the cell layers next to those faces grow. In MU6 the
largest wall-layer rms over the interior rms was 1.51 at 50 s and 4.38
at 100 s. Three optional treatments remove that growth. Each defaults to
off, and a deck without them runs as before.

- **Refill** (`refill_faces`, `refill_layers`). Every step the wind
  driver replaces the markers in the cell layers next to the listed
  faces by the undisturbed drifting Maxwellian. The field solver is not
  involved, so there is no API field.
- **Relaxation** (`relax_faces`, `relax_layers`, `relax_electric`,
  `relax_magnetic`). A sponge band in the field solver. After each field
  update it scales $e$ on the free nodes of the band and applies one
  magnetic-diffusion step through the curl, so the discrete divergence
  of B is unchanged. The field inside the band is damped by design and is
  not part of the solution.
- **Periodic y and z** (`periodic_axes`). The solver identifies the
  electric nodes of the two faces of a periodic axis, and the drift
  filter wraps. The wind driver moves the markers that leave through a
  periodic face to the opposite face. The body then has images every box
  width.

The equations, ranges and receipts are in the
[wall-treatment library](../../../srcMoonPlasma/BOUNDARIES.md#wall-treatment-library-experimental-added-2026-12-28).
Another application sets the solver half in its settings:

```cpp
s.relaxFaces=60u;        // y-min y-max z-min z-max
s.relaxLayers=6;         // band width in base cells
s.relaxElectric=0.1;     // e <- (1 - 0.1 w) e,  w = ((N-d)/N)^2
s.relaxMagnetic=0.05;    // eta = 0.05 w h^2/dt
// or instead: s.periodicAxes=6u;   // y and z periodic (bit d = axis d; x is refused)
```

The periodic marker transfer and the refill are in the wind driver
(`test/srcGCUniformOscillation/bounded_wind_comparison.h`). Another
application that sets `periodicAxes` has to move its own markers across
the periodic faces.

Restrictions: `relaxFaces` and `periodicAxes` need
`native-constrained-amr` with the distributed or replicated field
partition (`owned` is refused). `periodicAxes` also needs the uniform
chart and no open, ghost or prescribed face on that axis.

Status: experimental (added 2026-12-28). In 100 s runs with the MU6
set-up, 64 markers and one seed, each treatment removed the growth (1.07,
0.99 and 1.03 at 100 s for refill, relaxation and periodic). None made
the interior noisier, and the wake readings matched the untreated run.
The time per step rose by
18 %, 71 % and 3 %. The treatments have not been run with
`refined_width_km > 0` or combined.

#### How to combine the choices

1. **Use the characteristic closure on the face where the disturbance
   leaves the box**, i.e. the exit face of the wake. With E fixed there
   the field piled up once the wake reached the face: 26.5 and 34.9 nT
   at the exit face at 50 s (MU5, MU4) against 0.35 to 0.36 nT with an
   open exit (MU3, MU6).
2. **Fix E only on faces where the solution stays the undisturbed
   wind**: the inflow face, and the side faces of a box wide enough that
   the wake disturbance does not reach them. A fixed face reflects what
   reaches it.
3. **Select ghost cells on exactly the faces where E is fixed, and keep
   `interior-average` on a characteristic face.** Do not prescribe B on
   the exit face: that gave a two-cell pattern normal to the face
   (correlation of the first two cell layers −0.86 with the exit face
   prescribed, −0.07 without; runs U1 and X2). Do not prescribe B on the
   side faces together with the characteristic closure: the field at
   those faces grew to 5.5 nT in 50 s (MU1).
4. **Choose the reservoirs separately.** All runs in the table below
   used `reservoir_faces = all`.

#### Recommended set-up for a wind along negative x past an absorbing body

Open exit face, fixed E and background ghost cells on the other five
faces (run MU6):

```text
#begin lunar_wind: setup
  ...
  field_boundary = characteristic
  characteristic_faces = x-min
  reservoir_faces = all
#end lunar_wind

#begin material: sphere
  particle_boundary = absorb
  particle_geometry = trajectory
  relative_permittivity = 1
#end material

#begin bounded_magnetic: ecsim
  boundary = interior-average
  ghost = x-max y-min y-max z-min z-max
  reconstruction = level-local
#end bounded_magnetic
```

For a wind along another axis, list the exit face of that wind in
`characteristic_faces` and the other five faces in `ghost`.

The alternative that needs neither experimental key is the
characteristic closure on the six faces with B prescribed on the inflow
face only (run MU3). It was usable for 50 s but has a faster growth of
the cell layers that touch the side faces:

```text
#begin lunar_wind: setup
  ...
  field_boundary = characteristic
  reservoir_faces = all
#end lunar_wind

#begin bounded_magnetic: ecsim
  boundary = x-max
  reconstruction = level-local
#end bounded_magnetic
```

Both set-ups need `field_partition = distributed` (or no partition key):
the route `field_partition = owned` refuses them (see the limits below).

#### Tested set-ups

All five runs: uniform mesh of 64³ cells of 212.25 km, absorbing sphere
of radius 1,737.4 km at the centre, wind 470 km/s along negative x,
64 markers per species per cell, step 2.5 ms, `native-constrained-amr`,
`field_partition = distributed`, `reconstruction = level-local`,
`reservoir_faces = all`, the same seed. Values at step 20,000 (50 s),
magnetic fluctuation $B-B_0$ in nT.

| Run | `field_boundary` | `characteristic_faces` | `boundary` | `ghost` | Box away from the wake | Exit face | Wall layer / ninth layer, largest of four side faces | Outcome |
|---|---|---|---|---|---|---|---|---|
| MU1 | `characteristic` | all | `x-max y-min y-max z-min z-max` | none | 2.858 | 0.482 | 7.78 | Not usable: growth at the side faces (5.5 nT at z-min) |
| MU3 | `characteristic` | all | `x-max` | none | 0.655 | 0.347 | 2.85 | Usable for 50 s. The cell layers touching two side faces grow |
| MU4 | `pinned` | — | `x-max y-min y-max z-min z-max` | none | 18.255 | 34.912 | 0.89 | Not usable: pile-up at the exit face |
| MU5 | `pinned` | — | `interior-average` | all | 15.023 | 26.545 | 0.47 | Not usable: pile-up at the exit face |
| MU6 | `characteristic` | `x-min` | `interior-average` | `x-max y-min y-max z-min z-max` | 0.574 | 0.363 | 1.51 | Quietest. Slow growth of the cell layer touching the side faces |

Columns: "box away from the wake" is the rms of $|B-B_0|$ over the
cells farther than 3,000 km from the axis through the sphere along the
wind; "exit face" and the side-face value quoted for MU1 are the rms per
component of the field parallel to the face in the four cell layers next
to it; the ratio compares the rms per component in the cell layer
touching a side face with that in the ninth layer. The low ratios of
MU4 and MU5 come from their disturbed interior, not from a quiet wall.

Earlier 4,000-step runs on the same mesh without a body, characteristic
closure on six faces: U1 (B prescribed on six faces) showed the two-cell
pattern at the exit face, X2 (exit face not prescribed) did not, and X3
(as U1 without the reservoir of the exit face) was unchanged from U1.

The records, decks and figures of these runs are in the campaign folder
`test_output/srcMoonPlasma/production_20261223/`
(`MOON_UNIFORM_MIXED_RESULTS.md`, `MOON_UNIFORM_PINNED_RESULTS.md`,
`MOON_UNIFORM_SIDEFREE_RESULTS.md`, `EXIT_TESTS.md`). That folder is not
tracked in git.

#### Receipts to check at startup

```text
ECSIM_BOUNDED_RADIATION_V1 vacuum-impedance incoming_perturbation=zero
ECSIM_BOUNDED_RADIATION_FACES_V1 open_mask=1 fixed_wall_nodes=20609
ECSIM_BOUNDED_MAGNETIC_V1 prescribed_mask=0 wall_nodes=0 reconstruction=level-local interface_samples=0
ECSIM_BOUNDED_MAGNETIC_GHOST_V1 ghost_mask=62 ghost_nodes=20609 electric_wall=mixed
```

These are the lines of MU6. The first appears with the characteristic
closure and is absent with `pinned`. The second appears only for a
subset of the faces; `open_mask` is the bit mask of the characteristic
faces. The fourth appears only with ghost faces; `electric_wall` is
`fixed`, `characteristic` (six faces) or `mixed` (a subset). During the
run, `field-boundary-work.tsv` must be zero on every fixed face.

#### Limits

- The per-face closure and the ghost sample were run on the uniform
  mesh only, for 50 s, on the route `native-constrained-amr` with
  `field_partition = distributed`. They have not been run on a refined
  mesh or with `composite-nodal`.
- `field_partition = owned` admits one boundary set-up only:
  `field_boundary = characteristic` on the six faces, `boundary =
  prescribed` on the six faces and `reconstruction = level-local`. It
  refuses ghost faces, a subset of characteristic faces and a face list
  in `boundary`. On the uniform mesh that admitted set-up is the one
  with the two-cell pattern at the exit face (U1); prescribed side faces
  are also what grew in MU1. Neither MU3 nor MU6 can run on that route.
- In MU6 the cell layer touching the side faces grows slowly against
  the interior: the ratio on the four side faces is 0.86 to 0.98 at 5 s
  and 1.09 to 1.51 at 50 s. The cause is not identified. Neither MU6 nor
  MU3 was followed to saturation.
- A fixed face reflects. If the disturbance of the body reaches a side
  face, widen the box or open that face.
- The local checks cover the trace term of a face subset (area, work,
  diagonal) and a one-dimensional vacuum pulse with one open and one
  fixed wall
  ([commands](../../../srcMoonPlasma/BOUNDARIES.md#local-verification)),
  and the ghost weights ([regression checks](#bounded-magnetic-sampling)).
  They do not cover oblique waves or a loaded wake.

### Bounded magnetic sampling

Use this optional block in the runtime `.in` read by `--bounded-wind -i`.
It applies to `native-constrained-amr` and `composite-nodal`, with or
without an absorbing sphere. The two settings are independent. Omit
the entire block for the historical behavior, or select it explicitly.

```text
#begin bounded_magnetic: ecsim
  boundary = interior-average
  reconstruction = constrained
#end bounded_magnetic
```

| Key | Value | Where it acts and what changes |
|---|---|---|
| `boundary` | `interior-average` (default) | At the physical box wall, estimate old B from the incident interior cells. Perturbations can reach the wall even though the wall electric field is fixed. |
| `boundary` | `prescribed` | Use the application's uniform background vector at all exterior wall nodes. This keeps the sampled magnetic and imposed electric fields consistent with the reference drift when the application supplies a force-balanced pair. |
| `boundary` | A space-separated selection of `x-min`, `x-max`, `y-min`, `y-max`, `z-min`, `z-max` | Prescribe B on only those faces. An edge or corner shared by several faces is prescribed if any one is selected. Faces refer to Cartesian coordinates regardless of the direction of flow. |
| `ghost` | `none` (default) | No ghost cells. Wall nodes that are not prescribed keep the interior average. |
| `ghost` | `all`, or a space-separated selection of `x-min`, `x-max`, `y-min`, `y-max`, `z-min`, `z-max` | Behind each selected face one mirror layer of ghost cells holds the application's uniform background, i.e. a zero perturbation. A wall node of such a face averages over its interior cells and their ghost images: the interior average of the perturbation times 1/2 for every selected face the node lies on (1/2 on a face, 1/4 on an edge of two selected faces, 1/8 at a corner of three). Nothing is stored and the Maxwell step is unchanged. A face cannot be both prescribed and ghost; a node on a prescribed face stays prescribed. Refused by `field_partition = owned`. Experimental (added 2026-12-27). |
| `reconstruction` | `constrained` (default) | Project the cell perturbations onto the independent electric nodes by volume. Recover hanging corners from the common coarse trace. |
| `reconstruction` | `level-local` | On a fixed 2:1 interface, average on the particle's own grid level. Covered parent values are means of eight child values. Missing fine neighbours come from trilinear interpolation of coarse centres. There is no change on a uniform mesh. |

A background ghost layer is a solution of Faraday's law only where the
wall electric field is fixed (in `srcMoonPlasma`: `field_boundary =
pinned`). The wall-node divergence of the cell field, counted with the
ghost cells, then stays at its initial value of zero and the field the
particles see in the cells touching the wall is free of divergence. With
the characteristic closure the wall electric field changes and the ghost
layer is an imposed sample. When ghost faces are selected the advance
prints one receipt. Its `electric_wall` is `fixed`, `characteristic`
(the six faces) or `mixed` (a subset of characteristic faces):

```text
ECSIM_BOUNDED_MAGNETIC_GHOST_V1 ghost_mask=63 ghost_nodes=24578 electric_wall=fixed
```

Use one block with one or more keys. A missing key takes its own default.
An empty block, an unrecognized key, a duplicate face or a mixture such
as `prescribed x-max` stops initialization. Separate face names by
spaces. For example, `boundary = x-min x-max` changes both ends of
the x axis. The benchmark solar wind travels toward decreasing x.
To isolate the **outlet alone**, use the following block.

```text
#begin bounded_magnetic: ecsim
  boundary = x-min
#end bounded_magnetic
```

For the combined magnetic wall and interface experiment, replace that
block with the following one.

```text
#begin bounded_magnetic: ecsim
  boundary = prescribed
  reconstruction = level-local
#end bounded_magnetic
```

The [constrained native deck](../../../input/test/ecsim-method/native-constrained-amr-bounded-magnetic.in)
and [composite nodal deck](../../../input/test/ecsim-method/composite-nodal-bounded-magnetic.in)
both select this combination, comoving current, and endpoint absorption.
The `material: sphere` block independently selects `trajectory` if an
analytic first contact and local charge tally are needed. Remove the
material block entirely for `mixed-wind` or `mixed-cold`. Gauss particle
relocation remains off.

From the repository root, with an absolute path in `AMPS_EXE` to the
bounded host executable described above, run each solver in a fresh
working directory.

```sh
root=$PWD
mkdir -p "$root/test_output"
for method in native-constrained-amr composite-nodal; do
  deck="$root/input/test/ecsim-method/$method-bounded-magnetic.in"
  run=$(mktemp -d "$root/test_output/magnetic-$method.XXXXXXXX")
  mkdir -p "$run/PT/plots"
  (cd "$run" && OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" \
    --bounded-wind -i "$deck" mixed-body 16 100 .1 fine 8054 >run.log 2>&1) || exit 1
  grep ECSIM_BOUNDED_MAGNETIC_V1 "$run/run.log"
done
```

The 16-cell base case prints the following line once on rank zero.

```text
ECSIM_BOUNDED_MAGNETIC_V1 prescribed_mask=63 wall_nodes=1538 reconstruction=level-local interface_samples=1924
```

Face bits in the order listed above have values 1, 2, 4, 8, 16 and
32. The wall count is the union of prescribed nodes. The interface
count includes both levels at coincident corners. Here the fine
patch contributes 1,538 samples and its coarse boundary adds 386.
The outlet-only example reports mask 1, 289 wall nodes and zero
interface samples. The two defaults report zeros for all three counts.

**Scope and interpretation.** The solver constructs the magnetic
sample once per old field before current deposition and reuses it in
the mover. The comoving source forms the motional field with the same
magnetic sample at each changed corner. Only the magnetic interpolation
changes directly. Cell-centred B still evolves, electric constraints
remain active, and the particle trajectories and subsequent fields can
respond. A prescribed wall does not clamp the first layer of cell
centres. This option supplies neither an absorbing wave condition nor
a surface charging model. Use the fixed 2:1 patch with at least one
coarse cell between patch and walls. The comoving velocity filter still
requires its centred cube. The enriched field provider, periodic runs
and ordinary native ECSIM use separate paths.

**Regression checks.** The [numerical scheme](README.md#magnetic-sampling-on-the-bounded-mesh)
is checked against a dense tensor interpolation on uniform, centred
and shifted geometries. The two-rank regression requires a new output
directory and Python 3 with NumPy. It tests both solver choices, the
defaults, face selection, patch selection, their combination, two cold
equilibria and invalid input. Include `--baseline "$OLD_AMPS_EXE"`
to compare the original executable built with identical settings.
For the two-rank comparison the cell snapshots and injection and
absorption records must agree byte for byte. With several remote
senders the order of particle arrivals can change accumulation
roundoff. To rescore saved records without launching MPI, repeat the
same command with `--replay`.

```sh
g++ -O2 -std=c++17 -Isrc/pic test/srcGCUniformOscillation/bounded_magnetic_check.cpp \
  -o /tmp/amps-bounded-magnetic-check
/tmp/amps-bounded-magnetic-check
python3 test/srcGCUniformOscillation/run_bounded_magnetic.py \
  "$AMPS_EXE" test_output/bounded-magnetic-check
```

### Bounded relative current

On a standalone uniform 3-D nonperiodic full-orbit build, select the bounded
relative current through the collective startup API before the first solve.
The prescribed exterior velocity uses the same length and time units as the
particle buffer. The application sets the electric boundary fields and the
particle reservoir separately. The API also enables bounded owner publication
for the electric field. There is no automatic reservoir velocity inferred
from the application input.

```cpp
#include "ecsim/comoving_current.h"
namespace Current = PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent;
const double exteriorVelocity[3] = {-0.1, 0.0, 0.0}; // example in NORM
Current::ConfigureBoundedRelative(exteriorVelocity);
```

The run receipt is `ECSIM_BOUNDED_RELATIVE_CURRENT`. This arm uses the
native mass matrix and the ordinary laboratory-frame Lapenta2017 force.
It subtracts the rotated drift deposit and `M E_m` from the explicit
Maxwell source. It uses the same five bulk-velocity smoothing passes as
the periodic option. A wall endpoint uses the inward neighbor in both
taps. A stencil reaching outside from an interior point reads the
specified reservoir drift. An empty corner gives zero raw velocity
before smoothing. The bounded arm does not apply the extra peculiar-current
smoothing used by periodic `LocalSmoothed`.

Use centre B, a single global timestep, `theta=0.5`, zero grad-div blend and
GC, coupling, spatial filtering, Gauss corrections and magnetic diffusion
off. Internal surfaces, cut cells, AMR and standalone checkpoint/restart
are outside this mode's supported scope. The source omits the resolved
advected current for a uniformly drifting charged perturbation. Use the
work receipt as a signed source diagnostic and qualify charge transport
separately before using the mode in a wake. [Implementation](comoving_current.cpp)

### Current used by the periodic solve

At the deposited particle positions, scatter represented mass and momentum with CIC,
sum over periodic copies and ranks, and form the nodal plasma velocity. Smooth this
velocity by Cartesian binomial passes with strides 1, 2, 1, 2, 1 cells. Each pass in
each direction uses weights (1, 2, 1)/4 at that stride. Denote the resulting corner field
by **U**, its CIC value at a particle by **U**ₚ, and the mean of the eight neighbouring
centre magnetic fields at a corner by **B**ᵍ. In Gaussian solver units the motional field
is **E**ₘ = −**U** × **B**ᵍ/c. Use the production particle rotation αₚ and consistent
mass blocks M to calculate the current in Maxwell's equation,

```text
J_shift,g = (1/V) Σp w_p q_p W_gp α_p U_p
J_Maxwell(Eθ) = S₁[Jhat_lab − J_shift] + M(Eθ − E_m).
```

Here S₁ is one three-direction stride-one pass. The pass counts, strides and weights above
are fixed in the implementation. The full-orbit movers still advance
using their laboratory electric and magnetic gathers. The implementation uses the
existing AMPS magnetic interpolation for αₚ and exchanges per-node scratch vectors.
The kinetic-energy work of the mover and the current work in Maxwell's equations can
differ. For a closed periodic midpoint step the signed contribution to the change of
particle plus field energy is Δt Σg V **E**θ·(**J**lab − **J**Maxwell).
The difference of the implicit M**E**θ terms cancels. Compare the change in integer-time
particle plus field energy with the cumulative signed work (section 11.1). A small difference
establishes closure of this energy budget. Species temperatures and bulk flow still require
their own checks.

For a uniform flow and B, consider a mode on which the smoothing is unity. In that
limit αₚ[**U** + (qₚΔt/2mₚ)**E**ₘ] = **U**, so the change to the Maxwell current
is −ρq **U**, where ρq is the signed charge deposited with the **corner** current weights.
The Gauss diagnostic deposits charge separately at **cell centres** (section 7.11). A neutral homogeneous
oscillation therefore has the same analytical solution in both modes. This also
explains why a plasma with appreciable charge separation needs separate verification
of its transported charge and electric field before using the modified source.

### Measured SW-1 operating point

The 45° moving-wind test used periodic boundaries and full-orbit electrons and protons.
Values below are changes from launch at step 32 (about 0.488 inverse ion gyrofrequencies),
on four MPI ranks with seed 101. Compare the currents at the **same** marker count.

| Markers per species per cell | Maxwell current | Electron parallel temperature | Ion parallel temperature | Mean ion wind speed |
|---:|---|---:|---:|---:|
| 16 | Laboratory | +539.99% | +623.61% | −7.4891% |
| 16 | Comoving | −12.81% | +2.76% | −0.000411% |
| 64 | Laboratory | +322.21% | +361.00% | −3.8810% |
| 64 | Comoving | −3.49% | +0.63% | −0.000082% |

At 64 markers the comoving run met the 5% short-window temperature criterion. Its paired
rest run changed electron parallel temperature by −3.45%. Both tested 16-marker moving
seeds cooled the electrons by more than 12%. The count settings used different random-counter
strides. These results support this 64-marker fixture and leave the particle count and duration
needed for a planetary wake or coronal run open. Separate 200-step homogeneous oscillator
controls exercised the active source in both SI and NORM on one and four ranks.
[Production results and scope](../gyro/STATUS.md) · [Local campaign archive with paired runs and build details](../../../test_output/gc_pic/production-comoving.uWccq95w/README.md)

### Experimental estimators for incomplete corner support

On the uniform periodic full-orbit test driver,
`AMPS_SCREEN_CURRENT_ESTIMATOR` selects `laboratory`, `local-smoothed`,
`zero-filled`, `support-normalized` or `advective` before the first field step.
Applications can pass the corresponding `ComovingCurrent::Mode` to the
collective `ComovingCurrent::Configure` startup API. The existing deck
switch continues to select the strict local-smoothed estimator when enabled.

For raw occupied-node velocity u = P/m and occupancy χ = 1 where m > 0,
zero-fill uses F(χu). Support normalization uses F(χu)/F(χ) where F(χ) > 0.
F is the existing tensor binomial smoother with strides 1, 2, 1, 2, 1.
The two sparse modes publish all four channels together and use the laboratory
current on rows with zero smoothed support. Division takes place once after
all passes. The choice only changes the estimated drift and explicit Maxwell
source. The full consistent mass matrix and laboratory particle push keep their
existing roles. The signed cold-taper test rejected the support-normalized Maxwell source for transporting a charge perturbation. It reproduced the bulk velocity but removed the advective current at the first occupied layer. Keep its use experimental. Sparse support in this test means absent markers on a periodic
mesh. An absorbing surface or an open field boundary requires separate
coupling and qualification.
[Sparse-edge experiment and physical transport criterion](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#1-a-moving-frame-current-through-a-sparse-plasma-edge)

### Preserving the current carried by a drifting charge

Select `ComovingCurrent::Configure(ComovingCurrent::Mode::Advective)` collectively
before the first solve. In the full-orbit test driver the equivalent selection is
`AMPS_SCREEN_CURRENT_ESTIMATOR=advective`. The build switch alone selects the
original `LocalSmoothed` mode. The new mode is experimental and shares the
periodic, uniform, host full-orbit restrictions of the sparse estimators.

For this mode the source presented to Maxwell's equations is

    P = Jhat_lab − Jshift
    J_Maxwell(Eθ) = Jhat_lab + M Eθ + (S − I)P.

Here `Jshift` gathers the support-normalized bulk velocity to each particle,
rotates it with the particle's own magnetic field and charge-to-mass ratio,
and scatters the represented charge times that velocity to the corners.
`S` applies one stride-one binomial pass along each axis. For particles sharing
a uniform velocity the two rotated deposits agree, so `P=0`. The resolved
laboratory current, including the contribution from net charge moving with the
flow, survives. At zero smoothed support the row uses the laboratory source.
Both RHS assemblies use the native implicit mass action. The signed current
work uses the actual representable change to the explicit source.
[Derivation and limits](FULL_ORBIT_CHARGE_TRANSPORT.md) · [Linked test](../../../test/srcGCUniformOscillation/README.md#testing-the-advective-current-in-the-first-maxwell-solve)

The study's first real solve emits `ECSIM_SOLVER_CONFIG_V1`. It identifies the
active current, mask policy, mover dispatch, field location, stencil, assembled
grad-div coefficient, unit system, timestep and other operator settings. Use
the complete receipt to compare against a frozen deck. The sparse-current
study requires exactly zero assembled grad-div blend, a single global timestep
and the Lapenta2017 full-orbit mover. The matrix builder also validates the
coefficient for ordinary coupled runs according to their selected stencil.
In a pure full-orbit build, the 375-entry stencil accesses corner values
two cells away on each axis, including when the coefficient is zero.
Configure at least two ghost cells per direction before building that stencil.
[Receipt implementation](solver_config.cpp) · [Configuration controls](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#5-charge-accounting-changes-of-resolution-and-configuration-guards)

For large uniform ECSIM blocks, the mesh block-exchange capacity can be set in the input's `#General` section. For example, `DefineLocation(meshAMR/meshAMRdef.h) AMPS_MESH_BLOCK_EXCHANGE_ROUND_BYTES 67108864` allocates a 64 MiB round per active peer and direction. The default is 10,000,000 bytes. A complete packed block record must be strictly smaller than the selected capacity and the capacity must fit a positive MPI byte count. Size it from the active pack callback and allow scratch space on each participating rank. This controls grouping and storage for the generic mesh exchange. The callback determines which fields travel. [Large-block test and paired MPI controls](../../../test/srcGCUniformOscillation/FO_WIND_AND_FINE_EDGE.md)

### Experimental magnetic diffusion for the full-orbit laboratory solver

The C++ startup call `MagneticDiffusion::Configure(reconstruction, speedOverC)`
selects an optional magnetic electromotive force on a periodic, uniform NEW
midpoint solve. The three speeds are dimensionless fractions of the solver
light speed. The default is `Off`. A lagged reconstruction can **add field
energy** even when its explicit Courant check passes. Inspect the signed
work and use this setting only for the declared numerical experiments.
[Supported configuration, equations and example](MAGNETIC_DIFFUSION.md)

## Four full-orbit SW-1 setups

The **frame** sets the bulk velocity of the plasma relative to the fixed mesh and the initial electric field. The **current estimator** sets the current that drives Maxwell's equations at every step. Choose them independently. In all four setups the ions and electrons use the full-orbit Lapenta2017 mover and see the electric and magnetic fields in the mesh frame.

| Setup | SW-1 case | AMPS current selector | What the run measures |
|---|---|---|---|
| Moving wind, laboratory current | `smoke-moving` | `laboratory` | How well the native ECSIM deposit preserves a neutral, uniformly drifting thermal plasma. |
| Moving wind, comoving current | `smoke-moving` | `local-smoothed` | How the modified Maxwell source changes drift and heating for the **same** moving particles and fields at launch. |
| Rest, laboratory current | `smoke-rest` | `laboratory` | The temperature and bulk-velocity error of the native scheme in a stationary, magnetized thermal plasma. |
| Rest, comoving current | `smoke-rest` | `local-smoothed` | The effect of applying the same estimator to a sample with zero prescribed bulk flow. Locally sampled velocities and currents can still fluctuate. |

### Set up and run the four AMPS cases

Use the periodic NORM application-screen build with full-orbit diagnostics. The archived warm comparison used the `gc-application-screen-norm` build and passed `--full-orbit` at runtime, which selects full orbit for **both** species. From a private AMPS build tree, use the section 6 build procedure with `-application=test/gc-application-screen-norm`. The four runs share one executable. [Build input](../../../input/test/gc-application-screen-norm.input) · [SW-1 driver](../../../test/srcGCUniformOscillation/application_screen.h)

Run the following from that tree's root with a clean application-screen environment. The runner gives each case its own output directory and starts four MPI ranks with one thread each. The packet fixes the mesh, seed, step and loading. The named estimator is passed to the executable on every rank.

```bash
screen=test/srcGCUniformOscillation/oracle/application_screen.py
binary="$PWD/amps"
out=$(mktemp -d)
echo "SW-1 results in $out"
(
set -e
/usr/bin/python3 -B "$screen" freeze "$out/packet" --steps 32 --seed 101
for frame in moving rest; do
  for current in laboratory local-smoothed; do
    run="$out/$frame-$current"
    AMPS_SCREEN_CURRENT_ESTIMATOR="$current" /usr/bin/python3 -B "$screen" run \
      "$binary" "$out/packet/predictions.json" "smoke-$frame" "$run" \
      --full-orbit --ppc 64 --ranks 4
    rg '^APP_SETUP |^APP_LOAD |^ECSIM_SOLVER_CONFIG_V1 ' "$run/stdout.log"
    /usr/bin/python3 -B "$screen" score "$run" --out "$run/startup-and-solve.json"
  done
done
)
```

Check `APP_SETUP` for the realized bulk speed (`0.05` moving, `0` at rest in units of the simulation light speed), and `APP_LOAD 64 8192` for the marker count per species per cell and the random-counter stride. The first-solve receipt must give the requested `estimator`, `Lapenta2017`, `NORM`, `theta=0.5`, `dt=2.5`, `corrCoeff=0`, and both `spatial_filter` and `magnetic_emf` set to `off`. The generic `score` command checks startup and solver accuracy and records temperature changes as **fractions**. For the physical PASS/FAIL verdicts, the warm-wind scorer also checks the terminal temperatures and drift, the solver receipts and the matched launches on seeds 101 and 203. [Full scoring procedure and commands](../../../test/srcGCUniformOscillation/README.md#full-orbit-wind-and-finer-cold-edge-comparisons) · [Acceptance criteria](../../../test/srcGCUniformOscillation/FO_WIND_AND_FINE_EDGE.md)

For an application with its own driver, set both species' launch velocities and initialize the fields as described below. Select the current with `ComovingCurrent::Configure(Mode::Laboratory)` or `ComovingCurrent::Configure(Mode::LocalSmoothed)`, where `Mode` belongs to `ComovingCurrent`. Call it collectively after MPI initialization and before the first ECSIM step. Alternatively, the `#General` build setting `define _PIC_ECSIM_COMOVING_CURRENT_ _PIC_MODE_OFF_` selects laboratory by default and `_PIC_MODE_ON_` selects local-smoothed. The `smoke-*` case names and `AMPS_SCREEN_CURRENT_ESTIMATOR` belong to the SW-1 driver. [API example and supported configurations](#optional-full-orbit-comoving-current)

### What changes in the discrete equations

**Changing the frame.** Both species start quasi-neutral with equal mean velocities and isotropic thermal spreads. The moving launch adds the same velocity **U** = 0.05c **e**ₓ to both species. The uniform **B**₀ lies in the x–z plane at 45° to x. Set **E**₀ = −**U** × **B**₀/c in Gaussian units (−**U** × **B**₀ in SI). This gives a positive y electric field here and cancels the magnetic force on the common drift. In the rest case set **U** = **E**₀ = 0 and retain the same **B**₀, density, thermal spreads, seed and timestep. Both are continuum equilibria with constant temperatures and zero mean current. Setting only the particle velocity to zero while keeping the moving electric field would launch a different physical problem.

**Changing the current.** Let Ĵ be the explicit, magnetically rotated particle current deposited at the corners, M the full deposited mass response and **E**θ the solved midpoint electric field. AMPS uses the following currents in the two Maxwell solves.

```text
Laboratory       J_Maxwell = Ĵ + M Eθ
Local-smoothed   J_Maxwell = S(Ĵ − J_shift) + M(Eθ − E_m)
```

At each solve the comoving estimator forms the mass-weighted plasma velocity at the corners and smooths it with strides 1, 2, 1, 2, 1. It gathers that velocity to each particle, rotates it with the particle's magnetic response and deposits the result as J_shift. S is one stride-one binomial pass along each axis. The corner field **E**ₘ uses the *current* smoothed velocity and the average of eight neighbouring centre magnetic fields. It can therefore differ from the prescribed launch **E**₀, including in the rest case. These operations change the explicit source once before GMRES. Both arms use the same M and particle push. Subtracting the bulk contribution and smoothing the remaining current reduces the coupling of short-wavelength current fluctuations to the fields. It can also remove physically transported charge current: for uniform bulk velocity and magnetic field on a mode passed unchanged by S, the source difference is −ρq **U**, with ρq the signed corner charge density. The warm neutral test and a charged wake edge therefore test different requirements. [Derivation and signed charge-transport tests](FULL_ORBIT_CHARGE_TRANSPORT.md)

### Measured effect after 32 steps

All four AMPS runs used a periodic 32 × 32 × 16 grid, h = 0.5 dᵢ, mᵢ/mₑ = 100, 64 markers per species per cell, seed 101 and ΩᵢΔt = 0.0152399. The electron temperatures are computed after subtracting the species mean velocity and projecting onto axes parallel and perpendicular to the **fixed launch field**. Each percentage is the change from that run's initial temperature. The earlier “Measured SW-1 operating point” section uses the local magnetic direction. [AMPS paired measurements](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/final-warm-result.json)

| Setup | Electron ΔT∥ | Electron ΔT⊥ | Verdict |
|---|---:|---:|---|
| Moving wind, laboratory current | +326.15% | +274.96% | FAIL |
| Moving wind, comoving current | −3.49% | −3.68% | PASS |
| Rest, laboratory current | −1.68% | −2.40% | PASS |
| Rest, comoving current | −3.45% | −3.70% | PASS |

**Interpretation.** A 5% terminal temperature limit and a 1% bulk-velocity limit apply to each species. The velocity error is scaled by the imposed wind speed in the moving run and by the species' initial thermal speed at rest. The moving laboratory case shows strong numerical heating even with a converged field solve. The moving comoving case preserves this uniform wind within the short-test limits. Its several-percent electron cooling is comparable to its rest control. The experimental AMPS `advective` estimator is a third current law and failed the moving test on both seeds at 16, 64 and 256 markers. Extending `local-smoothed` to a depleted planetary wake also requires a treatment of empty corners and verification of charge transport and boundaries. [Particle-count study](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/README.md) · [Current support requirements](#optional-full-orbit-comoving-current)

### Prescribed charge perturbation for the full-orbit wind test

This experiment asks how much of the heating in a moving, magnetized wind can be attributed to a **known charge perturbation at one wavelength**. A positive charge excess moving with the wind carries a current in the wind direction. Reversing the charge reverses that current while preserving the thermal velocity sample. AMPS follows both signs and a zero-charge control through the self-consistent field solve and particle push. The two current choices here are `advective` and `local-smoothed`. The laboratory-current results in the preceding section used a separate loading. [Frozen physical and numerical contract](../../../test/srcGCUniformOscillation/FO_SIGNED_WIND_RESPONSE.md)

#### Setting up the 20 cases

Build the instrumented `test/gc-application-screen-norm` application in a private AMPS tree containing the signed-wind driver. The deck enables the ECSIM and GC infrastructure needed for the field and push observers. The launcher passes `--full-orbit` to every run, so **both electrons and ions actually use Lapenta2017**. The driver rejects the stripped `AMPS_SW1_PURE_ORBIT` build for this diagnostic. The deck's `ParticleWeightCorrectionMode=on` lets the loader vary the charge and mass represented by an individual marker. [Build input](../../../input/test/gc-application-screen-norm.input) · [Driver](../../../test/srcGCUniformOscillation/application_screen.h)

Use the following commands from the root of that tree with the MPI-matched share library and site toolchain configured as in section 6.

```bash
./Config.pl -application=test/gc-application-screen-norm -amps-test=off \
    -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
make share_lib
make -j4 amps

oracle=test/srcGCUniformOscillation/oracle
out=$(mktemp -d)
echo "Signed SW-1 inputs and results are in $out"
/usr/bin/python3 -B "$oracle/fo_signed_wind.py" launch "$PWD/amps" "$out/runs" \
    "$(git describe --always --dirty)" --jobs 1
/usr/bin/python3 -B "$oracle/fo_signed_wind.py" score "$out/runs" "$out/analysis"
```

`launch` writes the input packets, their hashes and the executable hash, then runs all 20 combinations with four MPI ranks and one thread per rank. `--jobs 1` runs one four-rank case at a time. The full matrix uses two frames, two current estimators and five signed levels. Each case gets its own `application-screen.params`, `run_manifest.json` and `stdout.log`. The first line of `application-screen.params` begins with `AS_SIGNED_WIND_1 moving` or `AS_SIGNED_WIND_1 rest` and carries the SW-1 scales, timestep and seed. The next line is the Fourier mode `8 0 0`. The last line is the signed density level. Both frames use the same wind-speed parameter in the first line. The frame selector makes the realized bulk velocity zero at rest. [Launcher and scorer](../../../test/srcGCUniformOscillation/oracle/fo_signed_wind.py)

| Setting in the packet or solver | Value for this case | Physical or numerical effect |
|---|---|---|
| Units and species | Gaussian NORM with simulation light speed `c=1`, ion inertial length `d_i=1`, opposite unit charges, `m_i=1`, `m_e=0.01` to roundoff | Sets the normalization and the reduced mass ratio 100. The driver sets the mean density per species to `n0=m_i/(4π q_i²)` and the guide-field magnitude to give `Ω_i=0.00609596006` in these units. |
| Frame and temperatures | `moving` gives `U=0.05c` along +x, `rest` gives `U=0`. One-component thermal speeds are `v_te=0.04237248c` and `v_ti=0.00345970c`. | Both species have the same mean velocity and their own initial thermal spread. The uniform guide field points 45° from +x toward +z. The moving background has `E₀=−U×B₀/c` along +y. At rest the background electric field is zero. |
| Geometry and Fourier mode | Uniform periodic 32 × 32 × 16 cells, `h=0.5 d_i`, mode `(8,0,0)` | Eight wavelengths span the x domain. The imposed wavelength is four cells, or `2 d_i`. There is no inlet or internal body. |
| Particle sample | Seed 101, 64 markers per species per cell, random-counter stride 8192 | Both species start on the same 4 × 4 × 4 subcell lattice. The SW-1 velocity draws are adjusted to the prescribed cell mean and covariance. Within each frame, changing the signed level changes marker weights and the initial electric field while preserving the stored positions and velocities. |
| Time and field solve | 32 single-global steps, `Δt=2.5`, `Ω_i Δt=0.0152399`, `θ=0.5`, NEW assembly, 81-entry stencil, centre B | The midpoint solve uses the full deposited mass matrix. The run spans `Ω_i t≈0.488`. The coupler, relativistic push, Gauss correction, matched spatial filter and magnetic diffusion are off, and `corrCoeff=0`. |
| Signed level | Final packet integer `L=0, ±1, ±2`; density fraction `a=L/8192` | Zero provides the matched baseline. The two signs isolate the response to the imposed charge. Comparing the full and half amplitudes tests whether that response is proportional to the perturbation. The ordinary magnetic-wave amplitude stays zero. |

For a single-case replay, reuse the generated `predictions.json` and select a new output directory. For example, the following runs the positive full-amplitude moving case. Replace `advective` with `local-smoothed` to change the estimator, or `charge-moving-+2` with `charge-rest-+0` to select the stationary zero control. The full-matrix scorer requires all 20 cases. [Example generated packet](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/runs/charge-moving-+2.params)

```bash
AMPS_SCREEN_CURRENT_ESTIMATOR=advective /usr/bin/python3 -B "$oracle/application_screen.py" \
    run "$PWD/amps" "$out/runs/predictions.json" charge-moving-+2 "$out/replay" \
    --full-orbit --ppc 64 --ranks 4
rg '^(APP_SETUP|APP_LOAD|SW1_SIGNED_LAUNCH|ECSIM_SOLVER_CONFIG_V1) ' "$out/replay/stdout.log"
```

Look for `APP_LOAD 64 8192`, signed level `2`, and the requested estimator in `ECSIM_SOLVER_CONFIG_V1`. The receipt gives `mask_policy=normalize-support` for advective and `require-positive` for local-smoothed. It also records `Lapenta2017`, `NORM`, the assembled stencil, timestep and correction settings. In a custom application the corresponding call is `ComovingCurrent::Configure(ComovingCurrent::Mode::Advective)` or `ComovingCurrent::Configure(ComovingCurrent::Mode::LocalSmoothed)` on every rank after MPI initialization and before the first solve. This selects the current law only. The signed particle loading and prescribed initial field belong to the test driver. [Current API](comoving_current.h)

#### How AMPS imposes the initial charge and field

Let `x_i=(i+½)h` denote a cell centre, `x_g=g h` a corner and `k=2π·8/(32h)`. At the initial stored half-step positions, the driver multiplies the species' base weights by

```text
ion factor       1 + (a/2) cos(k x_i)
electron factor  1 − (a/2) cos(k x_i)
```

The two species have equal and opposite particle charges. Their **number-density difference** therefore has fractional amplitude `a`, even though each species changes by only `a/2`. The box remains neutral when summed over the full periods. The individual represented masses change with the weights, and the production mass-matrix deposit includes that change. The marker count stays fixed.

The centre charge used by Gauss's law and the corner charge carried with the wind have different spatial weightings. For the four subcell offsets `1/8, 3/8, 5/8, 7/8` in x, the centre cloud-in-cell (CIC) deposit has axial weights `(1/8, 3/4, 1/8)`. The corner deposit averages the two adjacent cell populations. Applying these two weightings to the cosine and taking the corner-to-centre divergence gives the discrete launch equations.

```text
A_c                  = q_i n0 a [3/4 + cos(kh)/4]
ρ_c(x_i)             = A_c cos(k x_i)
ρ_corner(x_g)        = q_i n0 a cos(kh/2) cos(k x_g)
δE_x(x_g)            = 4π h A_c sin(k x_g) / [2 sin(kh/2)]
[δE_x(g+1)−δE_x(g)]/h = 4π ρ_c(x_i)
```

The driver adds this longitudinal field to the motional background in both initial E buffers. At full amplitude its peak is about 1.06% of `|B₀|`. Subsequent fields come from ECSIM, so the plasma is free to respond to the initial charge imbalance. At startup the scorer independently scatters the subcell weights and integrates the discrete Gauss relation. It also checks the stored fields, represented charge, velocity moments and matched particle samples. [Initial field, weight and CIC implementation](../../../test/srcGCUniformOscillation/fo_signed_wind.h) · [Independent numerical reference](../../../test/srcGCUniformOscillation/oracle/fo_signed_wind.py)

#### What changes in each field solve

Both estimators prepare a corner drift velocity from the deposited mass and momentum. The velocity smoother uses binomial passes with strides 1, 2, 1, 2, 1. Local-smoothed requires positive represented mass on every corner. Advective smooths the occupied-node velocity and occupancy together, then divides by the smoothed occupancy wherever it is positive. All corners are occupied at launch in this experiment.

Write `Ĵ` for the native rotated explicit current, `J_shift` for the CIC scatter of the gathered drift velocity after each particle's magnetic rotation, and `P=Ĵ−J_shift`. Let `S` be one stride-one binomial pass in each direction, `M` the consistent mass response and `Eθ` the solved midpoint electric field. The two Maxwell currents are

```text
advective       J_M = Ĵ + M Eθ + (S−I)P
local-smoothed  J_M = S P + M(Eθ−E_m)
E_m(g) = −U_smoothed(g) × mean_eight_centres[B(g)] / c
```

The correction enters the explicit right-hand side before GMRES on each field step. The stride-one smoothing in these equations is part of the current estimator even though the separate particle–field spatial filter is off. The solver uses the same mass-assembly algorithm in both arms. Each arm's particles then see its own solved electric field. For cold particles with a common uniform drift, `P=0` and the advective law preserves the current carried by a drifting charge. In the warm runs, the field response and the thermal velocities also contribute. [Production current preparation](comoving_current.cpp) · [ECSIM call order](../pic_field_solver_ecsim.cpp) · [Cold charge-transport tests](FULL_ORBIT_CHARGE_TRANSPORT.md)

For a particle of charge `q` and mass `m`, Lapenta2017 advances the velocity and the staggered position in Gaussian solver units according to

```text
v̄ = [v^(n+1) + v^n]/2
v^(n+1) − v^n           = (q Δt/m) [Eθ(X^(n+1/2)) + v̄ × B^n(X^(n+1/2))/c]
X^(n+3/2) − X^(n+1/2)  = Δt v^(n+1)
```

Changing the current can therefore change the computed electric field, subsequent orbits, and later charge and mass deposits even with identical incoming particles. Selecting `AS_SIGNED_WIND_1` also enables test-driver bookkeeping. It checks every initial marker weight, accumulates Fourier components from the production midpoint pushes and reduces the sums across MPI ranks. These observers read the step and write diagnostics. After initialization, the particles and fields evolve through the selected production current, ECSIM solve and full-orbit push. [Full-orbit mover](../pic_mover_boris.cpp) · [Signed-wind observers](../../../test/srcGCUniformOscillation/fo_signed_wind.h)

At the seeded mode the observer scatters each species' actual midpoint velocities to the corners and checks their sum against `Ĵ+M Eθ`. Adding the estimator's explicit correction gives `J_M`. For this axial mode the longitudinal component of the magnetic curl vanishes. Ampère's law thus supplies a second, independent check, `J_M,x(k)=−[E_xⁿ⁺¹(k)−E_xⁿ(k)]/(4π Δt)`. The scorer also records each species' work from the conjugate mode pair, `2 V Δt Re[Eθ(k)*·J_s(k)]`, where the asterisk denotes complex conjugation and `V` is the box volume. The whole-box ledger separately includes the signed difference between particle and Maxwell current work.

#### Reading the results and their physical limits

The table gives the zero-charge control's electron temperatures at step 32, relative to launch. Parallel and perpendicular refer to the fixed initial magnetic field after subtraction of the species mean flow. The rightmost column covers all five signed levels. A physical pass requires each species' fixed-axis temperatures and local-field parallel temperature to remain within 5%, and its bulk-velocity error within 1%. Drift is normalized by the imposed wind speed in moving cases and by each species' thermal speed at rest. [Per-case results](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/analysis/summary.json)

| Frame | Maxwell current | Electron ΔT∥ | Electron ΔT⊥ | Five signed levels |
|---|---|---:|---:|---|
| Moving | Advective | +479.83% | +415.94% | 5 FAIL |
| Moving | Local-smoothed | −3.44% | −3.68% | 5 PASS |
| Rest | Advective | −3.41% | −3.70% | 5 PASS |
| Rest | Local-smoothed | −3.41% | −3.70% | 5 PASS |

1. **First solve.** In the moving case, the advective-minus-local-smoothed difference in the signed explicit longitudinal current was `+3.43443×10⁻⁷` in NORM current-density units. The independently measured corner charge times the wind speed gave the same value. The change in the implicit midpoint response was `−3.40043×10⁻⁷`, leaving `+3.40012×10⁻⁹`, or **0.990%**, in the current actually driving longitudinal E. Comparing only the two explicit deposits would substantially overstate the field response. [Current decomposition](FULL_ORBIT_CHARGE_TRANSPORT.md#signed-charge-perturbation-in-the-uniform-warm-wind)
2. **Heating and wavelength.** For an observable `Y`, the sign-odd response is `[Y(+a)−Y(−a)]/2`. The sign-averaged increment is `[Y(+a)+Y(−a)]/2−Y(0)`. In the moving advective run the full-amplitude increment in electron temperature was −0.553 percentage points parallel and +0.283 perpendicular, small beside the zero-control heating. By step 32 the seeded Fourier pair contained 0.875% of the power in the sign-odd electric field for advective and 99.61% for local-smoothed. These fractions describe the spatial distribution of the seed response. Five repeat runs reproduced the moving advective failures. [Endpoint spectra](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/endpoint-spectrum.json) · [Repeat results](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/repeat.json)
3. **Solver convergence and application scope.** All 640 primary solves met the independent relative-residual limit of `10⁻¹²`. The maximum whole-box energy-work discrepancy was `2.71×10⁻¹⁶` NORM. Those checks passed even in the strongly heated cases. Local-smoothed met the operating limits for this 32-step, fully populated periodic wind. It still requires positive mass at every corner. Extending either estimator to a depleted or bounded planetary wake requires separate tests for charge transport, the body and the boundaries. The mechanism of the late broadband heating remains open. [Detailed report and figure](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/README.md)

The score command writes `analysis/summary.json` and per-case and paired `.npz` time histories. Integer E and charge include step zero. Midpoint fields, currents and work start at solve 1. Exit status 0 means the full matrix passed, 1 means a completed matrix had a physical failure, and 2 identifies a scoring or evidence error. **The archived matrix returns 1** with 15 physical passes and five physical failures. The ordinary random-position wind, this signed lattice and the cold sparse-edge fixture each have their own matched controls. [Reproduction instructions](../../../test/srcGCUniformOscillation/README.md#signed-charge-response-in-a-warm-moving-plasma)

## Recording the work at every wavelength

The moving SW-1 wind heats strongly with the advective current even when the imposed charge perturbation is zero. The `AS_WIND_WORK_1` experiment asks **when the two current estimators start exchanging different amounts of energy with each species and which spatial wavelengths carry that work**. It measures the electric field and currents from the production ECSIM step on the whole periodic grid. Summing a species’ signed electric work over all wavelengths gives its kinetic-energy change during that step. [Test contract](../../../test/srcGCUniformOscillation/FO_WIND_SPECTRAL_WORK.md)

### Set up and run the six trajectories

Use the instrumented `test/gc-application-screen-norm` deck and its `amps` executable. Use the three configure and build commands from the signed-wind setup. The deck configures the nonrelativistic Lapenta2017 mover. The launcher passes `--full-orbit` so both electrons and protons use it. The stripped full-orbit control executable lacks these observers. Run the commands from the AMPS root with MPI, Python 3 and NumPy available. The `baseline` file is the archived signed-wind result used to verify the four seed-101 launches. When transferring the case, include that summary with the executable and input. [Configure and build](#setting-up-the-20-cases) · [Build deck](../../../input/test/gc-application-screen-norm.input) · [Baseline summary](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/analysis/summary.json)

```bash
oracle=test/srcGCUniformOscillation/oracle
binary="$PWD/amps"
baseline="$PWD/test_output/gc_pic/fo-wind-response.ZTTuefaB/analysis/summary.json"
out=$(mktemp -d)
echo "Spectral-work results in $out"
/usr/bin/python3 -B "$oracle/fo_wind_spectral_work.py" launch "$binary" "$out/runs" \
    "$(git describe --always --dirty)" --jobs 1
/usr/bin/python3 -B "$oracle/fo_wind_spectral_work.py" score "$out/runs" "$baseline" "$out/analysis"
```

`--jobs 1` runs the six trajectories consecutively, each with four MPI ranks and one thread per rank. A larger value runs more trajectories concurrently with the same per-case layout. The launcher creates a packet per seed, selects the current separately for each run, and records the executable and input hashes. Both commands create fresh output directories. To rescore saved trajectories, run just the second command with the existing `runs` path and a new analysis directory. [Launcher and scoring code](../../../test/srcGCUniformOscillation/oracle/fo_wind_spectral_work.py)

| Setting | Value and effect |
|---|---|
| Frame and sample | Seed 101 runs moving and rest plasma with each estimator. Seed 203 repeats the moving pair with different thermal velocities. The two estimators start with identical particles and fields within each seed and frame. |
| Wind and guide field | Gaussian NORM with `c=1`, `d_i=1` and `m_i/m_e=100`. Both species drift at `U=0.05c` along +x in the moving case. The guide field points 45° from +x toward +z. Initialize the moving electric field to `−U×B₀/c` along +y. The rest launch sets both U and the background E to zero. The initial one-component thermal speeds are `0.04237248c` for electrons and `0.00345970c` for ions. |
| Particle loading and input packet | 64 markers per species per cell occupy the same 4 × 4 × 4 subcell lattice. The last packet line is `0`, so both species use their base weights and the imposed longitudinal charge and electric perturbations are zero. The `8 0 0` line retains an independent single-mode current check. The observer records **all** wavelengths. |
| Mesh and time | Uniform periodic 32 × 32 × 16 cells, `h=0.5 d_i`, 32 steps, global `Δt=2.5` and `θ=½`. The box volume is 2048 in NORM units. The run covers `Ω_i t≈0.488`. E and the currents live at corners. B lives at cell centres. |
| Field solver | NEW ECSIM assembly, 81-entry stencil, full consistent mass response, `corrCoeff=0`. The coupler, Gauss correction, magnetic diffusion and separate particle–field spatial filter are off. The current estimators still apply their own binomial smoothing before the solve. |
| Current estimator | The launcher sets `AMPS_SCREEN_CURRENT_ESTIMATOR=advective` or `local-smoothed`. Advective uses the occupancy-normalized bulk velocity and preserves the native current of a cold common drift. Local-smoothed requires positive represented mass at every corner and subtracts the smoothed drift contribution. This selection changes the Maxwell source, the solved E and later particle trajectories. The packet schema enables the additional measurements. [Current equations and implementation](#what-changes-in-each-field-solve) |

For example, inspect `runs/101/charge-moving-+0-advective/application-screen.params`. Its first line begins with `AS_WIND_WORK_1 moving`. The corresponding `stdout.log` should show `APP_LOAD 64 8192`, `SW1_SIGNED_LAUNCH 0`, and a first-solve `ECSIM_SOLVER_CONFIG_V1` receipt with the requested estimator. The receipt reports `normalize-support` for advective and `require-positive` for local-smoothed. [Example packet](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/runs/101/charge-moving-+0-advective/application-screen.params)

### How the measurement enters the time step

1. **After the field solve**, `ObserveSolve` visits each owned physical corner once. It records the total midpoint field `Eθ`, including its spatial mean, the native current `J_native = Ĵ + M Eθ` and the actual change `δJ` that the selected estimator made to the explicit current. The current driving Maxwell is `J_M = J_native + δJ`. Both arms use the ordinary mass matrix and field stencil. [Driver hooks](../../../test/srcGCUniformOscillation/application_screen.h) · [Production current preparation](comoving_current.cpp)
2. **During the particle push**, the observer reads each marker's original half-step position and measured midpoint velocity `v̄_p = (v_pⁿ + v_pⁿ⁺¹)/2`. It accumulates `J_s(g) = Σ_p q_p w_p v̄_p W_g(X_p)/h³` at the eight surrounding corners for species s. Here `w_p` is represented particle weight and `W_g` is the trilinear cloud-in-cell weight. This scatter is the transpose of the electric gather, so the discrete grid sum of `Eθ·J_s` measures the work on the pushed particles. [Observer](../../../test/srcGCUniformOscillation/fo_wind_spectral_work.h) · [Periodic scatter](../../../test/srcGCUniformOscillation/sw1_continuity.h)
3. **After the completed push**, one additional MPI reduction sums partial particle currents across rank boundaries. Each corner must have exactly one field owner. Rank zero writes a numbered frame and all ranks clear their diagnostic accumulators. The observer uses a two-MiB grid per rank and writes about 64 MiB per case, or 384 MiB of raw diagnostic grids for the six cases. These costs scale with the number of corners and recorded steps. The FFT runs offline during scoring. No diagnostic array is fed back to the mover or GMRES. [Grid writer and layout](../../../test/srcGCUniformOscillation/fo_wind_spectral_work.h)

### Read the spectrum and verify the energy balance

For N corners, box volume V and Fourier amplitudes normalized by `1/N`, the signed work in one step is

```text
W_s(k)     = V Δt Re[conj(Eθ(k)) · J_s(k)]
Σ_k W_s(k) = Δt h³ Σ_g Eθ(g) · J_s(g) = ΔK_s
ΔW_field   = −W_Maxwell
Δ(K_e + K_i + W_field) = −W_δJ
```

In the last two equations the work is summed over every mode. The full discrete Fourier transform retains both members of an ordinary conjugate pair and counts each self-conjugate mode once. It partitions signed work into the **uniform mode** (`k=0`), **short wavelengths** (`|k_d|h ≥ π/2` in any direction, including exactly four cells), and **longer wavelengths** (all other nonzero modes). Keeping the mean E is necessary to observe an exchange between oppositely charged species that can nearly cancel in the total current.

Each run's `sw1-spectral-work.bin` contains the corner grid for completed steps 1–32, with x varying fastest. Each corner has sixteen binary64 values. Columns 0–2 hold `Eθ`, 3–5 hold the native current, 6–8 hold `δJ`, 9–11 hold the electron current, 12–14 hold the ion current, and 15 records the number of field owners. The scorer writes one NPZ per case with `mode_work[step,kz,ky,kx,channel]` and `band_work[step,band,channel]`. Index 0 on the work time axis is the first completed step. The five channels are electron, ion, native, Maxwell and explicit change. `bulk_change` and `spread_change` include the initial state at index 0. The following command reads the seed-101 result and reproduces the fraction of the electron-work difference at zero wavenumber.

```bash
/usr/bin/python3 - "$out/analysis" <<'PY'
from pathlib import Path
import sys
import numpy as np

root = Path(sys.argv[1])
def electron_work(arm):
    with np.load(root / f"101-moving-{arm}.npz") as record:
        return record["band_work"][:, :, 0].sum(axis=0)

contrast = electron_work("advective") - electron_work("local-smoothed")
print("Uniform, long, short (NORM energy):", contrast)
print("Uniform fraction of the signed total:", contrast[0] / contrast.sum())
PY
```

The scorer checks the per-corner sum of the two pushed currents against the native current, the Fourier sum against real-space work, and the energy increments against independent particle and field records. It also compares the seed-101 launch hashes, physical verdicts and terminal observables with the signed-wind baseline. Exit 0 means all physical and diagnostic checks passed. Exit 1 means a fully scored matrix contains a physical failure. Exit 2 identifies a scoring or evidence error. [Numerical checks and tolerances](../../../test/srcGCUniformOscillation/FO_WIND_SPECTRAL_WORK.md)

### Measured effect on the wind

All six cases passed the work-accounting checks and all 192 solves met the independent relative-residual limit of `10⁻¹²`. The operating limits are 5% terminal temperature change and 1% bulk-velocity error for each species. The six-run score returned **1**, with four physical passes and two failures. The table gives electron temperature changes relative to launch along and across the fixed guide field. [Case results](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/analysis/summary.json)

| Frame and estimator | Seed | Electron ΔT∥ | Electron ΔT⊥ | Physical result |
|---|---:|---:|---:|---|
| Moving, advective | 101 / 203 | +479.83% / +480.15% | +415.94% / +413.85% | Both FAIL |
| Moving, local-smoothed | 101 / 203 | −3.44% / −3.44% | −3.68% / −3.64% | Both PASS |
| Rest, advective and local-smoothed | 101 | −3.41% for both | −3.70% for both | Both PASS |

On both moving seeds, the first resolved difference in species work appeared on step 2. Over 32 steps the uniform mode supplied **72.8% and 73.1% of the signed advective-minus-local-smoothed electron work**. The ions lost nearly the same energy in that mode. For seed 101, the three electron contributions were +0.01396 uniform, −0.000541 long and +0.00575 short, in NORM energy. Splitting the uniform work further gave −0.000314 from the original constant motional field and +0.01428 from the evolving mean field. The x component along the wind supplied more than 99.9% of the latter on both seeds. The periodic mean-field update `Δ⟨E⟩ = −4π Δt ⟨J_M⟩` independently reproduced the measured midpoint mean within `1.85×10⁻¹² |B₀|`. [Work histories and plot](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/README.md) · [Mean-field check](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/uniform-ampere.json)

The 73% figure refers to **total electron kinetic work**. A spatially uniform electric field accelerates every marker of one species equally and does zero direct work on the velocity relative to the species mean. The measured electron velocity-spread energy also includes spatial variations in the flow. How energy is converted into that spread remains open. The measured operating limits apply to this 32-step, fully populated periodic wind. A depleted wake or an absorbing body needs separate qualification. [Physical interpretation and scope](FULL_ORBIT_CHARGE_TRANSPORT.md#work-by-wavelength-in-the-unseeded-full-orbit-wind)

### Separating flow variation from velocity spread inside a cell

To diagnose the moving wind, add `--cell-energy` to the six-case spectral launcher and pass the original six-case summary to the scorer with `--cell-reference`. The resulting `AS_WIND_CELL_1` packet samples both full-orbit species at launch and after each particle exchange. The setting changes diagnostic output and adds one collective reduction of cell records per sampled state. Maxwell's source and the particle forces are still determined by the selected current estimator. [Build, run and scoring commands](../../../test/srcGCUniformOscillation/README.md#separating-local-velocity-spread-from-spatial-variation-in-the-sw-1-wind)

The distinction matters because the reported global temperature subtracts a single mean velocity from every particle of a species. Two cold regions moving in opposite directions give a nonzero global temperature even if every particle in each region has exactly the same velocity. The observer bins particles by their stored positions and measures their integer-time velocities. In each cell c it uses represented mass rather than particle count to form the mean u_c. The scorer then forms the species mean u over the whole box. For either projection, the extensive kinetic energy obeys

```text
K = ½ M |u|² + ½ Σ_c M_c |u_c − u|² + ½ Σ_c Σ_p m_s w_p |v_p − u_c|² .
```

The three terms give bulk flow, variations between cell means, and spread within cells. The parallel projection uses the fixed launch guide field; perpendicular energy sums both transverse components. Each signed change is compared at the same time in both current estimators. The check uses the existing independent Cartesian marker moments and the midpoint electric-work ledger. Subcell beams and unresolved shear also contribute to the last term, so growth there alone cannot establish irreversible heating. [Test contract](../../../test/srcGCUniformOscillation/FO_WIND_CELL_ENERGY.md) · [Observer implementation](../../../test/srcGCUniformOscillation/fo_wind_cell_energy.h)

In the two moving advective runs the step-32 parallel electron temperature rose 479.83% and 480.15%. Relative to launch, differences among cell means supplied 12.94 and 12.57 percentage points. The spread about the mean of each cell supplied the other 466.89 and 467.58 points. In the matched local-smoothed runs the corresponding within-cell contributions were −4.68 points on both seeds, with about +1.25 points from the cell means. The wavelength diagnostic attributed about 73% of the *difference in total electron work* between estimators to the uniform electric mode. The cell diagnostic found about 97.7% of the *difference in globally centered electron energy* inside cells at step 32. These use different denominators and do not by themselves trace the process connecting electric work to the local velocity distribution. [All six results, both species and time histories](../../../test_output/gc_pic/fo-wind-cell-energy.UyV0jGAP/README.md)

### Solenoidal full-orbit current experiment

Select `AMPS_SCREEN_CURRENT_ESTIMATOR=solenoidal` in the signed unseeded SW-1 driver or in the cold loading-refinement driver. A standalone application can call `PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent::Configure(Mode::Solenoidal)` with `Mode` in the same namespace. Select it collectively after MPI initialization and before the first solve. The first-solve receipt prints `estimator=solenoidal` and `mask_policy=normalize-support`. This experiment uses the existing full-orbit comoving prerequisites, including a uniform periodic grid, centre B, Lapenta2017, a single global step, no internal body and both Gauss corrections off. The laboratory estimator remains the default.

At the current half-position the solver deposits the represented mass and three components of laboratory momentum, sums the contributions on their MPI owner and publishes the result. Each such message contains four doubles per shared site. The support-normalized velocity estimate and the rotated shift deposit are the same as for the advective estimator. With corner peculiar current $P=\widehat J_{lab}-J_{shift}$, the experimental Maxwell current is

$$
 J(E_\theta)=\widehat J_{lab}+M E_\theta-\tfrac14 h_{min}^2 C^* C P .
$$

Here $C$ differences opposite corner faces and averages over each face's four corners to form a curl at a cell centre. The owner publishes its three curl components before the adjoint curl $C^*$ returns the result to corners. On each Cartesian axis the difference uses the actual cell width. Two curls supply the inverse-length-squared factor, and the $h_{min}^2$ factor restores current-density units. The periodic compatible divergence of this extra current vanishes. A longitudinal current varying along one mesh axis receives zero direct correction in that component. A transverse current with wavevector on that axis is damped with the binomial factor on a cubic mesh. At oblique angles the response depends on the full staggered curl symbol, including its grid-scale nulls. A cell bordering a dry region can receive a correction from neighboring plasma. Applying a pointwise occupancy mask to the finished curl would invalidate the divergence identity.

Once per solve this term modifies the explicit Maxwell source. It changes the solved field experienced by the particles. The native implicit mass response and laboratory-frame particle mover still determine the response to that field. The signed excess source work is recorded in `ECSIM_COMOVING_WORK`. A divergence-free source alone neither enforces trajectory-level charge continuity for the native deposit nor controls the sign of particle heating. The separate charge and temperature gates measure those effects. [Operator implementation](solenoidal_current.h) · [Physical test card](../../../test/srcGCUniformOscillation/FO_PUSH_CURRENT.md)

### Attributing within-cell energy to forces and particle crossings

The periodic instrumented NORM driver accepts the `AS_WIND_PUSH_1` packet on its zero-charge signed wind. It records each species' integer-time velocities immediately before and after the full-orbit update, the gathered fields used in that update and the cell of its incoming half-position. The incoming and outgoing velocities therefore describe the same population through one push even if some markers subsequently cross a cell or rank boundary.

For each particle the midpoint equation in the mover's units gives `dv_E = (q dt/m) E` and `dv_B = (q dt/m) v_mid × B`. For either force, work into the velocity spread of an incoming cell is the sum of `m (v_mid − u_mid) · dv_force` over its particles, where the midpoint cell mean uses the same represented masses. Regrouping at fixed outgoing velocities adds the difference between the old groups' outgoing mean-flow energy and the new groups' mean-flow energy. These three terms sum to the measured change in within-cell kinetic energy. Separate projections use the fixed initial B direction and both transverse components. Total magnetic work on an individual particle vanishes even though its directional or within-cell contributions can be nonzero. Positive regrouping measures mixing under the mesh-cell partition, which can occur through ballistic motion. [Fixture, commands and outputs](../../../test/srcGCUniformOscillation/README.md#full-orbit-force-and-sparse-current-experiment)

In the two 32-step moving SW-1 runs the solenoidal estimator reduced the parallel electron temperature rise to +284.29% and +291.23% from +479.83% and +480.15% with scalar advective smoothing. At rest the same setting gave −6.68%. All three results exceed the allowed 5% temperature change. At the cold sparse edge it also exceeded the 1% second-window limit at `h=1/4`, with errors of 2.72% moving and 19.45% at rest. Keep this setting experimental. All nine warm force ledgers closed, including runs that failed the temperature screen. [Run-by-run temperatures, edge errors and force contributions](../../../test_output/gc_pic/fo-push-current.UKtoiLGt/README.md)

### Constant-coefficient midpoint magnetic diffusion

A uniform periodic full-orbit application can enable the exact midpoint
magnetic EMF after MPI initialization and before the first ECSIM solve:

```cpp
namespace MD = PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion;
MD::Configure(MD::Reconstruction::MidpointConstant, {0.125, 0.125, 0.125});
```

Include `ecsim/magnetic_diffusion.h` and call this on all ranks. On a cubic
grid of solver width h, these dimensionless speed fractions give κ=h/16.
For rectangular cells set each fraction to 2κ/h_d. Use the NEW compact
81-entry assembly, midpoint θ=1/2, direct laboratory current, centre B,
uniform periodic host mesh and one global full-orbit Lapenta2017 step.
Use zero grad-div coefficient and disable particle Gauss correction,
spatial filtering, internal bodies and coupling. The first-solve receipt
identifies `magnetic_emf=midpoint-constant`. Passing three zeros retains
the midpoint code path with zero extra EMF. Ordinary applications start
with magnetic diffusion off.

The solve uses the consistent deposited particle response and evaluates
the magnetic curl at the midpoint. For a periodic uniform grid the
additional energy change is proportional to minus the squared norm of
that curl. The unchanged spatial curl still has its two-direction Nyquist
null. A definite work sign does not specify the damping rate of a physical
wave or the width of a transported front. The available test exercises the
field solve with vacuum and with a magnetized neutral particle loading.
[Equations, units and sparse operator](MAGNETIC_DIFFUSION.md#exact-midpoint-emf-on-a-uniform-periodic-lattice) · [Test card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md)


On one rank at speed fraction 1/8 on all axes, the paired full-orbit transport test measured 4.71–4.73% peak loss of wave amplitude per physical period at 32 cells per wavelength and 2.39–2.40% at 64 cells. Both exceed the proposed 2% allowance. Halving the timestep at fixed spacing barely changed the loss. The setting reduced overshoot on the manufactured vacuum front and kept its 10–90% width within the one-coarse-cell allowance. The four-rank test reproduced the fine-grid damping. On the coarse four-rank layout the native vacuum update also failed the field reference, making that layout unsuitable for attributing an error to the diffusion coefficient. Keep this coefficient experimental for applications that must preserve resolved waves. [Fixture, units and comparison criteria](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md)

### Selecting magnetic reconstruction for a transported front and a resolved wave

The experimental `MagneticDiffusion::Configure(Reconstruction::Minmod, {.125,.125,.125})` selects an old-field minmod face reconstruction with fixed speeds a_d/c=1/8 on the supported periodic full-orbit mesh. The driver switch is `--fo-front-wave front|wave minmod gridFactor timeFactor`. Minmod reduces smooth-wave amplitude loss, but the linked study found excess harmonics and insufficient suppression of ringing at sharp magnetic transitions. Keep the default off for application runs. MC and sensor-weighted midpoint are proposed methods; only the verification oracle provides an MC forecast. The native uniform-periodic MPI Ampère fix applies automatically and requires no diffusion setting. [Numerical results, method choices and proposed APIs](MAGNETIC_RECONSTRUCTION_DESIGN.md)

### Runtime reconstruction file and typed startup API

Applications can call `MagneticDiffusion::ConfigureFromFile(path)` collectively after MPI initialization and before the first solve. Rank zero reads the file. For a larger AMPS runtime document, dispatch its resolved `magnetic_diffusion` block to `MagneticDiffusion::ParseBlock` from `magnetic_input.h`, check its returned status and install identical settings on every rank. The following standalone block and C++ call select the same operator.

```text
#begin magnetic_diffusion
  time = lagged
  space = minmod
  fixed_speed_over_c = 0.125 0.125 0.125
#end magnetic_diffusion
```

```cpp
namespace MD = PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion;
MD::Configure(MD::Settings{MD::TimeTreatment::Lagged, MD::Spatial::Minmod, {.125,.125,.125}});
```

Use `time=lagged` with `space=constant` or `minmod` for old-time B jumps. Use `time=midpoint` with `space=constant` for the existing exact midpoint operator on its supported uniform periodic mesh. The midpoint operator requires equal values of (a_d/c)h_d/2 in every direction. Omit configuration to leave diffusion off, or explicitly use `time=off`, `space=constant` and three zeros. The older enum overload remains supported. The runtime file is read by the application's startup call; placing it beside an executable does not activate it.

Each active step records the time and space methods, fixed-speed policy, sensor selection, maximum Σ_d a_d Δt/h_d, number of transverse slope comparisons and activations, and maximum absolute reconstructed transverse jump in Gaussian magnetic-field units. The midpoint-constant path constructs no face jumps and reports zero for the jump and slope counters. The existing EMF receipt carries all three effective speed fractions and the two signed work terms. MC is available as a scalar comparison kernel. The variable-coefficient selective midpoint method is exercised in the independent evaluator. Both missed the frozen front-suppression requirement. [Example input](../../../test/srcGCUniformOscillation/reconstruction/lagged-minmod.in) · [Reproduction and numerical evidence](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md#adoption-regression-and-selective-midpoint-reference)

### Constrained Gauss correction on a small periodic full-orbit mesh

Use the full-orbit NORM test executable with `--fo-gauss-projection CASE electron`
or `ion` to select the species whose positions may change. The test requires
4×4×4 cells per block and two physical blocks per axis. It reads the production
centre charge and the corner-to-centre divergence at fixed electric field.
The laboratory current and the ordinary timestep retain their existing
configuration. Keep `DoDivECorrection=false` for this experiment. The test
drives the new solve explicitly and measures one correction at the saved state.
[Build instructions, case names and independent scorer](../../../test/srcGCUniformOscillation/FO_GAUSS_PROJECTION.md)

For represented marker charge Q and common cell volume V, use the periodic
centre shape S. Define Aᵢ,ₚd=√(|Qₚ|/V) ∂dSᵢ(Xₚ). The requested density change is
b=η[div E/(4π)−(1−γ)ρold−γρnew]/γ. Taking the smallest-norm solution of
Ay≈b yields δXₚ=sign(Qₚ)yₚ/√(|Qₚ|/V). The movable species supplies the
derivative; the residual includes the charge of both species. The solver
uses the same eight shape gradients for the forward scatter and the adjoint
gather. It reports directly how much of b remains outside the achieved
response. On a sparse mesh even a zero-mean residual can contain such a
component. [Solver and simultaneous displacement policy](periodic_gauss_projection.h)

The local card requests half the residual with γ=0.51 and caps each component
at 1/64 of its cell width using a single global multiplier. These are fixture
settings. A compatible capped step can therefore remove considerably less
than half the residual. The actual endpoint charge also includes terms beyond
the linear prediction, particularly where a marker crosses a centre-shape
knot. A fresh deposit measures that effect. The experiment refuses a material
unsupported source, an initial knot without a unique tangent, or a change of
particle bin. A refusal preserves every marker. Stored velocities are fixed.
Subsequent effects on currents, plasma transport and boundary flux require
time-dependent tests. The small-grid centre reduction replicates the centre
field on all ranks. Bounded geometry, AMR and production-scale communication
remain separate work.

### Spherical particle collection in full-orbit ECSIM

A bounded SW-1 full-orbit application reads the following block with
`-i FILE`. Use `particle_boundary = absorb` for ordinary collection,
`ambipolar` for local charge-limited collection or `reflect` for
specular reflection. `particle_geometry` defaults to `trajectory`.
The example files select the policy explicitly. [Absorption input](../../../test/srcGCUniformOscillation/sphere/absorb.in) · [Ambipolar input](../../../test/srcGCUniformOscillation/sphere/ambipolar.in)

```text
#begin material: sphere
  particle_boundary = ambipolar
  particle_geometry = trajectory
  relative_permittivity = 1
#end material
```

#### Absorbing geometry and mover update

For `particle_boundary = absorb`, `particle_geometry` selects the solid
and the condition for deleting a marker. The host Lapenta2017 mover
first completes the electric and magnetic velocity update. Let $x_0$
be the position at the start of the drift, $v_1$ the updated velocity
and $x_1=x_0+\Delta t\,v_1$ the proposed endpoint. The mover applies the
sphere policy before inserting any survivor in its destination cell.
The application should use the same solid when loading markers.

**Trajectory absorption (default).** The solid is the analytic sphere
with centre $C$ and radius $R$. The mover tests the entire straight
drift segment. For a marker approaching from outside, it solves
$\lVert x_0+\lambda(x_1-x_0)-C\rVert^2=R^2$ and takes the first
intersection with $0\le\lambda\le1$. This also catches a chord that
enters and exits within one step. The contact routine projects the
computed point onto the sphere to remove radial roundoff. If the step
ends inside and the routine cannot resolve an entry, it projects the
endpoint radially to give the callback a surface location. The mover
finds the block containing the contact, calls the absorption callback
there and deletes the marker. The callback receives the incident
post-kick velocity. A resolved contact belongs to the drift at
$\lambda\Delta t$, while the velocity update has already used the
full timestep.

**Endpoint absorption.** The solid is the union of Cartesian cells
whose centres are strictly inside the sphere. After the full drift,
the mover locates the leaf and cell containing $x_1$. It computes that
cell's centre $c(x_1)$ from its leaf bounds and local cell indices and
collects the marker if $\lVert c(x_1)-C\rVert<R$. A cell centre exactly
on the radius belongs to the exterior. The mover can classify the
endpoint using the mesh geometry even when another rank owns that
cell. The callback receives the actual endpoint and its block, then
the mover deletes the marker there. This supplies an end-of-step
collection event. A marker that crosses a tagged cell during the drift
and finishes in an untagged cell survives the sphere test.

Near the surface, a tagged cell can contain points outside the
analytic radius and an untagged cell can contain points inside it.
Those points take the classification of their cell centre. The
classification can differ from the analytic sphere within half the
local cell diagonal of the surface. That layer depends on the mesh
spacing and on the sphere's position relative to the grid. For a
given drift velocity, reducing the timestep shortens the distance
between endpoint tests. The cell mask depends on geometry alone.

**Charge and field effects.** Either geometry can tally the signed
charge $q_s W_p$ of a deleted marker, where $q_s$ is the species
charge and $W_p$ is the marker's represented weight in its launch
block. Trajectory geometry also supports the separate insulating
contact store on a uniform mesh. It adds
$q_s W_p S_i(x_{\rm hit})/V_i$ to the retained charge density in
cell $i$, using the centre cloud-in-cell weight $S_i$ at the contact
and the full cell volume $V_i$. The weights sum to one, so integrating
over the affected cells recovers the signed impact charge. Endpoint
geometry supplies only the collection tally in the bounded wind
fixture.

The bounded wind field solve uses the full-step implicit midpoint
current in either mode. The geometry test happens after that solve,
and the full field mesh extends through the absorber with unit
relative permittivity. The retained-charge store is diagnostic in
these field advances. Different deletions change which particles
contribute charge and current on later steps and can change the wake
density, fields and collection flux.

In the four-rank uniform $32^3$ wind test at 10 s, each AMPS solver
collected 6,062 markers with trajectory absorption and 6,434 with
endpoint absorption. The wake-core magnetic RMS relative to the
guide field was 0.575 nT and 0.606 nT, respectively. These values
include the change in initial plasma exclusion required by each
geometry. [Trajectory run log](../../../test_output/gc_pic/lunar-absorption-modes.SWfTMRjy/amps-native-trajectory/run.log) · [Endpoint run log](../../../test_output/gc_pic/lunar-absorption-modes.SWfTMRjy/amps-native-endpoint/run.log)

#### Ambipolar collection and reflection

In ambipolar mode each Cartesian contact cell stores the net signed charge
$Q_c$ it previously admitted. Let $q$ be the signed represented charge of the
incoming marker. A positive marker is collected if $Q_c<q$. A negative marker
is collected if $Q_c\ge |q|/2$. Each collection adds $q$ to $Q_c$. Neutrals
are collected without a charge increment. The other charged markers reflect
specularly and complete the remaining drift with conserved speed. The rule
changes each species' collected flux, and nearby density and wake evolution
can change. Two simultaneous arrivals can have order-dependent outcomes;
MPI updates a shared cell in one serialized decision. The threshold depends
on marker weight, so flux comparisons require a marker-weight refinement.
[Implementation, scope, API, restart and linked commands](../../../test/srcGCUniformOscillation/FO_SPHERE_PARTICLES.md)

For `particle_boundary = reflect` with `endpoint`, the mover tests
the radius of the particle's endpoint, mirrors an interior endpoint
radially and reverses any inward velocity component. With
`trajectory`, the mover reflects at the resolved contact and uses
the remaining fraction of the drift to advance the reflected marker.
These two reflection geometries give different final positions and
normals on oblique paths. The parser refuses endpoint geometry with
ambipolar collection. The insulating charge store requires trajectory
geometry at registration. The geometry setting participates in
checkpoint compatibility.
[Policy design and scope](BOUNDARY_AND_AMR_POLICY_DESIGN.md)

The current field solver uses homogeneous Maxwell coefficients, with
dimensionless relative permittivity 1. A finite positive contrast in the input
is refused before field evolution. On a bounded full-orbit trajectory call
`BoundedFullOrbitFields::Enable()` before the first solve for consistent owner
publication of the electric fields. The SW-1 material case enables this path.
If the application also retains absorbed free charge on an insulating sphere,
register `InsulatingBodyCharge` before mesh allocation and initialize its two
charge-density levels once after mesh setup or checkpoint read. The particle
callback credits this separate store only for an accepted charged impact.
[Material input and operator support](../../../test/srcGCUniformOscillation/FO_SPHERE_MATERIAL.md) · [Contact charge and Maxwell controls](../../../test/srcGCUniformOscillation/FO_BODY_CHARGE.md)

When interpreting output, `absorbed_positive` and `absorbed_negative`
are marker counts. To obtain electric current into the body, accumulate
each absorbed marker's signed species charge times its represented weight
and divide by the measurement interval. For a local current density also
divide by the sampled surface area. A Cartesian admission cell stores charge
in solver units; it has no surface-area normalization. The insulating store
uses charge per full Cartesian cell volume. The solver README gives the
threshold equalities, reflection equations, and the two charge histories
with their precise locations and time levels. [Impact algorithm](README.md#from-incoming-marker-to-boundary-flux) · [Charge and fields](README.md#charge-and-fields-at-the-sphere)

### Time-evolved constrained charge correction

The opt-in `ECSIM::GaussCorrection::Configure(settings)` selects one full-orbit
species after the mesh, weights and global step exist. Call
`InitializeHistory()` after fresh loading. The supported host reference uses
NORM, laboratory current, a standalone fixed three-dimensional uniform mesh,
and Lapenta2017. Keep the legacy displacement correction off. Configure the
owner electric-field publication before either arm of a bounded paired run.
At each physical push the timestep publishes physical impacts and advances
the plasma-charge history once. At the specified cadence it holds the fields,
the old charge and the target fixed while testing candidate endpoints.

Use physical time for `cadence` (an integral number of global steps). Defaults
are η=0.5, γ=0.51, maximum move 1/64 cell per axis, a minimum achieved/predicted
decrease of 1/4 and at most six halvings. The prospective density includes
spectators. A commit requires a resolved improvement against the actual
endpoint charge shape. The code checks the owner re-deposit against the
pre-commit scratch density and the stored old charge. In a calibrated pilot
specify a positive absolute unsupported-charge budget, with optional indexed
layer boxes and their budgets. Both the global and each layer's 5% relative
ceiling and absolute ceiling apply. Missing physical error allocations limit
interpretation to numerical exposure and measured differences. Reachable-part-only
correction is disabled. [Projection](../../../test/srcGCUniformOscillation/FO_GAUSS_PROJECTION.md) · [Routing and admission](../../../test/srcGCUniformOscillation/FO_GAUSS_RELOCATION.md) · [Time and grid pairs](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md)

The periodic test driver accepts `--box-direction` after the six
`--calibrated` allowances in an enabled `--fo-gauss-pilot` run. The default
pilot direction is the charge-weighted least-squares displacement. The
experimental direction starts with that displacement, then fits the charge
request over the domain and five layers simultaneously with
$|\delta x_{pd}|\leq h_d/64$ for each marker $p$ and axis $d$.
The objective uses 98% of each numerical allowance to leave room for the
nonlinear endpoint re-deposit and its rounding error. The original limits
still decide whether the particles move. This changes particle positions
after the physical push. Future field solves and particle motions can
therefore differ even though the correction holds the current fields and
velocities fixed. The switch belongs to this development driver. [Pilot setup and evidence](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md)

### Selecting the full-orbit charge-transport experiment

The regular full-orbit ECSIM solve assembles the laboratory corner current from the explicit deposit and its consistent mass response. To measure how this current transports direct centre-CIC charge, use the separate `fo-face-cloud-bounded` or `fo-face-cloud-periodic` test build. The `--fo-charge-cloud` command selects `native` or `project` at startup. Both use the same native field solve and particle push with relocation off. After a completed push, `project` corrects only the integer-time electric field by the smallest free-corner increment that removes its representable Gauss residual. The driver measures the resulting energy impulse, species collection and the field that the next step actually reads. `prescribed` in a periodic build advances the production mover in the imposed uniform guide and gives an independent orbital control. `--fo-face-orbit` in the smaller periodic deck measures the unmodified native current over exact prescribed cycles. The standalone S1 midpoint reference uses a distinct charge definition and requires its own work and wave tests. [Decks, time levels, CLI and diagnostics](../../../test/srcGCUniformOscillation/FO_FACE_ORBITS_AND_CLOUD.md) · [S1 equations and test criteria](../../../test/srcGCUniformOscillation/fo_s1_midpoint.md)

## Setting the GMRES iteration budget

ECSIM solves $Ax=b$ for the scaled midpoint electric-field increment $x=E_{\rm conv}(E^{n+\theta}-E^n)$ at each Maxwell step. The iteration budget limits the number of Krylov iterations in each GMRES call. The restart budget controls how many additional correction calls the solver can make if the first call leaves the true residual above tolerance. The production defaults are **30 iterations per call and zero restarts**.

| Meaning | Traditional `.input` build deck | Runtime `.in` block | Production default |
|---|---|---|---:|
| Maximum iterations in each GMRES call | `ECSIMMaxIterPerCall` | `max_iter_per_call` | 30 |
| Maximum additional GMRES calls after the initial call | `ECSIMMaxRestarts` | `max_restarts` | 0 |

For a per-call cap of $m$ and a restart limit of $s$, the solve can make at most $1+s$ GMRES calls and use at most $m(1+s)$ GMRES iterations. The solver can finish before either limit. For example, `60` iterations and `2` restarts allow up to three calls and 180 GMRES iterations. True-residual checks use an extra matrix-vector product after each call and are outside the GMRES iteration count.

### Traditional AMPS build deck

Add these lines to the existing `#General` section of the application's `.input` file, then configure and rebuild the executable through the normal AMPS build path.

```text
#General
  ECSIMMaxIterPerCall=60
  ECSIMMaxRestarts=2
#endGeneral
```

`ECSIMMaxIterPerCall` initializes the shared `PIC::CPLR::FLUID::EFieldIter`. In FLUID-coupled runs, `#EFIELDSOLVER` in `PARAM.in` can replace this shared value at startup. The legacy FLUID divergence-correction Poisson solve also reads the shared per-call limit. `ECSIMMaxRestarts` initializes the restart budget for the ECSIM Maxwell solve.

### Runtime input and API

Save this block as `solver.in` for an application that reads ECSIM runtime settings. Both keys apply to the Maxwell solve.

```text
#begin linear_solver: ecsim
  max_iter_per_call = 60
  max_restarts = 2
#end linear_solver
```

The SW-1 executable accepts `./amps -i solver.in` alongside its usual `application-screen.params`. The block can also be placed in a named SW-1 case. In the cold G=1 full-box build, the corresponding command is `./amps --fo-loading-refinement taper rest 1 1 4 16 -i solver.in`.

Both budget keys are optional. The rank-zero parser validates the settings and broadcasts the values to the other ranks. Relative includes and duplicate-key checks follow the generic AMPS input grammar. The iteration cap must be a positive decimal integer and the restart count a nonnegative decimal integer. `max_restarts = 0` allows only the initial GMRES call. Omitted keys inherit their current values. In particular, SW-1 and the cold-refinement driver set a fixture default of three restarts before reading the runtime block, so an iteration-only file retains those three restarts. The integer limits reserve space for the Krylov workspace's two extra columns and for counting the initial call. Available memory and runtime determine the practical budgets.

Applications that own a standalone solver file can call `ECSIM::SolverConfig::ConfigureLinearSolverFromFile(path)` collectively after MPI initialization. An application that already parses a combined runtime document can call `SolverConfig::ParseLinearSolverBlock`, distribute the resulting `LinearSolverInput`, and call `SolverConfig::ApplyLinearSolverInput` on each rank. Direct callers can set `ECSIM::LinearSolverSettings.MaxIterPerCall` and `MaxRestarts` before the first solve. A later explicit assignment by an application takes precedence.

### How a restart uses the current estimate

At a new Maxwell step, the first call starts with a zero increment for the new system $Ax=b$. After each call ECSIM recomputes the residual of the accumulated estimate $x_k$ using the Maxwell operator for that solve and the MPI-global Euclidean norm.

$$
r_k=b-Ax_k, \qquad \rho_k=\frac{\|r_k\|_2}{\|b\|_2}.
$$

If $\rho_k$ is finite and above the effective tolerance $\tau$, and a restart remains, ECSIM solves for a correction and adds it to the existing estimate.

$$
A\delta_k=r_k, \qquad x_{k+1}=x_k+\delta_k, \qquad b-Ax_{k+1}=r_k-A\delta_k.
$$

The zero initial guess in the restart applies to $\delta_k$. The outer estimate $x_k$ carries forward into the fresh Krylov cycle. The inner call targets $\tau\|b\|_2/\|r_k\|_2$ relative to its correction right-hand side, with a lower bound of machine epsilon. ECSIM then evaluates the updated estimate against the **original** right-hand side and tolerance. If $b=0$, the reported relative residual is zero when the residual is zero and infinite otherwise.

Increasing the per-call cap lets GMRES retain more directions in one Krylov basis and increases the workspace allocated on each rank. Increasing the restart count allows more calls at the same per-call workspace size, with a fresh basis and an additional true-residual check each time. The two choices can give different convergence rates and final field values at the same tolerance. Both budgets operate on the assembled system for the current Maxwell step. The timestep, deposition scheme and Maxwell discretization are specified separately.

### Checking the effective budgets and convergence

Read `ECSIM::LinearSolverReport` after a field solve. When ECSIM prints its non-default settings, rank zero reports the configured budgets at the start of the solve. Use the report for the effective settings and the measured residual.

| Report field | What to inspect |
|---|---|
| `MaxIterPerCall`, `MaxRestarts`, `Tol` | The effective budgets and tolerance used for the last solve |
| `nGmresCalls`, `nRestarts`, `nGmresIterations` | The total calls, additional calls and GMRES iterations actually used in that solve |
| `IterationsPerCall`, `nCallsAtIterationCap` | How much of the per-call cap each call used |
| `RelativeResidualFirstCall`, `RelativeResidualPerCall`, `RelativeResidual` | The true relative residual of the accumulated solution after the first call, after every call, and on return |
| `Status`, `nNotConverged`, `nNonFinite` | The outcome of the last solve and counts of unresolved or non-finite solves across the run |

Reaching the iteration cap counts work. The returned residual determines convergence. GMRES output for a correction call uses that call's correction right-hand side for normalization, so compare `RelativeResidual` with `Tol` to judge the Maxwell solve. If the final check fails, `ResidualPolicy::Report` records the result and continues, `Warn` logs it and continues, and `Error` stops the run.

The seven fast-wave Table decks specify `ECSIMMaxIterPerCall=200` and `ECSIMMaxRestarts=0` to reproduce the historical trajectories. All 11 affected targets passed on four ranks and needed at most 33 iterations per solve. A separate standard fast-wave control with a 30-iteration cap and one restart met the `1e-8` solver tolerance on all 60 solves while yielding a different Table trajectory. In the cold-edge control, a cap of two iterations with one restart passed all eight independent `1e-12` residual checks on one and four ranks. The same cap with zero restarts missed the first residual check on both layouts. [Table and runtime verification](../../../test_output/gc_pic/gmres-deck-restarts.FIYw0fqy/README.md)

## Full-box cold-edge refinement driver

The `--fo-loading-refinement` driver uses the selected physical timestep and
the full-orbit field and particle operators. Its GMRES tolerance is
`5e-13`, with at most three restarts. All meshes now inherit the production
30-iteration budget unless explicitly configured. The returned cluster
campaign used 200 for G=8 and 30 for G=16. Use 200 explicitly to reproduce
the historical G=8 setting. Every reported step must satisfy the independent
`||b-Ax||/||b|| <= 1e-12` certificate.

The launcher records the wall-time allowance in seconds in each new case
manifest. Full G=16 and finer cases receive 21,600 s, full G=8 receives
7,200 s, and tiles and smaller grids receive 1,800 s. Wall time includes
matrix setup. The largest blocks also require heap space for particle and
field scratch and adequate memory for the three matrix rows at every
corner. On the returned G=16 fixture a single block contained 256 × 64 × 64
cells. Its former list of 64-bit particle heads alone occupied an 8 MiB
stack. The production mover now clears empty lists in place and puts the
worker's gather buffers and required snapshots on the heap.
[Refinement card](../../../test/srcGCUniformOscillation/FO_WIND_AND_FINE_EDGE.md) · [Cluster and local verification](../../../test_output/gc_pic/p1-return-verify.9pC9h7vB/README.md)

## Conserving marker weight on a fixed refinement hierarchy

For a three-dimensional host MPI full-orbit run with Lapenta2017, one global timestep, species-dependent **local** block weights and individual marker corrections, enable conservative transport in the AMPS build input.

```text
#General
  define _PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_ _PIC_MODE_ON_
#endGeneral
```

Alternatively an application can include `ecsim/particle_weight_transport.h` and call `ECSIM::ParticleWeightTransport::Enable()` collectively after configuring the mover and before its first sweep. The ordinary transport option defaults off. The existing ambipolar sphere policy also uses the common weight conversion for local weights.

A marker on block A represents the number of real particles $N=W_s(A)c$, where $W_s$ is the species base weight and $c$ is the marker's individual correction. At the final destination B the mover sets $c'=N/W_s(B)$. At fixed velocity this preserves the same total charge, mass, momentum and kinetic energy across a numerical interface. For example, a marker representing 8 particles with $W_s(A)=8$ must have correction 4 on a block with $W_s(B)=2$. There is still one simulation marker. This operation addresses transport conservation. Separate tests are needed to establish adequate sampling inside a refined block.

At the beginning of each sweep the owner publishes its species base weights. A periodic image resolves to its real block. For a reflected survivor the conversion uses the final block after the reflected part of the trajectory. An absorbed particle books its incoming represented charge at the contact. Local and remote endpoints use the same conversion, before insertion in the destination particle list. Equal base weights preserve the correction bits. A newborn receives its weight from its source procedure and is exempt from reinterpreting that birth weight as an incoming marker weight during the birth sweep. Rank zero prints `FO_WEIGHT_TRANSPORT_V1` when the conservative policy first runs. A changed mesh generation or an unavailable destination owner is an error for this fixed-hierarchy policy. [Crossing tests and activation examples](../../../test/srcGCCenterHalo/HALO_WORKSPACE.md)

## Bounded sphere correction direction in the uniform full-orbit pilot

A development driver can select `ECSIM::GaussCorrection::Settings::sphereBoxDirection = true` in the settings passed to the collective `Configure` call. The solver requires a registered protected sphere, bounded uniform geometry and the calibrated domain admission policy. The default value is false. The test driver selects the option with `relocate-box`. For a matched 128-push pair, run these commands in **different empty output directories**, with the same executable, seed-101 particle packet and four MPI ranks. Supply absolute file paths.

```sh
mpiexec -n 4 "$amps" --fo-charge-cloud sphere native "$packet" 128 trace
mpiexec -n 4 "$amps" --fo-charge-cloud sphere relocate-box "$packet" 128 trace "$budget"
```

The bounded direction solves a constrained charge-density fit on the state after the physical push and exchange. A marker displacement $d_p$ induces the first-order change $J_{ip}d_p=(q_p/V)\nabla S_i(x_p)\cdot d_p$ in the centre-CIC deposit. Here $q_p$ is the represented charge, $V$ is cell volume and $d_p$ has solver length units. The original request is fitted using owner-local particle coordinates. Each component is bounded by $h_d/64$ on this card. Markers whose displacement box approaches excluded support can have narrower admissible intervals. The algorithm minimizes the residual within these intervals with a row-space solve and componentwise projection. It can move several eligible particles to satisfy a request that a single capped, unconstrained displacement misses.

Admission still tests the original linear request and the actual nonlinear charge re-deposit, geometry, predicted and observed residual reduction, and the post-commit exchange. The corrected positions change where the next physical particle push starts. `FO_GAUSS_BOX` reports the upper and lower bounds and the sparse-row contribution at each direction evaluation. `full-cap-linear-refusal` certifies a linear obstruction even under the full displacement cap. `inner-box-linear-refusal` applies to this direction's narrower allowed intervals. A work-limit or invalid numerical certificate stops the qualification run. The efficacy score also requires at least 32 genuine requests in 128 events, at least half admitted and usable common exposure before depletion or wall loss. This setting is experimental. [Implementation](gauss_box_direction.h) · [Pilot and scope](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md)

### Runtime inputs for joint-species relocation experiments

The uniform full-orbit cloud driver accepts a runtime `.in` file after
`--settings`. Put one `gauss_relocation: ecsim` block in that file. These
options apply to the calibrated sphere pilot with trajectory absorption
and laboratory current. The normal application settings continue to
select their own field and particle algorithms.

```ini
#begin gauss_relocation: ecsim
method = bounded-fit
movable_species = electrons-and-ions
passes = 1
eta = 0.5
cadence = 0.125
max_cell_fraction = 0.015625
level_policy = uniform
budget_file = budget.txt
#end gauss_relocation
```

| Key | Meaning and validation |
|---|---|
| `method` | `bounded-fit` enables the constrained experiment for `relocate-box`. Use `off` alone with the `native` control. |
| `movable_species` | Required for `bounded-fit`. `electrons`, `ions` and `electrons-and-ions` select which marker coordinates contribute columns to the fit. All species contribute to the measured charge. Joint motion preserves the sign of each marker's charge in its shape derivative. |
| `passes` | `1` is the default and fits one tangent model per scheduled opportunity, with the usual endpoint trials. `3` enables up to two scratch relinearizations when a legal, tangent-admissible full-length trial within the cap fails the endpoint charge budget and its line search yields no accepted trial. The original charge target, support and cumulative cap apply throughout. The first admissible endpoint commits once. |
| `eta` | Requested fraction of the current weighted Gauss residual. The default is 0.5. The amplitude controls are 0.25 and 0.125. With exact deposition and zero physical drive, the next pre-event residual is multiplied by $1-\eta/\gamma$, with $\gamma=0.51$. For the matched frequent arm use 0.4385857157145715. The parser matches $(1-\eta/\gamma)^2=1/51$ to $10^{-14}$ with $0<\eta<\gamma$, which allows ordinary rounding of the specified factor. |
| `cadence` | Required physical interval in solver time units. Use an integer multiple of the packet timestep. For a timestep of 0.0625, 0.125 schedules an opportunity every two pushes. Old plasma and retained charge are published every push. |
| `max_cell_fraction` | Componentwise movement bound relative to the start of the event. The default is 0.015625 ($1/64$). The tighter control 0.0078125 ($1/128$) is also supported. Protection near the sphere and outer walls can reduce an allowed movement further. |
| `level_policy` | `uniform` selects the current uniform field and particle chart and is the default. |
| `budget_file` | Required for `bounded-fit`. Use the campaign's calibrated positive absolute allowance in volume-weighted density units. The pilot reads the existing one-number calibration format. Relative paths resolve next to the runtime file. The campaign preserves the calibration seeds, mesh, timestep, cadence, strength and file digest alongside the run. |

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$amps" --fo-charge-cloud sphere relocate-box \
  "$padded_packet" 128 trace --settings "$runtime_input"
```

Run each case in its own output directory. Read `FO_CLOUD_RELOCATION_V1`
and `FO_GAUSS_PILOT_SETTINGS` for the selected species, timestep, stride
and retained-charge mode. Check `FO_CLOUD_HISTORY_V1` on intervening
pushes and after refusals. It compares the actual old plasma and body
charge arrays with the preceding final arrays using the same owner order.
`FO_GAUSS_RELINEARIZE` records each extra fit, its iterations, status and
certified upper bound.
The 5% unresolved-request limit, endpoint test and geometric exclusions
apply to all eligible rows. A newly supported row has full weight at its
first opportunity. [Runtime parser](gauss_relocation_input.h) · [Pilot input and cutoff runs](../../../test/srcGCUniformOscillation/FO_P3_RELOCATION_CAMPAIGN.md)

## Fixed-hierarchy AMR policies

### Setting up particle number control

A **marker** is one computational particle. Its statistical weight is the
number of physical particles it represents. Set the physical plasma density
from the model inputs. Choose the marker count separately to trade sampling
noise against memory, particle pushing and deposition time. All counts below
are **per species** unless explicitly summed.

| Goal | Where to set it | Supported use |
|---|---|---|
| Change the number of markers in a solar wind–Moon run | `markers_per_fine_cell` in `lunar_wind: setup`, with `particle_population = none` in `amr: ecsim` | Live constrained native ECSIM and composite nodal, with or without the sphere |
| Allocate more particle slots | `RequestedParticleBufferLength` in the application's compile-time `.input` file | Reconfigure and rebuild. This sets capacity per MPI rank and creates no particles. |
| Add spatial samples before particles enter a refined region | `particle_population = interface-presplit` | Supported bounded, body-free full-orbit driver only |
| Compare ways to reduce an overpopulated cell | `particle_population = adaptive` with `population_action = merge-only` | Isolated owner-list tests, offline replay and restricted [body-free](#7-body-free-wind-experiment) and [sphere](#8-absorbing-sphere-experiment) experiments |
| Study splitting in underpopulated cells, or both actions | Adaptive library with `split-only` or `both` | Local planner tests. The linked merge fixture has a narrower input contract. |

**Use conservative transport and `particle_population = none` for ordinary
lunar runs.** Both wind solvers require a separate explicit experiment
block to attempt an ion merge on the fixed development mesh.
Switching field methods alone leaves the population policy unchanged.
The [driver checks](../../../test/srcGCUniformOscillation/bounded_wind_comparison.h)
run after the [AMR block parser](amr_policy_input.h), so a syntactically
valid policy can still be rejected by the selected application.

#### 1. Set the live lunar particle count

Start from the [short example](../../../input/moon-plasma.in), the
[60 s regression](../../../input/test/moon-plasma-nightly.in) or the
[cluster deck](../../../input/moon-plasma-production.in). Edit these
assignments **inside the existing** `#begin lunar_wind: setup` block of a
copy. Keep the physical parameters and the other blocks of that file.

```ini
markers_per_fine_cell = 8
population_observer_steps = 0
```

Use one AMR block in the runtime `.in` file. Replace an existing block
instead of appending a second copy.

```ini
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = none
#end amr
```

- `markers_per_fine_cell` accepts a positive integer and defaults to 8.
  It sets the initial sampling and the weight used by the incoming
  reservoir. The loader places a proton and electron at the same initial
  sample site and draws their thermal velocities separately. Multiples of
  eight sample each octant of a fine-cell volume equally at launch. Other
  positive counts sample the entire volume. Positions inside the absorbing
  body are excluded.
- `population_observer_steps` defaults to 0. For a short MPI-only
  diagnostic, set it to 3 with `steps >= 3` and trajectory absorption for
  a sphere. Keep charge relocation off. A value from 1 through `steps`
  records the launch and that many pushes for
  [offline replay](../../../test/particle_population/wind_observer.md).
  The observer does not split or merge particles. It can write large files.
- `population_observer_start_state` defaults to 0. An integer greater
  than zero must be smaller than `population_observer_steps`.
  For a sphere the first saved state includes all previously retained
  charge. Contact records start on the next physical push and use the
  particle identities assigned at that first state. For a window from state 400
  through push 401 enter 400 and 401 respectively. The solver advances
  from launch. The short tape uses local states 0 and 1. Its separate
  rank receipts give the actual physical window. Keep the experiment
  block absent and use `particle_population = none` for this recorder.
- `particle_population = none` disables list edits by this controller.
  Motion, MPI migration, injection, escape and absorption still change the
  count in each cell. Omit `base_particles_per_cell`, `collar_cells` and
  every adaptive tuning key in this mode.

For upstream species density $n_s$ in $\mathrm{m}^{-3}$, fine spacing
$h_f$ in metres and $P$ markers per fine-cell volume, each incoming marker
represents $w_s=n_s h_f^3/P$ physical particles. A coarse cell with
$h_c=2h_f$ contains eight fine-cell volumes. The loader samples all eight
even on the coarse side so an arriving coarse-region marker has the same
weight as a fine-region marker. The reservoir samples the incident flux
using that weight. Neither imposes a fixed count in the evolving wake.

| `markers_per_fine_cell` | Fine leaf per species | Coarse leaf per species | Total planned slots, two species, $16^3$ base with a 2:1 patch |
|---:|---:|---:|---:|
| 4 | 4 | 32 | 262,144 |
| 8 | 8 | 64 | 524,288 |
| 16 | 16 | 128 | 1,048,576 |

These are full-volume launch counts before sphere exclusions. For a rank
owning $N_f$ fine and $N_c$ coarse physical leaves, use
$N_{\rm plan}=2P(N_f+8N_c)$, excluding ghost cells and covered parents.
Check `LUNAR_PILOT_INPUT` for `markers_per_fine_cell_species`, then
`LUNAR_PARTITION` on **every rank**. Startup requires
$1.25 N_{\rm plan} < \mathrm{capacity}$ on each rank. The largest local
load governs the allocation. Leave room for subsequent arrivals and
migration. If capacity is insufficient, increase
`RequestedParticleBufferLength` in the matching
[local](../../../input/moon-plasma.input) or
[production](../../../input/moon-plasma-production.input) build deck and
rebuild. Changing only $P$ within available capacity needs no rebuild.

For example, to double sampling in the short case, change 8 to 16, leave
`density_cm3` unchanged and run the edited file with the
[moon-plasma executable](../../../srcMoonPlasma/README.md#build-and-run).
This halves the represented number per marker and doubles the planned
launch count. Check the per-rank headroom before committing to a long run.
The field mesh and number of electric unknowns stay the same. With the
MPI-only lunar executable already built, run from the repository root
using a fresh working directory for each case.

```sh
root=$PWD
mkdir -p "$root/test_output/gc_pic"
run=$(mktemp -d "$root/test_output/gc_pic/moon-count.XXXXXXXX")
sed 's/^markers_per_fine_cell = 8$/markers_per_fine_cell = 16/' \
    input/moon-plasma.in > "$run/run.in"
(cd "$run" && mpiexec -n 4 "$root/amps" -i run.in > lunar.log 2>&1)
grep -E 'LUNAR_PILOT_INPUT|LUNAR_PARTITION|ECSIM_AMR_POLICY_V1' "$run/lunar.log"
```

In the four-rank native example above, the log reported
`markers_per_fine_cell_species=16` and the busiest rank reported
`planned_slots=278528 capacity=600000`. The startup check gives
$1.25 \times 278528 = 348160 < 600000$. Using the average of 262,144 slots
would underestimate the busiest rank. Recheck after changing the mesh
or MPI layout. With `particle_population=none`, the policy log can still
print `base_particles_per_cell=0 collar_cells=2`. Those inactive defaults
have no effect on the 16-marker launch.

#### 2. Choose how weights cross an AMR interface

| Key | Default | Effect |
|---|---|---|
| `weight_transport` | `build-default` | Follow the compiled policy. `legacy` selects the original mover bookkeeping. `conservative` converts the individual correction on a change of block with unequal species base weights. Select it explicitly for the examples here. |
| `weight_exchange` | `collective` | Publish owner weights collectively. `neighbors` uses cached peer requests with conservative transport. Both deliver the owner values needed for the same conversion. |
| `particle_population` | `none` | Leave the transported list intact, add samples with `interface-presplit`, or select the experimental `adaptive` planner. |

If $W_s$ is the block's base weight and $c_p$ the individual marker
correction, the deposit uses $w_p=W_s c_p$. On crossing, conservative
transport sets $c_{p,\rm dst}=c_{p,\rm src}W_{s,\rm src}/W_{s,\rm dst}$
once using the final owner. One marker remains one marker. This preserves
represented number even if the two block weights differ. A separate
splitting operation is needed to create additional samples.

#### 3. Pre-split on the coarse side of a fixed interface

Use the [pre-split test input](../../../test/srcGCCenterHalo/amr-presplit.in)
with a driver that supports this operation. The example deliberately uses
a base of one to make every addition observable.

```ini
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = interface-presplit
base_particles_per_cell = 1
collar_cells = 2
#end amr
```

`base_particles_per_cell` is a required positive integer in this mode.
`collar_cells` is 1 or 2, default 2. It measures coarse cells in each
direction and includes fine neighbours across faces, edges and corners.
A uniform mesh has no such collar. In each eligible coarse cell the owner
targets eight times the base per species. It considers heavier originals
first, at most once per call, after particle exchange and before the next
field response. One eligible parent can become two samples, so a cell
starting with one can reach eight in three calls. It never merges a surplus
or fills an empty cell.

The [split kernel](../particle_population/population_presplit.h) gives the
two children half the weight each and the parent's velocity. It offsets
them symmetrically along one axis by at most $h_c/16$ while staying on the
same linear piece of the deposition shape. This preserves represented
charge, momentum, kinetic energy and the first spatial moment. The children
share a velocity. Counting them as independent thermal samples would
overstate the reduction in noise. Shape products in the implicit response
can change.

Use a bounded 3-D host MPI full-orbit build with the Lapenta2017 mover,
a single global step, individual species-local weights and at most one
fixed 2:1 refinement transition. Disable tracker tags, custom particle
payloads, bodies, cut surfaces, charge relocation and other splitters.
The [runtime checks](amr_policies.cpp) reject incompatible configurations
and insufficient local buffer space.

Check `ECSIM_AMR_POLICY_V1` for the effective selections and
`ECSIM_AMR_PRESPLIT_V1` for the number added this call and cumulatively.
For the linked example below, the three selected cells each follow
$1 \to 2 \to 4 \to 8 \to 8$, giving 21 additions in total.

#### 4. Select a merge method in the isolated owner test

Use a file containing **only** the following block for the
[charge-diagonal example](../../../test/particle_population/owner-charge-diagonal.in).
The test loads particles into real AMPS owner lists, plans without writing,
checks that the lists are unchanged, then commits once and checks the
stored weights. It does not advance the electromagnetic field.

```ini
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = adaptive
population_backend = phase-space
population_action = merge-only
population_species = ions
population_scope = coarse
target_policy = level
base_particles_per_cell = 27
merge_method = charge-diagonal
merge_old = 16
merge_new = 15
merge_tries = 3
merge_ratio_max = 4
#end amr
```

The [linked test driver](../../../test/srcGCCenterHalo/linked_population_policy.h)
requires the coarse ion scope, level policy, base 27 and merge-only
action. Its refined octant differs from the central patch in the lunar
application. Choose one of these four complete inputs. To change the
example by hand, keep the common settings above and make the edits below.

| Example | Change to the block | What happens to an accepted group |
|---|---|---|
| [Charge-diagonal](../../../test/particle_population/owner-charge-diagonal.in) | Use as written. | 16 to 15. Keep survivor positions and velocities. Adjust weights to conserve eight corner charges, momentum and the three diagonal velocity second moments. |
| [Charge](../../../test/particle_population/owner-charge.in) | Change only `merge_method` to `charge`. | 16 to 15. Preserve corner charge, momentum and total kinetic energy. Energy can move between axes. |
| [Fast](../../../test/particle_population/owner-fast.in) | Set `merge_method = fast` and `merge_new = 10`. | Select up to 16 originals and adjust ten survivor weights to conserve total number, momentum and kinetic energy. Local corner charge can change. |
| [AMPS triplet](../../../test/particle_population/owner-amps.in) | Set `population_backend = amps`, remove **all** `merge_*` lines and set `amps_merge_locality = legacy`. | Replace three markers with two at the weighted mean position. Opposite velocity offsets conserve momentum and total kinetic energy. The search can combine spatially separated markers. |

**Worked example.** For 27 nominal markers on a coarse leaf and the
default `merge_limit = 1.5`, the last count left alone is
$\lfloor27\times1.5\rfloor=40$. At 41 eligible ions the planner tries a
merge. Electrons and protected arrivals do not enter this count.
With 64 eligible ions a charge-constrained sweep can accept at most four
disjoint groups of 16, leaving at least 60. Three attempts reshuffle
unused inputs. They do not permit three removals from the same group.
The count can remain unchanged if no positive, sufficiently well
conditioned redistribution meets the bounds. The base is a sampling
target, never a hard cap or a memory reservation.

The charge-constrained methods keep the local trilinear deposit unchanged
to rounding. Applying the transpose of the hanging-node interpolation
therefore also preserves the charge on independent nodes. The local
current and implicit plasma response involve velocity-weighted shapes and
shape products. They can change even when the charge check passes. See
[the constraints and numerical refusal rules](../particle_population/README.md#charge-constrained-merging)
and [the recorded wind replay](../../../test/particle_population/phase4_charge.md).
A successful replay cannot establish the effect on a subsequent live
field solve, the wake or the collection flux.

#### 5. Tune the adaptive planner in development tests

The tables below cover the [adaptive reader](amr_population_input.h) and
[shared policy validator](../particle_population/population_policy.h).
They describe the library's larger input vocabulary. The linked example
above deliberately accepts only a subset. Required entries must be written
explicitly. Omit keys for inactive actions, backends and target policies,
even when their values equal the defaults. Use finite numbers and keep
all derived counts within the supported integer range.

| Key | Values, default and effect |
|---|---|
| `population_backend` | `amps` (default) uses pair splitting and triplet merging. `phase-space` selects the spatial or velocity split and the named merge algorithms. |
| `population_action` | Required. `merge-only` reduces excess counts, `split-only` adds samples, `both` tries splitting first and recounts before merging. The two charge methods require `merge-only`. |
| `population_species` | Required. `ions`, `electrons` or `both`. Each species is counted and edited separately. Electron forecasts are subject to additional field-line exclusions. The linked commit example permits ions only. |
| `population_scope` | Required. `coarse` selects coarse leaves and `all` includes fine leaves. `downstream-coarse` selects coarse cells beyond the buffered patch. `downstream-lateral-coarse` also includes permitted lateral cells. These last two require a central patch and flow toward negative x. See [selection geometry](../particle_population/README.md#from-owner-lists-to-a-candidate-plan). |
| `base_particles_per_cell` | Required positive integer $N_0$ per species. Use a perfect cube such as 8, 27 or 64 for `phase-space` or `constant-volume`. It controls thresholds without changing the launch or inlet. |
| `target_policy` | `level` (default) scales the base with refinement. `constant-volume` reduces the target in smaller cells. `interface` raises the target on the coarse side of the patch. |
| `level_ratio` | `level` only. Positive multiplier, default 1.2, applied once at the fine level. |
| `min_per_axis` | `constant-volume` only. Integer from 1 (default) through the cube root of the base. Prevents the fine target from falling below this many markers per axis. |
| `collar_cells` | `interface` only in adaptive mode. Width in coarse cells, 1 or 2 (default 2). |
| `split_limit` | Splitting only. Fraction in $(0,1]$, default 0.8. The count test includes the lower threshold. |
| `merge_limit` | Merging only. Multiplier at least 1, default 1.5. The count must strictly exceed the upper threshold. |
| `split_density_floor_cm3` | Splitting only. Nonnegative species density in cm⁻³, default 0. Suppress both split passes below the floor. Empty cells always remain empty. |

For a count $N$ of eligible markers, split a nonempty cell at or below
$L$ if it is below the split goal $G$. Try a merge when $N>U$.
The gap prevents immediate back-and-forth changes near the target.
For `level`, take $r=1$ on coarse leaves and use `level_ratio` for $r$ on
fine leaves. Denote `split_limit` by $s$ and `merge_limit` by $u$. The order of
the multiplications matters at integer thresholds.

$$
T=N_0 r,\qquad L=\lfloor(N_0s)r\rfloor,\qquad
U=\lfloor(N_0u)r\rfloor,\qquad G=\max(N_0,L).
$$

For `constant-volume`, write $N_0=k^3$. The coarse target is $N_0$ and
the fine target is $\max(k_{\min},\lfloor k/2\rfloor)^3$. For example,
64 becomes 8 with the default floor. For `interface`, the coarse collar
target is $8N_0$ and every other target is $N_0$. Both policies use
$G=T$, $L=\lfloor Ts\rfloor$ and $U=\lfloor Tu\rfloor$. The scope
still determines which leaves the planner visits.

| Method-specific key | Values, default and effect |
|---|---|
| `amps_merge_locality` | AMPS merging only. `local` (default) searches within spatial octants using 10 and 5 velocity bins per axis and limits reuse. `legacy` broadens the search down to one velocity bin per axis and can reuse survivors. |
| `split_method` | Phase-space splitting only. `spatial` (default) separates two half-weight children with the same velocity. `velocity` replaces a suitable pair by four children with redistributed velocity deviations, conserving total weight, momentum and kinetic energy. |
| `max_weight_ratio` | Phase-space splitting only. Default 1 disables the preliminary heavy-marker pass. A value greater than 1 enables that pass before the count test, even if the cell already has enough markers. |
| `merge_method` | Required for phase-space merging. `accurate` uses a close group of six to retain five and can reject most groups. `fast`, `charge` and `charge-diagonal` use the group controls below. Omit group controls for `accurate`. |
| `merge_old`, `merge_new` | Required integer input and survivor group sizes for the three grouped methods. For `fast`, use 5–16 survivors and strictly more inputs. Both charge methods require 16 and 15 respectively. |
| `merge_tries` | Required positive integer for grouped merging. More attempts increase the search work and can find additional feasible groups. |
| `merge_ratio_max` | Required multiplier at least 1 for grouped merging. For $m$ actual inputs and $p$ survivors the allowed weight-change factor is $R=(m/p)$ times this multiplier. Each survivor must satisfy $1/R\le w'/w\le R$. Larger limits admit greater weight dispersion. |
| `merge_light` | Fast only, `off` (default) or `on`. Prefer a light subset of the group when enabled. |
| `light_ratio_max` | Only with `merge_light = on`. Maximum weight spread in that subset, at least 1, default 10. |

For the preliminary split, let $W$ be the eligible weight sum. The
threshold is `max_weight_ratio` times $W/\min(N,\max(1,T))$ for the
level policy or $W/T$ otherwise. After this pass the planner recounts,
tries the count split, then recounts before a permitted merge. A
split can increase the number of samples without adding independent
velocity information.

#### 6. Run the examples and check the result

Use a separate AMPS build directory or checkout for the isolated tests.
The following configuration replaces the active application build.
Run from the repository root with the usual MPI and SHARE prerequisites.

```sh
./Config.pl -application=test/gc-coupled-amr-norm -openmp=off -spice-path=nospice -spice-kernels=nospice
make -j6 amps
root=$PWD
mkdir -p "$root/test_output/gc_pic"
out=$(mktemp -d "$root/test_output/gc_pic/population.XXXXXXXX")
mkdir -p "$out/presplit/PT/plots"
(cd "$out/presplit" && mpiexec -n 1 "$root/amps" --amr-population "$root/test/srcGCCenterHalo/amr-presplit.in")
bash test/particle_population/run_selected.sh "$root/amps" "$out/selected"
bash test/particle_population/run_policy.sh "$out/local"
```

- The pre-split test should print `FO_AMR_POPULATION_VALIDATED mixed=1 selected=3 steps=4`.
- [run_selected.sh](../../../test/particle_population/run_selected.sh)
  runs all four `--population-policy` files with one and four MPI ranks
  and compares receipts for each method. Inspect
  `$out/selected/charge-diagonal-np4/receipt` for `POPULATION_POLICY_PASS`,
  the `ECSIM_ADAPTIVE_V2` policy digest, eligible cells, protected arrivals
  and actual removals. The four values in `coarse=27,21,40,27` are the
  nominal count, last split count, last nonmerging count and split goal.
  The split values are informational in a merge-only run.
- [run_policy.sh](../../../test/particle_population/run_policy.sh) compiles
  the local parser and numerical tests, including invalid combinations
  and split policies that the linked merge test cannot execute.

If the log contains `ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER`,
the ordinary application path has refused the adaptive policy.
Restore the [unsplit wind block](#1-set-the-live-lunar-particle-count) or use the isolated test.
For an unused-key error, remove the inactive setting entirely. For an
unexpectedly low removal count, check scope, species, arrivals, thresholds
and feasible group size before changing the weight bounds.

#### 7. Body-free wind experiment

**Development only.** The comparison uses the bounded full-orbit
`native-constrained-amr` or `composite-nodal` solver, four MPI ranks,
one fixed central refinement patch, and an empty box filled with solar
wind. There is no sphere. Keep the existing comoving current, prescribed
magnetic boundary, characteristic field closure, all six reservoir faces
and Gauss particle relocation off. The [case generator](../../../test/particle_population/phase5_cases.py)
writes complete paired inputs. Use a normal MPI-only lunar executable.

```sh
out=$(mktemp -d "$PWD/test_output/gc_pic/pc5-decks.XXXXXXXX")
/usr/bin/python3 -B test/particle_population/phase5_cases.py "$PWD/amps" "$out" \
    --steps 2 --thermal warm cold --arms baseline downstream --dry-run
cat "$out/native-warm-8301-downstream/run.in"
```

For a continuous intervention use the following two blocks together.
Replace any previous AMR block. Set `body = off`, `base_cells = 16`,
`box_width_km = 13584`, `refined_width_km = 6792`,
`markers_per_fine_cell = 8`, `step_s = 0.1` and
`wind_km_s = -300 0 0` in the lunar setup. Omit any sphere material
block and leave the offline particle recorder disabled.

```ini
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = adaptive
population_backend = phase-space
population_action = merge-only
population_species = ions
population_scope = downstream-coarse
target_policy = level
base_particles_per_cell = 27
merge_method = charge-diagonal
merge_old = 16
merge_new = 15
merge_tries = 3
merge_ratio_max = 4
#end amr

#begin population_experiment: ecsim
mode = continuous
#end population_experiment
```

Omitting the experiment block selects ordinary operation. If present
it requires exactly one `mode` assignment, with no implicit value.

| Mode | AMR policy | Effect |
|---|---|---|
| `baseline` | `none` and only the two weight keys | Observe owner counts, physical weights and the next field response on C16. Make no edits or population draws. |
| `continuous` | Adaptive block above | Attempt a merge after every completed exchange, before the next field preparation. |
| `impulse` | Same adaptive block | Stop editing after the first push that removed any ion anywhere. Continue the baseline census to measure propagation. |
| `uniform-control` | `none` and only the two weight keys | Use `base_cells = 32` and `refined_width_km = 0`. Reproduce the C16 order of floating-point additions when positioning incoming markers. Do not register the adaptive callback. |

The only wider live mask is `population_scope = downstream-lateral-coarse`.
It adds 1,120 lateral cells to the 512 downstream cells. A newly injected
ion counts toward the local inventory immediately but cannot enter a
merge until the next push. The trigger uses more than 40 eligible ions.
The 27-marker target sets this threshold, without forcing the controller
to attain 27. The physical launch still uses 64 ions per coarse cell and
eight per fine cell. Changing the method, species, group size, ratio or
these targets is outside this restricted comparison.

Inspect `population_wind_v1.tsv` for removals and inventory,
`population_wind_layers_v1.tsv` for the geographic distribution and
`population_next_response_v1-rN.tsv` for the deposit and operator
checks. The [paired procedure](../../../test/particle_population/phase5.md)
checks safety against an unchanged run. Neither the transaction count nor
the number of removed markers measures wall-time savings.

#### 8. Absorbing sphere experiment

**Experimental, MPI only.** Start from the [60 s lunar deck](../../../input/test/moon-plasma-nightly.in).
Use the C16 mesh and field conditions of section 7. Set `body = on` and
`radius_km = 1737.4` in the existing `lunar_wind: setup` block. Use one
explicit material block and one experiment block. For a repeated edit,
replace the existing `amr: ecsim` block with the adaptive block from
section 7 and use the following settings.

```ini
#begin material: sphere
particle_boundary = absorb
particle_geometry = trajectory
relative_permittivity = 1
#end material

#begin population_experiment: ecsim
mode = sphere-continuous
#end population_experiment
```

| `mode` | Required population setting | Effect on each push |
|---|---|---|
| Omit the entire experiment block | `none` | Ordinary absorber. Transport and surface collection remain active. |
| `sphere-baseline` | `none` with conservative neighbor exchange | Count arrivals, hits and live markers and audit the next response without proposing a merge. |
| `sphere-continuous` | Adaptive block in section 7 | Attempt charge-diagonal ion merging after exchanges on every push. |
| `sphere-impulse` | Same adaptive block | Stop merging globally after the first push with one or more removals. Keep the census active. |

With the adaptive block use `population_scope = downstream-coarse` for the
512 outlet cells or `downstream-lateral-coarse` to include the 1,120 side
cells. The impulse study uses the first scope. The solver rejects a sphere
with a body-free experiment mode. It also refuses an endpoint absorber,
a reflecting surface, a different radius, particle recording, hybrid
OpenMP, native laboratory current, shadow solves or Gauss relocation on
these cards. The ordinary OFF trajectory can run the separate charge
recorder. The recorder and live controller must never own a marker at
the same time.

A cell above the count threshold can still retain all its markers.
For each candidate group, the diagonal method compares the thermal
energy about the weighted mean velocity with the total kinetic energy
in the solver frame. It skips a group at or below a ratio of
$2^{-52}$, including a beam in which all velocities coincide. This
fixed numerical guard acts before the weight solve. It has no input
key and leaves cold populations near rest eligible when their velocity
spread is resolved. See the [formula and numerical motivation](../particle_population/README.md#resolving-peculiar-energy-in-a-drifting-ion-group).

Generate matched decks for both solvers without launching MPI.

```bash
out=$(mktemp -d "$PWD/test_output/gc_pic/pc6-decks.XXXXXXXX")
/usr/bin/python3 -B test/particle_population/phase5_cases.py "$PWD/amps" "$out" \
    --sphere --steps 2 --seeds 8054 --thermal warm cold \
    --arms ordinary baseline downstream lateral impulse --dry-run
cat "$out/nodal-warm-8054-downstream/run.in"
```

Check for `WIND_POPULATION_SPHERE` reporting 7,680 leaves and 4,096
protected fine cells. All charge-store cells and their constrained corner
masters must be disjoint from every edit. A surviving ion can change
weight. Its later impact contributes that weight to the surface, so a
count of deleted markers cannot supply a collection rate. Compare
`WIND_SPHERE_STEP` and `surface-*.csv` with the live counts, weights and
reservoir fluxes. See the [experiment instructions](../../../test/particle_population/phase6.md)
for the paired runs and the [surface checks](../../../test/particle_population/phase6_surface.md).
The retained charge is measured. Its electrostatic feedback remains off
in this experiment.

**Integrating another driver.** SW-1 can read the runtime AMR block
alongside its other options. A driver with a dedicated file calls
`AMRPolicies::ConfigureFromFile(path)` collectively after MPI initialization
and before the first mover sweep. A driver with its own input registry
can use `ParseBlock`, `BroadcastSettings` and `Configure` in that order.
The live configuration guard still applies. See the
[AMR policy API](amr_policies.h) and
[numerical design](BOUNDARY_AND_AMR_POLICY_DESIGN.md#6-fixed-hierarchy-particle-sampling-and-owner-exchange).

## Bounded AMR OpenMP development controls

The production ECSIM library provides the bounded execution policy in
[bounded_openmp.h](bounded_openmp.h) and [bounded_openmp.cpp](bounded_openmp.cpp).
The `--bounded-wind -i` driver reads it from a `bounded_openmp: ecsim`
block. It applies to the linked `native-constrained-amr` and
`composite-nodal` methods. Ordinary native ECSIM can select threaded
AMPS GMRES through its linear solver input. Its assembly and particle
deposit use the ordinary native path.

### Build and launch a hybrid case

Use the host scalar Lapenta2017 build with NORM units, a fixed nonperiodic
AMR hierarchy, a global timestep, and conservative species-local
particle weights. The example decks use unsplit particles. The hybrid
build requires thread-unique temporary particle lists, OpenMP block
splitting, particle tracking off, and execution-time load balancing off.
The `--bounded-wind` driver additionally expects 4³ cells per AMR
block. For the sphere fixture, enable the internal boundary. This
policy covers the bounded linked advance and its ordered absorber on a
fixed hierarchy.

In a private AMPS build tree with its ordinary SHARE dependency
installed, configure the full-orbit test with OpenMP. The bounded
fixture requires a few changes to the generated compile-time deck.
Add `InternalBoundary=on`, `define AMPS_LINKED_COCHAIN_PUSH _PIC_MODE_ON_`
and `define _PIC_DYNAMIC_LOAD_BALANCING_MODE_ _PIC_DYNAMIC_LOAD_BALANCING_PARTICLE_NUMBER_`
to its `#General` block. Set the following values before building.

```sh
./Config.pl -application=test/fo-application-screen-norm -openmp=on -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice
sed -i -e 's/BlockCells=16,16,8/BlockCells=4,4,4/' \
  -e 's/MeshType=uniform /MeshType=non_uniform /' \
  -e 's/ParticleWeightMode=SpeciesGlobalParticleWeight/ParticleWeightMode=SpeciesLocalParticleWeight/' \
  -e 's/^\( *define _PIC_BC__PERIODIC_MODE_ *\)_PIC_BC__PERIODIC_MODE_ON_/\1_PIC_BC__PERIODIC_MODE_OFF_/' \
  fo-application-screen-norm.input
make -j6 amps
```

The runtime examples enable T1, T2 and four AMPS GMRES workers per rank.
Choose [constrained native](../../../input/test/ecsim-method/native-constrained-amr-openmp.in)
or [composite nodal](../../../input/test/ecsim-method/composite-nodal-bounded-openmp.in).
With absolute paths to the executable and deck in `AMPS_EXE` and
`CASE_IN`, start from a fresh run directory. This Open MPI example
reserves eight physical cores and runs two steps of the C16 sphere
fixture.

```sh
mkdir -p PT/plots
export OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close
export OMP_DYNAMIC=false OMP_MAX_ACTIVE_LEVELS=1
mpiexec -n 2 --map-by slot:PE=4 --bind-to core --report-bindings \
  "$AMPS_EXE" --bounded-wind -i "$CASE_IN" mixed-body 16 2 .1 fine 8054
```

The mover uses `OMP_NUM_THREADS`. Local deposit, gather and operator
regions use `field_threads`. Arnoldi projections use `gmres_threads`
in the separate linear solver block. The regions finish before the
next region or collective, so reserve enough cores per rank for the
largest requested team. All calls to MPI are made by the initiating
thread under `MPI_THREAD_FUNNELED` or greater support.

### Select phase policies

The following `bounded_openmp: ecsim` block enables T1 and T2 for
constrained native AMR. For composite nodal use `assembly = serial`
and keep `curl = packed` when the operator is threaded.

```ini
#begin bounded_openmp: ecsim
  mode = hybrid
  deposit = cells
  gather = samples
  operator = threaded
  assembly = threaded
  field_threads = 4
  mover = cells
  shape = compact
  curl = packed
  diagnostics = summary
#end bounded_openmp
```

| Key | Selection and effect |
|---|---|
| `mode` | `hybrid` enables the qualified bounded OpenMP path. `reference` requires one mover worker, serial field phases and `mover = blocks`. |
| `deposit` | `cells` enables T1's current and response deposition. Workers own whole cells, then publish the source via a fixed-order scatter to field masters. `serial` executes the reference deposit. |
| `gather` | `samples` enables T1's midpoint-field gather to disjoint particle samples. The initiating thread accumulates the work terms in particle order. Default `serial`. |
| `operator` | `threaded` applies T2 to native sparse block rows after the input halo is ready. For composite nodal it uses packed forward curl, its ordered transpose and the factored plasma response. `serial` executes the reference action. |
| `assembly` | `threaded` assembles constrained native's numerical 3×3 blocks by destination. MPI exchanges use the existing merge order. Default `serial`, required for composite nodal. |
| `field_threads` | Positive team size per MPI rank. Omission inherits the mover team size. A threaded field phase requires at least two field workers. |
| `mover` | `blocks` or `cells` selects the mover's OpenMP work partition. `cells` balances by particle count over cells in the local sweep. |
| `shape`, `curl` | `compact` and `packed` select optimized storage. Each defaults to `ordered-map`. |
| `particle_order` | `exchange` by default. `sorted` selects deterministic receive order for a bitwise witness. |
| `field_partition` | `replicated` by default. `distributed` splits the curl, its transpose, the nodal magnetic projection and the comoving drift filter across MPI ranks, then gathers the full vectors. Results are bitwise identical. Native constrained AMR with `curl = packed` and `operator = serial` only. `owned` runs the whole field step on each rank's owned entries and ghosts, with point-to-point halos and folds instead of gathers; no full-length vector remains. Bitwise equal to `distributed` with `field_sums = owner`. Requires `field_sums = owner` and the production lunar wind configuration (native constrained AMR, comoving current, mixed 2:1 drift chart, characteristic fields, two or more ranks); other settings are refused by name. |
| `field_sums` | `allreduce` by default. `ordered` replaces the source, response and moment Allreduces by a fixed-order owner sum. Reproducible, but not bitwise equal to `allreduce`. `owner` adds owner-blocked sums for the six scalar sums of the field step (norms, works, energy change, face works) and builds the owned field layout with its self-tests. Reproducible; equal to `ordered` to rounding level. Both require `field_partition = distributed` or `owned`; `owned` requires `owner`. |
| `diagnostics` | `summary` is useful for elapsed-time comparisons. `trace` adds per-phase times and `witness` adds the detailed numerical records. |

The five keys `mode`, `operator`, `deposit`, `mover` and
`diagnostics` are required when the block is present. Omission of the
block uses the driver's reference settings. To isolate T1 or T2, turn
one phase on at a time and keep the rest serial. Set
`OMP_NUM_THREADS=1` with `field_threads=4` to hold the mover fixed.
Set `gmres_threads=1` to hold GMRES vector arithmetic on one worker
while profiling T1/T2. T1/T2 also work with the SHARE backend. To
isolate GMRES instead, leave the T1/T2 phases serial and vary only
`gmres_threads`. For an MPI-only reference build, use `-openmp=off`
and the `reference` policies.

Check the `BOUNDED_OPENMP` receipt on every rank for the selected
phases, `field_workers` and mover setting. `ECSIM_GMRES_OPENMP`
reports the GMRES team check. `ECSIM_GMRES_V1` reports the backend
and workers observed in the solve. Use the same rank bindings,
particle loading, solver tolerance and diagnostics level in the
performance comparison.

An application with its own runtime parser can call
`BoundedOpenMP::ParseBlock` on rank zero, then
`BoundedOpenMP::BroadcastSettings` and `BoundedOpenMP::Configure`
collectively. Call them after MPI startup and before enabling the
bounded advance. The application supplies its normal field initialization,
particle source, wall conditions and ordered absorber callbacks.

Hybrid workers read the fixed owner-weight publication and claim each
particle's prepared fields once. The particle mover retains its normal
absorption decision and deletes each absorbed marker before its slot can be
reused. Exchange returns released slots to the hybrid free lists in
round-robin order. This bookkeeping consumes no random numbers from the
plasma loader. A worker saves the signed charge, represented weight and contact
location before deletion. The initiating thread replays the hits in launch
order. For trajectory absorption the centre-CIC store receives each hit at
its contact. For endpoint absorption the replay updates the signed collection
ledger. The retained store continues to use the normal MPI completion and
does not feed back into the field equation in this fixture.

Use `diagnostics = trace` for per-rank elapsed times and call counts.
The timers are inclusive, so a sum of all reported phases double counts work.
Use `diagnostics = witness` for the same timers and cell histories at every
step. The witness also saves both magnetic time levels, midpoint and updated
corner E, and both body-charge slots keyed by physical cell. Use `summary`
for wall-time comparisons.

### Compact particle shapes and packed field curl

The optimized bounded advance has two independent storage options for
`native-constrained-amr` and `composite-nodal` in the `--bounded-wind -i`
driver. Each defaults to `ordered-map` when its key is omitted. Enable both
to reproduce the combined optimization, or select one to measure its cost
separately. With serial field phases, the initiating MPI thread performs
both operations. In `mode = hybrid`, the field worker options above use
the same storage layouts.

| Runtime key | Default | Optimized value | Work affected |
|---|---|---|---|
| `shape` | `ordered-map` | `compact` | Forms the particle interpolation weights used to scatter the raw mass and momentum moments and to gather the midpoint electric field for the mover. Reuses indices and scratch instead of constructing an ordered map for each marker at each of these sites. |
| `curl` | `ordered-map` | `packed` | Applies the corner-to-centre curl and its volume-weighted transpose using contiguous arrays of row offsets, indices and coefficients. Applies to the physical field operations in both solvers and to the composite-nodal GMRES action. |

#### Select the optimized storage in the runtime file

Save the following as `nodal-optimized.in` and pass it to the bounded
wind driver. Add the storage keys to the existing `bounded_openmp: ecsim`
block if the file already has one. The five execution keys shown below
alongside the storage keys are required when that block is present.
`particle_order` is optional and defaults to `exchange`.

```ini
#begin ecsim_method: full_orbit
  method = composite-nodal
#end ecsim_method

#begin amr: ecsim
  weight_transport = conservative
  weight_exchange = neighbors
  particle_population = none
#end amr

#begin bounded_openmp: ecsim
  mode = reference
  operator = serial
  deposit = serial
  mover = blocks
  diagnostics = summary
  particle_order = exchange
  shape = compact
  curl = packed
#end bounded_openmp
```

For constrained native ECSIM, append that same `bounded_openmp: ecsim`
block to the supplied native deck. It already selects
`method = native-constrained-amr`, the bounded-relative current, conservative
weight transport and the native GMRES budget. Keep `compare_reference = off`
for timing. The extra native reference solve is useful in a verification
run. The driver supplies the composite-nodal solve settings internally.
Use the `native_source: ecsim` and `linear_solver: ecsim` blocks with the
constrained native deck. [Native runtime deck](../../../input/test/ecsim-method/native-constrained-amr-wind.in)

Use the bounded CPU full-orbit build with the Lapenta2017 mover, a fixed
nonperiodic 2:1 hierarchy, a global timestep, and conservative unsplit
particles. With an absolute executable path in `AMPS_EXE`, run this command
from a fresh output directory containing the runtime file. The arguments
select the 16³ base mesh and its refinement patch around the sphere,
100 steps of 0.1 s, fine-weight loading and seed 8054. For the native arm,
pass the corresponding native runtime file to the same command.

```bash
mkdir -p PT/plots
OMP_NUM_THREADS=1 mpiexec -n 8 "$AMPS_EXE" \
  --bounded-wind -i nodal-optimized.in mixed-body 16 100 .1 fine 8054
```

For a hybrid run, select `mode = hybrid` in a qualified hybrid build
and use `mover = cells` or `mover = blocks` with the desired worker
count and binding. Keep `operator = serial` and `deposit = serial`.
For the original-storage control, use `shape = ordered-map` and
`curl = ordered-map` with the same method, build, input, worker layout
and diagnostics. Check the startup `BOUNDED_OPENMP` receipt for the
effective shape, curl, worker count and mover. The method receipt
`ECSIM_NATIVE_CONSTRAINED_AMR_V1` or `ECSIM_COMPOSITE_NODAL_V1`
identifies the field solve.

#### How the optimized advance computes the same operators

For a leaf, $P$ maps independent electric master nodes to its eight corners,
including the hanging-node constraints at the refinement interface.
The trilinear CIC weights $S_p$ depend on the marker's position and give
the master-node interpolation $H_p=S_pP$. With compact shapes, preparation
stores the leaf's sorted master keys and the trace terms that contribute
to each slot. Each call recomputes the eight CIC weights at the supplied
particle position, clears the reusable scratch, and evaluates
$H_{pi}=\sum_c (S_p)_c P_{ci}$. The terms accumulate in the original
corner and trace order, and the resulting slots are visited in sorted
master order. Several hanging corners can contribute to the same slot.
Prescribed wall nodes and zero weights are retained.

The raw drift calculation scatters $m_p W_p H_{pi}$ for mass and
$m_p W_p H_{pi}\mathbf v_p$ for momentum, where $m_p$, $W_p$ and
$\mathbf v_p$ are the particle mass, represented weight and velocity.
The existing MPI sum, velocity division and directional smoothing then
give the comoving velocity used by the relative current. After the field
solve, the particle gather evaluates $H_p e_{1/2}$ and adds the prescribed
electric field to obtain the midpoint force sample. The current and
particle-response deposit still use the existing corner gathers and
36 unordered corner-pair blocks.

For the field operations, $L=CP$ is the leaf curl with the hanging-node
constraints already folded into its coefficients. Packed storage copies
those coefficients and master component indices into arrays in leaf,
component and index order. If $V_B$ is the diagonal matrix of physical
leaf volumes, the forward pass applies $Le$ and the transpose pass
accumulates $(L_{ri}V_{B,r})b_r$ into the corresponding master component
for each stored entry. This preserves the pairing
$b^T V_B Le=e^T L^T V_B b$ used by the midpoint field-work check.
Composite nodal uses the packed passes in the factored curl term
$L^T V_B L$ of its repeated electric operator application. Constrained
native ECSIM retains its assembled distributed electric matrix. Its
packed passes evaluate the right-hand side, the factored residual check
and the Faraday update. Both layouts use the same field unknowns,
particle coupling and convergence certificate as their ordered-map
controls. Storage is constructed at setup. The fixed-layout check
refuses changes in topology, leaf ownership or timestep while the
bounded advance is active. [Storage implementation](bounded_field_storage.h) · [Field advance](bounded_composite_nodal.cpp)

#### Verification and measured cost

For a bitwise comparison, use `diagnostics = witness` and
`particle_order = sorted` in both arms. The witness compares selected
shape and curl calls against the original traversals on the same inputs
and records each step's physical field slots and ordered particle digests.
The `ECSIM_BOUNDED_STORAGE` receipt reports allocated plan bytes and
actual shape and packed curl call counts. Sorted exchange controls the
order of particle lists before the next deposit. With ordinary exchange,
MPI message arrival can affect that order and change later deposits in
their last bits. Use `diagnostics = summary` and normal exchange in
both arms for the timing configuration shown above.

Both methods reproduced their 100-step C16 sorted histories with bitwise
agreement in the stored fields and matching ordered particle digests.
The linked C32 verification covered two steps. In the local 100-step C16
sphere case, enabling both options at eight MPI ranks with one worker per
rank reduced launch-to-exit time from 21.71 to 12.87 s for constrained
native ECSIM and from 126.72 to 38.18 s for composite nodal. The two plans
used about 11.9 MiB per rank at C16 and 83.0 MiB per rank at C32. The times
are diagnostic measurements from the workstation. Formal performance
qualification calls for clean repeated pairs. [Test and timing evidence](../../../test_output/gc_pic/bounded-field-optimization.Xq9LrPdK/REPORT.md) · [Detailed numerical design](README.md#compact-interpolation-and-curl-storage-on-bounded-fixed-amr)
