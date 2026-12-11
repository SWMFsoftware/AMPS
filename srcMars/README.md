# srcMars: hot oxygen and hot carbon in the Martian upper atmosphere

`srcMars` is the AMPS application for hot (suprathermal) neutral atoms in the
Mars thermosphere and exosphere. It traces test particles of one hot species,
**O** or **C**, through a fixed background atmosphere (M-GITM) of O, CO₂, N₂
and CO. Particles are born from photochemical source reactions, collide with
the background gas, feel Mars gravity, and either thermalize, fall back or
escape.

This file describes how the code is organized, how a run is configured and
which parts are chosen at build time or at run time. §8 is a step-by-step
manual for extending the model with new data, reactions, collision partners
and tracked species. Status, open questions and verification evidence are
kept in [STATUS.md](STATUS.md); the regression tests are described in
[test/README.md](test/README.md).

## Contents

1. [Quick start](#1-quick-start)
2. [Code map](#2-code-map)
3. [What happens in a run](#3-what-happens-in-a-run)
4. [Build time and run time](#4-build-time-and-run-time)
5. [The runtime input](#5-the-runtime-input)
6. [The Hot C model library](#6-the-hot-c-model-library)
7. [Data files](#7-data-files)
8. [Manual: extending the model](#8-manual-extending-the-model)
9. [Testing and qualification](#9-testing-and-qualification)
10. [Known limitations](#10-known-limitations)

---

## 1. Quick start

A build compiles one tracked species. O and C need separate build trees,
because the species list and the body radius are compiled in (§4).

```sh
# Hot C: every reaction, spectrum and cross-section set is in this executable.
./Config.pl -application=test/Mars-Hot-Carbon -spice-path=nospice -spice-kernels=nospice \
            -amps-test=on -openmp=off -model-data-path=$PWD/data/input/Mars/MGITM_HotC
make -j8 amps
mpirun -np 4 ./amps -i input/test/mars-hot-carbon.in -case pdco

# Hot O (separate checkout or build tree)
./Config.pl -application=test/Mars-Hot-Oxygen -spice-path=nospice -spice-kernels=nospice \
            -amps-test=on -openmp=off -model-data-path=$PWD/data/input/Mars/MTGCM_equinox_SL
make -j8 amps
mpirun -np 4 ./amps -i input/test/mars-hot-oxygen.in -case o2p-dr-permax2
```

Command line of the executable:

```text
amps -i FILE.in -case NAME [--check-input] [--source-cache DIR]
```

* `-case NAME` selects one `#begin case: NAME` block of the active species.
  An unknown or missing case stops the run before the mesh is built.
* `--check-input` resolves and verifies the input (keys, tables, file hashes)
  and stops. Use it after every change to an input deck.
* `--source-cache DIR` stores the initialized cell source rates and reuses
  them in later runs whose resolved input is identical (§3, step 5).

`-amps-test=on` builds the nightly-test configuration: 100 iterations
(`maximum_time_steps` in the `.in` applies in every build), the debugger on,
particle-number load balancing and the output `PT/plots/test_Mars.dat`. Leave
it out for production builds.

The Hot C data tables are not in git. They are written once from the
authorized handoff (§7):

```sh
python3 -B srcMars/C/tools/import_hotc_handoff.py HotC_handoff data/input/Mars/MGITM_HotC/tables
```

In the data checkout the 18 large tables (C–O, C–CO₂ and the EID cubes)
are kept gzip-compressed as `*.tbl.gz`. The deck reads the `.tbl` files,
and its SHA-256 values are those of the unpacked tables. The nightly Hot C
entries unpack them beside the `.gz` files, which are kept, before
building. A table is rewritten only when it is missing or older than its
`.gz`. Outside the nightly, unpack them once:

```sh
gunzip -k data/input/Mars/MGITM_HotC/tables/*.tbl.gz
```

No other preparation is needed: there is no staging step before the build.

---

## 2. Code map

| File | Role |
|---|---|
| `main.cpp` | Program entry: reads the runtime input, builds the mesh, initializes sources, time steps and weights, runs the time loop and writes output. |
| `Runtime.h`, `Runtime.cpp` | Runtime input: command line, `.in` parsing and checking, case resolution, dataset and table resolution with SHA-256 checks, resolved-input digest. Fills `ReplaySettings` (`newMars::Settings()`). |
| `Mars.h`, `Mars.cpp` | Application glue: background atmosphere fields (`O`, `CO2`, `CO`, `N2`, `O2p`, `E`, `Te`, `Ti`, `Tn`, winds, `COp`), `ReadMTGCM()`, `Init_AfterParser()`, cell source integration `SpeciesProductionRateCaluclation()`, local time step, gravity, the injection wrapper `HotAtomProduction_wrapper()`, sampling and output. |
| `BackgroundAtmosphere.cpp` | AMPS background-atmosphere callbacks: neutral densities by background index, collision cross sections and majorants, scattering angles, thermalization. Dispatches to `Carbon::` for a C projectile. |
| `SourceCache.cpp` | Optional cache of the initialized cell source rates and bounds (`--source-cache`); also the restore path for rows computed by `SourceBalance.cpp`. |
| `SourceBalance.cpp` | Cost-balanced cell source integration over all ranks (`source_balance`, §3 step 5). |
| `AtmospherePoint.h` | `cAtmospherePoint`: one sample position whose coordinates, grid cell and field values are computed once and shared by every lookup there; bitwise equal to separate `Interpolate` calls. |
| `RateCoefficient.h/.cpp` | Library of recombination rate coefficients α(Tₑ) (Mehr, Hodges, Peverall for O₂⁺; Rosen, Cloutier, Mitchell for CO⁺) and user-defined laws; see [doc/recombination-rate-coefficients.md](doc/recombination-rate-coefficients.md). |
| `O/Oxygen.cpp` | Hot O source: O₂⁺ + e → O + O. Rate, paired-particle injection `HotOProduction()`, recoil energies. |
| `C/Carbon.h/.cpp` | Hot C model library: reaction registry, `Prepare()`/`Initialize()`, source rate `Rate()`, product velocity `Velocity()`, collision dispatch, injection `HotCProduction()`. |
| `C/Recombination.cpp` | CO⁺ + e → C + O rate with the handoff's electron-density corrections. |
| `C/Tables.h/.cpp` | Hot C table schema, file reader and inline reader (§6.3). |
| `C/PhotonSpectrum.h` | Photochemical spectrum sampler (`cPhotodissociation`), from the handoff. |
| `C/EIDSpectrum.h` | CO₂ electron-impact dissociation model (`cEID`): frequency on an altitude × SZA grid with a fitted tail above 300 km, local energy spectrum. From the handoff. |
| `C/CollisionCO.h` | C–O elastic scattering (Bop & Gacesa), from the handoff. |
| `C/CollisionCCO2.h` | C–CO₂ elastic scattering, from the handoff. |
| `C/tools/import_hotc_handoff.py` | One-time converter of the handoff headers into runtime tables (§7). |
| `MTGCM.h`, `m-gitm.h` | Readers and interpolators for the MTGCM/M-GITM atmosphere files (`cDataSetMTGCM`, `cDataSetMGITM`). Inside the grid the lookup returns the sample of the grid node below the point: its interpolation weights are zero, as in the historical AMPS code (also in `srcVenus`, `srcExo`). |
| `MarsBackgroundAtmosphereFox.*`, `EnergyGridFox.h` | Fox analytic atmosphere (alternative to M-GITM; not used by the tests). |
| `DifferentialCrossSection*.h`, `ForwardScatteringCrossSection.h`, `Kharchenko-2000-fig-3.h`, `NewOCO2-2.5eV-v03.h`, `O/collisions/` | O–O and O–CO₂ cross sections used by hot O. |
| `Mars.dfn` | Application macros (`_MARS_BACKGROUND_ATMOSPHERE_MODEL_`, escape counting, …). |
| `makefile` | Objects of the application library. |
| `test/` | Regression drivers and stand-alone tests (§9). |
| `doc/` | Design documents: hot-corona integration, runtime reaction selection, recombination rate coefficients. |

Build decks (`.conf`) and runtime decks (`.in`) live in `input/test/`:
`mars-hot-oxygen.conf/.in`, `mars-hot-carbon.conf/.in`, `mars-merged-oc.conf`.

---

## 3. What happens in a run

The order matters when adding code, because each step can use only what the
previous ones prepared.

1. **Runtime input** (`main.cpp` → `newMars::LoadSettings`, `Runtime.cpp`).
   The `.in` is parsed, the case of the active species is resolved, datasets
   and tables are located under the data root and their SHA-256 is checked
   on rank 0. All ranks compare the digest of the resolved input. Rank 0
   writes `mars.resolved.in`, the exact configuration of the run.
2. **Source preparation** (`Carbon::Prepare()`). The selected Hot C reaction
   loads its spectrum table and sets its speed limit. This runs before the
   AMPS callbacks are registered.
3. **AMPS initialization** (`PIC::Init_BeforeParser`, mesh construction). The
   spherical body of radius `_RADIUS_(_TARGET_)` and the AMR mesh of the
   `mesh` block are built.
4. **Model initialization** (`newMars::Init_AfterParser`, `Mars.h`).
   `ReadMTGCM()` loads the atmosphere fields the run needs. The O–O and
   O–CO₂ cross sections are prepared, and `Carbon::Initialize()` loads the
   C–O and C–CO₂ tables and builds the samplers.
5. **Cell source integration** (`IntegrateCellSource`, `Mars.cpp`). For
   every cell the source rate (`Carbon::Rate` or
   `ProductionRateCaluclation_HotO`) is integrated with Gauss–Legendre
   quadrature of increasing order until two orders agree to 1 %. Then a
   (n+1)³ point scan records the rate maximum, used to accept or reject birth
   positions, and the background-density extrema. This is the most expensive
   startup phase. With `source_balance = cyclic` (the default)
   `SourceBalance::Run()` integrates the cells of all ranks cooperatively in
   chunks of 32 dealt out in turn, then returns each rank its rows; the core
   restores them through the source-cache path. The rows are bitwise the
   same as with `off`, where each rank integrates its own cells; ranks with
   different numerics (mixed nodes) fall back to `off`. The log reports
   `Mars source initialization: MIN to MAX s per rank`. `--source-cache`
   stores the result.
6. **Time steps and weights.** The local time step uses the species' maximum
   product speed (`Carbon::MaximumSpeed()`, or the O recoil speed), and the
   particle weight uses `maxReferenceInjectedParticleNumber`.
7. **Time loop.** In each step, for every cell:
   * `HotAtomProduction_wrapper` calls `HotOProduction` or `HotCProduction`.
     These draw birth times from the cell rate. A birth position is accepted
     with probability rate/maximum. Velocities come from `Velocity()`: the
     parent's thermal velocity plus the recoil.
   * Particles move under gravity (`TotalParticleAcceleration`).
   * Collisions with the background gas use the callbacks in
     `BackgroundAtmosphere.cpp`.
   * Particles slower than the local background thermal speed are removed
     (thermalized). Particles leaving the domain are counted as escaping.
8. **Output.** Sampled densities, source rates and escape fluxes. In test
   builds this is `PT/plots/test_Mars.dat`. The log reports the total
   theoretical injection rate.

---

## 4. Build time and run time

| Fixed when building (`.conf`, `Config.pl`) | Chosen when running (`.in`, command line) |
|---|---|
| Tracked species (`SpeciesList=C`) and background species (`#BackgroundSpecies SpeciesList=O,CO2,N2,CO`), which fix array sizes and the indices `_C_SPEC_`, `_O_BACKGROUND_SPEC_`, … | Case: source reaction, rate law, spectrum, collision tables |
| Body radius (`DefineLocation … _MARS__RADIUS_` in the C deck; 3396 km default for O) | Atmosphere datasets and their SHA-256, Sun geometry |
| Debugger, load-balancing, time-step and weight modes, MPI/OpenMP | Mesh refinement shell, number of steps, random seed |
| Callback wiring (injection, acceleration, collision functions) | Startup maps, source cache |
| Model data path (`-model-data-path=DIR`) | File names relative to that path |

All Hot C reaction models and all table kinds are compiled into every build
that tracks C. Switching reaction, season, emission channel or cross-section
set needs no rebuild: it is a change of the `.in` or of `-case`.

---

## 5. The runtime input

The `.in` grammar is the common AMPS grammar (`src/general/input/amps_input.h`,
`src/INPUT_FILE.md`):

* `!` starts a comment.
* `\` at the end of a line continues it on the next line.
* `#begin KIND[: NAME]` … `#end KIND` delimits a block.
* `KEY = VALUE` sets a key, once per block.
* `#include FILE` inserts another file.

Keys and blocks a Mars owner doesn't know are errors, never silently
ignored.

```text
#begin run                      steps, seed, time-step mode
#begin mesh                     refinement shell
#begin body: mars               radius_m (checked against the build)
#begin application: mars
  active_species = C            O or C (one per run)
  data_root = model-data-path   relative file names resolve against -model-data-path
  startup_maps = off            off, on, or first-layer (PDCO2 map: 135 km layer only)
  source_balance = cyclic       optional: cyclic (default) or off (§3 step 5)
  #begin species: C
    loss_model = off
    collision_o = C-O-BopGacesa       ! species-level keys are inherited by
    collision_co2 = C-CO2-Gacesa      ! every case and may be overridden there
    #begin case: pdco                 ! selected with -case pdco
      environment = legacy-c-aeqmin
      reaction = co-photodissociation
      source_atmosphere = AEQMIN
      spectrum = PDCO-EQUMIN
    #end case
    ...
    #begin table: PDCO-EQUMIN         ! tables, inherited by every case
      kind = photon-spectrum
      file = tables/PDCO-EQUMIN.tbl
      sha256 = b07a710a...
    #end table
  #end species
  #begin environment: legacy-c-aeqmin
    ...                               ! Sun geometry, collision bath
    #begin dataset: AEQMIN            ! M-GITM file, its SHA-256 and frame
  #end environment
#end application
```

**Case resolution.** `-case NAME` takes the species block, removes all
`case` blocks and overlays the selected one. The case's keys replace
species-level keys of the same name, and its blocks merge with species-level
blocks of the same kind and name. A case can therefore add its own `table`
block or override `collision_o`.

**Hot C case keys.**

| Key | Required | Meaning |
|---|---|---|
| `reaction` | yes | Reaction model from the library (§6.1). |
| `environment` | yes | Name of an `environment` block: Sun geometry and the collision bath. |
| `source_atmosphere` | yes | Dataset name in that environment, used for the source and the background. |
| `spectrum` | photon and EID reactions | Name of a `table` block of the kind the reaction needs. |
| `rate_model` | recombination only | Rate-coefficient law, from the library or a `rate_coefficient` block. |
| `collision_o`, `collision_co2` | yes | Names of the C–O and C–CO₂ cross-section tables. |
| `loss_model` | yes | `off` for C. |
| `diagnostic_atmosphere` | PDCO₂ with `startup_maps = on` or `first-layer` | Dataset for the historical map. |

**The PDCO₂ startup map.** With `startup_maps = on`, PDCO₂ writes
`interpolation.dat` on rank 0 before the mesh is built: 500 layers of
300 × 300 points from 135 km to 1382.5 km (2.5 GB, about 90 s). The value is
the CO₂ density of `diagnostic_atmosphere` times a fixed 7.71·10⁻⁷ s⁻¹ from
the handoff, without shadow or altitude cutoff, so it is not the model
source. Its header declares one 300 × 300 zone. `first-layer` writes only
that first layer (90,002 lines), which holds the three points the nightly
check reads.

**What is recorded.** `mars.resolved.in` and the configuration SHA-256 in
the log contain the environment and the resolved case, including only the
tables that case uses. Declaring a new table therefore doesn't change the
digest, or the source cache, of existing cases. The log line
`Mars Hot C library: reaction …, spectrum …, C-O …, C-CO2 …` names the
selected elements.

---

## 6. The Hot C model library

### 6.1 Reactions

Registered in `Reactions[]` at the top of `C/Carbon.cpp`.

| `reaction =` | Process | Rate (m⁻³ s⁻¹) | Data |
|---|---|---|---|
| `co-photodissociation` | CO + hν → C + O | n(CO)·J outside the optical shadow | `photon-spectrum` table |
| `co2-photodissociation` | CO₂ + hν → C + O₂ | n(CO₂)·J outside the optical shadow | `photon-spectrum` table |
| `co-dissociative-photoionization` | CO + hν → C + O⁺ + e | n(CO)·J outside the optical shadow | `photon-spectrum` table |
| `cop-electron-recombination` | CO⁺ + e → C + O | α(Tₑ)·n(CO⁺)·nₑ, with the handoff's nₑ corrections | `rate_model` (no table) |
| `co2-electron-impact-dissociation` | CO₂ + e → C + O + O | n(CO₂)·J(altitude, SZA) | `eid-spectrum` table |

Product velocity: the parent's thermal velocity, drawn at the neutral
temperature (the ion-temperature profile for CO⁺), plus the M-GITM wind, plus
an isotropic recoil.

* Photon reactions: the recoil comes from the excess energy E of a bin drawn
  with probability proportional to its frequency, with two-body partition
  v = √(2E·m_partner / (m_C (m_C + m_partner))).
* EID: the energy comes from the local spectrum at the particle's altitude and
  SZA.
* Recombination: one of three branch energies, 2.90, 1.64 and 0.94 eV, with
  probabilities 0.761, 0.145 and 0.094.

### 6.2 Tables of the library

Every table delivered with the handoff is converted and declared in
`input/test/mars-hot-carbon.in`:

| Tables | Kind | Count |
|---|---|---|
| `PDCO-<season>` | `photon-spectrum` | 6 seasons: `APHMIN`, `APHMAX`, `PERMIN`, `PERMAX`, `EQUMIN`, `EQUMAX` |
| `PDCO2-<season>` | `photon-spectrum` | 6 |
| `CO_PI-<season>` | `photon-spectrum` | 6 |
| `EIDCO2-<season>-<emission>` | `eid-spectrum` | 4 seasons (`APHMIN`, `APHMAX`, `PERMIN`, `PERMAX`) × 4 emissions (`1279A`, `1329A`, `1561A`, `1657A`) |
| `C-O-BopGacesa` | `dcs-c-o` | 1 |
| `C-CO2-Gacesa` | `dcs-c-co2` | 1 |

The frozen nightly references use these combinations:

| Case | Spectrum |
|---|---|
| `pdco` | `PDCO-EQUMIN` |
| `pdco2` | `PDCO2-EQUMAX` |
| `pico` | `CO_PI-EQUMIN` |
| `eidco2-permax-1561a` | `EIDCO2-PERMAX-1561A` |
| `eidco2-permax-1657a` | `EIDCO2-PERMAX-1657A` |

The `-case` names and the references are unchanged. Every other table is
available but has no reference (§9).

### 6.3 Table kinds and their schema

The schema is in `Kinds()` in `C/Tables.cpp`. Units are part of the array
names.

| Kind | Arrays (element type, length) | Scalars | Checks |
|---|---|---|---|
| `photon-spectrum` | `wavelength_nm`, `frequency_s-1`, `excess_energy_eV` (double, equal lengths) | `total_frequency_s-1` | Frequencies ≥ 0. The declared total equals the sequential bin sum within 10⁻¹² relative. |
| `eid-spectrum` | `alt_centers_km` (double, 80), `sza_centers_deg` (double, 18), `e_centers`, `delta_e`, `excess_e` (float, 200), `freq_flat` (float, 80·18·200, index `(alt·18+sza)·200+bin`) | none | Lengths |
| `dcs-c-o` | `energy_eV` (77), `angle_deg` (1801), `tcs_m2` (77), `dcs_m2_sr` (77·1801, energy-major), all double | none | Grid spans 0.01–5 eV and 0–180° |
| `dcs-c-co2` | `energy_eV` (41), `angle_deg` (n), `dcs` (n·41, angle-major), all double | none | Lengths. The DCS unit isn't stated in the handoff and is used without conversion. |

The photon rate uses the declared total and the energy sampler uses the
bins. The 10⁻¹² check keeps the two consistent. All 18 delivered spectra
pass it; the largest difference is 9.4×10⁻¹⁴, for CO_PI-EQUMAX.

### 6.4 Two ways to give a table

**As a file**, for any size:

```text
#begin table: PDCO-PERMAX
  kind = photon-spectrum
  file = tables/PDCO-PERMAX.tbl      ! relative to the data root; absolute paths allowed
  sha256 = 8a90c7571a6d2a795171dbab51736977fe130d6fd983e8d2720e7c86f32907a3
#end table
```

The SHA-256 is required and checked before the run starts. Compute it with
`sha256sum FILE`.

**Inline**, for short spectra and experiments. The keys are the kind's
arrays and scalars. Values are separated by commas or blanks, and `\`
continues a line. `source`, `reference`, `units` and `note` are allowed as
free text.

```text
#begin table: my-pdco-test
  kind = photon-spectrum
  source = illustrative two-bin spectrum, not physical data
  total_frequency_s-1 = 1.0e-06
  wavelength_nm    = 85.0, 95.0
  frequency_s-1    = 4.0e-07, 6.0e-07
  excess_energy_eV = 2.0, 1.0
#end table
```

An inline table has no `file` and no `sha256`. Its values are part of the
resolved input and its digest, and they are parsed during `--check-input`.

### 6.5 Table file format

```text
# AMPS Mars Hot C table
# format = 1                          required
# kind = photon-spectrum              required; must match the input's kind
# name = PDCO-EQUMIN                  any further "# key = value" lines are metadata
# total_frequency_s-1 = 1.231405400000e-06     scalars of the kind are metadata lines
# a comment line has no " = "
@array wavelength_nm double 12        NAME TYPE COUNT; TYPE as in the schema
52.5 57.5 62.5 67.5 72.5 77.5 82.5 87.5
92.5 97.5 102.5 107.5
@array frequency_s-1 double 12
...
```

Tokens are C numeric literals, parsed with the compiler's rounding:

* a token with an `f` suffix is rounded directly to float;
* any other token is rounded to double, then converted to the array's type.

A table converted from a C header therefore holds exactly the bits the
compiler stored, as gate T1 shows (§9). The reader reports the file and
line of every error:

* unknown, missing or duplicate arrays;
* a wrong element type;
* a count mismatch;
* a bad literal;
* a missing scalar;
* a kind that differs from the input's.

---

## 7. Data files

| What | Where | In git |
|---|---|---|
| M-GITM atmospheres for C (`MGITM_*_{AEQMIN,AEQMAX,PERMIN,PERMAX,APHMIN,APHMAX}.dat`) | `data/input/Mars/MGITM_HotC/` | No (SWMF_data) |
| PERMAX2 atmosphere for O and the PDCO₂ map | `data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat` | No |
| Hot C tables (36 files, 82 MB unpacked; 18 stored as `.tbl.gz`) | `data/input/Mars/MGITM_HotC/tables/` | No; restricted |
| Original handoff (Y. Lee) | `HotC_handoff/` | No; restricted |
| Frozen references | `output/test_Mars-HotO/`, `output/test_Mars-HotC/<case>/` | No (SWMF_data) |

`data` is a link into the SWMF_data checkout. The handoff data are
restricted: the derived code is committed with approval (decision D1 of
[doc/runtime-reaction-selection-proposal.md](doc/runtime-reaction-selection-proposal.md)),
but the tables must not be committed to the AMPS repository.

`C/tools/import_hotc_handoff.py HANDOFF OUTPUT`:

1. checks the SHA-256 of every handoff file it reads against the values
   pinned in the script;
2. selects each seasonal block of the photon headers by its
   `#if …_ACTIVE_CASE == …_CASE_<SEASON>` guard, and the declared total from
   that block's `Sum of all … Frequency weights` comment;
3. copies every literal verbatim;
4. prints the name, kind, file and SHA-256 of each table, the values to put
   in the `.in`.

It never runs during a build or a test.

---

## 8. Manual: extending the model

### 8.1 Which recipe?

| You want to … | Code change? | Recipe |
|---|---|---|
| Use another season or emission channel of the delivered data | No | [8.2](#82-recipe-a-select-another-library-element) |
| Add a new spectrum (another solar condition, a corrected data set) for an existing reaction | No | [8.3](#83-recipe-b-add-a-spectrum-or-cross-section-set) |
| Add new C–O or C–CO₂ cross sections on the same grids | No | [8.3](#83-recipe-b-add-a-spectrum-or-cross-section-set) |
| Use another recombination rate coefficient | No | [8.4](#84-recipe-c-add-a-recombination-rate-coefficient) |
| Add a new Hot C source reaction (new parent, mechanism or energy partition) | Yes, in `C/Carbon.*` | [8.5](#85-recipe-d-add-a-hot-c-reaction-model) |
| Add a new kind of table (new grid or quantity) | Yes, in `C/Tables.cpp` and the consumer | [8.6](#86-recipe-e-add-a-table-kind) |
| Add a background gas as a collision partner or parent (e.g. Ar, H₂O) | Yes: `.conf`, `BackgroundAtmosphere.cpp`, `Mars.h`, `Carbon.cpp` | [8.7](#87-recipe-f-add-a-background-species) |
| Track a new hot species (e.g. hot N, hot H) | Yes: new module, `.conf`, every species switch | [8.8](#88-recipe-g-add-a-tracked-species) |

Recipes A to C change only input and data. They are safe to try: the
existing cases and their references are untouched as long as you add new
cases instead of editing the existing ones.

In every recipe:

* run `--check-input` first;
* never edit a frozen case or reference to make a new result fit;
* record what you changed in `STATUS.md`.

### 8.2 Recipe A: select another library element

Example: PDCO with the perihelion-maximum spectrum, in the PERMAX
atmosphere.

1. Copy an existing case in `input/test/mars-hot-carbon.in` (or in your own
   copy of the deck) and give it a new name:

   ```text
   #begin case: pdco-permax
     environment = legacy-c-permax
     reaction = co-photodissociation
     source_atmosphere = PERMAX
     spectrum = PDCO-PERMAX
   #end case
   ```

2. Pick the environment, atmosphere and spectrum together. The code doesn't
   check that the season of a table matches the atmosphere or the Sun
   geometry. The environment sets the subsolar point; `legacy-c-permax`
   uses −25.19° latitude. A mismatch is a legitimate sensitivity study, but
   name the case so that it is obvious.
3. Check, then run:

   ```sh
   mpirun -np 1 ./amps -i mars-hot-carbon.in -case pdco-permax --check-input
   mpirun -np 4 ./amps -i mars-hot-carbon.in -case pdco-permax
   ```

   The log line `Mars Hot C library: reaction co-photodissociation, spectrum
   PDCO-PERMAX (total 2.187089400000e-06 s^-1), …` confirms the selection.

To change the collision tables for one case only, set `collision_o` or
`collision_co2` inside the case.

### 8.3 Recipe B: add a spectrum or cross-section set

1. **Write the data.** Use either form:
   * a table file in format 1 (§6.5), produced by a committed script, never
     edited by hand when it holds science values;
   * an inline table (§6.4) for a few bins.

   Use the array names, element types and lengths of the kind (§6.3). Give
   provenance in metadata lines (`# source = …`, `# reference = …`) or in
   the inline `source` key.
2. **Photon spectra.** Each bin needs:
   * the centre wavelength in nm;
   * the bin-integrated frequency per parent molecule in s⁻¹;
   * the total excess energy of the products in eV.

   `total_frequency_s-1` must equal the sum of the frequencies within 10⁻¹²
   relative; it is the per-parent loss frequency the source rate uses. Bins
   with zero frequency are allowed and never sampled.
3. **EID spectra.** Use the 80 × 18 × 200 grid of the handoff, with altitudes
   in km, SZA in degrees and energies in eV. The model:
   * fills the altitude tail above the highest populated layer with a fitted
     extrapolation (`build_extrapolation_model`);
   * uses `excess_e` as the recoil energy of each bin.
4. **Place the file** under the model data path, e.g.
   `data/input/Mars/MGITM_HotC/tables/`, or anywhere with an absolute path.
5. **Declare it** in the species block (or inside one case) with `kind`,
   `file` and `sha256 = $(sha256sum FILE)`.
6. **Select it** in a new case (Recipe A) and run `--check-input`. The
   reader rejects a wrong kind, array, type, count or total, naming the file
   and line.
7. **Verify** the conversion if the data come from another format. Compare
   every value with the source, as `test/hot_carbon/check_tables.py` does
   for the handoff (§9, T1).

### 8.4 Recipe C: add a recombination rate coefficient

The O (O₂⁺ + e) and COpDR (CO⁺ + e) sources take
α(Tₑ) = a·(T_ref/Tₑ)^b·exp(−c/Tₑ) on temperature segments in cm³ s⁻¹.
A case either names a library law (`rate_model = Rosen`) or defines its own:

```text
#begin case: copdr-mylaw
  environment = legacy-c-permin
  reaction = cop-electron-recombination
  source_atmosphere = PERMIN
  rate_model = my-cop-law
  #begin rate_coefficient: my-cop-law
    coefficient_cm3_s = 2.75e-7              ! a, one value per segment
    reference_temperature_k = 300            ! T_ref
    exponent = 0.55                          ! b
    reference = citation of the coefficients ! printed in the log
  #end rate_coefficient
#end case
```

The full syntax (segments, validation, units) is in
[doc/recombination-rate-coefficients.md](doc/recombination-rate-coefficients.md).
The m⁻³ → cm⁻³ density conversion is applied once, for every law.

### 8.5 Recipe D: add a Hot C reaction model

Use this recipe when no existing model describes the process, for example
C from CO₂ photodissociation with a three-body partition, or a new parent.
The steps below are all in `C/Carbon.h` and `C/Carbon.cpp` unless stated.

1. **Name it.** Add an enumerator to `enum class Reaction` in `Carbon.h`
   with a comment giving the process, then add a row to `Reactions[]` in
   `Carbon.cpp`:

   ```cpp
   {Reaction::MyProcess, "my-process-name", "photon-spectrum", false},
   //               name used in .in   table kind or nullptr   uses rate_model?
   ```

   The runtime input now accepts `reaction = my-process-name`. It requires
   `spectrum` to name a table of the given kind, or `rate_model` when the
   last field is `true`.
2. **Load its data** in `Prepare()`. Use `LoadTable(Settings().spectrum)`,
   which returns arrays by name (`Doubles`, `Floats`) and scalars
   (`Number`). Keep the data in the anonymous namespace at the top of the
   file. Set `maximumSpeed`: the largest product speed in m/s, which sets
   the local time step. If it is too small particles skip cells; if it is
   too large the run wastes steps.
3. **Rate.** Add a branch to `Rate(double* x)`, which returns C atoms
   m⁻³ s⁻¹ at the body-centred position `x` in m. Use the atmosphere fields
   of `Mars.h` (`CO2.Interpolate(x)` in m⁻³, `Te.Interpolate(x)` in K, …).
   Apply the same lower cutoff (`BelowSourceAltitude(x)`) and shadow
   (`InShadow(x)`) as the existing reactions where they apply. `Rate` is
   called millions of times during source integration (§3, step 5), so
   compute shared quantities once per call.
4. **Parent-density reuse (optional).** If the rate is
   n(background species) × (a factor that doesn't depend on density):
   * return that background index from `PhotonParentSpecies()`;
   * make `PhotonRateFromParentDensity()` apply the factor.

   The extrema scan then reuses the density it samples anyway.
5. **Velocity.** Add a branch to `Velocity(x, v)`:
   * draw the recoil energy from your data;
   * convert it to the C speed with the momentum partition of your products;
   * choose the parent's mass and temperature for the thermal part (`beta`).

   Keep all random draws in a fixed order: `rnd()` is the AMPS generator, and
   the draw order determines reproducibility.
6. **Atmosphere fields.** If the rate needs a field that isn't loaded yet
   (e.g. an ion density), add it to the field list in `ReadMTGCM()`
   (`Mars.h`), conditioned on your reaction as `COp` is for
   `RecombinationCOp`. The M-GITM column must exist in the dataset.
7. **Statistics.** `ReferenceInjectionParticleNumber()` sets the target
   number of injected particles per step and hence the particle weight. New
   reactions use 3000 unless you have a reason to differ.
8. **Describe.** `Describe()` already prints the reaction and spectrum
   names. Add any scalar that identifies your model.
9. **Input.** Add a case to a deck (Recipe A). Runtime.cpp needs no change
   unless the reaction has new case keys. In that case, add them to the
   `RequireKeys(selected, …)` list of the Carbon branch and read them there
   into `ReplaySettings` (`Runtime.h`).
10. **Build and test** (§9):
    * `--check-input` with good and deliberately wrong inputs;
    * an analytic check of `Rate` and of the recoil-speed formula;
    * a short run.

    Existing references must still pass unchanged. A new case gets a
    reference only after its results have been reviewed and the freeze has
    been approved.

### 8.6 Recipe E: add a table kind

1. Add a `KindSpec` to `Kinds()` in `C/Tables.cpp`: the kind name, each
   array as `{name, single?, length or 0}`, and the required scalars. Put
   units in the array names (`_km`, `_eV`, `_m2`, `_s-1`).
2. Add any cross-array rules to `Validate()`, for example equal lengths,
   monotonic axes or a declared total.
3. If a reaction uses the kind, give it as the third field of its
   `Reactions[]` row. If it is a collision kind, add a constant next to
   `CollisionTableKindO` in `Carbon.h` and a selecting key, as
   `collision_o` is selected in `Runtime.cpp`.
4. If the data come from a delivered source, extend
   `C/tools/import_hotc_handoff.py`:
   * pin the source file's SHA-256;
   * extract the literals with `initializer()`;
   * write them with `Writer.write()`.

   Add a bitwise comparison to `test/hot_carbon/check_tables.py` and
   `table_bitwise.cpp`.
5. Document the kind in §6.3 of this file.

### 8.7 Recipe F: add a background species

Example: Ar as a collision partner for hot C.

1. **Build deck.** Add the species to the background list of every Mars
   `.conf` that should see it (`#BackgroundSpecies SpeciesList=O,CO2,N2,CO,Ar`),
   and make sure `input/species.input` defines its mass (`#component=Ar`
   exists). The configurator upper-cases the name and defines
   `_AR_BACKGROUND_SPEC_`, the index in the background list.
2. **Density field.**
   * Add a `cDataSetMGITM` field for it in `Mars.h` and load it in
     `ReadMTGCM()`, if the M-GITM file has the column.
   * Map the background index to that field in `NeutralDensityField()` in
     `BackgroundAtmosphere.cpp`.
   * Add it to the `switch` statements there that list O, CO₂, N₂ and CO.
3. **Cross sections.** For hot C, add a branch to each of
   `Carbon::CrossSection()`, `Carbon::Majorant()` and
   `Carbon::ScatteringAngle()`. With tabulated data:
   * define a table kind (Recipe E);
   * add a selecting key (`collision_ar`);
   * load the table in `Carbon::Initialize()`.

   For hot O, add the branches in `BackgroundAtmosphere.cpp`.
4. **Collision bath.** The partner's thermal velocity comes from the
   environment's `partner_temperature_k` and its mass. Check that the
   species mass in `BackgroundAtmosphere.cpp` covers the new index.
5. **Test.** Changing the background list changes indices and array sizes,
   and it may change random-draw sequences, so it changes the existing
   results. Build it as a new deck. Don't compare it with the frozen
   references until the change is reviewed.

### 8.8 Recipe G: add a tracked species

Example: hot N. This touches the application in many places, because the
tracked species is selected with compile-time indices (`_O_SPEC_`,
`_C_SPEC_`). Work through this list in order.

1. **Species data.** `input/species.input` must define the species
   (`#component=N`, `mass=14*_AMU_`, `charge=0`).
2. **Build deck.** Create `input/test/mars-hot-nitrogen.conf` from the C deck
   with `SpeciesList=N`, and with the body radius your atmosphere needs.
   AMPS defines `_N_SPEC_` (≥ 0 when compiled, −1 otherwise). Guard all new
   code with `#if _N_SPEC_ >= 0`, as the Carbon code is guarded with
   `_C_SPEC_`.
3. **Source module.** Create `N/Nitrogen.h/.cpp` with:
   * the rate (`Rate(double* x)`, m⁻³ s⁻¹);
   * the product velocity;
   * the maximum product speed;
   * the injection routine, modelled on `HotCarbon::HotCProduction` in
     `C/Carbon.cpp`.

   Add the object to `MAINLIBOBJ` in `makefile`. If the module has
   alternative reactions, register them as Carbon does (`Reactions[]`) so
   that the `.in` selects them.
4. **Species switches.** Every place that distinguishes O and C must learn
   N. At the time of writing these are:

   | File | Where | What |
   |---|---|---|
   | `main.cpp` | `localTimeStep`, two places | Characteristic speed (6 km/s for O, 12 km/s for C) |
   | `main.cpp` | after `LoadSettings` | `Prepare()` of the active module |
   | `main.cpp` | startup maps | Optional diagnostic maps |
   | `main.cpp` | particle weights | `maxReferenceInjectedParticleNumber`, `initParticleWeight_ConstantWeight(_N_SPEC_)` |
   | `main.cpp` | after weights | Print the total theoretical injection rate |
   | `Mars.cpp` | `SpeciesProductionRateCaluclation` | Quadrature level limit (`iLevelMax`), the `source` rate pointer, parent-density reuse |
   | `Mars.cpp` | local time step | `Vmax` |
   | `Mars.cpp` | `TotalParticleAcceleration` | Gravity branch; an unknown species exits |
   | `Mars.cpp` | `HotAtomProduction_wrapper` | Call the new injection routine |
   | `Mars.h` | `Init_AfterParser` | Initialize collision tables |
   | `BackgroundAtmosphere.cpp` | cross section, majorant, scattering angle, thermalization mass | Dispatch for an N projectile |
   | `Runtime.cpp` | `Active()`, `active_species`, species/case branch | Accept `active_species = N`; validate its case keys; fill `ReplaySettings` |
   | `Runtime.h` | `ReplaySettings` | Settings of the new module |
   | `SourceCache.cpp` | species selection | Tracked species of the cache |

   `grep -n '_C_SPEC_\|CarbonActive' srcMars -r` lists the current switches;
   each needs an N counterpart.
5. **Runtime input.** Write `input/test/mars-hot-nitrogen.in` with a
   `species: N` block, its cases and its environments. Datasets and tables
   follow §5 to §7. The runtime currently accepts one tracked species per
   run (`Expected one Mars species per runtime input`). Joint runs need a
   qualified environment and transport gates first.
6. **Tests.** Add a nightly entry to `MakefileTest/Table` only after the
   output has been reviewed and a reference has been approved. Until then,
   run it with the regression driver or by hand and record it in
   `STATUS.md`.

---

## 9. Testing and qualification

| Gate | Command | What it shows |
|---|---|---|
| T1 table equality | `python3 -B srcMars/test/hot_carbon/check_tables.py HotC_handoff data/input/Mars/MGITM_HotC/tables OUTDIR` | Every element of all 36 runtime tables is bitwise equal to the array compiled from the original handoff header. SKIPPED without the handoff. |
| Input check | `mpirun -np 1 ./amps -i DECK -case NAME --check-input` | Keys, tables, hashes and references resolve. |
| Rate coefficients | `python3 -B srcMars/test/rate_coefficients/check_rate_coefficients.py` | Library and user laws against independent values. |
| Regression replay | `python3 -B srcMars/test/run_merged_regression.py CASE ./amps OUTDIR --ranks 4` | 100-step replay compared with the frozen reference by `DiffNum.pl`. An empty diff is PASS. |
| Interpolation equivalence | `mpicxx -O3 -std=c++17 -IsrcMars -Isrc/general srcMars/test/check_interpolation_equivalence.cpp src/general/specfunc.cpp -o check_interp`, then `./check_interp RESULT.json hotc:FILE permax2:FILE` | The atmosphere lookups (`Interpolate`, `cAtmospherePoint`) are bitwise equal to the pre-2026-12-11 `Interpolate`, kept verbatim in the test, on every node, cell centre and one-ulp neighbour of the grid and 10⁷ random points. |
| Cell source payload | Run both builds with `--source-cache DIR`, then `python3 -B srcMars/test/compare_source_payloads.py OLD_DIR NEW_DIR RESULT.json` | Every cell's integrated rate and bounds are bitwise equal (`--any-rank-count` for runs at different rank counts). |
| Nightly | `MakefileTest/Table`, entries `test/Mars-HotC-*` and `test/Mars-Hot-Oxygen` | The same comparisons in the nightly system. |

Rules:

* A missing reference, table or permission is SKIPPED, never PASS.
* A non-empty diff is a FAIL to investigate.
* Tolerances are not changed.
* References are frozen or re-frozen only with explicit approval.
* Build O and C in separate trees. Never run two `Config.pl` at once in
  trees that contain links into shared data: the configurator rewrites
  files in place and writes through links.

---

## 10. Known limitations

* One tracked species per run, and the species and body radius are compiled
  in (§4).
* The code doesn't check that a table's season matches the atmosphere and
  Sun geometry of the case (§8.2).
* Only the six frozen combinations have references; every other library
  element is available without a reference.
* The C–CO₂ cross sections have no stated unit in the handoff (§6.3).
* Source initialization dominates the runtime of the C cases. The profile
  is in `test_output/srcMars/hot-oc-runtime-profile-20261211/`, the
  acceleration plan in `doc/initialization-acceleration-plan.md`, and its
  measured effect in `test_output/srcMars/init-acceleration-20261211/`.
