# Runtime selection of Mars reactions, tables and environments

**Proposal · 11 December 2026**

Application `srcMars` · Source revision `6fb2779` plus the uncommitted working tree of 11 December. This document replaces the build-layout rules in §2 of the [integration proposal](hot-corona-integration-proposal.md), including the staged handoff tables and the two compiled EID tables. It extends the runtime contract in its §3. The verification sequence and the frozen references in its §7 are unchanged.

## 1. Decision requested

Adopt one rule for the split between build time and run time.

* **The build deck (`.conf`) holds only what fixes the executable.** That means the model and background species lists and the AMPS build modes: debugger, dynamic load balancing, repeatable path, time-step and particle-weight modes, and MPI/OpenMP. It also holds the callback wiring, which is identical in every Mars deck.
* **The runtime input (`.in`) defines everything initialized at the start of a run.** That covers the body radius, the mesh, the background atmosphere model and its datasets, and every source reaction with its rate law, coefficients and tables. It also covers collision models and their tables, loss models, the numerical controls that follow a case, and diagnostics.
* **Every reaction implementation is compiled and linked.** Each one is registered under a name in every build whose species list contains its product. The `.in` case names the implementation and its data, and the run uses only that.
* **Tables are data, not code.** Spectra, frequency cubes and cross sections are files named in the `.in` with a SHA-256. They are loaded and checked at startup the same way atmospheres already are. Nothing is generated or patched before compiling.

As a result, the Carbon build no longer depends on `HotC_handoff`. `stage_handoff.py`, `native_tables.json`, `srcMars/C/data/native/` and the per-channel EID translation units are removed. A new season, EID channel or coefficient set becomes a new `.in` entry and a data file, with no new code and no rebuild.

## 2. What is fixed at build time today

| Item | Where it is fixed now | Consequence |
|---|---|---|
| Photon spectra (PDCO, PDCO₂, PICO) | `#define PDCO_ACTIVE_CASE PDCO_CASE_EQUMIN`, etc. at `C/Carbon.cpp:4-6` select one of six seasonal blocks in each handoff header. | 15 of the 18 delivered spectra can't be reached without editing source and rebuilding. |
| Photon total frequency | Literal constants at `C/Carbon.cpp:29-31`, e.g. `1.231405400000e-06`, which is the EQUMIN sum. | Changing the season macro alone would keep the old total, so the rate and the energy CDF would disagree. |
| EID channel | One translation unit per channel. `stage_handoff.py` renames the namespaces (`FreqData1561`, `cEID1561`) so both link. | The handoff README announces 1279 and 1329 Å channels and EQUMIN/EQUMAX. Each would need new code and a new rename. |
| O₂⁺ dissociative recombination | `#define DRO2p Mehr` at `Mars.h:48`, with `#if` branches at `O/Oxygen.cpp:18-26`. | The inactive Hodges and Peverall branches multiply m⁻³ densities by a cm³ s⁻¹ coefficient and then by 10⁶. Their rates come out 10¹² too large. They must not become selectable as they stand. |
| CO⁺ dissociative recombination | `#define DRCOp Rosen` at `Mars.h:55`. | Only Rosen exists (`C/Recombination.cpp:244`). The Cloutier and Mitchell names have no code. |
| COpDR product energies | `RecoilEnergy[]` at `C/Carbon.cpp:17` and branch thresholds .761/.906 in `Velocity`. | Reaction data is hidden in code. |
| Collision models | Selected per species in code: C–O and C–CO₂ tables, 1.8×10⁻¹⁸ m² for C–N₂ and C–CO (`C/Carbon.cpp:213`), O–O Fox profile, O–CO₂ table. | The `.in` can't choose or even record them. |
| Background atmosphere model | `_MARS_BACKGROUND_ATMOSPHERE_MODEL_` (M-GITM or Fox) in each `.conf`. | Initialized at startup, but chosen at build time. |
| Thermalized-particle removal and escape counting | `_THERMALIZED_PARTICLE_REMOVE_CRITERION_` and `_MARS_ESCAPE_PARTICLES_COUNTING_MODE_` in each `.conf`. | Run policies that are fixed per build. |
| Body radius | `DefineLocation ... _MARS__RADIUS_ 3388250.0` in the C decks; the O deck uses the 3,396,000 m default. The `.in` `radius_m` is only checked against it. | One executable can't replay both the O and the C references. srcMars has 51 uses in 6 files, and `main.cpp:44` sets the mesh sphere from it during static initialization. |
| Case numerics | Characteristic speed 6/12 km/s (`main.cpp:132,148`), source-quadrature level limit 10/100 (`Mars.cpp:316`), reference injection particles 1000 for EID and 3000 otherwise (`C/Carbon.cpp:161`). | They follow the case but are keyed to the species index or the reaction in code. |
| Loss hooks | `_PIC_PHOTOLYTIC_REACTIONS_MODE_` is on in the O and O+C decks and off in the C deck. | Wiring differs between decks. |
| Leftovers | `Case=MTGCM_equinox_SL` in the O deck copies seven M-GITM text files into `InputData`; no srcMars source includes them. `_HotCarbon_Source_Reaction_` appears only in commented code. | Dead build steps. |

## 3. Boundary between `.conf` and `.in`

| Stays in `.conf` | Moves to or stays in `.in` |
|---|---|
| `SpeciesList` (model species) and the `#BackgroundSpecies` list, which fix buffers and indices | `body: mars` `radius_m`, used by all srcMars geometry and the mesh |
| `DebuggerMode`, `_PIC_DEBUGGER_MODE_` | `mesh` refinement (already there) |
| `_PIC_DYNAMIC_LOAD_BALANCING_MODE_` | `run` steps and seed (already there) |
| `ForceRepeatableSimulationPath`, `TimeStepMode`, `ParticleWeightMode`, MPI/OpenMP compile mode. The `.in` may restate them, and the run checks them, as `time_step_mode` is checked now. | Background atmosphere model (`mgitm`, `fox`), datasets, roles, hashes and Sun geometry |
| Callback wiring: injection, acceleration, sampling, collision function names and photolytic hooks. The same in every Mars deck, with the photolytic hooks always on. | Source reaction, implementation name, rate law and coefficients, product branches and energies, and table references |
|  | Collision model and table for each partner, plus the majorant rule |
|  | Loss model and its forcing (already there for O) |
|  | Thermalization criterion and escape counting |
|  | Characteristic speed, source-quadrature level limit and reference injection particles |
|  | Startup maps, source cache and data roots |

After the change, the O-only, C-only and O+C decks differ only in species lists and build modes.

## 4. Design

### 4.1 Registry of compiled implementations

srcMars keeps one registry per component kind. Each entry maps a name to a factory. The factory receives the resolved `.in` block and the table store, rejects keys it does not own, and returns an immutable object. All objects are built once on every rank before mesh initialization. No global "current case" variable remains.

```cpp
// Positions are body-centred in m. Rates are events m^-3 s^-1. Speeds are m/s.
struct SourceProcess {
    virtual double Rate(const double x[3]) const = 0;
    virtual void SampleProduct(const double x[3], double v[3]) const = 0; // draws from AMPS rnd()
    virtual double MaximumProductSpeed() const = 0;                      // time-step limit
    virtual void WriteDiagnostics(bool rankZero) const {}
    virtual ~SourceProcess() = default;
};
```

The components to register first reproduce today's behavior:

| Kind | Name | Mechanism | `.in` parameters | Tables |
|---|---|---|---|---|
| source | `photon-two-body` | n(parent)·J outside the cylindrical shadow. Excess energy is drawn from the frequency-weighted bins. Two-body recoil, or the PICO maximum-C-energy partition. | parent, partner, energy partition, declared total frequency | photon spectrum |
| source | `eid-altitude-sza` | n(CO₂)·J(altitude, SZA) with the handoff extrapolation. Energy is drawn from the local spectrum. | parent, extrapolation version | EID frequency cube and axes |
| source | `cop-dr-c` | Rate coefficient × n(CO⁺) × corrected nₑ. One C per event with branch energies. | coefficient law, branches, forcing corrections by name | none |
| source | `o2p-dr-paired-o` | Rate coefficient × n(O₂⁺) × nₑ. Paired O recoil and the legacy half-rate counter. | coefficient law, branch energies | none |
| rate law | `piecewise-power-law` | k = a·(T_ref/T)^b on temperature segments, in cm³ s⁻¹ | coefficients, reference temperatures, exponents, segment bounds | none |
| collision | `bop-gacesa-energy-angle` | C–O total and differential cross sections | none | energy grid, cross sections, angle CDF |
| collision | `gacesa-energy-layers-v1`, `-v2` | O–CO₂ (committed class) and C–CO₂ (handoff class) | layer counts | energy table, smoothed DCS |
| collision | `constant-forward` | Constant total cross section with a tabulated forward-scattering profile | σ in m² | angular profile |
| loss | `none`, `hot-o-ionization` | As now | forcing (already in the O `.in`) | none |

The committed O–CO₂ class and the handoff C–CO₂ class differ in 258 changed lines after renaming. They stay as two named implementations unless a later comparison shows they are equivalent.

To reproduce the frozen references exactly, each implementation keeps the legacy evaluation order, float types and random-draw order. For example, `piecewise-power-law` evaluates `a*pow(Tref/T,b)*(n1/1e6)*(n2/1e6)*1e6`, as the Mehr–Biondi branch does today. Since `std::stod` and the compiler round decimal text the same way, coefficients read from `.in` give the same bits as the literals.

### 4.2 Tables loaded at startup

Every table is declared once in the `.in` and referenced by name from the cases:

```text
#begin table: pdco-equmin
  format = photon-spectrum-v1
  file = hotc:tables/pdco-equmin.tbl
  sha256 = <recorded when the file is produced>
#end table
```

Rank 0 hashes the file bytes and all ranks read them, which is today's atmosphere pattern. Each format has one compiled loader. The loader checks the header's quantity, units and axis lengths against what the format declares, and fails before the mesh is built.

The file format is plain text: a key = value header with format, quantity, units, axis lengths, and source file name and SHA-256, followed by numeric rows. Converted values keep the original decimal tokens. The loader parses each token with the type the original array declared: `float` for the binary32 EID arrays written with an `f` suffix, `double` otherwise. Correctly rounded parsing should then give the same bits as the compiled arrays. Gate T1 tests this rather than assuming it.

Tables get to that format in one of two ways (decision D2):

* the author supplies the upstream data. The headers name `PDCO_corrected_AMPS_5nm_weights_all_8_cases.csv` and `generate_freq_data_h_cpp.m`; or
* a committed converter, run once per delivery and never from the Table, extracts the numeric initializers from the delivered headers. It selects the seasonal block by its documented `#if ..._ACTIVE_CASE == ..._CASE_<SEASON>` guard. The converter contains no handoff text.

Each file reference is `root:relative/path`, and the input declares its roots:

```text
#begin data_root: amps
  path = checkout            ! data/input/Mars/... inside the AMPS checkout
#end data_root
#begin data_root: hotc
  path = command-line        ! must be given as --data-root hotc=DIR
#end data_root
```

The hash identifies the content and the path only locates it. `mars.resolved.in` records the resolved absolute path and the hash, so the configuration digest covers both.

### 4.3 Worked Carbon input

The existing `ResolveCase` overlay merges nested blocks by kind and name, so a case can carry its source block. The grammar allows each key only once per block, so lists use commas, as `partner_wind_m_s` does now.

```text
#begin species: C
  loss_model = none
  collisions = c-legacy
  characteristic_speed_m_s = 12000
  source_quadrature_level_limit = 100
  #begin case: pdco
    environment = legacy-c-aeqmin
    reference_injection_particles = 3000
    #begin source: co-photodissociation
      process = photon-two-body
      parent = CO
      partner = O
      energy_partition = two-body
      spectrum = pdco-equmin
      total_frequency_s_1 = 1.231405400000e-06   ! checked against the table sum
    #end source
  #end case
  #begin case: eidco2-permax-1561a
    environment = legacy-c-permax
    reference_injection_particles = 1000
    #begin source: co2-electron-impact-dissociation
      process = eid-altitude-sza
      parent = CO2
      frequency = eid-co2-permax-1561a
      extrapolation = handoff-2026-12
    #end source
  #end case
#end species
```

The photon source keeps the declared total frequency, because the frozen runs used the literal. At startup it compares that value with the sum of the table's bins and stops if they differ by more than 1×10⁻¹² relative. A season can't be changed without changing its total.

### 4.4 Worked Oxygen rate law

```text
#begin case: o2p-dr-permax2
  environment = legacy-o-permax2
  #begin source: o2p-electron-recombination
    process = o2p-dr-paired-o
    #begin rate_coefficient: mehr-biondi-1969
      law = piecewise-power-law
      units = cm3_s
      coefficient = 1.95E-7, 7.39E-8
      reference_temperature_k = 300, 1200
      exponent = 0.7, 0.56
      upper_temperature_k = 1200, inf             ! each upper bound inclusive
    #end rate_coefficient
  #end source
#end case
```

Hodges and Peverall are registered only after their unit conversion is corrected and passes the analytic test in T2 (decision D5).

### 4.5 Collisions and environment

```text
#begin collisions: c-legacy
  O = c-o-bop-gacesa-2025
  CO2 = c-co2-gacesa-2024
  N2 = c-constant-fox
  CO = c-constant-fox
  majorant = legacy-10-km-s
#end collisions
#begin collision_model: c-co2-gacesa-2024
  model = gacesa-energy-layers-v2
  energy_table = c-co2-energy
  cross_sections = c-co2-smoothed
  energy_layers = 500
#end collision_model
```

The environment blocks keep their present datasets and add `model = mgitm`, which replaces the `.conf` macro. Thermalization and escape counting become keys of the species block.

### 4.6 Body radius at run time

srcMars reads `body: mars radius_m` before building the mesh. A function returning that value replaces `_RADIUS_(_TARGET_)` in the 51 srcMars uses; the static `rSphere` in `main.cpp:44` becomes a value set at startup. The `DefineLocation` lines leave the decks.

The AMPS core also uses the macro, for example in `pic_mover_boris.cpp` sphere-contact tests, and `Mars.h` includes an Exosphere header. Stage 0 must confirm, from the generated tree and the link map, that no core use is on the neutral Mars path. If one is, removing it is an AMPS core change and needs separate review.

### 4.7 Handoff code

The design commits the implementations and keeps only the tables outside the repository. Four handoff code files would become committed implementations:

* the photon energy sampler (`PhotodissociationFrequency.h`);
* the EID model (`EIDFrequency.h`);
* the C–O class;
* the C–CO₂ class.

Code in the local commit `6fb2779` is already derived from the handoff: `C/Recombination.cpp` and the recoil expressions in `C/Carbon.cpp`. No remote-tracking branch (`origin/master`, `origin/1d_comet_dev`) contains that commit. Decision D1 should be settled before it is pushed.

## 5. Build and Table after the change

* **Decks:** `mars-hot-oxygen.conf`, `mars-hot-carbon.conf` and `mars-merged-oc.conf` differ only in species lists and build modes. The O deck keeps execution-time load balancing and the C deck keeps particle-number balancing. The `mars.pl` block, the radius `DefineLocation` and the reaction macros are removed.
* **Table compile:** `Config.pl` and `make` only, with no Python and no handoff.
* **Table run:** `./amps -i $(PTDIR)/input/test/mars-hot-carbon.in -case pdco --data-root hotc=$(HOTC_DATA)`. `HOTC_DATA` goes into the passion `make_vars`.
* **Table check:** the direct DiffNum checks are unchanged.
* **Removed:**
  * `stage_handoff.py`, `native_tables.json` and `srcMars/C/data/`;
  * `EID1561.cpp` and `EID1657.cpp`;
  * the `Carbon::Case` enum and the `CarbonCases` table;
  * the `DRO2p` and `DRCOp` macros;
  * the root-Makefile `hotc_table_*` macros.

## 6. Verification

The status rules of the integration proposal apply. A missing table, reference or permission is SKIPPED, not PASS. No tolerance changes. A non-empty diff is a FAIL to investigate, and a reference is re-frozen only with explicit approval.

| Gate | Check | Pass criterion |
|---|---|---|
| T0 | Inventory every non-AMPS preprocessor switch that srcMars reads, and every core use of the body radius on the Mars path. | Every item is in the §3 table with an owner. |
| T1 | Load each converted table through its loader. Compare every element with the same array compiled from the original header, in a local test build that is never published. | Bitwise equality, plus matching lengths, axes and units. |
| T2 | Analytic checks of each implementation. Photon rate is n·ΣJ, and zero in shadow. Declared total equals the bin sum. Power-law values at segment ends with cm³ s⁻¹ → m⁻³ s⁻¹ units. EID frequency at table nodes. Branch frequencies with a declared χ² confidence. Cross-section units. | Criteria and confidence fixed before running. |
| T3 | `--check-input` negative cases: unknown process or key, missing table or root, hash mismatch, wrong table kind or units, species not compiled, radius inconsistent with the mesh. | Each fails with a located message before the mesh is built. |
| T4 | The eight frozen 100-step comparisons: O at 4 and 8 ranks; PDCO, PDCO₂ and PICO at 4; EIDCO₂ 1561 Å at 4 and 8; EIDCO₂ 1657 Å at 4. All C cases use one C executable reading runtime tables. COpDR input check. | Empty DiffNum output, unchanged tolerances. |
| T5 | One C executable runs PDCO, EIDCO₂ 1561 Å, then PDCO again. | Each run equals its separate T4 run; one executable hash. |
| T6 | Single-active O and C replays from the O+C build, with the radius from `.in`. | PASS only where its build modes match the reference build. Otherwise, report as not comparable. |
| T7 | A season or channel with no reference, e.g. PDCO PERMAX. | T2 and T3 only. Regression is SKIPPED, and no reference is created automatically. |

## 7. Migration stages

| Stage | Work | Exit evidence |
|---|---|---|
| 0 | Inventory; decisions D1–D5 | T0 |
| 1 | Table store, loaders, data roots, registries. No physics change; the existing kernels are wrapped. | T1, T3; the eight T4 comparisons still pass. |
| 2 | Oxygen: rate law, branches and collisions from `.in` | T2, T4 for O at 4 and 8 ranks |
| 3 | Photon cases from runtime tables | T1, T2, T4 for PDCO, PDCO₂ and PICO |
| 4 | EID from runtime tables (needs D1) | T1, T2, T4 for 1561 Å at 4 and 8 and 1657 Å, T5 |
| 5 | COpDR coefficients and branches from `.in` | T2, input check |
| 6 | Collision models from `.in` | T2, all T4 |
| 7 | Runtime radius, atmosphere model, thermalization and escape keys | T0 core result, T4, T6 |
| 8 | Remove staging, update decks, Table and `passion.json`, update READMEs | Nightly receipts |

Each stage updates `srcMars/STATUS.md` and writes its evidence under `test_output/srcMars/<campaign>/`.

## 8. Decisions requested

| ID | Decision | What it unlocks |
|---|---|---|
| D1 | May the adapted handoff implementations in §4.7 be committed? If not, may they be reimplemented independently from a written algorithm specification? | Stages 3, 4 and 6, and pushing `6fb2779` |
| D2 | Table source: the author's upstream data files, or conversion of the delivered headers | Stage 1 loaders |
| D3 | Where restricted tables and atmospheres live for the nightly, and the name of the root variable | Stage 8 |
| D4 | Load-balancing mode of the O+C deck | Interpretation of T6 |
| D5 | Drop or correct the inactive Hodges and Peverall O₂⁺ laws, and drop or implement Cloutier and Mitchell for CO⁺ | Contents of the rate-law catalog |

## 9. Risks

* **Exact replay** depends on unchanged evaluation order, float types and draw order. T1 and T4 detect any change.
* **Startup cost:** the two EID cubes are 288,000 values each. Reading and hashing them should be small next to the 213–306 s PDCO initialization interval measured on 11 December. Rank 0 can read and broadcast if file-system load matters.
* **Input breadth:** each implementation owns its keys and rejects unknown ones, following the current `RequireKeys` practice. A misspelt option therefore fails instead of being ignored.
