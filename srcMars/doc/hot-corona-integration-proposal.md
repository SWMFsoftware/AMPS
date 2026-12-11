# Integrating hot oxygen and hot carbon in AMPS

**Revised after the fourth external review · 10 December 2026**

Application `srcMars` · Source revision `621801a77f11a40e4cc0f95164d94eca54f27b2e` plus the local regression work described below.

## 1. Decision requested

Adopt one Mars corona application that advances neutral test particles on the AMPS mesh. Put oxygen physics and its runtime input in `srcMars/O/`, and carbon physics and its runtime input in `srcMars/C/`. Build the reaction implementations once for the compiled species. Each species’ own `.in` file defines its named reaction cases. At launch the root input selects one case for each active species. The same dispatcher serves a single species and a compatible combination of species.

The first release would support one active source case per selected species. This reproduces the actual single-source carbon experiments. A joint run advances both populations in one declared environment. Injecting chemical coproducts or adding emission channels requires a reviewed yield model and explicit event ownership.

The [point-by-point review response](hot-corona-review-response.md) records the dispositions and outstanding evidence. Archive citations name members of the detached evidence ZIP identified by SHA-256 in §8. It contains restricted handoff source. Release to external reviewers awaits the handoff author’s permission.

**Review outcome sought.** Approve the software boundary, case interface, and verification sequence. Identify the physical conventions required to qualify a joint run. Single-species migration can proceed while the common atmosphere and surface convention are under review.

### Starting evidence

The oxygen reference is the active `srcMars` Mars-Hot-Oxygen regression. Carbon comes from five handoff source directories, yielding six selected cases. The pre-merge tests exercise the particle model for 100 steps. A ready reference has been reproduced at the indicated MPI rank count.

| Species and case | Production atmosphere | 4 ranks | 8 ranks |
|---|---|---|---|
| O · O₂⁺ dissociative recombination | PERMAX2 | Ready | Ready |
| C · PDCO | AEQMIN | Ready | Repeat not yet run |
| C · PDCO₂ | AEQMAX | Ready | Repeat not yet run |
| C · PICO | AEQMIN | Ready | Repeat not yet run |
| C · COpDR | PERMIN | No reference | No reference |
| C · EIDCO₂ 1561 Å | PERMAX | Ready | Ready |
| C · EIDCO₂ 1657 Å | PERMAX | Ready | Repeat not yet run |

PDCO, PDCO₂, PICO and EIDCO₂ 1657 Å each completed one 100-step run at eight ranks. The four repeats have not yet run. COpDR has no reference. All four runs were cancelled during initialization. The carbon campaign recorded 16 completed runs and 12 passing comparisons. These results establish repeatability for the covered layouts. Independent physics checks and joint-run evidence are subsequent milestones. [Oxygen regression](../test/README.md) · Carbon registry (archive `srcMars/test/hot_carbon/cases.json`) · Carbon campaign (archive `test_output/srcMars/hot-carbon-3388250m-20261210/REPORT.md`)

## 2. Code ownership and build layout

| Proposed location | Responsibility |
|---|---|
| `srcMars/main.cpp`, `Mars.cpp`, `Mars.h` | One application entry point, mesh and spherical surface, MPI lifecycle, AMPS callback registration, mover invocation and common diagnostics. |
| `srcMars/O/O.in`, `O/` | O case definitions, O₂⁺ rate and paired recoil sampling, O-specific loss and retention rules, oxygen collision tables, and O atmosphere descriptors. |
| `srcMars/C/C.in`, `C/` | Six C case definitions, carbon source functions, photon spectra, the two named EID tables, COpDR coefficients and recoil branches, carbon collision tables, and C atmosphere descriptors. |
| `srcMars/mars.in` | Root document. Its top-level `run`, `mesh` and `body: mars` blocks own iteration, mesh and surface settings. Its `application: mars` block selects active species, cases, startup diagnostics and a named environment. |
| `srcMars/environments/<name>.in` | One Mars-owned `environment: <name>` block. The Mars environment reader validates collision forcing, solar and loss geometry, and each dataset’s mapping. The atmosphere provider supplies physical metadata. The file references hashed species assets and leaves the native arrays in their owning packages. |
| `srcMars/atmosphere/` | Readers for the two native layouts, field lookup, coordinate and unit conversion, and immutable dataset storage. Species files name the required inputs and their roles. |
| `srcMars/test/` | Existing single-species checks plus case-selection, two-species dispatch, numerical and conservation tests. |

Place species-specific input under its owning species directory, including manifests and logical paths for spatial fields. The release staging step must make each declared asset available under that layout. A large native atmosphere may be backed by one checksum-verified copy from the AMPS data installation. Two uses can share those bytes. Their purpose, schema and altitude mapping must still be explicit. For example, store the carbon manifest and spectra under `C/data/` and the oxygen manifest under `O/data/`. A PDCO₂ diagnostic entry can refer to the same PERMAX2 bytes as the O entry, with its purpose recorded as diagnostic. Preserve the original file bytes and record their SHA-256. Resolve paths relative to the declaring species file or an explicitly named data root so the nightly run directory can be moved.

Use a small registry of compiled species keyed by chemical symbol and mapped to the AMPS species index. An entry supplies its case reader, source rate and product sampler, collision pairs, loss and thermalization rules, time-step and weight inputs, and diagnostic labels. Each case binds a reaction implementation to its inputs. The implementation exposes a local rate evaluated at a body-centered position in metres and a sampler returning product identities and velocities in m/s in that frame. Both use the same immutable case and field data. Oxygen and carbon each own their numerical tables and namespaced symbols. Replace the current EID swap into `freq_data.h/.cpp` with two independently addressable tables. Verify any conversion of native C++ arrays against every original numeric entry before adopting a new storage format.

Keep AMPS build-time species layout, buffers, and required callback hooks in the build deck. Generate a clean O+C-capable build and explicit O-only and C-only compatibility builds from the same source. Runtime selection within the compiled set controls actual injection, losses, weights and sampling. Adding a compiled species can require a rebuild. Switching between that species’ installed cases must work with the same executable hash. Extend the Mars makefile and AMPS staging rules to preserve subdirectories, object dependencies and runtime assets. Exercise this from a clean checkout and from the staged nightly run directory. [Mars build](../makefile) · [Oxygen deck](../../input/test/mars-hot-oxygen.input) · Carbon deck (archive `srcMars/test/hot_carbon/compile.conf`)

## 3. Runtime contract and worked inputs

Use the existing `AMPS::Input::ParseFile` and `ResolveCase` grammar. One top-level `mars.in` owns the `application: mars` block and includes one file per species. Each included file defines a complete Mars-owned child block, `species: O` or `species: C`. Named cases are direct children of their respective species block. Common assignments are inherited and a selected case overrides matching keys. The existing compile-time Mars `Case=MTGCM_equinox_SL` command copies dataset headers. Its role is distinct from selecting a chemical source at launch. [AMPS runtime specification](../../src/INPUT_FILE.md) · [Case resolver](../../src/general/input/amps_input.h) · [Legacy Mars processor](../../input/mars.pl)

**Proposed C/C.in.** The asset identifiers below refer to entries in the species package manifest. The EID tables use their own wavelength identifiers. Each example uses the AMPS grammar. The Mars keys and CLI are proposed additions.

```text
#begin species: C
  loss_model = off
  #begin case: pdco
    reaction = co-photodissociation
    source_atmosphere = AEQMIN
    spectrum = PDCO_freq
  #end case
  #begin case: pdco2
    reaction = co2-photodissociation
    source_atmosphere = AEQMAX
    spectrum = PDCO2_freq
    diagnostic_atmosphere = PERMAX2
  #end case
  #begin case: pico
    reaction = co-dissociative-photoionization
    source_atmosphere = AEQMIN
    spectrum = CO_PI_freq
  #end case
  #begin case: copdr
    reaction = cop-electron-recombination
    source_atmosphere = PERMIN
    rate_model = Rosen
  #end case
  #begin case: eidco2-permax-1561a
    reaction = co2-electron-impact-dissociation
    source_atmosphere = PERMAX
    spectrum = freq_data_PERMAX_1561A
  #end case
  #begin case: eidco2-permax-1657a
    reaction = co2-electron-impact-dissociation
    source_atmosphere = PERMAX
    spectrum = freq_data_PERMAX_1657A
  #end case
#end species
```

## 4. Oxygen selection and launch behavior

**Proposed O/O.in.** Start with the reaction exercised by the current oxygen deck. The source uses the Mehr and Biondi coefficient and four recoil branches. The application notes also describe a different historical oxygen calculation involving CO₂⁺. It needs its own reviewed inputs and tests before admission as another O case. [O rate](../Mars.h) · [O injection](../Mars.cpp) · [Model notes](CoronaSimulation-YL.docx)

```text
#begin species: O
  loss_model = hot-o-ionization
  #begin case: o2p-dr-permax2
    reaction = o2p-electron-recombination
    source_atmosphere = PERMAX2
    rate_model = Mehr
  #end case
#end species
```

**Worked mars.in.** This is the O-only compatibility executable, compiled at 3,396,000 m, launched with `./amps -i mars.in`. The root follows the AMPS block ownership rules. The Mars adapter must implement the example values and refinement keys. In an MPI-only build, `run.random_seed` is a positive integer base b. Before any draws, rank r (zero-based) initializes its stream with b + r. Reject a base whose highest rank seed exceeds the integer range of the AMPS seed API. Replay uses b = 1 and records the base, rank count, compiled parallel mode and rank mapping. In a hybrid MPI+OpenMP build the proposed loader rejects an explicit `run.random_seed` before RNG or mesh initialization, including when only one OpenMP thread is requested. With the key omitted, existing core seeding applies and hybrid replay is unqualified. A limit of 100 counts local-step iterations. The intended physical result is a statistically steady corona under fixed forcing. The short regression tests repeatability. [Runtime block owners](../../src/INPUT_FILE.md) · [Legacy O mesh and iteration loop](../main.cpp) · [AMPS rank seed](../../src/general/rnd.cpp)

```text
#begin run
  time_step_mode = species-local
  maximum_time_steps = 100
  random_seed = 1
#end run
#begin mesh
  #begin refinement: mars-radial-shell
    inner_radius_m = 3500000
    outer_radius_m = 3800000
    target_cell_size_m = 200000
    background_cell_size_body_radii = 10
  #end refinement
#end mesh
#begin body: mars
  radius_m = 3396000
#end body
#begin application: mars
  active_species = O
  case.O = o2p-dr-permax2
  environment = legacy-o-permax2
  startup_maps = off
  #include environments/legacy-o-permax2.in
  #include O/O.in
#end application
```

The refinement requests reproduce the current O spatial-resolution callback, with strict inner and outer shell boundaries. The compatibility mesh retains the deck’s domain, block topology and surface-resolution callback. In the O+C build include `C/C.in` as well, specify a case for each active species and use its compiled radius of **3,388,250 m**. Both `run.time_step_mode` and `body: mars.radius_m` assert properties of the executable. Check `species-local` against the compiled time-step mode and the declared metres against the compiled Mars radius before mesh allocation. Reject either mismatch with the key, requested value and compiled value. Record both requested/compiled pairs in the manifest. A future runtime radius requires the linked-radius audit in §6.

### Named environment and dataset mappings

The root includes exactly one environment definition inside `application: mars`. Its name must match `environment`. Resolve its dataset IDs against the species manifests and verify the native asset hashes. Here is the O compatibility environment, stored in `srcMars/environments/legacy-o-permax2.in`. The identity mapping reproduces the O reader’s coordinates. The altitude reference is the radius used in replay.

```text
#begin environment: legacy-o-permax2
  purpose = legacy-replay
  frame = permax2-native
  collision_dataset = PERMAX2
  collision_partner_law = maxwellian
  partner_temperature_k = 179
  partner_wind_m_s = 0,0,0
  subsolar_longitude_deg = 0
  subsolar_latitude_deg = -24
  #begin dataset: PERMAX2
    asset = O/PERMAX2
    roles = source.O,collisions
    longitude_sign = 1
    longitude_offset_deg = 0
    altitude_reference_radius_m = 3396000
    wind_basis = legacy-o-native
  #end dataset
  #begin loss_forcing: O
    heliocentric_distance_au = 1.381497
    lifetime_solar_min_1au_s = 3700000
    lifetime_solar_max_1au_s = 1700000
    lifetime_selection = arithmetic-mean
    ionopause_altitude_m = 350000
    solar_wind_profile = legacy-o-1xeuv
    bow_shock_frame = legacy-o-x-axis
  #end loss_forcing
#end environment
```

### Environment validation

The Mars environment reader owns these keys. Each selected source dataset must have the corresponding `source.<symbol>` role and every required field. Exactly one dataset supplies collisions for all projectiles. Enable spatial partner temperature and wind only with named fields, a basis and units. A diagnostic dataset has its own role. For PDCO₂ replay, AEQMAX supplies production and collisions, while PERMAX2 supplies the optional map. For a common polar axis, the mapping is λ_model = wrap(sign × λ_native + offset). Grid lookup applies its inverse. For other axes require a documented full frame transformation. Convert winds from their declared native basis to the model frame and rotate the illumination and loss geometry consistently. The physical environment requires provider evidence for epoch, season, relative longitude origin and sense, altitude datum, wind basis and the solar vector. Record the metadata identifier and digest in each asset manifest. A replay declaration can instead identify its legacy code convention.

Rank zero resolves each active species case, retains the validated environment and all standard top-level blocks, drops inactive catalogs, then serializes the **whole document** using `ToCanonicalText`. Broadcast and hash that document. Record the digest plus the hashes of the source inputs, physical assets and executable. Table staging must exercise this same entry point.

**Stage 2 semantic-test deliverable.** The example checker parses syntax and resolves case overlays. Implement separate tests through the production Mars configuration loader before its first numerical regression. Accept a matched environment and case. Reject inactive selectors, missing active selections, unavailable compiled species, unknown keys, duplicate or mismatched environments, missing source roles or fields, a collision dataset conflict, unsupported transforms, swapped EID tables, and independent time-step-mode and radius mismatches with the build. In the MPI-only build verify distinct rank seeds, their recorded values and reproducible streams at fixed layout. In a hybrid build exercise the explicit-key rejection with both one and multiple OpenMP threads. Require a key-specific error before mesh allocation. Verify one matching resolved digest on every rank in the positive MPI test. These tests remain outstanding.

## 5. Reaction and environment contracts

| Case and legacy subsolar direction | Local source and product sampling to port |
|---|---|
| O₂⁺ DR · O loss uses −24°, 0° (+x component) | O₂⁺ and electron densities with a temperature-dependent rate coefficient. Preserve paired O injection, opposite recoil in the parent frame, branch probabilities, parent thermal motion and bulk flow. |
| PDCO · 0°, 180° (−x) | CO density times photodissociation frequency. Apply the handoff shadow geometry. Sample the frequency-weighted 12-bin spectrum and C/O two-body recoil. |
| PDCO₂ · 0°, 180° (−x) | CO₂ density times photodissociation frequency and 32-bin spectrum, with C/O₂ recoil. Use AEQMAX for the single-species production/collision replay. Its optional startup diagnostic reads PERMAX2. |
| PICO · 0°, 180° (−x) | CO density times dissociative photoionization frequency and 50-bin spectrum. Retain the handoff assumption of negligible photoelectron energy in the C/O⁺ recoil calculation and flag its high-energy tail in mover tests. |
| COpDR · local plasma, no source shadow | CO⁺ density times electron density times the Rosen rate coefficient. Port the actual electron-density correction, electron temperature used in the rate, parent-ion velocity model and three recoil branches. |
| EID 1561 Å and 1657 Å · each −25.19°, 180° (−x component) | CO₂ density times the channel frequency at altitude and solar zenith angle. Draw energy from the local spectrum for that same channel. Ground the altitude, angle units and sun-vector sign in the implementation and data. |

Coordinates above are latitude then longitude. The O direction belongs to the loss shadow, whose cylinder includes the ionopause altitude. Electron-driven O₂⁺ recombination has no photon-shadow factor. The photon C cases use a body-radius shadow cylinder. EID takes the dot product with the Sun direction to obtain SZA despite an “anti-subsolar” comment. At known points, require SZA 0°, 90° and 180° for the solar, transverse and antisolar directions. In the exact PERMAX2 input, all 209,952 entries in the labeled SZA column equal zero. The electron-density field provides a separate dayside check. The two diagnostics below measure the native dayside signature.

The handoff README describes these reactions individually. Four distinct carbon application configurations use the same photodissociation preprocessor selector for different physics. Resolve rate, product sampler, target density, illumination and data as one reaction binding. Store branch probabilities and energy partitions with that binding. Retain the two PERMAX wavelength channels as distinct cases. Label outputs as wavelength-channel C source estimates. Request the underlying cross sections, units, branching, cascade treatment and emission-to-atom yield. If they are emission cross sections, document the excited-state contribution and any cascades. Qualification of an absolute atom source or a channel sum requires this mapping and an overlap assessment. Handoff description (archive `HotC_handoff/README`) · Selected tables and hashes (archive `srcMars/test/hot_carbon/cases.json`)

### Dayside evidence and choice of joint atmosphere

**Latitude weighting explains the earlier discrepancy.** At **138.75 km**, both calculations use the same five native inputs, 36 latitude rows at each of 72 longitude centers, and the largest longitude sum divided by the smallest. The unweighted sum gives each row equal weight. The area-weighted sum multiplies each row’s electron density by cos(latitude). The numbered native headers identify electron density in column 13 of PERMAX2 and column 14 of each Hot C file.

| Dataset | Unweighted peak | Unweighted max/min | Area-weighted peak | Area-weighted max/min |
|---|---:|---:|---:|---:|
| PERMAX2 | 357.5° | 9.99 | 357.5° | 37.56 |
| AEQMIN | 172.5° | 86.57 | 172.5° | 548.62 |
| AEQMAX | 172.5° | 80.42 | 167.5° | 650.05 |
| PERMAX | 177.5° | 7.92 | 172.5° | 26.56 |
| PERMIN | 172.5° | 8.49 | 172.5° | 28.07 |

The larger contrasts and the 5° peak shifts in AEQMAX and PERMAX follow from the latitude weighting alone. Both ratios are qualitative evidence that a dayside exists. Neither ratio enters acceptance criteria.

### Direction from the low-altitude electron density

Fix the orientation diagnostic at **118.75 km**. Sum **D = Σ nₑ cos(φ) r̂** over the complete native layer, where φ is latitude and r̂ is the radial unit vector at native longitude and latitude. The direction of D estimates the center of the density enhancement without selecting a longitude bin. A spatially uniform additive background cancels on the full symmetric grid. A vanishing moment has no direction. The script resolves column labels, verifies the exact layer and grid, and prints SHA-256 of the native decompressed bytes. [Reproducible diagnostic](../test/dayside.py)

| Dataset | Inferred (lon, lat) | Code (lon, lat) | Angular separation |
|---|---|---|---:|
| PERMAX2 | (359.95°, −27.41°) | (0°, −24°), O losses | 3.41° |
| AEQMIN | (178.30°, +0.76°) | (180°, 0°), PDCO and PICO | 1.86° |
| AEQMAX | (179.58°, +0.30°) | (180°, 0°), PDCO₂ | 0.52° |
| PERMAX | (177.36°, −23.47°) | (180°, −25.19°), both EID channels | 2.96° |
| PERMIN | (177.94°, −23.01°) | COpDR has no source shadow | — |

The angular separations compare the electron-density moment to the direction used by the code. The estimator’s self-test samples 16 analytic, axisymmetric fields on the same 72 × 36 grid. Their largest error relative to the prescribed axes is **0.1032°**. That measures discretization for those profiles. The 0.52–3.41° offsets in the atmosphere files are larger, and the native dipole also varies with altitude. AEQMIN shifts from 178.30° at 118.75 km to 211.86° at 198.75 km. [Diagnostic and self-test instructions](../test/README.md)

**The atmosphere provider must supply the physical subsolar latitude.** The PERMAX2 dipole is −27.41°, which lies 2.22° beyond the southern solar-declination limit for an obliquity of 25.19°. Its plasma distribution cannot distinguish the −24° O replay setting from a −25.19° solstitial Sun. The PERMAX and PERMIN moments likewise cannot distinguish perihelion (about −23.7°) from solstice (−25.19°). Use the dipole to check the broad dayside hemisphere. Evaluate precise geometry with provider-supplied epoch, frame, Sun direction and independent coordinate control points. A mixed PERMAX2/Hot C run still needs a native-to-model mapping for each dataset and physically compatible forcing states.

A simpler candidate joint run uses one Hot C atmosphere for both populations. Its native columns include O₂⁺, electrons, Te, Ti, neutral background species and east/north/up winds. If the run adopts that native frame and the provider confirms the geometry, use a common sunward longitude of 180° for O losses and the applicable C processes. This removes the cross-dataset longitude mapping. It still requires the native column and wind conversion, an approved O source case bound to this dataset, and the matching season, solar latitude and loss parameters. Keep the PERMAX2 O case for historical replay. Verify the orientation of the O electron-impact bow shock, whose legacy equation uses x directly.

### Atmosphere metadata and provider question

All three Hot C MIN headers say `LS:70` and all three MAX headers say `LS:200`. Each MIN/MAX pair shares a timestamp, including AEQMIN/AEQMAX at 2016-07-04 03:40:36 UT. The fixed-layer AEQ dipoles are close to the equator, while the PER dipoles lie near −23°. With the 25.19° obliquity used in the source comments, interpreting the two header values as solar longitude would imply subsolar latitudes of +23.6° for 70° and −8.4° for 200°. The broad latitude pattern is consistent with the filenames. It cannot establish the epoch or set a precise latitude. Preserve the raw strings as provenance. **Question for the atmosphere provider.** What do these labels and timestamps represent, and what are the correct Ls, solar forcing, subsolar coordinates, longitude convention and epoch for each scenario? Exclude the ambiguous LS fields from physical environment selection pending that answer.

### Reaction normalization and forcing

**Input identity.** For example, the native AEQMIN atmosphere used by PDCO and PICO is `MGITM_160704_034036_AEQMIN.dat`, SHA-256 `fcf123fed7ebe0413f6a67e4b356d1c48e972fbf2d4560fbc6dbcb090da8fcad`. The shared reader can reuse this field array. The two cases still have different spectra, product energies and source rates. The pre-merge C references include a correction to the native longitude-header read, a separate layout for the PDCO₂ diagnostic, and deterministic EID sampling in regression mode. Use these recorded adaptations when interpreting differences.

**Rate convention.** At the species interface distinguish events m⁻³ s⁻¹, atoms per event, atoms s⁻¹ integrated over a cell, and simulated particles per step. Apply multiplicity and particle weight exactly once. With SI number densities and a Mehr–Biondi event coefficient in cm³/s, the local expression is α(nₑ/10⁶)(nᵢ/10⁶)10⁶ events m⁻³ s⁻¹. For a cell integral R events/s and weight W atoms per model particle, the current pair sampler schedules R/(2W) pairs/s and injects 2W atoms per pair. That gives R atoms/s. Stoichiometric O₂⁺ + e → O + O gives 2R atoms/s. Ask chemistry reviewers whether a documented hot-product yield accounts for the difference or the physical pair rate must be R/W. Retain the current arithmetic for historical replay. For a corrected physical mode, require an independently calculated absolute-rate test and a versioned, reviewed reference. Reject Hodges and Peverall as runtime choices. For coefficients in cm³/s, the two missing density conversions produce rates 10¹² too high. A C-only PDCO or COpDR run historically tracks C. Adding O as an independently selected population must not silently start injecting its chemical coproduct. Review any future correlated C+O event with an explicit owner and a weighting scheme for unequal species weights.

**Space-dependent forcing.** Store the native header schema, axes, epoch/season, frame, longitude convention, altitude datum, valid ranges, missing values and per-field extrapolation rule with each input. Convert m/km, angular units and cm⁻³/m⁻³ at a single documented interface. The C and PERMAX2 readers differ in headers and the solar-zenith-angle column. Check every native grid row and representative densities, temperatures and winds. Compare sub-grid, wraparound and above-grid probes separately. Add a zero-origin grid with distinguishable values on opposite sides of the meridian and the current 2.5°-centered grid. Probe both signs of y, positions bracketing 0°/360° and ±90°, and check wind direction as well as scalar lookup. In the inherited reader, negative y on a zero-origin grid leaves the unsigned `acos` result and mirrors longitudes. Use independently computed `atan2(y,x)` modulo 2π as the longitude oracle. [Reader branch](../MTGCM.h) The Hot C baseline selects the lower grid point inside its native grid. Any interpolation upgrade or change to extrapolation is a distinct scientific revision. Native reader check (archive `srcMars/test/hot_carbon/check_atmosphere.cpp`) · Handoff adaptations (archive `srcMars/test/hot_carbon/handoff.py`)

## 6. Numerical design for a shared Mars mesh

**One geometry.** The isolated O case uses 3,396 km and the isolated C cases use the approved 3,388.25 km. The 7.75 km difference affects the lower source boundary, atmospheric lookups, mesh and shadow. Use one body-centered position and one physical surface per run. Map each dataset’s altitude datum into that coordinate system using a documented transformation. Derive the solar zenith angle and wind-vector transform in the declared frame. Check the subsolar point, antisolar point, terminator and lower boundary. Keep distinct seasons and solar activity as named scenarios. A similar filename such as PERMAX and PERMAX2 does not establish a common epoch. A physical joint run requires an approved common state for neutral collisions, source fields and illumination. The collision core’s density callback lacks a projectile argument, which makes a silent per-projectile global atmosphere particularly unsafe. [Mars geometry](../main.cpp) · [Collision caller](../../src/pic/pic_background_atmosphere.cpp)

**One production callback, independent species state.** Keep the normal PIC volume-injection registration. Dispatch the rate and particle sampler for each active species through its selected case. Allocate per-species source extrema, integrated rate, sampled density, escape and loss counts before AMR node allocation. The current Mars cell extrema are scalar. Its interpolation accumulates C and O into the same variable and writes that sum to both slots. The spherical sampler also accumulates density into one slot. Split those fields, interpolation, MPI packing, output labels and normalization together. A deterministic fixture with different source values for C and O must recover both values separately after interpolation and MPI exchange. Check that splitting, repartitioning and summing a cell preserve its integrated production to the declared numerical accuracy. [Cell storage and interpolation](../Mars.cpp) · [Spherical sampling](../Mars.h)

**Source placement.** The O and C rejection samplers divide the trial rate by the same cell maximum. The last species evaluated can overwrite the other species’ bound. Give each active species and selected case its own envelope. A grid maximum is an estimate. A common maximum that bounds both rates only changes rejection efficiency. A bound below the true local rate changes the spatial distribution. During sampling count invalid bounds, positive rates with zero bound and ratios above one by case, cell and rank, recording the worst value and location. Abort the affected sampling interval before using biased particles. Qualify a conservative bound or a verified sampler that subdivides discontinuous cells. Test unequal species peaks in the same cell, an interior peak, a cut lower boundary and a grazing shadow. Compare sampled spatial fractions with an independent cell integral. Require zero bound violations in acceptance runs.

**Geometry implementation.** The linked audit includes the target-radius macro, literal radii, caches and generated configuration in Mars, exosphere, the enabled mover and surface intersection paths. The exosphere tree contains 38 matching lines (48 literal occurrences including comments). Classify hits by reachability for each actual build, including `pic_mover_trajectory_tracking.cpp` and `pic_mover_boris.cpp` where enabled. Exercise the registered sphere, ray/surface intersection, altitude lookup, source cutoff and shadow at both replay radii. A runtime radius becomes available only when these paths agree. Until then, exact single-species O replay uses 3,396,000 m and C replay uses 3,388,250 m. The proposed Stage 4 O+C build is compiled at 3,388,250 m. With O disabled, its C statistics are eligible for comparison to layout-matched carbon references using the species-aware checker. With C disabled, O at this radius is an isolation test. Record the absolute shell bounds (3,500,000 and 3,800,000 m), compiled radius, and both shell altitudes in its manifest. The same strict radial bounds span 104–404 km above the historical O surface and 111.75–411.75 km above the O+C surface. Both endpoints are 7.75 km higher in the isolation run. The historical O reference applies only to the matching geometry. Both-active tests share one compiled surface. A physical run at this radius also requires an approved environment.

### Stage 4 collision and loss gates

**Retention.** With model-particle removal enabled, the core tests the projectile after an accepted collision. The current local thermal predicates reject the other species outright and both use a local constant named `massOxigen` (O 26.56×10⁻²⁷ kg, C 19.93×10⁻²⁷ kg). Dispatch on the particle’s actual tracked index, including promoted backgrounds after AMPS conversion. Use a species mass with an explicit legacy value for exact replay. Verify the threshold v² > 12 kT/m with O and C on both sides, including equality, and verify survival of fast particles of either species in the same run. Account separately for promotion, thermal removal and escape. [Collision caller](../../src/pic/pic_background_atmosphere.cpp) · [O callbacks](../BackgroundAtmosphere.cpp) · C callbacks (archive `HotC_handoff/srcMars_PDCO/BackgroundAtmosphere.cpp`)

**Collision environment.** Both partner generators draw a zero-drift Maxwellian at fixed 179 K. Declare this velocity distribution in the legacy environment. The thermal-removal criterion uses local Tn with a separate 179 K fallback. Parent-particle winds are a third use. A reviewed spatial temperature/wind collision mode must reproduce the specified velocity mean and thermal variance kT/m per component. Require both projectiles to see identical background fields at the same position.

**Collision pairs and majorant.** Index by ordered chemical identities. `ForwardCollisionCrossSection_CO` implements (C, atomic O). For (C, N₂) and (C, molecular CO) the active total is 1.8×10⁻¹⁸ m². The shared angular sampler loads the 3 eV `_FOX_DATA_` array from `Kharchenko-2000-fig-3.h`. The README describes a scaled Kharchenko/Fox model. Port the executable behavior for replay and request source provenance and a reviewed energy range for physical use. The O application registers the identical 3 eV array. For (O, O) both the total and scattering-angle CDF come from this object. For (O, N₂) and (O, molecular CO), the total is 1.8×10⁻¹⁸ m² and angles come from the shared object. (O, CO₂) has its own table. Request the source, units, normalization, energy validity and scaling for the O and C pairs. Check each total and angular CDF separately and assess their effect on oxygen thermalization. [O pair dispatch](../BackgroundAtmosphere.cpp) · [O table registration](../Mars.h) The rejection bound is M = 10⁴ m/s × σmax, equal to 1.8×10⁻¹⁴ m³/s for the constant pairs. The core accepts every trial when σ(g)g > M while the trial frequency still uses nM. Log the violation count and largest ratio, species pair, energy and cell. Fail the qualification run on a violation. Require a valid collision sampling scheme over the supported velocity distribution, including its thermal tails and fast PICO particles. Since the Maxwellian has unbounded support, a finite speed threshold alone cannot certify a constant-cross-section majorant.

### Oxygen loss forcing

**Loss frequency.** In the current O deck, the path is `PhtolyticReactions → ExecutePhotochemicalModel → PhotochemicalModelProcessor → TotalLifeTime`. The Mars processor uses exp(−Δt ν). The separate core helper `PhotolyticReaction` expects a lifetime and is outside this path. Name the Mars quantity as a frequency in s⁻¹, test zero and constant ν, and use an explicit adapter if the lifetime helper is ever selected. O uses three ionization terms. The environment owns their shared solar direction and 350 km ionopause. For replay `SemiMajorDistance` is the fixed heliocentric distance 1.381497 AU. Photoionization uses the arithmetic mean of the solar-minimum and solar-maximum lifetimes at 1 AU (3.7×10⁶ and 1.7×10⁶ s), scaled by distance squared and then inverted. This gives 5,153,041.69 s and 1.94060×10⁻⁷ s⁻¹ above the cutoff and outside the shadow. PERMAX2 declares F10.7 = 200 and Ls = 270°. The code uses a moderate lifetime and −24° subsolar latitude. A solstitial calculation with obliquity 25.19° gives −25.19°. Preserve both records. Ask the provider to select forcing for a physical joint case. The named replay solar-wind profile supplies the code’s 2.5×10⁶ m⁻³ and 4×10⁵ m/s, and the bow-shock frame binds the axis used by the electron-impact term. Test each illuminated term, cutoff and shadow independently in the same frame. [O loss laws](../Mars.cpp) The photolytic library lists O and omits C. The C replay sets loss off. In a combined build, enforce this in the species policy before evaluating O rates or consuming a random draw. [Time-step dispatcher](../../src/pic/pic_time_step.cpp) · [Photolytic processor](../../src/pic/pic_photolytic_reactions.cpp)

### Exact replay and numerical controls

**Time steps and weights.** Make the legacy 6 km/s O and 12 km/s C geometrical speeds species parameters. Bind the source-imposed maximum kinetic energy and corresponding speed to the selected case. Use the core minimum of the geometrical step and all imposed injection limits. Record each species’ effective global minimum and maximum, limiting process and per-block step field or checksum, together with weights and RNG layout. Switch cases with an identical binary and verify both limits against the appropriate legacy build. Skip inactive species in the Mars weight-initialization loop and in background promotion. Preserve the core error for an active species with invalid weight. [AMPS weight and step initialization](../../src/pic/pic_weight_time.cpp)

**Precision and RNG.** For exact replay, retain binary32 storage of the legacy recoil constants expressed in joules, the conversion literals and evaluation order. Four O branch constants produce relative speed changes of about 6×10⁻⁹ to 2×10⁻⁸ if the rounding step is removed. Test stored bits and branch speeds as well as native printed statistics. Preserve the existing DiffNum tolerances. For any intentional scientific change, record the old/new difference and approve a separate reference. Route EID energy draws through AMPS in production and regression. For MPI-only replay, record the §4 seed policy and reproduce a production-mode sequence at the same layout. A hybrid build with b + r as the rank seed can initialize distinct workers identically. For example, (rank 1, thread 0) and (rank 0, thread 1) both receive b + 1. The Mars key is rejected on hybrid builds until a separate worker-stream scheme is qualified. Require RNG state preservation if restart equivalence is claimed.

**Quadrature.** Add a callable overload to `GaussLegendre` that accepts a closure capturing the immutable species/case context. Keep the existing function-pointer entry point forwarding to the same evaluation loop. Test identical integration values/evaluation order with the legacy callback and alternating or concurrent contexts with dissimilar rates. No mutable current-case pointer is required. [Quadrature implementation](../../src/general/quadrature.h)

A cell reaching order 64 consumes 299,593 rate evaluations over the doubling sequence 1, 2, …, 64 and 274,625 in the 65³ extrema scan. The corresponding order-8 counts are 585 and 729. The total rate-call count ratio is exactly 437 for cells reaching both limits. Atmosphere queries and MPI waiting affect elapsed time. The ≤10 s⁻¹ integrated-rate stop can accept a zero centre sample in a partly illuminated or partly active cell. Test such cells against independently computed active volumes and source integrals, and require boundary-aware refinement or splitting for a corrected mode. COpDR regression order and allowable production error remain open. No full-order run has been restarted. COpDR implementation (archive `HotC_handoff/srcMars_COpDR/Mars.cpp`)

## 7. Verification and migration sequence

| Stage | Deliverable and exit evidence |
|---|---|
| 1 · Freeze the comparison contract | Inventory the active O code, adapted C handoff, selected files, seeds, compiler, MPI layouts and reference hashes. Preserve missing entries as open. Pin each comparison to its case, geometry and quadrature choice. Keep the stand-alone handoff usable as an independent executable for replay. |
| 2 · Extract oxygen | Move O-specific inputs and kernels behind the species interface. Reproduce the 4- and 8-rank Hot O Table checks on the normal production path. Use the existing build-time species order, 100 steps and published reference files. |
| 3 · Port carbon by reaction | Add PDCO first to exercise the shared driver. Add PDCO₂ and PICO, then both EID cases and COpDR. Select each with its runtime case. Run the available 4- and 8-rank comparisons through the existing candidate-executable path, extended to stage the root file, included catalogs and assets and to log the resolved input digest. Record every unavailable reference explicitly. |
| 4 · Qualify combined transport | Use the 3,388,250 m O+C binary for both single-active controls and the both-active test. Reserve comparison to the historical O reference for the 3,396,000 m O build. Verify name-to-index mapping, inactive species, rate separation, collision promotion, loss policy and MPI reductions. Entry requires species-aware retention, independent verified source envelopes, a tested Sun/frame transform, a declared partner velocity law and one compatible collision atmosphere. Use controlled common-state fixtures for wiring. Run a physical scenario only after its atmosphere and geometry are approved. |
| 5 · Release and extend | Keep old Table aliases and rank-specific reference paths. Publish build identity, exact inputs, selected-case digest, source and sink budgets, test verdicts and limitations. Retire duplicated handoff application code from the production path after its covered cases pass. Preserve the baseline evidence. |

**Regression acceptance.** Use the original GNU/Open MPI single-species configuration with OpenMP disabled, seeds of 1 + rank, 100 actual steps and matching rank count. The established `DiffNum.pl` acceptance is empty output, with absolute tolerance 1e−30 and relative tolerance 1e−12 at the native printed precision. Compare mean speed and three Cartesian components. For C also compare global injection rate and the case diagnostics, including all photon bins, each selected EID profile over 501 altitudes and 18 angles, and three locations in the PDCO₂ startup map. Keep RNG draw order and the native output format during extraction. The C checker currently expects one row at species index zero. Use compatibility builds for exact replay, then explicitly map chemical identity and test additional inactive rows in the multi-species harness. A mixed stochastic run requires per-species comparisons with predeclared statistical bounds. [O check and references](../test/README.md) · C checker (archive `srcMars/test/hot_carbon/run_regression.py`)

**Independent checks before a physical result.** For a uniform atmosphere compare the integrated event rate with the analytic rate density times cell volume. Sum spectral bins to the declared frequency, test zero photon production in shadow and check EID energy draws at known altitude/SZA nodes. Verify paired O momentum and the two-body energy partition in the parent frame. Check the expected C weight per event, frequency-to-probability conversion, cross-section unit conversion, normalized monotone scattering distributions and collision bounds. Compare accumulated injected, promoted, removed, escaped and surviving populations using statistical weights. For species-local stepping, compare weighted fluxes over matched physical intervals and report sampling uncertainty. Test mesh, time-step and source-quadrature refinement separately. Declare numerical acceptance and confidence bounds before inspecting candidate outputs. A failed physical invariant opens a science issue even if legacy output matches.

### Diagnostics and reference calculations

**Diagnostic I/O.** Default the startup maps to off. The rank-zero PDCO₂ map writes 300×300×500 = 45,000,000 data rows. The O map writes 72×72×161 = 834,624, while its legacy header declares K=81. Enable the exact legacy map only for a regression that consumes it or an explicit diagnostic request. Check the three frozen PDCO₂ probes and run for both switch settings to confirm identical rates, RNG state and particle statistics. Version any correction to the O grid header.

**Operational limit.** Reference work on passion gets at most 50% of the machine across builds and runs. The existing campaign launcher serializes work and binds it to eight of 18 physical cores. No long COpDR calculation is needed to review this design. Reference launcher (archive `test_output/srcMars/hot-carbon-3388250m-20261210/reference_on_passion.sh`)

## 8. Decisions for external reviewers

| Owner | Decision or evidence requested | What it unlocks |
|---|---|---|
| Atmosphere provider and Mars model lead | Resolve the Hot C LS/timestamp conflict and the O loss forcing. Supply the physical subsolar latitude and longitude, epoch and frame, with independent geometry control points. Identify the physical surface, dataset transforms and a compatible single-atmosphere O+C scenario. Supply source metadata and coordinate test points. | First physically interpretable joint run. Single-species baselines retain their recorded geometry. |
| Chemistry reviewers | Confirm O₂⁺ coefficient normalization and O multiplicity. Confirm the per-case tracked products, PICO energy partition, COpDR density correction and EID energy interpretation. Determine whether the EID channels overlap before considering an additive case. | Absolute source budgets, reviewed birth energies and any future coproduct or multi-reaction run. |
| Transport reviewers | Review the O loss model, C loss policy, background-to-tracked promotions with unequal weights, and validity of the high-energy collision bounds and angular tables. Identify required out-of-range behavior or missing data. | Species-specific survival, secondary production and escape. |
| Numerical reviewers | Choose the COpDR regression quadrature and its relation to the production setting. Specify representative cells and the allowable quadrature error. Define coupled-run convergence and stochastic acceptance criteria before candidate comparison. | A practical COpDR baseline and quantitative joint-run qualification. |
| AMPS maintainers | Review the single root input and its included species cases, staging of species data, receipt of resolved inputs on every rank, dual-species data layout and retention of the existing nightly targets. | Case selection using one binary and a reproducible extension path. |

**Adding a third species.** Add `srcMars/<symbol>/<symbol>.in`, its data manifest, a namespaced species implementation and one registry entry. Declare its compiled AMPS identity, mass and charge, reaction products and yields, atmospheric requirements, collision partners, loss policy, and numerical controls. Supply formula or tabulated-rate checks, birth-kinematics checks, a single-species regression and a mixed-species isolation test. If a future case combines several reactions of one species, define the list and yields in that case. Select events using their local event rates, or sample independent event processes, and keep per-reaction budgets. A missing collision pair or unimplemented reaction produces a configuration error with the requested names. Acceptance for this design is adding a species without editing the common mover, the input grammar or the existing species’ reaction implementations.

### Changes and evidence access

The design patch carries this proposal, the review response, the standalone dayside diagnostic and its test README. Markdown links refer to files present in the base revision or supplied by this patch. Citations marked “archive” give exact member paths relative to the extracted evidence ZIP. The restricted Hot C source and the native atmosphere installation are separate dependencies.

**Stage 1 Hot C regression harness.** The Stage 1 patch (archive `patches/mars-hot-carbon-regression.patch`) carries the six `test/Mars-HotC-*` entries in `MakefileTest/Table`, the root `Makefile` recipes, and `srcMars/test/hot_carbon/` with its runner, adapter, compile deck, atmosphere checker, case registry, instructions and available rank-specific reference products. These entries are local changes relative to the declared base revision. A stand-alone baseline build requires an authorized full handoff at `HOTC_HANDOFF`, its native forcing, the installed PERMAX2 input for PDCO₂, and the normal AMPS dependencies. The design patch alone installs the diagnostic. The campaign report and launcher remain evidence-archive members. The two patches can be applied independently to the named base revision.

**Distribution.** Keep the PDF and the evidence ZIP outside Git. The detached evidence archive SHA-256 is `32ee8e91cf3299162bc0144611e4a86fb454f6675858b0defe33f1fdd51d3b12`. Its handoff-derived code is held for the author’s written redistribution permission covering the selected files and external recipients. Record the permission before sending.

**Decision record requested.** For each open science item, record the approved convention, the case or cases it applies to, the source dataset or calculation that supports it, and the test that would detect an error. Where the evidence is incomplete, identify the investigator or data package needed. The existing single-species regression results and the proposed mixed-species checks have distinct roles in that record.
