# srcSEP field-line solar energetic particle transport

## Finite-wave self-excited turbulence

Track A verifies the four-spectrum model in stages. Phase A4 adds the
private shared-cell event engine for two branches and multiple particles.
Track B retains the legacy two-wave comparator for cross-validation. The
[validation roadmap](validation/physics/SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
defines both tracks. The [test guide](test/README.md#phase-a4-shared-cells)
lists the routine A4.8a and separate A4.8b W1 weight-convergence commands.
[STATUS.md](STATUS.md) records which gates have passed. Material chronology
and native publication have separate qualification gates.
The [Phase A5 reference checks](test/README.md#phase-a5-independent-reference)
build the continuum and finite-process references as standalone tests.
FWE29 runs the material, collision and wave operators in sequence on five
controlled preparations. The [FWE29 test guide](test/README.md#fwe29-bounded-outer-step-ledger-cases)
lists the native entry point and the per-step checks for particle work,
wave compression, cap fluxes and spectral escape.
The legacy [B7 and B8 test guide](test/README.md#b7-legacy-wave-transport-and-b8-particle-driven-rates)
covers stationary wave transport, the centered spectral projection, and the
signed proton resonance source through the native host in both legacy
representations. The B8 diagnostic measures particle-driven wave rates with
the particle-energy payment disabled. The B9 exchange gate covers payment
and coupled feedback.

B12 compares Track A against each Track B storage representation on the
same stationary proton shell. The routine checks include independent
onset and work histories and the native, fixed-key Track B frozen-wave
null. See the [B12 test guide](test/README.md#b12-paired-turbulence-reference)
for the run commands and requirements for a paired native verdict.
The [stationary slab demonstrator](validation/physics/B12_STATIONARY_SLAB_DEMONSTRATOR.md)
executes both compiled kernels and compares their evolving spectra,
particle streaming, and live-minus-frozen energy transfer.

The [controlled two-branch slab](test/README.md#solar-orbiter-qualification)
compares individual particle histories, signed wave-bin payments and
finite-time frozen-wave predictions. The normal event configuration still
requires qualification of the coupled owner, migration and restart.

## CME shock evolution regression

`make test_SEP--CME-shock-evolution` checks the shared fitter using archival
STEREO-A and SOHO observations from 29 November 2020. The same target runs
`./amps --test CME01` on the manufactured benchmark and writes the shock
evolution every 20 minutes for five hours. See the
[regression guide](test/cme_shock_evolution/README.md) and
[archive preparation guide](test/cme_shock_evolution/observed_2020_11_29/README.md).

## Spherical SWCME3D Stage 13 cases

Build the shared proton field-line executable with `./Config.pl
-application=sep_stage13` and select a runtime case with `./amps -i
input/sep_stage13.in -case NAME`. The physical particle domain is 1.05 solar
radii to 5 AU. The [Stage 13 campaign guide](validation/STAGE13_SPHERICAL_VALIDATION.md)
documents the core model, the detached adapter and the observational checks.
The [Stage 13 data-source README](validation/cases/stage13/README.md) records
each archive, product, time window, provenance manifest and coverage limit.
The resolved thermal wind supplies a continuous band of open tubes to the
spherical shock evaluator and detached material adapter. The named cases
still require an observationally qualified wind realization and the native
moving-line geometry, source, escape and restart lifecycle for live transport.

## Existing backend admission and complete application validation

The [standalone support matrix](validation/STANDALONE_BACKEND_SUPPORT.md)
names the exact supported reduced SSE/Parker profile and the missing contracts
of the other existing core backends. SWCME1D material transport rejects before
allocation and at the common mover entry; diagnostic queries remain available.
Neutral coronal-CME snapshot exchange remains compatible, while an explicit
material-transport request rejects without publishing. These checks do not
qualify propagation on rejected models or alter SWMF/3-D Eulerian routes.

The shared SWCME core also provides a versioned adiabatic material upstream
with a finite radial domain and a fixed-step parcel map. The detached SEP
adapter exposes that exact state and local fast-shock limits to background
consumers. Native transport continues to require its geometry, source and
restart lifecycle. See [SWCME upstream equations and API](../src/models/swcme/README.md#prescribed-swcme1d-material-upstream)
and [background ownership](BACKGROUND_STATE.md#neutral-material-identity-and-availability).

The maintained launcher `test/run_standalone_application.py` now executes the
original three-mover, 400-step application gate against a matching configured
build. Its independent checker retains dt=300 s, complete segment exposure
history and the original conservation bounds. PREPARED is not PASS. The shared
registry and application orchestrator expose this full gate and the backend
admission cases; [test instructions](test/README.md) give exact commands.
Current execution results are recorded separately from implementation status.

## Material continuation qualification, 2026-11-22

Stage 7 is complete for the prescribed reduced SSE/Parker material profile:
all 150 required MPI job checks pass, including two-/four-worker restart and
1↔8 ownership changes. The legacy checkpoint fixtures now use explicit moving
material transport; isolated wave/codec checks retain their old assertions
separately. See the status report for exact scope and source identities.
Stages 8–9 are complete for the approved admission/rejection and supported
reduced-profile scope: eight backend gates, the repeated 150-job native
campaign, all three 400-step applications and nine coupling comparisons pass.
Other backend transport remains rejected; the full-regional core's unchanged
180-s refinement timeout remains an explicit ERROR in the current report.
Checkpoint schema 5 records the prescribed
reduced-core material line, its stable labels, topology, epoch/generation, complete particle
histories, source counters and signed ledgers, sampling exposure and native
buffer phase. Earlier corrected checkpoint schemas are rejected explicitly.
See [the status report](validation/STANDALONE_INTEGRATION_STATUS.md) for actual
executions; availability of an interface alone is not production qualification.

The stationary legacy B10 diagnostic uses schema 6 with separate B9 exchange
and historical B6 source submodes. The field-line owner and MPI decomposition
are fixed within a run. The B9 submode stores each live particle's wave-frame
pitch node and residual dimensionless optical depth beside its native
particle record and the authoritative magnetic energies. At a pitch link,
the represented particle work is `w γ_A v_A p′ Δμ` in J, so the magnetic
wave component receives `−w γ_A v_A p′ Δμ/2`. The clock advances in host
seconds, and the restart cut follows collective publication of the whole
interval. B10N01 uses the existing component-test entry point for the
continuous, writer and fresh-reader roles. The test freezes the outgoing
hazard operands and two-owner cut before running restore faults, and
requires a distinct refusal for an incompatible schema-6 numeric format.
See the linked procedure and
admitted MPI-only layouts in the [B10 plan](validation/physics/B10_LEGACY_WORKFLOW_RESTART_PLAN.md).

For the reduced material path, `--checkpoint-save PATH --checkpoint-at-step N` writes
after complete physical step N and stops. `--resume-checkpoint PATH` restores
before opening the next particle/sampling window. Supply the same initialization
deck, reduced event, source, mover and intended total iteration count to both
roles. These operational switches do not change the frozen physical run or dt.
They require an ordinary reduced-material run and cannot be mixed with test or
initialization-only modes. No SWMF restart or other backend is admitted by these
switches.

Changing MPI count is restricted to the keyed reduced-source consumer. New
owners are selected from stable material labels; particles retain every source
and stochastic-history byte. Local collecting numerators and cumulative source
ledgers are added once, then carried on rank zero; completed material numerators
and exposure already represent the whole physical ensemble and are retained
once. A future output reduction therefore does not multiply historical samples
by the old or new number of ranks. The retained fixed-line codec does not establish a material owner. CP05C/F
fixtures now supply explicit reduced-material startup data; their original
wave/codec operator checks are retained separately as CP05O/OF without particle
stepping. Missing material inputs produce structured ERROR before allocation.
Live local wave evolution is not encoded by this material path.

Material checkpoint images order complete normalized particle records by
immutable ID. Thread arrival and pool allocation do not define a physical
ordering for this keyed source/mover model. Sampling uses its own read-only
canonical physical-input index; inventories and conservative resampling use
ID order. Every stochastic-history byte, numerator and signed ledger is
retained. The fixed-line operator codec preserves its older semantic list
order. This prevents scheduling alone from changing exact continuation.

The physical prefix of native vertex/segment storage is independent of the
alternating collecting/completed offsets. Geometry updates must copy that prefix
only, while diagnostic histories stay with their material segment. Using the
current collecting offset as its length accidentally included completed samples
on alternate output cycles. The corrected accessor uses total storage minus the
two diagnostic buffers. Collective field-line output also now has one shared
file writer, sums counts/speed sums before computing means, and reduces fluence
into a temporary view without writing a global cumulative value back to every
rank. Output data are staged before file publication.

The saved physical epoch also does not imply a new front-cache cadence. A
checkpoint retains the actual committed core cache epoch/generation and builds
its restored material interval from that staged owner. This preserves provider
identity even if a host has not refreshed a cache at the current particle time.
Segment source-selection weights are initialized to zero on construction and
pool reuse; the configured legacy sampler must still initialize its own law.
Heap contents or a previous pool occupant are not a physical source law.

Reduced-source conservative merging adds immutable birth kinetic energy [J]
to the existing number/current-energy/momentum/pitch/position constraints.
Current energy cannot replace birth energy after cooling. No missing history is
reconstructed and no survivor is moved to repair a failed moment check. The
merger keeps sparse/rank-limited populations rather than relaxing a gate.

`srcSEP` models solar energetic particle (SEP) transport along magnetic field
lines embedded in three-dimensional space.  The field lines carry solar-wind,
interplanetary magnetic-field, shock, and turbulence state from analytic
providers, SWCME, or an SWMF coupling.  The source also contains the
self-consistent Alfvén-turbulence subsystem, including integrated and
wave-number-resolved representations and particle-wave coupling.

SWMF-coupled single-global/counter-OFF execution binds each complete particle
step to an explicit physical source window. The initialized AMPS timestep is
constant; host synchronization retains incomplete intervals in the coupler's
completed-time ledger and skips calls instead of shortening a physical step.
The same timestep continues to normalize particle samples. See
[the interface contract](../srcInterface/README.md#coupled-sep-fixed-step-clock)
and [birth/clock verification](test/README.md#explicit-birth-windows-and-native-four-spectrum-gates).
Background validity checks remain mandatory; this clock interface does not
supply a temporal reconstruction of imported SWMF states.

## Development requirements and physical clarification

The maintained implementation and verification record is
[STATUS.md](STATUS.md). It separates the last tested native build from ongoing
source changes, physical decisions, unresolved requirements and evidence paths.
The [upstream core integration record](CORE_UPSTREAM_INTEGRATION.md) pins the
incoming revision, source scope, retained SEP contracts and core PASS-identity
comparison. Its acceptance status is updated as the isolated campaigns finish.

Both DOCX plans contain the **2026-11-16 amendment: physical correctness and
production qualification**. It defines CP00–CP07 and requires an independent
reference, a regression that detects the defect, and production-path evidence
for each correction. Unresolved physical definitions require user clarification
before dependent implementation; passing a component test does not resolve a
missing model definition.

The requirement-to-evidence inventory is
[`validation/development_requirements.json`](validation/development_requirements.json).
It distinguishes implementation from qualification and records original-plan
scope gaps, including IV01/IV05 transformations, full IV03 manufactured
evolution, IV06 physical feedback, equivalent-input XM comparisons, and the
EV01/EV02 pilot cohort. The plans remain incomplete until their stated gates
are met or an explicit amendment changes an original requirement.

The clarified local wave state is **magnetic energy alone**, in joules integrated
over each logarithmic wavenumber bin. Its direct bin sum is branch magnetic
energy; divide by cell volume for J/m³ and by the bin width for a spectral
density. The common conversion is δB² = 2μ₀ W_B. Local E+ propagates along B,
and E− opposite B. The selected standard BATSRUS Wave1/Wave2 exports carry
total Alfvén-wave energy density; derive their local magnetic view by dividing
by two, with Wave1 along B and Wave2 opposite B. These
definitions do not by themselves establish a particle–wave exchange closure.

The adopted small-amplitude MHD closure evolves four spectra: L/R circular
polarizations for each propagation branch. The user selected equal L/R energy
at initialization, using the existing initializer, followed by independent
evolution. Existing k values remain logarithmic bin centers. Physical validity
limits await the convergence study; dependent production paths reject an
unqualified closure explicitly. Controlled diagnostic tests remain available.

Corrected reduced-source particle storage now uses transport schema 5 and
keyed-stream schema 2.
It retains all three operator streams, cached normal variates, accepted-interval
counters, residual scattering optical depth, scattering-event index and split
serial, plus the declared birth window and first-movement duration. Schema-4
native birth tests now pass on one and two ranks after correcting an explicit
fixture epoch. Historical schema-4 fixed-analytic API campaigns passed
same-process and separate write/resume MPI roles, including geometric flux
caches; the current legacy fixed-line startup is incompatible with the
material-owner requirement and is not qualified by those historical passes.
The schema-5 prescribed reduced-material production resume path passes the
campaign above. Live-four-state persistence remains open.
Exact PIC splitting
initializes children at the actual split site;
the original parent retains its stochastic history, and a byte clone used for
migration retains the complete record. Older/unknown particle schemas are
rejected. Generic AMR checkpoint traversal does not serialize particles attached
to field-line segments: the corrected physics checkpoint uses explicit native
line traversal. Its documented fixed-geometry scope does not qualify evolving
geometry, changed decomposition or output continuation.

The [SWMF producer audit](validation/physics/SWMF_FIELD_LINE_CONTRACT_AUDIT.md)
traces Wave1 to propagation along B and Wave2 opposite B for the inspected
standard-energy export. It also records energy-normalization and composition
differences that must be resolved before enabling an imported physical path.

The runner's observation and M-FLAMPA provenance leads to public CCMC sources
recorded in [`validation/reference_sources.json`](validation/reference_sources.json).
This inventory distinguishes bundled figure-derived curves from numerical
exports, records local numerical M-FLAMPA reference/input archives and small
public metadata/event-list checksums, and identifies missing
equivalent-input and time-series evidence. It is a source discovery record,
not an observational or cross-model validation claim.

## Reduced corona/SWCME background-only mode

`--reduced-shock-event PATH` selects the shared reduced shock-front plus
ambient provider for a native run with a schema-6 input file. `PATH` is a generic AMPS runtime
input file ([`src/INPUT_FILE.md`](../src/INPUT_FILE.md), section 6) holding one
`#begin physics: shock_front` ... `#end physics` block. The thin application adapter
installs the provider's time-dependent HCI ambient magnetic field, velocity,
electron density, total thermal pressure and proton temperature on every
native field-line vertex, publishes coherent immutable generations, checks
MPI agreement and enforces a zero-particle population after every step. It
does not paint immediate RH downstream values into the volume.

The complete commented positive 1-AU example, mandatory clean build sequence,
one-/four-rank commands, equations, test commands, evidence interpretation and
limitations are in
[`examples/reduced-shock/README.md`](examples/reduced-shock/README.md). This
mode does not qualify the deferred BG3D-4 sheath/ejecta model and does not
change any baseline particle mover or generic PIC behavior when the option is
absent.

## Complete initialization input (shared SEP schema 6)

Use the initialization contract on every new standalone run:

```sh
./amps -input srcSEP/examples/sep_parker_mesh.in
# `--input FILE` and `--input=FILE` are exact synonyms of `-input FILE`.

# Without -input, ./amps.in in the working directory is read when it exists
# (otherwise the legacy built-in mesh runs, as before).
cp srcSEP/examples/sep_parker_mesh.in run_dir/amps.in && (cd run_dir && ../amps)

# Build and visualize the initialized mesh/field line without taking a step.
mpiexec -n 4 ./amps \
  -input srcSEP/examples/sep_parker_mesh.in \
  --initialization-only \
  --initialization-output-dir sep_mesh_preview
```

The file is parsed and validated before the canonical SWCME model, MPI, the
AMPS mesh, field lines, particle weights, or output writers are initialized.
The file uses the generic AMPS runtime input format specified in
[`src/INPUT_FILE.md`](../src/INPUT_FILE.md) and the **shared SEP vocabulary,
content schema 6**, that srcSEP and srcSEP3D both read (section 5 of that
document; the table of blocks and keys, each marked with the application(s)
that implement it, is
[`src/models/sep_common/sep_input_layout.h`](../src/models/sep_common/sep_input_layout.h)).
Grammar: nestable `#begin KIND[: NAME]` ... `#end KIND` blocks, `!` comments
(there is no `#` comment; `#` starts only directives), `\` line continuation,
and `#include PATH` resolved relative to the including file. Block kinds are
case-insensitive; keys are case-sensitive; every assignment is `key = value`
inside a block. A key's qualified name is the dot-joined block path, where
`#begin kind: name` contributes `kind.name` (for example
`mesh.domain.inner_radius_m`, `application.sep.turbulence.cfl_safety`).
Unknown blocks, duplicate blocks, duplicate keys, unknown fields, missing
fields, empty values, non-finite numbers, and invalid cross-field
combinations are fatal. All application-owned dimensional values are bare SI
numbers whose unit is in the key. The `physics: swcme` values retain explicit
units and are interpreted only by the canonical
`src/models/swcme/swcme1d_input.hpp` resolver.

Schema rules implemented by `util/sep_initialization.cpp` (decisions D1–D5 of
`src/INPUT_FILE.md` section 5.1):

- **D1, one schema.** The file has `#begin application: sep` with
  `schema_version = 6`. srcSEP schemas 1–4 (and the srcSEP3D schemas 1–5) are
  retired: a file that names one stops with a typed "retired" diagnosis that
  points to the converter. The retired INI format (`[section]` headers, `#`
  comments) is a grammar error. Convert old files from the repository root
  with

  ```sh
  python3 tools/convert_amps_input.py sep6-from-srcsep old.in -o new.in   # generic-format srcSEP schema 1-4
  python3 tools/convert_amps_input.py srcsep   old.ini -o new.in          # INI srcSEP (chains into schema 6)
  ```

- **D2, turbulence in the file.** `application: sep` / `turbulence` holds
  srcSEP's self-consistent Alfvén-wave turbulence model (28 required keys,
  [below](#the-turbulence-block)); every key is shadowed by a command-line
  option that overrides it.
- **D3, typed not-supported errors.** srcSEP understands the whole shared
  vocabulary and rejects any srcSEP3D-only block, key, or value with
  `... is a srcSEP3D setting that is not supported by srcSEP (shared SEP
  input schema 6, src/INPUT_FILE.md section 5)`; nothing is silently ignored.
  Examples: `run.campaign_seed`, `mesh.memory`, `mesh.active_region`,
  `application.sep.transport` sub-block, `physics: background` / `parker`,
  `physics: shock_front`, observer kinds other than `field-line-radius`.
  srcSEP accepts only `physics.background.provider = swcme`,
  `physics.shock.authority = swcme`, and `source.shock.enabled = true`.
  In `physics: swcme` it rejects the keys only the 3-D SWCME resolver
  defines (`geometry.shape`, `geometry.axis_ratio_y/z`,
  `geometry.half_width_rad`, `geometry.cme_direction_*`,
  `geometry.solar_rotation_axis_*`, `surface.theta_intervals`,
  `surface.phi_points`; list `SwcmeThreeDimensionalKeys()` in
  `sep_input_layout.h`); the SWCME1D region keys
  `geometry.sheath_thickness_1au` and `geometry.ejecta_thickness_1au` remain
  required. It accepts `parker.solar_rotation_rate_rad_per_s` only when it
  equals the fixed SWCME1D rate `2.86533e-6` rad/s (that assignment is then
  redundant and does not change the fingerprint).
- **D4, each quantity once.** `physics: swcme` owns the ambient solar wind;
  srcSEP takes its Parker winding speed from `ambient.wind_speed` (resolved by
  the canonical SWCME1D resolver at parse time) and the fixed SWCME1D
  rotation rate, so there is no Parker record. `source: shock` owns the
  particle source; the SWCME `source.*` keys are illegal in `physics: swcme`
  ("SWCME key 'source.energy_min' is written in source: shock as
  'minimum_energy_j'") and are synthesized from `source: shock` in exact
  decimal text with units `J`, `kg`, and `si`.
- **D5, observers.** Every observer has `kind = field-line-radius` and a
  `heliocentric_radius_m` on the field line.

The input file never obtains a time step, particle weight, observer, output
path, turbulence parameter, or CME parameter from an unreviewed C++ default;
the only optional key is `run.maximum_time_steps`.

### Precedence of the file and the command line

srcSEP keeps its command line (see
[CURRENT_CLI_CONTRACT.md](CURRENT_CLI_CONTRACT.md)). The precedence is
**built-in defaults < input file < command line**:

| File key | Overriding option(s) | Mechanism |
|---|---|---|
| `application.sep.transport` | `--particle-mover` (aliases `--mover`, `--sep-mover`) | file value used only when the option is absent |
| `run.maximum_time_steps` | `--total-iterations` | file value used only when the option is absent |
| `source.shock.samples_per_step` | `--injection-particles-per-iteration` (alias `--field-line-injection-particles`) | file value used only when the option is absent |
| `application.sep.turbulence.*` | the turbulence options in the [table below](#the-turbulence-block) | `main.cpp` installs the block as the base layer (`SEP::Util::CLI::ApplyInputFileTurbulence`) and re-parses the command line on top of it |
| one `physics: swcme` assignment | `--swcme-override 'KEY=VALUE unit'` | an override of the ambient wind is rejected because the field-line mesh was built from the file value |
| `physics.background.provider = swcme`, `physics.shock.authority = swcme` | `--shock-model`, `--reduced-shock-event` | a post-compile PARAM file that selects the analytical shock without one of these options contradicts the input file and is rejected before model initialization |

The run-configuration record reports the source of the mover and of the
iteration count as `CommandLine`, `InputFile`, or `Default`.

### Transport selection

```text
#begin application: sep
  schema_version = 6
  transport = focused-diffusion   ! parker | focused-diffusion | focused-scattering
  #begin turbulence
    ...                           ! all 28 keys, see below
  #end turbulence
#end application
```

`application.sep.transport` is required and selects one of the three
production movers: `parker` (Parker diffusion), `focused-diffusion`
(`fte-dmumu`), `focused-scattering` (`fte-mfp`). Any other spelling, including
the retired srcSEP key `particle_mover` and its `fte-*` values, is a fatal
error with its line number; the value enters the startup fingerprint.
`--particle-mover` overrides it. When an input file is given without
`--particle-mover`, the command-line parser defers the mover-dependent checks
(coefficient-provider compatibility and the production configuration matrix)
until `main.cpp` has applied the file value, so for example
`--spatial-diffusion-provider parallel-diffusion-library` is validated against
the file's `parker`, not against the built-in default `fte-dmumu`.

### The turbulence block

All 28 keys are required in an srcSEP file. Each value is validated by
`SEP::Turbulence::ValidateConfiguration` before AMPS starts, and each option
in the right-hand column overrides its key (re-parsed on top of the file, so
option semantics and warnings are unchanged).

| Key | Values / unit | Overriding option |
|---|---|---|
| `source` | `prescribed`, `self-consistent-integrated`, `self-consistent-spectral`, `swmf-read-only`, `swmf-initial-then-local` | `--turbulence-source` |
| `representation` | `integrated`, `spectral` (must agree with a self-consistent source) | `--turbulence-model` |
| `coupling` | `disabled`, `streaming-energy-exchange` | `--turbulence-coupling-policy`, `--coupling` |
| `advection`, `reflection`, `cascade`, `shock_injection` | `true`/`false` | `--turbulence-advection`, `--reflection`, `--cascade`, `--shock-injection` |
| `inner_boundary`, `outer_boundary` | `specified-incoming-energy`, `specified-incoming-flux`, `transparent-outflow`, `fixed-reservoir` | `--turbulence-inner-boundary`, `--turbulence-outer-boundary` |
| `inner_boundary_value_si`, `outer_boundary_value_si` | J (energy, reservoir) or W (flux) | `--turbulence-inner-value`, `--turbulence-outer-value` |
| `reflection_coefficient`, `cascade_coefficient` | dimensionless | `--reflection-coefficient`, `--cascade-coefficient` |
| `perpendicular_correlation_length_m` | m | `--turbulence-correlation-length` |
| `electron_heating_fraction` | dimensionless | (file only) |
| `spectral_k_min_per_m`, `spectral_k_max_per_m`, `spectral_bins` | m⁻¹, count | `--spectral-k-min`, `--spectral-k-max`, `--spectral-bins` |
| `cfl_safety`, `operator_accuracy_safety`, `maximum_source_fraction`, `maximum_cascade_fraction` | dimensionless | `--turbulence-cfl`, `--turbulence-operator-safety`, `--turbulence-max-source-fraction`, `--turbulence-max-cascade-fraction` |
| `minimum_substep_s`, `maximum_substeps` | s, count | `--turbulence-min-substep`, `--turbulence-max-substeps` |
| `conservation_relative_tolerance` | dimensionless | `--turbulence-conservation-tolerance` |
| `shock_source_efficiency`, `shock_source_plus_fraction` | [0, 1] | `--shock-turbulence-efficiency`, `--shock-turbulence-plus-fraction` |
| `diagnostic_cadence_steps` | main-loop steps (0 = off) | `--spectral-output-interval` |

The shipped example writes the former command-line defaults, so a run of that
file without turbulence options behaves as the historical default command
line did. The srcSEP3D turbulence block has a different (prescribed-spectrum)
content; an srcSEP3D turbulence key in an srcSEP file is an unknown key.

### Shared parallel-diffusion library

The Parker mover can take `kappa_parallel` from the shared library
`src/models/sep_common/parallel_diffusion` (specification revision 1.4). Two
selections must agree; either one alone is fatal before AMPS initialization:

```sh
# The example file sets application.sep.transport = parker.
./amps -input srcSEP/examples/sep_parker_mesh_parallel_diffusion.in \
       --spatial-diffusion-provider parallel-diffusion-library
```

```text
#begin application: sep
  schema_version = 6
  transport = parker                    ! the library requires the Parker mover
  #begin turbulence
    ...
  #end turbulence
#end application
! ... all other required schema-6 blocks ...

#begin physics: parallel_diffusion
  model = power_law_lambda              ! one library model ID
  lambda0_m = 1.495978707e10            ! lambda at the reference state [m]
  independent_variable = rigidity
  rigidity0_V = 1.0e9                   ! reference rigidity [V]
  independent_exponent = 0.3333333333333333
  radius0_m = 1.495978707e11            ! optional radial factor [m]
  radial_exponent = 0.5
#end physics
```

The numbers are syntax examples, not recommended physical values. srcSEP only
collects this block's assignments: the generic reader removes comments (`!`
is the comment character everywhere) and each assignment reaches the library
parser (`SEP::ParallelDiffusion::ParseSection`) as a `key = value` record with
its input-file line number. The block may not contain nested blocks. The
library owns the key schema: keys are case-sensitive suffix-free SI names,
`model` selects exactly one model, and the selected model's key set is strict
(unknown, duplicate, missing, malformed, or out-of-domain values fail with the
input-file line number). Each model's keys are listed in
[the library README](../src/models/sep_common/parallel_diffusion/README.md).

- Only `parker` may select the provider; `fte-dmumu` and `fte-mfp` (including
  `--mean-free-path-provider from-spatial`) are rejected.
- srcSEP supplies the species mass and charge, `|p|=gamma m v`, the sample's
  Cartesian position (srcSEP's heliocentric frame, Sun at (0,0,0); the field
  line itself need not start at the origin), the snapshot magnetic-field
  vector and generation, and the particle-step epoch. It has no authoritative
  nucleon count, no slab/2-D turbulence decomposition (its turbulence state is
  E+/E- wave energy), no external time/region/radial factors, and no
  effective-field definition, so models needing them are rejected at startup:
  all spectral, nonlinear, and adapter models; energy-per-nucleon laws and
  table axes; enabled external factors; and effective-field Bohm.
- Accepted: `constant_lambda`, `constant_kappa`, `power_law_lambda`
  (rigidity, total-kinetic-energy, or speed; optional radial and field
  factors), `broken_rigidity_kappa` (optional field factor), mean-field `bohm`,
  `prescribed_lambda_mu_shape`, and `tabulated_parallel` without an
  energy-per-nucleon axis.
- At startup the model is installed once; the Parker provider then calls the
  library's model-specific pointer `ActiveParallelDiffusion` at every
  coefficient sample. `d(kappa)/ds` is formed by the existing refined
  arc-length stencil from those samples. A library failure stops the step with
  `UnresolvedCoefficient`; no value is substituted.
- The model ID and the library SHA-256 configuration fingerprint are printed
  and included in the initialization fingerprint.

Evidence: `make test-parallel-diffusion-binding-unit` (PDB01–PDB05, no AMPS),
`make test-cli-unit` (CLI06, mover precedence), and the library's own
`make -f makefile verify`. In addition, the native srcSEP build (`./Config.pl -application=test/sep_parker_spiral__field_line`,
`make -j`) compiles and links the PIC sampling wrapper and the `main.cpp`
wiring; one-rank `--initialization-only` runs install the model and reject a
missing `physics: parallel_diffusion` block or a missing provider as specified. A transport step that
evaluates the coefficient natively has not run: the shipped example aborts in
the Parker mover's plasma-density check at step 1 with or without this
provider, so no native transport or MPI evidence exists for it yet.
That native evidence was recorded with the schema-4 spelling
(`application.sep.particle_mover = parker`); the schema-6 parser and binding
pass PDB01–PDB05 source-only.  The native `srcSEP/test/run_all_test.sh` series
with the schema-6 decks (2026-10-11, `test_output/run_all_test/srcsep-schema6`)
matches the pre-rewrite baseline: pd-mover 84/84, `run-tests` 83 pass, 1 skip
and the same nine pre-existing errors (CV01, FTE01, OV01–OV05, PARKER01–02);
it does not run this parallel-diffusion example natively, so that run is
still pending.

### Application-owned blocks

| Block path | Required keys | Meaning and validation |
|---|---|---|
| `run` | `time_step_s`; optional `maximum_time_steps` | The positive SI step is installed globally and on every allocated block for every species in the compiled AMPS `SpeciesList`. `maximum_time_steps` in `[1, 2147483647]` is the file layer of `--total-iterations`; absent, the historical driver default is kept. srcSEP3D-only `run` keys (`time_step_mode`, `campaign_seed`, ...) and `run` / `restart` are typed not-supported errors. |
| `application: sep` | `schema_version`, `transport`, nested `turbulence` | `schema_version = 6`. `transport` is `parker`, `focused-diffusion`, or `focused-scattering`; `--particle-mover` overrides it. The `turbulence` block holds the 28 keys listed [above](#the-turbulence-block). |
| `source: shock` | `enabled`, `samples_per_step`, optional `accelerator` and `returning_particles`, plus the selected source's operands | `enabled` must be `true`. `samples_per_step` is a positive integer through `INT_MAX` with the existing CLI override. The default `legacy-net` uses `minimum_energy_j`, `maximum_energy_j`, `injection_efficiency`, and the `spectrum_*` settings for the relative SWCME spectrum. With the reduced net source an explicit return policy accepts `absorb` or its alias `delete`. The `matched-tube` deck contract uses only `seed_fraction` (dimensionless), `seed_kinetic_energy_j`, and `returning_particles = pass` as its physical source settings. It is available for configuration preflight. Native startup refuses it until the downstream transport and transfer are qualified. |
| `species` | `macroparticle_weight` | Positive finite common base AMPS statistical weight installed for every compiled species. Species count, type, mass, charge, and index remain build-time AMPS data and are not redefined here. |
| `observer: ID` | `kind`, `heliocentric_radius_m`, `minimum_energy_j`, `maximum_energy_j`, `energy_bins`, `energy_spacing`, `pitch_angle_bins` | Repeatable named 1-D observer; at least one is required. `kind = field-line-radius` (the srcSEP3D spatial kinds are not supported). Radius is inside the field-line domain; energy bounds are positive and ordered; counts are positive. Spacing is `logarithmic` or `linear`. IDs contain letters, digits, `_`, or `-` and are at most 48 characters. |
| `output` | `initialization_mesh_tecplot_file`, `initialization_field_line_tecplot_file`, `initialization_data_tecplot_file` | Nonempty paths for the geometry tree, finite field line, and native initialized AMPS data. A write failure aborts initialization. |
| `mesh` / `field_line` | `origin_x_m`, `origin_y_m`, `origin_z_m`, `initial_x_m`, `initial_y_m`, `initial_z_m`, `length_m`, `point_count` | Three-dimensional embedding of the 1-D transport line. `point_count >= 2`, maximum 10,000,000, includes both endpoints; `length_m` is positive arc length. The initial point must lie on `mesh.domain.inner_radius_m`. |
| `mesh` / `domain` | `inner_radius_m`, `outer_radius_m` | Positive heliocentric shell radii with `outer > inner`; the AMR root is the cube enclosing the outer sphere. |
| `mesh` | `global_cell_size_m`, `minimum_cell_size_m`, `maximum_level` | Positive target sizes with `global >= minimum`; AMR level is limited to 19. |
| `mesh` / `refinement: solar` | `enabled`, `surface_cell_size_m`, `transition_outer_radius_m`, `profile`, `exponent` | Near-Sun resolution. Profiles are `linear`, `power-law`, or `smoothstep`; exponent is positive. An enabled profile runs from the surface size at the inner radius to the global size at the transition radius. |
| `mesh` / `refinement: tube` | `enabled`, `reference_radius_m`, `radius_at_reference_m`, `radius_mode`, `center_cell_size_m`, `transverse_profile`, `transverse_exponent` | Parker-tube resolution in the plane perpendicular to the line. Radius mode is `physical-constant` or `constant-angular-width`; profile names match the solar profile. |
| `physics: background` | `provider` | Must be `swcme`; `analytic-parker`, `python-interpolator`, `swmf`, and `runtime-model` are srcSEP3D values and typed not-supported errors. There is no `parker` sub-block (D4): the Parker winding speed is the resolved SWCME `ambient.wind_speed` and the rotation rate is the fixed SWCME1D Carrington rate. |
| `physics: shock` | `authority` | Must be `swcme` (`none` is a srcSEP3D value). |
| `physics: swcme` | the canonical SWCME1D set ([below](#canonical-physics-swcme-block)) | Model block; no `source.*` keys (D4) and none of the 3-D-only SWCME keys (D3). |
| `physics: parallel_diffusion` | optional; the library's keys | See [above](#shared-parallel-diffusion-library). |

Boolean values accept `true/false`, `yes/no`, or `on/off`. Output filenames and
all physical values enter the initialization fingerprint; the fingerprint is
computed from normalized values, so comments, layout, and SWCME assignment
order do not change it, and a schema-6 identity cannot collide with a retired
schema-1..4 identity. Command-line SWCME overrides retain their documented
higher precedence. The particle-count CLI options override
`source.shock.samples_per_step` only when explicitly present.

`--initialization-only` executes the real MPI/AMPS initialization path. It
builds and partitions the AMR mesh, allocates blocks, constructs the finite
field line, installs every observer, time step, particle weight, background,
and source configuration, writes all Tecplot products, synchronizes all ranks,
and calls `MPI_Finalize()` before the first `amps_time_step()`. It is therefore
not a parse-only or synthetic-mesh mode. `--initialization-output-dir DIR`
retains the three filenames declared in `output`, replaces only their parent
directory, creates that directory on rank zero, and requires
`--initialization-only`.

The near-Sun requested size is

\[
h_\mathrm{sun}(r)=h_\mathrm{surface}+
P\!\left(\frac{r-r_\mathrm{in}}{r_\mathrm{transition}-r_\mathrm{in}}\right)
(h_\mathrm{global}-h_\mathrm{surface}),
\]

where the profile argument is clamped to `[0,1]`. The transverse tube law uses
the same interpolation with normalized Parker-line distance
`d_perpendicular / tube_radius(r)`. Constant-angular-width mode uses
`tube_radius(r)=radius_at_reference_m*r/reference_radius_m`. In overlap regions
the finer of the solar and tube requests wins, followed by the declared global
minimum/maximum clamp.

AMPS samples `localResolution()` only on a Cartesian probe lattice. A physical
tube narrower than that lattice can cross a coarse block without a probe
falling inside it. The resolution law therefore also evaluates the numerical
capture request `max(center_cell_size_m, 2*d_perpendicular)`. The nearest
lattice point to a curve crossing a cell is within half a cell diagonal, so
this request forces successive refinement along the whole centreline. It fixes
the disconnected Tecplot band without changing the declared physical tube
radius or its transverse profile.

### Canonical `physics: swcme` block

Every physically effective SWCME1D field is mandatory: the keys below are
written in the block, except the particle-spectrum group, which srcSEP
synthesizes from `source: shock` (D4). The application only retains the raw
key, value, and line number (a synthesized assignment carries the line of its
`source: shock` key, so resolver diagnostics point at the line to edit); the canonical resolver owns unit
conversion, preset expansion, validation, the normalized manifest, and the
model fingerprint.

| Group | Required keys |
|---|---|
| Scenario and ambient wind | `preset`; `ambient.wind_speed`, `ambient.density_1au`, `ambient.magnetic_field_1au`, `ambient.proton_temperature`, `ambient.adiabatic_index`, `ambient.alpha_to_proton_ratio`, `ambient.electron_temperature`, `ambient.alpha_temperature`, `ambient.thermodynamic_closure` |
| Parker field | `parker.radial_polarity`, `parker.sin_theta`, `parker.source_radius` |
| CME kinematics | `cme.kinematics`, `cme.launch_radius`, `cme.launch_speed`, `cme.drag_coefficient`, `cme.extrapolation` |
| Shock/source mode | `shock.region_mode`, `shock.acceleration_mode`, `shock.relative_source_weight_per_area` |
| Region geometry | `geometry.sheath_thickness_1au`, `geometry.ejecta_thickness_1au`, `smoothing.shock_width_1au`, `smoothing.leading_edge_width_1au`, `smoothing.trailing_edge_width_1au` |
| Sheath/ejecta closure | `sheath.ramp_power`, `sheath.leading_edge_speed_factor`, `ejecta.density_factor`, `ejecta.speed_factor` |
| Event clock | `event.launch_epoch`, `event.valid_from`, `event.valid_until` |
| Particle spectrum (synthesized; illegal in the block) | `source.particle_mass` ← `spectrum_particle_mass_kg` (`kg`), `source.charge_number` ← `spectrum_charge_number`, `source.energy_min` ← `minimum_energy_j` (`J`), `source.energy_max` ← `maximum_energy_j` (`J`), `source.reference_energy` ← `spectrum_reference_energy_j` (`J`), `source.injection_efficiency` ← `injection_efficiency`, `source.normalization` ← `spectrum_normalization` (`relative-only` → `relative_only`, `reference-differential-intensity` → `reference_differential_intensity`), `source.reference_intensity_si` ← `spectrum_reference_intensity_per_m2_s_sr_j` (`si`) |

`cme.kinematics` accepts the canonical ballistic, DBM, or data-driven modes.
Data-driven mode additionally requires both `cme.data_times` and
`cme.data_radii`; those keys are forbidden for the other modes. The 1-D AMPS
source supports `source.shock.spectrum_normalization = relative-only`
(synthesized `source.normalization = relative_only`); calibrated reference
intensity is accepted by the parser but rejected at model configuration because no adapter yet maps it to the swept-volume
source. Deprecated SWCME compatibility values that have no effect on the
canonical physics are intentionally not accepted as configuration.

The startup gate also requires
`parker.source_radius == mesh.domain.inner_radius_m`. The example therefore uses
`20 Rs = 1.3914e10 m`. The Parker winding of the mesh and field line is taken
from the resolved SWCME wind (`ambient.wind_speed`, resolved at parse time)
and the fixed SWCME1D rotation rate, and `main.cpp` rechecks the agreement
against the final SWCME summary, so mesh winding, background evaluation, and
CME transport cannot silently use different Parker spirals (an
`--swcme-override` of the wind is therefore rejected). The sine of the
colatitude computed from `mesh.field_line.initial_*_m -
mesh.field_line.origin_*_m` must also equal canonical `parker.sin_theta`.

SWCME defines `ambient.magnetic_field_1au` as total field magnitude at that
reference latitude. srcSEP therefore derives, rather than guesses, the signed
radial normalization

\[
B_r(1\,\mathrm{AU})=
\frac{p\,|B|(1\,\mathrm{AU})}
{\sqrt{1+[\Omega(1\,\mathrm{AU}-r_0)\sin\theta/V_\mathrm{sw}]^2}},
\]

where `p = parker.radial_polarity`. The field-line and AMPS-cell Parker fields
use this same signed value with the exact radial `r^-2` law; polarity changes
field direction but never changes the refinement centreline.

### Particle normalization and initialization products

For an active source event, the existing physical source calculation first
computes each species' represented physical count \(N_\mathrm{physical}\) from the selected
shock model, swept flux-tube volume, density, abundance, and canonical injection
efficiency. srcSEP then creates exactly
`source.shock.samples_per_step` particles for that compiled species and assigns the individual AMPS
weight correction

\[
C_w=\frac{N_\mathrm{physical}/W_0}{N_\mathrm{macro}},
\]

where `W0 = species.macroparticle_weight`. Thus the requested computational count
does not change the physical source. A zero physical source creates zero
particles. The historical min/max source-count heuristic and the beginning-of-
line unit-weight override remain only on the no-input legacy path (retired
schema 1 no longer parses).

After final AMR refinement and decomposition, initialization writes:

- `output.initialization_mesh_tecplot_file` through AMPS' distributed mesh writer;
- `output.initialization_field_line_tecplot_file` as one ordered Tecplot POINT zone with
  `arc_length_m`, Cartesian position, heliocentric radius, and requested cell
  size; and
- `output.initialization_data_tecplot_file` through AMPS' native data writer after field,
  timestep, and particle-weight initialization. It includes initialized
  center-node macroscopic data plus `Local Time Step` and `Local Particle
  Weight`. A mixed-species executable inserts `.species-N` before the extension
  so each compiled species has an unambiguous data set.

For each observer, logarithmic edges are
`E_i=E_min*(E_max/E_min)^(i/N)`; linear edges are
`E_i=E_min+i*(E_max-E_min)/N`. Both contain the declared endpoints exactly.
Observer IDs are included in sampling filenames, so observers at the same
radius cannot overwrite one another.

The line writer constructs and validates the full geometry before opening its
destination, preventing an invalid run from leaving a plausible partial file.
The complete annotated reference input is
[`examples/sep_parker_mesh.in`](examples/sep_parker_mesh.in). Focused parser,
geometry, and Tecplot checks are run by `test/run_initialization_tests.sh`.

## B01 source-distribution baseline

`srcSEP` is distributed as source, documentation, reviewed validation inputs,
and test scripts only. Its authoritative classification is
[`SOURCE_MANIFEST.json`](SOURCE_MANIFEST.json). The manifest is enforced by the
AMPS-level package gate rather than by either SEP application, preserving the
rule that `srcSEP` and `srcSEP3D` are independent applications.

Run the focused gate with:

```sh
python3 test/run_tests.py --suite package-hygiene \
  --output-dir test_output/package-hygiene
# Or invoke the AMPS-level auditor directly from the repository root.
python3 tools/sep_package_hygiene.py --root . --self-test
```

The gate rejects retired mover/SWCME sources, native binaries, object and
archive files, dependency files, Python caches, test-output trees, and AMPS
runtime binary data. It also runs an isolated negative control that inserts a
deliberate stale object and verifies that the checker fails. Additional
negative controls cover the retired mover, Python caches, test output, and an
unclassified file. Every physical file must match an explicit manifest
allowlist; generated and retired classifications win over broad source globs.
The optional archive writer normalizes metadata and reopens the result to
verify its exact member set and safe paths before reporting its SHA-256.
Local ignore rules name only generated products; validation JSON/CSV inputs
remain visible.

The removed monolithic mover, full-three-dimensional drift/sample sources, and
application-local SWCME examples were not production objects. Their active
responsibilities are owned respectively by the three canonical field-line
movers, field-line sampling/output, `srcSEP3D`, and `src/models/swcme`. See
`MIGRATION_MANIFEST.md` for symbol-level mappings.

## Stage 3 observational and ensemble registration

`OV01`–`OV05` and `EV01`–`EV02` are registered consistently in
`validation/case_registry.json`, the Python runner, the linked native registry,
and focused Make targets. Their roles are deliberately not interchangeable:

| Cases | Registered status | Meaning |
|---|---|---|
| `OV01`, `OV02` | `release-gate` | fixed-publication observational evidence required for the associated claim |
| `OV03`–`OV05` | `diagnostic-only` | retained comparisons with documented dimensional/connectivity limitations |
| `EV01`, `EV02` | `pilot-incomplete` | calibration/held-out campaign pilots, not release evidence |

Run the dependency-light registry, source, provenance, and dispatch checks
with `make test-ov01-ov05-unit test-ev01-ev02-unit`. The OV target additionally
runs linked callbacks when `SEP_EXECUTABLE` names a configured application;
otherwise it reports that portion as `SKIP`. Publication-owned OV inputs are
fixed defaults and cannot be replaced through `--case-input` while retaining
the registered case identity. See the root `STAGE3_IMPLEMENTATION.md` and
`validation/README.md` for the normalization and evidence contracts.

## B02 canonical SEP-common dependency

The seven provider-neutral kernels have exactly one source and binary owner:
`AMPS/src/models/sep_common`.  No corresponding `.h` or `.cpp` file remains
under `srcSEP/util`. Public srcSEP headers route the canonical names through
`util/sep_common_header_path.h`. In an installed AMPS tree it prefers
`src/models/sep_common/<header>` through the standard `-I$(AMPS_ROOT)`, which
also prevents a stale short-name header from winning by include order. A
detached component build falls back to the public short name supplied by
`-I$(SEP_COMMON_DIR)`. This is a path resolver, not a forwarding copy; both
branches open the same canonical file and the canonical archive remains the
only binary owner.

The fallback is necessary because `sep.h` is included transitively through
`pic.h` while AMPS compiles libraries such as meshAMR. Variables appended by
`build/main/makefile` apply to that child build only and cannot modify a sibling
submake's already-generated compile command. The global AMPS-root include is
part of those commands, so the resolver makes source `srcSEP/sep.h` and copied
`build/main/sep.h` behave identically without modifying `Makefile.conf` or
installing duplicate shared headers.

The same constraint applies to production translation units compiled by the
generic AMPS object rule. Files such as `field_line.cpp`, `diffusion.cpp`, the
private SWCME adapter, and the linked validation cases therefore include
`sep_common_header_path.h` and request each canonical header through
`SRCSEP_SEP_COMMON_HEADER(...)`. A bare `#include "sep_species_source.h"` can
work in a focused local build yet fail after the application is copied to
`build/main`, because the earlier child make cannot add its private include
variables to that later command. Test-only translation units retain short
includes intentionally and receive `-I$(SEP_COMMON_DIR)` explicitly.

`srcSEP/makefile` resolves `SEP_COMMON_DIR` from `AMPS_ROOT`, builds
`sep_common.a`, and inserts the seven canonical objects into `mainlib.a`.
Inserting objects preserves AMPS's existing application-archive link contract;
the archive audit then requires each member exactly once and rejects duplicate
strong symbols.  The same active-makefile algorithm works both at
`AMPS/srcSEP/makefile` and after AMPS copies the application to
`AMPS/build/main/makefile`.  An override is supported only for a deliberately
detached component checkout.

The focused ownership gate is:

```sh
make test-sep-common-ownership-unit
```

It rejects local copies and ad hoc path-qualified shared includes, verifies all
canonical sources, rebuilds and audits exact archive membership, links a real
consumer through that archive, and reproduces both installed makefile layouts
from an unrelated working directory. It also rejects bare shared-header
includes in production `.cpp` files, compiles public and production-source
header surfaces with only `-I$(AMPS_ROOT)`, and repeats the public-header probe
from a synthetic copied `build/main` layout. This directly covers both the
meshAMR/PIC include context and the `field_line.cpp` failure mode.
Dependency-light physics tests compile the same canonical sources with their
sanitizer/debug flags; they do not keep test-only copies.

## Canonical SWCME dependency

SWCME is not stored or built beneath this application. Its single source and
binary owner is `AMPS/src/models/swcme`, shared independently by `srcSEP` and
`srcSEP3D`. The application makefile follows the proven srcSEP3D pattern:

- it derives `AMPS_ROOT` from the active makefile rather than the shell's
  current directory, so the same file works in `AMPS/srcSEP` and after AMPS
  copies it to `AMPS/build/main`;
- it defines `SWCME_DIR=$(AMPS_ROOT)/src/models/swcme` and gives the private
  adapter and validation-registry objects that canonical include root;
- `sep.h` exposes no SWCME header or type. Only
  `adapters/swcme1d_adapter.cpp` includes `swcme1d.hpp`, while its application
  API remains provider-neutral;
- `util/sep_swcme_validation.cpp` privately includes `swcme1d_input.hpp`
  because the native D01-D03 callbacks validate the canonical production
  configuration rather than a copied test schema;
- both SWCME-facing objects have explicit make rules. Older AMPS
  `Makefile.conf` generic recipes do not consistently consume flags appended
  to `CPPFLAGS`, `CXXFLAGS`, or `INCLUDE`, so the explicit recipes pass
  `-I$(SWCME_DIR)` in both the source tree and copied `build/main` tree;
- it builds the canonical `swcme.a` and inserts its one production member,
  `swcme3d.o`, exactly once into `mainlib.a`; and
- source-only validation uses the same `SWCME_DIR` and never searches for an
  application-local fallback.

`SWCME_DIR` can be overridden for a deliberately detached checkout. No
override is needed in the installed AMPS layout. The former
`swcme----moved-out` tree and root-level SWCME demo are absent; the maintained
provider sources, demonstrations, tests, and documentation all live under
`src/models/swcme`.

The focused relocation gate is:

```sh
make test-swcme-relocation-unit
```

It reproduces both source and copied-build layouts, compiles both the
provider-neutral adapter API and the canonical-header implementation, and
rejects application-local SWCME sources, wrappers, public-header copies,
implementation namespaces, or path-qualified includes. It also rebuilds and
audits the one-member canonical archive before compiling the private adapter.
`make strict-production` delegates to the enclosing `make amps` build and then
audits `AMPS/build/main/mainlib.a` to require exactly one member for every
SEP-common kernel and exactly one `swcme3d.o`, with no duplicate strong symbol.

### D01 fail-closed SWCME background handling

The 1-D adapter no longer clips every sub-domain radius or converts malformed
density, speed, and divergence to zero. `QueryAtRadius` returns a typed,
transactional result containing one immutable SI sample. Production defaults to
`--swcme-failure-policy strict`; `clamp-radius` and `diagnostic-fallback` are
explicit, fingerprinted experimental policies. Every recovery is counted and
reported at shutdown. Shock injection treats an unrecovered query as a fatal
background-consistency error and prints rank, epoch, radius, failed field, and
source-state ID instead of silently injecting no particles.

The fallback sample can be set with `--swcme-fallback-density` `[m^-3]`,
`--swcme-fallback-speed` `[m/s]`, and `--swcme-fallback-divergence` `[s^-1]`.
All values are validated and stored in the frozen run/restart fingerprint even
when strict mode leaves them dormant. Detailed lifecycle and physics behavior
is documented in [BACKGROUND_STATE.md](BACKGROUND_STATE.md). Run the focused
gate with `make test-swcme-fail-closed-unit`. The identical callback is linked
into the native C++ registry as extended test `D01`, so
`test/run_tests.py --amps ../amps --all ...` executes it automatically in an
isolated process.

### D02 general SWCME and shock configuration

`src/models/swcme/swcme1d_input.hpp` now owns the one textual configuration
schema. It expands `fast`/`slow`, applies input-file and CLI/programmatic layers,
converts explicitly named units into canonical public units, calls the existing
model/source validators, and emits a deterministic normalized manifest plus
fingerprint. srcSEP transports assignments through its private adapter and does
not duplicate canonical model fields.

Standalone input uses a `SWCME1D on` block; see
[`PARAM.SWCME1D.example`](PARAM.SWCME1D.example). Repeatable
`--swcme-override 'key=value unit'` values have the final authority. The schema
covers ambient wind, Parker settings, ballistic/DBM/data-driven CME kinematics,
shock acceleration representation, region geometry/smoothing, launch and
validity epochs, source species, energy bounds, normalization, and injection
efficiency. With a schema-6 runtime input file (`-input`), the `physics: swcme`
block supplies this layer and the source keys come from `source: shock`
([above](#complete-initialization-input-shared-sep-schema-6)). The resolved energy interval and efficiency drive the existing 1-D
injector; relative shock source weight multiplies its swept-volume source. AMPS
species mass/charge are checked against the resolved source after AMPS setup.

Invalid or duplicate input is rejected before mesh construction with key,
authority layer, and source line. Equivalent effective configurations produce
the same field-order-canonical fingerprint regardless of assignment order. A
coupled host uses the parser-free `ConfigurationRequest` API. Focused coverage
is `make test-swcme-configuration-unit`.

The identical configuration callback is linked into the native C++ registry as
extended test `D02`. Both the focused Make target and `amps --test D02` use
`util/sep_swcme_validation.cpp`; there is no second expected-value
implementation that can drift away from the production-registry gate.

### D03 configured AMPS, MPI, refresh, and restart integration

D03 closes the source-only evidence boundary with a configured enclosing AMPS
build and short native campaigns. Every production mover must run in serial and
in at least two distinct MPI decompositions, refresh the SWCME state, complete
at least one validated particle dispatch, and produce a canonical artifact that
is byte-identical across decompositions. A checkpointed/resumed trajectory must
also match its uninterrupted trajectory exactly.

The driver reduces the process-local mover-dispatch and D01 query/recovery
counters after the final timestep. It independently checks that all ranks have
the same SWCME state ID and epoch before printing `mpi_consensus=pass`. The
Python gate archives the build and launch commands, tool versions, executable,
configuration and log checksums, run/SWCME fingerprints, artifacts, and exact
comparison groups in one JSON evidence record.

A missing native tree or reviewed campaign is an explicit `SKIP` during
development and a nonzero `INCOMPLETE` result in `--release` mode. Release mode
requires `--rebuild` and cannot reuse an existing binary. See
[NATIVE_INTEGRATION.md](NATIVE_INTEGRATION.md) for the manifest schema,
site-placeholder boundary, algorithms, evidence interpretation, and complete
commands.

Extended registry test `D03PRE` is a bounded prerequisite check executed by
Python `--all`: it verifies the exact three linked mover names/capabilities and
two monotonic SWCME refresh generations with a canonical fingerprint. It is
deliberately named as a preflight and cannot satisfy the D03 release gate; only
the external campaign can launch multiple decompositions, compare canonical
artifacts, and establish checkpoint/resume equivalence.

This source includes the Step 1 selectable standalone component-test registry,
the Step 2 immutable background/clock boundary, the Step 3 common SI flux-tube
geometry/source normalization, the Step 4 production mover API, the Step 5
field-line-only scope boundary, the Step 6 common transport numerics, the Step
7 canonical Parker solver, the Step 8 coefficient-driven focused-transport
solver, the Step 9 event-driven mean-free-path mover, the Step 10 shared
coefficient registries, the Step 11 authoritative/restartable turbulence
subsystem, and the Step 12 deterministic parallel-reduction contract.
Step 13 adds reportable, fail-closed acceptance fixtures, Step 14 removes
the retired mover implementations/aliases while enforcing a clean source
handoff, and Step 15 adds a claim-separated scientific-validation campaign.
The numbered campaign now includes linked-application cases `CV01`–`CV12`,
Routine manufactured cases `IV01`–`IV05`, and the Extended scalar turbulence
diagnostic at selector `IV06`.
Cross-model cases `XM01`–`XM03` add an independent focused-transport PDE
comparison, a publication-informed M-FLAMPA transport benchmark, and a linked
Earth-observation comparison for the 2013 April 11 event. XM03 now generates
its Parker-transport spectrum inside the selected executable and compares it
with ACE/EPAM, GOES-13/EPEAD, and SOHO/ERNE data from Liu et al. Figure 12; it
does not require or accept an external model export.
They cover ballistic streaming; constant/nonuniform spatial diffusion;
adiabatic cooling; magnetic focusing; Legendre pitch diffusion; telegraph and
first-passage transport; planar DSA; turbulence advection and growth; and
closed particle-wave exchange. IV01–IV05 couple Parker geometry,
scattering/focusing, manufactured multi-coordinate transport, moving grids,
and moving shocks through the same native registry and evidence contract.
The scalar IV06 diagnostic retains the historical prescribed growth and
scattering control as a software regression. Its four-spectrum physics
requirement remains open.
See [STEP13_CHANGE_MANIFEST.md](STEP13_CHANGE_MANIFEST.md),
[STEP14_CHANGE_MANIFEST.md](STEP14_CHANGE_MANIFEST.md), and
[STEP15_CHANGE_MANIFEST.md](STEP15_CHANGE_MANIFEST.md). The CV06–CV12 design,
scope, evidence contract, and commands are summarized in
[CV06_CV12_VALIDATION_IMPLEMENTATION.md](CV06_CV12_VALIDATION_IMPLEMENTATION.md).
The integrated geometry/operator, moving-grid/shock, and nonlinear-feedback
cases are documented in
[IV01_IV06_VALIDATION_IMPLEMENTATION.md](IV01_IV06_VALIDATION_IMPLEMENTATION.md).
XM equations, publication sources, reference extraction, inputs, and evidence
limits are documented in
[XM01_XM03_VALIDATION_IMPLEMENTATION.md](XM01_XM03_VALIDATION_IMPLEMENTATION.md).
Retired names remain
mapped in [MIGRATION_MANIFEST.md](MIGRATION_MANIFEST.md).
Self-consistent Alfvén turbulence remains a production subsystem and uses the
same physical area and volume as injection and particle sampling.

## Field-line-only production scope

`srcSEP` advances particles only by a scalar coordinate on a magnetic field
line, plus parallel/normal momentum state. The line itself remains embedded in
three-dimensional space and continues to carry three-component IMF, plasma,
electric-field, and SWMF/SWCME state. This distinction is enforced at compile
time: the enclosing AMPS configuration must enable field-line mode and attach
particles to field-line segments.

Step 5 removed the Parker3D, 2019 He, Kartavykh, Borovikov, drift, and default
Boris dispatch implementations; their macros, Cartesian particle offsets,
cell-data derivative support, and mesh-cell particle-list paths are also gone.
The public mover set remains exactly `parker`, `fte-dmumu`, and `fte-mfp`.

At the user's direction, the spatial-neighborhood sampling module was removed
now. Field-line observer sampling remains available and reports density, flux,
return flux, pitch angle, energy, Larmor radius, and mean free path through
`SEP::Sampling::InitSingleFieldLineSampling`. Outputs that require collecting
particles in a three-dimensional volume around an arbitrary Cartesian point
are temporarily unavailable in srcSEP and should be hosted by the separate 3-D
application. See [STEP5_CHANGE_MANIFEST.md](STEP5_CHANGE_MANIFEST.md) for the
complete transfer boundary.

## Flux-tube geometry and source units

`SEP::FieldLine::FluxTubeGeometry` returns area in m² and volume in m³. With
valid magnetic data it enforces `A|B| = constant`; otherwise the application
must configure an explicit area profile. Segment population, solar-wind and
shock sources, wave-energy density, growth rates, turbulence transport, and
sampling all consume this interface.

Shock-source efficiency is configured once through `InjectionEfficiency` for
analytic, SWCME, and SWMF providers. The historical hard-coded particle-weight
override has been removed, and MeV input energies are converted to joules before
SI momentum routines. See [FLUX_TUBE_GEOMETRY.md](FLUX_TUBE_GEOMETRY.md) for the
API, fallback policy, normalization contract, and focused-test definitions.

## Production mover API

The supported public mover set is now exactly `parker`, `fte-dmumu`, and
`fte-mfp`. `--list-movers` reports their field-line representation, turbulence,
and coefficient capabilities without initializing AMPS. A single adapter
validates particle and field-line attachment state before dispatch. Main-loop
physics queries mover capabilities and no longer compares function addresses.

Step 14 closes the legacy-name transition period: only the three names printed
by `--list-movers` are accepted. Ambiguous movers, direct-wave experimental
movers, former aliases, and 3-D trajectory names all fail before model
initialization. Startup metadata prints the canonical choice, coefficient
authority, and active `Dxx`, `Dmumu`, and mean-free-path providers. See
[PRODUCTION_MOVER_API.md](PRODUCTION_MOVER_API.md) for the runtime contract and
[MIGRATION_MANIFEST.md](MIGRATION_MANIFEST.md) for every retired replacement.

AMPS reaches the selected mover through generic PIC's runtime dispatch. The
deck `input/test/sep_parker_spiral__field_line.input` defines
`_PIC_PARTICLE_MOVER_LEGACY_SETTINGS_` as `_PIC_MODE_OFF_`, and `amps_init()`
registers `SEP::Mover::DispatchProductionMover` with
`PIC::Mover::SetUserDefinedParticleMover`; that dispatcher runs the mover chosen
by `--particle-mover`. The deck's `_PIC_PARTICLE_MOVER__MOVE_PARTICLE_TIME_STEP_`
macro still names `::SEP::ParticleMover`, the same dispatcher, for boundary
injection paths that call the macro directly. Build with
`./Config.pl -application=test/sep_parker_spiral__field_line` and `make -j`.
The deck keywords `Mover`, `ParticleTrajectoryIntegrationAlongFieldLine3D`, and
`PerpendicularDiffusionMode` only edited the removed, never-compiled
`mover.cpp`; `input/sep.input.pl` now ignores them with a warning, and
`AdiabaticCooling` sets `SEP::AccountAdiabaticCoolingFlag` in
`mover_state.cpp`.

## Common and canonical transport numerics

All public mover shells now share one validated particle representation, one
physical-distance field-line advance, one attachment path, one
`d ln|B|/ds` focusing convention, exact plasma-frame adiabatic cooling, and
explicitly keyed random streams. All three canonical paths use strict
relativistic conversion and named composable timestep limits;
invalid input and a stability-limit underflow are errors rather than silent
clamps.

The canonical Parker mover advances the Itô process
`ds=[d(kappa)/ds+kappa*dln(A)/ds]dt+sqrt(2*kappa) dW`, on the material line,
with `A |B|=Phi`, `kappa` and its SI gradient supplied together by
`SpatialDiffusionProvider`. These fixed-number representatives carry the
physical-number measure `4 pi p^2 A f ds dp`; mapping metres to the segment
coordinate does not supply the tube-area drift. Physical U remains available
for strain, cooling and shock-relative speed. The canonical
`fte-dmumu` mover obtains `Dmumu`, `dDmumu/dmu`, provenance, and turbulence-state
identity from `PitchAngleDiffusionProvider`; it uses symmetric deterministic /
stochastic / deterministic splitting, reflective pitch-angle boundaries, and
midpoint streaming. The canonical `fte-mfp` mover samples exact exponential
waiting times with event rate `nu=v/lambda`, treats `lambda=+infinity` as the
ballistic limit, applies focusing/cooling between events, and redistributes
pitch angle isotropically in the selected Alfvén-wave frame with exact Lorentz
velocity transforms. The QLT Kolmogorov spectrum is normalized so its integral
is `deltaB^2` and `Dmumu` is returned in s^-1.

Neither mover mutates shared wave arrays from a particle worker. Coupling
records are self-contained (stable particle ID, species, statistical weight,
snapshot generation, pre/post momentum, interval, event, branch, and boundary
metadata) and are published once each in-domain interval completes. Boundary
exit records are clipped to the exact endpoint before particle deletion. The
post-`PIC::TimeStep()` update rejects duplicate physical keys and sorts without
using particle-buffer addresses, thread IDs, or ranks. See
[TRANSPORT_NUMERICS.md](TRANSPORT_NUMERICS.md) and the Step 6–10 change manifests
for equations, contracts, tests, and limitations.

WP01–WP10 additionally make `SEP::Turbulence::PICAdapter::Advance` the sole
reachable production turbulence mutation entry for standalone and coupled
library stepping. The adapter converts legacy shock/coupling sources inside one
transaction, maps authoritative PIC segment state into the common core, runs
the configured operator order, exports the authoritative representation, and
derives output fields. See
[WP01_WP10_IMPLEMENTATION.md](WP01_WP10_IMPLEMENTATION.md) for the work-package
mapping and validation boundary.

WP11–WP20 add bounded Milstein pitch-angle diffusion, named local error
budgets, source-bound coefficient inputs, repaired constant/Jokipii/Florinskiy
providers, adaptive spatial-diffusion quadrature, species-aware transport and
injection, named turbulence scales, and typed ballistic compatibility. The
implementation, equations, configuration behavior, per-package verification,
and native-review boundary are recorded in
[WP11_WP20_IMPLEMENTATION.md](WP11_WP20_IMPLEMENTATION.md).
The executed source-only evidence and explicit native/external-data boundary are
summarized in
[WP11_WP20_VALIDATION_REPORT.md](WP11_WP20_VALIDATION_REPORT.md).

WP21–WP30 repair analytical shock evolution/restart, general field-line shock
intersections, injection-spectrum normalization and semantic RNG keys, shock
turbulence ledgering, per-line magnetic flux, strict particle diagnostics,
unit-bearing sampling products, transactional output, and immutable run control.
See [WP21_WP30_IMPLEMENTATION.md](WP21_WP30_IMPLEMENTATION.md) for the formulas,
configuration/provenance contracts, production wiring, and limitations, and
[WP21_WP30_VALIDATION_REPORT.md](WP21_WP30_VALIDATION_REPORT.md) for executed
evidence versus blocked native/external gates.

WP31–WP41 add shared turbulence stiffness planning and typed exceptional paths,
configured particle-population invariants and lineage, a fail-closed native
adapter observation contract, a generated 90-case compatibility matrix, global
system checkpoint ledgers, versioned seed panels, bounded property/fault tests,
an instrument forward model, deterministic performance counters, and evidence-
level governance. See
[WP31_WP41_IMPLEMENTATION.md](WP31_WP41_IMPLEMENTATION.md) for each package's
why/what/how contract and
[WP31_WP41_VALIDATION_REPORT.md](WP31_WP41_VALIDATION_REPORT.md) for executed
versus blocked evidence.

B05 classifies every WP42–WP64 item before it can affect the production build.
The authoritative, machine-readable decision record is
[WP42_WP64_DISPOSITION.json](WP42_WP64_DISPOSITION.json): WP42–WP58 and
WP61–WP62 are dependency-light experimental component APIs, while WP59, WP60,
WP63, and WP64 are native/external evidence gates. The four experimental
implementation files compile and run under strict warnings and sanitizers, but
are deliberately absent from `MAINLIBOBJ`; therefore their focused tests are
not evidence that a production mover calls them. Two supporting contracts were
accepted into active code because existing production paths consume them:
`ParkerMeasure` names the phase-space measure used by Parker transport, and an
event-driven wave contribution now carries the actual resonant branch and
pre/post-event particle momenta rather than reconstructing them from limiter
shell endpoints. See
[WP42_WP64_IMPLEMENTATION.md](WP42_WP64_IMPLEMENTATION.md) for algorithms and
promotion criteria and
[WP42_WP64_VALIDATION_REPORT.md](WP42_WP64_VALIDATION_REPORT.md) for the exact
evidence boundary.

All three movers obtain coefficients through one registry. Canonical CLI names
select coefficient authority (`prescribed`, `self-consistent`, `swmf`), spatial
closure (`from-dmumu`, `from-mfp`, or Parker-only `parallel-diffusion-library`
with a `physics: parallel_diffusion` input block), pitch-angle provider (`configured`,
`constant`, `jokipii-1966`, `florinskiy`), MFP
model (`qlt`, `qlt1`, `tenishev-2005`, `chen-2024`, `from-spatial`), and invalid
value policy (`fail`, `ballistic`). Conversion cycles and source/ownership
mismatches are rejected rather than inferred.

The WP11–WP20 registry also exposes resonance-gap and turbulence-amplitude
policies and makes spectrum, correlation, quadrature, and mover-error scales
named configuration. Coupled sources require a source-bound provider and never
fall back to the legacy configured callback. Parker configurations that could
produce infinite spatial diffusion fail during preflight, while `fte-mfp`
retains the exact ballistic zero-event-rate state.

The controlled mover cases `PARK01`–`PARK07`, `FTED01`–`FTED08`, and
`FTEM01`–`FTEM08` are now descriptors in the same selectable component-test
registry used by the linked CLI. The source-only sanitizer targets execute
those exact callbacks. Analytical references include convection, diffusion
moments, cooling, Itô drift, waiting/event statistics, ballistic transport,
first passage, persistent-random-flight transport, automatically calculated
refinement order, and Legendre-mode pitch-angle decay. See
[CONTROLLED_COMPONENT_VALIDATION.md](CONTROLLED_COMPONENT_VALIDATION.md) for
equations, tolerances, and commands.

## Authoritative turbulence and reproducibility

Turbulence source is explicit and independent of the mover: `prescribed`,
`self-consistent-integrated`, `self-consistent-spectral`, `swmf-read-only`, or
`swmf-initial-then-local`. Exactly one integrated or spectral state is
authoritative. A fixed driver order applies sources, particle exchange,
CFL-subcycled advection, reflection, cascade/dissipation, synchronization,
diagnostics, and checkpoint accounting. Prescribed and SWMF-read-only states
are immutable; the SWMF-to-local path requires a one-time epoch/checksum
handoff.

Every update produces a signed energy ledger. Boundary policies, remap,
spectral grid, pending coupling, RNG metadata, operator phase, and accumulated
ledger are restartable. Worker contributions use physical keys and one
canonical reduction order, while random streams use campaign, particle, step,
and purpose keys. See [TURBULENCE_MODEL.md](TURBULENCE_MODEL.md),
[STEP11_CHANGE_MANIFEST.md](STEP11_CHANGE_MANIFEST.md), and
[STEP12_CHANGE_MANIFEST.md](STEP12_CHANGE_MANIFEST.md). The exact source-only
results and native-build boundary are recorded in
[STEPS10_12_VALIDATION_REPORT.md](STEPS10_12_VALIDATION_REPORT.md).

WP31 declares the production time integrator as first-order Lie splitting and
chooses one stage count from advection, source, reflection, and cascade limits.
`--turbulence-operator-safety`, `--turbulence-max-source-fraction`,
`--turbulence-max-cascade-fraction`, `--turbulence-min-substep`, and
`--turbulence-max-substeps` configure and fingerprint this policy. Corrections,
rejected source energy, physical zeros, and per-operator work are explicit.

The bounded WP01--WP10 contract gate is available as
`make test-wp01-wp10-unit` (or `./test/run_wp01_wp10_tests.sh`). It compiles
only dependency-free numerical contracts; the production PIC adapter still
requires the enclosing AMPS configuration.

The corresponding WP11--WP20 gate is available as
`make test-wp11-wp20-unit` (or `./test/run_wp11_wp20_tests.sh`). It executes ten
focused physics/numerics tests with ASan/UBSan and verifies production source
wiring without claiming a native AMPS result.

`TURB02`–`TURB23` and `TURBOWN01` are also registered with the common CLI.
The new `TURB21` test advects a nonuniform periodic sine profile and measures
L1 convergence and energy conservation against exact translated cell averages.
`TURB22` compares the complete wave-energy growth history with an analytically
integrated linear-in-time source. It validates application and accounting of a
known growth source; it deliberately does not claim to validate the separate
QLT calculation that derives that source from particle distributions. These
cases strengthen the earlier uniform-state and one-step invariants without
replacing the AMPS/PIC/MPI-dependent coupled growth-rate validation.
`TURB23` independently calculates the kinetic-energy change of controlled
macro-particles scattered in both resonant Alfvén-wave branches, applies the
opposite signed wave-energy increments, and requires particle-plus-wave total
energy and the turbulence ledger to close to `2e-12 J`.

## Background state and time

PIC owns the single authoritative simulation clock. The standalone global time
and separate SWCME launch counter have been removed; SWCME state is now prepared
at the exact PIC epoch before the particle step instead of one iteration late.
Shock motion and output timestamps read the same clock through
`SEP::Background::SimulationTimeSeconds()`.

Every call to a configured particle mover occurs inside one immutable background
read phase. Its const snapshot declares the provider, ownership, epoch, validity
interval, field-line generation, configuration fingerprint, and provenance.
Analytic/SWCME updates are model-owned, SWMF imports are read-only, and a
provider change is rejected unless SWMF data have first been copied and an
explicit local-evolution handoff is published. Background publication is
rejected while `PIC::TimeStep()` is moving particles.

See [BACKGROUND_STATE.md](BACKGROUND_STATE.md) for the data contract, update
order, API, ownership rules, units, tests, and current limitations.

## Stage 1–2 runtime correctness closure

The common application entry point, `amps_time_step()`, now owns the only live
`PICAdapter::Advance` call. It enters one immutable particle read phase, runs
`PIC::TimeStep()`, ends that read phase, and then advances turbulence once with
the previous and current shock radii. Standalone `main.cpp` never performs a
second turbulence transaction. This ordering applies equally to analytic,
SWCME, and coupled-library execution and prevents shock injection, advection,
reflection, cascade, and particle-wave exchange from being applied twice.

Startup writes are also source-owned:

- self-consistent integrated and spectral sources receive the local analytical
  wave initializer;
- prescribed and SWMF-read-only sources retain their provider values;
- `swmf-initial-then-local` retains the imported generation until the explicit
  one-time handoff copies it into locally owned turbulence state;
- fixed analytic generated-domain startup preflights B/U and installs the
  existing radial density with coherent initial previous B/U/n; generated U
  uses its declared origin/speed and imported list velocities are preserved;
  SWCME and SWMF plasma arrays are never overwritten; and
- the standalone driver publishes a prepared SWCME generation only when SWCME
  is the configured provider. Analytic and SWMF generations are prepared by the
  common snapshot boundary.

Native mover fixtures `FTE01`, `PARKER01`, and `PARKER02` now publish one
background generation before dispatch and open `ParticleReadPhase` only after
their temporary field-line data are installed. The scope closes before fixture
restoration, so setup/cleanup remains mutable while every production mover call
observes the same immutable generation. The source-only CV01 compile gate adds
the repository root explicitly, resolving canonical
`src/models/sep_common/...` headers independently of the caller's working
directory or a stale AMPS build tree. The same explicit root is used by the
CV02–CV12 and IV01–IV06 source compiles, so the complete controlled analytical
portfolio has one detached-header contract.

Run the focused Stage 1–2 boundary audit and numerical gates with:

```sh
make test-stage1-stage2-contracts
make test-state-unit
make test-turbulence-core-unit
make test-cv01-unit
```

`test-cv01-unit` always performs its strict source compile. It reports the
linked CV01 campaign as `SKIP` when `SEP_EXECUTABLE` is unavailable rather than
substituting a standalone model and calling that native application evidence.

The standalone driver obtains coefficient declarations through `sep.h`, which
routes them to `src/models/sep_common` with
`SRCSEP_SEP_COMMON_HEADER(sep_coefficient_registry.h)`. It must not include the
retired `util/sep_coefficient_registry.h`: loading both physical headers in one
translation unit produces duplicate `Provider`, `Ownership`, snapshot, and
coefficient definitions even though their contents look identical.

## Step 15 scientific validation

Step 15 adds four stable validation cases after the numerical architecture has
stabilized. `VAL01` compares Parker diffusion/cooling with independent
analytical solutions. `VAL02` compares the two focused movers under a matched
mean-free-path closure using pitch moments, diffusion, onset, peak, and
fluence. `VAL03` compares the Dmumu ensemble with a separately implemented
finite-volume solver under an identical coefficient history. `VAL04-SWCME`
passes real SWCME adapter states through the immutable background boundary and
production Parker kernel and also requires an active SWCME shock source.

The release report keeps numerical, cross-mover, cross-model, coupled, and
observational evidence separate. A complete coupled result additionally
requires a checksum-verified real SWMF replay. Observational readiness requires
held-out spacecraft products, uncertainty metadata, instrument forward
operators, and onset, anisotropy, spectra, fluence, decay, and
multi-spacecraft-longitude metrics. Missing external evidence is
`INCOMPLETE`; manufactured data cannot be labelled observational. See
[validation/README.md](validation/README.md) and
[STEP15_VALIDATION_REPORT.md](STEP15_VALIDATION_REPORT.md).

The evidence classes have intentionally separate commands:

```sh
make test-controlled-analytical
make test-native-amps-validation SEP_EXECUTABLE=/path/to/amps
make test-swmf-validation SWMF_MANIFEST=/evidence/swmf-replay.json
make test-observational-validation \
  OBSERVATIONAL_MANIFESTS="/evidence/event-1.json /evidence/event-2.json"
```

A successful controlled or native command cannot satisfy either external-data
gate. SWMF and observational targets require checksum-verified `PASS`
manifests; the observational target also requires the union of supplied
held-out events to cover every declared metric family.

## Standalone component-test CLI

The registry extends the existing parser in `util/sep_cli.cpp`; there is no
second parser.  These commands are available only through the standalone
executable:

```sh
../amps --list-tests
../amps --test DXX01
../amps --test=DXX01 --test=TURB01
../amps --test-group parker
../amps --test-group=turbulence
../amps --test-group fte-dmumu
../amps --test-group fte-mfp
../amps --test PARK07 --test FTED08 --test FTEM08
../amps --test TURB21 --test TURB22 --test TURB23
../amps --all-tests
../amps --all-tests --test-json results.json --test-junit results.xml
```

IDs and group names are case-insensitive.  Repeated/overlapping selectors run a
test once, in stable ID order.  `--all-tests` includes only tests classified as
`routine`; expensive `extended` tests remain visible and can be selected by ID
or group.  `--list-tests` exits before post-compile input, AMPS, field lines,
turbulence, SWCME, or output initialization.

Every execution selector is test-only: the driver resolves it before expensive
initialization, initializes the maximum prerequisite declared by the selected
tests, prints one MPI-root summary, and exits before `TestManager()` and the
production timestep loop.  `FAIL` returns status 1, `ERROR` returns status 2,
and selections containing only `PASS`/`SKIP` return 0.  A skipped test remains
labelled `SKIP`; it is never presented as a successful scientific assertion.
Any positive/non-finite `assertion_failures` metric converts a nominal callback
PASS into FAIL. Requested JSON/JUnit output is acceptance evidence: inability to
create either report is ERROR/status 2, and both formats retain IDs, seeds,
configuration, metrics, messages, durations, and artifact paths.

### Python campaign runner and analytical figures

Keep the two application runners in their own directories. The field-line
runner is `srcSEP/test/run_tests.py`; `srcSEP3D/test/run_tests.py` uses a
different standalone build and must not replace it. A normal native command
such as `test/run_tests.py --amps ../amps --all --output-dir test_output/all`
uses the supplied linked srcSEP executable: it lists its registry and launches
each test separately. It does not invoke `make` or build `test/stage1`.
That target and `clean-standalone` belong to srcSEP3D. Only an explicit
`--rebuild` requests the configured enclosing AMPS clean/build route.
Source-only checks use the documented `--suite`/Make targets instead.

If either native command reports `No rule to make target 'test/stage1'` or
`'clean-standalone'`, restore the field-line runner under `srcSEP/test`.
Adding dummy targets to the srcSEP makefile does not restore the application-
specific registry, validation case routing or evidence contract. See the
[runner documentation](test/README.md#python-runner-and-analytical-comparison-plots)
for the maintained commands and verification procedure.

`test/run_tests.py` is the single orchestration interface for selecting one,
several, a group, the bounded routine set, or every registered test. It calls
the production registry rather than duplicating test selection or physics in
Python. The default figure formats are PNG and EPS:

```sh
# Run Test 01 / CV01 in the linked application, then compare its output with
# the independent characteristic and create PNG/EPS figures.
python3 test/run_tests.py --amps /path/to/amps --validation-case CV01 \
  --output-dir /absolute/path/to/evidence/CV01

# Run CV02-CV05 together; each still invokes the selected linked application.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case CV02 --validation-case CV03 \
  --validation-case CV04 --validation-case CV05 \
  --output-dir /absolute/path/to/evidence/CV02-CV05

# Run the advanced controlled portfolio. CV06-CV09 are extended stochastic
# cases; CV10-CV12 are bounded deterministic/conservation cases.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case CV06 --validation-case CV07 \
  --validation-case CV08 --validation-case CV09 \
  --validation-case CV10 --validation-case CV11 \
  --validation-case CV12 \
  --output-dir /absolute/path/to/evidence/CV06-CV12

# Run all required-nightly integrated manufactured cases.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case IV01 --validation-case IV02 \
  --validation-case IV03 --validation-case IV04 \
  --validation-case IV05 --validation-case IV06 \
  --output-dir /absolute/path/to/evidence/IV01-IV06

python3 test/run_tests.py --amps /absolute/path/to/amps \
  --validation-case XM01 --validation-case XM02 --validation-case XM03 \
  --output-dir /absolute/path/to/evidence/XM01-XM03

# Discover stable IDs from the linked executable.
python3 test/run_tests.py --amps /path/to/amps --list

# Run any chosen cases; --test and --group may each be repeated.
python3 test/run_tests.py --amps /path/to/amps \
  --test PARK07 --test FTED08 --group turbulence \
  --output-dir /absolute/path/to/evidence/selected

# Run the bounded native set, or literally every discoverable test including
# extended Monte Carlo cases. The latter can be substantially more expensive.
python3 test/run_tests.py --amps /path/to/amps --routine \
  --output-dir /absolute/path/to/evidence/routine
python3 test/run_tests.py --amps /path/to/amps --all \
  --output-dir /absolute/path/to/evidence/all

# After changing C++ registry sources, rebuild the enclosing application before
# discovery. MAKEFLAGS parallelizes compilation, not registry execution.
env MAKEFLAGS="-j16" python3 test/run_tests.py --amps /path/to/amps --all \
  --amps-source /path/to/AMPS --make-config /path/to/AMPS/Makefile.conf \
  --rebuild --output-dir /absolute/path/to/evidence/all-rebuilt

# Run the dependency-light analytical mover/turbulence suite without AMPS.
python3 test/run_tests.py --suite controlled-analytical \
  --output-dir /absolute/path/to/evidence/controlled

# Re-render a previously retained registry report without rerunning physics.
python3 test/run_tests.py --from-json results.json \
  --output-dir /absolute/path/to/evidence/figures
```

The Python `--all` mode is fault-isolated. It filters the human-readable
`ID | ...` table heading from `--list-tests`, then launches one selected test
per process instead of passing every ID to one AMPS invocation. Each exact
command and normalized `RESULT ID: PASS|FAIL|SKIP|ERROR` line is printed as it
runs. The discovered set includes extended IDs `D01`, `D02`, and `D03PRE`.
A crash, timeout, or missing child report becomes a retained `ERROR` and
does not stop later IDs. CV/IV/XM IDs are run through their registered
validation entrypoints so required case inputs and independent references are
constructed before the linked `amps --test ID --test-input ...` call. The
aggregate JSON/JUnit and final TOTAL/PASS/FAIL/SKIP/ERROR summary cover the
whole discovered portfolio; per-ID evidence is retained under
`individual/<ID>/`.

Make-backed `--suite` selections use the same evidence model. Each receives a
stable `SUITE-*` record containing the exact command, start/end time, duration,
return code, and bounded output excerpt even if compilation fails before a C++
registry can start. Child registry reports are merged with those outer records.
Timeouts, missing launchers, and signals are `ERROR`; ordinary nonzero suite
exits are `FAIL`. A suite may request `SKIP` either by exiting 77 when invoked
directly or by emitting the exact `SRCSEP_SUITE_RESULT=SKIP` marker and exiting
successfully through Make, which does not preserve recipe status 77.
Fail-fast-blocked later suites are also `SKIP`. JSON, JUnit, terminal counts,
`run_manifest.json`, and the process exit code are all derived from the merged records with precedence
`ERROR (2) > FAIL (1) > PASS/SKIP (0)`.

The terminal summary ends with separate `Failed tests (N)` and `Error tests
(N)` lists. Each entry contains the test ID and its normalized diagnostic, so
the cases requiring attention remain visible without searching the complete
run log. A category with no affected tests explicitly prints `none`.

For an analytical case, a reported CSV artifact with conventional coordinate,
`numerical`/`model`, and `analytical`/`exact` columns becomes a pointwise
solution overlay. When a C++ test reports only an error, moment, convergence
order, or conservation residual, the runner instead plots that numerical
metric against its analytical reference or acceptance limit and labels the
figure as metric-level evidence. It never reconstructs an expected solution
with production model code. `run_manifest.json`, the authoritative registry
JSON/JUnit reports, `analytical_plot_manifest.json`, the command log, and
`plots/*.{png,eps}` remain together in the selected output directory.
CV01 first verifies that the selected linked executable advertises the case,
then runs all six numerical realizations through `amps --test CV01`. It writes
native JSON/JUnit, raw model and independent reference states for periodic/open
boundaries at all three timesteps, particle and packet-moment tables, a
four-panel diagnostic, the resolved input, and checksummed executable
provenance. A missing or stale binary is an error, never a Python/standalone
fallback. See
[validation/cases/CV01/README.md](validation/cases/CV01/README.md).
CV02-CV12 use the same fail-closed application lifecycle and add exact
Green-function, independent finite-volume, adiabatic-characteristic, and
focusing-characteristic references plus modal, telegraph, inverse-Gaussian,
DSA, manufactured-wave, exponential-rate, and energy-ledger checks. See the case README files under
[validation/cases](validation/cases/README.md).

The source-only Step 13 fixtures registered in the same production catalog are
`BG01` (analytic/SWCME provider epochs), `BG02` (mock read-only SWMF import and
handoff), `CROSS01` (matched ballistic focused movers), and `CROSS02` (the
isotropic `kappa`/`Dmumu`/`lambda` closure). Bounded fixtures run under
`--all-tests`; long Monte Carlo campaigns remain explicitly selectable.

The historical `--test-manager`, `--testmanager`, `--run-test-manager`, and
`--no-test-manager` switches retain their earlier behavior: when enabled they
run the legacy diagnostics after field-line initialization and then continue
into production.  They are deliberately not aliases for the new test-only
interface.

## Production and coupled behavior

A run with no arguments retains the existing defaults and enters the normal
production loop.  Existing option aliases, Boolean spellings, case-insensitive
values, `--option value`/`--option=value` forms, and last-occurrence-wins
semantics are preserved.  CLI values continue to be applied after the optional
post-compile input file.

The registry is called only from `main.cpp`.  SWMF-facing library entry points
do not parse process arguments, list tests, or launch standalone tests.  This is
important for a coupled execution in which SWMF owns initialization and run
control.

## Building and testing

The enclosing AMPS checkout supplies `Makefile.conf`, PIC/field-line headers,
MPI, and the final linked executable. From `srcSEP`, the default executable
path is `../amps`.

The CPU application and native SEP fixtures compile their sources with the
configured MPI C++ compiler and use `LINK.f90` for the final link. The AMPS
archive can reference the Fortran SHARE solver, so configure the MPI C++
and Fortran wrappers from the same MPI installation.

```sh
make test-cli-unit
make test-state-unit
make test-geometry-source-unit
make test-mover-api-unit
make test-field-line-scope-unit
make test-transport-common-unit
make test-parker-unit
make test-fte-dmumu-unit
make test-fte-mfp-unit
make test-coefficients-unit
make test-turbulence-core-unit
make test-reproducibility-unit
make test-wp21-wp30-unit
make test-wp31-wp41-unit
make test-wp42-wp64-experimental
make test-wp59-wp64-native
make test-python-runner-unit
make print-configuration-matrix
make test-acceptance-unit
make test-documentation-unit
make test-scientific-validation
make test-controlled-analytical
make test-sanitizer
make test-stochastic-repeat
../amps --list-movers
make test-list SEP_EXECUTABLE=/path/to/amps
make test-case CASE=DXX01 SEP_EXECUTABLE=/path/to/amps
make test-group GROUP=turbulence SEP_EXECUTABLE=/path/to/amps
make test-turbulence SEP_EXECUTABLE=/path/to/amps
make test-stress SEP_EXECUTABLE=/path/to/amps
make test-mpi MPI_NP=4 SEP_EXECUTABLE=/path/to/amps
make -j test SEP_EXECUTABLE=/path/to/amps JSON=results.json JUNIT=results.xml
```

The focused unit targets are dependency-light checks of the parser,
immutable background core, SI geometry/source core, production mover registry,
field-line-only source boundary, common transport kernels, Parker solver, and
coefficient-driven focused-transport solver, event-driven MFP solver, and
coefficient registry, authoritative turbulence driver, reproducible reduction,
reportable acceptance fixtures, and the cleaned public/source inventory. The
Step 6–14, WP31–WP41, and the explicitly experimental WP42–WP64 component
targets use strict C++11 warnings plus AddressSanitizer and
UndefinedBehaviorSanitizer. The Step 15 numerical runner uses the same C++11
checks; its real SWCME replay uses C++17 because that is SWCME's public API
baseline. The remaining targets intentionally invoke the linked production CLI
and propagate its status.

The Python plotting test requires Python 3 and Matplotlib. It uses only a
temporary synthetic structured report, verifies PNG and EPS output paths, and
does not require the linked executable. See [test/README.md](test/README.md)
for all runner selectors, output semantics, MPI launch support, and exit codes.

For the native Step 5 completion gate, build this application in a field-line
AMPS configuration, then build the receiving Cartesian-transport application
from its own clean tree. That second application is not included in this
archive. A source-only run can establish `SCOPE01`–`SCOPE03`, but cannot claim
either linked build as complete. See [test/README.md](test/README.md) for the
catalog, prerequisites, isolation contracts, and extension procedure.

## Current limitations

The registry and focused numerical suites are not a claim of complete model or
observational validation. Step 15 records their evidence as separate classes
and intentionally reports the delivered campaign `INCOMPLETE`. A source-only archive cannot
exercise the enclosing AMPS/PIC adapter, MPI rank decomposition, coupled SWMF
epochs, or long campaign conservation behavior; those remain native integration
gates. Boundary-exit particle-to-wave flux is intentionally not deposited
because the legacy coupling callback still requires a live particle record.
The dependency-light TURB01–TURB20 and PAR01–PAR05 suites cover the new core and
synthetic decomposition invariance, but do not replace native AMPS/OpenMP/MPI,
SWMF handoff, long-campaign conservation, or observational validation.
`SCAT01` is explicitly `SKIP` because the historical stochastic diagnostic has
no quantitative acceptance rule and includes a singular zero-energy sample.
The historical routine remains callable through `--run-test-manager` until its
physics reference and valid input domain are approved in a later step.

The archive intentionally contains no build products, coverage data, runtime
output, test reports, or nested archives. `mover.cpp`, `fte_mover.cpp`, and
`fte_mover_dmumu.cpp` no longer exist; the three canonical adapters and
`mover_state.cpp` are the complete mover source layout. A source-only archive
still cannot claim the native AMPS strict-warning, MPI, or coupled-SWMF gates;
commands for those checks are recorded in the migration manifest.

The WP31–WP41 source gate establishes only analytical-core and source-integration
contracts. Native mover traversal, full seam conservation, long multi-seed
ensembles, native fuzzing, real instrument comparisons, and MPI/OpenMP scaling
remain BLOCKED until their named executable, data, or hardware baselines are
supplied. Documentation uses these evidence levels: `analytical-core`,
`source-integration`, `native-amps`, `swmf-replay`, and
`observational-validation`.

WP42–WP64 remain governed by the B05 disposition record. Passing
`test-wp42-wp64-experimental` proves the isolated algorithms and contracts
compile and behave as specified; it does not promote the four extension source
files into `mainlib.a` and does not establish native traversal. WP59, WP60,
WP63, and WP64 report `SKIP` until a reviewed native AMPS/SWMF, external-data,
or scaling command is supplied through `SRCSEP_NATIVE_GATE`. Promotion
requires an explicit production selector/call path, restart compatibility,
native observations, and a disposition update reviewed with the build manifest.

## File-driven Parker and mesh initialization

The standalone driver accepts `-input PATH` (exact synonyms: `--input PATH`
and `--input=PATH`).  The file uses the generic AMPS runtime input format
([`src/INPUT_FILE.md`](../src/INPUT_FILE.md)) and is parsed and validated
before the post-compile parser, SWCME configuration, MPI startup, or AMPS mesh
allocation.  If no input file is given and `./amps.in` does not exist, the historical hard-coded
domain, line length, point count, and mesh refinement remain unchanged.  This
is an intentional compatibility boundary, not an implicit default file.

[`examples/sep_parker_mesh.in`](examples/sep_parker_mesh.in) is the complete
schema-6 example.  It defines, in SI units:

- the Parker origin, initial point, physical arc length, and total point count;
- the inner radius and cubic root-domain half-size;
- the uniform background cell size, hard resolution floor, and maximum AMR
  level;
- the solar-surface cell size, transition radius, named degradation profile,
  and exponent;
- the magnetic-tube radius at a reference heliocentric distance, its radial
  scaling mode, centerline cell size, transverse profile, and exponent;
- the canonical SWCME1D model, whose resolved `ambient.wind_speed` and fixed
  SWCME1D rotation rate set the Parker winding (D4); and
- the `application: sep` transport choice and turbulence block, the
  `source: shock` sampling and spectrum, species weight, observers, and
  output products.

The generated line has `point_count` vertices, including both ends.  A
midpoint-tangent step uses constant arc increment
`length_m/(point_count-1)`.  The spatial AMR law does not measure distance to
that polygonal line: it evaluates the corresponding analytic Parker curve, so
increasing the output point count does not change mesh refinement.  Near the
Sun and within the magnetic tube, the requested size is the minimum of the two
monotone profiles and the global size, then bounded by
`minimum_cell_size_m`.  At the tube boundary and solar transition the relevant
profile equals the global size exactly.

Configured mode currently supports exactly one Parker spiral.  A straight,
FLAMPA, or random multi-line compile-time domain is rejected rather than
silently ignoring file fields.  Particles still move on srcSEP's distributed
one-dimensional field line; the Cartesian AMR mesh supports the embedded line
and background data.

Run the focused initialization gate with:

```sh
make test-initialization-unit
make test-parallel-diffusion-binding-unit   # physics: parallel_diffusion + application.sep.transport
```

`INIT01` and `INIT02` are also native routine descriptors.  After rebuilding
the linked AMPS executable, `test/run_tests.py --all --amps ../amps ...`
discovers and executes them with the rest of the catalog.

The explicit Parker geometry API now validates geometry independently of a
complete run configuration. `ValidateParkerLine` checks its origin, initial
point/source-radius consistency, positive length/speed, finite nonnegative
rotation and supported point count. The parser, installation and Tecplot writer
still require the complete run/mesh/source/output contract. Geometry generation
does not manufacture time steps, sampling counts, observers or output paths.

The same analytic radial declaration supplies generated endpoint U and its
Cartesian velocity gradient. Native list registration preserves both generated
and imported velocities. For a fixed analytic generated domain, shared startup
stages the existing `n(1 AU)=5e6 m^-3` inverse-square density and identical initial
previous B/U/n after validating every endpoint. It leaves imported/time-dependent
providers and thermal profiles under their existing owners. This adds no schema-6
provider option: the file-driven SWCME provider contract above is unchanged.
See [BACKGROUND_STATE.md](BACKGROUND_STATE.md) and the `analytic-radial` /
`analytic-radial-native` tests for the exact scope and evidence limits.

The fixed analytic shock source now has an explicit departure-epoch view and
separate host-owned completed geometry. Source creation uses the frozen birth
window; the host advances the existing trajectory after PIC finishes and before
wave-work radius accounting. Initial particle S and Cartesian X come from the
same resolved source coordinate. This preserves the existing zero-centered
shock law and adds no translated-source, thermal or guiding-center closure.
See [BACKGROUND_STATE.md](BACKGROUND_STATE.md) and the ASE01–05 / isolated
HOST01–03 protocols in [test/README.md](test/README.md) for native evidence and
counter-policy limits; source tests alone do not qualify the full host path.

The coupled `SEP--focused_transport-IH-mflampa-fl` repair uses the explicitly
selected prescribed, read-only SWMF background and existing mean-free-path law.
The configured AMPS timestep remains constant. Source identities come from
producer origin-grid labels; received SI positions/velocities provide an internal
three-dimensional gradient reconstruction. A separate fresh thermal-volume
initializer consumes received proton thermodynamics and initializes complete
birth/RNG state. It does not qualify the retained classical thermal boundary
helpers or restore missing history in old particles. See
[BACKGROUND_STATE.md](BACKGROUND_STATE.md),
[TRANSPORT_NUMERICS.md](TRANSPORT_NUMERICS.md), and
[../srcInterface/README.md](../srcInterface/README.md) for contracts and limits.
Focused kernel passes are not a full regression pass: the original eight-rank
run and unchanged energy/pitch-angle reference comparisons remain required.

All srcSEP field-line providers now pass zero bulk coordinate advection to the
1D movers while retaining physical U, grad(U), scattering and cooling inputs.
Data provenance never selects an Eulerian particle equation. The legacy analytical
native moving-grid/shock ordering remains unqualified: its generic update is
conditional and skips the last vertex. The reduced-core Parker owner described
below supplies a separate registered, complete-endpoint geometry transaction. The approved correction moves all nodes
and extends the inner end along B, creating empty segments that use the existing
particle source rules. The proposed callback API, radial coverage boundaries,
particle-loss ledgers, material-coordinate remap, segment-local exposure and
geometry/shock ordering are specified in
[the moving-geometry implementation design](../src/pic/MOVING_FIELD_LINE_GEOMETRY_DESIGN.md).
The generic native container/sampling implementation is available; automatic
analytical-model advancement still needs its physical state callback contract.
Particle preflight rejects an unregistered geometry owner, so plasma-comoving
particles cannot silently run on an unmoving analytical mesh. The existing
fixed-geometry checkpoint codec also rejects these material lines rather than
inventing missing topology/exposure history. Real MPI and full coupled/reference
qualification remain separate gates. Geometry frame metadata,
material label remapping and the existing snapshot-time policy are documented
in TRANSPORT_NUMERICS.md; CP03G08–10 provide independent frame controls.


## Standalone core integration, stages 0–4

The selected existing reduced SSE provider now drives one configured open
Parker-exterior material line. The initial curve is traced through the core B;
every vertex follows the core's actual HCI U, including radial acceleration
and azimuthal flow. The native owner runs after the completed particle read
phase and before the next step's connectivity/source queries. It stages all
vertex states, inverse-flow history for inserted material, connectivity and
metadata before MPI readiness. Allocation/query failure leaves live geometry,
particles, segment exposure and published metadata unchanged.

Inner extension follows B by complete first-segment arc increments, not by
minus U: the wind and spiral field generally point in different directions.
Each inserted segment starts empty with zero exposure. Removing an entirely
exterior tail chord deletes its particles once and archives its local sampling
history; represented-number/energy losses are reported. Existing material
coordinates retain their segment fraction under stretching and shift index
only for prefix insertion. Geometry integration subdivisions do not add sample
opportunities or modify the global physical timestep.

The adapter exports explicit electron/proton/alpha densities, core thermal
state, Cartesian grad(B) and grad(U), epochs and immutable interval ownership.
Native ion density is proton density; mass density uses the same declared
composition. A continuous-time core query can cross a prepared cache cadence
without shortening dt. No core plasma, field or shock equation is copied here.
The generating SSE sphere supplies candidates only: rear roots and unsupported
flanks are rejected, genuine multiple intersections are retained, and each
accepted point carries the core normal, speed, classification and jump state.

Stages 0–4 do not select a source, acceleration law or downstream boundary.
Production reduced runs retain the zero-particle invariant and require explicit
prescribed turbulence with local evolution/feedback disabled. Diagnostic tests
manufacture initial particles to exercise all three native movers. No physical
downstream volume, moving-geometry restart, PFSS material evolution or general
CME backend admission is claimed. See the [roadmap](INTEGRATION_ROADMAP_STANDALON.md),
[test contract](validation/STANDALONE_INTEGRATION_TEST_CONTRACT.md),
[example](examples/reduced-shock/README.md), and
[stage report](validation/STANDALONE_INTEGRATION_STATUS.md) for evidence and limits.
# Reduced-front particle consumer (roadmap stages 5–6)

The [Bastille moving-shock checks](validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work)
exercise the shared fast-shock solver and advected-line geometry with an
analytic conditional background. The native two-way accelerator and
Parker coupling for that pilot is still in development.

The reduced-core adapter can now supply an explicitly enabled upstream SEP
consumer. See [the executable example and contract](examples/reduced-shock/README.md)
and [qualification status](validation/STANDALONE_INTEGRATION_STATUS.md). The
existing event remains a prescribed ambient/front authority; enabling this
consumer does not enable a particle engine or downstream volume in the core.

Use `--reduced-shock-particles on` with a strictly positive physical
`--shock-release-distance-m`. No release-distance default is supplied.
The existing local-compression DSA implementation owns the momentum law;
upstream-plasma-frame isotropy owns the parent angular distribution. Focused
births use outward-normal-flux weighting; Parker consumes the angular marginal
and uses an isotropic diagnostic projection. Number/energy normalization and
birth position are unchanged by that equation-specific angular projection.

The [downstream transport proposal](PARTICLE_SCATTERING.md) describes the
proposed `returning_particles` input, scattering physics, acceptance tests
and four-rank runs. The field-line input reader does not yet support this key.

`--shock-return-policy delete` is the default. `pass` terminates through the
native AMPS error handler because downstream transport is not implemented.
`--shock-source-normalization net-upstream-escape` is the first implemented
normalization. `gross-emission` is recognized and rejected with the missing
accelerator-to-reference escape contract explained; it is never silently
converted to net emission. This preserves the core production source gate.

The physical AMPS timestep stays constant. Full-window stratified birth times,
remaining first movements, curved-front numerical refinement and Parker
Brownian-bridge first passage do not add sampling opportunities or shorten the
host step. The new particle-history schema is five; legacy records cannot
invent missing birth energy. Default run-configuration serialization remains
version four, while an explicit reduced-source extension uses version five.
Moving-geometry checkpoint/resume now passes the separate real-MPI stage-7
campaign for the prescribed reduced-core profile above; that result does not
qualify fixed analytical initialization or a different backend.

Complete stage-6 campaigns are audited with
`make -C srcSEP test-standalone-integration-application EVIDENCE_DIR=...`.
The maintained checker requires the actual process receipts, all 400 fixed
physical steps, complete output and material-segment exposure, identical
source histories across movers and independently recomputed number/birth/
current-energy balances. Its negative controls reject deliberately corrupted
copies of real completed output. See the qualification report for exact source
identities, commands and results; a short component run does not close this gate.
The declared stage-6 synthetic campaign now passes this complete-driver gate
with all three movers. Parallel lifecycle/restart is the stage-7 gate described
above. Stages 8–9 preserve the supported reduced profile, enforce the published
backend admission matrix and repeat its required native/application/coupling
gates. They do not qualify propagation on rejected backends or observational
agreement.


## Material-background interface (roadmap stages 10–11)

The [backend audit](validation/STAGE10_BACKEND_CAPABILITY_AUDIT.md) records the
actual core baseline, twelve distinct profile identities and unresolved physics
decisions. Only the existing reduced SSE/Parker exterior qualifies for moving
material transport. SWCME diagnostic modes, neutral coronal snapshots and
planned regional consumers retain explicit rejection; a capability declaration
does not supply missing conservative evolution or downstream thermodynamics.

The [shared contract](../src/models/sep_common/sep_material_background.h) retains
an immutable physical owner and exact coverage, profile/revision, SI/HCI frame,
composition/EOS, density basis and separate cache/geometry/snapshot generations.
Geometry-generation availability is explicit: a registered PIC line starts at
generation zero, which must remain valid without admitting unregistered lines.
The reduced adapter exports actual core species and full branch-preserving
velocity/magnetic derivatives, the existing trajectory and surface-local RH
limits. Missing inverse, deformation, contact and physical downstream volume
remain unavailable. AMPS physical dt and particle displacement are unchanged.
Native publication validates this binding before the existing transaction;
checkpoint restoration reconstructs the derived view without changing schema 5.

MBC01–20 run automatically under `make -C srcSEP test` and
`test-controlled-analytical`, as orchestrator step `material-background`, and as
shared extended suite `CORE-SEP-MATERIAL-BACKGROUND-001`. Focused strict and
sanitizer commands and the current qualification limits are in the
[stage 11 contract](validation/STAGE11_MATERIAL_BACKGROUND_CONTRACT.md).

## Bastille Day coronal development

The C2 preparation verifies calibrated LASCO brightness and pre-eruption
polarimetry inputs. The C3 diagnostic profile prescribes a finite HCI cap
with tabulated motion and evaluates the local fast shock and material-line
intersections over the PFSS–Parker background. The event front, emitting
density and Earth-connected path still require independent reconstruction.
The native particle driver keeps this cap profile disabled until the
accelerator source and shock boundary are qualified.

The finite-cap provider can now extend a fitted trajectory with explicit
later knots while retaining the original radius and speed history through
the join. It reports the two one-sided accelerations and refuses a
continuation that reverses or exceeds the declared domain. The Bastille
development record links the LASCO C3 coverage, finite-age Parker return
checks and reference detector count integration.
[Stream A–D development record](validation/physics/BASTILLE_ABCD_DEVELOPMENT.md)

The prescribed-front sheath evaluator evolves shock-born material parcels
with explicit HCI deformation rates and separately supplied contact
support. The passive branch stages a detached finite-volume candidate from
its saved tube state. These components support verification and preserve
the native admission guard while the event downstream volume and active
branch are being developed.

The Bastille Day coronal development uses the reduced material geometry and
the shared conservative transport solver for source-free Parker transport
across the PFSS–Parker join. The C4 path requires an open, outward-traceable
tube and explicit parallel diffusion coefficients. Fixed-radius cases can
rezone conservatively from a declared reference mesh. The C7 observer
supports shock passage in the isotropic radial pilot and records
five-minute exposure spectra and coverage on each side of the shock.
[Inputs, tests, and comparison commands](validation/physics/README.md#bastille-day-coronal-development)

The Bastille comparison tools also verify curved-tube spacecraft exposure
integration and prepare an archive-only table before a simulation.
Quantitative event comparisons require admitted spacecraft trajectories,
connectivity, live time and instrument response.
[Curved detector and exposure inventory](validation/physics/README.md#bastille-day-curved-detector-and-archive-exposure-inventory)

The 64-minute continuation work checks one-sided shock readback, compares
inherited and ambient-initialized sheath histories, screens independent
archive products, and verifies branch continuation on a controlled moving
tube. The Bastille Day run requires a supported front and downstream
history across the join.
[Continuation results and replay](validation/physics/BASTILLE_CONTINUATION_DEVELOPMENT.md)
