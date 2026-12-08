# A6 implementation and closure proposal

Prepared for independent review on 7 December 2026 against AMPS `618c4ae` and the current
qualification receipts. The [A6 native transaction plan](A6_NATIVE_TRANSACTION_PLAN.md)
supplies the physics and acceptance contract. This proposal identifies the code to change, a
candidate first deck, the implementation order and the evidence that closes each package.
Numerical values proposed here require fixture review before scoring. The 7 December review
records the owner-approved FWE27 placement and A6 nightly allowance.

## 1. Deliverable and entry gate

Qualify one native `amps_time_step()` transaction that advances an explicitly initialized
proton population and four polarized wave spectra in a smooth, prescribed Stage 12 upstream
tube. It must publish the new geometry, particle phase and clocks, spectra, work, sampling and
host time together. It must carry that same state through a fresh-process restart. The first
admitted mode is standalone CPU FTE-Dmumu with `FullGyrotropic`, cooling enabled, fixed line
topology, both polarities in the verification matrix and internal migration. The benchmark uses
a sealed particle population, with injection, shock crossing, exterior escape,
splitting/merging, wave reflection and cascade disabled. Follow-on moving-shock, SWMF, Parker,
FTE-MFP, full CP05, WAVE_EVOLUTION step 6 and four-spectrum IV06-equivalent claims retain their
separate gates. [Roadmap and
scope](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#5-later-phases-of-track-a-outline-each-needs-its-own-plan)
· [A6 scope](A6_NATIVE_TRANSACTION_PLAN.md#1-scope-and-entry-gate)

| Predecessor or existing component | Evidence and consequence |
|---|---|
| A4 shared-cell evolution | Closed. Reuse the signed one-bin exchange, two-branch mark order, exact budget representation and residual optical-depth rules. |
| A5 chronology | FWE26 is qualified. FWE30 passed at 130,442 replicas per layout with identical scientific digests for strict, ASan/UBSan and one- and two-rank MPI. A5.10 still requires the whole-night timing and exact Routine catalog check. A5.11 still requires FWE01–FWE23 byte comparison against the clean A4 closure revision. Pin the actual A5 closure revision before engine-dependent implementation or linked Stage 12 admission. |
| Stage 12 material provider | The checked radius/ray sampler and parcel map passed source tests, including endpoints and out-of-domain refusals. The native owner needs a bound immutable event, qualified label/epoch and checked export of deformation and geometry. |
| Native four-spectrum state and WKB | Existing initialization, candidate WKB, reservoir capture and isolated restore staging are usable. The WKB stage requires fixed field direction. The current owner and checkpoint paths lack an admitted combined live transaction. |

[A4 closure](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) ·
[FWE26](../../../test_output/srcSEP/fwe26-qualification-attempt1/full-all.json) ·
[FWE30](../../../test_output/srcSEP/fwe30-engine.l1VH582G/four-layout.json) · [Stage 12 source
evidence](../../../test_output/srcSEP/parallel-qualification-20261204/a6-provider-controls/run_all_test.json)
· [A5 plan](A5_CONTINUUM_CHRONOLOGY_PLAN.md)

Before A5 closes, independent fixture generation, the Stage 12 oracle, codec design and
inventory of host writes can be reviewed using existing evidence. Treat their runs as
preparation. Keep implementation that depends on A5's final chronology behind the pinned A5
gate. Full FWE27 including controls took `670.76 + 671.32 s = 22.37 min` for its sequential one-
and two-rank runs, exceeding the `15 min` allowance for all A5 nightly additions. On 7 December
the owner approved moving full FWE27 to the weekly long routine with bounded deterministic
nightly coverage. Implement the placement and measure the complete A5.10 aggregate with the
new membership before entering the dependent A6 gate. The separate A6 allowance is five
incremental minutes within the existing SEP nightly limit. [Measured FWE27 cost](../../STATUS.md:157)
· [A5 nightly timing rule](A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications)

## 2. Freeze the first deck and physical decisions

### 2.1 Candidate joined transaction deck

Use three separate fixtures. This lets each observable have enough signal without making a
physical benchmark depend on a planted event, a boundary edge tie or a long reference exposure.

| Fixture | Recommended construction | What it establishes |
|---|---|---|
| Standalone geometry, characteristic and material refinement | Exact Stage 12 parcel, a finite equatorial patch, compact WKB support, zero reservoir and separate nonzero inflow fixtures. Use a smooth interior proton path over a long enough certified window to resolve temporal error, then refine the line mesh independently. | Correct fields, geometry, WKB transfers, focusing and material order. Choose a separate short-step/cancellation case and characteristic-edge witnesses. |
| Joined host transaction and restart | Equatorial line at reference epoch with material caps `a_L=0.50 AU`, `a_R=1.10 AU`, an owner interface at `0.80 AU`, and provisional vertex spacing `0.01 AU`. Start particles in `0.79–0.81 AU` with kinetic energies `0.1–1 MeV`. Use four 30 s host steps and a checkpoint after step two. Run both field polarities. Initialize both branches with explicit, unequal helicity fractions, exercise all four arrays and use compact spatial support in the reference fixture. | Real cap/geometry motion, same immutable event on all ranks, two material halves, finite-wave collisions, migration, commit and continuation. The 120 s case is a transaction witness. Use the longer isolated fixtures for numerical order and wave-physics sensitivity. |
| Deterministic control decks | Reuse A5 X1 and exact-cut logic in the linked staged path, with predeclared compatible marks and deadlines. Include an exterior-crossing refusal, rank-local late veto, infeasible event and restart corruption. Run an ordinary keyed-event arm through the same entry point. | Pathwise evidence for updates that could otherwise pass by chance, and evidence that a refusal leaves a usable committed state. |

Use Stage 12's `0.30–1.20 AU` canonical radius interval, 400 km/s radial wind, 5 nT total field
at the 1 AU reference equator, electron/proton number densities `6×10⁶ m⁻³`, temperatures
`120,000 K` at the reference radius and the approved zero-alpha composition and gravity. Bind
the event epoch, spin axis, colatitudes, polarity, shock/front identity and native material
generations in the deck. A proposed equatorial patch has a `0.002 rad` colatitude half-width
and `0.004 rad` positive spiral-label width. Use volume and face integrals over the actual
patch. Evaluate particle and one-line WKB coefficients on the line's own colatitude. Freeze the
shock history only after proving the entire swept patch, particle path envelope and wave/ray
queries stay in the smooth upstream. The deck review must supply the actual event and epoch,
including a positive margin at the inner cap. [Stage 12 decision and
constants](../STAGE10_BACKEND_CAPABILITY_AUDIT.md#decision-records-and-frozen-acceptance) ·
[Independent provider oracle](../../../src/models/swcme/test/core/material_upstream_oracle.hpp)

**Cap feasibility.** The first deck uses the universal relative-speed certificate
`v_rel,max=c+U₀`. Let `a=r−U₀τ`, `H=|∂X/∂a|` and use `H_min=1` for this spiral. This
certificate gives a maximum label reach of `0.24080 AU` in 120 s, against at
least `0.29 AU` of starting clearance. This leaves `0.0492 AU` before deducting the frozen
encoding, geometry and path allowances. Radial grid motion is `0.000321 AU`, which fits inside
the provider's radius interval for these caps. The shock is a separate, time-dependent coverage
test. Recheck the bounds using the full approved setup and accepted cuts. Recommend sealed caps
for the first score. Keep a deliberately insufficient margin and an actual exterior attempt as
separate named refusals.

**Migration witness.** Seed a 1 MeV tagged proton at radial material label
`a=0.80 AU−5×10⁷ m`, with outward line-relative pitch cosine `+0.5`. Convert its pitch to the
field direction for each polarity. The label displacement and local metric give about
`9.52 s` to the face, within
the first 15 s material half-step and clear of either cut. Confirm its crossing with the
independent time-dependent material reference and freeze the actual owner map before scoring.
Give adjacent cells unequal resonant wave energies so the destination rate is distinguishable.
Require a wave transfer across the same MPI partition. Include nonzero local activity on both
ranks and a refusal case in which the non-root rank rejects a prepared migration. [A6 cap and
coordinate
contract](A6_NATIVE_TRANSACTION_PLAN.md#3-a61-native-provider-and-geometry-admission)

**Spectral starting point.** For the provisional 120 s deck, start grid sizing at 128
log-spaced finite bins with support edges `3×10⁻⁸` and `7.5×10⁻⁷ m⁻¹`. Encode the exact edges
explicitly. If the native initializer uses a centered grid, compute the allowed centers from
the desired outer edges and check the resulting canonical edges. At `0.80 AU` the 1 MeV tagged
proton has `v≈1.38×10⁷ m/s` and resonates near `9.7×10⁻⁸ m⁻¹` at `|μ|=0.5`. This is a sizing
calculation. Freeze the signed resonance roots using the reviewed collision-frame mapping.
Require support for the intended branch and helicity witnesses, including the upper support edge,
a reachable internal edge and an inactive gap. Give the two branches distinct levels and
select, for example, left fractions of `0.75` and `0.25` using the existing explicit
`BranchPolarization` inputs. Generate bin energies by a declared initializer or reviewed
integral and independently read the actual four arrays before scoring. Freeze particle counts,
weights, the A4 engine's per-particle `maximumPitchStep` and `maximumHalvings`, band shapes
and keyed naturally firing cases from the independent preflight. Bind both engine settings to
each stable particle ID and check that they survive migration and restart. A fixture
qualifies those choices only after it demonstrates representable per-bin exchange and nonzero
sensitivity to every claimed branch, ledger and restart fault. [State
initializer](../../util/sep_polarized_wave_state.h) · [Resonant spectrum
contract](../../util/sep_resonant_collision.h)

The low-`k` margin is deliberate. For 1 MeV endpoint pitch at `0.78–0.82 AU`, the minimum
positive root over the two branches at each radius is about `4.66–5.04×10⁻⁸ m⁻¹`. Even at the
smallest root, 17 complete proposed log bins lie below the resonance. Use them to observe
WKB transport and remap, and require zero collision debit in bins the independent preflight
shows are unreachable throughout the scored window. Count resonant coverage on the reachable
subset. At the top edge the magnitude of the pitch offset from the branch's plasma-frame gap
center is about `0.062–0.067` at 1 MeV and `0.197–0.213` at 0.1 MeV in the same radial range.
Resonances above the upper support carry zero rate. Freeze the branch-specific gap edges,
exact-edge convention and reachable phase envelope from the independent preflight. [A4 particle
input](../../util/sep_finite_wave_a4_engine.h:40) · [Resonance support](../../util/sep_resonant_collision.cpp:226)

### 2.2 Decisions to record before scored work

| Decision | Recommendation and evidence needed |
|---|---|
| Domain and amplitude | Use the canonical thermal composition and temperature history. In the declared zero-alpha proton plasma `k d_i = k v_A/Ω_p`, with a common maximum of about `0.077`. The proposed band gives a maximum `kρ_i≈0.075`, with `ρ_i=√(2k_B T_i/m_p)/Ω_p`, and maximum `v_A/c≈2.30×10⁻⁴`. Start with total `δB/B≤0.02` as a sizing input, with `δB²=2μ₀ Σ W_B/V`. Review the saved warm mode errors and damping, independently verify the phase-speed split, and check the amplitude study before freezing the limits and physical-error allocation. Include the reachable post-transfer state and positive wave reservoirs in the bound. |
| Clock, material phase and work frame | Use the plan's shared leading-order Galilean convention for the first deck if the owner accepts the deck-specific bound. Apply the same leading-order time to material rates and collision hazards. With `U₀=400 km/s`, the instantaneous omitted clock term is bounded by about `6.25×10⁻⁵` at 1 MeV and by `1.34×10⁻³` if only `v<c` is certified. Initial energy alone cannot bound the reachable phase. Propagate the chosen bound through hazard and material evolution. Bound the projected velocity-addition error separately using an absolute speed allowance near `μ=0`. Review the separate HCI control-volume mapping of particle boost, wave flux/work and background reaction before scoring that physical ledger. |
| Caps and source | Use the sealed cap certificate based on `v_rel,max=c+U₀` over the whole time window. Use zero exterior incoming spectral power. Assign empty wave reservoirs for the isolated characteristic controls and declare constant captured density in a separate supply fixture. Pin the earliest time and radius of any permitted shock approach. |
| Layout and restart | Standalone CPU, one and two MPI ranks with one worker, and one/two OpenMP worker comparisons on the supported hybrid builds. Require same-layout fresh-process restart on the qualified baseline builds. Include changed-layout or other unsupported restarts as typed refusal tests. Freeze the actual scope in review, including whether hybrid checkpoint/resume is part of the first claim. |
| Error allowances and IDs | Use two independent reference precision levels and independent timestep and line-mesh refinements. Freeze per-observable units, absolute/relative bounds, event/tie semantics, discrepancy controls and accepted orders before native scoring. Use provisional case names below until the registry IDs, expected sets and automation tiers are accepted. |
| Runner placement, approved 7 December | Full FWE27 moves to weekly with bounded deterministic nightly coverage under A5's 15-minute combined allowance. A6 adds at most five minutes to the complete loaded SEP nightly invocation. Choose the nightly smoke at run time on the standard native build. Put full A6 qualification and separately configured builds in weekly. Measure both increments under the existing runner limit. |

For dimensionless and SI-valued observables, keep separate shares for oracle error, time/mesh
discretization, arithmetic/encoding and retained physical approximation. Allocate the numerical
comparison from the oracle and declared scheme. An initial proposal is to require the oracle
disagreement below one tenth of its comparison allowance, and to size each planted signal above
five times the total allowance for that comparison. Use an operand-based absolute criterion
near zero. Keep exact checks for ownership, event keys, committed clocks and lossless
same-layout checkpoint fields. Freeze the levels based on independent sizing, and retain
separate model-error reporting. [Warm and finite-amplitude studies](README.md) · [A6 frame and
ledger contract](A6_NATIVE_TRANSACTION_PLAN.md#61-separate-numerical-and-physical-accounts)

Reproduce the candidate plasma bounds with `n_i=n_ref(r_ref/r)^2`, `T_i=T_ref(r_ref/r)^(4/3)`,
`d_i=√(m_p/(μ₀ n_i q_p²))` and `Ω_p=|q_p| |B|/m_p`. Evaluate the band and support at all
covered radii and the patch's latitude range. In the equatorial estimate `d_i` and `ρ_i` attain
their upper bounds at the swept outer cap and `v_A/c` at the inner cap. The first deck's
nominal numbers establish feasibility for review. The scored limits come from the independently
checked, frozen deck, including candidate generations and the reachable phase envelope.

## 3. Implementation packages

### A6.0 — Closure inputs, ownership and failure inventory

1. Pin the reviewed A5 revision, A4 baseline, all A5 receipts including the two Extended
   ensembles, the Stage 12 provider receipt and the documented source/build identity. Freeze
   the three A6 fixtures in versioned inputs with an independent generator and manifest that
   bind every required observable and test. Include an exact-key test manifest for source and
   native layouts and for failure outcomes.
2. Inventory the whole standalone iteration, from the start of the loop through the host
   call, post-step diagnostics, outputs and save decision. Include relevant startup publishers
   and the handoff from resume into that loop. The current `publish_sw1d_for_particle_step`
   prepares the adapter cache, writes native field-line state, can write `sw_profile_N.dat`
   and exits on preparation failure. `ResetWaveParticleStreamingAccumulators` writes before
   the common host step, and `CalculateWaveEnergyDensity` writes derived datums after it.
   Record owner, read phase, mutation phase, storage, failure behavior and staging path for
   every write, including lazy cooling and shock-distance caches, sources, lists, sampling,
   counters and collectives. [SWCME publisher](../../main.cpp:72) · [Loop entry](../../main.cpp:1335)
   · [Post-step diagnostics and save](../../main.cpp:1799)
3. Select the admitted A6 route through the existing CLI/runtime input in the standard SEP
   build. Dispatch it at standalone loop entry before any legacy pre-step writer.
   The route calls the normal `amps_time_step()` dispatch, which selects A6 before its own
   first write. Stage the Stage 12 cache and native field-line candidate inside the transaction
   with typed collective failure handling. Keep the old SWCME publisher and accumulator reset
   outside the admitted route. Prepare derived wave datums from the same wave candidate and
   deliver diagnostics from that immutable committed generation. The legacy radial diagnostic
   samples outside Stage 12 coverage. Enable any A6 radial profile only as a committed-view
   output over declared covered radii. Verify inactive source, split/merge and legacy writer
   counts using the actual standalone driver. [Native host entry](../../main_lib.cpp:1316)
   · [CLI contract](../../NATIVE_INTEGRATION.md)

#### Standalone write inventory

This inventory separates startup from the attempted host interval. Startup or restore
must establish one committed image before any step can take an entry fingerprint.

| Current writer or mutable owner | When it writes and how a failure surfaces | Required A6 treatment |
|---|---|---|
| SWCME adapter configuration and initial advancement, native field-line startup, and unqualified shock history output | Before the loop, the adapter prepares its event and can emit the shock trace. Mesh initialization then installs the selected background onto native vertices. Initialization failures exit. | Admit only the immutable canonical Stage 12 event and certify coverage before A6 publication. Treat any startup diagnostic as a read of an admitted generation. [Adapter startup](../../main.cpp:832) · [Native background startup](../../main_lib.cpp:1135) |
| Legacy integrated and spectral initializers and boundary anchors | The standalone setup seeds the native energy datums, synchronizes them, then captures and enforces left/right storage conventions before entering the loop. | Require explicit four-array ownership and its own cap reservoirs. Verify the legacy seeds and their capture/enforce writers are inactive on the admitted route. [Wave initialization](../../main.cpp:1135) · [Boundary capture](../../main.cpp:1168) |
| Checkpoint read and standalone iteration ordinal | `LoadCollective` runs after startup; it restores the physical owner and returns the first iteration. The old driver terminates on invalid load or cursor. | Decode to a private generation, verify all owners and the saved cursor, then publish together. Take the next step's entry image from the restored generation. [Resume boundary](../../main.cpp:1319) |
| SWCME publication, reduced-front publication and streaming accumulators | The loop can prepare and overwrite SWCME state and field-line datums, or republish reduced-front datums. Legacy streaming storage is zeroed before the host call. SWCME preparation exits on error and its profile writer runs on rank zero each tenth step. | Dispatch before these calls. In A6, cache and vertex state, geometry and diagnostic counters are candidate-owned. Exercise the tenth-iteration negative control and require the old output to remain absent. [Iteration entry](../../main.cpp:1335) · [Accumulator writer](../../main.cpp:1297) |
| Host lazy cooling/decomposition state and shock distance/history caches | The common host call lazily initializes cooling gradients and the decomposition table. It can update vertex shock distances and record the former shock radius before entering the particle read phase. | Use the approved Stage 12 gradient in the staged background. Keep any required cooling/cache keys private through readiness and refuse unsupported history providers before these writes. [Host caches](../../main_lib.cpp:1357) |
| Background read window, source requests, and PIC particles, sampling and clocks | Snapshot preparation and source-window opening precede `PIC::TimeStep`. That call can change lists, particle records, sample counters and clocks while the immutable background read guard is held. Its caller converts snapshot and window errors to fatal exits. | Stage the background, full particle records, lists, clocks and sampling together. Require zero source requests and seal the line caps. A failed preparation returns a typed collective refusal to the driver. [Particle phase](../../main_lib.cpp:1423) |
| Mover join, geometry change, wave owner and population callbacks | The host closes the birth window, can advance material/shock geometry, then invokes the live turbulence adapter and split/merge hooks. Errors in the live path are fatal. A historical second turbulence advance in the standalone driver is currently disabled. | The staged chronology supplies a single candidate wave and geometry generation. Admit none of the legacy wave, source or population paths for this fixture. [Post-particle owners](../../main_lib.cpp:1451) · [Disabled legacy block](../../main.cpp:1456) |
| Derived wave output and checkpoint write | The driver rebuilds live legacy energy density, can write spectral output, then saves and breaks at the checkpoint cut. | Derive any A6 diagnostics from the committed generation. Save the committed image and continue in the same process for A6.7. Keep a failed write separate from a failed host step. [Post-host writers](../../main.cpp:1799) |

The freeze must include a generated case table with the intended initial and expected owner,
role, polarity, layout, enabled physics and scheduled cut times for each case. Give it one
reviewed input generator and an independent reader. Reuse the standalone component test selector
for controlled cases and require the real driver iteration envelope for host atomicity and
restart qualification. The forced histories run under controlled diagnostic purpose. Native
ordinary advancement runs with the ordinary key streams and registered field, wave and mover
owners. Take the rollback digest at standalone iteration entry. Force the old pre-step SWCME
publisher in an admitted controlled run and require the guard or entry-to-rejection image
comparison to detect that call. Test the provider generation, vertex/cache datums, output and
cadence alongside particle and wave state. Use a separate weekly fixture with ten 12 s steps
starting at ordinal zero. It stays within the certified 120 s window. Complete the first nine
iterations normally and enable the fault at `niter=9`. The old writer would then attempt
`sw_profile_10.dat`. On the nominal or rejected path, check that this file is absent and test
the invocation, provider generation and all other side effects from the tenth iteration's
entry image. [Legacy output cadence](../../main.cpp:94)

### A6.1 — Stage 12 native provider and geometry

1. Bind `SW1DAdapter::CaptureUpstreamMaterial` to the canonical immutable event in the admitted
   mode. Preserve event, configuration, background and geometry identities through the native
   adapter. Expose checked material-label radius/ray and time access to
   `Event::sample_at_radius` and map endpoints with `Profile::map_between_radii`. Compute both
   radii from the same material label and checked clock. Keep `Swcme1dAdiabaticOuterWindV1`
   distinct from the legacy `Swcme1dShockOnlyV1` diagnostic. Extend the shared interval's
   deformation validation through a capability and qualified provider check, preserving
   refusals for other models and for invalid tensors or Jacobians.
2. Prepare a Stage 12 value image for both endpoints, midpoint queries, finite caps and side
   histories. Populate and validate native current/previous vertex slots, native segment keys,
   signed flux, true finite-cell mass, normals, prescribed force power, and attached-particle
   caches. Use `cFieldLine::PrepareGeometryStep` where it supports private staging. Factor any
   eager commit or post-commit update out of the provider-specific prepare path.
3. Verify isolated linked admission with real native readback and wave/particle advancement
   held outside this provider test. Compare against the independent Cauchy map `F=e_r
   e_rᵀ+(r/a)(I−e_r e_rᵀ)`, `J=(r/a)²`, `ρ=ρ₀/J`, `B=F B₀/J`, and the exact finite patch
   integrals. Test both polarities, a fixed set of rays at both closed endpoints that round
   outward in Cartesian coordinates, genuinely exterior radii, a swept-volume violation and an
   invalid event/geometry identity. Require `ΔV` equal the sum of signed sweeps including each
   spiral side's term, and shared-face equality after the sign change. Publish this provider
   gate under its isolated capability. [Adapter](../../adapters/swcme1d_adapter.cpp:408) ·
   [Shared material contract](../../../src/models/sep_common/sep_material_background.h) ·
   [Native geometry preparation](../../../src/pic/pic_field_line.cpp:101) · [Stage 12
   equations](A6_NATIVE_TRANSACTION_PLAN.md#32-material-map-and-independent-finite-tube-oracle)

### A6.2 — Rotating WKB

1. Add a rotating-history input to the existing prepare-only WKB API through the same owner and
   fixed spectral grid. Supply certified scalar integrals of `θ_U=∇·U`, `S=bᵀ(∇U)b` and
   `b·∇v_A` with the field direction evaluated along the history. Preserve fixed-direction
   input compatibility. Keep relative and pressure work as distinct operands. At every physical
   face compute the prepared transport `∫ (U+σv_A b−U_grid)·n dA dt`. One owner creates the
   face transfer and supplies it with opposite signs to the neighboring cells. Use stage
   velocities, exact incoming metadata and donor CFL together.
2. Reuse the conservative donor and fixed-band spectral remap. For the smooth Stage 12 ray, `d
   ln k/dt=−S−σ b·∇v_A` and `d ln E_{B,packet}/dt=−θ_U/2`. Qualify inside-band rescaling and
   outgoing magnetic energy and total action at the *crossing*, including short intervals,
   spectral turning points and grazing contacts. Where the existing fixed-history remap assumes
   constant exponents over an interval, split or integrate the Stage 12 crossing history with a
   frozen error enclosure. Compare production quadrature against closed-form parcel, face and
   ray integrals. Use exact radial-volume and Alfvén-flux formulas and independent
   high-precision finite-cap latitude quadrature. Record quadrature and discretization
   separately.
3. Preserve both revision-1 reservoirs and all exact external account limbs. Require ordered
   spatial and spectral receipts, positivity, two-polarity/branch-exchange symmetry and the
   correct bounded influence front in material label. Apply a controlled sign switch, frozen
   `b`, spurious Eulerian flow, missing side pressure work and incorrect out-of-band energy
   controls. Verify exact discrete ledger balance within its operand bound, and the predicted
   donor/remap convergence against the smooth characteristic reference. A first-order donor can
   dominate full WKB order. Only the isolated material/refined exact-section test asserts
   second-order material time convergence. [WKB inputs and
   receipts](../../util/sep_polarized_wkb_transport.h) · [Current rotating-field
   refusal](../../util/sep_polarized_wkb_transport.cpp:350) · [Ray and cap
   reference](A6_NATIVE_TRANSACTION_PLAN.md#4-a62-rotating-field-wkb-and-independent-reference)

### A6.3 — Candidate FTE-Dmumu material step

1. Separate candidate decode, value advance, and final PIC publication in the existing native
   mover/adapter. Reuse the focused core's gyrotropic deterministic equations and the native
   PIC coordinate encoding. Use one immutable coefficient view per half-step at `t_n+Δt/4` and
   `t_n+3Δt/4`. Within it, predict the midpoint label with the start phase and the
   midpoint-time metric. Evaluate smooth focusing, divergence, strain and metric at that label.
   Advance `μ` and `ln p`, and convert the trapezoidal relative displacement using the same
   midpoint metric. Encode the resulting label against the staged endpoint mesh using the
   recovered binary64 segment fraction. Evaluate time order in label, pitch and momentum, and
   spatial representation separately in Cartesian position.
2. Use the actual explicit material dispatch with `D_μμ=∂_μD_μμ=0` and zero scattering draws.
   The staged controller derives bounds from the current candidate view and remaining substep.
   Add a strict deterministic policy to stop each raw predictor or corrector that overshoots
   `[-1,1]` before folding. Retry at half the attempted substep with the same candidate state,
   clock and RNG. Return a typed failure if the frozen retry/minimum-step limit is exhausted.
   The stochastic pitch fold and legacy mover stay on their existing path. Require cooling on
   and reject a conflicting configuration at admission.
3. Compare against an independently time-resolved ODE solution. Resolve both endpoints, smooth
   outward/inward transport, one and multiple substeps, uniform/zero-convection limits, and
   forward/reversed line orientation. Freeze a time refinement such as `1, 1/2, 1/4, 1/8` times
   the sizing step and a separate line-mesh refinement. Establish order from levels above
   arithmetic and oracle floors. Require the start-time, start-position and endpoint-metric
   controls to break the declared time gate. Require independent vertex/fraction controls to
   detect chord focusing and coordinate rounding across a segment. [Native
   mover](../../focused_transport_dmumu.cpp) · [Transport adapter](../../transport_common.h) ·
   [Focused core](../../util/sep_focused_transport_core.cpp) · [A6 discrete material
   scheme](A6_NATIVE_TRANSACTION_PLAN.md#52-material-and-collision-order)

### A6.4 — Reuse A5 chronology and migrate complete particle state

1. Promote only the production-neutral collision and sequencing seams from the qualified A4/A5
   implementation. The current `A4` engine lives under `Validation` and the assembled
   `StartOuter` / `AdvanceCollision` / `FinishOuter` driver under `srcSEP/test` includes affine
   fixture geometry, forced-mark helpers and mutants. Extract the needed value algorithm and
   interfaces into maintained code with nominal physics only. Keep fixture hooks and
   independent comparators in test sources. Make the extraction a reviewable change with its
   own frozen build. Rebuild the same A4/A5 paths against the shared implementation and require
   identical canonical traces and sensitivity of the original mutants before attaching A6.
   The shared engine is a qualification input to FWE22, FWE26, FWE29, FWE30 and FWE31. The
   chronology driver is linked by FWE29–FWE31. Treat the extraction and subsequent changes
   to those inputs as qualification-manifest changes. Run affected weekly ensembles on
   the new inputs and compare the same keyed raw scientific data digests with the sealed
   predecessor. Keep passing score receipts for the new builds and stop the extraction on
   any divergence. Bounded trace equality is the early regression, followed by the full
   replay for closure. [FWE26 objects](../../test/fwe26_cases.mk:3) · [FWE29 common
   objects](../../test/fwe29_cases.mk:18) · [FWE30 objects](../../test/fwe30_cases.mk:1)
   · [FWE31 objects](../../test/fwe31_cases.mk:1)
2. Stage `M(Δt/2) C(Δt) M(Δt/2)`. Collision uses the midpoint background but starts its
   absolute clock at `t_n`. Reuse `AdvanceBefore` and the strict half-open cut, so an exact
   endpoint event becomes due at the next cut. Both operators cover the same physical host
   interval and commit the HCI time once at `t_n+Δt`. Read the four spectra after the first
   material pass. Prepare feasibility before the hazard, commit accepted marks to the private
   owner and re-rate affected readers on every accepted bin update. Carry waiting residual depth,
   existing keys, stream position and due or paused state through material rebasing. Transfer
   active phase and all continuation fields at each material cut. Book any projection/reseed
   tail to the exact approved account.
3. At a cross-rank cut pack the full private record by stable particle ID and stable segment
   label, including native phase, operator histories and the finite-wave clock. Use one owner
   per physical cell and one face owner by canonical label. On arrival discard source-cell
   prepared rates and reader lists, then rebuild them against the actual destination spectrum
   with the carried clock and stream. Verify the half-step arrival and destination rate event
   with an independent small-tree/rate reference. Test the wrong destination, stale rates,
   pause/refill, exact cut, shared bin and particle population conservation. A typed collision
   `Unresolved` at any stage stops the first qualification and triggers full rollback. [A4
   engine interface](../../util/sep_finite_wave_a4_engine.h) · [A5 assembled
   harness](../../test/sep_a5_chronology.h) · [A6 order and mark
   rules](A6_NATIVE_TRANSACTION_PLAN.md#52-material-and-collision-order)

### A6.5 and A6.6 — Publish one native generation and close the ledgers

| Phase | Required ownership and behavior |
|---|---|
| Capture | Enter before any host mutation. Take a quiescent committed-generation token and retain provider identity, both geometry levels, wave-owner revision, physical and sampling times, ranks' cell and particle state, all accounts and the host cursor. An A6 reader acquires a coherent generation view under the existing read exclusion contract. |
| Prepare | Preallocate private PIC records, list heads/links, inbound records and local activation tables. Stage geometry, source flags, departure sampling contributions, counters, wave diagnostic arrays and work. Use private candidate storage for every potential failure. Decoding and validation occur before the readiness vote. |
| Exchange and validate | Keep collective order identical on every rank, including zero-particle ranks. Exchange private staged records only. Verify physical ownership and coverage, generation and input tokens, both ends of every migration, receipt membership, native decode and all allocations. Vote once on readiness after local and collective structural checks. Reduce failure causes deterministically by phase and physical key. |
| Commit and deliver | Close readers until every rank installs its prevalidated candidate. Ensure commit has no allocation and no recoverable refusal after the first native write. Keep a shared committed-generation boundary across rank-local representations. Deliver artifacts against that generation. A post-commit I/O error reports the already-committed generation and preserves exactly-once counters for subsequent recovery. |

Use `NativeStateOwner` and `PrepareEvolutionCandidate` for the same immutable wave authority.
Add a live-evolution prepare path that joins the expected old token to the prospective
geometry, wave state and precomputed diagnostics. Share validated structured operations with
restore preparation. Keep one lossless authoritative representation of surviving bin limbs,
with binary64 native or diagnostic projections derived from it. For particle continuation,
recommend an owner-bound side record keyed by the stable particle ID for the initial
configuration. It must migrate with the PIC record, enter the same commit, and pass an exact
one-to-one owner join at every cut and checkpoint. Reserve the side record for fields that lack
a qualifying native slot. Existing persistent clock fields retain their established owner.

Score the signed ledger from decoded operands in J. Each collision obeys the reviewed local
`ΔE_i=u_σ Δp_{∥,i}`, with `Σ w_i ΔE_i+2ΔW_B=0` within the frozen encoded-phase and bin
allowance. Use the outer balance

```text
ΔK_particles + 2ΔW_B + R_external + R_background + R_discard + R_migration = 0
```

Score the displayed outer balance on the entire material tube using a common declared
representation. `R_external` contains spatial and spectral energy flow. `R_background` contains
the separately computed particle material work and wave compression. `R_discard` books full
reseed projection tails. Independently score the migration receipts at each physical cell,
including both sides of any rank boundary. `R_migration=K_out−K_in` is the signed kinetic-energy
transport across a cell boundary. Pair departure and arrival receipts for the same represented
particle and cut, converting to the same frame before comparison. Internal pairs give
`R_migration=0` in the whole-tube balance. The per-cell/rank receipts can detect an omitted,
duplicated or misrouted transfer. Report both cap and side pressure work
and independently test the mechanical identity with `R_mechanical=−2ΔW_compression−P_boundary`.
Track the Stage 12 sustaining work `U·f_ext` and zero heat separately. Keep frozen-frame
canonical pseudomomentum and the reviewed common-frame physical momentum/work as distinct
checks. Derive allowances from decoded phase, quadrature, remap/rounding and summation operands
before scoring. Demonstrate that each omitted or duplicated term triggers its named check.
[Wave owner ready/commit seam](../../polarized_wave_native_adapter.h) · [Host transaction
contract](A6_NATIVE_TRANSACTION_PLAN.md#53-one-host-transaction) · [Signed
accounts](A6_NATIVE_TRANSACTION_PLAN.md#61-separate-numerical-and-physical-accounts)

Plant late failures after a material edit, collision debit, MPI receive, wave/geometry
preparation and non-root readiness. Compare independently decoded full committed images and
each rank's local fingerprint at the same cut before and after rejection. Include physical
time, particles and attachments, geometry and derived caches, exact wave/account values, RNG,
sample window and checkpoint generation. Retry from the surviving state and compare with a
clean success. Check a no-op generation or trivial starting image only as a supplement to a
nontrivial staged change. Exercise a refusal before the first mutation at unsupported
admission.

### A6.7 — Versioned restart of the live transaction

1. Extend the existing collective checkpoint through a separately discriminated A6 image. Keep
   existing material and legacy formats readable in their supported modes. Encode exact grid
   and canonical four arrays, surviving budget tails, both named revision-1 reservoirs, all
   external account integer words, geometry history and labels, joined particle records/clocks,
   provider and owner identity, material/host time and sampling/cadence. Encode flags
   explicitly for inactive/paused/due clock states, including any infinite deadline by state,
   and use the value-based radix-two extended codec for finite fields. Verify same-format
   precision and signed zero where the numerical contract needs it. Reuse the existing exact
   integer word representations. Write no raw `long double` padding.
2. Save only an idle committed generation. Validate decode and all cross-record consistency
   before publication on load. Recompute and check derived views from the decoded authoritative
   state. Stage a full replacement and reuse the same quiescent collective readiness and
   publication boundary as advancement. Refuse wrong lineage, layout, schema, open batch,
   orphan or duplicate IDs, and any disagreement between writable owner and derived replicas
   before touching the original live state.
3. Add an explicit A6 write-and-continue policy to the standalone driver. The current save
   block calls `SaveCollective` and then `break`s. Preserve its existing save-and-stop behavior
   for existing callers. For the A6 writer, save one quiescent committed cut and continue the
   same loop to the same terminal step as the uninterrupted arm. Resume from the next ordinal
   and the restored physical epoch. Check that the cut write changes neither the live state nor
   the next RNG draw or output cadence. Run uninterrupted, write-and-continue, and fresh
   resume processes on each approved fixed layout. Compare the cut and final canonical state
   and ordered trace and require identical final state across all three arms. The cut must include a
   nonzero budget tail, unequal helicities, a nontrivial exact-account limb, and an active plus
   paused or due clock. Include a non-root-owned record with significant state. Plant inner
   corruption with a valid outer checksum, dropped budget/account limb, coalesced helicity,
   resumed age error and a missing consumed boundary receipt. Test that a rejected load leaves
   the file and live state intact and permits a valid retry. [Collective
   checkpoint](../../physics_checkpoint.cpp:1548) · [Existing extended-value
   codec](../../util/sep_checkpoint_extended.h) · [A6 restart
   contract](A6_NATIVE_TRANSACTION_PLAN.md#62-restart-a-complete-committed-generation)
   · [Existing standalone save-and-stop](../../main.cpp:1811)

## 4. Verification and schedule

| Provisional case family | Native and independent evidence required | Proposed placement within approved allowances |
|---|---|---|
| Stage 12 admission and geometry | Strict and ASan/UBSan analytic provider checks plus real one/two-rank slots, both polarities, exact endpoints, side integrals and checked failure. Existing MAT1D and independent provider cases remain predecessors. | Existing nightly source coverage and bounded readback in the linked smoke. Full admission matrix weekly. |
| Rotating WKB | Exact ray and finite-cap truth, independent space/time and spectral refinement, cap inflow/escape, no-reversal and polarity/branch tests. Include real inter-owner face transfer. The wrong field direction, flux sign and exit handling must fail independently. | One real face transfer in the shared linked smoke. Full WKB and refinements weekly. |
| Material and coordinate bridge | Smooth ODE time-order and line-mesh ladders, a real encoded label at a vertex, strict overshoot retry/rejection, cooling and no-double-diffusion, both orientations. | Bounded material readback in the joined smoke. Full refinements and faults weekly. |
| Shared frame and window | Moving-plasma probes with both streaming signs compare the raw material increment and carried-depth collision deadline against the same reviewed convention. Plant conversion on either operator alone, iteration count in place of physical elapsed seconds, and cap certification from initial speeds alone. Check the named pathwise and coverage predicates below. | Full deterministic control row weekly. Reuse only its cheap valid-window and frame readbacks in the shared smoke. |
| Joined path and atomicity | Exact marked host sequence through the standalone iteration and `amps_time_step()`, rebases, migration, held due/paused clocks, invalid action refusal and rollback. Compare the same physical study across ranks and verify participation for every tested hybrid worker. Include the old pre-step publisher control. | One success and one refusal/retry in each approved nightly MPI layout, with shared readbacks. Full controls, layouts and hybrid builds weekly. |
| Persistence | Same-layout uninterrupted/write-and-continue/resume triplets with decoded cross-checks. Verify that the standalone writer actually continues after the save. Include owner, ABI and state corruption controls and source/checkpoint predecessor compatibility. | Full fresh-process matrix weekly. |
| Regression and runner | Clean pre-change and post-change manifests, `FWE01–FWE31` in their assigned tiers, geometry/material/WKB, CLI and native checkpoint controls, plus applicable B6–B11 regressions. Report wall times including build, startup, MPI, I/O, scoring and peak memory. | Existing nightly and weekly jobs with updated exact membership, and affected full qualification replays on the frozen candidate. |

### Shared frame and window witness

For the proposed Galilean deck, use the exact Stage 12 midpoint at about `0.80 AU`, the
outward field polarity (`U·b>0`), 1 MeV proton phase samples at `μ_B=+0.8` and `−0.8`,
nonzero interior resonances and a fixed wave snapshot
through the probed first event. Use the independently evaluated generator to choose a fixed
positive depth `d` that puts the first deadline strictly inside the physical interval, e.g.
near 10 s. Score the actual native elapsed deadline against `d/Σλ_m`, with the same clock
convention used in the independent material equation. Score material label increment and,
where resolved, `Δμ_B` and `Δln p` against an independently integrated trajectory. Use a
short or refined material interval so integration error is below the mismatch witness. Compare
increments from the same beginning state. A stationary control verifies that the frame mutant
vanishes when `U=0`.

For sizing, `g_t=1/[γ_U(1+ξ)]` with `ξ=(U·b)vμ_B/c²` gives `g_t−1≈−3.83×10⁻⁵`
at `μ_B=+0.8` and `+3.65×10⁻⁵` at `μ_B=−0.8`. Reversing polarity exchanges the two rows
at fixed `μ_B`. Plant that conversion on the collision operator alone and on material alone.
For a nominal 10 s deadline, the collision-only mutant gives shifts of about `+0.383 ms`
at `μ_B=+0.8` and `−0.365 ms` at `μ_B=−0.8` for the outward field. Target a frozen numerical allowance at or
below `10⁻⁷` of the elapsed deadline (`1 µs` at 10 s), and demonstrate oracle accuracy and
native encoding below it in independent preflight. For the material-only mutant use the same
scale of allowance on a nonzero displacement increment and verify the separation before
scoring. This numerical control detects an inconsistent implementation of the selected
convention. The larger physical approximation bound is tracked separately. If the owner
chooses a converted convention, plant omission in each operator and freeze the predicted
direction and magnitude in that convention. [Frame equations](A6_NATIVE_TRANSACTION_PLAN.md#61-separate-numerical-and-physical-accounts)

Exercise two fixtures with different physical step durations and the same unit ordinal
increment, from a nonzero epoch. Require deadline and state to follow elapsed physical
seconds. A Galilean convention legitimately uses the HCI *time difference* as elapsed seconds.
Plant using the host step count as an elapsed time. For the cap guard, use the same
`c+U₀` certificate as the first deck. With a 1 MeV initial phase, `H_min=1` and 120 s of
material evolution, the Galilean initial-speed reach is about `0.0111 AU`. The universal
reach is `0.24080 AU`. Place a separate fixture between the two reaches, for example at
`0.05 AU` of radial-label clearance, and confirm both inequalities with the frozen path and
arithmetic allowances. The initial-speed-only mutant admits that fixture. The correct
preflight refuses before propagation. This rejection witnesses the declared conservative
certificate. Any tighter reachable-phase certificate requires its own proof over all
permitted collision histories, for example with an independently verified event-count and
per-event energy-gain bound. Keep a separate successful clearance test and a typed attempted
exterior crossing. [Original shared frame and window row](A6_NATIVE_TRANSACTION_PLAN.md#8-required-verification-cases)

### Nightly allowance and qualification replays

The owner approved **five incremental minutes of loaded SEP nightly wall time** for the
whole A6 change, under the existing `sep` runner cap. The linked smoke must reuse the
`./amps` from the runner's one standard `test/sep_reduced_front__field_line` build. Select
A6 through the existing runtime input or CLI in that executable. Verify executable identity
and the applied provider, mover and wave owner in the result. Schedule any A6-specific
build-time configuration or separately configured native executable in the weekly run.
For sizing, the separate A4 native build took `294.41 s`. The FWE30 native configuration
and build took about `9 min`. [Standard build and test entry](../../../tools/sep_test_orchestrator.py:1962)
· [A4 native build timing](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/native-build-timing.txt)
· [FWE30 build evidence](../../../test_output/srcSEP/fwe30-engine.l1VH582G/)

Measure with matching configuration, resources and exact expected IDs, including the A6
increment in the shared build and all launch, runtime, I/O and scoring costs across the
declared nightly layouts. Include each shared step's cost once. Size the nightly increment
around one shared linked smoke plus cheap source checks. Move optional
smoke diagnostics to weekly if measured coverage exceeds the allowance, keeping every
full qualification configuration, input and criterion at its approved tier. A5.10 separately
has 15 minutes and needs a fresh measured aggregate after full FWE27 moves to weekly.
[Nightly runner](../../../utility/nightly/runners.json) · [A5 membership and timing](A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications)

For the extraction, schedule affected full FWE26 and FWE30 replays in the existing weekly
qualification jobs. Where the shared engine changes FWE22 inputs, also schedule the full
FWE22 predecessor replay in its weekly `Tier=long` blocks. D12 budgets about **19–29 h for
FWE26 plus FWE30** across four layouts at 16 process slots. FWE22's 4 December A4 closure
recorded the following elapsed case times. Its source layouts used eight workers.
[A4 run configuration](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/campaign-manifest.json:14)

| FWE22 layout | Measured elapsed time |
|---|---:|
| Strict, eight workers | [679.11 s](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/srcsep-fwe.j5OjWh/extended-strict/results.json) |
| ASan/UBSan, eight workers | [1,852.09 s](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/srcsep-fwe.j5OjWh/extended-sanitized/results.json) |
| Native, one rank | [4,304.04 s](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/extended-native-1/results.json) |
| Native, two ranks | [4,826.72 s](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/extended-native-2/results.json) |
| **Sum before rounding the layout times** | **11,661.95 s (3.24 h)** |

Use the measured **3.24 h** as the FWE22 replay baseline. Carry the historical **8 h**
planning allocation until the candidate build and loaded weekly timing are measured. It
includes about **4.76 h** above the recorded case durations for build, launch and load.
The combined planning allowance remains **27–37 h** before full FWE27, A6 qualification
and other long tests. Plan multiple weekly windows if needed under D12's frozen-build
and retained-shard rules. Log elapsed cost and resources on the new manifests and schedule
after measuring actual headroom. [D12 cost record](A5_CONTINUUM_CHRONOLOGY_PLAN.md#9-decisions-accepted-by-the-user-on-2026-11-30)
· [FWE22 long blocks](../../../MakefileTest/Table:870) · [Weekly runners](../../../utility/nightly/runners.long.json)

FWE26 detects checkout input changes from its hashed source/dependency set. Include newly
extracted sources and headers. FWE30 resumes a prepared campaign and verifies its pinned
runner and builds. Prepare and bind a new FWE30 store for the candidate source manifest and
verify the expected manifest at launch so a sealed old store cannot be presented as current
evidence. Keep the sealed predecessor attempts. Compare canonical raw replica data digests
on the same frozen keys and identical scores, and require the full four-layout verdict for
the changed build. Treat this as equivalence evidence for the same science experiment.
Preserve any mismatch and diagnose it before proceeding. [FWE26 source identity](../../test/run_fwe26_weekly.py:178)
· [FWE30 prepared campaign reader](../../test/run_fwe30_weekly.py:58)

For source modes require strict compiler warnings and ASan/UBSan. For linked rows require
normal AMPS builds, one and two ranks with a real ownership split, then the approved hybrid
comparison. Record which build completed each layout. Same-layout restart uses byte-exact
canonical values and event order. Cross-layout stochastic keys, mark identities, deadlines
designated exact by the contract and owners use canonical physical keys. For genuinely
order-dependent diagnostics use a pre-frozen operand-based floating allowance with an
independently discriminating negative control. Preserve source, input, compiler/MPI/worker,
executable, registry and reference hashes. Use exact-key readers that reject omissions,
duplicates, wrong layout or stale evidence even if the count matches. Register each
verification group in the same change that adds its evidence. [Routine and long
registration](../../AGENTS.md) · [SEP orchestrator](../../../tools/sep_test_orchestrator.py) ·
[Long routine](../../../utility/nightly/runners.long.json)

The current source gates can be rerun before touching each native seam. The focused targets
below supply the bounded component and chronology regressions. Use the registered full
campaigns for A4/A5 qualification at their declared ensembles.

```sh
make -C srcSEP test-material-background-unit test-material-tube-kinematics-unit
make -C srcSEP test-polarized-wave-state-unit test-polarized-wkb-unit
make -C srcSEP test-transport-common-unit test-fte-dmumu-unit test-a5-fwe31-chronology
```

For the new A6 evidence, run an isolated standalone build with the approved configuration,
then the same production-linked case matrix on one and two ranks. Each restart case uses
three fresh launches sharing one immutable input, one pinned binary and an explicitly
recorded cut generation. Store source, build, run and reference manifests with the native raw
readbacks and the independent scorer's result. Run staged-refusal cases from a canonical
saved starting image so each can perform the same clean retry. Review timing on a loaded
runner before accepting placement. [Current source targets](../../makefile)

Implement in reviewable changes. Start with the A5 exit and A6 deck freeze. Then do Stage 12
linked admission and the qualification-preserving core extraction. Develop WKB, deterministic
material integration and the checkpoint codec tests in parallel against the frozen interfaces.
Join the material/collision/migration path after the first two operators pass, then connect it
to the real host transaction with ledger and rollback checks. Integrate persistence once
committed publication is qualified. Run end-to-end evidence and compatibility on the combined
source, with the registered routines measuring their real footprint. Failures in a dependent
gate pause that claim and retain the original fixture and thresholds.

## 5. Closure record to sign

- A5 closure revision and receipts, isolated linked Stage 12 admission, signed physical/setup
  scope, test IDs, build layouts and numerical error allocations.
- Reviewed fixture, independent reference generator, reference/manifest hashes and actual
  nominal/negative-control status per required layout. Include linked native success,
  cross-rank particle and face transfer, same-layout independent-process restart, and all-rank
  refusal and recovery evidence.
- Exact ledgers, source and executable digests, immutable reports, measured runtimes and runner
  placement, and applicable predecessor and Track B regression reports. Link the final verdicts
  into `STATUS.md`, the test instructions, the requirement registry and the checkpoint format
  documentation.

Each mandatory row must be evaluated and pass its predeclared gate. A missing capability,
receipt or declared layout leaves A6 open. After closure the release record gives the exact
standalone configuration, clock and domain it qualified. [A6 original exit
criteria](A6_NATIVE_TRANSACTION_PLAN.md#9-execution-and-closure-record)
