# B11 implementation plan — independent physical benchmarks for legacy two-wave turbulence

**Planning record, reviewed 2026-12-02.** The B6 owner decision selects the smooth-shell benchmark and its controls. B10 is implemented at `661c4d2`. Issue a verdict for integrated storage and a verdict for wave-number-resolved storage on the approved stationary proton experiment. Score independently predicted initial growth and damping, signed particle work and the onset of feedback. Check streaming and wave-energy readbacks against the same work and quantify the modeling error of each storage closure. Pin a committed AMPS revision, the input and reference hashes, compiler and configuration, executable hash and campaign seeds before collecting scored evidence. Working-tree builds can supply development and sizing evidence. [Roadmap §6.5](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#65-independent-legacy-validation-and-exit-gates) · [Signed B6 benchmark](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#94-select-the-independent-b11-benchmark-at-b6)

## 1. Entry conditions and order of work

| Predecessor | Integrated storage | Wave-number-resolved storage |
|---|---|---|
| B6 contract | Signed controlled proton source, fixed spectral shape and exchange contract. | Signed controlled proton source, clipped bin projection and exchange contract. |
| B7 acceptance | **Accepted 2026-12-04.** Stationary ownership, transport and integrated cascade operator verification. | **Accepted 2026-12-04.** Stationary ownership, transport, resolved grid and cascade operator verification. |
| B8 acceptance | **Accepted 2026-12-04.** Certified stationary linear-pitch source and externally driven integrated history. | **Accepted 2026-12-04.** Certified stationary linear-pitch source, resolved bin rates and externally driven history. |
| B9 feedback and refusal bound | **Open.** Controlled exchange implementation is signed. The powered feedback comparison and full-window refusal bound remain pending. | **Open.** Controlled exchange implementation is signed. The powered feedback comparison and full-window refusal bound remain pending. Per-bin exhaustion is a measured risk. |
| B10 formal closure | **Open.** Committed stationary MPI-only restart and fault evidence at `661c4d2`. Formal closure awaits B9. | **Open.** Committed stationary MPI-only restart and fault evidence at `661c4d2`, including the resolved node and bins. Formal closure awaits B9. |

The owner accepted these B7/B8 scopes for both representations on 2026-12-04. Physical cascade accuracy remains an open B11 applicability question. [B7 scope](B7_LEGACY_WAVE_TRANSPORT_PLAN.md) · [B8 evidence and status](../../STATUS.md) · [B9 entry and exit records](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md) · [B10 evidence](B10_LEGACY_WORKFLOW_RESTART_PLAN.md#7-implementation-evidence)

| Package | Deliverable | Integrated entry and exit | Resolved entry and exit |
|---|---|---|---|
| B11.1 — audit and specify | Trace native sources, coefficient providers, movers, wave owners and observables. Pin B6–B10 evidence and record units, branch signs and case keys. | Begin from B6. Trace branch energy, its fixed shape and publication. | Begin from B6. Trace bins, their edges, within-bin shape, replicas and derived totals. |
| B11.2 — independent reference | Implement §3 with a source-step reader. Converge the shared fine wave grid and publish implementation and modeling error budgets. | Begin from B6. Pass conservation and both initial-power integrals for fixed-shape storage. | Begin from B6. Also pass clipped support, per-bin work, bin 28 sign and harmonic checks. |
| B11.3 — bounded native controls | Wire the actual FTE host step, frozen-wave and exchange-off controls, output and exact case reader. Run on one and two ranks. | Score the accepted B8 exposures and SI onset on the integrated owner. Score branch totals and owner readbacks within admitted scope. | Score the accepted B8 exposures and SI onset on the resolved owner. Also score seeding, exact-zero bins and spectral sensitivity. |
| B11.4 — feedback feasibility and freeze | Establish the §5 bias, cost and refusal bounds. Freeze a reviewed design that fits the end-to-end wall-clock cap in §5.4. | Begin after §5.1 passes for integrated storage. Use the uncertainty and duration supported by its branch-total signal. | Begin after the resolved §5.1 gate. Include the per-bin reserve, refusal and smallest required spectral signal. |
| B11.5 — coupled benchmark | Run the assigned, frozen ensemble and report the required physics, precision and refusal scores with artifacts. | B7/B8 acceptance and the B9/B10 sequence below apply. Score work histories and the feedback contrast in J. Check initial streaming and branch energy readbacks. | Apply the same sequence per representation. Also score spectral redistribution after accounting for the branch total. |
| B11.6 — publish verdicts | Audit the combined revision, the automatic registrations made in B11.2/3/5, predecessor regressions and §7 exit records. | Submit the signed integrated verdict and scope to B12. | Submit the signed resolved verdict and scope to B12. |

**Owner decision, 2026-12-04.** B9 owns the powered matched-mesh comparison and the full-window refusal bound for each storage type. B10 receives a formal disposition after B9. B11 separately compares each qualified implementation with the independently converged kinetic solution. Archive which observations belong to each comparison and reserve fresh scoring keys wherever the B9 results inform B11 design. The scored campaign design still requires measured bias, precision, refusal and weekly-cost evidence and owner review. The one-active-branch B9/B11 deck and the two-populated-branch extension have distinct prerequisites and verdicts.

**Owner decision, 2026-12-07.** The stationary one-active-branch verdict
requires cascade disabled for integrated and resolved storage. The
native cascade-on cases remain legacy-operator wiring witnesses against
the stated recurrence and the zero-transfer ideal-MHD comparator. The
separate resolved 32-pair development pilot diagnoses the existing bias
on each anisotropy sign under its three-hour per-sign allocation. The
scored weekly budget remains two hours. [Cascade disposition](b11_cascade_disposition.json) · [Pilot and precision contract](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#23-measure-two-ways-to-reduce-cost)

## 2. Physical deck and quantities to freeze

Use a straight fixed tube, stationary homogeneous proton plasma, the real FTE-Dmumu host step, a single populated propagation branch and a measured interior volume. Disable wave transport, reflection, cascade, shock, injection, focusing and adiabatic changes. Verify all applied switches, zero external work in the closed arm and the owner of the measured segment. Set and read back the boundary reservoir and the inactive branch. Keep separate experiments for each propagation sign and anisotropy sign. Both signs of growth/damping can then be tested at fixed propagation direction. Reverse the line tangent separately as a coordinate control.

| Input | Specification |
|---|---|
| Plasma and geometry | Use `B=5 nT`, `n=4.792267349250855e6 m⁻³`, `V=10¹⁵ m³`, `μ₀=1.256637062e−6 H/m` and `c=299792458 m/s` from `b6_legacy_fixture.json`. Take `m_p=1.67262192369e−27 kg` and `q_p=1.602176565e−19 C` from the signed physical-proton slab fixture. The base fixture's mass and charge belong to the historical diagnostic. Derive `ρ=n m_p` and `v_A=B/√(μ₀ρ)≈49.8191 km/s`. Read back native constants, volume and orientation before scoring. |
| Spectrum | Positive host wavenumber. Use `S(k)=[1+(10⁷ m × k)²]^(−5/6)` on `[2e−8,8e−7] m⁻¹`, zero elsewhere. Start with 1 J magnetic energy in the active branch. Seed resolved bins with exact integrals over the clipped full-width centered B7 bins. Record total, bin values and derived densities after all initialization and boundary writers. Integrated storage retains this fixed shape as its amplitude evolves. Resolved storage retains this shape **within each bin**, normalized to the bin's current energy. |
| Proton shell | In the selected wave frame set `x=(v′−2e6 m/s)/(2e5 m/s)`. Use `F₀=C exp[−1/(1−x²)](1+εμ)` for `\|x\|<1`, zero outside, with `ε=+0.2,−0.2`, and a separate `ε=0` null. Normalize using `2πv′²dv′dμ` to the declared wave-frame SEP density. The base slope deck uses `1 m⁻³`. Apply the equal-host-time Jacobian when assigning native represented counts. |
| Window and confinement | Keep the signed 0.5 s trial for externally maintained **source** readback. The base shell supplies at most about `9.63184e−4 J` total relaxation work, or `4.81592e−4 J` magnetic in magnitude. Use the initial-power sizing time `8.75e3 s` only as a scale. For the full shell `max\|v∥,host\|=(2.2e6+v_A)/(1+2.2e6 v_A/c²)≈2.24982e6 m/s`. Require `T max\|v∥,host\| < min distance to a measured-cell face`. A central start in a `2e10 m` segment gives `T < 4444.8 s`. The pilot used `2400 s`. A window at the sizing time requires length greater than about `3.94e10 m` with a central start. Preserve physical volume and verify native positions and face margins. Freeze the duration using reachable intervals, bin reserve, harmonic error and sensitivity. |
| Wave and particle admission | Record the ratio of fluctuating to background magnetic energy, nondispersive and equal-harmonic approximations, SEP-to-background density ratio, admissible pitch intervals and margins at every output. The reported physical rates apply to the controlled slab. Keep finite-weight and closure errors separate from quadrature. Simultaneous active branches, moving plasma, and a cascade-enabled physical verdict require other contracts. |

The B9 pilot omits particles which give zero resonant work. Include the full shell in absolute density, streaming and energy scores, or add the analytically free-streaming population as a separately verified, immutable contribution with its proper host weight. A change-only score may cancel it if confinement is established. Ordinary Jokipii has its own resonance support. Any full-shell observable for that arm needs its own population and support audit. [Base constants](b6_legacy_fixture.json) · [Physical proton constants](b6_legacy_slab_fixture.json) · [B6 smooth-shell reference](b6_legacy_closure_reference.py) · [B9 native initializer and readbacks](../../util/sep_b9_native_validation.cpp)

## 3. Independent kinetic reference

Use plasma-rest-frame host time `t` in seconds, `σ=±1` relative to the magnetic field, and `μ=σp′∥/p′` in the selected wave frame. Define `γ_A=(1−v_A²/c²)^−½`, `p′=γ′m_p v′`, `Ω=|q_p|B/m_p`, `k′=k/γ_A`. Independent implementations of two integrals determine the initial power. The following host fractional **energy** rate follows the signed B6 conversion of Battarbee et al. Eq. (10). For harmonic `η=±1`,

```text
μ* = −η Ω/(γ′v′k′)
gη(k,t) = π² |q_p| B/(γ_A ρ v_A)
          × ∫_{|μ*|<1} v′³ (1−μ*²)|μ*| ∂μF(v′,μ*,t) dv′ .
```

Weight the harmonics by their respective energies. For the equal mixture use `g=(g₊+g₋)/2`. Average in each supported bin with weight `S(k)dk` to obtain `g_j` in host s⁻¹. For fixed-shape storage `g_int=Σs_j g_j`, with `s_j=∫_j S dk/∫S dk`. The initial powers are `dE_B,j/dt=E_B,j g_j` and `dE_B/dt=E_B g_int`. Bins of zero support have zero power and no fractional-rate denominator. At later times evaluate the derivative on the evolved distribution and use the current energy of the eligible harmonic when computing power. B8's two-moment linear fit has a certificate for its prepared populations. The evolved derivative requires the kinetic solution. [Signed equations and frame mapping](B6_LEGACY_TWO_WAVE_CONTRACT.md#6-implemented-closure-reference) · [Battarbee, Laitinen & Vainio, §2.3, Eqs. (7)–(10)](https://arxiv.org/html/1303.4340v1#S2.SS3)

For the second integral let `H` be the equal-host-time number density per unit primed velocity volume, `F=aH`, and let `Jμ` be the pitch current for each fixed speed. `Wη(k)dk` is **total** wave energy per host volume in the harmonic. Its sum over harmonics integrates to `2E_B/V`. At the resonant `k′=Ω/(γ′v′|μ|)` the host equations are

```text
a = dt′particle/dt = 1/[γ_A(1+v_A v′ μ/c²)]
W′η(k′) = Wη(γ_A k′)/γ_A
D′ = [π Ω/(2 γ′ ρ v_A²)] (1−μ²) k′ W′η(k′)
Jμ = −D′ ∂μ(aH)                     ∂t H = −∂μ Jμ
dK/dt = V ∫ 2πv′² dv′ γ_A v_A p′ ∫ Jμ dμ
dE_B,j/dt = −(V/2) ∫ 2πv′² dv′ γ_A v_A p′ ∫_{k(μ) in j} Jμ dμ .
```

Use only the resonant harmonic on each pitch side. Set no-flux walls at accessible endpoints given by `|μ| ∈ [γ_A |q|B/(p′ k_hi), min(1,γ_A |q|B/(p′ k_lo))]` when this interval has positive width. Retain stationary pitch outside that set. At an internal edge with transmitting neighbors enforce common current and the diffusion interface matching of `aH`. A zero-power link transmits zero current. Integrate the signed work over each resonant interval, including both pitch sides. Integrated storage advances one wave total. Resolved storage advances each bin. Reconstruct host field-parallel streaming as `S_B=∫2πv′²dv′dμ H σ(v′μ+v_A)/(1+v_A v′μ/c²)`, in m⁻² s⁻¹. Compare with `Σ w_i sign(B·tangent) v_line,i / V`. Freeze the coordinate convention in the analysis files. The existing B9 continuum pilot prints streaming in the branch direction. Converting the backward branch to the field convention changes its sign. [B9 host-time derivation](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#scattering-reference-and-energy-moment) · [Pilot solver](b9_feedback_preflight.py)

The finite-volume solver uses an independent speed quadrature and nodal
pitch control volumes. It places nodes at both resonance walls and at
the spectral cut points. Each link transfers one current between the
two dual volumes and contributes its entire pitch increment to the
magnetic work. The link next to each wall contributes work while the
outward wall current is zero. For a frozen-wave run the equilibrium
has constant `aH` on each connected interval.

The source gate compares the flux-derived initial power with the weak
spectral integral at three nested pitch resolutions for both signs and
both representations. The two analytical quadratures share the same
weak-form law. B6 supplies the independent normalization anchor. The
closed arm checks `ΔK+2ΣΔE_B=0`. The weekly cross-check compares both
arms and their difference with the archived independent B9 trajectories.
An evolved spectral-power check remains required before qualification.
Separate harmonic evolution in the near-symmetric shell is recorded as
a diagnostic. A discriminating harmonic test requires a different
reviewed population or preparation.

**Reference qualification before native ensemble scoring**

1. Reproduce the B6 smooth-shell magnitude `5.50296e−8 s⁻¹` at the base density using unrounded receipts for comparisons. Check the mirrored sign, the wave-frame isotropic null, and the 13 initially resonant bins 28–40. Resolve bin 28 with the B8 absolute sign bound. Recompute the initial rate by independent integration in wavenumber and in pitch. Compare integrated and summed resolved *initial* powers for the common seed.
2. Verify stationary mass in each connected pitch interval, structural zeros, nonnegative counts and wave resources, and closed energy exchange. Include constant-coefficient diffusion on a reflecting interval with an analytical cosine decay and a manufactured clock-dependent equilibrium. Check a jump in wave amplitude at an interior interface. Treat any initial wall adjustment from the linear profile with a weak initial power and a separately refined finite-time solution.
3. Refine pitch spacing, speed quadrature, spectral quadrature and time independently on at least three levels with the other errors resolved. Use an independent time integrator or frozen linear propagator on a tractable case. The B9 pilot co-refines speed and pitch and assigns face work by its sampled resonance. Its finest level and matched-native-mesh solution are useful cross-checks. Publish per-observable error estimates and asymptotic evidence, including the smallest scored bin and the feedback contrast. Hold the 128 physical storage bins fixed for the native verdict. Spatial refinement is inapplicable to the homogeneous single-cell benchmark. Verify confinement and geometry readback separately.
4. Keep the source solver independent of production rate tables, pitch meshes, random draws and deposited increments. Use a separate scorer for native output. Check normalization, wave-work signs and event weighting using raw velocities, represented weights and owner energies. Preserve the original B6–B9 receipts and hash every reference dependency. [B6 independent power calculation](b6_legacy_closure_reference.py) · [B8 frozen bin and reconstruction evidence](b8_legacy_rates_reference.json)

### 3.1 Distinguish implementation error from storage modeling error

Build both storage-matched kinetic references and a common spectrally refined kinetic reference. The former retain the integrated fixed shape or the native 128-bin projection. For the common reference, evolve the spectral energies from the same normalized physical seed on the same support, with at least 128, 256 and 512 wave bins or a converged continuous-`k` treatment. Hold volume, clocks, frames, initial population and physical support fixed. Align the exact support endpoints and conservatively integrate the refined spectra over the native bins for comparisons. Refine pitch, speed and time independently of the wave grid so their errors do not set its apparent convergence. Use the same nondispersive resonance law and documented harmonic populations throughout. An equal-harmonic run on the refined grid isolates the storage approximation. A separately evolved two-harmonic run records the response on the near-symmetric deck.

In the weekly comparison all three wave resolutions and the integrated
case use the same pitch nodes, including the 512-bin cut points. Repeat
the coarse and fine storage comparison on a shared halved pitch mesh.
Report the change in the storage difference as its measured pitch
sensitivity. Use the full 250 m⁻³, 2400 s window for this test. The
40 s source histories check normalization and signed relaxation.
The weekly integrator uses BDF with the sparse derivative of the same
link currents and magnetic payments. This removes the explicit stability
restriction from very narrow cut cells. The source suite compares the
sparse implicit advance against DOP853 on the nonlinear resolved history
using both particle work and bin energies.

For each required physical observable `Q`, report `Q_native−Q_storage` as the implementation error and `Q_storage−Q_fine` as the storage modeling error. Quote numerical reference uncertainty for each difference. Before scoring, freeze the allowed storage modeling error or the limited physical claim the owner will accept. Agreement with the fixed-shape or 128-bin reference establishes implementation fidelity. The fine-grid comparison sets the accuracy claim within the declared kinetic model.

The existing 250 m⁻³ growth references illustrate why both errors matter. The integrated and resolved magnetic gains are 0.02671 and 0.02772 J, but the streaming feedback contrasts are `−7.57e3` and `−3.19e4 m⁻² s⁻¹`, a factor of 4.21. At 600 m⁻³ the growth contrasts are `−4.40e4` and `−1.91e5 m⁻² s⁻¹`, a factor of 4.33. The integrated closure distributes the growth over the fixed shape, including nonresonant wavenumbers. At 250 m⁻³ its equivalent per-bin relative change is 2.67%, while the largest resolved bin change is 14.41%. Carry these contrasts into the refined-grid check. [250 m⁻³ reference](../../../test_output/srcSEP/b9-exchange.br1eK3/feedback-preflight.json) · [600 m⁻³ reference](../../../test_output/srcSEP/b9-exchange.br1eK3/feedback-preflight-600.json)

## 4. Native experiments and discrimination

Implement a thin B11 descriptor and runner through normal component dispatch, `amps_time_step()`, the FTE-Dmumu mover and the existing legacy wave owner. Factor common fixture initialization or read-only observers from B8/B9 where useful. Keep the historical manager identifiable in the output. Read native particle states and unique-owner wave bins at the initial cut and each output cut. Record per-bin work, applied scheme/owner, counters, reservoir writes, first post-update coefficient or hazard, and handling of typed refusals. The B9 diagnostic hard-codes 16 midpoint speeds, mesh spacing 0.025, a 2400 s duration and a restricted list of densities and steps. Give the B11 input a validated, versioned specification for the frozen values and their refinement variants. Keep the B9 input version reproducible. [B8 source dispatch](../../legacy_b8_source.cpp) · [Native B9 driver](../../legacy_b9_exchange.cpp) · [FTE-Dmumu entry](../../focused_transport_dmumu.cpp)

| Arm | Required native observation and independent comparison |
|---|---|
| Externally maintained source | Use the accepted B8 stationary FTE exposures and actual B8 source write; replay the same-build trace for every declared source preparation and rank. Compare SI rates, absolute initial magnetic power, bin masks and `E_B expm1(g Δt)` with the panel replay and a distinct continuum reconstruction budget. Check the base-density signed slopes and deterministic null. The declared drive is external and the particle work is zero. |
| Ordinary frozen Jokipii control | Freeze wave writes and invoke the ordinary FTE pitch kick through the self-consistent branch-total provider. Independently verify coefficient, derivative, pitch relaxation and pathwise plasma-frame kinetic-energy invariance. Use the inputs and boundary treatment below. |
| Resonant frozen and exchange-off controls | Use the same cohort as the coupled arm. At fixed waves score frozen particle work with the independent holding-work readback. Compare pitch relaxation and streaming as diagnostics. The exchange-off arm streams with exact zero pitch events, work and wave changes. Record which operator actually ran. |
| Coupled onset | Run growth and damping in the two separately prepared propagation directions. At the initial cut compare the native generator's expected signed link work on the actual cohort to both initial power routes, with its mesh/weight budget. At the predeclared cuts score native particle work `W(t)=Σ_i w_i ΔK_i(t)` in J against the independent history. Require the paired feedback contrast `W_coupled(T)−W_frozen(T)` in J to have the predicted sign and magnitude. Use the active magnetic energy and change in streaming to verify the same work. For resolved storage score the preselected redistribution across bins with the branch-total component accounted for. Check absolute field-parallel streaming at initialization and the nonresonant population separately. |
| Branch and spectral discrimination | Compare branch-oriented results for reflected physical preparations and verify the field-coordinate transformation. Measure both active and inactive branch energies and signs. In resolved mode redistribute positive energy between preselected resonant and nonresonant bins at fixed total, derive the changed source and hazard independently, and verify them. In integrated mode compare the physical fixed-shape projection and document the lost spectral information. Preserve the energy and normalization of each fixture. |

For the **ordinary frozen Jokipii** deck propose `q=5/3`, `k_min=2e−8 m⁻¹`, `k_max=8e−7 m⁻¹` and both band radial exponents zero. Freeze these as coefficient parameters independently of the resolved seed shape, so the band is constant throughout the long cell. Use both native branch contributions, `δB²=2 μ₀(E_B,+ + E_B,−)/V=2.513274124e−21 T²` for the 1 J total, or `δB²/B²=1.00531e−4`. Use the explicit reject amplitude policy in the nominal deck and check that the regularization count stays zero. Test equal-total unequal branch splits, a typed over-amplitude refusal and, as a separate control with limiting enabled, proportional branch scaling to `δB²=B²`. Read back coefficients, inputs and the effective band.

Independently normalize `P(k)∝k^(−q)` to `δB²`. In the smooth resonant band use `k_res=Ω_rel/(v|μ_host|)`, `D=(π/4) Ω_rel² (1−μ_host²) P(k_res)/(B² v|μ_host|)` and `∂μD=D[(q−1)/μ_host−2μ_host/(1−μ_host²)]`. Qualify exact zero outside the band and the typed nondifferentiable-coefficient refusal for in-band resonances within the native `32 ε_double max(1, |k_res|, |k_edge|)` test on numeric SI wavenumbers, including an exact edge. For short-time distribution tests choose interior starting nodes and bound excursions into both edge neighborhoods across the actual FTE substeps, or independently implement the native edge policy. Require zero plasma-frame kinetic work on each path, using operand-based roundoff bounds on decoded `K`. [Branch variance and amplitude policy](../../coefficient_providers.cpp) · [Production coefficient and band-edge guard](../../../src/models/sep_common/sep_coefficient_physics.cpp) · [Native stochastic step](../../util/sep_focused_transport_core.cpp)

For each coupled interval decode `K=p²c²/(E+mc²)` independently from the native particle state, with `E` the plasma-frame total energy. With `σ` the branch relative to **B** and fixed wave-frame energy, the Lorentz boost gives `E−σ v_A p_B=E′/γ_A`. Hence for each particle use

```text
ΔK_i = σ v_A Δp_B,i
p_B,i = m_p γ_host,i v_B,i,    v_B,i = sign(B·tangent) v_line,i
γ_host,i = [1−(v_B,i²+v_⊥,i²)/c²]^(−1/2).
```

Check this identity per particle using its own before/after Lorentz factors. Use an independently justified arithmetic bound on the kinetic and momentum operands to retain sensitivity to small transfers. Independently attribute the realized magnetic bin payment `−w_i γ_A v_A p′ Δμ/2` to the unique owner and require `W+2Σ_j ΔE_B,j=0` within the declared readback allowance. These two identities constrain velocity mapping, signs and the ledger. Ordinary streaming uses `v_B` and is approximately proportional to work on this narrow shell. The exact streaming moment for that comparison uses `γ_host v_B`. Particle-dependent factors and cancellation can affect the ordinary streaming ratio, so apply the exact identity per particle. [Wave-frame encode/decode and arithmetic bounds](../../util/sep_b9_legacy_exchange.cpp)

The closed and exchange-off arms require exactly zero external work. In frozen resonant mode the driver sets `H_ext=receipt.particleJ` and has zero magnetic work, so its internal residual closes by construction. Require directly measured fixed waves and compare `H_ext` with the independent native work `W` using an operand-based bound. The fixed-wave continuum `∫(dK/dt)dt` in J supplies the statistical reference for that same work. Count wave, work and streaming-change readbacks of the same transfer once in the statistical budget. The initialized absolute streaming, nonresonant population and resolved spectral redistribution retain their own criteria. [Native holding account](../../legacy_b9_exchange.cpp)

**Case matrix for the deck review.** Let `σ` be propagation relative to **B**, let `b=sign(B·tangent)`, and use one active branch per physical preparation. Both representations run the following cases. Freeze exact case keys, cuts and seeds in the manifest.

| Row | Propagation `σ`, anisotropy `ε`, orientation `b` | Role |
|---|---|---|
| Source slope and null | `σ∈{−1,+1}`, `ε∈{−0.2,0,+0.2}`, `b=+1` | Scored deterministically at 1 m⁻³ after B8 acceptance. |
| Coupled and paired resonant frozen | `σ∈{−1,+1}`, `ε∈{−0.2,+0.2}`, `b=+1` | Scored histories and paired feedback. Each of the four physical preparations per representation has its own signal, reserve and refusal bound. |
| Exchange-off and full shell | Same four preparations and scored windows | Required controls. Audit represented density, streaming and energy with the nonresonant population present or accounted for by §2. |
| Branch selection and line reversal | Compare both `σ` at fixed `ε` in the nominal runs. Repeat the four preparations at `b=−1` on matched bounded slices with the same physical cohorts and keys. | Required controls. The populated branch must follow `σ`. For mirror preparations the branch-coordinate history agrees and field streaming changes sign when `σ` reverses. Reversing only the line leaves field-frame observables invariant. |
| Ordinary Jokipii and resonant equilibrium | Jokipii uses a fixed ordinary coefficient deck and its branch-split, amplitude and edge probes. The resonant frozen equilibrium uses `ε=0` with the host-weighted shell. | Required bounded controls with their own references. In the stochastic equilibrium the expected work is zero. Freeze a statistical allowance for any measured mean. |
| Spectral rearrangement | Forward growth preparation, `σ=b=+1`, `ε=+0.2`, on a bounded slice | Required resolved control at fixed total magnetic energy. Integrated storage checks its same-total fixed-shape projection. |

## 5. Feasibility, bias, and statistical freeze

### 5.1 Diagnose the native pilot discrepancy before sizing a scored run

The archived contrasts below are coupled minus resonant frozen, in the pilot's branch-streaming convention at `T=2400 s`. The `100 s` and `50 s` values are host step sizes. Streaming is shown in m⁻² s⁻¹ to identify the original evidence. The scored B11 contrast and the cost calculation use the corresponding work in J.

| Density and host step | Storage | Independent growth / damping | Native growth / damping | Pairs per case |
|---|---|---:|---:|---:|
| 250 m⁻³, 100 s | Integrated | `−7.57e3 / −7.47e3` | `−1.19e5 / −9.45e4` | 4 |
| 250 m⁻³, 100 s | Resolved | `−3.19e4 / −3.02e4` | `+1.39e5 / +2.74e5` | 4 |
| 600 m⁻³, 50 s, 12 representatives per node | Integrated | `−4.40e4 / −4.27e4` | `+5.73e4 / +1.10e5` | 2 |
| 600 m⁻³, 50 s, 12 representatives per node | Resolved | `−1.91e5 / −1.68e5` | `+7.61e5 / +4.75e5` | 2 |

Six of eight paired means have the opposite sign to the continuum. This includes both refined 600 m⁻³ integrated means. The 250 m⁻³ integrated means have the expected sign and 12.6–15.7 times the predicted magnitude. The refined resolved growth contrast is `+0.06341 J` against `−0.01588 J`, 4.84 estimated standard errors from zero and 6.06 from the prediction. A two-sided Student statistic with one variance degree of freedom gives `p≈0.104` against the prediction, conditional on its normality assumptions. The small samples are consistent with sampling noise and leave the bias unresolved.

Checking each arm mean against the continuum yields 12 distinct comparisons across the two densities and two anisotropy signs. The frozen arms have identical per-seed readbacks across storage types. All 12 arm means are within two estimated standard errors, and nine are within one. Work and streaming give the same standardized residuals to the displayed precision. In the archived forward-branch cases the per-run ratio `W/ΔS_B` spans approximately `8.33302e−8` to `8.33322e−8 J m² s`, close to `m_p v_A V≈8.3328e−8 J m² s`. The score uses the independent work and the per-particle identity in §4.

At 600 m⁻³ the matched-mesh infinite-count contrast differs from the continuum by at most 2.1%. The most depleted resolved bin still retains about 72% of its starting energy in the independent solutions, while six of eight coarse native resolved coupled runs refused the wave budget. This supports a finite-marker-weight explanation. The refined pilot changed both weight and time step. Isolate weight at fixed host step and compare with the independent per-bin reserve before assigning a cause. Keep all refusals in the record. [250 m⁻³ linked pilot](../../../test_output/srcSEP/b9-review.gVD2J3/feedback-100s/results.json) · [600 m⁻³ linked pilot](../../../test_output/srcSEP/b9-review.gVD2J3/feedback-600-refined/results.json) · [Coarse refusals](../../../test_output/srcSEP/b9-review.gVD2J3/feedback-600/results.json) · [250 m⁻³ reference](../../../test_output/srcSEP/b9-exchange.br1eK3/feedback-preflight.json) · [600 m⁻³ matched-mesh reference](../../../test_output/srcSEP/b9-exchange.br1eK3/feedback-matched-mesh-600.json)

First compare each distinct native run type's mean work with the independent matched-mesh solution before inspecting the paired contrast. Record each arm's mean, uncertainty, bin reserve and the first differing time. Count a shared frozen arm once in the arm-level audit and preserve its covariance with both coupled arms. The archived matched-mesh receipt gives streaming and magnetic work. Have the B11 oracle also emit the fixed-wave kinetic first moment directly. Compare initialized weights, the omitted population, field/branch streaming signs, wave bins and clocks. Use the exact initialized nodes to compare the first frozen interval's generator and transition statistics. Use diagnostic keys separate from scoring.

The first new preflight varies representative count at fixed physical density, mesh, host step, duration and wave seed. Lower weight inversely with count and use disjoint paired keys. Measure both individual-arm and paired work variance, finite-weight change in the mean, refusal frequency, smallest bin reserve, startup, stepping and total process cost. Test whether paired variance scales as `1/N` over at least three counts. Include practical higher counts up to 10–20× the base if timing and memory permit. Before B11.4 sizes or launches a scored run, fix any demonstrated discrepancy with a regression that fails before the fix, or independently bound it. Require a reproducible total bias allowance `b < |δ|` in J for each required contrast. Record the unresolved bias allowance and keep the campaign infeasible if the diagnostic cannot establish that bound.

For the development report, compare each arm with the matched 16-speed,
100 s host-batch expectation. Report the signed Student statistic and
Holm-adjusted probability over the complete arm means. Flag a mean
conditional on acceptance. Pool `N s²` across all complete count strata
within each preparation using their variance degrees of freedom, and
show the count-by-count spread and all cost projections. The upper
variance and cost projections are conditional on the Gaussian `Var=A/N`
working model. They do not establish the bias or refusal bounds.

### 5.2 Cost at the current pilot spreads

**Owner planning decision, 7 December 2026.** Size raw live and frozen
work agreement with a per-arm margin of one quarter of the independent
feedback contrast magnitude in joules at each nonzero scored cut. Size
refusal with a 1% maximum probability per full live window and 99%
simultaneous confidence across eight preparations. Prioritize a
mathematical bound and retain the two-hour weekly cap. Record any
separately approved resolved development allocation before using it.
Check costs at the observed slot utilization
and memory footprint. The final scored thresholds and manifest still
require the §7 freeze. The original independent-sign raw-means design
exceeds the weekly cap even using the most favorable measured counts
(185.7 ideal eight-slot hours for one integrated propagation direction).
On 7 December the owner selected the shared-key design in §5.4 for
evaluation at the same per-arm margins. Thirty complete four-arm keys
gave raw SDs of 16.37–17.16 mJ. One integrated direction alone projects
to 531 ideal eight-slot hours for the final cut at weekly process
timings. Use the paired differences for diagnosis. The approved raw
agreement requirement keeps powered integrated feedback `SKIP` under
the two-hour cap. [Per-key work and sizing receipt](b11_integrated_shared_key_sizing.json)
The weekly native controls now report the bounded carried-clock work
replay, fixed-total reseed and single-branch cascade witness. The
scored feedback suite still requires an admissible design and a
frozen case manifest. [Development results and diagnostic limits](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#6-order-decisions-and-closure)
For resolved diagnosis, group the four sign/arm histories by key.
Use the paired live-minus-frozen work innovation, frozen odd response
and a native detailed-balance check on the frozen even initialization.
Preserve raw per-arm agreement for the scored verdict. Fresh-clock
propagation is the conditional law given an arm's weighted counts and
published waves when its surviving exponential depths are unobserved.
Depth export adds a finer conditional replay and a pathwise clock check.
Apply the stopping/refusal rule to both. [Review calculations and planning decisions](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md)

The 250 m⁻³, 100 s host-step archive has four pairs per case. Individual-run work standard deviations are 0.115–0.151 J. The expected integrated growth work is approximately −0.0534 J. Use the actual paired work spreads and reference work contrasts below. The point estimate uses two-sided `α=0.01`, 90% power, zero allocated bias and no multiplicity correction. The conservative column uses the one-sided 90% upper variance bound for four independent Gaussian pairs, `s_upper²=3s²/χ²_(0.10,3)≈5.134s²`. This small-sample calculation is a sizing scenario. Validate the variance model and its coverage on the new preflight.

| Storage | Expected paired work, growth / damping (J) | Point pairs, growth / damping | Core-hours per case at 19–30 s/process | Upper-variance pairs, growth / damping | Upper-variance core-hours per case |
|---|---:|---:|---:|---:|---:|
| Integrated | `−6.308e−4 / −6.228e−4` | `11865 / 13109` | `125–218` | `60908 / 67297` | `643–1122` |
| Resolved | `−2.658e−3 / −2.519e−3` | `1502 / 1498` | `15.8–25.0` | `7707 / 7690` | `81.2–128.5` |

Request-to-log file timestamps give 18.5–30.3 s per one-rank process at 250 m⁻³ and 31.4–45.4 s in the refined 600 m⁻³ runs, under concurrent launches. Use 19–30 s for the 250 m⁻³ table. It counts two processes per pair. The two pilots use about 80,496 and 643,968 particle-steps per process and median times of 22.4 and 39.7 s. Fitting those two medians gives a provisional `t≈20 s + 3.07e−5 s × particle_steps` per process. Measure startup, stepping and I/O separately in the next preflight. If variance follows `1/N` and this timing model holds, 10–20× more particles would improve the variance–cost product by about 5.0–6.5× in the original layout. That estimate sets the study range. It does not qualify a higher-count deck or establish a refusal bound.

An empty 120-minute slot with eight allocated ranks could fit about 960–1515 pairs at the observed 250 m⁻³ timings. A single integrated case at the same effect and process cost needs 7.8–13.7× less paired variance even at the point estimates. One resolved case is near the empty-slot limit at the fast end and needs up to 1.57× less variance at the slow end. The conservative counts exceed the slot for either representation. Multiple required preparations, the equivalence test, the refusal bound and existing weekly work increase the budget pressure. Measure two-rank cost separately and account for any shared frozen processes and covariance in the full campaign. The 32-hour long routine covers all its scheduled work. Report **infeasible, limited by the measured quantity** until a bounded design and automatic slot are approved. [Weekly limits](../../../utility/nightly/runners.long.json) · [Machine-wide schedule](../../../utility/nightly/README.md)

### 5.3 Freeze the statistical design after §5.1

1. **Use the matched-cohort diagnosis.** Record §5.1 evidence for the actual representation, host clock and physical preparation. Keep the independently assembled matched-mesh result and the first differing native observable.
2. **Vary one source of bias at a time.** Compare an independently assembled infinite-count, matched-mesh, frozen-per-host-step solution with the continuous-time reference. Refine native pitch mesh, speed layout and host step separately at fixed physical time. At fixed density and wave seed increase the number of physical representatives per node, lowering their individual weights. Bound finite-weight feedback bias as well as paired sampling variance. If a stronger density is proposed, re-evaluate weak-wave validity, per-bin damping reserve, harmonic mixing error, reachable kinetic work and confinement for both signs. Any revision of the authorized physical deck or exchange law returns to review.
3. **Define the experiment-level refusal event.** Count a replica as refused if any required host interval cannot commit. Freeze a maximum acceptable probability `p_max` per stated population and an upper confidence level, or derive a validated conservative bound. For zero refusals among `R` independent full-window trials the exact one-sided upper limit is `1−α_i^(1/R)`; allocate `α_i` across the claimed bounds. For example, a 1% upper limit at 99% one-sided confidence for a single case needs at least 459 zero-refusal trials. This illustrates cost, and supplies no approved risk threshold. Count every attempted pair. The recommended initial scoring rule treats any unexpected refusal as a failed complete-history case and preserves the batch, its seed and the first failing bin. For that rule, assess the risk of at least one refusal over the entire scored campaign as well as the individual replica bound. Count one full window per independent replica. Matched MPI repeats and successive host steps provide no additional trials. Freeze the handling of incomplete pairs and a conservative effect bound for missing outcomes if claiming an unconditional expectation. Never replace a refused seed or score an accepted-only mean as the target.
4. **Power and equivalence.** Predeclare the work history and paired work contrast in J, cuts, nonzero effect `δ`, equivalence margins, finite-mesh/weight/reference bias allowance `b`, familywise false-decision rate and target power. Proposed starting design for review is 1% familywise and at least 90% power against each named material defect. Count a signed transfer once in the statistical budget. Its particle-work, magnetic-energy and streaming readbacks are linked by §4. They retain deterministic invariant checks. Account for covariance across cuts, bins, arms with a shared frozen realization and work-history/feedback tests. Use independent replicas as statistical units with paired keyed randomness within a comparison. For sizing a sign test, `R ≥ [(z_(1−α_i/2)+z_(1−β)) s_upper/(|δ|−b)]²` is a starting approximation with conservative pilot `s_upper` and positive denominator. Size agreement and refusal tests separately and validate simultaneous coverage and power. On scoring, each confidence interval for a native-minus-reference mean, expanded by its remaining bias bound, must lie inside its frozen margin. Require the feedback contrast interval to exclude zero in the expected direction. Treat near-zero quantities with absolute allowances.
5. **Freeze or stop.** Prefer additional representatives and demonstrated paired variance reduction before extending the physical domain. If needed, pilot a common-random-number coupling or an unbiased control variate with a separately verified expectation. Record initialization weights, design seeds, measured runtime, memory and sensitivity. Freeze fresh scoring keys, cuts, realizations, thresholds and the automatic slot. Follow the B9/B10 sequence in §1. A failed feasibility check leaves the affected feedback row `SKIP` with its quantified limit. The initial-slope and frozen-control verdicts can be reported for their admitted scope.

### 5.4 Fit the complete test within two hours

Use **120 minutes of end-to-end wall time on eight allocated MPI slots** as the planning cap for a complete scored invocation. Include build or artifact verification, reference checks, launch and initialization, both representations, their required cases and fault controls, analysis, and report writing. Deduct shared weekly work from the available allocation if B11 runs in the existing 120-minute slot. Keep the bounded nightly steps within §6's separate budget. Evaluate the full case list with measured loaded throughput and a time reserve, and register a deadline so that an overrun is visible as an incomplete campaign. The scientific thresholds in §5.3 control sample size.

The earlier directional-test estimates at 250 m⁻³ imply **15.6–27.3 hours per integrated case** at ideal eight-slot utilization. As an illustration, if the second propagation direction costs the same and each pair starts two fresh processes, all eight representation/direction/anisotropy cases need about **74–117 ideal wall hours** using the point estimates, or **379–598** with the archived upper variance estimate. Those directional tests alone need about **37–58×** better cost per estimate in that calculation. Section 5.2 and the shared-key pilot separately price the approved raw per-arm agreement requirement. At 20× more markers the pilot timing and `1/N` hypothesis predict only about **6.5×** lower variance times cost. Increasing count and amortizing startup both reduce the relative startup term. Measure the combined improvement directly. The archive bounds quantify the design problem and do not set the final sample size.

**Bounded development experiment.** The first three-count pilot provides separate growth and damping estimates. For the shared-key follow-up, run integrated growth and damping, live and frozen, on each of 32 fresh joint keys at 60 representatives. Keep density, seed energy, mesh, host step and physical duration fixed. Allow 16 disjoint joint keys at 15 representatives only if the whole second cohort fits the 30-minute cap on eight slots. Report raw-arm and paired variances, sign-odd and sign-even work, their covariance, complete keys and all refusals. Reconstruct each sign's own absolute-work uncertainty and price the complete design against the weekly cap. A narrow odd interval alone cannot establish per-arm agreement. Measure startup and stepping separately before proposing process reuse. Verify per-key state, random streams and accepted/refused outcomes against isolated starts. [Shared-key pilot and decision rule](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#23-measure-two-ways-to-reduce-cost)

**Reduce sampled noise before extending the deck.** Test a work control variate based on the independently solved frozen-coefficient transition within each native host interval. For arm `A` and interval `k`, record attempted work `Y_A,k` and predict `M_A,k=E[Y_A,k | state entering the interval]` on the actual pitch mesh in J. Condition on the committed physical state, frozen waves and carried depth. Average over future event draws under the keyed-seed ensemble. If a positive residual is already present, use its deterministic first waiting time and the link probabilities, then propagate the remaining host time with the finite-state generator. For a fresh exponential clock use the generator from the start. The difference `Y_A,k−M_A,k` has zero conditional mean under this process. Test a paired estimator that subtracts a preflight-frozen multiple of the summed innovation difference from `W_coupled−W_frozen`. Apply any approximation error in `M` to the bias allowance. Keep all attempts and count every refusal. A construction that uses attempted work on a stopped path must include the first refused interval in the innovation sum and use a predeclared rule for the incomplete work outcome. A sample restricted to successful pairs would need its own conditional expectation. Verify the zero-mean property and confidence coverage with disjoint seeds, and measure the cost of computing `M`. Keep native trajectory, ledger and spectral checks on the observed outputs. [Frozen rates and carried depth](../../util/sep_b9_legacy_exchange.cpp)

**Bound resource refusal within the same slot.** For a fixed, confined pitch graph, let `Ψ_i,j(ℓ)` be the cumulative sum of pitch spacings of bin-`j` links below state `ℓ` for particle `i`. A jump changes that bin's magnetic energy by `−w_i γ_A v_A p′_i ΔΨ_i,j/2`. This telescopes along a path even if it visits the same link repeatedly. Sum each particle's maximum reachable withdrawal from its initial node and include arithmetic error. A sufficiently positive remaining reserve excludes energy exhaustion for that fixture. For integrated storage count all accessible links in one branch. Keep other refusal modes explicit.

An independent reconstruction of the 250 m⁻³ pilot's 16-speed, edge-aligned pitch grid gives an all-path withdrawal bound of 5.02–5.27 J against the 1 J integrated seed. In resolved storage the worst bin bounds are about 20–23 times their starting bin energies. The envelope depends on the total weight at each node, independently of how many markers represent it. For that deck, develop a sharper finite-window probability bound using conditional frozen-interval work and propagate reserve and refusal risk across intervals. Otherwise count independent full-window trials in the same measured budget. [Native resource admission](../../legacy_b9_exchange.cpp) · [Independent pitch grid and host windows](b9_feedback_preflight.py)

**Acceptance of the short design.** Freeze a design only after disjoint preflight evidence shows that the complete suite fits the cap at the required uncertainty, power, bias and refusal bounds. If it cannot fit, keep the powered row `SKIP` and report the measured limit. An owner may then review a different excitation and confinement fixture, or an explicitly narrower verdict based on the deterministic kinetic reference and bounded native transaction tests. That narrower verdict leaves the finite-ensemble powered feedback claim open.

## 6. Delivery, fault tests and automation

The first implementation registers `b11-legacy-benchmark` and
`b11-native-benchmark` nightly and `sep-b11-weekly-benchmark` in the
weekly long routine. The weekly route currently runs the independent
reference refinement and the bounded integrated finite-weight preflight.
The 120-minute outer limit includes the native build. The preflight
uses fresh keys for each density-fixed representative count and records
both arms and every wave-budget refusal. The powered rows retain their
entry conditions in §5.4 and report the missing prerequisites explicitly.
The numerical reference reports sensitivities and storage differences
for review. The approved storage accuracy and power margins still
control any closure verdict.

Proposed new artifacts under `srcSEP` are `validation/physics/b11_legacy_benchmark_fixture.json`, an independent `b11_legacy_benchmark_reference.py` with explicit generate/verify modes, a versioned reference receipt, a thin native descriptor under `util/`, and `test/run_b11_legacy_benchmark.py`. Freeze full time series under an immutable campaign manifest with hashes. Reuse the native registry, CLI, wave owners and existing build routes. Review any new descriptor ID against the live catalog. Keep CV10–CV12 criteria and retired IV06 evidence scope intact.

Register each scored test group in the same change that adds its evidence. Use the automatic routes required by [srcSEP/AGENTS.md](../../AGENTS.md).

| Package and tier | Registration and execution |
|---|---|
| B11.2 source, nightly | Add `legacy_source("B11", "test-b11-legacy-benchmark", …)` to `stage_source_steps`. Gate on exact source test keys, unrounded anchors, both power quadratures, signed flux-onset convergence, structural zeros, host equilibrium, manufactured flux and reference hashes. Score wave-grid convergence in the weekly full-window comparison. Use strict and sanitizer builds for added C++ paths. |
| B11.3 linked smoke, nightly | Add a B11 entry to `stage_native_steps` after the production build. Exercise the real source, frozen Jokipii, resonant frozen, exchange-off and admitted coupled paths in a small slice. Include the manifest's expected `SKIP` rows with the precise unmet prerequisites. |
| B11.5 linked controls and powered scores, weekly | Register in `utility/nightly/runners.long.json` and its orchestrator route after the feasible slot is approved. Run the declared convergence, finite-weight, compiled fault and powered score keys in that tier. Require the complete declared invocation to fit the cap and the available weekly allocation in §5.4. |

Estimate the nightly headroom from the current `240 min` srcSEP limit, `179 min` pre-B10 estimate and about `7 min` measured B10 cost. This gives about **54 min**, or **37 min** after the existing 17-minute loaded-night allowance. These are scheduling estimates. Propose an initial planning budget of at most 10 incremental minutes for the combined bounded B11 source and native smoke steps. Measure cold startup, build, per-case runtime, memory, I/O and total loaded wall time before committing to the final split. Measure the weekly work with eight ranks available. Scored replicas run uninterrupted, MPI-only, `OMP_NUM_THREADS=1`, on one or two ranks with a fixed owner map. Eight available ranks can run eight one-rank processes or four two-rank processes at once. A coupled/frozen pair uses two such processes. Verify same-seed layout agreement across one and two ranks before pooling independent keys. [Nightly budget](../../../utility/nightly/runners.json) · [Weekly budget](../../../utility/nightly/runners.long.json)

Implement an exact-key reader, following the B10 matrix check. `reader_campaign_json` alone counts rows. Compare the full list and key set against the manifest and check each key's declared layout, seed, arm, build, fixture hash and permitted verdict. A missing, duplicate or unexpected key is `ERROR`. Verify the executable hash against the file and the source revision against the build receipt. Exercise the reader on a missing damping arm, duplicated case/seed, masked refusal and changed fixture hash. [Campaign reader](../../../tools/sep_test_orchestrator.py)

| Planted defect | Named observation |
|---|---|
| Branch reversal and **resolved-only** shifted resonant bin | Field and branch readbacks for reversal. Independently attributed per-bin work for the shifted bin. |
| Doubled represented weight or missing factor of two | Independent absolute host-time quadrature weights and the independently decoded closed-cell ledger, respectively. |
| Frozen live coefficient or incorrect clocks | Next-interval hazard from the observed pitch index and newly committed waves. Deterministic coefficient arithmetic for the missing clocks. |
| Crossed resonance-gap wall or omitted host Jacobian | Connected-side counts and gap occupancy for the wall. For the Jacobian, independently compare every initialized native weight to its `H=F/a` quadrature weight with an arithmetic allowance capable of resolving the order-`1e−6` effect. |
| Replayed request after restart | B10 owns this fault and its live-state comparison for the stationary restart contract. B11's scored replicas are uninterrupted. If a restarted B11 arm is approved later, reuse the B10 lost-consumed-marker and replay faults on the admitted layout and require restored-cut and continued-trajectory comparisons. |

Proposed interfaces follow the native runners.

```sh
make -C srcSEP test-b11-legacy-benchmark
python3 -B srcSEP/test/run_b11_legacy_benchmark.py --amps ./amps \
  --manifest frozen-b11.json --suite smoke --ranks 1 2 \
  --build-revision "$(git rev-parse HEAD)" --jobs 4 --timeout-s 420 \
  --output-dir test_output/srcSEP/b11-smoke
```

Use `--suite controls` with the frozen weekly preflight arguments. The
planned `--suite feedback` requires the approved statistical freeze in
§5.4. Preserve B6–B10, schema-5/native restart and CV06–CV12 regressions
on the combined revision. Record compiler, executable and source hashes,
effective configuration, MPI and worker layout, role, seed, SI
observations, refusal, reference precision, wall time and the first
detecting assertion.

## 7. Exit record and review decisions

Publish an exit record for each representation. Every cell below names a mandatory row for that representation, and each scored row records its frozen criterion, measured value, uncertainty, verdict and evidence path. Use `PASS` for a met criterion, `FAIL` for a measured violation, `ERROR` for invalid execution or evidence, and `SKIP` with the missing prerequisite or approved execution slot. A required `SKIP` leaves that representation open.

| Mandatory row | Integrated storage | Resolved storage |
|---|---|---|
| Predecessors and scope | Signed B6 and accepted B7/B8/B9/B10 records for this representation | Same requirements for resolved storage |
| Initial slope and null | Signed absolute branch growth/damping and deterministic zero source | Signed branch and supported bin slopes, bin 28 sign and zero-source masks |
| Branch asymmetry and line reversal | Active/inactive branch checks and both mirror and line-reversal comparisons from §4 | Same comparisons for branch totals and registered bins |
| Full shell and confinement | Absolute host density, streaming and kinetic energy including the gap population, with face clearance | Same physical account and the resonant bin mask |
| Ordinary Jokipii | Branch-total coefficient, declared amplitude/edge controls, pitch statistics and per-path kinetic invariance | Same branch-total control on a spectrum with verified total readback |
| Resonant frozen and exchange-off | Independent holding work, relaxation and exact exchange-off invariants | Same checks plus fixed per-bin wave energies |
| Coupled absolute history and ledger | One signed particle work history with branch-energy, exact per-particle kinematic and ledger checks | Same work score and pathwise checks, plus selected bin redistributions and independent bin payments |
| Feedback and refusal | Powered equivalence and contrast plus a full-window refusal bound for each required preparation | Same criteria plus per-bin resource reserve |
| Numerical accuracy and spectral discrimination | Time/pitch/speed and particle-weight accuracy, harmonic error and fixed-shape projection | Same accuracy checks plus spectral quadrature, bin attribution and fixed-total rearrangement |
| Storage modeling error | Integrated minus converged fine-grid result, beside native minus integrated reference, with the approved accuracy or limited scope | 128-bin minus converged fine-grid result, beside native minus 128-bin reference, with the approved accuracy or limited scope |
| B7 cascade handoff | Signed physical disposition for immediate dissipation and the single-direction check below | Signed physical disposition for grid-dependent transfer, terminal loss and the single-direction check below |
| Automation and sign-off | Registered passing evidence, committed revision, owner name and dated integrated verdict | Registered passing evidence, committed revision, owner name and dated resolved verdict |

**Cascade handoff.** The signed B6 shell benchmark starts with cascade off. B11 still owns B7's cascade physics question. In a homogeneous ideal incompressible plasma with one nonzero Elsässer field, the nonlinear interaction `(z∓·∇)z±` vanishes. Use that zero-transfer reference in a separate cascade-only applicability check with forcing, linear loss, reflection and particle coupling disabled. Compare the integrated immediate loss and resolved transfer toward a terminal sink for the same seeded physical support and time. Report energy remaining, dissipated energy and the resolved transfer's dependence on bin count or seed index. B7's operator receipts explain each retained behavior. A detected unidirectional cascade is a physical discrepancy for this homogeneous domain. Recommend that the owner approve a cascade-off B11 verdict with that discrepancy and domain recorded. If cascade-enabled physical qualification is required for B11 exit, freeze a separate sourced benchmark with counterpropagating fields and a grid-dependent error analysis before evaluating it. Record which disposition the owner approves. [B7 cascade handoff](B7_LEGACY_WAVE_TRANSPORT_PLAN.md#5-reflection-and-cascade-coverage) · [Howes and Nielson, incompressible Elsässer equations](https://arxiv.org/abs/1306.1455)

**Decisions for owner review.** The ownership, limited cascade disposition and B7/B8 acceptance decisions are recorded in §1. Before opening scored data approve the deck and confinement, harmonic and statistical allowances, storage modeling-error limits and any limited scope, physical equivalence margins, `p_max`, sample size, fresh seeds and measured weekly slot. Record signature, date, committed revision, representations, scope and receipt paths. Changes to the signed physical deck need a versioned decision and fresh scoring keys.

B12 receives the supported observables, branch convention, spectral support and bin mapping, the cascade disposition, uncertainty budgets and both independent verdicts. An observational claim requires the separately specified dataset and observation operator. [External validation requirements](../EXTERNAL_VALIDATION_REQUIREMENTS.md)
