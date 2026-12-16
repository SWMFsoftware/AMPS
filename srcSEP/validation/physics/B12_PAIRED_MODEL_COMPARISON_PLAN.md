# B12 implementation plan — paired comparison of the two self-excited turbulence models

The [10 December native comparison proposal](B12_NATIVE_COMPARISON_PROPOSAL.md) updates the entry evidence after scoped B9 closure and sets out the common deck, proposed margins, native development and two sign-off decisions for review. Sections 2–4 below give the physical derivation and section 7 records the existing reference implementation.

**Proposed for review, revised 2026-12-03.** Source inventory at AMPS `c18cb63252b3a569131ea04c25ca290dc538db61`. B12 asks whether two independently qualified native models predict the same observables, to a stated physical accuracy, for the same proton population and wave field. Issue **two paired verdicts**. Compare the four-spectrum model first with wave-number-resolved legacy storage, then with integrated legacy storage. The resolved comparison can locate a sign or bin error that a branch total can hide. The order, fixture and interpretation below are recommendations for the owner's §6.4 decision. Both paired verdicts are currently **SKIP**. [Roadmap §§6.4–6.5](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#64-paired-comparison-contract)

## 1. Entry gates and ownership

| Evidence needed | What exists at the inventory revision | What unlocks a scored row |
|---|---|---|
| Four-spectrum native exchange | The native owner initializes four magnetic-energy arrays. RC supplies fixed-wave coefficients and the finite-wave work has controlled kernels. The live production closure guard rejects requested exchange/local evolution. A6.1 has upstream-provider evidence. | Signed A4–A6 dependency evidence and the applicable native WAVE_EVOLUTION step 6, CP05 and post-A6 growth/localization/feedback evidence for the observable. Record the exact owner, host path, domain and committed receipts. A stationary specialization of the native transaction also needs admission. |
| Resolved two-wave model | B6 is signed. On 2026-12-04 the owner accepted B7 stationary operator verification and the B8 certified linear-pitch source for both representations. B9's controlled implementation is signed. B10 restart is implemented. B11 has reference and linked development results. | Signed resolved B11 §7 disposition covering the operator, spectrum, controls, window, uncertainty and refusals. Include its B7/B8 acceptance, B9 feedback/refusal and B10 closure dispositions. |
| Integrated two-wave model | Same milestone history, with a fixed spectral shape and a separate B11 reference. | Independently signed integrated B11 disposition for the quantities scored. Its scope can differ from the resolved verdict. |
| Common physical domain | B11 uses stationary plasma. Its fixtures supply neither ion temperature `T_i` nor electron temperature `T_e`. The first A6 background is a moving Stage 12 material tube. The weak-Alfvén domain limits are unselected. | Obtain owner-approved `T_i`, `T_e`, composition and quantitative wave-domain limits, or an explicit cold-plasma contract with a qualified native admission rule. Record the applicable stationary operator, clock and coverage on both sides. Until the thermal inputs and limits are approved, report A's common-deck native rows as `SKIP` with those missing inputs named. |

For each observable, the runner resolves a versioned prerequisite manifest to the signed gate, representation, domain, layout, hash and evidence path. An explicitly open gate gives a named SKIP. A record declared present with a wrong hash, missing artifact, or wrong scope is an evidence ERROR. Refresh the inventory before the freeze. A source or owner-readback PASS can stand on its own while the native comparison is skipped. Keep the independent Track A production and B11 physical verdicts visible next to each pair. [A6 plan](A6_NATIVE_TRANSACTION_PLAN.md) · [B11 entry and exit](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#7-exit-record-and-review-decisions) · [Current evidence](../../STATUS.md) · [Physical-domain study](../studies/weak_alfven_domain.json)

Use one AMPS build and one fresh process per model, arm, preparation, layout and replica. On A, read the published four-array owner through the native adapter. On B, read the active integrated pair or resolved bin arrays after the real host step. Inventory the exact effective selectors, FTE-Dmumu callback, coefficient source, reduction, commit and next-interval readback. B8's externally maintained certified source and B9's opt-in resonant exchange are distinct paths in the linked legacy workflow. Label which B11-qualified path ran. The historical Kolmogorov manager, ordinary Jokipii scattering, and the retired scalar IV06 have different source or exchange laws. A requirement to score the ordinary historical production selector needs its own signed physical verdict. [Native A owner](../../polarized_wave_native_adapter.cpp) · [A capability and collision law](../../util/sep_resonant_collision.cpp) · [Legacy source selector](../../legacy_b8_source.h) · [Native wave dispatch](../../turbulence_production_adapter.cpp) · [Mover dispatch](../../focused_transport_dmumu.cpp)

## 2. First common experiment to submit for approval

Use the B11 stationary, homogeneous, straight-tube proton shell, with FTE-Dmumu, one active wave branch, fixed volume and no background work. On both paths verify effective zero injection, shock, focusing, adiabatic work, reflection, cascade and net transport in the measurement interval. Certify wave-flux isolation **through every cut**, including after localized exchange has changed the waves. Uniform initial data alone only establish the initial flux balance. Score local exchange with transport disabled through an admitted configuration or with an independently proved equivalent flux history. Retain signed flux, reservoir and holding-work readbacks even where their expected values are zero. Developing this stationary A capability is a Track A handoff if unavailable. The Stage 12 A6 qualification retains its approved background.

| Quantity | Proposed common input and required readback |
|---|---|
| Background and clocks | Plasma-rest host time in seconds, positive host wavenumber in rad/m, magnetic field magnitude 5 nT, proton number density `4.792267349250855e6 m⁻³`, volume `10¹⁵ m³`. Use B6's physical proton mass `1.67262192369e−27 kg`, charge `1.602176565e−19 C`, `μ₀=1.256637062e−6 H/m` and `c=299792458 m/s`. Derive and read back `ρ=n m_p` and `v_A=B/√(μ₀ρ)=49.819075 km/s`. Compare the actual mass density on both native paths. |
| Thermal state and wave-domain limits | Owner inputs are `T_i` and `T_e` in K, thermal distribution and plasma composition, and the maximum allowed `δB/B`, `kρ_i,th`, `v_A/c`, `k d_i` and `ω/Ω_i` for the claimed accuracy. Freeze the thermal-speed convention, derive the thermal ion gyroradius `ρ_i,th`, ion inertial length `d_i` and ion cyclotron frequency `Ω_i`, and compare the native readbacks using A's actual upper grid edge. A cold-plasma declaration is an owner choice and needs its own qualified admission since the current explicit-limits guard requires a positive thermal gyroradius. The fixture remains thermally unspecified until this decision is recorded. |
| Magnetic seed | 1 J magnetic in the active branch. Freeze the continuous initial energy density in wavenumber proportional to `S(k)=[1+(10⁷ m × k)²]^(−5/6)` on `[2e−8,8e−7] m⁻¹` and zero elsewhere. Project by integrating in `dk`. Split each A bin equally between its two helicities **at initialization**. Verify all raw arrays and the initially empty branch after the last initialization/boundary writer. The nominal rms fluctuation ratio is `√(2μ₀ E_B/V)/B≈0.01003`. |
| Population | Freeze the full B11 shell `F∝exp[−1/(1−x²)](1+εμ_σ)` for `abs(x)<1`, zero outside, with `x=(v′−2e6)/(2e5)` for speed in m/s and `μ_σ=σp′_B/p′`. Separate physical preparations for `σ=±1` and `ε=±0.2`, plus `ε=0` in the selected wave frame. At equal host time use `a=dt′particle/dt=1/[γ_A(1+v_A v′μ_σ/c²)]` and host density `H=F/a` in the primed velocity volume. Freeze normalization, quadrature, positions, counts and IDs. Read back momentum, weight, field streaming and nonresonant population per arm. |
| Geometry and cuts | Use the same identified interior segment in a stationary line. For the B11 candidate length `2e10 m` and a central start, the maximum parallel speed is `2.24982e6 m/s`. At 2400 s the minimum particle clearance is about `4.60e9 m`. Recompute from the full native support, initial positions and whole-path speed bound. Restrict scored cuts to common committed host times. |
| Windows | Use B11's `1 m⁻³` base density for onset and null checks. Its 0.5 s externally driven exposure can anchor the B-side slope. Derive the A coupled generator's weak initial power for the same preparation. For feedback, `250 m⁻³` and `2400 s` are sizing candidates only. Freeze independent bounds on bin reserve, refusal probability, discretization, signal and detectable effect for both models before scoring. |

Maintain the same represented physical distribution when the native pitch meshes differ. Use identical physical nodes and counts if both owners admit them. Otherwise integrate the same continuous shell over each native quadrature, retain both actual initial cohorts, and quantify the resulting onset and history differences independently. For an exact control retain gap particles or a separately verified immobile-in-pitch, streaming-in-space contribution included in all absolute moments. In the collision-only closed deck each path satisfies `ΔK=σ v_A Δp_B`; a fixed-plasma-momentum pitch kick would erase the work. [B11 physical deck and host-time equations](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#2-physical-deck-and-quantities-to-freeze) · [B11 numerical fixture](b11_legacy_benchmark_fixture.json) · [Signed B6 physical contract](B6_LEGACY_TWO_WAVE_CONTRACT.md)

## 3. Map what the two models actually store

**Signs and harmonics.** Take `σ=+1` along the magnetic field and `b=sign(B·t_line)`. Then `p_B=b p_line`, A's wave pitch is `ζ=p′_B/p′=σμ_σ`, and `k_res=γ_A |q| B/(p′ |ζ|)`. For a positive proton, A selects Right for `ζ>0` and Left for `ζ<0`. B11's harmonic root obeys `μ_σ=−η Ω/(γ′v′k′)`, `k′=k/γ_A`. The roots give the following table for either line orientation.

| Propagation `σ` | Sign of `μ_σ` | B11 harmonic `η` | A helicity |
|---:|---:|---:|---|
| +1 | + | −1 | Right |
| +1 | − | +1 | Left |
| −1 | + | −1 | Left |
| −1 | − | +1 | Right |

Require the native sign-table check for both line orientations on interior resonances, shared and outer band edges, and a particle inside the gap. Use exact edges when representable and independently bracket adjacent states. Score the selected helicity, bin and coefficient where active, and zero coefficient and no debit in the gap. In a separate controlled Track A fixture, give the two helicities unequal positive energies in each probed bin, for example a 1:3 ratio at fixed branch total. At fixed pitch, a swapped selection changes the coefficient by a factor of 3 or 1/3. Require an independent readback of the event's debit owner as well. The nearly symmetric B11 shell can hide this defect in summed energies. Reversing only the line tangent preserves field-frame observables. Mirror preparations reverse field streaming. [RC particle coordinates and arrays](../../util/sep_resonant_collision.h) · [Legacy harmonic convention](B6_LEGACY_TWO_WAVE_CONTRACT.md)

**Support is a native admission test.** Legacy uses 128 log-spaced centers from `10⁻⁸` to `10⁻² m⁻¹` with full-width end cells. The physical lower cut lies inside bin 6, whose edges are about `1.81904e−8, 2.02809e−8`; the upper cut lies inside bin 40, with edges `7.34754e−7, 8.19192e−7` (zero-based). The B9 resolved closure uses `S(k)` normalized over each clipped interval. A's RC reads one constant magnetic variance per **linear** wavenumber in each entire bin, `P_h=2μ₀ E^A_{σh,i}/(V Δk_i)`. Giving A the legacy edges and the clipped energies would allow scattering beyond the intended support.

For the first deck propose an A grid with **outer edges at the physical cutoffs**, and the unmodified native 128-center legacy grid. For `N_A=128`, choose `d=ln(k_hi/k_lo)/N_A`, first and last A centers `k_lo exp(d/2)` and `k_hi exp(−d/2)` (about `2.0290280e−8` and `7.8855491e−7 m⁻¹`). Read both edge vectors back. Check grid-generation rounding, exact edge ownership and adjacent representable points, then certify induced support/energy error before scoring. A's current native initializer prescribes a Kolmogorov shape. Require a qualified initialization route accepting the exact slab bin integrals with provenance, or record the missing capability. Include both the thermal parameters and the **outer grid edge actually used by A's domain guard** in admission. Never repair an unsupported seed or grid inside the scorer. [Legacy clipped bands](../../util/sep_b8_legacy_rates.cpp) · [Polarized grid and owner](../../util/sep_polarized_wave_state.h) · [A initializer](../../polarized_wave_native_adapter.cpp)

**Conservative comparison in joules.** Report on the clipped legacy bins `C_j`. For a native A bin `I_i`, use

```text
M_ji = length(C_j ∩ I_i) / length(I_i)                  (length measured in k)
A_σj = Σ_i M_ji (E^A_{σL,i} + E^A_{σR,i})              [magnetic J]
B_σj = E^B_{σ,j}                                        [resolved magnetic J]
A_σ  = Σ_j A_σj                                         [magnetic J on common support]
B_σ  = E^B_σ                                            [integrated magnetic J on that support]
```

Use the last equality only with certified full support. On a diagnostic partial band, integrated storage can supply only a labeled **projection** `E^B_σ ∫_band S dk / ∫_support S dk`. No integrated result can establish a bin-local transfer. If another reporting grid cuts a B resolved bin, use overlap integrals of its admitted within-bin shape. Check nonnegative coefficients, exact empty intersections, column sums with an explicit outside-support account and conservation of the source total under an operand-based rounding bound. Use a disjoint partition with a documented terminal-edge rule. For individual event work use the actual resonance partition where available. Smearing stored joules across a bin describes the owner's spectrum at a cut and gives a different observable from the location of an event. Report the projection error at time zero even for exact input bin integrals. [A magnetic normalization](../../TURBULENCE_MODEL.md) · [B9 within-bin coefficient](../../util/sep_b9_legacy_exchange.cpp)

**Sizing check for the proposed grids.** Integrating the 1 J slab onto each grid and mapping A onto the clipped legacy grid conserves the input A total within `2e−15 J` in binary64. The largest absolute initial bin difference (A minus direct legacy) is `−3.11840e−5 J` in bin 27, or `−0.08241%` of that bin. The largest relative difference on positive legacy energies is `+0.099923%` in bin 39, or `+1.91452e−5 J`. Composite Simpson integration in `x=10⁷ m × k` with 128 and 256 panels per clipped interval reproduces these figures. Compare against the predicted per-bin reconstruction at time zero. Recompute it from the frozen grid values in B12.2 before setting absolute and relative residual allowances.

## 4. Independent expectations and the paired score

Use a pointwise normalization check before integrating the initial powers. Write `P_h(k)` for one helicity's real magnetic variance density in T² m. At a smooth interior resonance the A contract gives `J_A D_A=(π/2)q² P_h(k_res)(1−ζ²)/abs(ζ)`, where `J_A=γ_A E_plasma p′/c²`. In the B11 notation the total (magnetic plus kinetic) wave energy density of that harmonic per unit host wavenumber is `W_h(k)=P_h(k)/μ₀`. Insert `k′=k/γ_A`, `W′_h=W_h/γ_A`, `ρ v_A²=B²/μ₀` and `a=E′/E_plasma` into B11's `aD′`. It reduces to the same host-time diffusion coefficient for the same pointwise power; changing between `ζ` and `μ_σ` reverses a coordinate for one branch and leaves a squared increment invariant. Test this identity on both pitch signs using a prescribed local power. Then compute each native representation's actual projected-power prediction. The first check can expose a factor of two or a clock error independently of the shell, binning and finite-particle noise. [A fixed-wave coefficient](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) · [B11 host-time weak form](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#3-independent-kinetic-reference)

### 4.1 Initial power

Use the independent A phase-population equations with independently evolving helicities and the B11 fixed-shape or 128-bin kinetic equations. Compare their initial diffusion and weak power on the same physical nodes, signs, band and host time. A uses the fixed-wave partial drift at fixed spectrum and subsequently updates shared finite resources. B9 freezes the wave coefficients over a host interval. Verify the B6 initial signed magnitude near `5.50296e−8 s⁻¹` at base density for the legacy preparation, including its norm and energy-versus-amplitude convention. The B11 storage references share the same continuous initial shape and therefore the same initial power. At the proposed finite A grid, piecewise-constant power changes the weak integral slightly. A sizing quadrature for the 1 J, 1 m⁻³ growth case gives approximately `5.50355e−8 J/s` on A's grid and `5.50296e−8 J/s` for the continuous legacy seed, a difference of about `+5.84e−12 J/s` (0.0106%). Damping reverses the sign. Recompute each expected initial power on the frozen grids and the actual native cohorts. Score the generator deterministically, in J/s. A finite stochastic first increment alone cannot resolve a weak slope. [A continuum and finite-energy law](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) · [B11 kinetic reference](b11_legacy_benchmark_reference.py)

For the coefficient check, call RC's `EvaluateResonance` and B9's
`RateTable` using the same field-relative branches, pitches and local
`P_h`. A has flat power inside its bin. Choose each legacy branch
energy to match the same per-helicity power at the link midpoint
while retaining B9's native slab shape. Compute
`D_A=(1−ζ²)ν/(2Γ_A²)` from the frequency, and recover B's midpoint
host diffusion from each endpoint rate using the link and dual widths
and the local time dilation. Compare both kernels against the §4
closed form to `1e−12` relative. Compile independent mutations in the
actual frequency and B9 link coefficients to exercise the factor two
and wave clock. The RC check takes field-aligned momentum directly.
Native conversion of a reversed line remains a linked acceptance item.

Use three distinct quantities for A's onset. The weak integral is
its continuum target. The cell-centred expectation integrates the
initial phase density over the actual pitch cells and reconstructs
the flux through each pair of neighbouring centres with conductance
`1/∫(JD)⁻¹ dζ`. The compiled RC generator supplies the discrete
readback for comparison with that expectation. A resonance wall
prevents flux across the gap, and the cell-centred moment excludes
the half-cell paths next to the wall. Report the cell-to-continuum
deficit at every refinement level. A native onset claim needs its
own actual generator, discrete expectation and continuum error
budget. Refer any change to wall treatment to the Track A owner.

Use full paired histories for the early **resolved** reference comparison. On the
finest common pitch mesh the initial power difference alone predicts
`+6.2e−8 J` at 50 s in the growth case. The same mesh's finite-time
history gives about `−7.4e−8 J` as the pitch profiles relax across the
differing wavenumber edges.

### 4.2 Histories and energy

Freeze an exchange-off arm, a resonant frozen-wave arm that continues to scatter with its initial wave coefficient, and a fully coupled arm for each model. Record magnetic branch totals, resolved bins, independently decoded particle work `W=Σ_i w_i [K_i(t)−K_i(0)]` in J and initial absolute field streaming `Σ_i w_i v_{B,i}/V` in m⁻² s⁻¹. Decode kinetic energy stably as `K=p²c²/(E+mc²)`. Require `W+2ΣΔE_B−Q_ext=0` with `Q_ext` signed total joules entering the scored system. Closed and off arms require zero external terms. Audit every frozen-wave holding term against decoded work and its independent evolution. Keep the per-particle invariant and gap counts. Finite changes of streaming and wave energy that measure the same work are consistency checks. Define the feedback contrast `Q=W_live(T)−W_frozen(T)` in J.

### 4.3 Predicted differences and scope of the first verdict

For each predeclared observable, cut and pairing, apply the observation map of §3 to the native results and the two references. Tabulate `D_ref=Q_A,ref−Q_B,ref`, `D_native=Q_A,native−Q_B,native`, their difference, and each model's own native-minus-reference residual. Quantify A's independent helicities and flat within-bin variance, B's equal harmonics and fixed or within-bin shape, and the finite-marker and time-batching effects. Refine pitch, speed, time and marker count independently. Repeat grid comparisons on a common pitch mesh including the finest cuts at a window where feedback changes the spectrum.

**The feedback contrast differs from its first nonzero term.** Let `E_i(0)` be the initial magnetic joules of an independently evolved bin or harmonic, `E₀=Σ_i E_i(0)`, and `g_i` its initial fractional magnetic-energy rate in host s⁻¹. Define the energy-weighted mean `g=Σ_i E_i(0)g_i/E₀` and second-moment ratio `R=Σ_i E_i(0)g_i²/(E₀g²)` for a nonzero mean. The live and frozen arms start with identical particle generators, so the initial change in their distributions cancels from the difference in work rates. Only the live waves gain the initial change `E_i(0)g_i t`. Using the fixed-population linearity in wave energy and `dW/dt=−2Σ_i E_i g_i` for the resonant work gives

```text
Q(t) = W_live(t) − W_frozen(t)
     = −t² Σ_i E_i(0)g_i² + o(t²) = −R g² E₀ t² + o(t²).
```

Integrated storage evolves one energy and has `R=1`. Independent onset quadrature gives `R=3.78805` on the proposed A grid and `R=3.77512` on the legacy resolved grid. Retaining the small difference in `g` gives an A-to-integrated magnitude ratio of `3.78885` as `t→0⁺`. Both growth and damping give a negative leading term. The ratio applies to the continuous-time reference. B9's within-step coefficient freeze makes its first live and frozen generators identical through that batch. In a native onset comparison refine the host step at matched physical cuts and record this delay separately. Exclude the integrated feedback contrast from the physical-equivalence score at every cut. [Onset sizing receipt](b12_paired_sizing_receipt.json) · [B11 weak form](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#3-independent-kinetic-reference)

**Early branch-total and work cuts.** The feedback contribution to the live branch-energy difference is `−(Q_A−Q_B)/2`. With a common leading rate it is about `(R−1)g²E₀t²/2`, or `1.39 |g| t` of the leading branch change `|g|E₀t`. Signed particle work has twice the energy gap in magnitude and the same fractional gap. The following estimates use the actual per-grid onset moments at `250 m⁻³` and `E₀=1 J`. They give the feedback contribution to the branch-energy gap.

| Cut (s) | Predicted contribution (J) | Fraction of the leading branch-energy change |
|---:|---:|---:|
| 50 | `6.60e−7` | 0.096% |
| 100 | `2.64e−6` | 0.192% |
| 400 | `4.22e−5` | 0.767% |

For an approved fractional margin `f` on the **branch-energy change**, use `t ≤ f/(1.39 |g|)` as an initial ceiling. An illustrative 1% margin allows about 520 s at `|g|≈1.376e−5 s⁻¹`. The ceiling sizes the feedback term. For the actual cut, account for the unequal projected onset rates in §4.1, any different frozen-arm relaxation, higher-order evolution and measurement uncertainty. Use the part of the margin left for feedback, and check both signs against the full independent histories before freezing cuts or scoring. In the closed cell score branch energy or particle work as one independent observable. [Onset sizing receipt](b12_paired_sizing_receipt.json)

**Full-window sizing.** B11's equal-harmonic fine reference is a proxy for sizing the difference between the models. A's proposed log spacing `0.02882` is close to the `0.02720` spacing of B11's 512-bin refinement. The two have different edges and within-bin power laws. B12.2 must recompute `g_i`, `R` and the reference histories on the frozen A grid with its own harmonic evolution. Extrapolate `−Q/t²` to zero using the constant, `√t` and `t` terms on two short cut ranges and at two solver tolerances. Compare the intercepts against the independent quadrature value and include their spread. At the full window require the paired gap to exceed its change under common pitch refinement. The following values use the B11 common-pitch-mesh receipt at `250 m⁻³` and `2400 s`.

| Legacy pairing | Legacy contrast `Q_B`, growth / damping (J) | B11 512-bin minus legacy contrast, growth / damping (J) | Proposed first-deck verdict |
|---|---:|---:|---|
| Integrated | `−6.31492e−4 / −6.23476e−4` | `−2.04822e−3 / −1.91308e−3` | Score deterministic initial weak power. Report early independent branch-energy or work differences and native pathwise ledgers. Sampled 1% early equivalence is a prelaunch SKIP under the weekly design. Report the feedback contrast as a predicted closure discrepancy from onset. At 2400 s the proxy's total contrast magnitude is 4.24 / 4.07 times the integrated contrast, an excess of 3.24 / 3.07 times the integrated magnitude. |
| Wave-number-resolved | `−2.66183e−3 / −2.52172e−3` | `−1.78871e−5 / −1.48313e−5` | Score bounded onset and resolved localization controls. Report achieved feedback precision only on this design. The estimated gap is 35 / 42 times smaller than the integrated contrast that the B11 pilot sized at roughly 2.4 hours per preparation. |

The fine reference gives `Q=−2.67972e−3 J` for growth and `−2.53655e−3 J` for damping. The positive differences in the B11 archive use legacy minus fine. The B12 table uses A minus B. [B12 sizing receipt with B11 source hashes](b12_paired_sizing_receipt.json) · [B11 refinement procedure](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#31-distinguish-implementation-error-from-storage-modeling-error)

### 4.4 Acceptance margins and inherited bias

For each scored observable let `b_num` bound the combined numerical and reference error, rebinning uncertainty and finite-weight bias in its own units. Against a preapproved margin `m_impl`, require the simultaneous confidence interval of `D_native−D_ref`, expanded by `±b_num`, to lie inside `[−m_impl,+m_impl]`. For observables selected for physical equivalence, compare the raw physical difference and its uncertainty with the approved margin `m_phys`. Record both outcomes. For a scored equivalence interval that touches or crosses a margin boundary, record FAIL with decision `inconclusive` and leave the scientific claim open. Record a wholly exterior interval as FAIL with decision `material-difference`. Insufficient precision forecast before launch gives SKIP.

Carry these two unresolved B11 diagnostics into the bias budget.

- **Legacy mesh and host batching.** At 250 m⁻³ the integrated growth contrast shifts from `−6.31492e−4 J` in the continuous calculation to `−6.06975e−4 J` on the 100 s matched-native-mesh calculation, a 3.88% change. Damping shifts from `−6.23476e−4` to `−5.99968e−4 J` (3.77%). The comparison changes speed and pitch discretization as well as host stepping. Isolate the batching term by refining the host step at fixed mesh and establish the spatially homogeneous pitch/speed errors separately.
- **Finite marker weight and arm means.** At 60 representatives the four growth pairs give coupled and frozen arm offsets of `+0.01771 J` and `+0.01672 J` from their matched references, or 5.02 and 4.35 estimated standard errors. The Holm-adjusted probabilities are 0.182 and 0.246 over the tested arm family. The data leave a bias unresolved. Carry the offsets into sizing as an open diagnostic and bound the contrast bias by varying representative count at fixed physical density, mesh and host step. Preserve covariance between arms and account for refusals.

Publish the verified components of `b_num` per representation, along with any unresolved contribution. An unresolved component that could consume the available margin leaves that score SKIP. [Matched-mesh and pilot arm statistics extract](b12_paired_sizing_receipt.json) · [B11 bias design](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#53-freeze-the-statistical-design-after-51)

### 4.5 Power and cost

Specify the family of primary tests, false-positive budget, target power, near-zero absolute margins and maximum refusal probability before scoring. Use independent replica blocks with a common physical preparation within each block. With independent model draws on a fixed cohort, the two model-level contrast variances add. Each estimate includes covariance between its live and frozen arms. Include covariance between pairings when reusing an A arm, and any cross-model covariance when introducing a random shared cohort. Demonstrate variance reduction on disjoint sizing keys before budgeting for it. Account for censoring with a predeclared whole-window refusal criterion and a bound on selection bias. Retain failed and refused replicas. Use a conservative upper variance estimate and a fresh-key power calculation. A design whose uncertainty or time exceeds its budget is SKIP before launch.

## 5. Implementation packages and tests

The names below are proposed manifest keys. Allocate native descriptor IDs against the live registry in the implementation change. Preserve CV10–CV12 and retired IV06.

| Package | Implement and test | Acceptance evidence |
|---|---|---|
| B12.1 — capability inventory and manifest | Add a versioned contract beside this plan. Enumerate representation, operator, branch, anisotropy, tangent, arm, cell, cuts, rank layout and replica. Put separate input, reference, budget and predecessor hashes in the contract. | Exact-key reader rejects a duplicated sign, missing arm, wrong frame/unit, stale artifact, mismatched time or different owner. Known unavailable cases report the named prerequisite. |
| B12.2 — source reference and comparator | Implement conservative overlap, harmonic conversion and SI ledgers independently of the production routines. Test equal grids, nested and staggered grids, unequal widths, clipped endpoints, zero support and a single narrow energized bin. Splitting 6 J in a constant-per-`dk` bin `[2,5]` at 3 gives 2 and 4 J. Recompute `R` and the paired time histories on the frozen grids. Check the quadratic feedback coefficient and the proposed early energy/work cuts against §4. | Exact rational or high-precision answers, observed refinement and per-observable bounds. Controls using a log-width fraction, averaging L/R, swapping L/R selection on the unequal-helicity fixture, switching branch, shifting a bin and treating the integrated projection as a measured bin must each fail a named assertion. Register the source target at delivery. |
| B12.3 — linked preparation and readbacks | Use the normal host entries, a read-only observer and one unique owner per cell/particle. Preserve raw arrays at each cut, exact owner IDs, field, volume, count, momentum, seed/clock, signed external terms and reason for any refusal. If both B comparisons use the same A run, retain its immutable artifact and covariance. | Require the §3 sign table to pass at interior resonances, edges and the gap, with unequal L/R power on the active probes. On one and two MPI ranks with one thread require layout agreement within each model, before/after readbacks, correct branch under line reversal, zero inactive power and no duplicate owners. Missing thermal/domain inputs, stationary A admission or slab initialization blocks the corresponding native row. |
| B12.4 — bounded paired controls | Both signs of propagation and anisotropy at nominal orientation, each on its own population. At the reversed orientation repeat each preparation on a bounded slice. Run the isotropic-in-wave-frame null and off/frozen controls. Compare onset, active/inactive branch, bin masks and independently decoded energy. | Deterministic null has zero expected initial power. For A, resolved B and integrated B, compare the frozen-wave null at both committed cuts with each model’s independently keyed replay. Require path identity, carried clock and signed work and holding energy within operand-based bounds. Register direction/debit and clock-carry faults. Each path may carry nonzero work. The off arm streams with zero exchange. The frozen arm retains a measurable scattering signal. A selected transfer into the wrong resolved bin fails even when total J closes. |
| B12.5 — weekly histories and fault builds | Run the bounded controls and compiled defects that swap A's L/R selection, switch propagation, shift a resolved debit, duplicate marker weight or omit the magnetic factor two. For the L/R defect, plant the swap in the actual coefficient selection and require the unequal-helicity probe to detect it. Check the debit owner independently on the unmodified build. Use B10's consumed-request replay evidence for its qualified restart scope. Any scored restarted A or B arm requires a qualified replay control. Launch a powered history for `σ=±1, ε=±0.2, b=+1` only once its resource and bias gates pass. | Give the unmodified result, first named assertion that detects each compiled defect, and feedback status from §6. A feasible powered claim also requires the frozen contrast and refusal bounds. |
| B12.6 — reproduce and adjudicate | Rebuild from the same committed source and configuration as the archived evidence. Run affected A, B6–B11, CV and orchestrator regressions on the combined tree. Archive per-model and paired receipts. | Complete case list and provenance, regressions, recorded failures/skips and two separate owner-signed verdicts specifying physical domain and accuracy. |

## 6. Automation, budget and closure record

Proposed implementation files are a `b12_paired_model_fixture.json` and an independent reference under `validation/physics/`, a comparator and runner under `srcSEP/test/`, and thin read-only native observers where the existing exports lack a field. Reuse the exact-key and build-identity pattern in the B11 runner. Register `make -C srcSEP test-b12-paired-models` in the source suite, an admitted one/two-rank smoke step in `stage_native_steps`, and the measured long suite in the weekly routine. Add reader tests for swapped reports, missing/duplicate rows, invalid hashes, expired budget, a hidden refusal and a completed A arm with an absent B arm. Register tests when implemented with their required keys and permitted outcomes. These commands and registrations are deliverables of B12. [B11 reader contract](../../test/b11_benchmark_contract.py) · [Orchestrator](../../../tools/sep_test_orchestrator.py) · [Weekly catalog](../../../utility/nightly/runners.long.json)

The proposed native runner takes `--amps`, `--manifest`, `--suite smoke|weekly`, `--ranks`, `--build-revision`, `--jobs`, `--timeout-s` and `--output-dir`. Exercise `amps_time_step()` through the supported dispatch on each side. Confirm a second host step reads the last committed owner generation. Strict-warning and ASan/UBSan builds exercise any new C++ adapter or observer. Publish unit, integration and scientific verdicts separately. [Host entry](../../main_lib.cpp)

Propose **at most 120 minutes end-to-end on eight allocated slots for the complete weekly B12 invocation**, subject to measured room in the overall long routine. Allow at most 10 incremental nightly minutes subject to actual headroom. The powered native paired feedback row defaults to **SKIP** under this cap. B11's conditional integrated projections for 60 representatives already take 2.49 hours per growth preparation and 2.35 per damping preparation on eight slots. Those projections detect each integrated contrast at zero assumed bias and before agreement, multiplicity and refusal costs. B12 requires additional A arms, and independent model draws add across-model variance. Its achievable first scope is deterministic spectral mapping, onset-generator scoring, native ledgers and bounded controls. Use 50 and 100 s for the independent early histories and the committed native readbacks. Sampled 1% early work equivalence exceeds this budget. Propose 25 s × 96 steps on the 250 m⁻³ shell for both models, with 60 representatives per B node. Score early path audits at steps 2 and 4 of the admitted 2,400 s window and price the whole run. Require an applicable B11 verdict for each observable and storage. Use the B11 frozen-null and exchange-off smoke schedule of 100 s × 2 at 1 m⁻³ for the separate controls. Match each model’s intra-step update law in its reference. The prospective statistical family excludes the 16 unaffordable early mean rows and the three null means replaced with keyed checks. The conditional powered extension reserves eight coordinates at family α=0.05 across both pairings and both propagation and preparation signs. [Native deck, measured costs and pathwise checks](B12_NATIVE_COMPARISON_PROPOSAL.md) Promote the powered row only after a preflight demonstrates contrast precision, bounded bias and refusals, and end-to-end feasibility on the complete matrix. [B11 sizing extract](b12_paired_sizing_receipt.json) · [B11 cost and review evidence](../../STATUS.md#self-consistent-turbulence-decisions-2026-11-28)

Time setup/build, reference, all arms and replicas, fault builds and reporting under load. Each scored replica uses the admitted one- or two-rank MPI layout with one thread. Eight slots admit eight one-rank or four two-rank processes at once. Reuse immutable matching artifacts under the signed protocol. Write partial progress atomically and preserve incomplete runs.

Store raw per-rank reports, build and source digests, input/seed manifests, exact time cuts, independent predictions, comparison tables, confidence intervals, refusals, timings and each mutation's first detecting assertion under a fresh `test_output/srcSEP/b12-*/`. Include hashes of archived inputs and outputs in the summary. Update this plan, the roadmap, the physics/test READMEs and STATUS with the reproduction commands and the scope of each result.

The repository sizing receipt supplies the exact B11 contrasts, matched-mesh results, pilot offsets and cost projections cited above. It records both source archive SHA-256 hashes, the B11 reference dependency hashes and the independent onset quadrature. Paths under `test_output/` in its metadata are local archive pointers. With those two archives available, regenerate the receipt with SciPy from the repository root and compare the output with the repository copy. [Sizing receipt](b12_paired_sizing_receipt.json) · [Extraction and quadrature script](b12_paired_sizing_receipt.py)

```sh
python3 -B srcSEP/validation/physics/b12_paired_sizing_receipt.py \
  --refinement test_output/srcSEP/b11-review/refinement-final.json \
  --statistics test_output/srcSEP/b11-review/statistics-replay-final.json
```

| Decision or exit row | Required record for **each** pairing |
|---|---|
| Owner's deck decision before scoring | Date, owner and revision approving resolved-first order, controlled legacy path, stationary A admission, temperatures or cold-plasma contract, wave-domain limits, slab/grid projection, supported operators, and primary observables and cuts for the bounded claim. |
| Reference, uncertainty and resources freeze | Reviewed numerical bounds, raw physical equivalence margins in SI, predicted closure differences, statistical family/power/refusal limits, seed policy, acceptable cost and signed domain. |
| Native evidence | Both independent predecessor verdicts, raw owner readbacks, required onset and control results, verified identities and signed ledger. For integrated storage record branch totals. For resolved storage also record conservative bin comparisons and localization. Give the powered-feedback status and any achieved precision. |
| Paired outcome | Report implementation residual and raw physical agreement separately, including any predicted closure discrepancy. PASS requires all mandatory criteria for the signed claim. An evaluated violation is FAIL, broken execution/evidence is ERROR, and an unavailable gate/design is SKIP with reason. A required SKIP leaves that pairing open. Preserve the independent A and B verdicts. |
| Sign-off | Record approver/date, accepted accuracy and physical scope, first discrepancy and handoff if any, immutable report paths and remaining exclusions. Full B12 closure requires both pairings. |

The independent sign and units audit, rebinning tests, prerequisite reader and reference design can begin now. Owner review covers the stationary slab case, thermal state and domain limits, resolved-first ordering, the bounded physical claim and the treatment of the feedback contrast in each pairing. Numerical margins and any feasible powered design return for approval with independent preflight evidence.

## 7. Development implementation, 2026-12-03

The [fixture](b12_paired_model_fixture.json) pins the B11 input and sizing
receipts and records the unapproved native inputs as open. The nightly
`b12-paired-models` step exercises the independent comparator and the
stationary one-branch reference. The reference uses both spectral grids'
resonance cut points on a common nodal pitch mesh. It evaluates the flux
`Jμ = −D′ ∂μ(aH)` with no outward current at the finite-band walls. In
host time each oriented pitch link produces `−V γ_A v_A p′ Jμ Δμ/2` J/s
of magnetic power in its own bin or branch. The reference solves live and
frozen wave histories with sparse implicit integration and computes
particle work from its separate pitch moment. It verifies onset power and
the coefficient of `−t²` for both signs in all three storages. A compiled
RC source control probes exact/adjacent bin edges and the gap, and scores
the coefficient and proposed debit owner for unequal L/R power. The
compiled swap must fail on both propagation branches.

The weekly deterministic reference extends the independently evolving A
helicities and the two B storage laws to 2400 s on two common pitch meshes.
Its B11 comparison scores numerical reproducibility for the legacy models.
In the development run the resolved A-minus-B contrasts were
`−1.727e−5 J` for growth and `−1.424e−5 J` for damping. The integrated
differences were `−2.047e−3 J` and `−1.912e−3 J`. These forecasts use
the candidate A grid itself and complement the B11 proxy in §4.3. Both
the nightly and weekly readiness steps check their exact case sets and
signed evidence scope. They launch no PIC process while native prerequisites
are open. [Local full-window report](../../../test_output/srcSEP/b12-development/weekly-final/b12-weekly-reference/results.json)

The remaining native work starts with stationary Track A host admission
and an exact slab initializer, the thermal/domain decision and signed
B11 acceptance for each pairing. This supplies the entry conditions for
native readbacks, paired controls and the production fault matrix. The
reference cuts in the development fixture carry no authorization as
native scoring cuts. [Execution commands](../../test/README.md#b12-paired-turbulence-reference)

## 8. Code review follow-up, 2026-12-03

The coefficient probe now compares the linked RC frequency and both
B9 storage laws with the same prescribed local variance. The cell-centred
onset probe compares the compiled RC forward equation with an independent
cell integral. Measure the corresponding continuum deficit separately.
Track A must decide whether to develop and qualify a wall-inclusive pitch
scheme or budget the cell-centred error through refinement. Neither choice
has been frozen for native B12. The bounded source now extrapolates the
feedback coefficient to zero, and the full-window test checks the common
pitch sensitivity of each paired gap. [Verification and numerical results](../../STATUS.md#self-consistent-turbulence-decisions-2026-11-28)
