# B6 legacy two-wave physics contract

**Approved and closed for B6, 2026-12-02.** The user accepted the
bounded Equation (10) reference, finite exchange rule, and linked evidence
for integrated and wave-number-resolved storage. Section 6 records the
implemented reference. The v1 generator and receipt preserve the original
candidate and its historical constants. [Signed closure decision](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#11-closure-decision-2026-12-02)

## 1. Native inventory and discrepancies

The local history carries the same direct G-to-rate conversion and
positive k-weighted sum in the older implementation. The legacy header lists
physical papers but the inspected history and comments provide no
equation-level SI normalization for this estimator. The current pitch-resolved
deposition permits only negative G+ and positive G−, including for
populations where a wave-frame reference gives zero or a sign reversal.
The historical source is available locally at
`08a26c9:srcSEP/wave_particle_coupling_kolmogorov.cpp`.
[Legacy estimator](../../wave_particle_coupling_kolmogorov.cpp)

| Native site | State, units and time level | Trace and discrepancy |
|---|---|---|
| `amps_init_mesh()`, wave initializer | `CellIntegratedWaveEnergy` holds magnetic J per cell and branch in integrated mode. The spectral owner is `SpectralWaveEnergy`, branch-major magnetic J per bin. `WaveEnergyDensity` holds the derived J/m³ values and cross helicity. | The initializer forms δB²/(2 μ₀). The native `k_j^(-2/3)` normalization puts 0.06996 of v1's branch energy in bin 0. The exact clipped integral puts 0.03562 there. Applying the same v1 candidate rates to the two seed distributions makes the native-weighted initial slope 3.56% lower. For the scored comparison, both seeds must come from exact integrals of the reviewed physical shape. [Host initialization](../../main_lib.cpp) · [Wave initialization](../../wave_energy_initialization.cpp) · [Native spectral initializer](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp#L149) |
| `amps_time_step()`, native FTE-Dmumu, `QueueWaveContribution` | Accepted particle interval has a stable ID, count weight, epoch, duration in s, native line coordinates, path in m and signed parallel and normal speeds in m/s. | Mover reads the coefficient source and only queues the pitch-resolved record when coupling is active and the interval reports an identity. The pitch-unresolved overload is outside this candidate. [Host](../../main_lib.cpp) · [Mover](../../focused_transport_dmumu.cpp) · [Queue](../../transport_common.cpp) |
| `Turbulence::PICAdapter::Advance` | Production preflight first. On the diagnostic path, flush and sort worker records, reduce G± over field-line ranks, and call the selected legacy manager. | The integrator passes the same raw estimator to either manager. The raw estimator has units C² m²/s⁴ under the stated SI definitions. Track per-record exposure and host-step normalization when deriving a replacement numerical estimator. [Host adapter](../../turbulence_production_adapter.cpp) · [Deposition](../../wave_particle_coupling_kolmogorov.cpp) |
| Integrated and resolved managers | The integrated manager exponentiates Δln k Σ k_j G_j. The resolved manager exponentiates G_j per bin. Both request `ΔK_particles = −ΔE_B`. | The request is half of the `−2ΔE_B` transfer required by the Q02 magnetic convention and the Q04 exchange ledger, before recipient, capacity or floor checks. B9 must measure and resolve that gap. The integrated sum cancels the deposit's 1/k_j when unclipped. The resolved recipient can differ from the depositing bin. [Integrated manager](../../wave_particle_coupling_kolmogorov.cpp) · [Resolved manager](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp) · [Q02 and Q04](../development_requirements.json) |
| Native publication and next coefficient read | Owner writes and gather, subsequent core transport and boundary terms, export of owner and derived densities. The self-consistent coefficient source reads `WaveEnergyDensity[0:2]` and converts J/m³ to magnetic variance in T². | That source consumes branch totals. Demonstrating individual-bin feedback requires a bin-sensitive source reader. The native fixed-grid and polarized-owner guards have their own preflight. [Native export](../../turbulence_production_adapter.cpp) · [Coefficient provider](../../coefficient_providers.cpp) · [Owner guards](../../polarized_wave_native_adapter.cpp) |

## 2. Directional source from Battarbee Eq. (10)

Let σ=±1 be the direction of propagation relative to the field unit vector
**b** and let k>0 be the inverse-metre wavenumber magnitude. In the plasma
frame the wave moves at σv_A **b**, with `v_A=B/sqrt(μ₀ ρ)`. In the
wave frame for branch σ, define `μ_σ = σ v'_parallel/v'` so positive
pitch points along that branch. Use `Ω_i = |q_i|B/m_i` in SI and
`γ(v') = (1−v'²/c²)^(-1/2)`. For a particle supplied in the plasma
frame, the boost gives

    U = σ v_A
    v'_parallel = (v_parallel−U)/(1−Uv_parallel/c²)
    v'_perp = v_perp/[γ_U(1−Uv_parallel/c²)].

For the first candidate reference the distribution is specified directly in
each chosen wave frame, and the other branch is exercised by reversing the
propagation and the supplied parallel velocities together. A single native
distribution driving both branches would need to be transformed into both
wave frames with its number and phase-space measure. The rate derivation
uses the wave-frame time of the one-direction calculation. Section 6
gives the approved uniform-deck conversion to the host clock and grid.

With `η=±1` the signed cyclotron harmonic for the branch-oriented
resonance, write `k v' μ_σ + η Ω_i/γ(v')=0`. This is the zero-frequency
resonance in the wave frame. In the form of Eq. (10), the two choices are
equivalent to `κ=η k` in its signed wavenumber argument. The root is
`μ_* = −η Ω_i/[γ(v') v' k]`. Reversing both the propagation and the
physical parallel velocity preserves branch-oriented pitch. Which magnetic
polarization supplies each harmonic depends on this orientation and the
charge sign. The candidate specifies **equal energy in the two harmonic
contributions to each branch** and holds that mixture fixed in its rate
evaluation. For unequal rates this assumes physical mixing within the
branch keeps the two helicity energies equal on a timescale shorter than
their differential growth. The two-wave storage itself supplies no such
mechanism. Review the domain of this assumption against the two-harmonic
solutions below. [Battarbee et al., §2.3](https://arxiv.org/html/1303.4340v1#S2.SS3)

Let F be a gyrotropic number distribution per cubic metre per
`(m/s)³` in that wave frame, with
`n_SEP = 2π ∫ v'² dv' ∫ F(v',μ) dμ`. Equation (10) has the fractional
**energy** rate Γᴱ with units s⁻¹. Use γ_wave=Γᴱ/2 when writing an
amplitude-rate exponent. Its one-harmonic pitch integral contains

    ∫ (1−μ²) k δ(k + η Ω_i/[γ(v') v' μ]) ∂_μ F dμ.

The derivative in the delta has magnitude `k/|μ_*|` at resonance.
Including the gyrophase factor, the resulting SI rate is

    Γᴱ_(σ,η)(k) = π² |q_i| B/(ρ v_A)
         × ∫_(|μ_*|<1) v'³ (1−μ_*²) |μ_*| ∂_μ F(v',μ_*) dv'.

The prefactor has units m². The integral has units m⁻² s⁻¹. With the
cyclotron frequency converted to SI, Battarbee's `Q Ω_cp/n_p` becomes
`|q_i|B/ρ` for the proton background, with
`ρ=m_p n_p`. Use the background density from the same Alfvén-speed
contract throughout. The ion mass belongs in Ω_i at the resonance.
Additional species require review of charge, harmonic and background
composition before admission.
Evaluate the derivative at fixed speed. The boundary contribution at
`|μ_*|=1` vanishes with `1−μ_*²`. Exact wave-frame isotropy gives
Γᴱ=0. A smooth mirrored perturbation `F₀(v')(1 ± ε μ)` gives opposite
rates. This sign result follows from the pitch derivative at the resonance.
Equation (11) uses positive net streaming to infer growth under its
pitch-independent approximation. For Eq. (10),
use separate branch-frame tests with `F_σ=F₀(v')(1+σ ε μ_σ)`. Their
rates are positive for forward resonant bins and negative for backward
resonant bins. The branch rate is the magnetic-energy-weighted average
over η,
with both fractions set to one half in this candidate. A single-sign pitch
selection lacks the derivative and the half-range boundary terms.

For the analytic test, use a narrow-shell idealization
`F = n_SEP δ(v'−v₀)(1+εμ)/(4π v₀²)`. The delta removes the speed
integral. Both harmonic rates then reduce to

    a = Ω_i/(γ(v₀) v₀)
    Γᴱ(k) = [π |q_i| B n_SEP v₀ ε/(4 ρ v_A)] (a/k)[1−(a/k)²]  for k>a
    Γᴱ(k) = 0                                           for k≤a.

The shell is a controlled analytic reference. For the first weak-anisotropy
native deck, a candidate estimator is to reconstruct a constant in speed
and linear in pitch on each finite speed shell. In a control volume and
time window expressed in the same branch wave frame as F, define

    C_l = Σ_i w_i Δt_i,cell / Δt_window
    M_l = Σ_i w_i μ_i Δt_i,cell / Δt_window
    F_l(μ) = C_l [1 + 3(M_l/C_l) μ] / [V (4π/3)(v_hi³−v_lo³)].

Here the sums are over records in speed shell l. The volume times the
velocity-space shell measure supplies the units of F. An empty shell gives
zero. The factor three follows from the angular integrals
`∫dμ=2` and `∫μ² dμ=2/3` on `[-1,1]`. The condition
`|3 M_l/C_l| ≤ 1` ensures nonnegative reconstructed F. Admission also
requires a frozen error bound against Eq. (10) for per-bin and integrated
rates. In a shell, adding `−0.3P₃(μ)` to `1+0.1μ` preserves both
moments and changes the sign of the exact rate around `k=1.5a`.
A higher-moment criterion must use the same exposure weights and include
the regularity needed to bound the pitch derivative at resonance.
Populations outside that accuracy domain need their own closure.
Splitting a constant-state interval preserves C_l and M_l when its
in-cell durations add. A future native adapter must translate exposure,
volume and measure into the branch control volume consistently and
derive the conversion of Γᴱ back to the host clock. The analytic
reference currently evaluates the prescribed shell's pitch derivative directly.

### Equal-harmonic domain and its test

For an initially equal pair, let g₁ and g₂ be the two fractional energy
rates in one bin, `ḡ=(g₁+g₂)/2` and `d=(g₁−g₂)/2`. With frozen
rates and no helicity-dependent transport or sources, the equal-mixture
closure gives `E₀ exp(ḡt)`. Independently evolving both harmonics gives
`E₀ exp(ḡt) cosh(dt)`. The initial slopes agree. The histories agree
at every time when the two rates agree. A sufficient condition is that
`∂F/∂μ` is even in μ throughout the paired resonance support, so at
each speed `F(v,μ)−F(v,0)` is odd in μ. The present shell and linear-pitch
estimator satisfy that condition. For unequal rates the relative error
against the equal-mixture history begins at `(dt)²/2` and grows as
`cosh(dt)−1`. An admitted step with unequal rates must meet a frozen
error allowance, or the physical mixing mechanism must be justified and
included in the reference.

Add a separate signed-harmonic test with an equal initial pair and
`F ∝ (1 + ε μ + β μ²)/(1 + β/3)` at fixed SEP number density. This keeps
the same pitch-integrated density as the original shell. Require
`1+εμ+βμ²≥0` throughout `[-1,1]`. Both g₁ and g₂ are fractional energy
rates in s⁻¹. With ε = 0,
β = 0.3 and k = 3a, the v1 shell constants give `|d| ≈ 1.7036 × 10⁻⁷ s⁻¹`.
The equal-mixture branch stays constant. Independent harmonics give
`E/E₀ ≈ 1.01455` at 10⁶ s and `2.83773` at 10⁷ s with rates held
fixed. These are analytical diagnostics. For the next candidate use
both a pure-even and a mixed odd/even fixture at its declared step,
comparing each harmonic and their sum. Apply the tolerance to the
measured difference over that step.

## 3. Fixed spectral shape and bin projection

The v1 fixture normalizes `k^(-5/3)` per unit **linear k** between the
compiled minimum and maximum centers. With its one-speed shell, 11.97%
of branch energy is above the actual resonance threshold k = a. Summing
the entire bins with nonzero rates gives 12.65%, including the nonresonant
part of the threshold-crossing bin. For these inputs the integrated rate
is 0.21543 times v1 when the lower normalization limit is 10⁻⁹ m⁻¹ and
4.64328 times v1 when it is 10⁻⁷ m⁻¹. Changing the upper limit one decade
in either direction changes the rate by less than 0.04%. This sensitivity
comes mainly from normalizing over additional low-k energy. It makes a
grid-dependent normalization unsuitable for the physical gate.

For the next candidate, freeze a physical magnetic spectral shape
`Sσ(k)` and support with provenance. Specify the outer scale or
breakpoint, documented shape and lower edge below the break, high-k
support, frame and units. Battarbee's 1 mHz breakpoint at 1 AU comes
from its frequency diffusion model. Using a frequency input here requires
the physics owner to select the conversion frame and speed and to supply
the low-k shape and physical lower edge. The first scoring deck can use
the compiled grid if the support lies within `[10⁻⁸,10⁻²] m⁻¹`.
A cutoff chosen at an endpoint requires its own physical justification.
If a later deck carries energy outside the
grid, keep it in the branch normalization and an explicit energy account.
An inert reservoir is admissible only where an independent reference
establishes zero resonant transfer there and specifies any boundary
fluxes. Resolve or independently evolve the exterior if it can exchange
energy. [Battarbee et al., §2.3](https://arxiv.org/html/1303.4340v1#S2.SS3)

The [B6 spectrum proposal](B6_LEGACY_SPECTRUM_PROPOSAL.md) gives a
candidate spatial slab shape, finite support for the controlled deck,
and a separate coverage calculation for the published 1 AU model.
The dated B6 decision adopts the finite support for the controlled deck.
The published 1 AU model remains a separate coverage case.

### Stored bins and physical support for B7 and B8

The legacy default projection uses full log-width storage bins centered on
the configured first and last centers. For `N≥2`,
`h=ln(k_last/k_first)/(N−1)` and each stored interval extends from
`k_j exp(−h/2)` to `k_j exp(h/2)`. Adjacent bins share geometric-mean
edges. Integrating a Kolmogorov `k^(−5/3)` density across those full
intervals gives fractions proportional to `k_j^(−2/3)`, including the
first and last bins. This is the B7 convention for the native-compatible
default seed, zero-branch refill and specified boundary projection. The
historical source's resonance gate still uses the interval
`[k_first,k_last]`. The frozen v1 comparison also explicitly clips its
integration band to those centers. B6's approved slab support
`[2×10⁻⁸,8×10⁻⁷] m⁻¹` occupies only interior bins 6–40 on the compiled
grid, so clipping the two outer storage bins makes no difference to its
fractions, resonances or rates. B8 uses the same slab and support.
[Native weights](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp) ·
[Historical source gate](../../wave_particle_coupling_kolmogorov.cpp) ·
[B7 projection tests](B7_LEGACY_WAVE_TRANSPORT_PLAN.md#2-close-the-projection-discrepancy-first)

### Physical seed and rate projection

Seed both representations from the same physical spectrum using exact
bin integrals, including intersections with the physical support. The
linked diagnostic must stage the exact seeds in `SpectralWaveEnergy`
after the final native initializer and read back the bins and derived
totals before the first source update in the scored interior segments.
The last segment retains its native backward-wave reservoir and any
enforced change enters the whole-line boundary account. Trace the shared core's
`ProjectBranch` at empty storage initialization, zero-branch refill
and specified incoming boundaries. It computes weights on an edge-based
grid even though the configuration declares the limits as centers. B7
owns that discrepancy. For transport runs, include the actual incoming
spectrum in the reference or verify that the scored cell is outside the
boundary's discrete domain of dependence.
[B6 source trace and B7 handoff](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#2-b61--trace-the-executable-model)

Let
`s_j = ∫_bin Sσ dk / ∫_physical support Sσ dk`. Given a fixed local rate
during the reference step,

    Γᴱ_j = ∫_bin Sσ(k) Γᴱ(k) dk / ∫_bin Sσ(k) dk
    dE_B,j/dt = Γᴱ_j E_B,j
    Γᴱ_int = Σ_j s_j Γᴱ_j
    dE_B,int/dt = Γᴱ_int E_B,int .

Use the same time variable in each equation. A bin with zero seed weight
contributes zero to the projection. Test two numerical grids with
different lower bounds that both cover the identical physical spectrum,
including a grid in which the physical edge falls inside a bin.
Hold the shape, energy, particle population and plasma fixed and require
the integrated rate to agree with the unpartitioned physical integral
within the frozen quadrature and rounding bound. For the negative control,
apply v1's bare `k^(-5/3)` normalization separately over each grid
extent while ignoring the fixed physical edge. This grid
comparison belongs to the independent reference. A linked test on multiple
native grids requires separately supported native configurations.

The finite step at fixed rates is exponential in each evolved quantity.
For the same initial
shape, the initial branch slopes agree. At finite time, the integrated
closure continuously retains its prescribed shape, and the resolved
sum allows that shape to change. The v1 0.5 s case has a relative history
difference of 3.495 × 10⁻¹⁶, about 1.6 binary64 spacings near unity. Use
it for the initial slope only, scoring the derivative or a stable
exponential increment. For a finite-time check choose a frozen-rate
fixture with a difference greater than the combined reference, rounding
and native readback allowance. An operator-only example has two equal
initial energies and rates `0` and `2 Γᴱ_int`. At `Γᴱ_int t=0.1` the
relative history difference is `cosh(0.1)−1≈5.0042 × 10⁻³`, and the
largest bin exponent is 0.2. Freeze the time and all per-bin exponents.
For a coupled weak-growth deck derive and check its own per-bin amplitude,
feedback, limiter and reservoir bounds. In the existing shell,
`t=10⁷ s` puts the branch exponent at 0.165 but the largest bin
exponent at about 2.43. The branch exponent alone cannot establish
weak growth in that deck.

## 4. Exchange ledger and bounded evidence

Under Q02, a closed local step obeys
 `Σ_i w_i ΔK_i + 2 Σ_(σ,j) ΔE_B,σj = 0`. Compute each K from the
particle's stored momentum in the declared plasma frame. An individual
elastic interaction in the branch wave frame satisfies
`ΔK = σ v_A Δp_parallel` in the plasma frame for a constant
wave velocity. This follows by setting
`Δ[γ_U(E−U p_parallel)]=0`. A redistribution scheme must meet the
energy account and specify how and when this momentum relation applies.
The approved bounded rule in §6 covers empty recipients, finite budgets
and open bin endpoints. The standalone ledger control detects the
factor-one error. Native acceptance requires actual post-write particle
readback and signed boundary accounts.

The original v1 reference fixture uses explicit legacy constants for a
reproducible diagnostic. Its code
uses finite-bin analytic integrals and checks two representative bins
against independent log-wavenumber Simpson integration with a composite
fourth-derivative error bound. It also checks
binary64 neighbors around every edge, null and mirrored rates, equality of
the initial projected slope and the unpartitioned integral, and the
magnetic-to-total energy factor. These runs are candidate-source evidence.
The approved proton reference and the linked native traces are identified
in the dated closure decision. B8 owns the historical rate discrepancy.

## 5. Original review checklist

The dated B6 decision records acceptance of this checklist for the
bounded scope. Later physical scoring follows the downstream gates.

1. Adopt or revise the signed-harmonic average and its domain. Review
   the equal-rate symmetry, finite-step error bound and any physical
   mixing assumption. Approve the branch-wise transformations, native
   frame, time rate, uniform proton domain, species constants and wave
   amplitude.
2. Freeze the physical outer scale or breakpoint, spectral shape and
   support with provenance. Approve the exact matched initialization,
   grid coverage or separately accounted exterior energy, and the
   grid-invariance and finite-time separation bounds.
3. Adopt or revise the proposed finite-shell, linear-pitch estimator,
   including its quantitative rate accuracy domain, and finite-reservoir
   transfer rule. Freeze thresholds and select a B11 benchmark for each
   representation.
4. Implement the native probes and retain both representations' receipts
   for the actual mover, reduction, coupling, publication and subsequent
   coefficient read, plus isolated owner guards. Score any mismatches
   against the reviewed contract under B7–B11.

## 6. Implemented closure reference

The 2026-12-02 sign-off approves the bounded §9 reference and
native audit. The reference uses the approved proton mass, charge, and
mass density, with a uniform stationary plasma, nondispersive parallel
waves, and one populated branch per fixture. The linked witnesses retain
the historical source and exchange laws so their discrepancies can be
reproduced. [Closure proposal](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#9-closure-proposal-for-review)

For a uniform boost at U along the field, the invariant particle
phase-space density gives \(d^3p/d^3p'=E/E'\). A particle's trajectory
clock is \(dt'/dt=E'/E\). On a host equal-time slice and for a homogeneous
cell, summing each represented number with its primed trajectory time and
dividing by the host cell volume and host exposure recovers the local
primed number measure. Use cell intersections before summing and preserve
one weight per record. With field-relative branch σ the orbit uses
`p'_parallel=σ p' μ_σ`; line-oriented momenta get the independent
line-to-field sign. The null fixture transforms an isotropic wave-frame
population in both line orientations and both wave directions.

The wave characteristic has `dt'/dt = k'/k = 1/γ_A`. The ideal Alfvén
electric fluctuation gives `δB'_perp=δB_perp/γ_A` under that boost. In
the prescribed magnetic-storage convention the spectral energy density
per unit primed k is therefore `W'(k')=W(γ_A k')/γ_A`. The independent
reference applies the fractional wave rate on the characteristic to get
`Γᴱ_host=Γᴱ_wave/γ_A`. It checks the result by integrating the plasma-frame
energy transfer from the primed pitch diffusion law before doing the
pitch-to-wavenumber substitution. The particle-clock factor cancels the
momentum measure in this second calculation. Both calculations use the
same declared nondispersive model and SI constants. This is a kinematic
boost of the controlled weak-growth model. A relativistic or dispersive
background has its own energy partition and dispersion law.
[Pitch-diffusion and wave-energy relations, Eqs. (7)–(10)](https://arxiv.org/html/1303.4340v1#S2.SS3)

The finite-speed source reconstructs the prescribed angular slope using
`3 M_l/C_l`. An absolute rate envelope uses `|dg/dx|≤8 exp(−2)` for the
compact smooth speed profile, where `x` is distance from the shell center
in units of its half width. A signed value is certified against this
envelope only when its magnitude exceeds the bound. The receipt preserves
the direct reference, reconstruction and bound for every populated bin.
The branch-total bound is the spectral-weighted sum of its bin envelopes.
The matched-moment counterexample remains a required admission control.

For an isolated recipient, apply the §9.2 capacity and typed `Unresolved`
policy in the independent oracle. The reported request is total wave J,
and the stored wave increment is half of it. The accepted pitch step is
`Δμ_σ=−ΔE_total/(w γ_A v_A p')`. The oracle validates the connected
interval, wave budget and any open edge before either state changes. It
checks the plasma-frame kinetic and momentum relations after binary64
velocity encoding. The multi-recipient continuation and compatible
resonant scattering provider remain B9 work.
[Independent closure receipt](b6_legacy_closure_candidate.json)
