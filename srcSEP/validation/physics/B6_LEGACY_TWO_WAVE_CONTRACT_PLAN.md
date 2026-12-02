# B6 implementation plan for the legacy two-wave physics contract

**Status, 2026-12-02.** B6 is **closed** for the integrated and
wave-number-resolved legacy representations. The user signed off on all
four §8 items for the bounded proton reference and native audit. Physical
scoring follows in B7–B11, with separate gates for the four-spectrum
production track and B12 paired comparison.
[Signed closure record](#11-closure-decision-2026-12-02) ·
[Parent roadmap, §6.5](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#65-independent-legacy-validation-and-exit-gates)
· [Approved contract and native source inventory](B6_LEGACY_TWO_WAVE_CONTRACT.md)

## 1. Decisions and first admitted case

| Subject | Starting point | Decision required for the freeze |
|---|---|---|
| Wave energy and direction | Q02 fixes the native quantity as magnetic joules per cell or per cell and bin. A small-amplitude linear Alfvén wave has equal magnetic and kinetic energy. The positive branch propagates along **B**. | Trace every native conversion to this convention. Document the sign converting the line tangent to **B** for both polarities. |
| Particles, frame and clock | Proposed first deck uses initialized pitch-resolved protons on a straight fixed tube, uniform nonzero field and density, plasma at rest in the simulation frame, constant volume per cell and a common host time interval. | Approve species constants, momentum and pitch domain, mover, coefficient source, spectrum, boundary conditions and separate operator switches. Audit the actual table mass and charge alongside the constants used by deposition. |
| Growth law and resonance | The legacy header cites literature and describes an estimator. The two active managers assign different meanings to the same accumulated values. | Identify the governing legacy source by equation and normalization, derive the distribution-to-particle estimator, and review the equal-harmonic domain and finite-step error. If the historical specification is unavailable, issue a distinct reviewed contract for the proposed closure. |
| Branch spectrum and grid | The v1 reference ties the branch normalization to the compiled grid limits. At fixed particles and plasma, a decade change of the lower limit changes the computed integrated rate by roughly a factor of 4.64. | The physics owner must select the source for the shape below the break, the frame and speed for any frequency-to-wavenumber conversion, and the physical lower edge. Freeze those choices and the upper support with provenance. Show that the compiled grid covers the selected spectrum and that the independent reference is invariant to changes of numerical grid at fixed physical inputs. |
| Finite particle reservoir | Q02 fixes energy accounting. Recipient selection, share weights, capacity and the disposition of an unpayable request also affect the physical update. | Freeze the intended rules for a feasible transfer, empty donors/recipients, a floor-limited transfer and an unsupported resonance. Account for every joule. The four-spectrum finite-budget algorithm has its own scope. |
| Future claims | B7–B9 start with deterministic transport, weak growth and exchange. B10 and B11 add linked feedback, restart and physical benchmarks. | State whether feedback sees branch totals, a prescribed within-branch shape, or the evolved bins. Record the independent benchmark applicable to each claim, its inputs and its validity limits. |

Use separate controlled processes for `integrated` with
`self-consistent-integrated` and `wave-number-resolved` with
`self-consistent-spectral`. Select the coefficient source separately.
For the first isolated source checks, prepare one case per direction.
Initialize each case's particle population in the scored branch's wave
frame and seed only that branch. Reserve unequal positive branch seeds
for a joint case with a shared population and reviewed references in
both frames. Use an interior measurement cell, no shock injection,
reflection or cascade, and individually identifiable particles.
Freeze the maximum fluctuation amplitude and transfer size from the
selected small-amplitude law's domain and the available numerical resolution.
Choose a window and boundaries that give zero measured net flux for the
closed-box test, or measure flux explicitly for an open-box test. State how the
spectral outer reservoir is handled after coupling. Document the domain of
any later extension to moving plasma, pitch-averaged movers, additional
species, reflection or cascade before scoring that extension.
[Adopted Q01–Q04 decisions](../development_requirements.json) ·
[Legacy state and operator order](../../TURBULENCE_MODEL.md) ·
[Legacy estimator and bibliography](../../wave_particle_coupling_kolmogorov.h)

The [B6 spectrum proposal](B6_LEGACY_SPECTRUM_PROPOSAL.md) supplies a
published spatial slab shape and proposed finite support for the first
deck. It reports the seed and rate projections on two reference grids
and quantifies the legacy grid's coverage of the published 1 AU model.
The signed decision adopts the finite support for the controlled deck.

## 2. B6.1 — Trace the executable model

Produce a table keyed by representation, operator and native symbol. For
every datum give writer, first and last reader, units, frame, time level,
owner, branch/bin layout and behavior on an invalid input. Pin the source
revision, relevant working-file hashes, configured executable and applied
options. Trace the following chain on the linked host.

| Stage | What to establish |
|---|---|
| Initialization | Decode field-line direction, number versus mass density, volume, native species mass and charge, global particle weight and individual correction. Show where the integrated owner or spectral owner is allocated and seeded. After the last initializer and before the first source step, stage the isolated spectral fixture's exact-integral seeds into `SpectralWaveEnergy` on the owners of the scored interior segments. Preserve the native right-boundary reservoir. Validate the fixed-grid and four-spectrum owner guards, publish through the ordinary gather and derived-moment path, then read back every bin and both branch totals in the scored region. Record a capability gap if the fixture cannot perform these steps. |
| Mover and queue | Start at `amps_time_step()` and its particle advance. For FTE-Dmumu follow the accepted interval to `QueueWaveContribution`. Save stable ID, segment endpoints, signed in-domain path, interval duration, midpoint velocities, statistical weight, snapshot and interval identity. Check when the mover actually issues a record. Trace the separate pitch-unresolved overload for scope. |
| Reduction and source | In `Turbulence::PICAdapter::Advance`, trace production preflight, `FlushWaveContributions`, the sorted records, deposition, the two field-line MPI reductions and the selected `WaveParticleCouplingManager`. Record which rank owns each write, the pre/post-reduction arrays and when each source is consumed and cleared. Record the mover capability that permits this dispatch. |
| Commit and readback | Trace branch or bin writes, particle buffer writes, any forced boundary value, gather, import into the common transport core, export and refresh of derived densities. Read back the published state after the last writer. On the next mover interval, trace the numeric inputs to the active diffusion kernel and its returned coefficient at fixed particle phase space. |

The self-consistent path in `BuildSourceBoundInput` reads the two
`WaveEnergyDensity` values. `EvaluatePitchKernel` dispatches by the
configured coefficient choice. For each claimed feedback path, perturb the
authoritative owner, let its ordinary publication run, and compare the next
read with the independently predicted change. Use a branch-total change and,
in spectral mode, move energy between two bins at fixed branch total. Choose
a resonant probe and a control particle for which the reviewed coefficient
law distinguishes the responses. A branch-total-only law should be
invariant under the bin swap. A bin-sensitive law needs a demonstrated
owner-to-coefficient path. Record an unavailable path as a capability gap.
A provider name or matching generation alone cannot resolve this question.
[Host step](../../main_lib.cpp) · [Pitch-resolved mover](../../focused_transport_dmumu.cpp) ·
[Queue and preflight](../../transport_common.cpp) · [Native wave adapter](../../turbulence_production_adapter.cpp) ·
[Coefficient dispatch](../../coefficient_providers.cpp)

Trace every writer that can change the test seeds. The legacy native
initializer, integrated-to-spectral projection and inner-boundary advection
use weights evaluated at the legacy centers. In the shared core,
`InitializeState` projects branches into empty spectral storage, and
`MatchSpectrumBranchToIntegrated` projects a requested total when the
old spectral branch sum is zero. With a positive old sum, it rescales
the existing shape. At either boundary, the core also projects a
specified incoming branch energy or flux through `ProjectBranch`.
[Legacy spectral writers](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp) ·
[Core initialization](../../util/sep_turbulence_core.cpp#L485) ·
[Core branch matching](../../util/sep_turbulence_core.cpp#L71) ·
[Core boundary projection](../../util/sep_turbulence_core.cpp#L869)

Include the right-boundary capture and restore in the writer inventory.
At standalone startup, the resolved path initializes the spectrum with
center weights, then calls `CaptureRightBoundarySpectrumInitialCondition`
and `EnforceRightBoundarySpectrumInitialCondition`. On the owner of the
last segment, capture stores the backward magnetic energy density of
each bin in J/m³. Enforcement writes the cached densities times the
current segment volume into the backward magnetic energies in J. The
integrated `CaptureRightBoundaryEminusInitialCondition` and
`EnforceRightBoundaryEminusInitialCondition` pair captures and restores
the last segment's backward magnetic energy directly in J. Staging
after capture leaves those cached values in effect on a later restore.
[Standalone initialization](../../main.cpp#L1168) ·
[Resolved capture and enforcement](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp#L1191) ·
[Integrated capture and enforcement](../../turbulence_advection_kolmogorov.cpp#L288)

Trace the calls reached by the selected host. The resolved particle
coupling manager enforces the cache before its gather and derived-total
update. The legacy advection, reflection and cascade routines also
contain enforcement calls. The repeated calls in the former standalone
timestep block are behind `if (false && …)`. The active
`Turbulence::PICAdapter::Advance` calls the selected source manager and
then uses the common core for transport, reflection and cascade. Its
integrated source-manager dispatch has no explicit cached boundary
restore. Record each restore that runs, with its call site and owner.
[Resolved source-manager restore](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp#L1913) ·
[Former standalone timestep](../../main.cpp#L1445) ·
[Active host dispatch](../../turbulence_production_adapter.cpp#L310)

`ProjectBranch` computes normalized weights proportional to
`exp[−(2/3)(ln k_min+(j+½) ln(k_max/k_min)/N)]`. This places
the evaluation points at the midpoints of N log bins with
`k_min` and `k_max` as **edges**. The grid contract declares those
inputs as the first and last **centers**, which gives logarithmic
spacing `ln(k_max/k_min)/(N−1)`. On the default 128-bin grid the core
fractions differ from the legacy center weights by −0.753% in bin 0
and +6.652% in bin 127. Both distributions also differ from the exact
clipped bin integrals used in the v1 candidate deck. Assign the mismatch
to B7. Its regression must score the per-bin output separately for empty
storage initialization, zero-branch refill and specified boundary input
against the reviewed grid and projection. Check branch conservation and
positive-branch rescaling as separate observables.
[Core projection](../../util/sep_turbulence_core.cpp#L43) ·
[Grid contract](../../util/sep_turbulence_core.h#L91) ·
[Centered-grid resolver](../../util/sep_polarized_wave_state.cpp#L135)

For the isolated source checks, freeze the scored interior segment IDs.
Keep the last segment under native boundary control and outside the
matched-seed readback and empty-branch assertions. Check both assertions
in the scored region after publication and check the empty branch again
after the source step. Disable transport and other sources for this
fixture. Use particle paths whose coefficient reads and exchanges stay
clear of the right-boundary segment during the scored interval.
For a finite-time transport run, establish that neither boundary
can reach the scored cells through the discrete stencil over all
substeps, or include the actual incoming spectrum and reservoir changes
in the reference. Record right-boundary overwrites in any whole-line
energy ledger as specified in §5.

## 3. B6.2 — Derive signed resonance and freeze bin membership

Work in the local plasma frame with positive wave-number **magnitude** in
inverse metres, angular frequency in radians per second and signed branch
index σ relative to **B**. Specify the cyclotron harmonic, sign of particle
charge, averaging over polarization, and how line-coordinate pitch becomes
field-relative pitch. Starting with the selected resonance law, derive the
eligible branches, wave numbers and signs of energy transfer. Derive the
accuracy and domain of any low-frequency or nonrelativistic approximation
separately for deposition, capacity estimation and redistribution.

For zero-initialized source arrays, the pitch-resolved executable gives
each branch a fixed sign. Only
`μ < 0` contributes to `G+`, with `K+ = v_parallel − v_A < 0`.
Only `μ > 0` contributes to `G−`, with `K− = v_parallel + v_A > 0`.
The other factors in each admitted deposit are nonnegative and the
per-record limiter preserves sign. Thus every bin has `G+ ≤ 0` and
`G− ≥ 0` for any valid finite population routed through this estimator.
The integrated rate inherits these signs because its k weights are positive.
A change of anisotropy can change the magnitude or make a rate zero, but the
same branch cannot switch between growth and damping. This is a property of
the executable and motivates the fixed-branch tests in §6.
For a line oriented along **B**, a population with only positive native
pitch streams along **B**. It gives `G+ = 0` and adds positive `G−`
wherever the legacy estimator admits its resonance. With a positive seed
in such a bin, the legacy source can grow the branch propagating against
**B**. Apply the line-to-field pitch conversion when repeating the example
on a line oriented against **B**.

With its own gyrofrequency Ω₀ = |Q|B/M and Lorentz factor γ, it deposits at
`k_d = Ω₀ / (γ |v_parallel − σ v_A|)`. The spectral capacity and recipient
searches use `k_r = Ω₀ / |v_parallel|` and their own pitch and momentum
filters. Deposition first checks the range of represented centers. The
nearest-center helper used in recipient lookup clamps the index at either
end. Integrated redistribution selects by branch and particle eligibility
without identifying a recipient bin. Record the actual filters and
eligibility sets separately. [Deposition and integrated redistribution](../../wave_particle_coupling_kolmogorov.cpp) ·
[Spectral capacity and redistribution](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp)

The compiled constants `NK`, `K_MIN` and `K_MAX` give 128 log-spaced
centers from 10⁻⁸ to 10⁻² m⁻¹, with spacing
`h = ln(k_max/k_min)/127`. The compiled momentum cutoffs are
`P_MIN = 10⁻²¹` and `P_MAX = 10⁻¹⁷ kg m/s`. Use these constants
in the decision record. The introductory source comment lists older lower
limits for both grids. Freeze separately the
physical support, bin edges for integration, endpoint support used by
each lookup, and a deterministic tie policy. Include both endpoints, both
neighboring representable values, interior geometric midpoints and their
neighbors, zero/near-zero pitch, momentum endpoints and out-of-band cases.
Record physical zeros separately from rejections. In a line-reversal pair,
transform coordinate, velocities and line polarity together to represent the
same physical orbit. Also reverse the physical field in a separate case with
the velocity convention stated.
[Native grid constants](../../wave_particle_coupling_kolmogorov.cpp#L164)

**Two reproducible planning witnesses.** These exercise the difference
between the two executable formulas before a physical law is selected.
Set B = 5 nT and the cell's uniform number density to
`n = 4.792267349250855 × 10⁶ m⁻³`. The native kernel converts this
to mass density `nM` and obtains `v_A = B/sqrt(μ₀ nM)`, about
50 km/s. Use the source constants Q = 1.602 × 10⁻¹⁹ C,
M = 1.66053906660 × 10⁻²⁷ kg, μ₀ = 1.256637062 × 10⁻⁶ H/m
and c = 299792458 m/s solely to reproduce this comparison. Here
`M = _H__MASS_ = _AMU_` in the source headers. Check the configured build
and species table before freezing any physical reference. The approved
physical slab reference uses the native proton values
`m_p = 1.67262192369e−27 kg`, `q_p = 1.602176565e−19 C`, and `ρ = n m_p`.
The linked witness requires the physical inputs to match the executable
particle table and reports the historical differences. For a positive
branch with field-aligned coordinate, set `u = Ω₀/k_j`, `v_parallel = −u`
and `v = max(2u, 2 × 10⁶ m/s)`. Then
`k_d/k_r = 1/[γ(1 + v_A/u)]`. Indices below are zero based.

| Recipient center j | u (m/s) | γMv (kg m/s) | Deposition log index ln(k_d/k_min)/h | Nearest deposition center |
|---:|---:|---:|---:|---:|
| 15 | 9.43457 × 10⁶ | 3.13952 × 10⁻²⁰ | 14.93317 | 15 |
| 48 | 2.60416 × 10⁵ | 3.32115 × 10⁻²¹ | 46.38527 | 46 |

Both momenta are inside the native deposition interval [10⁻²¹, 10⁻¹⁷]
kg m/s. The second witness lies more than 0.11 log-bin spacings from the
nearest deposition decision boundary. With its orbit and field fixed,
the boundaries of bin 46 occur at `v_A ≈ 46.15 and 81.38 km/s`.
Increasing n by about 17.38% from the nominal value reaches the lower
Alfvén-speed boundary. Just above that density, deposition moves to bin 47.
Freeze the deck's exact number density and check the resulting speed and bin
memberships in the native trace. Regenerate at higher precision before physical scoring. If
the candidate approximation is admitted on a subdomain, bound the shift
`|ln(k_d/k_r)|/h` against the actual distance to the nearest boundary and
the error in the scored observable. A small average shift gives no guarantee
at a bin edge. [Atomic mass macros](../../../src/general/constants.AtomicData.h) ·
[Permeability and speed of light](../../../src/general/constants.h)

## 4. B6.3 — Derive the growth-rate measure

Consult the history of the native estimator alongside the historical input
deck and any design note that introduced its normalization. Battarbee et
al. (2011), §2.3, provides a candidate reference. Their Eq. (10) gives
`Γ_w = (1/W) dW/dt`, which corresponds to `Γ_w = 2γ` in the
`exp(2γt)` convention for the same time variable. It uses pitch measured
in the Alfvén-wave frame. For the studied propagation direction, the
resonance relation `k = −ω_ci/(vμ)` uses the sign of k to select a
wave-frame pitch hemisphere for protons. AMPS uses σ to index propagation
along or against B and uses positive k magnitudes. Derive the mapping
among signed k, polarization, charge, pitch, σ and the time variable
before using the source as a two-branch SI reference.
[Battarbee et al., equations (7)–(11)](https://doi.org/10.1051/0004-6361/201117507) ·
[arXiv:1303.4340, §2.3](https://arxiv.org/html/1303.4340v1#S2.SS3)

In Eq. (10) the rate depends on the pitch derivative of the distribution,
which vanishes for a wave-frame isotropic population. Eq. (11) first
replaces the resonance delta function with a pitch-independent one and
then integrates by parts over `−1 ≤ μ ≤ 1`. For that simplified kernel,
the integration by parts reads
`∫_a^b (1−μ²) ∂F/∂μ dμ = 2∫_a^b μF dμ + [(1−μ²)F]_a^b`.
On a half range the endpoint term at μ = 0 is `+F(v,0)` on `[-1,0]`
and `−F(v,0)` on `[0,1]`. If the pitch-dependent resonance is kept
in an integration by parts, its kernel also contributes a pitch derivative.
The legacy fixed-sign, half-range estimator fails both of these reductions
as written. Resolve the legacy law and the integrated weighting in the
physics decision.

Under Eq. (11)'s pitch-independent resonance, positive net streaming at
the resonant speed in the forward wave frame predicts forward growth.
Particles with `v_parallel > v_A` have positive forward wave-frame
parallel velocity. Equation (10) instead weights `∂F/∂μ_σ` at signed
resonant pitches. Positive streaming alone leaves the sign of that
derivative undetermined. Keep Eq. (11) as a separate approximation
comparison and derive the candidate sign from Eq. (10).
[Battarbee et al., equations (10)–(12)](https://arxiv.org/html/1303.4340v1#S2.SS3)

For a sign comparison on a line aligned with **B**, prepare separate
forward and backward populations in their own branch wave frames. Use
`F_σ=F₀(v')(1+σ ε μ_σ)` with `0<ε<1` and choose an interior resonant
band with positive seed energy. The pitch derivative is positive for the
forward case and negative for the backward case wherever `F₀>0`.
Equation (10) therefore predicts positive forward and negative backward
rates in bins with nonzero interior resonance overlap. The current legacy
estimator deposits negative forward and positive backward sources when
the transformed population includes native counterstreaming particles
in its represented domain. Verify that support and measure a nonzero
legacy source in each branch before scoring signs. For example, with the
v1 constants, a 2 × 10⁶ m/s shell at branch pitch `−1/√3` gives an
admitted legacy deposition at about `4.18 × 10⁻⁷ m⁻¹` in each
branch-specific fixture. A single population driving both branches
requires frame transforms and per-branch reference integrals. For a
boosted monoenergetic shell use a distributional reduction of the
pitch derivative. A smooth finite-width profile is another candidate
and needs its own frozen quadrature. Check the estimator's rate-error
bound in both frames. [B6 joint-run reference requirements](B6_LEGACY_SPECTRUM_PROPOSAL.md#3-planning-calculations-and-scoring-design)

An exact-reference-only example uses `F₀(v') max(μ_+,0)` in the
forward frame. Its forward rate is positive on interior resonances with
positive pitch support. Every represented particle moves forward in
native pitch, so legacy `G+` is zero. The continuum value
`3M_l/C_l=2` places this population outside the linear-pitch
reconstruction. Keep it separate from tests of that estimator.

1. Start from the reviewed wave growth equation and distribution definition.
   Write the normalization of particle number over volume, momentum, pitch
   and gyrophase, the resonance delta function and its Jacobian, all SI
   conversions, and the sign and factor of two relating amplitude and energy
   growth. Give the pitch integration range and all endpoint and kernel
   derivative terms or the conditions under which they vanish. Integrate
   over a physical bin before discretizing. State which
   quantities are bin integrals, densities per unit k, densities per unit
   ln k, or inverse-time rates. Derive the integrated model independently,
   including its assumed spectral shape if its two totals require one.
   For the Battarbee candidate, write the pitch-integrated SI prefactor
   as `π² |q_i|B/(ρ v_A)` and the resonance frequency as
   `|q_i|B/(γ m_i)`. Document the background mass density and the
   resonant species mass separately. If a Kolmogorov range is proposed,
   normalize over the physical spectrum in the declared measure. The
   physics owner must choose the source of the low-k shape below the
   break, the frame and propagation or advection speed for converting
   frequency to wavenumber, and the physical lower edge. Freeze these
   and the upper support with provenance before integrating over bins.
   Battarbee's frequency diffusion supplies an illustrative 1 mHz
   breakpoint at 1 AU and a high-frequency Kolmogorov range. It leaves
   the low-frequency spectrum for this deck unresolved. Using
   `k_b=2π f_b/|V|` gives 1.26 × 10⁻⁷ m⁻¹ at 50 km/s and
   1.40 × 10⁻⁸ m⁻¹ at 450 km/s. A hard cutoff at those illustrative
   breaks changes the v1 shell's integrated rate by a factor of 4.33.
   Full coverage on the compiled grid requires the entire selected
   physical support to fit inside `[10⁻⁸,10⁻²] m⁻¹`. Truncation at
   a grid edge is a physical choice that needs review.
   [Battarbee et al., §§2 and 2.3](https://arxiv.org/html/1303.4340v1#S2.SS3)

   Freeze the accuracy domain of any linear-pitch reconstruction.
   The condition `|3M_l/C_l|≤1` establishes nonnegative density.
   Admission also requires a bound on the reconstruction error in
   Eq. (10), per populated bin and for the integrated rate. Use a
   direct comparison over the admitted population family or derive
   an error bound from higher pitch moments and regularity conditions.
   Accumulate those moments with the same count weights, speed shells
   and time exposures as `M_l`. Test the sign wherever the reference
   rate is separated from zero by its numerical uncertainty.
2. Audit the pitch-resolved estimator term by term. Before clamps, a
   nondegenerate record in cell c contributes the following displayed
   expression in the current source, with `Kσ = v_parallel − σ v_A`.

       δGσj = 2π (π² Ω₀²/B²) [w p² v / (2 Δln p V_c)] f_c Kσ / k_j
       f_c  = |path in cell c| / |path of this record|

   Taking w as particle count, p in kg m/s and B in tesla yields
   `[Ω₀²/B²] = C²/kg²`, `[p²v/V_c] = kg²/s³` and
   `[Kσ/k_j] = m²/s`. Thus this raw expression has units
   C² m²/s⁴. The spectral manager uses a finite G directly in
   `exp(2 G Δt)`; the integrated manager uses
   `Γσ = Δln k Σ_j k_j Gσj` in that exponent. Both exponents require
   dimensionless arguments. Reconcile the prefactor, units, momentum measure,
   spectral measure and time averaging against the source law. Record an
   unresolved normalization if that derivation cannot be made.
3. For a branch defined as a sum of magnetic bin energies with individually
   frozen inverse-time rates, use the exact identities below as reference
   self-checks. The instantaneous expression requires positive branch energy.

       Eσ(t) = Σ_j Eσj(0) exp(2 γσj t)
       Γeff(0) = [Σ_j Eσj(0) γσj] / [Σ_j Eσj(0)]

   Use one populated bin, a constant rate over unevenly spaced-in-k centers
   and two unequal energies with distinct rates. These cases distinguish a
   rate averaged over wave energy from an unnormalized integral over k.
   Determine from the adopted integrated closure exactly when either
   identity provides a cross-representation prediction.

   Specify the physical spectrum as an input independent of the grid.
   For the first deck require full coverage of its support. Any proposed
   exterior reservoir must contribute to the physical branch total and
   carry its own energy accounting. Use a zero-rate reservoir only after
   establishing zero transfer on its support. Populate the resolved bins
   by exact integrals of the same initial spectrum as the integrated
   branch. Check both the read-back bin weights and their reconstructed
   initial slope before comparing histories.

   In the current integrated implementation, each unclipped deposit's
   `1/k_j` cancels the `k_j` in the branch sum, up to rounding. The
   branch source still depends on whether a resonance lies inside the
   admitted band and on the particle and cell factors in item 2. For the
   same admitted, unclipped records its value is independent of bin
   assignment and of the distribution of wave energy across bins.
   The per-record exponent cap can break the bin-assignment invariance.
   For the representability check, keep the source records and positive
   branch total fixed. Place all resolved energy in bins with zero rate.
   Choose a fixed integrated spectral shape with a nonzero projected
   rate. The resolved initial slope is exactly zero. The integrated
   case predicts `dE_B/dt = E_B Γᴱ_int` with
   `Γᴱ_int = Σ_j s_j Γᴱ_j ≠ 0`. In the v1 shell reference a 1 J
   branch gives `+1.65319 × 10⁻⁸ J/s` for the fixed shape and
   zero for the off-resonance placement. Recompute the signed value for
   the reviewed shape and evaluate both slopes before transport, cascade or
   reseeding. The two initial spectra deliberately differ so the fixture
   tests which spectral information the two branch totals can represent.
4. Derive the residence and host-step normalization. Compare one physical
   path to the same exposure divided into two unequal mover intervals and to
   a segment crossing with known in-cell durations. A record's in-cell
   fraction is normalized to that record. Decide from the rate law how the
   interval duration enters a host-step average. Repeat a particle as two
   coincident half weights and vary cell volume at fixed count and at fixed
   density. Freeze the predicted signed response, including zeros. Record
   raw values and activation counts for the per-record exponent limit
   (0.05), manager limits, subcycling, floors and discarded sources. Require
   zero interventions in the weak-transfer rate test. Exercise the limits
   separately in a declared capacity case.

## 5. B6.4 — Derive energy exchange and transport reference budgets

Decode wave and particle states independently at the same stage and in
the same frame. Use each particle's actual mass, count weight and velocity.
For p = γmv, a cancellation-resistant expression for single-particle
kinetic energy is `K(p) = p²c² / (sqrt(m²c⁴ + p²c²) + mc²)`. Use adequate
precision for the pre/post difference. For an exchange-only closed cell,
the reference residual in joules is

    R = Σ_i w_i [K_i(after) − K_i(before)] + 2 Σ_σ,j ΔE_B,σj .

In integrated mode the wave sum runs over the two branch totals. Derive
the variance view independently as `δB² = 2 μ₀ Σ E_B/V`. In an open
control volume subtract signed **net total energy into the volume** from R.
List particle and wave face fluxes, work on the system, injection, dissipation
and enforced boundary changes as applicable. Use per-branch or per-bin
particle attribution from isolated transfers or separately tagged increments
when multiple transfers touch the same particle. Never charge its entire
step change to each bin.

For a whole-line ledger, start the scored interval after initialization
and seed readback. Take an authoritative before/after snapshot around
each right-boundary enforcement in that interval on the last segment's
owner. With Q02 magnetic storage the signed external work in total wave
joules is

    Q_right,restore = 2 Σ_restores Σ_j [E_B,−,j(after) − E_B,−,j(before)] .

Use the single backward branch total in integrated mode. A positive
overwrite supplies energy and a negative one removes it. Subtract this
term once from the whole-line residual, along with any separately
measured net physical face flux expressed in total energy joules. For the
interior ledger the last segment's overwrite lies outside the control
volume. Any energy that
subsequently enters the scored region is measured at its faces.

In resolved mode the adapter's `particleExchangeJ` currently sums the
change in native magnetic joules across the entire source-manager call,
including any restore inside it. Use the immediate pre/post-restore
readback to remove that magnetic contribution when attributing the
manager's wave change to particles. Count the restore only once, on the
owner, even if the resulting data are later gathered. Include an
enforcement witness with a nonzero signed overwrite so a ledger that
omits it fails.
[Adapter source and boundary ledger](../../turbulence_production_adapter.cpp#L308)

Both legacy managers request a particle transfer equal to the negative of
the stored wave increment. Follow this request through recipient allocation,
division by each count weight, kinetic floors, capacity checks and buffer
writes. Compare the request, accepted change, rejected amount and final
readback separately. In the integrated branch overload, inspect the
`Wsum² < 10⁻⁶⁰` and individual `wi_s² < 10⁻⁶⁰` exits for
`wi_s = w p² μ Kσ`. Each is equivalent in exact arithmetic to
an absolute weight below `10⁻³⁰`. With the witness constants and
the same particle mass in redistribution, the single-particle integrated
count-weight thresholds are about **214** for j = 15 and **2.2431 × 10⁶**
for j = 48. The resolved redistribution has a different aggregate
guard, `|Wsum| < 10⁻⁶⁰`, and rejects an empty or nonfinite sum.
Both paths also return for `|requested particle energy| < 10⁻⁵⁰ J`.
These are executable thresholds. In a fixture intended to observe an
integrated transfer, freeze count weights above the applicable guards with
margin, including after any weight split. Independently choose the volume
and step so the intended transfer clears the energy guard without
activating the per-record exponent cap (0.05), a manager clamp or additional
subcycling where applicable, as required in §4 item 4. Keep a smaller-weight
characterization case and record any dropped transfer when the same physical
population is represented with different weights. In resolved mode, the
single-particle j = 48 witness leaves deposition bin 46 empty of recipients
even above the weight guard. In integrated mode the same particle is eligible
for branch redistribution above its count-weight guard with the stated
witness inputs. Use the same-bin witness for the first bin-local energy readback.
An empty recipient list can return before writing a particle. Compare
the particle readback with the wave change attributed to exchange.
Construct single-branch growth and damping cases where
the reviewed law permits each, unequal weights, a floor-limited case and an
empty-recipient case. Choose a representable nonzero change whose predicted
factor-of-two signal exceeds the full readback error bound.
[Initialization](../../wave_energy_initialization.cpp) ·
[Native publication](../../turbulence_production_adapter.cpp) ·
[Integrated weight guards](../../wave_particle_coupling_kolmogorov.cpp#L1763) ·
[Spectral weight guard](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp#L936)

For the first B7 transport handoff, prescribe a profile and its exact
cell-integrated energy advected at signed speed σv_A along **B** in the fixed
uniform tube. Give wave fluxes through both measurement faces. For a varying
speed or area, derive the appropriate conservative equation, boundary flux
and reference integrals before releasing that deck. Document reflection,
cascade and external power terms individually for any broader claimed
domain. For B11 identify an independent physical benchmark, its observable,
applicable equation, inputs, uncertainty and provenance in the contract.
Keep the performance of the native model against that benchmark for B11.

## 6. B6.5 — Build the reference and freeze the fixtures

Implement a small reference generator under `srcSEP/validation/physics/`.
It should read a versioned SI input deck and reviewed constants and have no
dependency on production rate, selection, geometry, reduction or ledger
helpers. Keep an optional characterization of the current estimator separate
from physical expected values. Store expected inputs unrounded (hexadecimal
binary64 or round-trip decimals with decoding specified). For a boundary
case, classify the representable input using high precision and record its
distance to the boundary. Avoid assigning mathematical ties to rounded
neighbors. Record the interval of indeterminate results if the physical
input itself has uncertainty.

| Fixture family | Independent observable | Control that must change the observable |
|---|---|---|
| Signed resonance, support and polarity | Eligible IDs, signed branch, exact bin or empty set per particle and cell | Swap branches, select the approximate resonance in the discriminating case, or clamp an exterior mode into an endpoint |
| Absolute rate and exposure | Signed per-bin source and branch slope in SI, a wave-frame isotropic null, a mirrored-anisotropy sign flip on the same branch, exact zeros off support, and fixed-density and interval-partition invariance within derived bounds | Fix the rate sign to a branch, duplicate count weight, omit host-time weighting where required, or drop the spectral Jacobian |
| Estimator domain | Use populations with the same `C_l` and `M_l` and different higher pitch moments. Compare each estimator rate with the exact Eq. (10) rate, by bin and for the integrated branch, under the frozen accuracy bound. | Admit the counterexample using `|3M_l/C_l|≤1` alone |
| Physical spectrum and numerical grid (reference only) | Keep the physical spectrum and particles fixed. Change the numerical lower bound and include a physical cutoff inside a bin. Both grids must reproduce the same normalization and integrated rate to the frozen bound. | Apply the v1 bare `k^(-5/3)` normalization over each grid extent, ignoring the physical support, or omit a partial bin integral |
| Matched initial slope | Compare slopes using exact integrated and resolved seeds from the same physical spectrum, verified by pre-source readback. Preserve the 0.5 s v1 case as a slope-only check. | Substitute native center weights for exact seed weights, use an unweighted k integral or duplicate a bin-width factor |
| Representability | Put all resolved energy in zero-rate bins. With the same branch total and particle source, the resolved slope is zero and the integrated slope is the frozen nonzero `E_B Γᴱ_int` from its fixed shape. | Infer equal slopes from equal branch totals |
| Finite-time projection | With frozen rates, score the two histories independently. The expected difference must exceed the combined reference and readback error bounds. Freeze the maximum per-bin exponent in addition to the branch exponent. | Evolve both representations with the same branch-averaged exponent |
| Harmonic reduction | Start with equal harmonic energies. Compare the equal-mixture branch with the two independently evolved harmonics for odd, even and mixed pitch perturbations at fixed density. Score the initial slope and finite-step error. | Treat a matched initial slope as a matched history for unequal rates |
| Transfer and finite capacity | Initial/final particle kinetic and wave magnetic energies, paid and unpaid amounts, empty set, residual and sensitivity to crossing the native weight guards | Omit the magnetic-to-total factor, or report the requested transfer as the measured particle change |
| Publication and feedback | Branch totals, bin values and the predicted next-interval diffusion response under the admitted coefficient law | Use a stale density or erase a bin-specific effect where the law predicts one |

For the isotropic null, initialize a smooth pitch-independent distribution
in the selected branch's own wave frame and transform it to native
coordinates using the reviewed distribution and measure conversion. Repeat
the case in the other branch's wave frame and score its own rate. For the
mirrored pair, keep the field, branch, speed distribution and resonance
support fixed and reverse only the wave-frame pitch anisotropy. Build each
population on the same fixed, symmetric pitch quadrature nodes in the wave
frame at each frozen speed. Use deterministic particle count weights from
the quadrature weights and the prescribed distribution. Freeze the nodes
and weights before transforming the population to native inputs. A proposed
reference case for Eq. (10) is `F(v,μ) = F₀(v)(1 ± ε μ)` with
`0 < ε < 1`. Its pitch derivatives are opposite at every shared resonant
point. Use populated resonance bins and positive wave seeds, resolve the
reversal above the combined reference quadrature and discretization error,
and score the signed source before rate caps or redistribution plus the
initial seeded-wave slope.

For an estimator control, use a shell with `F_A=F₀(v')(1+0.1μ)` and
`F_B=F₀(v')(1+0.1μ−0.3P₃(μ))`, where `P₃(μ)=(5μ³−3μ)/2`. Both are
nonnegative and have the same density and first moment by orthogonality.
At `k=1.5a` the pitch derivatives in units of `F₀(v')` are
0.1 and −0.45 at both resonant pitches. With the v1
band and shape their projected initial rates also have opposite signs.
Retain this as a reference control and recompute the integrated results
if using the reviewed physical spectrum.

Use the [candidate review equations](B6_LEGACY_TWO_WAVE_CONTRACT.md) to
size two distinct finite-step controls. In the harmonic test, a mixed
distribution proportional to `(1+εμ+βμ²)/(1+β/3)` holds density fixed.
Require `1+εμ+βμ²≥0` on `[-1,1]`. Let `g₁` and `g₂` be the
two frozen fractional energy rates in s⁻¹, so each harmonic energy
evolves as `E_i(0)exp(g_i t)`. Freeze `cosh[(g₁−g₂)t/2]−1` as
the predicted relative gap for initially equal harmonic energies, and
require the proposed closure to stay inside its declared domain. In
the projection test, two equally weighted bins with
rates `0` and `2 Γᴱ_int` give about 0.5% history separation at
`Γᴱ_int t=0.1`. Use this as an operator fixture with prescribed rates.
For a coupled fixture, independently bound changes in the particle
distribution, bin energy, capacity and limiter activation before choosing
a time window. A large branch-level signal alone cannot establish those
conditions.

Self-test the generator with analytic one-particle/one-bin cases, a direct
integral or independently coded sum for a smooth distribution, unit
dimensions, symmetry, and a precision-doubling check. For each observable
freeze the absolute/relative bound, scale, rounding and summation
contribution, physical approximation allowance and discretization or
quadrature error. Use exact comparisons for IDs, counts and forbidden
transfers. Independently bound cancellation against the operands in joules.
Show that each negative control exceeds its allocated bound at the planned
inputs. These are deterministic, finite-size checks. If a later gate needs
sampling, predeclare the keyed seeds, uncertainty estimator, sample size,
power and runtime there.

Review and hash the deck, governing derivation, generator, generated values
and tolerances **before physical scoring**. Make verification a read-only
operation. Explicit regeneration produces a new version, old/new differences
and a reason for review. Candidate output can establish reachability and
reveal a defect; it cannot supply a missing expected value.

## 7. B6.6 — Native witness and implementation handoff

Run a short controlled diagnostic per representation through the native
host entry point, with a frozen seed and a trace sufficient to reproduce one
particle's path through two successive intervals or host steps as required
for publication. Exercise ordinary production rejection for unqualified
local evolution and the guard against a legacy write to an active
four-spectrum owner separately. Also exercise the fixed-grid check in
resolved mode. Save before/after state for guard tests. A helper-only call
cannot establish the native path. A diagnostic may expose a real mismatch;
retain both the expected and measured values, the first disagreeing stage
and the affected downstream claim. [Owner guards](../../polarized_wave_native_adapter.cpp)

Recommended implementation order and evidence:

1. **Source audit and decision packet.** Write the symbol/unit table and
   equation-to-discretization derivations. Return unresolved source,
   approximation, boundary or recipient choices to the physics owner. Work
   on fixture geometry, ledger decoding and independent formula self-tests
   can proceed while a growth-law decision is pending.
2. **Independent reference.** Deliver the reviewed contract, SI deck,
   reference generator, deterministic self-tests and checksum manifest.
   Specify a single command to reproduce and a separate command to verify.
   Add a bounded source target to the srcSEP makefile once implemented.
3. **Native probes.** Reuse the linked test registry and normal configuration
   path. Add read-only probes only where an operand is otherwise invisible.
   Isolate processes and record all physics switches, compiler, binary
   hash, source hashes, MPI/worker layout, RNG identity and runtime. Start
   with one rank. A short second partition can expose duplicate reduction;
   B10 owns the full decomposition and restart qualification.
4. **Evidence and review.** Keep small reviewed reference assets with source;
   place native manifests, command lines, raw pre/post data, controls,
   metrics and logs in a new campaign directory under
   `test_output/srcSEP/`. Require a named test-side assertion for each
   control. Keep setup failures (ERROR), unavailable prerequisites (SKIP)
   and measured mismatches (FAIL) identifiable. Publish separate integrated
   and resolved rows in STATUS with receipt paths. Register new test IDs
   through the project registry. CV10–CV12 keep their meanings and scalar
   IV06 retains its retired diagnostic status.

Proposed file layout for implementation:

| Location | Contents and consumer |
|---|---|
| `validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT.md` under srcSEP | Reviewed equations with source equation numbers, SI conversions, assumptions and decisions per representation. B7–B11 cite its version. |
| `validation/physics/b6_legacy_reference.py` and a versioned fixture/manifest beside it | Independent derivation inputs, explicit generation, read-only verification and self-tests. Include constants, input hashes, precise coordinates, memberships, rates, transfers and error bounds. |
| `test/`, the linked registry and `makefile` under srcSEP | A reference verification target and short native diagnostic selectors for the two representations. Run the existing CV regression target separately with `make -C srcSEP test-cv06-cv12-unit`. Preserve the original CV thresholds. |
| `test_output/srcSEP/<campaign>/b6/{integrated,spectral}/` | Configuration, build and run commands, input/reference digests, native trace, raw values, control outcomes and a per-representation result. Link the final receipts from STATUS. |

The first source-only implementation uses the fixed-support slab receipt
and `B6N01`. The historical source comparison reconstructs each raw
deposit from the current mover interval and compares the sum to the
pre-manager MPI reduction. It records the previous step separately, so
a stale contribution cannot be mistaken for a correct second reduction.
The case stages the reviewed shape in the interior and measures the
right-boundary restore separately. Its reports include a fixed-phase-space
coefficient query at both departures, under the same production provider.
[Run commands and trace fields](../../test/README.md#b6-legacy-two-wave-physics-reference-and-native-witness)

| Reproduced discrepancy | Handoff and failing regression |
|---|---|
| Integrated and resolved raw source has the legacy sign opposite the signed Eq. (10) expectation for the branch shell. In the forward 1 J case, the measured changes have magnitudes `1.280e−4` and `77.62` times the proton slab's projected change, respectively. The legacy source kernel uses `M=amu`, `Q=1.602e−19 C`, and `ρ=n⋅amu` in its Alfvén speed. Its mass and charge differ from the approved proton constants used for the physical reference and the native particle state. | **B8.** Retain the signed single-branch fixtures and the independent wave-frame isotropic null. Trace the `k_j Δln k` weighting and the use of species constants and density in `Ω`, `v_A`, bin membership and rate. Compare dimensional rates after review of the estimator and its accuracy domain. |
| The resolved source deposits outside the backward particle's recipient bin in `B6N01`. The 1 J integrated fixture has unresolved particle payments. The separate 5,000 J integrated fixture tests the historical half-payment above the represented `γ` conversion roundoff. | **B9.** Retain the precision-gated `Σ_i w_i ΔK_i + 2 Σ_j ΔE_B,j` regression and the spectral recipient trace. Exercise isolated same-bin growth and damping and both signs of boundary work with the reviewed exchange rule. |
| The legacy `Jokipii1966` coefficient reads branch totals. The resonance-derived B11 feedback target requires a compatible provider and a consistent exchange law. | **B9.** Review and qualify the provider and its energy moment, including the finite-band gap. Keep the B6 branch-total publication witness and the B11 frozen-wave scattering control. |
| The original two-rank runs replayed the first step's raw source in both representations. The integrated non-owner's pre-publication ledger missed the exchange. | **B10 workflow correction.** Clear consumed `G` on every replica and gather integrated owner energies before the stage ledger and core import. Retain per-rank ledger and fresh-source checks, and require an exactly zero reduction on a second step with zero new mover records. |

## 8. Exit and downstream decisions

| B6 closure evidence, recorded separately for each representation | Release condition |
|---|---|
| Physics decision | Dated approval identifies the source law, SI measure, sign, branch/band domain, rate projection, transfer budget, intended coefficient sensitivity and applicable benchmark. |
| Independent reference | Reviewed deck and generator reproduce their signed, dimensional results, edge classifications and energy budgets. All required reference self-tests and discriminating controls pass with frozen bounds. |
| Native inventory | The linked trace identifies the actual owner, rate producer and consumer, particle writes, publication, next coefficient read and guard results. Unreachable or missing essential steps are named and keep the affected native gate open. |
| Handoff | Each discrepancy has a reproducer, affected representation, proposed failing regression, and destination in B7 (transport), B8 (rate), B9 (exchange) or B10 (workflow). B11 has a specified independent benchmark. Any narrower admitted domain has a physical justification and explicit review. |

A representation can have an approved B6 reference contract and a failing
native implementation of that contract. Report both facts. The physical
reference law must be dimensionally complete. A missing mandatory reference
or an untraced required native path also keeps the corresponding B6 gate
open. The unresolved conversion of historical `G` into a physical rate is a
recorded B8 discrepancy once the native path and its operands are traced. With the
corresponding B6 gate closed, B7 and B8 can start independently. B9 needs
both, B10 follows B9, and B11 supplies the independent legacy verdict. B12
also requires the corresponding qualified four-spectrum path. No native
physical verdict follows from publishing this plan.

## 9. Closure proposal for review

Close B6 independently for integrated and wave-number-resolved storage.
Use the four release conditions in §8. The reference and its controls must
pass. The native audit must exercise each essential stage and account for
its result. Retain a native FAIL with its reproducer when the historical
implementation disagrees with the reviewed contract. Fixes and production
qualification follow their B7–B11 dependencies. Retain the original
two-rank fail-before traces alongside the passing MPI results and legacy
admission guards.

### 9.1 Record the physics decisions

The native proton mass and charge and the proton mass-density convention
were approved during implementation. The proton slab and AMU-based
receipts retain their original provenance. The narrower admitted scope
and approval of the following recommendations are recorded in §11.

1. **Scope and source law.** Adopt the signed pitch-dependent resonance
   of Battarbee et al. Eq. (10) as the basis of a specified two-branch
   closure. Use a homogeneous stationary proton plasma, a fixed straight
   tube, one seeded branch per run, FTE-Dmumu, and isolated small-amplitude
   exchange. Let σ denote propagation relative to **B** and η denote
   cyclotron harmonic. Specify the mapping for a line parallel or
   antiparallel to **B**, and make null and mirrored-anisotropy predictions
   separately in each branch's own wave frame. Express the source as
   `Γᴱ=d ln(E_B)/dt` in s⁻¹. Use the full pitch derivative and an
   explicit harmonic weight. Re-derive the units, polarization factors
   and any relativistic factors from the stated phase-space measure.
   Cross-check the factor and sign against the energy moment of the
   proposed quasilinear scattering law. Freeze the relativistic ordering
   of the weak-growth law and budget any discarded terms. The raw legacy
   `G` remains an executable diagnostic. Its unresolved conversion to a
   physical rate and the historical kernel constants are B8 handoffs.
   [Source equation and the separate streaming approximation](https://arxiv.org/html/1303.4340v1#S2.SS3)
2. **Frame and clock.** Store and audit particle and wave energy in the
   plasma frame. Evaluate the particle resonance in the selected wave
   frame with a documented boost and measure. For `U=σv_A` and
   `γ_A=(1−U²/c²)^(−1/2)`, a nondispersive mode has `k'=k/γ_A`.
   The local change of time is `dt'=γ_A(dt−U dz/c²)`. Along a wave
   characteristic `dz=U dt`, giving `dt'=dt/γ_A`, while a particle record uses its own
   signed along-field displacement. Derive the wave fractional rate
   on the host clock along its characteristic and document the magnetic
   energy and band-measure transformation for that constant boost.
   Separately specify the
   equal-time cell volume, phase-space Jacobian and occupancy measure
   used to reconstruct the wave-frame distribution from weighted
   particle records. A duration transformation alone does not supply
   that density. Recommend an exact independent mapping for this uniform
   deck. Any approximation in the proposed native rule needs a bound
   on rates, edge identities, exposure and ledger operands before review.
   Test equal-time count density, the transformed isotropic null and
   unequal interval subdivision, including a two-cell crossing.
3. **Spectrum and harmonic scope.** Freeze the candidate spatial slab
   shape on `[2e−8, 8e−7] m⁻¹` with bendover length `10⁷ m`, in the
   plasma-rest spatial angular-wavenumber measure. The shape is sourced
   and the finite support is prescribed for this controlled deck. Use
   exact clipped integrals at initialization. Resolved bins evolve their
   own magnetic energies with the declared within-bin reconstruction.
   Integrated storage uses the fixed normalized shape and its weighted
   rate. The `|Γᴱ_int t|=0.01` history is an operator-only comparison with
   the particle distribution and rates frozen. It requires about `2.01e−2 J`
   of total wave gain for the 1 J integrated growth fixture. Flattening the
   two accessible pitch intervals can supply only `9.55e−4 J` total.
   A coupled native run uses the separate gap-limited budget in §9.4.
   Equal initial harmonic energies may be represented by one
   branch for the first finite-time score when the two harmonic rates
   agree throughout the scored interval. Use the even/mixed pitch tests
   and the `cosh[(g₁−g₂)t/2]−1` history error as controls for leaving
   that domain. An extension to unequal rates requires a reviewed bound
   or physical mixing model. The published 1 AU spectrum requires a
   separate coverage and dispersion contract. [Slab provenance, support and dispersion limits](B6_LEGACY_SPECTRUM_PROPOSAL.md)
4. **Estimator accuracy and coefficient scope.** Start with prescribed
   distributions known to be linear in pitch in each tested speed
   interval. Use a finite-width speed fixture as well as the analytic
   monoenergetic shell. Check the exact rate by bin, branch projection
   and sign, with a separately budgeted speed discretization error.
   The equal-`C_l,M_l` higher-moment counterexample must fail any proposed
   admission by positivity alone. For a wider population, one sufficient
   bound is to certify a pointwise bound on `|∂_μ(F−F_rec)|` over the
   resonant pitches, integrate it against the nonnegative resonance
   weight in Eq. (10), and project the resulting per-bin bounds with
   the positive spectral weights. Alternatively certify rate errors
   directly against independent evaluations over the admitted family.
   Freeze the error budget and its method of enforcement. Two moments
   alone cannot furnish the certificate. The first native publication
   claim is branch-total coefficient publication through the native
   `Jokipii1966` provider. A
   bin-sensitive scattering claim requires a separately reviewed
   coefficient law and test. B8 must extend the admission test or
   demonstrate that a later feedback interval remains admissible, since
   an initially linear pitch distribution can evolve higher moments.

### 9.2 Specify an independently testable finite exchange rule

Use the approved magnetic storage convention and audit in the plasma
frame. With `μ_σ=σ p'_parallel/p'` and constant wave-frame momentum
`p'`, elastic scattering gives the following increments for a particle
of represented count `w`.

```text
ΔK_represented = w γ_A v_A p' Δμ_σ
Δp_parallel,represented = w γ_A σ p' Δμ_σ
ΔK_represented = U Δp_parallel,represented
2 ΔE_B = −Σ_i ΔK_represented,i
```

First freeze a single-recipient oracle. Choose the connected pitch interval
containing the initial orbit and intersect it with the admitted resonance
support, the resolved bin where applicable, and any reviewed energy floor.
Let `μ_low` and `μ_high` be the reachable endpoints. In total joules,
the feasible growth and damping magnitudes are

```text
growth:  0 ≤  2 ΔE_B ≤ w γ_A v_A p' (μ_σ − μ_low)
damping: 0 ≤ −2 ΔE_B ≤ min(2 E_B, w γ_A v_A p' (μ_high − μ_σ))
```

Enforce the endpoint's admitted open or closed convention at exact
capacity. These bounds apply within one connected interval and a single
transaction. They give the kinematic capacity for this recipient.
The pitch-diffusion relaxation budget for a distribution in §9.4 is
a separate quantity. Capacity alone supplies no allocation rule.
For an isolated feasible request, the one-recipient oracle gives the
unique admissible pitch delta; confirm the encoded post-step state and
the magnetic and particle budgets. This manufactured transfer verifies
the transaction. Its request is not evidence for a growth rate.
[Wave-frame pitch scattering and plasma-frame energy change](https://doi.org/10.1088/0067-0049/207/2/29)

Recommend the following bounded initial policy for approval.

- Count particle density and transfer weights once. Take the union of
  supported orbits for integrated eligibility, projected over its fixed
  shape. Use the same branch and bin definition for source and exchange
  in resolved mode. Freeze a symmetric same-bin orbit and a discordant
  witness with margins to the nearest edges.
- Return zero net wave source for a population isotropic in the scored
  branch's wave frame. The pitch diffusion operator can still scatter
  individual particles in that population.
  With no resonance or zero wave power, stimulated exchange is zero.
  A nonzero attempted
  transfer with no eligible recipient or with insufficient capacity
  returns a typed `Unresolved`, including both requested and available
  amounts. Publish neither a partial particle write nor a partial wave
  write. Exercise exact capacity and binary64 neighbors on either side.
  Record the zero-new-source step and require no replay. This is a
  bounded rejection policy for the first legacy closure. General
  multi-recipient allocation and continuation across spectral interfaces
  require their own reviewed rule before B9 can qualify those cases.
- Verify with unequal represented counts using independent isolated
  transfers and with a coincident split of a constant state. Freeze the
  intended invariance of weighted sums before testing. Resolve all
  intended nonzero payments above the readback bound. Preserve the
  current `64 ε w m c²` precision gate for characterization of the
  old γ conversion; derive a fresh operand-based bound for the proposed
  stable map and its encoded native readback. Detect magnetic factor-one,
  double weighting, wrongly selected recipient and partial commit in
  separate controls.
- Record signed right-boundary overwrites separately from exchanges and
  physical face flux. For the first B7 handoff prescribe a compact wave
  profile and independent cell averages advected at `σv_A` on the fixed
  tube. Freeze the center-grid bin convention and the reference incoming
  spectrum. Use owner readback and a whole-line boundary receipt where
  the manager enforces a reservoir.

The dated Q04 approval in §11 selects a typed stop for this bounded
verification case. A production continuation and any finite-particle
fluctuation law have separate review. The Track A transaction follows its
own qualification.

### 9.3 Implement and verify the remaining B6 evidence in order

| Order | Work and acceptance evidence |
|---|---|
| 1. Review and freeze the decisions | Record the approvals in the contract, including proposed scope, source and scattering normalization, frame and clock, finite capacity, and B11 benchmark. Tag each pre-existing receipt with its scope. Set the expected numerical error and approximation budgets before scoring against native output. |
| 2. Finish and self-test the independent rate reference | Derive an independent frame/clock and path-exposure evaluator. Exercise both signs of anisotropy and a wave-frame isotropic null on each fixed branch. Include field polarity/line reversal, the resonance gap and exact edge policies. Compare one constant-state interval with unequal subdivisions, cross a known cell face, split coincident weights, and vary volume at fixed count and at fixed represented density. Require the direct SI rate, signed bin/branch support and exact expected zeros. Retain matched slab seeds, grid invariance and off-resonance representability. Keep the finite-time histories as tests of the wave operator with the distribution and rates frozen. Verify their signed budget against the independent gap-limited receipt before selecting a coupled window. |
| 3. Finish the independent exchange and publication references | Build the feasible, empty, boundary, limited, and one-sided capacity oracles in §9.2. Check weight invariance, wave-frame elasticity, both signed energy ledgers, and a stationary zero-transfer control. For the native branch-total provider, choose a changed-energy fixture that rejects a stale coefficient read and retain the resolved backward zero-change control. Derive the B7 characteristic and boundary accounts independently of the native projection. |
| 4. Complete the essential native audit | Keep the original B6N01 source, reduction, owner and readback receipts and the precision-resolved 5,000 J integrated half-payment. Add a linked resolved case that reaches an eligible same-bin particle and actually writes a measurable kinetic-energy change. The §3 `j=15` orbit is the starting point for sizing; preflight its accepted momentum, pitch, bin, weights, finite capacity and limiter state before freezing. Keep the existing supported discordant-bin witness. Observe actual mover records through a declared cell/interval split, pre-manager source, pre/post particle and wave state, publish and next coefficient read. Archive paired owner/non-owner ledgers, signed restores and all available guard results. If a same-bin or other essential path cannot be exercised, name the capability gap and keep the corresponding B6 gate open. |
| 5. Verify and publish the two closure records | In a fresh campaign, rerun read-only reference verification with named controls, native trace cases, admission/owner guards, and CV06–CV12. Use independent precision/order refinement, stable increments and an operand-based error budget. Report native PASS, FAIL, SKIP or ERROR exactly as observed, qualified by the scope of the run. Bind equations, deck, expected results, tolerances, source/build identity, commands, layouts, seeds, rank traces and reports by hashes. For each representation require all four §8 conditions, record every discrepancy and handoff, and record B6 closure only after review of that evidence. |

Reuse the slab receipt's `2e−11` quadrature agreement and `1e−12 J`
operator readback numbers only for the existing fixture and observables.
Derive separate bounds for new frame, exposure, capacity and encoded
exchange checks. Use exact assertions for discrete bin membership, owner
identity, and prohibited changes. Choose resolution, exposure and precision
so each claimed negative control changes its named observable by more than
its entire error budget. A larger seed that changes the mover's scattering
is a separate case. Keep the original evidence immutable and attach the
recipe for each new receipt. Keep routine tests bounded and time any
extended comparison before scheduling it.

### 9.4 Select the independent B11 benchmark at B6

Recommend a homogeneous single-branch smooth-shell kinetic benchmark
in the approved nondispersive regime. Freeze an input specification and
the independent solver design during B6. For the first version, use the
approved uniform proton background and fixed physical slab support and
the 1 J small-amplitude seed. A proposed smooth speed profile is
`F₀(v') ∝ exp[−1/(1−x²)]` for `|x|<1` and zero outside, where
`x=(v'−2×10⁶ m/s)/(2×10⁵ m/s)`. Normalize in `d³v'` to the deck's
represented SEP density. Use separate `F₀(v')(1±0.2μ_σ)` populations
in each branch's own frame. Exclude shock, reflection, cascade and
boundary work in the measured region. Freeze the profiles and scoring
window before seeing linked residuals. Use the signed kinetic resonance
integral for the analytic initial slopes.

**Native scoring in stages.** Keep the resonance-derived feedback
benchmark. The native legacy `Jokipii1966` configuration reads branch
totals. It supplies neither the benchmark's finite-band harmonic
resonance nor a demonstrated matching energy moment for Eq. (10).
For the first B11 evidence, compare the initial slopes after B8 qualifies
the source. Use `Jokipii1966` in the frozen-wave scattering control with
its own fixed-coefficient reference. In the exchange-off control require
zero exchange writes and ledger entries under the declared switches.
Record coupled native feedback as `SKIP / capability unavailable` until
B9 qualifies a reviewed resonance-derived provider and its matching
wave–particle energy exchange. The branch-total publication trace
remains required in B6. Initial slopes and control passes supply partial
B11 evidence, and the full B11 verdict remains open until the coupled
benchmark can be scored. [Native coefficient selection](../../util/sep_b6_native_validation.cpp) ·
[Native coefficient laws](../../coefficient_providers.cpp)

**Independent feedback target.** Solve conservative wave-frame pitch
diffusion at fixed wave-frame momentum using the reviewed
resonance-derived coefficient and zero pitch flux at the admissible
boundaries. Evolve the wave energy and check that the diffusion moment
and wave source agree in total energy under the same frame and harmonic
conventions. Derive both prefactors before comparing them. Refine pitch,
speed, wavenumber quadrature and time independently. Resolved scoring
uses per-bin histories and the common-support total. Integrated scoring
uses the fixed-shape branch evolution. Both score particle streaming and
the signed total-energy balance. [Wave source and pitch diffusion, Eqs. (7)–(10)](https://arxiv.org/html/1303.4340v1#S2.SS3)

**Gap-limited window.** The monoenergetic receipt has
`μ_gap=a/k_hi=0.29933186` using its leading-order `k'=k` convention.
Both connected pitch intervals conserve their own population. If
`P_0(μ)=(1+sεμ)/2` with `s=±1`, replacing the distribution on each
interval by its own mean changes the first pitch moment by
`−s ε(1−μ_gap)^3/12`. Multiplying by `n_SEP V γ_A v_A p'` gives the
signed particle kinetic-energy change. The receipt verifies the result
by separate quadrature for each propagation branch and each sign.
At complete relaxation, the growth fixture can supply `9.55e−4 J`
total, or `4.78e−4 J` magnetic. The mirrored damping fixture can transfer
the same magnitude in the opposite direction, below its available wave
energy. Full pitch isotropization would require transport across the
gap and would give a scale about 11.6 times larger. The integrated
frozen-distribution history demands about 21 times the accessible
growth budget. [Proton slab receipt](b6_legacy_slab_candidate.json)

The shell's budget divided by its initial integrated growth slope in
total-energy units gives a window-sizing scale of about `8.75e3 s`.
The independent time-dependent reference determines the actual
relaxation. Start below the sizing scale for the
monoenergetic deck and target a change smaller than `4.78e−4` of its
1 J seed, with margin for uncertainty. For the smooth-shell benchmark,
recompute each speed's accessible absolute-pitch interval
`[a/k'_hi, min(1,a/k'_lo)]` and signed budget using the approved frame
mapping. Integrate over the normalized speed profile, recheck the
bin-specific and particle capacities, and freeze the final window after
an independent sizing run. Require a detectable change in streaming
and a detectable wave increment inside the available budgets, amplitude,
harmonic and estimator limits. If the allowable window cannot resolve
feedback, revise the benchmark or widen the qualified estimator domain
before scoring.

As an external comparison for a later overlap case, Bai et al.
report resolved spectral growth and early pitch relaxation in periodic
MHD-PIC. Their drift distribution, mode spectra, reduced light speed,
phase randomization and high-k numerical damping must be accounted for
before using their numerical values. [Independent MHD-PIC study, §§III–V](https://arxiv.org/html/1902.10219)

B6 needs the specified benchmark, its applicability and an independent
reference design. B11 owns execution and the physical verdict. Preserve
the current B7 centered-grid discrepancy, B8 sign, normalization and
kernel-constant differences, B9 half-payment, recipient mismatch and
missing compatible scattering provider, and B10 stale MPI
sources and integrated non-owner ledger failure in the corresponding
handoffs. The [latest linked witness](../../../test_output/srcSEP/b6-exchange-review/results.json)
and [development status](../../STATUS.md) give the starting evidence.

## 10. Closure implementation and evidence for review

The 2026-12-01 implementation request applies to the stationary proton
reference and the separate historical native trace. The source and
particle-energy equations, frame and clock mapping, and bounded
single-recipient policy are recorded in the [implemented contract](B6_LEGACY_TWO_WAVE_CONTRACT.md#6-implemented-closure-reference).
The typed refusal belongs to the independent B6 oracle, with continuation
and a coupled production provider assigned to B9. The four-spectrum
owner admission guards form part of the native evidence.

| Release condition | Integrated | Wave-number-resolved |
|---|---|---|
| Physics decision and scope | Uniform proton, separately seeded nondispersive branches, signed Eq. (10), branch-weighted fixed slab shape, branch-total coefficient publication. | Same proton, directional and clock conventions, with clipped exact slab seed per bin and the separate rate and exchange account per bin. |
| Independent reference | Host/branch measures, mirrored and null populations, unequal residence, count and volume scaling, weighted SI rate and finite transfer budgets. | Same frame and transaction checks, with per-bin SI rates, half-open internal edges, open/closed capacity limits and a matched pitch-diffusion energy moment. |
| Essential native trace | Original two-step source/publication, precision-resolved 5,000 J half-payment and a new linked single-step interior face crossing. | Original discordant-bin trace, signed boundary restore and both signed bin-15 particle writes with an independently reconstructed unclamped historical wave increment. |
| Historical discrepancies and future benchmark | B7 grid ownership, B8 signs and units, B9 half-payment/missing compatible provider, B10 stale G and the integrated non-owner ledger. | B7 centered projection, B8 signs and normalization, B9 discordant-bin and half-payment/missing compatible provider, B10 stale G. |

The smooth shell's signed branch rate has magnitude `5.50296e−8 s⁻¹`.
The two integration routes agree to `1.70e−14` relative at worst across
13 resonant bins. The 64-speed-cell reconstruction certifies the branch
sign and 12 of those bin signs against its conservative envelope. B8
must refine or otherwise qualify the remaining bin before claiming a
reconstructed source sign there. The smooth relaxation budget is
`9.63184e−4 J` total. Its initial-slope sizing scale is `8.75150e3 s`.
For B11 use analytic initial slopes, and use `0.5 s` only as a source
readback trial at frozen distribution and rates. The feedback window and
scoring uncertainty require the qualified B9 provider and an independent
time-dependent preflight under §9.4.
[Independent closure receipt](b6_legacy_closure_candidate.json)

The one-rank crossing measured about `0.1250 s` and `0.3750 s` of
exposure in the two cells. The resolved bin-15 cases measured magnetic
changes of opposite signs and magnitudes `1.36e−5 J` and a kinetic payment
close to `−ΔE_B` in both directions. The `+2ΔE_B` ledger records the
deficit for the B9 regression. The original two-rank cases preserve
fail-before evidence for the B10 source lifetime and ledger corrections.

## 11. Closure decision, 2026-12-02

The user signed off on all four §8 items for both legacy representations.
The decision applies to the uniform stationary proton reference in a fixed
straight tube, with FTE-Dmumu, one separately initialized branch per case,
and the declared small-amplitude nondispersive scope. The linked historical
diagnostics include separate amplified transfer and boundary witnesses.

1. **Source law and scope.** Accept the signed Eq. (10) reference, SI
   normalization, frame and clock transformations, finite physical slab
   support, and the equal-harmonic limits in the contract. Integrated
   storage uses the fixed-shape energy-weighted branch rate. Resolved
   storage uses the clipped-bin rates and exact initial seed integrals.
   The native `Jokipii1966` publication witness scores branch-total
   coefficient readback. [Approved equations](B6_LEGACY_TWO_WAVE_CONTRACT.md#6-implemented-closure-reference)
2. **Finite exchange under Q04.** Accept the bounded single-recipient
   oracle with wave-frame elasticity and `ΔK_particles+2ΔE_B=0` in the
   host plasma frame. Damping is limited by both the available total wave
   energy and the particle's upward pitch capacity. An infeasible
   nonzero request returns `Unresolved` before either state is written.
   B9 owns allocation among multiple recipients and continuation beyond
   the bounded oracle. [Finite exchange rule](#92-specify-an-independently-testable-finite-exchange-rule)
3. **Reference and native evidence.** Accept the frozen inputs, bounds,
   negative controls, and linked traces. The independent smooth-shell
   reference has 13 resonant bins. The 64-speed-cell reconstruction
   certifies 12 of their signs, with the remaining bin handed to B8.
   All 15 native witnesses passed after the MPI fixes. All four layout
   comparisons passed and the nine original one-rank traces remained
   byte-identical. [Closure receipt](b6_legacy_closure_candidate.json) ·
   [Native evidence](../../../test_output/srcSEP/b6-mpi-fix/native/results.json)
4. **Downstream handoffs and benchmark.** Accept the documented native
   discrepancies and the staged B11 benchmark in §9.4. B7 owns transport
   and the centered-grid projection. B8 owns the historical source
   sign, constants, units and estimator accuracy. B9 owns the half-payment,
   recipient mismatch and compatible scattering and exchange path needed
   for the coupled B11 feedback score. B10 retains the MPI fail-before and
   post-fix evidence and covers restart and broader layout qualification.
   [Benchmark design](#94-select-the-independent-b11-benchmark-at-b6)

| Legacy representation | B6 disposition | Linked witness evidence |
|---|---|---|
| Integrated | **CLOSED** | Five one-rank and three two-rank witnesses pass, including crossing, amplified exchange and empty-source controls. |
| Wave-number-resolved | **CLOSED** | Four one-rank and three two-rank witnesses pass, including both bin-15 transfers, the discordant bin and the empty-source control. |

The independent closure receipt SHA-256 is
`b9bb457786668e0f69d73facf0ae1d34fc6bc14878b739bfcbc8da88c7c7022d`.
The native campaign executable SHA-256 is
`b8017c76944706a773ade9f0ae6b24793163b4e79726a1ef3b3a226b4115fe03`.
The [campaign provenance](../../../test_output/srcSEP/b6-mpi-fix/provenance.json)
binds the source, tests, and reports. B7 and B8 are now ready to start
independently under the roadmap. The physical benchmark verdict is issued
at B11 and the paired verdict at B12.
