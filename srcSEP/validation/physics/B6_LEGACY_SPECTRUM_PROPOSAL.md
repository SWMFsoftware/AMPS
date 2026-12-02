# B6 proposal for the legacy two-wave magnetic spectrum

**Proposed for physics review, 2026-12-01.** Use a published slab spectral
shape on a deliberately specified finite band for the first controlled B6
deck. The same shape and support define both the integrated closure and
the resolved initialization. Keep the published 1 AU parameter set as a
separate reference for assessing the energy missing from the legacy grid.
[B6 implementation plan](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md) ·
[Candidate rate contract](B6_LEGACY_TWO_WAVE_CONTRACT.md)

## 1. Physical source and spectral frame

Hussein and Shalchi (2016) give a **spatial parallel slab** spectrum in
Eq. (7). Its energy-containing range approaches a constant as
`k∥ ℓ → 0`, its inertial range approaches `k∥^(−5/3)`, and its
dissipation range joins continuously to a power law. The paper
separates the spatial spectrum from its temporal correlation and models
the turbulent dynamics with empirical correlations. B6 borrows the
spatial shape. Assigning that same normalized shape to two
counterpropagating, nondispersive Alfvén branches with `ω=v_A k` is
a controlled-deck assumption. The two branch magnetic energies are
specified independently.
[Hussein and Shalchi, dynamical correlation and Eq. (7)](https://iopscience.iop.org/article/10.3847/0004-637X/817/2/136/pdf#page=2)

Declare the input `k = |k∥| > 0` to be **spatial angular wavenumber**
in m⁻¹ in the rest frame of the background plasma. The first deck has
stationary plasma, and the branch sign `σ` gives the propagation
direction along the magnetic field. Use the published spatial dependence
on `kℓ` directly. Thus the characteristic bendover wavenumber is
`1/ℓ`, while the wavelength of a mode is `2π/k`. The planning
calculation uses the same wavenumber in the v1 wave-frame resonance at
leading nonrelativistic order. For parallel nondispersive waves with
`k∥=σk` and `ω=v_A k`, a Lorentz boost by `σv_A` gives
`|k'∥|=k/γ_A`, where `γ_A=(1−v_A²/c²)^(−1/2)`. At
`v_A=50 km/s` the fractional shift is about `1.39×10⁻⁸`.
Freeze the wave-number and rate-clock conventions before linked
scoring. The parallel wave-number correction alone supplies no bound
on the particle distribution or the ledger transformation.

Battarbee et al. (2011) remain the source of the candidate growth
integral in Eq. (10). Their 1 mHz parameter in Eq. (6) sets the
high-frequency behavior of a phenomenological diffusion model. It
supplies neither a B6 spatial low-k shape nor the longest wavelength.
Their conversion for forward propagation uses `V=u_sw+v_A`. For
illustration, `2π f_b/V` gives `1.25664×10⁻⁷ m⁻¹` at 50 km/s
and `1.39626×10⁻⁸ m⁻¹` at 450 km/s. Any later frequency-based
deck needs its measurement frame and along-field conversion specified
for each branch.
[Battarbee et al., Eqs. (1) and (6)](https://www.aanda.org/articles/aa/pdf/2011/11/aa17507-11.pdf#page=2) ·
[Battarbee et al., Eq. (10)](https://www.aanda.org/articles/aa/pdf/2011/11/aa17507-11.pdf#page=3)

## 2. First controlled deck

Use the following prescribed initial mode population for a straight,
uniform tube and an isolated source step. These are proposed test
parameters. The literature supplies the smooth shape and inertial
slope. The numerical values of the bendover scale and finite support
define the controlled setup.

| Quantity | Proposed value | Role |
|---|---:|---|
| Bendover length `ℓ` | `1.0×10⁷ m` | Puts `k_b=1.0×10⁻⁷ m⁻¹` between the low edge and the shell's first resonance. |
| Physical lower edge `k_lo` | `2.0×10⁻⁸ m⁻¹` | Prescribes a longest wavelength of `3.142×10⁸ m`. The band includes the bendover, with `S(k_lo)≈0.968` and `S(1/ℓ)≈0.561`. |
| Physical upper edge `k_hi` | `8.0×10⁻⁷ m⁻¹` | Includes the shell's rate maximum at `4.177×10⁻⁷ m⁻¹` and samples both sides of that maximum. |
| Inertial index `s` | `5/3` | Applies to energy per unit **linear** k. |
| Magnetic energies | `1 J` in the scored branch, `0 J` in the other | Run one case per direction in the v1 `10¹⁵ m³` cell. Reserve unequal positive branch seeds for the joint case. |

Treat both band edges as fixed fixture inputs and reject a numerical
grid that fails to cover them. The bounds specify wave content
independently of the cell size, cap positions, and the spectral grid.
For the single 1 J magnetic seed,
`δB/B = sqrt(2 μ₀ E_B/V)/B ≈ 0.01003`. Bound finite-amplitude
and particle-feedback effects before extending the deck to a coupled
test.
[V1 background and shell inputs](b6_legacy_fixture.json)

The controlled deck scores the **nondispersive** law. The cold
parallel Hall-MHD estimate gives a scale for the dispersion omitted by
that law. In SI the Hall coefficient is
`η_H=B/(μ₀ n e)=v_A d_i=5.18271×10⁹ m²/s` for the v1 background,
where `e` is the proton charge magnitude and `d_i=v_A/Ω_p`.
With `x=k η_H/v_A=k d_i`, the positive phase-speed magnitudes satisfy
`v_ph/v_A = sqrt(1+(x/2)²) ± x/2`. At `k_hi`,
`x=0.0829233`, giving `0.95940 v_A` for the ion-cyclotron
polarization and `1.04232 v_A` for the whistler polarization.
Their phase speeds differ from the ideal value by about −2.03 and
+2.12 km/s, respectively, or about `10⁻³ v'₀` for the shell.
The two polarizations then have different wave frames even in the same
propagation direction. Record the roughly 4% phase-speed shift at the
upper edge as a model limitation, outside the quadrature and readback
budgets. A bound on growth-rate error requires a dispersion-aware
reference with its own resonance, polarization, and energy conventions.
[Zier, Mayer, and Springel, Eqs. (12)–(13)](https://arxiv.org/pdf/2309.15907#page=3)

Let `S` be dimensionless and `C` have units m⁻¹. Set

```text
S(k) = [1 + (k ℓ)²]^(−5/6)   for k_lo ≤ k ≤ k_hi
S(k) = 0                     otherwise
C = ∫_(k_lo)^(k_hi) S(k) dk
P_B,σ(k) = E_B,σ S(k)/C
P_B,σ,ln(k) = k P_B,σ(k)
```

`P_B,σ` is magnetic J per m⁻¹ in the cell. `P_B,σ,ln` is
magnetic J per unit `ln k`. The normalization integrates to
`E_B,σ` and includes the energy below the shell's resonance.
Q02 gives total wave energy `2 E_B,σ`. The same factor applies
to the resolved bins.

For native centered log edges and bin interval `I_j`, take
`J_j = I_j ∩ [k_lo,k_hi]` and define

```text
f_j = (∫_Jj S(k) dk)/C
E_B,σ,j(0) = E_B,σ(0) f_j
Γᴱ_σ,j = (∫_Jj S(k) Γᴱ_σ(k) dk)/(∫_Jj S(k) dk)  for f_j > 0
Γᴱ_σ,int = Σ_(j with f_j > 0) f_j Γᴱ_σ,j
          = (∫_(k_lo)^(k_hi) S(k) Γᴱ_σ(k) dk)/C
```

Treat an empty intersection as zero seed weight and zero initial
slope contribution. Use the candidate fractional **energy** rate
`Γᴱ` in s⁻¹ in both representations. The first matched-slope
diagnostic is source-only, with initialized particles and transport
disabled. Freeze the scored interior segment IDs. On those segments,
seed the scored branch by the integrals after the last native
initializer, then read every bin and both totals back through the
ordinary owner/publication path. Require zero energy in the unseeded
branch on those segments before and after the isolated source step.
The last segment retains the native backward-wave reservoir. Exclude
it from the matched-seed and empty-branch assertions, and log any
signed overwrite in a whole-line energy ledger. For later transport,
use the actual native boundary input in the reference or establish
that it cannot reach the scored cells over all substeps.
[B6 native seeding and handoff](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#2-b61--trace-the-executable-model)

## 3. Planning calculations and scoring design

The numerical planning values in this section use the historical AMU-based
inputs. The implemented [physical proton receipt](b6_legacy_slab_candidate.json)
uses the approved native proton mass and charge and `ρ=n m_p`. On the
128-center grid it gives `|Γᴱ_int|=5.462269659×10⁻⁸ s⁻¹`, a resonant
energy fraction of `0.2848527435`, and `t=1.830740814×10⁵ s` at absolute
exposure `0.01`. The forward and backward relative history excesses are
`1.418966890×10⁻⁴` and `1.400142557×10⁻⁴`, respectively.

Prepare the forward and backward cases separately. In each case
initialize the v1 linearly anisotropic shell in the wave frame of
the scored branch, with `v'₀=2×10⁶ m/s`,
`n_SEP=1 m⁻³`, and a nominal `ε=0.2` in branch-oriented
pitch. Transform that population to native inputs using the approved
measure and frame conventions. With `ρ=n M` from the v1 fixture,
`a=|q|B/(γ M v'₀)=2.4118137033×10⁻⁷ m⁻¹`, and
`A=π |q| B n_SEP v'₀ ε/(4 ρ v_A)`, the candidate gives
`Γᴱ(k)=A(a/k)(1−(a/k)²)` for `k>a`, and zero for
`k≤a`. Flipping `ε` reverses the sign of the reference rate.
Setting `ε=0` gives a null. For the existing legacy sign comparison,
use `ε_σ=σ|ε|`, so the candidate predicts forward growth and backward
damping in their respective fixtures.
[B6 signed candidate derivation](B6_LEGACY_TWO_WAVE_CONTRACT.md#2-directional-source-from-battarbee-eq-10)

A joint run starts from one shared native population. A shell
initialized in one wave frame is displaced by approximately
`2v_A` in velocity space in the opposite frame. At a fixed speed
that intersects the shifted shell, its support is at a pitch root.
The pitch derivative
contains a derivative of a Dirac delta, which requires a
distributional reduction of Eq. (10). For example, at leading
nonrelativistic order the original speed is
`s=sqrt(w²+U²−2Uwμ)` in terms of opposite-frame speed `w`,
pitch `μ` along the field and signed displacement `U`. Differentiating
`δ(s−v'₀)` at fixed `w` produces
`−(Uw/s) δ′(s−v'₀)`. Before scoring a joint run, freeze either an
analytic reduction with resonance Jacobians and endpoint terms, or a
smooth, finite-width speed profile with normalized phase-space
transforms and converged rate quadrature in both frames. The boosted
distribution is outside the linear-pitch exactness case. Both frames
must meet the frozen per-bin and integrated estimator error bounds.
[B6 implementation plan, §4](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#4-b63--derive-the-growth-rate-measure)

The controlled band gives `C=1.5316585867×10⁻⁷ m⁻¹`.
The initial branch energy fraction above the shell threshold is
`0.2825783013`. Composite Simpson integration in `ln k` with
the Jacobian `k` and 8192 subintervals per integration piece
agrees to the digits shown with eight-point Gauss–Legendre
quadrature on 512 equal linear-k panels per piece. Split the
rate integrals at `k=a`. On a log grid with `N` centers and endpoint centers
`k₀,k₁`, the edge with index `i` is
`k₀ exp[(i−½) ln(k₁/k₀)/(N−1)]`, for `i=0,…,N`.

The rate columns show the forward fixture with `ε_+=+0.2`.
Both columns reverse sign for the backward fixture with `ε_−=−0.2`.

| Reference grid, endpoint centers in m⁻¹ | Nonzero seed bins | Nonzero-rate seed bins | Projected rate (s⁻¹) | V1 grid-normalized control (s⁻¹) |
|---|---:|---:|---:|---:|
| 128, `[10⁻⁸,10⁻²]` | 35 | 12 | `5.4394397502×10⁻⁸` | `1.6531859863×10⁻⁸` |
| 173, `[5×10⁻⁹,2×10⁻²]` | 42 | 14 | `5.4394397502×10⁻⁸` | `1.0413791211×10⁻⁸` |

Both physical cutoffs split bins on both grids. The alternate grid
is for source-reference testing. The legacy native configuration
guards still require the compiled grid. Require the projected rates
to agree with the unpartitioned integral, with the quadrature and
rounding budget frozen from reference convergence before engine
scoring. Test the positive seed mask and clipped bin weights
individually. A wrong partial-bin weight can pass a total-energy
check after renormalization. The control uses the v1 bare
`k^(−5/3)` divided by its integral over each grid's endpoint-center
range. Its rate magnitude drops by 37.0% from the 128-center to the
173-center grid. Relative to the fixed-spectrum reference, the control
rate magnitudes are smaller by 69.6% and 80.9%, respectively.

The reference rate is specific to the controlled deck. At fixed
particle and plasma inputs, `∂ln|Γᴱ_int|/∂ln p` is `+0.1264`
for `p=k_lo`, `+0.3523` for `p=k_hi`, and `−0.6041` for
`p=ℓ`. These are local sensitivities from differentiating the
normalized integral and checking with centered log-parameter
perturbations of `±10⁻⁵`. The fraction of energy above the shell threshold is
28.3% here and 0.567% for the published 1 AU shape. B8 and B11 require
rates recomputed for their independently specified physical inputs.

For a fixed-rate operator test, compare
`Σ_j E_B,σ,j(0) exp(Γᴱ_σ,j t)` with
`E_B,σ(0) exp(Γᴱ_σ,int t)`. Propose `|Γᴱ_σ,int t|=0.01` on the
128-center grid for both fixtures. At the v1 density, they share a
positive exposure time `t≈1.8384246×10⁵ s`. The relative excess is
`E_B,resolved(t)/E_B,integrated(t)−1`.

| Fixture | Integrated exponent | Relative resolved excess | Greatest-magnitude bin exponent |
|---|---:|---:|---:|
| Forward growth | `+0.01` | `1.43503×10⁻⁴` | `+0.04459` |
| Backward damping | `−0.01` | `1.41569×10⁻⁴` | `−0.04459` |

The exponential is strictly convex, so the resolved sum exceeds the
integrated result in both fixtures when the bin rates differ. These are
candidate exposures for an isolated operator test, subject to the
frozen reference and readback budget. A coupled test requires its own
approved short-time or density scaling, including the per-bin
exponents, finite particle reservoir, and transfer guard checks.
Preserve the v1 0.5 s fixture as an initial-slope check.
[Existing finite-time criteria](B6_LEGACY_TWO_WAVE_CONTRACT.md#3-fixed-spectral-shape-and-bin-projection)

## 4. Published 1 AU spectrum and grid coverage

For the published model, use `ℓ=0.030 AU`, `s=5/3`,
`k_d=3×10⁵ AU⁻¹`, and the continuously joined
`S(k)=S(k_d)(k_d/k)³` for `k>k_d`. Treat the model as defined
over positive k with its finite limit at zero. Its total integral
converges at both ends. With `1 AU=149 597 870 700 m` this gives
`1/ℓ=2.22820×10⁻¹⁰ m⁻¹` and
`k_d=2.00538×10⁻⁶ m⁻¹`. Integrating the published shape gives
**94.46%** of the branch magnetic energy below the legacy minimum
center, and **0.5672%** above the v1 shell's resonance threshold.
The reported fractions follow from integrating in `x=kℓ` to
`x_d=k_dℓ` and adding the analytic tail `S(x_d)x_d/2` in
that variable. These fractions describe the model spectrum and the
shell's kinematic threshold. A physical growth prediction across
the full high-k tail requires the applicable wave dispersion and
resonance law.
[Hussein and Shalchi, Table 2](https://iopscience.iop.org/article/10.3847/0004-637X/817/2/136/pdf#page=3) ·
[IAU 2012 Resolution B2](https://www.iau.org/static/resolutions/IAU2012_English.pdf#page=3)

A future linked deck using that scale needs an extended grid or an
explicit account of the exterior waves. For the v1 shell, the
low-k exterior has zero cyclotron growth because its k values
are below `a`. For a broader particle or background domain,
verify that result over all admitted speeds and cells before using
an inert low-k account. Any exterior energy capable of resonant
transfer needs its own evolution or a reviewed physical support
restriction. Include all exterior energy in the branch normalization
and track its boundary flux where transport is enabled.

## 5. Decision requested

Approve applying the same published spatial shape to both nondispersive
Alfvén branches, the specified plasma-rest-frame support, and the two
separately initialized branch fixtures for the first B6 reference and
native witness. Approve keeping the published 1 AU spectrum as a
separate source reference until its coverage and wave-domain treatment
are resolved. After approval, freeze the exact seed fractions, wave
frame and clock conventions, and reference/readback budgets before
linked scoring. The signed rate and harmonic closure, particle
estimator accuracy domain, and finite reservoir rule retain their own
B6 decisions. A joint run needs the additional reference specified in
§3.
