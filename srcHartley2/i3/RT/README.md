# Radiative transfer for the I3 coma: H Lyman-α and O I 130.4 nm

This directory holds the Monte Carlo resonance-line radiative-transfer (RT) post-processor of the I3 (3I/ATLAS)
AMPS runs, the optical-depth diagnostic, and the scripts that apply the RT correction to the Figure-4 comparison with
MAVEN/IUVS. How to run them is in [MANUAL.md](MANUAL.md). The whole workflow, from building AMPS to the figures, is
in [../LOG.md](../LOG.md).

The AMPS brightness is computed optically thin. These scripts estimate how much the H Ly-α and O I 130.4-nm
brightness changes when the coma is not thin. They do not change the AMPS run. Their product is the correction factor

```math
C(\rho) = \frac{B_\mathrm{RT}(\rho)}{B_\mathrm{thin}(\rho)},
```

with ρ the projected distance from the nucleus. The thin model is multiplied by C(ρ) to give the RT-corrected
model. OH (0,0) gets no correction, because it is optically thin (section 7).

The code was written and run on 2026-12-23 and 2026-12-24 in `validation_runs/i3_figure4_122326_20261223/scripts/`,
outside git. The files here are its repository copies. They differ only in paths and options, and the repository
chain reproduces the original outputs exactly on the CPU type they were made on (section 11.4).

---

## Contents

1. [Files](#1-files)
2. [Inputs](#2-inputs)
3. [Physical model](#3-physical-model)
4. [Monte Carlo algorithm](#4-monte-carlo-algorithm)
5. [Applying C to the plotted model](#5-applying-c-to-the-plotted-model)
6. [Decomposition: incoming loss vs multiple scattering](#6-decomposition-incoming-loss-vs-multiple-scattering)
7. [Optical-depth diagnostic](#7-optical-depth-diagnostic)
8. [Model parameters](#8-model-parameters)
9. [Implementation](#9-implementation)
10. [Output formats](#10-output-formats)
11. [Verification](#11-verification)
12. [Results (cases 3 and 5)](#12-results-cases-3-and-5)
13. [Limitations](#13-limitations)
14. [Provenance](#14-provenance)
15. [Proposal-physics RT (`rt_full.py`, 2026-12-26)](#15-proposal-physics-rt-rt_fullpy-2026-12-26)

---

## 1. Files

| File | Role |
|---|---|
| `rt_thick_correction.py` | The Monte Carlo RT: medium, velocity sampling, ray optical depths, scattering loop, tallies, checks. It writes C(ρ) for cases 3 and 5 (H; O with all O in J = 2; O with statistical populations) |
| `optical_depth.py` | Optical-depth diagnostic of H, O and OH from the run's velocity distribution. Its `profile()` reads the medium for `rt_thick_correction.py` |
| `rt_pixel_average.py` | C averaged over 2-D square pixels instead of 1-D along the slit (sensitivity) |
| `rt_decomposition.py` | Splits C into incoming-sunlight loss, outbound extinction and multiple-scattering return (same random stream as the production run) |
| `rt_check_bins.py` | Bin-level comparison of independent Monte Carlo realizations (prints only) |
| `make_figure4_rt.py` | Figure-4 plots with the thin and the RT-corrected model, linear and log-log |
| `reference/rt_correction_20261223.json` | Output of the production run of 2026-12-23 (job 248338); the default C of `make_figure4_rt.py` |
| `tests/test_rt_kernels.py` | Unit tests of the kernels against analytic oracles (8 tests) |
| `MANUAL.md` | How to run the scripts, their options, outputs, run times and problems |
| `rt_full.py`, `rt_physics_data.py`, `rt_o_populations.py` | The proposal-physics RT of 2026-12-26 (section 15): switchable physics options, atomic and solar data, O level populations |
| `make_rt_reference.py`, `regime_check.py`, `audit_photolysis_shielding.py` | Production checks and the new reference JSON; regime check; photolysis-shielding audit (section 15) |
| `make_figure4_rt_compare.py` | Figure-4 plots with the thin model, the 12-23 RT and the 12-26 RT |
| `run_rt_postprocessing.sh` | Batch job: both RT models, checks, reference JSON, figures, regime check and audit for any campaign of the q-fit layout (MANUAL.md, sections 4.12 and 5.5) |
| `reference/rt_correction_20261226.json` | Full-physics C of `rt_full.py` (production 2026-12-26); the "new RT" of `make_figure4_rt_compare.py` |
| `reference/physics_data/` | NIST ASD, Leiden and FISM2 files used by section 15, with `SHA256SUMS` (named `proposal_data/` until 2026-12-27) |
| `tests/test_rt_full.py`, `tests/ikl_driver.cpp` | Unit tests of section 15 (10 tests; 3 recorded FAILs, section 15.5) |

The scripts import, from `../tools/`:

- `make_qfit_comparison_linlog.py`: the run loader, its checks and the common options;
- `make_scaled_comparison.py`: the user Q(H2O) and g table, and `scaled()`, the thin model;
- `make_figure4.py`: the observations, the panel layout and the drawing;
- `i3_figure_helpers.py`: the brightness tables, the edge correction, log-log interpolation and bin means.

## 2. Inputs

| Input | Where | Used for |
|---|---|---|
| Converged AMPS run of each case (SA1982_VH, q-fit campaign) | `<campaign>/sa1982_vh/case{3,5}_np128/production/PT/plots/` | medium, geometry, thin model |
| Radial profile of H or O | `pic.H.s=0.out=K.dat`, `pic.O.s=2.out=K.dat` (K = 6 for cases 3 and 5) | n(r), V_r(r), T_∥(r), T_⊥(r) |
| Geometry | `DATASETAUXDATA` lines of `pic.O.brightness.s=2.out=K.dat` | Sun direction, observer direction, impact-parameter direction |
| Brightness tables | `pic.{H,O,OH}.brightness.s=*.out=K.dat` | thin model (column density, edge correction), Bowen fraction β |
| Q(H2O) and g-factors | `../tools/inputs/user_q_h2o_and_g_20261224.csv` (option `--user-table`) | Q_user/Q_run scaling of n; thin model |
| IUVS profiles | `../tools/inputs/iuvs_archive122326_digitized.csv` (option `--obs`) | bin edges and model/obs |
| 12-26 RT only: profiles of H₂O, OH and CO₂ | `pic.{H2O,OH,CO2}.s=*.out=K.dat` | continuum opacity; O sources and collision frequencies (populations) |
| 12-26 RT only: case parameters | the `#begin case:` block of `<run>/i3.in` | r_h, heliocentric velocity, solar Ly-α, Ly-β and O I triplet fluxes, chemistry rates |
| 12-26 RT only: installed SA1982 OH rate | `<run>/case<c>.run.log` | OH → O + H rate of the O sources |
| 12-26 RT only: atomic, cross-section and solar data | `reference/physics_data/` (NIST ASD, Leiden, FISM2) and `src/models/resonance_fluorescence/reference/g_factors/` (AMPS tables) | section 15.2 |

The IUVS profiles are a raster digitization of the archive plots (122326.zip, Figure 4). They are not
higher-precision source data.

The q-fit runs are `validation_runs/i3_qfit_campaign_20261123/sa1982_vh/caseN_np128/production`, outside git. Code
and decks are in `../campaigns/qfit_20261123/`. With the default reference check, the loader stops unless each run's
last output is the campaign's converged output (6 for cases 3 and 5). It also stops unless the model/obs ratios equal
those of `../campaigns/qfit_20261123/expected_results.json` to 1e-9.

**How the inputs are found.**

- **AMPS root.** It is located from the scripts' own paths, so the working directory does not matter.
- **Run directories.** They are `<--campaign>/sa1982_vh/case{1..6}_np<--np>/production`; the default campaign is
  the one above.
- **Output index.** It is the last output of each run. It is checked against the reference unless
  `--no-reference-check` is given.
- **Every run** must be a converged SA1982_VH run, or the script stops.
- **Data files** sit at fixed places relative to the scripts and to the AMPS root (table above).
- **Provenance.** Each output JSON records the path and SHA-256 of every input.
- **No fallback.** A missing or ambiguous file stops the script; nothing falls back to another file.

**After an AMPS rerun**, both RT models run on the new runs with `--campaign DIR --no-reference-check`, plus `--np`
and `--user-table` when they differ. `run_rt_postprocessing.sh` runs the whole chain (MANUAL.md, section 5.5).

## 3. Physical model

### 3.1 Geometry and frames

All vectors are in the run's comet-centred frame, in which AMPS writes its geometry (SI units).

- $\hat r = \mathbf x / r$: radial unit vector at position $\mathbf x$, $r = |\mathbf x|$.
- $\hat k_\mathrm{in}$: direction of the solar photons, Sun → comet (`HeliocentricRadialDirection`).
- $\hat n$: direction from the comet toward the observer, MAVEN (`LineOfSightDirectionTowardObserver`).
- $\hat e_1$: the run's impact-parameter direction (`ImpactParameterDirection`), made orthogonal to $\hat n$. In
  cases 3 and 5 it is the projected anti-sunward direction (angle to it ≤ 1.2e-6°).
- $\hat e_2 = \hat n \times \hat e_1$.
- Projected position on the sky: $\boldsymbol\rho = \mathbf x - (\mathbf x\cdot\hat n)\,\hat n$, with
  $\rho = |\boldsymbol\rho|$ and azimuth $\varphi = \operatorname{atan2}(\boldsymbol\rho\cdot\hat e_2, \boldsymbol\rho\cdot\hat e_1)$.
- Phase angle: $\arccos(-\hat k_\mathrm{in}\cdot\hat n)$, 82.06° (case 3) and 68.45° (case 5).

The coma is spherically symmetric, because the runs are 1-D (DIM1, radial). Only the illumination and the line of
sight break the symmetry.

The domain is $r_\mathrm{nuc} \le r \le R$:

- $r_\mathrm{nuc}$ is the first radial shell where the species has a positive density: 2.56 / 2.60 km for H and
  4.59 / 4.18 km for O (cases 3 / 5). The nucleus radius is 2.5 km; the runs have no O inside the first O shell.
  This sphere is opaque: photons that hit it are lost, and it hides what is behind it.
- $R$ = 4×10⁶ km is the outer edge of the runs.

### 3.2 Medium

These are read from the converged output of the run (`optical_depth.profile`):

| Symbol | Column of `pic.<sp>.s=<i>.out=<K>.dat` | Unit |
|---|---|---|
| $n(r)$ | `Number Density[1/m^3]` | m⁻³ |
| $V_r(r)$ | `Vx [m/s]`, the radial bulk velocity of the DIM1 run | m s⁻¹ |
| $T_\parallel(r)$ | `Parallel Translational Temperature [K]` (radial) | K |
| $T_\perp(r)$ | `Tangential Translational Temperature [K]` | K |

Between shells, $\ln n$, $V_r$, $T_\parallel$ and $T_\perp$ are interpolated linearly in $\ln r$; n = 0 outside
$[r_\mathrm{nuc}, R]$. The density is multiplied by the Q scaling of the plotted model,

```math
n(r) \rightarrow q\,n(r), \qquad q = Q_\mathrm{user}/Q_\mathrm{run},
```

so the optical depth corresponds to the plotted column: q = 6.69e28 / 8.893e28 = 0.7523 for case 3 and
1.89e29 / 1.527e29 = 1.2377 for case 5. The speed and temperature profiles are not rescaled.

### 3.3 Velocity distribution

The local velocity distribution of the absorbers is a drifting anisotropic Gaussian with the run's moments:

```math
f(\mathbf u;\mathbf x) = \mathcal N\!\left(\mathbf u;\ V_r\hat r,\ \Sigma\right), \qquad
\Sigma = \sigma_\perp^2\,\mathbf I + (\sigma_\parallel^2-\sigma_\perp^2)\,\hat r\hat r^{\mathsf T}, \qquad
\sigma_{\parallel,\perp}^2 = \frac{k_B \max(T_{\parallel,\perp},\,10\ \mathrm K)}{m}.
```

The 10-K floor guards against sparsely sampled cells whose sampled temperature is near zero. The projection of
$\mathbf u$ on a direction $\hat k$ is Gaussian:

```math
\mathbf u\cdot\hat k \sim \mathcal N\!\left(V_r\,\mu_k,\ \sigma_k^2\right), \qquad
\mu_k = \hat r\cdot\hat k, \qquad \sigma_k^2 = \sigma_\parallel^2\mu_k^2 + \sigma_\perp^2(1-\mu_k^2).
```

This is an approximation. The real distributions are not Gaussian; H in particular has fast and slow
populations (section 13).

### 3.4 Line opacity

The photon frequency is written as a velocity in the comet frame, $v = c\,(\nu-\nu_0)/\nu_0$. An atom of velocity
$\mathbf u$ absorbs a photon moving along $\hat k$ when $\mathbf u\cdot\hat k = v$: Doppler core only, natural wings
neglected. The absorption coefficient of lower level $J$ is

```math
\kappa_J(v;\mathbf x,\hat k) = p_J\,S\,n(r)\,G\!\left(v - V_r\mu_k;\ \sigma_k^2\right), \qquad
G(y;s^2) = \frac{e^{-y^2/2s^2}}{\sqrt{2\pi s^2}},
```

```math
S = \frac{\pi e^2}{m_e c}\,f\,\lambda \quad [\mathrm{m^3\,s^{-1}}].
```

- $\pi e^2/(m_e c)$ = 2.654008854×10⁻⁶ m² Hz is the frequency-integrated cross section per unit oscillator strength.
  Multiplying by λ converts it to the velocity-integrated cross section, since dν = (ν₀/c) dv.
- $p_J$ is the fraction of the atoms in the lower level J.
- $G$ is in s m⁻¹, so $\kappa$ is in m⁻¹.

| Line | λ (nm) | f | m (amu) | S (m³ s⁻¹) |
|---|---|---|---|---|
| H Ly-α (1s – 2p) | 121.567 | 0.4164 | 1.00794 | 1.3435×10⁻¹³ |
| O I 2p⁴ ³P_J – 3s ³S₁, J = 2 | 130.217 | 0.0520 | 15.9994 | 1.7971×10⁻¹⁴ |
| O I, J = 1 | 130.486 | 0.0520 | 15.9994 | taken equal |
| O I, J = 0 | 130.603 | 0.0520 | 15.9994 | taken equal |

The f values are those of the runs' τ provenance tags. All three O lines use the S of the 130.217-nm line.

### 3.5 Optical depth along a ray

For a photon of frequency $v$ that starts at $\mathbf x$ and moves along $\hat d$:

```math
\tau_J(v;\mathbf x,\hat d, s) = \int_0^{s} \kappa_J\!\left(v;\ \mathbf x + s'\hat d,\ \hat d\right)\,ds' .
```

The ray ends at the outer edge R, or at the nucleus sphere if it hits it. In that case the ray is "blocked", and
the photon is absorbed or occulted.

### 3.6 Illumination

- **Solar line.** The solar H Ly-α and O I 130.4-nm lines are much wider than the comet absorption profiles, which
  are 1–20 km s⁻¹ wide. The solar line is therefore taken as flat across the comet profile. Every atom is excited
  at the same rate, whatever its velocity, apart from the attenuation of the sunlight it receives.
- **Incoming attenuation.** An atom at $\mathbf x$ with velocity $\mathbf u$ absorbs sunlight at
  $v = \mathbf u\cdot\hat k_\mathrm{in}$. That sunlight is attenuated by the gas between the atom and the Sun:
  $\tau_{\odot,J} = p_J\,\tau(\mathbf u\cdot\hat k_\mathrm{in};\ \mathbf x, -\hat k_\mathrm{in}, \infty)$, taken
  as infinite if the nucleus shadows the atom.
- **Excitation weight.** The three O lines have equal f and equal solar flux, so the excitation in line J is
  proportional to $p_J$: $e_J = p_J / \sum_{J'} p_{J'}$. The Ly-β Bowen fraction β of the thin O I brightness is not
  attenuated, because its Ly-β pump is optically thin in O. The weight of a first scattering is

```math
w = (1-\beta)\sum_J e_J\,e^{-\tau_{\odot,J}} + \beta .
```

  For H: one level, $p = e = 1$, β = 0.

- **Bowen fraction** from the run's columns (O only):

```math
\beta = \frac{\int_{b\le 10^5\,\mathrm{km}} B_\mathrm{Bowen}\,db}{\int_{b\le 10^5\,\mathrm{km}} (B_\mathrm{direct}+B_\mathrm{Bowen})\,db},
```

  with $B_\mathrm{direct}$ = `OI_1304_TRIPLET_DIRECT_KVB2022` and $B_\mathrm{Bowen}$ = `OI_1304_TRIPLET_LYB_BOWEN_SUMER2001`
  of the AMPS O brightness table (trapezoid rule on the AMPS b grid). This gives β = 0.2325 for case 3 and 0.0388
  for case 5. The Bowen photons are transferred like the direct ones once emitted.

### 3.7 Scattering

- **Redistribution.** Scattering is coherent in the atom frame, Hummer's type-I redistribution (zero natural width),
  not complete redistribution. The photon is re-emitted isotropically ($\hat k_\mathrm{out}$ uniform on the sphere,
  as in the AMPS brightness, `ISOTROPIC_4PI`). Its comet-frame frequency is $v' = \mathbf u\cdot\hat k_\mathrm{out}$.
- **Absorber velocity.** The atom that absorbs a photon of frequency $v$ moving along $\hat k$ has the velocity
  distribution $f(\mathbf u)$ conditioned on $\mathbf u\cdot\hat k = v$. For a Gaussian this is again a Gaussian:

```math
\mathbf u \mid (\mathbf u\cdot\hat k = v) \sim \mathcal N\!\left(\boldsymbol\mu + \Sigma\hat k\,\frac{v-\hat k\cdot\boldsymbol\mu}{\hat k^{\mathsf T}\Sigma\hat k},\
\Sigma - \frac{\Sigma\hat k\,\hat k^{\mathsf T}\Sigma}{\hat k^{\mathsf T}\Sigma\hat k}\right), \qquad \boldsymbol\mu = V_r\hat r .
```

  The code draws an unconditioned $\mathbf u$ and applies the exact update
  $\mathbf u \leftarrow \mathbf u + \Sigma\hat k\,(v-\mathbf u\cdot\hat k)/(\hat k^{\mathsf T}\Sigma\hat k)$, which
  has this distribution.
- **O I triplet.** The three lines share the upper level ³S₁. Emission branches 5 : 3 : 1 into J = 2, 1, 0:
  $b_J = (5,3,1)/9$, because $A_{u\to J} \propto g_J f_{J\to u}$ with equal f. A photon in line J can be absorbed
  only by atoms in level J, so its optical depth is $p_J\tau$. A photon whose lower level is empty escapes freely.
- **Populations.** In the baseline, all O is in J = 2, $p = (1,0,0)$, as in the run's g model
  (`O_I_1304_KVB2022_DIRECT_J2`, "GroundJ2"). The J = 1 and 0 levels decay to J = 2 through the 63- and 145-µm lines
  in about 3 h and 16 h, much faster than O is lost. The 130.486 and 130.603 photons, 4/9 of the emission, then
  escape freely. The sensitivity case uses statistical populations, $p = (5,3,1)/9$.
- **Destruction.** None: H 2p decays only to 1s, and O 3s ³S only to 2p ³P. Photons are lost only when they hit
  the nucleus.

### 3.8 Brightness and the correction factor

Emission is isotropic. The brightness seen at projected distance ρ is therefore proportional to the number of
scatterings per unit time along the line of sight through ρ, each weighted by its escape probability toward the
observer. Optically thin, every atom scatters sunlight once and the photon escapes: $B_\mathrm{thin} \propto g\,N(\rho)$.
Optically thick:

- the first scatterings are reduced by the incoming attenuation;
- each scattered photon escapes toward the observer with probability $\sum_J b_J e^{-p_J\tau_\mathrm{obs}}$;
- photons absorbed again are re-emitted elsewhere, at another frequency, until they escape or hit the nucleus.

C(ρ) is the ratio of the two. Constant factors (g, the solar flux, 4π) cancel.

## 4. Monte Carlo algorithm

### 4.1 Sampling the first scatterings

$N_s$ first-scattering points are sampled with $\ln r$ uniform on $[\ln r_\mathrm{nuc}, \ln R]$ and the direction
isotropic. The probability density per unit volume is $p(\mathbf x) = 1/(4\pi r^3 \ln(R/r_\mathrm{nuc}))$, so the
weight

```math
W = \frac{n(r)}{N_s\,p(\mathbf x)} = \frac{4\pi\,n(r)\,r^3\ln(R/r_\mathrm{nuc})}{N_s}
```

makes $\sum W$ an unbiased estimate of $\int n\,dV$. The velocity of each atom is drawn from $f(\mathbf u;\mathbf x)$,
unconditioned, because the solar line is flat. Its first-scattering weight is $W w$ (section 3.6).

### 4.2 Peel-off estimator

Every scattering, the first and all later ones, contributes to the thick image at its own projected position:

```math
\Delta B_\mathrm{thick}(\rho,\varphi) \mathrel{+}= W\,w\,\sum_J b_J\,e^{-p_J\,\tau_\mathrm{obs}}, \qquad
\tau_\mathrm{obs} = \tau(\mathbf u\cdot\hat n;\ \mathbf x, \hat n, \infty)
```

where $\tau_\mathrm{obs}$ is infinite if the nucleus occults the point. The thin image is the same first-scattering
sample without attenuation, $\Delta B_\mathrm{thin}(\rho,\varphi) \mathrel{+}= W$. Both images are binned in:

- ρ: 88 logarithmic bins with edges geomspace(1 km, 4×10⁶ km, 89), centres √(ρ_i ρ_{i+1});
- azimuth: four sectors, sector = round(φ/(π/2)) mod 4. Sector 0 is anti-sunward (+ê₁), 1 is +ê₂, 2 is sunward
  and 3 is −ê₂.

```math
C(\rho_i) = \frac{\sum_\mathrm{sectors}\sum_\mathrm{groups} B_\mathrm{thick}}{\sum_\mathrm{sectors}\sum_\mathrm{groups} B_\mathrm{thin}} .
```

Three sector selections are written:

- azimuthal average: all four sectors;
- "Sun line (folded)": sectors 0 and 2;
- "perpendicular (folded)": sectors 1 and 3.

IUVS profiles fold both sides of the nucleus, and the slit orientation is not in the archive. The figures use the
azimuthal average.

**Statistical error.** Batch $b$ of $N_b$ = 16,000 photons goes to group $b \bmod 8$. The error of C is the
standard deviation of the 8 group ratios divided by √8.

### 4.3 Propagation

After a scattering at $\mathbf x$ with absorber velocity $\mathbf u$:

1. Choose the emission line J with probability $b_J$; the direction $\hat k_\mathrm{out}$ uniform on the sphere;
   then $v' = \mathbf u\cdot\hat k_\mathrm{out}$.
2. If $p_J = 0$, the photon escapes. Its contribution toward the observer was already counted by the peel-off.
3. Otherwise compute the cumulative optical depth $p_J\tau(s)$ along $\hat k_\mathrm{out}$ and draw
   $\tau^* = -\ln\xi$, with ξ uniform on (0, 1).
   - If $p_J\tau(\text{end}) \le \tau^*$, the photon leaves the domain (escaped) or hits the nucleus (lost at the
     nucleus).
   - Otherwise find the node interval where the cumulative τ passes τ*, and interpolate the path length linearly
     inside it. This gives the next scattering point $\mathbf x' = \mathbf x + s^*\hat k_\mathrm{out}$.
4. Draw the new absorber velocity from $f(\mathbf u\mid\mathbf u\cdot\hat k_\mathrm{out}=v')$ at $\mathbf x'$
   (section 3.7) and continue at step 1. A photon keeps its weight $W w$ through all scatterings.
5. Stop after at most $K_\mathrm{max}$ = 3000 scattering orders. None were left at the end of any production
   run: `left_after_kmax` = 0.

**Photon budget** (per job): injected = Σ W w at the first scattering; escaped = photons leaving the domain or in
empty-lower-level lines; nucleus = photons that hit the nucleus. The code checks
injected = escaped + nucleus + left.

### 4.4 Ray discretization

For a ray from $\mathbf x$ along $\hat d$:

- $t_0 = \mathbf x\cdot\hat d$ is the start position measured from the point of closest approach;
- $p = |\mathbf x - t_0\hat d|$ is the impact parameter of the ray;
- the ray is blocked if $p < r_\mathrm{nuc}$ and $t_0 < 0$; it then ends at $t_e = -\sqrt{r_\mathrm{nuc}^2-p^2}$,
  otherwise at $t_e = \sqrt{R^2-p^2}$.

The path is divided into M segments, uniform in $u = \operatorname{asinh}(t/a)$ with $a = \max(p,\ 0.2\,r_\mathrm{nuc})$.
This puts the nodes where the density along the ray changes fastest. For $n\propto r^{-2}$ the integrand
$n\,dt \propto a\cosh u\,du/(p^2 + a^2\sinh^2u)$ is smooth in u. κ is evaluated at the segment midpoints (midpoint
rule). The cumulative sum gives τ at the node edges. Production: M = 256. Check runs: M = 256 and 512.

### 4.5 Pseudocode (one job)

```text
read profile n, V_r, T_par, T_tan of the species; scale n by q; read k_in, n_obs, e1
for each batch of 16000:
    r  <- r_nuc * exp(U(0, ln(R/r_nuc)));  x <- r * isotropic();  W <- 4 pi n(r) r^3 ln(R/r_nuc) / N_s
    u  <- Gaussian(V_r r_hat, Sigma(x))
    tau_sun <- ray(x, -k_in, u.k_in);  w <- (1-beta) sum_J e_J exp(-p_J tau_sun) + beta   (shadow: tau = inf)
    thin[rho(x), sector(x)] += W
    repeat (at most K_max times) for the photons still alive:
        tau_obs <- ray(x, n_obs, u.n_obs)                        (occulted: inf)
        thick[rho(x), sector(x)] += W w sum_J b_J exp(-p_J tau_obs)
        J <- choice(b);  k <- isotropic();  v <- u.k
        if p_J == 0: escaped += W w; stop this photon
        cum <- p_J * ray(x, k, v);  tau* <- -ln U
        if cum_end <= tau*: escaped or nucleus += W w; stop this photon
        s* <- linear interpolation of cum = tau*;  x <- x + s* k
        u  <- Gaussian conditioned on u.k = v at x
C(rho) = sum thick / sum thin   (per sector selection); error from the 8 batch groups
```

The production code processes each batch as numpy arrays (16,000 photons at once). Photons that escape are removed
from the active set.

## 5. Applying C to the plotted model

The thin model of the figures is `scaled()` of `../tools/make_scaled_comparison.py`:

```math
B_\mathrm{thin}(b) = g_\mathrm{user}\,N_\mathrm{AMPS}(b)\,C_\mathrm{edge}(b)\,\frac{Q_\mathrm{user}}{Q_\mathrm{run}}\times10^{-10}\ \mathrm R
\quad(\div 10^3 \text{ for kR}),
```

where:

- $N_\mathrm{AMPS}$ is the column density of the run (m⁻²);
- $C_\mathrm{edge}$ is the edge correction, $N_\mathrm{full}/N_\mathrm{truncated}$
  (`srcHartley2/visualization/comet_edge_correction.py`);
- Q_user and g_user come from the table. A case without an O I g in the table uses the AMPS O I brightness
  (direct + Bowen, velocity-dependent g) × $C_\mathrm{edge}$ × Q_user/Q_run instead.

Then

```math
B_\mathrm{RT}(b) = B_\mathrm{thin}(b)\,C(b),
```

where C(b) is the azimuthally averaged C(ρ), interpolated log-log onto the AMPS impact-parameter grid. Only finite,
positive bins are used, and the ends are clamped (np.interp). For O the baseline J = 2 C is used.

- **C does not depend on a constant g.** g cancels in the ratio. The optical depth uses the run's density × q, so
  C depends on Q_user but not on the O I g. A thin model with a velocity-dependent g (the AMPS O I brightness) weights
  ρ differently inside a bin, so its bin values differ slightly. This is why `rt_thick_correction.py` records
  `thin_model_kind`.
- **Bin means.** Observations are compared with the model averaged over each IUVS bin. The 1-D mean is along the
  slit through the nucleus, $\bar B = \int_{b_l}^{b_u} B\,db/(b_u-b_l)$ (`i3_figure_helpers.bin_average`, 4001-point
  log grid, the first tabulated value below the first b). This is the convention of all figures.
- **2-D pixel mean** (`rt_pixel_average.py`, sensitivity): a square pixel of side equal to the bin width, centred at
  the bin centre on the slit. Bin 1 is centred on the nucleus with side $2x_u$. The mean is taken on an 800 × 800
  cell-centred grid, with $b = \max(\sqrt{X^2+Y^2},\ b_\mathrm{min})$ and log-log interpolation.

## 6. Decomposition: incoming loss vs multiple scattering

`rt_decomposition.py` repeats the production loop with the same random-number calls, seeds, sample sizes, β,
populations and q. It adds two tallies at the first scattering, which draw no random numbers:

| Variant | Tally | Meaning |
|---|---|---|
| 1, incoming | $W w$ at the first scattering | only the sunlight is attenuated; the scattered photon leaves unattenuated |
| 2, extinction | $W w\sum_J b_J e^{-p_J\tau_\mathrm{obs}}$ at the first scattering only | plus extinction on the way out; an extinguished photon is lost |
| 3, full | the production tally (every scattering) | multiple scattering with frequency redistribution |

- Variant 1 − variant 2 is the outbound extinction.
- Variant 3 − variant 2 is what multiple scattering returns to the line of sight.
- Because the random stream is the same, variant 3 must reproduce the production C exactly, and it does
  (section 11).

## 7. Optical-depth diagnostic

`optical_depth.py` estimates the optical depth of the plotted columns from the run's own velocity distribution
(H, O, OH; cases 3 and 5). Along the line of sight at impact parameter b, the point at $r = \sqrt{b^2+s^2}$ has a
Gaussian line-of-sight velocity distribution with mean $V_r s/r$ and variance
$(k_B/m)\,[T_\parallel (s/r)^2 + T_\perp (b/r)^2]$, with a 10-K floor. The column-weighted profile is

```math
\Phi(v;b) = \frac{1}{N}\int_{-s_\mathrm{max}}^{s_\mathrm{max}} n(r)\,G\!\left(v - V_r\tfrac{s}{r};\ \sigma^2(r,s)\right) ds,
\qquad \int\Phi\,dv = 1 .
```

From it, with N the plotted column ($N_\mathrm{run}\,C_\mathrm{edge}\,q$):

- $\tau(v) = S\,N\,\Phi(v)$;
- $\tau_\mathrm{peak} = S N \max\Phi$;
- $\tau_\mathrm{mean} = S N\int\Phi^2 dv$, the mean optical depth seen by a photon emitted with the same distribution;
- $b_\mathrm{eff} = 1/(\sqrt\pi\max\Phi)$, the Doppler b of a Gaussian with the same peak.

Toward the Sun, for atoms on the Sun-facing radial line:

```math
\tau_\odot(r) = S\,q\int_r^R n(r')\,G\!\left(V_r(r)-V_r(r');\ \sigma_\parallel^2(r)+\sigma_\parallel^2(r')\right) dr' .
```

The brightness-weighted bin value is $\langle\tau\rangle = \sum B\,\tau_\mathrm{mean}/\sum B$ over 2000 points in
the bin.

Line data:

- H and O as in section 3.4. For O, all O is put in J = 2, an upper bound; the statistical split would give 5/9 of it.
- OH A–X (0,0) at 308.5 nm has no line data in the run. The whole band strength, $f_{00}$ = 1.0×10⁻³, is put into
  one line, with m = 17.00734 amu. This is an order-of-magnitude upper bound: the real band is split into many
  rotational lines over many levels.

Result: OH bin-1 ⟨τ⟩ = 0.067 (case 3) and 0.119 (case 5); bin 2 is 0.020 and 0.015. No OH brightness comes from
τ > 1. OH is therefore treated as optically thin.

## 8. Model parameters

### 8.1 Constants (`rt_thick_correction.py`, `optical_depth.py`)

| Name | Value | Meaning |
|---|---|---|
| `KB` | 1.380649×10⁻²³ J K⁻¹ | Boltzmann constant |
| `AMU` | 1.66053906660×10⁻²⁷ kg | atomic mass unit |
| `PI_E2_MEC` | 2.654008854×10⁻⁶ m² Hz | πe²/(m_e c) |
| `LINEDATA["H"]` | m = 1.00794 amu, f = 0.4164, λ = 121.567 nm | H Ly-α |
| `LINEDATA["O"]` | m = 15.9994 amu, f = 0.0520, λ = 130.217 nm | O I, each triplet line |
| `O_BRANCH` | (5, 3, 1)/9 | emission branching into J = 2, 1, 0 |
| `O_POPS["J2"]` | (1, 0, 0) | baseline populations |
| `O_POPS["statistical"]` | (5, 3, 1)/9 | sensitivity populations |
| temperature floor | 10 K | in σ² |
| `RHO_EDGES_KM` | geomspace(1, 4×10⁶, 89) | ρ bin edges (km) |
| `N_GROUPS` | 8 | batch groups for the error of C |
| `BATCH` | 16,000 | photons per batch |
| `M_NODES` | 256 | ray segments |
| `K_MAX` | 3000 | maximum scattering orders |
| ray scale a | max(p, 0.2 r_nuc) | asinh node spacing |
| `SEED_BASE` | 20261223 | seeds: SEED_BASE + 10·case + k |
| OH line (diagnostic only) | m = 17.00734 amu, f = 1.0×10⁻³, λ = 308.5 nm | whole (0,0) band in one line |
| `O_J2_STATISTICAL` | 5/9 | O statistical J = 2 factor (diagnostic) |
| `OBS_BINS` | case 3: [0, 26,450], [26,450, 79,340] km; case 5: [0, 91,970], [91,970, 275,910] km | first two IUVS bins (diagnostic shading) |

### 8.2 Jobs of the production run

| Job | Case | Line | Populations | Samples | Seed | Other |
|---|---|---|---|---|---|---|
| 1 | 3 | H | – | 640,000 | 20261254 | |
| 2 | 3 | O | J2 | 640,000 | 20261255 | β = 0.2325 |
| 3 | 3 | O | statistical | 320,000 | 20261256 | β = 0.2325 |
| 4 | 5 | H | – | 640,000 | 20261274 | |
| 5 | 5 | O | J2 | 640,000 | 20261275 | β = 0.0388 |
| 6 | 5 | O | statistical | 320,000 | 20261276 | β = 0.0388 |
| thin_limit_H5 | 5 | H | – | 128,000 | 20261324 | cross section × 10⁻⁶ |
| M256_H5 / M512_H5 | 5 | H | – | 128,000 each | 20261325 | M = 256 / 512 |
| M256_O5 / M512_O5 | 5 | O | J2 | 128,000 each | 20261326 | M = 256 / 512 |

### 8.3 Run-derived parameters

| | Case 3 | Case 5 |
|---|---|---|
| Run output (iterations) | 6 (70,000) | 6 (70,000) |
| r_h (AU), ṙ (km s⁻¹) | 1.54, −29.6 | 1.36, 0.4 |
| Q_run, Q_user (s⁻¹) | 8.893×10²⁸, 6.69×10²⁸ | 1.527×10²⁹, 1.89×10²⁹ |
| q = Q_user/Q_run | 0.7523 | 1.2377 |
| Bowen fraction β | 0.2325 | 0.0388 |
| Phase angle | 82.06° | 68.45° |
| H: first shell, shells | 2.5565 km, 3018 | 2.6024 km, 2912 |
| O: first shell, shells | 4.5862 km, 2524 | 4.1789 km, 2565 |
| Outer edge R | 4×10⁶ km | 4×10⁶ km |

## 9. Implementation

### 9.1 `rt_thick_correction.py`

| Function | What it does |
|---|---|
| `aux(run, out)` | reads $\hat k_\mathrm{in}$, $\hat n$ and $\hat e_1$ from the `DATASETAUXDATA` lines of the O brightness file |
| `Medium(p, mass, f, lam, q_ratio, sigma_scale)` | the medium of one species: log-r tables of ln(q n), V_r, T_∥, T_⊥; r_nuc, R; k_B/m; S (× `sigma_scale`, 1e-6 for the thin-limit check) |
| `Medium.at(r)` | n, V_r, T_∥, T_⊥ at radii r (zero density outside the domain) |
| `Medium.sample_u(x, cond_k, cond_v, rng)` | draws atom velocities at positions x from the anisotropic Gaussian, optionally conditioned on u·k = v (exact update, section 3.7) |
| `Medium.ray(x, d, v, sgn, M)` | path length and cumulative optical depth per unit population at the M+1 node edges along x + s d, for a photon of frequency v travelling along sgn·d (sgn = −1 for the incoming sunlight traced toward the Sun); the blocked flag |
| `att(pops, tau)` | $e^{-p_J\tau}$ for each level; an empty level gives 1, also for τ = ∞ |
| `iso(n, rng)` | n isotropic unit vectors (uniform z and azimuth) |
| `tally_index(x, n_obs, e1, e2)` | ρ bin (−1 outside 1 km – 4×10⁶ km) and azimuth sector of positions x |
| `run_job(job)` | one Monte Carlo job (section 4); returns the thin and thick tallies (8 groups × 88 bins × 4 sectors), the photon budget, r_nuc, R, the profile file and its SHA-256, and the phase angle. The run directory and output index are in the job, so worker processes need no configuration |
| `ratio(res, sectors)` | C, its batch error and the thin tally for a sector selection |
| `smoke()` | short test, case 5 H and O, 32,000 samples each; prints timing, budget and C at a few ρ |
| `main(args)` | loads the runs (checks: SA1982_VH, converged); computes β and q; runs the 6 jobs and 5 check jobs in a process pool; writes C, errors, bin values, checks and inputs to `data/rt_correction.json` and the C(ρ) figure |

The random-number generator is `numpy.random.default_rng(seed)` per job. The sequence of calls per batch is fixed
(radii, directions, velocities, then per scattering order line choice, directions, τ*, conditional velocities). A
job therefore gives the same tallies whatever the number of processes. This is used by the decomposition (section
6) and by the reproduction test (section 11.4).

The tallies do depend on the CPU type. numpy selects vectorized kernels at run time (AVX2 on the EPYC 7763 nodes
node001–024, AVX-512 on the EPYC 9554 nodes node025–032), which differ in the last bits of `exp`, `log` and
similar functions. In the batched propagation, a photon whose fate flips at a threshold changes the number of live
photons, so every later draw of the batch and job shifts. The result is another realization of the same Monte
Carlo: case 3 H bin-1 RT/thin 0.777 on node030 vs 0.795 on node019. That difference, 0.018, is of the size of the
bin-1 spread between independent random streams (±0.015 for case 5, section 11.2), slightly larger. The stored
products were made on node019; they are reproduced exactly on node001–024.

### 9.2 Other scripts

- `optical_depth.py`:
  - `profile(run, sp, out)` reads and checks the five columns;
  - `at()` interpolates them;
  - `los_phi()` computes Φ(v; b) on one half of the line of sight (s = 0 and 4000 log-spaced points; the other half by symmetry), with a velocity step of min σ / 6;
  - `sunward()` computes τ_⊙ (3000 points);
  - `main()` writes `data/optical_depth.json` and `figures/optical_depth.png`.
- `rt_pixel_average.py`: `pixel_mean()` (section 5); `main()` writes `data/rt_pixel_average.json`. `--rt-json` and
  `rt_json_path()` are shared by the decomposition and the bin check.
- `rt_decomposition.py`: `run_decomp()` is `run_job()` with the two extra tallies; `main()` writes
  `data/rt_decomposition.json`; `plot()` writes `figures/rt_decomposition.png` (also `--plot-only`).
- `make_figure4_rt.py`: thin model, C interpolation (`corr_curve()`), panels (`panel()`), figures and
  `figure4_rt_values.json`. It checks the bin-1 RT/thin against the RT run's bin values to 6×10⁻⁵: the 5×10⁻⁵
  rounding bound of the stored C plus a margin. The check applies only to lines with the same kind of thin model.

### 9.3 Common options and output safety

Every script takes the options of `../tools/make_qfit_comparison_linlog.py` (`--campaign`, `--np`, `--reference`,
`--no-reference-check`, `--out`, `--force`), `--user-table`, and `--obs`. This includes the scripts of section 15.
Outputs go below `--out`. A script refuses to overwrite an existing file unless `--force` is given. The exception
is `rt_full.py`, `make_rt_reference.py`, `regime_check.py` and `audit_photolysis_shielding.py`: they never
overwrite. Each JSON records its inputs (paths and SHA-256 of
the table, the observations, the RT JSON, the scripts).

## 10. Output formats

`data/rt_correction.json`:

- `method`: the method paragraph of the script.
- `rho_km`: the 88 ρ bin centres (km).
- `inputs`: campaign, user table, observations and scripts, with SHA-256.
- `results` (one entry per job):
  - `case`, `line` (`H`, `O_J2`, `O_statistical`), `pops`, `beta_bowen`, `q_ratio`, `n_samples`, `seed`,
    `phase_angle_deg`;
  - `profile`, `profile_sha256`;
  - `conservation` (injected, escaped, nucleus, left, relative imbalance);
  - `thin_column_mc_over_run` (every 8th bin);
  - `thin_model_kind`;
  - for each of `azimuthal_average`, `sun_line_folded` and `perpendicular_folded`: `C` and `C_err` (rounded to 4
    decimals, NaN where the thin tally is 0); `bins` (per IUVS bin: obs, thin and RT bin means, RT/thin, thin/obs,
    RT/obs); and the geometric means over the bins.
- `checks`:
  - C and C_err of the five check jobs;
  - `thin_limit_max_abs_C_minus_1`;
  - `M256_H5_vs_M512_H5_max_abs_diff_3km_3e5km` and the same for O5.

`data/rt_pixel_average.json`: per job and bin, RT/thin and model/obs, 1-D and 2-D. `data/rt_decomposition.json`: C,
C_err and bin values of the three variants, the photon budget, the first-scattering escape fraction, and
`full_vs_production`. `figure4_rt_values.json` (`make_figure4_rt.py`): per case, line and bin, thin/obs, RT/thin
and RT/obs; geometric means; checks.

## 11. Verification

Status words: PASS = the stated criterion was evaluated and met. FAIL = evaluated and not met. "Reported" = a
number without a criterion stated before it was seen.

### 11.1 Unit tests (`tests/test_rt_kernels.py`, independent analytic oracles): 8 PASS (2026-12-24)

| Test | Oracle | Criterion |
|---|---|---|
| `iso` | unit vectors, mean 0 | norm − 1 < 1e-12; \|mean\| < 5 standard errors |
| `att` | $e^{-p\tau}$; empty level → 1 | exact |
| `tally_index` | points at ρ = 50 km in the four sectors; ρ < 1 km and > 4×10⁶ km | exact bin and sector |
| `sample_u_conditioning` | Gaussian conditioning formula (anisotropic, drifting) | u·k = v to 1e-9; mean within 6 standard errors; covariance within 2 % |
| `ray_uniform_medium` | $\tau = S n L G(v;\sigma)$ for a static, isothermal, uniform medium | 1e-9 relative; a ray at the nucleus is blocked |
| `conservation_thick_h` | photon budget, synthetic n ∝ r⁻² coma with τ ~ 3 | \|imbalance\| < 1e-12, nothing left |
| `conservation_o_j2` | the same for O (J = 2, β = 0.2) | \|imbalance\| < 1e-12 |
| `thin_limit` | cross section × 10⁻⁶ → C = 1 | \|C − 1\| < 0.01 for 100 km < ρ < 10⁴ km |

### 11.2 Checks of the production run (2026-12-23, job 248338)

- Photon conservation: |imbalance| ≤ 5.1×10⁻¹⁵ in all jobs (largest 5.05×10⁻¹⁵, case 5 H). **PASS**.
- Thin limit (cross section × 10⁻⁶, case 5 H): C = 1.000 at every ρ ≥ 17 km. The coded criterion, max |C − 1|
  over all ρ, reports 0.54 and is a **FAIL as coded**. The excess is at ρ ≤ 4 km, where the 2.5-km nucleus hides
  the gas behind it. That is physical, and the thin model has no such occultation.
- Ray resolution and independent random streams (case 5; production vs M256 vs M512), bin level: H bin 1
  0.712–0.727, O bin 1 0.724–0.729, bins 2–3 within 0.008. The spread is ±0.015. **Reported**: this tolerance was
  set after the result was seen.
- The coded per-ρ resolution check is a **FAIL as coded**: max |ΔC| = 0.55 for H and 13 for O. Individual ρ bins
  carry heavy-tailed noise from large-weight photons that start far out and scatter in the inner coma (spikes in
  `rt_correction.png`). Bin-level values average many ρ bins.
- Thin Monte Carlo column vs the run's column: within ~10 % for ρ ≥ 2×10⁴ km; 0.4–1.6 at ρ < 10³ km (sampling noise
  of rare large-weight samples). **Reported**.

### 11.3 Decomposition (2026-12-24, job 253279)

- Variant 3 vs the production C: max |ΔC| = 0, with the same NaN pattern, in all 6 jobs. **PASS**: the production
  run is reproducible.
- Photon budget of variant 3: |imbalance| ≤ 5.1×10⁻¹⁵. **PASS**.

### 11.4 Repository copies vs the original scripts (2026-12-24)

`validation_runs/i3_repo_postprocess_check_20261224/` (outside git) runs every script of this directory and of
`../tools` and compares the outputs with the original products. The criteria were stated in `compare.py` before the
run: byte-identical CSV, or every number equal in the listed JSON sections.

- **node019** (EPYC 7763, the CPU type of the originals; job 257302): **16 PASS / 0 FAIL / 0 ERROR.** Every number
  of the RT run, decomposition, pixel average, optical depth and Figure-4 values is equal; CSV and PNG files are
  byte-identical.
- **node030** (EPYC 9554; job 257282): **4 PASS / 12 FAIL / 0 ERROR.** CSV and PNG files are byte-identical, but
  JSON numbers differ in the last bits and the H Monte Carlo realizations differ (section 9.1).

The record is in that directory's `README.md`; see also [MANUAL.md](MANUAL.md), section 8.

## 12. Results (cases 3 and 5)

### 12.1 RT/thin per observation bin (azimuthal average, production run)

| Case, line | Bin 1, 1-D | Bin 1, 2-D pixel | Bin 2 | Bin 3 |
|---|---|---|---|---|
| 3 H | 0.80 | 0.93 | 0.96 | 0.97 |
| 3 O (J = 2) | 0.87 | 0.89 | 0.92 | 0.94 |
| 3 O (5:3:1) | 0.92 | 0.94 | 0.96 | 0.98 |
| 5 H | 0.73 | 0.88 | 0.94 | 0.97 |
| 5 O (J = 2) | 0.73 | 0.78 | 0.86 | 0.91 |
| 5 O (5:3:1) | 0.84 | 0.88 | 0.93 | 0.96 |

Sun-line versus perpendicular slit orientation changes bin 1 by ≤ 0.04.

### 12.2 Model/observation of the current figures (`make_figure4_rt.py`, table 20261224, 1-D bin means)

| Case, line | Bins | thin/obs, geometric mean | RT/obs, geometric mean | Bin 1: thin/obs → RT/obs |
|---|---|---|---|---|
| 3 H Ly-α | 15 | 0.791 | 0.769 | 1.184 → 0.941 |
| 3 O I (g = 1.05×10⁻⁶ s⁻¹) | 5 | 0.785 | 0.730 | 1.018 → 0.882 |
| 3 OH (0,0) | 7 | 0.897 | – (thin) | – |
| 5 H Ly-α | 9 | 0.854 | 0.807 | 2.547 → 1.851 |
| 5 O I (g = 5×10⁻⁶ s⁻¹) | 7 | 1.350 | 1.213 | 1.979 → 1.439 |
| 5 OH (0,0) | 4 | 1.701 | – (thin) | – |

### 12.3 Decomposition, bin 1 (1-D), variants 1 / 2 / 3

| Case | Line | Bin 1 | Returned by multiple scattering | Bin 2 |
|---|---|---|---|---|
| 3 | H | 0.816 / 0.702 / 0.795 | 0.81 | 0.969 / 0.933 / 0.960 |
| 3 | O, J = 2 | 0.887 / 0.797 / 0.867 | 0.78 | 0.932 / 0.876 / 0.924 |
| 3 | O, 5:3:1 | 0.947 / 0.864 / 0.922 | 0.71 | 0.969 / 0.920 / 0.959 |
| 5 | H | 0.758 / 0.615 / 0.727 | 0.78 | 0.946 / 0.889 / 0.941 |
| 5 | O, J = 2 | 0.744 / 0.622 / 0.727 | 0.86 | 0.865 / 0.792 / 0.859 |
| 5 | O, 5:3:1 | 0.875 / 0.737 / 0.842 | 0.76 | 0.938 / 0.872 / 0.929 |

"Returned" = (variant 3 − variant 2)/(variant 1 − variant 2): the share of the outbound extinction that multiple
scattering returns to the line of sight. Most of the correction is the loss of incoming sunlight. Variant 3 −
variant 1 is −0.017 to −0.033 in bin 1, −0.005 to −0.010 in bin 2, and within ±0.008 beyond.

## 13. Limitations

- **Velocity distributions** are two-moment Gaussians. H has fast and slow populations, so its line core may be
  underestimated.
- **Solar line** taken as flat across the comet profile.
- **Scattering** is isotropic.
- **The Ly-β Bowen pump is not attenuated.**
- **No dust; spherically symmetric coma** (DIM1 runs).
- **The O I lines share one S**, that of 130.217 nm.
- **Case-3 Bowen share.** C for case 3 O uses β = 0.2325, from the AMPS g-factors. The user O I g of case 3
  (1.05×10⁻⁶ s⁻¹) has no direct/Bowen split. If its excess over the AMPS g were direct sunlight, β would be smaller
  and C slightly lower, since the Bowen part is not attenuated. This was not evaluated.
- **The slit orientation and pixel shape** are not in the archive. Both sector selections and the 1-D and 2-D bin
  means are given; the figures use the azimuthal average and 1-D means.
- **OH** has no RT. For H and O, (1 − C)/⟨τ⟩ in bin 1 is 0.16–0.31. Applied to the upper-bound OH ⟨τ⟩ of
  section 7, it suggests ≤ 2 % (case 3) and ≤ 4 % (case 5). This is an extrapolation, not a calculation.
- **Per-ρ noise.** C is not smoothed; its per-ρ Monte Carlo noise is visible inside ~10³ km.

## 14. Provenance

| Item | Value |
|---|---|
| Original scripts | `validation_runs/i3_figure4_122326_20261223/scripts/{rt_thick_correction,optical_depth,rt_pixel_average,rt_decomposition,rt_check_bins,make_figure4_o3g105_rt}_122326.py` (outside git) |
| Production run | job 248338, 2026-12-23, 11 processes; output copied to `reference/rt_correction_20261223.json` (SHA-256 `1bd37af9337d6602805ea15b…`) |
| Decomposition | job 253279, 2026-12-24, node019 (8 cores), 6 processes, 23 min 20 s |
| Runs | `validation_runs/i3_qfit_campaign_20261123/sa1982_vh/case{3,5}_np128/production`, output 6; executable built from AMPS `c42b555` + the DIM1 domain-boundary fix (= `848e9c5`) |
| H profiles | case 3 `pic.H.s=0.out=6.dat` SHA-256 `e210b9e6…`; case 5 `4d4883bc…` |
| O profiles | case 3 `pic.O.s=2.out=6.dat` SHA-256 `a86d0d90…`; case 5 `bdff845b…` |
| Software | Python 3.12.9, numpy 2.3.2, matplotlib 3.10.5 |
| Word manual | `validation_runs/i3_figure4_122326_20261223/RT_MODEL_MANUAL_122326.docx` (29 equations, 23 tables, 9 figures; outside git) |

## 15. Proposal-physics RT (`rt_full.py`, 2026-12-26)

This section covers the physics taken from `Comet_Radiative_Transfer_Proposal_v7.md` (AMPS root, outside git), as
accepted by the user on 2026-12-26. It is implemented in a separate module; `rt_thick_correction.py` and
`reference/rt_correction_20261223.json` are unchanged.

The campaign record is `validation_runs/i3_rt_proposal_physics_20261226/PROPOSAL_PHYSICS.md` (outside git). It
holds all tables, logs, and the production and check outputs.

### 15.1 Model

Every option has the 12-23 behaviour as its legacy value. The full set (`FULL` in `rt_full.py`) is:

- **atomic:** NIST ASD f, λ and A of each O I triplet line. Koskinen et al. (2010) is a sensitivity case.
- **pump:** the per-atom solar rate g_J(ṙ + u·k_in) of each absorbing level, from the AMPS resonance-fluorescence
  tables:
  - KVB2022 direct, per J;
  - SUMER Ly-β Bowen, per J;
  - IKL2020 H Ly-α (`rt_physics_data.ikl2020_rate`, equal to the AMPS C++ to 1e-12).
- **pops:** O(³P2, ³P1, ³P0, ¹D2, ¹S0) populations along the flow (`rt_o_populations.py`), from the radial flux
  equation dF/dr = r² P + M F / V_r with exact exponential steps. Its ingredients:
  - nascent split by channel: H₂O → H₂ + O gives O(¹D); H₂O → 2H + O gives O(³P) 5:3:1; OH → O + H is split over
    ³P/¹D/¹S in proportion to the run's state-resolved rates;
  - NIST radiative rates;
  - pumping redistribution;
  - no collisions (collisions are a bracket).
- **phase:** p(μ) = 1 + W(3μ² − 1)/4. Ly-α uses W = 1/3. O I uses W_ij = w_i w_j with w = (0.1, −0.5, 1) for lower
  J = 2, 1, 0; for the NIST branches the blend is nearly isotropic.
- **bowen:** the Ly-β pump is attenuated by:
  - O, through its pump lines;
  - H Ly-β, with the line offset c(λ_O − λ_Lyβ)/λ_Lyβ = +11.6 km/s;
  - the continuum.
  It is also shadowed by the nucleus.
- **continuum:** H₂O + OH + CO₂ photoabsorption (Leiden database) on every ray. A photon interacting in the line is
  absorbed with probability κ_c/(κ_line + κ_c). H₂O and OH are scaled by Q_user/Q_run; CO₂ is not.
- **sunflux:** a point Sun.
- **illum:** directional; the spherical average is a bracket.
- **hmix:** one Gaussian; the two-Gaussian H is a bracket.

The correction is C = thick / thin_full: thin_full uses the same atoms, pumps, populations and phase function, with
no attenuation. The thin-model factors are written to the JSON (`systematics`); they are not part of C:

- P, the Ly-α phase factor: 0.9214 in case 3, 0.9504 in case 5;
- the O population/pump factor: bin 1 0.936 in case 3, 1.032 in case 5.

Until 2026-12-26 they were not applied to the figures. Since 2026-12-27 (user decision) `make_figure4_rt_compare.py`
multiplies the new-RT curve by them (section 15.10); `--no-thin-factors` gives the 12-26 figures.

The estimator, the 88 ρ bins and the four sectors are those of section 4. The weight budget closes exactly:
injected = escaped + nucleus + continuum-absorbed + left.

### 15.2 Data (`reference/physics_data/`, downloaded 2026-12-27T02:00Z, manifest in the campaign `raw/`)

The folder was named `proposal_data/` until 2026-12-27; it was renamed because the proposal is not in git. The
files and their SHA-256 are unchanged. The campaign records and the 12-26 `rt_full` outputs (key `proposal_data`
of their `inputs`) use the old name; `rt_full.py` now writes the key `physics_data`.

- **NIST ASD:**
  - O I 60–150 µm (³P fine-structure A values);
  - O I 295–298, 557–559 and 629–640 nm (¹D and ¹S decays);
  - H I Ly-α and Ly-β.
- **Leiden photodissociation database** (Heays et al. 2017): H₂O, CO₂ and OH 0.1-nm files. The CO file is kept but
  not used, because CO absorbs in discrete bands.
- **LISIRD FISM2 daily high-resolution spectra:** 2025-10-20..21 (case 3) and 2025-10-15..19 (case 5); used by the
  shielding audit only.

### 15.3 Production (2026-12-26, node001–024)

- Three jobs (261257–261259): `runs/prod1/run_prod.sh` in the campaign.
- Samples: 2.56 M per entry; 64 (H) or 32 (O) sub-jobs; seed 20261226.
- 27 feature sets: each option alone, the full set, the brackets, and the checks.
- Wall time: 8, 21 and 15 min with 128 processes.

### 15.4 Checks of the production (criteria fixed before the results were read)

| Check | Result |
|---|---|
| K1 budget closure ≤ 1e-12 | PASS (2.1e-15) |
| K2 thin limit (opacities × 1e-6): \|C − 1\| ≤ 3σ + 1e-3, bins 1–3 | PASS (C = 0.9998–1.0000) |
| K3 512 vs 256 ray nodes: \|ΔC\| ≤ 3σ, bins 1–3 | PASS |
| K4 legacy options vs `rt_correction_20261223.json`: \|ΔC\| ≤ 3σ, bins 1–3 | PASS (bin 1: −0.0051, −0.0025, +0.0008, −0.0005) |

- **K4 old bins.** The old bin values are now recomputed from the old C with the current runs and Q table. In the
  first build the case 3 O value was the stored 0.8674; with the 20261224 table it is 0.8670. ΔC moved from −0.0030
  to −0.0025, and K4 passes either way (regression build, `runs/reference3_regression` of the campaign).
- **K4 baseline.** It is an option (`--old-reference`). K4 is SKIPPED when the baseline was made from other runs or
  another Q table.

### 15.5 Unit tests (`tests/test_rt_full.py`): 7 PASS / 3 FAIL / 0 ERROR

The three FAILs are kept as recorded; their criteria were not changed:

- **T4(c):** the declared fast-decay limit "³P2 ≥ 0.999" ignored the atoms born in ³P1/³P0 (min 0.9987).
- **T4d:** the node-value oracle vs the step-averaged solver gives 5 % at the noisy inner AMPS nodes.
- **T8:** the Ly-α rate vs `i3_cases.csv` differs by 4.5e-5; the case table was made with rounded constants. The
  exact comparison with the compiled AMPS C++ (T8b) passes to 1e-12.

The full list is in the test docstring and in the campaign record, section 4.1.

### 15.6 Regime check and photolysis audit

- **Regime check** (`regime_check.py`):
  - The damping-wing bound a τ0 is < 1 except case 5 H (1.17; an upper bound).
  - Stimulated emission is negligible (occupation number ≤ 3e-7).
  - Upper-level quenching is negligible (ν/A ≤ 2e-5).
  - O(³P) fine-structure collisions exceed A(³P1→³P2) inside about 5,000 km. There are no rate coefficients with
    H₂O, so they enter as a bracket.
- **Photolysis audit** (`audit_photolysis_shielding.py`, FISM2 × Leiden):
  - The thin H₂O rate agrees with the run's rate within 1–2 %.
  - Share of events where τ_J > 0.05: < 1 % except case 5 H₂O (1.12 %, FAIL by the declared rule; event deficit
    0.34 %).
  - No change is applied.

### 15.7 Result: RT/thin in the IUVS bins, 12-23 → 12-26 (azimuthal average, 1-D bin means)

The new values in this table are C alone, without the thin-model factors; section 15.10 gives them with the factors.

| Case, line | Bin 1 | Bin 2 | Bin 3 | Geometric-mean RT/obs |
|---|---|---|---|---|
| 3 H | 0.7949 → 0.7880 ± 0.0025 | 0.9597 → 0.9628 | 0.9724 → 0.9763 | 0.769 → 0.769 |
| 3 O | 0.8670 → 0.8826 ± 0.0030 | 0.9237 → 0.9247 | 0.9417 → 0.9438 | 0.730 → 0.733 |
| 5 H | 0.7268 → 0.7291 ± 0.0022 | 0.9411 → 0.9428 | 0.9650 → 0.9663 | 0.807 → 0.808 |
| 5 O | 0.7272 → 0.7730 ± 0.0020 | 0.8590 → 0.8742 | 0.9138 → 0.9233 | 1.213 → 1.232 |

- Case 5 O is the only change well beyond the noise. Almost all of it comes from the evolved O populations
  (ΔC +0.043 in bin 1): ³P1, ³P0 and O(¹D) atoms see less optical depth than all-³P2.
- Brackets of the full bin-1 C:

  | Bracket | Case 3 O | Case 5 O |
  |---|---|---|
  | all ³P2 | 0.855 | 0.721 |
  | 5:3:1 nascent | 0.881 | 0.779 |
  | collisions | 0.880 | 0.764 |
  | Koskinen | 0.879 | 0.782 |

  | Bracket | Case 3 H | Case 5 H |
  |---|---|---|
  | spherical illumination | 0.778 | 0.716 |
  | two-Gaussian H | 0.779 | 0.719 |
- A few inner nodes (ρ = 41–97 km) of the O curves are noisy (C > 1 ± 1–10). Clipping them would change case 3 O
  bin 1 by −0.0035. The stored C is unchanged.

### 15.8 Code versions and reruns

- **Installed vs production.** The installed `rt_full.py` differs from the production copy (campaign
  `runs/prod1/rt_full_as_run.py`, SHA-256 `ae01ee04…`) in two ways:
  - the docstring;
  - the sub-jobs of an entry are now summed in sub-job order, where the production summed them in completion order.

  A rerun is therefore bit-identical whatever the process count, and it reproduces the production to rounding
  (about 1e-16 relative).
- **Helper scripts.** `make_rt_reference.py`, `regime_check.py` and `audit_photolysis_shielding.py` take the common
  run options since 2026-12-26 (they used only the default campaign before).
  - `make_rt_reference.py` also gained `--old-reference`, `--install-dir` and a default date of today.
  - The reference built with the new version on the production output has the same feature table, thin-model
    factors and K1–K3 as the stored build. Only the K4 case 3 O old bin differs, as described in 15.4.
- **After an AMPS rerun.** Use `run_rt_postprocessing.sh` (MANUAL.md, sections 4.12 and 5.5). It runs both models
  on the new runs and checks the new code's legacy mode against the old code on those same runs (K4).

### 15.9 Limitations specific to section 15

- **Populations:** O populations come from a 1-D flux model of the AMPS moments, not from J-tagged particles.
- **H velocities:** the H velocity distribution is the single drifting Gaussian of section 3.3. The two-Gaussian
  mixture is a model bracket.
- **Collisions:** fine-structure collisional relaxation has no rate coefficients.
- **Damping wings:** these are not modelled (case 5 H bound 1.17).
- **Photolysis rates:** shielded photolysis rates would need an AMPS rerun.

### 15.10 Thin-model factors applied to the figures (2026-12-27)

On 2026-12-27 the user decided to apply the thin-model factors of the new physics to the comparison figures.
`make_figure4_rt_compare.py` now plots the new RT as thin × Φ(ρ) × C_new(ρ); the red curves are unchanged.

- **Definition.** Φ(ρ) = excitation_per_atom × phase_factor_P / g_ref = thin_full / thin_ref / g_ref (azimuthal
  average of the reference JSON; g_ref = `systematics.g_ref_s-1`).
  - The numerator is the optically thin brightness per atom of the full excitation physics:
    - H: the Ly-α phase function and the IKL2020 solar line over the H velocity distribution;
    - O: the evolved level populations, the solar line shapes, the phase function and the unattenuated Bowen pump;
    - both: the point-Sun flux variation.
  - The denominator g_ref is the direct + Bowen rate of one atom at rest in the comet frame at the heliocentric
    velocity ṙ: H in 1s, O in ³P2.
  - The user's g (Q table) is therefore read as the g of such an atom. For O, a g that already assumes another
    J distribution would make Φ count the population effect twice or wrongly.
- **Interpolation.** Φ is interpolated log-log in ρ like C. The log-log interpolation of Φ × C equals the product of
  the two interpolations.
- **Option.** `--no-thin-factors` sets Φ = 1 and reproduces the 12-26 figures.
- **Values file.** `figure4_rt_compare_values.json` has three new-RT columns per bin:
  - `new_thin_factor` (Φ);
  - `new_C_over_thin` (C alone; its Monte Carlo error is `new_C_over_thin_err_mc`);
  - `new_rt_over_thin` (Φ × C, the plotted curve).

  In the 12-26 file, `new_rt_over_thin` was C alone and its error was `new_rt_over_thin_err_mc`.

**Values per IUVS bin** (bin means over the thin model; `validation_runs/i3_rt_thin_factors_20261227/runs/
figure4_thin_factors/figure4_rt_compare_values.json`):

| Case, line | Bin 1: Φ, C, Φ × C (old) | Bin 2: Φ × C (old) | Bin 3: Φ × C (old) | Geometric-mean RT/obs: old, new C only, new Φ × C |
|---|---|---|---|---|
| 3 H | 0.9282, 0.7880, 0.7318 (0.7949) | 0.8945 (0.9597) | 0.9065 (0.9724) | 0.769, 0.769, 0.714 |
| 3 O | 0.9358, 0.8826, 0.8267 (0.8670) | 0.9027 (0.9237) | 0.9348 (0.9417) | 0.730, 0.733, 0.718 |
| 5 H | 0.9561, 0.7291, 0.6975 (0.7268) | 0.9017 (0.9411) | 0.9236 (0.9650) | 0.807, 0.808, 0.773 |
| 5 O | 1.0322, 0.7730, 0.7979 (0.7272) | 0.8970 (0.8590) | 0.9470 (0.9138) | 1.213, 1.232, 1.266 |

- **Size of Φ.** For H, Φ is nearly flat: 0.928–0.929 (case 3) and 0.956 (case 5) in all bins. It shifts the whole
  profile down by 7 % and 4 %, so it is a change of the thin model rather than a transfer effect.
- **O.** Case 3 O, Φ is 0.936 in bin 1 and rises to 1.00 by bin 5. Case 5 O, it is 1.026–1.032.
- **Combined effect on case 5 O.** Its new RT curve is now 0.071 above the old one in bin 1 (0.0458 from C, the rest
  from Φ).
- **Checks** (criteria in the campaign `logs/criteria.txt`, fixed before the runs):
  - R1: run with `--no-thin-factors`, against the 12-26 figure values: 490 numbers identical, and 14 of 14 PNGs
    byte-identical. PASS.
  - R2: the bin means of Φ in bins 1–3, recomputed by the figure script, equal `systematics.thin_level_factor_bins`
    to ≤ 1e-6; they are equal to the last bit. PASS.
  - R3: visual check of the combined and individual figures. The combined figure's legend needed two lines; it
    was fixed and checked again.
  - R4: `make_rt_reference.py` after the note-text edit, rebuilt on the production output: 2108 values identical
    to `runs/reference3_regression`, apart from the note. PASS on the second run. The first run gave the input
    paths as absolute paths, so the `production_files` keys differed, with the same SHA-256; by the literal
    criterion that run was a FAIL.
- **Note text.** In the 12-26 reference JSON the `systematics` note says "not applied to the figures". For O it
  also says "attenuated Bowen pump", which is wrong: the thin tally has no attenuation. The JSON is kept unchanged.
  `make_rt_reference.py` writes the corrected note in new builds.
- **Figures.** They are in `validation_runs/i3_rt_thin_factors_20261227/runs/figure4_thin_factors/`, with the
  same names as the 12-26 set. The 12-26 figures in `i3_rt_proposal_physics_20261226/runs/figure4_compare/` are
  unchanged.
