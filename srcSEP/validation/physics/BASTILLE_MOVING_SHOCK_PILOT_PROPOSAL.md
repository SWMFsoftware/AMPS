# Completing the AMPS moving-shock source and running a four-rank Parker pilot

**Proposal for independent review · 14 December 2026 · working tree based on `21ecfac2c7a3e09747a9c6d5af5d1038d2629e23`**

## 1. Decision and intended result

**Amendment for review, 15 December, revision 3.** [Particle scattering and return](../../PARTICLE_SCATTERING.md)
specifies separate seed and net-release fractions, a deck-selected accelerator
and an `absorb` or `pass` switch. These additions are proposed for the field-line
input reader. The downstream depth and boundary study in §4.2 must precede
the native campaign. The most promising result is a conditional history of
first acceleration above 100 MeV. In the completed grid pilot, the remote
end affected the late observer flux by more than 1% in all three threshold
bands. Keep the observer results as conditional comparisons. Source
attribution requires a supported sheath and a bound on omitted returns.
[Grid pilot boundary results](../../PARTICLE_SCATTERING.md#conditional-grid-pilot-results)

Approve a controlled calculation of one expanding shock on one advected magnetic line. Follow the proton population through acceleration, escape, return and cooling until the front reaches 1 AU. The main question is **when production above 100 MeV weakens, and whether that change reaches 1 AU while the >10 MeV intensity is still rising**. Any inferred weakening time is conditional on the assumed coronal field, density and early front speed through the normal Alfvén Mach number. A rise, decline or unresolved trend is a legitimate outcome. Do not impose a declining injection amplitude, compression history or maximum energy.

**The fast-shock root selection is repaired.** Before the repair, a one-second sweep exposed 43 missing jumps and 14 compressions on the wrong branch. One of those jumps returned 3.931 in place of 1.028, which could produce a spuriously hard spectrum. Section 3 retains the diagnosis and links to verification. The four-rank material replay reached the 1 AU proxy. The deterministic full-domain grid pilot has completed. Its independent accuracy check and the native two-way Parker exchange remain open. [Grid pilot implementation](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-tube-grid-pilot)

| Deliverable | What the result establishes |
|---|---|
| Front and source history | Which shock states can accelerate, how the seed supply changes, and when confinement becomes weak at each energy |
| Full-domain deterministic calculation | First time-dependent acceleration, escape and observer profiles, including a downstream volume. Provides a comparison for the native transfer algorithm. |
| **Native four-rank pilot** | The AMPS Parker mover, moving line and accelerator exchange particles both ways and give converged, accounted results under the stated physical assumptions. |
| Observation plots, deferred | Only the nominal pilot may be overlaid after independent P3 selection. Until then publish modeled histories and coverage masks alone. |

The old [fixed-spectrum control](BASTILLE_PARKER_PILOT.md) used a plane at 1,150 km/s and a constant phase-density index 5.109. The [fit to HSTOF channels 7–9](run_bastille_parker.py#L320) is recorded in `radiation-pilot-v1/hstof-baseline/results.json` at `source.momentum_slope` (5.10883656, whole-file SHA-256 `a337c74850ec5a505ed145ad53f88098d83602eeb37bd2c3dabc590cb35fd27b`). Between the two selected hours [the control's >100 MeV intensity rose 49%](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#four-rank-fixed-source-comparison) while GOES-8 fell 81%. Keep that result as a control. It cannot test a weakening source.

This document makes the [Sun-to-1 AU proposal](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md) actionable for an **experimental pilot**. It retains the [matched transport, source and energy rules](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#55-matched-shock-layer-and-exterior-required-for-p3). The diagnostic sphere and analytic magnetic field below are explicit modeling assumptions. They do not qualify the Bastille Day geometry. The independently reconstructed event run, called P3 in those documents, its yield fit and observational validation remain **SKIP**. Keep the existing D3 thresholds. Move the physics decisions ahead of the pilot.

## 2. A concrete first case

### Selection before any particle run

The [v1 design record, revision 3](bastille_moving_shock/pilot_design_v1_review3.json) declares the nominal choices and perturbations now. It is proposed for review. The two GOES hours and old comparison are already known, so the eventual comparison remains retrospective. Separating the following records prevents the pilot from becoming a way to choose P3 by its GOES residuals.

1. **Before the first moving-source particle calculation**, including the deterministic history, archive the approved record and hash, this plan, the §6 matrix, the [Sun-to-1 AU decision contract](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#6-work-package-d--execute-and-compare), input selectors, exposure rules, approval and date. Fix the empty start, 0.10 MeV seed, swept-proton law, trial yield, matched return, isotropic Bohm factors, confinement and transition, prescribed exterior scattering, smooth work and §4.2 downstream continuation as the shared nominal physics. The downstream model must independently qualify for P3. If it cannot, leave P3 unavailable. The only amplitude fit allowed is the single D2 fit. No pilot particle outcome may select physics, an observer, an input history, an operator or a calibration.
2. **Open event inputs** are the connected front including formation and standoff, plasma and field histories, ephemerides, line connection, and instrument response, backgrounds and uncertainties. Use the [event evidence in work packages B and C](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#4-work-package-b--event-reconstruction-and-data-admission). Before step 1 closes, specify candidate products, quality and coverage cuts, the geometry fitting loss, weights from independent errors and tie handling. Require a unique admitted reconstruction using imaging, radio, ACE/SOHO/Wind timing, fields and plasma alone. Determine connection from ephemerides and independently bounded transverse coherence, and instrument settings from calibration data and documentation. Carry uncertainty in that reconstruction. Missing constraints or unresolved competing primaries leave D3 **SKIP**. The pilot sphere, analytic field and sensitivity cases are ineligible as substitutes.
3. **Before any observational overlay or physical P3 run**, seal the independently chosen event inputs, comparison operators and decisions with hashes. Keep the design and model-only reporting processes separate from the observation reader. Give those processes only approved inputs and exposure metadata. A manifest audit may check archive integrity separately. Require the reader to match both records, source and applied runtime settings before joining fluxes. Permit only the nominal pilot for a descriptive overlay and primary P3 for D3. A later physics change opens a separate exploratory study. Keep the original selection and outcome visible.

### Clock and trajectory

Use the [proposed v1.3 provider input](bastille_moving_shock/conditional.event). The [SOHO/LASCO catalog file](https://cdaw.gsfc.nasa.gov/CME_list/UNIVERSAL/2000_07/yht/20000714.105407.w360h.v1674.p273s.yht) identifies three leading-edge measurements in running-difference images. Use the rows below its `# HEIGHT` header. This is a halo CME. The three image position angles are 270.6°, 271.8° and 275.6°. They describe a narrow range of sky-plane directions and give no out-of-plane angle or unique shock apex. The width entries and fitted onset are separate quantities. Preserve the original file unmodified when preparing the pilot. Its SHA-256 is `434804a053d6ee0ec2a181e51dab9a489ed6e6d2f9cb888063c4897a12df318b`.

| Input time UTC, July 2000 | Radius proxy | Model time from first knot, s | Interpretation |
|---|---:|---:|---|
| 14, 10:54:07 | 5.21 solar radii | 0 | LASCO C2 projected leading edge |
| 14, 11:18:06 | 8.82 solar radii | 1,439 | LASCO C3 projected leading edge |
| 14, 11:42:53 | 12.25 solar radii | 2,926 | LASCO C3 projected leading edge |
| 15, 14:37:00 | 1 AU | 100,272 | Terrestrial sudden commencement used as an arrival proxy |

For this trial assume a common 499 s light time for the three images, zero standoff and unit deprojection. Keep the local arrival time as recorded. Set the model epoch to **14 July 10:45:48 UTC**. Use the existing monotone piecewise cubic Hermite interpolant (PCHIP) and its derivative for radius and normal speed, with a radial normal. The last 97,346 s span has no interior height constraint. The interpolant supplies that entire history. Do not extrapolate the catalog acceleration or force the old 1,150 km/s endpoint. A constant-speed control connects the same first and last knots over the same duration, omitting the two interior knots.

A second trajectory assumes a common **30° out of the plane of the sky**. Multiply the first three radii by $\sec 30^\circ$, keep all four times and the last radius fixed, and recompute the PCHIP and its derivative. This is a geometric sensitivity to an assumed inclination. No image position angle is used as that inclination. The initial speed changes from 1,814 to 2,095 km/s and the terminal speed from 1,296 to 1,024 km/s. Report both shifts.

The front calculation lasts **27 h 51 min 12 s**. The plots retain the original reporting interval from 14 July 10:03 through 15 July 15:00 UTC. Add 2,568 s to provider time for the reporting clock. Mark unsupported exposure intervals using time metadata alone. Even within support, the first fast shock may occur later than the first image. The first superfast sample in the one-second sweep occurs at 1,498 s (11:10:46 UTC). The old GOES record contains >100 MeV protons before that time. Preserve the prehistory gap. Report any delayed or missing high-energy population under this empty-start assumption.

### Ambient, connection and accelerated particles

| Input | Proposed pilot choice | Physical or numerical reason |
|---|---|---|
| Field | [Analytic potential-field source-surface quadrupole](bastille_moving_shock/analytic_quadrupole.csv), only real coefficient $g_{20}=-10^{-4}$ T before calibration. Source surface $2.5R_\odot$, rotation $2.86533\times10^{-6}$ rad/s. | Use an axisymmetric equatorial open tube so local scalar jumps are independent of longitude. Calibrate once to 9.86184 nT at $(1\,{\rm AU},0,0)$ in heliocentric inertial coordinates at model time zero. |
| Plasma | Transonic Parker wind selected by 582.5 km/s at 1 AU, $n_e=n_p=3.77$ cm$^{-3}$ there, $T_p=512696$ K, assumed $T_e=200000$ K, zero alpha abundance, $\gamma=5/3$. | Reference scales from the [near-exposure study](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#2-a-local-calculation-with-the-existing-amps-shock). As in [provider v1.3](../../../src/models/sep_corona_swcme/shock_front/README.md), wind speed selects the transonic profile. Species temperatures separately set jump pressure. This is a prescribed background. |
| Line and sampling | Trace through the calibration point at the first knot, starting at $1.1R_\odot$ with nominal outer radius 2 AU. Advect the line. Use the crossing of **1 AU** as the primary virtual observer. | Confirm full material and derivative support before transport. Extend line, asset coverage and boundary independently for 4 AU and farther checks. A radial sample has no claim of spacecraft connectivity. |
| Magnetic flux | Use the native tube's conserved positive $\Phi$ throughout, record its value in Wb and normalize source diagnostics per Wb. | Repeat with doubled flux. Extensive inventories and rates double while local densities and intensities remain invariant. |
| Source | Start empty, $\eta_{\rm seed}=10^{-6}$, proton kinetic energy 0.10 MeV. Repeat with 0.30 and 1 MeV. | No channel fit. Seed input and accelerated output have separate counters. Keep the full Rankine–Hugoniot compression without any legacy spectral cap. |
| Scattering | Prescribed, no particle–wave feedback. Isotropic Bohm diffusion in the accelerator with multiplier 1 on each side, using the local field. Normal precursor scale $L_c=10^8$ m and transition thickness $L_c$. | Retain the [smooth transition law](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#55-matched-shock-layer-and-exterior-required-for-p3). Outside, $\lambda_\parallel=0.06892\,{\rm AU}\,(R/{\rm AU})(p/p_{\rm ref})^{1/3}$, $T(p_{\rm ref})=0.4834$ MeV, $\kappa_\parallel=v\lambda_\parallel/3$. |
| Momentum and time | Report 0.10 MeV–3 GeV. Start the computational grid at 0.01 MeV and extend beyond 10 GeV, with 64 bins per decade of momentum, then 128 and 256. Use 60 s host windows and shorter internal steps. | Align seed centers or deposit by two neighboring kinetic energies conserving number and energy. Include threshold faces. Extend both momentum ends until losses and later cooling into the observing bands are bounded. |

The diagnostic sphere uses one common trajectory for all instruments. The [archive preparation](../../test/event_2000_07_14/README.md) gives a 61–107 s ACE-to-SOHO arrival lag. A radial plane at the historical 1,150 km/s gives 245 s, a warning against interpreting this sphere as the actual front. The virtual 1 AU endpoint is a convention. An additional 0.016 AU at 1,296 km/s would take about 31 minutes. Preserve the original clock and use the earlier of model passage and each instrument's own limit in §7. Use actual observer ephemerides in P3.

## 3. A newly identified blocker in the shared shock solver

**Implementation update, 15 December 2026.** The regular fast-shock branch repair is implemented. The historical results below document the bug before the repair. After repair the same first-hour sweep resolves all 2,103 superfast samples and retains all 1,498 subfast samples. The six background and projection variants also have no failed jumps on their minute grids. The [execution record](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work) documents the separate material-line run and the remaining particle-transport work.

I compiled the [ray sizing probe](bastille_moving_shock/front_sizing.cpp) against the working-tree front and coronal libraries. It calls `Provider::EvaluateRay` and `EvaluateFrontPoint` on the positive HCI x axis. Each time is a separate query. The [independent inspection](bastille_moving_shock/inspect_front.py) solves for oblique fast compression using the upstream scalar fields alone. It supplies no replacement state to AMPS.

| Sampling | Queries | Subfast | Missing jump | Returned on wrong branch | Remaining superfast |
|---|---:|---:|---:|---:|---:|
| 60 s through 1 AU, plus endpoint | 1,673 | 25 | 1 | 1 | 1,646 |
| 1 s through the first hour | 3,601 | 1,498 | 43 | 14 | 2,046 |

The two grids overlap. On the 2,046 remaining first-hour states the largest absolute compression difference was $6.0\times10^{-15}$. At 1,680 s the provider gave $M_f=1.01690$, $r=3.93078$ and downstream normal Alfvén Mach number 0.514. The independent root gives **1.02787**. The corresponding steady indices would be 4.02 and 110.64, respectively. At 1,980 s the provider refused the jump, while the independent root gives **1.07625**.

The [current scan](../../../src/models/sep_coronal_cme/src/mhd_jump_solver.cpp#L282) skips invalid candidates while retaining the previous valid endpoint. A bracket can span a negative-pressure interval or a singularity. The [final check](../../../src/models/sep_coronal_cme/src/mhd_jump_solver.cpp#L365) tests entropy and downstream subfast flow but omits downstream super-Alfvénic flow. For a regular oblique fast shock the normal speeds must satisfy $u_1>c_{f1}$ and $v_{An,2}<u_2<c_{f2}$. See [the evolutionary condition for fast MHD shocks](https://pmc.ncbi.nlm.nih.gov/articles/PMC12107098/) and [oblique shock jump relations](https://farside.ph.utexas.edu/teaching/plasma/Plasma/node105.html).

**Independent derivation.** Put $m=\mu_0\rho_1u_1^2/B_n^2$, $z=B_{t1}^2/B_n^2$ and $P_i=p_{{\rm gas},i}/(\rho_1u_1^2)$. At finite obliquity the field amplification $K$ and downstream pressure follow from tangential and normal momentum. Energy conservation in the de Hoffmann–Teller frame gives

$$
K=\frac{r(m-1)}{m-r},\qquad P_2=P_1+1-\frac1r+\frac{z(1-K^2)}{2m},
$$
$$
\frac{1+zK^2}{2r^2}+\frac{5P_2}{2r}
=\frac{1+z}{2}+\frac{5P_1}{2}.
$$

At 1,980 s, $m=1.0942853$. The first zero of $P_2$ is near 1.0768911. The existing scan can pair 1.07617285 and 1.10986424 across the pole. The fast root is between the lower endpoint and the first zero of pressure. The inspection uses the nominal first hour and the one- and two-hour sensitivity samples.

**Why this is the first pressure zero.** On $1<r<m$,

$$
P_2'(r)=r^{-2}-\frac{zr(m-1)^2}{(m-r)^3},\qquad
P_2''(r)=-2r^{-3}-\frac{z(m-1)^2(m+2r)}{(m-r)^4}<0 .
$$

With $P_2(1)=P_1>0$, an increasing branch cannot contain a zero. The inspection brackets the descending branch from $\max(1,m/[1+(z(m-1)^2)^{1/3}])$ to the floating-point predecessor of $m$. It checks both pressure signs and the derivative at the root before solving the energy equation on the positive-pressure side below the compression limit. Failure to isolate that zero stops the inspection. The offset from $r=1$ in this diagnostic is specific to these finite samples.

**Required repair before injection.** Restrict regular oblique trials to the connected positive-pressure interval with $1<r<\min(m,(\gamma+1)/(\gamma-1))$. Locate the physical endpoint adaptively, remove the trivial identity root analytically or use a stable divided residual, and never bisect across invalid states. Check the full branch ordering, entropy and original conservation residuals independently. Treat exactly parallel, perpendicular, field-null and switch-on limits separately. Keep unsupported degeneracies explicit. Trace the fast threshold with error control rather than skipping the first weak jumps. Audit other users of this shared kernel, including prior SEP and CME cases. Any changed physical result needs an explained difference before updating references.

### What the pilot would test

The regular samples illustrate why the escaping spectrum must be calculated. Define $T_B$ by $\kappa_{B1}/u_1=L_c$ under the stated isotropic Bohm assumption. This instantaneous confinement scale does **not** fix the energy reached by the particles.

| Hours since first knot | Front speed, km/s | Compression | Seeds per Wb per s | $T_B$, MeV |
|---:|---:|---:|---:|---:|
| 1 | 1,548 | 1.418 | $1.11\times10^{15}$ | 430 |
| 2 | 1,544 | 2.461 | $8.94\times10^{14}$ | 148 |
| 4 | 1,536 | 3.577 | $7.22\times10^{14}$ | 44.8 |
| 10.5 | 1,495 | 3.769 | $5.37\times10^{14}$ | 7.35 |
| 20 | 1,403 | 3.727 | $4.18\times10^{14}$ | 2.09 |
| 27.85 | 1,296 | 3.641 | $3.39\times10^{14}$ | 1.06 |

Compression initially rises even as the front slows. The first minute samples below 100 and 10 MeV in $T_B$ occur at 2 h 32 min and 8 h 57 min. The strongest compression comes later. The modeled shock could produce very little early high-energy flux under these assumptions. Measure that result and its numerical resolution. Do not restore the old power law to fill an empty channel.

### Sensitivity of the first hours to the upstream state

The L1 values fix the normalization of an assumed stationary wind. At 582.5 km/s a constant-speed transit over 1 AU takes 2.97 days. That is a transit scale measured back from the **15 July sampling time**. It gives neither the eruption-time coronal state nor an exact parcel launch date. At 1,980 s the trial has $\beta=0.0070$, upstream field inclination $4.02^\circ$ and $m=1.0943$. By one hour the three values are 0.0113, $4.90^\circ$ and 1.485. This approaches the switch-on limit, but the upstream tangential field remains finite. Use the oblique solution. On the regular branch $r<m$, so a modest change in Alfvén speed can change the weak-shock slope sharply.

I ran the [one-input variations](bastille_moving_shock/size_variants.py) through the same provider. Each row has 1,673 independent ray queries. The two columns of triples give **compression, steady diagnostic index $q$, instantaneous $T_B$ in MeV**. The last column gives elapsed time to the first minute sample below 100 MeV immediately following one at or above it. It does not measure the last accelerated proton.

| Input changed from nominal | $m$ at 1 h | 1 h · $r$, $q$, $T_B$ | 2 h · $r$, $q$, $T_B$ | Scale crosses 100 MeV |
|---|---:|---|---|---:|
| None | 1.485 | 1.418, 10.18, 429.8 | 2.461, 5.05, 148.5 | 2 h 32 min |
| Field ×0.6 | 4.124 | 3.339, 4.28, 242.2 | 3.813, 4.07, 86.7 | 1 h 50 min |
| Field ×0.8 | 2.320 | 2.129, 5.66, 333.6 | 3.336, 4.28, 117.2 | 2 h 13 min |
| Field ×1.2 | 1.031 | 1.018, 168.75, 530.6 | 1.804, 6.73, 180.5 | 2 h 50 min |
| Density ×0.8 | 1.188 | 1.154, 22.42, 429.8 | 2.041, 5.88, 148.5 | 2 h 32 min |
| Density ×1.2 | 1.782 | 1.677, 7.43, 429.8 | 2.831, 4.64, 148.5 | 2 h 32 min |
| Heights deprojected by 30° | 2.231 | 2.041, 5.88, 349.6 | 3.209, 4.36, 128.2 | 2 h 21 min |

At fixed inflow and inclination, $m\propto n_p/B_1^2$ while $p_B v_B=3eB_1u_1 L_c$ for the nominal Bohm multiplier. A weaker field can harden the slope while reducing confinement. Changing density also changes swept seed supply. The downstream field angle to the normal is 41.3° at one hour and 53.6° at two hours in the nominal case. Recompute $|B_2|$ and its direction for every history since both enter the downstream calculation.

All 14 tabulated compressions differ from independent oblique roots by less than $1.4\times10^{-14}$ in absolute value. Elsewhere on the minute grids the ×0.8 field case has two missing jumps, the ×1.2 density case has one wrong branch and the deprojection case has one missing jump, in addition to the nominal defects. Retain those failures. A clean minute grid alone cannot establish activation or continuity. Some histories are already superfast at the first image. Their unresolved earlier acceleration remains an explicit limitation.

## 4. Remaining development in execution order

The [shared numerical work](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md) covers the absorbing limit, planar transport, algebraic partition of a single grid, a spherical passive pulse and smooth cooling. The latest registered baseline has four absorbing, seven transport and six preparation checks. A split tridiagonal solve exercises neither moving particle transfers nor a time-dependent source. The following work closes those gaps.

### 4.1 Front, clock and runtime input

1. Implement §3 in the shared [MHD solver](../../../src/models/sep_coronal_cme/src/mhd_jump_solver.cpp). Freeze the two failing upstream states, the full first-hour sweep, both magnetic polarities, a tangential velocity boost and the transition through $M_f=1$ as registered regressions. Inspect the native line intersection in addition to the equatorial sizing ray.
2. Add an explicit conditional mode to the [event preparation directory](../../test/event_2000_07_14/README.md). Generate `pilot.in`, `pilot.event`, the harmonic asset, `pilot.args`, observer definitions, source controls, manifest and exposure masks in a fresh directory. Record the source tree including uncommitted files, raw selectors, clocks, physical constants and all digests. Keep event readiness separate. The [current preparation routine](../../test/event_2000_07_14/prepare_event.py) always reports event SKIP.
3. Extend [reduced options](../../util/sep_reduced_particle_options.h), the existing `source: shock` block and [CLI](../../util/sep_cli.cpp#L281) under the [source contract](../../PARTICLE_SCATTERING.md#source-normalization-belongs-to-the-deck). Put `accelerator = matched-tube`, `seed_fraction = 1e-6` and `returning_particles = pass` in the file. Derive `seed-input`. Reject `injection_efficiency`, legacy launch offsets, spectral caps, monoenergy overrides and simultaneous wave feedback. The default `legacy-net` mode requires `injection_efficiency` and rejects `seed_fraction`. Preserve its deletion default. The file and CLI accept `delete` as an alias for `absorb`. CLI accelerator, normalization and return arguments may only confirm the resolved settings. Record the mode, fraction name and value, canonical policy and every effective setting in the run identity and checkpoint. Verify the values consumed by injection, transport and sampling.
4. Run geometry alone at all host cuts and refine near topology, activation and crossing changes. Reuse [material geometry](../../reduced_shock_geometry.cpp) and [upstream and jump state](../../adapters/reduced_shock_background_adapter.cpp#L176). Require one transverse leading root on the same line and continuous ordered interface roots. Record front and line velocities in one frame, arclength, shock normal, plasma, $B_n$, both field strengths and acute angles to the normal, plasma beta, fast Mach number, $m$, downstream normal Alfvén Mach number, $r$, $u_1/u_2$, seed rate and observer positions. Test the full duration for line support. Split the last 12 s of the nominal clock exactly and split every observation edge. A missing root or failed plasma query needs its own reason. A known subfast interval has zero new seeds.

### 4.2 Transient acceleration on an expanding tube

Implement the full-domain deterministic calculation first. This produces an early source-history figure and a reference for the native four-rank run without spending particles on an unverified accelerator.

**Weight and motion.** Store number integrated over a tube cell and log momentum interval. Use $g=4\pi p^3f$, $A=\Phi/|\mathbf B|$, cell volume $\int A\,ds$ and positive distance $x$ along the tube toward downstream, with the shock at zero. Use the same material interval for face velocities, areas and plasma states. With $y=\ln p$ the face current and smooth momentum drift are

$$
J_x=A(a_{\rm rel}g-\kappa_s\partial_x g),\qquad
\dot y=-\nabla\cdot\mathbf U/3 .
$$

Here $a_{\rm rel}$ is the along-tube velocity of the plasma relative to a grid face. The moving-grid geometric conservation law must preserve a uniform passive scalar under pure remeshing. Use the normal inflows $u_i=V_n-\mathbf U_i\cdot\hat n$ in the shock jump. The patch processes $n_{p1}u_1\Phi/|B_n|$ protons per second. Factor this physical rate out of [NetProtonRate](../../util/sep_reduced_source.cpp#L13) and multiply by the seed efficiency once. Deposit at the shock. The upwind compression current across a log-momentum face is $A_{\rm sh}(u_1-u_2)g_{\rm sh}/3$, with $A_{\rm sh}=\Phi/|B_n|$. Exclude the jump from smooth divergence. The evolving solution determines the spectral turnover. Record $q=3r/(r-1)$ and $T_B$ for interpretation only.

**Extend the shared solver.** The [current tube API](../../../src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h) accepts metric data. The [resistance calculation](../../../src/models/sep_coronal_cme/src/matched_shock_transport.cpp#L286) still uses one exterior pivot per step and fixed along-line widths. Supply position-dependent resistance quadrature, actual face motion, side-specific coefficients and a conservative state remap. Convert normal distances into the corresponding arclength roots. At the shock use $\kappa_s=\kappa_n/|\hat b\cdot\hat n|^2$ where supported. Across the transition use log interpolation with weight $3w^2-2w^3$ for fractional normal depth $0\le w\le1$, reaching the local exterior $\kappa_\parallel$ at the end. Guard singular projections. Verify identical drift, diffusion, area and work in the overlap. Preserve the planar API and its tests.

**Downstream hypothesis for this pilot.** The provider returns the jump trace only. Its [physical downstream capability](../../adapters/reduced_shock_background_adapter.cpp#L152) must continue to refuse unsupported requests. Add an accelerator-owned one-dimensional downstream tube. For a first explicit kinematic closure take the local downstream tangent and $c_2=|\hat b_2\cdot\hat n|$ at the jump, a shock-relative arclength speed $a_2=u_2/c_2$ and $A_{20}=\Phi/|B_2|$. Extend

$$
A_2(x,t)=A_{20}(t)\left[1-c_2(t)x/R_{\rm sh}(t)\right]^2,\quad
\theta_2=\frac{\partial_t A_2+\partial_x(A_2a_2)}{A_2}
$$

on the smooth downstream interval. This straight local tangent with a radial dilation law defines a reduced expanding tube. Evolve mass by continuity with the jump density at entry, use $|B|=\Phi/A_2$ and local Bohm diffusion there. Include changes of $A_{20}$ and $c_2$ in the volume update. Use shock-attached coordinates in this formula and subtract any extra grid velocity for the finite-volume flux. It gives $A_{20}a_2=A_{\rm sh}u_2$ at entry. Preserve pre-existing material through changing jumps. Initialize the particle inventory to zero and the trial downstream density at first activation to $\rho_2(0) A_{20}/A_2$ evaluated at activation. Forbid negative volume or inflow at the terminal outflow.

Apply the [support rule](../../PARTICLE_SCATTERING.md#physical-support-limit-before-any-particle-calculation) and [geometric limit](../../PARTICLE_SCATTERING.md#geometric-limit-of-the-straight-downstream-tube) to the full downstream history. Use $X_{\max}=\min(d_{\rm proxy}/c_2,2\epsilon c_2 R_{\rm sh}/[1-(1-\epsilon)^2c_2^2])$. The pilot takes $d_{\rm proxy}=8.46\times10^9\,{\rm m}\,(R_{\rm sh}/{\rm AU})$ and $\epsilon=0.10$ for radial error relative to projected normal depth. The proxy is roughly half the distance inferred using the cloud-front speed. Independently establish the support history before P3. Test quarter, half and full lengths with zero-gradient outflow and with an absorbing end. Account for motion of the end. No fixed length caps these runs.

Use exactly two deciding comparisons against the full zero-gradient history. Change the end condition at full length, then separately halve the length at zero gradient. Each must satisfy the paired 1% criterion. All other length and end comparisons are diagnostic. Report the end-condition spread and use cohort tags to quantify stored weight and its contribution after return. A resolved excess in either deciding comparison makes the affected band and epoch closure-limited and excludes dependent claims. Retain the independent omitted-tail requirement. Do not extend into possible ejecta to obtain agreement. [Decision rule](../../PARTICLE_SCATTERING.md#domain-decision-before-the-native-campaign)

Compare against a constant-area continuation with the same jump history as a physical sensitivity. For a true shutdown, stop new seeds, remove the compressive jump and continue transport of retained particles with a documented smooth continuation. Test shutdown separately. Refuse an unsupported continuation on an occupied tube.

**Independent reference.** Use a separately discretized method of lines on a single mesh with a conservative shock flux, spatial gradient reconstruction and stiff time integration. Evaluate coefficients from the declared continuous profiles independently of the production face integrals. Check a spherical pulse, moving faces, constant-divergence cooling, steady oblique jumps and the [absorbing free-escape limit](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#53-absorbing-free-escape-benchmark) before the source-on, pulse, slowing-front and shutdown histories. Include radii 2.5 and 5 solar radii and 1 AU. Price convergence on short cases before attempting a full trajectory. Keep the independent solution separate from the production unsplit solver and its split-grid control.

### 4.3 Two-way exchange with the native Parker mover

The [current mover](../../parker_mover.cpp#L108) records a terminal return and deletes the marker. Implement a separate matched path through the [driver window](../../main_lib.cpp#L1429), [injector](../../reduced_shock_particles.cpp) and [first-passage operator](../../reduced_shock_boundary.cpp#L323).

1. Define $\ell$ as normal distance into the upstream plasma. With $\ell_{\rm end}=2L_c$, choose $D=\ell_{\rm end}+10^8$ m and $h=10^7$ m. The grid owns its population until first outward passage at $D+h$. Particles own their population until first inward passage at $D-h$. Verify $D-h>\ell_{\rm end}$ throughout. Include swept volume when a surface moves.
2. Compute outgoing first-passage mass from the **grid-owned population with a removal boundary at its handoff**, depositing returns at the other surface. The two fitted terms on an interior grid face are numerical fluxes. They cannot be interpreted as two independent streams of particles. Only the remote physical exits are losses from the combined calculation.
3. Sample weighted, stratified transfers in time and momentum with exactly conserved group weight and kinetic energy. Use the mover's first-passage bridge for the return. At each exchange preserve physical epoch, position, species, weight, momentum, energy, cohort, identity or parent contributions, crossing ordinal and remaining substep. Time-resolve recrossings in the same candidate step. No second injection or whole-step cooling on a return. Retain original cohort weight when merging grid deposits.
4. Use subcycling with a causal queue or an implicitly coupled boundary response. Refine within a physical window until source, current and residence histories converge. A rejected attempt restores the queue and keyed random draws. Report resource exhaustion explicitly. A one-step lag, particle deletion or suppression of recrossings changes the problem.
5. In the exterior reuse [AdvanceParker](../../util/sep_parker_core.h). Include $\partial_s\kappa_\parallel+\kappa_\parallel\partial_s\ln A$ in the stochastic drift and use $d\ln p=-\theta\,dt/3$ for the actual residence time. Count material convection once. Verify the effective cooling switch on both solvers.

**Cost risk to measure first.** At 1 AU and 100 MeV the proposed law gives $\kappa_\parallel\simeq1.08\times10^{18}$ m²/s. The time for an rms displacement of $2h$ along the line is only $(2h)^2/(2\kappa_\parallel)\simeq1.85\times10^{-4}$ s before projection. This scale is neither a mean return time nor a required global step. A naive small-step exchange can consume the run. Measure crossings, variance, queue size and cost on an oblique high-energy pulse. If needed, integrate repeated overlap excursions with a verified local transition kernel retaining crossing times and deposited work. The full-domain grid calculation remains separately reportable if the particle method proves impractical.

### 4.4 Accounting, MPI and restart

Give one owner the shock-layer inventory for each connected root. Distribute exterior particles by native line-segment ownership. All four ranks participate in readiness decisions even when one has no particles. Key sampling by campaign seed, line, cohort, physical interval, packet and crossing ordinal. Use exact event ordering with a deterministic tie rule and a common reduction order. Record actual rank loads. Four launched processes do not guarantee four-way speedup.

For each accepted interval and cumulatively enforce

$$
N_i+N_s=N_f+N_{\rm exits},\qquad
K_i+E_s+W_{\rm shock}+W_{\rm smooth}=K_f+E_{\rm exits}.
$$

Include upstream, downstream, overlap and pending inventories once, separately for number and kinetic energy. Sum physical spatial exits and both momentum tails. Check internal transfers on both owners before cancellation. Publish geometry, particle lists, grid, histories, random-stream positions, ledgers and observer integrals only after collective acceptance. Extend [physics checkpoints](../../physics_checkpoint.cpp) with these fields, source clock, grid and configuration identities. Reproduce uninterrupted output on restart before and after transfers of either sign and reject altered inputs. Inject a one-rank failure after candidate advancement.

Apply the test-particle screen on each physical source interval and cumulatively,
$$
E_s+W_{\rm shock}\le 0.01\int \tfrac12\rho_1 u_1^3 A_{\rm sh}\,dt .
$$
Account for downstream and stored particles. Refuse positive input at zero processed power. Keep the failed result if the screen is exceeded. Do not lower the trial yield after inspecting the comparison.

## 5. Tests required to launch

Start the independent reference, observer readers and event data work in parallel with the shock repair. The coupled run waits for the applicable tests below. Case names here describe proposed additions. Register each in [the SEP orchestrator](../../../tools/sep_test_orchestrator.py) with exact expected case counts, or in the [long routine](../../../utility/nightly/runners.long.json) when separate builds or longer runs are needed. Store wall time, inputs, test reference, units, random keys, rank layout, verdict, logs and paths. Preserve the 2013 case, shared front tests, PCLI01–12, source, Parker and restart regressions. Use strict builds and ASan/UBSan on the new kernels.

| Check | Required evidence before use | Fault that must be caught |
|---|---|---|
| Regular fast shock | All 2,103 first-hour superfast inputs get the regular root, absolute compression difference ≤ $10^{-8}$ from independent recomputation, normalized Rankine–Hugoniot residual ≤ $10^{-8}$ and correct characteristic ordering. Keep all 1,498 physical subfast cases seed-free. Repeat on all seven histories and the constant-speed control at refined activation and at every source sample, with branch references appropriate to each geometry. | Old singular bracket or intermediate root |
| Geometry and rate | Analytic moving sphere and oblique plane, transverse root error ≤ declared distance tolerance, timing error ≤ distance tolerance divided by relative normal speed. Check $r=u_1/u_2$ and seed rate to $10^{-10}$ relative on regular analytical fixtures. | Wrong speed frame, chord velocity, duplicate root, area or efficiency |
| Source and work | Check changing compression, falling confinement, pulse, shutdown, downstream return, moving volumes, momentum tails and both field polarities. Deterministic balance residual ≤ $10^{-8}$ of operand scale. Constant-divergence momentum error ≤ $10^{-11}$ relative, refined variable flow ≤ $10^{-3}$. | Double jump acceleration, frozen exterior coefficient or missing volume work |
| Coupled transport | Compare grid and native results against the independent full-domain reference. Simultaneous discrepancies including reference and sampling uncertainty ≤5% of resolved peak band response and ≤5% of cumulative escape energy on the same physical surface. | Return deletion, stale source, missed partial step or double-counted observer |
| Downstream support | Enforce the [two paired 1% checks by band and epoch](../../PARTICLE_SCATTERING.md#domain-decision-before-the-native-campaign). Verify independently the geometry ceiling, late-time exclusions, omitted-tail bound and paired end losses. | Letting a diagnostic contrast veto a resolved result, ignoring earlier downstream storage or admitting a trend with an unsupported hour |
| Interface stability | At fixed physical profile use $D-\ell_{\rm end}=0.5,1,2$ times $10^8$ m and separately $h=10^7,5\times10^6,2.5\times10^6$ m. Paired changes of resolved integrated 10, 30 and 100 MeV threshold signals must lie within ±1% of the central result. Use the same requirement on the three folded HSTOF counts for future calibration. | Treating the numerical split as a physical launch distance |
| MPI and restart | One and four ranks, matched keys. Compensated native balance residual ≤ $10^{-10}$ of summed absolute operands, exact zero for empty ledgers. Check identities, transfers and restart within the same tolerances. Rejected step leaves the state digest unchanged. | Duplicate birth, lost in-flight energy, pending transfer replay |
| Selection and publication | Verify that the model-only writer runs without any SEP flux files. Reject an early data join, altered physics after approval, a control labeled primary, mismatched digests or a residual table for pilot variants. Do not expose values on refusal. | Reading GOES to choose a setting or substituting a variant after a failed primary |
| Observer | Recover analytic band and exposure integrals, include constant intensity through the overlap, preserve each missing record and invalidate a straddling exposure. Require $10^{-8}$ relative agreement for deterministic analytic cases, exact masks and units. | Wrong momentum Jacobian, counting both owners twice, sampling through a crossing |

For stochastic checks, pair changes with common keys and form intervals on independent **whole-run** differences. Before running each verification family enumerate every tested channel, cut, interface variant and metric, including both signs of each two-sided bound. Use simultaneous 95% Bonferroni intervals over the predeclared coordinates. Validate the interval method against controlled samples, especially sparse tails. Estimate replicate counts on disjoint development keys. Near-zero quantities need a frozen absolute allowance before a relative test can be claimed. Keep known-empty cases exactly zero. A positive unresolved signal gets an upper bound and a precision flag. Never take a log of a zero estimate or replace it with a floor.

## 6. Execution plan and resource decision

**Admission sequence.** Complete the first §2 record, including input hashes, units, test criteria and the run matrix. Only the second record permits the nominal pilot overlay. The design file alone grants no approval. Resolve the jump defects, then prepare the material trajectory and run the deterministic history. Start native controlled tests with the same source law. After qualification, time the pilot in the normal AMPS build on the local host with one thread per MPI rank.

| Order | Jobs | Purpose |
|---|---|---|
| 1 | Geometry for both fronts. Three complete deterministic histories (nominal, cooling control and speed control) × three supported extents × two end conditions, 18 histories before refinement | Establish connectivity, incoming power, seed history, energy reach, downstream sensitivity and independent comparison. No particle launch across an unresolved state. |
| 2 | Three 30-minute physical segments, each on one and four ranks | Start at activation, center a window on the maximum local Bohm energy gain rate and end a window at passage. Determine the maximum from the repaired front using $pv/\tau_{\ln p}$ at 100 MeV under the [two-sided acceleration law](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#52-acceleration-escape-and-rollover). Use restarts from the integrated history. Reuse a segment when intervals coincide. |
| 3 | One complete four-rank matched pilot with cooling | Begin at the first supported model knot, pass through each required exposure edge, stop at 1 AU. Continue from the qualified activation segment through the intermediate and late timing checkpoints. |
| 4 | Two further four-rank controls | With the same trial yield, disable smooth cooling in both transport regions, then separately restore cooling and use the constant-speed trajectory. Keep the same wind, line anchor, scattering and observation clock. Recompute each front's own shock and returns. |
| 5 | Independent refinements, physical sensitivities and statistical replicates | Use the error and cost measurements specified below. Report each case under its original label. Retain the old fixed-spectrum result separately. |

The activation segment starts from empty event inventory. For the other two, extend the four-rank run progressively, write checkpoints just before the timing intervals and restart those states in each supported layout. Where redistribution is unavailable, generate a corresponding one-rank prefix. Include that cost. Never initialize the late population to zero. Do not count a restart replay as an independent seed. If the front produces no resolved >100 MeV population, retain the upper limit and the cause of non-resolution.

**Initial sizing.** The conditional front has 1,672 nominal 60 s windows including the short last one, before splits. Start with line chord target $0.01R$, boundary root tolerance 10 km, internal layer spacing at most $L_c/64$ in the transition and geometric refinement toward the smaller local shock diffusion lengths. Resolve the shock-cell gradients by explicit refinement even with fitted fluxes. Start with 200 time strata per nominal window for transfer sampling, stratifying momentum and keeping the correct weights. This is 334,400 base strata per root before extra crossings and splits. Seed quadrature is deterministic. Use disjoint pilot keys starting at 2000071401 and record the complete key manifest. Share corresponding keys across numerical controls.

Record time by rank and phase, peak memory, mover steps, transferred and active markers, maximum queue length, weight concentration, energy-specific effective sample counts, and restart and output cost. Divide the trajectory into activation, high-work and late intervals from the deterministic history. Project wall time using each interval's simulated duration times measured wall seconds per physical second, plus setup, checkpoint and plotting time. Give a range from the measured windows and update it continuously. The earlier Python control timing provides no credible estimate of the native work. If ownership or exchange dominates, investigate batching, conservative packet splitting/merging or an accelerated verified overlap kernel before multiplying the runs.

**Refinement and interpretation.** Compare 60, 30 and 15 s host steps, half and quarter line chords and layer spacing, smaller jump/transfer substeps, 10 and 1 km root tolerances, doubled momentum resolution, fourfold packet count, finer observer quadrature and upstream domain extensions. Limit downstream trials to §4.2. Vary one resolution at a time. On the fixed comparison grid require each resolved contribution including uncertainty ≤1% of the fine-run channel peak and the sum ≤3%. Check interaction at jointly refined settings. Treat the first trajectory as exploratory until these tests are resolved. Use the following predeclared runs for physical interpretation. Each starts from the same nominal case and changes only the listed input. The same-wind rule for the two controls in order 4 does not extend to this table. These are stress tests without probability weights.

| Sensitivity | Values and quantities to recompute |
|---|---|
| Magnetic normalization | Multiply the 1 AU magnitude by 0.6, 0.8 and 1.2 at fixed density, temperatures and wind law. Rebuild the background, jumps, seed supply per Wb, downstream volume and scattering. |
| Plasma normalization | Scale $n_e=n_p$ together by 0.8 and 1.2 at fixed field, temperatures and wind law. Recompute pressure, wave speeds, compression and processed power. |
| Early trajectory | Use the §2 30° height deprojection with a new PCHIP. Recompute intersections and powers. Retain the constant-speed control separately. |
| Source and transport | Separately use 0.30 and 1 MeV seeds, $L_c/2$ and $2L_c$ at fixed nominal transition thickness, half and double transition thickness at fixed nominal $L_c$, both Bohm factors 3 together, accelerator $\kappa_\perp/\kappa_\parallel=0.1$ on both sides in a separate run with nominal multipliers, constant radial mean-free-path factor and constant-area downstream continuation. Repeat the six downstream boundary settings per physical case. Repeat the nominal solution with half yield for linearity. |

For each case recompute the physical transition end as confinement length plus thickness and place both transfer surfaces beyond it. Run §5 and the energy screen per case. Check $3u_1/v(p_0)$ throughout, including at the first knot for initially superfast histories. Apply the [kinetic injection condition](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#moving-shock-and-accelerator). An unsupported seed regime limits that case's interpretation. Carry all six background and trajectory variants through transport before claiming robustness of a weakening time to those assumptions. Report unavailable cases and restrict any inference to the supported histories. Do not select an alternative from its particle signal or refit the yield.

**Build and launch contract.** Use a clean isolated copy of the intended source including the reviewed patch. The following is the target interface **after development**. The front input by itself cannot launch this job. Generate a single argument per line in `pilot.args`, verify absolute input paths, write each job to a new working directory, and retain the effective runtime configuration and rank logs.

```bash
./Config.pl -install -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on
make -j8
mapfile -t args < "$deck/pilot.args"
OMP_NUM_THREADS=1 mpiexec -n 4 ./amps --input "$deck/pilot.in" \
  --reduced-shock-event "$deck/pilot.event" --reduced-shock-particles on \
  --particle-mover parker --coefficient-source prescribed \
  --turbulence-source prescribed --no-particle-coupling "${args[@]}"
```

The `source: shock` block in `pilot.in` supplies the matched accelerator, seed, return, diffusion ratio, layer and downstream settings. The argument file supplies the exterior radial-rigidity mean free path, diffusion from that mean free path and observer controls. Reject duplicate physical choices. Capture compiler, MPI library, build macros, source and executable hashes, run clock, random streams, peak memory and elapsed seconds. Reproduce the actual command in each receipt.

## 7. Figures and interpretation

Write native 60 s history with internal quadrature split at exact UTC exposure edges, original five-minute outputs where available and hourly spectra. Use unique files under `test_output/srcSEP/bastille-moving-shock/<campaign>/<case>/<replicate>/`. Export SI data and labeled plotting units, CSV, JSON, PNG and PDF. Preserve real measurement gaps, original denominators and complete model coverage flags.

| Figure | Required panels and interpretation |
|---|---|
| Front and source | Radius, $V_n$, $u_1$, both field magnitudes and angles to the normal, $\beta$, fast Mach number, $m$ alongside $r$, downstream normal Alfvén Mach number, seed rate and $3u_1/v(p_0)$. Mark subfast, unsupported and weakly constrained intervals. |
| **High-energy production** | Shock spectrum, actual upward momentum current across 10, 30 and 100 MeV, first upward crossings by cohort, and confinement scale $T_B$. Plot the 99th percentile of energy in the first outward population where resolved. Do not label a grid maximum or $T_B$ as an achieved cutoff. |
| Escape and return | Outgoing and returning rates at fixed physical diagnostic surfaces, signed net current, downstream losses, inventory, shock work and cooling. Track first visits with separate tracers or an absorbing copy for the first-passage statistic. Separate repeated recrossings from newly energized particles. |
| Downstream sensitivity | Plot both end histories at maximum support, spread, numerical intervals, cooling and recapture by cohort. Mark all closure-limited channels and derived contrasts. |
| Travel history | Seed and first outward passage time versus arrival time and shock radius. Show the fraction of each hour's >100 MeV signal seeded and accelerated earlier. Reconcile tag sums with the untagged solve. |
| Spacecraft bands | Generate model-only predictions for GOES-8 EPS >10, 30, 50, 60 and 100 MeV, >100/>10, ACE/SIS >10 and >30 MeV during actual coverage, SOHO broad bands and available published spectra, HEPAD context. Keep the archived old comparison separate. Only the nominal pilot may later receive an overlay under §2. |
| Sensitivity and error | Model-only histories, changes and ranges in the recorded case order. Numerical uncertainty, source and transport controls, normalization dependence, energy budget, numerical interface shifts and any withheld claims. |

For the first-passage diagnostic use a fixed normal surface $\ell=2L_c$ in the nominal case, independent of $D$. For a resolved two-way excursion require a subsequent inward move of $10^7$ m and re-arm only after outward passage beyond that distance on the other side. Report gross excursion counts with their resolution. Use the signed current and inventory for conservation. Separate gross upward shock momentum crossings from first crossings, which require a tag that persists after cooling. For each threshold publish the early and late hourly means of the first shock-driven upward crossing rate, outward first-passage rate and received intensity. Use the same two UTC hours below for all three and also show the complete model time series. For this diagnostic use one simultaneous 95% family of nine paired late-minus-early changes (three rates or intensities at each of three thresholds), including numerical bounds. Report a resolved production decline only when both hours pass the downstream tests for that threshold and the late-minus-early upper simultaneous bound for the first rate is negative. This definition remains valid when the late rate is zero. A change in the observer ratio alone cannot identify the cause.

Use $J(T)=v(dn/dT)/(4\pi)$ for the isotropic projection with plasma-frame kinetic energy. Integrate both owners' disjoint residence contributions once over each accepted detector window. For any eligible comparison preserve the measurement's original support and units. On 15 July UTC, the [upstream exposure limits](../../test/event_2000_07_14/prepare_event.py#L28) are **14:16:19 for ACE/SIS**, **14:17:36 for SOHO/HSTOF** and **14:37:00 for GOES-8 EPS and HEPAD**. Use the early edge of each L1 ramp bracket and the terrestrial proxy for GOES. A half-open exposure $[a,b)$ qualifies only when $b\le\min(t_{\rm instrument},t_{\rm model\ passage})$ and every other coverage check holds. Never shorten a straddling exposure or use the model's 1 AU time as a common data cutoff. The 1 AU radial proxy uses nominal energy bands, with no per-channel rescaling, moving time shifts or retrospective connection fit. Report the intersection of model support, complete exposure, upstream timing and usable data. The [archived instrument limitations](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#5-work-package-c--observation-operators) remain in force. Leave absolute HSTOF calibration unavailable until response, live time, interface stability and the focused check over 15 July 12:45–14:15 UTC are established.

Keep the complete GOES-8 hours 14 July 16–17 and 15 July 13–14 UTC. Publish modeled log late/early changes and their difference only for positive resolved means. Keep the nine production diagnostics separate from D3. The observed changes reside in the Sun-to-1 AU plan. Omit observed columns, residuals and ratings from pilot sensitivity products permanently. No HSTOF fit is needed for these changes in a linear event-excess model. Demonstrate yield linearity with a half-yield control. Include the original absolute means. Apply the [predeclared sign and factor-of-two criteria](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#d3-frozen-comparisons-and-decisions) only to an independently admitted primary P3. A conditional curve cannot replace it.

## 8. Completion and remaining event work

The pilot is complete when the run record identifies the verified native path, all three full conditional runs and their diagnostics, timing, four-rank replay evidence, numerical bounds and model-only observer products. Report the nominal overlay separately with its release record or SKIP reason. Keep the full physical sensitivity suite, qualified instrument fits and wave coupling as follow-up work. A resolved disagreement is a useful result. Mark a missing prerequisite **SKIP**, evaluated criterion missed **FAIL**, and build, runtime or integrity failure **ERROR**. Reserve **PASS** for an evaluated, met criterion. Keep the experimental capability label until the appropriate production gates close.

For event admission, independently recover a connected front and its uncertainty, the July 2000 magnetic harmonics and frame rotation, spacecraft ephemerides, upstream plasma, physically supported downstream depth and transverse connection evidence. Test a finite front against the arrival constraints before designating a primary. The existing local WSO candidate requires provenance and frame checks. Address ACE plasma gaps, repeated SOHO values and Wind plasma timing. At the first superfast sample $3u_1/v(0.1\,{\rm MeV})$ is about 0.97. Quantify kinetic injection sensitivity. Require focused transport for prompt or directional inferences and the 5% HSTOF projection test. Keep the wave-background transfer and live/frozen turbulence qualifications separate. The conditional run needs none of those inputs to demonstrate source evolution under its own stated assumptions.

## 9. Reproduce the proposal sizing today

Run from the AMPS root. The read-only [C++ probe](bastille_moving_shock/front_sizing.cpp) and [Python inspection](bastille_moving_shock/inspect_front.py) size this proposal. They have no formal test verdict. The probe exits 2 when an independently sampled epoch has an unresolved jump or a downstream branch violation. Keep its CSV for diagnosis. Exit 1 indicates an execution or input error. A successful inspection of a failed trajectory cannot authorize particle injection.

```bash
set -eu
d=srcSEP/validation/physics/bastille_moving_shock
mkdir -p test_output/srcSEP
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-pilot-design.XXXXXXXX")
make -j4 -C src/models/sep_coronal_cme lib BUILD="$out/coronal" >"$out/coronal.log" 2>&1
make -j4 -C src/models/sep_corona_swcme lib BUILD="$out/front" >"$out/front.log" 2>&1
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
  -Isrc/models/sep_corona_swcme -Isrc/models/sep_corona_swcme/include \
  -Isrc/models/sep_coronal_cme/include -Isrc/models/sep_common \
  "$d/front_sizing.cpp" "$out/front/libsep_corona_swcme.a" \
  "$out/coronal/libsep_coronal_cme.a" -o "$out/front-sizing"
minute=0
onset=0
"$out/front-sizing" "$d" >"$out/minute.csv" 2>"$out/minute.log" || minute=$?
"$out/front-sizing" "$d" --first-hour >"$out/onset.csv" 2>"$out/onset.log" || onset=$?
printf 'minute=%s onset=%s\n' "$minute" "$onset" >"$out/status.txt"
case "$minute,$onset" in 0,0|0,2|2,0|2,2) ;; *) exit 1 ;; esac
MPLCONFIGDIR="$out/mpl" /usr/bin/python3 -B "$d/inspect_front.py" "$out" >"$out/summary.json"
MPLCONFIGDIR="$out/mpl" /usr/bin/python3 -B "$d/size_variants.py" "$out" >"$out/variants.json"
cmp "$out/minute.csv" "$out/variants/nominal/minute.csv"
sha256sum "$d"/*.{event,csv,cpp,py,json} "$out"/{minute.csv,onset.csv,summary.json,variants.json} >"$out/sha256.txt"
cat "$out/status.txt" "$out/summary.json"
echo "$out"
```

The inspection writes `front-sizing.png` and `front-sizing.pdf`. The variant script reads the declared multipliers from the design record and writes seven inputs, minute tables and stderr logs in `variants/`. Its `variants.json` includes the case hashes, probe exits, failure counts, both hour samples and crossings. Each diagnostic is reproducible without particle observations. Only the diagnostic background settings are consumed today. Enforcing the remaining record at runtime and in the reader is proposed work. GNU C++ 9.4, NumPy 1.24.4, SciPy 1.10.1 and Matplotlib 3.1.2 gave the following evidence before the repair. The repaired solver and updated diagnostic scripts produce new hashes.

| Artifact | SHA-256 |
|---|---|
| Shared MHD solver | `6ecf9da297ad13fa8b046108908b57df8de6673cdb1319e575146cceb49e6249` |
| Front provider | `ccbfee674ff3cf30a138d5f5b3fe3346607a915228558782de7376e507039040` |
| Proposed input | `b773ad5a1804b0ee67f5eec326353a20eeeed66159ad742e196fa478833b1f31` |
| Analytic field | `5b9629e26018b0ad6749182be20ae44961b0aab235442f574e6842ee0e5aaa0b` |
| C++ probe | `f8517786aa970f58d3f37829b069034dacc59d01e9473b5e029ef65dac539620` |
| Python inspection | `2e98cae98fba7e928e2ff67b382c0aeecb690800f82bd51dbde40864c50fe131` |
| [Original design for this historical table](bastille_moving_shock/pilot_design_v1_review1.json) | `3b4d860d3432723316c900fa42e371f8a1eb90e4f6d2a159f03aadd116ed65ce` |
| Variant script | `0472e77fbac648d04bac5ec0af0519f47acf3f874346a75c3577313336e7343d` |
| Variant summary | `a5a4f4ffd41f8180e3782562d8005c6311cd1626919485818243184e67c25eb2` |
| Minute CSV | `37828227843fbc1b65f0e615e3a4d3edff87de4518d7d21c9e54e4e3653c4901` |
| First-hour CSV | `b4c8c1c454a59df5f40fd14556cf19080bfb78fdfca7a2e38396400c7e41459e` |

The [revision 2 design](bastille_moving_shock/pilot_design_v1.json) SHA-256 is `1bd598efee0515888ce92982e90f1e0aa91dcdfcb05d9afff8debf2bfd5655ed`. The [revision 3 design](bastille_moving_shock/pilot_design_v1_review3.json) SHA-256 is `7896f4e29fdd405625246c9ca6560b81f6dd85f1bd584adbfff702e7640667f7`. Preserve both earlier files and assign new filenames to later revisions. The [15 December component rerun](../../PARTICLE_SCATTERING.md#production-and-the-two-observation-hours) uses the repaired front and embeds the revision 3 design digest in `variants.json`. The nominal minute table stays identical to the repaired front with the earlier design. The proposal-only settings still require implementation.

The existing [registered baseline commands](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#running-the-checks) and [archive checks](../../test/event_2000_07_14/README.md) remain separate. The first implementation milestone adds failure-sensitive registered coverage for the two branch defects before changing the shared solver.

### Baseline and archive commands

The following checks are independent of the front sizing. The archive command requires the existing read-only package at `/data/vtenishe/sep_validation_data/bastille_day`. In this checkout it verified 56 entries and returned 2 for missing physical inputs. The registered baseline reported 17 PASS, 0 FAIL, 0 ERROR and 0 SKIP. Its preparation tests include checks that unsupported inputs stay unavailable.

```bash
MAKEFLAGS=-j4 python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out/baseline" --only bastille-absorbing-accelerator \
  --only bastille-matched-plane --only bastille-event-preparation
python3 -B srcSEP/test/event_2000_07_14/prepare_event.py --require-ready >"$out/event-status.json"
```
