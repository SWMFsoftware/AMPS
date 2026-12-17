# Reconstructing the Bastille Day shock and its magnetic connection to Earth

**Working paper 1.0  ·  17 December 2026  ·  AMPS / srcSEP**

**A single-view case study of the 14 July 2000 eruption and a controlled proton transport experiment**

## Abstract

When did the eruption drive a fast shock on a magnetic line reaching Earth? We address the part of this question supported by three SOHO/LASCO observations. We preserve two feature definitions, project a finite spherical cap into the image plane at the actual spacecraft distance, and trace a magnetic line from Earth through two prescribed backgrounds. The reconstruction spans 10:44:52.545–11:33:43.337 UTC on an approximate solar clock. Five of eight front geometries give a fast crossing at every sampled epoch in both backgrounds. Three give no fast crossing. Among the five, the first sampled intersection lies at 5.96–6.94 solar radii. Its presence at the first image leaves the time of first connection unresolved.

We then follow protons injected only during that 48.85-minute interval, retaining the population for passive propagation through 18:00 UTC. The measured high-energy rise predates the earliest causal contribution from this source. At the finest reference resolution the mean intensity above 10 MeV is 1.36 pfu during 11:00–18:00, compared with 2,923 pfu on GOES-8. The ratio above 100 to above 10 MeV is 0.295 versus 0.106. In a separate replay, 78% of the reference intermediate-grid peak above 10 MeV comes from particles located downstream beyond the scattering layer when the fitted history ends.

The observations establish a missing early contribution. The model also loses an active accelerator at the end of the image sequence. The current experiment cannot determine how a continuously evolving shock would modify escape, return or the subsequent intensity.

**Evidence status.** Retrospective methods study. The calculations are reproducible within the archived development environment. The observational comparison is descriptive. Event validation is **SKIP**. No external release or independent holdout test has occurred.

**Reading guide.** Sections 1–12 document the reconstruction and its identifiability. Sections 13–19 document the proton experiment and its limits. Sections 20–23 give replay instructions, evidence identifiers, data access and references. The companion campaign proposal defines prospective tests.

## 1. Scientific question and inference boundaries

Solar energetic particle (SEP) measurements combine several processes. A coronal mass ejection (CME) drives a disturbance. Parts of that disturbance may become fast magnetosonic shocks. A shock can accelerate particles on field lines that never reach the observer. Once a magnetic path exists, escape, scattering, energy loss and the instrument response still intervene. A bright white-light edge provides geometric information about electron scattering integrated along the line of sight. Identifying that edge with a shock is a physical hypothesis [1–4].

### Four different times

| Quantity | Operational definition | What constrains it here |
|---|---|---|
| Formation | First patch satisfying the fast-shock conditions anywhere on the front | Only sampled surfaces during the LASCO interval |
| Connection | First accepted fast patch intersecting an open path to the observer | Repeated field traces conditional on geometry and plasma |
| Acceleration and release | Transfer to higher momentum and net outward particle flux at a specified surface | Modeled momentum transfers, incomplete escape history |
| Detection | Response integrated over a native exposure at the spacecraft | GOES EPS and ACE SIS measurements with different time and energy support |

For a surface $S(t)$, let $Q(t)$ be its accepted fast subset and $L_E(t)$ the modeled line through Earth. Formation requires a nonempty $Q(t)$. Direct connection requires $Q(t)\cap L_E(t)\ne\varnothing$. Neither condition specifies the proton injection rate. A virtual detector on successive instantaneous traces approximates the observation path. Repeated tracing does not establish material continuity of one tube.

### Design and interpretation

The event is ground-level enhancement 59. Earlier event studies provide useful constraints on release and on evolving coronal structure [5–8]. The present calculation asks a narrower question. Given the measured projected tracks and declared backgrounds, how sensitive are the existence and strength of a connected shock to the assumed feature and geometry?

We carry all geometric outcomes through the connectivity analysis. We restrict the proton calculation to a single transverse, accepted crossing throughout the fitted interval because that is the domain of the experimental shock solver. Cases outside that domain have no particle prediction here. Treating them as predicted zero flux would change the scientific question.

## 2. Observations and the time coordinate

All unqualified clock readings in the following tables refer to 14 July 2000 UTC. We keep spacecraft reception, inferred solar emission and local particle measurement times separate. The model origin for geometry is 09:55:00. Absolute times in the code are elapsed SI seconds from that origin. The background reference window is earlier.

| Evidence | Native product and role | Use in this analysis |
|---|---|---|
| Front track | CDAW SOHO/LASCO leading-edge height–time file, halo event listed at 10:54:07 | Three projected heights and position angles (PA) |
| Images | NRL LASCO Level 1 C2 Orange/Clear and C3 Clear/Clear, 09:00–12:00 | Clock join, alternative west-sector edges |
| Geometry | JPL Horizons geometric vectors, Sun-centered Earth and SOHO | Directions, distances, reference meridian and photon delay |
| Magnetic boundary | Wilcox Solar Observatory (WSO) CR1965 and SOHO/MDI maps | Two magnetic hypotheses |
| Wind plasma and field | SWE ion fits and MFI three-second vectors, 06:00–09:00 | Common outer normalization |
| Early evidence | EIT 195 Å, metric radio, Wind/WAVES, published GLE analyses | Consistency and coverage checks |
| Particle measurements | GOES-8/10 EPS and ACE SIS | Unscaled retrospective comparison |

### Matching the three exposures

Match the detector and exact catalog time to the Level 0.5 index. Join it to Level 1 by the trailing observation sequence, with one unique match and consistency of detector, filter, polarizer and dimensions. The first two filename digits encode detector and processing class. The catalog coordinates remain those of the original track.

| Pair of FITS identifiers | Catalog UTC | Level 1 UTC | Solar UTC | Radius / PA |
|---|---|---|---|---|
| 22072506 → 25072506 | 10:54:07 | 10:53:15.437 | 10:44:52.545 | 5.21 / 270.6° |
| 32055397 → 35055397 | 11:18:06 | 11:17:21.700 | 11:08:58.808 | 8.82 / 271.8° |
| 32055398 → 35055398 | 11:42:53 | 11:42:06.228 | 11:33:43.337 | 12.25 / 275.6° |

Radii are in apparent solar radii. The Level 1 tags are earlier by 51.563, 44.300 and 46.772 s. Their interval speeds are 1,736.5 and 1,607.4 km/s, versus 1,745.3 and 1,604.7 on the catalog clock. These are projected feature speeds. We calculate the normal speed separately.

## 3. Recovering brightness features from LASCO

The acquisition includes eight C2 and six C3 total-brightness frames. Take differences only between successive eligible frames of the same detector. This gives seven C2 and five C3 pairs. The different cadence and field of view preclude a direct subtraction between the two cameras. Keep all 12 pairs for context. The feature fits use the three identified exposure epochs.

### Registration and noise diagnostics

Decode the calibrated brightness in mean solar brightness units. Apply the native invalid-pixel masks and verify the solar angular radius within each pair. For PA $\psi$ measured from solar north toward east and radial coordinate $b$ in apparent solar radii, map $(-b\sin\psi,b\cos\psi)$ times the apparent solar radius through each image's own world coordinate system. Bilinearly sample valid data, leaving unsupported locations missing. A cardinal-direction control checks handedness.

Use radial samples spaced by the current detector plate scale divided by its apparent solar radius. The intervals are 2.7–5.9 solar radii for C2 and 4.5–26 for C3, excluding the upper endpoint. In 36 sectors spaced by 10°, evaluate 21 rays spanning ±5°. Subtract the earlier brightness on each ray before taking the sector median. Keep at least 80% finite rays, their coverage and 1.4826 times the median absolute deviation. Exclude C3 sectors that touch the 120°–150° support mask. The spread describes spatial variation. Adjacent rays and sectors share pixels.

![Figure 1. Running differences in three radial strips for each camera. Black crosses locate the catalog feature in the corresponding sector. The horizontal axis enumerates available exposure pairs. Blank regions lack support.](../../../test_output/srcSEP/bastille-c23-next-20261217/geometry/lasco-running-track.png)

## 4. Feature definitions and viewing geometry

### Two readings of the same images

**Catalog branch.** Retain each published leading-edge radius at its own PA. The sequence samples a narrow westward sector of a halo. Its PA is the measurement direction in the image plane.

**Gradient branch.** In each of seven sectors from 240° to 300°, search 0.78–1.18 times that epoch's catalog radius. For positive running brightness $y_i$ form

$$
D_i(w)={\mathrm{median}}(y_{i-w},\ldots,y_{i-1})-
        {\mathrm{median}}(y_{i+1},\ldots,y_{i+w}).
$$

Take the largest finite positive value, for $w=4$ and 8 radial samples separately. Require at least three supported sectors per image. Both definitions yielded 21 points. An inner bright rim can be compressed material behind a fainter front. The search interval uses the catalog, and both windows use the same images. These choices produce correlated sensitivity cases.

![Figure 2. Crosses give the three catalog radii. Circles and diamonds show the two window choices. Curves are the fitted projected cap edges. The C2 gradient lies well inside the catalog radius. Panel headings use reception UTC.](../../../test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/lasco-fits.png)

### Observer vectors and solar time

Use geometric ICRF position vectors sampled each minute for Earth (399) and SOHO (−21), relative to the Sun (500@10). Interpolate Cartesian components inside the retrieved interval. Convert km to m. Define $\hat z$ by the solar pole at right ascension 286.13°, declination 63.87°. Define $\hat x$ by the equatorial projection of the 09:55 Earth vector and $\hat y=\hat z\times\hat x$. This is the run's heliocentric inertial (HCI) basis with an epoch-specific longitude zero. A longitude quoted here needs that definition.

Subtract $|\mathbf r_{\mathrm{SOHO}}(t_{\mathrm{rec}})|/c$ once from each Level 1 reception time. The approximate 503 s correction treats emission as occurring at the Sun's center. Actual line-of-sight depth can change it by tens of seconds. Millisecond digits identify the input. They do not establish that timing accuracy.

## 5. The inverse problem at finite observer distance

Use a fixed-axis, fixed-half-width, self-similarly expanding spherical cap, motivated by the SSE construction [2]. We project the generating sphere at each measured PA. The calculation differs from assigning a plane-of-sky height to the nose. With apex distance $R$, half-width $\lambda$, unit direction $\hat d$, center $\mathbf C$ and radius $a$,

$$
\mathbf C = R\hat d/(1+\sin\lambda),\qquad
a=R\sin\lambda/(1+\sin\lambda).
$$

The support is the leading part of $|\mathbf x-\mathbf C|=a$ where $\mathbf x\cdot(\mathbf x-\mathbf C)\ge 0$. The tangent rim is at heliocentric radius $\sqrt{|\mathbf C|^2-a^2}$. This avoids injecting on the back of the mathematical sphere. For constant direction and width the unit normal and surface speed are

$$
\hat n=(\mathbf x-\mathbf C)/a,\qquad V_n=\dot{\mathbf C}\cdot\hat n+\dot a .
$$

### Forward projection

Work in solar radii. Let $D$ be observer distance, $\hat o$ its outward radial unit vector, $\hat N$ the normalized sky projection of solar north, and $\hat E=-\hat N\times\hat o$. Set $\hat t=\cos\psi\,\hat N+\sin\psi\,\hat E$ and $\hat m=-\sin\psi\,\hat N+\cos\psi\,\hat E$. In the sight plane the circle has radius $a'=\sqrt{a^2-(\mathbf C\cdot\hat m)^2}$. Write $l=D-\mathbf C\cdot\hat o$ and $b=\mathbf C\cdot\hat t$. Then

$$
\epsilon={\mathrm{atan2}}(b,l)+\arcsin\left(\frac{a'}{\sqrt{l^2+b^2}}\right),
\qquad h_{\mathrm{image}}=\epsilon/\arcsin(1/D).
$$

Reject a missing circle, nonpositive elongation or tangent point outside the leading branch. Use the sight direction $-\cos\epsilon\,\hat o+\sin\epsilon\,\hat t$ to locate the tangent by orthogonal projection of the sphere center onto the ray. The reducer checks the centered-sphere limit and projected east–west sense.

For tilt $\alpha$ from the Sun–SOHO direction and axis PA $\beta$, set $\hat d=\cos\alpha\,\hat o+\sin\alpha(\cos\beta\,\hat N+\sin\beta\,\hat E)$ in the middle epoch's basis. Keep this axis fixed in space. Recompute the observer basis at every exposure.

## 6. Fitting, degeneracy and front kinematics

For the catalog branch fix axis PA at 273°. For each pair of tilts 20° or 35° and half-widths 25° or 45°, solve one scalar equation per epoch for apex distance on 1–35 solar radii with a bracketed Brent solver. There are three measurements for three distances conditional on the fixed angular parameters. The fit is saturated. Even exact agreement cannot distinguish the four caps.

For each gradient window and each width, fit a common tilt and axis PA plus three apex distances. Use model minus measured radius as the residual. Bound tilt to 10°–55°, PA to 250°–295° and the three distances to [3,20], [6,29] and [9,40] solar radii. Start from tilts 15°, 30° and 50°, PA 273° and radii (8,15,21). The code penalizes invalid projections by assigning −6 solar radii during optimization. Select the successful start with smallest soft-L1 cost, proportional to

$$
\sum_i s^2\left(\sqrt{1+(e_i/s)^2}-1\right),\qquad s=0.15\,R_\odot.
$$

The scale moderates outlier influence. The table gives unweighted root-mean-square residuals in solar radii, without an independent-error assumption. C denotes the catalog, G4 and G8 the two gradient windows. Suffixes distinguish tilt and width for C or width for G.

| Case | Tilt, ° | PA, ° | Width, ° | Apex 1 | Apex 2 | Apex 3 | RMS |
|---|---:|---:|---:|---:|---:|---:|---:|
| C20/25 | 20.00 | 273.00 | 25 | 9.419 | 15.632 | 21.338 | ≈0 |
| C20/45 | 20.00 | 273.00 | 45 | 8.300 | 13.848 | 18.986 | ≈0 |
| C35/25 | 35.00 | 273.00 | 25 | 7.303 | 12.194 | 16.749 | ≈0 |
| C35/45 | 35.00 | 273.00 | 45 | 6.844 | 11.461 | 15.777 | ≈0 |
| G4/25 | 10.58 | 283.02 | 25 | 10.304 | 16.998 | 23.968 | 0.5483 |
| G4/45 | 17.88 | 283.02 | 45 | 7.495 | 12.476 | 17.759 | 0.5483 |
| G8/25 | 14.87 | 277.90 | 25 | 9.372 | 15.779 | 22.440 | 0.3536 |
| G8/45 | 25.43 | 277.90 | 45 | 6.811 | 11.569 | 16.607 | 0.3535 |

Interpolate the three apex distances by shape-preserving piecewise cubic Hermite interpolation (PCHIP). Differentiate the interpolant for $\dot R$. Its endpoint slopes depend on the interpolant. No Earth-arrival point was used in this deck, despite a historical template comment. The gradient fits have nearly equal residuals for the two widths yet give opposite connectivity outcomes.

## 7. Constructing the two magnetic backgrounds

Both backgrounds solve a potential-field source-surface (PFSS) problem [9]. Between the photosphere and $R_s=2.5R_\odot$, impose $\mathbf B=-\nabla\Psi$, $\nabla^2\Psi=0$, measured or inferred radial field at the inner surface and vanishing tangential field at $R_s$. In each nonzero spherical-harmonic mode, the radial potential is proportional to $r^\ell-R_s^{2\ell+1}r^{-\ell-1}$. Normalize the derivative to the inner radial coefficient. Remove the monopole to enforce zero net magnetic flux.

### WSO and MDI inputs

1. **WSO.** Use the radial harmonic solution for Carrington rotation (CR) 1965. Convert its native normalization to orthonormal real harmonics in tesla. Retain degrees 1–9, with all nonnegative orders, giving 54 rows. Archive the removed degree-zero term and basis notes.
2. **MDI.** Use the 3600 by 1080 polar-filled CR1965 synoptic map and a 1024-square SOHO/MDI Level 1.8 line-of-sight magnetogram centered at 09:36:30 TAI, or 09:35:58 UTC. Decode the compressed FITS scale and missing values with the paired JSOC keywords. Native extrema of −2,502.07 and +2,384.59 G check the scale. The recorded quality value 0x00000200 still requires product-specific interpretation.
3. **Visible-disk update.** Intersect finite-distance sightlines with the photosphere. Assume a radial photospheric field and divide the line-of-sight estimate by viewing cosine $\mu$. Blend on a 180 by 360 equal-area grid. Use zero event weight through $\mu=0.70$, a cosine transition and full weight from 0.85. A separate 0.80–0.95 sensitivity checked projection assumptions. Only the nominal blend feeds the campaign. Remove its −0.128 G mean and project through degree 9.
4. **Longitude.** At the 09:55 meridian use Carrington phase $\phi_0=5.38366081245$ radians. For order $m$, transform cosine and sine coefficients as $(g',h')=(g\cos m\phi_0+h\sin m\phi_0,h\cos m\phi_0-g\sin m\phi_0)$. A WSO round trip checks sign and normalization before applying the transform to MDI.

The MDI synoptic prior spans 9 July–7 August. Future information and polar fill enter the retrospective maps. The two backgrounds share substantial structure. The unscaled radial shape correlations are 0.905 at 1.39 solar radii and 0.937 at the source surface. Neither value demonstrates correct local polarity or pressure at the earlier eruption site.

## 8. Plasma normalization and the Parker exterior

Use Wind data from 06:00 inclusive to 09:00 UTC exclusive. Read the product metadata for fill values, vector dimensions and units before filtering. Keep SWE nonlinear proton and alpha fits with flag 10, finite non-fill fields, negative GSE $V_x$, positive proton density and nonnegative alpha density. Use $-V_x$ as radial speed and calculate $n_e=n_p+2n_\alpha$ per record. Keep finite non-fill MFI vectors with positive magnitude. This yields 52 of 111 ion fits and 3,594 of 3,600 vectors. Use separate medians. They describe a reference state rather than a simultaneous plasma sample.

| Input | Value used | Interpretation |
|---|---:|---|
| Reference radius | 152,060,533,068 m | Epoch-specific geometric radius |
| Radial speed | 600 km/s | Ion median, accepted span 576–616 |
| Electron density | 2.592 cm⁻³ | Alpha-corrected ion median |
| Alpha/proton number ratio | 0.06405 | Constant composition for this trial |
| Field magnitude | 4.30285 nT | Median field normalization |
| Electron, proton, alpha temperatures | 200,000, 512,696, 512,696 K | Prescribed jump-pressure closure |
| Adiabatic index | 5/3 | Jump thermodynamics |
| Angular velocity | $2.86533\times10^{-6}$ rad/s | Prescribed rotation |

Select a transonic isothermal wind by the reference speed. The open sub-source-surface tube uses its area expansion in the wind solution. Outside $R_s$ conserve $\rho u_r r^2$ and propagate the source-surface radial field as $B_r\propto r^{-2}$. At colatitude $\theta$, the implemented rotation and winding [10] give

$$
u_\phi=\Omega R_s^2\sin\theta/r,\qquad
B_\phi/B_r=-\Omega(r-R_s^2/r)\sin\theta/u_r .
$$

Trace the source longitude in the rotating frame with winding integral $\int_{R_s}^r \Omega[1-(R_s/r')^2]\,dr'/u_r(r')$. Multiply each magnetic solution by a single factor to reproduce the reference magnitude. The factors are **10.0311 for WSO and 1.55334 for MDI**. The WSO factor particularly warrants investigation. This scaling changes Alfvén speed, Mach number and Bohm diffusion. It does not recover an observed coronal field. The two maps use the same radial wind, spiral family and density. The reference plasma near Earth was emitted before the eruption.

## 9. Testing for a fast shock and magnetic connection

### Local jump solution

For each triangle sample on each of the three fitted surfaces, query the upstream plasma at the physical position and epoch. Use the same prescription at a continuous line intersection. The mesh has 12 polar by 24 azimuthal cells, triangulated to 552 elements. The diagnostic fast area is the sum of curved areas of solved elements divided by the total curved area. A binary classification at one sample per element is a quadrature approximation to the true fast fraction.

Use SI units, neglect electron mass and include electron, proton and alpha pressure. Set $a_s^2=\gamma P/\rho$, $v_A^2=B^2/(\mu_0\rho)$ and $\mu_n=\hat B\cdot\hat n$. With upstream bulk velocity $\mathbf U_1$,

$$
c_f^2=\tfrac12\left[a_s^2+v_A^2+
\sqrt{(a_s^2+v_A^2)^2-4a_s^2v_A^2\mu_n^2}\right],
\quad u_1=V_n-\mathbf U_1\cdot\hat n,\quad M_f=u_1/c_f.
$$

For $u_1>0$ and $M_f>1$, solve the oblique ideal magnetohydrodynamic (MHD) Rankine–Hugoniot jump. Check normal mass flux, normal magnetic field, tangential electric field, momentum and total energy. The provider sets a residual tolerance of $10^{-8}$. If the solve fails within $10^{-6}$ above Mach one, retain an unresolved weak case. Keep other invalid jumps distinct from subfast fronts. Density compression $r_c=\rho_2/\rho_1$ gives $u_2=u_1/r_c$. Magnetic compression is different. Shock criticality and the efficiency of ion reflection remain unspecified.

### Tracing and finding intersections

Integrate $d\mathbf x/ds=\sigma\mathbf B/|\mathbf B|$ inward from the geometric Earth position. Fix polarity $\sigma$ by the initial radial field. Use four-stage Runge–Kutta, limiting each step to 0.012 times local radius and a global cap. Stop below the tangent rim by 10,000 km or at the 1.03 solar-radius safeguard, whichever radius is larger. A trace that fails earlier is partial.

Intersect each segment with the analytic generating sphere, retain leading-cap roots and use the native 100 m intersection tolerance. Preserve multiplicity, tangencies and local status. Compute length by summing the chords through the hit. A geometric intersection with a subfast disturbance cannot supply an accepted fast jump. The speed of the moving intersection along the line can be large for grazing geometry. Only the plasma inflow normal to the front enters the jump.

## 10. Which histories connect?

The nominal schedule contains 100 epochs, with 30 s spacing and the image knots retained. The refined schedule contains 198 epochs with 15 s spacing. Maximum trace steps are respectively 800,000 and 400,000 km before the common local-radius limit. Sixteen geometry–field combinations give 32 scans. At common epochs the classifications and intersection counts agree. The largest paired position shift is 0.251 km and the largest arclength shift is 133 km. These figures test the discretization of the selected traces. Near the Sun both resolutions can use the same local step cap.

| Geometry | Fast area %, WSO / MDI | Fast epochs per map | WSO fast Mach range | MDI fast Mach range |
|---|---:|---:|---:|---:|
| C20/25 | 83.0 / 81.2 | 0 | — | — |
| C20/45 | 74.0 / 77.4 | 198 | 1.85–3.02 | 1.83–2.98 |
| C35/25 | 68.8 / 67.4 | 198 | 2.07–3.32 | 2.05–3.27 |
| C35/45 | 68.6 / 71.5 | 198 | 2.15–3.20 | 2.13–3.16 |
| G4/25 | 84.2 / 83.2 | 0 | — | — |
| G4/45 | 70.0 / 72.0 | 198 | 1.21–2.79 | 1.21–2.75 |
| G8/25 | 83.0 / 81.8 | 0 | — | — |
| G8/45 | 69.8 / 71.0 | 198 | 1.59–3.47 | 1.58–3.42 |

“Fast area” means the solved fraction at the first observed knot. The two narrow gradient cases miss the line at all sampled times. C20/25 has 174 misses followed by 24 nonfast epochs per map. A large global fast area therefore does not predict Earth connection. No partial trace or unresolved sampled line classification entered this count.

**The central inverse result.** The two G4 fits have the same 0.548 solar-radius residual at the reported precision. The G8 pair differs by only 0.0001 solar radii in RMS. Within each pair the narrow case misses the observer's line and the broad case intersects it throughout. The image residual cannot select the connected branch. Five of eight is a scenario count, without a frequency or probability interpretation. The two maps are correlated tests of this conclusion.

## 11. Where is the connected patch?

![Figure 3. Earth-line classifications and local fast Mach number. Each geometry has two magnetic histories. The late low-Mach branch is the C20/25 geometric crossing. The horizontal axis starts at the first fitted solar epoch, not eruption onset.](../../../test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/earth-connections.png)

The first fast hits span 5.96–6.94 solar radii, run-frame longitude 47.68°–48.11° and latitude near 4.31°. The narrow angular range follows in part from the common exterior spiral. The magnetic maps change the local field strength even where they give the same line direction. All these hits are well outside the 2.5 solar-radius source surface.

### Worked example • C35/45, WSO

| Solar UTC | Apex / hit in solar radii | HCI lon., ° | Acute $\theta_{Bn}$ | $M_f$ | $r_c$ | Path, AU |
|---|---:|---:|---:|---:|---:|---:|
| 10:44:53 | 6.844 / 6.613 | 47.82 | 20.69° | 2.15 | 2.82 | 1.078 |
| 11:08:59 | 11.461 / 11.180 | 46.00 | 19.26° | 2.80 | 3.45 | 1.056 |
| 11:33:43 | 15.777 / 15.489 | 44.52 | 18.13° | 3.20 | 3.65 | 1.036 |

The height in the detector plane, the reconstructed nose and the intersection are three different distances. Angles use $\arccos|\mu_n|$. The original sign remains necessary for pitch-angle transport. This case illustrates the calculation. Nothing in the fitted residuals makes it the preferred physical history.

## 12. What can be inferred before the first image?

The time of first connection is **left-censored** in the five continuously connected histories. Their first sample is already positive. The earliest supported statement is that a connected shock exists at the first sample under those assumptions. A prior transition could have occurred earlier, possibly with intermittent losses of connection. No backward use of the PCHIP derivative is warranted.

| Independent diagnostic | Timing and interpretation | Remaining ambiguity |
|---|---|---|
| Metric type II | 10:17.2 reception in the compilation used by Reames, about 10:08:54 solar. Gopalswamy et al. favor about 10:19 reception, with a 10:28 alternative [5,6]. | Radio source, mode, compression side, propagation delay |
| GLE release | Reames infers 10:16:30 ± 1.8 min solar and a path of 1.71 ± 0.03 AU [5]. | Dispersion fit to particles. An independent comparison, ineligible for setting the shock clock |
| Heights | The reported 1.39 solar radii at radio onset assumes CME onset at the revised flare start and acceleration from rest. Published release heights include 1.74 and 2.6 ± 0.3 solar radii [5,6]. | Different acceleration, radio-height and particle-path assumptions |
| Imaging | Fifteen EIT 195 Å Level 0.5 exposures include a 10:12:52–10:24:10 bracket. A published fixed difference shows structure around 10:36 [11]. | Event-specific calibration, registration and association through the gap to LASCO |

**A useful density test.** If a 130 MHz feature is second-harmonic plasma emission, $f_{pe}\simeq8980\sqrt{n_e[{\mathrm{cm}}^{-3}]}$ Hz implies $n_e\simeq5.24\times10^7$ cm⁻³ at the emitting site. Fundamental emission at the same frequency would require four times that density. A compressed emitter would require a lower upstream density. The earlier open-wind trial at 1.40 solar radii gave $3.93\times10^6$ cm⁻³. That particular trial ray cannot account for the proposed harmonic there. Its normalization differed from the fitted Wind decks.

Radio support is incomplete. The available Phoenix-2 program starts at 220 MHz. Its shared 220–270 MHz excess with ARTEMIS-IV at 10:19:20 gives context, with no direct measurement of the 130 MHz lane. Rendered IZMIRAN data have interference near the candidate frequencies. Neither a radio-emitting shock on a different flank nor an earlier energetic-particle population can be excluded.

## 13. From reconstructed intersections to a proton calculation

The front scan uses the AMPS finite-cap provider in geometry mode. The separate particle driver queries that provider and calls the AMPS matched shock and smooth tube kernels. It is a deterministic finite-volume pilot. The native stochastic particle mover, a time-dependent three-dimensional MHD volume and live wave feedback are outside this computation.

**Selection.** Use C20/45, C35/25, C35/45, G4/45 and G8/45 with both backgrounds. Require exactly one transverse, compressive, solved fast hit at particle updates with $|\mu_n|>0.5$. The pilot assumes monotone radius along each leg. Trace both ways from Earth to 1.1 solar radii and 2 AU. The observer is inside the domain. Particles beyond Earth can diffuse back. Use zero exterior population at the end caps and count exits. Both spatial boundaries can affect the result.

**Tube convention.** Let arclength increase inward from Earth and let $x=s-s_{\mathrm{sh}}(t)$. Upstream lies at negative $x$, downstream at positive $x$. The ambient cross section per unit magnetic flux is $A=1/|B|$ and the projected shock area per weber is $A_n=1/(|B_1||\mu_n|)$. Use the ambient geometry as a proxy on both sides. At the shock impose one-sided volume currents in the simulation frame $\dot s_{\mathrm{sh}}/|B_1|+A_n u_i$. Blend them into the ambient field-aligned wind over $2\times10^8$ m. Subtract face motion for the advective current. The jump provides an immediate downstream state, without specifying a complete physical sheath.

**Transport.** For orientation, on a static tube the pitch-averaged Parker equation [12] for isotropic phase density $f$ has the form

$$
\partial_t f+U_s\partial_s f =
A^{-1}\partial_s(A\kappa_s\partial_s f)+
\tfrac13(\nabla\cdot\mathbf U)\partial_{\ln p}f+Q_f.
$$

The implemented scheme advances bin-integrated proton number in changing volumes. It uses the smooth divergence of the one-sided currents for distributed adiabatic work. Exclude the abrupt velocity change from that divergence. At the shock apply compression once as an upward momentum flux proportional to $A_n(u_1-u_2)/3$. The steady planar test-particle slope $3r_c/(r_c-1)$ [13] is a reference limit. No steady escaping spectrum is imposed.

## 14. Injection, scattering and discretization

Set initial event inventory to zero. The seed rate per weber is $\dot N_s=\eta n_p u_1 A_n$ with $\eta=10^{-6}$ and kinetic energy 0.1 MeV. Split particles between adjacent representative momenta with weights linear in energy to preserve both number and injected energy. Relativistic kinematics use $pc=\sqrt{T(T+2m_pc^2)}$ and $v=pc^2/(T+m_pc^2)$ in consistent units.

**Prescribed scattering.** For $|x|\le10^8$ m, take normal Bohm diffusion $pv/(3e|B|)$, projected to the reference tube by division by $\mu_n^2$. Use the ambient local upstream field and the compressed jump field downstream, with the same upstream projection. Outside $2\times10^8$ m use $\kappa_s=v\lambda_\parallel/3$ and

$$
\lambda_\parallel=0.06892\,{\mathrm{AU}}\,
(r/{\mathrm{AU}})[p/p(0.48\,{\mathrm{MeV}})]^{1/3}.
$$

Across the intervening width blend diffusivities with $3z^2-2z^3$ for fractional distance $z$ through the transition. Integrate $A_{\mathrm{face}}/(A\kappa_s)$ along each center-to-center path by two-node Gaussian quadrature split at each interface. The resulting resistance controls the fitted advection–diffusion flux. The prescription has no measured coronal wave spectrum or evolving downstream scattering volume.

| Resolution | Spatial cells | Momentum bins | Active / passive maximum step | Histories |
|---|---:|---:|---:|---:|
| r1 | 137 | 99 | 15 / 60 s | 10 |
| r2 | 273 | 195 | 7.5 / 30 s | 10 |
| r3 | 409 | 291 | 5 / 20 s | 2 |

For refinement $k$, place logarithmic faces from 5 m on each side to the end of the scattering layer in $20k$ intervals, then $48k$ intervals to the caps. A central cell spans the shock. Add the three threshold faces to $96k$ log-momentum bins spanning 0.01 MeV–12 GeV. The solver uses implicit spatial fluxes and upwind shock transfers from lower momentum at the accepted time level. It counts upper momentum loss. Smooth energy changes and the open boundaries enter the energy ledger.

Trace anchors are $300/k$ seconds apart, with the last endpoint retained. Geometry interpolation is checked at 8%, 51% and 93% of the active window against direct traces. Pilot limits are 40 km in position and arc and 0.001 in Mach. These sparse checks leave rapid unobserved changes unresolved.

## 15. The observation operator and the early rise

The fitted source operates for 2,930.791478 s. At the last knot the driver retains cell inventories, fixes the final reference line and switches to smooth ambient transport. Shock injection, compression and the near-shock scattering layer all end together. Integrate the remaining inventory until 18:00 UTC. Repeated front metadata in passive ledger rows describe the final snapshot. Only active rows describe evolving shock physics.

For bin number density $n_j$ in m⁻³, linearly interpolate between the spatial centers surrounding Earth. The differential intensity proxy is

$$
j_j=\frac{v_j n_j}{4\pi\,10^4\,\Delta T_j}
\quad[{\mathrm{cm}}^{-2}\,{\mathrm{s}}^{-1}\,{\mathrm{sr}}^{-1}\,{\mathrm{MeV}}^{-1}].
$$

The $4\pi$ assumes isotropy. The area factor converts square metres to square centimetres. Multiply each bin mean by the exact overlap in MeV with the requested band. Divide by the band width only for differential measurements. Integral intensities use protons per square centimetre per second per steradian (pfu), with the model upper edge at 12 GeV.

Use trapezoidal exposure integration with steps split at five-minute boundaries. Archive checks of native high-cadence and averaged raw EPS channels support start tags [14]. Use the corrected integral channels p3, p4 and p7, with suffix **flux_ic**, separately on GOES-8 and GOES-10. Mark an incomplete model interval explicitly. Form ACE SIS hourly model values from twelve complete bins [15]. The 17–18 ACE observation is missing. No particle background is subtracted. Geomagnetic transmission, angular response, contamination and full corrected response functions are unresolved.

| UTC exposure | GOES-8 >100 | GOES-10 >100 | Causal interpretation |
|---|---:|---:|---|
| 10:30–10:35 | 0.0397 | 0.0363 | Before fitted injection |
| 10:35–10:40 | 0.454 | 0.191 | Increase already present |
| 10:40–10:45 | 2.20 | 1.53 | Ends before earliest causal arrival |
| 10:45–10:50 | 8.18 | 6.46 | Also entirely too early |

A deliberately short path gives $t_{\mathrm{first}}+(1\,{\mathrm{AU}}-25R_\odot)/c=$ **10:52:13.5 UTC**. The fitted front starts far inside 25 solar radii and the observer lies beyond 1 AU. A diffusive numerical tail earlier than this carries no physical timing information [16].

## 16. Comparing intensities and energy distributions

![Figure 4. Corrected GOES integral channels, hourly ACE SIS and the fitted-episode predictions. Solid model curves use C35/45 at r2. The shaded scenario ranges span five geometries per magnetic map. These are separate from the shading denoting time coverage.](../../../test_output/srcSEP/bastille-lascodeck-particles.e7waKag9/comparison-time-series.png)

### Seven complete hours, 11:00–18:00 UTC

| Threshold | C35/45 WSO r3 | Ten r2 cases | GOES-8 | GOES-10 | GOES-8 / r3 |
|---|---:|---:|---:|---:|---:|
| >10 MeV | 1.361 | 0.148–1.431 | 2,923.46 | 2,363.78 | 2,148 |
| >30 MeV | 0.973 | 0.085–1.020 | 1,681.98 | 1,415.25 | 1,728 |
| >100 MeV | 0.402 | 0.017–0.427 | 310.35 | 287.29 | 772 |

Each mean uses 84 equally long exposures. The model represents only the covered episode. Measured values include all event populations and background. The model's >100 to >10 ratio of integrated intensities is 0.295. The GOES-8 and GOES-10 ratios are 0.106 and 0.122. The simulated distribution is relatively hard while supplying too few protons in all three bands.

## 17. What produces the apparent timing and intensity trends?

![Figure 5. Nominal differential GOES EPS intervals and r2 predictions of the reference cap. Horizontal segments represent finite bands. Some early predictions fall below the logarithmic display floor. The underlying values remain in the exposure table.](../../../test_output/srcSEP/bastille-lascodeck-particles.e7waKag9/comparison-spectra.png)

**Why integral curves can appear to begin together.** At 11:00–11:05, 90.3% of the modeled reference r3 intensity above 10 MeV comes from above 500 MeV. Virtually all of it is above 100 MeV. At 11:30 the share above 500 MeV is 46.2%, and by 13:00 it is 2.5%. The fastest protons contribute to every lower integral threshold. Timing at a specific energy requires finite differential bands and a causal calculation.

**Why the late rise matters.** Comparing 17–18 to 15–16 UTC, GOES-8 increases by factors 2.09 and 1.66 in the >10 and >30 bands. GOES-10 increases by 3.37 and 2.18. The r3 reference ratios are 0.84 and 0.62. Every r2 case declines above 10 MeV, with ratios 0.84–0.94. ACE SIS increases from 3,685 to 4,041 pfu above 10 MeV between 15–16 and 16–17. It offers a shorter check at a different location. The reference >100 ratio over the GOES comparison hours is 0.42 versus 0.87 and 0.97 on the two spacecraft.

The crossing rates and the time-dependent detector flux are different observables. A later peak can reflect storage, cooling and travel from the covered episode. A continuing source is a plausible missing contribution. Its magnitude requires a controlled calculation.

## 18. Partitioning the modeled signal by location

At the final fitted epoch create three complementary labels on the full particle state. Label cells upstream beyond 200,000 km, within 200,000 km on either side, or farther downstream. The grid has faces at both boundaries. Advance each label with precisely the same passive operator, reference line and time steps. Linearity with prescribed coefficients requires their sum to recover the original flux.

![Figure 6. Gross acceleration rates, hourly intensities, spectral hardness and location at shutdown. Panel A scales each rate by its own maximum. Panel B retains absolute intensity. Panel C uses ratios of hourly means. Panel D uses the intermediate-grid replay.](../../../test_output/srcSEP/bastille-source-analysis.6ICszkDv/diagnosis.png)

| WSO r2 history | Threshold | Peak start | Upstream | Layer | Downstream |
|---|---:|---|---:|---:|---:|
| C35/45 | >10 | 15:00 | 12.9% | 8.7% | 78.4% |
| C35/45 | >30 | 13:50 | 24.0% | 7.2% | 68.8% |
| C35/45 | >100 | 12:55 | 47.7% | 4.1% | 48.2% |
| G4/45 | >10 | 15:55 | 13.2% | 18.1% | 68.7% |
| G4/45 | >30 | 14:20 | 28.9% | 14.9% | 56.2% |
| G4/45 | >100 | 13:10 | 55.7% | 8.1% | 36.2% |

Each row is the share of the modeled five-minute peak. Both replays reproduced total spectra and ledgers byte for byte. Relative superposition error was below $1.4\times10^{-15}$. Location at shutdown cannot identify a particle's original injection site, count its recrossings or measure the change caused by removing the front.

## 19. Error sources and the limits of the conclusions

### Amplitude and energy

In C35/45 WSO r3, the seed rate drops from $3.69$ to $1.88\times10^{15}$ protons s⁻¹ Wb⁻¹, while compression increases. At shutdown the gross 10, 30 and 100 MeV crossing rates are still 92%, 90% and 65% of their respective maxima. The source has no demonstrated physical reason to vanish then.

For step $i$ with incoming mass density $\rho_i$, compare seed energy and shock work with $\frac12\rho_i u_{1i}^3 A_{ni}\Delta t_i$ per weber. The peak fraction is 0.03134% in the r3 WSO reference and at most 0.03453% across the pilot. Under the adopted 1% test-particle screen the reference could scale at most 31.9-fold with coefficients fixed. Scaling to the three GOES-8 means separately would require peak fractions of 67%, 54% and 24%. This calculation rules out a single yield multiplier for this episode within the screen. A larger contributing volume, longer history, different seeds or different acceleration physics must be assessed separately.

### Uncertainty hierarchy

| Perturbation or diagnostic | Observed sensitivity | Consequence |
|---|---|---|
| Geometry and background at r2 | Seed totals vary by about 8%. Gross >100 transfers per seed span 28-fold and mean >100 intensity spans 25-fold. | A modest seed difference can coexist with large acceleration differences. |
| Change WSO to MDI at fixed cap | Maximum relative changes in band means of 6.0%, 6.5% and 7.0% | Shared exterior geometry limits this comparison. |
| C35/45 WSO, r2 to r3 | Means change by −4.9%, −4.6%, −5.8% | Residual numerical dependence. Space, time and momentum changed together. |
| Seed anisotropy proxy | $3u_1/(v|\mu_n|)=1.09$–1.51 across cases | The first-order small-anisotropy assumption is uncontrolled at injection. |
| Origin of the early rise | Two satellites rise before the covered source can reach Earth | A timing discrepancy independent of normalization. The source identity remains open. |

The 22 histories are deterministic sensitivity calculations. Five-minute records are serially dependent, the energy bands overlap, and the two fields share inputs. A confidence interval treating histories, energies or exposures as independent replicates would be unjustified.

## 20. Reproducibility and evidence chain

The working checkout was **66433137b57328619a24c44728076248d7e29284** with local development. The base commit alone cannot reconstruct this result. The source and executable digests in the run directories identify the actual build. The compiled drivers used C++17 with GCC 9.4.0, optimized at O2 for geometry and O3 for transport. Campaign processes ran independent serial cases. The 32 scans and 22 histories are separate from the registered numerical tests.

### Replay order

1. Preserve the release files and work in an isolated duplicate with the original relative layout. Verify the SHA-256 checks in each directory before replay. Compare the pinned source files, libraries, observation manifests and compiler record. Leave raw files immutable. The launchers create named directories and are unsafe to rerun over existing histories.
2. Recreate the Level 1 sequence join and profiles with **lasco_track.py**. Recreate the magnetic coefficients with **prepare_coronal_background.py** and **reconstruct.py**. Check image and harmonic digests in **fits.json**. Query geometric Horizons vectors at 60 s spacing from 09:55 to 11:45, with reference plane FRAME, vector table 2, correction NONE and UT calendar fields.
3. Build the two libraries in **src/models/sep_coronal_cme** and **src/models/sep_corona_swcme**. Compile **probe.cpp**. Execute **fit.py**, **run.py** and **summarize.py** in the geometry workflow. Compare the 16 deck pairs, 32 line tables and 48 knot surface tables. The recorded geometry replay recovered all 80 output tables byte for byte.
4. Compile **pilot.cpp** with the same libraries. Run the particle workflow's **run.py**, **refine.py**, and **compare.py**, then the two passive label cases with **replay.sh** and the aggregate diagnostics with **analysis.py**. Read one observation copy per instrument and interval even though the paired CSV repeats it once per model.
5. Recheck 15 geometry and 18 matched-transport/observer tests in the registered runner logs. Across the pilot, maximum step number and energy residuals were $1.56\times10^{-13}$ and $4.19\times10^{-12}$, against $10^{-8}$ limits. These checks support the implementation within the tested numerical scope. They cannot qualify the reconstructed surface, the propagation approximation or the instruments.

**Before submission.** Archive a versioned source release with the local changes, the scripts currently outside version control, input acquisition recipes, environment and permissions, and a stable identifier for redistributable evidence. Have a second researcher repeat the reduction independently. The current figures and hashes support review while that work remains pending.

## 21. Data availability and identifiers

### Archive retrieval

- **SOHO.** The [CDAW July 2000 catalog](https://cdaw.gsfc.nasa.gov/CME_list/UNIVERSAL/2000_07/univ2000_07.html) and [event track](https://cdaw.gsfc.nasa.gov/CME_list/UNIVERSAL/2000_07/yht/20000714.105407.w360h.v1674.p273s.yht) identify the leading edge. [NRL Level 1 calibration](https://lasco-www.nrl.navy.mil/content/level_1/lascocal_index.html) and the [14 July archive](https://lasco-www.nrl.navy.mil/lz/level_1/000714/) identify the FITS products. The retained index and file hashes control the clock join.
- **Fields and plasma.** Use [WSO radial harmonics](http://wso.stanford.edu/Harmonic.rad/CR1965), [Stanford MDI synoptic maps](http://soi.stanford.edu/magnetic/synoptic/carrot/M_Corr/) and [JSOC](https://jsoc.stanford.edu/), series **mdi.fd_M_96m_lev182**, record 2000.07.14_09:36:00_TAI. [NASA CDAWeb](https://cdaweb.gsfc.nasa.gov/) product keys are WI_H1_SWE and WI_H0_MFI, vector B3GSE. The latter metadata were saved with the @1 subset identifier.
- **Frames and time.** [JPL Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) and [NAIF planetary constants](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc). For radio context see the [IZMIRAN index](https://www.izmiran.ru/stp/lars/MoreSp.html) and [Bleien archive](https://soleil.i4ds.ch/solarradio/data/2002-20yy_Callisto/2000/07/14/).
- **Protons.** The [July 2000 GOES archive](https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07/) supplies **g08_eps_5m_20000701_20000731.csv** and its g10 counterpart. Use the [OMNIWeb integral product](https://omniweb.gsfc.nasa.gov/ftpbrowser/flux_ogg.html), **omni_goes_sis**, parameters 1 and 2 for 14–15 July. These are integral monitors. A species-resolved ACE response requires a different product.

### Local archive keys under test_output/srcSEP

The first three values below are SHA-256 of the respective **SHA256SUMS** files. The fourth hashes the paired exposure CSV itself.

~~~text
bastille-lasco-c23.b1B7QwSk
6acab1a88c05135a4863ea25e072d146cf520276a0153e3fa6fe241175e17ee0
bastille-lascodeck-particles.e7waKag9
25c9d84c273ac3494fb34867d7e402b2028b81071bf763cf57410f5a82944c79
bastille-source-analysis.6ICszkDv
efd4edded12051edc06de6b952b31dffc7c191e675864d13e48e0db13e491da8
coincident-exposures.csv
f069d64aef7eb7d17efa04eb2f5dbba39aeda616435a0ca2e2b2bf11e15e59f3
~~~

The original study files are held locally. Some historical archive endpoints are intermittently unavailable. Retain the byte-level records and verify any subsequent archive reprocessing.

## 22. References and relation to prior work

[1] CDAW Data Center, [SOHO/LASCO CME catalog description](https://cdaw.gsfc.nasa.gov/CME_list/catalog_description.htm). Catalog measurements and projection conventions. Acknowledge the SOHO mission, ESA, NASA, LASCO investigators and the catalog team in any manuscript.

[2] Davies, J. A., et al. (2012). [A self-similar expansion model for use in solar wind transient propagation studies](https://doi.org/10.1088/0004-637X/750/1/23). *ApJ* 750, 23. Geometric model family. Section 5 gives the actual image operator used here.

[3] Kwon, R.-Y., et al. (2014). [Three-dimensional structure of CMEs and associated shock waves](https://doi.org/10.1088/0004-637X/794/2/148). *ApJ* 794, 148. Distinguishing front structure from ejecta.

[4] Rouillard, A. P., et al. (2016). [Deriving properties of coronal pressure fronts in 3-D](https://doi.org/10.3847/1538-4357/833/1/45). *ApJ* 833, 45. Methodological comparison on the 17 May 2012 event.

[5] Reames, D. V. (2009). [Solar release times of energetic particles in ground-level events](https://doi.org/10.1088/0004-637X/693/1/812). *ApJ* 693, 812. [Table 1, event 59, and Fig. 8](https://epact2.gsfc.nasa.gov/don/09GLE_ApJ.pdf#page=6).

[6] Gopalswamy, N., et al. (2012). [Properties of ground level enhancement events and the associated solar eruptions during solar cycle 23](https://doi.org/10.1007/s11214-012-9890-4). *Space Science Reviews* 171, 23–60. [Accepted manuscript](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=7), pp. 7, 9–10 and Table 1.

[7] Török, T., et al. (2018). [Sun-to-Earth MHD simulation of the 14 July 2000 Bastille Day eruption](https://doi.org/10.3847/1538-4357/aab36d). *ApJ* 856, 75.

[8] Young, M. A., et al. (2021). [Energetic proton propagation and acceleration simulated for the Bastille Day event of 2000 July 14](https://doi.org/10.3847/1538-4357/abdf5f). *ApJ* 909, 160. [EPREM observer streams](https://doi.org/10.5281/zenodo.4321563). These external calculations are context and potential physical inputs, never observations.

[9] National Solar Observatory, [Potential-field source-surface models](https://nso.edu/data/nisp-data/pfss/). [WSO harmonic conventions](http://wso.stanford.edu/words/pfss.pdf).

[10] Parker, E. N. (1958). [Dynamics of the interplanetary gas and magnetic fields](https://svs.gsfc.nasa.gov/vis/a010000/a013000/a013008/PDF_of_Parkers_1958_paper_on_solar_winds.pdf). *ApJ* 128, 664.

## 23. Transport references and publication checklist

[11] Chertok, I. M., and Grechnev, V. V. (2005). [Large-scale activity initiated by halo CMEs](https://doi.org/10.1017/S174392130500044X). Figure 1 compares the EIT difference operators for this event.

[12] Parker, E. N. (1965). [The passage of energetic charged particles through interplanetary space](https://doi.org/10.1016/0032-0633(65)90131-5). *Planetary and Space Science* 13, 9–49.

[13] Drury, L. O'C. (1983). [An introduction to the theory of diffusive shock acceleration of energetic particles in tenuous plasmas](https://doi.org/10.1088/0034-4885/46/8/002). *Reports on Progress in Physics* 46, 973–1027.

[14] NOAA NCEI, [GOES Space Environment Monitor](https://www.ngdc.noaa.gov/stp/GOES/). Use the product headers and raw-channel time audit for the historical spacecraft.

[15] NASA GSFC/SPDF, [IMP, GOES and ACE/SIS integrated proton fluxes](https://omniweb.gsfc.nasa.gov/ftpbrowser/flux_ogg.html). Hourly averaging and energy channels.

[16] Effenberger, F., and Litvinenko, Y. E. (2014). [Diffusion versus the telegraph equation with adiabatic focusing](https://doi.org/10.1088/0004-637X/783/1/15). *ApJ* 783, 15. Context for the limitations of a diffusion approximation at early times.

### What a first paper can claim

A single white-light viewpoint admits nearly indistinguishable projected fits with different magnetic connections. A common wind and two magnetic maps yield conditional fast intersections already present at the first image. The observed rise precedes the causal domain of the reconstructed episode. Quantifying any earlier connection, the dominant accelerator, the full event fluence or the effect of continuing acceleration requires further work.

### What a submission still needs

- Independent feature tracing with explicit rejection reasons, calibration uncertainties, alternative shapes and an analysis of the dependence between sectors and epochs.
- A complete provenance release, independently rebuilt figure set, instrument team acknowledgments, data permissions, authorship and contribution statements.
- Clear separation of observational inferences from numerical verification. An event chosen after examining the data remains a retrospective case. Prospective validation requires genuinely withheld observations and a frozen analysis.

**Local evidence index.** [Geometry and scan replay](../../../test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/README.md) · [Transport and observation replay](../../../test_output/srcSEP/bastille-lascodeck-particles.e7waKag9/README.md) · [Passive label calculation](../../../test_output/srcSEP/bastille-source-analysis.6ICszkDv/README.md) · [Earlier coronal constraints](BASTILLE_CORONAL_ONSET_PROPOSAL.md) · [Proposed next campaign](BASTILLE_CONTINUOUS_SHOCK_CAMPAIGN_PROPOSAL.md).
