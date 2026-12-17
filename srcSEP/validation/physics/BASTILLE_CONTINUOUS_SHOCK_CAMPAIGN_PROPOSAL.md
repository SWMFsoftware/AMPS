# A continuous shock and particle transport calculation for Bastille Day

**External review draft 1.0  ·  17 December 2026  ·  AMPS / srcSEP**

**Proposed experiment, implementation plan and release criteria**

## Decision requested

Authorize four parallel development efforts and a sequence of controlled simulations. The first experiment would preserve the state at the end of the LASCO fit and continue a moving shock with and without subsequent seed injection. The larger objective is to determine whether an independently constrained shock on evolving magnetic field lines can account for the prompt high-energy rise, the sustained lower-energy increase and the post-passage decay at Earth.

The principal decision is whether the available measurements justify a reduced front and plasma reconstruction for each interval. Where the data leave the geometry ambiguous, run a labeled sensitivity study or obtain a time-dependent MHD solution. Missing magnetic connectivity or pressure cannot be supplied by adjusting the particle fit.

| Work stream | First deliverable | What it enables |
|---|---|---|
| A. Continuing front | Matched continuation and downstream volume with restart | Separate continued dynamics from new births |
| B. Early corona | Independently bounded shock and connected patch history | Test the missing pre-LASCO contribution |
| C. Injection and transport | Kinetic shock crossing, two-way return and matched focused transport | Test seed validity and arrival dispersion |
| D. Observations and verification | Exposure, response, provenance and uncertainty services | Make all contrasts interpretable |

Begin A–D together. Run the A controls as soon as their physical inputs and numerical checks permit. Full early-to-late modeling depends on B and C as well. Compare the wave models only after the prescribed-scattering reference is qualified for the comparison in question.

**Status.** This is a request for review. The proposed histories have no new results. The [companion working paper](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md) documents the previous experiment. The particle observations are already known. The study is retrospective. No parameter choice or observational margin can become a blind prediction for this event by being frozen now.

## 1. Scientific rationale and discriminating tests

The existing simulation uses a fitted front from 10:44:52.545 to 11:33:43.337 on 14 July 2000, approximate solar UTC. It starts empty and thereafter propagates the accumulated population on a fixed ambient line until 18:00. These choices isolate one episode. The data raise four distinct questions.

| Observation or numerical finding | Hypothesis | Test and alternative outcome |
|---|---|---|
| Both GOES spacecraft rise above 100 MeV before the first possible arrival from the fit | An earlier connected accelerator contributes | Reconstruct early fast patches, follow release and test energy-dependent arrival. A late first admissible path rules out that path as the prompt source. |
| Above 10 MeV the measured flux more than doubles on GOES-8 from 15–16 to 17–18 UTC. Every intermediate-grid history declines. | Continuing downstream transport, reacceleration or fresh seeds sustain the rise | Compare matched continuations and integrate old and new particle cohorts separately. A small new-birth term would shift attention to retained particles and changing connection. |
| The reference exceeds the GOES-8 hardness ratio by a factor of 2.8 while missing absolute intensity by factors 772–2,148 | Injection, escape and transport have different energy dependence from the event | Check a physical seed reservoir, shock spectrum, release current and detector response separately. A change in yield alone cannot alter linear event-excess hardness. |
| Similar projected residuals give opposite connectivity for the narrow and broad fronts | Single-view depth and angular support dominate connection | Require independent non-particle constraints. A surviving split outcome is a result to publish. |

The reference gross acceleration rates across 10, 30 and 100 MeV are 92%, 90% and 65% of their maxima at the final fitted epoch. Of the >10 MeV peak in the passive replay, 78% comes from particles downstream beyond the layer at that epoch. No causal fraction for switching off the shock follows from that label.

**What would change our interpretation?** An early connected shock may still accelerate too slowly. An adequate shock spectrum may still be unable to escape or arrive on time. A correct arrival sequence may have insufficient energy. Each failure must remain visible. An alternative coronal or flare contribution is a separate hypothesis requiring independent source evidence and a new predeclared comparison.

## 2. Freeze the physical experiment before running it

### Clock, domain and inputs

Initialize at **09:00 UTC on 14 July**. Run first through 18:00 UTC the same day. Extend eligible solutions through the spacecraft passages and **17 July 14:37 UTC**, 77 h 37 min from initialization. Verify memory of the initial population by earlier starts at 06:00 and 00:00 where independently supported. Keep the model origin, reception times, inferred solar times, reference meridian and each exposure edge separate. Rotate state vectors if the reference epoch changes. A different time origin must reproduce the same physical trajectory.

The inner test radius is 1.1 solar radii. A shock forming below the supported radius remains censored. Use 2 AU for historical replication. For extension, first estimate the maximum shock radius plus the complete scattering layer and guard region. Test 3 AU and a larger domain only with adequate provider support. The old front deck's ambient support ends at 2.5 AU. Expanding the mesh alone is insufficient. Use the final approved extended domain from initialization for all matched continuations.

### The record to be signed

1. Pin source commit plus any patch hash, build identity, input and calibration hashes, exact field and frame definitions, shock-picking algorithm, segmentation times, alternative hypotheses, case IDs, statistical family and stop rules. Record author, reviewer and date. Preserve earlier versions.
2. Freeze masks and fit policies using non-SEP data. Retain the original C35/45 WSO configuration as the engineering illustration. It has no priority as an event reconstruction. Select an event primary only by independent front, plasma and topology evidence. If no unique choice is justified, report an ensemble with no privileged member.
3. Freeze absolute seed rates and spectral shape, turbulence normalization, wave domains, losses and all physical end conditions. Define treatment of missing values, partial exposures, uncertain angular support and zero denominators. Record whether each input is measured, inferred or assumed.
4. Freeze number of independent histories, random stream ownership and comparison windows before any production particle run. Use development-only keys for variance and cost. Repeat all affected members of a matched set after a physical input change.

An input gap blocks the affected physical claim. Numerical work with declared conditional inputs may continue. A fitted intensity, selected residual or convenient apparent onset must never become a front constraint.

## 3. Stream A • Continue the source without erasing its history

**Objective.** Test the effect of removing the front at the last LASCO knot. Preserve the distribution, field-line labels and acceleration age across the continuation.

### Stream A, step 1. Construct a causal continuation

Acquire later calibrated C3 frames and trace any supported continuation, diffuse outer front, streamer deflections and bright ejecta separately. Retain alternate associations and all non-detections. Fit the late front using geometry, type II drift where independently identified, and multi-spacecraft shock times. Start with a finite cap and compare an evolving ellipsoid only if its additional axes and orientation are independently constrained [1,2]. Record where angular support or lateral speed is unidentifiable.

When appending knots to a PCHIP history, recomputing its former last derivative can change earlier acceleration. Preserve all pre-join polynomial coefficients for the controlled comparison. Match value, normal speed, shape and orientation at the join with a constrained Hermite continuation. Check monotonicity, inter-knot speed extrema and acceleration. A physically inconsistent join requires a full-history refit and a fresh common control. Do not splice particle states across incompatible backgrounds.

### Stream A, step 2. Continue the physical state

At a trial epoch query one immutable upstream state with density, thermal pressure, velocity, field, composition and uncertainty. Compute $u_1=V_n-\mathbf U_1\cdot\hat n$, local fast Mach and the oblique jump. Evaluate the regular branch and all flux residuals once. A subfast interval keeps existing particles moving with zero new shock injection and compression work. Missing input is an unresolved interval. Do not substitute a subfast state for it.

Evolve a material tube or a verified bundle of neighboring tubes with persistent flux labels. Retain a new line passing the observer as a separate history. Record connectivity to each observer without teleporting particles between lines. A physically shocked but temporarily unobserved tube can still accelerate and later contribute. The existing field-line scope excludes cross-field displacements.

**Deliverable.** A timeline of face geometry, state validity, root class, normal speed, area, Mach number, pressure, compression, polarity, obliquity, seed supply and wave support. Include explicit records before formation, during weakening and at loss or recovery of connection. Fail a duplicate shock, missing ownership or a stale background publication. Separate a genuine miss from an unsupported trace.

## 4. Stream A • Downstream residence and the return path

A jump determines a local downstream state. It does not determine the fluid hundreds of thousands of kilometres behind it. The pilot's ambient extension and abrupt deletion of the scattering layer are comparison controls. The continuation must transport particles on both sides of the shock and retain the downstream work and cooling history.

### Stream A, step 3. Build the sheath as a volume

- Preferred input is an event MHD solution with pressure and a documented boundary and shock representation. Otherwise construct an explicit reduced family of downstream flow, field, density, expansion, turbulence and contact location using non-particle constraints. Match the jump at the front and conserve mass and magnetic flux along the evolving tube.
- Compare predicted passages separately at ACE, Wind, SOHO and Earth. Account for positions, frames and pick uncertainties. A terrestrial sudden commencement is an additional timing observation. It cannot specify every spacecraft crossing.
- Treat the reported 0.14 and 0.23 AU sheath thicknesses at ACE and NEAR as local geometric constraints [3]. Use the Wind chronology for an initial mask only [4]. Its shock near 14:35 on 15 July, cloud from about 19:00 to 09:00 next day and subsequent ejecta require independent mapping to each spacecraft. Closed or unresolved cloud intervals cannot support a direct connected-shock interpretation.
- Retain the candidate NEAR magnetic ramp near 15:00 UTC on 16 July for independent vector and geometry review. Distinguish the rope from the shock. A near-radial spacecraft alignment need not sample Earth's connected flank. Introduce any drag-only extension after the last admitted anchor and mark the extrapolation.

### Stream A, step 4. Bound the truncated downstream domain

Use the minimum of independently supported sheath length, valid provider domain and the local tangent-error bound. For a straight segment of length $x$ directed inward with radial cosine $c_2>0$, require

$$
\sqrt{R^2-2Rc_2x+x^2}-(R-c_2x)\le0.10\,c_2x.
$$

This limits geometric error relative to normal depth. It supplies no evidence that the segment is a physical sheath. Run both absorbing and zero-gradient outflow ends at quarter, half and full support. Decide on full versus half zero-gradient and full zero-gradient versus full absorbing within simultaneous ±1% limits. Shorter cases are diagnostics. Report failed coordinates as closure-limited and exclude dependent attribution. Missing physical support remains SKIP even if the numerical spread is small.

## 5. Stream B • Establish formation and connection in the early corona

The goal is an interval for first fast formation and a separate interval for first connection. Determine whether the earlier source can be tested by a reduced model before requiring a full MHD reconstruction.

### Stream B, step 1. Reconstruct the front and constrain the emission site

1. Recover calibrated SOHO/EIT 195 Å frames or process the retained Level 0.5 series with date-appropriate calibration, pointing and exposure corrections. Prioritize the 10:12:52 and 10:24:10 reception bracket and the 10:36 feature. Compare derotated fixed and running differences. Preserve saturation, cosmic-ray and occultation masks [5].
2. Have two analysts trace image features independently with particle results hidden from their extraction workflow. Keep the disturbance, material rim and lateral expansion distinct. Estimate center, roll, radius, clock and feature-picking uncertainties. Compare to the catalog and gradient families in the working paper. A gap between instruments does not establish feature identity.
3. Recover metric spectra near 65 and 130 MHz including interference maps, per-channel timing and intensity quality. Inspect fundamental and harmonic candidates, split bands and overlap with Wind/WAVES. Carry the 10:17.2, approximately 10:19 and 10:28 reception alternatives as supported [6,7]. The available Phoenix-2 selection cannot measure those two frequencies.
4. At each candidate patch require a fast solution and frequency support under a declared emission hypothesis. Test $f=h\,8980\sqrt{n_e}$ Hz for $n_e$ in cm⁻³ and $h=1,2$, upstream and compressed separately. For a downstream hypothesis use the solved density jump once. Compare the time-dependent predicted drift with observed lane support. Do not force the emitting patch onto the observer's line.

### Stream B, step 2. Resolve the ambiguity in the front shape

Parameterize location and evolution with quantities the instruments can constrain. Retain the fixed cap as the lowest-dimensional comparison. Add axis drift, varying width or a triaxial ellipsoid only with rank and out-of-sample projection checks. Carry center and pointing errors jointly across sectors. Estimate sensitivity by holding out whole sectors and epochs where the remaining fit is identifiable. Three independent apex parameters fitted to three catalog heights have no predictive residual degrees of freedom. No amount of repeated optimization removes that limitation.

## 6. Stream B • Reconstruct the plasma on the actual patch

### Stream B, step 3. Supply co-located upstream quantities

| Required quantity | First source to examine | Admission and failure handling |
|---|---|---|
| Magnetic geometry and strength | WSO CR1965, nominal and stricter MDI blends, static PSI/MAS control | Reconcile flux scaling, MDI quality bit, unobserved hemisphere, polarity and temporal contamination. Bound local field on the surface. |
| Density | Calibrated LASCO polarized brightness, SOHO/CDS line ratios, supported UVCS data and radio modes | Forward-model line-of-sight support and inversion uncertainty. Reject a diagnostic outside the patch footprint. |
| Pressure and composition | Temperature-sensitive lines or event MHD energy closure with explicit ion and electron assumptions | Include pressure in the fast speed. An independently tested pressure bracket can support a conditional study. |
| Velocity and field evolution | Event-specific MAS volume, geometry and spectroscopic outflow constraints | Check units, frame, time offsets, spatial staggering and common validity interval. Never relabel a static state as an eruption snapshot. |

The [Young et al. archive](https://doi.org/10.5281/zenodo.4321563) includes simulated streams. Local extracts of streams 352 and 353 contain velocity, density and magnetic field but lack thermal pressure and global surface coverage. Their model clock and longitude require external alignment [8,9]. Request the parent time-dependent MAS solution or an equivalent documented volume. Test the reduced family in parallel. Do not blend incompatible static and event states without an explicit thermodynamic and induction closure.

### Stream B, step 4. Admit or bound the onset

Evaluate the signed fast margin $V_n-\mathbf U_1\cdot\hat n-c_f$ over each candidate patch. Solve the full jump and report compression, polarity, signed obliquity and the set of valid states. Trace material paths to the detector. Refine spatial and temporal roots, including two within one step, changes of sign, rim contacts and multiple intersections.

Record last supported negative and first supported positive epochs separately for formation, direct connection, nonzero seed supply and escape by energy. If the first sample is positive, retain a left-censored interval. If coverage is interrupted, retain the gap. Report which alternatives support each conclusion. A reduced reconstruction is adequate for a conditional timing bracket if independent constraints bound the margin, connection and first transition to the proposed resolution. If alternatives produce opposite classifications or topology evolves, the event claim needs stronger data or time-dependent MHD.

## 7. Stream C • Physical seeds and shock acceleration

The measured quantity to improve is the arriving phase-space distribution. An increased normalization cannot supply a missing time interval or correct the observed energy dependence. The previous test injected a fraction $10^{-6}$ of the swept protons at 0.1 MeV. Preserve this as a control. Its diagnostic $3u_1/(v\cos\theta_{Bn})$, with acute obliquity, exceeded unity in the fitted run. Low-energy injection therefore needs an explicit test beyond the isotropic limit.

### Stream C, step 1. Count the swept population once

Let $A_\perp=\Phi/B_1$ for magnetic flux $\Phi$ and $A_n=A_\perp/\cos\theta_{Bn}$ for a transverse crossing. Compute the swept proton rate $n_pu_1A_n$ with local normal inflow. At grazing incidence resolve finite patch area and finite tube overlap or mark unsupported. The formal divergence of this projection cannot be used to create unlimited seeds.

Separate three sources. Track a supported pre-existing particle distribution with its own initial ledger. Supply thermal and suprathermal seed distributions from independent plasma or particle measurements outside the comparison sample. Label any separately modeled flare component and its energy source. Exclude duplicates between the seed distribution and already represented particles. A rejuvenated particle remains in its birth cohort.

### Stream C, step 2. Test an energy- and pitch-dependent return law

Use local upstream and downstream scattering frames. Compute flux-weighted incidence at the actual moving surface. Transform momentum consistently between frames and use a specified transmission/reflection model with an explicit domain of validity. Compare adiabatic mirroring and a separately supported nonadiabatic closure where the gyroradius is not small relative to the transition. A cross-shock potential or injection probability requires a stated source and uncertainty. If unresolved, bound that arm instead of fitting particle residuals.

For each incident energy, pitch and obliquity export reflection, transmission, return, permanent loss, time to return, energy change and sampling uncertainty. Include finite-age and unreturned particles in inventory. A particle crossing sunward becomes downstream inventory unless it reaches a declared terminal boundary. The approximate high-speed loss $4u_2/v$ is a limiting check under isotropy. Applying it independently at every diffusive recrossing is invalid.

**Controls.** Use 0.1, 0.3 and 1 MeV monoenergetic probes for sensitivity, fixed swept fraction and separate power ledgers. Test zero compression, field reversal, both obliquity signs, duplicate transfer and a seeded planar limit. Demonstrate convergence to the diffusive solution at high speed before applying the new law to the event.

## 8. Stream C • Couple the accelerator to the exterior

### Stream C, step 3. Preserve finite acceleration and escape times

Maintain the full-domain conservative tube as a deterministic control. In uniform planar test-particle conditions [10] require recovery of the limiting phase-density slope $q=3r_c/(r_c-1)$. For normal diffusivities $\kappa_{ni}$, the mean acceleration time between momenta is

$$
\bar t(p)=\frac{3}{u_1-u_2}\int_{p_0}^{p}
\left(\frac{\kappa_{n1}}{u_1}+\frac{\kappa_{n2}}{u_2}\right)\frac{dp'}{p'} .
$$

An average gain time is not an earliest arrival or a hard cutoff. Compare the full time-dependent distribution against independent planar solutions with no escape, finite escape and finite age. Vary the local normal projection ratio $\kappa_\perp/\kappa_\parallel=1$ and 0.1 in the controlled accelerator bracket. This parameterizes local shock transport. It adds no cross-field particle motion to srcSEP.

### Stream C, step 4. Define the two-way interface

Use a continuous scattering prescription from the shock into the exterior. A confinement length sets the physical profile. A numerical transfer radius has a different role. Keep the historical Bohm core and smooth transition as the control. Constrain alternatives with non-comparison plasma and wave data. Derive any escape distribution from the same diffusion and boundary law used for acceleration. A prescribed spectrum added at a displaced absorbing surface would introduce a second source.

If grid and kinetic regions coexist, place two transfer surfaces at $D+h$ outward and $D-h$ inward in an overlap with the same physical coefficients. Hand off the first passage, residual time, direction, weight, momentum, pitch distribution, field label and stochastic state exactly once. A return to the inner region can be reaccelerated. Match angular fluxes at the boundary. Test the boundary layer against a kinetic solution where both comparison points lie inside the domain.

Both solvers must use the same tube area, focusing, flow divergence, diffusion and time convention. Include adiabatic work and supported thermal losses in the inner region. A planar approximation is only a unit control where the focusing length is comparable to the layer width. Verify a curved, expanding tube against an independent full-domain transient solution. Shift $D$ and $h$ separately. Require the simultaneous 1% interface checks in §13. A split linear-system identity alone cannot qualify the particle transfer.

## 9. Stream C • Separate transport error from source error

### Two matched experiments

**Prescribed release replay.** Save the energy-, time- and angle-resolved outward flux from one accepted accelerator along with return conditions at its physical interface. Test free propagation of a fixed pulse and then identical prescribed release histories with the Parker and focused solvers. In this diagnostic either suppress return consistently at the interface in both runs or impose the same recorded incoming boundary. Keep a separate terminal ledger for the suppressed return. This isolates propagation under a specified source.

**Two-way coupling.** Repeat with all return paths active. In this experiment the upstream flux may change in response to different return distributions. Report shock work, net release and detector intensity separately. Their combined difference measures the coupled system. It cannot be interpreted as a pure transport correction.

### Bounded kinetic treatment

Use the existing **fte-dmumu** mover as the pitch-resolved candidate and **fte-mfp** as a consistency check under its supported scattering law. Define pitch cosine in the local plasma frame relative to signed field. For a homogeneous test with speed $v$ and parallel mean free path $\lambda_\parallel$, use

$$
D_{\mu\mu}=\frac{v}{2\lambda_\parallel}(1-\mu^2),\qquad
\lambda_\parallel=\frac{3v}{8}\int_{-1}^{1}
\frac{(1-\mu^2)^2}{D_{\mu\mu}}\,d\mu .
$$

This pair supplies a matched isotropic reference. A spectral scattering law needs its own pitch dependence and derivative. Specify numerical behavior at zero pitch cosine, weak scattering and both reflecting pitch endpoints. Report gaps in resonant support. Include focusing length, evolving field and wind gradients in the production operator [11,12].

Test ballistic flight time in the scatter-free limit, the focusing invariant at constant energy, isotropic relaxation, diffusion at large optical depth and the distribution of returns. Record anisotropy, path length, cumulative scattering, shock-exit spectrum and detector spectrum. If the focused and Parker solutions disagree outside the proposed band limits, use the qualified focused result for that band. Do not force timing agreement by changing path length or delaying release.

**Special case.** The historical 0.48 MeV mean free path near Earth is about 0.069 AU, exceeding the estimated 0.022 AU shock-to-calibration distance. Test the focused projection in the HSTOF window itself. A successful high-energy test elsewhere does not qualify that calibration.

## 10. Stream D • From predicted distribution to measurements

Freeze the channel and exposure list with coverage and exclusion reasons before assessing the new runs. Retrieve product-specific response, diurnal viewing geometry, calibration revisions and flags. Show independent spacecraft series separately. A spacecraft's physical position and its instantaneous magnetic line are part of the observation operator.

| Instrument | Required treatment | Role |
|---|---|---|
| GOES-8 and GOES-10 EPS | Confirm five-minute start tags. Retain native corrected and raw distinctions, contamination information, detector orientation and geomagnetic accessibility. | Integral >10, >30, >100 MeV and native differential spectra |
| GOES HEPAD | Recover high-energy response including tails and backgrounds. Establish valid time bins during extreme flux. | Check the highest-energy contribution to overlapping integral bands |
| ACE SIS | Retain original hourly coverage and fill flags. Keep integral monitoring separate from species-resolved products. | Independent hour-scale context |
| SOHO HSTOF | Integrate over look direction, pitch-angle distribution, exposure and spacecraft-frame energy with the relative-flow correction. | Conditional low-energy normalization only |
| Additional channels | Admit Wind, ACE, SAMPEX or neutron-monitor data only with independent response, species, trajectory and quality support. | Supplemental diagnostics, each labeled by instrument |

For a channel with effective area $G_i(E,\Omega,t)$ defined before angular integration, predict counts by integrating $G_i j(E,\Omega,t)$ over live time, energy and solid angle with consistent units. If the product is a corrected intensity, use its documented estimator or compare in count space. Keep background contributions separate. Adding a modeled event excess to an inferred quiet level requires an independently frozen background and its uncertainty. A top-hat overlay remains a diagnostic.

**Sampling tests.** Compare with analytic integration of constant, ramp and moving-front fixtures. Split at face crossings, actual shock arrival and changes of detector support. Repeat on non-nested meshes and with shifted observer locations. Require coverage of the native exposure. Report before- and after-passage fractions for mixed exposures. No fill, peak alignment, independent per-band scale or inference of timing from the first nonzero Parker value.

**Outputs.** Preserve one-minute or finer modeled history on the rise, all original integrated exposures, and hourly spectra. Plot disjoint energy bands where response supports them. Use separate line styles for physical histories and controls. Include particle and wave reference frames, energy or wave-number bounds and units in every figure.

## 11. Simulations and the causal meaning of each contrast

Use one externally determined geometry and common initial data per matched set. The primary engineering illustration is C35/45 WSO. Repeat the decisive comparisons on MDI and G4/45 to test a different magnetic amplitude and shock strength. Recheck all other admitted geometries before claiming robustness. A new physical reconstruction may change membership. Preserve a table of excluded variants.

| Run | Exact intervention | Interpretable result |
|---|---|---|
| R0 | Reproduce the three-knot case, no earlier inventory, passive after 11:33:43.337. | Historical control only |
| R1 | Same history up to the join. Continue moving shock, scattering, transport and work. Suppress new births after the join. | R1 minus R0 gives the combined effect of continued dynamics on stored particles. |
| R2 | R1 plus physically permitted new seeds after the join. | R2 minus R1 isolates the new-birth contribution with prescribed linear transport. |
| R3 | Early reconstructed history, new seeds wherever supported and full continuation. | Compare against matched late-start controls on this same reconstruction. |
| R4 | R3 geometry with the admitted kinetic seed and return treatment. Keep the same upstream reservoir. | Joint injection and return effect. Separate kernels with one-change controls. |
| R5 | Parker and focused propagation of a common prescribed release, followed by two-way runs. | Propagation error and, separately, coupled transport effect |
| R6 | Track A resonant wave evolution, with passive partner. | Response to live wave feedback |
| R7 | Track B resolved and integrated evolution, each with a passive partner. | Response to legacy feedback and to spectral representation |

**Required bridge control.** When the new implementation changes the mesh, domain, pre-join plasma or transport scheme, run an R0-equivalent passive branch on the new common history. Use it as the actual R1 comparator. Keep the archive comparison as a separate migration check. Do not subtract unmatched production histories.

**Early controls.** In R3 first repeat with births suppressed before the first LASCO epoch, then suppress early shock work as well. Preserve the previous 11:10:45.322 cutoff as a distinct legacy sensitivity. A refitted early front may modify later dynamics. In that case R3 minus R2 is a compound difference. The matched R3 controls determine attribution. With empty prehistory and no other particles the two suppressed controls coincide. A first relevant shock after the cutoff makes both contrasts uninformative.

## 12. Time windows, statistics and what may be concluded

### Early episode

Use 14 July 09:00–18:00 UTC for the early physical experiment. Also report 11:00–18:00 on common full exposures for direct comparison with the working paper. Record the first 1%, 10% and 50% crossings of the 14 July peak on common valid exposures once the complete day exists. Before then use explicitly labeled window peaks. Censor crossings before coverage, after gaps or outside the interval. Report original UTC bins and sample bounds without fractional-bin timing inferred from interpolation.

Compare absolute exposure means, integrated fluence, peak UTC, the >100 to >10 fluence ratio, and hour-resolved differential spectra. Attribute number and energy by birth interval, birth radius and signed transfer history. Gross upward momentum crossings can count the same particle more than once. In an Eulerian solver track reacceleration by work on the pre-existing cohort and a zero-compression control. Keep shocks on disconnected lines and off-instrument time separate.

### Inherited full-event tests

- **D2, conditional calibration.** Only an admitted primary P3 calculation is eligible. If absolute HSTOF response, local geometry, positive counts and focused agreement are established, use one yield from channels 7–9 near 0.408, 0.483 and 0.557 MeV, 15 July 12:45–14:15 UTC. Require simultaneous Parker and focused agreement within 5% of the resolved focused count in each channel and the 1% interface check. Verify linearity at two trial yields. Use the mean log observed-to-predicted scale once. Carry the same value and uncertainty everywhere, rechecking energy. Missing support leaves D2 unavailable.
- **D3, trend.** Preserve GOES-8 14 July 16–17 and 15 July 13–14 UTC. Define $\Delta_E=\ln(F_{E,2}/F_{E,1})$ and $\Delta_H=\Delta_{100}-\Delta_{10}$. The known observed values are +1.34054, −1.63559 and −2.97613. The qualitative test requires positive >10 and negative >100 changes with intervals excluding zero. The quantitative comparison additionally requires all three residual intervals inside ±$\ln 2$. Only the independently admitted P3 primary can decide this inherited comparison. The yield cancels for linear event excess. Do not assume cancellation with nonlinear waves or additive backgrounds.

The archived retrospective controls cannot establish independent validation. The inherited margins are hypotheses for this study. They cannot be selected anew after the current results.

## 13. Numerical gates and independent checks

Retain applicable stricter approved criteria. The following tests are prerequisites for physical interpretation. For a missing reference or unsupported configuration record SKIP. If a computed interval crosses a required tolerance, label the failure inconclusive and retain the interval. A resolved discrepancy is FAIL with its physical or numerical cause. A parser, build or corrupt input failure is ERROR.

| Gate | Independent fixture or comparison | Required result |
|---|---|---|
| Geometry and jump | Sphere and cap, wrong root, grazing contact, two roots in one step, moving oblique line, independently solved fast branch | Correct status and sign. Relative jump residual within $10^{-8}$ and swept rate within $10^{-10}$ on analytic fixtures. |
| Material evolution | Constant state, expanding parcel, cap rezone, passage across source surface, subfast interruption | Recover $p/\rho^{1/3}$, error at most $10^{-11}$ constant and $10^{-3}$ refined variable-flow fixture. Preserve prior particles. |
| Conservation | Number and energy including upstream, downstream, wave, loss, seed, shock and cap terms | Deterministic residual within $10^{-8}$ of the ledger scale. Native compensated balances within $10^{-10}$ of absolute operands, exact zero on empty sums. |
| Transport | Independent planar and expanding full-domain transient, ballistic limit, focused return and pulse broadening | At most 5% of resolved band peak for the specified time profiles and 5% relative cumulative escape energy. |
| Split and boundaries | Transfer offsets, paired sheath tests, time resolution and cap expansion | Simultaneous ±1% on supported contrasts. Unbounded omitted tails block attribution. |
| Detection | Known response, non-nested mesh and analytic exposure integrals | Observer error within 1% of fine band peak. Resolved 10% crossing uncertainty within five minutes. |
| Parker applicability | Same escaping distribution and matched detector, focused reference | Simultaneous 5% of peak and one five-minute bin for timing claims. D2 requires the separate count criterion. |
| Energy | Interval and cumulative injected energy plus shock work divided by incident kinetic energy | At most 1% in the prescribed test-particle experiment. Include stored and lost populations once. |

Check one and four MPI ranks, checkpoint and resume at formation, active acceleration, the fit join and passage. Plant a stale field epoch, reversed shock work, duplicate transfer, missing return and one-rank failure. Require rollback before any new publication and matching replay of the accepted state. Verify sensitivity by observing each expected rejection with its own diagnostic.

## 14. Beyond 1 AU and the wave-feedback experiment

### Passage does not terminate the source

Continue the same finite-age solution through the detector crossing. At that state run one pair with identical geometry, transport, shock work and downstream state. Suppress new seeds in one copy only. Keep the detector fixed to the spacecraft trajectory, with separate outward and inward contributions. Repeat earlier births and post-passage birth tags without resetting energy, scattering state or residence age. Confirm that a particle moving beyond 1 AU can return. Test the constant-coefficient half-line first-passage law before using the moving geometry.

The primary post-passage materiality contrast is above 10 MeV in complete, independently admitted connected sheath hours. Report >30 MeV as secondary and >100 MeV as an energy-dependent diagnostic, including any fast tail. Use the inherited $\ln(1.25)$ margin for the log ratio of continued-injection to no-new-seed fluence. Claim a small contribution only if its upper interval is below the margin and the sensitivity to finite residence, response and reachability has been resolved. An unknown path, an unsupported band or an invalid denominator leaves the claim unavailable. Report the all-hours connected-line experiment separately as a hypothetical transport geometry.

### Track A and both representations of Track B

Only proceed for qualified moving lines and scattering domains. Reconcile the initial spectral energy, wavenumber support, plasma frame, polarity, propagation branches, seed supply, boundary drive, cascade and losses before comparing feedback [13–15]. Use the same exposure and geometry masks. The stationary regression and reduced feedback receipts do not certify operation in the event.

For each of Track A's four-spectrum model, Track B's resolved model and Track B's integrated model, run a passive-scattering partner with prescribed wave history and a live partner. Use a common initial spectrum. Conserve branch integrals when projecting onto the common support. Where the integrated model assumes a spectral shape, label that reconstruction explicitly. Keep actual evolved spectra distinct from derived displays.

Report magnetic power per wavenumber, signed growth and damping, wave transport and cascade, work paid by particles, background work, scattering rate and particle fluence by energy. State whether a growth rate refers to amplitude or energy. Remove advection, expansion and boundary terms before calling a local power change amplification. No second wave source may duplicate shock work or the particle payment. If cascade or a native owner is unqualified, omit the dependent physical claim and retain the prescribed comparison.

## 15. Uncertainty, convergence and resources

### Sampling plan

For deterministic replay keep identical operator inputs. Refine spatial, time, pitch, momentum and response resolution independently, then jointly. Use active steps 15, 7.5 and 5 s for reproduction, inherited 60, 30 and 15 s host windows with subcycling for continuation, and 64, 128 and 256 cells per decade in momentum for the proposed higher-resolution check. Refine the near-shock mesh and both caps independently. Compare non-nested observer grids. Inspect impulse propagation and time-dependent momentum fronts for artificial broadening. Repeat beyond the nominal last level when convergence is not resolved.

For stochastic contrasts the replicate is an independent whole history. Share keys across matched interventions within that replicate and reserve separate development keys. Index the deciding family by every predeclared threshold, cut, arm and numerical contrast. Freeze its size $K$ and endpoints before scoring. Reserve simultaneous 95% coverage with two-sided error $0.05/K$ per scalar unless an independently verified joint procedure is reviewed first. Keep skipped coordinates in the original family. Do not treat snapshots, tags, energy bins or the two spacecraft as independent realizations.

Size on the measured standard deviation of paired contrasts at the actual target particle weight. For a planning half-width $h_j$ use the maximum of $(z_{1-0.025/K}s_j/h_j)^2$, rounded up, with explicit variance uncertainty and paired whole-run diagnostics. Reserve sampling at most one third of each numerical margin. Check tails and coverage on independent references before using a mean interval. An unbounded family or an unaffordable design remains unscored. Separate physical scenario spread, sampling, instrument systematics and numerical error.

### Work volume

The previous 32 scans used 34.8 summed process-wall seconds. Serial particle history medians were 18.4 s at r1, 62.2 s at r2 and 171.4 s at r3. Those timings cover less than one hour of active acceleration. Forecasting the new campaign from passive duration would be misleading.

For the first three engineering geometries, two resolutions and three matched states R0–R2 budget 18 deterministic histories. If pre-join states are reused, preserve the 18 logical results. For R3 budget a minimum of three source histories times two transport treatments per admitted reconstruction and resolution. The wave study adds six arms per eligible physical configuration and replicate. These counts exclude boundary, restart, fault and statistical studies. Measure representative active, focused and passive segments, memory and I/O before assigning full-event wall time.

## 16. Implementation sequence and release products

| Sequence | Work and dependency | Completion evidence |
|---|---|---|
| 0. Preserve baseline | Version the local reconstruction, transport driver, analysis and input schemas. Snapshot existing results before further changes. | Clean rebuild, identical input hashes and an explanation of any numerical differences |
| 1. Parallel development | A builds continuation and downstream ownership. B reconstructs early input families. C verifies shock crossing. D builds response and uncertainty tests. | Independent local fixtures, negative controls, physical input inventory |
| 2. First matched runs | A plus D exposure integration, after a supported continuation exists. B and C can continue. | Common pre-join state, R0–R2, temporal and cohort ledgers, two-map checks |
| 3. Early physical history | Combine B with the admitted A volume and C injection controls. | R3 and late controls through 18:00, with onset brackets and explicit censored cases |
| 4. Coupled tests | Add kinetic injection, focused propagation and detector folding. | R4–R5, restart, numerical, energy and interface decisions by band |
| 5. Full history | Require extended upstream and downstream support, multiple spacecraft timing and topology masks. | Continuation through 17 July, separate pre-passage and post-passage claims |
| 6. Turbulence | Admit one moving-line live owner at a time and its passive partner. | R6 and R7 with signed balances, spectra, work, absolute intensity and response differences |

### Software responsibilities

Extend the existing **sep_corona_swcme/shock_front** configuration, provider and diagnostics for finite support, evolving orientation and event times. Retain **sep_coronal_cme** as the jump and deterministic transport owner. Reuse **srcSEP/util/sep_coronal_transport** for compatible smooth material evolution. Bring the experimental LASCO driver under a reviewed source path with inputs, CLI readback and regression tests. Do not copy the shock law into a second driver. Reuse the existing observer and comparison adapters after verifying their applicability to a curved line.

The input deck must specify accelerator mode, seed fraction, physical scattering law and return policy separately. Reject incompatible legacy release efficiencies in matched mode. A CLI override may confirm the deck without changing the meaning of a fraction. Register bounded verification in the SEP runner. Schedule longer coupled checks separately. Preserve immutable snapshots, compiler and executable identities, wall time, memory, rank/worker layout, stochastic keys, native logs, failure reasons and checkable figure inputs.

## 17. Deliverables, failure handling and review decisions

### Minimum paper-quality products

1. A reconstruction atlas showing calibrated image differences, projected tracks, alternative surfaces, magnetic footprints, fast Mach maps, shock-observer intersections and timelines. Include rejected and unconstrained solutions.
2. A time-resolved accelerator ledger of upstream conditions, seed distributions, shock compression, escaped and retained protons, first-passage and return distributions, work and losses. Publish both density compression and magnetic compression.
3. A detector atlas of absolute intensities, disjoint energy distributions, pitch-angle anisotropy and observed exposures, with data gaps and model masks. Publish modeled shock spectra alongside arriving spectra. Show linear and logarithmic time profiles on common axes without rescaling.
4. A comparison of wave power and particle evolution for all qualified arms with response, conservation, uncertainty and convergence tables. State the physical reason for excluding each unqualified coordinate.
5. A versioned, independently replayable package with the reviewed protocol, external source identifiers, scripts, exact native build inputs, generated result hashes, environment and signed decision log. Respect redistribution restrictions.

### Decisions requested from external reviewers

| Question | Recommended disposition |
|---|---|
| Can one LOS feature define the connection? | Retain the degeneracy. Require independently supported angular structure or report alternate histories. |
| Must the study obtain the full event MHD volume? | Permit bounded reduced tests. Require the volume or an equivalent independently constrained evolution when plasma or topology decides the answer. |
| Which experiment should run first? | R1 and R2 against the implementation-matched passive branch. Keep the early and kinetic work in parallel. |
| Is diffusive injection adequate? | Retain it as a control. Require kinetic closure or explicit limits for event claims. |
| Can a new yield be fitted? | Only the inherited D2 procedure after its gates. Keep the original yield for the engineering comparison. |
| When are live wave runs admissible? | After moving-line, energetic, kinetic, observer and native feedback checks for the chosen regime. |

Record reviewer, date, decision, rationale and affected configuration hash. A revision needs a new filename and a complete change log. Do not write revised judgments into the original design. A failure of the physical hypothesis is publishable. It does not authorize changing data membership or retuning the source.

## 18. Scientific basis and inherited requirements

[1] Kwon et al. (2014), [CME and shock structure in three dimensions](https://doi.org/10.1088/0004-637X/794/2/148). [2] Rouillard et al. (2016), [pressure-front reconstruction, shock properties and magnetic connection](https://doi.org/10.3847/1538-4357/833/1/45). These motivate alternative morphology and connectivity tests. The Bastille event has different viewing support.

[3] Mulligan et al. (2001), [multiple-spacecraft modeling of the Bastille Day magnetic cloud](https://doi.org/10.1029/2001GL013293). [4] Lepping et al. (2001), [Wind chronology, Table I](https://epact2.gsfc.nasa.gov/don/01Lepping.pdf#page=4). Local sheath and cloud context.

[5] Chertok and Grechnev (2005), [EIT difference imaging](https://doi.org/10.1017/S174392130500044X). [6] Gopalswamy et al. (2012), [cycle 23 ground-level events](https://doi.org/10.1007/s11214-012-9890-4). [7] Reames (2009), [particle release timing](https://doi.org/10.1088/0004-637X/693/1/812).

[8] Török et al. (2018), [Sun-to-Earth Bastille Day MHD calculation](https://doi.org/10.3847/1538-4357/aab36d). [9] Young et al. (2021), [EPREM proton acceleration and propagation](https://doi.org/10.3847/1538-4357/abdf5f). External model evidence requires its own time and coordinate mapping.

[10] Drury (1983), [diffusive shock acceleration](https://doi.org/10.1088/0034-4885/46/8/002). [11] Effenberger and Litvinenko (2014), [limits of diffusion with focusing](https://doi.org/10.1088/0004-637X/783/1/15). [12] van den Berg et al. (2020), [focused transport primer](https://arxiv.org/abs/2012.07570).

[13] Vainio and Laitinen (2007), [shock acceleration in self-generated turbulence](https://doi.org/10.1086/510284). [14] Bamert et al. (2004), [wave excitation at the interplanetary shock](https://doi.org/10.1086/381962). [15] Bamert et al. (2008), [upstream turbulence and cascading](https://doi.org/10.1086/529491). The last two constrain conditions near the subsequent interplanetary shock. Neither measures scattering in the low corona.

### Companion documents in the AMPS checkout

[Reconstruction working paper](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md) · [Coronal onset and controls](BASTILLE_CORONAL_ONSET_PROPOSAL.md) · [Sun-to-Earth D2 and D3](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md) · [Beyond 1 AU](BASTILLE_BEYOND_1AU_SHOCK_INJECTION_PROPOSAL.md) · [Scattering and physical support](../../PARTICLE_SCATTERING.md) · [Post-passage physics](BASTILLE_POST_PASSAGE_MODEL_REVISION_PROPOSAL.md) · [Native wave comparison](B12_NATIVE_COMPARISON_PROPOSAL.md).

These are internal design constraints, distinct from the external literature. This proposal clarifies the required controls and sequence. It does not supersede existing signed numerical gates or transfer stationary qualification to an evolving event.
