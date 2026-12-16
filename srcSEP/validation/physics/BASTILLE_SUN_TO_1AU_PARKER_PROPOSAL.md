# Bastille Day proton transport from the Sun to 1 AU

**Proposal for external review · 14 December 2026**

## 1. Objective and decision requested

Run AMPS with the native Parker mover on a moving magnetic flux tube for the 14–15 July 2000 Bastille Day event. Reconstruct the connected shock, evolve the proton accelerator and transport the escaping population to spacecraft near 1 AU. Compare modeled time profiles, hourly energy spectra and integral intensities with GOES-8, ACE and SOHO. The first campaign uses prescribed scattering. The resulting source and observer operators will support a later comparison of the two self-excited turbulence models.

The primary question is whether one evolving source can reproduce both the rise above 10 MeV and the decline above 100 MeV before shock passage. In two previously inspected GOES-8 hours, the >10 MeV mean increased from 5,553 to 21,217 pfu while the >100 MeV mean fell from 368 to 71.7 pfu. The earlier fixed-spectrum pilot gave an increase in both channels. CME deceleration, shock compression, energy-dependent escape, magnetic connection and cooling can affect these observables. The campaign uses controlled variations to measure their contributions. [NOAA GOES-8 EPS record](https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07/goes08/csv/g08_eps_5m_20000701_20000731.csv) · [Pilot analysis and provenance](BASTILLE_PARKER_PILOT.md#radiation-energy-extension-and-goes-8ace-comparison)

Reviewers are asked to assess the two-way shock boundary, the admissible event geometry, the instrument models, and the verification and comparison criteria in §§3–7. In particular, review the ±1% interface budget for calibration, the 1% limit on shock energy conversion, the 5% Parker adequacy criterion and the evidence needed to admit each instrument. A completed run provides matched observer predictions and an uncertainty assessment. This is a retrospective test of event reproduction. Independent predictive validation requires a separately frozen test on eligible observations or another event.

### Starting position

| Component | Available evidence | Remaining work |
|---|---|---|
| Parker transport | Native diffusion and adiabatic cooling. The existing source-and-deletion control passed on one and four MPI ranks. | Connect to the two-way shock layer and qualify the event clock, transfers, sampling and restart together. |
| Shock acceleration and return | Shared finite-age absorbing benchmark and isotropic finite-volume shock solver. A Schur-complement split of a single planar mesh preserved integrated state to about $2.3\times10^{-16}$ relative. Refined work agreed with an independent pressure integral to 0.18%. | Qualify a transient reference with tube geometry and test the moving particle–grid handoff separately. |
| Event archive | Preparation verified 56 manifest entries, constructed radiation exposure masks and reproduced the 61–107 s ACE-to-SOHO shock lag. | Admit a coronal and heliospheric front, an open connected line, common-frame observer states and a qualified plasma history. |
| Observation operators | Existing tools align pilot results to GOES and ACE channel windows and reconstruct SOHO HSTOF telemetry counts and published broad bands. | Apply and verify the operators on native samples. Establish HSTOF response and live time and quantify GOES response and access uncertainties. |

The registered development checks passed 17 of 17 (four absorbing, seven transport and six preparation). The planar cases also passed ASan/UBSan. Event admission currently reports **SKIP**. [Implementation and tests](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md) · [Offline event preparation](../../test/event_2000_07_14/README.md)

## 2. Model scope and governing physics

The [nominal design record, revision 3](bastille_moving_shock/pilot_design_v1_review3.json) specifies the source, transport and downstream assumptions shared with the [moving-shock pilot](BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md). **No pilot comparison may inform P3 configuration.** The analytic pilot field, spherical height proxies and Wind-based downstream depth prescription have no standing as reconstructed event inputs. The timing of production above 100 MeV is conditional on the early normal Alfvén Mach number, obliquity and confinement history. Apply the two-stage selection rule in §6 even if only a pilot spectrum is requested.

Use a reporting interval of **14 July 2000 10:03 UTC through 15 July 15:00 UTC**, a span of 28 h 57 min. Start dynamics at the first independently supported connected shock epoch. The GOES-8 >100 MeV channel already has a signal in the 10:45–10:50 UTC exposure, before the 10:54 UTC LASCO appearance. Keep these early observations visible with their model-coverage flag and propagate the uncertainty in onset. Use one physical line per run. Staggered anchors and alternative admissible histories are separate sensitivity runs. The baseline starts with zero event population at the supported onset. Independently supported prehistory or a suprathermal seed population can enter as declared hypotheses. [GOES-8 exposures](https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07/goes08/csv/g08_eps_5m_20000701_20000731.csv) · [LASCO halo catalog](https://cdaw.gsfc.nasa.gov/CME_list/halo/halo.html)

### Parker transport away from the shock

Let $s$ be physical arclength on the material line, $A=\Phi/|\mathbf B|$ the cross-sectional area of a tube carrying magnetic flux $\Phi$, $p$ plasma-frame proton momentum, and $f$ the isotropic phase-space density. The prescribed-scattering equation on the moving material line is

$$
\left.\frac{Df}{Dt}\right|_{\rm plasma}
=\frac{1}{A}\partial_s(A\kappa_\parallel\partial_s f)
+\frac{\nabla\cdot\mathbf U}{3}\,p\,\partial_p f,\qquad
\kappa_\parallel=\frac{v\lambda_\parallel}{3}.
$$

The native forward particles represent $4\pi p^2 A f\,ds\,dp$. Their diffusion drift includes derivatives of $\kappa_\parallel$ and $A$. Material motion carries convection. Momentum obeys $d\ln p/dt=-\nabla\cdot\mathbf U/3$ in smooth flow. Use the physical divergence from the same background snapshot and stop its integral at each ownership change or terminal exit. Apply the shock jump once in the accelerator. [Parker (1965)](https://www.sciencedirect.com/science/article/pii/0032063365901315) · [Native Parker mover](../../parker_mover.cpp)

Use the historical prescribed mean free path $0.06892\ {\rm AU}(p/p_{\rm ref})^{1/3}$ at 1 AU, with $T(p_{\rm ref})=0.4834$ MeV. The baseline multiplies it by $R/(1\ {\rm AU})$. The proposal also tests a constant radial factor. Diagnose the diffusion regime using $\lambda_\parallel$ relative to gradient and focusing lengths, the first-harmonic estimate $3|\kappa_\parallel\partial_s f|/(vf)$, and the earliest possible transit time along the field line. A signal preceding causal transit falls outside the Parker timing domain. Qualify prompt or directional claims with a focused transport check. [Transport and coefficient specification](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#6-transport-and-adiabatic-work)

### Moving shock and accelerator

Orient the normal into the upstream plasma and compute inflows $u_i=V_n-\mathbf U_i\cdot\hat{\mathbf n}$ in a common frame. Obtain $r=\rho_2/\rho_1$ from a supported MHD fast jump and check $u_1/u_2$. The familiar $q=3r/(r-1)$ is the test-particle limit for the shock phase-space density. The evolving escape spectrum comes from the transport solution near the shock.

The connected patch sweeps $n_{p1}u_1 A_{\rm sh}$ protons/s, where $A_{\rm sh}=\Phi/|\mathbf B_1\cdot\hat{\mathbf n}|$. Inject a fraction $\eta_{\rm seed}$ at 0.10 MeV in the primary case. Repeat with 0.30 and 1.00 MeV as physical sensitivities at the same seed efficiency and with the full energy screen. Before the particle run compute $3u_1/v(p_0)$ over the supported source history for each seed energy. At 0.10 MeV it is 0.417 for 608 km/s and reaches unity at 1,459 km/s. Values at or above unity lie outside the assumed weak-anisotropy injection regime. Resolve any such source interval that contributes to the primary verdict with a qualified kinetic injection treatment. Report the timing and consequence if it remains unsupported. Values below unity still require a kinetic sensitivity where the proxy is appreciable. Record the nominal seed energy before any moving-source pilot and include the alternatives in the robustness report. A time-independent seed efficiency cannot account for a time-varying injection error.

Use $\eta_{\rm seed}=10^{-6}$ for conditional trials and the single fit in §6 for eligible absolute comparisons. Stop seed input when an admitted front becomes subfast or disconnects. Continue accounting for the retained population. Report unresolved geometry, terminal particles and unsupported prehistory explicitly.

In the production layer use the same tube area $A(s,t)=\Phi/|\mathbf B(s,t)|$ and physical smooth-flow divergence $\theta=\nabla\cdot\mathbf U$ as in the exterior. Let $s$ denote instantaneous arclength along the line through the shock. In the smooth subdomains the equation is

$$
\left.\frac{Df}{Dt}\right|_{\rm plasma}
=\frac{1}{A}\partial_s(A\kappa_s\partial_s f)
+\frac{\theta}{3}p\partial_p f ,
$$

Here $\kappa_s$ is the effective arclength coefficient and tends to the exterior $\kappa_\parallel$ through the continuous transition. For the shock-local normal projection use $\kappa_n=c_n^2\kappa_s$ with $c_n=|\hat{\mathbf b}\cdot\hat{\mathbf n}|$. Use the actual field-line mapping to each interface and the local flux-tube face area. Deposit seeds and apply the compression momentum flux at the shock jump using the normal speeds and $A_{\rm sh}$. Smooth-flow divergence is sampled on each side and excludes the jump.

For a moving finite-volume cell let $g=4\pi p^3 f$ be number density per unit $\ln p$. Store the inventory $\int A g\,ds\,d\ln p$. Use face number current $A(a_{\rm rel}g-\kappa_s\partial_s g)$ per unit $\ln p$, where $a_{\rm rel}$ is plasma velocity relative to the moving face along the material line. Use smooth momentum flux $-A\theta g/3$ per unit arclength. Update volumes and face currents consistently with the same material snapshot. In the overlap the tracer drift must recover $\partial_s\kappa_s+\kappa_s\partial_s\ln A$ in addition to relative advection. The jump supplies shock work separately. These choices allow the two sides of the handoff to use a common transport law.

Use $L_c=10^8$ m normal to the shock as the trial strong-scattering scale and a transition of thickness $L_c$. Vary the confinement scale, transition width, Bohm multiplier and accelerator $\kappa_\perp/\kappa_\parallel$ (1 nominal, 0.1 on both sides as a separate case) as physical sensitivities. Use the constant-area planar free-escape spectrum as a limiting benchmark. In that limit Eq. 6 gives the spatial profile, Eq. 8 the current, and the factor $1/(1-e^{-X})$ in Eq. 7 gives the slope $q(1+G)$ with $G=1/(e^X-1)$. [Ohira, Murase & Yamazaki (2010), Astronomy & Astrophysics **513**, A17, Eqs. 6–8](https://doi.org/10.1051/0004-6361/200913495) · [Open preprint](https://arxiv.org/pdf/0910.3449#page=3)

### Near-Sun geometry and planar admission

For a radial illustration with $A\propto r^2$, the nominal transition ends at $2L_c$ and the outermost overlap reaches $D+h=4.1\times10^8$ m. The widest transition reaches $5.1\times10^8$ m. The area change is $2\ln[1+(D+h)/r_{\rm sh}]$ in this illustration. Obliquity and field curvature in the event require the actual arclength geometry.

| Shock radius | Nominal transition end divided by radius | $D+h$ divided by radius, nominal / wide | Nominal $\Delta\ln A$ |
|---|---:|---:|---:|
| $2.5\,R_\odot$ | 0.115 | 0.236 / 0.293 | 0.423 |
| $5\,R_\odot$ | 0.0575 | 0.118 / 0.147 | 0.223 |
| 1 AU | 0.00134 | 0.00274 / 0.00341 | 0.00547 |

Use the geometry-aware layer for the primary trajectory. At each source epoch report $(D+h)/r_{\rm sh}$, layer arclength relative to the local field and shock curvature radii, the full-layer variation of $\ln A$, and $L_{\rm diff}/L_A$ over the populated momenta relevant to the scored bands. Here $L_A=1/|\partial_s\ln A|$ and $L_{\rm diff}=\kappa_s/|a_{\rm sh}|$ uses the plasma inflow relative to the shock intersection along the same line. Use the complete layer including the downstream domain for arclength, area and local-scale checks. Report unresolved projection, vanishing inflow with finite diffusion, or unsupported curvature explicitly.

**Proposed planar limit.** A planar surrogate may be used in a stated interval only if all these ratios and the full-layer $\ln A$ variation stay at or below **0.05**, and the planar result agrees with the geometry-aware reference within **2%** of the resolved peak band flux and the cumulative escape energy on that interval. Apply these bounds before observational use. The 0.05 limits screen geometric variation and the direct comparison bounds the transport error. At $2.5\,R_\odot$ and $5\,R_\odot$ the radial example already requires the tube treatment. An unresolved geometry-aware comparison leaves the affected physical source history unavailable for a P3 verdict.

Apply the proposed 1% test-particle screen to seed energy plus shock work relative to the kinetic energy processed by the connected patch, at each physical source interval and cumulatively. Include retained and lost particles in the work ledger. The initial output range is **0.10 MeV to 3 GeV**. Extend the transported momentum domain as required to bound tail contributions and account for particles cooling into or out of the reporting range.

## 3. Work package A · Native moving-shock transport

**A1. Verify the transient layer.** Build a full-domain tube reference with analytic radial area, $A\propto r^2$, a prescribed wind with known smooth divergence and a moving spherical shock. Use independently discretized spatial fluxes and momentum work. Verify spherical diffusion, smooth cooling and geometrical conservation under face motion before adding the jump. Test finite-age escape for a pulse, sustained injection, changing confinement and shutdown, including a downstream volume long enough for return and terminal outflow. Cover at least the $2.5\,R_\odot$, $5\,R_\odot$ and 1 AU cases above, including the wide transition. Recover the planar solution in the small-layer limit. Require the geometry-aware calculation to detect omitted area drift and smooth divergence. Preserve the existing planar checks and register the geometry-aware cases when fixtures and tolerances are frozen.

**A2. Connect the layer to the native Parker mover.** Reuse the moving-front intersection, line geometry, material interval and first-passage routines. Add an opt-in matched source through the existing shock-source configuration. Keep the physical precursor scale $L_c$ separate from the numerical handoff. Use a finite overlap beyond the precursor transition as the initial particle-to-grid design. For interface distance $D$ and half-width $h$, transfer outward through $D+h$ and inward through $D-h$. For a Markov transport law, continuation at first passage uses the crossing time and full state at that time. Both solvers must implement the same law in the overlap. Test the grid and particle approximations to that continuation. Switch owner at the resolved passage time and finish the remaining substep under the new owner. Account for interface velocity, swept volume, and the projection between normal flux and tube flux.

Carry weight, momentum, kinetic energy, crossing time, species and ancestry for every transfer. Convert the layer's outgoing passage rate to Parker particles. Deposit returns at the actual inner-interface location and time, preserving the deposited number and energy moments. Check the two transfers with a common signed current and a balance for overlap inventory. In observer cells inside the overlap sum the contributions of disjoint owned populations once. Test this prescription against the full-domain solution from A1. [Material interval](../../main_lib.cpp#L1429) · [First-passage boundary](../../reduced_shock_boundary.cpp#L264) · [Native injector](../../reduced_shock_particles.cpp)

**A3. Qualify state and accounting.** Prepare the material, source, layer state, particle lists and ledgers together for each interval. Publish the candidate after collective readiness across MPI ranks. Preserve reproducible keys and crossing ordinals. Version the checkpoint to include the layer, overlap ownership, pending transfers, adopted geometry, momentum grid, cumulative ledgers and configuration digest. Restart before and after transfers of both signs. Exercise a refusal on one rank after candidate advancement. [Checkpoint owner](../../physics_checkpoint.cpp)

| Test | Independent result and proposed acceptance |
|---|---|
| Static and moving geometry | Compare analytic plane and sphere intersections and oblique passage. Verify signed flux, area and interface velocity. Timing error must fit the transverse root error converted to physical time. |
| Shock and exterior together | Compare with the full-domain transient reference in A1. Require agreement within 5% of the resolved peak band flux and cumulative escape energy, respectively, with numerical uncertainty included. |
| Conservation and rollback | Require residuals ≤ $10^{-8}$ of the operand scale in refined deterministic number and energy balances. Require compensated native ledgers within $10^{-10}$ of the summed absolute operands and exact zero for empty ledgers. A missed transfer, duplicate seed or reversed work sign must fail. |
| Smooth-flow cooling | Recover $p/\rho^{1/3}$ on a comoving parcel and the constant-divergence exponential. Check work for partial steps at a transfer. Use ≤ $10^{-11}$ relative for the constant case and ≤ $10^{-3}$ for refined variable flow. |
| MPI, state and restart | Run one and four ranks, strict and sanitizer library tests, rollback and checkpoint replay. Require consistent ownership and ledgers under the declared arithmetic and statistical tolerances. |
| Numerical interface | Hold area, divergence, scattering and seed rate fixed. Move $D$ beyond the transition and vary $h$ separately. Compare to the monolithic tube reference. Use paired, shared-key differences across whole-run replicates for the numerical contrasts. Require simultaneous intervals inside ±1% for all three folded HSTOF count changes against the pinned central split, including numerical and reference uncertainty. |

The original one-way launch with shock deletion remains a diagnostic control. At 0.483 MeV a local diffusion calculation gives about 0.57% survival at one hour and about a fourfold change in point density across the old launch-offset brackets. Quantify deleted weight by energy and release cohort if that control is run. Size statistical checks using independent development seeds. [Return calculation](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#22-how-an-absorbing-shock-changes-the-signal)

The joint number balance is initial inventory plus injected protons against final inventory plus terminal exits. The energy balance adds seed energy, shock work and smooth-flow work on the input side. Record upstream and downstream terminal fluxes separately. A loss at the truncated downstream end measures sensitivity to the chosen boundary. Internal transfers cancel in the combined ledger. Include both downstream and upstream inventory and bound momentum-grid outflow separately.

Before sealing P3, independently establish the supported downstream depth over the contributing history. Apply the [geometric limit](../../PARTICLE_SCATTERING.md#geometric-limit-of-the-straight-downstream-tube) for a local straight tangent. Run both end conditions at quarter, half and full support. Require the [two 1% comparisons](../../PARTICLE_SCATTERING.md#domain-decision-before-the-native-campaign) against full-length zero-gradient outflow. These are the full-length absorbing end and half-length zero-gradient outflow. Keep the other contrasts diagnostic. Include transport from earlier production through both calibration and comparison windows. A resolved excess in either deciding comparison makes the affected channel and epoch closure-limited. Exclude dependent inferences. Missing physical support or an unavailable omitted-tail bound leaves the affected use SKIP. A missing HSTOF amplitude alone does not block yield-independent D3.

## 4. Work package B · Event reconstruction and data admission

Run this package in parallel with A. Store a versioned supplement under the existing Bastille Day archive. Retain raw downloads, exact selectors, processing scripts, provenance, units, quality masks and hashes. Start from the pinned main and radiation manifests in the event preparation tool. Use front, field and plasma evidence to choose the model geometry. [Manifest IDs and acquisition inputs](../../test/event_2000_07_14/prepare_event.py)

| Required input | Reconstruction and admission |
|---|---|
| Shock formation, trajectory and normal | Assemble identified coronal/EUV or coronagraph front times and heights with projection errors. Use radio information to constrain formation under a documented interpretation. Treat LASCO CME leading-edge points as proxies with uncertain standoff. Fit the history against independently timed ACE, SOHO and Wind ramps in a common heliocentric inertial frame. [LASCO halo catalog](https://cdaw.gsfc.nasa.gov/CME_list/halo/halo.html) · [Wind shock analysis](https://epact2.gsfc.nasa.gov/don/01Lepping.pdf) |
| Front model | Use the existing spherical radius history for wiring tests. Prefer a finite-cap history for the primary case where a consistent fit to the arrivals and normals requires it. Extend the existing cap profile to time-dependent apex history and open-field ambient only if needed. The local ACE–SOHO lag of 61–107 s admits the trial Wind plane at 97.8 s. Retain the allowed spread of normals and the uncertainty transverse to that timing baseline. |
| Solar wind and shock jump | Reconstruct $\mathbf U,n_p,\mathbf B,T_p,T_e$ and composition for upstream pressure, field, fast speed and compression. Resolve ACE plasma fills, SOHO repeated moments and the transfer of Wind measurements to the modeled tube. Carry the allowed coronal and heliospheric backgrounds. Document which record or physical hypothesis controls each quantity. |
| Open magnetic line and observers | Prepare event-era photospheric harmonics or an equivalent coronal field. Trace a line open through the source surface, extend it with a Parker magnetic field consistent with the wind history and advect it in AMPS. Transform observer positions, field vectors and velocities into the same inertial frame. Repeat with early, middle and late anchors. Use an independently estimated transverse coherence scale to decide whether a spacecraft exposure represents the line. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) |
| Geometry-only replay | Record the accepted connected root, shock velocity and jump, material line and support at each source epoch. Require a leading transverse intersection that remains identifiable as the front moves. Join each original exposure and quality mask to its observer location, shock passage bracket and tube distance. |

Admit a physical run where the reconstructed history supports the connected source and observer sampling. A partial history can support a scoped trial with an explicit source onset, geometry assumptions and exposure limits. Preserve observations from earlier or unsupported intervals alongside their comparison status.

## 5. Work package C · Observation operators

Convert isotropic differential density into intensity by $J(T)=v(dn/dT)/(4\pi)$. Sample the model at the actual observer and over each exposure. Fold with the documented energy response, viewing geometry, frame, background and live time. Track a nominal top-hat threshold comparison as a distinct response approximation. Preserve fills and upstream arrival masks. On 15 July use the [instrument-specific upstream limits](../../test/event_2000_07_14/prepare_event.py#L28) of 14:16:19 UTC for ACE, 14:17:36 for SOHO and 14:37:00 for GOES-8. The last is a terrestrial commencement proxy subject to timing and geomagnetic access uncertainty. Require each full half-open exposure to end at or before both the instrument limit and the applicable model passage. Retain rejected exposures with a reason. Never shift or truncate an exposure to fit.

| Product | Proposed comparison |
|---|---|
| **GOES-8 EPS** | Compare complete five-minute and hourly integral intensities above 10, 30, 50, 60 and 100 MeV. Publish absolute profiles and >100/>10. Propagate response, geomagnetic transmission and high-energy tail uncertainty. [NOAA instrument data notes](https://archive.data.noaa.gov/satellite-spaceweather/GOES1-15/docs/reference_documents/datanotes.html) |
| **ACE/SIS** | Compare hourly >10 and >30 MeV integral intensities. The pinned extract has six overlapping hourly records per channel. Preserve fills and the observation limits. [OMNIWeb ACE/SIS extract](https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi?spacecraft=omni_goes_sis&res=hourly&start_date=20000714&end_date=20000715&activity=retrieve&vars=12&vars=13) |
| **SOHO/CELIAS/HSTOF** | Compare published spectra and broad bands using the original exposures. Obtain event-era foil loss, pointing, acceptance, live time, telemetry selection and background corrections. Reproduce the published 90-minute spectra to qualify the operator. Public pulse-height counts can support detector diagnostics before the absolute response is qualified. [Bamert et al. (2004)](https://doi.org/10.1086/381962) · [Archive and reconstruction status](BASTILLE_PARKER_PILOT.md#hstof-pulse-height-reconstruction) |
| **GOES-8 HEPAD** | Report the nominal 350–420, 420–510 and 510–700 MeV band averages for context. Require qualified backgrounds and response for absolute scoring. [NOAA HEPAD processing notes](https://www.ngdc.noaa.gov/stp/satellite/goes/doc/Note%20on%20HEPAD%20Processing.pdf) |

Verify the operators with independent analytical inputs that have known band averages and exposures. Include fault cases for energy units, thresholds, gaps, pointing and a shock crossing within an exposure. For a directional quantity report the isotropic projection and the qualified focused result where available. Check the observer products down to the plotted quantities, including units and time masks.

## 6. Work package D · Execute and compare

**Before any moving-source particle calculation, including a conditional pilot.** Archive the accepted bytes of [v1 design, revision 3](bastille_moving_shock/pilot_design_v1_review3.json) (proposed SHA-256 `7896f4e29fdd405625246c9ca6560b81f6dd85f1bd584adbfff702e7640667f7`), the [pilot selection rules](BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#selection-before-any-particle-run), this D3 contract, clocks, masks, nominal physics, controls and event reconstruction protocol with approval and date. The two GOES hours and prior control are already known. Retain the retrospective label. Model-only diagnostics may proceed with this record. Keep controls and sensitivities free of observed overlays, residuals and rankings. Numerical refinement may use conservation, independent solutions and controlled non-event measurements.

**Before any pilot overlay or physical P3 execution, whichever comes first.** Require a second, immutable record of the independently admitted §4 front, plasma, field, connection, downstream support history, detector/background operators, exposure lists, uncertainties, numerical precision design, input and software hashes. Apply [companion §8.1](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#81-one-conditional-calibration-for-the-entire-matrix). Exclude pilot particle histories, GOES trends and all other SEP channel values from reconstruction and case selection. An archive hash check or a passage time does not authorize access to fluxes for selection. If reconstruction is missing or ambiguous, keep the pilot model-only and D3 SKIP. After this lock a separate reader may overlay the nominal pilot descriptively. Only primary P3 enters D3. A changed physical choice requires a separate exploratory campaign and preserves the original record and verdict.

### D1. Pilot and production cases

Begin with short physical segments at source activation and near maximum acceleration. Resume a late pilot from an integrated earlier state. Measure cost and numerical precision on one and four MPI ranks. Use four ranks for the first complete trial if the measured memory and work distribution support it. Price the full run from the actual source, transfer and observer workload. A single field line may place most of the work on one rank.

Use 60 s host windows initially, at most 1,737 before subdivision over the reporting span, and refine to 30 and 15 s. Split at physical source, geometry and exposure cuts and refine the mover and layer substeps independently. Test front roots, field-line mesh, impulse timing, particle weight, momentum and domain truncation, observer integration and the numerical interface. Start with at least 2 AU of radial coverage and test 4 AU and longer where needed within the supported ambient. Require each resolved numerical error contribution ≤1% of the peak model response over the frozen channel and time grid and their sum ≤3%. Assign a separate absolute bound for near-zero signals. Publish the paired shifts and independent whole-run seed uncertainty. [Existing refinement design](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#73-physical-run-and-cost-preflight)

| Run | Purpose |
|---|---|
| **P3, primary** | Time-dependent matched shock and Parker transport with smooth-flow cooling, one accepted front and the adopted prescribed scattering. |
| **P2, cooling control** | Same seed input, front, accelerator and exterior coefficients with smooth-flow cooling disabled. Measure the change in transport and the resulting return and escape history. |
| **Source controls** | Retain the fixed-spectrum pilot and defined P0/P1 fixed-support comparisons. Use P2L/P3L for the old leakage prescription and P2D/P3D for the one-way launch with deletion where needed to diagnose differences. |
| **Physical sensitivities** | At the same seed efficiency vary the admitted front and plasma histories, line anchor, confinement, transition thickness and prescribed mean-free-path law. Vary one input family at a time for attribution. |
| **F1, focused check** | Use the same seed and physical layer for selected prompt and steep-gradient exposures. Schedule the full 15 July 12:45–14:15 UTC HSTOF calibration exposure in all three channels, using the measured view and a qualified focused mover. |

Tag modeled contributions by seed entry, first exit beyond the physical transition, latest exit, return history and shock radius. Report the fraction of the >100 MeV flux from earlier acceleration. Use the two absolute channels as well as their ratio when diagnosing softening. A decline in both channels can yield the same hardness trend while missing the observed low-energy rise.

### D2. One frozen seed yield

Fit at most one yield with primary P3 in **15 July 12:45–14:15 UTC, HSTOF channels 7–9** near 0.408, 0.483 and 0.557 MeV. Require the full modeled exposure, absolute response and positive resolved counts. Apply the ±1% numerical interface gate. Qualify the isotropic projection using F1 specifically over this exposure: at 0.48 MeV the trial mean free path near 1 AU is about 0.07 AU against a historical boundary distance of about 0.022 AU. Fold both calculations through the same instrument response. Require the simultaneous difference in each exposure-integrated channel count to lie within ±5% of the corresponding resolved F1 count. A failed or unavailable F1 check leaves the Parker-based yield fit unavailable.

Test linearity with two trial seed amplitudes. Estimate a single scale by averaging the three log observed-to-predicted ratios. Carry the fit and its uncertainty unchanged into the other cases. Recheck the accelerator power screen and report how much of the fitted exposure originates from earlier and smaller-radius release. If calibration is unavailable, report absolute predictions conditional on the trial yield and evaluate D3 wherever its own prerequisites are met. [Detailed calibration contract](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#81-one-conditional-calibration-for-the-entire-matrix)

### D3. Frozen comparisons and decisions

Use the previously specified complete GOES-8 hours **14 July 16:00–17:00 UTC** and **15 July 13:00–14:00 UTC**. Let $F_E$ be the integral hourly mean above threshold $E$. Report

$$
\Delta_{10}=\ln(F_{10,\mathrm{late}}/F_{10,\mathrm{early}}),\qquad
\Delta_{100}=\ln(F_{100,\mathrm{late}}/F_{100,\mathrm{early}}),\qquad
\Delta_H=\Delta_{100}-\Delta_{10}.
$$

Average each intensity within its original exposure before forming a ratio. The nominal archived means give $\Delta_{10}^{\rm obs}=+1.34054$, $\Delta_{100}^{\rm obs}=-1.63559$ and $\Delta_H^{\rm obs}=-2.97613$. Preserve covariance between thresholds and cuts. Report the original means and any independently justified response or background correction with uncertainty. All deciding means must be positive and resolved.

**Yield independence.** In linear prescribed transport with the geometry and physical coefficients fixed, each predicted event-excess flux is proportional to $\eta_{\rm seed}$. The common factor cancels in all three log changes. Verify the proportionality using two trial yields and compare consistently defined event-excess intensities. An additive background must be handled with the independently specified observation operator before taking these ratios. A missing HSTOF yield fit leaves absolute amplitudes conditional and does not block the GOES trend tests.

**Deciding run and intervals.** Use only the pinned primary P3 for both verdicts below. Propagate joint measurement and model uncertainty within that configuration, preserving shared detector and input draws. Use independent whole-run seeds for numerical sampling. For simultaneous 95% coverage use seven two-sided Bonferroni intervals: the two observed and two modeled channel changes and the three model-minus-data residuals. Use nominal coverage $1-0.05/7$ for each. Publish the residuals even when the sign test fails. Report the other admitted structural cases as a range of modeled changes with their coverage and exclusions. Do not score, rank or promote them. A failed primary retains its own result.

| Verdict | Frozen criterion |
|---|---|
| **Qualitative trend reproduction** | The observed and modeled intervals for $\Delta_{10}$ lie above zero and those for $\Delta_{100}$ lie below zero. This tests the direction of change in the two channels. |
| **Quantitative trend reproduction** | The qualitative criterion passes and all three residual intervals $\Delta_{\rm P3}-\Delta_{\rm obs}$ lie wholly within $[-\ln 2,+\ln 2]$. The same factor-of-two allowance applies to each late/early flux ratio and to the change in hardness ratio. |

The proposed $\ln 2$ margin tests whether the model captures the scale of the observed change as well as its sign. It belongs to the first design record, before any moving-source pilot, subject to this review. A decline of $\Delta_{100}=-0.05$ against $-1.63559$ misses it even with vanishing numerical error. Report absolute flux residuals descriptively unless a separate agreement margin was frozen before the first physical run. Where complete exposures, supported transport or a bounded observation error are unavailable, report the nominal comparison and SKIP the affected verdict. An evaluated criterion that misses its frozen bound is FAIL, with insufficient precision identified separately from a resolved discrepancy. A build, runtime or integrity fault is ERROR. Retain the other profiles, peaks, fluences and pointwise spectral residuals as secondary products.

For a Parker timing or directional claim, check causal path time and the focused comparison. Propose a 5% of peak simultaneous allowance for the Parker approximation over common eligible cuts. If focused matching is unavailable or the criterion fails, label the affected result as an isotropic Parker calculation and withhold that timing or directional inference. [Focused and numerical adequacy criteria](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md#73-physical-run-and-cost-preflight)

## 7. Delivery and readiness record

| Milestone | Required deliverable | Enables |
|---|---|---|
| A1–A3 | Registered tests, transient reference, native return and source transactions, verified ledgers and restart | Native coupled P3 and calibration checks |
| B | Reproducible geometry and plasma deck, observer locations and masks, source interval, timing replay | Physical event trajectory |
| C | Verified response operators and per-instrument eligibility | Exposure-matched comparison |
| D1 | One- and four-rank pilot receipts, cost estimate, convergence results and complete supported P3 history | Frozen production comparison |
| D2–D3 | Frozen yield or explicit trial yield, spectra, time profiles, controls, uncertainty and verdicts | Reviewer assessment of event reproduction |

Deliver a reviewer package with the AMPS revision and patch digest, executable hash, compiler and MPI configuration, test receipts, raw data manifests and selectors, geometry replay, observer masks, source and checkpoint histories, refinement evidence, machine-readable comparison table and captioned plots. Include a portable bundle or checksummed acquisition and reproduction instructions. Identify inputs that require archive or instrument-team access. The shared tests and nominal observation masks can already be reproduced from the AMPS checkout. [Current reproduction commands](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#running-the-checks)

The critical path joins **native coupling and event reconstruction**. Instrument response work can proceed in parallel. A completed Parker campaign provides an upstream particle comparison at 1 AU. Coupled Track A and Track B runs will require focused moving-source qualification and separate ambient-wave and ACE/MAG gates. [Wave-validation proposal](BASTILLE_20000715_OBSERVATIONAL_VALIDATION_PROPOSAL.md)
