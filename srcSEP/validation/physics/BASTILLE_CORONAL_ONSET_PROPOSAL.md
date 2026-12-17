# Starting the Bastille Day SEP calculation in the low corona

**Proposal for external review · 16 December 2026 · version 3**

## 1. Recommendation

**The pilot misses the beginning of the event.** By 10:40 UTC on 14 July, GOES-8 and GOES-10 already recorded 2.20 and 1.53 pfu above 100 MeV. The first modeled seeds entered at 11:10:45. The archived fractional rise trails the observations by roughly three hours. Moving grid cells affect its precise timing (§2.2). In a front-only replay, starting the front 51 minutes earlier brought the first fast shock forward by only ten minutes. The trial ray also lacks the density needed to explain the reported 130 MHz type II emission (§2.3). First locate a plausible radio source, then test whether its shock connects to Earth.

Start the background, field-line and particle calculation at **09:00 UTC on 14 July 2000**. Resolve the corona from **1.1 solar radii** through the source surface and out to the spacecraft. Follow the eruption from its first independently supported motion. Let the evolving shock and its connection to each open field line determine when particle injection begins. Carry the resulting distributions continuously through 1 AU and through **17 July 14:37 UTC**, a 77 h 37 min calculation.

**First decision for reviewers.** Approve a reconstruction of the early front and upstream plasma, followed by a short, time-dependent calculation through 14 July 18:00 UTC. Use a focused transport calculation to judge the prompt arrivals. Retain the conservative Parker calculation to quantify acceleration, storage and late transport. Extend the accepted histories after the early source, observer and numerical checks in §7. The clock and inner radius are proposed computational coverage. Neither specifies the time or height of shock formation.

**What this should answer.** Can a physically supported shock on a field line reaching Earth produce and deliver the prompt high-energy population? If it can, how much of that population remains at the next day's shock passage? If it cannot, identify whether the limiting step is formation, connection, acceleration, escape or transport. A separate early source remains a hypothesis. The observations have already been examined. This is a retrospective investigation and event validation remains **SKIP**.

## 2. What the existing profiles actually show

### 2.1 The missing interval is real

This investigation uses the five-minute corrected GOES-8 and GOES-10 EPS records, the particle-step ledger, the hourly spectra and the plotter for the [active shock campaign](../../LOG.md#bastille-day-active-shock-and-post-passage-scattering). The two GOES records agree on the rapid rise before the first modeled injection. Values below are integral intensities in pfu (protons cm⁻² s⁻¹ sr⁻¹). Use native UTC tags. A five-minute product cannot give an exact first-particle timestamp.

| 14 July UTC | GOES-8 >10 MeV | GOES-8 >30 MeV | GOES-8 >100 MeV | GOES-10 >100 MeV |
|---|---:|---:|---:|---:|
| 09:00–10:00 median, 12 records each | 1.295 | 0.0851 | 0.0128 | 0.0180 |
| 10:30 | 1.17 | 0.0873 | 0.0397 | 0.0363 |
| 10:35 | 2.41 | 0.910 | 0.454 | 0.191 |
| 10:40 | 4.26 | 3.07 | 2.20 | 1.53 |
| 10:45 | 10.2 | 10.1 | 8.18 | 6.46 |
| 11:05 | 106 | 106 | 70.5 | 62.7 |
| 11:10 | 154 | 153 | 99.5 | 97.5 |

The [old front input](bastille_moving_shock/conditional.event) starts at **10:45:48** and $5.21R_\odot$. This is the first projected LASCO leading edge at 10:54:07 minus the historical 499 s light time. The local fast Mach number is **0.810**. The [pilot](bastille_moving_shock/tube_pilot.cpp#L184) skips the empty interval and bisects the switch to an accepted jump. Its first seed step begins 1,497.322 s later, at **11:10:45.3**, near $8.96R_\odot$ (0.0417 AU). At that instant the modeled accelerator has yet to supply any high-energy particles. Both spacecraft have already recorded a strong increase. The 0.5 AU setting in the continuation controls a later sunward boundary.

The [archived plotter](bastille_moving_shock/compare_post_passage.py#L112) also obscures the onset. The comparison begins at 11:00, puts the 11–12 UTC mean at 11:30, and [cuts the intensity axis](bastille_moving_shock/compare_post_passage.py#L141) at $10^{-9}$ pfu. The first >100 MeV mean is **$5.04\times10^{-14}$ pfu** in the model and **198.625 pfu** in GOES-8. The first modeled point is invisible. A line drawn to the next hour crosses the axis floor at an arbitrary time. The early diffusion tail is positive even in the first accepted step. Its first nonzero value has no interpretation as an arrival.

![Above 100 MeV the two GOES records rise before either trial has a solved shock. The middle panel compares two front histories. The last panel shows the historical particle model only.](../../../test_output/srcSEP/bastille-coronal-onset-v6/onset.png)

**Figure 1.** Panel A uses raw time tags of the corrected integral product. Panel B shows independent front queries on one equatorial ray, with the fast threshold marked at unity. Panel C compares the original step-end model at a virtual 1 AU observer to geosynchronous measurements. The early front trial produced no particle intensities. [PDF](../../../test_output/srcSEP/bastille-coronal-onset-v6/onset.pdf) · [Timing receipt](../../../test_output/srcSEP/bastille-coronal-onset-v6/diagnostic.json)

### 2.2 A delay in acceleration and a separate intensity deficit

To compare rise shapes despite different absolute levels, take the first sample reaching 10% of **each series' own maximum** over 14 July [10:00, 24:00) UTC. Use five-minute spacecraft tags and native accepted step ends, without interpolation or background subtraction. The source column divides the gross number of upward momentum-face crossings at the shock by the actual step duration. A particle can cross repeatedly. This column measures acceleration activity. It does not measure net escape or individual flight times.

| Integral threshold | GOES-8 | GOES-10 | Pilot gross upward rate | Pilot at 1 AU | Refined at 1 AU | GOES-8 / pilot maxima, pfu |
|---|---|---|---|---|---|---:|
| >10 MeV | 12:05 | 12:35 | 12:37 | 15:20 † | 15:26 † | 8,380 / 15.47 |
| >30 MeV | 11:25 | 11:30 | 12:44 | 14:45 ‡† | 14:45 ‡† | 3,330 / 5.93 |
| >100 MeV | 11:00 | 11:00 | 12:43 | 14:03 | 14:00 † | 408 / 0.807 |

‡ The first tenth-peak crossing occurs as the sampling cell changes. † The peak falls on that kind of step or on a plateau entered at a cell change. These flags leave the archive values intact.

![Rise profiles in all three bands. Purple measures the upward crossing rate in momentum at the shock and blue measures the modeled intensity at 1 AU.](../../../test_output/srcSEP/bastille-coronal-onset-v6/rise.png)

The apparent delays from GOES-8 are **3 h 15 min, 3 h 20 min and 3 h 03 min**. The nominal >100 MeV peak is about 506 times smaller than the measured peak. No time shift resolves that amplitude gap. Keep these comparisons descriptive until the observer test in §6. Even without a fractional threshold, both spacecraft see the event before any modeled injection.

The source itself develops slowly. At 11:45:48 the equatorial compression is 1.418 and the indicative steady phase-density slope $3r/(r-1)$ is 10.18. At 12:45:48 they are 2.461 and 5.05. The historical >100 MeV crossing rate reaches its tenth-peak level well after both GOES rises. Transport may add delay. Differences between the entries in this table cannot partition the delay because the source, release current and observer response have different temporal shapes. Tag birth, acceleration and outward transfer independently (§6).

**What fixes the 14:45 time?** The [cell locator](bastille_moving_shock/tube_pilot.cpp#L422) samples [one moving cell](bastille_moving_shock/tube_pilot.cpp#L923). At 14:45 the >30 MeV signal jumps from 0.439 to 0.794 pfu across a 0.593 threshold on the nominal grid, and from 0.477 to 0.644 across 0.545 on the refined grid. Both cross the same [geometric face](bastille_moving_shock/tube_pilot.cpp#L726), at fractional index $47/56=94/112$. Identical times give no independent evidence of observer accuracy.

**The nominal >30 MeV peak follows a cell change.** At 18:23 the intensity jumps from 4.5021 to 5.92595 pfu. The 18:26 maximum, 5.92679 pfu, is only 0.0143% higher. For each modeled peak, trace the uninterrupted samples within 0.1% of that maximum back to their first step. Flag a cell change at that step as well as one at the peak itself. This retrospective warning gives the same five flagged peaks out of six at widths of 0.05% and 0.5%. The nominal >100 MeV peak is the exception. The refined >100 MeV peak at 16:39:30, refined >30 MeV peak at 19:56 and both >10 MeV peaks at 23:48 coincide directly with changes. Only the observer comparison in §6 can quantify the bias.

### 2.3 An earlier front with the same coronal plasma

I linked the [AMPS front probe](bastille_moving_shock/front_sizing.cpp) to the pilot's archived libraries. I retained the three LASCO knots and arrival proxy at their absolute times and added two illustrative knots, 1.10 solar radii at 09:55 and 1.39 at 10:10:41. The latter pairs the catalog metric radio time minus 499 s with an inferred height (§3). Both sweeps use the same equatorial ray, analytic quadrupole and [isothermal open flux-tube wind](bastille_moving_shock/conditional.event#L21) normalized to 3.77 electrons cm⁻³ at 1 AU. In this hydrogen deck $n_e=n_p$. The trial tests interpolation and the assumed plasma only. It supplies no measured coronal trajectory.

| Trial UTC | Radius in solar radii | Front speed, km/s | Upstream inflow, km/s | Fast speed, km/s | Fast Mach |
|---|---:|---:|---:|---:|---:|
| 10:11 | 1.40 | 365 | 339 | 4,092 | 0.083 |
| 10:20 | 1.97 | 1,053 | 1,005 | 3,026 | 0.332 |
| 10:25 | 2.48 | 1,315 | 1,246 | 2,652 | 0.470 |
| 10:45 | 5.11 | 1,500 | 1,328 | 2,046 | 0.649 |
| 11:01 | 7.47 | 1,838 | 1,610 | 1,607 | 1.002 |

![Normal inflow and fast magnetosonic speed in the earlier front trial.](../../../test_output/srcSEP/bastille-coronal-onset-v6/speeds.png)

**Result.** Advancing the first height by 50 min 48 s advanced the first sampled fast shock by only about ten minutes. At one-minute cadence the trial goes subfast again at 11:10 and fast at 11:11. Prepending knots changes the derivative of the piecewise cubic Hermite interpolant (PCHIP) at the first LASCO point. The additional weak interval therefore cannot establish a real second shock. A launch-time edit alone leaves the critical speed high on this ray. The solver must preserve particles if acceleration stops and then resumes. [Original sweep](../../../test_output/srcSEP/bastille-coronal-onset-v6/original.csv) · [Extended sweep](../../../test_output/srcSEP/bastille-coronal-onset-v6/early.csv)

**The radio evidence tests this plasma independently.** [Gopalswamy et al. (2012), GLE 59, accepted manuscript p. 7](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=7) identify an IZMIRAN lane near 130 MHz just before 10:19 UTC as second-harmonic emission. For plasma frequency $f_{pe}=0.00898\sqrt{n_e/(\mathrm{cm}^{-3})}$ MHz, a 65 MHz fundamental requires $5.24\times10^7$ electrons cm⁻³. Interpreting 130 MHz as the fundamental instead would require $2.10\times10^8$ cm⁻³.

At 10:11 the sampled ray is near the inferred radio height. Its $3.93\times10^6$ cm⁻³ gives 17.8 MHz, or 35.6 MHz at the harmonic. The density shortfall is **13.3-fold** for the reported mode. Even the sampled base maximum of $2.15\times10^7$ cm⁻³ at 1.10 solar radii gives only 83.4 MHz at the harmonic. No solved shock exists at the radio epoch on this ray. The later solved jumps also fall short. This rules out this trial as the emitting patch under either interpretation. The connected patch can be elsewhere. The older 10:28 reception pick corresponds to 10:19:41 solar. At 10:19 and 10:20 the same subfast ray is at 1.88 and 1.97 solar radii, with densities of $7.83\times10^5$ and $6.32\times10^5$ cm⁻³. The predicted harmonics are only 15.9 and 14.3 MHz. This checks timing sensitivity on the same trajectory. The reported 130 MHz lane belongs to the earlier pick.

**Does raising density suffice?** For this plasma $u_1>v_A$ requires $B<u_1\sqrt{\mu_0m_p n_e}$ or $n_e>B^2/(\mu_0m_p u_1^2)$ in SI. At 10:11, $B=3.72$ G and the actual inflow is 339 km/s. The critical density is $5.73\times10^8$ cm⁻³. Holding the field fixed and substituting the harmonic density reduces $v_A$ from about 4,092 to 1,121 km/s, still above the simultaneous inflow. Even a favorable calculation using the largest sampled inflow in either sweep (1,639 km/s at 10:45:48 on the original front) gives a critical density of $2.45\times10^7$ cm⁻³ at that field. This last calculation combines different epochs and is a sensitivity only. Solve the actual fast condition with simultaneous field, composition, density, pressure and speed. Do not rescale the wind to make this ray emit.

## 3. Independent clocks and physical constraints

Track reception UTC, source epoch and elapsed SI seconds separately. For remote images use the source-to-spacecraft distance and exposure midpoint, retaining timing error. For radio, include frequency-dependent propagation and source-location ambiguity. Apply a light-time correction once to remote reception times. Retain local particle, plasma, neutron monitor and shock arrival tags at their detectors. No shift to align an intensity peak is admissible. All Gopalswamy page references use the 59-page CDAW accepted manuscript. The published article is [Gopalswamy et al. (2012), Space Science Reviews 171, 23–60, doi 10.1007/s11214-012-9890-4](https://doi.org/10.1007/s11214-012-9890-4).

| Evidence | Implication for the design |
|---|---|
| [NASA/ISTP event chronology](https://spdf.gsfc.nasa.gov/pub/documents/archived_websites/pwg.gsfc.nasa.gov/istp/events/2000july14.html) reports a GOES X-ray start at 10:03 UTC. | Initialize before the flare and save a background segment. X-ray emission alone gives no seed rate or shock formation time. |
| [Gopalswamy et al. (2012), pp. 5–7](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=5), [Table 1, GLE 59](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=57) | Edited NGDC metric onset **10:19** reception (about 10:10:41 solar), supported by the earlier edge of the IZMIRAN lane. Older compilations give **10:28** (about 10:19:41 solar). Keep that alternative separate. The DH onset and Earth GLE are both at 10:30. |
| [Gopalswamy et al., height assumptions, pp. 9–10](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=10) | Assume CME onset at the revised flare onset of 10:10 on the reception clock, from rest at 1.25 solar radii with constant acceleration 0.66 km/s². After 540 s the distance added is 0.138 solar radii, giving **1.39**. The **1.74** release height uses the inferred 10:27 on the same clock (about 10:18:41 solar), for 1 GeV protons over 1.2 AU. |
| [Reames (2009), Table 1 and Fig. 8](https://epact2.gsfc.nasa.gov/don/09GLE_ApJ.pdf#page=6) | Solar Geophysical Data via Reames gives **10:08:54 solar**, equivalent to about **10:17:12** reception with his 8.3 min correction. The fit yields 10:16:30 ± 1.8 min solar release and 1.71 ± 0.03 AU. The **2.6 ± 0.3** solar radii estimate assumes about 100 MHz at 1.5 solar radii, then adds the CME speed times the 7.6 min delay. Both studies infer heights indirectly. |
| [LASCO height file](https://cdaw.gsfc.nasa.gov/CME_list/UNIVERSAL/2000_07/yht/20000714.105407.w360h.v1674.p273s.yht), [input hash](BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md) and [Reames, p. 820](https://epact2.gsfc.nasa.gov/don/09GLE_ApJ.pdf#page=9) | Exclude the header extrapolations ONSET1 **10:24:36** and ONSET2 **10:28:16**. Both postdate the early radio evidence. Reames found the quadratic fit gave a nonphysical 0.4 solar radii at release. Retain the three projected halo leading edges at position angles 270.6–275.6° only. |

Keep all three metric picks. A common clock correction applies to the flare and radio observations within each trajectory. For example, the 10:28 pick follows Reames' inferred release after conversion. Record this conflict instead of pooling the picks. Particle-derived release times, heights and path lengths are checks after prediction. They cannot set the source or the field line.

**Causal scale.** For a proton of constant kinetic energy $T$, $v/c=\sqrt{T(T+2m_pc^2)}/(T+m_pc^2)$. Over 1 AU the ballistic times at 10, 30, 100, 300 and 1,000 MeV are about 57.4, 33.7, 19.4, 12.7 and 9.5 min. Even light needs about eight minutes from the original activation radius to 1 AU. The first modeled seeds at 11:10:45 cannot explain the increase recorded before 10:45 under any causal transport. At 100 MeV the archived geometry's approximate 1.052 AU remaining path at activation gives about 20.4 min at fixed energy. Faster particles also populate every lower integral threshold. Use disjoint channels for dispersion and integrate the actual evolving characteristic speeds for event timing. An effective path inferred from dispersion also contains transport effects.

**Time available at the Sun.** A start of shock activity near 10:09–10:11 and a solar release near 10:16:30 leave roughly 6–8 minutes for connection, acceleration and escape in that interpretation. As a feasibility calculation, a constant 100 MeV proton would need to depart by about 10:15:35 to traverse 1 AU by 10:35. A 1 GeV proton has until about 10:25:30. Neither estimate inverts the integral GOES channel. Test the entire accelerated distribution against energy-resolved measurements.

## 4. Build the moving front from coronal evidence

### 4.1 Inputs and ownership

Use a new versioned event package. Leave the historical height file, [pilot design](bastille_moving_shock/pilot_design_v1_review3.json), [continuation design](bastille_moving_shock/post_passage_pilot_v1.json) and receipts unchanged. Extend [the existing event preparation](../../test/event_2000_07_14/prepare_event.py) with a separate coronal input manifest. Store original bytes outside Git, with origin, product version, access date, checksum, native coordinates, units, calibration state, quality and gap masks. Keep particle outputs inaccessible to the front fitter.

| Required physical input | Acquisition and use | Remaining uncertainty |
|---|---|---|
| Eruption and shock motion from 09:00 through LASCO overlap | Recover SOHO/EIT and LASCO C2/C3 image times, pointing, plate scale and calibrated differences. Use ground metric radio spectra and Wind/WAVES DH lanes with documented frequency/time response. Track bands at multiple position angles. | EUV wave, piston and shock identifications may differ. Missing exposures stay blank. No constant backward continuation from 5.21 solar radii. |
| Coronal field and density | Audit the local WSO CR1965 candidate against original calibration, polarity, map convention, time of central meridian and orientation. Compare a contemporaneous SOHO/MDI map. Constrain density independently with supported coronal brightness inversions, composition and a compatible outflow model. | Neither the trial quadrupole nor an L1 normalization of 9.86 nT and 3.77 cm⁻³ defines the eruption-time coronal Alfvén speed. Record synoptic-map use of future rotations or days. |
| Solar wind, line and front outside the corona | Restore spacecraft ephemerides, upstream pressure, field, speed, density and uncertainty. Use the ACE, SOHO and Wind ramp brackets, independent front normals and the NEAR timing analysis for the continuation. | Retain the historical sphere and 1 AU clock as a control. A local shock speed, a transit average and the speed of an intersection are different. |
| Pre-existing and injected populations | Obtain at least 13 July through the eruption for upstream plasma, prior disturbances, quiet and suprathermal ion spectra and directional coverage. Extend earlier if the background experiment has memory. Keep GOES and L1 data products separate. | A measured 1 AU spectrum does not determine the coronal distribution. Report event excess separately when the total background is unknown. |
| Scattering, detector and connection support | Bound coronal turbulence, field expansion, wave direction and seed scattering from non-comparison evidence. Retrieve detector responses, pointing, flag definitions, saturation and geomagnetic transmission information. | Near-Earth wave measurements alone cannot fix scattering below the source surface. Inadequate coverage makes a conditional pilot or an unavailable comparison. |

**Independent model context.** [Török et al. (2018)](https://arxiv.org/abs/1801.05903) simulated the eruption with thermodynamic MHD. [Young et al. (2021)](https://arxiv.org/abs/2012.09078) coupled a Bastille Day coronal solution to particle transport and modeled acceleration out to 20 solar radii. I checked [the archive metadata](https://zenodo.org/records/4321563). It lists eight EPREM observer-stream NetCDF files totaling 14.43 GB plus plots. These are simulation products. Inspect variable names, time mapping and path coverage before proposing their use as an independent model comparison. Availability of the full time-dependent MHD volume and shock normals remains unconfirmed. No large archive was downloaded.

### 4.2 Infer the geometry before predicting SEP intensities

1. Work in heliocentric inertial (HCI) coordinates. Save every time-dependent rotation from detector and image frames. Identify the eruption axis from the images and source region. Fit a finite expanding leading cap with apex distance, direction and width as the first model. Use the existing finite self-similar expansion (SSE) surface and intersection machinery where its assumptions hold. Retain a Sun-centered sphere as the historical control. A finite cap with a tabulated coronal history and the v1.3 open-tube wind requires a new supported provider configuration. The current v1.3 history accepts a sphere.
2. **Test frequency support first.** For each radio epoch and mode, compare the observed frequency interval with $h f_{pe}$ on each candidate fast patch, $h=1,2$. Test both upstream and physically compressed density from the local jump. Require overlap within independently documented frequency, timing, imaging and plasma uncertainty for a proposed emitter. Reject incompatible emitter assignments. Missing lane identification or coverage leaves that inference unresolved. A viable emitter establishes no connection to Earth. Verify the spectrum, calibration and error bounds before formal admission. Then fit the projected limbs and radio drift. Separate shock standoff from any fitted ejecta edge. An independent density or height constraint is essential.
3. Fit motion with positive speed during expansion and continuous velocity at the coronagraph and heliospheric joins. Bracket derivatives using a monotone cubic and a nonnegative velocity history integrated to the same height constraints. Select smoothness by held-out **image** prediction and its time resolution. Check implied accelerations and leave-one-exposure-out stability. A change in interpolation that creates or erases a fast interval enters the timing uncertainty. Keep the common later solution exactly fixed in the source-isolation pair (§7).
4. For a moving surface $F(\mathbf x,t)=0$ positive upstream, compute $\hat n=\nabla F/|\nabla F|$ and $V_n=-F_t/|\nabla F|$. Intersect each material line with its leading patch. Find and refine roots in time and arclength, including grazing, multiple roots and changes of magnetic connection. Use the fluid sweeping speed $u_1=V_n-\mathbf U_1\cdot\hat n$ locally. Intersection speed along a nearly tangent line can be much larger. It never substitutes for $u_1$.
5. Reconstruct $\mathbf B,\rho,\mathbf U,P$ on that patch. With $c_s^2=\gamma P/\rho$, $v_A^2=B^2/(\mu_0\rho)$ and $v_{An}^2=B_n^2/(\mu_0\rho)$, use the fast characteristic
   $$c_f^2=\tfrac12\left[c_s^2+v_A^2+\sqrt{(c_s^2+v_A^2)^2-4c_s^2v_{An}^2}\right].$$
   A forward shock requires $u_1>c_f$ and a valid compressive, entropy-increasing Rankine–Hugoniot jump on the fast branch. Check $v_{An,2}<u_2<c_{f,2}$ for a regular oblique shock. Distinguish an unresolved branch from a physically subfast sample. Use a jointly consistent plasma history when varying field or density. Recomputing only the injection time or capping the fast speed would hide the physical question.
6. Reuse the [v1.3 open-corona solution](../../../src/models/sep_corona_swcme/shock_front/README.md#schema-v13-heliocentric-sphere-over-a-pfssparker-ambient-with-an-open-tube-wind) and [2013 case](../../test/event_2013_04_11/README.md) for the first reduced background. Treat the potential-field source-surface (PFSS) model as a prescribed upstream approximation. Test whether it reproduces the non-particle front, radio and plasma constraints on any open patch. If an evolving streamer, reconnection, early ejecta or changing open flux controls the result, use time-dependent MHD snapshots with the same front and material data contract. Reconstruct the jump or resolve it in the flow, with exactly one owner of compression.
7. Trace the line through the observer at the reference epoch and advect material vertices. Cover the observer's motion with an independently selected bundle of neighboring field lines as needed. Track the current observer-to-line distance and varying shock intersection. A crossing of radius 1 AU on a single line is a virtual detector. Allow injection on a physically shocked line even when that line misses the observer. Admit a direct spacecraft contribution only while a causal path exists. Report a robust absence of connection separately from missing topology. No cross-field particle displacement in srcSEP.

**Plasma model cross-check.** Reconstruct the fast-speed profile independently from mass density, vector field, species pressure and normal. Check continuity of magnetic flux and mass flux along each stationary open upstream tube. At low heights include helium when supported, compare the species temperatures used in the jump with those implied by the wind solution and flag unsupported combinations. Compare the radio drift predicted by the front and local density against frequencies withheld from fitting. Keep alternative density/emission branches separate.

**Admission decision.** Save a surface map and time series of fast, subfast, unresolved and observer-connected patches, signed polarity, $B_n$, Mach number, compression, $u_1$, expansion and observer arclength. Determine the earliest *possible* arrival using the fastest supported causal characteristic over those paths. If every independently allowed front is too late, report the causal conflict before running a large campaign. If the range straddles the required times, publish the range. No model variant may be selected because it gives the closest GOES curve.

## 5. Changes required in AMPS

### 5.1 Separate the event clock from front activation

Use one event descriptor with UTC epochs for background start, valid front intervals, last front input, passage constraints, reporting edges and final stop. Resolve epochs to elapsed SI seconds once. For the proposed 09:00 origin the original first knot, historical 1 AU proxy and final stop become **6,348, 106,620 and 279,420 s**. These are replay assertions. An event-derived passage is predicted at each spacecraft and recorded separately. Preserve the old time origin in the legacy case.

| Location | Specific change and failure to catch |
|---|---|
| [Provider configuration](../../../src/models/sep_corona_swcme/shock_front/configuration.cpp) and [front evaluation](../../../src/models/sep_corona_swcme/shock_front/provider.cpp) | Support a background interval that predates the first surface. Publish typed states for no front, outside cap, nonforward, subfast, valid fast and unresolved. A missing reconstruction inside required coverage is an error or an unavailable interval. Never create a static shock to fill a gap. |
| [Pilot stepping](bastille_moving_shock/tube_pilot.cpp#L184) and [front state](bastille_moving_shock/tube_pilot.cpp#L618) | Separate the existence of a particle inventory from activation. Handle nonforward motion in the early trial explicitly. Pre-passage subfast records currently carry zeros for some downstream operands. They cannot transport an existing population. Supply valid smooth-flow states across loss of compression or stop the affected history. |
| [Launcher](bastille_moving_shock/run_tube_pilot.py#L24), [continuation](bastille_moving_shock/run_beyond_1au.py), [restart](bastille_moving_shock/run_beyond_segments.py) and [hourly reader](bastille_moving_shock/compare_hourly_spectra.py#L46) | Replace fixed offsets including 852 and 4,452 s, the assumed first full hour and the fixed 100,272 s cut with descriptor-derived UTC edges. Permit pre-passage restart. Store partial fluence, actual coverage and last accepted epoch. Write zero event excess during supported empty intervals, and missing values during unsupported intervals. |

For each step bracket all changes of the sign of $u_1-c_f$, surface support, intersection identity and connectivity. Use derivative or interval bounds to exclude missed interior roots. Subdivide ambiguous intervals even if both endpoint classifications agree. Split at each physical transition, coefficient knot, exposure boundary and checkpoint. Start with 5 s background updates during 09:45–12:00, 15 s through 18:00 and 60 s thereafter. Subcycle according to local focusing, scattering, motion and accelerator scales. Refine all cadences separately. The background's actual observing cadence limits the precision of physical inference.

### 5.2 Follow an open tube through the source surface

The existing numerical driver cannot run the proposed event by editing the time and height arrays alone.

- [The metric builder](bastille_moving_shock/tube_pilot.cpp#L765) requires every ambient query to lie in the Parker exterior. [The volume calculation](bastille_moving_shock/tube_pilot.cpp#L717) assumes radial magnetic flux with a quadratic area law. The new model needs the actual field geometry below $2.5R_\odot$. Use [the field-line replay](bastille_moving_shock/line_geometry.cpp) and the shared tracing, advection and intersection routines. Supply the same immutable snapshot to all particle, wave and source operators on an accepted step.
- [DownExtent](bastille_moving_shock/tube_pilot.cpp#L688) initially places the inner edge at half the shock radius. Below $2.2R_\odot$ this enters the excluded interior. Even above that radius the downstream mesh can enter the unsupported PFSS region. Construct the domain from the independently supported solar boundary and downstream history. Grow the shocked volume from newly swept plasma. Resolve the young sheath/contact and its moving fluxes. Do not fill a half-radius tube with the current jump state. For comparison, the old extended mesh only clears the Parker-only check everywhere once its shock exceeds about five solar radii.
- On a material tube carrying flux $\Phi$, use $A_\perp=\Phi/|\mathbf B|$ and $V_i=\int_i A_\perp\,ds$. Integrate arc length and volume on the curved line. Evolve the actual moving-face flux. For a unit material segment the smooth divergence is $D\ln V/Dt$ at fixed material labels. Account separately for any grid motion relative to the plasma. Verify the geometric conservation law with a spatially uniform solution. Split integrals at the front and source surface. A coordinate join cannot create particle work, a new source, or a loss of fluence.
- At the supported solar end, count precipitating particles and energy. Resolve focusing and magnetic mirroring in the kinetic run. Declare every incoming population independently. Compare open and returning boundaries at the last physically supported downstream extent using [the existing boundary tests](../../PARTICLE_SCATTERING.md). Keep the 1 AU detector internal. Check 3 and 3.5 AU outer caps, account for outward escape and allow scattered particles to revisit the detector.

### 5.3 Evolve acceleration and release continuously

Keep the [shared shock transport solver](../../../src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h) as the deterministic reference. For the engineering control inject 0.10 MeV protons at a fraction $\eta=10^{-6}$ of the swept protons at each admissible shock crossing of the tube,

$$
A_{\rm sh}=\Phi/|\mathbf B_1\cdot\hat n|,\qquad
\dot N_{\rm seed}=\eta n_{p1}u_1 A_{\rm sh}.
$$

Resolve finite patch area near grazing incidence or report unsupported geometry. Seed thermal and independently supplied suprathermal populations only once. Tag earlier-event particles separately. The finite cap limits injection to the swept tube area. Do not spread apex acceleration around a sphere. A legacy escaped flux fraction cannot normalize the seed supply. Keep the same trial efficiency in all comparisons. Do not fit it to the rise or use it to correct the time profile.

In a local coordinate directed from upstream into downstream use $y=\ln(p/p_{\rm ref})$, $g=4\pi p^3 f$ for isotropic phase density, and the smooth-flow Parker equation in conservative form. For each moving cell advance the number per unit $y$ according to

$$
\frac{d}{dt}\int_i A_\perp g\,ds =
J_{i-1/2}-J_{i+1/2}
-\partial_y\int_i A_\perp\dot y g\,ds+S_i,
$$

$$
J=A_\perp[(U_s-v_{\rm face})g-\kappa_s\partial_s g],\quad
\dot y=-\nabla\cdot\mathbf U/3 .
$$

Here $U_s-v_{\rm face}$ is the relative along-line velocity in the chosen coordinates. At the moving jump add the upward momentum current $A_{\rm sh}(u_1-u_2)g_{\rm sh}/3$ once. Exclude this discontinuity from the smooth term. Return inward-moving particles to the accelerator, retain downstream storage, and record shock work, adiabatic losses, precipitation and exits. Compare collisional loss times with residence times at the coronal densities for the seed and low-energy bins. Include supported Coulomb losses and their energy sink where significant, or withhold the affected inference.

Use the local projected diffusivity $\kappa_n=\kappa_\parallel\cos^2\theta_{Bn}+\kappa_\perp\sin^2\theta_{Bn}$ only in the supported acceleration closure. The [planar benchmark](https://doi.org/10.1088/0034-4885/46/8/002) has a mean acceleration time per unit log momentum

$$
\tau_{\ln p}=\frac{3}{u_1-u_2}\left(\frac{\kappa_{n1}}{u_1}+\frac{\kappa_{n2}}{u_2}\right).
$$

Compare this scale with the changing field, shock age and connection interval. Solve the transient distribution and both signed currents. A mean time supplies neither a hard energy ceiling nor the first arrival. The cohort diagnostics must distinguish particles that crossed a threshold at the shock, escaped into the outer tube, cooled, returned or reached a spacecraft.

**Scattering.** Carry forward the exact historical control with Bohm $pv/(3e|B|)$ and the $10^8$ m layer plus $10^8$ m transition to the prescribed exterior mean free path. At $1.4R_\odot$ their combined width is about 21% of radius. Require a local curvature, focusing-length and physical support check. For the coronal case derive $D_{\mu\mu}$, its pitch coverage, wave direction and radial dependence from an independently constrained background and record the uncertainty. Recover $\lambda_\parallel=(3v/8)\int_{-1}^1(1-\mu^2)^2/D_{\mu\mu}\,d\mu$ and $\kappa_\parallel=v\lambda_\parallel/3$ where the diffusion approximation applies. Assess scattering-center drift near the Alfvénic limit with a measured or bracketed wave imbalance. Use the same wave frame for compression, advection and energy accounting. The post-passage resonant prescription starts on 15 July. It cannot supply the missing coronal spectrum. Missing evidence leaves a conditional scattering study.

### 5.4 Resolve the prompt particles kinetically

Near the historical activation, $3u_1/v$ at 0.10 MeV is about 0.97. The early trial even exceeds unity during its first fast interval. Track this ratio, $3u_1/(v|\cos\theta_{Bn}|)$, pitch anisotropy, gyroradius, mean free path relative to the focusing and distribution-gradient lengths, and normal diffusion length relative to front curvature. Report source-weighted exposure to unsupported regimes. A diffusive seed population in these conditions is a sensitivity calculation.

Use the existing [focused pitch-angle mover](../../focused_transport_dmumu.cpp) on the same time-dependent line, with [the mean-free-path mover](../../focused_transport_mfp.cpp) as an independent algorithmic comparison for matched scattering. Between scattering events the parallel streaming term relative to the plasma is $v\mu$ and the static-field focusing contribution is $-v(1-\mu^2)\partial_s\ln|B|/2$. Retain the full supported flow-gradient and momentum terms. Test collision-free flight and mirroring before the measured scattering case. Use finite-speed propagation and the appropriate plasma-to-observer frame transformation for prompt arrival limits.

**Outstanding interface.** The grid and native particle movers need a conservative two-way transfer. Use the existing [handoff plan](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md) with separated outward and inward first-passage surfaces. A scalar Parker density does not specify an outgoing angular distribution. Verify the half-range flux and returning current against a resolved pitch-angle solution. Where diffusion fails at injection or across the jump, retain pitch dependence through the accelerator with a verified kinetic crossing law or independently supplied injection kernel. Check field compression, transmission/reflection, scattering-frame changes and shock work against an independent kinetic reference. Prohibit an isotropic redraw at each encounter. No simultaneous grid and kinetic charge for the same shock work. A Parker-only pilot can diagnose integrated acceleration while prompt timing remains unqualified.

## 6. Comparison that separates causes

- **Time series.** Save the entire 09:00–18:00 rise at one-minute or finer model cadence. Integrate over each native detector exposure once its start, center or end convention is established. Show actual archive tags separately. Preserve gaps, upper limits and partially covered bins. Continue hourly spectra through the end of the event. Include time before first injection, mark genuine zero separately from missing support and report values below any plotting range.
- **Observer operator.** Retain the old sampler. Test exposure-integrated conservative reconstruction on the moving grid against a detector fixed inside a refined region. Split at face and shock crossings. Check constant, linear and discontinuous profiles. Vary the exterior mesh independently using 56, 113 and 227 cells with identical end faces. Verify that the detector crosses different interior faces. The current integer refinement option needs extension. Even tripling preserves $47/56=141/168$. Recompute both maxima and crossings, then compare against a common fixed threshold to isolate the two errors. No smoothing.
- **Measurements.** Show absolute integral >10, >30 and >100 MeV intensities, disjoint 10–30, 30–100 and high-energy bands and available native differential channels. Derive differences of integral measurements only when responses and covariance permit. Fold the pitch-dependent intensity through instrument response, angular view and transmission. Compare GOES-8 and GOES-10 separately. Use qualified ACE/SIS, SOHO and Wind records only at their own valid times. Admit HEPAD and neutron-monitor data quantitatively only with appropriate responses and upper-energy support. Their timing can provide independent context. Keep the 0.01 MeV–12 GeV model grid and test both momentum tails.
- **Time attribution.** Record the first accepted shock, first connected shock, upward threshold rates, signed escape and return, and observer fluence by birth time, birth radius and first outward transfer. Start with tags for pre-event particles, fresh births below 2.5 solar radii, from 2.5 to 5.21, from 5.21 to the old activation, later pre-passage births and post-passage births. Use time as the deciding index if radius is nonmonotonic. Store reacceleration work on each tag. Verify sums against the untagged solution. Plot a birth-time versus detection-time map and first-passage distributions.
- **Interpretation.** An early fast shock elsewhere with late connection points to geometry. A connected shock with late high-energy production points to acceleration or seed supply. Early production with late net outward current points to confinement. Early escape with delayed focused arrivals points to the transport path or scattering. A failure of all qualified shock histories motivates a separate flare-associated or earlier-eruption component with independently constrained timing, angular support and energy budget. Never add a fitted copy of an observed residual. [Published multiple-source hypothesis for this event](https://arxiv.org/abs/astro-ph/0601353)
- **Metrics.** Publish absolute levels, rise times, time-integrated fluence, peak time and hardness alongside the full profiles. For each band report the first crossings of 1%, 10% and 50% of the 14 July peak on common valid exposures, with timestamp brackets. Also show fixed instrument detection thresholds where independently supportable. A background already above threshold, an unresolved tail, missing peak coverage or a gap spanning a crossing gives a censored time. Report a simultaneous uncertainty range over detector calibration, time tags, numerical refinement and background choices. Preserve the existing late-time D2/D3 contracts. A timing improvement cannot establish agreement in amplitude.

## 7. Implementation order, verification and runs

The labels below are proposed work packages. Assign permanent test IDs through the SEP registry. Use the existing [orchestrator](../../../tools/sep_test_orchestrator.py) for bounded tests and the [long runner](../../../utility/nightly/runners.long.json) for full histories. Keep each prior test's meaning, including 2013 geometry, front, particle, restart and scattering regressions.

| Order | Work and evidence needed to advance |
|---|---|
| 1. Clock, measurements and provenance | Exercise pre-event support, non-hour origins, exact UTC cuts, a partial bin, changed restart epoch, duplicate records, missing tags, and an intentionally double-applied light time. Recover the legacy timestamps and all 75 complete hourly means on the historical clock. Reject altered assets before comparison. |
| 2. Front and connectivity | Reproduce known sphere and finite-cap motion, observer intersections, a rotating line, two roots inside a step and fast–subfast–fast episodes. Test wrong-branch and invalid-jump rejection. Independently check Mach, compression and jump residuals to the inherited $10^{-8}$ limits and swept rate to $10^{-10}$ relative. Check harmonic inversion, compression only on a solved patch and rejection of a misplaced emitter. Verify root convergence to 1 km and 1 s on manufactured trajectories. Separate those numerical targets from image uncertainty. |
| 3. Coronal tube and boundary | Verify constant-state moving volumes, expanding parcel $p\propto V^{-1/3}$, thermal losses, conservative remap, PFSS/Parker continuity and shock work once. Test that a subfast interval retains the population with zero new shock work and seeds. Include a below-surface negative control. Recover the steady planar benchmark and the independent transient distribution. |
| 4. Observers and transport | Check relativistic ballistic timing and focusing, return current and kinetic interface, known detector responses, moving-face sampling, and restart before, during and after formation. Run one and four ranks with shared keys and inject a one-rank failure before publication. Reject stale state and duplicate transfer. |
| 5. Early pilot | Run the paired histories below through 18:00. Refine time, line and shock spacing, momentum, pitch, sampling, caps and response quadrature separately and then jointly. Report resource use per physical phase and any unresolved band before full extension. |
| 6. Full event | Continue each eligible state through the last epoch. Compare the pre-passage, sheath, cloud and later contributions under their separate connection masks. Only after qualification add Track A and the resolved and integrated Track B live/passive pairs on identical eligible inputs. |

**Numerical release conditions.** Retain the [existing source and transport gates](../../PARTICLE_SCATTERING.md). Require number and energy balance within $10^{-8}$ relative for the deterministic pilot, the stricter inherited native ledger bound, and the 1% test-particle incident-power screen both per interval and cumulatively. Include shock storage and downstream energy. Keep the simultaneous ±1% handoff and supported boundary checks, and 5%-of-peak Parker versus focused adequacy check. For the proposed five-minute timing products additionally require that the combined numerical uncertainty in a resolved tenth-peak crossing fit within one five-minute bin and the observer reconstruction error within 1% of the fine-grid band peak. Establish these by paired refinement and independent observer fixtures. A Parker timing claim requires the focused crossing to agree within one bin as well. Resolve stochastic differences with paired whole-history keys and a simultaneous 95% interval over all deciding bands and cuts. Size replicates on disjoint pilot keys before comparison. Record unresolved precision explicitly.

**Minimum physical comparison.** After the input and geometry checks, use two transport treatments (conservative Parker and focused) for each row below. These six logical histories share a single reconstructed background, line bundle and detector model. Each pair uses the same shock work law appropriate to its transport approximation. The historical December calculation and the two front-only sweeps remain separate controls.

| History | What changes | What it isolates |
|---|---|---|
| Full early history | Start at 09:00 with independently supported pre-existing particles, then permit new seeds and shock work from the first valid local shock. | Proposed nominal prediction |
| Late seed control | Same early dynamics and inherited particles, suppress **new** seeds only until 11:10:45.322 UTC. Keep all permitted compression. | Contribution from early seed births, including later reacceleration |
| Late accelerator control | Same as late seed control, additionally suppress shock momentum gain until that time. Preserve smooth work and transport. | Effect of early shock work on pre-existing particles. This artificial control carries no event interpretation. |

**When the controls carry no information.** If no contributing tube experienced seed injection or shock work before 11:10:45.322, all three histories coincide within each transport treatment. Record both contrasts as uninformative. This includes a later first connected shock if earlier disconnected populations cannot reach the observer later. Check stored populations and changing connections explicitly. The controls isolate early births and early work on inherited particles. Use the shock and connection times, cohort tags, transfer currents and Parker/focused pair to distinguish formation, connection, acceleration and transport.

If the pre-existing population is unsupported, repeat the comparison conditionally with empty event inventory and publish event excess alone. The two late controls then coincide for linear transport with no other source. Verify this identity once and avoid counting it as separate evidence. For supported histories check earlier starts at 06:00 and 00:00 with consistent prehistory. Extend further or leave the background unresolved if memory persists. The arbitrary suppression time in these controls is inherited from the historical code. It has no role in selecting the primary.

Run predeclared variants for magnetic map and density uncertainty, front interpolation and projection, seed energy (0.1, 0.3 and 1 MeV), shock scattering and wave drift, downstream return, and upstream scattering support. Use the existing ratio 1 and 0.1 accelerator projection controls where physically supported. Preserve independent field and plasma constraints. On the primary profile evaluate the legacy observer alongside the improved one. Report each change and interactions separately. Do not replace the primary with the best-fitting variant.

**Cost and outputs.** The original single-process nominal job took 172 s under seven-way concurrency. Its timing excludes the proposed coronal, angular and native handoff work. Measure setup, the first 30 min around shock formation, a period of high acceleration and a later propagation segment on one and four MPI ranks. Save wall time, peak resident memory, particle counts and effective independent samples. Size the full campaign by summing the measured cost per physical phase times its duration and replicate count. Save the committed source identity or source snapshot, executable, full inputs, random keys, immutable epochs, output hashes, restart ancestry, ledgers and timing with each run. Publish the three-panel onset audit, height and Mach maps, shock and detector spectra, signed currents and cohort maps with the complete event comparison.

**Decision rules.** PASS applies to a specified verification criterion that was evaluated and met. FAIL records a missed criterion, including an evaluated interval too wide to certify the numerical limit. ERROR covers build, runtime or input integrity failures. SKIP covers missing physical support, observations or required capability. Preserve a physically valid late or absent shock as a scientific result. A new independent validation requires unseen observations, verified response and a frozen prediction.

## 8. Reproduce the investigation

**Obtain the reviewed files.** The [v3 review PDF](../../../test_output/srcSEP/bastille-coronal-onset-v6/Bastille-coronal-onset-proposal-v3.pdf) embeds this Markdown proposal, inspect_coronal_onset.py, diagnostic.json and a Git patch. The [v2 PDF](../../../test_output/srcSEP/bastille-coronal-onset-v5/Bastille-coronal-onset-proposal-v2.pdf) carries its corresponding four files. The base commit below predates the script. In a clean copy at that commit, place the v3 PDF in the AMPS root and use Poppler to extract the attachments. Applying the patch installs the proposal, script and README update. Verify the first two byte for byte. Skip installation if this revision is already present.

~~~sh
bundle=$(mktemp -d)
pdfdetach -saveall -o "$bundle" Bastille-coronal-onset-proposal-v3.pdf
git apply --check "$bundle/Bastille-coronal-onset-v3.patch"
git apply "$bundle/Bastille-coronal-onset-v3.patch"
p=srcSEP/validation/physics
cmp "$bundle/inspect_coronal_onset.py" "$p/bastille_moving_shock/inspect_coronal_onset.py"
cmp "$bundle/BASTILLE_CORONAL_ONSET_PROPOSAL.md" "$p/BASTILLE_CORONAL_ONSET_PROPOSAL.md"
~~~

**Replay separately.** The PDF includes the diagnostic results for inspection. Recomputing them requires the original local pilot histories, static libraries and observation archive. From the AMPS root, use a fresh output path.

~~~sh
d=srcSEP/validation/physics/bastille_moving_shock
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-onset.XXXXXXXX")
MPLCONFIGDIR="$out/mpl" /usr/bin/python3 -B "$d/inspect_coronal_onset.py" "$out/audit"
~~~

The script checks the pinned inputs and histories, compiles the front probe and writes two CSV sweeps, the trial deck, build log, receipt and three figures. It injects no particles. Compare receipt values excluding wall time. A fresh [pilot build](../../LOG.md#bastille-day-active-shock-and-post-passage-scattering) needs a distinct record because the original hashes include timing and library bytes.

| Evidence | Identity |
|---|---|
| Pilot implementation and base checkout for the audit | 5fb21cd92dd68b61ddae0360dcb569099b2ebbbc and 66433137b57328619a24c44728076248d7e29284 |
| [Observation manifest](../../../test_output/srcSEP/bastille-48h.dkZytiN0/observations/admitted/SHA256SUMS) | 4b7f1a74dffbaa66318b5af675cd53b3533dcdbfcb5203dba3ac96219925d2a3 |
| [Nominal history](../../../test_output/srcSEP/bastille-post-passage-pilot-v1/full/resonant-parker/history.csv) | 092f35c5949551c7a38cfbe71cb4028bb636c58c6c2a5f7fe4568d34e4d4d588 |
| [Refined history](../../../test_output/srcSEP/bastille-post-passage-pilot-v1/refined-sheath/resonant-parker-refined/history.csv) | 275e0edb4b12f87f687a0b53e544c5ddfacf2cadfd71731b9137b28293a6b72e |
| [Hourly comparison](../../../test_output/srcSEP/bastille-post-passage-pilot-v1/figures/comparison.csv) | c4e64c4c33cde5a9e6a551b7b48bd556f5b8d2af51c82429f0daab8f2f7a4303 |
| [Earlier geometry replay at 1,500 s](../../../test_output/srcSEP/bastille-moving-shock.Xw7KHhq2/line-mpi4-retry.csv) | 18ae0bf7cf3e4636220b38a7ae7da7c18aa447390405b0e41dc1adbb8ce16489 |
| [New sizing script](bastille_moving_shock/inspect_coronal_onset.py) | be75a736c3dbd4e7554e378446be8941bab42cd05aa0a611752bc24cb15bc4b1 |

## 9. Requested review decisions

1. Is a finite-cap reconstruction with open PFSS wind sufficient for an initial conditional run, and what independent observation would require the time-dependent MHD alternative?
2. Can the non-particle data constrain the fast speed and connected portion of the front early enough to support a prompt shock test? Which epochs remain unresolved?
3. What independent coronal seed, scattering and downstream constraints support the kinetic injection and return model? Where should only event excess be reported?
4. Do the full, late-seed and late-accelerator controls separate the proposed mechanisms, and do the exposure and numerical checks suffice before extending to the late turbulence comparison?
