# Scientific proposal for the 31 August 2022 Solar Orbiter SEP–wave comparison

**Revised design, 2026-12-03.** Carry this event forward on a **measured
non-Parker single tube** with independently constrained magnetic geometry.
Use the nominal Parker spiral as a geometry diagnostic. A strict Parker
validation verdict belongs to a different event. This study compares the
production-intended four-spectrum model and the legacy wave-number-resolved
two-wave model upstream of the shock, primarily against their matched
frozen-wave controls. The near-shock wave score is `SKIP` pending instrument qualification.
Normal and burst MAG both cover the final 30 min. All 115,201 burst vectors
carry the unremoved-spacecraft-interference bit. The same bit covers the shock ramp and downstream
source-fit window. Their mean-field use has its own qualification gate.
**Event admission is currently `SKIP`.** The ambient, both jump and downstream
source windows have zero PAS records in the modes recommended for either
proton moments or energy flux. This gates every plasma-derived deck input,
including mass density, flow, thermal limits, Doppler bands, tube advection,
shock geometry, source mapping and the ambient ion control. The plasma
numbers below are exploratory. The [PAS disposition and fallback](#pas-mode-disposition-and-fallback)
specify which observations can still be reported independently.
The particle family measures outward-view intensity, its inner/outer contrast
and the low/high-energy intensity ratio versus shock distance. Pitch
spreading remains a conditional secondary diagnostic. The
native coupled capability and the other science gates are pending. The code
inventory is at AMPS `270ba92c4242b020b1ed0f0792d2ebbc6410ad42`.

### Observational blockers and affected rows

| Open decision or input | Who can resolve it | Evidence already available | What a favorable disposition reopens |
| --- | --- | --- | --- |
| PAS `Info=0` in V02 moments and differential energy flux | SWA/PAS team, separately for each product | Zero guide-admitted records in the ambient, both jump and source windows. The screen archives six mode transitions and the gaps to their flanks. | Qualified moments can supply proton flow, temperature and density for the shock, tube, Doppler and thermal calculations. Qualified energy flux can reopen the low-energy ion contamination check for wave row 1. |
| MAG `0x20` interference | MAG team and the event analyst applying its guidance | All 115,201 final-half-hour burst vectors carry the bit. Interference also covers the ramp and downstream source-fit window. | Mean-vector offsets and steps enter the shock fit and HT source for **both** model predictions. Spectral contamination separately gates power in flagged segments, particularly the final half hour. Good earlier segments still need the continuum, resolution and plasma checks. |
| RPW L2 saturation in the V03 L3 density fallback | RPW/BIAS team | L2 mask 30 on 701/720 ambient, 720/720 outer and 720/720 inner records. L3 bit 0 is clear on every nonfill record in these windows. | A documented retrieval method and uncertainty can reopen electron density and its jump. Inferring ion mass density, Alfvén speed and resonant scales still depends on composition and field quality. This ruling is needed if the RPW fallback is used. |
| Missing ecliptic EPT/HET-1 calibration | EPD team or calibration archive | The download manifest records HTTP 401 for the event's exact response parent. Both ecliptic EPT pointings pass the six-view geometry check. | The exact calibration or a documented equivalent can reopen Sun/anti-Sun response folding for particle row 2. Qualified SIS and out-of-ecliptic EPT views can be considered independently. |
| Along-tube geometry and focusing | Event geometry analyst with an independently justified range of profiles or an MHD provider | The screen measures local field rotation. Single-spacecraft MAG does not determine the spatial derivative. | Both primary predictions require a connected tube. Accept a bounded focusing sensitivity if all affected observables fit the geometry budget across the justified range. Otherwise seek stronger spatial constraints. |
| Composition and electron temperature | SWA composition and EAS product teams or independent qualified products | The package contains no HIS abundance product. EAS distributions carry flag 1 with no grade definition in the CDF. | Composition enters mass density, Alfvén speed and branch mapping. A qualified electron temperature or independently bounded range enters thermal-domain admission for both models. |

Request the PAS and MAG dispositions in parallel, giving priority to plasma
moments and MAG mean vectors on both sides of the shock. The escaping proton
distribution drives the modeled wave excess as well as the particle row.
Earlier good MAG segments can supply observational diagnostics while this
source dependency is open. Include the separate PAS flux and MAG spectrum
questions in the same inquiry round. Prepare RPW, composition, EAS and EPD
requests in parallel where their products are needed.
An affirmative ruling reopens only the named use. The observation operator,
source identification and native coupled-model gates still apply.
[Screening receipt](/data/vtenishe/self-exited-turbulence/083122-SO/derived/GEOMETRY_SCREEN.json) ·
[Data manifest](/data/vtenishe/self-exited-turbulence/083122-SO/DATA_MANIFEST.json)

## Why this event

The supplied *Solar Energetic Particle Dynamics In the Heliosphere* proposal
uses the Bastille Day shock as its Figure 1 example. Its central testable
prediction is that proton streaming amplifies resonant Alfvénic fluctuations
and changes energy-dependent proton transport ahead of the same shock. Figure 1
pairs energetic-proton phase-space density with magnetic power. Sections 6.1–6.2
explain the particle–wave feedback and the ambient and excess wave components.
Sections 8–9 repeat the calculation with common inputs and compare the
ambient-only and self-excited cases using particle and wave diagnostics. The
local proposal `~/LWS.pdf` has SHA-256
`a18788b2a44fe0fac6782d392ec0a97495d42958d4f60c61f0243754cc21691e`.
[Figure 1 source, Bamert et al.](https://doi.org/10.1086/381962)

The portable Task 3 test is the effect of locally generated waves on the
upstream proton distribution. Testing the 3D shock-injection enhancement
factor requires additional shock states and a qualified acceleration and seed
population model. The one-line case measures upstream propagation with a
constrained shock source.

Select the **31 August 2022 interplanetary shock at Solar Orbiter**. The
associated eruption is dated 30 August. The SERPENTINE entry gives a crossing
anchor of **21:44:20 UTC at 0.75 AU**, an RTN shock normal of approximately
`(0.80, −0.52, −0.29)`, a speed of 1100 km/s and upstream obliquity of 22°.
The Dimmock et al. survey gives 21:44:28 UTC, 1186 km/s and 36°.
Treat those as differences between shock analyses. The event reduction must
reconstruct the normal and its speed in a declared frame. Ding et al. give a
rounded spacecraft distance of 0.76 AU in §3.1 and label the eruption by
30 August in the figures and Table 1. Use the spacecraft ephemeris in the
deck. [SERPENTINE shock catalog](https://data.serpentine-h2020.eu/catalogs/shock-sc25/SHK-2022083121/) ·
[Dimmock et al., Table A.1](https://www.utupub.fi/bitstream/handle/10024/190029/aa47006-23.pdf?sequence=1) ·
[Ding et al., §3.1 and Table 1](https://arxiv.org/html/2311.08346)

Ding et al. report in §3.1 and Figure 5 that selected total-field PSD ratios
relative to their −2 to 0 h upstream reference reach about 0.1 after roughly
two hours. That is a two-hour-scale contrast. Their resonance markers use the full wind speed and an approximate
pitch mapping. These figures motivate the event and provide context for the
published EUHFORIA+iPATH comparison. The fitted upstream escape scale in
that modeling is a published comparator with its own inputs. Our amplitude
and spectral shape must be computed with the independent masks and Doppler
projection below. Trotta et al. show an
upstream rise in ion channels up to about 1 MeV superposed on an already
enhanced energetic population. This gives the experiment a measurable wave
contrast, an energy-dependent particle response and measured plasma context
at the same spacecraft. These results motivate event selection. The comparison
below recomputes magnetic spectra and instrument response from calibrated data.
[Ding et al., Figs. 3 and 5](https://arxiv.org/html/2311.08346) ·
[Trotta et al., Fig. 7 and §4.3](https://discovery.ucl.ac.uk/id/eprint/10205888/1/Trotta_2025_ApJS_277_2.pdf#page=10)

| Alternative | Role |
| --- | --- |
| SOHO and ACE, 15 July 2000 | SOHO/CELIAS/HSTOF measured protons and ACE/MAG measured the field in the proposal's Figure 1 example. Bamert et al. report enhancement above 0.25 mHz in the plasma frame within 0.11 AU upstream, reaching nearly two orders of magnitude near the upper end of their resonant interval. Retain this as a historical comparison. [Bamert et al., §2](https://doi.org/10.1086/381962) |
| STEREO-A, 10 November 2012 | First backup to screen if PAS cannot supply the required inputs. Its instruments are independent of PAS and SOLPACS provides a published comparison. Recheck sector crossings, Parker alignment, shock-normal uncertainty, source identifiability and simultaneous proton/wave coverage before admitting a single tube. [Afanasiev et al.](https://arxiv.org/abs/2310.00993) |
| Solar Orbiter, 5 September 2022 | A stress case for longer precursors and cross-over profiles. Its V02 moments exhibit the same PAS mode issue. [Ding et al.](https://arxiv.org/html/2311.08346) |

## Observational admission and split

### Downloaded-data geometry screen

The exploratory screen uses the 31 August MAG one-minute product, PAS ground
moments and SIS's heliocentric ancillary position. It compares each
good/excellent MAG vector with the nominal constant-wind Parker tangent for
the block, signed by the dominant radial polarity. It uses AMPS's adopted
Carrington sidereal rate and heliocentric PAS radial velocity. At six measured
PAS epochs, rotating `V_SRF` with flown SPICE attitude reproduced
`V_RTN − V_SOLO_RTN` to within 0.00014 km/s in vector norm. Independently,
the rotated inertial ephemeris velocity reproduced `V_SOLO_RTN` to within
0.000012 km/s. The maximum speed-magnitude residual across all 21,144 native
triplets was 0.000061 km/s. Thus `V_RTN` is heliocentric on RTN axes and
`V_SRF` is spacecraft-relative. Subtract the spacecraft velocity once for
the Doppler operator. The latest two-hour block is shown up to the catalog epoch for
this preliminary check. The ramp exclusions for scoring remain to be set.

| UTC offset | Good/excellent MAG records | Median Parker separation | Median `B_N` | Positive `B_R` | PAS `V_RTN,R` | Proton `T_p` | Proton `β_p` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| −8 h to −6 h | 119/120 | 45.5° | −1.94 nT | 15.1% | 559 km/s | 28.9 eV | 0.67 |
| −6 h to −4 h | 119/120 | 35.6° | −2.03 nT | 2.5% | 575 km/s | 33.0 eV | 0.54 |
| −4 h to −2 h | 90/120 | 25.7° | −0.24 nT | 0% | 552 km/s | 27.4 eV | 0.47 |
| −2 h to crossing | 54/120 | 51.5° | +10.42 nT | 0% | 514 km/s | 14.1 eV | 0.24 |

Here `β_p = 2 μ₀ n_p k_B T_p / |B|²` is evaluated from block medians with
protons alone. The combination of a large field rotation and changing plasma
rules out the proposed stationary Parker comparison across these blocks.
The nearest-to-Parker block is the outer block. Restricting the comparison to
it would remove the inner wave signal. Use the full change in measured
direction, wind and thermal conditions in the geometry and Doppler budget of
the non-Parker case. The corresponding within-block spectral baseline is
needed because an absolute inner/outer change can also reflect the plasma
transition.
[Reproducible screen](screen_solar_orbiter_20220831.py) ·
[MAG metadata](https://cdaweb.gsfc.nasa.gov/misc/NotesS.html) ·
[PAS guide](https://swa-pas-data-user-guide.readthedocs.io/en/latest/products.html)

The high-rate MAG file contains 57,601 normal-mode records in the final two
hours. Of these 26,772 are flagged good or excellent. SIS at native 30 s has
240/240 such flags for telescope A and 238/240 for B in the same interval.
At nominal 8 Hz, splitting records at flags below 3 or a time gap above
1.5 sample intervals gives maximum usable runs of 85.3 min in the ambient
pilot block, 90.0 min in the outer block and 48.0 min in the inner block.
The two contiguous inner good/excellent runs lasting at least a minute extend
from −85.8 to −37.8 and −37.8 to −30.0 min, lasting 48.0 and 7.8 min.
The catalog lists a 30 min wave foreshock (0.01–1 Hz) and a 120 min ion
foreshock. The final half hour has 14,400 finite normal vectors, 14,399 at
flag 2 and one at flag 3. All 115,201 burst vectors there are finite, at
nominal 64 Hz and range code 3, with flag 2 and bit `0x20` (spacecraft
interference detected and unremoved). Every normal vector in the −120 to
−90 min and 0 to +30 min windows is also flag 2. From 19:40 to 22:00
the burst epoch axis has 537,606 records without a cadence break, but only
520,005 finite vectors. Preserve the nonfinite gaps. The catalogued
foreshock has measured magnetic data and currently lacks a qualified wave
spectrum.

**Blind MAG qualification for spectra and mean vectors.** The first long run of unremoved spacecraft interference (`0x20`)
extends from 19:14:18 to 20:18:33 UTC. The second begins at 21:13:37.150 (burst) or
21:14:20.228 (normal) and persists through the last records of the day.
Both modes also have short flagged interruptions around 21:06:32.
The common good-data comparison ends at 21:13:37.150 (−30.71 min). Use
the intersection of the actual finite, synchronized, good samples, splitting
at the interruptions. In the broader −85.8 to −30 min window, all records
in both modes carry `0x80` (another instrument's interference removed).
Tone removal (`0x08`) occurs on 72.3% of normal records and 30.6% of burst
records. Save the joint bit masks, range and field component for each
comparison. Neither mode supplies an unprocessed baseline.

The sustained burst/normal flag transition difference is 43.08 s. This
directional comparison at the transition contains only 4.3 cycles at 0.1 Hz.
Under the ten-cycle criterion it cannot qualify frequencies below about
0.23 Hz, even before taper/leakage checks. The normal flag starts about
0.23 s after the nominal catalog start of the 30-min foreshock. The catalog
duration is a rounded survey measure. Determine how the flag was assigned.
If strong natural fluctuations can activate it, selection on flag alone may
suppress the very precursor being tested. Estimate that selection uncertainty
independently or retain `SKIP`; do not infer an interference cause from the
timing coincidence.

Use separately budgeted qualifications for the following quantities.

- **Mean vectors and jump.** Independently bound per-component DC offsets,
  scale and range steps on both sides of the ramp and in each half of the
  downstream fit. In the ±1 min ramp all 960 normal and 7,680 burst records
  carry `0x20`. In [+2,+12) min the counts are 4,800/4,800 and 38,400/38,400.
  Test the upstream/downstream vector difference and rotations against matched
  timing and response, retaining common-mode systematic uncertainty from
  MAG calibration, sensor comparisons or team guidance. Propagate the bound
  through the normal, θ_Bn, intersection speed, HT residual, pitch mapping
  and transmitted source. If that budget cannot be met, mark the shock
  fit, the HT source and source-dependent particle and joint verdicts
  `SKIP`. Independent instrument rates may still be reported.
- **Spectra and polarization.** Align normal and burst using the documented
  timing and decimation response. Compare component offsets, range steps,
  residual lines, and the difference spectrum stratified by `0x08`,
  `0x80`, `0x20` and range. Test for cleaning notches and leakage across
  0.001–0.30 Hz using documented transfer functions, independent calibration
  and the cross-mode residual where its time support permits. Keep the
  held-out resonant science PSD sealed. Common-mode cleaning and interference
  require independent bounds even when mode differences are small. Freeze
  simultaneous upper bounds on noise, offset and taper leakage from instrument
  uncertainty and the allocated score error. Disposition separately covers
  DC vectors, band power and signed helicity.

**Question for the MAG team (pending).** Are calibrated mean vectors usable
on both sides of the ramp and over 21:46:20–21:56:20 UTC, with what bounds
on offsets and range steps? Separately, what triggered `0x20` on this
date, including the upstream-to-sheath interval? Can the detector respond
to natural wave power? Which instrument signals and tones were removed under
`0x80` and `0x08`, and with what transfer functions, timing, and residual
offset/noise limits in each mode? What bounds or replacement
products apply to transverse power and polarization over 0.001–0.30 Hz?
Archive the guidance and its validity range before admitting affected rows.
[MAG instrument team contact](https://profiles.imperial.ac.uk/t.horbury) ·
[Event-day science archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/MAG/L2/2022/08/31/)

The selected as-flown
SPICE subset returned a heliocentric radius of `0.749193 AU` at the adopted
crossing and provided the spacecraft-to-RTN attitude transform at all six
probed epochs from 13:44:20 UTC on 31 August through 04:44:20 UTC on 1 September.
The probes establish usable geometry at those times. Gap and attitude checks
must use every scored accumulation's time support.

### PAS mode disposition and fallback

The PAS guide selects `Info=1,2,3` for both
ground moments and one-dimensional differential energy flux. For each V02 CDF
the accepted/total counts are 0/1,800 ambient, 27/1,704 outer and 28/1,570
inner. The [−9,−1) and [+1,+9) min jump windows each have 0/120, and the
source window has 0/150. All excluded records in these windows carry
`Info=0` (Ground). The velocity-frame identity still tests a coordinate
conversion. The tabulated plasma medians, frequencies and shock velocities
use finite native moments as **exploratory sizing**. A scored replay requires
guide-admitted, time-matched exposures or documented product-specific PAS
team guidance supporting mode 0 and its uncertainty here. The current shock
fit and ambient-to-event ion comparison independently lack that qualification.
These counts apply only the mode filter. Subsequent product quality,
sweep and exposure checks can reduce them further.
[PAS product guide, text accompanying Tables 5.2 and 5.3](https://swa-pas-data-user-guide.readthedocs.io/en/latest/products.html)

**Mode-transition evidence.** Each event-day V02 file contains 21,009
Ground and 135 Normal records. Both modes have a median within-mode spacing
of 4.000 s and a 0.500 s acquisition half-interval. Six Normal groups
intersect 31 August. The screen joins adjacent-day moments across midnight
and compares each complete group with the 15 nearest consecutive Ground
records on either side. For each quantity it reports both flanks and
`100 × (median(Normal)/median(pooled Ground) − 1)`. Speed is the norm
of the Sun-frame velocity of each record. No interpolation enters this test.

| Normal group near (UTC) | Last Ground to first Normal (s) | Last Normal to next Ground (s) | Speed change | Density change | Temperature change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 00:00 | 16 | 24 | −1.56% | +3.74% | −7.93% |
| 06:00 | 16 | 24 | −3.19% | −10.16% | +2.89% |
| 12:07 | 448 | 16 | −3.05% | −0.70% | +2.03% |
| 18:00 | 16 | 24 | −1.12% | +2.92% | −5.51% |
| 19:59 | 1,256 | 24 | −4.25% | +5.52% | −29.54% |
| 24:00 | 16 | 24 | −0.73% | +2.94% | −0.64% |

The regular cadence shows that Ground records dominate the telemetry for
these dates. The transitions themselves span 16–1,256 s. Intrinsic plasma
variability, sweep coverage and mode-dependent processing can all contribute
to these differences. At 19:59, the temperature medians are 25.12 eV in the
preceding Ground flank, 11.47 eV in Normal and 10.46 eV in the following
Ground flank. Even the sign of the temperature comparison depends on which
flank is used. Use the offsets to investigate provenance. They cannot
serve as mode corrections, estimates of instrument error or grounds to pool
the two classes.

**Cross-date check.** A direct histogram of the native `Info` variable and
the median timestamp spacing of consecutive Ground records give the following
results. The three additional daily ground-moment CDFs were examined as
review evidence outside the event package. These four dates establish recurrence
across releases. They do not establish a mission-wide rule or an energy-flux
disposition on the additional dates.

| Ground-moment date / release | Ground | Normal | Snapshot | Within-Ground median spacing | CDF SHA-256 |
| --- | ---: | ---: | ---: | ---: | --- |
| 2021-11-03 V03 | 21,470 | 17 | 0 | 4.000 s | `cf475d3c274e182063815855d8fad259688135fbfea5a0541fac482735659d69` |
| 2022-08-31 V02 | 21,009 | 135 | 0 | 4.000 s | `fab6dc0d7402cb1eafb4c4b47e49a9597d64b817852bb4072b989727f4ee8c96` |
| 2022-09-05 V02 | 20,982 | 158 | 30 | 4.000 s | `69fb13ae2695c74d8ec77ca8924f2064feb6b0d9d0759e72a679c69830d743ed` |
| 2023-06-01 V02 | 21,340 | 96 | 0 | 4.000 s | `a34811257f65d18ea12dd6d8ccf64ed27b3e3aaac46fb1bffe1eefc49cf1ce36` |

Trotta et al. identify 4 s PAS ground moments as their plasma input. Our
event-day jump windows contain only Ground records. This supports asking the
catalog authors for the exact file revision, masks, averaging epochs and
estimator behind their 1100 km/s and upstream density. The published cadence
alone cannot identify those records. [Trotta et al., data and methods](https://ntrs.nasa.gov/api/citations/20250001601/downloads/Trotta_2025_ApJS_277_2.pdf)

**Question for the PAS team (pending).** Does the 2020 guide's mode rule
apply to post-2020 V02 and V03 products, and what does `Info=0 Ground`
encode in `grnd-mom` and `eflux` for the named releases? Which
quantities and energy sweeps, in which intervals, are science-grade, with
what quality masks and systematic uncertainties? The guide describes a
moments validity flag. Which V02 metadata implement that rule in these files?
What changes in acquisition, telemetry or ground processing at the six Normal
groups could account for the differences above, including the long pre-group
gap at 19:59? Archive a dated, attributable answer or official correction,
with product version, epoch coverage, field-specific disposition and error
bounds, before changing any mask. Approval for moments and approval for
differential energy flux are separate decisions.

**Fallback fixed before scoring.** If the team cannot qualify Ground records,
retain the guide's mask. The receipt counts RPW and both EAS heads' quality
flags in each window. RPW is **available, not qualified**. In the V03
10 s density CDF, receiver `QUALITY_BITMASK` takes the value 8 on 257/720
ambient records and 16 on 88/720 inner records. The CDF gives no bit-specific
meaning for these receiver codes. Its separate `L2_QUALITY_BITMASK` defines
bits 1–4 as saturation of V2, V3, V12 and V13. The exact value 30 sets all
four. Nine ambient records carry fill and ten carry L2 mask zero. The
remaining 701 ambient records and every outer, inner, jump (48/48 on each
side) and source record (60/60) carry L2 mask 30. In these windows,
`L3_QUALITY_BITMASK` bit 0, the bad-density flag, is clear on all nonfill
records. The receipt preserves all three raw mask histograms and records
fill separately when interpreting bits.

**Question for the RPW/BIAS team (pending).** Which probe potentials and
retrieval were used for these V03 density records when the L2 mask was 30?
Given that the 10 s L3 bad-density bit is clear, which intervals are usable
for absolute electron density and for the upstream/downstream density jump,
and with what systematic uncertainty and treatment of receiver masks 8 and
16? The instrument manual describes both probe-1 and combined-probe
spacecraft-potential estimates. V1 saturation is clear in mask 30. Neither
that bit pattern nor the 10 s density scatter identifies the retrieval or
bounds its bias here. Archive the dated, product-specific answer or applicable
release documentation before using density in the deck.
[RPW BIAS Data User Manual, §§3.1, 4.1–4.2](https://rpw-lira.obspm.fr/roc/data/pub/solo/rpw/docs/rpw_data_user_manuals/RPW-SYS-MEB-BIA-NTT-00089-IRF_Iss01_Rev01_%28BIAS_Data_User_Manual%29.pdf)

| Independent input | What can be retained after its own quality checks | What still gates the event |
| --- | --- | --- |
| RPW L3 10 s electron density (**available, not qualified**), scatter and spacecraft potential | A density profile and jump may be usable once the saturation ruling supplies an uncertainty for each. To infer proton density and mass density require independent composition bounds. For protons and alphas, quasi-neutrality gives `n_p = n_e − 2n_α` and `ρ_i = m_p n_p + m_α n_α`. Propagate potential calibration, cadence and composition through `d_i,p = √[m_p/(μ₀ e² n_p)]` and `v_A = B/√(μ₀ρ_i)`. | RPW supplies neither proton bulk velocity nor proton temperature. The Alfvén-speed calculation also needs a qualified field. [RPW density product](https://spase-metadata.org/CNES/NumericalData/CDPP-AMDA/Solar_Orbiter/RPW/solo-rpw-density10s.html) |
| SWA/EAS1 and EAS2 nominal 3D electron distributions | Candidate electron velocity and temperature after head alignment, angular/energy coverage, spacecraft-potential correction, frame transformation and quality review. In the study windows the CDFs report `QUALITY_FLAG=1` and `QUALITY_BITMASK=0`. The flag note reads “none” and supplies no grade definition. The bitmask note says “Details not finalized yet.” Require a documented interpretation and a velocity uncertainty for each component. | Electron flow alone cannot determine ion bulk flow. In SI units `j = e(Σ Z_i n_i U_i − n_e U_e)`. Substitution into the Doppler term, tube speed or HT boost needs independent bounds on current, composition and ion differential streaming on **each** side of the shock. A quiet-wind match cannot certify the ramp. [EAS bulk-moment study](https://doi.org/10.1051/0004-6361/202140875) |
| MAG, SPICE and calibrated EPD apertures | Subject to their own flags, retain field geometry, spacecraft-frequency MAG power, and directional particle intensity in instrument coordinates. These are descriptive observations. | Neither a model-attributed resonant excess nor source-conditioned particle agreement is scored from these alone. |

Neither electron product supplies `T_p` for proton beta and the thermal
gyroradius, or the low-energy ion flux needed to test the upper sideband.
Without independently qualified substitutes covering the fixed windows and
their uncertainties, the measured-tube model comparison stays **`SKIP`** for
both arms. A positive ruling for one PAS product can reopen only the rows
that use its qualified quantities.

### Independent checks for upstream structures

HELIO4CAST ICMECAT marks this spacecraft's ICME arrival at 21:45 UTC and
magnetic-obstacle start at 04:52 UTC on 1 September. It does not identify a
separate overlapping upstream ejecta at Solar Orbiter in the final two
hours. HELIO4CAST SIRCAT v1.0 covers January 2007–July 2018 at Wind,
STEREO-A/B and MAVEN. Allen et al.'s published initial catalog covers the
first five PSP orbits with STEREO-A, ACE and Wind. Neither catalog covers
Solar Orbiter in 2022. The event's stream-interface status remains open. Check compression, total pressure,
density, entropy, speed, strahl/polarity and catalog associations on both
sides of the rotation before assigning an ICME, HCS or stream-interface
interpretation. Trotta's structure flag denotes visually identified pre-existing structure
within a window around the shock (8 min or 2 h). It supplies no timestamp
for an individual feature. Treat the catalog upstream field, density, β and
lagged δB/B, and the 13.9° and 667 km/s estimates using those averages, as
potentially structure-dependent. Apply the same concern to the two fixed
halves of the downstream source-fit window.
[Trotta et al., structure classification](https://ntrs.nasa.gov/api/citations/20250001601/downloads/Trotta_2025_ApJS_277_2.pdf#page=8) ·
[HELIO4CAST ICMECAT](https://helioforecast.space/icmecat) ·
[HELIO4CAST SIRCAT](https://helioforecast.space/sircat) ·
[Allen et al., initial catalog coverage](https://www.aanda.org/10.1051/0004-6361/202039833/pdf#page=2) ·
[SERPENTINE shock catalog](https://data.serpentine-h2020.eu/catalogs/shock-sc25/SHK-2022083121/)

An exploratory minimum-variance analysis of the good/excellent native MAG
vectors gives intermediate-to-minimum eigenvalue ratios 1.69, 4.13 and 2.01
for −90 to −60 min, −60 to −30 min and the full final two hours respectively.
The first two minimum axes differ by about 26°. The full-window mean field
has `B_N ≈ +9.62 nT`. Rotation is present. The window dependence, modest
eigenvalue separation and quality gaps prevent a unique boundary normal or
classification from this analysis. In the case reduction, repeat MVA across
windows bracketing any independently identified candidates. Use gap-aware
covariance, eigenvalue ratios and block uncertainty before claiming a stable
normal. [Reproducible geometry and rotation screen](screen_solar_orbiter_20220831.py)

### Candidate inputs and comparison windows

Use the downloaded products below. Finish the quality-bit, exposure, frame
and response checks before freezing scored masks and bands.

| Source | Event-day product and use |
| --- | --- |
| MAG RTN | `solo_L2_mag-rtn-normal_20220831_V02.cdf` and `solo_L2_mag-rtn-burst_20220831_V02.cdf` for the spectral tensor, shock ramp, field direction and cross-mode quality comparison. `solo_L2_mag-rtn-normal-1-minute_20220831_V02.cdf` provides a mean-field cross-check. [NASA MAG archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/MAG/L2/2022/08/31/) |
| SWA/PAS, SWA/EAS and RPW | Candidate proton moments and ion spectra await the PAS disposition. RPW density and EAS distributions constrain electron quantities under the fallback above. Require independent composition, velocity and temperature evidence for any ion quantity carried into the deck. [NASA SWA archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/SWA/L2/2022/08/31/) · [ESA SWA products](https://esdcdoi.esac.esa.int/doi/html/data/heliophysics/SolarOrbiter/SWA.html) |
| Alpha abundance and electron temperature | Seek a calibrated `n_α/n_p` with coverage and uncertainty in each required window. The event-day SWA index lists HIS V03 rates and pulse-height data. Those files are outside the package and require response, exposure and proton normalization. Ask PAS about its fitted proton/alpha moments as another candidate. At fixed `n_p`, an illustrative `n_α/n_p=0.04` increases ion mass density by 16% and lowers `v_A` by 7.15%. At fixed RPW `n_e`, quasi-neutrality instead gives a density factor `1.16/1.08` and a 3.51% Alfvén-speed decrease. Use a measured abundance or a documented interval that covers the event. Apply an analogous quality and uncertainty requirement to `T_e` before the thermal-domain calculation. [SWA archive for 31 August](https://umbra.nascom.nasa.gov/solar_orbiter/science/SWA/L2/2022/08/31/) · [PAS team fitted-moments processing](https://solarorbiter.irap.omp.eu/software/page=PAS_L3_CDF&print) |
| EPD/SIS | Both A and B `rates-medium` files for proton composition, energy bins and directional intensity. The index lists `V02` for 31 August. Use the approved SIS energy boundaries, geometry and quality metadata. Test channels around 0.267–1.03 MeV first. Use 4.325 MeV as context and evaluate it separately before any later scoring. [NASA EPD archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/EPD/L2/2022/08/31/) · [EPD product description](https://espada.uah.es/epd/docs/SO-EPD-PO-TN-0038_iss1_rev2_DPDD.pdf) |
| EPD/EPT | The index lists Sun, anti-Sun, North and South rates. These constrain directional differences where ion species contamination, energy response and pitch coverage permit it. Process SIS and EPT in their own native energy and look responses. [NASA EPD archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/EPD/L2/2022/08/31/) · [Kartavykh et al., Fig. B.3](https://www.utupub.fi/server/api/core/bitstreams/60252d7e-df7a-4704-8caa-08147becf746/content#page=20) |
| Geometry | Use reconstructed Solar Orbiter trajectory, attitude and instrument frame kernels. Document spacecraft clock conversion and coverage. [ESA Solar Orbiter SPICE archive](https://spiftp.esac.esa.int/data/SPICE/SOLAR-ORBITER/) |

These are disjoint search intervals relative to the catalog anchor. Freeze
the final extraction in advance using quality, geometry and spectral
precision, with the same cuts in all arms. Use full, contiguous, good-time
segments and derive candidate distance bins through the independent shock
solution. For each resonant and reference band choose a segment length that
resolves the band and its edges after the taper response. Estimate effective
spectral degrees of freedom, including overlap, then require the frozen
shape-contrast precision. Omit a band or sub-block that has insufficient
resolution or degrees of freedom. Exclude all accumulations straddling the
independently measured shock ramp, synchronization guard or an identified
plasma interface. Record all masks and selection reasons before examining the
particle–wave fit.

| Role | Offset | Catalog-anchor UTC on 31 August |
| --- | --- | --- |
| Candidate ambient and pre-existing SEP input | `[−6 h, −4 h)` | `15:44:20–17:44:20` |
| Outer held-out search | `[−4 h, −2 h)` | `17:44:20–19:44:20` |
| Inner held-out search | `[−2 h, −guard)` | `19:44:20–(21:44:20 − guard)` |
| Fixed source-fit window | `[+2 min, +12 min)` | `21:46:20–21:56:20` |

1. Reconstruct local field directions, polarity, pressure and flow from the
   qualified samples and independently identify or bracket field structures.
   Test the measured-tube mapping, frozen spatial-gradient constraints,
   cross-tube variation and shock connectivity below. Propagate them into
   resonance-frequency and source-geometry uncertainty. Require measurable
   overlap of mapped, in-domain wave and proton observations.
2. Qualify the ambient spectrum and the pre-existing proton input separately.
   Require a clean earlier interval in the same sector, or a separately
   documented matched reservoir. Use the broader event context to check seed
   attribution. A high residual SEP flux is allowed as a measured seed.
   Determine whether it is approximately stationary over the event window or
   whether a measured time dependence is needed. Missing separability between
   a new external particle source and the shock foregoes a coupled verdict.
3. Screen wave amplitude before source or live-model scoring. The catalog
   lists `δB/B=0.419962` for its one-minute-lag upstream fluctuation metric.
   This is a warning for a weak-wave model. Measure the transverse rms within
   the admitted resonant bands and the wider participating slab power, with
   local `B_0`, uncertainty, and the detrending and compression diagnostics
   recorded. If the upper bound cannot certify the approved weak-wave limit,
   the affected block or band receives domain `SKIP`. Carry the same thermal
   and composition uncertainty to the approved `k d_i`, `k ρ_i` and
   `|ω|/Ω_i` limits. Check whether the upstream
   energetic-particle pressure gradient or observed bulk changes invalidate a
   prescribed smooth background. Estimate the budget with the available
   suprathermal and energetic coverage. Coherence and frequency coverage must
   support the proposed Alfvénic slab interpretation. Carry credible transverse
   non-slab power as diagnostic background or nuisance uncertainty.
4. Screen EPD live time, saturation, fill records, contamination, energy
   response and pitch coverage with the time-dependent MAG field and spacecraft
   attitude. Estimate continuous intervals and effective independent samples.
   Preserve gaps. A directional contrast requires effective pitch separation
   and valid exposures in both compared views. Require enough precision to
   test a predeclared minimum resonant-band contrast against the control.

If geometry, usable coverage, resonance-domain or source constraint cannot be
established, issue a typed case refusal or observational `SKIP` and retain
the screening record. Keep any separately admissible particle or spectral
diagnostics with their own verdicts. This is a retrospective benchmark chosen
because the effect has been published. The detailed measurements in the frozen
blocks are held out from model tuning. Independent event replication is a
separate test of generalization.

## One measured non-Parker tube and a prescribed moving shock source

Use `fte-dmumu` on an open line embedded in HCI coordinates, with `s`
increasing toward the upstream side and `t̂` its unit tangent. Anchor the
primary tube at the shock crossing. Fit an admissible ensemble of smooth
tube maps `X(a,t)` using qualified MAG/PAS vectors and one independently
constrained spatial reconstruction. In each map enforce `∂_s X=t̂`,
`B=b|B|` parallel or antiparallel to `t̂`, and `A|B|=Φ`. Carry direction,
field magnitude, plasma and geometry uncertainties into the solver. Estimate
spatial focusing `b·∇ ln|B|` and material rates from the reconstruction.
A single-point `d ln|B|/dt` mixes advection, evolving structure and transverse
motion. Use it as a spatial derivative only with an independently justified
stationary structure and known sampling velocity/projection. Constrain missing
gradients and off-track geometry with a documented shock-frame advection
model or external MHD profiles that reproduce the independent context. The
event's published EUHFORIA solution is a candidate sensitivity and source of
geometry constraints. A qualified reconstruction must match the local
field and plasma and supply the needed derivatives, without fitting wave or
SEP residuals. [Published EUHFORIA+iPATH case](https://doi.org/10.1051/0004-6361/202347506)

Run a controlled focusing sensitivity before requiring external MHD files.
On outward arclength use `g=∂_s ln|B|`. Start with zero, the local Parker
value, three times that value and its sign reversal. For a static constant
`g`, fixed speed and scattering off, the exact pitch is
`μ(t)=tanh[atanh μ(0)−vgt/2]`. For example, at 0.749193 AU with an
equatorial Parker tangent, 550 km/s wind and the screen's rotation rate,
`g_P=−1.3451×10⁻¹¹ m⁻¹`. Starting at `μ=0.6`, a 0.267 MeV proton after
one hour reaches 0.600, 0.699, 0.837 and 0.478 for those four constant
gradients. These are local orbit benchmarks. For a transport sensitivity
build smooth, positive `|B(s)|` profiles with matching flux-tube areas.
Run no-scattering and prescribed frozen waves first. Then vary the profile
jointly in each matched live/frozen pair and evaluate both predictions and
their difference at the detector. Shared inputs can leave a first-order
interaction because scattering changes the pitch distribution acted on by
focusing. The four trial gradients alone cannot establish the event's
physical envelope. Accept a broad nuisance range only if it has independent
physical support and its propagated spread, including nonmonotone interior
responses, fits the preallocated budget for every claimed observable.
Retain the connectivity and moving-shock checks even in that case.

The spacecraft samples neighboring tubes as the field pattern rotates. At
`0.749 AU`, nominal corotation alone corresponds to `Ω_sun r Δt ≈ 0.046 AU`
of azimuthal displacement in six hours. Subtract actual observer motion and
project normal to the adopted tube to get the relevant separation. The
single-tube interpretation requires neighboring tubes to be sufficiently
similar over this displacement. Run primary and staggered-anchor realizations
at the center of the outer and inner search blocks. Use the same
independent geometry and source constraints and include spread in shock
intersection, focusing, observer projection and results in the budget.
Each realization still evolves a single line. Refuse the one-line event
score if the differences exceed the allocated geometric allowance.

For the discarded strict Parker geometry and the numerical transport
control, the negligible source-radius approximation at latitude `λ` is

```
dφ/dr = −Ω_sun/U_r
ds/dr = sqrt[1 + (Ω_sun r cos λ/U_r)²]
B_T/B_R = −Ω_sun r cos λ/U_r
B_R r² = constant,    A(s,t)|B| = Φ,    ρ U_r r² = constant
v_A = |B| / sqrt(μ₀ ρ)
```

A finite source-radius convention can be used for that control after verifying
consistent geometry. Use the exact as-flown ephemeris in the observed case.
Freeze the frame and plasma clock conventions with the transport contract.
Use identical geometry, focusing and adiabatic work across model arms. Track the signed conversion
between native line pitch and field-aligned pitch using `b · t̂`, where
`b = B/|B|` and `t̂` points toward increasing `s`.

Start with a measured local shock plane moving in HCI with a normal oriented
upstream. Solve for its intersection with the adopted tube at every time.
Permit a reviewed curvature or time-varying speed sensitivity informed by
independent shock data. For a local constant normal `n̂`, the plane equation
and its line speed satisfy

```
n̂ · [x(s_sh,t) − x_sc(t_sh)] = ∫[t_sh,t] V_sh,n(t′) dt′
ds_sh/dt = [V_sh,n − n̂·∂_t x(s_sh,t)] / [n̂·∂_s x(s_sh,t)]
z_sc(t) = s_sc(t) − s_sh(t) > 0 upstream
```

The catalog 1100 km/s gives a *scale* of about 0.053 AU in two hours in the
spacecraft-frame normal direction. Trotta et al. report the catalog’s mass
flux speed in the spacecraft frame. Add `V_sc·n̂` to express it in HCI and
use native PAS `V_RTN` directly for heliocentric plasma velocity.
The catalog 1100 km/s maps to approximately 1073 km/s with `V_sc·n̂ ≈ −27
km/s`. The independent survey-window mass-flux replay spans 1142–1221 km/s
in the heliocentric frame. Use UTC as the primary time
coordinate. Publish `z_sc(t)` with its speed, normal and geometry spread.
As a cross-check, the tabulated normal and upstream field give an acute
angle of **13.9°**, while the same normal and nominal outer Parker tangent
give **17.1°**. A survey-only replay on downloaded MAG/PAS, with symmetric
2, 4 and 8 min windows excluding one minute on each side of the catalog
epoch, gives **20.8°–32.4°** across mixed-mode 3 and magnetic coplanarity.
These use survey-quality MAG around the ramp and leave the catalog's 22°
and Dimmock's 36° as source-reported values. For scoring re-estimate the
normal and mass-flux speed with qualified, predeclared upstream/downstream
averaging windows. Include window/method spread and time correlation in the
normal/speed uncertainty. Reject a grazing or multiple intersection if it
makes the one-line experiment underdetermined.
[Catalog estimators and velocity frame, Trotta et al. §3.2](https://discovery.ucl.ac.uk/id/eprint/10205888/1/Trotta_2025_ApJS_277_2.pdf#page=4)

### Source fit and independent history prior

Fit the H⁺ spectrum in the fixed downstream interval `[+2,+12) min` in
instrument space, using SIS calibration, ephemeris, live time and pitch
response. The preliminary archive check gives 20/20 good/excellent
30 s records in each SIS view, all with the 4% iris flag (`0x40`). Apply
that mode's calibration and check exposure and the supported H bins. The
nominal finite-band downstream family is a gyrotropic
phase-space density `f_d(p_d,μ_d)=F_* (p_d/p_*)^(−q) L(μ_d;κ_d)`, with a
fixed reference momentum `p_*` inside the fitted band and normalized
`L=exp(κ_d μ_d)/(∫_−1^1 exp(κ_d x) dx)`. Fit `F_*`, `q` and any identifiable
angular contrast with an instrument likelihood. Use positivity and
directional exposure bounds for poorly measured parameters. Fit the same family independently in [+2,+7) and [+7,+12) min
with the response of each view. Require the simultaneous uncertainty in
the difference in inferred spectrum and pitch shape, including any drift,
to fit the preallocated source error budget. An unresolved contrast or a
structure crossing this interval leaves the source-dependent score `SKIP`.
Keep the original window and report the two fits. No AMPS arm or held-out upstream wave or
proton sample enters the fit. State supported energy edges. If outside-band
particles materially drive the scored band, require independent source
constraints for them before scoring.

Require the mean-vector qualification above before reconstructing the plasma velocities, fields and normal speed on both sides
using a common heliocentric frame. Map the downstream fit to the upstream
incoming characteristics through a local de Hoffmann–Teller (HT) frame.
For a planar, subluminal, ideal-MHD jump and non-grazing `n̂·b_u`, its
heliocentric velocity satisfies

```text
V_HT = U_u + b_u (V_sh,n − n̂·U_u)/(n̂·b_u)
n̂·V_HT = V_sh,n       (U_i − V_HT) × B_i ≈ 0,   i = u,d .
```

Check the tangential electric-field residual on both sides against measured
uncertainties. The component added to the upstream flow is the signed
along-field intersection speed. Transform each orbit from downstream plasma
to HT and upstream plasma using vector momenta, then fold its gyrophase
and the moving-boundary crossing condition into the instrument/flux operator.
An isotropic downstream fit in its plasma frame can be anisotropic in HT.
Use the fitted angular distribution when identifiable. Use the isotropic
member only where the downstream views and their uncertainty admit it.

For the primary **conditional source proxy**, take unit phase-space
transmission and unit angular reweighting on allowed, transmitted orbits.
Specifically `f_in,u = f_d(p_d,μ_d) h(t)` along each mapped orbit, by
Liouville transport in the assumed stationary collisionless crossing.
For the nominal adiabatic and zero-potential mapping conserve total energy
in HT and `p_⊥²/B`. Choose the parallel momentum root that exits upstream.
Exclude inaccessible/reflected roots and impose the moving boundary's
outgoing flux condition. Unit transmission is a model choice. The frame
choice alone does not establish adiabatic motion or a negligible potential.
Bound cross-shock potential (conserve `E_HT + qΦ`), nonadiabatic
transmission and residual angular selection independently. Name the sensitivity
multipliers `T_esc(p,μ)` and `H_esc(p,μ)`, freeze their allowed departures
from unity before scoring and propagate them jointly with jump and source
uncertainty. Check incident and transmitted normal number and energy fluxes.
If the jump does not admit HT, the transmitted population cannot be bounded,
or the source budget fails, keep the source-dependent row `SKIP`.
[HT-frame cross-shock potential, Schwartz et al.](https://doi.org/10.1029/2021JA029295)

Propose the bounded history sensitivity `h(t)=[r_sh(t)/r_sh(t_sh)]^(−a)` with
`0≤a≤2`, normalized at crossing. This spans constant supply per unit area
through a radial-dilution proxy. It is a proposed scenario envelope, not a
measured shock acceleration law. Test its adequacy against independent shock
and earlier SEP context before freezing it. If a more general history is
plausible, propagate the wider independently justified range. If the
source cannot be bounded tightly enough to resolve the feedback increment,
keep the source-dependent verdict `SKIP`. Use identical nuisance draws in
all arms. In the nominal family, `a` is energy-independent. For the
illustrative radial trajectory 0.664–0.749 AU over four hours, `h(−4 h)`
at `a=2` is 1.272 times its crossing value. This is a boundary-source
variation. Arrival delays and transport determine the resulting intensity
contrast. Vary the common history across its full proposed range and bound
any energy-dependent source evolution using independent evidence.
For a specified gyrotropic `f`, the boundary number flux per
`dp dμ` is `2π A p² f max(ds/dt − ds_sh/dt,0)` in a consistent frame and
clock. Track returning particles as outgoing flux at the boundary.

Seed the initial and incoming outer-boundary particle population and the wave
reservoir with the independent ambient/seed data. Use the actual protons'
prehistory and source uncertainty to size the start time. Extend the tube and
refine the start time until the observer profiles are insensitive to those
choices within the frozen bound. Use characteristic inflow and explicit
outflow accounts for waves at both boundaries. The shock intersection speed
relative to the plasma along the outward tube is
`V_rel,s=(V_sh,n−U·n̂)/(n̂·t̂)` in a common frame. The nominal Parker tangent gives
678 km/s. The published measured field gives 667 km/s using the same
catalog normal and outer-block wind. Both exceed the proton-only
`v_A≈106 km/s`. Both upstream wave characteristics then run into the shock
in its intersection frame, so no shock-side wave input is required there.
Using each block's own wind and median field with the same catalog normal
and speed gives the geometry spread below. The first row retains the
published upstream field and outer-block wind used in the original replay.

| Field and wind used | Acute θ_Bn | `n̂·t̂` | Relative intersection speed |
| --- | ---: | ---: | ---: |
| Catalog field, outer wind | 13.9° | 0.971 | 667 km/s |
| Outer field and wind | 20.8° | 0.935 | 693 km/s |
| Inner field and wind | 32.9° | 0.840 | 819 km/s |

Carry this sensitivity into the HT boost and source uncertainty.
These sizing values use the catalog shock solution. Recompute signs, including their uncertainties, on
each realization of the measured tube over the full interval. If any incoming
characteristic requires shock-side wave data, constrain it independently or
retain `SKIP` for the affected score. The measured upstream wave excess is
reserved for comparison.

### Governing equations and common reference problems

Both models use the same finite-volume tube, thermal plasma provider and
material focusing and cooling. Write `s_B` for arclength along the field and
`μ_B = p_parallel,B/p` in the local plasma frame. For the smooth,
nonaccelerating background, the deterministic gyrotropic characteristics are

```text
E = sqrt(m_p² c⁴ + p² c²),  v = p c²/E
ds_B/dt = v μ_B + (U − U_grid)·b
dμ_B/dt = (1 − μ_B²)/2 [−v ∂_sB ln|B| + μ_B(θ_U − 3S)]
d ln(p)/dt = −[(1 − μ_B²)θ_U + (3μ_B² − 1)S]/2
θ_U = ∇·U,     S = b·∇U·b .
```

For the constant radial wind, `θ_U=2U_r/r` and
`S=U_r(1−b_R²)/r`. With `α=Ω_sun cos(λ)/U_r`, use the smooth
`∂_sB ln|B|=b_R[−2/r+α²r/(1+α²r²)]`. The signed arclength conversion and
material clock must be common to both models. If the event needs an
accelerating flow, review the corresponding focused coefficients. Use the
exact smooth map and an independent particle ODE as a no-scattering reference.
[A6 material operator and frame contract](A6_NATIVE_TRANSACTION_PLAN.md)

**Track A.** For every branch `σ=±1` relative to **B**, boost the orbit to the
wave frame moving at `u_σ=σv_A` along **B**. Let `ζ=p′_parallel,B/p′` and
`γ_A=(1−v_A²/c²)^−1/2`. In the nondispersive parallel-Alfvén contract, the
positive plasma wavenumber is `k_res=γ_A |q_p|B/(p′ |ζ|)`. The proton selects
one circular polarization according to the native signed-harmonic table.
Account for the finite support, connected pitch intervals and zero-rate
resonance gap. For flat local helicity power `P_h` per unit plasma `k`, the
compiled rate convention tested by B12 is

```text
ν_σh = π q_p² c² γ_A P_h / (E p′ |ζ|)
D_ζζ = (1 − ζ²) ν_σh / (2 γ_A²)
```

`D_ζζ` is in plasma-frame host seconds and `P_h` is in `T² m`.
The wave-frame invariant for one branch collision is `p′` (equivalently `E′`).
The plasma-frame energy change of a particle with statistical weight `w` is
`w γ_A u_σ p′ Δζ`. Debit the finite resonant magnetic store by half that
amount with the opposite sign. Accumulate signed increments under the edge,
depletion and ownership contracts. Check the branch and helicity with
unequal-helicity interior, edge and gap controls even if MAG cannot resolve
the event's four components.
[Resonant production-intended kernel](../../util/sep_resonant_collision.cpp) ·
[Controlled A–B coefficient comparison](B12_PAIRED_MODEL_COMPARISON_PLAN.md)

**Track B.** Use the reviewed resolved two-branch owner and pin the actual
legacy source and collision routes. A B8 replay of the continuous streaming
source has fractional magnetic-energy rate `Γ^E` per host second. In
branch-oriented wave-frame pitch `μ_σ=σ p′_parallel,B/p′`, with `k′=k/γ_A`
and harmonic root `μ_* = −η |q_p|B/(m_p γ(v′) v′ k′)`, the B6–B8 contract is

```text
Γ^E_ση(k) = [π² |q_p|B/(γ_A ρ v_A)]
            ∫_(|μ_*|<1) v′³ (1−μ_*²)|μ_*| (∂F/∂μ_σ)(v′,μ_*) dv′
Γ^E_σ(k)  = [Γ^E_σ,+1(k) + Γ^E_σ,−1(k)]/2 .
```

`F` is the number distribution per unit volume in the primed velocity measure.
Replay the B8 cell-moment approximation against the exact derivative for
admissible inputs and bound unresolved higher pitch moments. A nonnegative
linear-pitch fit can still give the wrong source sign for an event-like
distribution. Quantify the equal-harmonic closure error with asymmetric
preparations. Keep this source replay separate from the coupled B9 route.
B9 holds the coefficients fixed within a host batch, chooses permitted
wave-frame pitch changes and publishes `2ΔE_B=−ΣwΔK` to the corresponding
branch and bins after deterministic reduction. Use the per-link native rates
and actual particle update for the live comparison. Applying the B8 source
to the same represented exchange would pay it twice. The historical
fixed-sign source and fixed-plasma-momentum diffusion have separate diagnostic
comparators and documented limitations.
[Physical two-wave contract](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md) ·
[B8 source and time measures](B8_LEGACY_PARTICLE_RATES_PLAN.md) ·
[B9 coupled exchange](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md)

**Wave propagation and energy audit.** For Track A's smooth WKB reduction, a
packet moves at `U+σv_A b`. A moving face uses normal speed
`(U+σv_A b−U_grid)·n`. On a ray `d ln k/dt=−S−σ∂_sB v_A` and
`d ln E_B,packet/dt=−θ_U/2` in the nondispersive model. Audit face flux,
spectral-edge flux and pressure work under the A6 contract. Legacy transport
on an expanding background needs separate qualification. B7's stationary
verification leaves out that work and refraction. First compare local rates
and short histories on matched patches or with a common qualified transport
operator. Then compare the two complete admitted native paths, using
no-source transport replays to separate the effects of wave propagation and
the two closures. Measure signed boundary particle/wave flux, material work,
wave pressure work, spectral-grid losses and external holding work. Decode
particle kinetic and total wave energies independently after commit. Close
the budgets in a common ledger frame. In a local exchange the signed residual
is `ΣwΔK+2ΣΔE_B`, with magnetic joules stored in `E_B`.
[A6 WKB and work accounts](A6_NATIVE_TRANSACTION_PLAN.md) ·
[B7 transport scope](B7_LEGACY_WAVE_TRANSPORT_PLAN.md)

### Accessible pitch and the scope of the particle score

For every arm score **near-shock outward-view proton intensity, its
inner/outer contrast and its low/high-energy shape where both channels
qualify**. Beam spreading and gap-edge accumulation are
conditional secondary diagnostics. Drop upstream confinement
and reversal of an escaping beam from the event verdict. Smooth adiabatic
focusing remains in each mover. With outward pitch `μ_out` and outward
arclength `s`, its term at 90° is
`dμ_out/dt = −(v/2) ∂_s ln|B|`. A field decreasing outward focuses particles outward and can turn
a sunward-moving particle outward. The strain/cooling pitch term is proportional
to pitch and vanishes at zero. Two offset wave frames can still have a common
zero-rate interval. A moving shock can overtake a slowly advancing particle,
which also does not establish a pitch reversal.

For each independent tube reconstruction archive the sign and uncertainty of
`∂_s ln|B|` along outgoing trajectories. Test any *outward increase* for
sufficient magnetic compression. In a smooth static field a particle starting
at `B_0, μ_0` turns only on reaching `B_0/(1−μ_0²)`. Use focused
characteristics for an evolving tube. The Parker control decreases outward.
The available event files contain single-spacecraft time series and no
independent along-tube field profile. The sign for the measured reconstruction
is therefore outstanding. Treat any demonstrable mirror or overtaking as a
separately tagged orbit diagnostic. No gap-filling diffusion, broadening or
dispersive extension enters these comparisons.

Size the physical spectrum from the full particle support and detector pitch
response. At the outer-block `|B|≈14.8 nT`, the nominal `|μ_B|=1` resonances
run from approximately `5×10⁻⁸ m⁻¹` at 4.325 MeV to `2×10⁻⁷ m⁻¹` at
0.267 MeV. Reducing `|μ|` raises the required wavenumber. For illustration,
`k d_i≤0.1` and `d_i=74.8 km` give `k_hi≈1.34×10⁻⁶ m⁻¹`. In plasma pitch the
half-width of each branch gap is `Δμ=Ω_p/(γ v k_hi)`, about 0.148 and 0.076
at 0.267 and 1.03 MeV. Their centers are `σ v_A/v`. Both branches thus have
zero resonant rate for `|μ_B| < Δμ−v_A/v`, about 0.134 and 0.068 respectively.
These limits illustrate the gap and do not qualify the event's domain. Exercise
support wider than the B11/B12 fixture where measured power, thermal limits
and both native grids allow it. Freeze common physical support, including
support above `8×10⁻⁷ m⁻¹` when admissible. Record the gap edges and occupied
pitch intervals for each accepted branch, cell, energy and background draw.

For the independent orbit and scattering references, compare uniform-field
gap states, signed focusing in increasing/decreasing fields and measured
geometry envelopes. Record occupancy on both sides of each gap, outward-hemisphere
pitch width and finite-bin counts near the accessible edge across three mesh
levels. Fold through actual angular responses before scoring. A detector view
mixing both hemispheres beyond the angular error budget can provide context
only. An independently present inward seed may be propagated as a separate
diagnostic. Its presence cannot establish return of the outward source.

### Event deck and required inputs

| Parameter group | Derivation and freeze rule |
| --- | --- |
| Shock epoch, spacecraft state, polarity and `z_sc(t)` | The catalog and SPICE supply the epoch and spacecraft state. The scored jump, normal, relative intersection speed and HT source are `SKIP` pending admitted plasma velocities on both sides and qualified MAG vectors. Preserve joint uncertainty in the trajectory. |
| `B_R`, `U_r`, `ρ`, `T_i`, `T_e` and pressure | The proton background is `SKIP` under the current mode rule. Require admitted density, flow and ion temperature over the swept interval, electron thermodynamics and bounded composition before freezing `v_A`, `d_i`, beta, thermal limits, tube advection or Doppler bands. See the [quantity-specific fallback](#pas-mode-disposition-and-fallback). |
| Ambient wave seed | Estimate spectrum and covariance from the independent ambient interval. Preserve physical support across grids. Estimate the slab fraction and branch/helicity constraints independently. Use one uncertainty ensemble across arms. Retain the sign of `δU·δB` in cross-helicity estimates where cadence permits it. |
| Proton seed and moving-source flux | Fit the fixed downstream SIS H⁺ interval and use the bounded shock-frame upstream proxy and history prior. Extend modeled energies beyond the scored channels until omitted resonant drive, inflow and pressure are bounded. Freeze absolute phase-space normalization, pitch representation and return/escape policy. |
| Window and tube extent | Freeze independently supported `X(a,t)` and focusing profiles, plus staggered anchor sensitivity. Reserve the swept length and characteristic domain of dependence. Extend the outer boundary and move the start earlier until both shifts are below the allocated error budget. Use magnetic flux to relate cross section, particle weights and cell wave volumes. |
| Model selectors | Pin the authoritative owner and actual FTE-Dmumu dispatch, spectrum and pitch support, clocks, propagation directions, loss switches and thermal domain. Check each intended combination through the linked entry point. |

## Model arms and observation operators

| Arm | Contract |
| --- | --- |
| Ambient-only comparator | Same source, ambient seed, geometry and material motion. Use ambient scattering through a declared provider. Estimate coefficients using the independent ambient block alone, or select a published, independently justified `λ_parallel` prescription where diffusion applies. Freeze the coefficients and their uncertainty before inspecting held-out blocks. If no independent estimate is possible, retain this comparator as context. |
| Track A live | Four magnetic spectra `E_B(σ,h)` with `σ` along or against the field and two helicities. Use the admitted signed gyroresonance and particle–wave commit, transport and energy ledger. |
| Track B live | Two branch-resolved spectra `E_B(σ)` on their native `k` grid. Use the reviewed native scattering and exchange for this domain. Inventory which source and state commit are active. Archive any separately reproduced historical diagnostic with its known sign and normalization discrepancies. |
| Matched frozen controls, primary counterfactuals | For each live arm keep its own admitted scattering, common material focusing, seed and prescribed no-feedback wave history. Retain identical background transport and boundary accounts. Disable only the increment from particle-driven feedback. Record holding work if particles exchange energy with the prescribed reservoir. Use live minus its own frozen arm for the primary mechanism score. |
| Integrated-storage sensitivity | Compare branch totals and particle channels with the documented fixed spectral shape if that legacy path admits the event. Keep it separate from the resolved model verdict. A shape inferred from branch totals is a closure prediction. |

Use one ambient spectral estimate and one seed/source uncertainty ensemble.
Initialize both resolved arms from the same physical power density per branch
on their common support. Integrate over each native bin and verify equal total
power and the projection error in the common reporting bands. Set the branch
and helicity fractions from usable
signed diagnostics or freeze a constrained range from independent inputs.
Unidentifiable fractions are nuisance parameters. Use a common, predeclared
range in the arms and propagate its effect. Set cascade, reflection and damping
to matched settings for the first isolation case if admitted in both models.
Use evidence-based propagation/loss sensitivities. If plausible loss or
inflow uncertainty masks the feedback effect, record the data's resolving
power. Maintain the bounds on all qualification gates. Map the A spectra onto
B reporting bins by conservative overlap in physical `k`, summing the
helicities. Compare power with the magnetic-energy convention
`∫ P_B(k) dk = 2 μ₀ E_B/V`, where `P_B` is one-sided field-variance density
and `V` is cell volume. The Alfvénic kinetic contribution gives total wave
energy `2E_B` in the admitted weak, nondispersive limit. Record all branch,
helicity, cell-volume and `dk` versus `dln k` conventions.

**Wave operator.** Estimate the observed magnetic spectral tensor with frozen
segments, data masks, detrending, taper and frequency bins. Apply the same
sampling, masks and spectral-window response to the predicted power and average
it over those segments. The modeled energy spectra predict expected power and
carry no measured wave phases. Measure the trace for comparison with Ding et
al. and the power transverse to an independently specified local mean field
for the primary score. Use parallel power, coherence and the local power
in adjacent bands to screen compressive contributions, discontinuities
and broad-band enhancement. Select resonant bands by folding the signed resonance
`ω − k_parallel v_parallel = n Ω_p/γ` through the supported particle energy
and pitch response, signed harmonics and both model supports. Here `Ω_p` is
the nonrelativistic proton gyrofrequency and the signed harmonic and
`k_parallel` conventions are fixed by the wave basis. For a parallel,
nondispersive branch with `k > 0`, the spacecraft frequency is

```text
W_σ = (U − V_sc)·b + σ v_A
f_sc = k |W_σ| / (2π),     k_σ(f) = 2π f / |W_σ|
P_f(f) = Σ_σ P_k,σ(k_σ(f)) × 2π / |W_σ|
```

`P_k,σ` is the one-sided transverse spectrum of that branch, summed over
helicities in Track A. For helicity use the full transformed spectral tensor
and preserve the sign of `W_σ` under one-sided frequency folding. Map each
branch to its own `k_σ(f)` before summing. Values outside the branch's
physical support contribute zero. A vanishing or ill-conditioned `W_σ`
requires a resolved spacecraft-frame model or a typed exclusion.

Use these under the stated Doppler/Alfvénic assumptions, with explicit
uncertainty in orientation and advection. If the conversion or slab
identification is poorly resolved, restrict the score to robust observable
frequency bands or mark the resonance attribution `SKIP`. Direct single-point
magnetic power constrains summed power.

**Frequency sizing by block.** Compute `W_σ`, `v_A`, `d_i`, resonance support
and duration at each block, then reevaluate them for every retained contiguous
segment and uncertainty draw. The screen uses the qualified one-minute field
and native plasma medians as planning inputs. At outward field-aligned pitch
`μ_B=−1`, the pairs below give outward/inward wave frequencies.

| Plasma and frequency measure | Outer, −4 to −2 h | Inner, −2 to 0 h |
| --- | ---: | ---: |
| `(U−V_sc)·b`, `v_A` in km/s | −398.1, 106.2 | −299.3, 106.7 |
| Proton inertial length | 74.8 km | 81.2 km |
| 0.267 MeV, Hz | 0.01616 / 0.00908 | 0.01205 / 0.00555 |
| 1.03 MeV, Hz | 0.00817 / 0.00466 | 0.00609 / 0.00285 |
| 4.325 MeV context, Hz | 0.00397 / 0.00228 | 0.00296 / 0.00139 |
| Two-channel envelope up to illustrative `kd_i=0.1` | 0.00466–0.1073 Hz | 0.00285–0.0796 Hz |

The inner 1.03 MeV inward-branch anchor has only 8.19 cycles in the longest
good 47.97-min run and at most 5.12 in the 30-min foreshock. Exclude its
standalone wave-frequency test under the ten-cycle rule. Freeze the lower
usable edge at or above `10/T` in each segment, allowing for taper resolution,
and discard any unresolved band or line. Keep contributions of *both*
branches at every retained spacecraft frequency and carry out-of-band
leakage in the spectral window. This exclusion does not remove a branch
from the dynamics or discard the independent 1.03 MeV particle channel.
The receipt includes the ambient block used for continuum transfer.

**Secondary polarization and direction.** In a declared right-handed
field-aligned basis and Fourier convention report reduced magnetic helicity
`σ_m(f)=2 Im S_12(f)/(S_11(f)+S_22(f))`, after folding both branches and
through the same windows as the observed spectral tensor. Also estimate
cross helicity `σ_c(f)=(P_{z+}−P_{z−})/(P_{z+}+P_{z−})`, with
`z±=δU∓δB/√(μ₀ρ)` so the `+` population represents along-field Alfvén
propagation in this convention. Require independently adequate simultaneous
PAS/MAG cadence, quality and phase alignment at those frequencies. Nominal
4 s PAS spacing gives a Nyquist frequency of 0.125 Hz. The exploratory
inner and outer bands reach 0.080 and 0.107 Hz. Use 0.06 Hz as a conservative
initial analysis ceiling for velocity-based cross helicity (about four
samples per cycle). Certify the lower band from actual contiguous good
times, aliasing, noise, response and synchronization. Lower the ceiling if
these tests require it. Extending it requires independent transfer and
alias bounds before scoring. Where `σ_c` is unresolved, propagate the
allowed branch fractions through both arms. Carry
obliquity, compressive and spacecraft-frequency projection uncertainties.
The two-wave model carries branch imbalance and can be compared with an
admitted cross-helicity measurement. Its equal-helicity closure supplies a
zero circular-polarization contribution per branch under the assumed slab
mixture. A measured single-point `σ_m` alone leaves the branch ambiguous.

For the prevalent inward field, outward streaming has `μ_B<0`, and the
outward wave propagates with `σ=−1` relative to **B**. Under the usual
outward streaming preparation this is the candidate growing branch. Check
the sign from the reconstructed `∂F/∂μ_σ` and native collision and energy
readback. A directional flux by itself leaves the sign of the full resonant
integral unresolved. In Track A the positive-charge table maps `ζ<0` to L
and `ζ>0` to R for the selected branch. For a well-separated outward beam
the `ζ<0` interaction can build one helicity while return-going particles
see a different coefficient. The measured reduced-helicity sign also
depends on the observing basis and Doppler fold. Verify these signed
mappings with an unequal-helicity control on both pitch signs and line
orientations. [Streaming benchmark, Lee](https://doi.org/10.1029/JA088iA08p06109) ·
[Native resonance sign table](../../util/sep_resonant_collision.cpp)

**Nominal look-direction replay.** ESA's 23 February 2023 spacecraft FK V09
corrects the SIS rotations. The contemporaneous EPD IK V03 corrects EPT
boresights. Load this pair explicitly over the archived event-era definitions
for pointing, retaining the original flown orbit and attitude. At 20:50 UTC,
FK V08 gives 150° and 20° between the Sun and the labelled SIS SW and ASW
apertures. FK V09 yields **30° and 160°**, both west of the spacecraft–Sun
line, as published for **SIS-A = SW** and **SIS-B = ASW**. The boresight
points from the detector toward the sky. An arriving proton travels along
the negative of this vector in the spacecraft frame. For SIS-A, SIS-B and
all four EPT views, compare the kernel boresight with `−XYZ/|XYZ|` from
that view's L2 rates CDF within 1°. The native `XYZ` gives **particle
flow**. Its negative gives the reference aperture, (+0.866025, −0.500000, 0)
for SIS-A and (−0.939693, −0.342020, 0) for SIS-B. All six corrected mounts
agree within 0.000022°. The event-era definitions miss the SIS directions by
120° and 140° and both polar EPT directions by almost 180°. The two ecliptic
EPT mounts pass with either kernel set.
[EPD team L2 products, 31 August](https://umbra.nascom.nasa.gov/solar_orbiter/science/EPD/L2/2022/08/31/) ·
[Instrument team, SIS geometry and aperture, §6.2.2](https://discovery.ucl.ac.uk/id/eprint/10092650/7/Owen_aa35287-19_VoR.pdf#page=20) ·
[ESA frame correction, V09](https://spiftp.esac.esa.int/data/SPICE/SOLAR-ORBITER/kernels/fk/solo_ANC_soc-sc-fk_V09.tf) ·
[ESA instrument correction, V03](https://spiftp.esac.esa.int/data/SPICE/SOLAR-ORBITER/kernels/ik/solo_ANC_soc-epd-ik_V03.ti)

**Time-dependent check from the EPD products.** Each CDF supplies a
per-minute `RTN` particle-flow unit vector at the whole minute. MAG tags its
minute averages near the half minute. At each good MAG epoch, interpolate the
two bracketing EPD **ancillary directions** at their native times and
normalize. Require consecutive one-minute samples and valid unit vectors.
Use the measured MAG vector at its own epoch. Compute
`μ_out = u_flow,RTN · [sgn(B_R) B/|B|]` directly from the files without
SPICE. Check the full flow vector against the opposite of the transformed
kernel boresight within the same 1° at each epoch. The receipt records
the largest angular change between the two product directions in a bracket,
the vector separation, the pitch difference and both sets of percentiles.

| View | Inner outward pitch, product RTN (10th / median / 90th percentile) |
| --- | --- |
| SIS-A | +0.362 / +0.601 / +0.882 |
| SIS-B | −0.566 / −0.442 / −0.297 |
| EPT Sun | +0.352 / +0.599 / +0.887 |
| EPT anti-Sun | −0.887 / −0.599 / −0.352 |
| EPT North | +0.391 / +0.547 / +0.701 |
| EPT South | −0.701 / −0.547 / −0.391 |

All six views agree to three decimal places at all three percentiles over
the 90 good outer and 54 good inner MAG minutes. The largest single-epoch
flow-vector separation is 0.000362° and the largest absolute pitch
difference is 0.00000519. This cross-check is independent of the local SPICE
calculation. The mission products can share attitude provenance. These are
spacecraft-frame central rays and give no calibration of the response width.
For the score transform the energy-dependent velocities to the plasma frame
and integrate each calibrated angular response, iris state and exposure
over the actual time-dependent field. The IK explicitly describes nominal
fields of view. For example, SIS-A's central-ray 10th–90th percentiles
span +0.36 to +0.88, and EPT North's span +0.39 to +0.70. Neither overlapping
medians nor field rotation alone proves the angular inverse problem is
identifiable. The Sun/anti-Sun EPT calibration parent remains unavailable.

**Particle fallback fixed before fitting.** Row 2 uses calibrated outward-view
intensity and its inner/outer contrast, with the co-primary spectral-shape
test below where both channels qualify. Treat pitch
spreading and gap-edge accumulation as secondary only if the time-matched
response matrix in each energy/distance bin separates them from normalization
under calibration, counting and geometry errors. Demonstrate recovery of
opposing within-hemisphere shapes at matched total intensity with the
predeclared uncertainty. Otherwise mark anisotropy `SKIP`. With no verified
outward response, keep intensity `SKIP` too. If downstream pitch shape is
unidentified, propagate its independently bounded family through the HT
map. A wide source envelope precludes the source-dependent comparison.

**Particle operator.** Use the modeled distributions in the instrument frame.
Integrate over each telescope's energy response, angular acceptance and
exposure. Compare modeled counts or directional intensities at the native
measurement times. Preserve product-specific energy conventions and proton
selection. When useful, report a directional count or intensity asymmetry
and the pitch moment it can resolve. Use a fitted pitch distribution only
when the look directions constrain it. Score a parallel mean free path
derived from scattering or inferred from attenuation as a dependent diagnostic
with its assumptions visible. A connected, diffusive pitch domain and slowly
changing background are required for a diffusion interpretation.

Use the exact EPD calibration parents named in each L2 CDF. For an observed
count `N` in instrument channel `i`, the prediction is the exposure integral
`∫ dt dE dΩ R_i(E,Ω,t) j_model(E,Ω,t)` plus its independently modeled detector
background. In the documented L2 intensity comparison, apply the same
calibration convention relating counts to `Δt ΔE g_eff`, with mode and iris
state distinguished. Some tabulated effective factors include a calibration
spectrum assumption. Bound the error when applying them to a different
spectral shape. Use the available response information to bound angular
averaging. Telescope boresight alone cannot reproduce broad acceptance or
contamination. Keep the quantitative count or pitch row pending when that
bound is unavailable. [EPD data product description, §3.3.4](https://espada.uah.es/epd/docs/SO-EPD-PO-TN-0038_iss1_rev2_DPDD.pdf#page=18)

## Joint verdict and work sequence

Freeze data files and their SHA-256 hashes, metadata, masks and source priors,
geometry and frame, spectral estimator, channel response, uncertainty treatment
and acceptance margins before evaluating held-out outputs. Use the published
contrast as a sizing guide. Use the calibrated data and their uncertainty for
the measured target. Publish independent estimates of noise and model error.
The recommended primary rows are:

1. **Wave enhancement.** Within each qualified block score the resonant-band
   transverse excess above the independently constrained continuum normalized
   in the predeclared low-sensitivity sideband of the same block. Compare the same shape contrast in each arm and in
   the observations. Keep absolute power and the raw inner/outer ratio
   secondary. Test compression and broad-band controls.
2. **Near-shock outward proton intensity.** Score the absolute
   outward-facing intensity and inner/outer contrast per qualified channel.
   At common shock distances and exposures also score the low/high-energy
   proton ratio as a co-primary spectral-shape observable in this family.
   Score beam spreading or gap-edge accumulation only when independent
   pitch views resolve these within the outward hemisphere. Report
   energy-dependent slopes vs `z_sc` where the geometry supports them. Keep one joint particle score with channel covariance.
3. **Increment attributable to feedback.** Require predeclared improvement
   over each live arm's matched frozen control in the joint score, while both
   primary rows meet their physical tolerances. Carry independent ambient-only
   results as a secondary check. Use paired differences
   on the same masks and source ensemble. This prevents an intensity-only fit
   or an arbitrary imposed wave excess from qualifying the mechanism. Use
   block uncertainty for correlated wave estimates and count/exposure and
   calibration uncertainty for particle channels. Include source, shock
   trajectory and ambient uncertainty and control family-wise error for the
   few declared primary tests.
4. **Paired A–B agreement.** Compare the same instrument-space predictions and
   residuals, including outward pitch-shape observables and the secondary
   helicity diagnostics when admitted. Report a confidence interval for
   the difference against a physical equivalence margin agreed ahead of time.
   A wide interval yields a precision-only result. A resolved difference is
   reported with its estimated model and numerical contributions. Track A and
   Track B each receive a separate observational verdict.
5. **Numerical and ledger prerequisites.** Refine line, time step and pitch
   and wave grids, vary particle representatives and seeds, and isolate
   geometry, observer and projection error. Require at least three resolution
   levels to estimate the error where a convergence trend is claimed. Keep
   spectral power support, exact boundary fluxes and source/injection/escape
   ledgers in frame-consistent units. Verify signed exchange with the applicable
   wave and particle energy and momentum accounts, external work and all
   limiters or refusals. Show numerical error below its allocated share of the
   scoring margin before interpreting any A–B difference.

### Scoring contract

Define `I_B(b,W)=∫_b P_perp(f,W) df` in T² and
`X_B=ln[I_B/∫_b P_cont df]`. Fit the identical estimator to each model
prediction and the data, including the same masks and observation operator.

**Blind band-placement result.** Use each block's envelope above.
The low sideband overlaps the inner 1.03 MeV inward-branch anchor. Its low
frequencies can also contain the context-channel response. Use the following necessary
preflight requirements for a candidate sideband `[f_l,f_h]` and uninterrupted
duration `T`: at least ten cycles at `f_l` and four Hann equivalent noise
bandwidths, i.e. `T f_l≥10` and `T(f_h−f_l)/1.5≥4`. These are proposed design
choices applied to timestamps, independent of wave power. They precede the
effective-degrees-of-freedom and leakage tests.

| Candidate sideband | 48.0 min flag-3 inner segment, cycles / bandwidths | Full 30 min foreshock before guard, cycles / bandwidths |
| --- | ---: | ---: |
| 0.0015–0.003 Hz | 4.32 / 2.88 | 2.70 / 1.80 |
| 0.16–0.30 Hz | 461 / 269 | 288 / 168 |

The proposed low sideband fails on timing and inner-block placement.
The upper 0.16–0.30 Hz band satisfies the timing test but maps to
`kd_i=0.149–0.483` in the outer block and `0.201–0.794` in the inner block
across the two branches. The smallest mapped upper-band
wavenumber is `1.99×10⁻⁶ m⁻¹` in the outer block and `2.48×10⁻⁶ m⁻¹` in the inner block.
For the first case require `k_hi d_i≤0.1` throughout the adopted plasma
envelope, or the tighter independently qualified physical bound. The
block-median ceilings are `1.34×10⁻⁶` and `1.23×10⁻⁶ m⁻¹`. Freeze a common
physical support for the arms inside the intersection of these bounds with
a taper/leakage guard below the lowest possible sideband k. The value
`2.48×10⁻⁶` marks the start of the proxy band and cannot serve as a validated
upper limit for nondispersive waves.

**Continuum for the observation operator.** Construct a positive external
ambient spectrum with branch, projection and uncertainty information from
the independent ambient window. Freeze it before inspecting the upstream
science spectra. Use each block's geometry, a justified frequency transfer
and the detector's spectral window to predict its observer-frame continuum
`C_amb(f,W)`. Outside the nondispersive domain, require independent
phase-speed/dispersion bounds or an independently verified empirical
observer-frame transfer. A nondispersive extrapolation alone cannot certify
the denominator. In the sideband every model arm uses this same continuum.
In the resonant band use the arm's evolved ambient plus excited power and
any separately budgeted unmodelled background, counting each component once.
One equivalent implementation starts from the common full ambient prediction
and replaces its modelled in-domain component by that arm's predicted power.
Verify the ambient-only round trip and a unit-gain test with finite leakage.
Use the same estimator: freeze continuum shape from ambient, estimate a
single normalization from each spectrum's upper sideband, and integrate the
resulting continuum across the retained resonant band. The data use their own
measured sideband. The model uses the external prediction there. No measured
held-out normalization is copied into live or frozen predictions.

**Two blind contamination gates.** Define common windows, errors and
equivalence bounds from ambient repeats, calibration and the wave-contrast
error allocation. Use simultaneous uncertainty bounds. Leave the scored
resonant PSD and AMPS residuals sealed through both gates.

1. Within 0.16–0.30 Hz fit the local log-power slope and level with the
   declared masks, using the same frequency-window fit in ambient and block.
   Require the slope difference from the transferred ambient slope and its
   extrapolated continuum error to lie within allocation. Bound curvature,
   upper-band amplitude mismatch and the bump Ding et al. report above
   0.06 Hz. An uncertain or common-mode instrumental notch cannot qualify
   this check.
2. Independently compare PAS differential energy flux and STEP magnet-channel
   ion flux with their ambient distributions over matched, exposed energy
   bins in roughly the 1–80 keV range. Account for the wind bulk shift,
   spacecraft potential, instrument look coverage, ion species, quiet-time
   background and statistical uncertainty. PAS ground moments cannot supply
   this energy distribution. Use the PAS energy-flux CDF (nominal centers 0.070–18.45 keV
   for singly charged ions), its per-record energy sweep and the mode rule accompanying Table 5.2 of the online PAS guide. Bound any unresolved directional population or missing
   energy channels. STEP's event CDF has ion bins with low edges from
   5.725 to 62.88 keV and a top edge of 68.0 keV. Obtain additional qualified
   energy coverage or bound the unobserved tail if it matters. Require an
   independently justified upper bound on the power contamination compatible
   with the observed ion excesses and slope uncertainty. Overlap in resonance
   alone does not identify the wave source.

The PAS part of gate 2 currently has no guide-admitted ambient sample. The
upper-sideband wave score therefore remains `SKIP` pending independent
qualified coverage, even if the MAG power disposition becomes favorable.

For scale, a formal nondispersive inversion gives
`v_parallel = σ v_A ± Ω_p/k`, `K ≈ m_p(v_parallel/μ)²/2`. One inner-block
outward-branch root spans 0.79–2.12 keV at `|μ|=1` and 8.81–23.56 keV at
0.3. Other roots and pitch magnitudes sample different energies. These
values flag a possible contribution from shock-associated ions; actual
resonance in the upper band depends on dispersion. Neither keV-ion flux
nor a matching slope by itself bounds that contribution. If either blind
test fails, the input is missing, or the out-of-domain continuum cannot be
bounded, the block's wave row is `SKIP`. Preserve qualified absolute power
as a separate diagnostic. No sideband is reselected from the science PSD.
[Ding et al., Fig. 5](https://arxiv.org/html/2311.08346)

For each approved proton channel use `J(c,W)` and its inner/outer contrast
or a count likelihood with exposure and detector background for low counts.
Use a common calibrated outward view, initially SIS-A. For matched
distance bin `z`, compute `S(z)=ln[J_low(z)/J_high(z)]` with SIS H⁺
bins 0.2315–0.3037 and 0.8422–1.2160 MeV/n. Fold each channel's full
response. Jointly fit normalization and shape, or use the covariance
of the underlying intensities to propagate the derived ratio. A ratio
calculated from the same counts supplies no additional independent trial.
If either channel is unresolved, report the available intensity and mark
the spectral-shape claim `SKIP`.

A common multiplicative intensity scale cancels algebraically. Even in
linear frozen transport the source contribution is an integral
`J_E(t)=∫G_E(t,t′) Q_E(t′) h(t′) dt′`. Different energies have different
travel and scattering times. A time-dependent `h` is sampled with different
weights in the two channels. An additive ambient population and nonlinear
live wave growth also affect sensitivity to source normalization. Compare
the ratio and absolute predictions across history, angular transmission and
normalization draws. Establish residual source sensitivity before attributing
spectral evolution to feedback.
Use absolute and directional data with their shared calibration and source
uncertainty. Preserve time-correlated uncertainty using contiguous blocks
and test the independence assumptions. Treat this as one wave family and
one particle family for the primary inference.

Before opening live-versus-control residuals, record an observable vector
`y`, a model counterpart `m`, a predictive uncertainty model, and an allowed
physical deviation for each primary family. A covariance-weighted discrepancy
`(m−y)ᵀ C⁻¹ (m−y)` on a fixed identifiable subspace is one option for the
joint score. Use a declared likelihood-based alternative for low counts.
Require agreement separately in the wave and proton families before issuing
an observational pass. Also require improvement over the matched frozen arm
with an uncertainty interval for the improvement and a frozen minimum science
effect. Use paired geometry and source draws across arms and independent
particle-stream variances unless coupling of the streams has been verified.
Propagate geometry, mode fraction, composition, shock supply and instrument
calibration as systematic terms. Use a simultaneous interval on the A–B
difference and a two-sided physical equivalence margin. Agreement between A
and B and agreement with the spacecraft are separate outcomes. A case can
resolve the effect of feedback while being unable to resolve the two models.

**Record scientific thresholds before estimating precision.** The following
are proposed design values for owner review before any event-like precision
pilot. Use natural logarithms. For the primary inner wave block, recommend
a smallest meaningful enhancement `X_B,live − X_B,frozen ≥ ln 2 = 0.693`.
Doubling the resonant magnetic variance doubles the local weak-wave scattering
coefficient at fixed resonant power shape, helicity mix and particle state.
The measured integrated band observable is a proxy for that local change.
Ding et al. and Bamert et al. establish that order-unity or larger upstream
power enhancements merit investigation. Their observational contrasts differ
from our live/frozen estimator and do not set its threshold.
[Ding et al., Fig. 5](https://arxiv.org/html/2311.08346) · [Bamert et al.](https://doi.org/10.1086/381962)

For the particle family propose a factor of two for a material change in
the low-channel inner/outer intensity contrast
(`|Δ ln(J_inner/J_outer)| ≥ ln 2`, with Δ denoting live minus frozen). For the co-primary log energy
ratio, propose a change corresponding to half a power-law index:
`|ΔS| ≥ 0.5 ln(1.03/0.267) = 0.675` in a predeclared inner distance bin.
This is roughly a factor of two in the low/high ratio. A half-index is an
interpretable change in the differential spectrum across these channels.
The channel centers specify the design scale. The estimator uses finite-band
responses. These criteria express a proposed scientific ambition, not a
published minimum or a prediction of the feedback direction. Record the
expected sign independently before unblinding. Report an effect per
observable with simultaneous intervals, retain both primary families'
agreement and improvement tests, and record any unresolved co-primary
component explicitly.

For a separate A–B equivalence claim, propose a maximum allowed discrepancy
of half each corresponding material change on the log scale (±0.347 on
wave excess and log intensity contrast, ±0.338 on log energy ratio).
This reserves half the minimum effect as a distinction the models must
preserve. Record the owner's threshold choices, scientific rationale,
distance-bin definitions, per-family agreement/error budgets and joint
decision rule before the sizing run. Wide uncertainty can limit the claim
to an upper bound. No threshold is selected from the achievable precision.

**Size A–B discrimination against the frozen thresholds.** The B12 shell with
small harmonic imbalance and its 0.0106% continuum onset difference do not
size this event. Use an independent controlled rate and transport reference
with common physical support, local measured plasma bounds and a smooth
finite-energy outward-streaming family constrained by the source/seed and
allowed pitch views. Include a near-isotropic null, mirror the streaming
direction, and include different higher pitch moments at matched density
and first moment. Evolve separate harmonics for A and the equal-harmonic
closure for B. Exercise matched per-helicity seed, unequal helicity, the
gap and signed focusing controls, and within-hemisphere evolution across three refinements.
Size per-bin rates and branch/helicity power, outward and return-going
particle intensity and anisotropy, and forward-fold all candidate secondary
observables through the instrument. Keep inward intensity conditional on an independently constrained inward seed.
It is a secondary diagnostic of the predicted scattering asymmetry. Estimate achievable
precision and numerical bias independently of event residuals. Run this
feasibility check before an expensive paired campaign. If the expected
separation is below achievable precision, prioritize feedback detection
within each model. Claim equivalence only when the entire simultaneous
interval, with systematic error, fits the prefixed equivalence limits.
Otherwise report the achieved A–B bound. [B12 controlled comparison](B12_PAIRED_MODEL_COMPARISON_PLAN.md)

| Expected decision | Evidence required |
| --- | --- |
| Event admitted | Currently `SKIP`. Require time-matched, qualified plasma inputs and uncertainty for every ambient, upstream, jump and source use, including the keV-ion control. Apply the product-specific PAS ruling or the documented independent fallback. Also require measured-tube geometry, qualified MAG, source and calibrated wave/proton overlap, and common model-domain coverage. |
| A or B observation PASS | That live arm passes the numerical and ledger gates, reproduces both primary families, and clears the improvement margin against its matched frozen control. |
| A–B equivalence | The simultaneous difference interval lies inside the approved equivalence margins on the named observables and scales. Each arm keeps its own observation verdict. |
| A–B difference resolved | The difference excludes the equivalence region on an approved observable. Quantify sensitivity to each closure and transport substitution and report the remaining discrepancy. |
| Insufficient discrimination | Report the achieved confidence width and the largest remaining numerical, observational or source term. Geometry or model-domain incompatibility receives an explicit `SKIP`; unusable input or investigation failure receives `ERROR`. |

Size runtime and stochastic precision on independent pilot inputs and report
end-to-end wall time including build/startup, input staging, I/O, alignment and
each arm. Refine one axis at a time at first, then cross-check the combined
resolution on a short coupled cut. Give geometry, estimator, mapping, transport,
batch and sampling errors separate allocations. Run a grid-reversal control
and a deliberately incorrect Doppler mapping before scoring. Archive exact
owner signatures at each cut and a report that refuses missing or duplicated
arm/observer/time/band keys. An affordable single-event run may measure the
ambient contrast well while only bounding A–B differences. Score power as
achieved precision when the proposed cost cannot resolve that contrast.

### Readiness and decisions before implementation

Use the [observational blockers table](#observational-blockers-and-affected-rows)
to assign the instrument rulings, calibration retrieval and spatial reconstruction.
Record the version, applicable windows and uncertainty of each disposition before
reopening its named rows.

The existing configured `srcSEP` path generates one Parker spiral and offers
FTE-Dmumu and shock-source configuration. `ProductionClosurePreflight` refuses
live self-consistent production evolution in the current tree. The A6 scope
starts from explicit particles on a smooth moving tube without active
injection or shock crossing, and its native closure remains open. The B7–B11
native evidence covers restricted legacy cases. The B9 transaction and bounded
native controls cover a stationary, homogeneous, separately seeded
single-branch domain. Its powered feedback verdict remains open. B12 has a
controlled source comparison with its linked paired rows
still `SKIP`. Schedule two-branch B9 exchange as a development requirement
for the planned event. The existing native guard rejects **any** nonzero
inactive branch. First exercise both arms on an otherwise admitted stationary
controlled deck with exactly zero inward-propagating energy and a common
outward wave seed. This fits the branch constraint on B9. Track A's native
host and seed admission are still prerequisites for a linked paired test.
Record this as a one-branch milestone. Then qualify
the combined branch generator in a common host clock, select and scatter
in the firing branch's wave frame, and debit or credit exactly its resonant
bin. Test the one-branch limit in both directions, unequal powers, reversal,
competing branches, per-bin positivity, ledger closure and batch refinement
against an independent two-branch reference. Preserve atomic refusal on an
infeasible update. An uncertain branch fraction or a tiny positive reservoir
cannot be rounded to zero to enter the one-branch test. Event use also requires
the moving upstream source, boundary, transport and field/plasma domain on
both native paths. [B9 branch guard](../../legacy_b9_exchange.cpp#L396)
[Configured Parker geometry](../../README.md) ·
[Production preflight](../../transport_common.cpp) ·
[A6 plan](A6_NATIVE_TRANSACTION_PLAN.md) ·
[B9 plan](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md) ·
[B12 plan](B12_PAIRED_MODEL_COMPARISON_PLAN.md) ·
[Current evidence](../../STATUS.md)

1. Resolve the PAS disposition or establish independent plasma inputs for each
   required window. Qualify survey-mode interference and the spectral continuum before computing the early
   weak-wave gate. Reconciling the plasma rotation and its spatial support
   precedes the measured-tube geometry and shock fit. Freeze source, support,
   time/distance windows and quality treatment independently of residuals.
2. Review upstream escape fractions and source priors, `T_i`, `T_e`, composition,
   mode fractions, accessible pitch domains and common clock/transport choices.
   Record the scientific effect sizes, equivalence margins and decision rules
   before computing the event-like controlled reference and precision for
   scattering and polarization. Use the results to choose the feasible claims.
3. Verify the prescribed ambient case and the new observational forward
   operators with analytically traceable inputs. Then verify the moving
   boundary and native wave–particle admission for each model on controlled
   benchmarks using the production entry points. Retain status for any
   unsupported operator combination.
4. Run a bounded refinement and precision pilot before a scored campaign.
   Archive the committed revision, build and layout, frozen observation and
   deck hashes, seeds, physical boundary/energy ledgers, masks, results and
   per-arm or paired verdicts. An offline observational campaign uses a
   separate measured runtime budget from nightly regression.

## Public mission data package

Local package root is `/data/vtenishe/self-exited-turbulence/083122-SO`.
`raw/` holds calibrated CDFs at their archive versions. It includes primary
31 August MAG, PAS, SIS and EPT and supporting STEP, HET, EAS and RPW files.
Adjacent-day MAG, PAS and SIS cover onset/seed and sheath context. EAS contains
both electron heads for the two nominal PSD file blocks covering the ambient
and candidate scoring windows. RPW density and spacecraft potential are candidate
electron-fit inputs pending the product-specific quality review. The particle pressure estimate must reconcile
overlap and contamination among PAS, STEP, EPT, SIS and HET where it uses
those data. Derive usable composition and electron temperature during QA.
No inferred thermodynamic values are frozen in the package.

`spice/kernels/` contains an event subset of the flown kernel manifest.
Load those kernels explicitly. The archived full metakernel under `metadata/`
also refers to unrelated mission kernels.
`spice/pointing-corrections/` holds the retroactive FK V09 and EPD IK V03.
Load them last for the EPD pointing replay. The historical-kernel control
uses the original definitions. `DATA_MANIFEST.json` records origin,
file size, retrieval time and SHA-256. `calibration/EPD/` contains the exact
CDF parents for both SIS telescopes, the out-of-ecliptic EPT/HET unit and STEP.
The event's ecliptic EPT/HET-1 response parent
`solo_CAL_epd-epthet1-nom_20220216_V01.cdf` returned HTTP 401 from the
instrument archive and remains missing. Its L2 science products are available.
Keep calibration-dependent Sun/anti-Sun EPT/HET count and directional scores
pending access to the exact calibration or an instrument-team equivalent.
The current [screening receipt](/data/vtenishe/self-exited-turbulence/083122-SO/derived/GEOMETRY_SCREEN.json)
pins the script, all science and SPICE inputs, library versions, both MAG
quality distributions, PAS velocity-frame and three-day mode-transition
replays, all three RPW quality masks, EAS quality notes and coverage, six
signed EPD mount checks and the time-matched product RTN pitch projections,
original and corrected EPD look projections, per-block shock, frequency, gap
and sideband sizing, and the PAS/STEP energy axes. Its SHA-256 is
`348eef88df3c25405786c5f37b04baf9895f23e544a5f94c435c758c6109370e`. The root-level `GEOMETRY_SCREEN.json` resolves to the same
current record. Previous receipts, including the first burst and PAS-frame replay, are retained under
`derived/history/`. Raw archive files remain immutable.

Reproduce the download and exploratory screen from the AMPS root. The
downloader uses curl. The screen needs NumPy, cdflib and spiceypy.
The downloader returns a nonzero status while an inventory entry is
unavailable and records the outcome in the manifest. It keeps verified files
for a later retry.

```sh
case_dir=/data/vtenishe/self-exited-turbulence/083122-SO
python3 srcSEP/validation/physics/download_solar_orbiter_20220831.py "$case_dir"
python3 srcSEP/validation/physics/screen_solar_orbiter_20220831.py "$case_dir" \
  --output "$case_dir/derived/GEOMETRY_SCREEN.json"
sha256sum "$case_dir/derived/GEOMETRY_SCREEN.json"
```

[Pinned public file inventory](solar_orbiter_20220831_sources.tsv) ·
[NASA Solar Orbiter event-day archive](https://umbra.nascom.nasa.gov/solar_orbiter/science/) ·
[NASA SPDF Solar Orbiter archive](https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/) ·
[ESA SPICE collection](https://spiftp.esac.esa.int/data/SPICE/SOLAR-ORBITER/)
