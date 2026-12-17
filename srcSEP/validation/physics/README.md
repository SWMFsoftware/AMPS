# Controlled wave-physics studies

## A6 Stage 12 reference sizing

The independent reference checks the rotating Stage 12 parcel and WKB
characteristics against direct quadrature at 55 and 75 decimal digits.
It compares a smooth midpoint material scheme to the unfrozen
time-dependent focused transport ODE and checks first-order controls
for start-time and start-position coefficient sampling. The state
variables are the radial material label, field-aligned pitch cosine and
the natural log of relativistic momentum divided by `m_p c`. The
reference covers candidate inputs and leaves linked-native qualification
to the transaction plan.

```sh
python3 -B srcSEP/validation/physics/a6_stage12_reference.py --output NEW_RECEIPT.json
```

[Source](a6_stage12_reference.py) ·
[A6 closure proposal](A6_IMPLEMENTATION_CLOSURE_PROPOSAL.md)

## Bastille Day upstream wave amplification

The 15 July 2000 proposal compares ACE magnetic excess at 0.066 AU and SOHO proton attenuation at 0.110 AU upstream of the shock. Current inputs support conditional intervals only. The observed ACE-to-SOHO lag rejects the published ACE/Wind planar normal. Wind lies within a broad set of allowed directions. The five-cutoff sweep shows that the chosen harmonic limit sets the apparent upper bound on frozen proton attenuation. The proposed kinetic calibration injects at the shock and measures attenuation between two interior exposures. A steady check reproduces the source-placement effect. The finite-age transport error and uncertainty from downstream return still need separate bounds. The wave precision budget covers all seven tube fields. Seven ambient Fourier bins leave the wave-precision scenarios unresolved. Shock obliquity, the plasma density used for wave propagation and the transfer of far-upstream turbulence into the comparison windows all enter the uncertainty budget. The manual preflight verifies the archive hashes and reports coverage, geometry and finite-age sizing. [Proposal and reopening criteria](BASTILLE_20000715_OBSERVATIONAL_VALIDATION_PROPOSAL.md) · [Manual preflight](bastille_20000715_preflight.py)

The [single-field-line pilot](BASTILLE_SINGLE_LINE_PILOT.md) evolves the
agreed historical incoming spectrum with the Track A and resolved Track B
kernels in parallel. Both run live and frozen waves. The pilot reports the
ACE magnetic trace and SOHO HSTOF proton comparisons under the same
one-branch and shock-source assumptions.

The [28 h Parker precursor pilot](BASTILLE_PARKER_PILOT.md) uses four spatial
MPI ranks and compares 13 HSTOF energy channels in each upstream exposure.
Its prescribed-diffusion extension covers 0.10 MeV to 3 GeV and compares
the same HSTOF-calibrated source with GOES-8 EPS and ACE/SIS proton fluxes.
GOES-8 HEPAD finite bands provide high-energy context. The extrapolated
source substantially underpredicts the GOES and ACE peaks. [Run and data provenance](BASTILLE_PARKER_PILOT.md#radiation-energy-extension-and-goes-8ace-comparison)

The [evolving shock source proposal](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md)
describes how to use the AMPS moving front, finite acceleration time, escape
and adiabatic transport before comparing the two turbulence models again.
The [local sizing calculation](bastille_shock_source_sizing.cpp) evaluates
the existing shock jump, source slope and diffusion kernels at fixed upstream
conditions. The [escape calculation](bastille_escape_sizing.py) compares the
upstream flux with the earlier release spectrum at a common age limit and
checks the particle and energy budgets by independent quadrature. The
[return calculation](bastille_return_sizing.py) separates pulse survival
from density at an observer under first-return deletion. The proposed
event run requires two-way transport across the shock layer and a check
that changing the numerical interface preserves the calibration signals.
Section 10 gives the reproduction commands. The pilot observations and
source audit are archived in
`/data/vtenishe/sep_validation_data/bastille_day/radiation-pilot-v1/`.
The [implementation record](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md)
describes the verified planar transport, event admission and remaining
work for the native moving-shock calculation.
The [Sun-to-1 AU Parker proposal](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md)
sets out the native coupling, event inputs, observer operators and
particle-comparison criteria for external review.

The [four-rank moving-shock pilot proposal](BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md)
specifies a conditional spherical front, the remaining native development,
the controls and the figures needed to distinguish high-energy production
from arrival at 1 AU. Its [front sizing inputs](bastille_moving_shock/conditional.event)
exposed missing and misclassified weak fast jumps before the solver repair.
The [implementation record](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work)
reports the repaired front and the one- and four-rank material replay.
The [revision 3 design record](bastille_moving_shock/pilot_design_v1_review3.json) specifies
nominal P3 transport and the field, density and height variants. Reproduce
the seven front histories with [§9](BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#9-reproduce-the-proposal-sizing-today).
Keep sensitivity reports model-only and require independent P3 selection
before any nominal overlay. This diagnostic has no particle history or event verdict.

The [particle scattering and return proposal](../../PARTICLE_SCATTERING.md)
specifies the proposed input switch and downstream transport. It includes
reproducible estimates of return from trial boundaries and a run sequence
to test how much downstream volume each energy channel requires.
Its [boundary tests](../../PARTICLE_SCATTERING.md#domain-decision-before-the-native-campaign)
separate the two deciding comparisons from the short-domain diagnostics.
The [original design](bastille_moving_shock/pilot_design_v1_review1.json) and
[revision 2](bastille_moving_shock/pilot_design_v1.json) remain at their previous paths.

The conditional [full-domain tube pilot](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-tube-grid-pilot)
advances acceleration, upstream Parker diffusion, downstream storage and
smooth-flow work using the frozen front. The registered `bastille-moving-tube`
check exercises both terminal closures. The pilot compares shock timing
with archived ACE and SOHO ramps. Particle-flux validation requires the
supported event geometry and coupled transport described above.

The [proposal for continued injection beyond 1 AU](BASTILLE_BEYOND_1AU_SHOCK_INJECTION_PROPOSAL.md)
uses ACE, Wind and NEAR to constrain the extended front. It pairs continued
injection with a no-new-seed run on the same extended shock and sheath to
measure the 1 AU contribution of protons born after passage.

The [low-corona onset proposal](BASTILLE_CORONAL_ONSET_PROPOSAL.md)
compares five-minute GOES-8 and GOES-10 measurements with the original
shock activation and particle histories. It proposes a 09:00 UTC start
on 14 July, a front reconstructed from coronal data, and focused transport
for the prompt arrivals. The [diagnostic](bastille_moving_shock/inspect_coronal_onset.py)
replays both front histories and checks the trial plasma at the early and
late radio onset times. It flags changes of sampling cell at a rise, a peak
or the start of a near-peak plateau. It uses archived particle histories
and injects no particles. Section 8 explains how to extract the diagnostic
and its results from the review PDF.

## Bastille Day coronal development

The [LASCO reconstruction working paper](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md)
documents the image clocks, front inversion, magnetic backgrounds, particle
experiment and observed spectra for 14 July 2000. The fitted interval begins
after the measured high-energy rise. The [continuous shock campaign
proposal](BASTILLE_CONTINUOUS_SHOCK_CAMPAIGN_PROPOSAL.md) separates the
early source, continued shock work, new injection, transport and wave feedback
in prospective controls. Neither document establishes event validation.

The [implementation proposal for streams A–D](BASTILLE_ABCD_IMPLEMENTATION_PROPOSAL_v1.md)
specifies the shared interfaces, numerical checks and sequence of releases.
Its [review worksheet](BASTILLE_ABCD_REVIEW_WORKSHEET_v1.csv) separates the
decision to develop each component from the decision to run a campaign.
Both are review drafts. The proposed matched-source input is not runnable yet.
The [development record for streams A–D](BASTILLE_ABCD_DEVELOPMENT.md)
links the implementation checks, earlier history replays, later C3 rim
candidates and the limits of the local sheath and matched accelerator.
The [front and sheath recommendation](BASTILLE_FRONT_AND_SHEATH_RECOMMENDATION.md)
checks where the late front could still be visible and proposes a joint
test of the shock trajectory and the plasma carrying the earlier protons.
The [first front and sheath results](BASTILLE_FRONT_AND_SHEATH_DEVELOPMENT.md)
compare two optical edge methods and verify the downstream mass inventory
against analytic and evolved piston solutions.
The [controlled continuation results](BASTILLE_CONTINUATION_DEVELOPMENT.md)
verify a common restart for the passive and two active particle histories.
The [piston shock readback](BASTILLE_CANDIDATE_PISTON.md#shock-state-readback-at-a-common-radius)
quantifies the sensitivity of the shock states to spatial stencils and
the time-step bound. The [earlier sheath comparison](BASTILLE_PISTON_PREHISTORY.md)
measures the consequences of retaining already swept plasma across the
last fitted C3 position.
The [independent reconstruction assessment](../../test/event_2000_07_14/INDEPENDENT_RECONSTRUCTION.md)
documents the public MHD visualization coverage, the parent simulation
identifier and the constraints available from native Wind/WAVES spectra.
The [compression tracks](BASTILLE_COMPRESSION_TRACKS.md) follow each
viscous region through the earlier-start piston matrix and check the
local fast branch with independent centroid speeds and jump residuals.
The [external constraints](../../test/event_2000_07_14/BASTILLE_EXTERNAL_CONSTRAINTS.md)
document Cassini receive-time support, the bounded CCMC archive inventory
and a direct brightness comparison for the trial piston profiles.
The [coupled Parker runs](BASTILLE_PISTON_SEP.md) use the evolving piston
profiles to distinguish passive transport, continued work and fresh
injection under the prescribed outer-accelerator hypothesis.
The [planar MHD verification](BASTILLE_PLANAR_MHD.md) tests conservation
and shock convergence against independent traveling states. The
[angular sheath calculation](BASTILLE_PISTON_CAP_COLUMNS.md) integrates
the carried plasma and flow over a candidate surface. The
[shock transport controls](BASTILLE_PISTON_SEP.md#shock-work-and-spatial-controls)
separate compression work from the change in scattering. Use the
[four-stream replay](BASTILLE_CONTINUATION_DEVELOPMENT.md#conservative-shock-angular-sheath-and-particle-controls)
to select the paired radio and numerical tests.

| Stage | Implementation and evidence |
|---|---|
| C1 observational inputs | The versioned coronal supplement retains original source bytes, timing conventions, and input coverage. Its preparation receipt distinguishes source assets from quantities that still require calibration or reconstruction. [Event preparation](../../test/event_2000_07_14/README.md) |
| C2 coronal background | The native probe checks the WSO–Wind PFSS candidate and an analytic control for fast-shock and plasma-frequency support. The imaging packet pins calibrated LASCO total brightness and pre-eruption polarimetry. Physical admission still requires an independent coronal density inversion and radio-source localization. [C2 replay](../../test/event_2000_07_14/README.md#c2-conditional-coronal-background) |
| C3 finite front | The provider accepts a prescribed HCI finite cap with tabulated apex motion over the PFSS–Parker background. Tests use the production normal-speed, plasma-frame jump and material-line intersection paths. The LASCO projection screen records the geometric ambiguity of the three catalog edge picks. [Projection replay](../../test/event_2000_07_14/README.md#c3-lasco-projection-screen) |
| C4 field-line transport | The smooth Parker operator uses the same immutable material background for tracing, face motion, diffusion, and tube volume. It crosses the PFSS–Parker join and records escape, precipitation, and momentum work at material or fixed-radius ends. Tests use a conditional open tube and manufactured conservation cases. |
| C7 spacecraft sampling | The radial Bastille pilot integrates reconstructed intensity over five-minute windows. It splits quadrature at moving faces and shock passage, and records the covered time and fluence on each side. Exterior mesh counts 56, 113, and 227 change the faces traversed by the observer. The historical one-cell sampler remains available for comparison. |

The C4 adapter consumes a qualified smooth interval and positive parallel
diffusion coefficients. Fixed-radius histories can specify a
`FixedCoronalRezone` reference mesh and a bound on chord-volume changes.
The adapter remaps each momentum bin before a material face can reach
a cap. The repeated-remap test covers 180 seconds and replays a checkpoint
in a fresh four-rank process. This checks the accepted mesh and densities
through restart. The event's moving shock and sheath require the
reconstructed background and the active shock stages.

Run the registered checks from the AMPS root.

```sh
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-coronal.XXXXXXXX")
MAKEFLAGS=-j4 /usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
    --output-dir "$out" --only bastille-coronal-inputs --only bastille-coronal-transport \
    --only bastille-coronal-background --only bastille-spacecraft-observer \
    --only bastille-observer-comparison --only bastille-finite-cap \
    --only bastille-front-projection --only bastille-lasco-continuation \
    --only bastille-finite-age-return
```

The C7 solver reads `observer.txt` from the pilot event directory. Put
`c7-v1 113` on its single line to select the 113-cell exterior grid. Use the
historical radial pre-passage deck with a stop strictly before the 1 AU jump.
Use `c7-v2 56` in the historical radial continuation to record passage.
The v2 sampler reconstructs one-sided profiles with a shared diffusive trace
at the shock and preserves the number represented by the central cell.
The solver writes `observer-exposures.csv` with elapsed endpoints relative to
14 July 2000 10:45:48 UTC, covered seconds, and differential intensity per MeV
averaged over the covered part of each exposure. Supported empty intervals
contribute zero event excess. Coverage before the front input begins is absent.
V2 writes two additional durations and two fluences per energy bin. The
durations sum to the covered seconds. The fluences sum to the integrated
model intensity per cm² sr MeV.

The comparison command folds the covered model spectra into nominal EPS
differential bands and integral thresholds and reads the original GOES-8 and
GOES-10 tags separately. Supply the model hash and the pin for the admitted
NOAA manifest. The default reports the observed tags and model exposure means
in separate CSVs. Pairing requires complete identical intervals. The ideal
energy-band fold and virtual observer support descriptive comparisons.
Spacecraft directional response and coronal event validation remain open.

For the pinned GOES-8 and GOES-10 July 2000 products, the native five-minute
tag marks the start of the nominal exposure. The audit compares uncorrected
P3 and P7 against five successive one-minute averages at offsets from −5
to +5 minutes. It checks the eruption rise and the following day's passage
window separately. In all eight checks, zero offset had the smallest median
absolute log ratio. The next smallest was at least five times larger.
A shared nominal window still leaves sub-exposure weights and instrument
response unresolved. [NOAA averaging guide](https://prod-01-alb-www-swpc.woc.noaa.gov/sites/default/files/images/u2/Usr_guide.pdf#page=12)

```sh
d=srcSEP/validation/physics/bastille_moving_shock
run=$(mktemp -d "$PWD/test_output/srcSEP/bastille-c7.XXXXXXXX")
MAKEFLAGS=-j4 /usr/bin/python3 -B "$d/check_observer.py" "$run/pilot" --early
spectrum="$run/pilot/exterior-227/observer-exposures.csv"
spectrum_sha256=$(/usr/bin/python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["observer_exposures_sha256"])' \
    "$run/pilot/exterior-227/observer-receipt.json")
manifest="$PWD/test_output/srcSEP/bastille-48h.dkZytiN0/observations/admitted/SHA256SUMS"
manifest_sha256=4b7f1a74dffbaa66318b5af675cd53b3533dcdbfcb5203dba3ac96219925d2a3
/usr/bin/python3 -B "$d/compare_observer_exposures.py" "$spectrum" "$run/goes" \
    --spectrum-sha256 "$spectrum_sha256" --observations "$manifest" "$manifest_sha256"
```

To pair these July 2000 products, supply `--timing-assets "$timing"` to
the comparison command. The comparison reruns the audit on the exact archive
bytes before using the start convention. Create the timing asset directory
with the following bounded downloads.

```sh
timing=$(mktemp -d "$PWD/test_output/srcSEP/goes-timing.XXXXXXXX")
noaa=https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07
for sat in 08 10; do
    url="$noaa/goes$sat/csv/g${sat}_eps_1m_20000701_20000731.csv"
    curl -fsSL --range 0-65535 --max-filesize 150000 "$url" -o "$timing/first-$sat.csv"
    curl -fsSL --range 2350000-2799999 --max-filesize 500000 "$url" -o "$timing/event-$sat.csv"
done
/usr/bin/python3 -B "$d/audit_goes_eps_timing.py" "$timing" "$manifest" "$manifest_sha256" \
    > "$timing/timing-receipt.json"
```

### Bastille Day curved detector and archive exposure inventory

The read-only curved observer accepts corresponding material faces and a
spacecraft trajectory in HCI metres over one prescribed interval. It uses
the outward radial intersection of the spacecraft radius with the traced
polyline and bounds its separation from the instrument over each panel.
Two crossings of the same face inside a step are possible. The observer
solves the quadratic crossing condition, splits the time integration
at both roots and keeps the fluence and covered duration on each side
of a physical barrier. Missing support produces partial coverage.

The sampler also supports the midpoint trace of a diffusive shock cell.
The [moving curved-tube continuation](BASTILLE_CURVED_CONTINUATION.md)
tests that trace with an analytic passage, shared solver checkpoints,
and a controlled count response.

The reconstruction preserves the mean per cell using constant area within
each chord. The faces and instrument move affinely over a supplied interval.
A caller supplies independently admitted geometry and splits at ephemeris,
ownership, rezone and instrument changes. Interpolation of the curve, metric
and time-dependent spectral state still needs convergence tests on the
event history. The existing radial pilot and its output schema are retained.

The exposure inventory uses only the archive and timing inputs. It records
the corrected GOES EPS channels, the native HEPAD tags and the hourly
ACE SIS integral channels. The optional pinned NOAA ranges admit nominal
EPS start times. HEPAD exposure edges remain unresolved and the ACE 15 July
17:00–18:00 UTC fill remains explicit. SOHO HSTOF and Wind 3DP are listed
with the source and the response or exposure dependencies. Every row
requiring an absolute detector prediction remains SKIP pending live time,
response and modeled spacecraft connectivity. The variable-response
reference integrates only declared live intervals and requires simultaneous
coverage of the directional intensity and effective area.

```sh
d=srcSEP/validation/physics/bastille_moving_shock
work=$(mktemp -d "$PWD/test_output/srcSEP/bastille-observer-inventory.XXXXXXXX")
/usr/bin/python3 -B "$d/observation_inventory.py" "$work/inventory" --timing-assets "$timing"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
    --output-dir "$work/verification" --only bastille-observer-comparison \
    --only bastille-spacecraft-observer
```

The inventory is also usable without the NOAA ranges. In that mode EPS
times are retained as tags without derived exposure endpoints. The
registered fixtures exercise a translating bent line on non-nested meshes,
two crossings of one barrier inside a step, off-tube refusal, real zero
intensity, inventory gaps and changes of acceptance inside a live exposure.

## Measured-tube Solar Orbiter foreshock case

The [qualification fixture](solar_orbiter_20220831_qualification_fixture.json)
pins the reviewed proposal, both companion documents, and the reference inputs.
The [independent reference](solar_orbiter_qualification.py) generates the
stationary proton shell, computes initial work for two wave frames, integrates
moving-face number flux, maps spectral energy to detector frequency, and folds
proton intensity through a supplied response. The [masked MAG estimator](solar_orbiter_wave_observer.py) calibrates the
frequency-domain measurement with the supplied cross-spectrum and actual sample mask. The signed
[interval projection](solar_orbiter_decisions.py) implements the 15 event
decisions given calibrated simultaneous intervals. These are source-level
calculations. The coupled moving-tube simulation and observational scoring
remain open. See the [test instructions](../../test/README.md#solar-orbiter-qualification).

The [finite-time reference](solar_orbiter_joint_continuum.py) evolves the
host-frame population using the two primed kinetic energies as coordinates.
Elastic diffusion keeps the firing branch's primed energy fixed. Its
mean magnetic work is minus half the associated plasma-frame kinetic
work. A reflecting resonance boundary carries zero flux. Report the
uncertainty of each branch and of their signed sum under refinement,
because the two branch contributions can partly cancel. The compiled
marked-history and first-exit tests check sample-path chronology and
pitch diffusion separately from this continuum calculation.

The [live reference](solar_orbiter_joint_live.py) apportions that signed
work over the resonant wavenumber bins. Each host interval advances the
same particle population in fixed spectra, then attempts to publish its
candidate magnetic energies together. A paired run holds both spectra
fixed. Their difference in decoded particle work measures feedback in
joules at the declared host step. Independent spatial and temporal
refinement precede any comparison with the finite-particle solver.

The [31 August 2022 case design](SOLAR_ORBITER_20220831_PARKER_FORESHOCK_PLAN.md)
uses the proposed upstream SEP–wave signatures to select a Solar Orbiter
shock. It selects a measured non-Parker tube, a downstream-constrained moving
shock source, matched frozen-wave controls, and separate four-spectrum and
legacy resolved comparisons with proton and magnetic-field observations.
The particle family uses outward-view intensity, its inner/outer contrast
and a co-primary low/high-energy ratio where both proton channels qualify.
The design calls for source-history and focusing sensitivity, a one-branch
controlled milestone, and two-branch native exchange for the event. The
proposed scientific thresholds require owner agreement before precision sizing.
Later ESA instrument kernels resolve the SIS aperture mapping and EPT polar-view
labels. Angular spreading still requires calibrated pitch discrimination.
MAG interference covers the ramp and downstream source window. The proposal
records separate gates for mean vectors, wave spectra and the externally
supplied upper-sideband continuum. The coupled event remains `SKIP` because
the ambient, jump and source windows lack guide-admitted PAS records. The
screen records the six mode transitions, all three RPW masks and the EAS
quality metadata. RPW density awaits a ruling on upstream probe saturation.
The two SIS and four EPT views agree with the signed CDF mount vectors and
the minute-by-minute product RTN projections. The proposal links its
[observational blockers table](SOLAR_ORBITER_20220831_PARKER_FORESHOCK_PLAN.md#observational-blockers-and-affected-rows), the per-block screening receipt
and the [pinned mission file inventory](solar_orbiter_20220831_sources.tsv).
Use the [downloader](download_solar_orbiter_20220831.py) and [geometry screen](screen_solar_orbiter_20220831.py)
to reproduce the data package and its preliminary geometry checks.

The [model qualification proposal for independent review](SOLAR_ORBITER_20220831_MODEL_QUALIFICATION_PROPOSAL.md)
sets out the native one-branch comparison, the two-wave-frame exchange
decision, and the moving-shock tests that both models need before event use.
The [two-branch generator review](TWO_BRANCH_MARKED_GENERATOR_REVIEW.md)
records the finite-time failure of the independently remeshed jump rule,
the approved stationary common-grid prototype, its finite-weight feedback
bias and the remaining requirements for a native two-branch mover.

## Finite-wave shared-cell verification

The [Phase A4 plan](A4_SHARED_WAVES_PLAN.md) defines two-branch Lorentz
rebuilds, one magnetic debit per event, the shared-bin energy and
pseudomomentum ledgers, and residual optical depths in plasma-frame time.
The independent planning model in `a4_shared_waves_reference.py` supplies
the G1 occupation lattice and small G2/G3 event trees. The A4.8a freezer
derives the F-gap and F-edge values, pitch and momentum moments, shared-bin
precision regressions, F-ulp inputs, and FWE20 keys. Regenerate both files
with the following command.

```sh
python3 -B srcSEP/validation/physics/freeze_a4_shared_waves.py \
  --routine-header /tmp/sep_finite_wave_a4_frozen.h \
  --routine-record /tmp/a4_routine_reference.json
```

Compare both outputs with the checked-in header and record. The routine
callbacks verify the record and derivation inputs by SHA-256. Reference
calculations require NumPy, SciPy and mpmath. FWE22 needs a separate
A4.8b freeze with the independent W1 cumulant expansion,
exact small-`N` calibration and target-size pilot and preflight described
in the plan. The cumulants integrate the occupation-vector jump generator
with `eps = 1/N`, and the count simulator samples its independent rates.
Both reference implementations build without AMPS. To reproduce the
reference qualification in a new evidence directory:

```sh
w1=$(mktemp -d /tmp/sep-w1-reference.XXXXXX)
c++ -std=c++11 -O3 -shared -fPIC srcSEP/validation/physics/a4_w1_cumulants.cpp \
  -o "$w1/cumulants.so"
c++ -std=c++11 -O3 -shared -fPIC -fopenmp srcSEP/validation/physics/a4_w1_counts.cpp \
  -o "$w1/counts.so"
OPENBLAS_NUM_THREADS=1 python3 -B srcSEP/validation/physics/freeze_a4_w1.py \
  --attempt 2 \
  --cumulants "$w1/cumulants.so" --counts "$w1/counts.so" --evidence "$w1/evidence" \
  --qualified-header "$w1/sep_finite_wave_a4_w1_frozen.h"
```

The program calibrates separate constants for each checkpoint and checks the
local order, the held-out `N = 8` remainder against the `N = 4–7` fit, and
strict ordering of the computed terms at `N = 32` and `N = 128`. It then
uses disjoint attempt-2 streams at `alpha = 2.5e-10`. Run a new attempt
in a fresh evidence directory to preserve existing histograms and decisions.
`a4_w1_rejected_calibration.json` is the archived attempt-1 receipt.
The accepted attempt-2 evidence is committed in
[`a4_w1_reference/`](a4_w1_reference/README.md), with its provenance and
checksums. FWE22 runs from it in the long routine.
The compiled A4.8b deck binds accepted derivations and evidence files by
SHA-256, and the standalone and linked FWE22 callbacks verify those files
before scoring. The independent reference is scored against the expansion
with the checkpoint allowance in the plan. The engine is scored against the
exact small-size law and frozen finite-size ensembles with their specified
six-standard-error bounds. The Extended source runner verifies the frozen
reference and stops after the first failed layout. Check
[STATUS.md](../../STATUS.md) for the latest
result and preserved evidence. The source and MPI run commands are in the
[test guide](../../test/README.md#phase-a4-shared-cells).

## Warm parallel dispersion study

These tools verify controlled wave-physics references: linear parallel
proton–electron Maxwellian dispersion and finite-time relativistic Lorentz
response in prescribed circular waves. They do not set production domain
limits, adopt an amplitude cutoff, infer missing plasma temperatures, or perform
observational validation. The nonlinear particle/wave,
background-work, reflection, cascade and moving-tube contracts remain separate.

[FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md)
records the separate CP05/Q04 finite-budget collision derivation and proposed
independent benchmarks. It is a design, not an implemented finite-reservoir
solver: fixed-W versus constrained drift, positivity, sharp spectral
interfaces, finite-weight noise, combined event timing and physical versus
canonical momentum must all be resolved before production qualification.

[SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
tracks four-spectrum qualification from the stopped benchmarks through the
native particle–wave transaction. Its [legacy validation gates](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#65-independent-legacy-validation-and-exit-gates)
cover independent tests of the integrated and wave-number-resolved two-wave
model, followed by a matched comparison with the four-spectrum model.
The [B6 implementation plan](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md) gives
the first gate's resonance, rate-normalization and energy-exchange checks,
including two reproducible orbits that distinguish the native bin rules.
The [B7 transport plan](B7_LEGACY_WAVE_TRANSPORT_PLAN.md) follows the
signed B6 handoff through the native grid projection, wave fluxes and
ownership checks. The [B8 rate plan](B8_LEGACY_PARTICLE_RATES_PLAN.md)
follows weighted mover intervals through the signed source and energy
readback. Each plan can be implemented and tested directly on B6.
The [B9 exchange and feedback plan](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md)
uses both results. It specifies the single-recipient energy transaction,
the scattering and allocation decisions for a finite ensemble, and
separate integrated and resolved native closure gates.
The [B9 remaining development proposal](B9_REMAINING_DEVELOPMENT_PROPOSAL.md)
describes the qualification code for both representations, including
the precision study, finite-population reference, refusal bounds and
scored runner. The [B9 development anchor](b9_feedback_development_anchor.json)
pins the archive inputs and the development reductions.
The [B10 workflow and restart plan](B10_LEGACY_WORKFLOW_RESTART_PLAN.md)
traces the stationary geometry owner, pitch state, residual optical depth
and wave ledgers through a fresh-process restart in each representation.
Its three roles compare a continuous run with a writer that saves and
continues and a reader that resumes from the same cut. Section 1 records
the project owner's 2026-12-02 approval of all six design decisions and
the save-and-continue test.
The [B11 physical benchmark plan](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md)
specifies how to compare native initial wave growth, damping, particle
streaming and exchanged energy against an independent kinetic solution.
It records separate representation prerequisites, a pilot discrepancy
gate, measured-cost planning, and independent frozen-wave work checks.
The coupled score uses signed work in joules. A shared fine wave grid
quantifies each storage model's approximation.
The powered campaign and cascade dispositions require recorded owner
decisions.
The [B11 reference implementation](b11_legacy_benchmark_reference.py)
integrates the same weak-form power in wavenumber and pitch and checks
the normalization against B6. Its wall-inclusive nodal mesh evolves
conservative pitch counts and magnetic energies in host time. The
[versioned fixture](b11_legacy_benchmark_fixture.json) sets the
short and weekly development matrices.
The [source receipt](b11_legacy_benchmark_reference.json) records the
unrounded anchors and hashes. The weekly comparison uses one pitch mesh
across the nested 128-, 256- and 512-bin wave grids. It reports sensitivity
to pitch refinement and compares the live and frozen arm work with the
[archived B9 pilot extract](b11_b9_archive_anchor.json).
The implicit weekly integrator uses the sparse Jacobian of the pitch and
wave currents. The nightly source suite compares it with the explicit
integrator on the nonlinear resolved history.
The [B12 paired comparison plan](B12_PAIRED_MODEL_COMPARISON_PLAN.md)
specifies a common proton shell, how to sum four-spectrum helicities on the
legacy physical band, and how to compare signed particle work with the
independent prediction for each model. It proposes wave-number-resolved
legacy storage first and integrated storage second. The paired native
scores await stationary four-spectrum admission, including thermal
inputs and domain limits, and the corresponding independent verdicts.
The plan derives the integrated feedback discrepancy from onset,
sets a sizing rule for early energy or work cuts, and proposes a
two-hour weekly limit with the powered paired row skipped pending
feasibility. The [B12 sizing receipt](b12_paired_sizing_receipt.json)
records the B11 values and source hashes alongside the onset quadrature.
The [paired reference](b12_paired_reference.py) solves the one-branch
pitch equation on a common mesh with both native wave grids represented.
The [B12 fixture](b12_paired_model_fixture.json) pins source inputs and
records the unresolved native prerequisites. Reproduce the source
checks with `make -C srcSEP test-b12-paired-models`.
The [B12 native comparison proposal](B12_NATIVE_COMPARISON_PROPOSAL.md)
identifies the accepted B9 scope, recommends the thermal state and first
scored observables, and specifies the remaining linked work for each pairing.
The [native deck](b12_native_deck.json) binds the proposed schedules,
proton/electron temperatures, onset margin and refusal gates. The warm
Maxwellian and finite-amplitude Lorentz checks in
[`b12_native_domain.py`](b12_native_domain.py) measure the departure from
parallel nondispersive, small-amplitude assumptions at the seed. The
[matched early-mesh receipt](b12_early_mesh_sizing.json) pins the 25 s
legacy reference and the common continuous mesh histories.
The fixed-key B controls exercise the actual stationary host operator
with the waves held fixed. They separately check exchange kinematics
and the reservoir that holds the wave energies constant.
The [stationary slab demonstrator](B12_STATIONARY_SLAB_DEMONSTRATOR.md)
compares both compiled kernels over 2,400 s in a controlled one-branch
plasma. Its governing forward equation, common input and numerical
sensitivity are recorded with the spectral and streaming comparisons.
The [B6 spectrum proposal](B6_LEGACY_SPECTRUM_PROPOSAL.md) specifies a
published spatial slab shape and proposed finite support for the controlled
deck, with separate nondispersive source tests per branch, grid-invariance
calculations, and coverage of the full 1 AU model.
The [B6 candidate contract](B6_LEGACY_TWO_WAVE_CONTRACT.md) gives the
v1 signed-harmonic average and finite-band reference. The review requires
a physical spectrum independent of the numerical grid, matched initial
bin weights, and separate finite-time and harmonic-closure checks. In the
candidate's wave frame `μ_* = −η Ω_p/(γ v k)`. The resonance integral
weights `∂F/∂μ` at that root by `v³(1−μ_*²)|μ_*|`. The scalar
`Γᴱ` is the fractional energy rate in s⁻¹. The v1 receipt is the
grid-normalized power-law baseline. The slab receipt projects the
same signed rate on `S(k)=[1+(kℓ)²]^(-5/6)`, normalized over the
specified physical band in linear k. The slab reference uses
`m_p=1.67262192369e−27 kg`, `q_p=1.602176565e−19 C` and `ρ=n m_p`.
The original v1 and the historical wave-kernel diagnostic retain the
legacy AMU mass and rounded charge. For each clipped bin, `s_j`
is its fraction of the branch magnetic energy and `Γᴱ_j` is the
`S(k)`-weighted rate within it. The integrated candidate solves
`dE_B/dt = E_B Σ_j s_j Γᴱ_j`. The resolved candidate solves
`dE_B,j/dt = E_B,j Γᴱ_j` independently in each bin. The energy
ledger fixture requires `Σ_i w_i ΔK_i + 2 Σ_j ΔE_B,j = 0`.

From the AMPS root, reproduce a separate receipt and verify the checked-in
candidate with the Python 3 standard library.

```sh
python3 -B srcSEP/validation/physics/b6_legacy_reference.py generate --receipt /tmp/b6-review-candidate.json
python3 -B srcSEP/validation/physics/b6_legacy_slab_reference.py generate --receipt /tmp/b6-slab-candidate.json
make -C srcSEP test-b6-legacy-reference
```

Use a fresh receipt path for generation. Verification recomputes the
values and checks the fixture and generator SHA-256 hashes in the
[v1 receipt](b6_legacy_candidate.json) and
[slab receipt](b6_legacy_slab_candidate.json). The source gate checks
finite-bin integrals against independent log-wavenumber quadrature,
binary64 support edges, wave-frame pitch moments and the magnetic energy
ledger. The slab receipt additionally checks the two signed histories,
grid invariance, the equal-harmonic history gap and the matched-moment
estimator counterexample. Its signed relaxation budget flattens each
connected resonant pitch interval at fixed wave-frame momentum and leaves
the central gap untouched. The resulting magnetic gain is `4.77737e−4 J`
for the 1 J monoenergetic shell. The finite-time histories hold the particle
distribution and its rates fixed and exercise only the wave operator.
The native witness observes the production
queue, historical source and coefficient readback in a controlled host.
Its run instructions and interpretation are in the
[test README](../../test/README.md#b6-legacy-two-wave-physics-reference-and-native-witness).

The [closure receipt](b6_legacy_closure_candidate.json) adds a smooth
finite-speed source and an independent pitch-diffusion energy moment.
It verifies exact frame and clock transformations, a two-cell exposure,
weight and volume scaling, spectral-edge classification, and the
speed-reconstruction error envelope. Its single-recipient oracle covers
signed capacity, open and closed endpoints, binary64 neighbors, and the
signed face flux of a translated characteristic. Generate to a fresh
path with `python3 -B srcSEP/validation/physics/b6_legacy_closure_reference.py generate --receipt /tmp/b6-closure.json`.
The read-only `test-b6-legacy-reference` target checks all three receipts.
[Implemented equations](B6_LEGACY_TWO_WAVE_CONTRACT.md#6-implemented-closure-reference)

FWE01–FWE03 exercise the independent stopped references and numerical
harness. The FWE03 absolute time can be recomputed with
`python3 -B srcSEP/validation/physics/recompute_fwe03_exit_time.py` from the
repository root with `mpmath` installed. The plan and development status
record the evidence and scope of each qualified phase. [Status](../../STATUS.md)

The A3 contract specifies FWE10–FWE16 for sharp k-bin interfaces, empty bands,
and the 90-degree gap. The independent fixture and reference header is
reproduced by `python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py`
with `mpmath`. Before writing the header, the script checks both represented
transfers at every FWE14 source stencil against the signed SI ledgers and the
two-mark RNG contract. The earlier parameter survey in
`a3_two_bin_interface_reference.py` also needs `numpy` and runs a slower
smooth-edge calculation. [A3 plan](A3_TWO_BIN_INTERFACE_PLAN.md)

The source-owned finite-amplitude experiment is documented in
[FINITE_AMPLITUDE_RESPONSE_STUDY.md](FINITE_AMPLITUDE_RESPONSE_STUDY.md).
It reuses the same equilibrium/constants helper, adds explicit monoenergetic
particle/wave controls, independently compares Lorentz orbits with finite-time
unperturbed response, and separates orbit/phase/mode/representation errors.
Its default action prepares only; trajectory runs are opt-in. Neither a
single-wave variance nor a mixture of separate single-wave experiments is
reported as a Markov diffusion coefficient. Its bounded gate is
`srcSEP/test/run_finite_amplitude_study_tests.sh`.

`controlled_ep_maxwellian_baseline.json` records both temperatures and densities
explicitly. Its ambient n/B/T values are documented in the SWCME defaults; its
Maxwellian distributions are controlled-study inputs. The production
`ProtonOnly` thermodynamic closure does not establish an electron distribution
or downstream electron temperature. All numerical constants are explicit;
the file does not assert identity with every compiled AMPS constant set.

## Prepare without calculating roots

From the repository root:

```sh
python3 srcSEP/validation/physics/run_warm_parallel_study.py \
  --case srcSEP/validation/physics/controlled_ep_maxwellian_baseline.json \
  --output-directory /tmp/sep-warm-prepared --prepare-only
```

Preparation compiles `export_wave_grid.cpp` against the actual
`ResolveCenteredLogGrid` API. The native default is 128 logarithmic centers
from 1e-8 to 1e-2 m^-1, with geometric half-width outer edges. Native doubles
are retained as hexadecimal strings. Explicit fresh-study grids can use
`--grid N FIRST_CENTER LAST_CENTER`; this never resizes or remaps live arrays.

The output includes raw input bytes, requested decimal coordinates, native
grid/coordinate mapping, source archives and hashes, compiler identity, and
`protocol.json`. The default `native-grid` sampling uses actual native double
values. `--sampling nominal-grid` uses the high-precision geometric reference
grid of the recorded configured decimal bounds. Their differences remain
separate from frequency numerical errors. `--sampling explicit-kdi
--points-json FILE` accepts an explicit ordered decimal-string list without
claiming association with native bins. Grid sampling also accepts recorded
`--points-json` values, but verifies their exact decimal rounding to the
declared grid; it does not apply a physical comparison tolerance.

The capture uses the production value API under the recorded exporter compiler
and flags. It is not a live PIC-state dump. Binding a study to a particular
running application additionally requires its resolved configuration and actual
snapshot grid; this standalone tool does not claim that production binding.

Archived inputs and sources are immutable. Choose a fresh output directory for
a new invocation. Generated artifacts, temporary compiler tools
and calculation outputs belong outside the source tree.

## Explicit calculation or import

Calculation is intentionally opt-in and can be slow:

```sh
python3 srcSEP/validation/physics/run_warm_parallel_study.py \
  --case srcSEP/validation/physics/controlled_ep_maxwellian_baseline.json \
  --output-directory /tmp/sep-warm-calculated --run --plot
```

`--helicities Right` or `Left` can select one study branch. `--digits` and
`--verification-digits` control numerical convergence, with defaults 40 and 70.
The exact solver command, raw requested points, solver implementation and input
hashes are recorded. Numerical root isolation is a refined winding/integral
check, not an interval-arithmetic proof or full global mode-family certificate.
Unresolved numerical damping remains unavailable; it is not replaced with zero.

Existing studies can be verified and plotted without solving any roots:

```sh
python3 srcSEP/validation/physics/run_warm_parallel_study.py \
  --case /path/to/archived/raw-input.json \
  --output-directory /tmp/sep-warm-imported \
  --sampling nominal-grid --points-json /path/to/archived/requested-points.json \
  --import-studies /path/to/right.json /path/to/left.json --plot
```

Import requires the exact raw-input hash, current solver-source hash and actual
implementation archive, numerical settings, requested coordinate spellings,
reported-coordinate agreement within the declared numeric serialization bound,
complete requested row coverage, and nonoverlapping helicities. It preserves
raw input studies byte-for-byte. A changed solver requires reviewed regeneration
or execution of the archived protocol, rather than relabeling old evidence.

Exit 0 means prepared, or evaluated with all requested roots numerically
resolved. Exit 1 means an evaluated study retains explicit `UNRESOLVED` rows.
Exit 2 means protocol/input/provenance failure. No unresolved result selects a
physical cutoff, permits interpolation over an unknown interval, or enables
production. A numerical failure retains its reason.

## Plotting and interpretation

```sh
python3 srcSEP/validation/physics/plot_warm_parallel_study.py \
  --study /path/to/study.json --output-prefix /tmp/sep-warm-figure
```

The source-owned plotter produces PNG, PDF and a `.plot.json` provenance record.
`--plot` executes the pinned content-addressed plotter archive, then verifies
its actual source and study hashes. That plotter is standalone: copying the
bundle does not require importing mutable sibling scripts from the checkout.
`protocol.json` records both the original absolute solver command and portable
`calculation_command_relative` / `plot_command_relative` argument lists, run
with the bundle as working directory under the recorded dependency versions.
Replaying the calculation remains an explicit slow action; plotting existing
evidence calculates no new roots.
Labels use the study's actual input quantities. Explicit unresolved rows break
curves; missing rows are rejected. Damping below numerical resolution is omitted,
and exact zero error is omitted from logarithmic error panels without adding a
floor. The 1%, 5%, and 10% lines are reference percentages, not adopted budgets.
Positive values outside Matplotlib's floating-point range produce an explicit
error instead of underflowing to zero or disappearing. The reported frequency
convergence estimate is not a separately certified per-point error bar for the
group derivative or Hermitian response.
Sampling brackets never bridge an unresolved row and are not interpolated
cutoffs. For strongly damped roots, the Hermitian response is not an exact
conserved wave energy and the real group derivative need not be an energy speed.

Dependencies: Python, mpmath and a C++11 compiler for preparation/calculation;
Matplotlib only for plotting. No external dataset or network call is required.
Run bounded mathematical and protocol checks with:

```sh
srcSEP/test/run_warm_parallel_study_tests.sh
```

The susceptibility and weak-damping response use the primary
[NHDS description](https://verscharen.com/papers/NHDS.pdf),
[author susceptibility implementation](https://github.com/danielver02/NHDS/blob/master/src/suscep.f90),
and [author wave-energy implementation](https://github.com/danielver02/NHDS/blob/master/src/waveenergy.f90).
The Landau-contour and cold-limit tests are independent of the production MHD
and scattering kernels. Manufactured protocol records test software handling
only and are never scientific reference solutions.
