# Bastille Day matched shock development

The implementation covers the absorbing benchmarks in §§5.3–5.4 and the
isotropic finite-volume transport and algebraic partition in §5.5 of the
[time-dependent shock proposal](BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md).
The shared solver also accepts a tube metric with beginning and ending
cell volumes, face areas and relative velocities, and smooth plasma
divergence. An offline admission tool checks the measurements and records
the inputs still needed for a Bastille Day run.

## Shared physics

- The absorbing accelerator evaluates the stationary profile and signed
  boundary current. It evolves finite-age proton cohorts under a sequence
  of frozen shock states with separate upstream loss, downstream loss,
  retained energy and work. Each cohort keeps its age and energy history.
  [Interface](../../../src/models/sep_coronal_cme/include/sep_coronal_cme/absorbing_shock_accelerator.h)
- The planar transport evolves finite-volume proton number per metre in
  each momentum bin. The spatial flux is fitted to the integrated normal
  diffusion resistance. Pressure work is represented by the conservative
  momentum flux at the shock cell. All interior spatial faces permit
  either current sign. Remote spatial exits and the top momentum exit
  each have their own number and energy ledger. [Interface](../../../src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h)
- Backward Euler advances the coupled spatial and momentum equations for
  one frozen step. The upwind momentum flux allows a low-to-high momentum
  solve. A Schur complement passes a single signed current across the
  selected partition face of the same mesh. This choice tests the
  proposed contiguous finite-volume partition. The mesh is stationary
  in the planar shock frame. One step returns a candidate state and
  diagnostics, with no partial publication on a rejected input.
- The tube entry point uses volumetric particle density with the supplied
  metric and retains the normal shock area in the momentum jump.
  It applies smooth-flow cooling or compression as a conservative
  logarithmic momentum remap. The ledger records its signed work and
  both momentum-boundary losses separately. The supplied geometry controls
  this solve. A moving-front adapter and native first-passage exchange
  still require linked implementation and verification.

## Running the checks

From the AMPS root, run the registered shared-library and data checks.

```sh
MAKEFLAGS=-j4 python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/bastille-matched-check \
  --only bastille-absorbing-accelerator --only bastille-matched-plane \
  --only bastille-event-preparation
```

Choose a fresh output directory to retain previous evidence. The
`sep-bastille-shock-development` runner executes these checks in the
long routine. The individual shared-library targets are
`test-absorbing-shock-accelerator` and `test-matched-shock-transport`
under `src/models/sep_coronal_cme`. The latter executable takes an
individual case ID or `--all`.

| Case | Independent check | Limit |
|---|---|---|
| BDAY-P01 | Steady interface current from a prescribed Neumann solution for escape, inflow and zero net current | Normalized error ≤ 10⁻⁸ |
| BDAY-P02 | Ledger closure and comparison to one-domain solution during a timed seed pulse, changing diffusion and two-way flux | Residual ≤ 10⁻⁸, relative integrated state difference ≤ 10⁻¹² |
| BDAY-P03 | Convergence of the steady shock slope to the test-particle compression prediction and of shock work to the independent pressure integral | Fine slope error < 0.006, fine relative work error < 1%, both ≤ 40% of coarse error |
| BDAY-P04 | Convergence of a pulse to cell-integrated Gaussian advection and diffusion in the exterior | Fine L1 error ≤ 0.015 and ≤ 40% of coarse error |
| BDAY-P05 | Steady spatial profile from independent optical-depth integration across the variable diffusion layer | Absolute normalized profile error ≤ 10⁻⁷ |
| BDAY-P06 | Transient spherical diffusion of a radial pulse against the cell integral of the exact heat solution for radius times density | Fine L1 error ≤ 0.02 and ≤ 40% of coarse error |
| BDAY-P07 | Exact logarithmic-bin shift, dilution in a growing material cell and separately counted low-momentum exit | Number and relative smooth-work errors < 10⁻¹⁰ |
| BDAY-P08 | Spatially varying diffusion resistance | Agreement with the manufactured finite-volume solution |
| BDAY-P09 | Rezone a fixed volume | Exact constant state and conservative overlap |
| BDAY-P10 | Fit the terminal absorbing flux for a moving downstream face | Relative terminal-flux error < 10⁻¹² and reject a zero resistance |
| BDAY-P11 | Split the seed energy and mark the first compression-driven crossing of a momentum face | Relative work and crossing errors < 10⁻¹² and no marked-particle contribution above the selected face |

SINT23 also exercises the production Parker increment and absorbing bridge
on fixed detector cells for three drift signs. It compares against the
integrated killed Gaussian and separately requires an endpoint-only
control to fail. This covers the one-way deletion control. The §5.5
finite-age acceleration and escape comparison still requires a second
transient solution of the near-shock layer and direction-resolved return.

The updated registered development run passed 17 checks (four absorbing,
seven transport and six event preparation) on the working tree based on
revision `21ecfac2c7a3e09747a9c6d5af5d1038d2629e23` with
GNU C++ 9.4. The pressure-work error was 0.180% at the fine momentum
resolution. The largest scaled ledger error in the partition comparison
was $9.1\times10^{-17}$. The five planar cases also passed combined
ASan/UBSan with leak detection disabled in the sandbox. The coronal
compatibility suite reported 229 PASS and three campaign-evidence SKIPs.
The follow-up tube checks gave a fine spherical pulse error of 0.544% and
closed the manufactured cooling case to arithmetic precision. They exercise
the supplied metric without claiming native layer–particle coupling.

The event reader verifies 56 entries across the two pinned manifests and
reports the nominal exposure masks. The reconstructed ACE–SOHO lag is
61–107 s. A trial Wind plane predicts 97.8 s. The bracket alone leaves
a range of admissible normals. [Offline preparation](../../test/event_2000_07_14/prepare_event.py)

## Native and observational gates

### Moving-shock geometry and remaining transport work

The shared MHD solver now isolates the regular fast branch in the
connected positive-pressure interval on the upstream side of the
normal Alfvén pole. It solves in the tangential field amplification,
removing the identity root algebraically. The downstream readback
requires super-Alfvénic, subfast inflow. Near a switch-on limit the
transverse flux can be a tiny difference between large transverse
operands. The residual check allows their arithmetic roundoff. Very
high-beta Cartesian cases with unrepresentable transverse stress
continue to fail the existing compatibility test. Exactly parallel
states use the regular gas-dynamic solution where the ordering admits
it. A separate degenerate switch-on solution remains unsupported.

`BDAY-RH01–02` cover the nominal first hour and the seven conditional
front histories. The material replay `BDAY-G01`, `BDAY-G04` and
`BDAY-G05` uses the reduced application's magnetic tracer, plasma
advection, front intersection and swept-proton rate. One and four ranks
completed identical geometry tables through 100,272 s. There are 646
vertices, 1,648 solved fast-shock cuts and 25 subfast cuts. The virtual
observer is a radial crossing of the same material line at 1 AU.
The diagnostic seed supply at the nominal trial efficiency falls from
`1.108e15` protons per second per weber at one hour to `3.386e14` at
the terminal cut. Compression rises from 1.418 to 3.641 over the
same endpoints. These quantities characterize the driving front.
The time-dependent accelerated spectrum and observer intensity require
the transport solution.

The shared tube step now accepts per-momentum spatial diffusion
resistances and supports conservative rezoning at a fixed epoch and
volume. `BDAY-P08` tests spatially varying diffusion against a
manufactured finite-volume solution. `BDAY-P09` tests conservative
overlap and rejects a change of physical volume in the remap.

The combined registered run returned 54 PASS, 0 FAIL, 0 ERROR and
0 SKIP. The coronal compatibility suite separately returned 229 PASS
and three campaign-evidence SKIPs. The conditional geometry test ran
in about 90 s with one rank and 84 s with four ranks on the review host.
These timings cover geometry alone.

From the repository root, with the scientific Python dependencies and
local MPI rank communication available, reproduce this part of the proposal.

```sh
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-verify.XXXXXXXX")
MAKEFLAGS=-j6 python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out/run" --only bastille-absorbing-accelerator \
  --only bastille-matched-plane --only bastille-regular-front \
  --only bastille-material-line --only bastille-event-preparation \
  --only standalone-core-integration
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/plot_line_geometry.py \
  "$out/run/bastille-material-line" "$out/moving-shock-geometry"
```

The full-domain transient driver described below supplies an initial grid
calculation with an equatorial virtual observer. The coupled pilot still
requires the independent transient reference, native two-way handoff,
substep chronology, work and restart state, and verified instrument operators.
The previous fixed-spectrum calculation uses a different boundary.
The event archive passes its integrity check. P3 and its model–data
comparison remain SKIP while the independent event inputs and the
particle transport gates are incomplete. The geometry-only arrival
check retains ACE at 14:16:19–14:16:35 UTC and SOHO at
14:17:36–14:18:06 UTC on 15 July 2000. The conditional 1 AU end time
of 14:37 UTC is imposed via the terrestrial proxy. The observed
ACE-to-SOHO lag of 61–107 s is compatible with the 97.8 s Wind-plane
projection. The 244.7 s radial plane and −38.6 s ACE/Wind plane
predictions lie outside that bracket. The test uses timing metadata.

The planar solver provides a full-domain reference for testing the
moving-line implementation. AMPS still needs a transaction that puts
the shock layer and exterior in the same accepted step. Each transfer
must carry its particle identity, physical time, momentum, weight and
remaining substep. Verify interface sweep, native observer responses
and conservation before enabling calibration. The focused path needs
directional matching, including the downstream return check. Include
layer and in-flight transfers in MPI publication, checkpoint/restart,
rollback and sampling. Track A and Track B must each qualify live and
frozen wave operation under the resulting moving source and material
history.

The native preparation seam is the material interval in
[`main_lib.cpp`](../../main_lib.cpp#L1429). The
[shock boundary](../../reduced_shock_boundary.cpp#L264) deletes a
downstream or returning record under the current authority. Use the
first-passage time in the matched path to finish the step under the new
owner. The [reduced background adapter](../../adapters/reduced_shock_background_adapter.cpp#L152)
requires a separate physical downstream volume. The
[physics checkpoint](../../physics_checkpoint.cpp#L452) and
[legacy coupling guard](../../legacy_b9_exchange.cpp#L73) also require
extended qualification for moving sources with local wave evolution.

Event admission is **SKIP**. Preparation requires an independently
constrained shock trajectory, July 2000 open magnetic field geometry and
observer states in the common inertial frame, and a supported plasma
history. Absolute calibration also requires the full HSTOF exposure and
response and the interface-stability check. The wave comparison needs a
bound on transfer of the ambient measurements to the scored flux tube.
These conditions apply to the event data/model comparison in the
proposal, alongside its separate criteria for observational validation.

## Moving tube grid pilot

The [driver](bastille_moving_shock/tube_pilot.cpp) consumes the AMPS front,
wind and magnetic field. At each physical interval it constructs moving
volumes and face velocities, the downstream cap from revision 3, smooth
flow divergence and diffusion resistance on both sides of the shock.
It uses the shared `AdvanceTubeShock` update for the whole domain. The
equatorial upstream coordinate is radius, with magnetic projection in
the volume and flux. The downstream coordinate is jump-tangent arclength.
The observer samples the finite-volume density at the virtual 1 AU
intersection. The piecewise constant reconstruction produces small jumps
when the observer changes cells. Their contribution remains in the
refinement error. The spectrum uses a plasma-frame isotropic projection
and the hourly-edge spectra are snapshots.

The seed calculation uses the fixed fraction of swept protons and splits
the birth energy between adjacent momentum representatives. Compression
is evaluated at the moving shock, and a smooth conservative remap accounts
for expansion or compression away from the jump. The driver logs terminal
losses, seed power, shock work and smooth-flow work. A separate initially
empty tracer distribution marks first shock-driven crossings of each
threshold by capturing weight at the relevant face in log momentum. It
leaves the intensity solution and its energy ledger independent of those
diagnostic exits.

The matrix retains all three lengths, both end conditions and the three
full histories. The `production` suite adds marked histories at the two
deciding comparisons and baseline. Select its numerical refinement
explicitly with `--production-refinement`. Four local workers
are independent whole-history processes. The overlap with native Parker
particle transport, MPI transaction, restart, downstream material age,
2 AU upstream truncation and omitted downstream returns still need
qualification. Grid refinement provides a numerical sensitivity, and a
second independent full transient solution is needed for the reference
accuracy gate. The trial yield and prescribed coefficients come from the
sealed revision 3 inputs. Use the controls to examine model sensitivity.

```bash
pilot=srcSEP/validation/physics/bastille_moving_shock
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-grid.XXXXXXXX")
MAKEFLAGS=-j6 /usr/bin/python3 -B "$pilot/run_tube_pilot.py" "$out/matrix" \
  --suite matrix --jobs 4
MAKEFLAGS=-j6 /usr/bin/python3 -B "$pilot/run_tube_pilot.py" "$out/production" \
  --suite production --jobs 4
MPLCONFIGDIR="$out/mpl" /usr/bin/python3 -B "$pilot/plot_tube_pilot.py" "$out/production"
```

`BDAY-T01` runs the two end conditions through the first hour, checks
their distinct terminal losses, conservation, the test-particle power
screen and the marked counts. It is part of the weekly Bash/Python
orchestrator entry `bastille-moving-tube`. The full matrix reports
conditional sizing against the 1% boundary allowances. It publishes
point differences and refinement shifts alongside the archived timing
data. The archive's response and the supported P3 front and sheath still
control particle comparisons, so the stored exposure series has status
SKIP for observational scoring.

### 15 December pilot results

The 18 baseline histories and three refined nominal histories reached
100,272 s. They passed the independent recount of exported ledgers.
The worst accepted interval residual was $1.70\times10^{-13}$, and
the maximum seed-plus-shock-work fraction was 0.0564% of incident
kinetic power. This is below the 1% test-particle screen.

The 30 s and 128-bin-per-decade nominal variants give the following changes
in the late 1 AU flux relative to full-length zero-gradient outflow.

| Threshold | Full absorbing | Half-length zero-gradient |
|---|---:|---:|
| >10 MeV | −1.76% | −0.91% |
| >30 MeV | −8.60% | −3.06% |
| >100 MeV | −26.80% | −6.38% |

The first comparison exceeds 1% in all three bands. Changing from the
60 s to the 30 s grid also changes the late full-length >100 MeV intensity
from $2.10\times10^{-4}$ to $1.34\times10^{-4}$ pfu. These sizing
results leave the nominal particle trends unresolved under the proposal's
boundary and numerical requirements.

The coarse marked histories have their maximum >100 MeV first-crossing
rate in the step ending 14 July at 14:02 UTC in all three downstream
settings. In the nominal run the rate is $6.14\times10^{11}$ and
$3.56\times10^7$ protons s⁻¹ Wb⁻¹ averaged over the early and late hours.
These are conditional production estimates. Refinement of the first-crossing
times and the omitted-tail bound are still needed for a qualified decline.
The refined marking process was terminated before completing the late
interval. A separate run of all three coarse marked histories completed
and reproduced their CSV files byte for byte.

The archive check verified 56 entries. The observed ACE-to-SOHO delay is
61–107 s. The Wind plane predicts 97.8 s, the radial plane predicts 244.7 s
and the ACE/Wind plane predicts −38.6 s. The GOES-8 EPS log changes over the
two declared hours are +1.341 above 10 MeV and −1.636 above 100 MeV. The
archive receipt publishes those observed changes with their timestamps.

The final registered run produced 54 PASS. The matrix and tracer cases
also retain their inputs, parameters, source hashes, logs, numerical
outputs and plot products under the local campaign directory. Keep the
conditional pilot and P3 calibration and scoring decisions distinct.

### Forty-eight-hour source-off continuation

The `decay` suite appends 48 hours to the pinned 100,272 s moving-shock
history. The original front accelerates particles until its 1 AU arrival
proxy at 14:37 UTC on 15 July. The continuation ends at 14:37 UTC on
17 July. The model then has a fixed equatorial Parker tube spanning
0.5 to 2 AU in radius, with a 1 AU observer. The full-length outflow case,
the full-length absorbing case and the half-length outflow case supply
three different particle inventories at the switch. The coarse full-length
outflow history provides a numerical sensitivity.

The transfer reverses the radial mesh indexing and projects the retained
downstream tangent onto radius. Each spatial and momentum cell carries
its number and kinetic energy into the new tube. The added inner cells
start empty. No energy change is applied during the transfer. During
the continuation, the equatorial Parker field and wind are evaluated at
their final supported epoch. The conservative tube operator advances
with zero injection and zero shock compression. The prescribed diffusivity
is $\kappa_\parallel=v\lambda_\parallel/3$, and the smooth momentum equation
is $d\ln p/dt=-\nabla\cdot\mathbf U/3$. The inner boundary has zero imposed
external SEP density. The outer boundary allows outward wind advection
with zero diffusive gradient. A proton can cross 1 AU repeatedly while
it remains in the domain. The new tail isolates the decay of the existing
population under these assumptions. A physical account of continued shock
injection, sheath and ejecta transport, and self-excited waves still requires
the supported event and native coupling work packages.

The registered `BDAY-T02` test checks the source-off handoff on both short
boundary-control histories. The campaign recounts the number and energy
ledger across every passive step, starting from the last active inventory.
The comparison verifies that the nominal pre-switch history matches the
archived history byte for byte. It independently reconstructs the hourly
threshold intensities from the per-step ledger and verifies each archive
input before comparison. NOAA's monthly GOES-8 and GOES-10 EPS and HEPAD
files provide the extended samples. The CSV distinguishes the active-shock
hours, the transition hour, and the complete source-off hours. All model
intensities use the original trial seed yield. The band operator uses
nominal bounds, with no detector response calculation or background fit.
The HEPAD channels are uncorrected context and ACE data, when available,
retain their native gaps. Formal validation remains **SKIP**.

```sh
pilot=srcSEP/validation/physics/bastille_moving_shock
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-48h.XXXXXXXX")
MAKEFLAGS=-j6 /usr/bin/python3 -B "$pilot/run_tube_pilot.py" "$out/matrix" \
  --suite decay --passive-hours 48 --jobs 4
```

Then run `compare_decay.py` with the matrix directory, the original grid
pilot's `results.json`, the observation manifest and its SHA-256 digest,
and a separate output directory. Optional pinned `--event-context`,
`--particle-supplement` and `--additional-supplement` manifests add ACE
EPAM, SOHO EPHIN and ERNE, Wind APE-B and 3DP, and SAMPEX PET spectra.
The extended comparison preserves the archive exposure lengths and the
instrument-specific ramp cuts. The hourly model curve and partial-exposure
observations share an hour label and retain their respective averaging
windows. The EPHIN annual product can be decoded through 17 July by
extending the date selector with the original status and energy screens.
The comparison writes four pre-passage and four source-off spectrum panels,
plus a CSV for all complete UTC hours. Use `--all-spectra` for a multipage
PDF with a spectrum panel for each complete UTC hour.

### Hourly GOES-8 and ACE comparison

The exploratory overlay replays the frozen 30 s nominal grid case and
adds a time-integrated spectrum at the unchanged 1 AU radius. The driver
writes complete UTC hour means with the optional final CSV output argument.
The comparison script requires the archived model history's exact hash
and verifies the hourly band integrals against the original endpoint
intensity time series before reading the observations.

Use corrected GOES-8 EPS differential bands from 0.6–500 MeV. The archive
description sets P3 at 9–15 MeV. The long label instead gives 8.7–14.5 MeV.
The CSV includes the alternative band integral. GOES-8 HEPAD nominal
350–700 MeV bands provide uncorrected high-energy context. ACE/SIS supplies
integral intensities above 10 and 30 MeV for six complete hours on 14 July.
The later gaps are retained. ACE/EPAM LEMS30 measures differential ion
intensities from 0.047–4.75 MeV. Those markers provide lower-energy context
under the archive time tags and carry no modeled proton residual.

The plots use the trial yield in absolute units and nominal channel
bounds. The event geometry, detector response, and downstream sensitivity
conditions for P3 remain open. Treat the overlays as exploratory.
The plotter writes every joined hour to CSV and shows four selected
hours spanning the rise, event maximum conditions and the later comparison.
The included rise plot uses both cumulative thresholds and disjoint
bands. A stated fraction of each modeled peak defines each diagnostic rise
time. The finite-volume Parker diffusion equation has early tails and the
first nonzero intensity should never define an arrival.

Bamert et al. published SOHO/HSTOF proton spectra for three 90-minute
windows on 15 July. The [checked-in comparison documentation](BASTILLE_PARKER_PILOT.md#hourly-spectra-at-soho)
describes how to read the markers. SOHO/ERNE and EPHIN offer independent
energy-resolved measurements for this event. The event comparison in
[Doran and Dalla, Fig. 6](https://knowledge.lancashire.ac.uk/id/eprint/14984/1/SOLA-D-16-00081_accepted_7Jul2016.pdf#page=15)
also shows Wind proton channels. Inspect ERNE status and EPHIN onset
coverage before using their time series. [ERNE export documentation](https://export.srl.utu.fi/export_data_description.txt)
The exploratory overlay reads the pinned GOES and ACE bundle.

### Additional near-Earth particle spectra

The comparison script accepts two optional manifest and SHA-256 pairs.
The first supplement adds SOHO/EPHIN, SOHO/ERNE LED and HED, and Wind
APE-B to the differential plot. The second adds GOES-10 EPS, Wind 3DP
SST Open, and the SAMPEX/PET six-second proton product within the
archived polar-cap intervals. Their energy labels and fluxes retain the
archive definitions. Wind 3DP is plotted at the native energy centers
using the median of valid samples in the UTC hour. Its downloaded
omnidirectional product supplies no band widths or exposure durations.
The other added instruments use exposure means where available. EPHIN
records with accumulation times longer than one minute are retained in
the source archive and excluded from the hour aggregate because they
overlap neighboring measurements. SAMPEX uses channel-group flag zero
and includes only complete six-second exposures within both the hour
and the polar-cap pass. Hollow colored points identify less than 59
minutes of exposure. The data table records the number of native samples,
exposure seconds, and available statistical and systematic uncertainties.

The comparison is diagnostic. Wind and SAMPEX supply geometry-dependent
context at their native UTC times. The additional bands receive no
instrument-response residual or yield refit. The observed gaps and
the frozen model's hourly intensities remain explicit. The IMP-8 browser
export and Caltech event-integrated fluence remain archive context until
their zeros and time windows can be interpreted for a matching operator.

With the frozen replay, matrix directory, and two manifests available,
run the following command. The new output path keeps the original
spectra and plots available for reproduction. NumPy and cdflib are
required for the optional Wind and SAMPEX products.

```bash
python3 -B srcSEP/validation/physics/bastille_moving_shock/compare_hourly_spectra.py \
  "$replay" "$matrix" --output "$comparison" \
  --particle-supplement "$soho_manifest" "$soho_manifest_sha256" \
  --additional-supplement "$wind_sampex_goes_manifest" "$wind_sampex_goes_manifest_sha256"
```

## Four-rank fixed-source comparison

The 28-hour fixed-source control can be run while event admission is open.
The existing [pilot commands](BASTILLE_PARKER_PILOT.md#reproduction) produce
the baseline HSTOF spectrum. The [hourly replay](BASTILLE_PARKER_PILOT.md#hourly-spectra-at-soho)
and [radiation extension](BASTILLE_PARKER_PILOT.md#radiation-energy-extension-and-goes-8ace-comparison)
use that baseline. The latter can read the observations directly from the
checksummed event supplement. The comparison uses the prescribed
fixed-spectrum shock and nominal instrument energy bands.

With the radiation replay completed, point the trend plotter to its result
directory and give it a fresh output path.

```sh
python3 -B srcSEP/validation/physics/plot_bastille_goes_trends.py \
  test_output/srcSEP/bastille-parker-radiation-replay \
  --output test_output/srcSEP/bastille-parker-trend-figures
```

The plotter checks that both model and data have twelve original exposures
in each of the two specified hours. It writes PNG and PDF figures and the
actual hourly means, with a receipt identifying the control and its inputs.
The replayed $>100$ MeV flux increased by about 49% across those hours.
GOES-8 measured a decrease of about 81%. The corrected P3 comparison stays
SKIP until the native handoff and independently supported event geometry
and plasma history become available.
