# First development batch for Bastille Day streams A–D

17 December 2026. Source base 66433137b57328619a24c44728076248d7e29284 with local development. The [implementation proposal](BASTILLE_ABCD_IMPLEMENTATION_PROPOSAL_v1.md) defines the release gates.

| Stream | Implemented and tested in this batch | Remaining dependency |
|---|---|---|
| A.1 | Optional v1.4 continuation knots in the existing finite-cap provider. It preserves the old PCHIP table and matches position and normal speed at the join. It checks the interior speed and ambient support before accepting a suffix. The analytic midpoint speed was 300 km/s and the join speed was 1,300 km/s. Prefix evaluation agreed exactly. | Associate the later images with the same front, then fit and check a continuation. Build a supported downstream volume and the common checkpoint for R0–R2. |
| B.1 | Verified calibrated C3 frames at 12:17:44.650 and 12:46:27.193 UTC reception. The two running differences each retain 11,731 supported sector-radius samples. Extended Sun-centred SOHO and Earth geometric vectors through 18:10 UTC at one-minute spacing. All 111 original overlapping positions agree exactly for both bodies. | The emitting feature, early coronal plasma and magnetic connectivity still need independent reconstruction. |
| C.3 | The production constant-coefficient Parker step and absorbing bridge agree with the independent finite-time first-passage law. The simultaneous 95% upper error across 36 coordinates was 0.00796 against a 0.01 absolute limit. The infinite-age, reversed-drift and endpoint-only controls were distinguishable. | Test transmission at a physical shock and implement the two-way owner transfer with both sides present. The current test has an absorbing surface. |
| D.2 | Reference folding integrates explicit effective area over energy, pitch cosine and detector live time. The nominal GOES comparison preserves observed rows when model energy coverage is insufficient and reports the actual upper energy integrated in each band. Both archived comparison histories reproduced all original numeric and status fields over 2,064 early and 768 passage pairs. | Acquire product-specific response and viewing geometry. Verify sampling along the curved moving field line. |

## Archived replay

The rebuilt provider reproduced all 80 line and surface tables from the 32 archived geometry scans. All 22 archived particle histories reproduced their spectra and ledgers byte for byte. That gives 124 matching tables. The replays use the archived decks and driver sources in a separate result directory. Reproducing the results from a clean committed source package is a separate release item.
[Geometry and first two particle replays](../../../test_output/srcSEP/bastille-abcd-first-20261217/archive-replay/receipt.json) · [Remaining 20 particle replays](../../../test_output/srcSEP/bastille-abcd-first-20261217/archive-replay/remaining-particle-receipt.json)

## C3 clocks and what can be fit

| C3 exposure reception UTC | Approximate solar UTC using the Sun-centre delay |
|---|---|
| 11:42:06.228 | 11:33:43.337 |
| 12:17:44.650 | 12:09:21.759 |
| 12:46:27.193 | 12:38:04.302 |

The later frames were chosen by native order within the same instrument mode. Their brightness profiles show possible structure on more than one radial scale. The shift accounts for the Sun-centre light time. It preserves the original longitude zero and leaves uncertainty from the emitting depth. The elapsed times from the pinned 09:55 UTC origin and the projected radii must remain distinct. An optical analyst can now compare edges at the two new epochs without substituting a radial point for a measured projected feature. Both profiles and the full later-frame catalog are retained.
[LASCO evidence packet](../../../test_output/srcSEP/bastille-stream-b.roQovLuo/README.md) · [West-sector profiles](../../../test_output/srcSEP/bastille-stream-b.roQovLuo/c3-continuation-west-profiles.png) · [Ephemeris receipt](../../../test_output/srcSEP/bastille-abcd-first-20261217/extended-ephemeris-receipt.json) · [JPL Horizons query documentation](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

## Tests and receipts

Commands from the AMPS root. The prefix-preservation fixture first failed on the old resolver because it had no continuation keys. The tightened fixture isolates each refused input and retains the existing finite-cap cases. The observer fixtures use analytic intensities and apertures as numerical references. The archival comparison still uses documented nominal channels.

```sh
root=test_output/srcSEP
out=$(mktemp -d "$root/bastille-abcd-checks.XXXXXXXX")
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out" --only bastille-finite-cap --only bastille-lasco-continuation \
  --only bastille-finite-age-return --only bastille-observer-comparison
```

The long routine selects these steps and requires their expected case IDs.
The combined run returned 21 PASS, zero FAIL, SKIP or ERROR.
[Registered results](../../../test_output/srcSEP/bastille-abcd-first-20261217/final/run_all_test.json)

All 70 shock-front component checks passed. The material geometry and
coronal transport checks passed all eight cases on the required one- and
four-rank layouts, including rank-independent output and a fresh four-rank
restart. The first MPI attempt could not open sockets inside the sandbox.
The recorded results come from the successful retry with socket access.
[Component log](../../../test_output/srcSEP/bastille-abcd-first-20261217/a-provider-regression/build-and-test.log) · [MPI results](../../../test_output/srcSEP/bastille-abcd-first-20261217/a-mpi/run_all_test.json)

The Stream C receipt gives the compiler, seed, error bounds and elapsed time.
The changed Stream A provider and Stream C first-passage checks passed ASan
and UBSan with LeakSanitizer disabled because the sandbox traces the process.
The Stream D replay log gives the comparison counts.
[Stream A sanitizer log](../../../test_output/srcSEP/bastille-abcd-first-20261217/a-sanitized/verification.log) · [Stream C receipt](../../../test_output/srcSEP/bastille-abcd-c.OmsWtubd/receipt.json) · [Stream D replay](../../../test_output/srcSEP/bastille-stream-d.BHcMN7yd/archive-replay.log) · [Batch output](../../../test_output/srcSEP/bastille-abcd-first-20261217/)

## Status of the first physical release

**SKIP.** The continuation in the verification fixture is manufactured. R0–R2 still need an independently supported post-fit trajectory and a downstream state that can carry the existing particles. The native tabulated cap keeps its existing particle-admission guard. There is no new event result from this batch.

## Second development batch

| Work | Implementation and verification | Remaining work for the physical run |
|---|---|---|
| A.2 material tube | The captured material line now reports no surface, no intersection, unresolved geometry, a subfast connection, or an accepted fast jump. Unavailable provider states propagate as errors. The fixture exercises subfast, fast and disconnected lines and a query outside interval support. | Locate connection changes in time and carry supported material labels through the joined front and observer changes. |
| A.3 sheath | A local parcel is born from the regular MHD jump. Its specified HCI deformation conserves mass and magnetic flux and evolves gas pressure adiabatically. A separate contact and finite lateral/radial support are required at every evaluation. The test compares both magnetic components, mass, entropy and smooth divergence with the analytic affine solution and checks missing support, a folding map and a corrupted jump. | Admit an event contact, flow and scattering history and build the spatial parcel map with ordered non-overlapping volumes. Verify transport and end-condition sensitivity across the supported volume. |
| A.4 branch state | The passive finite-volume branch can prepare the next state and ledger from a named checkpoint and an immutable interval. The one- and four-rank rezone case checks stale input, a one-rank veto, retry and the existing fresh-process resume. | Commit the physical common prefix with the active sheath, particles, sampling and source state. The native particle transaction and active R1/R2 branches remain open. |
| B.2 extended LASCO | Added five C3 frames for seven post-fit exposures through 17:43 UTC reception. A finite-distance projection compares the eight retained cap shapes in native sequence, using two difference backgrounds and two edge stencils. | Associate one front independently across the full interval. Each cap has multiple candidates through 14:25 UTC reception. At 15:19 UTC all candidates in each case lie sunward of the preceding admissible range. |
| C.1–C.2 seed source | The deck separates legacy net release efficiency from matched-tube seed fraction. The seed ledger computes number swept, seed energy and interval and cumulative energy fractions from a projected patch. Native startup exercises reconciliation and refuses an unsupported matched run before allocation. | Wire the matched source into the active mover and checkpoint, qualify seed and return physics and publish the actual cohort and energy ledger. |
| D.1–D.3 observations | The inventory verifies 79 archive files and preserves 12,738 GOES and ACE exposure or native-tag rows. Response folding resolves live-time changes. The curved HCI observer separates shock sides and coverage, including a manufactured 30 s detector trajectory on the moving material mesh. | Bind instrument-specific ephemerides, responses and usable live time to the supported line. |

### Downstream assumptions and observational support

The parcel uses the jump's downstream velocity for ballistic motion of the
centre. It stretches along the birth normal and isotropically in the
transverse plane at separately supplied rates. For stretches $a,b$, the
volume Jacobian is $J=ab^2$, density scales as $J^{-1}$, thermal pressure
as $J^{-\gamma}$, and the normal and tangential field components as
$b^{-2}$ and $(ab)^{-1}$, respectively. The time derivative of $\ln J$
gives the smooth divergence for subsequent comparison with the particle
work calculation. This closure prescribes local motion and has no momentum
or contact solution of its own. The fixture's birth jump at 100,000 s is
from the analytic deck. Its deformation and contact are verification inputs.

The 0.14 AU at ACE and 0.23 AU at NEAR are passage constraints at the
two spacecraft. The Wind S2 to MC2 interval is approximately 14:35–19:00 UTC
on 15 July. These data constrain the sheath in interplanetary space. The
early coronagraph interval still lacks a contact location and expansion
history on the connected patch. The pinned local Wind SWE proton/alpha
extract has no records at S2. The local MFI archive covers the initial
sheath to 16:00 UTC and gives median magnitudes of 10.32 nT at
14:10–14:30, 36.91 nT at 14:40–15:00 and 28.51 nT at 15:40–16:00.
These give a local field check. Density, thermal closure and field
geometry need separate coverage for the downstream model.
[Wind readback and archive hashes](../../../test_output/srcSEP/bastille-abcd-second-20261217/wind-sheath-local-readback.json) · [Mulligan et al. (2001)](https://doi.org/10.1029/2001GL013293) · [Lepping et al. (2001)](https://lweb.cfa.harvard.edu/~jkasper/publications/Kasper-2001-SolPhys-Bastille.pdf)

### Reproduction

Run with a separate fresh output directory per selection. The optics,
observer and source-deck checks are selected in the weekly Bastille Day
routine. Native CLI checks are part of production CLI compatibility.

```sh
root=test_output/srcSEP/bastille-abcd-second-20261217
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$root/optics-observer" --only bastille-front-projection \
  --only bastille-lasco-continuation --only bastille-lasco-rim-screen \
  --only bastille-observer-comparison --only bastille-spacecraft-observer
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$root/source" --only bastille-source-deck --only standalone-core-integration
MAKEFLAGS=-j6 /usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$root/a-mpi" --only bastille-coronal-transport \
  --only bastille-finite-cap --only bastille-material-line
```

The focused selections returned 84 PASS with zero FAIL, ERROR or SKIP
across 15 material and front tests, 36 optics and observer tests and
33 initialization and core tests. The strict coronal transport fixture
used one and four MPI ranks. Its fresh four-rank resume reproduced the
uninterrupted one-rank final state byte for byte. The relative particle
and energy ledger errors were about $7.7\times10^{-17}$ and
$3.5\times10^{-17}$. The first in-sandbox attempt hit the Open MPI socket
restriction and its error log is retained separately. Native CLI
verification had 21 PASS and two inherited scientific SKIPs.
The one-rank transport, local sheath and material observer checks also
passed with the SEP translation units instrumented for ASan and UBSan.
The shared model libraries used the strict release build and leak
detection was disabled for this MPI check.
[Sanitizer log](../../../test_output/srcSEP/bastille-abcd-second-20261217/a-mpi/sanitized.log)

[Extended LASCO method](../../test/event_2000_07_14/LASCO_RIM_SCREEN.md) · [Rim candidates and supported epochs](../../../test_output/srcSEP/bastille-abcd-b2-20261217/rim-candidates.png) · [Observation inventory](../../../test_output/srcSEP/bastille-abcd-d.SZgd8FbT/inventory-v1/inventory.json) · [Material and front tests](../../../test_output/srcSEP/bastille-abcd-second-20261217/a-mpi/run_all_test.json) · [Optics and observer tests](../../../test_output/srcSEP/bastille-abcd-second-20261217/optics-observer/run_all_test.json) · [Seed and startup unit tests](../../../test_output/srcSEP/bastille-abcd-second-20261217/source/run_all_test.json) · [Linked CLI tests](../../../test_output/srcSEP/bastille-c-next/native-cli-mpi/summary.json)

The G1 physical release remains **SKIP**. The LASCO screen is conditional
on the fixed geometries and supported sectors. The available inputs do
not establish a single front continuation or the downstream material
volume. Each remains an independent requirement. The runtime fixture and
archival observer replays are development evidence.
