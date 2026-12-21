# GOCE neutral-wind sensitivity with HWM14

The GOCE baseline atmosphere corotates with Earth. This study evaluates
NRL HWM14 horizontal winds at all 50 archived two-orbit epochs and
prepares paired AMPS runs at the established quarter-arc anchors 013
and 038. The input uses the existing collisionless DRIA wall at 400 K
and energy accommodation 0.82. HWM14 provides a climatological
perturbation. The GOCE cross-track winds used in the model fit cover
2009–2012 and 253–295 km as listed in Table 1. The two-orbit study
uses 28–29 October 2013 and WGS84 heights of 214.76–240.10 km.
[Drob et al. (2015), Table 1](https://doi.org/10.1002/2014EA000089).

## Supported interface

The GOCE driver evaluates one horizontal wind at each archived time
and location, then writes the gas velocity relative to GOCE into a
fixed-inflow AMPS case. The native binary32 case arguments are
seconds since midnight, altitude in km, geodetic latitude and
longitude in degrees, and the current three-hour ap. The date is
encoded separately as the integer YYDDD. The adapter accepts days
1–366, seconds in [0, 86,400), nonnegative altitude, latitude in
[-90°, 90°], longitude in [-180°, 180°] and ap in [0, 400].
These bounds apply after binary32 rounding for the real arguments.
All archived GOCE times meet the bounds, with at most 3.83 ms UTC
rounding. The wind vector has north and east components in m/s.
[NRL release README](https://map.nrl.navy.mil/map/pub/nrl/HWM/HWM14/HWM14_ess224-sup-0002-supinfo/README.txt)
· [Batch adapter](tool/hwm14_points.f90).

## Time, activity and height

- Read the epoch's archived UTC date and fractional seconds since UTC
  midnight. Encode the year and day as YYDDD for the native API.
  Confirm the day, seconds and current 3-hour ap against the archived
  MSIS inputs. The three-hour index comes from the matching definitive
  GFZ record in the half-open UTC bin. The GOCE archive already applied
  the GPS–UTC conversion. Adding the 16 s offset again would shift
  the forcing. All 50 epochs use ap = 0. An alternate UT1 evaluation
  using the archived IERS Earth-orientation series changes the winds
  by less than 0.00023 m/s at both AMPS anchors. At epoch 050, the
  last epoch at midnight UTC, UT1 is still on the previous day. The
  alternate integer day there changes the wind by up to 1.1135 m/s.
  [GFZ index documentation](https://doi.org/10.5880/Kp.0001) ·
  [UT1 sensitivity](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/ut1-sensitivity.json).
- Call the native HWM14 routine serially, first with ap negative to
  obtain quiet winds, then with the supplied ap to obtain total winds.
  A zero ap still includes the model's disturbance at Kp = 0. Avoid
  direct calls to DWM07, which can leave a stale shared latitude
  cache for the following quiet computation. Both outputs are in m/s.
  HWM14's unused F10.7, F10.7A and STL arguments are zero. The native
  arguments and wind outputs use binary32. [NRL package metadata and source hashes](/data/vtenishe/hwm14/README.md).

### Altitude metadata

The NRL release README and Fortran header specify altitude in km.
The quiet model uses the input value directly in its vertical basis
and DWM07 uses it directly in the altitude-dependent cutoff. The
article describes height from ground to exobase and the supplementary
figures label heights in km. The reference driver uses numeric
height profiles. The NASA CCMC Instant Run form also labels its
height range in km and specifies **daily** AP for that service.
The vertical datum of the native NRL model remains unresolved after
reviewing the release, publications, and CCMC and ISO documentation.
[NRL original release](https://map.nrl.navy.mil/map/pub/nrl/HWM/HWM14/)
· [NASA CCMC Instant Run](https://ccmc.gsfc.nasa.gov/instantrun/hwm/)
· [ISO 14222:2022, Annex A.6](https://previewnorm.com/iso/ISO%2014222-2022%20PDF.pdf#page=20)
· [Archived source hashes](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/nrl-metadata.sha256).

MathWorks documents geopotential height for its HWM14 wrapper. The
native NRL executable reproduces eight wind values in the three
published MathWorks examples to 0.000047 m/s when given the same
numeric altitude in km and the corresponding three-hour ap.
This supports the wrapper convention at those input points. A
separate archived wrapper documents WGS84 coordinates. The GOCE
driver therefore requires an explicit `--altitude` choice while the
original NRL vertical reference remains open.
[MathWorks HWM14 interface](https://www.mathworks.com/help/aerotbx/ug/atmoshwm.html)
· [Archived WGS84 example](https://github.com/lgpedersen/hwm14/blob/master/hwm14.m)
· [Numerical comparisons](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/full-profile-check.json).

The track contains two explicitly labeled model evaluations at each
epoch. `wgs84-ellipsoidal` supplies the archived WGS84 ellipsoidal
height directly. `egm96-geopotential-ussa76` first subtracts the EGM96
geoid undulation from the WGS84 height with the pinned PROJ GTX grid.
It then applies the standard spherical geopotential conversion
$H = R_0 z/(R_0+z)$, $R_0=6{,}356{,}766\,\mathrm{m}$, from the
U.S. Standard Atmosphere Eq. 8. Here $z$ is the geometric height
above the geoid. This branch uses the prescribed standard gravity
profile and does not evaluate local geopotential at the spacecraft.
Both branches use the same geodetic latitude and longitude. [PROJ vertical shift](https://proj.org/en/stable/operations/transformations/vgridshift.html) ·
[NGA EGM96 grid description](https://github.com/OSGeo/PROJ-data/blob/master/us_nga/us_nga_README.txt) ·
[U.S. Standard Atmosphere, 1976, p. 3](https://ntrs.nasa.gov/api/citations/19770009539/downloads/19770009539.pdf#page=24).

## Frame and invariants

Use the local east and geodetic north unit vectors constructed in the
same rotating Earth coordinates as the archived orbit velocity. The
horizontal wind vector is $w_E = w_{\rm north}\hat n + w_{\rm east}\hat e$.
The archived EFRF-to-GRF rotation $R_{G\gets E}$ combines the ESA
Earth rotation and spacecraft attitude. The wind perturbation is
$R_{G\gets E} w_E$. The gas velocity relative to GOCE is
$u_G = -R_{G\gets E} v_E + R_{G\gets E} w_E$, with $v_E$ the
spacecraft velocity in rotating Earth coordinates. Both the gas and
spacecraft velocities would acquire the same inertial frame-rate term.
The difference therefore needs only the rotation. The along-track
projection retains the fixed inertial flight direction already
expressed in GRF. [Archived frame verification](STATUS.md#goce-unpowered-descent-flight-preflight).

The driver rejects an improper rotation or an archived baseline that
fails $-R_{G\gets E}v_E=u_{G,0}$ to 2 × 10⁻¹⁰ m/s. Direct tests check
the north/east signs at the equator, the unchanged zero-wind flow,
the addition of a following wind, a reflected rotation and a baseline
with an extra rotation velocity. A separate reconstruction derived
the tangent vectors from the WGS84 ellipsoid gradient at all 100
model inputs. The largest relative velocity discrepancy was
1.861 × 10⁻¹² m/s. [Independent reconstruction](/data/vtenishe/SPACECRAFT_DRAG/AMPS/test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/wind-frame-audit.json).

## Verification and matched runs

- The driver hashes the NRL source, coefficient files, reference output,
  GFZ table, geoid, GOCE archive, mesh, species, launch manifest and AMPS
  executable. It copies the three verified coefficient files to an isolated
  build directory. This avoids the native data routine's read-write open
  mode on the original files. Its reader requires the requested count of
  finite, correctly numbered output rows. HWM14 can exit with code zero
  after reporting a missing coefficient file.
- The native test reproduced all 211 lines and all 740 wind values
  byte for byte. The batch adapter reproduced 72 rounded quiet and
  total components at 18 published input points within 0.0005001 m/s,
  the half-width of the native output rounding with allowance for the
  adapter's text representation. The maximum error was 0.0004996 m/s.
  The 100 GOCE input rows gave identical outputs in forward and reverse
  order. Four offline tests passed. [Inputs and native verification](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/final-inputs/hwm14/build.json) ·
  [Offline tests](test/test_goce_hwm14_winds.py).
- The closure audit exercised all 100 compatible geographical
  reference rows across the six NRL profiles. The batch adapter
  reproduced 400 quiet and total components within 0.0005001 m/s,
  with a maximum difference of 0.0004996 m/s and exact forward/reverse
  agreement. Four native local-time points use seconds beyond a
  UTC day and one native seasonal point uses day zero. The adapter
  also rejected five malformed or out-of-range batches through the
  actual compiled reader.
  [Audit driver](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/full-profile-check.py)
  · [Audit receipt](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/full-profile-check.json).
- The AMPS cases use the archived six-rank M3 executable and match the
  no-wind conditions in density, composition, neutral temperature,
  mesh, wall, characteristic speed, sampling schedule and along-track
  direction. The driver checks the two archived baseline simulations
  and reserves two distinct six-rank seed blocks, 2014600000–2014600011.
  Each comparison uses the final 1000-iteration sample.
- The orbital simulations use each height convention as a declared
  sensitivity control. The wind vectors differ by a median of 6.45 m/s
  and a maximum of 13.29 m/s across the arc. Re-evaluating both tracks
  for the second campaign reproduces the original 100 rows byte for byte.
  [Wind track](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/run/wind-track.json).

| GOCE reference | WGS84 height, km | Alternate geopotential height, km | WGS84 wind north/east, m/s | WGS84 relative speed change, m/s | WGS84 flow turn | Alternate flow turn |
|---|---:|---:|---:|---:|---:|---:|
| 013 | 228.322 | 220.384 | +20.64 / +100.04 | +33.51 | 0.7045° | 0.6398° |
| 038 | 229.176 | 221.197 | +109.30 / +86.49 | +15.39 | 1.0127° | 0.9413° |

The force comparison reports drag area $F\cdot\hat u/(\rho |u|^2/2)$
and deceleration $-F\cdot\hat t/m$ on the fixed inertial flight
axis. The uncertainty is the quadrature sum of conditional sampling
standard deviations for the independently seeded runs. It assumes
independent impacts and excludes atmospheric-model, altitude-convention
and spacecraft-property uncertainties.

### Completed AMPS controls

Both six-rank runs passed the native force and component audit on 18
December 2026. Independent decimal arithmetic reproduced their contrasts
within 10⁻¹² in the reported units. Differences below are the WGS84-height
wind case minus the archived corotation case. The solver took 547.4 and
583.0 s on the two CPU groups.

| Reference | No-wind hits | Wind hits | Effective drag area change, m² | Along-track deceleration change, µm/s² |
|---|---:|---:|---:|---:|
| 013 | 288,493 | 286,826 | −0.06362 ± 0.02181 | −0.08735 ± 0.06337 |
| 038 | 289,475 | 286,507 | −0.09132 ± 0.02214 | −0.21022 ± 0.06259 |

The predicted deceleration decreases by 0.77% and 1.89% at these two
states. The area changes include the effect of the changed inflow
direction and speed on the surface interaction at fixed composition
and temperature. The area normalization uses each case's own dynamic
pressure. These force contrasts apply to the chosen height branch and
the two matched states. [Numerical results](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/run/comparison.csv) ·
[Independent force check](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/independent-force-check.log).

### Matched EGM96 geopotential-height controls

The geopotential-minus-WGS84 wind difference has magnitude 9.263 m/s
at epoch 013 and 9.922 m/s at epoch 038. The corresponding changes
in relative inflow direction between the wind models are 0.0647°
and 0.0714°. The geopotential campaign uses the same six-rank solver,
inflow density, composition and temperature, DRIA wall and sampling
schedule. It uses independent rank seeds 2014700000–2014700011.
The design validates those seeds against both WGS84 wind receipts and
the prior campaign ledgers. [Geopotential campaign design](../test_output/srcOrbiter/goce-hwm14-geopotential-20261218-oli3ySqN/run/design.json).

The comparison uses the final native 1,000-iteration samples.
The two wind-minus-corotation contrasts share a corotation sample
within each epoch. The direct height contrast uses the two wind samples,
with uncertainties added in quadrature under the independent-impact
and independent-seed assumptions.

| Reference | Height contrast | Effective drag area change, m² | Along-track deceleration change, µm/s² |
|---|---|---:|---:|
| 013 | Geopotential − corotation | −0.06345 ± 0.02182 | −0.09405 ± 0.06336 |
| 038 | Geopotential − corotation | −0.08939 ± 0.02212 | −0.20925 ± 0.06254 |
| 013 | Geopotential − WGS84 | +0.00016 ± 0.02168 | −0.00669 ± 0.06323 |
| 038 | Geopotential − WGS84 | +0.00193 ± 0.02194 | +0.00097 ± 0.06216 |

Both geopotential runs passed the native audit of all seven sampling
windows and force components. The final windows recorded 286,980 and
286,235 impacts. The point estimates for the direct height contrasts
are within 0.11 conditional sampling standard deviations of zero
for both observables at both anchors. This study lacks the statistical
resolution to distinguish the two convention effects at these
epochs, and the native HWM14 altitude reference remains unresolved.
[Matched forces](../test_output/srcOrbiter/goce-hwm14-geopotential-20261218-oli3ySqN/comparison/matched-forces.csv)
· [Height contrasts](../test_output/srcOrbiter/goce-hwm14-geopotential-20261218-oli3ySqN/comparison/height-contrasts.csv)
· [Comparison figure](../test_output/srcOrbiter/goce-hwm14-geopotential-20261218-oli3ySqN/comparison/height-contrasts.pdf)
· [Run log](../test_output/srcOrbiter/goce-hwm14-geopotential-20261218-oli3ySqN/run.log).

### Scope of verification

The standalone report now repeats the native AMPS audit on all six
force records before plotting. This binds each force to its selected
inflow, runtime echo, wall parameters, deck, mesh, seven sampling
windows and component sums. A replay reproduced both comparison
tables byte for byte. A temporary copy with the same erroneous
velocity in its final force and force history failed the inflow audit.
[Replayed comparison](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/comparison/comparison-manifest.json)
· [Negative-control receipt](../test_output/srcOrbiter/goce-wind-phase3-closure-E85rRJiZ/force-replay-negative.log).

The integration is verified for the pinned GOCE inputs and the
two declared height conventions. Force sensitivity applies to the
two matched DRIA snapshots, with density, composition and temperature
fixed. All 50 epochs have wind inputs and two have audited force
contrasts. An authoritative NRL altitude reference is still needed
to identify a canonical height branch. Flight validation would use
an independent, calibrated observation arc and an uncertainty
budget for the winds, atmosphere, spacecraft and non-drag forces.

## Reproduction

Run from the AMPS checkout with the archived inputs and a fresh output
directory. The M3 archive supplies the hash-verified solver. The
`--altitude` choice selects the AMPS forcing. Each preparation writes
both wind tracks. The example reruns the geopotential branch, then
compares it with the archived WGS84 and corotation runs.

```bash
data=test_output/srcOrbiter
wgs="$data/goce-hwm14-phase3-20261218-XnROQuuu"
replay=$(mktemp -d "$data/goce-hwm14-replay-XXXXXXXX")
out="$replay/run"
driver=srcOrbiter/tool/goce_hwm14_winds.py
/usr/bin/python3 -B "$driver" prepare "$data/goce-gsi-m3-20261217" "$out" \
  --nrl /data/vtenishe/hwm14/src/HWM14 \
  --gfz /data/vtenishe/goce/raw/gfz-indices/Kp_ap_Ap_SN_F107_since_1932.txt \
  --geoid /usr/share/proj/egm96_15.gtx \
  --altitude egm96-geopotential-ussa76 --first-seed 2014700000 \
  --seed-ledger "$wgs/final-inputs/design.json" \
  --seed-ledger "$wgs/run/design.json" \
  --seed-ledger "$data/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/design.json" \
  --seed-ledger "$data/goce-gsi-d2-20261217-DxeUAnz5/campaign/campaign.json" \
  --seed-ledger "$data/goce-gsi-m2-seeds-20261217/campaign.json" \
  --seed-ledger "$data/goce-stage1-n1-9IMfCTD4/pilot.json" \
  --seed-ledger "$data/goce-drag-inflow-pilot-20261217-J4NV7gl7/run/pilot.json" \
  --seed-ledger "$data/goce-stage1-p2-oxygen-build-V1C0wXqL/endpoint-smoke-200/plan.json"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 6-17 \
  /usr/bin/python3 -B "$driver" run "$out" --lanes 2
/usr/bin/python3 -B "$driver" report "$out"
/usr/bin/python3 -B srcOrbiter/tool/goce_hwm14_compare.py "$wgs/run" "$out" "$replay/comparison"
/usr/bin/python3 -B srcOrbiter/test/test_goce_hwm14_winds.py -v
```

Tooling uses gfortran, Python, NumPy and pyproj for input preparation
and the existing study launcher for MPI. The comparison uses Matplotlib
and `studies/spacecraft_drag/flight/goce_snapshot_compare.py` to replay
the native force audit. It writes the figure in PDF, EPS and 300 dpi PNG.
Preserve the full study output and provenance together.
[WGS84 input design](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/final-inputs/design.json) ·
[WGS84 reproduction log](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/final-input-reproduction.log).

## Two-orbit force extension

The extension uses the verified 100-row wind track and the 50 archived
DRIA corotation baselines. The documented anchor runs provide four
wind results at epochs 013 and 038. The other 96 wind results use the
same six-rank build and 1,575-iteration nominal stopping point. The
solver actually stops when the following 1,000-iteration sampling
window finishes at iteration 2,575. The combined deck interleaves the two
altitude branches and gives each available worker the next case. The
48 new wind pairs start from epoch 001 and exclude those two anchors.
Each run has six unique rank seeds. Corotation and the wind branches
use disjoint seed blocks within and across epochs.

[Arc preparation and launch](tool/goce_hwm14_arc.py)
· [Frozen arc design](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/run/design.json)
· [Launch progress](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/run-local-mpi.log).

The preparer replays the native force and component audit for all 50
corotation cases and the four wind anchor cases. Each wind case retains
the spacecraft mass, density, composition, neutral temperature, mesh,
wall, sampling controls and inertial direction used by its corotation
reference. The AMPS velocity changes according to the archived
HWM14 branch. The Fortran source, coefficients, pinned geoid grid and
wind-track provenance are carried over from the original design and
their recorded hashes are checked on launch and report.

From the checkout, use the following commands to replay the archived
study. `run` holds an exclusive lock while active. Restarting after an
interruption re-audits completed runs with the same solver and deck,
retains any incomplete attempt and continues the queue. Three lanes
require 18 distinct physical cores. Local MPI needs access to the
host's process and socket interfaces for the six-rank runtime probe.

```bash
data=test_output/srcOrbiter
wgs="$data/goce-hwm14-phase3-20261218-XnROQuuu/run"
geopotential="$data/goce-hwm14-geopotential-20261218-oli3ySqN/run"
archive="$data/goce-hwm14-arc-20261219-GkyLcwsY"
replay=$(mktemp -d "$data/goce-hwm14-arc-replay-XXXXXXXX")
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0-17 \
  /usr/bin/python3 -B srcOrbiter/tool/goce_hwm14_arc.py run "$archive/run" --lanes 3
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_hwm14_compare.py \
  "$wgs" "$geopotential" "$replay/comparison" --arc "$archive/run"
```

To regenerate the deck in a new directory, use `goce_hwm14_arc.py
prepare OUTPUT M3 WGS84 GEOPOTENTIAL --first-seed SEED`. The archived
design records the seed-ledger source paths under `source_sha256`.
Pass prior seed ledgers with one `--seed-ledger` argument per manifest.
The two supplied historical wind designs and the M3 campaign ledger
are checked automatically.

The comparison reports force levels and the three paired contrasts in
CSV, PDF and PNG, with one conditional sampling standard deviation per
epoch. The differences between the wind and corotation cases share a
corotation sample. The direct geopotential minus WGS84 difference
uses only the two wind runs and their independent sampling errors.
The complete comparison includes trapezoidal time averages and
independent-epoch sampling uncertainties. For an interim report,
add `--partial` and use a fresh output directory. It plots individual
completed triplets and computes no time averages. These runs estimate
wind sensitivity for the two declared height conventions.

All 96 new runs passed by 06:18 CST on 19 December 2026. The native
audit checked seven windows per run. The final comparison includes
four previously verified wind runs and 50 corotation baselines, for
150 distinct force states. The 96 new runs used 56.73 rank-hours and
took 354.5 s per case on average. The sampled interval spans
10,659.807165 s, from 28 October 2013 21:02:20.192835 UTC to
29 October 2013 00:00:00 UTC.

| Time-weighted contrast | Effective drag area change (m²) | Along-track deceleration change (µm/s²) |
| --- | ---: | ---: |
| WGS84 − corotation | −0.03644 ± 0.00302 | −0.13768 ± 0.01060 |
| Geopotential − corotation | −0.03295 ± 0.00302 | −0.13232 ± 0.01060 |
| Geopotential − WGS84 | +0.00349 ± 0.00301 | +0.00537 ± 0.01056 |

Uncertainties describe one conditional Monte Carlo sampling standard
deviation. The wind perturbation reduces the predicted arc-average
deceleration under both conventions. The direct height contrast is
smaller than its conditional sampling uncertainty for arc-average
deceleration. At individual epochs the height contrast ranges from
−0.11143 to +0.20126 µm/s². The native HWM14 altitude datum remains
unresolved.

The independent vector and covariance calculation recomputed all 150
force rows, 150 paired contrasts and six time means and uncertainties.
Its maximum numerical difference was 7.11 × 10⁻¹⁵ in the reported
units. A second report run reproduced the three CSVs byte for byte.
[Force time series](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/force-timeseries.pdf)
· [Height contrasts](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/height-contrasts.pdf)
· [Arc summary](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/time-average.csv)
· [Independent audit](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/independent-audit.json).
