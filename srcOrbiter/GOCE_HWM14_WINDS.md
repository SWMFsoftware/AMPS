# GOCE neutral-wind sensitivity with HWM14

The GOCE baseline atmosphere corotates with Earth. This study evaluates
NRL HWM14 horizontal winds at all 50 archived two-orbit epochs and
prepares paired AMPS runs at the established quarter-arc anchors 013
and 038. The input uses the existing collisionless DRIA wall at 400 K
and energy accommodation 0.82. HWM14 provides a climatological
perturbation. It contains earlier GOCE cross-track winds in its fit and
is not an independent observation of this arc. [Drob et al. (2015)](https://doi.org/10.1002/2014EA000089).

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
- **The native altitude datum remains unresolved.** The NRL release
  describes altitude in km and explicitly names geodetic latitude
  and longitude, without a vertical reference. NASA CCMC and the
  ISO 14222:2022 annex also omit the vertical convention. The MathWorks
  wrapper documents geopotential height. A separate archived wrapper
  uses WGS84 coordinates. These usages do not establish the original
  NRL datum. Require `--altitude` when preparing the AMPS cases.
  [NASA CCMC HWM14 record](https://ccmc.gsfc.nasa.gov/models/HWM14~2014/) ·
  [ISO 14222:2022, Annex A.6](https://previewnorm.com/iso/ISO%2014222-2022%20PDF.pdf#page=20) ·
  [MathWorks HWM14 interface](https://www.mathworks.com/help/aerotbx/ug/atmoshwm.html) ·
  [Archived WGS84 example](https://github.com/lgpedersen/hwm14/blob/master/hwm14.m).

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
and the existing study launcher for MPI. The comparison uses Matplotlib.
Preserve the full study output and provenance together.
[WGS84 input design](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/final-inputs/design.json) ·
[WGS84 reproduction log](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/final-input-reproduction.log).
