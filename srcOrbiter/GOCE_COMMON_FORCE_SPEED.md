# GOCE force comparison at a second speed

## Protocol

The [Round 2 spacecraft benchmark](GOCE_COMMON_FORCE.md) matched pure
oxygen CLL inputs at the V5 reservoir speed ratio of five. This Round 3
study uses the existing pure oxygen CLL slab control at speed ratio ten
and 45° to the slab's inward normal. Its signed velocity is
(−5462.9508688412334, 624.33724215328368, 468.25293161496296) m/s in the
original axes. This is a controlled numerical input. The slab's 45°
angle does not describe the spacecraft's incidence.

The isolated oxygen AMPS slab run passed its independent force oracle.
Recompute its reference from the archived inputs and compare four fresh
SPARTA slab trajectories under the earlier slab protocol. Use the
historical slab's once-verified closed surface and the nominal SPARTA
setup in the previous S=5 benchmark. The four SPARTA seeds are
216220001 through 216220004. Screen each signed component against four
combined standard errors and drag against 1.96, comparing SPARTA against
the panel oracle and separately against the archived AMPS slab result.
Retain all checks and require the control to complete with both
comparisons passing before starting the spacecraft trajectories. A
scientific miss is retained and is the end of this registered attempt.

Carry the exact velocity into the common 300-triangle GOCE spacecraft
case. All other dimensional gas and wall settings, geometry, box, mesh,
particle injection target, time step, burn and scoring exposure are
unchanged from the documented Round 2 matched benchmark. The increased
full inward flux increases the statistical weight at the same target
number of injections per move. AMPS and SPARTA both carry the new weight.
This study changes the imposed flow magnitude and the associated
statistical weight. It does not quantify either solver's time-step
convergence. In the archived AMPS build, halving the step at the same
injection target also halves its statistical weight, and the cap on the
sample length prevents an exact split at a 5,148-move burn boundary.

Use eight new single-rank trajectories per solver. AMPS seed
2016210100 + 100i and SPARTA seed 216221100 + 100i are fixed for
i from 0 through 7. Use the same mapping to CPU cores 15–17 as Round 2.
The gas is collisionless. Retain repeated surface impacts. Discard the
first 2,574 moves and score three windows of 1,000 moves in each
trajectory. Audit realized mesh, boundary inputs, step, weight,
sampling, return codes and force and hit ledgers. No seed substitutions
or early stopping are permitted. Preserve attempted histories.

The primary comparison averages the three equal windows per seed and
tests AMPS minus SPARTA with independent seed means. Use the same four
combined-standard-error limit for each Cartesian force component and
1.96 for drag projected onto the signed gas velocity. Give pointwise
95% Welch intervals and corresponding coefficients using 1 m² and the
new dynamic pressure. Report all 16 native audits, including
infrastructure errors, before interpreting the comparison. The
experiment concerns two specified reservoir speeds with a fixed
scattering law. TU Delft lookup and flight validation remain outside
its scope.

## Reproduction

From the AMPS root, verify the previous archive and build with the
documented [Round 2 requirements](GOCE_COMMON_FORCE.md). Use a new output
directory. `prepare` seals the plan, native inputs and analysis before
starting either the slab control or the spacecraft ensemble. The
`run` action qualifies the control, runs the spacecraft trajectories
under the native supervisor lock, then writes a report if all 16
receipts pass readback.

```bash
driver=srcOrbiter/test/goce_common_force_speed.py
out=test_output/srcOrbiter/goce-publication-r3c-20261224
/usr/bin/python3 -B "$driver" prepare "$out"
/usr/bin/python3 -B "$out/source/srcOrbiter/test/goce_common_force_speed.py" run "$out"
```

The staged launch provenance records the native command and separate
log. `status` checks the immutable plan and shows observed progress
without scoring a partial ensemble. Use `report --output` with a fresh
path to independently recreate completed results.

## Execution record

The [detached solver service](../test_output/srcOrbiter/goce-publication-r3c-20261224/launch.txt)
started at 12:08 CST on December 24, 2026. The
[registered plan](../test_output/srcOrbiter/goce-publication-r3c-20261224/plan.json)
has SHA-256 `da775372fb1bd055f08ddbca7896ef0014ad8680fdff47b9c2a01685d218cceb`.
Independently verified all 52 input hashes. Across the spacecraft
inputs only seeds and velocity changed in AMPS. SPARTA's statistical
weight changed as expected from the flux calculation. Both use the
same `4.8097610472606235e-06` s step at the two speeds.

All four SPARTA slab trajectories completed with 197,660 to 197,772
scored surface hits each and zero collisions between gas particles.
The [registered result](../test_output/srcOrbiter/goce-publication-r3c-20261224/slab-comparison.json)
is FAIL. Relative to the independent panel integral, SPARTA's mean
drag increased by 0.07890%, or 25.01 estimated standard errors. The
X component also failed at −22.27 standard errors. Y and Z passed.
The SPARTA minus archived AMPS drag contrast passed at +0.657
combined standard errors, as did the three Cartesian contrasts. The
four SPARTA seed means for drag were separated by less than 0.04 µN,
and the resulting drag standard error was 0.00768 µN. The 16
spacecraft runs remain held at the registered slab gate.

A separate [exploratory diagnostic](test/diagnose_goce_common_force_speed.py)
uses the four earlier SPARTA numerical configurations with fresh
seeds at speed ratio ten. It preserves the original four outcomes
and uses independent trajectories clustered within each configuration.
The diagnostic changes the step alone in the half-step arm, cell
count and box so cell widths stay fixed in the larger-box arm, and
all geometry and inflow coordinates together in the cyclic arm.
For reproduction run the following from the repository root with
unused destination and free cores 15–17.

```bash
driver=srcOrbiter/test/diagnose_goce_common_force_speed.py
out=test_output/srcOrbiter/goce-publication-r3c-speed-diagnosis-20261224
/usr/bin/python3 -B "$driver" plan "$out" --source test_output/srcOrbiter/goce-publication-r3c-20261224
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/taskset -c 15-17 /usr/bin/python3 -B "$driver" run "$out"
```

All 16 diagnostic trajectories completed with no solver errors and
3,162,268 scored wall hits from the direct counters. Independent
recalculation from the saved force blocks reproduced the drag means
and standard errors. The force-block hit column averages counts per
move at native print precision. The integer surface collision counters
in the SPARTA logs give the exact totals.

| SPARTA slab configuration | Mean drag (µN) | SE across four seed means (µN) | Difference from fresh nominal divided by combined SE |
| --- | ---: | ---: | ---: |
| Original nominal | 243.68926 | 0.00768 | +1.106 |
| Fresh nominal | 243.51225 | 0.15984 | — |
| Larger box at fixed cell width | 243.53991 | 0.13097 | +0.134 |
| Half time step at fixed weight | 243.78899 | 0.11470 | +1.407 |
| Cyclic coordinate permutation | 243.51750 | 0.12717 | +0.026 |

The panel reference is 243.49713 µN. The two nominal campaign means
are 1.106 combined standard errors apart. The first campaign's much
smaller estimated standard error drives the large reported offset in
units of that error. The small cohorts leave the size of any time step,
grid or finite-box effect unresolved. The registered FAIL and the
held spacecraft runs remain in the record.
[Diagnostic results](../test_output/srcOrbiter/goce-publication-r3c-speed-diagnosis-20261224/diagnosis.json).

## Why the four-seed control failed

All signed differences here are SPARTA minus the indicated comparator.
The [earlier slab](GOCE_SPARTA_CONTROL.md) and [spacecraft](GOCE_COMMON_FORCE.md)
passed their cross-code checks at speed ratio five. At ten the slab
still passed the comparison against the archived AMPS trajectory.
Its AMPS drag of 242.9840 µN had an estimated SE of 1.0739 µN.
The independent integral is a much more precise check on the SPARTA
mean. A separate calculation using a Kummer function for the mean
normal recoil reproduced all three components of the original Bessel
integral to relative tolerance 10⁻¹² at quadrature orders 64 and 96.

For a scored exposure, let H denote the number of surface hits, H₀
the panel prediction of 197,565.957 and D₀ the panel drag of
243.497132 µN. Write the drag difference as

$$D-D_0 = D_0(H/H_0-1) + (D-H D_0/H_0).$$

The first term holds mean impulse per impact fixed. The second includes
the effect of the actual incoming sample and the wall draws. The
original counts were 197,694, 197,660, 197,685 and 197,772. Their
mean explains +0.16860 µN of the +0.19213 µN excess in this accounting.
The two terms had nearly equal sample standard deviations of 0.05960
and 0.05985 µN and a correlation of −0.967. Their fluctuations nearly
cancelled, giving an unusually small estimated SE of 0.00768 µN.
This explains the reported 25.01 standard errors. An estimate of the
SE from four trajectories has only three degrees of freedom. Even a
two-sided Student multiplier of 3.182 would leave this miss intact.

Two additional cohorts used exactly the original binary, input files
and exposure, changing only the seed. The [128-run exploration](../test_output/srcOrbiter/goce-s10-seed-spread-20261224/plan.json)
used consecutive seeds. After seeing it we fixed a [separate 512-run repeat](../test_output/srcOrbiter/goce-s10-seed-repeat-20261224/plan.json)
with widely spaced random seeds sampled without replacement. Each
trajectory contributes one average of its five scored blocks. The
intervals below are pointwise two-sided 95% Student intervals across
trajectories, conditional on independent seed means. No cohorts are
pooled and none replaces the registered result.

| Cohort | Drag excess (µN) | SE (µN) | Interval (µN) | Excess (%) |
|---|---:|---:|---:|---:|
| Original four | +0.19213 | 0.00768 | +0.16768 to +0.21658 | +0.07890 |
| Fresh nominal four | +0.01512 | 0.15984 | −0.49355 to +0.52379 | +0.00621 |
| Exploratory 128 | +0.04718 | 0.02239 | +0.00288 to +0.09149 | +0.01938 |
| Separate 512 | +0.02983 | 0.01177 | +0.00671 to +0.05295 | +0.01225 |

In the 512-run sample the drag SD was 0.26625 µN. Dividing this by
√4 gives 0.13313 µN as a descriptive scale for a four-run mean.
Across 128 disjoint quartets the smallest SE was 0.02252 µN and the
median was 0.12361 µN. The original 1.96 SE screen missed in 23
quartets. X and drag were strongly anticorrelated (−0.9982), as
expected for a projection dominated by negative X. The two misses
therefore carry largely the same information. The [individual trajectories](../test_output/srcOrbiter/goce-s10-seed-repeat-20261224/analysis/seeds.csv)
and [statistics](../test_output/srcOrbiter/goce-s10-seed-repeat-20261224/analysis/spread.json)
include comparisons to the higher-precision SPARTA stdout forces.
The largest absolute drag difference due to output precision was
below 0.00044 µN.

## Locating the smaller offset

The [instrumented replay](test/goce_s10_sparta_replay.py) reused the
original static SPARTA library and compiled private copies of two source
files with read-only velocity tallies. All 516 force histories matched
the four registered and 512 repeat histories byte for byte. They add
no independent samples. Each tally spans steps 801 through 2800.
For each hit the observer evaluated the conditional mean reflected
velocity given the incoming velocity and local normal. The normal
mean used a Rice lookup with spacing 0.05 m/s and linear interpolation.
The magnitude of its second derivative is bounded by
$(1-\alpha_n)\sqrt{\pi/2}/s_w$, where $s_w$ is the standard deviation
of each Gaussian component of the normal recoil. This follows by
bounding the curvature of the vector norm by the reciprocal radius
and using the maximum at zero displacement of its Gaussian average.
Here the interpolation error is below 3 × 10⁻⁷ m/s. The tangent mean
retains the fraction $\sqrt{1-0.76}$ of incoming tangent velocity.

Replacing sampled recoil by this expectation in the force sum gives
the conditional drag. Its difference from $H D_0/H_0$ measures how
the actual incoming velocities and hit panels changed the mean impulse.
The observed drag minus conditional drag measures sampled wall recoil.
The full sums agree with the printed SPARTA force components within
their rounding precision. The 512 paired controls keep the same seed
identifiers, discretization and CLL kernel. In a separate diagnostic
executable only, the one-pass face emitter receives uniform draws
from `std::mt19937_64` initialized by the deck seed. Physical input
files are identical. Impacts and individual wall draws are not paired
across the two runs of a deck.

| Drag contribution, µN | Native SPARTA | Alternate inlet stream | Native minus alternate, pointwise 95% interval |
|---|---:|---:|---:|
| Impact count | +0.015019 | −0.002710 | −0.01165 to +0.04711 |
| Incoming sample at fixed count | +0.012980 | +0.002271 | +0.00518 to +0.01624 |
| Wall recoil | +0.001827 | +0.001886 | −0.00043 to +0.00032 |
| Total from velocities | +0.029826 | +0.001447 | −0.00176 to +0.05852 |

The upstream velocity check uses the distribution of particles
crossing the upper X boundary. Its mean normal velocity is weighted
by inward flux and includes SPARTA's ±3 normal thermal cutoff. For
this fixture the predicted mean is (−5490.81142, 624.33724, 468.25293)
m/s. The native velocity differences from that prediction were
(−0.08883, −0.12599, −0.06367) m/s. The other stream gave
(−0.01372, +0.02167, −0.01220) m/s. All three native pointwise
intervals exclude zero. All three alternate intervals include zero.
Integrating the ideal cutoff distribution gives a change of
−0.000592 µN relative to the full Gaussian. The [integrator](test/goce_slab_replay_report.py)
bounds the additional ideal side-face and startup contributions by
3.82 × 10⁻⁷ µN in magnitude, using a Gaussian tail bound on trajectories
that can enter from another face or take longer than the burn-in.

The measurements locate a reproducible sensitivity to the inlet
random stream in this particular SPARTA build and flow. The controls
change both the generator and its initialization. They cannot separate
generator correlations, seed initialization and the emission draw
sequence. The incoming contribution differs between streams, while
the total drag difference still includes zero in its interval. The
wall recoil residual is consistent with zero in both arms. These are
exploratory diagnostics. The original verdict and all spacecraft
prerequisites remain unchanged.

[Diagnostic figure](../test_output/srcOrbiter/goce-s10-inlet-control-20261224/analysis/inlet-diagnosis.png)
· [Pointwise estimates](../test_output/srcOrbiter/goce-s10-inlet-control-20261224/analysis/attribution.json)
· [Paired differences](../test_output/srcOrbiter/goce-s10-inlet-control-20261224/analysis/native_minus_alternate.csv).

### Reproducing the diagnosis

These commands use the local frozen Round 3 archives, including the
serial SPARTA static library and headers. The two analysis commands
can run on the existing records with unused output directories.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
testdir=srcOrbiter/test
root=test_output/srcOrbiter
a=$root/goce-s10-seed-spread-20261224
b=$root/goce-s10-seed-repeat-20261224
c=$root/goce-s10-slab-replay-20261224
d=$root/goce-s10-inlet-control-20261224
check=$(mktemp -d "$root/goce-s10-check-XXXXXXXX")
/usr/bin/python3 -B "$testdir/goce_slab_seed_spread_report.py" "$a" "$b" "$check/spread"
/usr/bin/python3 -B "$testdir/goce_slab_replay_report.py" "$c" "$d" "$check/attribution"
```

To regenerate the trajectories in new directories with the same inputs,
use the commands below. The replay uses the frozen original 512-run
roster and its native hashes as a read-only comparison. The first
128-run launcher was subsequently extended with the second roster.
The original launcher snapshots remain beside their plans. The S=10
replay module was renamed to preserve the existing V6/V7 replay tool.

```bash
/usr/bin/python3 -B "$testdir/goce_slab_seed_spread.py" prepare "$check/first"
/usr/bin/python3 -B "$testdir/goce_slab_seed_spread.py" run "$check/first" --workers 12
/usr/bin/python3 -B "$testdir/goce_slab_seed_spread.py" prepare "$check/second" --independent-repeat
/usr/bin/python3 -B "$testdir/goce_slab_seed_spread.py" run "$check/second" --workers 12
/usr/bin/python3 -B "$testdir/goce_s10_sparta_replay.py" "$check/replay" --workers 12
/usr/bin/python3 -B "$testdir/goce_slab_inlet_control.py" "$check/replay" "$check/control" --workers 14
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test*.py'
```

## Parallel follow-up at matched force precision

The [AMPS inlet check](GOCE_S10_AMPS_INLET.md) isolates the archived
velocity sampler. The [SPARTA emitter experiment](GOCE_S10_EMITTER.md)
separates initialization and draw order in the one-pass inlet.
The full AMPS calculation below also includes stochastic injection
times, particle motion through the cut cells and native CLL impacts.
Its comparator is the original serial SPARTA executable with the
unmodified emitter, using all 512 archived repeat trajectories.

### Exposure and analysis contract

The [AMPS plan](../test_output/srcOrbiter/goce-s10-amps-20261224/plan.json)
was fixed before the first new solver launch. The calculation uses
the exact historical oxygen executable and the closed V4 slab mesh.
Each input differs from the original only in seed and stop request.
The one-rank seed is the run seed. The 512 seed values were sampled
without replacement, separately from the two inlet experiments and
SPARTA. Each run retains all native records from startup onward.
Native output zero includes a slot before the first move, so the
first six records span 1,574 moves in 1,575 slots. The stop request
of 18,573 gives 17 further outputs, each spanning 1,000 moves. This
is 8,704,000 scored moves in total. Longer trajectories reduce the
uncertainty from the fluctuating number of AMPS impacts.

The reference integrates the signed incident momentum minus the mean
emitted momentum against the Maxwellian normal flux on each of the six
panels. The CLL expectation calculated using a Kummer function agrees
with the independent Bessel calculation to relative tolerance 10⁻¹².
Let R be the physical incoming hit rate, J the drag impulse for one
hit, W the statistical weight, Δt the AMPS step and L the total number
of scored moves. For Poisson arrivals on this convex slab the expected
number of simulated hits is R L Δt / W. The predicted variance of the
mean drag is R E[J²] W / (L Δt). The raw second moment includes count
variation. This gives a planning SE of 0.01152 µN. The reported
uncertainty uses the scatter among whole trajectories. The SPARTA
standard error is estimated separately because that code rounds the
injection count stochastically in each inlet cell.

Compare each solver to the same 243.49713154 µN reference and compare
AMPS minus SPARTA using a pointwise two-sided 95% Welch interval.
The signed component tests, hit counts, count and impulse decomposition,
first minus last paired windows and variance ratios are secondary
diagnostics. Overlap with zero limits what the calculation can resolve.
It does not establish equivalence. No adjustment to the four-seed
qualification or permission to launch the spacecraft runs follows from
this analysis.

### Reproduction from the AMPS root

The [campaign launcher](test/goce_s10_amps_campaign.py) requires the
archived V4 oxygen control, its original V5 build tree and working MPI.
The [reader](test/goce_s10_amps_report.py) also checks the SHA-256
digests of the archived unmodified SPARTA inputs and outputs. The
following commands check available complete trajectories, then produce
a report only if the entire set is present.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=test_output/srcOrbiter/goce-s10-amps-20261224
reader=srcOrbiter/test/goce_s10_amps_report.py
/usr/bin/python3 -B "$reader" "$out"
/usr/bin/python3 -B "$reader" "$out" --destination "$out/reproduction"
```

For a fresh rerun use an unused destination. The plan digest includes
the creation time. The recorded seed roster and exposure are fixed.
The launcher uses CPU lanes 0 through 17, one rank per lane. A
completed receipt is verified before it is reused, and an interrupted
attempt is preserved separately before restarting the same seed.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-s10-check-XXXXXXXX)/amps
driver=srcOrbiter/test/goce_s10_amps_campaign.py
/usr/bin/python3 -B "$driver" prepare "$out"
digest=$(cut -d' ' -f1 "$out/plan.sha256")
/usr/bin/python3 -B "$driver" run "$out" --expected-plan "$digest"
/usr/bin/python3 -B "$reader" "$out" --expected-plan "$digest" --destination "$out/analysis"
```

## Completed high-statistics comparison, 24 December 2026

At 14:50:43 CST the last of the 512 AMPS trajectories completed.
All 11,776 native output records passed the consistency checks,
including the six excluded startup windows per trajectory. The
8,704 scored windows cover 8,704,000 AMPS moves and 451,500,651
hits. The earlier unmodified SPARTA repeat covers 101,160,009 hits
over 512 separate trajectories. The two ensembles have similar
precision despite different exposure and injection count statistics.

The common analytical drag is **243.497132 µN**. AMPS gives
**243.498660 µN** and SPARTA gives **243.526964 µN**. Residuals below
are signed gas-on-body forces in µN. Brackets give pointwise 95%
Student intervals against the integral and Welch intervals between
independent solver ensembles. Drag is the scalar projection on the
signed bulk velocity. The Cartesian rows are secondary diagnostics.

| Quantity | AMPS minus integral | SPARTA minus integral | AMPS minus SPARTA |
|---|---:|---:|---:|
| Drag | +0.00153 [−0.02180, +0.02485] | +0.02983 [+0.00671, +0.05295] | −0.02830 [−0.06110, +0.00450] |
| X | −0.00171 [−0.02627, +0.02286] | −0.03259 [−0.05677, −0.00841] | +0.03088 [−0.00355, +0.06531] |
| Y | −0.00111 [−0.00803, +0.00581] | −0.01245 [−0.02180, −0.00310] | +0.01134 [−0.00028, +0.02296] |
| Z | −0.00044 [−0.00574, +0.00486] | −0.01200 [−0.01957, −0.00443] | +0.01156 [+0.00233, +0.02079] |

AMPS differs from the integral by +0.00063% in drag. Its measured
SE of 0.01187 µN compares with 0.01152 µN from both the Poisson
prediction and the native uncertainty ledger. The measured variance
is 1.062 times the prediction. Mean hits per trajectory were
881,837.2 (SE 42.7), compared with 881,827.7 predicted. The paired
first-minus-last scored drag was +0.03372 µN with interval
[−0.10112, +0.16856] µN. All four AMPS force residual intervals
contain zero. The [isolated velocity sampler](GOCE_S10_AMPS_INLET.md)
also showed no detectable mean shift in either of its two schedules.

SPARTA differs from the integral by +0.01225% in drag. The direct
drag comparison has uncertainty from both solvers and its interval
includes zero. The Z difference excludes zero at pointwise 95%.
These tests set no equivalence margin and provide no simultaneous
confidence statement over all force components.

### What the hit records show

For each solver use its own expected hits H₀ in the decomposition
above. The count term gives the change in drag attributed to the
sampled number of hits at fixed reference impulse. The impulse term
is the residual force after removing that count change. It includes
incident velocities, panel selection and wall recoil. Both columns
are contributions to the mean force in µN.

| Solver | Count term, 95% interval | Impulse term, 95% interval |
|---|---:|---:|
| AMPS | +0.00261 [−0.02056, +0.02579] | −0.00108 [−0.00347, +0.00130] |
| SPARTA | +0.01502 [−0.00740, +0.03743] | +0.01481 [+0.00988, +0.01975] |

An additional exploratory Welch comparison of these terms gives
AMPS minus SPARTA of −0.01241 [−0.04461, +0.01980] µN for counts
and −0.01590 [−0.02138, −0.01042] µN for impulse. This isolates
a difference in mean transfer at the sampled counts even though
the uncertainty of the total force comparison spans zero. Total
force uncertainty comes from the trajectory totals, retaining the
covariance between these contributions.

The [generator intervention](GOCE_S10_EMITTER.md#results-of-the-controlled-generator-change)
locates a reproducible velocity shift upstream of the SPARTA wall
kernel. At fixed initialization, grid and call schedule the native
and alternate inlet generators differ in all three mean components.
The earlier full transport replay attributed +0.01298 µN to
the incident sample and +0.00183 µN to recoil, with the latter
consistent with zero. The experiments identify a numerical
sensitivity in this serial SPARTA inlet. They leave the precise
fraction of the total drag residual due to that sensitivity
unresolved. No similar AMPS defect was detected for this case.

The independent readback reconstructed all 1,024 trajectory forces
and hit counts from AMPS species momentum sums, SPARTA native force
blocks and surface counters. It confirmed the Student intervals and
Welch statistics. Projecting the AMPS mesh vertices onto the plane
perpendicular to the flow gives a convex hull area of 2.96984848 m².
The AMPS raster map gives 2.97550753 m² (+0.19055%). Only a conversion
using that projected area would inherit this difference. Drag here
comes directly from momentum, so the map cannot cause the residuals.
A second analysis reproduced the trajectory CSV, result JSON and
PNG byte for byte. No production solver, acceptance limit or
historical reference changed. The original four-run control retains
its FAIL and the 16 S=10 spacecraft runs remain on hold.

[Force comparison](../test_output/srcOrbiter/goce-s10-amps-20261224/analysis/force-differences.pdf)
· [Full numerical results](../test_output/srcOrbiter/goce-s10-amps-20261224/analysis/comparison.json)
· [Per-trajectory table](../test_output/srcOrbiter/goce-s10-amps-20261224/analysis/trajectories.csv)
· [Independent readback](../test_output/srcOrbiter/goce-s10-amps-20261224/checks/readback.py)
· [Readback log](../test_output/srcOrbiter/goce-s10-amps-20261224/checks/readback-final.log).
