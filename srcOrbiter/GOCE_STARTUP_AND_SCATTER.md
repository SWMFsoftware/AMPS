# GOCE N500 startup and seed scatter

## Scope and inputs

Both archived long-window campaigns were re-audited at AMPS checkout
`6ac1bb53154f3e0f03f36db6e18504cc51fa3baf`. All 48 trajectories passed the
native input and output audit, including 40 N500 trajectories with eight
independent realizations at each of five fixed GOCE states. The other
eight use N31.25. The N500 analysis checked all 240 disjoint rank seed
identifiers against the launch manifests and preserved the original
study's 30 pointwise matched-window screens and five pooled scatter
screens. The archived pointwise outcomes remain in the evidence.

The archive uses the corrected normal-drift flux, Mersenne Twister, the
seven-species co-rotating NRLMSIS 2.1 states and a uniform 400 K DRIA
wall with convention-A input 0.82. The N500 executable uses six MPI
ranks, one thread per rank, GCC 9.4.0 and Open MPI 4.0.3. Its SHA-256 is
`12ca82934945d2f2a37c17ece90d2cc41383f6d630b0594cdd213689cbeafdde`.
The build receipt records base revision `079617526077489cacb81b1ac7ac6034b56f854c`
and the corrected-inflow source overlay. GOCE BDF and seven-species
table SHA-256 values are
`9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277`
and `46cfa74151e92beccc1803f6ec68e62bda3f7a9c26e10569d798d05f12519855`,
respectively. The archive plans and analysis input digests identify
the states, meshes, decks, native histories and original model epochs.
The analysis uses simulation force records throughout.
[Original archive](../test_output/srcOrbiter/goce-phase3a-burn-in-20261222/burn-in-plan.json)
· [Extension archive](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/burn-in-plan.json)
· [Build receipt](../test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json)
· [Analysis receipt](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/summary.json).

AMPS samples before movement. W0 covers mover advances 1,575–2,574.
W1, W2 and W3 cover 2,575–3,574, 3,575–4,574 and 4,575–5,574.
Positive deceleration is minus the body-frame gas-on-spacecraft force
projected on the inertial flight tangent and divided by spacecraft
mass. Impact rate is the native count per mover advance. Paired
contrasts subtract within each seed and use the eight seed differences
for their standard errors and pointwise Student-t intervals. The
archived screen tests absolute mean change against two paired standard
errors. The two-sided sign-flip diagnostic enumerates the 256 ways to
flip the eight differences under independent symmetric seed differences
about zero. Both sets of p-values get separate Holm adjustments across
the 30 matched contrasts, retaining their shared reference windows.

## Startup and matched-window differences

The initial averages show the gas filling an empty domain. At 013 and
038 the mean deceleration rises from zero in the first 24 moves to 5.08
and 4.99 µm/s² over moves 75–174, and to 11.36 and 11.23 µm/s² over
moves 375–774 (1.33–2.76 ms). The two flagged late-window comparisons
concern much smaller differences after the initial force buildup.

| Original flagged contrast | Mean difference | Paired SE | Pointwise 95% Student-t interval | t p | Sign-flip p |
|---|---:|---:|---:|---:|---:|
| 013 W2−W0 deceleration (µm/s²) | +0.04370 | 0.02054 | [−0.00488, +0.09228] | 0.0710 | 0.0859 |
| 038 W1−W0 impacts (hits/move) | +0.29038 | 0.11980 | [+0.00709, +0.57366] | 0.0458 | 0.0547 |

The original screens give 28 PASS and 2 FAIL. Both flags have adjusted
`p = 1.0` in the 30-contrast analysis by both methods. All leave-one-out
estimates of these two signed differences remain positive. The eight
paired differences contain five positive values at 013 and six at 038.
The adjacent W1 and W3 force differences at 013 and W2 and W3 impact
differences at 038 have wide intervals spanning zero. Pooling W1–W3
against W0 gives +0.01740 µm/s² at 013 with 95% interval
[−0.03124,+0.06604], and +0.09667 hits/move at 038 with interval
[−0.23873,+0.43206]. A second exploratory pooling, W2–W3 minus W0–W1,
gives +0.02857 µm/s² at 013 with interval [−0.00061,+0.05776].
The matched-window evidence leaves the size of any remaining startup
bias unresolved. The 013 W2−W0 interval spans the 0.2% precision scale
of 0.02269 µm/s².

Native species forces distinguish the two flags. The 013 W2−W0 change
splits into +0.04447 µm/s² from changes in the number of impacts by
species and −0.00077 µm/s² from changes in mean impulse per simulated
impact. Atomic oxygen supplies +0.03652 µm/s² of the count contribution.
The total hit rate changes by −0.03075 hits/move as the species shifts
partly cancel. At 038, helium contributes +0.30513 of the +0.29038
hits/move and just +0.00015 µm/s² of the force count contribution.
The total force change is −0.00276 µm/s² with pointwise 95% interval
[−0.06319,+0.05768]. The decomposition uses the symmetric product
identity at equal exposure. The mechanism for the hit-rate changes
remains unresolved.
[Paired contrasts](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/contrasts.csv)
· [Native window averages](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/windows.csv)
· [Species attribution and intervals](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/attribution_summary.csv).

## Pooled variance and precision

For three equal-exposure windows, the empirical variance of their
pooled force equals the sum of all entries in the within-seed window
covariance matrix divided by nine. The mean native independent-impact
variance uses only the three native window variances with coefficients
of one ninth. Expressing both empirical terms relative to the same
native pooled variance gives the following decomposition. Each
covariance centers the two windows at their own seed averages. A
startup transient common to all seeds appears in the mean contrasts.
Seed-dependent departures can contribute to the covariance.

| Epoch | Empirical marginal term | Empirical cross-window term | Empirical pooled ratio | Range with one seed omitted | Native scatter p |
|---|---:|---:|---:|---:|---:|
| 001 | 1.046 | −0.365 | 0.681 | 0.528–0.788 | 0.624 |
| 013 | 0.825 | +0.375 | 1.200 | 0.642–1.399 | 0.595 |
| 025 | 0.834 | −0.622 | 0.212 | 0.154–0.246 | 0.0343 |
| 038 | 1.275 | +1.113 | 2.388 | 1.645–2.786 | 0.0388 |
| 050 | 1.110 | −0.137 | 0.974 | 0.595–1.135 | 0.897 |

At 025, correlations among W1–W3 are −0.42, −0.31 and −0.39, and
including their covariances lowers the pooled estimate to 25.4% of its
empirical marginal term. At 038, these correlations are +0.39, +0.42
and +0.53, and the pooled empirical variance is 187.3% of the marginal
term. In this finite sample, deleting any one realization preserves
the direction of both discrepancies. The archive's nominal conditional
scatter screens have 3 PASS and 2 FAIL, and both flags have Holm-adjusted
`p = 0.1715` across five states. The conditional chi-square computation
uses native variances as fixed inputs and approximately normal run
errors. Eight realizations leave the persistent correlations and
population variance ratios uncertain. The 0.103% single-run SD is
specific to the 025 sample.
[Variance diagnostics](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/variance.csv)
· [Window covariances](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/covariance.csv)
· [Figure PNG](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/startup-and-seed-scatter.png)
· [Figure EPS](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/startup-and-seed-scatter.eps).

| Epoch | Pooled single-run SD (%) | Eight-run mean SE (%) | Pointwise 95% half-width (%) | Seeds for a 0.2% half-width | With 95% upper SD |
|---|---:|---:|---:|---:|---:|
| 001 | 0.186 | 0.066 | 0.155 | 6 | 14 |
| 013 | 0.254 | 0.090 | 0.212 | 9 | 23 |
| 025 | 0.103 | 0.036 | 0.086 | 4 | 6 |
| 038 | 0.361 | 0.127 | 0.301 | 15 | 43 |
| 050 | 0.220 | 0.078 | 0.184 | 8 | 18 |

All five 3,000-move ensemble SEs meet 0.2%. Three pointwise confidence
interval half-widths and two single-run SDs meet 0.2%. Independent
realizations improve the precision of the ensemble mean at fixed
configuration and duration. Single-run SD reflects variability at
that run's particle count and exposure. The archive supports sizing
scenarios at 3,000 moves,
including the one-sided 95% upper SD from an independent normal-seed
chi-square model. Longer exposure may reduce the single-run SD, and
the empirical cross-window terms limit extrapolation of a square-root
exposure rule. Numerical qualification at the five states remains open.
[Precision by 1,000, 2,000 and 3,000 pooled moves](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/precision.csv).

## Independent follow-up design

The two pilots at 013 and 038 control the executable, particle weights,
mesh and fixed inflow. Each adds W4 and W5 at moves 5,575–6,574 and
6,575–7,574. The characteristic speed is 10,800 m/s and the per-state
step is 3.562786 µs, so the added windows span 19.859–26.985 ms.
Prespecified rank seeds are
`2015800000–2015800005` and `2015800006–2015800011`. Pilot readback
preserves the 3,000-move result and the separate, 2,000-move comparison
for each individual seed. The requested iteration setting is 6,575,
and the production loop stops at the first sample output after that
request. These two runs measure cost and check extended native output
integrity. Each state has one new trajectory.
[Frozen pilot plan](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/burn-in-plan.json).

The first launch attempt on each lane stopped at the Open MPI local
socket preflight. Both preflight error logs are retained. The same
sealed plan then ran with authorized local MPI access on CPUs 0–5
for 013 and CPUs 6–11 for 038. That attached command session exited
with status 143 during W5 on 23 December 2026 at 12:11:55 CST. The
last printed PIC iterations were 6,965 and 7,528, respectively.
The retry moved both incomplete native histories and their error
receipts into timestamped attempt directories. It used the same plan,
cores and seeds. The detached supervisor records each launcher's exit
status to a file after the solver and its native audit finish.
[013 preflight](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/013-launch.log)
· [038 preflight](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/038-launch.log)
· [Driver at launch](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/launch-source/goce_startup_pilot.py)
· [Retry supervisor](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/retry-detached.sh).

Both retries exited with status 0 and passed the complete native audit.
Each reproduced all 11 archived force-history records and all 11
force-component records from its interrupted attempt byte for byte.
The comparison identifies one trajectory at each state, with one
deterministic retry of its completed prefix. W1–W3 and W4–W5 use
disjoint mover advances in that trajectory.

| Epoch | Wall time with audit (s) | W1–W3 deceleration (µm/s²) | W4–W5 deceleration (µm/s²) | W1–W3 hits/move | W4–W5 hits/move |
|---|---:|---:|---:|---:|---:|
| 013 | 1,045.1 | 11.342107 | 11.356515 | 273.8003 | 273.8220 |
| 038 | 945.5 | 11.219677 | 11.181523 | 275.5900 | 275.3780 |

These two within-trajectory changes leave their seed-level uncertainty
unresolved. The startup and scatter screens and statistical precision
estimates above use the archived eight-seed ensembles.
[Completed pilot audit and prefix digests](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/verified-report/pilot.json)
· [Pilot windows](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/verified-report/windows.csv).

A subsequent fixed-size experiment can target the two archival mean
flags and the two scatter flags in distinct confirmatory families. For
each of the four comparisons evaluate the same state, same metric and
same windows with a fresh seed block. A Bonferroni allocation of 0.025
to each two-sided test controls the family error at 0.05 within its
two-test family. Report all four estimates, directions and intervals.
Use the original pointwise two-SE and native scatter screens as a
side-by-side readback. Publish the prespecified late comparison
`mean(W4,W5) − mean(W2,W3)` at 013 and 038 with paired intervals and
species count/impulse attribution. In a startup explanation one
expects the direction and timing of the departure to recur, with
later approach toward a stable mean. A replicated contrast alone
leaves the cause for separate tests. A prespecified equivalence
requirement would need an interval lying within that scientific
tolerance and an independent reference for the late mean.

| Target | Fresh seeds for 80% power at archived effect | Weaker effect scenario |
|---|---:|---:|
| 013 W2−W0 deceleration | 20 | 70 at half the mean effect |
| 038 W1−W0 impact rate | 16 | 55 at half the mean effect |
| 025 pooled deceleration variance ratio | 12 | 38 at half the log-ratio distance from 1 |
| 038 pooled deceleration variance ratio | 24 | 96 at half the log-ratio distance from 1 |

The mean scenarios use the estimated single-seed SD of the paired
differences and noncentral Student-t power. The variance scenarios
assume independent normal seed estimates with a common variance
multiplier relative to the conditional native estimator. Effect
selection and uncertainty in the original SDs make these planning
scenarios optimistic. A fixed cohort using the archive-sized effects
would allocate 28 new runs at 013, 24 at 038 and 12 at 025. The 28-run
size also targets a pointwise 0.2% interval half-width on the 013 force
contrast using its observed paired SD. Its one-sided upper SD scenario
uses 84 runs. The 038 24-run group serves both the impact-rate and
variance comparisons. Additional late windows at 013 and 038 preserve
these primary windows. At 025 the original 5,574 moves suffice for
the stated comparison. The three groups would cost about 92 rank-hours
using the original 5,574-move median wall times. Using the measured
extended pilot timings for 013 and 038 gives about 101 rank-hours.
The proposal calls for a registered seed block, fixed cohort sizes and
full native audit before publishing confirmatory statistics. The pilot
seeds and previously reported seeds are excluded from the confirmation.
[Power and precision scenarios](../test_output/srcOrbiter/goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report/scenarios.csv).

## Reproduction

From the AMPS checkout, run the archive analysis with a fresh output
directory. The tool audits all native files before scoring the archive.
Its `--audits` option accepts the two complete matching audit directories
and rechecks the analyzed windows and native file digests. The linked
pilot requires two available six-physical-core CPU groups for concurrent
execution and access to local MPI sockets. The plan reserves its seed
block before launch. A future new pilot would require a new seed
allocation to remain independent of these two runs.

```bash
export OPENBLAS_NUM_THREADS=1
base=test_output/srcOrbiter
/usr/bin/python3 -B srcOrbiter/tool/goce_startup_statistics.py "$base/goce-startup-analysis-replay"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_*.py'

pilot="$base/goce-round1a-startup-pilot-20261223-6ac1bb5"
driver=srcOrbiter/tool/goce_startup_pilot.py
# The original prepare command created the frozen plan at $pilot.
# /usr/bin/python3 -B "$driver" prepare "$pilot"
taskset -c 0-5 /usr/bin/python3 -B "$driver" launch "$pilot" two-orbits-013
taskset -c 6-11 /usr/bin/python3 -B "$driver" launch "$pilot" two-orbits-038
/usr/bin/python3 -B "$driver" report "$pilot" "$pilot/replay-audit"
```
