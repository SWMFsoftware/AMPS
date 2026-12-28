# Phase 6 · population control around an absorbing Moon

The [engineering comparison](phase6.md) supports further tests of the
downstream plus lateral ion mask on both constrained native ECSIM and
composite nodal. **Leave population control off for production.** In
the four exploratory pairs the mean wake electron temperature change
exceeded the 3,000 K comparison margin for both masks. These data cannot
decide whether the change is systematic.

## What changed between builds

In the first cold trial the wider mask removed 2,150 ions in native
and 2,146 in nodal at push 2. The largest velocity spread in any affected
cell was below $1.7\times10^{-10}$ of the drift speed. Normalizing each
velocity constraint separately gave numerical significance to extremely
small differences. The stored survivor weights then changed the signed
charge by more than 10% of the nearly vanishing OFF continuity defect
in 16 native and 20 nodal cells. Exact dyadic replay on new OFF data
reproduced those failures. Another one and two cells respectively
remained unresolved. These failures belong to the original executable.

The [thermal resolution check](../../src/pic/particle_population/README.md#resolving-peculiar-energy-in-a-drifting-ion-group)
leaves a group unchanged if the raw second moment cannot resolve the
thermal trace at binary64 relative precision. It runs before scaling the
constraint rows. All comparison thresholds stayed the same. Repeating
the cold runs gave zero removals through push 2 and the first successful
sweeps at push 11 for the wider mask and 45 for downstream alone.
The warm continuous runs still edited on every push. The rebuilt
body-free control reproduced the 480 earlier science files, and its
24 configuration checks passed.

## Numerical and physical results

The final build used four MPI ranks and one thread per rank. The
fixed C16 mesh had 7,680 leaves including 4,096 fine cells around the
sphere. Only selected coarse ions were eligible. The table uses the
frozen interval of pushes 76–150. First sum the live marker counts
over that interval, then compute a reduction for each pair and take
the mean across seeds 8301–8304. Both solvers agreed to the precision
shown. A triggered cell sweep is idle if it removes no markers.

| Scope | Coarse cells | Fewer ions inside scope | Fewer markers in box | Idle sweeps |
|---|---:|---:|---:|---:|
| Downstream | 512 | 45.40% | 2.89% | 0.022% |
| Downstream plus lateral | 1,632 | 46.88% | 9.74% | 0.029% |

All 24 continuous runs completed 600 pushes, including eight shared
unedited histories. Their short prefixes reproduced exactly. The
largest scaled true residual was below $4.51\times10^{-11}$ and the
largest normalized next-response discrepancy below $5.46\times10^{-15}$.
The upper bound on the cumulative direct charge change as a fraction
of the matching OFF defect was below $3.29\times10^{-10}$ in the
continuous warm comparisons. This bounds the instantaneous editing
contribution accumulated over the specified windows. It does not bound
charge changes from subsequent physical trajectories.

The table uses the 20 samples at 41–60 s and the two represented
collection rates over (40,60] s. Percent changes are differences
between paired means divided by the OFF mean. The reference density
in the wake row is the physical inlet number density. The rates count
represented particles per second, so a surviving marker contributes
its actual weight.

| Observable | OFF mean | Downstream change | Downstream plus lateral change |
|---|---:|---:|---:|
| Inflow magnetic RMS | 0.57344 nT | +0.513% | −0.227% |
| Upstream ion speed | 300.00 km/s | −0.00027% | −0.00387% |
| Wake ion density / inlet | 0.012573 | −2.33% | +1.26% |
| Wake electron temperature | 81,687 K | +11.5% | +5.48% |
| Electron collection | $5.859\times10^{20}$ /s | −0.225% | −0.204% |
| Proton collection | $5.82646\times10^{20}$ /s | +0.082% | +0.021% |

Mean temperature differences were about +9,363 K downstream and
+4,476 K with the wider mask. Across the four paired differences,
sample standard deviations were 10,513 K and 4,929 K respectively.
All three arms had a median of 16 electron markers in the wake per
sample. Individual wider-mask samples contained 6–25. The two solvers
shared the same random draws. Their agreement cannot double the number
of independent samples. Only ions were edited. The temperature response
includes the consequences of later field and particle evolution.

## Cost of the instrumented runs

Each entry is the median elapsed time of four 600-push jobs, including
startup, controller checks, diagnostics and output. Up to four MPI jobs
ran concurrently on a shared workstation. These figures are descriptive.

| Solver | Instrumented OFF | Downstream | Downstream plus lateral |
|---|---:|---:|---:|
| Constrained native | 448 s | 601 s | 530 s |
| Composite nodal | 601 s | 693 s | 633 s |

The median of each run's mean GMRES column count was 52.39 with control
off, 52.36 downstream and 52.34 with the wider mask on both methods.
The measured transaction time rose from about 0.020 s per push to
0.177–0.211 s. Both active methods ran longer in these trials.
The reservation of 600,000 particle slots per rank stayed fixed.
Performance qualification needs controlled timings and actual memory
measurements on the target mesh.

## Single-sweep sensitivity

The independent 8501–8508 cohort ran one downstream sweep, its
instrumented OFF twin and an ordinary OFF repeat for each solver.
All 16 edited runs removed markers only at push 1. The physical histories
of the unedited controls matched across 9,808 files. The earliest stored
post-edit sample was at 1 s. In all eight seeds of each method it already
showed differences above the numerical floor in all four regions below.
These times give no propagation speed. The offline checks recovered
the planted magnetic patterns in 272 region comparisons.

| Region | Median of each seed's largest pointwise magnetic difference over 60 s |
|---|---:|
| Wake | 2.6265 nT |
| Upstream | 0.05571 nT |
| Inflow | 0.6610 nT |
| Downstream | 1.1161 nT |

These are maxima of vector differences, taken over space and time
before the median over seeds. In the wake the corresponding peak
volume RMS was 0.921 nT and the peak absolute spatial mean of the
y component was 0.140 nT. Reading the pointwise peak as a change in the
mean field would overstate the result.

The 41–60 s mean electron temperature changed by +441 K in this
separate cohort, with a paired standard deviation of 12,080 K.
The mean ion density in the wake changed by −0.38% and the two
collection rates changed by less than 0.08% each. A small mean on noisy
pairs cannot establish a null response. Keep this cohort separate
from the repeated interventions.

## Decision and reproducibility

Use the wider mask for independent noise estimation on both methods
under the frozen inventory ranking. Require fresh paired seeds before
confirmation and keep the original temperature allocation. The
experiment does not include a linked displacement control, tagged
ancestry, steady-throughflow qualification, a production-size speed
or memory test, surface charge feedback, or observational validation.

The [run instructions](phase6.md#reproduce) use the ordinary Table
target and the independent Phase 4 statistics. The local evidence root
is `test_output/gc_pic/pc6.0SgzSDZF`. Read `CONTRACT.md` for the
scope and `C/thermal-resolution.md` for the failure mechanism and the
predeclared guard. The earlier failed cold comparison is in
`checks/lateral2.json`. The rebuilt 52 short, 24 continuous and 48
single-sweep and duplicate launches are in `final/study/runs`. Their
per-case manifests, `final/study/checks` and `final/study/long` contain
the input decks, hashes, decisions and histories. Read `long/results.json`
for the paired changes, `long/summary.json` for costs and numerical
maxima and `long/sensitivity.json` for the individual field histories.
The result status records successful numerical checks and measurement.
Scientific equivalence and production approval remain SKIPPED.
