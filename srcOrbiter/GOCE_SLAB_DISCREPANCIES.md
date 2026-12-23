# Diagnosing the finite-temperature slab discrepancies

## Design and interpretation

This is a retrospective diagnostic of the linked [V2 and V4 slab tests](GOCE_SLAB_VERIFICATION.md).
It uses the two full 24-state grids, the 18 V2 follow-ups and the 32 V4
replicates. Keep the plans, native histories and all original outcomes
unchanged. The original V2 200 slots and V4 final 1,000 slots are always
judged against the frozen steady reference using four native standard
errors on each Cartesian component and 1.959963984540054 on signed drag,
for atomic O and total. Additional windows, finite-startup predictions,
count and impulse decompositions and grid probabilities are explanatory.
None supplies a replacement gate or a new native realization.

The question for V2 is how much of the low-speed drag bias an initially
empty domain predicts *without fitting to AMPS*. Integrate the missing
incident flux, including reflected recoil, for the 200 slots starting
after 174 completed moves and the following 400 slots. Compare to the
original runs and to the three fresh seeds available for each historical
miss. Keep the three subsequent disjoint 1,000-slot windows separate.
For V4 check the planned conservative startup bounds. Derive independent
steady hit rates, mean forces and second moments for all four laws.
Reconcile the number of simulated particles, physical particle weights,
outward normals and species sums with the archived native records.
Decompose V4 drag fluctuations into the part predicted by hit counts
and the remaining variation in impulses. Assess the frequency of drag
misses across the original V4 grid and across the fresh seeds separately.
The two drag checks in a run share the oxygen contribution. The four
repeated states were selected from historical failures, so the original
and fresh outcomes must stay separate.

The diagnostic requires the archived one-rank corrected-flux N500 build
and intact inputs, force records, geometry, logs and original summaries.
Reject inconsistent identities, windows, coefficients, weights, geometry,
species sums, covariance projections or historical verdicts as errors.
Numerical cross-checks use a relative vector difference below 1e-8
against each steady force oracle and a relative change below 1e-8
between two independent orders of steady drag second-moment quadrature.
Report separately the integration error of the missing flux across
eight independently scrambled Sobol rules, the nested half-size change
and the native particle uncertainty. Compare the transient effect and
observed scatter in physical units and native standard errors.

## What the linked histories show

**V2 has a finite startup effect.** The estimated deficit at low speed
depends strongly on angle and reflection law. For diffuse reflection
at 85°, the empty domain predicts a 4.079% reduction in total drag.
The three independent repeats average a 4.098% reduction at the original
exposure. At 45° the predicted reduction is much smaller and explains
only 0.755 of the original 2.970 standard errors. The residual relative
to the finite-time prediction is −2.215 standard errors in that run.
None of the three repeats at 45° reproduces that large negative total.
The high-speed oxygen discrepancy is mainly a fluctuation in the number
of simulated hits.

**V4 is dominated by hit-count fluctuations.** The analytical shot noise
accounts for the scale of the scatter. The original grouping of all
four misses at one speed is unusual. Fresh seeds cover the four missed
states only, leaving the speed dependence unresolved. There is no
basis here for a change in force normalization or scattering physics.

![Early V2 drag and V4 count contributions](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/slab-discrepancies.png)

*Left.* The five low-speed total-drag misses at oxygen speed ratio 2
are above the divider. The atomic-O miss at speed ratio 10 is below.
Crosses show the predicted effect of starting empty. Error bars show
one native standard error, combined in quadrature and divided by
three for the fresh three-seed mean. *Right.* Four original and five
repeat V4 drag misses at oxygen speed ratio 5. The connector from the
count term to the observed residual is the additional impulse term.
Both are in units of the same native drag uncertainty. Dashed lines
show the original pointwise limits. The label r denotes replicate
number within that state.

[Vector PDF](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/slab-discrepancies.pdf)
· [EPS](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/slab-discrepancies.eps)
· [V2 figure values](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/v2-selected.csv)
· [V4 figure values](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/v4-misses.csv)

### Original criteria, unchanged

| Native comparison | PASS | FAIL |
|---|---:|---:|
| V2 original 200 slots | 18 | 6 |
| V2 follow-up 200 slots | 7 | 11 |
| V2 follow-up 1,000 slots after 1,574 moves | 16 | 2 |
| V2 follow-up 1,000 slots after 2,574 moves | 15 | 3 |
| V2 follow-up 1,000 slots after 3,574 moves | 17 | 1 |
| V4 mixed grid | 20 | 4 |
| V4 mixed repeats | 27 | 5 |

There were zero errors or skips in the readback. Each V2 follow-up
row uses the same 18 independent runs at a different exposure.
All four V4 grid misses and five repeat misses were confined to drag.
The additional V2 400-slot outputs are diagnostic and receive no
historical verdict.

## Finite-time calculation

The archived executable starts with no gas and injects independently
through the Cartesian box. The archived `pic/pic.cpp` calls sampling
before boundary injection and motion. At the start of the fourth
window 175 slots have elapsed but only 174 moves have contributed.
Injection uses the remaining fraction of the first time step after
each Poisson arrival. Under free flight from a constant reservoir, at
a point \(x\) on a convex panel and velocity \(v\) the incoming flux
begins at

\[
 \tau(x,v)=\min_{i:v_i\ne0}\left\{
    \frac{x_i-b_i}{v_i}\right\},\qquad
 b_i=\begin{cases}x_{\min,i}&v_i>0\\x_{\max,i}&v_i<0.\end{cases}
\]

For a window of \(L\) slots starting after \(B\) moves the missing
fraction is \(q=\mathrm{clip}[(\tau/\Delta t-B)/L,0,1]\).
Average \(q(-v\cdot n)_+\) over uniform panel position and reservoir
velocity, multiply by area and species number density, and sum over
the six faces. This gives the absent hit rate. Weighting the integrand
by \(m(v-E[v_{\rm out}|v])\) instead gives the missing force in
newtons. The signed shift in drag is minus that force projected onto
the unit gas drift in mesh axes. Missing impacts can have either sign
in drag. For example the specular prediction at 85° and speed ratio 2
is a small **increase** of 0.281%.

The native box limits are (−1.320, −2.552, −2.614) through
(1.240, 2.504, 2.578) m. Each finest cell spans 1/24 of each box
dimension. The step is 0.3 times the cell diagonal divided by
8,000 m/s, or 12.00927376 µs. The analytical integration uses eight
independent five-dimensional Sobol scrambles with seeds 1808610000–07
and 65,536 points each. Each scramble uses common positions and
Gaussian variates across species and faces. Sum within a scramble
before estimating its uncertainty. For the O and total comparisons
the maximum estimated numerical SE is 0.00061 native SE, and the
maximum change from 32,768 points is 0.00105 native SE. These are
convergence diagnostics. Absence of a rare velocity in a quadrature
sample would by itself give a misleading zero.

| Selected early V2 quantity | Empty-box shift (%) | Original (%) | Three fresh seeds, mean (%) |
|---|---:|---:|---:|
| Specular 0° total, S=2 | −1.632 | −1.982 | −1.307 |
| Diffuse 0° total, S=2 | −1.913 | −1.535 | −1.877 |
| Diffuse 45° total, S=2 | −0.353 | −1.388 | −0.091 |
| Diffuse 75° total, S=2 | −1.366 | −2.308 | −1.879 |
| Diffuse 85° total, S=2 | −4.079 | −2.941 | −4.098 |
| Diffuse 0° atomic O, S=10 | < 0.000001 in magnitude | +2.137 | −0.066 |

For the last row a separate bound uses the maximum path to any corner,
the conservative lower time step and the peak Gaussian density in the
remaining velocity ball. The missing fraction of reference O drag is
bounded by \(2.03\times10^{-13}\). The run had 12,819 modeled O hits
against 12,554.8 expected. This accounts for +2.326 of the +2.362
native SE discrepancy.

| V2 ensemble | RMS vs steady (native SE) | RMS vs finite time (native SE) | RMS count residual vs finite time (Poisson SD) |
|---|---:|---:|---:|
| Original 200 slots, 48 quantities | 1.680 | 1.048 | 1.053 |
| Following 400 slots, same runs | 1.024 | 1.016 | 0.936 |
| Fresh 200 slots, 36 quantities | 2.903 | 1.128 | 1.056 |
| Following 400 slots, same repeats | 0.875 | 0.877 | 0.851 |

RMS summarizes the atomic-O and total quantities descriptively. They
are correlated. The largest residual relative to finite time in the
early repeats is −3.053 native SE for oxygen in diffuse 75° replicate
one. All components in these two early ensembles are within 3.100
native SE of the finite-time prediction. The subsequent 1,000-slot
windows retain six pointwise misses across 54 window comparisons,
with signs in both directions. Their count terms have the same sign as
the corresponding drag residuals. A conservative startup allowance
should be set before choosing the scored window of any future run.

## Independent steady force and uncertainty

The [analytic evaluator](test/goce_slab_moments.py) integrates the
incoming normal Gaussian with positive speed \(w\), including the
factor \(w\) for flux. It represents the DRIA tangent distribution
in polar coordinates. Given incident tangent speed \(r\), the mean
cosine relative to the tangential drift is \(I_1(x)/I_0(x)\), with
\(x=r|U_t|/\sigma_g^2\). This retains the mixed moment of tangential
velocity and the speed-dependent normal recoil in convention A.
For CLL the first moment of the outgoing normal speed is computed
using the confluent hypergeometric function and the second moment
is \((1-\alpha_n)w^2+2\alpha_n k_B T_w/m\). The tangent variance
per emitted component is \(\sigma_t(2-\sigma_t)k_B T_w/m\).
The two independent numerical orders are 64 and 96, with Gaussian
tails beyond 12 standard deviations omitted. Relative differences
against the frozen 336 species force vectors are at most
\(7.52\times10^{-15}\). The largest relative order change of the
second moment is \(7.11\times10^{-15}\).

For a given species let \(R\) be the physical steady hit rate and
\(Y=m(v-v_{\rm out})\cdot\hat U\) the signed single-molecule impulse.
Use the archived constant-weight rule independently as
\(g=W/\Delta t=n\sum_i A_i E|v_i|/500\), where \(A_i\) is one box
face area perpendicular to axis \(i\) and the absolute moment counts
both faces. The normal sampler cutoff at ten thermal units is negligible
for this sum. The computed particle weights and time steps agree with
every printed native echo. Each observed physical hit rate also agrees
with \(gH/L\) for its modeled count \(H\). With independent Poisson
arrivals and no repeat impacts on the convex slab,

\[
 \lambda=E[H]=LR/g,\qquad D=R E[Y],\qquad
 V=\operatorname{Var}(\widehat D)= Rg E[Y^2]/L .
\]

Use the raw second moment. Subtracting the squared mean impulse would
remove real count noise. The count term of a measured residual is
\(C=D(H/\lambda-1)\) and the remaining impulse term is
\(I=\widehat D-D-C\). Their variances are \(D^2/\lambda\) and
\(V-D^2/\lambda\). The latter term has conditional mean zero for
fixed count in steady flow. Sum contributions and variances by gas
in physical units before computing total z scores. The count split
against steady theory includes physical startup during early V2
windows. Its statistical interpretation applies to the late windows.

V4 has a conservative startup bound below 0.002682% of reference
drag across all gases at the selected states. For the two scored
quantities the bound is below 0.000057%. For all nine failed quantities the
count term has the observed sign. It explains 82.88–98.25% of the
**predicted variance**, and the largest absolute remaining impulse
term is 1.211 of its own standard errors. Native drag SEs across the
full V4 grid and repeats differ by at most 1.58% from independent
steady predictions. RMS standardized drag deviations over the seven
species, excluding the dependent total, are 1.034 (168 quantities)
and 1.000 (224 quantities). The corresponding count and impulse RMS
values for the 32 repeats are 1.003 and 0.999.

### How unusual are the drag misses?

The estimated correlation of atomic O and total is
\(\sqrt{V_{\rm O}/V_{\rm total}}\). Integrate the bivariate normal
inside both pointwise limits, then convolve Bernoulli probabilities
across independent runs. This large-count approximation treats the
native SE as its theoretical value and considers only drag. It
gives 2.29 expected misses in 24 original states, with probability
0.192 of at least four. For the 32 fresh runs the expectation is
3.06 with probability 0.187 of at least five. Each run counts once,
even if both quantities miss.

The original grid had 0, 4 and 0 misses at oxygen speed ratios 2, 5 and
10 respectively. The model gives probability **0.0127** for four or
more misses in any one of these three eight-state groups. This pattern
was singled out after seeing the grid. That probability accounts for
the three speeds only and excludes other possible retrospective
groupings. The eight pointwise seed-mean intervals in the fresh
[replicate report](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/slab-v4/report.json)
all include zero. They still permit nonzero biases and supply no new
controls at other speeds. An independent, balanced replication across
speed ratios with a predefined speed contrast would discriminate this
remaining question. No analytical failure has been reclassified.

## Reproduction

The archived linked N500 build at base revision
`079617526077489cacb81b1ac7ac6034b56f854c` used GCC 9.4, Open MPI 4.0.3,
the corrected normal-flux overlay and Mersenne Twister. Executable
SHA-256 is `12ca82934945d2f2a37c17ece90d2cc41383f6d630b0594cdd213689cbeafdde`.
Every archived run used one MPI rank and one thread. The offline reader
uses Python, NumPy, SciPy and Matplotlib. The following commands start
at the repository root and require intact archived build and run files.
Binding to one available logical CPU avoids threaded BLAS overhead.

```bash
archive=test_output/srcOrbiter
repeats="$archive/goce-workstreams-20261223-KMal3kNt/slab-v4"
campaign=$(mktemp -d "$archive/goce-slab-discrepancies-XXXXXXXX")
taskset --cpu-list 18 /usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p test_goce_slab_discrepancies.py -v
nice -n 10 taskset --cpu-list 18 /usr/bin/python3 -B srcOrbiter/test/goce_slab_discrepancies.py "$archive" "$repeats" "$campaign/analysis"
```

The [reader](test/goce_slab_discrepancies.py) verifies the older
native files against the prior integration receipt, checks repeat
inputs and verdicts, and hashes the source evidence before and after
analysis. Its [1,552 window rows](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/windows.csv)
cover the seven gases and total. The [report](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/final/report.json)
records the SHA-256 manifest, grid and executable identity, numerical
settings, steady predictions and statistical diagnostics.
The [eight offline checks](test/test_goce_slab_discrepancies.py)
cover flight time and sample overlap, zero-drift box flux, exact
third moments, wall-law limits, the DRIA mixed moment, Poisson
decomposition, shared oxygen and a deliberately wrong particle
weight. [Test log](../test_output/srcOrbiter/goce-slab-discrepancies-20261223-PLVfkCfn/tests.log)
