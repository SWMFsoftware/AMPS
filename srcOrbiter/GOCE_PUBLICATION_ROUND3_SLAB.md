# Mixed-gas slab uncertainty and missed checks

Round 3 Stream B reopens all 192 one-rank runs from the balanced
[Round 2 design](GOCE_PUBLICATION_ROUND2_SLAB.md). The 24 cells contain
both wall laws, four incidence angles and three oxygen speed ratios
with eight fresh seeds per cell. Each trajectory contributes its final
1,000-slot window. The original thresholds and two registered speed
contrasts govern the archived Round 2 verdicts. The scatter and
residual decompositions below are exploratory analyses of those runs.

## Results

The native readback on 24 December 2026 reproduced 182 passes and
10 failures with zero solver errors. The signed location and increased
dispersion tests at oxygen speed ratio 5 retained their Holm-adjusted
p-values of 0.80930 and 0.84223. The final diagnostic verified 1,920
native file hashes and every result receipt before reading the force
and hit counts. [Round 2 readback](../test_output/srcOrbiter/goce-publication-r3b-20261224/r2-readback/report.json)
· [Round 3 manifest](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/report.json)

Each failed run missed exactly one scored drag check. Five were
negative atomic-oxygen errors and five were positive mixture errors.
All scored Cartesian components passed. The hit-count contribution
has the sign of the discrepancy in each failure and accounts for
75.5–108.3% of its magnitude before adding the signed impulse remainder.
The largest absolute impulse remainder is 1.69 of its predicted
standard deviations. The archive records accepted wall hits and
their impulse moments. A hit-count deviation can reflect fluctuations
in reservoir emission or which particles reach the plate. The native
force files do not contain the matched emitted-particle counts needed
to separate those contributions. [Failed checks](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/failed-gates.csv)
· [PNG figure](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/slab-scatter-and-failures.png)
· [EPS figure](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/slab-scatter-and-failures.eps)

| Drag contribution | Empirical variance / oracle | Conditional 95% interval | Empirical variance / native | Mean signed error (%) | Pointwise 95% interval (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Atomic oxygen | 1.056 | 0.845 to 1.356 | 1.056 | −0.0313 | −0.1369 to +0.0743 |
| Other gases | 0.815 | 0.653 to 1.047 | 0.814 | +0.0550 | +0.0083 to +0.1017 |
| Mixture | 0.759 | 0.605 to 0.982 | 0.759 | +0.0444 | +0.0045 to +0.0843 |

The table gives equal weight to each cell. The mixture variance ratio
includes contributions of 0.078 from oxygen variance, 0.753 from the
other gases and −0.071 from twice their covariance, each relative to
the full predicted mixture variance. The mean of the eight-seed
within-cell estimates is therefore below one, partly due to negative
cross-gas covariance. The sampled native drag standard errors agree
within 1.53% of the independent predictions for both scored quantities.
These contrasts retain heterogeneity. The 24 individual observed-to-oracle
ratios span 0.170–2.021 for oxygen and 0.159–1.822 for mixture drag. The
pointwise intervals are unadjusted. The nonzero intervals are candidates
for independent follow-up. [Cell estimates](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/cells.csv)
· [Pooled estimates](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/pooled.csv)
· [Mixture covariance](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/mixture-covariance.csv)

Under the independent steady compound-Poisson benchmark and a
large-count Gaussian approximation, the two original pointwise drag
thresholds imply an expected 18.34 trajectories with an oxygen or
total drag miss. The calculation treats the two checks within a
trajectory as correlated because they share the oxygen contribution.
The observed count of 10 gives a model upper-tail probability of
0.990. This descriptive check assesses excess misses and makes no
claim of calibration of their lower-tail count. It imposes the
oracle variance and zero cross-species covariance. Its assumptions
have more influence when interpreting the lower pooled mixture
variance than when preserving any single native verdict.

## Estimates and reproduction

The [independent slab moments](GOCE_SLAB_DISCREPANCIES.md) evaluate the
compound-Poisson count and impulse terms at the archived gas and wall
state. With steady reference drag \(D\), expected count \(\lambda\),
measured hits \(H\), and measured drag \(\widehat D\), the residual
decomposes into \(C=D(H/\lambda-1)\) and \(I=\widehat D-D-C\). The
steady variance of the count contribution is \(D^2/\lambda\). Sum
the six non-oxygen contributions and the total in newtons before
normalizing. Positive drag is the force on the body along the gas drift.

Center each cell about its own seed mean to estimate the residual
variance with seven degrees of freedom. Compute the ratios relative to
the fixed oracle variance and the mean squared native standard error
in that cell. Across cells, average those dimensionless ratios with
equal weights. The oracle-relative intervals are conditional on
independent, approximately Gaussian seed residuals. Cell intervals
invert the chi-square scale. The pooled intervals use a
Satterthwaite approximation for independent scaled variances. The
equal-cell average of the signed, percentage residual uses a Welch
interval with cell variances and unit checks retained. Native ratios
are descriptive because the native standard errors come from the
same trajectories. The full within-cell contribution includes
twice the sample covariance of count and impulse. [Run-level contributions](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/runs.csv)

From the AMPS root, use the existing archived runs and a fresh
destination for each readback. The first command performs the linked
native audit from Round 2 again. The second verifies the original
completed report and every referenced native file. It produces the
additional exploratory tables and figures.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
input=test_output/srcOrbiter/goce-publication-r2b-20261223
output=test_output/srcOrbiter/goce-publication-r3b-recheck
/usr/bin/python3 -B srcOrbiter/test/goce_publication_r2b_finalize.py audit "$input" "$output/native"
/usr/bin/python3 -B srcOrbiter/test/goce_publication_r3b.py "$input" "$output/diagnostics"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_goce_publication_r3b.py' -v
```
