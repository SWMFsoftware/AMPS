# GOCE sampling precision with correlated windows

Publication Round 3 Stream A uses the 64 independent six-rank
trajectories from Round 2 and eight prior N500 trajectories at each of
the three matching GOCE epochs. It keeps the historical and Round 2
cohorts separate. All runs use the same corrected normal-flow build,
same realized mesh and per-epoch gas, and the original uniform 400 K
DRIA wall setting. The comparisons do not introduce observations.

## Calculation

Reopen the frozen Round 2 plan and verify each trajectory's native
receipts and force histories. Require the reconstructed CSV to match
its archived counterpart byte for byte. Reopen the historical audits
and verify matching decks with the run seed and stopping iteration
removed, fixed-state records and realized volume mesh digests. All six
rank seeds per trajectory must remain disjoint. Both cohorts expose
W0–W3 in independent *runs*. Adjacent windows from one trajectory
share its evolving particle state. The unit of replication is a
whole trajectory.

At each fixed epoch, estimate the covariance matrix S across
trajectories, centering each window by its own mean. For a contrast
with window coefficients a, report the empirical variance aᵀSa,
the empirical diagonal term Σ aᵢ²Sᵢᵢ and their difference. The native
diagonal-only comparator is the mean over trajectories of
Σ aᵢ²sᵢ², where sᵢ is the native per-window hit-based standard
deviation projected onto the same flight direction. All these
variances have units (µm/s²)². The historical native formula assumes
independent hits within windows and omits covariance between
windows. The empirical diagonal isolates the latter contribution.

Report the sample SD of the per-trajectory observable, its SE for
the ensemble mean and pointwise Student-t intervals. Express each
precision scale as a percentage of the absolute W0 mean in its
cohort. The existing 0.2% target provides a reference scale. The SD,
SE and 95% half-width answer different questions. Pointwise
intervals for the SD use the independent-normal-seed approximation.
Ratios and covariance contributions use percentile intervals from
19,999 bootstrap samples of complete trajectories within each
cohort and epoch. For cohorts of eight or twelve trajectories,
treat these bootstrap ranges as descriptive sensitivity estimates.
The F intervals in the cross-cohort table are pointwise
and assume independent normal trajectory means.

Compare W1 alone with the equal-exposure W1–W2 and W1–W3 pools.
Retain signed startup contrasts W1 minus W0, W2 minus W0 and the
W1–W3 pool minus W0. These retrospective calculations supplement
the registered Round 2 analysis, which retains its original four
primary decisions. Even a precise late mean at a fixed state cannot
establish a small startup bias, a time-step or mesh convergence
limit, or the uncertainty at a different orbit epoch or wall law.

## Results from 24 December 2026

The verified readback used 88 matched trajectories and 528 distinct
rank seed IDs. The older 001 and 050 results have no Round 2
counterparts and are outside this comparison.

| Epoch | Historical pooled variance / native | Round 2 pooled variance / native | Round 2 single-run SD (% of W0) | Round 2 ensemble 95% half-width (% of W0) |
|---|---:|---:|---:|---:|
| 013 | 1.200 | 1.082 | 0.240 | 0.093 |
| 025 | 0.212 | 0.247 | 0.111 | 0.071 |
| 038 | 2.388 | 0.693 | 0.194 | 0.082 |

At 025 the covariance contribution was −0.622 times the native
variance in the historical cohort and −0.614 in Round 2. In the
pooled variance this term offset about three quarters of the
empirical diagonal term in both cohorts. At 038 the covariance
contribution changed sign. The historical SD would have predicted a
Round 2 ensemble SE of 0.00826 µm/s² at 038. The observed estimate
is 0.00445 µm/s² from 24 trajectories. This variation across cohorts
and states argues against applying a common adjustment to the
native formula.

The Round 2 pooled-minus-W0 startup contrast pointwise intervals
are [−0.0291, +0.0020], [−0.0157, +0.0159], and [−0.0376,
+0.0128] µm/s² at 013, 025, and 038, respectively. The force mean
from W1–W3 has a pointwise interval narrower than the 0.2% scale in
each Round 2 cohort. At 013 and 038 the startup contrast intervals
still include shifts exceeding 0.2% of the W0 mean in magnitude.
The diagnostics leave production window qualification open.

[Precision table](../test_output/srcOrbiter/goce-publication-r3a-20261224/results/covariance-precision.csv)
· [Cohort comparison](../test_output/srcOrbiter/goce-publication-r3a-20261224/results/cross-cohort.csv)
· [Figure](../test_output/srcOrbiter/goce-publication-r3a-20261224/results/goce-covariance-precision.png)
· [Manifest](../test_output/srcOrbiter/goce-publication-r3a-20261224/results/summary.json)

## Reproduction

From the AMPS root use a fresh output directory whose parent exists.
The script reads the existing local native records and frozen plans
under `test_output/srcOrbiter`. It needs no new solver runs. The
manifest records both cohort sizes, native data hashes and output
hashes.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  srcOrbiter/tool/goce_publication_round3a.py \
  test_output/srcOrbiter/goce-publication-r3a-readback
```
