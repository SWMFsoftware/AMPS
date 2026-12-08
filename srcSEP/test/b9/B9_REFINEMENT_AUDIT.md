# B9 single-branch feedback refinement audit, 5 December 2026

The audit tests whether earlier-signaled feedback survives comparison with the independent host-batched reference for the exact native mesh. Both preparations use the forward propagation branch. Growth and damping denote opposite signs of the initial pitch anisotropy. Each trial runs for 2,400 s. The 144 refinement pairs and the two long integrated campaigns use different seed sets.

## Integrated work

Each native arm supplies particle work in joules, the sum of statistical weight times final minus initial kinetic energy. Live waves receive the opposite total energy change. The frozen arm keeps the seed spectrum fixed and books the work externally. We subtract frozen from live within each seed. The independent B11 master equation uses the native 16-speed mesh and a maximum pitch spacing of 0.025. It keeps wave coefficients fixed within each host interval.

| Preparation at 250 m⁻³, 60 representatives, 100 s | Complete pairs | Native contrast (mJ) | Matched reference (mJ) | Native minus reference, marginal 95% interval (mJ) |
|---|---:|---:|---:|---:|
| Growth | 816 | −0.589 | −0.607 | [−0.139, +0.175] |
| Damping | 1,820 | −0.539 | −0.600 | [−0.045, +0.167] |

The fresh eight-key ensembles change one axis at a time. For each adjacent pair of levels we compute the native change in contrast on the same keys, then subtract the matched reference change. For 50 to 25 s the error intervals are [−0.082, +0.289] mJ for growth and [−0.236, +0.249] mJ for damping. For 60 to 80 representatives they are [−2.490, +2.584] and [−1.526, +1.986] mJ. Particle-weight uncertainty exceeds the entire integrated feedback signal.

## Resolved-bin feedback and refusals

At 600 m⁻³ with 12 representatives the growth contrast at 800, 1,600 and 2,400 s is +22.38, +40.26 and +62.20 mJ. The matched predictions are −1.93, −7.37 and −15.19 mJ. All eight pairs completed. The final difference is +77.39 mJ with a standard error of 12.24 mJ. At 30 representatives the final native contrast is +16.93 mJ, a difference of +32.12 mJ with standard error 11.75 mJ. The sign discrepancy is visible by the first cut at 12 representatives. A marginal interval at one of many inspected cuts does not identify its cause. The archived data support inspecting the first host intervals and per-bin work at reduced particle weight before freezing a resolved feedback score.

At 3, 12 and 30 representatives, respectively, full-window refusals among eight growth trials number 4, 0 and 0. Damping counts are 7, 1 and 0. If any live trial refused we report the frozen-arm history and refusal probability only. A zero count in eight trials still admits a 43.8% marginal one-sided 99% upper refusal probability. Common keys across settings cannot be pooled as independent trials. Across eligible groups 264 interval traces yielded cumulative work at all three cuts. The largest discrepancy between summed final work and independently decoded particle endpoints was 6.67 × 10⁻¹⁵ J or less.

## Weekly budget and remaining qualification

For planning we use the one-sided 90% upper estimate of the paired variance under a normal model. With 1% two-sided size and 90% power the estimated number of pairs to detect a specified nonzero effect is the upper variance times the squared sum of the two normal critical values, divided by the squared effect. The ideal wall time uses observed pair durations divided over eight slots. These estimates exclude build time, multiplicity, refusal qualification and bias.

Even detecting a 60-to-80 representative shift as large as the entire matched feedback signal would take about 17.4 h growth or 8.4 h damping. The equivalent 50-to-25 s host-step experiment is about 0.23 h or 0.42 h. For the original integrated setting, detecting the full signal alone costs 1.35 h and 1.31 h per preparation from the larger cohorts. Both preparations together exceed the weekly two-hour cap before the other tests. Prioritize the planned conditional interval-work variance reduction for integrated particle-weight comparisons. For resolved storage first diagnose the growth work by bin and interval. A fresh refusal bound, bias allocation and a powered comparison remain required for closure.

## Replay

Run from the AMPS checkout using Python with SciPy. Choose unused output paths. The scripts only read existing native receipts. Interval uncertainties are marginal, with independent keys within each cohort and covariance preserved within pairs.

```sh
q=test_output/srcSEP/b9-refinement.9KZCP5LP
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/analyze_feedback_refinements.py \
  "$q/paired" test_output/srcSEP/b9-long-paired-20261204 \
  test_output/srcSEP/dual-track-20261204/b-clock/b9-single-branch-replay.json /tmp/b9-endpoint-review.json
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_refinement_histories.py \
  "$q/paired" /tmp/b9-endpoint-review.json /tmp/b9-history-review.json
/usr/bin/python3 -B srcSEP/test/b9/test_refinement_audit.py
```

The endpoint and history receipt SHA-256 values are respectively `5fe33792002641c157604118e9607e66690b31caf0508b48a96b6affed792af8` and `b42b750e4be04dbff35a6783362db8d12c8e29c7036ec72cd8f2d5e4ef2a9556`. The receipts include digests of their pair and trace inputs.
