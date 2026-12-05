# Frozen-work control for the signed B9 feedback pilot

This development preflight asks whether using the frozen-arm particle work as a control variate would let both signed integrated-storage preparations fit the two-hour weekly slot. It replays the archived B11 one-branch, one-rank pilots at 250 m⁻³, on 24 host steps of 100 s. The pitch jump conserves energy in the wave frame. The per-particle plasma-frame energy change is proportional to the signed wave-frame pitch increment. The stored work is the ensemble sum of those changes, in joules. The live arm updates the branch energy after each batch. The matched frozen arm holds its energy at the 1 J seed and uses the same keyed random stream. Each seed contributes one pair at the full 2,400 s exposure. Resolved storage and the higher-density pilots are separate experiments.

## Estimator and resource calculation

Write the signed native contrast as `Y = L − F`, where `L` and `F` are live and frozen plasma-frame particle work. The independent master-equation reference on the native pitch mesh supplies a proposed frozen expectation `m_F`. Its final value is −0.0528560 J for growth and +0.0528560 J for damping. The independent continuum contrast used for detection sizing is −0.000631492 and −0.000623476 J, respectively. Both prepared populations use the same propagation branch. Growth or damping refers to the sign of the prepared anisotropy.

For each preparation, fit `β = Cov(Y,F)/Var(F)` on its four three-representative pilot seeds. Evaluate `Y* = Y − β(F − m_F)` on the four 15-representative seeds and four 60-representative seeds. Those two groups and the training group have disjoint keys. This is a training/holdout test of transferring a slope between representative counts. The record retains all 24 pairs and their native process timings. A missing or duplicate key is an input error. A resource refusal in any of the three groups disables unconditional sizing for that preparation and remains in the receipt.

The eight-slot wall estimates use the mean observed pair process time and a marginal upper 90% variance estimate at three degrees of freedom. With independent Gaussian evaluation pairs and a fixed training slope, this is `s² · 3 / χ²₀.₁(3)`. The projected pair count is `ceil[(z₀.₉₉₅ + z₀.₉)² · upper_variance / δ²]`. This calculation assigns zero systematic bias and addresses one two-sided detection test with 90% power. Build time, other mandatory weekly tasks, refusal bounds, family multiplicity and agreement all require additional resources. Matched-mesh reference work can differ from the finite-marker expected frozen work. The diagnostic centering error is `|β| · |E[F] − m_F|`, bounded here with a marginal Gaussian Student interval. Four held-out draws provide three degrees of freedom. Both variance and centering estimates are uncertain.

| Preparation | Representatives | Adjusted/raw sample variance | Pairs at upper variance | Eight-slot hours | Centering upper limit / expected effect |
|---|---:|---:|---:|---:|---:|
| Growth | 15 | 0.887 | 3,176 | 7.80 | 3.46 |
| Growth | 60 | 1.614 | 816 | 5.50 | 3.80 |
| Damping | 15 | 0.972 | 422 | 0.98 | 5.41 |
| Damping | 60 | 1.035 | 1,820 | 10.68 | 4.49 |

The fitted `β` values are +0.09315 and −0.07289. At the same representative count the two signed preparations would need 8.79 h or 16.18 h of ideal total wall time. Four pairs in each group give weak evidence about the population variance. This control does not support launching a scored two-hour campaign or assigning a finite-weight bias allowance.

## Replay

The compact record contains the 48 arm outcomes and times, the two frozen expectations, model/mesh and executable identities, and SHA-256 digests of the two input archives. The stored native product predates the refined reference, so both fixture identities are retained. The sign, layout, keys, represented counts and exposure define the pairing. The script exercises negative controls for missing and reused keys, a retained refusal, and the sign of the fitted coefficient. From the repository root, with Python and SciPy available, run

```sh
python3 -B srcSEP/test/b9/preflight_frozen_work_control.py \
  --receipt srcSEP/test/b9/frozen_work_control_pilot.json --output /tmp/b9-frozen-work-replay.json
```

To reconstruct the entire compact record from the original evidence, run

```sh
python3 -B srcSEP/test/b9/preflight_frozen_work_control.py \
  --weekly test_output/srcSEP/b11-development/weekly/results.json \
  --reference test_output/srcSEP/b11-review/refinement-final.json \
  --output /tmp/b9-frozen-work-from-archives.json
```

The [B11 reference](../../validation/physics/b11_legacy_benchmark_reference.py) defines the frozen master equation. The [signed pilot audit](audit_feedback_pilots.py) also checks the higher-density and resolved pilot cohorts and their resource refusals.
