# B9 resolved feedback over the full 2,400 s window

This development diagnostic follows the forward propagation branch of the stationary 600 m⁻³ proton shell. Growth and damping label opposite initial pitch anisotropies. It replays the original eight keys at each of 12 and 30 representatives per occupied pitch node. The live and frozen arms have identical initial waves, cohorts and random keys. Each native batch lasts 100 s.

## Results on 5 December 2026

Of the 64 one-rank native arms, 63 completed all 24 batches. The remaining damping live arm (12 representatives, seed 261210001) reproduced its original refusal in bin 34 with the same signed energy debit. All 63 completed runs reproduced the original particle snapshot file, aggregate work CSV and native wave-bin CSV byte for byte. Their count-based work passed the interval ledger checks. Both independent mean-field arms agreed with the B11 reference to the existing 10⁻⁸ J allowance at all three cuts, and the growth reconstruction reproduced the earlier 200 s diagnostic. The registered B9 source suite, including strict and sanitized exchange runs, eight planted faults and the new count-trace checks, passed.

| Preparation | Measured contrast at 2,400 s (mJ) | Conditioned (mJ) | Mean field (mJ) | Conditioned minus mean field, marginal 95% interval (mJ) |
|---|---:|---:|---:|---:|
| Growth, 12 | +62.20 | +46.33 | −15.19 | +61.52 [45.91, 77.14] |
| Growth, 30 | +16.93 | +15.07 | −15.19 | +30.26 [19.97, 40.54] |
| Damping, 12 | — | — | — | 1 of 8 live trials refused |
| Damping, 30 | +9.52 | −0.02 | −13.51 | +13.49 [5.14, 21.83] |

At 800, 1,600 and 2,400 s the growth joint interaction contributes +15.09, +41.80 and +66.90 mJ at 12 representatives, and +6.72, +17.51 and +28.17 mJ at 30. The matched-key 30-minus-12 change in the final conditioned excess is −31.27 mJ (marginal 95% interval −54.34 to −8.19 mJ). At 30 representatives in damping, +26.07 mJ of interaction is partially offset by −5.74 mJ from the population and −6.84 mJ from the waves. At each complete setting the marginal interval for measured minus conditioned contains zero. Individual seeds, signed bins and interval histories remain available for independent inspection.

The sampled particle–wave interaction persists through the scored window and decreases with particle weight in growth. Even the lower end of the 30-representative growth excess exceeds the magnitude of the mean-field signal. These two marker levels cannot certify convergence to an accuracy target. No powered B9 verdict is issued. A further comparison needs a lighter-weight level, enough complete damping trials to bound refusal probability, and a frozen accuracy allowance.

[Machine-readable results](../../../test_output/srcSEP/b9-bin-window.JNLiqO86/audit/results.json) · [Build and input provenance](../../../test_output/srcSEP/b9-bin-window.JNLiqO86/provenance.json) · [B9 source suite](../../../test_output/srcSEP/b9-bin-window.JNLiqO86/b9-source.log)

## What is measured

At each of 25 committed cuts the native observer records the physical count on each occupied resonant node, grouped by wave-frame momentum and pitch. A count is the sum of marker weights. Empty nodes are recovered from the initial mesh. Across a reflecting wall the particle current is zero, so the net rightward crossings of a pitch link equal minus the change in the total count to its left. Multiplying by γ_A v_A p′ Δμ gives signed particle work in joules. This identity counts recrossings with their proper sign. Initial and final particle files, all 24 aggregate receipts and all wave-bin energies must match the original archived run byte for byte. Each live bin must independently pay minus half the particle work. The frozen arm books the work outside its fixed wave reservoir.

For a beginning-of-interval count N and spectrum W, write R(N,W) for the vector of expected work by bin over 100 s. The independent tridiagonal matrix exponential computes R for the native pitch mesh and clock. It averages over future jumps with the waves held fixed until the host cut. The paired *conditioned* work sums R over the live arm's own realized history minus R over the frozen arm's own realized history. After 200 s their initial counts for the next interval generally differ. The *mean-field* history instead advances expected counts in each arm, with the live wave update −R/2 applied at each cut. Independent B11 integration checks each arm at 800, 1,600 and 2,400 s.

To trace the excess conditioned work, use the same interval's mean-field values N₀ and W₀. Three contributions add exactly to R(N,W) − R(N₀,W₀):

- The population contribution is R(N,W₀) − R(N₀,W₀).
- The wave contribution is R(N₀,W) − R(N₀,W₀).
- The interaction is R(N,W) − R(N,W₀) − R(N₀,W) + R(N₀,W₀).

The interaction measures the effect of using the two departures together in a given trial. The frozen arm has zero wave and interaction terms. Measured minus conditioned work retains sampling noise from jumps within a batch. Comparisons between marker levels difference matched keys before computing uncertainty. Marginal Student intervals describe the eight independent full-window keys at each complete setting. A refused live trial precludes a population-level full-window contrast at that setting. The receipt retains the refusal, the complete frozen histories and individual surviving pairs.

## Reproduction

From the checkout, use the linked field-line executable rebuilt with the window count observer. Choose unused output directories.

```sh
archive=test_output/srcSEP/b9-refinement.9KZCP5LP/paired
python3 -B srcSEP/test/b9/replay_resolved_growth_prefix.py /path/to/amps /tmp/b9-window-native "$archive" --full-window
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_resolved_window.py \
  /tmp/b9-window-native "$archive" /tmp/b9-window-audit \
  --prefix-receipt test_output/srcSEP/b9-bin-prefix.xq0mExvO/final-audit.json
/usr/bin/python3 -B srcSEP/test/b9/test_resolved_window.py
/usr/bin/python3 -B srcSEP/test/b9/test_resolved_growth_prefix.py
```

The JSON report holds cumulative paired estimates at every 100 s cut, per-arm seed histories and input hashes. Each compressed NumPy file retains the signed per-interval, per-bin contrast for every complete pair in that setting, in the seed order recorded in the file. No held-out observations or event data enter this stationary test.
