# A5 qualification reconciliation

**9 December 2026. Reconciliation at the start of the four full native MPI replays.**
The sequence below records the evidence for the controlled A5 chronology. The local finalizer publishes
the final A5 revision for A6 after the native scores, shard checks, and full-layout comparisons pass.
[A5 exit criteria](A5_CONTINUUM_CHRONOLOGY_PLAN.md#8-exit-gate-of-a5)

## Build and proof of identity

- The running qualification uses the sealed source snapshot at `53dfd46a6e2e80f3482b9993909b8d5cdcd3caf7`.
  FWE26's native executable SHA-256 is `52415178f07711118de6d26eca4808f915e248831892d695a12c208eb0db4b37`.
  FWE30 and the bounded candidate callbacks use `8f54389d2a1eacd4be44824328641f3d3462c7a74d8541b1b7408c0cd3ec2118`.
  The machine-readable index binds the layouts, build records, toolchain, source and fixture hashes and seed
  receipts. The current checkout differs in nine entries of the FWE26 input manifest. The index preserves
  that difference so a later checkout cannot silently inherit the qualification. [Reconciled index](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/A5_RECONCILIATION.json)
- The earlier **four-layout FWE26 and FWE30 passes** are retained. The current strict and ASan/UBSan scores
  reproduce both archived scientific digests. The earlier MPI binaries have different SHA-256 values.
  FWE26's native input records differ in six source/configuration entries, including `component_tests.cpp`,
  and FWE30's native build records differ in `component_tests.cpp` and `srcSEP/makefile`. Both native MPI
  layouts therefore have their own rows for the selected build under D12. [Original FWE26](../../../test_output/srcSEP/fwe26-qualification-attempt1/full-all.json) · [Original FWE30](../../../test_output/srcSEP/fwe30-engine.l1VH582G/four-layout.json) · [Current MPI launch log](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/a5-mpi-resume.log)
- The 30 November D1–D12 approval, 4 December D3/D12 clarifications and the 7 December FWE27 placement
  decision are in the plan. The 8 December decision removed the 15-minute timing gate. The frozen
  replicas, science tolerances, rank layouts and fault assertions remain the closure criteria.
  [Decisions](A5_CONTINUUM_CHRONOLOGY_PLAN.md#9-decisions-accepted-by-the-user-on-2026-11-30) · [Scheduled execution decision](A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications)

## Verdicts by test

| Case | Reconciled evidence | Current status |
|---|---|---|
| FWE01–FWE23 | **92** case/layout comparisons rechecked from the exact predecessor-only indices. Both indices include source strict/sanitized and one-/two-rank MPI, with separate Extended FWE22 receipts. Seeds, rank metrics and scientific CSVs agree with the A4 closure baseline. All five comparator self-tests passed. [A4 closure](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) · [Predecessor index comparison](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/a4-predecessor-comparison.json) | PASS |
| FWE24 | Reviewed independent continuum trace and 11 scientific CSVs in four layouts. The bounded candidate replay passed at one and two ranks. [Freeze and review](a5_reference/fwe24-independent-review.json) · [Four layouts](../../../test_output/srcSEP/a5-fwe24-native-20261205/all-layouts.json) | PASS |
| FWE25 | W1/E1/C1 approved reference hashes, strict and ASan/UBSan nominal runs, and both native layouts. The bounded candidate replay passed. [W1/E1 review](a5_reference/w1-e1-review.json) · [Linked and source evidence](../../../test_output/srcSEP/a5-freeze-review/combined-native/source-and-layouts.json) | PASS |
| FWE26 | Full **14,043 N=64** and **3,928 N=256** replicas per layout. Current strict and ASan/UBSan match the prior full scientific digest. Bounded partitions of one, two and eight shards match. [Reconciled index](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/A5_RECONCILIATION.json) | Native one- and two-rank replays pending |
| FWE27 | Weekly strict/sanitizer and both MPI layouts match all **22** scientific CSVs across five layout/rank outputs. The bounded nightly A5G4N01 passed on one and two ranks, including byte identity. The denominator check also passed. [Weekly full receipt](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/a5-g4-native-weekly/qualification.json) · [Reviewed reference](a5_reference/fwe27-tree-review.json) · [Nightly index](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/A5_RECONCILIATION.json) | PASS |
| FWE28 | Fresh strict and ASan/UBSan S1/G4/G4-2 checks passed with identical CSVs. Same-executable FWE25 and WKB01–08 passed. Both bounded native candidate layouts passed. [Fresh source replay](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/reconciled-fwe28-source) · [S1 review](a5_reference/s1-review.json) | PASS |
| FWE29 | The registered source suite passed **15/15**, including the added L1-P two-entry-point control. The linked qualification covers L1-P, L1-PI, L1-S, L1-X and 64-particle P1. The bounded candidate replay passed at one and two ranks. [Registered source retest](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/reconciled-fwe29-registered/run_all_test.json) · [Prior four-layout receipt](../../../test_output/srcSEP/fwe29-native.ioBv5QVv/qualification.json) | PASS |
| FWE30 | Full **130,442 engine** replicas and **2,087,072 independent reference** replicas. All 16 strict and all 16 ASan/UBSan shards completed. Current source layouts match the prior full scientific digest. The current builds also passed all **12** bounded layout/partition combinations for one, two and eight shards. [Bounded comparison](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/fwe30/bounded-all-current.json) · [Reference coverage](../../../test_output/srcSEP/fwe30-reference-attempt1/coverage.json) | Full native one- and two-rank replays pending at reconciliation |
| FWE31 | Replay, transitions, X1 and exact cuts passed in strict and sanitizer builds, at both linked layouts and on the bounded candidate. All three effective seeds in the linked campaign retained their own 256-bit comparison. [Linked receipt](../../../test_output/srcSEP/fwe31-native.oh6l3vjx/qualification.json) | PASS |

## A5.12 named assertion audit

The table follows the order of the 36 rows in plan §8. Each listed control trips the named physics assertion.
An earlier tool failure or an unrelated guard would leave its row open. Detector strings in monospace are
the recorded failing coordinate or predicate. The audited calculations use the original operand allowances.

| Fault | Required detector and observed evidence |
|---|---|
| K8 stale rates | FWE27 items 1 and 3. Binomial classes fail in all four G4 cases. The matching cut-audit files give relative rate errors 0.741–0.968 against `2.84217e-14`, failing the independent rate identity. |
| K9 clock redraw | FWE31 item 3. Compiled mutation fails `material cut lost residual depth or next deadline`. |
| K10 start background | FWE27 item 1 fails binomial classes in all four G4 cases. FWE29 item 6 fails `magnetic_T` at half-step zero using the collision-view readback. |
| K11 stale budgets | FWE29 item 3 fails `reset_hi_J` on L1-P at half-step zero. |
| K12 reservoir recapture | FWE29 item 4. The relabelled reservoir reaches the cap calculation. All eight L1-S cuts have different donor identities and excess inflow beyond the frozen bound. |
| K13 double pressure payment | FWE29 items 1 and 5. The planted pressure debit fails `outer total-energy ledger exceeds the per-cell operand bound`. On the clean L1-PI readback, the mechanical receipt passes its separate comparison. Adding the independently scored boundary pressure to the otherwise balanced compression account breaches the bound at all four outer steps. |
| Lower cap pressure reversed | FWE29 item 5, L1-X fails `half 0 1/Plo/0`. |
| Upper cap pressure omitted | FWE29 item 5, L1-X fails `half 0 1/Pcap` after the per-cap checks pass. |
| K14 Lie reported as Strang | FWE27 item 1 fails all four binomial class sets. FWE28 item 3 gives S1 Lie orders 0.970–0.996. Items 5 and 6 give both G4 and G4-2 tree orders outside the Strang interval. |
| K15 orbit retained | FWE27 item 3 detects the rate-identity failure in all four deterministic preparations. |
| K16 stale destination rates | FWE31 item 7 fails `fixed_destination/rate/0` with the retained source clock. |
| Shared-face omission | FWE31 item 7 fails the affected X1 cell's `per-cell operand bound` at key 0. |
| Shared-face reversal | FWE31 item 7 fails the affected X1 cell's `per-cell operand bound` at key 0. |
| R midpoint resistance | FWE24 item 1 fails `exact resistance hit probability`. |
| R drops the Jacobian from the pitch measure | FWE24 item 3 fails `two-bin equilibrium`. |
| R drops the energy from the chart measure | FWE24 item 5 fails `direct d^3 p`. |
| R whole-wave magnetic debit | FWE24 item 4 fails `face total energy`. |
| R diagonal sink | FWE24 item 4 fails `generator column mass`. |
| FWE27 truncated-moment denominator | FWE27 item 2 fails `eight-path truncated moment denominator`. |
| C1 replaces A3 edge rate | FWE25 items 1 and 3. The mutated nominal W1/E1 run fails 70 independent rate/history criteria. |
| WKB doubled compression exponent | FWE27 item 4 fails the compression identity in four cases. FWE29 item 9 fails `wave_after_J` at half-step zero on L1-P. |
| Rebase skips clock re-anchoring | FWE31 item 3 fails `material cut lost residual depth or next deadline` in the separate consumed-depth mutation. |
| Rebase publishes partial state | FWE31 item 6 fails `rejected rebase partially committed its private cell`. |
| Rebase tolerates one-ULP no-op | FWE31 item 5 fails `one-ulp momentum skipped orbit rebuild`. |
| Closed collision cut | FWE31 item 9(a,b) fails `a deadline equal to the cutoff fired on the old background`. |
| Due normalization missing | FWE31 item 9(d) fails `half-open advance lost due normalization`. |
| Duplicate cross-cell key | FWE31 item 7 fails `driver admitted duplicate key`. |
| Arrival and departure flags ignored | FWE31 item 7 fails `identical numeric spectrum hid an arrival or a departure`. |
| Discard charged on read | FWE31 item 5 fails `initial no-op lost a nonzero unprojected tail`. FWE29 item 3 separately fails `no-op damaged two-limb budget` on L1-S. |
| Migration receipt reversed | FWE31 item 7 fails the X1 `per-cell operand bound` at key 0. |
| Cached-rate fallback omitted | A5.7 G4-D detects the wrong exact-law class in both depth fixtures, above six binomial SE, with the correct fallback active in the nominal solver. |
| Material velocity divergence inverted | FWE29 item 2, L1-P fails `map_par_relative_error`. |
| Material strain inverted | FWE29 item 2, L1-X fails `parallel_strain_error`. |
| Material equation left in reduced mode | FWE29 item 2 fails `map_par_relative_error` on L1-P and `parallel_strain_error` on L1-X. |
| Both WKB entry points called | FWE29 items 9 and 13. L1-P and L1-PI each fail `wave_after_J` at half-step zero in strict and ASan/UBSan controls. The L1-P variant now runs in the registered FWE29 fault matrix. |
| Spectral work before spatial transport | FWE29 item 13, L1-PI fails `wave_after_J` at half-step zero. |

[FWE24 faults](../../../test_output/srcSEP/a5-fwe24-reference-20261205/mutations-strict/results.json) ·
[FWE25 C1 mutant](../../../test_output/srcSEP/a5-freeze-review/nominal-C1-mutation/scored/result.json) ·
[FWE27 faults](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/a5-g4-chronology/strict/controls/results.json) ·
[Denominator fault](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/a5-named-controls/a5-g4-denominator/result.json) ·
[FWE29 faults by item](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/a5-named-controls/a5-fwe29-ledgers) ·
[FWE29 L1-P added detector](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/focused-fwe29-P-double-entry) ·
[FWE31 exact fault receipts](../../../test_output/srcSEP/fwe31-native.oh6l3vjx/qualification.json) ·
[G4-D cached-rate readback](../../../test_output/srcSEP/a5-x1-precision-20261204/registered-final/a5-reference/simulator-report)

## Forced ledger and rollback attachments

- **FWE29 L1-X.** The accepted discrete replay checks eight material half steps with exactly one forced
  `PlusPlus` mark at time zero and no natural firings. The readback records a magnetic debit of
  `2.69067980777991158972e-11 J`, signed escape, individual cap and lateral pressure terms, the cap sum,
  and the independent bounds. Separate refinement rows measure the closed-map error. The reviewed libm
  and signed allowances, forced-event comparison, and both face controls are pinned in the index.
  [L1-X oracle](a5_l1x_reviewed.json) · [Libm review](a5_l1x_libm_reviewed.json) ·
  [Allowances](a5_l1x_allowances_reviewed.json) · [Native L1-X ledger](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/candidate-nightly-1/FWE29/artifacts/FWE29/replicate-0/FWE29-L1-X.csv)
- **FWE31 X1 and rollback.** The canonical effective seed is `20261129`. The second-material-half cap
  refusal is required after the collision candidate reaches its terminal depth vector. The scorer
  checks the observed ordered event, immediate reader rates, terminal depths, and equality of the
  before/after committed images. The two fault receipts independently expose a leaked budget limb and
  a leaked event index. Use the recorded Python 3.14 runtime to regenerate the compiled X1 table byte
  for byte. Python 3.8 changes five binary64 static-ledger encodings by one rounding unit.
  [256-bit reference](a5_x1_reviewed.json) ·
  [Native ordered trace](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/candidate-nightly-1/FWE31/artifacts/FWE31/replicate-0/FWE31-X1.csv) ·
  [Native residual clocks](../../../test_output/srcSEP/a6-a4-clean.0bjr9gNS/candidate-nightly-1/FWE31/artifacts/FWE31/replicate-0/FWE31-replay.csv) ·
  [Rollback and cut mutations](../../../test_output/srcSEP/fwe31-x1-cuts.ePKhw6kh/controls-strict/result.json)

## Final checks after MPI

The persistent command sequence revalidates all shard receipts, compares the four FWE26 scores in fixed
replica order, and verifies the full FWE30 science and achieved power across layouts. Record those results
and the SHA-256 of the closure snapshot in `STATUS.md` before admitting A6. The final pin applies to that
verified snapshot and the supported controlled A5 domain.
[Resume commands](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/resume-a5-mpi.py) ·
[Receipt audit and generator](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/reconcile-a5.py) ·
[Publication log](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/a5-publication.log)
