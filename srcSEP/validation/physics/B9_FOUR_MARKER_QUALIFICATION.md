# B9 four-marker exchange and feedback qualification

**Closed 10 December 2026 for the four-marker stationary scope. Integrated PASS. Resolved PASS.** Both representations passed the approved stationary, single-active-branch campaign on the frozen native build. The measured campaign time was 2 h 37 min 8 s on the eight-slot host. The work comparisons use represented plasma-frame particle joules. The corresponding live magnetic payment is −ΔK/2. The original 250 and 600 m⁻³ shells, unrestricted production keys and two-active-branch event physics have separate qualification requirements. [Signed campaign](B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md) · [Signed B9 exit](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#7-exit-record-and-decisions)

## Work and full-window refusal

The native census used 64 equiprobable keys per propagation direction, pairing the live and frozen arms within each preparation. All 1,024 launches ran through 24 intervals of 100 s. Every realized jump, destination, bin payment, random word and carried depth agreed with the independent keyed prediction under the frozen arithmetic checks. There were 4,430 jumps. The largest observed per-key, per-cut work discrepancy was 6.72×10⁻¹⁵ J. The following conservative bounds include velocity decoding and replay arithmetic. [Census](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/census/results.json)

| Representation | Worst absolute bound on native-minus-replay mean work, both cuts | Smallest approved margin | Full-window refusals per preparation and arm |
| --- | ---: | ---: | ---: |
| Integrated | 4.53×10⁻¹² J | 2.7337×10⁻⁴ J | 0 of 64 |
| Resolved | 2.56×10⁻¹³ J | 1.248×10⁻⁵ J | 0 of 64 |

The refusal probability is exactly zero for each enumerated finite key population. Independently, all 35 accessible occupancies retain positive wave energy on the links that can pay the particles. The smallest reserve after rounding is 0.4999999999997 J for the integrated owner and 0.00728905 J for a resolved owner. The native trajectories also stayed in the measurement cell. The two receipts include full precision, signed intervals at both cuts, per-bin reserves, and the natural feedback witness for every preparation. [Integrated receipt](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/receipts/integrated.json) · [Resolved receipt](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/receipts/resolved.json)

## Feedback direction

The ideal law uses independent exponential clocks. Propagating the production rate and payment tables and independently propagating the SI reference both enclose a negative live-minus-frozen work contrast at 1,200 and 2,400 s for all eight preparations. The two physical directions share ideal values. Their native keys are disjoint. Below, each number is a live-minus-frozen contrast in **mJ**. [Ideal-law certificate, arm errors and batch refinements](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/ideal-certificate.json)

| Storage | Preparation | Ideal at 1,200 s | Ideal at 2,400 s | Native forward at 2,400 s | Native backward at 2,400 s |
| --- | --- | ---: | ---: | ---: | ---: |
| Integrated | Growth | −1.09348 | −3.81683 | −2.71145 | −3.08370 |
| Integrated | Damping | −4.59113 | −7.91326 | −4.07315 | −10.31860 |
| Resolved | Growth | −0.04991 | −0.13600 | −0.07484 | −0.13709 |
| Resolved | Damping | −0.34069 | −0.22112 | +0.60617 | −0.69050 |

Resolved forward damping illustrates the distinction between the two claims. Its 64 native keys give +0.60617 mJ at the endpoint. Independent replay of those specific keys gives the same result within rounding. The ideal ensemble mean is −0.22112 mJ. A future comparison that requires the ensemble direction independently detected in a sampled native population must qualify that additional claim.

## Controls, identity and reproduction

| Gate | Evidence |
| --- | --- |
| 8 native two-wall probes and 32 disjoint timing arms | Every probe passed. Both wall nodes produced the expected timed first departure and signed payment in every storage, direction and arm. The slowest timing arm took 36.65 s. [Wall probes](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/walls-mpi/results.json) · [Timing arms](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/pilot/results.json) |
| 16 two-rank repeats | All owner particle, clock, mark, bin and energy histories matched their one-rank counterparts byte for byte. The non-owner had zero particles and the same wave snapshot. [Layout evidence](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/layout/results.json) |
| B6–B10 and CV06–CV12 | All 358 orchestrated native checks and all seven CV validation fixtures passed on the census executable. [Native regression summary](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/predecessors/run_all_test.json) · [CV regression summary](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/cv-fixtures/srcsep-tests.json) |
| Compiled and targeted faults | All 141 variant and native control rows passed across 20 builds. The dedicated mover-only rate fault kept the exported table byte-identical and perturbed the observed positive hazard by one part per million. Its carried depth and actual mark rate failed their frozen checks. Separate probes caught a distant-link error, wrong bin, extra mark, unknown fixture hash and unknown role. [Variant controls](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/controls/summary.json) · [Reduced fault controls](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/reduced-faults/results.json) |
| Source law and registration | B6–B9 source targets passed, including strict and sanitizer runs, the transition-frequency and exact-cut controls and the receipt rejection tests. All 78 orchestrator tests passed. [Commands, status, timing and log hashes](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/source-verification.json) |

The private MPI build used base revision `53b3b62e334fca69f92b700cf299c4ad67c49d10` with identified working-tree changes. The executable SHA-256 is `480b268baac888b1a657bc6956eacc826ad3040b116bd739bd84b32616f10d03`. The prelaunch freeze SHA-256 is `21af72c83bb69f42cff01fbe4b8183581fb330c75dabe4abd821cb1ba77bdadd`. The archive index binds both storage receipts and 12,713 evidence files. [Build-input hashes](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/build-inputs.json) · [Archive pointer and SHA-256](b9_reduced_score_index.json) · [Reproduction commands](../../test/README.md#b9-finite-legacy-exchange-and-feedback-pilot)

The registered weekly reader rechecked the archived hashes and both storage verdicts in 4 s. It reported two PASS results, zero skips and zero errors. [Weekly readback](../../../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/weekly-readback/run_all_test.json)

**Owner disposition.** On 10 December 2026 the B9 owner accepted the integrated and resolved receipts bound by archive index SHA-256 `03fc25367c4944e306a5b482169a047117815bd782557044aefcbcefc85ae5b0`. This closes B9 for the stationary four-marker slab with one active branch and 64 declared keys per propagation direction. B10 and B11 may cite the evidence within that scope. This entry records the acceptance after the campaign archive was sealed. [Accepted archive](b9_reduced_score_index.json)
