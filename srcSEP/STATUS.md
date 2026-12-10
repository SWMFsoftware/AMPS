# srcSEP development status

Last updated: **2026-12-10**. This file tracks the active implementation of
both DOCX plans and their corrective proposal. **The full development and
validation program is not complete.** A passing software or isolated-physics
test does not qualify an unimplemented production path.

Update this file whenever a change is implemented, a verification gate changes,
a physical decision is clarified, or a blocker is discovered. Keep failed
attempts and their diagnosis visible until the corrected path has passed. The
primary requirement inventory is
[development_requirements.json](validation/development_requirements.json);
the original requirements remain in
[the development plan](improvement_and_validation_plan.docx) and
[the validation plan](srcSEP_Physics_Validation_Campaign_Implementation_Plan.docx).

## Two-track model qualification, 4 December 2026

**B9 closed for the four-marker stationary scope, 10 December 2026.** The owner accepted the integrated and resolved PASS receipts. All 1,024 scored native arms completed with zero refusals. All 16 two-rank repetitions matched their one-rank histories. The largest certified finite-key mean error was at most 4.53×10⁻¹² J integrated and 2.56×10⁻¹³ J resolved. The full campaign took 2 h 37 min on eight slots. The directional ensemble result comes from the independent and production-rate master equations. The original shells and unrestricted seeds have separate open qualification rows. [Qualification and owner acceptance](validation/physics/B9_FOUR_MARKER_QUALIFICATION.md) · [Archive pointer](validation/physics/b9_reduced_score_index.json)

**B9 wall witness review, 10 December.** Development-key resampling estimates a 14.4% chance of seeing the required far-wall departures across all eight preparations. The owner approved eight dedicated native probes covering both wall departures before inspection of the scoring keys. The eight probes and all 32 timing arms subsequently passed on the pinned MPI executable. The 1,024-arm census ran from 00:41 to 01:59 CST on 10 December. [Native census progress](../test_output/srcSEP/b9-reduced-20261210.EGi2WPq6/census/results.json) · [Coverage calculation and approved probes](validation/physics/B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md#approved-wall-coverage-amendment-10-december-2026)

**B9 reduced closure scope accepted, 9 December.** The owner accepted the four-marker stationary campaign for integrated and resolved storage. The two results were open at acceptance. The campaign admitted the fixture and exported the production link rates and payments for all 35 occupancies. The scored run requires the verified mean-error and refusal bounds, per-key witnesses and a passing timing preflight within 12 wall-hours on eight slots. The original shell and unrestricted-key claims remain open. [Accepted campaign](validation/physics/B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md) · [Owner decision](validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#6-tolerances-sizing-and-execution)

**B9 runtime and innovation decisions, 9 December.** The owner approved
12 total wall-hours on eight slots and approved replacing sampled
innovation after independent verification of the keyed replay and
native-key mean-error bound within the work allowance. The replay
checks have passed on the development archives. The mean-error and
full-window refusal bounds and scored work agreement remain open.
[Signed decision record](validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#6-tolerances-sizing-and-execution)

**B9 keyed replay and scorer implementation, 9 December.** Independent
host-batch replay matched all 64 integrated and 16 resolved compact
archive arms. It reproduced each committed occupancy and event count
and the final marker states. Largest work differences were
`1.01e-15 J` integrated and `4.81e-15 J` resolved. The source target
passed 30 reported checks and the orchestrator passed 77 tests. The
scorer now checks preparation key overlap, confidence allocation,
campaign refusal risk and refusal-selection bias. The weekly reader
loads hashed archived scores by representation. The keyed replay
provides pathwise evidence on archived histories. The mean-law proof,
full native refusal certificates and powered work agreement are open.
[Integrated replay](../test_output/srcSEP/b9-closure-implementation/integrated-replay.json) ·
[Resolved replay](../test_output/srcSEP/b9-closure-implementation/resolved-replay.json) ·
[Source checks](../test_output/srcSEP/b9-closure-implementation/source.log)

**B9 resolved 480-marker prefix, 9 December.** Four forward live/frozen
growth and damping cases passed on one MPI rank in 149 s wall time on
four slots, including the work audits. The successful runner repeated
the earlier per-case state and ledger hashes. Its aggregate was created
with the finalized source digests. An independent replay verified all 567,360 marker identities per
arm, both 25 s cuts, and signed bin payments. The largest work difference
was `4.38e-15 J`. The weekly native controls register the four-case
matrix. This development evidence covers a 50 s prefix.
[Final native results](../test_output/srcSEP/b9-closure-implementation/native-480-final/results.json) ·
[Keyed audit and executable identity](../test_output/srcSEP/b9-closure-implementation/native-480-keyed-audit.json)

**B9 campaign cost, 9 December.** The owner withdrew the multiweek design.
At the integrated endpoint the mandatory sampled innovation alone projects to
about **537 days**, using the eight-key point variances and the earlier
sizing allocation. The 2.3-day estimate covers only shadow-adjusted work.
Resolved innovations are also noisier than raw work in all four forward
arms. Both powered rows remain open. The decision record tracks the
replacement runtime ceiling and the proposed pathwise alternative.
[Signed decision record](validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#6-tolerances-sizing-and-execution) ·
[Execution proposal](validation/physics/B9_CLOSURE_EXECUTION_PROPOSAL.md)

**B9 integrated clock and resolved bias, 9 December.** The integrated
preflight reproduced the cut-zero particle image within each of the four
preparations across all 64 archived arms. The minimum fresh wait was
`2.17e-16 s` against `6.94e-18 s` host-clock spacing. With independent
finite-lattice random draws, the full-window clock-guard upper bound was
`3.24e-5`. The ideal wave-budget upper bound was `1.76e-54`. The native
propagation, rate and clock checks exercise the bound operands and detect
removal of the carried-wait guard. The shared keyed generator still needs
an event-specific probability bound or an empirical native refusal study.
The 64-arm precision reduction also reproduced the published receipt byte
for byte. [Clock preflight](../test_output/srcSEP/b9-integrated-clock-20261209/preflight-revised.json) ·
[Precision replay](../test_output/srcSEP/b9-closure-parallel.3w6pZTv6/integrated-precision-replay.json)

The resolved archive reduction reports raw and conditioned work by arm
and cut, plus the live-minus-frozen contrast, the native innovation and
the finite-marker difference from the deterministic target. On the
600 m⁻³, 25 s deck, the forward 240-representative independent contrasts
were shifted by +3.35 mJ for growth and +3.01 mJ for damping. The
480-representative independent probes took about 209 s each in parallel.
Their estimated shifts were +1.51 mJ and +0.16 mJ, with development
half-widths of 5.93 and 5.73 mJ. The finite-marker estimate moved closer
to the deterministic target while its uncertainty remained above the
agreement allowance. The registered B9 source run passed 21/21 checks
and the orchestrator passed 77 unit tests. Both powered verdicts remain open.
[Forward growth diagnostic](../test_output/srcSEP/b9-resolved-closure.dRNXjjTF/b1-growth-240.json) ·
[Forward damping diagnostic](../test_output/srcSEP/b9-resolved-closure.dRNXjjTF/b1-damping-240.json) ·
[Finer-weight checks and reproduction](../test_output/srcSEP/b9-resolved-closure.dRNXjjTF/README.md) ·
[Registered source results](../test_output/srcSEP/b9-closure-parallel.3w6pZTv6/registered-source/run_all_test.json)

**B9 execution decision, 8 December.** The owner removed the B9
qualification wall-clock cap. The scored and sizing drivers run through
their declared keys by default. The weekly job reads persistent receipts.
New native runs on the pinned observer build cover 64 integrated arms
at 60 representatives across both propagation directions and 16
backward resolved arms at 240 representatives. The independent
precision and bias reductions follow their respective native runs.
The scored campaign still requires the final statistical freeze and
full-window refusal evidence. [Uncapped campaign](../test_output/srcSEP/b9-uncapped.6IYW7D1e) ·
[B9 contract](validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#6-tolerances-sizing-and-execution)

**B9 powered-feedback development, 8 December.** The rebuilt MPI
executable passed 81 observer, conditional-work and layout checks and
58 existing exchange cases. The same executable passed all 126 B10 restart
cases and 15 cross-layout comparisons. The instrumented observer passed all 16
compact ASan/UBSan cases. The eight bounded work-moment comparisons have
the expected signs and a relative onset difference of 0.0186% between
the matched native mesh and independent weak-form quadrature. All 16
arms of the smaller integrated pilot completed. The earlier
60-representative pilot hit its 120 s process limit. The 30-key archive
quantifies the sample size needed for raw integrated agreement.
At 15 representatives the ideal wave-budget bound was at most
`3.011e-11` for the observed initializations in each of the four
integrated preparations. The resolved 240-representative tube covers the
first 25 s batch and loses its nonnegative enclosure in twelve bins
in the second. The resolved reference completed 16 pairs per sign
without a wave-budget refusal. The per-arm differences
remain too uncertain to establish the required equivalence.
The weekly runner records both scored representations as `SKIP`
pending a signed design and complete native refusal bounds.
[Development anchor](validation/physics/b9_feedback_development_anchor.json) ·
[Native replay](../test_output/srcSEP/b9-remaining-development.7QgOBwDl/smoke-delivery/results.json) ·
[Restart regression](../test_output/srcSEP/b9-remaining-development.7QgOBwDl/b10-regression/results.json) ·
[Work-moment diagnostics](../test_output/srcSEP/b9-remaining-development.7QgOBwDl/moment-summary.json) ·
[Integrated pilot](../test_output/srcSEP/b9-remaining-development.7QgOBwDl/pilot-15-precision-final.json) ·
[Weekly gate](../test_output/srcSEP/b9-remaining-development.7QgOBwDl/weekly-gate/b9-weekly-feedback/results.json)

**Track B closure development, 7 December.** The final linked build
passed all 81 B11 smoke checks. Its weekly suite passed 52 checks and
retained three qualification skips. The 22 development cases
covered signed carried-clock replay, fixed-total spectral reseeding and
the one-branch cascade witness with three host resolutions. The finest
integrated and resolved terminal-bin arms dissipated 64.728 mJ of the
1 J seed. The resolved bin-30 arm redistributed 65.775 mJ with no
terminal loss. The ideal one-branch comparator has zero transfer. The
all-path reserve exceeded the integrated seed at 250 m⁻³ and was
insufficient in 12 resolved bins for each sign at 600 m⁻³. B10's MPI
restart suite passed 126 checks and all 15 cross-layout comparisons.
The ordinary-launch B10 hybrid run passed all eight layouts and both
cross-layout comparisons. The separate B9 dynamic scheduler regression
passed all 24 cases. The static diagnostic worker assignment
keeps the production dispatch and reduction path. The powered feedback
rows still require feasible per-arm precision and qualifying bias and
refusal bounds.
[B11 smoke](../test_output/srcSEP/track-b-development.7GnZxHBO/policy-final/b11-native-benchmark/results.json) · [B11 weekly](../test_output/srcSEP/track-b-development.7GnZxHBO/b11-policy-controls/results.json) · [B10 MPI](../test_output/srcSEP/track-b-development.7GnZxHBO/b10_legacy_workflow/results.json) · [B10 OpenMP](../test_output/srcSEP/track-b-development.7GnZxHBO/b10-openmp/results.json) · [B9 OpenMP](../test_output/srcSEP/track-b-development.7GnZxHBO/b9-openmp/results.json) · [Closure proposal](validation/physics/B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#6-order-decisions-and-closure)

The 22 bounded B11 cases passed with AddressSanitizer on the changed
native adapters. With UndefinedBehaviorSanitizer also enabled, all
12 cascade cases passed. The 10 particle replay cases stopped in the
existing packed-record `PIC::ParticleBuffer::SetFieldLineId` store
before reaching the replay observer. The linked CV06–CV12 cases
passed using the system Python and its installed plotting dependency.
[ASan](../test_output/srcSEP/track-b-development.7GnZxHBO/asan-development/development.json) · [Combined sanitizers](../test_output/srcSEP/track-b-development.7GnZxHBO/sanitized-development/development.json) · [CV06–CV12](../test_output/srcSEP/track-b-development.7GnZxHBO/cv06-cv12-final.log)

**Track B approved scope and parallel development, 7 December.** B10's
stationary fixed-layout MPI restart verdict is recorded as PASS for both
representations. Formal B10 closure still requires the B9 powered and
refusal handoff in each representation. The owner approved the stationary,
single-active-branch, cascade-off scope for both B11 representations.
The bounded native rerun passed four aggregate checks and 24 linked
cases, including two independent frozen-isotropic null scores and the
cascade disposition. The resolved 600 m⁻³, 240-representative, 25 s
diagnostic is a separate allocation of up to three hours per sign on
eight slots. All 32 archived arms were replayed before launching fresh
keys. At 2,400 s the archived paired count-conditioned innovations were
−1.80 mJ for growth and −8.06 mJ for damping. The full-window native
observer records both endpoint pitch indices and carried depths for
independent work and conditional replay.
[B10 restart](validation/physics/B10_LEGACY_WORKFLOW_RESTART_PLAN.md) · [Cascade decision](validation/physics/b11_cascade_disposition.json) · [Bounded cases](../test_output/srcSEP/track-b-parallel.KvVbviWy/bounded/development.json) · [Archived replay](../test_output/srcSEP/track-b-parallel.KvVbviWy/resolved-archive-replay.json) · [Fresh diagnostic manifest](../test_output/srcSEP/track-b-parallel.KvVbviWy/resolved-pilot/manifest.json)

The independent integrated frozen shadow matched all 4,255,200 native
endpoint pitch readbacks across 60 archived frozen arms. Its largest
work discrepancy was 7.49×10⁻¹⁶ J. The live-arm SDs after adjustment
were 2.143/1.968 mJ for growth/damping. The respective optimistic
two-hour limits are only 1.05/1.04 mJ even with the full allocation for
one propagation direction. An inserted common 0.20 mJ arm error
survived adjustment. The candidate improves frozen precision and leaves
the live precision gap open. The state-uniform full-window refusal
calculation returned a bound of one for each forward integrated sign
and for each of the 12 insufficient resolved bins per sign. This is an
inconclusive bound. The 1% refusal qualification and both powered
feedback rows remain open.
[Frozen shadow](../test_output/srcSEP/track-b-parallel.KvVbviWy/integrated-shadow.json) · [Refusal envelope](../test_output/srcSEP/track-b-parallel.KvVbviWy/refusal-envelope.json)

**Packed PIC access and B11 controls, 7 December.** Byte-copy accessors
for packed field-line IDs, coordinates and pitch-plane velocities remove
the alignment fault. The three instrumented native objects passed the
24 linked B11 cases under combined ASan/UBSan. Eight linked controls in
both representations accepted the nominal builds and detected each
compiled defect at its named check: doubled represented weight, missing
host-time Jacobian and stale live rates. The stale check reconstructs
the first marker's rate from its recorded pitch index and committed
spectrum. The weekly native-controls reader verifies the exact eight
case names. The resolved diagnostic timing arm passed at 283,680 markers
in 18.59 min including the independent replay and used 7.66 GiB peak
RSS. The remaining growth arms are queued on eight slots, with damping
scheduled after growth under its own cap.
[Build provenance](../test_output/srcSEP/track-b-parallel.KvVbviWy/build-identity.json) · [Combined sanitizer cases](../test_output/srcSEP/track-b-parallel.KvVbviWy/packed-sanitized-controls/development.json) · [Linked faults](../test_output/srcSEP/track-b-parallel.KvVbviWy/registered-b11-fault-controls/results.json) · [Resolved progress](../test_output/srcSEP/track-b-parallel.KvVbviWy/resolved-pilot/progress.json)

The first weekly rerun passed its case checks and returned an evidence
identity error because the Python checks were edited during that run.
The final eight-slot rerun passed 54 checks in 563.32 s, verified the
exact case and build identities and retained both powered-feedback
skips. The B9/B11 strict source suites and all 77 SEP orchestrator
unit tests passed. On that rebuilt MPI executable, B10 passed all 126
restart checks and 15 physical layout comparisons in 536.98 s.
[First weekly receipt](../test_output/srcSEP/track-b-parallel.KvVbviWy/weekly-packed/results.json) · [Final weekly receipt](../test_output/srcSEP/track-b-parallel.KvVbviWy/weekly-final/results.json) · [Source log](../test_output/srcSEP/track-b-parallel.KvVbviWy/strict-source-final.log) · [B10 rebuilt MPI receipt](../test_output/srcSEP/track-b-parallel.KvVbviWy/b10-packed-restart/results.json)

**Resolved pilot continuation, 7 December.** The owner requested work
beyond the original 14:43 CST cutoff. The follow-on runner waits for the
original campaign's final receipt and verifies its executable, case keys,
requests, native reports and clock tapes. It retains completed arms and
typed refusals, and uses the same seeds for deadline interruptions and
unlaunched arms. It has eight slots, up to 90 minutes for remaining
growth and up to 270 minutes for damping. The continued results are
reduced against the same independent matched-mesh reference. These are
development allocations. The registered weekly slot remains two hours.
[Continuation log](../test_output/srcSEP/track-b-parallel.KvVbviWy/resolved-continuation.log) · [Original pilot progress](../test_output/srcSEP/track-b-parallel.KvVbviWy/resolved-pilot/progress.json)

**B10 and B11 rerun, 6 December.** The B10 source codec and rounded-codec control passed in the registered source suite. The fixed-layout MPI rerun passed 126/126 cases and all 15 physical layout comparisons. The weekly run passed 64/68 checks, including all planted checkpoint faults and schema-5 compatibility cases. Three two-worker rows and their aggregate failed with incomplete worker participation under dynamic field-line scheduling. The same executable and cases passed 8/8 on retry with active wait and explicit core placement. Both physical layout comparisons matched. The initial failures remain part of the evidence. B11 passed all seven source checks and 81/81 smoke checks on the standard four-job retry, using 48/48 passing B8 source witnesses. The first smoke attempt reached its deadline with one job. The weekly B11 suite completed with 50 PASS and three planned SKIP in 600 s. All 48 native sizing arms passed, as did the independent refinement and sizing reductions. The skipped rows are powered integrated feedback, powered resolved feedback and the cascade disposition. [B11 weekly results](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-weekly/results.json) [B10 restart](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b10-native/results.json) · [B10 weekly](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b10-weekly/summary.json) · [OpenMP retry](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b10-openmp-retry-evidence.json) · [B11 smoke](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-smoke-v2/results.json) · [Build identity](../test_output/srcSEP/b10-b11-run.Hh8iUOlR/build.sha256)

**B11 integrated shared-key sizing, 7 December.** On the 250 m⁻³ deck, 30 of 32 joint keys completed all four growth/damping and live/frozen arms at 60 representatives. All 120 completed arms passed their work audits. The 30-minute budget interrupted eight arms, and the optional 15-representative cohort had no launches. The live-minus-frozen SDs were 2.14 and 1.97 mJ. Individual-arm SDs were 16.37–17.16 mJ, against approved absolute-agreement margins of 0.158 and 0.156 mJ. The final-cut projection alone costs 531 ideal eight-slot hours for one direction at weekly timings. Integrated powered feedback remains `SKIP` under the 120-minute cap. [Per-key work and cost receipt](validation/physics/b11_integrated_shared_key_sizing.json) · [Closure proposal and decision](validation/physics/B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#23-measure-two-ways-to-reduce-cost)

**FWE30 qualified, 7 December.** The independent simulator completed all 2,087,072 P1 histories. Coverage, hashes and finite readbacks passed verification for all 16 shards. Strict, ASan/UBSan and one- and two-rank MPI passed agreement and achieved power at 130,442 replicas per layout. The four-layout receipt verified the same scientific row digest and scores in every layout. The maximum disagreement was 1.49 combined standard errors. FWE30 runs in the weekly long routine. The A5 closure record and pinned revision are required before A6 native admission. [Four-layout receipt](../test_output/srcSEP/fwe30-engine.l1VH582G/four-layout.json) · [Reference coverage](../test_output/srcSEP/fwe30-reference-attempt1/coverage.json) · [Engine and resumption instructions](test/FWE30_ENGINE.md)

**FWE26 qualified, 6 December.** The isolated snapshot reproduced all 243 sealed file digests and both full native attempt manifests. The original strict, ASan/UBSan, one-rank MPI and two-rank MPI layouts passed all 16 checks. The final comparison verified byte-identical scientific rows across all four layouts. [Four-layout score](../test_output/srcSEP/fwe26-qualification-attempt1/full-all.json) · [Recovery receipt](../test_output/srcSEP/fwe26-native-recovery.mibxpFoA/recovery.json) · [Native launch log](../test_output/srcSEP/fwe26-native-recovery.mibxpFoA/native.log)

**B9 resolved 25 s host step, 5 December.** The two independent references agreed for all 12 arm/cut comparisons at 25 s. The maximum difference was 6.41×10⁻¹⁰ J against the existing 10⁻⁸ J limit. 32/32 native arms completed and passed the particle/wave audit; 0 refused. Native time was 81.64 minutes, including the serial timing arm. Growth final paired excess change +0.685 mJ [+0.067, +1.303]. Damping final paired excess change +0.276 mJ [-1.093, +1.645]. [Three-level results](../test_output/srcSEP/b9-host25.b2QPleHq/three-level-results.json) [Preflight](../test_output/srcSEP/b9-host25.b2QPleHq/reference-check.json) · [Frozen manifest](../test_output/srcSEP/b9-host25.b2QPleHq/native/manifest.json)

**B9 resolved host-step refinement, 5 December.** A full replay of the 100 s comparator reproduced all 32 per-arm archive hashes and every report value. All 32 new 50 s native arms and final work audits passed with zero refusals in 48.34 native minutes on eight slots, including the first serial timing arm. At 2,400 s, 50-minus-100 s mean-field changes were −0.365 mJ for growth and −0.240 mJ for damping; paired shifts in conditioned excess were +0.859 mJ [−0.053, +1.771] and +0.370 mJ [−1.242, +1.982] (marginal 95%). The initial independent BDF check exceeded its bound for damping; a tighter integration met the original bound on the same native artifacts. Two step sizes and eight keys do not close temporal bias or refusal qualification. [Final work audit](../test_output/srcSEP/b9-host50.r1uf1J5a/audit50-refined/results.json) [Provenance and replay](../test_output/srcSEP/b9-host50.r1uf1J5a/provenance-final.json) · [50 s manifest](../test_output/srcSEP/b9-host50.r1uf1J5a/native/manifest.json)

**B9 fresh damping replication, 5 December.** All 32 fresh damping arms and work audits passed in a native campaign of 16.32 minutes on eight slots. The paired 240-minus-120 shift in conditioned excess at 2,400 s was +2.09 mJ (marginal 95% interval −0.06 to +4.23). Pooling 16 development seeds gives −0.29 mJ (−2.31 to +1.73), with a remaining excess at 240 of +3.29 mJ (+1.35 to +5.24). Zero refusals at each weight give a one-sided 99% upper probability of 25.0% per setting. Formal bias and refusal gates remain open. [Damping results](../test_output/srcSEP/b9-damping-repeat.lnOo38BW/damping-summary.json) The archived growth work has been independently decomposed by signed bin contribution and 100 s interval. [Frozen run manifest](../test_output/srcSEP/b9-damping-repeat.lnOo38BW/native/manifest.json) · [Growth attribution](../test_output/srcSEP/b9-damping-repeat.lnOo38BW/growth-attribution.json)

**B9 resolved refinement to 240 representatives, 5 December.** The first live growth arm completed all 24 steps with 283,680 initial markers in one cell and a 7.66 GiB peak resident footprint. All 32 native runs completed in 23.82 minutes and all 32 work audits passed. At 2,400 s the conditioned excess was +4.31 mJ for growth and +2.34 mJ for damping. The paired changes from 120 representatives were +0.52 mJ (marginal 95% interval −4.80 to +5.85) and −2.66 mJ (−5.49 to +0.16), respectively. Both preparations had zero refusals in eight live seeds; bias and refusal qualification remain open. [Results](../test_output/srcSEP/b9-r240.nyloXNYQ/audit/results.json) · [Capacity measurement](../test_output/srcSEP/b9-r240.nyloXNYQ/native/capacity.json)

**B9 resolved refinement to 120 representatives, 5 December.** All 32 native arms completed in 10.76 minutes on eight slots and passed the work audit. At 2,400 s the conditioned excess over mean field was +3.79 mJ for growth and +5.01 mJ for damping. The paired 120-minus-60 changes were −6.12 mJ (marginal 95% interval −9.25 to −2.99) and −3.81 mJ (−10.60 to +2.97), respectively. Damping retains a positive excess. Zero refusals in eight live seeds per preparation leaves the marginal 99% upper refusal bound at 43.8%. Formal B9 qualification remains open. [Pilot and reproduction](test/b9/B9_WEIGHT_PILOT.md) · [Audit results](../test_output/srcSEP/b9-r120.dTbUXypj/audit/results.json)

**B9 lighter-weight development pilot, 5 December.** The 60-representative resolved pilot completed all 32 native arms in 8.47 min on eight slots. Growth's 2,400 s conditioned excess above the matched mean field fell from +30.26 to +9.91 mJ (paired change −20.34 mJ, marginal 95% interval −31.26 to −9.43). Damping's excess fell from +13.49 to +8.82 mJ, with a paired change interval including zero. Eight live trials per sign with no refusals give a marginal 99% upper refusal probability of 43.8%. Formal B9 bias and refusal qualification remain open. [Pilot and reproduction](test/b9/B9_WEIGHT_PILOT.md)

The corresponding integrated replay passed all 64 arms in 16.31 min. For the 60-to-80 change, conditioning reduced the growth standard error from 1.073 to 0.265 mJ and damping from 0.743 to 0.290 mJ. Both marginal 95% shift intervals still allow an effect as large as the approximately 0.6 mJ benchmark signal. [Integrated weight-shift evidence](../test_output/srcSEP/b9-weight-pilot.feqt7C7v/integrated-audit/results.json)

**B9 resolved full-window diagnosis, 5 December.** All 64 native arms were accounted for. The 63 completed arms reproduced their archived particle, work and bin histories; the remaining arm reproduced the bin-34 damping refusal. The 2,400 s growth excess of sampled-state expected work above the matched mean field was +61.52 mJ at 12 representatives and +30.26 mJ at 30, versus a −15.19 mJ reference signal. Their matched-key change was −31.27 mJ (marginal 95% interval −54.34 to −8.19). At 30 representatives the damping excess was +13.49 mJ versus a −13.51 mJ signal. The finite-weight effect persists over the full window. Bias and refusal qualification remain open. [Results and reproduction](test/b9/B9_RESOLVED_WINDOW.md)

**Track B, 5 December: B9 refinement audit completed; the powered gate remains open.** All 144 refinement pairs have outcomes. For the 816 growth and 1,820 damping integrated long-run pairs, the matched 100 s feedback prediction lies inside each marginal 95% interval. Integrated particle-weight bias remains unresolved. At 600 m⁻³ the resolved growth contrast at 12 representatives already has the opposite sign from the matched reference at 800 s and reaches +62.20 mJ versus −15.19 mJ at 2,400 s. Some lighter-representative settings reduce the discrepancy and refusal count. Eight trials per setting cannot certify a small refusal probability. [Work histories, refinement intervals, weekly cost and reproduction](test/b9/B9_REFINEMENT_AUDIT.md)

**B9 resolved growth, first feedback interval.** All 32 native prefix replays matched the archived work and wave bins, and all 3,552,715 jumps passed independent bin and payment checks. At 100–200 s the infinite-marker prediction was −0.0762 mJ. An independent propagation using the particles and waves actually present at 100 s predicted +1.219 mJ at 12 representatives and +0.539 mJ at 30. This locates a finite-weight contribution to the sign change in the first feedback interval. Its full-window bias is still unbounded. [Bin diagnosis, uncertainties and reproduction](test/b9/B9_RESOLVED_GROWTH_PREFIX.md)

**Track B, 5 December: paired B9 refinement studies started.** The prior integrated growth and damping runs finished all 816 and 1,820 pairs, respectively, at 60 markers per occupied pitch node, with zero refusals. The new development campaign holds the physical window at 2,400 s and uses eight fresh paired seeds per sign and setting. For integrated storage it varies marker weight at 30, 60 and 80 representatives with 100 s host steps, and varies the host step at 100, 50 and 25 s with 60 representatives. The resolved storage study varies representatives at 3, 12 and 30 at 600 m⁻³, with a separate 250 m⁻³, 60-representative comparison. It records the first rejected owner bin, its initial magnetic energy and the proposed signed debit. The two representations share the same full-shell benchmark preparation. These diagnostics constrain the design of a powered test. [Frozen development manifest](../test_output/srcSEP/b9-refinement.9KZCP5LP/paired/manifest.json) · [Growth results](../test_output/srcSEP/b9-long-paired-20261204/growth/results.json) · [Damping results](../test_output/srcSEP/b9-long-paired-20261204/damping/results.json)

**Full FWE26 engine qualification started 4 December at 23:50 CST.** Sixteen strict-build workers began the scored 64-particle shards after verifying the frozen reference. The launcher uses the four sealed manifests and queues ASan/UBSan, one-rank MPI and two-rank MPI after strict, with at most 16 slots in use by FWE26. The final comparison follows the complete layouts. [Launch log](../test_output/srcSEP/fwe26-qualification-attempt1/launch-pnMRJt.log)

**FWE26 has passed its reference and partition preflights. The full engine verdict is pending.** The independent F2 simulator completed 224,688 paths at N=64 and 62,848 at N=256. A separate 48-digit decimal reduction reproduced all 36 reported means, standard errors, fluctuation estimates and signed work diagnostics to within 4.67×10⁻¹⁶ relative. It also verified every global ID, all 32 shard receipts, both population sizes and the three minimum detectable effects. The reviewed reference SHA-256 begins `7abbef9b`. [Frozen reference](validation/physics/a5_reference/fwe26-reference.json) · [Independent review](validation/physics/a5_reference/fwe26-reference-review.json)

The strict, ASan/UBSan, native one-rank and native two-rank builds reproduced all ten bounded engine histories byte for byte in each of the one-, two- and eight-shard partitions. Both source builds passed all eleven same-executable FWE24 science tables, and the linked FWE24 predecessor passed at one and two ranks. Each of the four sealed qualification manifests covers all 14,043 and 3,928 engine replicas. The separate timing-only probe measured 2.69 s and 47.64 s per replica, respectively, or about 62.5 CPU-hours for one strict layout. Full statistical qualification requires sixteen powered comparisons and matching complete output across all four layouts in the scheduled Extended campaign. [Source and native partition evidence](../test_output/srcSEP/fwe26-native.cuen2gtr/release/all-layouts.json) · [Source FWE24 predecessors](../test_output/srcSEP/fwe26-d12-partitions.ZSlJoOGc/final/fwe24-predecessors.json) · [Sealed source attempts](../test_output/srcSEP/fwe26-qualification-attempt1/) · [Sealed linked attempts](../test_output/srcSEP/fwe26-native.cuen2gtr/nominal/) · [Engine and scoring instructions](test/FWE26_ENGINE.md)

**FWE31 passed in strict, ASan/UBSan, and linked one- and two-rank runs.** Replay, Rebase transitions, X1 migration and rollback, and exact cuts passed at the canonical seed and both independent replicates of campaign seed 64. For each effective seed, all four scientific CSVs matched byte for byte across both source builds and all three native rank outputs. The canonical linked case took 20.73 s on one rank and 20.46 s on two. Each source build detected all 15 planted faults. At both nondefault seeds the native X1 trajectory matched all 47 coordinates of the independent 256-bit reference, including the event order and re-rated clocks. The final executable reproduced the archived FWE21, FWE23, FWE24, FWE27 and FWE29 science tables. The registry contains all 250 routine descriptors and preserves the prior 249. This qualifies the FWE31 controlled experiment. A5 Extended tests have their own qualification receipts. [Qualification and build provenance](../test_output/srcSEP/fwe31-native.oh6l3vjx/qualification.json) · [Canonical layout comparison](../test_output/srcSEP/fwe31-native.oh6l3vjx/all-layouts.json) · [Additional seed comparisons](../test_output/srcSEP/fwe31-native.oh6l3vjx/nondefault-source/).

The first static F2 replay setup was refused because its spectral-only adapter requires the perpendicular-expansion geometry. The corrected F2 fixture sets that geometry's expansion rate to zero, giving the identity deformation. The initial campaign checker counted two top-level results for a repeated descriptor. AMPS stores both successful runs under that descriptor's `invocations`. The final qualification independently checked both invocation records, their effective seeds, and each rank's original output files.

**FWE29 passed all 13 acceptance items.** L1-P, L1-PI, L1-S, L1-X and the 64-particle P1 case passed strict, ASan/UBSan and linked one- and two-rank runs. Eight scientific CSVs matched byte for byte across both source builds and all three native rank outputs. Each source build detected 11 expansion, supply and ledger faults plus four L1-X faults. The native FWE29 test took 1.37 s on one rank and 1.43 s on two after its predecessors. All 16 prerequisite tests passed on the same executable in each layout. FWE24’s 11 tables and FWE27’s 22 tables also matched their previous qualified results. The 249-ID Routine catalog includes FWE29 and preserves the prior 248 entries.

The initial fine-step L1-X check exposed rounding in the historical Python accumulation of log momentum. An independent 90-digit calculation confirmed the per-step reference, with the original four-step and temporal-order gates and tolerances preserved. The P1 replay exercised 1,326 and 942 collisions with signed total-energy residuals −5.26×10⁻²² J and +5.20×10⁻²² J. The corresponding allowances were 1.71×10⁻¹⁸ J and 1.04×10⁻¹⁸ J. [Closure receipt](../test_output/srcSEP/fwe29-native.ioBv5QVv/qualification.json) · [Four-layout comparison](../test_output/srcSEP/fwe29-native.ioBv5QVv/fwe29-verified-layouts.json) · [Acceptance-item mapping](test/README.md#fwe29-bounded-outer-step-ledger-cases) · [Independent strain check](../test_output/srcSEP/fwe29-native.ioBv5QVv/strain-reference-review.json)

**FWE27 passed its statistical and deterministic criteria in all four layouts.** Strict, ASan/UBSan, one-rank MPI and two-rank MPI each exercised 65,536 keyed paths per G4/G4-2 preparation and cut count. All 82 event-class checks and eight truncated magnetic-energy moments passed. Their largest deviations were 2.203 and 0.763 standard errors, respectively, against a limit of six. All 9,437,184 rate checks and 6,291,456 compression checks passed. All five fault controls triggered the intended checks on every layout. The five nominal and 17 control CSVs, including the per-replica digests, matched byte for byte. The denominator mutation was detected independently. [Four-layout evidence](../test_output/srcSEP/a5-fwe27-native-20261205/final/all-layouts.json) · [Control evidence](../test_output/srcSEP/a5-fwe27-native-20261205/final/cross-layout-controls.json) · [Denominator control](../test_output/srcSEP/fwe27-campaign-20261204.IYQkMdiu/denominator/result.json)

**FWE27 timing and placement.** Full FWE27 including controls took 670.76 s on one MPI rank and 671.32 s on two, or 22.37 minutes sequentially. These measurements informed the approved weekly placement. [One-rank measurement](../test_output/srcSEP/a5-fwe27-native-20261205/final/np1/results.json) · [Two-rank measurement](../test_output/srcSEP/a5-fwe27-native-20261205/final/np2/results.json)

**A5/A6 test placement approved, 7 December.** Full FWE27 moves to the
weekly long routine with bounded deterministic G4/G4-2 evidence nightly.
A5.10 now has the weekly registration and the distinct nightly
`A5G4N01` callback. The standard standalone build matches the 250-case
Routine manifest, and the new callback's scientific CSV digest matches on
one and two MPI ranks. A6 has five incremental minutes within the
existing SEP nightly limit and full qualification weekly. The A6 proposal
now inventories the entire standalone iteration, requires a driver
write-and-continue policy, and budgets the affected A4/A5 full replays when
the shared engine inputs change.
[A5 execution contract](validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications)
· [A6 verification and schedule](validation/physics/A6_IMPLEMENTATION_CLOSURE_PROPOSAL.md#4-verification-and-schedule)

**A5 qualification decision, 8 December.** The owner removed the 15-minute
incremental execution-time budget and the loaded-night timing comparison
from A5 qualification. Execution-time measurement and optimization follow
physics acceptance. The six bounded cases passed on one and two MPI ranks.
Full FWE27 passed the weekly four-layout replay with 22 byte-identical
scientific CSVs. The clean A4 and A5 candidate predecessor reports matched
in all 92 case/layout comparisons. A5 remains open pending reconciliation
of the complete qualification record, including final-build manifests and
the named mutation evidence.
[A5 execution contract](validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications) ·
[Predecessor equality](../test_output/srcSEP/a6-a4-clean.0bjr9gNS/a4-predecessor-comparison.json) ·
[Weekly FWE27](../test_output/srcSEP/a6-a4-clean.0bjr9gNS/a5-g4-native-weekly/qualification.json)

**A5 evidence reconciliation, 9 December.** The strict and ASan/UBSan
FWE26/FWE30 replays reproduce the prior four-layout scientific digests.
The current two MPI layouts for each test use newly bound native builds
and run in one persistent 16-process queue. The evidence index rechecked
all 92 predecessor comparisons, both bounded nightly rank layouts and the
weekly full FWE27 receipt. It records the FWE29 forced ledger, FWE31
rollback and clocks, and all 36 named fault rows. The added L1-P control
calls both WKB entry points and hits the compression assertion in strict
and ASan/UBSan builds. A5 closed on the frozen `53dfd46a6e2e` snapshot. Both full-power MPI replays passed for each test. [A5 closure](validation/physics/A5_CLOSURE.md)
[Reconciliation](validation/physics/A5_QUALIFICATION_RECONCILIATION.md) ·
[MPI replay log](../test_output/srcSEP/a5-b9-closure.JXdsWt0u/a5-mpi-resume.log)

**A6 source preparation.** The Stage 12 reference passed the 55- and
75-digit WKB and finite-patch checks. The material midpoint and chord
geometry ladders gave order 2.00. Start-time and start-position sampling
gave order 1.00 in the focused ODE comparison, and the endpoint-metric
control gave order 1.03 in the radial label. The universal 120 s clearance
proof leaves 0.04920 AU before applying the deck's arithmetic and geometry
allowances. The separate canonical-provider suite passed 41 checks,
including 17 planted faults. The clean A4 and A5 candidate predecessor
runs support A5.11. The A6 native transaction still requires a pinned A5
closure revision and a reviewed A6 deck.
[Source script](validation/physics/a6_stage12_reference.py) ·
[Sizing receipt](../test_output/srcSEP/a6-a4-clean.0bjr9gNS/stage12-geometry-material-receipt.json) ·
[Provider checks](../test_output/srcSEP/a6-a4-clean.0bjr9gNS/provider-orchestrator/run_all_test.json)

**FWE24 passed the continuum-reference checks in all four layouts.** Strict, ASan/UBSan and one- and two-rank MPI runs produced 11 byte-identical scientific CSVs. Seven planted defects failed their intended checks. WKB01–08, FWE25 and FWE28 also passed on the new native executable in both MPI layouts. This clears the FWE24 numerical predecessor for FWE27. [Source evidence](../test_output/srcSEP/a5-fwe24-reference-20261205) · [Native comparisons](../test_output/srcSEP/a5-fwe24-native-20261205/native-layouts.json)

**A5 and signed B campaign update, 15:13 CST.** FWE25 and FWE28 passed strict, sanitized and linked one/two-rank tests. The F2 reference passed all 30 checks over 800,000 paths with zero depletions. The separate clean A4 FWE22 predecessor replay passed on one and two ranks. FWE29 L1-X and FWE31 item 7 passed strict and sanitized subcase checks. Full A5 remains open. The owner-requested integrated Track B growth and damping campaigns are running independently of the weekly suite. [A5 native evidence](../test_output/srcSEP/a5-freeze-review/combined-native/source-and-layouts.json) · [F2 reference](../test_output/srcSEP/a5-f2-qualification-attempt1/result.json) · [B growth progress](../test_output/srcSEP/b9-long-paired-20261204/growth/progress.json) · [B damping progress](../test_output/srcSEP/b9-long-paired-20261204/damping/progress.json)

**Track A, A4 closed.** On 4 December, FWE22 passed in strict, ASan/UBSan, one-rank MPI and two-rank MPI layouts with identical scientific CSVs and a maximum standardized error of 1.45548. All 22 routine cases passed per layout, FWE01–FWE16 reproduced their predecessor evidence, and all 12 planted defects were detected. The native executable used the archived source overlay documented in the closure record. A5.11 is separately regenerating the clean-revision baseline. [A4 closure record](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) · [Four-layout comparison](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/all-layouts.log)

**Track A, independent A5 reference.** All 10 registered reference checks passed, including strict and ASan/UBSan builds. The seven R1 meshes agree with the independent backward solve to 2.37 × 10⁻¹⁰ s. All 90 W1/E1 comparisons over six meshes agree with independent Radau histories to a maximum scaled difference of 5.90 × 10⁻¹². The 256-bit X1 replay checked 754 fields across nine seeds, and a separate check covers a seed above 2⁶³. The seven 65,536-path exact-tree runs and three 8,192-replica pilot samples reproduced the archived CSVs byte for byte. Formal FWE24–FWE31 verdicts require the A5.9 reviewed fixture hashes and their own runs. [Registered A5 source checks](../test_output/srcSEP/a5-x1-precision-20261204/registered-final/run_all_test.json) · [Full pilot comparison](../test_output/srcSEP/a5-x1-precision-20261204/full-pilot-replay/predecessor.sha256)

**A5 engine development and independent fixture preparation.** The A5.2 lattice assembler passed three registered checks in strict and sanitized builds. An independent calculation checked 5,320 signed rates, 2,620 generator coefficients and 48 histories. The A5.3 clock and budget rebase passed strict and sanitized tests and detected eight planted faults. The A5.4 focused material adapter passed its static, expansion/strain and refusal checks in both builds and detected five planted faults. The first independent FWE27 candidate specifies 82 class bounds and eight raw moments across the G4 and G4-2 ensembles. Four 65,536-path sample replays passed. The W1/E1 temporal refinement, assembled driver, particle migration and formal A5 fixture reviews are in progress. [A5.2 registered results](../test_output/srcSEP/a5-lattice-development-20261204/registered-final/run_all_test.json) · [A5.3 controls](../test_output/srcSEP/dual-track-20261204/a5-rebase-development/mutations/receipt.json) · [A5.4 controls](../test_output/srcSEP/dual-track-20261204/a5-material-development/summary.json) · [FWE27 candidate](validation/physics/a5_g4_statistics_candidate.json)

**A5.9 W1/E1 fixture and source scoring.** Two independent solvers bisected their accepted time steps before the first nominal kernel run. All 108 reference comparisons passed; the largest solver-agreement allowance was 0.00566% of its corresponding lattice spatial bound. FWE25's nominal W1, E1 and arithmetic-mean control then passed the numerical criteria in strict and ASan/UBSan builds. All 60 scientific CSVs reproduced byte for byte. The common chronology driver passed three assembled development checks in both layouts, including tied clocks and final-half rollback; the two-cell migration module detected nine planted faults. FWE25 native registration, nominal chronology scoring and A5-wide closure are separate gates. A5.9's F2 independent reference qualification was launched with eight predeclared ensembles of 100,000 paths (four particle counts and two pitch steps). Its scientific verdict is evaluated only after every shard completes. [W1/E1 review](validation/physics/a5_reference/w1-e1-review.json) · [FWE25 source evidence](../test_output/srcSEP/a5-freeze-review/nominal-strict/result.json) · [Assembled driver](../test_output/srcSEP/dual-track-20261204/a5-chronology-development/chronology.9D6iAU/sanitized.log) · [F2 attempt manifest](../test_output/srcSEP/a5-f2-qualification-attempt1/attempt.json)

**Track B, signed legacy path.** On a rebuilt MPI-only executable, the B7 transport matrix passed 48/48, B8 rates 76/76, B9 exchange 58/58 and B11 smoke 81/81. B11 now replays the 48 signed and isotropic B8 source histories on the same build, including both representations, branch signs, line orientations and rank counts. Four B11 rows check the external work and initial magnetic power against the independent SI reference. The matched single-branch B9 audit reconstructed all 56 archived paired histories and identified six refused resolved runs. At the pooled upper variance, the higher-count integrated growth and damping preparations need an estimated 2.49 and 2.35 hours **each** on eight slots before the remaining gates. B9's powered feedback and full-window refusal qualification remain open. [B7](../test_output/srcSEP/dual-track-20261204/b7-native-transport/results.json) · [B8](../test_output/srcSEP/dual-track-20261204/b8-native-rates/results.json) · [B9](../test_output/srcSEP/dual-track-20261204/b9-native-exchange/results.json) · [B11](../test_output/srcSEP/dual-track-20261204/b11-final-native/results.json) · [B9 matched-mesh audit](../test_output/srcSEP/dual-track-20261204/b-clock/b9-single-branch-replay.json)

A separate signed one-branch preflight trained a frozen-work control variate on independent keys. On the held-out 60-representative cohorts its adjusted variance was 1.614 times the original for growth and 1.035 for damping. The two preparations still exceed the two-hour weekly slot; centering bias is unresolved. The 24 attempted pairs are retained. [Method and preflight](test/b9/FROZEN_WORK_CONTROL_PREFLIGHT.md)

**Track B, two populated branches.** The off-grid marked process can accumulate infinitely many events in finite time. The owner approved a stationary finite common-grid prototype for review. Strict and sanitized tests cover the former attracting intersection, both wave frames, finite escape-rate bounds, physical walls, signed bin payments and atomic refusal. At 1,024 cells per energy axis the two branch works and the net particle work differ from the fine frozen reference by 0.186%, 0.010% and 0.566% in magnitude. The two endpoint CDF discrepancies over 32,768 random paths were 0.00046 and 0.00200, with a simultaneous 99% sampling allowance of 0.00956. The independent forward-only B11 work differs by 0.96% at 512 cells. The final common-grid step passed 13/13 registered checks, including three planted defects. The signed B9 source step passed 12/12. [Prototype decision and derivation](validation/physics/TWO_BRANCH_MARKED_GENERATOR_REVIEW.md) · [Registered checks](../test_output/srcSEP/dual-track-20261204/final-stationary-qualification/run_all_test.json) · [Common-grid controls](../test_output/srcSEP/dual-track-20261204/common-grid-reviewed/run_all_test.json) · [Mesh study](../test_output/srcSEP/dual-track-20261204/energy-grid-refinement/summary.json)

On a shared 256-cell-per-axis graph, the stationary full-shell pilot refused 4/4, 2/4 and 0/4 independent full-window trials with 1, 4 and 16 representatives per occupied node, respectively. Even zero refusals in four trials permits 68.4% at one-sided 99% confidence. The deterministic calculation identifies a finite-weight effect in the feedback itself. After a mark, the particle's state and the spectrum that will scatter it have changed together. On this grid the resulting small-step covariance contribution is positive and 71.3/R times the magnitude of the negative mean-field coefficient for R representatives per node. The 49,088-particle runs cannot establish an unbiased feedback verdict. Event processing, dynamic native injection and observational scoring remain open. [Full-window work, refusal bins and covariance coefficients](../test_output/srcSEP/dual-track-20261204/reviewed-weight-pilot/summary.json)

## Self-consistent turbulence decisions, 2026-11-28

The user selected the following design and evidence requirements for
self-excited Alfvén turbulence. Production preflight still rejects dependent
scattering and local wave evolution while qualification is pending.

1. **Coupling algorithm:** weighted native particles with the constrained
   interacting jump approximation; the phase-population finite-volume system
   only as its independent continuum reference
   ([design](validation/physics/FINITE_WAVE_ENERGY_COLLISION_DESIGN.md), sections 4, 5, 10).
2. **Background of the first coupled case:** the approved Stage 12 SWCME1D
   `SHOCK_ONLY` material profile, not the canonical radial background
   ([contract review](validation/physics/WAVE_EVOLUTION_CONTRACT_REVIEW.md)).
   Its native field-line/source/restart admission remains to be qualified.
3. **Finite wave budgets (Q04):** the stimulated continuum QLT target;
   budget-feasible targets chosen before hazards, `W=0` absorbing, weight
   convergence at fixed physical density, and per-particle clocks keeping
   their residual optical depth. Open: the run-level policy after a typed
   Unresolved result.
4. **Two-model maintenance:** qualify the four-spectrum model for production
   runs and maintain the legacy two-branch model for controlled cross-model
   validation. CV10–CV12 retain their original gates as legacy software
   regressions. The scalar IV06 fixture has Extended diagnostic status
   under B4. The first paired comparison is pending review of the legacy
   representation, common case, and metrics.

**Legacy validation extension (2026-12-01).** Track B now requires
independent validation of particle-driven growth and feedback for both
legacy representations. B6–B11 take each from a reviewed physical
closure through transport, rates, energy exchange, linked restart and an
independent physical benchmark. B12 then compares qualified paths with
the four-spectrum model. The first open gate is the legacy resonance,
rate-measure and energy-normalization audit. This is a planning change.
Both legacy physical verdicts are pending. [Track B gates](validation/physics/SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#65-independent-legacy-validation-and-exit-gates)

**B6 planning (2026-12-01).** The pitch-resolved source fixes the sign of
each branch, and the integrated sum cancels the spectral bin factor for
unclipped deposits. The plan now calls for a wave-frame isotropic null,
opposite anisotropies on the same branch and an off-resonance spectrum.
Fixed wave-frame pitch quadrature defines the null and sign-reversal
populations.
The legacy bin 46 versus 48 witness now specifies the native number density
and distinguishes branch-wide integrated eligibility from bin-local spectral
eligibility. The energy-transfer test specifies the count-weight guards
and which limiter and subcycling activations it excludes. Selecting
and deriving the authoritative legacy growth law and integrated spectral
weighting remains open. Both B6 gates await implementation and review.
[B6 implementation plan](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md)

**B6 candidate and tests (2026-12-01).** The user authorized developing a
candidate for review. The derivation starts from Battarbee Eq. (10), uses
an equal harmonic-energy mixture per propagation branch, and proposes
exact finite-band `k^(-5/3)` energy weights for the integrated mode.
The native source audit, analytic generator, versioned input and hashed
candidate receipt are available.
[Candidate contract](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT.md) ·
[Reference receipt](validation/physics/b6_legacy_candidate.json)

| Representation | Tested | B6 exit |
|---|---|---|
| Integrated | Candidate projection, common initial slope, finite-time branch solution, weight guards in the formula witness and magnetic-energy ledger. Native production admission rejects active legacy evolution. | **OPEN.** Review the two-branch rate, fixed spectral shape and native particle estimator. Linked mover-to-manager and feedback trace is outstanding. |
| Wave-number-resolved | Candidate signed/null rates, bin projection and edge controls, legacy same-bin and discordant-bin witnesses and magnetic-energy ledger. Production admission rejects active legacy evolution. PNW02 passed fixed-grid and immutable owner guards on one and two ranks. | **OPEN.** Review the two-branch rate, sub-bin shape and native particle estimator. Linked transfer and feedback trace is outstanding. |

`make -C srcSEP test-b6-legacy-reference` passed. The generator reproduced
identical bytes at 50 and 90 decimal digits with Python 3.8 and 3.14.
Four reference controls were detected by their intended assertions
(fixed sign, unweighted projection, magnetic factor of one, exterior bin
clamp). Verification also rejected an altered receipt. The separate native
guard runner passed 4/4 and linked CV06–CV12 passed 7/7 using the Nov. 30
nightly executable at `1c8ba659`. Evidence is under
`test_output/srcSEP/b6-native-guards-20261201-final/` and
`test_output/srcSEP/b6-cv-native.gYLttB/` in this checkout. The initial
attempts recorded MPI bootstrap restrictions and an omitted PNW02 fixture
selector. The final runs used MPI socket access and the registered fixture.

**B6 candidate review (2026-12-01).** The next revision must normalize on
a provenance-backed physical spectrum, test grid invariance and seed both
representations with the same exact bin integrals. The v1 0.5 s case
supports an initial-slope check. A separate finite-time fixture will
resolve the history difference above the readback bound. The plan adds a
two-harmonic test for even pitch anisotropy and assigns the native
half-payment discrepancy to B9. The physical spectrum and harmonic domain
await review. Candidate v1 test receipts retain their original scope.
[Candidate review and decisions](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT.md)

**B6 plan review follow-up.** The sign fixture now derives the exact
Eq. (10) prediction separately in each wave frame. A matched-moment
counterexample shows why the native pitch reconstruction needs an
accuracy bound in addition to positivity. The plan also specifies an
owner-side exact-seed readback and distinguishes a matched initial
slope from the fixed-shape model's representability limit. The
provenance, conversion frame and physical lower edge of the spectrum
remain open decisions. [B6 implementation plan](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md)

**B6 handoff to B7.** The shared turbulence core uses grid limits as
edges when projecting empty spectral storage, refilling a zero branch
or distributing a specified boundary energy or flux. The grid contract
defines those limits as centers. On the 128-bin grid the core weights
differ from the legacy initializer by −0.753% in bin 0 and +6.652% in
bin 127. B7 will resolve the convention and verify all three paths
against the reviewed projection. [B6 source trace](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#2-b61--trace-the-executable-model)

**B6 spectrum proposal (2026-12-01).** A published spatial slab shape
with prescribed finite support is proposed for the first controlled
deck. Two distinct numerical grids give the same projected shell rate
in the planning calculation. The published 1 AU parameter set puts
94.46% of the shape's magnetic energy below the legacy minimum center.
The review revision uses separately initialized branch cases. A shared
population needs a separate joint-run reference. The roughly 4% cold
Hall-MHD phase-speed shift at the upper cutoff is a model limitation of
the nondispersive test. The proposal records the SI Hall coefficient
and the distinct forward-growth and backward-damping histories at the
same magnitude of integrated exposure. The spectrum and linked scoring
remain pending physics review. [Spectrum proposal and numerical checks](validation/physics/B6_LEGACY_SPECTRUM_PROPOSAL.md)

**B6 boundary review (2026-12-01).** The writer audit now records the
integrated and resolved right-boundary capture and restore. The first
matched-seed and empty-branch assertions apply to the scored interior.
The resolved source manager can restore the backward spectrum inside
its source call. A whole-line ledger must record that signed overwrite
separately from particle exchange and physical face flux.
[Writer trace](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#2-b61--trace-the-executable-model) ·
[Energy ledger](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#5-b64--derive-energy-exchange-and-transport-reference-budgets)

**B6 plan approved (2026-12-01).** The user approved the updated
implementation plan. Work can proceed on the independent reference and
native witnesses for both legacy representations. The dated physics
decisions, frozen reference and bounds, and linked traces are required
for the separate closure records.
[B6 implementation plan](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md) ·
[B6 closure criteria](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#8-exit-and-downstream-decisions)

**B6 implementation and exchange review (2026-12-01).** The independent
fixed-support slab reference and the archived v1 reference both PASS
`make -C srcSEP test-b6-legacy-reference`. The slab reference gives
`Γᴱ_int = ±5.46227e-8 s⁻¹` on the controlled deck and separates the
fixed-rate integrated and resolved histories for each direction. It checks
the isotropic null, bin projection and grid invariance, harmonic averaging,
and a counterexample to admission by the first pitch moment alone. The user
approved the native proton mass and charge with `ρ=n m_p` for the physical
reference. The native source diagnostic retains the historical constants,
whose mass and charge are lower by 0.72239% and 0.01102%, respectively.
The schema 2 slab receipt used by these linked runs has SHA-256
`8d840011a8454bb13b5523c53eeb32725a2d776c133d0515d01753000607df1f`.
[Reference fixture and equations](validation/physics/README.md) ·
[Native test commands and trace fields](test/README.md#b6-legacy-two-wave-physics-reference-and-native-witness)

`B6N01` runs two actual FTE-Dmumu host steps per case. The one-rank runs
verify the observed legacy source signs, mover exposure and next
coefficient read. The two-rank runs detect stale contributions for both
directions. These are native characterization verdicts.

| Representation | One MPI rank | Two MPI ranks | First-step interior exchange evidence |
|---|---|---|---|
| Integrated, 1 J | 2 PASS | 2 FAIL | Particle payments are unresolved on both steps. The apparent residuals in the original trace are below the resolution of the velocity conversion through `γ`. |
| Integrated, 5,000 J | 2 PASS | — | Both steps in both directions resolve `Σ_i w_i ΔK_i ≈ −ΔE_B`. The measured ratio `Σ_i w_i ΔK_i/(−ΔE_B)` is 0.99989–1.00015. |
| Wave-number-resolved | 2 PASS | 2 FAIL | Forward residual `−4.24e-6 J`. The backward source deposits in bin 34 while the particle recipient is in bin 35, and the manager suppresses growth. |

All first-step source comparisons and the four one-rank second-step
comparisons agree with the reconstructed historical deposit within
`5.77e-16` relative. At two ranks the excess in the second reduction
matches the previous step's reduced value to `4.07e-20` in raw G units.
The integrated non-owner's stage ledger misses the exchange on both
steps, with errors up to `8.81e-12` magnetic J. Both resolved ranks agree
with pre/post readback within `4.45e-16` magnetic J in these cases. The
resolved boundary overwrite contributes `+0.5` or `−0.5` total J as staged.
The blocked backward case is a zero-change coefficient control. The
largest error in the next coefficient ratio for the original 1 J cases
is `3.34e-16`. On the forward 1 J case, the resolved magnetic change is
`6.065e5` times the integrated change in magnitude. The two magnitudes are
`77.62` and `1.280e-4` times the proton slab's projected `0.5 s` change,
respectively. These measured ratios are inputs to the B8 normalization audit. The two
legacy production admission guards and the one- and two-rank fixed-grid
and four-spectrum ownership checks pass 4/4. The existing linked
CV06–CV12 regression passes 7/7 on the same rebuilt executable.

The standalone field-line executable was rebuilt with GCC 9.4.0, Open MPI
4.0.3 and OpenMP enabled from `797789a7882c8dce15768d9eddd2b1eb4d37705f`
plus the working-tree overlay. The runs used one OpenMP worker. The final
executable SHA-256 is
`e561e68d521d75563d310d7992cc85d9aba967ec6ccf06ae6b38796bcfb416a6`.
The reports retain per-rank traces, exact commands, source and input
digests, seeds, and signed operands. The named failing reduction test is
retained for B10, the sign discrepancy for B8, and the recipient and
exchange discrepancies for B9.
[Witness results](../test_output/srcSEP/b6-exchange-review/results.json) ·
[Guard results](../test_output/srcSEP/b6-exchange-review-guards/results.json) ·
[CV06–CV12 results](../test_output/srcSEP/b6-exchange-review-cv/srcsep-tests.json) ·
[Original witness results](../test_output/srcSEP/b6-implementation.hFHJmZ/native-witness-final/results.json)

At this stage both B6 gates were open. The linked evidence covers the manufactured
source-only interior and the resolved boundary overwrite. Closure requires
the dimensional legacy rate contract and estimator accuracy domain, the
finite-reservoir exchange rule, and an independent B11 benchmark. The full
residence and same-bin transfer fixtures remain to be qualified against
those decisions. The reference history holds the particle distribution
and rates fixed in time. [Closure and handoff](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#8-exit-and-downstream-decisions)

The [B6 closure proposal](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#9-closure-proposal-for-review)
records the remaining decisions, the independent frame and finite-capacity
references, the missing native same-bin transfer witness, and the proposed
B11 benchmark. Review and evidence were pending for both representations
at that stage.

**B6 closure proposal review.** The independent proton slab receipt
now records the signed relaxation budget for each propagation direction
and anisotropy sign. The monoenergetic shell's pitch gap is
`|μ_σ|<0.29933186`; flattening the two accessible intervals releases
`9.55474e−4 J` total (`4.77737e−4 J` magnetic) for growth. The 0.01-exposure
wave histories remain frozen-particle operator controls. The proposal
requires both particle and wave capacity for damping, assigns the historical
kernel constants and unresolved raw G normalization to B8, and leaves the
resonance-derived B11 native feedback score unavailable pending a compatible
B9 provider. Both reference checks pass. The version 3 receipt SHA-256 is
`1ba779d79df15ffcee61a452844cb49b0514df69652a807ada8f5a56625e9506`.
[B11 scoring and window](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#94-select-the-independent-b11-benchmark-at-b6) ·
[Updated receipt](validation/physics/b6_legacy_slab_candidate.json)

**B6 closure implementation.** Both representations have a completed
closure evidence package for §8 review. The independent reference
verifies exact frame, trajectory-clock and occupancy measures; the
sign and SI normalization of the smooth-shell wave source; and the
single-recipient exchange and straight-tube flux budgets. The independent
energy moment agrees with the bin-integrated source to `1.70e−14` relative.
The integrated rate is `±5.50296e−8 s⁻¹` for the smooth shell. The
64-cell speed estimator's conservative sign certificate covers 12 of 13
resonant bins, with the remaining bin flagged for B8.

Native **9 PASS / 4 FAIL**. The integrated crossing splits one actual
0.5 s mover interval into `0.125036223 s` and `0.374963777 s`, with the
two-cell historical source check agreeing within `5.41e−16` relative.
The two resolved bin-15 cases produce measurable particle writes above
roundoff. Both reproduce the historical `−ΔE_B` payment and retain the
resulting total-energy deficit for B9. The original four two-rank cases
failed on stale G and supply the B10 fail-before evidence. All four negative
controls fail at their intended assertions. Three reference checks, four
admission/ownership guards, ten CLI checks and seven linked CV06–CV12
regressions pass. The native cases use
build `797789a` plus the working-tree overlay, GCC 9.4.0, Open MPI
4.0.3, and one OpenMP worker per rank. The referenced reports bind the
exact run commands, fixture hashes and executable identity.
[Closure evidence](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#10-closure-implementation-and-evidence-for-review) ·
[Native results](../test_output/srcSEP/b6-closure/native-review/results.json) ·
[Build and test provenance](../test_output/srcSEP/b6-closure/closure-provenance.json)

**Legacy MPI source and ledger fix (2026-12-02).** The shared adapter
retires the consumed `G` arrays on every replica after either legacy
manager finishes. The integrated path gathers owner magnetic energy
before the stage ledger and core import. All **15 native B6 witnesses**
and all **four one-vs-two-rank comparisons** pass. The nine original
one-rank cases retain the archived metrics and byte-identical traces. Both two-rank
empty-source cases report zero new records, zero reduced source bins and
zero stage exchange on every rank, with exact wave-state equality.
The three reference receipts, ten CLI checks, four admission/ownership
guards, 23 turbulence-core cases, seven transport-common cases and seven
linked CV06–CV12 regressions pass. The B8 rate and B9 exchange discrepancies
retain their original evidence. This record covers the B10 source and ledger
regressions on the tested MPI layouts. Omitting the all-replica clear
reproduces both empty-source failures. Omitting the early integrated
gather reproduces the integrated ledger failures while the resolved
cases pass.
[Native results](../test_output/srcSEP/b6-mpi-fix/native/results.json) ·
[Guard results](../test_output/srcSEP/b6-mpi-fix/guards/results.json) ·
[CV06–CV12 results](../test_output/srcSEP/b6-mpi-fix/cv/srcsep-tests.json) ·
[Build and test provenance](../test_output/srcSEP/b6-mpi-fix/provenance.json)

**B6 signed off and closed (2026-12-02).** The user approved all four
closure items for integrated and wave-number-resolved storage. The
approved contract covers the bounded stationary proton source, the
single-recipient finite exchange oracle under Q04, the frozen reference
and native evidence, and the staged B11 benchmark and handoffs. The
latest campaign passes all 15 native B6 witnesses and all four MPI
layout comparisons. The 64-speed-cell estimator's uncertified bin and
the historical rate discrepancies go to B8. The half-payment, recipient
mismatch and compatible exchange provider go to B9. B7 transport and B8
particle-driven rates are ready to start independently. The independent
legacy physical verdict remains a B11 gate.
[Signed closure record](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#11-closure-decision-2026-12-02) ·
[Approved physics contract](validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT.md)

**B7 and B8 implementation planning (2026-12-02).** Both phases are open.
B7 has a transport-only native test plan for the centered-grid projection,
signed characteristics in stationary uniform and varying tubes, and
boundary energy accounts. Its legacy default projection uses full-width
centered storage bins. B8 has a source-only plan for exposure, signed SI
rates, per-bin estimator accuracy and native energy readback. It now
specifies a same-panel rate replay to resolve the wave clock and a 64-panel
speed-error check for bin 28 before native scoring. Each phase can be
developed on the signed B6 tree. Closing either phase requires the B6, B7
and B8 regression results from the combined revision. Each phase supplies
an integrated and a resolved verdict for B9.
[B7 implementation plan](validation/physics/B7_LEGACY_WAVE_TRANSPORT_PLAN.md) ·
[B8 implementation plan](validation/physics/B8_LEGACY_PARTICLE_RATES_PLAN.md)

**B7 and B8 implemented and verified in the controlled domains
(2026-12-02).** Both representations pass on the combined configured proton
field-line executable built from `2f19afeb3fff` plus the B7/B8 source overlay.
The executable SHA-256 is
`fbd9f40a3b2d7f2932298aa4f2d8b85c86528e0d48a5fd3170295cf7823b9e2a`.
The exact 244-entry Routine catalog still verifies. The earlier bound-MPI
attempts timed out under contention. Independent MPI jobs completed with
CPU binding disabled and a 420 s per-case infrastructure timeout.
[Combined evidence and build provenance](../test_output/srcSEP/b7-b8.XldYX7/combined-provenance.json)

- **B7.** The core uses full-width centered-bin Kolmogorov projection,
  exact spectral identity, and a donor-volume CFL computed from the same
  face fluxes as the update. It passed 32 linked stationary cases and 16
  exact one-rank/two-rank comparisons. The maximum variable-profile relative
  L2 error was 0.058587 and the maximum signed ledger error was
  `1.51×10⁻¹⁴` magnetic J. The strict and ASan/UBSan transport suites
  each passed ten cases. Six focused core assertions failed on the B6
  core and pass with B7. Nine planted variants failed their named checks
  across the core and transport mutation runners. Reflection and cascade
  evidence covers the retained numerical operators.
  [Native B7 results](../test_output/srcSEP/b7-b8.XldYX7/b7-native-final-retry/results.json)
- **B8.** The controlled FTE-Dmumu diagnostic collects actual native path
  records, reduces wave-frame panel moments before normalization, and
  applies the signed magnetic-energy rate through native owner storage.
  The 64 one-/two-rank cases and eight supplementary two-worker cases
  passed. Thirty fixed-cell rank-pair comparisons and all 32 two-rank
  replica comparisons agreed exactly in their moments, rates and stored
  energies. Both crossing layouts saw contributions from the two segment
  owners. All 13 resonant signs pass, including bin 28. The largest
  same-panel replay difference was `1.143×10⁻¹⁴` relative against
  `10⁻¹²`. The source suite passes strict and ASan/UBSan builds,
  the three fixed-density populations and all three compiled mutations.
  A separate build with B6's core passed eight cases with all 12 rank
  traces byte-identical to the combined build.
  [Native B8 results](../test_output/srcSEP/b7-b8.XldYX7/b8-native-unbound/results.json) ·
  [Two-worker results](../test_output/srcSEP/b7-b8.XldYX7/b8-worker2-unbound/results.json) ·
  [Layout comparisons](../test_output/srcSEP/b7-b8.XldYX7/b8-layout-comparison.json) ·
  [B6-core isolation](../test_output/srcSEP/b7-b8.XldYX7/b8-b6-core-only/rebuilt/combined-comparison.json)
- **Predecessors.** The combined executable passed all 15 B6 witnesses,
  four B6 layout comparisons, four B6 guard cases and all seven linked
  CV06–CV12 cases. The nine historical one-rank metric sets and traces
  were byte-identical to the signed archive.
  [B6 witnesses](../test_output/srcSEP/b7-b8.XldYX7/b6-native-unbound/results.json) ·
  [B6 guards](../test_output/srcSEP/b7-b8.XldYX7/b6-guards-final/results.json) ·
  [CV06–CV12](../test_output/srcSEP/b7-b8.XldYX7/cv-final/srcsep-tests.json)

On 2026-12-04 the owner accepted B7 stationary operator verification and B8 certified source verification for integrated and wave-number-resolved storage. Physical cascade accuracy remains open. B9 owns the powered matched-mesh feedback comparison and the full-window refusal bound. B11 retains the independent kinetic comparison. B8's source admission is the certified
stationary, one-branch proton deck and its interior path exposures. The guard
rejects an exterior particle exit in this diagnostic. Its long frozen
history uses the native wave operator with the particle reservoir removed.
The finite exchange and broader feedback qualification remain B9 work.

**B7/B8 code-review follow-up (2026-12-02).** The linked executable was
rebuilt from `2f19afeb3fff` plus the reviewed source overlay with the
`sep_reduced_front__field_line` application, `nospice` and OpenMP. Its
SHA-256 is `69d60326ad123a6df26c5cc2ca8a9cdd32086bb0af159be00fc43e5e0f055923`.
[Review build and run provenance](../test_output/srcSEP/b7-b8-review.ChNlfA/review-provenance.json)

- **B7 flux.** Each channel uses the face nearest the transported pulse
  center. Across the 32-step variable-tube cases the maximum nominal
  signed face-flux error was `0.002005525` magnetic J, below the
  `0.003` J limit set from the pre-run donor calculation. Both 10%
  Alfvén-speed perturbations breached the limit in every active channel.
  The smallest control error was `0.005331457` J, and the smallest
  backtrace support margin was `0.10086 L` against the required `0.02 L`.
- **B7 ledger and orientation.** The original accounting self-check
  removed a ledger term in the test with the production writer intact.
  It produced residuals of `1.5` J for integrated storage and `2.25` J
  for resolved storage on both rank layouts. Reflection and cascade passed
  in both orientations, with eight aligned/reversed trace pairs
  byte-identical. The run includes 40 nominal cases, eight speed controls,
  four accounting self-checks and 22 exact one-/two-rank comparisons.
  The nine compiled B7 mutation checks also passed.
  [Native B7 reports](../test_output/srcSEP/b7-b8-review.ChNlfA/b7-native/results.json)
- **B8 harmonic domain.** Strict and ASan/UBSan builds rejected the
  pure-even and mixed pitch populations as `UnsupportedConfiguration`.
  The admission nodes are inside a speed panel. The independent history
  integrates the two harmonic energies at the exact B6 shell speed and
  `k=3a` and reproduced the frozen relative excess `4.829668×10⁻⁴`.
  [Source checks](../test_output/srcSEP/b7-b8-review.ChNlfA/source-final.log)
- **B8 native admission.** A valid host step supplied records for
  replay at the production queue and driver. The uncertified identity,
  changed momentum and clipped exterior exit returned
  `UnsupportedConfiguration`, `InvalidParticleState` and `OutOfDomain`,
  respectively, on every rank. Each refusal preserved the published
  authoritative and derived wave state and external drive receipt, and
  drained the queue. Each of the 12 refusal cases changed exactly one
  accepted mover record before replay. The native runner passed 64
  nominal cases and all 12 refusals, with 36 exact layout pairs and 38
  exact two-rank replica comparisons.
  [Native B8 reports](../test_output/srcSEP/b7-b8-review.ChNlfA/b8-native/results.json)
- **Predecessors.** The reviewed build passed 15 B6 witnesses, four B6
  guards and all seven CV06–CV12 cases. The nine historical one-rank B6
  metric sets and trace digests matched the signed archive. All 244
  Routine catalog descriptors still match the fixture manifest digest.

**B7 native overwrite and fixture follow-up (2026-12-02).** Built the
`sep_reduced_front__field_line` application with `nospice` and OpenMP from
`8d9b93e` plus the B7 review changes. Two separate variants each remove
one production cap write. All builds use the same B7 test executable
source and the same hashed boundary request. The unchanged test computes
the expected signed receipt from the staged cache target and pre-write
cap state. Omitting either write gave zero observed cap change and failed
the whole-line ledger and direct cap readback on one and two MPI ranks.
The ledger residual was `1.5` magnetic J for integrated storage and `2.25`
magnetic J for resolved storage.

Fixture schema 2 stores the variable-tube probe selection rule, support
margin, speed multipliers and `0.003 J` limit. The verified receipt stores
all 12 scored face indices. Those faces and the original continuum and
projection reference values match the previous evidence exactly. The
native runner passed 40 ordinary cases, eight speed controls and four
compiled writer controls. All 22 one-/two-rank metric comparisons were
exact, and all 40 ordinary trace sets were byte-identical to the previous
campaign. The nominal flux error reached `0.002005525 J`. The smallest
wrong-speed flux error was `0.005331457 J`. The B7 plan now documents the
donor-volume stability bound computed from actual face rates. The strict
and ASan/UBSan B7 source runs passed, along with all 23 shared turbulence
core cases. The sanitizer run completed outside the sandbox after a
LeakSanitizer process-inspection error in the sandbox.
[Native reports](../test_output/srcSEP/b7-overwrite-review.Fj71HY/b7-native/results.json) ·
[Build provenance](../test_output/srcSEP/b7-overwrite-review.Fj71HY/build-provenance.json) ·
[Result comparison](../test_output/srcSEP/b7-overwrite-review.Fj71HY/review-summary.json) ·
[Source results](../test_output/srcSEP/b7-overwrite-review.Fj71HY/source.log) ·
[Sanitizer results](../test_output/srcSEP/b7-overwrite-review.Fj71HY/source-sanitized-retry.log)

**B9 implementation and feedback preflight (2026-12-02).** The owner
approved the single-branch wave-frame process with per-link kinetic
payment, staged host-interval reduction and atomic refusal. The owner
selected the density-increase preflight. The standalone reference uses
the signed B6 transaction. The linked experiment exercises FTE-Dmumu,
the actual particle payload and wave owners in both representations.
The controlled diagnostic assumes a stationary analytic proton tube
with no births, crossings or simultaneous active wave branches. Its
pitch-state and residual optical-depth metadata are scoped to the
diagnostic process. Persisted metadata and arbitrary migrations belong
to the wider workflow qualification.

**Implementation sign-off (2026-12-02).** The owner accepted the bounded
B9 implementation for integrated and wave-number-resolved legacy
storage. The separate coupled feedback gate remains open in both
representations until a powered comparison and a predeclared
wave-budget refusal bound are met.

The review reran the strict and ASan/UBSan exchange tests in a POSIX
shell without ripgrep. Six source controls reached their detecting
assertions, including omission of the `1/γ_A` wave clock and closing an
open pitch endpoint. The endpoint tests also exercise exact admission
at the closed pole and byte-preserving `Resolution` for a sub-ulp
magnetic half-payment.

The independent rate replay exposed a `1.65e-8` relative error in the
single-panel integral of the whole slab. The integrated normalization
now sums the same physical intervals as the resolved normalization.
The linked hazard is checked against independent log-wavenumber
quadrature at each interval. The maximum observed relative difference
was `2.63e-16` against a `1e-13` bound. The review build passed 58
native cases on one and two MPI ranks with exact reported layout
agreement and a maximum closed-cell residual below `2.38e-16 J`.
The new cases cover initial gap occupants in both representations and
rounded internal resolved edges on both pitch signs. Three compiled
native defects reached the intended assertion in all 10 launches.
The peer refusal fixture verifies unchanged particle and wave bytes
before the host applies its fatal-error policy. Another 24 cases
passed in the one-/two-rank and one-/two-worker layouts.
[Native matrix](../test_output/srcSEP/b9-review.gVD2J3/native-publication/results.json) ·
[Source checks](../test_output/srcSEP/b9-review.gVD2J3/source-b9-posix.log) ·
[Layout checks](../test_output/srcSEP/b9-review.gVD2J3/native-workers/results.json)

The feedback pilot was repeated on the review executable with the same
seed and layout schedule. At `250 m^-3`, the independent host-time
continuum predicts a streaming contrast of about `7.5e3 m^-2 s^-1`
in integrated storage and `3.0e4–3.2e4 m^-2 s^-1` in resolved storage
after `2400 s`. The native
pilot completed all 64 runs over `100/50/25 s` host steps. Its four
paired seeds per case at `100 s` gave standard deviations of
`2.14e5–3.20e5 m^-2 s^-1`.

At `600 m^-3`, six of eight resolved coupled runs at `100 s` with three
representatives per node hit the wave-budget refusal. The retry at
`50 s` with 12 representatives per node completed all 16 integrated
and resolved runs. The resolved paired means still disagree in sign
with the continuum predictions. The independent infinite-count
calculation on the matched native pitch mesh and `50 s` host step
agrees with the continuum contrasts to within `2.1%`. The samples do
not bound the remaining finite-weight bias or the refusal probability.
The powered feedback verdict remains open for both representations.
[250 m⁻³ pilot](../test_output/srcSEP/b9-review.gVD2J3/feedback-100s/results.json) ·
[600 m⁻³ pilot](../test_output/srcSEP/b9-review.gVD2J3/feedback-600/results.json) ·
[600 m⁻³ refined pilot](../test_output/srcSEP/b9-review.gVD2J3/feedback-600-refined/results.json) ·
[Independent preflight](../test_output/srcSEP/b9-exchange.br1eK3/feedback-preflight.json) ·
[Matched mesh reference](../test_output/srcSEP/b9-exchange.br1eK3/feedback-matched-mesh-600.json) ·
[Initial implementation campaign](../test_output/srcSEP/b9-exchange.br1eK3/qualification-summary.json)

The combined review build passed 15 B6 witnesses and four owner/admission
guards, 48 B7 transport and speed-control cases, the 12-case B7 boundary
matrix including its four compiled cap-writer controls, 76 B8 cases
and all seven CV06–CV12 fixtures. The B6, B7 and B8 native metrics
match the initial implementation campaign exactly. The review records
the source and executable SHA-256 for the nominal build and each compiled
control.
The Routine catalog matches the reviewed 244-entry manifest digest.
B9N01 is an Extended fixture.
[Build provenance](../test_output/srcSEP/b9-review.gVD2J3/build-provenance.json) ·
[Native control provenance](../test_output/srcSEP/b9-review.gVD2J3/variant-provenance.json) ·
[Review qualification summary](../test_output/srcSEP/b9-review.gVD2J3/qualification-summary.json) ·
[B9 exchange and feedback plan](validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md)

**Track A/B tests in the automatic routines (2026-12-02, `1b0921d`).** On
the user's request, every test executed so far as Track A or B evidence runs
automatically. Later stages follow the same rule (plan section 2,
AGENTS.md). The nightly srcSEP runner adds 19 steps: A3/A4 mutations, A5
reference checks, the A6.1 SWCME material routine, ASan/UBSan and mutation
steps, the B6-B9 source suites and B7 mutation runners, and the native B6-B9
matrices on one and two MPI ranks. A copy of `161b2ed` plus the changes
later committed as `1b0921d` was configured as on passion (SPICE, MPI-only). There the
orchestrator ran all new steps: 438 of 439 results passed in 1917 s,
including the 127 s build. The one FAIL was the A3 control
`cross-the-bin-edge`. Its mutation anchor had been stale since the A4
commit `88df521`, so manual A3 campaigns no longer exercised it. Its
restored anchor is part of `1b0921d`, and the rerun step passed 13/13.
The 19 steps take 1787 s, so the runner's limit rises from 210 to 240 min
with an expected 179 min. The weekly long-routine runner
`sep-legacy-native-controls` builds the two B7 cap-overwrite variants,
three B9 compiled defects and an OpenMP build. In the same export it passed
57/57 in 398 s, including 24 exact one-/two-rank and one-/two-worker B9
layout cases. The B9 feedback and A5 sizing pilots stay manual until their
pass criteria are frozen.
[Placement table](test/README.md#nightly-and-weekly-placement-of-the-track-a-and-b-tests) ·
[Validation reports](../test_output/srcSEP/nightly-stage-steps.20261202/run-nightly-steps/run_all_test.json) ·
[Weekly controls](../test_output/srcSEP/nightly-stage-steps.20261202/run-weekly-controls/run_all_test.json)

**B10 owner decisions (2026-12-02, reviewed at `1b0921d`).** The plan compares a
continuous run, a writer that saves and continues, and a fresh reader. It
requires equal cut states, post-cut histories and final states for each
legacy representation. On 2026-12-02 the project owner approved the
save-and-continue test and all six decisions covering request lifetime,
particle storage, numeric encoding, threaded restart, historical-source
handling and changed-rank loads. The full MPI-only
one-/two-rank matrix is planned for nightly execution and the uninterrupted
OpenMP comparison for the existing weekly build.
[B10 workflow and restart plan](validation/physics/B10_LEGACY_WORKFLOW_RESTART_PLAN.md)

**B10 implementation (2026-12-02).** Schema 6 saves and restores the fixed
stationary legacy deck in either the opted-in B9 exchange mode or the
historical B6 source mode. The B9 owner stores the exact pitch node,
wave-frame orbit, residual hazard and consumed request independently of
the native PIC layout. The codec preserves the cap reservoir on its
owning rank and checks the published wave replicas. The native three-run
comparator checks the cut, save side effects, resolved event histories
and final state. It scores the wave-frame exchange in total particle J
and magnetic wave J and checks the resumed rate against the actual cut
spectrum. The latest nightly orchestrator passed 127 checks, including 36
continuous/write/resume triplets, 86 native refusal cases, 15 layout
pairs scored in one assertion, and the strict and ASan/UBSan source
codec controls. The 66 load refusals were followed by a valid restore
in the same process, with exact decoded cut state on every rank.
The registered weekly runner passed 114 checks, including 28 B10 fault
cases, eight B10 OpenMP cases and six schema-5 compatibility cases in
two layout groups. The previous writer was built from `1b0921d`.
The latest linked build passed all 229 B6–B9 regression checks and three
fresh-process CP05F checks. All 150 B9 CSVs matched the signed
predecessor byte for byte. CV06–CV12 passed 7/7. The
Stage 7 schema-5 compatibility suite passed all 23 process checks on a
clean CPU MPI build with audited PIC dependencies. It covered CP05C/O/OF/F
and the missing-fixture refusal. The targeted material campaign passed 3/3, including Parker
1→8-rank restart against an uninterrupted eight-rank run and corrupt-file
refusal. The full material checkpoint campaign passed all 58 process
checks, covering Parker, FTE-Dmumu and FTE-MFP on one, two, four and
eight ranks, changed-rank restores, topology changes and late vetoes.
The latest MPI-only matrix took 411 s with four concurrent
case groups. The runner reported a maximum local child RSS of 5.86 GiB.
[Nightly orchestrator](../test_output/srcSEP/b10-remaining-nightly-final/run_all_test.json) ·
[Build identity](../test_output/srcSEP/b10-remaining-nightly-final/build-identity.json) ·
[Reader and resumed-state metrics](../test_output/srcSEP/b10-remaining-nightly-final/reader-and-metrics.json) ·
[Weekly orchestrator](../test_output/srcSEP/b10-remaining-weekly-orchestrated/run_all_test.json) ·
[Weekly build and case details](../test_output/srcSEP/b10-remaining-weekly-orchestrated/legacy-native-controls/summary.json) ·
[Legacy and CP05F regressions](../test_output/srcSEP/b10-remaining-regressions/run_all_test.json) ·
[B9 trace identity](../test_output/srcSEP/b10-remaining-regressions/b9-trace-comparison.json) ·
[Cross-model fixtures](../test_output/srcSEP/b10-remaining-cv-system-python/srcsep-tests.json) ·
[Stage 7 compatibility](../test_output/srcSEP/b10-remaining-stage7-final/summary.json) ·
[Targeted material compatibility](../test_output/srcSEP/b10-material-targeted/summary.json) ·
[Full material compatibility](../test_output/srcSEP/b10-material-regression/run_all_test.json) ·
[Source and native runner guide](test/README.md#b10-stationary-legacy-restart)

| Legacy storage | MPI-only triplets and refusals | Maximum resumed rate relative error | Maximum resumed energy residual |
|---|---|---:|---:|
| Integrated | 17 triplets and 43 refusals PASS | `2.21e-16` | `2.69e-16 J` |
| Wave-number-resolved | 19 triplets and 43 refusals PASS | `3.85e-17` | `2.27e-17 J` |

**B10 review follow-up.** The rebuilt MPI matrix passed 126/126 native
cases with 36 triplets and 90 refusals. The matrix, cross-layout and
executable/fixture receipt checks all passed. The four orbit refusals
report distinct causes. A separate numeric-format probe edits the
schema-6 significand width with valid CRCs. All 70 load refusals restored
the original valid cut after refusing their probe. The strict and
sanitized codec and 65 orchestrator self-tests passed.

The nominal preflight freezes the stable ID, pitch node and outgoing
bins for both same-node hazard predictions. Its smallest separations are
`1.19e-5` integrated and `4.37e-5` resolved against the `1e-13` relative
rate allowance. It also freezes the 16-segment owner map and the work and
cut bins of the 48 particles on each active owner. The writer fault
advances the live Dmumu draw state. The restore fault must expose a lost
consumed marker before the host's interval guard fires. A changed
checkpoint hash is an ERROR. The B10-only weekly driver passed all 68
build and test checks. It caught the operative save-RNG fault in all
four layouts and the lost-consumed-marker fault in all eight prescribed
growth and damping cases. All 36 compiled fault cases, all eight OpenMP
layout cases and all six pinned schema-5 operator restarts passed.
[Frozen fixture](test/b10/restart_fixture.json) ·
[Native review verdicts](../test_output/srcSEP/b10-review-fixes.N6tWcb/native/results.json) ·
[Weekly review verdicts](../test_output/srcSEP/b10-review-fixes.N6tWcb/weekly/summary.json) ·
[Build identity](../test_output/srcSEP/b10-review-fixes.N6tWcb/build-identity.txt)

Formal B10 closure awaits B9's powered feedback comparison and
batch-refusal probability bound.

**B11 plan review, 2026-12-02.** The plan records separate prerequisites
for integrated and resolved storage. B7 and B8 acceptance, B9 powered
feedback and refusal evidence, and formal B10 closure remain open for both.
B10's implementation is committed as `661c4d2`. Independent reference and
bounded control development can proceed. B8-dependent scores remain SKIP
until accepted. The pilot arm means are consistent with sampling
noise, and the bias and refusal allowances remain unresolved. Scoring
uses signed work in J, with independent kinematic and ledger checks.
The first new pilot measures variance and cost versus particle count.
At the archived spreads the conservative case sizes exceed the weekly
slot. The B11 plan caps the complete test at two hours on eight allocated
MPI slots. A bounded preflight will measure variance reduction and
startup reuse, and evaluate a per-bin resource bound. Each native
comparison reports storage modeling error against a shared fine-grid
reference. Assign the B9/B11 powered experiment and review the B7 cascade
disposition before the scored campaign.
[Implementation and closure plan](validation/physics/B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md)

**Initial B11 development evidence, 2026-12-02.** The independent source route passed
all six checks. The B11 power is `5.50296326035e-8 J/s` for the 1 J seed.
The pitch and wavenumber integrals agree at rounding precision and are
about `8.2e-8` above the earlier B6 quadrature in relative units. The
partially resonant bin 28 gives `1.4272e-12 s^-1` and exceeds its absolute
sign allowance. All 32 bounded native processes passed on one and two
MPI ranks. The layout and orientation comparison also passed. The
largest independently reconstructed magnetic payment error was
`4.16e-17 J` or less. These runs used the source overlay on
`661c4d2`, GNU 9.4.0 and Open MPI 4.0.3 with one worker.
[Source verdicts](../test_output/srcSEP/b11-development/source-final/run_all_test.json) ·
[Native verdicts](../test_output/srcSEP/b11-development/nightly/results.json) ·
[Build identity](../test_output/srcSEP/b11-development/build-identity.txt)

The B6–B10 source regression targets passed. The same linked build
passed all 58 B9 native layout cases, all 90 B10 quick restart and
refusal cases and both layout comparisons, and all seven CV06–CV12
cases. The orchestrator self-test passed all 68 checks.
[Predecessor source log](../test_output/srcSEP/b11-development/predecessor-source.log) ·
[B9 linked results](../test_output/srcSEP/b11-development/b9-regression/results.json) ·
[B10 restart results](../test_output/srcSEP/b11-development/b10-regression/results.json) ·
[CV06–CV12 results](../test_output/srcSEP/b11-development/cv-system-python/srcsep-tests.json)

The configured weekly runner has a 120-minute end-to-end limit and
uses up to eight MPI slots. Its trial took 362 s after the native build.
All 48 finite-weight processes completed and the reference and sizing
checks passed. The separate integrated, 128-bin and 512-bin growth
contrasts at 250 m⁻³ were `−6.30e-4`, `−2.66e-3` and `−2.68e-3 J`.
The original report used a separate four-pair variance for each cost
projection. The review below supersedes that comparison of individual
strata. Four pairs per stratum cannot establish the refusal
probability bound even though the study recorded zero refusals.
[Weekly runner](../utility/nightly/runners.long.json) ·
[Sizing results](../test_output/srcSEP/b11-development/weekly/results.json) ·
[Refinement and storage differences](../test_output/srcSEP/b11-development/weekly/refinement.json)

Both representation verdicts remain open. The four B8-dependent nightly
rows and the two powered weekly rows retain `SKIP`. The weekly cascade
row records the pending owner decision. The bounded development evidence
does not yet cover the full branch and orientation matrix, the fixed-total
spectral rearrangement, the additional Jokipii amplitude and edge
controls, or a frozen bias and modelling-error budget.

**B11 code review follow-up.** The source suite passed all seven checks,
including the new flux-onset convergence test. The wall-inclusive nodal
links recovered the signed onset in both representations at an observed
order near 2 and a finest relative error of `2.48e-5` or less. Bin 28's
fractional rate uses its seed energy in joules. The nightly suite passed
all 76 native cases and the layout audit, including both coupled and frozen
signs across both branches and both line orientations. The checks read
the inactive branch, compare absolute initial streaming with the full-shell
integral and its quadrature correction, and verify zero nominal Jokipii
regularizations. The four B8-dependent rows retain `SKIP`.
[Source results](../test_output/srcSEP/b11-review/source-final/run_all_test.json) ·
[Native results](../test_output/srcSEP/b11-review/smoke/results.json) ·
[Build identity](../test_output/srcSEP/b11-review/build-identity.txt)

The corrected weekly reference ran in 129 s. The 128-, 256- and
512-bin runs used identical pitch nodes at 250 m⁻³ through 2400 s.
For growth, the resolved 128-minus-512 feedback contrast was
`1.789e-5 J` and halving the common pitch spacing changed that
difference by `1.34e-8 J`. For damping the corresponding magnitudes
were `1.483e-5 J` and `9.18e-9 J`. Both coupled and frozen work and their
contrasts agreed with the archived B9 solutions within the numerical
comparison envelopes. Sparse BDF and explicit DOP853 agreed within
`9.5e-15 J` on the nightly nonlinear control. All 58 linked B9 cases
and 69 orchestrator self-tests also passed on the review changes.
[Weekly reference](../test_output/srcSEP/b11-review/refinement-final.json) ·
[Reference timing](../test_output/srcSEP/b11-review/reference-time.txt) ·
[B9 regression](../test_output/srcSEP/b11-review/b9-native-regression/results.json)

Reanalysis of the 48 archived native runs against the matched host-batch
reference gives Student statistics of 5.02 and 4.35 for the 60-representative
growth coupled and frozen arms. The Holm-adjusted probabilities over
the 12 arm means are 0.182 and 0.246. The conditional pooled `Var=A/N`
projection at 60 representatives takes about 2.49 h for one growth
preparation and 2.35 h for one damping preparation on eight slots, before
the additional campaign gates. The weekly deadline now starts before
build and retains a partial native report. The expired-budget control
wrote the incomplete report and returned ERROR without launching MPI.
[Sizing reanalysis](../test_output/srcSEP/b11-review/statistics-replay-final.json) ·
[Deadline control](../test_output/srcSEP/b11-review/expired-invocation/results.json)

The complete physical verdict still needs an approved powered design,
evolved spectral-power comparison, discriminating harmonic test, compiled
fault and sanitizer matrix, fixed-total spectral rearrangement, and the
remaining Jokipii and stochastic-null criteria.

**B12 planning, 2026-12-02.** Both native paired comparisons are pending.
The proposed first case uses B11's stationary proton shell. A6 targets a
moving Stage 12 tube, so the stationary four-spectrum path and slab seed
need their own admission. The two physical band edges fall inside legacy
bins 6 and 40. The plan proposes placing A's outer bin edges at those cuts
and conservatively accumulating both helicities into the legacy reporting
bins. The largest relative initial projection difference is about
`0.0999%` in bin 39. From onset the four-spectrum feedback contrast
is about 3.79 times the integrated contrast in the continuous equations.
At 2400 s the B11 fine-grid proxy gives a discrepancy of about `2e−3 J`
for integrated storage and `1.5–1.8e−5 J` for resolved storage. The plan
sizes early energy or work cuts separately from the feedback contrast.
The cited B11 inputs and onset moments are pinned in the
[B12 sizing receipt](validation/physics/b12_paired_sizing_receipt.json).
The proposed first scope scores
deterministic onset, mapping, ledger and bounded controls. Powered
paired feedback defaults to SKIP under the weekly two-hour limit.
Native scoring also needs approved ion and electron temperatures or a
qualified cold-plasma contract, quantitative wave-domain limits, and
the corresponding signed Track A and B11 verdicts. [B12 implementation plan](validation/physics/B12_PAIRED_MODEL_COMPARISON_PLAN.md)

**B12 development, 2026-12-03.** The source comparator conserves magnetic
joules while projecting the two helicities onto the clipped legacy grid.
It validates both wave owners' identities and reconstructs particle work
from momenta. The deterministic reference solves the three storage laws
on a common pitch mesh for growth and damping. The source pitch onset
orders are 1.997–2.001 and the largest independently reconstructed
ledger residual is below `7e−17 J`. The largest first-cut relative
deviation from the quadratic feedback coefficient is 0.3911%.
The strict and ASan/UBSan RC probes pass for both propagation branches,
the shared and outer edges, and the gap. The probes receive field-aligned
momentum. The native line-to-field conversion belongs to the linked test. The
compiled helicity-selection swap fails both branch assertions.
The nightly source target passed 11/11 in 214 s with GCC 9.4.0 for the
compiled checks. The nightly and weekly prerequisite reports enumerate
104 bounded and 16 powered native rows, all SKIP. There is no stationary four-spectrum
host exchange or slab seed admission, and the thermal/domain, native
deck and predecessor decisions are open.
The independent 2400 s reference passed in 118 s under Python 3.8.10
and SciPy 1.10.1. The A-minus-legacy feedback contrasts were
`−1.727e−5 / −1.424e−5 J` for resolved storage and
`−2.047e−3 / −1.912e−3 J` for integrated storage (growth / damping).
The largest relative legacy contrast difference against the archived
B11 reference was 0.0672%. These are predictions for deck review.
The B6–B11 source regression passed 46/46 and the orchestrator self-tests
passed 70/70 on the development tree based on `c18cb63`.
[Nightly source and prerequisite evidence](../test_output/srcSEP/b12-development/nightly-final/run_all_test.json) ·
[Weekly reference and prerequisite evidence](../test_output/srcSEP/b12-development/weekly-final/run_all_test.json) ·
[Predecessor source regression](../test_output/srcSEP/b12-development/predecessor-source/run_all_test.json) ·
[Test commands](test/README.md#b12-paired-turbulence-reference)

**B12 stationary slab demonstrator, 2026-12-10.** A and both B
representations ran on the same dilute, streaming 21 keV proton shell
in a 5 nT stationary plasma with injection off. Over 2,400 s A gained 29.952 mJ
magnetic, resolved B gained 27.718 mJ and integrated B gained 26.706 mJ.
Live-minus-frozen particle work was −7.131, −2.652 and −0.629 mJ.
The last joint refinement shifted the A−B feedback differences by
0.017 and 0.023 mJ. The standalone driver exercised the compiled collision
physics with a deterministic forward equation.
[Demonstrator and reproduction](validation/physics/B12_STATIONARY_SLAB_DEMONSTRATOR.md)

**B12 bounded implementation, 2026-12-10.** The candidate deck specifies
the 25 s × 96 shell schedule and separate two-step keyed null. Readiness
enforces exact receipt coverage and checks refusal evidence for live cases
in both representations. The independent warm-model phase speeds at the
upper occupied edge are 1.05695 and 0.94032 times the nondispersive Alfvén
speed. The seed passes the proposed dimensionless screen. Native
reachable-amplitude and stationary Track A admission remain open.

The keyed Track B frozen-null control passed all four storage/layout
cases on the archived B9 executable (SHA-256
`480b268baac888b1a657bc6956eacc826ad3040b116bd739bd84b32616f10d03`).
The fixed waves, carried depths and 5,248 events reproduced across rank
layouts and the held-wave reservoir balanced the independent particle work
of `+4.7393341e-5 J`. The conservative withdrawal sizing gives 5.02–5.27 J
against 1 J integrated and a worst resolved ratio of 19.8–22.6. A tighter
time-dependent or fixed-key calculation is needed for the live B shell.
Both one-rank frozen-growth timing pilots completed the admitted
25 s × 96 steps in about 265 s apiece and passed the independent cut
ledger. The B6–B11 source regression passed 71/71. The B12 source,
compiled strict/sanitized probes, weekly reference and readiness checks
passed 20/20. The 104 bounded and 16 powered paired records remain SKIP.
[B12 proposal and implementation record](validation/physics/B12_NATIVE_COMPARISON_PROPOSAL.md) ·
[Linked B controls](../test_output/srcSEP/b12-execution-20261210/linked-b-null/results.json) ·
[Reserve sizing](../test_output/srcSEP/b12-execution-20261210/frozen-shell-sizing/reserve-sizing-replay.json) ·
[Frozen timing pilots](../test_output/srcSEP/b12-execution-20261210/frozen-shell-sizing/sizing.json) ·
[B12 registered results](../test_output/srcSEP/b12-execution-20261210/registered-final/run_all_test.json) ·
[B6–B11 source results](../test_output/srcSEP/b12-execution-20261210/predecessor-source/run_all_test.json)

**B12 code review follow-up, 2026-12-03.** The compiled RC and B9
coefficient probes agree with the independent host-time formula within
`1.46e−13` relative on both pitch signs and branches. Both B9 storage
laws are tested with matched local helicity power. The compiled RC
cell-centred onset matches the independent discrete expectation.
Relative to the continuum it is low by 0.777%, 0.668%, 0.438% and 0.231%
at 50, 100, 200 and 400 requested cells. Even the finest deficit is
about 22 times the 0.0106% continuum onset difference. The linked onset
score needs an explicit Track A wall treatment and mesh budget.

The short-time intercept error plus fit spread is at most `4.94e−5`
against the `2e−4` quadrature gate. The resolved 2400 s paired gap changes
by `3.24e−7 J` for growth and `2.75e−7 J` for damping under common pitch
refinement, under 2% of either gap. On the finest common pitch mesh the
50 s resolved growth energy difference is about `−7.4e−8 J` even though
the onset rates alone give `+6.2e−8 J`. The plan uses full histories for
those margins.
The revised nightly target passed 15/15 in 314 s, including the strict
and ASan/UBSan probes and all four compiled mutants. The weekly reference
passed in 88 s. The RC and B9 regression suites passed 14/14 and the
orchestrator self-tests passed 70/70. Native readiness retained all
120 SKIP verdicts.
[Bounded source evidence](../test_output/srcSEP/b12-code-review/nightly/b12-paired-models/results.json) ·
[Compiled probes](../test_output/srcSEP/b12-code-review/nightly/b12-paired-models/rc/results.json) ·
[Weekly reference](../test_output/srcSEP/b12-code-review/weekly/b12-weekly-reference/results.json) ·
[RC and B9 regression](../test_output/srcSEP/b12-code-review/regression/run_all_test.json)

**Solar Orbiter model qualification, 2026-12-04 (development).**
The [extended Track A campaign](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/)
rechecked W1 attempt 2 and the fixed seed 20261129. Its eight-worker strict
and ASan/UBSan FWE22 CSVs both match the archived serial result byte for
byte, with maximum standardized error 1.45548. The two source builds and
replays took 47 min 8 s together. Each worker advances whole, independent
replicas, and the moment reduction retains its original order. The fresh
MPI-only build passed all 22 routine cases at each of one and two ranks.
[Source comparison](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/source-comparison.log)
· [One rank](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/routine-n1/results.json)
· [Two ranks](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/routine-n2/results.json)
The predecessor comparator reproduced FWE01–FWE16 in both native
layouts. The A4 mutation runner detected 12/12 planted defects,
including one caught by the kernel guard.
[Predecessor comparison](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/routine-predecessors.log)
· [Mutation detectors](../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/mutations.log)

The A5 independent reference suite passed 6/6. Its first orchestrated run
used the orchestration process's Python interpreter, which lacked NumPy
and mpmath. The runner now honors the scientific interpreter selected
by the A5 script. The independent F2 mesh comparison reproduced its
previous largest relative difference, 8.20 × 10⁻¹¹. The A6 material
provider passed 14/14 routine cases, 10/10 sanitizer cases and all 17
mutation-suite entries (baseline plus 16 planted faults). These are the
independent reference and provider gates. A5 engine chronology and the
A6 full native transaction still require separate evidence.
[A5 replay](../test_output/srcSEP/parallel-qualification-20261204/a5-python-fixed/run_all_test.json)
· [A6 routine](../test_output/srcSEP/parallel-qualification-20261204/a5-a6-predecessors/02-swcme-material-routine.log)
· [A6 controls](../test_output/srcSEP/parallel-qualification-20261204/a6-provider-controls/run_all_test.json)

For resolved Track B, a keyed two-event witness reproduced all four branch
sequences across 128 particle streams in strict and sanitized builds.
The live two-interval check detected a missing wave publication from the
ensuing hazard and the bin readback. The maximum error in the independently
integrated branch-work diagnostic was 6.43e−17 of its unsigned operands.
A compiled pitch first-exit test gave survival errors of 0.003543,
0.000875, 0.000222 and 0.000056 at 16–128 links. These checks exercise
the slab kernel. [Marked histories](../test_output/srcSEP/solar-orbiter-work-regression.4FdULA/srcsep-so-history.K230xG/strict.log)
· [First exit](../test_output/srcSEP/parallel-qualification-20261204/transaction-final/run_all_test.json)

The two-branch feedback pilot used a homogeneous 250 SEP/m³ slab with
0.75/0.25 J magnetic seeds, 72 quadrature strata and four independent
keys per arm and representative count. At 50 s host intervals through
100 s, 10/12 live trajectories overdrew a bin and all 12 frozen controls
completed. At 25 s, 8/12 live trajectories overdrew. At 12.5 s, 9/12
overdrew and one more returned a storage-precision refusal. The same
pilot keys were reused across host steps. These are three diagnoses of
the same preparations. For example, a 50 s candidate requested
−0.02269 J from a bin holding 0.01759 J. Refining the preparation to
288 strata at 50 s gave four overdraws with three representatives, and
four completions out of four each with 15 and 60 representatives.
No refused trajectory was replaced. Four completions give a one-sided
95% upper refusal bound of 52.7% for that group, so the required 1%
full-replica gate remains open. [50 s](../test_output/srcSEP/parallel-qualification-20261204/pilot-50s.json)
· [25 s](../test_output/srcSEP/parallel-qualification-20261204/pilot-25s.json)
· [12.5 s](../test_output/srcSEP/parallel-qualification-20261204/pilot-12p5s.json)
· [Refined strata](../test_output/srcSEP/parallel-qualification-20261204/pilot-refined-strata-50s.json)

With the same 288 strata, 60 representatives per stratum and fresh keys,
15 of 16 live replicas completed 100 s. All 16 frozen controls completed.
Across a separate 2,400 s pilot, all four live replicas reached a physical
bin overdraw, at 600, 600, 1,000 and 650 s. All four frozen controls
completed. The eight full-window attempts took 215 s on up to four serial
processes. Four refusals in four independent full-window replicas give a
one-sided exact 95% lower bound of 47.3% on the refusal probability
(`0.05^(1/4)`), above the required 1% ceiling. A
powered campaign using these settings would leave the surviving runs
selectively sampled.
[100 s precision pilot](../test_output/srcSEP/parallel-qualification-20261204/pilot-drift-precision.json)
· [2,400 s pilot and individual debit receipts](../test_output/srcSEP/parallel-qualification-20261204/pilot-2400s.json)
· [Kernel, observer, bin-payment and preparation regressions, 36/36](../test_output/srcSEP/parallel-qualification-20261204/slab-final-suite/run_all_test.json)

The frozen controls expose a separate finite-time accuracy issue. At 100 s
and 250 SEP/m³, the mean integrated generator predicts branch magnetic work
of +0.002336 and +0.0000295 J (descriptive standard errors 0.0000435 and
0.0000124 J). The independent two-frame continuum calculation gives about
+0.00101 and −0.000688 J. The coarse ensemble therefore misses the branch
work even with fixed wave reservoirs. The 2% shell-onset result below
applies only to the initial derivative. The source-kernel pilot and the
continuum calculation use prescribed homogeneous plasma and particle inputs.

At 1 SEP/m³, the independent 5,120² frozen-wave reference at 100 s gives
+4.025864 × 10⁻⁶ and −2.752801 × 10⁻⁶ J magnetic work and
−2.546127 × 10⁻⁶ J particle work. Across four mesh offsets the
predeclared empirical sensitivity estimates were 0.202%, 0.177% and
0.408%, respectively, within the 0.5% allocation for these three
moments. Its one-branch control agreed with the independent B11 result
within 0.0272%. A separate wall-aligned 5,230² calculation agreed in net
work within 0.022%. The linear density scaling to 250 SEP/m³ above applies
with the spectra held fixed. The finite-time live-wave and pitch
distribution comparisons remain open.
[Held-out grid](../test_output/srcSEP/parallel-qualification-20261204/100s-heldout-energy-mesh-study/summary.json)
· [Wall-aligned grids](../test_output/srcSEP/parallel-qualification-20261204/100s-aligned-energy-mesh-study/summary.json)
· [Reference regression](../test_output/srcSEP/parallel-qualification-20261204/continuum-post-refinement-final/run_all_test.json)

The independent live reference now evolves both **resolved spectra** by
paying their per-bin work between host intervals. On the 512² reference
grid at 250 SEP/m³, 100 s live-minus-frozen particle work is −5.813 μJ
with the actual 50 s batch policy. At 0.390625 s it is −11.559 μJ.
The last halving reproduces the predeclared finite-step prediction and
shows first-order time convergence. Extrapolated zero-step values differ
by 0.715% between two spatial grids, exceeding the 0.5% reference share.
The experimental live reference therefore resolves the sign and shows how
strongly this early contrast depends on the host step. Its spatial
uncertainty remains open. The one-populated-branch cross-check agreed
with independent B11 in the contrast to 0.93%.
[Reference implementation and registered checks](../test_output/srcSEP/parallel-qualification-20261204/joint-verdict-fixed/run_all_test.json)
· [Resolved per-bin and host-refinement receipt](../test_output/srcSEP/parallel-qualification-20261204/100s-resolved-live-reference/host-final.json)

A one-populated-branch control isolates one source of error in the
finite-time pilot. An isotropic shell in its own wave frame should deliver
zero mean magnetic work. At the pilot's 0.04 jump spacing, the exact
discrete evolution of the sparse 8-speed, 4-pitch-per-subinterval
preparation instead gives +0.001102 J by 100 s, consistent with the
compiled paths. Increasing the pitch quadrature order to 16 reduces that
spurious work to +0.00006794 J. This accounts for most of the forward
one-branch error in the coarse pilot. The source of the reverse-branch
residual with both branches populated remains under investigation.
[One-branch finite-time control](../test_output/srcSEP/parallel-qualification-20261204/single-branch-bias/exact.json)

Initializing each native pitch dual volume explicitly gives 0.00132783,
0.00133002 and 0.00133075 J over 100 s at jump spacings 0.04, 0.02 and
0.01. The finest result is 0.015% below the independent B11 reference.
The exact discrete isotropic equilibrium remained stationary to
1.34 × 10⁻¹⁵ J. In the two-branch frozen test, tightening jump spacing to
0.01 produced three unresolved event-time refusals and one ambiguous
boosted-edge refusal at the 50 s cut. No finite-time convergence rate
can be inferred from that run.
[One-branch regression](../test_output/srcSEP/solar-orbiter-single-branch.qrIDfg/srcsep-so-single-branch.G9KvUa/result.json)
· [Two-branch mesh sensitivity and refused paths](../test_output/srcSEP/parallel-qualification-20261204/frozen-mesh-final/)

Resolving the pitch knots of both frames in the initial integration gave a
further check at spacing 0.04. All 32 frozen paths completed. At 16 speed
nodes, the backward branch gave −0.0000089 J at 100 s (descriptive
SE 0.000026 J), against −0.0006882 J in the continuum. The shell
projection onto its reflecting walls also perturbs the initial parallel
momentum. Its two wall populations have opposite kinetic-energy shifts
of about 0.000226 J each, which nearly cancel in total energy.
Increasing integration order alone therefore gives insufficient evidence
for two-branch finite-time agreement.
[Two-frame shell and projection audit](../test_output/srcSEP/two-frame-knot-study.Ma3QrC/summary.json)

The controlled slab source kernel now admits two resolved, frozen-in-step
Alfvén branches. The independent continuum onset for a shell prepared with
pitch factor `1+0.2x`, density 1 m⁻³ and 0.75/0.25 J initial magnetic energy
is +4.12722 × 10⁻⁸ and −2.78242 × 10⁻⁸ J/s respectively. These values
describe an analytic fixture. Evaluating the discrete generator on a purely
interior shell overestimated their magnitudes by 50.2% and 37.2%. Initializing
the accessible reflecting half-cells gives +4.14081 × 10⁻⁸ and
−2.76795 × 10⁻⁸ J/s, relative errors 0.33% and 0.52%, at maximum pitch
spacing 0.01. The interior-only initialization remains a negative control.
Reversing the preparation and interchanging the initial energies exchanges
the two measured powers. For the mixed pitch distribution proportional to
`1+0.2x+0.3x²`, the branch errors are 0.42% and 0.47%. All three
preparations pass the controlled 2% initial-power check.
At the same 0.01 pitch spacing with 1,024 speed nodes the original
two-branch errors are 0.087% and 0.486%. The intermediate 32/64/128
results vary nonmonotonically. A fine speed node can have an exponentially
small positive probability below the range of the particle count type.
The refined probe evaluates the conditional generator at each speed
then integrates the powers with arbitrary-exponent weights. Its 32-node
result reproduces the direct positive-count calculation within 10⁻¹²
relative on both branches.
The [reference and compiled tests](test/README.md#solar-orbiter-qualification)
cover frame-dependent rates, signed bin work, chronology, rollback,
detector folding and decision arithmetic. No complete coupled simulation
or native two-branch qualification is recorded. A4 extended evidence, A5
closure and the A6 host transaction remain open. B still needs finite-time
joint-reference qualification, owner/migration and restart evidence before
native event admission. The reviewed event screen has 35 verified parents.
PAS ground-mode moments and MAG ramp/source means still require authoritative
dispositions. Both model–observation families remain SKIP.

The four registered source groups give 23 distinct PASS results. These
include the eight B9 planted defects, a two-branch compiled onset check,
and a masked transverse MAG spectrum. Independent B6–B12 source suites
also passed. Tests of simultaneous intervals recover the known critical
values for 41 independent Gaussian errors and perfectly shared errors,
using disjoint calibration and coverage samples. Event-level joint
coverage still requires qualified instrument uncertainties and a physical
model for the common inputs.

Track A's wave-transport and resonant-collision source suites passed 8/8
and 6/6. All 22 routine finite-wave cases (FWE01–FWE21 and FWE23) passed
in each of the strict and sanitized builds. The
[campaign summary](../test_output/srcSEP/solar-orbiter-qualification-20261204/qualification-summary.json)
records each completed routine finite-wave build separately and links the
evidence by digest. Extended FWE22 is outside this run.

In the slab domain pilot, all six parallel warm-Maxwellian frequency roots
resolved. At the upper edge (k d_i = 0.08322), the right/left phase speeds
are 1.05695 and 0.94032 times the ion Alfvén speed. The four signed coherent
orbit pilots resolved 22 of 72 numerical responses across two amplitudes,
three wavenumbers and three durations. The other 50 remain numerically
unresolved. Neither these probes nor the small k d_i ceiling establish an
error bound on the spacecraft observables. Campaign reports are under
`test_output/srcSEP/solar-orbiter-qualification-20261204/`.

**Observational case design, 2026-12-03.** The 31 August 2022 Solar Orbiter
foreshock proposal specifies a common moving source, ambient and frozen controls,
and joint particle and wave scores for the four-spectrum and legacy resolved
models. The local data package has 30 calibrated science CDFs, 12 flown kernel
inputs, two later static EPD geometry corrections, four exact EPD calibration parents and seven supporting references
with checked SHA-256 digests. The ecliptic EPT/HET response parent remains
unavailable from the public instrument endpoint. The exploratory
inner-upstream MAG median lies 51.5° from the nominal Parker direction. Only
26,772 of 57,601 native high-rate records in that block are flagged good or
excellent. The full-window strict Parker case remains unadmitted and coupled
native scoring remains pending. [Proposal and data provenance](validation/physics/SOLAR_ORBITER_20220831_PARKER_FORESHOCK_PLAN.md)

**Solar Orbiter proposal review, 2026-12-03.** The design selects a measured
non-Parker single tube and a future separate strict Parker event. The
catalogued final 30-minute wave foreshock contains 14,400 finite normal-mode
MAG vectors (14,399 flag 2) and 115,201 finite 64 Hz burst vectors (all flag 2
with unremoved spacecraft interference). The same flag covers the complete
shock ramp and downstream source-fit interval. The shock fit, HT source and
dependent particle score await independently bounded field-vector offsets and
qualified plasma moments. The coupled **event admission is SKIP**. Both PAS
products have zero guide-admitted records in the ambient, jump and source
windows. Six Normal groups intersect the day. At 19:59 UTC the temperature
is 29.54% lower than the pooled Ground flanks, with a 1,256 s preceding gap.
RPW electron density awaits a product-specific saturation ruling. L2 mask
30 occurs in 701/720 ambient records and every outer, inner, jump and source
record. L3 flags no bad density estimates among the nonfill records in these
windows. The EAS products give no grade definition for flag 1.
ESA FK V09 resolves the SIS mount directions (A/B 30°/160° from the Sun),
and EPD IK V03 corrects EPT North/South. All six corrected SIS/EPT mounts
agree with the signed L2 XYZ directions within 0.000022° against a 1° gate.
The product RTN replay on 90 outer and 54 inner good MAG minutes agrees with
SPICE within 0.000362° per view and epoch.
The proposed particle comparison uses outward-view intensity, its inner/outer
contrast and the 0.267/1.03 MeV spectral shape. Its source-history sensitivity
must be measured. Four sampled PAS dates reproduce dominant Ground labels in
V02/V03 moments. STEREO-A on 10 November 2012 is the first backup to screen.
The event design schedules two-branch qualification and calls for scientific
thresholds to be agreed before the precision pilot. Angular spreading requires
separate evidence that the responses distinguish it. The nominal inner
frequency envelope is 0.00285–0.0796 Hz. Its 1.03 MeV inward-branch marker
has 8.19 cycles in the longest good segment and is unresolved. The proposed
upper sideband is outside the admitted native wave support. Its external
ambient continuum requires independent slope and suprathermal-ion controls.
The updated receipt and its predecessor are preserved in the event package.
[Revised proposal](validation/physics/SOLAR_ORBITER_20220831_PARKER_FORESHOCK_PLAN.md) ·
[Reproducible screening](validation/physics/screen_solar_orbiter_20220831.py)

Phases A1 (FWE01–FWE03) and A2 (FWE04–FWE09) passed their source and
linked gates. The user approved
the RC/FCT-derived controlled proton fixture for the one-bin reference.
The frozen pre-run contract records the
FWE01 harmonic-tail error bound and the independent A2.6 discrete scale
and Green-function convergence bounds. The plan now applies the particle
weight once in the A2 represented-energy increment. The one-bin candidate
stages transfers, clock and RNG in a private proposal. See the
[SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md](validation/physics/SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md).
Its audit found that the nightly `run-tests` step, which runs CV10–CV12 and
IV06 with every other linked test, stopped after 0 s from 2026-11-24 on: the
catalog parser rejected the descriptor ID `CME` (2a28f9b), which has no
digit. The descriptor is now `CME01`; `--test CME` and `--test
cme-shock-evolution` still select it.

### Finite-wave-energy verification and scalar IV06 disposition

Worktree based on `8f0b0344ddcb062d0c20d29b4a8aab8a71a4e188`. The source
FWE01–FWE03 gate passed **3/3** in each of the strict C++11 and ASan/UBSan
builds using `SRCSEP_REPORT_DIR=/tmp/srcsep-fwe-gate make -C srcSEP
test-finite-wave-energy-unit`. Evidence is under
`/tmp/srcsep-fwe-gate/srcsep-fwe.lO1lqp/`. An initial strict run identified a
reversed expected mark in the independent clock probe. The failed report
is in `srcsep-fwe.b76VYS/strict/` under the same root. Corrected probe
results retain the frozen acceptance criteria.

- FWE01 observed exit-time orders are `0.990521695534` and
  `0.995281537627`. The finest absolute error is `0.001460075502 s`.
  The coarsest hit fraction and exit-time mean differ from the discrete
  references by `0.244` and `0.812` standard errors, respectively.
- FWE02 returns wrong-drift hit probabilities `0.226404864250`,
  `0.203396303864`, `0.184624105461` and an exactly closed fixture ledger.
- FWE03 gives `P_r=0.292785493578126589` and
  `T=1745.403390544174 s`. The two independent quadratures agree and the
  depletion endpoint integrand approaches its finite limit
  `6998.408470548036 s`. The fixture is controlled and uses no external data.

The linked build used the maintained
`./Config.pl -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on`
profile and `make -j20 amps` in a clean export with the worktree sources
and local SWMF build dependencies. GCC is 9.4.0 and Open MPI is 4.0.3.
`OMP_NUM_THREADS=1 mpiexec -n 1 ./amps --test-group FWE` and the same
command on two ranks each passed **3/3**, with byte-identical CSV artifacts
across both layouts and ranks. The evidence root
`/tmp/sep-fwe-native.AQ8R3k/` contains the exact source and executable
hashes, compiler/runtime configuration, build logs, and `a1-n{1,2}.json`
and JUnit reports. The A1 executable SHA-256 is
`dbe3cf1a1ba19a03a1d4a9f5f61806a2fd30598ec23177d34530f74e158b1a1b`.
The linked catalog matched the 225-entry Routine manifest. Both
`python3 -B srcSEP/test/test_routine_wiring.py` (**10/10**) and
`python3 -B srcSEP/test/test_routine_fixtures.py` (**13/13**) passed.
The independent RC01–RC06, FCT01–FCT09 and RWN01–RWN02 cases all passed
with `make -C srcSEP -j3 test-resonant-collision-unit
test-frozen-collision-transaction-unit test-real-wave-normalization-unit`.
The bounded orchestrator step `finite-wave-energy` reported **3/3**.
A1 qualifies the stopped harness and references.

B4 classifies scalar IV06 as Extended in the native and Python registries.
Explicit and aggregate runs retain the diagnostic label and the actual
software test outcome. The separate IV06 physics requirement remains
incomplete. Linked explicit IV06 passed **1/1** with
`/usr/bin/python3 -B srcSEP/test/run_tests.py --amps
/tmp/sep-fwe-native.AQ8R3k/amps-a1-first-export --validation-case IV06 --plot
none --output-dir /tmp/sep-fwe-native.AQ8R3k/iv06-explicit`. That binary has
SHA-256 `3c2e3aa698b957608d5171186ced77ff90f5ae6a26b3d0a7a94da63249fb0a28`.
The preceding sandboxed attempt recorded an Open MPI control-socket error
in `iv06-explicit-preflight/`. The linked result after MPI access was
granted is labelled `legacy-software-regression`. The Python runner and
nightly orchestrator passed **29/29** and **52/52** tests with
`/usr/bin/python3 -B srcSEP/test/test_python_test_runner.py` and
`python3 -B tools/test_sep_test_orchestrator.py`. The legacy model remains
the comparator for a separate paired case. A bare linked `--test IV06`
without a prepared input returns its labelled diagnostic SKIP at
`/tmp/sep-fwe-native.AQ8R3k/iv06-no-input.json`.

**A2 one-bin kernel.** The complete FWE01–FWE09 suite passed **9/9** in
each of the strict and ASan/UBSan modes, and **9/9** in each linked one-
and two-rank layout. There were zero final FAIL, SKIP or ERROR results in
these FWE runs. The source command was
`SRCSEP_REPORT_DIR=/tmp/srcsep-fwe-gate-a2 make -C srcSEP
test-finite-wave-energy-unit`, with reports in `srcsep-fwe.qWZsRL/`.
The first strict A2 report is retained in `srcsep-fwe.kkaQZl/jump-strict/`.
Its FWE08 count assertion expected 18 checks while all 20 named checks
executed with the correct outcome. The final assertion counts the 20
declared checks.

The A2 linked executable was rebuilt with the A1 profile and
`make -j20 amps`. SHA-256
`4d38608d434419a7971bf3b4a24a1e853d8dd797b3d07afd875c92d47f91fc21`.
The same `OMP_NUM_THREADS=1 mpiexec -n {1,2} ./amps --test-group FWE`
procedure produced `a2-n{1,2}.json`, JUnit, and rank-private CSVs in
`/tmp/sep-fwe-native.AQ8R3k/`. All 10 CSVs were byte-identical across
the rank layouts and ranks. The 231-entry Routine manifest matches the
linked catalog with digest
`da527d077028764bd8e31051eddcf907d42be55d417f809043a0fef24b0a7639`.
Both routine Python suites passed again, 10/10 and 13/13. The command
`python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build
--only finite-wave-energy --output-dir /tmp/sep-fwe-native.AQ8R3k/fwe-orchestrator`
reported 9/9. The 23 legacy turbulence core descriptors and their CLI and
source contract checks passed with `make -C srcSEP test-turbulence-core-unit`.

- FWE04 audited 65,536 events with both propagation branches and two
  particle weights. Maximum actual energy and canonical pseudomomentum
  residuals used 3.96% and 4.41% of their independent roundoff bounds.
  The double-weighted debit failed the energy check.
- FWE05 hit-probability orders were 1.98512 and 1.99630, with finest
  absolute error `1.56944e-7`. FWE06 exit-time orders were 0.98474 and
  0.99246, with finest absolute error `13.59810 s`. Coarsest Monte Carlo
  differences were 0.800 and 1.282 standard errors. The independent
  pre-run analysis is retained in `derive-a2-bounds.py` and
  `a2-prerun-predictions.txt` in the evidence root.
- FWE07 rejected the wrong drift on each mesh despite closing the energy
  ledger. FWE08 passed all 20 named boundary and typed-failure checks,
  including 23 exactly depleted accepted proposals. FWE09 reproduced
  1,624 events through 4,872 cut/restore operations with zero differences.

A2 qualifies the private one-bin collision approximation in its controlled
domain on the declared fixture. The production preflight still rejects
dependent scattering and local wave evolution. Spectral interfaces,
shared-bin coupling and weight convergence, material/WKB chronology, native
publication, and the paired legacy model comparison remain separate gates.

#### Independent A1 audit

FWE01–FWE03 each passed again under strict C++11, ASan/UBSan, and the
source-matched linked executable on one and two MPI ranks. All four CSVs
were byte-identical across the two layouts and MPI ranks. Independent
70-digit harmonic and odd-harmonic sums reproduced the three normal-form and
wrong-drift cases. An integrating-factor solution of the backward one-bin
equation `((J d) T')' = -J/W` reproduced
`P_r = 0.2927854935781265888408` and `T = 1745.40339054417363888 s`.
The strict and sanitizer build logs, linked results, independent oracle, and
probes are under `/tmp/sep-a1-audit.bGmYmN/`. The linked command selected
`--test FWE01 --test FWE02 --test FWE03` with `OMP_NUM_THREADS=1`;
`python3 -B srcSEP/test/test_routine_wiring.py` passed 10/10.

- The declared A1 fixtures remain within the resolved domain of the stopped
  sampler. A separate three-node probe exposed generic clock resolution
  limits. A positive mark probability of approximately `8.67e-19` is below
  the smallest keyed uniform draw, and a positive integrated hazard of
  approximately `1.58e-30` leaves a unit residual unchanged. Both attempts
  returned success in the audited revision.
- Both FWE03 quadratures share an integrand. An isolated mutation that
  doubled the affine wave constraint halved both exit-time results to
  approximately `872.7017 s` while FWE03 still reported PASS. The independent
  integrating-factor calculation confirms the current unmodified result.
  This exposed a coverage gap for a common normalization error.
- The routine manifest still includes CV10–CV12. The legacy turbulence
  core and its CLI/source checks passed again with
  `make -C srcSEP test-turbulence-core-unit` (23/23 descriptors).
  Scalar IV06 remains Extended. The paired legacy/four-spectrum comparison
  is still tracked in validation plan section 6.4.

#### A1 and A2 review fixes

The FWE01 sampler rejects either positive mark outside the keyed uniform
grid and a positive cut that leaves the residual hazard unchanged. Rejection
preserves state and RNG. The original sampler admitted all three controls.
FWE02 now reconstructs `b(0) = 2 b(h) - b(2 h)` from the first two interior
rate pairs. It recovers `1 J/s` on each mesh. Both FWE03 Green quadratures
agree within `2e-19` relative with the separately integrated backward ODE
value `1745.40339054417363888 s`. Doubling the affine constraint in the
reference makes both ODE comparisons fail at `0.5` relative error.

FWE04 exercises the staging audit with doubled stored and wire debits.
FWE06 compares absolute plasma-time rates on each of the three meshes.
The largest relative error is `4.58e-16` against `128` binary64 epsilons.
FWE08 passes 28 boundary and failure checks, including six unequal-stencil
cases across both branches and both finite empty-bin pauses. The largest
unequal-stencil moment residual is `5.26e-6` of its roundoff bound. FWE09
replays 1,624 events across 4,872 cuts with zero path differences and records
clock-invariant violations as FAIL. The review's original strict metrics
match numerically except for the expanded FWE08 check count and the replaced
FWE02 drift metrics.

The unmutated review control passed all six A2 cases. Each of its 11
mutations exited 1 with at least one FAIL and zero ERRORs. FWE08 detected
the swapped unequal stencil (M3) and the finite-pause random draw (M11).
FWE06 detected the common `Gamma` time factor (M8). FWE09 reported FAIL for
the halved deadline (M4) and re-anchoring at cuts (M5). The reviewed seed
and all previously frozen tolerances were retained.

FWE01–FWE09 passed **9/9** in strict C++11, **9/9** with ASan/UBSan, and
**9/9** in each of the one-rank and two-rank native campaigns. All ten
native CSV tables were byte-identical across the layouts and ranks. The
orchestrator step passed **9/9**. RC, FCT and legacy turbulence source gates
passed **6/6**, **9/9**, and **23/23**. Routine wiring, fixture protocol,
and orchestrator unit tests passed **10/10**, **13/13**, and **52/52**.
The documentation check detected pre-existing Python bytecode in the working
tree. In a clean source export the documentation, warning, and sanitizer
checks passed. Its optional static analyzer was skipped under GCC 9.4.

The native catalog matches all 231 routine IDs, including CV10–CV12.
Each of those three software regressions passed in the linked validation-case
workflow. The explicit scalar IV06 diagnostic passed with its retirement
label and remains Extended. Both legacy local-evolution selections exited
through the production closure preflight. The original dated decisions
are recorded separately from the subsequent direction to keep both models.
The paired comparison and production qualification remain open.

Evidence is under `/tmp/sep-fwe-review-fixes.XqNAHT/`. The isolated build
uses AMPS `352d9f0c6f9d1572d6982f5cc636adfe8309398a` plus the FWE changes,
GCC 9.4, Open MPI 4.0.3, and one OpenMP thread per rank. The compiled source
copies match the working source. `source-and-exe-sha256.txt` records the
source and executable hashes. No observational data are required for these
controlled tests. Commands from the repository root, with the native
configuration and MPI commands run in the isolated `AMPS` export:

```sh
campaign=/tmp/sep-fwe-review-fixes.XqNAHT
SRCSEP_REPORT_DIR="$campaign/source" make -C srcSEP test-finite-wave-energy-unit
make -C srcSEP test-resonant-collision-unit test-frozen-collision-transaction-unit test-turbulence-core-unit
/usr/bin/python3 -B srcSEP/validation/physics/recompute_fwe03_exit_time.py
python3 -B "$campaign/review-mutation/mutate.py"
python3 -B srcSEP/test/test_routine_wiring.py
python3 -B srcSEP/test/test_routine_fixtures.py
python3 -B tools/test_sep_test_orchestrator.py
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only finite-wave-energy --output-dir "$campaign/orchestrator"
make -C "$campaign/clean-doc/srcSEP" test-documentation-unit
OMP_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/run_tests.py --amps "$campaign/AMPS/amps" \
  --validation-case CV10 --validation-case CV11 --validation-case CV12 \
  --validation-case IV06 --plot none --output-dir "$campaign/legacy"
(cd "$campaign/AMPS" &&
  ./Config.pl -install -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on &&
  make -j20 amps)
cd "$campaign/AMPS"
export OMP_NUM_THREADS=1
for n in 1 2; do
  mpiexec -n "$n" ./amps --test-group FWE --test-output "$campaign/native-n$n" \
    --test-json "$campaign/native-n$n.json" --test-junit "$campaign/native-n$n.xml"
done
mpiexec -n 1 ./amps --list-tests
timeout 20 mpiexec -n 1 ./amps --turbulence-source self-consistent-integrated --coupling off
timeout 20 mpiexec -n 1 ./amps --turbulence-source self-consistent-spectral --coupling off
```

#### A3 signed sharp interfaces

A3 adds private events for one orbit on one branch and helicity. Populated
interfaces enforce continuity of `D dP/dzeta` for either pitch sign. A
represented jump exchanges energy with its traversed bin only. Empty bands
and the finite resonance gap reflect the trajectory. Shared-bin evolution,
material coupling, and native publication remain A4–A6.

The A2-only helper refactor passed the strict and ASan/UBSan source gates.
FWE01–FWE09 match the clean `095c2e2` baseline in seeds, metrics, and CSV
bytes. The independently generated A3.7 fixture header reproduces byte for
byte from the approved binary64 orbit and 70-digit backward ODE and discrete
solves. Its SHA-256 is
`b7ed00ad143a3dac42e59d58c68b2734c86040c67b655b2deacb46cae2e3db2a`.
The pre-run D3 decision fixes 16,384 F1 paths in each stochastic convergence
case because the larger ensemble would add about 180 seconds of sanitized
A2-equivalent staging before variable-bin overhead. The six-standard-error
criterion and every deterministic bound remain as declared.

Source-only FWE10 passed strict C++11 and ASan/UBSan without RC or the
kernel linked. The CSV is byte-identical across those builds. An unsigned
scale control trips the negative-pitch scale quadrature check while the
mirror probability still agrees. The F6 and F7 absolute exit times are
`160.638072700357 s` and `461.016593533455 s` respectively. The tiny positive
landing smoke test retained the nonzero bin and returned `Unresolved` at
the next rate preparation.

The controlled A3 exit gate passed. FWE01–FWE16 passed 16/16 each in strict
C++11, under ASan/UBSan, and in linked one- and two-rank AMPS runs. FWE01–FWE09
match the clean A1/A2 baseline in seeds, metrics, and CSV bytes in each
layout. All 17 native CSV files were byte-identical across ranks and layouts.
The F1 kernel sampling in
FWE11 and FWE12 completed 5,599,554 events per callback. The hit fraction
was `1.35960` standard errors from the discrete prediction and the mean time
was `0.02405` standard errors away. FWE14 accepted all 65,536 proposed
events. FWE15 reached the sole stop on every one of its 4,096 paths per
reflecting fixture. FWE16 compared 41,392 events across 124,176 cuts with
zero replay differences. All 11 planted defects produced `FAIL` with no
`ERROR`. The unmutated controls passed. RC, FCT, and legacy turbulence
source gates passed 6/6, 9/9, and 23/23. Routine wiring, fixture protocol,
and orchestrator unit checks passed 10/10, 13/13, and 52/52.

The linked test catalog matched 238 routine IDs. The first linked run had
a stale FWE15 object because the refreshed source retained its older
timestamp. Its report was retained. The regenerated application's changed
translation unit was recompiled before the final relink. The documentation
gate passed in the isolated export. Its optional static analyzer was
skipped under GCC 9.4.

Campaign evidence is under `/tmp/sep-a3-implementation.PpJdON/`. The source
base is `095c2e2` plus the A3 changes. The native fixture is configured
with OpenMP enabled and uses one OpenMP thread per MPI rank. No external
observational data enter the controlled gate. Commands from the AMPS root
and its isolated native export are recorded below. `phase-gate.log` records
the predecessor and MPI comparisons. `a3-native-final-sha256.txt` pins the
source inputs and the built executable with SHA-256
`369bfb6ba2d9fca1808efddd56bee40c7c3df9edfff48366029cc49d565366a0`.

```sh
campaign=/tmp/sep-a3-implementation.PpJdON
SRCSEP_REPORT_DIR="$campaign/baseline/results" make -C "$campaign/baseline/srcSEP" test-finite-wave-energy-unit
SRCSEP_REPORT_DIR="$campaign/refactor/results" make -C "$campaign/refactor/srcSEP" test-finite-wave-energy-unit
python3 -B srcSEP/test/compare_fwe_predecessors.py "$campaign/baseline/results" "$campaign/refactor/results"
/usr/bin/python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only finite-wave-energy --output-dir "$campaign/orchestrator"
python3 -B srcSEP/test/run_fwe_a3_mutations.py "$campaign/mutations-final" --jobs 6
make -C srcSEP test-resonant-collision-unit test-frozen-collision-transaction-unit test-turbulence-core-unit
python3 -B srcSEP/test/test_routine_wiring.py
python3 -B srcSEP/test/test_routine_fixtures.py
python3 -B tools/test_sep_test_orchestrator.py
make -C "$campaign/AMPS/srcSEP" test-documentation-unit
(cd "$campaign/AMPS" &&
  ./Config.pl -install -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on &&
  make -j20 amps)
for n in 1 2; do
  (cd "$campaign/mpi-work-n$n" &&
    OMP_NUM_THREADS=1 mpiexec -n "$n" "$campaign/AMPS/amps" --test-group FWE \
    --test-output "$campaign/final-native-n$n" --test-json "$campaign/final-native-n$n.json" \
    --test-junit "$campaign/final-native-n$n.xml")
done
python3 -B "$campaign/verify-results.py" "$campaign"
```

##### A3 review follow-up

FWE11 now evaluates the fixed-wave stopped probability directly from RC's
left and right rates. FWE14 retains the C6 staging guard check and adds
direct partition-audit checks on a valid staged event and copies with a
wrong bin label or stored debit. The freeze script independently checks
both targets at 93 FWE14 source stencils. Regeneration reproduces the
existing frozen header byte for byte.

FWE15 now checks atomic rejection at the stiff interface with zero or one
halving, and the unequal targets at pitch `7/8` and `63/64` with two
halvings. It verifies the sole-stop probability by reverse reachability on
the candidate rate graph, with the existing `1e-12` bound on the numerical
solve. FWE16 classifies fixture setup exceptions as `ERROR` and path
invariant violations as `FAIL`. The A3.9 runner requires each planted
defect to fail its named assertion or reach its named kernel guard.

The strict mutation campaign detected 12 of 12 defects, with nine named
test assertions and three kernel guards. Disabling edge halving trips
`edge_halving_two_pass`. With the unmodified kernel, the two halved rates
agree with the independent edge formula to `2.93e-16` relative error, and
the test-only redirected debit preserves the total magnetic change
exactly. Separate controls that corrupt one RC rate, invalidate FWE16
fixture setup, or violate replay produce `FAIL`, `ERROR`, and `FAIL`
respectively.

FWE15 profiling kept 4,096 paths per fixture and reproduced the original
strict boundary CSV byte for byte. F3 contributed 16,887,504 of 19,213,996
events. A separate 32-path F3 Callgrind profile attributed 87.2% of
instructions to multi-bin preparation, including 37.9% to target staging.
Profile evidence is under `/tmp/sep-a3-f9.1msvTC/`. The collision kernel,
test sample sizes, and acceptance thresholds retain their existing values.

The review campaign is under `/tmp/sep-a3-review-implementation.XsTICr/`.
It uses GCC 9.4, Open MPI 4.0.3, and the same configured reduced-front SEP
application with one OpenMP thread per rank. The compiled native
validation source matches the checkout source byte for byte. The native
executable SHA-256 is
`ea7c20e892077b3f37866b5d94dc8931d3b70093063e2d6c14c8e05af9c6e039`.
The orchestrated strict C++11 and ASan/UBSan runs and the linked one- and
two-rank runs each passed all 16 callbacks. FWE01–FWE09 match the original
clean `095c2e2` baseline in seeds, metrics, and CSV bytes in all four modes.
All 17 native CSVs match byte for byte across layouts and ranks. The
follow-up preserves A3 closure on the tested worktree. RC, FCT, and legacy
turbulence source checks passed 6/6, 9/9, and 23/23. The routine wiring,
fixture, and orchestrator tests passed 10/10, 13/13, and 52/52. The
documentation gate passed its required checks. The optional `-fanalyzer`
check was skipped because GCC 9.4 does not provide it. The final comparison
is recorded in `phase-gate.log`.

```sh
campaign=/tmp/sep-a3-review-implementation.XsTICr
/usr/bin/python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only finite-wave-energy --output-dir "$campaign/orchestrator"
python3 -B srcSEP/test/run_fwe_a3_mutations.py "$campaign/mutations-final" --jobs 6
python3 -B "$campaign/check-review-controls.py" "$campaign"
make -C srcSEP test-resonant-collision-unit test-frozen-collision-transaction-unit test-turbulence-core-unit
python3 -B srcSEP/test/test_routine_wiring.py
python3 -B srcSEP/test/test_routine_fixtures.py
python3 -B tools/test_sep_test_orchestrator.py
make -C "$campaign/AMPS/srcSEP" test-documentation-unit
(cd "$campaign/AMPS" &&
  ./Config.pl -install -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on &&
  make -j16 amps)
for n in 1 2; do
  (cd "$campaign/mpi-work-n$n" &&
    mpiexec -n "$n" --output-filename "$campaign/mpi-stdout-n$n" \
    /usr/bin/env OMP_NUM_THREADS=1 "$campaign/AMPS/amps" --test-group FWE \
    --test-output "$campaign/native-n$n" --test-json "$campaign/native-n$n.json" \
    --test-junit "$campaign/native-n$n.xml")
done
python3 -B "$campaign/verify-results.py" "$campaign"
```

##### Phase A4 shared-cell implementation

The controlled Phase A4 gate remains open. The source and linked registries use
FWE17–FWE21 and FWE23 for routine shared-cell cases. FWE22 is a separate
Extended case. The clean A3 predecessor campaign is archived under
`test_output/srcSEP/phase-a4.xNP5R4/baseline/`. This campaign uses source
revision `41abac046188d2dcf7fdc753434ac621989e431d`, one OpenMP thread per rank,
and a reduced-front AMPS build with `-openmp=on -spice-path=nospice`.
FWE01–FWE16 passed 16/16 in strict C++11, under ASan/UBSan, and in native
one- and two-rank runs. The final evidence manifest is
`baseline/qualified-evidence.sha256`.

The W1 reference calibration found rising scaled survivor remainders where
the plan requires a non-increasing sequence from `N = 6` to `N = 8`.
The first-checkpoint `N^4 |R_m|` values are 0.00154118, 0.00157737,
and 0.00160554. The second-checkpoint `N^3 |R_v|` values are 13.03757,
13.20890, and 13.48704. Carrying the expansion one order further still
fails the scaled-remainder trend. The independent mean and Lyapunov
equations agree with the leading cumulant coefficients to `1.21e-13`.
The exact-law and expansion evidence is in `w1-reference/`, with
`calibration.json`, `diagnostic.json` and `sha256.txt`.
The global variance allowance gives 0.03585369 at `N=32, t1`, above the
planning one-third-margin limit of 0.03241576. The actual target-size
reference standard error remains unevaluated.

The rejected calibration stops qualification before target-size reference
generation or FWE22 engine scoring. The Extended source target reports
FWE22 FAIL in strict and ASan/UBSan modes with `engine_sample=not_run`.
Its evidence is in `extended-rejection-retry/`. Independent G1–G3
tables regenerate byte for byte, and the shared-budget midpoint and
depletion placement checks pass in isolated kernel probes. The strict
and sanitizer probes each checked all 61,440 shared-budget lattice
proposals. The FWE01–FWE16 candidate source evidence matches the clean
baseline in strict and ASan/UBSan seeds, metric lexemes and CSV bytes.
The combined routine source run reports 32 predecessor passes and 12
prerequisite errors across its two compiler modes. The guarded linked
runs on one and two MPI ranks each report 16 predecessor passes,
six A4 prerequisite errors, and the FWE22 reference failure. The native
predecessor metrics and CSVs also match the clean baseline on each rank.
Evidence is in `final-source-verification.txt` and
`final-native-verification.txt` under the campaign directory. The latest
linked executable SHA-256 is
`d03afd01b7c2483d2a27d753fa382fd263eaf05749c51021609e7317b9e02476`.
The linked catalog matches all 244 routine IDs. FWE22 and the legacy IV06
diagnostic are Extended. All twelve A4.10 source variants passed strict
syntax checks. Their mutation detection runs remain unscored.
RC, frozen collision transactions, and legacy turbulence passed 6/6,
9/9, and 23/23 source callbacks, respectively.
The routine fixture, wiring, orchestrator, and A4 comparison self-tests
passed 13/13, 10/10, 54/54, and 8/8. The documentation gate passed in the
isolated export. The working checkout's DOC03 check found existing Python
bytecode caches under the 2013 event and Stage 13 studies.

```sh
campaign=test_output/srcSEP/phase-a4.xNP5R4
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build \
  --only finite-wave-energy --output-dir "$campaign/routine-gate"
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build \
  --only finite-wave-energy-extended --output-dir "$campaign/extended-rejection-retry"
make -C srcSEP test-resonant-collision-unit test-frozen-collision-transaction-unit test-turbulence-core-unit
python3 -B srcSEP/test/test_fwe_a4_predecessors.py
python3 -B srcSEP/test/test_routine_fixtures.py
python3 -B srcSEP/test/test_routine_wiring.py
python3 -B tools/test_sep_test_orchestrator.py
```

For the linked rejection runs, configure a clean overlay of the modified
sources with `./Config.pl -install -application=test/sep_reduced_front__field_line
-spice-path=nospice -openmp=on` and run `make -j12 amps`. In a fresh
working directory per MPI layout, run
`OMP_NUM_THREADS=1 mpiexec -n N /path/to/amps --test-group FWE
--test-output PATH --test-json PATH.json --test-junit PATH.xml` with
`N=1` and `N=2`. These combined guard checks include Extended FWE22.
The commands for eligible routine and Extended scoring are in the
[test guide](test/README.md#phase-a4-shared-cells).

[Plan and acceptance rules](validation/physics/A4_SHARED_WAVES_PLAN.md)

##### Phase A4 code-review fixes

- A rejected draining trial no longer labels an accepted shorter step as
  depletion. The near-alignment fixture at `zeta = -0.99` retains
  `9.56358e-11 J` after halving. The authoritative audit rejects a forged
  zero budget using the maximum work across half an adjacent binary64
  pitch interval. A stop beyond the current resonant component leaves a
  reflecting boundary, and the branch still rejects a declared stop crossing.
- FWE17 reconstructs energy, parallel momentum and both magnetic
  representations from stored before/after states. It uses independent
  operand tolerances and the specified 64 binary64 unit roundoffs for jump
  moments. FWE20 requires K4 to disagree with the independent rates while
  passing the ledger. It counts actual branch preparations to detect
  a duplicate re-rating. FWE23 checks initialization rollback into a
  populated cell. FWE21 checks the fixed-order long-double sum used by the
  F-ulp clock fixture.
- The mutation runner changes the relevant engine statements for K1–K7.
  The signed-invariant mutation changes the published orbit, and the
  duplicate preparation changes no reported re-rating key. All twelve
  variants compile under strict C++11. Scientific detection awaits A4.8.
- The checked-in routine manifest binds the metadata of all 244 linked
  routine descriptors using SHA-256
  `b1dced37dee5431d0fa76f6e003aa0564825a7090b617225e0c716f931742b37`.
  FWE22 is an explicitly selected long-tier step and is skipped by
  `--quick`.
- The independent W1 derivation again rejects the prescribed trend. The
  generated rejection header binds to the compact
  [calibration receipt](validation/physics/a4_w1_rejected_calibration.json).
  SHA-256 is `3ac4f87b7865e61bca28bb6b5a2cd28e70214d7da85da10a6c56472f1b9dde10`.
  The standalone and native callbacks independently hash the relevant
  files before using the verdict. The FWE22 orchestrator reports FAIL in
  both source layouts before any engine draws.

The isolated regression passes in strict C++11 and ASan/UBSan. The
shared-budget probes each pass all 61,440 exact lattice proposals, both
signed root placements and the midpoint ambiguity case. A direct probe
of the independent ledger gives a bound fraction of 0.004851 for the
valid half-step and `9.87e11` after deliberately clearing its residual.
The check uses stored particle and bin states, so permissive engine
receipts do not mask the defect. FWE01–FWE16 passed in strict and
ASan/UBSan and matched the archived seeds, metric lexemes and CSV bytes.
The source runs report six A4 prerequisite errors per build.

Evidence and commands are under `test_output/srcSEP/a4-review-fixes/`.
The repeated clean A3 MPI baseline retains both successful commands and
exit codes under `baseline-native/qualified/`. The original failed MPI
launch is recorded separately. The routine and orchestrator self-tests
passed 14/14 (with the linked catalog enabled) and 54/54, respectively.
The corrected reduced-front executable has SHA-256
`1497dd67816ef6b0bc57cb96478128dcac513e7e8f4a149f3aad5073b947e70b`.
With one OpenMP thread per rank, each linked run at one and two MPI ranks
has 16 predecessor PASS with identical seeds, metric lexemes and per-rank
CSV bytes, six A4 prerequisite ERROR, and one FWE22 reference FAIL. An
altered copy of the calibration receipt produces FWE22 ERROR and
`engine_sample=not_run`. These results are in
`native/predecessor-comparison.log` and the individual native reports.

##### Phase A4 separate reference freezes

A4.8a gates FWE17–FWE21 and FWE23. Each callback recomputes the
[routine record](validation/physics/a4_routine_reference.json) SHA-256
`08ea123d2b5ad7e6264f3e4578ea539f406ad2c9c87a5840322f1c7ec687e394`
and checks both derivation sources. The generated deck and record reproduce
byte for byte. The F-edge transmission moments are
`M1 = 0.00392225843847 s^-1`, `M2 = 0.000126770704953 s^-1`, and
`sum q Delta p_parallel = 1.30472452225e-22 kg m s^-2`. The record also
contains the F-edge stop sequence, the F-ulp represented inputs, FWE20
keys 135, 4 and 119, and the depletion and halving cases. All six
callbacks return ERROR before entering the engine for a tampered record.
FWE23 passes when the W1 source directory is unavailable.
The six routine cases pass in strict C++11 and ASan/UBSan. The largest
of the three observed independent F-edge moment errors is `2.74e-16`
against the `7.11e-15` bound, and FWE17's worst ledger bound fraction
is 0.103324. FWE18 verifies that the positive sub-ULP residual stays
positive and its following unrepresentable preparation rolls back.
Each A4.10 mutation produces its named FAIL with the unmodified cases
passing. Eleven variants violate a test assertion. The missing-rebase
variant is rejected by the kernel's shared-anchor check. The full
mutation report is in `test_output/srcSEP/a4-split/mutations/summary.json`.
The reduced-front AMPS build (`41abac0` plus the A4 overlay, GNU 9.4.0,
no SPICE, OpenMP enabled) passed all 22 routine FWE cases on one and two MPI
ranks with one OpenMP thread per rank. The executable SHA-256 is
`a53c2362edf26723492b230ed0139857f3eb2355ce2a55a9fa08379d8782b11f`.
Predecessor seeds, metric lexemes, rank metrics and CSV bytes agree with
the clean A3 baseline in both MPI layouts and in the strict and sanitizer
source layouts. The routine orchestrator passed all 44 executions across
the two source builds. The full A4 predecessor comparator passed on
the combined source and native reports. Evidence is under
`test_output/srcSEP/a4-split/`, including `a4-comparison.log` and
`evidence.sha256`.

A4.8b gates FWE22. Attempt 1 remains archived at the hash listed above.
Attempt 2 reintegrates the cumulants and uses the archived exact laws
after checking their generator digest. It passes the local-order,
held-out `N = 8`, and strict term-ordering checks. An equal-term control
fails the strict check. The
two per-checkpoint constant vectors are
`C_m = (0.00321107, 2.15102, 174.315)` and
`C_v = (0.0640963, 28.7525, 933.238)`. The count oracle passes against the
exact `N = 8` law with 125 depletion events in 65,536 replicas. At
`alpha_2 = 2.5e-10`, the disjoint pilot freezes 16,777,216 replicas at
`N = 32` and 33,554,432 at `N = 128`. The attempt's source, design and
calibration evidence is in `test_output/srcSEP/a4-split/w1/`.
All twelve simultaneous preflight bounds pass. The largest
upper-bound-to-allowance ratios are 0.56560 at `N = 32` and 0.76766 at
`N = 128`. The independent scoring-reference checks also pass, with
maximum residual-to-limit ratios of 0.19534 and 0.11582, respectively.
The installed W1 header verifies against attempt 2 at reference SHA-256
`c5c6219a686809ab68dfd7b9db4b2fe1d8a779147bb5e5bc440c5aae79b17778`.
The compiled asset check accepts the archive and rejects a modified
`hist-4-128.npy`. The reference freeze is complete. FWE22's
engine-ensemble scoring is still required for the Phase A4 exit gate.

The user approved the twelfth-revision W1 rule and separate freezes, and
accepted attempt 2 with the recorded review and staged-digest chronology.
The closure campaign preserves the attempt-1 receipt and attempt-2 inputs.
Its routine and Extended reports, build identities and closure decisions are
collected in the [A4 closure record](../test_output/srcSEP/a4-closure.hh4rf2/CLOSURE.md).
The final frozen source snapshot passed all 44 routine source executions and
all 22 native routine cases on one and two ranks. The native catalog matches
the 244-row manifest. FWE01–FWE16 match the qualified predecessor reports
byte for byte under the A4 comparator, and all 12 planted mutations were
detected. FWE20 audited 4,222,091 committed control events. Its largest
ledger residual-to-bound ratio was 0.105. The Extended sequence starts with
strict, then ASan/UBSan and native one and two ranks, proceeding only after
each preceding layout passes. Phase A4 remains open until that sequence and
its cross-layout comparison pass.

Strict FWE22 passed with attempt 2 and seed `20261129`. The largest mean
and scaled-variance errors were 1.134 and 1.455 standard errors. The final
`N = 8` checkpoint counted 74 depletions in 32,768 replicas, within the
exact acceptance interval of 26–125. At the user's request on 2026-11-29,
the ASan/UBSan replay was stopped after about 63 minutes of its runtime.
It produced no physics verdict. The Extended orchestrator records an ERROR
for the missing sanitizer report. Neither native FWE22 layout was launched.
The strict result and routine evidence remain archived and A4 is open.

**A5 planning (2026-11-30).** The [phase plan](validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md)
now specifies FWE29's forced L1-X trajectory, FWE31's per-event rate
observations and the evidence required for both at closure. The planning
command `/usr/bin/python3 -B srcSEP/validation/physics/a5_continuum_chronology_reference.py SX1 SL1X S9`
reproduced all numerical output on two runs. The forced debit is
`2.690679808e-11 J`; effective seed 64 exercises two RB firings with
M's final optical depth `0.511091662`. The user requested implementation
and testing on 2026-11-30. The owner accepted the D3/D12 clarifications on 2026-12-04. The A5.9 freeze and the A5 execution gates remain open.

**A5 independent reference development (2026-11-30).** A5.1 implements
the signed orbit and two-branch tensor finite-volume references in
`sep_finite_wave_a5_reference`. A5.7 implements a separate finite-process
simulator with a summed cell hazard, keyed replicas, and a rate-tree
cache which falls back to the exact moment-matched geometry near
depletion. The strict and ASan/UBSan continuum checks pass with identical
reports. The finest R1 exit-time error is `4.228123e-4 s` and the
midpoint-resistance mutant fails the analytic hit probability. The
simulator's exact-law checks passed 7/7 at 65,536 replicas per case:
the largest class discrepancy was 2.666 standard errors. The
cached-rate control reached 16.788 standard errors in G4-D. The
small-debit-distance limit agreed to `1.0e-6` relative on each branch.
Strict and ASan/UBSan simulator outputs match on 256 replicas in each of
six bounded replays. Leak checking was disabled for the sandbox.
The [development commands](test/README.md#phase-a5-independent-reference)
link only the independent C++ reference or simulator. The
[exact-law results](../test_output/srcSEP/a5-reference-development-final/tree-summary.json)
record class counts and exact binomial tails.
The independent 8,192-replica pilot at each size proposes 14,043 and
3,928 engine replicas for FWE26 at `N=64` and `N=256`, and 130,442
for FWE30. The FWE30 signed lower limits for K10 are `9.425e-4` and
`7.020e-4` for the plus and minus bins. No pilot path depleted a bin.
The simulator measured 0.47–0.59 microseconds per event. The A4
preparation-cost model gives 38–57 hours for unsharded strict FWE26 and
23–35 hours for FWE30 before parallel scaling and job overhead. The
[pilot report](../test_output/srcSEP/a5-reference-development-final/pilot-summary.json)
and [cost calculation](../test_output/srcSEP/a5-reference-development-final/feasibility.json)
provide the counts and assumptions for D9 review. A4 closure and the
reviewed A5.9 freeze remain prerequisites for engine-dependent scoring.
Two earlier exact-law reporting attempts hit a JSON serialization error
before pilot sampling. The corrected report replayed the same tree seeds.

**A5 code review (2026-11-30).** The plan records acceptance of the pilot
sizing. The reference now exposes the four closed-form rates and targets
and uses them in an independent X1 replay with an injected keyed-uniform
source. Tests reproduce the two-event seed-64 witness, take a different
mark at seed 0 and reject a uniform at a mark boundary. F2 now audits all
generator columns across the three tensor meshes. The midpoint-resistance
and diagonal-sink controls fail their respective named checks. The R1
and F2 tests write per-mesh CSVs. All 18 F2 mesh comparisons pass against
the Python reference, with a largest relative difference of `8.20e-11`.
The two uniformization L1 errors are `9.32e-15` and `4.90e-16`, below the
`64 eps_64` development bound. The formal bound remains an A5.9 output.
The seven standalone exact-law ensembles and all three reviewed pilot
ensembles reproduce their earlier raw samples byte for byte. The
[review receipts](../test_output/srcSEP/a5-code-review.OOejyC/) preserve
the mutant logs and the matching strict and sanitized simulator CSVs.
The Python tree source is a required test dependency for the eventual
A5 commit. The engine-side FWE27/FWE31 comparisons and the A5.9
high-precision and tolerance freezes remain open.

**A6 planning (2026-11-30).** The
[native transaction draft](validation/physics/A6_NATIVE_TRANSACTION_PLAN.md)
records the user's selection of FTE-Dmumu and the smooth Stage 12 upstream
with explicit starting particles. It specifies native provider admission,
rotating-field WKB, one atomic host publication, and live four-spectrum
restart. A5 closure and isolated Stage 12 native admission are prerequisite
gates. The draft records the remaining fixture, frame and layout decisions.
The review revision specifies midpoint material coefficients and geometry,
cooling-on, one particle clock convention and a certified cap window.
Independent quadrature checks cover the closed-form WKB parcel and cap
integrals and the gyrophase/time averages. The frame and cap proposals
remain open for deck review.

**A6 review follow-up (2026-12-01).** The draft now documents the
native departure-sampling and chord-focusing limitations. It specifies a
private midpoint view for each FTE-Dmumu material half-step, smooth
provider focusing, and independent time and geometry budgets. The
closed ray formulas and a cap reach bound in the radial material label
were checked independently. Details are in the
[A6 review record](validation/physics/A6_NATIVE_TRANSACTION_PLAN.md#11-review-record).
The subsequent review added a pre-fold pitch check and staged substep
limits, selected canonical-radius provider and trajectory queries, and
specified native label encoding and chord error. The current Cartesian
sampler's endpoint roundoff rejection was reproduced with the Stage 12
profile. Native acceptance tests for these changes belong to A6.

**A6.1 provider development (2026-12-01).** The shared SWCME core now
accepts an authoritative radius and ray for Stage 12 sampling and
radial deformation. `Event::sample_at_radius` checks the event epoch.
`Profile::map_between_radii` checks both supplied radii and returns the
deformation and Jacobian. The native label/time history must certify
the arithmetic for these radii before calling the core.
MAT1D08 passes 8,786 assertions, including both polarities and both
closed endpoints, outward-rounded Cartesian projections, and atomic
rejections at the adjacent exterior radii. The largest scaled map error
is `2.70e-16` against the existing `512 eps_64` bound. The maintained
SWCME routine passes 14/14, and the material core passes 10/10 with
ASan/UBSan and sandbox leak detection disabled. Both builds report identical
case metrics. The nine untouched cases and the original MAT1D08 metric
reproduce the `1c8ba65` results. The mutation harness detects 12/12 compiled
defects, including three endpoint regressions. The shared SEP material
adapter passes 20/20 in each build. The first strict adapter attempt
reported a source hash error after a concurrent README edit. The replay
used the finished source snapshot. See the
[provider evidence](../test_output/srcSEP/a6-provider.d25DW7/) and
[commands](../test_output/srcSEP/a6-provider.d25DW7/commands.txt).
A6 remains open. A5 closure precedes engine-dependent integration and
isolated native admission. The scored deck, frame and clock bounds, and
layout decisions remain in the [A6 plan](validation/physics/A6_NATIVE_TRANSACTION_PLAN.md#10-decisions-and-inputs-for-review).

**A6.1 core review (2026-12-01).** MAT1D08 now passes 8,826 assertions.
Subnormal and near-maximum rays produce the same sample and parcel map as
the corresponding unit ray at both radius endpoints and both polarities.
The prior fixture passes against the omitted-prescaling mutant. The extended
fixture catches it through both sampling and mapping at each extreme. The
mutation harness detects 16/16 compiled variants, including exterior-radius
clamping, missing departure-radius coverage and missing event-time coverage.
The SWCME routine passes 14/14 and the ASan/UBSan provider suite passes 10/10
with leak detection disabled. The peak scaled map position error is
`2.704360192560975182e-16`. See the
[review runs and commands](../test_output/srcSEP/a6-provider-review.HA9aMj/).

Test placement (2026-11-30). The A4 routine cases FWE01–FWE21 and FWE23 run
every night in the srcSEP runner, in the source step `finite-wave-energy`
and in the native `run-tests` step. FWE22 takes over an hour in each layout,
so `run-tests` excludes it. The weekly long routine runs it in all four exit-gate
layouts through the `MakefileTest/Table` blocks `SEP--A4-FWE22--source`,
`--native-np1` and `--native-np2`. Those blocks read the committed copy of
the attempt-2 W1 reference in `validation/physics/a4_w1_reference/`, and
they require every layout to reproduce the closure strict CSV byte for byte
(`test/check_fwe22_layout.py`). Their first passing run of the ASan/UBSan
and native layouts, together with that cross-layout identity, is the
remaining A4 exit evidence.

Nightly-configuration check of commit `88df521` (2026-11-30). An MPI-only
build, configured as the nightly srcSEP runner does, ran
`run_tests.py --all --exclude FWE22`: 264 PASS of 280, with all 22 routine
FWE cases among them. The 15 non-passing cases are the same IDs, with the
same messages, as in the nightly of 2026-11-29 at `41abac0`. That nightly
refused all 238 routine cases ("routine descriptor metadata changed");
A4's 244-row manifest matches the catalog again. The native FWE22 blocks
of the long routine now build in this MPI-only configuration. The A4
routine output files are byte-identical between it and the closure
campaign's OpenMP build (23 of 23). The srcSEP runner's limit is 210 min
for an expected 149 min.

## Real-event SEP tests, 2013-04-11 event, 2026-11-25

The user judged the first implementation incorrect: three
`SEP--CME-shock-transport--*` Table blocks that drove the movers with the
manufactured 2020 CME fit and a synthetic ambient, and the
`test/observed_cme_transport` admission case that left the observational
comparison SKIPPED. Both were removed, with their scripts, documentation and
reference directories.

The replacement is [event_2013_04_11](test/event_2013_04_11/README.md):
observed shock heights (Lario et al. 2014) and Wind shock in a heliocentric
PCHIP sphere of the reduced core (schema v1.3), OMNI ambient, WSO CR2135
PFSS with a 2.5 Rs source surface and open-tube transport below it, the
Liu et al. (2025) lambda for all movers, release at 1.3 R_sh, a
20 keV - 200 MeV source. Python only prepares the checked-in inputs.

- Nightly tier, in the Table: `SEP--event-2013-04-11--{Parker,FTE-Dmumu,FTE-MFP}`,
  the first hour on a coarse grid with inner regression observers, DiffNum
  against np8 references in `output/test_SEP3D/`. All three pass with their
  references (passion, GNU, 8 ranks); repeated runs are byte-identical, and a
  0.5% change of one value fails the check.
- Long tier (full 41.4 h event, observation score reported):
  `SEP--event-2013-04-11-long--{Parker,FTE-Dmumu,FTE-MFP}`, `Tier=long`,
  `Ranks=16`, in `Makefile.test.long` (generic mechanism: `table_parser`,
  `Makefile.def.amps`, the long routine of `utility/nightly`). No full run
  and no long reference yet; the long numerics wait for the convergence study
  and a scaling measurement.
- 2026-11-28: the first full run of the long fte-mfp deck stopped at step 22
  with "stability limit is below the declared minimum substep": the time left
  in the 60 s step was a round-off residue of about 7e-15 s.
  `PICAdapter::SelectParticleSubstep` now completes such a remainder whole, as
  the first move already did (TRANSPORT_NUMERICS.md). The unmodified deck
  reproduces the stop at step 22; with the fix the full event (2484 steps)
  completes, and the three nightly 1-D tests match their np8 references byte
  for byte.

## Legacy CME shock evolution regression, 2026-11-24

The Table now runs the `preview_observations.py` and
`pack_observations.py` command-line programs with their own frozen
references. The preview uses three small pairs of FITS cutouts from
archived LASCO C2/C3 and SECCHI COR2 images. Its independent rational
reference checks all 351 filtered pixels, axes, stretch and marks. The
checker also verifies that the marks appear in all three PNGs. The
packer regenerates all 59 calibrated tracks and must reproduce the
original archived JSON byte for byte before the fitter reads it.
Both steps run offline. The
[reference and provenance guide](test/cme_shock_evolution/observed_2020_11_29/README.md#offline-script-regression-and-references)
documents the assets, tolerances and reproduction commands.

Direct CLI verification passed for both scripts. Regenerating both
preview fixture files from the archived FITS reproduced them byte for
byte. A changed image value, a PNG with the orange mark removed and a
changed packed sight line were each rejected independently. The full
`make test_SEP--CME-shock-evolution TESTCOMPILEJOBS=16` target passed with
the new references in an isolated Open MPI singleton. The preview had a
maximum absolute pixel error of `1.81e-16`, the legacy diff was empty and
the native five-hour output matched its reference byte for byte.
Evidence is in `/data/vtenishe/TEST/sep-cme-preview-regression.MMd9K6/`.

The legacy Table now loads the
[29 November 2020 observation package](test/cme_shock_evolution/observed_2020_11_29/README.md)
before the manufactured five-hour trace. NASA SECCHI/COR2-A and SOHO
LASCO/C2/C3 FITS supplied 59 manual outer compression-edge picks on seven
images. The fitter uses 37 picks from four exposures. Three other exposures
remain reserved for a future qualified evaluation. Archive hashes,
pointing and HCI epoch conversion reproduce the frozen input byte for
byte. An independent JPL Horizons position check differs from the COR2
headers by up to 345 km.

The shared SSE fitter reaches its upper half-width bound (`π/2 - 10⁻⁴`
rad). The trial RMS image residual is 489.3 arcsec. The legacy observation
check verifies rejection and produces an admission report. The normal
`prepare --data` path gives the same reason and refuses to create a native
receipt. A corrupted packed ray fails the input reproduction check. The
five-hour observational trace remains unqualified pending an admissible
front geometry, dated upstream plasma and coverage or a justified
continuation.

The regenerated `make test_SEP--CME-shock-evolution TESTCOMPILEJOBS=16`
target passed compile, rundir, run and check in an isolated Open MPI
singleton. The native case also passed with two MPI ranks. Both
`shock-18000.csv` files match the original reference byte for byte and
the legacy numerical diff is empty. All eight standalone forecast tests
passed. The full build emitted the existing format-truncation warning
in `turbulence_wave_number_resolved.cpp:1580`. Evidence is in
`/data/vtenishe/TEST/sep-cme-real-20261124.Thv8Ef/`.

Event preparation now requires `--data PATH --issue UTC`. The legacy Table
passes the checked-in manufactured [observations.json](test/cme_shock_evolution/observations.json)
directly to Python with the frozen issue cutoff. The Table run and check
reproduced the original five-hour CSV byte for byte. The
[event-input contract](test/cme_shock_evolution/EVENT_INPUT.md)
documents calibrated picks, paths and asset ownership, UTC and frame
conventions, and the prepared C++ receipt. Two-rank user-event tests covered
relative upstream paths with spaces, a displaced observation UTC origin, an
explicit ambient-member selection, a later start with drag, and a five-hour
fitted-only trace with custom rays. Independent trajectory checks passed.
The preparer rejected an unavailable member and a pre-observation start.
Evidence is in `/data/vtenishe/TEST/sep-cme-event-input-20261124.ERDXGP/`.

`SEP--CME-shock-evolution` is registered in the legacy Table under the SEP
family. Python prepares an HCI/SI fit from 332 manufactured calibrated
picks. `./amps --test CME01` (named `CME` until 2026-11-28) loads that event and uses the shared C++ geometry,
upstream, drag and MHD jump kernels at fixed 1200 s query intervals. The
initial frame and all fifteen steps carry 49 rays each. The final reference
at 18000 s has 37 solved fast shocks and 12 subfast rays. The
[case guide](test/cme_shock_evolution/README.md) describes the reference,
independent geometry and ODE oracle, and acceptance limits.

The generated legacy manifest contains the test and the full compile,
rundir, run and check target completed with an empty numerical diff in
isolated Open MPI singleton mode. The descriptive CLI alias passed with
two MPI ranks and reproduced the five-hour reference byte for byte.
The checker rejected a missing epoch, a
payload with a mismatched checksum, and a changed final Mach number even
after its checksum was recomputed. The generated legacy Check target also
failed the changed final Mach number. All 8 standalone forecast tests, 57
reduced-shock checks and 12 linked production CLI cases passed. Evidence is
in `/data/vtenishe/TEST/sep-cme-legacy-20261124.Ptm30X/`.

## Observation-driven shock replay prototype, 2026-11-23

The prototype now exports `evolution` as a time series for SEP. Every usable
frame epoch is included by default. Custom epochs inside the fit interval
query the same fitted realization and fixed HCI directions. The core recomputes
geometry, normal speed, upstream state and local fast-shock classifications at
every query. An explicit quadratic-drag extension can cover requested later
epochs subject to the declared handoff and time limits. The handoff matches
apex position and speed, and unsupported draws retain their ensemble weight.
The `evolution` export runs independently of observer arrival forecasts.

All eight forecast tests and all 57 reduced-shock checks passed. The new
tests check the manufactured evolution along fixed rays, independently solve
the nonzero-drag ODE, reject unqualified extrapolation, and preserve unresolved
weight at an unsupported handoff. The archived manufactured example produced
seven 49-ray maps in 2.65 s wall time, with five fitted epochs and two outer
forecast epochs. Input, output and logs are in
`/data/vtenishe/TEST/sep-shock-evolution-20261123/`. The present time series
uses a fixed direction and width. Native SEP field-line intersections and
event-specific observational validation remain open.

The [shared-core forecast guide](../src/models/sep_corona_swcme/forecast/README.md)
documents the time-gated observation format, HCI geometry, upstream ensemble,
shock classification and fixed-observer arrival forecast through 1 AU. The
prototype fits calibrated white-light sight lines to a finite SSE front and
uses the existing PFSS/Parker, quadratic drag and Rankine–Hugoniot kernels.
The reported strength and arrival intervals are conditional on the supplied
ambient and propagation models. A geometry-only result carries explicit
unresolved physics classifications.

Six focused prototype tests and all 57 existing reduced-shock assertions
passed with the strict C++ build and `/usr/bin/python3`. The independent
projection fixture recovered the known 3-D surface from two noisy views.
The linked replay tests checked ambient gaps, an unavailable late frame,
rank rejection, atomic output, shock classification, and arrival through
1 AU. The test of nonzero drag used an independent ODE crossing reference.
The upstream-ensemble test verified both forecast-time availability and
validity at the physical query epoch. A manufactured CLI replay processed
332 picks, 49 rays, 16 fit draws, one ambient member and two observer
directions in 0.97 s wall time on the archived run. The six replay tests also
passed with the adapter built with AddressSanitizer and
UndefinedBehaviorSanitizer. The sandbox ptrace wrapper prevented
LeakSanitizer from running. The shared core architecture check passed.

The additional local `make test` passed through `CSWC0627`. The first
`CSWC0628-MASS-TIME` level at 40 cells, CFL 0.2 and 3600 s produced two
shock zones, outside its frozen requirement of one common shock zone at
every level. It also passed the global owner's 180 s wall-time allowance
with the case still active. The direct Make invocation has no per-binary
timeout and the full suite has no completion receipt.

The published STEREO-A white-light trace for 17 May 2012 yielded an apparent
speed of 1,095.9 km/s. [Figure 11](https://doi.org/10.1007/s11207-025-02449-5)
provides a projected track. Calibrated multi-view picks and an independently
qualified dated upstream realization are pending for this event, so its
observational 3-D, strength and arrival gates remain SKIPPED. Operational
forecast validation and the live Stage 13 SEP campaign remain open. Command
logs and replay receipts are in
`/data/vtenishe/TEST/sep-shock-forecast-20261123/`.

## Stage 13 spherical `SHOCK_ONLY`, 2026-11-23

The approved physical heliocentric particle domain is 1.05 solar radii to
5 AU. The first profile uses open PFSS tubes and the accelerating isothermal
Parker candidate. A physical 5 AU escape surface, provider guard coverage and
an 8 AU Ulysses comparison control are distinct. The approved AMPS global
step and sampling schedule remain fixed. For interplanetary scattering the
approved validation uses prescribed proton coefficients tied to evidence,
followed by a same-source larger-domain sensitivity check. The source keeps
net upstream escape and first return deletion.

Implemented the canonical Sun-centred sphere and open-field core, the
velocity/magnetic derivatives and scalar gradient diagnostics, the HCI
trajectory and variational map, and matched-epoch field-line intersections
and local shock queries. The controlled linked adapter exposes the candidate via
detached profile `swcme3d-sphere-pfss-parker-kinematic-v1`. The independent
manufactured nonradial PFSS tube needs a field-aligned sustaining acceleration
of about -27.97 m/s² in the signed field direction. The candidate therefore
still needs a reviewed coronal momentum/heat closure before live native
geometry, source, boundaries, scattering, and restart can be qualified.

All seven cases are selected from `input/sep_stage13.in` with `-i FILE -case
NAME` on the shared build configured by `input/sep_stage13.conf`. The cases
include checksummed K-Cor, GOES, ERNE and Ulysses observations or spacecraft
coverage and published constraints. The historical Voyager flux products have
missing event coverage. Each case records its missing observation, forcing and
response prerequisites. `sep-2013-04-11` delegates the existing OV01
comparison. OV01 now resolves the existing shared source under XM03 and
renders its expected three-epoch figure. The linked calculation completed
and produced byte-identical model CSVs in two builds. The original scoring
gate failed three criteria. Coverage was 0.816901 (required 0.9), RMSE
0.789031 dex (maximum 0.5) and median error 0.635989 dex (maximum 0.5).
The correlation of 0.691275 met its 0.45 minimum. Ten of the missing 13
scored points occur at 36 hours in channels between 17.89 and 89.44 MeV.
Case inputs, normalization and acceptance rules are preserved.

The clean Stage 13 build linked after correcting the linked bridge test's
canonical include paths. The ten strict spherical cases and the same ten
with ASan/UBSan passed. Leak detection was unavailable under ptrace. The
linked `S13AD01` passed at one and two MPI ranks. All twelve `PCLI01`–`PCLI12`
checks, seven `.in`/reference integrity checks and 28 Python runner tests
passed. The SWCME relocation gate passed with its original source ownership
checks. The full observational command returned exit 1 with one continuity
FAIL and six SKIP. The broader `make -C srcSEP test` returned exit 2 at CV01
because the environment denied MPI singleton network startup. A single MPI
allocation completed CV01's first native job and reference calculation. The
second fresh-process launch stopped at `MPI_Init_thread` with OPAL
`Unreachable`. The approved Python launcher completed all six native and
reference pairs before its interpreter reported missing Matplotlib. The
system Python scored those same CSVs and generated the plots using the
original CV01 functions. All ten CV01 criteria passed in `cv01-rescore`.
The supplementary composite core run finished with `make` exit 2. The
architecture check, `CMBGU01`–`CMBGU05` and `CSWC0620`–`CSWC0627` passed.
`CSWC0628` finished its 40-, 80- and 160-cell piston calculations and failed
the original common-shock-branch gate. The isolated comparison below
reproduces that failure in the pre-Stage-13 checkout. The original broader
run evidence is in `corona-regression.log`.

### Approved wind closure and parallel verification

The proposed first physics case uses the documented `tube-isopoly` branch on
an independently identified slow-to-intermediate open stream. Solve the
steady momentum equation on the traced tube using its magnetic cross section,
separate electron and proton temperature laws, explicitly declared
composition, and one density or mass-loading anchor. For the initial thermal
trial set extra parallel acceleration to zero and check the implied species
energy budgets. The current sampled critical-candidate routine marks the
outermost positive candidate as admissible. A production solve needs a regular
sonic crossing and a branch that connects the coronal and heliospheric
endpoints. This proposal still needs an event-specific thermal and mass-loading
asset with stated uncertainty. The prescribed low-corona and outer-wind
support also need qualification before native source admission.

Compare against coronal spectroscopy, white-light density and Doppler-dimming
outflow, then in-situ velocity, density, species temperature and magnetic field
for the supported stream population. Use independent observations for
qualification and propagate their uncertainty into shock formation and source
eligibility. The [composite wind specification](../src/models/sep_corona_swcme/model.md#60-ambient-authority-and-coupled-wind-thermodynamics)
describes the closure and [Dakeyo et al.](https://arxiv.org/abs/2207.03898)
provides the radial observational control. The published pressure-only fit
covers selected populations and requires separate low-corona and beyond-1-AU
checks.

An independent one-dimensional pure-dipole polar PFSS oracle now checks the
three-dimensional spherical candidate using the same isothermal wind law.
All ten strict core checks passed with the new oracle. `S13SC02`, `S13SC03`
and `S13SC06` cover primitives and gradients, material motion and deformation,
and the parallel shock jump.
The original `CSWC0628` case ran in isolated builds of the Stage 13 tree and
pre-Stage-13 commit `b9d3566`. The input hashes and complete output match
byte-for-byte, including all three level fingerprints, both mass diagnostics,
and the common-shock-branch failure. Both executables returned 1. This
reproduces the inherited failure with the original gate and leaves the
regional piston gate open. Evidence and process receipts are under
`/data/vtenishe/TEST/stage13-matched-limit-cswc0628-20261123`.

The [campaign guide](validation/STAGE13_SPHERICAL_VALIDATION.md) documents
execution and per-case limitations. Native build, campaign and regression
evidence is in `/data/vtenishe/TEST/sep-stage13-validation-20261123`.
The core evidence is in `/data/vtenishe/TEST/stage13-spherical-core-20261123`.

### Implemented thermal open-tube solve

The approved thermal-only branch is implemented for monotone open tubes in
an axisymmetric PFSS sector. It traces the meridional field, solves for the
regular transonic speed with separate species temperatures, reports the
implied heat rates, and joins to the radial momentum equation with the
rotating Parker field. `SurfaceOnTube` feeds the resolved HCI upstream state
at the exact front radius and epoch into the existing oblique fast-shock
and RH solver. It verifies immutable ambient ownership. Numerical mesh and
shooting steps are internal to the wind solve and have no role in the fixed
AMPS physical timestep.

`S13SC04` retains the kinematic sustaining-force check and now verifies the
resolved flow against the independent dipole flux function and a differenced
momentum equation. The maximum normalized force residual over the checked
coronal, transonic and interplanetary samples was `2.604e-7`. The new checks
cover both polarities, the source-surface flux handoff, and the solved-wind
fast/sub-fast shock classification. The heat check independently
differences species pressure and density using the radial material speed.
It fails when the field-aligned speed multiplies derivatives taken in the
radial coordinate and passes with the correct projection. The independent
`IPW01`–`IPW07` cases
cover radial limits, species heat budgets, multiple candidates including
equal minima, and invalid or missing input. The original coronal registry
ran 229 PASS, zero FAIL and three explicitly unqualified evidence SKIPs.
All seven wind checks and all ten spherical core checks also passed with
ASan/UBSan. The regenerated `sep_stage13` executable ran the expanded
35-assertion `S13AD01` at one and two MPI ranks and passed `PCLI01`–`12`.
`make -C srcSEP test-stage13-cases` passed the wind and spherical checks
and all seven case definitions under the rebuilt selector.
The broader `make -C srcSEP -j1 test` stopped at CV01's second native launch.
A direct `/usr/bin/python3` invocation reached `MPI_Init_thread` and failed
to start the singleton MPI daemon. The successful CV01 replay used six
separate `mpirun -np 1` launches with the same inputs, and `/usr/bin/python3`
for all six independent references, the original scorer and both figures.
All ten CV01 criteria passed. The replay receipt is
`/data/vtenishe/TEST/stage13-isopoly-20261123/cv01-system-fresh-mpi/result.json`.

The extended Ulysses case includes 1,464 hourly plasma/field records and
401 proton moment records. Its electron-temperature archive ends before
the October comparison interval. The documented Metis–PSP wind connection
covers only part of the coronal and inner-heliospheric acceleration region,
and the coronal inversion uses PSP inputs. The current assets do not supply
one observationally supported composition, thermal law, and mass-flux
anchor through both particle boundaries. The
[thermodynamic assessment](validation/cases/stage13/ulysses-2003-oct-nov/THERMODYNAMIC_QUALIFICATION.md)
records the coverage checks and a specific public follow-up data route.
The archive search also identified the 1997 and 1998 SOHO–Ulysses quadratures
near 5.1 and 5.2 AU. Actual Ulysses electron, proton, magnetic-field and
composition records were retrieved in their separate arrival intervals. The
coronal measurements are substantially above the required inner thermal
support, and the 1998 published proton outflow inference shares the outer
mass-flux data. The [data-source README](validation/cases/stage13/README.md)
records all seven maintained cases and the new candidate datasets, coverage,
roles and exact archive audit path.

The follow-up archive audit retrieved two 1997 May 27 SOHO/CDS spectra
near the quadrature's east-limb target. The prominence rasters have
unresolved foreground and open-stream attribution and do not carry the
complete published density line pair. The March–April 2024 eclipse
campaign provides a separately tracked acceleration-region comparison
from around 1.05 solar radii to Solar Orbiter at 0.335 AU, with available
PSP proton, alpha, electron and field records and Solar Orbiter proton,
field and EAS products. The coronal electron diagnostic cannot specify
basal proton pressure. The 2024 wave-energy estimates and MAS fields
support an energy and geometry comparison, with the transverse stress
closure still open. No verified connection from that stream to 5 AU was
found. The source identifiers, dates and screened files are in the
[follow-up archive audit](validation/cases/stage13/README.md#follow-up-archive-audit-2026-11-23).

The implemented [1997 connectivity screen](validation/cases/stage13/soho-ulysses-1997/README.md)
reuses the canonical PFSS field with the CR 1923 Kitt Peak boundary and
maps the two native rasters at their per-column exposure times. For the
legacy pointing and 1.05-solar-radius shell, each of three runs (two step
sizes and two harmonic truncations) classifies all 6,824 intersections
as closed. SolarSoft calibration and corrected pointing passed checks on
the two radiance arrays and all 8,580 corrected coordinates. Every corrected
run classified all 6,744 shell intersections as closed. Independent dipole,
ray-geometry and calibration provenance controls pass. The Ulysses
ballistic screen contains 31 hourly candidates with both field polarities.
The corrected and preliminary runs use the same arrival search based on
the full observing interval. This is a geometry result for one magnetic
reconstruction. Stage 13 wind qualification remains SKIPPED for these inputs.
The raw calibration logs, checked data arrays and report are in
`/data/vtenishe/TEST/stage13-cds1997.D2PjlV`. The bounded verification used
the case's `test_mapping.py`, `make -C src/models/sep_coronal_cme -j8
test-tube-isopoly test-stage14`, and `make -C src/models/sep_corona_swcme
-j8 test-spherical-shock-only`. The three mapping controls, seven wind
checks, 229 coronal core cases and 12 spherical cases passed. The core
suite reported three existing SKIPs. The five source-mode backend checks
and 22 checkpoint and routine-runner tests also passed.

The additional [physical-input archive search](validation/cases/stage13/README.md#additional-archive-search-for-basal-thermodynamics-and-outer-wind-coverage)
recovered native 2004 SUMER spectra. The May hydrogen pointings are
above the 1.05-solar-radius shell, while a November SUMER electron
diagnostic intersects it in the nominal geometry. The June 2004
Ulysses interval at 5.41 AU has proton, alpha-density, electron and
field observations available for a dated matching analysis. The
November 2004 and both 2003 candidate envelopes lack electron rows
after fill and time screening. A CDAWeb ephemeris check placed Juno
at least 89.4° from the tracked April 2024 parcels at their estimated
5 AU arrival times. Actual April 9 UCoMP Fe XIII FITS files provide
two-line linear polarimetry for a magnetic-field comparison. The
search leaves basal species pressure and composition on a mapped
open tube, transverse stress and independent same-stream outer
qualification open. The report and source checksums are in
`/data/vtenishe/TEST/stage13-physical-input.Se1RHf/audit.json`.

The [June 2004 follow-up](validation/cases/stage13/README.md#june-2004-alpha-temperatures-and-coronal-connectivity)
recovered 43 SWOOPS alpha records with both temperature components and
22 separate SWICS kinetic-temperature records in the arrival window.
Using two complete SOLIS maps, the PFSS screen identified a common
June 20 near-5-AU interval with the same radial field sign and a
map-dependent angular separation from the SUMER line of sight at
1.20 solar radii. The three sampled SUMER pointings lack coverage at
1.05 solar radii, and the timing and field-angle screen alone leaves the
connection uncertain. The archived measurements support a candidate
outer comparison across species. A qualified basal plasma state,
transverse stress budget and end-to-end observational mapping are open.
The receipt is in `/data/vtenishe/TEST/stage13-wind-match.VH7zds/report.json`.

The [pressure and spectroscopy follow-up](validation/cases/stage13/README.md#derived-pressures-and-additional-hydrogen-spectra)
uses an exact-timestamp Ulysses proton–alpha pair at 5.41 AU to obtain the
3.51% local helium density ratio, separate ion pressure components and a
field-sensitive mass-flux estimate. The April 2024 electron diagnostics give
a basal electron pressure of 3.89 mPa. Two recovered DR6 SPICE Lyβ windows
have finite core radiances near the projected 1.05-solar-radius shell and
the March 29 Metis outflow direction. The proton constraint requires a
calibrated line-formation inversion and source mapping. The archive search
found only unresolved He II coverage in those rasters and no same-stream
transverse stress closure. Qualification is still open. The byte-range
provenance and calculations are in
`/data/vtenishe/TEST/stage13-derived-input.Ny8HG2/derived.json`.

The [targeted helium search](validation/cases/stage13/README.md#targeted-search-for-helium-at-the-inner-boundary)
found the April 9 Cryo-NIRSP ICODSO He I 1083 nm raster co-pointed with
the relevant Fe XIII density pair. Its public ASDF exposure headers
confirm the 1.04–1.06-solar-radius projected annulus is within the raster.
The authenticated FITS transfer and an instrument/helium line-formation
inversion are still needed for quantitative use. EUI 304 Å imaging
provides near-simultaneous March 29 context, and the inspected 2004
SUMER helium companion windows cover higher projected radii.
The observationally qualified basal alpha state is still open.

The observational replay with the regenerated executable returned one FAIL
and six SKIPs. The original OV01 continuity comparison retained coverage
`0.816901408`, log-intensity RMSE `0.789030561` dex and median absolute
error `0.635988938` dex. Those outputs and the model CSV hash match the
retained executable's replay exactly. The remaining six cases still lack
the required spherical operators and reviewed event settings.

### Resolved spatial wind and fixed-step material map

The spherical event accepts an immutable thermal wind over a declared
axisymmetric open band. Each query traces the actual coronal tube through the
inner guard to the source surface, then solves its regular transonic branch
through the outer guard. The one-sided Cartesian stencils differentiate U, B, density
and pressure on the specified region and signed sector. The local spherical
shock and material map consume those same resolved profiles. The detached
adapter uses `swcme3d-sphere-pfss-parker-thermal-v1` and exports the actual
local alpha temperature alongside the electron and proton temperatures.

`S13SC11` checks the spatial primitives, independent dipole flux labels,
signed conservation, parallel momentum, species heating and gradients.
The first run of `S13SC12` found a step refinement failure across the
PFSS–Parker handoff. The continuous U has a one-sided derivative jump, so
the smooth Richardson estimate cannot control that panel with a proportional
allowance. The resolved map now integrates displacements and F-I and accounts
for interface panels against a reserved absolute error budget. The model's
global step and sampling schedule are unaffected by these internal panels.
In the manufactured tests the largest scaled continuity residual was
`1.032e-8`, the induction residual `8.469e-10`, the field-aligned force
residual `4.631e-8`, and the total versus per-species heat residual `1.562e-8`.
The fixed 300 s forward/reverse campaign recorded relative errors of
`4.003e-11` in mass and `1.800e-13` in the Cauchy magnetic update, and a
maximum inverse-position error of `2.202e-6 m`. The diagnostic 300 s test
took about three minutes in the strict build with the pointwise tube solves.
`make -C srcSEP test-stage13-cases` passed twelve spherical core cases,
seven wind cases and seven input-integrity checks. All nineteen core and
wind cases passed ASan/UBSan with leak checks disabled. The rebuilt native
`S13AD01` passed 44 assertions on one and two MPI ranks and through its
isolated Routine route. The fixture manifest now covers all 223 linked
Routine cases. The previous 222 descriptor metadata records and routes
match the earlier manifest, and the 13 fixture and 10 wiring tests passed.
The 20 material-background, six material-tube and twelve PCLI checks also
passed. The observational campaign again returned one OV01 FAIL and six
SKIPs. OV01's three failed metrics match the earlier replay.

The enclosing `make -C srcSEP -j1 test` stopped at CV01 because the
environment blocked Open MPI singleton initialization. All six CV01 native
realizations then completed in separate one-rank MPI launches. The original
reference generator, scorer and plotter ran with `/usr/bin/python3` and all
ten criteria passed. The full Make campaign remains incomplete. The source
and executable hashes, logs and case receipts are in the
[run evidence](../../stage13-spatial-20261123.jVbl1t).

A transverse force probe at source colatitude 0.49 rad reported required
acceleration of 23.97 m/s² at 1.05 solar radii and 37.61 m/s² at 3 solar
radii in this manufactured field. This is the residual of the prescribed
geometry and chosen thermal inputs. It has no observational force authority.

Stage 13 remains open. The solved manufactured band provides numerical
verification. A dated event wind still needs defensible thermal/population
inputs, comparison with independent observations and a bounded transverse
momentum/work budget. A nonaxisymmetric realization also needs a conservative
longitude map. The [native lifecycle audit](validation/STAGE13_NATIVE_LIFECYCLE_AUDIT.md)
specifies the remaining field-line, source, physical escape and restart gates.
The Stage 13 observational criteria and data provenance continue to apply.

## Stage 12 upstream physics decision, 2026-11-23

The user approved the prescribed outer-wind candidate for the new SWCME1D
`SHOCK_ONLY` material profile. It uses constant radial wind, inverse-square
mass density, an induction-compatible Parker field and explicit sustaining
force and work accounting. The approved equations and independent kinematic
checks are in [D10-1](validation/STAGE10_BACKEND_CAPABILITY_AUDIT.md#decision-records-and-frozen-acceptance).
The user also approved provider coverage of 0.30–1.20 AU and adiabatic expansion
with `gamma = 5/3` for the first controlled case. The 1 AU anchor uses 400 km/s
radial wind, 6 cm^-3 electron density, 120000 K electron and proton temperatures,
zero alpha abundance and 5 nT equatorial field magnitude. Test both polarities.
The independent reference values were calculated from the checked-in SWCME
constants. This closes the physics inputs for the first controlled upstream
case. `FULL_ICME` and the Stage 13
downstream volume need their separate closure decisions. The Stage 14 shared-core
background assembly can use its existing verification histories independently.

## Stage 12 upstream and Stage 14 core assembly, 2026-11-23

The authorized work covers the SWCME1D prescribed upstream and the shared
coronal ellipsoid/piston background assembly. The SWCME1D core now supplies its
analytic parcel deformation and Jacobian, charge-neutral e/p thermodynamics,
signed magnetic field, both Cartesian gradient tensors, sustaining force and
mechanical power. Its typed event uses the existing ballistic, DBM, and
data-driven front histories and local fast-shock solver. A separate detached
SEP adapter exports the actual canonical state and upstream/downstream surface
limits. Native field-line/source/restart admission still rejects that owner.
The legacy diagnostics and native AMPS timestep contract are retained.

The first strict adapter run passed MBC01–20. The global SWCME owner executed
all 14 bounded cases successfully, including ten independent upstream cases;
the original 127 dormant and 16 observational cases remained typed SKIP. The
same ten physics cases also passed strict warnings and ASan/UBSan. Nine
deliberate, independently compiled physical regressions each returned the
required FAIL. The Stage 12 AMPS build linked successfully, and the analytical
Parker case passed on two MPI ranks. The core qualification and exact process
receipts are in `/data/vtenishe/TEST/stage12-core-tests-20261123T172105Z`.

Initial Stage 14 tests exposed a misplaced smooth-history reference value,
an uncovered radial strip between quadrature centers, and caller-reusable
event identity. All three regressions are covered. The canonical ambient
binding passed separate PFSS/open/closed/Parker, EOS, signed sector, and
physical source-surface side checks. The solar cut-cell helper recovered a
cap whose cells were entirely removed by midpoint rejection and matched the
independent area at the predeclared 1e-9 relative gate. The full coronal registry
contains the original 222 cases plus ten background-assembly cases. Final
core checks cover checksummed complete history and piston assets, disabled
and enabled piston ownership, real expanding oblique shock patches in the
canonical Parker ambient, and failed candidate rollback. The original RH
relative bound is 1e-9. The controlled ill-conditioned high-beta case still
rejects a candidate whose RH residual cannot be resolved. It cannot publish
an epoch or serve as evidence of a physical fast shock.

The final coronal orchestrator run executed the complete 232-case inventory
with 229 PASS and three existing campaign-evidence SKIPs. All ten new cases
passed. The separate reduced-model compatibility run recorded 62 PASS and
35 existing native SKIPs. The final source-synchronized native build linked
successfully. Two-rank native admission rejection passed for all three movers.
The full maintained SEP Make target returned exit 0. It executed all 222 linked
cases with PASS, then ran all 14 bounded SWCME cases with PASS.

| Verification | Result | Retained evidence |
| --- | --- | --- |
| SWCME material upstream and original R1 | 14 PASS. All ten new cases passed strict warnings and ASan/UBSan. Nine deliberate physical regressions produced the required failures. | `/data/vtenishe/TEST/stage12-core-tests-20261123T172105Z/FINAL_QUALIFICATION.json` |
| Shared material interface and Stage 12 adapter | 20 strict PASS and 20 ASan/UBSan PASS | `material-delivery/summary.json`, `material-asan-sealed/summary.json` |
| Coronal assembly and canonical ambient binding | 10 strict PASS and 10 ASan/UBSan PASS | `stage14-final-owning/summary.json`, `stage14-sanitizer-final/owning-10/summary.json` |
| Core orchestrator | SWCME 14 PASS and 143 existing SKIP. Coronal 229 PASS and three existing SKIP. No FAIL or ERROR. | `global-swcme-final`, `global-coronal-delivery` |
| Native SEP Make target | Actual exit 0, 222 linked PASS, 14 embedded SWCME PASS | `bounded-final/process.json`, `bounded-final/native.json`, `bounded-final/native.xml` |
| Catalog, source ownership and traceability | 67 suites and 1328 cases. Existing SWCME and field-line audits passed with all 15 projection rejection controls. | `traceability-final.json`, `current-source-audits.log` |

The retained evidence root is `/data/vtenishe/TEST/sep-stage12-upstream-stage14-20261123T172952Z`.
The final native binary SHA256 is
`20a5f2782fd8130b0af1a5ff9aed0ca45a9f79cc859405fba52fb3f5fc8f6a21`.
Rebuilding the final piston-input guard and the matching source tree yielded
the byte-identical executable used by the full native regression. The exact
Make arguments and elapsed time are in the process receipt. ASan and UBSan
ran with leak detection disabled because this execution environment uses
ptrace and the default leak probe aborted.

The first bounded attempt retained an application-local forward declaration
and stale source tests copied from the earlier configured build. Moving the
declaration to the SWCME core and synchronizing the full tracked test/source
closure resolved the ownership and source-audit failures. The current
bounded run repeats the maintained checks. The first sanitizer attempts that
overlapped documentation edits were rejected by the source hash check. The
reported sanitizer results use the final frozen sources. A separate raw
PARKER02 probe lacked its material fixture and returned the same error on the
earlier and new executable. The maintained analytical PARKER01 probe passed
on two ranks with its declared fixture.

## Stages 10–11 complete for the approved scope, 2026-11-23

Stage 10's baseline and capability inventory are complete. Stage 11's common
contract, supported reduced-model physical campaigns and maintained regression
all pass. The reviewed fixtures and test entry points are integrated. Four
matching application builds pass their validation campaigns. The prototype
receipts preserve the before/after fixture evidence.
Earlier dated sections below are historical records, not current build receipts.

The repository is `/data/vtenishe/TEST/AMPS`; the recorded starting HEAD is
`80466e68e37fd776bae10436e66c04cbbc88c4a7`. The durable evidence directory is
`/data/vtenishe/TEST/sep-stages10-11-20261123T030052Z`, also recorded in
`/data/vtenishe/TEST/sep-stages10-11-current.txt`. Its `RESUME_STATE.md` contains
the detailed implementation handoff. Its baseline manifests, patch and
`baseline-repo/` preserve the original dirty checkout. No files have been staged
or committed in this batch. The pre-existing root `Makefile` edits and unrelated
untracked application assets must be preserved.

### Physics and implementation boundaries

- AMPS physical timesteps remain constant. Do not shorten a host step, change
  sampling assumptions, weaken numerical/statistical gates or regenerate
  reference solutions to obtain a PASS.
- The new common material-background interface declares SI/HCI conventions,
  composition, density basis, complete velocity/magnetic gradients, immutable
  owner/interval identity, geometry generation and coverage. Missing mandatory
  values are invalid, rather than invented physical zeros.
- The twelve explicit backend profiles distinguish snapshot exchange, material
  transport and physical downstream support. Only the already supported reduced
  SSE/Parker exterior is qualified for material transport. SWCME1D, SWCME3D,
  coronal-CME and full regional material transport remain explicitly rejected
  where their required physics is not implemented.
- A real defect in the reduced material adapter was fixed: its neutral `Move`
  interface accepted points outside the declared Parker region even though
  sampling rejected those points. It now checks descriptor/region validity at
  entry, every existing RK evaluation and the endpoint. The legacy trajectory,
  equations and integration controls are unchanged. The focused test first
  reported 19 PASS / 1 FAIL, then 20 PASS after the fix.
- Registered native geometry generation zero is valid when explicitly present;
  an absent generation or unregistered owner remains invalid. Public snapshot
  ABI/schema 5 and the canonical seven-member core archive are preserved. The
  new schema-1 codec carries material metadata only and is not a restart image.

### Verified application results before prototype integration

Matching builds are retained as `native-region`, `native-checkpoint-region`,
`native-thread2-region` and `native-thread4-region` under the evidence directory.
Each build completed successfully after recompiling the affected PIC consumers;
copied dependency files were not rewritten to impersonate a rebuild. Maintained
source audits pass. The ordinary executable SHA256 is
`1230472e7037b676e31942f4f17c1b03be1815c09677913513940a1b020b888b`.

| Gate | Actual result | Evidence directory |
| --- | --- | --- |
| Material contract, strict warnings | 20 PASS | `contract-region-strict` |
| Material contract, ASan/UBSan | 20 PASS; leak detection disabled, no leak-coverage claim | `contract-region-sanitizers` |
| Shared material registry | 20 PASS | `shared-material-region` |
| PCLI01–12, two ranks and repeated execution | 12 PASS | `pcli-region` |
| Native integration, 1/2/4/8 ranks | 48 successful jobs covering all 15 required IDs | `native-region-tests` |
| Unsupported backend rejection | 3 PASS with required native rejection exits | `backend-native-region` |
| Material transport campaign | 58 PASS; maximum budget residual 1.071e-15 | `material-region` |
| Checkpoint/threaded campaign | 44 PASS; maximum budget residual 1.467e-15; byte-exact images up to 21,425,968 bytes | `checkpoint-region` |
| Controlled CV01–12 / IV01–06 | 18 PASS | `controlled-region/results` |
| Full 400-step applications, three movers | All three MPI runs exit 0; three original verification gates and eleven corruption controls PASS | `application400-region` |
| Orchestrator / Python harness | 51 / 27 PASS; catalog 67 suites / 1308 cases and traceability PASS | `region-harness-compatibility.json` |

Each full application retains 400 physical steps of 300 s, 357 segments and
sample exposures from 5 through 400. The largest relative budget residual is
2.203e-15 against the unchanged 1e-10 limit. These are actual completed runs,
not extrapolation from a shorter campaign.

MPI is available. The earlier blanket statement that MPI initialization was
blocked was incorrect: a direct `mpiexec -n ... --bind-to none
--output-filename ...` invocation succeeds. Some outer wrappers selected a
restricted execution path and failed before MPI initialization. The retained
SWMF compatibility evidence also contains nine successful MPI phases and nine
successful numerical comparisons. Those historical results establish launcher
availability, not qualification of later source changes. Sequential Python
campaigns use the documented evidence-only `independent_runner.py` to remove
inherited finalized-rank environment state before independent native children.

### Original complete-regression failure and fixture repair

The initial `make -j1 -k test test-controlled-analytical` run exited 2. Source
prerequisites and the controlled comparisons pass, but bare native
`--all-tests` chooses one maximum initialization level for 222 heterogeneous
Routine cases. Its legacy field-line bootstrap reaches the required material
owner guard before callbacks, so the authoritative report records 222 ERROR.
These are not 222 independently evaluated numerical failures. The failed run
and diagnosis are retained in `bounded-region`; no ERROR has been waived.

The roster is 193 cases without that native initialization requirement plus
29 needing specific fixtures: sixteen storage/accessor cases, five existing
reduced CP05 cases, two zero-centerline FTE/Parker cases and six birth-lifecycle
cases. A diagnostic selection of the 193 gives 175 PASS and eighteen explicit
manifest-dependent SKIP; those eighteen separately pass the full controlled
CV/IV campaign. All 222 cases remain required in the proposed isolated driver.

Prototype source is `routine-prototype/AMPS`; its separate build is
`native-routine-prototype`. The seven reviewed C++ files now match the
application checkout and the four new configured builds. The maintained
Python, Make and orchestrator entry points now use the same reviewed fixtures.
The isolated driver preserves exact test IDs, thresholds,
seed derivation and repeat semantics, routes cases to their actual required
fixtures and rejects missing roles, missing cases and native failures.
Storage initialization does not grant production transport capability.

- The first complete prototype run reports **216 PASS / 6 ERROR**, actual exit
  2. The remaining errors are BIRTHN01–06. Results are retained in
  `routine-prototype/full222`.
- Focused prototype FTE/Parker, their seed/repeat checks, twelve storage cases
  and four PNW snapshot-only cases pass. PNW uses its actual SWCME snapshot
  diagnostic and does not admit unsupported moving transport.
- The matching v5 birth campaign completes successfully: **all six stable IDs
  PASS, all 24 native role jobs PASS**, two fresh repetitions on two MPI ranks,
  campaign seed 123. Every assertion count and Cartesian residual is zero.
  BIRTHN01–03 retain the exact 0.0025-s remaining-duration comparison and full
  parent-step negative; BIRTHN04 retains a positive late duration of
  1.1102230246251566e-18 s; BIRTHN05 retains actual interrank transfer and six
  representatives after the exact split. Evidence is
  `routine-prototype/birth-focused-v5-all6`.
- BIRTHN06's v4 ledger and foreign-list failures were caused by the fixture
  omitting the production post-mover `ExchangeFieldLineParticles` phase. With
  that actual migration phase restored in v5, both repetitions pass: sixteen
  genuine source survivors, exactly zero number/birth-energy/energy residuals,
  a successful completed checkpoint, and the intended active-window/pending
  negatives without mutation of particles or the existing destination. No
  production mover, source law, boundary policy or timestep changed.
- Independent review subsequently found a real reporting defect in v5:
  external replicate 1 used the correct distinct random streams, but its
  `test_case_seed` metadata was stamped after restoring replicate-0 context.
  The v6 correction extends the context lifetime through the complete registry
  call; random-stream laws and values are unchanged. Role-specific clock and
  duration wording and aggregate multi-seed reporting are also corrected.
  The v6 campaign now closes these focused provenance gates as well as the
  numerical assertions; the earlier defective reports remain archived.
- The matching v6 all-six/two-repetition/two-rank campaign completes with
  **all six IDs PASS, all 24 native roles PASS, actual launcher exit 0**, with
  strict seed-metadata checks. Its immutable executable SHA256 is
  `df20103f7ec60304422cae3b7d1d7eb706cbe76057d31c3cc0bd3ac42960d35f`;
  evidence is `routine-prototype/birth-focused-v6-all6`. Actual two-rank
  missing-reference and raw-repeat negatives also reject for the intended
  reasons. The same v6 executable then passes **all 222 routine cases** in
  the prototype with launcher exit 0 and no FAIL, SKIP or ERROR. Evidence is
  `routine-prototype/full222-v6`. The final maintained checkout qualification
  is recorded below.
- All five v4 admission controls now pass with actual launcher exit 0. The
  initial multiselection check expected the wrong exit status; the existing CLI
  correctly rejects earlier with exit 1 and its exact singleton-input reason.
  The corrected harness checks that precise exit/reason. Its first failed
  receipt is retained separately; native admission behavior was not weakened.
- Thirteen isolated-driver protocol controls pass, including manifest startup
  override and midrun-mutation rejection. Actual reduced input/event provenance
  and runner identity are explicitly bound; no arbitrary manifest argument may
  override the selected checkpoint fixture.

Birth-lifecycle comparisons use the documented operator splitting: the particle
operator consumes frozen departure geometry/fields, then the material map is
published after readers close. All comparison roles keep the physical parent
step at 0.01 s. The existing controlled diagnostic mover API supplies a 0.0025 s
suboperator reference; this does not change a physical AMPS host timestep or
introduce dense-time production evolution. Repeat role groups require fresh
processes with the existing derived seeds. Checkpoint negatives must fail for
their intended reason after actual geometry/source lifecycle updates.

Independent historical nonpasses are also preserved: the unsupported full
regional MASS-TIME campaign reaches its original 180 s ceiling, and a separate
packaging helper has an existing CLI mismatch. Neither is silently reclassified
as supported physics or a passing gate.

### Final checkout qualification and reboot recovery

The new `native-integrated`, `native-checkpoint-integrated`,
`native-thread2-integrated` and `native-thread4-integrated` builds all exit 0.
Each build recompiles 70 PIC consumers to regenerate dependencies for its own
configured tree. `v6-reviewed-cpp-applied.patch` and the four build receipts
bind the exact matching C++ bytes. Fresh MPI evidence is stored in
`native-integrated-tests`, `material-integrated`, `checkpoint-integrated`,
`backend-native-integrated`, `pcli-integrated` and `application400-integrated`.
The 48 native jobs, 12 CLI cases and three unsupported-backend negatives have
passed. The material contract passes all 20 cases in the strict warning,
ASan/UBSan and shared registry runs. The complete controlled analytical Make
target passes in `controlled-integrated` and the selected real orchestrator
steps pass in `orchestrator-integrated`. The standard bounded Make suite passes
in `bounded-integrated`. `maintained-wiring-applied-files.json` binds the
reviewed Python, Make and orchestrator patch. The current checkpoint collector
passes all 44 roles. An external logging command overflowed the process
argument limit after two threaded roles. Both raw logs are archived and the
matching roles were rerun successfully with bounded process receipts.

The matching requalification results are in the following directories.

| Evidence | Result |
| --- | --- |
| `material-integrated` | 58 PASS with maximum relative budget residual 1.071e-15 |
| `checkpoint-integrated` | 44 PASS with maximum relative budget residual 1.467e-15 and up to 21,425,968 exactly matched checkpoint bytes |
| `application400-integrated` | All three application exits and independent verifications pass. Each run completes 400 steps at 300 s, 357 sampling segments and exposures from 5 through 400. The largest budget residual is 2.203e-15 against 1e-10. All eleven corruption controls pass. |
| `orchestrator-integrated` | Ten PASS at two ranks, comprising all four PNW and six BIRTH native cases |
| `birth-repeat-integrated` | Six BIRTH cases and all 24 two-rank role jobs PASS with exact campaign-123 seed metadata across two fresh repetitions |
| `selected-cp05-integrated` | `make test-case CASE=CP05C01` passes and exports the actual JSON/JUnit records |
| `controlled-integrated` | `make test-controlled-analytical` exits 0. Every CV01–12 and IV01–06 comparison passes. |
| `bounded-integrated` | `make test` exits 0. All source prerequisites, exactly 222 SEP Routine cases, and all four embedded SWCME Routine cases pass. The SEP and SWCME reports each contain zero FAIL, SKIP or ERROR. |

No additional physical-model decision is needed to complete this bounded
stage-10/11 batch. Stage 10's exact audit, twelve-profile matrix and open
decision records are established. The final evidence audit in
`stage10-11-qualification.json` verifies all 222 maintained process receipts,
the full source and fixture identities, and the four configured executable
hashes. The full-regional backend remains unsupported and its original 180 s
timeout remains recorded. Physics development for the additional SWCME,
coronal and full regional profiles belongs to the later stages.

The completed agent handoffs are `field_line_scope_gate` (isolated driver and native
initialization), `material_contract_review` (birth fixtures), and
`threaded_checkpoint_gate` (independent review). Agent/tool process handles are
ephemeral. Their handoff files are
`routine-prototype/FIELD_AGENT_RESUME.md` and
`routine-prototype/BIRTH_AGENT_RESUME.md` in the evidence directory.

The installed Codex CLI supports resuming this exact session after reboot:

```sh
cd /data/vtenishe/TEST
codex resume 01a1fa84-5ac6-74c3-8297-995ef2a4c6db
```

After resuming, request: "Read `AMPS/srcSEP/STATUS.md` and
`sep-stages10-11-20261123T030052Z/RESUME_STATE.md` and inspect the current
checkout and completed stage 10–11 receipts. Preserve the fixed physical
timestep and all validation gates when continuing SEP work."

The session transcript is retained under
`/home/vtenishe/.codex/sessions/2026/11/20/` with this session UUID. Preserve that
home-directory session store as well as `/data/vtenishe/TEST`. A reboot stops
running MPI tests and agents; it does not turn partial output into a completed
PASS. Inspect existing receipts, verify source/binary provenance, and restart
unfinished runs in fresh evidence directories. If the CLI session record is
unavailable, start `codex` in `/data/vtenishe/TEST` and give the same handoff
instruction. Do not discard the dirty checkout or treat old process IDs as live.

## Rebase conflict resolution, 2026-11-17

The user-initiated rebase applies `7984c03ac5d4aaa6f9d6e7c7b4b189716effc798`
onto upstream `6bd40eacde14b810a199151c1c884513c7fe7cc9`. The two conflicts
in `src/meshAMR/cut_cell.hpp` and `src/meshAMR/meshAMRgeneric.h` contain only
the four whitespace cleanups recorded below. Both are resolved using the
exact upstream files. The automatically merged `MakefileTest/Table` also
duplicated four core campaign registrations already present upstream;
removing those exact duplicate stanzas restores the exact upstream table.
The SEP hooks in `src/pic/pic.h` and `srcSEP/BoundaryInjection.cpp` remain
byte-identical to the replayed commit. No numerical algorithm changes.

The existing table-parser suite passes **4/4**; the complete parsed registry
matches upstream (**162** entries, including existing host-selector variants).
Each affected core campaign occurs twice in the saved failed-merge table and
once after resolution. The broader native/core campaigns are not rerun for
these whitespace/registration changes. Checks, saved conflict stages and
the original index are in `/tmp/sep-rebase-conflicts.j5ge1br4`; see
[CORE_UPSTREAM_INTEGRATION.md](CORE_UPSTREAM_INTEGRATION.md) for the command.
The conflicts are marked resolved, but the rebase is left paused in accordance
with the user's instruction not to create commits. The following integration
and executable records describe the earlier `74974c2` integration, not a
fresh qualification of the newer rebase target.

## Upstream core integration completed

The user requested integration of the major upstream core update, with maximum
reuse of upstream implementations and preservation of previously passing core
tests. Local base: `c65494f5a6eff5988136db181abd3750b7cec8a7`.
The verified `origin/master` target is
`74974c2b2fc1b4cf09a73c320064a22370c0ca94`.

The dirty local source and proposal files are backed up before any integration
in `/tmp/srcsep-upstream-merge.1q31gpks` (264 files plus a binary Git diff).
The upstream source and clean three-way candidate were verified in isolated
checkouts. Complete unchanged-upstream and merged-source `CORE-*` campaigns each
select 51 suites / 1,085 cases with identical verified tools, fixtures and
independently built dependency archives. Initial sandbox MPI and
missing-private-SHARE attempts are archived as setup failures, not physical
regressions. The corrected campaigns ran outside the socket-restricted
sandbox. New upstream native core campaigns and the SEP build used separate
private checkouts. No build11 PASS is evidence for this new upstream core;
the complete core PASS-preservation gate now passes. Existing user changes
and unrelated application files are preserved.
The clean 65-path upstream candidate, one authenticated required external
test fixture, one retained-local compatibility amendment, source hashes and
acceptance gates are described in
[CORE_UPSTREAM_INTEGRATION.md](CORE_UPSTREAM_INTEGRATION.md).

Focused progress: the principal native PIC owner passes **95/95** cases in
both pristine and merged trees. The new upstream tetrahedral cut-cell matrix
passes **22/22** launches, **184** assertions and **11/11** exact one/four-rank
cell-file comparisons on the merged tree. All seven shell/specular surface-mover
launches pass, including both exact one/four-rank digest comparisons. All four
new upstream campaigns now pass **32/32** expected launch outcomes, **578/578**
assertions and **13/13** exact rank comparisons; the gas profile passes 310
checks and both missing-input modes reject with the required diagnostics.
All 327 copied source files remain unchanged in its final audit. The complete
core comparison subsequently passes after the compatibility amendment below.

The isolated merged-core SEP build succeeds, archived SHA256
`cc6ec6b7be9a23636eab85b94aded66a63e1c41465d4994f38e37f6568900f72`.
Its actual two-rank combined regression passes **121/121**, HOST01–03 **3/3**,
RADIUSN01–02 **2/2**, fresh-process CP05F01–03 **3/3**, and PNW01–04 **4/4**
at each of N=128 and N=129. Native CLI passes **9/9**; production CLI software
retains **18 PASS / 2 explicit SKIP**. Separate checkpoint process pairs have
identical final artifacts. Reports are under
`/tmp/srcsep-upstream-merge.1q31gpks/sep-evidence-merged`; its independent
audit passes. The two production/SWMF qualification SKIPs remain open.

The completed full-core comparison exposed a local shared-header compatibility
defect: the optional test-ID field broke an existing two-field aggregate under
`-Werror`. The original merged receipt retains its 97 reduced-owner ERRORs;
no physical assertion was relabelled. An explicit empty member initializer
preserves the upstream application unchanged. Strict fail-before/pass-after
compile and layout/default checks pass. Fresh retries of only the two affected
owners execute 240 cases (153 PASS / 87 SKIP / no FAIL or ERROR).

The reconciled complete core result is **843 PASS / 1 FAIL / 240 SKIP / 1 ERROR**,
exactly matching pristine upstream and the historical 843-PASS identity set.
There are no missing cases, new nonpasses or changed statuses. The two existing
nonpasses are strict incomplete coverage and the 180-second CME refinement
ceiling. Raw full receipts, scoped retry provenance and source/dependency
identity checks remain archived. The post-amendment SEP executable SHA256 is
`13dd767b86ed65174af628cba6f70a875a1b486c914bbc4802452ce89e6bf1e1`;
its generated configuration is unchanged and all nine native/CLI/restart/
spectral campaigns pass. An independent post-amendment audit also passes.
The accepted 67-path source payload is now published and the rebuilt workspace
executable passes the same gates, as recorded at the end of this file.

## Previous verified milestone (before upstream integration)

**Build11 passes the bounded native regression. The complete production and
physical-validation plan remains open.** These results use the same archived
executable. Component, host, radius and restart campaigns use two MPI ranks;
the CLI campaigns also include fresh-process and source checks:

| Gate | Latest result | Scope |
|---|---|---|
| Combined native regression | **121 PASS / 0 FAIL / 0 SKIP / 0 ERROR** | Controlled components and existing native seams; includes the five source-epoch cases and material numerical repairs. |
| Actual host/PIC driver | **HOST01–03: 3/3 PASS** | Two real steps and eight first-birth moves per mover case; fixed analytic diagnostic. |
| Translated provider radius | **RADIUSN01–02: 2/2 PASS** | Actual initialization and scalar/library coefficient paths; unknown origins remain unavailable. |
| Separate-process restart | **CP05F01–03: 3/3 PASS** | Separate write/resume MPI jobs, byte-identical final artifacts; fixed analytic geometry, same rank count/ownership. |
| Native test CLI | **9/9 PASS** | Applied seed/repeat/reporting and failure propagation. |
| Production CLI software | **18 PASS / 2 explicit SKIP** | Post-allocation production evolution and actual coupled SWMF execution remain unqualified. |

The largest remaining development items are actual native material-grid/ALE
evolution, positive-energy joint particle/wave publication with consistent
stochastic hazards, the Maxwell–Jüttner gyrotropic source bridge, live
four-spectrum restart and broader MPI/thread qualification. Equivalent-input
AMPS/M-FLAMPA experiments, full SWMF replay and instrument-aware observational
validation are not complete. Reflection/cascade remain disabled for the first
qualification case; their original requirements remain open.

The finite-amplitude study has **31 numerically resolved / 5 phase-unresolved
cases out of 36**. No physical accuracy tolerance or production closure limit
has been selected. Component PASS results do not resolve those physical inputs.

## Scientific decisions adopted

- Exactly three field-line movers: `parker`, `fte-dmumu`, and `fte-mfp`.
- Local wave storage is magnetic fluctuation energy. The user selected standard
  BATSRUS imports: raw total wave energy density converts by a factor of one
  half to the local magnetic-energy view. Spectral entries are joules
  integrated over each bin; divide by volume for J/m³. The conversion is
  `deltaB² = 2*mu0*W_B`.
- Local `+`/`-` propagation is along/opposite **B**, separately from geometric
  field-line orientation. The inspected standard-energy SWMF producer maps Wave1 along B and Wave2
  opposite B; arbitrary exports/representatives still need their exact mode and
  energy/composition contract. See the source audit linked below.
- Adopt the small-amplitude nondispersive MHD Alfvén closure, with equal
  magnetic/kinetic wave energies and an explicit prescribed-background energy
  account until plasma feedback exists. No numerical domain limits have been
  adopted.
- Both focused movers must use the same actual spectrum-derived joint
  pitch/momentum law. Preserve finite-band resonance gaps; report infinite or
  undefined derived mean free paths where appropriate.
- Reuse the existing initializer. Begin each branch with equal L/R energies,
  then evolve all four independently. Existing logarithmic k values are bin
  centers, with half-logarithmic outer edges.
- Continuously supply the initial **magnetic energy density per bin** on each
  incoming spatial characteristic, determined relative to grid motion. Let
  outgoing waves leave. At spectral edges supply zero incoming power and keep
  outgoing energy/action in a distinct external spectral account.
- Disable reflection and cascade for the first qualification case. Their full
  original-plan requirements remain open pending additional physical closures.
- Use a **material magnetic tube** for that case: vertices move with plasma U
  and particle coordinates use motion relative to the moving grid. Do not add
  the full U convection again in a material coordinate.
- Replace unqualified thermal injection with a drifting relativistic
  **Maxwell–Jüttner flux** distribution and verify its low-temperature Maxwellian
  limit. The full-particle material-plane kernel now exists; its native
  gyrotropic source reduction remains pending.
- Support corrected-model checkpoints only.
- The dispersion study uses explicitly declared parallel proton/electron
  Maxwellian cases. Report error curves; proposed 1%, 5%, and 10% contour labels
  do not select accepted physical tolerances.
- 2026-11-28: constrained jump approximation on weighted native particles,
  with the phase-population system as its reference; continuum QLT budgets
  with per-particle residual-hazard clocks; the Stage 12 SWCME1D `SHOCK_ONLY`
  background for the first coupled case; the legacy two-branch model
  maintained for cross-model validation. See the dated section at the top
  of this file.

## Implemented and verified portions

Rows retain evidence from their recorded builds. A new source revision does
not inherit a PASS merely because the preceding build passed a related test.

| Area | Implemented behavior | Evidence and limits |
|---|---|---|
| Persistent randomness | Versioned operator streams, cached normal state, source event identities, MFP residual hazard and split lineage | `RNG01`–`RNG10` source gates pass. Native source/population seams have separate tests; full decomposition/thread qualification remains open. |
| Provider derivatives | Explicit radial/tensor gradients; no temporal-density-only divergence or projected-velocity substitute for strain | Native `CP03G01`–`CP03G04`, `FTE01`, `PARKER01` pass. Missing SWMF gradients and FULL_ICME thermodynamics reject explicitly. |
| Wave normalization | Common `2*mu0*W_B` amplitude conversion, relativistic gyrofrequency, polarity handling; corrected one-helicity and balanced Jokipii prefactors | Independent `RWN01`/`RWN02` Lorentz/Kubo regressions pass. Two-rank normalization/value campaign: 14 PASS. No tolerance relaxation. |
| Population control | Actual PIC exact splitting preserves parent history; children get new identities/streams. Positive-weight resampling retains existing phase points and declared relativistic/pitch moments | Two-rank native `CRS01`–`CRS10` + `POPN01`–`POPN03`: 13 PASS. Distribution changes and unconstrained moments remain explicit. |
| Joint collision kernel | Conservative four-polarization, finite-band pitch/momentum operator; fixed-wave event history and independent PDE refinement | `RC01`–`RC06` source gates pass. Full PIC particle/wave transactions are not implemented or qualified. |
| Four-spectrum authority | Immutable value owner, exact bin integrals, dynamic native diagnostic shape, collective staging/readback/restore readiness | `PWS01`–`PWS08` source gates pass. `PNW01`–`PNW04`: 4 PASS at N=128 on one rank, 4 PASS at N=128 on two ranks, 4 PASS at N=129 on two ranks. Global production startup/evolution remains disabled. |
| Wave initialization | Collective validation/staging replaces malformed-B/geometry/profile fallbacks and partial writes | Native `PNW04` passes. Further whole-state geometry-cache transaction qualification remains open. |
| Analytic startup | Existing analytic current/previous density law now installs in shared startup before particle reads or test return | Fixed the actual CP05 zero-density failure. Current checkpoint continuation now passes on one and two ranks. |
| Physics checkpoint, current verified scope | Actual attached PIC particles, RNG/source history, fixed analytic geometry, native wave arrays/private caches and physics clock; staged atomic load | `CP05C01`–`CP05C04`: earlier one/two-rank gates pass; build 6 additionally passes all four transport-schema-4/hardened cases on two ranks, using same-process save/load. Inner checkpoint schema 4 explicitly encodes XYZ and validates decoded position/hazard consistency; build8 CP05C01–05 and fresh CP05F01–03 pass on two ranks. Build 7 (inner schema 3) adds actual flux-table persistence and passes CP05C01–05 plus CP05F01–03 in separate two-rank process pairs, with byte-identical uninterrupted/resumed final artifacts. Same rank count/ownership only; output continuation and live four-spectrum codec are unsupported. |
| Source boundary safeguards | Unsupported Cartesian/thermal paths reject before particle/source RNG mutation; generic Maxwellian geometry/initial owner fixes | Two-rank `SOURCE01`/`SOURCE02`: 2 PASS. This does **not** qualify the Maxwellian sampler, physical frame, birth timing or crossing behavior. |
| Test CLI | Applied seed/repeat selection, reports, per-rank evidence, failure propagation and bounded unsupported-repeat handling | Build 6: native MPI campaign 9/9 PASS; production software suite 18 PASS and 2 explicit qualification SKIPs. PCLI11 production advancement/PCLI12 actual SWMF execution remain open. |
| Frozen-wave transaction staging | Stable accepted event/phase/weight/provenance validation, deterministic all-bin budgets and representable wave transfers; no public commit | FCT01–08 strict/ASan/UBSan and two-rank build-6 callbacks: 8 PASS. Encoded particle-energy follow-up passes FCT01–09 source tests and two-rank native build-6c callbacks (9/9). Native coupled publication/rates remain unqualified. |
| Birth-time value layer | Explicit immutable driver window, positive remaining birth duration, late-time rounding safeguards, actual clock-policy preflight and atomic staged consumption | `BIRTH01`–`BIRTH08`: 8 PASS with ASan/UBSan; related RNG 10/10 and snapshot/clock source gates pass. Build 6b BIRTHN01–06: 6 PASS on one rank and 6 PASS on two ranks, including actual mover, clone/split/migration and unfinished-checkpoint rejection. |
| Warm-plasma reference | Independent complex parallel Maxwellian dispersion, precision/continuation/isolation checks and reproducible archived plotting | Mathematical/protocol tests: 19 PASS plus independent review. Controlled support scan: 231 resolved / 29 right-branch unresolved roots. No production cutoffs or amplitude qualification. |
| Controlled four-spectrum WKB | Staged signed reservoirs, work/ray transport, side/cap pressure-work ledger and exact binary64 external accounts; no native publication | WKB01–08 strict/ASan/UBSan: 8 PASS on the pinned source revision; independent exact-rational accumulator review: 2,007 vectors PASS. Build 7 also passes all eight callbacks on two MPI ranks. Actual native moving-tube publication remains pending. |
| Maxwell–Jüttner flux | Exact full-particle material-plane rate and gamma-mixture sampler; declared rest/simulation momenta, staged keyed randomness | Build-7 MJ01–06 passed before independent review exposed cold-boost encoded-crossing loss and high-Gamma conditioning defects. The expanded source gates and build8 MJ01–06 now pass with explicit resolution rejection and unchanged RNG/output; native injection remains disabled. |
| Numerical M-FLAMPA baseline | Pinned upstream source/dependency build and exact upstream `test_mflampa` experiment against already-local references | Two-rank solver and upstream DiffNum exit 0; 33 output blocks / 75 checks pass. This establishes the upstream regression baseline, not AMPS equivalence or observations. |

## Implementation history and outstanding integration

1. **Native birth bookkeeping passed:** schema 4 and BIRTHN01–06 pass on one
   and two ranks after the explicit later-epoch fixture correction. Keep the
   original build-6 duplicate-publication failure archived. An actual full
   PIC::TimeStep/host-driver smoke test subsequently passes build11 HOST01–03
   on two ranks. Physically qualified thermal/moving source paths remain open.
2. **Checkpoint persistence:** schema-4 decoded B/U/n/Alfvén and CRC-valid
   malformed/pending-state rejection pass all four native CP05 cases on two
   ranks. Geometric flux-registry persistence, opaque callback rejection,
   CP05C05, FLCP01–04 and paired CP05F01–03 pass build 7 on two ranks.
   Each fresh case uses separate write/resume MPI jobs and requires identical
   final checkpoint bytes. CRC-valid derived-position and strict hazard
   validation subsequently pass build8, including all three fresh-process pairs.
3. **Four-state authority guards:** integrated legacy wave writers now reject
   a live four-state owner in source. Current build8 PNW01–04 pass on two
   ranks at both N=128 and N=129; complete global-owner production integration
   remains pending.
   Full four-state checkpoint serialization remains explicitly unsupported.
4. **Controlled wave transport:** the adopted signed-characteristic reservoirs,
   spatial/spectral accounts and ideal-MHD WKB work/ray equations now pass their
   eight controlled source cases and all eight native-selectable callbacks
   in build 7 on two ranks.
   Actual native material geometry/provider motion and coupled publication are
   not implemented or inferred from those fixtures.
5. **Runner isolation corrected:** native `run_tests.py` used the source directory as its
   working directory and wrote `PT` diagnostics there. Native execution
   now uses artifact-owned working directories with preserved input-path
   semantics and verified isolation. This work's generated PT logs are archived in
   `/tmp/srcsep-development.AilCx1/native-runner-source-output`; the initially
   clean tracked log has been restored. Source-only Make execution keeps its
   source cwd.
   Focused tooling regressions now pass: Python runner 27/27, orchestrator
   28/28, paired-process harness 3/3, actual two-rank CLIEX01 seed/repeat execution and serial CV02 with
   its independent reference. Broader native suites must use the fixed runner.
6. **Frozen-wave transactions:** a prepare-only neutral component validates
   stable-keyed weighted proposals, preflights every
   bin budget and stages particle/wave changes with signed ledgers. It does not
   publish native state or establish an exact coupled competing-hazard process.
   Build-6 FCT01–08 pass on two ranks. The expanded FCT01–09 source revision
   now checks actual encoded particle energy with a stable difference formula,
   separate particle/wave roundoff and sub-resolution rejection; strict
   ASan/UBSan passes 9/9 with unchanged input hashes, and two-rank build-6c
   native callbacks also pass 9/9. The combined native regression passes 74/74.
7. **Independent position/thermal review:** independent review found that old mover commits left
   PB::X stale relative to the field-line coordinate. New BIRTHN01–04 controls
   independently check those views and invalid-geometry atomicity. MJ05 exposed an encoded cold-boost crossing that became outgoing after
   binary64 storage. The fixes now reject unresolved encoded crossings and
   ill-conditioned high-Gamma arithmetic; all expanded BIRTHN and MJ cases
   pass build8 on two ranks.
   Build 7a captures test-only changes before the production corrections;
   native fail-before is 7 PASS / 5 FAIL, exit 1, no ERROR. The failures are
   BIRTHN01–04 and MJ05. The analytic ARBN01 check also exposes missing
   previous B/U. ARBN02 uncovered a separate fatal geometry-builder/full-run
   validator mismatch; a nonfatal fixture now preserves that failure and a
   geometry-only API validation repair now passes build8 ARB01–06 and
   ARBN01–04, including rank-specific bad-input collective rollback and
   mover-independent background identity. Build 7c makes
   that fixture nonfatal and returns the expected 0 PASS / 2 FAIL, exit 1,
   no ERROR; build 7b retains the original fatal failure diagnosis.
8. **Material kinematics:** the neutral Cauchy/Nanson and global-affine
   cap/side GCL kernel passes six source cases, including exact curved
   toroidal reference integrals and explicitly measured quadrature error.
   Final hash-pinned strict/ASan-memory/UBSan checks pass 6/6; native factory
   execution also passes build8 MTG01–06. Subsequent independent extreme-shear
   review exposes loss of a small nonzero flux after binary64 narrowing; the expanded
   MTG06 regression fails before the fix (5 PASS / 1 FAIL) and all six now
   pass with certified signed-dot comparisons of reference, wide and stored
   B/area. An independent exact-rational review passes 2,000 cases, including
   334 accepted states and 66 accepted exact-zero fluxes; accepted nonzero
   flux errors stay below the declared numerical bound. Curved fixture mass
   now matches its explicit nonuniform-density integral (1.06e-20 kg).
   Material-only build9 links successfully, SHA256
   `ae18e39ca7169943734ea2be4f53f4c99b4f608e2bd3aac3b8bd4f3dd0b486b6`.
   It passes all **31/31** MTG/WKB/transaction/value callbacks on two ranks,
   including the expanded encoded-flux and rounding-mode controls. LeakSanitizer detection
   is disabled and is not claimed. No
   native material remap or particle/wave joint commit is inferred.
9. **Standard BATSRUS view:** user-selected total-to-magnetic conversion and
   along/opposite-B mapping are implemented as an immutable read-only
   adapter with explicit producer provenance. Source SBW01–05 and native
   SBWN01–02 now pass build8. No imported L/R or composition is
   invented; full provider execution remains unqualified.
10. Add detailed physics/units/ownership/numerical/failure comments to all new
   code and reconcile its relevant Markdown documentation. This is a standing
   user requirement, not a final cleanup substitute.

## Current verification record

**Build 8 linked successfully** from a pinned 162-file native-source/build-copy
manifest plus 23 canonical shared-source hashes. It includes corrected X and
checkpoint inner schema 4, expanded MJ resolution controls, ARB01–06 /
ARBN01–04 collective startup/identity checks, MTG01–06 and SBW01–05 /
SBWN01–02 read-only BATSRUS views. Source gates pass; native results are from the actual build8 execution,
not inherited from build7. Its SHA256 is `049a1959918dd154e5a81d75ed7ebb18a57764f29c09c3917c81b4068f9c58eb`.
The archived `amps.build8` binary passes the combined two-rank native
regression **116/116**, all three separate-process checkpoint pairs **3/3**,
native CLI **9/9**, and production CLI software **18 PASS / 2 explicit SKIP**.
All child jobs exit 0. The two SKIPs are post-allocation production evolution
and actual coupled SWMF execution; neither is counted as qualified. The
independent strict paired-process reader also passes all three cases after
rehashing the archived binary and reading all six native child reports and
actual continuation artifacts.

The combined two-rank build-6c regression passes **74/74**, exit 0, with no
FAIL, ERROR or SKIP. It includes birth windows, same-process checkpoints,
source safeguards, native population control, RNG, provider derivatives,
mover fixtures, wave normalization, four-state values, joint collision and
prepare-only transactions. Report:
`/tmp/srcsep-development.AilCx1/combined-mpi-build6c/srcsep-tests.json`.
This remains controlled/component evidence, not full material-tube production
evolution or observational qualification.

The earlier **test-only build 7c** has SHA256
`3e821fd1eb7275d4dab3d1d8a687928ad95ee59782458539790b37e3b1a1831f`.
It preserves the two clean analytic fail-before results. It does not contain
the subsequent fixes. Build **7** succeeds with `make -j4 amps`, with SHA256
`ecde38fd9dbb07228c36d74620d65ba7fe467ed79ecd98c2c9b4ca5c66cbff43`.
Its new-kernel/flux/checkpoint campaign passes **23/23** on two ranks; paired
fresh-process checkpoint continuation passes **3/3** across all three movers.
The first invocation used the Python alias as a native group and rejected the
unknown selector before initialization; corrected native `flux-checkpoint`
selection passes. Reports are in `new-kernels-mpi-build7-corrected-selector`
and `fresh-checkpoint-build7` under the evidence root. Build **7a** adds only
the independent position and thermal negative controls, SHA256
`0158318da83901e45157fb21a960dd2cfa8027c4b31ff5aedd1781ebf703c998`;
its fail-before gate returns the expected 7 PASS / 5 FAIL, exit 1, no ERROR. Build 6c retains SHA256
`4759f4aa39139591a0d70c3131d9d89e7a1c8ba4e58be17666630cd617d10ca4`.
Authoritative sources have subsequent changes; this binary is not evidence for
those unbuilt changes. Configured build copies preserve generated AMPS macros.
Build 6 uses a pinned 120-file source/build-copy manifest, including schema 4,
birth-native fixtures and initial frozen-wave staging. Its first birth runtime
gate returned 1 PASS / 5 ERROR on each rank layout.
Build 6b changes only the birth fixture's static epoch setup; corrected reruns
pass 6/6 on one rank and 6/6 on two ranks without changing snapshot invariants. Build 6c adds only the three FCT files for encoded particle energy/roundoff;
its nine transaction cases pass on two ranks. The combined two-rank regression
passes 74/74. Build 6b retains hash
`4c0472f3b2d83ea314d4329e45c3277e558b83c22a2cda9fe950410fb84be0bb`.
Build 6's original hash is
`4052d211343e4c714a5316c67e6f21c89748fdd30cd5aa083c2a8c44269ce0ac`.
The previous build-5 binary hash is
`ab9fb5608b437205adf0b208f0b29d60ecc23f685179f3d053c7eef84fc90916`;
those reports retain their original identity.

Current evidence is outside the source tree:

- `/tmp/srcsep-development.AilCx1/`: native source manifests, build logs,
  normalization, population, checkpoint, source and PNW reports.
- `/tmp/srcsep-validation-audit-y17wx199/`: MPI CLI results and independent
  warm-solver/provenance review.
- `/tmp/srcsep-warm-source-pinned/protocol.json`: reproducible study bundle,
  archived source/input hashes, resolved/unresolved coverage and plots.

These `/tmp` paths are session-local evidence, not a durable release archive.
Use the source-owned commands in [test/README.md](test/README.md) and
[the study README](validation/physics/README.md) to reproduce them. No release,
commit, push or observational qualification is claimed.

The bounded sanitizer aggregate passed its physics callbacks but then exposed
a source ownership assertion: a checkpoint test cleanup introduced a second
queue flush. Cleanup now asserts an empty queue; production retains the sole
flush owner. The focused WP31–WP41 rerun passes. The following documentation
gate then found generated Python bytecode; this work's cache was removed and
the documentation/warning/sanitizer gate now passes (optional STATIC01 skips
because this compiler does not advertise `-fanalyzer`). The same focused run
passes BIRTH 7/7 and warm mathematical/protocol 19/19. Keep these diagnoses distinct from
physical test failures and retain their original logs.

## Open scientific and original-plan requirements

- Select physical accuracy limits only after the requested numerical,
  finite-amplitude Lorentz and thermal-dispersion evidence supports them.
  High-k unresolved roots stay unresolved; no automatic support truncation.
- Complete native joint particle/wave evolution, finite-bin energy budgets,
  competing-hazard consistency and atomic positive-energy transactions.
- Establish the actual background/tube/ALE contract. Prescribed profiles do
  not automatically satisfy ideal-MHD wave work. The configured finite-source-
  radius Parker winding with purely radial U has a nonzero ideal-induction
  residual if B is held static (derived in the material staging document);
  the startup-history repair does not qualify it as an evolved material field.
- The analytic origin/speed, list-velocity ownership, static B/U/n histories,
  collective startup rollback and background-identity repairs pass source and
  build8 two-rank native gates.
  The subsequent provider-radius repair now passes build11 RADIUSN01–02 on
  two ranks, exercising both scalar and library paths with a translated origin.
  Unknown imported origins still return an explicit unavailable status.
- Complete the adopted Maxwell–Jüttner source bridge: proper density/field
  mapping, guiding-center cap flux, event counts and actual driver timing.
  The full-particle kernel is verified, but no truncated/resampled classical
  sampler or unproved gyroaveraged projection substitutes for that bridge.
- Extend actual PIC::TimeStep/source-driver qualification. Build11 HOST01–03
  pass the controlled two-step fixed-analytic cases through the real host
  driver; explicit source-epoch queries and completed shock/cache geometry
  correct the clean build10a failures. The compiled global time counter is ON;
  counter-OFF native execution, moving/thermal sources and additional ownership
  layouts remain unqualified. The core field-line manager's local-AMR/global-dt
  concern did not fail in these cases and has not received a speculative patch.
- Qualify live-four-state restart, supported MPI/thread layouts, migration,
  moving geometry, full manufactured evolution and the original IV06 coupling.
- The fixed-line API now passes separate-process continuation with explicit
  persisted flux caches. Qualify actual production resume entry points and
  decoded Cartesian-position/hazard consistency now passes build8; the
  live-four-state codec and output continuation remain unsupported.
- Remove inferred isotope metadata from adapters or require an explicit
  species source. The legacy nearest-mass/proton nucleon estimate is not a
  governing isotope contract; the parallel-diffusion adapter correctly keeps
  unavailable per-nucleon input unsupported.
- Complete equivalent-input numerical M-FLAMPA comparisons, actual SWMF replay,
  instrument-aware observations, untouched event cohorts and independent
  clean-checkout reproduction. The pinned upstream numerical M-FLAMPA regression now passes against
  those local references; it does not establish an equivalent AMPS experiment.

Consult [WAVE_EVOLUTION_CONTRACT_REVIEW.md](validation/physics/WAVE_EVOLUTION_CONTRACT_REVIEW.md)
for the governing wave-action/work equations, flux conventions and remaining
physical questions. No missing physical input is to be replaced by an assumption.
The source-owned [material staging design](validation/physics/MATERIAL_TUBE_WKB_STAGING.md)
and [Maxwell–Jüttner flux design](validation/physics/MAXWELL_JUTTNER_FLUX_DESIGN.md)
separate proposed native interfaces and unresolved reduction contracts from
implemented code.

The [SWMF producer audit](validation/physics/SWMF_FIELD_LINE_CONTRACT_AUDIT.md)
records the exact conditional branch mapping and distinguishes live PT Kelvin
input from archived MFLAMPA keV temperature. The user selected standard
BATSRUS total-energy exports and explicit division by two for the magnetic
view. That bounded read-only adapter passes build8; arbitrary producer and
composition contracts and full imported-provider qualification remain open. None of
these source findings enables unqualified import physics.

Build8 four-spectrum native ownership also passes PNW01–04 at N=128 and
N=129 on two ranks (4/4 each), with separate retained reports. These are
dynamic-storage/ownership gates, not global production evolution.

The earlier **build9** is a material-only three-file delta over
build8, with its own captured source changes and archived `amps.build9`.
The expanded material plus related native gate passes 31/31, exit 0, no SKIP.
Build8 remains independently archived and its 116-case/three-pair evidence
retains that exact source point.

The finite-amplitude closure study is archived as a separate prescribed-
circular-wave Lorentz experiment. It compares finite-time response with an
independent unperturbed-orbit reference, separates orbit/phase/k-mixture
refinement and preserves undefined relative error at zero response. It will
not label coherent-mode variance as Markov diffusion or select production
limits from these incomplete physical checks.

Build10 is a test-only six-file delta over build9: isolated HOST01–03 and
RADIUSN01 factories plus native registry/Make wiring and process exclusivity.
Its archived binary SHA256 is
`44206ff58475b7673d2ea9a7029436e41f8c6e898fd5d37d7cc00d0af86ecfbf`.
No source-epoch or radius-provider fix is included in that executable. Initial
harness failures are retained; build10a below provides clean fail-before results.

Build10a is the corrected **test-only** loader/trace delta, SHA256
`f44093105797048e8fc58db1f2ebfa8654d9e3ba8ceb29c9a76eaee3593714ac`.
It retains old physical producers. Clean native fail-before now executes
RADIUSN01/RADIUSN02 (both FAIL) and HOST01–03 (all FAIL), all on two ranks
with actual structured results and exit1. HOST cases each complete two real
PIC steps/eight first-birth moves, exposing only source X/coordinate mismatch
and lagged end-shock/cache endpoints. No core AMR/global-dt failure occurred;
no speculative core fix is made. Earlier input/trace harness failures remain
archived separately and are not counted as physical defect evidence.

Finite-amplitude response v2 now retains36controlled rows:31numerically
resolved and5phase-unresolved, using unchanged physical inputs, execution
code and numerical criteria with finer orbit/phase axes. All31,457,280updates
are archived with immutable parent lineage. Independent review passes the
lineage/coverage/error-account and Lorentz-oracle checks. These are conditional
convergence estimates: combined uncertainty/full response reaches6.13% in
one resolved case, and near-zero relative contrasts remain undefined. No
Markov scattering rate or production limit is inferred. The detailed record
is in `validation/studies/weak_alfven_domain.json`.

Build11 links from175captured native files plus23canonical source hashes,
SHA256 `82b824f27668b3cbb19161e6c6b1fe2c1b3d5ee17345cd3056a3459174994744`.
It includes source epoch/known-S fixes, ASE01–05, both provider-radius routes
and the tagged immutable startup loader. Actual **HOST01–03 pass 3/3** and
**RADIUSN01–02 pass 2/2**, all on two ranks against the archived `amps.build11`,
with native child exit 0 and retained structured reports. Each HOST case
executes two real host/PIC steps and records eight first-birth moves across
immutable per-rank traces. The radius cases exercise the actual translated
analytic initializer and both scalar and library coefficient paths. The
build10a failures remain archived as fail-before evidence. Reports:
`/tmp/srcsep-development.AilCx1/host-postfix-build11/summary.json`,
`radius-postfix-build11/summary.json`, and
`radius-library-postfix-build11/summary.json` under that same evidence root.
No core global-dt or counter-OFF native qualification is claimed. The combined
regression now passes **121/121**, exit 0, with no FAIL, SKIP or ERROR. All
three separate-process checkpoint pairs pass with byte-identical final
artifacts and all six native child jobs exit 0. Native CLI passes **9/9**;
production CLI software reports **18 PASS / 2 explicit SKIP**, exit 0. The
SKIPs remain post-allocation production evolution and actual coupled SWMF
execution. Their reports are in `combined-mpi-build11`,
`fresh-checkpoint-build11`, `native-cli-build11` and
`native-production-cli-build11` under the same evidence root. A post-gate
identity check rehashes all 175 native sources/build copies and 23 shared
sources (373 checks), with no mismatch. These records supersede the pending
build11 status without assigning production qualification to component tests.

## Published workspace build after core integration

All 67 reviewed delivery paths are now applied, including the required exact
external test fixture and the optional-context compatibility amendment.
`publication.json` under the integration evidence root binds every delivered
hash to the accepted candidate; `.git` index/refs remain unchanged. The source
backup is `pre-publication-core-backup`. The old generated build is archived as
`build.before-core-74974c2-20261117T223520Z` in this workspace, with settings and
the previous executable backed up in `workspace-pre-rebuild-backup` under the
evidence root.

The standard existing application selector was refreshed and `make -j16 amps`
passes. All existing `.amps.conf` settings, the original user Makefile/linker
edit and the compile-time profile are preserved. The actual workspace `amps`
and archived `sep-evidence-workspace/amps.workspace-core` both have SHA256
`dcad7ae35263e61cf123a8b7022235c337eb34231be30e4bd4180d0ff4b3f1c6`.
Its final nine native/CLI/restart/spectral campaigns all pass, with actual
zero child exits: combined **121/121**, HOST **3/3**, radius **2/2**, fresh
checkpoint **3/3** with byte-identical finals, native CLI **9/9**, production
CLI software **18 PASS / 2 explicit SKIP**, and PNW **4/4** at each of N=128
and N=129. The independent workspace audit verifies the raw child reports,
clocks, CLI controls, source/data/settings identities and all 67 published
hashes. Evidence: `sep-evidence-workspace/regression-summary.json` and
`sep-workspace-independent-audit/summary.json` under the integration root.
Core integration is complete; the full physical-development plan remains open.
