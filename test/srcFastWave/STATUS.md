# Fast-wave optimization implementation and evidence

Updated 2026-11-10 on passion. P0–P4 production changes are implemented and
the final native fast-wave regression passes. Complete core revalidation and
documented owner retries are finished; all previous passing identities remain
passing and all eighteen added cases pass. Initial registration/preflight
failures and their actual retries are retained below.
No Git state has been changed by this work.

## Scientific and numerical boundary

The driver still evolves 60 iterations with the existing four-rank deck,
species, particle counts, seed, sampling, deterministic ordering, validation
checks, output and solver controls. The existing proton/electron
`DiffNum.pl -a=2.0E-14` comparisons remain. Every successful candidate also
reproduces **all six full sampled species files byte-for-byte**, including
the column excluded by the historical reference comparison. References were
copied privately for measurement, their original hashes are unchanged, and
the original output symlink was restored. Timing is not a scientific gate.

## Production changes and contracts

| Change | Implementation and numerical reasoning | Documentation |
| --- | --- | --- |
| Periodic exchange | Aggregate exact full associated-data bytes by peer, post receives/sends, wait and unpack in original pair order. Eligibility requires default pure-copy callbacks and distinct physical/ghost leaves. Custom or uncertain sources use streaming reference semantics. Only buffer capacities persist; owners, offsets and payload sizes are rebuilt every call. | [`src/pic/parallel/README.md`](../../src/pic/parallel/README.md) |
| Interpolation | Complete eight-node uniform pointer stencils use the existing coefficient expressions, node order and normalization. Missing nodes, adaptive layouts and row stencils retain the general path. Rejected fast paths leave the destination unchanged. | [`src/pic/interpolation/README.md`](../../src/pic/interpolation/README.md) |
| Deposition | Per-call block metadata hoists ownership/periodic-face checks and cell geometry. Uniform-only magnetic-node pointers dereference live values; no field or particle-position weight survives as a cached state. Existing flat cell/particle order and synchronization remain. Other backends retain the original geometry fallback. | [`src/pic/README.md`](../../src/pic/README.md) |
| Signatures | Immutable host tables and four-byte slicing reproduce the historical unsigned-long CRC recurrence, including LP64 upper bits. Whole-record copy then zeroed list fields equals the prior canonical CloneParticle record. Sorting retains one signature per particle, comparator/tie behavior and list validation; descriptors retain capacity only. Device CRC retains the bytewise algorithm. | [`src/general/README.md`](../../src/general/README.md) |
| Sparse multiply | Compact scalar host row offsets, coefficients and live RHS pointers exist only within the linear-solver callback scope. Matrix/vector-generation or coefficient changes refresh the view. Scalar summation order, input copy for alias protection, MPI, tolerances and iteration ceilings remain. CUDA, AVX and std::thread branches keep their existing kernels. | [`srcInterface/README.md`](../../srcInterface/README.md) |

All new implementation paths have comments describing dependencies, arithmetic
order, lifetime, failure conditions and fallback boundaries. This bounded
optimization does not establish new CME, GPU, AVX or adaptive-model physical
qualification.

## Native measurements

Every candidate used the exact command `make test_fast-wave -j` from the
idle AMPS root. The maintained recipe verifies root/idle state, removes only
generated `build/`, configures the application through the normal workflow,
regenerates hooks and compiles through the top-level workflow with `-j16`.
Site configuration and libraries are preserved. The compiler policy remains
the previously measured GNU-only `-O1` fallback when no level is configured.

| Archive under `test_output/fast-wave-optimization-20261110/` | Complete command (s) | Simulation (s) | Native result |
| --- | ---: | ---: | --- |
| Prior optimized baseline, archived separately | 87.082 | 35.043 | PASS |
| `P1-batched` | 83.654 | 32.099 | PASS |
| `P2-geometry-stencils` (stencils/descriptor precursor only) | 82.827 | 30.524 | PASS |
| `P2b-block-geometry` (full geometry implementation) | 82.224 | 30.021 | PASS |
| `P3-signatures` | 80.589 | 28.040 | PASS |
| `P4-compact-spmv` | 80.263 | 26.573 | PASS |
| `final-fast-wave` (final guarded source) | 79.387 | 26.326 | PASS |

Each PASS includes completed iterations/rank logs, empty proton/electron/
combined diffs and six exact full-file hashes. Per-stage `result.json`,
`run.log`, `lines.jsonl`, `time.txt`, executable and output files retain the
measurements. The stencil precursor is not evidence for full block geometry.
Elapsed phase markers include scheduling and other system load. Small stage
differences should not be projected to other machines or workloads.

Relative to the already optimized baseline, final simulation time falls
24.9% and complete command time falls 8.8%. Against the original unoptimized
119.036 s command, the total reduction is 33.3%, combining the earlier compiler
policy with the current algorithm changes.

## Profile confirmation

The final frozen executable has SHA-256
`1bf560dd94a1b25de81c2ac98cf9aedfb81b08455410e85e592f35a4f39b4015`.
`final-profile/run-summary.json` records a second uninstrumented control
(26.410 s) and instrumented execution (27.626 s, 4.60% overhead). Both PASS
unchanged numerical comparisons and six exact file hashes. The profiler is
compiled separately; this confirmation does not rebuild AMPS.

The sampler collects 10,791 main-thread PCs at 100 Hz, 9,204 outside wrapped
MPI. Self-CPU shares in that category are deposition 17.29%, memory copy
14.69%, corner stencils 8.85%, mover 7.79%, center stencils 4.40%, signatures
3.76% and sparse multiply 3.73%. Changed percentages have changed denominators;
they do not measure individual elapsed-time savings or identify memory-copy
callers. MPI elapsed includes library CPU, polling and descheduling. See the
[`profiling/README.md`](profiling/README.md) for signal safety, interval,
symbols, call coverage and measurement limitations.

The original periodic send/receive call sites take 5.325 s mean elapsed per
rank in the earlier profile; the final periodic batch wait site takes 1.117 s.
The implementations and instrumented runs differ, so this is supporting
call-site evidence rather than a critical-path speedup. Final profile PNG/PDF
outputs are under `final-profile/`; `performance-comparison.png` and `.pdf`
and `performance-summary.json` summarize unchanged-workload stage timings
and independently rechecked full-file hashes in the parent evidence directory.

## Permanent independent tests

Eighteen new case identities are registered, bringing the complete registry
to 56 suites / 1,192 cases (core: 51 suites / 1,085 cases):

- Seven periodic transport cases, each at 1/2/4 MPI ranks: local, remote,
  changed layout/owners, fragmented messages, alias fallback, empty traffic
  and non-world communicator. Independent record bytes and ordered reference
  results check every participating rank.
- Three complete-stencil cases: exact pointer/ID/weight order, atomic fallback
  rejection and refreshed nodes/weights.
- Three sparse-view cases: cancellation-sensitive ordered arithmetic,
  coefficient/storage/topology refresh and empty/invalid inputs.
- Four CRC cases: independent bitwise stream oracle, split updates, copied
  state and multithreaded construction/use.
- Native `PIC-PBUFFER-SIGNATURE-001`: compiled record layout, independent CRC,
  historical canonical CloneParticle reference, link inclusion/exclusion,
  incremental state and source immutability.

The focused performance suite passes 13/13; the general numerics suite passes
14/14, including its ten previous cases. The complete native PIC owner passes
95/95 in the current core campaign, including the new signature case.
Commands, independent oracles and individual IDs are in
[`src/test/tests/pic/performance/README.md`](../../src/test/tests/pic/performance/README.md),
[`src/test/tests/general/numerics/README.md`](../../src/test/tests/general/numerics/README.md)
and [`test/srcCoreUnitTests/README.md`](../srcCoreUnitTests/README.md).

## Complete core campaign and registration repair

```sh
python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --match 'CORE-*' --jobs 8 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-validation
```

Final reconciled outcome: **1,085 individual results = 843 PASS / 1 FAIL /
240 SKIP / 1 ERROR**; **51 suites = 44 PASS / 1 FAIL / 5 SKIP / 1 ERROR**.
All **825 previous PASS identities** remain PASS, no prior identity is missing,
and all **18 new cases** PASS. Exact remaining nonpasses are unchanged:

| Identity | State | Retained limitation |
| --- | --- | --- |
| `CSWC-FULL-CSWC0628-MASS-TIME` | ERROR | Routine refinement executable exceeds its unchanged 180 s ceiling; partial levels do not qualify BG3D-4/G1 |
| `T12-COVERAGE-STRICT-001` | FAIL | Components remain partial/planned; strict completeness remains open |

The first campaign takes 1,666.301 s and reports 797 PASS / 4 FAIL / 240 SKIP /
8 ERROR across 1,049 rows. Its harness catches three registration checks:
selection, traceability and coverage governance. New compiled case sources
were missing from the traceability ledger, interpolation lacked its ledger
entry, a suite reference belonged to the wrong component, and the selection
test still pinned the previous totals/campaign sets. These are corrected
explicitly; the expected sets still check every previous owner plus the new
one. Standalone traceability passes 29 areas, 218 translation units, 213 public
contracts, 25 configuration contracts, 56 suites and 1,192 cases.

`implementation-source-freeze.json` records the pre-campaign kernel and
registry hashes. Only registration/traceability metadata changed during this
run; do not interpret the old inventory hash as the corrected registry hash.
`source-freeze-audit.json` identifies the changed registration metadata and
records the separate selection-test correction. Physical kernels and the
native signature fixture retain their pre-campaign hashes. Scientific gates,
tolerances and solver controls are unchanged.

During the first campaign, a documentation-only `make PDF` was incorrectly
scheduled beside native testing. The conservative native process guard counts
every make invocation, so seven profile adapters (VSS, rotational Z=2/Z=10,
packed individual split/merge, aligned fixed/individual layout and local
weight/time) refused preflight before any compilation or physics execution.
These are execution errors, not passes or algorithm failures. All seven
subsequently pass real clean native reruns from an idle root. Do not run even
documentation make targets beside a native validation campaign.

The eight-owner retry takes 328.049 s: 55 PASS / 1 FAIL across 56 cases.
Its only failure is the still-stale selection expectation. After pinning the
new explicit totals/campaign sets, the final complete harness retry takes
11.513 s and passes **13/13**. The sum of execution intervals is 2,005.863 s;
the gap between campaigns is excluded. Every earlier attempt is preserved.

Exact retry command (same two `--config` options as above):

```sh
python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --test CORE-HARNESS-001 --test CORE-PIC-COLLISION-VSS-001 \
  --test CORE-PIC-IDF-ROTZ-Z2-001 --test CORE-PIC-IDF-ROTZ-Z10-001 \
  --test CORE-PIC-SPLIT-MERGE-001 \
  --test CORE-PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-001 \
  --test CORE-PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-001 \
  --test CORE-PIC-WEIGHT-TIME-LOCAL-001 --jobs 8 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-validation-retry

python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --test CORE-HARNESS-001 --jobs 1 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-harness-final
```

Evidence root: `/home/vtenishe/Mars2/AMPS/test_output/fast-wave-optimization-20261110/`.
`core-validation-reconciled.json` and `.xml` publish the final dispositions
with attempt history, exact original/retry report paths, real owner logs,
source identities and a combined stream receipt. They do not overwrite the
raw reports in `core-validation/`, `core-validation-retry/` or
`core-harness-final/`. `core-validation-comparison.json` lists the eighteen
new cases and unchanged nonpasses. `reconcile_validation.py` checks all prior
identities, all prior PASS states, all new PASS states, the exact existing
FAIL/ERROR identities and physical source hashes before writing the report.

## Cold analytic fast-wave implementation — 2026-12-09

The dedicated `fast-wave-analytic` deck and application selector load the
cold perpendicular X mode through native ECSIM, edge/face ECSIM and
composite nodal. The fixture derives its guide field and statistical
weight from the actual NORM charge and mass, preserves marker labels across
MPI exchange, and records the first Fourier harmonics of the field DOFs and
particle-site velocities. The optional edge/face basis uses physical tick
lengths for both Gram matrices and gathers. The native row audit reads the
returned unknown and assembles its residual with extended-precision products
against the actual rows. The optional methods record a fresh Schur residual.

The final coarse eight-step matrix passes **18/18** on one and four ranks
using both signs and a zero launch. All three omitted-longitudinal-E controls
stop at the startup Gauss check. All fifteen offline observer and transfer controls pass.
The work fault is applied to a copy of each method's actual magnetic DOFs.
The native and composite-nodal historical warm runs each reproduced all
six of their archived files byte for byte. See the [campaign evidence](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/)
and [running instructions](README.md#cold-analytic-perpendicular-fast-wave).

All six four-period, four-rank coarse runs pass the discrete-history and
energy checks. The full-window electric phase-speed errors at
(h=1), 128 steps per period, are +0.13050% for native and composite
nodal and −0.01987% for edge/face. The native and nodal electric carrier
excursions are about 0.609%, consistent with reversible beating in the
coarse discrete prediction. The proposal applies the 0.5% continuum
excursion limit at the finest point. The edge/face excursion is about
0.000522% on the coarse run.

These development checks use the smoke ceilings. Formal cold-wave
qualification also needs the fine-grid smoke results, the linked amplitude
calibration and the independently propagated solver and measurement budgets.
The primary and sensitivity matrices are defined in the campaign driver.
See the [handoff](handoff.md) for the execution order.

The four-rank native sizing run at $h=1/4$, $T/512$ passes eight
steps, with a maximum independently contracted residual of
$4.14\times10^{-13}$ and a peak wave-energy defect of
$1.39\times10^{-12}$ of the initial wave field energy. It took 59 s
including setup under concurrent local load and reported a maximum
resident size of approximately 3.4 GiB in GNU time. After the first
solve, the logged steps took roughly 4–5 s each. That timing implies
about 2.3–2.8 hours per 2,048-step native trajectory at the measured
load, before the optional-method and 64-site sizing results.
[Native sizing output](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/finest-sizing/native-r4-b8-p512-a+2-s8-g2-t0-f0/score.json)

All six native fine smoke arms at $T/128$ pass. The independent
four-rank composite-nodal fine smoke also passes, with a maximum
complex-history discrepancy of $7.83\times10^{-10}$ of the carrier.
The rest of the fine layout/sign matrix and the optional-method runs at
$T/512$ have separate logs.
[Native fine smoke](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/final-smoke-fine/) · [Nodal fine smoke](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/fine-nodal-priority/score.json)

The three four-rank eight-step sizing runs pass at the exact finest
calibration point, $h=1/4$ and $T/512$. The edge/face maximum raw
history discrepancy is $3.10\times10^{-7}$ of its carrier and its
fresh Schur residual is below $9.90\times10^{-15}$. Under the measured
local load, later edge/face steps took approximately 20–22 s each, or
roughly 11–12.5 hours for one 2,048-step trajectory. The twelve finest
amplitude-calibration trajectories and the independent accuracy budgets
remain open. The 30 primary trajectories include six of the twelve
finest calibration trajectories.
[Finest sizing verdicts](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/finest-sizing/summary.json)

All nine coarse support controls pass. They exercise the half-amplitude
launch, 64-site quadrature and tenfold tighter solve separately for each
method. The historical edge/face run completed 60 steps. Four of six
output files match byte for byte. The final two files differ in 44
printed rows in total by at most $1.0\times10^{-9}$ in any printed
entry. The 60-step complex magnetic-mode history differs by at most
$4.57\times10^{-16}$ in code units.
[Support controls](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/support-smoke/summary.json) · [Warm edge/face comparison](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/warm-edge-face-differences.json)

## Solver-specific analytic Table runs, 2026-12-09

A clean build of the analytic application from solver revision `6f1d311`
was used for all three four-rank Table run/check pairs. Each backend received
its own method file. The executable SHA-256 was
`7bdb38deb95a941b1211d4f7833a8c0f22e97036219a844f32f66035ce9c0f8d`.
Each positive-amplitude trajectory covered four periods at unit cell width
and 128 steps per period.

| Method | Table result | Maximum normalized complex-history error | Maximum relative solve residual |
|---|---|---:|---:|
| Native | PASS | 1.0692e-7 | 4.4996e-13 |
| Edge/face | PASS | 2.2283e-7 | 2.2399e-13 |
| Composite nodal | PASS | 1.0612e-7 | 2.2473e-13 |

All three primary result files were empty after successful scoring. The local
nightly importer and page generator placed each verdict in its own solver
family. Feeding a native log to the composite-nodal check produced a method
receipt error. Ten planted period-fit errors were detected in their respective
channels. The nightly configuration check and 118 reporting tests passed.
[Local summary](../../test_output/gc_pic/analytic-nightly.MdD8uDAY/summary/index.html)

## Fixed periodic AMR fast-wave development

The analytic application now runs the central-box plane wave and the
plasma and vacuum quarter-period slab fixtures. The alternatives use
their existing constrained field operators, one global midpoint
timestep, and the production Lapenta2017 push and MPI exchange. Native
ECSIM is available for the uniform companions. [Run instructions](README.md#fixed-periodic-refinement-wave)

Four-rank central-box construction produced 15,360 physical cells,
8,192 of them refined, and 840 image blocks. The incongruent-image
control stopped with the expected error. The equilibrium current
and density checks covered the independent rows for each species.
Nodal density and response integral errors were at most
`5.93e-15` and `8.27e-16`. Edge/face errors were
`1.84e-15` and `2.70e-15`. The normalized complex nodal reference
agreed with the independent uniform Bloch calculation to `1.77e-15`.

The eight-step signed nodal control measured a quadratic contribution
of `4.33e-5` of the incident carrier in the raw probe histories. The
half-amplitude comparison explained that contribution within
`1.33e-9` of the carrier. The odd part agreed with the linearized mixed
prediction to `1.74e-9`. The raw positive path exceeded the uniform
`1e-5` development ceiling. Keep that result distinct from the signed
test and freeze an AMR finite-amplitude budget before using the raw
history for qualification.

Mixed edge/face exceeded the 240-application sizing cap on the first
solve at `4.92e-12`. With a 480-application sizing budget and the same
`4.5e-13` target, two steps completed, using at most 300 applications.
The history comparison and the mixed-vacuum certificate remain open.

The 360,448-cell slab completed two steps in both plasma and vacuum.
The plasma ran at `dt=0.8100003228` and the vacuum at `dt=0.125`.
These steps exercised startup and the solve and did not reach the
scored arrivals. The reduced transverse nodal reference agreed with
its larger transverse control to `8.61e-17` in plasma and
`5.30e-16` in vacuum, relative to the incident magnetic amplitude.
The reference and the linked pilots show a basis for sizing the long
run. Full reflection and transmission histories require a calibrated
numerical-impedance observer and the preregistered error budgets.
[Campaign artifacts](../../test_output/gc_pic/amr-analytic.RQHtuMUc/)

The edge/face startup check exposed a discrete divergence of
`9.60e-9` in the directly sampled field. Initializing the wave flux as
the curl of the analytic vector potential reduced it to `4.09e-17`.
After two linked updates it remained below `1.37e-16` in code units.
The separate guide stays harmonic. The 122,880-cell nodal refinement
pilot completed both steps, with a maximum of 86 GMRES applications
per solve. All three four-period uniform analytic regressions passed.

The independent result on the full node-based plasma packet predicted
`0.06429%` reflected amplitude at each interface and a continuum
transmission phase error of `-0.12585 rad`. The vacuum reference
predicted `0.18256%` reflection and `+0.14803 rad`. A reduced
one-coarse-cell transverse tile and a two-cell tile agreed on the
plasma probe histories to `2.30e-14` of the incident magnetic
perturbation after duplicate hanging-trace weights were summed before
folding. These reference results support the observer design. The
complete linked packet is still open. A four-rank elapsed time of
about 45 seconds for a plasma step indicates roughly 116 hours for
9,297 steps at that measured rate. The solve cost during reflection
is still unmeasured.

The 512-step mixed central-box nodal run completed. Its maximum relative
solve residual was `2.25e-13` and its maximum work defect was
`4.25e-13` of the initial wave field energy per step. The full-record
corridor fits give maximum phase-speed error `0.0934%`,
electric polarization error `0.5521%` and magnetic polarization error
`0.9778%`. The raw complex history differs from the linear prediction
by `4.91e-4` of the carrier at the worst probe and time. The
one-period signed control measured a quadratic part of `1.32e-4`
and the odd history matched the linear reference to `3.66e-8`.
An independent moving-particle reference matches the first eight
steps of the raw history to `2.78e-11` and the complete 512-step
history to `3.71e-10` of the carrier. Its largest independently
recomputed solve residual was `4.97e-16`. This quantifies the
finite-amplitude contribution to the raw history. Formal AMR
qualification still needs the preregistered uncertainty budget and
convergence series.

One long stdout record was split by another MPI rank's memory report.
The raw log is preserved. The archived scoring copy rejoins the two
numeric fragments at step 155 without changing any values. Rank zero
now writes the probe history to its own file. The rebuilt four-rank
launcher produced and scored all nine endpoint records in its
eight-step replay.
[Full box comparison](../../test_output/gc_pic/amr-analytic.RQHtuMUc/nodal-full/full-comparison.json) ·
[Packet preflight](../../test_output/gc_pic/amr-analytic.RQHtuMUc/slab-plasma/reference-packet-fixed.json) ·
[Rank-zero stream replay](../../test_output/gc_pic/amr-analytic.RQHtuMUc/runner-stream/summary.json)
