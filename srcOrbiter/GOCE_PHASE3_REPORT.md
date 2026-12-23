# GOCE phase 3 consolidated report

The corrected normal-flux MT campaign completed 120 audited runs, the four midpoint numerical controls passed their conditional screens, and all 64 NASA N₂ plate cases passed the native event checks. The five GOCE model means are compared with the two raw CCD estimators at the same development epochs. The comparison is diagnostic. October 30 remains a metadata-only candidate. [Final scientific report](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/GOCE_REPORT.md) · [Status table](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/status.csv)

| Result | Data and figures |
| --- | --- |
| Corrected MT and both raw CCD estimators | [Five means and ten paired comparisons](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/corrected-mt-vs-raw-ccd.csv) · [PNG at 350 dpi](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-development-comparison.png) · [EPS](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-development-comparison.eps) · [PDF](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-development-comparison.pdf) |
| N500 precision and numerical flags | [Single-run SD, seed mean SE and pointwise intervals](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/corrected-mt-state-means.csv) · [PNG at 350 dpi](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-n500-precision.png) · [EPS](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-n500-precision.eps) · [PDF](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/goce-n500-precision.pdf) |
| Midpoint numerical controls and flux effect | [Time step, exposure and inventory](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/numerical-controls.csv) · [Force contrasts](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/numerical-force-contrasts.csv) · [Legacy-flux MT controls](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/legacy-mt-flux-controls.csv) |
| Historical comparisons | [50-epoch six-wall diagnostic](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/legacy-six-wall-diagnostics.csv) · [100-epoch DRIA diagnostic](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/legacy-100-epoch-diagnostics.csv) |
| Laboratory evidence | [64 NASA N₂ cases](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/nasa-n2-linked-controls.csv) · [Seed 370148 recovery](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/nasa-normal-incidence-recovery.csv) · [DCLL certificate](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/dcll-certificate-summary.csv) · [Both 144-check RAW3D frames](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/raw3d-reciprocity-summary.csv) |
| Observation eligibility and provenance | [30 October metadata](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/candidate-metadata.json) · [Input digests](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/manifest.json) |

The observed between-seed single-run SD exceeds the 0.2% target at all five states. The eight-run mean SE meets the target at four. State 001 also fails its individual scatter check. The five independent-hit SD scaling slopes meet the declared interval. Only one empirical SD slope point estimate lies inside that interval, and all five nominal F intervals include −0.5. The eight late-window flags from 30 pointwise two-SE contrasts warrant investigation. A paired t(7) two-SE screen has about 8.6% null exceedance, and contrasts share windows. [Numerical convergence methods](GOCE_CONVERGENCE.md) · [Scientific review](GOCE_SCIENTIFIC_REVIEW.md)

Positive deceleration is minus the signed inertial along-track acceleration. The signed relative error in the report is 100 × (model signed acceleration − raw CCD signed acceleration) / raw CCD signed acceleration. A positive percentage denotes greater modeled deceleration. The CCD pairs share inputs and retain calibration and non-drag terms. The original 50-epoch summary uses time weighting and the 100-epoch means use equal epoch weights. All 100 and 200 native contributors, respectively, have adjacent VC2 support with validity word 1. On 30 October, five of 86,400 CCD epochs lacked adjacent VC2 support and one had a supporting validity word different from 1. Corrected CCD drag, joint uncertainty, and independent flight scoring remain **SKIPPED**. [Observation methods and flags](GOCE_OBSERVATIONS.md)

## Reproduction

From the AMPS root, run the strict builder with a fresh destination. The only input needed on the command line is the output directory. The default inputs use the final corrected and legacy-flux MT analyses, the auxiliary analysis with its `replay-fixed` run receipts, and the completed NASA segment 07.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_phase3_report.py \
  test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final-replay
```

The builder records the source revision and input digests and writes Markdown, CSVs, and 350 dpi PNG, EPS and PDF versions of both figures. Use `--help` to locate or override an input path. Strict generation verifies all 64 native NASA cases through their original directories, including the event closures, and checks both 144-row RAW3D partitions. It distinguishes force sample slots from physical moves. The five legacy-flux MT controls remain separate from corrected statistics. The original default-RNG results stay diagnostic. [Normal inflow verification](GOCE_INFLOW.md) · [Laboratory methods](GOCE_LABORATORY.md)

## Phase 3 integration round

The integration index records the numerical-configuration replay and new
native control, the controlled AMPS–SPARTA and archival audits, the V2–V7
archive readback and linked replays, and the two existing GOCE Table
regressions. It hashes the five input receipts and copies the prior
scientific dispositions. Archive integrity can pass while a physical
benchmark remains skipped. Exact same-seed replays contribute zero new
independent realizations. [Round status and evidence](STATUS.md#phase-3-integration-round)

Build and run the two existing four-rank Table regressions from the
AMPS root with a fresh output directory. The build exports the committed
AMPS revision, copies the installed SHARE and util dependencies, and
uses the normal GOCE compile recipe. Choose CPU lists available on the
host. The Table targets must be enabled for the host as documented in
the [manual](MANUAL.md#regression-and-numerical-checks).

```bash
nightly=test_output/srcOrbiter/goce-nightly-integration-replay
/usr/bin/python3 -B srcOrbiter/test/goce_nightly_integration.py "$nightly" \
  --build-only --cpus 18-29 --jobs 12
/usr/bin/python3 -B srcOrbiter/test/goce_nightly_integration.py "$nightly" --cpus 18-21
```

The wrapper uses the generated Table setup, run and Check targets.
It checks native termination on all ranks, the recorded case and wall,
and the empty `DiffNum.pl` result files. It stores hashes of the decks,
mesh, native outputs and four-rank references. The original references
are the regression truth for these legacy compile settings. The corrected
normal-flux candidate has its own run and receipt.

Rebuild the integration index from the completed receipts with a fresh
output path. The command returns success for technical integration
checks. The JSON gives the production qualification and archival GOCE
benchmark statuses separately.

```bash
base=test_output/srcOrbiter
/usr/bin/python3 -B srcOrbiter/tool/goce_phase3_integration.py "$base/goce-integration-index-replay.json" \
  --configuration "$base/goce-phase3-integration-A-20261222/integration-receipt.json" \
  --sparta "$base/goce-phase3b-integration-final-20261222/evidence.json" \
  --slab-readback "$base/goce-slab-integration-readback-20261222/report.json" \
  --slab-replay "$base/goce-slab-integration-replay-20261222/report.json" \
  --nightly "$base/goce-phase3-integration-20261222/nightly-results.json"
```

[GOCE numerical configuration](GOCE_CONFIGURATION_CANDIDATE.md)
· [SPARTA and advanced wall-law audit](GOCE_PHASE3B_INTEGRATION.md)
· [Slab and groove integration](GOCE_SLAB_INTEGRATION.md).
