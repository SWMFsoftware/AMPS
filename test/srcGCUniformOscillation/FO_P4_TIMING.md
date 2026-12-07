# Paired full-orbit ECSIM timing scorer

Run this scorer on the frozen 32-step moving SW-1 timing fixture with full orbit selected for both species, 64 markers per species per cell, the existing 8192 counter stride, and `AMPS_SCREEN_PROFILE_STEP=1`. Disable the PMPI tracer for these launches. Preserve the separate wire checks. Score one estimator (`local-smoothed` or `support-normalized`) per campaign. Use the same physical packet, allocation and rank-to-core placement for matched arms. The only implementation difference is retained versus per-call packing storage.

`plan.json` has `input_sha256`, `estimator`, `pairs` (at least five), `executables` mapping `baseline` and `cached` to their binary SHA-256 hashes, and `layouts` with `target` and `small` entries. Each layout declares an `allocation` identifier and a `placement` list of unique node/core identifiers in MPI rank order. Time each layout on its intended allocation and use one arm at a time.

Under each layout directory, create `pair-01/baseline`, `pair-01/cached`, and so on. Alternate AB then BA over the pair indices, where A is the baseline. Each arm contains the original `application-screen.params`, `stdout.log`, and `run.json`. In `run.json` record `returncode`, `binary_sha256`, `stdout_sha256`, `mpi_tracing` (false), `allocation`, `placement`, and `start` and `end` in seconds on the same launcher clock. Retain the separate scheduler, toolchain and cgroup receipts used to verify the launch configuration. The scorer checks the manifest against the actual solver settings, full-orbit witness, particle load, grid, rank count, and completed step count printed by AMPS.

```sh
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_p4_timing.py \
  /path/to/timing-campaign /path/to/new/result.json
```

Before computing any benefit, the scorer requires the independent relative field residual at each step to meet `1e-12`. It compares the paired temperature and drift histories to `1e-5` percentage points and signed per-step and cumulative work to `1e-9` in NORM. The temperature is computed from represented-weight velocity covariance after subtracting the species flow. The drift-vector difference is scaled by the prescribed nonzero moving wind speed. Initial moment records and assembled solver receipts must agree. A complete numerical mismatch gives `FAIL` with no timing result. A missing or invalid record, overlapping launch, or unpaired configuration gives `ERROR` with no timing result.

The sum of maximum-rank step durations from steps 9 through 32 gives one steady-time sample per arm. For each independent matched pair, the scorer forms `(baseline − cached)/baseline`, then reports the mean and one-sided 95% Student-t bounds over the pairs. The target lower bound must exceed 5%. The small-layout lower bound must exclude a slowdown greater than 2%. A confidence interval crossing either criterion gives `INCONCLUSIVE`. Use repeated uncontended allocations and review the paired samples before promotion. Setup and steps 1–8 are required receipts and remain separate from the timed average.

The local unit controls use manufactured durations to test the scorer. The archived warm-run parser check reuses real numerical receipts and inserts sample profile records solely to exercise the parser. Cluster speedup remains unmeasured. [Unit tests](../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/p4/unit-final.log) · [Archived numerical receipt check](../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/p4/archived-receipt-result.json)
