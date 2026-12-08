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

## Local launcher and receipt check

Build the cached and per-call arms in separate clean source exports of the
same AMPS revision with `test/gc-application-screen-norm`. Apply the handoff's
`p4/allocate-per-call.patch` only to the baseline source. Use the identical
compiler, MPI, and build options for both exports. The local pair uses the
handoff's 32-step `p4/application-screen.params` and a common
`linear_solver: ecsim` runtime input with 200 iterations per call and up to
three restarts. The current default cap can divide the Krylov basis across
calls. The explicit cap retains enough directions for the historical SW-1
first-call trajectory class, with the same `1e-12` acceptance limit.

On a Linux/Open MPI workstation, select four available distinct physical
cores. Both arms use the same operating system CPU IDs in MPI rank order.
The rank wrapper installs and records the binding before executing AMPS.
Use a fresh output path.

```sh
oracle=test/srcGCUniformOscillation/oracle
/usr/bin/python3 -B "$oracle/run_fo_p4_local_smoke.py" \
  /path/to/baseline/amps /path/to/cached/amps /path/to/p4/application-screen.params \
  /path/to/fresh/local-pair --revision COMMIT --cpus 12,13,14,15
/usr/bin/python3 -B "$oracle/fo_p4_timing.py" \
  /path/to/fresh/local-pair /path/to/local-result.json --local-smoke
```

This verifies actual binary and input identities, rank binding, serialized
launches, solver settings, complete measured profile records and numerical
agreement. `PASS` is the workflow verdict for one AB pair. Performance is
`SKIPPED` because the shared machine and single pair cannot estimate the
repeatability of a speedup on the target allocation. The formal scorer
still requires both target and small layouts, each with five or more
independent pairs.

The four-rank local workflow passed with both 32-step profile histories.
The maximum independent residual was `9.867e-13`. The maximum paired
changes were `4.441e-14` percentage points for temperature, `3.164e-15`
percentage points for drift, and `8.132e-20` NORM for signed work. Removing
step 9 from a copy of the measured profile produced the expected
incomplete-history error. A launcher failure kept its original exit code
and stopped the sequence before the cached arm. The formal timing gate
remains open. [Local workflow evidence](../../test_output/gc_pic/fo-p4-local-receipts.xF8cBvuY/README.md)

## Cluster handoff with recorded MPI placement

The refreshed P4 archive pins the tested AMPS, SHARE and util inputs and
contains a baseline-only allocation patch, the frozen 32-step SW-1
packet, private build commands, and the launcher and scorer. Use the
site's MPI command to bind one CPU per rank. The `--rank` probe records
the actual Linux affinity before AMPS starts. Freeze its host and CPU
entries in rank order and run `run-layout` once per allocation. Keep the
`target` and `small` outputs under the same campaign root. The launcher
records every arm, alternates AB and BA with serial launches, and stops
after a launcher or numerical failure. Once both layouts are complete,
`assemble` writes the common plan for the formal scorer. The scorer
verifies the actual rank bindings and applied GMRES budgets before
evaluating the existing numerical and performance gates.

The cluster launcher recorded a genuine four-rank workstation pair with
the same pinned source, rank probes and physics checks. Its `smoke` scope
retains `SKIPPED` for performance. The formal plan requires both layouts
and at least five matched pairs on each. Archive packaging and cluster
commands are documented next to the downloadable artifact. [Handoff guide](../../test_output/gc_pic/fo-p4-cluster-refresh.A9OyG2uP/p4-cluster/README.md) · [Transfer archive](../../test_output/gc_pic/fo-p4-cluster-refresh.A9OyG2uP/ecs-p4-cluster-handoff.2102cd7.tar.gz) · [Local recorder validation](../../test_output/gc_pic/fo-p4-cluster-refresh.A9OyG2uP/local-result.json)

The 8 December transfer pins AMPS `36e9331` and supplies a rank-layout
generator plus a return collector for complete and incomplete campaigns.
Both rebuilt variants passed the four-rank 32-step smoke comparison on
that source. The packet includes the corresponding logs and scorer result.
[Current transfer archive](../../test_output/gc_pic/fo-p4-cluster-handoff.LA4nl4F3/ecs-p4-cluster-handoff.36e9331.tar.gz) · [Agent instructions](../../test_output/gc_pic/fo-p4-cluster-handoff.LA4nl4F3/p4-cluster/AGENT_INSTRUCTIONS.md)
