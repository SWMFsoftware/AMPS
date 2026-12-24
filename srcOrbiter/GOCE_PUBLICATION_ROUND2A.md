# GOCE Round 2 independent startup and scatter experiment

The unit of replication is one cold-start N500 AMPS trajectory with six
disjoint Mersenne Twister rank seeds. This experiment uses the fixed
simulated inflow, uniform 400 K DRIA wall (convention A, 0.82), corrected
normal-drift injection, mesh and seven species of the earlier campaigns.
The positive deceleration is the negative body-frame force projection
onto the inertial flight tangent, divided by the spacecraft mass and
expressed in µm/s². Impact rate counts simulated surface hits per mover
advance. The states and prior results are documented in
[GOCE startup and seed scatter](GOCE_STARTUP_AND_SCATTER.md) and
[GOCE impact delays](GOCE_IMPACT_DELAYS.md).

## Prespecified analysis

Enroll exactly 28 new trajectories at 013, 24 at 038 and 12 at 025.
Use the original 25, 50, 100, 200, 400, 800 and four 1,000-slot
sample windows. Add two 1,000-slot windows at 013 and 038. Sampling
precedes movement. W0 is moves 1,575–2,574, W1 is 2,575–3,574, W2
is 3,575–4,574 and W3 is 4,575–5,574. W4 and W5 at 013 and 038 end at
6,574 and 7,574. The input iteration requests are 4,575 at 025 and
6,575 at 013 and 038, with the native loop stopping at the first
output on or after that iteration. The pilot trajectories, historical
cohorts, and diagnostic replays are excluded from all estimates.
Attempts may be repeated after infrastructure errors with the same
seed and sealed input. One full audit per planned seed is required.
Before all 64 pass the native audit, report only infrastructure and
exposure progress. There is no early stopping or adaptive enrollment.

Two two-sided tests belong to each family. Each uses alpha 0.025, with
Bonferroni familywise alpha 0.05 **within** its family. Each endpoint
reports the unadjusted p-value, its Bonferroni-adjusted p-value, its
97.5% interval and its pointwise 95% interval. Label a historical
direction reproduced when the null is rejected at 0.025 and the
estimate is in the historical direction. A significant opposite
direction and an unresolved direction have separate outcomes.
A failure to reject neither establishes zero effect nor equivalence.

1. **Matched-window means.** At 013 use W2−W0 deceleration, and at 038
   use W1−W0 impact rate. Calculate the paired difference within each
   seed, then use the two-sided Student t statistic
   `mean(d)/(sd(d)/sqrt(n))` with `n−1` degrees of freedom. The
   approximate model is independent normal seed differences. Report
   the sample mean, SD, SE, pointwise interval and simultaneous
   interval. The historical directions are positive for both.
2. **Pooled deceleration scatter.** At 025 and 038, use each seed's
   arithmetic mean force-derived deceleration across W1–W3.
   The conditional native independence estimate of its variance is
   the sum of the three native variances divided by nine. Fit a common
   mean using the inverse native variances as weights and calculate
   `Q = sum((x−weighted_mean)^2/native_variance)`. Test with
   `2*min(Pr(ChiSquare[n−1] <= Q), Pr(ChiSquare[n−1] >= Q))`,
   truncated at one. Under the conditional model of independent normal
   seed values with true variances equal to a common multiplier times
   the fixed native variances, report the multiplier estimate
   `Q/(n−1)` and intervals `[Q/ChiSquareUpper, Q/ChiSquareLower]`.
   The historical directions are below one at 025 and above one at 038.
   The arithmetic sample variance divided by the mean native variance
   remains a separate empirical ratio. Report its covariance
   decomposition and the seed-level W1–W3 covariance matrix. Native
   variance is a simulation estimate and cross-window covariance can
   differ from zero, so the chi-square inference is conditional.

Reapply the archive's two-SE rule to all W1−W0, W2−W0 and W3−W0
contrasts for deceleration and impacts at the three new states.
Reapply the original 0.05 pointwise native scatter screen to the
three fresh cohorts. Preserve the two matched-window and two pooled
scatter historical flags, and their originating tables, as historical
evidence. The four adjusted tests use only the predefined endpoints.

At 013 and 038 the descriptive comparison is
`mean(W4,W5)−mean(W2,W3)`. Report paired pointwise 95% intervals for
force-derived deceleration and hit rate. Use the native equal-exposure
species counts and force projected onto the same tangent. Sum hits
and average native species force across each two-window pool, then
decompose the force change with `Δ(hf)=Δh mean(f)+mean(h) Δf`, with
`f` defined by deceleration divided by the pooled simulated hit
count. If a pool has no hits, its mean per-hit contribution is
undefined and the entire finite difference is recorded in the
count term under the existing audit convention. Preserve that
indicator, individual seed terms, and pointwise paired intervals
on each species term. Apply the same decomposition to the designated
primary means for mechanism context. Assess closure against summed
native species values and audited total window values. These
diagnostics cannot attribute changes to late returns without
independent particle-time evidence.

Report the pointwise 95% half-width of the 013 force contrast as a
percent of the absolute fresh W0 mean, alongside the prior 0.2%
planning target. Report W1–W3 pooled single-run SD, ensemble SE and
pointwise t half-width at all three states. The experiment does not
declare practical equivalence, select a production window or qualify
an independent flight result.

## Reproduction

The campaign copies this prespecification and records its SHA-256 with
the frozen launcher and analysis code before the first job starts.
The native audit reads the actual executable input and force records
and exact volume mesh. Repeating a job preserves the earlier attempt
and its logs, and acquires the same per-job lock and seed allocation.
Each six-core lane holds a separate supervisor lock and records its
exit. The third lane is intended for later use after cores 12–17
become available.

From the AMPS root, use the Python environment from the earlier linked
runs and a fresh campaign path. MPI workers require local socket
access. Each start submits one detached supervisor. Run lane 3 only
after the other Round 2 streams release its cores.

```bash
export OPENBLAS_NUM_THREADS=1
r=test_output/srcOrbiter/goce-publication-r2a-20261223
driver=srcOrbiter/tool/goce_publication_round2a.py
/usr/bin/python3 -B "$driver" prepare "$r"
/usr/bin/python3 -B "$driver" start "$r" 1
/usr/bin/python3 -B "$driver" start "$r" 2
# After the other streams release cores 12–17:
# /usr/bin/python3 -B "$driver" start "$r" 3
# For a stopped lane with incomplete jobs, append --retry-errors.
# To re-audit all results after completion:
# /usr/bin/python3 -B srcOrbiter/tool/goce_publication_round2a_report.py "$r" "$r/readback"
```

The archive contains `plan.json`, `plan.sha256`, `seed-ledger.csv` and
the three frozen source files. The per-lane files in `supervisors/`
record the detached PID, exact command, logs and exit status. Each
job directory includes the deck, fixed state receipt, input hashes,
native AMPS logs and records, and the full audit receipt. A final
`complete-report/` is published after rereading the entire cohort.
