# FWE26 finite-population reference and comparison

The F2 cell contains equal-weight protons and a finite magnetic-energy bin in each of two Alfvén wave branches. A particle's collision changes its phase point and the resonant bin. Every reader of that bin then has a new rate. The independent simulator and the production engine take different random samples of the same finite process at fixed pitch step $h=1/256$. The production gate compares equal populations at $T=13.462819093372742\;\mathrm{s}$ and $2T$.

The sealed simulator samples contain 224,688 histories at $N=64$ and 62,848 histories at $N=256$. The production sample sizes are 14,043 and 3,928 respectively. The existing continuum qualification verifies the simulator before this independent sample is used for scoring. Its six evolving-bin continuum targets also define the three absolute minimum detectable effects (MDEs) used here. [A5 plan §§3.3, 5.4, 7](../validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md)

## Quantities and verdict

For each population and cut the scorer tests the ensemble means of the two magnetic-energy ratios $W_+/W_{+,0}$, $W_-/W_{-,0}$, and the signed change in the within-replica unbiased sample variance of plasma-frame proton energy, in J². Their standard errors are $s/\sqrt R$. The fourth observable is $N\operatorname{Var}(W_+)$, in J². For the normalized plus-branch values $x=W_+/W_{+,0}$, let $m_j=R^{-1}\sum_i(x_i-\bar x)^j$. The estimate is $NW_{+,0}^2 R m_2/(R-1)$, with estimated standard error

$$
NW_{+,0}^2\sqrt{\frac{m_4-[(R-3)/(R-1)]m_2^2}{R}}.
$$

Engine and simulator estimate their own variances and fourth moments. For each of the 16 comparisons, the independent ensemble standard errors add in quadrature. The acceptance bound on the absolute difference is six combined standard errors. The achieved 99%-design power requires $8.326\,\mathrm{SE}_{\rm combined}\le\mathrm{MDE}$. The MDE for a mean is 20% of that quantity's absolute continuum change at $2T$ at either cut. The fluctuation MDE uses 20% of the simulator's $N\operatorname{Var}(W_+)$ at that population and cut. Subtracting the constant rest energy from every proton leaves the population variance unchanged. The per-replica change in the mean energy, in joules, is reported as a diagnostic.

A complete, adequately powered ensemble meeting every criterion gets PASS. A resolved disagreement gets FAIL. A depletion, underpowered comparison, malformed sample, unavailable prerequisite or stale input gets ERROR. An infrastructure refusal before the score emits the error on stderr and exits 2. A completed statistical ERROR retains all 16 rows and both ensembles' diagnostic counts. A bounded run qualifies only partitioning and reproducibility.

## Reproduction

Use a Python interpreter with NumPy, for example `/usr/bin/python3` on the qualification host. Set `REF` to the complete disjoint scoring-reference directory, `QUAL` to the accepted F2 continuum-qualification directory and `PILOT` to the accepted simulator-pilot directory. The accepted launch uses `test_output/srcSEP/fwe26-scoring-reference-attempt1`, `test_output/srcSEP/a5-f2-qualification-attempt1` and `test_output/srcSEP/a5-x1-precision-20261204/full-pilot-replay` respectively.

```sh
/usr/bin/python3 srcSEP/test/test_fwe26_ensemble_scoring.py -v
/usr/bin/python3 srcSEP/test/score_fwe26_ensemble.py freeze \
  --source "$REF" --qualification "$QUAL" --pilot "$PILOT" --output "$REF/reference.json"
```

Compare the frozen reference SHA-256 with the independent review before launching the nominal engine. After a complete production attempt, set `JOB` to that layout's campaign directory and `REVIEWED_SHA` to the reviewed reference digest.

```sh
/usr/bin/python3 srcSEP/test/score_fwe26_ensemble.py verify \
  --reference "$REF/reference.json" --qualification "$QUAL" --sha256 "$REVIEWED_SHA"
/usr/bin/python3 srcSEP/test/score_fwe26_ensemble.py score \
  --reference "$REF/reference.json" --qualification "$QUAL" --sha256 "$REVIEWED_SHA" \
  --engine "$JOB" --output "$JOB/score.json"
```

The sampler's historical binary is identical across the A5.9 and 16R reference campaigns. Its recorded source differs from the later tree in the X1 trace's encoded WKB edges and component readbacks, isolated in `ReplayX1` and the `X1Event` declaration. The scorer authenticates both complete source revisions. Both implement the same F2 simulator, CLI and SI input law. To reconstruct the exact archived binary with its recorded GCC 9.4 toolchain, run `python3 srcSEP/test/restore_fwe26_reference.py NEW_DIRECTORY`. It authenticates both historical revisions, every recovered source file and the complete executable (SHA-256 `30e82f0fd21d81a2ff3b66c9bd1dd5823380b367c6939604ebfe322a00422faa`).

The collector checks the entire declared range and hashes all 32 independent reference shards before opening science columns. For the engine it checks the frozen build, score and fixture inputs, and each expected manifest-bound shard receipt. Replica IDs must exactly cover each half-open range. Fixed increasing global replica ID determines both floating-point reduction and the merged data digest. Missing, duplicate, foreign or altered shards invalidate the attempt. An interrupted shard may resume with the same inputs and IDs.

The source runner uses the production A4 event chronology and checks same-binary FWE24 results before formal sampling. [Engine equations, source builds and sharded campaigns](FWE26_ENGINE.md)

The reviewed scoring oracle is [fwe26-reference.json](../validation/physics/a5_reference/fwe26-reference.json), SHA-256 `7abbef9bb65d8a4150c551c31f80ff8fbde026a69110be20c101bbfb3741a513`. A separate 48-digit calculation verified every reference estimate and standard error from the sealed raw records. It rederived the three mean MDEs from the two finest FWE24 chart meshes. The largest moment or diagnostic discrepancy was $4.67\times10^{-16}$ relative. [Independent review](../validation/physics/a5_reference/fwe26-reference-review.json)

## Weekly qualification

The long routine runs `sep-fwe26-qualification` after the existing weekly campaigns. Its 16 process slots run one layout at a time. For the two-rank layout, at most eight concurrent MPI jobs use both slots in each pair. Passion retains the build, 128 predetermined shards per population and completed receipts in the configured `fwe26_qualification_store` outside the disposable nightly checkout. The cutoff is the earlier of the runner's own deadline and the actual deadline for the 32-hour long routine, including configuration and build. A process group interrupted at cutoff may replay its unfinished IDs at the next window. No rows from an incomplete shard contribute to a score.

At the measured times of 2.68655 and 47.6443 seconds per replica, one full strict layout requires about 62.5 CPU-hours. Ideal division among 16 slots would take 3.90 hours before setup, MPI contention, publication, or sanitizer overhead. Every invocation records which original inputs, toolchain, prerequisites and linked executables it used. Changes in collision, WKB, material, RNG, scorer or reviewed inputs trigger a fresh qualified build. A stored scientific FAIL or ERROR stays attached to its inputs. The scheduled runner reports SKIP until a complete four-layout comparison is available. [Weekly runner](../../utility/nightly/runners.long.json)

The two A5.9 files needed by a clean scoring checkout are [attempt.json](../validation/physics/a5_reference/fwe26-continuum-qualification/attempt.json) and [result.json](../validation/physics/a5_reference/fwe26-continuum-qualification/result.json). Together they pin the reference binary, continuum targets, allowance derivation, disjoint sampling design and all 30 checks.

On a clean native build, the shared registry and transport objects reside under `src/models/sep_common/build`. Before accepting the compiler records through the generated tree, the weekly runner compares those two objects with the corresponding unique members of both `sep_common.a` and the linked `mainlib.a`. It also verifies the source and header bytes for each compiler dependency at both paths. A mismatch stops qualification before sampling.
