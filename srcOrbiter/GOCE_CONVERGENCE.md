# GOCE DRIA numerical convergence

## Statistical design

The fixed states are the two-orbit GOCE flight epochs `001`, `013`, `025`, `038` and `050`, selected before the earlier four-law pilot. Each state has its own archived attitude, seven-species co-rotating NRLMSIS 2.1 inflow and spacecraft velocity. The trials use the 300-facet GOCE geometry, 1002.152 kg mass, a 400 K isothermal DRIA wall and convention-A energy accommodation of 0.82 for all seven species. The flight direction is the inertial spacecraft tangent expressed in Cartesian GOCE mesh axes. Deceleration is the negative projection of gas-on-body force on that tangent, divided by spacecraft mass. Drag area uses the relative-flow direction and the simulated mass density. The study does not score accelerometer measurements.

The expanded design is five states by three reference injection settings by eight separately seeded runs. `ReferenceInjectionParticleNumber` is a positive real normalization in the particle-weight initializer. The settings 31.25, 125 and 500 form the prescribed (N,4N,16N) sequence with the existing production setting at its highest level. Changing this reference changes the number of model particles and their statistical weight while keeping the physical inflow fixed. Species-dependent global time stepping uses the same settings for all three builds in this experiment. Every realization runs on six physical CPU cores with one MPI rank per core on average, scheduler affinity restricted to its assigned six-core set, and one OpenMP thread per rank. The six rank seeds follow the production rule `1+((run_seed-1+rank) mod 2147483647)`.

The legacy run set reused two midpoint N500 timing-pilot runs with matching executable, input receipts, all native windows and force-component histories. Its two midpoint N1000 pilot runs are additional diagnostics. An unused 48-seed block for 001/N31.25 overlapped the F2 study and was replaced before launch. Both plans and the original unused decks were preserved. The corrected run set uses 120 fresh selections with a separately reserved block of 720 rank seeds. Earlier M1/M2/M3 results and same-seed reproductions carry their own provenance outside the corrected precision sample.

## Corrected study build and legacy diagnostics

The first run set used the D3 default CPU random number generator. Review found short seed-dependent cycles and potential overlap between nominally distinct streams. The recorded force, exposure and scatter measurements remain replay diagnostics. Inference that requires independent stochastic realizations, including the nominal seed-scatter tests and 0.2% sizing, remains conditional for those runs. The independent [scientific review](GOCE_SCIENTIFIC_REVIEW.md) documents the generator and injection findings.

The corrected study uses the same frozen design, a separately seeded MT19937 stream on each rank, and the opt-in GOCE boundary flux rule in all three isolated builds. The rate uses the drifting Maxwellian first incoming moment based on velocity projected onto each face normal and bounded by the existing sampler's thermal support. Boundary-block selection tests whether any species enters. The same face rate controls the Poisson event rate and the species particle-weight initializer. The legacy rule could suppress side flux on near-tangential faces because it applied a cold-beam test to the total drift speed. The corrected build retains the original gas state, wall, runtime selector, mesh and force sampling. A separate five-case MT run set at N500 retains the old rate and uses disjoint rank seeds, allowing a fixed-state contrast against the eight corrected repeats. That comparison uses one legacy-flux realization per state and therefore has conditional uncertainty.

The build receipt identifies the D3 base and SHA-256 of the two reviewed source overlays, and compares the generated source inventory against the D3 tree. The permitted generated changes are the two overlay files, checked-in AMPS preprocessing of macros and output prefixes, the opt-in flux macro, the RNG selector and the reference injection count. Date comments emitted during regeneration carry the build date. The launched binary must match the receipt, and the native stdout must confirm that normal-flux injection is enabled. The standalone linked test of the generated `rnd.o` checks all six ranks, re-seeding and reproducible initial draws. It exercises the RNG wiring and provides no bound on cross-stream correlation over a full run.

The six-rank linked RNG test passed with its AMPS object SHA-256 `13908b23494ef606b8f55fb788561f7e2700d80582cd7e506a07b52bbda7afe7`. Each of the three corrected builds has the same `rnd.o` digest. The runtime flags select pure MPI, and the D3 runtime calls the per-rank reseed before creating the mesh or any injected particles. [Linked probe log](../test_output/srcOrbiter/goce-convergence-mt-builds-20261221/rng-probe.log) · [RNG object hashes](../test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/rng-objects.sha256).

Every run requests 1,575 iterations. The production driver completes the first sample after the request, leaving seven disjoint windows of 25, 50, 100, 200, 400, 800 and 1,000 sampling slots. D3 samples before injection and movement. The first 25 slots capture 24 moves with native normalization by 25 slots. The primary estimate uses slots 1,576 through 2,575, covering moves 1,575 through 2,574 after 1,574 global time steps of burn-in. Its exposure is 1,000 global time steps. The analysis checks all windows, reads the logged species time steps and particle weights, tests whether weight times the reference count is constant at each fixed state to the resolution of the logs, and reports the sampled exposure and late impact rates. Earlier windows measure fill and transient behavior. The late-window contrasts pair the 400- and 800-slot windows with the final window of the same realization. The paired seed standard error retains their covariance. A difference greater than two paired standard errors is a diagnostic flag with no multiplicity correction.

For a run, the independent-impact standard deviation of deceleration is \(10^6\sqrt{\hat t^\mathsf{T} C_F\hat t}/m\) in µm/s², where \(C_F\) is the native force covariance and \(\hat t\) is the unit flight direction. It is conditional on independent hits. Multiple hits by one particle, startup, and time-correlated flow can change the true uncertainty. For an epoch and level, the RMS native standard deviation characterizes one run. Dividing it by \(\sqrt R\) gives the independent-hit standard error of the mean of \(R\) equally weighted independent runs. The observed sample standard deviation of those same seed realizations estimates the actual repeat-to-repeat scatter. Its corresponding standard error is reported separately. Different flight states have distinct means and never enter a common seed-variance estimate.

Fit the slope of log RMS native standard deviation against log reference count at each epoch. The prescribed interval is −0.55 through −0.45. The fit to empirical seed standard deviations and its normal-seed F interval are reported as diagnostics. For each complete epoch and level, compute \(Q=\sum_i (a_i-\bar a_w)^2/\sigma_i^2\), where \(\bar a_w\) is the inverse-variance weighted mean and \(\sigma_i\) is the native impact estimate. Compare \(Q\) with the central 95% chi-square interval with 7 degrees of freedom. Also sum (Q) and degrees of freedom over disjoint complete cells and provide pointwise and pooled results. These are conditional diagnostics because the impact variances are estimated and the seed force estimates are assumed approximately normal. With 15 pointwise tests a single rejection can occur even when the model is correct. Report every rejection. Report signed changes in mean deceleration for each refinement pair, both combined standard errors and the two-standard-error descriptive comparison. A statistically unresolved change does not bound all discretization biases.

For the 0.2% goal at the production setting, compute `ceil[(SD / (0.002 × mean))²]` using the standard deviation of a single run and the same fixed-state mean. This sizes total equal-exposure independent runs under inverse-square-root scaling. Provide a native-impact estimate, an empirical seed estimate, and sizing with the one-sided 95% upper bound on seed standard deviation under independent normal repeats. Also show the distinct pointwise normal 95% half-width scenario and the actually achieved Student-t 95% mean interval. The estimated counts apply to one state at the sampled exposure. Eight repeats constrain individual variance imprecisely. The upper sizing calculation reports the effect of that uncertainty.

## Independent numerical controls at epoch 025

Hold the physical gas, 300 surface facets, wall, flight direction and spacecraft mass fixed. The auxiliary study has separate run IDs and starts from the qualified D3 build. Change one numerical control per case and use one independent realization per setting for an initial 2σ screen against the N500 midpoint mean. Add a same-seed baseline reproduction to test whether diagnostic instrumentation changes any physical force output. The latter is a replay and does not increase the independent replicate count.

| Control | Configuration | Exposure and isolation check |
|---|---|---|
| Baseline | 11,000 m/s characteristic speed, 0.2 m cut-cell resolution floor, symmetric offsets of 0.5 body widths on each axis | Compare all native force windows to corrected 025/N500 replicate 1 with the same seed. |
| Time step | 22,000 m/s characteristic speed and 250 reference particles instead of 500 to compensate the half time step in the weight initializer | Request 4,575 iterations. Pool the last two complete 1,000-slot samples, spanning moves 3,575–5,574 after 3,574 half steps of burn-in. The resulting physical duration matches the baseline. Verify each species weight and assess late force and impact rates. |
| Cut-cell resolution | Lower the requested near-surface floor from 0.2 m to 0.1 m. Retain the original mesh facets, offsets and reference count. | Regenerate the AMR mesh, measure finest cell dimensions and check the nominal domain. Adjust characteristic speed from a startup-only probe to recover the baseline global time step and statistical weight. |
| Domain and injection boundary | Move all lower and upper boundaries from 0.5 to 0.75 body widths away from the facet bounds, retaining the surface resolution rule. Set the reference count to 781.25, scaling it by the 1.25² geometric area ratio. | Verify actual bounds, block sizes, time step and all species weights. Adjust characteristic speed from the startup-only probe. Request 2,575 iterations and use the final 1,000-step window after the additional 1,000 pre-sample steps. Check late-window rates before interpreting the force comparison. Changes in realized AMR cell dimensions remain relevant when interpreting this domain perturbation. |

The isolated diagnostic builds print native mover counters after the last sample. `DomainBoundary` counts ordinary outward crossings. `Absorbed` separately counts surface absorption, which DRIA should not produce. The six native error counters enumerate mover-triggered removals. The corrected diagnostics independently count injections through the production callback and require total and species closure against ordinary escapes, absorption and particles remaining. The species tables also express the budget as molecules represented by the statistical weights. An added serialized particle byte follows whether a molecule has undergone a successful reflection, allowing independent closure of first reflections against reflected escape, absorption and remaining reflections. The full runs must record positive mover, first-reflection and reflected-escape counts. A cumulative interaction count captured at each sampling output must agree with the summed native surface hit counts. The last call to the stepper can move more particles after the last output. The audit records these additional events separately. The dormant `InsideBody` hook remains an untested body-penetration condition.

The output also records time step, bounds and physical window exposure. As a slow-particle timescale diagnostic, integrate each species' inward drifting Maxwellian number flux below the normal speed needed to cross the full box during burn-in. The diagnostic concerns injection at each box side. Actual times from a boundary to the body depend on trajectories and impact geometry. When the half-step case pools two intervals, its conditional covariance assumes independent hits across the disjoint intervals. Report the measured fill and late-window differences separately. The force comparison is a pointwise 2σ conditional screen using variation in the eight baseline seeds and the impact estimate of the one auxiliary run. A control needs completed native records, verified exposure and burn-in, and the loss audit before applying that criterion.

The corrected one-rank diagnostic smoke completed three startup windows. It closed the total and seven species particle inventories and the reflected inventory. The cumulative mover counter matched all 10,946 sampled surface hits and recorded another 178 interactions after the final output. The reflected budget tracked 10,859 first reflections, 107 ordinary reflected escapes and 10,752 reflected particles remaining. This short run exercises counter wiring. The production controls use six ranks, burn-in and full exposures. [Smoke receipt](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/inventory-smoke/result.json).

The first six-rank inventory build changed the deterministic particle sort key after the tracer marked reflected particles. Its force records matched the corrected run through the third window and diverged afterward. Keep that replay failure in the original auxiliary directory. The revised isolated build verifies that the tracer occupies an existing alignment byte before the two exosphere fields, with the same native offsets and record stride. It restores the original padding value in the temporary sort input. The real particle retains its tracer byte through MPI exchange. The revised replay uses a separate run directory and repeats the same exact-force criterion.

## Completed legacy diagnostics and corrected replay

All 120 legacy primary records and both N1000 supplements passed the native-output audit. The conditional reported-σ slopes ranged from −0.50083 to −0.49795. Fourteen of fifteen nominal seed-scatter checks met the pointwise criterion. The 050/N31.25 cell had two-sided p = 0.01979. The pooled p-value was 0.38895. One refinement contrast exceeded two empirical standard errors at 013 between 125 and 500. Late-window flags occurred at 013/N125, 013/N500, and 025/N125, plus the separate two-run N1000 diagnostic. These results describe the legacy experiment and retain the generator and inflow limitations identified above. [Legacy summary](../test_output/srcOrbiter/goce-convergence-20261221/analysis-final/summary.json) · [Numerical tables and figures](../test_output/srcOrbiter/goce-convergence-20261221/analysis-final/).

The revised six-rank diagnostic replay matched all seven corrected native force records and the complete force-component history exactly. The native record stride remained 84 bytes and the reflected marker occupied byte 73, before the exosphere fields at bytes 76 and 80. The cumulative interaction count reconciled with every saved window. Total and species inventories and the reflected subset closed with zero counted mover errors. The replay tracked 617,380 first reflections, 553,246 ordinary reflected escapes and 64,134 reflected model particles remaining. The gas-on-body deceleration was 8.6120348 µm/s² after 5.5058646 ms of burn-in and over 3.4980080 ms of exposure. This equivalent replay qualifies the instrumentation for the controlled numerical runs. [Exact replay receipt](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/replay-fixed/run-baseline/result.json).

## Completed corrected results

The native audit accepted all 120 corrected records. The mean impact count scaled as the reference count to exponents 0.99829–1.00205 and all five native uncertainty exponents (−0.50201 to −0.49832) passed the prescribed interval. Empirical seed-scatter exponents ranged from −0.51164 to −0.31292. All five of their pointwise normal-seed intervals included −0.5. Fourteen of 15 pointwise seed-scatter screens passed. Epoch 001 at N500 exceeded the upper limit, with Q = 19.12 on 7 degrees of freedom, two-sided p = 0.01564, and about 2.73 times the independent-impact variance. The pooled screen had Q = 106.17 on 105 degrees of freedom and p = 0.89948. [Scaling](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/scaling.csv) · [Group metrics](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/group-metrics.csv) · [Pooled seed scatter](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/pooled-seed-scatter.csv).

| Epoch | Mean deceleration (µm/s²) | Native impact mean SE (%) | Empirical mean SE (%) | Empirical Student-t 95% half-width (%) | Total repeats for 0.2% SE | With one-sided 95% upper SD |
|---|---:|---:|---:|---:|---:|---:|
| 001 | 8.62733 | 0.13789 | 0.22767 | 0.53835 | 11 | 34 |
| 013 | 11.39302 | 0.14158 | 0.14915 | 0.35268 | 5 | 15 |
| 025 | 8.61969 | 0.13664 | 0.15920 | 0.37645 | 6 | 17 |
| 038 | 11.23745 | 0.14278 | 0.08453 | 0.19988 | 2 | 5 |
| 050 | 8.66375 | 0.13649 | 0.16899 | 0.39959 | 6 | 19 |

The eight N500 runs meet the 0.2% one-SE goal at four of five epochs. Only 038 meets a 0.2% pointwise Student-t 95% half-width. The upper-SD column quantifies uncertainty in the empirical standard deviation under independent normal repeats. Using that upper SD with a normal 95% half-width target instead gives 129, 56, 63, 18 and 71 total repeats. The single-state sizing applies to the sampled exposure and force observable shown here. [Precision table](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/production-precision.csv) · [Precision figure](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/goce-production-precision.pdf).

One of 15 refinement contrasts exceeded two empirical standard errors. At 025, the 500-minus-31.25 mean change was −0.08815 µm/s² with combined empirical SE 0.04171 µm/s². Eight of 30 paired late-window comparisons exceeded two empirical standard errors. They occurred at 001/N125 (400 slots), 013/N31.25 and 013/N125 (800 slots), 025/N125 (800 slots), 025/N500 (400 slots), 050/N31.25 (800 slots) and 050/N125 (both). These pointwise flags remain in the report and limit claims of steady convergence at every state. [Refinement contrasts](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/mean-contrasts.csv) · [Late-window contrasts](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/late-window-contrasts.csv).

The three 025 numerical perturbations passed the declared 2σ pointwise screen for all Cartesian forces and along-track deceleration. All variants matched the 3.498008 ms sampling exposure, projected area and logged species weights. All four six-rank jobs closed the total, individual species and reflected inventories, with positive mover and reflected-escape counts and zero counted mover errors or absorption. The geometry variants regenerated their meshes. The domain case changes the realized AMR as well as the box and offers a local domain-and-injection sensitivity check. The dormant body-penetration condition remains untested. [Numerical control summary](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/analysis-final/summary.json) · [Exposure and force figure](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/analysis-final/goce-025-discretization-controls.pdf).

| Control | Step (µs) | Burn-in (ms) | Mesh blocks | Deceleration change (µm/s²) | Combined conditional SE (µm/s²) |
|---|---:|---:|---:|---:|---:|
| Half-step | 1.749004 | 6.250940 | 2360 | −0.05403 | 0.03593 |
| Fine cut-cell | 3.498008 | 5.505865 | 5552 | +0.00530 | 0.03603 |
| Larger domain | 3.498008 | 9.003873 | 1632 | −0.03475 | 0.03595 |

The fine control used a 5,500 m/s characteristic speed after its startup probe and the domain control used 13,750 m/s. Across y and z faces in the baseline, 47–71% of incoming N₂ flux had normal speeds below those needed to traverse the entire box during burn-in. For the half-step and larger-domain cases the ranges were 38–61% and 30–51%, respectively. A full-width traversal requires a larger displacement than first arrival at the body. Interpret these inflow timescales together with the observed late-window force and hit rate. [Face-by-species exposure](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/analysis-final/slow-inflow-exposure.csv).

The five separate MT legacy-flux records passed native audit. Corrected-minus-legacy deceleration ranged from −0.03263 to +0.08817 µm/s². Only 025 exceeded twice its combined conditional SE, with a +0.08472 µm/s² change (+0.983%) and SE 0.03485 µm/s². This contrast holds the flight state and RNG choice fixed and changes the inflow implementation. Its old-rule sample consists of one seed per state. [Flux contrast](../test_output/srcOrbiter/goce-convergence-mt-legacy-flux-20261221/analysis-final/flux-contrast.csv) · [Flux contrast figure](../test_output/srcOrbiter/goce-convergence-mt-legacy-flux-20261221/analysis-final/goce-mt-inflow-flux-contrast.pdf).

## Legacy run reproduction

Use the instrumented D3 revision `079617526077489cacb81b1ac7ac6034b56f854c`, GCC 9.4.0, Open MPI 4.0.3 and OpenMP disabled. The qualifier uses the archived D3 executable for N500 with SHA-256 `30c6754e32833a50b5a59f8e305f511b1b9bb99532ca43f99e9b17064fdb338c`. Regenerate the two coarse builds in isolated copies of that snapshot using the normal `make amps` path. Only the reference injection normalization and preprocessor date comments differ in generated sources.

```bash
campaign=test_output/srcOrbiter/goce-convergence-20261221
builds=test_output/srcOrbiter/goce-convergence-builds-20261221-tYhMbpTm
pilot=test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4

# Prepare a new set of decks and build paths for a reproduction.
python3 -B srcOrbiter/tool/goce_expanded_convergence.py prepare "$campaign-reproduction"
python3 -B srcOrbiter/tool/goce_convergence_compile.py "$builds-reproduction" 31.25
python3 -B srcOrbiter/tool/goce_convergence_compile.py "$builds-reproduction" 125

# Example worker. Use disjoint physical CPU allocations for parallel queues.
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0-5 \
  python3 -B srcOrbiter/tool/goce_expanded_convergence.py launch "$campaign-reproduction" \
  500 "$pilot/build-N500.json"

# Reaudit completed native output and regenerate all CSVs and figure formats.
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_convergence_report.py \
  "$campaign" "$campaign/analysis-reproduction" \
  --build "$builds/build-N31.25.json" --build "$builds/build-N125.json" \
  --build "$pilot/build-N500.json" --build "$pilot/build-N1000.json"
```

Run the launcher for 125 and 31.25 against their new receipts to dispatch the remaining planned selections. The native audit checks the executable, deck, mesh, species, condition and seed receipts, all force windows, and their momentum and power partitions. The report emits data tables for each run, species weight, sampling window, group, contrast, scaling diagnostic, seed-scatter test and sizing estimate. Figures are derived directly from those same metrics and emitted as 300 dpi PNG, vector EPS and PDF. Specify a fresh analysis directory. `--allow-incomplete` permits monitoring without treating outstanding jobs as complete. A nonzero exit identifies an audit or execution error or an incomplete final report.

The first statistical launch lost access to local MPI sockets during its rank probe. The two failed preflight records are retained under their job directories and no solver ran during those attempts. The successful retry used an authorized local MPI environment. The primary legacy statistical jobs used CPUs 0–5, 6–11 and 12–17. A separate default-RNG and legacy-flux auxiliary attempt received SIGTERM during integration on logical CPUs 24–29. Its unfinished output is preserved outside the corrected controls. Timings obtained while workloads overlap on SMT siblings include contention.

## Corrected run reproduction

Run from the AMPS checkout. The archived primary plan records the meshes, seven-species table, wall and per-state hashed conditions. The corrected rank seeds are 2015200000–2015200719, auxiliary selections 2015300000–2015300029 and MT legacy-flux contrast 2015400000–2015400029. The diagnostic baseline reuses the first corrected 025/N500 rank block for its exact replay. The actual auxiliary jobs ran on CPUs 18–23. The commands use a single six-core CPU set serially and can run concurrently on separately allocated sets of six physical cores. [Frozen plan and input hashes](../test_output/srcOrbiter/goce-convergence-mt-20261221/plan.json) · [N500 build receipt](../test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json).

### Longer burn-in follow-up

The independent review flagged repeat scatter at 001/N500, window dependence
at 025/N500 and the N500 versus N31.25 contrast at 025. The follow-up fixes
those three cells, eight fresh six-rank seeds per cell, and the existing
normal-flux DRIA settings before opening the new force histories. The 24
selections use the audited N500 and N31.25 Mersenne Twister executables.
The source deck changes only the seed and requested integration length.
The mesh, volume resolution, species steps and particle weights are held fixed.

Keep the original 1,000-slot estimate at slots 1576–2575 and collect three
more disjoint 1,000-slot estimates at 2576–3575, 3576–4575 and 4576–5575.
The last window covers 1,000 moves after 4,574 global steps of burn-in.
After all eight repeats pass audit, compare each later window with the
first at the same seed. Report both along-track deceleration in µm/s² and
impact rate in hits per move. Means and paired standard errors use the
eight independent realization differences. The two-standard-error screen
is pointwise and shares the earlier window across contrasts. Also report
seed scatter, mean standard error and 95% intervals using the last window
and the exposure-weighted average of the three later windows. The 0.2%
single-run and mean precision screens retain their original meanings.
Use independent-seed standard errors for the final-window 025 refinement
contrast. The three-cell design addresses the earlier flags. The five-state
convergence claim, physical facet refinement, isolated injection distance
and direct inside-body particle checks remain separate open tests.

From the AMPS root, run the following with the archives and local flight
helpers referenced above. Use fresh directories for replay and analysis.

```bash
base=test_output/srcOrbiter
followup="$base/goce-phase3a-burn-in-replay"
driver=srcOrbiter/tool/goce_burn_in.py
/usr/bin/python3 -B "$driver" prepare "$followup" \
  "$base/goce-convergence-mt-20261221" "$base/goce-convergence-normal-mt-builds-20261221"
# Run these on separate groups of six physical cores when both are available.
taskset -c 0-5 /usr/bin/python3 -B "$driver" launch "$followup" --level 500
taskset -c 6-11 /usr/bin/python3 -B "$driver" launch "$followup" --level 31.25
# Monitor either queue. Omit --allow-incomplete for the final analysis.
/usr/bin/python3 -B "$driver" report "$followup" "$followup/analysis" --allow-incomplete
```

The first campaign is preserved under
[goce-phase3a-burn-in-20261222](../test_output/srcOrbiter/goce-phase3a-burn-in-20261222/).
Its frozen plan stores input and build digests and disjoint rank seeds
2015500000–2015500143. Native loops, force histories, rank receipts and
completed run checks are stored per selection. The report re-audits each
completed force history, separates pending, running and error statuses, and
prints nominal statistical checks only for complete cells. Local Open MPI
requires access to sockets. The initial restricted preflight transcripts
are preserved, and the authorized retry started both six-rank queues.
The first N31.25 solve completed with exit code zero in 300 s. The first
wrapper compared a tuple with a list in its log check and recorded an audit
error. The corrected check reproduced all seven printed steps and weights
against the reference run and passed all ten native windows. The campaign
preserves the failed receipt and the first native output. The two queues
continue with `--retry-errors`, which re-audits a completed solver output
before considering a new attempt. The first status snapshot records one
audited, two running and 21 pending selections. No cell has eight audited
seeds yet. The measured low-count start suggests tens of minutes for that
queue. The high-count queue is expected to take several hours, depending
on host contention.

### Regenerate the archived analyses

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
base=test_output/srcOrbiter
campaign="$base/goce-convergence-mt-20261221"
builds="$base/goce-convergence-normal-mt-builds-20261221"
controls="$base/goce-numerical-controls-normal-mt-20261221"
legacy="$base/goce-convergence-mt-legacy-flux-20261221"
legacy_build="$base/goce-convergence-mt-builds-20261221/build-N500.json"
reports=$(mktemp -d "$base/goce-corrected-reaudit-XXXXXXXX")

/usr/bin/python3 -B srcOrbiter/tool/goce_convergence_report.py "$campaign" "$reports/primary" \
  --build "$builds/build-N31.25.json" --build "$builds/build-N125.json" --build "$builds/build-N500.json"
/usr/bin/python3 -B srcOrbiter/tool/goce_control_convergence.py report \
  "$controls/replay-fixed" "$campaign" "$reports/numerical-controls"
/usr/bin/python3 -B srcOrbiter/tool/goce_convergence_flux_contrast.py \
  "$legacy" "$campaign" "$reports/flux-contrast" "$legacy_build" "$builds/build-N500.json"
/usr/bin/python3 -B srcOrbiter/test/test_goce_convergence.py -v
```

### Rebuild and run the fixed selections

Use the two reviewed source overlays whose digests the N500 build receipt lists. The commands below take the archived copies from that verified build. They repeat the frozen seeds in fresh directories for computational reproduction. The resulting repeats do not add to the statistical sample.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
base=test_output/srcOrbiter
repro=$(mktemp -d "$base/goce-corrected-reproduction-XXXXXXXX")
campaign="$repro/primary"
builds="$repro/builds"
controls="$repro/numerical-controls"
legacy="$repro/legacy-flux"
legacy_build="$repro/legacy-build/build-N500.json"
reviewed="$base/goce-convergence-normal-mt-builds-20261221/tree-N500/srcOrbiter"
overlay=("$reviewed/BoundaryInjection.cpp" "$reviewed/NormalFlux.h")
design=srcOrbiter/tool/goce_expanded_convergence.py
compiler=srcOrbiter/tool/goce_convergence_compile.py
control_tool=srcOrbiter/tool/goce_control_convergence.py

/usr/bin/python3 -B "$design" prepare "$campaign" --rng mersenne-twister
/usr/bin/python3 -B "$design" prepare "$legacy" --rng mersenne-twister --legacy-flux-contrast
for level in 31.25 125 500; do
  /usr/bin/python3 -B "$compiler" "$builds" "$level" \
    --rng mersenne-twister --normal-flux-overlay "${overlay[@]}" --make-jobs 6
done
/usr/bin/python3 -B "$compiler" "$repro/legacy-build" 500 --rng mersenne-twister --make-jobs 6
for control in baseline half-step fine-cut-cell larger-domain; do
  /usr/bin/python3 -B "$control_tool" build "$controls" "$control" \
    --normal-flux-overlay "${overlay[@]}" --make-jobs 6
done

tree="$builds/tree-N500"
mpicxx -std=c++17 -O2 -I "$tree/build/general" srcOrbiter/test/goce_convergence_rng.cpp \
  "$tree/build/general/rnd.o" -o "$repro/rng-probe"
taskset --cpu-list 0-5 mpiexec --bind-to none -n 6 "$repro/rng-probe" 2015200000

for level in 500 125 31.25; do
  taskset --cpu-list 0-5 /usr/bin/python3 -B "$design" launch \
    "$campaign" "$level" "$builds/build-N$level.json"
done
taskset --cpu-list 0-5 /usr/bin/python3 -B "$design" launch "$legacy" 500 "$legacy_build"

taskset --cpu-list 0-5 /usr/bin/python3 -B "$control_tool" run "$controls" baseline "$campaign"
for control in fine-cut-cell larger-domain; do
  taskset --cpu-list 0-5 /usr/bin/python3 -B "$control_tool" run "$controls" "$control" "$campaign" --probe
  taskset --cpu-list 0-5 /usr/bin/python3 -B "$control_tool" run "$controls" "$control" "$campaign"
done
taskset --cpu-list 0-5 /usr/bin/python3 -B "$control_tool" run "$controls" half-step "$campaign"

/usr/bin/python3 -B srcOrbiter/tool/goce_convergence_report.py "$campaign" "$repro/primary-report" \
  --build "$builds/build-N31.25.json" --build "$builds/build-N125.json" --build "$builds/build-N500.json"
/usr/bin/python3 -B "$control_tool" report "$controls" "$campaign" "$repro/numerical-controls-report"
/usr/bin/python3 -B srcOrbiter/tool/goce_convergence_flux_contrast.py \
  "$legacy" "$campaign" "$repro/flux-contrast-report" "$legacy_build" "$builds/build-N500.json"
```
