# GOCE numerical configuration candidate

## Candidate settings

For further development comparisons, retain the corrected normal-drift
boundary flux and Mersenne Twister generator with six single-threaded MPI
ranks and recorded disjoint rank-seed blocks. Use the original GOCE BDF,
volume-mesh settings, outer source and removal boundary, and force-free
cut-surface mover. The numerical evidence uses the seven-species
co-rotating NRLMSIS 2.1 states and the uniform 400 K DRIA wall with
convention-A input 0.82. Keep the native projected-area convention and use
body-frame force components and inertial along-track deceleration for
the comparisons.

Use reference injection normalization 500 and the native schedule
`25,50,100,200,400,800,1000,1000,1000,1000` for fixed-state tests of the
candidate. With sampling before moving, the pooled final three windows
have 3,000 moves after 2,574 moves of burn-in. The characteristic speed
is 11,000 m/s in this baseline recipe. The realized step is checked for
each state. At 025 it is 3.4980080343713608 µs, corresponding to 9.004 ms
of burn-in and 10.494 ms of exposure. The eight-seed archive supports
this long N500 design at 001 and 025. The three other tested epochs
have independent evidence only for the shorter 1,000-move force
window. These are candidate settings for the development experiment.
The production configuration remains unfrozen.

## Precision, uncertainty and cost

The reporting tool reopened the audited force and component histories
of 144 corrected trajectories in 18 fixed-state cells and confirmed
that their rank seed identifiers are disjoint. The empirical
single-realization standard deviation, ensemble standard error and
pointwise Student-t interval answer separate questions. In the table
below all quantities are percentages of the state-specific mean
deceleration, and each row uses eight seeds.

| Case at N500 | Moves sampled | Single-run SD | Ensemble SE | 95% interval half-width | Seeds for a 0.2% 95% half-width | With 95% upper SD |
|---|---:|---:|---:|---:|---:|---:|
| 001 | 1,000 | 0.6439% | 0.2277% | 0.5383% | 43 | 132 |
| 013 | 1,000 | 0.4219% | 0.1491% | 0.3527% | 20 | 58 |
| 025 | 1,000 | 0.4503% | 0.1592% | 0.3764% | 22 | 66 |
| 038 | 1,000 | 0.2391% | 0.08453% | 0.1999% | 8 | 21 |
| 050 | 1,000 | 0.4780% | 0.1690% | 0.3996% | 25 | 74 |
| 001 | 3,000 | 0.1857% | 0.06566% | 0.1553% | 6 | 14 |
| 025 | 3,000 | 0.1028% | 0.03634% | 0.08594% | 4 | 6 |

For the short schedule, all five single-realization SDs exceed 0.2%.
Four ensemble standard errors and one pointwise interval half-width
meet 0.2%. Increasing the number of realizations reduces ensemble
standard error. The single-realization SD criterion refers to the
specific particle weight and physical exposure of one run.

The empirical body-frame force covariance across seed realizations is
reported in N², both for one realization and for the average of the
eight runs. Projecting that matrix with the recorded unit flight
tangent and spacecraft mass gives the along-track standard error. A
separate conditional covariance uses the native independent-impact
covariance. Window coefficients enter that calculation squared. The
empirical seed covariance retains trajectory-level correlations between
sample windows. In particular, the three late windows at 025/N500
have a negative cross-window covariance contribution in the eight
observed realizations. Their pooled empirical variance is 25.4% of the
value formed by setting those covariances to zero. The nominal pooled
scatter test flags underdispersion with \(p=0.0343\). This limits use
of the 0.08594% interval as planning evidence for other states.

The seed sizing solves for the Student-t half-width at fixed run
duration, first with the observed seed SD and then with its
one-sided 95% chi-square upper bound under independent normal seed
estimates. These are local planning scenarios. They do not extrapolate
in particle count, exposure or orbital state. Archive median wall
times for the N500 long schedule were 731 s at 001 and 726 s at 025 on
six cores. Multiplying the sizing scenarios by these measured medians
gives 7.31 or 17.1 rank-hours at 001 and 4.84 or 7.26 rank-hours at
025. The cost table retains actual minimum and maximum elapsed times,
and thread and host contention can shift timings. These figures provide
state-specific planning inputs and leave whole-arc cost unresolved.

## Retained numerical findings

- The primary corrected campaign retained a 001/N500 seed-scatter
  flag, eight late-window flags and one particle-count refinement
  flag. The eight new Round 1 seeds did not reproduce the original
  001/N500 short-window scatter rejection.
- Round 1 retains the 025/N31.25 first late-window deceleration flag
  of −0.09484 µm/s² with SE 0.03045 µm/s². The atomic-oxygen impact
  count dominates the descriptive attribution, with an interval
  containing zero for the aggregate impact-count term. No burn-in
  bias mechanism is established.
- Round 2 isolated AMR refinement at N31.25 missed the two-SE
  screens for transverse Y and Z. Natural planar subdivision coupled
  to volume refinement missed force X and along-track. Retaining
  the original volume mesh separated the tessellation control and
  all its observed contrasts stayed within two SE.
- The same-grid interior injection study kept the outer removal
  boundary and matched the anticipated incoming rate at each face.
  At 025 its along-track difference was −0.00425 µm/s² with SE
  0.02578 µm/s² and interval half-width 0.706% of baseline. This
  remains wider than the precision target.

The archived flags remain in the configuration evidence file. Body-frame
force component comparisons are pointwise and retain their signed values.
A wide interval around a small change does not bound bias at 0.2%.
[Round 1 evidence](GOCE_PHASE3A_ROUND1.md) · [Round 2 controls](GOCE_PHASE3A_ROUND2.md) ·
[Interior-source control](GOCE_INTERIOR_INJECTION.md).

## Focused finer-grid repeat

The prespecified N125 follow-up targets the transverse AMR sensitivity
at 025. It retains the reviewed finer-grid recipe, whose cell dimensions
halve and whose domain and physical step match the original case.
Using four times the Round 2 normalization reduces the particle weight
at fixed physical inflow. Six new finer-grid realizations are compared
with the eight independent archived N125 baseline realizations, at the
original 1,574-move burn-in and 1,000-move exposure. This uses matching
source and sample durations on both grids. The count per step is four
times the earlier N31.25 control. Its shorter window gives four thirds
of the nominal sample particle exposure of that control. The N500
long-window candidate is a separate configuration.
The comparison keeps the original independent two-SE screen and
reports the pointwise Welch interval. The Round 2 flags remain part of
the evidence irrespective of this result.

For scale, the archived N125 single-run standard deviations of force Y
and Z are 1.488×10⁻⁵ and 1.521×10⁻⁵ N, respectively. An equal-variance
planning scenario for eight reference and six finer-grid realizations
gives two-SE widths of 1.608×10⁻⁵ and 1.643×10⁻⁵ N. The older N31.25
contrasts have magnitudes of 3.398×10⁻⁵ and 1.722×10⁻⁵ N. The result
uses the observed variances of the new and old groups. The planning
scenario supplies neither an AMR effect estimate nor a qualification
threshold.

All six new runs completed and passed native force and particle audits.
The new grid contained 5,552 blocks, with the same emitted volume mesh
as in the Round 2 finer-grid control. The weights and time step matched
the N125 baseline. The late sample contained 68,610–68,837 impacts per
run. Wall times including native audit ranged from 84.3 to 122.9 s,
with a median of 87.0 s on six physical cores.

| Observable | Finer minus baseline | Combined SE | Pointwise 95% interval |
|---|---:|---:|---:|
| Body-axis X force (N) | +2.137×10⁻⁵ | 3.576×10⁻⁵ | [−5.727×10⁻⁵, +1.000×10⁻⁴] |
| Body-axis Y force (N) | −1.137×10⁻⁵ | 9.141×10⁻⁶ | [−3.188×10⁻⁵, +9.135×10⁻⁶] |
| Body-axis Z force (N) | +1.032×10⁻⁵ | 9.203×10⁻⁶ | [−1.028×10⁻⁵, +3.092×10⁻⁵] |
| Along-track deceleration (µm/s²) | −0.02117 | 0.03569 | [−0.09964, +0.05730] |

All four N125 contrasts meet the two-SE screen. The prior transverse
misses remain known outcomes at the N31.25 long-window setting. The
N125 case uses a different particle count and exposure, so the earlier
misses cannot be dismissed on this evidence. The current along-track
95% half-width is 0.909% of the reference mean. The 0.2% precision
and qualification gates remain unresolved.
[Finer-grid force and design results](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/analysis-final/).

## Reproduction

The commands use the frozen archive paths in the drivers. Set a fresh
output directory and use six open physical cores for each linked run.

```bash
run=test_output/srcOrbiter/goce-round3-numerics-replay
driver=srcOrbiter/tool/goce_fine_amr_precision.py
/usr/bin/python3 -B "$driver" prepare "$run"
taskset -c 0-5 /usr/bin/python3 -B "$driver" build "$run"
for replicate in 1 2 3 4 5 6; do
  taskset -c 0-5 /usr/bin/python3 -B "$driver" run "$run" "$replicate"
done
/usr/bin/python3 -B "$driver" report "$run" "$run/fine-analysis"
/usr/bin/python3 -B srcOrbiter/tool/goce_configuration_evidence.py "$run/candidate" \
  --fine-results "$run/fine-analysis"
```

The last command can generate the archive-only evidence without
`--fine-results`. The source archives, reviewed builds, runtime decks
and all covariance histories are required. Tables do not embed these
inputs. This report introduces no new flight-observation scoring.
[Frozen N125 plan and configuration evidence](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/).

## Normal production build integration

The integration driver exercises the standard `Config.pl` and `make`
entry points with the tracked `srcOrbiter` injection, mover, runtime input
and force recorder. It exports the recorded AMPS, SWMF `share` and `util`
revisions into a private build tree. It derives a private application
configuration from `input/goce-flight.conf` with explicit opt-ins for
normal-flux injection and Mersenne Twister. The installed particle
normalization is N500. Build checks read back the generated switches,
compile the stock collisionless cut-surface mover and record source,
generated file, executable and SHARE library hashes.

Both linked jobs use `two-orbits-025` at 2013-10-28 22:29:21.322875 UTC
with the archived GOCE mesh and attitude, seven-species NRLMSIS 2.1
inflow, and the documented 1,002.152 kg comparison mass. The wall is
uniform DRIA at 400 K with input energy accommodation 0.82 for each gas
species. The simulated gas density is 7.19911328328955×10⁻¹¹ kg/m³,
with a neutral temperature of 1,028.333307 K. The model deck and the
conditions receipt preserve the full precision of these inputs.
Jobs require six physical MPI ranks with one thread per rank. The native
`--check-input` command resolves the case, seed and iteration request in
advance. The normal run must emit the corrected-inflow marker and the
same AMR volume mesh, global weights and time steps as the archived
N500 baseline. Native force history, component covariance, exposure and
provenance pass through the existing convergence audit.

- The historical prefix uses the archived rank seeds and copies three
  archived cache files after checking their hashes. AMPS loads the
  archived external normals and center-node measures. It generates
  the volume topology under its provisional signature and renames that
  file. The emitted volume mesh must match the baseline. The first five
  force-history and component records are checked for byte identity after
  775 sampling slots. This gate checks replay of one specific trajectory.
- The independent single realization uses six previously unused rank
  seeds, beginning at `2015640000`, and fresh volume and normal-cache
  initialization. It pools the last three 1,000-slot windows of the
  same long-window recipe after 2,574 mover advances. Its conditional
  hit uncertainty describes this run. The archived ensemble still
  supplies the precision estimate across independent realizations.

From the workspace root, use a fresh output location under the checkout
and reserve six physical cores. The build installs the standard make
definitions in the private tree, then links against the pinned SHARE
sources. The driver uses the previous study archives under
`test_output/srcOrbiter` and the existing GOCE execution and audit
helpers under `studies/spacecraft_drag/flight`. `build.json`, the run
manifests and `integration-receipt.json` record the exact commands and
evidence hashes.

```bash
run=test_output/srcOrbiter/goce-normal-build-replay
driver=srcOrbiter/tool/goce_integration_configuration.py
/usr/bin/python3 -B "$driver" prepare "$run"
taskset -c 0-5 /usr/bin/python3 -B "$driver" build "$run"
taskset -c 0-5 /usr/bin/python3 -B "$driver" run "$run" historical-prefix
taskset -c 0-5 /usr/bin/python3 -B "$driver" run "$run" independent
/usr/bin/python3 -B "$driver" finalize "$run"
```

This integration evaluates production wiring at one verified GOCE
state. Production configuration qualification remains open at the 0.2%
target, with the earlier startup, precision and AMR findings retained.

The pinned AMPS revision `0a706ff4adf4a423a2d8a5c476574ddf34a1bd58`
linked with GNU 9.4.0 and Open MPI 4.0.3. The historical prefix passed all
five record comparisons byte for byte in each JSONL file. The last
400-slot window contained 110,216 impacts and yielded 8.54600945 µm/s²
along-track deceleration. The emitted volume mesh and the seven logged
steps and weights matched the baseline. This run finished in 81.2 s
including audit. The initial fresh-tree attempt lacked installed make
definitions. Its logs are preserved, and the linked result uses the
standard `-install=s` setup shown in the driver.
[Normal build and exact prefix](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/).

The independent run passed the native audit in 669.1 s. The final
3,000 mover advances produced 830,341 impacts, 8.62345232 µm/s² of
along-track deceleration and 0.01922823 µm/s² of conditional hit
standard deviation. Its body-frame force was
\((-8.63225229\times10^{-3}, -7.32832509\times10^{-4}, -1.67942780\times10^{-5})\) N,
with a projected area of 1.15045322 m². All seven printed step and
weight values and the emitted volume mesh matched the archived
baseline. The archived eight-seed long-window mean at this state is
8.61070090 µm/s². The new run supplies one independent trajectory.
[Integrated numerical receipt](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/integration-receipt.json).

The existing RNG probe linked with `rnd.o` from this clean build. On
all six ranks, the first eight draws matched the standard-library
reference and exact reseeding reproduced those draws. All six first
draws differed. The probe runs separately from the solver and checks
the RNG linkage. The 17 convergence-tool tests and four numerical
invariance-tool tests passed.
[Linked RNG probe output](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/rng-probe-linked.log).

## Long-window qualification at the remaining fixed states

The 23 December 2026 extension covers the other three states in the
original five-state numerical study, 013, 038 and 050. The experiment
uses the same N500 executable as the archived 001 and 025 long-window
ensembles. Its digest is
`12ca82934945d2f2a37c17ece90d2cc41383f6d630b0594cdd213689cbeafdde`.
The build receipt identifies the corrected normal-drift flux overlay and
Mersenne Twister selection. The flight inputs and DRIA force calculation
are unchanged between the separate normal-build integration at
`0a706ff` and `9492906`. The newer surface library adds laboratory beam
options. By retaining the archive executable, the extension holds the
software constant across the five-state design. Qualification of the
latest executable at the new states requires its own native evidence.

The deck for each selection changes the base seed and iteration request
from its earlier 1,000-move reference. Inflow and attitude are unchanged.
The plan assigns eight independent six-rank runs to each state, with a
distinct seed for every rank. It reserves all 144 rank seeds from
`2015700000` to `2015700143` before any new force is calculated. The
previous build and conditions digests and the realized volume mesh,
time steps and weights are checked. Each run uses 2,574 mover advances
for startup and three disjoint 1,000-move windows for the pooled result.
[Frozen plan](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/burn-in-plan.json)
· [Build receipt](../test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json).

Evaluate startup sensitivity with the registered within-seed contrasts
of each later window against the first 1,000-move window, for force
projected onto the flight direction and for impact rate. Compare the
absolute mean contrast with two paired standard errors as before.
Estimate the pooled-force single-run SD, the SE of the eight-run mean and
the pointwise 95% Student-t interval half-width separately. Each has a
distinct 0.2% report field. Publish cell statistics only after all eight
independent runs in that state have passed the native force audit. The
previous V8 scatter and V9 invariance outcomes remain separate.

For comparison, the archived N125 AMR experiment at 025 gives between-run
SDs of 0.06721 µm/s² on the original grid and 0.06524 µm/s² on the fine
grid. Holding those observed SDs and both run designs fixed, the pointwise
Welch interval for the difference would need 115 runs per grid for a
half-width below 0.2% of the original-grid mean. This is a cost scenario
for the AMR contrast at N125. It gives no power estimate at N500 or a
bound on the AMR contribution to drag bias.
[Archived AMR contrast](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/analysis-final/contrasts.csv).

The existing runner can launch all pending selections on one lane or a
specific replicate on six physical cores. Run the commands from AMPS.
Choose an empty analysis directory for each report.

```bash
campaign=test_output/srcOrbiter/goce-phase4a-long-n500-20261223
driver=srcOrbiter/tool/goce_burn_in.py
taskset -c 0-5 /usr/bin/python3 -B "$driver" launch "$campaign" \
  --level 500 --case two-orbits-013 --replicate 1
/usr/bin/python3 -B "$driver" report "$campaign" "$campaign/status-check" --allow-incomplete
```

The `prepare --extend-n500` mode creates the fixed design from the primary
convergence archive and the N500 build receipt. The older prepare mode
retains its original case and seed selection. Reopening all 24 runs of
the earlier study regenerated its runs, window summaries, paired
contrasts and cell statistics byte for byte.
