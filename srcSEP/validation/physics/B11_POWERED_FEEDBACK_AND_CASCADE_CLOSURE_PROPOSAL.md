# Track B remaining development proposal

Draft for independent review, revised 7 December 2026. The
[B11 benchmark plan](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md) remains the
acceptance contract. This proposal describes how to complete its open
development and qualification work.

On 8 December 2026 the owner removed the B9 execution-time cap.
For its matched-mesh and refusal handoff, use the uncapped persistent
campaign in the [B9 development proposal](B9_REMAINING_DEVELOPMENT_PROPOSAL.md).
The comparisons to the former cap below document historical B9 sizing.
The B11 independent kinetic benchmark retains its own weekly allocation.

## 1. Starting point and scope

The existing stationary, one-active-branch FTE-Dmumu path evolves both
legacy representations through the real mover and wave owner. Integrated
storage evolves one magnetic energy per branch with a fixed spectral
shape. Resolved storage evolves the branch's individual magnetic-energy
bins. The independent B11 kinetic solver, fixed-wave and exchange-off
controls, and native observation and work ledgers are in place. The
current B11 CLI offers `--suite smoke` and `--suite controls`. The weekly
controls retain the two powered-feedback `SKIP` rows and exercise the
signed cascade-off disposition. The scored `--suite feedback` depends
on feasibility and owner review. [Runner](../../test/run_b11_legacy_benchmark.py) · [Case contract](../../test/b11_benchmark_contract.py) · [Signed disposition](b11_cascade_disposition.json)

| Gate | Evidence available | Work remaining |
|---|---|---|
| B9 handoff | Signed exchange implementation and stationary linked evidence. Integrated long pairs and resolved weight and host-step refinements provide development data. | Bind the dated acceptance and applicable powered matched-mesh and refusal receipts for **each** representation. Reuse qualifying receipts if available. Where a formal powered result still lacks those receipts, use the shared scoring infrastructure below to fill the gap under the B9 contract. |
| B10 restart | The accepted MPI restart evidence covers 126 native checks and 15 physical layout comparisons. The weekly suite passed the compiled faults and schema-5 cases. The deterministic worker fixture passed all eight OpenMP cases under ordinary launch settings. | Bind the accepted MPI result to the formal B9 handoff when those receipts exist. |
| B11 bounded physics | Seven baseline source checks passed. The first one-job smoke run reached its deadline. The four-job retry passed 81/81 with 48/48 B8 source witnesses. The bounded native rerun passed the null, cascade witness, signed cascade-off disposition and carried-clock/reseed controls. | Complete linked safety and fault evidence. Freeze and run the independent kinetic feedback comparison for each representation when feasible. |
| B12 paired comparison | Independent references and compiled coefficient probes are available. | Implement the native common-deck comparison after the corresponding B11 and Track A native gates. This is a downstream package with its own plan. |

The initial work stays within the stationary, one-active-branch B11 scope.
The two-populated-branch prototype and moving-event deployment have
separate physics and native qualification contracts. [B9 plan](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md) · [B10 plan](B10_LEGACY_WORKFLOW_RESTART_PLAN.md) · [B10/B11 rerun](../../STATUS.md) · [B12 plan](B12_PAIRED_MODEL_COMPARISON_PLAN.md)

## 2. First deliverable - a feasible feedback design

### 2.1 Start with the measured limiting cases

Start feasibility with integrated growth and damping at the existing
250 m⁻³, 2,400 s preparation. Use the resolved 600 m⁻³ weight and
100/50/25 s step results to plan a separate resolved pilot. Within a
refinement, hold the physical density, seeded wave energy, observation
window and tested contrasts fixed. Change one of representative count,
speed grid, pitch grid or host step at a time. Measure initialization,
physical stepping, evidence writes and resets separately. Treat eight
allocated slots as at most eight one-rank or four two-rank processes.

**Owner planning decision, 7 December 2026 (order 1).** The owner
approved both sizing inputs below and retained the two-hour weekly cap.
The scored manifest and final acceptance thresholds still require the
order-3 freeze.

| Decision | Approved planning input and consequence |
|---|---|
| Full-window refusal risk | For planning, use `p_max=0.01` per preparation at 99% simultaneous confidence across the eight preparations. Develop a state-uniform finite-window probability bound first and retain the two-hour weekly cap. Budget this confidence jointly with other claims if the owner specifies a single overall family. Also report the probability of any refusal over the campaign. If the bound cannot be established, report the unresolved row. A scientifically justified different risk target or a separately funded one-time qualification and defined weekly regression scope requires an explicit decision before sizing that alternative. |
| Raw absolute work agreement | For each live and frozen arm at each nonzero scored cut, use a planning margin of `abs(δ_ref)/4` J, with `δ_ref` the independent preparation-specific feedback contrast in joules at that cut. The worst opposite arm errors then use half the feedback signal. For integrated growth/damping at 2,400 s this is 0.158/0.156 mJ using the weekly continuum contrasts. For resolved at 600 m⁻³ use the continuous-feedback **halved-pitch** row in §2.4 (−15.89888/−13.97034 mJ), giving 3.97472/3.49258 mJ. Use the deterministic initialization checks at zero time. Predeclare absolute limits for any other zero-effect coordinates. Size raw contrast and innovation tolerances separately. |

At 60 integrated representatives the measured raw live SD is
7.05/30.80 mJ for growth/damping. Frozen SD is 7.68/31.76 mJ,
and paired contrast SD is 1.62/2.99 mJ. The live-to-paired variance
ratios are 18.9 and 106.1, estimated from four pairs per sign.
Price each raw arm using its own SD, reference error and available
agreement margin. A precise paired result can coexist with a wide raw
interval. At the approved final-cut margins, even the illustrative
unadjusted 95% half-width calculation `(1.96s/margin)²` gives about
7,700 growth and 150,000 damping live windows at those sample SDs.
This calculation assumes zero bias and omits multiplicity and target
power. The four-pair SDs give uncertain individual costs. Even favorable
alternatives exceed the complete weekly slot for one propagation direction.

| Integrated final-cut sensitivity, eight slots at ideal utilization | Growth (h) | Damping (h) | One direction (h) |
|---|---:|---:|---:|
| Measured raw-arm SDs, 60 representatives | 51.62 | 961.60 | 1,013.22 |
| 60 representatives, individual one-sided 95% lower SD limits | 19.82 | 369.15 | 388.97 |
| Least expensive measured count separately per sign (60 growth, 15 damping) | 51.62 | 134.10 | 185.72 |

Use the larger raw arm SD for each pair and the measured live-plus-frozen
cost. Under a Gaussian assumption with four keys, the individual lower SD
limit is `s√(3/χ²₀.₉₅,₃)=0.61959s`. That row is a favorable sensitivity
calculation. Selecting separate minima across three sampled counts gives an
optimistic point estimate in the last row. Neither is a simultaneous
lower confidence bound for a campaign. At those best observed counts,
arm variance times mean arm runtime is 4,138–4,737 mJ² s for growth
and 11,261–12,315 mJ² s for damping. Required marginal standard errors
are 0.0805 and 0.0795 mJ. Even the 185.72 h scenario would need about a
93-fold reduction in cost for a given precision just to fit this one
direction into the full two hours. Treat the current raw-means design
as infeasible for weekly planning. The owner selected evaluation of
the shared-key alternative on 7 December, retaining the per-arm
margins and weekly cap. Its pilot is described in §2.3.
[Weekly arm and paired samples](../../../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-weekly/results.json)

The independent 4 December B9 development campaigns supply a more
precise marginal-variance check at 60 representatives on this deck.
Across 816 completed growth pairs the live/frozen work SDs were
16.76/16.42 mJ. Across 1,820 damping pairs they were 16.62/16.91 mJ.
The paired SDs were 2.28/2.31 mJ. At the 6 December weekly process
timings the larger arm in each case costs 245.7/272.5 ideal hours,
or **518.2 hours for one propagation direction** under the same
zero-bias marginal calculation. The larger cohorts substantially revise
the individual four-key projections in opposite directions and still
rule out weekly sizing by raw means. Their executable predates the
weekly build and their sign cohorts have disjoint keys. Use the new
four-arm pilot to measure cross-sign covariance on the weekly executable.
[Growth campaign](../../../test_output/srcSEP/b9-long-paired-20261204/growth/manifest.json) · [Damping campaign](../../../test_output/srcSEP/b9-long-paired-20261204/damping/manifest.json)

The 6 December integrated pilot's pooled upper-variance projection at
60 representatives gives 369 growth pairs at 2.095 h and 401 damping
pairs at 2.417 h on eight slots. Under that projection the two preparations
alone take 4.51 hours on eight slots for a directional score. If the
other propagation direction costs the same, the four integrated
preparations alone take 9.02 h and require a **4.51-fold reduction**
to consume the entire two-hour slot. This conditional floor on the
complete family's speedup omits all four resolved preparations, raw
agreement, arm-wise innovation precision, refusal and shared weekly work.
The complete factor is the loaded eight-slot time for the eight
preparations and controls divided by 2 h. Its value is open until those
costs are measured. Count shared trials once. For each preparation take
the largest required count for direction, raw agreement, innovations
and full-window refusal when the same keys support all four. Add any
distinct live-only trials at their measured cost.

The cost calculation assumes `Var(D)=A/N`, with four pairs per count
and nine pooled variance degrees of freedom per sign. For damping,
`N s²` at 60 representatives was 16.21 times its value at 15
(two-sided pairwise F-test `p=0.0467`, before multiplicity correction).
That diagnostic is for the count-scaled **live-minus-frozen contrast
variance**. Its unscaled variance ratio is 4.05. The 7.17-fold change in
damping raw-agreement cost (961.60/134.10) follows separately from raw-arm
SDs and process timings. Four keys per setting leave the true cost ratio
uncertain. At each proposed scoring count and step,
use fresh independent pairs to estimate **raw, adjusted and innovation**
variances directly. Predeclare pilot sizes, a target precision for the
variance upper limits and the simultaneous confidence allocation. For
scale, 32 independent Gaussian pairs give a marginal one-sided 90%
upper variance of `31s²/χ²₀.₁₀,₃₁ = 1.446s²`. Check the distributional
assumption and coverage, and account for selection across candidate counts.
If the bounded pilot cannot estimate the target variance to the required
precision, report the limit. Use cross-count pooling only as a sensitivity
calculation. The resolved weight and step refinements used small matched cohorts, including a
25 s campaign with no refusals. Carry the remaining bias and refusal
uncertainty into the design.

Reuse the existing sizing receipts and keep their roles as development
data. Record a versioned extract of any local archive value used in the
freeze with its report digest and a regeneration command. The current
weekly sizing report SHA-256 is
`0629b265949195947fbfd5ab3bd45e5bf15e7596e12b9e61c3d38ede94ac8f2e`.
The resolved three-level receipt SHA-256 is
`7eaa3a0aacc80b3e0a3ed831ce6248c2bf35e7aac05ab4d5f1554c07582128ce`.
[Weekly report](../../../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-weekly/results.json) · [Resolved step refinements](../../../test_output/srcSEP/b9-host25.b2QPleHq/three-level-results.json) · [Weight and refusal audit](../../test/b9/B9_REFINEMENT_AUDIT.md)

### 2.2 Extend the validation observer and independent replay

Keep the native B9 production dispatch and wave-particle update. Extend
the B11 diagnostic request and observer only where current outputs lack
the inputs for the independent calculation. For each committed entry cut
export the active wave energy and its generation, cell and owner
identity, pitch mesh identity and link-to-bin map, particle keys,
represented weights, wave-frame momentum and pitch indices. Export the
carried optical depth for the conditional-clock replay. A zero depth uses
the native fresh-clock rule. Record inactive power and the exact time
interval, under the frozen MPI/worker policy. Record a typed refusal's
attempted interval, first failing bin and last committed state. The
observer is read-only with respect to the mover, streams and wave owner.
Group equivalent inputs or cache reference kernels by their exact
physical operands after verifying the grouped replay against ungrouped
tiny cases.

Reuse the independent speed/pitch and rate evaluator in the B9 preflight
and the B11 kinetic solver. On the exact native pitch mesh let `Q_n` be
the independently constructed host-time generator for frozen waves during
batch `n`. Its off-diagonal elements are the adjacent-link rates in
s⁻¹, and each diagonal is the negative row sum of outgoing rates. For a
fresh clock, the row transition law is `e_i exp(Δt Q_n)`. For a carried
positive depth `τ` and initial total rate `λ_i>0`, the first wait is
`τ/λ_i`. If that wait crosses the cut, the particle stays in its current
node. If it is within the interval, first apply the left/right
probabilities `q_ij/λ_i`, then propagate the remaining time from the
destination. Handle zero hazard and exact-cut equality by the native
clock rule, with direct regression cases for both. The single-branch
production call is `LegacyExchange::Scatter` (the B9 caller aliases the
namespace as `E`). It fires when the wait equals the remaining duration.
The separate two-branch `AdvanceSlabBatch` marks exact exhaustion as due
for the next batch. Replay the single-branch rule here.
The residual time after the first jump is particle-specific. For each
distinct generator split the mesh at zero-flux walls. On a connected
reversible block, verify `π_i q_ij = π_j q_ji` with positive stationary
weights and diagonalize the symmetric tridiagonal matrix
`S = diag(√π) Q diag(1/√π)` once. For each required time `s` apply
`exp(sQ) = diag(1/√π) U diag(exp(sθ_j)) Uᵀ diag(√π)` to the work and
bin observables, where `θ_j` are the eigenvalues of `S` in s⁻¹.
Isolated states retain their mass. Check row sums,
nonnegativity within an arithmetic bound and zero probability across
walls. Include tiny times, a carried wait at the cut and a long interval.
If reversibility or conditioning precludes this route, use uniformization
with rate at least `max_i(−q_ii)` and bound each truncation by its Poisson
tail times the observable scale. Include solver error in joules. Check this
calculation against a small analytic chain and a second independent
propagator. Compare rate inputs and absolute work at the first cut with
native readback. [Native staging](../../legacy_b9_exchange.cpp) · [Native clock and link law](../../util/sep_b9_legacy_exchange.cpp) · [Matched-mesh reference](b9_feedback_preflight.py)

For a particle of represented count `w`, constant wave-frame momentum
`p′` and branch-oriented pitch `μ_σ`, the represented kinetic work is
`w γ_A v_A p′ (μ_σ,end − μ_σ,start)` in J. The corresponding magnetic
payment to bin `j` is
`−(w γ_A v_A p′/2) [Ψ_j(end) − Ψ_j(start)]`, where `Ψ_j` accumulates
pitch increments of links assigned to that bin. Use the terminal-state
probabilities to evaluate conditional expected work `M_n` and
per-bin moments. This avoids replaying every independent reference jump
to evaluate an expectation. Retain the actual native work and ledgers for
deterministic checks. An estimator must preserve their failure evidence.
[Work and holding accounts](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#4-native-experiments-and-discrimination)

### 2.3 Measure two ways to reduce cost

1. **Pilot the conditional interval-work control variate.** For each arm
   use `I = Σ_n (Y_n − M_n)`, with `Y_n` the realized work in that
   interval. Conditional expectation makes each included increment
   centered when inclusion of the interval is determined before its
   draws. For the single-branch jump law and an ordinary cut in
   one arm, condition first on its event history without observing unused
   depths or future random draws. An independent unit-exponential hazard
   depth that has survived exposure `H` satisfies
   `Pr(T−H>x | T>H)=exp(−x)`. Conditional on the current weighted node
   counts by speed and the published waves, linearity therefore gives the
   expected interval work by applying the fresh-clock transition to those
   counts. This is the conditioning used in the archive. A known depth,
   a prescribed clock or selection using a future event requires a different
   conditional law. Keep the first refused attempt under the stopping rule.
   Evaluate each arm under its own history before differencing by key.
   [Archive work calculation](../../test/b9/audit_resolved_window.py)

   Exporting individual depths permits replay with the first wait fixed
   and can remove additional within-interval noise. Benchmark the paired
   full-window variance on the same development keys before crediting a
   reduction. Agreement of the two expectation methods is an ensemble
   check since their conditioning information differs.
   The adjusted pair is `D − β (I_live − I_frozen)` with
   `D = W_live − W_frozen`. Fit `β` on training keys and freeze it
   before evaluation on disjoint keys. Derive each arm's conditional
   expectation from its own history. Paired draws correlate the two
   arms, so estimate the variance from paired adjusted outcomes.
   Include independent reference error in the bias bound. Give the first
   refused batch and any incomplete work an explicit rule before using
   a stopped-path estimator. If a paired refusal makes the planned
   complete-history score unavailable, preserve its raw data and apply
   the frozen failure rule. For a stopped-path innovation include the attempted
   work of the first refused batch under the predeclared stopping rule.
   Record attempted and committed work separately.

   **Keep the native jump law observable.** At `β=1` the adjusted
   contrast is exactly `Σ(M_live−M_frozen)` along the sampled native
   states when `W=ΣY_n` in each arm. A native transition error can move
   into the discarded innovation. Use the adjusted estimator solely for
   direction. Score native-minus-reference agreement on **raw** work
   and raw paired `D`. Separately score `E[I_live]` and `E[I_frozen]`
   in joules at the frozen cuts. Require each simultaneous interval,
   enlarged by its independently bounded replay error, to fit wholly
   inside a predeclared zero-centered kernel-error tolerance. Size that
   tolerance and the tests against detectable jump-law errors before
   scoring. Report paired raw-minus-adjusted values and covariance.
   A wrong directional probability, clock or host Jacobian must fail the
   applicable native transition/clock/weight readback or raw/innovation
   gate even if the adjusted directional result survives. Report the
   actual detecting assertion. Require every mandatory diagnostic to pass
   before claiming qualified feedback. The earlier **whole frozen-arm
   work** control did not reduce variance at 60 representatives. Keep it
   as a comparator. [Earlier control-variate pilot](../../test/b9/FROZEN_WORK_CONTROL_PREFLIGHT.md)
2. **Test startup reuse separately.** Time the fresh-process baseline
   first. If startup still dominates, prototype multiple independent
   diagnostic replicas within one MPI launch. Rebuild or restore the
   canonical initial live state before each key. Verify particle
   identities, time, operator streams and cached draws, pitch/depth, wave
   bins and reservoirs, worker and owner tables, pending queues,
   counters and ledgers. Use the B10 inventory to enumerate reset state.
   Require raw trajectories, final state and typed refusals to match
   isolated launches on both admitted layouts, including a failed
   replica followed by a valid replica. Retain stable per-key traces
   and actual end-to-end throughput. Keep fresh-process execution if
   the replay check or the measured benefit fails.

**Owner-selected integrated pilot (order 1, 7 December).** The reviewer’s
cost objection is sufficient to retire the original independent-sign
raw-means design from weekly planning. The owner selected a shared-key
evaluation with the existing per-arm margins. Run four native arms
on every independent development key (growth live/frozen and damping
live/frozen). Use the 250 m⁻³ deck for 24 steps of 100 s. At 60
representatives, 32 complete four-arm keys cost 22.5 ideal minutes on
eight slots. Reserve any remaining time for 16 disjoint four-arm keys
at 15 representatives (3.2 ideal minutes). Admit the second count only
if measured throughput leaves room for the whole cohort and output within
the 30-minute deadline. Record incomplete keys, failed arms and refusals.
The older weekly pilot used different keys across signs. It supplies
marginal SDs and timings only for this cross-sign comparison.

From the four endpoint works in J, report the full key-level covariance
matrix. For each arm type form the odd work `O=(W_growth−W_damping)/2`
and even work `E=(W_growth+W_damping)/2`. Report both SDs, their covariance,
and the SD of each sign’s paired live-minus-frozen contrast. Reconstruct
each original arm as `E±O` and propagate its full covariance
`Var(E)+Var(O)±2 Cov(E,O)`. Sign pairing can remove common noise in the
odd work. Recombination alone preserves the variance of each original arm.
The live even term has its own physical mean. A theoretical zero for the
frozen even term requires an independent native check sensitive to an
additive work error common to both signs before giving it any precision
credit. Retain all four raw arm readbacks.

Price the shared design using independent four-arm keys, the largest
required count across its four arms, and the sum of all four process
times divided by measured throughput. Include the costs of any
additional independent estimate and checks. Advance to a scored freeze
only if each original arm can meet its own `|δ_ref|/4` margin including
bias, the required joint coverage and the full weekly budget. A precise
odd or paired feedback signal can support a diagnostic while absolute
agreement remains unresolved. Stop at that outcome if these conditions
cannot be met.

At weekly throughput a complete 60-representative key takes 337.11
process-seconds for four arms. Giving one direction the entire 120 min
at perfect utilization buys at most 170 keys. Even for marginal
95% intervals, zero bias and the final cut alone, each growth arm would
need SD ≤1.05 mJ and each damping arm ≤1.04 mJ. At 15 representatives
the analogous limits are 1.96/1.94 mJ (594 keys). Other preparations,
simultaneous coverage, power and weekly controls further reduce the
available precision budget.

A completed eight-key B9 archive on the 60-representative integrated
deck already illustrates the distinction. Its bin-work diagnostic sums
the active shell's work over all 24 steps. The new B11 measurement uses
the full-shell entry point and independently decodes endpoint work.
The archived live/frozen odd-work SDs
were 1.97/1.87 mJ and its even-work SDs were 8.17/9.17 mJ. Reconstructing
the four raw works gives SDs of 7.90–10.08 mJ. Even granting an exact
frozen even mean and using only the frozen odd SD to size four-arm
keys would take 6.47 ideal hours at weekly process timings for this
direction. The live and frozen agreement requirements add to that
illustrative constraint. Adding a common +1 mJ bias to all four works
leaves both odd and live-minus-frozen differences unchanged, while
exceeding each approved absolute margin sixfold. Check that the original
arm coordinates retain that shift throughout the analysis.
[Integrated work by key](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/integrated-audit/results.json)

**Integrated pilot outcome, 7 December.** The weekly executable completed
30 of 32 planned keys at 60 representatives. All 120 completed arms passed
the native and independent work checks. The time limit interrupted all
eight arms of the last two keys. Elapsed time was 29 min 37 s. There were
zero recorded physical refusals. The optional 15-representative cohort
was unlaunched. The time-limited sample describes precision at 60
representatives and supplies no scored agreement or refusal verdict.

| Work SD at 2,400 s (mJ) | Growth | Damping |
|---|---:|---:|
| Live arm | 17.16 | 16.67 |
| Frozen arm | 16.46 | 16.37 |
| Key-paired live minus frozen | 2.14 | 1.97 |

Cross-sign correlations were 0.939 live and 0.967 frozen. The odd SDs
were 2.96/2.10 mJ and the even SDs 16.66/16.28 mJ (live/frozen).
The four marginal 95% Student half-widths were 6.11–6.41 mJ. The approved
absolute margins are 0.158/0.156 mJ. At zero bias a marginal normal
half-width projection needs 45,376 joint keys. This costs **531.1 ideal
eight-slot hours** for this direction at archived weekly timings, or
**711.2** at the observed pilot process times. Raw agreement is
resource-limited under this shared-key design. Retain sign pairing for
diagnosis. Keep powered integrated B11 feedback `SKIP` under the agreed
cap. A design seeking qualification must demonstrate variance reduction
in each original arm and detect a common offset within its margin.
In the 7 December weekly timing at 60 representatives, growth/damping
averaged 59.24/59.01 s per arm for host stepping and cut I/O and
75.16/67.78 s end to end. Even removing all observed overhead outside
the host timing leaves roughly 373 ideal eight-slot hours for 45,376
four-arm keys in one direction. Startup reuse alone cannot make this
design feasible within two hours.

For independent review, the [sizing receipt](b11_integrated_shared_key_sizing.json)
lists four work values in mJ per complete key, all four process times
summed per key, and SHA-256 digests of the native inputs and outputs.
Its arm order is growth live, growth frozen, damping live, damping
frozen. Reproduce the marginal SDs from the sample covariance with
`n−1` in the denominator. The optimistic joint key count is
`max_i ceil[(1.96 s_i / m_i)²]` for per-arm margin `m_i`. Multiply by
the sum of mean arm seconds and divide by 28,800 for ideal hours on
eight slots. The receipt gives both weekly and observed pilot timings.
[Native driver](../../../test_output/srcSEP/b11-shared-key-pilot.vbbDbIso/run_pilot.py) · [Reduction from native receipts](../../../test_output/srcSEP/b11-shared-key-pilot.vbbDbIso/evaluate.py)

The first independent integrated shadow matched 4,255,200 frozen marker
endpoints and reproduced every frozen arm's work within 7.49×10⁻¹⁶ J.
After applying the frozen shadow control to each live arm, growth and
damping SDs remained 2.143 and 1.968 mJ. A two-hour allocation for
just one direction would require at most about 1.05/1.04 mJ before
multiplicity, bias or controls. Adding the same 0.20 mJ error to each
native arm preserved it in each adjusted arm. This prototype supports
frozen-arm diagnosis. Any scored replacement needs an independent error
budget, fresh held-out keys and explicit review of the estimator.
[Prototype receipt](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/integrated-shadow.json)

For resolved storage, start with the archived frozen-arm readback
and independent replay development in §2.4. The existing eight keys
support a diagnostic assessment. A prospective 32-pair precision
pilot at 240 representatives and 25 s requires about **2.13 ideal
hours per sign**, or **2.72 h per sign** if the archived utilization
recurs. On 7 December the owner approved a **separate three-hour
development allocation per sign on eight slots**, gated by a bounded
timing and memory check. The archived capacity measurement recorded **240.94 GiB
available** and 7.66 GiB peak RSS for one process. Recheck availability
at launch, including eight workers' processes and analysis overhead.
This covers one selected setting for each sign. The registered weekly
slot still has a two-hour cap. Report the achieved coverage and
precision, including incomplete cases and typed refusals.
Compare the cost per unit of
precision, including observer I/O, reference solves and reset overhead.
Use disjoint keys for coefficient training, method evaluation and final
scoring. Take the next design to review if the measured improvement
cannot satisfy the existing budget. A candidate replacement deck must
show a larger independently predicted signal at acceptable dispersion,
harmonic and weak-wave error, accessible kinetic capacity and face
clearance. Test the same growth and damping observables and recompute
per-bin reserves before recommending it. Keep comparisons to the
original shell in the feasibility report.

### 2.4 Bound bias and refusal independently of sampling error

Report three contrasts for each preparation and cut with the same
initial law and SI normalization.

| Difference | What it measures | Required analysis |
|---|---|---|
| Native finite population minus independent B9 matched-host mesh | Implementation residual and finite-weight effect | Score each arm and its paired contrast. At fixed density lower representative weight at three or more counts. Include a confirmation level or an independent bound before quoting a limit bias. For the resolved case carry per-bin work and minimum reserve, including the first limiting bin. |
| Matched-host mesh minus converged B11 continuum at the same storage law | Host batching, pitch, speed and quadrature bias | Refine time at fixed pitch/speed, then pitch and speed independently. Propagate errors in J at the frozen cuts. Include reference-solver error. |
| B11 storage-law reference minus common fine-wave-grid kinetic reference | Modeling error of the fixed shape or finite bin representation | Use the shared pitch mesh resolving the finest wave edges and the independent time/pitch error budget. Publish this difference beside the implementation residual. |

Require a justified total contrast bias bound smaller than the
prespecified effect magnitude. Freeze the individual allocations and
include unresolved contributions in the feasibility decision. Avoid
pooling the different densities or counting MPI repeats as independent
replicas.

**First resolved objective — diagnose the gap before sizing.** The
600 m⁻³, 2,400 s results below are live-minus-frozen particle work in mJ.
The conditioned columns add the archived excess to the matched reference
for the same eight native histories at 240 representatives. The archives
condition on each batch's particle counts and wave spectrum. The raw
work and the carried-depth diagnostic in §2.3 are distinct quantities.
The first three reference rows use the native pitch and speed mesh.
The continuous-time B11 solver uses 128 physical wave bins and a
common pitch mesh cut at the 512-grid edges.

| Reference or host step | Growth reference | Growth conditioned | Damping reference | Damping conditioned |
|---|---:|---:|---:|---:|
| Matched host, 100 s | −15.188 | −10.874 | −13.507 | −11.166 |
| Matched host, 50 s | −15.554 | −10.381 | −13.748 | −11.037 |
| Matched host, 25 s | −15.737 | −9.879 | −13.867 | −10.880 |
| Continuous feedback, base pitch mesh | −15.907 | — | −13.975 | — |
| Continuous feedback, halved pitch spacing | −15.899 | — | −13.970 | — |

Reproduce the last two rows from the repository root. The difference
between pitch levels measures one numerical contribution. The freeze
still requires independent speed, time and spectral error budgets.
[Matched nodal and BDF work by arm](../../../test_output/srcSEP/b9-host25.b2QPleHq/reference-check.json) · [B11 solver](b11_legacy_benchmark_reference.py)

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=srcSEP/validation/physics /usr/bin/python3 -B - <<'PY'
from b11_legacy_benchmark_reference import read_contract, solve
fixture, deck = read_contract()
for subdivisions in (1, 2):
    for epsilon in (0.2, -0.2):
        work = [solve(deck, fixture, resolved=True, frozen=frozen, epsilon=epsilon,
                      density=600, duration=2400, host_step=None, wave_bins=128,
                      pitch_grid=512, pitch_width=0.04, speed_nodes=32,
                      subdivisions=subdivisions, spectral_order=32, rtol=1e-9,
                      method="BDF")["work_j"][-1] for frozen in (False, True)]
        print(subdivisions, epsilon, (work[0] - work[1]) * 1000)  # mJ
PY
```

The archived excess is **conditioned live-minus-frozen work minus its
matched mean-field contrast**. At 100 s and 120 representatives it is
+3.79 mJ for growth and +5.01 mJ for damping on the original eight
keys. At 240 representatives the 50-minus-100 s change for growth is
+0.859 mJ (marginal 95% interval −0.053 to +1.771). The 25-minus-50 s
growth change is **+0.685 [+0.067, +1.303] mJ**. For damping the
corresponding change is +0.276 [−1.093, +1.645] mJ. At 25 s the
excess is +5.86 [3.39, 8.32] mJ for growth and +2.99 [0.42, 5.55] mJ
for damping. Across these halvings the mean-field shifts contract at
roughly first order. The conditioned growth contrast moves toward zero
by about 0.5 mJ per halving. Its gap rises from 28% to 37% of the matched
signal (damping 17% to 22%). At 100 s growth changes from +3.79 to
+4.31 mJ at 120 to 240 representatives. Across both damping cohorts
the corresponding excesses are +3.58 and +3.29 mJ (16 matched keys).
The last weight refinement establishes no decrease at the available precision.
The roughly 0.63 mJ integrated signal belongs to the 250 m⁻³ experiment.

**Diagnostic decision before any powered resolved design.**

Use one independent key as the sampling unit for the joint vector of
growth/damping and live/frozen work. The eight archived frozen growth
and damping raw errors correlate at **0.980**. The raw mean errors are
+18.32 [−4.84, +41.47] and +15.88 [−4.27, +36.03] mJ, respectively.
The same keys reproduce the same frozen endpoints at all three steps.
The following precision estimates use the 25 s, 240-representative
sample SDs in mJ. Projected half-widths use `t₀.₉₇₅,₃₁ s/√32` and are
marginal planning values. Simultaneous qualification needs its own sizing.

| Statistic | Observed SD, growth / damping | Projected half-width at 32 keys, growth / damping |
|---|---:|---:|
| Frozen raw minus matched | 27.70 / 24.10 | 9.99 / 8.69 |
| Live count-conditioned innovation | 33.05 / 27.01 | 11.91 / 9.74 |
| Frozen count-conditioned innovation | 31.89 / 29.25 | 11.50 / 10.54 |
| Paired innovation, live minus frozen | 9.00 / 9.34 | 3.24 / 3.37 |
| Paired conditioned excess over matched | 2.95 / 3.07 | 1.06 / 1.11 |
| Frozen odd raw error, shared growth/damping keys | 3.15 | 1.14 |

1. **Use paired work to locate the discrepancy.** The 25 s paired
   innovations computed from the archived counts and waves are **−1.80
   [−9.32, +5.72] mJ** for growth and **−8.06 [−15.87, −0.25] mJ**
   for damping. The damping interval excludes zero before adjustment
   across cuts, signs and diagnostics. Follow up with fresh keys and
   per-cut and per-bin work. Keep both raw arms visible because a
   common error can cancel in their difference. Compare depth-resolved
   and count-conditioned innovations on the same keys where the trace
   contains depths. [25 s per-arm inputs and hashes](../../../test_output/srcSEP/b9-host25.b2QPleHq/audit25/results.json)
2. **Separate the frozen sign response from equilibrium.** For raw
   discrepancies `e_g,e_d` at fixed propagation direction, form
   `e_odd=(e_g−e_d)/2` and `e_even=(e_g+e_d)/2` within each key.
   The odd discrepancy is **+1.22 [−1.41, +3.85] mJ**. The raw even
   discrepancy is +17.10 [−4.45, +38.64] mJ. In the frozen *expected*
   law, averaging the two opposite linear pitch preparations gives
   isotropic wave-frame weights `π_i ∝ Δμ_i/a_i` at each speed, where
   `a_i` is the particle clock factor. Read the actual initial counts
   and native rates and require `π_i q_ij=π_j q_ji` at every populated
   link with independently calculated weights and an operand-based
   rounding bound. Check the zero wall fluxes too. This gives zero
   expected even work at every cut. The archived frozen nodal works
   sum to about 2.6×10⁻¹³ J at 2,400 s. Balance is a test of the
   generator and initialization. A wrong jump sampler or uniform
   rescaling of rates can preserve it. Retain native clock/transition
   readbacks and the odd relaxation test. For the live arms the
   waves depend on the particle history, so evaluate the even response
   against its own independent reference. [Native rates](../../util/sep_b9_legacy_exchange.cpp) · [Initializer](../../util/sep_b9_native_validation.cpp) · [Matched frozen reference](../../../test_output/srcSEP/b9-host25.b2QPleHq/reference-check.json)
3. **Use the more precise frozen evidence at its own step.** At 100 s,
   combining the two eight-key damping cohorts gives frozen *conditioned
   minus matched* work of **−0.01 [−3.93, +3.92] mJ** at 120
   representatives and **−3.45 [−6.82, −0.07] mJ** at 240. These
   are unadjusted marginal intervals. The frozen law predicts zero
   at both weights. Their different point estimates alone do not
   establish a weight dependence or identify a defect. [Original 120](../../../test_output/srcSEP/b9-r120.dTbUXypj/audit/results.json) · [Original 240](../../../test_output/srcSEP/b9-r240.nyloXNYQ/audit/results.json) · [Fresh damping cohort](../../../test_output/srcSEP/b9-damping-repeat.lnOo38BW/audit/results.json)
4. **Separate diagnosis from qualification.** Before new keys, fix the
   paired/odd tolerances, solver errors, simultaneous family and
   detectable fault sizes. Use these diagnostics and the balance
   readback to direct engineering work. A simultaneous interval wholly
   inside its tolerance establishes agreement for that observable.
   One wholly outside triggers input, replay, ledger and native
   transition diagnosis. A boundary overlap is inconclusive at that
   precision. If a defect is isolated, require a failing regression and
   a verified correction. Each approved absolute-arm claim still needs
   a sufficiently narrow raw interval, or an owner-reviewed joint
   construction covering that same raw estimand. For example, jointly
   bound even and odd errors and project their sum and difference onto
   the two arm margins. A precise odd error and a balanced generator
   alone cannot establish raw native agreement. If the diagnostics
   support the jump law, compare to an independent finite-population
   feedback replay at the actual weight and step, or establish a bound
   on the sampling interaction and verify the wave publication and
   per-bin debits. Passing two scalar checks alone cannot establish the
   cause of the gap. Once the finite-population contribution is
   established, the owner may retain B11's kinetic target with a
   separate bias bound or approve a narrower finite-population claim.
   State which target each verdict supports.

As a **100 s sensitivity estimate only**, define `e_N` for each key as
that final conditioned excess. A linear extrapolation in marker weight
gives intercept `2e₂₄₀−e₁₂₀`. Its mean and marginal paired Student
95% interval are +4.84 [−2.46, +12.13] mJ for growth (8 keys) and
+3.00 [−0.28, +6.28] mJ for damping (16 keys across both cohorts).
A quadratic through 60/120/240 on the original eight keys gives
`(e₆₀−6e₁₂₀+8e₂₄₀)/3`, or +7.22 [−4.15, +18.60] mJ for growth and
−0.83 [−8.22, +6.56] mJ for damping. Both calculations difference the
same native keys before computing their standard errors. Those intervals
cover sampling at the assumed fit, and exclude model-form and host-step
uncertainty. These extrapolations supply no bound at 25 s. The growth quadratic interval already extends beyond the
matched 100 s signal in magnitude. A nonzero extrapolated intercept could
also indicate a mismatch in the law. Require an independent lighter-weight
confirmation or a justified bound at the actual proposed scoring weight
and step. Issue a bias-limited feasibility result if the combined bound
cannot clear the effect. These pilots alone cannot establish a
qualification bound or rule out an affordable design.
[60-representative inputs](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/resolved-audit/results.json) · [120 inputs](../../../test_output/srcSEP/b9-r120.dTbUXypj/audit/results.json) · [240 inputs](../../../test_output/srcSEP/b9-r240.nyloXNYQ/audit/results.json) · [Independent damping cohort](../../../test_output/srcSEP/b9-damping-repeat.lnOo38BW/damping-summary.json)

Prefer a deterministic all-path energy reserve certificate when it is
positive for every owner bin at the frozen deck. The telescoping
withdrawal bound from the current 250 m⁻³ deck exceeds the seed in both
representations. It cannot certify that deck. A sharper probabilistic
route may use conditional per-bin terminal laws and a justified
concentration bound for staged payments at each cut. Prove that the
bound covers the admissible states that later batches can enter and
account for the union across bins and cuts. Estimates conditional only
on the observed successful trajectories cannot bound unconditional
refusal risk. Use independent full-window trials if the analytic route
cannot establish the limit. Freeze the maximum acceptable refusal
probability and confidence level per preparation. With zero refusals in
`R` independent windows the one-sided upper bound is
`1 − αᵢ^(1/R)` for allocated tail probability `αᵢ`. For example,
a 1% bound at 99% confidence for one preparation takes at least 459
zero-refusal windows. At 369 and 401 windows the corresponding 99%
upper limits are 1.240% and 1.142% (95% limits 0.809% and 0.744%).
The approved planning case of 99% simultaneous confidence over eight preparations with
equal Bonferroni allocation needs 666 zero-refusal windows per
preparation for a 1% limit. Use the actual frozen allocation,
including any shared family error budget, in the cost sheet. A live
scoring arm can count once toward its own preparation's refusal bound
if the trial and stopping rules coincide. Frozen arms and layout
reruns supply no extra live trials. These examples set no acceptance threshold. Keep
all attempted keys and the first refused batch. Report the probability
budget for the full campaign as well as each preparation.
[Existing refusal design and bounds](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#53-freeze-the-statistical-design-after-51)

The 7 December prototype bounds the first crossing of a seed by the
cumulative magnetic withdrawal. At each owner, the maximum deposit
reachable from the initial pitch states gives an upper bound on every
committed energy read by that owner's frozen host-batch rates. For
`θ > 0`, the exponential generator row in pitch state `i` is
`Σ_l q_il expm1(θ ΔW_il)`. Here `q_il` is the host-time jump rate in
s⁻¹ and `ΔW_il` is the signed magnetic withdrawal in J. Maximize the
row over each marker's accessible pitch states and the energy range
from zero to that upper bound. Call the sum over markers `C(θ)`. The
stopped exponential bound is `exp[−θ E_seed + T C(θ)]`, capped at one.
It covers a crossing during a provisional batch as well as at a cut.
The resulting upper bound is one on both forward integrated signs and
on each of the 12 unresolved resolved owners per sign. Improving the
bound requires retaining more of the conditional occupation law than
the state-uniform row maximum captures.
[Bound implementation](../../test/b11_refusal_envelope.py) · [Four-preparation receipt](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/refusal-envelope.json)

**Raw absolute agreement dominates the cost.** At the final cut,
estimate `R=ceil[(1.96 max(s_live,s_frozen)/m)²]` pairs for each
preparation, using its approved planning margin `m`, the measured
arm SDs and the measured mean duration of a live plus a frozen process.
The ideal hours are `R × pair seconds / (8 × 3600)`. The last column
applies the resolved pilot's observed utilization (0.7817) as a
scenario for both representations. This historical forecast uses four
integrated or eight resolved keys per sign. Section 2.1 compares the
integrated figures with the larger raw-work archive, and §2.3 prices
four-arm keys separately. These are point estimates of marginal
half-width with zero bias. Agreement power, simultaneous coverage,
other cuts, refusals and the upper variance allowance require separate
evaluation before freeze.

| Storage and preparation | Pairs | Ideal eight-slot hours | Hours at observed utilization |
|---|---:|---:|---:|
| Integrated growth, 60 representatives | 9,093 | 51.6 | 66.0 |
| Integrated damping, 60 representatives | 159,520 | 961.6 | 1,230.1 |
| Resolved growth, 240 representatives, 25 s | 243 | 16.1 | 20.7 |
| Resolved damping, 240 representatives, 25 s | 183 | 12.2 | 15.6 |

If the other propagation direction costs the same, raw agreement
alone projects to **2,026 ideal hours for integrated storage and
57 for resolved storage**, about **2,083 eight-slot wall hours**
combined. The unchanged design cannot support an executable two-hour
weekly freeze at those estimated spreads. [Integrated arm samples and timings](../../../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-weekly/results.json) · [Resolved arm samples](../../../test_output/srcSEP/b9-host25.b2QPleHq/audit25/results.json) · [Resolved process timings](../../../test_output/srcSEP/b9-host25.b2QPleHq/native/completed.json)

**Refusal and direction cost component.** Separately cost the
approved planning risk target if empirical trials supply the bound.
With equal tail allocation this uses 666 zero-refusal windows per case. At the
resolved pilot's 240 representatives and 25 s host step, the eight live
growth and eight live damping processes averaged 956.95 and 957.71 s,
including development diagnostics. At integrated 60 representatives
the respective four live processes averaged 83.20 and 86.78 s. Assume
the other propagation direction costs the same and ideal eight-slot
utilization. The integrated directional pairs already supply 369/401
live trials in their respective preparations. Topping up just the
live trials costs 3.31 h in addition to the 9.02 h integrated pairs.
The resolved live trials alone cost 88.55 h. The **100.89 ideal hours**
here cover the integrated directional pairs and live refusal counts.
For a joint budget count eligible raw-agreement live trials toward
refusal. In the table above integrated raw trials already exceed 666,
while resolved growth and damping still need 423 and 483 additional
live windows per direction if refusals are bounded empirically.
At measured live durations these add about 60 ideal hours across both
directions. Keep builds, controls and any additional precision trials
in the final budget. A mathematical refusal certificate removes the
additional empirical trial cost while leaving raw-agreement cost in place.
The 25 s campaign actually used `Σ process seconds/(8 × elapsed seconds)
= 0.7817` of the eight slots over 4,898 s, including the serial timing
arm. Applying that utilization to the resolved portion alone raises
88.55 h to **113.3 h**. The serial first arm and tail make this an
observed scheduling scenario. Measure new loaded throughput before
carrying it over to a longer queue. Peak RSS for one 240-representative
process was 7.66 GiB. Allow about **61.3 GiB** for eight such processes
plus measured observer, launcher and reference headroom. Reduce
concurrency and recalculate the schedule if that memory is unavailable.
[Resolved capacity readback](../../../test_output/srcSEP/b9-host25.b2QPleHq/native/capacity.json)

This is a conditional cost example at two specific pilot configurations.
A valid analytic refusal bound or lower measured per-trial cost changes
it. Measure the actual acceptance design before assigning a closure date.
[Resolved process timings](../../../test_output/srcSEP/b9-host25.b2QPleHq/native/completed.json) · [Integrated process timings](../../../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b11-weekly/results.json)

## 3. Second deliverable - the scored feedback route

Add `--suite feedback` to the existing B11 runner and corresponding
exact-key validation to `b11_benchmark_contract.py`. Share raw trace and
manifest infrastructure with B9. Bind separate reference targets and
verdicts for the B9 matched-mesh test and the B11 independent kinetic
comparison. A qualifying B9 receipt clears the predecessor for the
storage type and does not supply B11's comparator. Implement the scored
route after feasibility and freeze. Development runs use distinct
manifests and keep their scope.

- **Freeze before launch.** Record a committed revision, executable and
  configuration hashes, initialized shell, material parameters, branch
  and orientation, physical cuts, rank layout, independent references,
  margins, bias and refusal allocations, statistical family, power and
  replica counts. Preserve four nominal propagation/anisotropy
  preparations per representation, with coupled and paired frozen arms.
  Keep the prescribed bounded line-reversal and exchange-off controls.
  Reserve fresh scoring keys. Size the directional score with its own
  pilot variance, raw agreement with raw variance, each innovation
  diagnostic with its own variance, and refusal with full-window trials.
  Account for covariance and multiplicity across the declared family.
- **Score independent work.** Compute the native `Σ w ΔK` from
  readback, magnetic and external accounts, and resolved bin
  localization. Use the signed coupled-minus-frozen work as one
  statistical observable and use the linked energy and momentum
  identities as deterministic audits. Check each arm's absolute history.
  Expand simultaneous **raw** native-minus-reference intervals by the frozen
  bias bounds and require them to lie wholly within the approved
  margins. Require the feedback interval to exclude zero in the
  independently predicted direction and require both arm-wise innovation
  diagnostics in §2.3 when using the adjusted estimator. Report the resolved redistribution
  after accounting for the branch-total component. Read the inactive
  branch and verify the nonresonant shell contribution.
- **Make each score reproducible.** Keep raw per-rank traces and
  immutable per-key receipts. Merge by the exact manifest keys and
  refute missing arms, duplicate seeds, wrong layouts, stale reference
  hashes and concealed refusals. Reuse only exact receipts on retry.
  Publish `PASS`, `FAIL`, `ERROR` and `SKIP` under the current plan.
  Retain partial progress at cutoff. A required incomplete or skipped
  row leaves its verdict open. Test the reader with each malformed case.
- **Keep the weekly contract.** Retain the bounded nightly routes.
  Attach the scored suite to the weekly runner when the review freeze
  is accepted. Measure the full invocation including build or artifact
  verification, references, all arms, controls, MPI launch and report
  generation on eight slots. Require the complete scored design to fit
  within the existing 120-minute cap. If it cannot fit, return the
  measured limiting factor. A different excitation or a narrower
  scientific claim needs a dated scope decision. Continue to report the
  original powered row as unqualified if the narrower claim leaves it open.

## 4. Cascade applicability and disposition

Implement a focused comparison of the B7 native cascade cases against
the B11 single-direction physical reference. Reuse B7's native host
path and bin/account readbacks. Add a matched fixture or extend the B7
case output only where current receipts cannot supply the comparison.

1. In a uniform incompressible stationary cell seed one propagation
   branch, with identical declared magnetic energy and physical support
   in the two storage representations. Turn off particle coupling,
   advection, reflection, forcing and linear damping. Compare the
   cascade-on run with a cascade-off control at the same times. Verify
   the inactive branch is zero and the boundary does no work.
2. In this limit the nonlinear Elsässer interaction
   `(z∓ · ∇) z±` vanishes in ideal incompressible, nondispersive MHD.
   The independent reference has zero spectral transfer and zero
   dissipation. Compressive parametric decay lies outside this
   reference. Compare integrated remaining
   energy and dissipated energy. For resolved storage also score the
   internal bin changes and terminal sink, because the branch total
   alone can miss erroneous transfer. Record one controlled change in
   seed-bin position to expose distance to the terminal sink on the
   supported fixed grid. A claim about convergence with bin width would
   require independently supported grid resolutions.
3. Keep the existing B7 implementation comparison to its two discrete
   laws. Compare the physical result separately and record any
   discrepancy in J. The proposed first disposition is an explicitly
   **cascade-off** B11 benchmark and downstream B12 scope, with the
   observed applicability limit attached for each storage type. It
   requires the focused evidence and owner signature.
4. A cascade-enabled physical verdict would require its own approved
   counterpropagating-wave benchmark, resolution and sink analysis,
   and any justified closure correction. Evaluate that path separately
   if the owner requires it.

**Predictions to freeze for the separate witness.** The B11 particle
deck specifies cascade off. For the cascade-on witness, propose its
1 J magnetic seed, `V=10¹⁵ m³`, 2,400 s, and the configuration defaults
`C_K=0.8` and `λ⊥=10⁷ m`. Select the stationary analytic provider used
by B7. On this path the wave owner sets `ρ_wave=n × MeanPlasmaAtomicMass`.
Freeze `n=4.792267349250855×10⁶ m⁻³` and the native default mass
of 1 amu (`1.66053906660×10⁻²⁷ kg`). They give
`ρ_wave=7.9577471510×10⁻²¹ kg/m³` and `v_A=50.000 km/s` at 5 nT.
At admission compare the provider, mass convention, mapped density,
volume and coefficients at the cascade call to the independent frozen
inputs. Report a mismatch before scoring. The SWCME and ReducedShock
adapter branches can replace the default density using provider
composition. The B9 exchange frame independently requires `ρ_p=n m_p`
with the physical particle mass. Keep that convention for the coupled
feedback reference. B7's operator test overrides the two cascade
coefficients. Use a bin-30 impulse
and repeat with equal energy in bin 127 to expose the terminal sink.
These proposed settings qualify the witness only. [Wave-owner density mapping](../../turbulence_production_adapter.cpp) · [Native mean mass](../../../src/pic/pic_swmf.cpp) · [B9 density guard](../../legacy_b9_exchange.cpp) · [B11 deck](b11_legacy_benchmark_fixture.json) · [Configuration defaults](../../util/sep_turbulence_core.h) · [B7 native overrides](../../util/sep_b7_native_validation.cpp)

| Observable at 2,400 s | Ideal one-branch reference | Retained operator prediction |
|---|---:|---|
| Integrated magnetic loss | 0 J | `ν₀=C_K√(E₀/(Vρ_wave))/λ⊥=2.83593×10⁻⁵ s⁻¹`. Loss `E₀[1−(1+ν₀t/2)⁻²]=64.74 mJ`. |
| Resolved, seed in bin 30 | Zero redistribution and heat | In turnover variable `z=∫ν(E)dt`, transfer follows a Poisson chain. It takes 97 jumps to reach bin 127 and the 98th to dissipate. At `z≤ν₀t≈0.06806223`, approximately 65.80 mJ leaves the seed bin. The terminal loss is bounded by `E₀ Pr[Poisson(ν₀t)≥98] ≈ 4.18×10⁻²⁶⁹ J` with unrounded inputs. Use an absolute arithmetic tolerance on the terminal readback. |
| Resolved, seed in bin 127 | Zero loss | Its first jump dissipates. The continuous retained law for the remaining branch total gives the same 64.74 mJ loss as integrated storage. |

Compare the native finite-step result first with the retained substep
recurrence and demonstrate convergence to these values on refinement.
As a scale comparison, the integrated feedback contrast at 250 m⁻³ is
about 0.63 mJ **particle work**, equivalent to about 0.315 mJ magnetic
change for a closed exchange with the same work difference. The
predicted 64.74 mJ cascade loss exceeds that magnetic scale by about
200-fold. Substituting the particle proton mass in the cascade prediction
alone shifts the integrated loss by 0.223 mJ, about 71% of the magnetic
feedback scale. Report internal redistribution separately from dissipated
energy. [Cascade applicability criterion](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#7-exit-record-and-review-decisions) · [Retained B7 cascade laws](B7_LEGACY_WAVE_TRANSPORT_PLAN.md#5-reflection-and-cascade-coverage)

## 5. Bounded controls and final checks

Complete the following checks alongside the feasibility work. Reuse
existing B6–B10 checks only where their physical scope, operator and
arithmetic sensitivity support the named B11 criterion.

| Control | Required implementation and evidence |
|---|---|
| Resolved spectrum at fixed branch total | Preselect resonant and nonresonant donor/recipient bins, verify conservative re-seeding at the same total and predict the changed local rates and work independently. Check both initial response and evolved selected-bin energy. The matching integrated fixed-shape replay records the loss of sensitivity to redistribution at fixed total. |
| Harmonic scope | Use an admissible nonnegative pitch law with a nonzero even term to separate the two harmonic rates in an independent reference. For equal initial harmonic energies the frozen two-rate versus equal-mixture energy ratio is `cosh[(g₁−g₂)t/2]`, with `g_i` fractional **energy** rates. Predeclare a resolvable effect and score the closure difference or the documented admission refusal for uncertified preparations. Keep the certified one-branch linear-shell benchmark within its accepted scope. |
| Ordinary Jokipii and null | Add equal-total branch split, amplitude refusal and limiting, exact band-edge and pitch-relaxation cases on the pinned ordinary coefficient. Verify the regularization readback and pathwise plasma-frame kinetic invariance. Freeze a stochastic work allowance for the resonant wave-frame isotropic null and check the full-shell readback, including free streamers, against the independent reference. |
| Fault matrix | Plant branch reversal, shifted resolved debit, doubled marker weight, omitted magnetic factor two, stale live coefficients, missing clock, crossed gap wall and omitted host-weight Jacobian at the relevant layer. Check the detecting observable named in the B11 plan. Detect clock and weight faults with deterministic readback. Reuse B10's replay evidence for the restart claim. |
| Builds, execution and sign-off | Exercise new observer or adapter code in strict-warning and ASan/UBSan builds. Use the accepted MPI-only layouts for scored histories. Rerun the affected B6–B10, checkpoint and CV06–CV12 regressions and the orchestrator readers on the combined committed revision. Archive case inputs, metrics, timings, faults and signatures. |

The B10 OpenMP fix should assign disjoint, nonempty physical work to
each requested worker in the diagnostic fixture and carry it through
the same production stage, thread-local accounting and owner reduction.
Read back which particle keys each worker advanced. Compare their union,
the trajectories, the energy ledger and the reduced final state with the
one-worker case. Exercise production dynamic scheduling separately and
retain the original weekly failures and the eight-case affinity retry.
Waiting policy and placement document that retry. Deterministic
participation in the diagnostic must also hold under ordinary launch
settings. [B10 retry](../../../test_output/srcSEP/b10-b11-run.Hh8iUOlR/b10-openmp-retry-evidence.json) · [B11 control requirements](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#4-native-experiments-and-discrimination)

## 6. Order, decisions and closure

**Development evidence, 7 December.** The weekly controls now include
12 native cascade cases and 10 linked carried-clock cases, including
the two fixed-total reseed counterparts. They passed on the isolated
MPI build. At 25 s host steps, one active branch lost 64.728 mJ in
integrated storage and with the resolved seed at bin 127. Moving the
resolved seed to bin 30 transferred 65.775 mJ out of the seed with
zero dissipation. The corresponding continuous values are 64.739 and
65.798 mJ. The owner approved cascade-off for both representations in
the stationary one-active-branch benchmark on 7 December.
[Signed disposition](b11_cascade_disposition.json)

The fixed-total reseed changed the independent expected bin-39
particle work by −0.227 µJ in the first 100 s resolved interval.
The same-key native realization changed the decoded bin-39 work by
+2.71 µJ in that interval. This is a wiring witness, with statistical
agreement left to a sized ensemble. The integrated direct and
reseeded histories matched. At the proposed
sizing densities the all-path withdrawal reached 5.025/5.266 J against
the 1 J branch seed in integrated storage. Twelve resolved bins per
sign failed the sufficient reserve bound at 600 m⁻³. Continue to treat
the full-window refusal risk as unresolved. The B10 diagnostic also
passed eight one- and two-rank, one- and two-worker layouts under
ordinary OpenMP launch settings, with both model histories invariant
under the layout change.
[B11 linked development](../../../test_output/srcSEP/track-b-development.7GnZxHBO/b11-policy-controls/development.json) · [B10 layouts](../../../test_output/srcSEP/track-b-development.7GnZxHBO/b10-openmp/results.json)

On the rebuilt packed-record accessor implementation, all 24 bounded
native cases passed with ASan and UBSan enabled on the changed adapters
and the exchange host. Both representations passed their compiled
initialization and live-rate fault controls. The B9 source suite
separately caught reversed propagation, shifted resolved debits,
missing equipartition, missing clocks and a missing gap wall. The
candidate exponential bound was inconclusive in both representations.
[Sanitizer cases](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/packed-sanitized-controls/development.json) · [Native fault cases](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/registered-b11-fault-controls/results.json) · [Source fault log](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/strict-source-retry.log) · [Full-window bound](../../../test_output/srcSEP/track-b-parallel.KvVbviWy/refusal-envelope.json)

An archive replay with four training keys and four disjoint evaluation
keys per preparation used the count-conditioned innovation as a
directional control. At 60 representatives growth/damping paired SDs
fell from 1.90/1.96 to 0.69/0.59 mJ. At 80 they fell from 1.71/1.36
to 0.84/0.62 mJ. The sample supports further directional sizing.
Per-arm agreement retains its own margins and requires its own
variance and bias evidence. [Archive replay](../../../test_output/srcSEP/track-b-development.7GnZxHBO/archived-directional-control.json)

| Order | Deliverable | Review or acceptance point |
|---|---|---|
| 1 | Evaluate the owner-selected integrated shared-key design under §2.3. Measure raw, odd, even and paired work with the same four arms per key. Add the smaller count only if time permits. Use existing resolved archives for the paired/odd diagnosis. | Publish the covariance, reconstructed per-arm precision, complete design cost and any deadline-limited measurements. Keep raw agreement unresolved if the design misses the approved margins or weekly cap. |
| 2 | Collect B9/B10 receipts, exercise the observer/replay, bounded controls and cascade witness. Diagnose the resolved discrepancy under §2.4 and confirm resources for any fresh resolved test. | Show the arm-specific conclusions, bias, refusal, precision, utilization, memory and runtime. Verify the bounded controls and report the cascade outcomes independently. |
| 3 | Freeze the complete feedback manifest and scope. | Owner approves the case list, physical assumptions, margins, bias allocations, sign, power, refusal limits, key plan and measured weekly runtime. Record cascade-off or authorize the additional cascade-enabled benchmark. |
| 4 | Run the registered scored campaign and regressions, then publish both B11 verdicts. | Every mandatory row of each signed claim has an evaluated result with immutable artifacts. Sign integrated and resolved records separately. |
| 5 | Deliver B11 results and uncertainties to B12. | Bind each B11 verdict and the corresponding Track A native stationary-deck evidence before native pairing. Score resolved and integrated pairings according to their frozen scope. |

The integrated development budget evaluates the approved shared-key alternative.
The paired interval-work replay and bounded cascade applicability check
have independent development paths. B11 can proceed independently of unfinished Track A
native gates. B12 additionally needs the common stationary deck,
approved thermal/domain inputs and both qualified paths.
[B11 exit criteria](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#7-exit-record-and-review-decisions) · [B12 native dependency and sign-off](B12_PAIRED_MODEL_COMPARISON_PLAN.md#6-automation-budget-and-closure-record)
