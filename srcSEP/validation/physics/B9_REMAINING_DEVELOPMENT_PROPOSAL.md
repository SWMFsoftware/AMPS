# B9 remaining code development

**Draft for independent review, 8 December 2026.** Base AMPS revision
`53dfd46a6e2e80f3482b9993909b8d5cdcd3caf7`.

**Owner execution decisions, 8–9 December 2026.** An approved key
matrix runs to completion without the earlier driver timeout. On
9 December the owner rejected the projected multiweek campaign and
approved a 12 wall-hour total on eight slots. The owner also approved
replacing sampled innovation after independently verifying the replay
and the native-key mean-error bound within the work allowance.
Price a replacement against the full allocation before a scored launch.
The weekly job reads persistent qualification receipts. The signed
physics, precision, reference bias and refusal criteria control the verdict.

The [closure execution proposal](B9_CLOSURE_EXECUTION_PROPOSAL.md) gives the
run order, decision points and evidence needed to finish these gates.

## 1. Deliverable and scope

Deliver a reproducible qualification runner for the existing B9 exchange. For
each legacy representation, it must establish the signed live-minus-frozen
feedback, bound each arm's work error at the declared cuts, and establish a
full-window refusal bound. The stationary, one-active-branch exchange kernel
and atomic wave/particle publication were signed off on 2 December. Production
changes become necessary if a replay or deterministic control identifies a
defect. Start with the read-only diagnostic hooks and the independent
reference. [B9 acceptance contract](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#7-exit-record-and-decisions)

The first verdict covers a stationary homogeneous proton plasma, straight
fixed tube, one interior measurement cell, and one seeded propagation
branch per run. Wave advection, reflection and cascade are off. The
particles stream within the cell. Use both propagation directions and
both anisotropy signs per representation. Keep the host batch order,
carried optical depth, gap walls, bin ownership, and atomic refusal
unchanged. The two-occupied-branch prototype, B10 restart and the B11
kinetic benchmark have separate qualification contracts. B9 compares
against the matched host step, pitch mesh and storage law. Carry the
remaining discretization or finite-weight error to the declared physical
target as an explicit allowance when the claim requires it.
[B9 plan](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md) ·
[B11 benchmark plan](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md)

| Gate | Approved planning input | Implementation consequence |
|---|---|---|
| Absolute work agreement | Each live and frozen arm at each nonzero scored cut uses `abs(δ_ref)/4` J, with `δ_ref` the independent contrast for that preparation and cut. | Keep both raw means, their covariance and their individual bounds. The B11 weekly continuum calculation gives integrated growth/damping planning margins of 0.158/0.156 mJ at 2,400 s. The B11 continuous-feedback halved-pitch calculation gives resolved margins of 3.975/3.493 mJ. The B9 matched-batch references give their own margins. [Reference comparison](B9_CLOSURE_EXECUTION_PROPOSAL.md#11-reconcile-the-archive-before-requesting-new-native-work) |
| Resource refusal | At most 1% per complete live window, with 99% simultaneous confidence across the eight preparations. | Develop a mathematical certificate for the native keyed law at the tighter campaign allocation. Include selection bias in the work budget. The empirical route would require hundreds of thousands of live windows per preparation at representative campaign sizes. [Refusal sizing and estimand](B9_CLOSURE_EXECUTION_PROPOSAL.md#2-certify-native-full-window-refusal-risk) |
| Execution cost | 12 total wall-hours on eight slots. | Price the build, reference, replay, native arms, controls, I/O and scoring. Measure rank layout, slot utilization and RAM. |
| Scope freeze | Signed acceptance of the existing implementation and approval to evaluate a shared-key design are on record. | Freeze the final sampling plan, estimator, reference target, bias allowances, cuts and thresholds before scoring fresh keys. |

[Recorded planning decisions and margins](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#21-start-with-the-measured-limiting-cases)

## 2. Evidence that sets the development priorities

| Development result | Consequence |
|---|---|
| Integrated shared-key sizing at 250 m⁻³, 60 representatives, 100 s steps over 2,400 s completed 30 four-arm keys. The effective-time shadow reduced the live work SD from 17.16/16.67 mJ to 1.10/1.36 mJ. Even the optimistic one-direction allowances were about 1.05/1.04 mJ. | Use these values to design a new precision test. Their use for estimator development excludes these keys from the scored campaign. The full family has a tighter cost constraint. |
| Resolved at 600 m⁻³, 240 representatives, 25 s steps over 2,400 s. The independent finite-population follow-up completed 32 fresh pairs per sign. The native minus independent conditioned excess was +1.273 ± 1.635 mJ for growth and −0.690 ± 1.718 mJ for damping, using simultaneous Welch half-widths. | The finite-population model explains most of the previous gap. Confirm it by arm and bound its difference from the matched deterministic reference before sizing the production comparison. |
| The integrated time-change preflight gave an energy-exhaustion bound below 10⁻⁵³ for two forward preparations on one archived initialization. | Reproduce the preflight in maintained code, qualify its assumptions on the native path, and extend it to the backward preparations and the full admissible initialization. |
| The existing deterministic reserve test exceeds available energy in 12 resolved bins per sign on the 600 m⁻³ deck. | Use a probability bound that follows the coupled bin evolution. Retain the reserve test as the cheap first check and as a diagnostic. |

The local exploratory receipts are pinned here for review. During
implementation create a small versioned anchor with the recorded metrics
and a regeneration command. Keep full generated histories in
`test_output/srcSEP`.

| Local receipt | SHA-256 |
|---|---|
| [Integrated shadow](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/b9-integrated-feedback-shadow.json) | `085eed4d4533ab03f5558be18d0ae21d198626b1ae108ce29165c862dbcacff7` |
| [Resolved bias comparison](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/b9-resolved-bias-comparison.json) | `b05115e43818d84c4f4374ff0703b368438f01e87d29974d559d87e076bffc8f` |
| [Integrated refusal preflight](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/b9-integrated-refusal-certificate.json) | `b47f080b0ed6510b701b67090f21f6f4855198fba5c43eeede308ee275d7d9c0` |

[Tracked shared-key sizing anchor](b11_integrated_shared_key_sizing.json) ·
[Existing refusal envelope](../../test/b11_refusal_envelope.py)

## 3. D1 — Common native evidence and independent replay

Reuse the B9 native observer and B11 packed clock traces. Extend the
diagnostic schema only where the existing trace lacks a required
operand. At each committed cut retain cell and owner identity, active
wave energies and their generation, inactive-branch energy, batch
length, signed work, key, mesh and bin-map identity, pitch node,
weight, wave-frame momentum and residual optical depth. Keep the
typed first refusal, attempted interval, last committed state, and
failed owner bin with its old, debit and proposed energies when
applicable. Export staged work for a rejected owner payment if it is
already available at the rejecting call site. Separate attempt and
commit evidence so a rejected interval cannot disappear from the score.
Use bounded event traces for direct stream replay and compact per-cut
readback for the powered campaign. Test observer on/off identity of
particle, wave, RNG and ledger state on one and two ranks.
[Native observer](../../util/sep_b9_native_validation.cpp) ·
[Wave owner](../../legacy_b9_exchange.cpp)

Build the independent host-time birth–death generator `Q_n` from
the physical inputs and published wave energies at the start of batch
`n`. Its adjacent-link rates are in s⁻¹ and the diagonal is the negative
sum of outgoing rates. Use native nodes and bin labels as the mesh to be
verified, reconstruct their physical rates independently, and compare
all exercised rates with native readback. For fresh clocks propagate
with `P_n = exp(h_n Q_n)`. Split at gap walls. Use reversible symmetric
tridiagonal blocks or uniformization with a bounded tail. Cross-check a
two-state analytical case and a separate propagator. Verify mass,
nonnegativity and zero probability across walls.

At a cut with carried depth `τ` and total rate `λ_i > 0`, the first wait
is `τ/λ_i`. If it lies in the interval, apply the independent mark
probabilities `q_ij/λ_i` and propagate the remaining time. Test a zero
hazard, a fresh clock, and an exact wait at the cut. The signed B9
`Scatter` routine fires at equality. Its finite-precision replay must
exercise the actual rule and report differences in hazard and mark, as
well as terminal work. The count-conditioned path remains useful for
expectations in one arm when unused depths and future random draws are
unobserved. Paired streams may correlate with one another. Use joint
keys as the independent sampling units for inference.
[Production rate and clock law](../../util/sep_b9_legacy_exchange.cpp) ·
[Existing matched-mesh reference](b9_feedback_preflight.py)

For particle `i` let `G_i = w_i γ_A v_A p′_i` in joules. Let
`Ψ_j(a)` be the cumulative oriented pitch increment of links assigned
to bin `j` between the block origin and node `a`. Then a transition
`a → b` gives signed particle work `Y_i = G_i (μ_b − μ_a)` and
magnetic energy change `−G_i (Ψ_j(b) − Ψ_j(a))/2` in bin `j`.
Evaluate both per arm and compare independently decoded work with the
ledger. In the frozen arm, independently check the work supplied by the
holding account. For the live arm, an interval innovation is
`Y_n − E[Y_n | entry state]`. A wrong native jump probability may bias
the innovation even when conditional expected work looks correct. Score
it alongside the raw work. If an interval refuses, retain the observed
prefix and attempted debit and apply the predeclared failure or censoring
rule. Dropping only refused paths would bias the score.

At the declared cuts also evaluate the weak-form energy moment from
the independently evolved distribution and the two harmonic rates.
Use the same physical band and time convention. Report the native mesh
deficit, equal-harmonic closure difference and reference uncertainty
separately. At onset anchor the normalization and signs to B6.
At later cuts compare the independent pitch flux with the same
resolved-bin work projection used in the generator. Check convergence
of the moment under pitch and speed refinement. This is the evolved
energy-moment check in the B9 contract.
[Scattering energy moment](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#scattering-reference-and-energy-moment) ·
[B6 reference](b6_legacy_closure_reference.py)

**D1 exit.** Reconstruct the two signs and both directions in both
representations. Clock and energy checks detect planted changes to wave
and particle clocks, the gap wall, bin selection and the factor of two.
Owner and replica tests detect a dropped rank, missing cut and duplicate
receipt. Observer overhead is measured with the bounded and per-cut
settings separately. A detected native-law mismatch blocks sizing of the
affected representation until a focused correction passes.

## 4. D2 — Integrated precision study

1. Extract the existing effective-time shadow into a testable reference
   helper. With an integrated owner and fixed spectral shape,
   `Q(W) = (W/W_seed) Q_seed` in the frozen host batch. Advance a
   deterministic matched reference clock by
   `s_(n+1) = s_n + h_n W_ref,n/W_seed`. Replay a seed-generator shadow
   on each key and evaluate it at that deterministic clock. Compute the
   shadow mean independently using the seed-chain propagator and frozen
   initial weights. Verify the frozen shadow against native trajectories
   on a short common-key witness. Record the native clock, shadow clock,
   raw work and control-variate correction separately.
2. Keep the existing raw-arm score and evaluate the shadow and the
   count/depth-conditioned innovations as separate diagnostics. Within
   existing approval, use a fixed trained correction for the directional
   contrast only. Measure covariance on disjoint development and
   evaluation keys. Test whether residual-clock information or a second
   deterministic shadow cut materially improves the precision. Keep the
   feature set fixed during evaluation. A common work offset and a
   live-only clock or rate fault must survive the diagnostics.
3. Publish raw, paired, adjusted, and even/odd work precision for both
   signs. Growth and damping share keys. Report the covariance of the
   even and odd coordinates and reconstruct the per-arm errors. A
   statistically precise odd component supports a conclusion about that
   component. The even live reference can be nonzero and still needs a
   bound. Use the archived representative count and size the mandatory
   innovation coordinate alongside arm agreement. Defer the second
   integrated marker cohort. Price each preparation
   against a simultaneous upper variance estimate, fixed bias
   allowances, measured slot utilization and full campaign overhead.
4. Implement an explicit sizing result with limiting coordinate,
   estimated wall time and available precision. Use the measured variance
   and reference uncertainty to size the full campaign at the approved
   precision. Preserve the directional result under its own criterion. A proposal
   to use a centered shadow for agreement must return for owner review.
   It must justify coverage for the original raw-work expectation,
   maintain the same margins, prove the shadow mean and its error bound
   independently, and retain unadjusted arm and innovation checks
   sensitive to native-law errors.

**D2 exit.** Compare the raw and proposed per-arm shadow estimators on
the same archived keys, with point and upper variance costings. Submit
the endpoint choice, independent shadow-mean proof, live and frozen keyed
replay, native conditional-mean bound, fault sensitivity and full-family
price for approval. The sampled innovation alone projects to about 537 days
on the archived endpoint sizing assumptions.
[Integrated estimator decision](B9_CLOSURE_EXECUTION_PROPOSAL.md#12-integrated-storage)
[Historical integrated precision study](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#23-measure-two-ways-to-reduce-cost)

## 5. D3 — Resolved finite-population reference and bias

Implement an independent matched-batch endpoint simulator. Within one
batch each particle advances on its fixed connected block under the
frozen per-bin energies. Draw a terminal node from the verified
transition row. Sum the per-bin potential changes, test the aggregate
capacity and publish the new bins for the next batch if feasible. This
telescoping construction captures batch-end work and wave changes.
For streaming, cut-equality, residual-depth and refusal-path checks,
retain the event or clock replay from D1. A terminal-node simulator
cannot establish those path observables. The endpoint model uses
independent keyed seeds and integrates unused depths out of its
single-arm transition laws. Archive the exact live/frozen coupling if
the reference reports paired confidence intervals.

Diagnose the gap in this order.

1. Verify deterministic native rates, initial weights, mirrored
   frozen expectations and individual bin payments. Compare the frozen
   raw arm and the conditioned live/frozen innovations against their
   own references. Use the shared-key odd frozen comparison to improve
   sensitivity, with a separate deterministic balance check for the
   even reference. Report existing wider raw intervals.
2. Measure the native-minus-finite-population residual and the
   finite-population-minus-deterministic bias for each arm, contrast and
   cut. Use development cohorts with matched physical density, seeded
   energy, window and masks. Change marker weight and host step
   independently. Reuse the 120/240 representative data and the
   100/50/25 s receipts before commissioning more native work. Add a
   lighter-weight reference level and fresh keys chosen by the measured
   upper variance. Present any extrapolation alongside the observed
   intervals, and require evidence for its scaling. Include reference
   discretization, arithmetic and sampling uncertainty.
3. Route a deterministic or statistically resolved native-law
   discrepancy to the first divergent interval and a failing regression.
   If the observed excess is attributable to finite weight, test whether
   the bound fits the matched deterministic target. A finite-population
   acceptance target or a different deck requires an explicit scope
   decision. An interval crossing the error allowance remains unresolved.

**D3 exit.** Publish a by-arm residual and bias table at every scored
cut with a bounded reference and a costed recommendation. Use separate
resolved planning. The archived 25 s run used about 78% of eight slots
and peaked at 7.66 GiB per process. A new 32-pair run at that setting
was estimated at roughly 2.1 h per preparation. Start bounded native
480-marker admission alongside the independent 2,400 s bias measurement.
The execution proposal specifies the four preparation bounds, fixed
sample and precision gate. [Resolved decision run](B9_CLOSURE_EXECUTION_PROPOSAL.md#13-resolved-storage)
[Resolved refinement and cost](B11_POWERED_FEEDBACK_AND_CASCADE_CLOSURE_PROPOSAL.md#24-bound-bias-and-refusal-independently-of-sampling-error)

## 6. D4 — Full-window refusal bounds

For both representations certify the same initialization, caps, interval
schedule and solver policy used by the native campaign. Separate wave
exhaustion from numerical clock underflow, failed staging and domain
exit. Check confinement with the speed envelope over reachable pitch
states and the actual initial positions. Check zero-rate/zero-energy
bins, gap connectivity, arithmetic roundoff in successive owner
updates, and the available floating-point and event-count range. A
step-underflow bound must account for the native finite open-uniform
range, rates and subtraction guard, or include a separate conservative
probability contribution. State the probability measure on keys and
the assumptions needed to carry the ideal independent-clock result to
the native keyed generator. Record any numerical guard or coupling
allowance explicitly. A proof under only the ideal law remains
preflight evidence until the native bridge is accepted.

Because the scorer requires complete work histories, the freeze also
needs a campaign completion allocation. For each preparation with `N_i`
scored live windows and allocated campaign risk `r_i`, require the native
upper bound `p_i ≤ min(0.01, r_i/N_i)`. The allocation and work key count
must be reviewed together. [Execution proposal](B9_CLOSURE_EXECUTION_PROPOSAL.md#2-certify-native-full-window-refusal-risk)

### 6.1 Integrated certificate

Use seed-generator time `s(t) = ∫ W_hold(t)/W_seed dt`. Before the
first refusal the staged paths are independent seed chains in this
time under the ideal random-stream law. The pathwise maximum magnetic
credit bounds `W_hold ≤ W_max`, giving
`s(T) ≤ T W_max/W_seed` for all approved initial states. With cumulative
represented particle work `K(s)`, negative proposed energy requires
`K(s) > 2 W_seed` in exact arithmetic. Shrink this threshold by a
proved accumulation and conversion error allowance. Cover the entire
expanded horizon, including a potentially refusing batch, as follows.

- For deterministic seed-time cuts, bound the mean work from the
  weighted occupancy of each block and total-variation contraction
  against its stationary distribution. Apply the one-sided independent
  bounded-sum tail `exp(−2u²/Σ_i r_i²)`, where `r_i` is the full
  represented work range in that particle's block and `u` is the
  threshold remaining after the mean and between-cut reserve.
- Between cuts, the maximum jump magnitude and aggregate hazard bound
  how many upward joules are possible. Use a dominating Poisson count
  with rate bounded by the sum of all particle maximum hazards.
  Round the required number of jumps down and evaluate and sum tails
  in log space with conservative error bounds.
- Verify native `Q(W)` scaling over all four integrated preparations
  including zero, low and high admissible owner energies. Include both
  native field/pitch signs and heterogeneous marker weights. Prove that
  the grouped initial conditions cover all scored keys or include
  their initialization variability in the bound. Reuse the existing
  preflight as an anchor on one key.

For the 60-representative integrated deck, the initial momenta, pitch
nodes, represented weights and positions are independent of the campaign
key in the hashed native driver. The preflight verifies the identical
cut-zero image by preparation across the archived live and frozen arms.
The native clock probe exercises the populated rate table at zero, 1 J
and 7 J to bound every reachable hazard by 0.512 s⁻¹. On the 64-bit
significand clock, the smallest fresh optical depth corresponds to a
wait larger than the clock spacing anywhere within the 100 s interval.
A carried depth lacks that lower bound.

Under independent open 53-bit mantissas, the optical-depth interval for
an underflow near a host boundary can be formed by withholding the
pending mark and conditioning on the other particles' draws. Before that
mark's occurrence the actual path uses this same evolution. The sum of
the maximum conditional finite-lattice probabilities over episodes and
host cuts, plus the clock-episode count tail, bounds the IID clock guard. This
does not transfer directly to the keyed law. The joint support of even
two independent lattice draws has about 2¹⁰⁶ points, compared with at most
2⁶⁴ native outputs across all keys. The scoped campaign therefore
requires an event-specific mathematical bound for the native keyed law.
[Clock preflight and focused checks](../../test/README.md#b9-finite-legacy-exchange-and-feedback-pilot)

### 6.2 Resolved certificate

Use a first-exit bound at host batch ends. Define an enclosing set
`S_n` for weighted node counts by speed class and owner-bin energies
before batch `n`, starting with the frozen initialization. Condition
on the history through that batch entry with unused waiting depths
unobserved. On each possible entry state, the batch wave values are
fixed and the particles have independent terminal-node laws under the
ideal clock process. For each monitored count projection and bin debit,
bound its conditional mean and variance over `S_n`. Use the node
potential to bound each particle's contribution, in joules for a bin
and represented count for a population projection. For a sum with
conditional variance at most `V` and centered terms bounded by `b`,
the one-sided deviation bound is
`exp(−u²/[2(V + bu/3)])`. Use both tails for two-sided projections.
Verify conservative interval arithmetic for the generator,
propagator, moments and owner guards.

Build `S_(n+1)` from these conditional bounds inflated by the allocated
deviations. Denote exit allowance by `η_n`. If all admitted states of
`S_(n+1)` have nonnegative proposed energy with arithmetic margin, a
budget refusal implies a first exit. The probability of any exit is at
most `Σ_n η_n`. Include proven zero bins as exact invariants. Track
the shared dependence of wave energy and marker counts using the
telescoping per-bin work. Start with only occupied pitch blocks and
linked bins, and use weighted work projections along with conserved
mass.

For a first implementation, evaluate a center generator `Q₀` per
enclosing set and use the stochastic row-matrix norm to bound movement
of the transition matrix. The integral difference of the two
propagators gives
`||exp(hQ) − exp(hQ₀)||∞ ≤ h ||Q − Q₀||∞`, where the norm is the
maximum absolute row sum. Bound the right side with the linear
per-bin rate coefficients and roundoff. Apply the bound to the
centered bin or count observable and its square to enclose moments.
Preserve correlation between bins and occupancies through the exact
bin-potential identities before inflating again. This gives a tested
first bound even if it is loose. A provisional split assigns 80% of
the preparation's effective bound `min(0.01, r_i/N_i)` to batch exits
and 20% to any remaining bridge or numerical refusal terms.
Require a proved contribution for each term and review the split
before freezing.

Check a small reducible chain by exhaustive batch-end
enumeration at multiple steps. Expand to the pilot deck and report the
first step, bin and inequality that exhaust the allowance.

If the enclosing sets widen too far, use a verified narrower
projection or reference tube with a bounded propagator remainder.
Sampled minima, mean fields alone and empirical no-refusal runs cannot
bound the supremum over the enclosing set. Keep the strict 1% target
and return the specific unresolved bound when the calculation is
inconclusive. Changing the deck, empirical budget or target requires
owner approval.

**D4 exit.** Per-preparation receipts identify the signed contract,
capacity guard, uncertainty and limiting terms. Negative controls use
a genuinely depleted bin, a shifted link-to-bin map, underestimated
weight or hazard, and a planted missing contribution to the probability
sum. Tiny exact cases must show that the certificate dominates the
enumerated refusal probability. A bound that exceeds the threshold
returns an unresolved qualification row. It must never be printed as
a certified native pass.

## 7. D5 — Runner, automation and closure

Implement one runner using the existing native test launch, observer
and work-decoding helpers. Keep the B9 matched-mesh and B11 kinetic
verdicts distinct. Add selectable source checks to the existing B9
target and SEP nightly source registry. Use the standard SEP native
build for bounded linked readback. The weekly long routine runs
compile-time mutants and reads persistent qualification receipts.
Launch the powered campaign separately. Register each new test with its implementation. A
`--preflight` action should validate the exact manifest, coverage,
licenses for any stored fixtures and risk allocation without
submitting scored arms. A separate scored action must require the signed
manifest, executable hash and expected case/key matrix. Reuse established
`--build-revision`, `--jobs` and `--timeout-s` conventions.
[B9 source target](../../makefile) ·
[SEP orchestration](../../../tools/sep_test_orchestrator.py) ·
[Weekly runner registry](../../../utility/nightly/runners.long.json)

Source and linked implementation locations for review.

| Increment | Reuse or extend |
|---|---|
| D1 observation | Reuse the bounded B9/B11 observation routes in `srcSEP/util/sep_b9_native_validation.cpp` and the verifier/decoders in `srcSEP/test/run_b11_legacy_benchmark.py`. Add fields at the observer or refusal receipt only when the contract needs them. |
| D1–D3 independent solution and estimates | Reuse preparation and SI constants from the versioned B6/B11 fixtures and the independent generator construction in `srcSEP/validation/physics/b9_feedback_preflight.py`. Place the matched-batch, endpoint and shadow routines in a B9 reference module under `srcSEP/validation/physics/`. Record its numerical dependencies and independent checks. |
| D4 refusal | Extend the `srcSEP/test/b11_refusal_envelope.py` path or have it call a common B9 certificate module. Keep the deterministic reserve calculation and add separate result fields for integrated and resolved probability proofs. |
| D5 scoring | Put the scored B9 manifest, launcher and exact-key reader under `srcSEP/test/`. Reuse native B9/B11 launch helpers. Keep the analytical reference callable without an AMPS executable. |

Freeze the family of coordinates before sizing. Use independent campaign
keys as sampling units and apply a simultaneous interval procedure to
their raw and paired work vector, preserving dependence across signs,
arms and cuts. A 1% work-family error rate includes any sampled
reference bias used in the decision. The proposed split is 0.5% for
reference bias and 0.5% for native work with 90% planning power. Where `|δ_ref| > b`, the initial
normal-approximation count for a directional score is
`ceil([(z_(1−α_i/2)+z_(1−β)) s_upper/(|δ_ref|−b)]²)`.
Check simulated coverage and power against reference and material-fault
cases before freezing the procedure. A directional pass requires a
simultaneous contrast interval, expanded by its bias budget, to exclude
zero in the prescribed direction. Agreement requires the entire
bias-expanded interval for each raw arm minus its reference to fit its
own margin. Score zero-effect cuts with the declared deterministic or
absolute checks. Count energy and streaming equivalents once in the
statistical family and keep the deterministic ledger assertions.
[Statistical design](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md#53-freeze-the-statistical-design-after-51)

Use atomic per-arm receipts and a durable summary on interruption.
Resume with the same key only when source, executable, deck, reference
and MPI/worker layout identities match. The reader checks the exact
coordinate set, duplicate and missing arms, initialization, reference
hashes, refusals and last committed cut. Record refused trials in the
denominator. If a plan has an explicit censoring rule, preserve its
stopping event and attempted evidence. Use `FAIL` for an evaluated
criterion outside its allowance, `ERROR` for corrupt or broken
execution, and `SKIP` for an unqualified or infeasible scored gate.
Archive stdout, manifests, reference bounds, covariance, sampling
plan, width and cost estimates alongside any reported verdict.

| Order | Independently reviewable increment | Acceptance before proceeding |
|---|---|---|
| 1 | D1 observer/replay and scoped fault checks | Existing B9 transaction, native clock and B10 restart regressions pass. Independent results are stable under one- and two-rank layouts. |
| 2 | D2 integrated precision and D4 integrated proof, in parallel with D3 resolved reference and the D4 resolved proof | Publish per-representation feasibility, bias and refusal results. The same observer inputs and manifest definitions are used by all four paths. |
| 3 | D5 runner and small pipeline dry run | Reject missing and reused keys, dropped refusals, stale references, mismatched binary and layout. Measure runner and build cost. |
| 4 | Freeze and score each ready representation | Review reference targets, final margins, sign and power, bias and confidence allocations, refusal interpretation, all scored cuts and keys. Run fresh keys to completion and issue separate verdicts. |

Before a scored launch, rerun the existing B9 source and native exchange
matrix, the affected B7/B8 predecessor controls and the B10 restart
checks if any shared readback or state interface changed. Use the nightly
`b9-native-exchange` step on the standard build and the existing
`test-b9-legacy-exchange` source target. Preserve the no-entry gap
control, zero resonant work for particles initially inside the gap,
exchange-off, wave-frame isotropic and two-active-branch refusal controls.
Repeat the changed native observer or adapter under strict warnings,
ASan/UBSan, and advertised MPI layouts. Record the reproduction commands
and exact case counts in the closure receipt.
[Existing source and native tests](../../test/README.md#b9-finite-legacy-exchange-and-feedback-pilot)

The first implementation increment can proceed with the current signed
physics and planning values. Finalize the statistical design before
allocating a scored campaign. If either representation misses
precision, bias or the refusal bound, record the blocking quantity and
follow the corresponding diagnostic and refinement procedure. Sign each representation only when its
mandatory rows are evaluated against the frozen contract and the
evidence is pinned. Forward the resulting B9 closure receipt to B10
and B11.

## 8. Implementation and evidence

The native `srcsep-b9-qualification-v1` observer and the independent
reference, bias and probability reducers use the two legacy owners
through B11N01. The native qualification runner publishes immutable
per-arm receipts and resumes only exact matches. The nightly bounded
matrix covers plain, depth and compact observations. The weekly
registered entry reads the persistent qualification output. The scored
launcher requires the reviewed signed design. Reproduction commands are in the
test README. [B9 tests](../../test/README.md#b9-finite-legacy-exchange-and-feedback-pilot) ·
[Development anchor](b9_feedback_development_anchor.json)

The weekly reader ingests hash-verified archived scores by representation.
Scored preflight enforces the joint key design, split work-confidence
budget, campaign refusal allocation and selection-bias allowances. The
independent keyed replay passed 64 integrated and 16 resolved compact
archive arms. The reduced occupancy oracle verifies small finite
states under independent exponential clocks. Remaining development
includes the native-key mean and refusal proofs, qualified first-batch
rate exports, adjusted scoring and native admission for a smaller deck.
Use the same scored coordinate list in final sizing.
[Required implementation and tests](B9_CLOSURE_EXECUTION_PROPOSAL.md#implementation-required-before-freezing)

| Remaining qualification item | Development result |
|---|---|
| D1 native observer and weak-form moment | The observer and MPI identity matrix passed, including signed work and holding ledgers. The short work-moment cases include both signs and propagation directions for each representation. They measure the initial mesh difference and evolving harmonic sensitivity. |
| D2 integrated precision | The 30-key forward archive shows that raw per-arm agreement requires a substantially larger cohort at the approved margins. The smaller fresh two-direction pilot has two joint keys per direction. It tests the full-window data path and the independent shadow but cannot support a powered precision freeze. |
| D3 resolved bias | The independent finite-marker reference produces per-arm and paired errors over every cut. The 16-pair samples do not bound the individual arm errors inside the approved margins. Half-weight growth and paired damping probes exercise the refinement and reduction. |
| D4 refusal | All archived cut-zero images agree per integrated preparation on the pinned 60-representative deck. The finite-word IID clock guard and the ideal wave-budget bound are separate preflights. The keyed-law transfer, final scored initialization and full native numerical refusal risk remain open. The resolved 600 m⁻³ first-exit enclosure loses positivity in the second batch in bins 29 through 40. |
| D5 scored design | The signed-manifest gate, scorer and weekly reader are implemented and tested. The actual powered rows report `SKIP`. The scored campaign still needs accepted physics bounds and a reviewed case and seed freeze. |
