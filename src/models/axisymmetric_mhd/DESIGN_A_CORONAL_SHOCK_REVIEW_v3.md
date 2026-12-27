# Design A coronal shocks · Third technical review

**19 December 2026** · [Proposal, draft 3.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md) · [Response to review 2](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md) · [Previous review](DESIGN_A_CORONAL_SHOCK_REVIEW_v2.md)

**Recommendation. Accept the architecture and revised order of work in principle. Request targeted corrections before freezing the affected tests.** The revision resolves the circular dependencies, preserves the manufactured wind on extension, and separates the offline product from extrapolation. The first actionable decision is whether to put the minimal quiet-state interface (N11) in Stage B. I recommend doing so, subject to the existing Stage A report and owner decision. Settle the flux and ledger contract in finding 1 before implementing it. The later findings can be addressed in their respective phases.

Two results materially change the planning estimates. The suggested **522 km** V8 reference accuracy is insufficient for a passing order calculation under the stated rules. The proposed cadence can also fail the **34,785 km** height limit for a perfectly located front. Neither issue calls for relaxing a physical tolerance.

## Disposition of the response

| Previous finding | Assessment of the response and draft 3.0 |
|---|---|
| 1. Work order | **Resolved in design.** DP1a precedes the pulse test, DP3 now owns the ambient-dependent rows and V9b precedes localized scoring. Keep the [separate Stage B decision](DECISIONS.md#L218). |
| 2. Scoring | **Partially resolved.** The corrected scale and oracle classes help. The description of the existing accumulator is inaccurate and the convergence budget remains inconsistent. See 1–2 below. |
| 3. Passive tags | **Correct principle.** The shared flux preserved uniform fractions in the supplied example. The full update still needs an unambiguous ledger convention, especially during fallback. |
| 4. Conducting base | **Partially resolved.** The characteristic counts, both electric components and the reflection test are sound. One explicitly tested branch has the wrong free variables. See 3. |
| 5. Moving the boundaries | **Outer extension resolved.** The fixed pressure anchor works. The base-height experiment overprescribes the driven inflow. See 4. |
| 6. Timing and coverage | **Definitions improved.** Keep the separate branch, persistent-patch and axial estimates. Revise how the envelope is sampled. See 5. |
| 7. Offline handoff | **Resolved in design.** V13a can qualify independently. V13b requires an eligible track, frozen extrapolation and withheld-data independence. Keep the distinction between file integrity and physical support on a given track. |

A further issue with the new split-field energy test is described in finding 6. This is a review of proposed requirements. It does not approve [Stage A gates](STATUS.md#L5), authorize Stage B, qualify the solver or support event attribution.

## 1. Use one mass correction and define the ledger's accumulation unit

**Before DP1a.** [Proposal N11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L558) · [Scoring rules](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L614) · [Response §2](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L81) · [Response §3](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L107)

### The existing code aggregates by accepted step

The response and proposal say the current scale accumulates increments separately at each Runge–Kutta stage. In the inspected source the solver first [sums signed boundary faces](src/meridian_solver.cpp#L894), then [adds the weighted sum of the two stages once](src/meridian_solver.cpp#L1200). [AbsoluteScale](include/amps_mhd/state.hpp#L130) accumulates the absolute value of each call's argument. [Ledger](src/meridian_solver.cpp#L1276) reads those sums.

For weighted stage contributions +1 and −1, the boundary contribution to the proposed scale is 2. The current contribution is 0. The signed update is correct in this example. The discrepancy affects the denominator, what can be audited and the meaning of an exact-zero test.

**Fix.** Keep the existing accepted-step convention for the production residual unless a new accumulator is deliberately introduced. Add a separate, independently integrated per-face, per-stage audit with unsigned throughput, separate inflow and outflow and the stage weights. Specify which denominator applies to each test. A separate audit must still detect equal and opposite errors that leave the net unchanged. Verify both scales after a rejected stage and a restart.

### The effective flux already includes the subtraction

For mass, the new $F_* = F_{\rm num}-F_{\rm num,q}+F_{\rm ref}$ already removes the quiet discrete rate when $F_{\rm ref}$ has zero discrete divergence. [Combine](src/meridian_solver.cpp#L1097) currently subtracts the quiet mass rate and the ledger books a separate equilibrium term. Reusing both operations unchanged after installing $F_*$ risks applying the subtraction twice.

A one-cell example makes the distinction measurable. Take numerical inflow/outflow of 5 and 4.8, quiet numerical fluxes of 3.1 and 3.0, and reference fluxes of 3 on both faces, in the same mass-rate units. The raw net rate is 0.2, the quiet correction is 0.1, and the correct effective net rate is **0.1**. A second subtraction yields **0**.

**Recommended implementation contract.**

- Update mass from the divergence of $F_*$ once and advect each tag with the same flux and upwind sign. Use the effective mass flux for the mass boundary term. Keep the raw and quiet contributions available for diagnostics. Exclude any correction already included in the booked flux from the additive mass equilibrium term.
- Define the gravitational energy update with the same effective mass transfers. Test the combined fluid-plus-potential energy identity with a stationary potential. Specify which source and energy corrections remain after the mass-flux change.
- Make the quiet flux compatible with the selected reconstruction and correction stencil. If an N5 face is recomputed at first order, specify how its quiet counterpart is obtained. A low-order live flux minus a cached high-order quiet flux need not cancel on an unchanged state.
- Force one corrected face in a quiet nonuniform wind, then repeat with a driven parcel, a reversed effective flux and a restart. Require quiet preservation, tag bounds, independent integrated balance and the expected direction of motion. Deliberately double the mass correction and require rejection.

The supplied [transport example](../../test_output/axisymmetric_mhd/design-a-review-v2-response-20261219/independent_checks_v2.py#L153) is useful. I reproduced the 2.431% drift for unit fraction and zero drift under the shared rule. Clarify [§5, lines 575–578](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L575). The drift example uses an **untagged quiet reference** with tagged transported material. The current initializer [stores the supplied initial state](src/meridian_solver.cpp#L1043). If that state already contains the parcel, the separate frozen-parcel failure can occur. The toy quantifies a mechanism and cannot predict AMPS drift.

## 2. Size references for every test that consumes them

**Before DP3 references and DP4 pilot costing.** [Proposal §7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L626) · [Risk 11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L801) · [Response summary, point 4](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L35)

I support charging reference uncertainty against the original limit. If $\epsilon$ is a genuine bound in the same norm and scale, $d+\epsilon\le L$ certifies that limit by the triangle inequality. A last refinement difference or quadrature tolerance-halving result alone is an estimate. Document how its bound is established, including temporal, extraction and remapping errors. Recomputing a coarser reference also changes $d$, so the observed decision need not change monotonically.

The simultaneous order rule is tighter than the new 10% cap. If the scored level enters the order calculation, $d>100\epsilon$ and $d+\epsilon\le L$ require **$\epsilon<L/101$**. With one common reference bound and an observed last-pair order $p$, the fine error is $d_{1024}/2^p$ for a factor-two ladder. The necessary ceiling tightens to

$$
\epsilon < \frac{L}{1+100\,2^p}.
$$

| V8 example at 1.5 solar radii | Permitted reference uncertainty |
|---|---:|
| 0.5% radius limit, $L=5217.75$ km, magnitude reserve alone | ≤521.78 km |
| Both tests on the 1024 level | <51.66 km |
| Same reference through 2048, illustrative order 1.8 | <14.94 km |
| Same reference through 2048, illustrative order 2 | <13.01 km |

These are necessary ceilings under the specified assumptions. V8 says “converging” without specifying an order. If it requires only monotone decrease, explicitly exclude it from the 100-times order rule and require separation of the error intervals on each refinement, e.g. $d_{\rm fine}+\epsilon_{\rm fine}<d_{\rm coarse}-\epsilon_{\rm coarse}$. Rows with an explicit order such as V3b and V5b still need an order-specific precision plan.

**Fix.** Retain the 10% ceiling for magnitude-only tests. For order tests size to the smallest relevant discrepancy, establish a refinement procedure for the independent reference, and freeze the norm and pairing in advance. A conservative lower order uses $\log_2[(d_{\rm coarse}-\epsilon_{\rm coarse})/(d_{\rm fine}+\epsilon_{\rm fine})]$ when the numerator is positive. State whether the 100-times rule also applies. If V2c measures the difference between two candidates directly, separate that self-convergence test from each comparison with the independent radial solution.

Exercise a fixture with $d/L=(1.6,0.8,0.4)$ and $\epsilon/L=0.1$. The middle-level magnitude passes, while the finest discrepancy is only four times the reference error. An order claim under the current rule must remain unresolved.

## 3. The conducting boundary loses rank on the $a>v_A$ branch

**Before DP3.** [Proposal §4.4](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L267) · [DR1 reservoir rule](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L298) · [Response §4](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L133)

The response correctly counts the waves and reproduces the weak-wave reflection coefficient. Counting the available modes does not establish that the selected data determine them uniquely. For parallel field, normal velocity becomes freely prescribable at the **sound speed**. The backward acoustic wave is the fast wave when $a>v_A$. The two backward transverse modes enter together at $v_A$.

I projected the proposed boundary constraints on the six incoming eigenvectors at $u=250$, $a=300$, $v_A=200$ km/s, a state used by the response. The conducting constraints, density, pressure and normal velocity have **rank 4 on a six-dimensional incoming space**. Normal velocity is already constrained by outgoing acoustic information and two transverse degrees of freedom are missing. The conducting constraints, density, pressure and both tangential magnetic components have **rank 6 out of 6**.

**Replace the radial prescription by the following rule** for positive flow, nonzero radial field and strictly separated transition points. In every row enforce both conducting constraints.

| Radial regime | Incoming modes | Additional reservoir data |
|---|---:|---|
| $0<u<\min(a,v_A)$ | 4 | Density and pressure |
| $a<u<v_A$ | 5 | Density, pressure and normal velocity |
| $v_A<u<a$ | 6 | Density, pressure and both tangential field components |
| $u>\max(a,v_A)$ | 7 | Density, pressure, normal velocity and both tangential field components |

For tilted fields, solve on the actual incoming subspace with a scaled rank and conditioning check. Specify the priority of reservoir targets and how neutral modes are handled. A valid degeneracy can have a perfectly usable invariant subspace. A loss of independent constraints needs a controlled rejection. Avoid a rule that indefinitely halves steps straddling a physical transition. Locate the crossing or explicitly admit stage-dependent incoming sets with compatible data.

**Test.** In V3d inject a nonzero outgoing acoustic perturbation and independent transverse targets into the six-mode example. Verify the realized face data, the outgoing invariant, both electric components and a full-rank solve. Deliberately replace the magnetic targets by the premature normal-velocity constraint. The response script's eigenvalue count alone would accept either choice.

## 4. V14 cannot generally preserve three realized flux histories at a sub-slow base

**Before the diagnostic is specified.** [Base-height experiment](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L308) · [Response §5](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L172)

I independently confirm the fixed-anchor remedy for the outer-domain experiment, including $T(60)=5.21795$ MK and a radial margin of +52.83 km/s for the example. Retain V2f. The inner experiment has a different constraint. The conducting sub-slow face has only two free reservoir inputs. Fixing realized mass, radial momentum **and** energy per steradian generally imposes three conditions.

Even in the quiet limit the fluxes change with base radius. I moved the base up 16 existing radial faces on the nominal 1,093-cell AM1 mesh, preserving the anchor and magnetic flux. Dividing the face-integrated fluxes by the common mass flux gives the following values.

| Radius in solar radii | Wind, km/s | Plasma momentum per mass, km/s | Total radial momentum per mass, km/s | Energy per mass including gravity, km²/s² |
|---|---:|---:|---:|---:|
| 1.05000 | 1.890 | 14,146 | −53,630 | −114,849 |
| 1.10281 | 2.285 | 11,187 | −50,253 | −109,085 |

The ratios are $u+a^2/(\gamma u)$ for plasma momentum, with $-v_A^2/(2u)$ added for radial magnetic stress, and $u^2/2+a^2/(\gamma-1)-GM_\odot/r$ for energy. The radial wind has zero Poynting flux. This calculation uses the steady manufactured example, with no driven solution assumed.

**Fix.** For DR1 keep the same cap, clock, tag convention and *independent incoming targets*, preferably dimensionless perturbations about each local ambient. Measure total and excess mass, momentum and energy separately at the base and at a common overlap radius. If matching injection is essential, select only a compatible set of independent excess targets and report the third quantity as an outcome. Keep V14 diagnostic. DR2's fixed physical deposit above both bases is the cleaner control for boundary location.

## 5. The DA-13 sampling schedule can reject an exact onset

**Before DP4a.** [Onset and cadence](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L442) · [V12a–c](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L683) · [Response §6](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L179)

Keep the **60 s and 0.05 solar radii** limits and the union of uncertainties. I previously suggested 10 s cuts and a 5 s repeat. Testing those cuts jointly with the half-cadence shift reveals a limitation I missed. For a persistent patch qualifying at 7.3 s on an exactly known radial track, 10 s samples bracket onset by [0, 10] and the shifted samples by [5, 15]. The 5 s brackets lie inside the combined envelope. Its width is **15 s**, even with zero physical or numerical error.

| Primary and repeat cadence, with phase shifts | Envelope | Distance at 1,500 km/s | Distance at 2,500 km/s | Fastest constant radial rate with zero other errors |
|---|---:|---:|---:|---:|
| 10 and 5 s | 15 s | 22,500 km | 37,500 km | 2,319 km/s |
| 5 and 2.5 s | 7.5 s | 11,250 km | 18,750 km | 4,638 km/s |

The limit is 34,785 km. At 1,500 km/s the original schedule leaves only 6,143 km per end if split evenly, roughly one coarse radial cell at 1.5 solar radii. A 2,500 km/s example exceeds the gate before any mesh error. These examples refer to **radial front motion**, independently of the signal speed used for timestep costing.

**Fix.** Use internal accepted-step diagnostics to localize both bracket endpoints in every variant and retain the slower archive cadence as an independent variation. Alternatively score at 5 and 2.5 s with both phases during formation. Set a tracking cadence from the pre-run reference speed and reserve room for location errors. Freeze it before DP4 output. Preserve 20 s persistence and all support rules. Include this exact translated-front example in V9d and vary the crossing phase. Never select the best phase or intersect the brackets to recover a pass.

**Check the positive case before committing to it.** A radial DR2 shell is a useful control only if the independent solution actually admits the fast branch. Combining the [parallel criterion](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L420) with $X=4u_1^2/(u_1^2+3a^2)$ gives the strict speed condition for a parallel gas jump,

$$
V_s>v_r+\sqrt{\max(a^2,4v_A^2-3a^2)}.
$$

For the anchored AM1 example, the local thresholds are about 1,369, 1,758, 2,275 and 2,433 km/s at 1.5, 2, 3 and 5 solar radii. A constant 1,500 km/s front would change classification with radius. This local screen assumes an undisturbed upstream state. The driver determines the actual trajectory. Archive a positive reference with resolved ordering margins, angular support and an actual measured pre-onset track. Where the previous height is unavailable, return a censored or unresolved height as specified. If the patch later loses eligibility, record the break. Do not fit through it.

## 6. Fix the sign, cancellation and zero-exchange cases in V5d

**Before DP6.** [Split energy equation and residual](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L496) · [V5b–d](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L668) · [Response on R7](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md#L224)

The displayed continuum energy equation is correct. The new test describes a *difference* between the cross-term change and the divergence. For a stationary curl-free background, Faraday's law gives $\partial_t(\mathbf B_0\cdot\mathbf B_1)=-\nabla\cdot(\mathcal E\times\mathbf B_0)$. With outward flux positive, the residual must be the **sum** of the change and the outward transfer.

Define $C_i$ as the cell integral of $\mathbf B_0\cdot\mathbf B_1/\mu_0$ and $H_i^n$ as the net outward cross-term transfer in joules over that same step using the actual accepted RK weights. Score

$$
r_i^n=C_i^{n+1}-C_i^n+H_i^n,\qquad
\eta=\frac{\sum_{n,i}|r_i^n|}{\sum_{n,i}|H_i^n|}.
$$

Retain the signed global residual as a second diagnostic. Two cells with transfers $(1,-1)$ and changes $(-1,1)$ give zero signed global residual for either sign convention. The local ratio is zero with the correct sign and **2** with the wrong sign. A signed sum over a full wave period can similarly hide a defect.

The denominator also vanishes for a pure linear shear Alfvén wave on a uniform field because its magnetic perturbation is transverse. Use a separately specified absolute zero-exchange check there. Score the relative limit and order on a demonstrably nonzero exchange, for example a compressive perpendicular fast wave. Define a minimum reference exchange, the cell and face quadrature, and a fault that reverses a shared transfer. The test must detect the fault even if the total still balances.

## Decisions and revisions to carry forward

- **DA-01–05 and DA-07.** Retain the controlled, whole-meridian study and the manufactured quiet wind. Apply findings 3–4 to the driver and boundary tests. Keep the strong-field study separate.
- **DA-06, DA-11 and DA-12.** Retain independent release of the audited offline record, synthetic-ray scope and the exclusions. An offline format test can precede physics qualification. Mark the support of the actual content separately.
- **DA-08 and DA-10.** Recommend the proposed DP1a after the existing decisions. Include a small generic shared-flux check in DP1a if the Stage B tagged cap uses subtraction. V2e would otherwise test it for the first time after Stage B. DP2 can use fixed slab or prescribed exterior boundaries for N4/N5. State this explicitly because [N4](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L524) currently names N9, which arrives in DP3. Repeat boundary-adjacent correction tests with N9 then.
- **DA-09.** Amend the oracle table to classify the mandatory V4c checks and the oblique and smooth V5c comparisons. In V4d specify the independent *mixed* stencil. The oracle should replace only flagged faces, rebuild shared edge voltages, retain unaffected second-order contributions and apply the same RK weights. A globally first-order state is generally different. Keep V10 diagnostic.
- **DA-13.** Retain the widths, 20 s persistence and coverage rules. Resolve the sampling effect with V9d before scoring V12. Freeze the actual driver shape and amplitude before the DP4a timing pilot if it uses the same physical inputs as DP4b.

The [87–120 serial hours](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md#L721) remain a four-run estimate. The response reuses the earlier timing inputs. Its output sizes count a specified number of uncompressed values. Measure the actual files, including any staggered fields needed to reconstruct a conservative state, before costing the complete matrix. The front record and a restart checkpoint serve different purposes.

## Evidence and reproduction

I checked the five entries in the response manifest and reproduced its output byte for byte. I independently evaluated the boundary rank, quiet fluxes at shifted bases, reference inequalities, onset schedules, parallel branch thresholds and the cross-term cancellation example. These are algebraic and quadrature checks. I did not run the meridian solver or use observational data. The response's example is a one-dimensional transport calculation. The proposed two-dimensional fixes remain untested.

| Inspected item | SHA-256 |
|---|---|
| Design A proposal, draft 3.0 | `042a0398ddc19bf48f2a73af1eac1526d8c8b4c9b03edfd98d70514ce853d064` |
| Response to review 2 | `166519ea950522ef734c1ce8f657e261dd83ccf2c4f630c4cb9d80a5245340cd` |
| Previous review | `34e8714eb59b1edf3b8689164052a2a91d6d9ea5d20af22a13e440733c8e6cd4` |
| Inspected meridian solver | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |

The working tree was based on `1dfd438956573b8a6c1a6e4e0f576d3069299258`. The reviewed MHD files were untracked. Use the hashes and packaged snapshots to identify them. The [independent calculation](../../test_output/axisymmetric_mhd/design-a-review-v3-20261219/review_v3_checks.py) and [numerical results](../../test_output/axisymmetric_mhd/design-a-review-v3-20261219/review_v3_checks.out) use Python 3.8.10 with NumPy 1.17.4 under isolated mode. The original response manifest includes absolute paths. The review package supplies a separate relative-path manifest.

Run from the AMPS root or the extracted review package.

```bash
set -eu
base=test_output/axisymmetric_mhd
response=$base/design-a-review-v2-response-20261219
review=$base/design-a-review-v3-20261219
out=$(mktemp -d)
/usr/bin/python3 -I -B "$response/independent_checks_v2.py" > "$out/response.out"
/usr/bin/python3 -I -B "$review/review_v3_checks.py" > "$out/review.out"
cmp "$out/response.out" "$response/independent_checks_v2.out"
cmp "$out/review.out" "$review/review_v3_checks.out"
```
