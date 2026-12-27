# Response to the third technical review of design A (draft 3.0)

**19 December 2026 · Implementer's response · Revised text: draft 4.0**

| Document | SHA-256 |
|---|---|
| Review: `DESIGN_A_CORONAL_SHOCK_REVIEW_v3.md` | `c9ed951da427c4bac3755006b3fd6622136cafc288b5bea24c23c74485270a85` |
| Reviewed text, draft 3.0, unchanged: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md` | `042a0398ddc19bf48f2a73af1eac1526d8c8b4c9b03edfd98d70514ce853d064` |
| Second response, unchanged: `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md` | `166519ea950522ef734c1ce8f657e261dd83ccf2c4f630c4cb9d80a5245340cd` |
| Revised text, draft 4.0: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md` | listed in `test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/SHA256SUMS` |
| Parent proposal v3, draft 3.1, unchanged | `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b` |
| Meridian solver, unchanged: `src/meridian_solver.cpp` | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |

## Summary

**All six findings are accepted, and so are the decisions the review carries forward.** Draft 4.0 makes the changes, section by section (table below).

**Every numerical claim of the review was re-derived without the reviewer's script.** I read `review_v3_checks.py` for its claims; I did not run or import it.
- My script `independent_checks_v3.py` uses numpy only, with methods that differ from the reviewer's:
  - the boundary rank on the incoming subspace from numerical eigenvectors of the 7 × 7 primitive matrix, and a priority rule for the targets checked in every radial regime and in tilted fields;
  - pressures by Simpson's rule in ln r from the fixed anchor;
  - the parallel fast-branch threshold by bisection on the jump conditions, compared with the closed form;
  - the double subtraction and the stencil mismatch in a 1-D second-order toy, in addition to the one-cell arithmetic;
  - order decisions with conservative lower and upper bounds.
- Every value the review tabulates agrees to the digits shown.
- The code claims were checked by reading the cited lines: the boundary sums in `src/meridian_solver.cpp` (lines 894–905), the booking of the accepted step (lines 1199–1203) and `CompensatedSum` in `include/amps_mhd/state.hpp`.

**Seven errors of mine, found by the review:**
1. Draft 3.0 §7 said that the ledger sums its scale over every stage, and that the stage A ledger already does this. It aggregates by accepted step.
2. Draft 3.0 N11 said that the mass update is "unchanged from cellwise subtraction", but did not say that the cellwise subtraction must go. Kept beside the stage A `Combine`, the quiet rate would be removed twice. The ledger booking was also undefined.
3. My second response (point 4) set ε_ref ≤ 0.1 L, about 520 km for V8. That is enough for a magnitude, but not for my own order rule.
4. The DR1 row of the regime table named the normal velocity on the a > v_A branch, which loses rank.
5. V14 fixed three flux histories at a sub-slow base, which has two free inputs.
6. The 10 s and 5 s cadence, which I adopted from the second review, can reject an exactly located onset.
7. V5d wrote the cross-term residual as a difference instead of a sum, and had no case without exchange.

**Six points beyond the review:**
1. **The quiet counterpart must use the live face's stencil, for every quantity.** The review raised this for N5 and mass. It applies equally to stage A's runtime HLL fallback and to N4, and to momentum, energy and the edge voltages. In my toy, one forced first-order face moved the quiet state by 1.9 × 10⁻² in 500 steps with a stored second-order counterpart, and by 4 × 10⁻¹⁵ with the matched one.
2. **Gravity in summation-by-parts form makes the energy identity exact.** With the work W_i(F) = −Σ_f F_f (Φ_f − Φ_i) applied as W(F_eff) − W(F_ref), the fluid-plus-potential energy changes only through the face fluxes F_E − F_E,q + Φ_f (F_num − F_num,q). W(F_ref) is a stored constant.
3. **Orders are decided by two-sided bounds.** The review's lower bound is paired with an upper bound, p_hi = log₂[(d_c + ε_c)/(d_f − ε_f)]. A genuinely first-order result can then fail even with a coarse reference: the review's fixture (1.6, 0.8, 0.4 L with ε_ref = 0.1 L) has bounds [0.485, 1.585], so an order criterion of 1.8 fails, where the 100-times rule left it unresolved. Magnitudes get the same three outcomes. This is a design choice the owner can reject.
4. **A sub-slow DR1 cannot prescribe its velocity at all.** Finding 4 also changes DR1 itself: it becomes a reservoir-state history, and the face speed and mass flux are outcomes. A simple-wave planning estimate gives 94 km/s for a reservoir pressure twice the ambient and 156 km/s for three times.
5. **Step localization meets the widths with a large margin.** In the cost model, an accepted step near 1.5 R☉ is 0.31–0.52 s at 512 θ cells, so two variants of an exact calculation differ by at most 1.03 s: 2,581 km at 2500 km/s, against 34,785 km.
6. **In a tilted field the priority rule picks B_φ as the sixth target.** For a field tilted in the meridional plane with six incoming modes, the rule takes density, pressure, normal velocity and B_φ, with full rank.

**Nothing was implemented.** No solver, SEP model or observation was run. The reviewer's package directory was not changed.

| Finding | Verdict | How I verified it | Change in draft 4.0 |
|---|---|---|---|
| 1 Mass correction and ledger unit | Accepted | Ledger booking and `CompensatedSum` read; one-cell arithmetic; 1-D toy with doubled and mismatched corrections | §3; §5 N11 rewritten; §7 production ledger, throughput audit, denominators; V2e; DP1a |
| 2 Reference sizing | Accepted | Ceilings recomputed; the order-2 requirement derived; the fixture decided by bounds | §7 reference errors, magnitude and order rules, sizing; V2b, V2c, V3b, V5b, V8a; §10 item 11 |
| 3 Rank for a > v_A | Accepted | Incoming subspace from eigenvectors; ranks of both constraint sets; priority rule in all regimes | §4.4 rule, failure behaviour, transitions, DR1 row; V3d |
| 4 V14 overprescribed | Accepted | Quiet fluxes per unit mass flux at both bases | §4.4 base height; §4.6 DR1; V14 |
| 5 Sampling | Accepted | Envelopes over all phases; speed ceilings; steps from the cost model; thresholds by bisection | §4.8 cadence, controls, threshold; V9d, V12a, V12b; DP4a |
| 6 V5d | Accepted | Sign example; zero exchange of the shear Alfvén wave | §5 N3 audit; V5d |
| Carried decisions | Accepted | Rows read against the review | V4c and V5c classes; V4d mixed stencil; N4 boundaries in DP2; driver frozen before the pilot; §8 checkpoint; V13a format checks |

## 1. One mass correction, and the ledger's accumulation unit

**Verification.**
- **Accumulation unit.** In `StepOnce`, the weighted boundary and source rates of the two stages are added once per accepted step, `acc_boundary[q].Add(0.5 * dt * (k0.boundary[q] + k1.boundary[q]))`, and `CompensatedSum::Add` adds |x| of that one argument to the scale. Stage contributions of +1 and −1 therefore add 0 to the scale, not 2. The review is right, and my statement in draft 3.0 was wrong.
- **Double subtraction.** Raw face fluxes 5 and 4.8 (net 0.2), quiet 3.1 and 3.0 (net 0.1), reference 3 and 3: the effective net is 0.1, and subtracting the quiet net again gives 0.
- **1-D toy** (400 log-spaced cells over 1.05–30 R☉, minmod-limited upwind, SSP-RK2 as in the solver, 500 steps, quiet state from the planning wind). Maximum |ρ/ρ_q − 1|:

| Rule | Drift |
|---|---:|
| One face-level correction, default stencil everywhere | 4.4 × 10⁻¹⁵ |
| Mass correction applied twice | 8.4 × 10⁻³ |
| One forced first-order face, stored second-order counterpart | 1.9 × 10⁻² |
| One forced first-order face, counterpart recomputed with its stencil | 4.4 × 10⁻¹⁵ |

- The first version of the toy used forward Euler, which is unstable with linear reconstruction. The archived script uses SSP-RK2. The toy is not the solver.

**Changes (§5 N11, §7).**
- **One subtraction, at the faces.** Every rate is formed from face and edge differences, live minus quiet counterpart, plus F_ref for mass and tags. This replaces the cellwise subtraction of `Combine`; the two are never added together.
- **Mass and tags** are updated from F_eff only. Tags use the sign of F_eff on every face, including faces changed by the HLL fallback, N4 or N5.
- **Momentum, energy and field** use F_num − F_num,q and ℰ − ℰ_q, with stored source terms S(U_q). The prescribed Q(r) cancels exactly.
- **Gravity** uses the summation-by-parts work above, so the fluid-plus-potential identity is exact and is tested in V2e.
- **Quiet counterparts** are recomputed with the live face's stencil wherever it differs from the default.
- **Ledger booking.**
  - The boundary term uses the effective boundary fluxes, and the source term the applied differences.
  - The equilibrium term is zero for every quantity, and a nonzero value is an error.
  - Raw and quiet boundary fluxes are kept as diagnostics, with B_eff = B_raw − B_q + B_ref checked.
- **The production ledger keeps the accepted-step convention**, and draft 4.0 says so with the code reference.
- **A separate throughput audit**, written independently of the ledger code, integrates every boundary face at every stage with the stage weights, keeping inflow and outflow apart.
  - It is compared face by face with the production boundary term.
  - Its unsigned throughput T is the scale for face-history rows; ledger closure uses D. Each row names its denominator.
  - Both are checked after a forced rejection and after a restart.
- **V2e** adds the doubled correction, the stored counterpart at a first-order face, a face where F_eff reverses sign and the energy identity. **DP1a** includes the small shared-flux check if stage B's tagged cap uses subtraction.

**Clarification of the drift example.** Draft 3.0 §5 quoted a 2.4% drift. That toy took an untagged, exactly steady quiet state as its reference. The stage A `subtract_equilibrium` instead stores the operator of the supplied initial state, so with a disturbed initial state it would also hold the perturbation fixed. Draft 4.0 says that the toy shows the mechanism only and cannot predict the drift in design A.

## 2. Reference sizing

**Verification.**
- For V8 at 1.5 R☉, L = 5217.75 km. Then 0.1 L = 521.775 km, L/101 = 51.66 km, L/(1 + 100 · 2^1.8) = 14.94 km and L/401 = 13.01 km.
- For a true second-order pair with equal reference errors, showing p_lo ≥ 1.8 requires ε_ref ≤ 0.1155 d_f.

| Discrepancies (L) | ε_ref (L) | Magnitude at the middle level | Order bounds of the fine pair | Order 1.8 |
|---|---:|---|---|---|
| 1.6, 0.8, 0.4 (the review's fixture) | 0.1 | PASS | [0.485, 1.585] | FAIL |
| 1.6, 0.4, 0.1 | 0.1 | PASS | [0.585, ∞) | unresolved |
| 1.6, 0.4, 0.1 | 0.01 | PASS | [1.826, 2.188] | PASS |

**Changes (§7).**
- **Reference errors are bounds.** ε_ref bounds the error in the row's own norm and units, established before launch by a declared procedure: an analytic remainder, an interval computation or an a posteriori bound.
  - A difference between refinements, or the change on halving a quadrature tolerance, is an estimate.
  - An estimate serves only with a declared safety factor: proposed, 3 times the difference of the two finest reference levels, after the reference's own order has been shown on three levels. It is labelled as an estimate.
- **Magnitudes.** PASS if d + ε_ref ≤ L, FAIL if d − ε_ref > L, otherwise unresolved. A magnitude-only criterion needs ε_ref ≤ 0.1 L.
- **Orders.** Decided by p_lo and p_hi: PASS if p_lo ≥ p₀, FAIL if p_hi < p₀, otherwise unresolved. This replaces the 100-times rule.
- **Sizing.** Each order or convergence row states the smallest fine-level discrepancy d_min it must decide, and the reference is built to ε_ref ≤ 0.1 d_min. The default d_min = 0.1 L gives ε_ref ≤ 10⁻² L: about 52 km for V8.
  - A more accurate candidate may leave its order unresolved. The reference is then refined; the limit is not changed.
- **"Converging"** means separated intervals, d_f + ε_f < d_c − ε_c (V8a, V8b, V2c).
- **Rows.**
  - V2c is split into each run's self-convergence, the difference between the two runs (ε = 0, since both are candidates) and the comparison with the 1-D code.
  - V3b and V5b state d_min.
  - V2b's tolerance halving is labelled an estimate with the safety factor.
- **Risk.** §10 item 11 now says that the V8 reference must reach about 52 km.

## 3. The conducting base on the a > v_A branch

**Verification.**
- At u = 250, a = 300, v_A = 200 km/s with a radial field, six modes enter.
  - On the incoming subspace, the conducting conditions with density, pressure and normal velocity have rank 4.
  - With density, pressure and both tangential field components they have rank 6.
- A priority rule (density, pressure, normal velocity, B_t1, B_t2; a target is kept only if it raises the rank), applied after both conducting conditions, gives:

| Field | u (km/s) | Incoming | Targets | Rank |
|---|---:|---:|---|---|
| Radial, v_A > a | 1 | 4 | ρ, p | 4/4 |
| Radial, v_A > a | 300 | 5 | ρ, p, v_n | 5/5 |
| Radial, v_A > a | 550 | 7 | ρ, p, v_n, B_t1, B_t2 | 7/7 |
| Radial, a > v_A | 250 | 6 | ρ, p, B_t1, B_t2 | 6/6 |
| Radial, a > v_A | 350 | 7 | ρ, p, v_n, B_t1, B_t2 | 7/7 |
| Tilted 30°, v_A > a | 480 | 6 | ρ, p, v_n, B_t2 (B_φ) | 6/6 |
| Tilted 60°, a > v_A | 150 | 6 | ρ, p, v_n, B_t2 (B_φ) | 6/6 |

- This reproduces the review's corrected radial table.
- The smallest singular values in the script's output are in unscaled mixed units, for the record only. The conditioning limit is set on scaled variables with the DP3 gates.

**Changes (§4.4).**
- **Priority rule.** Targets fill the incoming subspace after the conducting conditions, by the priority rule, with a scaled rank and a recorded conditioning value. All targets come from one reservoir state, so any subset is compatible.
- **Failure.** A step is rejected only for a loss of independent constraints or for missing data. A valid degeneracy is not a loss of rank. A reservoir record that violates the conducting condition is refused at setup.
- **Transitions are not halved away.** Each stage uses its own incoming set. A mode whose speed crosses zero contributes to the flux in proportion to its speed, so the boundary flux changes continuously; a change between stages is accepted and logged.
- **The DR1 row** gives the four radial branches, and says that sub-slow face speeds and fluxes are outcomes.
- **V3d** adds the six-mode case: an outgoing acoustic perturbation with independent targets for both tangential components.
  - It checks the realized face data, the outgoing invariant, both electric components and full rank.
  - A fault that replaces the magnetic targets with the normal velocity must be detected as a rank loss.

## 4. V14 at a sub-slow base

**Verification.** Quiet values per unit mass flux, from u + a²/(γu), the same minus v_A²/(2u), and u²/2 + a²/(γ − 1) − GM/r:

| Base | Wind | Plasma momentum | Total momentum | Energy with gravity |
|---|---:|---:|---:|---:|
| 1.05 R☉ | 1.890 km/s | 14,146 km/s | −53,630 km/s | −114,849 km²/s² |
| 1.10281 R☉ (16 cells higher) | 2.285 km/s | 11,187 km/s | −50,253 km/s | −109,085 km²/s² |

**Changes.**
- **§4.4.** DR1's reservoir targets are dimensionless perturbations about each base's own ambient, with the same cap, clock and tag.
  - Total and excess mass, momentum and energy are measured at the base and through a common radius.
  - A matched injection fixes one compatible quantity in advance and reports the rest as outcomes.
  - V14 stays DIAGNOSTIC, with DR2 as the primary control.
- **§4.6.** DR1 is specified as a reservoir-state history, not a prescribed velocity (point 4 above).

## 5. Sampling the onset

**Verification.**
- An exact onset at 7.3 s gives brackets [0, 10], [5, 15], [5, 10] and [2.5, 7.5] with cuts every 10 s and 5 s and their half-interval shifts.
  - The envelope is 15 s at every phase.
  - With zero error, the speed ceiling is 2,319 km/s; for 5 s and 2.5 s cuts it is 4,638 km/s.
- Steps from the cost model (§8) with the front near 1.5 R☉:

| θ cells | Accepted step | Two variants, at most | At 1500 km/s | At 2500 km/s |
|---:|---:|---:|---:|---:|
| 512 | 0.31–0.52 s | 1.03 s | 1,549 km | 2,581 km |
| 1024 | 0.16–0.26 s | 0.52 s | 774 km | 1,291 km |
| 2048 | 0.08–0.13 s | 0.26 s | 387 km | 645 km |

- **Parallel fast branch.** In the anchored AM1 ambient the threshold V_s > v_r + √max(a², 4v_A² − 3a²), from M_A1² > X with X = 4u₁²/(u₁² + 3a²), agrees with bisection on the full jump to 0.1 km/s:
  - 1,096, 1,369, 1,758, 2,275 and 2,433 km/s at 1.2, 1.5, 2, 3 and 5 R☉;
  - 1,762 km/s at 10 R☉ and 1,104 km/s at 20 R☉.
- A front at a constant 1500 km/s is fast only below 1.66 R☉ and above 12.80 R☉.

**Changes (§4.8).**
- **Step-localized brackets.** In every variant, the admission test runs after each accepted step during the formation window, on the named rays and on each candidate's support. Its per-step cost is measured in the pilot.
- **The archive cadence is an independent variation.** Cuts every 10 s and 5 s, each with a half-interval shift, form separate variants.
  - The cadence is set from the pre-run 1-D reference speed and frozen before DP4.
  - No phase is selected, and brackets are never intersected.
- **Persistence** stays 20 s.
- **V9d** adds the translated front at 1500 and 2500 km/s with varied onset phase.
- **V12a** is chosen above the fast-branch threshold with resolved margin. Its reference archives the margins, angular support and pre-onset track, with censored heights and breaks in eligibility.

## 6. V5d

**Verification.**
- With transfers (1, −1) and changes (−1, 1), the sum gives a local ratio of 0 and the difference gives 2, while both signed totals are 0.
- For a shear Alfvén wave along B₀, ℰ × B₀ = B₀²δv with δv perpendicular to k, so its divergence vanishes and so does B₀·B₁.
- A compressive fast wave across B₀ has nonzero exchange.

**Changes (§5 N3, V5d).**
- r_i^n = C_i^(n+1) − C_i^n + H_i^n, scored as η = Σ|r|/Σ|H| in a compressive perpendicular fast wave (slab and shell).
- The quadrature and a minimum exchange (10⁶ times the rounding bound) are stated.
- The signed global residual is a diagnostic. The shear Alfvén wave is an absolute check.
- A fault reverses one shared transfer.

## Decisions carried forward

- **DA-08 and DA-10.**
  - DP1a includes the small shared-flux check if stage B's tagged cap uses subtraction.
  - DP2 tests N4 and N5 on fixed slab or prescribed boundaries, and DP3 repeats the boundary-adjacent cases with N9. §5 N4 says so.
- **DA-09.**
  - The oracle table classifies the mandatory V4c checks (positivity, ledger closure, flux balance) as exact identities, and the V5c parts separately.
  - V4d's oracle is the mixed stencil: only flagged faces replaced, shared edge voltages rebuilt, unaffected second-order contributions kept, the same Runge–Kutta weights.
  - V10 stays DIAGNOSTIC.
- **DA-13.** Widths, persistence and coverage rules are kept. Sampling is resolved by V9d before V12. DR2's shape and amplitude are frozen before the DP4a pilot.
- **DA-06, DA-11 and DA-12.** V13a's format checks can run on synthetic records before physics qualification. The support of an actual record's content is marked separately.
- **Cost.**
  - The 87–120 hours remain a four-run estimate.
  - §8 now says that a restart checkpoint also holds the staggered face fields, the toroidal flux and the ledger words.
  - V11 measures a front record, a full-state cut and a checkpoint from actual files.

## Worksheet

- Draft 4.0 §11 adds a column with the third review's recommendations. The owner column is untouched.
- My recommendations changed for:
  - DA-02 (corrected reservoir rule; V14 targets);
  - DA-05 (DR1 as a reservoir history);
  - DA-08 (subtraction at the faces only; N4/N5 boundaries);
  - DA-09 (ledger, audit, references, orders, oracle classes);
  - DA-10 (shared-flux check in DP1a);
  - DA-13 (step-localized brackets; cadence frozen before DP4).

## Reproduction

- **Evidence directory.** `test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/` holds `independent_checks_v3.py`, its output and `SHA256SUMS`. The manifest also covers draft 4.0, this response and the review by absolute path.
- **Untouched.** The earlier evidence directories and the reviewer's package directory were not changed.

```bash
cd test_output/axisymmetric_mhd/design-a-review-v3-response-20261219
sha256sum -c SHA256SUMS
/usr/bin/python3 -I -B independent_checks_v3.py | cmp - independent_checks_v3.out   # numpy only, about a second
```

## What remains open

- The owner's decision on draft 4.0 (DA-01 to DA-13), after any further review.
- The approval of the stage A gates (DECISIONS item 21), which precedes everything here.
- The owner's decision whether the minimal N11 moves into stage B work (DA-10). It needs the stage B go-ahead. The review recommends it, after the stage A report and with finding 1's contract settled; draft 4.0 states that contract.
- Nothing is committed. Committing the library is the owner's (DECISIONS item 17).
