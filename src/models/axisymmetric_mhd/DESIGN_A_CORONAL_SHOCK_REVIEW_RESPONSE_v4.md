# Response to the fourth technical review of design A (draft 4.0)

**19 December 2026 · Implementer's response · Revised text: draft 5.0**

| Document | SHA-256 |
|---|---|
| Review: `DESIGN_A_CORONAL_SHOCK_REVIEW_v4.md` | `2d921a12c992e0c7b6a2899711686801181c35b6ad699698f0a7e840958b9a8a` |
| Reviewed text, draft 4.0, unchanged: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md` | `967a9a5ed8c3926448705089848fd076517ed3684b5be0c9453a701bbd1f1f33` |
| Third response, unchanged: `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md` | `5087374833b211668cbbcca361873705e208c3f78d06068d2ef00ade2b3f1ba6` |
| Revised text, draft 5.0: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5.md` | listed in `test_output/axisymmetric_mhd/design-a-review-v4-response-20261219/SHA256SUMS` |
| Parent proposal v3, draft 3.1, unchanged | `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b` |
| Meridian solver, unchanged: `src/meridian_solver.cpp` | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |

## Summary

**All six findings are accepted, with the two editorial fixes and the worksheet recommendations.** Draft 5.0 makes the changes (table below). Nothing is implemented, and no solver was run.

**On finding 3, draft 5.0 goes further than the review's minimum, and I ask the reviewer to judge that.**
- The review asks for the two magnetic targets in the six-mode neighbourhood, a test of every permitted target set elsewhere, and a compatible law at transitions. It offers two ways to get that law. One is to "derive the boundary trace from a stated reservoir Riemann problem".
- I took that way for the whole base: one law, with no list of targets (§3 below).
- My reason is a result the review did not state: no frozen list works for both orderings of a and v_A. The set that is sound for a > v_A is nearly singular for v_A > a, and the reverse.
- The law has a cost. It changes how the base answers compressive waves: it absorbs them, where draft 4.0's fixed pressure reflected them.
- If the reviewer or the owner rejects it, the fallback is the review's own minimum. §3 says what that would require.

**Every numerical claim of the review was re-derived without the reviewer's script.** I read `review_v4_checks.py` for its claims. I did not run or import it.
- My script `independent_checks_v4.py` uses numpy only, and methods that differ from the reviewer's:
  - the energy example in integer tenths, and a 40-cell column with time-varying fluxes for the two energy forms and the two ledgers;
  - the boundary in variables that make the flux matrix symmetric, with its orthonormal eigenvectors, where the reviewer used an analytic left eigenvector and a null space;
  - the reference budgets by a brute-force search over signs and reference errors;
  - the angular fixture by scanning the actual cell centres;
  - the induction identity with random edge voltages on a two-dimensional slab, and on a spherical shell.
- Every value the review tabulates agrees to the digits shown.
- The code claims were checked by reading the cited lines: `Recover` in `src/meridian_solver.cpp` (line 355, no potential term), the raw tag donor rule (line 568), the boundary sums (lines 894–905), the booking of the accepted step (lines 1200–1203) and the discrete curl (line 833).
- The parent's text was checked at §4 (line 194), §5 (line 211), §11 (lines 439–443) and Appendix A2 items 3 and 5.

**Twelve errors of mine, found by the review:**
1. Draft 4.0 N11 applied the gravitational work as a source and did not say which energy is stored. With the parent's combined energy, that counts gravity twice.
2. N11 said that the equilibrium ledger term is zero and that a nonzero value is an error. That dropped the parent's separate correction term and the measurement of its decay (A2 item 5).
3. §7 asked for the audit to be "compared face by face with the production boundary term". That term is one net number per quantity and stage. There was nothing to compare face by face.
4. N11 stated the identity B_eff = B_raw − B_q + B_ref without excluding tags, for which it is false.
5. The priority list of targets amplifies a small disturbance without bound as the tilt vanishes. My third-response check counted ranks at selected states and did not solve a perturbed boundary.
6. I claimed that the flux is continuous through a transition because the crossing mode's own contribution vanishes. The list solved the other amplitudes again, so the claim was false for it.
7. The rank test could accept a reversed state in which the conducting conditions have no solution. The setup check asked only that the reservoir's tangential velocity be parallel to its field.
8. §7 said that ε_ref ≤ 0.1 d_min decides the order of a true second-order pair. The condition is ε_ref ≤ 0.0578 d_min.
9. V3b called a refinement estimate an "error bound". My third-response script mapped every magnitude that did not pass to FAIL.
10. §4.8 fixed the qualifying angular width but not how a width is measured.
11. V5d scored a compressive wave on a slab, where the residual vanishes identically. Its fault control, scored in a sum, would not have been detected.
12. The change table cited a row V2g that did not exist (V3b was meant), and "before any 2-D output" was not stated by phase.

**Seven points beyond the review.** Each is a design choice that the reviewer or the owner can reject.
1. **One base law replaces the list of targets** (§3). It changes the base's compressive response.
2. **A zero-speed band makes the face state continuous, not only the flux.** With a sharp split the state still jumps at a transition while the flux does not.
3. **DR1's reservoir must carry the parent's velocity law.** A reservoir at rest cannot drive the face beyond three quarters of its sound speed, 158 km/s.
4. **Unresolved is recorded as SKIP with a reason.** The review asked for a reason under the existing vocabulary and left the status word open.
5. **A bracketed width has a cost.** Without interpolation, an onset on the 512-cell mesh fits within 60 s only if the patch grows faster than 0.012°/s. Draft 5.0 lists this as risk 13.
6. **On the shell the identity depends on one choice.** With the cell's own mean of r⁻² as the face moment, the cross-term residual is an identity. With a trapezoid or midpoint moment it is a second-order error.
7. **The shifted mesh cannot shift the phase near the axis.** With both polar faces fixed, a uniform mesh of n + k cells displaces the centres at angle θ by the fractional part of kθ/180°. That is negligible within a few degrees of the pole.

| Finding | Verdict | How I verified it | Change in draft 5.0 |
|---|---|---|---|
| 1 Energy and ledgers | Accepted | `Recover` and the parent read; one-cell arithmetic; a 40-cell column with both energy forms and both ledgers; a hydrostatic shell for the decay | §3; §5 N11 energy, two ledgers; V2b, V2g; DP1a |
| 2 Audit and tags | Accepted | Boundary sums read; the review's arrays; a 3 × 2 × 8 case in which every total agrees; an omitted face; the one-face donor example | §7 boundary audit; §5 N11 tags; V2e, V3c |
| 3 Boundary through a change of regime | Accepted; the list is replaced by one law | Both of the review's target sets solved on the incoming subspace; every subset in both orderings of a and v_A; the new law at all tilts, through every transition, in reversal and at finite amplitude | §4.4 rewritten; §4.6 DR1; V3c, V3d; risks 4 and 12 |
| 4 Estimate and guarantee | Accepted | Brute-force worst case over signs and reference errors; separation margins; biased reference levels; endpoint decisions against the logarithmic form | §7 references, criteria, sizing, status; V2c, V3b, V5b, V8a; risk 11 |
| 5 Angular support | Accepted | The fixture on the actual cell centres; bracketed widths on three meshes and two phases; a masked edge; a continuous margin | §4.8 width measurement, shifted mesh; V9d, V12b; risk 13 |
| 6 Induction identities | Accepted | Random voltages on a 2-D slab; one reversed face transfer in a sum and locally; three face moments on a shell | §5 N3 audit; V5d |
| Editorial | Accepted | Rows read | V2g is now a real row; V12a and §4.8 state the phase |

## 1. One stored energy, and two ledgers

**The review is right on both points.**
- **The stored energy.** `Recover` computes the internal energy as the stored energy less kinetic and magnetic energy, with no potential term. Stage A has no gravity, so that is consistent. The parent stores the combined energy ℰ = E + ρΦ (§5), adds Φ_f times the numerical mass flux to the energy flux "once" (A2 item 5) and warns: "Adding gravitational work again would count it twice" (§4).
- **My error.** Draft 4.0 wrote the work W(F_eff) − W(F_ref) as a source and did not name the stored energy. Read with the parent's variable, gravity enters twice.

| Contribution in the review's one-cell example | Increment |
|---|---:|
| W(F_eff) − W(F_ref) | −3.7 J |
| Φ_i ΔM_i | −0.5 J |
| Potential carried by the faces | −4.2 J |
| Face potential flux and the work source together | −7.9 J |

**The same in a column.** Forty cells, 400 two-stage steps, prescribed time-varying fluxes and a quiet numerical flux that differs from the reference flux:
- the fluid energy recovered from the combined form equals the work form to 2.5 × 10⁻¹⁵;
- with both applied, it differs by 5.1 × 10⁻⁵.

**What draft 5.0 specifies.**
- **The parent's combined energy is authoritative** for stage B and design A. The potential enters once, through the face flux F_E − F_E,q + Φ_f (F_num − F_num,q) in a subtracted run and F_E + Φ_f F_num in an unsubtracted one. F_E excludes potential energy.
- **The work is a check, not an update.** The recovered fluid energy must change by −Σ_f (F_E − F_E,q) + W(F_eff) − W(F_ref) within a rounding bound.
- **One potential moment.** Φ_i is the exact volume mean of −GM☉/r and Φ_f the exact area mean. The same numbers serve initialization, recovery, the flux and restart; the audit recomputes them from the closed forms.
- **The convention is recorded** in the archive schema and in the restart identity.
- **Fault control.** The work applied in addition to the potential flux must be detected (the parent's duplicate-gravity control).

**Two ledgers.** The parent asks for the correction "as its own ledger term" and for its decay under refinement. Draft 4.0's zero equilibrium term lost both.
- **Effective ledger:** what was applied, with a zero equilibrium term.
- **Raw ledger:** the unsubtracted boundary and source terms, plus the signed difference between the applied update and the unsubtracted operator, with the same stencil and sources.
- **They must agree.** In the column both close to about 5 × 10⁻¹⁷ of D. The raw correction term is 7.6 × 10⁻⁴ of D; without it the raw ledger is open by that amount.
- **Decay is measured on the net operator.** The review's point that a physical quiet face flux need not vanish is confirmed in a hydrostatic shell with second-order faces:

| Cells | Net operator of the exact state, relative to the gravity term | Order | Mean face momentum flux |
|---:|---:|---:|---:|
| 64 | 7.4 × 10⁻⁴ | | 1.3472 |
| 256 | 4.8 × 10⁻⁵ | 1.99 | 1.3525 |
| 1024 | 3.0 × 10⁻⁶ | 2.00 | 1.3540 |

- V2b now scores this decay (order ≥ 1.8). The new row V2g scores the energy identity and the agreement of the two ledgers.
- The parent's inventory closure and its independent quadrature of the smooth boundary input are kept.

## 2. An audit that has something to compare

**The review is right.** The stage A boundary term is `b[q].Add(IR[q][f0]); b[q].Add(-IR[q][f1])`, summed over the row of faces, one number per quantity and stage; `StepOnce` then combines the stages. Draft 4.0's "face by face" comparison had no face-resolved counterpart.

**Totals cannot stand in for entries.**
- The review's arrays (5, 2; 3, 4) and (6, 1; 2, 5) agree in stage totals, face totals and throughput, and differ by 4 entry by entry.
- In a case of 3 steps, 2 stages and 8 faces I added a perturbation with zero sums over stages and over faces. The step net, the stage totals, the face totals, the totals per step and stage, the totals per step and face, and the throughput all agree to rounding. Entry by entry the mismatch is 1.2% of T.

**What draft 5.0 specifies** (§7, "Independent boundary audit").
- **Two streams, entry by entry:** the transfer applied to each boundary cell, and the same transfer rebuilt upstream from the stage input by a separate boundary solve, with the faces enumerated from the mesh. An entry is one quantity, face, stage and accepted step.
- **Mismatch before cancellation:** X = Σ |applied − expected| ≤ 10⁻¹² T for each quantity.
- **The signed sum of each accepted step** is compared separately with the ledger.
- **Streaming:** provisional accumulators, added on acceptance and discarded on rejection; the largest discrepancies are kept.
- **Upstream reconstruction.** With one face omitted before both the update and the ledger, summing the same array again sees nothing. The rebuilt stream sees 9.2% of T.
- **Taps.** The audit needs its own taps in the solver. They are part of DP1a and do not change the update.
- The parent's physical quadrature (v3 §11) is kept.

**Tags.** The identity B_eff = B_raw − B_q + B_ref does not apply to tag rates that are upwinded independently.

| One face: mass rates 0.2, 1.3 and 1.0 kg/s; fractions 0.25 left, 0.75 right | Tag rate |
|---|---:|
| Effective mass rate | −0.1 kg/s |
| Required: the donor fraction of F_eff, times F_eff | −0.075 kg/s |
| Raw donor rule (the stage A line), also "raw minus quiet plus reference" | +0.05 kg/s |
| Right flux with the donor chosen by the raw sign | −0.025 kg/s |
| The same wrong donor with a uniform fraction of 0.4 | −0.04 kg/s, equal to the correct value |

- Draft 5.0 restricts the identity to mass, and to the other quantities with B_ref = 0.
- V2e gains the one-face test with a sign reversal between unequal fractions, and the wrong-donor fault. It is in DP1a even if the first cap runs without tags.

## 3. The conducting base through a change of regime

### 3.1 The review's table is reproduced

Six incoming modes, u = 250, a = 300 and v_A = 200 km/s, flow along the field. The interior normal velocity is raised by d and the reservoir is fixed. The first four columns are the review's two target sets, solved by my method. The last three are the law of draft 5.0.

| Tilt | (ρ, p, v_n, B_φ): smallest singular value | δB_θ/d | (ρ, p, B_θ, B_φ): smallest singular value | δu_face/d | New law: conditioning | δB_θ/d | δu_face/d |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30° | 0.2823 | −1.29 | 0.3002 | 1.1561 | 0.943 | −0.244 | 0.462 |
| 10° | 0.1551 | −2.77 | 0.4423 | 1.0232 | 1.049 | −0.110 | 0.490 |
| 1° | 0.01694 | −26.1 | 0.4824 | 1.00024 | 1.067 | −0.0117 | 0.4999 |
| 0.1° | 0.001696 | −260 | 0.4829 | 1.00000 | 1.067 | −0.0012 | 0.5000 |
| 0.01° | 0.0001696 | −2,604 | 0.4829 | 1.00000 | 1.067 | −0.0001 | 0.5000 |
| 0° | rank loss | — | 0.4829 | 1 | 1.067 | 0 | 0.5000 |

- The review's closed form, (s² − b_n²)/(b_t (s − u)) with s = −c_f, gives −260.437 at 0.1°, equal to the solved value.
- The opposite field polarity gives the same values for the new law.

### 3.2 No frozen list serves both orderings of a and v_A

Smallest scaled singular value of each target set on the incoming subspace, with u midway in the regime:

| Ordering | Incoming | Target set | 0.1° | 1° | 15° | 60° |
|---|---:|---|---:|---:|---:|---:|
| a > v_A (300, 200 km/s) | 6 | ρ, p, v_n, B_φ | 0.0017 | 0.017 | 0.21 | 0.20 |
| a > v_A | 6 | ρ, p, B_θ, B_φ | 0.48 | 0.48 | 0.41 | 0.14 |
| v_A > a (185, 506 km/s) | 6 | ρ, p, v_n, B_φ | 0.62 | 0.62 | 0.61 | 0.37 |
| v_A > a | 6 | ρ, p, B_θ, B_φ | 0.00012 | 0.0012 | 0.017 | 0.024 |
| a > v_A | 5 | ρ, p, v_n | — | 0.017 | 0.22 | 0.23 |
| a > v_A | 5 | ρ, p, B_θ | — | 0.52 | 0.44 | 0.16 |
| v_A > a | 5 | ρ, p, v_n | 1.00 | 1.00 | 0.93 | 0.39 |
| v_A > a | 5 | ρ, p, B_θ | 0.00014 | 0.0014 | 0.019 | 0.029 |

- The review's remedy for the six-mode neighbourhood (both magnetic targets) is correct there. For v_A > a the same set is nearly singular, and the normal velocity is the sound choice.
- A list would therefore have to switch where a = v_A, and the switch is one more transition to make compatible. This is why draft 5.0 does not choose targets.

### 3.3 The law of draft 5.0

Draft 5.0 §4.4 states it in full. In variables that make the flux matrix A symmetric:
1. **Reservoir Riemann trace.** Each characteristic takes its amplitude from the reservoir if it enters and from the interior if it leaves, x_R = x_int + Θ (x_res − x_int). Θ = θ(A) rises from 0 to 1 across a frozen zero-speed band.
2. **Conducting wall.** The two tangential-field rows of the flux must vanish, Pᵀ A x_f = 0. They are met by the smallest change of the incoming amplitudes in the energy norm, x_f = x_R − Θ A P (Pᵀ A Θ A P)⁻¹ Pᵀ A x_R.
3. **Nonlinear closure.** The law is linearized about its own face state, by iteration, until the exact v_n **B**_t − B_n **v**_t vanishes within a rounding bound.

**Why the tangential-field rows.** For an eigenmode of speed λ, the linearized tangential electric field is λ times its tangential-field amplitude. A mode whose speed passes through zero therefore drops out of the conducting conditions, as well as out of the flux, at the moment it changes side. That is what makes the law continuous. The energy norm matters because the eigenvectors are orthogonal in it.

**How it answers the review's three requirements.**

| Requirement of the review | Result (linear analysis unless stated) |
|---|---|
| Bounded response to an outgoing perturbation | Table of §3.1. Over a scan of a/v_A from 0.2 to 5, tilts to 60° and 0 < u < 2.5 c_f: at most 1.41 to interior data and 1.00 to reservoir data |
| A lower singular-value limit | Conditioning s = √λ_min(Pᵀ A Θ A P)/c_f, recorded at every face and stage; limit proposed at 0.05. It is 0.71 at the quiet base and at least 0.073 over the scan |
| Compatibility, beyond rank | The exact conducting residual at the returned face state is a separate test |
| Both polarities, tilts down to alignment | Identical for both polarities; continuous to exact alignment |
| A compatible transition law | Below |
| Checked against its own characteristic signs | The split is the one of the face state itself, by the iteration of step 3 |
| Deep reversal an expected refusal | u = −250 km/s: one incoming mode, s = 0, rank of the conducting rows 0 against 1 with the right-hand side. Refused |
| A supported shallow reversal | u = −100 km/s: three incoming modes, s = 0.236 |
| Full vector equality at setup | A reservoir with v_t = 2 (v_n/B_n) B_t has v_t × B_t = 0 but v_n B_t − B_n v_t ≠ 0. Refused |

**Transitions.** With generic, deliberately incompatible reservoir and interior data, across every slow, Alfvén and fast transition in four field configurations:

| Relative distance from the transition | 10⁻² | 10⁻⁴ | 10⁻⁶ |
|---|---:|---:|---:|
| Largest one-sided flux difference, units of c_f | 2.0 × 10⁻² | 2.0 × 10⁻⁴ | 2.0 × 10⁻⁶ |
| Largest face-state difference, sharp split | 0.93 | 0.93 | 0.93 |
| Largest face-state difference, 5% band | 0.19 | 1.9 × 10⁻³ | 1.9 × 10⁻⁵ |

- **The review's sonic example.** With draft 4.0's targets the mass-flux response is 0 below and η above, at every distance. With the new law it is 0.995 η and 1.000 η at 1%, and 0.999999 η and 1.000000 η at 10⁻⁶.
- **Known limits are kept.** The transverse reflection at the quiet base is −0.99256, equal to (M_A − 1)/(M_A + 1). With seven incoming modes the face is the reservoir.
- **Finite amplitude.** In four examples (a weak drive, a superfast reservoir, a tilted interior field, a tilted conducting reservoir) the iteration converged in 3 to 27 passes, with the exact residual at rounding level.

### 3.4 What the law changes, and what is not shown

- **The compressive response of the base changes.** Draft 4.0 fixed the base density and pressure, as AWSoM's ghost cells do; a compressive wave along the radial field was reflected with coefficient −1. Under the new law the reflected amplitude is zero.
  - Neither represents the transition region below the base.
  - A fixed pressure is exactly the rule that produces the review's jump at the sonic transition.
  - V3c now states both coefficients, and a fixed-pressure base is one of its fault controls.
- **DR1 changes with it.** The reservoir is one full state history. From the exact gas-dynamic Riemann problem, a reservoir at rest at the ambient temperature gives a face speed of 45 km/s at twice the ambient pressure, 70 km/s at three times, 144 km/s at ten times, and at most 158 km/s. It therefore carries the parent's velocity law, under which it is superfast above an envelope of 0.287 (404 km/s). Draft 4.0's simple-wave estimates (94 and 156 km/s) belonged to the fixed-pressure rule and are withdrawn.
- **Not shown.** Everything above is linear analysis or a four-case numerical example. No solver ran. The convergence of the iteration, the band width and the limits are untested until DP3. Draft 5.0 says so in risk 12, and V3d carries the tests the review asked for: both polarities, tilts to exact alignment, each transition approached from both sides with an incompatible drive, both reversals, and three fault controls.

**If the law is rejected,** the fallback is the review's minimum:
- the two magnetic targets through alignment where a > v_A, and the normal velocity where v_A > a;
- a declared switch at a = v_A;
- a matched target at each transition, which makes the target histories depend on the solution and adds state to the restart record.

I do not recommend it, for those three reasons.

## 4. A reference estimate is not a guarantee

**The review is right.** My factor 0.1155 holds for a measured pair with d_c = 4 d_f. At planning time the measured discrepancies can each be displaced by ε_ref before their intervals take ε_ref again.

| ε_ref / d | Worst lower bound on the order, over signs and reference errors | A true second-order pair |
|---:|---:|---|
| 0.1000 | 1.6630 | can be unresolved |
| 0.0578 | 1.7999 | can be unresolved |
| 0.0577 | 1.8002 | decided |
| 0.0500 | 1.8260 | decided |

- The search covers true errors of magnitude (4d, d) with either sign, and shared or separate reference errors within ±ε. Its threshold agrees with the review's closed form, 0.05776.
- The review's two examples give 1.737 and 1.663.

**What draft 5.0 specifies.**
- **Guaranteed order decisions use ε_ref ≤ 0.05 d_min:** V2c (iii), V3b (5 × 10⁻⁶ in pulse units) and V5b.
- **V8 keeps 52 km as a planning target, named as such.** Separation is decided when the measured gap exceeds 104 km, and is certain only when the true gap exceeds 209 km (a worst-case margin of +0.01 ε at a true gap of 4.01 ε, and −0.01 ε at 3.99 ε). Risk 11 no longer promises a decision.
- **Certified or estimated.** Each reference is declared as one or the other before launch. A refinement estimate is not called a bound.
  - The review's sequence (0.216, 0.204, 0.201 L) gives order 2.000 and an allowance of 0.009 L, and a candidate at 1.1 L scores 0.908 L. Any bias (I tried 0, 0.2 and 5 L) gives the same order and allowance.
  - An estimated reference therefore also needs an independent check of common bias, and its row says so in its result.
  - Estimates are permitted for V2b, V2c (iii), V3b, V5b (shell), V5c (smooth driven case), V8a, V8b and V12a.
- **Endpoint decisions.** PASS if d_c − ε_c ≥ 2^p₀ (d_f + ε_f); FAIL if d_c + ε_c < 2^p₀ max(d_f − ε_f, 0); otherwise unresolved; all operands zero is an identity or unresolved. Against the logarithmic form, 20,000 of 20,000 random cases agree.
- **The overlap fixture.** d = 0.95 L with ε = 0.1 L is unresolved; 0.80 L passes and 1.20 L fails. My third-response script mapped every magnitude that did not pass to FAIL; the new script decides three ways.
- **Status.** Unresolved is SKIP with a reason, a missing reference is SKIP, and a measured failure of an explicit resolution requirement (the V12b envelope) stays FAIL. No status word is added to `result_row.hpp`.

## 5. Measuring angular support

**The review is right.** Draft 4.0 did not choose a width estimator, and the simplest one fails.

| Patch growing at 0.005°/s; true onset 210.94 s | Counting centres | Bracket, earliest possible to first certain | Contains the truth |
|---|---:|---|---|
| 512 cells | 158.20 s | [123.05, 263.67] s | yes |
| 512 cells, centres displaced half a cell | 193.36 s | [87.89, 228.52] s | yes |
| 1024 cells | 193.36 s | [158.20, 228.52] s | yes |
| 2048 cells | 210.94 s | [175.78, 210.94] s | yes |
| 2048 cells, centres displaced half a cell | 193.36 s | [193.36, 228.52] s | yes |

- Counting centres on the coarse mesh differs between the two phases by 35.16 s, 52,734 km at 1500 km/s, as the review found.
- The bracketed estimator the review proposes never excludes the truth.

**It has a cost, which the review did not state.**
- Without interpolation a bracket is two cells divided by the growth rate wide: 140.6 s, 70.3 s and 35.2 s on the three meshes here, and 7.0 s, 3.5 s and 1.8 s for a patch growing at 0.1°/s.
- On 512 cells the bracket fits within 60 s only for growth above 0.012°/s. A slower onset is unresolved at the declared widths on that mesh, and V12b fails. Draft 5.0 lists this as risk 13 and relaxes no limit.
- With a continuous resolved margin, interpolation narrows the brackets to at most 20 s on 512 cells, 4.4 s on 1024 and 1.5 s on 2048, and they still contain the truth. My model margin is quadratic, so its three-point error estimate is exact; a real margin needs its estimate checked.

**What draft 5.0 specifies** (§4.8).
- Margins per sample; each edge bracketed between the last admissible and the adjacent resolved inadmissible sample; the earliest possible and the first certain crossing; then persistence and the outer envelope.
- Interpolation only for a continuous, resolved margin on one tracked patch, with a checked error estimate. No bridging and no combining of branches.
- **A masked edge censors.** With three masked samples beside one edge, the earliest possible onset moves from 123 s to 18 s. Only the first certain onset is established.
- **The shifted mesh keeps both polar faces.** It has n + k uniform cells, with k = 3 at 15°, 2 at 25–35° and 1 at 45–60°. Near the axis the phase cannot be shifted (k = 45 at 1°).
- V9d gains the slow and the fast patch, both phases, a masked edge and a continuous margin, with counting centres as a fault control.
- The 60 s, 0.05 R☉ and 20 s limits are unchanged.

## 6. Exact induction identities and truncation tests

**The review is right, and the identity is wider than its one-dimensional example.**
- **Slab.** On a 24 × 20 slab with a uniform oblique B₀ and random edge voltages, the largest |ΔC + H| is 3.4 × 10⁻¹⁶ of the largest transfer. The identity holds for arbitrary voltages in two dimensions, when a face's transfer is the mean of its two edge voltages.
- **One reversed face transfer.** Over N cells, rows and steps it changes the summed ratio by 1.9 × 10⁻⁶, 4.8 × 10⁻⁷ and 1.2 × 10⁻⁷ at N = 512, 1024 and 2048, the review's values. Locally the residual equals the cell's whole operand (ratio 1.0), against exactly zero elsewhere.
- **Shell, radial B₀.** Whether there is an identity depends on the face moment of B₀:

| Face moment of r⁻² | η at 64, 128, 256, 512 θ cells | Behaviour |
|---|---|---|
| The cell's own mean (compatible) | 5 × 10⁻¹⁶ to 4 × 10⁻¹⁵ | Identity; no order can be measured |
| Trapezoid of V/r² | 3.9 × 10⁻³, 9.4 × 10⁻⁴, 2.4 × 10⁻⁴, 6.0 × 10⁻⁵ | Orders 2.06, 2.00, 1.98 |
| Midpoint | 2.1 × 10⁻⁴, 5.0 × 10⁻⁵, 1.2 × 10⁻⁵, 3.1 × 10⁻⁶ | Orders 2.07, 2.00, 1.98 |

**What draft 5.0 specifies** (N3 and V5d).
- Three quantities per cell and step: the change ΔC, the transfer H rebuilt from the edge voltages, and the transfer A that the energy update applied.
- **Identity stencils:** a local rounding bound in every cell and step, no order, and H compared with a transfer calculated independently from the analytic wave.
- **Truncation stencils:** the 10⁻³ ceiling and order 1.8 are kept, on a configuration whose leading error is derived and shown to be nonzero before launch. The record states how the applied energy flux is compared with the edge voltage.
- The implementation record classifies each test stencil before any DP6 output.
- **The reversed transfer is tested in its own cell and step.**
- V5b stays a separate predecessor: identical wrong voltages on both sides cancel in any identity.

## Editorial fixes

- **V2g.** Draft 4.0's change table cited V2g where V3b was meant. Draft 5.0 has a row V2g; it is new, for the energy variable and the two ledgers.
- **"Before any 2-D output".** §4.8 and V12a now say: before the first 2-D pilot output of DP4a. Earlier stage A and DP3 output has its own gates. DP4a also freezes the positive control and the DR2 parameters.

## Worksheet

- Draft 5.0 §11 adds a column with the fourth review's recommendations. The owner column is untouched.
- My recommendations changed for:
  - DA-02 (the base law, and its compressive response);
  - DA-05 (DR1 as one reservoir state history with the parent's velocity law);
  - DA-08 and DA-10 (the combined energy, two ledgers, the audit taps, V2g and the donor test in DP1a);
  - DA-09 (certified or estimated references, 0.05 d_min, endpoint decisions, identity and truncation stencils);
  - DA-13 (bracketed angular width, the shifted mesh, the positive control frozen before the pilot).
- The review's recommendations for DA-01, DA-03, DA-04, DA-06, DA-07, DA-11 and DA-12 are to retain; mine are unchanged.

## Reproduction

- **Evidence directory.** `test_output/axisymmetric_mhd/design-a-review-v4-response-20261219/` holds `independent_checks_v4.py`, its output and `SHA256SUMS`. The manifest also covers draft 5.0, this response and the review, by paths relative to the evidence directory, so it can be checked in any checkout.
- **Versions.** Python 3.8.10 and NumPy 1.17.4, the versions the review names. Other libraries may change the last printed digits.
- **Untouched.** The earlier evidence directories, the reviewer's package directory, drafts 1.0 to 4.0, the earlier reviews and responses, the parent proposal and the solver were not changed.

```bash
cd test_output/axisymmetric_mhd/design-a-review-v4-response-20261219
sha256sum -c SHA256SUMS
/usr/bin/python3 -I -B independent_checks_v4.py | cmp - independent_checks_v4.out   # numpy only, about five seconds
```

## What remains open

- The reviewer's judgement of the base law (§3), and the owner's decision on draft 5.0 (DA-01 to DA-13).
- The approval of the stage A gates (DECISIONS item 21), which precedes everything here.
- The owner's decision whether the minimal N11 moves into stage B work (DA-10). It needs the stage B go-ahead. The review recommends keeping it in DP1a, with findings 1 and 2 in its pre-run contract; draft 5.0 states that contract.
- Nothing is committed. Committing the library is the owner's (DECISIONS item 17).
