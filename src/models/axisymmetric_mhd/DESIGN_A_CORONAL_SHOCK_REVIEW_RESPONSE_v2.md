# Response to the second technical review of design A (draft 2.0)

**19 December 2026 · Implementer's response · Revised text: draft 3.0**

| Document | SHA-256 |
|---|---|
| Review: `DESIGN_A_CORONAL_SHOCK_REVIEW_v2.md` | `34e8714eb59b1edf3b8689164052a2a91d6d9ea5d20af22a13e440733c8e6cd4` |
| Reviewed text, draft 2.0, unchanged: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md` | `ef378fbd12b91602e75d9c36f6baabcd6c5a7cc989fd73b1b44c734873973ea1` |
| Revised text, draft 3.0: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md` | listed in `test_output/axisymmetric_mhd/design-a-review-v2-response-20261219/SHA256SUMS` |
| Parent proposal v3, draft 3.1, unchanged | `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b` |
| Meridian solver, unchanged: `src/meridian_solver.cpp` | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |

## Summary

**All seven findings are accepted, and so is the recommendation for DA-13.** Draft 3.0 makes the changes, section by section (table below).

**Every numerical claim of the review was re-derived without the reviewer's script.** I read `v2_checks.py` for its claims; I did not run or import it.
- My script `independent_checks_v2.py` uses numpy only, with methods that differ from the reviewer's:
  - characteristic speeds as numerical eigenvalues of the linearized 1-D MHD matrix;
  - the conducting-base reflection from eigenvectors;
  - pressure integrals by Simpson's rule in ln r, checked by halving;
  - a 1-D toy for the tag mechanism.
- Every value the review tabulates agrees to the digits shown.
- The code claims were checked by reading the cited lines.
- The review reports that my two earlier scripts reproduced byte for byte in its replay.

**Five points beyond the review:**
1. **v3 already asks for the quiet reference.** v3 §8 requires one background run "preserving the steady profile by equilibrium subtraction" while a small pulse moves. The minimal N11 therefore implements a parent requirement and needs no change to v3. It still needs the stage B go-ahead and the owner's decision on DA-10.
2. **The restore path already does what finding 1 asks.** The stage A restore rebuilds the stored operator from the run's identity at the start time, not from the checkpoint (`MeridianSolver::Restore` and the comment above `MeridianRestart` in the header). N11 keeps that property for the quiet identity.
3. **Finding 3's mechanism is present in the current code.**
   - The tag flux is the upwind fraction times the face mass flux, and `Combine` subtracts the mass and tag rates cell by cell.
   - In a 1-D upwind toy with a nonuniform wind, a uniform fraction of 1 drifted by 2.4% after 2000 steps under cellwise subtraction. It stayed exact with the shared flux.
   - When the stored reference contains the tag, a nonuniform parcel does not move at all: the tag analogue of R2.
   - The toy is not the solver; the size of the drift in design A is unmeasured.
4. **Including the reference error in the decision changes the reference budget.** With PASS requiring d + ε_ref ≤ L, the true error is bounded by L whatever ε_ref is; a coarser reference can only make passing harder. Draft 3.0 therefore asks ε_ref ≤ 0.1 L for numerically refined references instead of the universal 10⁻³ L. For V8 at 1.5 R☉ that is about 520 km instead of 5.2 km. No limit L changes. This is a design choice the owner can reject.
5. **The DA-13 widths may be out of reach on the coarsest mesh.** On the 512-cell mesh, 0.05 R☉ is about 5 radial cells at 1.5 R☉. If coarse-mesh dissipation delays detection beyond the envelope, onset is unresolved and V12b fails, and no limit is relaxed (draft 3.0 §4.8, §10 item 10).

**Nothing was implemented.** No solver, SEP model or observation was run. The reviewer's package directory was not changed.

| Finding | Verdict | How I verified it | Change in draft 3.0 |
|---|---|---|---|
| 1 Order of work | Accepted | Draft 2.0 §9 and §7 predecessors read; v3 §8 text; `Restore` read | §9 (DP1a/b, DP4a/b, per-phase records), §3, §5 N11, V12 predecessors |
| 2 Scoring conventions | Accepted | `MeridianSolver::Ledger` read; binary64 spacing; the V8 budget recomputed | §7 conventions, oracle classes, V4c/V4d |
| 3 Tags under subtraction | Accepted | Tag flux and `Combine` read; one-cell algebra; 1-D toy | §5 N11 (shared flux), V2e; MANUAL caution and STATUS item 11 extended |
| 4 Boundary compatibility | Accepted | Eigenvalue counts; eigenvector reflection ratio | §4.4 counting, conducting rule, regime table; V3c, V3d |
| 5 Outer extension | Accepted | Pressure profiles for both ends; Q ratios; matched T(60) | §4.3 anchor, §4.4 base height, §4.5 extension; V2f, V14 |
| 6 Onset definitions, DA-13 | Accepted | Arithmetic of the widths; cells per width; step and cut counts | §4.8 rewritten; V9d, V12a–c; DA-13 |
| 7 Offline record | Accepted | Draft 2.0 §4.7 content list read | §4.7, V13a, V13b |
| Disposition of review 1 | Accepted | Rows read against the review | V4b, V4d, V5c, V5d, V8c, V8d, V9c; N4 poles; §8 |

## 1. The order of work

**Verification.** All three conflicts are in draft 2.0:
- **N11 after stage B.** DP2 owns N11 and has DP1 (stage B) as predecessor. v3 §8 requires stage B's subtracted background to keep a pulse moving, which the stage A interface cannot do.
- **Inputs after their tests.** DP2 releases V1 and V2d, which need the AM0 and AM1 files and N9; both come in DP3.
- **V12 after its predecessors' phases.** V12 named "V8, V9" as predecessors, so it included V8c (DP6) and V9b (DP7).

**Clarifications.**
- The quiet reference is a v3 requirement (summary, point 1).
- The restore path already rebuilds from the identity (summary, point 2).

**Changes.** The review's dependency table is adopted in §9.
- **DP0:** the stage A report and the owner's decisions, including the shared interface with the stage B go-ahead.
- **DP1a:** a minimal generic N11 inside stage B work, before its first use of subtraction. Its evidence, on the stage B wind:
  - the quiet equilibrium is preserved;
  - a small pulse is launched;
  - a deliberately wrong reference is rejected;
  - a restart rebuilds the reference from the quiet identity.

  Its rows are approved with the stage B gates.
- **DP1b:** the rest of stage B, with its gates unchanged, and the interface inventory.
- **DP2:** N4 and N5, with the N11 regression repeated.
- **DP3:** the inputs, N9 and the references, with V1–V3 (V2d on AM1).
- **DP4a:** N12 with its Cartesian, curved-surface and onset fixtures (V9a–d), and the timing pilot.
- **DP4b:** the drivers, V8a–b and V12a–c. V8c is no longer a predecessor.
- **Records.** Each phase freezes its own pre-run record before its first output.
- **N11** is now normative in §5, with the details that were only in the first response.

One adjustment: the 200-step timing pilot of a driven case needs initial data from a driver. DP4a uses DR2 initial data for it, unscored.

## 2. Scoring conventions

**Verification.**
- Draft 2.0 §7 set the ledger scale to "the initial domain total of each conserved quantity".
- The stage A code already does better. `MeridianSolver::Ledger` uses |current| + |initial| plus the absolute scales of the boundary, source and equilibrium accumulators, which is the review's D.
- AM0 starts with zero momentum, and a DR1 tracer starts at zero, so draft 2.0's scale would have required exact zero.
- The binary64 spacing just above 1 is 2.22 × 10⁻¹⁶, larger than the 10⁻¹⁶ budget that 10⁻³ of V4c's 10⁻¹³ would give.
- The V8 budget is 0.5% of 1.5 R☉ = 5217.75 km, and 10⁻³ of it is 5.22 km.

**Changes (§7).**
- **Ledger.** R and D as in the review, with j running over the increments actually accumulated (each stage of each step). Exact zero is required when every operand of D vanishes. The constrained-transport normalization stays separate.
- **Independent integration.** V2e and V3c integrate the realized face fluxes independently, by face and stage, with inflow and outflow apart. Controls: a tracer that starts at zero, equal and opposite transfers, and one omitted contribution.
- **Oracle classes,** with a table assigning every row:
  - exact identity;
  - analytic or high precision (ε_ref ≤ 10⁻³ L);
  - numerically refined (ε_ref ≤ 0.1 L unless stated);
  - self-convergence;
  - withheld data;
  - DIAGNOSTIC.
- **Decision rule.** PASS requires d + ε_ref ≤ L.
- **Orders.** An order is computed only from errors above 100 ε_ref. Otherwise it is reported as unresolved: its criterion is not evaluated and cannot pass. The reference may be refined; the limit stays. For exact cases, exactness is checked independently.
- **Status.** An evaluated miss is a FAIL.
- **V4 split.**
  - V4c is the natural low-β blast. Whether a correction was needed is DIAGNOSTIC.
  - V4d is the forced recovery path. It must execute and is compared with an independent first-order update in extended precision, so the 10⁻¹³ comparison has a reference well below 10⁻¹⁶.

## 3. Passive tags under subtraction

**Verification.**
- **Tag flux.** In `src/meridian_solver.cpp` the radial-face tag flux is `area * fl.mass * (fl.mass >= 0.0 ? ql[...] : qr[...])`, the upwind fraction times the face mass flux.
- **Subtraction.** `Combine` subtracts `keq.dmass` from mass and `keq.dtag` from tagged mass, cell by cell. For an untagged quiet state `keq.dtag` is zero, while `keq.dmass` is the discrete residual of the quiet state.
- **One-cell algebra.** C′ = 1.00000000999 and 0.99999999001 for ΔM_q = ±10⁻⁸, as in the review.
- **1-D toy.** 400 logarithmic cells from 1.05 to 30 R☉, the Leblanc wind as a prescribed velocity, first-order upwind, 2000 steps:

| Case | Cellwise subtraction (current rule) | Shared flux (draft 3.0) |
|---|---:|---:|
| Uniform C = 0, max \|C − C₀\| | 0 | 0 |
| Uniform C = 0.4 | 9.7 × 10⁻³ | 2.9 × 10⁻¹⁵ |
| Uniform C = 1 | 2.4 × 10⁻² | 0 |

- **A frozen reference.** With a nonuniform parcel, the shared rule moves its tag-mass centroid from 2.63 to 20.0 R☉. A reference that contains the initial tag leaves the centroid at 2.63 R☉. The global tag balance closes to about 2 × 10⁻¹⁶ in both, so a balance check alone cannot catch the frozen tracer.

**Changes.**
- **N11 (§5)** uses one effective face mass flux, F_eff = F_num − F_num,q + F_ref, where F_ref has zero discrete divergence in every cell.
  - For AM1, F_ref is Ṁ ΔΩ/4π on radial faces and zero on conical faces; for AM0 it is zero.
  - The mass update is unchanged, because F_ref has zero divergence; only the tag flux changes.
  - Tags are upwinded by the sign of F_eff and never subtracted. The same holds on boundary faces and corrected faces, and the ledger terms use the same flux.
  - A problem without F_ref cannot run tags with subtraction.
- **V2e** tests fractions 0, 0.4 and 1, a driven region, a correction, a restart and a nonuniform parcel. The fault control is one-sided subtraction.

**Outside design A.** The same mechanism would affect stage B's tagged cap if it ran with subtraction. I extended STATUS item 11 and the MANUAL caution. No code was changed: the stage A gates await approval (DECISIONS item 21).

## 4. The driven boundary and the conducting base

**Verification** (eigenvalues of the 7 × 7 primitive matrix):
- **Tilted field.** a = 185 km/s, v_A = 506 km/s at 30° give speeds of 157.3, 438.2 and 515.3 km/s. At u = 1, 300, 480 and 550 km/s there are 4, 5, 6 and 7 entering characteristics.
- **Parallel field with v_A > a:** 4, 5, 7.
- **Parallel field with a = 300 > v_A = 200:** 4, 6, 7.
- **Tangential field at rest:** 5 neutral modes.
- **Reflection at a conducting base.** At the quiet base the wind is 1.8899 km/s, v_A is 506.14 km/s and M_A = 0.003734.
  - The eigenvectors of the transverse subsystem with zero tangential electric field give w_in/w_out = −0.992560, equal to (M_A − 1)/(M_A + 1).
  - A pure outgoing wave with w_in = 0 leaves E_t/(v_A w_out) = −0.498.

**Correction acknowledged.** Draft 2.0 had three gaps:
- It counted characteristics only for a radial field with v_A > a.
- Its DR1 row projected a reservoir state on the incoming modes without the conducting constraint.
- Its "tangential voltage on the base edges" covered only E_φ, not the E_θ that drives B_φ.

**Changes (§4.4).**
- **Counting.** The general rule is 4 → 5 → 6 → 7 and back, with the merged cases.
- **Conducting base.** It is kept for AM0, AM1 and DR1. The incoming transverse amplitudes come from v_n **B**_t − B_n **v**_t = 0, and reservoir targets set only the remaining modes.
- **One face state** feeds the Riemann flux, E_φ, E_θ and the induction update.
- **Frozen failures.** Rank loss, an unresolvable change of the incoming set within a step, and incompatible reservoir data each reject the step.
- **V3c** recovers the reflection ratio with both polarities, detects a reservoir-only fault, separates incident waves from advected entropy at the sub-slow base, and checks the realized fluxes.
- **V3d** includes all ramps, a > v_A, rank loss and incompatible data.

## 5. The outer boundary moved without changing the interior

**Verification** (Simpson's rule in ln r, unchanged when the number of intervals is halved):

| Radius (R☉) | T, end at 30 R☉ = 1.5 MK | T, end at 60 R☉ = 1.5 MK | Pressure change | Q new / Q original |
|---:|---:|---:|---:|---:|
| 5 | 2.0995 | 2.0857 | −0.65% | 0.9830 |
| 10 | 1.2214 | 1.1312 | −7.39% | 0.4623 |
| 15 | 0.9169 | 0.6969 | −23.99% | 0.2608 |
| 20 | 0.9597 | 0.5582 | −41.83% | 0.2688 |

- **Anchored at 30 R☉:** T(60) = 5.2179 MK. At 60 R☉ the wind is 398.72 km/s, the sound speed 345.89 km/s and v_A 128.65 km/s, a margin of +52.8 km/s.
- **Consistency.** The anchored profile reproduces T(20) of the original file to ten digits.
- **The 5 R☉ ratio** (0.983) is mine; the review left that cell empty.

**Changes.**
- **§4.3.** AM1 pressure is anchored at a fixed physical radius R_a in the input file. Draft 2.0's tie to the outer boundary is named and the consequence quantified.
- **§4.5.** An extension appends faces at the same logarithmic ratio, keeps the anchored file, compares the quiet states before any driven run (V2f), and matches or accounts for the time sequence.
- **§4.4 and V14.** The base-height sensitivity moves the base to an existing face.
  - DR2 deposits at fixed physical coordinates above the highest base.
  - DR1 keeps per-steradian fluxes and is declared a model sensitivity, not an equivalence.

## 6. What the onset bracket times, and DA-13

**Verification.**
- 0.05 R☉ = 34 785 km.
- Travel in 60 s is 0.0431, 0.1294 and 0.2156 R☉ at 500, 1500 and 2500 km/s, and the time to cross 0.05 R☉ is 69.6, 23.2 and 13.9 s.
- 0.13 R☉ is 86.7% of the 0.15 R☉ gap.
- Three cells of the 512 mesh are 1.0547°, or 19 209 km of arc at 1.5 R☉.
- The 60 s figure is a fifth of the five-minute timing products of `BASTILLE_CORONAL_ONSET_PROPOSAL.md` (numerical release conditions, line 222).

**Additions.**
- The radial limit is the tighter one above 579.8 km/s.
- At 1.5 R☉, 0.05 R☉ is 5.4, 10.9 and 21.7 radial cells on the three meshes.
- The step at the quiet base is 1.50, 0.75 and 0.37 s, so a 5 s cut spans several steps.
- A front at 1500 km/s from 1.1 to 20 R☉ needs 877 cuts at 10 s.
- The solver lands exactly on a target time (`AdvanceTo`), so a change of cadence also changes the step sequence. Draft 3.0 counts that as part of the variation.

**Changes (§4.8).**
- **Three onset quantities:** the first resolved branch on each ray, the first persistent patch of the fixed width, and the axial limit from even fits to shrinking caps.
- **Coverage and absence rules.** No height is made up from speed times cadence.
- **Brackets per variant,** compatible for the same track and region. Both widths apply to the outer envelope.
- **Cadence and persistence.** 10 s cuts with a 5 s repeat, 20 s persistence and a half-cadence test.
- **Controls.** V12a is the positive control: a θ-independent DR2 shell checked against the 1-D code's onset with the same admission. V9d holds the synthetic onset fixtures. Contact quantities are not applicable to DR2.

**DA-13.** I adopt the reviewer's budgets: at most 60 s and 0.05 R☉ for the outer envelope. They are labelled as proposed engineering budgets, not results of observation. The feasibility risk is stated (summary, point 5).

## 7. The offline record on its own

**Verification.** Draft 2.0 §4.7 listed neither a schema version nor the sample coordinates. My first response called the record "versioned", but the normative text did not say so. V13 combined a file test, an extrapolation and a connection claim.

**Changes.**
- **§4.7** adds the schema version, the actual cut time, the angular or parametric coordinate, the surface position, lineage, handedness, coverage masks and reasons for absence.
- **V13a** tests the writer with an independent reader: a rotated triad, refusal of bad triads, metadata and units, and preservation of a missing patch.
- **V13b** runs only on eligible tracks, with the fit, budget and stop radius frozen, endpoint rules, withheld-cut invariance and synthetic-ray connection. No Earth connection is claimed.
- **Release.** The record is releasable without a successful continuation.

## Disposition of review 1

| Issue | Change in draft 3.0 |
|---|---|
| R1 | V9c is renamed "classification controls". The 20 R☉ state is a positive control, and rejecting it fails the row |
| R2 | N11 moved forward (finding 1); tags under subtraction (finding 3) |
| R3 | Finding 4 |
| R4 | Matched extension (finding 5); the input files are planned deliverables of DP3 |
| R5 | V13 split (finding 7) |
| R6 | V4b scores density in density units and transverse velocity in velocity units; draft 1.0's velocity check is restored. N4 states the pole parities. V4d forces a correction at the second stage on a face sharing an edge with an uncorrected face |
| R7 | V5d bounds the discrete cross-term residual before DP6. In V5c, equality of the uniform-field representations is an exact identity with a rounding bound, and the smooth driven case has its own amplitude and reference |
| R8 | V8c tolerances for total-field coefficients, traction and net force are frozen in the DR3 record before output. The launch is a separate row, V8d |
| R9 | §8 states the four-run figure (87–120 serial hours). The cost script's direction-independent radial bound is about 3% pessimistic at the base: 541 against 508 km/s, so the denominator is 1080 against 1047. Output estimates are added: 0.3–0.7 GiB of front cuts and 11–44 GiB of full cuts per run |

## Worksheet

- Draft 3.0 §11 adds a column with the second review's recommendations beside the first's. The owner column is untouched.
- My recommendations changed for:
  - DA-02 (V14);
  - DA-04 (anchor);
  - DA-06 and DA-11 (the record releasable on its own);
  - DA-07 (V2f);
  - DA-08 (N11 first);
  - DA-09 (rows revised);
  - DA-10 (only the shared prerequisite moves into stage B work);
  - DA-13 (the reviewer's budgets).

## Reproduction

- **Evidence directory.** `test_output/axisymmetric_mhd/design-a-review-v2-response-20261219/` holds `independent_checks_v2.py`, its output and `SHA256SUMS`. The manifest also covers draft 3.0, this response and the review by absolute path.
- **Untouched.** The earlier evidence directories and the reviewer's package directory were not changed.

```bash
cd test_output/axisymmetric_mhd/design-a-review-v2-response-20261219
sha256sum -c SHA256SUMS
/usr/bin/python3 -I -B independent_checks_v2.py | cmp - independent_checks_v2.out   # numpy only, a few seconds
```

## What remains open

- The owner's decision on draft 3.0 (DA-01 to DA-13), after any further review.
- The approval of the stage A gates (DECISIONS item 21), which precedes everything here.
- The owner's decision whether the minimal N11 moves into stage B work (DA-10). It needs the stage B go-ahead.
- Nothing is committed. Committing the library is the owner's (DECISIONS item 17).
