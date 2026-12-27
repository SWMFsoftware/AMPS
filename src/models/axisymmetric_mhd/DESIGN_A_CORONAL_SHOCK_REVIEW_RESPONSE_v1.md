# Response to the technical review of design A, draft 1.0

**19 December 2026 · Implementer's response · Revised text: draft 2.0**

| Document | SHA-256 |
|---|---|
| Review: `DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md` | `9c1a6071cc98704738065f42c96864aba93c0ad5c76ba7c17ca2ed07b018e357` |
| Reviewed text, draft 1.0, unchanged: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md` | `2723b4d39d2d21fdef2705b40eb6ac84d063cc161ce1ad75ee4ec4fc36e511cd` |
| Revised text, draft 2.0: `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md` | listed in `test_output/axisymmetric_mhd/design-a-review-response-20261219/SHA256SUMS` |
| Parent proposal v3, draft 3.1, unchanged | `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b` |

## Summary

**All nine findings are accepted.** Draft 2.0 makes the changes the review asks for, section by section (table below).

**Every numerical claim of the review was re-derived independently**, without the reviewer's script, before acceptance.
- The script `independent_checks.py` uses numpy only, its own Simpson quadrature in ln r (checked by halving) and its own jump algebra.
- Every value the review tabulates agrees with it to the digits shown.
- The code claims were checked by reading the cited lines.

**One clarification** (R4) changes nothing in the fix. Draft 1.0 never initialized a state with the 20 (r/R☉)⁻³ G field; it used that field only to size cost and to argue for N3. It did, however, list "active-region ambients" without defining an equilibrium, so the finding stands.

**Three additions beyond the review:**
1. **Prior physics for R1.** Intermediate shocks have been found ahead of CMEs in two-dimensional MHD simulations (Steinolfson & Hundhausen 1990), and at the nose of field-aligned flow around a conducting sphere (De Sterck & Poedts 2000). The nose of a design A eruption is such a flow. The classifier must therefore report non-fast jumps, not only "fast shock or nothing".
2. **A consequence of R2 outside design A.** The stage A interface `subtract_equilibrium` would also freeze the pulse of stage B's two-run test (v3 §8). That test was designed to catch exactly this. I recorded it as an observation in STATUS and as a caution in MANUAL §11.2. No code was changed: the stage A gates await approval (DECISIONS item 21).
3. **A new question, DA-13:** the maximum onset-bracket width. The review asks for a predeclared width but gives no value.

Nothing was implemented, and no solver, SEP model or observation was run.

| Finding | Verdict | How I verified it | Change in draft 2.0 |
|---|---|---|---|
| R1 Branch of the tracked front | Accepted | Jump algebra for the 10 and 20 R☉ parallel states; the v3 §13 admission rule read at its source | §4.8 (admission, axis, positions, onset bracket), N12, V9a–c, V12, DA-13 |
| R2 Subtraction can hold the eruption still | Accepted | `src/meridian_solver.cpp`: the initial state's operator is stored as `keq` (lines 1043–1062), and `Combine` subtracts it at every stage (lines 1095–1103) | N11; DR2 added to a separately stored quiet state; V2a–d; §3 |
| R3 Boundary data by regime | Accepted | Characteristic count for a radial field with v_A > a: 4, 5, 7 entering as u passes a and v_A. The suggested reference (Tarr et al., arXiv:2311.02281) confirmed to exist | §4.4 regime table, §4.5, N9, V3c–d |
| R4 Physical inputs | Accepted, with the clarification above | Outer margins, AM1 temperatures, the divergence of the r⁻³ proxy, the strong radial field's v_A at 30 R☉, the spiral estimate at 1.05 R☉ | §2.1, §4.3 (input files, AM1 notes, AM2), §4.5 corrected |
| R5 Hand-off representation | Accepted | `shock_front/provider.h` (geometry: sphere or fixed-width cap), `configuration.cpp` (scalar knot radii), `shock_front/README.md` (no sheath, contact or downstream volume) | §2.1, §4.7 rewritten, N10, V13 |
| R6 Shock flag and correction | Accepted | v_A/a = √(2/(γβ)) = 10.95 at β = 0.01 | N4 and N5 specified in §5; V4b in fast Mach number; V4c rollback and evaluation rules |
| R7 Split-field energy | Accepted | The energy equation derived by hand: B₀·∇×ℰ = ∇·(ℰ×B₀) + ℰ·∇×B₀, whose last term vanishes | N3 energy statement in §5; V5a–c revised |
| R8 Spheromak equilibrium | Accepted | `EEE_ModMc18.f90` lines 296–331 read | §4.6 (total fields, routine diagnostic only), V8c |
| R9 Memory and time | Accepted | The solver's arrays counted; the time step read at lines 875–877; the cost model rerun with the solver's rule | §8 rewritten, N7 optional, N8 deferred, V6, V11 |
| Order of work | Accepted | DECISIONS items 21–22 reread | §3 carry-over corrected; §9 table and release rule |

## R1. When and where a regular fast shock forms

**Verification.** For a parallel gas-dynamic jump at V_s = 1500 km/s in the 1.5 MK costing state (a = 185.46 km/s), my script gives:

| Radius | u₁ | c_f1 | M_A1² | ρ₂/ρ₁ | u₂ | \|v_An,2\| | c_f2 | u₂ > \|v_An,2\| |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 10 R☉ | 1151.6 | 721.6 | 2.55 | 3.711 | 310.3 | 374.5 | 666.6 | no |
| 20 R☉ | 1112.5 | 380.5 | 8.55 | 3.692 | 301.3 | 198.0 | 645.5 | yes |

These are identical to the review's table. The admission rule of v3 §13 already required c_f2 > u₂ > |v_An,2|. Draft 1.0 failed to invoke it for formation and relied on radial tests that, as the review shows, cannot distinguish the branch.

**On the axis.** The regularity argument is accepted: with no transverse field on the axis, an exactly axial switch-on shock cannot exist. Draft 2.0 adds the precedent for what may form instead (Steinolfson & Hundhausen 1990; De Sterck & Poedts 2000), and makes "axial product unavailable, flanks usable" an explicit outcome (§4.7 item 1, §10 item 2).

**Changes.** All six recommendations of R1 are adopted:
1. Pressure-front, material-edge and fast-shock positions are recorded separately.
2. A localized cap and a localized pulse are used, with frozen records and a patch of at least three cells.
3. Admission uses the full jumps and side fits, with resolved margins.
4. Onset is reported as a bracket, with the persistence and cadence rules.
5. Brackets must be nested under mesh, phase, step, cadence and domain changes, and propagation is scored with the v3 §16 limits.
6. Negative controls include the 10 R☉ state, which must be rejected.

The maximum bracket width is put to reviewers as DA-13. The type II heights are now described as planning proxies (§2.4), and the Gopalswamy et al. (2013) sample (32 events) is cited.

## R2. Separate the undisturbed equilibrium from the eruption

**Verification.** `MeridianSolver::Impl` evaluates the supplied initial solution and stores its operator as `keq` (`src/meridian_solver.cpp`, SHA-256 `495978b8…`, lines 1043–1062). With `subtract_equilibrium` on, `Combine` advances with a + dt(k − k_eq) at every stage (lines 1095–1103).
- An overpressure present in the initial state therefore gives a zero first derivative.
- With stationary forcing it is held fixed indefinitely.
- MANUAL §11.2 states that the mode "stores the operator of the initial state", but did not spell out this consequence.

**Changes.**
- **N11.** A quiet state separate from the initial state; K_eq is formed from the quiet state with its sources and boundaries; U₀ = U_quiet + δU in conserved variables.
- **Restart identity** includes the quiet state, driver, heating, gravity and boundary definitions.
- **Separate ledger terms** for the initial perturbation energy, later boundary work and equilibrium corrections.
- **V2 split:**
  - V2a: exact preservation, with no order computed;
  - V2b: truncation error without subtraction, at a common time;
  - V2c: the parent's two-run pulse test;
  - V2d: launch, including the fault control that stores the perturbed state as the reference.
- **V1b** is scored at one physical end time on every mesh.
- **Scoring conventions** (zero errors, the reference's own error, the ledger scale) are stated in §7.

**Outside design A.** Stage A's gates do not include equilibrium subtraction (DECISIONS item 21). Stage B will need the same separation before its two-run test. I added a STATUS observation and a MANUAL caution; the interface change itself awaits a decision.

## R3. Specify face data for each boundary regime

**Verification.** The review's count holds. For a radial field with v_A > a, the incoming characteristics at the base are:
- 4 for 0 < u < a: entropy, forward slow, and forward Alfvén and fast, which coincide;
- 5 for a < u < v_A, when the backward slow wave also enters;
- 7 for u > v_A.

Draft 1.0's base rule matched the first regime only. Its ghost-cell description did not prevent the copied field-aligned velocity from acting as a fifth imposed value. Draft 1.0 also applied the superfast outlet check to AM0, which has no outflow.

**Changes.**
- §4.4 now states the projection rule at both stages and the regime table: AM0 and the static dipole, the AM1 base, the DR1 ramp and decay, and the outer boundary. The table follows the review's.
- Degeneracies, reversal and failure behaviour are declared.
- V3c measures reflection and transmission against an independent linear analysis.
- V3d covers the transitions, reversals, the tangential field and the missing-data fault.
- V3a is kept. It verifies flux freezing only.

## R4. Freeze physical inputs independently of the cost model

**Verification** (`independent_checks.out`).

| Quantity | Review | Implementer's check |
|---|---|---|
| Wind − radial fast speed, 20 R☉ | +7.0 km/s | +7.00 km/s (387.48 − 380.49) |
| Wind − radial fast speed, 30 R☉ | — | +138.59 km/s |
| v_A(30 R☉), radial r⁻² field matching the proxy at the base | 2472 km/s | 2472.0 km/s |
| AM1 T(1.05), T(5), T(15) with T(30) = 1.5 MK | 1.943, 2.099, 0.917 MK | 1.9430, 2.0995, 0.9169 MK |
| T(30) for T(5) = 2 MK; for T(15) = 1 MK | −5.16; 1.85 MK | −5.1556; 1.8476 MK |
| Parker estimate at 1.05, 10, 20 R☉ | 47.9°, 3.27°, 5.87° | 47.92°, 3.27°, 5.87° |
| ∇·B of a radial 20 x⁻³ G field | −20 x⁻⁴ G per R☉ | the same, analytically |

**Correction acknowledged.** Draft 1.0 §4.5 said a boundary at 20 R☉ would be sub-fast. It compared the wind with the maximum fast speed over directions (423 km/s), where the relevant speed is the normal one (380.5 km/s). Draft 2.0 corrects this and keeps 30 R☉ for margin.

**Changes.**
- Ambients are input files with the published quantities the review lists (§4.3).
- The 1–2 MK range is declared descriptive. Draft 2.0 states that the density law or Ṁ, not p_out, must change if a hard range is wanted.
- AM1 is labelled a single-polarity manufactured shell test.
- Strong-field, balanced and closed ambients form AM2, each with its own equilibrium study; N3 is necessary for them but not sufficient.
- The spiral statement is restricted to the hand-off radii.
- The specific input freezes for DR1 and DR2 are in §4.6, and the termination rules are in §§4.5 and 4.8.

## R5. Make the hand-off falsifiable before SEP use

**Verification.** In `src/models/sep_corona_swcme/shock_front/`:
- `provider.h` defines `GeometryModel { FiniteSseFixedWidth, HeliocentricSphere }`.
- `configuration.cpp` (around line 430) accepts strictly increasing scalar knot radii for the data-driven history.
- `README.md` states that the provider "does not produce a sheath, contact, ejecta, downstream volume or retained shocked material".

A surface r_s(θ, t) cannot be passed through this interface without loss. Draft 1.0's "hands the shock to the existing kinematic shock model" overstated this.

**Changes.** §4.7 adopts the four recommendations:
1. Primary axial product at 20 R☉, with no substitution of rays.
2. A versioned offline record with the listed content and the normal-speed formula for a radial graph.
3. Either a shape-preserving reader or a declared lossy fit.
4. The withheld-continuation test, with a budget frozen before fitting.

V13 scores it. The record and its audit are the first deliverable; SEP ingestion stays behind DA-11.

## R6. Define one conservative correction for shocks and low pressure

**Changes.**
- **N4.** The flag is frozen to the two-direction thermal-pressure sum of Mignone et al. (2012), Eq. B1, with threshold strictly above 5 and ∇·v < 0 in the spherical metric. Pole and boundary parity, the union of flags at a face, one flux per face and one voltage per edge are stated.
- **N5** follows the review's algorithm. Correction happens once per face, edge voltages are rebuilt, the candidate is rebuilt from the unmodified stage input, the set is enlarged monotonically up to a frozen limit, and the step is rejected atomically if that fails. Nothing is floored.
- **V4b** is stated in normal fast Mach number (5) at β = 10⁻² with θ_Bn = 45° and 90°. It has a seeded odd–even mode and a measured amplitude limit. The review's arithmetic, v_A/a = 10.95, was checked.
- **V4c** has a fixed physical end time, requires corrections to occur, compares forced corrections with an independent first-order update, and tests rollback. A run that accepts no step cannot pass.
- **N6** stays off pending a separate review.

## R7. Close the split-field energy equation and its tests

**Verification.** E = E₁ + B₀·B₁/μ₀ + B₀²/2μ₀. With B₀ static, ∂_t(B₀·B₁)/μ₀ = −B₀·∇×ℰ/μ₀, and B₀·∇×ℰ = ∇·(ℰ×B₀) + ℰ·∇×B₀, whose last term vanishes for a curl-free B₀. Subtracting this from the full energy equation with gravity gives the review's equation.

**Changes.**
- §5 states the equation, the gravity convention, the momentum-stress convention, the per-face combination to be recorded, and the discrete cross-term audit.
- **V5a** adds flux-function initialization, discrete divergence, the static force residual without subtraction, and a mismatched-edge fault.
- **V5b** uses an independently integrated linear radial problem on the shell.
- **V5c** drops the curl-carrying discontinuous B₀. It uses a uniform field with a parallel gas-dynamic problem in the three representations, plus an oblique case with the jump in B₁ only, a normalized difference limit and a smooth driven case.

## R8. Define the total magnetic equilibrium of DR3

**Verification.** In `EEE_ModMc18.f90` (SHA-256 `daf9060f…`):
- **Interior.** The field is b = (2b_c − ...) j₁(x)/x + j₂(x)/r² · r × (r × b_c). Its radial component is 2(b_c·r̂) j₁(x)/x, because r̂·[r × (r × b_c)] = 0. This vanishes at the j₁ zero used for the radius.
- **Exterior.** The dipole m = −b_c R³/2 gives B_r = 2(m·r̂)/R³ = −b_c·r̂ at the sphere.
- **Jump.** Adding a common uniform field leaves the jump unchanged.
- **Centre.** The branch rescales by Delta/Distance2ConfCenter, which divides by zero exactly at the centre.

As the review says, these concern the point routine in isolation, not BATS-R-US runs, which I did not examine.

**Changes.**
- DR3 is specified by total interior and exterior fields and the added perturbation.
- A static matched solution in a uniform field comes first, with both-sided field and traction, centre and pole limits, net force, and a volume residual away from any sheet (V8c).
- The routine is a diagnostic of interior values only.

## R9. Correct the resource estimate and isolate optional optimizations

**Verification.**
- **Memory.** The arrays in `meridian_solver.cpp` give 109 doubles per cell plus 11 per tag: 24 primitives and slopes, 14 face fluxes and speeds, 20 edge-voltage face data, 27 in three rate sets and 24 in three solutions. That is 3.63 GiB at 2185 × 2048, or 4.00 GiB with one tag, against 2.13 GiB at the 512 bytes per cell of draft 1.0.
- **Time step.** It is CFL · min 2V / Σ A_f α_f (lines 875–877). At the quiet base the step is 0.517 of the planning value.
- **Cost.** Rerun with the solver's rule (`design_a_cost_v2.py`), the costs are 1.3–2.0× the draft 1.0 values for the quiet ambient and 2.0× for the active proxy. At 1024 θ cells and a hand-off at 20 R☉ the quiet run is 4.8–6.7 h, not 3.3 h.

**Changes.**
- §8 is rewritten with these numbers.
- The part-steady and multirate gains are labelled modelled from assumed masks.
- **N7** is optional, with the dependency closure, the global CFL bound and the changing-base fault control.
- **V6** compares canonical physical arrays, the time sequence and totals, not whole-archive digests, whose manifests differ by configuration.
- **N8 and V7** are deferred until measured cost justifies them, with the review's specification and test list kept for that time.
- **V11** records the review's list of measurements.

## Worksheet and order of work

- **Worksheet.** The review's recommendations for DA-01 to DA-12 are in the reviewer column of draft 2.0 §11. The owner column is untouched.
- **My recommendations,** revised to agree with the review:
  - DA-04: AM0, then quiet AM1; strong-field ambients after AM2 studies.
  - DA-05: DR2 first, then DR1; DR3 after N3 and V8c.
  - DA-07: per-wind admission.
  - DA-08: the revised order.
  - DA-09: tests revised.
  - DA-10: the stage B rule.
- **DA-13 is new.**
- **Order.** The four steps of the review's suggested order are in §9: the DP1 interface inventory, the pre-run record before DP4, measured performance before DP5 with N3 independent of it, and the release rule.

## Reproduction

- **Library state.** The review notes that the library directory is untracked. Committing it is the owner's (DECISIONS item 17); nothing has been committed.
- **Evidence directory.** `test_output/axisymmetric_mhd/design-a-review-response-20261219/` contains:
  - `independent_checks.py` and its output;
  - `design_a_cost_v2.py`, which imports draft 1.0's `cost_model.py` read-only and writes no bytecode, and its output;
  - `SHA256SUMS`.
- **Untouched.** The draft 1.0 evidence directory and the reviewer's package directory were not changed.

```bash
cd test_output/axisymmetric_mhd/design-a-review-response-20261219
sha256sum -c SHA256SUMS
/usr/bin/python3 -I -B independent_checks.py   # numpy only, a few seconds
/usr/bin/python3 -I -B design_a_cost_v2.py     # a few minutes on one core
```

## What remains open

- The owner's decision on draft 2.0 (DA-01 to DA-13), after any further external review.
- The approval of the stage A gates (DECISIONS item 21), which precedes everything in design A.
- The interface decision for N11, which stage B also needs.
