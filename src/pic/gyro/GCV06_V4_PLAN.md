# GCV-06 v4 — detailed plan: F5 redesign and the whistler re-run (Phase 3, roadmap §3e)

| Item | Value |
|---|---|
| Revision | 2026-12-01, following review of the Phase-3 numerical design. Original plan dated 2026-11-28. |
| Status | **Design only.** Freeze the calibration matrix, error model, thresholds, selection algorithm and exclusion procedure before the first calibration run. Freeze the resulting amplitudes, membership, source and artifact hashes before the first acceptance run (§§7–8, 12). |
| Decision basis | User decision of 2026-11-28: Phase 1 closed with the GCV-06 v3 FAIL kept on record, and the F5 redesign moved to Phase 3 |
| Parent documents | `PHASES_2_5_ROADMAP.md` §3c (preconditioner), §3e (summary of this plan), §1.4 (guard); `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` §16.3 (diagnosis) and §17 (closure); `test/srcGCWhistler/README.md` §1–17 (definitions v1–v3, results, disposition) |
| Evidence used | The v3 campaign `test_output/gc_pic/GCV-06/20261128T094702Z/`. It is **prior evidence**: it may suggest hypotheses and show feasibility. It never sets a v4 number, because the source changes in Phases 2–3 and because v4 must not be tuned on a failed acceptance set. v3 used v2 in the same limited way, for its C2 table |
| Notation | Code units of each build. ε = \|δB⊥\|/B0 is the mode amplitude. N is the step count. u = 2⁻⁵³ is the unit round-off, and ulp(x) is the spacing of doubles at x (2u\|x\| ≥ ulp(x) ≥ u\|x\|). T_X is the frozen threshold of criterion X. "Support rule" is the existing GCV-06 rule (README §7, §14.5): every a-priori bound must be ≤ T_X/10, otherwise the run is ERROR |

---

## 1. Summary

**What v4 is.** v4 is a new definition of GCV-06, not a new test.
- The physics, the oracles A and B, the case grid and every threshold of README §8 stay as they are.
- Three things change:
  1. the solver configuration: the Phase-3 preconditioner;
  2. the amplitude of each case, chosen from an a-priori window between the F5 floor and the F3/F4/S2 nonlinear limits;
  3. an a-priori F5 bound, with the existing support rule, so that F5 becomes decidable in advance or is declared undecidable in advance.

**Why the redesign is needed.**
- In v3, F5 (x–y uniformity, ≤ 1e-6) failed in 4 converged runs. The cause is numerical, not in the code (proposal §16.3):
  - the absolute x–y non-uniformity of the state is a round-off-level floor that does not shrink with ε;
  - F5 divides it by a per-quantity mode amplitude ∝ ε;
  - so small ε, or a weakly excited quantity, fails F5.
- v3 had no a-priori F5 bound, unlike F1, F3 and F4. A FAIL could therefore not be told apart in advance from "not decidable at double precision".

**Why Phase 3** (decision of 2026-11-28; roadmap §3e):
1. **Preconditioner.** 16 of the 46 v3 gate-relevant runs did not converge without a preconditioner that works at |Ω_e|Δt ≥ 10.
2. **Operator changes.** Phase 2 (2a, 2b, 2d) and possibly 3a change the discrete operator and its rounding. A floor model calibrated earlier would describe a source that v4 does not gate.
3. **Separate calibration.** v4 calibration runs must be separate, declared runs on the gated source.

**Outcome of v4.**
- Every acceptance case either is run and evaluated with every v3 criterion at unchanged thresholds, or is declared undecidable at double precision **before** the run.
- An undecidable case is excluded from the gate only with the user's approval, as for GCV-05 C4.
- Non-convergence is no longer excluded: it is ERROR inside the gate.

---

## 2. What is known and what is not (from v3, Phase-1 source)

### 2.1 The F5 criterion as implemented (`oracle/gcv06_check.py`, lines 450–460)

For each quantity q ∈ {E, B, v_ion, v_e (FO electrons only)}:

```
F5_q = max_n  max_{corners or centres or particles} | q − ⟨q⟩_plane |   /   max_{n, z} | ⟨q⟩_plane,⊥ |
       (numerator: gcv06_diag.dat columns 13–16)                          (normaliser: largest perpendicular
                                                                           plane-averaged amplitude of q in the run)
PASS  ⇔  max_q F5_q ≤ T5 = 1e-6
```

The normaliser is **per quantity**. For a slow wave, E is small compared with c·δB (ω/ck ≈ 0.01–0.03 here), so the E normaliser is small. For an E-only start with polarization OFF, almost all energy goes into the spurious branch, so the ion-velocity normaliser is small.

### 2.2 Measured facts (v3, `…/20261128T094702Z/runs/*/gcv06_diag.dat`, `gcv06_solver.dat`)

| run (NORM) | ε | N | F5_E | F5_B | F5_v_ion | final max\|E−⟨E⟩\| | growth exponent p of max\|E−⟨E⟩\| ∝ nᵖ (n > N/4) |
|---|---|---|---|---|---|---|---|
| gc r10 k0.1 w10 | 5e-6 | 603 | **1.56e-6** | 5.9e-9 | 7.4e-8 | 3.07e-17 | 0.63 |
| gc r10 k0.3 w10 | 5e-6 | 200 | 9.65e-7 (passes, margin 1.04) | 4.1e-9 | 3.8e-7 | 6.37e-17 | 0.63 |
| gc r10 k0.1 w1 | 2e-5 | 1000 | 5.6e-8 | 6.0e-10 | 2.6e-9 | 5.23e-18 | 0.62 |
| gc r10 k0.3 w1 pol OFF E-only | 2e-5 | 400 | 7.4e-8 | 6.5e-7 | **1.0e-5** | 1.95e-17 | 0.70 |
| gc r10 k0.3 w1 pol ON E-only | 2e-5 | 400 | 4.3e-8 | 5.9e-9 | 9.5e-8 | 1.16e-17 | 0.70 |
| gc r100 k0.3 w1 | 2e-5 / 1e-3 | 750 | — | — | — | 1.16e-17 / 1.30e-16 | — |

What these numbers establish:

- **Solver residuals are small in scale, but not yet bounded in effect** (corrected 2026-11-29 after the external review; proposal §16.3, §18).
  - If the Hermitian part of the original A is bounded below by I in the stated norm, then ‖A⁻¹‖₂ ≤ 1. Verify this bound for the actual species response, boundary rows and switches on the gated source, or supply another certified inverse bound.
  - For gc r10 k0.1 w10, the median ρ‖b‖ is 6.1e-21. The sum of the per-step residual norms is 3.7e-18; the reviewer recomputed 3.65e-18 over 603 steps. That is 12 % of the observed 3.07e-17.
  - This is a **scale comparison**. It assumes that every per-step solve error reaches the final state with gain ≤ 1, and it compares a residual 2-norm with the per-quantity plane-deviation norm of F5. Neither is established, so the solver's share of the floor is **not bounded**. §6 must propagate the per-step solve errors through the exact coupled propagator, in the norm of each F5 quantity (H5 below), before H5 can be excluded.
- **Accumulation, not an instability.** The growth is sub-linear (p = 0.62–0.70), and the G1 diagnostic shows 0.26–0.68 e-folds over the second half.
- **Amplitude dependence.** In the r100 k0.3 w1 pair, a 50× larger ε gives an 11× larger floor. A two-term form Φ + bε fits these two points with Φ ≈ 9.2e-18 and b ≈ 1.2e-13. Two points cannot confirm the form; the calibration set (§6) must.
- **Ion floor with polarization OFF.** The absolute ion-velocity floor in the pol-OFF E-only run (6.6e-17) is about the same as with polarization ON (4.7e-17). The normaliser Σ|v_ion|² is 9e-20, against 1.5e-16 with polarization ON: 99.9 % of the energy is in the ≈ 99 Ω_e spurious branch.

**Not known.**
- Which production operation sets the floor. No hypothesis has been bounded yet, the solver (H5) included: see the scale comparison above.
- Whether the floor form Φ(N) + b·ε holds in every class.
- How Phase 2/3 changes move the floor.

### 2.3 A structural fact for the calibration design

At ε = 0 the fixture is **exactly static**:
- cold plasma, μ = 0, v∥ = 0, all velocities 0;
- E = 0, B = B0 ẑ, a uniform quiet-start lattice.

Every deposit, RHS and update of an x–y-uniform state is then built from plane-identical inputs, so the state stays plane-identical **bit for bit**. In particular, Bz = B0 is unchanged, because the curl increment ∂Ey/∂x − ∂Ex/∂y of a uniform E is exactly 0 (`UpdateB`, `pic_field_solver_ecsim.cpp` ≈ l. 5990–6012).

So a zero-amplitude ("null") run must give exactly 0 non-uniformity. **It cannot measure the floor.** It is a structural check that no background source of non-uniformity exists (§6.2). The ε-independent part Φ of the floor appears only when ε > 0. The roadmap §3e text of 2026-11-28 said otherwise (a null run giving "the amplitude-independent floor"); this is corrected there.

For b = 0, `cLinearSystemCornerNode::SolveControlled` reports ρ = 0 for zero residual and infinity for a nonzero residual. The SWMF GMRES behaviour at b = 0 still has to be verified on the Phase-3 source (§6.2).

---

## 3. Floor hypotheses and how to tell them apart

Plane uniformity can be broken only by operations whose inputs differ between points of one x–y plane:
- marker positions and the CIC weights computed from them;
- node coordinates;
- the summation order of corner contributions from different cells, blocks or ranks;
- a solver residual with non-uniform content.

Fields and velocities in the exact solution are plane-identical. The candidates:

| ID | Mechanism | Where in production | Predicted scaling of the absolute floor Φ_q | Signature in the diagnostics of §5 |
|---|---|---|---|---|
| H1 | **Storage rounding of total fields.** B is stored as a total (Bz = B0 + ΔBz, `UpdateB` stores `CurrentPtr + tempB/B_conv`). E, v and v∥ are stored likewise. A non-uniform increment below ½ulp(stored value) is lost, and one near a rounding boundary is quantized to ±1 ulp | `UpdateB`, `UpdateE`, the movers' velocity stores | for Bz: ulp(B0)-quantized, ε-independent once ε > 0. For B⊥, E and v: ulp of their own magnitude (∝ ε, i.e. relative u) | non-uniform Bz deviations that are exact small multiples of ulp(B0) after `UpdateB`; B⊥ and E deviations far above their own ulp would rule H1 out for those components |
| H2 | **Position rounding of x–y drifting markers.** X ← X + ΔtV̄⊥ is rounded to ulp(X). This depends on \|X\|, so it differs between cells. The lattice stops being a rigid shift, and the CIC partition-of-unity cancellation of README §3.1 is broken at δX/h | GC push `Mover_ECSIM_Implicit` (R1), FO push `Lapenta2017` | per-step δX ~ ½ulp(X_max), independent of ε (given V̄⊥ ≠ 0). Random walk: δX(N) ~ √N ulp(X)/√12. Effect on fields ∝ (δX/h) × (local deposit amplitude) | marker deviation from the rigid lattice, measured in ulp(X), growing ~√N; a field floor proportional to it |
| H3 | **Cancellation in the RHS and deposit.** −4πθΔt(Ĵ + M Eⁿ) cancels terms up to (ε⊥ − 1)\|E\| ≤ 10⁴\|E\| (README §7), with CIC weights that differ per cell at relative u\|x\|/h | `ProcessCell` GC branch, `UpdateRhs` | estimate dot-product error as γ_m times the sum of absolute terms and propagate the separately bounded CIC-weight errors through the same sum; ∝ ε in absolute terms | non-uniform part of b (the RHS) at that level before the solve |
| H4 | **Summation order of corner Ĵ/M from neighbouring cells, blocks and periodic images** (and ranks at np 4) | corner exchange (`PIC::Parallel` corner routines, ECSIM `ExchangeJMassMatrix`, as read before use) | relative ~ (number of summands)·u; ∝ ε | non-uniformity concentrated on block-boundary or periodic-image corners; np-1 vs np-4 difference |
| H5 | **Solver residual** | GMRES and iterative refinement | In step n the field error is bounded by K_n ‖r_n‖₂ with K_n ≥ ‖A_n⁻¹‖₂ for the original matrix. Use the certified upper residual and its map into the step state, then propagate to each F5 observable at every recorded step. | The v3 sum of residual norms was 12% of one observed floor. Section 6.1 derives the missing gains. |
| H6 | **Gauss/GL correction** (Phase 3a, if enabled): marker displacements computed from a residual that has non-uniform round-off | `CorrectParticleLocation`-type routine of 3a (not yet written) | new; depends on the 3a design | marker deviations created at the correction call |

**Why the absolute floor need not scale with ε.** The v3 numbers suggest an ε-independent part (Φ > 0). H1 for Bz and H2 are the two mechanisms in the table whose rounding quantum is set by a background value: B0, or a position |X| ~ O(L). For both, the per-step rounding is independent of ε once ε > 0. H3–H5 are ∝ ε and give an ε-independent *relative* contribution, the R_q of §7.

None of this is established. Work package A decides it.

---

## 4. Work packages and order

```
A  identification (diagnostics; development runs allowed on any source)  ──┐
B  a-priori floor model (oracle extension)                                ├─► C  calibration set (declared; Phase-3 source)
                                                                          │        └─► D  amplitude window + decidability list
Phase 2 gates + periodic GCV-25 + GCV-11 v3 + GCV-05 ──┘                 └─► E  v4 freeze ─► F  v4 campaign
```

- A and B may start before the Phase-3 source exists, as development information. They are not formal results.
- C, D, E and F run on the **gated Phase-3 source**: one source revision, with all predecessors PASS on it.

---

## 5. Work package A — identification of the floor mechanism

**Goal.** Decide which of H1–H6 set Φ_q and R_q. This uses non-invasive diagnostics only.

**Diagnostics.** These are read-only adapters in `test/srcGCWhistler/main.cpp`, compiled only with `-D_GCV06_V4_DIAG_`, so the v3 binaries and outputs stay byte-identical. They are written per step after `PIC::TimeStep()` to `gcv06_v4diag.dat`.

| ID | Quantity (per step n) | Source (read-only) | Tests |
|---|---|---|---|
| D1 | For each B component: max\|B − ⟨B⟩_plane\| in units of ulp(B0) (Bz) or ulp(max\|⟨B⊥⟩\|) (B⊥), and a histogram of the integer ulp counts | centre B buffer (`CurrentBOffset`) | H1 |
| D2 | max\|X − ⟨X⟩_sub-lattice plane − lattice offset\| for GC markers and for ions, in units of ulp(X) and of h | particle buffers | H2 |
| D3 | max\|b − ⟨b⟩_plane\| / max\|⟨b⟩\| of the solve RHS, before the solve | `Solver->SubdomainPartialRHS` after `Solve`. It still holds b (`ecsim/README.md` §5.3; used by GCV-11) | H3, H4 |
| D4 | Non-uniform part of the corner Ĵ and of the stored mass-matrix rows (M·Eⁿ evaluated in the adapter from the stored rows) | corner J and mass-matrix buffers. **Their read-only accessibility must be verified first** (OPEN-A1); if they are not accessible, D3 alone is used | H3, H4 |
| D5 | Store each certified absolute residual bound, inverse bound and propagated contribution to the maximum for each observable and step (§6.1). | Original matrix, solver report and coupled propagator | H5 |
| D6 | Corner location class of the maximum of D3/D4: interior, block boundary or periodic image | node geometry | H4 |

**Development runs** (not formal results; artifacts under `test_output/gc_pic/GCV-06/dev_v4A_<UTC>/`):
- the two failing classes, gc r10 k0.1 w10 (ε 5e-6, 2e-5) and pol-OFF E-only (ε 2e-5, 2e-4);
- gc r10 k0.1 w1 (ε 2e-5) as a passing reference;
- NORM and SI, np 1 and one np-4 repeat.

**Procedure.**
1. Run the development cases with D1–D6.
2. For each quantity, fit the observed floor to Φ + bε over the amplitudes run, and the growth law against n.
3. Attribute it:
   - H1 if the non-uniform Bz is quantized at 1–2 ulp(B0) and the E/v floors follow it through the field response;
   - H2 if D2 grows ~√N in ulp(X) and the field floor tracks D2·(deposit amplitude)/h;
   - H3/H4 if D3/D4 carry the non-uniformity before the solve;
   - Test H5 with the full gains, inverse bounds and recomputed residuals (§6.1). For pre-run certification, bound every solve using its declared τ and an upper bound on its RHS. A posteriori tracing is a separate diagnostic.
4. Record the result in the v4 README section as "mechanism identification (development)".

**Exit criteria.**
- One mechanism, or a sum of mechanisms, explains ≥ 80 % of the floor of every diagnosed quantity, with the attribution reproduced in NORM and SI. Then B uses it.
- If attribution remains incomplete, calibration can inform diagnosis. A deterministic bound must still cover every contributing operation, including unattributed errors. Apply §8.4 if that support is missing.

---

## 6. Work package B — a-priori floor model

### 6.1 Formulation

On the finite-amplitude, x–y-uniform trajectory, let y_n contain the transverse nonuniform perturbation of the fields and all relevant marker state, including positions. Write

```
y_{n+1} = T_n y_n + s_n + e_n ,
P_{j,i} = T_{j−1} … T_i,     P_{i,i} = I.
```

Here T_n is the Jacobian of the configured step, s_n encloses local arithmetic and solve errors, and e_n encloses the linearization remainder. A varying wave can couple longitudinal harmonics. Freeze a constant equilibrium symbol only if its difference from T_n times the admissible perturbations is bounded over the whole run. Include initial rounding, shape-knot crossings and any enabled correction or clipping. If a branch lacks a differentiable map, enclose its actual finite displacement or declare the case uncertified.

For the plane-deviation operator C_q, derive finite-time gains in the input and output norms of each channel. For every j ≤ N bound the numerator by the initial term ‖C_q P_{j,0}y₀‖ plus Σ_{n<j} ‖C_q P_{j,n+1}(s_n+e_n)‖. Take the maximum over j and physical points as the checker does. For H5 include the map from a residual through the original solver inverse and the field update into the state. Use outward error bounds for numerical gain calculations. A positive-definite W with T_n* W T_n = W would give a unit gain in that norm only. Prove it on the state actually used and bound its conversion to each C_q. Energy can leave marker positions uncontrolled. Unit-modulus eigenvalues alone allow transient or polynomial growth, as the Jordan matrix [[1,1],[0,1]] demonstrates.

**Exploratory injection models.** Independent uniform rounding with variance ulp²/12 is a statistical hypothesis. Use it to diagnose scaling alongside deterministic per-operation enclosures. AMPS operations and reductions can have correlated errors.

```
H1 (Bz storage):  s_n[Bz, centre c]  = δ_c,n,          δ ~ U(−½ulp(B0), ½ulp(B0))  where the exact increment is ≠ 0
H2 (positions):   s_n[X_p]           = δ_p,n,          δ ~ U(−½ulp(X_p), ½ulp(X_p)) per x, y; the field part
                  enters the weight as δS_c = ∇S_c·δX_p away from knots. Differentiate the full deposited
                  current vector and response tensor, including volume, charge, weights and response
                  changes at the shifted gather point. Retain a remainder bound before using the linearization.
H3 (RHS):         s_n[b, corner c]   = Σ_terms δ_t,    |δ_t| ≤ u|t|, summed over the terms t of row c (deterministic bound γ_m Σ|t|,
                  probabilistic √m·u·rms(t))
H4 (summation):   as H3, with m = the number of cell contributions summed per corner
```

With independent centred sources and a proved W-isometry, variance can add as a sum of source variances. For diagnosis, draw at least 200 declared sequences, propagate them and report the 95th percentile of the maximum plane deviation. This estimates a quantile under the assumed distribution. It supplies neither a guaranteed worst-case numerator nor simultaneous coverage of the cases, steps and quantities.

**Certificate used by D18(a).** For each ε, layout, case and quantity compute an upper bound U_q(ε) on the maximum plane deviation above. Independently compute a **positive lower bound** L_q(ε) on the checker’s maximum plane-averaged perpendicular amplitude. For example use a verified lower bound on the oracle amplitude at a declared time/plane, less an upper bound on the errors there (nonlinear, solver, rounding and normalization). Then F5_q ≤ U_q/L_q. A nonpositive L_q or an unsupported numerator goes to §8.4. If verified constants yield L_q ≥ s_q ε > 0 and U_q ≤ Φ_q + s_q ε R_q on a whole interval, §8.1 gives its simpler formula. The weak ion signal in the polarization-OFF control needs its own bounds.

A statistical acceptance rule would require a separate user decision, a stated model of dependence, coverage and failure probability across all scored quantities and cases, quantile uncertainty and independent out-of-sample checks. Under the accepted D18(a), percentiles and fitted safety factors are diagnostic only.

### 6.2 Implementation (oracle extension; independent of AMPS)

- **Propagator.** `oracle/gcv06_oracle.py full_grid_propagator(model)`: the coupled discrete linearization on the 8×8×32 periodic grid with the mode coupling of §6.1.
  - Verify translation symmetry for the actual lattice and base state. Use blocks or supercells only in directions with that symmetry, retaining coupled harmonics or a bounded approximation in the remaining directions.
  - Include corner E, centre B and all coupled position/velocity components for GC and FO sub-lattices, including aliasing. Eliminate a component only with a proof of decoupling or an error budget for that observable.
  - It extends the existing `full_grid_symbol`, which covers the LHS at t = 0 only, to the full step in the code order of oracle A (README §4).
- **Floor model.** `oracle/gcv06_v4_floor_model.py` produces certified numerator, normalizer and gain enclosures for every scored quantity. Archive diagnostic Monte Carlo and calibration estimates separately from the quantities used in the gate.
- **Self-tests** (an oracle self-test failure is an ERROR of the whole campaign, README §4.1):
  - **V14:** at the uniform equilibrium, the k⊥ = 0 reference-mode block equals T_A to 1e-12. Verify the finite-amplitude extension separately;
  - **V15:** compare projected finite-time gains with independent direct propagation, including non-normal/Jordan and position-only controls. Where the equilibrium oracle predicts neutral modes, retain the 1e-13 spectral check. If a W-isometry is invoked, verify positive definiteness, the identity and the observable norm constants with numerical enclosures.
  - **V16:** the injection-free propagation of a uniform state gives exactly zero non-uniformity (the analogue of §2.3);
  - **V17:** verify normalization and window decisions with exact controls, including a zero signal and an interior feasible point with infeasible smaller and larger amplitudes. For the Monte Carlo diagnostic retain the ≤ 10% change check on doubling the sample and report its uncertainty.
  - **V18:** for H2, the deposit linearization δĴ, δM agrees with a finite difference of the production CIC formula, evaluated independently in the oracle, to 1e-8 relative.
- **Phase-2/3 dependence.** The propagator must be rebuilt for the gated source:
  - 2a: magnetization deposit (μ = 0 here, so no change is expected; check);
  - 2b: ∂b/∂t; in this fixture it enters through v∥∂b/∂t, which is beyond linear order (v∥ = O(ε²)); check against the 2b derivation;
  - 2d: the Eⁿ buffer, which changes only the rounding of Eⁿ, not T_⊥;
  - 3a: GL correction, if enabled (H6);
  - 3c: the preconditioner, which changes only the solver rounding (H5).

  Each check is recorded in the v4 README.

---

## 7. Work package C — calibration set (declared; gated Phase-3 source)

### 7.1 Purpose and status semantics
- Calibration tests the predicted scaling and can falsify the certificate when observations exceed it. Agreement is supporting evidence for the mechanism.
- They evaluate **no acceptance criterion** and are never reported as PASS or FAIL.
- Their status is COMPLETE or ERROR (build, run or manifest failure). Output: `calibration.json`.
- The set below is frozen in the v4 README before the first calibration run.

### 7.2 Run matrix

| Group | Classes | Amplitudes ε_c | Units | np | N | Count |
|---|---|---|---|---|---|---|
| C-main | GC pol ON eigenmode: r ∈ {10, 100} × k d_e ∈ {0.1, 0.3} × \|Ω_e\|Δt ∈ {1, 10, 100} | {1e-6, 1e-5, 1e-4} | NORM, SI | 1 | as v3 §6.5 | 72 |
| C-pol | GC pol OFF eigenmode r10 k0.3 w1; E-only pol ON and pol OFF r10 k0.3 w1 | {1e-6, 1e-5, 1e-4} (E-only: also 1e-3) | NORM, SI | 1 | as v3 | 22 |
| C-FO | FO r10 k0.3 w1, FO r100 k0.1 w10 | {1e-6, 1e-5, 1e-4} | NORM, SI | 1 | as v3 | 12 |
| C-np | r100 k0.3 w1 and r10 k0.1 w100 at ε 1e-5 | 1e-5 | NORM, SI | 4 | as v3 | 4 |
| C-null | r10 k0.1 w10 and r100 k0.3 w1 at ε = 0 | 0 | NORM, SI | 1 | 200 | 4 |

That is 114 runs.
- **Cost.** v3 ran 62 runs in about 9.2 h on this machine. The calibration set is of order 15–20 h, and preconditioned solves may shorten it.
- **Reduced option:** NORM in full (57 runs), plus SI only for the classes that failed or nearly failed in v3 (GC r10 k0.1 w10, GC r10 k0.3 w10, pol-OFF E-only) and the SI null runs. That is about 70 runs and a user choice (OPEN-C1).

### 7.3 Rules
- **Amplitude grid.** The grid {0, 1e-6, 1e-5, 1e-4, 1e-3} is fixed **before** any v4 run. The acceptance amplitude ε* of §8 must not lie on it (a tolerance of 1 % in ε). Runs are deterministic, so an acceptance run at a calibration amplitude would reproduce a result already seen.
- **Diagnostics.** D1–D6 are on in every calibration run.
- **C-null criterion (structural check, not acceptance).** Over all steps, every plane deviation of E, B, v and X is **exactly 0**, and E = 0, B = B0 ẑ and v = 0 hold bit for bit. The solver report must show ‖b‖ = 0 and status Converged with ρ = 0, per `LinearSystemCornerNode.h::SolveControlled`. Confirm the solver branch on the gated source (OPEN-C2). A contradictory solver record is a calibration ERROR and is retained. A non-zero deviation means a background source of non-uniformity exists: an ERROR of the calibration that blocks v4 until it is explained.

### 7.4 Calibration checks

Fit Φ and R to the measured calibration amplitudes as diagnostic parameters. Report the original factor-3 model comparison and factor-1.5 fit checks, plus the measured amplitude in each denominator. An empirical 2× envelope over three amplitudes can miss a fourth. Keep the fit separate from the propagated certificate of §6.1.

If any calibration measurement exceeds a claimed deterministic enclosure, preserve the evidence and stop. Revisit the bound or classify the case as undecidable. Archive any revised derivation and calibration definition before a new separate campaign. No fitted factor can promote a case to D18(a) acceptance.

---

## 8. Work package D — amplitude window and a-priori decidability

### 8.1 Lower bound on ε from F5 (support rule: bound ≤ T5/10)

```
F5_q,bound(ε) = Φ_q(N)/(s_q ε) + R_q ≤ T5/10        for every q of the case
For positive Φ_q and R_q < T5/10:
    ε_min = max_q  Φ_q(N) / ( s_q (T5/10 − R_q) )
```

For general U_q and L_q use their ratio directly. In particular Φ_q = 0 imposes only R_q ≤ T5/10 in the simplified form, with a positive denominator still required.

### 8.2 Feasible amplitudes from the other criteria (existing bounds, recomputed on the Phase-3 source)

```
F3_bound(ε) = N e1(τ) + roundoff_B(ε) + C2 ε²            ≤ T3/10 = 1e-7     (eigenmode runs)
F4_bound(ε) = 2 (N e1(τ) + roundoff_B(ε)) + 10 ε²        ≤ T4/10 = 1e-8     (all runs)
S2_bound(ε) = N e1(τ) + roundoff_B(ε) + C2,S2 ε²          ≤ T_S2/10 = 1e-7   (E-only runs)
F1_bound(ε) = e1/|ω_AΔt| + roundoff_B/(N|ω_AΔt|) + 3 C2 ε²/(N|ω_AΔt|) ≤ T1/10 = 1e-5
Retain every interval satisfying every applicable inequality, including its lower edge.
```

- **C2 and C2,S2** are re-derived on the Phase-3 source. They come from the C-main and C-pol calibration runs at ε_c = 1e-4 and 1e-5, by the d_n ∝ ε² collapse rule of README §14.5, which the calibration runs check again. The v3 table `NONLINEAR_C2_V3` is not reused.
- Record the status of every term. Where the frozen v3 support calculation uses roundoff_B(ε) = 2√N u/ε, retain that criterion and its assumptions. An alternative bound needs a reviewed derivation. An F5 certificate must cover the actual rounding errors (§6.1).

### 8.3 Choose ε from the joint feasible set

Intersect the F5 inequalities U_q(ε)/L_q(ε) ≤ T5/10 with **all** applicable §8.2 inequalities over ε > 0. A term a/ε + bε² + c can exclude both small and large amplitudes. An F5 lower limit and the largest feasible nonlinear amplitude alone do not define the window. Enclose roots or verify intervals, including effects of rounded inputs. For a shared np-1/np-4 amplitude intersect both layouts’ constraints.

Freeze a deterministic choice before calibration. For example, among connected positive intervals [l,h] with h/l ≥ 1.2 choose the largest logarithmic width, breaking ties by smaller l, and start at √(lh). Use the predeclared off-grid rule (more than 1% from a calibration amplitude, movement at most 5%). Specify candidate order and rounding in the frozen selector. Re-evaluate every inequality, denominator and layout at the **final represented amplitude**. Try the other eligible intervals in the declared order if necessary. Record each active constraint, both edges, slack, grid separation and the final decision. If no admissible choice survives, use §8.4.

The fixed L1 pair {1e-3, 5e-4} remains governed by the existing L1 criterion, with F1–F5 informational for that pair. Check disjointness of complete calibration and acceptance cases, including L1, before calibration. Use disjoint realizations for stochastic checks. The deterministic np-4 repeats use the certified shared amplitude.

### 8.4 Undecidable cases
- A case with an empty certified window or insufficient evidence for its numerator or denominator, is listed in the v4 README **before any acceptance run**, with its numbers. Its classification is "ERROR — not decidable at double precision under the support rule".
- It is **run anyway**, and reported as information.
- It is **excluded from the gate only with the user's explicit approval**, the GCV-05 C4 precedent. Without approval the gate is ERROR.

### 8.5 Feasibility illustration — v3 numbers, Phase-1 source (NOT a v4 input)

The illustration uses the v3 values. It assumes Φ dominates (F5 ∝ 1/ε, R ≈ 0) and uses only the dominant ε² terms of F3/F4.

| Class | Φ_q/s_q from v3 | ε_min (support T5/10) | ε_max from F3 (C2 v3) | ε_max from F4 (10ε² ≤ 1e-8) | Window |
|---|---|---|---|---|---|
| GC r10 k0.1 w10, q = E | 1.56e-6 × 5e-6 = 7.8e-12 | 7.8e-5 | √(1e-7/75) = 3.7e-5 | 3.2e-5 | **empty** |
| GC r10 k0.3 w10, q = E | 9.65e-7 × 5e-6 = 4.8e-12 | 4.8e-5 | √(1e-7/201) = 2.2e-5 | 3.2e-5 | **empty** |
| pol-OFF E-only r10 k0.3 w1, q = v_ion | 1.0e-5 × 2e-5 = 2.0e-10 | 2.0e-3 | — (S2: C2,S2 unknown) | 3.2e-5 | **empty** |
| GC r10 k0.1 w1, q = E | 5.6e-8 × 2e-5 = 1.1e-12 | 1.1e-5 | √(1e-7/1.08) = 3.0e-4 | 3.2e-5 | [1.1e-5, 3.2e-5], illustrative ε ≈ 1.9e-5 |

**Reading.**
- Under the existing support rule (bound ≤ T/10), F5 with a per-quantity normaliser is very likely **not decidable at double precision** for:
  - the slow-phase-speed |Ω_e|Δt = 10 GC classes;
  - the pol-OFF E-only ion velocity;
  - unless the Phase-2/3 floor is lower than the v3 floor.
- Some lower-frequency examples leave room in this partial calculation. The full joint feasibility calculation determines their status.
- This result, from prior evidence, is the reason the plan includes decision D18 and floor-reduction options (§10). It does not decide anything for v4.

---

## 9. Decision D18 — the form of F5 in v4 (user decision, before the v4 freeze)

**Decided 2026-11-30: option (a).** The user accepted the recommendation below ("accept recommendations for D38-D41 and D18"; record in `PHASE3_DESIGN.md` §12). F5 stays per quantity, with an a-priori bound under the support rule 10. Options (b) and (c) are not used. A case whose amplitude window is empty is declared undecidable before the run and is excluded only with the user's approval (§8).

| Option | Definition | What it changes | Effect (from §8.5, illustrative) | Assessment |
|---|---|---|---|---|
| **(a)** per-quantity F5, support rule 10 | unchanged F5; a-priori bound with ε_min from §8.1 | nothing in the criteria; adds an F5 bound under the existing support rule | slow-wave w10 classes and pol-OFF E-only likely undecidable → listed a priori; exclusion needs approval | **Recommended.** It weakens no criterion. It turns v3-type FAILs into a-priori "not decidable" statements wherever the floor makes F5 meaningless |
| (b) per-quantity F5, support factor 3 for F5 only | ε_min uses T5/3 instead of T5/10 | the support rule, for F5 only | w10 windows may open narrowly (r10 k0.1 w10: ε_min 2.3e-5 against ε_max ≈ 3.2e-5) | a rule change; the margin against the floor model drops to 3×. Needs explicit approval |
| (c) energy-norm structural criterion | F5_W = max_n ‖y_n‖_W / ‖X_n‖_W ≤ 1e-6, where y is the non-uniform part of the full state (fields and particles) and W is the oracle energy (README §4); the per-quantity values are reported | the F5 criterion | weighs E and B consistently, by their energy; E noise in a slow wave no longer meets a small normaliser. pol-OFF E-only is normalised by the total state | physically consistent (the same norm as F3 and S2), but it **relaxes** the check for weakly excited quantities, and it is proposed after a FAIL. Needs explicit approval; not recommended as the first option |

The v3 FAIL stays on record under every option.

---

## 10. Floor-reduction options (only if D shows that too many classes are undecidable)

None of these is proposed for implementation now. Each would need its own decision.

| Option | Kind | Applies if | Cost and risk |
|---|---|---|---|
| R1 Shorter runs (smaller N), keeping ≥ 10 periods | fixture | the floor grows ∝ N^p | F1 and F2 lose resolution; N is set by the period count and cannot drop much |
| R2 Per-class amplitude only (no other change) | fixture | already in §8 | none beyond §8 |
| R3 Store the perturbation δB = B − B0 separately from the background | **production** change (field storage) | H1 identified | large change to every B consumer; not justified by production needs, where physical amplitudes are ≫ 1e-6 |
| R4 Positions relative to the block origin | **production** change (particle storage) | H2 identified | very large change; not justified by production needs |
| R5 Accept undecidability | decision | always | the listed classes stay NOT VERIFIED for F5 only, while every other criterion is evaluated |

Recommendation: R2 together with D18(a) and R5 for what remains. R3 and R4 are documented as findings, not proposed.

---

## 11. Work package E — the v4 definition (what changes relative to v3)

| Item | v4 | v3 |
|---|---|---|
| Solver | Phase-3 preconditioner (§3c; **OPEN-E1**: name, settings and the API value of `LinearSolverPreconditioner`), restarts and iteration budget from a pre-run model of the preconditioned full-grid system, `ResidualPolicy` Error | None, 1000 × 4, Error |
| τ rule | retain v3 §14.3 and τ ≥ τ0 = 1e-13, with the original-system residual certified and its forward-error gain bounded. Use the preconditioned system for convergence sizing | §14.3 |
| Amplitudes | per case, ε* of §8.3; L1 pairs unchanged | 5e-6 at \|Ω_e\|Δt ≥ 10, else 2e-5 |
| F5 | per D18, with an a-priori bound and the support rule | no bound |
| Bounds | F1, F3, F4 and S2 recomputed with the C2 re-derived on the Phase-3 source; support rule unchanged | v3 §14.5 |
| Non-convergence | **ERROR inside the gate** (no exclusion) | excluded (§14.13, a Phase-1-only rule) |
| A-priori undecidable cases | listed before the run; excluded only with user approval | none were declared |
| Minimum coverage | every acceptance case of README §6.1, in NORM and SI, at its ε*, plus both FO controls and the np-4 repeats. A missing or ERROR run makes the gate ERROR (unless excluded with approval under §8.4) | the \|Ω_e\|Δt ≤ 1 runs plus one FO control |
| Thresholds, criteria F1–F7, B1, S1–S3, L1, case grid, step counts, oracles A and B, predecessor rule | **unchanged** | — |
| G1 | reported, not gated | same |

---

## 12. Test specification draft (AGENTS.md format; frozen into README "definition v4")

| Field | Content |
|---|---|
| ID / name | GCV-06 (provisional), definition v4: parallel whistler with implicit GC electrons |
| Purpose | Verify the self-consistent coupling of implicit GC electrons (with polarization) and FO ions to the ECSIM solve for the k ∥ B0 transverse mode, on the gated Phase-3 source, with every acceptance case solver-converged and F5 decidable a priori |
| Production capability | ECSIM with GC electrons in the mass matrix (Phases 1–2), Phase-3 solver control and preconditioner, periodic box |
| Production entry points | `PIC::TimeStep()` → `ECSIM::TimeStep` (`UpdateJMassMatrix` → non-AVX `ProcessCell` GC branch; `UpdateRhs`; `SolveControlled`; `UpdateB`; `UpdateE`); `Mover_ECSIM_Implicit`; `Lapenta2017` (README §2) |
| Configuration | `input/test/gc-whistler-{norm,si}.input` (unchanged); run-time `gcv06.params` from `gcv06_oracle.py make-case --definition v4`; solver settings per §11 (OPEN-E1); Phase-2/3 switches (2b ∂b/∂t, 2d Eⁿ buffer, 3a GL correction) declared ON/OFF in the v4 README (**OPEN-E2**) |
| Inputs | the declared case parameters (README §5, §6); ε* per §8; the calibration tables (§7) with hashes |
| Independent oracle | A: exact one-step propagator of the k mode (README §4). B: continuum cold-plasma dispersion. Floor certificate: deterministic observable and denominator enclosures on the full coupled step (§6). Store the calibration fits and Monte Carlo predictions separately |
| Units | code units of each build; NORM and SI as README §4–5 |
| Frame / time | box Cartesian frame; row n = state after n calls of `PIC::TimeStep()` |
| Deterministic controls | quiet start, no random numbers, `ForceRepeatableSimulationPath=on`. Monte Carlo seeds of the floor model are declared. np 1 plus np-4 repeats. OMP_NUM_THREADS = 1 |
| Procedure | 1. Freeze thresholds, scope, model, calibration cases/realizations, selector and exclusion procedure. 2. Record provenance, run V1–V18, build NORM/SI. 3. Run declared calibration, archive results. 4. Compute and hash the joint windows, exact ε*, exclusions/decisions and acceptance membership on the same source. 5. Run untouched acceptance cases and archive every result. |
| Metrics | F1–F7, B1, S1–S3, L1 (README §8); F5 per D18; G1 (information); solver reports; D1–D6 (information) |
| Acceptance criteria | every applicable criterion PASS at the unchanged thresholds on every gate member; every gate member converged; the bounds meet the support rule |
| Expected PASS result | F1 ≤ ~1e-10; F3, F4 and S2 below their bounds; F5 below its a-priori bound by construction where the floor model holds; NORM vs SI and np 1 vs np 4 at round-off |
| Expected failure modes | Non-convergence gives ERROR. A measured F5 above T5 is FAIL. If the measurement exceeds its certified envelope, also record a certificate/model ERROR and withhold qualification, even when F5 is below T5. Preserve both results. |
| Required data / hashes | none external. Calibration and window JSON hashed in the README |
| Predecessor gates | GCV-05 on the Phase-3 source (gate scope declared for that campaign); GCV-11 v3; periodic GCV-25; GCV-02, GCV-17, GCV-19 (the Phase-2 operator changes) |
| Artifacts | `test_output/gc_pic/GCV-06/<UTC>_v4calib/`, `…/<UTC>_v4/` with the README §10 layout plus `calibration.json`, `window.json`, `gcv06_v4diag.dat`, `floor_model.json` |
| Status semantics | PASS, FAIL, ERROR and SKIPPED as in README §9. Calibration runs: COMPLETE or ERROR only. Undecidable cases: ERROR, excluded only with user approval. Formal status = measured status only if the predecessors are PASS on the same source; otherwise SKIPPED / NOT QUALIFIED |

---

## 13. Tools and files (v4)

| File | Change |
|---|---|
| `test/srcGCWhistler/main.cpp` | D1–D6 diagnostics under `-D_GCV06_V4_DIAG_`; Phase-3 solver settings via the production settings object; v3 behaviour byte-identical without the flag |
| `oracle/gcv06_oracle.py` | `--definition v4`, `v4calib`; `full_grid_propagator`; sets `v4_calib`, `v4`; self-tests V14–V18; per-case ε* from `window.json` |
| `oracle/gcv06_v4_floor_model.py` (new) | finite-time gain, numerator and denominator enclosures, diagnostic rounding distributions and tables |
| `oracle/gcv06_v4_window.py` (new) | §8 window and decidability list from the model and calibration JSON |
| `oracle/gcv06_check.py` | v4 criteria (F5 per D18 with its bound); calibration status COMPLETE/ERROR; no non-convergence exclusion |
| `oracle/gcv06_summary.py` | v4 gate (§11); a-priori exclusions only from the approved list |
| `run_gcv06.sh` | `GCV06_DEFINITION=v4calib` and `v4` |
| `README.md` | new sections: calibration specification and selection algorithm frozen before calibration, development evidence, calibration result, windows and acceptance membership frozen before acceptance, v4 results. Sections 1–17 unchanged |
| `V4_FREEZE_SHA256.txt` (new) | hashes of every test file at the v4 freeze |

---

## 14. Schedule, dependencies, effort (planning estimates only)

| Step | Depends on | Effort (agent-days) | Compute |
|---|---|---|---|
| A identification (development) | none (any source) | 1–2 | ~2 h |
| B floor model and self-tests | A | 2–3 | minutes to hours (Monte Carlo) |
| C calibration | the gated Phase-3 source (Phase-2 gates, §3c preconditioner, GCV-11, GCV-05) | 1–2 | 15–20 h (or 10–14 h reduced) |
| D window and decidability list | C | 0.5 | minutes |
| Decisions on a-priori exclusions and remaining open items | D | — | — |
| E freeze | the decisions | 0.5 | — |
| F campaign, check, report | E | 1–2 | ~10 h |
| **Total** | | **6–10** (the roadmap §7.5 row is updated) | |

A and B can run early in Phase 2 as development work. That reduces the risk that the §8.5 reading holds on the final source.

---

## 15. Risks

| Risk | Effect | Mitigation |
|---|---|---|
| The floor mechanism stays unidentified | the model cannot be validated | bound all remaining sources or classify the case as undecidable (§7.4) |
| The windows are empty for many classes | many a-priori undecidable cases | D18 options; R5; the user decides on exclusions |
| The Phase-3 preconditioner does not converge at \|Ω_e\|Δt = 100 | ERROR inside the gate | blocks GCV-06 v4 and the D1 guard removal (roadmap §1.4); the §3c design is revisited |
| A Phase-2/3 change adds a non-uniform source (H6, or the 2d buffer) | the floor rises | D1–D6 attribute it; it is fixed in production if it is a defect |
| Calibration and acceptance amplitudes coincide | an acceptance result is seen early | §7.3 rule (ε* off the grid) |
| The mass-matrix buffers are not readable (D4) | weaker attribution between H3 and H4 | D3 (RHS) is enough to separate the before-solve sources from H5 |

---

## 16. Open items (to be settled before the v4 freeze)

| ID | Item | Owner |
|---|---|---|
| OPEN-A1 | Read-only accessibility of the corner Ĵ and mass-matrix buffers for D4 | implementer (code reading) |
| OPEN-C1 | Full or reduced calibration set | user |
| OPEN-C2 | SWMF GMRES behaviour at b = 0 (C-null) | implementer (Phase-3 source) |
| OPEN-E1 | Phase-3 preconditioner: name, settings, budget | Phase 3 §3c |
| OPEN-E2 | ON/OFF of 2b ∂b/∂t, 2d Eⁿ buffer and 3a GL correction in this fixture | Phase 2/3 designs; user |
| D18 | Decided 2026-11-30, per-quantity (a), support factor ten. Individual exclusions still need approval. | user |
| — | Approval of each a-priori undecidable exclusion (§8.4) | user |

---

## 17. Records
- The v3 results, including the FAIL, are kept unchanged in `test_output/gc_pic/GCV-06/20261128T094702Z/` (v3) and `…/20261128T095627Z/` (v3b).
- Every v4 artifact goes into a new folder. Nothing is overwritten.
- This plan is referenced from `PHASES_2_5_ROADMAP.md` §3e, `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` §17 and `test/srcGCWhistler/README.md` §17.
