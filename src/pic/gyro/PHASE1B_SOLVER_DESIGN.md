# Phase 1b: ECSIM linear-solver robustness (closing GCV-05/06)

| Item | Value |
|---|---|
| Date | 2026-11-28 |
| Approval | The user chose option (a): pull the minimal solver work into Phase 1, using multiple agents |
| Why | GCV-05 and GCV-06 are not PASS. In both, the cause is the ECSIM GMRES (findings F9 and F22): no preconditioner, no restart, a zero initial guess, a 200-iteration cap, and a reported residual that may not be the true one. GCV-06 showed that unconverged solves seed growing modes (proposal §15) |
| Hard constraint | **Defaults reproduce the current behaviour bit for bit.** Every new feature is opt-in. The true-residual evaluation is read-only. The 24 nightly ECSIM tests must stay PASS and byte-identical to the 2026-11-27 baseline, without changing any gate |

## 1. Current path (to be confirmed by the implementer)

- `ECSIM::TimeStep` → `Solver->Solve(...)`.
- The call goes through `srcInterface/LinearSystemCornerNode.h` (≈ l. 3255–3370) to `linear_solver_wrapper("GMRES", &Tol, &nMaxIter, ..., Rhs_I, Sol_I, &PrecondParam=0, NULL, &lTest)`, part of the SWMF share library.
- The unknown is x = E_conv·ΔE.
- `Tol` and `nMaxIter` come from `PIC::CPLR::FLUID::EFieldTol` (1e-6) and `EFieldIter` (200) (`pic_fluid.cpp:48–49`).
- The initial guess is zero.
- The matrix-vector product is AMPS's own callback.

**The SWMF share library (`share/`) is not modified.** All new logic lives on the AMPS side.

## 2. Features (all AMPS-side)

1. **True residual (F22), always computed and read-only.**
   - After each solve, compute r = b − A x with one extra AMPS matvec, and the relative residual ρ = ‖r‖₂/‖b‖₂, using MPI-global norms.
   - Store ρ, the number of GMRES calls and the status in `ECSIM::LinearSolverReport` (last solve), plus run-level maxima.
   - Policy `ECSIM::LinearSolverSettings::ResidualPolicy`:
     - `Report` (default): store only, nothing printed;
     - `Warn`: print once per step when ρ > Tol;
     - `Error`: exit when ρ > Tol after all restarts.
   - The default must not change x or the stdout content compared by tests.
2. **Restart by iterative refinement.**
   - Setting `MaxRestarts`, default 0, which is the current behaviour.
   - If ρ > Tol and restarts remain: solve A δ = r with the same GMRES call (zero guess for δ), set x ← x + δ, recompute ρ, and repeat.
   - The total GMRES iterations are reported.
3. **Block-Jacobi right preconditioner.**
   - Setting `Preconditioner`: `None` (default), `BlockJacobiMass`, or `BlockJacobiFull` (diagnostic only).
   - `BlockJacobiMass`: P is the per-corner 3×3 block I + 4πθΔt·M_cc (the self block of the mass-matrix term, scaled exactly as in the matrix rows). This was the P0 that helped in dense plasma (`proposal_checks/roadmap_checks/preconditioner_spectrum.out.txt`).
   - `BlockJacobiFull`: also adds the curl-curl diagonal. It did not help in the replica, so it is diagnostic only.
   - Right preconditioning: GMRES solves A P⁻¹ y = b, then x = P⁻¹ y. The residual GMRES minimizes is the true residual of x, so Tol keeps its meaning.
   - P⁻¹ is recomputed whenever the matrix is updated, with an explicit inversion of each 3×3 block. A singular block exits.
   - It must be correct under MPI. Rows are owned per corner; ghost and shared corners must use the owner's block consistently.
4. **Settings and recording.**
   - `ECSIM::LinearSolverSettings` holds Tol, MaxIterPerCall, MaxRestarts, Preconditioner and ResidualPolicy. Tol and MaxIterPerCall default to the current values.
   - It is settable from drivers. Optionally also from the input file, in which case document the keys.
   - The values are printed once at initialization when they differ from the defaults.

## 3. Verification (gates; acceptance frozen in each test README before its first run)

| Gate | What | Acceptance |
|---|---|---|
| Regression | The 24 nightly ECSIM tests with defaults | All PASS; byte-identical outputs vs baseline (22 deterministic tests) |
| GCV-11 (new, provisional) | Solver control on production ECSIM systems | (i) The reported ρ equals an independent recomputation, using the stored matrix rows in a thin adapter, to 1e-12 relative. (ii) With restarts, ρ ≤ Tol is reached or the solve is classified ERROR, never silent. (iii) The preconditioned solution equals the unpreconditioned one within the error bound implied by Tol and κ. (iv) Defaults give bit-identical x to the current code |
| GCV-05 v3 | Re-run with BlockJacobiMass + restarts. τ rule declared a priori from the conditioning | **Thresholds unchanged.** Cases that remain undecidable are reported as ERROR. Changing a threshold needs explicit user approval |
| GCV-06 v3 | Re-run with BlockJacobiMass + restarts. Amplitude ε ≤ 5e-6 for Ω_eΔt ≥ 10, a fixture change, so that the O(ε²) term stays below the frozen F3 bound. τ rule a priori | **Thresholds unchanged** |
| GCV-01, GCV-03a, GCV-04, K1, registry | Re-run on the final source | PASS |

## 4. File ownership

| Package | Owns |
|---|---|
| IMPL-S | `srcInterface/LinearSystemCornerNode.h`, the solve call site and settings in `src/pic/pic_field_solver_ecsim.cpp`, declarations in `src/pic/pic.h` |
| Test agents | Only their own `test/` directories and READMEs, and `input/test/` |
| Lead | This document; the regression |

## 5. User decision, 2026-11-28: GCV-05 C4 gate scope

The GCV-05 v3 a-priori budget (README §21) shows that at ω_peΔt ≈ 100 (C4) the pointwise accuracy checks A1, A2, A4 and A5 cannot be decided at double precision. The reachable true residual is limited by round-off of the residual evaluation (~50·ε·κ_res), and it gives budgets of 1.1–2.7e-8 against the 1e-8 thresholds.

The user chose: **keep all thresholds.**
- C4's undecidable accuracy checks are recorded as ERROR (not decidable at double precision) and are **excluded from the Phase-1 gate**.
- The GCV-05 gate is C1–C3 in full, plus at C4 the GCV-03 consistency and every C4 criterion that the budget shows to be decidable.
- GCV-06's predecessor rule uses the GCV-05 gate status under this scope.
- The scope is declared in both test READMEs before the v3 runs.

## 6. User decision, 2026-11-28: GCV-06 v3 gate scope

GCV-06 v3's pre-run GMRES model predicts that the curl-curl-dominated cases will not converge within the declared budget, even with restarts. These are all |Ω_e|Δt = 100 runs, some |Ω_e|Δt = 10 runs, and FO r100 k0.1 w10. Converging them needs a multigrid-class preconditioner (Phase 3, D9).

The user chose:
- **Run all cases; thresholds unchanged.**
- A run stopped by non-convergence is ERROR, "not decidable without a Phase-3 preconditioner", and is **excluded from the Phase-1 gate**.
- The gate is every run whose solves all converge, and every included criterion must PASS.
- **Minimum coverage:** every |Ω_e|Δt ≤ 1 acceptance case, plus the FO controls whose solves converge. If any of these does not converge, the gate is ERROR.
- Declared in the GCV-06 README §14.13 before the runs. Every exclusion is reported.

## 7. User decision, 2026-11-28: GCV-11 check (iv) at np > 1

Campaign 20261128T094305Z FAILed (iv) at np 4 only. The frozen ordered-stdout rule is sensitive to the nondeterministic interleaving of startup lines from different ranks: the same executable gave 4 orders in 6 runs. The line multiset, the GMRES sequence, state hashes, records and dumps were all identical.

The user approved a **v2 rule for np > 1**, declared before the re-run:
- stdout compared as a line multiset, plus the exact rank-0 line sequence;
- all hashes and dumps still byte-identical.

The np-1 rule is unchanged, and the v1 FAIL stays on record.

## 8. Results (2026-11-28)

The full report is in `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` §16.

| Gate | Result |
|---|---|
| Regression | 24/24 PASS; 22 byte-identical |
| GCV-11 | v2 PASS. v1 FAIL on (iv) at np 4, kept on record |
| GCV-05 v3 | Phase-1 gate PASS, 168/168 included items. The 24 C4 accuracy items are ERROR, excluded per §5 |
| GCV-06 v3 | Gate FAIL: 26 PASS and 4 FAIL, all on F5 (diagnosis in proposal §16.3). 16 non-converged runs are ERROR, excluded per §6. v3b (BlockJacobiMass) is worse than no preconditioner on this fixture |
| GCV-01, GCV-03a, K1, registry | PASS |
| GCV-04 | 13/13 PASS in NORM and SI; trajectories byte-identical to the R1 campaign |

## 9. User decision, 2026-11-28: Phase 1 closed

- Phase 1, with 1b, is closed. The GCV-06 v3 FAIL stays on record.
- The F5 redesign and the GCV-06 re-run (v4) move to Phase 3: `PHASES_2_5_ROADMAP.md` §3e.
- The preconditioner effective at |Ω_e|Δt ≥ 10 is now required, not conditional (§3c there).

