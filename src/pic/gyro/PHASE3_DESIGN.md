# Phase 3 design: field-solve robustness and charge

| Item | Value |
|---|---|
| Revision | 2026-12-01, after review against AMPS `d9f55e4`. Original inventory and replica results dated 2026-11-30. |
| Status | **Revised design, pending qualification.** D38–D41 and D18 were accepted on 2026-11-30 (§12). D39 and D40 are provisional until G-3a. Freeze the proposed tests before scoring. Formal Phase 3 requires Phase-2 qualification and user go-ahead. Section 2.2 names the analytical work that may start earlier. |
| Parents | `PHASES_2_5_ROADMAP.md` §3 (3a–3e, the §3d cards), §1.3, §1.4, §7, §8; `PHASE2_DESIGN.md` §12 (effect on Phase 3), §9.5 (D29), §13 (D36, D37); `GCV06_V4_PLAN.md`; `PHASE1B_SOLVER_DESIGN.md`; `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` (F8, F9, F10, D9, §8 cards) |
| Source basis | The original inventory and its unqualified line numbers refer to `6f3fb72`. The review checked the residual in `LinearSystemCornerNode.h::SolveControlled`, ECSIM compact stencils and Poisson RHS, and the exchange → owner → boundary → correction → deposit order in `pic_time_step.cpp` on `d9f55e4`. Repeat the inventory on the qualification revision. |
| Numerical support | Analytical and replica checks in Appendix A. The periodic development replay uses linked assembled rows. [Current results](STATUS.md#phase-3-development) |
| Labels | The roadmap uses the provisional GCV labels, including GCV-25 for preconditioner qualification. |
| Rule | Anything not established is an **open item (O3-n)** or a **user decision (D-n)**. Durations are planning estimates. Every a-priori bound must be ≤ threshold/10 (the project support rule); otherwise the item is ERROR "not decidable", declared before the run |

---

## 0. Summary

**What Phase 3 delivers.** The roadmap's goal is a model that is "charge-controlled and solver-controlled at production resolution". Three Phase-3 gates are also conditions for removing the D1 guard (roadmap §1.4): GCV-11, GCV-14 and GCV-06 v4.

**Work items** (§2):

| WI | Roadmap | Content | Gate |
|---|---|---|---|
| P3-WI-1 | 3b | finish solver control: certification of the declared residual tolerance, a production solver record, control of the Poisson solve | GCV-11 v3 |
| P3-WI-2 | 3a | Gauss's law, measurement stage: one unit contract, the residual, the per-species continuity defect, the existing D29 path-sum identity; no particle is moved | GCV-14 M |
| P3-WI-3 | 3a | Gauss correction with GC markers, standalone boundaries; derivation gate G-3a first | GCV-14 C |
| P3-WI-4 | 3c | preconditioner selection on production matrices; derivation gate G-3c | the candidate per class (route fixed by D38) |
| P3-WI-5 | 3c | preconditioner implementation | GCV-25, GCV-11 v3 counts |
| P3-WI-6 | 3e | GCV-06 v4 (`GCV06_V4_PLAN.md`) | GCV-06 v4 |
| P3-WI-7 | 3d | physics cards: lower hybrid, ion acoustic, thermal noise | GCV-07, GCV-09, GCV-08 |
| P3-WI-8 | 3d | c_sim sensitivity (GCV-13 part B); **deferred** (D41), not part of Phase 3 unless an application asks | GCV-13 B |

**Main findings of this design** (full list §11):
- **The existing Gauss correction would move GC markers today, unchecked** (P3-F1). It displaces species 0 and never asks what species 0 is. Only two unrelated guards stand in the way.
- **It runs after every validity check Phase 2 and Phase 5 add, and before the deposit** (P3-F2). A marker validated at its injection endpoint, or a parent kept after a refused conversion, can be displaced by up to 0.1 cell before the deposit reads the fields. It also deletes a marker whose corrected position has no block, without any record.
- **Residual evaluation has a rounding uncertainty** (P3-F12). A backward-stable solver produced residuals of 1.2–4.1 times the scale uF on 18 replica systems. Section 3.2 gives the certificate for an individual production solve.
- **Dense-plasma iteration estimates depend on particle loading** (P3-F11). With identical Moon solar-wind parameters the mass-block preconditioner takes 18 applications for a lumped response, 111 for the ensemble-mean consistent CIC response and exhausts 2000 for a centred quiet lattice. G-3c evaluates the periodic reference inverse first using the whistler’s actual loading.
- **Two structural facts for the preconditioner design.** The vacuum operator is inverted exactly by scalar screened-Poisson solves (P3-F10). The curl-curl operator is blind to the constant mode and 46 of the other 4095 Fourier modes on the periodic 16³ grid, so a gradient-space correction alone cannot complete a multigrid smoother (P3-F9).
- **Ion acoustic at T_e/T_i = 1 is damped by 1/e in 0.37 periods** (P3-F14). A 5 % frequency and damping measurement there is unlikely to be decidable; the card must establish that before the run.

**Decisions** (§12), all accepted on 2026-11-30 as recommended: D38, two preconditioner classes with the periodic one first; D39, the Gauss correction displaces the ions when the electrons are guiding centres (provisional, final at G-3a); D40, the present boundary-cell treatment of the correction potential (provisional, final at G-3a); D41, GCV-13 part B deferred; D18, the per-quantity form (a) of the GCV-06 criterion F5.

**Effort.** 21–38 agent-days without the deferred P3-WI-8 (§2.3), from the initial work estimates. Re-estimate after G-3a and G-3c. The spread comes from the preconditioner route.

---

## 1. Starting point, constraints, conventions

### 1.1 Entry conditions
The merged field-solver Table baseline passed 26/26. Phase 2 is still experimental. GCV-10, GCV-12/SLAB-EQ, general lag coverage, the complete GCV-19 and GCV-22(b) are among the outstanding prerequisites. Check the class-specific status and the independent verification before a formal run. [Phase-2 status](STATUS.md) · [Merge baseline](../../test/STATUS.md)

- Formal entry requires Phase-2 closure: its gates PASS on one source (GCV-02, GCV-10, GCV-12, GCV-17, GCV-19, GCV-22, and GCV-24 for the multi-rank bounded class), with the P2-F9 fix (D28) in.
- From Phase 2, Phase 3 uses:
  - the single charge/mass conversion of WI-2 (F15), which the Gauss path needs;
  - the E^n snapshot of WI-1 and the S₂ pair of WI-3, which change the discrete operator and its rounding (GCV-06 v4);
  - the injection hooks of WI-7 and the owner hook of D36, whose order relative to the Gauss correction matters (§4.3);
  - the persistent marker identifier of D37, for per-marker records.
- Solver control from Phase 1b is in production (§3.1): true residual, restart by iterative refinement, residual policy, `BlockJacobiMass`.

### 1.2 Constraints (standing)
- `share/` (SWMF) is not modified. The GMRES there is used as it is.
- A new feature is off by default, and the default results stay bit-identical. Each work item states its bit-identity argument and the regression of roadmap §7.2 checks it.
- Tests exercise production paths. A test adapter is thin; an oracle is independent.
- Uniform meshes only. ECSIM on refined meshes is not qualified (C-AMR), and `ComputeNetCharge` has the F28 indexing defect. Phase 3 adds typed exits where it relies on uniformity.

### 1.3 Time levels and call order relevant to Phase 3
One `PIC::TimeStep()` (`pic_time_step.cpp` l.519–667). Row numbers are those of `PHASE2_DESIGN.md` §1.2, which has the full table; 10a and 11a/11b mark positions inside its rows 10 and 11:

| Row | Call | Phase-3 relevance |
|---|---|---|
| 6 | `UpdateRhs`, `UpdateMatrixNonZeroCoefficients`, `SolveFieldLinearSystem` | 3b, 3c |
| 8–9 | `UpdateB`, `UpdateE` → E^{n+1} | Gauss residual uses E^{n+1} |
| 10 | `MoveParticles` → X^{n+3/2} | |
| 10a | injection callback (WI-7), Phase-5 conversion | |
| 11 | `ExchangeParticleData`; D36 owner hook; `setParticle_BC` | |
| **11a** | **`divECorrection()`** (l.609–610), when `DoDivECorrection` | 3a |
| 11b | periodic particle exchange | |
| 12 | `UpdateJMassMatrix` (deposit) | reads the positions the correction left |

### 1.4 Conventions common to every Phase-3 card
As `PHASE2_DESIGN.md` §1.4: NORM and SI builds from one physical fixture; np 1 and np 4 where the decomposition matters; `ForceRepeatableSimulationPath=on` and the seed recorded; artifacts under `test_output/gc_pic/<card>/<UTC>/` with `result.json`, `run_manifest.json`, the input snapshot, the build identity and the tree diff; status PASS / FAIL / ERROR / SKIPPED as AGENTS.md defines them; a card is registered for the nightly run after its first PASS (D13).

---

## 2. Work items, order, dependencies, effort

### 2.1 Order and dependencies

```
Phase 2 closed
 ├─► P3-WI-1 solver control ──► GCV-11 v3 ───────────────┐
 ├─► P3-WI-4 preconditioner selection (G-3c, route D38) ─► P3-WI-5 ─► GCV-25 ─┤
 │                                                                         ├─► P3-WI-6 GCV-06 v4
 ├─► P3-WI-2 Gauss measurement + GCV-11 v3 residual capture ─► GCV-14 M ─► G-3a (confirms D39, D40) ─► P3-WI-3 ─► GCV-14 C
 │                                                              (decides the 3a switch of GCV-06 v4)
 └─► P3-WI-7 physics cards (GCV-07 after GCV-06 v4, GCV-05 and its fixture-specific solver pilot (§7.1); GCV-09 after GCV-05; GCV-08 after GCV-10 and GCV-14 M, also C for correction ON)
     P3-WI-8 GCV-13 B deferred (D41)
```

**Critical path to the D1 guard.** P3-WI-4 → P3-WI-5 → P3-WI-6. GCV-06 v4 needs a preconditioner that works at |Ω_e|Δt ≥ 10; 16 of the 46 gate-relevant v3 runs did not converge (`GCV06_V4_PLAN.md` §1).

### 2.2 What may start before Phase 2 closes
None of these changes production results, and each is labelled development information until it is repeated on the Phase-3 source:
- P3-WI-4 stage 1 (the evaluation harness and the literature check);
- the G-3a derivations of P3-WI-2 and P3-WI-3;
- the oracles of P3-WI-7;
- work packages A and B of `GCV06_V4_PLAN.md` (the plan already says so).

### 2.3 Effort (initial planning estimates, agent-days, including tests)

| WI | Estimate | Earlier roadmap estimate (2026-11-30) |
|---|---|---|
| P3-WI-1 | 1–1.5 | 0.5–1 |
| P3-WI-2 | 2–3 | 4–6 for 3a together |
| P3-WI-3 | 3–4 | |
| P3-WI-4 | 2–3 | 5–10 for 3c together |
| P3-WI-5 | 3–10, by route (§5.5) | |
| P3-WI-6 | 6–10, plus 25–30 h of compute | 6–10 |
| P3-WI-7 | 4–6 | 4–6 with GCV-13 |
| P3-WI-8 | deferred (D41); 1–2 if requested later | |
| **Total** | **21–38** without P3-WI-8 | 19.5–33 |

---

## 3. P3-WI-1: solver control (roadmap 3b)

### 3.1 Inventory of what exists
- **Operator.** A = I + (θcΔt)² curl_h curl_h + 4πθΔt M, unknown x = E_conv(E^{n+θ} − E^n), 81 entries per row (27 corners × 3 components), non-symmetric (`pic_field_solver_ecsim.cpp` l.7076–7080, l.6774–6789).
- **GMRES.** The SWMF `gmres` through `linear_solver_wrapper` (`LinearSystemCornerNode.h` l.3738), no preconditioner of the wrapper, zero initial guess, relative stopping test on the Arnoldi estimate.
  - `nKrylovVector = MaxMatvec` (`linear_solver_wrapper.f90` l.138–142), so there is **no restart inside a call**: a call of n iterations stores n Krylov vectors (P3-F13).
  - Defaults `EFieldTol = 1e-6`, `EFieldIter = 200` (`pic_fluid.cpp` l.48–49).
- **Phase 1b** (`SolveControlled`, `LinearSystemCornerNode.h` l.3618–3834): true residual ρ = ‖b − Ax‖₂/‖b‖₂ after each call; restart by iterative refinement; `ResidualPolicy` Report / Warn / Error; right-preconditioned block Jacobi with `BlockJacobiMass` (P_c = I + (4πθΔt M)_cc) or `BlockJacobiFull`; `LinearSolverReport` in memory.
- **Settings** are an API only (`ECSIM::LinearSolverSettings`); the only input keyword is the FLUID coupler's `#EFIELDSOLVER`.
- **What is missing against the roadmap:**
  - certification of the recomputed residual on supported backends;
  - any record outside test drivers: no production code writes `LinearSolverReport` anywhere, although roadmap §3b asks for it "in the run manifest";
  - any control of the Poisson solve of the Gauss correction: tolerance 1e-2 hard-coded, no true residual (`pic_field_solver_ecsim.cpp` l.5065–5068; P3-F6).
- **GCV-11** (`test/srcECSIMSolverControl`, v2 PASS) qualifies the correctness of the control on three periodic systems. It does not contain the scans or the density hole of the roadmap card, non-periodic boundaries or the Poisson solve (its README §12).

### 3.2 Certifying the residual of the original assembled system

For the represented matrix, RHS and returned solution, set r = b − A x̂. Under round-to-nearest arithmetic without exceptional underflow or overflow, a row dot product and subtraction satisfy

```
|r̂_i − r_i| ≤ γ_{m+2} (Σ_j |A_ij| |x̂_j| + |b_i|),    γ_k = ku/(1−ku).
```

This ordinary bound is a cost and conditioning diagnostic. It can exceed τ even if r vanishes. Use a compensated Dot2 evaluation for the first certifying stage, including bᵢ in the same dot product as the −Aᵢⱼx̂ⱼ terms. For n = m + 1, Dot2 bounds the row error by u|rᵢ| + γₙ²(Σⱼ |Aᵢⱼ||x̂ⱼ| + |bᵢ|) in its proved rounding range. Use the actual row length, evaluation order, boundary rows and halo values, including all RHS contributions. Read the returned solver unknown x̂ directly after undoing right preconditioning, in the units of b. Reconstruction from stored field levels changes that unknown. [Residual certificate and implementation options](PHASE3_COMPLETION_PROPOSAL.md#62-use-a-two-stage-residual-certificate-and-retain-signed-components)

1. Enclose each |rᵢ| from the compensated result by solving the row inequality for |rᵢ|. Enclose the exact norm ‖b − A x̂‖₂ in [L,U] including row errors, norm evaluation, MPI reduction and final endpoint rounding. Enclose ‖b‖₂ in [Bₗ,Bᵤ]. With Bₗ > 0, enclose the relative residual by [L/Bᵤ, U/Bₗ] using outward rounding. Scale norms safely and document the arithmetic for each supported backend.
2. Upper endpoint ≤ τ certifies the solve. Lower endpoint > τ establishes non-convergence and uses the declared restart/error policy. On overlap, independently re-evaluate the same represented system at higher precision with a verified enclosure. If overlap persists, report a typed uncertified result (ERROR for a gated run). A budget check cannot raise τ. Non-finite operands or unsupported arithmetic cannot yield a certificate.
3. Test b = 0 by checking its entries. Follow the production convention of zero relative residual for exactly zero r and infinity for nonzero r. If exact zero cannot be distinguished from a tiny nonzero residual, refine or report uncertified. Record this branch without a relative division.
4. A forward-error claim additionally requires a bound on the inverse of the **original** operator in the specified norm, since ‖x̂ − x‖ ≤ ‖A⁻¹‖ ‖r‖. For a singular Poisson problem use its compatible gauge-fixed subspace (§4.5).

The 18 model solves in Appendix A illustrate scaling. The certificate uses the actual x̂ and τ for each solve.

### 3.3 Production record
- A read-only writer of `LinearSolverReport`: one line per solve to a named file on rank 0 (step, status, Tol, ρ per call, iterations, restarts, preconditioner, measured residual, both enclosure endpoints, arithmetic/precision, certification status), and the run totals at the end. Off by default.
- The same writer serves the Poisson solve once it reports (§3.4). For GCV-14 capture the final signed E-solve residual vector on the owned corner rows before its workspace is reused. A scalar residual norm cannot supply its spatial divergence (§4.4).
- AMPS has no production run manifest; this file is the solver part of one. A general manifest is not Phase-3 work.

### 3.4 Control of the Poisson solve
- `cLinearSystemCenterNode::Solve` gets the true residual and the report of the corner-node class; the tolerance becomes a named setting with the present 1e-2 as its default.
- With the periodic null space removed (§4.4), the residual is computed on the projected system.
- Default behaviour is unchanged: the same wrapper call, the residual computed read-only.

### 3.5 Bit identity and cost
- Certification is opt-in. Use a compensated row pass, an outward bound on the absolute row sum and bounded reductions. Measure the extra work and fallback use. Keep the solved iterate intact during certification.
- Reuse the original row and halo ordering in the ordered compact view (`ordered_sparse_matvec.h`). Compile the compensated kernel under verified strict floating-point rules. Implement and qualify it first for the default CPU build. The AVX, CUDA and MPI-multithread variants need their own arithmetic review before qualification.

### 3.6 Test card GCV-11 v3 (roadmap label) — solver control, residual certification and counts

| Field | Specification |
|---|---|
| ID / name | GCV-11 v3, ECSIM residual certification and solver record |
| Purpose | Certify original-system residuals, report E and projected Poisson solves, and measure scan counts. |
| Production capability | P3-WI-1; Phase-1b solver control |
| Entry points | `PIC::TimeStep()`; `ECSIM::LinearSolverSettings`; the thin adapter of `test/srcECSIMSolverControl` |
| Configuration | the v2 fixture (8×8×32 periodic, e⁻ and H⁺) and cases a, b, c; new: scans of cΔt/h, ω_peΔt and Ω_eΔt around case c, and a density-hole case (a declared profile, GC electrons); NORM and SI; np 1 and 4 |
| Independent oracle | Exact small systems and an independent outward-rounded, higher-precision calculation on dumped rows, RHS and returned x̂. Use sufficient precision to resolve near-threshold controls. |
| Controls | A = I with exact x̂ = b and τ below the ordinary evaluation bound, a cancellation-heavy row, definite above/below τ, overlap resolvable by refinement, persistent overlap, and zero RHS with zero and nonzero r. Use prescribed candidate vectors via the production certifier for controls the zero-initial-guess solver cannot generate. Exercise both rank layouts and an independently manufactured compatible RHS on the production Poisson rows via the centre-node solver, before enabling particle relocation. |
| Metrics | Interval containment of the independent result, decision and policy outcome, file/report equality, and operator counts by case. |
| Acceptance (proposed) | Every certified result encloses the reference with upper endpoint ≤ τ. Where the original scale F is computed with nonzero RHS, cross-check it to 1e-12 relative against the independent value. Each negative or unresolved control gives its specified status. The record matches the in-memory report and all v2 criteria still pass. |
| A-priori support | Bound each supported matvec, absolute product, global norm and quotient, including the precision of the independent reference. Use exact controls to distinguish rounding uncertainty from actual failure. |
| Expected failure modes | Certifying the preconditioned system, losing cancellation or reduction error, or reporting an unresolved solve as converged. |
| Predecessors | GCV-11 v2. Record baseline scan counts in v3. Repeat counts with the new candidate in GCV-25 after v3. |
| Artifacts | `test_output/gc_pic/GCV-11/<UTC>_v3/` |
| Status semantics | AGENTS.md; counts are reported and never gate |

---

## 4. P3-WI-2 and P3-WI-3: Gauss's law with guiding-centre markers (roadmap 3a)

### 4.1 Inventory of the existing path
The calls below are in `pic_field_solver_ecsim.cpp`. The original GL-ECSIM paper describes moving particles to correct charge while holding fields and full-orbit velocities fixed. The gain and GC energy change of this discretization need their own checks. [Chen and Tóth](https://arxiv.org/abs/1808.05745)

**Sequence** (`divECorrection()`, l.5059–5078):
1. `ComputeNetCharge(true)`: the old charge is saved, the new charge is deposited from the positions after the push.
2. `ComputeDivE()`: at cell centres, from E^{n+1} at the 8 corners (l.1575–1585).
3. `SetBoundaryChargeDivE()`: charge and div E set to zero in boundary cells.
4. Poisson right-hand side (l.6793–6805), with γ = 0.51:
   ```
   rhs = ( div_h E − 4π(γ ρ_new + (1 − γ) ρ_old) ) / γ
   ```
5. GMRES on a 7-point centre Laplacian (`PoissonGetStencil`, l.674–776), tolerance 1e-2, φ = 0 in boundary cells.
6. `SetBoundaryPHI()`: boundary cells take the value of their interior neighbour.
7. `CorrectParticleLocation()` (l.5154–5408), per particle:
   ```
   if (spec != 0 || atBoundary) no change
   δx = −ε ∇φ / (4π ρ_0),   ε = 0.9,   ρ_0 = corner density of species 0 from the previous deposit × q/m
   if any |δx_i|/Δx_i > 0.1:  δx scaled to length 0.1 Δx_0
   ```
   ∇φ is a difference of centre values across the plane of the nearest corner, bilinear in the two transverse directions.
8. `ExchangeParticleData()`, then `ComputeNetCharge(false)`.

**Facts that matter for this design:**
- The net charge sums **every species at its actual position**, GC markers included. That is exactly ρ_i + ρ_markers of D29; no P_pol term exists or is added.
- Nothing in the path reads a particle velocity, v∥ or μ.
- The correction is enabled only by the FLUID coupler's `#DIVE` command, and `CheckDivECorrectionSupported` (l.668–672) stops any other coupler mode. No standalone test exists; the two tests that use it are NORM coupler runs.
- The corner species density needs `_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_` ON. The default is OFF, and then `SpeciesDataIndex` is NULL (P3-F5).

### 4.2 Findings

**P3-F1, species 0 is moved without asking what it is.** The filter is `spec != 0`. With GC electrons as species 0, the correction would set new guiding-centre positions today. Two unrelated guards prevent it: the D1 guard on GC + ECSIM, and the FLUID-only guard. `PHASE2_DESIGN.md` §9.3 says "`divECorrection` is not supported for GC species"; no code enforces that. **Phase-3 rule:** until GCV-14 C passes, the normal GC correction path gives a typed configuration error. A declared qualification build must exercise the same correction entry point and kernels at row 11a for the prototype and C tests. Test the guard separately in the normal build.

**P3-F2, the correction runs after the validity checks and before the deposit.**
- Row 11a follows the injection endpoint checks of WI-7, the owner hook of D36 and the Phase-5 conversion checks, and precedes the deposit (§1.3).
- A marker accepted at its endpoint, or a parent retained after a refused conversion, can then be displaced by up to 0.1 cell before `ProcessCell` evaluates its response. Where b·∇×b varies over a cell, a marker inside the D32 margin can leave it.
- A particle whose corrected position has no block is **deleted** (l.5340–5384), with no record. A numerical correction then changes the particle number.
- Design consequences are in §4.5.

**P3-F3, the periodic Poisson problem is singular and nothing handles it.** A periodic domain has no boundary cells, so the 7-point Laplacian has the constant null vector. Solvability needs Σ rhs = 0. Σ div_h E = 0 on a periodic grid by telescoping. Check the actual charge ledger and summed divergence against their budgets before removing a constant component.

**P3-F4, the SI path mixes units** (roadmap §3a; details from the code): div E is E_SI over centimetres; the net charge is statC per cubic metre; positions in metres receive a displacement in centimetres; `xNode = xmin + dx·index` uses dx in centimetres; `isBoundaryCell` gets dx in centimetres. The comment at l.692–693 says the mixing was fixed in `PoissonGetStencil` only. The SI path has never run.

**P3-F5, a silent precondition.** See §4.1; also, the density ρ_0 is the previous deposit's, at the positions before the push.

**P3-F6, no control of the Poisson solve.** §3.4.

**P3-F7.** The seven-point Poisson Laplacian and the particle charge response have different symbols. For one equal-weight marker per cell on a periodic, uniform lattice, let k_d be the wave number, h_d the spacing, t_d the common fractional offset **between charge-deposit centres**, and s_d = 2 sin(k_d h_d/2)/h_d. Away from CIC shape knots the linearized deposit is adjoint to the gathered gradient. Each transverse shape contributes w_d = |(1−t_d) + t_d exp(i k_d h_d)|². For nonconstant modes with fresh uniform correcting density and no clipping,

```
η(k,t) = [Σ_d s_d² Π_{j≠d} w_j] / Σ_d s_d²,     g(k,t) = Rγ,after / Rγ,before = 1 − ε η(k,t).
```

The strongest damping for ε = 0.9 leaves g = 0.1. Every nonzero axial mode reaches it on this lattice. On 8³ with markers at (¾,¾,¾) of a cell from its lower corner, t = (¼,¼,¼). At (π,π,π) in grid units, η = 1/16 and g = 151/160 = 0.94375. Of the 511 nonconstant modes, 338 have g > 0.5. For a constant signed source b added before each correction the steady residual is (160/9)b just before, and (151/9)b just after correction. On the same lattice at constant effective strength 0.7, g = 153/160 = 0.95625. The steady multipliers become 160/7 ≈ 22.86 before and 153/7 ≈ 21.86 after correction. These are exact uniform-strength controls for Rγ. The multipliers depend on the offset, strength and timing of the source. Some loadings have blind modes (η = 0). At CIC knots use one-sided displacements and an actual re-deposit.

If the effective density of a uniform translating population exceeds the same-sign denominator by a constant factor χ, the gain is 1 − εχη. An axial mode reverses sign at χ > 1/ε and grows in magnitude at χ > 2/ε. At χ = 3 its gain is −1.7 before the cap binds. Nonuniform density, clipping and refusals require the full response in §4.6. [Analytical controls](proposal_checks/phase3_checks/gauss_review.py)

**P3-F8, the energy change of the correction is an exact channel.** E and B are untouched. A full-orbit particle keeps its velocity, so its kinetic energy does not change. A GC marker keeps v∥ and μ, and its energy changes by

```
ΔW_GL,p = w [ μ ( |B_h(X + δX)| − |B_h(X)| ) + (polarization ON) ½ m ( |v_E(X + δX)|² − |v_E(X)|² ) ]
```

evaluated with the deposit's fields before and after. This is the "energy change caused by the correction" of roadmap §3a item 2: a channel W_GL of the GCV-10 budget, computable exactly per marker, and zero if only full-orbit species are displaced.

### 4.3 What D29 leaves to Phase 3
- **Model (accepted):** ∇·E = 4π(ρ_i + ρ_markers); the markers carry the polarization displacement.
- **Derivation available.** The G-2c path sum includes variable magnetic geometry, changing sample points, the electric-field callback mismatch, initialization and face births. Use its recorded field levels and endpoint convention. [Phase-2 derivations](PHASE2_DERIVATIONS.md#g-2c-discrete-polarization-displacement-and-inlet-limits)
- **Phase-3 measurement.** Compare the two-push, time-centred charge change with the divergence of the current assembled for that solve. Report per-species defects and their full-orbit controls. A single transport interval has a different time centre (§4.4).

### 4.4 P3-WI-2: the measurement stage (no particle is moved)

**Changes.**
1. **One unit contract** (roadmap prerequisite). Every operand of the path is Gaussian: E·E_conv over centimetres, charge in statC per cm³, lengths in centimetres inside the path and converted once at the particle. NORM is unaffected (all factors 1). Positions stay in the mesh unit; the displacement is converted before it is added.
2. **F15 and F28.** The charge uses the single conversion of WI-2. The deposit uses the stencil's cell pointers, with a typed exit on a non-uniform stencil.
3. **Two residuals at fixed Eⁿ⁺¹.** Deposit ρ₋ at Xⁿ⁺½ (initialize at startup, then use the previous committed state) and ρ₊ at Xⁿ⁺³ᐟ² after exchange, owner resolution and boundary events. Before boundary masking, record Δρ = ρ₊ − ρ₋ and
   ```
   Rγ   = div_h Eⁿ⁺¹ − 4π[(1−γ)ρ₋ + γρ₊],       Poisson RHS = Rγ/γ,     γ = 0.51
   R½   = div_h Eⁿ⁺¹ − 4π(ρ₋ + ρ₊)/2 = Rγ + 4π(γ−½)Δρ.
   ```
   R½ compares E with time-centred charge. An endpoint-only diagnostic is R₊ = Rγ − 4π(1−γ)Δρ and uses different time levels. Report Rγ and R½ before and after correction with the **same** ρ₋ and E. Preserve the unmasked boundary/body layer as its own statistic. Part M maintains independent charge history even with correction off.
4. **Time-centred continuity by species.** Use a constant Δt on the acceptance fixture. Denote by q_{s,n} the **density** of species s at Xⁿ⁺½ after all events and any accepted correction. Use three consecutive half-step deposits, q_{s,n−1}, q_{s,n}, q_{s,n+1}. Retain one extra half-step array per species (or an equivalent previous increment) and the preceding event and relocation records. Initialize from actual deposits. Begin increment scoring only once both pushes exist, including after restart. Record any warm-up steps.

   Define S_{s,n} as the signed charge density created/removed over push n, booked with physical weights at the event location, and G_{s,n} as the charge change from the numerical relocation alone (zero for M). Split crossing charge and partial physical paths once as in §4.3. For a committed-to-committed ledger set

   ```
   P_{s,n} = q_{s,n+1} − q_{s,n} − S_{s,n} − G_{s,n}
   D_{c,s} = (P_{s,n−1} + P_{s,n})/2 + Δt div_h J_{s,n}
   D_{1,s} = P_{s,n} + Δt div_h J_{s,n}                 (one-push transport diagnostic)
   ```

   J_{s,n} comes from the deposit used in solve n, composed with that solve’s field and its actual matrix columns and boundary terms. The midpoint velocity current lives between integer velocity levels. The single endpoint increment is centred half a step later. D₁ − D_c = (P_{s,n}−P_{s,n−1})/2, so even a smooth oscillation can make their difference first order in ωΔt relative to the charge increment. Split transport and magnetization current, check both divergences, and recover the assembled current by summing species. Exchange and sum on owned physical volumes exactly once.

5. **Account for the field-solve residual and the stored field update.** Configure and assert `corrCoeff = 0` in formal GCV-14, and freeze θ and Δt. FLUID can change both coefficients with `#DISCRETIZATION`. Capture r_n = b_n − A_n x̂_n from the returned Gaussian solver unknown after undoing right preconditioning. Exchange the residual components and the field-update defect needed by the same four-corner face difference as `ComputeDivE`. Use lengths in cm. `ProcessFinalSolution` converts the increment to storage units, and `UpdateE` advances the field. Record the field conversion and actual old and new stored field values. On the uniform compact periodic grid div_h curl_h = 0 and div_h K = 0. For the discrete algebraic identities with stored endpoints use

   ```
   δE_store,n = E_conv (E_storeⁿ⁺¹ − E_storeⁿ) − x̂_n / θ
   S_E,n = div_h δE_store,n
   div_h(Eⁿ⁺¹ − Eⁿ) = −4π Δt div_h Σ_s J_{s,n} − div_h r_n / θ + S_E,n
   R½(n+1) − R½(n) = −4π Σ_s [D_{c,s} + (S_{s,n−1}+S_{s,n}+G_{s,n−1}+G_{s,n})/2]
                       − div_h r_n / θ + S_E,n .
   ```

   In the identities E, r and δE_store are Gaussian. E_store is in the field buffer’s units. Evaluate δE_store from the recorded x̂, conversion and endpoints in exact arithmetic for small controls or with a verified enclosure in production. It captures both rounded field assignments with a positive divergence sign. Use the algebraic midpoint determined by the returned x̂ to reconstruct the solve’s current. If a diagnostic substitutes the rounded midpoint, book the resulting current difference independently. Both R½ samples use committed positions. In a closed periodic M fixture without sources, the bracket reduces to D_{c,s} = (q_{s,n+1}−q_{s,n−1})/2 + Δt div_h J_{s,n}. At fixed E and old charge the instantaneous before/after correction jumps are −4πγ Σ_s G_{s,n} for Rγ and −2π Σ_s G_{s,n} for R½. Treat residual and stored-field update as separate measured signed terms. Bound the remaining effects of representing A and b, current reconstruction, conversions, divergences, sums and reductions in the closure budget. Propagate componentwise residual enclosures through |div_h|/θ. Retain a manufactured nonzero-div r control, a case-c or whistler linked residual witness and a case-a storage-dominant witness.
6. **Boundaries and compatibility.** The periodic identity is the primary M check. On bounded runs distinguish Ampère rows from constraint rows. Measure arithmetic at each field-update site. Independently book forcing from constraint rows, non-cancelling boundary stencils and actual post-solve field callbacks at both the half and full levels. A callback change included in the endpoint difference must be accounted for once. Add its divergence in the same units to the right side of the ledger. Never substitute a constraint-row residual for the missing Ampère equation or define boundary forcing from the observed closure error. Gate the simple identity only on stencils with the periodic/interior cancellations. Report the physical boundary layers separately until their extended identity is closed. Freeze a negative configuration control that reports an unsupported ledger if corrCoeff differs from zero. A nonzero corrCoeff requires derivation of its extra discrete operator contribution before extending coverage.
7. **Periodic compatibility.** Check total signed charge against the independently initialized event ledger. Check the summed divergence and blended RHS against absolute budgets from sums of magnitudes before projecting the compatible RHS. Test the zero-residual and incompatible-charge cases at np 1 and 4. Record the removed mean and the potential gauge.

**Why a separate stage.** The design of the correction (which species, how strong, which boundary model) depends on numbers nobody has: the size of the residual and of the GC defect per step on the gated source, and their growth. Measuring first is also what the roadmap asks ("before the correction is designed, two things are measured").

### 4.5 P3-WI-3: the correction

The design below is what G-3a examines. Items marked D-n are user decisions; D39 and D40 were accepted provisionally on 2026-11-30.

1. **Which species is displaced (D39).** Options:
   - (A) the GC electrons, as species 0 today and as GL-ECSIM does for full-orbit electrons;
   - (B) the full-orbit ions;
   - (C) both, weighted.

   Facts:
   - For the same residual before relocation, both choices use the same Poisson potential. At the same point their ideal displacement magnitudes are comparable in a quasi-neutral plasma: |δx| = ε|∇φ|/(4π|ρ_s|) with |ρ_e| ≈ |ρ_i|.
   - (A) displaces guiding centres across B. Compare this displacement with the actual resolved drift over a step. For (B), compare the displacement with the local ion orbit and resolved ion transport. The cadence, cap and correlations determine the accumulated effect.
   - (A) changes the GC energy by W_GL (P3-F8). (B) preserves instantaneous full-orbit kinetic energy. Ion redistribution can still change later fields, heating and transport.
   - (A) can move a validated GC marker out of its validity margin (P3-F2); (B) cannot.
   - Under (B), an electron contribution to the total Gauss error is compensated by changing the **ion** density. Record the species-resolved defect and the spatial and spectral ion-density change against the paired uncorrected run. Include a resolved density perturbation with its gradient normal to the wall or to B in the paired fixtures. Include this in the D39 decision.

   **Accepted provisionally (D39, 2026-11-30): (B)** when the electrons are guiding centres, with (A) run as a declared comparison in GCV-14 so that the choice rests on measured displacement statistics. It becomes final at G-3a, or returns to the user if the measurements speak against it.
2. **The corrected species is named**, not "species 0". The setting names it; the code checks its charge sign against the declaration and that it is not a GC species unless (A) or (C) is chosen.
3. **No loss by correction.** A displacement whose end point has no block, lies in a body, or lies outside the domain is not applied; the marker keeps its position and the event is counted. The same holds for an end point outside the exchange layer.
4. **Validity after displacement,** only if GC markers are displaced: the response is re-evaluated in the deposit's mode at X + δX; on failure, or outside the D32 margin for a marker that was inside it, the displacement of that marker is not applied and the event is counted. No marker is deleted or flagged by the correction.
5. **Periodic domains.** Apply §4.4 item 7 before projection. An incompatible observed mean or a charge-budget violation raises a typed error. Project the compatible RHS, fix the potential mean to zero and record the removed mean.
6. **Bounded domains (D40).** Options for the correction potential at a non-periodic face:
   - (a) pin the boundary-cell centres to φ = 0 in both the Poisson solve and the gradient used by the standalone correction. Publish those values to halos before gathering the gradient. Suppress relocation of markers in the boundary-cell layer and measure charge there before masking.
   - (b) homogeneous Neumann, with compatibility and a gauge on each unanchored connected component. Verify boundary fluxes and sources for open faces.
   - (c) per face: (b) at closed faces and (a) at inflow and outflow faces.

   **D40(a) remains provisional.** The legacy FLUID path overwrites the pinned values in `SetBoundaryPHI` after the solve. A difference (φ₁−0)/h between the first active and pinned centres can then become exactly zero. For the proposed standalone path keep the solved values, including body-adjacent pins, and the φ halo exchange. G-3a must confirm this consistent Dirichlet treatment, validate each connected component’s anchor or null space, and compare the actual first-layer gain with a mixed-fill negative control. Any change to legacy FLUID results has its own regression/decision scope.
7. **The strength ε, the cap 0.1 and γ = 0.51 become named settings** with the present values as defaults. The cap uses each direction's own cell size (today Δx_0 for all three).
8. **The energy channel W_GL** is recorded per step (zero under (B)) and enters GCV-10's budget as an exact channel.
9. **Density in the displacement.** For the proposed standalone correction, deposit the selected species’ signed charge density at its **current pre-correction** marker positions, after owner resolution and boundary events. Use the per-species centre deposit from M, reduce to owners and publish the halos. Gather the denominator ρ_den,p with those same centre-CIC weights. The existing total charge and the old species density at one corner do not provide it. Preserve the sign, declare the supported low-density floor in physical units and count empty/under-resolved cells and refused moves.
10. **Strength limiter.** In the uniform mismatch control require ε_eff χ ≤ 1 to avoid reversing an axial residual. For nonuniform loading, one sufficient candidate on uniform periodic interiors uses the same bilinear transverse weights a_pe that combine directed centre-to-centre differences into the particle gradient. For each direction they are nonnegative and sum to one. At the fresh positions compute ρ_e = Σ_p (|q_s| w_p/V) a_pe on each such grid edge, with represented weight w_p and cell volume V. For each marker use ρ_upper,p = max ρ_e on its positive-weight edges and set ε_eff,p = min(ε, |ρ_den,p|/ρ_upper,p) on supported densities. This caps every edge sum Σ_p ε_eff,p (|q_s| w_p/V) a_pe / |ρ_den,p| at one. By convexity of the squared gradient, the positive linearized charge-response quadratic form is then bounded by that of the seven-point negative Laplacian on the compatible subspace. This gives an upper bound on the correction; weak or blind modes still need the lower-gain tests. At G-3a verify adjointness, the edge sums across rank faces and the bound using the actual operators. Test clipped moves, shape-knot crossings, boundary rows and rejected moves by re-deposit. Record the local effective strength separately from displacement clipping and refusals. Retain the marker position, represented charge, density denominator and applied strength for the G-3a pilot so that its spatial response can be reconstructed. This limiter is a proposal pending G-3a.
11. **Records per step:** norms of Rγ and R½ before and after, the number and rms of displacements, the capped fraction, the rejected displacements of items 3 and 4, W_GL, the Poisson report.

### 4.6 Derivation gate G-3a (before coding P3-WI-3; reviewed by the user)
1. **The measured defects** of GCV-14 M: size, growth and spectrum of R with the correction off; the share of the GC species.
2. **Confirmation of D39 and D40**, with the measured displacement statistics of (A) and (B) from a prototype run on the gated source. If the statistics speak against (B) or (a), the choice returns to the user.
3. **Linearized correction.** Let Q′ be the derivative of deposited ρ₊ with respect to marker positions, G the production particle gradient, H the markerwise multiplication by ε_eff,p/(4πρ_den,p) at the pre-correction sample, and L₇ the actual gauge-fixed Poisson operator. For fixed old charge, field and an unclipped proposal, δX = −H G L₇⁻¹(Rγ/γ) and δRγ = −4πγ Q′δX. Derive the gain from this composition including units and weights. A scalar g(k) requires a translation-invariant lattice. Check long waves, axial Nyquist (P3-F7), oblique modes, and offsets away from shape knots by finite differences. Test crossings of knots, caps, refusals, density holes, physical walls and MPI routing with actual re-deposits. Derive distinct bounds for Rγ and R½. Qualify the seven-point candidate by freezing bounds per axial/oblique class, offset, and boundary stratum, including a forced oblique run long enough to resolve the predicted accumulation. If it misses the physical budget, evaluate the matching operator built from the actual deposit Jacobian and gathered gradient. On a uniform grid with independent uniformly distributed offsets, the magnitude of its mean Laplacian symbol is Σ_d s_d² Π_{j≠d}[(2+cos(k_j h_j))/3]. This 27-point mean stencil is only a candidate for that loading. Check null modes, compatibility, pinned rows and actual finite-marker gains before selection.

   **Limiter calibration before the GCV-14 C freeze.** Predeclare the calibration and independent qualification seeds, loadings, forcing, measurement times, boundary strata and physical residual ceilings. At G-3a measure the applied ε_eff,p on each calibration loading. Report the minimum, quantiles and maximum, marker- and represented-charge-weighted distributions, and fractions limited, displacement-clipped or refused. Keep the spatial assignment. Mark density-floor refusals separately so an unsupported marker never enters a division. Include the coherent lattice controls at strengths 0.9 and 0.7, the noisy loading and the first active boundary layer.

   For each nonzero seeded mode measure the signed projection of the actual re-deposited Rγ onto its input and the norm transferred outside that mode. Compare both to the independently reconstructed limited operator on the same positions. For a probe of an evolving background, difference paired probes about the same unforced state and check linearity at two amplitudes. Include the total residual norm and a coherently forced run over the declared duration, sampling immediately before and after correction. On a changing loading, use the sequence of limited responses or a conservative bound on their action over that duration. The scalar steady multiplier 1/(1−g) needs a constant gain with |g| < 1. Permuting the applied strengths among markers is a negative control for a predictor using only their histogram. The portable noisy fixture gives a different projected gain after that permutation. [Limiter control](proposal_checks/phase3_checks/gauss_review.py)

   Freeze the supported gain, leakage and finite-duration residual envelopes by loading, mode and layer, with the uncertainty rule, before opening the qualification runs. Keep the independent physical ceilings on Rγ, R½ and transport. A measured percentile by itself supplies no upper bound for untested loadings. If calibration cannot support the declared ceilings, return the operator or its range of applicability to G-3a. Use the held-out seeds and both MPI layouts to score the frozen card.

4. **Interaction with the push.** Verify deposit/push consistency (M1) after relocation, including the Eⁿ snapshot, the polarization field at the new position, and the stored lagged quantities (ṡ, M_v) for a displaced GC marker under (A).
5. **Displacement and transport.** Compare paired correction-ON/OFF runs. Report the mean and covariance of accumulated transverse displacements at several times, and changes in density, transport and species temperature. Per-component diffusion is the slope of the centred displacement variance divided by two only over a demonstrated diffusive interval. Freeze the physical budgets and uncertainty before qualification for both species choices.
6. **Boundary-layer witness.** Prescribe a nonzero potential in the first active layer next to a pinned cell with a signed, resolvable normal gradient. Include particles whose gradient crosses that interface. Independently re-deposit to determine the first-layer gain for that load and the legacy fill. Record layer-resolved before/after Rγ and R½, normal displacement, interior and boundary charge transfer, and refusals at np 1 and 4. A zero wall gradient caused by an overwrite must fail the chosen control.
7. **Order of row 11a** relative to the D36 hook and `setParticle_BC`, and what a pending record means to the correction (it must not be displaced before its owner has accepted it).

### 4.7 Test card GCV-14 (roadmap label) — Gauss residual control

| Field | Specification |
|---|---|
| ID / name | GCV-14, "Gauss's law with GC markers: residual, continuity defect, correction". Part **M** (measurement, P3-WI-2) and part **C** (correction, P3-WI-3) |
| Purpose | M: the residual and the per-species continuity defect are computed correctly, in one unit system, and reported. C: with the correction the residual stays bounded at a declared level; no marker is lost or invalidated by it; the instantaneous energy change equals W_GL and accumulated transport meets its physical budget |
| Production capability | the Gauss path of §4.1 after P3-WI-2/3; the deposit hook (D24 family); the persistent identifier (D37) |
| Entry points | `PIC::TimeStep()`; the standalone Gauss settings; for the manufactured case, the production `ComputeNetCharge`, `ComputeDivE` and right-hand side through a thin adapter |
| Configuration | Assert corrCoeff = 0, constant Δt and declared θ. (m1) Manufactured temporal and spatial charge/current/field records in SI, NORM-1 and NORM-2, including a nonzero-divergence residual and field-storage witness. (m2) GCV-05 C1–C3 and GCV-10 thermal, periodic, correction off, ≥ 2000 steps. (c1) Periodic variants A and B, axial and oblique single modes including (π,π,π), fresh/stale density and forced/capped controls. (c2) Bounded GCV-19 FD/B0 with a resolvable normal potential difference in the first active layer. (c3) GC validity, body and no-loss fixture. np 1 and 4. |
| Independent oracle | Manufactured fields, marker positions and event charges with exact Rγ and R½. Include Δρ ≠ 0 with Rγ = 0 and R½ ≠ 0. Independently reconstruct J_s from per-species response and solved-field records, and re-deposit before/after positions. Verify the gain and W_GL with the G-3a operators. |
| Units / frame | Gaussian, box frame. Eⁿ⁺¹ and the two half-step charge densities in §4.4, with unmasked physical boundary layers. |
| Controls | Deterministic start and ≥ 8 seeds for trends. Force a nonzero signed div r on a manufactured longitudinal mode, using the same residual capture/divergence path. Reverse or omit each signed numerical term in separate manufactured controls. Replacing D_c with D₁, omitting either event half or copying φ into the pinned layer must also fail their respective checks. Verify the normal-build GC guard and periodic incompatibility error. |
| Metrics | Rγ and R½ before/after, per-cell and cumulative signed R½ increment ledger, D_c and D₁ by species, signed solver and stored-field update terms, event and relocation terms, ion-density difference, operator gain by mode/layer, applied-strength distributions, limiter/clip/refusal counts, projected gains, leakage, forced pre/post residuals and W_GL. |
| Acceptance (proposed) | M: retain 1e-12 relative on manufactured nonzero, well-scaled observables. At exact or near-cancellation zeros use an absolute error scale from the magnitudes of the terms in physical units, frozen before the run. Close the signed two-push R½ increment ledger of §4.4 to its independently calculated absolute round-off budget on both layouts. Require resolvably nonzero div r and storage-defect controls, a nontrivial density perturbation and separate charge/current oracle checks. A closed ledger alone places no bound on the size of the particle defect. C: apply the G-3a bounds for the actual limited loadings and independently specified physical ceilings on Rγ, R½ and species transport. Test noisy held-out loadings for projected gain, leakage and forced pre/post accumulation. Test full-run boundedness, gain in the linear control, unchanged particle number/weights/IDs through correction and GCV-10 closure including W_GL. |
| A-priori support | Propagate absolute errors of field differences, weighted charge/current sums, MPI reductions and interpolation through both residuals, div r/θ, the stored-field update term, events and D_c. Bound absolute errors cell by cell before summing over steps. Compare the result with each declared absolute or relative scale. Cancellation can make a term-count-only relative bound arbitrarily poor. Apply the factor of ten before the run. |
| Expected failure modes | mixed units in SI (P3-F4); the constant null vector in a periodic box; a deleted marker; a displaced marker that stops the deposit; a species-0 assumption; W_GL missing from the budget; the 7-point potential applied with the wrong sign of γ |
| Predecessors | WI-2 (F15), GCV-10, GCV-19, and the qualified GCV-11 v3 residual capture for M. C also requires M, G-3a and confirmation of D39/D40. |
| Artifacts | `test_output/gc_pic/GCV-14/<UTC>_M/`, `<UTC>_C/` |
| Status semantics | AGENTS.md. Part M alone does not satisfy the D1-guard condition; part C does |

### 4.8 Risks
- The defect may be too small to need a correction in the tested regimes. Then GCV-14 C still has to show bounded growth over the run length that applications use; if it does without a correction, the user decides whether the correction stays off (an outcome, not a failure).
- Under (A), the equivalent diffusion may be unacceptable; (B) is the accepted provisional choice (D39).
- At walls/bodies measure the pinned layer, first active layer and deep interior separately. Preserving φ in the gradient corrects one inconsistency. Particle exclusion, stencil truncation and constrained field rows can still change the achievable reduction.

---

## 5. P3-WI-4 and P3-WI-5: preconditioning at true c (roadmap 3c)

### 5.1 What is known
- **Lumped-model sizing (roadmap A.3).** That Fourier model gives κ(L) of 2–3 at the two dense Moon points and up to 2.6×10⁵ at Enceladus across the density scan. It puts all plasma response on the diagonal corner block. Consistent CIC mass changes the spectrum even at the same uniform density (§5.3).
- **Measured.**
  - GCV-11: `BlockJacobiMass` cuts the iterations 4.2× in the mass-dominated case b and costs 1.7–1.9× in the curl-curl-dominated case c.
  - GCV-06 v3: 16 runs did not converge in 4 calls of 1000 iterations each.
  - GCV-06 v3b: with `BlockJacobiMass`, 8 of 15 runs stop, including two that converge without it; the quiet-start mass symbol nearly vanishes at the x/y Nyquist modes, and min|eig(AP⁻¹)| falls to 1.6e-3.
- **Infrastructure.** AMPS has no multigrid, no FFT and no other preconditioner. The SWMF library's block-ILU family needs a 7-point block layout and left preconditioning, and is not usable for the 81-entry stencil without an adapter. No HYPRE is installed.
- **Hazards for a nested method** (P3-F13). The SWMF GMRES keeps its basis in module-private saved arrays and is not re-entrant; `linear_solver_matvec_c` is one global pointer; `SolveControlled` refuses re-entry. An inner Krylov solve must be AMPS-side code.

### 5.2 Two structural facts (new)

**P3-F10, the vacuum operator reduces to scalar solves.** With D the symbol of the face-averaged difference and K = |D|² I − D̄ Dᵀ,

```
(I + a² K)⁻¹ = (1 + a² |D|²)⁻¹ ( I + a² D̄ Dᵀ ),        a = θ c Δt / h
```

Here h is the spacing of the cubic periodic fixture and D is dimensionless. With dimensionless grad and div, matched as negative adjoints, grad div has symbol −D̄Dᵀ. The real-space numerator is **r − a² grad(div r)**. Apply the inverse of the scalar operator with symbol 1 + a²|D|² to each component. For derivatives in inverse length use θcΔt in place of a. A longitudinal mode is unchanged, and a transverse mode is divided by 1 + a²|D|². At a²|D|² = 1 the wrong sign would erase the longitudinal mode. The replica checks the Fourier identity to 2.5e-11. For the compact uniform periodic interior at corrCoeff = 0 the legacy face averages give D_d = (exp(i k_d h)−1) Π_{j≠d}[(1+exp(i k_j h))/2]. The diagonal second-derivative taps have symbol −|D_d|² and the mixed grad-div taps −conj(D_d)D_j. The assembled minus-Laplacian plus grad-div is exactly K for these rows (`pic_field_solver_ecsim.cpp` lines 9023–9084 and `ecsim/get_stencil.cpp` lines 1048–1108 at the reviewed revision). Compare the production matrix action on longitudinal, transverse, constant and Nyquist inputs at G-3c. Boundary rows and other stencil settings need independent treatment.

**P3-F9, the curl-curl operator has a kernel beyond the gradients.** K vanishes on every gradient, and also, for all three components, on the modes with two or more wave-number components at the Nyquist value: 46 modes on a 16³ grid. Including the constant mode, D vanishes on 47 of 4096 wave vectors ((2)). On these the operator is I + M alone. If the smoother diagonal is large compared with I + M(k), these components are weakly damped, as can occur in vacuum, at low density or with a quiet-start mass zero. A large mass response on these modes changes this conclusion. A correction confined to the range of the discrete gradient cannot reach them. They are the same modes on which `BlockJacobiMass` failed in GCV-06 v3b. A multigrid design needs a third ingredient for them, or leaves them to the outer Krylov method.

### 5.3 A-priori comparison of single-level candidates
`phase3_checks/precond_candidates.py`: L = I + a²K + M(x) on a periodic 16³ grid, K through its symbol, M(x) the lumped local block of the nominal regime times n(x)/n0; a spherical density hole of radius 4 cells; right-preconditioned GMRES with 200 Krylov vectors per call (the production default), relative residual 1e-8. Applications of L (cap 2000):

| Regime, density | none | P0 | V | P0∘V | Ref |
|---|---|---|---|---|---|
| Moon solar wind, n/n0 = 1 | 32 | 18 | >2000 | 282 | 1 |
| Moon solar wind, n/n0 = 10⁻³ | 497 | 1684 | 45 | 72 | 1 |
| Moon solar wind, vacuum | 113 | 113 | 1 | 2 | 1 |
| Moon solar wind, hole to 10⁻³ | 163 | 54 | >2000 | 409 | 51 |
| Moon plasma sheet, n/n0 = 1 | 24 | 13 | 383 | 214 | 1 |
| Moon plasma sheet, n/n0 = 10⁻³ | 218 | 306 | 15 | 34 | 1 |
| Moon plasma sheet, hole to 10⁻³ | 115 | 38 | 1279 | 286 | 45 |
| Enceladus, n/n0 = 1 | 1159 | 990 | >2000 | 1986 | 1 |
| Enceladus, n/n0 = 10⁻³ | >2000 | >2000 | 134 | 459 | 1 |
| Enceladus, hole to 10⁻³ | >2000 | >2000 | >2000 | >2000 | 126 |

P0 is the mass block (`BlockJacobiMass`); V the vacuum operator of P3-F10; P0∘V the two-stage residual correction z₁ = P0⁻¹r, z = z₁ + V(r − Lz₁); Ref the exact inverse of the uniform operator with the mean density. The hole to n = 0 differs from the hole to 10⁻³ by at most 2 applications.

**P3-F11. Consistent mass at uniform density.** The preceding table uses a lumped spatial response. In one dimension a marker at fraction t between two electric corners contributes |1−t + t exp(i kh)|² to gather times deposit. For independent uniform offsets its expectation is (2 + cos kh)/3. A marker at the centre gives cos²(kh/2). In 3-D multiply the three factors. The true diagonal block used by P0 contains (2/3)³ or 1/8 of the local plasma response, respectively. The following comparison changes the mass symbol and its P0 block together. It uses the same 16³ grid, uniform n/n₀ = 1, seeded RHS, GMRES(200), iteration policy and cap. Each entry gives applications without / with P0.

| Regime | Lumped | Consistent, uniform-offset expectation | Consistent, cell-centre quiet start |
|---|---|---|---|
| Moon solar wind | 32 / 18 | 210 / 111 | >2000 / >2000 |
| Moon plasma sheet | 24 / 13 | 151 / 72 | 542 / >2000 |
| Enceladus | 1159 / 990 | >2000 / >2000 | >2000 / >2000 |

The linked replica output records all six consistent-mass count pairs with its arithmetic and stopping policy. The isolated NumPy replay gives min |eig(A P0⁻¹)| = 1.70×10⁻⁴ for the Moon solar-wind quiet lattice. This illustrates the mass-zero mechanism observed in GCV-06 v3b. The expected random-position operator averages over offsets. A finite random realization need not be translation invariant. The centred 3-D loading is a sensitivity control. GCV-06 has its own sub-lattice positions, species response and RHS. The lumped hole results also require checks with the actual nonuniform mass deposit. The compact curl symbol is exact under §5.2’s interior assumptions. Geometry, mass weighting and solver arithmetic still limit this replica. Its counts use its historical residual policy (Arnoldi estimate 1e−8, final recomputation ≤ 1e−7) and omit the final verification product. GCV-25 uses the certified original-system tolerance and its declared accounting. [Reproducible model](proposal_checks/phase3_checks/precond_candidates.py) · [Consistent-mass run](proposal_checks/phase3_checks/consistent_mass.out.txt)

### 5.4 Candidates for the selection

| | Candidate | Applies to | Cost to build | Expected reach |
|---|---|---|---|---|
| C1 | Existing `BlockJacobiMass` | All supported layouts | 0 | Baseline on identical systems at G-3c. Effect depends on loading. |
| C2 | vacuum-operator solve V (P3-F10) with a scalar screened-Poisson solver | periodic with an FFT; bounded with a scalar multigrid | medium | vacuum and low density |
| C3 | uniform-reference solve Ref | uniform periodic boxes only (needs an FFT or a block-circulant solve) | low–medium | uniform plasma, so the GCV-06 class |
| C4 | a density-aware combination of C1 and C2 (local switch or blend) | as C2 | medium | to be measured; P0∘V is not it |
| C5 | geometric multigrid on L itself, with a smoother that treats the kernel of K (P3-F9) | uniform meshes; bodies and rank faces to be designed | high | all regimes, if the smoother works |
| C6 | auxiliary-space / H(curl)-class methods of the literature | their theory is for edge elements; ECSIM is nodal and collocated | high | unknown for this discretization |

### 5.5 Route (decision D38, accepted 2026-11-30)

**Two classes, two deadlines.**
- **Periodic uniform plasma.** Evaluate C3 first with the **actual GCV-06 quiet-start mass symbol**, including species, sub-lattice weights and off-diagonal response. Compare its action with dumped rows at startup and later representative steps. Use C1 and the unpreconditioned solver as baselines, and C2 as the vacuum alternative. This ranks evaluation effort. Production selection still requires G-3c. The 100-application target belongs to the bounded class.
- **Bounded domains with wakes and bodies** are what the Moon and Enceladus runs need (Phase 6). The candidates are C4 and C5.

**P3-WI-4, selection (gate G-3c), before any production code:**
1. **Literature and compatibility.** HYPRE AMS uses Nédélec edge elements and a compatible discrete gradient. To consider it here, construct the auxiliary maps for the AMPS corner operator and demonstrate that they treat its additional null modes. Evaluate a periodic reference inverse and bounded methods independently. [HYPRE AMS](https://hypre.readthedocs.io/en/latest/solvers-ams.html)
   The documented AMS operator uses a symmetric curl form plus a symmetric mass term. AMPS's Hall response can make the assembled mass block nonsymmetric. With the composed AMPS differences, a Fourier mode with two Nyquist components has D(k) = 0. A coarse correction built only from that discrete gradient has zero action on all three components there. A bounded-domain auxiliary-space candidate needs separate evidence for those components and for Dirichlet or body rows. [AMS operator and auxiliary maps](https://hypre.readthedocs.io/en/latest/solvers-ams.html)
2. **An evaluation harness on production matrices.** A thin adapter dumps the assembled matrix and right-hand side of declared steps (the GCV-11 adapter already reads the stored system). A NumPy harness applies each candidate to those matrices with the production Krylov settings and counts applications. Declared systems: GCV-11 cases a–c and the density hole; the GCV-06 v3 non-converged classes; a bounded GCV-19 system. For bounded-class qualification also declare representative production-resolution wake/body systems and density contrast. A small FD/B0 fixture alone cannot establish the bounded target.
   The development adapter and replay now cover the periodic compact rows. They verify geometric column IDs against solver ownership and actual MPI send slots. The evaluator uses the assembled full stencil in Krylov products and the actual vacuum coefficients in the preconditioner. Its independent dyadic-arithmetic oracle encloses the residual of the linked solver's returned vector. The bounded and density-hole fixtures and production preconditioner selection remain open. [Build and replay instructions](../../../test/srcECSIMSolverControl/README.md#20-phase-3-development-matrix-replay)
3. **For the periodic class**, establish the translational symmetry of the dumped rows, including sub-lattices or repeated supercells where necessary. Freeze representative steps and RHS before ranking C3. Compare mode actions with actual rows. Count iterations on those RHS, since eigenvalues alone do not determine GMRES convergence.
4. **A smoothing analysis for C5** (local Fourier analysis with the kernel modes of P3-F9), to decide whether C5 is worth building.
5. **Outcome:** a ranked table per class, the predicted counts, and the candidate to build for each class. D38 fixes the route and the target; the choice of candidate is presented to the user with this evidence before P3-WI-5 starts.

**P3-WI-5, implementation,** in the order the selection gives. The cheapest candidate that meets the target in the periodic class is built first, so that GCV-06 v4 is not blocked by the bounded-class method.

**Iteration target (part of D38, accepted).** The roadmap suggests ≤ 100 matvecs per solve at production resolution. Accepted: that target for the bounded class; for the GCV-06 class the requirement is convergence to the test's τ within the test's declared budget in every acceptance case.

**Cost.** Freeze how applications of the production operator are counted, including verification and restart products, and report additional inner work separately. Without a restart inside a call, the Krylov basis grows with the iteration count (P3-F13). A target of 100 also bounds the basis at 100 vectors per call.

### 5.6 Requirements on any new preconditioner
- Right preconditioning, so that Tol keeps its meaning and the true residual of §3 is unchanged.
- Off by default; `None` and `BlockJacobiMass` unchanged.
- Deterministic for a fixed rank count; the dependence on the rank count stated and bounded.
- A typed exit where it does not apply (non-uniform mesh; non-periodic for C3).
- No change of the converged solution beyond the bound GCV-11 (iii) already uses for P0.

### 5.7 Test card GCV-25 (new label, proposed here) — preconditioner qualification

| Field | Specification |
|---|---|
| ID / name | GCV-25, "preconditioned ECSIM solve: same solution, declared iteration counts" |
| Purpose | (i) the preconditioned solve returns the solution of the unpreconditioned system within the a-priori bound; (ii) it converges where the unpreconditioned solve does not; (iii) the iteration counts meet the declared target on the declared systems |
| Production capability | P3-WI-5 |
| Entry points | `PIC::TimeStep()`; `ECSIM::LinearSolverSettings`; the GCV-11 adapter |
| Configuration | the declared systems of G-3c item 2, on the production path; NORM and SI; np 1 and 4 |
| Independent oracle | Certify the original-system residual and bound forward error with a verified inverse bound. Where both solvers converge, also use the GCV-11 two-solution comparison. Where the baseline exhausts its budget, use a certified independent solution of the same stored system (or a manufactured solution for the corresponding control). Retain the failed baseline as a control. |
| Metrics | δ_E between preconditioned and unpreconditioned solutions where both converge; ρ per call; applications of A per solve; setup and application time, communications, peak memory and outer versus inner work |
| Acceptance (proposed) | (i) agreement with the applicable independent reference within the declared forward-error bound; (ii) every declared case converged to its τ; (iii) counts ≤ the target of D38 for the declared class; measured counts within a declared factor of the harness prediction, otherwise the harness is not a valid selection tool and G-3c is repeated |
| Expected failure modes | left preconditioning (Tol changes meaning); a preconditioner that depends on the rank layout beyond round-off; the kernel modes of P3-F9 unconverged; the solution changed by an inexact inner solve that is not a fixed linear operator |
| Predecessors | GCV-11 v3; G-3c; D38 |
| Artifacts | `test_output/gc_pic/GCV-25/<UTC>/` |

### 5.8 Risks
- No candidate meets the target for the bounded class within the estimate. Then the bounded class stays "not solver-qualified", which is a Phase-6 prerequisite and not a D1-guard condition; the periodic class can still pass.
- C3 needs a transform that AMPS does not have. A serial transform on gathered data is enough for the test grids, but not a production method for large runs; the document says so wherever C3 is used.
- The existing right-preconditioned GMRES requires one fixed linear preconditioner per solve. A frozen hierarchy with a fixed number of stationary linear cycles from zero is one candidate. Inner Krylov coefficients can depend on the RHS even at a fixed iteration count, and a tolerance-based stop can vary the operator. Verify additivity and scaling as controls. An adaptive map requires a separately reviewed flexible outer solver.

---

## 6. P3-WI-6: GCV-06 v4 (roadmap 3e)

The whistler plan specifies a deterministic per-quantity numerator bound, a positive lower bound on the normalizer, and finite-time gains for the coupled step. Apply all amplitude constraints before and after the off-grid selection. Freeze the method before calibration and the resulting amplitudes and membership before acceptance. [GCV-06 v4 plan](GCV06_V4_PLAN.md)

**Order inside Phase 3.** Work packages A (identification) and B (floor model) on any source; C (calibration), D (window), E (freeze) and F (campaign) on the gated Phase-3 source, after GCV-25 for the periodic class, GCV-11 v3 and GCV-05 on that source.

**Items the plan leaves open, and where they close:**

| Plan item | Closes with |
|---|---|
| OPEN-E1, preconditioner name, settings and budget | D38 and GCV-25 |
| OPEN-E2, the 2b and 3a switches | the ∂_t b term is opt-in and default OFF (D22), so OFF; the Gauss correction OFF unless GCV-14 C makes it part of the released configuration, in which case v4 runs with it and hypothesis H6 applies |
| OPEN-C2, GMRES at b = 0 | P3-WI-1 tests the zero-RHS branch of §3.2 and the actual null-run solver record |
| D18, the form of F5 | **decided 2026-11-30: (a)**, per-quantity F5 with an a-priori bound under the support rule 10 |
| the τ rule | freeze the per-case τ and budget using the v3 §14.3 analysis, qualify convergence on the original A (§3.2), and bound original-system forward error for H5 |
| GCV-05 on the Phase-3 source | its v3 definition and gate scope, with the preconditioner that GCV-25 qualifies |

**Historical coverage.** Both r10 k0.1 w10 and r10 k0.3 w10 converged at |Ω_e|Δt = 10 in v3. The former failed F5. The v4 gate includes F2 among the applicable v3 criteria.

**The floor model must be rebuilt** for the Phase-2 operator (WI-1, WI-3, and WI-5 if enabled) and for the Phase-3 preconditioner, as the plan's §6 requires.

---

## 7. P3-WI-7: physics cards

`phase3_checks/physics_cards.py` provides continuum references. The cold periodic GCV-07 oracle now includes the grid curl, distinct electron and ion gathers, polarization and ion rotation. Its development checks precede the production perturbation and solver pilot. The discrete GCV-09 oracle and linked GCV-08 controls are outstanding. [Cold GCV-07 oracle](proposal_checks/phase3_checks/gcv07_cold_oracle.py)

### 7.1 Test card GCV-07 (roadmap label) — lower-hybrid oscillation

**Reference.** With full-orbit cold ions and GC electrons with the linear polarization drift, the electrostatic mode across B has

```
1 + S_e − ω_pi²/(ω² − Ω_i²) = 0      ⇒      ω_GC² = Ω_i² + ω_pi²/(1 + S_e),      S_e = ω_pe²/Ω_e²
```

For m_i/m_e = 1836: ω_GC/|Ω_e| = 0.022259 at S_e = 10 and 0.023333 at S_e = 10³. It differs from the root with full-orbit cold electrons in the electrostatic limit by +2.3e-4 and +2.7e-4, and from the textbook ω_LH by +3.0e-4 and +2.7e-4 (`physics_cards.out.txt` (1)).

Record and verify the actual ion/electron mass ratio of the linked fixture before scoring. The repository's stock H_PLUS mass is one atomic mass unit, giving m_i/m_e ≈ 1822.8885. Using that load with the 1836 comparator shifts the normalized electrostatic frequency by about 0.359% at fixed S_e and exhausts the 0.2% support budget. Freeze a test-local species mass consistent with the reference or explicitly review the comparator for the stock mass before the run. The executable oracle accepts the readback ratio. Carry the solver's c and charge conversion through k, density and Δt verification in both unit systems. In particular, a stock NORM run uses reduced c in physical units. A matched dimensionless test with a separately sized SI box tests the two equation paths. Unit equivalence for one physical fixture still requires matching physical c.

To reproduce the finite-c sizing example, normalize frequencies to |Ω_e|, set Ω_i = 1/1836, ω_pi² = S_e/1836, and use S = 1 + S_e − ω_pi²/(ω² − Ω_i²) and D = −S_e/ω + ω_pi² Ω_i/[ω(Ω_i² − ω²)] for one Hall sign convention. The dispersion depends on D². Solve for the nearby positive root of the determinant below and compare it to ω_GC at the same S_e. Frequencies, kc and cyclotron frequencies must share the same normalization.

| Field | Specification |
|---|---|
| ID / name | GCV-07, "lower-hybrid oscillation of full-orbit ions and GC electrons with polarization" |
| Purpose | Identify the lower-hybrid branch in the coupled Maxwell, full-orbit ion and GC-electron response, including the polarization drift. |
| Production capability | the GC response with polarization; the ion mover; the field solve |
| Entry points | `PIC::TimeStep()`; the driver pattern of `test/srcGCWhistler` |
| Configuration | Periodic, uniform B0, θ = ½, corrCoeff = 0, Gauss position correction OFF, cold stationary equilibrium, k ⟂ B0 on a grid axis. Initialize the coupled eigenvector or project a longitudinal start onto its branches. S_e ∈ {10, 10³}, polarization ON and one separately sized OFF control, NORM/SI and np 1/4. |
| Independent oracle | (A) Coupled discrete field–particle symbol including the Hall response, both in-plane E components, magnetic update, particle shapes and time staggering. (B) Cold continuum perpendicular Maxwell dispersion, S(S − (kc/ω)²) − D² = 0, with S and D from these same GC-electron and full-orbit ion equations. Track the branch continuous with the electrostatic root above. |
| Controls | Freeze the initial eigenvector, branch projection and frequency estimator on a linearity pair. Compute the OFF spectrum and projection with polarization removed. Declare a measurable ON/OFF frequency or polarization separation, its budget and a minimum resolved signal. |
| Metrics | Frequency against the coupled discrete oracle and the electrostatic target, eigenvector polarization, growth and ON/OFF separation. |
| Acceptance (proposed) | Meet the GCV-06 F1-type discrete criterion and the original 2% electrostatic comparison for polarization ON. The OFF control must match its own discrete electromagnetic oracle and resolve the frozen separation. |
| A-priori support | Proposed ON sizing: kc/ω_pe ≥ 40 and ω_EM Δt ≤ 0.05. At the limiting point the combined absolute deterministic shift is 0.04923% (S_e = 10) or 0.05204% (10³), leaving at least 0.1479 percentage points of the 0.2% budget. Freeze k, Δt, h, loading, amplitude and fit duration together. Bound the finite-grid/particle shift with A and independently budget fit, finite amplitude, solver and round-off before acceptance. Size the OFF branch against its own root and estimator. |
| Expected failure modes | polarization missing from the response or counted twice (frequency and eigenvector shift); the ion term with the wrong mass conversion; a Gauss correction that moves the electrons across B (if 3a is ON) |
| Predecessors | GCV-05 and GCV-06 v4 (includes GCV-11 v3 and periodic GCV-25). Before the GCV-07 freeze, pass the solver pilot below with the GCV-07 matrix and RHS. Record the GCV-11 v3 certificate and the periodic GCV-25 configuration if that preconditioner is used. |
| Artifacts | `test_output/gc_pic/GCV-07/<UTC>/` |

**Time map and targets.** Freeze the existing 2% comparison to the electrostatic root for polarization ON. Also report the finite-c continuum root ω_EM and its midpoint-mapped frequency. For OFF, score the separate coupled electromagnetic oracle. For the stationary, linear cold field/velocity subsystem at θ = ½, the semidiscrete generator H gives T = (I−Δt H/2)⁻¹(I+Δt H/2). The frequency of a resolved semidiscrete mode is exactly (2/Δt) atan(ω_h Δt/2). Check the perpendicular coupled propagator built in production update order against this map, including the discrete curl, particle shapes, GC polarization mass and cold ion rotation. Applying the map to ω_EM gives a continuum-in-space comparator. Finite h, particle loading and measurement errors still enter the production comparison.

With z = ω_EM Δt the relative shift against the frozen electrostatic target is (ω_EM/ω_GC)·2 atan(z/2)/z − 1. At kc/ω_pe = 16 and z = 0.155 it is −0.37633% and −0.39376% for the two S_e values. Those parameters fail support even at zero spatial and fit error. The tighter sizing above is a candidate until the full budget closes. Injection moments remain covered by GCV-18.

**Field-solve feasibility before the GCV-07 freeze.** For Nλ cells per wavelength along k, h = 2π/(Nλ k) and a = θcΔt/h = θ Nλ (kc/ω_pe)(ω_pe/ω_EM) z/(2π). At Nλ = 16, θ = ½, kc/ω_pe = 40 and z = 0.05, the finite-c roots give a = 361.881 and 3452.318 for S_e = 10 and 10³, respectively. Sixteen cells is a sizing example. Repeat this calculation at the actual proposed mesh. For comparison, the unpreconditioned Enceladus replica used 1159 operator applications at a ≈ 252.5 with a random RHS and lumped uniform mass. The transverse curl term grows as a². The longitudinal component lies in its null space. The coupled wave, particle loading, initial guess and any off-mode power determine what the production solver must resolve. [Sizing check](proposal_checks/phase3_checks/gauss_review.py) · [Replica work counts](proposal_checks/phase3_checks/consistent_mass.out.txt)

1. Before the pilot, record the candidate mesh, particle positions/weights, eigenvector and amplitude, Δt, precision, solver/initial guess, preconditioner, tolerance τ, restart policy and affordable work per solve. Derive an upper limit on τ from the propagated solver contribution in the 0.2% frequency support budget. Establish the achievable certified range and work with the linked pilot. The illustrative 64-cell noisy-iterate model gives residuals near 10⁻¹¹. Use that scale to size the pilot. Freeze τ only if the actual feasibility and physics intervals overlap. D38's 100-application target applies to bounded problems. Declare the periodic work budget on its own terms.
2. Run the linked production timestep at both S_e values with the intended nonzero perpendicular perturbation and actual assembled matrix and RHS. Cover both NORM/SI and np 1/4 for the proposed gate settings and the separately sized OFF control. Sample startup and a predeclared interval of evolving particle/current states. Retain the source/build, input and solver reports. Record per-solve GMRES iterations, operator applications (including residual checks), restarts, RHS norm, achieved original-system relative residual and the GCV-11 v3 enclosure. Identify the worst solve and the step. A zero RHS alone gives no feasibility witness.
3. Require certified residuals at the requested τ and work within the predeclared allowance before freezing the physics run. For excessive work, qualify or extend the periodic GCV-25 configuration for this fixture and repeat the pilot. For an unresolved residual, use GCV-11 v3's certification path. Record any unsupported case before scoring. A revised mesh, loading, timestep or solver needs its own dispersion budget and pilot. Keep the 2% physics comparison and 0.2% support requirement.

At the ON wavenumber the OFF branch can have a substantial finite-c shift. Use the independently sized OFF electromagnetic root and its coupled discrete oracle to assess the response and the frozen ON/OFF separation. A separate near-electrostatic OFF experiment requires its own physical budget and solver pilot. [OFF sizing](PHASE3_COMPLETION_PROPOSAL.md#65-establish-whether-each-physics-fixture-can-resolve-its-criterion)

The production GCV-07 fixture and its solver record are outstanding. The existing parallel-whistler driver provides the implementation pattern. [Whistler driver](../../../test/srcGCWhistler/README.md)

The cold oracle's illustrative equal-weight load uses electron axis offsets 0.25 and 0.75 and ion offsets 0.35 and 0.65. At 16 cells per wavelength, the total frequency shifts from the electrostatic comparator are −0.495% and −0.366% for S_e = 10 and 10³. Both exceed the 0.2% support limit. At 64 cells per wavelength the shifts for the same load are −0.0767% and −0.0714%. This leaves room to budget the remaining errors and increases θcΔt/h by a factor of four relative to 16 cells. The final mesh depends on the chosen marker load, the complete support budget and the linked solver pilot. [Oracle inputs and checks](proposal_checks/phase3_checks/gcv07_cold_oracle.py)

### 7.2 Test card GCV-09 (roadmap label) — ion-acoustic wave with electron Landau damping

**Reference.** 1 + Σ_s [1 + ζ_s Z(ζ_s)]/(kλ_Ds)² = 0. Roots for m_i/m_e = 1836 ((2); the Z function passes three self-tests):

| T_e/T_i | kλ_De | ω_r/(k c_s) | −γ/ω_r | amplitude falls by 1/e in |
|---|---|---|---|---|
| 1 | 0.1 | 2.0557 | 0.4332 | 0.37 periods |
| 1 | 0.3 | 2.0232 | 0.4541 | 0.35 periods |
| 5 | 0.1 | 1.3470 | 0.0894 | 1.78 periods |
| 5 | 0.3 | 1.3184 | 0.0984 | 1.62 periods |
| 10 | 0.1 | 1.1766 | 0.0276 | 5.77 periods |
| 10 | 0.3 | 1.1472 | 0.0305 | 5.22 periods |

k v_te/ω_r is 21–37, so ω_rΔt is about k v_teΔt/30.

**P3-F14.** At T_e/T_i = 1 the mode loses a factor e in 0.37 periods at kλ_De = 0.1. At this k the Boltzmann-electron model predicts damping magnitudes 0.961, 0.874 and 0.585 times the kinetic values for temperature ratios 1, 5 and 10. A 5% measurement at equal temperatures could accept missing electron kinetics. Include a resolved case such as ratio 10 which distinguishes the models, and determine coverage at ratio 1 before inspecting acceptance fits.

| Field | Specification |
|---|---|
| ID / name | GCV-09, "ion-acoustic wave along B with electron Landau damping" |
| Purpose | the parallel kinetic response of the GC electrons in the coupled scheme, and its dependence on k v_teΔt |
| Production capability | the GC parallel push and response; the ion mover; the field solve |
| Entry points | `PIC::TimeStep()` |
| Configuration | periodic, k ∥ B0, electrostatic; T_e/T_i ∈ {1, 5, 10}; k v_teΔt ∈ {0.1, 0.5, 1, 3}; kλ_De declared; Maxwellian quiet start with a declared marker count; NORM and SI |
| Independent oracle | (A) the kinetic root above, by an independent root finder; (B) for the dependence on k v_teΔt, the dispersion of the time-discrete scheme with the θ = ½ particle response, derived and implemented by the oracle before the freeze (O3-6) |
| Controls | ≥ 8 declared seeds, unperturbed noise runs, fits to independently generated damped signals with the fixture’s noise statistics, and kinetic versus Boltzmann-electron oracle predictions. Predeclare and test estimator bias, fit window, covariance, confidence level and power at the fastest damping. |
| Metrics | ω_r and γ from a declared fit with their standard errors over the seeds |
| Acceptance (proposed) | Retain the roadmap comparison within max(5%, 3σ), with σ defined as the dimensionless standard error of the fitted observable relative to the oracle. For the freeze propose a separate precision prerequisite, 3σ ≤ 5% for both observables, and a control resolving the Boltzmann prediction outside the kinetic interval on at least one gated fixture. Obtain review of the precision and power requirements. Insufficient precision gives an undecidable case. Freeze the gated k v_te Δt range and any exclusions before the campaign. |
| A-priori support | Bound the combined fit bias, finite-marker noise and discrepancy between continuum and discrete roots. Derive the actual time/space-discrete susceptibility with shapes, aliasing and the configured θ. Record the usable k v_te Δt range without selecting gate members from measured agreement. |
| Expected failure modes | the parallel response evaluated with the wrong E level; noise-dominated fits read as agreement; a damping that comes from the θ-scheme and not from Landau damping (separated by oracle (B)) |
| Predecessors | GCV-05 |
| Artifacts | `test_output/gc_pic/GCV-09/<UTC>/` |

### 7.3 Test card GCV-08 (roadmap label) — thermal noise and finite-grid heating

**P3-F16.** The original roadmap proposed "no secular heating beyond the GCV-10 budget". After D27, GCV-10 is a channel closure, not a single budget, and two of its remainders are secular by construction (the betatron remainder is ≥ 0 every step; the polarization defect does not depend on Δt). The criterion is restated below.

| Field | Specification |
|---|---|
| ID / name | GCV-08, "thermal plasma at unresolved Debye length: energy channels over 10⁴ steps" |
| Purpose | Measure cumulative finite-grid heating and energy exchange between species as well as unexplained energy at each Δx/λ_De. |
| Production capability | the full coupled step; the GCV-10 channel diagnostics |
| Configuration | uniform thermal plasma, uniform B0, periodic; Δx/λ_De ∈ {1, 10, 100}; ≥ 10⁴ steps; declared markers per cell; NORM and SI; with the Gauss correction OFF, and ON if GCV-14 C is part of the released configuration |
| Independent oracle | the channel predictions of GCV-10, evaluated by its oracle on this run's records |
| Controls | ≥ 8 seeds |
| Metrics | Per-step and cumulative unexplained energy, cumulative thermal energy per species with bulk motion subtracted, parallel and perpendicular temperatures, secular channel rates, and fluctuation spectrum. Use the GC energy convention of GCV-10 and paired seed uncertainties. |
| Acceptance (proposed) | Keep the per-step GCV-10 closure bound and test the unexplained trend. Separately freeze physically justified maximum fractional thermal changes and secular rates over ≥ 10⁴ steps by species, normalized to their initial thermal energies, with a confidence/precision budget. Require both closure and heating bounds. Until the physical budget is justified and reviewed, report heating measurements and leave the heating claim unqualified. |
| Expected failure modes | a channel missing at large Δx/λ_De (aliasing); W_GL missing when the correction is ON; heating hidden by a too short run |
| Predecessors | GCV-10 and GCV-14 M for correction OFF. Also require GCV-14 C for ON. |
| Artifacts | `test_output/gc_pic/GCV-08/<UTC>/` |

---

## 8. P3-WI-8: c_sim sensitivity, GCV-13 part B

- Part A (unit-system invariance) is Phase-2 work (`PHASE2_DESIGN.md` §4.8).
- Part B needs a code change: `LightSpeed` and the NORM normalization of E decoupled from u_SI, so that a named c_sim can be set (option (c) of D2).
- D2 was accepted with SI and true c as the convention of record for GC application runs, and (c) "only as a declared sensitivity study".
- The documents give two sets of values: {c/100, c/30, c/10} on the card and (c/3, c/10) in D2 (P3-F17).

**Decision D41 (accepted 2026-11-30): (ii).** Options were: (i) do part B in Phase 3; (ii) defer it until an application asks for a reduced-c run; (iii) drop it. Nothing in Phases 3–5 uses a reduced c, and the change touches the unit layer that WI-2 has just unified. If it is requested later: 1–2 agent-days, with the card "the same physical fixture at c_sim ∈ a declared set; the trend of the GCV-05 and GCV-06 observables reported; a marker speed or E⊥/B at or above c_sim is an ERROR".

---

## 9. Regression and bit-identity plan
For every production change of Phase 3 (roadmap §7.2):
1. run every current `pic-field-solver` Table entry (26 at merge `1bae220`, SWMF_data `4688952`), retain the existing comparisons and verify byte identity wherever the existing full-orbit contract requires it;
2. every GCV card that is PASS at that time, including the Phase-2 cards;
3. the `src/test` suites;
4. the two coupler tests that use `#DIVE` (`AMPS-BATSRUS-PIC-coupling` case `divE_corr`, `AMPS-BATSRUS_dynamic_fluxrope`), because P3-WI-2 and P3-WI-3 edit their path. In NORM every unit factor is 1, so their results must be unchanged; a difference is investigated before anything else proceeds.

| Work item | Default result |
|---|---|
| P3-WI-1 | unchanged (read-only additions) |
| P3-WI-2 | unchanged in NORM; the SI Gauss path changes, and it has never run |
| P3-WI-3 | unchanged unless the standalone correction is enabled; the coupler path keeps species 0 and its constants as defaults |
| P3-WI-5 | unchanged (new preconditioners are opt-in) |

---

## 10. Effect on later phases
- **Phase 4.** The energy-exact step needs a solve that is controlled at tighter tolerances; §3.2 certifies each achieved residual at its requested tolerance. A nonlinear outer iteration multiplies the solves, so the iteration target of D38 matters more.
- **Phase 5.** With equal half weights at X ± ρ_c the change in deposited charge is qw[S(X + ρ_c) + S(X − ρ_c) − 2S(X)]/2 per shape. In free space the monopole and electric dipole changes vanish. A smooth shape has a leading quadratic term. Evaluate the actual deposit across shape knots, folded boundaries and rank faces, where a Taylor estimate may fail. D39(B) leaves GC parents in place.
- **Phase 6.** The bounded-class preconditioner and the boundary model of the correction potential at bodies are application prerequisites.

---

## 11. Findings of this design

| ID | Finding | Where |
|---|---|---|
| P3-F1 | the Gauss correction moves species 0 without checking what it is; no code enforces "not for GC species" | §4.2 |
| P3-F2 | the correction runs after the injection, owner and conversion checks and before the deposit; it can displace a validated marker by 0.1 cell and deletes a marker whose new position has no block | §4.2 |
| P3-F3 | the periodic Poisson problem is singular; no mean removal | §4.2 |
| P3-F4 | the SI Gauss path mixes metres and centimetres in five places | §4.2 |
| P3-F5 | the correction needs the corner species sampling, off by default (NULL pointer otherwise); it uses the previous deposit's density | §4.1 |
| P3-F6 | the Poisson solve has a hard-coded tolerance 1e-2 and no true residual | §3.4 |
| P3-F7 | Time centring, finite-solve forcing, transverse shape factors and a stale density change the observed Gauss error and its reduction. The legacy post-solve fill can remove the normal gradient in the first active layer. | §§4.2–4.7 |
| P3-F8 | the correction's energy change is an exact per-marker channel; zero for full-orbit species | §4.2 |
| P3-F9 | On the periodic 16³ replica D vanishes at the constant mode and at 46 modes with two or more Nyquist components. | §5.2 |
| P3-F10 | the vacuum operator is inverted exactly by scalar screened-Poisson solves | §5.2 |
| P3-F11 | Uniform density permits sharply different iteration counts for lumped, consistent ensemble-mean and quiet-start mass operators. Dense Moon results in the lumped table do not predict production convergence. | §§5.1–5.5 |
| P3-F12 | The 18 model residuals illustrate the scale uF. An error enclosure for the measured residual decides certification at τ. | §3.2 |
| P3-F13 | the production GMRES does not restart inside a call, so its basis grows with the iteration count; it is not re-entrant | §3.1, §5.1 |
| P3-F14 | ion acoustic at T_e/T_i = 1 decays by 1/e in 0.37 periods; decidability must be shown a priori | §7.2 |
| P3-F15 | GCV-07's "injection moments" duplicate GCV-18 | §7.1 |
| P3-F16 | "the GCV-10 budget" of GCV-08 and GCV-14 is undefined after D27 | §7.3 |
| P3-F17 | document inconsistencies: the missing preconditioner card; which \|Ω_e\|Δt = 10 runs converged; F2 dropped from the v4 gate list; two sets of c_sim values; `PARAM.XML` says the `#DIVE` default is true while the code default is false; `ecsim/README.md` says a standalone test's trace contains the Poisson solves, which the FLUID-only guard excludes | §5.7, §6, §8 |

---

## 12. Decisions

**Decision record (2026-11-30).** The decisions below were presented in the chat with their recommendations. The user wrote: "accept recommendations for D38-D41 and D18". Accepted:
1. **D38:** two preconditioner classes with separate deadlines. The cheapest sufficient candidate for periodic uniform plasma is built first, for GCV-06 v4 and the D1 guard. For bounded domains the target is at most 100 applications of the operator per solve. The candidate for each class is chosen at G-3c from production matrices and presented to the user before P3-WI-5 starts.
2. **D39, provisionally:** when the electrons are guiding centres, the Gauss correction displaces the full-orbit ions (B). Variant (A) is run as a declared comparison in GCV-14. Final at G-3a.
3. **D40, provisionally:** the present boundary-cell treatment (a) for the correction potential, generalized to domain faces and to cells next to a body. Final at G-3a.
4. **D41:** GCV-13 part B is deferred until an application asks for a reduced-c run. P3-WI-8 is not part of Phase 3.
5. **D18:** form (a) of the GCV-06 criterion F5, per quantity, with an a-priori bound under the support rule 10. It weakens nothing; cases whose amplitude window is empty are declared undecidable before the run and excluded only with the user's approval (`GCV06_V4_PLAN.md` §8–§9).

An accepted decision fixes the design route. The acceptance threshold of each test is still frozen in its README before the first run. Nothing was run or changed in production when this record was written.

| ID | Decision | Options | Recommendation (basis) | Needed before | Status |
|---|---|---|---|---|---|
| **D38** | iteration target and preconditioner route | one method for all classes; two classes with separate deadlines | **two classes**: the cheapest sufficient candidate for periodic uniform plasma first (GCV-06 v4, D1 guard); ≤ 100 applications per solve as the target for the bounded class; the candidate chosen at G-3c from production matrices (§5.5; P3-F11) | P3-WI-5 | **accepted 2026-11-30** |
| **D39** | species displaced by the Gauss correction when the electrons are guiding centres | (A) GC electrons; (B) full-orbit ions; (C) both | **(B), provisionally**: preserves GC positions and instantaneous full-orbit kinetic energy, with subsequent ion transport measured; (A) run as a declared comparison; final at G-3a from measured statistics (§4.5) | P3-WI-3 | **accepted provisionally 2026-11-30**; final at G-3a |
| **D40** | correction potential at non-periodic faces | (a) boundary-cell layer as today; (b) Neumann; (c) per face | **(a), provisionally**: pinned boundary layer, with a consistent standalone gradient proposed and a first-layer comparison required; final at G-3a (§4.5) | P3-WI-3 | **accepted provisionally 2026-11-30**; final at G-3a |
| **D41** | GCV-13 part B (c_sim sensitivity) | (i) now; (ii) defer until an application asks; (iii) drop | **(ii)** (§8) | P3-WI-8 | **accepted 2026-11-30**: (ii) |
| D18 | form of the GCV-06 criterion F5 | (a), (b), (c) of `GCV06_V4_PLAN.md` §9 | (a) (the plan's recommendation; unchanged) | the v4 freeze | **accepted 2026-11-30**: (a) |

The Phase-3 cards add residual certification, a read-only measurement stage in GCV-14 and a separate preconditioner qualification (GCV-25).

---

## 13. Roadmap reconciliation (2026-12-01)

The roadmap incorporates the decisions and the reviewed requirements below. The detailed numerical contracts live in §§3–7 and the whistler v4 plan.

| ID | Roadmap place | Edit |
|---|---|---|
| E3-1 | §3a | the inventory facts of §4.1; the typed error for a GC species until GCV-14 C; the measurement stage as its own work item; W_GL as a GCV-10 channel; P3-F2 with the no-loss and validity rules |
| E3-2 | §3b | Residual enclosures for E and Poisson, solver record and controls. |
| E3-3 | §3c | Compact vacuum symbol and its kernel, selection on production matrices, and separate D38 class targets. |
| E3-4 | §3d | GCV-25 added; GCV-07 without the injection moments; GCV-08's criterion restated; GCV-09's decidability rule; GCV-13 split into A (Phase 2) and B (D41); GCV-14 parts M and C |
| E3-5 | §3e | r10 k0.1 w10 listed as converged; F2 in the gate list; the closures of the plan's open items (§6) |
| E3-6 | §1.3 | rows D38–D41 with their status; D18 marked accepted (a). Also a dated line in `GCV06_V4_PLAN.md` §9 (done 2026-11-30) |
| E3-7 | §7.5 | the effort table of §2.3 |
| E3-8 | §8 | closure-map rows for P3-F1 … P3-F17 |

---

## 14. Open items

| ID | Item | Needed before | How |
|---|---|---|---|
| O3-1 | whether the periodic ghost-block particle lists survive `CorrectParticleLocation` (the inventory reads a possible list overwrite; not traced) | P3-WI-3 | code reading of the periodic exchange; a periodic run with the correction and a marker-count check |
| O3-2 | what `fix_plasma_node_boundary()` does to the corner density that the displacement reads | P3-WI-3 | code reading |
| O3-3 | Bound the actual gain by loading, mode and boundary layer, validate the density limiter, and compare the seven-point response with a matching-operator candidate if required. | G-3a | Spatially resolved limited deposit Jacobian, measured strength distributions, finite-duration oblique forcing and paired re-deposits on held-out loadings. |
| O3-4 | Test the known compact identity on actual periodic interior rows with corrCoeff = 0. Establish row actions separately at boundaries or with other settings. | G-3c | Mode-by-mode matrix action and manufactured RHS. |
| O3-5 | which residual certificates are required in the AVX, CUDA and MPI-multithread matvec builds | P3-WI-1 | user's build requirements |
| O3-6 | the time-discrete dispersion of the ion-acoustic wave for the θ = ½ scheme | GCV-09 freeze | derivation and oracle |
| O3-7 | the corner species density for GC markers: deposited in the common path of `ProcessCell` (l.~2658–2679); to be confirmed on the Phase-3 source | P3-WI-3 | code reading; (m1) of GCV-14 |
| O3-8 | whether `read_var` for `#DIVE` normalizes case, i.e. whether "f" turns the correction on | P3-WI-2 | code reading; the standalone setting does not use this parser |

---

## 15. Original design inventory (2026-11-30)

- **Files inspected** (read only): `pic_field_solver_ecsim.cpp` (Gauss path, solver calls, units), `pic_time_step.cpp`, `pic_fluid.cpp`, `srcInterface/LinearSystemCornerNode.h`, `srcInterface/LinearSystemCenterNode.h`, `ecsim/get_stencil.cpp`, `ecsim/README.md`, `share/Library/src/linear_solver_wrapper.f90` and `ModLinearSolver.f90` (not modified), `test/srcECSIMSolverControl`, `test/srcGCWhistler/README.md`, `test/srcGCUniformOscillation/README.md`, `GCV06_V4_PLAN.md`, the proposal, the roadmap, `PHASE2_DESIGN.md`. Three read-only inventories were delegated; the facts quoted in §3.1 and §4.1 for the correction sequence, the species filter, the displacement formula, the right-hand side, the guard and the divergence were re-read here.
- **Files changed:** this document; `proposal_checks/phase3_checks/` (3 scripts, 3 outputs, `env.txt`, `SHA256SUMS`). No production code, test, input or threshold.
- **Source revision:** HEAD `6f3fb72`. The staged Phase-2 plan and the uncommitted Phase-2 implementation edits that appeared in the working tree during this work are untouched.
- **Build / configuration:** none; no AMPS build or run.
- **Tests designed:** GCV-11 v3, GCV-14 (M, C), GCV-25, GCV-07, GCV-09, GCV-08; GCV-06 v4 by reference; GCV-13 B deferred (D41). **Tests run:** none.
- **Commands:** `/usr/bin/python3 -I <script>.py` for the three checks (Python 3.8.10, NumPy 1.17.4 in isolated mode).
- **PASS / FAIL / ERROR / SKIPPED:** 0 / 0 / 0 / 0. Every Phase-3 card is NOT RUN.
- **Unresolved:** the confirmation of D39 and D40 at G-3a; the candidate per preconditioner class at G-3c; O3-1 … O3-8; the literature check of §5.5. The roadmap reconciliation was subsequently completed (§13).
- **Missing production capability:** a standalone Gauss correction; any preconditioner beyond block Jacobi; a production solver record; a transform or multigrid infrastructure.
- **Data dependencies:** none (no observational data).

---

## Appendix A — replica / model checks (not production evidence)

Location: `src/pic/gyro/proposal_checks/phase3_checks/`. Interpreter: `/usr/bin/python3 -I` (Python 3.8.10; NumPy 1.17.4, the system package that isolated mode imports). Hashes in `SHA256SUMS`; `env.txt` records the environment.

| Script | What it checks | Key results |
|---|---|---|
| `residual_floor.py` | the attainable true residual on the model operator of roadmap A.3 (dense, periodic 6³), nine regime and density combinations, two right-hand sides; against u(‖\|A\|\|x\|‖ + ‖b‖)/‖b‖ and against κ·ε | residual of a backward-stable solve = 1.2–4.1 × u·F in 18 cases; κ·ε above it by up to 6e4 |
| `precond_candidates.py` | the vacuum identity; the modes on which K vanishes; applications of L for five preconditioner candidates on a 16³ grid with a density hole, GMRES with 200 Krylov vectors per call | identity to 2.5e-11; 47 of 4096 modes; the table of §5.3 |
| `gauss_review.py` | Signed two-push ledger, limited correction, mode leakage, wall gradient, perpendicular midpoint, dispersion and solve sizing | Exact ledger closure. Oblique gains 151/160 and 153/160 at two constant strengths. At 16 cells per wavelength the tighter GCV-07 points give θcΔt/h of 361.881 and 3452.318. |
| `gcv07_cold_oracle.py --self-check` | Perpendicular cold periodic eigenmode with the face-averaged curl and consistent corner-CIC response | Full-orbit ion rotation, polarization ON/OFF, continuum dielectric, discrete midpoint energy and second-order spatial convergence. |
| `physics_cards.py` | the lower-hybrid frequency of the GC model against the full cold root; the time-discretization shift; the plasma dispersion function (three self-tests) and the ion-acoustic roots | ω_GC/\|Ω_e\| = 0.022259 and 0.023333; shift ≤ 2e-3 for ωΔt ≤ 0.155; the table of §7.2 |

From the Appendix A directory, run `OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -I gauss_review.py`. Its manufactured signed ledger closes exactly and substituting the one-push charge gives a mismatch of −15/56 in its normalized units. It also exercises the correction with limited marker strengths and computes the two GCV-07 field-solve coefficients. Compare standard output with the archived expectation. [Source](proposal_checks/phase3_checks/gauss_review.py) · [Expected output](proposal_checks/phase3_checks/gauss_review.out.txt)

Run `OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -I precond_candidates.py --consistent-mass` for the mass-symbol comparison and `OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -I physics_cards.py` for the kinetic and Boltzmann-electron damping comparison in §7.2. Verify the file hashes with `sha256sum -c SHA256SUMS`. Linked operator dumps, per-case solver and error budgets, and formal qualification remain outstanding. [Mass comparison](proposal_checks/phase3_checks/consistent_mass.out.txt) · [Physics controls](proposal_checks/phase3_checks/physics_cards.py) · [Hashes](proposal_checks/phase3_checks/SHA256SUMS)

Limits: uniform reference or lumped-density models, compact periodic stencils, small grids. None of these results is a statement about a production run.
