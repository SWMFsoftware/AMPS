# Phase 3 design: field-solve robustness and charge

| Item | Value |
|---|---|
| Date | 2026-11-30 |
| Status | **Design document, first version. Decisions D38–D41 and D18 accepted by the user on 2026-11-30** (§12); D39 and D40 are accepted provisionally and become final at the derivation gate G-3a. Not yet reviewed externally. It changes no production code, test or threshold. Every acceptance rule is a **proposal**, frozen in the README of its test before that test's first run (AGENTS.md). Phase 3 starts on the user's go-ahead after the Phase-2 gates; the parts that may start earlier are named in §2.2 |
| Parents | `PHASES_2_5_ROADMAP.md` §3 (3a–3e, the §3d cards), §1.3, §1.4, §7, §8; `PHASE2_DESIGN.md` §12 (effect on Phase 3), §9.5 (D29), §13 (D36, D37); `GCV06_V4_PLAN.md`; `PHASE1B_SOLVER_DESIGN.md`; `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` (F8, F9, F10, D9, §8 cards) |
| Source read | **HEAD `6f3fb72`**. SHA-256 of the HEAD versions: `pic_field_solver_ecsim.cpp` 38383ab6…, `srcInterface/LinearSystemCornerNode.h` 8bdd16df…, `srcInterface/LinearSystemCenterNode.h` d730ba78…, `pic_time_step.cpp` 6211e90e…, `pic_fluid.cpp` 7048b5f6…, `GCV06_V4_PLAN.md` 62daa5f0…, `test/srcECSIMSolverControl/README.md` 74485d7e…. "l. N" refers to these versions. While this document was written, the Phase-2 implementation started in the working tree (WI-1 edits in `pic_field_solver_ecsim.cpp` and others, uncommitted, by another work stream); those edits already shift the line numbers of that file. The inventory of §3.1 and §4.1 is repeated on the Phase-3 source before coding |
| Numerical support | `proposal_checks/phase3_checks/`: 3 scripts and their outputs (Appendix A). They are **replica/model checks, not production evidence** |
| Labels | GCV-xx are provisional and unregistered; they are not srcMoon U/I IDs. The roadmap's labels are used. One new label is proposed: **GCV-25**, the preconditioner qualification, because the roadmap names "the §3c preconditioner card" as a predecessor but lists none (P3-F17) |
| Rule | Anything not established is an **open item (O3-n)** or a **user decision (D-n)**. Durations are planning estimates. Every a-priori bound must be ≤ threshold/10 (the project support rule); otherwise the item is ERROR "not decidable", declared before the run |

---

## 0. Summary

**What Phase 3 delivers.** The roadmap's goal is a model that is "charge-controlled and solver-controlled at production resolution". Three Phase-3 gates are also conditions for removing the D1 guard (roadmap §1.4): GCV-11, GCV-14 and GCV-06 v4.

**Work items** (§2):

| WI | Roadmap | Content | Gate |
|---|---|---|---|
| P3-WI-1 | 3b | finish solver control: an automatic tolerance floor, a production solver record, control of the Poisson solve | GCV-11 v3 |
| P3-WI-2 | 3a | Gauss's law, measurement stage: one unit contract, the residual, the per-species continuity defect, the D29 path-sum derivation; no particle is moved | GCV-14 M |
| P3-WI-3 | 3a | Gauss correction with GC markers, standalone boundaries; derivation gate G-3a first | GCV-14 C |
| P3-WI-4 | 3c | preconditioner selection on production matrices; derivation gate G-3c | the candidate per class (route fixed by D38) |
| P3-WI-5 | 3c | preconditioner implementation | GCV-25, GCV-11 v3 counts |
| P3-WI-6 | 3e | GCV-06 v4 (`GCV06_V4_PLAN.md`) | GCV-06 v4 |
| P3-WI-7 | 3d | physics cards: lower hybrid, ion acoustic, thermal noise | GCV-07, GCV-09, GCV-08 |
| P3-WI-8 | 3d | c_sim sensitivity (GCV-13 part B); **deferred** (D41), not part of Phase 3 unless an application asks | GCV-13 B |

**Main findings of this design** (full list §11):
- **The existing Gauss correction would move GC markers today, unchecked** (P3-F1). It displaces species 0 and never asks what species 0 is. Only two unrelated guards stand in the way.
- **It runs after every validity check Phase 2 and Phase 5 add, and before the deposit** (P3-F2). A marker validated at its injection endpoint, or a parent kept after a refused conversion, can be displaced by up to 0.1 cell before the deposit reads the fields. It also deletes a marker whose corrected position has no block, without any record.
- **The roadmap's tolerance floor τ ≥ C·κ·ε is pessimistic by up to five orders of magnitude** (P3-F12). The attainable residual follows u(‖|A||x|‖ + ‖b‖)/‖b‖, which needs no condition-number estimate. The replica finds the residual of a backward-stable solve within a factor 1.2–4.1 of it in 18 cases.
- **No single-level preconditioner is robust across the regimes** (P3-F11). In the replica the existing mass-block preconditioner works in dense plasma and in a density hole at the Moon, fails at uniformly low density, and needs about 1000 applications or does not converge at Enceladus density.
- **Two structural facts for the preconditioner design.** The vacuum operator is inverted exactly by scalar screened-Poisson solves (P3-F10). The curl-curl operator is blind to 47 of 4096 Fourier modes that are not gradients, so a gradient-space correction alone cannot complete a multigrid smoother (P3-F9).
- **Ion acoustic at T_e/T_i = 1 is damped by 1/e in 0.37 periods** (P3-F14). A 5 % frequency and damping measurement there is unlikely to be decidable; the card must establish that before the run.

**Decisions** (§12), all accepted on 2026-11-30 as recommended: D38, two preconditioner classes with the periodic one first; D39, the Gauss correction displaces the ions when the electrons are guiding centres (provisional, final at G-3a); D40, the present boundary-cell treatment of the correction potential (provisional, final at G-3a); D41, GCV-13 part B deferred; D18, the per-quantity form (a) of the GCV-06 criterion F5.

**Effort.** 21–38 agent-days without the deferred P3-WI-8 (§2.3), against 19.5–33 in the roadmap. The spread comes from the preconditioner route.

---

## 1. Starting point, constraints, conventions

### 1.1 State assumed at the start of Phase 3
- Phase 2 is closed: its gates PASS on one source (GCV-02, GCV-10, GCV-12, GCV-17, GCV-19, GCV-22, and GCV-24 for the multi-rank bounded class), with the P2-F9 fix (D28) in.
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
 ├─► P3-WI-2 Gauss measurement ─► GCV-14 M ─► G-3a (confirms D39, D40) ─► P3-WI-3 ─► GCV-14 C
 │                                                              (decides the 3a switch of GCV-06 v4)
 └─► P3-WI-7 physics cards (GCV-07, GCV-09 after GCV-05; GCV-08 after GCV-10 and GCV-14 M)
     P3-WI-8 GCV-13 B deferred (D41)
```

**Critical path to the D1 guard.** P3-WI-4 → P3-WI-5 → P3-WI-6. GCV-06 v4 needs a preconditioner that works at |Ω_e|Δt ≥ 10; 16 of the 46 gate-relevant v3 runs did not converge (`GCV06_V4_PLAN.md` §1).

### 2.2 What may start before Phase 2 closes
None of these changes production results, and each is labelled development information until it is repeated on the Phase-3 source:
- P3-WI-4 stage 1 (the evaluation harness and the literature check);
- the G-3a derivations of P3-WI-2 and P3-WI-3;
- the oracles of P3-WI-7;
- work packages A and B of `GCV06_V4_PLAN.md` (the plan already says so).

### 2.3 Effort (planning estimates, agent-days, including tests)

| WI | Estimate | Roadmap §7.5 |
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
  - the automatic floor rule;
  - any record outside test drivers: no production code writes `LinearSolverReport` anywhere, although roadmap §3b asks for it "in the run manifest";
  - any control of the Poisson solve of the Gauss correction: tolerance 1e-2 hard-coded, no true residual (`pic_field_solver_ecsim.cpp` l.5065–5068; P3-F6).
- **GCV-11** (`test/srcECSIMSolverControl`, v2 PASS) qualifies the correctness of the control on three periodic systems. It does not contain the scans or the density hole of the roadmap card, non-periodic boundaries or the Poisson solve (its README §12).

### 3.2 The automatic tolerance floor

**Problem.** Four τ rules exist in the tests, with C = 10, 50, 100 and a γ₈₂ form, each built on a bound of κ. The roadmap asks for τ ≥ C·κ_est·ε with κ_est from "a few Lanczos/Arnoldi steps". Production has no estimate of σ_min, and the SWMF GMRES does not return its Hessenberg matrix.

**Proposal: a floor from the residual's own rounding bound.** For the computed x̂,

```
fl(b − A x̂) = b − A x̂ + δ,    |δ| ≤ γ_{m+2} (|A||x̂| + |b|),    γ_k = k u/(1 − k u),  m = 81,  u = 2⁻⁵³
F = ( ‖ |A||x̂| ‖₂ + ‖b‖₂ ) / ‖b‖₂ ,        ρ_floor = γ_{m+2} F
```

- A tolerance below ρ_floor cannot be certified by the computed residual: the rounding of the residual evaluation is as large as the tolerance. This is the same bound GCV-11 uses for its (i_ρ) criterion and GCV-05 v3 for its constant (m + 2)u.
- F needs one product with |A| and x̂. It needs no σ_min. Since ‖|A||x̂|‖/‖b‖ ≤ ‖|A|‖‖A⁻¹‖, F is never above the κ-type quantity of the test rules; it is far below it for right-hand sides that do not excite the small singular values.
- **A-priori evidence** (`phase3_checks/residual_floor.out.txt`). On the model operator of roadmap A.3, 6³ periodic grid, nine regime and density combinations, two right-hand sides each: the residual of a backward-stable solve is 1.2 to 4.1 times u·F in all 18 cases. κ·ε overestimates it by up to 6e4 (Enceladus, n/n0 = 10⁻³, b = Lx: ρ = 9.3e-16, κ·ε = 5.3e-11).

**Rule (proposed).**
1. After each solve, when the check is enabled, compute F and ρ_floor.
2. If the declared Tol < ρ_floor, the solve has the new status `TolBelowFloor`. Under `ResidualPolicy::Error` the run stops with a typed message that names Tol, ρ_floor and F. This is the roadmap's "configuration ERROR, not a silent pass".
3. The record of the solve carries F, ρ_floor and the margin Tol/ρ_floor.
4. A test may still declare a larger a-priori τ from its own conditioning analysis. The floor is a necessary condition, not the test's support bound.

**What it does not do.** It does not say that ρ ≤ Tol implies a small error in x; that needs κ and stays in the tests' a-priori analysis. It replaces only the roadmap's κ_est for the question "is this tolerance attainable".

### 3.3 Production record
- A read-only writer of `LinearSolverReport`: one line per solve to a named file on rank 0 (step, status, Tol, ρ per call, iterations, restarts, preconditioner, F, ρ_floor), and the run totals at the end. Off by default.
- The same writer serves the Poisson solve once it reports (§3.4).
- AMPS has no production run manifest; this file is the solver part of one. A general manifest is not Phase-3 work.

### 3.4 Control of the Poisson solve
- `cLinearSystemCenterNode::Solve` gets the true residual and the report of the corner-node class; the tolerance becomes a named setting with the present 1e-2 as its default.
- With the periodic null space removed (§4.4), the residual is computed on the projected system.
- Default behaviour is unchanged: the same wrapper call, the residual computed read-only.

### 3.5 Bit identity and cost
- Floor check off: no change. Floor check on: one extra |A| product per solve, read-only; x is unchanged.
- The |A| product reuses the ordered compact view (`ordered_sparse_matvec.h`). It is implemented for the default CPU build; the AVX, CUDA and MPI-multithread variants keep a typed "not available" until they are needed (GCV-11's README lists them as not covered already).

### 3.6 Test card GCV-11 v3 (roadmap label) — solver control, floor and counts

| Field | Specification |
|---|---|
| ID / name | GCV-11 v3, "ECSIM linear-solver control: tolerance floor, production record, iteration counts" |
| Purpose | (i) the floor rule classifies a tolerance below the rounding bound; (ii) the production record equals the in-memory report; (iii) the Poisson solve reports a true residual; (iv) iteration counts over the roadmap's scans and a density hole are recorded (reported; they feed D38) |
| Production capability | P3-WI-1; Phase-1b solver control |
| Entry points | `PIC::TimeStep()`; `ECSIM::LinearSolverSettings`; the thin adapter of `test/srcECSIMSolverControl` |
| Configuration | the v2 fixture (8×8×32 periodic, e⁻ and H⁺) and cases a, b, c; new: scans of cΔt/h, ω_peΔt and Ω_eΔt around case c, and a density-hole case (a declared profile, GC electrons); NORM and SI; np 1 and 4 |
| Independent oracle | (i) F and ρ_floor recomputed by the adapter in long double from the stored matrix and x̂; (ii) the v2 references; (iii) the Poisson residual recomputed in long double; (iv) none (reported) |
| Controls | deterministic; negative controls: Tol = ρ_floor/2 must give `TolBelowFloor` and, with policy Error, the typed stop; Tol = 2ρ_floor must not |
| Metrics | \|F_prod − F_ld\|/F_ld; the status of each control; equality of the record file and the report; iteration counts per case and preconditioner |
| Acceptance (proposed) | F to 1e-12 relative; every control classified as declared; record equal to the report in every field; all v2 criteria unchanged and still met |
| A-priori support | F is a sum of non-negative terms: relative rounding ≤ γ_{m+1} ≈ 9e-15 ≤ 1e-13 ✓ |
| Expected failure modes | F from the Arnoldi estimate's x instead of the unpacked x̂; the \|A\| product in a different element order than the matvec (harmless for F, but checked); a floor check that changes x |
| Predecessors | GCV-11 v2 PASS; for the density-hole counts with a new preconditioner, P3-WI-5 |
| Artifacts | `test_output/gc_pic/GCV-11/<UTC>_v3/` |
| Status semantics | AGENTS.md; counts are reported and never gate |

---

## 4. P3-WI-2 and P3-WI-3: Gauss's law with guiding-centre markers (roadmap 3a)

### 4.1 Inventory of the existing path
All in `pic_field_solver_ecsim.cpp`.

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

**P3-F1, species 0 is moved without asking what it is.** The filter is `spec != 0`. With GC electrons as species 0, the correction would set new guiding-centre positions today. Two unrelated guards prevent it: the D1 guard on GC + ECSIM, and the FLUID-only guard. `PHASE2_DESIGN.md` §9.3 says "`divECorrection` is not supported for GC species"; no code enforces that. **Phase-3 rule:** until GCV-14 C passes, `divECorrection` with a GC species present is a typed error, in code.

**P3-F2, the correction runs after the validity checks and before the deposit.**
- Row 11a follows the injection endpoint checks of WI-7, the owner hook of D36 and the Phase-5 conversion checks, and precedes the deposit (§1.3).
- A marker accepted at its endpoint, or a parent retained after a refused conversion, can then be displaced by up to 0.1 cell before `ProcessCell` evaluates its response. Where b·∇×b varies over a cell, a marker inside the D32 margin can leave it.
- A particle whose corrected position has no block is **deleted** (l.5340–5384), with no record. A numerical correction then changes the particle number.
- Design consequences are in §4.5.

**P3-F3, the periodic Poisson problem is singular and nothing handles it.** A periodic domain has no boundary cells, so the 7-point Laplacian has the constant null vector. Solvability needs Σ rhs = 0. Σ div_h E = 0 on a periodic grid, so the condition is zero total charge, which holds only to round-off.

**P3-F4, the SI path mixes units** (roadmap §3a; details from the code): div E is E_SI over centimetres; the net charge is statC per cubic metre; positions in metres receive a displacement in centimetres; `xNode = xmin + dx·index` uses dx in centimetres; `isBoundaryCell` gets dx in centimetres. The comment at l.692–693 says the mixing was fixed in `PoissonGetStencil` only. The SI path has never run.

**P3-F5, a silent precondition.** See §4.1; also, the density ρ_0 is the previous deposit's, at the positions before the push.

**P3-F6, no control of the Poisson solve.** §3.4.

**P3-F7, three different discrete operators.** The residual uses the 4-corner-averaged divergence; the potential solves a 7-point Laplacian; the marker displacement uses a nearest-corner gradient; the charge responds through the cell-centred linear deposit. So one application does not remove the residual of a Fourier mode by the factor ε. It removes it by a mode-dependent factor that tends to ε at long wavelength and to 0 at the grid scale. G-3a derives that factor (§4.6 item 3).

**P3-F8, the energy change of the correction is an exact channel.** E and B are untouched. A full-orbit particle keeps its velocity, so its kinetic energy does not change. A GC marker keeps v∥ and μ, and its energy changes by

```
ΔW_GL,p = w [ μ ( |B_h(X + δX)| − |B_h(X)| ) + (polarization ON) ½ m ( |v_E(X + δX)|² − |v_E(X)|² ) ]
```

evaluated with the deposit's fields before and after. This is the "energy change caused by the correction" of roadmap §3a item 2: a channel W_GL of the GCV-10 budget, computable exactly per marker, and zero if only full-orbit species are displaced.

### 4.3 What D29 leaves to Phase 3
- **Model (accepted):** ∇·E = 4π(ρ_i + ρ_markers); the markers carry the polarization displacement.
- **Still required** (`PHASE2_DESIGN.md` §9.5, O-12): the path-sum derivation of the polarization displacement; the initialization rule for E⊥⁰ ≠ 0; the bound on the injection offset. They precede G-2c in Phase 2. Phase 3 uses their result and does not repeat them.
- **Phase-3 measurement:** the discrete continuity defect of the GC markers. The mover transports with V_t(X*), while the deposited current uses V̄ at X^{n+1/2}. So the charge change from the actual end points and −Δt div_h J differ, on top of ECSIM's own non-conservation for full-orbit particles.

### 4.4 P3-WI-2: the measurement stage (no particle is moved)

**Changes.**
1. **One unit contract** (roadmap prerequisite). Every operand of the path is Gaussian: E·E_conv over centimetres, charge in statC per cm³, lengths in centimetres inside the path and converted once at the particle. NORM is unaffected (all factors 1). Positions stay in the mesh unit; the displacement is converted before it is added.
2. **F15 and F28.** The charge uses the single conversion of WI-2. The deposit uses the stencil's cell pointers, with a typed exit on a non-uniform stencil.
3. **A read-only residual diagnostic**, enabled by a named standalone setting (no coupler): ρ_new, div_h E^{n+1}, R = div_h E − 4π ρ̄ per cell; norms per step to the record of §3.3. It does not solve and does not move anything.
4. **The continuity defect**, per species and step, at every centre: D_s = Δρ_s + Δt div_h J_s, with Δρ_s from the positions before and after the push and J_s from the deposit hook's per-species current. Reported for the GC species and for the ions separately.
5. **The periodic compatibility number** Σ R / Σ|R|.

**Why a separate stage.** The design of the correction (which species, how strong, which boundary model) depends on numbers nobody has: the size of the residual and of the GC defect per step on the gated source, and their growth. Measuring first is also what the roadmap asks ("before the correction is designed, two things are measured").

### 4.5 P3-WI-3: the correction

The design below is what G-3a examines. Items marked D-n are user decisions; D39 and D40 were accepted provisionally on 2026-11-30.

1. **Which species is displaced (D39).** Options:
   - (A) the GC electrons, as species 0 today and as GL-ECSIM does for full-orbit electrons;
   - (B) the full-orbit ions;
   - (C) both, weighted.

   Facts:
   - The Poisson problem and the size of the displacement are the same for a quasi-neutral plasma: |δx| = ε|∇φ|/(4π|ρ_s|) with |ρ_e| ≈ |ρ_i|.
   - (A) displaces guiding centres **across B**. Physical cross-field motion of a GC electron per step is v_EΔt, far below a cell, so a correction of up to 0.1 cell per step can exceed it. Its random part acts as a numerical cross-field diffusion of the electrons. (B) moves ions whose gyroradius is far above the cell in the Moon and Enceladus regimes.
   - (A) changes the GC energy by W_GL (P3-F8); (B) changes no energy.
   - (A) can move a validated GC marker out of its validity margin (P3-F2); (B) cannot.
   - The defect that the correction removes is expected mainly in the GC species (§4.3), which argues for (A) only if one wants the species that erred to be the one moved. Gauss's law does not need that.

   **Accepted provisionally (D39, 2026-11-30): (B)** when the electrons are guiding centres, with (A) run as a declared comparison in GCV-14 so that the choice rests on measured displacement statistics. It becomes final at G-3a, or returns to the user if the measurements speak against it.
2. **The corrected species is named**, not "species 0". The setting names it; the code checks its charge sign against the declaration and that it is not a GC species unless (A) or (C) is chosen.
3. **No loss by correction.** A displacement whose end point has no block, lies in a body, or lies outside the domain is not applied; the marker keeps its position and the event is counted. The same holds for an end point outside the exchange layer.
4. **Validity after displacement,** only if GC markers are displaced: the response is re-evaluated in the deposit's mode at X + δX; on failure, or outside the D32 margin for a marker that was inside it, the displacement of that marker is not applied and the event is counted. No marker is deleted or flagged by the correction.
5. **Periodic domains.** The mean of the right-hand side is removed, the mean of φ is fixed to zero, and the removed mean is recorded (§4.4 item 5). A mean above a declared round-off bound is a typed error: a net charge cannot be corrected by moving particles.
6. **Bounded domains (D40).** Options for the correction potential at a non-periodic face:
   - (a) the present boundary-cell treatment: φ = 0 in the outermost cell layer, zero normal gradient for the particles there, no displacement and no residual in that layer;
   - (b) homogeneous Neumann at the face, so that no displacement crosses it; singular like the periodic case, with the same compatibility condition, which an open boundary does not satisfy;
   - (c) per face: (b) at closed faces and (a) at inflow and outflow faces.

   **Accepted provisionally (D40, 2026-11-30): (a)**, generalized from the coupler region to the domain faces and to the cells next to a body. It becomes final at G-3a. It is the tested behaviour, it always has a solution, and it leaves the boundary layer, where injection and absorption change the charge by design, alone. G-3a checks it against the standalone E boundary rows (`get_stencil.cpp`, Dirichlet and Neumann).
7. **The strength ε, the cap 0.1 and γ = 0.51 become named settings** with the present values as defaults. The cap uses each direction's own cell size (today Δx_0 for all three).
8. **The energy channel W_GL** is recorded per step (zero under (B)) and enters GCV-10's budget as an exact channel.
9. **Records per step:** ‖R‖ before and after, the number and rms of displacements, the capped fraction, the rejected displacements of items 3 and 4, W_GL, the Poisson report.

### 4.6 Derivation gate G-3a (before coding P3-WI-3; reviewed by the user)
1. **The measured defects** of GCV-14 M: size, growth and spectrum of R with the correction off; the share of the GC species.
2. **Confirmation of D39 and D40**, with the measured displacement statistics of (A) and (B) from a prototype run on the gated source. If the statistics speak against (B) or (a), the choice returns to the user.
3. **The reduction factor per Fourier mode** on a uniform plasma, from the four discrete operators of P3-F7: g(k) = 1 − ε·S_dep(k)·[D_part(k)·G_φ(k)]/λ₇(k). The card's support bound for the residual uses it.
4. **Interaction with the push.** The deposit of row 12 reads the corrected positions, and the next push starts from them, so the deposit/push consistency (M1) is unaffected. To be shown: the E^n snapshot and the polarization term at the displaced position; the stored lagged quantities of WI-5 (ṡ, M_v) for a displaced GC marker under (A).
5. **The equivalent diffusion** of the displacement, D_GL ≈ ⟨|δX⊥|²⟩/(2Δt), against the physical cross-field transport of the fixture; under (A) for electrons, under (B) for ions.
6. **Order of row 11a** relative to the D36 hook and `setParticle_BC`, and what a pending record means to the correction (it must not be displaced before its owner has accepted it).

### 4.7 Test card GCV-14 (roadmap label) — Gauss residual control

| Field | Specification |
|---|---|
| ID / name | GCV-14, "Gauss's law with GC markers: residual, continuity defect, correction". Part **M** (measurement, P3-WI-2) and part **C** (correction, P3-WI-3) |
| Purpose | M: the residual and the per-species continuity defect are computed correctly, in one unit system, and reported. C: with the correction the residual stays bounded at a declared level; no marker is lost or invalidated by it; its energy change equals W_GL |
| Production capability | the Gauss path of §4.1 after P3-WI-2/3; the deposit hook (D24 family); the persistent identifier (D37) |
| Entry points | `PIC::TimeStep()`; the standalone Gauss settings; for the manufactured case, the production `ComputeNetCharge`, `ComputeDivE` and right-hand side through a thin adapter |
| Configuration | (m1) **manufactured residual**: a prescribed corner E and a prescribed marker lattice with known div_h E and ρ, no time step; SI, NORM-1 and NORM-2 from one physical fixture. (m2) GCV-05 cases C1–C3 and the GCV-10 thermal case, periodic, correction off, ≥ 2000 steps. (c1) as (m2) with the correction on, variants (A) and (B). (c2) bounded: the GCV-19 FD/B0 fixture. (c3) a nonuniform-B fixture where a displacement can change a GC marker's validity; with a body or a wall for the no-loss rule. np 1 and 4 |
| Independent oracle | (m1) exact rationals for div_h E, ρ and R. (m2) an independent deposit of the marker dumps (Python) for ρ, Δρ_s and div_h J_s. (c1–c3) the same residual oracle on the dumps before and after the correction; W_GL from the dumps and the fields; the reduction factor of G-3a |
| Units / frame | Gaussian inside the path; box frame; the residual at t^{n+1} with ρ̄ = γρ_new + (1 − γ)ρ_old |
| Controls | deterministic start; ≥ 8 seeds for the trend of (m2) and (c1); negative controls: the correction with a GC species before GCV-14 C must stop with the typed error; a net charge above the bound in a periodic box must stop |
| Metrics | (m1) relative error of R against the exact value, per unit system. (m2) ‖R‖ per step and its growth; ‖D_s‖ per species. (c1) ‖R‖ per step; the measured reduction against g(k); the displacement statistics; W_GL against the GCV-10 residual. (c3) counts of rejected displacements; marker count; tag set before and after |
| Acceptance (proposed) | M: (m1) ≤ 1e-12 relative in SI and NORM; the continuity defect equal to the oracle's to the deposit's round-off bound. The sizes are reported, not gated. C: ‖R‖ ≤ a level declared from G-3a over the whole run, against unbounded growth without the correction; marker count and tag set unchanged by the correction in every step; no deposit stop; the energy budget of GCV-10 closes with W_GL as a channel, to GCV-10's own threshold |
| A-priori support | (m1) sums of ≤ 8 corner terms and ≤ 27 deposit terms: γ ≈ 3e-15 ≤ 1e-13 ✓. The level of C is not known before M; it is derived at G-3a and must have a support factor 10 |
| Expected failure modes | mixed units in SI (P3-F4); the constant null vector in a periodic box; a deleted marker; a displaced marker that stops the deposit; a species-0 assumption; W_GL missing from the budget; the 7-point potential applied with the wrong sign of γ |
| Predecessors | WI-2 (F15), GCV-10, GCV-19; for C, G-3a and D39, D40 |
| Artifacts | `test_output/gc_pic/GCV-14/<UTC>_M/`, `<UTC>_C/` |
| Status semantics | AGENTS.md. Part M alone does not satisfy the D1-guard condition; part C does |

### 4.8 Risks
- The defect may be too small to need a correction in the tested regimes. Then GCV-14 C still has to show bounded growth over the run length that applications use; if it does without a correction, the user decides whether the correction stays off (an outcome, not a failure).
- Under (A), the equivalent diffusion may be unacceptable; (B) is the accepted provisional choice (D39).
- The boundary-cell treatment may leave a residual layer at bodies; reported in (c3), Phase-6 relevance.

---

## 5. P3-WI-4 and P3-WI-5: preconditioning at true c (roadmap 3c)

### 5.1 What is known
- **Sizing (roadmap A.3).** κ(L) is 2–3 in dense Moon plasma, 10³–4×10⁴ at low density and in vacuum at the Moon, 3.5×10³–2.6×10⁵ at Enceladus.
- **Measured.**
  - GCV-11: `BlockJacobiMass` cuts the iterations 4.2× in the mass-dominated case b and costs 1.7–1.9× in the curl-curl-dominated case c.
  - GCV-06 v3: 16 runs did not converge in 4 calls of 4000 iterations.
  - GCV-06 v3b: with `BlockJacobiMass`, 8 of 15 runs stop, including two that converge without it; the quiet-start mass symbol nearly vanishes at the x/y Nyquist modes, and min|eig(AP⁻¹)| falls to 1.6e-3.
- **Infrastructure.** AMPS has no multigrid, no FFT and no other preconditioner. The SWMF library's block-ILU family needs a 7-point block layout and left preconditioning, and is not usable for the 81-entry stencil without an adapter. No HYPRE is installed.
- **Hazards for a nested method** (P3-F13). The SWMF GMRES keeps its basis in module-private saved arrays and is not re-entrant; `linear_solver_matvec_c` is one global pointer; `SolveControlled` refuses re-entry. An inner Krylov solve must be AMPS-side code.

### 5.2 Two structural facts (new)

**P3-F10, the vacuum operator reduces to scalar solves.** With D the symbol of the face-averaged difference and K = |D|² I − D̄ Dᵀ,

```
(I + a² K)⁻¹ = (1 + a² |D|²)⁻¹ ( I + a² D̄ Dᵀ ),        a = θ c Δt / h
```

checked over all modes for three values of a (`phase3_checks/precond_candidates.out.txt` (1), 2.5e-11). In real space: one constant-coefficient screened-Poisson solve per field component, applied to r + a² grad(div r). The scalar operator is symmetric positive definite.

**P3-F9, the curl-curl operator has a kernel beyond the gradients.** K vanishes on every gradient, and also, for all three components, on the modes with two or more wave-number components at the Nyquist value: 47 of 4096 modes on a 16³ grid ((2)). On these the operator is I + M alone. A smoother with a large diagonal does not damp them, and a correction in the space of discrete gradients does not reach them. They are the same modes on which `BlockJacobiMass` failed in GCV-06 v3b. A multigrid design needs a third ingredient for them, or leaves them to the outer Krylov method.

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

P0 is the mass block (`BlockJacobiMass`); V the vacuum operator of P3-F10; P0∘V the two applied in sequence; Ref the exact inverse of the uniform operator with the mean density. The hole to n = 0 differs from the hole to 10⁻³ by at most 2 applications.

**P3-F11, reading.**
- No single-level candidate is robust. P0 is the best cheap choice where the plasma is dense, and in the Moon-regime hole it stays under 100. It is the worst choice at uniformly low density.
- V is exact in vacuum and good at low density, and useless in dense plasma.
- Applying P0 and V in sequence is not a substitute for a method that knows the local density.
- Ref is exact for a uniform plasma. With a 10³ density contrast it needs 45–51 applications at the Moon and 126 at Enceladus.
- At Enceladus density nothing but an operator-aware solve comes near the target: about 1000 applications at best in uniform plasma, and no convergence within 2000 in the hole.

**Limits of the replica.** Lumped mass matrix (the production one couples 27 corners and has the lattice structure that defeated P0 in GCV-06 v3b); composed curl symbol, not the production stencil (the inventory finds that the production loops use the legacy compact Laplacian and grad-div stencils, O3-4); a 16³ grid with a 4-cell hole; periodic; no bodies. It ranks ideas; it does not predict production counts.

### 5.4 Candidates for the selection

| | Candidate | Applies to | Cost to build | Expected reach |
|---|---|---|---|---|
| C1 | `BlockJacobiMass` (exists) | all | 0 | dense plasma |
| C2 | vacuum-operator solve V (P3-F10) with a scalar screened-Poisson solver | periodic with an FFT; bounded with a scalar multigrid | medium | vacuum and low density |
| C3 | uniform-reference solve Ref | uniform periodic boxes only (needs an FFT or a block-circulant solve) | low–medium | uniform plasma, so the GCV-06 class |
| C4 | a density-aware combination of C1 and C2 (local switch or blend) | as C2 | medium | to be measured; P0∘V is not it |
| C5 | geometric multigrid on L itself, with a smoother that treats the kernel of K (P3-F9) | uniform meshes; bodies and rank faces to be designed | high | all regimes, if the smoother works |
| C6 | auxiliary-space / H(curl)-class methods of the literature | their theory is for edge elements; ECSIM is nodal and collocated | high | unknown for this discretization |

### 5.5 Route (decision D38, accepted 2026-11-30)

**Two classes, two deadlines.**
- **Periodic uniform plasma** is what GCV-06 v4 and the D1 guard need. The candidates are C3, C2 and C1.
- **Bounded domains with wakes and bodies** are what the Moon and Enceladus runs need (Phase 6). The candidates are C4 and C5.

**P3-WI-4, selection (gate G-3c), before any production code:**
1. **Literature check** (the roadmap requires it; references are not verified in this session): multigrid for curl-curl with a small shift, hybrid smoothers, auxiliary-space methods; what exists for nodal collocated curl-curl; what iPIC3D- and ECSIM-family codes use.
2. **An evaluation harness on production matrices.** A thin adapter dumps the assembled matrix and right-hand side of declared steps (the GCV-11 adapter already reads the stored system). A NumPy harness applies each candidate to those matrices with the production Krylov settings and counts applications. Declared systems: GCV-11 cases a–c and the density hole; the GCV-06 v3 non-converged classes; a bounded GCV-19 system.
3. **For the GCV-06 class,** the test's exact full-grid symbol gives the spectrum of each preconditioned operator without a run (the GMRES model of GCV-06 v3 §14.8 does this for P0).
4. **A smoothing analysis for C5** (local Fourier analysis with the kernel modes of P3-F9), to decide whether C5 is worth building.
5. **Outcome:** a ranked table per class, the predicted counts, and the candidate to build for each class. D38 fixes the route and the target; the choice of candidate is presented to the user with this evidence before P3-WI-5 starts.

**P3-WI-5, implementation,** in the order the selection gives. The cheapest candidate that meets the target in the periodic class is built first, so that GCV-06 v4 is not blocked by the bounded-class method.

**Iteration target (part of D38, accepted).** The roadmap suggests ≤ 100 matvecs per solve at production resolution. Accepted: that target for the bounded class; for the GCV-06 class the requirement is convergence to the test's τ within the test's declared budget in every acceptance case.

**Memory.** Without a restart inside a call, the Krylov basis grows with the iteration count (P3-F13). A target of 100 also bounds the basis at 100 vectors per call.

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
| Independent oracle | (i) the long-double residual of the adapter and the bound δ_E ≤ U(ρ̃_P + ρ̃_N)/(1 − ρ̃_N) of GCV-11 §6.3; (ii), (iii) the harness prediction of G-3c on the same matrix |
| Metrics | δ_E between preconditioned and unpreconditioned solutions where both converge; ρ per call; applications of A per solve; the build cost of the preconditioner |
| Acceptance (proposed) | (i) δ_E within its bound in every case; (ii) every declared case converged to its τ; (iii) counts ≤ the target of D38 for the declared class; measured counts within a declared factor of the harness prediction, otherwise the harness is not a valid selection tool and G-3c is repeated |
| Expected failure modes | left preconditioning (Tol changes meaning); a preconditioner that depends on the rank layout beyond round-off; the kernel modes of P3-F9 unconverged; the solution changed by an inexact inner solve that is not a fixed linear operator |
| Predecessors | GCV-11 v3; G-3c; D38 |
| Artifacts | `test_output/gc_pic/GCV-25/<UTC>/` |

### 5.8 Risks
- No candidate meets the target for the bounded class within the estimate. Then the bounded class stays "not solver-qualified", which is a Phase-6 prerequisite and not a D1-guard condition; the periodic class can still pass.
- C3 needs a transform that AMPS does not have. A serial transform on gathered data is enough for the test grids, but not a production method for large runs; the document says so wherever C3 is used.
- An inner iterative solve makes the preconditioner a variable operator unless it is solved to a fixed tight tolerance; the SWMF GMRES is not flexible.

---

## 6. P3-WI-6: GCV-06 v4 (roadmap 3e)

The plan is `GCV06_V4_PLAN.md`; it stands. This section records what Phase 3 adds or must settle.

**Order inside Phase 3.** Work packages A (identification) and B (floor model) on any source; C (calibration), D (window), E (freeze) and F (campaign) on the gated Phase-3 source, after GCV-25 for the periodic class, GCV-11 v3 and GCV-05 on that source.

**Items the plan leaves open, and where they close:**

| Plan item | Closes with |
|---|---|
| OPEN-E1, preconditioner name, settings and budget | D38 and GCV-25 |
| OPEN-E2, the 2b and 3a switches | the ∂_t b term is opt-in and default OFF (D22), so OFF; the Gauss correction OFF unless GCV-14 C makes it part of the released configuration, in which case v4 runs with it and hypothesis H6 applies |
| OPEN-C2, GMRES at b = 0 | P3-WI-1: ρ = 0 by the existing convention; the floor rule is skipped at ‖b‖ = 0 |
| D18, the form of F5 | **decided 2026-11-30: (a)**, per-quantity F5 with an a-priori bound under the support rule 10 |
| the τ rule | the plan's §14.3 form with the preconditioned conditioning; the floor of §3.2 as a necessary condition |
| GCV-05 on the Phase-3 source | its v3 definition and gate scope, with the preconditioner that GCV-25 qualifies |

**Corrections to the planning documents** (roadmap edits, §13): the roadmap says every |Ω_e|Δt ≥ 10 case except r10 k0.3 w10 failed to converge, while the test's README also lists r10 k0.1 w10 as converged (it is one of the F5 failures); the roadmap's gate list omits F2, which the plan keeps.

**The floor model must be rebuilt** for the Phase-2 operator (WI-1, WI-3, and WI-5 if enabled) and for the Phase-3 preconditioner, as the plan's §6 requires.

---

## 7. P3-WI-7: physics cards

No oracle exists yet for any of them. `phase3_checks/physics_cards.py` provides the continuum references and the sizing numbers quoted below.

### 7.1 Test card GCV-07 (roadmap label) — lower-hybrid oscillation

**Reference.** With full-orbit cold ions and GC electrons with the linear polarization drift, the electrostatic mode across B has

```
1 + S_e − ω_pi²/(ω² − Ω_i²) = 0      ⇒      ω_GC² = Ω_i² + ω_pi²/(1 + S_e),      S_e = ω_pe²/Ω_e²
```

For m_i/m_e = 1836: ω_GC/|Ω_e| = 0.022259 at S_e = 10 and 0.023333 at S_e = 10³. It differs from the root of the full cold dispersion by +2.3e-4 and +2.7e-4, and from the textbook ω_LH by +3.0e-4 and +2.7e-4 (`physics_cards.out.txt` (1)).

| Field | Specification |
|---|---|
| ID / name | GCV-07, "lower-hybrid oscillation of full-orbit ions and GC electrons with polarization" |
| Purpose | the perpendicular electrostatic response of the coupled scheme: the electron polarization term and the ion response give the lower-hybrid frequency |
| Production capability | the GC response with polarization; the ion mover; the field solve |
| Entry points | `PIC::TimeStep()`; the driver pattern of `test/srcGCWhistler` |
| Configuration | periodic, uniform B0, k ⟂ B0 along a grid axis, E ∥ k; S_e ∈ {10, 10³}; cold quiet start; polarization ON, and one OFF control; NORM and SI; np 1 and 4 |
| Independent oracle | (A) the exact discrete propagator of the scheme at this k (the full-grid symbol tool of GCV-06, extended to the longitudinal polarization); (B) ω_GC above |
| Controls | deterministic; amplitude from a linearity pair |
| Metrics | \|ω_meas/ω_A − 1\|; \|ω_meas/ω_GC − 1\|; growth per period |
| Acceptance (proposed) | against (A): the GCV-06 F1-type threshold on that fixture; against (B): ≤ 2 % (roadmap); polarization OFF control: no mode at ω_GC |
| A-priori support | the time-discretization shift is −(ωΔt)²/12 to leading order: ≤ 2e-3 for ωΔt ≤ 0.155 ((1)); the spatial shift from (A) at the chosen kh; both ≤ 0.2 % together, or the case is not decidable |
| Expected failure modes | polarization missing from the response or counted twice (ω off by √(1 + S_e)); the ion term with the wrong mass conversion; a Gauss correction that moves the electrons across B (if 3a is ON) |
| Predecessors | GCV-06 v4 for the symbol tool on the Phase-3 source; GCV-05 |
| Artifacts | `test_output/gc_pic/GCV-07/<UTC>/` |

**Roadmap correction.** The card's "and injection moments" duplicates GCV-18 of Phase 2 and is dropped here (P3-F15).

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

**P3-F14.** At T_e/T_i = 1 the wave is gone in a third of a period. A frequency and a damping rate to 5 % cannot be read from a third of a period against marker noise unless the noise is far below the signal for the whole fit window. The card must show decidability a priori, from the marker count, the amplitude and the fit window; the expectation is that T_e/T_i = 1 is reported and not gated.

| Field | Specification |
|---|---|
| ID / name | GCV-09, "ion-acoustic wave along B with electron Landau damping" |
| Purpose | the parallel kinetic response of the GC electrons in the coupled scheme, and its dependence on k v_teΔt |
| Production capability | the GC parallel push and response; the ion mover; the field solve |
| Entry points | `PIC::TimeStep()` |
| Configuration | periodic, k ∥ B0, electrostatic; T_e/T_i ∈ {1, 5, 10}; k v_teΔt ∈ {0.1, 0.5, 1, 3}; kλ_De declared; Maxwellian quiet start with a declared marker count; NORM and SI |
| Independent oracle | (A) the kinetic root above, by an independent root finder; (B) for the dependence on k v_teΔt, the dispersion of the time-discrete scheme with the θ = ½ particle response, derived and implemented by the oracle before the freeze (O3-6) |
| Controls | ≥ 8 seeds; the fit window and the estimator declared; a noise run without the perturbation |
| Metrics | ω_r and γ from a declared fit with their standard errors over the seeds |
| Acceptance (proposed) | frequency and damping within max(5 %, 3σ) of the root for k v_teΔt at or below a declared limit; the limit is a reported outcome (roadmap); T_e/T_i = 1 gated only if the a-priori decidability check passes |
| A-priori support | the planner's noise calculation: signal-to-noise over the fit window from the marker count; the discretization shift from oracle (B) |
| Expected failure modes | the parallel response evaluated with the wrong E level; noise-dominated fits read as agreement; a damping that comes from the θ-scheme and not from Landau damping (separated by oracle (B)) |
| Predecessors | GCV-05 |
| Artifacts | `test_output/gc_pic/GCV-09/<UTC>/` |

### 7.3 Test card GCV-08 (roadmap label) — thermal noise and finite-grid heating

**P3-F16.** The roadmap's acceptance is "no secular heating beyond the GCV-10 budget". After D27, GCV-10 is a channel closure, not a single budget, and two of its remainders are secular by construction (the betatron remainder is ≥ 0 every step; the polarization defect does not depend on Δt). The criterion is restated below.

| Field | Specification |
|---|---|
| ID / name | GCV-08, "thermal plasma at unresolved Debye length: energy channels over 10⁴ steps" |
| Purpose | at Δx/λ_De ∈ {1, 10, 100} the scheme shows no heating beyond what the GCV-10 channels predict |
| Production capability | the full coupled step; the GCV-10 channel diagnostics |
| Configuration | uniform thermal plasma, uniform B0, periodic; Δx/λ_De ∈ {1, 10, 100}; ≥ 10⁴ steps; declared markers per cell; NORM and SI; with the Gauss correction OFF, and ON if GCV-14 C is part of the released configuration |
| Independent oracle | the channel predictions of GCV-10, evaluated by its oracle on this run's records |
| Controls | ≥ 8 seeds |
| Metrics | the unexplained energy U_n = ΔW_total − Σ(predicted channels) per step; its linear trend with a confidence interval over the seeds; the fluctuation spectrum (reported) |
| Acceptance (proposed) | \|U_n\| within GCV-10's closure threshold at every step; the trend of U consistent with zero at a declared level; the predicted secular channels reported with their rates |
| Expected failure modes | a channel missing at large Δx/λ_De (aliasing); W_GL missing when the correction is ON; heating hidden by a too short run |
| Predecessors | GCV-10; GCV-14 M |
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
1. the 24 nightly ECSIM tests, byte identity of the NORM full-orbit outputs against the archived baseline;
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
- **Phase 4.** The energy-exact step needs a solve that is controlled at tighter tolerances; the floor of §3.2 tells whether a requested tolerance is attainable. A nonlinear outer iteration multiplies the solves, so the iteration target of D38 matters more.
- **Phase 5.** A conversion creates two full-orbit children at X ± ρ_c. That changes the charge by a dipole, which the Gauss residual sees; under D39 (B) the correction never touches the GC parents, so the terminal-state checks of the hand-off stay valid.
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
| P3-F7 | residual, potential, displacement and deposit use four different discrete operators | §4.2 |
| P3-F8 | the correction's energy change is an exact per-marker channel; zero for full-orbit species | §4.2 |
| P3-F9 | the curl-curl operator vanishes on 47 of 4096 non-gradient modes (two or more Nyquist components) | §5.2 |
| P3-F10 | the vacuum operator is inverted exactly by scalar screened-Poisson solves | §5.2 |
| P3-F11 | no single-level preconditioner candidate is robust across density regimes (replica) | §5.3 |
| P3-F12 | κ·ε overestimates the attainable residual by up to 6e4; u(‖\|A\|\|x\|‖ + ‖b‖)/‖b‖ matches it within 1.2–4.1 | §3.2 |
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
| **D39** | species displaced by the Gauss correction when the electrons are guiding centres | (A) GC electrons; (B) full-orbit ions; (C) both | **(B), provisionally**: no cross-field displacement of guiding centres, no energy change, no validated marker moved; (A) run as a declared comparison; final at G-3a from measured statistics (§4.5) | P3-WI-3 | **accepted provisionally 2026-11-30**; final at G-3a |
| **D40** | correction potential at non-periodic faces | (a) boundary-cell layer as today; (b) Neumann; (c) per face | **(a), provisionally**: tested, always solvable, leaves the injection and absorption layer alone; final at G-3a (§4.5) | P3-WI-3 | **accepted provisionally 2026-11-30**; final at G-3a |
| **D41** | GCV-13 part B (c_sim sensitivity) | (i) now; (ii) defer until an application asks; (iii) drop | **(ii)** (§8) | P3-WI-8 | **accepted 2026-11-30**: (ii) |
| D18 | form of the GCV-06 criterion F5 | (a), (b), (c) of `GCV06_V4_PLAN.md` §9 | (a) (the plan's recommendation; unchanged) | the v4 freeze | **accepted 2026-11-30**: (a) |

Not decisions, but stated so that they are not assumed: the tolerance-floor rule of §3.2 replaces the roadmap's κ-based rule; GCV-25 is a new card; part M of GCV-14 is a new stage.

---

## 13. Proposed roadmap changes (not applied)

The decisions of §12 are accepted, so these edits are due. They are **not applied yet**: `PHASES_2_5_ROADMAP.md` currently carries uncommitted edits of the Phase-2 implementation work, and this document does not write into a file another work stream is editing. They are applied once that file is settled, on the user's word.

| ID | Roadmap place | Edit |
|---|---|---|
| E3-1 | §3a | the inventory facts of §4.1; the typed error for a GC species until GCV-14 C; the measurement stage as its own work item; W_GL as a GCV-10 channel; P3-F2 with the no-loss and validity rules |
| E3-2 | §3b | the floor rule from the residual's rounding bound in place of τ ≥ C·κ_est·ε; the production record; control of the Poisson solve |
| E3-3 | §3c | P3-F9, P3-F10, the replica table; the two classes and the selection gate G-3c; the D9 row and step 3 made consistent with "required" |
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
| O3-3 | the reduction factor g(k) of the correction (P3-F7) | G-3a | derivation, checked by a replica |
| O3-4 | which curl-curl stencil production uses (the header of `get_stencil.cpp` says 4th order; the loops use the legacy compact stencils), and how far its symbol is from the composed-curl symbol of the replicas | G-3c | code reading; a symbol comparison on a dumped matrix |
| O3-5 | whether the floor check is needed in the AVX, CUDA and MPI-multithread matvec builds | P3-WI-1 | user's build requirements |
| O3-6 | the time-discrete dispersion of the ion-acoustic wave for the θ = ½ scheme | GCV-09 freeze | derivation and oracle |
| O3-7 | the corner species density for GC markers: deposited in the common path of `ProcessCell` (l.~2658–2679); to be confirmed on the Phase-3 source | P3-WI-3 | code reading; (m1) of GCV-14 |
| O3-8 | whether `read_var` for `#DIVE` normalizes case, i.e. whether "f" turns the correction on | P3-WI-2 | code reading; the standalone setting does not use this parser |

---

## 15. Completion report (this design work package)

- **Files inspected** (read only): `pic_field_solver_ecsim.cpp` (Gauss path, solver calls, units), `pic_time_step.cpp`, `pic_fluid.cpp`, `srcInterface/LinearSystemCornerNode.h`, `srcInterface/LinearSystemCenterNode.h`, `ecsim/get_stencil.cpp`, `ecsim/README.md`, `share/Library/src/linear_solver_wrapper.f90` and `ModLinearSolver.f90` (not modified), `test/srcECSIMSolverControl`, `test/srcGCWhistler/README.md`, `test/srcGCUniformOscillation/README.md`, `GCV06_V4_PLAN.md`, the proposal, the roadmap, `PHASE2_DESIGN.md`. Three read-only inventories were delegated; the facts quoted in §3.1 and §4.1 for the correction sequence, the species filter, the displacement formula, the right-hand side, the guard and the divergence were re-read here.
- **Files changed:** this document; `proposal_checks/phase3_checks/` (3 scripts, 3 outputs, `env.txt`, `SHA256SUMS`). No production code, test, input or threshold.
- **Source revision:** HEAD `6f3fb72`. The staged Phase-2 plan and the uncommitted Phase-2 implementation edits that appeared in the working tree during this work are untouched.
- **Build / configuration:** none; no AMPS build or run.
- **Tests designed:** GCV-11 v3, GCV-14 (M, C), GCV-25, GCV-07, GCV-09, GCV-08; GCV-06 v4 by reference; GCV-13 B deferred (D41). **Tests run:** none.
- **Commands:** `/usr/bin/python3 -I <script>.py` for the three checks (Python 3.8.10, NumPy 1.17.4 in isolated mode).
- **PASS / FAIL / ERROR / SKIPPED:** 0 / 0 / 0 / 0. Every Phase-3 card is NOT RUN.
- **Unresolved:** the confirmation of D39 and D40 at G-3a; the candidate per preconditioner class at G-3c; O3-1 … O3-8; the literature check of §5.5; the roadmap edits of §13.
- **Missing production capability:** a standalone Gauss correction; any preconditioner beyond block Jacobi; a production solver record; a transform or multigrid infrastructure.
- **Data dependencies:** none (no observational data).

---

## Appendix A — replica / model checks (not production evidence)

Location: `src/pic/gyro/proposal_checks/phase3_checks/`. Interpreter: `/usr/bin/python3 -I` (Python 3.8.10; NumPy 1.17.4, the system package that isolated mode imports). Hashes in `SHA256SUMS`; `env.txt` records the environment.

| Script | What it checks | Key results |
|---|---|---|
| `residual_floor.py` | the attainable true residual on the model operator of roadmap A.3 (dense, periodic 6³), nine regime and density combinations, two right-hand sides; against u(‖\|A\|\|x\|‖ + ‖b‖)/‖b‖ and against κ·ε | residual of a backward-stable solve = 1.2–4.1 × u·F in 18 cases; κ·ε above it by up to 6e4 |
| `precond_candidates.py` | the vacuum identity; the modes on which K vanishes; applications of L for five preconditioner candidates on a 16³ grid with a density hole, GMRES with 200 Krylov vectors per call | identity to 2.5e-11; 47 of 4096 modes; the table of §5.3 |
| `physics_cards.py` | the lower-hybrid frequency of the GC model against the full cold root; the time-discretization shift; the plasma dispersion function (three self-tests) and the ion-acoustic roots | ω_GC/\|Ω_e\| = 0.022259 and 0.023333; shift ≤ 2e-3 for ωΔt ≤ 0.155; the table of §7.2 |

Limits: uniform or lumped plasma models, the composed-curl symbol, small periodic grids. None of these results is a statement about a production run.
