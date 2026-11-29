# Roadmap for Phases 2–5: guiding-centre electrons + full-orbit ions in AMPS/ECSIM

| Item | Value |
|---|---|
| Date | 2026-11-28 |
| Status | Planning document. It changes no production code or test |
| Parent documents | `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`: findings F1–F21, decisions D1–D13, verification cards GCV-01…16, architecture §14. `PHASE1_DESIGN.md` (Phase-1 specification, incl. the 2026-11-28 transport correction R1). `proposal_checks/DECISION_SUPPORT_RESEARCH.md` (literature, verification status of each reference) |
| Replica checks for this roadmap | `proposal_checks/roadmap_checks/`: three scripts with their outputs and `SHA256SUMS`. They are **model/replica checks of algorithms, not production evidence** (Appendix A) |
| Rule for this document | Anything not established is marked **open question** or **user decision**. Durations are rough planning estimates, not commitments. Acceptance criteria are proposals here; each is frozen in its test README **before** the first run of that test, per AGENTS.md |

---

## 0. Starting point: Phase 1 (with 1b) closed by the user, 2026-11-28

The Phase-1 and Phase-1b code is integrated, merged with upstream `e5a1d57`, verified on the merged source (proposal §17.2) and staged (not committed):
- the GC response kernel `src/pic/gyro/gc_implicit_response.h`;
- the GC mass-matrix deposit in the non-AVX `ECSIM::ProcessCell` and the time-level-explicit field access (L1);
- `PIC::GYROKINETIC::Mover_ECSIM_Implicit` (transport R1) and its routing in the ECSIM mover loops;
- the D1 run-time guard;
- Phase 1b, ECSIM linear-solver control: true residual, restart by iterative refinement, block-Jacobi preconditioner and residual policy (all opt-in, defaults bit-identical).

| Gate | Final Phase-1 status (proposal §15–16) |
|---|---|
| K1 `CORE-GYRO-IMPLICIT-RESPONSE-001` | PASS 10/10 (a first run, 8/10, exposed two kernel status defects; fixed, criteria unchanged) |
| GCV-01, GCV-03a (nightly) | PASS |
| Registry suites (deposition, boundaries, field solver, operators, harness) | PASS |
| GCV-04 (GC orbits, R1) | PASS 13/13 in NORM and SI |
| GCV-03 (deposit/push consistency) | PASS 24/24 |
| GCV-05 v3 (uniform GC plasma) | Phase-1 gate PASS (168/168). The 24 C4 accuracy items are ERROR, excluded by user decision: not decidable at double precision |
| GCV-11 (solver control, new in 1b) | PASS (v2 rule) |
| GCV-06 v3 (whistler) | **FAIL**: 4 F5 items (proposal §16.3). 16 runs are ERROR, not decidable without the Phase-3 preconditioner. **Moved to Phase 3 by the user decision of 2026-11-28 (§3e)** |
| 24 nightly ECSIM tests | 24/24 PASS; 22 byte-identical to the 2026-11-27 baseline |

**User decision, 2026-11-28.**
- Phase 1 is **closed**, with the GCV-06 v3 FAIL kept on record.
- The F5 redesign and the GCV-06 re-run belong to **Phase 3** (§3e).
- GC + ECSIM stays EXPERIMENTAL, and the D1 guard is kept.

**Phase 1c, 2026-11-29** (user decision "Phase 1c now", after an external review of the Phase-1 code; proposal §18). Corrections made before the commit:
- **F23:** the `ProcessCell` B lookup at AMR coarse/fine interfaces now uses the stencil's cell pointers.
- **F24 (F19 widened to all deposit paths):** the particle energy is counted once per cell, not 8 times.
- **F7:** ½ m|v_E|² is added to the GC energy with polarization ON.
- **F26:** every mover now tests the first entry of the step's segment into the body sphere, not only the end point. The GC mover also tests its transport predictor.
- **Records:** the "≤ 12 %" solver statement of the GCV-06 diagnosis is corrected to a scale comparison.
- **Moved to the front of Phase 2:** finding F25 (Eⁿ rebuilt in the push; boundary callbacks between the solve and the push), as 2d/D15 with GCV-19.

---

## 1. Overview

### 1.1 Phase goals

| Phase | Goal | Leaves the model … |
|---|---|---|
| 2 | Discrete consistency of the μ\|B\| coupling (adjoint magnetization/∇\|B\| pair), the ∂b/∂t term, GC injection, non-periodic boundaries, units cleanup, GC-path performance | energy-consistent to O(Δt²) at fixed position for every exchange channel; usable with open/absorbing boundaries |
| 3 | Field-solve robustness: Gauss's law with GC and polarization charge (GL correction for standalone domains), true-residual control, preconditioning at true c | charge-controlled and solver-controlled at production resolution |
| 4 | Optional energy-exact nonlinear step (discrete-gradient μ\|B\|, outer iteration); electron sub-cycling, starting with the derivation | exactly energy-conserving (to the nonlinear tolerance), if chosen |
| 5 | Validity monitor and GC ↔ full-orbit hand-off | honest about where GC is invalid, with a physically correct fallback there |
| 6 (preview) | Application integration (Moon, Enceladus) | per the application roadmaps |

### 1.2 Dependency graph

```
Phase 1 closed 2026-11-28 (user decision; GCV-06 moved to Phase 3 §3e; 24-test byte identity)
 ├─► 2e units (F15 single conversion; D2 decision) ─────────────────────────────┐
 ├─► 2a adjoint magnetization / ∇|B| pair (D7) ──► 2f performance (stencil reuse) │
 │        └─► GCV-02, GCV-01(re-run), GCV-10, GCV-12                             │
 ├─► 2b ∂b/∂t (D6 route) ──► GCV-17                                              │
 ├─► 2d non-periodic E^n storage (D15) ──► GCV-19 ──► 2c injection (D14) ──► GCV-18
 │                                                                              │
 └────────────────► Phase 3: residual check (F9, GCV-11) ──► preconditioner ◄────┘
                        ├─► Gauss/GL with GC + polarization charge (F8, GCV-14)
                        ├─► GCV-06 v4: F5 redesign + whistler re-run (§3e)
                        └─► GCV-07, GCV-08, GCV-09, GCV-13
                                   │
               Phase 4 (optional): discrete-gradient + outer iteration ─► GCV-10 (nonlinear)
                        └─► sub-cycling derivation ─► GCV-20
                                   │
               Phase 5: validity monitor (D3) ─► GCV-15 ; hand-off (D4, D17) ─► GCV-21, GCV-16
                                   │
               Phase 6: applications (srcMoon / Enceladus roadmaps)
```

**Blocking relations:**
- 2e blocks Phase-3 Gauss work, because the divE correction uses `q_I = q·charge_conv` (F15).
- 2a blocks GCV-10 and GCV-12, because the energy budget needs the adjoint pair.
- 2d blocks 2c: injection at open boundaries needs a consistent E^n there.
- The Phase-3 residual check blocks every gate that runs at true c.
- Phase 5's hand-off needs a full-orbit electron species with an implicit response: either Lapenta α at global Δt, or an AP mover, which depends on the Phase-4 sub-cycling derivation (D17).

### 1.3 Decisions (existing D2–D13 from proposal §9, new D14–D27)

| ID | Decision | Recommendation (basis) | Needed before |
|---|---|---|---|
| D2 | Unit convention of record and c_sim | True c: SI mode (now usable after F5 and F18), or NORM with u_SI = c. Reduced c only as a GCV-13 variant | Phase 2e |
| D3 | Validity thresholds | ε_g ≤ 0.1 (Pfefferlé et al. 2015, verified); ρ_e/Δx ≤ 0.4 (Bacchini et al. 2020, verified); κ_e ≥ 3 (Delcourt et al. 2017, verified); E⊥/(c_sim B) < 1 hard; ε_E, ε_E∥, ε_τ ≤ 0.1 (no published basis; by analogy) | Phase 5 |
| D4 | Action on violation | Flag + ERROR above a declared marker fraction until Phase 5; delete with accounting only for B = 0 or non-finite; hand-off in Phase 5 | Phase 5 |
| D5 | Grid resolution vs grid whistlers / k⊥ρ_e | Campaign design; coarsen at Enceladus; test filter vs accept-and-flag at the Moon (GCV-16) | Phase 6 |
| D6 | GC equation form; ∂b/∂t | Littlejohn form (done in Phase 1). ∂b/∂t: **re-decided as D22** (2026-11-29) | Phase 2b |
| D7 | Magnetization/∇\|B\| pair | **Re-decided as D19** (2026-11-29). The S₂ pair (option b) is adopted on uniform meshes. Option D/a, the earlier recommendation, fails the frozen GCV-04 (c) C3, (d1) and (d2) criteria a priori: the exact derivative of S₁ is only first-order accurate pointwise (`PHASE2_DESIGN.md` §5.2, `phase2_checks/gcv04_replica_options.out.txt`) | Phase 2a |
| D8 | Electron polarization | Required (done in the response, Phase 1); polarization charge in Gauss, Phase 3 | Phase 3 |
| D9 | Solver control | Residual check; P0 = local mass-block preconditioner first; H(curl)-multigrid-class preconditioner if the near-vacuum iteration counts require it (Appendix A.3) | Phase 3 |
| D10 | AVX `ProcessCell` | Keep the GC exit (done); port only if AVX production builds are required | any |
| D11 | Physics GC cannot provide | Separate capabilities with data packages (collision operator, dust, surface sheath) | Phase 6 |
| D12 | Electron sub-cycling | Derivation first (Phase 4); no code before the derivation is reviewed | Phase 4 |
| D13 | Test registration | Approved (GCV-01/03a registered). Each new GCV is registered after its first PASS | ongoing |
| **D14** | GC injection / partial steps | **Re-decided as D26** (2026-11-29). The partial-step push of the earlier recommendation would read E^{n−1+θ} and B^{n−1}, because injection precedes the field solve (§2c) | Phase 2c |
| **D15** | E^n at the push (polarization) | Store E^n in a dedicated corner buffer **when the deposit reads it** (start of `UpdateJMassMatrix`), so that the push uses exactly the deposit's E^n even if a boundary callback changes E afterwards (finding F25, review 2026-11-29). Exact everywhere and removes θ < 1, instead of reconstructing E^n from E^{n+θ} and E^{n+1}. **First Phase-2 work item** | Phase 2d |
| **D16** | Transport geometry | R1 explicit midpoint (adopted 2026-11-28); R2 implicit midpoint only if a later gate requires it (replica: no gain at 3–5× cost) | done (review) |
| **D17** | Full-orbit electron species for hand-off | (i) Lapenta α at global Δt, gyro-aliased but in the mass matrix today; or (ii) an AP mover with sub-steps, which needs a sub-cycling response derivation. Recommendation: (i) first as a mechanism test, (ii) for science | Phase 5 |
| **D18** | GCV-06 v4 F5 form (§3e item 5; `GCV06_V4_PLAN.md` §9) | (a) per-quantity F5 with an a-priori bound under the existing support rule (recommended; weakens nothing). (b) support factor 3 for F5 only. (c) energy-norm structural criterion. (b) and (c) need explicit approval | before the GCV-06 v4 freeze (Phase 3) |
| **D19** (re-decision of D7) | GC B/M pair | **S₂ quadratic B-spline pair** (27 centres) for the GC B interpolant, its exact gradient and the centre-M deposit; J_M = c C₂ M. Uniform meshes only (typed exit otherwise). **Accepted by the user, 2026-11-29** (`PHASE2_DESIGN.md` §5) | WI-3 (2a) |
| **D20** | GCV-01 definition after 2a | **GCV-01 v2.** Same fixture, cases, moment and guard criteria and thresholds. The option-E discrete oracle is replaced by the exact oracle of the new composition (A1′, A3′, A3″). Any centre deposit spreads the periodic sheet, so v1 cannot pass. **Accepted 2026-11-29** (§5.8.2) | first GCV-01 run on the WI-3 source |
| **D21** | K1 contract with polarization | **K1 v2:** θ = 1 is accepted with polarization once the push reads the E^n snapshot. The kernel's θ < 1 check (`gc_implicit_response.h`) and the K1 case change with D15. **Accepted 2026-11-29** (§3.3) | WI-1 (2d) |
| **D22** (re-decision of D6) | ∂_t b | **A2:** route A plus the lagged moving magnetization M_v = (m v∥/\|B\|)(I − bb)Ẋ; opt-in, default OFF until G-2b, GCV-17 and GCV-10 W-db PASS. Without M_v the term breaks the continuous energy balance (P2-F4). **Accepted 2026-11-29** (§7) | WI-5 (2b) |
| **D23** | Field-BC consistency at non-periodic faces (`setE_half_BC` after the solve; lagged Neumann rows, P2-F7) | **(c) a read-only diagnostic now; (b) consistent boundary rows, designed with the open-boundary model, before any Moon run.** **Accepted 2026-11-29** (§3.9, §10.3) | WI-8; (b) before Phase 6 |
| **D24** | Push diagnostic hook for test adapters | **A run-time pointer, default null**, so that tests and production run identical object code. **Accepted 2026-11-29** (§3.3) | WI-1 |
| **D25** | B/M boundary model at non-periodic faces | **Fold (even extension) by default; zero or a prescribed upstream M per face** where the physics says so. Plain renormalization would put a spurious current of 0.021 cμn/h into the first interior corner row. **Accepted 2026-11-29** (§5.4) | WI-3 |
| **D26** (re-decision of D14) | GC injection | **(iv) inject just before the deposit,** through a new callback with a position-only pre-step, so that the markers are consistent with the solve from their first push. The legacy GC injection paths become a typed error. **Accepted 2026-11-29** (§9) | WI-7 (2c) |
| **D27** | GCV-10 acceptance structure | **Channel closure:** exact-channel identities, closure against the predicted remainders, and orders per remainder. The total-order criterion "≥ 1.8" is not supported a priori, because the betatron remainder is ≥ 0 every step and the polarization model has a Δt-independent defect. **Accepted 2026-11-29** (§8.2) | GCV-10 freeze |

### 1.4 Criteria for removing the D1 guard
The guard (`ECSIM::CheckGuidingCenterCouplingAllowed`) stays until **all** of the following PASS on one source revision, each with registered artifacts:
- Phase 1: K1, GCV-01, GCV-03/05, GCV-04, plus the 24-test regression;
- Phase 2: GCV-02, GCV-10 (semi-implicit), GCV-12, GCV-17, GCV-19;
- Phase 3: GCV-11 (no silent non-convergence), GCV-14 (Gauss residual bounded) and **GCV-06 v4** (§3e; moved from Phase 1 by the user decision of 2026-11-28).

After removal, the guard message is replaced by a run-manifest record that names:
- the GC model version;
- the validity-monitor thresholds in force (Phase 5; until then the run is labelled "no validity monitor");
- the GCV gate revision.

A user decision is required to remove it.

---

## 2. Phase 2 — discrete consistency of the μ|B| coupling and remaining Phase-1 limitations

> **Detailed design (2026-11-29): [`PHASE2_DESIGN.md`](PHASE2_DESIGN.md).** It gives work items WI-1…WI-8 with equations, algorithms, test cards in the AGENTS.md format and replica checks (`proposal_checks/phase2_checks/`, re-run by the lead with identical outputs).
> - **The user accepted decisions D19–D27 on 2026-11-29** (§1.3), and the design's roadmap edits E-1…E-16 are applied below.
>   - Not applied: E-9 (guard list), which is still open.
>   - Not decided: D2, F20 and the P-15 pre-check outcome.
> - Where the text of §2a–§2g and the design differ in detail, **the design governs**.
> - Phase-2 order (WI): WI-1 2d E^n snapshot → WI-2 2e units → WI-3 2a S₂ pair (∥ WI-8) → WI-4 2f caching → WI-6a GCV-10/12 → WI-5 2b ∂_t b → WI-6b → WI-7 2c injection. Details are in the design §2.

### 2a. Adjoint magnetization / ∇|B| pair (D7 → D19; closes F11 and the option-E limitation)

**Decision D19 (accepted by the user 2026-11-29): the S₂ pair.** Design: `PHASE2_DESIGN.md` §5.
- **Stencil.** One shared 27-centre stencil builder serves the GC B interpolant, its exact gradient and the centre-M deposit, so the transpose property holds by construction.
- **M deposit pass.** A separate centre-M deposit pass in the tail of `UpdateJMassMatrix` (modelled on `ComputeNetCharge`), followed by a reverse and a forward halo, **1 centre layer**. Option E is compiled out of the GC path.
- **J_M into `CornerJ`, once per physical corner** (second review of the design, 2026-11-29). Adjacent blocks on one rank share corner-node objects (`meshAMRgeneric.h`, `SetCornerNode` from the neighbours' pointers). A per-block loop "CornerJ += c C₂M" would therefore add J_M two, four or eight times at shared corners, even on one rank. Design: each real centre scatters its C₂ contribution to its cell's 8 corners **before** the existing corner J reduction, exactly like the particle deposit; the reduction then treats J_M like Ĵ. Fallback: an add at owned corners plus a replica sync. GCV-02 case S checks the stored `CornerJ` at shared corners of multiplicity 2, 4 and 8 (design §5.5 (4), §5.8.1).
- **Meshes.** Uniform meshes only, with a typed exit otherwise. The GCV-02 AMR case is SKIPPED (capability unavailable, F27).
- **Faces.** At non-periodic faces the B/M boundary model is D25 (fold by default).
- **Why not D/a.** The option-D/a text below is kept as the record of the earlier recommendation and is **superseded**. The exact derivative of S₁ is only first-order accurate pointwise, and the GCV-04 replica fails (c) C3, (d1) and (d2) with it. S₂ passes every replayed group, with smallest margins d2 DE_order 1.974 and DT_order 1.991 against 1.8 (`phase2_checks/gcv04_replica_options.out.txt`). The Phase-1 gradient (half-cell differences) is not the gradient of any scalar (`gc_bm_pair_accuracy.out.txt` Part D).
- **Tests.** GCV-04 must still be re-run on the WI-3 source, because the replica is not production evidence.

**Problem.** Phase 1 keeps the option-E corner dipole deposit

```
V J_n += c Σ_p m_p × ∇S^corner_n(X_p),   m_p = −μ_p w_p b_p.
```

- Its field work is cΔt Σ_p m_p·(∇×E_h)(X_p), with E_h the trilinear corner interpolant.
- The particle's betatron exchange is μ b·ΔB_h(X_p), with B_h the trilinear interpolant of the **centre** B updated by ECSIM's face-averaged Faraday curl.
- The replica (Appendix A.1) shows that these differ pointwise by **O(h)**: 0.43, 0.20, 0.092 at h = 1, ½, ¼ for a smooth mode.
- *Correction to the record:* the proposal §6.4 and `src/pic/gyro/README.md` describe option E as consistent to O(h²). That holds for the current itself (exact for linear M), but the energy-exchange mismatch is first order pointwise. The proposal text should be corrected when Phase 2 starts; this roadmap does not edit it.

**Option D/a (S₁ centre pair; earlier recommendation, superseded by D19).** Let S_c(X) be the trilinear weight of centre c, the same weights that `CellCentered::Linear` uses to interpolate B to particles. Let C₁ (corner→centre) and C₂ (centre→corner) be ECSIM's 2×2 face-averaged curls: C₁ in `UpdateB`, C₂ in the ∇×B part of the RHS in `get_stencil.cpp`.

```
B_h(X)      = Σ_c S_c(X) B_c                                  (particle field, B^n buffer)
M_c         = −(1/V) Σ_p μ_p w_p b_p S_c(X_p)                  (deposit, centres)
J_M,n       = c (C₂ M)_n                                       (corner current, added to Ĵ)
∇|B|(X)     := ∇|B_h|(X) = (∇B_h)ᵀ b,   ∇B_h(X) = Σ_c ∇S_c(X) ⊗ B_c   (exact derivative, piecewise)
∇b, ∇×b     from the same ∇B_h (used in B*, kernel unchanged)
```

Identities. All verified to ≤ 8e-16 in the replica (Appendix A.1) and to be verified in production by GCV-02:

```
(I1) Σ_c B_c·(C₁E)_c = Σ_n E_n·(C₂B)_n                   (C₂ = C₁ᵀ, summation by parts, periodic)
(I2) div_h(C₂ M) = 0 at centres                           (no magnetization charge)
(I3) Σ_p μ_p w_p b_p·ΔB_h(X_p) = −V Σ_c M_c·ΔB_c           (any ΔB)
(I4) with ΔB_c = −cΔt (C₁E^{n+θ})_c:  Δt V Σ_n J_M,n·E_n^{n+θ} = Σ_p μ_p w_p b_p·ΔB_h(X_p)
```

(I4) is the discrete betatron exchange μ b·∂_tB at fixed X, with b frozen within the step. The change of |B| is b·ΔB + O(|ΔB⊥|²/|B|); that second-order remainder is the Phase-4 item.

The mirror force and the ∇B drift then use the exact gradient of the same interpolant, so the work done along the displacement and the field energy belong to one Lagrangian structure. In `DECISION_SUPPORT_RESEARCH.md` §4.3, the variation of μ|B_h(X)| with respect to B_c gives the deposit, and with respect to X gives the force.

**Implementation plan (files):**

| Step | Change | File |
|---|---|---|
| 1 | Centre-node accumulator for M: 3 doubles per centre. Reuse the centre associated-data layout as `divEIndex`/`phiIndex` do | `pic_field_solver_ecsim.cpp` (Init offsets), `pic.h` |
| 2 | Deposit in the non-AVX `ProcessCell`: for GC markers, add −μ w b S_c(X)/V to the 8 centres of the centre stencil at X. These may lie in neighbouring cells or blocks, so ProcessCell must write to centre ghosts. This is a new write pattern: today ProcessCell writes only its 8 corners | same |
| 3 | Reverse halo (sum ghosts into owners), then forward halo of M, width 1 centre layer, across blocks and MPI ranks. Reuse or extend `ecsim/halo_sync.{h,cpp}` | `ecsim/halo_sync.*` |
| 4 | J_M = c C₂ M at corners, using exactly the RHS curl-B coefficients (`get_stencil.cpp` `coeff4` pattern). **Superseded (design §5.5 (4)):** it is scattered from real centres before the corner J reduction, not added to CornerJ after the J exchange, because shared corner objects would receive it more than once | `pic_field_solver_ecsim.cpp`, `ecsim/` |
| 5 | L1: `GetGCMagneticFieldAndGradient` returns the exact derivative of the trilinear centre interpolant in place of the half-cell centred differences. One stencil instead of seven (§2f). The deposit and the push keep calling the same function | `pic_field_solver_ecsim.cpp` |
| 6 | Remove the option-E call from the GC path. Keep `DepositMagnetizationCurrent` and its tests (verified kernel), documented as not used by GC | `pic_field_solver_ecsim.cpp`, READMEs |

**Buffers and time levels:**
- The deposit at the end of step n−1 uses B^n (`CurrentBOffset`) for b and S_c(X^{n+1/2}).
- The push of step n uses the same B^n (`PrevBOffset`).
- The Faraday update of step n produces ΔB = B^{n+1} − B^n, which (I4) pairs with J_M of the deposit.

Consistent as in Phase 1.

**R1 interaction.**
- The transport point X* uses ∇|B_h|(X*) from the same function. It affects only the position update, not the energy identities, which are at fixed X^{n+1/2}.
- The discontinuity of ∇|B_h| at centre-cell faces makes R1's midpoint evaluation piecewise smooth. GCV-04 (b–d) must be rerun to confirm the orders. **Open question:** does the kink degrade the d2 period order? The 1-D replica (A.2) shows that the leapfrog energy error grows near S₁ kinks.

**AMR (open design).**
- At coarse/fine interfaces, `CellCentered::Linear` uses interface-specific weights (`src/pic/interpolation/README.md` §3.2–3.3).
- (I3) holds for any linear interpolation if the deposit uses the **transpose of the identical stencil**. The row-stencil representation (`cRowStencil`) must therefore be used to deposit, not a separately coded CIC.
- (I1) at AMR interfaces depends on whether ECSIM's C₁/C₂ remain adjoint there. That is to be measured by GCV-02 (AMR case) before any claim.

**Option b (S₂ quadratic pair, Morozov et al. 2026, arXiv:2610.01429, full text read in the research report).**
- Quadratic B-spline weights over 27 centres are used for the GC B interpolation and the M deposit; ∇|B_h| is C¹.
- The B/M kernel is independent of the J/E kernel, so the 27-neighbour mass-matrix pattern is unchanged.
- Costs: a ghost width of **1 centre layer** for M and B (the stencil is {k−1, k, k+1} around the marker's cell; the earlier "2 layers" was wrong, design C-11), 27-centre deposits, and new AMR weights (not designed: uniform meshes only).
- **Adopted as D19** (2026-11-29).

**Cost.**
- Per GC marker: 8 centre writes plus 1 stencil for B and ∇B (vs 7 now).
- Per step: one C₂ pass over the centres, plus the two halo exchanges.

### 2b. The ∂b/∂t term (D6 → D22)

**Decision D22 (accepted 2026-11-29): option A2**, route A plus the lagged moving magnetization. Design: `PHASE2_DESIGN.md` §7.
- **Why M_v.** Adding −(m v∥/q)∂_t b to E* alone adds a particle-energy source −m v∥ ∂_t b·Ẋ that the Phase-1 field sources do not return to the field (P2-F4). The moving magnetization
  ```
  M_v = (m v∥/|B|)(I − bb)Ẋ
  ```
  is the B-variation of the m v∥ b·Ẋ term of the GC Lagrangian. It closes the balance exactly (`phase2_checks/dbdt_energy_identity.out.txt` I-a…I-c).
- **Options.**
  - A0: omit the term.
  - A1: route A without M_v (degrades the energy balance).
  - **A2: route A plus the lagged M_v, opt-in, default OFF.**
  - A3: A2 with a B^{n−2} buffer.
  - B: Phase 4.
- **Status.** A2's discrete energy defect is O(Δt) per unit time. It is enabled only after the derivation gate G-2b (reviewed by the user), GCV-17 and the GCV-10 W-db case PASS.
- **Adams–Bashforth caveat.** The variant mentioned below is second order only for spatially uniform ∂_t b, unless B^{n−2} is kept (that is A3).

**Equations** (Littlejohn/Cary–Brizard, SI form; the research report §5.1 verified the form in Brizard & Tronci 2016):

```
E* = E − (μ/q)∇|B| − (m v∥/q) ∂_t b
δV  = (−(m v∥/q) ∂_t b) × b / B*∥            (drift from the new E* term)
δv̇∥ = (q/m) B*·(−(m v∥/q) ∂_t b)/B*∥ = −v∥ (m v∥/q)(∇×b)·∂_t b / B*∥     (b·∂_t b = 0)
```

- Ordering: the term is O(ε) like the retained drifts. Relative to the curvature drift it is ~ ω/(k∥ v∥).
- From the research report: v_A/v_te ≈ 0.34 at Enceladus, and grid whistlers at the Moon give 0.67. The term is not uniformly negligible.

**Route A, lagged and stored (recommended).**
- At the deposit (end of step n−1), both B buffers hold B^n (Current) and B^{n−1} (Prev). Evaluate

  ```
  (∂_t b)_p = [b^n(X_p) − b^{n−1}(X_p)]/Δt
  ```

  with the same L1 function on both buffers, and store it per marker (+3 doubles in the GC particle layout).
- The kernel takes (∂_t b)_p as an input through E* (new optional argument).
- The deposit and the push use the stored value, so J_solve = J_push stays exact.
- Accuracy: the term is evaluated at time level n−½ instead of n+½, an O(Δt) lag in an O(ε) term. Second-order variants (Adams–Bashforth with two stored values) are possible; the GCV-17 order measurement decides.
- Energy: the exact parallel identity (§2.3 of `PHASE1_DESIGN.md`) generalizes. Algebraically, q E·V̄ = ΔK∥/Δt + μV̄·∇|B| + (m v∥ ∂_tb)·V̄-type terms. The exact form must be re-derived with the stored value, as a derivation item before coding.
- Liouville: the Jacobian identity ∂_a(B*∥ ż^a) = −∂_t B*∥ (Brizard & Tronci 2016) holds only with a consistent ∂_t b, and the lag breaks it at O(Δt). This is a declared limitation.

**Route B, implicit (not recommended now).**
- b^{n+1} depends on E^{n+θ} through B^{n+1} = B^n − cΔt C₁E^{n+θ}. A time-centred ∂_t b is therefore linear in E^{n+θ} through C₁, evaluated at the 8 centres around X.
- The marker response then couples to the corners of those centres: a stencil of 64 corners instead of 8. The ECSIM mass-matrix pattern grows from 27 to 125 neighbours, which is a structural change to the matrix storage and the solver.
- Reconsider only in Phase 4 (nonlinear iteration), where ∂_t b at n+½ is available from the previous outer iterate at no structural cost.

### 2c. GC injection and partial steps (D14 → D26)

**Decision D26 (accepted 2026-11-29): option (iv), inject just before the deposit.** Design: `PHASE2_DESIGN.md` §9.
- **Call order (P2-F6).** Injection runs **before** the field solve of the step (`pic.cpp` `ParticleInjectionBC`, l.177, against the ECSIM `TimeStep` later in `PIC::TimeStep`). A partial push at injection time, option (ii) below, would therefore read E^{n−1+θ} and B^{n−1}.
- **Design.** A new injection callback just before `UpdateJMassMatrix` places GC markers with a position-only pre-step. They are deposited in that deposit and are consistent with the solve from their first push. Polarization is kept.
- **Legacy paths.** The legacy GC injection paths become a typed error.
- **Gates.** The GC-flux question is a derivation gate G-2c, before coding. Then GCV-18.
- The options text below is kept as the record; (ii) is **superseded**.

**Current behaviour.** `Mover_ECSIM_Implicit` stops the run when the push interval ≠ `ECSIM::dtTotal`. Injection with a partial first step (`InitiateParticle(...MOVE)`, OpenFlow, `srcConstFieldBC/bc.cpp`) is therefore impossible for GC species.

**Options.**
- (i) Inject at the start of the next full step, without a partial push. The injection-time offset is ignored: an O(Δt) flux-timing error.
- (ii) An explicit injection entry point `Mover_ECSIM_Implicit_Partial(ptr, τ)`, 0 < τ ≤ Δt, that pushes with the §2.5/R1 equations with Δt → τ and **polarization OFF**. The marker did not exist at E^n, so v_pol has no meaning for it.

Its current is not part of the solve of the injection step in either option, the same situation as for full-orbit ECSIM injection. From the next step on, the marker is deposited and pushed consistently.

**Earlier recommendation (superseded by D26):** option (ii), with an explicit separate entry point, so that the full-step consistency check stays strict for regular markers.

**Sampler** (drifting Maxwellian in the local B frame, at a boundary face with normal n̂):
- The bulk velocity u = u∥ b + u⊥. With ideal E = −u×B, the E×B drift v_E = E×B/B² = u⊥ carries the perpendicular bulk flow. Hence:
  - sample v∥ ~ N(u·b, v_t²);
  - sample v⊥ from a 2-D Maxwellian with zero mean in the E×B frame;
  - μ = m v⊥²/(2|B(X)|), with |B(X)| from the L1 function on the buffer the next deposit reads (`CurrentBOffset`).
- **Flux weighting:** GC markers cross the face with V = v∥ b + v_E + drifts, not with the particle velocity. The injected GC flux is Γ_gc = ∫ n̂·V f d³v. The particle flux differs from it by the magnetization flux n̂·∇×M/q. Since the normal ∇B drift depends on μ (and the curvature drift on v∥²), the flux weight is **joint** in (v∥, μ): v∥ and μ cannot be drawn independently where n̂·(∇\|B\|×b) ≠ 0 (design §9.4, second review).
  - **Open question:** which flux should a boundary condition prescribe? The physical particle flux includes the gyration, so the magnetization part must be accounted for, e.g. by a boundary sheet of M.
  - Deferred to a derivation with GCV-18; no assumption is made here.
- **μ initialization in non-uniform B** uses the marker's own |B(X)|. The existing `test/srcConstFieldBC/main_lib.cpp` uses uniform B0, which is valid only for uniform fields.

### 2d. Non-periodic boundaries (D15)

**E^n at the push.**
- Phase 1 reconstructs E^n = (E^{n+θ} − θE^{n+1})/(1 − θ).
- `setE_half_BC` and `setE_curr_BC` can impose the boundary values of the two levels independently (IMPL-A report), so at boundary corners the reconstruction differs from the deposit's E^n.
- Proposed fix: a dedicated corner buffer E^n_saved (3 doubles per corner), allocated only when the GC model is compiled in. It is copied from `CurrentEOffset` **where the deposit reads E^n, at the start of `UpdateJMassMatrix`**. The first draft placed the copy at the start of `ECSIM::TimeStep`, but `setE_curr_BC` runs there, after the deposit (finding F25). The push reads the buffer. This removes:
  - the reconstruction, whose round-off grows like ε/(1 − θ): in the reviewer's probe the relative current mismatch is 5.45e-8 at θ = 1 − 1e-8 and 2.44e-4 at θ = 1 − 1e-12, and exact at θ = 0.5 and 0.99;
  - the θ < 1 restriction with polarization;
  - the boundary inconsistency. A change δ of E^{n+1} by `setE_curr_BC` after `UpdateE` shifts the rebuilt E^n by θδ/(1 − θ), which is δ at θ = ½.
- Memory: +3 doubles per corner.
- **Separate, pre-existing, also affects full-orbit ions (F25b):** `setE_half_BC` runs after the solve and can change the E^{n+θ} that the push uses relative to the E^{n+θ} the solve assumed in J_solve = Ĵ + M E^{n+θ}. GCV-19 must check, at the markers next to every non-periodic face, that the push current equals the solve current with the E^{n+θ} actually used (an oracle that does not reuse the production result), for GC electrons and for full-orbit ions. A mismatch there is a field-BC design question, to be decided before 2c.
- **Order:** 2d is the first Phase-2 work item (review 2026-11-29).
- **Kernel and K1 (D21, accepted 2026-11-29).** Removing the rebuild also removes the kernel's θ < 1 check with polarization (`gc_implicit_response.h`). The K1 case that enforced it becomes K1 v2.
- **Test hooks (D24, accepted).** Run-time pointers, default null. `PushRecord` gives the adapters V̄ from the production push; `ContactRecord` gives GCV-23 the attempted predictor and transport segments, their velocities, stage and outcome, before an absorbed marker is deleted (design §3.3). Tests and production run identical object code.
- **B^n callbacks (second review).** `setB_center_BC`/`setB_corner_BC` at the start of `ECSIM::TimeStep` change B^n after the deposit read it. The push then reads the changed values (`PrevBOffset`). The E^n snapshot does not cover this; GCV-19 measures it (B2 model) under D23, and D23-b must include it (design §3.2, §3.9).
- **Capture call and GCV-04.** The new `ECSIM::CaptureDepositElectricField()` is the first action of `UpdateJMassMatrix`. The GCV-04 driver, which pushes in prescribed fields without that deposit, needs one capture call. Its trajectories must stay byte-identical: the θ = ½ rebuild is exact for its static fields (design §3.6).
- **Neumann rows (P2-F7, pre-existing, all species).** `get_stencil.cpp` compacts the boundary-corner columns out of the interior rows (~l.1249), while the RHS samples M·E^n at all 27 neighbours (~l.789–843). Interior rows next to a Neumann face therefore use E^n_b where E^{n+θ}_b is meant. GCV-19 reports this as R1, without gating it.
- **D23 (accepted):**
  - (c) a read-only diagnostic of what the field-BC callbacks change, now (WI-8);
  - (b) consistent boundary rows, designed with the open-boundary model, before any Moon run (§6).

**Dirichlet / Neumann rows** (`ecsim/boundary_row.h`):
- ΔE_b = 0 (Dirichlet) or the Neumann average.
- The GC mass-matrix block of a marker near a boundary row contributes to rows that the policy then overwrites. This is the same treatment as for full-orbit species, to be confirmed by GCV-19.

**Open boundaries** (inflow/outflow): this is a field BC question, not a GC question. It needs a declared field boundary model; no new physics is assumed here.

**Absorbing surfaces (Moon).** Corrected 2026-11-29 after the external review.
- **Phase 1 tested only the end point** of the step against the body sphere, and handed the callback the radial projection of the end point (F26). The earlier text of this bullet claimed segment crossing "already in the Phase-1 relocation"; that was wrong.
- **Phase 1c** fixed the geometry in every mover: `PIC::SphereContact::FirstContact` (`src/pic/pic_sphere_contact.h`) gives the first entry of the segment X^{n+1/2} → X^{n+3/2}. The GC mover also tests the predictor half step X^{n+1/2} → X*, and absorbs the marker there if that path touches the body. Tests: `CORE-PIC-SPHERE-CONTACT-001`, `T4-BOUNDARY-BORIS-CHORD-001`, and the GCV-04 sphere case.
- **Still open:**
  - charge, energy and momentum accounting of absorbed markers: Phase 2 WI-8 adds an accounting record (charge, W_gc, momentum), tested by GCV-23;
  - the finite-Larmor-radius contact of a GC marker (it is absorbed when its guiding centre reaches the surface);
  - more than one body.
- The current of an absorbed marker was in the solve of that step, the same as for full-orbit ECSIM.
- Surface charging and sheath physics are a separate capability (D11).

### 2e. Units and normalization cleanup (F15, D2, F19–F21, F13)

| Item | Action | Test |
|---|---|---|
| F15 | One function `ECSIM::Units::ParticleChargeMass(spec, q_code, m_code, q_G, m_G)` used by both `ProcessCell` variants, the movers, the `qom`/`q_I` tables, `UpdateJMassMatrixGPU` and the divE correction. NORM: si2no; SI: raw and `·charge_conv`/`mass_conv`. μ conversion likewise. **Bitwise pre-check P-15 first** (design §4.1): `si2no_q` matches `q·charge_conv` only to the 1e-12 tolerance of `units.cpp`. If a nightly path changes bitwise, a reviewed reference update is a user decision (open) | GCV-13 part A with a non-default (l_SI, m_SI) pair and **u_SI = c_SI in every NORM run**. With `LightSpeed` = 1, u_SI is the physical c of the run; the const-field-bc preset (u_SI = 5e4 m/s) and the default (1e6 m/s) would simulate different c (design §4.8). Also the `CORE-UNITS-001` extension |
| D2 | After the user decision: either SI of record, or NORM with u_SI = c. A named c_sim decoupled from u_SI only if a reduced-c study is wanted | GCV-13 |
| F19 | **Superseded by F24 and fixed in Phase 1c** (all deposit paths; the user approved the change of the printed energy lines on 2026-11-29). Closed after the 1c gate | GCV-05 A7; 1c regression |
| F20 | Truncated ε0, μ0 in SI c (4.4e-10). Either keep and document, or switch to CODATA and recompute the SI oracle constants (GCV-03a uses the code's constants by design). **Tied to D2 (open).** A switch also changes the GCV-01 v2 SI integrity criterion (design §5.8.2) | GCV-03a SI |
| F21 | `nIntersectionFace` uninitialized (`pic_mover_boris.cpp` ~l.378 in Boris and ~l.686 in Markidis2010, re-located 2026-11-29). Initialize to −1, affecting only the undefined path | 24-test regression byte identity |
| F13 | Dead debug block in `drift_velocity.cpp:135–139`. Remove | compile + T4-GYRO tests |

### 2f. Performance of the GC path

Current per GC marker per step:
- deposit: 1 B stencil + 6 shifted B stencils (∇B by centred differences) + 1 E stencil + up to 6 tree searches;
- push at X: the same;
- push at X* (R1): the same again.

That is ≈ 21 B stencils and 3 E stencils per marker per step.

**Planned reductions** (updated for D19, design §6):
- The S₂ exact ∇B_h needs **1** stencil per evaluation point: 27 centres with analytic weight gradients, in place of 7 shifted trilinear stencils. The fixed S₂ centre set depends only on the marker's cell, so it is **cached per cell**.
- The centre-M deposit is **not** fused into `ProcessCell`. It runs as a separate pass, because writes to neighbour centres from concurrent cells would race.
- Determinism card **GCV-22** (new label, design §6.3).
- Per-cell caching of the 8 centre B values and the 8 corner E values. The deposit already iterates by cell, and the push iterates by block and cell in the ECSIM loops.
- Reuse of the kernel output between deposit and push is **not** possible: the push needs E^{n+θ}, which is unknown at deposit time.

**Thread safety.** The L1 functions must be re-entrant, with no static scratch. Audit them and add a 4-thread OpenMP and MPI-multithread consistency run (GC variant of `fast-wave_multithread_*`).

**Profiling targets** (planning targets, to be measured, not commitments):
- GC cost per marker ≤ 3× the Lapenta2017 cost per particle after 2a + 2f;
- the field-solve share reported separately (Phase 3).

### 2g. Phase-2 gate cards (provisional labels; acceptance frozen in each README before its first run)

Common to all cards:
- production entry points via thin drivers in `test/`;
- NORM and SI builds;
- np 1 and 4 where decomposition matters;
- artifacts in `test_output/gc_pic/<label>/<UTC>/` (`result.json`, run manifest, logs, executable and source hashes);
- status semantics PASS/FAIL/ERROR/SKIPPED per AGENTS.md; a predecessor that is not PASS means SKIPPED.

| Card | Purpose | Oracle | Procedure / metrics | Proposed acceptance | Predecessors |
|---|---|---|---|---|---|
| GCV-01 **v2** (D20) | Magnetization current with the S₂ deposit | physical value c μ n0 a (b×ĝ) at interior nodes (A1′); the exact rational oracle of the new composition (A3′); the sheet integral (A3″) | as registered; plus a ∇\|B\| case | ≤ 1e-10 relative, thresholds unchanged (design §5.8.2). v1 "as frozen" cannot pass with any centre deposit | Phase 1, WI-3 |
| GCV-02 | Discrete identities I1–I4 of the S₂ pair in production operators | algebra; a-priori forward-error bounds γ_n | random E, B, M on uniform meshes; I1–I4 residuals; div_h J_M; the M and B halos; np 1 against np 4 | ρ_I1, ρ_I3, ρ_I4 ≤ 1e-10; ρ_I2, ρ_M, ρ_B, np-1-vs-4 ≤ 1e-12 (design §5.8.1). The earlier "≤ 10 × round-off floor of a null run" is removed: a null run gives exactly 0. **AMR case: SKIPPED** (capability unavailable, F27) | 2a, WI-1, WI-2, D19, D25 |
| GCV-10 (D27) | Energy budget of the semi-implicit scheme as a **channel closure** | invariant W = field + ions + ½mv∥² + μ\|B(X)\| + ½m\|v_E\|² (pol). The G channel uses the GC-only velocity V̄ − v_pol in both terms. Remainders: S_bet (betatron, ≥ 0 every step), S_tr (transport), S_pol (against D_pol plus the spatial transport of ½m\|v_E\|²), the model term R_polmu = μ v_pol·∇\|B\|Δt, and R_db = K_E(field gain − particle loss) | single-marker mirror-axis fixtures M-lin, M-bot (closed-form orders); cases U (thermal box), W (wave), G (GCV-12 slab), W-db (∂_t b ON, after WI-5); Δt₀/2^k | ρ_ch, ρ_cl ≤ 1e-10 per step; s_bet ≥ −1e-14; production cross-check ≤ 1e-10. Each order item uses (predicted order − 0.1), with the prediction derived for that fixture and functional before the freeze. S_tr is first order for the staggered functional (exact on the mirror axis), so the earlier "S_disp ≥ 1.8" is withdrawn (design §8.1–8.2, second review). Replaces "total order ≥ 1.8", which is not supported a priori | GCV-02, GCV-04 |
| GCV-12 | Diamagnetic slab equilibrium | analytic J⊥ = b×∇p⊥/B and B²/2μ0 + p⊥ = const; independent numerical reference: full-orbit-electron ECSIM at Ω_eΔt ≲ 0.2 | 1-D slab, GC electrons with a p⊥ gradient, full-orbit ions | J⊥ and B profile within 2% of analytic; GC vs full-orbit within combined statistical error (≥ 8 seeds) | GCV-01, GCV-10 |
| GCV-17 (new) | ∂b/∂t term (D22, A2) | RK4 of the declared continuous model (Littlejohn + ∂_t b + linear polarization drift) at Δt/1000, with the ∂_t b part isolated by a second run without it. Full-orbit Boris at Ω_eΔt ≤ 0.05 is reported as model validation, not gated | prescribed time-dependent field (a uniformly rotating B with a Faraday-consistent E); Δt refinement | e_db ≤ 2ωΔt at every level, and its order ≥ 0.9 (LAGGED); negative control OFF: e_db ≥ 0.5 (design §7.5) | G-2b, 2b, GCV-04 |
| GCV-18 (new) | Injection moments, flux and first-step consistency (D26) | moments and GC flux Γ_gc of the **jointly** flux-weighted (v∥, μ) distribution, by independent 2-D quadrature: the normal ∇B drift depends on μ | open box with an inflow face, including a case with n̂·(∇\|B\|×b) ≠ 0 that distinguishes joint from independent draws; injection just before the deposit; ≥ 8 seeds | density, flow, p∥, p⊥ and flux within 3σ; first-step deposit/push consistency M1_inj ≤ 1e-10; no run stop; the legacy GC injection paths stop with the typed error (negative control) (design §9.6) | G-2c, 2c, GCV-19 |
| GCV-19 (new) | Deposit/push consistency at non-periodic boundaries and θ near 1 | (i) snapshot consistency: J_push = Ĵ + E_conv M E^{n+θ,push} with an independent evaluator (the WI-1 gate); (ii) solve consistency: J_push against the current the solve assembled, with E^{n+θ,solve}, E^n_rhs and the deposit's B^n from production-side records (D23-c). Both sides include ions | GCV-05-type uniform oscillation with Dirichlet and Neumann faces; θ ∈ {0.5, 0.9, 0.99, 1 − 1e-8, 1}; idempotent, driven-E (B1) and driven-B (B2) callbacks; θ > 1 negative control | M1–M3 ≤ 1e-10 and M4 exact at every corner including faces (B2: M2 only). S1 (solve/push difference from `setE_half_BC`, Neumann columns and B^n changed after the deposit) is reported under D23, and its prediction must close to 1e-10. C4-type cases are excluded a priori (not decidable) (design §3.7) | 2d, K1 v2, Phase 1c |
| K1 v2 (D21) | Kernel contract after D15 | as K1 | as K1, with θ = 1 and polarization ON accepted. θ > 1 returns Success only as a kernel-algebra case (the algebraic domain is θ > 0); the supported range 0 < θ ≤ 1 is enforced by a GC-build production guard, checked in GCV-19 | as K1 | WI-1 |
| GCV-22 (new label) | Determinism of the GC path | bitwise and reordering bounds | thread and rank layouts with the deterministic exchange order | (a) bitwise; (b) ≤ 1e-12 at step 1 (design §6.3) | WI-4 |
| GCV-23 (new label) | Absorbing-body accounting | independent chord geometry applied to the attempted segments and stages recorded by the contact hook (predictor, then transport); exact sums for the records | sphere fixture with a lattice that avoids grazing contacts and gives ≥ 20 absorptions per stage | exact set, step and stage equality; records ≤ 1e-11 relative; M1 ≤ 1e-10; charge budget exact (design §10.2) | Phase 1c, GCV-19 |

---

## 3. Phase 3 — field-solve robustness and charge

### 3a. Gauss's law with GC and polarization charge (F8)

ECSIM is not charge-conserving, so Gauss's law drifts. The GL-ECSIM correction of Chen & Tóth 2019 (J. Comput. Phys. 386, 632; verified in this session) corrects particle positions so that the Gauss residual is removed. Today AMPS enables it only with the FLUID coupler (`CheckDivECorrectionSupported`).

Extension to GC markers (Gaussian units; polarization included, D8):

```
ρ_i     = Σ_i q w S(x)                     ρ_gc = Σ_e q w S(X)
P_pol   = Σ_e (m w / |B|²)(I − bb) E S(X)    (polarization density; c² factor in Gaussian units)
Gauss:  ∇·(E + 4π P_pol) = 4π (ρ_i + ρ_gc)          residual R = ∇·(E + 4πP_pol) − 4π(ρ_i + ρ_gc)
```

**Correction.** Solve for a correction potential with the residual as source, then displace the markers:
- full-orbit ions as in GL-ECSIM;
- GC markers by δX ∝ −∇φ_c along all directions.

The displacement is a numerical correction, not drift-kinetic motion, and its size is bounded by the residual.

**Open questions** (derivation before coding):
0. **Does a separate P_pol belong in Gauss's law at all?** (Design O-12, second review 2026-11-29.) The Phase-1 markers are displaced by v_pol: the transport velocity contains P(E^{n+θ} − E^n). Their deposited charge therefore already carries the polarization displacement, and the Gauss form above would count it twice. The derivation must decide between "markers carry v_pol, no P_pol in Gauss" and "markers without v_pol, P_pol in Gauss" before the rest of 3a is designed.
1. Should the GC correction also carry a polarization-charge part (moving P_pol), or should P_pol enter only through the dielectric operator ∇·(I + 4πχ_pol)∇?
2. The energy change caused by the correction must be accounted for in GCV-10.
3. Standalone boundary conditions (periodic, Dirichlet, Neumann) for the correction potential.

**Prerequisite:** F15. The current `q_I` uses `charge_conv`, which is inconsistent with `si2no_q` for non-default factors.

**Files:** `pic_field_solver_ecsim.cpp` (divE path, `PoissonUpdateRhs`, `CheckDivECorrectionSupported`, net-charge routines), the GC deposit of ρ_gc and P_pol, `ecsim/` stencils for div. Gate: GCV-14.

### 3b. Convergence control (F9; GCV-11)

**Status 2026-11-28: implemented in Phase 1b** (`src/pic/ecsim/README.md` §5; GCV-11 v2 PASS). Implemented: true residual, restart by iterative refinement, residual policy and `LinearSolverReport`. **Remaining here:** the automatic floor rule below (τ ≥ C·κ_est·ε, from a κ estimate), which today is applied by each test's a-priori τ rule.

- **True residual:**
  - after `Solve`, compute r = b − A x with one extra matvec in `srcInterface/LinearSystemCornerNode.h` (AMPS side; the SWMF library is untouched);
  - record ‖r‖/‖b‖ and the iteration count per step in the run manifest;
  - classify a step as ERROR when ‖r‖/‖b‖ > τ, with τ declared per run.
- **Attainable precision.** GCV-05 C4 found unpreconditioned GMRES stalling at 1e-14 to 3.8e-13. The replica (A.3) gives κ·ε of the same order for that operator. Rules:
  - τ must be declared ≥ C·κ_est·ε with C ≥ 10;
  - κ_est from a cheap estimate (a few Lanczos/Arnoldi steps, or the analytic uniform-plasma bound of A.3);
  - a requested τ below that floor is a configuration ERROR, not a silent pass.

### 3c. Preconditioning at true c (D9)

**Replica sizing** (A.3, uniform plasma Fourier symbols, true c, θ = ½, nominal regimes):

| Regime | n/n0 = 1: κ(L) | spread(P0⁻¹L) | n/n0 = 10⁻³: κ(L) | n/n0 = 0 (vacuum): κ(L) |
|---|---|---|---|---|
| Moon solar wind | 2.9 | 1.9 | 1.9e3 | 4.2e4 |
| Moon plasma sheet | 2.4 | 1.9 | 4.9e2 | 1.0e3 |
| Enceladus | 3.5e3 | 77 | 2.4e5 | 2.6e5 |

- P0 is the local 3×3 mass block I + 4πθΔt M_loc.
- Including the curl-curl stencil diagonal (P1) did **not** help in any case; at Enceladus density it was worse (spread 2.2e3).

**Interpretation:**
- In dense plasma the GC response dominates, and the operator is well conditioned at the Moon.
- In near-vacuum, the lunar wake core, L → I + (θcΔt)²∇×∇× with κ ≈ 1 + 4(θcΔt/h)². No point-block preconditioner helps.

**Measured in Phase 1b (2026-11-28).** P0 is implemented as `BlockJacobiMass`.
- It was adequate for GCV-05 v3 (uniform dense GC plasma).
- On the GCV-06 quiet-start whistler fixture it was **worse** than no preconditioner (v3b): the mass symbol nearly vanishes at the x/y Nyquist modes of the 1-ppc lattice.
- Every |Ω_e|Δt ≥ 10 GCV-06 case (except r10 k0.3 w10) did not converge within 4 × 1000 iterations without it.

The curl-curl-class preconditioner of step 3 is therefore **required** (no longer conditional) for GCV-06 v4 (§3e).

**Plan:**
1. P0 (right-preconditioning in the AMPS matvec wrapper): cheap, and effective where n is high. Done in Phase 1b.
2. Measure GCV-11 iteration counts on a density-hole (wake-like) configuration.
3. If the counts exceed a declared target, implement a preconditioner for the shifted curl-curl operator. Candidates: geometric multigrid, or an auxiliary-space (H(curl)) method. Those references are standard literature, **not verified in this session**; a literature check comes before the design.

The iteration-count target is a **user decision**; suggested starting point ≤ 100 matvecs per solve at production resolution.

### 3e. GCV-06 v4: F5 redesign and whistler re-run (moved from Phase 1, user decision 2026-11-28)

**Why Phase 3.**
1. **Solver.** 16 of the 46 v3 runs are not decidable without a preconditioner that works at |Ω_e|Δt ≥ 10 (§3c). GCV-06 has to be re-run after §3c in any case.
2. **Discrete operator.** The F5 floor is a property of the discrete operator on a given source: round-off in push, deposit and interpolation (proposal §16.3). Phase 2 changes that operator:
   - 2a replaces the magnetization deposit and the ∇|B| pair (D19: the 27-centre S₂ interpolant with a new summation order, a new M deposit pass and halo);
   - 2b adds ∂b/∂t (and M_v, D22);
   - 2d changes the E^n bits used by the polarization term (the WI-1 snapshot);
   - 2f changes the summation order (WI-4 caching).

   The preconditioner then changes how solver error enters. An F5 design calibrated before those changes would not apply to the source it gates.
3. **Rules.** A v4 definition must be declared and frozen before any v4 run (AGENTS.md). It must not be derived from the v3 acceptance results, because that would amount to tuning the fixture after a failure. The calibration below therefore uses separate, declared calibration runs on the Phase-3 source.

**Preparation that may start earlier, without production changes:** the floor model and its tools (items 1–2), on the Phase-1 source, as development information only.

**Work items** (full detail, equations, run matrix and test specification: **`GCV06_V4_PLAN.md`**):
1. **Identification of the floor mechanism** (development; any source). Read-only diagnostics D1–D6 separate the hypotheses:
   - H1, storage rounding of the total B;
   - H2, rounding of x–y marker positions;
   - H3, cancellation in the RHS and deposit;
   - H4, the summation order of corner contributions;
   - H5, the solver residual (not bounded yet: the v3 figure of 12 % is a scale comparison, which assumed that each per-step error reaches the final state with gain ≤ 1; corrected 2026-11-29);
   - H6, the Phase-3a GL correction.

   Plan §3, §5.
2. **A-priori floor model.** Propagate the identified rounding injections through the exact full-grid one-step propagator (a block-circulant extension of `full_grid_symbol`), with Monte Carlo, to get the floor Φ_q(N) and the relative part R_q. New self-tests V14–V18. Plan §6.
3. **Calibration set** (declared; gated Phase-3 source; no acceptance criterion evaluated): 114 runs at ε ∈ {1e-6, 1e-5, 1e-4} (E-only also 1e-3), NORM and SI.
   - Zero-amplitude runs are a **structural check only**: at ε = 0 the fixture is exactly static, so its non-uniformity must be exactly 0. The floor appears only for ε > 0. This corrects the "null run gives the amplitude-independent floor" wording of the first version of this section.
   - Model validation: within a factor 3; otherwise an empirical envelope (oracle level 5, labelled).
   - Plan §7.
4. **Amplitude window per case**, under the existing support rule (bound ≤ threshold/10):
   - ε_min = max_q Φ_q/(s_q(T5/10 − R_q)) from F5;
   - ε_max from the F3, F4, S2 and F1 bounds, with C2 re-derived on the Phase-3 source;
   - ε* = √(ε_min ε_max), off the calibration grid;
   - an empty window means the case is undecidable a priori: listed before the run, run as information, excluded only with the user's approval.
   - A feasibility illustration with v3 numbers (not a v4 input) shows empty windows for the GC |Ω_e|Δt = 10 classes and for pol-OFF E-only, and open windows at |Ω_e|Δt ≤ 1.
   - Plan §8.
5. **F5 form, decision D18** (plan §9):
   - (a) per-quantity, support rule 10 (recommended; weakens nothing);
   - (b) support factor 3 for F5 only (a rule change);
   - (c) energy-norm structural criterion (a criterion change).

   (b) and (c) need explicit approval.
6. **v4 definition and campaign** (plan §11–12):
   - the Phase-3 preconditioner;
   - the τ rule recomputed;
   - non-convergence is ERROR **inside** the gate (the v3 exclusion was Phase-1 only);
   - minimum coverage: every acceptance case in NORM and SI, plus both FO controls and the np-4 repeats.

   Keep the v3 results unchanged. Everything else (thresholds, criteria, case grid, step counts, oracles) is unchanged.

**Gate.** GCV-06 v4 PASS: every gated criterion of v3 §8/§14 (F1, F3–F7, B1, L1, S-type), with thresholds unchanged, on every decidable acceptance case.

**Predecessors:**
- GCV-05 (re-run on the Phase-3 source, with the gate scope declared for that campaign);
- GCV-11;
- the §3c preconditioner;
- the Phase-2 gates that change the operator (GCV-02, GCV-17, GCV-19).

**Effort (estimate):** 6–10 agent-days in total (plan §14):
- identification: 1–2 agent-days;
- floor model: 2–3;
- calibration: 1–2, plus 15–20 h of compute;
- window and freeze: 1;
- campaign: 1–2.

### 3d. Phase-3 gate cards

| Card | Purpose | Oracle | Proposed acceptance | Predecessors |
|---|---|---|---|---|
| GCV-07 | Lower-hybrid oscillation (k⊥B electrostatic) and injection moments | analytic ω_LH for full-orbit cold ions + GC electrons with polarization; drifting-Maxwellian moments | ω within 2%; moments within 3σ | GCV-06, GCV-18 |
| GCV-08 | Thermal noise / finite-grid heating | energy budget (GCV-10); fluctuation spectrum reported | Δx/λ_De ∈ {1, 10, 100}: no secular heating beyond the GCV-10 budget over ≥ 10⁴ steps | GCV-10 |
| GCV-09 | Ion acoustic with electron Landau damping along B | kinetic dispersion (plasma dispersion function Z), independent root finder | T_e/T_i ∈ {1, 5, 10}; frequency and damping within max(5%, 3σ) for k v_te Δt ≤ a declared limit; the limit itself is reported | GCV-05 |
| GCV-06 v4 | Whistler k ∥ B0 re-run with the F5 redesign (§3e) | exact discrete propagator (oracle A), continuum dispersion (B1), a-priori floor model | v3 criteria and thresholds unchanged; amplitude window and decidability declared before the run; every acceptance case converged | GCV-05 (Phase-3 source), GCV-11, §3c preconditioner, GCV-02/17/19 |
| GCV-11 | Solver control | true residual | residual ≤ τ every step, else ERROR; iteration counts vs ω_peΔt, Ω_eΔt, cΔt/Δx, density hole (reported; target per D9) | — |
| GCV-13 | SI vs NORM; c_sim | physics invariance | identical dimensionless observables to round-off-scaled tolerance; c_sim trend reported | 2e |
| GCV-14 | Gauss residual control | discrete Gauss residual | residual bounded at a declared level with the correction; the correction's energy change within the GCV-10 budget | 3a, GCV-10 |

---

## 4. Phase 4 — energy-exact option and electron sub-cycling (research-grade, optional)

### 4a. Discrete-gradient μ|B| exchange and nonlinear iteration

**Why.** The semi-implicit step conserves energy exactly for the parallel and E×B channels, and for the betatron channel at fixed X (2a). The μ|B(X)| change along the displacement is exact only to O(Δt²).

**Discrete gradient (path) form.** Following Morozov et al. 2026, arXiv:2610.01429 (Eq. 49 as summarized in the research report §4.1):

```
V̄·(∇|B|)_p  :=  [ |B_h|(X^{n+3/2}) − |B_h|(X^{n+1/2}) ] / Δt          (projection on the actual displacement)
```

The mirror force in v̄∥ and the ∇B drift work then satisfy

```
q E·V̄ Δt = ΔK∥ + μ Δ|B_h|_path
```

exactly. The 1-D replica (A.2) shows exactness to ≤ 1.4e-14 for analytic and for S₁ (kinked) B, with Picard converging in 5–34 iterations. Implicit midpoint is not exact for non-quadratic B, and its fixed point failed to converge at S₁ kinks.

**Coupled iteration:**
- Outer loop on E^{n+θ}: fixed point or Anderson-accelerated, as in arXiv:2610.01429 (outer tolerance 1e-10, inner 1e-12 there).
- Each outer iterate:
  1. push all markers with the current E iterate (inner Picard per marker for X^{n+3/2} and v∥^{n+1}, discrete-gradient force);
  2. deposit J̄;
  3. solve the ECSIM linear system as the Jacobian approximation (the semi-implicit operator).
- Convergence: ‖ΔE‖/‖E‖ ≤ tol_outer and per-marker residuals ≤ tol_inner.
- Fallback: after N_max outer iterations, revert to the semi-implicit result, flag the step and record the energy error.

**Proof sketch** (to be written in full before coding). At convergence, J̄ used in the field update equals the marker current, as in the ECSIM theorem. The field energy change equals −Σ J̄·E^{n+θ} V Δt, and the marker energy change equals that work:
- parallel channel by the midpoint identity;
- μ|B| channel by the discrete gradient;
- betatron by (I4) at the path-averaged b.

The remaining open item is the time-centring of the polarization energy ½m|v_E|² when |B| changes within the step.

**Cost.** N_outer × (push + deposit + solve) per step; arXiv:2610.01429 states that convergence of its Anderson iteration "is not strictly proven" (research report §4.1).

### 4b. Electron sub-cycling (derivation first; D12)

Sub-cycling the electrons (N_s sub-steps per field step) with an orbit-averaged current breaks the single linearization at fixed X^{n+1/2}:
- the response becomes Σ_s W(X^{(s)}) ⊗ W(X^{(s)}) A^{(s)};
- the positions X^{(s)} depend on E^{n+θ}, so the response is nonlinear.

**Before coding**, derive and review:
1. the orbit-averaged current consistent with the θ-centring of the field;
2. its linear response, with frozen sub-orbit positions as an approximation, plus the error estimate;
3. the energy theorem, or its defect;
4. the interaction with injection (2c) and the hand-off (5b).

References for orbit averaging (e.g. Cohen, Langdon & Friedman 1982) are cited in the proposal §12 as standard, **not re-verified** in this session.

### 4c. Phase-4 gate cards

| Card | Purpose | Acceptance (proposed) |
|---|---|---|
| GCV-10 (nonlinear) | Energy budget with the discrete gradient + outer iteration | \|ΔW/W\| ≤ 10 × tol_outer per step; iteration counts reported |
| GCV-20 (new) | Sub-cycled electrons | Langmuir, whistler and ion-acoustic frequencies vs the non-sub-cycled scheme at the same field Δt within a declared tolerance; energy defect as derived |

---

## 5. Phase 5 — validity monitor and GC ↔ full-orbit hand-off

### 5a. Validity monitor (D3, D4; closes F12)

Computed per marker in the push, from exactly the fields the push uses (L1 at X^{n+1/2} and X*), and aggregated per cell and per output interval:

| Quantity | Definition | Threshold (D3 recommendation, user to freeze) |
|---|---|---|
| ε_g | √λ_max ρ⊥/\|B\|, λ_max = largest eigenvalue of PᵀDᵀDP, D = ∇B, P = I − bb (Pfefferlé et al. 2015, verified) | ≤ 0.1; sensitivity run at 10⁻² |
| ρ_e/Δx | thermal ρ_e or marker ρ⊥ | ≤ 0.4 (Bacchini et al. 2020, verified) |
| κ_e | √(R_c/ρ) at local minima of R_c (Büchner & Zelenyi 1989; Delcourt et al. 2017, verified) | ≥ 3 |
| E⊥/(c_sim\|B\|) | — | < 1, hard ERROR |
| ε_E, ε_E∥ | v_E/(Ω_e L_E), \|E∥\|/(v_t\|B\|) | ≤ 0.1 (**no published basis**) |
| ε_τ | 1 − B*∥/\|B\| | ≤ 0.1 (**no published basis**); B*∥ ≤ 0 is a typed invalid event (already in the kernel) |
| ν_en/Ω_e, ν_en Δt | where neutrals are present (Enceladus) | reported; any use needs the collision operator (D11) |

- **Output:** a manifest section with, per quantity, the maximum, the violating fraction, and a list of the worst cells and steps; optional field output of the per-cell fractions.
- **Actions (D4):**
  - flag;
  - ERROR above a declared fraction;
  - delete with accounting only for |B| = 0 or non-finite fields;
  - hand-off (5b) where enabled.

### 5b. GC ↔ full-orbit hand-off (D17)

**Full-orbit electron species.**
- (i) Lapenta2017 at the global Δt. It enters the mass matrix today through α, but gyration is aliased for Ω_eΔt ≫ 1, giving a wrong effective Larmor radius and ∇B drift (Vu & Brackbill 1995; partially verified bibliographically). It is acceptable only as a mechanism test.
- (ii) An asymptotic-preserving mover (Ricketson & Chacón 2020, verified; adaptive sub-steps with Γ = 0.1 and Δμ/μ ≤ 0.15 per step). Its implicit response needs the sub-cycling derivation of 4b.

**GC → FO map** (first order; research report §1.3):

```
x  = X + ρ(φ),  ρ = (m/(q|B|²)) B × v⊥,   v = v∥ b + v_E + v⊥(cos φ e₁ + sin φ e₂),   |v⊥| = √(2μ|B(x)|/m)
```

- The gyrophase φ is either random (CHIMP, Sorathia et al. 2021) or stored (Bacchini et al. 2020). This is a user decision; the research found both in use.
- Energy at the switch: set |v⊥| from μ and |B(x)| at the FO position. This conserves ½m v∥² + μ|B| + ½m|v_E|² exactly, to be shown in the derivation.

**FO → GC map:**

```
X = x − (m/(q|B|²)) B × (v − v_E),   v∥ = v·b,   μ = m|v⊥ − v_E,⊥|²/(2|B|)
```

This is first order (Pfefferlé et al. 2015; Snicker et al. 2010 per the research report). μ is not conserved across an FO excursion: Pfefferlé et al. report 20%.

**Accounting at each switch:**
- charge position jump |ρ|: Gauss residual, handled by the Phase-3 correction;
- current: GC magnetization vs FO gyration current, equal only on average;
- energy and momentum: recorded per switch.

**Hysteresis:** switch to FO at ε > ε_hi and back at ε < ε_lo < ε_hi to avoid chatter. No published value was found (research report §1.3), so this is a **user decision**.

### 5c. Phase-5 gate cards

| Card | Purpose | Oracle | Proposed acceptance |
|---|---|---|---|
| GCV-15 | Monitor behaviour | constructed fields with known ε values and a magnetic null | flags exactly the predicted cells; zero-B handled by the declared action; no silent freeze |
| GCV-16 | Cross-model low-frequency benchmark | independent numerical reference: resolved full-orbit-electron ECSIM | Alfvén and ion-cyclotron waves at Δx ≫ ρ_e: frequencies and damping within combined statistical error |
| GCV-21 (new) | Hand-off conservation | exact accounting identities; full-orbit reference | charge, energy, momentum per switch within declared tolerances; a current sheet with κ_e crossing 3: sheet structure vs the full-orbit reference within combined statistical error |

---

## 6. Phase 6 preview — application integration (not detailed here)

**Rules.** Governed by `AGENTS.md` and the application roadmaps:
- no new srcMoon U/I IDs;
- GCV coverage gaps for srcMoon go to `srcMoon/test/TEST_GAP_PROPOSALS.md`;
- no observational scoring before the linked gates;
- forcing from authoritative data packages only.

**Prerequisites from the Phase-1 review (2026-11-29), for both bodies:**
- **AMR.** Phase 1c fixed the deposit's B lookup at coarse/fine interfaces (F23). The fix is verified by the GCV-01 AMR case: PASS, against FAIL before the fix. The ECSIM field operator itself has no refinement-jump handling (F27, **confirmed by a run**: `BuildMatrix` crashes at np 4 on a 2:1 mesh, and the corner current at hanging nodes is unconstrained). A lunar or Enceladus ECSIM run therefore needs either a uniform-resolution mesh or an AMR-capable ECSIM operator with its own verification.
- **Non-periodic boundaries:** 2d/D15 and GCV-19 (F25, F25b).
- **Absorbing body:** the Phase-1c contact geometry (F26), plus the accounting of Phase 2 WI-8 (GCV-23).
- **Open boundaries:** a declared open-boundary field model with consistent boundary rows (D23-b), before any Moon run.

**Moon:**
- D06 ARTEMIS forcing (I25/I26/I35/I40 dependencies).
- The wake as near-vacuum, which makes the Phase-3 preconditioner decisive (A.3).
- Crustal-anomaly boundaries and thin magnetotail current sheets need the Phase-5 hand-off (research report §2).
- The dayside photoelectron sheath and surface charging are a capability gap (D11).

**Enceladus:**
- An electron–neutral collision operator in (v∥, μ), because ν_enΔt = 0.3–1.35 at INMS densities (research report §2).
- Dust charging, because n_e/n_i < 0.01 in the plume.
- Grid resolution for grid whistlers (D5).

---

## 7. Cross-cutting

### 7.1 Test registration
- **Each new card:**
  - a provisional GCV label;
  - a README with the full AGENTS.md specification, criteria frozen before its first run;
  - after the first PASS on a registered source, a nightly Table entry (family `pic-field-solver`) via the existing `table_parser` regeneration recipe.
- **Unit-level kernels** (e.g. discrete-gradient helpers, monitor quantities) go into the `src/test` registry with complete registration: manifest, inventory, traceability, catalog, harness pins.

### 7.2 Regression gates for every production change
1. The 24 nightly ECSIM tests, with **byte identity of the NORM full-orbit outputs** against the archived baseline (`test_output/ecsim_regression/baseline_outputs/`, to be archived after Phase 1). Two Periodic-BC tracker `.pt` files are excluded; they are nondeterministic run to run, as shown pristine-vs-pristine.
2. GCV-01, GCV-03a, GCV-04, GCV-05, GCV-11, and every later GCV card that is already PASS.
   - GCV-06 v3 is run as **information** until v4 passes: the 26 v3 gate members that passed should still pass, and the F5 values are reported.
3. The `src/test` suites: deposition, K1, ECSIM operators and boundaries, field solver, harness.

### 7.3 Documentation and code quality (AGENTS.md)
For every change:
- detailed comments with equations, units and frames;
- named configuration and no hidden constants;
- documented failure behaviour (typed status, exit with context);
- README updates in `src/pic/ecsim/`, `src/pic/gyro/` and the proposal sections;
- a completion report per work package.

### 7.4 Risk register

| Risk | Likelihood | Impact | Mitigation | Owning gate |
|---|---|---|---|---|
| Near-vacuum conditioning at true c makes the solve too expensive | high (A.3: κ up to 2.6e5) | high | P0 first; multigrid-class preconditioner; measured targets | GCV-11 |
| ∇\|B_h\| discontinuity (S₁) degrades orbit accuracy with R1 | resolved by D19 (S₂; the D/a replica fails GCV-04 a priori) | — | S₂ pair; GCV-04 re-run on the WI-3 source | GCV-04, GCV-10 |
| B/M boundary model at non-periodic faces gives a spurious edge current | medium | medium | D25 fold, per-face choice | GCV-02, GCV-19 |
| Secular betatron heating O(Δt) per unit time (R_bet ≥ 0) | certain (algebra) | medium | measured as a GCV-10 channel; Phase 4 discrete gradient | GCV-10 |
| Energy defect of the linear polarization model when \|B\| or b vary (design O-5) | certain where B varies | medium | measured as S_pol; model change only after a derivation | GCV-10 |
| Halo semantics of the centre-M deposit (design O-2) | medium | high | resolved before WI-3 coding; np 1/4 consistency in GCV-02 | GCV-02, GCV-22 |
| Ghost/halo writes from `ProcessCell` to neighbour centres break thread or MPI determinism | medium | high | dedicated reverse halo; np 1/4 and thread consistency runs | GCV-02 |
| Gauss correction for GC markers conflicts with drift-kinetic ordering | medium | medium | derivation first; bounded displacement; energy accounting | GCV-14, GCV-10 |
| ∂b/∂t lag accuracy insufficient | low–medium | medium | second-order variant; route B in Phase 4 | GCV-17 |
| Injection flux definition (GC vs particle flux) ambiguous | medium | medium | derivation with a magnetization boundary term | GCV-18 |
| Hand-off chatter or non-conservation | medium | high | hysteresis; accounting identities | GCV-21 |
| Nonlinear iteration non-convergence (Phase 4) | medium | medium | fallback to semi-implicit with a flag | GCV-10 (nonlinear) |
| Performance of the GC path | medium | medium | §2f reductions; profiling | profiling targets |
| Silent regression of the full-orbit path | low | high | byte-identity regression | §7.2 |

### 7.5 Rough ordering and effort (planning estimates only, not commitments)

| Order | Work package | Rough effort (agent-days, incl. tests) |
|---|---|---|
| 1 | WI-1: 2d E^n snapshot (D15, D21, D24) + GCV-19, K1 v2 | 1.5–2.5 |
| 2 | WI-2: 2e units cleanup (F15 with P-15, F21, F13; D2 implementation after the decision) | 1–2 |
| 3 | WI-3: 2a S₂ pair (D19, D25) + halo + GCV-02 / GCV-01 v2 (D20) / GCV-04 re-run | 4–6 |
| 3a | WI-8 (parallel to WI-3): body accounting + GCV-23; D23-c diagnostic | 1–2 |
| 4 | WI-4: 2f caching, thread audit + GCV-22 | 1–2 |
| 5 | WI-6: GCV-10 (D27), GCV-12 | 4–5 |
| 6 | WI-5: 2b ∂_t b A2 (D22) + G-2b + GCV-17 | 3–4 |
| 7 | WI-7: 2c injection (D26) + G-2c + GCV-18 | 3–4 |
| | Phase-2 total (`PHASE2_DESIGN.md` §2.3) | 19–28 |
| 8 | 3b residual check + GCV-11; 3c P0 (done in Phase 1b; remaining: the automatic τ-floor rule) | 0.5–1 |
| 9 | 3a Gauss/GL for GC + GCV-14 (derivation first) | 4–6 |
| 10 | GCV-07, GCV-08, GCV-09, GCV-13 | 4–6 |
| 11 | 3c multigrid-class preconditioner (required for GCV-06 v4, §3c) | 5–10 |
| 11a | 3e GCV-06 v4: identification, floor model, calibration, window, v4 definition and campaign (`GCV06_V4_PLAN.md`) | 6–10 |
| 12 | Phase 4 (optional) | 10+ |
| 13 | Phase 5 monitor + GCV-15 | 2–3 |
| 14 | Phase 5 hand-off (D17) + GCV-21, GCV-16 | 8–15 |

---

## 8. Closure map: open findings and decisions → phase and gate

| Item | Status after Phase 1 (if its gates pass) | Closed in | Gate |
|---|---|---|---|
| F1 GC not in mass matrix | addressed by the Phase-1 response | Phase 1 | GCV-03/05/06 |
| F3 field time levels | GC path uses L1 (explicit levels); legacy accessors remain for diagnostics | Phase 1 (GC); 2e documents the legacy accessors | GCV-04 |
| F4 legacy dispatcher | ECSIM routes GC to the implicit push; legacy kept for non-ECSIM applications | Phase 1 | GCV-04/05 |
| F6 polarization | in the response (Phase 1); polarization charge open | Phase 3 | GCV-06, GCV-07, GCV-14 |
| F8 Gauss only for FLUID | open | Phase 3 | GCV-14 |
| F9 GMRES unpreconditioned / unchecked | partly closed in Phase 1b: residual check, restart and P0 done; a preconditioner effective at \|Ω_e\|Δt ≥ 10 is open | Phase 3 (3c) | GCV-11, GCV-06 v4 |
| F22 reported GMRES residual ≠ true residual | closed in Phase 1b as a detection problem (true residual after every solve) | Phase 1b | GCV-11 |
| GCV-06 F5 at small amplitude (round-off floor, pol-OFF normaliser; proposal §16.3) | v3 FAIL on record; moved by the user decision of 2026-11-28 | Phase 3 (3e) | GCV-06 v4 |
| F10 reduced c | D2 pending | Phase 2e / 3 | GCV-13 |
| F11 ∇B not adjoint to the deposit | open; route D19 (S₂ pair) | Phase 2a (WI-3) | GCV-02, GCV-10 |
| Option-E O(h) energy-exchange mismatch (new in this roadmap) | open | Phase 2a | GCV-02 |
| F12 silent zero-B / validity | typed exits now; monitor open | Phase 5 | GCV-15 |
| F13 dead code | open | Phase 2e | compile |
| F14 coverage | improving (GCV-01/03a/04/05/06 + K1) | ongoing | — |
| F15 charge conversion mismatch | open | Phase 2e | GCV-13 |
| F17 curvature coupling | Littlejohn form in Phase 1; exact time-centring identity open | Phase 1 / 4 | GCV-04, GCV-10 |
| F19 8× energy diagnostic | superseded by F24 (all deposit paths) | Phase 1c | regression, GCV-05 A7 |
| F7 GC energy diagnostic | ½ m v∥² + μ\|B\| (work package 2); ½ m\|v_E\|² with polarization ON added in Phase 1c | Phase 1c | GCV-05 A7 |
| F23 `ProcessCell` B lookup at AMR interfaces (review 2026-11-29) | fixed: stencil cell pointers, bitwise neutral on uniform meshes | Phase 1c | GCV-01 AMR case, regression byte identity |
| F24 particle energy added 8× in every deposit path (review) | fixed: once per cell | Phase 1c | GCV-05 A7 |
| F25 E^n rebuilt in the push; boundary callbacks between deposit/solve and push (review) | open, first Phase-2 item | 2d | GCV-19 |
| F25b `setE_half_BC` after the solve changes the E^{n+θ} of the push (pre-existing, all species) | open | 2d | GCV-19 |
| F26 sphere contact tested at the end point only (review; all movers) | fixed: first-entry segment test, GC predictor test | Phase 1c | CORE-PIC-SPHERE-CONTACT-001, T4-BOUNDARY-BORIS-CHORD-001, GCV-04 sphere case |
| F27 no refinement-jump handling in the ECSIM field operator | open; **confirmed** 2026-11-29: `BuildMatrix` assumes equal-resolution neighbours and crashes (SIGSEGV) at np 4 on the GCV-01 2:1 mesh; corner J at hanging nodes is unconstrained | Phase 6 prerequisite | — |
| F28 `ComputeNetCharge` accumulates the cell-centred stencil's weights into a block-local array indexed by `LocalCellID` (`q_Center[...]`, `pic_field_solver_ecsim.cpp` ~:5513): the deposit-side form of F23 at AMR interfaces (found by the Phase-2 design, C-16) | open. Not fixed in 1c: a correct deposit into other blocks' cells needs a halo reduction. Used only with the div E correction (FLUID coupler) | with F27 (AMR ECSIM) | — |
| GCV-06 "solver ≤ 12 %" statement | corrected to a scale comparison; H5 needs the propagated bound | 3e | GCV-06 v4 (D5 of the plan) |
| F20 truncated constants | open (decision) | Phase 2e | GCV-03a |
| F21 uninitialized `nIntersectionFace` | open | Phase 2e | regression |
| Phase-1 limitations (non-periodic E^n, injection, ∂b/∂t, cost) | open | 2d, 2c, 2b, 2f | GCV-19, GCV-18, GCV-17, profiling |
| D2 | user | 2e | GCV-13 |
| D3, D4 | user | Phase 5 | GCV-15 |
| D5 | user | Phase 6 | GCV-16 |
| D6 (∂b/∂t route) | re-decided as D22 | 2b | GCV-17 |
| D7 | re-decided as D19 | 2a | GCV-02/04/10 |
| D8 | done (response); charge in Phase 3 | 3a | GCV-14 |
| D9 | P0 then measured | 3c | GCV-11 |
| D10 | GC exit in AVX (done) | — | compile |
| D11 | capability gaps | Phase 6 | application roadmaps |
| D12 | derivation first | Phase 4 | GCV-20 |
| D13 | ongoing | — | — |
| D14 | re-decided as D26 | 2c | GCV-18 |
| D15 | recommendation: E^n buffer | 2d | GCV-19 |
| D16 | R1 adopted | done | GCV-04 |
| D17 | (i) then (ii) | Phase 5 | GCV-21 |
| **D18** (new) | GCV-06 v4 F5 form: (a) per-quantity with an a-priori bound (recommended), (b) support factor 3, (c) energy norm | 3e | GCV-06 v4 |
| D19 S₂ pair | accepted 2026-11-29 | 2a (WI-3) | GCV-02, GCV-01 v2, GCV-04 |
| D20 GCV-01 v2 | accepted 2026-11-29 | 2a (WI-3) | GCV-01 v2 |
| D21 K1 v2 | accepted 2026-11-29 | 2d (WI-1) | K1 v2 |
| D22 ∂_t b A2 | accepted 2026-11-29 | 2b (WI-5) | G-2b, GCV-17, GCV-10 W-db |
| D23 field-BC consistency | accepted: (c) now, (b) before a Moon run | WI-8; Phase 6 | GCV-19 S1 (formerly R1) |
| D24 push hook | accepted 2026-11-29 | WI-1 | GCV-19 |
| D25 B/M face model | accepted: fold by default | 2a (WI-3) | GCV-02 |
| D26 injection before the deposit | accepted 2026-11-29 | 2c (WI-7) | G-2c, GCV-18 |
| D27 GCV-10 closure | accepted 2026-11-29 | GCV-10 freeze | GCV-10 |
| P2-F1 D/a first-order pointwise; fails GCV-04 a priori | resolved by D19 | 2a | GCV-04 |
| P2-F2 Phase-1 gradient not a gradient | resolved by D19 | 2a | GCV-02 |
| P2-F3 centre deposit spreads the GCV-01 sheet | resolved by D20 | 2a | GCV-01 v2 |
| P2-F4 ∂_t b without M_v breaks the energy balance | resolved by D22 | 2b | GCV-17, GCV-10 |
| P2-F5 betatron remainder ≥ 0; polarization energy defect | measured (D27) | GCV-10 | GCV-10 |
| P2-F6 injection precedes the solve | resolved by D26 | 2c | GCV-18 |
| P2-F7 lagged Neumann rows; `setE_half_BC` after the solve | measured (D23-c); D23-b before Phase 6 | 2d, WI-8 | GCV-19 S1 (formerly R1) |
| P2-F8 M boundary model needed at faces | resolved by D25 | 2a | GCV-02 |
| Second review of the Phase-2 design (2026-11-29), R2-1 … R2-7: GCV-10 G channel and R_db; R_disp order; GCV-19 solve vs snapshot and B^n callbacks; J_M on shared corners; GCV-13 A physical c and the K1 θ domains; joint (v∥, μ) flux weighting and polarization charge (O-12); GCV-23 segments | corrected in the design (`PHASE2_DESIGN.md` §18); O-12 open | 2a, 2c, 2d, 2e, 3a | GCV-10, GCV-19, GCV-02, GCV-13 A, K1 v2, GCV-18, GCV-23 |

---

## Appendix A — replica / model checks (not production evidence)

Location: `src/pic/gyro/proposal_checks/roadmap_checks/`. Hashes are in `SHA256SUMS`. Run with `/usr/bin/python3 -I <script>.py` (Python 3.8.10, NumPy 1.24.4).
*Note (2026-11-29, Phase-2 design C-14):* in isolated mode (`-I`) this interpreter imports the system NumPy **1.17.4**. Version 1.24.4 is the user-site package, seen only without `-I`. The lead re-ran all three scripts with `/usr/bin/python3 -I` (NumPy 1.17.4) on 2026-11-29. The outputs are **byte-identical** to the stored ones, so the results below do not depend on which NumPy produced them. The Phase-2 checks use only the standard library.

**A.1 `adjoint_magnetization_check.py`.** A 3-D periodic anisotropic grid with the ECSIM face-averaged curls C₁ and C₂, the centre-deposited M (S₁) and random particles.

| Check | Result |
|---|---|
| (I1) Σ B·C₁E vs Σ E·C₂B | 0 relative |
| (I2) div_h(C₂M) | 1.1e-16 (scaled) |
| (I3) particle vs grid identity | 0 |
| (I4) J_M field work vs Σ μ w b·ΔB_h | 1.8e-16 |
| Option E (corner dipole), random E | not an identity (0.50 relative) |
| Option E pointwise mismatch \|∇×E_h(X) − S·(C₁E)\|/max, smooth E at h = 1, ½, ¼ | 0.43, 0.20, 0.092, i.e. **first order** |

**A.2 `discrete_gradient_toy.py`.** 1-D parallel GC motion in a mirror B = B0(1 + x² + 0.3x⁴), analytic or S₁ (h = L/8), over 20 bounce periods. Picard iteration counts in parentheses; 60 means the iteration did not converge.

| Field | ω_bΔt | Leapfrog | Implicit midpoint | Discrete gradient |
|---|---|---|---|---|
| analytic | 0.4 → 0.05 | 3.7e-3 → 5.6e-5 | 8.8e-5 → 1.4e-6 | ≤ 8.7e-15 (5–34 iterations) |
| S₁ | 0.4 → 0.05 | 6.4e-2 → 1.1e-3 | 3.4e-2 → 1.1e-3, did not converge (60) in 3 of 4 | ≤ 1.4e-14 (10–19 iterations) |

**A.3 `preconditioner_spectrum.py`.** Fourier symbols of I + (θcΔt)²K + 4πθΔt(M_e + M_i) on a 16³ periodic grid, uniform B, Phase-1 GC response, ions with α ≈ I. Nominal regimes of the proposal Table 2 at true c. The values are in the §3c table.
- The κ·ε estimate for the dense Enceladus case (7.8e-13) is of the same order as the GMRES floor observed in GCV-05 C4.
- Limitations: uniform plasma; k-space symbols of the composed curl, not the production curl-curl stencil; non-normal operator, so the eigenvalue spread is indicative only.
