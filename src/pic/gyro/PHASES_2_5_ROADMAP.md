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
| 2 | Discrete consistency of the μ\|B\| coupling (adjoint magnetization/∇\|B\| pair), the ∂b/∂t term, GC injection, non-periodic boundaries, units cleanup, GC-path performance | with a verified energy-channel closure (GCV-10): every exact channel to round-off, every remainder predicted and quantified, including the model defects of the linear polarization drift and of the lagged ∂_t b (not "O(Δt²) for every channel": R_bet2 and R_tr are first order per unit time, design §8.1); deposit/push consistency (GCV-19) on periodic and bounded meshes, multi-rank bounded after D28. Open-boundary and absorbing-body application use is **not** claimed at the Phase-2 exit: it is gated by D23-b, GCV-18 and GCV-23 (Phase 6; seventh review) |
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
                        └─► GCV-07, GCV-08, GCV-09 (GCV-13 B deferred)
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
| **D2** | Unit convention of record and c_sim | **SI of record for GC application runs** (true c; SI path verified by GCV-03a, GCV-04/05/01 SI). NORM stays supported, guarded by GCV-13 A. Reduced c only as a declared GCV-13 sensitivity variant; NORM with c_sim = u_SI rejected for GC-electron runs. **Accepted 2026-11-29** (second record; design §4.2) | Phase 2e |
| D3 | Validity thresholds | ε_g ≤ 0.1 (Pfefferlé et al. 2015, verified); ρ_e/Δx ≤ 0.4 (Bacchini et al. 2020, verified); κ_e ≥ 3 (Delcourt et al. 2017, verified); E⊥/(c_sim B) < 1 hard; ε_E, ε_E∥, ε_τ ≤ 0.1 (no published basis; by analogy) | Phase 5 |
| D4 | Action on violation | Flag + ERROR above a declared marker fraction until Phase 5; delete with accounting only for B = 0 or non-finite; hand-off in Phase 5 | Phase 5 |
| D5 | Grid resolution vs grid whistlers / k⊥ρ_e | Campaign design; coarsen at Enceladus; test filter vs accept-and-flag at the Moon (GCV-16) | Phase 6 |
| D6 | GC equation form; ∂b/∂t | Littlejohn form (done in Phase 1). ∂b/∂t: **re-decided as D22** (2026-11-29) | Phase 2b |
| D7 | Magnetization/∇\|B\| pair | **Re-decided as D19** (2026-11-29). The S₂ pair (option b) is adopted on uniform meshes. Option D/a, the earlier recommendation, fails the frozen GCV-04 (c) C3, (d1) and (d2) criteria a priori: the exact derivative of S₁ is only first-order accurate pointwise (`PHASE2_DESIGN.md` §5.2, `phase2_checks/gcv04_replica_options.out.txt`) | Phase 2a |
| D8 | Electron polarization | Required (done in the response, Phase 1); polarization charge in Gauss, Phase 3 | Phase 3 |
| D9 | Solver control | Phase 1b supplies true-residual monitoring and P0. Phase 3 certifies the residual and qualifies the periodic and bounded preconditioners separately under D38. | Phase 3 |
| D10 | AVX `ProcessCell` | Keep the GC exit (done); port only if AVX production builds are required | any |
| D11 | Physics GC cannot provide | Separate capabilities with data packages (collision operator, dust, surface sheath) | Phase 6 |
| D12 | Electron sub-cycling | Derivation first (Phase 4); no code before the derivation is reviewed | Phase 4 |
| D13 | Test registration | Approved (GCV-01/03a registered). Each new GCV is registered after its first PASS | ongoing |
| **D14** | GC injection / partial steps | **Re-decided as D26** (2026-11-29). The partial-step push of the earlier recommendation would read E^{n−1+θ} and B^{n−1}, because injection precedes the field solve (§2c) | Phase 2c |
| **D15** | E^n at the push (polarization) | Store E^n in a dedicated corner buffer **when the deposit reads it** (start of `UpdateJMassMatrix`), so that the push uses exactly the deposit's E^n even if a boundary callback changes E afterwards (finding F25, review 2026-11-29). Exact everywhere and removes θ < 1, instead of reconstructing E^n from E^{n+θ} and E^{n+1}. **First Phase-2 work item** | Phase 2d |
| **D16** | Transport geometry | R1 explicit midpoint (adopted 2026-11-28); R2 implicit midpoint only if a later gate requires it (replica: no gain at 3–5× cost) | done (review) |
| **D17** | Full-orbit electron species for hand-off | (i) Lapenta α at global Δt, gyro-aliased but in the mass matrix today; or (ii) an AP mover with sub-steps, which needs a sub-cycling response derivation. Recommendation: (i) first as a mechanism test, (ii) for science | Phase 5 |
| **D18** | GCV-06 v4 F5 | Accepted 2026-11-30, per-quantity F5 with an a-priori bound and the existing factor-ten support rule. An undecidable exclusion needs explicit user approval. | 3e |
| **D19** (re-decision of D7) | GC B/M pair | **S₂ quadratic B-spline pair** (27 centres) for the GC B interpolant, its exact gradient and the centre-M deposit; J_M = c C₂ M. Uniform meshes only (typed exit otherwise). **Accepted by the user, 2026-11-29** (`PHASE2_DESIGN.md` §5) | WI-3 (2a) |
| **D20** | GCV-01 definition after 2a | **GCV-01 v2.** Same fixture, cases, moment and guard criteria and thresholds. The option-E discrete oracle is replaced by the exact oracle of the new composition (A1′, A3′, A3″). Any centre deposit spreads the periodic sheet, so v1 cannot pass. **Accepted 2026-11-29** (§5.8.2) | first GCV-01 run on the WI-3 source |
| **D21** | K1 contract with polarization | **K1 v2:** θ = 1 is accepted with polarization once the push reads the E^n snapshot. The kernel's θ < 1 check (`gc_implicit_response.h`) and the K1 case change with D15. The supported solver range is ½ ≤ θ ≤ 1 (the field step grows for θ < ½), enforced by a GC-build guard; θ > 0 is only the kernel's algebraic domain (design §3.3, third review). **Accepted 2026-11-29** (§3.3) | WI-1 (2d) |
| **D22** (re-decision of D6) | ∂_t b | **A2:** route A plus the lagged moving magnetization M_v = (m v∥/\|B\|)(I − bb)Ẋ, with Ẋ the GC part V_t − v_pol (D34); opt-in, default OFF until G-2b, GCV-17 and GCV-10 W-db PASS. Without M_v the term breaks the continuous energy balance (P2-F4). **Accepted 2026-11-29** (§7) | WI-5 (2b) |
| **D23** | Field-BC consistency at non-periodic faces (`setE_half_BC` after the solve; lagged Neumann rows, P2-F7) | **(c) a read-only diagnostic now; (b) consistent boundary rows, designed with the open-boundary model, before any Moon run.** **Accepted 2026-11-29** (§3.9, §10.3) | WI-8; (b) before Phase 6 |
| **D24** | Push diagnostic hook for test adapters | **A run-time pointer, default null**, so that tests and production run identical object code. **Accepted 2026-11-29** (§3.3) | WI-1 |
| **D25** | B/M boundary model at non-periodic faces | **Fold (even extension) by default; zero or a prescribed upstream M per face** where the physics says so. Plain renormalization would put a spurious current of 0.021 cμn/h into the first interior corner row. **Accepted 2026-11-29** (§5.4) | WI-3 |
| **D26** (re-decision of D14) | GC injection | **(iv) inject just before the deposit,** through a new callback with a position-only pre-step, so that the markers are consistent with the solve from their first push (their response is in the assembled system by construction; GCV-18 qualifies the first-deposit/first-push consistency M1_inj, and the solve side only through a tagged S1, reported; eighteenth review). The legacy GC injection paths become a typed error. **Accepted 2026-11-29** (§9) | WI-7 (2c) |
| **D28** | P2-F9 policy (non-periodic multi-rank corner current) | Confirm with the nightly `const-field-bc` solar-wind case at np 1 vs np 4 (step 0), made decisive by the proposed card GCV-24: the corner Ĵ and mass blocks as the RHS and matrix assembly read them, against an independent deposit of a fixed marker population spanning rank faces, edges and vertices (fourth review; the existing halo helper sends owner-block data to ghost blocks, so Add alone does not establish a unique sum); if confirmed, fix in place for all species (Add once per physical corner, then the copies the solve reads); the `const-field-bc` solar-wind reference update after review. **Accepted 2026-11-29** (design §5.5 (4), §13) | step 0; before any multi-rank non-periodic gate |
| **D29** | Polarization charge (design O-12) | Markers carry v_pol; Gauss's law has no separate P_pol term (∇·E = 4π(ρ_i + ρ_markers)). The derivation (the actual path sum of the polarization displacement, which does not telescope in general; initialization with E⊥⁰ ≠ 0; injection offset bound) precedes G-2c and is reviewed; Phase 3a also measures the GC discrete continuity defect (fourth review). **Accepted 2026-11-29** (design §9.5) | G-2c; Phase 3a |
| **D30** | Completing the polarization model (design O-5) | Phase 4, with the implicit/variational route; GCV-10 accounts for the model terms meanwhile; Phase 2 settles only the M_v velocity (G-2b). **Accepted 2026-11-29** (design §8.1) | GCV-10 freeze |
| **D31** | Energy contract of the GC → FO hand-off (fourth review) | **(B1), the antithetic pair (φ, φ + π) of half-weight FO markers (each child's deposited weight W_base·c equals half the parent's; twenty-fifth review) with a common speed, with two amendments:** the map's velocity is v = V_gc ± v⊥c ê(φ), with V_gc the production velocity law (D33), so that the pair carries the model's current including the ∇B and curvature drifts; and the common speed follows from energy matching, ½m\|V_gc\|² + ½m v⊥c² = W_gc. Energy and momentum are then exact per pair. The pair's magnetic dipole is −μ_c b with μ_c = (W_gc − ½m\|V_gc\|²)/\|B\|, which differs from the parent μ (eleventh review). The μ error of each FO particle, the common shift μ_c − μ plus the antisymmetric ±μρ·∇\|B\|/\|B\|, is bounded in GCV-21. The moment recovered by the FO → GC map also contains a signed cross term with V_gc,⊥ − v_E, scored separately; W_gc and μ_c depend on the polarization mode (twelfth review). A feasibility check precedes the replacement: an infeasible pair, which is possible in valid GC states, refuses the switch with a typed event and the recorded deficit (thirteenth review). The switch completes the step's push as GC and is committed before the next exchange and deposit; only a monitor flag, not a hard kernel failure, can schedule it; the polarization current jump at the switch is measured in GCV-21 (fourteenth review). Rejected: (A) per-marker energy matching shifts the gyrophase-averaged velocity by −½v_E; (B2) local speeds shift it by −½v_∇B (design `phase2_checks/decisions3_handoff_check.out.txt`). Gyrophase random, from a counter-based generator keyed by (marker tag, step); hysteresis from measured switch statistics. **Accepted 2026-11-29** (third record; §5b) | Phase-5 design |
| **D32** | Admissible support of the GC inflow model | \|1 − B*∥/\|B\|\| ≤ ε_τ,max, two-sided; one named constant shared with the validity monitor (§5a), provisionally 0.1 (no published basis). Where b·∇×b ≠ 0, B*∥ vanishes at a finite v∥ and the untruncated inflow flux diverges; the excluded upstream fraction is reported per face and step. **Accepted 2026-11-29** (third record; design §9.4) | G-2c |
| **D33** | Velocity law of the GC injection | The production transport law V = v∥B*/B*∥ + E*×b/B*∥ for the crossing rate, the pre-step and the oracle; the additive drift form is not used. **Accepted 2026-11-29** (third record; design §9.5) | G-2c |
| **D34** | Velocity in the moving magnetization M_v | The guiding-centre part V_t − v_pol, so R_db,pol = 0 with the same storage. It is used in the M_v deposit, stored by both mover branches with the v_pol of the geometry each used, and set at startup from the production transport law (eleventh review). G-2b derives the sign and form and the order of R_db,gc, including the first step. **Accepted 2026-11-29** (third record; design §7.3) | G-2b |
| **D35** | Marker identity for the GCV-18/GCV-23 subset references | A dedicated immutable test tag (optional particle-data field, set at creation, carried by the exchange), with a with/without-tag bitwise check; production tracking unchanged. **Accepted 2026-11-29** (third record; design O-13). **Amended by D37:** the tag is the persistent marker identifier | GCV-18, GCV-23 coding |
| **D36** | Validation of a routable-remote injection endpoint | **Owner-side final validation:** the injecting rank routes the endpoint and forwards every geometrically routable remote attempt as pending; its own field check is a diagnostic and cannot stop the attempt (twenty-sixth review). Right after the particle exchange, before the boundary callback and the deposit, the owner repeats the field, D32 and response checks with its own fields, and its verdict is authoritative. No field exchange is added. **Accepted 2026-11-30** (fourth record; design §9.3) | G-2c, WI-7 (2c) |
| **D37** | Persistent marker identifier (amends D35) | **One 64-bit particle-data field** for the Phase-5 gyrophase key and the D35 test tag: required with the hand-off, optional otherwise, registered only in builds that need it; set once from layout-independent data, carried by exchange and restart, inherited by children through the parent's identifier and the child index; the restart reader refuses a mismatched layout, through a field-specific schema discriminator and not the record length alone (twenty-sixth review; design §9.7). **Accepted 2026-11-30** (fourth record) | WI-7 (the field), Phase 5 (the rule in detail) |
| **D38** | Preconditioner classes | Accepted 2026-11-30. Periodic first, convergence to each declared τ within its budget. Bounded target ≤ 100 operator applications per solve. Select each candidate from production matrices at G-3c. | 3c |
| **D39** | Species displaced with GC electrons | Provisionally accepted: full-orbit ions. Compare GC displacement in a controlled fixture and measure transport. Confirm at G-3a. | 3a |
| **D40** | Boundary condition for the correction potential | Provisionally accepted: pinned boundary-cell layer. Test the proposed consistent standalone gradient, first-layer response, component anchoring and unmasked physical residual. Confirm at G-3a. | 3a |
| **D41** | Reduced-c study | Accepted 2026-11-30. Defer GCV-13 B until requested by an application. | Future application |
| **D27** | GCV-10 acceptance structure | **Channel closure:** exact-channel identities, closure against the predicted remainders, and orders per remainder. The total-order criterion "≥ 1.8" is not supported a priori, because the betatron remainder is ≥ 0 every step and the polarization model has a Δt-independent defect. **Accepted 2026-11-29** (§8.2) | GCV-10 freeze |

### 1.4 Criteria for removing the D1 guard
The guard (`ECSIM::CheckGuidingCenterCouplingAllowed`) stays until **all** of the following PASS on one source revision, each with registered artifacts:
- Phase 1: K1 v2 and GCV-01 v2, which **supersede** K1 and GCV-01 on the release candidate (the v1 results stay on record as historical evidence and do not count toward release), GCV-03/05, GCV-04, plus the 24-test regression;
- Phase 2: GCV-02, GCV-10 (semi-implicit), GCV-12 (with its fixture qualification SLAB-EQ), GCV-17, GCV-19, GCV-22 (added by the user decision of 2026-11-29, edit E-9), and GCV-24 for the multi-rank bounded class below;
- Phase 3: GCV-11 v3 (certified solves), GCV-14 C (Gauss residual bounded after M and G-3a) and **GCV-06 v4** (§3e; moved from Phase 1 by the user decision of 2026-11-28).

After removal, the guard message is replaced by a run-manifest record that names:
- the GC model version;
- the validity-monitor thresholds in force (Phase 5; until then the run is labelled "no validity monitor");
- the GCV gate revision.

A user decision is required to remove it.

**Qualified configuration classes** (fourth review). A PASS qualifies only the class its runs cover. The guard-removal record names the qualified classes, and the guard keeps refusing GC + ECSIM in classes that are not qualified (proposed class-wise release; removal itself stays a user decision):

| Class | Qualified by | Depends on |
|---|---|---|
| periodic, one rank and multi-rank | GCV-01 v2, GCV-02 P, GCV-03/05, GCV-06 v4, GCV-10, GCV-12, GCV-22 | — |
| bounded, one rank, **homogeneous Dirichlet faces as exercised by GCV-19 FD/B0** (ninth review): all six faces Dirichlet; E_b = 0 at t^n, t^{n+θ} and t^{n+1} through idempotent callbacks; no B callback writes, so the boundary centres keep their initial values through the Dirichlet pass of `UpdateB`; the uniform oblique B0 of the GCV-05 C1–C3 plasmas (GC electrons, full-orbit protons) and the static nonuniform N1 field; θ ∈ {0.5, 0.9, 0.99, 1 − 1e-8, 1} for C1 and C2 | GCV-19 np 1 with S1_n ≤ 1e-10 gated in FD/B0, GCV-02 B and S np 1, GCV-04. S1_n = max_{n,c} ‖J_push,c − J_solve,c‖ over the corners of Ampère rows, divided by max_n ‖J_e,push,or,n‖ (the M1 normalization; design §3.7) | D23-c records |
| bounded, multi-rank, the same face, callback and field data | GCV-24, GCV-19 FD/B0 np 4 (S1_n gated), GCV-02 B and S np 2/4 | **D28**: the P2-F9 confirmation and fix |
| bounded with non-zero Dirichlet data (for example a constant convection field E_b = −u×B at an inflow face) | **not qualified**: FD/B0 does not exercise them (ninth review) | a GCV-19 case with such data (not yet designed) |
| bounded with Neumann faces (lagged columns, P2-F7) or driven / time-dependent callbacks (B1, B2) | **not qualified**: GCV-19 bounds only the error in *explaining* the solve/push mismatch, not the mismatch itself | D23-b, or a separately justified bound on S1 (eighth review) |
| inflow / open boundaries | not qualified in Phases 2–3 | GCV-18, D23-b (Phase 6) |
| absorbing bodies (accounting) | not qualified in Phases 2–3 | GCV-23 (Phase 6) |
| refined meshes | not qualified | C-AMR (no phase yet) |

A periodic PASS therefore cannot be read as qualification of the bounded or open-boundary paths.

**Application prerequisites, not guard items** (decision of 2026-11-29): GCV-18 (injection), GCV-23 (absorbing bodies), the P2-F9 fix (D28), the consistent boundary rows D23-b, and ECSIM on refined meshes (C-AMR). They gate the Moon and Enceladus applications (Phase 6). Until GCV-18 passes, late GC injection stops with a typed error.

---

## 2. Phase 2 — discrete consistency of the μ|B| coupling and remaining Phase-1 limitations

> **Detailed design (2026-11-29): [`PHASE2_DESIGN.md`](PHASE2_DESIGN.md).** It gives work items WI-1…WI-8 with equations, algorithms, test cards in the AGENTS.md format and replica checks (`proposal_checks/phase2_checks/`, re-run by the lead with identical outputs).
> - **The user accepted decisions D19–D27 on 2026-11-29** (§1.3), and the design's roadmap edits E-1…E-16 are applied below.
>   - E-9 (guard list) was applied on 2026-11-29 after the user's second decision record, with GCV-22 added (§1.4).
>   - D2, F20 and the P-15/F15 direction were accepted on 2026-11-29 (second record); the formal P-15 print and the P2-F9 confirming run are step 0 of Phase 2.
  - Third record (2026-11-29, after the tenth review): the plan is frozen for step 0 and WI-1; step 0 runs now and WI-1 starts on one rank in parallel; the user commits the plan revision before any WI-1 code; later review findings go to the cards' derivation gates and pre-freeze checklists; D31–D35 accepted (design §13).
  - Fourth record (2026-11-30, after the twenty-fifth review): D36, a routable-remote injection endpoint is finally validated on its owner; D37, one persistent 64-bit marker identifier serves the Phase-5 gyrophase key and the D35 test tag. Both concern WI-7 and Phase 5; step 0 and WI-1 are unchanged.
> - Where the text of §2a–§2g and the design differ in detail, **the design governs**.
> - Phase-2 order (WI): WI-1 2d E^n snapshot → WI-2 2e units → WI-3 2a S₂ pair (∥ WI-8) → WI-4 2f caching → WI-6a GCV-10/12 → WI-5 2b ∂_t b → WI-6b → WI-7 2c injection. Details are in the design §2.

### 2a. Adjoint magnetization / ∇|B| pair (D7 → D19; closes F11 and the option-E limitation)

**Decision D19 (accepted by the user 2026-11-29): the S₂ pair.** Design: `PHASE2_DESIGN.md` §5.
- **Stencil.** One shared 27-centre stencil builder serves the GC B interpolant, its exact gradient and the centre-M deposit, so the transpose property holds by construction.
- **M deposit pass.** A separate centre-M deposit pass in the tail of `UpdateJMassMatrix` (modelled on `ComputeNetCharge`), followed by a reverse and a forward halo, **1 centre layer**. Option E is compiled out of the GC path.
- **J_M into `CornerJ`, once per physical corner** (second review of the design, 2026-11-29). Adjacent blocks on one rank share corner-node objects (`meshAMRgeneric.h`, `SetCornerNode` from the neighbours' pointers). A per-block loop "CornerJ += c C₂M" would therefore add J_M two, four or eight times at shared corners, even on one rank. Design: each real centre scatters its C₂ contribution to its cell's 8 corners **before** the existing corner J reduction, exactly like the particle deposit; the reduction then treats J_M like Ĵ. Fallback: an add at owned corners plus a replica sync. GCV-02 case S checks the stored `CornerJ` at shared corners of multiplicity 2, 4 and 8 (design §5.5 (4), §5.8.1).
- **Prerequisite across ranks (P2-F9, third review; pre-existing, all species).** In the default non-periodic branch `UpdateJMassMatrix` calls only `SyncMassMatrix`, which adds the 243 mass-matrix doubles; the 3 current doubles are not exchanged, and `SyncJ` (`ecsim/halo_sync.cpp`) has no caller. A confirming run (np 1 against np 2, full orbit) and then a fix (an Add once per physical corner, then the copies the RHS reads) precede every multi-rank non-periodic gate. At physical faces the real-centre scatter is a declared face operator: ½ of the full curl for a tangential derivative. Face rows are constraint rows, so this value does not enter the solve.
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
(I4) with ΔB_c = −cΔt (C₁E^{n+θ})_c:  Δt V Σ_n J_M,μ,n·E_n^{n+θ} = Σ_p μ_p w_p b_p·ΔB_h(X_p)   (J_M,μ: the current of −μb alone; with M_v its work is in R_db, design §8.1)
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
- **Status.** A2's discrete energy defect has two parts with different orders (design §7.2–7.3; ninth review). **R_db,gc** is expected O(Δt²) per step, i.e. O(Δt) per unit time, under the G-2b hypotheses, derived per GCV-10 fixture and not assumed. **D34** (accepted 2026-11-29) takes M_v from the GC part, so **R_db,pol** = 0. With the full lagged velocity it would be O(Δt) per step, a rate that persists per unit time and does not converge with Δt. The closure sums R_db once. The option is enabled only after the derivation gate G-2b (reviewed by the user), GCV-17 and the GCV-10 W-db case PASS.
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
  (∂_t b)_p = (I − b^n b^{n,T})[b^n(X_p) − b^{n−1}(X_p)]/Δt
  ```

  with the same S₂ gather on both buffers. The tangent projection removes the chord's spurious parallel component. The opt-in layout stores three components of this frozen rate, three of the committed GC velocity used by D34, and validity flags.
- The kernel takes (∂_t b)_p as an input through E* (new optional argument).
- The deposit and the push use the stored value, so J_solve = J_push stays exact.
- Accuracy: the term is evaluated at time level n−½ instead of n+½, an O(Δt) lag in an O(ε) term. Second-order variants (Adams–Bashforth with two stored values) are possible; the GCV-17 order measurement decides.
- The exact work identity for the GC velocity excluding polarization is `q E·V_gc = ΔK∥/Δt + μ V_gc·∇|B| + m v∥^n (∂_t b)_p·V_gc`. The lagged moving moment uses the previously committed transport velocity with its polarization part removed, and the coupled ledger measures the difference between these two terms. See [the G-2b derivation](PHASE2_DERIVATIONS.md#g-2b-moving-magnetization-and-the-lag).
- Liouville: the Jacobian identity ∂_a(B*∥ ż^a) = −∂_t B*∥ (Brizard & Tronci 2016) is a continuum identity. It needs ∇·B = 0 for the field the GC sees and a consistent ∂_t b. Discretely there are two defects (fifth review; design §5.3, §7.3):
  - spatial: the S₂-gathered B_h is not divergence-free at the marker even when the grid divergence vanishes (exact counterexample ¾; O(h²) for smooth fields), leaving v∥∇·B_h in static fields;
  - at folded faces the divergence is O(1) in a layer about one cell wide and does not decrease under refinement (sixth review);
  - polarization: the identity holds for the **unpolarized** GC equations with compatible E and B; the Phase-1 linear polarization drift compresses phase space by itself (E = a(t)x x̂, uniform B: ∇·(B*∥v_pol) = m ȧ/(qB0)), a model property corrected only by D30 (sixth review);
  - temporal: the lag breaks the identity at O(Δt).

  All are declared limitations. GCV-02 measures the spatial defect under refinement before any statement about the lag.

**Route B, implicit (not recommended now).**
- b^{n+1} depends on E^{n+θ} through B^{n+1} = B^n − cΔt C₁E^{n+θ}. A time-centred ∂_t b is therefore linear in E^{n+θ} through C₁, evaluated at the 8 centres around X.
- The marker response then couples to the corners of those centres: a stencil of 64 corners instead of 8. The ECSIM mass-matrix pattern grows from 27 to 125 neighbours, which is a structural change to the matrix storage and the solver.
- Reconsider only in Phase 4 (nonlinear iteration), where ∂_t b at n+½ is available from the previous outer iterate at no structural cost.

### 2c. GC injection and partial steps (D14 → D26)

**Decision D26 (accepted 2026-11-29): option (iv), inject just before the deposit.** Design: `PHASE2_DESIGN.md` §9.
- **Call order (P2-F6).** Injection runs **before** the field solve of the step (`pic.cpp` `ParticleInjectionBC`, l.177, against the ECSIM `TimeStep` later in `PIC::TimeStep`). A partial push at injection time, option (ii) below, would therefore read E^{n−1+θ} and B^{n−1}.
- **Design.** A new injection callback after the push and before the production particle exchange places GC markers with a position-only pre-step. Each marker is attached to the block that contains its pre-step end point, local or ghost, so the exchange routes it to its owner before `UpdateJMassMatrix`. Pre-step exits are handled, and GCV-18 adds an np-4 rank-face crossing (sixth review; design §9.3). They are deposited in that deposit, so the solve assembles their response from their first push. GCV-18 qualifies the first-deposit/first-push consistency at the push's fields (M1_inj); the solve side would need a tagged S1 on the Ampère rows, which GCV-18 reports and does not gate (eighteenth review). Polarization is kept.
- GCV-18 uses the full D33 face velocity on coupled steps. At the exact FD/B0 inlet the D25 fold samples only the fixed first centre layer. The uniform initial field therefore gives parallel streaming there. Interior evolution can change endpoint acceptance. A uniform-field control checks the absolute flux at normal, oblique and tangent incidence. Pending remote attempts activate physical tracking on owner acceptance. The inlet pre-step and surface accounting share the contact control in design §10.1.
- **Legacy paths.** Late GC injection outside the new callback (after the run's first deposit or first GC push) becomes a typed error. ADD2LIST seeding before the first deposit stays allowed, because the existing GC drivers initialize that way (third review).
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
- **Flux weighting:** GC markers cross the face with the GC transport velocity, not with the particle velocity. The pre-step, the crossing rate and the oracle use one declared characteristic (ninth review; design §9.3–9.5, `phase2_checks/review9_bstar_kernel.out.txt`). It is the production law (D33) V = v∥B*/B*∥ + E*×b/B*∥ = v∥b + (v_E + v_∇B + v_c)/(1 + ε∥τ), with ε∥τ = (m v∥/(q\|B\|)) b·∇×b. The additive v∥ b + v_E + drifts is a different law wherever b·∇×b ≠ 0, even with straight field lines. The injected GC flux is the positive incoming flux Γ_in = ∫ max(−n̂·V, 0) f dv∥ dμ for the outward normal n̂ (tenth review; the earlier ∫ n̂·V f was signed), with f declared per dv∥ dμ on the **admissible support** \|1 − B*∥/\|B\|\| ≤ ε_τ,max (D32: two-sided, one constant shared with the validity monitor of §5a, provisionally 0.1). Where b·∇×b ≠ 0, B*∥ vanishes at a finite v∥ (Burby & Ellison 2017, arXiv:1709.02867), and the untruncated flux integral of a Maxwellian diverges; the excluded upstream number is reported separately (design §9.4). A scalar density with respect to the Hamiltonian GC measure carries the Jacobian ∝ B*∥ (Brizard & Tronci 2016, eqs. (8), (13)); along a characteristic the coordinate density changes by the ratio of B*∥ (eqs. (1), (12)). The particle flux differs from it by the magnetization flux n̂·∇×M/q. Since the normal ∇B drift depends on μ (and the curvature drift on v∥²), the flux weight is **joint** in (v∥, μ): v∥ and μ cannot be drawn independently where n̂·(∇\|B\|×b) ≠ 0 (design §9.4, second review).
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
- **Neumann rows (P2-F7, pre-existing, all species).** `get_stencil.cpp` compacts the boundary-corner columns out of the interior rows (~l.1249), while the RHS samples M·E^n at all 27 neighbours (~l.789–843). Interior rows next to a Neumann face therefore use E^n_b where E^{n+θ}_b is meant. GCV-19 reports this as S1 (formerly R1), without gating it.
- **D23 (accepted):**
  - (c) a read-only record of what the field-BC callbacks change: the records (`BoundaryCallbackReport`, full records on request) are built in **WI-1**, because GCV-19 S1 needs them; WI-8 adds only the printed summary (design §3.3, §10.3);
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
| F15 | One function `ECSIM::Units::ParticleChargeMass(spec, q_code, m_code, q_G, m_G)` used by both `ProcessCell` variants, the movers, the `qom`/`q_I` tables, `UpdateJMassMatrixGPU` and the divE correction. NORM: si2no; SI: raw and `·charge_conv`/`mass_conv`. μ conversion likewise. **Bitwise pre-check P-15 first** (design §4.1): `si2no_q` matches `q·charge_conv` only to the 1e-12 tolerance of `units.cpp`. If a nightly path changes bitwise, a reviewed reference update is a user decision: **accepted 2026-11-29**, unify on `si2no_q` (the indicative probe shows one-ulp charge differences, masses equal; the formal print is step 0) | GCV-13 part A with a non-default (l_SI, m_SI) pair and **u_SI = c_SI in every NORM run**. With `LightSpeed` = 1, u_SI is the physical c of the run; the const-field-bc preset (u_SI = 5e4 m/s) and the default (1e6 m/s) would simulate different c (design §4.8). Also the `CORE-UNITS-001` extension |
| D2 | **Decided 2026-11-29: SI of record** for GC application runs; NORM supported; a named c_sim decoupled from u_SI only for a reduced-c sensitivity study | GCV-13 |
| F19 | **Superseded by F24 and fixed in Phase 1c** (all deposit paths; the user approved the change of the printed energy lines on 2026-11-29). Closed after the 1c gate | GCV-05 A7; 1c regression |
| F20 | Truncated ε0, μ0 in SI c (4.4e-10). Either keep and document, or switch to CODATA and recompute the SI oracle constants (GCV-03a uses the code's constants by design). **Decided 2026-11-29: exact c (2.99792458e10 cm/s), independently of D2.** It changes SI outputs at 4.4e-10. **In the same work item (WI-2)** the SI oracles get an independently declared c, checked against the executable by exact equality: GCV-01's integrity item A0, and GCV-03a and GCV-05, which reconstruct c from hard-coded ε₀, μ₀. GCV-01 keeps its option-E oracle until WI-3, and all tolerances are unchanged (fifth review; design §4.3, §5.8.2) | GCV-03a SI |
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
| GCV-02 | Discrete identities I1–I4 of the S₂ pair in production operators | algebra; a-priori forward-error bounds γ_n | random E, B, M on uniform meshes; I1–I4 residuals; div_h J_M; the M and B halos; np 1 against np 4 | ρ_I1, ρ_I3, ρ_I4 ≤ 1e-10; ρ_I2, ρ_M, ρ_B, np-1-vs-4 ≤ 1e-12; ρ_store ≤ 1e-12 on the stored `CornerJ` (case S: interior corners against the full curl, face corners against the declared face operator; np 2 after P2-F9) (design §5.8.1). The earlier "≤ 10 × round-off floor of a null run" is removed: a null run gives exactly 0. Identities per case (eighth review): I1, I3, I4, I2 on the periodic case P; the bounded cases B and S check the fold, the deposit and halo, and the corner storage, but not I4 (the `UpdateB` boundary overwrite); exact zeros are tested absolutely. **AMR case: SKIPPED** (capability unavailable, F27) | 2a, WI-1, WI-2, D19, D25 |
| GCV-10 (D27) | Energy budget of the semi-implicit scheme as a **channel closure** | invariant W = field + ions + ½mv∥² + μ\|B(X)\| + ½m\|v_E\|² (pol). The G channel uses the GC-only velocity V̄ − v_pol in both terms. Remainders: S_bet (betatron, ≥ 0 every step), S_tr (transport), S_pol (against D_pol plus the spatial transport of ½m\|v_E\|²), the model term R_polmu = μ v_pol·∇\|B\|Δt, and R_db = K_E(field gain − particle loss) | single-marker mirror-axis fixtures M-lin, M-bot (closed-form orders); cases U (thermal box), W (wave), G (GCV-12 slab), W-db (∂_t b ON, after WI-5); Δt₀/2^k | ρ_ch, ρ_cl ≤ 1e-10 per step; s_bet ≥ −1e-14; production cross-check ≤ 1e-10. Each order item uses (predicted order − 0.1), with the prediction derived for that fixture and functional before the freeze. S_tr is first order for the staggered functional (exact on the mirror axis), so the earlier "S_disp ≥ 1.8" is withdrawn (design §8.1–8.2, second review). Third review: the F channel includes the work of the linear-solve residual (recorded, or bounded ≤ 1e-11 W^0); an integrity item checks that the assembled curl–curl equals the composition of the production curls; for W-db, R_db is summed once and split into R_db,gc and the polarization diagnostic R_db,pol (D34: M_v from the GC part, so R_db,pol = 0); the residual work W_r stands on the right-hand side of the field identity and in the closure (fourth review); case G is held to round-off only on a demonstrated discrete equilibrium. Replaces "total order ≥ 1.8", which is not supported a priori | GCV-02, GCV-04 |
| GCV-12 | Diamagnetic slab equilibrium | analytic J⊥ = b×∇p⊥/B and B²/2μ0 + p⊥ = const; independent numerical reference: full-orbit-electron ECSIM at Ω_eΔt ≲ 0.2 | 1-D slab, GC electrons with a p⊥ gradient, full-orbit ions | J⊥ and B profile within 2% of analytic; GC vs full-orbit within combined statistical error (≥ 8 seeds). It starts from the fixture qualification SLAB-EQ (design §8.4, fourth review): a discrete equilibrium on the 64×4×4 mesh (nonlinear Ampère balance with the deposited current, declared mean flux, periodic compatibility, survival under marker motion), which GCV-10 case G also uses. The full-orbit electrons are loaded from the GC distribution (guiding centre + gyrophase), with the initial current and pressure checked and the transient bounded separately (design §8.3) | GCV-01, GCV-10 |
| GCV-17 | ∂b/∂t term (D22, A2) | Closed-form continuous GC trajectory in the rotating frame with linear polarization, checked against an independent discrete replay | Prescribed planar Faraday-consistent quarter turn over T = π/(2ω), N ∈ {128, 256, 512, 1024}, SI and NORM, S₂, θ=½. Supply the exact interval-averaged electric field to UpdateB and the mover and prescribe E^n separately. Validate the tangent rate, committed velocity, and split magnetization work | e_db ≤ 2ωΔt at every LAGGED level with observed order ≥ 0.9. OFF control e_db ≥ 0.5. e_v ≤ 1e-10 under the fixed input and round-off checks. See the approved fixture and retained oblique failure in design §7.5 | G-2b, 2b, GCV-04 |
| GCV-18 (new) | Injection moments, flux and first-step consistency (D26) | moments and GC flux Γ_gc of the **jointly** flux-weighted (v∥, μ) distribution, by independent 2-D quadrature: the normal ∇B drift depends on μ | open box with an inflow face, including a case with n̂·(∇\|B\|×b) ≠ 0 that distinguishes joint from independent draws; injection after the push and before the particle exchange (so in the very next deposit), with a deterministic np-4 routing case: prescribed injection events whose end points are local, routable remote, a true domain exit, or outside the exchange layer (the last a negative control), each tag exactly once in the destination's deposit; slab profiles against a finite-time characteristic reference, not steady state after one crossing time; M1_inj on velocity current against a production-side subset reference with an immutable test tag, since tracker IDs are (0,0) until tracking starts (sixth and seventh reviews). Ninth review: one declared GC characteristic (the production B*∥ law) for the crossing rate, the pre-step and the oracle; the declared measure of the upstream distribution; transverse exits in the resident reference; zero deposits for immediate exits. Tenth review and third record: the admissible support \|1 − B*∥/\|B\|\| ≤ ε_τ,max (D32) with the excluded upstream number reported; the production velocity law (D33); the immutable test tag (D35); the measure factor B*∥(X)/B*∥(X_e) in the resident reference; the inlet rate integrated over the face area. Eleventh review: a deterministic oracle case (a″) with E_z ≠ 0, where B*∥ changes along the characteristic, because the factor is 1 in (a) and (a′). Twelfth review: (a″) tests the resident multiplier 1/J_flow against the flow determinant, with omission and inversion controls; the Bernstein bounds use the raw jump bound and λE[Y²] for compound Poisson and the centred summand bound for fixed or floor-plus-Bernoulli counts; the exit counts follow the inlet law by thinning (Binomial(k, p) + Bernoulli(rp), or Poisson(N̄p)); thirteenth review: slab averages over the slab volume, with the inlet rate applied once; fourteenth review: if validity is required at the first deposit, an endpoint check of the pre-step with the deposit's gather, with rejected endpoints recorded separately and the count law thinned accordingly; fifteenth review: a deterministic endpoint-rejection fixture (d) in a prescribed nonuniform field (b·∇×b = 0 at the inlet, growing inward), both margins verified with the production gather, and the oracle applying the accept/reject rule per event in its fluxes and moments, because rejection depends on the velocity; sixteenth review: four mutually exclusive outcomes per inlet attempt (body contact, immediate exit, endpoint exclusion, accepted) with multinomial counts, the inlet crossing flux reported separately from the deposited flux, and the no-solve drivers calling the production injection entry point and `UpdateJMassMatrix`; seventeenth review: the exact pooled count laws and the three statistical classes apply to the prescribed-field cases only, while (b) has a fixed attempted rate for the stated face data and potentially time-dependent endpoint acceptance. Case (b) is gated by M1_inj and event-level count closure, with a conditional count diagnostic reported; (b) is a wiring case under B0, where E = 0 at the inlet face, so its crossing flux is the inward part of v∥b; the MPI layout per subcase, with the particle exchange between the injection and the deposit in the direct drivers; eighteenth review: the inlet sign written as V_x = v∥b_x > 0 and V_n = −V_x < 0 for the outward normal, with a deterministic inward/outward check; (b) must exercise the full injection path, with an accepted tag that reaches its first deposit and next push with a nonzero reference current in every layout and unit system, and a callback-disabled control that fails it; (c) checks the endpoint torsion margin and the intended destination of each event at its actual injection step; M1_inj qualifies first-deposit/first-push consistency at the push's fields, and a claim about the solve would need a tagged S1 (reported); nineteenth review: (c) decides geometry and routing before the endpoint gather (the inlet-face gather comes first; twentieth review), with the torsion margin only for local and routable end points, zero deposits for the exit event and the specific routing error for the negative control; the sampled run in the (d) field is reported, not gated, because the class-C ensembles cover only (a) and (a′); the tagged S1 compares velocity currents on both sides; twentieth review: the ECSIM routing contract (allocated on the injecting rank, in `DomainBoundaryLayerNodesList[r]`, permitted by `ParallelSendRecvMap`; the sparse hint is disabled for ECSIM), and a two-event test of the oracle's moment accumulation in (d) (v∥/v_t = 1 accepted, 3 rejected: mean 1, not the uniformly thinned 2, the same targets in NORM and SI); twenty-first review: the (a′) references use the field folded by D25 at the transverse walls (∂_yB_h,z = g s/h in the first cell), reconstructed independently by the oracle, with a deterministic check in the wall strips and the interior; twenty-second review: that check compares the value and the derivative at both walls (the value offset is +gh(1 − s/h)²/2 at the lower wall and −gh(1 − s/h)²/2 at the upper); the D32 window and the excluded fraction of the fixture come from the maximum of \|b_h·∇×b_h\|/\|B_h\| over the folded inlet (no finite pole at the wall; for example 3.85v_t at h = ρ_t), and the earlier 35.4v_t pole and 3.54v_t cut are an analytic example; twenty-third review: after routing and before attaching, a first-deposit validity check (finite endpoint fields, the response in the deposit's mode), with invalid field data a typed error distinct from the D32 exclusion, and an invalid-field case (e); the (a′) drift criterion applied at declared interior points with a margin, with L, the folded window and the excluded fraction recomputed together (the example L met it only at the unfolded wall); the drift-law correction is odd in v∥ only to leading order; twenty-fourth review: the endpoint checks run as route → field and geometry validation (typed invalid-field error, which takes precedence) → D32 on the finite ratio → deposit-mode response with the kernel status preserved; case (e) goes through the production callback with its bad corner outside the face point's cell, since a NaN on a zero-weight corner already breaks the face gather; the D32 quantity is maximized over the whole folded face (at h = 4ρ_t its maximum is inside the wall strip); twenty-fifth review: a routable-remote endpoint is validated with the owner's fields (owner-side final validation, D36), and the cross-rank event compares the gathered E, the deposit-mode response and the torsion ratio, since the ratio alone cannot see a stale E; the precedence event is a matched pair at one end point (finite E: one D32 exclusion; NaN corner: the typed error, zero exclusions); twenty-sixth review: every routable remote attempt is forwarded and the owner alone decides, with four np-4 controls for disagreements in both directions (which rank decided, how often the attempt was counted, whether it reached the deposit; design §9.6.1); the absolute inlet rate is checked against a closed form in a uniform field, with the meaning of n_u a G-2c proposal; the weight of each accepted marker is checked at its owner's first deposit (base weight times correction), and the crossing energy is kept apart from the first-deposit energy; twenty-seventh review: the coupled case (b) uses the full D33 face velocity at every step, with the folded face and fixed Dirichlet layer yielding pure streaming for its uniform initial B. A separate prescribed magnetic-gradient control gives V_x = 0.08 at v∥ = 0; the absolute rate carries \|n̂·b\| and is checked at normal, 60° and tangent incidence; a pending candidate starts no trajectory until its owner accepts it; an arrival exactly on a step boundary belongs to the later step (τ = Δt); the expected PASS refers to the one M1_inj limit of the acceptance column, with the scorer checked at that limit and at the next double above it; N_s ≥ 8 seeds | one frozen statistical rule (eighth review; calibrated by the ninth and tenth): a family-wise α = 10⁻³ split by Bonferroni over three classes, each held within its own allocation (eleventh review): additive observables (bin counts and sums) with Bernstein tail bounds from the oracle's exact variances, counts with the exact tails of the declared count law (prescribed-field cases; seventeenth review), and the remaining observables (sparse bins, conditional moments, ratios) with a cutoff calibrated at α_C/2 and confirmed against α_C by an exact binomial 95 % upper limit on reference ensembles (about 5×10⁴ at α_C = 10⁻³), so the combined α holds at that confidence (thirteenth review); the covariance-based correction is withdrawn; N_s from a planner power calculation against the named defects, applied to the injection moments and count against the crossing distribution f_flux, and the slab moments and flux against a residence-time (or characteristic) reference (third review: crossing mean 1.2533σ, resident mean 0.7979σ for a half-Maxwellian); one declared window for the sampler and Γ_gc, tail ≤ σ/10; first-step deposit/push consistency M1_inj ≤ 1e-10; no run stop; late GC injection stops with the typed error, initialization before the first deposit runs (design §9.6) | G-2c, 2c, GCV-19 |
| GCV-19 (new) | Deposit/push consistency at non-periodic boundaries and θ near 1 | (i) snapshot consistency: J_push = Ĵ + E_conv M E^{n+θ,push} with an independent evaluator (the WI-1 gate); (ii) solve consistency: J_push against the current the solve assembled, with E^{n+θ,solve}, E^n_rhs and the deposit's B^n from production-side records (D23-c). Both sides include ions | GCV-05-type uniform oscillation with Dirichlet and Neumann faces; θ ∈ {0.5, 0.9, 0.99, 1 − 1e-8, 1}; idempotent, driven-E (B1) and driven-B (B2) callbacks; θ > 1 negative control | M1–M3 ≤ 1e-10 and M4 exact at every corner including faces (B2: M1 reported, M2–M4 gated; seventh review); the mass-matrix columns and RHS support of every tested Ampère row recorded, with the stored magnetization current J_M reconstructed independently on the push side. S1 (solve/push difference from `setE_half_BC`, Neumann columns and B^n changed after the deposit; GC and ion responses) is evaluated on Ampère rows only and reported under D23 (gated as S1_n ≤ 1e-10 in FD/B0, normalized as M1; eighth and ninth reviews), and its prediction must close to 1e-10. B2 changes B^n by the row-4 call only and asserts a nonzero change on marker and ion stencils. The records are built in WI-1. Negative controls at θ = nextafter(1,2) and nextafter(½,0) (third review). C4-type cases are excluded a priori (not decidable) (design §3.7) | 2d, K1 v2, Phase 1c |
| K1 v2 (D21) | Kernel contract after D15 | as K1 | as K1, with θ = 1 and polarization ON accepted. θ ∈ {¼, nextafter(1,2), 2} return Success only as kernel-algebra cases (the algebraic domain is θ > 0); the supported range ½ ≤ θ ≤ 1 is enforced by a GC-build production guard, checked in GCV-19 | as K1 | WI-1 |
| GCV-22 (new label) | Determinism of the GC path | bitwise; reordering bounds for the deposit; for the solved field κ₂(A)(ρ_A + ρ_B) from the recorded true residuals plus the deposit perturbation, and a cross residual (ninth review) | thread and rank layouts with the deterministic exchange order; solver Tol from the GCV-05 v3 rule | (a) bitwise; (b1) deposit ≤ 1e-12 at step 1 where the bound derived from the actual assembly allows it (summand counts, cancellation, shared-corner and cross-rank additions; tenth review: the earlier 1e-13 support was arithmetically impossible with n = 4e4); (b2) solved field and (b3) push at thresholds ≥ 10× their bounds, fixed before the freeze. The solve term alone is 2.0e-13 for C2 SI, so 1e-12 is not decidable for the solved field (design §6.3) | WI-4 |
| GCV-23 (new label) | Absorbing-body accounting | independent chord geometry applied to the attempted segments and stages recorded by the contact hook (predictor, then transport); exact sums for the records | sphere fixture with a lattice that avoids grazing contacts and gives ≥ 20 absorptions per stage | exact set, step and stage equality; records ≤ 1e-11 relative; M1 ≤ 1e-10; charge budget exact (design §10.2) | Phase 1c, GCV-19 |

---

## 3. Phase 3 — field-solve robustness and charge

Formal entry requires same-source Phase-2 qualification and user go-ahead. The analytical derivations, oracle development and matrix-evaluation harness may proceed as development work under the detailed design. [Entry conditions and dependencies](PHASE3_DESIGN.md#22-what-may-start-before-phase-2-closes)

### 3a. Gauss's law with GC and polarization charge (F8)

Measure the discrete Gauss defect before enabling the standalone particle-position correction. D29 uses the actual full-orbit ion positions and guiding-centre electron positions, including their polarization displacements. Deposit each represented charge once. The Phase-2 path-sum, reservoir and initial-load derivations specify the charge at births and along partial trajectories. [Phase-2 derivations](PHASE2_DERIVATIONS.md#g-2c-discrete-polarization-displacement-and-inlet-limits)

**GCV-14 M.** Use Gaussian units internally (electric field in statV/cm, lengths in cm and charge in statC/cm³). At fixed Eⁿ⁺¹, use old and new charges from the two bracketing half steps. Record Rγ = div_h E − 4π[(1−γ)ρ_old + γρ_new] and R½ = Rγ + 4π(γ−½)(ρ_new−ρ_old). The legacy Poisson RHS is Rγ/γ with γ = 0.51. Keep raw boundary-layer records before the legacy zeroing. With corrCoeff = 0, keep three consecutive half-step charges and pair the two-push centred difference with the current assembled in the intervening solve. Close the change of R½ against the sum of those defects, the signed −div_h(b−A x̂)/θ, and the signed divergence of the rounded field-update defect. In Gaussian units the latter uses E_conv(E_storeⁿ⁺¹−E_storeⁿ)−x̂/θ, with the original solver unknown x̂. Average the two pushes’ event and relocation records consistently, and separately account for constrained field rows and callbacks at bounded faces. The one-push quantity diagnoses transport. [Measurement contract](PHASE3_DESIGN.md#44-p3-wi-2-the-measurement-stage-no-particle-is-moved)

**G-3a and GCV-14 C.** Until qualification, guard the production GC correction and exercise experimental variants only in declared test configurations. Derive the actual charge-deposit response to the potential and verify its reduction of both residuals. Check periodic net charge against the event ledger before projecting the compatible RHS, then fix the potential gauge. Use the current correcting-species charge, gather it to the marker with the deposit weights, and test the density limiter, clipping, routing and particle preservation. At G-3a calibrate axial, oblique and boundary-layer gains using the measured markerwise strengths, their spatial distribution, mode leakage and forced pre/post residuals. Freeze the gain and residual envelopes before scoring independent loadings against the physical ceilings. The (π,π,π) steady multipliers assume coherent forcing and constant strength. Test the finite-duration response on noisy loadings. Under the standalone D40(a) candidate keep the solved Dirichlet values when taking the gradient, test first-layer response and component anchoring, and compare with the legacy mixed fill. Compare provisional ion-only correction (D39) with the GC alternative and with the ion-density evolution in a paired uncorrected run. Preserve both physical residuals and separate ion transport/heating from the instantaneous correction energy W_GL recorded in GCV-10. Confirm D39/D40 from measurements at G-3a. [Correction contract](PHASE3_DESIGN.md#45-p3-wi-3-the-correction)

### 3b. Convergence control (F9, GCV-11)

Phase 1b supplies the recomputed residual, iterative refinement, residual policy and solver report (GCV-11 v2). Phase 3 uses compensated Dot2 for the first certification pass on the original assembled system. Use the solver unknown returned after undoing right preconditioning and enclose row evaluation, global norms and reduction error. Accept an upper endpoint ≤ the declared τ, apply the non-convergence policy for a lower endpoint > τ, and refine an overlapping interval or report it uncertified. Handle zero RHS explicitly. Add the production record and the compatible gauge-fixed Poisson check. Keep scan counts separate from GCV-25’s class-specific performance gate. A forward-error claim additionally needs an inverse bound. [Solver contract](PHASE3_DESIGN.md#32-certifying-the-residual-of-the-original-assembled-system)

### 3c. Preconditioning at true c (D9)

**Lumped-mass replica sizing** (A.3, uniform plasma Fourier symbols, true c, θ = ½, nominal regimes):

| Regime | n/n0 = 1: κ(L) | spread(P0⁻¹L) | n/n0 = 10⁻³: κ(L) | n/n0 = 0 (vacuum): κ(L) |
|---|---|---|---|---|
| Moon solar wind | 2.9 | 1.9 | 1.9e3 | 4.2e4 |
| Moon plasma sheet | 2.4 | 1.9 | 4.9e2 | 1.0e3 |
| Enceladus | 3.5e3 | 77 | 2.4e5 | 2.6e5 |

- P0 is the local 3×3 mass block I + 4πθΔt M_loc.
- Including the curl-curl stencil diagonal (P1) did **not** help in any case; at Enceladus density it was worse (spread 2.2e3).

**Interpretation:**
- In this lumped model the two dense Moon matrices are well conditioned. With the consistent mass symbol on the uniform Moon solar-wind replica, P0 needs 111 applications for the expected uniform-offset loading and exhausts 2000 for a cell-centre quiet lattice. Use the actual species, positions and off-diagonal response to size the periodic GCV-06 solve.
- In near-vacuum, the lunar wake core, L → I + (θcΔt)²∇×∇× with κ ≈ 1 + 4(θcΔt/h)². No point-block preconditioner helps.

**Measured in Phase 1b (2026-11-28).** P0 is implemented as `BlockJacobiMass`.
- It was adequate for GCV-05 v3 (uniform dense GC plasma).
- On the GCV-06 quiet-start whistler fixture it was **worse** than no preconditioner (v3b): the mass symbol nearly vanishes at the x/y Nyquist modes of the 1-ppc lattice.
- At |Ω_e|Δt = 10 the GC r10 k0.1 w10 and r10 k0.3 w10 runs converged unpreconditioned. In the full v3 gate-relevant set, 16 of 46 runs exhausted the budget of four calls of 1000 iterations.

**G-3c and GCV-25.** Freeze representative production matrices and RHS, compare candidates per class and present the choice at G-3c before production implementation. For the compact uniform periodic vacuum operator the real-space numerator is r − a² grad(div r) with dimensionless derivatives. Test longitudinal, transverse, constant and Nyquist modes against the assembled rows. The gradient vanishes at 46 Nyquist wave vectors plus the constant on 16³. Evaluate C3 first for periodic GCV-06, using its actual quiet-start symbol and C1 as a baseline. Verify the sub-lattice translation symmetry for the Fourier reference inverse and the compatibility of any auxiliary space for bounded rows. Ordinary right-preconditioned GMRES requires a fixed linear map. Record setup, memory, communication, applications and certified original-system residuals. Periodic GCV-25 must meet every whistler case’s τ and budget. The separate D38 bounded target is ≤ 100 operator applications per solve. The matrices, replica comparisons and reference rules are in the design. [Preconditioner qualification](PHASE3_DESIGN.md#55-route-decision-d38-accepted-2026-11-30)

### 3e. GCV-06 v4: F5 redesign and whistler re-run (moved from Phase 1, user decision 2026-11-28)

**Why Phase 3.**
1. **Solver.** 16 of the 46 v3 runs are not decidable without a preconditioner that works at |Ω_e|Δt ≥ 10 (§3c). GCV-06 has to be re-run after §3c in any case.
2. **Discrete operator.** The F5 floor is a property of the discrete operator on a given source: round-off in push, deposit and interpolation (proposal §16.3). Phase 2 changes that operator:
   - 2a replaces the magnetization deposit and the ∇|B| pair (D19: the 27-centre S₂ interpolant with a new summation order, a new M deposit pass and halo);
   - 2b adds ∂b/∂t (and M_v, D22);
   - 2d changes the E^n bits used by the polarization term (the WI-1 snapshot);
   - 2f changes the summation order (WI-4 caching).

   The preconditioner then changes how solver error enters. An F5 design calibrated before those changes would not apply to the source it gates.
3. **Freeze order.** Before calibration, freeze the calibration cases, evidence rules, thresholds and amplitude-selection algorithm. Before acceptance, freeze the derived window, exact amplitudes, source hashes, decisions on exclusions and disjoint membership. Retain the v3 results.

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
2. **A-priori F5 bound.** Propagate deterministic per-channel errors to every measured step through the full coupled dynamics. Certify a positive denominator per quantity. Independent-rounding Monte Carlo and calibration fits diagnose scaling. [Whistler error model](GCV06_V4_PLAN.md#61-formulation)
3. **Calibration set** (declared; gated Phase-3 source; no acceptance criterion evaluated): 114 runs at ε ∈ {1e-6, 1e-5, 1e-4} (E-only also 1e-3), NORM and SI.
   - Zero-amplitude runs are a **structural check only**: at ε = 0 the fixture is exactly static, so its non-uniformity must be exactly 0. The floor appears only for ε > 0. This corrects the "null run gives the amplitude-independent floor" wording of the first version of this section.
   - Compare calibration to the certified envelope and preserve violations. A percentile or empirical inflation factor alone cannot qualify a case.
   - Plan §7.
4. **Amplitude window per case**, under the existing support rule (bound ≤ threshold/10):
   - Intersect the allowed amplitudes of all applicable F1/F3/F4/S2 and per-quantity F5 bounds, across the required layouts. Retain both interval edges, the 1.2 width ratio and the calibration separation. Verify the final represented amplitude against every inequality after any off-grid shift.
   - Declare unsupported cases before acceptance. Run them as information. Exclusion requires user approval.
5. **D18(a), accepted 2026-11-30.** Use the original per-quantity F5 threshold and support factor ten.

6. **v4 definition and campaign** (plan §11–12):
   - the Phase-3 preconditioner;
   - the τ rule recomputed;
   - non-convergence is ERROR **inside** the gate (the v3 exclusion was Phase-1 only);
   - minimum coverage: every acceptance case in NORM and SI, plus both FO controls and the np-4 repeats.

   Keep the v3 results unchanged. Everything else (thresholds, criteria, case grid, step counts, oracles) is unchanged.

**Gate.** GCV-06 v4 PASS: every gated criterion of v3 §8/§14 (F1–F7, B1, L1, S-type), with thresholds unchanged, on every decidable acceptance case.

**Predecessors:**
- GCV-05 (re-run on the Phase-3 source, with the gate scope declared for that campaign);
- GCV-11 v3;
- GCV-25 for the periodic class;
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
| GCV-07 | Lower-hybrid branch across B | Coupled discrete electromagnetic symbol, cold Maxwell root and electrostatic limit | Retain the 2% electrostatic frequency check for polarization ON. At kc/ω_pe = 40 and ω_EM Δt = 0.05 the midpoint and finite-c shifts together use up to 0.0521% of the 0.2% support budget. Include spatial, loading, fit and solve errors. Compare the separately sized polarization-OFF control with its discrete electromagnetic oracle and resolve the declared ON/OFF separation. Before the physics freeze, run the actual perpendicular fixture at both S_e values and for the separately sized OFF control. Record work and the achieved certified residual against the predeclared allowances. | GCV-05, GCV-06 v4 (includes GCV-11 v3 and periodic GCV-25), and the [GCV-07 solver pilot](PHASE3_DESIGN.md#71-test-card-gcv-07-roadmap-label--lower-hybrid-oscillation) |
| GCV-08 | Finite-grid heating over ≥ 10⁴ steps at Δx/λ_De ∈ {1, 10, 100} | GCV-10 channels and independently evaluated species thermal energies | Meet closure and separately reviewed physical heating limits with uncertainty. | GCV-10, GCV-14 M, also C when correction is ON |
| GCV-09 | Ion acoustic, T_e/T_i ∈ {1, 5, 10} | Maxwellian kinetic and discrete roots, Boltzmann-electron negative control | Retain max(5%, 3σ) with a separate pre-run precision/power prerequisite and frozen k v_te Δt range. | GCV-05 |
| GCV-06 v4 | Parallel whistler (§3e) | Discrete propagator, continuum dispersion, per-observable F5 certificate | Original thresholds on every gate member, certified amplitudes and solver convergence. | GCV-05, GCV-11 v3, periodic GCV-25, Phase-2 operator gates on the same source |
| GCV-11 v3 | E and Poisson solver control | Independent residual enclosure and exact controls | Certify declared τ, type unresolved/non-converged cases, verify records. | GCV-11 v2 |
| GCV-13 | Unit invariance (A), reduced-c sensitivity (B) | Matched physical fixtures | A has its Phase-2 scope. B deferred by D41. | 2e for A |
| GCV-14 M/C | Gauss measurement, then correction | Independent charge, solve-current and event ledgers, two residuals, displacement and W_GL | M closes the signed two-push R½ increment including the solve residual and the signed stored-field update defect. C qualifies mode and boundary-layer gains, both residuals, species redistribution, validity and energy. | WI-2, GCV-10, GCV-19, GCV-11 v3 residual capture. C also needs M and G-3a |
| GCV-25 | Preconditioner qualification by class | Original-system residual and independently bounded reference solution | Meet D38’s class target and solution bound even where the unpreconditioned baseline exhausted its budget. | G-3c, D38, GCV-11 v3 |

---

## 4. Phase 4 — energy-exact option and electron sub-cycling (research-grade, optional)

### 4a. Discrete-gradient μ|B| exchange and nonlinear iteration

**Why.** The semi-implicit step conserves energy exactly for the parallel and E×B channels. For the betatron channel at fixed X it is exact only for the **linearized** work μbⁿ·ΔB_h (I4). The finite change μ(|B_h^{n+1}| − |B_hⁿ|) exceeds it by the remainder R_bet2 ≥ 0 derived in Phase 2 (design §8.1; sixth review; the earlier text called the betatron exchange exact). The μ|B(X)| change along the displacement is exact only to O(Δt²).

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
- Convergence, on a **coupled residual** (seventh review). A small change between outer iterates alone does not bound the energy defect. The criterion therefore combines three parts:
  - the residuals of the **coupled discrete equations** with the current of the same nonlinear iterate (eighth review). Ampère: R_A = E^{n+θ} − E^n − θΔt[c C₂B^{n+θ} − 4π J(iterate)]; Faraday: R_F = B^{n+1} − B^n + cΔt C₁E^{n+θ} (Gaussian units). The semi-implicit ECSIM matrix serves only as the Jacobian approximation for the update. ‖b(E) − AE‖ is not used: AMPS solves for the Gaussian increment x = E_conv(E^{n+θ} − E^n), and A already contains the linearized current response 4πθΔt M, so that residual is ambiguous for a nonlinear current;
  - the per-marker residuals (X^{n+3/2}, v∥^{n+1});
  - the energy defect, computed directly from the closure (W^{n+1} − W^n minus the declared model terms).
  Each has its own tolerance with a-priori support; ‖ΔE‖/‖E‖ is reported.
- Fallback: after N_max outer iterations, revert to the semi-implicit result, flag the step and record the energy error. **Scoring of fallback steps:** a fallback step carries the semi-implicit remainders documented in Phase 2 (R_bet2, R_tr and the model terms; design §8.1), not the nonlinear scheme's exactness. The gate therefore states an allowed fallback fraction, evaluates the energy criterion on the converged steps, and reports the fallback steps' remainders separately; a run whose fallback fraction exceeds the declared limit fails the gate.

**Proof sketch** (to be written in full before coding). At convergence, J̄ used in the field update equals the marker current, as in the ECSIM theorem. The field energy change equals −Σ J̄·E^{n+θ} V Δt, and the marker energy change equals that work:
- parallel channel by the midpoint identity;
- μ|B| channel by the discrete gradient;
- betatron by the **discrete gradient at fixed position**, ḡ = (B_h^{n+1} + B_hⁿ)/(|B_h^{n+1}| + |B_hⁿ|), used in place of bⁿ in the magnetization pairing. ḡ·ΔB_h = |B_h^{n+1}| − |B_hⁿ| exactly (design `phase2_checks/review6_checks.out.txt` (4)), combined with the path form above for the displacement.

Before the nonlinear energy gate is frozen, the full proof must use the actual transport displacement of the mover (V_t at the predictor, not V̄) and the polarization model decided by D30. It must also account for the model terms of the linear polarization drift that D30 removes.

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
| GCV-10 (nonlinear) | Energy budget with the discrete gradient + outer iteration | starts **periodic at θ = ½** (eighth review). It uses the §4a rules: the energy defect computed directly from the closure (W^{n+1} − W^n minus the declared model terms) on converged steps, within a tolerance with a-priori support; fallback steps counted against the declared fraction and their Phase-2 remainders reported; the coupled residuals R_A, R_F and the per-marker residuals reported; iteration counts reported. The earlier "\|ΔW/W\| ≤ 10 × tol_outer" is withdrawn: a small change between iterates does not bound the energy defect |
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
| ε_τ | \|1 − B*∥/\|B\|\| = \|ρ∥μ0J∥/\|B\|\|, two-sided (D32) | ≤ 0.1 (**no published basis**); one named constant shared with the injection support (D32); B*∥ ≤ 0 is a typed invalid event (already in the kernel) |
| ν_en/Ω_e, ν_en Δt | where neutrals are present (Enceladus) | reported; any use needs the collision operator (D11) |

- **Output:** a manifest section with, per quantity, the maximum, the violating fraction, and a list of the worst cells and steps; optional field output of the per-cell fractions.
- **Actions (D4):**
  - flag;
  - ERROR above a declared fraction;
  - delete with accounting only for |B| = 0 or non-finite fields;
  - hand-off (5b) where enabled, scheduled only by a flag from a successful push; a hard kernel failure is never converted (fourteenth review).

### 5b. GC ↔ full-orbit hand-off (D17)

**Full-orbit electron species.**
- (i) Lapenta2017 at the global Δt. It enters the mass matrix today through α, but gyration is aliased for Ω_eΔt ≫ 1, giving a wrong effective Larmor radius and ∇B drift (Vu & Brackbill 1995; partially verified bibliographically). It is acceptable only as a mechanism test.
- (ii) An asymptotic-preserving mover (Ricketson & Chacón 2020, verified; adaptive sub-steps with Γ = 0.1 and Δμ/μ ≤ 0.15 per step). Its implicit response needs the sub-cycling derivation of 4b.

**GC → FO map** (first order; research report §1.3):

```
x  = X + ρ(φ),  ρ = (m/(q|B|²)) B × v⊥,   v = v∥ b + v_E + v⊥(cos φ e₁ + sin φ e₂),   |v⊥| = √(2μ|B(x)|/m)
```

- The gyrophase φ is **random** (decided 2026-11-29, third record). The research found both in use: random in CHIMP (Sorathia et al. 2021), stored in Bacchini et al. (2020). At the Ω_eΔt ≫ 1 of the implicit GC scheme a stored phase is aliased and carries no information, and the antithetic pair of D31 needs a random φ. **The marker tag of that key is the persistent identifier of D37** (decided 2026-11-30, fourth record; raised by the twenty-fourth review). Its assignment rule in detail and the generator are fixed in the Phase-5 derivation. D35 is an optional test tag, and the trajectory tracker gives untracked markers the ID (0, 0) (`pic_pt.cpp` l.~815), so with either one several parents converting in the same step would draw the same phase. Requirements: a persistent production identifier for every GC marker that can convert, unique, assigned independently of the rank layout, carried by the particle exchange, written and read by restart, and inherited by the children in a defined way (for example parent identifier plus child index). Proposal for the derivation: a dedicated particle-data field, assigned at creation from layout-independent data (the global cell and the in-cell ordinal at initialization; the face element, step and ordinal at injection). The field was a user decision (D37, accepted 2026-11-30); the twenty-fifth review had recommended it for hand-off-enabled configurations. The same field is the D35 test tag, and WI-7 builds it. AMPS already has registered particle storage (`pic_pbuffer.cpp` l.~287), the exchange carries the record, and restart writes and reloads it. **The complete draw must also survive restart** (twenty-fifth review), so the derivation defines:
  - the generator input: (run seed, absolute conversion step, parent identifier). The step is the absolute step number of the run, not a count since the last restart, and the run seed is stored in the checkpoint;
  - the child rule: each child's identifier follows from the parent's and the child index, and is unique;
  - the checkpoint identity: the restart reader must recognize a checkpoint that carries the new field and refuse a mismatched one. The present particle-restart layout identity cannot do that: it hashes the record length but not which fields the record holds, so two different layouts of equal length get the same identity (`pic_restart.cpp` l.~14–42; design `phase2_checks/review26_kernel.out.txt`). Include tagged, versioned descriptors of the actual D36 pending/provenance storage and D37 identifier whenever either is registered. Preserve the established identity for existing layouts with neither extension. Test equal-length mismatches with D37 held fixed as well as with D37 changed (design §9.7).

  GCV-21 (viii) tests the result. It is drawn from a counter-based generator keyed by (marker tag, step), so that results do not depend on the rank layout.
- **Energy at the switch (corrected by the fourth review).** The map above does **not** conserve energy per marker. Its kinetic energy is ½m|v|² = ½m v∥² + ½m|v_E|² + ½m|v⊥|² + m v_E·v⊥(φ), and with |v⊥| from μ and |B(x)|, ½m|v⊥|² = μ|B(X)| + μ ρ(φ)·∇|B| + O(ρ²). So ½m|v|² − W_gc = m v_E·v⊥(φ) + μ ρ(φ)·∇|B| + O(ρ²). Both terms depend on the gyrophase and vanish only on average. In uniform fields the first remains: ±m v_E v⊥ at φ = 0, π (design `phase2_checks/review4_checks.out.txt` (3)). Adjusting the gyration speed through μ alone cannot remove it. The earlier statement "conserves ½m v∥² + μ|B| + ½m|v_E|² exactly" is withdrawn. A contract had to be chosen (**D31, decided 2026-11-29: (B1) with the amendments stated after the options**):
  - (A) per-marker energy matching: |v⊥| solved per φ from ½m v⊥² + m (v_E·ê(φ)) v⊥ = W_gc − ½m v∥² − ½m|v_E|² (a positive root always exists). Energy is exact per marker; μ_FO ≠ μ, and the momentum m v⊥(φ) is not conserved per marker;
  - (B) gyrophase-averaged: energy is conserved on average over φ, using an antithetic pair of half-weight FO markers at φ and φ + π. The pair cancels the drift–gyration cross term and the gyration momentum **only when the two gyration speeds are equal** (fifth review). The map above takes \|B\| at the two FO positions X ± ρ, so in a gradient the speeds differ: v⊥± ≈ v⊥(1 ± ½ ρ·∇\|B\|/\|B\|). That leaves energy and momentum residuals linear in ρ·∇\|B\|/\|B\|. Two variants:
    - (B1) a common speed v⊥ = √(2μ\|B(X)\|/m) for both: the cross term and the gyration momentum cancel exactly, and the pair's kinetic energy equals W_gc. Each FO particle's magnetic moment is then μ\|B(X)\|/\|B(X ± ρ)\| ≈ μ(1 ∓ ρ·∇\|B\|/\|B\|); this μ error must be derived and bounded;
    - (B2) local speeds: μ is exact per particle; the energy and momentum residuals are bounded in GCV-21.
  - Either way, the derivation must also state how the charge displacement by ρ enters the field energy (in ECSIM, E is not recomputed from the charges at the switch; the Gauss residual changes instead, Phase 3a).
- **Decision D31 (2026-11-29, third record): (B1), amended.** It replaces the map above for the switch:
  - the pair at φ and φ + π gets x = X ± ρ_c(φ), with ρ_c the gyroradius of the speed v⊥c, and v = V_gc ± v⊥c ê(φ), half weight each, with V_gc the production velocity law (D33; including the ∇B and curvature drifts and the B*∥ factor). **"Half weight" is defined by what ECSIM deposits** (twenty-fifth review): `ProcessCell` uses the destination block's species weight times the marker's individual correction (`pic_field_solver_ecsim.cpp` l.~2170). Each child must satisfy W_base,child · c_child = w_parent/2, with W_base of its own destination block and of the full-orbit species, where w_parent is the parent's deposited weight. Halving the parent's correction is right only when the base weights agree. With individual corrections disabled AMPS returns c = 1 (`pic.h` l.~3762), so the configuration must itself supply W_base,child = w_parent/2; if it does not, the conversion is refused with a typed reason. The map above, with v_E only, carries no ∇B-drift current even in (B1): its pair velocity is zero while v_∇B = −0.025 in the check below;
  - the common speed follows from energy matching, ½m\|V_gc\|² + ½m v⊥c² = W_gc, with the W_gc of the mode in force: ½m v∥² + μ\|B\|, plus ½m\|v_E\|² only with polarization ON, as in the production energy diagnostic (`pic_field_solver_ecsim.cpp` l.~2566; twelfth review). **Feasibility is a separate check before the parent is replaced** (thirteenth review). v⊥c² = (2/m)(W_gc − ½m\|V_gc\|²) can be negative in a valid GC state (the earlier "outside GC validity anyway" is withdrawn). With polarization OFF in uniform fields, m = \|B\| = 1, v∥ = 0, μ = 1e-4 and \|v_E\| = 0.025 give v⊥c² = −4.25e-4 while every criterion of §5a holds. With polarization ON, μ = 1e-4 and a curvature drift 0.025 parallel to v_E = 0.1 give −5.4e-3 (design `phase2_checks/review13_kernel.out.txt`, `review13_checks.out.txt` (1)). An infeasible pair (v⊥c² < 0) does **not** replace the parent: the switch is refused, a typed event records the energy deficit W_gc − ½m\|V_gc\|², and the marker stays a GC marker carrying the monitor's flag, under the D4 run policy (flag, or ERROR above a declared fraction). No constraint is relaxed silently. Whether a second contract is needed (mean velocity kept, the deficit booked as an energy record) is decided from the recorded deficits in the Phase-5 tests;
  - energy and momentum are then exact per pair (pair momentum m V_gc). The pair's magnetic dipole is −μ_c b, independent of φ, with μ_c = m v⊥c²/(2\|B\|) = (W_gc − ½m\|V_gc\|²)/\|B\|. With polarization ON this is μ − (m v_E·v_d + ½m\|v_d\|²)/\|B\| (v_d = V_gc,⊥ − v_E); with it OFF the shift also contains −½m\|v_E\|²/\|B\|: 0.4946875 instead of 0.4996875 for v_E = 0.1 in the twelfth-review example. That is not the parent's μ (eleventh review): 1599/3200 instead of 1/2 in the check below. The μ error of each FO particle, the common shift μ_c − μ plus ±μρ·∇\|B\|/\|B\|, is bounded a priori in GCV-21, and the change of the deposited current (dipole and position terms) is measured separately from the pair's mean velocity;
  - basis (design `phase2_checks/decisions3_handoff_check.out.txt`): (A) shifts the gyrophase-averaged velocity by −½v_E (−0.0500 at v_E = 0.1v⊥, with μ_FO off by −18 % to +22 %); (B2) shifts it by −½v_∇B (0.0125 against v_∇B = −0.025 at L = 20ρ); (B1) with the unamended speed cancels per pair to 5.6e-16 with the pair energy equal to μ\|B(X)\|. The amended map (B1′) gives the pair velocity V_gc and the energy W_gc exactly, with the dipole −μ_c b. A systematic −½v_E current at every switch would drive spurious fields in ECSIM.
  - **Timing of the switch** (fourteenth review; design §1.2):
    - a marker flagged by the monitor in the push of step n completes that push as a GC marker. The field solve of step n assembled its GC response (Ĵ, M from the deposit at the end of step n−1), so the push current must match that solve (the GCV-19 consistency);
    - the conversion is committed after `MoveParticles` and before `ExchangeParticleData`, the slot of the WI-7 injection callback (design §1.2 rows 10–11). The exchange then routes the children, which sit at X ± ρ_c and may lie in another block or rank: the end-point outcomes of design §9.3 apply, as does the first-contact test against bodies. The deposit of row 12 contains the pair and not the parent;
    - the children carry x^{n+3/2} and v^{n+1}, the levels of the parent after its push;
    - **evaluation point and buffers** (nineteenth review; proposed, fixed by the Phase-5 derivation before the GCV-21 freeze):
      - V_gc, W_gc, v_E, μ_c and ρ_c are evaluated at the parent's X^{n+3/2}, from E^{n+1} (`CurrentEOffset`) and B^{n+1} with its gradient (`CurrentBOffset`, the deposit's gather). These are the fields of the row-12 deposit that first sees the children, and the fields the injection uses (design §9.3);
      - the feasibility check uses the same fields, and so does the GCV-21 oracle;
      - the fourteenth revision's "from the fields of that push" named no single field set: the push reads B^n (`PrevBOffset`), E^{n+θ} and E^{n+1} (the rebuild of E^n), at X^{n+1/2} and its predictor point (design §1.2 row 10);
    - **terminal-state check first** (twentieth review; before the pair is built):
      - the production kernel is evaluated for the parent at X^{n+3/2} with the conversion buffers and the deposit's gather (the gather of the D32 endpoint check, design §9.4);
      - **its criteria are hard validity only**, never the D32 soft cutoff ε_τ ≤ ε_τ,max, which a flagged marker usually exceeds; that is why it converts (twenty-first review). The twenty-second review added parts (1) and (3), because the kernel status alone is not enough:
        - (1) **finite terminal fields**: the gathered E^{n+1}, B^{n+1} and ∇B^{n+1} at X^{n+3/2} are all finite. The kernel checks B and its gradient, but it checks E only through E^n and only with polarization ON (`gc_implicit_response.h` l.~118). `Evaluate` (l.~173) applies the response to E^{n+1} without a check. With E^{n+1} = (NaN, 0, 0) or (Inf, 0, 0), the status is Success with B*∥ = 0.8 and V_gc is non-finite, with polarization OFF and also with it ON and a finite E^n (design `phase2_checks/review22_kernel.out.txt`);
        - (2) **the kernel status** is Success, so not NonPositiveBstarPar, \|B\| = 0 or non-finite data;
        - (3) **finite V_gc, W_gc and signed v⊥c²** = (2/m)(W_gc − ½m\|V_gc\|²), computed without any square root. V_gc is the D33 law (no v_pol) in both polarization modes, and W_gc includes ½m\|v_E\|² only with polarization ON (twenty-third review; design `phase2_checks/review23_kernel.out.txt` (3): V_gc = (0, −0.25, 1) and W_gc = 1.02 for E^{n+1} = (0.2, 0, 0), where the polarization-ON response itself would give (−0.4, −0.25, 1));
        - (4) **feasibility on the signed value** (twenty-third review). A finite negative v⊥c² takes the D31 refusal at once: the parent stays and the energy deficit is recorded. The valid polarization-OFF example has v⊥c² = −0.000425; taking its square root for ρ_c first would give NaN and turn a D31 refusal into a hard failure, which is what the twenty-second revision's order did;
        - (5) only a finite non-negative v⊥c² proceeds: μ_c, ρ_c and both child states are built and checked for finiteness, then geometry and routing, then the commit;
        - a non-finite value in (1) or (3) is the hard path and never reaches the feasibility test. In the probe, a test written as "refuse if v⊥c² < 0" would let v⊥c² = NaN through;
        - in the positive control of GCV-21 (vii) the terminal response succeeds with ε_τ = 0.2 > 0.1 (design `phase2_checks/review21_kernel.out.txt` (1));
      - the monitor of §5a sees only the push's fields (X^{n+1/2} and X*), so a parent can complete its push and still have no valid response there. Example with the production kernel, changing only the transverse gradient ∂_xB_y from 0.2 to 2: B*∥ = 0.8 at the push field (Success, ε_τ = 0.2, flagged), NonPositiveBstarPar (B*∥ = −1) at the conversion field (design `phase2_checks/review20_kernel.out.txt`);
      - such a parent can neither convert nor stay. It cannot convert because the GC response fails: the D33 law for V_gc divides by B*∥, the GC phase-space Jacobian (Brizard & Tronci 2016, eqs. (8), (13)), so the D31 pair cannot be built;
      - the scalar W_gc = ½m v∥² + μ\|B\| (polarization OFF) stays finite: 1 at both field levels in the probe (`review21_kernel.out.txt` (2)). That value is for polarization OFF; with polarization ON, W_gc also contains ½m\|v_E\|² and needs a finite E^{n+1} (twenty-third review). A later deletion-with-accounting rule could therefore book W_gc, but no pair momentum m V_gc. The twentieth revision said instead that "V_gc and W_gc do not exist" (twenty-first review);
      - it cannot stay because the row-12 deposit evaluates the same response at the same fields and stops the run (`ProcessCell`, `pic_field_solver_ecsim.cpp` l.~2542–2552);
      - the typed outcome is applied **before row 12**, under D4 as it stands. For B*∥ ≤ 0 it is a typed ERROR, with the conversion context recorded (marker, status, fields) instead of the generic deposit stop. For \|B\| = 0 or non-finite fields it is the D4 deletion with accounting, or ERROR. Extending deletion with accounting to B*∥ ≤ 0 at the terminal state would be a user decision (a D4 amendment). Such a parent is never converted and never retained. The twenty-first review recommends keeping the typed error for a terminal B*∥ ≤ 0, and the plan keeps it;
      - the order of the conversion checks is (1) finite fields, (2) kernel status, (3) finite V_gc, W_gc and signed v⊥c², (4) feasibility, (5) child construction with its finiteness check, then both children's geometry and routing, then the commit. Only the feasibility and geometric refusals keep the parent; its terminal response is then valid, so it deposits normally;
      - every GC marker reaches the same terminal state in the row-12 deposit. Markers not scheduled for conversion keep the existing typed stop of `ProcessCell` until D4 is amended;
    - **both children or neither** (nineteenth review; proposed, a Phase-5 derivation item):
      - before the parent is replaced, each child's outcome is classified as for an injection end point (design §9.3), from geometry and routing only: first contact of the segment from X^{n+3/2} to the child position with a body, true domain exit, local, routable remote, or outside the exchange layer;
      - the conversion is committed only if both children are local or routable remote and neither touches a body. Otherwise it is refused like an infeasible pair: a typed event records the reason and the failing child, and the marker stays a flagged GC marker under the D4 policy;
      - a child outside the exchange layer is the typed routing error;
      - reason: D31's exact pair energy and momentum hold only for the complete pair. A lone half-weight child carries ½m(V_gc ± v⊥c ê), so the gyration momentum no longer cancels;
      - the alternative, committing the surviving child and booking the lost child's charge, energy and momentum to the body or boundary accounting, is weighed in the derivation;
    - only a monitor flag from a **successful** push schedules a conversion. A hard kernel failure (\|B\| = 0, B*∥ ≤ 0, non-finite data) gives no response, so the push cannot complete in either representation. It remains a typed error, or the D4 deletion with accounting, and is never converted;
  - **Polarization current at the switch** (fourteenth review): the pair's mean velocity V_gc (the D33 law) excludes v_pol. The parent's last current contains q w v_pol through V̄ (`gc_implicit_response.h`), so with polarization ON and a time-dependent E the **polarization contribution** to the current jump at the converting marker is −q w v_pol. The general jump also contains q w (v∥^{n+1} − v̄∥)B*/B*∥, from the parent's midpoint parallel velocity against the pair's terminal one, and the change of evaluation point and field level between V̄ at X^{n+1/2} and V_gc at X^{n+3/2} (sixteenth review; design `phase2_checks/review16_kernel.out.txt`: parallel part −0.005 against a polarization part of 0.010 in uniform B with E∥ ≠ 0). The children then assemble their own response in the next solve. The pair-momentum rule stays; GCV-21 measures the jump and the first full-orbit solve separately.

**FO → GC map:**

```
X = x − (m/(q|B|²)) B × (v − v_E),   v∥ = v·b,   μ = m|v⊥ − v_E,⊥|²/(2|B|)
```

This is first order (Pfefferlé et al. 2015; Snicker et al. 2010 per the research report). μ is not conserved across an FO excursion: Pfefferlé et al. report 20%.

With the amended GC → FO map of D31, the μ that this map recovers per particle contains the signed cross term ±m v⊥c ê·(V_gc,⊥ − v_E)/\|B\| (twelfth review), because it subtracts v_E only. With all fields taken at X (a **common-field identity**), each child recovers μ_rec = μ_c + ½m\|v_d\|²/\|B\| ± m v⊥c ê·v_d/\|B\|, with v_d = V_gc,⊥ − v_E. The cross term is first order in the drift ratio and averages out over the pair, so the pair mean is μ_c + ½m\|v_d\|²/\|B\|. The oracle of GCV-21 evaluates the reverse map at each child's own position, with its local field, b-projection and v_E (thirteenth review). In a constant-\|B\| field with circular lines (m = \|B\| = v∥ = 1, μ = 0.5, curvature drift 0.025) the pair has μ_c = 0.4996875, while the recovered moments are 0.524992 and 0.475008 for the phase aligned with the drift; the phase average is 0.5 (design `phase2_checks/review12_checks.out.txt` (4)). Whether the reverse map should subtract V_gc,⊥ instead of v_E is a Phase-5 derivation item: that removes the cross term, but μ then enters its own subtracted velocity through the ∇B drift.

**Accounting at each switch:**
- charge position jump |ρ|: Gauss residual, handled by the Phase-3 correction;
- current: GC magnetization vs FO gyration current, equal only on average;
- energy and momentum: recorded per switch.

**Hysteresis:** switch to FO at ε > ε_hi and back at ε < ε_lo < ε_hi to avoid chatter. No published value was found (research report §1.3). **Decided 2026-11-29 (third record):** the values are chosen from switch statistics measured in the Phase-5 tests (for example the fraction of markers that switch back within k steps), not frozen in advance.

### 5c. Phase-5 gate cards

| Card | Purpose | Oracle | Proposed acceptance |
|---|---|---|---|
| GCV-15 | Monitor behaviour | constructed fields with known ε values and a magnetic null | flags exactly the predicted cells; zero-B handled by the declared action; no silent freeze |
| GCV-16 | Cross-model low-frequency benchmark | independent numerical reference: resolved full-orbit-electron ECSIM | Alfvén and ion-cyclotron waves at Δx ≫ ρ_e: frequencies and damping within combined statistical error |
| GCV-21 (new) | Hand-off conservation | exact accounting identities of the **chosen contract (D31 = (B1) with the amended map of §5b: pair energy = W_gc and pair momentum = m V_gc to round-off, the μ error against its a-priori bound, which includes the common shift μ_c − μ; the deposited current of the pair against the GC marker's (velocity current plus J_M), measured separately from the pair's mean velocity; the test exercises the amended map, not the earlier common-speed map (eleventh review); (A) and (B2) are not built)**; full-orbit reference | charge, energy, momentum per switch as the contract states them (sixth review: split by variant). (A): energy exact per marker, momentum reported. (B1), common speed: the exact pair checks under a common frame (the same v∥, v_E and basis at X), i.e. cancellation of the cross term and of the gyration momentum, and pair energy = W_gc, to round-off; plus an a-priori bound on the magnetic-moment error \|μ_FO± − μ\| ≲ \|μ_c − μ\| + μ_c\|ρ·∇\|B\|\|/\|B\| (eleventh review: the common shift of the amended map). **Two scored moments** (twelfth review): (i) the pair dipole μ_c against μ, with that bound; (ii) the moment recovered per particle by the FO → GC map, evaluated by the oracle at each child's position with its local field and perpendicular projection. Its bound follows from the full expression: in a common field, \|μ_rec − μ\| ≤ \|μ_c − μ\| + ½m\|v_d\|²/\|B\| + m v⊥c\|v_d\|/\|B\| (v_d = V_gc,⊥ − v_E), plus the field-variation terms over ρ_c (thirteenth review: the twelfth text omitted the squared term; with v_d = −0.025, v_E = +0.0125 and polarization ON, μ_c = μ = 0.5, the recovered 0.5253125 exceeds the old bound 0.025 and attains the full bound 0.0253125). The pair-mean formula μ_c + ½m\|v_d\|²/\|B\| is a common-field identity. (iii) **Feasibility cases** (thirteenth review): the uniform polarization-OFF state (v∥ = 0, μ = 1e-4, \|v_E\| = 0.025) must refuse the switch with the typed event and the recorded deficit; the same state with polarization ON must switch (v⊥c² = 2.0e-4). (iv) **Timing** (fourteenth review): in the conversion step the converting markers' push current matches the current the solve assembled. That is measured by **subset S1**: J_push against J_solve, with E^{n+θ,solve}, the assembled columns and E^n_rhs, from the deposit-hook subset records and the D23-c records (design §3.7). It uses velocity current on both sides, the velocity part of the hook's Ĵ against the push records' V̄, with the assembled columns and the Neumann part, as the GCV-18 tagged S1 (nineteenth review). Comparing the full Ĵ, which contains J_M, with the velocity-only push current would report J_M as a residual. M1, which checks the response only at the push field, is reported as well (sixteenth review), and the next deposit contains each child tag exactly once and not the parent tag. A monitor-flagged marker converts; a marker driven to a hard kernel failure gives the typed error and is not converted. (v) **Polarization current** (fourteenth review): a time-dependent, polarization-ON fixture, since v_pol = 0 in static fields. The current jump at the conversion (the pair's deposited current against the parent's last pushed current, which contains q w v_pol and J_M) is measured separately from the current assembled by the first full-orbit solve. The jump is decomposed into the polarization contribution −q w v_pol, the parallel-velocity term q w (v∥^{n+1} − v̄∥)B*/B*∥ and the remainder from the evaluation point and field level, each against its own prediction (sixteenth review). (vi) **Evaluation fields and partial pairs** (nineteenth review):<br>– the oracle evaluates V_gc and W_gc at X^{n+3/2} with the buffers declared in §5b;<br>– three converting markers test the rule of §5b: one whose child would cross a domain face, one whose child would touch a body, and one whose child crosses a rank face;<br>– under the proposed rule the first two refuse the switch with the typed reason, and the third converts with each child deposited once on its owner;<br>– in the two refused cases the parent stays, and its tag appears once in the next deposit.<br>(vii) **Terminal-state failure** (twentieth review), tested separately from (vi):<br>– a flagged parent with a valid push response and NonPositiveBstarPar at the conversion fields (prescribed B^n and B^{n+1} written separately by a GCV-04-type driver, as in design `review20_kernel.out.txt`);<br>– under D4 as it stands, the run must stop before row 12 with the specific typed conversion error, not the generic deposit stop;<br>– if D4 is amended to deletion with accounting, the next deposit contains neither the parent tag nor a child tag, and the accounting record holds;<br>– **positive control** (twenty-first review): the same state with ∂_xB_y = 0.2 at both field levels.<br>&nbsp;&nbsp;· The terminal response succeeds with ε_τ = 0.2 > ε_τ,max, so the marker is flagged, and the pair is feasible (v⊥c² = 1, design `review21_kernel.out.txt` (1)).<br>&nbsp;&nbsp;· With feasible child positions the marker must convert, with each child deposited once and the parent not.<br>&nbsp;&nbsp;· This separates a monitor flag, a soft criterion, from a failed response, a hard one.<br>– **non-finite-field control** (twenty-second review), with polarization OFF: the positive-control state with a non-finite terminal E^{n+1} and a valid B.<br>&nbsp;&nbsp;· The kernel alone would return Success here.<br>&nbsp;&nbsp;· The conversion must reach the declared D4 outcome for non-finite fields (deletion with accounting, or ERROR) before either child is created.<br>&nbsp;&nbsp;· No non-finite value may reach the particle buffer or the deposit.<br>– **finite polarization-ON control** (twenty-third review): the same state with E^n = 0 and E^{n+1} = (0.2, 0, 0). The pair mean must be the D33 velocity (0, −0.25, 1), without v_pol, and the pair energy W_gc = 1.02.<br>– **order control** (twenty-third review): the polarization-OFF infeasible state of (iii), v⊥c² = −0.000425. It must take the D31 refusal, with the parent retained and the deficit recorded, and must not reach the hard-failure path through a non-finite ρ_c.<br>&nbsp;&nbsp;· **The control needs a push that schedules the conversion** (twenty-fourth review). That uniform state meets every monitor criterion, and only a flagged, successful push converts. Used unchanged, the fixture would keep the parent without ever testing feasibility.<br>&nbsp;&nbsp;· So the uniform terminal state is kept, and the push fields are prescribed so that the monitor raises a verified soft flag. The same holds for the feasibility cases of (iii).<br>&nbsp;&nbsp;· Four observations are required: the flag record; the entry into the conversion; the D31 refusal with the energy deficit −0.0002125 in the example's units; and one parent tag in the next deposit. Together they separate a correct refusal from a skipped conversion.<br>(viii) **Gyrophase identity** (twenty-fourth review; rewritten by the twenty-fifth), with trajectory tracking disabled:<br>– the same parents convert in an uninterrupted run and in a run restarted from a checkpoint taken before the conversion, each on two MPI layouts; one parent crosses ranks before it converts;<br>– compared across all paths: the parent and child identifiers, which must be unique; the integer output of the generator; and the resulting phase;<br>– a fixed pair of generator inputs with independently known integer outputs is checked. This replaces the earlier requirement that two parents have unequal floating-point phases, since distinct inputs can map to the same representable angle;<br>– a checkpoint without the identifier field must be refused by the reader.<br>(ix) **Effective child weights** (twenty-fifth review): a conversion whose children land in blocks, or belong to a full-orbit species, with a base weight different from the parent's. In the first deposit each child's effective weight W_base,child · c_child must equal w_parent/2. With individual corrections disabled and unequal base weights the conversion must be refused with the typed reason.<br>The B*∥ ≤ 0 case keeps its typed error, and the soft-flag positive control stays.<br>– **driver path** (twenty-first review): after its direct push, the prescribed-field driver calls the production conversion entry point. This is the call `PIC::TimeStep()` makes after `MoveParticles` and before `ExchangeParticleData` (design §1.2 rows 10–11).<br>&nbsp;&nbsp;· It then calls the row-11 exchange, then the deposit, as the GCV-18 direct drivers do.<br>&nbsp;&nbsp;· The GCV-04 driver calls the mover directly (`test/srcGCOrbits/main.cpp` l.~702–706), so without this call no conversion would run. A **curvature-only round trip** (constant \|B\|, circular field lines) isolates the cross term: there the gradient bound allows only 0.0003125, while the recovered moments are 0.524992 and 0.475008 (§5b). W_gc and μ_c are evaluated for the polarization mode in force. (B2), local speeds: μ exact per particle; energy and momentum per pair within gradient-dependent bounds that allow the first-order terms ∝ ρ·∇\|B\|/\|B\| derived in §5b. Per-marker energy is not a criterion under (B); a current sheet with κ_e crossing 3: sheet structure vs the full-orbit reference within combined statistical error |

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
1. Run every current `pic-field-solver` Table entry (26 at merge `1bae220`) with its existing criterion. Retain byte comparisons of the NORM full-orbit products against the applicable reviewed baseline, including refreshed four-rank references at SWMF_data `4688952`. The two nondeterministic periodic tracker `.pt` exclusions remain as documented. [Merge baseline](../../test/STATUS.md)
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
| Energy defect of the linear polarization model when \|B\| or b vary (design O-5) | certain where B varies | medium | measured by GCV-10 (S_pol, R_polmu); the model change is Phase-4 work (D30, 2026-11-29) | GCV-10 |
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
| 1 | WI-1: 2d E^n snapshot (D15, D21, D24) + D23-c records + GCV-19, K1 v2 | 2–3 |
| 2 | WI-2: 2e units cleanup (F15 with P-15, F21, F13; D2 implementation after the decision) | 1–2 |
| 3 | WI-3: 2a S₂ pair (D19, D25) + halo + GCV-02 / GCV-01 v2 (D20) / GCV-04 re-run | 4–6 |
| 3a | WI-8 (parallel to WI-3): body accounting + GCV-23; D23-c printed summary | 0.5–1.5 |
| 4 | WI-4: 2f caching, thread audit + GCV-22 | 1–2 |
| 5 | WI-6: GCV-10 (D27), GCV-12 | 4–5 |
| 6 | WI-5: 2b ∂_t b A2 (D22) + G-2b + GCV-17 | 3–4 |
| 7 | WI-7: 2c injection (D26) + G-2c + GCV-18 | 3–4 |
| | Phase-2 total (`PHASE2_DESIGN.md` §2.3) | 19–28 |
| 8 | P3-WI-1, residual certification, E/Poisson records and GCV-11 v3 | 1–1.5 |
| 9 | P3-WI-2/3, Gauss measurement then G-3a and correction | 2–3 + 3–4 |
| 10 | P3-WI-7, GCV-07/08/09 after their respective predecessors | 4–6 |
| 11 | P3-WI-4/5, G-3c selection then GCV-25 per class | 2–3 + 3–10 |
| 11a | P3-WI-6, GCV-06 v4 after periodic GCV-25 | 6–10 |
| | Initial Phase-3 estimate, excluding deferred GCV-13 B. Re-estimate after derivation/selection. | 21–38 |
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
| P3-F1–F8 | Measurement and correction contracts defined in Phase-3 design §§3–4. Operator, boundary, unit and transport qualification outstanding. | 3a/3b | GCV-11 v3, GCV-14 M/C |
| P3-F9–F13 | Compact periodic symbol, residual enclosure and class-specific solver selection specified. Production-matrix gates outstanding. | 3b/3c | GCV-11 v3, GCV-25 |
| P3-F14–F17 | Wave/noise contracts, whistler coverage, deferred GCV-13 B and roadmap reconciled. Linked qualification outstanding. | 3d/3e | GCV-06 v4, GCV-07/08/09 |
| F8 Gauss only for FLUID | open | Phase 3 | GCV-14 |
| F9 GMRES unpreconditioned / unchecked | partly closed in Phase 1b: residual check, restart and P0 done; a preconditioner effective at \|Ω_e\|Δt ≥ 10 is open | Phase 3 (3c) | GCV-11, GCV-06 v4 |
| F22 reported GMRES residual ≠ true residual | closed in Phase 1b as a detection problem (true residual after every solve) | Phase 1b | GCV-11 |
| GCV-06 F5 at small amplitude (round-off floor, pol-OFF normaliser; proposal §16.3) | v3 FAIL on record; moved by the user decision of 2026-11-28 | Phase 3 (3e) | GCV-06 v4 |
| F10 reduced c | SI/true c under D2. Sensitivity study deferred under D41. | Upon application request | GCV-13 B |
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
| F27 no refinement-jump handling in the ECSIM field operator | open; **confirmed** 2026-11-29: `BuildMatrix` assumes equal-resolution neighbours and crashes (SIGSEGV) at np 4 on the GCV-01 2:1 mesh; corner J at hanging nodes is unconstrained. GC builds get a marker-independent topology guard at the start of `BuildMatrix` (first assembly and every mesh-change rebuild; design §5.5 (1), fifth review); extending it to full-orbit builds is a separate user decision | Phase 6 prerequisite | GCV-02 N-AMR (guard) |
| F28 `ComputeNetCharge` accumulates the cell-centred stencil's weights into a block-local array indexed by `LocalCellID` (`q_Center[...]`, `pic_field_solver_ecsim.cpp` ~:5513): the deposit-side form of F23 at AMR interfaces (found by the Phase-2 design, C-16) | open. Not fixed in 1c: a correct deposit into other blocks' cells needs a halo reduction. Used only with the div E correction (FLUID coupler) | with F27 (AMR ECSIM) | — |
| GCV-06 "solver ≤ 12 %" statement | corrected to a scale comparison; H5 needs the propagated bound | 3e | GCV-06 v4 (D5 of the plan) |
| F20 truncated constants | decided 2026-11-29: exact c; implemented in WI-2 | Phase 2e | GCV-03a |
| F21 uninitialized `nIntersectionFace` | open | Phase 2e | regression |
| Phase-1 limitations (non-periodic E^n, injection, ∂b/∂t, cost) | open | 2d, 2c, 2b, 2f | GCV-19, GCV-18, GCV-17, profiling |
| D2 | accepted 2026-11-29: SI of record | 2e | GCV-13 |
| D3, D4 | user | Phase 5 | GCV-15 |
| D5 | user | Phase 6 | GCV-16 |
| D6 (∂b/∂t route) | re-decided as D22 | 2b | GCV-17 |
| D7 | re-decided as D19 | 2a | GCV-02/04/10 |
| D8 | done (response); charge in Phase 3 | 3a | GCV-14 |
| D9 | Phase 1b control/P0 plus D38 class-specific qualification | 3b/3c | GCV-11 v3, GCV-25 |
| D10 | GC exit in AVX (done) | — | compile |
| D11 | capability gaps | Phase 6 | application roadmaps |
| D12 | derivation first | Phase 4 | GCV-20 |
| D13 | ongoing | — | — |
| D14 | re-decided as D26 | 2c | GCV-18 |
| D15 | recommendation: E^n buffer | 2d | GCV-19 |
| D16 | R1 adopted | done | GCV-04 |
| D17 | (i) then (ii) | Phase 5 | GCV-21 |
| **D18** | Accepted per-quantity F5, factor-ten support | 3e | GCV-06 v4 |
| D19 S₂ pair | accepted 2026-11-29 | 2a (WI-3) | GCV-02, GCV-01 v2, GCV-04 |
| D20 GCV-01 v2 | accepted 2026-11-29 | 2a (WI-3) | GCV-01 v2 |
| D21 K1 v2 | accepted 2026-11-29 | 2d (WI-1) | K1 v2 |
| D22 ∂_t b A2 | accepted 2026-11-29 | 2b (WI-5) | G-2b, GCV-17, GCV-10 W-db |
| D23 field-BC consistency | accepted: (c) now, (b) before a Moon run | (c) records WI-1, summary WI-8; (b) Phase 6 | GCV-19 S1 (formerly R1) |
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
| P2-F9 non-periodic multi-rank corner current not summed across ranks (`SyncMassMatrix` adds only the mass matrix; `SyncJ` has no caller; code reading, pre-existing, all species) | open; policy accepted 2026-11-29 (D28): confirming run in step 0, then a fix in place and a reviewed `const-field-bc` reference update | 2a/2d prerequisite | multi-rank non-periodic GCV-19, GCV-02, GCV-18, GCV-23 |
| Third review of the Phase-2 design (2026-11-29, of 6f3fb72), R3-1 … R3-7: GCV-19 current comparison, B2 and records in WI-1; non-periodic J reduction and the face operator; θ range ½ ≤ θ ≤ 1; residual work, curl–curl composition, R_dbpol; GCV-18 crossing vs resident references and the late-injection guard; GCV-12 discrete equilibrium and FO loading; S₂ O(h³), mass blocks, GCV-17 step counts | corrected in the design (`PHASE2_DESIGN.md` §18.2) | 2a–2e | GCV-19, GCV-02, K1 v2, GCV-10, GCV-12, GCV-17, GCV-18 |
| Fourth review of the Phase-2 design and roadmap (2026-11-29), R4-1 … R4-7: W_r sign and closure, R_db split; D29 path sum and continuity defect; GCV-19 gather, N1 and B2 phase; D28 decisive confirmation (GCV-24) and byte-identity exceptions; SLAB-EQ; release gate and qualified classes; hand-off energy contract (D31) | corrected (`PHASE2_DESIGN.md` §18.3); D31 open | 2a–2e, 3a, 5b | GCV-10, GCV-19, GCV-24, SLAB-EQ, GCV-12, GCV-14, GCV-21 |
| Fifth review (2026-11-29), R5-1 … R5-7: SI oracles with the exact c in WI-2; ∇·B_h ≠ 0 at the marker and the qualified Liouville statement; J_M,μ vs J_M,v and explicit weights; GCV-23 record before deletion in both branches; mesh-topology guard before `BuildMatrix`; the Phase-3a SI-to-Gaussian contract of the divE correction; D31 pair cancellation only for equal gyration speeds | corrected (`PHASE2_DESIGN.md` §18.4) | 2a, 2b, 2d, 2e, 3a, 5b | GCV-01/03a/05 SI, GCV-02, GCV-10 W-db, GCV-23, GCV-14, GCV-21 |
| Sixth review (2026-11-29), R6-1 … R6-6: ρ_divB normalization and folded faces; Liouville scoped (unpolarized equations; polarization compression); M_μ and M_v through the whole LAGGED assembly, the lagged velocity of new markers; injection routing before the particle exchange and the finite-time resident reference; production-side subset references (stable IDs) and the GCV-23 record sequence; Phase-4 betatron statement and discrete gradient; GCV-21 by D31 variant | corrected (`PHASE2_DESIGN.md` §18.5); O-13 open | 2a, 2b, 2c, 2d, 4a, 5b | GCV-02, GCV-10 W-db, GCV-18, GCV-23, GCV-21 |
| Seventh review (2026-11-29), R7-1 … R7-7: GCV-19 Ampère-row records and B2 gating; the velocity component retained for M_v and the case-L drift direction; deterministic MPI injection routing; immutable test tags and the GCV-23 candidate population; GCV-17 interval-averaged forcing and the v∥ criterion; the Phase-2 exit statement; the Phase-4 coupled residual and fallback scoring | corrected (`PHASE2_DESIGN.md` §18.6) | 1.1, 2b, 2c, 2d, 4a | GCV-19, GCV-02 L, GCV-18, GCV-23, GCV-17 |
| Eighth review (2026-11-29), R8-1 … R8-7: GCV-02 identities per case and the UpdateB overwrite work; GCV-17 both electric buffers and paired replicas; the WI-5 per-marker state (6 doubles and a flag) and LAGGED startup; GCV-23 end-point recomputation and full capture; one GCV-18 statistical rule; the bounded release class narrowed to FD/B0 with S1 gated; the Phase-4 residual from the coupled equations and GCV-10 (nonlinear) rules | corrected (`PHASE2_DESIGN.md` §18.7) | 1.4, 2a, 2b, 2c, 2d, 4a | GCV-02, GCV-17, GCV-18, GCV-19, GCV-23, GCV-10 (nonlinear) |
| Ninth review (2026-11-29), R9-1 … R9-5: one declared GC characteristic (the production B*∥ law) and the measure of the upstream distribution for G-2c and GCV-18; GCV-18 transverse exits, the t-calibrated rule and zero deposits for immediate exits; the GCV-22 solve stage from residuals and conditioning; GCV-17 explicit boundary update in the direct driver and a fixed magnetic history in the paired replicas; the S1 normalization and the exercised FD/B0 data; the R_db,gc and R_db,pol orders in §2b | corrected (`PHASE2_DESIGN.md` §18.8) | 1.4, 2b, 2c | G-2c, GCV-17, GCV-18, GCV-19, GCV-22 |
| Tenth review (2026-11-29), R10-1 … R10-5: the admissible support of the inflow model (B*∥/\|B\| ≥ β_min; the B*∥ pole makes the untruncated flux infinite) and the reported excluded number; the phase-space measure in the resident reference and the face-area inlet rate; the class-wise statistical rule calibrated at its intended level; the GCV-22 (b1) bound from the actual assembly; GCV-17 procedure wording; the positive incoming flux in §2c | corrected (`PHASE2_DESIGN.md` §18.9) | 2c | G-2c, GCV-17, GCV-18, GCV-22 |
| Third decision record (2026-11-29): plan freeze for step 0 and WI-1; step 0 now, WI-1 on one rank in parallel, the plan commit before WI-1 code, the cleanup list shown first; D31 (B1, amended map, random gyrophase, measured hysteresis), D32, D33, D34, D35 | accepted (`PHASE2_DESIGN.md` §13) | 1.3, 2, 2b, 2c, 5a, 5b | step 0, WI-1, G-2b, G-2c, GCV-18, GCV-21, GCV-23 |
| Eleventh review (2026-11-29), R11-1 … R11-4, entered in the later cards and gates as the third record requires: GCV-18 deterministic measure-factor case (a″); each statistical class within its allocation (Bernstein for class A, class C calibrated at α_C/2); D34 in the M_v deposit, both mover branches and the startup; the amended D31 pair dipole −μ_c b and the GCV-21 bound on μ_c − μ with a separate deposited-current measurement | corrected (`PHASE2_DESIGN.md` §18.10) | 1.3, 5b | GCV-18, G-2b, W-db, GCV-21 |
| Twelfth review (2026-11-29), R12-1 … R12-4, entered in the later cards: the GCV-18 resident multiplier (1/J_flow) with omission and inversion controls; Bernstein bounds per count law and the exit-count law by thinning; the moment recovered by the FO → GC map (cross term), two scored moments and a curvature-only round trip in GCV-21, the mode-dependent W_gc and μ_c; the D32 promise scoped to the torsion criterion | corrected (`PHASE2_DESIGN.md` §18.11) | 1.3, 5b | GCV-18, GCV-21 |
| Thirteenth review (2026-11-29), R13-1 … R13-4, entered in the later cards: D31 pair feasibility checked before the replacement, the refused switch recorded with its deficit; the GCV-21 recovered-moment bound with the squared drift term and the oracle at each child's position; the GCV-18 slab-volume measure; the exact binomial class-C confirmation and the confidence of the combined bound | corrected (`PHASE2_DESIGN.md` §18.12) | 1.3, 5b | GCV-18, GCV-21 |
| Fourteenth review (2026-11-29), R14-1 … R14-3, entered in the later checklists: the endpoint check of the injection pre-step; the timing of the GC → FO switch (push completed as GC, conversion before the next exchange and deposit, monitor flag versus hard kernel failure); the polarization current at the switch measured separately from the first full-orbit solve | corrected (`PHASE2_DESIGN.md` §18.13) | 1.3, 5a, 5b | G-2c, GCV-18, GCV-21 |
| Fifteenth review (2026-11-29), R15-1, entered in the GCV-18 checklist: a deterministic endpoint-rejection fixture in a prescribed nonuniform field, both margins with the production gather; the per-event accept/reject rule in the oracle | corrected (`PHASE2_DESIGN.md` §18.14) | 2c | GCV-18 |
| Sixteenth review (2026-11-29), R16-1 … R16-3, entered in the later checklists: the outcomes of an inlet attempt and their counts; the production injection call in the no-solve GCV-18 drivers; GCV-21 subset S1 against the solve, and the polarization part of the current jump as one of its terms | corrected (`PHASE2_DESIGN.md` §18.15) | 2c, 5b | GCV-18, GCV-21 |
| Seventeenth review (2026-11-29), R17-1 … R17-3, entered in the GCV-18 checklist: the exact pooled count laws scoped to prescribed fields, with M1_inj and event-level closure in the coupled case (b); (b) a wiring case under B0 with the inflow v∥b; the MPI layout per subcase and the exchange before the deposit | corrected (`PHASE2_DESIGN.md` §18.16) | 2c | GCV-18 |
| Eighteenth review (2026-11-29), R18-1 … R18-4, entered in the GCV-18 checklist: the inlet-normal sign of (b) with a deterministic check; the full injection path required in (b), with a callback-disabled control; the (c) torsion margin and destinations at the injection step; M1_inj scoped to first-deposit/first-push consistency, with a tagged S1 reported | corrected (`PHASE2_DESIGN.md` §18.17) | 2c | GCV-18 |
| Nineteenth review (2026-11-29), R19-1 … R19-4, entered in the later checklists: GCV-18 (c) routing before the field gather; the sampled (d)-field run reported; the velocity-current tagged S1 (also GCV-21 (iv)); Phase 5: the evaluation point and buffers of V_gc and W_gc, and the both-children-or-neither rule, with GCV-21 (vi) | corrected (`PHASE2_DESIGN.md` §18.18) | 2c, 5b | GCV-18, GCV-21 |
| Twentieth review (2026-11-29), R20-1 … R20-3, entered in the later checklists: the ECSIM routing contract and the gather order of the injection; the two-event test of the oracle's moment accumulation; Phase 5: the terminal-state check before the pair is built, with its typed D4 outcome before row 12, GCV-21 (vii) | corrected (`PHASE2_DESIGN.md` §18.19) | 2c, 5b | GCV-18, GCV-21 |
| Twenty-first review (2026-11-30), R21-1 … R21-4, entered in the later checklists: the folded field in the GCV-18 (a′) references with a deterministic strip check; the (d) moment test in v∥/v_t; Phase 5: the terminal check on the kernel status only, the corrected reason for the typed error, a positive control and the driver's conversion call in GCV-21 (vii) | corrected (`PHASE2_DESIGN.md` §18.20) | 2c, 5b | GCV-18, GCV-21 |
| Twenty-second review (2026-11-30), R22-1 … R22-3, entered in the later checklists: the opposite value offsets at the two (a′) walls; the D32 window of the fixture from the folded inlet; Phase 5: hard validity (finite terminal fields, kernel status, finite outputs) before feasibility and routing, with a polarization-OFF non-finite-E control in GCV-21 (vii) | corrected (`PHASE2_DESIGN.md` §18.21) | 2c, 5b | GCV-18, GCV-21 |
| Twenty-third review (2026-11-30), R23-1 … R23-5, entered in the later checklists: the first-deposit validity check of the injection endpoint and GCV-18 (e); the (a′) drift criterion at declared interior points; the parity of the drift-law correction; Phase 5: feasibility on the signed v⊥c² before ρ_c or a child, and the D31 quantities in both polarization modes | corrected (`PHASE2_DESIGN.md` §18.22) | 2c, 5b | GCV-18, GCV-21 |
| Twenty-fourth review (2026-11-30), R24-1 … R24-5, entered in the later checklists: the order of the injection endpoint checks; case (e) through the production callback; the D32 quantity maximized over the whole folded face; Phase 5: a flagged push in the infeasible-pair control, and the persistent marker identifier for the gyrophase draw (open, to specify before the Phase-5 freeze) | corrected (`PHASE2_DESIGN.md` §18.23) | 2c, 5b | GCV-18, GCV-21 |
| Twenty-fifth review (2026-11-30), R25-1 … R25-4, entered in the later checklists: remote injection endpoints validated with the owner's fields; the matched precedence pair; Phase 5: the gyrophase draw across restart with known generator outputs, and "half weight" defined through the deposited weight, GCV-21 (viii), (ix) | corrected (`PHASE2_DESIGN.md` §18.24) | 1.3, 2c, 5b | GCV-18, GCV-21 |
| Fourth decision record (2026-11-30): D36 (owner-side final validation of routable-remote injection endpoints) and D37 (one persistent 64-bit marker identifier for the gyrophase key and the test tag, amending D35) | accepted (`PHASE2_DESIGN.md` §13) | 1.3, 2c, 5b | G-2c, GCV-18, GCV-21 |
| G-2b and initial G-2c approvals (2026-11-30): tangent-projected lag, revised planar GCV-17 fixture, and D33 restricted initially to static matching fields and homogeneous FD/B0 | accepted (`PHASE2_DESIGN.md` §13) | 2b, 2c | GCV-17, GCV-18 |
| Linked SLAB-EQ development (2026-11-30). Periodic S₂ GC now binds the electric RHS operands to the physical block's half-open corner. The equal-speed two-stream load also exposed a longitudinal instability. | RHS correction verified in SI and NORM. The formal quiet load needs a specified, stability-checked parallel distribution with its required pressure moment. | 2a, 2g | SLAB-EQ, GCV-10 G, GCV-12 |
| Twenty-sixth review (2026-11-30), R26-1 … R26-4, on the fourth record; the reviewer edited the design directly and the edits were verified and kept: remote attempts always forwarded and decided on the owner; the absolute inlet rate; the deposited weight and the two energy records; the D37 identifier encoding and a field-specific restart check | corrected (`PHASE2_DESIGN.md` §18.25) | 1.3, 2c, 5b | G-2c, GCV-18, GCV-21 |
| Twenty-seventh review (2026-11-30), R27-1 … R27-7; the reviewer edited the design and this roadmap directly and the edits were verified and kept: the full D33 face velocity in the coupled inlet case; the \|n̂·b\| factor of the absolute rate; tracking on owner acceptance; restart descriptors for the D36 storage as well as D37; the inlet pre-step contact stage (WI-8); the entry-time convention; one M1_inj limit | corrected (`PHASE2_DESIGN.md` §18.26) | 2c, 5b | G-2c, GCV-18, GCV-23 |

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
- The compact composed curl is exact in the uniform periodic interior at corrCoeff = 0. The plasma mass in A.3 is lumped. Neither this approximation nor the eigenvalue spread of a non-normal operator determines iteration counts on a production loading.
