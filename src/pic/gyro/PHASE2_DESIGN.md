# Phase 2 design: discrete consistency of the GC μ|B| coupling and the remaining Phase-1 limitations

| Item | Value |
|---|---|
| Date | 2026-11-29 |
| Status | **Design document; decisions D19–D27 accepted by the user on 2026-11-29** (§13). Phase 2 has not started; it starts on the user's go-ahead after Phase 1c. This document changes no production code, test or threshold. Every acceptance rule below is a **proposal**, frozen in the README of its test before that test's first run (AGENTS.md). The roadmap edits of §14 that follow from the accepted decisions were applied to `PHASES_2_5_ROADMAP.md` on 2026-11-29. **Revised the same day after a second external review of this plan** (review of SHA-256 741e4338…): seven findings, all confirmed by code reading or by new checks, corrected in §3, §4.8, §5.5, §5.8.1, §7.3, §8, §9, §10 (record: §18). No accepted decision changes |
| Parents | `PHASES_2_5_ROADMAP.md` §0–§2, §7, §8 (the authoritative Phase-2 list); `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` (F1–F22, §5, §6, §9, §15–17); `PHASE1_DESIGN.md`; `PHASE1B_SOLVER_DESIGN.md`; `GCV06_V4_PLAN.md`; external review of Phase 1, 2026-11-29 (`test_output/gc_pic/phase1-review-20261129/`: F23–F26, the E^n probe `old_e_probe.*`) |
| Assumed before Phase 2 (Phase 1c, being implemented by the lead) | F23 (B through the stencil's cell pointers in `ProcessCell`), F24 + F7 completion (particle energy counted once; with polarization ON W_gc = ½mv∥² + μ\|B\| + ½m\|v_E\|²), F26 (first-contact segment–sphere absorption in the GC push, Boris, Lapenta2017 and the registered-sphere helper; absorption of a GC marker whose predictor X* enters the body), corrected wording of the GCV-06 "solver ≤ 12 %" statement (a scale comparison, not a bound) |
| Source read for this design | HEAD `e5a1d57` plus the working tree. SHA-256 at the time of reading: `pic_field_solver_ecsim.cpp` 38383ab6…, `gyro/gyro_mover.cpp` a0b8bd6d… (already contains the 1c F26 edits), `gyro/gc_implicit_response.h` 20001189…, `pic_mover_boris.cpp` 9aa24a3d…, `ecsim/get_stencil.cpp` 4dd6e400…, `pic_time_step.cpp` 6211e90e…, `pic.cpp` 59081e4b…, `pic_interpolation_routines.cpp` ce318bed…, `pic_deposition_kernels.h` 04d0ca4e…, `ecsim/halo_sync.cpp` 23b7f745…, `ecsim/boundary_row.h` 537d6a8a…. "l. N" below refers to these versions. Phase 1c is still editing several of these files, so an implementer re-anchors every reference by its function name |
| Numerical support | `proposal_checks/phase2_checks/`: 5 scripts, their outputs, `SHA256SUMS`, `env.txt` (Appendix A). They are **replica/model checks, not production evidence** |
| Labels | GCV-xx are provisional and unregistered; they are not srcMoon U/I IDs. The labels of the roadmap are used. Two new labels are proposed where the roadmap has none: **GCV-22** (determinism of the GC path, §6.3) and **GCV-23** (absorbing-body accounting, §10.2) |
| Rule | Anything not established is marked **open item (O-n)** or **user decision (D-n)**. Durations are planning estimates. Every a-priori bound must be ≤ threshold/10 (the project support rule); otherwise the item is ERROR "not decidable", declared before the run |

---

## 0. Summary

**What Phase 2 is.** The roadmap (§1.1) defines Phase 2 as "discrete consistency of the μ|B| coupling and the remaining Phase-1 limitations". Its items are 2a (adjoint magnetization/∇|B| pair, D7, F11), 2b (the −(m v∥/q)∂_t b term of E*, D6), 2c (GC injection, D14), 2d (non-periodic boundaries, D15), 2e (units cleanup: F15, D2, F20, F21, F13; F19), 2f (performance of the GC path), and the gates GCV-01 (re-run), GCV-02, GCV-10, GCV-12, GCV-17, GCV-18, GCV-19 (roadmap §2g, §8). This document designs all of them as eight work items (WI-1 … WI-8, §2).

**First work item (WI-1, D15).** The GC push rebuilds E^n = (E^{n+θ} − θE^{n+1})/(1−θ) (`gyro_mover.cpp` l.1012–1024, and at X* l.1154–1158). The replica reproduces the reviewer's probe to 16 significant digits (2.4e-4 relative current mismatch at θ = 1−10⁻¹², `phase2_checks/en_snapshot_check.out.txt` Part A) and shows that boundary callbacks between the deposit and the push shift the rebuilt E^n by d₀ − θd₁/(1−θ) (Part C). WI-1 replaces the rebuild by a **snapshot of E^n taken where the deposit reads it** (the start of `UpdateJMassMatrix`, not "before `UpdateE`" as the roadmap says), read by the deposit and by the push, allocated only in GC builds. It removes the θ < 1 restriction (kernel, push and the K1 case) and is gated by GCV-19.

**Findings that change the roadmap's Phase-2 plan.** All are a-priori statements (replica or algebra) made before any Phase-2 run:

| # | Finding | Evidence | Consequence |
|---|---|---|---|
| P2-F1 | The roadmap's recommended option D/a (exact derivative of the trilinear B interpolant) is only **first-order accurate point-wise**; the frozen GCV-04 criteria (c) C3, (d1) all items and (d2) all items **fail a priori** with it. The quadratic B-spline pair S₂ (roadmap option b) passes every replayed GCV-04 group | `gc_bm_pair_accuracy.out.txt` Parts A–C; `gcv04_replica_options.out.txt` (the GCV-04 replica, imported read-only; its Phase-1 operator reproduces the GCV-04 README numbers to 4 digits) | D7 must be re-decided (**D19**); recommendation S₂ |
| P2-F2 | The Phase-1 gradient (half-cell centred differences) is **not the gradient of any one scalar** (non-zero circulation), so it cannot be made energy-consistent by pairing it with a centre deposit | `gc_bm_pair_accuracy.out.txt` Part D | supports D19 |
| P2-F3 | Any centre deposit of M with the ECSIM face-averaged curl (S₁ or S₂) reproduces the GCV-01 interior value exactly but **spreads the periodic sawtooth sheet** over its neighbour nodes: the frozen per-node GCV-01 criteria fail a priori at 3 nodes | `gc_bm_pair_accuracy.out.txt` Part E (exact rationals) | GCV-01 needs a v2 definition with an oracle of the new composition (**D20**); the roadmap's "as frozen" is not achievable |
| P2-F4 | Adding −(m v∥/q)∂_t b to E* adds the particle-energy source −m v∥ ∂_t b·Ẋ, which the Phase-1 field sources do not return to the field; the **moving magnetization** M_v = (m v∥/\|B\|)(I − bb)Ẋ (the B-variation of the m v∥ b·Ẋ term of the GC Lagrangian) closes the balance exactly | `dbdt_energy_identity.out.txt` I-a, I-b, I-c | 2b needs M_v, or it degrades the continuous energy balance (**D22**) |
| P2-F5 | The semi-implicit betatron remainder μ(\|B^n+ΔB\| − \|B^n\| − b^n·ΔB) is **non-negative every step** (secular, O(Δt) per unit time), and the linear polarization model does not conserve ½m\|v_E\|² when \|B\| or b change (a model defect independent of Δt) | `gcv10_channels_check.out.txt` | the roadmap's GCV-10 criterion "total \|ΔW/W\| per unit time converges with order ≥ 1.8" is not supported a priori; GCV-10 is redesigned as a channel closure (**D27**) |
| P2-F6 | Injection runs before the field solve of the step (`pic.cpp` l.177 vs l.264). A partial GC push at injection time (roadmap option D14-ii) would read E^{n−1+θ} and B^{n−1} | code reading | D14 re-decided (**D26**); recommended: inject just before the deposit (option iv, §9.2) |
| P2-F7 | At Neumann faces the interior rows use E^n_b instead of E^{n+θ}_b (columns of boundary corners are compacted out, `get_stencil.cpp` l.1249, while the RHS samples M E^n at all 27 neighbours, l.789–843); `setE_half_BC` may change E^{n+θ} after the solve (`ECSIM::TimeStep` l.7037, l.~7058) | code reading; pre-existing, also for full-orbit species | measured by GCV-19 (S1, formerly R1), decision **D23** |
| P2-F8 | A centre-deposited M needs a declared **boundary model at non-periodic faces**; without it the missing outside plasma produces a spurious magnetization current at the first interior corner row | replica `gc_bm_pair_accuracy.out.txt` Part F (§5.4) | decision **D25**; recommended even extension (stencil fold) |

**Second review of this plan (2026-11-29, §18).** Seven findings, all confirmed:
- the GCV-10 G channel and R_disp used the full V̄ where the identity holds for V̄ − v_pol;
- R_db had the wrong sign and no unit conversion;
- R_disp is first order for the declared staggered functional, not second;
- GCV-19 could pass with solve and push fields that differ, B^n callbacks were not covered, and the push side lacked the ion current;
- the J_M pass would add several times at shared corner objects;
- GCV-13 A's NORM presets represent different physical c, and K1 v2 mixed the kernel's algebraic θ domain with the supported range;
- the GC flux weight is joint in v∥ and μ, and the polarization charge may double count the displacement the markers already carry;
- the GCV-23 oracle needed the attempted segments and stages.

Each is corrected in place; no accepted decision changes.

**What stays bit-identical by default.** Builds without `_PIC_GYROKINETIC_MODEL_MODE_` (all 24 nightly ECSIM tests; the Phase-1 preprocessed-source comparison showed the GC code compiled out there, proposal §15.3) are unchanged by construction: every Phase-2 change is compiled only with the GC model. In GC builds, WI-1 keeps every polarization-OFF result and the GCV-04 trajectories bitwise unchanged (§3.6); the later items change GC results by design and are re-gated with unchanged criteria.

**Effect on Phase 3.** Phase 2 changes the discrete operator that sets the GCV-06 round-off floor (E^n bits in the push, a 27-centre B interpolant with new summation order, a new M deposit and halo, ∂_t b terms, cell caching). **The GCV-06 v4 calibration (`GCV06_V4_PLAN.md` §6–7) must use the post-Phase-2 source** (§12).

**Effort.** 19–28 agent-days in total (§2.3). **Decisions D19–D27 were accepted by the user on 2026-11-29** (§13). Still open: D2, F20, the P-15 outcome and the guard-list row.

---

## 1. Starting point, constraints, conventions

### 1.1 State assumed at the start of Phase 2
- Phase 1 and 1b closed by the user (2026-11-28); GC + ECSIM is EXPERIMENTAL; the D1 guard stays (roadmap §1.4).
- Phase 1c done and gated (assumption of this design; the lead implements it now):
  - **F23.** `ProcessCell` reads B^n through `MagneticFieldStencil.cell[iStencil]` (already in the tree, `pic_field_solver_ecsim.cpp` l.2229, AVX l.3068). Phase-2 code that deposits into or reads from centre nodes must follow the same rule: never index a block-local array with a stencil `LocalCellID` (the same defect pattern exists in `ComputeNetCharge`, l.5513; §12).
  - **F24/F7.** The particle energy is counted once per cell (today `ParticleEnergyTable[...] += CellData->ParticleEnergy` at l.3823, 4185, 4556). With polarization ON, W_gc = ½mv∥² + μ|B| + ½m|v_E|² (proposal §5.4). This closes F19 as well (roadmap 2e, §8); see §4.5.
  - **F26.** First contact of the GC transport segment and of the predictor half-step with the body sphere (`gyro_mover.cpp` `GCImplicitBodyContact` l.870–920, predictor l.1091–1100, transport l.1207+; `PIC::Mover::SphereContactPoint`; Boris and Lapenta2017 in `pic_mover_boris.cpp` l.153–188). Phase 2 adds the accounting (§10).
- **Constraint C-AMR (from the review, not confirmed by a run).** The lead found no refinement-jump handling in the ECSIM field operator (`srcInterface/LinearSystemCornerNode.h`, `src/pic/ecsim/`), so ECSIM on meshes with refinement jumps appears to be unsupported as a whole. Phase 2 does not design AMR-ECSIM; the roadmap does not place it in Phase 2. Consequences recorded here:
  - every Phase-2 GC feature is defined on uniform-resolution meshes only and stops with a typed error otherwise (§5.5);
  - the AMR case of GCV-02 (roadmap §2g) is **SKIPPED — capability unavailable**;
  - ECSIM on refined meshes is a prerequisite of the Moon and Enceladus applications (Phase 6) that no phase of the roadmap owns yet (proposed roadmap edit E-11, §14).
- **Configuration envelope of Phase 2:** non-AVX host `ProcessCell`, no CUDA (both already stop for GC species), `_PIC_FIELD_SOLVER_B_MODE_` = CENTER_BASED (the L1 functions require it, l.8590), NORM and SI builds, MPI and the MPI-multithread mover variant.

### 1.2 Time levels and call order (authoritative for this design)

The ECSIM staggering of Phase 1 is unchanged: E, B, v, v∥ at integer levels, X (ions x) at half-integer levels, E^{n+θ} from the solve (`PHASE1_DESIGN.md` §1).

| Order | Call (file l.) | Reads | Writes |
|---|---|---|---|
| 1 | `PIC::TimeStep` → `ParticleInjectionBC` (`pic.cpp` l.177; injection with `_PIC_INIT_PARTICLE_MODE__MOVE_` calls `DispatchParticleMover(ptr, Δt·rnd, node)`, `pic_pbuffer.cpp` l.1174–1178) | E^n (`CurrentEOffset`), E^{n−1+θ} (`OffsetE_HalfTimeStep`), B^n (`CurrentBOffset`), B^{n−1} (`PrevBOffset`) | new markers |
| 2 | `ExecutionTrackFieldSolverECSIM` (`pic.cpp` l.264 → `pic_time_step.cpp` l.519): periodic particle exchange, `UpdateGhostBlockData` (l.531) | | ghost copies |
| 3 | `ECSIM::TimeStep` (`pic_field_solver_ecsim.cpp` l.6949): first call only, `UpdateJMassMatrix` + `BuildMatrix` (l.6959/6974 FLUID, l.6980/6982 standalone) | | Ĵ, M |
| 4 | non-periodic: `setB_center_BC`, `setB_corner_BC`, **`setE_curr_BC`** (l.6989–6991) | | **E^n at boundary corners, after the deposit read E^n** |
| 5 | mesh changed: `BuildMatrix`, `UpdateJMassMatrix` (l.6997–6998) | | Ĵ, M |
| 6 | `UpdateRhs` (l.7011), `UpdateMatrixNonZeroCoefficients`, `SolveFieldLinearSystem` (l.7030) → `ProcessFinalSolution` (l.7276) | E^n, B^n, Ĵ, M | E^{n+θ} = E^n + x/E_conv |
| 7 | **`setE_half_BC`** (l.7037) | | **E^{n+θ} after the solve** |
| 8 | `UpdateB` (l.5906; swap l.6444), `setB_center_BC`, B exchange, `setB_corner_BC`, **`setE_half_BC`** again (l.~7058) | E^{n+θ}, B^n | B^{n+1}; after the swap `CurrentBOffset` → B^{n+1}, `PrevBOffset` → B^n |
| 9 | `UpdateE` (l.6655; store l.6728), `SyncE`; **`setE_curr_BC`** (l.7064) | E^{n+θ}, E^n | E^{n+1} in `CurrentEOffset` |
| 10 | `MoveParticles` (`pic_time_step.cpp` l.570) → `DispatchParticleMover` (`pic_mover.cpp` l.449) → `Mover_ECSIM_Implicit` | B^n (`PrevBOffset`), E^{n+θ}, E^{n+1} (rebuild of E^n) | X^{n+3/2}, v∥^{n+1} |
| 11 | `ExchangeParticleData` (l.593), `setParticle_BC`, `divECorrection` (l.604–610), periodic particle exchange | | |
| 12 | **deposit** `UpdateJMassMatrix` (l.634) → `ProcessCell` | B^{n+1} (`CurrentBOffset`), **E^{n+1} (`CurrentEOffset`)**, X^{n+3/2}, v∥^{n+1}, μ | Ĵ, M for step n+1 |
| 13 | `ProcessBlockBoundaryNodes` (l.667) | | |

The callbacks of rows 4, 7, 8 and 9 are application functions (`fUserDefinedFieldBC`, `pic.h` l.10870; example `test/srcCDAP/main.cpp` l.1792–1798). Nothing in the ECSIM contract says that they are idempotent or that they act on ghost copies.

### 1.3 Units (both code modes)
- **Code units** (kernel, movers, stored fields): NORM = normalized (`picunits::si2no_*` with `PIC::Units::Factors`); SI = C, kg, m, s, V/m, T, J/T.
- **Solver units** (Gaussian, inside `ProcessCell`, the RHS and the matrix): NORM = code units with c = `LightSpeed` = 1 and all conversion factors 1; SI = cgs-Gaussian with `length_conv` = 1e2, `B_conv` = 1e4, `E_conv` = 1e6/c_cgs, `charge_conv` = 0.1 c_cgs, `mass_conv` = 1e3, c_cgs = `LightSpeed` (l.199–224), μ_G = μ·mass_conv·length_conv²/B_conv = 1e3 μ_SI [erg/G] (l.2368).
- **Frame and time.** All equations are written in the Cartesian mesh frame of the simulation (inertial; Phase 2 introduces no frame transformation). Time levels: t^n = nΔt; E, B, v, v∥ at integer levels; X at half-integer levels; E^{n+θ} = (1−θ)E^n + θE^{n+1}.
- Every equation below states its unit set. "q_G, m_G" denote the Gaussian charge and mass times the statistical weight (`chargeQ`, `mass` in `ProcessCell`); "q, m" the code-unit charge and mass of one particle (`GetSpeciesMassCharge`, `gyro_mover.cpp` l.163).

### 1.4 Conventions common to every Phase-2 test card
- Production entry points only, through thin drivers in `test/` (pattern of `test/srcGCOrbits`, `test/srcGCUniformOscillation`); no test-only physics.
- Builds: NORM and SI; np 1 and np 4 where decomposition matters; `OMP_NUM_THREADS=1` unless the card says otherwise.
- Artifacts: `test_output/gc_pic/<label>/<UTC>/` with stdout/stderr, `result.json`, `run_manifest.json` (source revision and diff hashes, build flags, compiler, MPI/OpenMP layout, θ, Δt, Δx, c_sim, seeds, solver settings), input snapshot, executable SHA-256, science metrics. Prior results are never overwritten.
- Status semantics (AGENTS.md): PASS, FAIL, ERROR (build/run/infrastructure/integrity, or an a-priori bound above threshold/10: "not decidable"), SKIPPED (predecessor not PASS, or capability unavailable).
- **Null runs.** A zero-amplitude run of an exactly static fixture gives exactly 0 (`GCV06_V4_PLAN.md` §2.3); it is a structural check, never a round-off floor. Every round-off threshold below is supported by a forward-error bound computed a priori from the fixture magnitudes (and re-evaluated in-run from stored magnitudes, never from the measured error).
- Required external data: none (all oracles are analytical or independent numerical references); data hashes: n/a.
- Each card is registered in the nightly Table only after its first PASS (D13).

---

## 2. Work items, order, dependencies, effort

### 2.1 Work items

| WI | Roadmap item | Content | Gates |
|---|---|---|---|
| WI-1 | 2d (D15) | E^n deposit snapshot; θ ≤ 1 allowed; boundary-consistency measurement | GCV-19, K1 v2, GCV-04 (bit identity), GCV-03/05 re-run |
| WI-2 | 2e | single charge/mass/μ conversion (F15); D2 implementation; F20, F21, F13; F19 closure check | GCV-13 part A, `CORE-UNITS-001` extension, 24-test regression |
| WI-3 | 2a (D7 → D19) | S₂ B/M pair: GC B interpolant and exact gradient, centre M deposit pass, halo, J_M = cC₂M, removal of option E for GC | GCV-02, GCV-01 v2, GCV-04 re-run, GCV-03/05 re-run |
| WI-4 | 2f | per-cell stencil caching; thread-safety audit; profiling | GCV-22 (new), profiling report |
| WI-5 | 2b (D6 → D22) | ∂_t b route A with the moving magnetization M_v (opt-in) | derivation gate G-2b, GCV-17 |
| WI-6 | GCV-10, GCV-12 | energy-channel closure; diamagnetic slab | GCV-10, GCV-12 |
| WI-7 | 2c (D14 → D26) | GC injection just before the deposit (option iv); sampler; GC flux derivation | derivation gate G-2c, GCV-18 |
| WI-8 | 2d (rest) | absorbing-body accounting (builds on F26); M boundary model (D25); field-BC consistency diagnostic (D23); open boundaries recorded | GCV-23 (new), GCV-19 S1 (formerly R1) |

### 2.2 Order and dependencies

```
Phase 1c gated (F23–F26)
 └─► WI-1 D15 snapshot ─► K1 v2, GCV-19, GCV-04 (bit identity), GCV-03/05 re-run
      ├─► WI-2 units (F15, F20, F21, F13) ─► GCV-13 A ──────────────────────────┐
      ├─► WI-3 S₂ pair (needs D19, D20, D25) ─► GCV-02, GCV-01 v2, GCV-04, GCV-03/05
      │      ├─► WI-4 caching/thread audit ─► GCV-22                             │
      │      ├─► WI-6a GCV-10 (∂_t b OFF), GCV-12                                │
      │      └─► WI-5 ∂_t b + M_v (needs D22, derivation G-2b) ─► GCV-17 ─► WI-6b GCV-10 (∂_t b ON)
      ├─► WI-8 accounting/diagnostics (parallel to WI-3) ─► GCV-23, GCV-19 S1
      └─► WI-7 injection (needs D26, G-2c, D25, WI-3) ─► GCV-18
 Phase 3 starts on the gated Phase-2 source (GCV-06 v4 calibration on that source)
```

Why this order: WI-1 is first by user direction and because every later GC test with polarization compares deposit and push currents; WI-2 before WI-3 because the new M deposit and the injection use the conversion function; WI-3 before WI-5 and WI-7 because M_v and the injected markers' magnetization use the WI-3 deposit pass; GCV-10 needs WI-3 (exact betatron channel).

### 2.3 Effort (planning estimates, agent-days, including tests)

| WI | Estimate | Main cost |
|---|---|---|
| WI-1 | 1.5–2.5 | GCV-19 driver and oracle; K1 v2 |
| WI-2 | 1–2 | bitwise pre-check of the conversions in the nightly configurations |
| WI-3 | 4–6 | deposit pass and halo; GCV-02; GCV-01 v2 oracle; GCV-04 addendum and re-run |
| WI-4 | 1–2 | caching; GCV-22 |
| WI-5 | 3–4 | derivation G-2b; particle slot; GCV-17 oracle |
| WI-6 | 4–5 | GCV-10 adapters and channel algebra; GCV-12 with the full-orbit reference |
| WI-7 | 3–4 | derivation G-2c; injection callback and sampler; GCV-18 |
| WI-8 | 1–2 | accounting record; GCV-23 |
| Total | 19–28 | |

---

## 3. WI-1 (first): E^n at the GC push — deposit snapshot (D15), θ ≤ 1, boundary consistency

### 3.1 Problem

**Where E^n enters.** With polarization ON the GC response contains the explicit part −P E^n of V̂ (`PHASE1_DESIGN.md` §2.3; kernel l.159–162):

```
V_bar(E) = V_hat + A E ,   V_hat = p_hat h - (mu/q)(grad|B| x b)/B*par - P E^n ,   A = h a^T + X_b/B*par + P
P = (m/(q |B|^2 theta dt)) (I - b b)                                   [code units; NORM and SI]
```

The deposit of step n−1 (row 12 of §1.2) evaluates it with E^n_dep = the corner field `CurrentEOffset` interpolated at X^{n+1/2} (`ProcessCell` l.2520). The push of step n (row 10) needs the same E^n_dep for J_push = J_solve. Phase 1 rebuilds it (`gyro_mover.cpp` l.1012–1024 at X^{n+1/2}, l.1154–1158 at X*):

```
E^n_rec = (E^{n+theta} - theta E^{n+1}) / (1 - theta),     E^{n+1} = (E^{n+theta} - (1-theta) E^n_rhs)/theta   (UpdateE l.6724–6726)
```

**Defect 1 — round-off growing like 1/(1−θ).** In floating point,

```
|E^n_rec - E^n|_component <= c_rec u (|E^{n+theta}| + theta |E^{n+1}| + (1-theta)|E^n|) / (1-theta),   c_rec = 4,  u = 2^-53
|V_push - V_dep| / |V_bar| <= |cp| |dE^n| / |V_bar|,   cp = m/(q |B|^2 theta dt)
```

The replica (`en_snapshot_check.out.txt` Part A) reproduces the reviewer's C++ probe to 16 significant digits (5.45066e-8 at θ = 1−10⁻⁸, 2.43766e-4 at θ = 1−10⁻¹², 0 at θ = 0.5 and 0.99 for the probe's inputs). Part B (2000 random states per θ) shows the bound holds with no violation and that the median mismatch grows from 1e-16 (θ = 0.6) to 6.5e-5 (θ = 1−10⁻¹²).

**Defect 2 — boundary callbacks between deposit and push.** Let d₀ be the change of E^n made by `setE_curr_BC` at the start of the step (row 4, after the deposit read E^n), and d₁ the change of E^{n+1} made by `setE_curr_BC` after `UpdateE` (row 9). Then exactly (Part C, rational arithmetic)

```
E^n_rec - E^n_dep = d0 - theta d1/(1 - theta)
```

So a non-idempotent or time-dependent boundary condition shifts the polarization current of every marker whose stencil touches a modified corner by q w P (d₀ − θd₁/(1−θ)) W_c — a deposit/push inconsistency that the roadmap's "copy at the start of `ECSIM::TimeStep`" would **not** remove, because row 4 runs after the deposit but before that copy point.

**Defect 3 — pre-existing, not specific to GC.** `setE_half_BC` (rows 7, 8) can change E^{n+θ} after the solve. The push (GC and full orbit) then uses an E^{n+θ} different from the one the solve assumed in J̄ = Ĵ + M E^{n+θ}. This is a property of the field-BC callbacks; WI-1 measures it (GCV-19 S1) and D23 decides (§3.9).

### 3.2 Equations after WI-1

Time levels and units unchanged (code units, NORM and SI). The only change is the source of E^n:

```
E^n_snap(c) := E_c (CurrentEOffset) copied at the start of UpdateJMassMatrix, every corner c on the rank    [code units]
deposit  (end of step n-1):  V_hat uses E^n_snap(X^{n+1/2})                (trilinear corner interpolant, GetGCElectricField)
push     (step n):           V_hat uses E^n_snap(X^{n+1/2}) and E^n_snap(X*) for the R1 transport velocity
polarization:  v_pol = P (E^{n+theta} - E^n_snap),   P = (m/(q|B|^2 theta dt))(I - bb),   0 < theta <= 1
```

The push evaluates `ComputeImplicitResponse` with the same X, the same L1 functions, the same v∥^n and μ, and now the same E^n bits. So the push reproduces the response that the deposit stored, J_push(E) = Ĵ + M E for the E^{n+θ} that the push reads, per marker up to the summation order of the corner sums. This holds for every θ and every behaviour of the **E** callbacks, provided B^n is not changed between the deposit and the push (below). This **snapshot consistency** is what WI-1 guarantees and what GCV-19 gates (M1).

Two things are **not** guaranteed by the snapshot (second review, §18 R2-3; code reading of `ECSIM::TimeStep`):
- **B^n.** `setB_center_BC` and `setB_corner_BC` run at the start of `ECSIM::TimeStep` (row 4), after the deposit of step n−1 read B^n from `CurrentBOffset`. The push reads the same memory after the swap (`PrevBOffset`), now holding the post-callback values. A callback that changes B^n at a centre in a marker's stencil gives that marker a response different from the stored one.
- **The solve's field.** `setE_half_BC` (rows 7, 8) can change E^{n+θ} after the solve. The push then reads a field that the linear system did not solve for (§3.1 defect 3, P2-F7).

Both are boundary-callback effects. They act on full-orbit species as well. They are measured by GCV-19 and handled under D23 (§3.9), not by WI-1. Physically WI-1 changes nothing: E^n is the field at t^n that the deposit used, and the polarization current is the θ-centred (E^{n+1} − E^n)/Δt term of `PHASE1_DESIGN.md` §2.2.

**θ = 1.** E^{n+1} = E^{n+θ} (UpdateE with θ = 1), P = m/(q|B|²Δt), backward-Euler field update. The scheme is then dissipative; it is an allowed declared option, not a production default. ECSIM's own θ handling is unchanged; GC builds add the range guard of §3.3.

### 3.3 Algorithm

**Storage.** A third corner E level, 3 doubles per corner node, appended at the end of the ECSIM corner associated data in `ECSIM::Init` (l.437–565, after the species data and the corner-B block), **only when `_PIC_GYROKINETIC_MODEL_MODE_` is ON**. New offset `ECSIM::OffsetE_DepositSnapshot` (bytes relative to `ElectricField.RelativeOffset`, like `OffsetB_corner`). All existing offsets and indices are unchanged, so no existing arithmetic moves.

**Capture.** New production function `ECSIM::CaptureDepositElectricField()`:
- copies `CurrentEOffset` → `OffsetE_DepositSnapshot` for every corner node returned non-NULL by `GetCornerNode` (ghost layer included) of every allocated block on the rank: local blocks, MPI boundary-layer blocks and periodic ghost blocks;
- serial loop (a parallel loop would write shared corner nodes from two threads, a data race even with equal values);
- called as the first action of `UpdateJMassMatrix` after the D1 guard (l.3727–3740), before any `ProcessCell`, in every variant of that function; skipped when no species is a GC species (pure cost saving; results identical either way);
- also callable by drivers that prescribe fields without a deposit (GCV-04, GCV-17).

Because nothing writes `CurrentEOffset` during `UpdateJMassMatrix` in standalone runs, the snapshot equals, bit for bit, what the deposit reads (FLUID-coupler mode calls `fix_plasma_node_boundary` at the end of `UpdateJMassMatrix`; whether it touches E is open item O-11). Rows 3 and 5 of §1.2 (first call, mesh change) call `UpdateJMassMatrix` and therefore re-capture, consistent with their deposit. A restart re-enters through the first call (row 3) and re-captures.

**Readers.**
1. `ProcessCell` GC branch: `GetGCElectricField(gc_En, xInit, node, OffsetE_DepositSnapshot)` (l.2520).
2. `Mover_ECSIM_Implicit` at X^{n+1/2}: `GetGCElectricField(En, xInit, startNode, OffsetE_DepositSnapshot)`; the rebuild and the θ < 1 exit (l.1012–1024) are removed.
3. `Mover_ECSIM_Implicit` at X*: the same (l.1154–1158).
4. `GetGCElectricField` accepts the new offset (whitelist l.8646–8650).

**Kernel contract.** `gc_implicit_response.h` l.118 becomes `if (polarization && En==nullptr) return Status::InvalidArgument;` (θ > 0 and finite are still required, l.115–117); the comment at l.56 is updated. No other kernel line changes, so K1's identities are unaffected.

**Two θ domains (second review, §18 R2-5).** They are kept apart explicitly:
- **Kernel algebraic domain:** θ > 0 and finite. The response formulas are well defined there, with or without polarization; the kernel checks only this.
- **Supported solver range:** 0 < θ ≤ 1, the range stated in §3.2. θ = 1 is the endpoint approved by D21. ECSIM itself does not check θ: `ECSIM::theta` is a plain global (default 0.5, `pic_field_solver_ecsim.cpp` l.201) with no validation anywhere. So WI-1 adds a production guard in GC builds only: a typed exit "theta outside the supported range 0 < theta <= 1" at the first `UpdateJMassMatrix` and in `Mover_ECSIM_Implicit` when a GC species exists. Full-orbit builds are unchanged, and the default θ = 0.5 is unaffected.

**K1 v2 (CORE-GYRO-IMPLICIT-RESPONSE-001).** Today the typed-rejection case `test_gc_implicit_response.cpp` l.1219–1223 asserts InvalidArgument for θ ∈ {1, nextafter(1,2), 2} with polarization ("E^n reconstruction needs theta < 1"); its description string (l.1178) says the same. After WI-1 the case is split:
- **θ = 1** with polarization returns Success. This is the approved endpoint (D21), and the identities are checked there.
- **θ ∈ {nextafter(1,2), 2}** return Success as **kernel-algebra cases only**. The K1 README states that they are outside the supported range and are not a supported configuration.
- The uniform-B formula case (l.906–937) draws θ in [0.5, 1] instead of [0.5, 0.95]; it stays inside the supported range.
- The rejection of θ > 1 in a run is production wiring, not kernel algebra. It is checked by a GCV-19 negative control: a GC run with θ = nextafter(1,2) must stop with the typed exit.

This is a **contract change caused by removing the reconstruction, not by a test result**. It is declared in the K1 README before the run (**D21**). All other K1 cases and thresholds are unchanged.

**Diagnostic hooks for the test adapters (D24).** GCV-19, GCV-10 and GCV-23 need the push's V̄ at X^{n+1/2}, which the push does not commit (it commits V_t(X*)). GCV-23 also needs the segments that the contact test actually examined (second review, §18 R2-7). Two read-only hooks, default `nullptr`:

```cpp
namespace PIC { namespace GYROKINETIC { namespace Implicit { namespace Diagnostics {
  // (1) Called by Mover_ECSIM_Implicit after V_bar is evaluated at X^{n+1/2}, before the predictor, the contact
  //     tests, transport and relocation (so it is also called for markers absorbed later in the same push).
  //     Code units.  Read-only.  nullptr (default): not called, no output changes.
  typedef void (*fPushRecord)(long int ptr,int spec,const double X[3],double vparN,double vparBar,
                              const double Vbar[3],const double EnUsed[3],const double Etheta[3]);
  extern fPushRecord PushRecord;

  // (2) Called by GCImplicitBodyContact for every segment it examines, before the outcome is acted on (before
  //     deletion).  stage: 0 = predictor X^{n+1/2} -> X*, 1 = transport X^{n+1/2} -> X^{n+3/2} (attempted end point).
  //     vSeg = the velocity that produced the segment (V' for the predictor, V_t(X*) for the transport).
  //     outcome: 0 = no contact, 1 = absorbed (xContact = the first-contact point).  Code units.  Read-only.
  typedef void (*fContactRecord)(long int ptr,int spec,int stage,const double xA[3],const double xB[3],
                                 const double vSeg[3],int outcome,const double xContact[3]);
  extern fContactRecord ContactRecord;
}}}}
```

A predictor contact ends the push, so for such a marker no transport record exists. The oracle applies the same stage order.

Alternative: a compile-time macro of the test build. A run-time hook keeps the tested object code identical to production; a macro keeps production free of the branch. Recommendation (accepted, D24): run-time hooks.

**Failure behaviour.** Unchanged typed exits (kernel status, non-finite fields, dt mismatch). New: `GetGCElectricField` with the snapshot offset before the first capture (detected by a run-level flag set by the first `CaptureDepositElectricField`) stops with a message naming the driver's responsibility.

**OpenMP/MPI.** The capture is local to the rank and needs no communication: per-marker consistency needs only that the deposit and the push of one marker run on the same rank, which holds (no MPI particle exchange runs between the deposit of step n−1, row 12, and the push of step n, row 10). Even a callback that leaves ghost copies stale (rows 4, 9) is then consistent, because the deposit and the push of the marker see the same stale bits.

### 3.4 Memory and cost
- +24 bytes per corner node in GC builds (the corner associated data already holds 9 + 243 doubles).
- One copy per corner per step; negligible against the deposit.

### 3.5 What changes in results
| Configuration | Expected effect |
|---|---|
| builds without the GC model (24 nightly tests) | none: compiled out. Verification: preprocessed `pic_field_solver_ecsim.cpp`, `gyro_mover.cpp` identical apart from `__LINE__`; 22/24 outputs byte-identical, 2 Periodic-BC `.pt` files excluded as before (roadmap §7.2) |
| GC builds, polarization OFF | bitwise unchanged: the kernel does not read E^n without polarization |
| GCV-04 (static E written to every level, θ = ½) | bitwise unchanged trajectories, provided the driver calls `CaptureDepositElectricField()` after writing the fields: at θ = ½ the rebuild (E − ½E)/½ = E is exact, and the snapshot is E (§3.6) |
| GCV-05/GCV-03, GCV-06 v3 information run, GCV-11 | changes at round-off: at θ = ½ the rebuild is not bitwise E^n in general. Re-run with unchanged definitions |
| θ ≥ 1 with polarization | was a stop; now runs |

### 3.6 Bit-identity argument for GCV-04
At θ = ½ with E^{n+θ} = E^{n+1} = E^n = E: E^{n+1} = fl(fl(E − fl(0.5E))/0.5) = E because fl(0.5E) = 0.5E, E − 0.5E = 0.5E exactly (Sterbenz) and division by 0.5 is exact (no underflow at these magnitudes). The rebuild gives E the same way. The snapshot is E. All kernel inputs are therefore identical bits.

### 3.7 Test card GCV-19 (roadmap label) — deposit/push consistency at non-periodic boundaries and θ near 1

| Field | Specification |
|---|---|
| ID / name | GCV-19, "GC polarization current: deposit/push consistency at Dirichlet/Neumann faces and θ → 1" |
| Purpose | (i) **WI-1 gate, snapshot consistency.** On the production path the push reproduces the stored response at the field it reads: J_push,c = Ĵ_c + E_conv Σ_d M_cd E^{n+θ,push}_d at every corner, including corners on and next to non-periodic faces. Required for θ ∈ {0.5, 0.9, 0.99, 1−10⁻⁸, 1}, with idempotent and with time-dependent **E** callbacks. (ii) **D23 measurement, solve consistency (reported, not gated).** The difference between the current the push produces and the current the linear system actually assembled and solved for. Its causes are `setE_half_BC` after the solve, the lagged Neumann columns (P2-F7) and B^n changed by `setB_*_BC` after the deposit (§3.2). Each is predicted from independent records |
| Production capability | E^n snapshot (WI-1); GC deposit (non-AVX `ProcessCell`); `Mover_ECSIM_Implicit`; Lapenta2017 (ion part); ECSIM boundary rows (`get_stencil.cpp` `boundary_short_circuit`, Dirichlet and Neumann); user field-BC callbacks; `UpdateB`/`UpdateE`; the D23-c record (§10.3); the WI-1 θ guard |
| Entry points | `PIC::TimeStep()`; `ECSIM::UpdateJMassMatrix()` before the first step (as GCV-05); driver-installed `setE_curr_BC`, `setE_half_BC`, `setB_center_BC`, `setB_corner_BC` (thin: they implement the declared BC model). The **pre-callback fields come from the production record of D23-c** (§10.3), not from the callbacks' own bookkeeping: E^{n+θ,solve} copied right after `SolveFieldLinearSystem`, before row 7; centre B^n copied at the start of `UpdateJMassMatrix`, where the deposit reads it. Also `Implicit::Diagnostics::PushRecord` (D24); `DomainBC.SetFace` for the face types |
| Configuration | New application `test/srcGCBoundaryConsistency` (proposal; GCV-05's driver stays frozen), inputs `input/test/gc-boundary-consistency-{norm,si}.input`. GC model, `_USE_MAGNETIC_MOMENT_`, `_USE_PARTICLE_V_PARALLEL_NORM_` ON; periodic BC OFF; box 8×8×8 cells, 2×2×2 blocks of 4³. Face families: **FD** (all faces Dirichlet), **FN** (all faces Neumann), **FM** (x faces Dirichlet, y and z faces Neumann). BC models:<br>• **B0**, fixed: E_b = 0 at every level, B untouched; idempotent.<br>• **B1**, driven E: tangential E_b(t) = E_d sin(ω_d t) ŷ on the x faces, imposed by `setE_curr_BC` at t^n (row 4) and t^{n+1} (row 9) and by `setE_half_BC` at t^{n+θ}; E_d = 10⁻³ × the oracle field scale, ω_dΔt = 0.1.<br>• **B2**, driven B: B0 plus a time-dependent tangential centre field on the x-face boundary centres, δB_b(t) = δ_B sin(ω_d t) ŷ with δ_B = 10⁻³\|B0\|, imposed by `setB_center_BC` at rows 4 and 8. It changes B^n after the deposit read it; it is a measurement case, not part of the M1 gate.<br>Polarization ON (one OFF control); np 1 and np 4; GMRES with `BlockJacobiMass`, 3 restarts, `ResidualPolicy::Error`, τ from the GCV-05 v3 rule. **Negative control of the θ guard:** one FD/B0 C1 run with θ = nextafter(1,2) must stop with the typed exit of §3.3 |
| Inputs | GCV-05 cases C1, C2, C3 (§5 of its README: GC electrons + full-orbit protons, n_e = n_i, 2³ markers per cell per species, oblique B0, E⁰ = 0, quiet lattice start); 20 steps; θ = 0.5 for every family and case. The θ ≠ ½ values are run for FD/B0 and FD/B1 with C1 and C2 only; B2 with FD and C1 and C2 at θ = ½. C4 is excluded a priori (support, below) |
| Independent oracle | **(O1) Algebra, the same contributions on both sides.** Both sides contain every species: Ĵ and M are summed over species in the corner storage, so the push side is J_push,c = J_GC,push,c + J_ion,push,c. Here J_GC,push,c = Σ_p q_G w length_conv V̄_p^push W_c(X_p)/V from the hook, and J_ion,push,c = Σ_i q_G w length_conv ½(v_i^n + v_i^{n+1}) W_c(x_i^{n+1/2})/V from the ion dumps (the GCV-05 G1/G2 construction, its README §12). Two references:<br>• **snapshot side:** J_dep,c = Ĵ_c + E_conv Σ_d M_cd E^{n+θ,push}_d, with E^{n+θ,push} the field the push read (`OffsetE_HalfTimeStep` after `PIC::TimeStep` returns; nothing writes it between the push and the next solve);<br>• **solve side:** J_solve,c = Ĵ_c + E_conv[Σ_{d ∈ cols(c)} M_cd E^{n+θ,solve}_d + Σ_{b ∉ cols(c)} M_cb E^n_rhs,b]. Here cols(c) is the column set of row c as assembled (`get_stencil.cpp`; Neumann boundary corners compacted out, l.1249), E^{n+θ,solve} comes from the D23-c record, and E^n_rhs is the E^n that `UpdateRhs` read (also from the D23-c record).<br>**(O2) Independent evaluator** (Python, `fractions` or double-double), written from `PHASE1_DESIGN.md` §2.1–2.3 and the L1 contract of the source revision under test. Inputs: the centre B^n of the deposit (D23-c copy) and the centre B the push read (dump of `PrevBOffset`); the adapter's own copy of the corner E^n (taken after `PIC::TimeStep` returns, i.e. where the deposit read it); E^{n+θ,push}; the marker snapshot (X, v∥^n, μ, w). From these it computes V̄_p^or and J_or,c. It never reads the production snapshot buffer |
| Units | Gaussian solver units for currents (NORM: code units; SI: statA/cm², J_conv = 1e-5 c_cgs per A/m²); code units for V̄ |
| Frame / time | Cartesian box frame; row n = transition n → n+1: Ĵ, M deposited at the end of step n−1, E^{n+θ} of step n, V̄ at X^{n+1/2} |
| Deterministic / stochastic | Deterministic quiet start, `rnd_seed(100)` recorded, `ForceRepeatableSimulationPath=on`; np 1 vs np 4 compared with a tolerance (summation order) |
| Procedure | 1. Build NORM and SI. 2. For each (family, BC model, case, θ, np): run 20 steps. Per transition dump Ĵ, M rows (all corners) and the assembled column sets of the face rows; E^n (adapter copy and production snapshot); E^{n+θ,push}; the D23-c records (E^{n+θ,solve}, E^n_rhs, deposit B^n, the change made by each callback); the centre B the push read; the marker and ion snapshots; the hook records. 3. Evaluate the metrics with the oracle script. 4. Negative control (information): the same matrix on the Phase-1c source (pre-WI-1) |
| Metrics | **M1** (snapshot consistency) = max_{n,c} ‖J_dep,c − J_push,c‖ / max_n ‖J_e,push,or,n‖, over every corner (interior, next to a face, on a face).<br>**M2** = max_{n,p} ‖V̄_p^push − V̄_p^or‖ / max_{n,p} ‖V̄_p^or‖, with the oracle at the push's B.<br>**M3** = max_{n,c} ‖J_dep,c − J_or,c‖ / max_n ‖J_e,push,or,n‖, with the oracle at the deposit's B^n.<br>**M4** (integrity): adapter E^n copy = production snapshot, bitwise, every corner.<br>**S1** (solve consistency, reported under D23) = J_push,c − J_solve,c at every corner. **S1-pred** is its prediction from the records, as the sum of three parts:<br>• the E part, E_conv Σ_{d ∈ cols(c)} M_cd (E^{n+θ,push}_d − E^{n+θ,solve}_d);<br>• the Neumann part, E_conv Σ_{b ∉ cols(c)} M_cb (E^{n+θ,push}_b − E^n_rhs,b);<br>• the B part, Σ_p q_G w length_conv [V̄_p(B^n_push) − V̄_p(B^n_dep)] W_c/V. The oracle evaluates it with O2 at both B fields; it is zero unless a B callback changed a centre in the marker's stencil |
| Acceptance (proposed) | **Gate (WI-1):** M1 ≤ 1e-10, M2 ≤ 1e-10, M3 ≤ 1e-10 (the GCV-03 threshold of the roadmap card) and M4 exact, in every included configuration except B2. In B2 the stored response and the push differ by design, so M1 and M3 are reported there and M2 is still gated. Also \|S1 − S1-pred\|/max\|J\| ≤ 1e-10 in every configuration: every unit of the solve/push difference must be explained by a recorded callback change or a compacted column. S1 itself is not gated (D23). The θ-guard negative control must stop with the typed exit. PASS ⇔ all hold |
| A-priori support | M1, M3: R_19 = R_u √(N_corner/f_E) with R_u the GCV-05 README §6 "G1/G2 round-off" column (a-priori, 100u(\|Ĵ\| + ‖K‖\|E\|)/\|J_e,push\|) and the energy bound \|E_c\|²V/8π ≤ W for the point-wise field (valid for B0, E_b = 0: no Poynting flux; for B1 the driver adds the injected boundary energy, bounded by E_d). Result (`en_snapshot_check.out.txt` Part D): C1 5.9e-13, C2 7.3e-13, C3 5.5e-12 ≤ 1e-11 → decidable; **C4 2.1e-11 > 1e-11 → not decidable, excluded a priori**. M2: the per-marker form of the same bound (≤ R_19). θ ≠ ½ changes \|P\| by at most a factor 2 (θ ≥ ½), so C1 and C2 stay ≤ 1.5e-12 (decidable); C3 is run only at θ = ½. The checker re-evaluates every bound in-run from stored magnitudes (never from the error) and declares ERROR if one exceeds 1e-11 |
| Expected PASS | M1–M3 ≤ 1e-12 and M4 exact (B0, B1). S1-pred = 0 exactly and S1 = 0 up to round-off for FD/B0: ΔE_b = 0, the callbacks are idempotent, and Dirichlet columns carry ΔE_b = 0. S1 ≠ 0 and equal to S1-pred in three cases: FN (lagged Neumann, P2-F7), B1 (the setE_half_BC change) and B2 (the B part). B2 M1 ≈ the B part of S1-pred at the x-face markers. Negative control on the pre-WI-1 source: M1/M2 FAIL for B1 (≈ \|cp\|E_d/\|V̄\|) and for θ ≥ 0.99 at the level of the §3.1 bound; the θ = 1 runs stop (ERROR) |
| Expected failure modes | capture at the wrong point (M3 or M4); push reading `CurrentEOffset` (M2 for B1); ghost corners not captured (M2 at block/rank faces, np 4); missing J/M reduction at non-periodic rank boundaries (M1 at rank-boundary corners, np 4; open item **O-1**, §16); kernel θ guard not removed (θ = 1 ERROR); θ > 1 accepted in a run (negative control); push side without the ion current (M1 ≈ the ion share; a test defect caught by the B0 control); pre-callback fields taken from the callbacks instead of the production record (S1 closure cannot detect a callback that misreports) |
| Required data / hashes | none / n/a |
| Predecessors | Phase 1c gated; K1 v2 PASS; GCV-03/05 re-run PASS on the WI-1 source; GCV-04 PASS (bit identity) on the WI-1 source |
| Artifacts | `test_output/gc_pic/GCV-19/<UTC>/{norm,si}/…` (per run: stdout, stderr, `result.json`, `run_manifest.json`, dumps, oracle output) |
| Status semantics | AGENTS.md; excluded C4 configurations are listed before the run; R1 is information; a failed in-run support bound is ERROR |

### 3.8 Verification of WI-1 as a whole
1. 24-test regression (GC OFF): byte identity as §3.5.
2. K1 v2 (D21), `CORE-PIC-DEPOSITION-001`, `CORE-HARNESS-001` (case-count pin unchanged; K1 keeps its case count).
3. GCV-04 re-run: all 56 trajectory files byte-identical to `test_output/gc_pic/GCV-04/20261128T201306Z_merged/` (with the one-line capture call in the driver, README addendum).
4. GCV-03/05 v3 re-run, GCV-11 v2 re-run, GCV-01: PASS with unchanged definitions.
5. GCV-19 PASS.

### 3.9 Pre-existing boundary inconsistencies (decision D23)
GCV-19 S1 quantifies three effects that also act on full-orbit species and that WI-1 cannot remove:
- **`setE_half_BC` after the solve** (rows 7, 8): the push uses E^{n+θ}_push ≠ E^{n+θ}_solve at modified corners.
- **Lagged Neumann rows** (P2-F7): interior rows see E^n_b at Neumann corners; the Neumann row then sets ΔE_b = average inward ΔE. The interior equations therefore do not use the ΔE_b that the push sees.
- **B^n changed after the deposit** (row 4, `setB_center_BC`/`setB_corner_BC`; second review, §18 R2-3): the push's response differs from the response stored in Ĵ and M for every marker whose stencil touches a changed centre. The E^n snapshot does not cover this.

Options for D23:
- (a) Record only; fix with the declared open-boundary field model (Phase 6).
- (b) Opt-in "consistent boundary" mode. A pre-solve callback supplies E_b^{n+θ}, the Dirichlet row RHS becomes (E_b^{n+θ} − E^n_b)E_conv, `setE_half_BC` becomes a check, and Neumann corners keep their columns in interior rows. For B, either the B boundary values of t^n are set before the deposit that reads them (the row-4 B callbacks become checks), or the push reads a deposit-time snapshot of the centre B^n (3 doubles per centre in GC builds, the B analogue of WI-1). The choice between these two is part of the D23-b design. The mode changes the ECSIM boundary system for all species; it needs its own `CORE-ECSIM-BOUNDARIES-001` cases; default off.
- (c) A read-only diagnostic in `ECSIM::TimeStep` (§10.3): the change applied by every field callback (rows 4, 7, 8, 9), stored in a report struct and printed only on request. On request it also keeps full copies of the pre-callback fields for test drivers (GCV-19).

**Recommendation:** (c) in WI-8 now (cheap, bit-identical outputs); (b) designed together with the open-boundary model before any Moon run (Phase 6 prerequisite, roadmap edit E-11).

### 3.10 Risks
- The snapshot adds an E level that a future restart writer must include or recompute; WI-1 relies on the first-call recapture (row 3). Risk low.
- The diagnostic hook is a new run-time branch in the push; one predictable branch per marker.

---

## 4. WI-2: units and cleanup (roadmap 2e: F15, D2, F20, F21, F13; F19)

### 4.1 F15 — one conversion of charge, mass and μ

**Current state (code reading).** Three conventions coexist for the particle charge and mass:

| Site | NORM | SI |
|---|---|---|
| non-AVX `ProcessCell`, full orbit (l.2274–2279) | `si2no_q`, `si2no_m` | `q·charge_conv`, `m·mass_conv` |
| non-AVX `ProcessCell`, GC kernel input (l.2526–2530) | `si2no_q`, `si2no_m` | raw q [C], m [kg] |
| GC push `GetSpeciesMassCharge` (`gyro_mover.cpp` l.163–170), Lapenta2017 (`pic_mover_boris.cpp` l.1032–1033) | `si2no_q`, `si2no_m` | raw SI |
| AVX `ProcessCell` (l.3095) | `charge_conv`, `mass_conv` | the same |
| `qom` tables: `UpdateJMassMatrix` (l.3768), `UpdateJMassMatrixGPU` (l.4742), `CorrectParticleLocation` (l.5166) | `charge_conv/mass_conv` | the same |
| `q_I` of `ComputeNetCharge` (l.5428, divE correction) | `charge_conv` | the same |
| μ to Gaussian (l.2368, l.2448) | 1 | `mass_conv·length_conv²/B_conv` = 1e3 |

In NORM mode `charge_conv` = 1/e and `mass_conv` = 1/amu, whereas `si2no_q/m` depend on `PIC::Units::Factors`. With the default factors (`InitializeAMUChargeNormalization`, `units/units.cpp` l.103–140) the two agree only to the rounding of the factor construction, which verifies them against the targets with a tolerance, not bitwise.

**Design.** One header-only function, used by every site in the table (GC builds and full-orbit builds alike):

```cpp
namespace PIC { namespace FieldSolver { namespace Electromagnetic { namespace ECSIM { namespace Units {
// Charge and mass of ONE physical particle of species spec.
//   code units (movers, GC kernel):  NORM q_code = si2no_q(q_SI,Factors), m_code = si2no_m(m_SI,Factors);  SI: q [C], m [kg]
//   solver units (Gaussian):          NORM q_G = q_code, m_G = m_code;  SI: q_G = q_SI*charge_conv [statC], m_G = m_SI*mass_conv [g]
//   mu_G = mu_code * MuToGaussian(),  MuToGaussian() = 1 (NORM),  mass_conv*length_conv^2/B_conv = 1e3 (SI, J/T -> erg/G)
inline void ParticleChargeMass(int spec,double& q_code,double& m_code,double& q_G,double& m_G);
inline double MuToGaussian();
}}}}}
```

`qom` = q_G/m_G and `q_I` = q_G then follow from it. The NORM branch therefore switches the `qom`/`q_I` tables and the AVX variant from `charge_conv` to `si2no_q` (the movers' convention; the movers are the reference because the ECSIM identity is J_solve = J_push).

**Bit-identity pre-check P-15 (before the change is committed).** For every species of every nightly ECSIM configuration, print `si2no_q(q)` vs `q·charge_conv` and `si2no_m(m)` vs `m·mass_conv` with `%a`. If they are bitwise equal, the nightly outputs cannot change. If any differs on a path that a nightly test executes (the `qom`/`q_I` users: divE correction, `CorrectParticleLocation`, AVX/GPU), the change alters a byte-identical reference; that is a **user decision** (a reviewed reference update), as the roadmap already records for F19. The GC path is unaffected either way: its deposit and push already use `si2no` in NORM.

### 4.2 D2 — unit convention of record and c_sim
D2 is still open (roadmap §1.3; proposal §9 D2). Implementation in Phase 2 depends on the choice:
- (a) SI of record, or (b) NORM with u_SI = c: no code change beyond F15 and F20; the run manifest records c_sim = `LightSpeed` (NORM: the normalization speed).
- (c) NORM with an independent c_sim: a code change (decouple `LightSpeed` and the NORM E normalization from u_SI) plus GCV-13 part B; recommended only as a sensitivity variant (proposal D2).

Recommendation unchanged: (a) or (b) for all targets; (c) only for GCV-13 part B.

### 4.3 F20 — SI speed of light
`LightSpeed = 1/sqrt(ε0 μ0)·1e2` with truncated ε0 = 8.85418782e-12, μ0 = 1.25663706e-6 (l.203–208) differs from c = 2.99792458e10 cm/s by 4.4e-10 relative.
- If SI is the convention of record: set `LightSpeed` = 2.99792458e10 cm/s exactly (the SI definition; ε0 and μ0 are used nowhere else in ECSIM). SI outputs change at 4.4e-10 relative. GCV-03a SI, GCV-04 SI and GCV-05 SI take c from the code by design and are re-run. **GCV-01 has an SI integrity criterion \|c_code·1e-2·√(ε0μ0) − 1\| ≤ 1e-15**; it would fail by construction and is redefined in GCV-01 v2 (§5.8.2, D20).
- Otherwise keep and document.
- Decision tied to D2.

### 4.4 F21 — uninitialized `nIntersectionFace`
`int nface,nIntersectionFace;` at `pic_mover_boris.cpp` l.378 and l.686 (current numbering; the proposal cited l.365). Initialize to −1 unless 1c already does (1c is editing the file). Only the undefined path changes. Verification: 24-test byte identity, `CORE-PIC-SPHERE-CONTACT-001`.

### 4.5 F19 — 8× reported particle energy
Superseded by F24 (Phase 1c: the energy is counted once in every deposit path). Phase 2 only closes F19 in the roadmap once the 1c gate shows the printed `TotalParticleEnergy` equals an independent reconstruction in every `UpdateJMassMatrix` variant (the review measured the ratio 8.000 in the MPI-multithread variant, `review-summary.json`). Every Phase-2 energy test uses its own reconstruction and the production diagnostic only as an integrity cross-check (GCV-10, §8).

### 4.6 F13 — dead debug block
Remove `for (int i=0;i<3;i++) if (fabs(vDrift[i])>10.0) { double a=2; a+=2; … }` (`gyro/drift_velocity.cpp` l.135–139). Verification: compile, `T4-GYRO-DRIFTS-001`, `T4-GYRO-VALIDITY-001`.

### 4.7 What stays bit-identical
- GC builds: everything (F15 changes no GC-path expression; F21, F13 change no executed arithmetic), unless F20 is applied (SI only).
- Full-orbit NORM builds: identical if P-15 finds bitwise equality; otherwise the user decides.

### 4.8 Tests

**`CORE-UNITS-001` extension (registry kernel test; new cases under the existing identity).** `ParticleChargeMass` and `MuToGaussian` against an independent re-derivation from the documented factor definitions (as GCV-04's `norm_factors`): NORM with default factors and with a non-default `Factors` (the `test/srcConstFieldBC` normalization), SI; identities q_G B_G/(m_G c_G) = q B/m (SI), μ_G = 1e3 μ_SI; equality with the movers' `GetSpeciesMassCharge` bitwise (same expression). Threshold 1e-14 relative for the re-derivation; support: at most 4 roundings on each side, 8u = 8.9e-16 ≤ 1e-15 ✓. Registration follows the `src/test` rules (manifest, inventory, traceability, catalog, harness pins).

**GCV-13 part A (roadmap label; part B, the c_sim trend, stays in Phase 3).**

| Field | Specification |
|---|---|
| ID / name | GCV-13 A, "unit-system invariance of the GC + full-orbit ECSIM step" |
| Purpose | Dimensionless observables of **one physical problem** are independent of the unit system (NORM, SI) and of `PIC::Units::Factors` |
| Production capability | WI-2 conversion function; `ProcessCell`; GC push; Lapenta2017; `UpdateE`/`UpdateB` |
| Entry points | as GCV-05 (uniform plasma) and GCV-04 (single-marker orbits); thin drivers |
| Configuration | GCV-05 case C2 (uniform plasma, 200 steps) and GCV-04 cases a3, b2 (orbits); np 1. Three configurations each:<br>• SI;<br>• NORM-1: l_SI, m_SI of `InitializeAMUChargeNormalization` (`units.cpp` l.103–140), with **u_SI = c_SI**;<br>• NORM-2: a second, non-default (l_SI, m_SI) pair, declared in the README, also with **u_SI = c_SI**.<br>**Same physical c in every run (second review, §18 R2-5).** In NORM, `LightSpeed` = 1, so the normalization speed u_SI *is* the physical speed of light the run represents. ECSIM uses c in the curl–curl term (θcΔt)², in Ampère's law and in the Gaussian magnetization current. Neither existing preset represents the SI run's c: the default sets u_SI = 1e6 m/s (`units.cpp`, "an arbitrary parameter that cancels out", true only for the charge/mass constraint), and `test/srcConstFieldBC` sets u_SI = 5e4 m/s (`cli.h` l.86). With them the three runs would simulate three values of c, and the invariance oracle would not apply. So c_SI must be the SI build's c **to the last bit**, computed by the same expression: 1/√(ε0μ0) with the code's constants (`pic_field_solver_ecsim.cpp` l.203–208, without the ×1e2 to cm/s), or 2.99792458e8 m/s if F20 is applied. Without F20 the two differ by 4.4e-10 relative. That is above this card's threshold, so a mixed choice is a test defect, not a tolerance question |
| Inputs | one physical fixture per case, declared in SI (n, T, B0, E⁰, Δt, h, c, markers), mapped to each unit system by the oracle's own implementation of `picunits::build` and by the drivers' existing conversions. It is not the separately frozen NORM and SI inputs of GCV-05/GCV-04, which need not represent the same physical state |
| Oracle | physics invariance: the dimensionless trajectories (E/E_s, v∥/v_s, v_i/v_s, X/h, W/W_0) must coincide. The integrity pre-check (exact) requires that every configuration has the same dimensionless parameters: cΔt/h, v_th/c, Ω_eΔt, ω_peΔt, w·n⁻¹h⁻³ |
| Units / frame / time | dimensionless; box frame; per step |
| Controls | deterministic quiet start |
| Procedure | run the three configurations; map each to dimensionless form with the oracle's own constants; compare |
| Metrics | max over steps and samples of the relative difference between each pair of configurations |
| Acceptance (proposed) | ≤ 1e-11 |
| A-priori support | the energy-conserving map is an isometry of the energy norm (GCV-05 README §6), so per-step round-off differences add linearly: N·10u·cond(A_u) = 200·10·1.1e-16·1.25 = 2.8e-13 ≤ 1e-12 for C2; orbits 12·1e-15 ≤ 1e-12 ✓ |
| Expected PASS | ≤ 1e-12. Note: the standalone GC path never used `charge_conv` in NORM, so this card also passes before WI-2; F15 is decided by the kernel test above and, for the divE/GL path, by Phase 3a (GCV-14) |
| Failure modes | a conversion missing on a path (orders-of-magnitude differences); μ conversion (b2 drift); NORM presets with u_SI ≠ c_SI (a different physical problem; caught by the dimensionless-parameter pre-check, ERROR) |
| Data / hashes | none / n/a |
| Predecessors | WI-2; GCV-04, GCV-05 PASS on the same source |
| Artifacts | `test_output/gc_pic/GCV-13/<UTC>/` |
| Status | AGENTS.md |

---

## 5. WI-3: the B-interpolation / magnetization pair of the GC electrons (roadmap 2a; D7 → D19)

### 5.1 Problem
- **Phase-1 magnetization (option E).** V J_c += c Σ_p m_p × ∇S_c(X_p), m_p = −μ_p w_p b_p, with corner CIC S_c (`ProcessCell` l.2364–2416, collection l.2770–2780; kernel `DepositMagnetizationCurrent`). Its field work is cΔt Σ m_p·(∇×E_h)(X_p); the particle's betatron exchange is μ b·ΔB_h(X_p) with ΔB_c = −cΔt(C₁E)_c. These differ point-wise at **first order** in h (roadmap A.1: 0.43, 0.20, 0.092 at h = 1, ½, ¼). Option E also takes b from `ProcessCell`'s own trilinear B (`Braw`, l.2250), not from the L1 function used by the kernel.
- **Phase-1 gradient (F11).** `GetGCMagneticFieldAndGradient` (l.8578–8640) returns centred differences of the trilinear interpolant with half-cell probes (7 S₁ stencils and 6 `findTreeNode` per evaluation). It is not the adjoint of any deposit, and it is not the gradient of any scalar: its circulation around a closed loop is non-zero (`gc_bm_pair_accuracy.out.txt` Part D: between 3.4e-6 and 4.5e-3 relative for h = 1/8 … 1/64; the exact gradients DA and S₂ give ≤ 2.3e-16).

### 5.2 Options and a-priori evidence

| Option | B at the marker and ∇B | M deposit | (I3)/(I4) betatron identity | displacement channel | point-wise drift accuracy | frozen GCV-04 (replica) | frozen GCV-01 (replica) | stencil per evaluation |
|---|---|---|---|---|---|---|---|---|
| Phase 1 (P1 + E) | S₁, half-cell differences | corner dipole (E) | O(h) point-wise mismatch | gradient not conservative | 2nd order | PASS (b, c, d1, d2) | PASS (it is the oracle) | 7 S₁ stencils + 6 tree searches |
| D/a (roadmap first choice) | S₁, exact derivative | centre S₁ᵀ | exact | conservative (gradient of μ\|B_h\|) | **1st order** (Part A: orders 0.92–1.00) | **FAIL** c (C3 at L1–L3), d1 (D1-map 2.4e-2…3.1e-3, DT_bound, DE_bound, orders), d2 (all items) | **FAIL** at nodes x = −8, −7, 7 | 1 S₁ stencil |
| D/P1 | S₁, half-cell differences | centre S₁ᵀ | exact | not conservative (Part D) | 2nd order | PASS (unchanged operator) | FAIL as D/a | 7 + 6 |
| **S₂ (roadmap option b)** | quadratic B-spline quasi-interpolant, exact derivative (C¹) | centre S₂ᵀ | exact | conservative | 2nd order (Part A: orders 1.91–2.00) | **PASS** b, c, d1, d2 (smallest margins: d2 DE_order 1.974 and DT_order 1.991 vs 1.8) | FAIL at the same nodes (sheet spread), interior exact | 1 S₂ stencil (27 centres), no tree search |

Sources: `gc_bm_pair_accuracy.out.txt` (Parts A–E) and `gcv04_replica_options.out.txt`. The GCV-04 replica is the GCV-04 oracle's own replica of the declared push (`test/srcGCOrbits/gcv04_oracle.py`, imported read-only) with only the lattice operator replaced; with the Phase-1 operator it reproduces the GCV-04 README predictions (c: e0/(h/R0)² = 0.1673, 0.1668, 0.1667, 0.1667, orbit max 1.873e-3 … 2.625e-5; d1 e_T = −1.6714e-3 … −2.6043e-5; d2 orders 2.003, 1.999, 1.993), which validates the comparison.

**Why D/a fails.** The exact derivative of a piecewise-linear interpolant is piecewise constant: the mirror force on the bottle axis is a staircase, not 2μB0 z/L², so the d1 map is not the harmonic leapfrog map (D1-map ≥ 3e-3) and the bounce period carries a Δt-independent spatial error (e_T ≈ −7e-3 at every Δt for h = L/8); away from the dual-cell centres the curvature/∇B drift error in (c) is O(h/R0), not O((h/R0)²). The kink is not the problem; the order is.

**Why S₂ passes.** Its value and gradient are second-order accurate; it reproduces linear fields exactly; on the bottle axis it reproduces z² up to the constant h²/4, so the gradient is exact and the d1 map is the harmonic leapfrog map (D1-map 2e-16); at a mesh corner its gradient coincides with the Phase-1 operator (so the (c) step-0 values are identical to Phase 1); for the harmonic vacuum field of (c) its h² smoothing term (h²/8)∇²B vanishes.

**Recommendation (D19).** S₂ for the GC B/M pair, in all three directions, on uniform-resolution meshes. It keeps every frozen GCV-04 criterion (a priori), gives the exact betatron identities (I3, I4), a conservative mirror force, and needs one stencil with no tree search. It is the pair of Morozov et al. 2026 (arXiv:2610.01429, research report §4.1; B/M with S₂, J/E with S₁). The mass-matrix pattern is unchanged because the J/E kernel stays S₁ (proposal §9 D7, corrected in work package 2). GCV-01 must be redefined for any centre deposit (D20, §5.8.2).

### 5.3 Equations (S₂ pair)

**Interpolant (code units; NORM and SI).** Centres x_c = x_min + (c + ½)h per direction (uniform mesh, block-local index c ∈ [−1, N] with the ghost layer). For a point X in cell k (the cell whose centre is nearest to X), the stencil is S(X) = {k−1, k, k+1}³ (27 centres):

```
B2(t) = 3/4 - t^2              for |t| <= 1/2
      = (3/2 - |t|)^2 / 2      for 1/2 <= |t| <= 3/2
      = 0                      otherwise                       (centred quadratic B-spline, sum_j B2(t - j) = 1)
w_c(X)        = prod_d B2( (X_d - x_{c,d}) / h_d )
d_i w_c(X)    = B2'(t_i)/h_i * prod_{d != i} B2(t_d),   B2'(t) = -2t (|t| <= 1/2),  -(3/2 - |t|) sign t (1/2 <= |t| <= 3/2)
B_h(X)        = sum_{c in S(X)} w_c(X) B_c                    (B_c from the buffer: CurrentBOffset at the deposit, PrevBOffset at the push)
gradB[i][j]   = sum_{c in S(X)} d_i w_c(X) B_{c,j}            (exact derivative; continuous: B_h is C^1)
```

The unchanged kernel (`ComputeLocalGeometry`) forms \|B\|, b, ∇\|B\| = (∇B_h)ᵀb, ∇b and ∇×b from (B_h, ∇B_h). Properties: Σ_c w_c = 1; linear B reproduced exactly; smooth B reproduced to B + (h²/8)∇²B + O(h⁴) (the quasi-interpolant's smoothing; a second-order model change in current-carrying regions, declared); value and gradient errors O(h²).

**Magnetization deposit (Gaussian solver units).** At the end of step n−1 (row 12 of §1.2), for every GC marker p at X_p = X_p^{n+1/2}, with b_p = B_h(X_p)/\|B_h(X_p)\| from B^n (`CurrentBOffset`) through the same function:

```
M_c = -(1/V_c) sum_p mu_{G,p} w_p b_p w_c(X_p)                [NORM: mu_G = mu, V_c code volume;  SI: mu_G = 1e3 mu_SI erg/G, V_c cm^3, M_c in G]
J_M,n = c_G (C2 M)_n                                          [NORM: c_G = 1;  SI: c_G = LightSpeed cm/s, J_M in statA/cm^2]
(C2 M)_n,x = sum over the 4 centre pairs around corner n of [ (M_z(c+y) - M_z(c-y))/(4 h_y) - (M_y(c+z) - M_y(c-z))/(4 h_z) ]   (and cyclic)
```

C₂ is exactly the face-averaged centre→corner curl of the RHS (`get_stencil.cpp` l.1587–1667, coefficients `coeff4` = θcΔt/(4Δx) there, divided by θcΔt here). In NORM all conversion factors are 1.

**Identities (as roadmap §2a; any weights used identically in both directions):**

```
(I1) sum_c B_c.(C1 E)_c = sum_n E_n.(C2 B)_n                          (C2 = C1^T, periodic)
(I2) div_h (C2 M) = 0 at centres
(I3) sum_p mu_p w_p b_p . dB_h(X_p) = -V sum_c M_c . dB_c              (any dB)
(I4) with dB_c = -c dt (C1 E^{n+theta})_c:   dt V sum_n J_M,n . E_n^{n+theta} = sum_p mu_p w_p b_p . dB_h(X_p)
```

(I4) is the discrete betatron exchange at fixed X^{n+1/2} with b frozen at b^n. The GC energy change μ(\|B^{n+1}_h\| − \|B^n_h\|) exceeds it by the non-negative remainder R_bet2 (§8.1).

**Time levels.** Deposit at the end of step n−1: B^n (`CurrentBOffset`), X^{n+1/2}, μ. Push of step n: the same B memory (`PrevBOffset`) at X^{n+1/2} and at X*. Faraday in step n: ΔB = B^{n+1} − B^n, paired with this M by (I4). Unchanged from Phase 1.

### 5.4 Non-periodic faces: the B/M boundary model (D25)
A centre deposit needs a statement about the plasma beyond a non-periodic face, because its stencil reaches one centre (S₁) or up to two centres (S₂) outside. Exact replica for a uniform quiet plasma next to a face (`gc_bm_pair_accuracy.out.txt` Part F; current at the first interior corners, exact value 0, units cμn/h):

| Model | S₁, K = 2 / 3 | S₂, K = 2 / 3 |
|---|---|---|
| renorm (drop, renormalize; what `CellCentered::Linear` does) | 0, 0, 0 | **0.0213 at x = 1**, −0.0106 at x = 2 / 0.0201, −0.0100 |
| zero (drop; plasma ends at the face) | 1/8 / 1/9 at x = 1 | 5/32 / 35/216 at x = 1 |
| **fold** (add an outside centre's weight to its mirror centre) | 0, 0, 0 | 0, 0, 0 |
| option E (Phase 1) | 0, 0, 0 | — |

The x = 1 corner is an Ampère row, so "renorm" and "zero" with S₂ put a spurious magnetization current into the interior solve. **Recommended model (D25): fold**, i.e. the even extension of both B and M across a non-periodic face:

```
for a stencil centre c outside the domain across face f (global index g outside [0, N_f - 1]):  c' = mirror(c) = -1 - g (low face) or 2N_f - 1 - g (high face)
w~_{c'} += w_c ,   d_i w~_{c'} += d_i w_c      (the same folded weights for B_h, grad B_h and the M deposit)
```

Consequences:
- (I3) still holds (one weight set used in both directions); (I4) holds for markers whose stencil touches no boundary centre (at faces the field update itself is a boundary condition, so the field energy is not closed there anyway).
- B_h has zero normal derivative at the face: the GC sees a homogeneous-Neumann extension of B. This is a declared boundary model, not physics.
- For S₁ the fold equals what the production stencil already does (drop and renormalize within the half-cell layer), so the Phase-1 behaviour near faces is the S₁ special case.
- Alternatives for D25: "zero" where the plasma truly ends (a conducting wall with a plasma edge), or a prescribed upstream M at inflow faces (WI-7). Each is a physics choice for the user, per face.

### 5.5 Algorithm

**Configuration.** `_PIC_GC_BM_PAIR_MODE_` (compile-time, GC builds only): `PHASE1_P1_E` (legacy, the default until the WI-3 gates pass) or `S2_CENTRE`. The switch of the default is a user decision after GCV-02, GCV-01 v2 and GCV-04 PASS (roadmap edit E-3).

**(1) Shared stencil builder.** `ECSIM::GC::BuildBMStencil(const double X[3], node, cDataCenterNode* cell[27], double w[27], double dw[27][3])`:
- k from X and the block geometry; centres (k−1..k+1)³ through `node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))` (ghost layer width 1 is enough because k ∈ [0, N−1]; no `LocalCellID` of another block, F23 rule);
- fold at non-periodic global faces (§5.4); periodic faces use the periodic ghost blocks as today;
- typed exits: a NULL centre that is not folded; a block whose neighbours differ in refinement level (C-AMR); a non-finite weight.

The same builder is called by the interpolation and by the deposit, so the transpose property (I3) holds by construction.

**(2) L1 function.** `GetGCMagneticFieldAndGradient(B, gradB, X, node, BOffset)` keeps its signature and contract (same function for deposit and push, explicit buffer). In `S2_CENTRE` it returns B_h and the exact ∇B_h of §5.3 from one builder call; the half-cell probes, `findTreeNode` calls and the "both probes outside" exit disappear. R1 needs no change: the predictor X* calls the same function.

**(3) Magnetization deposit pass.** New `ECSIM::DepositGCMagnetization()`, called in the tail of `UpdateJMassMatrix` that every variant shares, after the `ProcessCell` loops and **before** the corner J/M reduction (l.4636–4678), so that the J_M scatter of (4) can use that reduction (revised after the second review, §18 R2-4):
1. zero the centre M slot (3 doubles per centre, new, appended to the centre associated data after the 4 doubles of l.512–516; GC builds only);
2. for each local real block (periodic ghost blocks skipped, as `ComputeNetCharge` l.5434–5443), each cell, each GC marker: builder at X, b from B_h (`CurrentBOffset`), μ_G = μ·`MuToGaussian()` (WI-2), accumulate −μ_G w b w_c into a block-local array indexed by the block's own (i,j,k) ∈ [−1, N]³;
3. flush the block-local array into the centre nodes (÷V_c), serially in block order (deterministic at a fixed decomposition);
4. reverse halo (sum ghost-centre contributions into the owners): periodic mode `PIC::Parallel::ProcessCenterBlockBoundaryNodes()` with an add-M `ProcessCenterNodeAssociatedData` callback and a copy-M callback (pattern `ProcessNetCharge`/`CopyNetCharge`, l.1464–1484); non-periodic mode `PIC::Parallel::ProcessBlockBoundaryNodes()` with `BPManager.isCorner = false` and copy/add callbacks (pattern `ComputeNetCharge`, l.5528–5540);
5. forward halo (owners → ghosts, Replace): `SyncNodeHalo_DomainBoundaryLayer` with `eNodeType::Center`, 3 doubles at the M offset (pattern `SyncB`, `ecsim/halo_sync.cpp` l.57–76); periodic: `UpdateGhostBlockData` with a pack function for the M slot.

**Open item O-2.** Whether ghost centres are separate objects or shared with the neighbour's real centres, and therefore which reduction is correct in each mode, must be confirmed by reading `cDataBlockAMR::GetCenterNode` and the net-charge precedent before coding. GCV-02 (assembled M against an independent oracle at every centre, np 1 and np 4, periodic and bounded) is the gate that detects any error.

**(4) J_M pass.** Rule: **each physical corner receives each centre's contribution to c_G C₂M exactly once.**

*Why a per-block loop over corners is wrong (second review, §18 R2-4).* On one rank, adjacent blocks share corner-node **objects**. `meshAMRgeneric.h` l.4870–4950 builds each new block's corner table from its neighbours' `GetCornerNode` pointers (`CornerNodeMap`, `SetCornerNode`, `incrementConnectionCounter`). A loop "for every corner of every block: `CornerJ += c_G (C₂M)_n`" therefore adds J_M two, four or eight times at block face, edge and vertex corners, even with one rank and one thread. The earlier argument "identical values on every copy" holds only for distinct objects, such as MPI ghost blocks and periodic ghost blocks.

*Design (recommended): scatter before the corner reduction.* Reorder the tail of `UpdateJMassMatrix` as:
1. the `ProcessCell` loops;
2. the M deposit pass with its reverse and forward halo (steps 1–5 of (3));
3. **the J_M scatter.** For each local real block (periodic ghost blocks skipped) and each **real** centre c of that block, add the transpose of C₂ applied to M_c, ±c_G M_c/(4h), to the 8 corner nodes of cell c. This is exactly like the particle deposit: each real centre belongs to exactly one block and is visited once, so a shared corner object receives each centre's contribution once;
4. the existing corner J/M reduction (`ProcessBlockBoundaryNodes` / `SyncMassMatrix` / `ProcessCornerBlockBoundaryNodes`, l.4636–4678). It sums partial values across ranks and periodic replicas for J_M as it already does for Ĵ.

J_M thereby joins Ĵ on the reduction path that GCV-05 and GCV-01 already exercise. No ownership rule and no new replica synchronization are needed. Whatever O-1 finds about the corner-J reduction then applies to Ĵ and J_M alike.

*Alternative:* an add at an owned corner plus a replica sync. Build, once per mesh modification, the de-duplicated list of the rank's corner-node objects (first visit in block order). Add J_M once per object after the reduction. Then copy (not add) the owner's J to the distinct replicas (MPI ghost blocks, periodic ghost blocks) with a forward corner synchronization. This is the reviewer's suggestion. It needs an ownership rule for corners on rank faces, so it is kept as the fallback if the reorder of step 3 conflicts with a variant of `UpdateJMassMatrix`.

In `S2_CENTRE` mode the option-E code in `ProcessCell` (`JMagG`, `cell_has_gc`) is compiled out for GC species. `DepositMagnetizationCurrent` and its registry cases stay (verified kernel, documented as not used by GC). **Open item O-3:** confirm that `PIC::Parallel::ProcessBlockBoundaryNodes()` at `pic_time_step.cpp` l.667 does not re-reduce `CornerJ` (the corner active flag is false then). GCV-02 checks the **stored** corner current at shared corners of every multiplicity (§5.8.1), so a double add is detected at np 1 already.

**(5) Diagnostics in `ProcessCell`.** The GC energy diagnostic and the gyrotropic second moments use \|B\| and b of the L1 B (`gc_B`) instead of `Braw` (l.2434–2460; the L1 evaluation of the GC block, l.2514+, moves before the diagnostic), so W_gc uses the same \|B_h\| as the kernel and the M deposit. Optional diagnostic copy of J_M per corner (3 doubles, allocated only when `ECSIM::GC::Diagnostics::KeepMagnetizationCurrent` is set; read by GCV-02).

**Failure behaviour.** Typed exits with species, position and reason: NULL stencil centre, refinement jump (AMR unsupported), \|B_h\| = 0 or non-finite at a marker in the deposit pass (as `ProcessCell` does for the kernel status).

**OpenMP / MPI.** The pass is serial over blocks in the first implementation. Parallelizing over blocks requires that a block writes only its own centres (true for the block-local accumulator) and that the flush of shared ghost centres is serialized; GCV-22 decides.

### 5.6 Cost (planning statement; measured in WI-4)
- Per GC marker and step: 1 builder call in the kernel input of `ProcessCell`, 1 in the deposit pass (fused in WI-4 by caching), 2 in the push (X, X*): 3–4 S₂ stencils of 27 reads, no tree search.
- Phase 1: 3 evaluations × (7 S₁ stencils + 6 `findTreeNode`) ≈ 21 stencils (roadmap 2f).
- Per step: one C₂ pass over the corners and two centre halo exchanges.

### 5.7 What changes in results
- GC OFF builds: nothing (compiled out); 24-test byte identity.
- GC builds with `S2_CENTRE`: B_h, ∇B_h and J_M change by design.
  - Uniform-B fixtures (GCV-03/05, GCV-06): B_h = B0·Σw_c, so only round-off changes (27-term sums).
  - GCV-04: truncation-level changes as predicted in §5.8.3.
  - GCV-01: as predicted in §5.8.2.
- GC builds with `PHASE1_P1_E`: bit-identical to the WI-2 source (the new code is not compiled).

### 5.8 Tests

#### 5.8.1 GCV-02 (roadmap label) — discrete identities of the S₂ pair in the production operators

| Field | Specification |
|---|---|
| ID / name | GCV-02, "adjoint B/M pair: identities I1–I4, div-free J_M, deposit and halo" |
| Purpose | Kernel/operator correctness and production wiring of WI-3: (I1)–(I4), div_h J_M = 0, and the assembled M equal to an independent deposit at every centre, including block, rank and periodic boundaries; the fold model at non-periodic faces |
| Production capability | `BuildBMStencil`, the S₂ L1 function, `DepositGCMagnetization` (deposit, reverse and forward halo), the J_M pass, `UpdateB` (C₁) |
| Entry points | `UpdateJMassMatrix` (calls the deposit and J_M passes); `UpdateB` with a driver-set E^{n+θ}; `GetGCMagneticFieldAndGradient` on a buffer holding ΔB; the J_M pass applied to a driver-filled M slot (thin adapter reusing a production function on test data, for I1); the diagnostic J_M copy |
| Configuration | new app `test/srcGCMagnetizationPair` (proposal); `S2_CENTRE`; NORM and SI; np 1 and np 4; cases **P** (periodic 8³, 2×2×2 blocks of 4³), **B** (non-periodic 8³, every face folded), **S** (shared storage: non-periodic 8³, 2×2×2 blocks of 4³ on **one rank**, with a non-uniform M so that J_M ≠ 0 at the corners shared by 2 blocks (face), 4 blocks (edge) and 8 blocks (the central vertex); np 1, and np 2 split across the x mid-plane so that the same face corners become distinct-object replicas) |
| Inputs | P: random centre B with \|B\| ≥ 0.5 B_ref (seeded, B_c = B_ref(ẑ + 0.3 r_c)), random corner E^{n+θ}, 4096 GC markers at random positions with random μ ∈ [0.5, 1.5]μ_ref and weights (seeded). B: uniform B0, uniform density on a face-symmetric quiet lattice (K = 2 per cell per direction), μ uniform. S: uniform B0 = B_ref ẑ, quiet lattice (K = 2) with μ_p = μ_ref(1 + 0.5 sin(2πx_p/L_x) cos(2πy_p/L_y)), so that M_c varies across every block face; v∥ = 0 and E = 0 at every level; no other species. Then Ĵ vanishes except for the GC response to the round-off gradient of the S₂ interpolant of a uniform field, and the stored corner current is J_M up to that bounded remainder |
| Independent oracle | Algebra for I1–I4 and I2 (evaluated with the production outputs and an oracle-side face-averaged divergence written from its definition); an independent Python implementation of B₂, the fold rule and the deposit for M_c^or = −(1/V)Σ_p μ_G w b_p w_c(X_p), with b_p from its own S₂ interpolation of the dumped B; for case B, the exact value J_M = 0 at every interior corner (the B₂ lattice sums are exact for any integer K: Poisson summation, the B-spline transform vanishes at non-zero integers; Part F confirms with exact rationals) |
| Units | Gaussian solver units (M in G, J_M in statA/cm² in SI; code units in NORM) |
| Frame / time | box frame; one deposit, one `UpdateB` per case (no time stepping) |
| Controls | seeds recorded; deterministic |
| Procedure | build; for each case and np: set the fields and markers, call `UpdateJMassMatrix`, dump M (all centres), J_M (diagnostic copy), B_h and b at the markers; set E^{n+θ}, call `UpdateB`, dump ΔB; fill M with B and call the J_M pass for I1; evaluate |
| Metrics | ρ_Ik = \|LHS − RHS\| / (Σ\|LHS terms\| + Σ\|RHS terms\|), k = 1, 3, 4; ρ_I2 = max_c \|div_h J_M\|·h / max\|J_M\|; ρ_M = max_c \|M_c − M_c^or\| / max\|M^or\|; case B: ρ_B = max over interior corners \|J_M\| / (c μ n/h); np 1 vs np 4: max\|ΔM\|/max\|M\|. **ρ_store** (case S): on the storage the solve reads, max_c \|CornerJ_c − c_G(C₂M^or)_c\| / max\|c_G C₂M^or\|, with CornerJ_c read after `UpdateJMassMatrix` returns. It is evaluated at every corner and reported per sharing multiplicity: the node's connection count 1, 2, 4, 8, plus distinct-object replicas at np 2 |
| Acceptance (proposed) | ρ_I1, ρ_I3, ρ_I4 ≤ 1e-10; ρ_I2 ≤ 1e-12; ρ_M ≤ 1e-12; ρ_B ≤ 1e-12; ρ_store ≤ 1e-12 in every multiplicity class; np 1 vs np 4 ≤ 1e-12 |
| A-priori support | sequential-sum forward error γ_n = nu/(1−nu), relative to the sum of magnitudes: I3/I4 with n ≤ 4096 + 81·512 ≈ 4.6e4 terms → 5.1e-12 ≤ 1e-11 ✓; I1 with n ≈ 3·8·512 + 3·8·729 ≈ 3e4 → 3.3e-12 ✓; I2: 24 terms per centre, 24u·8 = 2.1e-14 ≤ 1e-13 ✓; ρ_M: at most 27·8 marker terms per centre plus 8 halo terms → γ_250 ≈ 2.8e-14 ≤ 1e-13 ✓; ρ_B: the same bound on a difference of two M values → 5.6e-14 ≤ 1e-13 ✓; ρ_store: two parts. The J_M part is the ρ_M bound propagated through the 24-term C₂ scatter, γ_250 + γ_24 ≈ 3e-14 ≤ 1e-13 ✓. The Ĵ remainder of case S is the GC response to \|∇B_h\| ≤ 27·γ_27·B0·max\|B₂′\|/h. Its a-priori bound relative to c_G\|C₂M\| is computed by the planner from the kernel's p̂ and ∇B-drift terms at the declared μ, Δt and h. It must be ≤ 1e-13, otherwise ρ_store is ERROR "not decidable", declared before the run. A double add needs no bound: it gives ρ_store = 1, 3 or 7. np 1 vs np 4: summation order only, same bound ✓. The checker re-evaluates the sums of magnitudes in-run |
| Expected PASS | ρ ≈ 1e-15 … 1e-13 |
| Failure modes | weights of interpolation and deposit not identical (I3); C₂ coefficient pattern differs from C₁ᵀ (I1, I2); missing reverse or forward halo (ρ_M at block faces, np 4; O-2); J_M added once per block visit on shared corner objects (ρ_store = 1, 3, 7 in the multiplicity classes 2, 4, 8, at np 1; second review R2-4); J_M added after the reduction on one replica only (ρ_store at np 2 replicas); double reduction of CornerJ (O-3); fold not applied or applied to one side only (ρ_B, I3 in case B). The diagnostic J_M copy alone cannot detect a double add into `CornerJ`, so ρ_store reads the corner storage |
| AMR case | **SKIPPED — capability unavailable** (C-AMR) |
| Data / hashes | none / n/a |
| Predecessors | WI-1 gates; WI-2; D19, D25 |
| Artifacts | `test_output/gc_pic/GCV-02/<UTC>/` |
| Status | AGENTS.md |

(The roadmap's acceptance "≤ 10 × round-off floor of a null run" is replaced: a null run gives exactly 0 and cannot set a floor, §1.4.)

#### 5.8.2 GCV-01 v2 (roadmap: "GCV-01 re-run") — new definition required (D20)
**Why a v2.** The frozen GCV-01 per-node criteria (README §12: A1 interior nodes, A3 the periodic sawtooth sheet, ≤ 1e-10) use the option-E Galerkin projection as the discrete oracle. Any centre deposit spreads the sheet (`gc_bm_pair_accuracy.out.txt` Part E, exact, units cμ):

| node x | oracle (E) | D (S₁ + C₂) | S₂ + C₂ |
|---|---|---|---|
| −8 (sheet) | −15/8 | −103/72 | −265/216 |
| −7 | 1/8 | −7/72 | −43/216 |
| 7 | 1/8 | −7/72 | −43/216 |
| every other node | 1/8 | 1/8 (exact) | 1/8 (exact) |
| sum over all nodes | 0 | 0 | 0 |

So "as frozen" cannot pass. GCV-01 v2 keeps the fixture, the cases, the moments criteria M1/M2, the guard cases G1/G2 and every threshold, and replaces the discrete oracle:
- **A1'** (physical, unchanged meaning): interior nodes at least 2 cells from the sheet plane equal c μ n0 a (b × ĝ), ≤ 1e-10.
- **A3'** (exact discrete oracle of the new composition): every node equals c (C₂ S₂ᵀ deposit) computed independently in exact rational arithmetic by the oracle script (the values above in the 1-D reduction), ≤ 1e-10.
- **A3''** (sheet integral, composition-independent): the sum over the nodes within 2 cells of the sheet equals the CIC sheet integral, ≤ 1e-10.
- **SI integrity:** if F20 changes `LightSpeed`, the criterion \|c_code·1e-2·√(ε0μ0) − 1\| ≤ 1e-15 is replaced by \|c_code − 2.99792458e10\| = 0.
- **∇\|B\| case** (roadmap card): b = ẑ, \|B\| linear in x, uniform density: J_M is unchanged by ∇\|B\| for uniform μ n (M = −μ n b uniform); oracle 0 at interior nodes, ≤ 1e-12 relative to c μ n/h (exact for linear \|B\| with S₂).

The redefinition replaces an oracle that was specific to the old discretization by the exact oracle of the new one and keeps every threshold; it weakens nothing. It is declared in the GCV-01 README before the run and needs the user's approval (D20). Support: the GCV-01 README §11 round-off scale (unchanged, ≤ 2.2e-16 null, ≤ 1.04e-14 measured scale) and γ_n for the 27-centre deposit (≤ 3e-14) ≤ 1e-11 ✓.

#### 5.8.3 GCV-04 re-run (Phase-1 gate; definition and thresholds unchanged)
- Addendum A2 of the GCV-04 README, before the run: the replica of the declared scheme (`Lattice` in `gcv04_oracle.py`) is replaced by the S₂ operator, and the adapted start of (c) is re-solved with it. No threshold, case or constant changes.
- The WI-1 driver change (one `CaptureDepositElectricField()` call) is already in.
- **A-priori prediction** (`gcv04_replica_options.out.txt`, NORM):

| Group | Prediction under S₂ (frozen criteria) |
|---|---|
| b1, b2 | PASS, e_perp ≤ 1.2e-14 |
| c | PASS: e0/(h/R0)² = 0.1673, 0.1668, 0.1667, 0.1667 (identical to Phase 1); orbit max 1.274e-3, 2.815e-4, 7.106e-5, 1.837e-5 (bounds 3.98e-3 … 6.23e-5); C2 orders 2.004, 2.001, 2.000 |
| d1 | PASS: D1-map ≤ 5.6e-16; e_T and δε identical to Phase 1 to 4 digits; orders 2.00 |
| d2 | PASS: DT_order 2.002, 1.999, 1.991; DE_order 2.009, 1.996, 1.974; ψ drift ≤ 7.7e-4 (not gated) |
| a1–a3 | uniform fields: exact for every operator (not replayed) |

- The trajectories are not byte-identical to Phase 1 (new operator); the replica diagnostic is reported.

#### 5.8.4 GCV-03/GCV-05 re-run
Unchanged v3 definitions (uniform B: S₂ = S₁ up to round-off). Expected PASS with the Phase-1 gate scope of `PHASE1B_SOLVER_DESIGN.md` §5.

### 5.9 Effect on the GCV-06 v4 floor (Phase 3)
WI-3 changes the floor-relevant operations of `GCV06_V4_PLAN.md` §3: H3 (deposit cancellation: the B interpolant is a 27-term sum with marker-dependent weights), H4 (new centre halo summation) and possibly H1 (b from a different B_h). The GCV-06 fixture is plane-uniform, and S₂ of a plane-uniform B is plane-uniform in exact arithmetic, so WI-3 adds no x–y non-uniformity source beyond rounding. The v4 calibration must use the post-Phase-2 source (§12).

### 5.10 Risks
| Risk | Likelihood | Mitigation |
|---|---|---|
| Halo semantics of ghost centres (O-2) | medium | read before coding; GCV-02 np 4 |
| S₂ smoothing bias (h²/8)∇²B in current-carrying regions changes the drifts at O(h²) | certain, small | declared; GCV-12 (2 % criterion) measures it in a slab |
| d2 order margins (DE_order 1.974, DT_order 1.991 vs 1.8) | low | a-priori prediction; no fixture change allowed |
| Fold model wrong for a physical plasma edge | medium | per-face choice D25 |
| Performance of 27-centre stencils without caching | medium | WI-4 |

---

## 6. WI-4: performance and thread safety of the GC path (roadmap 2f)

### 6.1 Changes
1. **Single stencil.** With WI-3 every L1 evaluation is one 27-centre builder call with analytic weight gradients, without tree searches (Phase 1: 7 trilinear stencils and 6 `findTreeNode` per evaluation, l.8613–8634).
2. **Per-cell caching.** For S₂ the centre set {k−1, k, k+1}³ depends only on the cell of X, so the 27 centre pointers (and the 8 corner pointers of the E interpolation) are cached per cell:
   - in the deposit, `ProcessCell` iterates by cell;
   - in the push, the ECSIM mover loops iterate by block and cell (`pic_mover.cpp` l.756–760, l.1671, l.1778).
   The cache is a stack object passed down (`Mover_ECSIM_Implicit` gains an optional cache argument; the X* evaluation uses its own stencil). Weights are recomputed per marker, so cached and uncached evaluations are bitwise identical (same arithmetic, same order).
3. **Fusing the M deposit into `ProcessCell`** is not proposed: centre writes from `ProcessCell` would race between threads that process neighbouring cells (roadmap risk register). The separate pass of §5.5 stays until GCV-22 shows a deterministic alternative.
4. **Reuse of the kernel output between deposit and push** stays impossible: the push needs E^{n+θ} (roadmap 2f).

### 6.2 Thread-safety audit (to be done before GCV-22)
| Function | Requirement | State |
|---|---|---|
| `GetGCMagneticFieldAndGradient`, `GetGCElectricField`, `BuildBMStencil` | re-entrant: no `static` scratch, no shared writes | Phase-1 functions use stack objects; the stencil caches of `pic_interpolation_routines.cpp` are `thread_local` (its header, §3). The new builder is stack-only by design |
| `ComputeImplicitResponse` | pure | yes |
| `CaptureDepositElectricField`, `DepositGCMagnetization`, J_M pass | deterministic order | serial over blocks (§3.3, §5.5) |
| push hook (D24) | the callee is the driver's responsibility | documented |

### 6.3 Test card GCV-22 (new label, proposed here; the roadmap has none) — determinism of the GC path

| Field | Specification |
|---|---|
| ID / name | GCV-22 (proposed), "GC deposit/push determinism across threads and decompositions" |
| Purpose | Production wiring: the GC deposit (Ĵ, M, J_M, centre M) and push give the same results for OpenMP 1/4 threads, the MPI-multithread mover variant and np 1/4, within the declared summation-order bound; with a fixed layout, two runs are bitwise identical |
| Production capability | WI-1, WI-3, WI-4 code; every `UpdateJMassMatrix` variant reachable in GC builds; the ECSIM mover loops |
| Entry points | `PIC::TimeStep()`; dumps through thin adapters (as GCV-05) |
| Configuration | GCV-05 case C2 and the GCV-10 thermal case U; builds: MPI, MPI + OpenMP (`OMP_NUM_THREADS` 1 and 4), `_PIC_MOVER__MPI_MULTITHREAD_`; np 1 and 4 |
| Inputs | the frozen GCV-05 C2 fixture; the GCV-10 U fixture with a fixed seed |
| Oracle | invariance (results must not depend on the layout) |
| Units / frame / time | solver units; box frame; per step |
| Controls | fixed seeds; `ForceRepeatableSimulationPath=on`; `DeterministicParticleExchangeOrder` = true (upstream switch, `pic.h`) |
| Procedure | run every layout for 50 steps twice; compare the dumps |
| Metrics | (a) same layout, two runs: bitwise equality of all dumps; (b) layout A vs B: max\|Δ\|/max\|·\| per quantity |
| Acceptance (proposed) | (a) bitwise; (b) ≤ 1e-12 |
| A-priori support | (b) is a reordering of finite sums: γ_n with n ≤ 4e4 summands → 4.4e-12 per sum, which is above 1e-12/10. **The criterion (b) is therefore applied to the first step only** (one deposit, one solve; the reordering bound of one step is γ_n·(Σ\|terms\|/\|sum\|) ≤ 1e-13 for C2), and the later steps are reported. (a) needs no bound |
| Expected PASS | (a) bitwise for every layout with the deterministic exchange order; (b) ≤ 1e-14 at step 1 |
| Failure modes | data race in a new pass (non-reproducible (a)); missing halo for a layout (b at block faces); a variant of `UpdateJMassMatrix` that bypasses the capture or the M pass (b, and a missing snapshot exit) |
| Data / hashes | none / n/a |
| Predecessors | GCV-02, GCV-19 |
| Artifacts | `test_output/gc_pic/GCV-22/<UTC>/`, plus the profiling report (§6.4) |
| Status | AGENTS.md |

### 6.4 Profiling (reported, no gate)
Per GC marker per step, after WI-3/WI-4: deposit, push and M-pass times, against Lapenta2017 per particle; field-solve share separately. The roadmap's planning target (GC cost per marker ≤ 3× Lapenta2017) is a target to measure against, not an acceptance criterion.

---

## 7. WI-5: the −(m v∥/q) ∂_t b term of E* (roadmap 2b; D6 → D22)

### 7.1 Physics and the new finding P2-F4
Continuous first-order GC (Littlejohn 1983; Cary & Brizard 2009; Brizard & Tronci 2016, verified in the research report §5.1), SI form in code units:

```
B* = B + (m v/q) curl b ,   B*par = b.B* ,   E* = E - (mu/q) grad|B| - (m v/q) d_t b
dX/dt = (v B* + E* x b)/B*par ,   m dv/dt = q B*.E*/B*par ,   d_t b = (I - bb) d_t B/|B| ,   d_t|B| = b.d_t B
```

Energy along the motion, ε = ½mv∥² + μ\|B(X,t)\| (`dbdt_energy_identity.out.txt`, 20000 random states):

```
without the d_t b term:  d eps/dt = q E.dX/dt + mu d_t|B|                         (I-a, residual 5.6e-14)
with the d_t b term:     d eps/dt = q E.dX/dt + mu d_t|B| - m v d_t b.dX/dt         (I-b, residual 3.9e-14)
```

The field sources of Phase 1, J = q Ẋ + c∇×(−μb) + J_pol, return exactly qE·Ẋ + μ∂_t\|B\| to the field (the magnetization −μb does ∫M·∂_tB = −Σμ∂_t\|B\|). So the Phase-1 system without ∂_t b is energy-consistent at the continuous level; it lacks the ∂_t b drift and breaks Liouville at O(ε).

Adding the term alone leaves the source −m v∥ ∂_t b·Ẋ without a field counterpart. The counterpart is the moving magnetization, the B-variation of the m v∥ b·Ẋ term of the GC Lagrangian:

```
M_v = (m v/|B|)(I - bb) dX/dt        [code units: same as mu (J/T in SI)]
M_v . d_t B = m v dX/dt . d_t b      (I-c, residual 8.6e-13)
```

With J = qẊ + c∇×(−μb + M_v) + J_pol the balance closes again. The proposal §5.3 already names "the moving-dipole contributions neglected here at first order" with Brizard & Tronci (2016) as the variational foundation; the roadmap's 2b did not carry it into the design. Size: \|m v∥ ∂_t b·Ẋ\| relative to \|qE·Ẋ\| + \|μ∂_t\|B\|\| is O(ε) in the drift ordering (median 5.8e-3 in the unordered random sample, not a regime value). **Open item O-4:** confirm the sign and form of M_v against the guiding-centre magnetization of Brizard & Tronci (2016) before coding (derivation gate G-2b).

### 7.2 Options for D22 (re-decision of D6)
| Option | Content | Continuous energy | Discrete energy (this channel) | Liouville | Cost |
|---|---|---|---|---|---|
| A0 | keep the term omitted (Phase 1) | exact | exact | broken at O(ε) | 0; but GCV-17 is a guard criterion (roadmap §1.4) and would have nothing to test |
| A1 | route A, lagged ṡ, no M_v (roadmap 2b as written) | **broken** at O(ε) | broken | broken at O(Δt) | +3 doubles per marker |
| **A2** | route A, lagged ṡ, plus M_v from the committed (lagged) velocity | exact | O(Δt²) per step, O(Δt) per unit time (§7.3) | broken at O(Δt) | +3 doubles per marker, M_v in the WI-3 pass |
| A3 | A2 with a time-centred ṡ from a third centre B buffer (B^{n−2}) | exact | O(Δt³) per step from ṡ, O(Δt²) from the lagged M_v velocity | broken at O(Δt²) | + one centre B buffer |
| B | implicit route (Phase 4, roadmap) | exact at convergence | exact at convergence | exact | nonlinear iteration |

**Recommendation:** A2 behind the switch `_PIC_GC_DBDT_MODE_` = OFF (default) / LAGGED, gated by G-2b, GCV-17 and the GCV-10 ∂_t b channel. The default changes only by user decision after these PASS. A3 only if GCV-17 shows the lag limits accuracy. A1 is not recommended: it degrades a property (continuous energy consistency) that Phase 1 has.

Note on the roadmap's second-order variant ("Adams–Bashforth with two stored values"). Extrapolating ṡ from the marker's previous deposit mixes two positions: ṡ(t^{n−1/2}, X^{n+1/2}) and ṡ(t^{n−3/2}, X^{n−1/2}). It is second order only for spatially uniform ∂_t b (where `dbdt_energy_identity.out.txt` shows orders 1.98–2.00 against 0.99–1.00 for the lag). In general the shift VΔt·∇ṡ makes it first order. A fixed-X second-order variant needs B^{n−2} (A3).

### 7.3 Discrete equations (A2)
**Deposit, end of step n−1** (non-AVX `ProcessCell` GC branch, before the kernel call; code units). Per GC marker at X_p = X_p^{n+1/2}, through the L1 function on both centre buffers (at that moment `CurrentBOffset` = B^n and `PrevBOffset` = B^{n−1}):

```
sdot_p = [ b^n(X_p) - b^{n-1}(X_p) ] / dt         (stored in the new particle slot, 3 doubles; ~ d_t b(t^{n-1/2}, X^{n+1/2}))
```

**Kernel** (new optional argument `const double* sdot`; `nullptr` reproduces Phase 1 bit for bit):

```
e_s   = -(m v_par^n / q) sdot_p
E*    = E^{n+theta} - (mu/q) grad|B| + e_s
p_hat += (dt/2)(q/m) (B*.e_s)/B*par ;     V_hat += (dt/2)(q/m)((B*.e_s)/B*par) h + (e_s x b)/B*par ;     A unchanged
```

The mass-matrix pattern and A are unchanged, because e_s does not depend on E^{n+θ}. The kernel identity generalizes exactly (I-d, residual 1.0e-13):

```
q E^{n+theta}.V_bar = m v_bar (v^{n+1} - v^n)/dt + mu V_bar.grad|B| + m v^n sdot_p.V_bar       (polarization OFF; add the POL channel with it ON)
```

**Push, step n.** The same kernel with the stored ṡ_p at X^{n+1/2}. The R1 transport velocity at X* uses the same stored ṡ_p with v_par_n := v∥^{n+1} (ṡ frozen per marker over the step; declared).

**Field side** (WI-3 deposit pass, Gaussian units). M_v is deposited at the centres with the S₂ weights, from the state committed by the push of step n−1:

```
M_c += (1/V_c) sum_p ( m_G w_p v_par,G^n / |B_h,G(X_p)| ) (I - b_p b_p) V_p,G w_c(X_p)      (V_p = the committed transport velocity, SetV; |B_h,G| in G)
```

**Discrete defect of the channel.** By the field energy theorem the field gains −ΔtV Σ_n J_Mv,n·E_n^{n+θ} = V Σ_c M_v,c·ΔB_c = Σ_p m_v,p·ΔB_h(X_p). Here m_v,p = (m w_p v∥^n/\|B\|)(I − bb)V_p^lag is the per-marker moving moment (the I3/I4 identities applied to M_v). The particles lose Σ_p m w_p v∥^n ṡ_p·V̄_p Δt. The channel's contribution to the total energy change is the field gain minus the particle loss (second review, §18 R2-1; the earlier text had the opposite sign):

```
R_db = sum_p w_p [ (m v^n/|B|)(I - bb) V_p^lag . dB_h(X_p) - m v^n sdot_p.V_bar_p dt ]     [code units: NORM normalized, SI J]
R_db,solver = K_E R_db,   K_E = 1 (NORM),  1e7 erg/J (SI)                                    [solver units, as W of section 8.1]
```

R_db is O(Δt²) per step, because ṡ_pΔt = b^n − b^{n−1} while ΔB_h/\|B\| ≈ b^{n+1} − b^n (a second difference), and V^lag − V̄ = O(Δt). That order is a claim for G-2b item 2 to derive per GCV-10 fixture (§8.2); it is not assumed. R_db is computed from the state by the GCV-10 oracle (§8.1) and enters the closure only as R_db,solver. Liouville: ∂_t B*∥ + ∇·(B*∥Ẋ) + ∂_v(B*∥ v̇∥) = 0 needs the time-centred ∂_t b; the lag breaks it at O(Δt) (declared, roadmap 2b).

**Storage and failure behaviour.**
- Particle slot (3 doubles) only when `_PIC_GC_DBDT_MODE_` ≠ OFF (GC builds); an existing particle-buffer layout is unchanged otherwise.
- The first deposit after initialization or injection has no B^{n−1} for the marker's history: ṡ_p is set from the two buffers as they are. At t = 0 the driver must have set both buffers consistently, otherwise ṡ_p is wrong; the run manifest records whether both buffers were initialized (typed warning if `PrevBOffset` was never written).
- A non-finite ṡ is a typed exit.

### 7.4 Derivation gate G-2b (before coding; reviewed by the user)
1. The sign and form of M_v (O-4) and its Gaussian conversion.
2. The exact discrete channel R_db and its order.
3. The interplay with the linear polarization model, which itself does not conserve ½m\|v_E\|² when b or \|B\| vary (P2-F5, §8.1). Decide whether ∂_t b and the B-variation of the polarization drift are added together.
4. The gyrotropic moments: M_v contributes to the mass flux at O(m_e/m_i)·O(ε); proposed to omit, declared.

### 7.5 Test card GCV-17 (roadmap label) — the ∂_t b drift

| Field | Specification |
|---|---|
| ID / name | GCV-17, "GC drift from the time-dependent field direction" |
| Purpose | Verify that the production push with `LAGGED` reproduces the drift and v∥ of the continuous GC model with ∂_t b, at the declared order in Δt; negative control without the term |
| Production capability | WI-5 kernel option; deposit-side ṡ evaluation and storage; push |
| Entry points | GCV-04-type direct push driver (`test/srcGCOrbits` pattern); `UpdateJMassMatrix` each step (production deposit computes ṡ_p; its Ĵ/M are not used; D1 guard opt-in); `ECSIM::UpdateB` advances B from the prescribed E (exact for linear E); `CaptureDepositElectricField` |
| Configuration | new app or new cases in `test/srcGCOrbits` (proposal: new cases e1, e2 under an addendum, existing cases frozen); NORM and SI; np 1; θ = ½; polarization ON |
| Inputs | uniform rotating field B(t) = B_⊥(cos ωt x̂ + sin ωt ŷ) + B_z ẑ, ∂_tB = ω ẑ × B, with the Faraday-consistent E = −½ ∂_tB × r + E_0 (E_0 uniform, giving an E×B drift); e1: B_z = 0.5 B_⊥, E_0 = 0; e2: E_0 ⊥ B(0) with v_E = 0.05 v⊥0; one electron marker, v∥0 = 0.5 v⊥0, μ from v⊥0; Ω0Δt ≥ 1; ωΔt ∈ {0.2, 0.1, 0.05, 0.025} at a fixed physical time T = 4·2π/ω |
| Independent oracle | (O1) RK4 integration of the continuous model actually declared (Littlejohn + ∂_t b + linear polarization drift) with the exact analytic fields and Δt_ref = Δt/1000, written independently in the oracle script (pattern `gcv04_oracle.py` `rk4_gc`); the ∂_t b part isolated by a second oracle run with the term removed: ΔX_db = X_or(T) − X_or,no-db(T). (O2, model validation, not gated) full-orbit Boris at Ω_eΔt ≤ 0.05, gyro-averaged |
| Units / frame / time | code units; box frame; row k = X^{k+1/2}, v∥^k |
| Controls | deterministic, one marker |
| Procedure | for each Δt level: run to T; evaluate e_db = \|X_code(T) − X_or(T)\| / \|ΔX_db\| and e_v = max_k \|v∥,code − v∥,or\|/v⊥0 |
| Metrics | e_db, e_v per level; observed orders between consecutive levels |
| Acceptance (proposed) | e_db ≤ 2ωΔt at every level and observed order of e_db ≥ 0.9 (LAGGED); negative control (OFF): e_db ≥ 0.5 (the term is missing) |
| A-priori support | the lag error of ṡ is ωΔt(1 + O(ωΔt)) relative (`dbdt_energy_identity.out.txt`: 0.396, 0.200, 0.0999, 0.0500, 0.0250 at ωΔt = 0.4 … 0.025, order → 1.000); the factor 2 is GCV-04's BOUND_FACTOR convention; the RK4 reference error at Δt/1000 is ≤ 1e-10 relative, far below the bound/10. **Before the freeze the GCV-17 planner must replay the scheme replica (GCV-04 replica + kernel option) and confirm e_db ≤ ωΔt with ≥ 2× margin; otherwise the bound is re-derived before any run** |
| Expected PASS | e_db ≈ ωΔt, order ≈ 1.0; e_v small (E∥ effects identical in oracle and code to O(Δt²)) |
| Failure modes | sign of the term (e_db ≈ 2); buffer mix-up B^n/B^{n−1} at the deposit (e_db ≈ 1 or wrong sign); ṡ not stored or not read (e_db ≈ 1); R1 evaluating ṡ at X* (inconsistent with the declared frozen ṡ; replica diagnostic) |
| Data / hashes | none / n/a |
| Predecessors | G-2b reviewed; GCV-04 re-run PASS (WI-3 source); D22 = A2 |
| Artifacts | `test_output/gc_pic/GCV-17/<UTC>/` |
| Status | AGENTS.md |

---

## 8. WI-6: energy budget (GCV-10) and diamagnetic slab (GCV-12)

### 8.1 Energy functional and channels (semi-implicit scheme, θ = ½, periodic)
**Functional** (solver units; NORM code units; SI erg):

```
W^n = W_F^n + W_i^n + W_gc^n
W_F^n  = sum_cells V [ |E^n(corner i,j,k)|^2 + |B^n(centre i,j,k)|^2 ] / (8 pi)          (the pairing of UpdateE, l.6735–6740)
W_i^n  = sum_ions  m_G |v^n|^2 / 2
W_gc^n = sum_GC w [ m (v_par^n)^2/2 + mu |B_h^n(X^{n+1/2})| + m |E_perp^n(X^{n+1/2})|^2 / (2 |B_h^n(X^{n+1/2})|^2) ]   (converted to solver units)
```

The last term is present with polarization ON (proposal §5.4; Phase-1c F7 completion). E_⊥ uses b^n.

**Exact channels** (identities at fixed X^{n+1/2} and b^n; θ = ½):

| Channel | Identity |
|---|---|
| F (field) | W_F^{n+1} − W_F^n + ΔtV Σ_c J̄_c·E_c^{n+θ} = 0, with J̄ = Ĵ + M E^{n+θ}; requires (I1) and periodicity |
| I (ions) | ½m(\|v^{n+1}\|² − \|v^n\|²) = q v̄·E^{n+θ}Δt (ECSIM) |
| G (parallel + E×B; GC-only velocity V_gc = V̄ − v_pol in **both** terms) | q w E^{n+θ}·V_gc Δt = w[½m((v∥^{n+1})² − (v∥^n)²)] + μ w V_gc·∇\|B_h^n\| Δt. This is the kernel identity of `PHASE1_DESIGN.md` §2.3, which is stated there without polarization: with polarization ON it holds for the GC part only. Check with the production kernel header (`phase2_checks/gcv10_gchannel_kernel.out.txt`, 20000 random states, θ = ½, polarization ON): max relative residual 1.2e-13. The earlier form, with V̄ in the mirror term, leaves exactly −μ w v_pol·∇\|B_h^n\|Δt (max 0.82 relative; second review, §18 R2-1) |
| POL | q w E^{n+θ}·v_pol Δt = ½ m w (\|E_⊥^{n+1}\|² − \|E_⊥^n\|²)/\|B_h^n\|² at X^{n+1/2}, b^n (at θ = ½: E^{n+θ} = (E^n + E^{n+1})/2 and E^{n+1} − E^n = 2(E^{n+θ} − E^n)) |
| BET | (I4): ΔtV Σ_n J_M,n·E_n^{n+θ} = Σ_p μ w b^n·ΔB_h(X^{n+1/2}) |

**Remainders** (not exact; each is computed from the stored state by the oracle; all in solver units before summing):

```
R_bet2  = sum mu w [ |B_h^{n+1}| - |B_h^n| - b^n.dB_h ](X^{n+1/2})   >= 0        (convexity; ~ mu|dB_perp|^2/(2|B|))
R_disp  = sum mu w [ |B_h^{n+1}(X^{n+3/2})| - |B_h^{n+1}(X^{n+1/2})| - V_gc.grad|B_h^n|(X^{n+1/2}) dt ]     (GC-only velocity, as in G)
        = R_tr + R_polmu
  R_tr     = sum mu w [ |B_h^{n+1}(X^{n+3/2})| - |B_h^{n+1}(X^{n+1/2})| - V_bar.grad|B_h^n|(X^{n+1/2}) dt ]   (transport discretization)
  R_polmu  = sum mu w v_pol.grad|B_h^n|(X^{n+1/2}) dt                                                     (model term, below)
R_polB  = sum (m w/2) [ |E_perp^{n+1}|^2/|B_h^{n+1}|^2 (X^{n+3/2}, b^{n+1}) - |E_perp^{n+1}|^2/|B_h^n|^2 (X^{n+1/2}, b^n) ]
          (contains both the change of 1/2 m|v_E|^2 with B and its spatial transport from X^{n+1/2} to X^{n+3/2})
R_db    = (WI-5 only) K_E x [field gain - particle loss], section 7.3
closure:  W^{n+1} - W^n = R_bet2 + R_disp + R_polB + R_db,solver + (round-off of the exact channels)
```

Derivation of the closure (θ = ½, periodic). Sum the channels F, I, G, POL and BET, and split μ\|B\| along the step as μ[\|B^{n+1}(X^{n+3/2})\| − \|B^{n+1}(X^{n+1/2})\|] + μ[\|B^{n+1}(X^{n+1/2})\| − \|B^n(X^{n+1/2})\|]. Every work term then cancels between the particles and the field. What remains is the three remainders, with R_disp defined through V_gc. The earlier text was internally inconsistent: it wrote V̄ in the mirror term of G and in R_disp. That makes G fail as an identity and leaves R_polmu out of the closure.

**Continuous model terms** (polarization ON). The linear polarization model of Phase 1 (`PHASE1_DESIGN.md` §2.2, proposal §5.1: only ∂_tE at fixed X, b) is not energy-consistent by itself. Along the motion of the continuous model,

```
d/dt W_total = mu v_pol.grad|B|  +  D_pol  +  V.grad( m|v_E|^2/2 )
D_pol = -(m/|B|^2)(b.E)(E_perp.d_t b) - m|v_E|^2 d_t|B|/|B|        (B variation at fixed X; P2-F5)
```

All three terms are Δt-independent per unit time.
- **R_polmu/Δt → Σ μ w v_pol·∇\|B\|.** The polarization drift carries the marker across ∇\|B\|, and no force term pays for this; it is O(ε²) in the drift ordering.
- **R_polB/Δt → Σ w[D_pol + V·∇(½m\|v_E\|²)].** The second term is the spatial transport of polarization energy. The earlier S_pol reference used D_pol alone and so did not converge whenever E⊥ is non-uniform (second review, §18 R2-1).

O-5 (a consistent polarization model) is the physics item that would remove these terms. Until then GCV-10 accounts for them explicitly.

**Two a-priori facts** (`gcv10_channels_check.out.txt`):
- **R_bet2 ≥ 0 every step** (0 negative samples in 20000; ratio to μ\|ΔB_⊥\|²/(2\|B\|) → 1). It is a secular energy gain of O(Δt²) per step, O(Δt) per unit time, whenever B_⊥ varies in time. A total-energy criterion "order ≥ 1.8 per unit time" (roadmap §2g) is therefore not supported a priori.
- **The linear polarization model does not conserve ½m\|v_E\|² when \|B\| or b vary** (P2-F5). The continuous defect is

  ```
  D_pol = d/dt(m|v_E|^2/2) - q E.v_pol = -(m/|B|^2)(b.E)(E_perp.d_t b) - m|v_E|^2 d_t|B|/|B|
  ```

  (formula vs finite difference: 1.8e-7, the O(h²) truncation of the check). It is independent of Δt, so R_polB converges to ∫[D_pol + V·∇(½m\|v_E\|²)] dt, not to 0. This is a model property: the convective and ∂_tB parts of the polarization drift are neglected (proposal §5.1). **Open physics item O-5:** whether Phase 2 or Phase 4 adds the B-variation and the convective part of the polarization drift. Until then, GCV-10 accounts for D_pol, the transport term and R_polmu explicitly.
- **The staggered functional makes R_tr first order** (second review, §18 R2-2; `phase2_checks/rdisp_order.out.txt`, exact rational arithmetic). On the axis of a static mirror field the production push reduces to kick-drift leapfrog: b = ẑ, ∇×b = 0, E = 0, V_t(X*) = v∥^{n+1}ẑ. There R_tr = μ U′ Δt (v∥^{n+1} − v̄∥) with U = \|B\| on the axis.
  - Linear mirror \|B\| = B0(1 + z/L): each step gives exactly −(μU′)²Δt²/(2m). The sum over a fixed T is −(μU′)²TΔt/(2m): −6.25e-2, −3.125e-2, … at Δt = 1/4, 1/8, … (μ = m = B0 = 1, L = 4, T = 8). This is the reviewer's −0.01, −0.005, −0.0025 pattern.
  - Bottle \|B\| = B0(1 + z²/L²): max_t\|Σ R_tr\| = 1.54e-2, 7.87e-3, 3.98e-3, 2.00e-3, 1.00e-3 (orders 0.97–0.996), bounded and oscillating.
  - Cause: Σ_n R_tr telescopes to the change of the staggered functional ½m(v∥^n)² + μ\|B(X^{n+1/2})\|, whose μ\|B\| term is evaluated Δt/2 away from t^n. The leading O(Δt) offset is +(Δt/2)·μ U′ v∥, a state function: bounded for bounce orbits, growing for steady acceleration.
  - The time-centred functional ½m(v∥^n)² + ½μ[\|B(X^{n−1/2})\| + \|B(X^{n+1/2})\|] is conserved exactly in the linear field and to O(Δt²) in the bottle (max deviation 4.9e-4 → 1.9e-6, ratio 4 per halving). Its O(Δt²) residual is ¼μ\|B\|″Δt²(v∥^n)².
  - The first order is therefore a property of the **declared functional with the declared staggering**, not a defect of the push. The earlier prediction "S_disp order 2 by time reversibility" was wrong.

### 8.2 Test card GCV-10 (roadmap label) — energy budget of the semi-implicit scheme (D27)

| Field | Specification |
|---|---|
| ID / name | GCV-10 (semi-implicit), "energy-channel closure of GC electrons + full-orbit ions in ECSIM" |
| Purpose | Conservation: every exact channel holds to round-off on the production path; the total energy change equals the sum of the predicted remainders; each remainder has its predicted sign and order |
| Production capability | WI-1 to WI-3 (and WI-5 for case W-db); ECSIM step; Lapenta2017; the production energy diagnostic (cross-check only) |
| Entry points | `PIC::TimeStep()`; dumps (corner E levels, centre B buffers, Ĵ, M, J_M diagnostic copy, markers); push hook (D24) for V̄, v̄∥ per marker |
| Configuration | M-lin, M-bot: GCV-04-type driver (prescribed fields, no solve; `CaptureDepositElectricField` as in GCV-04), NORM and SI, np 1, `S2_CENTRE`. U, W, G, W-db: new app `test/srcGCEnergyBudget` (proposal); periodic 8³ box (2×2×2 blocks of 4³); NORM and SI; np 1 (np 4 repeat of one case); θ = ½; polarization ON (OFF control); `S2_CENTRE`; `BlockJacobiMass` + restarts + `Error` policy with the GCV-05 v3 τ rule |
| Inputs | **M-lin**, **M-bot** (deterministic single-marker fixtures; second review, §18 R2-2): one GC electron on the axis of a static, divergence-free mirror field with prescribed fields and no solve (GCV-04-type driver, `test/srcGCOrbits` pattern). M-lin: linear \|B\| = B0(1 + z/L) on the axis, B = B0[(1 + z/L)ẑ − (xx̂ + yŷ)/(2L)]. M-bot: the GCV-04 d1 bottle fixture. E = 0. Here only G and R_tr act, and their order is known in closed form (§8.1). **U** thermal box: uniform B0 oblique, GC electrons with Maxwellian v∥ and μ (T∥ = T⊥), full-orbit ions (Maxwellian), 2³ markers per cell per species, seed recorded. **W**: U plus a transverse k ∥ B0 perturbation (GCV-06 eigenmode shape) at \|Ω_e\|Δt ≤ 1 (converging solver class). **G**: the GCV-12 slab equilibrium. **W-db**: W with `_PIC_GC_DBDT_MODE_` = LAGGED (after WI-5). Δt levels Δt₀/2^k, k = 0…3 (M-lin, M-bot: k = 0…4), at a fixed physical time T |
| Independent oracle | Algebra of §8.1, evaluated by an independent script from the dumps: its own interpolation (S₂ and the corner trilinear), its own sums, its own D_pol from the two B buffers and the E levels; it uses the production values only as data |
| Units | solver units; energies normalized by W^0 |
| Frame / time | box frame; row n = transition n → n+1 |
| Controls | seeds recorded; ≥ 3 seeds for U and W (statistics of the remainders reported, not gated) |
| Procedure | run each case and Δt level; per transition evaluate the channel residuals, the remainders and the closure; per level accumulate the remainders over T |
| Metrics | ρ_ch = max_n \|channel residual\|/W^0 for F, I, G (with V_gc), POL, BET. ρ_cl = max_n \|ΔW − ΣR\|/W^0, with ΣR = R_bet2 + R_disp + R_polB (+ R_db,solver for W-db), all in solver units. s_bet = min_n R_bet2/(Σμw\|B\|). S_bet(Δt) = Σ_n R_bet2/W^0 over T. S_tr(Δt) = max_t \|Σ_{n<t} R_tr\|/W^0. S_pol(Δt) = \|Σ_n (R_polB − [D_pol + V̄·∇(½m\|v_E\|²)]_n Δt)\|/W^0 over T, where the transport term is evaluated by the oracle at X^{n+1/2} from its own interpolation. Reported only: Σ_n R_polmu/W^0 (the model term) and the time-centred-functional deviation of §8.1 (M-lin, M-bot). Production cross-check: \|W_prod − W_oracle\|/W^0. M-lin also has the closed-form check e_lin = max_N \|Σ_{n<N} R_tr + (μU′)²NΔt²/(2m)\|/\|(μU′)²TΔt/(2m)\| |
| Acceptance (proposed) | ρ_ch ≤ 1e-10 and ρ_cl ≤ 1e-10 at every step; s_bet ≥ −1e-14; production cross-check ≤ 1e-10; for G (static): S_bet = 0 and S_pol = 0 to round-off. **Order items** (S_bet, S_tr, S_pol, and for W-db the order of Σ R_db): each threshold is (predicted order − 0.1). The prediction must be **derived for that fixture and that energy functional** before the freeze; no order is assumed from a different fixture or functional. Known now: S_tr has order 1 in M-lin (exactly) and M-bot (0.97–0.996, §8.1), so its threshold there is ≥ 0.9, and e_lin ≤ 1e-10. For U, W, G and W-db the planner derives each order with a replica of the declared scheme (O-9). An item without a supported prediction, or whose prediction falls within 0.2 of the order it must distinguish, is ERROR "not decidable", listed before the run |
| A-priori support | Channel sums: γ_n with n ≤ 4096·2 markers + 729 corners·81 → 6e4 terms, relative to Σ\|terms\| ≤ W^0·O(1): 6.7e-12 ≤ 1e-11 ✓. Cross-check: two sums of ≤ 1e4 terms, 2.2e-12, which is **not ≤ 1e-13**, so the cross-check threshold is 1e-10 (support 2.2e-12 ≤ 1e-11 ✓). e_lin: a per-step R_tr in double precision would not be decidable. It is a difference of O(\|B\|) values, so its rounding relative to (μU′Δt)²/(2m) is ≈ 1e-10 at Δt = 1/64. The oracle therefore evaluates R_tr in exact rational arithmetic on the stored double states: the position terms then telescope, and only the push's own rounding of v̄∥ per step and of the end positions remains. Estimate: ≤ 1e-12 relative to (μU′)²TΔt/(2m). The planner computes this bound before the freeze, and it must be ≤ 1e-11; otherwise e_lin is ERROR "not decidable". Orders: S_bet ∝ Δt by §8.1 where ΔB per step is ∝ Δt with a Δt-independent field history (W; for U the noise spectrum depends on Δt, so the replica decides). S_tr: first order, from the staggering of the functional (§8.1; derived exactly on the axis); the earlier claim "S_disp ∝ Δt² by time reversibility" is withdrawn (second review R2-2). S_pol: the Riemann-sum error of the model term, to be derived per fixture. **The planner must replay these orders with a replica of the declared scheme before the freeze** (O-9) |
| Expected PASS | ρ ≈ 1e-14 … 1e-13; s_bet ≥ 0; S_tr order ≈ 1 (M-lin exactly 1, e_lin ≤ 1e-12); S_bet and S_pol at their derived orders; production cross-check ≈ 1e-14 |
| Failure modes | non-adjoint C₁/C₂ (F, BET); E^n of the push ≠ deposit (POL; WI-1); option E still active (BET mismatch at O(h)); missing ½m\|v_E\|² in the production diagnostic (cross-check, F7/1c); a remainder with the wrong sign (implementation error in the oracle or the code); V̄ instead of V_gc in the G channel (ρ_ch(G) ≈ \|μ v_pol·∇\|B\|\|Δt/W^0, polarization ON); R_db with the sign of the earlier text or in code units in SI (ρ_cl, W-db) |
| Data / hashes | none / n/a |
| Predecessors | GCV-02, GCV-04 (WI-3 source), GCV-19, Phase-1c F24; for W-db: GCV-17 |
| Artifacts | `test_output/gc_pic/GCV-10/<UTC>/` |
| Status | AGENTS.md; an order item with a predicted order below its threshold is ERROR before the run |

This replaces the roadmap's "exact channels ≤ 1e-10 relative per step; total \|ΔW/W\| per unit time converges with order ≥ 1.8" (roadmap edit E-5). The exact-channel part is kept; the total-order part becomes the closure and the per-remainder orders, which are supported a priori. Weakening check: the closure is stricter than an order criterion (it accounts for every unit of energy at every step), and no previously frozen GCV-10 criterion exists (GCV-10 has never been frozen or run). The second review (§18 R2-2) showed that the proposed "S_disp order ≥ 1.8" rested on a wrong prediction. The staggered functional gives a first-order remainder, which is a property of the scheme and its functional. The order items are therefore tied to per-fixture derivations; this corrects an unfrozen proposal and weakens nothing that was frozen.

### 8.3 Test card GCV-12 (roadmap label) — diamagnetic slab equilibrium

| Field | Specification |
|---|---|
| ID / name | GCV-12, "diamagnetic slab: GC magnetization + ∇B-drift current and pressure balance" |
| Purpose | Model physics: the GC current (∇B drift + J_M of the S₂ pair) carries the diamagnetic current b×∇p⊥/B and supports B²/8π + p⊥ = const |
| Production capability | the full GC + ECSIM step with WI-1 to WI-3 |
| Entry points | `PIC::TimeStep()`; thin dumps |
| Configuration | periodic box 64×4×4 cells (x the gradient direction), NORM and SI, np 1 and 4, θ = ½, polarization ON |
| Inputs | B = B_z(x) ẑ with B_z²/8π + p⊥(x) = P_0, p⊥(x) = p̄(1 + a cos kx), kh = 2π/64, a = 0.1; GC electrons with uniform density n, μ(x) = p⊥(x)/(n\|B(x)\|), symmetric quiet v∥ pairs (±v∥ at T∥ = p̄/n); full-orbit ions cold, uniform; E⁰ = 0; ρ_e/L ≤ 0.01 (L = 1/k) |
| Independent oracles | (O1) analytic: J_y(x) = c p⊥′(x)/B(x), B_z(x) from pressure balance; (O2) independent numerical reference: the same slab with full-orbit electrons (Lapenta2017) at \|Ω_e\|Δt ≤ 0.2, gyrophases random, ≥ 8 seeds |
| Units / frame / time | solver units; box frame; profiles averaged over y, z and over the last 10 % of the run |
| Controls | GC run deterministic; FO reference ≥ 8 seeds (mean ± standard error) |
| Procedure | run N steps covering ≥ 5 ion gyroperiods; dump J_y(x), B_z(x); compare with O1 and O2 |
| Metrics | e_J = max_x \|J_y − J_y,or\|/max\|J_y,or\|; e_B = max_x \|B_z − B_z,or\|/(B_max − B_min); d_FO = \|profile_GC − ⟨profile_FO⟩\|/σ_FO |
| Acceptance (proposed, roadmap values) | e_J ≤ 2 %, e_B ≤ 2 %; d_FO ≤ 3 (combined statistical error) |
| A-priori support | S₂ smoothing (kh)²/8 = 4.8e-3 for kh = 2π/32 but 1.2e-3 for kh = 2π/64 ≤ 2e-3 ✓ (hence 64 cells); CIC current deposit (kh)²/12 = 8e-4 ✓; GC model error vs FO O((ρ_e/L)²) = 1e-4 ✓; deterministic GC run, no noise. **Open item O-6:** the a-priori error of the FO reference (finite Ω_eΔt, gyrophase noise per seed) must be bounded by its planner to ≤ 0.2 % of the profile amplitude before the freeze; otherwise d_FO is not decidable |
| Expected PASS | e_J, e_B ≈ 0.1–0.3 %; d_FO ≤ 1 |
| Failure modes | missing or wrong-sign J_M (e_J ≈ 100 %, cf. F2); option-E vs S₂ mismatch at the profile extrema; non-equilibrium drift of E (E growth reported) |
| Data / hashes | none / n/a |
| Predecessors | GCV-01 v2, GCV-02, GCV-10 (U and G cases) |
| Artifacts | `test_output/gc_pic/GCV-12/<UTC>/` |
| Status | AGENTS.md |

---

## 9. WI-7: GC injection (roadmap 2c; D14 → D26)

### 9.1 Problem (P2-F6)
- Injection runs at the start of `PIC::TimeStep` (`pic.cpp` l.177), before the field solve of the step (l.264). At that moment `OffsetE_HalfTimeStep` holds E^{n−1+θ} and `PrevBOffset` holds B^{n−1}.
- The partial-step entry point of the roadmap (D14-ii, "push with the R1 equations with Δt → τ, polarization OFF") would therefore read the field of the previous step, and its current would not be in any solve.
- Today `_PIC_INIT_PARTICLE_MODE__MOVE_` (`pic_pbuffer.cpp` l.1174–1178) calls `DispatchParticleMover` with τ = Δt·rnd, and `Mover_ECSIM_Implicit` stops (l.980). `_PIC_INIT_PARTICLE_MODE__ADD2LIST_` silently adds a GC marker that is pushed in step n without having been deposited for the solve of step n: an undetected one-step inconsistency.

### 9.2 Options for D26 (re-decision of D14)
| Option | Content | First-step consistency | Timing error |
|---|---|---|---|
| (i) roadmap | ADD2LIST at the start of the step | no (one push not in the solve) | O(Δt) |
| (ii) roadmap | partial push with polarization OFF at injection time | no; wrong field level (P2-F6) | O(Δt²) at best |
| (iii) | ADD2LIST at the start of the step plus an incremental deposit of the new markers before the solve | yes | O(Δt) |
| **(iv)** | **inject just before the deposit** (between rows 11 and 12 of §1.2) with a position-only pre-step | **yes, automatically** (the regular deposit includes the marker) | O(Δt²) |

**Recommendation: (iv).** It needs no partial push, no incremental deposit and no extra reduction, and it keeps polarization ON.

### 9.3 Design of (iv)
- **Entry point.** New callback `ECSIM::GCInjectionBeforeDeposit` (default `nullptr`; bit-identical when unset), called in `ExecutionTrackFieldSolverECSIM` immediately before `UpdateJMassMatrix` (`pic_time_step.cpp` l.634).
- **Fields at that moment.** E^{n+1} (`CurrentEOffset`), B^{n+1} (`CurrentBOffset`): the fields the deposit reads.
- **State given to the marker.** It joins the markers just pushed to X^{n+3/2} with v∥^{n+1}:
  - a particle entering through the face at t_e ∈ (t^{n+1/2}, t^{n+3/2}] gets X = X_f + τ V_in(X_f), τ = t^{n+3/2} − t_e, uniform in (0, Δt];
  - V_in = v∥ b + v_E + v_∇B + v_c from the L1 functions at X_f (E^{n+1}, B^{n+1});
  - v∥^{n+1} = the sampled v∥;
  - μ from the sampled v⊥′ (§9.4).
  - The position pre-step is explicit Euler: O(Δt²) position error once per marker. The velocity level is offset by up to Δt/2 (declared).
- **Legacy paths.** In GC + ECSIM builds, `InitiateParticle` for a GC species with ADD2LIST or MOVE outside the new callback stops with a typed error (no silent inconsistency).
- **Bit identity.** Builds without GC: unchanged. GC builds without the callback: unchanged except the new typed error on the legacy GC injection paths. No existing test injects GC markers (the GCV fixtures are closed or periodic; `test/srcConstFieldBC` is not a nightly test and is opted in through the environment variable, `gyro/README.md` §3).

### 9.4 Sampler (code units)
- Declared upstream distribution at the face: n_u, u, T∥, T⊥ (in applications from an authoritative data package, e.g. D06 ARTEMIS for the Moon, Phase 6).
- Local fields at the face point: B_h(X_f) and E(X_f) from the L1 functions (E^{n+1}, B^{n+1}).
- Frame: the E×B frame of the **local field** (v_E = E×B/B²), because that is the drift the marker will have; the mismatch \|v_E − u_⊥\| between the field and the declared upstream flow is recorded per face and step (typed warning above a declared fraction).
- Draws, **joint** in (v∥, μ) (second review, §18 R2-6):
  - the GC velocity normal to the face, V_n(v∥, μ) = (v∥ b + v_E + v_d(v∥, μ))·n̂, depends on μ through the ∇B drift (v_d ∝ μ ∇\|B\|×b) and on v∥² through the curvature drift;
  - the flux-weighted distribution therefore does not factorize: f_flux(v∥, μ) ∝ \|V_n(v∥, μ)\| f∥(v∥) f_μ(μ), restricted to inflow V_n < 0, with f∥ ∝ exp(−(v∥ − u·b)²/(2T∥/m)) and f_μ ∝ exp(−μ\|B_h(X_f)\|/T⊥) (the 2-D Maxwellian in v⊥′, μ = m v⊥′²/(2\|B_h(X_f)\|));
  - (v∥, μ) are drawn jointly from f_flux, by rejection from the product proposal f∥ f_μ with the acceptance probability \|V_n\|/V_n,max over a declared bounded sampling window, whose truncated mass is recorded. Independent draws are exact only where ∂V_n/∂μ = 0, i.e. where n̂·(∇\|B\|×b) = 0;
  - μ = m v⊥′²/(2\|B_h(X_f)\|).
- Number per face element and step: Γ_gc A Δt / w with the GC flux Γ_gc = ∫_{inflow} \|V_n(v∥, μ)\| f dv∥ dμ (2-D integral, the same weight as the sampler).

### 9.5 Derivation gate G-2c (before coding)
1. **Which flux.** The proposed answer:
   - The GC continuity equation is ∂_t n_gc + ∇·(n_gc V) = 0, so the injection prescribes the GC flux Γ_gc.
   - The difference from the particle flux is the magnetization flux ∇×M/q and the polarization flux. Neither is a particle source: the magnetization current is represented by M at the inflow face through the B/M boundary model (fold, D25: the upstream plasma continues outside), not by extra markers.
   - **Polarization charge: open, not assumed** (second review, §18 R2-6; open item O-12). In the Phase-1 push the markers are displaced by v_pol: the transport velocity V_t(X*) is built from V̄* of the kernel at X*, which contains P(E^{n+θ} − E^n) (`gyro_mover.cpp`, R1 transport after the X* kernel call). So the deposited marker charge already evolves with the polarization flux, and the polarization current q n v_pol is in J through V̄. Adding a separate polarization density −∇·P_pol/q, at the face or in Gauss's law, would count the same displacement twice. Keeping it would require markers that do not move with v_pol. Which of the two the model is, whether the injected flux counts v_pol, and whether a face polarization charge exists, must be derived; the earlier sentence "n − n_gc = −∇·P_pol/q enters Gauss's law (Phase 3a)" is withdrawn as an unsupported assumption. The same question governs the Gauss form of Phase 3a (roadmap §3a; §12).
   - This has to be written out and reviewed (roadmap: "Deferred to a derivation with GCV-18; no assumption is made here").
2. The drift velocity v_d in the flux weighting at first order (it makes the weight joint in v∥ and μ, §9.4), the sampling window and its truncated mass, and the requirement Ω_eΔt ≫ 1 versus the pre-step.
3. The energy injected per marker: W_gc = ½mv∥² + μ\|B\| + ½m\|v_E\|², recorded (accounting, §10.1).

### 9.6 Test card GCV-18 (roadmap label) — injection moments, flux and first-step consistency

| Field | Specification |
|---|---|
| ID / name | GCV-18, "GC injection: moments, GC flux, first-step deposit/push consistency" |
| Purpose | The sampler produces the declared moments; the injected flux equals Γ_gc; injected markers are consistent with the solve from their first push; no run stop |
| Production capability | WI-7 callback, sampler, pre-step; WI-1 to WI-3 |
| Entry points | `GCInjectionBeforeDeposit`; `PIC::TimeStep()`; push hook (D24) |
| Configuration | (a) prescribed fields, no solve (GCV-04-type driver): box 16×8×8, inflow face −x, other faces deleting; uniform B oblique to the face, uniform E with an inflow E×B drift. (a′) as (a) with the static prescribed field B = B0[sin α x̂ + cos α (1 + y/L) ẑ]. It is divergence-free and current-carrying (prescribed, no solve, as in GCV-04), and \|B\| varies along the face, so n̂·(∇\|B\|×b) ≠ 0 there. L is chosen so that the ∇B drift normal to the face at μ = 3T⊥/\|B\| is ≥ 0.3 of the normal E×B drift. This is the case that distinguishes the joint sampler from independent draws. (b) full ECSIM step, Dirichlet faces (B0 model of GCV-19), the same inflow as (a); NORM and SI; np 1 and 4 |
| Inputs | drifting bi-Maxwellian upstream (declared n_u, u, T∥, T⊥); ≥ 8 seeds for (a) |
| Independent oracle | moments of the declared flux-weighted distribution f_flux(v∥, μ) in the local E×B frame and Γ_gc, by independent 2-D quadrature in (v∥, μ) of the weight \|V_n(v∥, μ)\| (closed form where it exists: uniform fields); for (a′) also the joint moment ⟨v∥ μ⟩ and the conditional ⟨μ \| v∥ bin⟩, which independent draws get wrong; (b) the GCV-19 algebra (M1) restricted to injected markers |
| Units / frame / time | code units; box frame; steady state after one box crossing time |
| Controls | ≥ 8 seeds; mean ± standard error |
| Procedure | (a) run to steady state, sample n, ⟨v∥⟩, v_E, p∥, p⊥ per x-slab and the flux through mid-box planes; (b) run 20 steps, evaluate M1 for markers injected in the previous step |
| Metrics | z-scores of the moments and the flux; M1_inj |
| Acceptance (proposed) | every moment and the flux within 3σ of the oracle (roadmap value); M1_inj ≤ 1e-10; no run stop; the legacy GC injection paths stop with the typed error (negative control) |
| A-priori support | in uniform fields the interpolation is exact and the pre-step bias is zero, so the only deterministic bias is the declared velocity-level offset of ≤ Δt/2 under E∥ = 0: zero. The bias must be ≤ σ/10 per slab: the planner computes σ from the marker counts. M1_inj: the GCV-19 support (§3.7) |
| Expected PASS | z-scores ≤ 3 in ≥ 99 % of the bins (binomial check reported); M1_inj ≤ 1e-12 |
| Failure modes | flux weighted with \|v∥\| instead of \|n̂·V\| (flux bias); v∥ and μ drawn independently (z-scores of ⟨μ⟩, ⟨v∥ μ⟩ and the flux in (a′); invisible in (a), where ∂V_n/∂μ = 0); μ with B_0 instead of \|B_h(X_f)\|; wrong frame (flow bias); injection after the deposit (M1_inj ≈ 1) |
| Data / hashes | none / n/a (application campaigns use their data packages) |
| Predecessors | G-2c reviewed; GCV-19; WI-3 with the fold model (D25) |
| Artifacts | `test_output/gc_pic/GCV-18/<UTC>/` |
| Status | AGENTS.md |

---

## 10. WI-8: remaining boundary items (roadmap 2d)

### 10.1 Absorbing bodies: accounting (builds on F26)
- **What 1c provides:** first-contact absorption of GC markers on the predictor half-step X^{n+1/2} → X* and on the transport segment X^{n+1/2} → X^{n+3/2}; only an absorbing outcome is accepted.
- **What is missing:** the roadmap's statement that absorbed markers are "removed with charge, energy and momentum accounting, already in the Phase-1 relocation" (2d) is not what the code does. The push deletes the marker (`gyro_mover.cpp` l.870–920, l.1207+). Any accounting is whatever the application's `ParticleSphereInteraction` callback samples, and no callback knows the GC energy W_gc.
- **Design.** In `GCImplicitBodyContact`, before deletion, add a record to `ECSIM::GC::SurfaceLossReport` (per step and cumulative, per surface element if the sphere has sampling elements):
  - q w;
  - W_gc = w[½m(v∥^{n+1})² + μ\|B_h^n(X_c)\| + ½m\|E_⊥^{n+1}(X_c)\|²/\|B_h^n(X_c)\|²] at the contact point X_c (declared time levels: the fields of the push);
  - the momentum w m(v∥^{n+1} b + v_E) at X_c.
  - The report is always collected and printed only on request (bit-identical outputs).
- **Consistency.** The marker's current in its last step (V̄ at X^{n+1/2}) was deposited and is evaluated by the push before the contact test, so J_push = J_solve holds for absorbed markers.
- **Not modelled (D11):** surface charging, photo/secondary emission, the sheath.

### 10.2 Test card GCV-23 (new label, proposed here; the roadmap has none) — absorbing-body accounting

| Field | Specification |
|---|---|
| ID / name | GCV-23 (proposed), "GC absorption at an internal sphere: geometry, accounting, last-step consistency" |
| Purpose | Production wiring of the 1c first-contact absorption with the WI-8 accounting |
| Production capability | `GCImplicitBodyContact` (F26), `SphereContactPoint`, `SurfaceLossReport`, WI-1 |
| Entry points | `PIC::TimeStep()` with a registered absorbing sphere (`RegisteredInternalSphereInteraction` path, and the `_TARGET_` path in a second build); push hook `PushRecord` and contact hook `ContactRecord` (D24, §3.3) |
| Configuration | box 16³ with a sphere of radius 3h at the centre; uniform B oblique, uniform E (E×B drift toward the sphere); ≥ 2000 GC markers on a quiet lattice upstream; NORM and SI; np 1 and 4 |
| Inputs | declared fields and lattice; v∥ values chosen so that some markers hit on the predictor half-step and some on the transport segment. The planner lists, before the run, the predicted number of predictor-stage and transport-stage absorptions. Each must be ≥ 20, otherwise the stage coverage is not decidable and the lattice is changed before the freeze |
| Independent oracle | Segment–sphere first contact, computed by the oracle in long double from its own closed-form chord geometry (as `CORE-PIC-SPHERE-CONTACT-001`). The inputs are the segments the push actually attempted, from `ContactRecord`: the predictor X^{n+1/2} → X* (stage 0) and, only when the predictor did not touch the sphere, the transport X^{n+1/2} → X^{n+3/2} (stage 1). The oracle applies the production stage order: a predictor contact ends the push. The independence is in the geometry, not in the segments (the push dynamics are qualified by GCV-04). Cross-check of the segments: X* − X^{n+1/2} = (Δt/2)V′ and X^{n+3/2} − X^{n+1/2} = ΔtV_t, from the recorded vSeg, ≤ 4u relative. Also the accounting identities (exact sums) and the GCV-19 algebra for the absorbed markers' last step (`PushRecord`, called before the predictor, so absorbed markers have it) |
| Units / frame / time | code units; box frame; per step |
| Controls | deterministic |
| Procedure | run until the upstream lattice has drained; compare the set of absorbed markers, their step and stage, and the records |
| Metrics | set equality of absorbed markers (oracle vs code) **with their step and stage**; for every recorded segment, outcome equality (absorbed / not) and \|x_c,code − x_c,or\|/h at absorbed segments; \|Σ records − Σ oracle\|/Σ for charge, W_gc, momentum; M1 for absorbed markers in their last step; global charge budget Q(t) = Q(0) − Q_abs(t) − Q_exit(t) |
| Acceptance (proposed) | set, step and stage equality exact; contact point ≤ 64 ulp of the length scale (the `CORE-PIC-SPHERE-CONTACT-001` tolerance); records ≤ 1e-11 relative; M1 ≤ 1e-10; charge budget exact (integer marker counts × q w) |
| A-priori support | records: sums of ≤ 2000 terms, γ ≈ 2.2e-13 ≤ 1e-12 … **not ≤ 1e-13**, so the record threshold is 1e-11 (support 2.2e-13 ≤ 1e-12 ✓); set equality: grazing contacts within 1e-12 h of the sphere are excluded from the comparison a priori (lattice chosen to avoid them; the planner lists any) |
| Expected PASS | exact sets; records ≤ 1e-13 |
| Failure modes | endpoint-only test (pre-1c behaviour: markers crossing the sphere within one step missed); predictor contact not handled (a stage-0 contact recorded with outcome "absorbed" but the marker kept, or a stage-1 record after a stage-0 absorption); record using B^{n+1} instead of B^n; contact hook called after deletion (absorbed markers missing from the records) |
| Data / hashes | none / n/a |
| Predecessors | Phase-1c gate (`CORE-PIC-SPHERE-CONTACT-001`); GCV-19 |
| Artifacts | `test_output/gc_pic/GCV-23/<UTC>/` |
| Status | AGENTS.md |

### 10.3 Field-BC consistency diagnostic (D23, option c)
In `ECSIM::TimeStep`, read-only, `ECSIM::BoundaryCallbackReport` records **every** field callback of the step (extended after the second review, §18 R2-3):
- row 4, after the deposit: `setB_center_BC`, `setB_corner_BC`, `setE_curr_BC`;
- row 7: `setE_half_BC` after the solve;
- row 8: `setB_center_BC`, `setB_corner_BC`, `setE_half_BC`;
- row 9: `setE_curr_BC` after `UpdateE`.

For each callback it stores the max \|ΔE\| or \|ΔB\| it applied, relative to max\|E\| or max\|B\|. It costs one copy of the boundary corners' E (boundary centres' B) before each callback. Default: collected, not printed, so outputs are bit-identical.

**Full records on request** (for GCV-19; off by default): full copies of the centre B^n at the start of `UpdateJMassMatrix` (where the deposit reads it), of E^{n+θ,solve} right after `SolveFieldLinearSystem` (before row 7), of the E^n read by `UpdateRhs`, and of every field before and after each callback. Drivers read them through a read-only accessor. These are production-side records, so a test does not depend on the callbacks reporting their own changes correctly.

### 10.4 Open boundaries
Inflow and outflow faces need a declared field boundary model (roadmap 2d: "a field BC question, not a GC question"). Phase 2 provides only the B/M fold model (D25), the injection (WI-7) and the diagnostics above. The consistent-boundary mode (D23-b) and the open-boundary field model are recorded as Phase-6 prerequisites (roadmap edit E-11).

---

## 11. Regression and bit-identity plan (every work item)

| Gate | WI-1 | WI-2 | WI-3 | WI-4 | WI-5 | WI-6 | WI-7 | WI-8 |
|---|---|---|---|---|---|---|---|---|
| 24 nightly ECSIM tests (GC OFF), byte identity 22/24 + 2 `.pt` excluded (roadmap §7.2) | ✓ | ✓ (or user decision after P-15) | ✓ | ✓ | ✓ | — | ✓ | ✓ |
| preprocessed-source comparison of the changed files in a GC-OFF build (only `__LINE__` differences) | ✓ | ✓ | ✓ | ✓ | ✓ | — | ✓ | ✓ |
| K1 (v2 after WI-1), `CORE-PIC-DEPOSITION-001`, `CORE-ECSIM-BOUNDARIES-001`, `CORE-PIC-FIELD-SOLVER-001`, `CORE-ECSIM-OPERATORS-001`, `CORE-PIC-SPHERE-CONTACT-001`, `CORE-UNITS-001`, `CORE-HARNESS-001` | ✓ | ✓ | ✓ | ✓ | ✓ | — | ✓ | ✓ |
| GCV-01 (v2 after WI-3), GCV-03a | ✓ | ✓ | ✓ | ✓ | ✓ | — | ✓ | ✓ |
| GCV-04 (bit identity after WI-1; replica-predicted values after WI-3) | ✓ | ✓ | ✓ | ✓ | ✓ | — | — | ✓ |
| GCV-03/05 v3, GCV-11 v2 | ✓ | ✓ | ✓ | ✓ | ✓ | — | — | — |
| GCV-06 v3 as information (26 gate members should still pass; F5 reported) | ✓ | — | ✓ | ✓ | ✓ | — | — | — |
| every Phase-2 card already PASS | — | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |

Bit-identity rules:
- Every Phase-2 production change is inside `#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_` (or a GC-only switch), so full-orbit builds compile the same arithmetic.
- New GC behaviour is behind a compile-time mode whose default reproduces the previous source until its gates pass: `_PIC_GC_BM_PAIR_MODE_` = `PHASE1_P1_E`, `_PIC_GC_DBDT_MODE_` = OFF, the injection callback unset.
- WI-1 has no switch: it is a correction. It is bitwise neutral for polarization-OFF GC runs and for GCV-04 (§3.5–3.6).

---

## 12. Effect on Phase 3

- **GCV-06 v4.** Phase 2 changes the discrete operator that sets the round-off floor:
  - WI-1: the E^n bits of the push polarization term;
  - WI-3: a 27-term B interpolant with marker-dependent weights, a new M deposit with a centre halo, b from a different B_h;
  - WI-4: the summation order through caching (bitwise neutral by design, verified by GCV-22);
  - WI-5: the ∂_t b terms (if enabled).
  The v4 calibration set (`GCV06_V4_PLAN.md` §7) and the floor model's rounding injections (§6 there, hypotheses H1–H4 of §3) must use the gated post-Phase-2 source; the Phase-1 calibration preparation (§3e items 1–2) stays "development information only".
- **GCV-06 v4 solver statement.** The roadmap §3e item 1 and `GCV06_V4_PLAN.md` H5 still say "(already bounded at ≤ 12 %)"; per the review that figure is a scale comparison, not a bound (the lead is correcting it; roadmap edit E-10).
- **Gauss/GL for GC (3a).**
  - The divE/net-charge path uses `q_I` = q·`charge_conv` (F15, unified by WI-2).
  - `ComputeNetCharge` indexes a block-local `q_Center` with the stencil `LocalCellID` (l.5513): the F23 pattern, harmless on uniform meshes and wrong at refinement jumps. Phase 3a must use the cell pointers.
  - **Whether a separate polarization charge exists at all is open (O-12).** The Phase-1 markers move with v_pol, so their deposited charge already carries the polarization displacement (§9.5). The roadmap's Gauss form ∇·(E + 4πP_pol) = 4π(ρ_i + ρ_gc) would then count it twice. The derivation of O-12 decides between "markers carry v_pol, no P_pol in Gauss" and "markers without v_pol, P_pol in Gauss", before Phase 3a is designed further. If a P_pol term is kept, it must be deposited with the same corner weights as J_pol (S₁, the current deposit), while M uses S₂.
- **Preconditioner (3c).** Phase 2 changes neither the matrix pattern nor the mass blocks (A is unchanged by WI-3 and WI-5).

---

## 13. Decisions for the user

**Decision record (2026-11-29).** The user wrote: "accept the recommended decisions D19–D27 and add them in the plan". Accepted, in each case as the recommendation in the table below:
- **D19:** S₂.
- **D20:** GCV-01 v2.
- **D21:** K1 v2.
- **D22:** A2, opt-in, default OFF.
- **D23:** (c) now, and (b) before any Moon run.
- **D24:** a run-time pointer.
- **D25:** fold by default, per face.
- **D26:** (iv), inject before the deposit.
- **D27:** channel closure.

Still open, and not part of that decision:
- D2 and F20;
- the outcome of the P-15 bitwise pre-check;
- the guard-list row.

An accepted decision fixes the design route. The acceptance threshold of each test is still frozen in its README before the first run, with a-priori support (AGENTS.md).

| ID | Decision | Options | Recommendation (basis) | Needed before | Status |
|---|---|---|---|---|---|
| D2 (open) | unit convention of record, c_sim | (a) SI, (b) NORM with u_SI = c, (c) named c_sim, (d) NORM as now | (a) or (b); (c) only as a GCV-13 B variant (proposal §9 D2) | WI-2 | open |
| F20 (open) | SI speed of light | keep truncated constants; exact c | exact c if D2 = (a); else keep and document | WI-2 | open |
| P-15 outcome | if `si2no_q` ≠ `q·charge_conv` bitwise on a nightly path | reviewed reference update; keep the old expression (not recommended) | decide after the pre-check (§4.1) | WI-2 commit | open |
| **D19** (re-decision of D7) | GC B/M pair | P1+E (Phase 1), D/a, D/P1, S₂ | **S₂** (§5.2: the only option that keeps the frozen GCV-04 criteria a priori and gives exact betatron identities and a conservative mirror force) | WI-3 | **accepted 2026-11-29** |
| **D20** | GCV-01 v2 definition | keep v1 (cannot pass with any centre deposit), v2 of §5.8.2 | **v2** (replaces an oracle specific to option E by the exact oracle of the new composition; no threshold changes) | first GCV-01 run on the WI-3 source | **accepted 2026-11-29** |
| **D21** | K1 v2: θ = 1 accepted with polarization | keep θ < 1 (keeps the restriction D15 is meant to remove); v2 | **v2** (contract change from removing the rebuild, §3.3) | WI-1 | **accepted 2026-11-29** |
| **D22** (re-decision of D6) | ∂_t b | A0 (omit), A1 (route A without M_v), A2 (route A + M_v, lagged), A3 (A2 with B^{n−2}), B (Phase 4) | **A2**, opt-in, default OFF until G-2b, GCV-17, GCV-10 W-db PASS (§7.2) | WI-5 | **accepted 2026-11-29** |
| **D23** | field-BC consistency at non-periodic faces (setE_half_BC after the solve; lagged Neumann rows) | (a) record, (b) consistent boundary rows (opt-in), (c) diagnostic | **(c) now**, (b) designed with the open-boundary model before any Moon run | WI-8 | **accepted 2026-11-29** |
| **D24** | push diagnostic hook for adapters | run-time pointer (default null); compile-time test macro | **run-time pointer** (identical object code in tests and production) | WI-1 | **accepted 2026-11-29** |
| **D25** | B/M boundary model at non-periodic faces | fold (even extension), zero (plasma edge), prescribed upstream M | **fold** by default; zero or prescribed per face where the physics says so (§5.4) | WI-3 | **accepted 2026-11-29** |
| **D26** (re-decision of D14) | GC injection | (i), (ii) of the roadmap; (iii) incremental deposit; (iv) inject before the deposit | **(iv)** (§9.2: consistent from the first push, no partial push, polarization kept) | WI-7 | **accepted 2026-11-29** |
| **D27** | GCV-10 acceptance structure | roadmap (exact channels + total order ≥ 1.8); channel closure + per-remainder orders | **closure** (§8.2: the roadmap's total-order criterion is not supported a priori) | GCV-10 freeze | **accepted 2026-11-29** |
| guard (§1.4) | which Phase-2 cards enter the D1 guard-removal list | roadmap list; plus GCV-01 v2, K1 v2; plus GCV-18, GCV-23 | add GCV-01 v2 and K1 v2 (they gate the changed code); GCV-18 and GCV-23 as application prerequisites (Phase 6), not guard items | Phase-2 close | open (not part of the D19–D27 decision) |

---

## 14. Proposed roadmap changes (edits to `PHASES_2_5_ROADMAP.md`)

**Applied by the lead on 2026-11-29**, after the user accepted D19–D27. The edits were applied as written, except:
- **E-9** (guard list): not applied, because the guard row of §13 is still open.
- **E-8:** only its factual parts were applied; D2, F20 and P-15 stay open.
- **E-10:** its "≤ 12 %" part was already corrected in Phase 1c.

| # | Location | Edit |
|---|---|---|
| E-1 | §1.3, row D7 | Recommendation → "S₂ pair (option b) on uniform meshes; D/a fails the frozen GCV-04 (c) C3, (d1), (d2) criteria a priori (`PHASE2_DESIGN.md` §5.2, `phase2_checks/gcv04_replica_options.out.txt`)"; mark "re-decided as D19" |
| E-2 | §1.3 | Add rows D19–D27 (this document §13); in D6 and D14 add "re-decided as D22, D26"; D15 recommendation: "snapshot of E^n where the deposit reads it (start of `UpdateJMassMatrix`), GC builds only" |
| E-3 | §2a | Replace the D/a plan by a reference to `PHASE2_DESIGN.md` §5. Correct: "the energy-exchange mismatch is first order" stays; add "the exact derivative of S₁ is first-order accurate point-wise". "Option b … ghost width for M and B 2 layers" → "1 layer (stencil {k−1, k, k+1} around the marker's cell)". "GCV-04 (b–d) must be rerun to confirm the orders" → "replica prediction: S₂ PASS, D/a FAIL; rerun required". Add the B/M boundary model (fold, D25) |
| E-4 | §2b | Add the moving magnetization M_v and the energy finding (P2-F4); options A0–A3; qualify the Adams–Bashforth variant ("second order only for uniform ∂_t b unless B^{n−2} is kept") |
| E-5 | §2g | GCV-01 row: "as frozen" → "v2 (D20): A1′, A3′, A3″". GCV-02 row: acceptance "≤ 10 × round-off floor of a null run" → a-priori forward-error bounds (§5.8.1); AMR case → "SKIPPED, capability unavailable (C-AMR)". GCV-10 row: replace by the closure criteria of §8.2. GCV-17 row: oracle → continuous-model RK4 (+ full-orbit validation, not gated), acceptance e_db ≤ 2ωΔt and order ≥ 0.9. GCV-18 row: injection before the deposit; M1_inj. GCV-19 row: add θ ∈ {0.5, 0.9, 0.99, 1−1e-8, 1}, driven callbacks (B1), M1–M4 with an independent evaluator, R1 reported; C4-type cases excluded a priori |
| E-6 | §2c | Record P2-F6 (injection precedes the solve, `pic.cpp` l.177 vs l.264); D14 → D26 option (iv); legacy GC injection paths become a typed error |
| E-7 | §2d | "copied from `CurrentEOffset` at the start of `ECSIM::TimeStep`, before `UpdateE`" → "captured at the start of `UpdateJMassMatrix`, where the deposit reads E^n; the start of `ECSIM::TimeStep` is too late because `setE_curr_BC` runs there first"; add the kernel/K1 change (D21). "Absorbing surfaces … accounting, already in the Phase-1 relocation" → "deletion only; accounting added in Phase 2 (WI-8, GCV-23)". Add P2-F7 (lagged Neumann rows) and D23 |
| E-8 | §2e | F19 → "superseded by F24 (Phase 1c); close after the 1c gate". F15: add the bitwise pre-check P-15. F20: tied to D2; GCV-01 v2 integrity criterion. F21: current lines `pic_mover_boris.cpp` l.378, l.686 |
| E-9 | §1.4 | Phase-2 list: add GCV-01 v2 and K1 v2 (user decision) |
| E-10 | §3e items 1–2 | H5 "(already bounded at ≤ 12 %)" → "a scale comparison, not a bound" (being corrected by the lead); add "WI-1 E^n bits, WI-3 B/M operator, WI-4 summation order" to the list of Phase-2 changes of the operator |
| E-11 | §6 (Phase 6) | Add prerequisites: an open-boundary field model with consistent boundary rows (D23-b); ECSIM on meshes with refinement jumps (C-AMR, not designed in any phase yet) |
| E-12 | §7.4 risk register | Add: D/a point-wise accuracy (resolved by D19); B/M boundary model (D25); secular betatron heating O(Δt) (GCV-10); polarization-model energy defect (O-5); halo semantics of the centre M deposit (O-2) |
| E-13 | §7.5 | Replace the Phase-2 rows by the WI order and estimates of §2 (19–28 agent-days) |
| E-14 | §8 closure map | F11 → 2a with D19 (GCV-02, GCV-10); F19 → closed by F24 (1c); add F23–F26 (1c) and P2-F1 … P2-F8 with their gates; D6 → D22, D7 → D19, D14 → D26 |
| E-15 | Appendix A | "Run with `/usr/bin/python3 -I` (Python 3.8.10, NumPy 1.24.4)": in isolated mode this interpreter imports NumPy 1.17.4 (system), 1.24.4 is the user-site version seen without `-I`. Record which one produced the outputs |
| E-16 | §2f | Per-cell caching of the fixed S₂ centre set; no fusion of the M deposit into `ProcessCell` (thread race); determinism card GCV-22 (new label) |
| E-17 | §2a | J_M is scattered from real centres before the corner J reduction (shared corner objects); row 4 of the 2a table marked superseded. **Applied 2026-11-29** (second review, §18) |
| E-18 | §2c, §2d, §2e | joint (v∥, μ) flux weighting; `ContactRecord` hook; B^n callbacks after the deposit; GCV-13 A with u_SI = c_SI. **Applied 2026-11-29** |
| E-19 | §2g | GCV-10, GCV-18, GCV-19, K1 v2 and GCV-23 rows as in §3.3, §3.7, §8.2, §9.6, §10.2 of this revision. **Applied 2026-11-29** |
| E-20 | §3a, §8 | open question 0 (O-12: polarization charge vs the displacement the markers carry); closure-map row for R2-1 … R2-7. **Applied 2026-11-29** |

---

## 15. Findings: contradictions between documents, code and the roadmap

| # | Statement | Where | What the code or the analysis shows |
|---|---|---|---|
| C-1 | "Option D/a … recommended first"; "GCV-04 (b–d) must be rerun to confirm the orders" | roadmap §2a | D/a fails frozen GCV-04 criteria a priori (P2-F1); predictable now |
| C-2 | "GCV-01 (re-run) … as frozen (≤ 1e-10 relative)" | roadmap §2g | not achievable by any centre deposit (P2-F3) |
| C-3 | GCV-02 "≤ 10 × round-off floor of a null run" | roadmap §2g; proposal §8 GCV-02 | a null run gives exactly 0 (the same correction as `GCV06_V4_PLAN.md` §2.3) |
| C-4 | 2b energy: "q E·V̄ = ΔK∥/Δt + μV̄·∇\|B\| + (m v∥ ∂_tb)·V̄-type terms … re-derived" | roadmap §2b | the particle identity is right (I-d), but the field side needs M_v; without it the continuous balance breaks (P2-F4) |
| C-5 | Adams–Bashforth variant of route A is second order | roadmap §2b | only for uniform ∂_t b; general second order needs B^{n−2} (§7.2) |
| C-6 | D14-ii partial push "with the §2.5/R1 equations with Δt → τ" | roadmap §2c | the injection call precedes the solve; that push would read E^{n−1+θ}, B^{n−1} (P2-F6) |
| C-7 | E^n buffer "copied … at the start of `ECSIM::TimeStep`, before `UpdateE`" | roadmap §2d, D15 row | `setE_curr_BC` at the start of `ECSIM::TimeStep` (l.6991) already modified E^n after the deposit read it; the capture must be at the deposit (§3.1) |
| C-8 | D15 "removes the θ < 1 restriction" | roadmap §1.3, §2d | the kernel (`gc_implicit_response.h` l.118) and a K1 case (`test_gc_implicit_response.cpp` l.1219–1223) also enforce θ < 1; both must change (D21) |
| C-9 | Absorbed GC markers removed "with charge, energy and momentum accounting, already in the Phase-1 relocation" | roadmap §2d | the push only deletes; no GC energy/momentum record exists (§10.1) |
| C-10 | GCV-10 "total \|ΔW/W\| per unit time converges with order ≥ 1.8" | roadmap §2g, proposal §8 | not supported a priori: R_bet2 ≥ 0 is secular O(Δt); the linear polarization model has a Δt-independent energy defect D_pol (P2-F5) |
| C-11 | Option b costs "ghost width for M and B 2 layers" | roadmap §2a | 1 layer suffices (§5.5) |
| C-12 | F19 open in 2e | roadmap §2e, §8 | superseded by F24 (1c, all deposit paths) |
| C-13 | GCV-06 solver contribution "≤ 12 %" | roadmap §3e, `GCV06_V4_PLAN.md` §2.2, H5 | a scale comparison, not a bound (review; the lead is correcting) |
| C-14 | Phase-1 replica checks run "with `/usr/bin/python3 -I` … NumPy 1.24.4" | roadmap App. A, proposal §11, `proposal_checks/env.txt` | `-I` resolves NumPy 1.17.4 (`/usr/lib/python3/dist-packages`); 1.24.4 is the user-site package |
| C-15 | Interior rows next to a Neumann face use E^{n+θ}_b | implicit in roadmap §2d ("same treatment as for full-orbit species, to be confirmed by GCV-19") | code reading: boundary-corner columns are compacted out of interior rows (`get_stencil.cpp` l.1249) while the RHS samples M E^n at all 27 neighbours (l.789–843); the interior equations see E^n_b (P2-F7) |
| C-16 | `ComputeNetCharge` deposits to centres with the stencil's `LocalCellID` into a block-local array | `pic_field_solver_ecsim.cpp` l.5513 | the F23 defect pattern (refinement jumps); moot until AMR, relevant to Phase 3a |
| C-17 | `gyro/README.md` §1.1 and `PHASE1_DESIGN.md` §2.5 describe the R1 sphere test "at X^{n+3/2} only, not at the predictor X*" | docs | 1c (F26) now also tests the predictor half-step (`gyro_mover.cpp` l.1091–1100); the docs need the 1c update (the lead's 1c work) |

---

## 16. Open items (to be closed before the dependent code or freeze)

| ID | Item | Closes before | How |
|---|---|---|---|
| O-1 | In non-periodic multi-rank runs `SyncMassMatrix` (`ecsim/halo_sync.cpp` l.99–123) synchronizes the 243 mass-matrix doubles only, with an owner→ghost Add; corner J (indices 6–8) is not in it. Confirm how corner J is reduced across ranks in non-periodic runs | GCV-19 np 4 | read `SyncNodeHalo_DomainBoundaryLayer` and the ProcessCell write pattern; GCV-19 M1 at rank-boundary corners |
| O-2 | Ghost-centre semantics and the correct reduction for the centre M deposit | WI-3 coding | read `cDataBlockAMR::GetCenterNode` and the net-charge precedent; GCV-02 ρ_M |
| O-3 | `ProcessBlockBoundaryNodes` (`pic_time_step.cpp` l.667) must not re-reduce `CornerJ` | WI-3 coding | read; GCV-02/GCV-01 v2 at np 4 |
| O-4 | Sign and form of M_v against Brizard & Tronci (2016) | G-2b | derivation review |
| O-5 | B-variation of the polarization drift (energy defect D_pol) | GCV-10 freeze (accounted); physics decision Phase 2 or 4 | derivation; D27 accounts for it meanwhile |
| O-6 | A-priori error of the full-orbit reference of GCV-12 | GCV-12 freeze | planner |
| O-7 | Behaviour of the production trilinear stencil at non-periodic faces when ghost centres outside the domain are allocated (the fast path rejects them, `complete_stencil.h`; the general path drops and renormalizes, `pic_interpolation_routines.cpp` l.1580–1590) | WI-3 (the S₁ special case of §5.4) | read; GCV-02 case B |
| O-8 | Restart: the new snapshot E level (recaptured at the first deposit), the centre M (recomputed by the deposit) and the ṡ particle slot (must be in the particle restart data if WI-5 is ON) | WI-5 coding | read the restart writer |
| O-9 | Planner replays required before freezes: GCV-17 (scheme replica order); GCV-10, the order of S_bet, S_tr, S_pol (and Σ R_db) **derived for each fixture and for the declared energy functional** (second review R2-2: the staggered functional gives first order on the mirror axis); GCV-18 (σ per bin, sampling window of the joint sampler); GCV-02 (the Ĵ remainder bound of case S); GCV-23 (stage counts) | each freeze | replica scripts, frozen with the README |
| O-10 | Result of the bitwise pre-check P-15 | WI-2 commit | print with `%a` in the nightly configurations |
| O-12 | Polarization charge (second review R2-6). The markers are displaced by v_pol (V_t contains P(E^{n+θ} − E^n) through V̄*), so the marker charge already carries the polarization flux. Does the model need a separate polarization density in Gauss's law (roadmap §3a) or at an inflow face (GCV-18), or would that double count? And does the injected GC flux include v_pol? | G-2c; Phase 3a design | derivation from the GC continuity equation with the Phase-1 transport velocity; reviewed by the user |
| O-11 | FLUID-coupler mode: does `PIC::CPLR::FLUID::fix_plasma_node_boundary()` (end of `UpdateJMassMatrix`) modify the corner E that the snapshot copied? (GC + FLUID is not a Phase-2 configuration) | before any GC + FLUID run | read `pic_fluid.cpp` |

---

## 17. Completion report (this design work package)

- **Files inspected:**
  - `AGENTS.md`; `src/pic/gyro/{PHASES_2_5_ROADMAP.md, GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md, PHASE1_DESIGN.md, PHASE1B_SOLVER_DESIGN.md, GCV06_V4_PLAN.md, README.md, gc_implicit_response.h, gyro_mover.cpp, drift_velocity.cpp}`; `src/pic/ecsim/{README.md, get_stencil.cpp, halo_sync.cpp, boundary_row.h, domain_bc.{h,cpp}}`;
  - `src/pic/{pic_field_solver_ecsim.cpp (Init, ProcessCell non-AVX and AVX, UpdateJMassMatrix tail, ComputeNetCharge, UpdateB, UpdateE, TimeStep, L1 accessors, isBoundaryCorner), pic_time_step.cpp, pic.cpp, pic_pbuffer.cpp, pic_mover.cpp, pic_mover_boris.cpp, pic_deposition_kernels.h, pic_interpolation_routines.cpp, interpolation/complete_stencil.h, parallel/halo_sync.h, units/{pic_units_normalization.h, units.cpp}}`;
  - tests: `test/srcGCOrbits/{README.md, gcv04_oracle.py}`, `test/srcGCMagnetizationCurrent/README.md`, `test/srcGCUniformOscillation/{README.md, main.cpp}`, `src/test/tests/pic/gyro_implicit/test_gc_implicit_response.cpp`, `src/test/manifest.json`;
  - review artifacts: `test_output/gc_pic/phase1-review-20261129/{review-summary.json, old_e_probe.cpp, old_e_probe.txt}`.
- **Files changed:** none. **Files added:** this document; `src/pic/gyro/proposal_checks/phase2_checks/` (5 scripts, 5 outputs, `SHA256SUMS`, `env.txt`).
- **Source revision:** HEAD `e5a1d57` + working tree (staged Phase 1, Phase 1c in progress); file hashes in the header.
- **Build/configuration:** none built or run (by instruction).
- **Tests designed:** GCV-19, K1 v2, GCV-13 A, `CORE-UNITS-001` extension, GCV-02, GCV-01 v2, GCV-04 re-run (addendum A2), GCV-03/05 re-run, GCV-22 (new label), GCV-17, GCV-10, GCV-12, GCV-18, GCV-23 (new label).
- **Production tests run:** 0. Status of every card: **NOT RUN (SKIPPED / NOT VERIFIED)**. PASS/FAIL/ERROR/SKIPPED counts for production: 0/0/0/all designed cards not run.
- **Replica/model checks run:** 5 (Appendix A), all deterministic (re-run, byte-identical outputs). They are evidence about algorithms and models, not PASS results of production code.
- **Exact commands:** `cd src/pic/gyro/proposal_checks/phase2_checks && /usr/bin/python3 -I <script>.py > <script>.out.txt` for each script; `sha256sum *.py *.out.txt env.txt > SHA256SUMS`.
- **Data:** none required; no external data used; no srcMoon U/I ID created or changed.
- **Unresolved:** decisions of §13; open items of §16.
- **Missing capability (recorded, not designed):** ECSIM on refined meshes (C-AMR); open-boundary field model; surface charging/sheath; electron–neutral collisions; dust charging (D11).
- **Revision after the second review (2026-11-29):** §18 lists the findings, evidence and changes. New checks: `phase2_checks/gcv10_gchannel_kernel.cpp` (production kernel header) and `phase2_checks/rdisp_order.py` (exact rationals), with outputs; `SHA256SUMS` updated.
- **Roadmap and test-document changes required:** §14; test READMEs: GCV-01 (v2), GCV-04 (addendum A2), K1 (v2), and the new READMEs of GCV-19, GCV-02, GCV-10, GCV-12, GCV-17, GCV-18, GCV-22, GCV-23 before their first runs.

---

## 18. Second review of this plan (2026-11-29): findings, verification, changes

An external review of this document at SHA-256 741e4338550512c2c3b6a1ff246bb31a54b752b4b320b08015ab8004edbae5d8 (the version that recorded D19–D27) reported four high-priority findings and three open items. Each was checked independently, against the code or by a new calculation, before any text was changed. All seven are correct. None of them changes an accepted decision (D19–D27); they correct equations, test oracles and a-priori predictions that had not been frozen.

| # | Finding (review) | Verification | Change |
|---|---|---|---|
| R2-1 | GCV-10: the G channel subtracts v_pol from the electric work but keeps it in the mirror work; R_db has the opposite sign in the closure; R_db must be converted to solver units; the spatial transport of polarization energy belongs in the remainder | `phase2_checks/gcv10_gchannel_kernel.out.txt`, with the production kernel header. As written, the residual is −μ v_pol·∇\|B\|Δt exactly (max 0.82 relative); with V̄ − v_pol in both terms it is 1.2e-13. The Phase-1 identity (`PHASE1_DESIGN.md` §2.3) is stated without polarization. R_db = particle loss − field gain contradicts the field-energy theorem two lines above it (§7.3). R_db was given in code units (J in SI), while W is in erg | §8.1: G with V_gc; R_disp = R_tr + R_polmu with V_gc; the closure derived; model terms (R_polmu; D_pol plus V·∇(½m\|v_E\|²)) named. §7.3: R_db = K_E(field gain − particle loss). §8.2: metrics and failure modes |
| R2-2 | The R_disp order is unsupported: on the axis of a static linear mirror field the accumulated remainder halves with Δt (first order) for the staggered functional | `phase2_checks/rdisp_order.out.txt` (exact rationals). Linear field: exactly −(μU′)²TΔt/(2m). Bottle: orders 0.97–0.996. A time-centred functional is exact or second order. Cause: the μ\|B\| term of W^n is evaluated at X^{n+1/2}, Δt/2 from t^n | §8.1 fact added; §8.2: deterministic fixtures M-lin and M-bot with closed-form orders; every order item tied to a per-fixture, per-functional derivation (O-9); the "order 2 by time reversibility" claim withdrawn |
| R2-3 | GCV-19 can pass while the solve and the mover use different fields: its main oracle uses the post-callback field; `setB_*_BC` can change B^n after the deposit; the snapshot fixes the reconstruction but cannot guarantee agreement for arbitrary callbacks | `ECSIM::TimeStep` (`pic_field_solver_ecsim.cpp` l.6949 ff.): `setB_center_BC`, `setB_corner_BC` and `setE_curr_BC` run first, after the previous deposit read `CurrentBOffset`; the push reads the same memory after the swap. O1 used E^{n+θ} "after `PIC::TimeStep` returns". The push side (hook) held GC markers only, while Ĵ and M hold all species | §3.2: the claim restricted to snapshot consistency; B^n and the solve's field named as D23 effects. §3.7: M1 = snapshot gate; S1 = solve consistency, reported with a closed prediction, from production-side records (D23-c); ions on both sides; driven-B model B2. §3.9 and §10.3: B callbacks in D23, full records on request |
| R2-4 | The J_M pass double-adds on shared storage: adjacent blocks can share a corner pointer, so `CornerJ +=` once per block visit adds J_M more than once, even on one rank and one thread | `meshAMRgeneric.h` l.4870–4950: a new block's corner table takes the neighbours' `GetCornerNode` pointers (`SetCornerNode`, `incrementConnectionCounter`). The claim "identical values on every copy, never double-counted" held only for distinct objects | §5.5 (3)–(4): scatter from real centres before the corner J reduction (recommended), or an add at owned corners plus a replica sync (fallback). §5.8.1: case S with nonzero J_M at corners of multiplicity 2, 4, 8 and ρ_store on the stored `CornerJ` |
| R2-5 | GCV-13 A needs the same physical c in all runs (NORM presets with different velocity scales and `LightSpeed` = 1); K1 v2 must distinguish the kernel's algebraic domain from the solver's 0 < θ ≤ 1 and not accept θ > 1 as a supported value | Default u_SI = 1e6 m/s (`units.cpp`); `srcConstFieldBC` u_SI = 5e4 m/s (`cli.h` l.86); in NORM, c = u_SI. `ECSIM::theta` has no range check anywhere (l.201) | §4.8: u_SI = c_SI to the last bit in every NORM run, one physical fixture, dimensionless-parameter pre-check. §3.3: two θ domains; GC-build guard; K1 v2 split; GCV-19 negative control |
| R2-6 | GCV-18 needs joint flux weighting of v∥ and μ where the normal ∇B drift depends on μ; the uniform-field test cannot distinguish; the continuity derivation must settle whether adding polarization charge counts displacement already carried by the markers | V_n = (v∥b + v_E + v_d(v∥, μ))·n̂ does not factorize. The R1 transport velocity is built from V̄* of the kernel at X*, which contains P(E^{n+θ} − E^n) (`gyro_mover.cpp`, after the X* kernel call). So the markers move with v_pol | §9.4: joint rejection sampler; §9.5: the earlier "n − n_gc enters Gauss's law" withdrawn, O-12 opened; §9.6: case (a′) with n̂·(∇\|B\|×b) ≠ 0 and joint moments. §12 and roadmap §3a: open question 0 |
| R2-7 | GCV-23 asks for V′ and V_t from a hook that records only V̄ before transport; its oracle needs the attempted segment end points and the contact stage, including absorption during the predictor | `Mover_ECSIM_Implicit`: predictor contact (`GCImplicitBodyContact(..., "transport predictor")`) and transport contact (`"step"`) both delete the marker; `PushRecord` holds neither segment | §3.3: `ContactRecord` hook (stage, segment, velocity, outcome, contact point; called before deletion). §10.2: oracle on the recorded segments with the production stage order; stage equality; ≥ 20 absorptions per stage |

**Status after the revision.**
- No production code, test or threshold changed. Every card is still NOT RUN.
- GCV-10 and GCV-19 had never been frozen. Their corrections replace proposals that rested on wrong algebra or on unsupported predictions; no frozen criterion is weakened.
- New open item: O-12 (polarization charge), which blocks G-2c and the Phase-3a Gauss design.
- O-9 now requires per-fixture order derivations.
- The roadmap was updated (E-17 … E-20, §14). Its pre-edit copy is in the session scratchpad.

---

## Appendix A — replica / model checks (not production evidence)

Location: `src/pic/gyro/proposal_checks/phase2_checks/`. Interpreter: `/usr/bin/python3 -I` (Python 3.8.10), standard library only (`math`, `random`, `fractions`, `os`, `sys`); the one C++ check is built with g++ 9.4.0 (`-std=c++17 -O2 -I../..`); see `env.txt`. Hashes in `SHA256SUMS`. Each script was run twice; the outputs are byte-identical.

| Script | What it checks | Key results |
|---|---|---|
| `en_snapshot_check.py` | D15: replica of the uniform-B GC response in the kernel's operation order; the reviewer's probe; a-priori bound of the E^n rebuild; boundary-callback shift in exact rationals; support of GCV-19 M1 | probe reproduced (5.4506586060362341e-08, 2.4376625505405264e-04; reviewer 5.4506586060362347e-08, 2.4376625505405261e-04); bound never violated (0/22000); shift = d₀ − θd₁/(1−θ) exactly; R_19 = 5.9e-13 (C1), 7.3e-13 (C2), 5.5e-12 (C3) decidable, 2.1e-11 (C4) not decidable |
| `gc_bm_pair_accuracy.py` | D7/D19: point-wise accuracy of P1, DA, S₂ (1-D); GCV-04 d1 in 1-D; GCV-04 c drift error in 2-D; circulation of the gradient fields; GCV-01 fixture in exact rationals; centre deposits next to a non-periodic face | gradient orders P1 2, DA 1, S₂ 2; d1: P1 and S₂ PASS, DA FAIL; c: P1 and S₂ PASS, DA FAIL C3; circulation P1 3.4e-6 … 4.5e-3, DA and S₂ ≤ 2.3e-16; GCV-01: D and S₂ differ from the per-node oracle at x = −8, −7, 7 only; face: S₂ renorm leaves 0.0213 cμn/h at the first interior corner, fold gives 0 |
| `gcv04_replica_options.py` | the GCV-04 oracle's replica of the declared push (imported read-only from `test/srcGCOrbits/gcv04_oracle.py`, SHA-256 in `env.txt`) with the lattice operator replaced; frozen criteria re-implemented | P1 reproduces the README predictions; S₂: b, c, d1, d2 PASS; DA: c, d1, d2 FAIL |
| `dbdt_energy_identity.py` | D6/D22: continuous energy identities with and without ∂_t b; moving magnetization; route-A kernel identity; lag order | I-a 5.6e-14, I-b 3.9e-14, I-c 8.6e-13, I-d 1.0e-13 (relative residuals); lag order 1.00, linear extrapolation 2.00 (uniform ∂_t b) |
| `gcv10_channels_check.py` | GCV-10: sign and form of the betatron remainder; polarization-model energy defect | R_bet2 ≥ 0 in 20000/20000 samples, ratio to μ\|ΔB_⊥\|²/2\|B\| → 1; D_pol formula vs finite difference 1.8e-7 (truncation of the check) |
| `gcv10_gchannel_kernel.cpp` (second review, R2-1) | GCV-10 G channel with the **production kernel header** `gc_implicit_response.h` (unmodified; SHA-256 in `env.txt`), polarization ON, θ = ½, 20000 random states | as first written (V̄ in the mirror term): max relative residual 0.82, equal to −μ v_pol·∇\|B\|Δt to 1.2e-13; with V̄ − v_pol in both terms: 1.2e-13 |
| `rdisp_order.py` (second review, R2-2) | R_tr on the axis of static linear and bottle mirror fields, where the push reduces to kick-drift leapfrog; exact rationals; the declared staggered functional against a time-centred one | staggered: linear exactly first order (−6.25e-2 … −3.906e-3 at Δt = 1/4 … 1/64), bottle orders 0.969–0.996; centred: exact (linear), deviation 4.9e-4 → 1.9e-6 (bottle, order 2) |
