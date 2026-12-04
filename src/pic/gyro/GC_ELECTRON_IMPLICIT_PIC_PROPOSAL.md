# Guiding-Center Electrons + Full-Orbit Ions in AMPS/ECSIM
## Audit of the current field solver and a proposal for a physically and numerically consistent implicit model

| Item | Value |
|---|---|
| Date | 2026-11-27 |
| Source revision | `5ce13351152da04c3b023f65fa6e9a74aa2d4b6b` (branch `master`); working tree has a pre-existing modification to `Makefile` and untracked files not related to this work |
| Scope | `src/pic/pic_field_solver_ecsim.cpp`, `src/pic/ecsim/*`, `src/pic/gyro/*`, `src/pic/pic_gyrokinetic.cpp`, `src/pic/pic_mover_guiding_center.cpp`, the ECSIM mover/time-step path, and the linear solver interface |
| Target applications | Moon (solar wind, terrestrial magnetotail), Enceladus (Saturn's inner magnetosphere) |
| Nature of this document | Analysis and proposal (work package 1, 2026-11-27). Work package 2 (same day, §13) made a first, limited production correction to the non-AVX `ECSIM::ProcessCell`: SI-mode charge/mass units (F5), GC magnetization current (F2) and GC energy diagnostic (F7). All other findings remain open |
| Evidence status | Analytical derivations plus four stand-alone scripts (`src/pic/gyro/proposal_checks/`). These test algorithm replicas and idealized linear models against independent oracles; they are **not** production-path tests. All production-path tests proposed here are **NOT RUN (SKIPPED / NOT VERIFIED)**. |

---

## 1. Executive summary

**State of the code.** AMPS contains a working implementation of the Energy-Conserving Semi-Implicit Method (ECSIM, Lapenta 2017) for full-orbit species. That covers the θ-implicit E solve with a 27-neighbour corner mass matrix, the Lapenta mover, and the Faraday update. It also contains guiding-centre (GC) electron movers and an attempt to couple GC species into ECSIM. The coupling has the following defects:

1. **GC electrons are excluded from the implicit response** (no mass-matrix contribution). Their current enters the E solve as an explicit current lagged by one solve. The ECSIM energy theorem therefore no longer holds. A von Neumann analysis of this exact update sequence shows two consequences. The explicit limit ω_pe·Δt < 2 is retained for field-aligned Langmuir oscillations. The lagged E×B (Hall) current is unstable at every Δt (§4.3).
2. **The magnetization-current closure has the wrong sign and one third of the correct magnitude.** Against a full-orbit oracle it returns exactly −1/3 of the diamagnetic current (§3.5, F2; Appendix A.1). *Fixed in the non-AVX `ProcessCell` in work package 2 and verified by GCV-01 (§13).*
3. **The GC movers read fields at inconsistent time levels.** `ECSIM::GetElectricField` returns E^{n+1}, not E^{n+θ}. `ECSIM::GetMagneticField` returns B^n on one step and B^{n+1} on the next, because it ignores the swapped `CurrentBOffset`.
4. **There are two GC movers with incompatible state conventions.** The generic dispatcher `PIC::GYROKINETIC::Mover` calls the legacy mover. That mover stores V = v∥b with SI q, m applied to code-unit fields. The ECSIM deposit assumes the convention of the newer mover, V = v∥b + v_d.
5. **The two `ProcessCell` variants (non-AVX and AVX) convert charge and mass differently**, and the default unit mode is SI. *The non-AVX SI-mode error was fixed in work package 2 (§13). SI mode remains unusable with the default ECSIM RHS because of the separate finding F18.*
6. **The physics model lacks the electron polarization current.** With vacuum displacement current, this produces a spurious mode at ω_s = ω_pe²/Ω_e (10⁴ Ω_e for ω_pe/Ω_e = 100) and a wrong lower-hybrid response (§4.3, §5.3).

Conclusion on the present state: the GC-electron + ECSIM configuration is not physically or numerically correct. It should be blocked at run time until the fixes in Phase 0–2 are qualified.

**Explicit versus implicit.** For the target regimes an explicit electromagnetic PIC, with or without GC electrons, is not viable. GC electrons remove only the Ω_e constraint. The light-wave CFL limit, ω_pe·Δt < 2, and the finite-grid instability (Δx ≲ λ_De) remain. At grids that resolve ion scales, Δx/λ_De = 66–800, ω_pe·Δt = 66–800 and c·Δt/Δx = 32–505 at the physics-limited time step (Table 2). A θ-implicit, energy-conserving solver removes all three restrictions. It allows the true speed of light and prevents grid heating. It reduces the number of steps per ion gyroperiod by 55–875× with the electron-transit accuracy limit retained, and by 10³–2×10⁴× with electron sub-cycling.

**Where GC electrons pay off.** At the electron-transit-limited step, Ω_e·Δt = Δx/ρ_e. At ion-scale grids that is about 2–3 at the Moon (solar wind, plasma sheet), where GC is marginal, and about 100 at Enceladus, where it is strong. For the Moon, the implicit field solver is the decisive element. GC electrons are valid only where Δx ≫ ρ_e, and a validity monitor must enforce that rather than assume it.

**Proposal (summary).**
- **GC mass matrix.** Add a GC electron linear response with three terms: parallel inertia, E×B, and polarization. It is the large-Ω·Δt asymptotic limit of ECSIM's own full-orbit α-tensor, verified to O((Ω·Δt)⁻³) (Appendix A.4), so it uses the existing corner mass-matrix storage without structural change.
- **Magnetization current.** Compute it as J_M = curl_h M with M = −Σ μ b S at cell centres, using the same discrete center→corner curl as ∇×B in the E equation. This reproduces the full-orbit oracle exactly (Appendix A.1). The ∇B used in the mirror force and ∇B drift is the adjoint of that deposit, so the μB energy exchange is discretely consistent.
- **Field solve.** Precondition GMRES and check the achieved residual. Apply a Gauss-law correction (GL-ECSIM type) in standalone domains.
- **Validity.** Add a per-cell GC validity monitor with explicit failure semantics.
- **Phasing and tests.** Six phases with gates, and 16 verification tests with independent oracles (§8).

---

## 2. Model scope and regime of validity

### 2.1 Intended model
- **Electrons:** first-order guiding-centre (drift-kinetic, zero-Larmor-radius) markers. The state is (X, v∥, μ), with μ an exact invariant.
- **Ions:** full-orbit markers using the existing ECSIM Lapenta mover. This includes pickup ions with gyroradii comparable to or larger than the body.
- **Fields:** Maxwell's equations with GC sources (gyrocentre current, polarization current, magnetization current), solved θ-implicitly on the AMPS AMR corner/center grid.

### 2.2 Validity conditions (these are monitored, not assumed)
GC electrons require

```
ε_ρ  = ρ_e / L_B  ≪ 1        L_B = |B| / |∇B|           (spatial ordering)
ε_κ  = ρ_e |κ|    ≪ 1        κ = (b·∇)b                 (curvature ordering)
ε_ω  = ω / Ω_e    ≪ 1        ω: frequencies of interest (temporal ordering)
Δx   ≫ ρ_e                   grid-resolved structure ≫ Larmor radius
|B|  bounded away from 0      (GC undefined at nulls)
```

### 2.3 Representative scales (illustrative nominal inputs, NOT validation data)
The inputs below are order-of-magnitude values chosen only to size the numerical constraints. A campaign must take its forcing from authoritative data packages (for the Moon, D06 ARTEMIS per the srcMoon roadmap; for Enceladus, a yet-to-be-defined Cassini package). Formulas: v_t = √(T/m), λ_De = v_te/ω_pe, d_s = c/ω_ps, ρ_s = v_ts/Ω_s. Script: `proposal_checks/plasma_scales.py`.

**Table 1 — scales.**

| Quantity | Moon, solar wind | Moon, plasma sheet | Enceladus, cold torus |
|---|---|---|---|
| inputs n, B, T_e, T_i, m_i, flow | 5 cm⁻³, 5 nT, 12 eV, 8 eV, H⁺, 400 km/s | 0.3 cm⁻³, 5 nT, 500 eV, 3 keV, H⁺, 100 km/s | 70 cm⁻³, 325 nT, 2 eV, 35 eV, 18 amu, 26 km/s |
| ω_pe / Ω_e | 143 | 35 | 8.3 |
| λ_De | 11.5 m | 303 m | 1.26 m |
| ρ_e | 1.65 km | 10.7 km | 10.4 m |
| d_e | 2.38 km | 9.7 km | 635 m |
| d_i | 102 km | 416 km | 115 km |
| ρ_i thermal / pickup | 58 km / 835 km | 1120 km / 209 km | 7.9 km / 14.9 km |
| ion gyroperiod | 13.1 s | 13.1 s | 3.6 s |
| S_e = ω_pe²/Ω_e² | 2.1×10⁴ | 1.2×10³ | 68 |
| chosen Δx (Δx/ρ_e) | 5 km (3.0) | 20 km (1.9) | 1 km (96) |

**Interpretation.**
- At Enceladus the electrons are deeply magnetized at any grid that resolves ion physics, and GC is well justified.
- At the Moon, ρ_e is comparable to the ion-scale grid. GC is marginal in the undisturbed solar wind and plasma sheet. It is better justified where B is enhanced (wake compressions, crustal-field regions), and invalid near magnetic nulls and in the unresolved surface sheath.

---

## 3. Audit of the current implementation

### 3.1 Inventory

| Component | Files / functions | Production caller | Switches | Notes |
|---|---|---|---|---|
| ECSIM init / storage | `pic_field_solver_ecsim.cpp:425–553` `ECSIM::Init()` | `PIC::FieldSolver::Init()` (`pic.cpp:2298`) | `_PIC_FIELD_SOLVER_MODE_` | Corner nodes: E^{n+1} (offset 0), E^{n+θ} (`OffsetE_HalfTimeStep`=24 B), J (idx 6–8), mass matrix (243 doubles, idx 9). Centers: B (two buffers, swapped), net charge, divE, φ |
| Time step | `ECSIM::TimeStep()` `:6542–6655` | `ExecutionTrackFieldSolverECSIM` (`pic_time_step.cpp:519`) | `_PIC_ECSIM_MODE_` (default NEW) | Order: E solve → `UpdateB` → `UpdateE` → `MoveParticles` → `UpdateJMassMatrix` |
| Matrix / RHS | `ecsim/get_stencil.cpp`, `ecsim/update_rhs.cpp`, `UpdateMatrixElement` `:6367` | `Solver->BuildMatrix/UpdateRhs` | `_PIC_STENCIL_NUMBER_` (default 81) | Unknown ΔE = E^{n+θ}−E^n; LHS I + (θcΔt)²∇×∇× + 4πθΔt M |
| Linear solver | `srcInterface/LinearSystemCornerNode.h:3333–3361` → SWMF `linear_solver_wrapper("GMRES")` | `Solver->Solve` `:6616` | `EFieldTol`=1e-6, `EFieldIter`=200 (`pic_fluid.cpp:48–49`) | No preconditioner; zero initial guess (`:6659`); achieved residual not returned (`linear_solver_wrapper.f90:75–76` are `intent(in)`) |
| Faraday | `ECSIM::UpdateB()` `:5499–6040` | `TimeStep` | `_PIC_FIELD_SOLVER_B_MODE_` (default CENTER) | B^{n+1}=B^n−cΔt curl_h E^{n+θ}, 2×2 face-averaged curl; buffer swap `:6037–6039` |
| Full-orbit current / mass matrix | `ECSIM::ProcessCell` (non-AVX `:1933–2507`, AVX `:2510–`), `UpdateJMassMatrix` `:3331` | `TimeStepInternal` | `_AVX_INSTRUCTIONS_USAGE_MODE_` | Ĵ = Σqα v W/V; M_ij = Σ(q²Δt/2m)α W_iW_j/V |
| Ion mover | `PIC::Mover::Lapenta2017` (`pic_mover_boris.cpp:870–`) | `MoveParticles` | `MoverIntegratorMode` | Uses E^{n+θ} (`SetBlock_E`, `pic_mover.cpp:616–633`) and B^n (`SetBlock_B` reads `PrevBOffset`, `:553–571`). Consistent with the mass matrix |
| GC mover (new) | `gyro/gyro_mover.cpp` `Mover_FirstOrder/SecondOrder`, `EvaluateRhsFromFields` | per-species callback (only `test/srcConstFieldBC/mover.cpp:73`) | `_PIC_GYROKINETIC_MODEL_MODE_`, `_USE_MAGNETIC_MOMENT_`, `_USE_PARTICLE_V_PARALLEL_NORM_` | Explicit Euler / RK2; V := v∥b + v_d |
| GC mover (legacy) | `pic_mover_guiding_center.cpp` `PIC::Mover::GuidingCenter::*` | `PIC::GYROKINETIC::Mover` (`pic_gyrokinetic.cpp:59`), several applications | `_PIC_MOVER_INTEGRATOR_MODE_` | V := v∥b only; SI q, m |
| GC species table | `pic_gyrokinetic.cpp` `SetGuidingCenterSpecies`, `Init` | `pic.cpp:2301` | `_ELECTRON_SPEC_` default on | |
| GC drift helper | `gyro/drift_velocity.cpp` | diagnostics | CPLR fields only | Not used by ECSIM |
| Divergence cleaning | `divECorrection`, `CheckDivECorrectionSupported` `:656–660` | `TimeStepInternal` | `DoDivECorrection` | FLUID coupler only |
| Tests | `test/srcCoreUnitTests/physics_t4.cpp:427,465` (`T4-GYRO-DRIFTS-001`, `T4-GYRO-VALIDITY-001`); `test/srcConstFieldBC` | — | — | Only the local RHS formula is unit-tested. No test of GC–ECSIM coupling, magnetization, energy, or waves |

### 3.2 ECSIM as implemented (confirmed by reading)
- θ defaults to 0.5 (`:189`). The field unknown is the increment ΔE at corners. B lives at cell centres (default). The curl operators are compact 2×2 face averages, and ∇×∇× is assembled as grad-div − Laplacian with optional higher-order stencils.
- Units: the solver works internally in Gaussian form (4π, c), with `E_conv`, `B_conv`, `length_conv`.
  - In NORM mode `LightSpeed = 1` (`:194`). The normalization (`units/pic_units_normalization.h:34`) uses the normalization speed U0 in place of c (`Si2NoE = (1e6/U0)/B0`). Therefore **c_sim = u_SI**: the NORM mode is a reduced-speed-of-light model with c_sim set by the user's velocity scale. This must be a declared approximation (§6.12).
- Ordering per cycle: the E solve uses Ĵ and M accumulated after the previous push. The ions are then pushed with E^{n+θ}(x^{n+1/2}) and B^n(x^{n+1/2}), and x advances with v^{n+1}. This is the Lapenta (2017) staggering, and the ion path is internally consistent.

### 3.3 GC particle machinery
- **New mover** (`gyro_mover.cpp`). The first-order Northrop closure in `EvaluateRhsFromFields` is algebraically correct:
  - v_E = E×B/B²
  - v_∇B = (μ/q) B×∇|B|/B²
  - v_c = (m v∥²/q) B×((B·∇)B)/B⁴ = (m v∥²/(qB)) b×κ
  - dv∥/dt = (q/m)E∥ − (μ/m) b·∇|B|

  It is unit-tested. Time integration is explicit (Euler / RK2 midpoint), with fields from `GetEBandGradB` (§3.5 F3). The mover commits V = v∥b + v_d and v⊥ = √(2μ|B|/m).
- **Legacy mover** (`pic_mover_guiding_center.cpp`):
  - It uses `PIC::MolecularData::GetMass/GetElectricCharge` (SI, `:216`) with ECSIM fields in code units.
  - It stores V = (p∥/m0) b only (`:475`), with the drift stored separately (`:465`).
  - μ is initialized with SI mass and code-unit v, B (`:138`).
- **Magnetic-moment initialization** in the only GC–ECSIM driver (`test/srcConstFieldBC/main_lib.cpp:281–286`) uses normalized m and a uniform B0. It is consistent with the new mover, but only for uniform-B tests.

### 3.4 GC–ECSIM coupling (`ProcessCell`)
For species flagged by `IsGuidingCenterSpecies` (`:2145`, AVX `:2693`), `ProcessCell` does the following:
- Deposits J += q V W/V with V taken as committed by the mover (`:2314–2318`).
- Skips the mass matrix (`:2371`).
- Deposits +μ b W per cell corner (`:2266–2286`) and adds a per-cell Q1 curl of these partial values to the corner currents (`:1879–1925`, `:2436–2438`).
- Adds ½m v⊥² to the energy diagnostic (`:2293–2296`).

### 3.5 Findings

| ID | Severity | Location | Finding | Evidence |
|---|---|---|---|---|
| F1 | Critical | `ProcessCell` `:2371`, AVX `:2956` | GC electrons contribute no implicit response; their current is explicit and lagged one solve. Consequences: (a) ω_pe·Δt < 2 retained for k∥B Langmuir; (b) lagged E×B current is a forward-Euler rotation of E at ω_s = ω_pe²/Ω_e, unstable for all Δt; (c) ECSIM's discrete energy identity does not hold for the coupled system | von Neumann, Appendix A.2 (idealized model, not production run) |
| F2 | Critical | `:1879–1925`, `:2266–2286` (and AVX copies) | Magnetization uses M = +μ b (should be −μ b: gyrating charges of either sign are diamagnetic). The per-cell interior-trace curl of *partial* (single-cell) nodal values is summed over cells; this yields 1/3 of curl M for smooth M. Net: J_M = −(1/3)·correct | Deterministic replica vs full-orbit CIC oracle: ratio −0.3331 (Appendix A.1). Analytic: per cell, Δm = G h/24 per corner pair, 8 cells → G/3 |
| F3 | Critical | `ECSIM::GetElectricField` `:7821–7834`, `GetMagneticField` `:7837–7850`; used by both GC movers and by μ initialization | Accessors ignore time-level offsets. E is read at offset 0 = E^{n+1} (`CurrentEOffset`=0), whereas the ion mover and the mass matrix use E^{n+θ}. B is read at byte offset 0, but `CurrentBOffset` alternates 0↔24 every step (`:6037–6039`), so the GC movers see B^n on one step and B^{n+1} on the next | Code reading; offsets at `:496–497`, `:512–514` |
| F4 | High | `pic_gyrokinetic.cpp:59`; `pic_mover_guiding_center.cpp:138,216,475` | The dispatcher routes GC species to the legacy mover (V = v∥b, SI q, m with code-unit fields; μ with SI mass). The ECSIM deposit assumes the new mover's V = v∥b + v_d; with the legacy mover every drift current is silently lost | Code reading |
| F5 | High | non-AVX `:2209–2217` vs AVX `:2756–2757`; default `_PIC_FIELD_SOLVER_INPUT_UNIT_ = SI` (`picGlobal.dfn:421`) | Non-AVX: NORM → `picunits::si2no_q/m`, SI → raw SI q, m combined with B in Gauss/c. AVX: always `charge_conv`/`mass_conv` (NORM: 1/e, 1/amu; SI: cgs). The two variants cannot both match the Lapenta mover's (q/m) for a given configuration. I did not establish which configurations are in production use | Code reading; must be decided by test GCV-03 |
| F6 | High (physics) | model | No electron polarization current. Continuous GC + vacuum-displacement model has a spurious mode at ω_pe²/Ω_e and lacks the electron contribution S_e = ω_pe²/Ω_e² to ε⊥ (lower-hybrid physics; whistler (1+k²d_e²) factor) | Continuous eigenvalues, Appendix A.3 |
| F7 | Medium | `ProcessCell` `:2289–2299` | GC energy diagnostic uses ½m(|V|²+v⊥²), i.e. includes ½m v_d², instead of ½m v∥² + μ|B| (+½m v_E² if polarization is modelled) | Code reading |
| F8 | Medium | `CheckDivECorrectionSupported` `:656–660` | Gauss's-law correction exists only for the FLUID coupler; standalone Moon/Enceladus domains have no charge-conservation control (ECSIM is not charge-conserving) | Code reading; Chen & Tóth (2019) |
| F9 | Medium | `LinearSystemCornerNode.h:3348–3361`; `linear_solver_wrapper.f90:75–76` | GMRES unpreconditioned; zero initial guess; achieved residual/iterations not available to AMPS, so non-convergence is silent | Code reading |
| F10 | Medium | units | NORM mode sets c_sim = u_SI. GC electrons stream at v_te∥; causality and ε0-scaling (ω_pe,sim = ω_pe u_SI/c, λ_D,sim = λ_D c/u_SI, S_e,sim = S_e u_SI²/c²) must be declared and tested | Normalization header `:34` |
| F11 | Medium | `GetMagneticFieldGradient` `:7854–7921` | ∇B from half-cell finite differences of the linear interpolant; one-sided at boundaries; not the adjoint of any magnetization deposit → no discrete consistency between mirror force/∇B drift and J_M | Code reading |
| F12 | Medium | `gyro_mover.cpp:331–353, 446–451` | Zero-B or non-finite RHS silently yields zero drift/acceleration (the particle stays in place); no ε_ρ, ε_κ, Ω_eΔt monitoring; surface interaction is deletion inside `_RADIUS_` only | Code reading |
| F13 | Low | `drift_velocity.cpp:135–139` | Dead debugging block (`if (fabs(vDrift[i])>10.0) {a=2;...}`) | Code reading |
| F14 | Coverage | tests | No test exercises GC species through `ProcessCell`, the field solve, or energy/charge budgets | `grep` of `test/` |
| F17 | High (physics) | `gyro_mover.cpp` `EvaluateRhsFromFields`; also this proposal's v̄∥ update in §6.2/§6.7 | The Northrop-form parallel equation m dv∥/dt = qE∥ − μ b·∇|B| omits the coupling term m v∥ κ·v_E, i.e. v∥κ·(E*×b)/B. The field does work qE·v_c on the curvature-drift current, and that energy must appear in ½mv∥². Without the term, energy is not conserved at equation level, independently of Δt. The Littlejohn/Cary–Brizard B*∥ form (§5.1) conserves it | ODE-level check, `proposal_checks/decision_scales.py` Part D: median 3.8%, max 20% energy error at ε ≈ 0.1; forms A, B, D exact to 10⁻¹³ (`DECISION_SUPPORT_RESEARCH.md` §5). Derivation: qE·v_c = m v∥² κ·(E×b)/B = m v∥² κ·v_E |

Not inspected in detail: `UpdateJMassMatrixGPU` (`:4309`) and the multithreaded variants. They call `ProcessCell` and inherit F1, F2 and F5 if so. That has to be confirmed.

**Status after work package 2 (2026-11-27, §13).**
- Fixed in the non-AVX `ProcessCell`, which the user confirmed is the variant used in practice:
  - F5: SI mode now uses `q·charge_conv`, `m·mass_conv`;
  - F2: Galerkin dipole deposit, option E below;
  - F7: W_gc = ½mv∥² + μ|B|.
  - New finding **F16**, also fixed: the GC corner second moments, used for output and by the fluid coupler, lacked the gyration pressure. They now add w μ|B|(δ_ij − b_i b_j).
- Every multithread/OpenMP/GPU caller of `UpdateJMassMatrix` calls this same function, so they inherit the fix. Re-check: lines 4046, 4134 and 4494 of the pre-change file.
- Unchanged:
  - the AVX `ProcessCell`, which still has F2, and in NORM mode uses `charge_conv`/`mass_conv` instead of the mover's `si2no_q/m`;
  - F1, F3, F4, F6, F8–F14.
- New finding **F15** (Medium): in NORM mode with a non-default `PIC::Units::Factors`, the `qom`/`q_I` tables of `UpdateJMassMatrix`, the GPU path and the net-charge/divE-correction routines use `charge_conv = 1/e`, whereas `ProcessCell` and the movers use `si2no_q`. The two coincide only for the default `InitializeAMUChargeNormalization` factors. The divE correction is FLUID-only, so this matters for coupled runs. Not fixed.

### 3.6 Sound and reusable
- The ECSIM solve, its storage layout, the MPI exchange of J and the 243-double corner mass matrix, and the ion mover with correct time levels.
- The local GC drift algebra and its typed status codes (`EvaluateRhsFromFields`).
- The particle-buffer GC slots: μ, v∥, v⊥, v_d.
- The species-selection table, and the semantic RHS-support design (robust to offset swaps).

---

## 4. Explicit versus implicit field solver

### 4.1 Constraints of an explicit electromagnetic PIC (Yee/leapfrog + explicit push)

| Constraint | Condition | Removed by GC electrons? | Removed by θ-implicit (ECSIM-type) coupling? |
|---|---|---|---|
| Light-wave CFL (3-D) | c·Δt < Δx/√3 | No | Yes (any c·Δt/Δx; dispersion error at k·cΔt ≳ 1) |
| Plasma oscillation | ω_pe·Δt < 2 (field-aligned Langmuir persists for GC electrons) | No | Yes, provided the electron parallel response is in the mass matrix |
| Finite-grid (aliasing) instability | Δx ≲ πλ_De for momentum-conserving explicit PIC (Birdsall & Langdon) | No (parallel dynamics alias the same way) | Practically yes: exact energy conservation bounds numerical heating (Lapenta 2017) |
| Electron gyration | Ω_e·Δt ≲ 0.2–0.5 for accuracy | Yes | Stability only; full-orbit electrons at Ω_e·Δt ≫ 1 have aliased orbits (artificial ρ_eff ~ v⊥Δt/2) and wrong ∇B drift (Vu & Brackbill 1995) |
| E×B (Hall) electron current | lagged/forward-Euler evaluation is unconditionally unstable (ω_s = ω_pe²/Ω_e rotation); time-centred evaluation needed | — | Yes, if E×B is in the mass matrix |
| Whistler / EMHD branch | Δt ∝ Δx² (ω ∝ k²) for explicit Hall | — | Yes |

### 4.2 Quantified for the target regimes (Table 2, from `plasma_scales.py`)

| | Moon, solar wind (Δx=5 km) | Moon, plasma sheet (Δx=20 km) | Enceladus (Δx=1 km) |
|---|---|---|---|
| Explicit Δt = min(CFL, 2/ω_pe) | 9.6 µs | 38.5 µs | 1.9 µs |
| Explicit steps per ion gyroperiod | 1.4×10⁶ | 3.4×10⁵ | 1.9×10⁶ |
| Δx/λ_De (explicit requires ≲ π) | 434 | 66 | 796 |
| Implicit Δt: Ω_iΔt = 0.1 / ion transit Δx/max(u, v_ti) / electron transit Δx/v_te | 0.21 s / 12.5 ms / 3.4 ms | 0.21 s / 37 ms / 2.1 ms | 57 ms / 38 ms / 1.7 ms |
| Step gain (transit-limited) / with e-sub-cycling | 357× / 1.3×10³× | 55× / 970× | 875× / 2×10⁴× |
| At implicit Δt: Ω_eΔt, ω_peΔt, cΔt/Δx | 3.0, 434, 206 | 1.9, 66, 32 | 96, 796, 505 |

An identity that controls the GC benefit: at the electron-transit-limited step Δt = Δx/v_te,

```
Ω_e Δt = Δx / ρ_e .
```

So the time-step gain from GC electrons relative to resolved-gyration full-orbit electrons equals Δx/ρ_e, which is also the GC validity parameter. GC electrons are therefore beneficial exactly where they are valid. Beyond that, the gain comes only from exceeding the transit limit, through sub-cycling or by accepting k·v_te·Δt > 1; the latter is an accuracy question to be settled by test GCV-09, not assumed.

### 4.3 Linear-stability evidence (`vonneumann_gc_coupling.py`)
The scripts use a single Fourier mode with a spectral curl, uniform cold plasma, Gaussian units with c = 1, and immobile ions. Three schemes are compared:
- **AMPS-now** reproduces the current coupling: θ-solve, then the GC push with E^{n+1}, then an explicit current in the next solve.
- **GC-impl** is the proposed mass-matrix coupling.
- **explicit** is leapfrog.

**Field-aligned Langmuir, spectral radius:**

| ω_pe·Δt | 1.9 | 2.1 | 5 | 20 | 200 |
|---|---|---|---|---|---|
| AMPS-now | 1.0000 | 1.877 | 23.0 | 398 | 4.0×10⁴ |
| GC-impl (θ=½) | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |

**Transverse k∥B mode, k·d_e = 0.3, ω_pe/Ω_e = 100:**

| Ω_e·Δt | 10⁻³ | 10⁻² | 10⁻¹ | 1 | 10 |
|---|---|---|---|---|---|
| AMPS-now | 10.05 | 97.8 | 308 | 44.4 | 5.6 |
| GC-impl | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |

**Explicit leapfrog with a pointwise time-centred (Crank–Nicolson) Hall term** is stable for this transverse k∥B mode at every Δt tested. This shows the E×B term must at least be time-centred. It does not rescue explicit schemes, because the O-mode/Langmuir branch (E∥B) still requires √(ω_pe² + c²k²)·Δt < 2.

**Continuous-model eigenfrequencies** (|ω|/Ω_e, k∥B transverse, ω_pe/Ω_e = 100):

| k·d_e | GC, no e-polarization | GC + e-polarization | cold full-orbit electrons |
|---|---|---|---|
| 0.3 | 0.090; **1.0×10⁴** | 0.083; 1.083 | 0.083; 104; 105 |
| 1 | 1.000; **1.0×10⁴** | 0.618; 1.618 | 0.500; 141; 142 |
| 3 | 8.99; **1.0×10⁴** | 2.54; 3.54 | 0.90; 316 |

Without electron polarization the model contains a non-physical mode at ω_pe²/Ω_e, and its whistler frequency follows the inertialess k²d_e²Ω_e law. With polarization, the whistler matches the cold full-orbit value at k·d_e = 0.3 (0.083 vs 0.083), and the residual fast mode is bounded near Ω_e. That mode lies outside GC validity and must be stepped over stably (θ ≥ ½). At k·d_e ≳ 1 the GC model departs from the cold full-orbit result, as expected (ω ~ Ω_e). This sets the resolution rule: do not resolve k·d_e ≳ 1 with GC electrons unless ε_ω remains small.

### 4.4 Benefits of the implicit field solver
1. **No light-wave CFL.** The true speed of light can be used (SI mode, or NORM with u_SI = c), which removes the reduced-c approximation (F10). The cost moves into the conditioning of the linear solve.
2. **No ω_pe·Δt limit**, provided the GC parallel response is in the mass matrix. At ω_pe·Δt ≫ 1 the implicit response suppresses unresolved charge-separation oscillations and drives the solution toward the quasi-neutral limit with a self-consistent ambipolar E∥, as in direct-implicit and implicit-moment PIC. This matters for lunar-wake refilling and plume/wake boundaries. How closely the quasi-neutral limit is recovered is a measured property (GCV-05, GCV-09), not an assumption.
3. **No finite-grid instability.** Δx can exceed λ_De by 10²–10³ without grid heating, because energy is conserved. Without this, global lunar or Enceladus domains are out of reach regardless of time step.
4. **Stable Hall/E×B and whistler dynamics** at ion-scale steps (§4.3).
5. **Discrete energy conservation as an invariant.** It gives long-run stability and is the strongest verification oracle available for the coupled system (§6.9).
6. **The time step is set by the physics of interest:** ion gyration, ion transit, electron parallel transit, and GC validity.
7. **Natural fit with AMPS.** The ECSIM machinery (matrix pattern, mass-matrix storage, MPI exchange) already exists. The GC response is the asymptotic limit of the existing α-tensor (Appendix A.4), so the change is local to the deposit and the mover.

### 4.5 Costs and risks of the implicit route, and mitigations

| Risk | Mechanism | Mitigation / test |
|---|---|---|
| Linear-solve cost | Condition grows with (θcΔt/Δx)² and with anisotropic GC terms ~(ω_peΔt)²bb, ω_pe²Δt/Ω_e, S_e | Right-preconditioning inside AMPS's matvec wrapper (3×3 block-Jacobi of I + 4πθΔt M_ii first; physics-based/multigrid later); report iterations and true residual (GCV-11) |
| Unresolved modes | θ = ½: undamped, frequency-aliased (ω_num = (2/Δt)·atan(ωΔt/2)); θ > ½: damped with energy loss | θ = ½ default; θ > ½ only as declared damping with energy-loss accounting; noise-spectrum test (GCV-08) |
| Energy exact only within the linearization | μ|B(X)| depends on position; the semi-implicit scheme is exact for fixed-position exchange only | Quantify O(Δt²) error (GCV-10); optional Picard/discrete-gradient iteration (Phase 4) |
| Charge conservation | ECSIM is not charge-conserving | GL-ECSIM-type particle-position correction extended to GC markers, standalone BCs (Phase 3) |
| Electron transit accuracy | Electrons crossing many cells per step see weights fixed at X^{n+1/2} | Δt ≤ Δx/v_te∥ initially; sub-cycling / orbit averaging as a later research item |

### 4.6 Alternatives considered
- **Explicit PIC with reduced c and reduced m_i/m_e.** Rejected for science: the λ_De and ω_pe constraints remain, and S_e, S_i, d_e/d_i and ordering parameters are distorted.
- **Darwin or quasi-neutral field model.** Examples: the original GeFi of Lin et al. (2005, potentials, no displacement current), and recent quasi-neutral DK-electron/FK-ion formulations (arXiv:2605.23573, arXiv:2606.21423). These remove light waves and the spurious fast branch by construction. However, they require a different field solver (potentials or a generalized Ohm's law), and recent work (arXiv:2607.09046) reports a parallel-Ohm's-law cancellation problem that needs special time integration. Recommended as a later comparison model, not the primary path.
- **Fully implicit nonlinear (JFNK) PIC** (Chen & Chacón 2015; electrostatic AP variant Chen & Chacón 2023). This is the gold standard for exact energy and local charge conservation, at substantially higher implementation cost. The proposal keeps a path to it (Phase 4 nonlinear iteration).
- **Asymptotic-preserving full-orbit electrons** (Ricketson & Chacón 2020) instead of GC markers. One mover works across magnetized and unmagnetized regions, including nulls, with no magnetization closure. It requires per-particle nonlinear iteration and adaptive Δt. Recommended as the fallback for regions where GC validity fails (Phase 5), and as an independent oracle for GC results.

### 4.7 Recommendation
Keep the ECSIM semi-implicit architecture. Add a GC-electron implicit response, consistent magnetization and mirror-force operators, preconditioning with convergence control, and Gauss-law control. Retain an upgrade path to nonlinear (energy-exact) iteration and to AP full-orbit electrons where GC fails.

---

## 5. Proposed physical model

### 5.1 Electrons (first-order guiding centre)
Production form: Littlejohn (1983) / Cary & Brizard (2009), which conserves ε = ½ m v∥² + μ|B| exactly in static fields and has phase-space Jacobian B*∥. In SI units:

```
B*  = B + (m v∥ / q) ∇×b ,     B*∥ = b·B* ,      E* = E − (μ/q) ∇|B|  (− (m v∥/q) ∂b/∂t)
dX/dt   = ( v∥ B* + E* × b ) / B*∥
m dv∥/dt = q B*·E* / B*∥
dμ/dt   = 0 ,     μ = m v⊥² / (2|B|)
```

To first order this reproduces v∥b + v_E + v_∇B + v_c and the mirror force, and is the form that `EvaluateRhsFromFields` already implements in the Northrop limit. The B*∥ correction and the ∂b/∂t term are O(ε). They are retained in the reference evaluator for tests and selectable in production. Whether production may drop them is decided by GCV-05/GCV-10 measurements, not assumed.

**Electron polarization drift** (required, §4.3) is retained in its linear form:

```
v_pol = (m / (q |B|²)) (I − bb) ∂E/∂t            (SI)
```

Its convective part, (m/(qB²)) (v_E·∇) v_E-type terms, is neglected at first order. That neglect is a documented approximation, monitored through ε_ω.

### 5.2 Ions
Unchanged: full-orbit ECSIM (Lapenta 2017) markers. The mover must use E^{n+θ}(x^{n+1/2}) and B^n(x^{n+1/2}), as it does today.

### 5.3 Field equations and GC sources
SI form (the code's Gaussian form follows by the standard substitutions):

```
∂B/∂t = −∇×E
ε0 ∂E/∂t = ∇×B/μ0 − J ,          J = J_i + J_gc + J_pol + ∇×M
J_gc  = Σ_e q w (v∥ b + v_E + v_∇B + v_c) S(x − X)
J_pol = Σ_e (m w/|B|²) (I − bb) ∂E/∂t S(x − X)
M     = − Σ_e μ w b S(x − X)                       (diamagnetic sign)
ρ     = ρ_i + Σ_e q w S(x − X) − ∇·P_pol ,  P_pol = Σ_e (m w/|B|²)(I − bb) E S(x − X)
```

The ∇B-drift current and ∇×M together give the diamagnetic current b×∇p⊥/B, so both must be present. The polarization charge accompanies J_pol so that continuity and Gauss's law stay consistent. The variational foundation of these source terms, including the moving-dipole contributions neglected here at first order, is Brizard & Tronci (2016). A discrete-action derivation for drift-kinetic electrons coupled to fully kinetic ions on dual grids is Meng et al. 2025 (arXiv:2504.02047).

### 5.4 Energy
```
W = ∫ (ε0 E²/2 + B²/(2μ0)) dV + Σ_i ½ m v² + Σ_e [ ½ m v∥² + μ|B(X)| + ½ m |v_E|² ]
```
The last term appears only when polarization is modelled. The diagnostic (F7) must use exactly this functional.

### 5.5 Validity monitor (new; never silent)
Per cell and per step, compute ε_ρ, ε_κ, Ω_eΔt, |B|/B_ref, the fraction of GC markers violating thresholds, and the electron transit Courant number v∥Δt/Δx. Outcomes:
- If a declared threshold is exceeded, the run records the cells and steps in its manifest, and the result inherits a FAIL/flag status for that region.
- A zero or non-finite RHS (zero B, non-finite field) is a typed per-particle event with a declared terminal action (delete with accounting, or hand-off to the Phase-5 fallback mover). It is never a silent freeze.

The thresholds are physics choices that must be frozen before use. This document does not choose numbers for them.

---

## 6. Proposed discretization (one time step)

### 6.1 State and staggering
- Ions: (x^{n+1/2}, v^n), as now.
- GC electrons: (X^{n+1/2}, v∥^n, μ).
- Fields: E^n at corners, B^n at centres. The solve gives E^{n+θ}. Then B^{n+1} = B^n − cΔt curl_h E^{n+θ}, and E^{n+1} = (E^{n+θ} − (1−θ)E^n)/θ.

### 6.2 GC linear response and mass matrix
At fixed X_p = X^{n+1/2}, with b, |B| from B^n(X_p) and ∇|B| from the adjoint operator of §6.5:

*Correction (work package 2, F17).* The Northrop-form v̄∥ update below omits the curvature coupling v∥ κ·v_E. It does not conserve energy at equation level. It must be replaced by the Littlejohn/Cary–Brizard form (B*·E*/B*∥), or at minimum be augmented by v∥κ·(E^{n+θ}×b)/|B|, which is linear in E^{n+θ} and therefore enters A_p (§9 D6). The time-centring for an exact discrete identity remains to be derived.

```
v̄∥   = v∥^n + (Δt/2) [ (q/m) b·E^{n+θ} − (μ/m) b·∇|B| ]
v_E   = E^{n+θ} × B / |B|²  = −[b]× E^{n+θ} / |B|
v_pol = (m/(q|B|² θΔt)) (I − bb) (E^{n+θ} − E^n)
J_p   = q w [ v̄∥ b + v_E + v_pol + v_∇B + v_c ]        (v_∇B, v_c with B^n, v∥^n: explicit)
```

So J_p = Ĵ_p + q w A_p E^{n+θ}, with the per-marker response tensor (SI):

```
A_p = (qΔt/(2m)) b bᵀ  −  [b]×/|B|  +  (m/(q|B|² θΔt)) (I − b bᵀ)
M_ij += (q w / V) W_i(X_p) W_j(X_p) A_p            (same 27-neighbour 3×3 blocks as ECSIM)
```

**Consistency with ECSIM (verified).** For the full-orbit ECSIM response, (q²Δt/2m)·α with α as built in `ProcessCell`, the large-Ω·Δt expansion at θ = ½ gives exactly q·A_p, with relative remainder O((Ω·Δt)⁻³). The measured remainders are 9.0×10⁻³, 9.3×10⁻⁶ and 9.3×10⁻⁹ at Ω·Δt = 10, 100 and 1000 (Appendix A.4). Consequences:
- The GC electrons have the same leading-order linear E-response as ECSIM full-orbit electrons would have at Ω_eΔt ≫ 1. The GC model additionally supplies correct ∇B/curvature drifts and magnetization and removes gyro-aliasing.
- No new matrix pattern is needed. A_p is added to `MassMatrix_GGD` exactly where α is for full-orbit species. The existing (i,j)/(j,i) block assembly (`:2459–2487`) is valid because A_p, like α, multiplies the symmetric W_iW_j.
- The equivalence holds at θ = ½, because ECSIM's α does not depend on θ. For θ ≠ ½ the GC polarization coefficient follows its own time discretization, (E^{n+1}−E^n)/Δt = (E^{n+θ}−E^n)/(θΔt), and no equivalence with α is claimed.

### 6.3 Explicit part Ĵ_e
```
Ĵ_p = q w [ (v∥^n − (Δt/2)(μ/m) b·∇|B|) b + v_∇B(μ, B^n) + v_c(v∥^n, B^n) − (m/(q|B|²θΔt))(I − bb) E^n ]
```
It is deposited from the reduced state (v∥, μ), not from V. This removes the dependence on V conventions (F4).

### 6.4 Magnetization current (adjoint-consistent)
1. Deposit M_c = −Σ μ w b W_c(X)/V to **cell centres**, where B lives, using the same interpolation weights the movers use for B.
2. Exchange ghost layers of M across blocks and MPI ranks. This is required: the present per-cell in-place approach avoided the exchange, but its result is wrong (F2).
3. Compute J_M at corners with the **same discrete center→corner curl used for ∇×B** in the E equation (the 2×2 face-averaged curl of `get_stencil.cpp`). Add J_M to the explicit Ĵ, because μ and b come from B^n.

**Implemented now (work package 2): option E, the cell-local Galerkin dipole deposit.** The non-AVX `ProcessCell` deposits

```
V J_c += c Σ_p m_p × ∇S_c(X_p) ,     m_p = −μ_p w_p b_p   (corner CIC weights S_c)
```

It was chosen because it fits the existing cell-local `ProcessCell` structure: one particle writes only the 8 corners of its cell, and the standard J exchange assembles the result. Neither a new halo exchange of M nor a second pass is needed. Properties:
- exact for linear M (Appendix A.1, row E);
- Σ_c m×∇S_c = 0;
- field work Σ_c J_c·E_c VΔt = cΔt Σ_p m_p·(∇×E_h)(X_p).

The particle side, μ b·ΔB_h(X_p), uses the trilinear interpolation of cell-centred ΔB_c = −cΔt(∇×E_h)(x_c).
- The two differ pointwise at **first order** in h, even for smooth fields. ∇×E_h of the trilinear corner field is piecewise and jumps across cell faces, while the interpolated cell-centre values are continuous.
- The replica `proposal_checks/roadmap_checks/adjoint_magnetization_check.py` gives a relative pointwise mismatch of 0.43, 0.20 and 0.092 at h = 1, ½ and ¼.
- *Correction (2026-11-28):* an earlier version of this paragraph stated O(h²), which was wrong.

**Option E is therefore consistent only to O(h) per marker, and it is not discretely adjoint to ECSIM's Faraday update.** The current it deposits is still exact for linear M (GCV-01). The centre-deposit construction D below is exactly adjoint, but it needs a separate deposit pass and a ghost exchange of M. The choice between E and D is decision 2 of §9.

Verification of D: this construction reproduces the full-orbit oracle exactly (ratio 1.0000, Appendix A.1, closure D). Because curl_h(center→corner) is the transpose of the Faraday curl (corner→center) under the ECSIM inner products, the field work is ∫J_M·E^{n+θ}Δt = −V Σ_c M_c·(B^{n+1} − B^n)_c (SI). With the §6.5 identity this equals Σ_p μ_p w_p b_p·ΔB_h(X_p), the particles' magnetic-moment energy gain at fixed position. That is the discrete form of μ∂B/∂t, so the magnetic-moment energy exchange is discretely consistent. The adjoint identity and div_h(curl_h M) = 0 must be confirmed in the production operators (GCV-02); the replica only tested the face-averaged curl on a uniform grid. AMR resolution jumps need a dedicated test.

### 6.5 Mirror force and ∇B drift (adjoint-consistent interpolation)
Use one set of weights W_c for both directions:

```
B_h(X)  = Σ_c W_c(X) B_c                                (field → particle)
M_c     = −(1/V) Σ_p μ_p w_p b_p W_c(X_p)               (particle → field, same W_c)
⇒  Σ_p μ_p w_p b_p · ΔB_h(X_p) = −V Σ_c M_c · ΔB_c       (exact for any ΔB)
∇|B|(X) := ∇|B_h|(X)   (exact derivative of the interpolant; used in the mirror force and v_∇B)
```

In words: interpolate B to particles with the transpose of the M-deposit weights, and take ∇|B| as the exact gradient of that interpolant, not a half-cell finite difference of it (F11). This is the "self-consistent interpolation of ∇B from grid to particle and of the magnetization from particle to grid" that arXiv:2610.01429 reports to be necessary for discrete energy conservation in an electromagnetic drift-kinetic PIC. Trilinear interpolation of a cell-centred field has a piecewise-constant, discontinuous gradient. The proposal therefore requires a decision between three options:
- (a) the exact gradient of the trilinear interpolant (discontinuous across cells; energy-consistent);
- (b) a smoother (e.g. quadratic B-spline) shape for the B/M pair. *Correction (work package 2):* the B/M kernel can be chosen independently of the J/E kernel (arXiv:2610.01429 uses S₂ for B/M and S₁ for J/E). So (b) widens only the M deposit and its ghost exchange; it does not enlarge the mass-matrix pattern (§9 D7);
- (c) gradient interpolation from a nodal ∇|B|.

Only (a) and (b) are energy-consistent. The decision should follow GCV-04/GCV-10 measurements of orbit accuracy against energy error.

### 6.6 Field solve, preconditioning, convergence control
- LHS: I + (θcΔt)²curl_h curl_h + 4πθΔt (M_ions + M_GC), using the existing pattern. The GC E×B term makes the blocks non-symmetric; GMRES is appropriate.
- Preconditioner: right-preconditioning implemented inside AMPS's `matvec` wrapper, so the SWMF library is untouched. Start with block-Jacobi on the local 3×3 diagonal block (I + 4πθΔt M_ii + diagonal of curl-curl). Iteration counts versus ω_peΔt, Ω_eΔt and cΔt/Δx are a reported metric. Stronger preconditioners (line or multigrid on curl-curl, or physics-based) are added only if the measured counts require them.
- Convergence: after `Solve`, compute the true residual ‖b − A x‖/‖b‖ with one extra matvec, record it in the run manifest, and classify a step as ERROR when it exceeds the declared tolerance. Initial guess ΔE from the previous step's increment (optional).

### 6.7 Particle push after the solve
- Ions: unchanged.
- GC electrons, at fixed X^{n+1/2} with E^{n+θ}, B^n and the §6.5 gradient:
  ```
  v∥^{n+1} = 2 v̄∥ − v∥^n
  X^{n+3/2} = X^{n+1/2} + Δt [ v∥^{n+1} b + v_E(E^{n+θ}) + v_∇B + v_c(v∥^{n+1}) + v_pol ]
  ```
  This mirrors ECSIM's x^{n+3/2} = x^{n+1/2} + Δt v^{n+1}. It replaces the use of `ECSIM::GetElectricField/GetMagneticField` in the GC movers (F3). A time-level-explicit accessor API (`GetElectricField(E, x, node, TimeLevel::NPlusTheta)` etc.) is introduced; the old accessors are kept for diagnostics with documented semantics.
- Surface crossing (internal boundary) is handled on the GC segment X^{n+1/2} → X^{n+3/2}, with accounting (§6.11).

### 6.8 Gauss's law
Extend the GL-ECSIM particle-position correction (Chen & Tóth 2019) to GC markers, including the polarization charge when J_pol is on. Implement the boundary conditions for standalone domains, removing the FLUID-only restriction (F8). Report the Gauss residual every step.

### 6.9 Energy accounting: what is exact and what is not
With θ = ½:
- Ion–field exchange is exact (ECSIM).
- GC parallel exchange is exact: ½m(v∥^{n+1}² − v∥^n²) = q v̄∥ E∥^{n+θ}Δt − μ v̄∥ b·∇|B| Δt.
- E×B does no work.
- Polarization exchange matches the change of ½m|v_E|² to O(Δt²).
- The magnetic-moment exchange with ∂B/∂t is exact by the adjoint construction (§6.4).

What is **not** exact in the semi-implicit scheme is the change of μ|B(X)| when X moves through ∇|B|, which in the continuous system is balanced by the work of E on v_∇B and of the mirror force on v∥. It holds only to O(Δt²) because |B(X)| is nonlinear in X. Two options:
- (i) Accept and measure the error (GCV-10 reports it).
- (ii) Phase 4: a discrete-gradient (average-vector-field) evaluation of ∇|B| along the segment, with a Picard iteration of the coupled particle–field step, which makes the total energy exact to the nonlinear tolerance (cf. Chen & Chacón 2015; arXiv:2610.01429).

### 6.10 Time step and sub-cycling
Initial rule: Δt ≤ min(0.1/Ω_i, Δx/max|v_i|, Δx/v_te∥). The coefficients are subject to convergence tests, not frozen here. Electron sub-cycling with an orbit-averaged current, which is the 4–23× potential gain in Table 2, is a research item. It breaks the single linearization of §6.2, so its energy-conserving form needs its own derivation and tests before adoption.

### 6.11 Boundaries, injection, surfaces (capability gaps, not assumed)
- **Injection.** GC markers need (X, v∥, μ) sampled from the declared distribution in the local B frame. For a drifting Maxwellian, the E×B part of the bulk flow is carried by v_E, not by v∥. The sampler must be consistent with the moments that the field solve expects (GCV-07).
- **Lunar surface.**
  - What exists: absorption of GC markers whose GC crosses the surface, with charge accounting.
  - Not available and not modelled: an unresolved photoelectron/secondary-electron sheath (λ_D ~ m), surface charging, and photo/secondary emission.
  - Any electron surface boundary condition beyond absorption is a separate capability that requires authoritative inputs.
- **Enceladus.** These processes are absent from the GC path: dust charging (an electron sink inside the plume), electron–neutral collisions (which break μ conservation and need a collision operator in (v∥, μ)), and ionization sources. They are required for plume physics.

### 6.12 Units
- Qualify the coupling in exactly one internal unit convention before enabling the other: resolve F5 through GCV-03 rather than by inspection.
- Declare c_sim in every run manifest. In NORM mode require c_sim ≫ max(v_te∥, v_A, |u|), with a c_sim-convergence test (GCV-13). Otherwise prefer true c, which the implicit solver allows.

---

## 7. Implementation plan

The plan is phased. Each gate requires the listed tests to PASS in a linked production build. No phase relaxes an earlier criterion. Production changes are made only after approval of this proposal.

| Phase | Content | Main files | Gate (tests §8) |
|---|---|---|---|
| 0 — Fence and instrument | Runtime guard: abort if any GC species is active with ECSIM until Phase 2 passes (prevents unphysical runs). Residual check after `Solve`. Time-level-explicit field accessors. GC energy functional diagnostic. Remove dead code F13 | `pic_field_solver_ecsim.cpp`, `srcInterface/LinearSystemCornerNode.h` (AMPS side only), `gyro/drift_velocity.cpp` | GCV-03 (unit/consistency, ions only), GCV-11 (residual reporting) |
| 1 — GC implicit response | A_p in `ProcessCell` (both variants, GPU path audited). Ĵ_e from the reduced state. New GC mover consistent with §6.7. Dispatcher routes to it. Legacy mover kept for non-ECSIM applications only | `pic_field_solver_ecsim.cpp`, `gyro/gyro_mover.{h,cpp}`, `pic_gyrokinetic.cpp`, `pic.h` | GCV-03 (GC), GCV-04, GCV-05, GCV-06 |
| 2 — Magnetization and mirror force | Centre-deposited M, ghost exchange, curl_h → J_M. Adjoint ∇|B| interpolation (§6.5 option chosen by measurement). Replace F2 closure | `pic_field_solver_ecsim.cpp`, new `ecsim/gc_magnetization.cpp`, `gyro/` | GCV-01, GCV-02, GCV-10 (μB exchange part), GCV-12 |
| 3 — Polarization, Gauss, preconditioner | J_pol / P_pol, switch `_PIC_GC_ELECTRON_POLARIZATION_MODE_` (default ON once qualified). GL correction for GC markers and standalone BCs. Block-Jacobi preconditioner | `pic_field_solver_ecsim.cpp`, `ecsim/*`, divE path | GCV-07, GCV-08, GCV-09, GCV-11, GCV-14 |
| 4 — Energy-exact option, sub-cycling (research) | Discrete-gradient ∇|B| + Picard iteration; orbit-averaged electron sub-cycling | new modules | GCV-10 at nonlinear tolerance; sub-cycling-specific tests (to be specified) |
| 5 — Validity monitor and fallback | Monitor (§5.5) with manifest output; optional hand-off GC ↔ AP full-orbit electrons (Ricketson & Chacón 2020) in invalid regions; cross-model benchmark | `gyro/`, mover infrastructure | GCV-15, GCV-16 |
| 6 — Application integration | Moon/Enceladus drivers, injection, surface accounting; observational work only after the gates of the respective roadmap | `srcMoon` (subject to its AGENTS/roadmap), Enceladus app | per application roadmap |

New compile-time and run-time options:
- `_PIC_GC_ELECTRON_IMPLICIT_MODE_`
- `_PIC_GC_ELECTRON_POLARIZATION_MODE_`
- `_PIC_GC_MAGNETIZATION_MODE_` (OFF / CENTER_ADJOINT)
- `GC_GRADB_INTERPOLATION` (TRILINEAR_EXACT / QUADRATIC)
- validity thresholds
- θ

Each is documented with units and default, and recorded in the run manifest.

---

## 8. Verification plan

**Common conventions.** These apply to every card unless a card states otherwise.

| Field | Convention |
|---|---|
| Labels | `GCV-xx` are **provisional** and not registered. They are not U/I roadmap IDs (§10) |
| Production entry points | `ECSIM::TimeStep`, `UpdateJMassMatrix`/`ProcessCell`, the GC mover callback, `Lapenta2017`, `UpdateB/UpdateE`, via a thin test driver in `test/` (pattern of `test/srcConstFieldBC`). No test-only physics |
| Units / frames | Unit system as declared per run (NORM or SI, never mixed). Simulation frame is Cartesian inertial. Time is in steps × Δt |
| Stochastic controls | Fixed seed recorded; quiet starts where stated; ensembles of ≥ 8 seeds for statistical criteria, reporting mean ± standard error |
| Artifacts | `test_output/gc_pic/<test>/<timestamp>/` containing stdout/stderr, `result.json`, `run_manifest.json` (source revision, build flags, compiler/MPI/OpenMP, θ, c_sim, Δt, Δx, seeds, layout), input snapshot, science metrics |
| Status semantics | PASS / FAIL / ERROR / SKIPPED per AGENTS.md. Any test whose predecessor is not PASS is SKIPPED |
| Required data | None: all oracles are analytical or independent numerical references. Data hashes: n/a |
| Thresholds | Thresholds marked PROPOSED must be frozen at review **before** first execution. Round-off thresholds are set from a null run defined in the card, never after seeing the result |

| ID | Name / purpose | Oracle | Procedure and metrics | PROPOSED acceptance | Expected failure modes | Predecessors |
|---|---|---|---|---|---|---|
| GCV-01 | Magnetization current vs full-orbit kinematics | Full-orbit CIC deposit of gyrating electrons (quiet phase start) around the same GC lattice; analytic J = ∇×M = μ b×∇n for uniform b (here J_y = +μ dn/dx) | Uniform B; GC density linear in x; compare production J_M at interior nodes with the oracle; repeat for density gradient ⊥ to B in two orientations, and for a ∇|B| case | |J_M/J_oracle − 1| ≤ 10⁻¹⁰ (deterministic lattice; round-off floor from a uniform-density null run where J must be 0) | sign error, factor 1/3 (current code: −0.3331), missing ghost exchange at block faces | GCV-03 |
| GCV-02 | Discrete identities of J_M | Exact algebra | div_h J_M at centres; adjoint identity ∫J_M·E = −Σ M·curl_h E for random E, M; on uniform and AMR-refined meshes | |div_h J_M| and adjoint mismatch ≤ round-off floor (null: E=0, M=0) × 10 | non-mimetic operators at AMR interfaces | — |
| GCV-03 | Mass-matrix / mover consistency (ions and GC electrons) | Finite-difference linear response of the **production** mover: δJ = [J(E+εδE) − J(E)]/ε vs M δE | Random E, δE, fixed particles; each unit mode; non-AVX, AVX and GPU paths | relative mismatch ≤ 10⁻⁸ (ε chosen so truncation ≪ this; null run with δE=0) | F5 unit divergence; F3 time-level mismatch; missing GC terms | — |
| GCV-04 | GC single-particle orbits | Analytic: uniform E×B drift; ∇B drift; curvature drift in a circular-field-line configuration; mirror bounce period in a magnetic bottle; μ and ε invariance | Prescribed fields through the production accessors; Δt refinement ×2 ×4 ×8 | drift velocity error ≤ 10⁻¹² (uniform cases); bounce period converges at observed order ≥ 1.8; |Δε/ε| at fixed Δt reported and converging at order ≥ 1.8 | time-level accessor errors (F3), gradient-interpolation errors (F11) | GCV-03 |
| GCV-05 | Field-aligned Langmuir oscillation | Discrete dispersion of implicit midpoint: ω_num = (2/Δt)·atan(ω_peΔt/2) (θ=½) | Uniform plasma, k∥B perturbation; ω_peΔt ∈ {0.1, 1, 10, 100}; GC electrons, immobile ions | frequency within 1% of ω_num; growth rate ≤ 0 within statistical error; current code expected unstable for ω_peΔt > 2 | F1 | GCV-03 |
| GCV-06 | Whistler / k∥B transverse dispersion | Linear dispersion of the reduced GC cold dielectric (with/without polarization) and the cold Stix tensor for ω ≪ Ω_e | Single-mode initialization; k d_e ∈ {0.1, 0.3}; ω_pe/Ω_e ∈ {10, 100}; Δt scan up to Ω_eΔt = 100 | frequency within 2% of the reduced-model root; no growth; spurious ω_pe²/Ω_e mode absent when polarization ON | F1, F6 | GCV-05 |
| GCV-07 | Lower-hybrid oscillation (k⊥B electrostatic) and injection moments | Analytic ω_LH for full-orbit cold ions + GC electrons with polarization; drifting-Maxwellian moment identities | Perpendicular perturbation; S_e ∈ {10, 10³} | ω within 2% of analytic; injected density, flow and pressure moments within 3σ of declared values | missing polarization; sampler/v_E inconsistency | GCV-06 |
| GCV-08 | Thermal-noise and unresolved-mode behaviour | Fluctuation–dissipation / energy budget | Thermal uniform plasma, Δx/λ_De ∈ {1, 10, 100}, long run | no secular heating beyond the declared energy-error budget of GCV-10; noise spectrum reported | aliasing; θ-damping mis-accounted | GCV-10 |
| GCV-09 | Ion-acoustic wave with electron Landau damping along B | Kinetic dispersion (plasma dispersion function Z) with GC electrons, full-orbit ions | T_e/T_i ∈ {1, 5, 10}; k v_te Δt scan ∈ {0.1, 0.5, 1, 3} | frequency and damping within max(5%, 3σ) of the kinetic root for k v_te Δt ≤ declared limit; the limit itself is a reported outcome | electron-transit accuracy loss | GCV-05 |
| GCV-10 | Total energy budget | Invariant: W of §5.4 | Periodic box, uniform and ∇B-equilibrium cases; θ = ½; semi-implicit and (Phase 4) nonlinear options | semi-implicit: |ΔW/W| per unit time converges at order ≥ 1.8 in Δt; nonlinear: |ΔW/W| ≤ nonlinear tolerance × 10 | F2, F7, F11; non-adjoint operators | GCV-02, GCV-04 |
| GCV-11 | Linear-solver convergence control | True residual | Every step: ‖b−Ax‖/‖b‖, iterations; scan cΔt/Δx, ω_peΔt, Ω_eΔt | residual ≤ declared tol every step, otherwise ERROR; iteration counts reported (no pass threshold, used for preconditioner decisions) | silent non-convergence (F9) | — |
| GCV-12 | Diamagnetic slab equilibrium | Analytic pressure balance: J⊥ = b×∇p⊥/B; B²/2μ0 + p⊥ = const | 1-D slab of GC electrons + full-orbit ions; compare with a full-orbit-electron ECSIM run at Ω_eΔt ≲ 0.2 (independent numerical reference) | J⊥ and B profile within 2% of analytic; full-orbit and GC runs agree within combined statistical error | F2 | GCV-01, GCV-10 |
| GCV-13 | Unit-system and c_sim consistency | Physics invariance | Same case in SI and NORM; NORM with c_sim ∈ {c/100, c/30, c/10} | SI vs NORM: identical to round-off-scaled tolerance on dimensionless observables; c_sim trend reported and declared limit derived | F5, F10 | GCV-03 |
| GCV-14 | Gauss's law control | Discrete Gauss residual | Long runs with/without correction; standalone Dirichlet/Neumann BCs | residual bounded at declared level with correction; correction does not change energy beyond GCV-10 budget | F8 | GCV-10 |
| GCV-15 | Validity-monitor behaviour | Constructed fields with known ε_ρ, null point | Prescribed B with a null; markers approaching | monitor flags exactly the predicted cells; zero-B handled by declared action; no silent freeze | F12 | GCV-04 |
| GCV-16 | Cross-model low-frequency benchmark | Independent numerical reference: full-orbit-electron ECSIM at resolved Ω_e | Alfvén and ion-cyclotron wave, Δx ≫ ρ_e | frequencies and damping agree within combined statistical error | ordering violations | GCV-06, GCV-12 |

Coverage mapping:
- Kernel/formula correctness: GCV-01, 02, 04.
- Production wiring: GCV-03, 11, 13.
- Convergence: GCV-04, 09, 10.
- Conservation: GCV-02, 10, 14.
- Model physics: GCV-05–09, 12, 16.

Observation-operator correctness and observational agreement are out of scope here. They belong to the application roadmaps and come only after these gates.

---

## 9. Decisions required, with evidence and recommendations

**Ownership.** The decisions below belong to the user (physics and scope) or are settled by a named measurement. A recommendation is not a decision. Nothing here is applied until it is frozen in writing before the first run that depends on it.

**Evidence.**
- The supporting literature research and calculations are in `proposal_checks/DECISION_SUPPORT_RESEARCH.md`, script `proposal_checks/decision_scales.py`. Every reference there is marked verified (full text / abstract) or unverified. Every number is **illustrative**: literature point values, nominal values, or values assumed for illustration. None is validation data.
- Code facts were checked in this checkout.

### D1. Block GC species with ECSIM until Phase 1 (Phase-0 run-time guard) — **approved by the user 2026-11-27; implemented (§13.7)**
- **Situation.** After work package 2 the GC magnetization current, the SI units and the GC energy/moment diagnostics in the non-AVX `ProcessCell` are corrected. The coupling is still not self-consistent:
  - GC electrons are not in the mass matrix (F1). The lagged E×B current is linearly unstable at every Δt, and ω_peΔt < 2 still applies along B (§4.3).
  - The movers read inconsistent field time levels (F3).
  - The dispatcher uses the legacy mover (F4).
  - The parallel equation lacks the curvature coupling (F17).
- **Options.**
  - (a) Abort at initialization if any GC species is active with `_PIC_FIELD_SOLVER_MODE_` = ECSIM, unless an explicit research override (named, logged in the manifest) is set.
  - (b) Warning only.
  - (c) No guard.
- **Recommendation: (a).** No application in this repository uses GC + ECSIM except `test/srcConstFieldBC` (static inspection of `input/**` and the `src*/` callers of `PIC::GYROKINETIC::Mover` / `GuidingCenter`; all other GC users run with prescribed or coupled fields). The guard therefore costs nothing in production and prevents unphysical runs. The override keeps the GCV development tests possible.

### D2. Unit convention of record and the speed of light
- **Facts.**
  - SI mode uses the true c. NORM mode is a reduced-c system with c_sim = u_SI (`units/pic_units_normalization.h`).
  - Invariant under reduced c: Ω_s, ρ_s, d_s, v_A, v_t, β, m_i/m_e.
  - Changed by f = c/c_sim: ω_pe,sim = ω_pe/f, λ_D,sim = λ_D·f, S_e,sim = S_e/f². Equivalently, ε0,eff = ε0 f² (research §3.1, checked numerically against a replica of the header).
- **Consequences at c_sim = u_SI** (research §3.3, nominal inputs):

  | Case | v_te/c_sim | ω_pe,sim/Ω_e | λ_D,sim vs Δx | other |
  |---|---|---|---|---|
  | Moon solar wind | 3.6 | 0.19 (physical value 143) | 8.6 km > Δx = 5 km | — |
  | Moon plasma sheet | 94 | — | — | v_A/c_sim = 2.0 |
  | Enceladus | 23 | — | — | v_A/c_sim = 7.7; even at c/10, ω_pe,sim/Ω_e = 0.83 and v_Ae/c_sim = 1.2 |

  - These values put the model outside every ordering the GC derivation assumes. At c_sim = u_SI they also make the electron polarization response, which the proposal adds, physically meaningless.
  - The reduced-light-speed sizing check uses a tenfold margin over the relevant speeds, including v_te, v_Ae and the grid-scale whistler phase speed. Its source was non-peer-reviewed guidance. GCV-13 tests the effect on AMPS observables.
- **SI-mode status.** No ECSIM test ran in SI mode before 2026-11-27. The non-AVX `ProcessCell` used raw SI q and m with Gaussian fields (F5, now fixed). Whether the rest of the SI path is consistent (E/B storage conversion in `UpdateE`/`UpdateB`/RHS, mover field units, weights) is tested by GCV-03a (§13).
- **Options.**
  - (a) SI mode as the convention of record, true c.
  - (b) NORM with u_SI = c, i.e. true c, keeping NORM's O(1) numbers.
  - (c) NORM with an independent named parameter c_sim (code change: `LightSpeed` and the E/charge normalization decoupled from u_SI).
  - (d) NORM as now (c_sim = u_SI).
- **Recommendation.**
  - (a) or (b) for all three targets. The implicit solver removes the light-wave CFL, which is the only reason to reduce c. The cost is solver conditioning, ∝ (θcΔt/Δx)²: at the nominal Δt, cΔt/Δx = 206, 32 and 505. That cost has to be met by preconditioning (D9), not by reducing c.
  - Reject (d) for GC-electron runs.
  - Allow (c) only as a declared GCV-13 sensitivity variant (c/3, c/10) with c_sim recorded in the manifest. A marker speed or E⊥/B ≥ c_sim is an ERROR.
  - Choose between (a) and (b) after GCV-03a and GCV-13:
    - (a) if SI passes;
    - (b) also requires resolving F15: `charge_conv` = 1/e versus `si2no_q` whenever non-default `PIC::Units::Factors` are used.

### D3. GC validity criteria and thresholds
- **Published practice** (research §1.1; all verified unless noted):

  | Criterion | Threshold | Source | Action on violation |
  |---|---|---|---|
  | ρ/Δx and E/B | 0.4 or 1 and 1 | Bacchini et al. 2020, ApJS 251, 10 | GC ↔ full orbit, both directions |
  | ε = ρ/L | 10⁻² | Sorathia et al. 2021, CHIMP | switch to full orbit |
  | general criterion √λ_max·ρ⊥/B (gradient, curvature, shear, J∥) | 7.3% | Pfefferlé et al. 2015, PPCF 57, 054017 | switch |
  | R_L/L_B | warn above 0.1; delete if B = 0 or E⊥ ≥ B | Mignone et al. 2023, PLUTO | warn / delete |
  | r_L/L_B | 10⁻² | Øyre et al. 2025, preprint | stop the particle; results "depended strongly" on the tolerance |
  | — | Γ = 0.1, adaptive Δt | Ricketson & Chacón 2020 | — |
  | κ = √(R_c,min/ρ_max) | > 3 adiabatic (Delcourt et al. 2017); > 2.5 fully magnetized (Muñoz & Büchner 2018) | Büchner & Zelenyi 1989 | — |

  No published numeric threshold was found for E∥, v_E/(Ω_eL_E), ω/Ω_e, k⊥ρ_e, B*∥/B, B_min or ν_en/Ω_e.
- **Recommendation** (to be frozen by you):

  | Quantity (per marker, from the mover's own fields) | Threshold | Basis |
  |---|---|---|
  | Pfefferlé ε_g | ≤ 0.1, plus a pre-declared sensitivity run at 10⁻² | published |
  | ρ_e/Δx | ≤ 0.4 | Bacchini |
  | κ_e at curvature minima | ≥ 3 | Delcourt |
  | E⊥/(c_sim B) | < 1, hard ERROR | Bacchini, PLUTO |
  | ε_E, ε_E∥, ε_τ = 1 − B*∥/B | ≤ 0.1 | **no published value; a choice by analogy** |

  Also:
  - No separate B_min. Near a null the invalid radius r* = √(mv/(qB′ε*)) already follows from ε*, so a fixed B_min would be redundant or inconsistent.
  - B = 0 or a non-finite field is a typed terminal event.

### D4. Action on violation
- **Options:**
  - flag only;
  - delete with accounting;
  - hand off to full-orbit (asymptotic-preserving) electrons;
  - ERROR above a declared violating fraction.
- **Recommendation.**
  - Until Phase 5: flag (cells, steps and marker fractions in the manifest), plus ERROR above a declared fraction. Delete with charge/energy accounting only for B = 0 or non-finite fields.
  - Results inside flagged regions are NOT VALID.
  - Deletion removes charge and current exactly where the physics of interest is (Øyre et al. found strong sensitivity to it), so it is not a general remedy.
- **Where the thresholds fail** (research §2, illustrative):
  - **Magnetotail thin current sheets at lunar distance.** κ_e = 0.25–3.4, using L ≈ 1000 km and |B_n| ≲ 1 nT from ARTEMIS. GC is invalid at typical sheet centres, and electrons carry the current in most thin sheets. **A GC ↔ full-orbit hand-off (Phase 5) is a prerequisite for any science claim there.**
  - **Lunar crustal-anomaly boundaries.** ε_ρ = 0.13–0.36 for 1–2 km layers, and v_E/v_te ≈ 2 (large-flow ordering).
  - **Lunar dayside photoelectron sheath.** ρ_e/λ_D = 1.4–2000, and the sheath is sub-grid. GC does not apply.
  - **Valid regions:** anomaly cores, ε ≤ 0.017, and the Enceladus field geometry, ε_ρ ≲ 3×10⁻⁵.

### D5. Grid resolution relative to electron scales
- **Finding** (research §1.2).
  - At the nominal Δx of Table 1 the grid supports cold whistlers at ω/Ω_e = 0.69–0.80 at all three targets.
  - At the Moon the grid also supports k⊥ρ_e = 1.0–1.7.
  - Both lie outside first-order GC. With θ = ½ they are neither damped nor correct.
  - Bringing grid whistlers to ω/Ω_e ≤ 0.1 needs Δx ≥ 9.4 d_e: 22 km, 91 km and 6 km respectively.
- **Options:**
  - (a) coarsen Δx accordingly;
  - (b) a declared, energy-accounted spatial filter of the GC current;
  - (c) accept and flag (D3).
- **Recommendation.** Decide this in campaign design, before any run:
  - (a) for Enceladus, where Δx = 6 km still resolves ion scales (d_i = 115 km);
  - for the Moon, (a) conflicts with the ρ_i and wake scales. Test (b) and (c) against the full-orbit reference (GCV-16) before choosing.

### D6. GC equation form, B*∥ and ∂b/∂t
- **Finding F17.**
  - The Northrop parallel equation used by `gyro_mover.cpp` omits m v∥ κ·v_E, and so does this proposal's v̄∥ update in §6.2 and §6.7.
  - It does not conserve energy even before discretization: 3.8% median and 20% maximum error at ε ≈ 0.1, independent of Δt.
  - The Littlejohn/Cary–Brizard form, with B*∥ and E* = E − (μ/q)∇|B| − (m v∥/q)∂b/∂t, conserves energy and phase space.
  - Replacing B*∥ → |B| in both denominators conserves energy but makes the moments wrong at O(ε).
  - Adding only the missing term restores energy but not Liouville.
- **Recommendation.**
  - Use the Littlejohn/Cary–Brizard form in production, and monitor ε_τ = 1 − B*∥/B. B*∥ ≤ 0 is a typed invalid event.
  - Keep ∂b/∂t, time-centred from b^n and b^{n+1}, which the Faraday update provides. Dropping it needs ω/(k∥v_te) ≪ 1, which fails at Enceladus: v_A/v_te ≈ 0.34.
  - The added terms are linear in E^{n+θ}, so they enter A_p of §6.2. The time-centring needed for an exact discrete energy identity has **not** been derived yet; this is a Phase-1 derivation item.
  - §6.9's claim "GC parallel exchange is exact" holds only after this change.

### D7. Magnetization deposit and ∇|B| interpolation
- **Implemented now:** option E, the corner Galerkin dipole deposit (§6.4).
  - Correct current: exact for linear M.
  - Cell-local.
  - The energy exchange is consistent with the field only to O(h) per marker, not exactly. *Corrected 2026-11-28; it previously said O(h²).* Option D/a is exact (replica identities ≤ 1.8e-16, `roadmap_checks/adjoint_magnetization_check.py`). That strengthens the case for D/a in Phase 2.
- **Phase-2 options for exact consistency between the deposit and the mirror force / ∇B drift.** Both are of the variational form μ|B_h(X)| with one kernel W for "B to particle" and "M to grid":
  - (D/a) M deposited at cell centres with the same trilinear centre weights used to interpolate B, plus the exact gradient of the trilinear interpolant for ∇|B|. Cheapest. ∇|B| is discontinuous at faces, so the GCV-04 bounce accuracy has to be checked.
  - (b) A quadratic S₂ pair for B and M, as in Morozov et al. 2026, arXiv:2610.01429.
    - The B/M kernel is independent of the J/E kernel. So (b) does **not** enlarge the 27-neighbour mass matrix (this corrects the earlier statement in §6.5).
    - It widens only the M deposit and its ghost exchange (2 layers).
    - The AMR coarse/fine treatment is to be designed.
  - (c) A nodal ∇|B|: not variational, no energy identity. Reject.
  - (d) The trajectory discrete gradient of arXiv:2610.01429: exact energy at nonlinear tolerance, but it requires the Phase-4 nonlinear iteration.
- **Recommendation.**
  - Keep E until Phase 2.
  - In Phase 2 implement (b) if the AMR ghost width allows, otherwise (D/a).
  - Choose between them on GCV-04 orbit accuracy and GCV-10 energy error.
  - Keep (d) for Phase 4.
  - No published comparison of (a) against (b) was found.

### D8. Electron polarization (F6)
- **Facts.** S_e = ω_pe²/Ω_e² = 2×10⁴, 1.2×10³ and 68 at the three targets (true c). Without the polarization current the model has a spurious mode at ω_pe²/Ω_e and wrong lower-hybrid physics (§4.3).
- **Recommendation.**
  - Required. It must be in the mass matrix (A_p), with the polarization charge in Gauss's law.
  - Not optional at true c.
  - At reduced c it would also be changed by S_e,sim = S_e/f² (D2).

### D9. Linear solver
- **Facts.** GMRES is unpreconditioned. Its achieved residual is not available to AMPS (F9). At true c the curl-curl term dominates: (θcΔt/Δx)² ~ 10⁴–6×10⁴ at the nominal Δt.
- **Recommendation.**
  - A true-residual check after every solve (ERROR above tolerance) as part of Phase 0.
  - A block-Jacobi right-preconditioner in AMPS's matvec wrapper as part of Phase 3.
  - Measure iteration counts at true c before choosing anything stronger (curl-curl multigrid).

### D10. AVX `ProcessCell`
- **Facts.**
  - The user states that the non-AVX variant is used in practice.
  - The AVX variant still has the −1/3 magnetization closure (F2).
  - In NORM mode the AVX variant uses `charge_conv`/`mass_conv` instead of the mover's `si2no_q/m`. These coincide only for the default normalization.
- **Options:**
  - (a) port the corrections;
  - (b) compile-time error if GC species are enabled together with AVX, plus a documented NORM-factor restriction;
  - (c) leave as is.
- **Recommendation.**
  - (b) now. It is cheap and prevents silent misuse.
  - (a) only if AVX builds are needed for production, and then with the same GCV-01/GCV-03a gates.

### D11. Scope of physics that GC cannot provide (capability gaps; need authoritative inputs)
- **Lunar surface**: photoelectron/secondary sheath, surface charging, including −180 to −450 V in the plasma sheet (Halekas et al. 2011).
- **Enceladus.**
  - Electron–neutral collisions. ν_enΔt = 0.3–1.35 at INMS densities, and the mean free path is 0.8–37 km, comparable to Δx. **A collision operator in (v∥, μ) is required.**
  - Dust charging: n_e/n_i < 0.01 in the plume, so the electron budget is dust-controlled.
- **Recommendation.** Treat each as a separate capability with its own data package and tests. Do not start plume or surface electron science before it exists.

### D12. Electron sub-cycling
- Sub-cycling breaks the single linearization of §6.2, so its energy-conserving form needs its own derivation.
- **Recommendation:** defer until Phases 1–3 pass.

### D13. Test registration — **approved by the user 2026-11-27 (nightly registration of GCV-01 and GCV-03a, §13.7)**
- **Current state.**
  - GCV-01 and GCV-03a are provisional applications under `test/`.
  - The kernel cases were added to `CORE-PIC-DEPOSITION-001`. These are stand-alone `src/test` registry identities, not srcMoon U/I IDs.
- **Decision for you.** Whether to add GCV-01 and GCV-03a to `MakefileTest/Table` (nightly) and to the `src/test` registry with permanent identities. They should not be added to the srcMoon registry unless the capability enters `srcMoon` (§10).

### Settled since work package 1
- **Which `ProcessCell` is used in practice:** the non-AVX variant (user statement, 2026-11-27).
- **Which applications use the legacy GC mover with ECSIM:** none in this repository (static inspection). The legacy mover remains in use by prescribed-field applications (`srcEarth`, `srcGeospace`, `srcMars-ions`, `srcMercury-ions`, `srcEuropa_paper1`, `srcMoverTest`). Changing the dispatcher (F4) must keep those applications' behaviour.
- **Bibliographic details:** the new references were verified in `DECISION_SUPPORT_RESEARCH.md` §6–7. The remaining unverified items are listed there.

---

## 10. Roadmap and test-registry implications
- The self-consistent GC-PIC plasma is a new capability. It is outside the frozen srcMoon registry (U01–U26, I01–I46), where plasma enters only as prescribed or measured forcing (D06 → I25/I26/I35/I40). No existing ID is repurposed. If the capability is brought into `srcMoon`, the GCV cards should be added to `srcMoon/test/TEST_GAP_PROPOSALS.md` and receive permanent IDs only when the roadmap and registry are updated consistently.
- The two roadmap copies differ:
  - `srcMoon/development_and_validation.md`, SHA-256 `712e1152bf50af6d9ee1dad8f8a585809ca8b92cf42ac6fc7a009f6c0253ee17`
  - `/data/vtenishe/moon_validation_data/development_and_validation.md`, SHA-256 `d10eca1c539f9cf82940236d9e1aa36af665d43e82ba475925950d582fbf49c4`

  They were not reconciled. Neither governs the `src/pic` design decisions in this document, and no srcMoon test decision is made here.

---

## 11. Completion report for this work package
- **Files inspected:**
  - `src/pic/pic_field_solver_ecsim.cpp` (init, `ProcessCell` both variants, magnetization helper, `TimeStep`, `UpdateB`, `UpdateE`, RHS legacy, accessors, gradient)
  - `src/pic/ecsim/get_stencil.cpp`, `src/pic/ecsim/update_rhs.cpp` (headers)
  - `src/pic/gyro/gyro_mover.{h,cpp}`, `src/pic/gyro/drift_velocity.{h,cpp}`
  - `src/pic/pic_gyrokinetic.cpp`, `src/pic/pic_mover_guiding_center.cpp`
  - `src/pic/pic_mover_boris.cpp` (`Lapenta2017`), `src/pic/pic_mover.cpp` (`SetBlock_E/B`), `src/pic/pic_time_step.cpp` (ECSIM track), `src/pic/pic_pbuffer.cpp`
  - `src/pic/pic.h` (GC accessors), `src/pic/picGlobal.dfn`, `src/pic/units/pic_units_normalization.h`
  - `srcInterface/LinearSystemCornerNode.h`, `share/Library/src/linear_solver_wrapper.f90`
  - `test/srcConstFieldBC/{mover.cpp,main_lib.cpp}`, `test/srcCoreUnitTests/physics_t4.cpp`
  - AGENTS.md (both), and the srcMoon roadmap (searched for plasma/field-solver content)
- **Files changed:** none in production. New files: this document and `src/pic/gyro/proposal_checks/` (four scripts, outputs, `SHA256SUMS`, `env.txt`).
- **Build/configuration:** none built. Scripts use Python 3.8.10 and NumPy 1.24.4.
- **Commands:** `/usr/bin/python3 -I <script>.py > <script>.out.txt` in `src/pic/gyro/proposal_checks/`.
- **Tests:**
  - Production-path tests designed: 16 (GCV-01…16). Run: 0. Status: all NOT RUN (SKIPPED / NOT VERIFIED).
  - Independent analysis checks run: 4, results in Appendix A. These are evidence about algorithms and models, not PASS results of production code.
- **Data:** none required; no external data used.
- **Unresolved issues:** §3.5 F1–F14 and §9.

---

## 12. References
Each entry carries a verification status: verified (bibliographic data confirmed by search in this session), partially verified (title confirmed; some data from memory), or standard (not re-verified in this session).

- G. Lapenta, "Exactly energy conserving semi-implicit particle in cell formulation," J. Comput. Phys. 334, 349–366 (2017). *Cited in the code; standard.*
- Y. Chen, G. Tóth, "Gauss's law satisfying energy-conserving semi-implicit particle-in-cell method," J. Comput. Phys. 386, 632–652 (2019), doi:10.1016/j.jcp.2019.02.032. *Verified.*
- Y. Shou, V. Tenishev, Y. Chen, G. Tóth, N. Ganushkina, "Magnetohydrodynamic with Adaptively Embedded Particle-in-Cell model: MHD-AEPIC," J. Comput. Phys. 446, 110656 (2021). *Verified.*
- Y. Lin, X. Wang, Z. Lin, L. Chen, "A gyrokinetic electron and fully kinetic ion plasma simulation model," Plasma Phys. Control. Fusion 47, 657 (2005). *Partially verified (author list differs between sources).*
- L. F. Ricketson, L. Chacón, "An energy-conserving and asymptotic-preserving charged-particle orbit implicit time integrator for arbitrary electromagnetic fields," J. Comput. Phys. 418, 109639 (2020). *Verified.*
- G. Chen, L. Chacón, "An implicit, conservative and asymptotic-preserving electrostatic particle-in-cell algorithm for arbitrarily magnetized plasmas in uniform magnetic fields," J. Comput. Phys. 487, 112160 (2023). *Verified.*
- G. Chen, L. Chacón, "A multi-dimensional, energy- and charge-conserving, nonlinearly implicit, electromagnetic Vlasov–Darwin particle-in-cell algorithm," Comput. Phys. Commun. (2015), doi:10.1016/j.cpc.2015.08.008. *Partially verified (volume/pages not confirmed).*
- A. J. Brizard, C. Tronci, "Variational formulations of guiding-center Vlasov-Maxwell theory," Phys. Plasmas 23, 062107 (2016). *Verified.*
- H. X. Vu, J. U. Brackbill, "Accurate numerical solution of charged particle motion in a magnetic field," J. Comput. Phys. (1995), doi:10.1006/jcph.1995.1037. *Partially verified.*
- "A geometric Particle-In-Cell discretization of the drift-kinetic and fully kinetic Vlasov-Maxwell equations," arXiv:2504.02047 (2025) (Meng et al.). *Title verified; authorship inferred.*
- "Electromagnetic drift-kinetic particle-in-cell model with energy and charge conservation for studying finite-β plasmas," arXiv:2610.01429 (2026). *Title/abstract verified; full text not read.*
- "Implicit discretization schemes for full-kinetic ion and drift-kinetic electron simulations," arXiv:2607.09046 (2026). *Title verified; full text not read.*
- "A quasi-neutral electromagnetic hybrid model with drift-kinetic electrons and fully kinetic ions," arXiv:2605.23573; "Geometric numerical discretization of a quasineutral hybrid model of drift-kinetic electrons and fully kinetic ions," arXiv:2606.21423. *Titles verified; full text not read.*
- R. G. Littlejohn, "Variational principles of guiding centre motion," J. Plasma Phys. 29, 111 (1983); J. R. Cary, A. J. Brizard, "Hamiltonian theory of guiding-center motion," Rev. Mod. Phys. 81, 693 (2009); T. G. Northrop, *The Adiabatic Motion of Charged Particles* (1963). *Standard.*
- C. K. Birdsall, A. B. Langdon, *Plasma Physics via Computer Simulation* (1991); B. I. Cohen, A. B. Langdon, A. Friedman, J. Comput. Phys. 46, 15 (1982); J. U. Brackbill, D. W. Forslund, J. Comput. Phys. 46, 271 (1982); T. H. Stix, *Waves in Plasmas* (1992). *Standard.*

---

## Appendix A — Reproducible checks
Location: `src/pic/gyro/proposal_checks/`. Hashes are in `SHA256SUMS` and the environment in `env.txt`. Run each with `/usr/bin/python3 -I <name>.py`.

**A.1 `check_magnetization_lattice.py`.** Deterministic GC lattice, uniform B, n = n0(1 + aX), electrons, ρ = 0.3h, 32 gyrophases.

| Closure | J_y / (μ dn/dx) |
|---|---|
| full-orbit CIC deposit (oracle) | +1.0000 |
| A: source closure (M = +μb, per-cell partial values) | **−0.3331** |
| B: A with sign fixed | +0.3331 |
| C: assembled nodal M = −μb, centred difference | +1.0000 |
| D: centre M = −μb + ECSIM 2×2 face-averaged curl | +1.0000 |
| E: per-particle dipole deposit Σ_p (m_p × ∇S_c(X_p))/V, m_p = −μwb (implemented 2026-11-27) | +1.0000 (max deviation 3.7×10⁻¹³) |

Rows A and B replicate the old source algorithm (`:1879–1925`, `:2266–2286`). Row E is an independent re-implementation of the new `PIC::DepositionKernels::DepositMagnetizationCurrent`. Neither is the compiled code; GCV-01 tests the production path.

**A.2 `vonneumann_gc_coupling.py`.** Spectral radii in §4.3. Idealized single-mode model of the production update sequence.

**A.3** The same script gives the continuous-model eigenfrequencies with and without electron polarization against cold full-orbit electrons (§4.3 table).

**A.4 `check_gc_response_limit.py`.** max|(qΔt/2m)α − A_GC| / max|A_GC|, with α built exactly as in `ProcessCell`:

| Ω·Δt | 1 | 3 | 10 | 30 | 100 | 1000 |
|---|---|---|---|---|---|---|
| relative remainder | 0.77 | 0.23 | 9.0×10⁻³ | 3.4×10⁻⁴ | 9.3×10⁻⁶ | 9.3×10⁻⁹ |

The remainder decays as (Ω·Δt)⁻³.

**A.5 `plasma_scales.py`.** Tables 1 and 2. Inputs are illustrative nominal values.

---

## 13. Work package 2 (2026-11-27): correction of the non-AVX `ECSIM::ProcessCell` — completion report

**Request.** The user stated that the non-AVX `ProcessCell` is the variant used in practice, and asked for:
- the incorrect parts to be fixed;
- the ECSIM field solver to stay functional;
- all current ECSIM tests to pass without changing their gates.

That request authorized this production change, which work package 1 had not made.

### 13.1 Production changes

All changes are in `src/pic/pic_field_solver_ecsim.cpp` (non-AVX `ProcessCell` only) and `src/pic/pic_deposition_kernels.h`.

| Finding | Change | Affects |
|---|---|---|
| F5 | SI mode: q·`charge_conv` [statC] and m·`mass_conv` [g] instead of raw SI q, m with Gaussian B/c and cm³. This makes α identical to the Lapenta2017 rotation (q_cgs B_G/(m_cgs c) = q_SI B_T/m_SI) and puts J and M in Gaussian units. The `switch` became a compile-time `#if` with `#error` for unknown modes | SI builds only; the NORM branch is token-identical |
| F2 | GC magnetization current: V J_c += c Σ_p m_p×∇S_c(X_p), m_p = −μ_p w_p b_p, μ in Gaussian units (×1e3 from J/T in SI). Computed by new kernels `TrilinearWeightGradients` and `DepositMagnetizationCurrent`. The old closure is retained only for the AVX variant and is marked as defective | GC species (`_PIC_GYROKINETIC_MODEL_MODE_` ON) |
| F7 | GC energy diagnostic ½mv∥² + μ\|B\|; CFL speed = \|V\| | GC species |
| F16 (new) | GC corner second moments add w μ\|B\|(δ_ij − b_ib_j), the gyrotropic p⊥ | GC species, `_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_` |
| — | `defaut:` → `default:` in the B-interpolation switch | none (unreachable for valid modes) |

Not changed:
- F1, the GC mass matrix. It needs a consistent GC mover; §6.2 and D6.
- F3, F4, F6, F8–F14, F15, F17.
- The AVX variant (D10).

### 13.2 New findings in this work package

| ID | Severity | Location | Finding | Evidence | Status |
|---|---|---|---|---|---|
| F15 | Medium | `UpdateJMassMatrix` `qom`, GPU path, net charge / divE correction | `charge_conv` = 1/e is used in NORM mode, whereas `ProcessCell` and the movers use `si2no_q`. The two are equal only for the default normalization | code reading | open |
| F16 | Medium | non-AVX `ProcessCell` moments | GC second moments lacked p⊥ | GCV-01: pristine 0, fixed PASS | fixed |
| F17 | High | `gyro_mover.cpp`; §6.2/§6.7 | Northrop v∥ equation lacks m v∥ κ·v_E; energy not conserved | `decision_scales.py` Part D | open (D6) |
| F18 | High (SI) | `ecsim/get_stencil.cpp` (`add_corner_E_coeff`, e.g. `:1385`; curl-B coefficients `:1579–1648`) with `ecsim/update_rhs.cpp` `SampleRhsScalar` | The NEW-path RHS omits `E_conv` on the E^n terms and `B_conv` on the curl-B^n terms; only the mass-matrix term carries `E_conv` (`:789`). `UpdateRhs_Legacy` applies both. NORM is unaffected (factors = 1). SI with the default RHS is unstable | GCV-03a; LEGACY-RHS control run; cell-size scan | open, fix proposed (D2) |
| F19 | Low | `UpdateJMassMatrix` MPI-multithread variant (`ParticleEnergyTable +=` inside the 8-corner loop) | Reported `TotalParticleEnergy` = 8 × the true value | GCV-03a energy diagnostics | **superseded by F24** (§18): the same defect is in every deposit path, not only this one. Fixed in Phase 1c with the user's approval (2026-11-29) |
| F20 | Info | `pic_field_solver_ecsim.cpp:190–196` | SI c = 1/√(ε0μ0) from truncated constants; differs from the exact c by 4.4×10⁻¹⁰ | GCV-01/03a oracles | open |

### 13.3 Verification

| Test | Production path | Oracle | Pristine | Corrected | Artifacts |
|---|---|---|---|---|---|
| 24 nightly `pic-field-solver` tests (NORM, full orbit) | unchanged targets and gates | the tests' own references | 24/24 PASS | 24/24 PASS. 22 tests byte-identical outputs; 2 neutral tracker tests identical `.dat`, with `.pt` nondeterministic run to run (shown pristine vs pristine) | `test_output/ecsim_regression/` |
| GCV-01 (provisional): GC magnetization current and moments via `UpdateJMassMatrix` | yes, NORM + SI, with and without moments, np 1/4 | c μ b×∇n (CIC projection); μ\|B\|(I − bb)n | FAIL. NORM ratio −8/27 = −(1/3)(1−1/K²), K = 3; SI −9.9×10⁻¹⁵; moments 0 | **PASS**: rel. err. ≤ 1.04×10⁻¹⁴; null ≤ 2.2×10⁻¹⁶; corner exchange exact | `test_output/gc_pic/GCV-01/20261128T020339Z/` |
| GCV-03a (provisional): uniform cold magnetized two-species oscillation, full ECSIM step + Lapenta2017 | yes, NORM + SI, np 1/4 | exact implicit-midpoint map (50-digit) | NORM PASS (3.3×10⁻¹³); SI FAIL | NORM PASS, bit-identical to pristine; **SI FAIL with default NEW RHS (F18)**; **SI PASS with LEGACY RHS** (E 1.7×10⁻¹³, energy 1.1×10⁻¹³), pristine LEGACY SI FAIL (E error 1.0) | `test_output/gc_pic/GCV-03a/20261128T020125Z/` |
| `CORE-PIC-DEPOSITION-001` (+6 cases) | stand-alone kernels | finite differences, adjoint identity, lattice, typed rejection | — | 10/10 PASS (also reverse and shuffled order) | `test_output/core-deposition-gc-20261127T194445*` |
| `CORE-HARNESS-001` | registry | pinned counts | — | 13/13 PASS | `test_output/core-harness-gc-20261127T194445/` |
| `check_magnetization_lattice.py` (replica) | no | full-orbit CIC deposit | A: −0.3331 | E: +1.0000 (dev. 3.7×10⁻¹³) | `proposal_checks/` |

Status semantics are per AGENTS.md. GCV-01 and GCV-03a are provisional, unregistered labels. GCV-03a SI with the NEW RHS is a FAIL of the SI capability, not of the `ProcessCell` correction: the LEGACY control isolates the latter.

### 13.4 Capability status after work package 2
- **ECSIM, NORM, full-orbit species: VERIFIED as unchanged.** The regression is identical to the baseline.
- **ECSIM, SI mode:** `ProcessCell` units VERIFIED (GCV-03a with LEGACY RHS). The default NEW RHS is FAIL (F18), so SI mode is **EXPERIMENTAL** until F18 is fixed and GCV-03a passes with it.
- **GC magnetization current and moments in the non-AVX `ProcessCell`:** VERIFIED as deposits (GCV-01).
- **GC + ECSIM as a self-consistent plasma model:** **EXPERIMENTAL / NOT VERIFIED.** F1, F3, F4, F6 and F17 remain open, and D1 recommends a run-time guard.

### 13.5 Files changed or added
- **Production:**
  - `src/pic/pic_field_solver_ecsim.cpp`
  - `src/pic/pic_deposition_kernels.h`
- **Documentation:**
  - `src/pic/README.md` (section)
  - `src/pic/ecsim/README.md` (new)
  - `src/pic/gyro/README.md` (new)
  - this document (§3.5 status, F15–F20, §6.2/§6.4/§6.5 corrections, §9 rewritten, §13)
- **Tests:**
  - `src/test/tests/pic/deposition/{test_magnetization_current.cpp (new), run_test.py, README.md}`
  - `src/test/{manifest.json, source_traceability.json, component_inventory.json, TEST_CATALOG.md}`
  - `src/test/tests/harness/self/{run_test.py, README.md}` (case pin 1220 → 1226)
  - `test/srcGCMagnetizationCurrent/` (new)
  - `test/srcECSIMUniformOscillation/` (new)
  - `input/test/gc-magnetization-{norm,si,norm-moments,si-moments}.input` (new)
  - `input/test/ecsim-uniform-oscillation-{norm,si}.input` (new)
- **Analysis:**
  - `proposal_checks/check_magnetization_lattice.py` (row E)
  - `proposal_checks/decision_scales.py` (new), `DECISION_SUPPORT_RESEARCH.md` (new)
  - `SHA256SUMS`
- **Not committed.** The pre-existing `Makefile` modification is not part of this work.

### 13.6 Data and roadmap
- No external data was used.
- No srcMoon U/I test ID was created or changed.
- The two srcMoon roadmap copies still differ; the hashes in §10 are unchanged and no reconciliation was made.

---

## 14. Architecture after completion: is the GC model part of ECSIM or an independent field solver?

### 14.1 Short answer
The GC electron model is a **particle (species) model, not a field solver**. One plasma has one electromagnetic field, so electrons and ions must be coupled through the same field equations.
- **Recommended end state:** GC electrons are an **implicit species inside the ECSIM Maxwell solver**, next to the full-orbit ECSIM ions. The self-consistent GC-electron/full-orbit-ion model therefore **depends on ECSIM by design**: on its θ-scheme, its staggering and its mass-matrix format.
- **What stays independent:** the GC *physics* module (equations of motion, magnetization and polarization kernels, validity monitor). It is written against a narrow field-access interface. The same module also serves as a test-particle mover in prescribed or coupled fields, as the legacy applications already use it, and it could serve a different field model later.
- **Not recommended now:** a "completely independent" field solver built around GC electrons, such as a quasi-neutral or Darwin model. §14.3 gives the reasons and §14.6 the conditions under which this should be reconsidered.

### 14.2 Why the coupled (ECSIM) architecture
1. **Implicitness requires the particle response inside the field solve.** The stability and accuracy results of §4.3 (Langmuir and whistler spectral radius 1 at any Δt) hold only when the GC current enters the solve through its linear response: J = Ĵ + M E^{n+θ}.
   - The GC response tensor A_p is the large-Ω·Δt limit of ECSIM's own α. Verified: remainder O((ΩΔt)⁻³), Appendix A.4.
   - A_p therefore uses the existing corner mass-matrix storage, the 27-neighbour pattern and its MPI exchange unchanged.
   - A separate solver would have to reproduce all of this.
2. **The ions need ECSIM anyway.** Full-orbit ions are already ECSIM species, so a separate electron field solver would not remove ECSIM. It would replace it for this configuration and duplicate all of the following:
   - the time staggering;
   - the AMR stencils (`get_stencil.cpp`) and boundary rows (`boundary_row.h`);
   - the halo exchange;
   - the Faraday update and the diagnostics.
3. **One discrete energy theorem.** ECSIM's energy identity extends to GC species when the response is built consistently. That requires A_p, the F17-corrected parallel equation and the adjoint magnetization/∇|B| pair (§6.4–6.5, D6–D7). Ions, electrons and fields then share one conserved functional (§5.4), which is the strongest verification oracle available (GCV-10).
4. **Physics the targets need.** Full Maxwell keeps all of the following:
   - Gauss's law: charge separation wherever it is resolved, and the ambipolar E∥ at wake and anomaly boundaries;
   - electromagnetic waves, including the whistler/Hall branch;
   - vacuum.

   Vacuum matters for the Moon. The near-wake behind the Moon is a strongly rarefied, near-vacuum region. Quasi-neutral (hybrid) field models obtain E from a generalized Ohm's law, E = −u_e×B − ∇p_e/(en) + …, which is singular as n → 0. They need a density floor or a separate vacuum treatment there. This follows from the structure of the equation; no specific code is implied. Maxwell (ECSIM) handles vacuum without such a device.
5. **Existing infrastructure and evidence.** The coupled design keeps:
   - the 24 nightly ECSIM tests (now a permanent regression gate, §13);
   - GCV-01, GCV-03a and the deposition kernel tests;
   - the MHD-AEPIC coupling path that already uses ECSIM.

### 14.3 The independent-solver alternatives (and why not now)

| Alternative | What it is | Advantages | Disadvantages for AMPS / Moon / Enceladus |
|---|---|---|---|
| Quasi-neutral hybrid with drift-kinetic (DK) electrons (e.g. arXiv:2605.23573, 2606.21423) | E from quasi-neutrality and a generalized Ohm's law; no displacement current, no light waves, no ω_pe, no λ_D | Removes the stiff electron-plasma and light-wave branches by construction; natural for ion-scale physics in dense plasma (Enceladus torus/plume) | A new elliptic field solver is needed. The parallel-Ohm's-law cancellation problem needs special time integration (reported in arXiv:2607.09046). It is singular in vacuum (lunar wake) and loses space-charge physics. Energy conservation needs a separate geometric derivation |
| Darwin (magneto-inductive) with GC electrons (cf. Chen & Chacón 2015, full-orbit) | Maxwell without the transverse displacement current | No light waves; keeps charge separation; handles vacuum | New field solver (elliptic split of E). The fully implicit (JFNK) versions are substantially more expensive to implement. None exists in AMPS |
| Fully nonlinear implicit (JFNK) Maxwell | Same physics as ECSIM, nonlinear iteration to convergence | Exact energy and charge conservation | The cost of a full rewrite; Phase 4 of this proposal is the incremental route to the same properties inside ECSIM |

None of these is needed to meet the stated requirements. Each would duplicate infrastructure that ECSIM already provides and that is now verified.

### 14.4 Recommended module structure (end state)

| Layer | Content | Depends on | Location |
|---|---|---|---|
| L0 Field core (ECSIM) | Maxwell θ-scheme; matrix/RHS (`get_stencil.cpp`, `update_rhs.cpp`); GMRES + preconditioner + residual check; BC rows; GL/divE correction; field storage and time levels | — | `src/pic/pic_field_solver_ecsim.cpp`, `src/pic/ecsim/` |
| L1 Field-access interface (new) | Typed, time-level-explicit read access: E^{n+θ}, B^n, B^{n+1}, b, and ∇\|B\| from the kernel that is adjoint to the M deposit (D7). Replaces raw offsets in movers (fixes F3) | L0 storage contract | `src/pic/ecsim/` (small header) |
| L2 Implicit-species interface (new) | Per species type: deposit(Ĵ, M block, magnetization, moments) and push(E^{n+θ}). Implementations: full-orbit Lapenta (existing α), GC-implicit (A_p, J_M, J_pol), later AP full-orbit electrons (Ricketson & Chacón 2020) for GC-invalid regions. `ProcessCell` becomes a thin dispatcher over dependency-light kernels such as `DepositMagnetizationCurrent` | L1 + documented ECSIM discretization contract (θ, staggering, mass-matrix layout, Gaussian units) | `src/pic/ecsim/` (dispatcher), `src/pic/gyro/` (GC kernels) |
| L3 GC physics module | Reduced state (X, v∥, μ); Littlejohn/Cary–Brizard RHS (D6, F17); drifts; magnetization/polarization kernels; validity monitor (D3–D4); typed status codes | none (pure functions; units passed in) | `src/pic/gyro/` |
| L4 Applications | Moon, Enceladus drivers; species tables; injection; surfaces | L0–L3 | `srcMoon/`, `srcEnceladus/` |

Rules for the dependency structure:
- L3 must not include ECSIM headers.
- L2 may depend on the ECSIM discretization **contract**, not on its internals.
- The legacy prescribed-field GC mover is re-implemented on top of L3, so that there is one set of GC equations in the code. This is subject to its own regression tests, because those applications (`srcEarth`, `srcGeospace`, `srcMars-ions`, `srcMercury-ions`, `srcEuropa_paper1`, `srcMoverTest`) must keep their behaviour or document the change.
- One unit-conversion function for q, m and μ, used by the movers, `ProcessCell` (both variants), the GPU path and the divE correction, which closes F15.

### 14.5 Detailed recommendations, in order
1. **Phase 0 (done or in progress):**
   - non-AVX `ProcessCell` corrections (F2, F5, F7, F16);
   - SI RHS units (F18);
   - the run-time guard (D1);
   - GCV-01, GCV-03a and the kernel tests registered.

   Keep the 24 nightly ECSIM tests plus GCV-01/03a as the permanent gate for every later phase.
2. **Introduce L1 before any new physics.** Time-level-explicit field access removes F3 and makes the GC push testable against prescribed fields (GCV-04).
3. **Replace the GC equations (L3) with the Littlejohn/Cary–Brizard form**, B*∥ retained and ∂b/∂t time-centred from b^n and b^{n+1} (D6, F17). First test at ODE level against forms A–D of `decision_scales.py` Part D, then in the production mover (GCV-04).
4. **Phase 1: GC implicit response (L2).**
   - A_p in the mass matrix, including the F17 curvature-coupling term, which is linear in E^{n+θ}.
   - Ĵ built from the reduced state.
   - The GC push with E^{n+θ}, B^n.
   - Derive the time-centring that gives an exact discrete parallel energy identity before coding.

   Gates: GCV-03 (finite-difference mover response vs M, including GC), GCV-05 (Langmuir at ω_peΔt up to 100), GCV-06 (whistler). Lift the D1 guard only after these pass.
5. **Phase 2: magnetization/∇|B| pair (D7).** S₂ centre pair if the AMR ghost width allows, otherwise option D/a. Gates: GCV-01, GCV-02, GCV-10 (energy), GCV-12 (diamagnetic equilibrium).
6. **Phase 3: polarization (D8), Gauss-law correction (F8), preconditioner and residual check (D9, F9).** Measure GMRES iteration counts at true c and the nominal Δt; (θcΔt/Δx)² ≈ 10⁴–6×10⁴ (§9 D9).
7. **Unit convention (D2).**
   - True c: SI mode (now possible: F5 and F18 fixed, GCV-03a SI PASS pending its final-source run), or NORM with u_SI = c.
   - Make c_sim a named parameter only if a reduced-c sensitivity study (GCV-13) is wanted.
8. **Phase 5 fallback (D4).** An AP full-orbit electron species as a second L2 implementation. A hand-off criterion from D3 is needed before any science claim in thin current sheets or at anomaly boundaries.
9. **Capability items with their own data/tests (D11):**
   - the electron–neutral collision operator in (v∥, μ) for Enceladus;
   - dust charging;
   - the lunar surface sheath/charging boundary model.
10. **Reconsider an independent quasi-neutral or Darwin solver only if** one of the following holds:
    - (a) the measured cost of the preconditioned Maxwell solve at true c is prohibitive at the target resolution (GCV-11 iteration counts and wall time per step);
    - (b) a target regime is shown to need no space-charge or vacuum physics and to be dominated by the stiffness that such a model removes.

    The L2/L3 separation keeps that option open without duplicating the GC physics.

### 14.6 What "dependent on ECSIM" means operationally
- A run uses `_PIC_FIELD_SOLVER_MODE_` = ECSIM, ions with the Lapenta2017 mover, and electrons flagged as GC species with the GC-implicit species implementation.
- The GC module can still be built and tested without ECSIM (L3 unit tests; prescribed-field movers).
- Changes to ECSIM's discretization contract (θ, staggering, mass-matrix layout, unit system) require re-running the GC gates (GCV-01/03/05/06/10) in addition to the ECSIM regression.

---

## 15. Phase 1 (implicit GC electrons in ECSIM): completion report, 2026-11-28

**Scope.**
- The work is specified in `PHASE1_DESIGN.md`. The user approved it with "proceed with Phase 1 after tests pass" and "use multiple agents".
- It was implemented by two agents with disjoint file ownership:
  - IMPL-A, the deposit: `pic_field_solver_ecsim.cpp`, `pic.h`;
  - IMPL-B, the push and dispatch: `gyro_mover.{h,cpp}`, `pic_mover.cpp`, `pic_gyrokinetic.cpp`, `test/srcConstFieldBC/mover.cpp`.
- The shared kernel `gc_implicit_response.h` is owned by the lead.
- Not committed.

### 15.1 What was implemented
- **L3 kernel** `PIC::GYROKINETIC::Implicit::ComputeImplicitResponse`:
  - Littlejohn/Cary–Brizard first-order GC response, linearized at v∥^n;
  - B*, E* = E − (μ/q)∇|B|, polarization drift (switch `PolarizationEnabled`, default ON);
  - affine form v̄∥ = p̂ + a·E, V̄ = V̂ + A E (`PHASE1_DESIGN.md` §2);
  - this closes F17.
- **L1 field access:** `ECSIM::GetGCMagneticFieldAndGradient` and `GetGCElectricField`, with explicit B-buffer and E-time-level offsets. This closes F3 for the GC path.
- **Deposit (non-AVX `ProcessCell`):**

  ```
  Ĵ += chargeQ·length_conv·V̂·W_c
  M_cd += chargeQ·(length_conv/E_conv)·A·W_cW_d/V
  ```

  - GC species are now in the implicit solve, which closes F1.
  - The AVX, GPU and device paths exit for GC species.
  - A compile-time `#error` fires if the v∥ slot is missing.
- **Push** `PIC::GYROKINETIC::Mover_ECSIM_Implicit`:
  - v∥ is updated at fixed X^{n+1/2};
  - transport uses rule **R1**, the explicit-midpoint geometry (§2.5 corrected 2026-11-28);
  - relocation follows the Lapenta2017 protocol.
- **Dispatch:** every non-GPU ECSIM mover loop routes GC species to the new push. This closes F4 for ECSIM runs; the legacy dispatcher is kept for prescribed-field applications.
- **D1 run-time guard:** kept, because Phase-2/3 items remain (§9 D1).

### 15.2 Corrections made during Phase 1 (each documented where it occurred)
- **Kernel status classification.** NaN scalars were labelled InvalidArgument, and an overflowing |B| was not reported as NonFiniteOutput. Found by K1, which failed 2/10 on the first run; fixed in the kernel; the criteria are unchanged.
- **Transport rule.** The first-draft §2.5 used the start-of-step b, which gives a spurious drift (ΩΔt/2) times the curvature drift. GCV-04 d2 failed its frozen criteria a priori. Replaced by R1 after a replica comparison of R1 and R2.
- **GCV-04 (c) fixture.** Under R1 the drift is evaluated at X*, so the start was placed to land X* on the frozen lattice corner (addendum A1). No threshold changed; the result under the original placement is reported as ungated.
- **Option-E energy-consistency claim.** Corrected from O(h²) to O(h) in §6.4, §9 D7 and `gyro/README.md`. The basis is the replica `roadmap_checks/adjoint_magnetization_check.py`.

### 15.3 Verification on the final source

Source hashes: `test_output/ecsim_regression/phase1R1_20261128/source_hashes.txt`. The push hash is `ec352dbc…` (`gyro_mover.cpp`).

| Gate | Result | Artifacts |
|---|---|---|
| 24 nightly ECSIM tests (NORM, full orbit) | **24/24 PASS.** 22 byte-identical to the 2026-11-27 baseline; the 2 neutral Periodic-BC tests differ only in run-to-run-nondeterministic tracker `.pt` files. Run on the pre-R1 integrated source; R1 is shown to be compiled out for these builds (preprocessed sources identical except one `__LINE__`) | `test_output/ecsim_regression/phase1_20261127/`, `phase1R1_20261128/pp_compare_lw.txt` |
| GCV-01 nightly target (magnetization, moments, guard G1/G2) | **PASS** | `phase1R1_20261128/gcv_nightly/` |
| GCV-03a nightly target (SI/NORM unit consistency; SI with the default RHS after the F18 fix) | **PASS** | same |
| CORE-PIC-DEPOSITION-001 / CORE-GYRO-IMPLICIT-RESPONSE-001 (K1) / CORE-ECSIM-BOUNDARIES-001 / CORE-PIC-FIELD-SOLVER-001 / CORE-ECSIM-OPERATORS-001 / CORE-HARNESS-001; traceability; catalog | **PASS**: 10/10, 10/10 (first run 8/10 FAIL, preserved), 4/4, 5/5, 5/5 (first attempt an infrastructure ERROR from the lead's concurrent launch, preserved), 13/13 | `test_output/phase1-*`, `core-gyro-implicit-20261128T040304Z` (8/10), `…040401Z` (10/10) |
| GCV-04 GC orbits (production push, prescribed fields) | **PASS, 13/13 in NORM and SI** under R1. d2 period/ε orders 2.00, ε bounded, flux drift ≤ 5e-4; (c) error (1/6)(h/R0)², order 2.00; np 1 = np 4 bitwise. First campaign (old transport): d2 **FAIL**, preserved | `test_output/gc_pic/GCV-04/20261128T045147Z/` (R1), `…042021Z/` (FAIL) |
| GCV-03 deposit/push consistency (v2, per-marker) | **PASS, 24/24**: ≤ 3.7e-14 for C1–C3, ≤ 5.7e-12 at C4 | `test_output/gc_pic/GCV-05/20261128T045556Z/` |
| GCV-05 uniform GC plasma vs exact implicit-midpoint oracle | **v2: 16 PASS / 0 FAIL / 8 ERROR.** 6 ERROR at ω_peΔt ≈ 100: not decidable, because with τ_v2 = 10κε (κ ≈ 2.5e3) the error budget exceeds the 1e-8 threshold. 2 ERROR at C2: GMRES stalled at 1.2–1.8e-14 above τ_v2. **v1: 17 PASS / 1 FAIL / 6 ERROR.** All PASS metrics ≤ 1.2e-11; the deposited response matches the oracle to ≤ 1e-14 | same; earlier campaign `…041628Z/` preserved |
| GCV-06 whistler k ∥ B0 | **Formal: SKIPPED / NOT QUALIFIED** (predecessor GCV-05 not PASS). Measured over 62 runs: acceptance 6 PASS / 34 FAIL / 2 ERROR; full-orbit control 2/2; supplementary 8/8; failing criteria F7 (GMRES) 31, F6 11, F5 2. Diagnosis: GMRES hits its 200-iteration cap at stiff parameters (no preconditioner, no restart), then round-off-seeded modes grow (~5%/step GC, ~12%/step full orbit). v∥ and E∥ remain second order; negative fitted frequencies are an artefact. Where solves converge, the GC response matches the exact discrete propagator (frequency ≤ 6.5e-12) and the spurious branch is absent with polarization ON. Two test-design errors were recorded (missing O(ε²) term in an F3 bound; τ too tight at ω_pe/Ω_e = 100). The campaign was interrupted by a session restart at 46/62 and resumed by the lead with the same binaries (`RESUMED.txt`) | `test_output/gc_pic/GCV-06/20261128T045234Z/` |

### 15.4 Status
- **Phase-1 implementation: complete.**
- **Phase-1 gates:** K1, GCV-01, GCV-03a, GCV-03 and GCV-04 PASS. GCV-05 and GCV-06 are **not** PASS.
- Every non-PASS traces to the precision and robustness of the unpreconditioned ECSIM GMRES at stiff parameters (F9, now with quantitative evidence), not to the GC model:
  - the floor is ~κ·ε;
  - the 200-iteration cap binds without restart;
  - the reported residual may not be the true residual (F22).
- Closing these needs the Phase-3 preconditioner, true-residual control and iteration budget (`PHASES_2_5_ROADMAP.md` §3). After that, GCV-05 and GCV-06 must be re-run under newly declared, frozen definitions.
- **Capability label:** GC + ECSIM is **EXPERIMENTAL**, and the D1 guard remains.

### 15.5 New findings
- **F21:** `pic_mover_boris.cpp:365`, `nIntersectionFace` is uninitialized in Lapenta2017. Pre-existing; not changed.
- **F22:** GMRES reported residual ≤ 1e-13 while the solution jumped by 1e4–1e6× (GCV-06 diagnostics).
- **IMPL-A limitations:**
  - E^n reconstruction at non-periodic boundary corners (D15);
  - the magnetization part uses ProcessCell's own B interpolation;
  - cost of 7 B stencils + 1 E stencil per GC marker, ×2 with R1.
- **IMPL-B items:**
  - partial-step injection of GC markers stops the run (D14);
  - X* in an unallocated or unused block stops the run;
  - the internal-sphere branch has not been exercised.

### 15.6 Open decisions for the user
- D2–D12 (§9).
- D14–D17 (`PHASES_2_5_ROADMAP.md`).
- Whether GCV-04/05/06 are registered as nightly tests.

### 15.7 Data
No external data was used. No srcMoon U/I ID was created or changed.

## 16. Phase 1b (ECSIM linear-solver robustness): completion report, 2026-11-28

**Scope.**
- The user chose option (a): the minimal solver work for GCV-05/06 is pulled into Phase 1, using multiple agents. The specification is `PHASE1B_SOLVER_DESIGN.md`, with the user decisions in its §5–7.
- Implementation by IMPL-S. File ownership:
  - `srcInterface/LinearSystemCornerNode.h`;
  - the solve call site and settings in `pic_field_solver_ecsim.cpp`;
  - the declarations in `pic.h`.
- Tests by separate agents: GCV-11 (new), and the GCV-05 v3 and GCV-06 v3 re-runs.
- `share/` (SWMF) is not modified.
- Not committed.

### 16.1 What was implemented (all opt-in; the defaults reproduce the previous behaviour bit for bit)
- **True residual (F22).** After every E-field solve, ρ = ‖b − Ax‖₂/‖b‖₂ is computed with one extra AMPS matvec and MPI-global norms. It is read-only and is stored in `ECSIM::LinearSolverReport` (last solve and run maxima, identical on every rank).
- **Residual policy** `Report` (default) / `Warn` / `Error`.
- **Restart by iterative refinement.** `MaxRestarts` defaults to 0. Each restart solves A δ = r with the unchanged SWMF GMRES call to the absolute target Tol‖b‖ (tol_inner = Tol‖b‖/‖r‖), then sets x ← x + δ.
- **Block-Jacobi right preconditioner.** Options `None` (default), `BlockJacobiMass` (per-corner 3×3 block I + 4πθΔt M_cc, inverted explicitly, owner-consistent under MPI) and `BlockJacobiFull` (diagnostic). Right preconditioning keeps Tol a bound on the true residual.
- **Settings** in `ECSIM::LinearSolverSettings`: driver-settable, no input-file keys. Non-default values are printed once on rank 0.
- Documentation: `src/pic/ecsim/README.md` §5.

### 16.2 Verification on the final source (`scratchpad/phase1b_source_hashes.txt`, 11 files; the main tree matches)

| Gate | Result | Artifacts |
|---|---|---|
| 24 nightly ECSIM tests, defaults | **24/24 PASS; 22 byte-identical** to the 2026-11-27 baseline. The 2 neutral Periodic-BC tests differ only in the nondeterministic tracker `.pt` files, as pristine vs pristine | `test_output/ecsim_regression/phase1b_20261128/` (`output_comparison.tsv`) |
| GCV-01 / GCV-03a nightly targets | **PASS / PASS** | `phase1b_20261128/gcv_nightly/summary.tsv` |
| Registry: CORE-PIC-DEPOSITION-001, CORE-GYRO-IMPLICIT-RESPONSE-001 (K1), CORE-ECSIM-BOUNDARIES-001, CORE-PIC-FIELD-SOLVER-001, CORE-ECSIM-OPERATORS-001, CORE-HARNESS-001 | **all PASS** | `test_output/phase1b-CORE-*` |
| GCV-04 GC orbits (re-run on the Phase-1b source) | **PASS, 13/13 in NORM and SI.** All 56 trajectory files are byte-identical to the R1 campaign `…045147Z`. The ungated original-start (c) diagnostic fails as before | `test_output/gc_pic/GCV-04/20261128T194141Z_p1b/` |
| GCV-11 solver control (new, provisional; `test/srcECSIMSolverControl`) | **v2: PASS.** (i) the reported ρ equals an independent recomputation; (ii) classification, restart accounting and the Warn/Error policies are correct; (iii) the preconditioned and unpreconditioned solutions agree within the Tol/κ bound (12/12); (iv) defaults are bit-identical to the pre-Phase-1b code. Runs: 72 PASS and the 2 required SKIPPED controls (an explicit configuration without the API refuses to run). **v1: FAIL**, kept on record: (iv) failed at np 4 only (5 of 12), because the frozen ordered-stdout rule is sensitive to the nondeterministic interleaving of rank startup lines. The user approved the v2 rule (line multiset + exact rank-0 sequence, hashes and dumps exact) before the re-run. One aborted re-check (`…180550Z/ABORTED.txt`) was a test-infrastructure hang and is not a result | `test_output/gc_pic/GCV-11/20261128T094305Z/` (v1), `…181309Z/` (v2) |
| GCV-05 v3 / GCV-03 (BlockJacobiMass + restarts; thresholds unchanged) | **Phase-1 gate PASS, 168/168 included items** (scope: user decision 2026-11-28, C1–C3 in full plus C4 G1, G2, A3, A6). C4 A1, A2, A4 and A5 (24 items) are **ERROR, not decidable at double precision**, and excluded as decided. Runs: v3 18 PASS / 6 ERROR, v2 16 PASS / 8 ERROR, v1 17 PASS / 1 FAIL / 6 ERROR. GCV-03 24/24 PASS. Outputs of the unchanged-definition runs are byte-identical to the reference campaign | `test_output/gc_pic/GCV-05/20261128T094211Z/summary.json` → `phase1_gate` |
| GCV-06 v3 whistler (no preconditioner, 3 restarts × 1000 iterations, ResidualPolicy Error; gate rule README §14.13) | **Gate FAIL, formal FAIL** (GCV-05 gate PASS, so the predecessor rule is met). 30 gate members: 26 PASS, 4 FAIL, all on F5 (x–y uniformity). 16 runs stopped by non-convergence: ERROR, "not decidable without a Phase-3 preconditioner", excluded and NOT VERIFIED. Minimum coverage met: all 20 \|Ω_e\|Δt ≤ 1 acceptance runs and both FO r10 controls are in the gate. Counts: acceptance 24 PASS / 4 FAIL / 14 ERROR; FO control 2 PASS / 2 ERROR; supplementary 16 PASS. Gate metrics at production amplitude: F1 ≤ 5.6e-11; F3 ≤ 1.24e-8, every value below its a-priori bound; F4 ≤ 3.0e-10; B1 2.3–3.2e-3; S2 ≤ 5.2e-10; F6 exact; NORM vs SI ≤ 1.2e-13; np 1 vs np 4 ≤ 2.9e-14. Every gated true ρ ≤ τ (max ρ/τ = 0.99999) | `test_output/gc_pic/GCV-06/20261128T094702Z/` |
| GCV-06 v3b (BlockJacobiMass, NORM subset, not gated) | Reported FAIL: 6 PASS, 1 FAIL (pol-OFF E-only, F5), 8 non-convergence stops, including r10 k0.1 w10 and r10 k0.3 w10, which converge without the preconditioner. BlockJacobiMass is the worse option on this fixture, as the pre-run model predicted: the quiet-start mass symbol nearly vanishes at the x/y Nyquist modes | `test_output/gc_pic/GCV-06/20261128T095627Z/` |

### 16.3 Diagnosis of the four GCV-06 F5 FAILs (lead, from the preserved outputs; no new runs)

The first failing invariant is F5 (max over steps of the x–y non-uniformity relative to the mode amplitude, ≤ 1e-6). Every solve converged in these runs, and every other criterion passed.

- **r10 k0.1 w10, NORM and SI (ε = 5e-6): E non-uniformity 1.56e-6 and 1.46e-6.**
  - **Absolute level.** The absolute non-uniform level max|E − ⟨E⟩_plane| is 3.1e-17 in code units at the end of the run. The k-mode rms per corner is 2.9e-11.
  - **Growth law.** The level grows as nᵖ with p = 0.63 (fit over n > N/4). That is sub-linear, random-walk-like accumulation, not an instability. The same exponent, 0.62–0.70, appears in every inspected passing run.
  - **Solver contribution: a scale comparison, not a bound** (wording corrected 2026-11-29 after the external review, §18). The Hermitian part of A is ≥ I, so the solution error of one solve is ≤ ‖r‖ = ρ‖b‖. The median ρ‖b‖ is 6.1e-21. The sum of all per-step residual norms is 3.7e-18 (the reviewer recomputed 3.65e-18 over 603 steps), about 12 % of the observed final non-uniformity 3.1e-17.
    - The comparison assumes that each per-step solve error reaches the final state with gain ≤ 1. That is not proven. The errors pass through the coupled field–particle update, and the residual 2-norm and the per-quantity plane-deviation norm of F5 are not compatible norms.
    - It therefore does not bound the solver's share of the floor, and it does not show that the floor is set by the particle and field arithmetic.
    - A bound needs the per-step solve errors propagated through the coupled update in a compatible norm. This is item H5 of `GCV06_V4_PLAN.md`, through the exact full-grid propagator of its §6.
    - Which operation dominates the floor remains open.
  - **Why it fails at this amplitude.** The absolute floor does not scale down with ε. In the r100 k0.3 w1 pair, the 50× larger linearity amplitude gives a floor only 11× larger (1.3e-16 against 1.16e-17). Lowering ε from 2e-5 to 5e-6 for |Ω_e|Δt ≥ 10 (needed so that the O(ε²) term stays inside F3) therefore raises the relative F5 by about 4×. This is exactly the risk declared a priori in GCV-06 README §14.10. At ε = 5e-6 the 1e-6 criterion sits at the round-off floor of this fixture.
- **pol-OFF E-only, NORM and SI (ε = 2e-5): ion-velocity non-uniformity 1.0e-5 and 9.5e-6.**
  - **The absolute floor is not unusual.** The absolute non-uniform ion velocity, 6.6e-17, is the same as in the passing pol-ON E-only run (4.7e-17).
  - **The normaliser is small.** The ion k-mode energy Σ|v_i|² is about 9e-20, against 1.5e-16 with polarization ON. The E-only start with polarization OFF puts 99.9 % of its energy into the spurious ≈ 99 Ω_e branch, so the ion k-mode velocity that F5 divides by is 30–100× smaller.
  - **Same result in v2.** v2 gave the same value (1.1e-5) with a different solver configuration.
  - **Production configuration passes.** The production configuration (polarization ON, the default) passes F5 in both the E-only and the eigenmode starts.
- **Classification.** Under the frozen criteria all four are **FAIL** (the criterion was evaluated and not met). This is a numerical-floor and normalisation property of the fixture, not a defect found in the GC kernel, deposit, push or solver. No threshold, amplitude or normaliser was changed after the results were seen. Any redefinition (amplitude choice, or the F5 normaliser for the pol-OFF case) would need a new definition declared before a run, and the user's approval.

### 16.4 Status after Phase 1b
- **Implementation:** complete. The solver features are opt-in, with defaults bit-identical (GCV-11 (iv) and the 22/24 byte-identical regression).
- **PASS:** K1, GCV-01, GCV-03a, GCV-03, GCV-04, GCV-11 (v2) and the GCV-05 Phase-1 gate.
- **GCV-06: FAIL** (4 F5 items, §16.3), with 16 runs not decidable without a Phase-3 preconditioner.
- **ERROR, excluded by user decision:**
  - GCV-05 C4 accuracy items (24): not decidable at double precision;
  - GCV-06 non-converged runs (16).
- **F22 is closed for ECSIM as a detection problem.** The true residual is now always computed and acted on by the policy; in the GCV-06 v3 single-call steps the GMRES estimate agreed with it to ≤ 1.05×.
- **F9 is partially closed.** Restart and residual control are done. A preconditioner that works at |Ω_e|Δt ≥ 10 is still needed: block-Jacobi on the mass block does not help on the quiet-start fixtures. That is Phase 3 (`PHASES_2_5_ROADMAP.md` §3c).
- **Capability label:** GC + ECSIM remains **EXPERIMENTAL**, and the D1 guard is kept.

### 16.5 Open decisions for the user
1. ~~**Accepting the GCV-06 FAIL.**~~ **Resolved 2026-11-28:** the user closed Phase 1 with the GCV-06 v3 FAIL on record. The F5 redesign was moved to Phase 3 (§17).
2. Whether GCV-04/05/06/11 are registered as nightly tests.
3. The items still pending the user's go-ahead: the baseline archive and scratch cleanup, the Phase 2 start, and page publication.

### 16.6 Data
No external data was used. No srcMoon U/I ID was created or changed.

## 17. Phase 1 closure and upstream merge, 2026-11-28

**User decision.** On 2026-11-28 the user wrote: "close Phase 1; make … putting off redesigning F5 until GCV-06 is re-run after the Phase-3 preconditioner … plan for the next phase".
- Phase 1, with 1b, is **closed**. The GCV-06 v3 FAIL (§16.3) stays on record.
- The F5 redesign and the GCV-06 re-run are **GCV-06 v4 in Phase 3**: `PHASES_2_5_ROADMAP.md` §3e (summary) and **`GCV06_V4_PLAN.md`** (full detail: floor hypotheses and diagnostics, a-priori floor model, calibration set, amplitude window, test specification), with the new user decision D18.
- **Why Phase 3:**
  - 16 GCV-06 runs need the Phase-3 preconditioner, which is now required, not conditional (§3c there);
  - Phase 2 changes the discrete operator, which sets the round-off floor;
  - a v4 must not be calibrated on the v3 acceptance results.
- GC + ECSIM remains **EXPERIMENTAL**. The D1 guard stays, and its removal criteria now list GCV-06 v4 under Phase 3 (roadmap §1.4).

### 17.1 Upstream merge
- `git fetch` brought in 4 upstream commits, to `e5a1d57`: the SEP fixes, the sep3d stage1 SPICE link fix, the Enceladus case runner and runtime mesh, and reproducible multi-rank runs.
- **Procedure.** The local branch had no commits of its own, so `master` was fast-forwarded. The staged Phase-1 changes were stashed and re-applied: no merge commit was created and nothing was committed.
- **Backups:** `scratchpad/premerge_backup/` (the staged and unstaged patches and a file archive) and stash `premerge-phase1b-20261128`.
- **Overlap:** 7 files.
  - Merged cleanly: `src/pic/pic.h` (upstream added the two `PIC::Parallel` runtime switches), `MakefileTest/Table`, `src/test/manifest.json` and `src/test/source_traceability.json`. Both JSON files are valid. The nightly `check`/`check-table` tools pass, as do 37 Table/config unit tests. There are no duplicate Table names.
  - Conflicts resolved in the harness pins (`src/test/tests/harness/self/run_test.py`, `README.md`): the upstream Enceladus cases and the GC deposition and K1 owners are independent. The combined pins are suites `[63, 3, 2]` and cases `[1238, 70, 50]` (core 1220 + 2 INP + 6 deposition + 10 K1). The Moon identity pin, the thresholds and the exact-set checks are unchanged.
  - `src/test/TEST_CATALOG.md` was regenerated with `generate_test_catalog.py`: 68 suites / 1358 cases; `--check` PASS.
- The other 152 staged files are byte-identical to the pre-merge staging.
- **Upstream PIC changes:** `PIC::Parallel::DynamicLoadRebalancingEnabled`, default true, and `DeterministicParticleExchangeOrder`, default false. Both keep the previous behaviour at their defaults.
- **srcSEP3D.** The upstream fix (stage1 links `spice_ephemeris.stage1.o`, never `-DSEP3D_WITH_SPICE`) is the option recommended in this session. No local change was needed.

### 17.2 Verification on the merged source (HEAD `e5a1d57` + the staged changes)

| Gate | Result | Artifacts |
|---|---|---|
| 24 nightly ECSIM tests | **24/24 PASS. 22 byte-identical** to the 2026-11-27 baseline. The 2 Periodic-BC tests differ only in particle-tracker `.pt` files (99/197 and 100/198), the same counts as in the Phase-1b and pristine-vs-pristine comparisons | `test_output/ecsim_regression/merged_20261128/` (`output_comparison.tsv`, `tracked_sources_sha256.txt`, `head_revision.txt`, `staged_changes.patch`) |
| GCV-01 / GCV-03a nightly targets | PASS / PASS | `merged_20261128/gcv_nightly/` |
| GCV-04 | PASS, 13/13 in NORM and SI. All 56 trajectory files are byte-identical to the R1 campaign `…045147Z` and to the Phase-1b re-run `…194141Z_p1b` | `test_output/gc_pic/GCV-04/20261128T201306Z_merged/` |
| Registry: harness (combined pins), deposition, K1, ECSIM boundaries, field solver, ECSIM operators (run alone) | all PASS | `test_output/merged-CORE-*-20261128T*Z/` |
| GCV-05 v3, GCV-06 v3, GCV-11 v2 | not re-run. The record of §16 stands: the upstream changes are default-preserving runtime switches outside the solver, and the regression and GCV-04 above are byte-identical | §16 |

### 17.3 Status
- **Phase 1: CLOSED** (user decision, 2026-11-28).
- **Next:** Phase 2 (roadmap §2). It starts only when the user says go; the baseline archive, the scratch cleanup and the page publication are also still pending the user's go-ahead.


## 18. Phase 1c: corrections from the external review of the Phase-1 code, 2026-11-29

**Input.** An external review of the staged Phase-1 code made five points. Its artifacts are in `test_output/gc_pic/phase1-review-20261129/`: a θ probe, linked GCV-03/05 runs, `review-summary.json`. Each point was checked against the source before any change.

**User decisions, 2026-11-29:**
1. Fix in a Phase 1c now, before the commit.
2. Approve the change of the printed energy lines of every ECSIM run.
3. Fix the shared movers in place.

### 18.1 Findings

| ID | Review item | Confirmed in the source | Origin | Action |
|---|---|---|---|---|
| **F23** | 1 (High): the GC deposit reads the wrong B at AMR interfaces | `ProcessCell` built a B pointer cache from the particle's block only, for iCell ± 1, and indexed it with the stencil's `LocalCellID`. The cell-centred stencil at a coarse/fine interface (`GetTriliniarInterpolationMutiBlockStencil`, `pic_interpolation_routines.cpp` ~:1783) names cells of other blocks, numbered inside those blocks, and its constant fallback can switch block. The result is a wrong cell, or a cache slot that was never filled. The GC accessors (`ECSIM_GC_InterpolateCenterB`) use the cell pointers, so the deposit and the push disagree at interfaces. This B also feeds the full-orbit α | pre-existing ECSIM code; also in the AVX variant | **fixed** (§18.2) |
| **F24** | 3 (High for diagnostics), part 1: the reported particle energy is 8× | `ParticleEnergyTable += CellData->ParticleEnergy` sat inside the 8-corner copy loop in the MPI-only/hybrid-lock, copy-manager, MPI-multithread and GPU paths. The ordered hybrid path repeated the 8× deliberately, for bit identity. F19 had recorded only the MPI-multithread case | pre-existing | **fixed**; F19 is superseded |
| **F7** (completed) | 3, part 2: polarization energy missing | §5.4 requires ½ m\|v_E\|² when polarization is modelled. Work package 2 implemented only ½ m v∥² + μ\|B\| | Phase 1 (incomplete) | **fixed** |
| **F25** | 2 (High): the push rebuilds Eⁿ | The push rebuilds Eⁿ = (E^{n+θ} − θE^{n+1})/(1 − θ) (`gyro_mover.cpp` ~:944), while the deposit reads Eⁿ directly. Round-off grows like ε/(1 − θ): in the reviewer's probe it is exact at θ = 0.5 and 0.99, 5.45e-8 at 1 − 1e-8, and 2.44e-4 at 1 − 1e-12. In non-periodic runs `setE_curr_BC` after `UpdateE` changes E^{n+1}, which shifts the rebuilt Eⁿ by θδ/(1 − θ) (= δ at θ = ½) | Phase 1 | **open: the first Phase-2 item** (2d/D15, GCV-19). The capture point is corrected to the deposit, not the start of `ECSIM::TimeStep` |
| **F25b** | 2: boundary callbacks after the solve | `setE_half_BC` runs after the solve and can change the E^{n+θ} that the push uses, relative to the solve's J_solve = Ĵ + M E^{n+θ} | pre-existing, all species | open, 2d/GCV-19 |
| **F26** | 4 (Medium): the sphere absorber misses chords and projects the end point | The end-point-only test, with a radial projection, is in the GC ECSIM mover, the registered-sphere helper, Boris, Markidis2010, Lapenta2017, the relativistic Boris and the guiding-centre movers. The GC mover also evaluates fields at a predictor X* that can lie inside the body | pre-existing in the shared movers; copied into Phase 1 | **fixed** (§18.2) |
| — | 5 (open diagnosis): GCV-06 "solver ≤ 12 %" | The statement in §16.3, the commit message, roadmap §3e and `GCV06_V4_PLAN.md` was a scale comparison: Σρ‖b‖ = 12 % of the floor. It assumed that each per-step error reaches the final state with gain ≤ 1 | our record | **corrected** in all places; H5 now requires the propagated bound (`GCV06_V4_PLAN.md` H5, D5) |
| **F27** | (lead, while checking item 1; confirmed by the GCV-01 AMR probe) | The ECSIM field operator has no refinement-jump handling. `cLinearSystemCornerNode::BuildMatrix` maps out-of-block stencil elements to `GetNeibFace(face,0,0)` with the index shifted by the block size, which assumes an equal-resolution neighbour. On the GCV-01 2:1 mesh `BuildMatrix` returns at np 1 and crashes with SIGSEGV at np 4. Corner nodes are shared within one level only, and the corner exchange never merges levels, so the corner current at hanging nodes is unconstrained | pre-existing | open; Phase-6 prerequisite (roadmap §6). ECSIM on AMR: SKIPPED / NOT VALIDATED |
| **F28** | (Phase-2 design, C-16; confirmed by the lead) | `ComputeNetCharge` adds `NetChargeStencil.Weight[i]*q` into the block-local `q_Center[NetChargeStencil.LocalCellID[i]]`. At an AMR interface `LocalCellID` belongs to another block, so this is the deposit-side form of F23 | pre-existing (div E correction, FLUID coupler) | open, with F27; not fixed in 1c, because a correct cross-block deposit needs a halo reduction |

### 18.2 Changes (production; all in the working copy, unstaged until Phase 1c is verified)

- **F23** (`pic_field_solver_ecsim.cpp`, both `ProcessCell` variants):
  - centre B is read through `MagneticFieldStencil.cell[i]` (+ `MagneticField.RelativeOffset` + `CurrentBOffset`); the centre-B pointer cache and the `CenterFieldNodes` table are removed;
  - the corner-B mode is unchanged: its stencil uses only the particle's own corners;
  - on uniform meshes the pointers address the same memory, with the same weights and summation order: bitwise neutral.
- **F24:** the cell energy is added once per processed cell in all five accumulation paths.
- **F7:** ½ m w\|v_E\|² with v_E = Eⁿ × b/\|B\|, from the response's Eⁿ and Bⁿ at X^{n+1/2}. It is added only with `PolarizationEnabled`. Units are those of the other energy terms: Gaussian mass times weight, `length_conv` velocity.
- **F26:**
  - New header-only kernel `src/pic/pic_sphere_contact.h`, `PIC::SphereContact::FirstContact`: the first entry of the straight step into the sphere. A step that starts inside counts only with an inside end point. Outward motion from the surface is not a contact. Invalid input stops the run.
  - `PIC::Mover::SphereContactPoint`.
  - `RegisteredInternalSphereInteraction(spec, ptr, xInit, xFinal, …)` (new `xInit` argument).
  - The `_TARGET_` branches of Markidis2010, Lapenta2017, the relativistic Boris and both guiding-centre movers. The relativistic GC mover now passes the contact point to its callback, not the start point.
  - In `gyro_mover.cpp`: `GCImplicitBodyContact` (step and predictor) and the explicit GC movers.
  - Axial-symmetry Boris and GC movers keep the end-point test, because their stored positions are rotated first.

### 18.3 Tests added (declared before their first runs)

| Test | What | Oracle | Pre-1c source | 1c source |
|---|---|---|---|---|
| `CORE-PIC-SPHERE-CONTACT-001` (new registry owner, 9 cases) | contact kernel | closed-form chords (long double): chords, grazing on both sides, entry vs projection, outward, start inside, zero length, misses, lunar scale, Invalid | endpoint-only mutant: 4/9 FAIL | 9/9 PASS |
| `T4-BOUNDARY-BORIS-CHORD-001` (`CORE-PIC-NATIVE-001`) | production Boris wiring: a one-step chord, and an inside end point with its entry point | closed-form entry (−√(R² − h²), h, 0) | **FAIL** (not absorbed) | PASS (native 96/96) |
| GCV-05 item **A7** (definition v3c, `test/srcGCUniformOscillation/README.md` §23) | production `TotalParticleEnergy` = the rebuilt ½ m v∥² + μ\|B\| (+ ½ m\|v_E\|²) + ½ m v_i², to 1e-10 | the run's own marker and field diagnostics; a-priori bound from the oracle | 20 FAIL (ratio 8.000000000001 with polarization OFF, 7.9999985–7.99999997 with it ON), 4 ERROR (C4 polarization ON: not decidable) | see §18.4 |
| GCV-01 AMR-interface case (`test/srcGCMagnetizationCurrent/README.md` §19) | F23: GC dipole current (R1), p⊥ moments (R2) and GC energy (R4) of 44 single markers at the faces of a 2:1 refined cube in an affine B field (direction spans 60°). Marker groups: coarse side multi-block stencil, fine side with coarse and blended stencils, and controls | exact b(x_p), \|B(x_p)\| and the CIC weights of the marker's cell. The observable J_c − W_cΣJ isolates the dipole term | **FAIL**: R1 0.197 (C_ms 0.197, F_cs 0.182, F_bl 0.031; 28 of 30 F23-sensitive markers fail, the controls stay at round-off); R2 0.299; energy ratio 8.124 = 8 (F24) × 1.0155 (wrong \|B\|) | **PASS** in amr-norm, amr-norm-moments and amr-si at np 1 and np 4: R1 ≤ 5.8e-16, R2 ≤ 6.5e-16, R4 ≤ 3e-16 against bounds of 2.6e-14 and a threshold of 1e-10 |
| GCV-04 case s (`test/srcGCOrbits/README.md` Addendum A2) | F26: GC ECSIM mover absorption through the registered-sphere branch. Cases sa (chord, both ends outside), sb (inside end point), sc (miss by 1e-10 h), sd (X* inside), sdp (predictor path enters but V_t(X*) misses: only the predictor test absorbs), se1/se2 (outward motion) | closed-form GC line and R1 points; analytic line–sphere entry, validated against bisection to ≤ 4e-16 h | **FAIL** 6 / PASS 3 per build. sa and sd are not absorbed (the marker crosses the body); sb is absorbed, but the callback point is the radial projection of the end point, 0.744 h from the entry | **PASS 9/9** in NORM and SI; contact error ≤ 2.8e-14 h against bounds of 2.3e-12–6.8e-12 h and a threshold of 1e-10 h |

Registry bookkeeping: harness pins `[64, 3, 2]` / `[1248, 70, 50]`; the `CORE-PIC-PHYSICS-001` alias goes from 36 to 37 cases; nightly and extended campaigns updated; `TEST_CATALOG.md` regenerated (69 suites / 1368 cases); traceability and configuration contracts updated.

### 18.4 Verification on the Phase-1c source

Each source was built in a private tree (`scratchpad/tools/make_tree.sh`): a clone of `e5a1d57` plus the working-copy changes, with the patch and the source hashes kept with each campaign. The pre-1c trees apply the same working copy, then reverse the Phase-1c production diff.

| Gate | Result | Artifacts |
|---|---|---|
| `CORE-PIC-SPHERE-CONTACT-001` (new) | **PASS 9/9**. The end-point-only mutant fails 4/9 (CHORD, GRAZING, ENTRY-NOT-PROJECTION, SCALE) | `test_output/p1c-CORE-PIC-SPHERE-CONTACT-001-20261129T091732Z/` |
| `CORE-PIC-NATIVE-001` (incl. `T4-BOUNDARY-BORIS-CHORD-001`) | **PASS 96/96** on the 1c source. On the pre-1c source `T4-BOUNDARY-BORIS-CHORD-001` **FAILs**: the particle is not absorbed, and Boris returns `_PARTICLE_MOTION_FINISHED_`. `T4-BOUNDARY-TANGENT-001` and `PHYS-MOVER-BORIS-001` PASS on both | `test_output/p1c-CORE-PIC-NATIVE-001-*`, `test_output/pre1c-CORE-PIC-NATIVE-001-boris-chord-*` |
| `CORE-HARNESS-001` (new pins) | **PASS 13/13** (`…091841Z`). The first run (`…091732Z`) was FAIL in HARNESS-SELECTION-001: the `CORE-PIC-PHYSICS-001` alias pin was still 36 after the Boris chord case was added to that alias. This was a registry bookkeeping omission, kept on record. The pin was corrected to 37 with a comment, and nothing else changed | `test_output/p1c-CORE-HARNESS-001-20261129T091841Z/`, `…091732Z/` |
| Deposition, K1, ECSIM boundaries, field solver, ECSIM operators | **all PASS** | `test_output/p1c-CORE-*-*` |
| Catalog, traceability | `--check` PASS (69 suites / 1368 cases); traceability PASS | `src/test/TEST_CATALOG.md` |
| 24 nightly ECSIM tests + GCV-03a/GCV-01 nightly targets (5 private trees) | **26/26 PASS.** 22 are byte-identical to the 2026-11-27 baseline. Periodic-BC and Periodic-BC-NonUniform differ only in particle-tracker `.pt` files (99/197 and 100/198; 0 non-tracker files), the same classification and counts as the Phase-1b and merged comparisons and as pristine against pristine. The printed energy lines changed (F24) but are not part of any nightly comparison. The `particle_energy` check of the lightwave tests reads the test's own `PIC_particle_case0.out` and passes, so the earlier F19 concern ("references may contain the printed value") does not apply there. The tree production sources match the final working copy hash for hash. A first stream attempt (`p1c_20261129/`) is marked invalid: its trees lacked the reference-data links | `test_output/ecsim_regression/p1c_20261129_run2/` (`output_comparison.tsv`, `tree_production_sources_sha256.txt`, `tree_changes_vs_HEAD.patch`, `head_revision.txt`) |
| **GCV-01** (regular cases and the AMR-interface case) | Regular norm, si and both moments builds at np 1 and np 4: **PASS**; outputs byte-identical to the pre-1c tree (112 files). AMR case: **PASS** on 1c, **FAIL** on pre-1c, as in §18.3. ECSIM on the AMR mesh: `Init` and `Init_IC` complete; `BuildMatrix` returns at np 1 but **crashes (SIGSEGV) at np 4**. The field solve on AMR is therefore SKIPPED / NOT VALIDATED (F27). Not covered: cube edges and corners, the full-orbit α (no full-orbit particles), AVX `ProcessCell` | `test_output/gc_pic/GCV-01/20261129T094623Z_amr/` (`final_result.json`, `amr/`, `regular/`, `bytecmp/`, `provenance/`) |
| **GCV-04** (base 13 groups and case s, NORM and SI, np 1 and np 4) | Base: **PASS 13/13** on the 1c source. The 56 trajectory/meta files per build are byte-identical between the 1c and pre-1c trees, and to the merged campaign `20261128T201306Z_merged`. Case s: **PASS 9/9** (1c) against **FAIL 6/9** (pre-1c), the pattern frozen in README A2.13 before the campaign; np-4 records are bitwise equal to np 1. Only the registered-sphere branch is exercised; the `_TARGET_` and device branches and the other movers are not covered by this case | `test_output/gc_pic/GCV-04/20261129T094753Z_sphere/` (`result.json`, `byte_identity.json`, `{fix,pre1c}/{norm,si}/`) |
| **GCV-05 v3c** (24 runs: NORM/SI × C1–C4 × polarization on/off, np 1, and np 4 for polarization ON) | v3 statuses as in Phase 1b: 18 PASS, 6 C4 ERROR; GCV-03 24/24 PASS; Phase-1 gate PASS in all 24. **A7: 20 PASS** (max 8.3e-14 against the threshold 1e-10; ratio within [1 − 8.3e-14, 1 + 8.1e-14]), **4 ERROR** (C4 polarization ON, not decidable: B_A7 = 1.4e-11 > 1e-11, as declared in README §23). **Byte identity:** in all 24 runs, `gcv05_gcv03.dat`, `gcv05_gcv03_v2.dat`, `gcv05_solver.dat` and columns 1–32 of `gcv05_diag.dat` are identical to the Phase-1b campaign `20261128T094211Z` (96/96). Only the production energy columns 33–34 changed | `test_output/gc_pic/GCV-05/20261129T092418Z_p1c/` (`byte_identity_vs_20261128T094211Z.txt`, `runs/*/result.json`, `result_a7.json`) |

### 18.5 Status after Phase 1c

- **Phase 1c: complete.**
  - Every new test fails on the pre-1c source and passes on the 1c source.
  - No pre-existing result changed except the production energy output: the 24-test byte comparison, GCV-04, GCV-05 trajectories and GCV-01.
  - Thresholds unchanged.
- **Open and recorded:**
  - F25/F25b: the first Phase-2 item (2d, D15, GCV-19).
  - F27: ECSIM on AMR is not supported; `BuildMatrix` crashes at np 4.
  - F28: `ComputeNetCharge`.
  - The axial-symmetry movers keep the end-point sphere test.
  - The `_TARGET_` sphere branches of the movers are covered by the kernel test and by code reading, not by a linked run.
- **Phase 2:** planned in `PHASE2_DESIGN.md`, with decisions D19–D27 accepted (2026-11-29). It starts on the user's go-ahead.
- **Capability label:** GC + ECSIM remains **EXPERIMENTAL**, and the D1 guard is kept.
