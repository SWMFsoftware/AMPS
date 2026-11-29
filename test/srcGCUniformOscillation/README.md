# GCV-05 / GCV-03 (provisional) — uniform cold plasma of implicit guiding-centre electrons and full-orbit protons through the production ECSIM step

**Status of this document:** test specification, written before the first execution of any AMPS
executable built from it.  The acceptance criteria of section 7 are frozen; they are those of
`src/pic/gyro/PHASE1_DESIGN.md` section 5 (rows GCV-05 and GCV-03) plus the stricter additions
marked "added" below.  The labels GCV-05 and GCV-03 are provisional (proposal
`src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` section 8); they are not registered in
`MakefileTest/Table`, in a `src/test` registry, or in the `srcMoon` U/I series.

This test extends the full-orbit analogue GCV-03a (`test/srcECSIMUniformOscillation/README.md`,
including its section 12 addendum) to guiding-centre (GC) electrons.  The GC build configuration
follows GCV-01 (`test/srcGCMagnetizationCurrent/`).

## 1. Purpose

**GCV-05.**  Show, with the unmodified production ECSIM time step and the Phase-1 implicit GC
coupling, that a spatially uniform (k = 0) cold plasma of GC electrons and full-orbit protons in a
uniform, oblique magnetic field B0 evolves exactly (to the solver tolerance) as the implicit-midpoint
map of the linear GC–cold-plasma system: field-aligned Langmuir oscillation (parallel electron inertia),
E×B drift, electron polarization drift, and the full-orbit ion response, in both
`_PIC_FIELD_SOLVER_INPUT_UNIT_` modes, for ω_pe·Δt ∈ {0.1, 1, 10, 100}, and that the discrete
quadratic energy invariant is conserved.

**GCV-03.**  In the same runs, show that the current the field solve assumed,
J_solve = Ĵ + M E^{n+θ} (deposited by `ProcessCell` before the step), equals the current implied by
the push that used the solved E^{n+θ}, J_push = Σ_s q_s n_s V̄_s (GC electrons: V̄ from the stored
transport velocity V' and v∥; ions: (v^n + v^{n+1})/2).  This is the deposit/push consistency identity
of PHASE1_DESIGN.md section 4 on which the energy theorem rests.

The test separates:

* **kernel/formula correctness and units** (the uniform-field GC response a, X_b/|B|, P in the
  deposit, in SI and NORM, against an independent oracle) — A1–A4, and the information metrics on
  Ĵ and K = Σ_d M_cd;
* **production wiring** (deposit ↔ solve ↔ push time levels, the B/E buffers used, the mover dispatch
  of GC species, block/rank/periodic exchange of J and M, particle relocation) — A1–A6, G1, G2,
  np 1 and np 4;
* **conservation** (discrete energy invariant) — A4.

It does **not** test: any term that vanishes in a uniform field (∇|B|, ∇×b, B*∥ ≠ |B|, mirror force,
∇B/curvature drift, ∂b/∂t, curl terms of the field solve beyond round-off, spatial structure of M,
the magnetization current beyond its null in a uniform lattice), convergence in Δx or Δt, AVX/GPU
paths, the Gauss law, thermal (kinetic) effects, or any observation.  See section 13.

## 2. Production capability, entry points, configuration

| item | value |
|---|---|
| capability | ECSIM implicit field solve with GC electrons in the mass matrix (Phase 1) + Lapenta2017 full-orbit protons, periodic box |
| time step | `PIC::TimeStep()` → `PIC::TimeStepInternal::ExecutionTrackFieldSolverECSIM` (`src/pic/pic_time_step.cpp`) |
| field solve | `ECSIM::TimeStep` (`src/pic/pic_field_solver_ecsim.cpp`): first call `UpdateJMassMatrix()` + `BuildMatrix()`; `UpdateRhs` (`src/pic/ecsim/update_rhs.cpp`, stencils `src/pic/ecsim/get_stencil.cpp`), GMRES (`srcInterface/LinearSystemCornerNode.h`, `share/Library/src/linear_solver_wrapper.f90`, `ModLinearSolver.f90`), `UpdateB`, `UpdateE` |
| GC deposit | non-AVX `ECSIM::ProcessCell`, GC branch of PHASE1_DESIGN.md §2.6, kernel `PIC::GYROKINETIC::Implicit::ComputeImplicitResponse` (`src/pic/gyro/gc_implicit_response.h`), L1 `ECSIM::GetGCMagneticFieldAndGradient`, `GetGCElectricField` |
| GC push | `PIC::GYROKINETIC::Mover_ECSIM_Implicit` (`src/pic/gyro/gyro_mover.{h,cpp}`) called for GC species by the ECSIM mover loops of `PIC::Mover::MoveParticles` (`src/pic/pic_mover.cpp`) — PHASE1_DESIGN.md §2.5, §3 |
| ion push | `PIC::Mover::Lapenta2017` (`src/pic/pic_mover_boris.cpp`) |
| GC flags | `PIC::GYROKINETIC::SetGuidingCenterSpecies` (`src/pic/pic_gyrokinetic.cpp`); option `PIC::GYROKINETIC::Implicit::PolarizationEnabled` (default ON); run-time guard `ECSIM::AllowExperimentalGuidingCenterCoupling` (D1) set by the driver |
| compile-time config | `input/test/gc-uniform-oscillation-{norm,si}.input`: the GCV-03a configuration (ECSIM, `_PIC_ECSIM_MODE_NEW_` default, `_PIC_STENCIL_NUMBER_` 81 default, centre-based B, `_AVX_INSTRUCTIONS_USAGE_MODE__OFF_` default, periodic BC, `BlockCells=4,4,4`, `GhostCells=1,1,1`, `MoverIntegratorMode=Lapenta2017`, `ForceRepeatableSimulationPath=on`, sampling off, emergency load rebalancing off, MPI-only compilation) plus the GC macros of GCV-01: `_PIC_GYROKINETIC_MODEL_MODE_`, `_USE_MAGNETIC_MOMENT_`, `_USE_PARTICLE_V_PARALLEL_NORM_` ON.  The two files differ only in `_PIC_FIELD_SOLVER_INPUT_UNIT_` and comments. |
| build | `./Config.pl -application=test/gc-uniform-oscillation-<mode> -spice-path=nospice; make -j8 amps` (`run_gcv05.sh build`) |
| run-time config | `gcv05_params_<mode>_<case>.txt` (read by the driver **and** the oracle); the polarization-off configuration is the same file with the one line `polarization on` replaced by `polarization off` (done and hashed by `run_gcv05.sh run`) |
| test-only settings | `PIC::CPLR::FLUID::EFieldTol`, `EFieldIter` set by the driver from the parameter file; production defaults (`src/pic/pic_fluid.cpp`) untouched |

The driver (`main.cpp`) initializes the state (mesh, B0, E = 0, flags, markers) and reads the
state; it contains no force law, response formula, deposition, field update or push, and it calls no
mover.  Its only production call besides initialization and `PIC::TimeStep()` is one
`Periodic::ExchangeParticles(); Parallel::UpdateGhostBlockData(); ECSIM::UpdateJMassMatrix();`
sequence before the first step (section 8), which is exactly what `PIC::TimeStep()` executes before
its first solve.

## 3. Reduction of the production step to an ODE map

### 3.1 Time levels (PHASE1_DESIGN.md §1)

Deposit at the end of step n−1 (`UpdateJMassMatrix`): GC at X^{n+1/2}, v∥^n, μ, B^n (`CurrentBOffset`),
E^n (`CurrentEOffset`).  Solve in step n: (I + (θcΔt)²∇×∇× + 4πθΔt M) δE = θcΔt∇×B^n −
(θcΔt)²∇×∇×E^n − 4πθΔt(Ĵ + M E^n), E^{n+θ} = E^n + δE (Gaussian, unknown E_conv·δE), θ = ½.
`UpdateB`, `UpdateE`: E^{n+1} = (E^{n+θ} − (1−θ)E^n)/θ.  GC push in step n at fixed X^{n+1/2}:
E^{n+θ} (`OffsetE_HalfTimeStep`), E^n = (E^{n+θ} − θE^{n+1})/(1−θ), B^n (`PrevBOffset`, the same
memory as the deposit's `CurrentBOffset`), then
v̄∥ = p̂ + a·E^{n+θ}, V̄ = V̂ + A E^{n+θ}, v∥^{n+1} = 2v̄∥ − v∥^n, V' = V̄ + (v∥^{n+1} − v̄∥) B*/B*∥,
X^{n+3/2} = X^{n+1/2} + Δt V'.  Ions: v̄ = α(v^n + βE^{n+θ}), v^{n+1} = 2v̄ − v^n, x += Δt v^{n+1}.

### 3.2 Uniform state

Quiet start: every cell holds the same regular sub-lattice of N_l³ markers of each species,
x = x_cell + h(i + f)/N_l, all markers of a species with one state.  For the tensor-product CIC shape
each sub-lattice is a partition of unity for every common shift, so the deposit of a uniform marker
state is uniform: Ĵ_c = Σ_s q_s n_s V̂_s (n_s = w N_l³/h³) and (M u)_c = K u for uniform u, with
K = q_e n A_e + q_i n β α.  Curl terms of uniform fields vanish, so B^{n+1} = B^n = B0 and the uniform
subspace is invariant under the solve; GMRES from x₀ = 0 stays in it (up to round-off).  All markers
of a species receive the same push, so the lattices translate rigidly and stay partitions of unity.

In a uniform B the L1 finite differences of the (identical) centre values vanish up to round-off,
so ∇|B| = 0, ∇×b = 0, B* = B, B*∥ = |B|, E* = E (the round-off residues enter the response with
relative weights (μ|B|/(q|E|h))·u and (ρ∥/h)·u, ρ∥ = m v∥/(q|B|), i.e. ≤ 1e-17), and the kernel
(PHASE1_DESIGN.md §2.3) reduces to

    a = (Δt/2)(q/m) b,  p̂ = v∥^n,  P = (m/(q|B|²θΔt))(I − bb) [polarization on; 0 off],
    V̂ = p̂ b − P E^n,   A = b aᵀ + X_b/|B| + P,   X_b E = E × b.

With θ = ½, E^{n+θ} = (E^n + E^{n+1})/2 and P(E^{n+θ} − E^n) = (m/(q|B|²Δt))(I − bb)(E^{n+1} − E^n), so
the production step is the **implicit-midpoint map** of the linear descriptor system

    dE/dt = −κ J,
    J = q_i n v_i + q_e n [ v∥ b + E × b/|B| + (m_e/(q_e|B|²))(I − bb) dE/dt ],
    m_e dv∥/dt = q_e b·E,        m_i dv_i/dt = q_i (E + v_i × B0),

i.e. L dX/dt = F X with X = (E, v∥, v_i) ∈ ℝ⁷ and L = diag(I + [pol] κ n m_e/|B|² (I − bb), 1, I).
The GC transport velocity is V'^{n+1} = v∥^{n+1} b + E^{n+θ} × b/|B| + P(E^{n+θ} − E^n); it moves the
markers but does not feed back into the uniform state (positions do not matter), so it is tested
only by A5 and by GCV-03 (section 3.6).

This reduction holds only if the deposit and the push use the same response, the same time levels
and units consistent with the Gaussian field equations; otherwise the code follows a different map.
**Check against the integrated code:** to be documented in section 14 when the Phase-1 sources exist
(the production push and routing are not in this tree yet).

### 3.3 Units (oracle's own conversions)

* **NORM** (`_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_`): q, m = `si2no_q`, `si2no_m` of the default
  `PIC::Units::InitializeAMUChargeNormalization` (q_e = −1, m_e = 5.48579909e-4, m_p = 1 to rounding);
  ECSIM `LightSpeed` = 1, `E_conv` = `B_conv` = `length_conv` = 1.  The Gaussian equations with c = 1
  coincide with the SI-form equations: κ = 4π, E×B drift E×B/B², polarization (m/(qB²)) dE⊥/dt.
  NORM is a reduced-speed-of-light system (c = 1 normalized speed unit = 10⁶ m/s).
* **SI**: the kernel and movers use SI q [C], m [kg], E [V/m], B [T]; the deposit converts with
  `chargeQ = q·charge_conv`, `length_conv`, `E_conv` (PHASE1_DESIGN.md §2.6).  With charge_conv = 0.1c,
  length_conv = 100, E_conv = 10⁶/c (c = `LightSpeed` [cm/s] = 10²/√(ε₀,code μ₀,code)):
  J_G = 10⁻⁵ c J_SI and ΔE_SI = ΔE_G/E_conv = −4π·10⁻⁷ c_m² Δt J̄_SI, i.e. κ = 1/ε₀,eff with
  ε₀,eff = 1/(μ₀,ref c_m²), μ₀,ref = 4π·10⁻⁷ (as derived in GCV-03a §3).  K in Gaussian units is
  K_G = K_code·J_G/(J_code E_conv).  The checker maps the code's push current to Gaussian units with
  10⁻⁵c (SI) or 1 (NORM).

### 3.4 Magnetic moment

μ is uniform (all markers v⊥ = 0.01c, μ = m v⊥²/(2|B0|)).  In a uniform B it is dynamically inert
(∇|B| = 0 ⇒ no mirror force, no ∇B drift, μ|B| constant), and the cell-local Galerkin magnetization
deposit Σ_c m_p × ∇S_c(X_p) of a uniform partition-of-unity lattice vanishes in exact arithmetic
(GCV-01 case c).  μ ≠ 0 is used (instead of μ = 0) so that the test also shows that the μ-dependent
production paths stay inert; the push must leave μ unchanged (A6).  μ|B| is excluded from W.

### 3.5 Discrete energy invariant

W = E·L_E E/(2κ) + n m_e v∥²/2 + n m_i |v_i|²/2
  = |E|²/(2κ) + [pol] n m_e |E⊥|²/(2|B|²) + n m_e v∥²/2 + n m_i |v_i|²/2
is an exact invariant of the map (the E×B term does no work, Gᵀ-skew structure; implicit midpoint
conserves quadratic invariants of linear systems exactly).  The checker evaluates W from the code
state (⟨|E|²⟩, ⟨(E·b)²⟩, Σ v∥², Σ|v_i|²) with the oracle's constants.

### 3.6 Which production part each metric sees

| metric | deposit Ĵ, M (a, X_b, P, units) | solve | push v∥ | push V' | ion push |
|---|---|---|---|---|---|
| A1 E, A4 W | yes | yes | yes | no | yes |
| A2 v∥ | yes | yes | yes | no | yes |
| A3 v_i | yes | yes | yes | no | yes |
| A5 V' | yes | yes | yes | **yes** | yes |
| G1, G2 (GCV-03) | deposit vs push consistency | no (same E^{n+θ}) | yes | **yes** | yes |

A defect that is identical in the deposit and the push (e.g. polarization missing in both) is
invisible to GCV-03 and visible to A1–A4; a defect in the push's V' only (e.g. polarization deposited
but not pushed) is invisible to A1–A4 and visible to A5 and G1/G2 (section 12).

## 4. Independent oracle

`oracle/gcv05_oracle.py` (`/usr/bin/python3 -I`; numpy for the float64 cross-checks):

* inputs: the parameter file and the code base's **declared** constants, hard-coded with their source
  lines (`_AMU_`, `ElectronCharge`, `_ELECTRON__MASS_`, H_PLUS mass and charges of
  `input/species.input`, ε₀,code, μ₀,code, θ = 0.5); its own implementation of `picunits::build`,
  `si2no_q`, `si2no_m` for the default normalization, and of the SI ↔ Gaussian factors;
* **V0 (primary):** X^{n+1} = (L − Δt/2 F)⁻¹(L + Δt/2 F) X^n in 50-digit decimal arithmetic; per
  transition E^{n+θ}, v̄∥, V̄, V', J_push (code units);
* **V1:** float64 re-implementation of the ECSIM / Phase-1 algebraic step in the uniform-field limit
  (a, p̂, P, V̂, A; Lapenta α, β; K, Ĵ; θ-solve; v∥, V', v_i, E updates) must agree with V0 to ≤ 1e-12
  (A1–A3, A5, G1, G2 forms), which verifies the reduction of section 3.2 algebraically;
* **V2:** decimal invariant drift ≤ 1e-40 and the field-equation identity E^{n+1} − E^n = −κΔt J_push
  ≤ 1e-40;
* **V3:** the eigenvalues of L⁻¹F equal the k = 0 cold-plasma roots of P = 0, R_GC = 0, L_GC = 0
  (Stix R, L with the electron term expanded for |ω| ≪ |Ω_e|: ω_pe²/(ω(ω+Ω_e)) ≈ ω_pe²/(ωΩ_e) −
  ω_pe²/Ω_e², i.e. E×B and polarization; independent derivation) to ≤ 1e-9, and the eigenvalues μ of
  the map satisfy |μ| = 1 and arg μ = 2 atan(ωΔt/2) to ≤ 1e-9;
* **V4:** midpoint solutions with Δt/2^k converge to exp(t L⁻¹F) X₀ (decimal scaling-and-squaring)
  with observed order 2 ± 0.05;
* outputs: trajectories, derived parameters, the a-priori bounds of section 6, defect-scenario
  predictions and sensitivities (section 12).  Any self-check failure → exit 2 → **ERROR**.

All self-checks pass for the 16 configurations before any AMPS run (V1 ≤ 4.0e-13, V2 ≤ 7.0e-45,
V3 ≤ 3.7e-14, V4 orders 2.0000).  The checker (`oracle/gcv05_check.py`) compares the code-reported
q, m, weights, Δt, θ, c, conversion factors, flags (GC species, polarization, guard opt-in) and the
declared inputs (manifest) with the oracle's; any mismatch > 1e-14 relative is an **ERROR**.

`oracle/gcv05_check_selftest.py <params> <workdir>` tests the checker itself (not AMPS; not evidence):
synthetic run directories generated from the oracle's exact trajectory must give PASS (all metrics
≤ 1e-12; observed ≤ 2.4e-13, the float64-vs-decimal difference), from the defect models
"polarization in the deposit only" and "E×B sign flipped" FAIL with A5/G1/G2 and A1, and a GMRES report
above τ or a wrong polarization flag ERROR.  It passed for NORM C1, C2 and SI C3, C4 (on) and SI C4 (off).

## 5. Inputs, units, frame/time, stochastic controls

Common to all cases: species ELECTRON (GC; q = −e, m = 5.48579909e-4 amu) and H_PLUS (full orbit;
q = +e, m = 1 amu), n_e = n_i = n; box 8³ cells (2×2×2 real blocks of 4³ cells), triply periodic;
2³ markers per cell and species (4096 per species), lattice offsets (0.25, 0.35, 0.45) (electrons),
(0.60, 0.70, 0.80) (ions); 200 steps; E⁰ = 0; electrons v∥0 = 0.01c, V = v∥0 b, μ with v⊥ = 0.01c,
v_drift = 0; ions v_i0 = (−2, 3, 1)·10⁻⁴ c (components along and across B0); GMRES τ = 1e-14
(relative), 200 iterations.  Declared values per case: `gcv05_params_<mode>_<case>.txt`.

Derived by the oracle (polarization on; the perpendicular frequency also for off):

| case | mode | ω_peΔt | \|Ω_e\|Δt | ω_piΔt | Ω_iΔt | s_e = ω_pe²/Ω_e² | ω∥Δt | ω⊥Δt (on / off) | cΔt/h | max V'/c | max E×B/c | max field-energy fraction | e⁻ displacement (cells) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C1 | NORM | 0.1004 | 1.002 | 0.00235 | 0.00055 | 0.01 | 0.1004 | 0.0105 / 0.0106 | 0.5 | 0.01 | 0.00061 | 0.36 | 0.64 |
| C1 | SI | 0.1015 | 1.016 | 0.00238 | 0.000557 | 0.01 | 0.1016 | 0.01061 / 0.01071 | 0.54 | 0.01 | 0.00061 | 0.38 | 0.69 |
| C2 | NORM | 1.004 | 10.8 | 0.0235 | 0.00592 | 0.00864 | 1.004 | 0.09846 / 0.09926 | 1 | 0.01 | 0.00038 | 0.31 | 1.23 |
| C2 | SI | 1.015 | 11.08 | 0.0238 | 0.00608 | 0.0084 | 1.016 | 0.09836 / 0.09913 | 1.08 | 0.01 | 0.00038 | 0.31 | 1.33 |
| C3 | NORM | 10.04 | 30.07 | 0.235 | 0.0165 | 0.111 | 10.04 | 3.032 / 3.368 | 1 | 0.01 | 0.00073 | 0.29 | 1.27 |
| C3 | SI | 10.15 | 30.47 | 0.238 | 0.0167 | 0.111 | 10.16 | 3.063 / 3.401 | 1.08 | 0.01 | 0.00073 | 0.29 | 1.36 |
| C4 | NORM | 100.4 | 100.1 | 2.35 | 0.0549 | 1.01 | 100.4 | 50.25 / 100.7 | 1 | 0.01 | 0.0004 | 0.26 | 1.21 |
| C4 | SI | 101.5 | 102.3 | 2.38 | 0.0561 | 0.985 | 101.6 | 50.83 / 100.9 | 1.08 | 0.01 | 0.0004 | 0.26 | 1.32 |

Design targets: ω_peΔt ≈ 0.1, 1, 10, 100 (C1–C4); |Ω_e|Δt ≥ 10 (GC regime) in C2, C3, C4;
B0 ∥ (1, 0.5, 2) (C1, C3) or (−2, 1, 1.5) (C2, C4), oblique to every axis; energies balanced
(electron/ion kinetic energy 0.39 at t = 0, field-energy fraction 0.26–0.38); electron displacement
≤ 0.011 cells per step and ≤ 1.4 cells per run, so the markers initially within 1.4 cells of a block
face cross it (a rank boundary in np 4 runs, the periodic wrap at the box faces); see section 13.
The k = 0 spectrum has the parallel pair ω∥² = ω_pe² + ω_pi², one perpendicular pair
ω⊥ = Ω_i + ω_pe²/(|Ω_e|(1 + s_e)) (s_e = 0 without polarization) and three zero modes (current-free
parallel drift, E×B drift of both species).  NORM values are normalized (Δt = 1); SI values are
n = 10⁶ m⁻³, |B0| = 0.32–3.5 μT, Δt = 1.8·10⁻⁶ … 1.8·10⁻³ s, h = 10³ … 5·10⁵ m (illustrative inputs,
not observations).

Frame: Cartesian frame of the periodic box.  Time: t_n = nΔt; row n of `gcv05_diag.dat` is the state
after n calls of `PIC::TimeStep()` (E^n at `CurrentEOffset`, v∥^n, v_i^n, V' of step n,
E^{n−1+θ} at `OffsetE_HalfTimeStep`); row n of `gcv05_gcv03.dat` is the transition n → n+1.
Deterministic: no random numbers (seed `rnd_seed(100)` anyway), `ForceRepeatableSimulationPath=on`.
MPI layouts np 1 and np 4, OpenMP not used (`OMP_NUM_THREADS=1`).  Bitwise identity between np 1 and
np 4 is not required (summation order); their difference is reported.

## 6. Error budget behind the thresholds (a-priori, from τ)

GMRES stops when its residual estimate satisfies ‖r − A x̃‖ ≤ τ‖r‖ (`TypeStop='rel'`, x₀ = 0,
no restart within 200 iterations).  The symmetric part of A is ≥ I (curl-curl ≥ 0; the mass matrix
is a Gram sum of the per-marker responses, whose symmetric parts (q²Δt/2m)bb, (m/(|B|²θΔt))(I − bb)
and q²β·sym(α) are ≥ 0; X_b is skew), so ‖A⁻¹‖ ≤ 1.  A is block-circulant on the uniform periodic
lattice, so the mean (k = 0) component of the solve error is ē = A_u⁻¹ ρ̄ with
|ρ̄| ≤ τ|r_u| (A_u = I + κθΔtK, r_u = A_u(E^{n+θ} − E^n)).  It enters the state as T ē,
T = (I/θ; Δt(q/m)bᵀ; 2βα), and the exact map is an isometry of ‖X‖_W = √W, so after N steps the
mean-mode error is e_w ≤ τ_eff ‖C T A_u⁻¹‖ Σ_n |r_u,n| + e_ro (C = (G/2)^{1/2}), with
τ_eff = τ + 10u (allowance for the difference between the GMRES estimate and the true residual of the
backward-stable MGS-GMRES) and e_ro = N·10u·cond(A_u)·max‖X‖_W (round-off estimate).  Bounds:
|ΔE| ≤ √(2κ) e_w, |Δv∥| ≤ √(2/(n m_e)) e_w, |Δv_i| ≤ √(2/(n m_i)) e_w,
|ΔV'| ≤ |Δv∥| + |ΔE|(1/|B| + ‖P‖), |ΔW|/W ≤ (2√W e_w + e_w²)/W; GCV-03 round-off
100u(|Ĵ| + ‖K‖|E^{n+θ}|)/|J_e,push| (cancellation between Ĵ and M E^{n+θ} in J_solve).
Relative to the maxima of the oracle trajectory:

| case | mode | pol | A1 E | A2 v∥ | A3 v_i | A4 W | A5 V' | G1/G2 round-off | cond(A_u) | info: crude point-wise E |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 | NORM/SI | on | 5.0e-13 | 5.7e-13 | 3.5e-13 | 6.0e-13 | 7.3e-13 | 1.3e-14 | 1.01 | 2.9e-12 |
| C1 | NORM/SI | off | 5.0e-13 | 5.6e-13 | 3.5e-13 | 6.0e-13 | 6.2e-13 | 1.2e-14 | 1.00 | 2.9e-12 |
| C2 | NORM/SI | on | 2.0e-12 | 2.1e-12 | 1.3e-12 | 2.2e-12 | 2.3e-12 | 1.5e-14 | 1.25 | 3.8e-11 |
| C2 | NORM/SI | off | 2.0e-12 | 2.1e-12 | 1.3e-12 | 2.2e-12 | 2.3e-12 | 1.5e-14 | 1.26 | 3.8e-11 |
| C3 | NORM/SI | on | 4.4e-11 | 4.4e-11 | 2.8e-11 | 4.7e-11 | 6.0e-11 | 1.1e-13 | 13.2 | 8.5e-09 |
| C3 | NORM/SI | off | 4.3e-11 | 4.4e-11 | 2.7e-11 | 4.6e-11 | 5.8e-11 | 1.1e-13 | 13.6 | 8.5e-09 |
| C4 | NORM/SI | on | 2.9e-10 | 2.8e-10 | 1.7e-10 | 3.0e-10 | 5.6e-10 | 3.9e-13 | 51.1 | 8.4e-06 |
| C4 | NORM/SI | off | 2.5e-10 | 2.4e-10 | 1.5e-10 | 2.5e-10 | 4.8e-10 | 3.9e-13 | 51.2 | 8.4e-06 |

(the larger of the NORM and SI values; per-configuration values are recomputed by the oracle in
every run).  Smallest margin: A4 in C4, 1e-9/3.0e-10 = 3.3.

**Choice of τ (made before the first run).**  τ = 1e-14 (≤ 1e-12 as required by the design row and
the task; GCV-03a used 1e-13).  With τ = 1e-13 the C4 energy bound would be 3.0e-9 > 1e-9, i.e. the
frozen A4 threshold would not be supported; the GCV-03a crude bound (‖A⁻¹‖ ≤ 1 for the whole
residual) gives 8e-6 for C4 at any achievable τ and is therefore replaced for the mean mode by the
sharper block-circulant bound above.  The checker reports an **ERROR** if any bound of the table
exceeds its threshold.

**Non-uniform (k ≠ 0) components.**  They are excited only by round-off and by the non-uniform part
of the GMRES error, are **not** bounded a priori by the argument above (the "crude point-wise"
column is the GCV-03a worst case and is information only), and are **measured** at every step: the
point-wise metrics A1–A3, A5 include max_c|E_c − ⟨E⟩| and max_p|v_p − ⟨v⟩|.  The assumption behind
the criteria is that a correct, energy-stable Phase-1 scheme keeps them at the round-off level
(GCV-03a NORM measured 2e-13); growth to 1e-8 within 200 steps (≥ 1.096 per step from 1e-16) would
indicate an instability of the k ≠ 0 modes and is reported as FAIL with the non-uniformity metric
as the first failing invariant (section 12).

**Expected GMRES behaviour.**  In the uniform subspace GMRES converges in 3 iterations in exact
arithmetic (GCV-03a: 3 matvecs, achieved 4e-16 … 6e-14); with τ = 1e-14 one to three more iterations
are expected.  Not reaching τ within 200 iterations is an ERROR (section 9).

## 7. Metrics and acceptance criteria (frozen)

Per configuration (unit mode × case × polarization × np); maxima over n = 0..200 (A5: n = 1..200;
G2: transitions 0..199).  "Point-wise" means an upper bound of the error at every corner / marker:
(|mean − oracle| + max deviation from the mean)/max over the run of |oracle|.

| ID | gate | metric | criterion | origin |
|---|---|---|---|---|
| A1 | GCV-05 | ε_E = max_n (‖⟨E⟩_n − E_or,n‖ + max_c‖E_c,n − ⟨E⟩_n‖)/max_n‖E_or,n‖ | ≤ 1e-8 | design |
| A2 | GCV-05 | ε_v∥, same for the GC electrons' v∥ | ≤ 1e-8 | design |
| A3 | GCV-05 | ε_vi, same for the ions' v | ≤ 1e-8 | design |
| A4 | GCV-05 | max_n \|W_n − W_0\|/W_0, W from the code state (section 3.5) | ≤ 1e-9 | design |
| A5 | GCV-05 | ε_V', same for the GC transport velocity V' (stored by the push via `SetV`) | ≤ 1e-8 | added |
| A6 | GCV-05 | integrity at every n: 4096 markers per species, 0 markers in periodic ghost blocks, 512 real corners, every electron flagged GC and no ion flagged GC, all values finite, max_p\|μ_p − μ_0\|/μ_0 ≤ 1e-14 | exact / ≤ 1e-14 | added |
| G1 | GCV-03 | first step: (‖⟨J_solve⟩ − J_push‖ + max_c‖J_solve,c − ⟨J_solve⟩‖ + δJ_push)/‖J_e,push,or‖ at transition 0 → 1 | ≤ 1e-10 | design |
| G2 | GCV-03 | the same at every transition, normalized by max_n‖J_e,push,or,n‖ | ≤ 1e-10 | added |

with (Gaussian units of the solve) J_solve,c = Ĵ_c + E_conv Σ_d M_cd E^{n+θ}_d from the corner storage,
J_push = J_conv[q_e n (⟨V'⟩^{n+1} − ½(⟨v∥⟩^{n+1} − ⟨v∥⟩^n) b) + q_i n (⟨v_i⟩^n + ⟨v_i⟩^{n+1})/2]
(V̄ = V' − (v∥^{n+1} − v̄∥)b for uniform B, v̄∥ = (v∥^n + v∥^{n+1})/2), the deviation bound
δJ_push = J_conv[|q_e| n (dev V'^{n+1} + ½dev v∥^{n+1} + ½dev v∥^n) + |q_i| n ½(dev v_i^n + dev v_i^{n+1})],
J_conv = 1 (NORM) or 10⁻⁵c (SI), and J_e,push,or = J_conv q_e n V̄_or the oracle's electron push current
(an oracle quantity, so the normalization cannot be corrupted by a defective run).  The ion part of
J_push uses the Lapenta2017 push already qualified by GCV-03a; normalizing by the electron current makes
G1/G2 at least as strict as an electron-only comparison.

Gate status: GCV-05 PASS ⇔ A1–A6 pass; GCV-03 PASS ⇔ G1, G2 pass; run PASS ⇔ both.

**Reported, no status effect:** E^{n+θ} vs oracle; ⟨Ĵ⟩ and K = ⟨Σ_d M_cd⟩ vs the oracle's Ĵ and K
(Gaussian; direct deposit/unit check) and their non-uniformity; the solve identity
E^{n+θ} − E^n = −4πθΔt J_solve (Gaussian; checks that the GCV-03 snapshot is the deposit the solve
used); max|B − B0|/|B0|; GMRES iterations and residuals; the code's own energy diagnostic
`TotalParticleEnergy + TotalWaveEnergy` (it contains the B0 energy and μ|B|); np 1 vs np 4 differences.

**Expected results** (integrated Phase-1 tree, both builds, all cases, polarization on and off, np 1
and 4): **PASS**, with A1–A5 at 1e-14 … 1e-11 (round-off plus the τ budget), G1/G2 ≤ 1e-12.
The current tree (before the Phase-1 integration) does not link (`PolarizationEnabled` is not defined)
→ ERROR (build); see the Stage-1 report.

## 8. Procedure

`run_gcv05.sh all` with `GCV05_TREE=<integrated AMPS checkout>` (see the script header):

1. record the tree revision, `git status`/`diff`, SHA-256 of the relevant sources and of the test files,
   compiler/MPI/python versions; refuse to run if the tree's copy of the test files differs;
2. for mode in norm, si: `rm -rf build srcTemp amps; ./Config.pl -application=test/gc-uniform-oscillation-<mode>
   -spice-path=nospice; make -j8 amps`; keep the log, copy `amps`, record its SHA-256;
3. for each mode, case C1–C4 and polarization on/off: `mpirun -np 1`; for polarization on also
   `mpirun -np 4` (24 runs), each in its own new run directory, `OMP_NUM_THREADS=1`;
4. per run: oracle (self-checks) and checker → `oracle.json`, `result.json`; then `summary.json`
   (status counts, gate counts, np 1 vs np 4 information).

Inside each run the driver: builds the mesh and checks it; flags electrons GC and ions full orbit; sets
`PolarizationEnabled`; opts in to the D1 guard; sets B0, E = 0, the quiet-start markers; writes the
manifest and row 0; executes `Periodic::ExchangeParticles(); Parallel::UpdateGhostBlockData();
ECSIM::UpdateJMassMatrix();` (the deposit `ECSIM::TimeStep` repeats in its first call; idempotent:
J and M are zeroed and rebuilt from the same state) and snapshots Ĵ, M; then for n = 1..200:
`PIC::TimeStep(); ExternalBoundary::UpdateData();` (as `test/srcFastWave`), GCV-03 row n−1 from the
snapshot and the new E^{n−1+θ}, diagnostics row n, new snapshot (the deposit made at the end of step
n, used unchanged by step n+1).

## 9. Status semantics

* **PASS** — the run completed and all criteria of the gate(s) hold.
* **FAIL** — the run completed, inputs/manifest consistent, the oracle self-checks and the a-priori
  support hold, GMRES met τ, and at least one of A1–A6, G1, G2 is violated (non-finite science values
  count as violations).  The result records the failing criteria and the first step at which each
  metric exceeds its threshold.
* **ERROR** — build failure, non-zero exit, missing or incomplete outputs, unparsable logs, number of
  GMRES reports ≠ number of steps, a GMRES solve with iError ≠ 0 or achieved residual > τ (the error
  budget presupposes convergence; proposal §6.6), manifest/declared-input or flag mismatch, oracle
  self-check failure, or an a-priori bound above its threshold.
* **SKIPPED** — a required dependency (python3 with numpy, mpirun, the integrated Phase-1 sources) is
  unavailable.

A PASS verifies the Phase-1 GC coupling for uniform fields in this configuration; it is not a
convergence, non-uniform-field, or validation result.

## 10. Data, predecessors, artifacts

* External data: none (no observations, no `moon_validation_data` package).  Data hashes: n/a.
* Predecessor gates: the build must succeed.  Supporting evidence, not formal predecessors: K1
  (kernel unit tests), GCV-03a (full-orbit uniform oscillation, Lapenta2017 + `ProcessCell` units),
  GCV-01 (magnetization deposit).  No U/I-series gate is claimed or required.
* Artifacts (`test_output/gc_pic/GCV-05/<UTC>/`): `provenance/` (tree revision, diff, source and test-file
  hashes, tools), `build/<mode>.log`, `bin/amps_<mode>`, `runs/<mode>_<case>_pol<on|off>_np<N>/`
  (`stdout.log`, `stderr.log`, `gcv05.params`, `params_source.txt`, `gcv05_code_manifest.txt`,
  `gcv05_diag.dat`, `gcv05_gcv03.dat`, `run_manifest.json`, `oracle.json`, `oracle.log`, `result.json`),
  `summary.json`.  Results are never overwritten (new UTC directory, run directories must not exist).

## 11. Running

```sh
GCV05_TREE=<integrated checkout> test/srcGCUniformOscillation/run_gcv05.sh all
# single steps
test/srcGCUniformOscillation/run_gcv05.sh build <tree> norm <exe> <log>
test/srcGCUniformOscillation/run_gcv05.sh run <exe> test/srcGCUniformOscillation/gcv05_params_norm_c3.txt off 1 <rundir>
test/srcGCUniformOscillation/run_gcv05.sh check <rundir> <label>
```

## 12. Expected failure modes (oracle predictions, polarization on, NORM; information)

Predicted metrics of float64 defect models (`oracle.json`: `defect_scenarios`, `sensitivity`):

| defect | C1 | C2 | C3 | C4 | detected by |
|---|---|---|---|---|---|
| E×B sign flipped (deposit and push), equivalently the GC 3×3 block transposed for (c,d)/(d,c) | A1 0.88 | A1 0.73 | A1 0.43 | A3 1.0 | A1, A3, A5 (G1 too if deposit only) |
| E×B missing in the push only | G1 1.8e-4 | G1 1.2e-3 | G1 0.56 | G1 0.53 | A5, G1, G2 |
| parallel factor Δt instead of Δt/2 | A2 1.9 | A2 1.9 | A2 1.9 | A2 1.4 | A1, A2, A4 |
| parallel factor doubled in the push only | A2 2.1 | unstable | unstable | unstable | A1–A5, G1 |
| polarization missing (deposit and push) | A1 6.3e-3 | A1 3.1e-2 | A1 0.22 | A1 4.1e-2 | A1, A3, A4 |
| polarization in the deposit only | G1 3.7e-4 | G1 2.1e-4 | G1 3.7e-2 | G1 1.0e-2 | A5, G1, G2 |
| polarization in the push only | A1 6.3e-3 | A1 3.1e-2 | A1 0.22 | A1 4.1e-2 | A1, G1 |
| polarization with Δt instead of θΔt | A1 3.1e-3 | A1 1.5e-2 | A1 0.22 | A1 4.1e-2 | A1, A3, A4 |

Minimum detectable relative defect of a term common to deposit and push (A1–A3 at 1e-8): parallel
factor a 1e-10 … 3e-9; E×B 5e-10 … 2e-8; polarization P 5e-9 … 2e-6 (C3 most sensitive, C1 least).
Further failure modes: unit-inconsistent GC deposit in SI (K, Ĵ off by length_conv, E_conv or
charge_conv → A1–A4 and the K information metric), deposit and push at different E or B time levels
(A1–A5, G1), missing J/M exchange at block, rank or periodic boundaries (non-uniform J → A1, G1 through
the deviation terms; np 4 only), GC markers routed to Lapenta2017 or the legacy GC mover (A5, G1, and
A1–A3 because the deposit then disagrees with the push), μ modified by the push (A6), particle loss at
block/rank boundaries (A6), k ≠ 0 instability (non-uniformity terms of A1–A5 grow), GMRES not converged
(ERROR).

## 13. Known limitations and gaps

* Uniform fields only: every gradient-dependent GC term (∇|B|, ∇×b, B*∥, mirror force, ∇B/curvature
  drift, the magnetization current except its null) is zero; GCV-04 and later gates cover them.
* The k ≠ 0 behaviour is only seen through round-off; it is not a dispersion test (GCV-06/07).
* μ is inert; the GC energy μ|B| is excluded from W.
* Marker displacements are small (≤ 1.4 cells per run): relocation across cell and block boundaries
  is exercised for the lattice positions near faces, but not large-displacement relocation.
* NORM covers only the default `InitializeAMUChargeNormalization` (c = 1 reduced speed of light).
* The AVX `ProcessCell`, GPU paths and OpenMP are not exercised (the AVX/GPU GC paths exit by design).
* The non-uniform error component is measured, not bounded a priori (section 6).

## 14. Verification of the reduction against the integrated code

Code reading of the integrated Phase-1 tree (`scratchpad/trees/p1int`, HEAD 5ce1335 + IMPL-A/IMPL-B patches and
the K1-corrected kernel; SHA-256 of the Phase-1 sources in `provenance/tree_sha256.txt` of the campaign), done
before the first run of that tree; sections 1-13 are unchanged.

1. **Deposit** (`src/pic/pic_field_solver_ecsim.cpp`, non-AVX `ProcessCell`): for GC species B and ∇B from
   `GetGCMagneticFieldAndGradient(...,CurrentBOffset)` (l. 2513), E^n from `GetGCElectricField(...,CurrentEOffset)`,
   q, m in the mover's code units (`si2no_*` in NORM, SI tables in SI), v∥^n = `GetVParallel`, μ =
   `GetMagneticMoment`, `ComputeImplicitResponse(...,dtTotal,theta,E^n,PolarizationEnabled,...)` (l. 2532);
   Ĵ: `vRot = length_conv·V_hat` replaces α v (l. 2577), J += chargeQ W_c vRot / V; M: the block
   chargeQ·(length_conv/E_conv)·A·W_c W_d / V (l. 2698-2708), collected with the same 3×3 block for (c,d) and
   (d,c) (l. 2795).  The stored V is not used.  This is §3.1 / PHASE1_DESIGN.md §2.6.
2. **Push** (`src/pic/gyro/gyro_mover.cpp`, `Mover_ECSIM_Implicit`, l. 852-1229): B, ∇B with `PrevBOffset`
   (l. 917), E^{n+θ} from `OffsetE_HalfTimeStep` (l. 920), E^n = (E^{n+θ} − θE^{n+1})/(1−θ) from `CurrentEOffset`
   (l. 938) when polarization is on, the same kernel and `Evaluate`, v∥^{n+1} = 2v̄∥ − v∥^n (l. 967),
   V' = V̄ + (v∥^{n+1} − v̄∥)B*/B*∥, X += dtTotal·V'; commit `SetVParallel`, `SetVNormal`, `SetV_drift`, `SetV`,
   `SetX` (l. 1221-1225); μ is not written.  It stops the run if the interval ≠ `ECSIM::dtTotal` (no partial
   steps occur in this test).  `PolarizationEnabled` is defined (= true) at l. 155.
3. **Routing** (`src/pic/pic_mover.cpp`): with `_PIC_MOVER__MPI_MULTITHREAD_` OFF (default, this configuration)
   `MoveParticles` sweeps the blocks and calls `DispatchParticleMover` (l. 1671), which sends GC species to
   `Mover_ECSIM_Implicit` (l. 449-466) and all others to the configured macro (Lapenta2017); the multithreaded
   loop has the same branch (l. 756-760).
4. **Other GC current in a uniform lattice:** only the magnetization deposit (μ ≠ 0), which vanishes for a
   uniform partition-of-unity lattice (§3.4); the guard (l. 3660-) still requires the opt-in the driver sets.

Hence, for the uniform state, the integrated code implements the map of §3.2; no deviation was found.

## 15. Pre-integration negative control (2026-11-27, Stage 1; information, not a GCV-05 result)

Executed after sections 1–13, the checker and its thresholds were written (nothing was changed
afterwards).  Tree: HEAD 5ce1335 with the uncommitted changes of the main checkout (GCV-01/GCV-03a
fixes, F18 stencil units; no Phase-1 deposit, push or routing).  The NORM build compiles; it does not
link because `PIC::GYROKINETIC::Implicit::PolarizationEnabled` (to be defined in `gyro_mover.cpp` by
IMPL-B) does not exist, so the official procedure gives **ERROR (build)** for this tree.  For the
control only, the driver objects were linked with a scratch stub defining that symbol (not part of
this test; GC electrons are then pushed by Lapenta2017 as in the pre-Phase-1 code, and their current is
the explicit V deposit without mass-matrix term, finding F1).  NORM C2, polarization on:

* np 1: **FAIL** — A1 1.6e3, A3 5.8e2, A4 1.8e5 (energy growth), G1 0.61 (deposit ≠ push already at the
  first step), K information metric 0.9995 (no GC mass-matrix term), all GC electrons lost by n = 197
  (A6; A2, A5 non-finite); the solve-identity information metric 1.3e-12 shows that the GCV-03 snapshot
  is the deposit the solve used;
* np 4: **ERROR** — the run stopped at step 33 in `PIC::Mover::Lapenta2017`
  ("the block is empty. Most probably the time step is too large").

This is the expected behaviour of the unqualified coupling and shows that the test discriminates it.

## 16. Files

| file | role |
|---|---|
| `README.md` | this specification |
| `main.cpp`, `main_lib.cpp`, `GCUniformOscillation.dfn`, `makefile` | driver (thin adapter), link stubs, model header, app makefile |
| `gcv05_params_{norm,si}_{c1,c2,c3,c4}.txt` | declared run-time inputs (driver and oracle) |
| `oracle/gcv05_oracle.py` | independent oracle with self-checks V1–V4, bounds, defect scenarios |
| `oracle/gcv05_check.py` | checker: manifest, GMRES log, criteria A1–A6, G1–G2 → `result.json` |
| `oracle/gcv05_check_selftest.py` | self-test of the checker on synthetic outputs |
| `run_gcv05.sh` | build / run / check / campaign script |
| `../../input/test/gc-uniform-oscillation-{norm,si}.input` | compile-time configurations |

## 17. Addendum — campaign 20261128T041628Z (sections 1–16 unchanged; campaign copy of this file SHA-256 e6d7a9e17f66ea07…)

Artifacts: `test_output/gc_pic/GCV-05/20261128T041628Z/` (`summary.json`, `runs/*/result.json`, `provenance/`,
`build/`, `bin/`).  Tree: the integrated Phase-1 tree (`scratchpad/trees/p1int`: HEAD 5ce1335 + IMPL-A/IMPL-B
patches + K1-corrected kernel; the 10 Phase-1 source hashes of `scratchpad/phase1_source_hashes.txt` verified
OK) + these test files.  GCC/gfortran 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX, MPI only.
Executables: `amps_norm` 4f684b7c…, `amps_si` c505dfa0….  Code reading of section 14 found no deviation.

**Status (frozen criteria): 24 configurations — 17 PASS, 1 FAIL, 6 ERROR.**  Gates: GCV-05 18 PASS / 6 ERROR;
GCV-03 17 PASS / 1 FAIL / 6 ERROR.

| configuration | np 1 (pol on) | np 4 (pol on) | np 1 (pol off) |
|---|---|---|---|
| NORM C1 | PASS | PASS | PASS |
| NORM C2 | PASS | PASS | PASS |
| NORM C3 | PASS | PASS | ERROR (GMRES, step 2) |
| NORM C4 | ERROR (GMRES, steps 1, 3) | **FAIL (G2 = 1.8e-9)** | ERROR (GMRES, 4 steps) |
| SI C1 | PASS | PASS | PASS |
| SI C2 | PASS | PASS | PASS |
| SI C3 | PASS | PASS | PASS |
| SI C4 | ERROR (GMRES, 8 steps) | ERROR (GMRES, step 160) | ERROR (GMRES, 7 steps) |

PASS metrics (maxima over the 17 PASS runs): A1 1.9e-11, A2 2.4e-12, A3 2.8e-12, A4 1.8e-12, A5 3.7e-12,
A6 exact (μ bit-identical), G1 3.4e-12, G2 3.6e-11.  Information: K = ⟨Σ_d M_cd⟩ vs oracle ≤ 1.0e-14 and ⟨Ĵ⟩ vs
oracle ≤ 3.0e-12 in all 24 runs (GC deposit units in NORM and SI), max|B − B0|/|B0| ≤ 1.9e-13, E non-uniformity
≤ 8.3e-11 of max|E|; np 1 vs np 4 means differ by ≤ 1.5e-12 of their maxima (the `np1_vs_np4_information`
of `summary.json` is relative per element and inflated at zero crossings).

**ERROR (6): GMRES did not reach τ = 1e-14.**  In NORM C3-off and in C4 the GMRES residual estimate stagnates
at 1.0e-14 … 3.8e-13 (> τ) and the solve ends with iError = 2 after 200 matvecs in 1–8 of the 200 steps (23
solves in total; the other 4777 solves of the campaign converged in 3–196 matvecs).  The expectation of section 6 ("one to three more iterations") was
wrong for ω_peΔt ≈ 100: the attainable floor of the estimate is ≈ 1–4e-14 there.  By section 9 these runs are
ERROR; τ and the classification were not changed after the results.

**FAIL (1): NORM C4, polarization on, np 4 — G2 = 1.8e-9 > 1e-10** (G1 = 3.7e-12 passes; first transition above
the threshold: 6).  First failing quantity: the deviation term δJ_push of the G2 upper bound; the mean mismatch
‖⟨J_solve⟩ − J_push‖ is ≤ 4e-16 of the scale and the J_solve corner spread ≤ 2.9e-11.  Mechanism: at
ω∥Δt ≈ 100, v̄∥ = (v∥^n + v∥^{n+1})/2 nearly cancels, so the electron push-current scale is 0.055|q_e|n v∥0,
while the marker spreads of V' and v∥ (≈ 5e-11 of their magnitudes; caused by the measured k ≠ 0 E
non-uniformity 4e-11 of max|E| through E×B and the parallel push) enter the bound separately
(triangle inequality), without the per-marker cancellation of V̄_p = V'_p − ½(v∥,p^{n+1} − v∥,p^n)b.  The bound
is therefore ≈ 30× looser than the quantity it bounds; this is a limitation of the G2 metric as specified,
not evidence of a deposit/push inconsistency — but by the frozen criterion it is a FAIL.

**Information only (not a status; `diagnostics_gmres_tau_skipped/`):** the six ERROR runs evaluated by a copy of
the checker that skips only the GMRES-tolerance gate meet A1–A6 and G1 (A1 ≤ 8.4e-11, A4 ≤ 6.7e-13,
G1 ≤ 5.8e-12); the four C4 ones would show the same G2 bound violation (1.8–2.9e-9), NORM C3-off would pass.

**Assessment.**  Verified for the uniform-field limit (kernel units + production wiring + energy invariant):
NORM and SI, ω_peΔt ≈ 0.1, 1, 10 (C1–C3), polarization on and off (C3-off NORM only diagnostically), np 1 and 4,
including G1/G2 deposit/push consistency.  ω_peΔt ≈ 100 (C4) is **not** verified by the frozen gates (ERROR, FAIL),
although every diagnostic metric is far inside the A thresholds.  Proposals (not implemented; changes of the test
after results need review): (P1) make G2 tight by evaluating the push current per marker (V̄_p from a pre-step
snapshot of v∥,p^n, e.g. keyed by the lattice position, or the CIC reconstruction Σ_p q w V̄_p W_c/V at
X^{n+1/2} = X^{n+3/2} − ΔtV') instead of mean + independent deviations; (P2) choose τ for C4 from the measured
GMRES floor (e.g. 3e-14: the C4 A4 bound becomes 8.4e-10 < 1e-9, margin 1.2) or reduce n_steps for C4, and
record the stagnating GMRES estimate as a GCV-11 finding (unpreconditioned GMRES, F9).

## 18. Addendum — v2 test definition (2026-11-28T04:45Z), frozen before its first run

Sections 1–17 are unchanged; they are the **v1** definition, and the results of campaign 20261128T041628Z
(§17: 17 PASS, 1 FAIL, 6 ERROR) stand.  v2 changes two items requested after that campaign: P2 (solver
tolerance from an a-priori conditioning estimate) and P1 (GCV-03 with the per-marker push current, the
definition of PHASE1_DESIGN.md §5).  **Every acceptance threshold is unchanged**: A1, A2, A3, A5 ≤ 1e-8,
A4 ≤ 1e-9, A6 as §7, G1, G2 ≤ 1e-10.  The next campaign (on the R1 source) runs and reports both definitions.

### 18.1 P2 — solver tolerance τ_v2 (a priori, from the conditioning; not from the measured stall levels)

System matrix (dimensionless, Gaussian unknown): A = I + (θcΔt)² ∇_h×∇_h× + κθΔt M.  Bound on its condition:
* σ_min(A) ≥ 1, because sym(A) ≥ I (§6: curl-curl ≥ 0; every per-marker block q A_p, q²βα has a symmetric
  part ≥ 0), so cond(A) ≤ ‖A‖;
* ‖(θcΔt)²∇_h×∇_h×‖ ≤ θ²(cΔt)²·12/h² = 3(cΔt/h)² for θ = ½, assuming each component of the discrete curl symbol
  is a one-cell first difference, possibly averaged (|k̃_d| ≤ 2/h, |k̃|² ≤ 12/h²; the face-averaged ECSIM curl
  satisfies it);
* ‖κθΔt M‖ ≤ Σ_s ‖κθΔt K_s‖₂ with K_s = q_s n_s A_s (electrons) and q_i n_i β α (ions): M = Σ_s G_s ⊗ K_s with
  entrywise non-negative, symmetric, translation-invariant CIC Gram matrices G_s whose largest eigenvalue is the
  k = 0 row sum (normalized into K_s), and ‖G ⊗ K‖ = ‖G‖‖K‖.

κ_est = 1 + 3(cΔt/h)² + Σ_s ‖κθΔt K_s‖₂ (for the electrons ≈ (ω_peΔt)²/4 + E×B and polarization terms) is
computed by the oracle from the declared physical inputs (`conditioning_estimate`), for both polarization
settings of a case, the larger value is used.  A backward-stable GMRES reaches relative residuals of order
c·ε·‖A‖‖x‖/‖b‖ ≤ c·ε·κ_est (‖A⁻¹‖ ≤ 1), so

    τ_v2 = max(1e-14, C·κ_est·ε),   C = 10,   ε = 2⁻⁵² = 2.22e-16,

rounded up to two significant digits and declared as `solver_tol` in `gcv05v2_params_<mode>_<case>.txt`
(generated by `oracle/gcv05_make_v2_params.py` from the v1 files; no other input differs).  The v2 checker
requires the declared value to equal the oracle's (ERROR otherwise).

| case | mode | 3(cΔt/h)² | ‖κθΔtK_e‖ (on) | ‖κθΔtK_i‖ | κ_est | exact cond(A_u), information | τ_v2 |
|---|---|---|---|---|---|---|---|
| C1 | NORM | 0.75 | 0.0112 | 1.4e-6 | 1.76 | 1.01 | 1.0e-14 |
| C1 | SI | 0.874 | 0.0112 | 1.4e-6 | 1.89 | 1.01 | 1.0e-14 |
| C2 | NORM | 3.00 | 0.252 | 1.4e-4 | 4.25 | 1.24 | 1.0e-14 |
| C2 | SI | 3.49 | 0.258 | 1.4e-4 | 4.75 | 1.25 | 1.1e-14 |
| C3 | NORM | 3.00 | 25.2 | 0.0138 | 29.2 | 13.0 | 6.5e-14 |
| C3 | SI | 3.49 | 25.8 | 0.0141 | 30.3 | 13.2 | 6.8e-14 |
| C4 | NORM | 3.00 | 2520 | 1.38 | 2525 | 50.0 | 5.7e-12 |
| C4 | SI | 3.49 | 2578 | 1.41 | 2584 | 51.1 | 5.8e-12 |

**Error budget at τ_v2** (method of §6 unchanged: sharp mean-mode bound with τ_eff = τ_v2 + 10u and the
round-off estimate; maxima of NORM/SI):

| case | pol | A1 E | A2 v∥ | A3 v_i | A4 W | A5 V' | G round-off | GCV-05 decidable | GCV-03 decidable |
|---|---|---|---|---|---|---|---|---|---|
| C1 | on/off | 5.0e-13 | 5.7e-13 | 3.5e-13 | 6.0e-13 | 7.3e-13 | 1.3e-14 | yes | yes |
| C2 | on/off | 2.1e-12 | 2.2e-12 | 1.4e-12 | 2.4e-12 | 2.5e-12 | 1.5e-14 | yes | yes |
| C3 | on/off | 2.4e-10 | 2.5e-10 | 1.5e-10 | 2.6e-10 | 3.3e-10 | 1.1e-13 | yes (A4 margin 3.8) | yes |
| C4 | on | 1.4e-7 | 1.3e-7 | 8.3e-8 | 1.4e-7 | 2.7e-7 | 3.9e-13 | **no** | yes |
| C4 | off | 1.2e-7 | 1.1e-7 | 7.0e-8 | 1.2e-7 | 2.3e-7 | 3.9e-13 | **no** | yes |

**C4 is not decidable for GCV-05 at this precision.**  With κ_est ≈ 2.5e3 the attainable relative residual of
the unpreconditioned solve is ~ C κ_est ε ≈ 6e-12, and a relative-residual stop at that level admits a
mean-mode solve error whose 200-step accumulation (≈ τ·cond·N·π, §6) reaches 1e-7, above the frozen 1e-8 (state)
and 1e-9 (invariant) thresholds; supporting them would need τ ≲ 3.6e-14 (A4; A1 needs ≲ 3.8e-13), i.e. far
below the conditioning-based τ_v2 = 5.7e-12 with C = 10.  The thresholds are not changed: in v2 every C4 run is reported **ERROR (GCV-05 not decidable at
τ_v2)**, with its metrics as information.  GCV-03 does not depend on τ (J_solve and J_push are evaluated with the
same solved E^{n+θ}) and is decided in all cases.

### 18.2 P1 — GCV-03 with the per-marker push current (G1, G2 redefined; threshold 1e-10)

For every transition n → n+1 the driver (`gcv05_gcv03_v2.dat`; thin adapter, no production call) forms at every
real corner c

    J_push,c = Σ_p q_G,s w_p length_conv V̄_p W_c(X_p) / (h·length_conv)³ ,

the deposit's charge, velocity and volume conversion (q_G = si2no_q(q) in NORM, q·charge_conv in SI;
w_p = global weight × individual correction), with W_c the trilinear CIC weight of the corner in the cell of
the deposit position X_p (global periodic lattice coordinates; the production stencil is trilinear CIC on the
owning cell), and per marker
* GC electron: V̄_p = V'_p − (v∥,p^{n+1} − v̄∥,p) b, v̄∥,p = (v∥,p^n + v∥,p^{n+1})/2 (uniform B: B*/B*∥ = b), with
  V'_p and v∥,p^{n+1} as committed by the push and v∥,p^n and X_p = X^{n+1/2} from a snapshot of all markers taken
  before the step;
* ion: v̄_p = (v_p^n + v_p^{n+1})/2, x_p = x^n from the snapshot.

Each marker after the step is paired with the snapshot record of its species nearest (minimum image) to
X^{n+3/2} − ΔtV'_p (ion: x^{n+1} − Δt v^{n+1}); markers sit on distinct lattice sites h/N_l apart, the pairing must
be complete, unique and within h/(4N_l) (with R1, V' at X^{n+1/2} and the transport velocity V_t(X*) differ only by
the measured k ≠ 0 field spread, so the pairing distance is a round-off-level information metric).  Then

    G1 = max_c ‖J_solve,c − J_push,c‖ / ‖J_e,push,or‖ at transition 0 → 1,
    G2 = max_{n,c} ‖J_solve,c − J_push,c‖ / max_n ‖J_e,push,or,n‖      (J_e,push,or: oracle, as in §7),

both ≤ 1e-10.  J_solve,c is that of §7 (Ĵ_c + E_conv Σ_d M_cd E^{n+θ}_d from the corner storage).  The identity
J_solve,c = J_push,c holds per corner to round-off for any field non-uniformity, so the bound construction of v1
(mean + independent spreads, §17) is no longer needed.  Round-off support: the GCV-03 round-off bound of §6
(≤ 3.9e-13) plus the cancellation V'_p − ½Δv∥,p b at ω∥Δt ≫ 1 (|V̄| ≈ 0.03|v∥0| in C4, relative round-off ≈ 35u).
The v1 G1/G2 are reported as information.

### 18.3 Status semantics (v2) and reporting

Per gate: **GCV-05** = A1–A6; ERROR if an A1–A5 a-priori bound at τ_v2 exceeds its threshold (not decidable) or
GMRES missed τ_v2 (iError ≠ 0 or residual > τ_v2) in a step.  **GCV-03** = G1, G2 of §18.2; ERROR if the GCV-03
round-off bound exceeds 1e-10 or the pairing is incomplete or not unique; a GMRES miss does not make GCV-03
ERROR.  Run status: ERROR if any gate is ERROR, else FAIL if any criterion fails, else PASS.  Infrastructure
errors (build, exit code, missing/incomplete outputs, manifest or τ_v2 mismatch, oracle self-check) make both
gates ERROR.  Metrics are computed and reported also for gates in ERROR.

The R1 campaign runs, for each unit mode, case C1–C4 and polarization on/off with np 1 (np 4 for polarization
on), the **v1** set (`gcv05_params_*`, τ = 1e-14, `oracle/gcv05_check.py`, runs `v1_*`) and the **v2** set
(`gcv05v2_params_*`, τ_v2, `oracle/gcv05_check_v2.py`, runs `v2_*`): 48 runs, `run_gcv05.sh all`
(`GCV05_DEFINITIONS="v1 v2"`).  Expected for a correct R1 tree: v2 — C1–C3 PASS (both gates), C4 ERROR with
GCV-05 not decidable and GCV-03 PASS; v1 — as §17 (C4 ERROR or FAIL; NORM C3-off ERROR possible).

### 18.4 GCV-11 / F9 finding (from campaign 20261128T041628Z)

The unpreconditioned SWMF GMRES (`TypeStop='rel'`, Arnoldi residual estimate, no restart within 200) does not reach
1e-14 at ω_peΔt ≈ 100: in 23 of 4800 solves the estimate stalls at 1.0e-14 … 3.8e-13 and the solve ends with
iError = 2 after 200 matvecs (all C4 configurations except NORM C4 on np 4; NORM C3-off once at 1.09e-14).  The
stall level is consistent with the conditioning floor ε·κ(A) (κ_est ≈ 2.5e3 → 5.6e-13).  Consequences: for
ω_peΔt ≳ 30 the relative-residual stop of the unpreconditioned solve limits the attainable verification
precision (C4 is not decidable for GCV-05 in v2), and the reported residual is the Arnoldi estimate, not the
true residual (F9).  Recommendations (proposal §6.6, D9): block-Jacobi right preconditioning of the local 3×3
blocks, a true-residual check after `Solve`, and a stopping criterion in the energy norm.

### 18.5 Files changed or added for v2 (before the first v2 run)

* `main.cpp`: additive v2 adapter (marker snapshot, per-marker CIC push current, `gcv05_gcv03_v2.dat`); the v1
  output files and their columns are unchanged (one changed line: the file-open check).
* `oracle/gcv05_oracle.py`: additive `tau_v2` output; the v1 output was verified identical for all 16 v1
  configurations.  `oracle/gcv05_check.py` (v1) is byte-identical to the campaign copy (SHA-256 a6deda17…).
* new: `oracle/gcv05_check_v2.py`, `oracle/gcv05_make_v2_params.py`, `gcv05v2_params_{norm,si}_{c1..c4}.txt`.
* `oracle/gcv05_check_selftest.py`: optional third argument `v1|v2`; the v2 mode adds a pairing-failure case and
  checks the gate statuses, including GCV-05 ERROR / GCV-03 PASS for the not-decidable C4.  Passed before any v2
  run: v1 NORM C2; v2 NORM C2, SI C3, NORM C4, SI C1 (on) and SI C4 (off).
* `run_gcv05.sh`: `check <rundir> <label> [v1|v2]`, `GCV05_DEFINITIONS`, run labels `<def>_…`, per-definition
  counts, and the np 1/np 4 information metric normalized by the run maximum (the §17 per-element metric was
  inflated at zero crossings).

## 19. Addendum — v2 adapter shakedown and amendment (2026-11-28T04:55Z, before the R1 campaign; §18 criteria unchanged)

**Shakedown (information, not a campaign result).**  The v2 adapter of §18.2 was exercised on the pre-R1 integrated
build (copy of `scratchpad/trees/p1int`, NORM), four v2 runs: C2 on np 1 and np 4, C4 on np 4, C3 off np 1.  Pairing
complete and unique in all, largest pairing distance 1.8e-15 of the lattice spacing.  G2_v2 = 1.4e-15, 1.8e-15,
**4.4e-11**, 5.7e-14 (v1 G2 of the same runs: 3.0e-13, 8.6e-14, 1.8e-6, 1.3e-10); C4 GCV-05 ERROR (not decidable)
as specified.  The C4/C3 residual scaled with the k ≠ 0 B perturbation driven by the τ_v2-level field spread
(max|B − B0|/|B0| = 4.6e-11 in C4; bound of its effect |q|n v∥ δB/B / J_e,scale ≤ 8.3e-10 > 1e-10).  Cause: an
**adapter** simplification, V̄_p = V'_p − ½Δv∥,p b0 with the declared uniform b0 instead of the push's
h_p = B*/B*∥ at X^{n+1/2}.

**Amendment of the adapter (definition and thresholds unchanged).**  The pre-step marker snapshot now records, for
each GC electron, h_p = B*/B*∥ with B^n and ∇B^n at its deposit position from the production L1 accessor
`ECSIM::GetGCMagneticFieldAndGradient(...,CurrentBOffset)` (the memory the push reads as `PrevBOffset`), the
geometry of the shared kernel `Implicit::ComputeLocalGeometry`, and B* = B + (m v∥^n/q)∇×b; then
V̄_p = V_p − ½(v∥,p^{n+1} − v∥,p^n) h_p, i.e. PHASE1_DESIGN.md §2.5 exactly.  The four shakedown runs repeated with the
amended adapter: G2_v2 = 1.4e-15 (C2 np 1), 6.1e-15 (C3 off), 2.5e-12 (C4 np 4), 3.3e-12 (C4 np 1), which confirms
the mechanism.  No other file changed.

**R1 code note (finding, no status effect).**  In the R1 source (`scratchpad/trees/p1R1`, `gyro_mover.cpp`
l. 1095-1106, 1352-1356) the push commits the transport velocity V_t(X*) with `SetV` and v_drift = V_t − v∥^{n+1} b(X*),
while PHASE1_DESIGN.md §2.5 lists V' (at X^{n+1/2}) for `SetV` and v_drift = V' − v∥^{n+1} b.  For uniform fields the
two are identical, so the v1 metric A5 and the v2 pairing (X^{n+3/2} − ΔtV_stored = X^{n+1/2} exactly under R1) are
unaffected.  The v2 G1/G2 reconstruct V̄_p from the stored velocity and therefore include
V_t(X*) − V'(X^{n+1/2}) = (E^{n+θ}(X*) − E^{n+θ}(X^{n+1/2}))×b/|B| + P(…), a k ≠ 0 field term; it is reported as part
of G1/G2.  The design text and the code should be reconciled (by the push owner); this test does not decide it.

## 20. Addendum — R1 campaign 20261128T045556Z (v1 and v2; sections 1–19 unchanged; campaign copy SHA-256 a8a9119c…)

Artifacts: `test_output/gc_pic/GCV-05/20261128T045556Z/` (`summary.json`, `runs/{v1,v2}_*/result.json`, `provenance/`,
`build/`, `bin/`).  Tree: copy of `scratchpad/trees/p1R1` (final Phase-1 source; the 10 hashes of
`scratchpad/phase1R1_source_hashes.txt` verified OK; only `gyro_mover.{cpp,h}` differ from p1int) + these test files.
GCC 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX.  Executables: `amps_norm` 3b5a7e34…, `amps_si` bb65428a….  48 runs.

**v1 (§§1–17): 17 PASS, 1 FAIL, 6 ERROR** — GCV-05 18 PASS / 6 ERROR; GCV-03 17 PASS / 1 FAIL / 6 ERROR.  As in §17:
C1–C3 PASS except NORM C2-off (ERROR: GMRES 1.8e-14 > 1e-14 at step 89; NORM C3-off, ERROR in §17, passes here);
C4 ERROR (GMRES stalls, 5 runs) and NORM C4 on np 4 FAIL (G2 = 2.4e-9, the v1 bound mechanism of §17).  PASS maxima:
A1 6.4e-11, A2 6.6e-11, A3 7.7e-12, A4 1.8e-12, A5 6.6e-11, G1 4.6e-12, G2 3.6e-11.

**v2 (§§18–19): 16 PASS, 8 ERROR** — GCV-05 16 PASS / 8 ERROR; **GCV-03 24 PASS / 0 FAIL / 0 ERROR**.
* GCV-03 (per-marker CIC push current, every corner and transition): G1 ≤ 3.2e-14 and G2 ≤ 3.7e-14 in C1–C3,
  G2 = 4.4–5.7e-12 in C4 (τ_v2-level k ≠ 0 fields; the R1 V_t(X*) − V'(X^{n+1/2}) term of §19 included); pairing
  complete and unique at all 200 transitions of the 24 v2 runs (distance ≤ 4e-15 of the lattice spacing).
* GCV-05 PASS in 16 runs (C1, C2 except two, C3 all): A1 ≤ 1.2e-11, A2 ≤ 1.3e-11, A3 ≤ 2.8e-12, A4 ≤ 1.8e-12,
  A5 ≤ 1.3e-11.
* GCV-05 ERROR, C4 (6 runs): not decidable at τ_v2 = 5.7/5.8e-12 (as frozen in §18.1).  Information: A1 2.3–4.0e-8,
  A5 up to 5.0e-8, i.e. above 1e-8, consistent with the a-priori budget at that τ; A4 ≤ 6.6e-13.
* GCV-05 ERROR, GMRES missed τ_v2 (2 runs): NORM C2-off (1.8e-14 > 1.0e-14, step 89) and SI C2-on np 1 (1.2e-14 >
  1.1e-14, step 105); there C·ε·κ_est = 0.94–1.05e-14 sets τ_v2, and the measured stalls are 11–19 ε·κ_est, i.e.
  C = 10 is not enough margin for C2.  Their metrics (information) are inside every threshold (A1 ≤ 2.1e-12).
* np 1 vs np 4: means differ by ≤ 3.1e-12 of their maxima.

**Assessment.**  GCV-03 (deposit/push consistency, PHASE1_DESIGN.md §4–5) is verified by the v2 definition for all
16 configurations × np (NORM and SI, C1–C4, polarization on and off).  GCV-05 (uniform-limit physics, units, invariant)
is verified for ω_peΔt ≈ 0.1, 1, 10 except the two GMRES-floor ERRORs; ω_peΔt ≈ 100 is not decidable with the
unpreconditioned solver (§18.1, §18.4).  The R1 commit of V_t(X*) to `SetV` (§19) differs from the design text;
it does not affect these results.

## 21. Addendum — v3 test definition (2026-11-28T09:00Z), frozen before its first run

Sections 1–20 are unchanged; v1 (§§1–17) and v2 (§§18–19) and their results (§§17, 20) stand.  v3 is the row
"GCV-05 v3" of `src/pic/gyro/PHASE1B_SOLVER_DESIGN.md` §3: the same fixture, oracle, metrics and per-marker GCV-03
definition as v2 (§18.2), with the solver configuration of §21.1 and the tolerance τ_v3 of §21.2.  **Every acceptance
threshold is unchanged**: A1, A2, A3, A5 ≤ 1e-8, A4 ≤ 1e-9, A6 as §7, G1, G2 (§18.2) ≤ 1e-10.  The budget method of §6
is unchanged; only τ changes.  A case whose budget does not support the thresholds is declared here, before any v3
run, as **not decidable at double precision** and its GCV-05 gate is ERROR, not FAIL (§21.3).  No threshold change is
proposed or applied.

### 21.1 Solver configuration (declared in `gcv05v3_params_<mode>_<case>.txt`, set by the driver)

| setting (PHASE1B §2) | v3 value | parameter key | meaning |
|---|---|---|---|
| `Preconditioner` | `BlockJacobiMass` | `solver_preconditioner` | right preconditioning, P = the per-corner 3×3 block I + 4πθΔt M_cc of the matrix rows; GMRES solves A P⁻¹ y = b, x = P⁻¹ y, so the minimized residual is the true residual of x |
| `Tol` | τ_v3 (§21.2) | `solver_tol` | tolerance on the **true** relative residual ρ = ‖b − A x‖₂/‖b‖₂ (MPI-global norms, one extra AMPS matvec per call) |
| `MaxIterPerCall` | 200 | `solver_max_iter` | GMRES iteration budget of each call (the v1/v2 `EFieldIter`) |
| `MaxRestarts` | 5 | `solver_max_restarts` | restarts by iterative refinement: if ρ > Tol, solve A δ = r (zero guess), x ← x + δ, recompute ρ; ≤ 6 calls and ≤ 1200 iterations per step |
| `ResidualPolicy` | `Error` | `solver_residual_policy` | a step that ends with ρ > Tol after all restarts stops the run: that run is ERROR |

Budgets (a priori, not from results).  P is the same 3×3 block at every corner of the uniform lattice, so A P⁻¹ maps
the uniform subspace (dimension 3, containing b) into itself and GMRES terminates there in 3 iterations in exact
arithmetic, with or without P (§6; GCV-03a: 3 matvecs); 200 per call is ≥ 60× that.  A call contracts the true
residual by a factor η ≪ 1 (its floor relative to its own right-hand side, §21.2 (a)); with a pessimistic η = 0.1,
five restarts reduce a first-call residual of 1e-11 (26× the largest Arnoldi stall of v1, 3.8e-13) to 1e-16, below
the smallest τ_v3 (2.7e-14).  Exhausting the restarts is therefore a solver failure, not a tight budget.

The driver (thin adapter) sets `Tol`, `MaxIterPerCall`, `MaxRestarts`, `Preconditioner`, `ResidualPolicy` in the
production ECSIM linear-solver settings before the first step (`EFieldTol`, `EFieldIter` as in v1/v2), writes the
values **read back** from the settings to the manifest (`solver_settings_*`, `solver_api_available`,
`solver_v3_configuration_applied`), and after every `PIC::TimeStep()` writes the production solver report of that
step to `gcv05_solver.dat` (n, ρ_true, GMRES calls, iterations, converged flag, ρ after the first call).  The API is
named only in the block "SOLVER-API ADAPTER" of `main.cpp`, compiled with `GCV05_ECSIM_SOLVER_API=1`; a build without
it refuses a v3 parameter file (exit → ERROR) and never runs v3 with the default solver.  Without the v3 keys (v1, v2)
the settings stay at their production defaults.

### 21.2 τ_v3 rule (a priori, from the conditioning of the solved system)

(a) *One call.*  Right-preconditioned MGS-GMRES is backward stable for Ã = A P⁻¹ (Paige, Rozložník & Strakoš, SIMAX
28, 2006); one call reaches a true residual of x = P⁻¹ y of order ε(1 + κ(Ã)) plus the error of forming P⁻¹ y,
≈ ε‖A‖‖P⁻¹‖‖y‖/‖b‖ (Arioli & Duff, ETNA 33, 2009).  κ(Ã) sets the convergence and this single-call floor.

(b) *With restarts.*  Iterative refinement whose residual r = b − A x is evaluated in float64 by the same matvec
converges, once η < 1, to the limiting accuracy of that evaluation, independently of P (Higham, *Accuracy and
Stability of Numerical Algorithms*, 2nd ed., §12.1–12.2; Carson & Higham, SISC 39, 2017):
‖b − A x_∞‖ ≲ γ_m (‖b‖ + ‖|A||x|‖), γ_m ≈ m u, m = terms per row.  The preconditioner cannot lower this floor; the
conditioning that limits the attainable τ is that of A seen by the actual solution, not κ(A P⁻¹).

(c) *This fixture.*  b and x are uniform up to round-off (§3.2), so ‖x‖/‖b‖ ≤ ‖A_u⁻¹‖₂ = 1/σ_min(A_u),
A_u = I + κθΔt K (exact, 3×3), and for uniform x ‖|A||x|‖ ≤ κ_abs ‖x‖ with
κ_abs = ‖ I + (θcΔt/h)² C_abs + Σ_s |κθΔt K_s| ‖₂, C_abs = Σ_offsets |C| (entrywise) of the curl-curl stencil.  The
Gram weights G_s(d) ≥ 0 sum to 1, so κ_abs does not depend on the marker positions.  The oracle rebuilds the stencil
from its construction in `pic_field_solver_ecsim.cpp` l. 7960–8073 and its assembly in `ecsim/get_stencil.cpp`
l. 1011–1080 (corrCoeff = 0), checks it (symbol Hermitian ≥ 0, zero at k = 0, support 3×3×3, row abs-sum 6 ≤ the hand
bound 10 in grid units, A(k = 0) equal to the V1 A_u to ≤ 1e-13; any failure → ERROR) and evaluates

    κ_res = 1 + κ_abs ‖A_u⁻¹‖₂,     ρ_attainable ≈ γ_m κ_res.

(d) **Rule:**  τ_v3 = max(1e-14, C·ε·κ_res), **C = 50**, ε = 2⁻⁵², κ_res the larger of polarization on/off, rounded up to
two significant digits, declared as `solver_tol` (`oracle/gcv05_make_v3_params.py`; the v3 checker requires equality).
**Why C = 50:** a row has m = 81 entries (`MaxStencilLength` = `_PIC_STENCIL_NUMBER_` = 81 = 27 corners × 3
components, `pic_field_solver_ecsim.cpp:120`); the deterministic worst case of the residual evaluation is γ_82 ≈ 82u,
plus one rounding of x ← x + δ: (m + 2)u = 41.5ε.  C = 50 ≥ 41.5 makes τ_v3 attainable even in the worst case; the
expected floor (probabilistic bound λ√m u, λ = 5: 22ε) is 2–10× lower.  C is fixed by the row length, not by a budget
or by any measured value.  (The v2 constant C = 10 had no derivation and was exceeded by the measured C2 floors, §20.)

| case | mode | κ_abs | ‖A_u⁻¹‖₂ | κ_res (on / off) | τ_v3 | info: cond(A) | info: cond(A P⁻¹) initial [rigid-shift range] | info: cond(A_u P⁻¹) | info: cond(P) |
|---|---|---|---|---|---|---|---|---|---|
| C1 | NORM | 1.389 | 1.00 | 2.385 / 2.381 | 2.7e-14 | 1.25 | 1.25 [1.25, 1.25] | 1.01 | 1.00 |
| C1 | SI | 1.451 | 1.00 | 2.447 / 2.443 | 2.8e-14 | 1.29 | 1.29 [1.29, 1.29] | 1.01 | 1.00 |
| C2 | NORM | 2.739 | 0.999 | 3.713 / 3.736 | 4.2e-14 | 2.06 | 2.12 [2.11, 2.14] | 1.17 | 1.07 |
| C2 | SI | 2.992 | 0.999 | 3.963 / 3.988 | 4.5e-14 | 2.23 | 2.30 [2.29, 2.33] | 1.18 | 1.07 |
| C3 | NORM | 27.55 | 0.511 | 14.65 / 15.07 | 1.7e-13 | 26.2 | 17.0 [6.31, 18.8] | 1.93 | 6.93 |
| C3 | SI | 28.35 | 0.507 | 14.95 / 15.37 | 1.8e-13 | 26.8 | 17.2 [6.34, 19.1] | 1.92 | 7.06 |
| C4 | NORM | 2524 | 0.0199 | 51.07 / 51.12 | 5.7e-13 | 1685 | 45.7 [7.98, 62.4] | 1.00 | 49.9 |
| C4 | SI | 2582 | 0.0198 | 52.15 / 52.21 | 5.8e-13 | 1722 | 45.7 [7.98, 62.5] | 1.00 | 51.0 |

Information columns (not decision inputs): exact block-circulant singular values over the 8³ lattice modes of A and
of A P⁻¹ (rebuilt stencil + CIC Gram ⊗ K), at the initial lattice offsets and at the two extreme rigid shifts of the
2-per-dimension lattice (Gram self-weight 0.75 and 0.625 per dimension; the markers translate during a run).  The
preconditioner reduces cond(A) by 36× in C4 and makes the uniform mode nearly perfectly conditioned; it does not change
κ_res.  A float64 model of one solve (explicit 1536 × 1536 matrix from the same ingredients, own MGS-GMRES, a uniform b
of the oracle trajectory; not AMPS, not evidence) reached in one call of 3 iterations true residuals 1.3e-14 (NORM C4;
1.2e-13 without P), 1.4e-14 (NORM C2), 3.2e-15 (NORM C3), 1.1e-15 (SI C1), i.e. 1–17 ε κ_res, below τ_v3 by 3–50×.

### 21.3 Error budget at τ_v3 (method of §6 unchanged: τ_eff = τ_v3 + 10u, round-off estimate e_ro; maxima of NORM/SI)

| case | pol | τ_v3 (NORM / SI) | A1 E | A2 v∥ | A3 v_i | A4 W | A5 V' | G round-off | GCV-05 decidable | GCV-03 decidable |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 | on | 2.7e-14 / 2.8e-14 | 6.9e-13 | 8.0e-13 | 5.0e-13 | 8.5e-13 | 1.0e-12 | 1.3e-14 | yes (margin ≥ 1.2e3) | yes |
| C1 | off | 2.7e-14 / 2.8e-14 | 6.9e-13 | 8.0e-13 | 5.0e-13 | 8.5e-13 | 8.8e-13 | 1.2e-14 | yes (margin ≥ 1.2e3) | yes |
| C2 | on | 4.2e-14 / 4.5e-14 | 6.7e-12 | 7.0e-12 | 4.3e-12 | 7.4e-12 | 7.7e-12 | 1.5e-14 | yes (margin ≥ 1.3e2) | yes |
| C2 | off | 4.2e-14 / 4.5e-14 | 6.7e-12 | 7.0e-12 | 4.3e-12 | 7.4e-12 | 7.6e-12 | 1.5e-14 | yes (margin ≥ 1.3e2) | yes |
| C3 | on | 1.7e-13 / 1.8e-13 | 6.3e-10 | 6.4e-10 | 4.0e-10 | 6.8e-10 | 8.6e-10 | 1.1e-13 | yes (A4 margin 1.5) | yes |
| C3 | off | 1.7e-13 / 1.8e-13 | 6.1e-10 | 6.2e-10 | 3.9e-10 | 6.6e-10 | 8.3e-10 | 1.1e-13 | yes (A4 margin 1.5) | yes |
| C4 | on | 5.7e-13 / 5.8e-13 | **1.4e-8** | **1.35e-8** | 8.3e-9 | **1.4e-8** | **2.7e-8** | 3.9e-13 | **no** (A1, A2, A4, A5) | yes |
| C4 | off | 5.7e-13 / 5.8e-13 | **1.2e-8** | **1.1e-8** | 7.0e-9 | **1.2e-8** | **2.3e-8** | 3.9e-13 | **no** (A1, A2, A4, A5) | yes |

(per-configuration values are recomputed by the oracle in every run, `a_priori_bounds` of `oracle.json`).

**C4 (ω_peΔt ≈ 100) is not decidable at double precision for GCV-05.**  Supporting all of A1–A5 at C4 would need
τ ≲ 3.9e-14 (A4; A5 needs ≲ 2.1e-13, A1 ≲ 4.1e-13), i.e. C ≲ 3.4 in units of ε κ_res — below the worst-case
round-off of the true-residual evaluation itself (41.5 ε κ_res) and only 1–3× the expected floor, so such a τ could not
be certified attainable a priori.  The thresholds are not changed: every v3 C4 run is reported **ERROR (GCV-05 not
decidable at double precision)** with its metrics as information; GCV-03 is decided (round-off bound 3.9e-13).
C3 is decidable with the smallest margin, A4 1.5.  (The §6 allowance 10u for the difference between the computed and
the exact residual is kept; with the worst-case evaluation error γ_82 κ_res instead, the C3 A4 bound would be
≈ 1.2e-9.  This variant is information and not used for any decision.)

### 21.4 Status semantics (v3)

As §18.3, per gate:
* **GCV-05** = A1–A6; ERROR if an A1–A5 bound at τ_v3 exceeds its threshold (not decidable at double precision,
  §21.3), or if any row of `gcv05_solver.dat` is not converged (ρ_true > τ_v3, flag 0, more than 1 + MaxRestarts calls
  or more than calls × MaxIterPerCall iterations).
* **GCV-03** = G1, G2 of §18.2; ERROR if the GCV-03 round-off bound exceeds 1e-10 or the per-marker pairing fails.
* **Both gates ERROR** (infrastructure): build failure; non-zero exit code — this includes the stop by ResidualPolicy
  `Error` at a non-converged step, so a non-converged step is an ERROR of that run (the checker reports the number of
  solver rows written before the stop and the solver's message); missing or incomplete outputs (including
  `gcv05_solver.dat`); declared-input or manifest mismatch, including the solver settings read back
  (`solver_api_available` = 1, `solver_v3_configuration_applied` = 1, preconditioner, residual policy, restarts,
  iterations per call, tol); τ_v3 mismatch; failure of the oracle self-checks (V1–V4) or of its v3 checks.
* The SWMF GMRES lines (`After nMatVec, Error, iError=`, one per call) are Arnoldi estimates: information only in v3.
* Run status: ERROR if any gate is ERROR, else FAIL if any criterion fails, else PASS.  Metrics are reported also for
  gates in ERROR.  Reported, no status effect: per step ρ_true, ρ after the first call, calls and iterations; their
  maxima; the GMRES estimates; the v1 G1/G2; all §7 information metrics.

### 21.5 Campaign and expected results

The Phase-1b campaign runs, for NORM and SI, C1–C4, polarization on/off with np 1 (np 4 for polarization on), the
v1, v2 and v3 sets (72 runs; `run_gcv05.sh all` with `GCV05_DEFINITIONS="v1 v2 v3"`, runs `v3_*` with
`gcv05v3_params_*` and `oracle/gcv05_check_v3.py`) on one build per unit mode of the integrated Phase-1b tree, with
`GCV05_REFERENCE` = the R1 campaign (byte comparison of the v1/v2 output files; information on "defaults reproduce bit
for bit", PHASE1B §0).  Expected for a correct tree: v3 — C1–C3 PASS (18 runs), C4 ERROR with GCV-05 not decidable and
GCV-03 PASS (6 runs); v1 and v2 — as §20, with byte-identical output files if the solver defaults are unchanged.

### 21.6 Files changed or added for v3 (before the first v3 run)

* `oracle/gcv05_oracle.py`: additive `tau_v3` output (`ecsim_curlcurl_stencil`, `gram_1d`, `residual_conditioning`,
  `tau_v3`); the oracle output of all 32 v1/v2 configurations (16 × 2 definitions, polarization on and off) is
  identical to that of the previous version apart from the added key.
* new: `oracle/gcv05_check_v3.py` (from `gcv05_check_v2.py`, which is unchanged), `oracle/gcv05_make_v3_params.py`,
  `gcv05v3_params_{norm,si}_{c1..c4}.txt`.
* `oracle/gcv05_check_selftest.py`: third argument `v3`; synthetic `gcv05_solver.dat` and solver-settings manifest keys
  (ignored by the v1/v2 checkers) and the cases: true residual above τ_v3 (GCV-05 ERROR, GCV-03 PASS), stop by
  ResidualPolicy Error (ERROR), wrong preconditioner read back (ERROR), no solver API (ERROR), a GMRES estimate above τ
  (information only).  Passed before any v3 run: v3 NORM C2, SI C3, NORM C4, SI C1 (on), SI C4 (off); v1 NORM C2 and v2
  NORM C2, NORM C4, SI C4 (off) with unchanged results.
* `main.cpp`: optional v3 keys, the solver adapter of §21.1 (`GCV05_ECSIM_SOLVER_API`), manifest keys,
  `gcv05_solver.dat`; the v1/v2 output files and their columns are unchanged.
* `run_gcv05.sh`: definition `v3`, default `GCV05_DEFINITIONS="v1 v2 v3"`, `GCV05_REFERENCE`, solver-report information
  in `summary.json`.

### 21.7 Gate scope (user decision, 2026-11-28, recorded before any v3 run)

Decision of the user (relayed by the lead) for GCV-05 v3 C4.  §§21.1–21.6, every threshold and every per-run status
rule are unchanged.

* All thresholds are kept.  The C4 accuracy criteria that the §21.3 budget cannot support are recorded as **ERROR
  ("not decidable at double precision")** and are **excluded from the Phase-1 gate**.  They are still run, evaluated
  and reported, and they are listed explicitly in the result.
* **GCV-05 Phase-1 gate** = the following items of the 24 v3 runs (NORM and SI; polarization on and off; np 1, and np 4
  for polarization on):

  | case | included criteria | excluded (ERROR, not decidable at double precision) |
  |---|---|---|
  | C1, C2, C3 (18 runs) | all: A1, A2, A3, A4, A5, A6, G1, G2 | none |
  | C4 (6 runs) | G1, G2 (GCV-03, deposit/push consistency; round-off bound 3.9e-13); **A3** (ion velocity: §21.3 bound 6.7–8.3e-9 < 1e-8 in all four C4 configurations, margin ≥ 1.2); **A6** (integrity: marker counts, ghost blocks, GC flags, μ unchanged ≤ 1e-14, finite values — exact checks that need no a-priori bound) | A1 (E), A2 (v∥), **A4 (the energy invariant: bound 1.2–1.4e-8 > 1e-9, not decidable)**, A5 (V') |

  The scope is fixed here from the §21.3 table; the checker also re-derives each criterion's decidability from the
  oracle of every run, and an included criterion found not decidable there is ERROR (it is not moved out of the gate).
* **Per-criterion status** (`criterion_status` in each v3 `result.json`): ERROR if the criterion is not decidable
  (its a-priori bound at τ_v3 ≥ its threshold), if its presupposition failed (GCV-05 criteria: a step not converged;
  G1, G2: pairing failure) or if the run is not evaluable (infrastructure ERROR of §21.4, including a stop by
  ResidualPolicy Error); otherwise PASS or FAIL by its frozen threshold.
* **Gate status** (`phase1_gate` in `summary.json`; each run's part in `phase1_gate_scope` of its `result.json`):
  **PASS only if every included item passes**; ERROR if any included item is ERROR or any of the 24 v3 runs is missing
  or not evaluable; otherwise FAIL if any included item fails.  The summary lists the failing and the ERROR included
  items and all excluded items with their status.
* The per-run statuses of §21.4 are unchanged.  A C4 run therefore stays ERROR as a run, because its GCV-05 gate
  contains the excluded criteria.  The Phase-1 gate is a separate aggregate over the items above.  The v1 and v2 sets
  are not part of the Phase-1 gate.
* Implemented before any v3 run in `oracle/gcv05_check_v3.py` (`PHASE1_GATE_SCOPE`, `criterion_status`,
  `phase1_gate_scope`), `run_gcv05.sh` (`phase1_gate`) and `oracle/gcv05_check_selftest.py` (v3: expected scope status
  per synthetic case — PASS for the exact case with the four C4 exclusions as ERROR, FAIL for a defect whose
  oracle-predicted metric exceeds an included threshold, e.g. E×B flipped in C4 through A3, ERROR for the solver,
  pairing and infrastructure cases).

### 21.8 Adapter adapted to the integrated Phase-1b API (2026-11-28, before the first v3 run; definition unchanged)

The integrated tree (`scratchpad/trees/p1b`; 11 source hashes of `scratchpad/phase1b_source_hashes.txt`; solver patch
`phase1b_implS.patch`, SHA-256 91e51550…) names the API as follows (`src/pic/pic.h`, `src/pic/ecsim/README.md` §5).
Only the SOLVER-API ADAPTER block of `main.cpp`, the solver-report columns and the API switch changed.  τ_v3, the
solver configuration of §21.1, the budgets, the thresholds, the gate scope (§21.7) and the status rules are unchanged.

* Settings `ECSIM::LinearSolverSettings` (`cLinearSolverSettings`): `Tol`, `MaxIterPerCall`, `MaxRestarts`,
  `Preconditioner` = `LinearSolverPreconditioner::{None, BlockJacobiMass, BlockJacobiFull}`, `ResidualPolicy` =
  `LinearSolverResidualPolicy::{Report, Warn, Error}`.  The driver sets all five explicitly (Tol = τ_v3,
  MaxIterPerCall = 200; `≤ 0` would mean EFieldTol/EFieldIter and is not used) and writes the **effective** values
  (`EffectiveTol()`, `EffectiveMaxIterPerCall()`, the names from `LinearSolverPreconditionerName`/`…ResidualPolicyName`)
  to `solver_settings_*`, plus the stored fields as `solver_settings_raw_*` (information; −1 in v1/v2 = defaults).
* Semantics confirmed against §21.1: converged ⇔ true ρ ≤ Tol (`LinearSolverStatus::Converged`); a restart solves
  A δ = r to ‖r − Aδ‖ ≤ Tol‖b‖ (tol_inner = Tol‖b‖/‖r‖), i.e. the absolute target of the outer system; with `Error`
  the run exits when a solve ends NotConverged or NonFinite after all restarts.
* Report `ECSIM::LinearSolverReport` (identical on all ranks) → `gcv05_solver.dat`, now 10 columns: n,
  `RelativeResidual`, `nGmresCalls`, `nGmresIterations`, converged (`Status == Converged`),
  `RelativeResidualFirstCall`, `iSolve`, `nCallsAtIterationCap`, `PreconditionerMinRcond`, status code (0 NotRun,
  1 Converged, 2 NotConverged, 3 NonFinite).  The v3 checker additionally requires one solve per step (iSolve
  increasing by exactly 1 from row to row; else infrastructure ERROR) and reports the cap counts and the min rcond as
  information.  The convergence decision (§21.4) is unchanged.
* `GCV05_ECSIM_SOLVER_API` is now set by the test `makefile`: 1 if the build's `pic.h` declares
  `class cLinearSolverSettings`, else 0 (then a v3 parameter file is refused, as before).
* Checked before the first v3 run: the v3 self-tests (§21.6, §21.7 expectations) pass with the 10-column report.

## 22. Addendum — Phase-1b campaign 20261128T094211Z (v1, v2, v3; sections 1–21 unchanged; campaign copy SHA-256 a1e293b5…)

Artifacts: `test_output/gc_pic/GCV-05/20261128T094211Z/` (`summary.json` incl. `phase1_gate`, `solver_report_information`,
`byte_identity_vs_reference`; `runs/{v1,v2,v3}_*/result.json`; `provenance/`, `build/`, `bin/`).  Tree: copy of
`scratchpad/trees/p1b` (11 hashes of `scratchpad/phase1b_source_hashes.txt` verified OK; solver patch
`phase1b_implS.patch` 91e51550…) + these test files.  GCC 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX; the adapter compiled
with `GCV05_ECSIM_SOLVER_API=1`.  Executables: `amps_norm` 67dbbb0d…, `amps_si` 782acb6d….  72 runs.

**Status (frozen criteria).**
* v1 (§§1–17): 17 PASS, 1 FAIL, 6 ERROR — as §20 (GCV-05 18 PASS / 6 ERROR; GCV-03 17 PASS / 1 FAIL / 6 ERROR).
* v2 (§§18–19): 16 PASS, 8 ERROR — as §20 (GCV-05 16 / 8 ERROR; GCV-03 24 PASS).
* v1 and v2 output files (`gcv05_diag.dat`, `gcv05_gcv03.dat`, `gcv05_gcv03_v2.dat`) of all 48 runs are byte-identical to
  campaign 20261128T045556Z: the solver defaults reproduce the R1 results bit for bit, np 1 and np 4.
* **v3 (§21): 18 PASS, 6 ERROR** — GCV-05 18 PASS / 6 ERROR; **GCV-03 24 PASS**.  C1–C3 PASS in all 18 runs (NORM and SI,
  polarization on/off, np 1/4); the 6 C4 runs are ERROR (GCV-05 not decidable at double precision, as declared in §21.3).
* **GCV-05 Phase-1 gate (§21.7): PASS** — 168 of 168 included items PASS (C1–C3: 18 runs × 8 criteria; C4: 6 runs ×
  G1, G2, A3, A6); the 24 excluded items (C4 A1, A2, A4, A5) are ERROR (not decidable), listed in `summary.json`.

**v3 metrics.**  C1–C3 maxima: A1 3.3e-11, A2 9.1e-12, A3 3.6e-12, A4 1.8e-12, A5 9.4e-12, A6 exact (μ bit-identical),
G1 2.3e-14, G2 5.7e-14.  C4 included items: A3 ≤ 2.5e-11, A6 exact, G1 ≤ 2.7e-14, G2 ≤ 3.5e-14.  C4 excluded items,
information only: A1 1.2e-9, A2 1.5e-9, A4 2.5e-12, A5 1.5e-9 (v2 at τ_v2: A1 4.0e-8, A5 5.0e-8).  np 1 vs np 4 means
differ by ≤ 8.6e-13 (C1–C3) and ≤ 4.5e-12 (C4) of their maxima.

**v3 solver (true residual, BlockJacobiMass, restarts).**  All 4800 solves converged (`Status` Converged), none stopped
by the policy, no call at the iteration cap.  GMRES iterations per step: mean 3.0–4.0, max 18 (C1–C2), 7 (C3), 11 (C4).
Restarts were used in 3 of 4800 solves (SI C1-off twice, NORM C2-on once; 2 calls each).  max ρ_true/τ_v3 = 0.75–1.00
for np 1 (0.23–0.96 for np 4).  GMRES stops as soon as its estimate is ≤ τ, so ρ_true just below τ is a stopping level,
not a floor.  Preconditioner min rcond: 0.90–1.00 (C1, C2), 0.075 (C3), 0.011 (C4).

**Finding (F22, information; no status changes).**  The true residuals reported for the unpreconditioned v1/v2 solves
show that the SWMF Arnoldi estimate underestimates the true residual.  In C1–C2 (curl-curl dominated) the true ρ
exceeded the declared τ in 4–14 steps per run, up to 1.7e-13 (17×τ), and up to 125× the estimate in SI C1-on.  In C3–C4
the two agree to 1.0–1.2×.  The v1/v2 statuses stand, because their frozen criteria use the GMRES estimate (§9, §18.3);
their PASS presupposed a convergence that the true residual does not confirm in those steps.  The v3 definition decides
on the true residual and closes this gap.

## 23. Addendum — Phase-1c item A7, production particle-energy identity (2026-11-29, frozen before its first run)

**Why.** The external review of 2026-11-29 (proposal §18) found two defects in the production energy output of ECSIM:
`TotalParticleEnergy` (printed as "Total Particle Energy", and part of "Total Energy") added each cell's particle energy
once per cell corner, i.e. 8 times (finding F24, all deposit paths), and with the polarization drift ON the GC energy
omitted ½ m|v_E|² (finding F7, proposal §5.4). A4 checks an energy that the checker rebuilds from the marker
diagnostics, so the production number was never checked. A7 checks it. Sections 1–22 are unchanged: v1, v2 and v3
criteria, thresholds, budgets and gate scope stay as they are. A7 is an additional item, defined as test definition
**v3c** = v3 + A7.

**Item A7.** For every row n = 1…N of `gcv05_diag.dat`:

```
W_rec(n) = w [ ½ m_e S_vpar2(n) + N_e μ |B0| + ½ m_i S_vi2(n) ]
           + w N_e ½ m_e (⟨|E|²⟩ − ⟨(E·b)²⟩)(n) / |B0|²          (polarization ON only)
R(n)     = TotalParticleEnergy(n) / (conv · W_rec(n)),   conv = 1 (NORM), 1e7 erg/J (SI; ECSIM reports erg)
A7       = max_n |R(n) − 1|                              PASS ⇔ A7 ≤ 1e-10
```

- Columns used:
  - S_vpar2 is column 11 and S_vi2 is column 20;
  - ⟨|E|²⟩ and ⟨(E·b)²⟩ are columns 7 and 8;
  - N_e and N_i are columns 25 and 26;
  - TotalParticleEnergy is column 33.
- w, m, μ, |B0| and b come from the oracle model.
- Row n holds the production energy of the deposit at the end of call n. It belongs to the same particle state and
  the same Eⁿ as the other columns of row n.
- Units:
  - NORM: normalized energy;
  - SI: the code-unit energy in J, converted to the erg that ECSIM reports.

**A-priori bound and support rule.** As in §6, the bound must be ≤ threshold/10. Otherwise A7 is ERROR (not
decidable). The bound uses only declared inputs and the oracle:

```
B_A7 = 2 (N_e + N_i + N_cells + 2 np + 20) u        recursive sums of positive terms, on both sides
     + f_pol (2 d_E + d_E²)                         marker Eⁿ vs the corner means; d_E = the oracle a-priori bound A1_E
     + f_μB d_B                                     |B(X)| vs |B0|; d_B = 12 u N |E|max c_F Δt / (h |B0|)
     + 10 u
```

- f_pol and f_μB are the largest shares of the polarization and μ|B| terms in the particle energy along the oracle
  trajectory.
- c_F = 1 in NORM. In SI, ∂B/∂t = −∇×E holds in the stored units, so c_F = 1 there too.
- Values:
  - B_A7 = 1.9e-12 to 3.9e-12 in C1–C4 with polarization OFF and in C1–C3 with polarization ON;
  - B_A7 = 1.4e-11 in C4 with polarization ON (d_E = 1.4e-8), which exceeds the limit, so that case is ERROR
    (not decidable). This is consistent with the C4 exclusion of §21.7.

**Checker.** `oracle/gcv05_check_energy_p1c.py` writes `result_a7.json`. `run_gcv05.sh check <rundir> <label> v3c` runs the
v3 checker and then A7.

**Status.**
- ERROR: unreadable or incomplete inputs, a non-zero exit code, a marker count different from the declared one, or an
  undecidable bound.
- Otherwise PASS or FAIL on the frozen threshold.
- The GCV-05 Phase-1 gate of §21.7 is unchanged. A7 is reported next to it, as the production-output check that
  finding F24 requires.

**Expected results.**
- Pre-1c source: FAIL, ratio ≈ 8. Polarization ON gives a little less than 8, because the ½ m|v_E|² term is missing.
- 1c source: PASS.

**Shakedown on existing evidence, before the first 1c run.** The checker was applied to the 24 v3 runs of the Phase-1b
campaign 20261128T094211Z (pre-1c source):
- 20 FAIL, A7 = 7.0: the ratio is 8.000000000001 with polarization OFF and 7.9999985–7.99999997 with it ON;
- 4 ERROR: C4 with polarization ON, not decidable.

These are diagnostic runs on the old source. The A7 threshold and bound were fixed before this shakedown, and only the
c_F factor of the SI Faraday term was corrected. The first draft had c_F = c in SI, which is wrong for the stored SI
units (∂B/∂t = −∇×E), and made the SI bound 1e-8. That correction was made on dimensional grounds, not to make the
item pass.
