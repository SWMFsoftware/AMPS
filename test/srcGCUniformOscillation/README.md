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

The optional three-dimensional S1 experiment is paused until the native ECSIM improvements and both Moon and Enceladus application tests are complete. The commands below document the archived tests. The fresh-seed screen was inconclusive and the formal seeds remain reserved. [Pause and restart handoff](../../S1/handoff.md) · [Historical development and reference card](FO_S1_STAGE0.md)

Run `/usr/bin/python3 test/srcGCUniformOscillation/fo_s1_paths_test.py OUTPUT.json` from the repository root to repeat the standalone prescribed-path check. It compares all three current components, charge at cell centres and electric work on cubic and anisotropic periodic grids. Use a fresh output filename. The [S1-01 card](FO_S1_STAGE0.md#s1-01-independent-periodic-prescribed-path-check) gives the path conventions, tolerances and fault controls.

Run `/usr/bin/python3 test/srcGCUniformOscillation/fo_s1_magnetic_paths_test.py MAGNETIC.json` for the corresponding magnetic field check. It integrates all three centre-field components along the same type of unwrapped particle path, including periodic crossings and changes in interpolation slope at cell centres. The [magnetic test card](FO_S1_STAGE0.md#s1-01-magnetic-gather-on-prescribed-periodic-chords) describes the independent polynomial reference and the faults the comparisons must detect.

The [periodic Maxwell card](FO_S1_MAXWELL.md) gives the linked operator and ghost-exchange commands on one and four ranks. For bounded sphere runs, the [GMRES sensitivity card](FO_S1_STAGE0.md#bounded-sphere-sensitivity-to-native-gmres-convergence) gives the tolerance switch and the command for comparing the archived particle impacts with both solver settings.

For the bounded S1 development decision, the [impact attribution card](FO_S1_IMPACT_ATTRIBUTION.md) shows how to match collected particles across field treatments and meshes. The [uncertainty audit](FO_S1_UNCERTAINTY_AUDIT.md) specifies how to compare the charge response with mesh, timestep, loading and solver effects and how to interpret the empty-box field controls.

The [third-mesh test card](FO_S1_STAGE0.md#third-spatial-mesh-and-local-resource-measurement) describes the 64³ bounded rerun at fixed physical particle count. Its [campaign record](../../test_output/gc_pic/fo-s1-mesh64.iQRuiN8Q/README.md) identifies the executable, inputs, resource measurements, independent checks and endpoint comparison.

The fresh calibration extends the paired sphere and empty controls to 19 new seeds at the three decision settings. The test card describes the predicted coverage of the observed refinement shift and its scope. [Calibration card](FO_S1_STAGE0.md#fresh-calibration-at-the-three-decision-settings) · [Completed runs and results](../../test_output/gc_pic/fo-s1-independent-calibration.Bkxv3FKp/README.md)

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

The optional `gcv13_norm_scales` input belongs to [GCV-13 A](../srcGCUnitInvariance/README.md).
It specifies length, speed and mass references for the same physical C2 fixture declared in SI.
The driver maps the inputs to NORM before AMPS initializes the unit system. The GCV-05
parameter files use the historical unit conventions above.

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
  length_conv = 100 and E_conv = 10⁶/c, where the Phase 2 WI-2 oracle independently declares
  `c = 29979245800 cm/s` and requires exact equality with the executable's printed `LightSpeed`.
  The pre-WI-2 campaigns used `c = 10²/√(ε₀,code μ₀,code)`. All trajectory and energy tolerances
  are unchanged. With these conversions:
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

## Phase 2 slab equilibrium planner

The [Phase 2 release closure plan](../../src/pic/gyro/PHASE2_GATE_COMPLETION_PROPOSAL.md#8-release-closure-after-development)
specifies the next full-mesh slab controls, reference budget and release
matrix. The 14,320-step dilute null runs reject the current candidate
for SLAB-EQ. Use the short pilots for development and retain the
whole-horizon qualification before GCV-10 G or formal GCV-12.

For a fixed-box spatial diagnostic, build the periodic S₂ fixture with
`BlockCells=64,4,4` in place of `32,2,2`. The physical grid becomes
128×8×8 at \(h=0.5\) with the same box and physical block boundaries.
Generate the 128 centre fields with `slab_eq_plan.py --cells-x 128` and
use `rho_e/h=0.12` to match the coarse physical radius at `0.06`.
`SLAB_EQ_GRID_FACTOR=2` checks the build configuration. The default
build and input still use the 64×4×4 fixture.

`SLAB_EQ_FOURIER_MODES` accepts whitespace-separated integer triples
for corner E seeds proportional to
\(E_{\rm ref}\epsilon(1,-1/2,1/4)\sum_m\cos(2\pi\sum_d m_d i_d/N_d)\).
Use equal and opposite amplitudes in the optional seed input with
identical fields, particles and numerical configuration. Keep an
unseeded run at the same settings. Use a field-trace stride giving
the same sample times across the timestep ladder.
`oracle/slab_grid_compare.py` checks the actual initial seed and
scores the normalized signed response, its even-in-amplitude control,
fixed-index amplitudes and the full transverse-sector spectrum.
Keeping the physical box fixed makes the same integer triple refer
to the same physical wavelength across grids. The x-Nyquist index
changes from 32 to 64. A matched-time growth test can distinguish
those two comparisons. Retain both in the diagnostic record.

### Isolated oblique seed and parallel load diagnostic

On the refined periodic grid, set `SLAB_EQ_FOURIER_MODES` to one
resolved triple. Use `SLAB_EQ_STREAM_LOAD=paired-beams` or `four-stream`.
The paired beams contain two identical copies of each velocity
\(\pm v_t\) at each transverse quiet-lattice site and x sample. The
four-stream case places the same four markers at the same positions
and gives them velocities \(\pm v_t/2,\pm\sqrt{7}\,v_t/2\). All four
have equal weights. Both cases have zero mean, second moment
\(v_t^2\), and the same \(\mu(X)\), density, and perpendicular pressure.
The extra streams provide a controlled change to the shape of the
parallel distribution. Their discrete stability must be measured.

`SLAB_EQ_MODAL_STRIDE` samples the production solve before its push.
It reports the complex corner Fourier coefficients of
\(E^{n+\theta}/E_{\rm ref}\), \(\widehat J\),
\(J^{n+\theta}=\widehat J+M E^{n+\theta}\) and the separate GC
streaming moment \(\sum_p q_p w_p v_{\parallel,p}^{n}\widehat
S_{\mathbf k}(X_p^{n+1/2})\) divided by the physical box volume.
The J coefficients use \(c_GB_{\rm ref,G}/(4\pi h_G)\) as the unit.
The modal timestamp is the integer transition \(n\). The electric
and solved current coefficients belong to its half step. The
particle streaming coefficient uses the deposit position and
pre-push scalar velocity. It excludes ion, drift and magnetization
currents. `SLAB_EQ_LOAD` records the actual weighted first and
second moments from the linked particles before the first push.

Compare isolated \((63,-3,3)\) and \((64,-3,3)\) at identical
\(|\Omega_e|\Delta t=2\) and physical duration. This tests the
near-edge mode from the unseeded spectrum and the exact x-Nyquist
mode in the same transverse sector. For each load and mode keep
the zero run and both signed pairs at the principal and half
amplitudes. Score with `oracle/slab_oblique_response.py`. Check the
even-in-seed term and agreement between amplitudes before
interpreting the odd response as linear. The joint field and
current records support a comparison of the coupled response.

Run `python3 oracle/slab_eq_plan.py --beta 0.05 --out slab.json` from
this directory to compute an independent one-dimensional candidate for
SLAB-EQ. Use the field reference \(B_0\) and a length unit equal to the
cell width. The profile has 64 cells along x and a pressure modulation
of 0.1. Each cell has two equal-density x samples at the quarter and
three-quarter positions. At each sample, co-located opposite parallel
velocities and uniform transverse lattices cancel the streaming current
and reduce the deposit to one dimension.

The oracle evaluates its own quadratic spline and its derivative. It
deposits the grad-B drift with corner CIC and the dipole moment with
centre S₂. It integrates \(D(B+4\pi m)=-4\pi S\) with the declared mean
magnetic flux. It checks periodic compatibility before integration and
preserves the loaded magnetic moments throughout iteration. A positive
invariant ball and the contraction bound in the Phase 2 derivations
are prerequisites for the planner to return a profile.

The `--beta` parameter selects a development candidate. For a linked
development run, configure `gc-uniform-oscillation-norm` with
`BlockCells=32,2,2`, `S2_CENTRE` and compiler flag
`-DAMPS_SLAB_EQ_FIXTURE`. The eight real blocks form the 64×4×4 torus.
Pass the beta and step count followed by the 64 `centre_field` values
from the planner JSON in `slab-eq.input`. The fixture uses cell width 1,
reference field 1/1024, nominal maximum perpendicular gyroradius 1/64
and `|Omega_ref| dt = 4`, all in NORM units. The parallel temperature
and density follow from the speed and declared perpendicular beta. The
solver and movers advance both species through `PIC::TimeStep`.
The SI build uses a reference field scaled by the proton mass, charge,
and vacuum light speed to preserve the same dimensionless cyclotron
rate. Set `BlockCells=32,2,2`, `S2_CENTRE` and
`-DAMPS_SLAB_EQ_FIXTURE` on the SI application input as well.

The `SLAB_EQ_STEP` records contain the step, maximum `|E|/(c_sim B_ref)`,
maximum change in `B/B_ref`, and maximum Ampère mismatch and source
in the integrated curl row divided by `B_ref`. These runs measure
the initial balance and subsequent evolution. Formal SLAB-EQ also
requires an a-priori round-off budget and the declared scale and
duration. GCV-12 additionally needs its independent full-orbit reference.

For the periodic assembly control, append `|Omega_ref| dt` and a seed
amplitude to `slab-eq.input`. A single corner receives the same electric
seed at every rank count. `SLAB_EQ_FIELD_TRACE=1` records every physical
field value, and `SLAB_EQ_REPLICA_TRACE=1` inspects the affected row and
its support across a y/z block edge. Compare both the electric and
mass-matrix RHS entries against the lower corner of the block that
owns each physical field sample.

A third optional value after the seed amplitude sets the maximum
perpendicular gyroradius in cell widths. The driver retains the
GCV-12 ordering $\rho_e/L\le0.01$, with $L=1/k_x$, and still computes
$T_\parallel=\bar p_\perp/n$. Pass the same radius to the independent
full-orbit launch planner with `--rho-over-h`. Select pressure and
cyclotron-step cases with `--beta` and `--omega-dt`. The default radius
is $1/64$ of a cell.

Run `python3 oracle/slab_eq_fo_load.py --out fo-launch.json` for the
independent initial-load check for GCV-12. Each four-phase ring uses
one random phase and equally spaced companions. Averaging perpendicular
velocity products over those phases exactly integrates the leading
magnetization contribution while positions remain in one CIC interval.
For `s=Omega dt/2`, the midpoint rotation attenuates the tangential
ring current by `1/(1+s²)` in uniform B and adds a radial term. The
planner reports the two components and the instantaneous pressure from
eight seeds in the prescribed nonuniform profile. A linked full-orbit
reference still needs to bound start-up transients and finite-step
errors over its actual averaging interval.

The same linked fixture accepts `SLAB_EQ_ORBIT_SEED` on one rank to
replace each GC electron with a four-phase ring of equal total weight
and use the ordinary Lapenta mover for both species. For the startup
control, append `0.05 0` to the unperturbed beta 0.05 profile and set
128 steps. Use seeds 0 through 7 in separate directories.
`SLAB_EQ_ORBIT_J` reports the transverse average of the x and y
components of the actually deposited \(\widehat J\) at the two saved
levels, in units of \(c B_0/(4\pi h)\). A full reference comparison
also needs the field-dependent term at the declared time level.

The longitudinal diagnostic uses the unperturbed beta 0.05 pressure
profile with the optional input line `4 9.0949470177292824e-13`. Run
`SLAB_EQ_PARALLEL_CONTROL=beams` and `cold` at one and four ranks with
`SLAB_EQ_FIELD_TRACE=1`. Both retain the same density and perpendicular
invariants. The first adds the declared opposite parallel streams, and
the second sets the initial parallel velocities to zero. The electric
seed is one axial Fourier mode. Run `oracle/slab_eq_parallel.py` on the
four result directories. The scorer reports the measured mode and the
independent continuum cold-beam roots. The two controls diagnose the
development load and do not freeze a replacement thermal distribution.

The independent NumPy tool `oracle/slab_parallel_screen.py` screens replacements
before the full linked slab test. It uses equal-weight Gaussian bins
represented by their conditional means, pairs the velocities, and
rescales them to preserve $T_\parallel/m_e$. Its continuous model
diagonalizes the cold-stream equations, including the cold ion stream.
Its separate finite-grid model advances perturbations with the
longitudinal `theta=1/2` step and recomputes the corner CIC weights as
each stream translates. A displacement perturbation changes the
deposited streaming current through the shape derivative. The screen
compares both axial modes, $kh=\pi/2$ and $kh=\pi$.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B test/srcGCUniformOscillation/oracle/slab_parallel_screen.py \
  NORM_SLAB_STDOUT --steps 14317 --streams 16 32 64 128 --out screen.json
```

At the original `beta=0.05` and $\rho_e/h=1/64$, the 128-stream load
gave peak linear amplification of 3.07 over the initial 128 steps, and
\(\log_{10}\) peak amplification of 251.88 over five reference ion
periods. These are reduced-model linear gains. Large values diagnose
the growth of an infinitesimal seed before nonlinear saturation. The
cold parallel control kept the field bounded and changes the temperature
required by the accepted slab card. The full test still requires a
thermal load with a supported round-off null bound on the linked
64×4×4 mesh and a full-orbit reference error at most 0.2% of the profile
amplitude.

Set `SLAB_EQ_PROFILE_TRACE=1` to record the transverse and time averages
over the final tenth of a linked run in `slab-profile.dat`. The
diagnostic samples each solved transition before either field advance
or the particle push. It evaluates
$J_c=\hat J_c+\sum_d M_{cd}E_d^{n+\theta}$ using the stored mass response
and the canonical owner value of the half-step field. The output has
$J_x$ and $J_y$ at $x=ih$ in units $c_G B_{\rm ref,G}/(4\pi h_G)$ and
$(B_z-B_{\rm ref})/B_{\rm ref}$ at $x=(i+1/2)h$. Exact ownership and
sample-count checks apply on every layout.

```sh
python3 -B test/srcGCUniformOscillation/oracle/slab_profiles.py RUN \
  --compare REFINED_RUN --out profile-comparison.json
```

The scorer compares both profiles with the analytical pressure-balance
profile. It reports time-step and gyrophase sensitivity against the
same physical-duration input. A short pilot can measure transient
and discretization sensitivity. GCV-12 scores the matched long runs.

### Corrected full-orbit startup and timing audit

The slab driver accepts `SLAB_EQ_ORBIT_LAUNCH=staggered` when
`SLAB_EQ_ORBIT_SEED` selects a full-orbit electron load. The archived
launch remains the default. The staggered option stores
\(x^{1/2}=r^0+\tfrac{\Delta t}{2}v^0\) using the initialized full
velocity. The Lapenta2017 update then gives
\(r^{n+1}=r^n+\Delta t(v^n+v^{n+1})/2\), where
\(r^n=x^{n+1/2}-\Delta t\,v^n/2\). In uniform \(B\), this is the exact
startup stagger for the discrete orbit. The prescribed slab orbit and
coupled timing tests evaluate its remaining error on the nonuniform
slab. Set `SLAB_EQ_ORBIT_PHASES` to 4, 8 or 16 to refine the ring phase
quadrature at fixed represented weight.

`SLAB_EQ_ORBIT_AUDIT=1` records the first solve current and the ensuing
pushes under their shared deposit key. `oracle/slab_timing_audit.py
current RECORDS` independently scatters \(q_p w_p \bar v_p\) using the
old-position CIC weights and checks the reconstructed current against
\(\hat J+M E^{n+\theta}\). The `launch ARCHIVED STAGGERED` command
compares signed profiles and the predicted midpoint launch term. Use
`SLAB_EQ_PROFILE_WINDOWS=windows.input` for predetermined development
windows. Each line gives a name and zero-based half-open start/end step
indices. The final-tenth profile remains the scoring input. Run the
prescribed-orbit and piecewise CIC oracles for independent timestep and
interpolation support. The CIC bound is conditional on the supplied
perturbation box. [Timing and null development runs](../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/)

For a magnetic timing diagnostic, use sampled field endpoints and
`oracle/slab_magnetic_average.py`. For the half-open window
\([a,b)\) of \(N=b-a\) steps the exact difference between the
trapezoidal and the stored left-endpoint average is
\((B^b-B^a)/(2N)\) at each centre. The sampled NORM
`TΩ=26` corrected-launch pair at steps 0.05 and 0.025 gives
a final-tenth magnetic refinement difference of \(3.05\times10^{-7}\)
of the analytic ripple before this diagnostic correction and
\(2.44\times10^{-9}\) after it. The scoring input still uses
its declared \(B^n\) samples. [Averaging decomposition](../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/B-averaging-final.json)

`oracle/gcv12_comparison.py` implements the proposed common-slab
profile envelope. It takes one GC run and two arguments for each
`--fo SEED RUN` option, with at least eight distinct seeds. The
`--contract` JSON declares `family_points`, `alpha`, `calibration`
and `seed_law_evidence`. The `current` and `magnetic` maps give
`fo_bias`, `gc_bias` and optional `model_allowance`, supplied
as a scalar or one value per profile sample in the O1 normalized units.
Choose `student-t` for an independently supported marginal Student
calibration or `bounded` with `seed_lower` and `seed_upper` in
the corresponding normalized profile units. The comparator checks the
existing O-6 ceiling separately and records development scores pending
the reviewed fixture and comparator.

## Phase 2 C2 thread preflight

The C2 preflight uses the frozen NORM v3 inputs with `n_steps=50`, the opt-in
S₂ magnetic pair and `AMPS_GCV22_FIXTURE` for deterministic particle exchange
ordering. Each MPI and thread layout runs twice. Compare `gcv05_diag.dat`,
`gcv05_gcv03.dat`, `gcv05_gcv03_v2.dat` and `gcv05_solver.dat` byte for byte
within each fixed layout. `TotalParticleEnergy` in `gcv05_diag.dat` also
checks the stability of the native worker's particle-energy reduction.

The [Phase 2 status](../../src/pic/gyro/STATUS.md) records the linked results.
The full GCV-22 card also requires the first-step cross-layout
deposit, solver and push comparisons with their independently derived
round-off bounds.

### GCV-22(a) C2 and thermal U repeats

Build the periodic S₂ driver with `AMPS_GCV22_FIXTURE` and
`AMPS_GCV10_PREFLIGHT`. The first macro selects deterministic particle
exchange ordering and rank-private diagnostics. The second enables
the fixed-seed U load and the read-only ECSIM observers. The U particle
states are keyed by their physical cell, lattice site, species and
seed. Use seed 100 and the archived GCV-10 thermal U level-0 data.
For C2 retain the frozen v3 solver tolerance. For U evaluate
\(\tau=\max(10^{-14},50\epsilon\lVert A\rVert_2\lVert A^{-1}b\rVert_2/
\lVert b\rVert_2)\) from the first archived U system, rounded upwards
to two significant digits. Both cases use 50 production time steps.

Run two rounds over the eight fixed layouts:

- MPI and native multithread builds at one and four ranks.
- MPI+OpenMP at one and four ranks with one and four OpenMP threads.

The four `gcv05*.dat` files are compared bytewise. Each rank also
records the actual solver rows and residual, both time levels of
magnetic field, the two electric field levels used by the push, the
deposited current and mass blocks, the separate magnetization current
and centre moment, and the start, midpoint and end marker states.
The checker verifies unique global trace keys and complete stage
populations. It compares exact hexadecimal record bytes after ordering
the marker records by their pre-step snapshot ID within each stage.
This ordering removes only the scheduling order of independent trace
writes. The raw traces are retained alongside the per-stage comparison
hashes.

For the first-step planner, run
`oracle/gcv22_first_step.py RUN_ROOT norm --out observed-stages.json`
with NumPy. It joins marker records within a run by the stored snapshot
ID and across runs by the initial species and quiet-lattice position.
It reports the separate deposit, field and push differences. The
midpoint electric difference is taken from the stored field, with
storage-rounding support required to compare the solver unknown.
The measured differences help diagnose the layout stages. The
GCV-22(b) acceptance uses independent forward bounds.

```sh
python3 -I test/srcGCUniformOscillation/gcv22_repeat.py sealed-builds new-output --unit norm
```

The build directory holds `norm-{mpi,native,hybrid}.amps` with their
same-name `.sha256` receipts and `norm-{C2,U}.params`. Use `--unit si`
with the equivalent `si-` inputs and binaries to repeat in SI.

The 2026-11-30 current-source campaign passed all 32 repeat pairs, or
64 linked runs and 3,200 time steps. All 80 pairs of rank traces matched
at the level of exact diagnostic values. Forty raw trace pairs had
different marker log write order that the per-step snapshot keys
resolved. Every true field residual stayed below the declared
tolerance for its case and unit system. The initial marker inputs
also matched bitwise across the eight layouts of each fixture.
[Linked builds, traces and scores](../../test_output/gc_pic/GCV-22/20261130T225852Z-owner-corner-repeat.ZrPNzt/summary.json)

The first attempt stopped in the four-rank trace adapter after the
field solve. The local block table omitted remote matrix columns. The
rebuild maps all allocated leaf and halo corners for diagnostics and
keeps field samples owner-only.
[Earlier adapter-error campaign](../../test_output/gc_pic/GCV-22/20261130T225508Z-current-repeat.9y68pk/norm-runs/summary.json)

The first-step arithmetic check recomputes \(b_A-A_Ax_B\) from stored
rows and obtains the same vector from the recorded residual of layout B
plus \(b_A-b_B-(A_A-A_B)x_B\). The largest normalized difference is
\(1.07\times10^{-15}\) within the forward-error bound for 81 terms
per row and the code-to-Gaussian conversion of the electric field.
The largest normalized cross residual is \(4.01\times10^{-14}\).
This check uses the measured changes in the assembled matrices and
right-hand sides. The formal GCV-22(b) acceptance still requires
independent deposition and push perturbation bounds.
[NORM cross residuals](../../test_output/gc_pic/GCV-22/20261130T225852Z-owner-corner-repeat.ZrPNzt/norm-runs/first-step-row-check.json) · [SI cross residuals](../../test_output/gc_pic/GCV-22/20261130T225852Z-owner-corner-repeat.ZrPNzt/si-runs/first-step-row-check.json)

### Phase 2 exact solve capture and layout-bound tools

For a periodic S₂ build with `AMPS_GCV10_PREFLIGHT`, set
`AMPS_PHASE2_SOLVE_TRACE=first` for one transition or `all` to capture
every transition. Enable `AMPS_GCV22_FIXTURE` for the C2/U MPI-layout
driver. The capture requires \(\theta=1/2\), `corrCoeff=0` and Gauss
correction disabled. Each rank writes `phase2-solve-rank-*.trace`.
Unsetting the environment variable leaves the existing traces and
solver calls in their usual paths.

The sidecar records \(A\hat x=b\) in Gaussian solver units. It reads the
returned \(\hat x\) from the buffer retained by `SolveControlled`.
`ProcessFinalSolution` reads that buffer to store
\(E^{n+\theta}=E^n+\hat x/E_{\rm conv}\). The sidecar uses the retained
binary64 values of \(\hat x\), \(b\) and the assembled coefficients
directly. Columns use wrapped physical corner IDs and vector component
indices. The first frame records the column layout and fixed curl term.
Each solve records the rounded full coefficient. Separate records
identify the completed deposit, assembly and half-step field
publication. `phase2_solve_certificate.py` streams the capture by
transition. It sums the dyadic products and compares the exact squared
norms \(\|b-A\hat x\|_2^2\) and \(\tau^2\|b\|_2^2\). A reference run
also gives \(b_A-A_A\hat x_B\) and the difference of the two raw
increments.

```sh
python3 -B test/srcGCUniformOscillation/oracle/phase2_solve_certificate.py MPI_NP4 \
  --reference MPI_NP1 --out residual-certificate.json
OPENBLAS_NUM_THREADS=1 python3 -B \
  test/srcGCUniformOscillation/oracle/gcv22_deposit_plan.py MPI_NP1 --out deposit-plan.json
OPENBLAS_NUM_THREADS=1 python3 -B \
  test/srcGCUniformOscillation/oracle/phase2_closeout_checks.py --captured-run MPI_NP1
```

The deposit planner uses long-double contributions from the sealed first
marker states. It reports cancellation scales, contribution counts, the
conditional reordering term and a Fourier condition estimate for the
quiet lattice. Use `--entries entries.npz` for the signed and absolute
contribution sums by physical key. The production term formation,
local/MPI reduction tree and rounding bounds still need support.
`gcv22_layout_budget.py MPI_NP1 MPI_NP4 --support support.json --out budget.json`
propagates the supplied independent upper bounds. Its JSON input has
`kappa`, `epsilon_A`, `epsilon_b`, `b_update_arithmetic`,
`midpoint_arithmetic`, `endpoint_arithmetic` and `parallel_arithmetic`.
The last four are absolute two-layout bounds in mover units. Use a field
2-norm for the magnetic update and per-marker maxima for the push
quantities. The output applies the first-step Faraday, CIC predictor and
transport bounds, so a supported arithmetic input is required before
using the output to freeze a limit.

The paired MPI capture trials completed at one and four ranks in NORM
and SI for C2 and U. All eight pairs retained byte-identical existing
diagnostics and legacy traces. All 35 captured solves met the declared
residual tolerances under exact evaluation. This includes all eight
layouts in each case and unit at step one and a three-step capture with
changing deposit keys. The largest first-step cross-layout raw-unknown
difference was \(3.98\times10^{-14}\) relative. These
results exercise the capture and certificate. Formal GCV-22(b) awaits
the independent reduction and propagation packet.
[Builds, paired runs and certificates](../../test_output/gc_pic/phase2-completion.NKMKxAab/)

## GCV-10 periodic energy-channel preflight

The optional `AMPS_GCV10_PREFLIGHT` build uses the existing C2 quiet start,
the production `PIC::TimeStep()`, and S₂ centre magnetic gathering. It
requires one MPI rank and θ = ½. Build the NORM and SI C2 inputs with
`_PIC_GC_BM_PAIR_MODE__S2_CENTRE_` and pass
`-compiler-option=-DAMPS_GCV10_PREFLIGHT` to `Config.pl`. Run the v3 C2
parameter files with 20 steps in separate directories for each unit system
and each polarization mode. The ordinary driver builds without the optional
macro retain their previous outputs.

The trace records the old electric snapshot and field-solver midpoint,
both magnetic time levels, deposited Ĵ and mass taps, the separate S₂
magnetization current, and the true residual on its physical corner row.
The first step also records the assembled vacuum matrix coefficients.
Marker records contain the actual production midpoint velocity supplied
by D24 and the paired start and end states. The pairing reuses the
existing C2 lattice witness. The oracle requires each start and end
record exactly once and the same represented weight in the pair.

Run `python3 oracle/gcv10_preflight.py RUN --out RUN/energy-result.json`
from this directory, or use the equivalent root-relative path. Supply
`RUN/exit_code` with the linked run's exit status. The independent
evaluator reconstructs periodic trilinear corner E, quadratic centre B
and its derivative, and the curl of the four averaged corner
differences. It compares the assembled vacuum matrix entry by entry
with $I+(\theta c\Delta t)^2 C_1^T C_1$. Field and particle energies
and work are expressed in Gaussian solver units. Field energy
differences are evaluated as $(x_1-x_0)\cdot(x_1+x_0)$. The work
from the inexact solve is
$-V\sum_c E_c^{n+\theta}\cdot r_c/(4\pi\theta)$
with $r=b-Ax$. The GC work uses $\overline V-v_{\rm pol}$ in both the
electric and mirror terms. POL keeps magnetic geometry fixed at the
deposit position. BET pairs the recorded magnetic moment current with
the field midpoint and the magnetic increment gathered at that point.
The closure uses the betatron, transport, and polarization remainders
of §8.1 of the [Phase 2 design](../../src/pic/gyro/PHASE2_DESIGN.md).

The preflight checks the channel residuals within $10^{-10}W^0$
and reports the cancellation-aware arithmetic support indicator using
the sums of term magnitudes. It also checks the work transfer implied
by Ĵ and M against the sum of the marker and magnetization work and
compares both reported production energies against the reconstructed
endpoint energies. The C2 field is spatially uniform in exact arithmetic.
This exercises the coupled bookkeeping, residual work, and vacuum stencil
without establishing the sensitivity of the channels to nonzero magnetic
work or the $\Delta t$ order for GCV-10 U, W, or G.

### Declared thermal U development fixture

The same opt-in build accepts `case U` with two keys.
`gcv10_thermal_seed` selects the unsigned counter seed.
`gcv10_temperature_factors <electron> <ion>` sets
$T_s=\mathrm{factor}_s\,\mu_{\rm C2}|B_0|$ in mover code units.
Use the C2 mesh, weights, and initial fields. In place of the C2 bulk
velocities, draw $v_{\parallel e}$ and each Cartesian ion component
with zero mean and variance $T_s/m_s$. Draw the electron gyro energy
$\mu|B_0|$ from the exponential law of mean $T_e$. Its uniform is
independent of those entering $v_{\parallel e}$. The quiet positions
and represented particle counts remain fixed.

The random counter key is the global cell index, sub-lattice
site and species. A SplitMix64 integer finalizer and four open uniform
variates per key give the initial samples. The uniform bin midpoints
range from $2^{-53}$ to $1-2^{-53}$. This limits the Gaussian radial
deviate to $\sqrt{106\log 2}$ times the thermal scale and the electron
gyro energy to $53\log 2$ times $T_e$, without a separately selected
velocity cutoff. The independent checker reproduces each initial draw
and records the load identity, the maximum loaded speeds, the magnetic
ordering and the maximum initial perpendicular gyroradius in cells.

Create candidates with `python3 oracle/gcv10_thermal_plan.py OUT norm
--levels 4` and `python3 oracle/gcv10_thermal_plan.py OUT si --levels 1`.
The plan records the parameters and retains their hashes before the
runs. This development campaign uses seed 100, temperature factors
`1 1`, polarization on, and a common duration of eight original
C2 steps in each unit system. NORM uses four successive time-step
halvings including the original step. The C2 base scale is specific
to its unit system. The two configurations need not represent one SI
physical plasma.

The trace retains the actual nonuniform fields and D24 midpoint
velocities. The original C2 summary diagnostics are still generated.
Score U through the energy trace. Record the signed sums of
$R_{\rm bet2}$, $R_{\rm tr}$, $R_{\rm pol\mu}$ and $R_{\rm polB}$,
and the maximum absolute partial sum of $R_{\rm tr}$.
For a smooth field history the convex magnetic norm remainder has
leading term $w\mu\,\Delta t^2|(I-bb^T)\partial_t B_h|^2/(2|B_h|)$
per step. Summing at fixed duration gives order one when the coefficient
is nonzero. For transport, the endpoint displacement differs from
$\Delta t\,\overline V$ by $O(\Delta t^2)$ under smooth, consistent field
levels and a well-conditioned response. The spatial gradient varies by
$O(\Delta t)$ between the old and new magnetic levels, and the path
Taylor remainder is $O(\Delta t^2)$. These give an $O(\Delta t)$ bound
for the cumulative transport remainder. An observed rate also depends
on loading and cancellation.

The campaign reports measured refinement without a formal order
criterion. Select additional declared loads with `--seed` and use
`--polarization off` for the control that excludes the polarization
energy. Use the same seed through the time-step ladder.

Pass `--polarization-defect` to `oracle/gcv10_preflight.py` to report
$S_{\rm pol}$. The oracle differentiates
$K_E=wm|P_bE|^2/(2|B|^2)$ with respect to the change of the magnetic
field at the fixed old marker position and to the spatial shift
$\Delta t\,\overline V$. It evaluates the shift with analytic
derivatives of the independent CIC and S₂ interpolants. Both terms
use $E^{n+1}$, the electric sample held fixed across the two energies
in $R_{\rm polB}$. The output lists the two signed contributions,
the subtracted remainder, and the number of start-to-end CIC cell
crossings. The crossings inform the order analysis because the CIC
gradient can jump at a cell face. The linked channel comparisons
still use the exact discrete energy identity. Formal GCV-10 requires
an independent prediction of the remainder orders and the coupled
wave fixture.

### Periodic direction-lag development witness

With the GCV-10 preflight configuration, pass both
`-DAMPS_GCV10_PREFLIGHT` and `-DAMPS_GCV10_DBDT_WITNESS` as C++ compiler
options and set `_PIC_GC_DBDT_MODE__LAGGED_`. Start from the NORM C2
parameter file with `B0 0.006 0 0`, `polarization on` and two timestep
levels. Use `dt 0.0625` with `n_steps 4`, and `dt 0.03125` with `n_steps 8`.
The periods and mesh remain those of C2. The optional fixture prepares
$E_y^0=0.005 B_0\sin(2\pi(x-x_{\rm min})/L)$ at periodic corners,
uniform $\mathbf B^0=B_0\hat{\mathbf x}$ at centres, and
$\mathbf B^{-1}=\mathbf B^0+c\Delta t C_1\mathbf E^0$ in solver units.
It commits the D34 startup velocity with the actual response at the
loaded particle position. Subsequent steps use `PIC::TimeStep()`.
Include `--direction-witness` when running `oracle/gcv10_preflight.py`
to require the coupled direction records.

The independent evaluator checks the initial history, recomputes the
tangent rate from the observed magnetic buffers, and reconstructs the
production moving current from each recorded velocity and the S₂
transpose and curl. It uses the separate intrinsic and moving corner
currents in the work ledger. The moving channel is

\[
R_{\partial b}=V_c\sum_a M_{v,a}\cdot(B_a^{n+1}-B_a^n)
-\Delta t\sum_p w_pm_p v_{\parallel,p}^n\dot b_p\cdot V_{{\rm gc},p}.
\]

Add this remainder once to the full closure. The intrinsic work is
compared separately, and the moving channel has a sign-sensitive
comparison between the centre magnetic increment and the corner electric
work. The fixture has $|\Omega_e|\Delta t\le0.684$ and a fundamental
wave number $k=2\pi/L$. At startup the dimensionless magnetic increment
is bounded by $2(0.005)\sin(\pi/8)\Delta t/h$ and the field direction
stays close to the x axis. The stored rate and moving corner current must
have detectable signal independent of the signed domain-summed work.
The usual GCV-10 channel and arithmetic limits apply here. Obliqueness,
the seeded thermal eigenmode, and order predictions remain part of the
formal W and W-db fixture design.

Both linked levels pass. The largest direction error times $\Delta t$ is
$6.51\times10^{-19}$ with signal above $10^{-4}$. The largest relative
moving-current difference is $1.61\times10^{-15}$. The absolute moving
corner work is detectable at $4.42\times10^{-11}W^0$, and its adjoint
work residual stays below $1.62\times10^{-26}W^0$. The full closure
residual is below $1.73\times10^{-21}W^0$. [Build inputs, logs and independent scores](../../test_output/gc_pic/GCV-10/w-db-preflight.Phu3OV)

The rebuild with canonical periodic RHS electric support repeats both
levels with byte-for-byte identical traces. [Updated periodic assembly results](../../test_output/gc_pic/GCV-10/w-db-post-periodic.hkcBi7)

### Independent thermal replay and diagonal R-mode development fixture

`oracle/gcv10_replay.py PARAMS --out replay.json` independently builds
the uniform periodic quiet load and advances the CIC response, S₂
magnetization, field solve, GC R1 transport and full-orbit ions. The
replay reports the signed remainder channels. The linked trace supplies
the separate production ledger. `oracle/gcv10_order_support.py` reads
the coarse-to-fine replay ladder, any linked observations and
independently supplied amplitude intervals. It applies the card's
order and planted-fault separation rules to those intervals. Point
predictions are retained with their undecidable support status until the
intervals are available. [Independent U campaign](../../test_output/gc_pic/phase2-gcv10-u-order.b6lqi7fy/)

Build with `AMPS_GCV10_WAVE` and `AMPS_GCV10_PREFLIGHT` for the
diagonal W candidate. W-db also uses the LAGGED magnetic-direction
build and `AMPS_GCV10_DBDT_WITNESS`. Initialize the discrete
right-hand circular eigenmode at lattice index \((1,1,1)\), parallel
to \(\mathbf B_0\). The initialization includes the accepted field
time levels and ion velocity components of the eigenmode. The
consistent mass uses the actual quiet-start gather times its adjoint
scatter at each marker site. The modal projection measures R and L
content against an independently seeded spectrum and, for warm runs,
can subtract a paired unseeded control. The independent energy ledger
continues to use the full fields and particle records.

```sh
oracle=test/srcGCUniformOscillation/oracle
python3 -B "$oracle/gcv10_wave.py" make NEW_W norm --case W --levels 4
python3 -B "$oracle/gcv10_replay.py" LINKED_W/gcv05.params --out replay.json
python3 -B "$oracle/gcv10_wave.py" project LINKED_W --control UNSEEDED_W \
  --replay replay.json --out modes.json
```

The W-db trace can record the committed GC transport at each actual
endpoint. The `--direction-witness --require-committed-transport`
energy-checker options require these records and reconstruct the
predictor position and polarization drift. In the NORM pilot, the
error in \(V_{\rm commit}=V_t-V_{\rm pol}\) was at most
\(1.30\times10^{-17}c\). A private linked build that retained polarization
produced a \(6.67\times10^{-4}c\) discrepancy. This stage diagnostic is
separate from the signed-work metrics used in the fixture freeze.

The warm diagonal fixture and its work-sensitivity bounds are in
development. [Wave runs and projections](../../test_output/gc_pic/gcv10-diagonal-wave-development/)

## Periodic application screen, Stage 0

The SW-1 adapter uses the NORM, periodic, S₂ production ECSIM path with
guiding-centre electrons and full-orbit protons. It executes
`PIC::TimeStep()` for every transition. The application deck selects the
adapter independently of the existing GCV-05, GCV-10 and slab drivers.
The first cases are the 45° moving wind and its matched rest load. Both
use the same seed, initial thermal draws, weights, field orientation,
physical box and timestep. The rest run sets the bulk velocity and the
motional field to zero.

The equivalent Gaussian calculation uses
$d_i=c_{\rm sim}=1$, $4\pi n q_i^2/m_i=1$,
$\Omega_i=q_iB_0/m_i=v_A/c_{\rm sim}$, and
$\mathbf E_0=-\mathbf U\times\mathbf B_0$.
The adapter sets the experimental electron mass to $m_i/100$ and reads
the represented deposit weights and production charge conversion.
It centres and whitens the ion draws in each cell to obtain the
specified pressure tensor. GC draws independently match the parallel
mean and variance and mean perpendicular energy $\langle\mu|B|\rangle$.
Co-located initial electron and ion draws cancel local charge through
the same production charge stencil. Their later charge separation is
measured. This paired-position load is part of the baseline definition.
Random versus low-discrepancy loading and higher marker counts are
separate comparisons.

The base mesh needs **16×16×8 cells per block** to obtain the requested
32×32×16 physical mesh on the $16\times 16\times 8\,d_i$ box. The
periodic mesh builder adds its own boundary blocks. A block setting of
8×8×4 produced a different mesh in the initial probe. The adapter
checks cell width, bounds and unique physical ownership before loading.
For a fine pilot build use 32×32×16 per block in a private deck and size
the per-rank particle buffer for the selected layout. Both levels hold
the physical box fixed.

Build in an isolated, installed AMPS tree with the site's MPI-matched
SWMF share library. Use the normal configuration and build commands.

```sh
./Config.pl -application=test/gc-application-screen-norm -spice-path=nospice
make -j8 amps
```

For the local machine, the build used the site variables
`EXTRALINKEROPTIONS=./share/lib/libSHARE.a` and
`EXTRALINKEROPTIONS_F=-lmpi++`. Scope those flags to the build site.
Regenerate the private build tree when changing source or block shape.

Run these commands from the AMPS root with a fresh campaign path and
the absolute path of the executable. Replace the paths before running.

```sh
oracle=test/srcGCUniformOscillation/oracle
/usr/bin/python3 -B "$oracle/test_application_screen.py" -v
/usr/bin/python3 -B "$oracle/application_screen.py" freeze "$campaign/frozen"
/usr/bin/python3 -B "$oracle/application_screen.py" run "$app_executable" \
  "$campaign/frozen/predictions.json" smoke-moving "$campaign/smoke-moving" --ranks 4
/usr/bin/python3 -B "$oracle/application_screen.py" run "$app_executable" \
  "$campaign/frozen/predictions.json" smoke-rest "$campaign/smoke-rest" --ranks 4
/usr/bin/python3 -B "$oracle/application_screen.py" score "$campaign/smoke-moving"
```

A handoff packet includes the directory written by `freeze`, with
hashes of the parameter files, predictions and scoring code. The run
wrapper accepts a site MPI launcher and records inputs, executable
hash, MPI layout, runtime and process status. For an exported tree
without Git metadata, pass the archived source revision with
`--revision`.

#### Full-periodic companion for the Stage 0 handoff

Use the same frozen packet and executable for the native and filtered
runs. For the local smoke and signed-wave suite freeze with `--steps 32
--wave-steps 8`. The `--full-periodic` run option copies the frozen
selector into the case directory and supplies it through AMPS `-input`.
Each smoke uses the original 45° load, four ranks and one thread per
rank. From the repository root, with a fresh campaign directory and
the variables defined above, run

```bash
for frame in moving rest; do
  /usr/bin/python3 -B "$oracle/application_screen.py" run "$app_executable" \
    "$campaign/frozen/predictions.json" "smoke-$frame" "$campaign/filtered-$frame" \
    --ranks 4 --full-periodic || break
  /usr/bin/python3 -B "$oracle/application_screen.py" score "$campaign/filtered-$frame" \
    --out "$campaign/filtered-$frame/result.json" || break
done
```

The score requires the startup and first-current checks, all 32
independent solve certificates, the installed operator, the reported
solver target and the RHS/work audit at each step. The result also
carries the ion flow, parallel and perpendicular temperatures, and
post-deposit GC margin of the sampled electron population. These
histories have no 32-step application-accuracy threshold. The raw
terminal fields preserve both integer magnetic levels for replay.
For a native diagnostic run, set `AMPS_SCREEN_GC_POPULATION=1` and
`AMPS_SCREEN_TERMINAL_FIELDS=1`. If it stops in the predictor, use

```bash
/usr/bin/python3 -B "$oracle/sw1_deposit_replay.py" "$campaign/native-moving-witness" \
  --predictor --out "$campaign/native-predictor-replay.json"
```

This replay differentiates the periodic quadratic spline at the
reported predictor position using the preceding integer-time magnetic
field. The deposit replay uses the new integer-time field. The
original nightly retains its native smoke row and its original gates.

#### Diagnosing electron parallel heating and the GC validity guard

Add `--intrinsic-moments` to an application-screen smoke launch to retain
the stored electron parallel-velocity distribution, parallel-force work
and the factors in the minimum guiding-centre Jacobian. Use the same
four-rank executable, seed, particle input and 32-step horizon for all
four comparisons. For example, after freezing a fresh packet as above,
run the native moving case and evaluate its diagnostic even if MPI exits
at the hard guard.

```sh
/usr/bin/python3 -B "$oracle/application_screen.py" run "$app_executable" \
  "$campaign/frozen/predictions.json" smoke-moving "$campaign/native-moving" \
  --ranks 4 --intrinsic-moments
/usr/bin/python3 -B "$oracle/sw1_intrinsic.py" "$campaign/native-moving" \
  --out "$campaign/native-moving/intrinsic.json"
```

Use `smoke-rest` for the paired control and add `--full-periodic` in
fresh directories for the two filtered cases. Keep the ordinary
`application_screen.py score` result for each run. The intrinsic scorer
reports the solver's runtime status and the diagnostic consistency status
separately. A reproduced guard stop gives a runtime ERROR.

At each completed state, each owning rank writes one row per physical
cell to `application-intrinsic-<rank>.dat`. Columns are the step, global
cell index, marker count, represented electron weight, mean stored
parallel velocity and weighted sum of squared deviations within the cell.
All quantities use the fixture's NORM units. The scorer verifies the
total variance against a second MPI reduction from individual markers.
The temperature in energy units is $m_e\,\mathrm{Var}(v_\parallel)$.
It separates into the weighted within-cell variance and the weighted
variance of cell mean velocities. This separates random spread at the
mesh scale from differences in bulk velocity among cells.

For each completed push, let $H=B^*/B^*_\parallel$ and $b=B/|B|$ at
the old particle position. The five recorded forces are
$q b\cdot E_0$, $q b\cdot(E^{n+\theta}-E_0)$,
$q(H-b)\cdot E^{n+\theta}$, $-\mu H\cdot\nabla |B|$ and
$-m v_\parallel^n H\cdot\dot b$. Here $E_0$ is the prescribed uniform
motional field and the last term is zero with direction history OFF.
For each force $F_j$ the observer records impulse $P_j=\sum w\Delta t F_j$
and work $Q_j=\sum w\Delta t F_j(\bar v_\parallel-u_0)$ about the
launch mean. With total weight $W$ and midpoint population mean $u_m$,
the contribution to the parallel temperature change is
$2[Q_j-(u_m-u_0)P_j]/W$. The scorer compares the summed impulses and
temperature changes with the independently stored particle states at
both ends of every step. Contributions have a sign and can cancel.

Deposit and predictor witnesses use their respective production fields.
They retain the location, $v_\parallel$, $|B|$ and torsion
$\tau=b\cdot\nabla\times b$ of the smallest sampled
$1+(m_e/q_e)v_\parallel\tau/|B|$ and record a terminal event before MPI
stops. Minima at successive steps can belong to different markers.

The assembled current diagnostic records $\widehat J$ and $J_\theta=\widehat J+M E^{n+\theta}$.
The first-push sum uses each
marker's represented weight and the production midpoint velocity,
matched to the solve by deposit generation. The periodic
magnetization curl contributes zero to this **volume integral**.
Each solve is also checked by an independent extended-precision
evaluation of $b-A\hat x$ on the assembled coefficients and returned
unknown. This audit exchanges the original unknowns in the solver's
halo order. It bounds row and norm rounding for the SW-1 range and
requires FE_TONEAREST and at least 64 long-double significand bits.
The production solver report is recorded separately. Field snapshots
contain background-subtracted corner E and centre B. The scorer
checks physical ownership and reports absolute high-pass RMS,
high-pass fraction when resolvable, and the largest near-Nyquist bin.
Gauss uses the average of the charge deposits bracketing each integer
field time after startup. Gauss correction stays disabled.

The independent parallel reference keeps the cold-electron GC Hall
and polarization response and the warm FO ion susceptibility. Its
Landau function uses the [Weideman rational approximation](https://epubs.siam.org/doi/10.1137/0731077),
checked against quadrature and the imaginary-axis closed form. It
produces the prospective right-hand rest mode and a field-aligned
drifting comparison. The wave seed uses the transverse continuum
polarization and a cold ion velocity phasor, so branch purity and
the effects of the thermal launch still need the signed-wave
calibration. The alias tool nominates bins using the periodic compact
curl, the CIC alias weights and the vacuum midpoint frequency. Its
output has no application stability verdict without a linked warm
branch comparison.

A startup/solve PASS applies to that run only. The scorer retains
short-run heating and drift, charge residual, spectra and signed
complex pole fits as development observations. The full-duration
classification, model uncertainty and ensemble power requirements
are in the application-screen plan.

### Stage 0 nightly regression

The nightly runner `gc-ecsim-stage0` reports to **PIC Field Solver
(GC + ECSIM)**. It uses a private NORM/S₂ build, the site's configured
MPI and SWMF share library, Python with NumPy, and four MPI ranks and
one OpenMP thread per rank for each linked run. It publishes one row
for the reference/scorer controls and one row per linked case or comparison.
The linked matrix has two 32-step SW-1 smoke cases (45° rest/moving) and
five 8-step aligned rest-frame wave cases (zero, both signs at full and
half amplitude). Each must reach its declared horizon and meet the
startup and independently evaluated solve bounds in the frozen case
packet.

The signed-wave row requires all five linked checks. It compares the
maximum even/odd and full/half response discrepancies to the
packet's existing $10^{-3}$ linearity limit. The physical fit and
zero-seed baseline are retained as diagnostics. Production aborts and
unusable traces are recorded as ERROR in the case receipt and FAILED
on the nightly page. The moving-smoke predictor failure is visible in
its own row. Full wave calibration, fixed-box mesh and timestep
comparisons, and the earlier slab replay remain separate campaigns.
Numerical tolerances of the existing Table and core tests are unchanged.

To list the configured command, or run it as an isolated nightly,
use the repository orchestrator.

```sh
utility/nightly/amps-nightly run --dry-run --only gc-ecsim-stage0
utility/nightly/amps-nightly run --no-upload --only gc-ecsim-stage0
```

For current uncommitted sources, build the private executable as
described above and run the same command adapter directly. The output
directory must be new and its parent must exist.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/run_application_nightly.py \
  "$app_executable" "$campaign/nightly" --launcher mpiexec
```

The adapter writes `results.jsonl`, the frozen packet, each run's
manifest and score, and MPI stdout/stderr. The nightly archives those
records. The per-rank field snapshots stay in the local output
directory. Earlier saved packets are paired with the scorer versions
whose SHA-256 hashes they contain.

The follow-up SW-1 study independently replayed the GC guard from
stored fields and tested mesh, timestep, MPI layout, parallel loading
and flow direction in the same periodic box. The resulting case
packets and raw spectra are available with the
[failure investigation](../../test_output/gc_pic/smoke-moving-investigation.1rYPbr3V/README.md).

### SW-1 stabilization development tests

The v6 stabilization packet adds a diagnostic adapter and an opt-in
combined filter. The existing `AS_PERIODIC_1` input and nightly gate
retain their defaults. The test driver enables the filter before the first
deposit only when `AMPS_SCREEN_SPATIAL_FILTER=combined`. Use the periodic
NORM, S₂, non-AVX CPU deck and an MPI-matched SWMF share library.
A test receipt records the executable hash and input hash.

- `oracle/sw1_baseline.py` runs the unfiltered direction and population
  discriminators and short paired filter screens. The wind is along grid
  \(x\) and the magnetic field angles are 0°, 45° and 90°. The marker
  scan keeps density and temperature fixed at 16, 64 and 256 markers
  per species per cell with seeds 101 and 102. Use a 3-million-slot
  buffer per rank for the 256-marker, four-rank base case. The count
  scan uses counter stride 8192 and the direction run uses the historical
  512 stride. The fit interval is frozen to full-step times 2 through 8
  and may be truncated by a hard guard. Each fit records its actual
  interval. Spectral excess from the selected bins can be negative, and
  the scorer reports that excess without a square-root growth fit.
- `AMPS_SW1_PRESCRIBED_INDUCTION=baseline` with an unseeded moving
  `AS_PERIODIC_1` packet executes `FS::UpdateB` with a prescribed
  midpoint electric field. The analytical per-mode matrix is the
  staggered, face-averaged curl symbol. It compares full-grid update
  error, discrete divergence, phase and amplitude. `SW1_GATHER`
  reports the signed motional force residual at equal time and at the
  mover's staggering, ordered ion-equal, ion-staggered,
  electron-equal, electron-staggered. For oblique modes the RMS is
  over four positions on each cell's diagonal.
- `oracle/sw1_closure.py` freezes, runs and scores `AS_PERIODIC_2`
  signed magnetic seeds and a shared zero seed. It retains the
  solver's raw midpoint electric field, the stored magnetic levels
  and velocity and magnetization current records. The reference
  shifts the measured rest-frame wave by
  \(P(t)=\exp[-i\mathbf k\cdot\mathbf U(t-t_0)]\) at every field time.
  The scorer verifies the translated Faraday identity, compares
  one full step with two half steps at the same endpoint, and reports
  complex motional gain and the nonmotional electric remainder. It
  compares actual filtered particle inputs and field-visible current
  to the analytic filter multiplier. At each sampled mode and step,
  the scorer also checks that the two independently projected mover
  midpoint velocity currents plus the unfiltered magnetization
  scatter equal the solver's current before the final transpose.
  In the combined arm it separately checks
  \(J_{\rm field}(k)=F(k)J_{\rm raw}(k)\).
  The multiplier is \(0.75\) for axial mode 8 on the base mesh.
  The independent residual replay
  uses the returned Gaussian increment, literal filter taps, deposited
  raw mass and assembled vacuum rows. The wrapped diagonal check
  contracts all nine entries at the periodic origin. These checks
  leave physical attribution open pending a supported finite-light-speed
  reference, loading uncertainty and temporal comparison.
- `AMPS_SCREEN_GC_POPULATION=1` reports the post-deposit marker
  minimum of \(B^*_\parallel/|B|\), the corresponding marker position,
  velocity, field strength and torsion, and threshold counts for
  \(v_c/v_{te}<4,5,6\) and
  \(B^*_\parallel/|B|\le0,0.1,0.5,0.9\). These are samples at the
  completed integer field level. Predictor visits, unsampled positions
  and production-size event probabilities require separate evidence.
- `AMPS_SCREEN_TERMINAL_FIELDS=1` captures the canonical field levels
  after `AfterNewE` and before the next particle deposit can fail. Use
  `AMPS_SW1_DEPOSIT_FAILURE_WITNESS=1` to emit the exact failed marker's
  geometry, torsion, ratio and buffer offsets. The replay reconstructs
  the S₂ field and its analytic gradient independently, including the
  periodic fold. The diagnostic leaves the typed guard in force.

Example local commands with `campaign` an existing output directory and
`app_executable` the matching periodic build.

```sh
export OPENBLAS_NUM_THREADS=1
oracle=test/srcGCUniformOscillation/oracle
/usr/bin/python3 -B "$oracle/sw1_baseline.py" "$campaign/direction" \
  --executable "$app_executable" --profile direction --ranks 4
/usr/bin/python3 -B "$oracle/sw1_baseline.py" "$campaign/counts" \
  --executable "$app_executable" --profile counts --ranks 4
/usr/bin/python3 -B "$oracle/sw1_baseline.py" "$campaign/filter-screen" \
  --executable "$app_executable" --profile screen --arm combined --angles 45 --horizon 16
/usr/bin/python3 -B "$oracle/sw1_closure.py" freeze "$campaign/closure" \
  --profile smoke --ranks 1 4 --arm combined
/usr/bin/python3 -B "$oracle/sw1_closure.py" run "$app_executable" "$campaign/closure"
/usr/bin/python3 -B "$oracle/sw1_closure.py" score "$campaign/closure" \
  --out "$campaign/closure-result.json"
```

The `quick` closure profile runs one wavelength and one polarization.
`smoke` adds the second polarization. Use `full` for all registered axial
and oblique modes and `--sensitivity` for the secondary electric and
half-amplitude seeds. The oblique panel records the initial Gauss defect
for the magnetic seed and paired motional E. Its physical reference
requires a supported charge initialization or an independently bounded
launch correction. The neutral axial cases retain the original Gauss
bound. Keep site-specific MPI commands and their receipts with any
cluster result.

The combined filter caps the production GMRES target at \(9\times10^{-13}\)
and honors tighter requests. The fixture records the realized target
from the solver report in `APP_SOLVE_TARGET` at each solve. The independent
residual acceptance stays at \(10^{-12}\). The version-2 closure packet
requires the target and both current witnesses. Archived earlier
closure packets retain their original scorer and dispositions.

The combined screen's `--audit-coupling` option adds a read-only check
of every right-hand-side row. It uses the production vacuum supports
and a direct, independent convolution for
\(F^T[\widehat J+M F E_G^n]\). It measures the discrepancy from a planted
unfiltered particle source on the same raw deposits. The same observer
compares \(\langle E_\theta,J_{\rm field}\rangle\) with
\(\langle F E_\theta,J_{\rm raw}\rangle\) and measures the negative
control that omits the current transpose. Both inner products include
the assembled magnetization current. The field-coupling work identity
has its own numerical bound. The full GC energy ledger additionally
requires particle terms and time-level field differences.

AMPS caches the generated source tree by input-deck modification time.
After changing canonical sources in a private configured tree, refresh
the generated tree through the normal configuration path. A fresh
timestamp on the private active input deck triggers regeneration.

### Interior-only matched-filter development runs

`oracle/sw1_baseline.py --profile screen --arm interior` protects the
three-cell outer band. `--arm interior-box` also protects a central box
of side \(d_i\) enlarged by that band. Both use the production GC and
full-orbit movers, deposit and solve. Compare to `--arm unfiltered` and
`--arm combined` with the same seed, grid, angle and duration. The old
single-mode closure scorer assumes a spatially invariant periodic filter.
Use `--audit-coupling` on a short guarded run to check the actual masked
RHS, solve residual, electric gather, midpoint current and work. The RHS audit requires that
commuting the electric filter through the magnetization curl gives a
resolvably wrong result. The independent solve limit remains \(10^{-12}\).

For a bounded wiring probe, use a private copy of the application deck
with `_PIC_BC__PERIODIC_MODE_` set to `_PIC_BC__PERIODIC_MODE_OFF_` and
rebuild through the normal configuration path. The driver sets static
Dirichlet fields and centres the particles in their outermost cell along
each normal, leaving room for a short push without an inflow reservoir.
Use `--step-scale .125 --horizon .25` for two steps. This is a test of the
filter with real outer constraints. The exclusion box exercises the mask
with no body-surface callback. Neither case qualifies absorbing-body or
reservoir physics.

### SW-1 flat filter seam

Run `oracle/sw1_baseline.py OUTPUT --executable AMPS --profile screen --arm seam-y --angles 45 --horizon 16 --ranks 4 --jobs 2 --audit-coupling` with the periodic NORM/S₂ application binary. The moving and rest decks have the same particle loading as the existing 45° screen. Both field lattices have one artificial filter cut across the periodic lower $y$ face. An independent extended-precision reference averages eligible vertices over each of the eight incident cubes. The field residual, right-hand side and work checks use that reference on the linked solve.

The stdout records `SW1_SEAM_MARGIN` contain step, kernel site, deposit generation, successful sample count, minimum $B^*_{\parallel}/|B|$, its three code coordinates and distance to the periodic cut in cells. The startup deposit has its own generation. `SW1_SEAM_IONS` gives the weight, weighted velocity sum and weighted squared-speed sum for each $y$ layer. `SW1_SEAM_PLANE` gives the integer-time mean perturbations in the three electric and three magnetic components on planes perpendicular to $x$ and $y$.

Use `oracle/sw1_seam.py PACKET` after placing the four same-binary campaigns in `PACKET/{unfiltered,combined,interior,seam-y}`. It checks the two original input hashes, the moving step-12 thresholds (0.20% speed loss, minimum GC margin 0.5), both 16-step endpoints and the $10^{-12}$ residual limit. The two spatial NPZ files contain weighted ion layer moments and complex Fourier coefficients indexed by integer step, axis (tangential $x$, normal $y$), mode and vector component. The normalized magnetic coefficients carry their centre offset. Long-wave phase advances in the summary use the phase of the vector cross power between successive samples of mode 1. The physical mesh is periodic throughout this experiment.

### Runtime/API filter verification

The application-screen build accepts `-input FILE` (alias `-i`) for a generic
AMPS filter document. The existing particle packet still controls seed, mesh,
field orientation, timestep and duration. Without a file or API selection
the screen uses native ECSIM. See the [library design and C++ startup](../../src/pic/ecsim/README.md#spatial-filter-library).

To repeat the four-rank y-seam moving/rest comparison from an AMPS checkout:

```bash
python3 -B test/srcGCUniformOscillation/oracle/sw1_baseline.py /tmp/new-sw1-seam \
  --executable ./amps --profile screen --arm seam-y --angles 45 --horizon 16 \
  --ranks 4 --jobs 2 --audit-coupling \
  --filter-input test/srcGCUniformOscillation/filters/flat-seam.in
```

For full periodic select `--arm combined` with `filters/full-periodic.in`.
The expected arm is passed to the scorer. The executable independently reads
the file and reports the installed selection. Omitting `--filter-input`
selects through the driver's C++ path. The cube-enumeration RHS, residual
and work oracle supports all three cut normals. The dedicated layer, phase
and GC-extrema observations belong to the y-normal SW-1 experiment.

The small library test compiles the production kernels and AMPS parser
with a standard C++17 compiler. It checks parser diagnostics, transactional
parsing, the periodic Fourier multiplier, the cosine modes of each cut,
three-component constant reproduction, adjointness and exact boundary rows.

```bash
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -Isrc/pic \
  src/pic/ecsim/filter_library.cpp test/srcGCUniformOscillation/oracle/test_filter_library.cpp \
  -o /tmp/amps-filter-test
/tmp/amps-filter-test
```

The GC+ECSIM nightly runs one step in the moving and rest frames for each
example file, checks the selected arm, and scores the independently replayed
linear solve, RHS and work. The existing unfiltered moving-smoke gate retains
its original inputs and bounds.

### Non-periodic bounded-body filter check

The linked check uses the existing two-step moving 45° SW-1 packet
(seed 101, 32 × 32 × 16 physical cells, 16 markers per species per cell
before removing body-interior pairs). The `gc-ecsim-bounded-body` nightly runner in the PIC Field Solver
(GC + ECSIM) family builds `test/gc-application-screen-bounded`. This deck
inherits the periodic SW-1 configuration and selects non-periodic transport.
Keep the internal sphere facility enabled.
From the repository root run

```bash
python3 test/srcGCUniformOscillation/oracle/test_bounded_body.py /path/to/amps /new/output/directory
```

The driver runs the same off-centre absorbing sphere on one and four MPI
ranks, followed by a four-rank empty box. The sphere straddles the grid's
block decomposition planes. Both species start in the plasma. The test
checks the radius at each callback, surviving positions, the per-species
identity `initial = surviving + absorbed`, nonzero collections by both
movers, and layout-independent counts. An independent row-by-row cube sum
uses the quadratic segment/sphere intersection to replay the RHS, full
particle mass response, prescribed electric columns and ordered
magnetization scatter. Every solve must meet the existing independent
$10^{-12}$ bound and the unchanged work checks. The wrong-order
magnetization scatter must exceed 100 times the RHS roundoff bound. Output
includes the inputs, per-rank-layout logs, executable hash and a JSON
summary. The standalone library check also tests an exterior-to-exterior
chord, exact tangency, a near miss and a protected solid site on each lattice.

### Table tests for the GC+ECSIM filter library

The two nightly Table rows compile one SW-1 executable per physical boundary
topology. Each executable selects its filter at startup with the usual
`-i FILE -case NAME` syntax. The shared `sw1-filter-cases.in` uses the AMPS
named-case overlay and includes the production filter blocks. The application
owns the `body` setting and registers the sphere before mesh initialization.
Each run reads the same two-step, 45° moving SW-1 particle packet with seed
101. Named active-filter cases automatically enable the existing C++ coupling
audits. The commands need an installed AMPS checkout with its matching SWMF
`share` and MPI tools. [Named inputs](filters/sw1-filter-cases.in) · [Shared particle packet](filters/application-screen.params)

| Make target | CLI cases | MPI layouts in the Table |
|---|---|---|
| `test_gc-filter-periodic` | `off`, `full-periodic`, `flat-seam` (normal along y) | Four ranks each |
| `test_gc-filter-bounded` | `off`, `bounded-empty`, `bounded-sphere`, `off-sphere` | Four ranks each, plus one rank for `bounded-sphere` |

Run both from the AMPS root, sequentially because configuration and compilation
use the checkout's shared build directory. Refresh the generated targets after
changing the Table or on an older installation.

```bash
PATH="$PWD:$PATH" ./Config.pl -test-blocks=2
make test_gc-filter-periodic TESTCOMPILEJOBS=8
make test_gc-filter-bounded TESTCOMPILEJOBS=8
```

The Table uses the standard compile, rundir, run and check stages. It retains
`amps.log` and the MPI exit status in each case directory. An empty
`test_gc-filter-periodic.diff` or `test_gc-filter-bounded.diff` indicates
success for its target. Override `TESTMPIRUN4` and `TESTMPIRUN1` for a site
launcher; their commands must start four and one rank respectively. For a
single selected case, the usual Table `OUTFILES` override also works, e.g.
`make test_gc-filter-bounded TESTgc-filter-boundedOUTFILES=bounded-sphere`.
The cross-layout comparison runs when both sphere layouts are selected.

To change only the filter after a build, start the executable in a fresh case
directory containing `application-screen.params`. For example, after the
bounded target above, run from the AMPS root:

```bash
(
  cd run_test_gc-filter-bounded
  mkdir -p manual-sphere/PT/plots
  cp application-screen.params manual-sphere/
  cd manual-sphere
  OMP_NUM_THREADS=1 mpiexec -n 4 ../amps -i ../sw1-filter-cases.in -case bounded-sphere
)
```

Use `-case bounded-empty` for the same filter without the sphere or
`-case off-sphere` for native ECSIM with the absorber. For the periodic
executable use the `run_test_gc-filter-periodic` directory and select
`-case full-periodic` or `-case flat-seam`. A named case supplies the
geometry itself. The single-block `-i filter.in` interface also remains
available. [Standalone runtime input](filters/bounded-body.in)

For each launch the check requires the expected production filter/axis
receipt, the configured body and rank count, completion of both steps and
two independent relative residual bounds at or below $10^{-12}$. For active
filters it requires the RHS and work witnesses on both steps and resolution
of the planted RHS error above 100 times the roundoff bound. In sphere
runs the fixture checks surface radius, surviving positions and exact
per-species particle balances, and the Table requires nonzero collections
by both movers. The one- and four-rank filtered sphere contact histories
must agree at each step. These checks use the existing numerical observers
and standard make, MPI, awk and diff. [Table checker](filters/check_case.awk)

### SW-1 upstream-heating experiment

The matched experiment starts from the same 45° periodic NORM deck, marker positions, ion velocities and electron temperatures in both frames. `--full-orbit` dispatches both species to Lapenta2017. `--gyrophase 1` changes only the full-orbit perpendicular draw. Each cell's full-orbit thermal covariance is verified, and integrated midpoint electric work is compared with the stored kinetic energy on every step. Electron parallel temperature uses the current local B at each sampled particle. Times in the freeze are integer steps, positions are staggered by half a step and the particle force uses the solved midpoint field.

A separate normal AMPS build configured with `-application=test/fo-application-screen-norm` compiles out the GC model. Use exactly the same basic deck and `--full-orbit` command for that executable. Compare it against the instrumented hybrid-capable binary using `oracle/sw1_orbit_equivalence.py HYBRID_RUN PURE_RUN RESULT.json`. The compile-disabled control writes common-state digests and local magnetic-direction velocity variances. A different MPI list order alone changes the strict traversal digest. Report the strict result and the independent field, unordered marker and temperature comparisons separately.

The optional `--quiet-cic` loader removes thermal velocity components along the eight CIC weight columns in every cell, then restores the prescribed temperature tensor. Each corner's residual thermal current is checked at launch. Particle positions, field equations, timestep and GC moment draws keep their baseline values. `--ppc 16|64|256` changes the count at fixed physical density. The short `loading-moving` and `loading-rest` decks use a common disjoint counter stride across counts. At 256 per species the base mesh has 8,388,608 markers in total; a four-rank run needs a build with a larger per-rank buffer. The campaign used 2,700,000 slots per rank.

For GC runs, `--intrinsic-moments --work-grid` records both the scalar particle forces and periodic grids on the native and full-periodic paths. Run the intrinsic scorer first. The grid scorer checks the CIC transpose, separates longitudinal, transverse, uniform and curl-null field work and reconstructs the work associated with the stored charge. The continuity scorer compares per-species charge with the production centre deposit, per-species velocity current plus curl(M) with the assembled current, and the two-push Gauss identity with solve residual and field-storage rounding. It reports mismatches with the stored charge alongside the independently accumulated physical-charge identity. The latter makes it possible to locate an owner/halo error. Each output uses exclusive creation. Keep different attempts in separate directories.

```sh
O=test/srcGCUniformOscillation/oracle
python3 -B "$O/application_screen.py" freeze frozen --steps 32 --wave-steps 8 --heating-study
python3 -B "$O/application_screen.py" run ./amps frozen/predictions.json smoke-moving moving --ranks 4 --intrinsic-moments --work-grid
python3 -B "$O/sw1_intrinsic.py" moving --out moving/intrinsic.json
python3 -B "$O/sw1_grid_work.py" moving --out moving/grid.json
python3 -B "$O/sw1_work_spectrum.py" moving moving/signed-modes.npz
python3 -B "$O/sw1_continuity.py" moving --out moving/continuity.json
```

The native moving case can exit on the hard GC Jacobian guard. The intrinsic and grid scorers preserve each completed step and report the runtime stop separately. The registered smoke still requires all 32 steps. [Repair experiment and literature](../../src/pic/gyro/SW1_HEATING_REPAIR_PROPOSAL.md)

### Periodic centre-charge regression

The registered SW-1 runner includes two-step moving runs on one and four MPI ranks. At every completed step the independent test scatters each species' signed, weighted charge onto the eight surrounding cell centres, wraps each index modulo the physical box and sums across ranks. It compares the resulting density cell by cell to ECSIM's `ComputeNetCharge`. The JSON records maximum errors for interior, face, edge and corner cells separately. The next check balances the two-push charge difference against the actual field update, including its solve residual and field-storage rounding. Both tests use the existing continuity scorer and its roundoff bounds.

Run `/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/run_application_nightly.py ./amps NEW_OUTPUT` with the periodic NORM application executable. The two case receipts are `NEW_OUTPUT/periodic-charge-{1,4}r/continuity.json`. The 32-step moving smoke has its own runtime result. A passing two-step charge test qualifies the measured deposit and field identity only.

### Full-orbit comoving-current regression

The periodic screen can exercise the production full-orbit Maxwell source by passing
`--full-orbit --comoving-current` to `oracle/application_screen.py run`. Both species
then use the production Lapenta2017 mover. The full-orbit nightly selects the current
via its public startup API and repeats the two-step moving 45-degree SW-1 case on
one and four ranks. It checks both species' parallel velocity variances, nonzero
signed current work at each step, the accumulated work, and the independent field
residual against the original solver limit. Reference work and temperatures come
from the separate replicated-grid calculation on the same seed and particle count.
Use a fresh output directory with the periodic `gc-application-screen-norm` executable.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B test/srcGCUniformOscillation/oracle/run_application_nightly.py \
    ./amps test_output/comoving-nightly --comoving-only --launcher mpiexec
```

The independent residual and current-work checks qualify distinct parts of the
numerical implementation. A passing short regression supplies no long-duration
physical heating bound. [Current and units](../../src/pic/ecsim/SETTINGS.md#optional-full-orbit-comoving-current)

### Prescribed current at the first occupied layer

Build `test/fo-application-screen-norm` in a private AMPS tree with the GNU/Open MPI toolchain. The thermal comoving nightly uses `test/gc-application-screen-norm`, whose observers record the first push and the independent solve residual. With that binary, run the
following commands from the AMPS repository root. Use a new output directory
for every campaign. Python requires NumPy and mpmath.

```bash
/usr/bin/python3 -B -m unittest discover -s test/srcGCUniformOscillation/oracle -p test_fo_sparse_current.py -v
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_sparse_current.py /path/to/private/amps test_output/fo-sparse-current-trial
```

The second command runs both MPI layouts. For a single arm, use an empty run
directory and invoke the full-orbit executable directly, for example

```bash
AMPS_SCREEN_CURRENT_ESTIMATOR=support-normalized mpiexec -n 4 /path/to/private/amps --fo-charge-advection taper moving 2
```

The last integer is the signed modulation in units of 1/128. The scorer pairs
opposite signs and compares the trial Maxwell current to charge transported
through the corner CIC shape along a prescribed cold orbit. The driver calls
the production mass/current deposit and current preparation once, then applies
the deposited 27-column mass stencil at the prescribed electric field. There
is no particle push or field solve in this experiment. `freeze.json` identifies
the binary, scorer and limits. `results.json` contains node, mode and edge
comparisons. Each launch keeps its own log, command and rank-owned corner
tables. Exit codes 0, 1 and 2 denote all checks passed, a measured failure, and
an infrastructure or fixture error, respectively. The strict estimator's typed
refusal on dry support is a separate control.

After the full sweep, run `/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/test_fo_sparse_current.py --audit-archive test_output/fo-sparse-current-trial` for the independent source reconstruction. It compares each taper sign, arm and layout with a direct particle rotation, gather and scatter, and deliberately substitutes the wrong motional field in the zero-filled mass response.

A fresh AMPS Morton partition on this box can place an entire x-line on one
rank. The fixture supplies load-balancing weights before block allocation.
The scorer counts actual changes of owner across x=16. A four-rank run with
zero such changes cannot qualify the halo at the edge.
[Fixture contracts and accepted transport budgets](../../src/pic/ecsim/FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#a2-test-cards-for-the-evaluator-and-three-linked-fixtures)

### Testing the advective current in the first Maxwell solve

Build the frozen `test/fo-application-screen-norm` input twice in separate
trees, once with NEW ECSIM RHS assembly and once with LEGACY. Run the scorer
from the source tree. It requires NumPy, mpmath, a working MPI launcher and
a fresh output directory per invocation.

```bash
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_sparse_current.py \
  /path/to/new/amps test_output/fo-advective-new --arms laboratory advective \
  --ranks 1 4 --assembly NEW --first-solve --rank-local-mesh-change
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_sparse_current.py \
  /path/to/legacy/amps test_output/fo-advective-legacy --arms laboratory advective \
  --ranks 1 4 --assembly LEGACY --first-solve --rank-local-mesh-change
```

The signed pairs measure the Fourier coefficient and the first occupied layer
against an independent time integral of corner-CIC charge transport. Neutral
shear exercises the residual smoothing term where it differs from the
laboratory current. The first-solve observer reads the actual linear-system
RHS after production assembly. The four-rank mesh control increments one
rank's topology counter without changing the physical mesh. Every rank must
rebuild its halo plan and reproduce the same source values. Scoring the first
solve leaves the two-push charge/work budget and long thermal tests as separate
experiments.
[Current selection and equations](../../src/pic/ecsim/SETTINGS.md#preserving-the-current-carried-by-a-drifting-charge)

The `ecsim-full-orbit-advective` nightly runs the signed taper and neutral
shear on one and four ranks in the field-solver GC+ECSIM family. It uses the
NEW, pure full-orbit application. The complete two-assembly sweep above
additionally covers both signed amplitudes, rest frames and isolated or
wide holes. To reproduce the nightly, use a fresh output directory.

```bash
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/run_application_nightly.py \
  /path/to/new/amps test_output/fo-advective-nightly --advective-only --launcher mpiexec
```

### Reproducing the full-orbit configuration guards

Use a private full-orbit build for each configuration. The following checks
exercise the parser, the matrix that the solver actually built, and the selected
particle dispatch. Every command needs a new results directory.

```bash
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/run_define_guards.py \
  /path/to/private/tree test_output/fo-defines /path/to/strict-build.log
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/run_solver_config_guards.py \
  /path/to/frozen/amps test_output/fo-config
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_guard_checks.py \
  lapenta81 /path/to/81-point/amps test_output/fo-guards-81 --ranks 1
```

For the matrix/mover check the build variants are `lapenta81`, `lapenta81half`,
`lapenta375`, `lapenta375half`, `boris` and `omitted`. The first four use
`MoverIntegratorMode=Lapenta2017`. Use the DEFAULT or YUXI stencil for 81 or
375 entries. Specify `GhostCells=2,2,2` for the 375-entry positive cases
because those rows address the second neighbour on each axis. Set the initial
`CorrectionFactorDivE` to 0 or, for the
`half` controls, 0.5. The two mover refusal decks specify Boris or omit the
mover line. The positive impulse test deliberately puts different fields in
the midpoint and background electric buffers and compares the pushed velocity
and deposited midpoint response with the analytical result. This distinguishes
the selected mover even in a uniform field.

The solver-configuration runner also starts four MPI processes in two
groups with different environment variables. On a laboratory-default
deck, legacy `AMPS_SCREEN_COMOVING_CURRENT=0` and explicit
`AMPS_SCREEN_CURRENT_ESTIMATOR=laboratory` must reach the same first
solve. Substituting `advective` on the second group must produce the
collective mode-disagreement diagnostic before any solve. The runner
keeps the command, process exit, diagnostic and first-solve receipt
for each case.
[Guard fixtures](fo_configuration_guards.h) · [Full-orbit study contract](../../src/pic/ecsim/FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#a4-proposed-interfaces-and-guard-cards)

### Full-orbit two-push current, Gauss and energy ledger

`--fo-current-ledger SHAPE FRAME LEVEL CONTROL` uses the NORM full-orbit
screen deck, the Appendix A.1 marker weights, a periodic 32×32×16 grid,
unit cell widths, c=1, θ=1/2 and Δt=1/4. Use full/taper, moving/rest,
level −2, 0 or 2 (ε=level/128), and axial. The separate full moving 2 work
control modulates y and adds a divergence-free transverse electric field.
Select laboratory or advective through `AMPS_SCREEN_CURRENT_ESTIMATOR`.
Run in a fresh directory on one or four ranks. The axis-aligned physical
fields are constant on planes, but the numerical witnesses use every
3-D owner cell and every matrix row, including periodic images.

The initial electric field inverts the actual axial corner-to-centre
difference for the direct-centre charge at X⁰=X½−UΔt/2. Both pushes run
through PIC::TimeStep. Three particle/field snapshots bracket
the two solves. The grid files hold the actual centre charge, integer E/B
and midpoint E. Separate marker records hold position, velocity, species,
block weight and individual correction. Solve records hold the actual
returned increment x, RHS b, extended-precision b−Ax and its rowwise
rounding allowance. Each rank creates its own binary64 files exclusively.

The independent checks reconstruct the deposited midpoint response and
the advective current from the saved particles and fields. For solve 2
the source-free Gauss identity uses half the charge difference across
both completed pushes. The linear residual contributes −div(r)/θ and
field storage contributes div(Eⁿ−Eⁿ⁻¹−xₙ/θ) for the solve advancing n−1 to n.
At θ=1/2, the signed work of the current modification is
−Δt Σ V Eθ·(J_Maxwell−J_lab). Check source omission and reversed work
sign against a resolvably nonzero control. Use the existing 1e−12
relative solve gate, exact zero for a zero RHS, and propagated roundoff
on the accounting identities. The signed edge and Fourier-mode physical
transport gates each require ≤1% error and reference uncertainty ≤0.2%.
An unresolved physical reference gives SKIPPED for those comparisons.

From the AMPS root, set `amps` to the private executable built with
`input/test/fo-application-screen-norm.input`. The default campaign runs
52 cases. The smoke option runs the neutral laboratory, charged advective
taper and four-rank transverse-work controls. Each command creates a fresh
evidence directory. Use the system Python with NumPy and SciPy.

```bash
amps=/absolute/path/to/private/amps
oracle=test/srcGCUniformOscillation/oracle
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 -B -m unittest discover -s "$oracle" -p test_fo_current_ledger.py -v
/usr/bin/python3 -B "$oracle/run_fo_current_ledger.py" --executable "$amps" --smoke test_output/fo-ledger-smoke
/usr/bin/python3 -B "$oracle/run_fo_current_ledger.py" --executable "$amps" test_output/fo-ledger-all
/usr/bin/python3 -B "$oracle/run_fo_current_ledger.py" --replay test_output/fo-ledger-all test_output/fo-ledger-replay
```

Each case saves its requested and observed solver configuration, two signed
work records, species kinetic-energy changes, fields, marker lists, returned
solve rows, and the field-visible current at every physical corner. The
four-rank taper requires an actual ownership change across the dry-plane
interface. Superseded outputs can be rescored without rerunning MPI.

For the **fixed-width sheet interpretation**, the independent reference solves
the one-dimensional, three-velocity Maxwell–Lorentz system in continuous time.
Each original marker sheet has a unit-integral triangular cloud of half-width
one original cell. The deposit and force gather both use its Fourier factor
sinc²(kh/2). Gauss’s law sets the initial longitudinal electric field. Ampère’s
and Faraday’s laws subsequently advance all components, including the spatial
mean. Integrating the cloud current at each original corner gives the average
current over each full field-step interval. Form the odd response from the
two signed launches. Score the worst vector error on either occupied edge
plane **before** transverse averaging, and score the complex fundamental mode
including its phase. Refining 32 through 256 Fourier modes and then 16 through
64 time subdivisions per AMPS step estimates the reference uncertainty.
These refinements keep the physical sheet width fixed. A continuum slab whose
density is constant inside each original cell is a different initial-value
problem. Specify the intended loading before using the reference for promotion.

```bash
mkdir test_output/fo-ledger-refs
for shape in full taper; do
  for frame in moving rest; do
    /usr/bin/python3 -B "$oracle/fo_ledger_sheet_reference.py" reference "$shape" "$frame" "test_output/fo-ledger-refs/$shape-$frame.json"
  done
done
/usr/bin/python3 -B "$oracle/fo_ledger_sheet_reference.py" campaign test_output/fo-ledger-refs test_output/fo-ledger-all test_output/fo-ledger-transport
```

The transport command exits 1 on a scored physical failure, 3 if its only
inconclusive results are unresolved comparisons, and 0 when every score
passes. It retains all signed-pair results. The first coupled campaign’s
raw histories, refinement changes and initial scorer verdicts are available
in the [campaign report](../../test_output/gc_pic/fo-coupled-ledger.6MJg2nUb/README.md).

### Fixed physical loading and independent grid and timestep sweeps

The qualification fixture samples a continuous cold density defined at
integer time zero. Its original piecewise-linear knots, species charges,
drift, observation planes and physical time windows stay fixed throughout.
Production CIC has its usual width of one *numerical* cell as the mesh
is refined. The independent continuum calculation uses cold species
continuity and momentum and includes Maxwell displacement current.
[Physical loading, equations, gates and study design](FO_LOADING_REFINEMENT.md)

A private build is required for each grid factor because AMPS includes
periodic image blocks when generating its octree. Generate the exact
input and strict manifest for each build. Supply the generated input at
`input/test/fo-application-screen-norm.input` inside the corresponding
private checkout containing the driver sources. Follow the normal NORM
full-orbit build recipe with that deck and the generated strict manifest.

```bash
oracle=test/srcGCUniformOscillation/oracle
export OPENBLAS_NUM_THREADS=1
mkdir test_output/fo-refinement
out=test_output/fo-refinement
for grid in 1 2 4; do
  /usr/bin/python3 -B "$oracle/run_fo_loading_refinement.py" deck input/test/fo-application-screen-norm.input "$out/deck-$grid" --grid "$grid"
done
/usr/bin/python3 -B -m unittest discover -s "$oracle" -p test_fo_loading_refinement.py -v
mkdir "$out/reference" "$out/runs"
for shape in full taper; do
  for frame in moving rest; do
    /usr/bin/python3 -B "$oracle/fo_continuum_reference.py" "$shape" "$frame" "$out/reference/$shape-$frame.json"
  done
done
for grid in 1 2 4; do
  /usr/bin/python3 -B "$oracle/run_fo_loading_refinement.py" run "/path/to/private/grid-$grid/amps" "$out/runs/grid-$grid" --grid "$grid"
done
/usr/bin/python3 -B "$oracle/run_fo_loading_refinement.py" score "$out/runs" "$out/reference" "$out/transport"
```

Each process writes its interval-averaged Maxwell current on original
x planes, indexed by its physical owner coordinates. The scorer requires
both complete signed runs, the requested solver configuration, an
independent returned-solve certificate and unique coverage. The result
arrays are ordered by the two physical quarter-time intervals, then by
local edge and complex fundamental. The finest moving taper has two
independent sensitivity controls for the number of axial quadrature
particles and the MPI layout.

The December 2026 campaign completed all 104 linked runs and independently
certified 608 field solves. The 1% physical limit was exceeded at the
finest sparse edge in both current arms. All full-support observables on
that mesh passed. The retained packet includes the original invalid-mesh
pilot, numerical reference histories, case manifests, rank-level interval
currents and signed-pair scores. [Results and refinement plot](../../test_output/gc_pic/fo-loading-refinement.fW9ohcFK/README.md)

### Signed current attribution at a sparse edge

Use the grid-factor-four executable built by the preceding recipe. The optional final
`--edge-attribution` argument to `--fo-loading-refinement` enables a read-only
particle-current scatter on both sides of the normal push. The runner executes
the four sign/frame combinations for each of the two current laws. Each linked
step records the midpoint particle current, the explicit correction actually
applied on that history, the independently measured Maxwell current, and their
roundoff enclosure. The existing quarter files and solve certificates are also
written. The independent continuum run evaluates the physical CIC convolution
at three cell widths. The earlier qualification packet supplies the original
point reference and the three spatial refinement runs. [Fixture, equations and acceptance](FO_EDGE_ATTRIBUTION.md)

From the AMPS root, with a new output directory and the fine executable in
`AMPS_FINE_BINARY`, run

```bash
oracle=test/srcGCUniformOscillation/oracle
archive=test_output/gc_pic/fo-loading-refinement.fW9ohcFK
out=$(mktemp -d "$PWD/test_output/gc_pic/fo-edge-attribution.XXXXXXXX")
mkdir "$out/reference"
for frame in rest moving; do
  /usr/bin/python3 "$oracle/fo_edge_attribution.py" reference "$frame" "$out/reference/$frame.json"
done
/usr/bin/python3 "$oracle/fo_edge_attribution.py" run "$AMPS_FINE_BINARY" "$out/runs" --jobs 2
/usr/bin/python3 "$oracle/fo_edge_attribution.py" score "$out/runs" "$out/reference" "$archive" "$out/result.json"
/usr/bin/python3 -m unittest discover -s "$oracle" -p test_fo_edge_attribution.py -v
```

The score command reports the attribution and the original physical verdicts
separately. The raw nine-column binary64 edge rows are ordered as physical x,
transverse cell indices y and z, Cartesian component, Maxwell current, native
particle midpoint current, explicit correction, enclosure and absolute closure
error. Each file belongs to one solve and MPI rank. The scoring script verifies
physical coverage before sorting. Its signed output vectors are ordered by
window, edge (15, 17), and Cartesian component.

Eight four-rank attribution runs completed 64 certified solves on 4 December
2026. The direct advective source accounted for the additional local current
error in the moving and rest cases. The original sparse-edge qualification
remains open. [Evidence and signed decomposition](../../test_output/gc_pic/fo-edge-attribution.4TSDXnKx/README.md)

### Full-orbit wind and finer cold-edge comparisons

The warm comparison uses the existing SW-1 production driver and frozen 32-step packets. It checks the realized current choice at the first field solve and requires identical initial field and particle fingerprints across estimators in each frame. Both species use the full-orbit Lapenta2017 mover. Temperatures from the velocity covariance about the global bulk flow are projected onto the launch magnetic axis. The separate local parallel diagnostic projects each marker onto its local field, so it can also include variation of the projected wind as the field changes direction. Independent integer-time particle and field energies include the background-field cross terms. [Test contract](FO_WIND_AND_FINE_EDGE.md)

From the AMPS root, set `AMPS_WIND_BINARY` to the linked NORM application-screen executable. The application driver must include its full-orbit observers. Use a fresh directory, and retain the original launcher associated with the prediction packets.

```bash
oracle=test/srcGCUniformOscillation/oracle
packets=test_output/gc_pic/production-comoving.uWccq95w
out=$(mktemp -d "$PWD/test_output/gc_pic/fo-wind-edge.XXXXXXXX")
/usr/bin/python3 "$oracle/fo_warm_comparison.py" run "$AMPS_WIND_BINARY" "$packets" "$out/warm" --revision "$(git rev-parse HEAD)" --jobs 1
/usr/bin/python3 "$oracle/fo_warm_comparison.py" score "$out/warm" "$out/warm-result.json"
```

For the cold-edge study, use separate private builds for every grid and domain. The deck generator accepts `--grid 4`, `8`, `16` or `32` and an optional `--tile`. The tile retains eight transverse cells per direction, physical cell width `1/grid`, and all three field and velocity components. Its shorter transverse period is appropriate for this translationally invariant cold loading. Build the generated deck with the normal instructions and strict manifest in the preceding refinement section. Pass the same geometry to the runner. `--controls` changes the timestep and marker quadrature independently. Executables built with 256 or more axial cells per block must report the first and repeated row-query control at the largest local axial index. Keep a signed one-rank pair for comparison with four ranks. For a cluster array, use the same arguments with `plan` to create the frozen group, then invoke `case BINARY PLAN_DIRECTORY INDEX --launcher srun` in each task (zero-based indices).

```bash
archive=test_output/gc_pic/fo-loading-refinement.fW9ohcFK
mkdir "$out/reference"
for frame in moving rest; do
  /usr/bin/python3 "$oracle/fo_edge_attribution.py" reference "$frame" "$out/reference/$frame.json" --widths 0.125 0.0625
done
/usr/bin/python3 "$oracle/run_fo_loading_refinement.py" deck input/test/fo-application-screen-norm.input "$out/deck-tile-16" --grid 16 --tile
# After building that deck, set AMPS_FINE_BINARY to its executable.
/usr/bin/python3 "$oracle/fo_fine_resolution.py" run "$AMPS_FINE_BINARY" "$out/cold" --grid 16 --geometry tile --ranks 4 --controls
/usr/bin/python3 "$oracle/fo_fine_resolution.py" run "$AMPS_FINE_BINARY" "$out/cold" --grid 16 --geometry tile --ranks 1
/usr/bin/python3 "$oracle/fo_fine_resolution.py" score "$out/cold" "$archive" "$out/cold-result.json"
```

The score retains the original continuum point and complex fundamental at the same physical planes and times in both domains. It compares the two signed trajectories corner by corner, propagates the numerical uncertainty in the reference, and reports missing full-box configurations separately. The full box contains `(32g)(8g)^2` physical corners at grid factor `g`; three allocated rows of 11,952 bytes per corner already require 280.125 GiB at `g=16` and 2,241 GiB at `g=32`. Allow additional memory for periodic images, particle storage and communication when sizing cluster jobs. [Campaign results](../../test_output/gc_pic/fo-priority1.u6V0r3z8/README.md)

The 7 December full-box return covers G=8 and 16. The returned G=8 runs used 200 GMRES iterations per call and G=16 used 30.
The current driver defaults to 30 iterations per call and permits three
restarts on all grids. To change either budget, pass `-i solver.in` after the
refinement arguments and set `max_iter_per_call` or `max_restarts` in its
`linear_solver: ecsim` block. An explicit `max_restarts = 0` allows only the
initial GMRES call. The iteration budget also inherits the build-deck default
when omitted from the runtime block.
The launcher allows six hours for a G=16 full box. [Runtime input example](../../src/pic/ecsim/SETTINGS.md#setting-the-gmres-iteration-budget)
Use the same `fo_fine_resolution.py score` command on the returned `results/cold`
directory and the original handoff containing `reference/`. The exit code
is 1 for this return. All trajectories completed at both sizes, but only
the G=8 moving configuration passed all spatial and quadrature checks.
[Independent re-score and build checks](../../test_output/gc_pic/p1-return-verify.9pC9h7vB/README.md)


To rerun the linked input regression, set `AMPS_FO_GRID1_BINARY` to the
absolute path of a default G=1 full-box executable and run
`/usr/bin/python3 -B -m unittest discover -s test/srcGCUniformOscillation/oracle -p test_fo_loading_refinement.py -v`.
The test checks the actual GMRES matvec count and residual on one and four ranks with the default budget and with a runtime cap of two.

### Smaller blocks for the full-box cold-edge fixture

The deck generator supports `--blocks-per-axis 4` and
`--blocks-per-axis 8` for the full box. The physical extent remains
32 × 8 × 8 and the cells remain cubic with width `1/G`. Only the numbers
of cells in each leaf change. For example, G=32 with eight blocks per axis
uses `BlockCells=128,32,32`. The driver checks the realized cell widths,
cell volumes, physical leaf count, and unique ownership. Its
`FO_REFINE_LAYOUT_V1` receipt gives each MPI rank's physical leaf count,
allocated leaves including replicas, local matrix rows, and peak process
RSS in KiB on Linux.

Pass the same `--blocks-per-axis` to `fo_fine_resolution.py plan` or
`run`. A split-layout plan can select a larger rank count and a recorded
`--timeout-seconds` for a resource pilot. The deck generator also accepts
`--particle-capacity` for explicitly sized per-rank marker storage on a
split layout. Use `--balanced-partition` in the G=32 pilot plan to give all
physical leaves equal weight and to record the physical-to-image cost.
The original full-box test requires its original layout
controls. The pilot establishes capacity and supplies measurements for a
separate layout comparison. See the [local layout contract](../../test_output/gc_pic/p1-block-layout.20261207/contract.md).

The December transfer archive contains the three pinned source snapshots, numerical references, frozen decks and build/array instructions. The unpack and build helpers verify source and input hashes. Use a fresh private directory per compiled grid. [Cluster instructions](../../test_output/gc_pic/fo-priority1.u6V0r3z8/CLUSTER.md) · [Transfer archive](../../test_output/gc_pic/fo-priority1.u6V0r3z8/cluster-handoff.tar.gz)

### Local full-orbit solver development

| Fixture | Measurement and reproduction instructions |
|---|---|
| Gauss charge differential | Temporarily displace the selected full-orbit species, re-deposit charge through ECSIM, and restore the markers. Compare the direct-centre response on the periodic mesh and next to a wall or sphere. [Inputs, equations and runner](FO_GAUSS_DEPOSIT.md) |
| Lagged magnetic diffusion | Compare one coupled vacuum step with an independent discrete Fourier solve. Check the signed magnetic work, including a positive-work case, in SI and NORM. [Inputs, equations and scorer](FO_MAGNETIC_DIFFUSION.md) |
| Warm-wind heating | Replay the beginning of the moving/rest wind pairs and measure species bulk energy, velocity spread and E/B field energy at the same time levels. [Attribution and replay instructions](FO_WIND_HEATING_ATTRIBUTION.md) |
| Step-2 spatial current | Replay both explicit currents on each incoming full-orbit wind state. Check the reconstructed current against the actual solver RHS and resolve the work of transported charge and magnetic rotation by Fourier mode on the returned midpoint field. [Test card and commands](FO_WIND_HEATING_ATTRIBUTION.md#step-2-source-on-common-particles-and-fields) |
| Fixed-density wind particle-count scan | Run 16, 64 and 256 markers per species per cell at one grid and timestep, with matched rest controls. Compare the second-step RMS charge and current at wavelengths of four cells or shorter with the electron and ion temperatures through step 32. The same card specifies the independent signed cold-charge control. [Inputs, scoring and commands](FO_WIND_HEATING_ATTRIBUTION.md#particle-count-comparison-at-fixed-physical-loading) |
| Current-preparation halo | Compare the field values at every owner and replica with and without retained packing storage, and measure MPI bytes by peer. [Linked workspace control](../srcGCCenterHalo/README.md) |

#### Related operator and timing controls

The [fixed 2:1 Maxwell operator witness](FO_AMR_MAXWELL_OPERATORS.md) uses
the one- and four-rank AMPS mesh receipts, then checks a candidate
prolongated curl offline. The [Gauss pilot](FO_GAUSS_PILOT.md#read-only-audit-of-the-refused-tangent-requests)
can capture the production tangent request and pre-displacement markers for
an independent range projection and re-deposit audit.

The standalone fixed-interface vacuum packet tracks normal and oblique
incidence on compatible edge/face fields with matched uniform controls.
The first campaign missed the 0.2% reflection-support limit. The finer
mesh pair and independently screened oblique packet passed the reflection
limits in all 16 comparisons. The fixed-timestep physical waveform
refinement criterion failed at both angles. [Wave setup, phase, divergence and energy results](FO_AMR_MAXWELL_OPERATORS.md#finer-meshes-and-separated-oblique-reflection)

Set `AMPS_SCREEN_PROFILE_STEP=1` on a fresh SW-1 run to record
`APP_PROFILE_SETUP_V1` and `APP_PROFILE_STEP_V1`. The timing bracket around
each regular `PIC::TimeStep()` includes the field update, particle push and
production exchanges. It excludes the surrounding diagnostic sampling.
Rank-local durations are reduced after the last step. Rank zero reports
the maximum for each step, so the comparison can see a slow rank even
when another rank writes the regular solver summary. Record setup and
the initial matrix-building step separately from steady steps. Run the
PMPI byte tracer in a separate pass. Its log writes add work to the MPI
collectives being timed. [Local timing control and cluster workflow](../../test_output/gc_pic/fo-local-closeout.trEm8O5A/handoff/README.md)
The [paired P4 scorer](FO_P4_TIMING.md) documents the frozen launch receipts,
numerical-equivalence checks, and speedup confidence bounds.

### Signed charge response in a warm moving plasma

Build the periodic NORM application screen with the full field and push observers (`test/gc-application-screen-norm`, section “Full-orbit wind and finer cold-edge comparisons”). Use the same executable for all 20 trajectories. In this test both ions and electrons use the full-orbit mover. The launcher creates a fresh SW-1 input packet and passes the signed density fraction separately from the magnetic-wave amplitude. Use a fresh output directory for each launch or score.

```bash
oracle=test/srcGCUniformOscillation/oracle
OUT=$(mktemp -d)
/usr/bin/python3 -B "$oracle/fo_signed_wind.py" launch "$AMPS_WIND_BINARY" "$OUT/runs" "$REVISION" --jobs 2
/usr/bin/python3 -B "$oracle/fo_signed_wind.py" score "$OUT/runs" "$OUT/analysis"
/usr/bin/python3 -B "$oracle/run_application_nightly.py" "$AMPS_COLD_BINARY" "$OUT/cold" --advective-only
```

The warm scorer returns 0 when all identities and physical limits pass, 1 for an evaluated thermal/drift failure, and 2 for missing or invalid run evidence. Inspect `analysis/summary.json` for the individual outcomes. Each per-trajectory NPZ retains complex amplitudes and species work. The four response NPZ files contain signed differences for each frame and current estimator. Integer fields, charge, kinetic energies and temperatures include step zero. Midpoint currents, electric fields and work start with solve 1. The mode convention is the cell-count-normalized Fourier transform with physical staggered coordinates, and the work is integrated over both conjugates and the whole box in NORM energy units. [Equations, quadrature and acceptance criteria](FO_SIGNED_WIND_RESPONSE.md)

### Work by wavelength in the unseeded full-orbit wind

Use the periodic, instrumented NORM executable described in “Signed charge response in a warm moving plasma”. The spectral experiment runs the signed spatial quadrature at charge level zero. Its own packet identifier, `AS_WIND_WORK_1`, additionally records the full three-dimensional midpoint grid on every step. The launcher selects full orbit for both species, 64 markers per species per cell, one thread per MPI rank and four ranks. Seed 101 covers moving/rest with advective/local-smoothed currents. Seed 203 repeats the moving estimator pair. The case directories, hashes, compiled executable identity and physical inputs are written before scoring.

```bash
oracle=test/srcGCUniformOscillation/oracle
out=$(mktemp -d)
baseline=test_output/gc_pic/fo-wind-response.ZTTuefaB/analysis/summary.json
/usr/bin/python3 -B "$oracle/fo_wind_spectral_work.py" launch "$AMPS_WIND_BINARY" "$out/runs" "$(git describe --always --dirty)" --jobs 2
/usr/bin/python3 -B "$oracle/fo_wind_spectral_work.py" score "$out/runs" "$baseline" "$out/analysis"
```

Provide the original seed-101 signed-wind summary (or its verified copy) for the matched baseline. Each raw `sw1-spectral-work.bin` starts with seven native uint32 words giving byte-order tag, version, columns, nx, ny, nz and steps. Each step then stores its uint32 index and 16 binary64 values per canonical corner, x fastest. Columns 0–2 hold total midpoint E, 3–5 native midpoint current, 6–8 the applied explicit current difference, 9–11 electron midpoint current, 12–14 ion midpoint current and 15 the field-owner count. Current density and energy are in Gaussian NORM. Owners supply unique fields. Particle contributions are reduced across ranks before writing. The observer writes about 64 MiB per case.

Each per-case analysis NPZ contains the full 32-step signed work spectrum indexed by (step, kz, ky, kx, channel), three band sums, and the bulk, velocity-spread, field and extra-source energy changes. Mode indices follow NumPy's unshifted FFT convention; opposite signed indices are both stored. Work channels are electron, ion, native, Maxwell and explicit change. The band ordering is uniform, longer wavelengths, and short (four cells or fewer on any axis). The uniform work includes the motional background. An additional array isolates the part of the uniform work supplied by that prescribed constant field. Use the sum of both species for particle work and the negative of the Maxwell channel for field work. The sign of the explicit change must be reversed to obtain the particle-plus-field energy increment. The scorer checks these meanings against independent production records. A physical failure on a fully scored matrix gives exit 1, incomplete evidence gives exit 2, and all physical and diagnostic checks passing gives exit 0. [Test card](FO_WIND_SPECTRAL_WORK.md)

### Separating local velocity spread from spatial variation in the SW-1 wind

The optional `--cell-energy` launcher selects the `AS_WIND_CELL_1` packet. Build the instrumented periodic NORM executable as for the spectral case. The launch, full-orbit mover, current estimator, consistent mass matrix, four-rank layout and spectral observer are identical to the parent case. The additional observer reads the particle list in each owned cell at launch and after exchange on steps 1–32. The bin is the particle's stored half-step position. The measured velocity has its integer time level. Run from the root of a build containing the observer, using new output directories.

```bash
oracle=test/srcGCUniformOscillation/oracle/fo_wind_spectral_work.py
signed=test_output/gc_pic/fo-wind-response.ZTTuefaB/analysis/summary.json
spectral=test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/analysis/summary.json
out=$(mktemp -d)
echo "Cell-energy results in $out"
/usr/bin/python3 -B "$oracle" launch "$PWD/amps" "$out/runs" "$(git describe --always --dirty)" --cell-energy --jobs 1
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$oracle" score "$out/runs" "$signed" "$out/analysis" --cell-reference "$spectral"
```

In addition to the spectral output, each run writes `sw1-cell-energy.bin` (about 62 MiB). Its seven native uint32 header words are the endian tag, version 2, 15 columns, nx, ny, nz and 33 states. A numbered uint32 precedes each cell grid. In x-fastest cell order, the first seven doubles describe electrons and the next seven describe ions. Each species records marker count, represented mass, its three mean velocity components and the two mass-weighted centered squared-velocity sums. The basis is the fixed launch field, y and their cross product. The two transverse components share one centered sum. The last double records the physical cell-owner count. Empty cells have zero moments, and exactly one owner. The reduction and output are diagnostic costs paid only by this packet.

Read `energy[state,species,term,direction]` in each `*-cells.npz`. The three terms are whole-box mean-flow energy, the kinetic energy of cell means relative to that flow, and particle kinetic energy relative to those cell means. Directions are parallel and summed perpendicular. Each entry has Gaussian NORM energy units; `change` is relative to launch. The species order is electron, ion. `cell_contrasts` in the summary reports moving or rest advective minus local-smoothed changes at matched states. In its `final` array the last direction is their sum; `onset=-1` means the difference stayed within numerical resolution. In each case, `cell_temperature_contributions_pp[species,between_or_within,direction]` gives the two contributions to the fixed-axis temperature change in percentage points of the launch spread. Their sum is the reported temperature change. The paired fraction uses the signed difference in globally centered energy, with a null value when the denominator is unresolved. The temperature and drift gates and exit codes are the same as for the parent matrix. [Frozen cell-energy test and acceptance](FO_WIND_CELL_ENERGY.md)

### Full-orbit force and sparse-current experiment

Use the instrumented periodic NORM wind executable for the warm cases and the `h=1/4` transverse-tile NORM executable for the cold cases. These are different build geometries. For each command supply a fresh output directory. The cold reference directory must contain the independent continuum `taper-moving.json` and `taper-rest.json` from the loading-refinement campaign. The wind reference is the six-case cell-energy `analysis/summary.json`. Execute from the AMPS root with one OpenMP and one BLAS thread per rank.

```sh
oracle=test/srcGCUniformOscillation/oracle
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B "$oracle/fo_push_current.py" wind "$wind_binary" "$runs" "$build_revision" --jobs 2
python3 -B "$oracle/fo_push_current.py" score-wind "$runs" "$cell_reference" "$analysis"
python3 -B "$oracle/fo_push_current.py" cold "$tile_binary" "$cold_output" "$continuum_reference" --jobs 2
c++ -O2 -std=c++17 "$oracle/test_solenoidal_current.cpp" -o /tmp/amps-current-symbol
/tmp/amps-current-symbol
python3 -B -m unittest discover -s "$oracle" -p 'test*.py'
```

The force hook is available in the host build with GC diagnostics compiled in. Select full-orbit runtime treatment for both species in this experiment. The nine wind cases share the original 64 markers per species per cell, four ranks, time interval and independent field residual certificate. The inputs select the advective, local-smoothed and experimental solenoidal current for moving seeds 101/203 and rest seed 101. Each per-case `*-push.npy` contains signed NORM energy increments indexed by completed push (1–32), species (electron, ion), term (electric, magnetic, regrouping) and direction (parallel, transverse sum). `sw1-push-energy.bin` is the native-endian, seven-word version-3 stream, with a per-frame integer step and one 45-double row per physical cell. Each species contributes a 22-double source-cohort record. The last column must contain one owner. The independently measured destination moments and spectral work are in the existing cell and spectral files.

The scorer verifies the identity on each species and projection, the warm starting-state moments and physical receipts inherited from its parent tests, and the six original terminal outcomes. The paired cold runs score each edge and the complex fundamental in both time windows, including continuum reference uncertainty. Exit status 1 denotes a completed physical comparison with an unmet limit. Status 2 denotes inconsistent or incomplete evidence. [Frozen test card](FO_PUSH_CURRENT.md) · [Numerical settings and interpretation](../../src/pic/ecsim/SETTINGS.md#solenoidal-full-orbit-current-experiment)

### Exact midpoint magnetic diffusion

Use the NORM full-orbit deck `input/test/fo-application-screen-norm.input`.
Run in fresh directories with an absolute executable path, one OpenMP
thread per rank, and the same binary on both layouts. The scorer reads
the production owner fields and solves the independent six-component
Fourier system. Its exit codes are 0 for PASS, 1 for FAIL and 2 for ERROR.
For example, from the AMPS root with `binary` and a new `out` set to
absolute paths:

```bash
oracle="$PWD/test/srcGCUniformOscillation/oracle"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for ranks in 1 4; do
  for case in off gain midpoint-zero midpoint-gain midpoint-constant midpoint-null midpoint-mixed midpoint-history midpoint-loaded; do
    run="$out/$ranks-$case"
    mkdir -p "$run"
    (cd "$run" && mpiexec -n "$ranks" "$binary" --fo-magnetic-diffusion "$case" >run.log 2>&1) || exit 2
    if [[ $case == midpoint-* ]]; then
      python3 -B "$oracle/fo_midpoint_diffusion.py" "$run" "${case#midpoint-}" "$ranks" --native "$out/$ranks-off" || exit $?
    else
      python3 -B "$oracle/fo_magnetic_diffusion.py" "$run" "$case" "$ranks" NORM || exit $?
    fi
  done
done
```

The loaded case deposits one stationary ion/electron pair per cell in a
guide field. Its consistent mass tensor and the electromagnetic curl
operator do not commute. The history case advances two vacuum steps.
[Fixtures, tolerances and failure controls](FO_MAGNETIC_DIFFUSION.md) · [Production equations and configuration](../../src/pic/ecsim/MAGNETIC_DIFFUSION.md)


### Paired transported front and resolved plasma wave

Use `--fo-front-wave front|wave off|midpoint|minmod gridFactor timeFactor` on the full-orbit NORM deck. The launch tool crosses diffusion, grid and timestep while keeping the physical front width, wavelength and observation times fixed. It records the two fields, both species' velocities and signed diffusion work. The front is a freely transported Maxwell characteristic. The wave is a cold parallel Alfvén-branch mode evolved for three periods. [Build, run and score the pairs](FO_FRONT_WAVE.md)

The launcher defaults to one rank per case. To reproduce the four-rank comparison, pass the count explicitly and use a fresh output directory.

```sh
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_front_wave.py run \
  /path/to/grid1/amps /path/to/grid2/amps /path/to/new-mpi4-results --ranks 4 --jobs 2
```

The front/wave launcher also accepts `--candidate-input` to exercise the general AMPS block parser, and the paired verification includes an independent selective-midpoint experiment on compressive and rotational fronts. [Commands, gates and evidence](FO_FRONT_WAVE.md#adoption-regression-and-selective-midpoint-reference)

### Constrained periodic Gauss solve

The full-orbit executable supports `--fo-gauss-projection CASE electron|ion` on
the periodic 8³ NORM fixture. It solves for the displacement supplied by the
selected species, checks whether all owners can apply it, then measures both
time-centred residuals from a new production charge deposit. The companion
scorer compares the displacement to a dense pseudoinverse, the deposited charge
to independent periodic hats, and the physical results across MPI layouts.
[Cases, builds, acceptance bounds and commands](FO_GAUSS_PROJECTION.md)

### Bounded sphere and charge-correction runs

Use the bounded NORM full-orbit deck for the spherical absorber and ambipolar
collection inputs. The two policies run through the physical host mover.
The prescribed-impact controls distinguish collection, reflection, transfer
across MPI owners, and the checkpointed per-cell admission budget.
[Policy switches, input files, commands and acceptance criteria](FO_SPHERE_PARTICLES.md) · [Permittivity parser and solver support](FO_SPHERE_MATERIAL.md)

The impact fixture has zero prescribed fields. It sends eight markers in
six sweeps to two surface cells on a stationary sphere. The input file
selects the production particle policy. The positional argument selects
the expected answer independently. From the repository root, set
`AMPS_BIN` to the absolute path of the bounded full-orbit executable
built with the settings in the policy test card. Run in fresh directories
so the two layouts and policies retain separate logs and mesh products.

```sh
(
set -eu
: "${AMPS_BIN:?Set AMPS_BIN to the absolute path of the bounded full-orbit executable}"
repo=$(pwd)
out=$(mktemp -d)
echo "Sphere test logs: $out"
export OMP_NUM_THREADS=1
export AMPS_SCREEN_CURRENT_ESTIMATOR=laboratory
for policy in absorb ambipolar; do
  for ranks in 1 4; do
    run="$out/$policy-$ranks"
    mkdir -p "$run/PT/plots"
    (cd "$run" && mpiexec -n "$ranks" "$AMPS_BIN" --fo-sphere-particles "$policy" \
      -i "$repo/test/srcGCUniformOscillation/sphere/$policy.in") >"$run/run.log" 2>&1
    grep -E "^FO_SPHERE_PARTICLES_V1 policy=$policy ranks=$ranks .* PASS$" "$run/run.log"
  done
done
)
```

| What to inspect | Numerical check and its interpretation |
|---|---|
| Particle outcome | Absorption collects eight. Ambipolar collects three positive markers and one negative marker and reflects four. Two positive markers compete for the same cell. On four ranks they must originate on different owners. The counts check the serialized threshold; either identical positive marker can win. |
| Charge location | The oracle puts the entire accepted charge in the contacted Cartesian cell for the admission budget. It separately evaluates the centre-CIC weights of the contact for the insulating density. Its unit-volume NORM cells make the integrated densities numerically equal to charge. Each centre is compared individually so a deposit into the wrong cell fails even if the global sum closes. |
| Reflection and transfer | The separate reflection fixture compares the velocity and remaining drift to an analytic trajectory at axial and oblique contacts. Its uniform-electric-field case detects a second Lorentz kick. Its unequal-block-weight case follows the survivor through a second push and checks the weight on its physical owner. [Reflection tests](FO_SPHERE_REFLECTION.md) |
| Restart | A positive impact, an empty step, then a negative impact in the same cell distinguish restored history from a budget reset to zero. The split run saves after the first completed step. A reset would reflect the final negative marker. [Policy restart](FO_SPHERE_PARTICLES.md) |
| Electric response | The closed-volume test independently integrates normal electric flux on six faces and compares it with the enclosed mobile plus retained charge. The recorded fine-grid transient discrepancy reached 9.38% of one represented incident charge. A correct impact count or charge integral alone cannot establish surface-field or physical collection accuracy. [Maxwell test and normalization](FO_BODY_CHARGE.md) · [Recorded results](../../src/pic/gyro/STATUS.md#bounded-full-orbit-charge-correction-and-sphere-controls) |

For the constrained Gauss work package use
`--fo-gauss-transaction` on the periodic build,
`--fo-gauss-relocation` on the corresponding topology and
`--fo-body-charge` on the bounded build. The periodic pilot independently
varies timestep and mesh spacing. [Transaction](FO_GAUSS_PROJECTION.md) · [Relocation and calibrated admission](FO_GAUSS_RELOCATION.md) · [Impact and field ledger](FO_BODY_CHARGE.md) · [Exposure pilot](FO_GAUSS_PILOT.md) · [Standalone restart](FO_ECSIM_RESTART.md)

The fixed-trajectory transport test uses the same closed measurement surface
with a single live marker in prescribed zero fields. It compares the production
enclosed charge and face current at every step with the analytic straight
orbit. Its two-push ledger separates spatial interpolation and current time
sampling, with independent mesh and timestep pairs. [Test card, equations and commands](FO_FIXED_TRANSPORT.md)

### Bounded full-orbit cell continuity

The `--fo-cell-continuity` driver and its independent scorer record signed charge transport at each physical cell and face. The coupled sphere and empty-box runs use the regular field solve and particle sweep. Prescribed orbits independently exercise charge shape, wall support, sphere contact and MPI ownership. The campaign includes recording-on/off pairs and known corruptions of the numerical ledger. [Configuration, equations, result fields and replay commands](FO_CELL_CONTINUITY.md)

### Full-orbit face-current development fixtures

Run `--fo-face-orbit` for a prescribed straight path or a closed gyration. Run `--fo-charge-cloud` to compare the same particle loading with the native laboratory solve and a diagnostic field projection. Periodic and pinned geometries have separate input decks. Numerical scoring uses the recorded owner fields, signed sphere contacts and both position and velocity time levels. The single-leg S1 reference solves the coupled particle and Maxwell equations in a periodic 1D3V problem. [Inputs, equations and launch commands](FO_FACE_ORBITS_AND_CLOUD.md) · [Direct-centre trajectory ledger](FO_CELL_CONTINUITY.md) · [Current-space analysis](fo_current_space.md) · [S1 results and test contract](fo_s1_midpoint.md)
