# ECSIM field solver: units and the particle-moment deposit

This note documents the units used inside the AMPS implementation of the
energy-conserving semi-implicit method (ECSIM, Lapenta 2017,
J. Comput. Phys. 334, 349) and the contract of
`PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell`. `ProcessCell`
deposits the particle current and the implicit mass matrix. The main source
is `src/pic/pic_field_solver_ecsim.cpp`; the stencil and RHS operators live in
this directory.

The design review of the guiding-centre (GC) coupling is in
`src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`. That document defines
the finding labels F1–F14 used below.

## 1. Discrete system (θ-scheme, default θ = ½)

The field equations are solved in Gaussian form. With E on cell corners and B
at cell centres (the default `_PIC_FIELD_SOLVER_B_MODE_`):

```
E^{n+θ} − E^n = θΔt [ c ∇_h×B^{n+θ} − 4π J̄ ],     B^{n+θ} = B^n − θΔt c ∇_h×E^{n+θ}
J̄_i = Ĵ_i + Σ_j M_ij E_j^{n+θ}
Ĵ_i  = (1/V) Σ_p q_p α_p v_p^n W_i(x_p)
M_ij = (1/V) Σ_p (q_p² Δt / (2 m_p)) α_p W_i(x_p) W_j(x_p)        (3×3 block, 27 neighbours)
α_p  = (I − β_p [b̂]× + β_p² b̂ b̂ᵀ) / (1 + β_p²) = (I + β_p [b̂]×)^{-1},   β_p = q_p Δt |B_p| / (2 m_p c)
```

Here `[b̂]× v = b̂ × v` and β carries the sign of q. α is the exact inverse
of the implicit Lorentz rotation in `v̄ = v' + β v̄ × b̂`, where
`v' = v^n + (qΔt/2m) E`.

- `W_i` is the CIC (trilinear) weight of corner `i`.
- `B_p` is the cell-centred B interpolated to the particle.
- In code, α is assembled component-wise from `P = −(qΔt/2m) B/c` and
  `BB = (qΔt/2m)² B Bᵀ/c²`.
- The unknown solved by GMRES is the increment `ΔE = E^{n+θ} − E^n`. The
  left-hand side is `I + (θcΔt)² ∇×∇× + 4πθΔt M`.
- Faraday's law then gives `B^{n+1} = B^n − cΔt ∇_h×E^{n+θ}`.

The Lapenta2017 mover (`src/pic/pic_mover_boris.cpp`) uses the same α and
`E^{n+θ}`, B^n at x^{n+1/2}:

```
v̄_p = α_p (v_p^n + (q_p Δt / 2 m_p) E^{n+θ}(x_p)),   v_p^{n+1} = 2 v̄_p − v_p^n,
x_p^{n+3/2} = x_p^{n+1/2} + Δt v_p^{n+1}.
```

The current that the field solve assumes, `J̄ = Ĵ + M E^{n+θ}`, is therefore
exactly `(1/V) Σ q v̄ W`, the current the mover produces. **This identity is
what makes ECSIM energy conserving.** It holds only if `ProcessCell` and the
mover use the same `q, m, Δt, B` in consistent units.

Per cycle (`pic_time_step.cpp`):

1. field solve with the Ĵ and M of the previous deposit;
2. `UpdateB` (B buffers are swapped);
3. `UpdateE`;
4. mover;
5. `UpdateJMassMatrix` → `ProcessCell`, using the new B (`CurrentBOffset`)
   at the new positions.

## 2. Internal units

`_PIC_FIELD_SOLVER_INPUT_UNIT_` selects the storage units. The default is SI
(`picGlobal.dfn`).

| Quantity | storage (SI mode) | inside the solve (SI mode) | NORM mode |
|---|---|---|---|
| length, `length_conv` | m | cm (×1e2) | normalized, ×1 |
| velocity | m/s | cm/s | normalized |
| B, `B_conv` | T | G (×1e4) | normalized, ×1 |
| E, `E_conv` | V/m | statV/cm (×1e6/c[cm/s]) | normalized, ×1 |
| c, `LightSpeed` | — | 29979245800 cm/s exactly | 1, representing the physical speed u_SI |
| charge | C | statC (×0.1 c[cm/s]) | `picunits::si2no_q` |
| mass | kg | g (×1e3) | `picunits::si2no_m` |
| magnetic moment μ = m v⊥²/(2B) | J/T | erg/G (×1e3) | normalized, ×1 |

Two identities check the SI column:

```
q_cgs B_G / (m_cgs c_cgs) = (0.1 c q_SI)(1e4 B_T) / (1e3 m_SI c) = q_SI B_T / m_SI
J_cgs [statA/cm²] = 1e-5 c[cm/s] · J_SI [A/m²]
```

The first identity means α is the same in both systems.

- **NORM mode.** `si2no_q` and `si2no_m` are the Gaussian charge and mass of
  `src/pic/units/pic_units_normalization.h` with `c` replaced by the
  normalization speed: `q_no = q_SI · 0.1/√(M0_g L0_cm)` and
  `m_no = m_SI/(1e-3 M0_g)`.
  - The normalized field equations are then `∂E/∂t = ∇×B − 4πJ` and
    `∂B/∂t = −∇×E` with `c_no = 1`.
  - The deposit, ECSIM movers, and net-charge and charge-to-mass tables use
    these same conversions through `ECSIM::Units::ParticleChargeMass`.
  - The default factors (`PIC::Units::InitializeAMUChargeNormalization`)
    reproduce `q/e` and `m/amu` to rounding. A user-defined
    `PIC::Units::Factors` sets the physical basis for every charge and mass
    conversion on those paths.
- **Reduced speed of light.** NORM represents c_sim = u_SI. The GCV-13 A
  configurations set u_SI = 299792458 m/s. At reduced u_SI:
  - `ω_pe,sim = ω_pe u_SI/c`;
  - `λ_D,sim = λ_D c/u_SI`;
  - `ω_pe,sim²/Ω_e² = (ω_pe/Ω_e)² u_SI²/c²`.

  This has to be declared and justified per run (proposal F10, §6.12).

## 3. `ProcessCell` contract (non-AVX variant: the production path)

For every particle in cell (i,j,k), the non-AVX variant does the following:

1. Interpolates B from the 8 surrounding cell centres (current B buffer),
   then converts `B·B_conv` and `v·length_conv`.
2. Uses `ECSIM::Units::ParticleChargeMass` to convert one physical particle
   to Gaussian solver units. In SI this gives `q_G = 0.1 c q_SI` and
   `m_G = 1000 m_SI`. In NORM it uses the active charge and mass factors.
   Both are multiplied by the particle's statistical weight for deposition.
3. Builds α with `B/LightSpeed` and accumulates
   `J_i += q α v W_i` and `M_ij += (q²Δt/(2m)) α W_i W_j`.
4. Divides J and M by the cell volume `V` (in cm³ in SI mode).

**2026-11-27 correction (finding F5).** Before this date, step 2 used the
raw SI charge [C] and mass [kg] in SI mode. That is inconsistent with the
Gaussian B/c and cm³ of steps 1 and 4. As a result:

- α lost its magnetic rotation: β was scaled by 1e4/c[cm/s] ≈ 3.3e-7;
- `M` was wrong by `c²·1e-5 ≈ 9e15`;
- `J` was wrong by `0.1·c ≈ 3e9`.

The AVX variant, GPU path and the `qom` and `q_I` tables already had the
Gaussian SI conversion. Phase 2 WI-2 gives these full-orbit paths the same
active NORM factors as the scalar deposit and movers. The AVX variant
rejects GC species (§3.1).

### 3.1 Guiding-centre (GC) species

For species flagged by `PIC::GYROKINETIC::IsGuidingCenterSpecies`, available
only when `_PIC_GYROKINETIC_MODEL_MODE_` is ON:

- **Plasma current and mass-matrix block: implicit GC response (Phase 1,
  2026-11-27; `src/pic/gyro/PHASE1_DESIGN.md` §2.6).** The non-AVX
  `ProcessCell` treats a GC marker like a full-orbit particle, but with the
  affine GC response instead of α. The response comes from the shared kernel
  `PIC::GYROKINETIC::Implicit::ComputeImplicitResponse`
  (`src/pic/gyro/gc_implicit_response.h`): the first-order
  Littlejohn/Cary–Brizard GC, linearized at v∥^n and θ-centred. The GC push of
  the next step evaluates the same kernel.
  ```
  B* = B + (m v∥^n/q) ∇×b,   B*∥ = b·B* (> 0)
  V̄(E) = V̂ + A E^{n+θ}
  V̂ = p̂ B*/B*∥ − (μ/q)(∇|B|×b)/B*∥ − P E^n,   p̂ = v∥^n − (Δt/2)(μ/m)(B*·∇|B|)/B*∥
  A = (B*/B*∥)(Δt/2)(q/m)(B*/B*∥)ᵀ + X_b/B*∥ + P,   X_b E = E×b
  P = (m/(q|B|²θΔt))(I − bb)   (polarization; PIC::GYROKINETIC::Implicit::PolarizationEnabled, default ON)
  ```
  Per marker and corner c, d, with chargeQ = q_G·w (Gaussian charge times
  weight, as for full-orbit species):
  ```
  Ĵ_c  += chargeQ · length_conv · V̂ · W_c / V
  M_cd += chargeQ · (length_conv/E_conv) · A · W_c W_d / V
  ```
  - As for α, the same 3×3 block (not its transpose) is added for (c,d) and
    (d,c): J_c,i gets chargeQ W_c A_ij W_d E_d,j.
  - Inputs:
    - B^n and ∇B^n at X^{n+1/2} come from
      `ECSIM::GetGCMagneticFieldAndGradient(B,gradB,x,node,CurrentBOffset)`
      (`gradB[i][j] = ∂_i B_j`). Its algorithm is that of
      `GetMagneticFieldGradient`: centred differences of the trilinear
      cell-centred interpolant with half-cell steps, one-sided at domain
      faces. It reads an explicit B buffer.
    - E^n comes from
      `ECSIM::GetGCElectricField(E,x,node,OffsetE_DepositSnapshot)` with the
      trilinear corner stencil. The first action of the GC deposit copies
      `CurrentEOffset` over all allocated corners and halo replicas. The
      corresponding push reads that saved buffer.
    - The GC push reads B^n through `PrevBOffset`, which is the same memory
      after the buffer swap of `UpdateB`. It uses the same two functions, so
      both sides see the same b, |B|, ∇|B| and ∇×b.
    - v∥^n is read with `GetVParallel` and μ with `GetMagneticMoment`. A GC +
      ECSIM build without `_USE_PARTICLE_V_PARALLEL_NORM_` is a compile-time
      `#error`, because `GetVParallel` would then return v[0].
    - The stored velocity V is no longer used by the GC current (F4).
  - **Field-only transport halo.** A guiding-centre predictor can land in
    an allocated remote block before the marker migrates. Its stencil can
    use real centres beyond the normal halo plane. The transport exchange
    packs six doubles per real centre for the two B vectors. The bounded
    path does this after the magnetic boundary callback. In periodic GC,
    an E exchange packs six doubles per cell-owned lower corner in the
    half-open block range. The periodic copy to the image owner precedes
    propagation of real and image blocks to their MPI replicas. This
    ownership order covers wrap seams and avoids stale upper-face copies
    replacing authoritative corners. The codec writes the field slices
    directly and leaves the geometry, cell measure, current, mass matrix,
    magnetization, and other node-associated variables at their own offsets.
    The post-solve E exchange publishes the theta-level E before Faraday.
    The magnetic exchange follows the B buffer swap. The final E exchange
    publishes the updated E and preserves the half-step vector for the
    mover. The first periodic deposit after initialization or a topology
    change refreshes both fields before capturing the old E snapshot. See
    [Phase 2 status](../gyro/STATUS.md) for the linked witness.
  - Units. The kernel works in the SI-form code units of the GC mover:
    - NORM: q = `si2no_q`, m = `si2no_m` of the species tables, normalized E,
      B, x, v, μ;
    - SI: q [C], m [kg], E [V/m], B [T], x [m], v [m/s], μ [J/T].

    The solver is Gaussian, with velocity v_G = length_conv·v and
    E_G = E_conv·E; the mass matrix multiplies E_G (`get_stencil.cpp`, `mmScale`).
    Hence J_G = chargeQ·length_conv·(V̂ + A E) = chargeQ·length_conv·V̂ +
    chargeQ·(length_conv/E_conv)·A·E_G. Check in SI for the parallel element
    (Δt/2)(q/m): chargeQ·(1e2·c/1e6)·(qΔt/2m) = chargeQ·q_GΔt/(2m_G), the
    full-orbit scaling. In NORM all factors are 1.
  - Invalid states (|B| = 0, B*∥ ≤ 0, non-finite data, invalid arguments)
    stop the run with the species, the position and the typed status (Phase 1;
    deletion with accounting is Phase 5).
  - Not included (declared Phase-1 limitations): the −(m v∥/q)∂b/∂t term of
    E* (design §2.4); an adjoint pairing of ∇|B| with the magnetization
    deposit (F11).
  - Scope. The deposit alone does not make the coupling energy consistent.
    That needs the GC push `PIC::GYROKINETIC::Mover_ECSIM_Implicit` and its
    dispatch in the ECSIM mover loops (separate work package). The Phase-1
    gates K1, GCV-03, GCV-04 and GCV-05 (design §5) qualify the combination.
    The D1 guard is kept.
  - Not available in the AVX `ProcessCell` or in device (CUDA) builds. With
    `_PIC_GYROKINETIC_MODEL_MODE_` ON, `UpdateJMassMatrix` (AVX builds),
    `UpdateJMassMatrixGPU`, the AVX `ProcessCell` and the device branch of
    `ProcessCell` stop with an explicit error if a GC species is present.
  - With `_PIC_GYROKINETIC_MODEL_MODE_` OFF, all GC code is compiled out. The
    full-orbit path is textually unchanged.
  - Verification (2026-11-27, implementation tree):
    - GCV-01 still PASSES in all four configurations (NORM, SI,
      NORM-moments, SI-moments; np 1 and 4; guard cases G1/G2 PASS).
    - Its markers have v∥ = 0 and E = 0 in a uniform B, so the new GC
      current is round-off only: CornerJ changed by ≤ 1.1e-16 (absolute)
      against the earlier GCV-01 artifacts.
    - GCV-01 therefore does not test the response itself. K1, GCV-03,
      GCV-04 and GCV-05 (design §5) are NOT RUN.
- **Magnetization current (corrected 2026-11-27, finding F2).** Each marker
  is a dipole `m_p = −μ_p w_p b_p`; the gyration is diamagnetic for either
  charge sign. The nodal current is the Galerkin projection of
  `J_M = c ∇×M`:
  ```
  V J_c += c Σ_p m_p × ∇S_c(X_p)
  ```
  It is computed by `PIC::DepositionKernels::DepositMagnetizationCurrent`
  (`src/pic/pic_deposition_kernels.h`). Properties:
  - Σ_c (m×∇S_c) = 0;
  - Σ_c J_c·E_c V = c Σ_p m_p·(∇×E_h)(X_p);
  - exact for a magnetization that is linear in x.

  The previous closure (per-cell partial `+μ b W` values with a one-sided
  corner derivative) gave −1/3 of `c∇×M`. It remains only in the AVX variant,
  which now rejects GC species, so it is not reached; see the comment above
  `ECSIM_AddGuidingCenterMagnetizationCurrentToCorners`.
- **Phase 2 magnetic pair.** `S2_CENTRE` is an opt-in GC build mode on a
  uniform three-dimensional mesh with centre-based B. The magnetic gather
  and the centre moment deposit share the tensor S₂ weights and D25 wall
  fold. The centre halo reduces each distinct replica to the physical
  owner and forwards the completed moment. Each real centre then scatters
  its contribution to `J_M = c C₁ᵀ M` to its incident corners before the
  usual J and mass-matrix exchange. The S₁ gather and deposit of the
  velocity current and the mass-matrix stencil keep their existing rules.
  See [the WI-3 design](../gyro/PHASE2_DESIGN.md#5-wi-3-the-b-interpolation--magnetization-pair-of-the-gc-electrons-roadmap-2a-d7--d19).
- **Energy diagnostic (finding F7).** The energy is
  `½ m v∥² + μ|B|` instead of `½ m (|V|² + v⊥²)`. With the polarization drift
  ON it adds `½ m |v_E|²`, with `v_E = Eⁿ × b/|B|` at the marker (Phase 1c,
  2026-11-29), as the energy functional of proposal §5.4 requires. The CFL
  speed is the transport speed |V|.
- **Particle energy counted once (finding F24, Phase 1c).** Every deposit path
  used to add each cell's particle energy once per cell corner, so
  `TotalParticleEnergy`, printed as "Total Particle Energy" and part of
  "Total Energy", was 8× the particle energy:
  - the MPI-only loop;
  - the hybrid locked loop;
  - the ordered hybrid loop, which repeated the 8× on purpose;
  - the copy-manager, MPI-multithread and GPU loops.

  Each now adds it once per processed cell. This changes the printed energy
  lines of every ECSIM run (approved by the user on 2026-11-29); fields and
  particles are unchanged. Checked by GCV-05 item A7
  (`test/srcGCUniformOscillation/README.md` §23).
- **B at the particle (finding F23, Phase 1c).** Both `ProcessCell` variants
  read the cell-centred B of every stencil cell through the stencil's own cell
  pointer. They used to index a pointer cache of the particle's block, built
  for the cells next to the particle's cell, with the stencil's `LocalCellID`.
  At an AMR coarse/fine interface the stencil names cells of the neighbouring
  blocks, numbered inside those blocks, so the cache gave a wrong cell or a
  slot that had never been filled. This B feeds the full-orbit α, the GC
  magnetization current, μ|B| and p⊥. On uniform-resolution meshes the change
  is bitwise neutral: same memory, weights and order. The ECSIM field operator
  itself has no refinement-jump handling that we could find (F27), so ECSIM on
  meshes with refinement jumps is not verified.
- **Corner moments (`_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_`, finding
  F16).** The second moments add the gyro-averaged gyration term to
  `m V_i V_j`:
  ```
  m⟨v_⊥i v_⊥j⟩ = μ|B|(δ_ij − b_i b_j)
  ```
  Without it, GC pressure and temperature moments lack p⊥. Not included:
  - the magnetization contribution to the mass flux, `(m/q) c ∇×M`, which
    is of relative order m_e/m_i for electrons;
  - the polarization contribution.

Units of μ are those of the GC mover: SI [J/T] in SI mode, normalized in NORM
mode. It is converted to Gaussian units with
`mass_conv·length_conv²/B_conv` (= 1e3) in SI mode, and ×1 in NORM.

Status of the open findings:

- F1: addressed on the deposit side by the implicit GC response above.
  With the GC push `Mover_ECSIM_Implicit` and its dispatch (Phase 1, closed
  2026-11-28; proposal §15–17), F1 is closed for ECSIM runs. The coupled
  capability stays EXPERIMENTAL: GCV-06 is re-run in Phase 3.
- F3: the deposit now reads explicit time levels (`CurrentBOffset`,
  `CurrentEOffset`). The existing GC movers still read E^{n+1} and
  alternating B time levels through `ECSIM::GetElectricField` and
  `GetMagneticField`, until the Phase-1 push replaces them.
- F4: the deposit no longer uses the stored V. `PIC::GYROKINETIC::Mover`
  still dispatches to the legacy GC mover.
- F11: ∇B is not the adjoint of this deposit.
- F8: the Gauss-law correction exists only for the fluid coupler.
- F9: by default GMRES is still unpreconditioned. Since Phase 1b its true
  residual is computed after every solve, and an optional right block-Jacobi
  preconditioner and restarts exist (section 5). They are opt-in; the defaults
  are the original solve.

### 3.2 SI-mode and diagnostic corrections

- **F18. SI mode, default (`_PIC_ECSIM_MODE_NEW_`) right-hand side.**
  `get_stencil.cpp` builds RHS coefficients for `update_rhs.cpp`, whose sampler
  reads the stored field values. The original SI path omitted `E_conv` from
  the identity and curl-curl terms and `B_conv` from the curl-B term. Those
  terms now carry the same conversions as `UpdateRhs_Legacy`. See the GCV-03a
  README for the original instability and the corrected linked SI results.
- **F19. Reported total particle energy.** In the `_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_` variant of `UpdateJMassMatrix`, `ParticleEnergyTable += CellData->ParticleEnergy` sits inside the loop over the 8 corners of a cell, so the reported `TotalParticleEnergy` is 8× the kinetic energy. **Superseded by F24 and fixed in Phase 1c (2026-11-29):** the defect was in every deposit path, not only this one (see above).
- **F20. SI speed of light, fixed in Phase 2 WI-2.** The previous calculation from rounded ε₀ and μ₀ differed from the SI definition by 4.4e-10 relative. `LightSpeed` is now exactly 29979245800 cm/s. GCV-01, GCV-03a and GCV-05 declare the speed independently and check the executable's read-back.

### 3.3 Bounded field diagnostics and corner ownership

`UpdateE` advances the lower corner of every real cell with
\(E^{n+1}=[E^{n+\theta}-(1-\theta)E^n]/\theta\). For bounded GC runs
the CurrentE exchange sends that half-open set of corners from each
owning block. Each replica receives the same advanced value before the
next deposit. The half-step exchange uses its existing corner range.
The exterior upper planes follow the application boundary callbacks.
Both stencil assemblers classify physical boundary columns in mesh
coordinates and use solver-unit spacing in the differential terms.

After `UpdateB` the bounded GC exchange packs the two magnetic
time levels at every real centre of each routed block. The R1 midpoint
predictor can enter a remote block far enough to sample beyond the
one-cell mesh send mask. The transport gather and the next deposit
therefore receive the owner's \(B^n\) and \(B^{n+1}\), respectively.

`BoundaryDiagnostics::GetBoundaryCallbackReport()` exposes the current
field step's eight compact callback records in bounded GC builds. Each
record gives the local maximum change norm, maximum field norm across
the before and after samples, and finite-data status over physical
boundary nodes. Reduce the two maxima separately across MPI ranks
before computing their ratio. The opt-in GCV-19 observer records full
fields immediately around each callback and replays the field advance
on every shared corner.

Set `AMPS_ECSIM_BOUNDARY_REPORT=1` to print each executed callback's
compact record once per rank and field step. The maxima use the stored
field units. For global diagnostics, take the maximum `max_delta` and
maximum `max_field` separately before dividing. Any rank reporting
`finite=0` invalidates the global ratio.

## 4. Verification

| Check | What it verifies | Where |
|---|---|---|
| Nightly ECSIM family (`MakefileTest/Table`, Family=pic-field-solver, 24 tests) | NORM full-orbit cases and controls, assessed against the Table references and recorded Phase 1c products | `test_output/ecsim_regression/` |
| GCV-03a (provisional) | Production `ProcessCell` + Lapenta2017 in SI and NORM builds against the exact discrete solution of a uniform cold magnetized two-species oscillation | `test/srcECSIMUniformOscillation/`; `test_output/gc_pic/GCV-03a/20261128T020125Z/` |
| GCV-01 (provisional) | Production GC magnetization current and GC corner moments through `UpdateJMassMatrix` against `c μ b×∇n` and `μ\|B\|(I − bb)n` | `test/srcGCMagnetizationCurrent/`; `test_output/gc_pic/GCV-01/20261128T020339Z/` |
| GCV-13 A | One physical C2 plasma and prescribed GC orbit fixtures in SI and two NORM bases with the same physical c | [Test README](../../../test/srcGCUnitInvariance/README.md) |
| GCV-19 | Bounded GC snapshots, corner field ownership, deposit/push current closure and callback diagnostics in SI and NORM | [Test README](../../../test/srcGCBoundaryConsistency/README.md) |
| `CORE-PIC-DEPOSITION-001` | Stand-alone kernel identities of `TrilinearWeightGradients` and `DepositMagnetizationCurrent` (6 new cases) | `src/test/tests/pic/deposition/` |
| `src/pic/gyro/proposal_checks/check_magnetization_lattice.py` | Independent replica: the old closure gives −0.3331; the new deposit (option E) matches a full-orbit CIC oracle to 4e-13 | Appendix A of the proposal |

Results of the 2026-11-27 campaign (details in proposal §13). A check that
has not been run is `NOT RUN`, not PASS.

- **GCV-01:** 4/4 corrected configurations PASS (NORM, SI, NORM+moments,
  SI+moments, each at np 1 and np 4). The relative error is ≤ 1.04e-14. The
  pristine source FAILS with ratio −8/27, which is −(1/3)(1 − 1/K²) on its
  K = 3 lattice.
- **GCV-03a:**
  - NORM PASSES on both the pristine and the corrected source, with
    bit-identical outputs (E error 3.3e-13).
  - SI with the default NEW RHS FAILS on both sources because of F18.
  - SI with the LEGACY RHS: the corrected source PASSES (1.7e-13) and the
    pristine source FAILS (E error 1.0). This isolates the `ProcessCell`
    correction.
- **`CORE-PIC-DEPOSITION-001`:** 10/10 PASS. `CORE-HARNESS-001`: 13/13 PASS.

## 5. Linear-solver control (Phase 1b, 2026-11-28)

Specification: `src/pic/gyro/PHASE1B_SOLVER_DESIGN.md` §2 (finding F9 above,
and F22 of GCV-05/06: the residual reported by GMRES may not be the true one).
Code: `ECSIM::SolveFieldLinearSystem` (`src/pic/pic_field_solver_ecsim.cpp`),
`cLinearSystemCornerNode::SolveControlled` (`srcInterface/LinearSystemCornerNode.h`);
declarations in `src/pic/pic.h`. The SWMF library (`share/`) is not modified.

### 5.1 The solve

`ECSIM::TimeStep` solves A x = b with

```
A = I + (θcΔt)² ∇_h×∇_h× + 4πθΔt M,    x = E_conv (E^{n+θ} − E^n)
A_ij = MatrixElementParameterTable[0]  +  4π dtTotal θ · (*MatrixElementSupportTable[0])   (UpdateMatrixElement)
       (identity + curl-curl, constant)    (mass-matrix entry, every step)
```

one row per corner node and component; the three rows of a corner node are
consecutive. The SWMF GMRES (`linear_solver_wrapper("GMRES",...)`) is called
with `TypeStop='rel'`, x₀ = 0 (the wrapper zeroes x), and nKrylov = MaxMatvec
= MaxIterPerCall, so there is no restart inside one call. It stops when its
Arnoldi estimate satisfies ‖b − A x_k‖₂ ≤ Tol ‖b‖₂, or after MaxIterPerCall
matvecs. It returns neither its iteration count nor its residual estimate.
The matvec is AMPS's callback (`ECSIM::matvec` → `MultiplyVector`).

`SolveControlled` adds, on the AMPS side:

1. **True residual (always).** After every GMRES call, r = b − A x with one
   extra call of the same matvec callback, and
   ρ = ‖r‖₂/‖b‖₂ with MPI-global sums (`MPI_Allreduce`). This is read only.
   ρ = 0 if ‖b‖ = ‖r‖ = 0, and +∞ if only ‖b‖ = 0.
2. **Restart by iterative refinement** (`MaxRestarts`, default 0). While
   ρ > Tol and restarts remain: solve A δ = r with the same GMRES call (zero
   guess), set x ← x + δ, and recompute r and ρ from scratch. A non-finite ρ is
   not refined.
   - A restart targets the absolute residual of the outer system,
     ‖b − A(x + δ)‖ = ‖r − Aδ‖ ≤ Tol‖b‖. GMRES stops on ‖r − Aδ‖ ≤ tol‖r‖, so
     the restart call uses
     ```
     tol_inner = Tol ‖b‖₂ / ‖r‖₂,   clamped to [DBL_EPSILON, 1)
     ```
   - tol_inner ≥ 1 means the outer test is already met; then no call is made.
   - The tolerance of each call is recorded (`TolPerCall`).
3. **Right block-Jacobi preconditioner** (`Preconditioner`, default `None`).
   GMRES solves (A P⁻¹) y = b and then x = P⁻¹ y. The residual GMRES
   minimizes, b − A P⁻¹ y = b − A x, is the residual of x, so Tol keeps its
   meaning. P⁻¹ is applied to the GMRES vector inside the matvec callback, before
   `MultiplyVector`. One 3×3 block per corner node c, rows p and columns q:
   ```
   BlockJacobiMass:  P_c[p][q] = δ_pq + Σ_{self elements, column q} (A_ij − MatrixElementParameterTable[0])
                               = δ_pq + (4πθΔt M_cc)[p][q]          (the self block of the mass-matrix term)
   BlockJacobiFull:  P_c[p][q] =        Σ_{self elements, column q} A_ij = (A_cc)[p][q]   (diagnostic only)
   ```
   - A "self element" of a row of corner c is an element whose unknown is owned
     by the same process and is an unknown of corner c.
   - The mass term is read back from the assembled coefficient, not
     recomputed. It equals 4πθΔt·M_ij to about one unit roundoff of |A_ij|.
   - A boundary or identity row gives an identity row of P.
   - P is rebuilt from the current coefficients at every solve, after
     `UpdateMatrixNonZeroCoefficients`, so it always belongs to the current
     matrix.
   - Each block is inverted explicitly (adjugate/determinant).
   - The run stops if a block is singular: det = 0, a non-finite entry, or
     rcond = 1/(‖P_c‖_∞‖P_c⁻¹‖_∞) < DBL_EPSILON.
   - **MPI.** Each corner node's rows are owned by exactly one process, which
     builds and inverts the block. P⁻¹ is applied by the owner to its own
     unknowns before the matvec exchanges ghost values
     (`ExchangeIntermediateUnknownsData`). Every ghost value is therefore the
     owner's P⁻¹ applied consistently, and the preconditioner needs no extra
     communication.
4. **Counts.** The number of GMRES calls, and the matvecs that GMRES makes in
   each call. With x₀ = 0 these equal the GMRES iterations, because GMRES needs
   no matvec for the initial residual. They are obtained by counting the
   callback invocations.

**Defaults are the original solve, bit for bit.** With `MaxRestarts = 0` and
`Preconditioner = None`:

- the `linear_solver_wrapper` call and every matvec that determines x are those
  of the original `Solve()`;
- the residual matvec comes after GMRES returns and writes only a private
  buffer;
- nothing is printed.

The original `Solve(…, Tol, nMaxIter, …)` interface remains. It is
`SolveControlled` with a default control.

### 5.2 Settings: `ECSIM::LinearSolverSettings` (driver-settable; no input-file keys)

| Field | Default | Meaning |
|---|---|---|
| `Tol` | −1 | relative tolerance of each GMRES call. ≤ 0: `PIC::CPLR::FLUID::EFieldTol` (1e-6, or the value set by a driver or by `#EFIELDSOLVER`) |
| `MaxIterPerCall` | −1 | iterations per GMRES call. ≤ 0: `(int)PIC::CPLR::FLUID::EFieldIter` (200) |
| `MaxRestarts` | 0 | iterative-refinement restarts (must be ≥ 0) |
| `Preconditioner` | `LinearSolverPreconditioner::None` | `None`, `BlockJacobiMass`, `BlockJacobiFull` |
| `ResidualPolicy` | `LinearSolverResidualPolicy::Report` | `Report`: store only, print nothing. `Warn`: one line on rank 0 for each solve that ends with ρ > Tol or a non-finite ρ. `Error`: `exit` in that case, after all restarts |

Usage in a driver, before `PIC::TimeStep()`:

```
using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
LinearSolverSettings.Preconditioner=LinearSolverPreconditioner::BlockJacobiMass;
LinearSolverSettings.MaxRestarts=3;
LinearSolverSettings.ResidualPolicy=LinearSolverResidualPolicy::Error;
```

The effective settings are printed once, on rank 0 at the first field solve,
when they are not the defaults (`$PREFIX: ECSIM linear solver settings
(non-default): …`). They are printed again only if a driver changes them.
Setting `PIC::CPLR::FLUID::EFieldTol/EFieldIter` (the pre-existing mechanism)
leaves the settings at their defaults.

### 5.3 Report: `ECSIM::LinearSolverReport` (identical on every rank)

The last solve:

- `iSolve`, `Status` (`LinearSolverStatus::NotRun`, `Converged` (ρ ≤ Tol),
  `NotConverged`, `NonFinite`);
- the effective `Tol`, `MaxIterPerCall`, `MaxRestarts` and `Preconditioner`;
- `nGmresCalls`, `nRestarts`, `nGmresIterations` (summed over the calls),
  `nCallsAtIterationCap`, `IterationsPerCall[]`;
- `RelativeResidualPerCall[]` (the true ρ of the accumulated x after each
  call), `RelativeResidualFirstCall`, `TolPerCall[]` (Tol, then tol_inner for
  each restart);
- `RhsNorm`, `ResidualNorm`, `RelativeResidual` (= ρ);
- `nPreconditionerBlocks`, `PreconditionerMinRcond`.

The run (all solves): `nSolves`, `MaxRelativeResidual` (a non-finite ρ counts as
+∞) with its `MaxRelativeResidualSolve`, `MaxGmresIterations`,
`MaxGmresCalls`, `TotalGmresIterations`, `nNotConverged`, `nNonFinite`.

For an independent check of ρ (GCV-11 (i)), after the solve
`Solver->SubdomainPartialRHS` still holds b and
`Solver->SubdomainPartialUnknownsVector` holds the returned x, in the row order
of `Solver->MatrixRowTable`. For a local column the index is
`iVar + 3·UnknownVectorIndex`.

### 5.4 Limitations

- The GMRES call itself is unchanged: x₀ = 0, no restart inside a call, and
  stagnation of the Arnoldi estimate is possible.
- Each restart costs up to `MaxIterPerCall` more iterations.
- Refinement cannot push ρ below the level that the matvec's own rounding
  allows, which is about ε‖A‖‖x‖/‖b‖. Such a solve ends `NotConverged`, and with
  `Error` the run stops. It is never silent.
- ρ is evaluated in double precision. Its own rounding error is bounded by
  γ_{k+1}‖|b| + |A||x|‖/‖b‖, where k is the row length and γ_m = mu/(1 − mu),
  u = 2⁻⁵³.
  - In GCV-05 C4 (NORM) this bound is 1.8–2.5e-14, above the v1 Tol of 1e-14.
    There ρ ≈ 1e-14 agrees with an extended-precision recomputation only to
    about 1e-2.
  - A recomputation in double, in the row/element order of `MultiplyVector`,
    reproduces ρ exactly at np 1.
- The block-Jacobi preconditioner exists for 3 unknowns per node only
  (`NodeUnknownVariableVectorLength == 3`).
- It does not include the curl-curl coupling between neighbour nodes.
  `BlockJacobiFull` includes the curl-curl self block, but not the
  off-diagonal blocks.
- Verification gate: GCV-11 (provisional), in `PHASE1B_SOLVER_DESIGN.md` §3.
  The development checks of the implementation are not that gate.

### 5.5 Development checks (2026-11-28; not the formal gates)

These were run in the implementation tree. They are not GCV-11 and not the
nightly regression.

**Defaults are bit-identical.**

- `fast-wave` (the nightly NORM configuration, np 4): `make test_fast-wave`
  PASSES, and 6/6 `PT/plots/*.dat` are byte-identical to the 2026-11-27
  baseline.
- At np 4 the stdout diagnostics (the GMRES trace and the 20-digit energies)
  are not reproducible from run to run.
  - Two runs of the same executable already differ at the 1e-16 level, from an
    early solve on.
  - The plot files are not affected.
  - A likely cause, not proven: the particle exchange inserts received
    particles in MPI arrival order (`MPI_Testany`), which changes the order of
    the deposit sums.
- np 1 is deterministic. The pristine current source and this change were
  compared for `fast-wave` and `fast-wave__correction`. All of the following
  are identical:
  - the GMRES trace (about 2260 lines; every iteration at 17 digits; including
    the Poisson solves of the div E correction);
  - the 380 energy and CFL lines at 20 digits;
  - all plot files.
- GCV-05 v1 C4, NORM, polarization on, np 1, default settings:
  `gcv05_diag.dat`, `gcv05_gcv03.dat`, `gcv05_gcv03_v2.dat` and the 5232-line
  GMRES trace are identical to `test_output/gc_pic/GCV-05/20261128T045556Z`.
  That artifact was built from the same sources.
- Objects:
  - These are instruction-identical after normalizing string labels and
    `__LINE__` arguments: `MultiplyVector`, `ECSIM::matvec`,
    `UpdateMatrixElement`, `ProcessFinalSolution`, `BuildMatrix`,
    `ExchangeIntermediateUnknownsData`, `UpdateB`, `UpdateE` and `ProcessCell`.
  - `UpdateJMassMatrix` differs in layout only; its floating-point sequence is
    the same.

**Features.** GCV-05 C4, NORM, polarization on, 200 steps, np 1 unless stated:

| settings | Tol | GMRES calls | iterations (max per solve) | solves with ρ > Tol | max ρ |
|---|---|---|---|---|---|
| default | 1e-14 | 200 | 4232 (200) | 5 | 1.77e-14 |
| `None`, 3 restarts | 1e-14 | 213 | 9203 (297) | 0 | 1.00e-14 |
| `BlockJacobiMass`, 0 or 3 restarts | 1e-14 | 200 | 1837 (115) | 0 | 9.95e-15 |
| `BlockJacobiMass`, 3 restarts, np 4 | 1e-14 | 200 | 1414 (20) | 0 | 9.94e-15 |
| `BlockJacobiFull`, 3 restarts | 1e-14 | 200 | 1818 (116) | 0 | 9.96e-15 |
| default | 5.7e-12 | 200 | 3541 (27) | 0 | 5.69e-12 |
| `BlockJacobiMass`, 3 restarts | 5.7e-12 | 200 | 600 (3) | 0 | 5.21e-12 |

- **Restarts (absolute target).** With `None` and 3 restarts, 13 restarts
  used 122 iterations in total: eleven calls of 1 iteration, then 14 and 97,
  with tol_inner = 0.34–0.9997. Before the absolute target, each restart ran
  to the 200 cap.
  - The first calls of the changed trajectory took 9081 iterations, against
    4232 for the default, mostly in steps 151–200.
  - The cause was not established. In this case Tol is below the
    residual-evaluation floor (§5.4).
- **F22.** In the default Tol = 1e-14 run, 3 of the 5 solves with ρ > Tol
  ended with GMRES reporting convergence (true ρ = 1.0003–1.007e-14). The
  other 2 stopped at the iteration cap.
- **Preconditioned vs. unpreconditioned solution.** The first-step system is
  identical in all runs (b bit-identical):
  - ‖x_Mass − x_None‖ = 1.7e-17, against the bound (ρ_M + ρ_N)‖b‖ = 9.9e-15,
    which follows from ‖A⁻¹‖ ≤ 1;
  - relative: 4.8e-14, against κ_est(ρ_M + ρ_N) = 4.1e-11, with κ_est = 2525
    from `test/srcGCUniformOscillation/README.md` §18.1;
  - `BlockJacobiFull`: 4.3e-12 relative, also within the bound.
- **MPI.** At n = 1 the np 4 preconditioned run matches the np 1 default run
  to 1.2e-14. The uniform state stays uniform across the rank boundaries
  (non-uniform part 1e-18).
- **Policies.**
  - `Warn` prints exactly the 5 solves above and leaves the trajectory
    byte-identical.
  - `Error` stops at the first solve with exit code 1.
  - `BlockJacobiMass` + 3 restarts + `Error` completes all 200 steps.
- **ρ itself.** Recomputing b − A x in double, from the stored rows in the
  order of `MultiplyVector`, reproduces ρ exactly at np 1. An
  extended-precision recomputation differs by up to 1e-2 at ρ ≈ 1e-14 (see the
  rounding floor in §5.4).

## Bounded electric-field publication with guiding-centre species

The standalone bounded ECSIM GC path follows the matrix's corner ownership
on the supported uniform mesh. In an interior direction a block supplies its
indices `[0,N)` so the block across the positive face supplies the shared
corner. At a physical high face the last block also supplies index `N`.
Apply the rule on each axis to select the sender for every high face, edge
and vertex. The application supplies physical boundary values on adjacent
owned blocks in its E callbacks. When multiple boundary faces meet, the
application uses its boundary precedence to set one value at the shared corner.

The MPI block exchange sends exactly the two electric vectors for each
selected corner. The solver publishes \(E^{n+\theta}\) on its authoritative
corners, publishes the imposed half-step value after the callback before
Faraday, and republishes the half-step after its second callback before the
E advance. The advance applies
\(E^{n+1}=[E^{n+\theta}-(1-\theta)E^n]/\theta\) on the lower corners of real
cells. The physical callback supplies the final boundary values and the
exchange publishes them before particle consumers and the next deposit
snapshot. The initial and topology-change publication precedes the first
deposit snapshot on that mesh. The saved \(E^n\) in that snapshot has its
own generation. Current, mass and other associated data have separate
exchange paths. Each publication is a collective in the active bounded GC
step, including ranks without a local physical boundary callback.

In the D23-c callback report, invocation and field storage availability
are separate properties. A centre-B run can invoke a corner-B callback
with no allocated corner magnetic vector. That invocation has
`storage_available=0` and no relative field change. The centre-B report
reads the magnetic allocation at `CurrentBOffset` as selected by the
caller. Electric reports use `CurrentEOffset` or `OffsetE_HalfTimeStep`
according to the callback stage.
