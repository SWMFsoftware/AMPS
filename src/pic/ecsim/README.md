# ECSIM field solver: units and the particle-moment deposit

**Optional S1 development is paused as of 7 December 2026.** The next application work uses native full-orbit ECSIM for the Moon and Enceladus. The archive records the S1 prototype, the latest independent review, the inconclusive sphere screen and the criteria for reconsidering an optional solver after both application tests. [S1 handoff](../../../S1/handoff.md)

The original ECSIM work packages and their numerical gates precede either planetary experiment. The Priority 1 full-box return reproduced the cluster score locally. It identifies a storage fix for large blocks and a remaining error in the signed current at the plasma edge. [Development plan and results](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#1-a-moving-frame-current-through-a-sparse-plasma-edge)

This note documents the units used inside the AMPS implementation of the
energy-conserving semi-implicit method (ECSIM, Lapenta 2017,
J. Comput. Phys. 334, 349) and the contract of
`PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell`. `ProcessCell`
deposits the particle current and the implicit mass matrix. The main source
is `src/pic/pic_field_solver_ecsim.cpp`; the stencil and RHS operators live in
this directory.

The [four full-orbit field methods](#full-orbit-electromagnetic-field-solvers) section gives their discrete variables, operators, particle coupling, solver algorithms and wave verification.

For input syntax, accepted values, defaults, and the driver that owns each setting, see the [ECSIM runtime input manual](#ecsim-runtime-input-manual).
For the available electric-solve preconditioners and how to select them, see the [ECSIM preconditioner manual](#ecsim-preconditioner-manual).

The fixed-hierarchy AMR policy library independently selects conservation of
particle number on block crossings, MPI delivery of the owner block weights,
and coarse-side pre-splitting. It runs on the existing physical AMPS octree.
The fixed-step mover continues to operate on both bounded and supported
periodic images for the weight transport policy. Pre-splitting currently
uses the bounded, body-free two-level mesh. [Runtime input and API](SETTINGS.md#fixed-hierarchy-amr-policies) ·
[AMR policy design and equations](BOUNDARY_AND_AMR_POLICY_DESIGN.md#6-fixed-hierarchy-particle-sampling-and-owner-exchange)

The design review of the guiding-centre (GC) coupling is in
`src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`. That document defines
the finding labels F1–F14 used below.

The [full-orbit ECSIM improvement proposal](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md)
gives the candidate algorithms, independent tests and cluster qualification steps for
sparse moving plasma, magnetic fronts, Gauss correction and halo communication.

The [periodic edge/face and composite-nodal proposal](PERIODIC_EDGE_FACE_AND_COMPOSITE_NODAL_PROPOSAL.md) covers periodic field and particle exchange, bounded regression tests, and the standard fast-wave application.

## 1. Discrete system (θ-scheme, default θ = ½)

The field equations are solved in Gaussian form. With E on cell corners and B
at cell centres (the default `_PIC_FIELD_SOLVER_B_MODE_`):

```
E^{n+θ} − E^n = θΔt [ c ∇_h×B^{n+θ} − 4π J̄ ],     B^{n+θ} = B^n − θΔt c ∇_h×E^{n+θ}
J̄_i = Ĵ_i + Σ_j M_ij E_j^{n+θ}
Ĵ_i  = (1/V) Σ_p q_p α_p v_p^n W_i(x_p)
M_ij = (1/V) Σ_p w_p (q_p² Δt / (2 m_p)) α_p W_i(x_p) W_j(x_p)        (3×3 block, 27 neighbours)
α_p  = (I − β_p [b̂]× + β_p² b̂ b̂ᵀ) / (1 + β_p²) = (I + β_p [b̂]×)^{-1},   β_p = q_p Δt |B_p| / (2 m_p c)
```

Here `[b̂]× v = b̂ × v` and β carries the sign of q. α is the exact inverse
of the implicit Lorentz rotation in `v̄ = v' + β v̄ × b̂`, where
`v' = v^n + (qΔt/2m) E`.

- `w_p` is the population represented by the marker (base particle weight times its correction).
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
exactly `(1/V) Σ w_p q v̄ W`, the midpoint velocity current produced by the mover. For $\theta=1/2$, periodic boundaries and a converged solve, this work pairing conserves the sum of field and particle energy up to rounding. It holds only if `ProcessCell` and the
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

**Periodic centre charge.** ECSIM deposits each marker's signed represented
charge onto cell centres with the linear weights `S_c(X_p)`. On a uniform
periodic mesh the physical density is
`rho[c] = sum_p q[p] w[p] S_c(X[p]) / V_c`, with the sum including all
periodic images of centre `c`. A low exterior centre at `lo − h/2` belongs
to the physical centre at `hi − h/2`. The high exterior centre at
`hi + h/2` belongs to `lo + h/2`. ECSIM applies these translations along
each axis, sums the partials from distinct storage locations once and
returns the completed value to the replicas. The charge exchange sends one
double per participating centre. Sampling this charge with Gauss correction
disabled leaves the Maxwell current and the particle trajectories governed
by their original equations. The linked regression compares every centre
against an independent modular-index deposit on one and four MPI ranks.
[Test and reproduction](../../../test/srcGCUniformOscillation/README.md#periodic-centre-charge-regression)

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

The fixed bounded AMR solvers have their own
[matrix assembly and solver interface](#matrix-assembly-and-matrixvector-product-for-another-linear-solver).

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
2. **Restart from the current estimate** (`MaxRestarts`, default 0). While
   ρ > Tol and restarts remain, solve A δ = r and set x ← x + δ. GMRES
   initializes the correction δ to zero, so the new Krylov cycle begins at
   the accumulated estimate x of the outer system. Recompute r and ρ from
   the updated x. A non-finite ρ ends the solve.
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

For the same tolerance and iteration cap, with `MaxRestarts = 0` and
`Preconditioner = None`:

- the `linear_solver_wrapper` call and every matvec that determines x are those
  of the original `Solve()`;
- the residual matvec comes after GMRES returns and writes only a private
  buffer;
- nothing is printed.

The original `Solve(…, Tol, nMaxIter, …)` interface remains. It is
`SolveControlled` with a default control.

### 5.2 ECSIM linear-solver settings

| Field | Default | Meaning |
|---|---|---|
| `Tol` | −1 | relative tolerance of each GMRES call. ≤ 0: `PIC::CPLR::FLUID::EFieldTol` (1e-6, or the value set by a driver or by `#EFIELDSOLVER`) |
| `MaxIterPerCall` | −1 | iterations per GMRES call. ≤ 0: `(int)PIC::CPLR::FLUID::EFieldIter` (default 30) |
| `MaxRestarts` | 0 | iterative-refinement restarts (must be ≥ 0) |
| `Preconditioner` | `LinearSolverPreconditioner::None` | `None`, `BlockJacobiMass`, `BlockJacobiFull` |
| `ResidualPolicy` | `LinearSolverResidualPolicy::Report` | `Report`: store only, print nothing. `Warn`: one line on rank 0 for each solve that ends with ρ > Tol or a non-finite ρ. `Error`: `exit` in that case, after all restarts |

Set `max_iter_per_call` and `max_restarts` in the `linear_solver: ecsim` runtime block. In a traditional `#General` build deck use `ECSIMMaxIterPerCall=` and `ECSIMMaxRestarts=`. [Examples and precedence](SETTINGS.md#setting-the-gmres-iteration-budget)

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

## Experimental combined compact filter

For the runtime input block, direct C++ API, seam selection and instructions for adding an operator, see the [spatial filter library](#spatial-filter-library).

The standalone periodic pilot enables the shared field filter by calling
`ECSIM::SpatialFilter::EnableCombinedCompact()` on all participating ranks
before the first deposit. It requires a fixed, uniform, three-dimensional
periodic grid, midpoint ECSIM, centre magnetic fields, S₂ GC coupling, one
global time step, and a non-AVX CPU build. Both Gauss correction mechanisms
must be off. The driver completes initial marker and field setup before
enabling the filter. The first deposit builds the canonical lattice and
publishes the initial filtered field histories.

The spatial operator is \(F=2S-S^2\), where \(S\) applies the symmetric
\((1/4,1/2,1/4)\) stencil on each axis. Its Fourier multiplier is
\(1-(1-s)^2\), with \(s=\prod_d\cos^2(k_dh_d/2)\). Every species uses the
same operator on the electric and magnetic lattices. The existing CIC
electric gather, trilinear ion magnetic gather, and S₂ electron magnetic
gather and derivative then read the corresponding filtered lattice.
The raw Maxwell updates still read the original field levels.

The filter caps the effective GMRES relative target at \(9\times10^{-13}\)
to leave arithmetic headroom below the SW-1 independent residual limit
of \(10^{-12}\). Tighter caller tolerances remain in effect. The first
filtered solve logs its effective target, and each solve reports that
value through `LinearSolverReport.Tol`.

For the Gaussian solver increment \(x=E_{\rm conv}(E^{n+\theta}-E^n)\), the
matvec uses the existing Maxwell matrix and adds
\(4\pi\theta\Delta t\,F^{T} M F x\). The right-hand side has the full
particle term \(-4\pi\theta\Delta t\,F^{T}(\widehat J+M F E^n_G)\).
\(\widehat J\) contains the centre-moment curl. The periodic staggered
curl commutes with the translationally invariant filter on its input and
output lattices, so the final \(F^T\) also implements the transpose
magnetization scatter. The block preconditioners contract the actual
deposited mass entries onto the diagonal of \(F^T M F\), including
wrapped corner columns and all nine entries of each block.

The pilot replicates canonical scratch vectors through MPI collectives.
A physical centre and its lower corner each have one sender. The
collectives carry field vectors, solver vectors, current vectors, and
the separate contracted diagonal. The deposited mass rows and node
associated data stay in their normal storage. This reference path is
intended for the small periodic campaign. A scalable implementation
requires the dedicated radius-two halo and a measured communication
budget.

### Interior-only matched filter prototype

`EnableInteriorMatched(3)` uses the same binomial operator in the bulk
and leaves an identity band at the six outer faces. A caller can also
pass a stationary exclusion box in mesh coordinates. Electric corners
and magnetic centres each receive a mask at their own physical locations.
Remove an edge if either endpoint lies in the protected region and move
its weight to the diagonal of \(S\). Then \(F=2S-S^2\) preserves constants,
has identity rows and columns on protected sites, and uses the same operator
for gather and scatter on each uniform-volume lattice. A three-cell band
keeps both gathers, the centre-moment curl and the mass correction clear
of physical constraint rows.

The bounded prototype accepts fixed uniform CPU grids with static
Dirichlet fields and the same midpoint, S₂ and Gauss settings as the
periodic prototype. It rejects actual internal boundaries and cut-cell
surfaces. The exclusion-box test exercises mask geometry in plasma.

Let \(M\) be the electric particle response, \(m\) the reduced GC centre
moment density and \(C\) the existing corner-to-centre curl. The masks
break curl commutation. The field sees

\[
J_{\mathrm{field}}=F_E^T(\widehat J_v+M F_E E^\theta_G)+c C^T F_B^T m.
\]

The implementation retains native sparse rows. It adds
\(4\pi\theta\Delta t(F_E^T M F_E-M)x\) to the native matvec and the
matching current correction to the existing RHS. Magnetization is
corrected with \(c C^T(F_B^T-I)m\) from the owner-reduced centre moments.
The native block-Jacobi approximation serves as the preconditioner.
MPI scratch collectives carry numeric field, moment, current and solver
vectors. The prototype retains the periodic filter's solver tolerance
cap and the baseline filter-off path. It is sized for workstation
verification. Driven boundaries, AMR, absorbing-body fluxes and the
charge and energy budgets of a bounded application require separate tests.

For the SW-1 seam experiment, `EnablePlaneSeamMatched(axis)` cuts the filter between canonical indices $N-1$ and 0 on a uniform periodic grid. On both sides the first free row of the normal pass has coefficients $3/4$ on self and $1/4$ on its inward neighbour. The two tangential passes keep the usual binomial coefficients. This is the exact equal-volume specialization of partial-cube averaging on a plane. Applying $F=2S-S^2$ uses the same matched mass and ordered magnetic-current assembly as the guarded arm. The Maxwell stencil and the particle boundary crossing retain their periodic definitions. The SW-1 fixture selects the $y$-normal seam with the wind parallel to it. [Test contract and diagnostics](../../../test/srcGCUniformOscillation/README.md#sw-1-flat-filter-seam)

### Spatial filter library

The library provides three matched particle–field operators for fixed, uniform
GC-electron/full-orbit-ion meshes. An application can choose
the operator at startup. The default is `off`. Both species use the same
grid filter on E and B, followed by their respective native interpolation.
The GC magnetic derivative comes from that same filtered magnetic gather.
The ordinary Maxwell fields supply the Faraday update. The field solve
responds to the filtered particle current.

| Runtime `filter` | C++ kind | Connectivity and assembly |
|---|---|---|
| `off` | `Kind::Off` | Native ECSIM. Explicit off is also supported in a build without GC. |
| `full-periodic` | `Kind::FullPeriodic` | Both staggered lattices wrap in x, y and z. Translation invariance permits the periodic current and preconditioner shortcut. |
| `flat-seam` | `Kind::FlatSeam` | `seam_axis` chooses the plane normal. Cut filter links across the last/first index on that axis. Both free rows stay active. The centre magnetization receives the magnetic filter before the transpose curl. |
| `bounded-body` | `Kind::BoundedBody` | Non-periodic static Dirichlet box, either empty or containing one stationary spherical particle boundary on a filled Maxwell mesh. Uses separate geometry graphs on both lattices. |

**Runtime.** For the SW-1 application executable, keep the usual
`application-screen.params` in the run directory and run
`mpiexec -n 4 ./amps -input filter.in`. For a flat seam use the block below.
For full periodic use `filter = full-periodic` and omit `seam_axis`.
The grammar supports relative includes. Parse errors identify the input file
and line. [Flat-seam input](../../../test/srcGCUniformOscillation/filters/flat-seam.in) · [Full-periodic input](../../../test/srcGCUniformOscillation/filters/full-periodic.in)

```text
#begin field_solver: ecsim
  filter = flat-seam
  seam_axis = y
#end field_solver
```

**C++ startup.** All ranks of the PIC communicator call the same entry point.
For direct configuration, install the selection after allocating the mesh and
initializing ECSIM fields, immediately before the first deposit. For a standalone
filter document, all ranks can read the selection after `PIC::InitMPI()`
and install it at the same point. Rank zero expands the document and distributes
the typed settings. Direct API calls also check rank agreement.

```cpp
#include "ecsim/filter_library.h"
namespace Filter = PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter;

// Install a y-normal seam after initializing the ECSIM mesh and fields.
Filter::Configure({Filter::Kind::FlatSeam, Filter::Axis::Y});
// For the periodic operator use Filter::Configure({Filter::Kind::FullPeriodic}).
```

```cpp
// Runtime selection. Every rank enters both collective calls.
auto selected = Filter::ReadInputFile("filter.in");
// Initialize the ECSIM mesh and fields here.
Filter::Configure(selected);
```

An application that already parses a larger AMPS document can include
`ecsim/filter_input.h` and call `Filter::ParseBlock(block, selected)` on its
resolved `field_solver: ecsim` block. Check the returned `AMPS::Input::Status`
before using the settings. Parse the same block on each rank or distribute
the selection with the application's existing broadcast. Other blocks
belong to their respective owners. In the SW-1 driver, `-input` and
the historical `AMPS_SCREEN_SPATIAL_FILTER` fixture switch are mutually exclusive.

**Operator and time levels.** Write one scalar grid pass as
$S=S_z S_y S_x$. Each bulk row in one direction is $[1/4,1/2,1/4]$.
Apply $F=2S-S^2$ componentwise. Its periodic amplitude multiplier is
$2s-s^2$, where $s=\prod_d\cos^2(k_d h_d/2)$. The gain at zero wavenumber
is one. A Nyquist mode in any periodic direction has zero gain. At a flat
seam the first normal row is $[3/4,1/4]$ (self and inward neighbour).
A partial cube has only its same-side vertices, so the tangential
passes retain their full weights. Both $S$ and $F$ are self-adjoint in the
uniform cell-volume inner product. The compensated filter can locally
overshoot despite its energy-norm contraction.

Let $M$ be the deposited electric response, $m$ the reduced centre
magnetization, and $C$ the corner-to-centre Faraday curl. For midpoint
Gaussian electric field $E^\theta_G$ the source is
$F_E^T(\widehat J_v+M F_E E^\theta_G)+c C^T F_B^T m$. This pairing makes the
field work on the scattered velocity current equal the particle work on the
gathered field. Every GMRES matrix–vector product evaluates $F_E^T M F_E x$
on its trial increment. After convergence the particle push reads filtered
midpoint E and the required magnetic and electric history levels. The
filtered GMRES request is capped at $9\times10^{-13}$ for the current screen.
Its independent acceptance bound is $10^{-12}$.

**Extending the library.** Add a `Kind` and an entry in the catalogue.
The entry supplies the input name, axis requirement, grid kernel and assembly
choice. The kernel receives a canonical x-fastest grid with three components
per site, distinct input and output, and two reusable work arrays. MPI
ownership, per-level caches, and the native species interpolation stay in
the ECSIM integration. Use `OrderedAdjoint` for a new self-adjoint,
uniform-volume filter. It keeps the native sparse operator and adds
$F_E^T M F_E-M$, and puts $F_B^T$ on the moment before $C^T$.
`PeriodicCompact` uses the exact mass diagonal derived for the existing periodic
taps. A different kernel needs its own diagonal derivation to use that
shortcut. A non-self-adjoint or volume-weighted kernel first needs an
explicit work-adjoint interface. Verify constants, mode gain, boundary
rows, the adjoint, the independently replayed solve and the particle work
before making a new entry available. [Library and API](filter_library.h) · [Catalogue and kernels](filter_library.cpp) · [Runtime block owner](filter_input.h)

All three active entries use a CPU, non-AVX, standalone NEW ECSIM, S₂-centre
GC build, one global timestep, midpoint fields, both Gauss corrections off,
and fixed mesh ownership. Scratch field/current vectors are replicated for
this prototype. The flat seam models a cut in filtering connectivity on a
periodic domain. The earlier three-cell guard experiment retains its separate API.

#### Bounded box with a spherical particle boundary

Select `filter = bounded-body` alone in the ECSIM block or call
`SpatialFilter::Configure({SpatialFilter::Kind::BoundedBody})` collectively.
Use a non-periodic build and set all six physical field faces to static
Dirichlet values. Register the stationary sphere and its particle callback
before `mesh->init()`, then allocate the full uniform Maxwell lattice. The application supplies its centre
and radius through the normal AMPS sphere registration. The filter reads
that descriptor on each rank. In a fixed-target build its geometry must
agree with the compiled mover target. An empty registry selects a bounded
box without a body. The linked example uses AMPS's keep-blocks configuration for the
field-through mesh. [Runtime file](../../../test/srcGCUniformOscillation/filters/bounded-body.in)

On each staggered lattice, every free site contributes one eighth of its
volume to each incident cube. A cube with $m$ free vertices shares its
contribution equally, giving a pair weight $1/(8m)$. For each pair the
builder tests the minimum distance from the entire segment to the centre.
Links entering or touching the sphere are removed and their weight returned
to the two diagonal entries. Surface and interior sites retain their native
field values. No link wraps around the box. The one-cell outer collar
protects the prescribed rows and their native mass and curl supports.
Tangential smoothing continues on visible links near the sphere.

Writing the resulting average as $S$, the actual particle-facing operator
is $F=2S-S^2$. Each cube contributes a positive semidefinite averaging
matrix. Deleting a link with diagonal compensation adds a positive
semidefinite edge Laplacian. The nonnegative, symmetric, unit-sum rows
then give $0\le S\le I$. Consequently $F$ preserves constants and is
self-adjoint and contractive in the uniform-volume norm. A two-hop
contribution follows two exterior links and can travel around the body.
The electric mass response uses $F_E^T M F_E$ and the centre magnetization
current uses $c C^T F_B^T m$. Each species keeps its native gather of the
filtered grid fields. A particle stencil overlapping the surface can sample
interior Maxwell values, with the matching scatter to those sites.

This is a particle-absorbing, field-through-body model. Conducting-surface
conditions, surface charging, Neumann or driven outer faces, adaptive
refinement and excised field volumes require additional operators and
verification. Each MPI rank currently holds the global smoothing graphs and
scratch numeric vectors. [Graph construction](bounded_filter_graph.h) · [Reproducible linked test](../../../test/srcGCUniformOscillation/oracle/test_bounded_body.py)

The experimental full-orbit comoving current changes the explicit Maxwell source and
reports the signed work of that change. The normal build default is the laboratory
current. The input macro, startup API, discrete equation, units and configuration
limits are documented in [ECSIM settings](SETTINGS.md#optional-full-orbit-comoving-current).

Each comoving mesh plan also owns two MPI packing arrays sized for its widest
relay. Strict flow carries at most two Cartesian vectors per site. The sparse
modes also carry the two corresponding occupancy values. Every individual
exchange uses its own field width and peer counts, including after a wide
relay is followed by a narrow publication. Repartitioning rebuilds both the
owner map and its packing storage. The GC magnetization caller can still
request temporary storage for a single field. [MPI test and profiler](../../../test/srcGCCenterHalo/README.md)

The sparse-edge full-orbit experiment evaluates the Maxwell current at the first
occupied plane of a co-drifting density taper. A good estimate of the local
bulk velocity alone cannot establish that a charged flow transports the correct
current. The linked driver and independent CIC trajectory integral score both
quantities on one and four MPI ranks.
[Reproduction commands](../../../test/srcGCUniformOscillation/README.md#prescribed-current-at-the-first-occupied-layer)

The opt-in `Advective` mode retains the resolved charge carried by a common
drift and smooths the rotated peculiar current. The cold tests compare
laboratory and candidate currents at the actual first Maxwell solve, including
a neutral shear whose two source terms differ measurably. Coupled charge
continuity, signed work and thermal evolution are separate qualification steps.
[Equations and settings](SETTINGS.md#preserving-the-current-carried-by-a-drifting-charge) · [Cold test commands](../../../test/srcGCUniformOscillation/README.md#testing-the-advective-current-in-the-first-maxwell-solve)

To follow a timestep in the source, start with the discrete electric-field
increment and grad-div blend in `BuildMatrix`. The current implementation
defines the particle gather and scatter at the half-step position, derives the
rotated explicit current and implicit mass action, and records the signed
field–particle work. The API header lists the six current choices with their
equations. The independent cold oracle derives the projected edge current
and Fourier-mode error directly from the marker trajectory.
[Maxwell increment](../pic_field_solver_ecsim.cpp) · [Current and work](comoving_current.cpp) · [Current API](comoving_current.h) · [Independent trajectory and scoring equations](../../../test/srcGCUniformOscillation/oracle/fo_sparse_current.py)

For the periodic full-orbit laboratory solver, the opt-in lagged magnetic
diffusion experiment puts the same frozen electromotive force into the
electric RHS and Faraday update. The signed work diagnostic can detect
energy injection from this discretization. [Equations, configuration and tests](MAGNETIC_DIFFUSION.md)

The charge-correction diagnostic predicts how a virtual displacement changes
the charge assigned to the cell centres and compares that prediction with the
actual ECSIM charge deposit. The fixture restores every marker and measures
the first active layer beside a pinned outer face and an absorbing sphere.
[Charge-deposit test](../../../test/srcGCUniformOscillation/FO_GAUSS_DEPOSIT.md)

The experimental solenoidal current applies the compact periodic curl and
its adjoint to the rotated peculiar current. The source-cell force observer
separately attributes the measured velocity spread to the electric impulse,
magnetic redistribution and particles entering different cells. Select the
estimator and the diagnostic independently. [Solver settings and discrete equations](SETTINGS.md#solenoidal-full-orbit-current-experiment) · [Linked cold and warm test card](../../../test/srcGCUniformOscillation/FO_PUSH_CURRENT.md)

The full-orbit magnetic-diffusion API also offers a constant-coefficient
midpoint EMF. Its matrix-free term applies the deposited particle response
before the two discrete curls. The field update and the signed work use
one recovered midpoint EMF. [Selection and supported geometry](SETTINGS.md#constant-coefficient-midpoint-magnetic-diffusion) · [Derivation and test](MAGNETIC_DIFFUSION.md#exact-midpoint-emf-on-a-uniform-periodic-lattice)


Priority 2 also pairs a transported magnetic front with a resolved plasma wave. The tests vary spatial and temporal resolution independently and score the reduction in overshoot against the damping of the Alfvén branch at the same coefficient. [Test contract and reproduction commands](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md)

The uniform-periodic MPI electric RHS now uses the same half-open lower corner as the matrix unknown, including across thin periodic MPI edges. A two-step vacuum audit measures owner agreement directly. The limited-reconstruction comparison measures both overshoot and distortion of a resolved circular mode. [Audit and paired test](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md) · [Reconstruction library proposal](MAGNETIC_RECONSTRUCTION_DESIGN.md)

Full-orbit magnetic reconstruction has a shared scalar face library and a runtime block for the supported configuration combinations. The selective-midpoint comparison evaluates a rotation-invariant vector sensor and directly solves the coupled field and cold-species equations for the frozen coefficient. [Startup API and input file](SETTINGS.md#runtime-reconstruction-file-and-typed-startup-api) · [Selective midpoint trial](MAGNETIC_RECONSTRUCTION_DESIGN.md#frozen-first-selective-midpoint-trial)

### Experimental periodic charge-shape projection

The full-orbit host experiment solves for the minimum charge-weighted movement
of one named species that can reduce a specified Gauss residual. It detects
charge patterns outside the species' response range and checks the actual
charge after a constrained move. The local API uses a uniform periodic grid.
[Equations and settings](SETTINGS.md#constrained-gauss-correction-on-a-small-periodic-full-orbit-mesh) · [Linked test contract](../../../test/srcGCUniformOscillation/FO_GAUSS_PROJECTION.md)

### Sphere collection and the bounded charge-correction work package

Full-orbit applications can select absorbing or ambipolar particle collection
at a stationary sphere through a runtime input or the C++ library. The
admission budget, retained contact charge and Maxwell material coefficient
serve independent roles. [Runtime settings](SETTINGS.md#spherical-particle-collection-in-full-orbit-ecsim) · [Particle policy and controls](../../../test/srcGCUniformOscillation/FO_SPHERE_PARTICLES.md)

The default `trajectory` geometry uses first contact. The alternative
`endpoint` geometry uses the centre of the endpoint cell for absorption
and the particle's endpoint radius for standalone specular reflection.
Both use the registered sphere and the same mover and particle migration
path. `reflect` can also be selected with trajectory geometry. The field
operator remains the selected ECSIM backend. The endpoint option is a
particle boundary comparison and supplies no surface impact time.
[Selectable body and AMR policies](BOUNDARY_AND_AMR_POLICY_DESIGN.md)

The opt-in P3 prescribed sphere fixture verifies the longitudinal field in
the B1 divergence-constrained space on a fixed bounded AMR mesh. Its static
shell solve uses an imposed scalar wall potential and the signed charge
projected onto constrained nodal hats. Its contact test integrates the
current up to the first inward sphere intersection and transfers the marker
charge to stationary hats at that point. The midpoint Maxwell advance then
carries the delivered charge through quiet steps. The fixture prescribes the
marker velocity and keeps the retained source in memory for the run.
The optional endurance run holds the grounded cavity for 512 normalized
time units after prescribed motion stops. Its independent scorer subtracts
the electrostatic field of the retained charge before computing transient
energy. The sum of transient electric and magnetic energy bounds later
electric excursions. The scorer also checks the weak charge and attributes
drift to residual work and rounding. This is an unforced calculation with
Gauss relocation disabled.
[Equations, configurations and verification gates](../../../test/srcFastWave/P3_SPHERE_PRESCRIBED.md)

#### From incoming marker to boundary flux

In the body frame the host Lapenta2017 mover first advances the velocity in
the gathered fields. Let $\mathbf v_*$ be that returned velocity. The trial
drift is $\mathbf x(s)=\mathbf x_0+s\Delta t\,\mathbf v_*$, $0\le s\le1$.
Intersect this segment with $|\mathbf x-\mathbf C|=R$ using the smaller
entry root. A fast marker can enter and leave between two exterior endpoints.
The callback receives the first contact $\mathbf x_c$, the incident velocity
and the still-live marker. Its charge is $q=q_s W_b w_p$, where $q_s$
is the signed species charge in solver units, $W_b$ is the launch block's
base statistical weight, and $w_p$ is the marker's individual correction.
[Segment intersection](../pic_sphere_contact.h) · [Host mover](../pic_mover_boris.cpp)

| At first contact | When the marker is absorbed | Result |
|---|---|---|
| Absorbing surface | Every impact | Remove the marker. This policy allocates no admission budget. |
| Reflecting surface | Zero collections | Reflect and continue the drift. This policy allocates no admission budget. |
| Ambipolar, $q>0$ | The pre-impact cell budget satisfies $Q_c<q$ | Add $q$ to $Q_c$ and remove the marker. Equality reflects. |
| Ambipolar, $q<0$ | $Q_c\geq \lvert q\rvert/2$ | Add $q$ to $Q_c$ and remove the marker. Equality collects. |
| Ambipolar, $q=0$ | Every impact | Remove the neutral. The cell budget is unchanged. |

Here $c$ is the Cartesian cell containing the contact. Each budget starts
at zero on a fresh run and persists across sweeps. It is a signed charge.
For example, successive arrivals $+a,+a,-2a$ in the same initially empty
cell leave $Q_c=+a,+a,-a$, respectively. The rule regulates discrete
collected charge locally. The particle counts, weights and arrival order
therefore matter when interpreting a collection rate. For an interval
$\Delta T$, the mean current **into** the body is
$\sum_{\rm absorbed} q/\Delta T$. A species hit count alone suffices to
recover that current only if its charge per represented marker is known
and constant. [Admission and MPI implementation](sphere_particle_boundary.cpp)

A rejected charged marker reflects about the outward unit normal
$\hat{\mathbf n}=(\mathbf x_c-\mathbf C)/R$. Its velocity becomes
$\mathbf v'=\mathbf v_*-2(\mathbf v_*\cdot\hat{\mathbf n})\hat{\mathbf n}$,
and its endpoint is $\mathbf x_c+(1-s)\Delta t\,\mathbf v'$. A stationary
surface reverses normal momentum and preserves tangential velocity and
kinetic energy at the instant of reflection. The electric and magnetic
kick has already occurred. For $s=1$ the velocity changes at the endpoint
with zero remaining drift. If entry time cannot be reconstructed, a request
to continue specularly stops with a diagnostic. [Reflection controls](../../../test/srcGCUniformOscillation/FO_SPHERE_REFLECTION.md)

On multiple ranks, the launch rank can hit a cell owned by another rank.
For ambipolar collection, an exclusive MPI owner lock covers the read,
decision and update of $Q_c$. This prevents two ranks spending the same
available charge. Lock acquisition does not impose physical-time ordering
within the step. For block-local weights, the mover rescales a survivor's
individual weight by $W_{\rm launch}/W_{\rm destination}$ on transfer.
This preserves its represented population on reflection and on subsequent
ordinary ambipolar sweeps. A remote endpoint must have an allocated outgoing
block in the particle exchange layer. A second outer-box crossing during
the reflected drift is supported for the outer deletion rule. Other
outer-wall responses require their own second-segment treatment. [Policy API and sweep order](sphere_particle_boundary.h)

#### Charge and fields at the sphere

The optional insulating store retains absorbed free charge at the point
where it landed. On a uniform mesh, centre $i$ receives
$\Delta b_i=qS_i(\mathbf x_c)/V$, where $S_i$ is the production
centre-CIC shape and $V=h_xh_yh_z$ is the full Cartesian cell volume.
The weights sum to one, so $\sum_i V\Delta b_i=q$. This density can span
eight centres and multiple MPI owners. The ambipolar budget uses the
whole $q$ in one contact cell. Reflection credits neither quantity.
There is no surface redistribution or emission in these policies.
[Retained-charge implementation](insulating_body_charge.h)

After particle exchange, publish $b_{\rm old}$ and $b_{\rm new}$ from
the owners, including on a step without hits. The constrained correction
uses $\rho=\rho_{\rm plasma}+b$ at **each** time level in
$R_\gamma=\nabla_h\cdot E-4\pi[(1-\gamma)\rho_{\rm old}+\gamma\rho_{\rm new}]$.
At fixed contact and fixed $E$, replacing the deleted particle's charge
by the identical stationary shape cancels its deletion contribution to
this residual. The particle's preceding flight still affects charge and
current. With impact exclusion enabled, the correction freezes markers
whose support reaches the protected region. In both modes a numerical
relocation that touches the sphere is refused before it can generate a
spurious impact. [Gauss correction](gauss_correction.cpp) · [Signed-impact checks](../../../test/srcGCUniformOscillation/FO_BODY_CHARGE.md)

Maxwell fields extend through the sphere on the filled Cartesian mesh with
$\epsilon_r=1$. The material guard rejects a dielectric contrast. The
stored charge enters the Gauss accounting; it supplies no independent
surface-current term or imposed surface potential in the Maxwell solve.
The bounded test application sets Dirichlet conditions on the **outer box**.
Its owner-to-ghost publication copies both electric time levels, including
the physical high faces, edges and vertices. Each corner therefore has one
authoritative value for the curl and the particle gather. The measured
near-body electric flux and the resulting physical collection rate require
separate qualification. [Bounded field exchange](bounded_full_orbit_fields.h) · [Material support](sphere_material.h) · [Measured field discrepancy](../gyro/STATUS.md#bounded-full-orbit-charge-correction-and-sphere-controls)

The Priority 3 experimental correction now evaluates actual endpoint charges,
routes cross-block displacements and compares paired physical timesteps on
small host meshes. Bounded controls exercise inhibited surface displacement,
retained charge and odd-step restart. [Implementation contract](FULL_ORBIT_GAUSS_CORRECTION_PROPOSAL.md) · [Measured results](../gyro/STATUS.md#bounded-full-orbit-charge-correction-and-sphere-controls)

In the uniform sphere experiment, the relocation Jacobian has one column
per movable coordinate. For marker $p$ and centre $i$ its action is
$Q_p\nabla S_i(x_p)\cdot d_p/V_i$, which includes the sign of the marker
charge for each selected species. The least-squares fit uses the total
measured charge of all species and the retained sphere contribution.
The optional rescue rebuilds the Jacobian about a rejected full
endpoint. It subtracts the charge already delivered in that scratch
trial from the original target before fitting another increment. The
remaining box translates the original per-marker bounds by the
cumulative trial displacement. Every proposed endpoint still has to
pass the original tangent and re-deposit conditions, geometry and
measured descent. The physical timestep advances only once. The
controller compares old plasma charge and old retained charge with the
previous completed state, including pushes on which the stride skips a
correction. [Uniform pilot input and receipts](SETTINGS.md#runtime-inputs-for-joint-species-relocation-experiments)

The fixed-trajectory face-crossing diagnostic measures a separate source
of local Gauss error. Even in zero fields, a live marker traversing an
interior face supplies a triangular corner-current pulse over two cell
widths. Its enclosed direct-centre charge changes linearly over one cell
width. Over a complete crossing both pulses transfer the same total charge,
but their time integrals differ during the transit. A stationary insulating
charge store only accounts for charge that actually hits the body. The
fixed-trajectory diagnostic measures the transport discrepancy independently of
surface collection, particle forces and the field solve. [Equations, production paths and reproduction commands](../../../test/srcGCUniformOscillation/FO_FIXED_TRANSPORT.md)

### Bounded per-cell charge continuity

The full-orbit development driver can record the native current and an independent trajectory-based charge balance over every cell in a bounded uniform box. Use `--fo-cell-continuity pair-sphere ion base on` on the bounded NORM test build. The two-push balance uses the electric solve's time centring and includes charge retained by the insulating sphere. The local ledger resolves a surface hit, an MPI crossing and a true outer exit, distinguishes pinned-field reactions from interior Ampère terms, and locates discrepancies that cancel when summed over a closed surface. Units, build and run commands, record layouts and scorer controls are in the [cell continuity test card](../../../test/srcGCUniformOscillation/FO_CELL_CONTINUITY.md).

The cloud trace adds a many-particle check with two independently
charge-conserving comparisons. A charge of species $s$ contributes once
to its mobile tensor shape or to its stationary shape at first contact.
Let $Q_k$ be their total after push $k$, $C$ the signed incidence of the
physical cell faces and $F_k$ the integrated transfer along the recorded
paths. If numerical relocation changes the deposited charge by
$\delta_k$, the balance is $Q_k-Q_{k-1}+CF_k-\delta_k=0$. The diagnostic
also forms its average over two adjacent pushes for comparison with the
current consumed by the $\theta=1/2$ field solve.

One pairing uses the direct centre-CIC charge. The other uses node-CIC
charge shared among adjacent cells and the matching face transfer. The
normal flux averages the two bracketing dual faces and the transverse
weights use the same sharing as the charge. On a physical wall the
single adjacent cell receives the entire normal share of its boundary
node. This second pairing measures transport in its own charge space.
Using its flux with direct centre charge yields a measurable residual,
even when the global charge sum closes. At a true contact the diagnostic
extends the kicked path in scratch to measure how much hypothetical
face transport the physical move omitted. It accounts separately for
absorption, native current and numerical relocation. Both references
observe the solve and mover passively. [Source attribution test and equations](../../../test/srcGCUniformOscillation/FO_P3_SOURCE_ATTRIBUTION.md)

### Full-orbit face current and particle work

`CentreChargeTransport::Grid` integrates signed represented charge along a supplied unwrapped particle path onto oriented Cartesian faces. Its per-cell divergence balances the existing direct centre-CIC charge change. The AMPS full-orbit tests call this header as a passive observer alongside the native implicit current. The optional field-only intervention measures how much the field-visible continuity error affects particle collection. The periodic 1D3V reference implements a separate node-averaged charge and matched current/gather with a fully coupled implicit midpoint step. All three use different equations and have separate evidence. [Face kernel](centre_charge_transport.h) · [Linked cases and run commands](../../../test/srcGCUniformOscillation/FO_FACE_ORBITS_AND_CLOUD.md) · [Midpoint reference](../../../test/srcGCUniformOscillation/fo_s1_midpoint.md)

## Fixed-mesh full-orbit particle transport and bounded sphere pilots

An opt-in Lapenta2017 transport policy preserves the represented particle number across a change in block base weight. The bounded sphere development driver also offers a least-squares charge correction constrained by each movable marker’s displacement and geometry. These options act at different points in the timestep. Transport converts the statistical correction after a physical push. The Gauss pilot proposes a separate displacement after particle exchange and checks its actual induced density change before commit. [Weight-transport settings](SETTINGS.md#conserving-marker-weight-on-a-fixed-refinement-hierarchy) · [Sphere pilot settings](SETTINGS.md#bounded-sphere-correction-direction-in-the-uniform-full-orbit-pilot)

<a id="native-edgeface-and-composite-nodal-field-advances"></a>

### Measuring one Gauss correction in the bounded sphere pilot

The uniform full-orbit cloud fixture can stop applying numerical
relocation after a selected opportunity. This allows two trajectories to
share the same physical state up to a move and differ in just the decision
to apply that move. Use the bounded sphere executable with Gaussian NORM,
one global timestep, laboratory current and a stationary absorbing sphere.
The cutoff is a development setting for this calibrated fixture. The
bounded AMR wind solver has its own charge and boundary requirements and
continues to reject relocation. [Test protocol](../../../test/srcGCUniformOscillation/FO_P3_RELOCATION_CAMPAIGN.md#cutoff-runs-and-single-event-persistence)

#### Charge deposit, fit and time levels

Let $V_i=h^3$ be the volume of a centre cell and $S_i(\mathbf x)$ its
tensor-product cloud-in-cell shape. A marker of represented signed charge
$Q_p$ contributes $Q_pS_i(\mathbf x_p)/V_i$. The retained surface deposit
adds the same shape evaluated at each absorbing contact point. The
numerical move occurs after physical drift, absorption and particle
exchange. It leaves velocities, represented charge and the impact ledger
intact. Protected marker supports and the component displacement cap
constrain candidate endpoints.

Write $\rho_k^-$ for total charge density after physical push $k$ and
before its numerical move, $\rho_k^+$ for the total afterward, and
$a_k=D_h E_k/(4\pi)$ for the cell-centred discrete divergence. Define

$$
\begin{aligned}
p_k &= \rho_k^- - \rho_{k-1}^+, &
\delta_k &= \rho_k^+ - \rho_k^-,\\
r_k &= a_k - \rho_{k-1}^+ - \gamma p_k, &
b_k &= (\eta/\gamma)r_k .
\end{aligned}
$$

The pilot uses $\gamma=0.51$. It fits $b_k$ using signed derivatives
$J_{i,pd}=Q_p\,\partial_d S_i(\mathbf x_p)/V_i$ of the centre deposit.
It checks the residual of the original tangent fit and the actual change
after recomputing the deposit at the proposed endpoints. The accepted
$\delta_k$ replaces the current charge and becomes part of the next old
level. At the same physical step the residual changes by
$-\gamma\delta_k$. Across the next push the recurrence is

$$
r_{k+1}=r_k-\delta_k+(a_{k+1}-a_k)-(1-\gamma)p_k-\gamma p_{k+1}.
$$

The last three terms depend on subsequent physical evolution. Later
moves can change them. Subtracting only the explicit density shifts from
an unrestricted trajectory leaves that feedback in the difference.

#### Selecting an inclusive cutoff

The cloud driver reads the following block through its `--settings`
argument. The example allows the first opportunity and suppresses all
later ones. The same run directory must provide the calibrated scalar
`budget.txt` associated with the timestep, strength and cadence. The
budget has units of charge density times the square root of volume.

```text
#begin gauss_relocation: ecsim
  method = bounded-fit
  movable_species = electrons-and-ions
  passes = 1
  eta = 0.5
  cadence = 0.125
  max_cell_fraction = 0.015625
  level_policy = uniform
  budget_file = budget.txt
  last_correction_event = 1
#end gauss_relocation
```

The opportunity count starts at one. A refusal still consumes an
opportunity. If the cadence spans $s$ pushes, opportunity $m$ occurs at
push $ms$. The first suppressed push is $(m+1)s$ when it lies within the
run. Every push still rotates charge history and advances fields,
particles and surface charge. A suppressed event records zero numerical
displacement. Omit the cutoff for the ordinary schedule. For the
zero-event control, select the `native` cloud mode with `method = off`
and the same physical input. Keep the same executable, MPI layout and
initial marker packet in each pair.

Before advancing, ranks compare effective options and the calibration
input. Local parsing success alone cannot detect valid, different values
on different ranks. A collective mismatch stops the fixture before the
field or particle update. The cutoff receipt records the selected index,
stride and first suppressed push. The paired scorer checks the requested
cutoff and the actual trajectory as separate requirements.
[Cloud driver](../../../test/srcGCUniformOscillation/fo_charge_cloud.h)

#### Fixed-AMR relocation development

The fixed-AMR development code distinguishes the centre-charge replay
from the fit in the compatible scalar space. The replay takes an
immutable snapshot of an AMR correction. A marker of represented charge
$Q_p$ contributes $Q_p S_i(x_p)/V_i$ to receiving centre $i$. Record each
charge contribution separately by source level. Own-level sums use
periodic identification, while adjacent-level contributions use the
physical overlap and include only source cells flagged near refinement.
Eligible home markers give response
$H_{ij}=\sum_p |Q_p|\nabla S_i(x_p)\cdot\nabla S_j(x_p)/V_i$.
The replay applies $(4\pi)^2H$ to the saved potential and independently
computes $4\pi\,\mathrm{sign}(Q_p)\nabla\lambda(x_p)$. It also checks
the quarter-cell interface freeze, wall stencil, displacement limiter
and the physical chart representative after redistribution. The replay
does not use the fields or mover of an evolving AMPS run.

The compact AMPS fit uses the production constrained Q1 corner trace
to construct $J_{ipd}=Q_p\,\partial_d w_i(x_p)$ on the free scalar
rows. A marker at a knot uses the derivative of its owning leaf.
In the scaled coordinates $x=W_p^{1/2}d$ the residual has Euclidean norm
$\|V_q^{-1/2}b-Ax\|_2$ with $A=V_q^{-1/2}JW_p^{-1/2}$. Here $W_p$
repeats the absolute represented charge and $V_q$ is the integrated
node-hat volume before deletion of prescribed wall rows. Physical
displacement limits become component limits on $x$. A shifted dual
solve with $AA^T+\mu I$ supplies each least-squares update, where
$\mu=10^{-3}\max_i(AA^T)_{ii}$. The code projects the relaxed update
into the original box. It checks the unshifted physical residual and
returns the first certified feasible iterate. The early target is
70% of the full admission target. At the outer cap the full target
applies. A separating lower bound can establish that no vector in the
supplied box meets the target. Inner failure and exhausted outer
iterations have their own outcomes.

The compact implementation can use a direct factor or the AMPS GMRES
with identity, diagonal or multiplicative fine-to-coarse preconditioning.
The last option solves a fine Galerkin block, refreshes the dual residual
and solves a coarse Galerkin block with the adjoint restriction. Each
inner residual is reapplied and bounded before the update. Its worst
relaxed displacement error is $1.6\|e_k\|/(2\sqrt{\mu})$. The tolerance
decreases with the outer progress and is capped by a summable $k^{-2}$
sequence. The fit and independent exact endpoint redeposit run on
compact manufactured snapshots.

The AMR route fixture uses the existing collective preflight and normal
particle exchange. A destination weight conversion preserves
$W_{\rm base}a_p$ and remains tentative until every rank accepts.
A refused segment leaves the original position, weight and owning list
in place. The solid-sphere chord veto applies during preflight, before
any particle mutation. The uniform centre-CIC protected-support mask
cannot be reused on the mixed mesh. A mixed-mesh caller must supply the
compatible scalar mask. The opt-in development fixtures exercise these
parts independently. The live bounded solvers still require a compatible
charge-history provider and field gather before enabling AMR relocation.
[Development test contract](../../../test/srcFastWave/p3_amr_reference/README.md)

#### Comparing adjacent cutoffs

Let $T_m$ be the trajectory that allows opportunities through $m$, and
let $k_m$ be the physical push of the selected commit. Compare $T_m$ and
$T_{m-1}$ through their common state immediately before that commit. At a
later push $k$ measure the retained component along the actual density
change using the volume inner product
$\langle u,v\rangle_V=\sum_i V_i u_iv_i$,

$$
P_{m,k}=
-\frac{\langle r_k(T_m)-r_k(T_{m-1}),\,\delta_{k_m}\rangle_V}
{\langle\delta_{k_m},\,\delta_{k_m}\rangle_V}.
$$

The field contribution uses $\Delta a_k$ and the charge contribution
uses $-\Delta[(1-\gamma)\rho_{k-1}^++\gamma\rho_k^-]$. Their projections
sum to $P_{m,k}$. The fraction is signed and may overshoot or change
sign. A refused or unresolved move supplies no denominator. At stride
two, record both elapsed time and physical push lag so comparisons
across timesteps use the same clock. Comparing $T_m$ to OFF along the
sum of all its moves measures the cumulative effect through $m$.
Report those comparisons separately. Exclude cut trajectories from
application exposure counts. [Reproduction and settings](../../../test/srcGCUniformOscillation/FO_P3_RELOCATION_CAMPAIGN.md)

## Full-orbit electromagnetic field solvers

The AMPS periodic fast-wave application exposes four spatial discretizations.
Each advances one coupled Maxwell–particle system on the physical mesh.
The production default is native ECSIM. The three alternative methods are
CPU verification backends with replicated field vectors and owner-local
particles. Their tested domains and degrees of freedom are:

| Runtime method | Electric unknown | Magnetic state | Uniform periodic electric unknowns per physical cell |
|---|---|---|---:|
| `native` | Cartesian vector at a corner | Cartesian vector at the centre in the default build | 3 |
| `edge-face` | Circulations on oriented half edges | Fluxes on oriented quarter faces | 24 |
| `composite-nodal` | Cartesian vector at a master corner | Cartesian vector at each leaf centre | 3 |
| `whole-edge-reconstructed` | Circulations on complete edges | Fluxes on complete faces | 3 |

The counts include periodic identification of shared degrees. On a refined
mesh count independent traces after hanging-node or hanging-edge constraints.
The reconstructed method supports periodic uniform grids and fixed planar
2:1 slabs. Bounded and periodic fixtures for edge/face and composite nodal
use their own geometry and closure. [Fast-wave driver](../../../test/srcFastWave/main.cpp)

### Common physics, staggering and discrete work

All four advance the collisionless electromagnetic full-orbit system
using the semi-implicit velocity response. At the stored particle position
$X^{n+1/2}$, let $H_p$ be the electric gather and $B_p^n$ the
old magnetic field read by both the response and the mover. In Gaussian
NORM units $c=1$. With $s=\Delta t/2$ and $a_p=s q_p/m_p$,

$$
\begin{aligned}
A_p &= (I-a_p(\,\cdot\,\times B_p^n))^{-1},\\
\bar v_p &= A_p(v_p^n+a_p H_p e_m),\\
j_0 &= \sum_p H_p^T q_p W_p A_p v_p^n,\\
K &= \sum_p H_p^T q_p W_p a_p A_p H_p .
\end{aligned}
$$

Here $W_p$ is represented population, the species or block base
weight times the individual correction. The marker velocity after the
push is $2\bar v_p-v_p^n$. The Lapenta2017 mover drifts the particle by
$\Delta t$ times that new velocity. A magnetic force is perpendicular
to the midpoint velocity. Its rotation changes $K$ and the trajectory
while supplying zero kinetic work. The integrated current $j_0+K e_m$
exchanges work with the field through the same electric basis used in the
force. It is a midpoint current at the stored half-step position. Exact
local charge continuity requires a particle path integral paired with the
chosen charge basis. The moment current above provides the work identity.
[Lapenta, JCP 334, 349–366](https://doi.org/10.1016/j.jcp.2017.01.002)

For the three experimental schemes, write $M_E$ and $M_B$ for the
electric and magnetic metrics and $L$ for the discrete Faraday curl.
Ampère uses the metric transpose $L^T M_B$. Eliminating
$b_m=b^n-s L e_m$ gives one global linear system, including across a
fixed refinement interface.

```text
(M_E + s² Lᵀ M_B L + 4π s K) e_m = M_E e^n + s Lᵀ M_B b^n − 4π s j_0
E endpoint = 2 e_m − e^n
B endpoint = b^n − Δt L e_m
```

The energy in the autonomous field is
$((e^T M_E e)+(b^T M_B b))/(8\pi)$. In periodic vacuum the exact
midpoint update preserves this norm. With particles the field energy
changes by minus the particle work. If $r$ denotes left minus right
in the midpoint Schur row, the signed defect contributed by the linear
solve is $e_m^T r/(2\pi)$. Tests of the two original Maxwell updates
also account for the rounding when their endpoints are stored. Small
values in the field-energy ledger cannot substitute for checking those
rows, the interpolation or the particle energy exchange.
[Midpoint residual and history calculation](../../../test/srcGCCenterHalo/COUPLED_AMR_CROSSING.md#vacuum-residual-and-history-criteria)

For clarity, the physical field equations before setting $c=1$ are
$\partial_t B=-c\nabla\times E$ and
$\partial_t E=c\nabla\times B-4\pi J$. The particle force is
$m\dot v=q(E+v\times B/c)$. The rotation used in the deposit and in the
push can be evaluated without a matrix inverse. For $t_p=s q_p B_p^n/(m_pc)$,

$$
A_p u=\frac{u+u\times t_p+t_p(u\cdot t_p)}{1+t_p\cdot t_p}.
$$

The Schur system above uses $c=1$. Restoring physical units multiplies
the single curl by $c$ and the double curl by $c^2$. The system is linear
within a step because the stored half-step positions, weights and old B
are fixed. The per-particle rotation has an antisymmetric part, so the
loaded matrix can be nonsymmetric even when the vacuum metrics are
symmetric positive definite. After the solve the new velocities advance
the positions, particles cross cells or ranks, and the next deposit
evaluates new shapes. Thus the sequence of linear solves evolves the
nonlinear PIC system.

Multiplying the midpoint Ampère row by $e_m$, the Faraday row by $b_m$,
and adding cancels the two curl terms on a periodic mesh. The remaining
particle term is $-\Delta t\, e_m^T(j_0+Ke_m)$. It cancels the kinetic
energy change because $\Delta(m_pW_p|v_p|^2/2)=q_pW_p\Delta t\,
\bar v_p\cdot H_p e_m$. This proof requires the same time levels,
interpolation and transpose scatter in the two updates. It checks work
exchange. Phase propagation, magnetic divergence and local charge
transport each require a separate measurement. A bounded domain also
requires the physical boundary work in its energy balance.

### Native ECSIM

Native stores pointwise E at corners and, in the default build, B at
cell centres. The scalar default gathers E with corner CIC and B
trilinearly from centres. The deposited response connects pairs of
corners sharing a physical cell. Each pair receives a three-by-three
rotation block from $K$, divided by the volume used to express the
row as a current density. The deposit also forms the explicit current.
The assembled native Maxwell system solves for the electric **increment**
in solver units. The update recovers the work field and endpoint using the
configured $\theta$, applies Faraday, and publishes the old and new
fields through the existing buffer offsets. With midpoint and zero
grad-div blend on a uniform periodic mesh, the compact vacuum curl-curl
is the product of the averaged-corner curl and its transpose. Other
native settings, including time centering and divergence correction,
have distinct update rules. The matched native/nodal comparison checks both constituent curl actions
and the particle-loaded rows because equality of the curl-curl alone
does not verify the magnetic RHS or the force. Native GMRES and its
restarts are configured as described above. The warm fast-wave Table deck
uses 200 iterations, zero extra restarts and a native relative target
of $10^{-8}$ measured from the initial residual.
[Native implementation](../pic_field_solver_ecsim.cpp) ·
[Solver settings](SETTINGS.md)

For the laboratory-frame full-orbit deposit, with corner hats $w_{pi}$,
the volume-integrated response block is
$K_{ij}=\sum_p W_p q_p^2\Delta t\,w_{pi}w_{pj}A_p/(2m_p)$.
Integrating each row only over particles touching both corners creates
the 27-neighbour pattern. The explicit current of a single particle is
$W_p q_p w_{pi}A_p v_p^n$. To see the difference between the unknown
in the code and a solve for the total field, write
$A=I+(c\theta\Delta t)^2 C^*C+4\pi\theta\Delta t\,M$,
with $M$ the current-density response. Then the increment satisfies

$$
A\,\delta e=e^n+\theta\Delta t(cC^*b^n-4\pi\hat j)-A e^n,
\qquad e^{n+1}=e^n+\delta e/\theta .
$$

Here $C^*$ is the volume-weighted reverse curl and the formula describes
the zero grad-div blend. AMPS assembles the sparse rows and solves in
its configured internal units. The particle deposition and interblock
publication precede use of those rows. Keeping the previous magnetic
level available through the push is essential even after the endpoint
field has been published. The native routine also supports options beyond
this comparison, including other stencil orders, unit conversions and
boundary rows. [Native stencil assembly](get_stencil.cpp) · [Unit conversions](particle_units.h)

#### Bounded relative-current source

This opt-in source evaluates the midpoint rotation in the native full-orbit
response using the particle's old magnetic gather. First, scatter plasma
mass and laboratory momentum to the physical corners with CIC. Form their
ratio on the owners and smooth that velocity along each axis with binomial
taps `(1, 2, 1)/4`. Five passes use strides `1, 2, 1, 2, 1`. An empty raw
node starts at zero velocity. At the physical wall, use the inward partner
twice. Interior nodes whose second-neighbor sample crosses a wall use the
application's constant exterior drift. The corner halo only exchanges
prepared scratch values. Internal block faces are owned on their positive
side, with terminal corners explicitly owned at the high physical walls.

Let $G$ be the native CIC gather and $D_q$ its charge-weighted transpose
divided by the current-density row volume. Let $A_p$ be the midpoint
magnetic rotation above. For the prepared drift $U$, calculate
$J_{\rm shift}=D_q[A_p G U]$. The motional field $E_m=-U\times B_g/c$
uses the average of the old physical centre B values incident on each
electric corner. The source passed to the original native matrix is

$$
\hat J_{\rm used}=\hat J_{\rm lab}-J_{\rm shift}-M E_m,
\quad J_{\rm Maxwell}(E^{n+1/2})=\hat J_{\rm used}+M E^{n+1/2}.
$$

The existing sparse $M$ is contracted with the neighboring motional
fields before GMRES, including columns on the wall. Prescribed electric
rows retain their boundary values. The native mover gathers the total
midpoint E and the same old B time level with the native stencil. For
uniform $U$ and B, the subtraction reduces exactly to the cloud-in-cell
charge current carried by $U$. The signed work diagnostic integrates the
difference between the laboratory and field-visible current on free rows.
It does not close a whole-domain flux budget. Use the collective startup
API with the application exterior drift on a standalone uniform bounded
full-orbit build. [Selection and limits](SETTINGS.md#bounded-relative-current)

### Compatible edge/face solver

Electric degrees of freedom are oriented line integrals and magnetic
degrees of freedom are oriented face fluxes. Each direction of a leaf
has quadratic interpolation nodes at 0, 1/2 and 1, and two linear
basis functions with unit integral over their own half interval and
zero integral over the other interval. Taking the tensor product with
one such integral factor represents E. Two integral factors represent B.
The Cartesian gather divides by the corresponding physical length or
area. The ascending-axis orientation gives the xz faces a negative
y normal.

The signed incidence matrices implement differences of endpoint values,
circulations around faces and boundary fluxes of volumes. Thus
$CG=0$ and $DC=0$ for the vertex gradient $G$, face curl $C$
and volume divergence $D$. A fine trace is reconstructed from the
coarse polynomial using point values and **integrals** of the appropriate
basis. The local restriction commutes with incidence, so these identities
include hanging degrees. B initialized as the curl of an edge potential
has discrete divergence zero. A torus also supports constant nonzero
circulations and fluxes. These can be represented without a periodic
scalar or vector potential.

The electric and magnetic metrics use the consistent tensor Gram
matrices, with physical scaling $h$ and $1/h$ respectively for
a cubic leaf. The constrained global metric is a sum of
$P_{\ell}^T M_{\ell} P_{\ell}$ over physical leaves. Each leaf is
assembled on its owner. The verification implementation uses cached
owner rows and replicated vectors summed across MPI ranks. The electric
Gram matrix is positive definite and is not diagonally dominant. Its
diagonal may precondition the linear iteration. A vacuum residual error
certificate uses the dual Gram norm $\sqrt{r^T M_E^{-1}r}$ or a bound
derived from a certified positive eigenvalue lower bound. These
calculations use the actual mesh and retain the signs and physical sizes
of the cochains. GMRES applies the full system matrix-free, using the
sparse incidence and metric actions and a particle gather, rotation and
scatter for the response.
[Implementation and geometry](compatible_field.h) ·
[Gram actions](compatible_field_metric.h) ·
[Field reconstruction and transpose](compatible_field_gather.h) ·
[Arnold, Falk and Winther, Acta Numerica 15](https://doi.org/10.1017/S0962492906210018) ·
[Gerritsma, Edge Functions for Spectral Element Methods](https://doi.org/10.1007/978-3-642-15337-2_17)

On a reference line let $l_a$ be the Lagrange polynomials at
$0,1/2,1$. For half interval $j$ define $u_j=-\sum_{a\le j}l'_a$,
where the prime is the physical derivative. Integrating $u_j$ on either
half interval gives the corresponding Kronecker delta. In a Cartesian
leaf the $x$ component of the electric basis is $u_j(x)l_b(y)l_c(z)$,
while a positive $x$-normal flux uses $l_a(x)u_j(y)u_k(z)$. Each leaf
therefore has 18 local electric and 12 local magnetic coefficients per
orientation. Neighbouring cells share traces. For example, advancing
one positively oriented face $f$ reads

$$
b_f^{n+1}=b_f^n-c\Delta t\sum_{a\in\partial f}\sigma_{fa}e_{m,a}.
$$

The incidence sign $\sigma_{fa}$ relates stored edge orientation to traversal
around the face. Summing this equation on a closed cell cancels every
edge twice with opposite signs, independent of timestep and linear-solver
accuracy. The polynomial metric determines dispersion and how a particle
samples those same integral coefficients. It enters Ampère through
$C^TM_B$, never as an extra division by face area in Faraday. The cost
is both additional independent field variables and a larger gather
during each particle-loaded Krylov action.

### Reconstructed whole-edge solver

This representation uses the same oriented circulation and flux laws with
one unknown per **whole** edge or face. It recovers a higher-order pointwise
field from neighbouring integrals. On the interval $[x_i,x_{i+1}]$,
form four cubic nodal polynomials $L_a(x)$ at the unwrapped physical
knots $x_{i-1},x_i,x_{i+1},x_{i+2}$. Number these knots $a=0,1,2,3$.
Given the three consecutive interval integrals $e_0,e_1,e_2$, choose
a primitive with samples $(0,e_0,e_0+e_1,e_0+e_1+e_2)$. Differentiating
its cubic interpolant gives the physical reconstruction

$$
I_j(x)=\sum_{a=j+1}^{3}L'_a(x),\qquad
E(x)=\sum_{j=0}^2 I_j(x)e_j .
$$

The primitive's additive constant cancels. Integrating the reconstructed
field over the central interval returns its stored circulation exactly
in polynomial arithmetic. Differentiating a reconstructed nodal scalar
is equivalent to first differencing its endpoint coefficients and then
reconstructing the integrals. Physical knot spacing appears in $L'_a$,
including on both sides of a width change. At a periodic seam the indices
wrap while the local interpolation coordinates remain unwrapped.

In three dimensions $E_x$ uses $I_x L_y L_z$ and $B_x$ uses
$L_x I_y I_z$, with cyclic permutations for the other components. E
coefficients have units of field times length, B coefficients of field
times area. The method uses positive Cartesian face normals for all three
components. The metric entries integrate products of physical basis
functions. Four-point Gauss quadrature in each coordinate integrates
the products of the cubic factors exactly on each piece. Separate
one-dimensional Gram actions apply their tensor product. The marker gather
evaluates at the actual displaced position and the current scatters
through the transpose of those same factors.

At a planar refinement transition, $P_k$ prolongs independent physical
$k$-form degrees to a virtual tensor grid. It evaluates coarse polynomials
at child nodes and integrates them over child intervals. $S_k$ selects
coincident nodes and sums child integrals, so $S_kP_k=I$. On the fine
transverse line the corrected point evaluation is
$R_f=R_f^0+(R_c-R_f^0P)S$. This gives $R_f P=R_c$ between interpolation
nodes as well as at them. The physical metric applies
$P_k^T M_{k,v}P_k$. Faraday uses $C=S_2 C_v P_1$, where $C_v$ takes
oriented differences on the virtual mesh. Ampère uses the dual action
with the same transfer and metric. Commutation of subdivision with
incidence preserves magnetic flux across the periodic cuts and the net
outward flux of each cell. Transpose scatter also preserves work across
the interface. These properties alone impose no bound on reflected waves.

At each step the owner caches the actual particle position stencil,
charge, velocity and rotation from the old magnetic field. A Krylov
application evaluates the exact electric Gram term, adjoint curl of
curl, and the gather–rotation–scatter response over those cached markers.
The default initial iterate is the previous full electric field. Right
preconditioning divides by the diagonal of the constrained electric
Gram matrix, including off-diagonal contributions inside $P^TMP$.
Restarted GMRES recomputes the original Schur residual before acceptance.
The optional compact-packet planar predictor supplies an initial iterate
only. The solver retains all transverse field and particle modes in its
accepted update. For the cold analytic uniform test even the first
iterate is the previous full field. The endpoint circulation and flux
remain authoritative. The code publishes reconstructed point samples to
the legacy AMPS buffers for diagnostics and sends the midpoint E and
cached old B to the ordinary full-orbit mover.

The implementation assumes a fixed Cartesian torus, cubic base cells,
one global timestep, normalized Gaussian units and at least four
periodic intervals along every axis of its reconstruction. General
octree patch intersections, bounded walls, embedded bodies and
distributed ownership of the field vectors require additional work.
[Line reconstruction](whole_edge_line.h) · [3-D metrics, transfer and incidence](whole_edge_slab_space.h) · [Full field and particle advance](reconstructed_step.h) · [Independent Fourier construction](../../../test/srcFastWave/oracle/whole_edge_modes.py)

### Composite-nodal solver

Three components of E live at each independent corner and three
components of B at each physical leaf centre. The prolongation $P$
evaluates the adjacent coarse leaf's trilinear field at each hanging
corner. If a source corner itself has a constraint, the constructor
substitutes its trace until the weights refer only to independent
masters. This construction uses the actual dyadic leaf widths and
rejects a jump greater than 2:1 even across a periodic seam. The
three-level linked geometry fixtures exercise this construction on
bounded and periodic AMPS trees. [Hierarchy tests](../../../test/srcGCCenterHalo/README.md#composite-nodal-hierarchy-checks)

The local curl
$C$ uses the difference of the two face averages in each direction,
each face average using four corners. Therefore $L=CP$. Its adjoint
scatters leaf-centred magnetic operands to corners with the same weights,
then folds hanging and periodic contributions. The electric metric is
the diagonal sum of the contributions $V_{\ell}/8$ from every corner,
weighted by the master trace. The magnetic metric contains one leaf
volume per component. On a uniform periodic box the magnetic values
used by the mover are formed by averaging the eight neighbouring
centres at each corner, followed by CIC at the particle. A uniform
guide is reproduced by both gathers. A varying B generally differs from
the native centre-trilinear gather. On the uniform periodic resting
equilibrium the native and composite-nodal methods nevertheless have the
same **linearized** cold-wave prediction. At the mixed interface the current
volume-weighted reconstruction reproduces constants. The bounded
closure has one-sided support at outer walls. The optional affine
projection corrects the centre weights by solving a three-by-three
covariance system for each master. Its weights preserve both the
constant and the first spatial moments in a local unwrapped chart.
The periodic fixture checks those moments and a sinusoidal interpolation
bound. A loaded resolved interface wave run must use the qualified
projection in both the response and the mover.

The transverse average multiplies each discrete derivative by a cosine
factor for each of its two transverse axes. At Nyquist in two axes
every component of the curl symbol vanishes. All three electric
polarizations there are static in vacuum. The analytic nightly carrier
lies along one axis and exercises a propagating mode. The assembled uniform nodal
operator has nullity $N^3+6N-2$ for even cubic periods and $N^3+2$
for odd cubic periods. The mass term gives the midpoint system a
positive electric metric even on those modes. GMRES applies the full
nodal system matrix-free. The nodal vacuum solve
uses symmetric volume scaling, equivalent to checking the residual
$\lVert M_E^{-1/2}r\rVert_2$ on the original integrated equations.
The independently recomputed residual is important at the small nodes
of a refined mesh.
[Nodal operator](composite_nodal.h) ·
[Fourier and residual tests](PERIODIC_EDGE_FACE_AND_COMPOSITE_NODAL_PROPOSAL.md)

For a leaf of widths $h_x,h_y,h_z$, with $\langle\cdot\rangle_{x+}$
the mean of its four positive-$x$ face corners, one Faraday component is

$$
(L e)_z=
\frac{\langle Pe_y\rangle_{x+}-\langle Pe_y\rangle_{x-}}{h_x}
-\frac{\langle Pe_x\rangle_{y+}-\langle Pe_x\rangle_{y-}}{h_y}.
$$

The other components follow by cyclic permutation. Writing $V_\ell$ for
leaf volume and $P_{ai}$ for the weight of master $i$ at local corner $a$,
the electric weight is $m_i=\sum_{\ell,a}(V_\ell/8)P_{ai}$ per component.
It is a lumped nodal volume. The current dual is computed by applying
the trilinear gather to $Pe$, then assembling the reverse local weighting
and $P^T$ at the masters. The reverse curl likewise multiplies the input
by $V_\ell$ before scattering. Omitting either the volume or the trace
transpose alters the field work at a coarse–fine interface.

On a uniform periodic mesh, after removal of the corner-to-centre phase,
the $x$ derivative in this curl has symbol
$i(2/h_x)\sin(k_xh_x/2)\cos(k_yh_y/2)\cos(k_zh_z/2)$.
This specifies both its low-wavenumber limit and its static grid-scale
modes. A magnetic component stored at a cell centre is a Cartesian
field value. The edge methods instead store oriented surface integrals.
Consequently raw B arrays across representations have different units
and sample locations. For wave comparisons, first reconstruct a common
Cartesian observable or compare each raw history to its own discrete
prediction.

#### Native full-orbit mixed-level guard

The standalone bounded native ECSIM matrix expresses a particle response
column by a Cartesian corner offset measured in the local cell width.
At equal spacing the offsets identify the same physical columns on both
blocks. If one block uses width $h$ and the other $h/2$, a unit offset
refers to two different physical points. The matching integrated
composite response would instead accumulate $H_p^T R_p H_p$ using a
common constrained particle row $H_p$. The native equal-spacing moment
packet has no representation for that trace.

The native standalone full-orbit path checks actual mixed-level
contacts before deposition and matrix construction in a non-uniform
build. It inspects all face and edge tiles and the eight corner contacts
of owned leaves. A topology generation change invalidates each rank's
local scan. An MPI reduction propagates the decision to ranks with no
interface leaves and the same refusal applies on one rank. The receipt
is `ECSIM_NATIVE_MIXED_LEVEL_UNSUPPORTED`. This check is scoped to the
standalone bounded full-orbit path. Periodic, coupled and guiding-centre
configurations use their own setup and exchange rules.

For the standalone equal-level native corner moment exchange, each rank
checks outgoing block IDs, reciprocal contacts and matching coordinates
of each face, edge or corner record. Ranks exchange byte counts with
zero for an absent peer before allocating receive payloads. A peer or
count mismatch raises `ECSIM_CORNER_MOMENT_ROUTE_MISMATCH`. The
unpacker checks the received count against the announced count before
applying data to the corners. A constrained mixed-level native advance
requires its own field and moment assembly.

#### Standalone bounded composite-nodal advance

The [compact P3 loaded field fixture](../../../test/srcFastWave/P3_B1_LOADED.md)
exercises a separate divergence-constrained vector and scalar-gradient
space through both bounded dispatches. Its midpoint electric gather and
transpose current use the same one-sided leaf derivatives, including
hanging-node weights. The test contract documents the assembled and
projected linear systems, the physical mover interface and independent
field and particle work checks.

The bounded full-orbit library takes ownership of the field advance when
the application calls `BoundedCompositeNodal::Enable`. Enable it
collectively after constructing and distributing the mesh, setting the
single global particle timestep, and initializing the mover and both
electric and magnetic field levels. Build the scalar host Lapenta2017
path with `AMPS_LINKED_COCHAIN_PUSH`. The configuration contains the
constant Cartesian electric and magnetic backgrounds, the exterior
reservoir drift for the comoving estimator, and the laboratory or
comoving source choice. All are in Gaussian NORM, with $c=1$. The
application continues to own the particle load, inflow and escape.
[Startup API](bounded_composite_nodal.h)

The advance supports a fixed bounded cube tiled by cubic cells of one
width or two with ratio 2:1. The comoving estimator on a mixed grid
requires the central refined cube with faces at one-quarter and
three-quarters of the box length. The laboratory current uses the
actual leaf chart without the velocity scratch grids. By default both
paths pin all three electric components on each outer face to the
prescribed constant vector $E_0$. This is a Dirichlet numerical
comparison boundary. The initial physical E and B, including their
history slots, must agree with the declared uniform backgrounds. The
solver refuses topology, owner or timestep changes, moving material
boundaries, native Gauss relocation and magnetic diffusion. The linked
driver for periodic or three-level verification uses a separate entry
point.

**Outer electric closures.** `Settings::openFields` and
`Settings::openFaces` select the closure of the six outer faces. Write
$e=E-E_0$ and $b=B-B_0$, and let $n$ be the outward normal.

- *Fixed* (`openFields = false`, the default): $e=0$ on every wall node.
  The wall rows are not part of the solve. Perturbations that reach the
  wall are reflected.
- *Characteristic* (`openFields = true`): the wall nodes stay unknowns
  and the incoming perturbation characteristic $e_t+n\times b$ is zero.
  The boundary term of the Ampère curl becomes the positive trace mass
  $\Gamma$, and the midpoint matrix is
  $D+s^2L^TV_BL+4\pi sK+s\Gamma$ with $s=\Delta t/2$. The closure
  matches a normally incident vacuum wave.
- *Per face* (`openFaces`, a mask with bit `2*axis+high`, default all
  six): $\Gamma$ is assembled from the selected faces only. A node on a
  face outside the set is fixed, also where it lies on a selected face
  as well (edges and corners). At start-up the advance checks for each
  face that the trace area equals the face area if the face is selected
  and is zero otherwise, and prints
  `ECSIM_BOUNDED_RADIATION_FACES_V1 open_mask= fixed_wall_nodes=` for a
  subset. The route `field_partition = owned` keeps every wall row and
  refuses a subset.

The closure is independent of the wall sample of B that the particles
see (next sections), but the two should be chosen together.
[Derivation and work ledger](../../../srcMoonPlasma/BOUNDARIES.md#electromagnetic-closure) ·
[how to choose the closure, the wall sample and the particle reservoirs](SETTINGS.md#boundary-conditions-of-a-bounded-wind-field-solver-and-particles)

Either bounded advance can opt into one stationary absorbing sphere
with `Settings::fieldThroughAbsorbingSphere`. This leaves
the full Cartesian field rows and cell volumes in place inside the
sphere. The old-B gather and the electric gather still use the same nodal
trace as the particle-response scatter. In a region of the body with no
particle support, the deposited current and response vanish, leaving the
vacuum Maxwell update. Near the surface, mobile shapes can overlap the
geometric boundary. The solver uses vacuum permittivity throughout.

On a fixed 2:1 mesh the sphere's bounding box, padded by one fine-cell
spacing on all faces, must fit inside the fine region. Endpoint
absorption thus uses the fine Cartesian mask. The trajectory contact
store uses an aligned, uniformly tiled fine subregion. The caller
registers its lower and upper limits before cell allocation. The
initializer verifies that each centre has exactly one physical owner.
The owner reduction then supplies the two stored charge levels to
the fine halo. A contact whose centre stencil would exceed the region
is an error. This keeps the centre-CIC deposit at the sphere on one
level while particle transport elsewhere crosses the refinement interface.

The field solve forms its implicit midpoint current for the full step
using particle positions at the start of the advance. In the default
trajectory geometry, the Lapenta2017 mover finds the first intersection
of its straight drift segment with the registered sphere. Deleting a
marker of represented weight $W_p$ increments the retained charge
density by $q_p W_p S_i(X_{\rm hit})/V_i$ using cell-centred CIC.
Integrating over owning cells recovers the signed impact charge because
$\sum_i S_i=1$.

In the optional endpoint geometry, the mover completes the drift and
resolves the endpoint's containing cell using the mesh. A cell is part
of the absorber when its centre lies strictly within the sphere radius.
Only the endpoint cell determines collection. An impact callback can
tally the marker's represented charge while it still has its launch
weight. This geometry supplies no first-contact position for a local
surface charge deposit. The two field solvers share this particle
boundary path. Collected charge is diagnostic in both geometries.
Dielectric polarization and the static electric response to accumulated
surface charge require separate coupling and tests.
[Uniform setup](SETTINGS.md#uniform-bounded-wind-with-an-absorbing-sphere) ·
[Refined setup](SETTINGS.md#bounded-wind-with-a-refined-patch-around-the-sphere)

The library enumerates the active, physical AMPS leaves and translates
their lower corners into a finest-spacing integer chart. Each volume
appears once and each leaf has one MPI owner. All ranks retain the same
electric and magnetic vectors, leaf volumes and hanging trace. The
corner-to-master trace $P$ and the leaf curl $L$ are assembled once.
Owner-local cells retain only the particle response and their references
to the topology. MPI sums the owner deposits and response actions.
Replicated vectors bound the current implementation to cases whose
field and Krylov storage fit on each rank.

Let $e=E-E_0$ and $b=B-B_0$, with $B_0$ the constant magnetic
background. $D$ is the diagonal electric volume above and $V_B$
contains the physical leaf volumes for B. For particle $p$, $H_p=S_pP$
is trilinear CIC on the particle's leaf composed with the master trace.
It is evaluated at the stored half-step position. By default the older B is
volume-averaged from centres to masters and gathered with $H_p$. The
[magnetic sampling options](#magnetic-sampling-on-the-bounded-mesh)
below supply an alternative $B_p^n$ in the same equations.
For represented number $W_p$, signed species charge $q_p$,
mass $m_p$, and $s=\Delta t/2$, define

$$
a_p=sq_p/m_p,\quad
t_p=a_p B_p^n,\quad
R_p z=\frac{z+z\times t_p+t_p(t_p\cdot z)}{1+t_p\cdot t_p}.
$$

The midpoint laboratory velocity is
$R_p[v_p^n+a_p(E_0+H_p e_m)]$. The integrated particle response to
$e_m$ is $K=\sum_p q_p W_p a_p H_p^T R_p H_p$. On each leaf the
implementation caches the 36 unordered products of the eight CIC
weights multiplied by their summed $3\times3$ rotations. The corner
pair is symmetric in its scalar shape product. The Cartesian
rotation remains nonsymmetric. In an operator application, the
solver prolongs through $P$, applies these local tensors, and folds
back with $P^T$. This applies the same response as direct particle
gather and scatter with the state frozen at the start of the step.

With the laboratory source, $j_0=\sum_p H_p^T q_pW_p R_p(v_p^n+a_pE_0)$.
The comoving estimator subtracts $H_p U + a_p H_p E_{\rm mot}$ inside
the rotation in $j_0$. The mass and momentum deposited with $H_p^T$
are summed globally before taking their ratio, with zero raw velocity
at zero mass. The estimator applies separable $[1/4,1/2,1/4]$ passes
at strides 1, 2, 1, 2, 1 along each axis. It doubles the inward
sample on a physical face and uses the ambient drift beyond the
domain. The mixed estimator reconstructs raw fine values with the
master trace before smoothing. It filters the coarse chart first,
extends its values trilinearly into fine stencil ghosts, and retains
the filtered fine result only at strictly interior fine masters.
By default $E_{\rm mot}=-U\times B_g^n$ at the masters, with $B_g^n$
the volume-projected old B. The comoving choice changes the Maxwell
source while the mover still uses the total laboratory fields.
The signed work of the omitted current is recorded separately.
[Drift stencil](composite_nodal_drift.h)

Faraday gives $b_m=b^n-sLe_m$. Substitution into Ampère gives the
integrated electric equation on free rows

$$
\big[D+s^2L^TV_BL+4\pi sK\big]e_m
=D e^n+s L^T V_B b^n-4\pi s j_0.
$$

The matrix-free solve uses $y=D^{1/2}e_m$, GMRES with restart length
60 and a 250-column budget. The perturbation $e^n$ initializes the
iterate. The accepted free-row residual is recomputed with the
original operator and scaled by the volume-weighted right-hand side.
The acceptance limit is $10^{-10}$. The update is
$e^{n+1}=2e_m-e^n$ and $b^{n+1}=b^n-\Delta t\,Le_m$. For the free-row
residual $r=Ae_m-f$, the perturbation field-energy ledger checks
$\Delta W_{\rm field}+\Delta t\,e_m^T(j_0+Ke_m)-2e_m^Tr/(4\pi)$.
The comoving path independently compares its particle-sampled source
work with the assembled current work. Each normalized defect is
bounded by $2\times10^{-11}$. These checks cover the midpoint coupling
and the linear solve in the prescribed box.

`PIC::TimeStep` invokes the linked field update once before the ordinary
AMPS mover. The mover receives the exact gathered midpoint total E
and older B saved for the response. The sampler is cleared after the
push. When AMPS has completed MPI exchange and inlet insertion, the
backend checks that every particle assembled at step start received
one push. The next deposit traverses the new owner lists. The
authoritative master fields and B levels stay in the backend. It also
publishes Cartesian field values to the AMPS observer buffers.
[Field advance](bounded_composite_nodal.cpp) ·
[Timestep dispatch](../pic_time_step.cpp)

#### Magnetic sampling on the bounded mesh

The two bounded full-orbit solvers share the same magnetic sampling
[plan](bounded_magnetic.h) and [particle source](bounded_composite_nodal.cpp).
The choices below affect the rotation matrix $R_p$, hence the deposited
current, the electric response matrix and the force in the mover. They
operate on the old field **before** the electric solve. The cell-centred
magnetic field remains a Maxwell unknown advanced by Faraday's law.
A field dump of a boundary cell can therefore differ from the vector
used by a particle exactly on its outer face.

**Default projection.** Let $\ell$ index active physical leaves of volume
$V_\ell$, $a$ one of their eight corners and $i$ an independent electric
node. The scalar row $P_{\ell a,i}$ is the hanging-node trace applied
component by component. With $b_\ell=B_\ell^n-B_0$, the magnetic
perturbation at a master is

$$
d_i=\sum_{\ell,a}\frac{V_\ell}{8}P_{\ell a,i},\qquad
\bar b_i=\frac{1}{d_i}\sum_{\ell,a}\frac{V_\ell}{8}P_{\ell a,i} b_\ell .
$$

This reduces to the eight-centre mean in a uniform interior. At a wall
only interior donors contribute. The default corner value is
$B_{\ell a}=B_0+\sum_i P_{\ell a,i}\bar b_i$. Both sides of a hanging
interface then use the same constrained trace. This is useful as a
continuous reference.

**Prescribed magnetic samples at the box boundary.** The selected
faces replace $\bar b_i$ by zero before gathering. All three components
of the resulting wall sample equal the prescribed background $B_0$.
If the imposed electric field is $E_0=-U_0\times B_0$ in normalized
units, a particle moving with $U_0$ sees zero Lorentz force there.
An interior-only magnetic average at the same fixed electric wall
instead leaves a force $q_p U_0\times\bar b_i$. This can feed back
through the particle current, especially at the outflow. In the last
cell the change is weighted by the particle's corner shape. The operation
adds no magnetic damping, changes no particle loss rule and imposes no
condition on the sphere. A prescribed sample alone does not establish
a transparent wave boundary.

**Ghost-cell samples at the box boundary.** Behind each selected face
one mirror layer of ghost cells is taken to hold the background, i.e.
$b=0$. A wall master $i$ that lies on $m_i$ selected faces
($m_i=1,2,3$ for a face, an edge and a corner) then averages over its
interior donors and their ghost images, which are $2^{m_i}$ times as
many cells of the same volumes:

$$
\bar b_i^{\rm ghost}=2^{-m_i}\,\bar b_i .
$$

No ghost value is stored and the Maxwell step is unchanged. A node on a
prescribed face stays prescribed, and a face cannot be both prescribed
and ghost. The sample is consistent with the field solve where the wall
electric field is fixed: with $e=0$ on the wall nodes and on the
exterior corners of a ghost cell, Faraday's law leaves the ghost cell at
$b=0$. The discrete divergence of the cell field at a wall node, taken
over the interior and ghost cells around it, then keeps its initial
value of zero, so the field interpolated to the particles in the cells
touching the wall is free of divergence. Neither the interior average
nor the prescribed sample has this property. On a face with the
characteristic closure the wall electric field changes and a background
ghost layer is an imposed sample. When ghost faces are selected the
advance prints `ECSIM_BOUNDED_MAGNETIC_GHOST_V1 ghost_mask= ghost_nodes=
electric_wall=`, with `fixed`, `characteristic` or `mixed` for the
electric closure. The route `field_partition = owned` forms its own
nodal B without this scaling and refuses ghost faces.

**Level-local magnetic samples at a fixed 2:1 interface.** Build a
temporary coarse representation by keeping physical coarse values and
volume averaging the eight children for a covered parent,
$b_C=\sum_{f\subset C} b_f/8$. Keep physical fine values. For each
missing fine centre required by the eight-point average, interpolate
the temporary coarse field at that centre. With coarse spacing $H$ and
coarse centres $X_C$, this is

$$
b_f^{\rm ghost}(x)=\sum_C b_C
\prod_{d=1}^3\max\left(0,1-\frac{|x_d-X_{C,d}|}{H}\right).
$$

The eight nonzero tensor weights use $3/4$ on the nearer side and $1/4$
on the farther side of each axis. The corner sample is $B_0$ plus
the mean of the eight surrounding centres **on the particle's level**.
The operation preserves constants and affine fields at faces, edges
and corners of the patch. Curved data can give distinct fine and coarse
values at the same point. Interior corners retain their original
stencil. The patch needs a collar at least one coarse cell wide,
so all interpolation donors are internal to the physical box.

**Interaction with the comoving source.** Write $S_{pa}$ for the
eight particle CIC weights and $U_{\ell a}=\sum_i P_{\ell a,i} U_i$
for the already filtered velocity. At each level-local interface corner
form the cross product with that side's magnetic sample. In NORM units
($c=1$) the particle receives

$$
B_p^n=\sum_a S_{pa} B_{\ell a},\qquad
E_{{\rm mot},p}=-\sum_a S_{pa}(U_{\ell a}\times B_{\ell a}).
$$

The latter replaces $H_p E_{\rm mot}$ on these corners. Taking the
cross product after averaging would introduce cross terms between
different corners. Elsewhere the original master product and trace
apply. The velocity filter, electric interpolation $H_p$, scatter
$H_p^T$ and curl $L$ stay fixed. The mover uses the saved $B_p^n$ and
the total midpoint electric field. Only the comoving current source
uses the motional subtraction.

The plan constructs its donor indices once from the physical leaf
catalogue, ignoring MPI images. Each deposit refreshes the restricted
parents before the fine ghosts and finishes both before workers read
the samples. No interpolation scratch is advanced in time. The
fixed-mesh assumption is essential to reusing those indices.
See the [runtime settings and test commands](SETTINGS.md#bounded-magnetic-sampling).

#### Empty refined wind comparison

The `--bounded-wind` entry in the full-orbit test driver exercises the
same startup API and the ordinary AMPS particle loop. Its mixed mesh
refines the region containing the future body centre. It leaves
plasma and fields everywhere in the box. In the fine-weight case
the fixture draws one marker per octant of each geometric fine cell
and an independent Maxwellian velocity for each species at that
position. A coarse leaf contains eight such fine cells. Each marker
represents $n_0 h_f^3/8$ particles per species and conservative weight
transport preserves that number through cell and rank crossings.
The +x reservoir uses Poisson arrivals on a physical fine lattice
of inlet tiles at the matching represented weight. The mean per
tile and species is $n_0 h_f^2\Delta t\langle v_{\rm in}^+\rangle/W_f$.
Keys for random draws use physical indices and intervals. The
independent sampling changes marker count and weight while holding
the prescribed represented density and mean inlet flux fixed.

The wind driver is in `test/srcGCUniformOscillation`. To configure it,
start from the [full-orbit NORM deck](../../../input/test/fo-application-screen-norm.input).
Retain `MoverIntegratorMode=Lapenta2017` and single global timestep.
Set `ParticleWeightMode=SpeciesLocalParticleWeight` in `#main`.
In `#General`, set `MeshType=non_uniform`, `BlockCells=4,4,4`,
`define _PIC_BC__PERIODIC_MODE_ _PIC_BC__PERIODIC_MODE_OFF_` and
`define AMPS_LINKED_COCHAIN_PUSH _PIC_MODE_ON_`. Use a scalar host
build. The native bounded relative-current companion uses
`MeshType=uniform` with the same block size. Run each command from a
fresh directory containing `PT/plots`. The comparisons used seed 8054.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind composite-nodal mixed-cold 16 1 .10 fine 8054
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind composite-nodal mixed-wind 16 50 .10 fine 8054
```

Use `original` for the eight-per-leaf reference population. On a uniform
companion use `wind 32` to match the fine spacing in the `mixed-wind 16`
patch. For the native bounded relative-current reference use `native`
with the uniform full-orbit build and the same uniform case. Native
bounded corner publication currently requires a uniform configuration.
Its coarse–fine ownership, stencil and transpose scatter require a
qualified mixed-mesh extension before a native refined comparison.
For diagnostic use, `composite-nodal-lab` and `native-lab` select
the laboratory current. On the mixed fixture, the laboratory native
path reaches the existing corner exchange directly. The four-rank
trial stopped in the current and mass-matrix boundary exchange before
the first electric solve. The one-rank diagnostic exercises the same
mesh without the cross-rank exchange. Native mixed-mesh qualification
requires verified current and field coupling across ranks.
[Wind driver](../../../test/srcGCUniformOscillation/bounded_wind_comparison.h) ·
[Native ownership contract](bounded_full_orbit_fields.h)

#### Fixed AMR charge diagnostics and the static-field hold

The compatible edge/face charged-cavity control uses the same AMPS leaf
geometry and hanging traces as the compatible Maxwell tests. The scalar
potential lives on independent quadratic nodes. Edge and face values are
oriented electric integrals and magnetic fluxes. With $G$ the vertex-to-edge
incidence, $C$ the edge-to-face incidence, and $M_E$ and $M_B$ the
owner-assembled Gram matrices, the initializer solves

$$
(G^TM_EG)_{ff}\phi_f=4\pi q_f-(G^TM_EG)_{fD}\phi_D,\qquad
e=-G\phi .
$$

The right-hand side carries integrated charge moments in the same scalar
tests as $G$. The input scalar trace fixes the electric tangential trace.
Full-column $CG=0$ includes the wall columns, and free scalar variation
has zero prescribed tangential electric trace. This makes the manufactured
electrostatic field a fixed point of the midpoint Maxwell advance. The
compact test compares the initializer result with the independently
integrated gradient of a known continuum potential before advancing.

For prescribed contact, split each supplied straight path at a leaf
boundary and end it at the contact point. Three-point Gaussian
integration gives the oriented current impulse $I$ in the electric dual:
an edge shape is linear along its oriented axis and quadratic along
each transverse axis. The basis and its adjoint give
$G^T I=q_{\rm end}-q_{\rm start}$ for the same scalar scatter. With
Gaussian NORM and $c=1$, the bounded midpoint system on free electric
rows is taken from

$$
\bigl(M_E+(\Delta t/2)^2C^TM_BC\bigr)e_m
=M_Ee^n+(\Delta t/2)C^TM_Bb^n-2\pi I .
$$

The field ledger measures $\Delta U_{\rm EM}+e_m^TI$ for homogeneous
PEC. After the imposed impulse, the weak charge determines the
charge-supported component on the exact compatible space. The control
compares that component with an initializer driven by the terminal
charge and measures the remaining quadratic wave energy. Shell runs
report continuum monopole and dipole differences and angular quadrature
sensitivity separately. This is a linked edge/face reference on fixed
AMR. The compatible composite-nodal interface, persistent mixed-mesh
surface store and nonlinear contact feedback are separate production
gates. [Implementation](compatible_electrostatics.h) ·
[Linked cases](../../../test/srcGCCenterHalo/README.md#compatible-charged-cavity-on-the-fixed-amps-hierarchy) ·
[Verification proposal](CHARGED_SPHERE_AMR_VERIFICATION_PROPOSAL.md)

The P3 offline nodal experiment changes the electric basis. Let $L_f$
be the cell curl on the free electric rows of the grounded cavity and
$T$ a volume-metric orthonormal basis of the complement of $\ker L_f$.
For continuous scalar basis functions $w_a$ with the mesh hanging
constraints, reconstruct the electric field as
$$
E_h(x)=\mathcal I_{\rm node}(x)T a+\sum_j p_j\nabla w_j(x).
$$
The curl in coefficient coordinates is $[L_fT,0]$. Its free nullity
equals the rank of the scalar gradient block after removing any scalar
gauge. The full electric Gram matrix $M$ integrates products of both
sets of basis functions over the physical leaves. The cross terms
$M_{Tg}$ and $M_{gT}$ couple their electric energy. Even a source-free
wave sees these terms through the reduced mass
$M_{TT}-M_{Tg}M_{gg}^{-1}M_{gT}$. For a prescribed path, scattering
the path integral using the transpose of the reconstructed electric
basis gives $G^TI=q_{\rm end}-q_{\rm start}$, where each weak charge
uses $q_j=\sum_p Q_p w_j(x_p)$ plus the corresponding retained
charge. This places charge delivery and work in the same field space.

The grounded cavity allows normal electric wall reactions. The current
wind wall constrains all three electric components, so the free scalar
gradients would have to vanish in the normal direction as well. The
tested continuous scalar space violates that constraint. Restricting
the gradients to remove that trace also loses part of the tested weak
charges. The compact experiment therefore supports separate cavity
verification and leaves the wind field representation and mixed-mesh
relocation open. [Enriched-space equations, test criteria and reproduction](../../../test/srcFastWave/P3_ENRICHED_NODAL.md)

Let $D=\operatorname{diag}(m_i)$ repeat each electric master volume for
its three components, and let $V_B$ repeat each leaf volume for its
three magnetic components. Here $H$ returns the geometric leaf-average
electric divergence. For a cubic leaf of width $h_\ell$,

$$
(He)_\ell=\frac{1}{4h_\ell}\sum_{a,d}\operatorname{sgn}(a,d)(Pe)_{\ell a,d}.
$$

The corner sign in each direction selects outward flux. Each face
integral is its trilinear corner mean times its area. Geometric
Gauss's law measures $He-4\pi\rho$ with charge density per physical
leaf volume. From the integrated Ampère equation
$D\dot e=cL^TV_B b-4\pi j$ its vacuum derivative is
$cH D^{-1}L^TV_B b$. This composition vanishes on the uniform periodic
mesh. It can be nonzero on mixed leaves and at bounded wall rows, so the
geometric residual is a diagnostic there. The stationary source fit
and the vacuum advance obey different conditions. [Operator audit](MIXED_MESH_CHARGE_AND_SURFACE_FIELD_PROPOSAL.md)

For a specified electrostatic target $g$, a stationary solution at
fixed boundary potential requires $Le_*=0$ including its prescribed
wall lift. With all wall components free, its best possible global
field error is

$$
d(g)=\min_{Le=0}\frac{\|e-g\|_D}{\|g\|_D}.
$$

Setting $T=V_B^{1/2}LD^{-1/2}$, every vector $z=T^Ty$ is perpendicular
to the mass-scaled null space. Thus
$|z^TD^{1/2}g|/(\|z\|_2\|g\|_D)$ is a lower-bound witness in exact
arithmetic. The oracle evaluates it in binary64 and reports the free-wall
zero field as a feasible upper bound. A tight regional certificate needs
a feasible primal trial and a dual witness, including rounding and the
boundary data. The shifted patch has large tangential-dipole
approximation error even with all wall components free.

The sampled-field hold uses $e^0=g,b^0=0$, Gaussian NORM units and zero
current. With $s=c\Delta t/2$, it solves

$$
(D+s^2 L^T V_B L)e_{1/2}=De^n+s L^TV_B b^n,\qquad
e^{n+1}=2e_{1/2}-e^n,\qquad b^{n+1}=b^n-2sLe_{1/2}.
$$

The sparse reference applies Jacobi-preconditioned CG to the equivalent
SPD system $I+s^2T^TT$, then recomputes the residual $r$ on the integrated
rows. The signed energy discrepancy attributable to $r$ is
$-2e_{1/2}^Tr/(4\pi)$. The endpoint error in the combined electric and
magnetic mass norm due to this step's solve is bounded in exact
arithmetic by $2\|D^{-1/2}r\|_2$. The oracle records the accumulated
solver-only estimate and the energy ledger. Time discretization and
field-storage rounding are separate sources of error. Midpoint rotates
each nonzero singular pair of $T$ by $2\arctan(s\sigma)$ each step.
Small nonzero $\sigma$ delay changes in the sampled field. Their
arithmetic time mean tends to the curl-free projection for this
unforced system even while the instantaneous field oscillates.

To measure excess from AMR, the reference uses the same analytic field,
physical cube, timestep, and all-free wall closure on the mixed and
uniform-fine meshes. At each shared physical master it subtracts the
two electric error vectors component by component. It reports the
per-component probe RMS and maximum vector magnitude in units of
$E_{\rm ref}$ across the interface band, fine interior and coarse exterior.
For body-centred position $x$ and $a=R/2$, use
$g_0=x/(|x|^2+a^2)^{3/2}$ and
$g_1=3(p\cdot x)x/(|x|^2+a^2)^{5/2}-p/(|x|^2+a^2)^{3/2}$,
with unit dipole $p=\hat z$. These are negative gradients of the
softened monopole and dipole potentials. Their normalizations are
$E_{\rm ref}=R^{-2}$ and $E_{\rm ref}=R^{-3}$. The shared-master
comparison gives each selected probe equal weight. Signed maps preserve the location and
time of the largest paired deviations. The global $D$-norm error of
each mesh, measured on its own lattice, answers the absolute-error
question. A similar global peak can coincide with a larger local
AMR excess later in the hold.

The linked PEC fixture separately advances an exact static field for
eight steps. Its manufactured initial field is one normalized column
of $D^{-1}H^T V$ supported on a cell strictly within the uniform portion
of the hierarchy, where $V$ contains scalar leaf volumes. The signs
are $-1$ and $+1$ on each pair of opposing corners for the corresponding
component. The differences and transverse averages commute in that
uniform region, giving $Le^0=0$. Homogeneous PEC data constrain
tangential components only. The oracle compares every stored electric
and magnetic value to the exact stationary solution. Omission and
reversal of the seed give known discrepancies of one and two source
amplitudes. This fixture verifies field and wall wiring for a
representable manufactured charge.

The prescribed-particle companion uses the actual AMPS mover, sphere
contact callback and particle exchange. In zero applied fields the
radial path reaches the sphere at $t=\mathrm{gap}/|v|$. With gap $5/128$,
speed $1/4$ and $\Delta t=1/8$, the arrival is one quarter of the way
through push two. Each event credits the fixture record with signed
represented charge $Q=q_s w_s$ and first moment
$Q(x_{\rm hit}-x_{\rm centre})$ in body coordinates. Live particles are
counted independently after exchange. The unequal-charge and miss
controls check both signs and destination geometry on uniform coarse,
centred mixed and uniform fine. This record is local verification of
absorption and its charge bookkeeping.

For the same prescribed paths, the diagnostic applies the nodal
transpose scatter to the launch velocity, $\Delta t\,S_p^T Qv$, where
$S_p$ includes hanging-node traces. Summing the grid current over
masters returns $\Delta t\,Qv$ because the weights sum to one.
The physical charge dipole is the sum of mobile and retained moments.
For a marker absorbed at fraction $f$ of its push, its dipole changes
by $f\Delta t\,Qv$. The difference is the untravelled conduction-current
tail $(1-f)\Delta t\,Qv$, with units of charge times length. The scorer
checks its direction, amplitude and step by species, using the measured
dipole change and the analytic radial trajectory as independent checks.
The Q5a self-consistent, cell-resolved ledger requires a separate run.

Dynamic coupling of real retained charge requires the same integrated
test moments for bulk and surface values, and a compatible current.
For a viable weak gradient $G$ with $LG=0$ and homogeneous test traces,
$-G^TDe=4\pi q$ and the two-push continuity condition is
$(q_k-q_{k-2})/2=\Delta t\,G^Tj_{1/2}$ after consistent wall and source
terms. Here $j_{1/2}$ is the integrated current including the plasma
mass response. A change $\delta j$ contributes
$\Delta t\,e_{1/2}^T\delta j$ to particle work and requires a matching
particle or material energy term. The physical surface scatter,
dynamical coupling and restart remain open. The centred fixture has
wiring and diagnostic evidence. Charged-surface accuracy requires
application force and impulse allocations and matched histories through
the specified duration on the application boundary closure.
[Run commands](../../../test/srcGCCenterHalo/README.md#mixed-amr-charge-wiring-and-vacuum-hold) ·
[Evidence and gate status](../../../test/srcFastWave/STATUS.md)

#### Composite-nodal preconditioning

In the verification drivers, let $s=\Delta t/2$ in Gaussian NORM units with
$c=1$. The midpoint unknown $e_m$ contains the free electric components at
the master nodes. The integrated field system is

$$
A e_m=f,\qquad
A=K_{\rm vac}+4\pi s^2\sum_p \frac{W_p q_p^2}{m_p}H_p^T R_p H_p,\qquad
K_{\rm vac}=M_E+s^2 L^T M_B L .
$$

Here $H_p$ gathers the constrained trilinear field at the actual marker
position, $W_p$ is its represented population, and $R_p$ is the
full-orbit rotation at the marker's old gathered B. GMRES uses a right
preconditioner $B^{-1}$. An Arnoldi column applies $A B^{-1}$ to its basis
vector, and the solution update uses the preconditioned vectors to recover
the physical $e_m$. The solver recomputes $f-Ae_m$ with the full
particle-loaded operator for acceptance. Faraday and the mover then use
the accepted midpoint field. [GMRES implementation](compatible_field_krylov.h) · [Fast-wave matrix-free solve](../../../test/srcFastWave/periodic_fields.h)

**Periodic `.in` selection.** In the analytic fast-wave verification build,
pass a separate runtime file such as `method.in`. The repository
provides a `composite-nodal-<arm>.in` for each choice below. Copy the
chosen file into the run directory as `method.in`, or pass its path
directly in place of `method.in`. Rank zero reads it and broadcasts the
selected option to all ranks. [Tracked method inputs](../../../input/test/ecsim-method)

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
  preconditioner = volume
#end ecsim_method
```

| Value of `preconditioner` | Applied right inverse |
| --- | --- |
| `archived` or omitted | The uniform `--analytic-fast-wave` entry uses the Fourier inverse of $K_{\rm vac}$. Translation invariance reduces the inverse to one $3\times3$ Cartesian block per spatial wavevector. The `--analytic-fast-wave-amr` entry uses the electric-volume inverse, including on its uniform control meshes. |
| `identity` | Returns the input vector unchanged. This is the unpreconditioned control. |
| `volume` | Divides each component by its positive lumped master-node volume, $z_i=r_i/(M_E)_{ii}$. The volume includes constrained contributions from neighbouring fine leaves. This uses field geometry and is defined in vacuum. |
| `vacuum-diagonal` | Inverts the diagonal of $K_{\rm vac}$. It adds the diagonal contribution of the volume-weighted curl product to the electric volume. |
| `scalar-jacobi` | Inverts the diagonal of the loaded symmetric reference operator $A_{\rm ref}$ described below. |
| `point-jacobi` | Inverts the principal $3\times3$ block of $A_{\rm ref}$ at each periodic master. It retains electric-component coupling at the same master and applies the stored Cholesky factors by triangular substitution. |

For the two loaded choices, the driver sums the represented population
of each species over owned physical markers in each leaf. It freezes
those populations at the first solve and uses the initial axial guide
$B_0\hat z$. With $t_j=s q_j B_0\hat z/m_j$ for species $j$, the
reference uses the symmetric rotation $(I+t_jt_j^T)/(1+t_j\cdot t_j)$.
Each pair of local corner basis functions has a mean product given by
the product of three one-dimensional factors. Each factor is $1/3$ for
equal endpoints and $1/6$ for opposite endpoints. Applying the hanging
trace on both indices gives $\overline{\phi_i\phi_k}_\ell$, the mean
product of the two master basis functions in leaf $\ell$. Its reference
plasma contribution to the Cartesian block for masters $i,k$ is

$$
4\pi s^2\sum_j
W_{\ell j}\frac{q_j^2}{m_j}\,
\overline{\phi_i\phi_k}_\ell\,
\frac{I+t_jt_j^T}{1+t_j\cdot t_j}.
$$

$W_{\ell j}$ is the integrated leaf population. The basis product
includes cross terms from different fine corners constrained to the same
master. The curl contribution likewise uses the combined master
coefficient in each leaf row before taking products. The sum on top of
$K_{\rm vac}$ defines $A_{\rm ref}$. The C++ Jacobi setup assembles only
the diagonal or the same-master blocks it will invert. Every physical
application of $A$ uses the moving marker positions and the full
magnetized rotation.
[Reference assembly and local inverses](../../../test/srcFastWave/nodal_point_preconditioner.h)

With the `test/fast-wave-analytic-compact` executable and the example
`method.in` above in a fresh run directory, the four-step interface
test runs as follows.

```sh
mkdir -p PT/plots
OMP_NUM_THREADS=1 mpiexec -n 4 ./amps --analytic-fast-wave-amr \
  method.in compact-interface mixed 128 2 4 1200 > run.log 2>&1
```

The numeric arguments are steps per wave period, signed amplitude
index, number of steps, and total GMRES column budget per solve. The
separate uniform analytic build uses `--analytic-fast-wave`. When
replay data are needed, add `dump_pre_solve = on` in the same block to
capture the pre-solve fields, RHS and owner-local markers at steps 1
and 4. It defaults to `off`. Enabling dumps or selecting a value other
than `archived` produces one `FW_NODAL_PC` record per step with the
applied arm, Arnoldi columns, actual operator and candidate calls,
true residual and timings.
These two keys belong to the analytic fast-wave driver. The shared
`ecsim_method` parser accepts only `method`, and general application
input support for preconditioner selection is pending.
[Build and scorer commands](../../../test/srcFastWave/README.md) · [Shared method parser](field_method_input.h)

The Table target `test_analytic_fast_wave_amr_composite_nodal_preconditioners`
builds the compact verification executable once and checks the five
explicit inputs on the four-step slab. It verifies the applied
preconditioner at every solve, then runs the standard compact wave scorer.
Set `NODAL_PC_ARMS` on the make command line to run a subset. [Table commands and output](../../../test/srcFastWave/README.md#run-the-table-preconditioner-comparison)

**Bounded cavity and absorbing sphere.** The bounded verification
executable built with `gc-coupled-amr-norm.input` uses the volume
inverse by default. Select `volume`, `C-point`, or `C-patch` with
`AMPS_CAVITY_PC`. The cycles also require
`AMPS_CAVITY_CYCLE_FILE` to name the matching prebuilt hierarchy.
For example, run the small central-patch sphere fixture from a fresh
directory with the bounded executable at `./amps`.

```sh
mkdir -p PT/plots
OMP_NUM_THREADS=1 AMPS_CAVITY_BODY=absorb AMPS_NODAL_B_GATHER=affine \
  AMPS_CAVITY_PC=volume mpiexec -n 4 ./amps --nodal-cavity-central
```

For either cycle, choose its name in `AMPS_CAVITY_PC` and give the
corresponding sphere-specific `C-point.bin` or `C-patch.bin` as
`AMPS_CAVITY_CYCLE_FILE`. The cavity oracle generates these files with
`--cycles` and `--sphere-cycles`. It also generates separate body-free
hierarchies. The driver checks the file's mesh ordering, free rows,
timestep, loading parameters and a deterministic reference action before
using it. The applied choice is reported in `PC_CAVITY_ARM`. The sphere
removes particles at contact while the Maxwell field mesh covers the
whole box. Its electric volume therefore uses physical leaf volumes even
in the interior. At the conducting outer walls the solver eliminates
prescribed tangential E, retaining normal E at a wall-face interior.
[Bounded driver](../../../test/srcGCCenterHalo/nodal_pc_cavity.h) · [Hierarchy generation and run commands](../../../test/srcFastWave/NODAL_PRECONDITIONERS.md#bounded-cavity-and-absorbing-sphere)

Both V-cycles apply one damped sweep, a Galerkin coarse correction and
one damped post-sweep. With trilinear prolongation $Q$ and smoother $S$,
the sequence on a residual $r$ is

$$
\begin{aligned}
z_0 &= \omega S r,\\
z_1 &= z_0 + Q(Q^T A_{\rm ref}Q)^{-1}Q^T(r-A_{\rm ref}z_0),\\
z_2 &= z_1 + \omega S(r-A_{\rm ref}z_1).
\end{aligned}
$$

The point cycle solves one principal block per node. The patch cycle
solves overlapping principal blocks on incident-leaf vertex stars and
weights restriction and prolongation by the inverse square root of
the overlap multiplicity. The Python hierarchy builder sets $\omega$
from a guarded upper bound on the spectral radius of $S A_{\rm ref}$.
The C++ driver reads sparse reference and smoother rows, prolongation
and the factored coarse solve. The bounded acceptance checks both the
ordinary and inverse-volume-weighted residual on the physical system.
[C++ cycle application](../../../test/srcGCCenterHalo/nodal_cavity_cycle.h)

**Offline comparison arms.** The Python studies apply two damped
point-block sweeps with a reference residual update between them.
The separate Schwarz fallback uses overlapping factored subdomains
and an additive global coarse correction. Run the manufactured study
with `--fallback` to select the latter. These two arms use the
offline test harness and have no `.in` keywords. The linked periodic
and small bounded sphere measurements favoured the electric-volume
inverse on elapsed time. Target-size bounded and distributed timing
qualification are pending. [Offline implementation](../../../test/srcFastWave/oracle/nodal_preconditioners.py) · [Verified results and scope](../../../test/srcFastWave/NODAL_PRECONDITIONERS.md#evidence-and-decisions)

### Boundary topology and selection

The three experimental methods share the host Lapenta2017 mover. Periodic
field keys reduce the anchor coordinate modulo the physical period and
keep the unwrapped leaf geometry for local basis operations. The
periodic images of a refined AMPS block receive the same refinement.
Before transport or exchange, the pair table checks that translated
image bounds and physical leaf level agree. Image blocks provide routing
and halo data. The field rows and metrics integrate each physical leaf
only once. Ordinary exchange followed by periodic particle exchange
routes the marker to its real owner. That owner supplies the next
response. The replicated verification approach limits the practical
size of these test cases.

The centre-halo verification driver's bounded input defaults to bounded
topology. Its periodic deck accepts `topology = periodic-xyz` in the
`amr_crossing: fixture` block alongside the chosen `ecsim_method:
full_orbit` block. In the separate fast-wave comparison build choose
the method with `--ecsim-method method.in`. That file contains just the
method block. The ordinary fast-wave build keeps its native Table entry.
The uniform nodal and half-edge comparison builds use a right preconditioner obtained from the
uniform periodic Maxwell operator. Translation by one physical cell
diagonalizes its cell-to-cell action in Fourier space. Each wavevector
still has coupled degrees within a cell. This gives a 3-by-3 nodal
block or a 24-by-24 edge block. The edge/face preconditioner also
includes the uniform isotropic particle response estimated from the
loaded physical population. The exact nonuniform, magnetized response
is evaluated by the matrix-vector product, and the original Schur
residual sets the solve verdict.
[Periodic block inverse](../../../test/srcFastWave/periodic_vacuum_inverse.h)

Experimental fast-wave publishes point samples for legacy diagnostics
while the force uses its original cochain or nodal state. Scope and
reproduction commands are in the test guides.
[AMR crossing guide](../../../test/srcGCCenterHalo/COUPLED_AMR_CROSSING.md) ·
[Fast-wave test guide](../../../test/srcFastWave/README.md)

### Analytic fast wave in the nightly report

| Summary family | Make target | Runtime method |
|---|---|---|
| PIC field solver (ECSIM) | `make test_analytic_fast_wave_native` | `native` |
| PIC field solver (Edge/face) | `make test_analytic_fast_wave_edge_face` | `edge-face` |
| PIC field solver (Composite nodal) | `make test_analytic_fast_wave_composite_nodal` | `composite-nodal` |
| PIC field solver (Reconstructed whole edge) | `make test_analytic_fast_wave_whole_edge_reconstructed` | `whole-edge-reconstructed` |

All four build `test/fast-wave-analytic`. Each Table entry writes its
method to `method.in` and launches the executable with the configured
MPI launcher. The coarse test follows a positive-amplitude wave for four
periods on a $32\times8\times4$ mesh of unit cells with eight Gauss
sites per species per cell, $|\delta B_z|/B_0=2.5\times10^{-5}$ and
$\Delta t=T/128$. The analytic driver replaces the deck's solve
controls. Every method targets a relative residual of
$4.5\times10^{-13}$, native allows three restarts, and an unconverged
native solve stops the run. The existing warm `test_fast-wave` uses its
own deck and stored regression results.

The analytic solution is a cold, perpendicular extraordinary wave, with
$k=2\pi/32$ along $x$ and the guide field along $z$. For signed
cyclotron frequencies $\Omega_s$ and plasma frequencies $\omega_{ps}$,
set $R=1-\sum_s\omega_{ps}^2/[\omega(\omega+\Omega_s)]$,
$L_d=1-\sum_s\omega_{ps}^2/[\omega(\omega-\Omega_s)]$, and
$S=(R+L_d)/2$. The low root of $\omega^2 R L_d-k^2 S=0$ is
$0.0303008429935908$. The continuum phase speed is
$0.154320926153005$, $E_x/E_y=-0.358116306869i$,
$B_z/E_y=6.48000258247$, and the damping rate is zero for the
$\exp(i kx-i\omega t)$ convention.

At finite grid spacing the loaded continuum mode can beat and disperse.
The scorer also predicts the complex history using the independently
constructed discrete linear generator $G$ and the update
$(I-sG)^{-1}(I+sG)$. It checks the backend receipt, startup fields and
charge, raw field and velocity histories, forbidden components,
true linear residual, and field/particle work relative
to the wave energy. For `whole-edge-reconstructed`, the reference uses the
Bloch mass, curl, gather and cell-mean symbols of the tensor whole-edge
reconstruction. This method also has an extra residual check: the logged
full, unpreconditioned Schur-row residual divided by its right-hand-side
norm must stay below the same $5\times10^{-13}$ limit at every step.
For the full window and each period the scorer compares both
carrier frequencies to the discrete reference within $10^{-6}$ of the
continuum frequency. The limits for complex polarization ratios, fitted
amplitude loss, endpoint loss and maximum excursion are $10^{-5}$ in the
scorer's relative units. Continuum fit results are recorded alongside
these comparisons. A passing nightly row covers this one mesh, timestep
and amplitude. The refinement and amplitude-calibration series are
separate tests.
[Table](../../../MakefileTest/Table) ·
[Discrete wave model](../../../test/srcFastWave/oracle/fw_bloch.py) ·
[Whole-edge Bloch symbols](../../../test/srcFastWave/oracle/whole_edge_modes.py) ·
[Whole-edge 1-D basis](../../../test/srcFastWave/oracle/whole_edge_reconstruction.py) ·
[Independent scorer](../../../test/srcFastWave/oracle/score_analytic_wave.py) ·
[Periodic application and preconditioner](../../../test/srcFastWave/periodic_fields.h)

### Analytic fast wave on the nightly mixed mesh

| Summary family | Make target |
|---|---|
| PIC field solver (Edge/face) | `make test_analytic_fast_wave_amr_edge_face` |
| PIC field solver (Composite nodal) | `make test_analytic_fast_wave_amr_composite_nodal` |
| PIC field solver (Reconstructed whole edge) | `make test_analytic_fast_wave_amr_whole_edge_reconstructed` |

These entries advance the cold perpendicular fast-wave packet on the
same fixed periodic 2:1 slab. Each uses four ranks, 45,056 physical
leaves, eight Gauss sites per species per leaf, and four steps of
$T/128$. The relative solve target remains $4.5\times10^{-13}$.
At each probe the independent linear model uses the method's metric,
particle response, coarse–fine trace and physical field readout.
The short-window limit is $10^{-4}$ of the incident carrier for each
physical field component. The archived four-step discrepancies were at
most $4.24\times10^{-5}$, which includes the difference between a
linear axial reference and a finite-amplitude 3-D PIC trajectory.
The linked tests also retain the wave work, particle loading,
magnetic divergence and periodic cut-flux checks appropriate to
each discretization. Reflection and transmission are measured on
full packet flights. [AMR run commands and evidence](../../../test/srcFastWave/README.md#run-the-nightly-amr-wave)

### Experimental native ECSIM assembly on a fixed bounded 2:1 mesh

This policy advances the bounded wind through the normal
`PIC::TimeStep` → `ECSIM::TimeStep` → Lapenta2017 sequence. In the
electric solve it assembles the coarse–fine operator in distributed rows.
Composite nodal applies the leaf factors directly inside GMRES. Both
policies use the same Cartesian mesh, boundary lift, particle response and
midpoint time discretization. The legacy native stencil has its own
entry and mixed-level guard. The supported fixtures use the host CPU,
centre B, Gaussian NORM, one global timestep, fixed wall E and one or
two isotropic levels. For relative current, the patch must be the
central half-width cube in each axis. The absorbing-sphere fixture keeps
the body and its charge stencil within the fine patch and advances the
fields through the sphere. Self-consistent material response, coupling,
periodic topology, live mesh changes, checkpoint restore and Gauss
correction have separate requirements.
[Bounded advance and native policy](bounded_composite_nodal.cpp)

#### Field space and work

Let $P_\ell$ be the trilinear trace of the independent electric master
nodes on the eight corners of a physical leaf $\ell$. On a coarse edge
a dependent corner takes the two bracketing masters. On a face it
uses the four face-corner masters. Use the same trace to reconstruct
field values and its transpose to distribute leaf contributions.
With $V_\ell$ the leaf volume, $C_\ell$ the difference of the four-corner
face averages, set
$$
D_{ii}=\sum_{\ell,a}(V_\ell/8)(P_\ell)_{ai},\qquad
L_\ell=C_\ell P_\ell,\qquad V_B=\operatorname{diag}(V_\ell I_3).
$$
Here the volume of a master applies to each Cartesian electric
component. The integrated Ampère curl is $L^TV_B$. As a consequence
$b^TV_BL e=e^TL^TV_Bb$ on the same constrained field, including near
the interface. All three components of $e=E-E_0$ are set to zero on
the outer wall and their equations are removed from the solve. The
physical wall cells remain in the leaf sum and in Faraday. Write
$b=B-B_0$, with constant backgrounds $B_0,E_0$, and $s=\Delta t/2$ in
the normalization $c=1$.

At the stored particle position let $H_p=S_pP_\ell$ with $S_p$ the
ordinary eight CIC weights. Form the old magnetic sample by
volume-projecting the old centre field to masters and applying $H_p$.
For $a_p=sq_p/m_p$ define $R_p=(I-(\cdot\times a_pB_p^n))^{-1}$.
The midpoint velocity supplied by the Lapenta2017 equations is
$R_p[v_p^n+a_p(E_0+H_pe_m)]$. The explicit source and response with
laboratory current are
$$
j_0=\sum_p H_p^T q_pW_p R_p(v_p^n+a_p E_0),\qquad
K=\sum_p H_p^T q_pW_p a_p R_p H_p .
$$
Here $W_p$ is the represented particle number. There is no leaf-volume
division in either integrated sum. The full-orbit push updates velocity
by $v^{n+1}=2v_m-v^n$ and propagates the staggered position with that
end velocity. The force and the response read the same old B. The
temporary gather hook ends before the particle buffer can reuse slots.

The bounded-relative law folds the mass and momentum of each
marker through $H_p^T$ before dividing momentum by mass on each
master. An empty master has zero raw velocity. Both charts start
from this same raw field, with dependent fine corners reconstructed
through the trace. Starting with the coarse chart, apply the strides
$(1,2,1,2,1)$ in order. At each stride $d$, sweep x, y and z in
sequence. An axial pass reads frozen values and replaces $U_i$ by
$\tfrac12 U_i+\tfrac14(U_{i-d}+U_{i+d})$. At a physical endpoint,
use the inward tap on both sides. For a tap beyond the physical
wall from an interior point, use the prescribed exterior drift.
Use the finished coarse chart to interpolate fixed exterior donors
for the fine sweeps. Keep fine results strictly inside the patch
and coarse results on the interface and outside. The charts add no
field degrees of freedom.
It constructs $E_{\rm mot}=-U\times B_g^n$ on the masters where
$B_g^n$ is the projected old field. The source subtracts
$\sum_p H_p^Tq_pW_p R_p[H_p U+a_p H_p E_{\rm mot}]$.
The response matrix and full laboratory particle force retain their
original definitions. The omitted current and work have separate
diagnostics. For a uniformly co-drifting net charge the omitted
current contains its advective flux, which matters for a wake with
a genuine charge imbalance.

The midpoint current is built from instantaneous particle positions
and linear response. It does not integrate current along a trajectory
cut by a physical boundary. The field-work identity consequently
certifies time centering and adjoint coupling, independent of local
charge continuity. A charged sphere or a depleted wake needs the
compatible charge and surface tests in its own geometry.

#### Sparse assembly and the implicit solve

Eliminate midpoint B using $b_m=b^n-sLe_m$ and solve
$$
A e_m=f,\qquad
A=D+s^2L^TV_BL+4\pi sK,\qquad
f=De^n+sL^TV_B b^n-4\pi s j_0 .
$$
The symbolic graph includes every master pair supported on a common
leaf and excludes fixed electric wall rows and columns. A master's
owner is the rank owning its first incident physical leaf in canonical
leaf order. Real degrees of freedom are shared by coordinate and never
multiplied by the number of blocks or MPI copies. Each owner stores
three-component CSR blocks and a column halo. The matrix block
$(i,j)$ may receive contributions from several leaf owners. Precompute
those transfers in physical master order and check the announced keys
and counts before transferring numerical blocks. Cache the vacuum
matrix. Per step, accumulate the 36 distinct corner pairs of the
consistent particle response on each owned leaf, then fold both
indices with $P_\ell$. When the corner indices are exchanged, reuse
the same Cartesian rotation block. Transposing its Cartesian
components would change the gyromotion term.

The native increment is $z=D^{1/2}(e_m-e^n)$. GMRES applies
$D^{-1/2} A D^{-1/2}$ to owner-local vectors using neighbor column
messages and global scalar dot products. The initial increment is zero.
Every restart retains the accumulated correction. The wind deck starts
with 60 columns per call and four possible restarts. It uses the
identity preconditioner. Acceptance uses the recomputed
$\|D^{-1/2}(Ae_m-f)\|_2/\|D^{-1/2}f\|_2\le10^{-10}$ on free rows.
For an exactly zero RHS use the absolute weighted norm. Report actual
columns, restarts and operator applications, including residual checks.
[Symbolic graph and response fold](native_amr_operator.h)

Advance all physical leaves by $b^{n+1}=b^n-\Delta t Le_m$ and set
$e^{n+1}=2e_m-e^n$. Publish both E slots through $P_\ell$. Write new B
to the spare slot and exchange the logical old/current offsets once.
The native path completes the push and inlet events before depositing
the next response. The next solve consumes that deposit once and
checks that the mesh, owned leaves and timestep still match its plan.
The signed field ledger for the perturbation fields is
$$
\Delta W_F+\Delta t\, e_m^T(j_0+Ke_m)
  = \frac{2}{4\pi}\,e_m^T(Ae_m-f),\qquad
W_F=\frac{e^TDe+b^TV_Bb}{8\pi}.
$$
For relative current the additional source-work check compares
the transpose action against a separate sum from the actual mover
samples. An optional verification run compares the assembled action
and its midpoint with a matrix-free solve of the same frozen state.
The two actions share the particle and trace kernels. The comparison
can detect a bad sparse fold or MPI mapping. Independent geometry
and particle reconstruction remain separate qualification work.

The compact implementation still replicates the geometry and the
pre-solve fields, charge-weighted moments and smoothing charts.
The GMRES basis and electric rows are distributed. Preparation and
the factored residual and work checks still communicate full field
vectors outside Arnoldi. This partial distribution qualifies the
small fixed-patch comparison. It leaves the fully distributed
preprocessor, preconditioner selection and application scaling open.

#### Matrix assembly and matrix–vector product for another linear solver

The bounded advance supplies the equations, boundary conditions, particle
response and field publication. The linear solver acts on the free electric
unknowns of a single frozen timestep. Two implementations supply that action.
`NativeAMR::ElectricRows` assembles distributed sparse rows for
`native-constrained-amr`. `Advance::Step` applies the same equation as a
product of leaf operators for `composite-nodal`. Their coordinate conventions
and data ownership are part of the solver interface.
[Bounded advance](bounded_composite_nodal.cpp) ·
[Distributed electric rows](native_amr_operator.h)

##### Unknowns, scaling and coefficient convention

Number physical electric master nodes in the mesh catalogue order. Each
master has a consecutive x, y, z triple. A hanging corner is a trace
$P_\ell$ of these masters on leaf $\ell$. The wall holds all three
perturbation components at zero. Let $Q$ insert a vector of free electric
components in the full master array with zero wall entries. Then $Q^T$
selects the free rows, $D_f=Q^TDQ$ is the diagonal of their electric
volumes, and the solver sees

$$
A_f=Q^TAQ,\qquad
\widehat A=D_f^{-1/2}A_fD_f^{-1/2},\qquad
\widehat f=D_f^{-1/2}Q^Tf,\qquad
y=D_f^{1/2}Q^Te_m.
$$

Thus the callback maps $y$ to $\widehat A y$ and the midpoint is
$e_m=QD_f^{-1/2}y$. The units are Gaussian NORM with $c=1$ and
$s=\Delta t/2$. The operator and RHS are the integrated equations in
[Sparse assembly and the implicit solve](#sparse-assembly-and-the-implicit-solve).
The prescribed electric lift enters the particle source before assembly
and the force after recovery. If a future boundary condition leaves a
nonzero prescribed perturbation, its known column action must move to the
RHS before applying the free-row restriction.

For each owned particle, `Advance::Deposit` computes eight CIC weights
$S_{pa}$ at the stored position and freezes the rotation from old B.
Write $a_p=sq_p/m_p$ and let $W_p$ be the product of the block particle
weight and the marker correction. The Cartesian tensor deposited
between corners $a,b$ of that leaf is

$$
T_{\ell,ab}=\sum_{p\in\ell} S_{pa}S_{pb}\,q_pW_pa_p R_p,\qquad
K=\sum_\ell P_\ell^T T_\ell P_\ell.
$$

In the last equation $P_\ell$ acts on each Cartesian component. Each
cell caches 36 triangular corner pairs, at
$\max(a,b)(\max(a,b)+1)/2+\min(a,b)$ for zero-based corners. A cached
coefficient is read as `response[pair][input_component][output_component]`.
Both ordered pairs use the same Cartesian tensor because $S_{pa}S_{pb}$
is symmetric in the corners. $R_p$ rotates the velocity and can make the
Cartesian tensor nonsymmetric. An assembled row stores output first, so
the destination scalar offset is `3 * output_component + input_component`.
The current source has a separate scatter and MPI sum. Relative-current
selection changes the affine source $j_0$ while retaining the same $K$.

##### Distributed block CSR construction

1. **Assign row ownership.** The owner of a master is the rank of its
   first physical leaf with a nonzero trace coefficient in canonical
   leaf order. Each rank lists its owned free masters in increasing
   catalogue order. The three Cartesian components of one master share
   the row owner and electric volume.
2. **Allocate the graph.** For each leaf, form the union of free masters
   in its eight traces. Add each ordered pair $(i,j)$ in that support
   to the graph of row owner $i$. Deduplicate and sort the pairs by
   $(i,j)$. `rowPointers` indexes **blocks**, with one entry per owned
   master plus an end entry. Each block contains nine row-major values.
   The graph includes structural slots for all possible particle
   responses, including those that happen to be zero in the present step.
3. **Cache the vacuum coefficients.** Start with the three identity
   entries per diagonal block after volume scaling. For each leaf curl
   row $r$, add $s^2 V_\ell L_{r,i}L_{r,j}/\sqrt{D_iD_j}$ for every pair
   of free scalar components in that already-folded row. The row
   coefficients include the complete hanging-corner trace. A master can
   appear through more than one corner, so use the folded row before
   taking the outer product. The row owner can build this part directly
   from the replicated geometry.
4. **Plan the particle-coefficient exchange.** Each leaf owner prepares
   the list of target blocks to which its leaf responses contribute.
   It accumulates all its leaves' contributions for a target into one
   partial block. For every remote row owner, both peers construct the
   sorted list of global master pairs from the geometry. They exchange
   counts and keys at setup and verify agreement. For every ordered
   corner pair $(a,b)$, cache the target, triangular particle-pair
   index and multiplier
   $(P_\ell)_{ai}(P_\ell)_{bj}/\sqrt{D_iD_j}$. Here $D_i$ is the
   electric volume on master $i$.
5. **Refresh the numeric matrix each step.** Zero the partial blocks,
   fill them from the current leaf response, and copy the cached vacuum
   blocks into the active matrix. Add the local partial blocks and
   exchange the nine doubles per remote target. The row owner adds each
   received block in the agreed order. Both local and remote response
   contributions enter with the Ampère factor $4\pi s$.

For a free row master $i$ and a free column master $j$, the resulting
block entry with output component $\alpha$ and input component $\beta$ is

$$
\widehat A_{i\alpha,j\beta}
=\delta_{ij}\delta_{\alpha\beta}
 +\frac{s^2\sum_\ell V_\ell\sum_{r=1}^3
                (L_\ell)_{r,i\alpha}(L_\ell)_{r,j\beta}
       +4\pi s\sum_{\ell,a,b}(P_\ell)_{ai}
                  T_{\ell,ab}^{\alpha\beta}(P_\ell)_{bj}}
       {\sqrt{D_iD_j}}.
$$

The numeric refresh consumes the same deposit as the factored callback
and requires a stable association between `owned` and the corresponding
leaf plan. The fixed-mesh path rejects changes to its topology, ownership
or timestep. A later application that allows those changes must
invalidate its solver data accordingly. A new particle state refreshes
the source and numbers every step. Changing $s$ also invalidates the
cached vacuum coefficients. Changing topology, row ownership or the
boundary mask invalidates the numbering, graph and transfer plans.

##### Matrix–vector multiplication and MPI

The **column-value halo** is a second communication plan. During
construction each rank requests the distinct off-rank masters its
rows reference, grouped by owner and sorted by catalogue index.
The owner converts each request to a local vector offset. The requester
remaps every CSR column to the combined numbering
`[owned masters, imported masters]`. The stored `columns` array is
therefore local to a rank and its halo. An adapter that exports global
CSR must retain the global pairs at setup or translate both parts of
this numbering back through their master lists.

For every `ElectricRows::Multiply(x)` the input contains only owned
triples in the same order as the rows. The rank packs three doubles for
each requested master, posts receives and sends, and waits before
reading the halo. It writes one output triple per owned row.

```text
imported = exchange_column_triples(x)
out = zeros_like(x)
for each locally owned master i:
    for k in [rowPointers[i], rowPointers[i+1]):
        j = columns[k]
        v = owned_or_imported_triple(x, imported, j)
        for row_component in 0..2:
            for col_component in 0..2:
                out[3*i + row_component] += block[k][3*row_component + col_component] * v[col_component]
return out
```

The nine-double coefficient exchange belongs to numeric assembly. The
three-double exchange belongs to each action, including initial and
residual actions. It sends the active Krylov vector, independent of the
electric field stored on the AMPS mesh. The row accumulation is local.
The global dot product is a separate scalar sum over owned unknowns,
using a local long-double accumulation returned as a double for the MPI
reduction. Halo slots never enter this sum. The current multiply uses
mutable send and receive scratch. Invoke it collectively in the same
order on all ranks and keep calls to one instance serialized.

Composite nodal offers a matrix-free implementation of $\widehat A$.
Expand to the full electric master field, add $Du$ and
$s^2L^TV_B(Lu)$ using geometry available on every rank, then add
$4\pi s K u$. For the last term, gather eight electric corner vectors
on each owned leaf, multiply by the cached corner tensors, scatter
with $P_\ell^T$, and sum the resulting master array across ranks once.
The curl transpose already includes $V_B$. Restrict and scale the
assembled result with $D_f^{-1/2}Q^T$. Composite's vectors are
replicated, so its dot products are local. Summing these dots across
ranks would count the same unknowns multiple times. The compact gather
and packed curl options retain this operator and its communication
contract. [Bounded advance and factored action](bounded_composite_nodal.cpp)

##### Solver interface, recovery and verification

- **Callbacks and initial guess.** A replacement needs
  `apply(x)`, a dot product for the chosen ownership model, and a
  preconditioner action if requested. The native path starts with
  $y_0=D_f^{1/2}Q^Te^n$ and solves
  $\widehat A z=\widehat f-\widehat A y_0$ for a zero-initialized
  increment. Composite solves $\widehat A y=\widehat f$ directly with
  $y_0$ as its starting iterate. A restart continues from the current
  correction or midpoint. The bounded wind calls `SolveWithDot` with
  identity right preconditioning. Its double orthogonalization uses the
  dot callback, and its residual callback recomputes the residual at
  cycle boundaries. If adapting a right preconditioner, apply it in the
  scaled coordinates and multiply the preconditioned vector. The
  rotation term makes the general system nonsymmetric, so a solver
  that requires symmetry would need a proof for its restricted case.
- **Independent residual.** In either unknown convention the
  denominator is $\|\widehat f\|_2$, the norm of the midpoint RHS.
  For exactly zero $\widehat f$, use the absolute weighted residual.
  The bounded wind uses a solver target of $9\times10^{-11}$ and
  checks a fresh $\|D_f^{-1/2}Q^T(Ae_m-f)\|_2$ against the
  $10^{-10}$ relative or zero-RHS absolute certificate. That final
  check uses the leaf-factor action rather than the sparse rows.
  A residual estimate inside an alternative Krylov method is useful
  for deciding when to evaluate the true residual. Leave the field
  unpublished if the true residual is nonfinite or exceeds the gate.
- **Recover the physical fields.** For native, add $z$ to $y_0$,
  divide by $\sqrt{D_f}$ and insert zero walls. Each rank writes its
  owned components into a zeroed full array and the ranks sum the
  midpoint once outside the solve. Composite expands its replicated
  solution directly. The existing field step then checks the work
  ledger, updates E and B, and passes the midpoint to the mover.
  Keep these operations and the frozen particle state outside the
  linear-solver adapter.
- **Check the adapter on the same state.** Compare its action against
  the factored action before advancing particles, and compare
  recovered midpoints with both independent residuals and the
  field-work identity. The native shadow diagnostic applies a
  deterministic nonzero probe to all free components and checks
  $10^{-12}$ relative agreement of the scaled actions. For a new
  adapter include vacuum, anisotropic magnetic response, a
  coarse–fine contact spanning ranks and a nonzero boundary lift.
  Keep the operator and its maps fixed through a solve. Compare
  actual Krylov columns, residual evaluations, exchanges, and
  time for setup and multiplication separately.
  [GMRES callback implementation](compatible_field_krylov.h)

##### OpenMP deposition, assembly, and matrix action on fixed AMR

Let $S_p$ be the trilinear eight-corner shape of particle $p$ on its
owning leaf and $P$ the hanging-node prolongation from electric masters
to those corners. The electric gather uses $H_p=S_p P$. The scatter
uses the corresponding transpose. For $a_p=\Delta t q_p/(2m_p)$, the frozen old-B response is
$R_p=[I-a_p(\cdot\times B_p^n)]^{-1}$. This is the
velocity response. On a leaf we accumulate 36 unordered corner-pair
blocks of a leaf response $K_c$. Each block uses the weight product of the two
corners times the full Cartesian tensor $q_p W_p a_p R_p$. Swapping the
corner indices leaves this block unchanged, while transposing its
Cartesian axes changes the magnetic rotation.

**Deposition and force gathering (T1).** A count pass over the frozen
particle lists sizes disjoint sample intervals. The cell partitions
balance one unit per cell plus its particle count. Each worker applies
the usual rotation and accumulates all its cell's particle
contributions in list order. Only the initiating thread inserts into
the particle-slot map. The workers stage eight current triples per cell.
A compressed reverse trace enumerates each master's incident cell and
corner contributions in the original scatter order. That gives each
output master one writer. MPI sums the rank-local source only after the
workers have finished. The compact force gather uses a private shape
scratch array per worker. It processes batches of up to 16,384 samples
and records the seven per-marker audit terms. The initiating thread adds
these terms in the original order before the MPI work reduction. Worker
scratch is limited to shape support and the shared bounded batch.

**Constrained native operator (T2).** The rank owns a set of electric
master rows. The numerical assembly combines $D^{-1/2}K D^{-1/2}$
with the stored vacuum blocks. A compressed list groups local leaf
contributions by destination block, with the original leaf and trace
order within each block. Each worker assembles whole 3×3 blocks. The
same nine-component payload and ordered receiving-rank merge finish
the assembly. For the product, the initiating thread exchanges the
off-rank columns before workers read them. Each worker multiplies an
interval of complete three-component rows, balanced by cumulative
nonzero blocks, preserving the column and component summation order.

**Composite nodal operator (T2).** For $L=C P$, the local vacuum action
uses $D+s^2 L^T V_B L$. Forward rows run independently. The transpose
uses the same packed coefficients through an ordered reverse row list,
multiplying each by its physical leaf volume and magnetic input.
The plasma action forms $K e_m=\sum_c P_c^T K_c P_c e_m$ from the stored
corner blocks and reuses the T1 reverse trace. The initiating thread
sums the plasma contribution across ranks. The vacuum operator and
field vectors retain their replicated representation. A separate serial
action evaluates the final physical residual. The time level, motional
lift, matrix layout and sphere policy are common to the serial and
threaded cases.

The options are independent of GMRES threading and the particle
mover. Input examples and timing controls are in the
[bounded AMR OpenMP settings](SETTINGS.md#bounded-amr-openmp-development-controls).

##### Runtime GMRES implementations

The ordinary native, constrained native AMR and bounded composite
Maxwell adapters select SHARE by default. Set
`gmres_implementation = amps` in `linear_solver: ecsim` for the
AMPS implementation. Both libraries solve in the coordinates declared
above. The AMPS path supports two-pass modified Gram–Schmidt and
two-pass classical Gram–Schmidt. Batching projection coefficients
reduces the number of distributed reductions. In a host OpenMP
build, `gmres_threads` can assign one fixed team per rank to the two
classical Gram–Schmidt passes. Workers share the basis and update
disjoint vector tiles. The initiating MPI thread publishes the
reduced coefficients before the updates. A replicated composite
AMPS solve reduces coefficients locally. Its SHARE adapter uses
owned slices for the global dot products and reconstructs trial
fields using an all-rank gather for each factored action. The
application recomputes the true residual before accepting the
bounded solution and reuses the accumulated estimate at every
restart.

The solver arithmetic, workspace, input examples and library API
are described in the [GMRES README](../../utilities/gmres/README.md).
The starting field remains the last accepted full-step electric
field. The bounded diagnostic compares an extrapolation using the
existing stage with an explicit endpoint history. These diagnostics
use additional actions and are measured separately.

##### Legacy native corner rows

The default native ECSIM path on an equal-level mesh has a separate row
format and solve convention. `ECSIM::BuildMatrix` calls the generic
`cLinearSystemCornerNode::BuildMatrix` with `GetStencil` or its legacy
wrapper. The new stencil builder emits a scalar row for each corner and
Cartesian component, with column coordinates, a fixed stencil
coefficient, and an optional reference to the deposited mass-matrix
entry. It also emits separate corner and centre support lists for the
RHS. These are data samples, such as old electric corners and old
magnetic centres, consumed by `UpdateRhs`. A prescribed row can carry
its own RHS with empty support lists. The row template resolves each
column to its physical owner and builds the per-peer lists used to
import unknown triples, including through a periodic seam. After the
particle deposit, `UpdateMatrixElement` stores the fixed coefficient
plus $4\pi\theta\Delta t$ times the deposited support value when the
sparse mass term is active. `BuildMatrix` also runs when a changed
grad-div coefficient invalidates the fixed stencil. The solved vector
is the native increment with the conversion in [The solve](#51-the-solve).
[Row builder](get_stencil.cpp) · [Native time step](../pic_field_solver_ecsim.cpp)

`MultiplyVector` reads a column by its owner rank, unknown-vector index
within the owner's local or exchanged array, and component. The
effective scalar offset in that array is `3 * UnknownVectorIndex + iVar`.
`ExchangeIntermediateUnknownsData` posts the receives and uses MPI
indexed datatypes to send the requested triples from the input vector.
The row traversal sums `MatrixElementValue * input_column` for each
entry, with a single writer for each output row. The optional compact
CPU path copies the ordered numerical entries and their input pointers
for the frozen solve after the exchange buffers have been bound.
The generic row template serves other systems as well, so the offset
uses its configured component count in place of three.

The normal ECSIM callback is `matvec(input, output, n)`, while the row
routine takes `MultiplyVector(output, input, n)`. Use the full callback
when adapting this path. Implicit magnetic diffusion and the
guiding-centre spatial filter can append an action beyond the stored
rows. `SolveControlled` controls preconditioning, true-residual checks,
correction restarts and publication for this native path. A solver
interface derived from the bounded volume-scaled rows must keep these
native conventions separate.
[Corner linear system](../../../srcInterface/LinearSystemCornerNode.h) ·
[Native solver control](#5-linear-solver-control-phase-1b-2026-11-28)

#### Wind fixture selection

Build the host `AMPS_LINKED_COCHAIN_PUSH` full-orbit bounded wind
fixture with non-uniform mesh support. Run from a case directory
with `PT/plots`. Copy the example to `native.in`. [Example runtime deck](../../../input/test/ecsim-method/native-constrained-amr-wind.in)

```text
#begin ecsim_method: full_orbit
method = native-constrained-amr
#end ecsim_method
#begin native_source: ecsim
current = bounded-relative
compare_reference = off
#end native_source
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = none
#end amr
#begin linear_solver: ecsim
max_iter_per_call = 60
max_restarts = 4
#end linear_solver
```

```bash
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind -i native.in mixed-wind 16 50 .1 fine 8054
OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --bounded-wind composite-nodal mixed-wind 16 50 .1 fine 8054
```

Use `laboratory` to select the ordinary current law or
`compare_reference = on` to run the additional same-state solve
before updating fields. Use `original` in the command for eight
markers per species per leaf at level-dependent weights. The `fine`
option loads coarse leaves with eight times more independent markers
to keep fine weight everywhere. In either arm the mover preserves
the represented weight when the destination base weight differs.
With `mixed-wind 16` the base has 16³ cells and the patch contains
4,096 fine leaves. The run takes 50 steps of 0.1 s. The API is
`NativeAMR::Enable` after collective startup. Read the
`ECSIM_NATIVE_CONSTRAINED_AMR_V1` receipt to verify selection.
[Design and qualification plan](NATIVE_ECSIM_FIXED_AMR_PROPOSAL.md)

### Periodic full-orbit OpenMP profiling

The periodic native fast-wave driver has profiling options for testing
shared-memory deposition, particle movement and field publication. The
ordinary fast-wave invocation uses the existing block partition and full
periodic refresh schedule. The profiling options apply to the uniform,
standalone, CPU full-orbit fixture with centre-based B and the
Lapenta2017 mover.

Build `test/fast-wave` for the eight-block fixture. Build
`test/fast-wave-openmp-64` in a separate build directory for the same
4,096 unit cells arranged as 64 blocks. Enable OpenMP at configuration
time to test worker partitions. The 64-block fixture calls
`Periodic::InitUniformBox` and checks the geometry and periodic image
counts at launch.

The following example writes a four-rank launch and reuses those
particle records in the two fixtures. Use a fresh run directory for
each launch. `/path/to/snapshot/particles` is a file prefix in an
existing directory accessible to all ranks.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 /path/to/stock-build/amps \
  --profile-fast-wave --export /path/to/snapshot/particles 4
OMP_NUM_THREADS=4 mpiexec -n 4 /path/to/stock-build/amps \
  --profile-fast-wave --load /path/to/snapshot/particles 4 --planes --witness
OMP_NUM_THREADS=4 mpiexec -n 4 /path/to/64-block-build/amps \
  --profile-fast-wave-64 --load /path/to/snapshot/particles 4 --selective-fields
```

| Option | Operation |
|---|---|
| `--planes` or `--slabs` | Feed one or two complete x–y planes at a time to the weighted contiguous partitioner. Count markers and cells before assigning work. |
| `--cap-team` | Limit the deposition team's size to the number of active blocks. Use it with the ordinary block partition. |
| `--scratch-control` | Set the deferred-record capacity to zero for the fallback test. |
| `--cell-mover` | Select the existing hybrid cell-partitioned mover. The shared or unique temporary-list policy still comes from the compiled input deck. |
| `--selective-fields` | Send only six doubles per node on the periodic-image leg of the midpoint E, new B and new E publications. The existing MPI replica exchanges retain their original masks and packers. |
| `--omit-driver-fields`, `--omit-driver-particles`, `--omit-second-b` | Exercise individual exchange omissions. The first two apply to the driver's intermediate end-of-step calls. The last targets the MPI-only B refresh. Use these as distinct experiments. |
| `--witness` | Save both physical E/B slots at every step, write ordered launch and final particle lists, and hash J and all 243 mass coefficients per corner before and after MPI sums. |
| `--trace` | Log periodic image record size, local and remote traffic by adjacency, and the range plan where used. Disable diagnostic options for elapsed-time measurements. |

All profiling arms use AMPS's deterministic particle exchange order.
This keeps the order of incoming particle lists independent of MPI
message arrival. Without it, local deposit sums can drift by roundoff
even when two launches use the same particle tuples and rank layout.

Within a range, the particle response follows the same equations and
addition order as ordinary ECSIM. The first range touching a corner
owns its direct writes. Later ranges queue each cell's contributions
to that corner. After joining the workers, the initiating thread
applies those records in the original order. No additional atomic
current or mass additions are needed. The stored response contains
three current values and 27 three-by-three neighbour matrices, plus
optional species moments. A larger team can therefore trade extra
concurrency for more scratch traffic at range boundaries.

The selective halo carries the two stored three-component vectors
in their original slot order. Magnetic slot swaps and the midpoint
electric field retain their meanings across exchanges. Periodic copies
publish owner values. The separate corner-combination step adds current
and mass contributions and is part of the native solve on both paths.

### Compact interpolation and curl storage on bounded fixed AMR

The standalone bounded wind driver supports two independent serial
storage options for both `native-constrained-amr` and `composite-nodal`.
Use the CPU full-orbit configuration with a fixed bounded hierarchy and
the existing global timestep. Add this block to the method's runtime
`.in` file.

```text
#begin bounded_openmp: ecsim
  mode = reference
  operator = serial
  deposit = serial
  mover = blocks
  diagnostics = summary
  shape = compact
  curl = packed
#end bounded_openmp
```

Each storage key defaults to `ordered-map`. Select one at a time to measure
individual effects. The options also work with the existing hybrid mover
in a qualified hybrid build. The storage loops themselves run on the
initiating thread. Shape scratch is rank-local and has a single writer.
The fixed-layout check covers topology, owner and timestep changes before
a cached plan is used.

**Particle interpolation.** If $P$ maps independent electric masters to
the eight corners of a leaf and $S_p$ contains trilinear CIC weights at the
marker position, the marker gather is $H_p=S_pP$. The compact plan stores
the sorted master keys and a corner-to-slot list for each leaf. At each
evaluation it recomputes all eight values of $S_p$. It accumulates
$\sum_c(S_p)_cP_{ci}$ in the same corner and trace order as the map. It
visits the resulting master slots in their original sorted order. The
plan sizes its scratch from the maximum support in the actual geometry.
Hanging corners can share a master slot. Wall keys and zero-weight terms
are included.

The old-position drift moments add $m_pW_pH_{pi}$ and
$m_pW_pH_{pi}\mathbf v_p$ to the same masters as before. Each marker's
represented weight $W_p$ includes its individual weight correction.
MPI sums the four raw moments before velocity division and smoothing.
The later midpoint force gather uses the same shape and adds the prescribed
electric lift after gathering the perturbation. Shapes are evaluated again
at the positions supplied to each pass. Current and response deposition
retain their original eight-corner gathers, particle rotation and 36
unordered corner pairs.

**Curl and transpose.** Each stored leaf row contains the already folded
coefficients of $L=CP$, where $C$ is the corner-to-centre curl. Packing
copies those coefficients and scalar master indices to contiguous arrays,
with one offset per row plus the end offset. It preserves leaf, component
and index order. If $V_B$ contains the physical leaf volumes, forward
traversal applies $Le$ and transpose traversal adds
$(L_{ri}V_{B,r})b_r$ to master $i$ in the original order and precision.
The midpoint Faraday and Ampère terms thus use the same pair in the
identity $b^TV_BLe=e^TL^TV_Bb$.

In Gaussian NORM with $s=\Delta t/2$, the free midpoint electric equation
is $(D+s^2L^TV_BL+4\pi sK)e_{1/2}=D e^n+sL^TV_Bb^n-4\pi s j_0$.
$D$ is the electric volume and $K$ the particle response built from the
same force gather and transpose scatter. Composite uses the packed curl
within its factored action when selected. It still sums only the local
particle response across ranks. Native continues to assemble and solve
its distributed block rows, including the same halo and dot reductions.
It uses the packed curl for the RHS, factored residual evaluation and
Faraday update. Neither storage option changes the number of unknowns,
the wall lift, the scaled residual target, particle absorption or the
physical old and new magnetic time levels.

**Verification and profiling.** The `BOUNDED_OPENMP` receipt includes
the effective storage choices. In `diagnostics = witness`, each selected
shape and curl traversal is compared bitwise with the original on that
same state. The fixture also records particle counts and ordered
phase-space digests, the physical field slots and charge store. Set
`particle_order = sorted` in both arms when comparing complete histories
bit for bit. This selects the existing AMPS exchange sorter and incurs its
normal cost. With the default `particle_order = exchange`, incoming MPI
messages can change list order and the last bits of later deposits.
`diagnostics = trace` measures the inclusive cost of preparation, moment
scatter, drift completion, curl, particle deposition, MPI source sum,
native assembly, the native initial multiplication, GMRES and
post-solve work. Nested clocks such as curl within the factored action
share elapsed time. Compare phase totals on the same rank.
`diagnostics = summary` disables the extra comparisons and phase clocks
for elapsed-time measurements. Requalify bitwise claims after a change of
compiler, instruction target, contraction policy or collective ordering.
Open MPI with Mellanox hcoll does not fix the collective ordering: its
reduced values change in the last bits with the process memory layout,
so two launches of one executable can differ. Launch both arms with
`--mca coll ^hcoll` (or `OMPI_MCA_coll=^hcoll`) for a bitwise comparison.

[Implementation and verification proposal](BOUNDED_ECSIM_FIELD_OPTIMIZATION_PROPOSAL.md)

#### Partitioned field operators

Without `field_partition`, every MPI rank applies the packed curl $L$,
the transpose $L^TV_B$ and the nodal magnetic projection to the whole
mesh in each step. That work does not shrink when ranks are added. Add
`field_partition = distributed` to the `bounded_openmp: ecsim` block to
split these three operations:

```text
  curl = packed
  operator = serial
  field_partition = distributed
```

Rank $r$ of $P$ evaluates the curl rows of leaves
$[\lfloor Lr/P\rfloor,\lfloor L(r+1)/P\rfloor)$. It also evaluates the
transpose and projection outputs of masters
$[\lfloor Nr/P\rfloor,\lfloor N(r+1)/P\rfloor)$. One `MPI_Allgatherv`
per call rebuilds the full vector on every rank. The option also
distributes the comoving drift filter and reuses the midpoint curl and
response (below). The remaining vector
algebra of the step still reads full vectors; `field_partition = owned`
(see [Owned field step](#owned-field-step)) removes it.

At setup each rank stores only the terms of its own transpose and
projection outputs. Each list keeps the original summation order. A
transpose output adds $(c_{rk}V_r)b_r$ over its incident leaf rows in
row-major order. A nodal output adds $(V_\ell p_{\ell ci})B_\ell/8$ in
leaf, corner and trace order, then divides by the master volume. These
are the expressions and orders of the serial packed transpose and of
`Operator::MagneticNodes`. The gather only copies values, so the
partitioned results are bitwise identical to the replicated ones. The
residual check and the Faraday update share one midpoint curl.

Startup prints `ECSIM_BOUNDED_FIELD_PARTITION_V1` with the largest
per-rank share, term count and storage. `diagnostics = trace` reports the
gathers as `field_gather`, nested within `curl`, `curl_transpose` and
`magnetic_projection`. In `diagnostics = witness`, every partitioned
curl, transpose and projection is compared bit for bit with the original
operator on every rank. A difference stops the run with
`ECSIM_BOUNDED_STORAGE_MISMATCH`. The witness assumes both paths use the
same compiler and floating-point contraction policy.

The option requires `method = native-constrained-amr`, `curl = packed`
and `operator = serial`. Every rank must reach each partitioned call in
the same order, as all callers in the advance do.

**Comoving drift filter.** With the mixed 2:1 chart, the drift velocity
is filtered on a coarse and a fine chart by 15 passes (strides
1, 2, 1, 2, 1 along each axis). Replicated, every rank filters both whole
charts. Distributed, each chart is split into `MPI_Dims_create` boxes and
each rank filters its own box widened by 7 nodes, the sum of the strides
and so the reach of the complete filter along an axis. Stale values in the
margin can only reach nodes within 7 of the widened box's edge, never the
own box, whose nodes therefore get the same values as the replicated
filter. Chart edges keep their exact treatment because boxes keep global
indices. The coarse boxes are gathered before the fine pass, which reads
the coarse result beyond the patch. The raw ratio of the summed moments is
formed only where the widened boxes read it; the bulk-mass check and the
empty-master count use each rank's master range and integer reductions.
Startup prints `ECSIM_BOUNDED_DRIFT_PARTITION_V1` with the process grid,
halo and largest box. A uniform comoving chart keeps the replicated filter
and reports `chart=uniform filter=replicated`. In `diagnostics = witness`,
each step re-derives the drift, motional field and their summaries with
the replicated filter from the same moments and compares them bit for bit.

**Shared midpoint terms.** The response $K e_m$ is formed once and used
by the residual check and by $j_{mid}$, as the midpoint curl is shared by
the residual check and Faraday. The composite-solve start vector, which
the native solve never reads, is skipped, and the scaled right-hand-side
norm is formed once.

#### Ordered field sums

Three vectors are still sums over ranks of contributions from each rank's
own leaves: the source current $j_0$, the response $K u$ and the comoving
mass and momentum moments. `MPI_Allreduce` adds them in an order chosen
by the MPI library. With `field_partition = distributed`, add
`field_sums = ordered` to replace these reductions. Rank $r$ touches only
the set $T_r$ of masters in the corner traces of its leaves. It sends its
values on $T_r$ to the owners of the contiguous master ranges above. Each
owner adds the contributions of a master in ascending source rank, and an
in-place `MPI_Allgatherv` rebuilds the full vector.

The result is a sum in a fixed order. Reruns are bitwise identical, and
the order no longer depends on the collective algorithm. It is generally
not bitwise equal to the Allreduce. On the lunar wind deck the two agree
to rounding level (electric energy within 5e-16 relative after 50 steps,
identical sphere absorption). The leaf owner map is replicated, so every
rank derives every link at setup without communication.

At setup an exact self-test runs. Each rank contributes integers on $T_r$,
which sum exactly in any order, so the ordered sum must equal an
`MPI_Allreduce` bit for bit. Startup prints
`ECSIM_BOUNDED_ORDERED_SUM_V1` with the link counts and `selftest=exact`;
a routing error stops with `ECSIM_BOUNDED_ORDERED_SUM_SELFTEST`. In
`diagnostics = witness`, every summed vector is first checked to be zero
outside $T_r$ (`ECSIM_BOUNDED_ORDERED_SUM_SUPPORT`). Without
`field_partition = distributed` the parser refuses the key.

`diagnostics = trace` attributes the remaining step work with
`drift_sum` and `drift_smooth` (inside `drift_finish`), and with `rhs`,
`residual_norm` and `field_update` for the full-vector algebra before and
after the solve. `field_gather` counts every gather, including those of
the drift charts and of `field_sums = ordered`.

**Owner scalar sums (`field_sums = owner`).** `owner` does everything
`ordered` does and also replaces the six scalar sums of the field step by
owner-blocked sums: the norms of the scaled right-hand side and of the
final residual, the field work $\Delta t\,e_m\cdot j_m$, the residual
work, the field-energy change and the six outgoing face works. Each rank
adds, in long double and in ascending index, the terms of the entries it
owns: free rows by row owner, electric masters by the `ElectricRows`
owner, leaves by leaf owner. An `MPI_Allgather` of the raw partials then
lets every rank add them in rank order, so all ranks hold the same bits.
The terms are formed by the same expressions as in the sequential sums,
and each total is rounded to double exactly where the sequential sum is
(the two norms, the two works); the energy change and the face works stay
in long double. Reruns are bitwise identical. Against `ordered`, the
scalars differ at rounding level. Because the right-hand-side norm sets
the GMRES stopping target, a solve can rarely end one column earlier or
later.

`owner` also builds the owned field layout used by the owned step: the
owned leaves, masters and free rows, the masters touched by owned leaves,
the ghost masters and leaves, and the routes of the master fold, the
midpoint and curl halos, the raw-ratio exchange and the two drift-chart
exchanges. Startup checks it:
- **routes:** integer folds equal `MPI_Allreduce`; every route delivers
  the sender's global index; every index an owned curl or transpose term
  reads, zero weights included, is held (`ECSIM_OWNED_LAYOUT_COVERAGE`);
- **signed zeros:** the midpoint halo and the fold give the same bits as
  `ExpandOwned` with `MPI_Allreduce` and as the ordered sum;
- **scalar sums:** each owner sum agrees with the code's sequential sum on
  synthetic sign-mixed data within the rounding bound
  $2(n-1)u_{ld}\sum|t_i| + 2u_{ld}(|S|+|D|)$, plus $u_d(|S|+|D|)$ where
  rounded ($u_{ld}=2^{-64}$, $u_d=2^{-53}$); and each partial is unchanged
  when every non-owned entry is NaN, so it reads owned entries only.

Startup prints `ECSIM_BOUNDED_OWNED_LAYOUT_V1` (set sizes, maximum and
mean over ranks, `selftest=exact`), `ECSIM_BOUNDED_OWNED_ROUTE_V1` per
route (links, items and bytes) and `ECSIM_BOUNDED_OWNER_SUMS_V1`. With
`diagnostics = trace` each exchange is also timed on synthetic data over
the real routes (`ECSIM_BOUNDED_OWNED_BENCH_V1`, 20 calls, minimum, mean
and maximum over ranks). With `field_partition = distributed` and
`diagnostics = witness`, every step also runs the exchanges in shadow on
the real data (the `j0`, `Kmid` and moment
folds, the `mid` and `curlMid` halos, the raw ratio and both charts),
compares them bit for bit with the vectors the step uses, checks the
scalar sums against the sequential sums within the bound, and prints
`ECSIM_BOUNDED_OWNED_SHADOW_V1`. Failures stop with an `ECSIM_OWNED_*` or
`ECSIM_OWNER_SUM_*` message. The extra phases `scalar_sum`,
`owned_setup` and `owned_shadow` time the new work, and `drift_begin` and
`source_clear` time two parts of the prepare that were unlabelled.
Requires `field_partition = distributed` or `owned`.

#### Owned field step

With `field_sums = owner`, `field_partition = owned` runs the whole field
step on owned entries:

```text
  curl = packed
  operator = serial
  field_partition = owned
  field_sums = owner
```

`distributed` still keeps every field vector at full length on every rank.
It splits the operators but gathers their outputs, and the vector algebra
around the solve reads the whole mesh. `owned` stores and updates on rank
$r$ only the entries it owns and the ghosts its own work reads. The
owners are unchanged: leaves by the AMPS block owner, electric masters
and free rows by the native row owner. Let:
- $L_r$, $M_r$ and $F_r$ be the leaves, masters and free rows the rank
  owns;
- $T_r$ be the masters in the corner traces of $L_r$, and
  $G_r=T_r\setminus M_r$ the ghost masters;
- $H_r$ be the other leaves whose $b$ the rank's transpose and nodal
  outputs read.

One step then runs as follows.

1. **Prepare.** $j_0$ is cleared on $T_r$, and the deposit adds into it.
   The fold sends the $G_r$ entries to their owners, which add them in
   ascending source rank, the order of `field_sums = ordered`; the summed
   $j_0$ lives on $M_r$. Nodal $\mathbf B$ is formed on $T_r$ from $b$ on
   $L_r\cup H_r$. The interface closure is formed only for the interface
   rows that the rank's leaves touch.
2. **Drift.** The comoving moments are cleared and accumulated on $T_r$,
   then folded. The validity check and the raw ratio are formed on $M_r$,
   and the raw ratio goes to the ranks whose drift boxes read it. Each
   rank filters its coarse halo box, receives the coarse nodes its fine
   filter reads, filters its fine halo box and receives the chart nodes
   behind its outputs. Only own-box chart nodes are sent, because a box
   filter leaves its halo margin invalid. The drift and the motional
   field are written on $T_r$.
3. **Right-hand side.** $f$ is formed on $M_r$ and $f/\sqrt V$ on $F_r$.
   Its norm, which sets the GMRES target, is an owner sum.
4. **Solve.** The native solve is unchanged: its block rows were already
   distributed by row owner. It returns the midpoint on $F_r$.
5. **Midpoint, curl and response.** $e_m$ is formed on $M_r$ by the
   expression of `ExpandOwned` and sent to the ghosts $G_r$. The curl
   rows of $L_r$ are applied and sent to $H_r$. The response $Ke_m$ of
   the rank's markers is scattered into $T_r$ and folded onto $M_r$.
6. **Residual and update.**
   - The applied operator and the residual are formed on $M_r$. The
     residual norm is an owner sum and is checked against the certificate
     as before.
   - $e^{n+1}$ is written on $T_r$, $b^{n+1}$ on $L_r\cup H_r$ and
     $j_{mid}$ on $M_r$.
   - The field and residual works, the energy change and the face works
     are owner sums, from one `MPI_Allgather` of nine partials. The field
     maxima use `MPI_MAX`.

No operation in this path touches a full-length vector. Each step makes:
- three folds (source, moments, response);
- two master halos (midpoint, raw ratio) and one leaf halo (curl);
- two chart exchanges and one validity flag;
- three scalar-sum gathers and one `MPI_MAX`.

Each value is formed from the same terms in the same order as in
`distributed`. The results are therefore bitwise identical to
`field_partition = distributed` with `field_sums = owner` on the same
rank count. They agree with `field_sums = ordered` to rounding level.

**Requirements.** The owned step implements the production lunar wind
configuration only. The parser refuses `field_partition = owned` unless
all of these hold:
- `field_sums = owner`;
- `mode = reference`, `operator = serial`, `deposit = serial` and
  `mover = blocks`;
- `shape = compact` and `curl = packed`;
- `gather`, `assembly` and `krylov_vectors` absent or `serial`.

Setup refuses it unless all of these hold:
- `method = native-constrained-amr`, with `current = bounded-relative`
  and `compare_reference` off;
- `reconstruction = level-local` and `boundary = prescribed` in
  `bounded_magnetic`;
- `field_boundary = characteristic` and `refined_width_km > 0`, the mixed
  2:1 drift chart;
- `gmres_diagnostics` off;
- at least two MPI ranks;
- a build that does not define `AMPS_B1_PRESCRIBED_PULSE`.

Each refusal names the missing setting (`field_partition = owned requires
...`). The solver options `gmres_implementation = amps`,
`native_preconditioner = none` and `initial_guess = zero_perturbation`
are admitted. Each was checked bitwise against `distributed`.

**Diagnostics.** Startup prints two receipts:
- `ECSIM_BOUNDED_OWNED_OPERATORS_V1`: owned term counts, interface rows,
  held leaves and bytes, as maximum and mean over ranks;
- `ECSIM_BOUNDED_OWNED_STEP_V1 step=3.4 drift=owned nodal_b=owned
  deposit_sum=owned field=owned operators=owned witness=off`.

Setup also builds the `distributed` partitions and an ordered sum, which
the self-tests and the witness use, so their receipts appear as well.

`diagnostics = trace` times the halos, the chart exchanges and the
validity flag as `owned_exchange`, the folds as `drift_sum`, `source_sum`
and `response_sum`, and the scalar sums as `scalar_sum`. The compute
phases contain no communication: `magnetic_projection`, `source_clear`,
`drift_begin`, `drift_smooth`, `rhs`, `midpoint_sum`, `curl`, `response`,
`physical_residual`, `residual_norm` and `field_update`.

In `diagnostics = witness`, every step also gathers $e$ and $b$ from their
owners. It recomputes each stage on that state with the full-vector
operators of `distributed` and compares the owned result bit for bit, in
27 checks per step:
- nodal $\mathbf B$ and the interface;
- the folded source and the drift;
- the right-hand side and the midpoint;
- the curl and the response;
- the applied operator and the residual;
- the update with its partial sums;
- the maxima.

Before each stage the witness fills every entry outside the held sets with
NaN, so that any read outside them shows. Before each consumer it checks
every ghost against its owner's value. A difference stops the run with
`ECSIM_OWNED_OPERATOR_MISMATCH` or `ECSIM_OWNED_DRIFT_MISMATCH`. Each step
prints `ECSIM_BOUNDED_OWNED_SHADOW_V1 step=k shadow_checks=27k ...`. The
witness keeps full-length copies, about 0.2 GiB more per rank at 128
ranks, and reports its time as `owned_shadow`. It is for verification
only.

**Performance.** These were measured on the full lunar mesh (491,520
leaves) with the 50-step test deck and 128 ranks per node. That deck uses
the block-Jacobi preconditioner, `initial_guess = previous_field` and 60
GMRES columns per call. The table gives seconds per step over steps 5–49,
good to about ±0.023 s; the 2- and 3-node values are the mean of three
runs:

| Nodes | EPYC 7763 `owned` | EPYC 7763 `distributed` + `ordered` | EPYC 9554 `owned` | EPYC 9554 `distributed` + `ordered` |
|---|---|---|---|---|
| 1 | 1.136 | 1.864 | 0.727 | 1.068 |
| 2 | 0.674 | 1.447 | 0.470 | 0.780 |
| 3 | 0.614 | 1.341 | 0.379 | 0.742 |
| 4 | 0.591 | 1.295 | 0.318 | 0.682 |
| 6 | 0.591 | 1.432 | 0.250 | 0.636 |
| 8 | 0.591 | 1.568 | 0.250 | 0.614 |

`owned` is 1.5–2.7 times faster than `distributed` with ordered sums.
`distributed` with `field_sums = owner` runs at about the speed of ordered
sums, so the gain comes from the owned step.

Steps 5–49 of a 50-step run are not a steady state, so the rates above
flatten at 4–8 nodes largely for reasons that are not scaling. The slow
steps follow the wall clock, not the step count, and the GMRES solve
takes the same 83 columns in each of them:
- All ranks pause for 1–5 s every 30 s, counted from the start of the job
  or of the MPI launch: 88 of the 91 slow episodes, with 93 % of the
  excess solve time. The cluster's Slurm accounting poll has this period
  (`JobAcctGatherFrequency = 30` with `UsePss`). That the poll is the
  cause is inferred from the timing and has not been tested.
- On EPYC 9554 at 8 nodes, the solve takes 0.08 s per step until about
  19 s after launch, 0.2–0.9 s until about 30 s, and 0.08 s again in the
  two runs that last longer. The cause is unknown. Before the slow window
  the rate is 0.167 s/step, 4.4 times faster than one node.

Rates of long runs have not been measured. Inside the solve:
- The rank with the most field rows has 4.24 times the mean at every rank
  count, because AMPS balances ranks by particles. The other ranks wait
  for it at every reduction.
- The SHARE GMRES (modified Gram–Schmidt) makes about 2,200 reductions per
  step, each 13–17 µs at 8 nodes: about 0.03 s of the 0.08 s solve on
  EPYC 9554. The AMPS backend (`gmres_implementation = amps`,
  `cgs2_block4`, about 250 reductions per solve) does more arithmetic
  instead: its solve is 3–7 % shorter at 8 nodes and 24–37 % longer at
  one node.

Memory is unchanged by the owned step: about 3.1–3.5 GiB per rank on the
full lunar mesh (3.5 GiB at 128 ranks, 3.2 GiB at 1,024), because the
geometry and the particle structures are still replicated.

## ECSIM preconditioner manual

A right preconditioner approximates the inverse of the electric system $A x=b$. GMRES applies $A P^{-1}$ to each search direction and recovers the electric solution in the original variables. The field solver checks the residual of the full electric equation in its documented norm. The preconditioner can change the cost and roundoff of the solve. The current deposit, boundary equations, and field used in the particle push still come from the selected field method.

### Select by field solver and driver

| Driver and field method | Default | Available controls |
|---|---|---|
| Ordinary native ECSIM | `None` in the core. Some drivers, including SW-1, select `BlockJacobiMass`. | `None`, `BlockJacobiMass`, or `BlockJacobiFull` through `LinearSolverSettings.Preconditioner`. The GCV-05 v3 fixture exposes the same names in its parameter file. |
| Bounded wind, `native-constrained-amr` | Symmetric electric-volume scaling with identity right preconditioning. | `native_preconditioner` in `linear_solver: ecsim`: `none`, `block_jacobi_mass` or `block_jacobi_full`, after the same volume scaling. `initial_guess = zero_perturbation` selects a zero starting perturbation. |
| Bounded wind, `composite-nodal` | Symmetric electric-volume scaling with identity right preconditioning. | `linear_solver: ecsim` selects GMRES implementation and budget. No preconditioner key. |
| Periodic analytic fast wave, `composite-nodal` | `archived`. Uses the vacuum Fourier inverse on the uniform entry and electric-volume inverse on the AMR entry. | `preconditioner` in `ecsim_method: full_orbit`. Accepts `archived`, `identity`, `volume`, `vacuum-diagonal`, `scalar-jacobi`, and `point-jacobi`. |
| Bounded composite-nodal cavity and small absorbing sphere verification | `volume` | `AMPS_CAVITY_PC` accepts `volume`, `C-point`, or `C-patch`. The cycles also require the matching `AMPS_CAVITY_CYCLE_FILE`. |
| Periodic fast wave, `edge-face` | Fourier block inverse on the uniform entry and inverse electric metric diagonal on the mixed entry. | Selected by the driver from the mesh and method. |
| Analytic fast wave, `whole-edge-reconstructed` | Inverse diagonal of the reconstructed electric metric. | Selected by the driver. The `initial_guess` setting changes the starting field. |

The `gmres_implementation` key selects SHARE or AMPS GMRES. Ordinary native passes its block-Jacobi setting to either implementation. The bounded `composite-nodal` solve keeps identity right preconditioning with either implementation. `native-constrained-amr` applies its `native_preconditioner` with either implementation. [Native control wiring](../pic_field_solver_ecsim.cpp) · [Bounded electric solve](bounded_composite_nodal.cpp) · [Fast-wave method reader and solve](../../../test/srcFastWave/periodic_fields.h)

### Ordinary native block Jacobi

Each owned corner contributes three electric unknowns. Write the unfiltered native matrix as $A=I+K_{\rm curl}+K_{\rm plasma}$ and let $A_{cc}$ denote the $3\times3$ block coupling corner $c$ to itself.

| Value | Applied inverse | Numerical effect |
|---|---|---|
| `None` | Identity | Baseline. Builds no local inverses. |
| `BlockJacobiMass` | $[I+(K_{\rm plasma})_{cc}]^{-1}$ | Uses the current assembled plasma response, including cross-component coupling at the corner. The local approximation omits the curl term. |
| `BlockJacobiFull` | $A_{cc}^{-1}$ | Includes the local vacuum and plasma coefficients. Use as a comparison arm to measure whether the additional terms improve convergence. |

An application sets the mode before the first native solve.

```cpp
using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
LinearSolverSettings.Preconditioner = LinearSolverPreconditioner::BlockJacobiMass;
```

In a GCV-05 v3 parameter file, set all three keys together. `solver_max_restarts` is a nonnegative integer. `solver_residual_policy` accepts `Report`, `Warn`, and `Error`. Keep the case's `solver_tol` and `solver_max_iter` fixed when comparing modes.

```text
solver_preconditioner BlockJacobiMass
solver_max_restarts 5
solver_residual_policy Error
```

The ordinary runtime `linear_solver: ecsim` block has no block-Jacobi selection key. The native solver rebuilds the local blocks after updating matrix coefficients each solve. The owner applies the inverse before the existing vector halo exchange. A singular or insufficiently conditioned block stops the run. The solver report records the applied mode, block count, minimum reciprocal condition estimate, true residual, GMRES iterations and restarts. When a matched spatial filter uses the filtered diagonal callback, the solver includes that contribution in its local approximation. [Assembly and diagnostics](#52-ecsim-linear-solver-settings) · [GCV-05 v3 parameter example](../../../test/srcGCUniformOscillation/gcv05v3_params_norm_c2.txt)

### Electric-volume inverse on AMR

Let $D$ be the diagonal matrix of lumped electric volumes. At a coarse–fine interface, the volume of an independent electric master includes leaf contributions through the hanging-node constraints. The explicit `volume` arm computes $z=D^{-1}r$ component by component. It needs only the field geometry, which makes it usable at empty plasma nodes and in the field-through-body cavity.

The bounded wind solver already uses $D$ through the symmetric change of variables $A_s=D^{-1/2}AD^{-1/2}$. Its volume term is the identity in scaled coordinates, so inverting that term leaves a GMRES direction unchanged. A second application of the raw $D^{-1}$ in the scaled solve would introduce another volume weighting. This applies to the fixed 2:1 bounded wind case with a field-through sphere and trajectory absorption. The constrained native wind receipt reports `preconditioner=none` for the identity right preconditioner. [Native volume assembly](native_amr_operator.h) · [Bounded wind configuration](../../../test/srcGCUniformOscillation/bounded_wind_comparison.h)

### Periodic composite-nodal `.in` choices

Pass a method file containing this block to an analytic fast-wave executable.

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
  preconditioner = volume
#end ecsim_method
```

| Value | What GMRES applies | Setup and use |
|---|---|---|
| `archived` | Uniform periodic vacuum Fourier inverse on `--analytic-fast-wave`. Electric-volume inverse on `--analytic-fast-wave-amr`, including its uniform controls. | Reproduces the default of the selected entry. |
| `identity` | Leaves the search direction unchanged. | Baseline for the unscaled electric system. |
| `volume` | Divides by the lumped electric volume. | Geometry-only scaling. Includes the constrained fine-leaf contributions. |
| `vacuum-diagonal` | Divides by the diagonal of electric volume plus the vacuum curl product. | Accounts for local curl stiffness without assembling a particle reference. |
| `scalar-jacobi` | Divides by the diagonal of the vacuum operator plus a frozen symmetric plasma reference. | Uses the initial per-leaf species populations and guide field. |
| `point-jacobi` | Applies the inverse of each master's $3\times3$ block of that same reference. | Stores local Cholesky factors and retains Cartesian coupling at each master. |

The last two arms approximate the particle response only in the preconditioner. The full matrix action uses the actual marker positions and magnetized response at every solve. Check `FW_NODAL_PC` for the applied arm, Arnoldi columns, residual, and timings. The driver prints this record for explicit arms other than `archived` or when `dump_pre_solve = on`. [Reference equations and standalone command](#composite-nodal-preconditioning) · [Tracked `.in` examples](../../../input/test/ecsim-method)

To run a pair of arms through the registered compact AMR test, use the Table target from the AMPS root.

```sh
make test_analytic_fast_wave_amr_composite_nodal_preconditioners \
  NODAL_PC_ARMS='volume point-jacobi'
```

Omit `NODAL_PC_ARMS` to run all five explicit comparison arms. The test checks the applied arm and the usual compact wave diagnostics. [Table setup and result paths](../../../test/srcFastWave/README.md#run-the-table-preconditioner-comparison)

### Bounded composite-nodal cavity choices

Use the bounded `gc-coupled-amr-norm` verification executable. Set `AMPS_CAVITY_PC=volume`, `AMPS_CAVITY_PC=C-point`, or `AMPS_CAVITY_PC=C-patch` in the launch environment. The default `volume` needs no hierarchy file. `C-point` uses a damped node-block sweep on each side of a Galerkin coarse correction. `C-patch` applies the same cycle with overlapping incident-leaf patches. Both require `AMPS_CAVITY_CYCLE_FILE` with the matching mesh, wall conditions, timestep, and loading. The absorbing sphere has a separate hierarchy from the body-free cavity. The static-hold entry requires `volume`. Read `PC_CAVITY_ARM` to confirm the applied choice. [Hierarchy generation and run commands](../../../test/srcFastWave/NODAL_PRECONDITIONERS.md#bounded-cavity-and-absorbing-sphere)

In the four-rank, four-step sphere fixture, `volume` used seven columns per step in 4.96 s from launch to exit. `C-point` and `C-patch` used five columns per step in 6.13 s and 6.36 s respectively. The times include reading the hierarchy and exclude offline hierarchy generation. These measurements apply to the small cavity fixture. Judge a different case by elapsed time and true residual with the same mesh, loading, MPI layout, and solve budget. Two weighted sweeps and the additive Schwarz fallback are available in the offline oracle. [Cavity and replay results](../../../test/srcFastWave/NODAL_PRECONDITIONERS.md#evidence-and-decisions)

## ECSIM runtime input manual

The executable's driver chooses which `.in` blocks to read. Choose the reader first, then use the definitions below. A runtime file can select features compiled into that executable. Build-deck settings are read during configuration, and coupled `PARAM.in` commands use a separate reader.

| Reader | Blocks read and file placement |
|---|---|
| Bounded wind, `--bounded-wind -i FILE.in` | Requires `ecsim_method: full_orbit`. Constrained native also requires `native_source: ecsim`. The file can contain `amr: ecsim`, `bounded_magnetic: ecsim`, `material: sphere` for a body case, `linear_solver: ecsim`, and `bounded_openmp: ecsim`. |
| Native fast wave, `--linear-solver FILE.in` | The solver file contains only `linear_solver: ecsim`. The cold-edge refinement driver also accepts a solver-only file through `-i`. |
| Periodic method and analytic fast-wave drivers | A method file contains one `ecsim_method: full_orbit` block. The analytic driver also reads the method-specific settings documented below. |
| Centre-halo coupled crossing, `-i FILE.in` | Reads `ecsim_method: full_orbit`, `amr_crossing: fixture`, and `amr: ecsim` at the root. The AMR weight and population fixtures also have an AMR-only file reader. |
| SW-1 application, `-i FILE.in` with optional `-case NAME` | Reads `field_solver: ecsim`, `linear_solver: ecsim`, `amr: ecsim`, and `material: sphere`. A named case uses the `application: sw1` wrapper and a `case: NAME` block. |
| Magnetic front/wave fixture, `--input FILE.in` | Reads a file containing `magnetic_diffusion`. Applications can also call `MagneticDiffusion::ConfigureFromFile` collectively before the first solve. |
| Standalone library readers | An application can read a filter-only file with `SpatialFilter::ReadInputFile`, a material-only file with `SphereMaterial::ReadInputFile`, or a policy-only file with `AMRPolicies::ConfigureFromFile`. A reader returning settings needs the corresponding `Configure` call. |

### File grammar

`#begin KIND: NAME` opens a named block and `#end KIND` closes it. For an unnamed block such as magnetic diffusion, write `#begin magnetic_diffusion`. Put each `key = value` assignment inside its block. Names and keys must match the reader's vocabulary. A repeated key or repeated sibling block is an error.

`!` starts a comment. A trailing `\` continues an assignment on the next line. `#include "parts/solver.in"` reads the file at that point, relative to the file containing the include. Drivers typically parse and resolve the input on rank zero and broadcast the resulting choices before allocating the advance. The `.in` examples in this manual use the generic runtime grammar. [Grammar reference](../../INPUT_FILE.md#3-grammar) · [Optimization examples and measurements](SETTINGS_OPTIMIZATIONS.md)

### `ecsim_method: full_orbit`

#### `method`

Chooses the field unknowns and the operator used to solve the electric field at the midpoint. When the block is present, `method` is required. The ordinary fast-wave driver without a method file and the default centre-halo crossing select `native`. Bounded wind requires its method block in the runtime file.

| Value | What the solver does | Readers and restrictions |
|---|---|---|
| `native` | Advances electric vectors on corners and, in the default build, magnetic vectors at cell centres. Assembles the ordinary ECSIM rows and solves them on rank owners. | Native fast wave and centre-halo. The centre-halo reader admits `coarse` and `fine` bounded controls for this method. The analytic AMR wave uses uniform controls. |
| `native-constrained-amr` | Assembles rank-owned sparse electric block rows with the coarse–fine electric constraints applied. | Bounded wind with `native_source: ecsim`. |
| `edge-face` | Advances oriented electric circulations on split edges and magnetic fluxes on split faces. | Periodic fast-wave methods and bounded or periodic centre-halo verification builds. |
| `composite-nodal` | Advances three electric components on each independent corner master and magnetic vectors at leaf centres. Applies the constrained curl and particle response as factors. | Fast-wave and centre-halo method readers, and the bounded wind reader with its own fixed hierarchy. |
| `whole-edge-reconstructed` | Uses whole-edge electric circulations and reconstructs the fields used by the three-dimensional update. | Linked periodic fast-wave method reader. On its analytic AMR entry the driver requires a nonzero compact packet. |
| `whole-edge-reconstructed-slab` | Uses the slab prototype for the compact periodic packet comparison. | Analytic AMR fast-wave verification only, with the nonzero compact packet fixture. |

[Method names and common parser](field_method_input.h) · [Field discretizations](#full-orbit-electromagnetic-field-solvers)

#### `preconditioner`

**Default `archived`.** The fast-wave method reader accepts this key with `method = composite-nodal`. A nondefault choice needs the analytic nodal fixture. [Accepted values, examples and diagnostics](#periodic-composite-nodal-in-choices)

#### `dump_pre_solve`

**Default `off`.** The fast-wave method reader accepts `off` and `on` with `method = composite-nodal`. `on` requires the analytic nodal fixture and saves the geometry, field state, right-hand side, and owned marker samples before solves 1 and 4 for preconditioner replay. The dump adds diagnostic output at the solve boundary.

#### `initial_guess` in the method block

**Default `previous`.** In the fast-wave `ecsim_method` block this key belongs to `whole-edge-reconstructed`. `previous` starts the full three-dimensional solve from the previous field. `axial-predictor` first solves the slab predictor and supplies that midpoint as the starting field for the full solve. The predictor is admitted on the analytic AMR packet entry. The warm and uniform analytic wave entries require the previous-field start. The ordinary Maxwell `linear_solver` block uses its own `initial_guess` key and value spelling.

[Fast-wave input and solve](../../../test/srcFastWave/periodic_fields.h) · [Composite-nodal preconditioning](#composite-nodal-preconditioning)

### `native_source: ecsim`

This block is required for `native-constrained-amr` in bounded wind. It sets the source convention and same-state matrix verification. Bounded composite nodal selects its comoving source in the driver.

#### `current`

**Required in the native source block.** Selects the background-flow convention used when depositing the electric solver's particle current source before GMRES.

- `laboratory` forms the source from the body-frame particle velocities and the prescribed electric lift.
- `bounded-relative` first deposits mass and momentum to infer the local bulk flow $U$. The solver smooths $U$, forms the motional electric field $-U\times B/c$, and uses the particle velocity relative to that flow and the corresponding electric lift in the current source. This removes the modeled bulk transport contribution from the field-visible source. The mover still evaluates the actual total midpoint electric field and old magnetic field in the body frame.

#### `compare_reference`

**Default `off`.** Controls a same-state check of the constrained native electric matrix. `on` applies an independent factored operator to a probe and runs a shadow solve on the same frozen field and particles. Before publishing the native result it checks matrix action, residual, and recovered midpoint agreement. `off` runs the selected solver alone. Use `on` for checking matrix assembly and `off` for timing.

### `bounded_magnetic: ecsim`

Optional in the bounded wind reader for `native-constrained-amr` and
`composite-nodal`. Supply at least one key. The [shared parser](bounded_magnetic_input.h)
rejects unknown keys, repeated settings, repeated faces and nested blocks.
The enriched field provider has a separate representation and refuses
this block. Omission preserves both original choices.

#### `boundary`

**Default `interior-average`.** Selects how the old particle magnetic
field is sampled at the six physical box faces. `interior-average` keeps
the volume-weighted interior estimate everywhere. `prescribed` sets
the wall samples to the application's background vector on all faces.
A space-separated list drawn from `x-min x-max y-min y-max z-min z-max`
prescribes just those faces. One selected face suffices at an edge or
corner. The background comes from the application in solver units.
This key takes no field strength or units.

#### `ghost`

**Default `none`.** `all` or a space-separated list drawn from
`x-min x-max y-min y-max z-min z-max` places one mirror layer of ghost
cells at the application's background behind those faces. A wall node of
such a face averages over its interior cells and their ghost images:
the interior average of the perturbation times 1/2 for every selected
face the node lies on. No ghost value is stored and the Maxwell step is
unchanged. A face cannot be both prescribed and ghost. A node on a
prescribed face stays prescribed. `field_partition = owned` refuses
ghost faces. The ghost layer is a solution of Faraday's law only where
the wall electric field is fixed; see the
[equations](#magnetic-sampling-on-the-bounded-mesh), the
[key table](SETTINGS.md#bounded-magnetic-sampling) and
[which faces to select](SETTINGS.md#boundary-conditions-of-a-bounded-wind-field-solver-and-particles).
Experimental (added 2026-12-27). This key takes no field strength or
units.

#### `reconstruction`

**Default `constrained`.** Uses one trace on both sides of a hanging
interface. `level-local` uses restricted parents for coarse samples
and interpolated coarse data for missing fine centres. It leaves a
uniform grid unchanged. Both choices feed the current response and
the particle rotation. See [equations](#magnetic-sampling-on-the-bounded-mesh)
and [complete input examples](SETTINGS.md#bounded-magnetic-sampling).

### `linear_solver: ecsim`

This optional block selects the linear algebra kernel and its budget. The application supplies the tolerance, field equation, and preconditioner. The bounded step checks the true residual of the recovered midpoint before accepting it.

#### `gmres_implementation`

**Default `share`.** `share` selects the linked Fortran GMRES implementation from SHARE. `amps` selects the AMPS C++ implementation. The choice controls Arnoldi arithmetic and Krylov storage during the electric solve. Constrained native uses rank-owned rows with either backend. In bounded composite nodal, SHARE stores rank-owned slices and gathers trial vectors for the factored action. AMPS stores the basis on each rank and evaluates its dot products locally.

#### `orthogonalization`

**Default `cgs2_block4` with AMPS.** This key chooses how a new Arnoldi direction is made orthogonal to the previous basis. `cgs2_block4` calculates projections in groups of four and applies two classical Gram–Schmidt passes. `mgs2` calculates and subtracts one projection at a time in two modified Gram–Schmidt passes. Values of `gmres_threads` above one require `cgs2_block4`.

#### `krylov_dot`

**Default `original` with AMPS.** Controls the local sum order in the dot products that produce GMRES projections and norms. `original` uses an ascending-index sum. `ordered_chunks` uses fixed chunks of 1,024 entries and merges them in order. `interleaved4` advances four chunk sums together and keeps the same within-chunk and merge order. The two chunked choices require `orthogonalization = mgs2`.

#### `gmres_threads`

**Default `1` with AMPS.** A positive integer giving the number of workers per rank for AMPS Arnoldi projection coefficients and vector updates. A value above one requires a host OpenMP build, available pinned cores, and `cgs2_block4`. The threads share a rank's Krylov basis. This setting does not select workers for sparse multiplication, deposit, gather, or particle pushing.

#### `initial_guess`

**Default `previous_field`.** At the start of the electric solve, use the previous accepted full-step electric field as the first estimate. Constrained native represents that start as a zero increment. Composite nodal loads it as a starting midpoint vector. On a restart, GMRES keeps the accumulated estimate and computes another correction.

`zero_perturbation` is accepted by `native-constrained-amr` only. It starts from a zero perturbation field on the free rows, so only the fixed background lift remains and the first residual equals the scaled right-hand side. Every other solve path stops with `ECSIM_NATIVE_AMR_OPTION_OUTSIDE_NATIVE_AMR`. The receipts `ECSIM_NATIVE_CONSTRAINED_AMR_V1` and `ECSIM_GMRES_V1` print the applied start.

#### `native_preconditioner`

**Default `none`.** Right preconditioner P of the `native-constrained-amr` electric solve; no other solve path accepts a value other than `none`. The solve works in the volume-scaled unknown $y=D^{1/2}e_{\rm mid}$, and P is block diagonal with one $3\times3$ block per owned electric master, refactored from the assembled matrix before every solve. It needs no MPI communication to apply.

| Value | Block $P_{cc}$ | Note |
|---|---|---|
| `none` | $I$ | The original solve. |
| `block_jacobi_mass` | $I+s\Gamma_{cc}+4\pi s K_{cc}$ | Identity, radiation impedance and assembled plasma response of the master with itself. Omits the curl term. |
| `block_jacobi_full` | $A_{cc}$ | The complete assembled self block, adding $s^2(L^TV_BL)_{cc}$ to the mass block. |

GMRES applies $AP^{-1}$ with either `gmres_implementation`. The stop test and the `1e-10` certificate still use the true residual of the original equations, so P changes the Krylov path and column count, not the accepted accuracy. A numerically singular block stops all ranks with `ECSIM_NATIVE_AMR_SINGULAR_DIAGONAL_BLOCK`. `ECSIM_GMRES_V1` reports `preconditioner`, `pc_setup_seconds` (rank-0 factorization time), `pc_apply_seconds` (included in `seconds`) and `pc_inverse_defect`, the global maximum of $|B_cB_c^{-1}-I|$. Implementation: [native_amr_operator.h](native_amr_operator.h), [bounded_composite_nodal.cpp](bounded_composite_nodal.cpp).

#### `max_iter_per_call`

**Default `60` columns for either bounded wind method.** Limits the number of Arnoldi columns in one GMRES cycle, including a correction cycle. Increasing it lets the solver search a larger space before restarting and uses more basis memory. The parser accepts a positive integer through `INT_MAX - 2`. Composite nodal limits the cycle and total solve to 250 columns. Constrained native checks that the cycle length times the allowed call count fits in an integer.

#### `max_restarts`

**Default `4` additional calls for constrained native bounded wind.** Bounded composite nodal allows up to 250 calls including the first by default, subject to its 250-column total. An explicit value is a nonnegative integer through `INT_MAX - 1`. `0` permits only the first call. When a cycle ends above tolerance, another allowed cycle solves for a correction using the current true residual. The previous estimate carries forward. Composite caps the call count at 250 and native checks the total column budget.

#### `gmres_diagnostics`

**Default `off`.** `on` prints extra solve records. On bounded methods it also evaluates residuals for alternate starting fields on the same state before the actual solve. These actions provide a diagnostic comparison. The actual solve starts from `previous_field`. `off` avoids the extra diagnostic actions when timing.

Ordinary native applications that read this block use the same backend and arithmetic keys. Their budget comes from their own build and application setup. The built-in limits are 30 columns and zero restarts. Standard fast wave sets 200 and zero through its compile deck. The native analytic driver supplies three restarts if the runtime restart key is omitted, and SW-1 starts with three restarts before applying runtime overrides. [Linear solver parser](linear_solver_input.h) · [GMRES algorithm and examples](../../utilities/gmres/README.md) · [Ordinary native budgets](SETTINGS.md#setting-the-gmres-iteration-budget)

### `field_solver: ecsim`

This block selects the matched spatial filter. The filter changes the fields seen by the particle response and pairs those gathers with transpose scatters in the field solve. The same selection applies to the supported guiding-centre and full-orbit species. It attenuates short grid wavelengths while preserving a constant field. Its use requires the qualified three-dimensional, fixed uniform, host, standalone NEW ECSIM build with centre B, S₂ guiding-centre coupling, both species classes, midpoint stepping, and both Gauss corrections off.

#### `filter`

**Default `off` when the application makes no filter selection.** A supplied block requires a `filter` key. Install the filter after initial fields and particles exist, before the first field step. The matched gathers, response assembly, and scatters then use the selected operator every step.

- `off` uses the ordinary particle and field coupling.
- `full-periodic` applies the compensated binomial smoother $F=2S-S^2$ with wrapping along all three axes. Here $S$ is the separable three-point binomial average. This mode requires physical periodicity and admits the periodic compact assembly.
- `flat-seam` applies the same compensated smoother on a physically periodic mesh, but the smoother cuts the neighbour links across one plane normal to `seam_axis`. The normal endpoint weights move to the endpoint itself. The other directions still wrap, and ordinary Maxwell and particle periodicity remain in effect.
- `bounded-body` uses symmetric local graph weights on a nonperiodic uniform grid. It preserves prescribed wall sites and excludes links through the registered sphere. It supports an empty bounded box or one sphere with the qualified static Dirichlet boundary setup.

#### `seam_axis`

**Default unset.** Supply exactly one of `x`, `y`, or `z` with `filter = flat-seam`. It chooses the normal of the cut used when setting up the filter. Omit the axis for `off`, `full-periodic`, and `bounded-body`.

```ini
#begin field_solver: ecsim
  filter = flat-seam
  seam_axis = y
#end field_solver
```

[Filter input and validation](filter_input.h) · [Catalogue](filter_library.cpp) · [Topology and coupling requirements](spatial_filter.cpp)

### `magnetic_diffusion`

The unnamed block controls an optional numerical electromotive term in the magnetic evolution. All three assignments are required when the block is supplied. Without configuration the library defaults are `time = off`, `space = constant`, and three zero speeds. The supported field advance uses uniform periodic host NEW ECSIM with centre B, $\theta=1/2$, the 81-entry curl stencil, standalone laboratory-current full-orbit Lapenta2017, and a fixed global step. Use zero grad-div blend and disable Gauss correction and matched filtering. The periodic box may contain plasma or vacuum. The setup guard rejects internal bodies and cut cells. The added numerical term enters the field update. Particles use the physical midpoint electric field.

#### `time`

- `off` disables the term and requires `space = constant` and `fixed_speed_over_c = 0 0 0`.
- `lagged` freezes the additional increment from old magnetic field jumps before the Maxwell solve. Faraday uses that frozen increment in the step. Supports `constant` or `minmod` reconstruction.
- `midpoint` uses magnetic jumps at the implicit midpoint. Its contribution enters the electric right-hand side and Krylov action, and the recovered increment is used in Faraday. Requires `space = constant` and the equal directional diffusivity condition below.

#### `space`

- `constant` uses piecewise constant face states, so the jump comes from the two adjacent cell values.
- `minmod` reconstructs each side of a face with a limited slope. This admits slopes where the one-sided differences agree in sign and reduces diffusion on smooth gradients. Uses `time = lagged`.
- `mc` is recognized by the parser as monotonized-central reconstruction. Validation refuses this value in the linked solver. It is an offline comparison arm.

#### `fixed_speed_over_c`

Enter **three space-separated finite nonnegative numbers** in `x y z` order. They set the directional speeds $a_d/c$ multiplying the reconstructed jumps. Zero disables the term in that direction. The lagged update requires $\sum_d (a_d/c)c\Delta t/h_d\le1$ on each cell. The midpoint operator requires the values $(a_d/c)h_d/2$ to agree across directions and owners, including the all-zero control. Choose the speeds with the mesh widths and timestep in mind because they set both smoothing and its physical effect on waves.

```ini
#begin magnetic_diffusion
  time = lagged
  space = minmod
  fixed_speed_over_c = 0.125 0.125 0.125
#end magnetic_diffusion
```

The front/wave fixture checks compatibility with its requested `off`, `minmod`, or `midpoint` test arm. Use the collective library reader for other admitted configurations such as `lagged` with `constant`. [Parser](magnetic_input.h) · [Reconstruction validation](magnetic_reconstruction.h) · [Field equations and work](MAGNETIC_DIFFUSION.md)

### `amr: ecsim`

This block controls the number of physical particles represented by each marker, the MPI publication of destination weights, and optional splitting near a fixed coarse–fine interface. The driver supplies the mesh. The shared AMR parser defaults to `weight_transport = build-default`, `weight_exchange = collective`, and `particle_population = none`. The bounded wind driver selects `conservative` when the block is absent and requires an explicit `weight_transport = conservative` when the block is supplied.

#### `weight_transport`

**Controls how much plasma a marker represents after it crosses into a block with a different nominal weight.** Each simulation marker stands in for a number of physical particles. AMPS stores that number as the product of the block's nominal weight for the marker's species, $W_b$, and a dimensionless correction carried by the marker, $a_p$. The represented particle number is $N_p=W_ba_p$.

With `conservative`, the mover applies one conversion to a surviving marker, after it knows the final destination and before inserting it in a local list or forwarding it to another rank. It replaces the individual correction with

$$
a_{p,\mathrm{dest}}=a_{p,\mathrm{source}}\frac{W_{\mathrm{source}}}{W_{\mathrm{dest}}}.
$$

For example, a coarse block has a nominal weight of **8 physical particles per marker**, and a fine block has a nominal weight of **1**. A marker with correction **1** starts out representing **8 particles**. After the move, the correction becomes **8**, so the marker still represents **8 particles** on the fine block. Carrying the correction of **1** across unchanged would reduce that marker's represented particle number from **8 to 1**. The converted weight is what the next deposit uses to calculate charge, current, and plasma response.

- `conservative` enables this conversion using published weights from the real block owners. It operates between the physical push and particle exchange, without changing the marker's position, velocity, or count. Bounded wind requires this value.
- `legacy` disables the general conservative conversion. An ordinary migrant carries its stored individual correction to the destination, where the local species weight determines its represented particle number.
- `build-default` inherits the application's selection or the compile-time `_PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_` policy. This is the shared parser's default **inside a supplied `amr` block**. Bounded wind selects `conservative` if the entire block is omitted, and rejects `build-default` and `legacy` when the block is supplied.

[Owner weight publication and conversion](particle_weight_transport.cpp)

#### `weight_exchange`

**Default `collective`.** Selects how MPI ranks obtain the source and destination block weights needed by `weight_transport = conservative`. Before the push, a rank obtains the nominal weights of the remote-owned blocks it may forward markers to. The mover then reads those published values during conversion.

- `collective` publishes the remote block weights with `MPI_Alltoallv`.
- `neighbors` sends the same records to the ranks in the cached peer plan with point-to-point MPI. Its cost depends on the number of participating peers.

The payload contains one nominal weight per species for each requested block. Particle migration and the electric solver's field exchanges have their own MPI paths.

#### `particle_population`

**Default `none`.** Controls whether AMPS changes the number of simulation markers near a refinement boundary.

- `none` keeps the existing marker population through transport. The inlet and physical losses still add and remove markers in their normal stages. This is the only value qualified for bounded wind.
- `interface-presplit` is accepted by the shared AMR parser. In drivers that support it, after particle exchange and before the next deposit, AMPS splits eligible markers in nearby coarse cells. The daughter weights sum to the parent weight. This increases the sample count without increasing represented charge or mass. The children inherit the parent's velocity. This mode requires conservative transport and the qualified fixed two-level population fixture. Bounded wind and the linked field crossing reject it at startup.
- `adaptive` is reserved for development. The [particle population library](../particle_population/README.md) provides the AMPS and phase-space kernels, target maps, keyed random draws and isolated MPI owner transactions. See its [complete key list](../particle_population/README.md#input-reference) for required and inactive keys. The normal application rejects adaptive selection. The explicit [body-free](SETTINGS.md#7-body-free-wind-experiment) and [absorbing-sphere](SETTINGS.md#8-absorbing-sphere-experiment) experiments authorize the tested downstream ion method on one fixed geometry. A successful isolated test gives no authorization to resample ions or electrons near a charged surface.

In the isolated fixture the [charge-constrained policies](../particle_population/README.md#charge-constrained-merging)
eliminate one of sixteen markers at a time. They preserve each species'
trilinear charge on the leaf, hence its contribution through the transpose
of the hanging-node interpolation. The `charge-diagonal` variant also
protects the diagonal entries of the Cartesian pressure tensor. Neither
method fixes the spatial distribution of particle current or the full
implicit response matrix. Check those separately before interpreting the
effect of population changes on either AMR field solver.

For a cold drifting population the diagonal method first compares
weighted thermal energy to the raw kinetic energy of the candidate group
in the solver frame. At or below one binary64 relative spacing
($2^{-52}$) of the latter it skips the group. This prevents nearly
identical velocities from producing apparently independent rows just
because those rows were rescaled to unit norm. The [energy calculation](../particle_population/README.md#resolving-peculiar-energy-in-a-drifting-ion-group)
uses velocity differences in extended precision. The rejection affects
the proposed particle edit only. The mover, physical impacts, current
deposit and field equations continue on their normal schedules.

The presplit admission check measures **rank-local** free slots before summing any counts across ranks. The most demanding owner sets the limit. With OpenMP, the serial allocator after the worker join can use another worker's free list. A failure on one rank stops the presplit before any rank changes a list.

#### `base_particles_per_cell`

**Default unset.** Required for `interface-presplit` and for the adaptive planner. For presplitting, a positive integer up to `INT_MAX / 8` sets the nominal fine-cell marker target **per species**. At a 2:1 interface a coarse cell has eight fine-cell volumes, so a value of `8` gives the presplit coarse cell a target of `64` markers of that species. This is a target for splitting existing eligible markers, subject to their availability. Bounded wind uses its established unsplit loading.

#### `collar_cells`

**Default `2` for presplitting.** Allowed values are `1` and `2` for `interface-presplit` and for the isolated adaptive interface target. The number is the search distance in coarse-cell widths used at mesh setup to mark coarse cells near a finer leaf. Only the marked owner cells participate when the presplit stage runs. Omit this key with the bounded wind's `particle_population = none`.

[AMR parser](amr_policy_input.h) · [Presplit and transport policies](amr_policies.cpp)

### `material: sphere`

This optional block supplies a registered sphere's particle policy and material. The application defines its position and radius. Bounded wind accepts it for `body` and `mixed-body`, while a named SW-1 case uses `body = sphere`. The current field advance uses homogeneous Maxwell coefficients through the body.

#### `particle_boundary`

**Default `absorb`.** Decides what happens once the mover finds a sphere impact. `absorb` deletes the marker and records the collected particle. The shared parser also accepts `reflect`, which returns the marker to the exterior using the boundary law, and `ambipolar`, which selects collection or reflection with a local charge budget. Bounded wind accepts `absorb`. The guiding-centre SW-1 screen admits its trajectory collection policies and the full-orbit screen can exercise reflection. The general sphere parser disallows ambipolar collection with endpoint geometry.

#### `particle_geometry`

**Default `trajectory`.** Selects which region counts as solid when loading particles and when checking their drift for absorption.

- `trajectory` checks the complete drift segment against the analytic sphere and absorbs at the first surface contact. A chord can produce a hit even when the drift ends outside. The contact position is used for the surface-charge ledger.
- `endpoint` locates the destination cell after the full drift. A cell counts as solid when its centre is strictly within the analytic radius. The marker is collected at its endpoint if the destination cell is solid. A drift that crosses the sphere and ends in a cell classified as exterior survives that test. This choice counts collected charge without storing a surface contact.

#### `relative_permittivity`

**Default `1`.** The sphere's dimensionless dielectric constant, $\epsilon_{\mathrm{inside}}/\epsilon_0$. The material parser reads a positive finite number at startup. The homogeneous Maxwell setup requires `1`, which uses the same field coefficients inside and outside the sphere. A positive nonunity input can parse, then fails the field capability check. The particle absorption geometry is controlled by `particle_geometry`.

[Sphere material input](sphere_material_input.h) · [Particle contact and endpoint implementation](SETTINGS.md#spherical-particle-collection-in-full-orbit-ecsim)

### `bounded_openmp: ecsim`

This block controls the work done by each rank and its threads. In the current interface a supplied block requires `mode`, `deposit`, `operator`, `mover`, and `diagnostics`. When the whole block is absent, the MPI-only driver uses serial field phases, the original storage and ordinary exchange ordering. An OpenMP build for the bounded conservative particle path uses `mode = hybrid` even in a one-worker control.

#### `mode`

**Required in a supplied block.** `reference` uses one worker per rank with `mover = blocks` and serial field phases. Choose it for the MPI-only comparison. `hybrid` enables the qualified OpenMP execution path, so the field phases and mover can each use their selected teams. The check occurs at startup and requires fixed, unnested teams and the supported mover and particle-list configuration.

#### `deposit`

**Required in a supplied block. Effective default `serial` without the block.** Selects how the solver prepares particle current and the field-dependent response before solving for the electric field. `serial` traverses cells on the initiating thread. `cells` distributes complete cells to workers, then combines the contributions in reference order before MPI completes the source. This is the deposition half of T1.

#### `gather`

**Default `serial`.** Selects how the updated midpoint electric field is interpolated to the particles after GMRES and before the push. `serial` evaluates the samples on the initiating thread. `samples` evaluates independent groups of particles on workers and then accumulates the work audit in particle order. This is the gather half of T1.

#### `operator`

**Required in a supplied block. Effective default `serial` without the block.** Controls execution of the action that takes a trial electric field and returns its matrix–vector product. `serial` evaluates the local action on the initiating thread. `threaded` shares native sparse rows or the composite curl, transpose and response across workers. Composite nodal also uses those kernels in field preparation and recovery. Its threaded action requires `curl = packed`. The physical residual check retains its separate serial action.

#### `assembly`

**Default `serial`.** Controls who fills the numerical coefficients of the constrained native sparse matrix before GMRES. `serial` accumulates the particle response blocks on the initiating thread. `threaded` assigns whole 3×3 destination blocks to workers and keeps the original order within each block. MPI combines remote contributions at their row owners. Composite nodal applies its factored operator and requires `assembly = serial`.

#### `field_threads`

**Default inherits the mover team size when a field phase is threaded.** Enter a positive integer. A threaded field phase requires at least two workers and the corresponding core allocation and OpenMP capacity. This team runs deposit, gather, operator, or assembly regions selected above. When all these phases are serial, the effective field team is one. `field_threads = 4` with `OMP_NUM_THREADS=1` exercises threaded field work while holding the particle push to one worker.

#### `mover`

**Required in a supplied block. Effective default `blocks` without the block.** Partitions the particle push after the field has been gathered. `blocks` gives each worker a range of complete mesh blocks. `cells` builds work ranges from local cells and their marker counts, so one heavily populated block can be shared. Both use the team set by `OMP_NUM_THREADS`. The numerical push and sphere policy are selected separately.

#### `diagnostics`

**Required in a supplied block. Effective default `summary` without the block.** `summary` prints the normal run summary. `trace` adds rank-local elapsed times and call counts for the field and mover phases. `witness` also checks the optimized storage actions and writes field time levels, particle digests, and available body-charge slots at each step. Use `witness` with sorted lists for numerical comparisons and `summary` for launch-to-exit timing.

#### `shape`

**Default `ordered-map`.** Controls how particle interpolation weights are stored and accumulated across coarse–fine constraints. `ordered-map` constructs the reference ordered map of master-node weights for each sample. `compact` builds each leaf's slot map once and reuses arrays for the particle weights. It affects the comoving mass and momentum deposit when active and the midpoint force gather on each push. [Compact shape details](#compact-interpolation-and-curl-storage-on-bounded-fixed-amr)

#### `curl`

**Default `ordered-map`.** Controls the representation of the discrete curl and its transpose. `ordered-map` traverses the original maps. `packed` builds contiguous row arrays at setup and applies the same coefficients in the reference order. It serves field preparation and recovery for both methods, and every factored GMRES product for composite nodal. [Packed curl details](#compact-interpolation-and-curl-storage-on-bounded-fixed-amr)

#### `particle_order`

**Default `exchange`.** `exchange` keeps the build's ordinary exchange order. `sorted` sorts particles after MPI exchange, so the next step deposits contributions in a deterministic list order. Use `sorted` when checking bitwise agreement between variants. When timing, keep the order policy identical in both runs.

#### `krylov_vectors`

**Default `serial`.** The bounded execution parser also recognizes `fixed_chunks` as a reserved value. Startup refuses that value in this implementation. The working control for threaded GMRES projections is `gmres_threads` in the separate `linear_solver: ecsim` block.

[Execution parser and defaults](bounded_openmp.cpp) · [Execution policy](bounded_openmp.h)

### `amr_crossing: fixture`

This block belongs to the centre-halo field and particle crossing fixture. It determines the mesh geometry and boundary topology before allocating field storage. Omitting the block gives `mesh = coarse` and `topology = bounded`.

- **`mesh`** is required if the block is supplied. `coarse` makes the uniform coarse reference, `fine` makes the uniform fine reference, and `mixed` inserts the fixed 2:1 patch. The mixed mesh uses `edge-face` or `composite-nodal` in this fixture.
- **`topology`** defaults to `bounded`. `bounded` uses the nonperiodic closure, and `periodic-xyz` identifies the seams in all three directions. The selected topology must match the build. The periodic fixture uses an alternative method. Run ordinary periodic native in the wave driver.

[Crossing reader](../../../test/srcGCCenterHalo/linked_field_method.h) · [Fixture build and method guards](../../../test/srcGCCenterHalo/main.cpp)

### `application: sw1` and `case: NAME`

These are SW-1 document wrappers. Use `-i FILE.in` for a flat file of SW-1 runtime blocks, or `-i FILE.in -case NAME` to select a named case in a single `application: sw1` wrapper. A case name is case-sensitive and can contain letters, digits, underscores, and hyphens. It has no implicit default. The selected case overlays the common assignments and child blocks from its wrapper, then the driver validates the resolved settings.

**`body`** is required in the resolved named case. `none` initializes the domain without a sphere. `sphere` registers the internal sphere before particle loading and makes `material: sphere` available. The material block supplies the particle boundary law and field material parameters. Every resolved case requires at least one supported runtime block.

```ini
#begin application: sw1
  #begin field_solver: ecsim
    filter = off
  #end field_solver
  #begin case: sphere
    body = sphere
    #begin material: sphere
      particle_boundary = absorb
      particle_geometry = trajectory
      relative_permittivity = 1
    #end material
  #end case
#end application
```

Use the bounded SW-1 build for this example. [SW-1 input adapter](../../../test/srcGCUniformOscillation/filter_case_input.h) · [Case grammar](../../INPUT_FILE.md#3-grammar)

### Related native build-deck and coupled controls

The traditional `.input` build deck and FLUID `PARAM.in` select some of the values inherited by the runtime controls. Their syntax is separate from `#begin … #end` blocks. Consult the [AMPS build and model settings](SETTINGS.md#4-the-application-input-file) for the remaining compile-time mesh, units, mover, and coupling choices.

| Reader and command | Default and accepted values | Effect |
|---|---|---|
| Build deck `#General`, `ECSIMMaxIterPerCall` | `30`. Integer from `1` through `2147483645`. | Sets the compiled shared `EFieldIter` budget inherited by the Maxwell solve and the legacy FLUID Poisson solve. A runtime Maxwell override takes precedence for Maxwell. |
| Build deck `#General`, `ECSIMMaxRestarts` | `0`. Integer from `0` through `2147483646`. | Sets the compiled allowance for additional Maxwell GMRES correction cycles. |
| Build deck `#General`, `DivEDiscretization` | `DEFAULT` for 81 entries. `YUXI` selects 375 entries. | Chooses the compiled grad-div row support used in electric matrix assembly. |
| Build deck `#General`, `CorrectionFactorDivE` | `0`. Finite number in `[0,1]`. | Sets the spatial grad-div blend. Values above `1e-6` require the 375-entry build. The matched filter and the fixed bounded comparison require zero. |
| FLUID `PARAM.in`, `#EFIELDSOLVER` | Reads `EFieldTol` then `EFieldIter`. The compiled fallbacks are `1e-6` and `30`, with the iteration budget overridable at build time. Use a positive finite relative tolerance and a positive iteration budget. | Sets the shared tolerance and per-call budget used by the coupled field solve unless Maxwell overrides them, and by the legacy FLUID Poisson path. |
| FLUID `PARAM.in`, `#DISCRETIZATION` | Reads `th`, `gradRhoRatio`, `cDiff`, `ratioDivC2C` in that order. ECSIM starts with `theta = 0.5` and blend `0`. `ratioDivC2C` must be in `[0,1]`. Use a time coefficient supported by the enabled mover and field options. | `th` sets the time level of the implicit electric field. `ratioDivC2C` sets the spatial grad-div blend used for the rows and RHS supports. The reader consumes `gradRhoRatio` and `cDiff` as format fields. |
| FLUID `PARAM.in`, `#DIVE` | Particle Gauss correction defaults to off. `F` turns it off. The reader enables it for other `divECleanType` tokens. | Selects the legacy coupled particle position correction after the push and particle exchange. |

[Build-deck parser](../../../ampsConfig.pl) · [FLUID command reader](../pic_fluid.cpp) · [Native solve controls](SETTINGS.md#setting-the-gmres-iteration-budget)

## Post-exchange ion merging in the bounded AMR experiment

[The owner controller](../particle_population/population_wind.h) acts at the end of the physical particle step, after the reservoir and MPI exchange. Let $p$ be a marker and $S_{pi}$ its constrained shape at electric master $i$. The represented ion population has positive weights $w_p$. The edited contribution to master charge is

$$
\Delta Q_i=e W_0 \sum_p (w'_p-w_p) S_{pi}.
$$

For a deleted marker take $w'_p=0$. The selected coarse cells have no hanging corners. Constraining the eight corner sums fixes the assembled charge to storage precision. Leaving the positions and velocities of survivors unchanged also allows a direct check of their post-commit weights. The three components of $\sum_p w_p \mathbf v_p$ and the three Cartesian sums $\sum_p w_p v_{p,d}^2$ are additional constraints. There is no constraint fixing all $\sum_p w_p S_{pi}S_{pj}$ or $\sum_p w_p S_{pi}\mathbf v_p$. The response and subsequent trajectories may change.

The cache used for push $k+1$ must therefore be prepared from committed generation $k$. Constrained native prepares the new deposit and assembled rows immediately, even after the last push. Composite nodal rebuilds the factored action at the next solve. [The independent response calculation](../particle_population/population_response_driver.h) compares the actual gather, relative-current affine source, drift moments and three operator probes against a second pass over the committed lists. Native also checks the assembled sparse action. Both paths check the generation on consumption. The solve history and inlet clocks remain unchanged.

Use the [runtime instructions](SETTINGS.md#7-body-free-wind-experiment) and [paired verification procedure](../../../test/particle_population/phase5.md). The [absorbing-sphere experiment](../../../test/particle_population/phase6.md) adds trajectory hits and a local retained-charge ledger to this comparison.

### Population control around the insulating sphere

On the fixed two-level lunar test, the spherical boundary removes a marker
at its first trajectory intersection. Its charge is booked to the centre
store before arrival protection and ion population control. A merge is
a change in sampling. It transfers no represented charge to the sphere.
If a new inlet marker takes the slot of a deleted particle, that slot
is ineligible until the next push.

The [sphere mask](../particle_population/population_wind_audit.h) protects
all fine cells, including empty cells. At setup it maps every fine corner
through the constrained nodal traces. For each allowed coarse leaf, all
eight corners must be regular, no corner may use a protected master, and
enlarging the leaf by two coarse spacings on each side must still leave
it clear of the sphere. Refuse the experiment if these tests would change
the prescribed masks. Later, the [owner check](../particle_population/population_owner.cpp)
requires a single registered absorber, its initialized store and the
geometry-bound planner. The rule protects the direct deposition stencil.
Field evolution and subsequent particle motion can still carry differences
into the wake or to the surface.

For species $s$ let $I_s,O_s,H_s$ count entries, outer exits and hits in
one push. Let $M_s$ count net removals through merging and write $W(A)$
for the sum of physical weights of the events in set $A$. The live marker
count $N_s$, represented population $P_s$ and stored body charge obey

$$
\begin{aligned}
\Delta N_s &= I_s-O_s-H_s-M_s, \\
\Delta P_s &= W(I_s)-W(O_s)-W(H_s), \\
\Delta Q_{\rm body} &= e\,[W(H_{\rm p})-W(H_{\rm e})].
\end{aligned}
$$

Independently integrate the signed stored density over Cartesian leaf
volumes and the two unsigned fluences over spherical area. Sampled
plasma regions use exterior cell centres. The global charge balance
includes the entire contact stencil, even in cells with centres inside
the body. The sum of mobile and stored charge can change only by net
charge flux across the six faces. Check each species before forming the
signed sum because opposite errors can cancel.

For the direct charge check accumulate each edited corner contribution
at its actual master. For leaf $K$ take the maximum absolute prefix over
all incident masters and over the time window. Require this value to be
at most 10% of the corresponding unedited laboratory-current continuity
defect. Exact zero in the solid is included. A zero direct edit follows
from disjoint master support, never from a density threshold. The
[matched checks](../../../test/particle_population/phase6_charge.py)
include unedited cells sharing a master with a possible edit. Use
separate unedited trajectories for cold and warm plasmas, and a fresh
start at physical push 401 for the late window. This diagnostic tests
the resampling operation. It does not enforce Gauss's law or couple
the retained charge back into the electric field.
