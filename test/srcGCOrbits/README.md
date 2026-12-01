# GCV-04 — single-marker guiding-centre orbits through the production implicit GC push

| Item | Value |
|---|---|
| ID / name | GCV-04 (provisional label, unregistered; not a srcMoon U/I roadmap ID), "GC orbits in prescribed static fields" |
| Gate definition | `src/pic/gyro/PHASE1_DESIGN.md` §5, row GCV-04 (frozen 2026-11-27) |
| This document | Concrete instantiation of that row: numbers, levels, bounds. **Frozen before the first AMPS run (2026-11-27).** The acceptance constants are also in `gcv04_oracle.py` and are written into every `result.json` |
| Status of the capability | EXPERIMENTAL (GC + ECSIM guard D1 in force) |

## 1. Purpose

Verify the production GC push `PIC::GYROKINETIC::Mover_ECSIM_Implicit` (PHASE1_DESIGN.md §2.5) against closed-form
guiding-centre theory, marker by marker, with no field solve and no deposit:

- (a) uniform E×B drift and parallel acceleration: exact to round-off;
- (b) ∇|B| drift in a linear-|B| slab: exact to round-off (the field is represented exactly);
- (c) curvature + ∇B drift in the vacuum field B = B0 R0/r φ̂: O(Δx²) interpolation error, order ≥ 1.8 under Δx refinement;
- (d) mirror bounce in a paraxial bottle, on the axis (d1) and near the axis (d2): period order ≥ 1.8 in Δt, ε = ½mv∥² + μ|B| bounded and converging.

It separates kernel/formula correctness (K1, done elsewhere) from production wiring (time levels, B buffer, E levels,
units, relocation, list protocol, MPI exchange) and from the time/space accuracy of the declared scheme.

## 2. Production capability

The implicit GC push of Phase 1 (PHASE1_DESIGN.md §2.5, §6): the shared L3 kernel `gc_implicit_response.h`, the L1
field access `ECSIM::GetGCMagneticFieldAndGradient` / `GetGCElectricField`, the push and its relocation protocol in
`src/pic/gyro/gyro_mover.cpp`, the particle-list update of the ECSIM mover loop, and `PIC::Parallel::ExchangeParticleData`.

## 3. Production entry points

| Step | Production code used | Driver role |
|---|---|---|
| mesh, blocks, cell measure | `mesh->init/buildMesh/AllocateTreeBlocks/InitCellMeasure`, `PIC::Init_AfterParser`, `PIC::Mover::Init` | calls |
| time step | `ParticleWeightTimeStep::initTimeStep`, `ECSIM::Init_IC` (sets `ECSIM::dtTotal = GlobalTimeStep[0]`) | provides `localTimeStep`, `SetIC` |
| fields | the ECSIM storage `MagneticField.RelativeOffset + {CurrentBOffset, PrevBOffset}`, `ElectricField.RelativeOffset + {CurrentEOffset, OffsetE_HalfTimeStep}` | writes the analytic field (§5.3) |
| marker | `ParticleBuffer::InitiateParticle`, `SetVParallel`, `SetMagneticMoment`, `SetVNormal`, `GYROKINETIC::SetV_drift`, `SetGuidingCenterSpecies` | calls |
| push | `PIC::GYROKINETIC::Mover_ECSIM_Implicit(ptr, ECSIM::dtTotal, node)` | calls (direct path) |
| list update | the epilogue of `PIC::Mover::MoveParticles()` (MPI-only): `FirstCellParticleTable ← tempParticleMovingListTable`, local + boundary-layer blocks | thin copy (≈15 lines, `PushDirect()`) |
| exchange | `PIC::Parallel::ExchangeParticleData()` | calls |
| dispatch diagnostic | `PIC::Mover::MoveParticles()` (production ECSIM mover loop) instead of the direct call | `-push-path moveparticles` (not gated) |
| field read-back (I7) | `ECSIM::GetMagneticField`, `GetMagneticFieldGradient`, `GetElectricField` | calls once |

No test-only physics: the driver contains no GC equation. The guard D1 is opted into
(`ECSIM::AllowExperimentalGuidingCenterCoupling = true`), as in GCV-01, because the test examines only the push.

## 4. Configuration

| Item | Value |
|---|---|
| Application | `test/srcGCOrbits`, inputs `input/test/gc-orbits-norm.input`, `gc-orbits-si.input` (they differ only in `_PIC_FIELD_SOLVER_INPUT_UNIT_`) |
| Build | `./Config.pl -application=test/gc-orbits-{norm,si} -spice-path=nospice; make -j8 amps` (MPI, no OpenMP, no AVX GC path) |
| Macros | `_PIC_GYROKINETIC_MODEL_MODE_`, `_USE_MAGNETIC_MOMENT_`, `_USE_PARTICLE_V_PARALLEL_NORM_` ON; ECSIM; B centre-based; periodic BC OFF; debugger ON; `BlockCells=8,8,8`, `GhostCells=1,1,1`, uniform mesh |
| Species | H+ (declared, never loaded), electron = the only GC species |
| Kernel options | θ = ECSIM::theta = 0.5; `Implicit::PolarizationEnabled` = default (true); recorded in `meta.json` |
| Mesh | non-periodic cube of 16 cells per direction, 2×2×2 blocks of 8³ cells, cell size h; checked (cell size to 1e-12 h, 8 blocks) |
| MPI | np 1 for every case; np 4 for a1, a3, b2, c L1, d2 L0 (decomposition independence) |

## 5. Inputs (fixture)

### 5.1 Physical scenario (both builds)
Electron (production species table: q = −1.602176565e-19 C, m = 0.000548579909 amu), B_ref = 10 nT,
v⊥0 = 1000 km/s, Ω0 = |q|B_ref/m, ρ0 = v⊥0/Ω0 ≈ 569 m. μ = m v⊥0²/(2|B(x0)|).

NORM: q, m, B_ref, v⊥0 are converted with the production `picunits::si2no_q/si2no_m/si2no_B/si2no_v`
(Factors from 1 km, 100 km/s, m_p — the GCV-01 normalization). Everything else (h, Δt, E, L, R0, x0) is derived in
code units from Ω0 and ρ0, so the dimensionless fixture is identical in both builds and magnetized
(Ω0Δt ≥ 1 in every case).

### 5.2 Cases (frozen table; `CaseTable` in `main.cpp` = `CASES` in `gcv04_oracle.py`, checked by I3)

| Case | Field | Parameters | Ω0Δt | Steps | Domain lower corner, start (units of h) |
|---|---|---|---|---|---|
| a1 | uniform, b = ẑ, E = E0 x̂ | v_E = E0/B0 = 0.1 v⊥0, v∥0 = 0.2 v⊥0, h = 4ρ0 | 10 | 12 | (−8,−8,−8), (0.3, 5.1, −4.3) |
| a2 | a1 + E∥ ẑ | (q/m)E∥Δt = −0.05 v⊥0 (v∥ changes sign) | 10 | 12 | (−8,−8,−8), (0.3, 5.1, 2.1) |
| a3 | oblique: b = (1,2,2)/3, E⊥ ∥ (2,1,−2)/3, + E∥ b | as a2 | 10 | 12 | (−8,−8,−8), (−2.3, 3.7, 1.9) |
| b1 | B = B0(1 + n·x/L) b, b = ẑ, n = x̂ | L = 100ρ0, h = L/32, v∥0 = 0.02 v⊥0 | 100 | 12 | (−8,−8,−8), (1.3, −0.7, −4.1) |
| b2 | as b1, b = (1,2,2)/3, n = (2,1,−2)/3 | as b1 | 100 | 12 | (−8,−8,−8), (0.6, −1.2, −3.4) |
| c | B = B0 R0/r φ̂, axis ∥ ẑ through (−R0, 0) | R0 = 100ρ0, v∥0 = v⊥0, h_k/R0 = 1/16, 1/32, 1/64, 1/128 | 1 | 8 | (−7,−3,−13), origin (a cell corner at every level) |
| d1 | B = B0[(1+z²/L²)ẑ − (x z/L²)x̂ − (y z/L²)ŷ] | L = 100ρ0, h = L/8, v∥0 = 0.5 v⊥0 (z_m = L/2), ω_bΔt = 0.2, 0.1, 0.05, 0.025 | 100 ω_bΔt | ⌈9.25·2π/(ω_bΔt)⌉ | (−4,−4,−7), origin (on the axis) |
| d2 | as d1 | start r0 = L/16 off the axis | as d1 | as d1 | (−4,−4,−7), (0.5, 0, 0) |

Notes:
- ∇·B = 0 exactly for every field. The slab and the bottle carry a current; that is irrelevant for the push.
- ρ0/L = ρ0/R0 = 0.01.
- ω_b = v⊥0/L is the on-axis bounce frequency, sqrt(2μB0/(mL²)).
- The orbit of every case stays at least 2 cells inside the domain. This is checked a priori with the replica (§11) and on every run (I6).

### 5.3 Field writing
- The analytic B is written at each centre node's own position, x = xmin + (i+½)Δx, for i over the ghost range. It goes into both centre buffers.
- The analytic E (zero for b, c, d) is written at each corner node, x = xmin + iΔx. It goes into both corner time levels.
- This is done for every allocated block, including the boundary-layer blocks of the other ranks.
- No exchange is applied afterwards: every copy already holds the analytic value.
- The test calls `CaptureDepositElectricField()` after it writes the fields.
  This supplies the Phase 2 WI-1 E^n buffer to both direct and dispatched
  pushes. The prescribed field stays static for the entire run.

As a result:
- E^{n+θ} = E^{n+1} = E^n at every time level, so v_pol = 0.
- The B buffer that the push reads (PrevBOffset) holds the field.

### 5.4 Marker
- One GC electron, X^{1/2} = x0, v∥^0 = v∥0, μ as above.
- V = v∥0 b(x0), v_drift = 0, v_normal = v⊥0, weight correction 1 (irrelevant for the push).

## 6. Independent reference (oracle)

### 6.1 Analytic fields
B(x) and ∂_iB_j are given in closed form (`field_B_gradB` in the oracle, `AnalyticB` in the driver).

### 6.2 Closed-form oracles

These are the drifts and period of the first-order GC model (Littlejohn / Cary–Brizard), which the push implements.
In every case below B*∥ = |B| because b·∇×b = 0, and v_pol = 0.

**(a) Uniform fields.** b is uniform, so B* = B and E* = E. Per step:
- v∥^{n+1} − v∥^n = (q/m)E∥Δt exactly.
- The displacement is ΔX = Δt[v∥^{n+1} b + E×B/B²].

**(b) Slab.** b is uniform and ∇|B| = (B0/L)n ⊥ b, so B* = B and b·∇|B| = 0.
- v∥ is constant.
- The drift is V = (μ/q) B×∇|B|/B². It is constant because n·X is constant along the orbit.
- The trilinear interpolant of a linear field, and its centred difference, are exact. The push should therefore reproduce the drift to round-off.

**(c) Vacuum field.** With b = φ̂:
- ∇×b = ẑ/r, b·∇×b = 0, ∇|B| = −(|B|/r) r̂.
- B* = |B|φ̂ + (m v∥/(q r))ẑ.
- B*·∇|B| = 0, so v∥ is constant.

The GC velocity is v∥φ̂ + V_z ẑ, with

```
V_z = (m/(q|B|r)) (v∥² + v⊥²/2),   |B| r = B0 R0.
```

For electrons with B along +φ̂ the drift is along −ẑ; the sign is validated by a full orbit (V3).

**(d1) Bottle, on the axis.** |B| = B0(1+z²/L²), b = ẑ, ∇×b = 0, so the motion is exactly harmonic:
- ω_b² = 2μB0/(mL²).
- T0 = 2πL/v⊥0 for every amplitude. The adiabatic integral and the small-amplitude value coincide.

**(d2) Bottle, near the axis.** In this axisymmetric field ∇×b ∥ φ̂ ⊥ ∇|B|. Therefore:
- The meridional GC motion is exactly the 1-D motion along the field line r²(1+z²/L²) = r0², in the potential μ|B(s)|.
- The azimuthal drift does not change the bounce.
- The period is the adiabatic integral T = 2∮ds/v∥. It is evaluated by Gauss–Legendre quadrature after the substitution z = z_m sin t.
- T(r0 = L/16)/T0 = 0.999659.

### 6.3 Replica of the declared discretization (a-priori tool and diagnostic only)
`Lattice` + `kernel_response` + `replica_push` re-implement the declared algorithm from the design text. That algorithm is:
- the L1 contract: trilinear cell-centred interpolation, and centred half-cell differences of the interpolant;
- the affine kernel of §2.3;
- the push of §2.5.

The replica is used for three things:
1. the a-priori bounds and margins (§11);
2. the analysis of §11.4;
3. a non-gated diagnostic: the measured orbit compared with the replica (`replica_diagnostic` in `result.json`).

It is never the acceptance oracle.

### 6.4 Validation of the oracles (`gcv04_oracle.py validate`, recorded with every campaign)

| Check | Method | Result (2026-11-27) | Criterion |
|---|---|---|---|
| V1 E×B, E∥ | full-orbit Boris, Ωdt = 0.02, 40 gyro-periods, a3 geometry | 3.4e-8, 7e-14 | ≤ 1e-3 |
| V2 ∇B drift, sign and size | full orbit, b1 slab, ρ/L = 0.01 and 0.005; μ and X taken at the GC | 4.2e-4, 3.8e-4 | ≤ 3ρ/L |
| V3 curvature + ∇B drift, sign and size | full orbit, field (c), ρ/R0 = 0.01 and 0.005 | 6.7e-3, 3.3e-3 (first order in ρ/R0, as expected for a first-order drift) | ≤ 3ρ/R0 |
| V4 the (c) closed form equals the continuous Littlejohn RHS | direct evaluation | 4e-16 | ≤ 1e-13 |
| V5 bounce periods | quadrature vs 2πL/v⊥0 on the axis: 1.4e-12; quadrature n = 96 vs 192: 4e-12; RK4 of the continuous GC equations on and off the axis: 5e-14, 2.3e-12; full orbit on the axis: 3.0e-5 | | 1e-10, 1e-8, 2e-3 |
| V6 period measurement (cubic crossing interpolation) | exact leapfrog of the harmonic oscillator vs 2π/ω̃ | ≤ 6e-9 | ≤ 1e-3 × (ωΔt)²/24 |
| V7 NORM unit system | dimensionless invariants of the re-derived factors (ΩΔt, E/(vB), vΔt/L, qEΔt/(mv)) | ≤ 2.2e-16 | ≤ 1e-12 |
| V8 species table vs CODATA 2018 | e, m_e | −4.3e-8, −1.1e-10 | ≤ 1e-6 |

## 7. Units, frames and time

- **Units.** SI-form Lorentz/GC equations in the push's code units:
  - SI build: C, kg, V/m, T, m, s, J/T.
  - NORM build: picunits-normalized values. ECSIM's c = 1 Gaussian form coincides with the SI-form equations.
- **First-principles checks.** The oracle re-derives the NORM factors from their documented definitions (I4). It also checks:
  - the dimensionless invariants (V7);
  - that the driver's q, m, B0, v⊥0, h, Δt, μ, E, positions equal the frozen table evaluated with the reported species values (I3, ≤ 1e-12).
- **Frame.** Cartesian mesh frame. The fields are static and there is no frame motion.
- **Time convention.** Row k of `traj.dat` holds X^{k+1/2}, v∥^k, μ, with t_k = kΔt (relative). V, v_drift and v_normal in row k are the values committed by push k.

## 8. Deterministic and stochastic controls

- No random numbers are drawn; `rnd_seed(100)` is recorded.
- There is one marker.
- The trajectory is deterministic. np 1 vs np 4 is compared with a tolerance, not bitwise, although bitwise identity is reported.

## 9. Procedure

`run_gcv04.sh --tree T --build norm|si --out O` runs every case in both builds. Running only (a) and (b) in both builds would be enough under the frozen row, but (c) and (d) are cheap (< 1 min), so they are run in both as well. The steps:

1. Configure and build. Snapshot the inputs, the source revision and the diff; write the build manifest.
2. Run `validate` (§6.4) and `plan` (§11).
3. np 1, direct path: a1, a2, a3, b1, b2 (level 0); c, d1, d2 (levels 0–3). Run `evaluate` on each run.
4. `group` over the levels of c, d1, d2 (§12.3–12.5).
5. np 4: a1, a3, b2, c L1, d2 L0. Compare each with np 1 (`cross`).
6. Dispatch diagnostic (not gated): a3, c L1 through `PIC::Mover::MoveParticles()`, compared with the direct path.
7. `buildstatus` writes `gcv04_status.json`.

## 10. Metrics

1. **(a), (b), per step n.** ΔX = X^{n+1} − X^n.
   - e_perp = |(I−bb)ΔX/Δt − V_oracle| / |V_oracle|.
   - e_par = |b·ΔX/Δt − v∥,exp^{n+1}| / v_ref.
   - e_vpar = |v∥^{n+1} − v∥,exp^{n+1}| / v_ref.
   - e_dvpar = |(v∥^{n+1} − v∥^n) − (q/m)E∥Δt| / |(q/m)E∥Δt|.
   - e_mu.
   - (b) only: e_gradB_dir = |n·ΔX|/(Δt|V|), and e_eps (the change of ε).
   - Commit contract: c_V = |V_stored − ΔX/Δt|/|ΔX/Δt|; c_vdrift = |v_drift − (ΔX/Δt − v∥^{n+1}b)|/|V_oracle|; c_vnormal = |v_normal/sqrt(2μ|B(X^{n+1/2})|/m) − 1|.

   Each metric is the maximum over n. v_ref = max(sqrt(v∥0² + v⊥0²), max|v∥,exp|), the particle speed. Round-off of the vanishing b·∇|B| term enters through kicks of order v⊥, not v∥0.
2. **(c), per level k.**
   - e0 = (ΔZ^0/Δt)/V_z(X^0, v∥^0) − 1: step 0, at a cell corner common to all levels.
   - The orbit maximum and RMS of e_n = (ΔZ^n/Δt)/V_z(X^n, v∥^n) − 1.
   - Not gated: ⟨v_r⟩/|V_z| = (r_N − r_0)/(NΔt)/|V_z|, and its value predicted for the declared tangent-step transport (§11.4).
3. **(d), per level.**
   - e_T = T_meas/T_ref − 1. T_meas = (t_last − t_first)/(K−1) over the upward zero crossings of z(t); each crossing is the root of the cubic interpolant through 4 samples.
   - δε_max = max_n |ε^{n+½}/ε_ref − 1|, with ε^{n+½} = ½m((v∥^n+v∥^{n+1})/2)² + μ|B(X^{n+½})| (time-centred, analytic |B|) and ε_ref = ½m(v∥^0)² + μ|B(X^{1/2})|.
   - The maxima of δε over the first and the last bounce period.
   - d1 only: the leapfrog map residuals r_v = max|v∥^{n+1} − v∥^n + Δtω_b²z^{n+½}|/(ω_b z_m) and r_z = max|z^{n+3/2} − z^{n+½} − Δt v∥^{n+1}|/z_m, and the axis deviation max r/L.
   - d2 only, diagnostic: the flux drift ψ_end/ψ0 − 1.
4. **Cross runs.** max|ΔX|/h and max|Δv∥|/v⊥0 between the two trajectories.

## 11. A-priori analysis (made before the first AMPS run; `plan.json`)

### 11.1 Round-off budgets
The relative round-off of a displacement-based velocity is ε_mach·max|X|/(Δt|V|):
- (a) ≤ 4.6e-15;
- (b) ≤ 6.9e-15;
- (c) 1.2e-13. The (c) errors measured are ≥ 1e-5.

The replica reproduces (a) and (b) to ≤ 2e-14 with these normalizations, so the 1e-12 gate is about 50× above round-off.

### 11.2 (c) leading coefficient, derived analytically
At a cell corner every in-cell coordinate is s = ½. The B components are harmonic, so the trilinear B there is exact to O(h⁴).

The probe of the x-difference lies on a centre-node plane; the other directions are bilinear midpoints. Its error is:

```
δ(∂_iB_j) = h² [∂_i³B_j/24 + Σ_{l≠i} ∂_i∂_l²B_j/8] = −(h²/12) ∂_i³B_j
```

For w = B_x − iB_y = −iB0R0/ζ: δ(∂_xB_y) = +h²B0/(2R0³) and δ(∂_yB_x) = −h²B0/(2R0³). Inserting these into the drift gives

```
e0 = (1/2)(h/R0)² (v∥² − v⊥²/2)/(v∥² + v⊥²/2) = (1/6)(h/R0)²   for v∥ = v⊥.
```

The replica gives e0/(h/R0)² = 0.1673, 0.1668, 0.1667, 0.1667. This confirms the derivation and the replica.

Bounds:
- Step 0: B_k = 2·(1/6)(h_k/R0)². The values are 1.30e-3, 3.26e-4, 8.14e-5, 2.03e-5.
- Orbit: the worst in-cell coefficient over a 9³ sample of the cell is 0.500018 (replica), frozen as C_max = 0.51. The orbit bound is 2·0.51·(h/R0)².

### 11.3 d1: exact discrete oracle
On the axis the stencils are symmetric. B_x and B_y (bilinear in x·z, y·z) are reproduced exactly, and so is ∂_zB_z: the half-cell centred difference of the piecewise-linear interpolant of z² is exact. Hence:
- The push must equal the leapfrog map of the harmonic oscillator to round-off (D1-map).
- Its period is 2π/ω̃, with sin(ω̃Δt/2) = ω_bΔt/2, i.e. e_T = −(ωΔt)²/24 + O(Δt⁴). The replica gives −0.04179(ωΔt)² at ωΔt = 0.2 and −1/24 below.
- sup δε = f_HO tan²(asin(ω_bΔt/2)), with f_HO = (½mv∥0²)/ε_ref = 0.2.

Bounds: |e_T| ≤ 2(ωΔt)²/24 and δε_max ≤ 2 sup δε.

### 11.4 Finding: the declared transport is first order along curved field lines
PHASE1_DESIGN §2.5 transports the GC with

```
X^{n+3/2} = X^{n+1/2} + Δt V'(X^{n+1/2}, v∥^{n+1})
```

The direction b, and the drift fields, are taken at the start of the position step, not at its time centre X^{n+1}.

The local error is −(Δt²/2) v∥² κ per step, i.e. a cross-field velocity of magnitude ½κv∥²Δt directed away from the centre of curvature.
- This error is first order globally.
- It vanishes for straight field lines (a, b, d1).
- It is invisible to a per-step metric at the current position: the (c) gates measure the spatial error only, as the frozen row asks.

Relative to the physical curvature drift v∥²κ/Ω, the spurious drift is ½ΩΔt. In the GC regime ΩΔt ≫ 1 it therefore exceeds the physical curvature drift.

Evidence from the replica of the declared scheme, with the analytic B and ∇B (no lattice, so it is a property of the time scheme):
- **(c).** ⟨v_r⟩/|V_z| = 0.333 = Ω0Δt/3, equal to the tangent-rule prediction.
- **(d2), flux drift.** ψ_end/ψ0 − 1 = 2.20, 0.78, 0.33, 0.155, 0.075 for ω_bΔt = 0.2 … 0.0125, i.e. order → 1.05.
- **(d2), period error order.** 1.87, 1.75, 1.59, 1.42 between consecutive ω_bΔt = 0.2 … 0.0125. It degrades towards 1.
- **(d2), ε.** The max deviation in the last bounce period exceeds the first by ×1.18–1.74, growing as Δt decreases. This is secular, not bounded.
- **Lattice effect.** The h = L/8 lattice changes e_T by ≤ 1.6e-7. The Δx floor is negligible, so d2 uses the d1 levels.

Consequence for this gate: a correct implementation of the declared scheme is expected to **FAIL d2**, on the DE_bounded, DT_order and DT_bound criteria (§13). d2 is not removed or relaxed for that reason. The finding has been reported to the lead; the decision on the transport rule (e.g. the geometry at a predicted mid-step position, which leaves the deposited current V̄ unchanged) is not taken here.

## 12. Acceptance criteria (frozen before the first run)

### 12.0 Integrity (violation → ERROR)
- **I1.** The run completed: exit code 0, `meta.json` present, `driver_status` complete or marker_lost.
- **I2.** The trajectory has nsteps + 1 finite rows, and the marker count is 1 in every row.
- **I3.** The fixture equals the frozen table, to 1e-12 relative.
- **I4.** The NORM factors equal the independent re-derivation, to 1e-12.
- **I5.** The species q and m agree with CODATA 2018 to 1e-6, and q < 0.
- **I6.** The orbit stays ≥ 2 cells inside the domain. Exception: a marker lost while the expected orbit stays inside is a FAIL.
- **I7.** The field read back at x0 with the production accessors equals the analytic field: (a) and (b) to 1e-13 (B, E) and 1e-12 (∇B·h/|B|); E = 0 in (c) and (d).
- **Push return code.** Every push must return `_PARTICLE_MOTION_FINISHED_`; anything else is a FAIL.

### 12.1 (a): every quantity ≤ 1e-12 (frozen row: "(a) ≤ 1e-12")
- a1: e_perp, e_par, e_vpar, e_mu, c_V, c_vdrift, c_vnormal.
- a2, a3: the same, plus e_dvpar ("v∥ grows by (q/m)E∥Δt per step exactly").

### 12.2 (b): every quantity ≤ 1e-12
- e_perp, e_par, e_vpar, e_mu, e_gradB_dir, e_eps, and the three commit checks.

The frozen row allows 2(ρ/L)² + O(Δx²). Here the O(Δx²) term is identically zero (linear field), and the model term is zero because the oracle is the push's own GC model. The round-off criterion is therefore stricter than the row. The frozen-literal evaluation is also reported (`frozen_literal_pass`).

### 12.3 (c): over the 4 levels h/R0 = 1/16 … 1/128, Ω0Δt = 1 fixed
- **C1.** |e0,k| ≤ 2·(1/6)(h_k/R0)² at every level.
- **C2.** Observed order log2(|e0,k|/|e0,k+1|) ≥ 1.8 for each consecutive pair.
- **C3.** Orbit max_n |e_n| ≤ 2·0.51·(h_k/R0)² at every level.

The frozen-literal bound 2(ρ/R0)² + B_k is reported and is not gating. It is looser, because the model term is zero for this oracle.

### 12.4 d1: over the 4 levels ω_bΔt = 0.2 … 0.025, h = L/8 fixed
- **D1-map.** max(r_v, r_z) ≤ 1e-12.
- **D1-axis.** max r/L ≤ 1e-12.
- **DT_bound.** |e_T| ≤ 2(ωΔt)²/24.
- **DT_order.** ≥ 1.8 for each consecutive pair.
- **DE_bound.** δε_max ≤ 2 sup δε_leapfrog.
- **DE_order.** ≥ 1.8.
- **DE_bounded.** δε(last period) ≤ 1.1·δε(first period) + 1e-14.

### 12.5 d2: the same criteria as d1 except D1-map and D1-axis
- DT_bound = 2(ωΔt)²/24 + 1e-6. The 1e-6 is the Δx allowance: 5× the replica's lattice effect, rounded up.

### 12.6 Decomposition
np 4 vs np 1 (a1, a3, b2, c L1, d2 L0): max|ΔX|/h and max|Δv∥|/v⊥0 ≤ 1e-12 (gated). Direct vs `MoveParticles()`: reported, not gated.

### 12.7 Overall status of a build (`gcv04_status.json`)
- ERROR if any gated item is ERROR or missing.
- Otherwise FAIL if any gated item is FAIL.
- PASS only if every gated item passes: a1–a3, b1, b2, groups c, d1, d2, and the 5 np comparisons.

GCV-04 is PASS only if both builds are PASS. A `--quick` run is never a record.

## 13. Expected result (replica of the declared scheme, a priori)

| Item | Replica prediction |
|---|---|
| a1–a3, b1, b2 | PASS, max metric 9e-16 … 2e-14 |
| c | PASS: e0 = 6.54e-4, 1.63e-4, 4.07e-5, 1.02e-5 (orders 2.00, 2.00, 2.00); orbit max 1.88e-3 … 2.70e-5; ⟨v_r⟩/\|V_z\| = 0.333 (§11.4, not gated) |
| d1 | PASS: e_T = −1.671e-3, −4.17e-4, −1.042e-4, −2.60e-5; δε = 2.02e-3 … 3.13e-5; map residuals ~1e-16 |
| d2 | **FAIL** (DE_bounded at all levels; DT_order 1.75 and 1.59 and DE_order 1.79 and 1.63 for the last two pairs; DT_bound at L3): a property of the declared transport (§11.4) |

So GCV-04 is expected to FAIL overall unless the transport rule changes. The other items verify the implementation.

## 14. Expected failure modes and their signature

| Failure | Signature |
|---|---|
| Wrong B buffer or E level | (a) or d1 differ from round-off |
| Units (SI vs NORM q/m) | (a)/(b) drift wrong by the unit ratio; I3/I4 |
| Sign of μ∇B or of the mirror force | (b) drift direction; d1 map residual |
| Wrong transport (v̄∥ instead of v∥^{n+1}) | d1 map residual O(1) |
| Gradient stencil not the declared one | (c) e0/(h/R0)² ≠ 1/6 (C1); replica diagnostic |
| Relocation or list protocol | marker lost or duplicated (I2), np 1 vs np 4 |
| Commit contract | c_V, c_vdrift, c_vnormal |
| Polarization with static E not cancelling | (a) e_perp |
| Time-centring of the transport | d2 (§11.4) |

## 15. Required data and hashes

No external data. The provenance recorded per build is:
- the source revision and `git diff -- src`;
- SHA-256 of the executable, the inputs and these sources (`build_manifest.json`);
- the integrated Phase-1 source hashes (`scratchpad/phase1_source_hashes.txt` of the campaign).

## 16. Predecessor gates and status semantics

| Prerequisite | Role |
|---|---|
| K1 (kernel identities) | prerequisite of meaning |
| GCV-01 (deposit), GCV-03a (units) | independent |

Results are SKIPPED if the push is absent from the tree.

Status semantics:
- **PASS / FAIL** are as defined in §12.
- **ERROR** covers configure, build or run failure, and integrity failures.
- **COMPLETE** is the per-level status of a group member; it is not a verdict.
- A source or compile check is never a PASS.

## 17. Artifacts
`test_output/gc_pic/GCV-04/<UTC>/{norm,si}/` holds:
- the build logs and manifest;
- `reference_validation.json`, `plan.json`;
- `runs/<case>_L<k>_np<P>_<path>/{stdout,stderr,meta.json,traj.dat,result.json,run_manifest.json}`;
- `groups/`, `cross/`, `gcv04_status.json`.

## Running
```
test/srcGCOrbits/run_gcv04.sh --tree <dedicated AMPS checkout> --build norm --out <artifact root>
test/srcGCOrbits/run_gcv04.sh --tree <dedicated AMPS checkout> --build si   --out <artifact root>
/usr/bin/python3 -I test/srcGCOrbits/gcv04_oracle.py summary --root <artifact root> --out <artifact root>/summary.json
```

## Addendum A1 (2026-11-28): R1 transport — a fixture change for (c); no threshold changed

This addendum was written before the R1 campaign. Sections 1–17 above are unchanged. They describe the first-draft transport and its campaign `test_output/gc_pic/GCV-04/20261128T042021Z/`, which remains the record for that rule (d2 FAIL, §11.4).

**Trigger.** The lead adopted rule R1 for PHASE1_DESIGN.md §2.5 ("Transport, corrected 2026-11-28"):

```
X*        = X^{n+1/2} + (Δt/2) V'(X^{n+1/2})
X^{n+3/2} = X^{n+1/2} + Δt V_t(X*)
V_t(Y)    = V̄(Y) + (v∥^{n+1} − v̄∥(Y)) h(Y)          (kernel at Y with v_par_n := v∥^{n+1})
```

The v∥ update and the deposited V̄ are unchanged.

**What changes:**
1. **Replica.** `gcv04_oracle.py` implements R1 (`TRANSPORT_RULE = "R1"`, `replica_step`, `transport_velocity`, with the documented fallback when X* lies outside the domain). The replica is used only for the a-priori numbers and the non-gated diagnostic.
2. **(c) fixture.** This change is forced by the scheme correction.
   - The start X^{1/2} is solved so that the transport point X* coincides with the frozen lattice corner P at every level. P is the table start, a cell corner at every level, as in §11.2.
   - The solve is the fixed point X ← P − (Δt/2)V'(X), using the replica's V', with μ = m v⊥0²/(2|B(X)|) evaluated at X (the driver's definition). Tolerance 1e-15 h, at most 50 iterations.
   - It is computed by `gcv04_oracle.py startpoint` and passed to the driver as `-x0 X Y Z` (code units, `%.17e`). It is recorded in `startpoints/c_L<k>.json` and in `meta.json` (`x0_cli`), and I3 repeats the solve with the reported q, m.
   - Replica, both unit systems: 5 iterations at every level, residual |X + (Δt/2)V'(X) − P| = 0 to double precision.
3. **(c) evaluation point of the metric.** The intent of §10.2 is unchanged: the spatial error of the drift where the transport velocity is evaluated.
   - Under R1 that point is X*_n = X^n + (Δt/2)V'(X^n), with v∥^{n+1}, since R1 builds B* from v∥^{n+1}. X*_n is reconstructed with the replica's V', which equals the production V' to round-off; the non-gated replica diagnostic bounds the difference.
   - At step 0, X*_0 = P. The reported `eval_point0_minus_P_over_h` is 0 in the replica.
4. **Extra item, not gated.** (c) is also run with the original (table) start: runs `corig_L<k>`, `groups/c_original_start.json`, listed under `diagnostics` in `gcv04_status.json`.

**What does not change:**
- Every threshold and constant of §12: TOL_EXACT 1e-12, ORDER_MIN 1.8, BOUND_FACTOR 2, C_MAX 0.51, DT_COEFF 1/24, D2_FLOOR 1e-6, EPS_GROWTH 1.1 / 1e-14, UNIT/CODATA tolerances, 2-cell margin.
- Cases a, b, d1, d2 and their fixtures.
- The np comparisons and the dispatch diagnostic. For (c) these use the adapted start.

**Consistency notes:**
- The corrected §2.5 still commits V'(X^{n+1/2}) as V. In (a) (uniform fields) and (b) (|B| constant along the motion), V_t(X*) equals V' to round-off, so the frozen commit checks of §12.1/12.2 still compare like with like.
- On the axis (d1), R1 gives the same leapfrog map, so D1-map still holds exactly.
- The (c) field `vr_tangent_rule_over_vz` (§10.2) is the first-draft prediction and is not gated.

**A-priori replica prediction under R1** (scratch self-test: replica runs through the unchanged evaluator):

| Item | Prediction |
|---|---|
| a1–a3, b1, b2 | PASS (≤ 1.7e-14) |
| c, adapted | PASS: e0 = 6.536e-4, 1.629e-4, 4.070e-5, 1.017e-5; e0/(h/R0)² = 0.1673 … 0.1667; orders 2.004, 2.001, 2.000; orbit max 1.87e-3 … 2.63e-5; ⟨v_r⟩/\|V_z\| = −1.2e-3 … −4.2e-6 (the first-draft value was 0.333) |
| d1 | PASS, unchanged |
| d2 | PASS: e_T orders 2.003, 1.999, 1.993; ε last/first 1.000; ψ drift ≤ 5.1e-4 |
| c, original start (not gated) | FAIL C1 L2/L3, C2 L0–L2. X*_0 lies 0.08–0.64 cells from P and moves within the cell from level to level |

**Overall rule.** §12.7 is unchanged; `group_c` uses the adapted start.

## Addendum A2 (2026-11-29): case s — GC markers and an absorbing internal sphere (finding F26, Phase 1c)

Sections 1–17 and addendum A1 are unchanged. Case s adds new runs, a new evaluator (`sphere-*` subcommands of
`gcv04_oracle.py`) and a separate status file (`gcv04_sphere_status.json`). It changes nothing in the existing cases: their mesh,
fields, marker, `traj.dat`, `meta.json`, their evaluation and `gcv04_status.json` (§12.7) are unchanged, and case s is **not**
part of the §12.7 overall GCV-04 status. The acceptance constants below were fixed in `gcv04_oracle.py` before the first AMPS
run of case s (a development run on a scratch tree with the Phase-1c fix followed; no constant was changed after it).

### A2.1 ID / name and purpose

| Item | Value |
|---|---|
| ID / name | GCV-04 case s (provisional label inside the provisional GCV-04; not a srcMoon U/I roadmap ID), "GC marker absorption by an internal sphere" |
| Trigger | finding F26 (Phase 1c, external review 2026-11-29; `src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` §18; header of `src/pic/pic_sphere_contact.h`) |
| Capability status | EXPERIMENTAL (as GCV-04) |

The movers used to decide a body interaction from the end point of a step only (`|x_final − c| < R`). A step whose straight
segment crosses the sphere with both end points outside (a chord) was missed, and an end point inside handed the callback the
radial projection of the end point instead of the point where the step reached the surface. Phase 1c replaced this with the
first entry point of the segment, and for the implicit GC push it also tests the transport predictor half step
X^{n+1/2} → X* first. Case s verifies the **production wiring** of that fix for the implicit GC electron push, marker by marker,
against a closed-form oracle:

- (a) `sa`: a step that is a chord through the sphere, both end points (and X*) outside → absorbed at that step; the callback gets the analytic entry point.
- (b) `sb`: a step that ends inside → absorbed; the callback gets the entry point, not the radial projection of the end point.
- (c) `sc`: a step that passes 1e-10 h outside the sphere (inside both the predictor and the full segment) → not absorbed.
- (d) `sd`: X* is inside the sphere and both step end points are outside (uniform fields) → absorbed at the predictor contact.
- (d′) `sdp`: the predictor path enters the sphere and X* is inside, but the R1 step X^{1/2} + Δt V_t(X*) misses the sphere → absorbed at the predictor contact (linear E).
- (e) `se1`: outward motion from 1e-10 h above the surface → not absorbed; `se2`: outward motion from the surface itself (|X − c| = R to round-off, either side; 60° from the normal) → not absorbed (the start-on-surface rule of the header).

Why (d′) exists. In uniform fields V_t(X*) = V'(X^{n+1/2}): the predictor path is the first half of the step on the same line, so
its first entry point coincides with the step's first entry point. Case `sd` therefore checks that a marker with X* inside the
body is absorbed at the right point, but cannot tell the predictor test from the first-entry test of the step. With the R1
transport a discriminating case needs V_t(X*) to turn away from V': a linear E does that exactly in the trilinear
representation. In `sdp` the step alone never touches the sphere (it misses by 0.136 h), so only the predictor test can absorb
the marker. In addition the callback velocity identifies the stage: the predictor stage passes V'(X^{1/2}), the step V_t(X*),
and in `sdp` they differ by 37 % (S4).

### A2.2 Production capability and the branch exercised

`PIC::GYROKINETIC::Mover_ECSIM_Implicit` (`src/pic/gyro/gyro_mover.cpp`) calls `GCImplicitBodyContact()` twice: first for the
predictor path X^{n+1/2} → X* (stage "transport predictor"), then for the step X^{n+1/2} → X^{n+3/2} (stage "step"). The GCV-04
build has `_TARGET_ = _TARGET_NONE_`, `_CUDA_MODE_ = _OFF_` and `_INTERNAL_BOUNDARY_MODE_ = ON` (default of `meshAMRdef.h`).
Case s therefore exercises **the no-target branch**:

```
GCImplicitBodyContact (#elif _CUDA_MODE_ == _OFF_)
  -> PIC::Mover::GetRegisteredInternalSphere()   (first registered sphere: OriginPosition, Radius)
  -> PIC::Mover::SphereContactPoint -> PIC::SphereContact::FirstContact
  -> Sphere->ParticleSphereInteraction(spec, ptr, xContact, v, dt, newNode, Sphere)
  -> PIC::ParticleBuffer::DeleteParticle   (the push returns _PARTICLE_LEFT_THE_DOMAIN_)
```

The branch requires the absorbing callback to return `_PARTICLE_DELETED_ON_THE_FACE_`. **Not exercised:** the `_TARGET_` branch of `GCImplicitBodyContact` (the
target sphere at the origin with `_RADIUS_(_TARGET_)`), the device branch, and the other movers changed by Phase 1c (Boris,
Markidis2010, Lapenta2017, relativistic Boris, the guiding-centre movers). The stand-alone kernel `FirstContact` is qualified
separately by CORE-PIC-SPHERE-CONTACT-001. The driver records the macros in `sphere.json` (`capability`). A build without this
branch makes every case-s run SKIPPED.

### A2.3 Production entry points

| Step | Production code | Driver role |
|---|---|---|
| sphere | `cInternalSphericalData::SetGeneralSurfaceMeshParameters`, `PIC::BC::InternalBoundary::Sphere::Init`, `RegisterInternalSphere`, `SetSphereGeometricalParameters` | calls before `mesh->init()` (case s only) |
| interaction | `cInternalSphericalData::ParticleSphereInteraction` | installs `AbsorbingSphereInteraction`: returns `_PARTICLE_DELETED_ON_THE_FACE_` and records its arguments (thin adapter = the application's boundary condition, as `srcConstFieldBC`'s `ParticleSphereInteraction_Absorb`) |
| mesh, fields, marker, push, list update, exchange, dispatch | as §3 | as §3; E is written at each corner's own position (`AnalyticE`, identical to `fx.E` except in `sdp`) |
| field read-back | `ECSIM::GetMagneticField`, `GetMagneticFieldGradient`, `GetElectricField` at X^{1/2} and at the sphere centre | calls |

The driver contains no GC equation and no contact geometry. The start points are frozen literals of the case table, computed by
the oracle from the geometric design (A2.5).

### A2.4 Configuration

The application and the inputs are unchanged: `input/test/gc-orbits-{norm,si}.input` and the build of §4. No new macro is
needed (internal boundaries are on by default). The case table is `CaseTable` + `SphereCaseTable` in `main.cpp`, which equals
`SPHERE_CASES` + `SPHERE_COMMON` + `SPHERE_C_H/R_H/SHEAR_DIR` in `gcv04_oracle.py` (I3). MPI: np 1 for every case, np 4 for `sa`
and `sb` (gated), and `sb` through `PIC::Mover::MoveParticles()` (not gated). Run with `run_gcv04.sh ... --matrix all|sphere`
(default `all` = §9 matrix + case s).

### A2.5 Inputs (fixture)

The physical scenario is that of §5.1 (electron, B_ref = 10 nT, v⊥0 = 1000 km/s; NORM via picunits). The fields are:
- uniform B = B0 b, b = (1,2,2)/3;
- E = E0 e1, e1 = (2,1,−2)/3 (E·b = 0), v_E = E0/B0 = 0.12 v⊥0.

Further fixture values: v∥0 = 0.16 v⊥0, so |V| = 0.2 v⊥0; Ω0Δt = 10; h = ρ0. Hence one step moves the marker by ℓ = 2 h along
u = (10,2,11)/15. The domain is (−8,−8,−8) h + 16 h (as cases a). There is one sphere: centre (0.37, −0.21, 0.13) h, radius R = h;
it straddles all 8 blocks. The sphere has no refinement function, so the mesh stays the 8 uniform blocks (checked, §4).
μ = m v⊥0²/(2B0). Both E time levels and both B buffers hold the field, as in §5.3, so E^{n+θ} = E^{n+1} = E^n and v_pol = 0.

`sdp` only: E(x) = E0 e1 + B0 κ (g·(x − X^{1/2})) e1, with κ = 0.1 Ω0 and g = u. This field is linear, so the trilinear corner
interpolation reproduces it to round-off (I7 at X^{1/2} and at the centre).

Design (units of h). The perpendicular unit vectors are n1 = unit(0.8 ê − 0.6 b), with ê = e1×b, and n2 = u × n1. The impact
vector w = cos φ n1 + sin φ n2.

| Case | Design | Steps | Expected (declared rule) |
|---|---|---|---|
| sa | step 3 enters at s = 0.55, leaves at 0.95 (half chord 0.4), φ = 30° | 5 | absorbed, push 3, stage step |
| sb | step 3 enters at s = 0.65, impact 0.6 R (half chord 0.8), φ = 110°; end 0.37 R deep | 5 | absorbed, push 3, stage step |
| sc | closest approach R + 1e-10 h at s = 0.25 of step 3, φ = 200° | 5 | none |
| sd | step 3: entry 0.30, exit 0.80 (half chord 0.5), φ = 290°; X* 0.128 R deep, ends 0.40 h and 0.25 h outside | 5 | absorbed, push 3, stage predictor |
| sdp | predictor line: impact 0.85 R along +n1 at s = 0.55; X* 0.144 h deep; V_t turns 17.1° towards n1; step misses by 0.136 h | 1 | absorbed, push 1, stage predictor |
| se1 | X^{1/2} = c + (R + 1e-10 h) u, radially outward | 3 | none |
| se2 | X^{1/2} = c + R(½u + (√3/2) n2), 60° from the normal | 3 | none |

The starts are frozen literals (17 digits) in both programs. `sphere-validate` VS2 checks them against the design.

### A2.6 Independent reference (oracle)

1. **GC line.** In uniform B with static E ⊥ b, the first-order GC model (§6.2(a), with v_pol = 0) gives a constant
   V = v∥0 b + E×b/B0. The closed form is X^{k+1/2} = X^{1/2} + kΔt V, and X*_k = X^{1/2} + (k−½)Δt V. For R1, V_t(X*) = V'.
   For `sdp` the closed-form R1 points are X* = X + (Δt/2)V(X) and X^{3/2} = X + Δt V(X*), with V(x) = v∥0 b + E(x)×b/B0.
   The oracle builds the line from the **reported** fixture numbers (x0, E, b, B0, Δt, v∥0, c, R; equal to the table to 1e-12
   by I3). The comparison therefore measures the push and the contact, not the fixture derivation.
2. **Entry point.** For a segment A→B: s_c = −(A−c)·(B−A)/|B−A|², d⊥ = |A − c + s_c(B−A)|, and
   s_in = s_c − √(R² − d⊥²)/|B−A|. This is the closest-approach form; it is not the production's c0/(−b + √disc) form.
3. **Declared rule.** It is written from the proposal §18 and the header text, not from the code:
   - per push, the predictor path is tested first, then the step;
   - a segment that starts outside (or on) the sphere contacts it at its first entry point s_in ∈ [0,1];
   - a segment that starts inside contacts it only if it ends inside.
   The expected event is the first contact over the pushes.
4. **Validation (`sphere-validate`, recorded with every campaign).**
   - VS0: line geometry, ℓ = 2 and u = (10,2,11)/15, to 1e-14.
   - VS1: entry point vs bisection of |x(s) − c|² = R², to ≤ 1e-13 h. Measured ≤ 4e-16.
   - VS2: frozen starts vs design, to ≤ 1e-15 h. Measured 0.
   - VS3: the design classification reproduces the frozen expectations, and every decision is decidable.
   - VS4: discrimination against the pre-1c rule (end point only, radial projection):
     - `sa`, `sd`, `sdp`: every end point up to the event is outside by ≥ 0.044 h, ≥ 0.249 h and ≥ 1.23 h respectively.
     - `sb`: the radial projection of the end point is 0.744 h from the entry point.
   - VS5: the entry points lie on the sphere, to ≤ 1e-14 h.
   - VS6 (`sdp`): the full step is classified None with r_min = 0.136 h, X* is 0.144 h deep, and the turn is 17.1°.

### A2.7 Units, frame, time

Code units of the build (NORM or SI, as §7). Every length of a check is reported in units of h, and velocities relative to
|V_stage|. The frame is the Cartesian mesh frame and the fields are static. The callback records the push index k: push k moves
X^{k−1/2} → X^{k+1/2}, which is row k of `traj.dat`. The row of the absorbing push has marker count 0, and the driver stops after it.

### A2.8 Deterministic and stochastic controls

There is one marker per run and no random numbers (`rnd_seed(100)` recorded). np 4 is evaluated against the oracle like np 1
(gated). Bitwise identity of the callback records np 1 vs np 4 is reported (not gated).

### A2.9 Procedure

`run_gcv04.sh --tree T --build norm|si --out O [--matrix all|sphere]` runs, after the build of §9:
1. `sphere-validate` and `sphere-plan` (decisions, margins, bounds for both unit systems).
2. np 1 direct: `sa sb sc sd sdp se1 se2`. np 4 direct: `sa sb`. np 1 `moveparticles`: `sb` (diagnostic).
3. `sphere-evaluate` per run, then `sphere-status` → `gcv04_sphere_status.json`.

### A2.10 Metrics (per run)

| Metric | Definition |
|---|---|
| S1 outcome | first row with marker count 0 = expected push k (or no such row) |
| S2 callback count | 1 (absorbed) or 0 |
| S3 contact point | \|x_cb − x_entry\|/h, x_entry of the expected stage's segment |
| S4 callback velocity | \|v_cb − V_stage\|/\|V_stage\|; V_stage = V'(X^{k−1/2}) (predictor) or V_t(X*_k) (step) |
| S5 callback wiring | push index = k, species = electron, sphere pointer = the registered sphere, block found and containing x_cb |
| S6 trajectory | max over the rows before the event of \|X^{j+1/2} − X_closed(j)\|/h |
| S7 return codes | `_PARTICLE_MOTION_FINISHED_` before the event, `_PARTICLE_LEFT_THE_DOMAIN_` at it (direct path); −100 for `moveparticles` |
| S8 marker removed / kept | count 0 at row k and no later row / count 1 in every row |

Diagnostics (not gated):
- the distance of x_cb from the radial projection of the stage end point (the pre-1c signature);
- \|\|x_cb − c\| − R\|/h;
- dt_cb/Δt − 1;
- \|v_cb − V'\| and \|v_cb − V_t\| (which stage fired);
- the smallest distance of the measured steps to the surface (negative: the marker crossed the body without absorption);
- the a-priori pre-1c event.

### A2.11 A-priori analysis (support rule: every bound ≤ threshold/10, every decision margin ≥ 10 × its bound; else ERROR "not decidable")

The position error bound is built in units of h, with ε = 2⁻⁵² and C_V = 1000:
- Per step: B_step = (C_V ℓ + 2√3(X_m + ℓ)) ε. C_V ε is the relative round-off allowed for one production transport
  velocity. It also covers the trilinear-interpolation round-off of the linear E. The measured GCV-04 (a) errors are ≤ 77 ε, so
  C_V is conservative.
- Accumulated: B_line(j) = j B_step + 2√3(X_m + jℓ) ε.

Decision margins, by classification (lengths, compared with 10 B_line(j)):
- Entry: min(R − d⊥, (1 − s_in) L cos ψ, r_start).
- None: max(r_min if the start is outside, min(p·d/(L + 2|p|), r_end) if outward). The second form is the outward rule, which
  also decides a start on the surface.

Bounds of the gated measurements:
- Contact point: B_cp = 2 B_line(k)/cos ψ + ε(16(|p|² + R²)/(R cos ψ) + 8(R + |c|∞)).
- Trajectory: B_traj = B_line(k−1).
- Callback velocity: B_v = (C_V + 8) ε.

| Run | Min margin/bound | B_cp [h] | B_traj [h] | Domain margin [cells] |
|---|---|---|---|---|
| sa | 3.3e10 | 6.8e-12 | 9.0e-13 | 3.69 |
| sb | 1.9e11 | 3.4e-12 | 9.1e-13 | 3.31 |
| sc | 73.8 (the 1e-10 h miss) | – | 2.3e-12 | 3.48 |
| sd | 9.9e10 | 5.4e-12 | 9.0e-13 | 3.77 |
| sdp | 2.5e11 | 2.3e-12 | 1.5e-15 | 6.08 |
| se1 | 7.3e11 | – | 1.4e-12 | 2.74 |
| se2 | 3.7e11 | – | 1.4e-12 | 2.72 |

These numbers are identical in NORM and SI (`sphere_plan.json`). Every B_cp ≤ 1e-11 = TOL_CONTACT/10, B_traj ≤ TOL_TRAJ/10 and
B_v = 2.2e-13 ≤ TOL_CB_V/10.

### A2.12 Acceptance criteria

**A2.12.0 Integrity (violation → ERROR).**
- I1: the run completed: exit 0, `meta.json` and `sphere.json` present, driver status complete / absorbed / marker_lost.
- I2: finite rows, counts ∈ {0,1}, and the row count consistent with the status.
- I3: the fixture equals the frozen table to 1e-12: q, m, B0, h, Δt, μ, v∥0, v⊥0, lo, hi, x0, E, b, centre, R, e1, g, Eshear; nsteps, θ, dtTotal.
- I4, I5: as §12.0.
- I6: domain margin ≥ 2 cells for the whole expected line.
- I7: the B and E read-back at X^{1/2} and at the sphere centre ≤ 1e-13 relative; the ∇B read-back ≤ 1e-12 B/h.
- Exactly one internal boundary registered.
- Decidability (A2.11).
- The oracle event equals the frozen expectation.

**A2.12.1 Gated checks.** Thresholds: TOL_CONTACT = 1e-10 h, TOL_CB_V = 1e-10, TOL_TRAJ = 1e-10 h.
- Absorbed cases (`sa`, `sb`, `sd`, `sdp`): S1, S2, S3 ≤ TOL_CONTACT, S4 ≤ TOL_CB_V, S5, S6 ≤ TOL_TRAJ, S7, S8.
- Kept cases (`sc`, `se1`, `se2`): S1, S2, S6, S7, S8.

A run is PASS if every gated check passes, otherwise FAIL. `first_failing` names the first failed check in the order S1…S8.

**A2.12.2 Not gated.** The `sb` `moveparticles` run (evaluated, status reported) and the np 1 vs np 4 callback bitwise identity.

**A2.12.3 Status of a build (`gcv04_sphere_status.json`).** The gated items are `sa sb sc sd sdp se1 se2` (np 1) and `sa_np4`,
`sb_np4`. The status is:
- ERROR if any item is ERROR or missing;
- otherwise FAIL if any item is FAIL;
- PASS if all items pass;
- SKIPPED if items are SKIPPED and none failed.

Case s is PASS only if both builds are PASS. It is separate from §12.7.

### A2.13 Expected result

| Production | sa | sb | sc | sd | sdp | se1 | se2 |
|---|---|---|---|---|---|---|---|
| Phase 1c (first entry + predictor test) | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
| pre-1c (end point only) | FAIL S1 (chord missed) | FAIL S3 (radial projection, 0.744 h) | PASS | FAIL S1 | FAIL S1 | PASS | PASS |

The np 4 items follow their np 1 runs.

### A2.14 Expected failure modes and their signature

| Failure | Signature |
|---|---|
| end-point-only contact (pre-1c) | sa, sd, sdp S1 (not absorbed, the measured steps cross the body: min distance < 0); sb S3 = distance to the radial projection |
| predictor test missing (step first-entry only) | sdp S1 (sd still passes: same line) |
| predictor test with the wrong velocity/stage | sdp S4 (v_cb = V_t instead of V') |
| infinite-line instead of segment test | sa/sb/sd absorbed before push 3 (S1), sc absorbed |
| a start on the surface treated as inside/entering | se1/se2 absorbed (S1, S2) |
| contact point not projected / wrong root | S3 |
| wrong sphere or block passed to the callback | S5 |
| list/MPI handling of a deleted marker | S8, np 4 items, ERROR on count > 1 |
| push changed by the sphere registration | S6 |

### A2.15 Required data and hashes

No external data. As §15: the source revision, `src_diff.patch`, the SHA-256 of the executable, the inputs and these sources
(`build_manifest.json`, `run_manifest.json` with `sphere.json`); for a campaign, the hashes of the tree patches.

### A2.16 Predecessor gates and status semantics

The predecessors are CORE-PIC-SPHERE-CONTACT-001 (kernel, prerequisite of meaning) and GCV-04 (a) (uniform-field push to
round-off; S6 repeats the check on the case-s line). The semantics are those of §16, with SKIPPED when the production branch is
not in the build (`capability.available = false`). A source or compile check is never a PASS.

### A2.17 Artifacts

`<out>/<build>/` holds:
- `sphere_reference_validation.json`, `sphere_plan.json`;
- `runs/s*_L0_np<P>_<path>/{stdout.txt,stderr.txt,meta.json,traj.dat,sphere.json,result.json,run_manifest.json}`;
- `gcv04_sphere_status.json`.

## Addendum A3. Phase 2 quadratic magnetic pair

Run the existing orbit and sphere matrix with the `S2_CENTRE` production
pair as a separate campaign. In the isolated build input set
`define _PIC_GC_BM_PAIR_MODE_ _PIC_GC_BM_PAIR_MODE__S2_CENTRE_` and give
`run_gcv04.sh` the option `--magnetic-pair s2`. The executable reports the
compiled pair in its metadata. The oracle checks that it matches the
campaign option. Archived metadata without that field belongs to Phase 1.

The S₂ replica uses the cardinal quadratic spline evaluated at the
cell-centre samples of the fixture. It uses the analytic derivative of the
same spline and reflects exterior sample indices at physical walls, as
specified in D25. The continuous field, analytic orbit references, case
parameters and acceptance rules stay the same. Solve the adapted case-(c)
start with the new replica so the actual R1 predictor again samples the
declared lattice corner. Preserve the generated start, pre-run plan and
all run manifests with the campaign.

## Addendum A4. Surface accounting smoke

The prescribed sphere cases also read the step and cumulative surface loss
ledgers. A separate smoke result in each sphere `result.json` compares the
reported stage and count exactly. It compares charge, energy and the
momentum vector with a relative limit of `1e-11`. These cases have unit
marker weight, constant magnetic direction and no parallel electric
acceleration. The independent oracle uses the analytic electric field at
its own entry point, including the spatially varying electric field in
`sdp`. A miss requires zero in every ledger column. This check uses the
production mover and is a precursor to the coupled, tagged GCV-23 campaign.

## GCV-10 prescribed mirror development controls

The same driver accepts `-case m-lin` and `-case m-bot` with five levels.
These use the `S2_CENTRE` build, a single MPI rank and the direct mover path.
Both start on the mirror axis with E = 0 and `L = 100 ρ₀`. The linear case
uses `h = L/16`, `v∥⁰ = v⊥₀/4` and a fixed horizon `64/Ω₀`, starting with
four steps. The bottle uses the `d1` magnetic geometry and start with
`h = L/8`. It advances for 9.25 periods, starting with 291 steps. Each
successive level doubles the step count at the same physical time.

Before running, save `gcv10_mirror.py --out plan.json`. The plan checks
distance from the walls, the transport order and the linear-case round-off
budget. Run the mover at each level in `<case>_L<level>` directories, then
score with `gcv10_mirror.py --runs <parent> --out result.json`. The scorer
uses the exact rational representation of the binary64 marker states to
evaluate the G and transport channels. It checks the linear signed-energy
defect and the bottle's leapfrog invariant against their closed forms.
The coupled field-energy and slab tests have separate verification contracts.

## GCV-17 design replay

`gcv17_replay.py` evaluates the uniform rotating-field equations for the
G-2b review. It compares OFF, backward-chord and tangent-projected lag
over the card's four time levels, and compares three electric half-buffer
prescriptions while holding B fixed. The reference is classical RK4
with $\Delta t/1000$ in rotating coordinates, checked against a scaled
matrix exponential. An additional planar control has independent
closed forms for the parallel velocity and paired axial displacement.
Work is in units of $wmv_{\perp0}^2$ and position is in units of
$v_{\perp0}/\omega$. [Equations and fixture limits](../../src/pic/gyro/PHASE2_DERIVATIONS.md#gcv-17-inductive-fixture-stability)

```bash
output=$(mktemp -d test_output/gc_pic/gcv17-design-replay.XXXXXX)
python3 -B test/srcGCOrbits/gcv17_replay.py --out "$output/default.json"
python3 -B test/srcGCOrbits/gcv17_replay.py --sigma=-64 --out "$output/sigma64.json"
```

The defaults $\Omega_e/\omega=-48$, $\mathbf x(0)=0$ and the e2 electric
direction are explicit diagnostic choices. The saved result includes the
time staggering and parameters. In the original e1 forcing the growing
continuum mode invalidates the proposed trajectory comparison. In the
planar control the tangent and OFF branches differ only axially, with
relative continuum error $1-\operatorname{sinc}(\omega\Delta t)$ in their
paired displacement. This is the prescribed-field replay of the original
fixture and its paired control.

[Saved default replay](../../test_output/gc_pic/gcv17-design-replay.AeqFQW/default.json) and
[comparison summary](../../test_output/gc_pic/gcv17-design-replay.AeqFQW/summary.txt).

## GCV-17 quarter-turn trajectory

The approved quarter-turn planar case has $\sigma=-672$,
$u_0=1/512$ and $T=\pi/2$ in the replay's dimensionless units. The electric
field is axial and affine in the horizontal position. The exact start
cancels the leading endpoint error predicted by the R1 expansion.
The planner compares the full three-dimensional trajectory with the
exact continuous solution at the same staggered times. It separately
evaluates the R1 map in rotating coordinates at 52 and 76 decimal digits
and with vectors in the laboratory frame. [Fixture and support derivation](../../src/pic/gyro/PHASE2_DERIVATIONS.md#absolute-planar-trajectory-candidate-for-review)

```bash
output=$(mktemp -d test_output/gc_pic/gcv17-absolute-planner.XXXXXX)
python3 -B test/srcGCOrbits/gcv17_absolute.py --out "$output/result.json"
```

At 128–1024 steps the absolute errors are below the existing
$2\omega\Delta t$ limit with a margin exceeding 29 even after the proposed
linked input allowances. The lower supported convergence order is 1.086
against the 0.9 criterion. OFF, reversed direction, unprojected chord
and missing predictor controls all lie outside the tangent acceptance
bounds. [Saved planner result and metrics](../../test_output/gc_pic/gcv17-absolute-planner.XMnF2K/result-with-predictor-control.json)

For the linked case, configure `input/test/gc-orbits-norm.input` and
`input/test/gc-orbits-si.input` with `_PIC_GC_BM_PAIR_MODE__S2_CENTRE_`.
Build separate executables with `_PIC_GC_DBDT_MODE__LAGGED_` and
`_PIC_GC_DBDT_MODE__OFF_`. Run `mpiexec -np 1 /path/to/amps -case e17
-level K` in an empty directory for each unit, build mode and level 0–3.
Place these directories under one run root and name them `norm-lagged-L0`,
`si-off-L0` and so on. From the repository root, score each combination.

```bash
python3 -B test/srcGCOrbits/gcv17_linked.py RUN_ROOT --unit norm \
  --mode lagged --out RUN_ROOT/norm-lagged-result.json
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -Isrc/pic/gyro \
  test/srcGCOrbits/gcv17_kernel.cpp -o RUN_ROOT/gcv17-kernel
RUN_ROOT/gcv17-kernel
```

The trace records both magnetic buffers, the fields of each R1 stage,
the stored tangent rate, the centre moving moment and magnetization
field work. The scorer reconstructs each from the declared fields,
observed particle positions and the independent equations. It checks
the current from the previous push after subtracting the polarization
velocity at the actual transport point, as required by D34. The
nonuniform kernel control also tests a tangent rate with a nonzero
dot product along $B^*$, and checks the local work with both polarization
modes.

Use `-gcv17-omit-history` and `-gcv17-omit-commit` in separate LAGGED runs
to exercise the typed initialization errors. `-gcv17-restart` uses the
native particle checkpoint in the middle of the run, checks the committed
velocity bitwise after reloading, and verifies that both retained analytic
field buffers match their labelled time levels. It then calls
`Dbdt::RestorePrescribedMagneticHistory`. The ordinary field update and
startup declaration cannot rearm a particle-only restart. The
`-gcv17-omit-restart-history` control reaches the production deposit guard.
`-gcv17-unproven-restart-history` attempts a normal declaration after the
field-history invalidation used by initialization. Both must stop with
`ParticleOnlyRestartMissingPrescribedHistory`.

The direction projection is zero for an exact reversal because the chord
is parallel to the new direction. `-gcv17-reverse-history` requires
`ReversedMagneticDirectionHistory` from the production deposit before a
push. `-gcv17-zero-history` requires `ZeroMagneticField` at the same entry
point. `-gcv17-wrong-history-dt` requires
`MismatchedMagneticHistoryTimeStep`. `-gcv17-swap-history` exercises the
fixture's independent analytic time labels. The observed directions and
interval alone cannot distinguish a swapped pair or reveal an unresolved
turn that returns to its initial direction. A prescribed source must
validate provenance and time resolution before declaring the buffers.
The local kernel test checks constant direction, an oblique reversal with
unequal field strengths, a regular 0.25-rad turn and a numerically
resolvable near-antiparallel pair. The machine-roundoff reversal guard
does not set a physical timestep or turn limit.

The B-7 and B-8 campaign passed all 26 NORM and SI launches. Both
prescribed restarts reproduced the uninterrupted trajectory and operator
trace byte for byte. All eight normal trajectory and trace pairs also
matched the prior linked archive byte for byte.
[History guard controls and linked scores](../../test_output/gc_pic/GCV-17/history-guards.9X3vk2/current/history-controls.json)

NORM and SI LAGGED linked runs pass all four levels. The minimum observed
absolute endpoint order is 1.878, $e_v\le2.33\times10^{-14}$, and the centre
versus corner work mismatch is at most $6.95\times10^{-17}$ in the
normalized trace. The prescribed moving-work residual is second order per
step and first order when summed in absolute value at fixed duration.
The native restart preserves the complete trajectory and operator trace
byte for byte. All four DBDT-OFF controls per unit show the expected
missing drift, and all 16 archived GCV-04 trajectories in each unit system
match byte for byte with the same starting states. The self-consistent
work gate uses the separate GCV-10 W-db test.
[Linked build inputs, traces and results](../../test_output/gc_pic/GCV-17/linked.5C8JHo)

### Nonuniform complementary preflight

The candidate planner `gcv17_complement.py` uses the dimensionless units
of the quarter-turn case. Its vector potential is
$A_y=gx$ and $A_z=y\cos s-x\sin s+\eta(x^2+y^2)/2$ with $s=\omega t$,
$\eta=0.1$, $g=7\times10^{-6}$ and zero scalar potential. Thus
$B/B_0=(\cos s+\eta y,\sin s-\eta x,g)$ and
$E/(B_0v_{\perp0})=(x\cos s+y\sin s)\hat z$. These satisfy Faraday's law
and $\nabla\cdot B=0$. Interior S₂ B and CIC E can represent both affine
fields. The candidate uses the same $\Omega_e/\omega=-672$,
$v_{\perp0}=10^6$ m/s, unit angular frequency, $0.02$ domain half-width,
quarter-turn duration and $N=128,256,512,1024$ ladder as the planar run.
The integer-time initial state is $(X,u)=(u_0\pi/4,-2u_0,0,u_0)$.

```bash
python3 -B test/srcGCOrbits/gcv17_complement.py --out RUN_ROOT/complement.json
```

For an analytic source at a fixed point, the turn over a step is at most
$h\sup\|\dot b\|$. Here $\sup\|\dot b\|\le1/(1-\sqrt2\eta\,0.02)$,
giving less than $0.01231$ rad at the coarsest level. The tangent-lag error
relative to the endpoint derivative is bounded by
$h\sup\|\ddot b\|/2$ by applying $P_b$ to the average derivative on the
interval. These bounds use the declared analytic variation between samples.

O1 integrates the continuous equations with and without the directional
term and compares the staggered R1 trajectory with the ON reference.
An independent long-double RK4 replay resolves the finest GC step by
1024 substeps, then halves the reference step. The two references differ
by at most $1.91\times10^{-13}$ of the direction signal
$4.56439\times10^{-6}$. The nominal R1 replay
has $e_{\rm db}/h=0.770,0.798,0.810,0.816$ and endpoint orders
$0.949,0.977,0.989$. OFF gives $e_{\rm db}\simeq1$. The parallel error
decreases from $3.79\times10^{-8}$ to $4.74\times10^{-9}$ with order one.
A separate exact-rate replay keeps the same R1 scheme and replaces the
stored chord with the analytic derivative at the old point. The signed
difference divided by $h$ approaches a nonzero value in the horizontal
components. The wrong-point replay changes the stored direction rate by
$1.53\times10^{-6}$ to $1.91\times10^{-7}$ at the predictor. The linked
test needs a stage-specific arithmetic budget for this comparison because
the endpoint metric alone does not discriminate the wrong point.

O2 uses a time-centred Boris update of the full orbit and averages the
phase-corrected endpoint position $x+(v\times b)/(\sigma|B/B_0|)$ over
equally spaced initial gyrophases. The initial map includes the O1 drift
and uses the same magnetic moment for the gyromotion. The finest O2 run
uses 16 phases and the largest encountered $|\Omega_e|\Delta t_{\rm FO}$
decreases from $0.04985$ to $0.01246$ over two halvings. The position
changes by $2.63\times10^{-10}$ and $6.77\times10^{-11}$ under successive
time refinements at fixed phase count. Its final mean differs from O1
by $8.85645\times10^{-4}$, which is much larger than the direction signal.

The uniform planar control explains this discrepancy. In the rotating
frame, let $(r,q)$ be horizontal position and $(u,w)$ horizontal velocity,
with $v_z$ the axial velocity. The exact Lorentz equations give
$r'=u+q$, $q'=w-r$, $u'=w$ and $v_z'=\sigma(r-w)$. Hence
$v_z+\sigma q$ is conserved and the slow phase-mean radial response
approaches $r''=r$ as $|\sigma|$ increases in this fixed field scaling.
The reduced O1 has $u'=0$ and $r''=0$ in that control. This predicts the
finite-time uniform-control difference $8.88288\times10^{-4}$ as
$|\sigma|\to\infty$. The uniform Boris means at $\sigma=-672,-1344$
agree with that limiting mechanism. O2 remains a model diagnostic under
the reviewed card. The nonuniform fixture still needs review and the
linked forward-error budget before running the production trajectory.
[Complementary replay and full-orbit results](../../test_output/gc_pic/GCV-17/history-guards.9X3vk2/complement-preflight-with-lag.json) · [Fine-step O1 evidence](../../test_output/gc_pic/GCV-17/history-guards.9X3vk2/o1-strict.json)
