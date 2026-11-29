# Phase 1 design: implicit guiding-centre (GC) electrons in ECSIM

| Item | Value |
|---|---|
| Date | 2026-11-27 |
| Status | Specification, frozen before implementation. The user approved Phase 1 ("proceed with Phase 1 after tests pass"). |
| Parent document | `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`: §6.2–6.7, §9 D6–D8, §14 |
| Scope | GC species enter the ECSIM implicit solve through a per-marker linear response, and a GC push uses the same response. This closes F1, F3 for the GC path, F4 for ECSIM runs, and F17 |
| Out of scope | Phase 2 and later: the adjoint magnetization/∇\|B\| pair (F11, D7); the ∂b/∂t term (see §2.4); Gauss-law correction; preconditioner; validity monitor and hand-off; AVX/GPU GC support (these exit with an error) |

## 1. Time levels (ECSIM staggering, unchanged)

| Quantity | Deposit at the end of step n−1 (`UpdateJMassMatrix`) | Push in step n (after `UpdateB`, `UpdateE`) |
|---|---|---|
| GC position | X^{n+1/2} | X^{n+1/2} → X^{n+3/2} |
| v∥ | v∥^n | v∥^n → v∥^{n+1} |
| μ | invariant | invariant |
| B used by the GC | `CurrentBOffset` buffer = B^n | `PrevBOffset` buffer = the same memory = B^n |
| E used | `CurrentEOffset` = E^n (for the polarization explicit part) | `OffsetE_HalfTimeStep` = E^{n+θ}; `CurrentEOffset` = E^{n+1} |

The deposit and the push must evaluate b, |B|, ∇B at the same X from the same B memory with **the same function**. The consistency identity J_solve = J_push then holds to round-off (§4).

## 2. Equations (SI form in the mover's code units)

Units:
- NORM: q, m from `si2no_q/si2no_m`, with normalized E, B, x, v.
- SI: q [C], m [kg], E [V/m], B [T], x [m], v [m/s].

These are the units of `PIC::GYROKINETIC::GetSpeciesMassCharge` and of the Lapenta2017 mover. In NORM, ECSIM's Gaussian system with c = 1 equals the SI-form Lorentz equations.

### 2.1 Local geometry from B and ∇B
`gradB[i][j] = ∂_i B_j` at X.

```
|B| = sqrt(B·B),  b = B/|B|
∂_i|B| = b_j ∂_i B_j
∂_i b_j = (∂_i B_j − b_j ∂_i|B|)/|B|
(∇×b)_k = ε_kij ∂_i b_j
```

### 2.2 Littlejohn / Cary–Brizard first-order GC (D6), linearized at v∥^n
```
B*   = B + (m v∥^n / q) ∇×b ,   B*∥ = b·B*  (> 0 required)
E*   = E − (μ/q) ∇|B|                 (E ≡ E^{n+θ}(X); ∂b/∂t omitted, §2.4)
v̄∥   = v∥^n + (Δt/2) (q/m) (B*·E*)/B*∥           (v̄∥ = (v∥^n+v∥^{n+1})/2)
V̄    = v̄∥ B*/B*∥ + (E*×b)/B*∥ + v_pol
v_pol = (m/(q|B|² θΔt)) (I − bb) (E^{n+θ} − E^n)   (polarization, D8; switchable, default ON)
```

### 2.3 Affine form (the shared kernel returns these)
```
v̄∥ = p̂ + a·E^{n+θ}            p̂ = v∥^n − (Δt/2)(μ/m)(B*·∇|B|)/B*∥ ,   a = (Δt/2)(q/m) B*/B*∥
V̄  = V̂ + A E^{n+θ}
V̂  = p̂ B*/B*∥ − (μ/q)(∇|B|×b)/B*∥ − P E^n
A  = (B*/B*∥) aᵀ + X_b/B*∥ + P ,     X_b E = E×b  (X_b[i][j] = ε_ijk b_k) ,   P = (m/(q|B|²θΔt))(I − bb)
```

**Exact algebraic identity** (energy; no polarization), checked in the kernel tests:

```
q E·V̄ = m v̄∥ (v∥^{n+1} − v∥^n)/Δt + μ V̄·∇|B|     for any E.
```

- The work on the curvature/parallel-current drift is contained in B*. This removes F17.
- The μ|B(X)| change along the displacement is exact only to O(Δt²) (§6.9 of the proposal).
- The polarization work is consistent with ½m|v_E|² to O(Δt²).

### 2.4 ∂b/∂t
Omitted in Phase 1, as a declared limitation. A time-centred ∂b/∂t at the push depends on E^{n+θ} through the curl, which would make the response non-local (wider matrix pattern). A lagged value would need per-marker storage across the B-buffer swap. The choice is Phase 2 work.

GCV-04/05 use static or uniform b, where the term vanishes.

### 2.5 Push (step n)
At fixed X = X^{n+1/2}:
- B (`PrevBOffset`) and ∇B are taken with the shared L1 function.
- E^{n+θ}(X) comes from `OffsetE_HalfTimeStep`.
- E^n(X) is reconstructed as E^n = (E^{n+θ} − θ E^{n+1})/(1 − θ), using `CurrentEOffset`; requires θ < 1.

Then:

```
v̄∥ = p̂ + a·E ;  V̄ = V̂ + A E                     (same kernel as the deposit)
v∥^{n+1} = 2 v̄∥ − v∥^n
V'  = V̄ + (v∥^{n+1} − v̄∥) B*/B*∥                  (transport velocity at X^{n+1/2})
```

**Transport, corrected 2026-11-28: rule R1, explicit midpoint geometry.**
- Define the transport velocity field V_t(Y) = V̄(Y) + (v∥^{n+1} − v̄∥(Y)) h(Y), h = B*/B*∥. The kernel is evaluated at Y with v_par_n := v∥^{n+1}, E^{n+θ}(Y), E^n(Y), and B^n(Y) and ∇B^n(Y) from the same L1 functions and buffers. Equivalently, V_t = v∥^{n+1}B*/B*∥ + E*×b/B*∥ + v_pol, with B* built from v∥^{n+1}.
- The update is

  ```
  X*        = X^{n+1/2} + (Δt/2) V'(X^{n+1/2})
  X^{n+3/2} = X^{n+1/2} + Δt V_t(X*)
  ```

- If X* lies outside the domain (no node, or both half-cell gradient probes of one direction outside the domain, which is the L1 exit condition), V'(X^{n+1/2}) is used for the step, and the marker leaves through the normal boundary processing (documented fallback).
- X* in a block that exists but is not allocated on this rank, or is not used in the calculation, stops the run with a message in Phase 1. This requires (Δt/2)|V'| to exceed the ghost-layer reach, or an excluded region. The treatment at bodies and cut regions is a Phase-2 boundary item.
- Commit (supersedes the commit list above): SetV(V_t) and v_drift = V_t − v∥^{n+1} b(X*); v∥^{n+1} and v⊥ (at X^{n+1/2}) as before; μ unchanged.
- The v∥ update and the deposited V̄ (at X^{n+1/2}) are unchanged, so the consistency of §4 and the energy identity are unaffected.

*Why the first-draft rule was wrong.* The first draft used X^{n+3/2} = X^{n+1/2} + Δt V'(X^{n+1/2}).
- Taking b at the start of the step leaves a curved field line by ½κ(v∥Δt)² per step. That is a spurious drift ½κv∥²Δt = (ΩΔt/2) × the curvature drift: first order, and worst in the large-ΩΔt regime.
- GCV-04 d2 failed its frozen criteria a priori: the period order degraded 1.87 → 1.42 and the flux drifted secularly.
- With R1, the scheme replica gives d2 period and ε orders 2.00, a bounded ε (last/first = 1.000) and a flux drift of 5e-4. The spurious drift in (c) falls from 0.333|V_z| to 1e-5.
- The implicit midpoint (R2) gave no further gain at 3–5× the cost (`test_output/gc_pic/GCV-04/20261128T042021Z/replica_transport_rules_diagnostic/`).

- Relocation to the new cell or block, boundary handling and deletion use the existing AMPS machinery, as in `gyro_mover.cpp` / Lapenta2017.
- Commit:
  - v∥^{n+1} (`SetVParallel`);
  - V' (`SetV`, diagnostics);
  - v_drift = V' − v∥^{n+1} b (`SetV_drift`);
  - v⊥ = sqrt(2μ|B^n(X^{n+1/2})|/m) (`SetVNormal`, diagnostics).
- μ is unchanged.

### 2.6 Deposit (end of step n−1; non-AVX `ProcessCell`)
Per GC marker at X^{n+1/2}:
1. B and ∇B come from the shared L1 function (`CurrentBOffset`).
2. E^n(X) is interpolated from the corner E (`CurrentEOffset`) with the corner weights W_c.
3. The kernel gives V̂ and A in code units.

Gaussian conversion (q_G and the weight are already in `chargeQ`):

```
Ĵ_c   += chargeQ · length_conv · V̂ · W_c / V
M_cd  += chargeQ · (length_conv / E_conv) · A · W_c W_d / V      (same 3×3 block for (c,d) and (d,c), like α)
```

- The unknown is x = E_conv ΔE, so J_G = chargeQ·length_conv·(V̂ + A E_code) with E_code = E_G/E_conv. Check: in NORM all factors are 1.
- The magnetization deposit (existing option E), the GC moments and the energy diagnostic are unchanged.
- The GC current no longer uses the stored V (removes the dependence on the mover convention, F4).

## 3. Interfaces and files

| Layer | Item | File |
|---|---|---|
| L3 kernel (dependency-light, no AMPS headers) | `PIC::GYROKINETIC::Implicit::ComputeLocalGeometry`, `ComputeImplicitResponse`, typed `Status` | `src/pic/gyro/gc_implicit_response.h` (new) |
| L1 field access | `ECSIM` helper returning B and ∇B at X from an explicitly given B-buffer offset (generalizes `GetMagneticFieldGradient`; centred differences of the trilinear cell-centred interpolant with half-cell steps, one-sided at domain faces, exactly as that function does), plus corner-E interpolation from an explicit E offset | `src/pic/pic_field_solver_ecsim.cpp` + declaration in `pic.h` |
| L2 deposit | GC branch of the non-AVX `ProcessCell` per §2.6. The AVX `ProcessCell` and device (`__CUDA_ARCH__`) builds exit with an explicit error for GC species | `src/pic/pic_field_solver_ecsim.cpp` |
| L2 push | `PIC::GYROKINETIC::Mover_ECSIM_Implicit(...)` per §2.5 | `src/pic/gyro/gyro_mover.{h,cpp}` |
| Dispatch | In every ECSIM particle-mover loop (`pic_mover.cpp` ~738, ~915 GPU, ~967, and any other ECSIM path): GC species (`_PIC_GYROKINETIC_MODEL_MODE_` ON and `IsGuidingCenterSpecies`) → `Mover_ECSIM_Implicit`; others → Lapenta2017 unchanged. `PIC::GYROKINETIC::Mover` (legacy dispatcher) is kept for non-ECSIM applications | `src/pic/pic_mover.cpp`, `src/pic/pic_gyrokinetic.cpp` |
| Options | `PIC::GYROKINETIC::Implicit::PolarizationMode` (ON default) | `gc_implicit_response.h` / `pic.h` |
| Guard | D1 guard kept (GC + ECSIM still requires the explicit opt-in) until the Phase-1 gates and the Phase-2/3 items are qualified | — |

Invalid states:
- |B| = 0, B*∥ ≤ 0 or a non-finite input or output is a typed `Status`.
- In Phase 1 the push and the deposit stop the run with a message (species, position, status).
- Deletion with accounting and the validity monitor are Phase 5 (D4).

## 4. Consistency argument (what GCV-05 checks end to end)
The deposit gives J_solve(E) = Ĵ + M E for the solve. The push in the following step evaluates the same kernel with:
- the same X;
- the same B memory and the same L1 function;
- the same v∥^n and μ;
- E^n differing only by round-off.

It therefore produces J_push = q w V̄(E^{n+θ}) = J_solve(E^{n+θ}) to round-off. ECSIM's discrete energy theorem then extends to the GC species exactly for the parallel and E×B exchange (θ = ½), up to the O(Δt²) terms of §2.3.

## 5. Gates (acceptance frozen here, before implementation)

Conventions:
- Provisional labels; status semantics PASS/FAIL/ERROR/SKIPPED.
- Artifacts in `test_output/gc_pic/<label>/<UTC>/`.
- NORM and SI builds; np 1 and 4 where meaningful.

| Gate | Test | Oracle | Acceptance |
|---|---|---|---|
| K1 | Kernel unit tests (`src/test` registry case group) | Independent re-derivation: finite-difference Jacobian of V̄(E); the exact energy identity of §2.3; the uniform-B limit A = (qΔt/2m)bb + X_b/\|B\| + P; exact relation to ECSIM's full-orbit α at θ = ½, uniform B, μ = 0, v∥ = 0: (qΔt/2m)α − A = −(I − bb)/(\|B\|β(1+β²)) + [b]×/(\|B\|(1+β²)), with β = qΔt\|B\|/(2m) and [b]×v = b×v. This holds to round-off for every ΩΔt and both charge signs, and implies the (ΩΔt)⁻³ decay of Appendix A.4. *Correction before implementation:* the first draft of this row stated a remainder bound 2(ΩΔt)⁻³, which contradicts Appendix A.4 (≈ 9.3(ΩΔt)⁻³). It is replaced by this exact identity, checked in `kcheck/k2.cpp` (scratch) to ≤ 5×10⁻¹⁶; B*∥ from a finite-difference ∇×b; typed rejection | identities ≤ 1e-12 relative (round-off); limits as stated |
| GCV-05 | Uniform (k = 0) cold plasma: GC electrons + full-orbit protons, uniform B0 oblique, quiet start, periodic; full production ECSIM step | Exact implicit-midpoint map of the linear system (proposal §6.2 with uniform fields: parallel inertia, E×B, polarization), computed independently | pointwise rel. error of mean E and of v∥, ion v ≤ 1e-8 with solver τ ≤ 1e-12 (same budget as GCV-03a); quadratic energy invariant drift ≤ 1e-9; ω_peΔt ∈ {0.1, 1, 10, 100}; NORM and SI |
| GCV-03 | Same app: first-step finite-difference check: the push's V̄(E^{n+θ}) vs the deposited Ĵ + M E^{n+θ} (driver reads the corner J/M and the marker state; thin adapter) | algebra | ≤ 1e-10 relative |
| GCV-04 | GC orbits through the production `Mover_ECSIM_Implicit` with prescribed static fields written to all E/B time levels (no field solve): (a) uniform E×B; (b) ∇\|B\| drift in a linear-\|B\| slab; (c) curvature + ∇B drift in a vacuum field B ∝ φ̂/r; (d) mirror bounce in a magnetic bottle | Analytic drifts; bounce period from the adiabatic integral | (a) ≤ 1e-12; (b), (c) relative drift error ≤ 2·(ρ/L)² + O(Δx²) bound stated in the test, with Δx refinement showing order ≥ 1.8; (d) period converges with order ≥ 1.8 in Δt; ε = ½mv∥² + μ\|B\| bounded and converging |
| Regression | 24 nightly ECSIM tests; GCV-01; GCV-03a; CORE-PIC-DEPOSITION-001; CORE-HARNESS-001 | unchanged gates | all PASS; NORM full-orbit outputs byte-identical to the 2026-11-27 baseline |

**GCV-06 (whistler, k ∥ B transverse), added to Phase 1 at the user's request (2026-11-27).**
- Primary oracle: the exact discrete single-Fourier-mode propagator. It uses the actual ECSIM 2nd-order curl operators, θ = ½ implicit midpoint, the Phase-1 GC response (E×b/B + polarization) and Lapenta2017 cold ions. Acceptance: measured frequency within 1e-4 relative; no growth.
- Secondary oracle: the continuous GC cold dielectric with polarization, plus the cold Stix R-branch. Acceptance: within 2% where ωΔt ≤ 0.2 and kh ≤ π/8.
- Configurations:
  - ω_pe/Ω_e ∈ {10, 100}, k d_e ∈ {0.1, 0.3}, Ω_eΔt up to 100;
  - NORM and SI;
  - polarization ON, plus one case OFF. With polarization ON the spurious ω_pe²/Ω_e branch must be absent.
- The final numbers are frozen in the test README before the first run.

## 6. Interface contract between the implementation work packages (fixed before coding)

**L1, provided by the deposit work package (IMPL-A)** in `namespace PIC::FieldSolver::Electromagnetic::ECSIM`, declared in `pic.h`, defined in `pic_field_solver_ecsim.cpp`:

```cpp
// B and gradB at x (code units of the stored field) from the B buffer at byte offset BOffset
// (CurrentBOffset or PrevBOffset), relative to MagneticField.RelativeOffset of each centre node.
// gradB[i][j] = dB_j/dx_i.  Algorithm: the existing GetMagneticFieldGradient method (centred differences
// of the trilinear cell-centred interpolant, half-cell steps, one-sided at domain faces), with B read
// from BOffset instead of byte offset 0.  Deterministic: the same arguments give bitwise-identical results.
void GetGCMagneticFieldAndGradient(double B[3],double gradB[3][3],double *x,
                                   cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,int BOffset);
// Corner-E interpolation at x (trilinear corner weights, code units) from the E time level at byte offset
// EOffset (CurrentEOffset or OffsetE_HalfTimeStep) relative to ElectricField.RelativeOffset.
void GetGCElectricField(double E[3],double *x,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,int EOffset);
```

**Code-unit charge and mass**, used identically by both work packages:
- NORM: `q = picunits::si2no_q(ElectricChargeTable[s],Factors)`, `m = picunits::si2no_m(MolMass[s],Factors)`.
- SI: the raw table values.

These equal `PIC::GYROKINETIC` `GetSpeciesMassCharge` in `gyro_mover.cpp`.

**Shared settings:**
- Time step: `PIC::FieldSolver::Electromagnetic::ECSIM::dtTotal`.
- θ: `ECSIM::theta`.
- Polarization switch: `PIC::GYROKINETIC::Implicit::PolarizationEnabled`, declared in `gc_implicit_response.h` and defined (= true) in `gyro_mover.cpp` by IMPL-B.

**Push**, provided by IMPL-B, declared in `gyro_mover.h`:

```cpp
int PIC::GYROKINETIC::Mover_ECSIM_Implicit(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode);
```

It follows the same particle-list and temporary-list protocol as `PIC::Mover::Lapenta2017` in each ECSIM mover loop it is called from.

**File ownership:**

| Work package | Owns |
|---|---|
| IMPL-A | `src/pic/pic_field_solver_ecsim.cpp`, `src/pic/pic.h` (L1 declarations only) |
| IMPL-B | `src/pic/gyro/gyro_mover.{h,cpp}`, `src/pic/pic_mover.cpp`, `src/pic/pic_gyrokinetic.cpp` |

The kernel `src/pic/gyro/gc_implicit_response.h` is owned by the lead and frozen.
