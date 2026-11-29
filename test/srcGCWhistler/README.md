# GCV-06 (provisional) — parallel-propagating transverse (whistler) mode with implicit GC electrons

**Status of this document:** test specification. Sections 1–12 were written, and the
acceptance criteria of section 8 frozen, **before the first execution of any AMPS executable
built from these files**. They must not be changed after results are seen. Results go into a
dated addendum (section 13 onward), never into sections 1–12.

The label `GCV-06` is provisional (proposal §8, `src/pic/gyro/PHASE1_DESIGN.md` §5). It is not a
U/I roadmap ID and is not registered in `MakefileTest/Table` or in any `src/test` registry.

## 1. Purpose

The test checks the self-consistent coupling of Phase-1 implicit guiding-centre (GC) electrons to the
ECSIM field solve for the transverse k ∥ B0 mode (whistler branch). It runs the production ECSIM
time step. The coupled pieces are:

- the GC response in the non-AVX `ProcessCell`;
- the GC push `PIC::GYROKINETIC::Mover_ECSIM_Implicit`;
- Lapenta2017 cold full-orbit (FO) protons.

The mode is compared with two oracles:

- **Oracle A** (primary): the exact one-step propagator of the space-time discretization, for one
  Fourier mode;
- **Oracle B** (secondary): the continuous cold-plasma physics.

| property | what is checked | criteria |
|---|---|---|
| production wiring and kernel use | measured frequency, amplitude and full Fourier state against the exact discrete propagator | F1, F2, F3, S2 |
| conservation | discrete quadratic energy (fields + ion kinetic + ½ n m_e \|v_E\|²) | F4 |
| model physics | discrete vs continuum whistler (GC dielectric with polarization, cold ions) | B1 |
| polarization (D8, F6) | no spurious ω_pe²/Ω_e branch with polarization ON; present with polarization OFF (positive control) | S1, S3 |
| linearity of the reduction | the deviation from oracle A scales at least quadratically with amplitude | L1 |
| structural premises | x–y uniformity, particle accounting, GMRES convergence | F5, F6, F7 |

Not covered: ∇B, curvature, mirror force, magnetization (μ = 0), parallel dynamics (v∥ = 0,
E∥ = 0 at linear order), the ∂b/∂t term (Phase 2), AMR, non-periodic boundaries, AVX/GPU paths,
thermal effects, observational data.

## 2. Production capability, entry points, configuration

| item | value |
|---|---|
| capability | ECSIM implicit field solve with GC electrons in the mass matrix (Phase 1) and FO ions, periodic box |
| time-step entry | `PIC::TimeStep()` → ECSIM track (`src/pic/pic_time_step.cpp`) |
| field solve | `ECSIM::TimeStep`. RHS: `UpdateRhs` (default `_PIC_ECSIM_MODE_NEW_`, stencils `src/pic/ecsim/get_stencil.cpp`, with the F18 correction). GMRES, then `UpdateB`, `UpdateE` |
| GC deposit | `ECSIM::UpdateJMassMatrix` → non-AVX `ProcessCell` GC branch. Inputs: `GetGCMagneticFieldAndGradient(…,CurrentBOffset)`, `GetGCElectricField(…,CurrentEOffset)`, `Implicit::ComputeImplicitResponse` (`src/pic/gyro/gc_implicit_response.h`) |
| GC push | `PIC::GYROKINETIC::Mover_ECSIM_Implicit` (`src/pic/gyro/gyro_mover.cpp`), routed by the ECSIM `MoveParticles` dispatch. The driver never calls a mover |
| FO push | `PIC::Mover::Lapenta2017` (`src/pic/pic_mover_boris.cpp`) |
| compile-time config | `input/test/gc-whistler-{norm,si}.input`. The two differ only in `_PIC_FIELD_SOLVER_INPUT_UNIT_`. Settings: ECSIM; `_PIC_GYROKINETIC_MODEL_MODE_`, `_USE_MAGNETIC_MOMENT_`, `_USE_PARTICLE_V_PARALLEL_NORM_` ON; `_PIC_STENCIL_NUMBER_` 81 (default); centre-based B (default); AVX OFF (default); periodic BC; `BlockCells=4,4,16`, `GhostCells=1,1,1`; Lapenta2017; single global time step; sampling and emergency load balancing OFF |
| run-time config | `gcv06.params`, written per case by `oracle/gcv06_oracle.py make-case` and read by the driver; `oracle.json` from the same call |
| switches set by the driver (thin adapter) | `PIC::GYROKINETIC::SetGuidingCenterSpecies(e, model==GC)`; `PIC::GYROKINETIC::Implicit::PolarizationEnabled = (polarization==on)`; `ECSIM::AllowExperimentalGuidingCenterCoupling = true` (GC runs, D1 guard opt-in); `PIC::CPLR::FLUID::EFieldTol/EFieldIter` |

The driver (`main.cpp`) builds the mesh, sets the initial fields and particles, calls
`PIC::TimeStep()` and reads the state. It contains no force law, deposit, field update or push. Its
diagnostics are read-only. The trilinear E at the GC positions, used for the energy diagnostic only,
is evaluated by the driver itself.

## 3. Reduction to one Fourier mode (verified by reading the code)

### 3.1 Geometry and quiet start

- Box: N_x × N_y × N_z = 8 × 8 × 32 cubic cells of size h, triply periodic. B0 = B0 ẑ.
- Perturbation: ∝ exp(ik(z − z_min)) with k = 2π/L_z, i.e. kh = π/16.
- Particles per cell and species: ppc = (1, 1, 2) at fractional offsets f_e = (0.35, 0.45, 0.25)
  and f_i = (0.60, 0.70, 0.80).
- Each species has N_z,sub = 2 z-planes per cell at ξ_c = (c + f_z)/2:
  - electrons: ξ = 0.125, 0.625;
  - ions: ξ = 0.3, 0.8.

The fields depend only on z, and every particle in an x–y plane has the same state. A rigidly
shifted regular x–y lattice is a partition of unity for the tensor-product CIC weights, so any x–y
displacement leaves every deposit unchanged. The x–y discrete derivatives of x–y-uniform fields are
exactly zero, so:

- every grad-div and x/y-difference term vanishes;
- B_z stays B0.

CIC gather and scatter along z for a particle at (j + ξ_c)h:

```
E(z_p) = g_c E_j,   g_c = (1 − ξ_c) + ξ_c e^{ikh},     J_j = (q n/2) Σ_c g_c* v̄_c,     S = (1/2) Σ_c |g_c|²
```

### 3.2 Operators

All operators were read from the code and rederived for transverse fields that depend only on z.

| operator | code | 1-D symbol (E_j ∝ e^{ikjh}, B_{j+½} ∝ e^{ik(j+½)h}) |
|---|---|---|
| RHS curl B (centre → corner, 2×2 face average, `coeff4`) | `get_stencil.cpp` (NEW), `add_center_B_coeff` | (∇×B)_x = −D B_y, (∇×B)_y = D B_x |
| UpdateB curl E (corner → centre, face average) | `pic_field_solver_ecsim.cpp` `UpdateB` | (∇×E)_x = −D E_y, (∇×E)_y = D E_x |
| LHS and RHS curl-curl = −Laplacian + grad-div (`LaplacianStencil`, `GradDivStencil` of `InitDiscritizationStencil`; `corrCoeff` = 0) | `get_stencil.cpp`, `pic_field_solver_ecsim.cpp` | d2edz2 = δ_z² ⊗ [¼,½,¼]_x ⊗ [¼,½,¼]_y → −D² = (2/h)² sin²(kh/2); d2edx2, d2edy2, mixed terms → 0 |

Here D = (e^{ikh/2} − e^{−ikh/2})/h = 2i sin(kh/2)/h.

- The LHS curl-curl equals the composition C_B C_E for this mode, and the RHS curl-curl(E^n) uses
  the same stencils with the same signs.
- `corrCoeff` is set only by the fluid-coupler input reader. The driver records it in the manifest,
  where it must be 0.

### 3.3 Linear response at μ = 0, v∥ = 0, uniform b = ẑ (PHASE1_DESIGN.md §2)

- **GC:**
  - V̄ = A E^{n+θ}(X) − P E^n(X), with A⊥ = X_b/|B| + P, X_b E = E×b and
    P = m/(q|B|²θΔt) (I − bb).
  - B* = B, p̂ = 0, and b·E = O(ε²).
  - Deposit and push use E^n at the same X with the same trilinear weights. E^n differs only by the
    round-off of the UpdateE inversion.
- **FO:** v̄ = α(v^n + β g E^{n+θ}), with α = (I − β[·×B0])⁻¹ and β = qΔt/(2m).
- **Second-order terms.** Let ε = |δB|/B0. The quantities δb = O(ε), E·b = O(ε²), v∥ = O(ε²),
  v×δB = O(ε²) and the z-displacements O(ε²) generate only k = 0 and 2k harmonics at O(ε²). These
  act back on the k mode at O(ε³), i.e. at relative O(ε²). The k-mode dynamics is therefore linear
  to relative O(ε²). The x–y displacements are irrelevant at every order (§3.1).
- **Linearity check.** The amplitude-halving runs (L1) check this numerically.

### 3.4 Time discretization

With θ = ½ (code default):

- every relation above is the implicit midpoint (Crank–Nicolson) rule;
- the GC polarization current is the midpoint form of (n m/B²) dE/dt;
- the whole step is the CN map of the semi-discrete system M0 dX/dt = A X.

Hence the oracle-A eigenvalue satisfies λ = e^{−iω_AΔt} with ω_A = (2/Δt) atan(ω_sd Δt/2), where
ω_sd is the semi-discrete frequency. The discrete energy (§4) is an exact invariant, and |λ| = 1
for every mode.

The polarization of a mode follows from s = Im(Ē_x E_y): ω s > 0 means rotation about +ẑ in the
electron-gyration sense (R). The whistler is the forward (ω > 0) R mode closest to the oracle-B root.

## 4. Independent oracles (`oracle/gcv06_oracle.py`, numpy, run with `/usr/bin/python3 -I`)

**Inputs.** Declared case parameters plus the declared code constants, hard-coded with their source
lines:

- `_AMU_`, `ElectronCharge`, `_ELECTRON__MASS_`, the H+ mass;
- ε0, μ0 of `pic_field_solver_ecsim.cpp`;
- θ = 0.5.

NORM uses an independent implementation of `picunits::build/si2no_q/si2no_m` for the default
`InitializeAMUChargeNormalization`, as in GCV-03a. Nothing is taken from an AMPS run.

**Generic SI-form units** (code units of each build):

- equations: dE/dt = c_E ∇×B − κ J, dB/dt = −∇×E;
- NORM: c_E = 1, κ = 4π (Gaussian with c = 1; reduced-c system, oracle computed from code-unit
  values);
- SI: c_E = c_m², κ = 4π·10⁻⁷ c_m², with c_m = 1/√(ε0,code μ0,code). This is the effective SI system
  of the Gaussian ECSIM solve (same derivation as GCV-03a §3).

**Energy:**

```
W = |E|²V/(2κ) + c_E|δB|²V/(2κ) + Σ_FO ½ m w|v|² + Σ_GC ½ m w|E⊥(X_p)|²/B0²
```

The last term is ½ n m_e |v_E|², for polarization ON only.

**Oracle A.** `Model.code_propagator` builds T_A in the order of the production algorithm:

```
L E^{n+θ} = R X^n
L   = I + θ²Δt² c_E C C + κθΔt [Σ_FO (q n β/2) Σ_c |g_c|² α + Σ_GC q n S A⊥]
R X = E^n + θΔt c_E C B^n − κθΔt Σ_FO (q n/2) Σ_c g_c* α v_c + κθΔt Σ_GC q n S P E^n
```

followed by E^{n+1} = (E^{n+θ} − (1−θ)E^n)/θ, B^{n+1} = B^n − Δt C E^{n+θ} and
v_c^{n+1} = 2α(v_c + β g_c E^{n+θ}) − v_c.

- State: X = (E_x, E_y, B_x, B_y, FO plane velocities).
- Eigenvalues: computed from the energy-scaled (unitary) matrix G^{½} T G^{−½}, which is well
  conditioned in SI as well.

**Oracle B.** The same model with D → ik, g → 1, in continuous time:

- GC with polarization (ε⊥ = 1 + ω_pe²/Ω_e²) plus cold FO ions;
- GC without polarization;
- cold Stix plasma (FO electrons and ions): matrix eigenproblem, and independently the roots of the
  R/L polynomials.

**Initial condition.** The whistler eigenvector of T_A, normalized so that B̂_x = ε B0 (real), or
for E-only runs Ê = (ε B0 ω_A/k, 0) with zero B and velocities. The driver sets the real fields
Re(a e^{ik(z−z_min)}) on every allocated node, and the FO velocities Re(û_c e^{ik(z_p−z_min)}) with
û_c = v_c e^{−ikξ_c h}. GC markers start with v = 0, v∥ = 0, μ = 0, v_drift = 0.

### 4.1 Oracle self-validation (`run_gcv06.sh validate`, Stage 1 result 2026-11-27, all PASS)

| test | content | result |
|---|---|---|
| V1 | T_A (code order) = (M0 − Δt/2 A)⁻¹(M0 + Δt/2 A), independent construction, all 58 cases | max rel 4.9e-14 |
| V1b | \|λ\| = 1 for every eigenvalue of every case | 2.8e-15 |
| V2 | proposal §4.3 continuum numbers (immobile ions, ω_pe/Ω_e = 100): GC no pol. {0.090, 1.0e4}, {1.000, 1.0e4}, {8.992, 1.0e4}; GC + pol. {0.083, 1.083}, {0.618, 1.618}, {2.541, 3.541}; cold FO {0.083, 103.946, 104.863}, {0.500, 141.172, 141.672}, {0.900, 316.178, 316.278} for k d_e = 0.3, 1, 3 | reproduced to 3 digits |
| V3 | oracle A → oracle B as h → 0 and Δt → 0 (×2 refinements, GC±pol, FO, NORM and SI) | orders 2.000–2.037 in both. At the test resolution (kh = π/16): spatial error 3.2e-3, temporal error 9e-5 at Ω_eΔt = 0.1 |
| V4 | FO continuum matrix eigenfrequencies = Stix R/L polynomial roots | 7.6e-14 |
| V5 | W(T_A X) = W(X) for random X, all cases | 8.9e-16 |
| V6 | ω_A = (2/Δt) atan(ω_sdΔt/2) for the whistler | 2.2e-16 |
| V7 | NORM and SI give the same dimensionless ω_A/Ω_e for the same dimensionless inputs | 3.2e-12 |
| V8 | GC A⊥ vs FO α: the K1 identity of PHASE1_DESIGN.md §5 | 3.4e-16 |

An oracle self-test failure is an ERROR of the whole campaign (the runs are not checked).

## 5. Inputs, units, frame and time, stochastic controls

| | NORM | SI |
|---|---|---|
| species | ELECTRON (5.48579909e-4 amu, −e), H_PLUS (1 amu, +e) | same |
| \|Ω_e\| | 1 (B0 = m_e/\|q_e\| = 5.48579909e-4, code units) | B0 = 1e-8 T (\|Ω_e\| = 1758.8 s⁻¹) |
| n | ω_pe² m_e/(κ q_e²) | same formula |
| k, h | k = (k d_e) ω_pe/c, h = 2π/(32 k) | same |
| Δt | (Ω_eΔt)/\|Ω_e\| | same |
| GMRES τ (relative), max iterations | 1e-13, 200 | same |

- **Frame.** The Cartesian frame of the box.
- **Time.** Row n of the outputs is the state after n calls of `PIC::TimeStep()`: E = E^n (corners,
  `CurrentEOffset`), B (`CurrentBOffset`), v^n.
- **Determinism.** No random numbers are used (quiet start, `rnd_seed(100)` anyway,
  `ForceRepeatableSimulationPath=on`).
- **MPI and OpenMP.** np = 1 for all cases, plus np = 4 for 4 cases (§6). OMP_NUM_THREADS = 1.
- **External data.** None.

## 6. Cases (declared before the first run; `gcv06_oracle.py list-cases --set …`)

Case id: `<unit>_<gc|fo>_r<ω_pe/|Ω_e|>_k<k d_e>_w<|Ω_e|Δt>_pol<on|off>_<eig|eonly>_a<ε>`.

### 6.1 Acceptance cases

The acceptance cases are all of the following, in NORM and SI:

| set | cases | count per unit |
|---|---|---|
| main | ω_pe/\|Ω_e\| ∈ {10, 100} × k d_e ∈ {0.1, 0.3} × \|Ω_e\|Δt ∈ {1, 10, 100}, polarization ON, eigenmode, ε = 2e-5 | 12 |
| polarization OFF | r10, k0.3, w1, eigenmode | 1 |
| E-only spectrum | r10, k0.3, w1, polarization ON and OFF | 2 |
| linearity | r100, k0.3, w ∈ {1, 100}, ε ∈ {1e-3, 5e-4} | 4 |

**Δt scan.** The scan is restricted to magnetized steps \|Ω_e\|Δt ≥ 1, following the lead's
instruction of 2026-11-27, given before any run. The brief's values 0.01 and 0.1 are run as the
supplementary set (§6.3).

### 6.2 FO control

- Cases: electrons full orbit (Lapenta2017, not flagged GC), r10/k0.3/w1 and r100/k0.1/w10, NORM and
  SI. The polarization flag is irrelevant for FO electrons.
- Purpose: validates the oracle-A construction (operators, CIC factors, staggering, units, energy)
  and the driver against the pre-existing production full-orbit path.
- Criteria: the same as for GC eigenmode runs, with B1 against the Stix continuum.
- Status: the FO control is a precondition for interpreting the GC result (§9).

### 6.3 Supplementary (information only)

- Cases: the main scan at \|Ω_e\|Δt ∈ {0.01, 0.1}, 8 per unit.
- These runs are checked with the same criteria and reported, but they do not enter the GCV-06
  verdict.
- Expected: PASS. The round-off analysis is in §7. The lead's warning about round-off amplification
  at small Ω_eΔt concerns the GCV-01 normalization, which this test does not use.

### 6.4 np = 4 repeats

The np = 4 repeats are norm/si × {r100_k0.3_w1, r10_k0.1_w100}, all eigenmode runs with
polarization ON.

### 6.5 Step counts

n_steps = clamp(⌈10 periods⌉, 200, 1000), i.e. ≥ 10 periods or ≥ 200 steps; E-only runs use 400.

### 6.6 A-priori predictions (NORM; SI identical to 3e-12 in ω/Ω_e)

ω_B is the continuum GC + polarization whistler with cold ions. B1 applies where ω_AΔt ≤ 0.2 and
kh ≤ π/8.

| case | steps | ω_A/\|Ω_e\| | ω_AΔt | ω_B/\|Ω_e\| | ω_A/ω_B − 1 | B1 | Stix/\|Ω_e\| |
|---|---|---|---|---|---|---|---|
| r10 k0.1 w1 | 1000 | 0.010445237 | 0.0104 | 0.010411636 | +3.23e-3 | yes | 0.010410517 |
| r10 k0.1 w10 | 603 | 0.010435851 | 0.1044 | 0.010411636 | +2.33e-3 | yes | 0.010410517 |
| r10 k0.1 w100 | 200 | 0.009626036 | 0.9626 | 0.010411636 | −7.55e-2 | no | 0.010410517 |
| r10 k0.3 w1 | 751 | 0.083716635 | 0.0837 | 0.083502590 | +2.56e-3 | yes | 0.082969388 |
| r10 k0.3 w10 | 200 | 0.079326232 | 0.7933 | 0.083502590 | −5.00e-2 | no | 0.082969388 |
| r10 k0.3 w100 | 200 | 0.026728453 | 2.6728 | 0.083502590 | −6.80e-1 | no | 0.082969388 |
| r100 k0.1 w1 | 1000 | 0.010446305 | 0.0104 | 0.010412690 | +3.23e-3 | yes | 0.010411570 |
| r100 k0.1 w10 | 603 | 0.010436915 | 0.1044 | 0.010412690 | +2.33e-3 | yes | 0.010411570 |
| r100 k0.1 w100 | 200 | 0.009626875 | 0.9627 | 0.010412690 | −7.55e-2 | no | 0.010411570 |
| r100 k0.3 w1 | 750 | 0.083776421 | 0.0838 | 0.083561739 | +2.57e-3 | yes | 0.083026696 |
| r100 k0.3 w10 | 200 | 0.079377180 | 0.7938 | 0.083561739 | −5.01e-2 | no | 0.083026696 |
| r100 k0.3 w100 | 200 | 0.026731680 | 2.6732 | 0.083561739 | −6.80e-1 | no | 0.083026696 |
| r10 k0.3 w1 pol OFF | 693 | 0.090707954 | 0.0907 | 0.090463437 (GC no pol.) | +2.70e-3 | yes | 0.082969388 |
| FO r10 k0.3 w1 | 756 | 0.083179474 | 0.0832 | 0.082969388 (Stix) | +2.53e-3 | yes | — |
| FO r100 k0.1 w10 | 603 | 0.010435788 | 0.1044 | 0.010411570 (Stix) | +2.33e-3 | yes | — |

**Spectrum (oracle A), max |ω_sd|/|Ω_e| over all modes:**

| ω_pe/\|Ω_e\| | polarization ON | polarization OFF (spurious branch) |
|---|---|---|
| 10 | 1.001–1.074 | 99.43 (expected ω_pe² S_e/\|Ω_e\| = 99.34) |
| 100 | 1.010–1.084 | — |

For comparison, the FO electrons show the physical upper R and L branches: 10.88 at
ω_pe/\|Ω_e\| = 10 and 100.69 at 100.

## 7. Error budget behind the thresholds (a-priori, from τ and round-off)

**GMRES.** GMRES stops at ‖b − Ax̃‖ ≤ τ‖b‖ with x₀ = 0. The RHS and the Krylov space lie in the
±k subspace, on which the LHS restricted to the mode, L_k, has condition number κ(L_k). So the error
of ΔE = E^{n+θ} − E^n is ≤ τ κ(L_k)|ΔE|.

- It enters the state through J_δ: (δ/θ, −Δt C δ, 2αβ g_c δ).
- Per step, the relative energy-norm injection is e1 = τ κ(L_k) |ΔE| ‖J_δ‖_W/‖X‖_W.
- T_A is an isometry of ‖·‖_W, so after N steps the error is ≤ N e1.

**B storage.** B0 + δB is rounded with u = 2⁻⁵³ relative to B0 each step: √N u/ε, statistical.

**Nonlinearity.** At most 10ε² in energy and ε² in frequency.

**Polarization cancellation.** In the RHS, −4πθΔt(Ĵ + M Eⁿ) cancels terms of size (ε⊥ − 1)|E|, at
most 10⁴|E|. The solve divides them by σ_min(L_k) ≥ ε⊥. So the induced error in E^{n+θ} is
≤ ~100 u |E|, i.e. ~10⁻¹⁴ relative per step. This is included in the round-off allowance below.

In the push, P(E^{n+θ} − E^n) loses up to a factor 1/(θ|Ω_e|Δt) ≤ 200 in relative precision, but
only in the GC x–y displacement, which does not feed back (§3.1).

Bounds computed by the oracle for every case (`oracle.json` → `bounds`; maxima over the acceptance
set):

| quantity | bound (max over cases) | threshold | margin |
|---|---|---|---|
| F1 frequency | 1.7e-11 (supplementary w0.01: 1.7e-9) | 1e-4 | ≥ 10⁵ |
| F3 purity | 2.4e-10 | 1e-6 | ≥ 4000 |
| F4 energy | 4.5e-9 (dominated by 10ε², ε = 2e-5) | 1e-7 | ≥ 22 |

The production amplitude ε = 2e-5 was chosen to balance two terms in the energy budget: the
nonlinear term (10ε² = 4e-9) and the statistical storage round-off of B (≈ 2√N u/ε ≈ 3.5e-10).

**Threshold choices.** Frequency (1e-4) and growth (no growth, 1e-6 per period) are the numbers
frozen in PHASE1_DESIGN.md §5. The energy threshold 1e-7 (rather than "the solver tolerance")
covers the O(ε²) difference between the measured W and the exactly conserved nonlinear invariant.
That difference comes from:

- ½ m (E·b)²/B²;
- the v∥ energy;
- the b-dependence of the polarization telescoping.

The threshold still detects any inconsistent deposit/push coupling, which gives O(Δt) relative
energy errors per step. Every bound must be ≤ threshold/10 (`bound_margin`), otherwise the
criterion is not supported and the run is an ERROR.

## 8. Metrics and acceptance criteria (frozen)

Notation:

- X_n is the measured complex Fourier state at +k:

  ```
  Ê = (1/N_z) Σ_j ⟨E⟩_j e^{−ikjh},   B̂ = (1/N_z) Σ_j ⟨δB⟩_j e^{−ik(j+½)h},   v̂_c = (1/N_z) Σ_j ⟨v⟩_{j,c} e^{−ikjh}
  ```

  where ⟨⟩ are x–y plane averages; X_n is half the complex amplitude.
- a_n = ψ_Eᴴ Ê_n, with ψ_E the E-part of the oracle eigenvector.
- ω_meas = −slope(Σ arg(a_n/a_{n−1}))/Δt, from a least-squares line over n = 0…N.
- γ = slope of ln|a_n| per step.
- ‖·‖_W is the oracle energy norm.

| ID | metric | criterion | applies to |
|---|---|---|---|
| F1 | \|ω_meas/ω_A − 1\| | ≤ 1e-4 | eigenmode runs |
| F2 | \|γ\| · 2π/\|ω_AΔt\| (growth per period) | ≤ 1e-6 | eigenmode runs |
| F3 | max_n ‖X_n − λ_Aⁿ X_0‖_W / ‖X_0‖_W (mode purity: the full state, ions included, follows the eigenmode) | ≤ 1e-6 | eigenmode runs |
| F4 | max_n \|W_n − W_0\|/W_0, W as in §4 from the code state | ≤ 1e-7 | all runs at ε = 2e-5 |
| F5 | max_n x–y non-uniformity of E, B, ion (and FO electron) velocities relative to the mode amplitude | ≤ 1e-6 | all runs |
| F6 | particle counts per species (4096), per sub-lattice plane (64), 0 in periodic ghost blocks, 2048 real corners, every step | exact | all runs |
| F7 | every GMRES solve (one per step, parsed from stdout): iError ∈ {0, 3} (3 = "converged without iteration", reset to 0 by the wrapper) and achieved relative residual ≤ τ | all N | all runs |
| B1 | \|ω_meas/ω_B − 1\| where ω_AΔt ≤ 0.2 and kh ≤ π/8 (ω_B: GC + pol. continuum; GC no-pol. continuum for the pol OFF case; Stix for FO control) | ≤ 2e-2 | eigenmode runs with B1 = yes |
| S1 | polarization ON: max_j \|ω_sd,j\|/\|Ω_e\| over the oracle-A spectrum, and over the measured spectrum (exact DMD of the energy-scaled snapshots, rank tolerance 1e-8) of the E-only run | ≤ 2 | pol ON E-only run |
| S2 | E-only run: max_n ‖X_n − T_Aⁿ X_0‖_W / max_n ‖T_Aⁿ X_0‖_W (the measured spectral content equals oracle A's; with pol ON the spurious-mode content is ≤ this value) | ≤ 1e-6 | E-only runs |
| S3 | polarization OFF positive control: oracle A has a mode with \|ω_sd\| within 5% of ω_pe² S_e/\|Ω_e\|; the E-only initial state puts ≥ 1e-2 of its energy in it; the measured DMD spectrum contains an eigenvalue with \|ω_sd\| within 5% of that value | all three | pol OFF E-only run |
| L1 | linearity: P(ε/2)/P(ε) ≤ 0.30 (quadratic: 0.25), P = F3 metric at ε = 1e-3, 5e-4; satisfied as well if P(1e-3) ≤ 1e-9 (nonlinearity below the floor) | each of the 4 pairs | summary |

**Linearity runs.** They evaluate F6, F7 and S-type structure as criteria. F1–F5 are information
only, because the amplitude is deliberately 50× larger.

**ERROR conditions.** Any of the following is an ERROR, not a FAIL:

- an oracle input differs from the executable's manifest by more than 1e-14 relative (q, m, c, θ,
  `corrCoeff`, Δt, h, k, weights, τ, stencil, B mode, AVX OFF, GC and polarization flags, block
  cells);
- the measured X_0 differs from the declared initial condition by more than 1e-12.

**Information metrics reported:** ω_meas/|Ω_e|; deviations from Stix, GC no-pol. and GC + pol.;
second-order amplitudes (E_z, δB_z, v_z, v∥); the code-reported energies; NORM vs SI; np 1 vs 4;
W_0(code) vs W(oracle X_0).

## 9. Procedure and status semantics

**Procedure.** `GCV06_TREE=<tree> test/srcGCWhistler/run_gcv06.sh campaign`:

1. provenance;
2. oracle validation and predictions;
3. `rm -rf build; ./Config.pl -application=test/gc-whistler-<mode> -spice-path=nospice -spice-kernels=nospice; make -j8 amps`
   for NORM and SI;
4. per case: `make-case`, `mpirun -np <1|4>`, `gcv06_check.py`;
5. `gcv06_summary.py`.

**Per run:**

- **PASS**: completed, inputs consistent, and all applicable criteria met.
- **FAIL**: completed and consistent, but a criterion is violated. Non-finite values count as
  violations. `result.json` names the first failing criterion and the values.
- **ERROR**:
  - build failure, non-zero exit or missing or incomplete outputs;
  - GMRES report count ≠ N;
  - manifest or initial-condition mismatch;
  - oracle failure or an a-priori bound above threshold/10.
- **SKIPPED**: a dependency is missing (numpy, mpirun), or the Phase-1 GC capability
  (`Mover_ECSIM_Implicit`, `PolarizationEnabled`, the GC `ProcessCell` response) is absent from the
  tree (GC cases only).

**Campaign (`summary.json`):**

- **Measured status:** computed over the acceptance cases.
  - ERROR if any acceptance run is ERROR or any FO-control run is not PASS;
  - else FAIL if any run FAILs or any L1 pair fails;
  - else PASS.
  - Supplementary runs are listed separately.
- **Formal status:** equals the measured status only if the declared predecessor (GCV-05 in the same
  unit mode, proposal §8) is recorded as PASS for the same source. Otherwise it is
  **SKIPPED / NOT QUALIFIED**.
- **Scope:** a PASS of GCV-06 is a local/supporting verification of the Phase-1 coupling for this
  mode. It is not a convergence, U/I-series or observational result.

**Expected failure modes:**

- the GC current lags or is missing from M: growth, F2 and F1, as in the proposal's AMPS-now
  column;
- a wrong polarization sign or magnitude: F1 and B1;
- a missing polarization: spurious branch, S1;
- E^n inconsistent between deposit and push: F4 and F3;
- unit errors in the SI deposit (`length_conv/E_conv`): F1 in SI only;
- the CIC weight of the GC deposit ≠ the push interpolation: F3 and F1;
- ion coupling: F3;
- periodic or MPI exchange of corner J/M: F5, F3, np-4 runs;
- particle loss: F6;
- solver non-convergence: F7.

## 10. Data, predecessors, artifacts

- **External data:** none (no observations, no D-packages). Data hashes: n/a.
- **Predecessors:** GCV-05 (k = 0 coupled oscillation) in the same unit mode; the build. FO control
  in the same campaign.
- **Artifacts** in `test_output/gc_pic/GCV-06/<UTC>/`:
  - `provenance/`: tree revision, diff, source hashes, tool versions, capability, predecessors;
  - `oracle/`: `validate.json`, `predictions.json`;
  - `build/<mode>.log`, `bin/amps_<mode>` (SHA-256 in the log);
  - `runs/<case>_np<N>/`:
    - `gcv06.params`, `oracle.json`, `oracle.log`;
    - `stdout.log`, `stderr.log`, `exit_code`, `run_manifest.json`;
    - `gcv06_code_manifest.txt`, `gcv06_diag.dat`, `gcv06_prof.dat.gz`;
    - `result.json`, `series.json`, `check.log`;
  - `summary.json`.
- Results are never overwritten.

## 11. Known limitations and gaps

- Only uniform b, μ = 0, v∥ = 0: the B*, ∇B and parallel parts of the kernel and the L1 gradient
  function are not exercised (GCV-04, 09, 12).
- One k per run, kh = π/16, fixed sub-lattice. The CIC smoothing S(k) enters oracle A exactly, but
  other lattices are not scanned.
- Uniform mesh only (no AMR interfaces).
- The x–y extent is minimal but not 1: 2 real blocks per direction are required by the periodic mesh
  generator.
- NORM uses only the default normalization. The physical meaning of NORM's reduced c is not assessed
  here (GCV-13).
- The spurious-branch criterion S1 bounds |ω_sd| ≤ 2|Ω_e|. This is meaningful for k d_e ≤ 0.3,
  where the GC + polarization fast mode is ≤ 1.09|Ω_e|.

## 12. Changes from the suggested design, made before the first run

- **Δt scan.** The acceptance scan uses \|Ω_e\|Δt ∈ {1, 10, 100}, at the lead's instruction. The
  values {0.01, 0.1} are supplementary.
- **Energy threshold.** Set to 1e-7, with justification in §7.
- **Additional criteria.** The tighter state-level criteria F3, S2 and the structural F5, F6, F7 were
  added. The suggested 1e-4 frequency and no-growth thresholds are kept unchanged.
- **Step count.** "≥ 50 steps" became ≥ 200 steps.

## 13. Addendum — Stage-2 execution, 2026-11-28 (sections 1–12 unchanged)

### 13.1 Freeze record

- Sections 1–12 were frozen at 2026-11-28T04:20:56Z, before any AMPS run, with README SHA-256
  `5bd4b79eb372fa2e…` (full list in the campaign `provenance/test_files_sha256.txt`).
- One post-freeze change was made to `oracle/gcv06_check.py`. For a run with a non-zero exit code,
  the checker now also records partial-output diagnostics: steps completed, the first step with a
  non-converged GMRES solve, the first step with F5 exceeded, and the tail of the production error
  log. The status stays ERROR, and no criterion, threshold or status rule changed.
- SHA-256 of the checker: frozen 567d5ff4…, used 567e3feb….

### 13.2 Development runs on the integrated tree p1int (scratch, not formal results)

These runs used the frozen configuration unless stated, at np = 1, in the NORM and SI builds of a
copy of `scratchpad/trees/p1int`.

| run | status | key numbers |
|---|---|---|
| FO control `norm_fo_r10_k0.3_w1` (756 steps) | PASS | F1 5.6e-11, F2 1.8e-11, F3 3.9e-9, F4 5.0e-12, F5 7.9e-8, B1 2.5e-3, GMRES ≤ 108 mat-vecs and ≤ 1.0e-13 |
| FO control `si_fo_r10_k0.3_w1` (756 steps, default NEW RHS with F18 fix) | PASS | F1 5.6e-11, F3 3.9e-9, F4 2.0e-12. ω/\|Ω_e\| equal to NORM to 3e-15 |
| GC `norm_gc_r100_k0.3_w1_polon` (750 steps) | ERROR (exit 1 at step 716) | GMRES first not converged at step 22 (200 mat-vecs, residual 4e-12 rising to 1e-7). x–y non-uniformity of E grows exponentially by about 5 % per step: F5 exceeded at step 104, 1.7e6 relative at step 715. The production deposit then stops with `NonPositiveBstarPar` (v∥ = 5.7e-3) |

Mechanism (diagnostic runs, 120 steps, parameters edited in scratch copies only):

1. The same stiff case (ω_peΔt = 100, cΔt/h = 150) with **FO electrons** (no GC species) grows in
   the same way once GMRES exceeds 200 mat-vecs: 12 % per step.
   - **GC with polarization OFF:** also grows.
   - **GC at ε = 1e-3:** the same absolute non-uniform level as at ε = 2e-5, i.e. seeded by round-off
     and independent of the wave.
2. With `solver_max_iter = 1000`, GMRES converges in 500–880 mat-vecs and the exponential growth
   stops. The non-uniformity is then about 1e-7 (GC) or 4.7e-7 (FO) after 120 steps.
3. The non-uniformity jumps by 10⁴–10⁶ in the single step in which GMRES first resolves the
   non-uniform subspace: 4e-13 → 1e-9 in the FO r10 control, which still PASSes; 6e-13 → 1.5e-7 in
   FO r100. The reported residual is ≤ 1e-13 at that step.
   - Since ‖A⁻¹‖ ≤ 1 and ‖b‖ ≲ 500‖E‖, a true relative residual of 1e-13 cannot inject more than
     about 5e-11.
   - The reported (recursive) GMRES residual therefore underestimates the true residual in these
     solves (proposal finding F9).

Conclusion:

- In stiff cases the exponential growth is a property of the unpreconditioned, 200-iteration GMRES.
  It occurs identically without GC species, so it is not a defect of the Phase-1 GC coupling.
- F7, which parses the solver's own residual estimate, cannot detect the inaccuracy of point 3.
- GC E_z: in GC runs, max\|E_z\|/\|E⊥\| ≈ 50ε. E_z is x–y-uniform and scales as ε², i.e. a
  second-order non-k harmonic of large coefficient. It does not enter the k-mode criteria.

### 13.3 p1int campaign 20261128T044704Z

The p1int campaign was stopped during its build stage (0 runs), because the lead released the final
source p1R1 (`ABORTED.txt` in that directory).

### 13.4 Solver tolerance

The lead advised setting τ from the conditioning (GCV-05: stalls at 1e-14–4e-13). This advice
arrived after the first runs. τ = 1e-13 and `solver_max_iter = 200` had been frozen in section 5
before the first run, and they are **not** changed: a change now would be a post-hoc loosening of
F7.

In this test the failures come from the 200-iteration budget. GMRES reached ≤ 1e-13 whenever it was
allowed to iterate (FO r10: ≤ 108 mat-vecs; r100 with 1000 iterations: ≤ 880).

A conditioning rule, e.g. τ = max(1e-13, 10 κ_A u) with κ_A ≈ 1 + 3(2θcΔt/h)² + ε⊥, and a matching
iteration budget are proposed for a separately declared future campaign, together with a
true-residual check (GCV-11).

### 13.5 Formal campaign on the final source p1R1: `test_output/gc_pic/GCV-06/20261128T045234Z/`

- **Build and tree.** The tree is a copy of `scratchpad/trees/p1R1`. All 10 hashes of
  `phase1R1_source_hashes.txt` were verified. The NORM and SI builds succeeded, the oracle
  validation PASSed, and 58 np-1 jobs plus 4 np-4 jobs were queued.
- **Predecessor.** GCV-05 (20261128T041628Z) is not PASS in either unit mode, so the formal status
  is **SKIPPED / NOT QUALIFIED** whatever the measured outcome.
- **Interim tally** at the time of writing (31 of 62 runs; the campaign was still running):

| group | PASS | FAIL | ERROR |
|---|---|---|---|
| acceptance | 3 | 16 | 2 |
| FO control | 2 | 2 | 0 |
| supplementary | 4 | 5 | 0 |

**PASS runs (all ω_pe/\|Ω_e\| = 10):**

- GC r10 k0.1 w1 and r10 k0.3 w1: F1 ≤ 6.5e-12, F3 ≤ 4.3e-10, F4 1.7e-11, B1 3.2e-3;
- the pol ON E-only run: S1 and S2 at 5e-10;
- GC w0.01 and w0.1 (supplementary);
- FO r10 k0.3 w1 in NORM and SI.

**FAIL and ERROR runs.**

- **Solver-limited (cΔt/h ≳ 50).** In every stiff run F7 (GMRES at the 200 cap) fails first. Some
  then fail F5 and blow up: they FAIL F6 on plane membership, or stop as ERROR through the
  production `NonPositiveBstarPar` check.
- **r100 at small Δt.** The residual floor (2e-12, 6e-13) gives F7 alone. All physics metrics pass
  there (F1 ≤ 1.4e-9, F3 ≤ 1.2e-8).
- **w100 cases.** F3 = 1.3–1.4e-6 > 1e-6. L1 shows that this is O(ε²) nonlinearity:
  - r100/k0.3/w100: P(1e-3) = 3.5e-3 and P(5e-4) = 8.5e-4, ratio 0.24;
  - the extrapolation to ε = 2e-5 gives 1.4e-6, as measured.

  The a-priori F3 budget of section 7 omitted the nonlinear term. This is a test-design error,
  recorded here; the threshold is not changed.
- **Diagnosis** of F6, the v∥ coupling and the ω sign: `diagnostics/README.md` of the campaign.
  F6 is a consequence of the solver-limited blow-up, with no particle loss; v∥ and E_z are second
  order; ω_meas < 0 is an artefact of the corrupted tail.

**Required follow-up (not done here):**

- a declared campaign with a preconditioned solver or a conditioning-based τ and iteration budget;
- a true-residual check (GCV-11);
- a smaller production amplitude (ε ≤ 5e-6) for the w ≥ 10 purity criterion.

These changes must be declared before that campaign runs.

## 14. Addendum — definition v3, declared 2026-11-28 before any v3 run (sections 1–13 unchanged)

### 14.1 Status and scope of v3

- **Why.** The v2 campaign (§13.5) was solver-limited: unpreconditioned GMRES at its 200-iteration cap
  left x–y-non-uniform residuals that grew, and the F3 budget of §7 omitted an O(ε²) term (F3 =
  1.3–1.4e-6 at |Ω_e|Δt = 100). The approved Phase-1b plan (`src/pic/gyro/PHASE1B_SOLVER_DESIGN.md`,
  row GCV-06 v3) adds production solver features and asks for this re-run.
- **What changes** (and nothing else):
  1. the production solver configuration (§14.2);
  2. the GMRES tolerance, now from an a-priori conditioning rule (§14.3);
  3. the fixture amplitude for |Ω_e|Δt ≥ 10 (§14.4);
  4. the a-priori bounds now include the O(ε²) term (§14.5);
  5. F7 is evaluated from the true residual of the production solver report (§14.6);
  6. a long-run growth diagnostic G1 is added, ungated (§14.7).
- **Unchanged.** Every threshold of §8 (`THR` in `oracle/gcv06_oracle.py`) stays the same. So do the
  support rule (bound ≤ threshold/10, else ERROR), the criteria F1–F7, B1, S1–S3 and L1, the case grid
  (apart from the amplitude), the step counts, the oracles A and B, and the status rules of §9.
- **Selection.** `GCV06_DEFINITION=v3` (run script) or `--definition v3` (oracle, summary). v2 stays
  the default, and its outputs are byte-identical to the frozen version (checked for `list-cases` and
  `make-case`). The checker takes the definition from `oracle.json`.
- **Not used to set anything here:** any v3 result. The inputs are the v2 campaign
  `20261128T045234Z` (prior evidence), the oracle, and the production source as read.

### 14.2 Solver configuration (production API of Phase 1b)

| setting | v3 value | why |
|---|---|---|
| `Preconditioner` | `BlockJacobiMass` (right) | prescribed by the Phase-1b design for GCV-06 v3 |
| `MaxIterPerCall` | 1000 | §14.8 |
| `MaxRestarts` | 3 (iterative refinement, so at most 4000 GMRES iterations per step) | §14.8 |
| `ResidualPolicy` | `Error` | a solve with true ρ > τ after all restarts exits, so the run is ERROR (§9: non-zero exit) |
| `Tol` | τ_v3 of the case (§14.3) | — |
| `EFieldTol`, `EFieldIter` | τ_v3, 1000 (same values) | — |

- The driver sets these through the production settings object and reads them back into
  `gcv06_code_manifest.txt` (`solver_definition`, `solver_settings_*`). The checker compares them with
  `oracle.json` → `solver_declared`; a mismatch is an ERROR.
- After each `PIC::TimeStep()` the driver writes the production solver report to
  `gcv06_solver.dat`: true ρ = ‖b − Ax‖₂/‖b‖₂, the number of GMRES calls, the total iterations, the
  status, and the solver's own residual estimate.
- **Guard.** The code that names the API sits in one adapter block of `main.cpp`. It is compiled only
  with `-D_GCV06_SOLVER_V3_API_`, which the run script adds when `src/pic/pic.h` provides
  `LinearSolverSettings` and `LinearSolverReport`.
  - If the API is absent, every v3 run is **SKIPPED** (capability missing).
  - A v3 parameter file given to a driver built without the API exits, so the run is ERROR.
  - The adapter is written against the design's names. If the integrated API names differ, only the
    adapter is adapted; the change is recorded in §15 before the first v3 run.

### 14.3 Tolerance rule (a priori, from the conditioning)

- **Conditioning of the k-mode operator.** The oracle computes κ(L_k) = σ_max/σ_min of the 2×2
  k-mode operator.
  - It equals 1 to 1e-12 in every case (self-test V11). The reason: L_k = αI + βJ₂ is normal with
    eigenvalues α ± iβ of equal modulus, by the circular symmetry of the k ∥ B0 problem.
  - κ(L_k) therefore puts no limit on the attainable residual, and v3 uses the conditioning of the
    k-mode **solve** instead.
- **Residual floor.** The computed residual fl(b − Ax) has the error bound
  |δr_i| ≤ γ_{m+1}(|b_i| + Σ_j |a_ij||x_j|), with m = 81 non-zeros per row (`_PIC_STENCIL_NUMBER_`)
  and γ_n = nu/(1 − nu), u = 2⁻⁵³.
  - Fixed-precision iterative refinement reaches a residual of this order, but not below it.
  - For any k-mode solution x: ‖|A||x|‖/‖b‖ ≤ κ_k = c_abs/σ_min(L_k).
  - c_abs = 1 + 6θ²Δt²c_E/h² + Σ_s |R_s|_⊥ bounds the absolute column sums of the field matrix over
    the x, y unknowns:
    - the curl-curl term: h² × the absolute column sum of |k̃|²I − k̃k̃ᵀ, which equals 4 (diagonal) + 1
      (mixed) + 1 (z row). The stencils were read from `InitDiscritizationStencil`.
    - the mass terms: the absolute row sums of the CIC weight products equal their k = 0 value, 1.
  - Self-test V10 checks c_abs ≥ σ_max of the perpendicular columns on the whole 8×8×32 grid.
  - V9 checks that the full-grid symbol reproduces oracle A's L_k to 1e-12.
- **Rule:**

  ```
  τ_v3 = max(τ0, c_IR · γ_{82} · (1 + κ_k)),   τ0 = 1e-13 (the §5 value; τ is never below it),
  c_IR = 2,   γ_{82} = 9.10e-15
  ```

- **Values** (NORM and SI identical; `oracle/predictions.json` → `solver_v3`):

| cases | κ_k | τ_v3 |
|---|---|---|
| all w0.01, w0.1; r10 and r100 k0.1 and k0.3 at w1 (pol ON) | 1.0–4.4 | 1.00e-13 |
| r10 k0.3 w1 pol OFF (eig, E-only) | 8.06 | 1.65e-13 |
| r10 and r100 k0.1 w10 | 8.77 | 1.78e-13 |
| r10 and r100 k0.3 w10 | 60.0 | 1.11e-12 |
| r10 and r100 k0.1 w100 | 69.6 | 1.29e-12 |
| r10 and r100 k0.3 w100 (including the linearity pair) | 151.2 | 2.77e-12 |
| FO r10 k0.3 w1 / FO r100 k0.1 w10 | 15.2 / 9.07 | 2.94e-13 / 1.83e-13 |

- τ is a solver-configuration parameter. F7 measures the true residual against it.
- Every τ-dependent a-priori bound is recomputed with τ_v3 and must still be ≤ threshold/10 (§14.5).
  So a larger τ can never pass silently: it either stays inside the frozen error budget, or the run
  is an ERROR.

### 14.4 Fixture change: the production amplitude

- **New values.** ε_v3 = 5e-6 where |Ω_e|Δt ≥ 10. This covers:
  - the main cases at w10 and w100;
  - the FO control r100 k0.1 w10;
  - the np-4 repeats at w100.

  Elsewhere ε_v3 = 2e-5 (unchanged).
- **Unchanged.** The linearity runs (1e-3, 5e-4 at r100 k0.3 w1 and w100) and L1.
- **Case ids** carry the amplitude (`…_a5e-06`). F4 and the bound check apply to the runs at the
  production amplitude ε_v3(|Ω_e|Δt).

### 14.5 A-priori bounds with the O(ε²) term (derivation and margins)

**Law (v2 evidence).** Let d_n = ‖X_n − λ_Aⁿ X_0‖_W/‖X_0‖_W, so that F3 = max_n d_n.

- At fixed n, d_n ∝ ε². d_n/ε² collapses to 1 % across ε = 2e-5, 5e-4 and 1e-3:
  - at r100 k0.3 w100: 1452, 1456 and 1470 at n = 150;
  - at r100 k0.3 w1: 22.4 at n = 100 for all three amplitudes.
- Two behaviours occur:
  - **secular growth**, d_n ∝ n^p with p → 3 from below at |Ω_e|Δt ≥ 10. The local exponents on clean
    windows (n ≥ 40) are all ≤ 3.11;
  - a **bounded oscillation** at |Ω_e|Δt ≤ 1.
- At |Ω_e|Δt ≥ 10, d_N is independent of ω_pe/|Ω_e| to ≤ 2.3 %.

So, at the declared N of each case:

```
F3_nl = C2 ε²,   F1_nl = 3 F3_nl/(N |ω_AΔt|)   (least-squares slope of a phase error bounded by F3_nl)
```

**C2 per class** is computed by `oracle/gcv06_v3_nonlinear.py` from the v2 runs at ε = 2e-5 (output
`oracle/gcv06_v3_nonlinear.out.json`, SHA-256 `30addb61…`; self-test V13 checks the table against it). The evidence hierarchy per class (model,
polarization, ω_pe/|Ω_e|, k d_e, |Ω_e|Δt) is:

1. **Reproduced:** at least 2 completed runs (NORM, SI, np 1, np 4) agree within 5 %. Their solver
   histories differ, so the agreement bounds the solver contribution. C2 = max F3/ε² of these runs.
2. **Intact:** otherwise, a run whose x–y non-uniformity never exceeded 1e-6.
3. **Extrapolated:** otherwise, from the longest clean window, with the running envelope D(n):
   C2 = D(n_c)(N/n_c)^(q + 0.2)/ε², where q is the envelope exponent on [n_c/2, n_c].
4. **Pooled:** at |Ω_e|Δt ≥ 10, the maximum over ω_pe/|Ω_e| of the class values.

Values are rounded up and hard-coded as `NONLINEAR_C2_V3`:

| class | C2 | rule |
|---|---|---|
| GC k0.3 w100 (r10, r100) | 3400 | reproduced (4 runs, 1.36e-6 at ε = 2e-5) |
| GC k0.1 w100 (r10, r100) | 3150 | reproduced |
| GC k0.3 w10 (r10, r100) | 201 | reproduced (r10 196, r100 201, pooled) |
| GC k0.1 w10 (r10, r100) | 75.0 | extrapolated (r10, n_c = 302, p = 2.88), pooled |
| FO r100 k0.1 w10 | 88.3 | extrapolated (n_c = 208, p = 2.99) |
| GC r100 k0.3 w1 / r100 k0.1 w1 | 36.5 / 10.2 | extrapolated (n_c = 280, p = 0.21) / reproduced |
| GC r10 k0.3 w1 / r10 k0.1 w1 / pol OFF r10 k0.3 w1 | 5.77 / 1.08 / 9.06 | reproduced |
| FO r10 k0.3 w1 | 9.83 | reproduced |
| supplementary w0.01, w0.1 | 1.03–29.1 | reproduced |

**Bounds (v3).** e1 is as in §7, with τ_v3.

```
F1 = e1/|ω_AΔt| + roundoff_B/(N|ω_AΔt|) + F1_nl
F3 = N e1 + roundoff_B + C2 ε²
F4 = 2(N e1 + roundoff_B) + 10 ε²     (10ε² checked against v2: measured F4 ≤ 8.3 ε²)
```

**Support rule unchanged:** each bound must be ≤ threshold/10.

| case group (production amplitude) | F3 bound | F3 margin to thr/10 (to thr) | F4 bound | F4 margin | F1 margin |
|---|---|---|---|---|---|
| k0.3 w100, ε = 5e-6 | 8.97e-8 (C2ε² = 8.50e-8) | 1.12 (11.1) | 9.60e-9 | 1.04 | 2.1e4 |
| k0.1 w100, ε = 5e-6 | 7.92e-8 (7.88e-8) | 1.26 (12.6) | 1.13e-9 | 8.8 | 8.1e3 |
| k0.3 w10, ε = 5e-6 | 5.42e-9 | 18.4 | 1.04e-9 | 9.6 | 1.0e5 |
| k0.1 w10 and FO w10, ε = 5e-6 | 2.4e-9 / 2.8e-9 | 41 / 36 | 1.34e-9 | 7.5 | ≥ 8.8e4 |
| every w ≤ 1 case, ε = 2e-5 | ≤ 1.48e-8 | ≥ 6.8 | ≤ 4.70e-9 | ≥ 2.1 | ≥ 84 |

- **Why ε ≤ 5e-6.** At the v2 amplitude the k0.3 w100 term alone is 3400 × 4e-10 = 1.36e-6. That is
  above the threshold, and it is the v2 FAIL. At 5e-6 it is 8.5e-8, which meets the support rule
  with margin 1.12.
- **Undecidable at double precision (lead request of 2026-11-28).** Under this a-priori budget **no**
  acceptance, FO-control or supplementary case is undecidable: every bound is ≤ threshold/10.
  - The linearity runs (ε = 1e-3, 5e-4) are not supported for F1–F5. Those criteria are
    information-only by §8 and do not enter the gate; L1 does.
  - Nothing is excluded from the gate.

### 14.6 F7 in v3

- F7 is evaluated from `gcv06_solver.dat`:
  - exactly one report per step 1…N, otherwise ERROR;
  - every status must be 0 and every true ρ ≤ τ_v3.
- With `ResidualPolicy Error`, a violation normally ends the run first, so the run is ERROR. F7 is
  then a cross-check.
- The stdout `After nMatVec` lines (one per GMRES call, so ≥ N) are information, together with the
  ratio of the true to the reported residual (finding F9).

### 14.7 Long-run growth check: diagnostic G1, not gated

**Definition** (per run, for E, B, the ion velocity and the FO electron velocity; series =
`gcv06_diag.dat` columns 13–16 relative to the mode amplitude):

- the least-squares slope of ln(s_n) per step over the second half of the run, and the e-folds it
  implies;
- the ratio max(second half)/max(first half);
- the final and the maximum value.

**Why it is not a criterion.**

- Every linear mode of the energy-conserving scheme has |λ| = 1, so converged solves predict at most
  linear accumulation. But no a-priori threshold separates "growth above round-off" from admissible
  accumulation:
  - the worst-case per-step injection into the x–y-non-uniform modes is τ‖b‖/σ_min(A) ≤
    τ‖L_k‖|ΔE|, using σ_min(A) ≥ 1 because the Hermitian part of A is ≥ I;
  - this exceeds the k-mode bound by ‖L_k‖ (up to 2.3e6). The resulting bound
    (`oracle.json` → `nonuniform_injection_worst_case_per_step`, up to 6.3e-6 per step at r100 k0.3
    w100) is far above the F5 threshold;
  - the O(ε h) distortion of the x–y lattice, which couples the k mode to non-uniform modes, is not
    modelled.
- F5 (≤ 1e-6, unchanged) remains the gate for x–y uniformity. G1 is reported in `result.json` and
  `summary.json` and never changes a status.

### 14.8 Iteration budget (a-priori model, information)

**Model.** `oracle/gcv06_v3_gmres_model.py` runs right-preconditioned GMRES with iterative
refinement, as declared, on the exact block-circulant full-grid symbol at t = 0.

- The RHS is complex white noise over all modes: the worst case, with round-off-level non-uniform
  content to be resolved completely.
- The production RHS is the k mode plus small non-uniform content. Real counts are lower as long as
  that content stays below τ‖b‖ (v2: 12–16 matvecs per solve in the first steps of the stiff cases,
  about 100 at r10 w1).

**Model results with the declared budget (1000 per call, 3 restarts; NORM,
`oracle/gcv06_v3_gmres_model.out.txt`):**

| case | white-noise RHS: matvecs (restarts used) or final true ρ |
|---|---|
| GC r10 k0.1 w1 / r10 k0.3 w1 | 217 / 566 |
| FO r10 k0.3 w1 | 361 |
| GC r100 k0.1 w1 / r100 k0.3 w0.1 / r100 k0.3 w1 | 1753 (1) / 2000 (1) / 3000 (2) |
| GC pol OFF r10 k0.3 w1 | not converged in 4000: 4.3e-13 against τ = 1.65e-13 |
| GC r10 k0.1 w10 / FO r100 k0.1 w10 | not converged: 6.1e-6 / 1.1e-7 |
| GC r10 k0.3 w10 / r10 k0.1 w100 / r100 k0.3 w100 | not converged: 8.5e-3 / 9.7e-2 / 7.8e-1 |

- **Choice of budget.** With 500 per call and 4 restarts, r100 k0.3 w1 does not converge
  (1.75e-12 after 2500), hence 1000 per call. Even for a white-noise RHS, the declared budget covers
  every modelled w ≤ 1 pol-ON GC case (r10 and r100 with k0.1 and k0.3 at w1, and r100 k0.3 w0.1)
  and the FO r10 control. Its 4000 iterations are 4.5× the largest count measured in v2 with
  converged solves (880, r100 k0.3 w1).
- **Preconditioner.** BlockJacobiMass does not help on this fixture. The quiet-start lattice (1 ppc
  in x and y, offsets 0.35–0.7) makes the mass symbol nearly vanish at the x/y Nyquist modes, so
  P = I + M_self over-weights them:
  - min |eig(AP⁻¹)| goes down to 1.6e-3 at r100 and at |Ω_e|Δt ≥ 10 (4.9e-2 at r10 w1);
  - unpreconditioned white-noise counts: 285 at r10 k0.3 w1 (566 with P), 3000 at r100 k0.3 w1 (the
    same as with P).
- **At-risk list.** These cases remain in the gate; this is not an exclusion. They may end as
  ResidualPolicy ERROR if the non-uniform RHS content grows above τ_v3‖b‖:
  - all |Ω_e|Δt ≥ 10 runs: the main w10 and w100 runs, FO r100 k0.1 w10, the linearity w100 runs and
    the np-4 w100 repeats;
  - GC pol OFF r10 k0.3 w1 (eig and E-only).

### 14.9 Predecessor rule (updated per the user decision of 2026-11-28, relayed by the lead)

- The formal status equals the measured status only if the **GCV-05 gate** (v3, same unit mode, same
  source) is PASS. The gate scope is the user decision of 2026-11-28: C1–C3 in full, plus at C4 the
  GCV-03 consistency and every C4 criterion decidable at double precision.
- It is the gate status, not every GCV-05 run, that counts.
- Otherwise the formal status is **SKIPPED / NOT QUALIFIED**, and the measured status is reported.
- The recorded value goes into `provenance/predecessors.json` as `GCV-05_NORM` and `GCV-05_SI`.

### 14.10 A-priori expectations (not criteria)

- **Frequency and purity.** F1 is of order 1e-11 to 1e-8 (v2 measured ≤ 6e-9 wherever the k mode was
  not corrupted), and F3 is close to its nonlinear part:
  - about 8.5e-8 (k0.3 w100) and 7.9e-8 (k0.1 w100), from the ε² law;
  - ≤ 1.5e-8 elsewhere.
- **Energy.** F4 is about 8ε² plus the solver term.
- **x–y uniformity.** If the absolute non-uniform level is independent of the amplitude (§13.2),
  the relative F5 at ε = 5e-6 is 4× its value at 2e-5. This is a FAIL risk, not a design change.

### 14.11 Files of v3

| file | change |
|---|---|
| `oracle/gcv06_oracle.py` | `--definition`; V3 constants; τ rule; full-grid symbol; bounds with the nonlinear term; self-tests V9–V13; case set `np4` |
| `oracle/gcv06_check.py` | v3 path: manifest solver checks, F7 from the solver report, G1, production amplitude |
| `oracle/gcv06_summary.py` | `--definition`; v3 case table; G1 and residual information |
| `oracle/gcv06_v3_nonlinear.py`, `.out.json`, `.out.txt` | new: the C2 derivation from v2 and its output |
| `oracle/gcv06_v3_gmres_model.py`, `.out.txt` | new: the budget model and its output |
| `run_gcv06.sh` | `GCV06_DEFINITION`; solver-API capability check (SKIPPED) and compile switch; mpirun stdin from `/dev/null` (the resume issue) |
| `main.cpp` | guarded API adapter; `gcv06_solver.dat`; manifest keys |

- v2 behaviour is unchanged.
- The SHA-256 of every file at the freeze is in `V3_FREEZE_SHA256.txt`.

### 14.12 Amendment — v3 primary and v3b secondary solver configurations (declared 2026-11-28, before any v3 run)

**Status.** No v3 or v3b run had been made when this amendment was written. It changes only the
preconditioner of the gated configuration. It supersedes the `Preconditioner` row of the §14.2
table for v3; everything else in §14 stands.

**Basis: the pre-run model of §14.8, not results.** The GMRES model of §14.8 shows that
BlockJacobiMass does not help on this fixture.

- With P it needs 566 iterations at r10 k0.3 w1, against 285 without.
- It does not converge for the pol-OFF case, while the unpreconditioned solve does (table below).
- This agrees with the roadmap replica: a point-block preconditioner does not help where curl-curl
  dominates (`PHASES_2_5_ROADMAP.md` §3c, D9).

The lead instructed this re-declaration on 2026-11-28, before any run.

**Configurations:**

| | v3 primary (gated) | v3b secondary (reported, not gated) |
|---|---|---|
| `Preconditioner` | **None** | BlockJacobiMass (exactly as frozen in §14.2) |
| `MaxIterPerCall`, `MaxRestarts` (iterative refinement) | 1000, 3 | 1000, 3 |
| `ResidualPolicy` | Error | Error |
| τ_v3 rule, amplitudes, bounds and support rule, thresholds, F7 (true residual), G1, predecessor rule (§14.9) | §14, unchanged | §14, unchanged |
| cases | the full §6 table with the §14.4 amplitudes (58 np-1 runs + 4 np-4 runs) | declared subset: NORM only, np 1, the production-amplitude acceptance cases. That is the 12 main runs, the pol-OFF eigenmode run and the 2 E-only runs, 15 runs in total (`--set v3b_subset`). Not in v3b: SI, the FO controls, the linearity pairs (L1), the supplementary set, np 4 |
| selection | `GCV06_DEFINITION=v3` | `GCV06_DEFINITION=v3b` (own campaign directory) |
| verdict | measured and formal status as in §9 and §14.9 | `summary.json` marks it `NOT GATED`. Its per-run statuses (same checker) are reported next to v3 and never enter the GCV-06 verdict |

**Pre-run model for the primary configuration** (`oracle/gcv06_v3_gmres_model.py --no-precond`,
declared τ_v3 and budget, white-noise RHS, NORM; output in `oracle/gcv06_v3_gmres_model.out.txt`):

| case | Preconditioner None | BlockJacobiMass (§14.8) |
|---|---|---|
| GC r10 k0.1 w1 / r10 k0.3 w1 | 236 / 285 | 217 / 566 |
| FO r10 k0.3 w1 | 231 | 361 |
| GC r100 k0.1 w1 / r100 k0.3 w0.1 / r100 k0.3 w1 | 2000 (1) / 2000 (1) / 3000 (2) | 1753 (1) / 2000 (1) / 3000 (2) |
| GC pol OFF r10 k0.3 w1 | 399 | not converged (4.3e-13) |
| GC r10 k0.1 w10 | 2000 (1) | not converged (6.1e-6) |
| GC r10 k0.3 w10 | 4000 (3), converged at 1.1e-13 | not converged (8.5e-3) |
| FO r100 k0.1 w10 | not converged (7.4e-5) | not converged (1.1e-7) |
| GC r10 k0.1 w100 | not converged (2.3e-3) | not converged (9.7e-2) |
| GC r100 k0.3 w100 | not converged (1.1e-1) | not converged (7.8e-1) |

**At-risk list for v3 primary.** These cases remain in the gate; this is not an exclusion. With a
white-noise RHS they do not converge within the budget, so they may end as ResidualPolicy ERROR if
their non-uniform RHS content grows above τ_v3‖b‖:

- every |Ω_e|Δt = 100 run: the main k0.1 and k0.3 runs at r10 and r100, the linearity w100 pair
  and the np-4 w100 repeats. The model shows 2.3e-3 (r10 k0.1) and 1.1e-1 (r100 k0.3);
- FO r100 k0.1 w10 (model 7.4e-5). This is the FO control, so an ERROR here makes the measured status
  ERROR by §9;
- GC r10 k0.3 w10: the model converges only at the last of the 4000 iterations;
- GC r100 k0.1 w10 and r100 k0.3 w10: not modelled, and listed by similarity.

Only GC r10 k0.1 w10 (2000 iterations) is modelled as converging at |Ω_e|Δt ≥ 10. At |Ω_e|Δt ≤ 1
every modelled case converges without the preconditioner, including pol OFF (399). The §14.8
at-risk entry for pol OFF applies to v3b only.

- **Classification.** A run stopped by `ResidualPolicy Error` is **ERROR**, not FAIL: the solver did
  not reach the declared τ within the declared budget, so no criterion was evaluated on a converged
  state. This is the expected classification for the at-risk cases, and it makes the measured
  campaign status ERROR (§9).
- **No exclusions.** Excluding any case from the gate needs the user's decision and is not made here.
- **Phase 3.** A multigrid-class preconditioner for the curl-curl-dominated regime (cΔt/h ≫ 1) is
  Phase-3 work (`PHASES_2_5_ROADMAP.md` §3c, decision D9). Candidates there are geometric multigrid
  or an auxiliary-space H(curl) method, after a literature check. It is not part of Phase 1b or of
  this test.

**Files.**

- `oracle/gcv06_oracle.py`: v3 `Preconditioner None`; `V3B`, definition `v3b`, set `v3b_subset`;
  V12 per variant.
- `oracle/gcv06_check.py`: v3b handled like v3.
- `oracle/gcv06_summary.py`: v3b `NOT GATED`.
- `run_gcv06.sh`: `v3b`, with its default set.
- `oracle/gcv06_v3_gmres_model.out.txt`: the unpreconditioned rows added.
- `main.cpp` is unchanged: it accepts both preconditioners.
- `V3_FREEZE_SHA256.txt` is refreshed. The §14 record of 09:23:15Z is kept below it as superseded.
- The v2 outputs are still byte-identical. Oracle self-validation passes for v3 and for v3b
  (V1–V13).

### 14.13 Gate scope of v3 (user decision 2026-11-28, relayed by the lead; declared before any v3 run)

This is the same treatment as GCV-05 C4. All thresholds, amplitudes, the τ_v3 rule, the support rule
and the predecessor rule (§14.9) are unchanged.

1. **All cases run.** The full v3 table of §14.12 is run: 58 np-1 runs and 4 np-4 runs.
2. **Exclusion.**
   - A run stopped by the production `ResidualPolicy Error` exit (non-convergence) is **ERROR**,
     classified *"not decidable without a Phase-3 preconditioner"*, and is **excluded** from the Phase-1
     gate.
   - The stop is recognised only from the production exit message (`NONCONVERGENCE_EXIT_REGEX` in
     `oracle/gcv06_check.py`). The exact message of the integrated solver is recorded in §15 before the
     first run.
   - Any other non-zero exit stays an ordinary ERROR inside the gate and is never excluded. This covers
     a crash, `NonPositiveBstarPar`, a manifest mismatch, an unsupported bound, or a missing output.
   - Each exclusion records the run ID, the step (the first step without a solver-report row), the true
     residual at the stop (taken from the production message) and the message. These are in
     `result.json` → `nonconvergence_stop` and in `summary.json` → `gate_v3.excluded_nonconverged`.
3. **The gate** is every acceptance run and FO-control run that is not excluded. Every criterion of §8
   applicable to these runs must PASS. L1 counts for each pair whose two runs are both in the gate; a
   pair with an excluded run is excluded with it. The supplementary runs stay outside the gate (§6.3).
4. **Minimum coverage.** If any item below is not met, the gate is **ERROR**, not PASS.
   - Every |Ω_e|Δt ≤ 1 acceptance run must be in the gate: per unit, the 4 main w1 runs, the pol-OFF
     eigenmode run, the 2 E-only runs and the linearity w1 pair; plus the 2 np-4 repeats of r100 k0.3
     w1. That is 20 runs in total.
   - The FO controls whose solves converge are in the gate and must PASS.
   - In addition, at least one FO control must be in the gate. This is my reading of §6.2/§9: the GC
     results are interpreted against the FO-validated oracle chain.
5. **Status fields in `summary.json`:**
   - `measured_status` is the gate status;
   - `all_runs_status` is the §9 rule over all runs, for information;
   - the formal status equals the gate status only if the GCV-05 gate (under its own scope) is PASS;
     otherwise it is SKIPPED / NOT QUALIFIED;
   - v3b reports the same classification and stays NOT GATED.
6. **Scope of a PASS.** A gate PASS is a local/supporting verification of the Phase-1 coupling for the
   converged runs only. The excluded runs are **NOT VERIFIED**: they are not decidable without a
   Phase-3 preconditioner (`PHASES_2_5_ROADMAP.md` §3c).
7. **At-risk set, declared now (from §14.12).** If these runs stop by non-convergence they are
   excluded under item 2. None of them is required by item 4, except through the FO-control reading.
   - every |Ω_e|Δt = 100 run: main k0.1 and k0.3 at r10 and r100 in NORM and SI (8), the linearity w100
     pairs (4) and the np-4 w100 repeats (2);
   - GC r10 k0.3 w10 and GC r100 k0.1 w10, r100 k0.3 w10 in NORM and SI (6);
   - the FO control r100 k0.1 w10 in NORM and SI (2). If both FO controls r10 k0.3 w1 converge, the
     extra requirement of item 4 is met without these;
   - not at risk by the model: every |Ω_e|Δt ≤ 1 run, and GC r10 k0.1 w10.

The freeze record `V3_FREEZE_SHA256.txt` is refreshed. The earlier lists are kept in it as superseded.

## 15. Integration record — Phase-1b API mapping (2026-11-28, before the first v3 run; not a definition change)

- **Tree.** `scratchpad/trees/p1b`, integrated by the lead. All 11 hashes of
  `scratchpad/phase1b_source_hashes.txt` were verified. It was copied to
  `scratchpad/trees/gcv06v3_p1b` for the build.
- **Adapter mapping** (`main.cpp` → `SolverAPI`; names from `src/pic/pic.h` and
  `src/pic/ecsim/README.md` §5):

| §14 name | integrated API |
|---|---|
| `LinearSolverSettings.Tol / MaxIterPerCall / MaxRestarts` | the same fields. Values > 0 are used as given, and the read-back uses `EffectiveTol()` and `EffectiveMaxIterPerCall()` |
| `Preconditioner` None / BlockJacobiMass | `LinearSolverPreconditioner::None / ::BlockJacobiMass`; the read-back uses `LinearSolverPreconditionerName()` |
| `ResidualPolicy` Error | `LinearSolverResidualPolicy::Error`; the read-back uses `LinearSolverResidualPolicyName()` |
| report: true ρ, calls, iterations, status | `LinearSolverReport.RelativeResidual`, `.nGmresCalls`, `.nGmresIterations`, `.Status`. The status is written as 0 Converged, 1 NotConverged, 2 NonFinite, 3 NotRun |

- **`gcv06_solver.dat` columns.**
  - Column 6 is the true ρ after the first GMRES call (`RelativeResidualFirstCall`). The report does
    not carry the GMRES estimate.
  - Columns 7–9 are `nCallsAtIterationCap`, `RhsNorm` and `iSolve`.
  - The F9 comparison (true residual against the GMRES estimate) uses the stdout lines of single-call
    steps; it is information only.
- **Restart semantics of the integrated solver.** A restart targets the absolute residual Tol·‖b‖
  (inner tolerance Tol·‖b‖/‖r‖). The model of §14.8 used Tol·‖r‖ per call, a stricter target. The
  model's numbers are information only, so no declared value changes.
- **Non-convergence stop message.** It is printed by `SolveFieldLinearSystem` and recognised by
  `NONCONVERGENCE_EXIT_REGEX`:
  `exit: line=…, file=…, message=ECSIM linear solve <iSolve>: NotConverged, true relative residual <ρ> (Tol <τ>) after …`.
  - The exclusion of §14.13 applies to **NotConverged** only.
  - A `NonFinite` stop (NaN or ∞ in b, A or x) is a non-finite state, not a convergence limit. It
    stays an ordinary ERROR inside the gate. This is the conservative reading of §14.13.
- **Freeze.** `V3_FREEZE_SHA256.txt` is refreshed. The earlier lists are kept in it as superseded.

## 16. Addendum — results of the v3 and v3b campaigns, 2026-11-28 (sections 1–15 unchanged)

### 16.1 Campaign setup

- **v3 (primary, gated):** `test_output/gc_pic/GCV-06/20261128T094702Z/`.
- **v3b (secondary, not gated):** `test_output/gc_pic/GCV-06/20261128T095627Z/`.
- **Tree.** A copy of p1b (11 hashes verified), with `-D_GCV06_SOLVER_V3_API_`.
- **Binaries.** NORM `dbb5be40…`, identical in v3 and v3b; SI `860e2d95…`.
- **Test files** equal the 09:41:51Z freeze (`provenance/test_files_sha256.txt`).
- **Predecessor.** The GCV-05 Phase-1 gate is PASS (168/168,
  `GCV-05/20261128T094211Z/summary.json` → `phase1_gate`). It was relayed by the lead during the run
  and recorded in `provenance/predecessors.json`. `summary.json` was regenerated with it; the
  campaign's own summary is kept (`SUMMARY_NOTE.txt`).

### 16.2 v3 — status per §14.13

- **Gate FAIL, formal FAIL.** 30 gate members: 26 PASS and 4 FAIL. 16 runs excluded. Minimum
  coverage is met: all 20 |Ω_e|Δt ≤ 1 acceptance runs and both FO controls r10 k0.3 w1 are in the
  gate. L1: 4/4 PASS (ratios 0.250, 0.250, 0.246, 0.246).
- **Counts.**
  - acceptance: PASS 24, FAIL 4, ERROR 14 (all excluded);
  - FO control: PASS 2, ERROR 2 (excluded);
  - supplementary: PASS 16 (not in the gate).
- **The 4 FAILs** all fail F5, the x–y uniformity criterion. Every solve converged in these runs, so
  they are not solver failures.
  - **r10 k0.1 w10 (NORM, SI): E non-uniformity 1.56e-6 and 1.46e-6.** This is the F5 risk at
    ε = 5e-6 declared in §14.10. All other criteria pass: F3 1.96e-9 against the a-priori bound
    2.42e-9, B1 2.3e-3.
  - **pol-OFF E-only (NORM, SI): ion-velocity non-uniformity 1.0e-5 and 9.5e-6**, with E at 7e-8 and
    B at 6.5e-7. v2 gave the same value, 1.1e-5, with a different solver. The initial state puts
    99.9 % of its energy into the spurious ≈99 Ω_e branch, so the ion k-mode velocity that F5 uses as
    its normaliser is small. S2 and S3 pass.
- **Exclusions** (ResidualPolicy Error, NotConverged; run, step at stop, true ρ against τ_v3):

| run | step | ρ at stop | τ_v3 |
|---|---|---|---|
| norm_gc_r100_k0.1_w10 | 47 | 2.74e-13 | 1.78e-13 |
| norm_gc_r100_k0.3_w10 | 18 | 1.20e-12 | 1.11e-12 |
| norm_gc_r10_k0.1_w100 | 15 | 1.32e-12 | 1.29e-12 |
| norm_gc_r10_k0.1_w100 (np 4) | 22 | 1.56e-12 | 1.29e-12 |
| norm_gc_r100_k0.1_w100 | 24 | 1.54e-12 | 1.29e-12 |
| norm_gc_r10_k0.3_w100 | 8 | 3.05e-12 | 2.77e-12 |
| norm_gc_r100_k0.3_w100 | 15 | 5.39e-12 | 2.77e-12 |
| norm_fo_r100_k0.1_w10 | 48 | 2.64e-13 | 1.83e-13 |
| si_gc_r100_k0.1_w10 | 113 | 2.19e-13 | 1.78e-13 |
| si_gc_r100_k0.3_w10 | 18 | 1.80e-12 | 1.11e-12 |
| si_gc_r10_k0.1_w100 | 20 | 1.37e-12 | 1.29e-12 |
| si_gc_r10_k0.1_w100 (np 4) | 34 | 1.31e-12 | 1.29e-12 |
| si_gc_r100_k0.1_w100 | 67 | 2.19e-12 | 1.29e-12 |
| si_gc_r10_k0.3_w100 | 11 | 2.85e-12 | 2.77e-12 |
| si_gc_r100_k0.3_w100 | 6 | 2.90e-12 | 2.77e-12 |
| si_fo_r100_k0.1_w10 | 132 | 1.83e-13 | 1.83e-13 |

  Each stopped run used 4 GMRES calls and 4000 iterations in the failing step. These are exactly the
  at-risk runs of §14.13 item 7, except GC r10 k0.3 w10, which converged in both units. Excluded runs
  are NOT VERIFIED.
- **Metrics over the 22 production-amplitude gate members:**
  - F1 ≤ 5.6e-11;
  - F3 ≤ 1.24e-8, and every value is below its a-priori bound (r10 k0.3 w10: 4.92e-9 against 5.42e-9;
    r100 k0.3 w1: 1.24e-8 against 1.48e-8);
  - F4 ≤ 3.0e-10;
  - B1 between 2.3e-3 and 3.2e-3;
  - S2 ≤ 5.2e-10;
  - F6 exact.
  - NORM and SI agree to ≤ 1.2e-13, np 1 and np 4 to ≤ 2.9e-14.
- **Solver.**
  - Every true ρ is ≤ τ_v3 (max ρ/τ = 0.99999).
  - Maximum iterations per step: about 100 at r10 w1, 600–650 at r100 w1, 950 at r10 k0.3 w10.
    Restarts were used in a few steps.
  - True residual against the GMRES estimate (single-call steps): ≤ 1.05.
- **G1 (diagnostic, not gated).** At the production amplitude, 0.26–0.68 e-folds of E non-uniformity
  over the second half of each run (ratio of second-half to first-half maxima 1.5–1.8): slow growth,
  no blow-up.
- **The O(ε²) law is confirmed.** The r100 k0.3 w100 linearity runs converged (55 iterations) and
  reproduce v2 (3.47e-3 and 8.54e-4). The r100 k0.3 w1 pair gives 3.09e-5 and 7.73e-6.

### 16.3 v3b (BlockJacobiMass; NORM subset; NOT GATED)

- **Reported status (not gated): FAIL.** Of the 15 runs, 6 PASS, 1 FAILs (pol-OFF E-only, F5 1.1e-5,
  as in v3) and 8 stopped by non-convergence.
- **Non-convergence stops:** every |Ω_e|Δt ≥ 10 run of the subset. That includes r10 k0.1 w10 (step
  176) and r10 k0.3 w10 (step 8), which converge without the preconditioner. The others stopped at
  steps 2–70.
- **Maximum iterations per step, BlockJacobiMass against None:**

| run | BlockJacobiMass | None |
|---|---|---|
| r10 k0.3 w1 | 222 | 101 |
| r100 k0.3 w1 | 847 | 623 |
| r100 k0.1 w1 | 376 | 650 |
| pol-OFF eigenmode | 1670 | 213 |

- **Conclusion.** BlockJacobiMass is the worse configuration on this fixture, except at r100 k0.1 w1,
  where it needs fewer iterations. This is consistent with the pre-run model of §14.8. The
  Phase-3 preconditioner remains the route for |Ω_e|Δt ≥ 10 (`PHASES_2_5_ROADMAP.md` §3c).

No threshold, amplitude or rule was changed after results were seen. `V3_FREEZE_SHA256.txt` records
the pre-run state of every file; this README differs from it only by this section.

## 17. Disposition (user decision 2026-11-28; sections 1–16 unchanged)

- Phase 1 is closed with the v3 result **FAIL** kept on record (`test_output/gc_pic/GCV-06/20261128T094702Z/`, §16).
- Lead diagnosis of the four F5 items: `src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` §16.3, from the preserved outputs, with no new runs:
  - r10 k0.1 w10: a round-off floor. The summed solver residual is about 12 % of it. This is a scale comparison, not a bound (corrected 2026-11-29 after the external review, proposal §16.3 and §18): the per-step solve errors have not been propagated through the coupled update;
  - pol-OFF E-only: the ion k-mode normaliser is 30–100× smaller than with polarization ON.
- The F5 redesign and the re-run are **GCV-06 v4 in Phase 3**: `src/pic/gyro/PHASES_2_5_ROADMAP.md` §3e; full plan in `src/pic/gyro/GCV06_V4_PLAN.md`. v4 will have:
  - an a-priori round-off-floor model and separately declared calibration runs on the Phase-3 source (zero-amplitude runs are only a structural check: at ε = 0 the fixture is exactly static);
  - a per-case amplitude window between the F5 and F3 bounds;
  - a-priori decidability, using the GCV-05 C4 precedent;
  - the Phase-3 preconditioner.
- Thresholds stay unchanged. The F5 form (decision D18) is settled before the v4 freeze.
- Until v4 passes, v3 is run as information in the regression of production changes (roadmap §7.2).

