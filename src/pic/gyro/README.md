# Guiding-centre (GC) particles in AMPS

This directory holds the guiding-centre movers (`gyro_mover.{h,cpp}`): the
explicit first-order movers and, for ECSIM, the implicit push
`Mover_ECSIM_Implicit` (§1.1). It also holds the shared implicit GC response
kernel (`gc_implicit_response.h`) and a field-local drift helper
(`drift_velocity.{h,cpp}`). The Phase-1 specification is `PHASE1_DESIGN.md`.

- **Design review.** `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md` covers GC electrons
  coupled to full-orbit ions through the implicit ECSIM field solver. Its
  findings F1–F14, the verification cards GCV-01…16 and the open decisions
  (§9) are referenced below.
- **Independent checks.** The analysis scripts behind that document, with
  their outputs and hashes, are in `proposal_checks/`.

The GC capability is **EXPERIMENTAL**. Its coupling to ECSIM is not verified
as a self-consistent plasma model (see §4).

## 1. Model

Each GC marker carries:

- the guiding-centre position X;
- the parallel velocity v∥ (`SetVParallel`);
- the magnetic moment μ = m v⊥²/(2|B|) (`SetMagneticMoment`);
- the drift `v_d` (`SetV_drift`).

The first-order (Northrop) equations implemented by
`PIC::GYROKINETIC::EvaluateRhsFromFields` are:

```
dX/dt    = v∥ b + v_E + v_∇B + v_c
v_E      = E × B / |B|²
v_∇B     = (μ/q) B × ∇|B| / |B|²
v_c      = (m v∥² / q) B × ((B·∇)B) / |B|⁴  = (m v∥²/(q|B|)) b × κ
m dv∥/dt = q E∥ − μ b·∇|B|
```

`Mover_FirstOrder` (explicit Euler) and `Mover_SecondOrder` (RK2 midpoint)
integrate these equations. They commit:

```
V = v∥ b + v_d   (particle velocity vector)
v⊥ = sqrt(2 μ |B| / m)
```

**Units.** The mover uses the field solver's particle units:

- NORM mode: q and m are `picunits::si2no_q/si2no_m`, fields are normalized,
  and μ is in normalized units.
- SI mode: q [C], m [kg], E [V/m], B [T], and μ [J/T].

The legacy mover `PIC::Mover::GuidingCenter` (`src/pic/pic_mover_guiding_center.cpp`)
uses a different convention. It stores `V = v∥ b` and uses SI q, m with
code-unit fields (finding F4). The species dispatcher
`PIC::GYROKINETIC::Mover` (`src/pic/pic_gyrokinetic.cpp`) routes GC species to
that legacy mover only in builds without ECSIM; with ECSIM it routes them to
`Mover_ECSIM_Implicit` (§1.1). No application in the repository installs this
dispatcher (2026-11-27).

The explicit movers above read E and B through `ECSIM::GetElectricField`,
`GetMagneticField` and `GetMagneticFieldGradient` (finding F3). They are not
consistent with the ECSIM implicit solve and are not used for GC species in
ECSIM builds with `_PIC_GYROKINETIC_MODEL_MODE_` ON.

### 1.1 Implicit GC push for ECSIM: `Mover_ECSIM_Implicit` (Phase 1)

Specification: `PHASE1_DESIGN.md` §2.5 (equations, time levels) and §6
(interfaces). Implementation: `gyro_mover.cpp`; declaration: `gyro_mover.h`.

**Time levels.** The push of step n runs after the field solve, `UpdateB` and
`UpdateE`. It moves the marker from X^{n+1/2} to X^{n+3/2} and v∥ from v∥^n to
v∥^{n+1}. μ is invariant.

**Fields.** All fields are taken at the fixed old position X = X^{n+1/2}:

| Quantity | Source |
|---|---|
| B^n, ∇B (`gradB[i][j] = ∂_i B_j`) | `ECSIM::GetGCMagneticFieldAndGradient(B,gradB,X,node,PrevBOffset)`. This is the same function and the same B memory as the deposit of step n−1, which read it through `CurrentBOffset` |
| E^{n+θ} | `ECSIM::GetGCElectricField(E,X,node,OffsetE_HalfTimeStep)` |
| E^n (polarization drift only) | `(E^{n+θ} − θ E^{n+1})/(1−θ)`, with E^{n+1} from `CurrentEOffset`. This is the inverse of `UpdateE`; it requires θ < 1 |

**Equations.** The response is `Implicit::ComputeImplicitResponse`, the same
kernel as the deposit, with q and m in code units (`GetSpeciesMassCharge`),
Δt = `ECSIM::dtTotal`, θ = `ECSIM::theta` and
`Implicit::PolarizationEnabled` (default ON, defined in `gyro_mover.cpp`):

```
v̄∥        = p̂ + a·E^{n+θ} ,   V̄ = V̂ + A E^{n+θ}       (Implicit::Evaluate, at X^{n+1/2})
v∥^{n+1}  = 2 v̄∥ − v∥^n
V'        = V̄ + (v∥^{n+1} − v̄∥) B*/B*∥                 (at X^{n+1/2})
```

The current of the push, q w V̄(E^{n+θ}) at X^{n+1/2}, equals the deposited
Ĵ + M E^{n+θ} to round-off (`PHASE1_DESIGN.md` §4). The gates GCV-03 and
GCV-05 check this.

**Transport: rule R1 (corrected 2026-11-28, `PHASE1_DESIGN.md` §2.5).** The
position update uses explicit midpoint geometry:

```
V_t(Y)    = V̄(Y) + (v∥^{n+1} − v̄∥(Y)) B*(Y)/B*∥(Y)
X*        = X^{n+1/2} + (Δt/2) V'(X^{n+1/2})
X^{n+3/2} = X^{n+1/2} + Δt V_t(X*)
```

- V_t(Y) is the kernel evaluated at Y with `v_par_n := v∥^{n+1}`. It uses
  E^{n+θ}(Y), E^n(Y), B^n(Y) and ∇B^n(Y), taken with the same L1 functions and
  buffers as at X^{n+1/2}.
- X* is located with `findTreeNode`.
- The first-draft rule, X^{n+3/2} = X^{n+1/2} + Δt V'(X^{n+1/2}), took b at the
  start of the step. It produced a spurious first-order drift
  ½κv∥²Δt (GCV-04).
- R1 changes only the position, so v∥^{n+1}, the deposited V̄ and the
  consistency of §4 are unchanged.

*Documented fallback.* If X* is outside the domain, the step uses
V'(X^{n+1/2}) and the marker leaves through the normal boundary processing.
"Outside" means either of:

- `findTreeNode(X*)` returns NULL;
- at X*, both half-cell probes of the L1 gradient in some direction are outside
  the domain. This is the condition under which
  `GetGCMagneticFieldAndGradient` stops the run.

V'(X^{n+1/2}) is not used as the transport velocity in any other case. The run
stops with `exit()` if X* lies in a block that is not allocated or not used in
the calculation, if the kernel status at X* is not `Success`, or if the fields
at X* are non-finite.

**Committed state:**

| Slot | Value |
|---|---|
| `SetX` | X^{n+3/2} |
| `SetVParallel` | v∥^{n+1} |
| `SetV` | V_t(X*) (V'(X^{n+1/2}) in the fallback) |
| `SetV_drift` | V_t − v∥^{n+1} b(X*) (b(X^{n+1/2}) in the fallback) |
| `SetVNormal` | sqrt(2 μ \|B^n(X^{n+1/2})\| / m) |

**Dispatch.** These rules apply in ECSIM builds with
`_PIC_GYROKINETIC_MODEL_MODE_` ON. In every other build this code is compiled
out.

- Every marker of a species with `IsGuidingCenterSpecies(spec)` is moved by
  `Mover_ECSIM_Implicit`. The routing is done in
  `PIC::Mover::DispatchParticleMover`, which every non-GPU ECSIM mover loop of
  `pic_mover.cpp` calls. It is also done in the `_PIC_MOVER__MPI_MULTITHREAD_`
  loop (`LapentaMultiThreadedMover`).
- The routing precedes the mover macro and the user callback. Any other push of
  a GC species would not match the implicit deposit.
- All other particles take the unchanged path (e.g. Lapenta2017).
- The GPU mover (`LapentaMultiThreadedMoverGPU`) stops with an explicit error
  when any species is a GC species.

**Particle lists and boundaries.** These follow `PIC::Mover::Lapenta2017`:

- `findTreeNode` locates the new block.
- The internal sphere is handled by the `_TARGET_` sphere, or by
  `RegisteredInternalSphereInteraction` without a target. For a GC marker, only
  an absorbing outcome is accepted; any other outcome stops the run.
- At the external boundary the marker is deleted. In `USER_FUNCTION` mode the
  user function is called with the face point of the segment X + tV_t and must
  delete the marker. Every other outcome stops the run, as in Lapenta2017.
- A marker in a block not used in the calculation is deleted.
- The trajectory tracker records V_t.
- The internal sphere (Phase 1c, F26): the first entry of the transport step
  X^{n+1/2} → X^{n+3/2} into the sphere is tested (`PIC::SphereContact::FirstContact`).
  Before that, the predictor half step X^{n+1/2} → X* is tested, and the marker is
  absorbed at its first contact if that path touches the body, so that no field is
  read inside the body. Before Phase 1c only the end point X^{n+3/2} was tested.
- The marker is inserted into the temporary moving list (MPI,
  MPI-multithread and hybrid variants). x and v are written after the
  insertion.
- Periodic boundaries work through the ghost-block layer and
  `Periodic::ExchangeParticles`, as for full-orbit particles.

**Stops with `exit()`** (species and position are in the message):

- the species is not a GC species, because the deposit then treats it as full
  orbit;
- the requested interval differs from `ECSIM::dtTotal` by more than 1e-12
  relative. This includes the partial-step pushes of the injection paths;
- a kernel `Status` other than `Success`;
- non-finite E^{n+θ} or a non-finite new state;
- θ ≥ 1 with polarization ON;
- a build without `_USE_MAGNETIC_MOMENT_` / `_USE_PARTICLE_V_PARALLEL_NORM_`.

**Declared limitations** (`PHASE1_DESIGN.md` §2.3–2.4):

- The ∂b/∂t term of E* is omitted.
- μ|B| along the displacement is conserved only to O(Δt²).
- AVX and GPU have no GC support.

**Status.** The push is implemented. It is not qualified until the Phase-1
gates (GCV-03, GCV-04, GCV-05) PASS with the L1 functions and the GC deposit of
the same source revision.

## 2. Coupling to ECSIM (non-AVX `ECSIM::ProcessCell`)

See `src/pic/ecsim/README.md` §3.1 for the full contract and units.

- **Plasma current.** The current is `J = (1/V) Σ q V W`. GC species are
  **not** in the implicit mass matrix (F1, open).
- **Magnetization current (corrected 2026-11-27).** The gyration of every GC
  is a dipole, diamagnetic for both signs of charge:
  ```
  m_p = −μ_p w_p b_p
  J_M = c ∇×M,   M = Σ_p m_p δ(x − X_p)
  V J_c += c Σ_p m_p × ∇S_c(X_p)
  ```
  The last line is the Galerkin projection on the CIC basis S_c, computed by
  `PIC::DepositionKernels::DepositMagnetizationCurrent`.
  - Example: for uniform b and μ and density n(x), `J_M = c μ b × ∇n`.
  - The previous closure returned −1/3 of this current (F2). The independent
    lattice replica gives −0.3331 for the old closure and +1 to 4e-13 for the
    new deposit (`proposal_checks/check_magnetization_lattice.py`, option E).
- **Energy diagnostic.** `W_gc = ½ m v∥² + μ|B|` (F7), plus `½ m |v_E|²`,
  `v_E = Eⁿ × b/|B|`, with the polarization drift ON (Phase 1c, 2026-11-29;
  proposal §5.4). The cell energy is added once per cell, not once per corner
  (F24).
- **Corner moments.** The second moments are
  `m V_i V_j + w μ|B|(δ_ij − b_i b_j)` (gyrotropic average, F16).

The deposit's energy exchange with the field is
`Σ_c J_c·E_c V = c Σ_p m_p·(∇×E_h)(X_p)`. The particle side of that exchange
is the mover's `μ ∂|B|/∂t` and `μ v·∇|B|`. Those terms use the ECSIM
magnetic-field accessors and `GetMagneticFieldGradient`, which are not the
adjoint of this deposit (F11). Exact discrete energy balance of the coupled
system is therefore **not** claimed.

How far apart the two sides are: the curl of the trilinear corner field at the
marker, (∇×E_h)(X_p), differs pointwise from the trilinear interpolation of
the cell-centred curls, which is what the particle's ΔB sees, at **first
order** in h. The replica `proposal_checks/roadmap_checks/adjoint_magnetization_check.py`
gives a relative mismatch of 0.43, 0.20 and 0.092 at h = 1, ½ and ¼. The
centre-deposited option D/a (Phase 2) is exact.

## 3. Run-time guard and known open issues

**Guard (proposal D1, approved 2026-11-27).**
- `ECSIM::UpdateJMassMatrix()` calls `ECSIM::CheckGuidingCenterCouplingAllowed()`. This stops any run with a guiding-centre species and ECSIM (compiled when `_PIC_GYROKINETIC_MODEL_MODE_` is ON) unless one of the following is set:
  - `PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true` in the driver;
  - `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1` in the environment.
- An allowed run prints a warning. Its results are not physically qualified.
- The guard is removed only when every criterion of `PHASES_2_5_ROADMAP.md` §1.4 passes on one source revision, and the user decides to remove it. Phase 1 was closed on 2026-11-28 with GCV-06 moved to Phase 3, so the guard stays.
- GCV-01 opts in because it tests only the deposit.
- `input/test/const-field-bc_hybrid.input` (not a nightly test) needs the environment variable.

**Open issues** (must be resolved before production GC + ECSIM runs):

| ID | Issue | Consequence |
|---|---|---|
| F1 | GC species excluded from the mass matrix; their current is explicit and lagged by one solve | Linear instability of the E×B (Hall/whistler) coupling at every Δt, and the `ω_pe Δt < 2` limit along B (proposal §4.3) |
| F3 | `ECSIM::GetElectricField` returns E^{n+1}, not E^{n+θ}; `GetMagneticField` ignores the B buffer swap (B^n and B^{n+1} on alternate steps) | Time-level inconsistency between the GC mover and the solve |
| F4 | Dispatcher routes to the legacy GC mover | The drift current is lost; SI q, m are combined with code-unit fields |
| F6 | No electron polarization drift | Spurious mode at ω_pe²/Ω_e; lower-hybrid physics missing |
| F11 | ∇|B| is not the adjoint of the magnetization deposit | No discrete energy identity for the μ|B| exchange |
| F12 | Zero-B or non-finite RHS silently gives zero drift | No validity monitor |
| AVX | The AVX `ProcessCell` still uses the old magnetization closure and its own NORM charge/mass conversion | Do not use GC species with AVX builds |

## 4. Tests

- **`T4-GYRO-DRIFTS-001`, `T4-GYRO-VALIDITY-001`**
  (`test/srcCoreUnitTests/physics_t4.cpp`). These cover the local drift
  algebra and typed status.
- **GCV-01 (provisional).** The production magnetization current through
  `ECSIM::UpdateJMassMatrix`, in NORM and SI builds. See its README under
  `test/` and the artifacts in `test_output/gc_pic/GCV-01/`.
- **GCV-03a (provisional).** Production SI/NORM unit consistency of
  `ProcessCell` with the Lapenta2017 mover, using a uniform cold-plasma
  oscillation with an exact discrete oracle.
- **`CORE-PIC-DEPOSITION-001`.** The deposit kernel identities.

Labels `GCV-xx` are provisional and unregistered. They are not srcMoon U/I
roadmap IDs.

Results on 2026-11-27, corrected source:

- GCV-01 PASS in NORM and SI, with and without the moments enabled, at np 1
  and np 4.
- GCV-03a PASS in NORM. In SI it passes only with the LEGACY ECSIM RHS; the
  default NEW RHS is unusable in SI mode until finding F18 is fixed (see
  `src/pic/ecsim/README.md` §3.2).
- The deposition kernel cases PASS.

None of these tests covers the GC mover, the GC mass-matrix omission (F1) or
energy conservation of the coupled system. The GC + ECSIM capability remains
**EXPERIMENTAL**.

**Status after Phase 1, closed by the user on 2026-11-28.** The full reports are in proposal §15–17.
- **F18 is fixed.** SI mode works with the default RHS, and GCV-03a passes in SI.
- **The GC push** `Mover_ECSIM_Implicit` (R1) and the GC mass-matrix response are integrated (F1, F3, F4, F17).
- **PASS:**
  - K1;
  - GCV-01, GCV-03a, GCV-03, GCV-04;
  - the GCV-05 Phase-1 gate;
  - GCV-11;
  - the 24-test regression.
- **GCV-06 (whistler): FAIL** under v3, with 4 F5 items at the round-off floor or a small normaliser. It is re-run as v4 in Phase 3 (`PHASES_2_5_ROADMAP.md` §3e).
- The capability remains **EXPERIMENTAL**.

**Phase 1c, 2026-11-29** (external review of the Phase-1 code; proposal §18):
- **B lookup at AMR interfaces (F23).** The deposit now reads B through the stencil's cell pointers, as the GC field accessors always did.
- **Energy diagnostic (F24, F7).** It is counted once per cell and includes ½ m|v_E|² with polarization ON.
- **Body sphere (F26).** `Mover_ECSIM_Implicit` absorbs a marker at the first entry of its transport step X^{n+1/2} → X^{n+3/2} into the body sphere (`PIC::SphereContact::FirstContact`, `src/pic/pic_sphere_contact.h`). It also absorbs a marker at the first contact of the predictor half step X^{n+1/2} → X*, if that path touches the body, so that no field is read inside the body. Before 1c only the end point was tested, and the callback got its radial projection. Only an absorbing interaction is defined for GC markers. The GC marker is absorbed when its guiding centre reaches the surface; finite-Larmor-radius contact and the accounting of absorbed markers are open (roadmap §2d).
- **Open, first item of Phase 2:** Eⁿ rebuilt in the push and the boundary callbacks between deposit, solve and push (F25, D15, GCV-19).
