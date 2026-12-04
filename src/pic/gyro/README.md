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
| E^n (polarization drift only) | `ECSIM::GetGCElectricField(En,X,node,OffsetE_DepositSnapshot)`. The GC deposit captures this level from `CurrentEOffset` before the field step (Phase 2 D15). |

The same captured field enters the deposit and the push polarization
velocity, $v_{pol}=m(I-bb^T)(E^{n+\theta}-E^n)/(q|B|^2\theta\Delta t)$.
The GC/ECSIM step supports $1/2 \leq \theta \leq 1$. Prescribed-field
drivers that call the mover directly must first call
`ECSIM::CaptureDepositElectricField()` after setting the old field level.
Repeat the capture whenever the prescribed old field changes.
The first deposit after restart recaptures this buffer. The appended corner
storage changes the sampling-restart layout for a GC build. Use a sampling
checkpoint written with the matching layout. The particle record format
does not change under WI-1.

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
- θ outside the supported closed interval [0.5, 1];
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

- **Plasma current.** The current is `J = (1/V) Σ q V W`. The affine GC
  response `V = V_hat + A E` contributes the corner mass block
  `q_G w (length_conv/E_conv) A W_c W_d/V` for each marker.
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
- **Phase 2 WI-1:** the old-field capture addresses F25/D15. GC field exchange refreshes both magnetic buffers at every real centre of each routed halo block so a predictor can sample beyond the first shared plane. In periodic runs, it also refreshes both E buffers at the cell-owned lower corners. The periodic image owner receives the physical fields before it forwards them across MPI. The field exchange carries six doubles per node per B or E call. The deposit captures its copy of old E from the synchronized corner field. GCV-19 measures the effects of boundary callbacks between the deposit, solve and push. See [Phase 2 status](STATUS.md) for qualification results.
- **Phase 2 WI-2:** the full-orbit and guiding-centre movers and ECSIM use the same species-unit conversion. The SI field solve uses the exact value `c = 2.99792458e10 cm/s`. NORM keeps the active normalization chosen by the application.
- **Phase 2 WI-3:** the opt-in `S2_CENTRE` magnetic pair gathers centre B with a quadratic spline, differentiates that spline for the GC response, and deposits the dipole `−μ_G w b` with the transpose weights. The physical walls use the D25 even fold. Real centres scatter `J_M = c C₁ᵀ M` to the existing corner exchange. The legacy pair is the default pending qualification. See [the Phase 2 status](STATUS.md).
- Active periodic S₂ GC runs use the half-open block lookup for the electric RHS operands at an MPI block edge. `M E^n` and the curl-curl terms read the adjacent block's lower corner, where the current electric field arrives. See [the slab test](../../../test/srcGCUniformOscillation/README.md#phase-2-slab-equilibrium-planner).
- **Phase 2 WI-7:** the opt-in `_PIC_GC_INLET_MODE_` adds a bounded, host ECSIM inlet for `S2_CENTRE`. Applications configure `ECSIM::Inlet` on every rank and submit crossings in its pre-exchange callback. `gyro/gc_inlet_sampler.h` evaluates the absolute upstream rate and joint parallel-speed and magnetic-moment law in the mover's code units. The current scope is static matching fields and homogeneous FD/B0. At a remote endpoint, ECSIM exchanges the finite provisional state and the destination owner applies the cutoff and validates the deposit response before the particle boundary callback. Only accepted markers start tracking and contribute to the deposit. See [the inlet contract](PHASE2_DESIGN.md#93-design-of-iv).
- The separate `_PIC_GC_MARKER_ID_MODE_` adds the persistent D37 identifier. Set the checked encoding ranges on all ranks before creating or reading tagged markers. An application keys each initial marker by its global location and local ordinal. The inlet keys births by global face element, absolute step and attempt ordinal. Restart validates both opt-in record layouts. See [identifier and restart requirements](PHASE2_DESIGN.md#97-wi-7-particle-identifiers-and-restart-compatibility).
- **Phase 2 WI-4:** S₂ deposit and mover loops reuse centre and corner node addresses in a worker-local cell cache. Each marker evaluates \(B_h=\sum_a S_{2,a}B_a\), \(\partial_d B_h=\sum_a(\partial_d S_{2,a})B_a\) and \(E_h=\sum_c W_c E_c\) with its own weights and the selected time-level buffers. The transport predictor builds its own stencil. Hybrid mesh initialization registers temporary moving lists before block allocation, and the native GC scheduler sums particle energy in a fixed cell order. See [the Phase 2 status](STATUS.md) for verification.
- **Phase 2 WI-5.** Opt in with `_PIC_GC_DBDT_MODE__LAGGED_` in a host non-AVX ECSIM `S2_CENTRE` build. After initialization, set the two ordered B buffers and declare their interval through `Dbdt::DeclareMagneticHistory`. A native particle-only reload requires a prescribed-field provider to verify the two ordered B levels and interval independently, then call `Dbdt::RestorePrescribedMagneticHistory`. The deposit rejects an antiparallel direction pair, for which the tangent chord is unresolved. Each new marker needs its unpolarized GC transport committed through `Dbdt::CommitGCVelocity`. The fixed-step deposit stores \(\dot b=(I-bb^T)(b^n-b^{n-1})/\Delta t\). Both response stages consume it, and the next deposit uses the GC transport committed by the actual branch to form \(w(m v_\parallel/B)(I-bb^T)\mathbf V^{\rm lag}_{\rm gc}\). With magnetic-current diagnostics, the first three corner components hold the total and the following six hold the intrinsic and moving currents. [GCV-17 test and restart controls](../../../test/srcGCOrbits/README.md#gcv-17-quarter-turn-trajectory)
- **Phase 2 WI-8:** the sphere loss ledger records a marker's represented charge, GC energy and parallel-plus-E×B momentum at confirmed first contact. It uses the push's `Bⁿ` and `Eⁿ⁺¹` at the contact point and the terminal parallel velocity. The E×B term in energy is present with polarization enabled. Missing or invalid contact fields give a typed error. `AMPS_ECSIM_SURFACE_LOSS=1` prints the step totals in code units on each absorbing rank.
- **P-15 unit audit.** In an isolated audit build add `-DAMPS_ECSIM_P15_DIAGNOSTICS` to the C++ compile flags and set `AMPS_ECSIM_P15=1` when launching AMPS. At the first ECSIM deposit rank zero records the mover and field-solver conversions for each active species in hexadecimal. In SI the diagnostic compares both sides in Gaussian solver units. The records are labelled `ECSIM P-15`. See the Phase 2 status file for configuration coverage.
- **Unit use at production sites.** With the same audit macro, `AMPS_ECSIM_UNIT_USES=1` records the charge and mass read by scalar or AVX `ProcessCell`, the coefficient placed in the mass-matrix setup and net-charge tables, and the stored and converted GC moment at either deposit site. Each record identifies the actual site, species and rank and uses hexadecimal floating-point values. The conversions are \(q_G=q_{\rm SI}c_G/10\), \(m_G=10^3m_{\rm SI}\) and \(\mu_G=10^3\mu_{\rm SI}\) for SI inputs. In NORM the field solver and mover use the configured particle normalization, and the moment already has solver units. The audit identifies which sites actually ran. Assess the declared AVX, scalar, net-charge and moment cases separately. [ECSIM particle units](../ecsim/particle_units.h)
- The [Phase 2 derivations](PHASE2_DERIVATIONS.md) give the moving magnetization and polarization displacement used by the later design gates.
- The [Phase 2 closure proposal](PHASE2_GAP_CLOSURE.md) maps the implementation review to the remaining transport, boundary, units, lag, energy and application work. It records the acceptance evidence, dependencies and decisions for each work package.

The current Phase 2 gate results, source identity and open qualification
items are listed in the [roadmap closeout status](STATUS.md#phase-2-roadmap-gate-closeout).
The bounded S₂ fixtures directly compare folded virtual work and the
current supplied to the Ampère rows. The coupled energy fixtures report
the polarization model terms and the fixed-duration remainders.
[Centre-halo fixtures](../../../test/srcGCCenterHalo/README.md) ·
[Energy and slab fixtures](../../../test/srcGCUniformOscillation/README.md)

The completion proposal covers the discrete R-mode wave and fault
controls, the full-duration SLAB-EQ stability budget, the corrected
full-orbit launch and spatial error budget for GCV-12, and the
GCV-22(b) first-step layout bounds.
[Phase 2 gate completion proposal](PHASE2_GATE_COMPLETION_PROPOSAL.md)

The closeout test tools now include the opt-in raw ECSIM solve capture,
independent thermal and diagonal-wave replays, and the corrected
full-orbit slab timing fixture. Their linked and arithmetic evidence,
with the remaining qualification support, is recorded in
[the Phase 2 closeout status](STATUS.md#completion-proposal-implementation-and-development-evidence).

## Phase 3 development

The [design](PHASE3_DESIGN.md) records entry conditions and the work that may
start before Phase 2 closes. The periodic [matrix replay](../../../test/srcECSIMSolverControl/README.md#20-phase-3-development-matrix-replay)
uses systems assembled by the existing solver. The [cold GCV-07 oracle](proposal_checks/phase3_checks/gcv07_cold_oracle.py)
evaluates the perpendicular electromagnetic branch with the discrete curl,
particle shapes and midpoint update. Run its `--self-check` with NumPy.
The [native Dot2 development check](../../../test/srcECSIMSolverControl/README.md#201-compensated-stopping-and-the-periodic-field-update-witness)
certifies archived and evolved matrix solves and can replay the signed
solver and field-storage terms of the periodic Gauss ledger.
See [implementation status](STATUS.md#phase-3-development) for linked
development results and the [completion proposal](PHASE3_COMPLETION_PROPOSAL.md)
for the implementation order and test milestones.

### SW-1 periodic solver stabilization

An experimental combined periodic filter and separate development
adapters implement the first v6 intervention. The same compact
\(F=2S-S^2\) acts on both species' particle-facing electric and magnetic
fields. Transpose coupling applies \(F^T\) to the particle current
and uses \(F^T M F\) in the midpoint solve. The periodic staggered
curl commutes with this filter, including the magnetization source.
The canonical scratch collectives are a small-grid reference. Larger
production meshes need a separately qualified field-only halo implementation. The existing SW-1 nightly retains the
unfiltered configuration and original acceptance.

The [fixture guide](../../../test/srcGCUniformOscillation/README.md#sw-1-stabilization-development-tests)
describes the prescribed induction, translated-rest closure, population
scan and typed deposition replay. The
[ECSIM guide](../ecsim/README.md#experimental-combined-compact-filter)
specifies the supported configuration and equations.
[STATUS.md](STATUS.md#sw-1-v6-implementation-and-local-verification)
records the scope of the linked evidence and remaining qualification.

For a non-periodic box with a spherical particle absorber, the library
also provides `bounded-body`. It uses separate, visibility-tested graphs
for the staggered E and B lattices, including the transpose magnetic-current
scatter. The field-through model keeps Maxwell fields inside the sphere.
The new geometry/solver test has its own bounded build in the GC+ECSIM
nightly family. [Setup, supported boundaries and equations](../ecsim/README.md#bounded-box-with-a-spherical-particle-boundary) · [Verification procedure](../../../test/srcGCUniformOscillation/README.md#non-periodic-bounded-body-filter-check)

The [upstream heating repair proposal](SW1_HEATING_REPAIR_PROPOSAL.md)
specifies the matched full-orbit electron control, the full-grid parallel
work measurement, and how their results determine which solver change to test.

The SW-1 upstream heating investigation includes matched full-orbit and GC wind runs, higher particle counts, per-mode signed work and a two-push continuity check. The published full-orbit uniform-flow control provides a specific comoving-current hypothesis for the 45° AMPS run. [Repair proposal](SW1_HEATING_REPAIR_PROPOSAL.md) · [Fixture and reproduction](../../../test/srcGCUniformOscillation/README.md#sw-1-upstream-heating-experiment) · [Local results](STATUS.md#sw-1-upstream-heating-repair-experiment)

The periodic centre-charge exchange sums the one-cell CIC support across both sides of each face, including simultaneous edge and corner wraps. The SW-1 nightly compares the production result against an independent modular-index charge deposit and the two-push Gauss ledger on one and four ranks. [Regression procedure](../../../test/srcGCUniformOscillation/README.md#periodic-centre-charge-regression) · [Moving-frame retest](STATUS.md#periodic-centre-charge-and-the-sw-1-moving-frame-retest)
