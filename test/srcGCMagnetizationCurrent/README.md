# GCV-01 — guiding-centre magnetization current deposited by ECSIM `ProcessCell`

Provisional label **GCV-01**. This is not a permanent test ID. It is not
registered in `MakefileTest`, `Table` or `src/test`. It belongs to the GC-PIC
work package (`src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`, finding F2),
not to the `srcMoon` U/I series.

This specification (sections 1 to 16) was written before the first run of the
production code. The acceptance criteria in section 12 are frozen. They must
not be changed after results are seen.

## Phase 2 D20 addendum

GCV-01 v2 uses the same 16³ periodic volume, three midpoint markers per axis
per cell, four original cases and acceptance thresholds. Set
`define _PIC_GC_BM_PAIR_MODE_ _PIC_GC_BM_PAIR_MODE__S2_CENTRE_` in an
isolated copy of the selected build input and use `--magnetic-pair s2` in
`run_gcv01.sh`. The driver records its compiled choice. Run the regular and
corner-moments configurations in NORM and SI at one and four MPI ranks.

The reference reduces the transverse tensor weights analytically and
evaluates the remaining one-dimensional centre moment in exact rational
arithmetic. The difference of two adjacent centre values gives the corner
current in the direction `b × ĝ`. In units `c μ n₀/h` that coefficient is
`−265/432` on the sheet, `−43/432` at each adjacent node and `1/16`
elsewhere. A1′ checks the continuum slope from two cells inward. A3′ checks
every node, and A3″ checks the signed integral over the five sheet-band
nodes against the Phase 1 projection integral. All use the existing `1e-10`
relative limit.

The additional S₂ case has uniform density and moment, `b = ẑ`, and centre
samples of a positive linear B ramp with a periodic seam. J_M is zero
throughout. Score the production J_M slot at the existing `1e-12 c μ n₀/h`
floor. Both velocity current and J_M enter the production deposit, so this
fixture reads J_M after the same corner exchange as the total current.

## 1. Purpose

The test checks the guiding-centre (GC) magnetization current that the
production ECSIM deposit adds to the corner current `CornerJ`. The deposit is
the non-AVX `PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell`, called by
the production `ECSIM::UpdateJMassMatrix()`. The current is compared at the
grid nodes with an analytic oracle written independently of the production
code.

The test separates three properties:

* **kernel/formula correctness**: the value of `J_M` at interior nodes;
* **production wiring**: the summation of corner contributions from
  neighbouring cells, blocks, MPI ranks and periodic images by the production
  exchange (`PIC::Parallel::ProcessCornerBlockBoundaryNodes`, called inside
  `UpdateJMassMatrix`), and the units in NORM and SI builds;
* **conservation**: a point dipole carries no net current, so `Σ_nodes J = 0`.

It does not test convergence, the mover, the field solve, the mass matrix, or
any observation.

A supplementary moment check (cases M1, M2 in section 9) covers the gyrotropic
second moment that `fix_v2` adds to `RhoUiUj`. It runs only in builds with
`_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ = ON`.

## 2. Production capability

The GC magnetization current returns the current of the unresolved gyration
of GC markers to Maxwell's equations. For a GC marker with magnetic moment
`μ > 0` (`μ = m v⊥² / (2|B|)`) and statistical weight `w`, the gyration is a
magnetic dipole:

```
m_p = −μ w b,      b = B/|B|
```

It is diamagnetic for either sign of the charge. The magnetization is
`M(x) = Σ_p m_p δ(x − X_p)`. Its current is:

```
J_M = ∇×M            (SI)
J_M = c ∇×M          (Gaussian; ECSIM works in Gaussian form, c = LightSpeed)
```

ECSIM uses `c = 1` in NORM mode and `c = c_code [cm/s]` in SI mode.

The magnitude of the moment does not depend on c. A charge q gyrating with
speed `v⊥` at `Ω = |q|B/(mc)` has radius `r = v⊥/Ω`. In Gaussian units its
moment is `I·A/c = (|q|Ω/2π)(π r²)/c = m v⊥²/(2B)`. So `μ` is the Gaussian
dipole moment for any value of c. In NORM mode (`c = 1`), `J_M = ∇×M` follows
with `μ` in normalized units.

## 3. Production entry points

| role | symbol | file |
|---|---|---|
| deposit (tested) | `PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell`, non-AVX variant | `src/pic/pic_field_solver_ecsim.cpp` |
| pristine closure | `ECSIM_AddGuidingCenterMagnetizationCurrentToCorners` | same file |
| fixed kernel | `PIC::DepositionKernels::DepositMagnetizationCurrent`, `TrilinearWeightGradients` | `src/pic/pic_deposition_kernels.h` (fix_v1/fix_v2) |
| driver call | `PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix()` | same file; production caller `src/pic/pic_time_step.cpp` |
| corner exchange | `PIC::Parallel::ProcessCornerBlockBoundaryNodes()` with `ECSIM::ProcessJMassMatrix[SpeciesData]` / `CopyJMassMatrix[SpeciesData]` | `src/pic/pic_parallel.cpp`, ECSIM file |
| periodic BC | `PIC::BC::ExternalBoundary::Periodic::{Init,InitBlockPairTable,ExchangeParticles}`, `PIC::BC::ExternalBoundary::UpdateData` | `src/pic/pic_bc_periodic.cpp` |
| GC species flag | `PIC::GYROKINETIC::SetGuidingCenterSpecies` / `IsGuidingCenterSpecies` | `src/pic/pic_gyrokinetic.cpp`, `pic.h` |

The production `PIC::TimeStep` calls `Periodic::ExchangeParticles()` and then
`UpdateJMassMatrix()` (`pic_time_step.cpp`). The driver calls the same two
functions in the same order. It does not move particles. It contains no
deposition code and no test-only physics.

## 4. Configuration

| build | input | unit | moments |
|---|---|---|---|
| NORM | `input/test/gc-magnetization-norm.input` | `_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_` | OFF (production default) |
| SI | `input/test/gc-magnetization-si.input` | `_PIC_FIELD_SOLVER_INPUT_UNIT_SI_` | OFF |
| NORM-moments | `input/test/gc-magnetization-norm-moments.input` | NORM | `_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ = ON` |
| SI-moments | `input/test/gc-magnetization-si-moments.input` | SI | ON |

The settings common to all builds come from the GC-enabled ECSIM
configuration `input/test/const-field-bc_hybrid.input`:

* `_PIC_GYROKINETIC_MODEL_MODE_ = ON`, `_USE_MAGNETIC_MOMENT_ = ON`,
  `_USE_PARTICLE_V_PARALLEL_NORM_ = ON`;
* `_PIC_FIELD_SOLVER_MODE_ = ECSIM`, `_CURRENT_MODE_ = ON`;
* the debugger mode is ON.

The settings that differ from that configuration are:

* periodic BC is ON (`_PIC_BC__PERIODIC_MODE_ON_`);
* `BlockCells = 8,8,8`, `GhostCells = 1,1,1`;
* the mesh is uniform;
* the mover integrator is `Lapenta2017`. The mover is never called; this
  setting only selects a production mover that compiles;
* `ParticleWeightCorrectionMode = on`, so that individual statistical
  weights are available;
* B is center-based (production default), AVX is OFF, `_COMPILATION_MODE_`
  is MPI, `_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_` is OFF.

Electrons (`_ELECTRON_SPEC_`) are flagged as GC species with
`SetGuidingCenterSpecies(e,true)`, and H+ is flagged full orbit. H+ is
declared but not loaded.

Each build is run with `mpirun -np 1` and `mpirun -np 4`.

**Mesh.** The production periodic BC extends the user box `[x_min,x_max]` by
one layer of ghost blocks. With the resolution function `r = (√3+0.1)h`, the
same construction as `test/srcFastWave`, the mesh is 4 blocks per direction.
Of these, 2 are real blocks (`2³ = 8` real blocks), and each block has `8³`
cells. The real domain is `[−8h, 8h]³`: `N = 16` cells per direction, cell
size `h`, and period `L = 16h` in x, y and z. The driver checks this geometry.
It stops with ERROR if the geometry differs.

## 5. Inputs (fixture)

All values are named constants in `main.cpp` (`GCV01::Params`).

| quantity | NORM | SI |
|---|---|---|
| cell size h | 1 (code length) | 1024 m |
| markers per cell | K³ = 3³ = 27 | 27 |
| marker position (cell-local) | ξ = (k+½)/K, k = 0..K−1, per axis | same |
| uniform field B0 = B0·b | B0 = 1 (norm.) | B0 = 1.0e-8 T |
| μ (all markers) | 0.37 (norm.) | 1.602176634e-10 J/T (10 eV / 10 nT) |
| reference density n0 | 2.0 (per code volume) | 5.0e6 m⁻³ |
| gradient a | 1/(16h) | 1/(16h) |
| v∥, v_drift, V | 0 | 0 |

The marker weight is
`w_p = W0 · f_p`, with `W0 = n0 h³/K³` (global species weight) and
`f_p = 1 + a (X_p·ĝ)` (individual statistical-weight correction).
`ĝ` is the gradient axis. The individual correction is `f_p = 1` in the
uniform case.

The GC density loaded in a cell is therefore
`n̄_cell = n0 (1 + a x_g,centre)`. This is the cell average of the linear
profile `n(x) = n0 (1 + a x_g)`.

The fixture is a sawtooth in the gradient direction: the profile is linear on
`(−8h, 8h)` and jumps by `−n0 a (L−h)` across the periodic boundary plane
`x_g = ±8h`. It is uniform in the other two directions.

μ convention. In NORM mode μ is in normalized units. In SI mode μ is in J/T.
This is the convention of the production movers:
`pic_mover_guiding_center.cpp` gives `μ = ½γ²m(v²−v∥²)/|B|`, using the SI mass
in SI mode, and `test/srcConstFieldBC/main_lib.cpp` gives
`μ_no = ½ m_no v⊥²/|B_no|`. `v_normal` is set to `√(2μ|B|/m)` for
consistency. It enters only the energy diagnostic.

**Cases.**

| case | b | ĝ | oracle J (interior nodes) |
|---|---|---|---|
| a_bz_gx | (0,0,1) | x | c μ n0 a ŷ |
| b_obl_gx | (1,2,2)/3 | x | c μ n0 a (0, 2/3, −2/3) |
| c_null_obl | (1,2,2)/3 | none (f_p = 1) | 0 |
| d_bz_gy | (0,0,1) | y | −c μ n0 a x̂ |

## 6. Independent reference (oracle)

The oracle is in `gcv01_oracle.py`. It uses only the fixture parameters,
which the driver writes to `<case>.meta.json`, and analytic formulas. It does
not use production code or production output.

**Continuum.** For uniform b and μ:

```
J_M = c ∇×(−μ n b) = c μ b × ∇n
```

For `n = n0(1 + a x_g)` this is `J = c μ n0 a (b × ĝ)`. It is uniform in
space.

**Discrete projection.** The fixed deposit is the Galerkin projection of
`J_M` onto the CIC (Q1) basis `S_c`:

```
V J_c = ∫ S_c c ∇×M dV = c Σ_p m_p × ∇S_c(X_p)
```

The equality is integration by parts. The surface term vanishes because `S_c`
has compact support.

Its expectation for the fixture follows from these facts:

* Within one cell, `∂_g S_c = ±(1/h) s_⊥1 s_⊥2`. The integrand
  `n(x) ∂_g S_c` is then a product of functions that are each linear in one
  coordinate.
* The K-point midpoint rule per axis is exact for linear functions, and the
  tensor-product rule is exact for such products.
* The terms in `∂_⊥ S_c` factor into `Σ_j ∂s(y_j)`. This sum vanishes exactly
  over the two cells of a node support.

So, in exact arithmetic,

```
Σ_p w_p ∇S_c(X_p) / V = ĝ (n̄_− − n̄_+) / h
J_c = c μ (b × ĝ) (n̄_+ − n̄_−) / h
```

Here `n̄_∓` are the loaded cell-average densities of the cells on the low and
high side of the node along ĝ:

* **interior node**: `n̄_+ − n̄_− = n0 a h`, so `J_c = c μ n0 a (b×ĝ)`, which
  equals the continuum value;
* **periodic boundary plane** `x_g = ±8h`: `n̄_+ = n(−8h+h/2)` and
  `n̄_− = n(8h−h/2)`, so `J_c = −c μ n0 a (L−h)/h (b×ĝ)`, which is −15 times
  the interior value. This is the CIC projection of the sheet current of the
  sawtooth jump.

The pristine closure (`ECSIM_AddGuidingCenterMagnetizationCurrentToCorners`)
is not the projection. It is compared with the same physical oracle. A Python
replica of the legacy algebra on this lattice (prototype, not a test input)
gives a ratio of about −8/27 for K = 3. The continuum (random-marker) limit is
−1/3. The replica predicts the pristine ratio. It is not an acceptance target.

**Units, derived from first principles.**

* **NORM** (`c = LightSpeed = 1`). μ, n and a are in normalized units, and
  `J_oracle = μ n0 a (b×ĝ)`. In NORM mode ECSIM uses `c = 1`. `CornerJ` is in
  the same normalized current unit as `Σ q v W/V`.
* **SI build.** ECSIM works internally in Gaussian cgs. The q·v current is
  `q[C]·(0.1 c_code) · v[m/s]·100 / V[cm³] = 1e-5 c_code · J_SI`. The
  Gaussian magnetization current is
  `c_code · μ_G n_G a_G = c_code · (1e3 μ_SI)(1e-6 n_SI)(1e-2 a_SI) = 1e-5 c_code · μ_SI n_SI a_SI`.
  It uses `1 J/T = 1e7 erg / 1e4 G = 1e3 erg/G`, `1 m⁻³ = 1e-6 cm⁻³` and
  `1 m⁻¹ = 1e-2 cm⁻¹`. Both routes give the same map:
  `J [statA/cm²] = 1e-5 · c_code[cm/s] · J [A/m²]`. This is the standard
  `1 A/m² = 1e-5 c statA/cm²`. The oracle is the SI value
  `J_SI = μ n0 a (b×ĝ)`, in which c does not appear. It is mapped to `CornerJ`
  units with `1e-5·c_code`.

  Phase 2 WI-2 uses the exact SI definition of c. The independent oracle
  uses `c = 29979245800 cm/s` for the Gaussian conversions and requires the
  driver's `ECSIM::LightSpeed` to match it exactly (A0). The pre-WI-2
  campaigns used `c_code = 1/√(ε0 μ0)·1e2` from rounded constants, about
  4.4e-10 away in relative terms. The option-E current oracle and physics
  tolerances are unchanged.

## 7. Units, frames and time

* Frame: the Cartesian simulation frame. There is no rotation, and B is
  static and uniform.
* Time: one call of `UpdateJMassMatrix()` at fixed particle positions. There
  is no time integration. `dt` (NORM: 1, SI: 1e-3 s) enters only the full-orbit
  α and the CFL diagnostic, not `J_M` (V = 0, GC species have no mass-matrix
  term).
* Output units:
  * `CornerJ`: NORM current unit (NORM builds), statA/cm² (SI builds);
  * `RhoUiUj`: NORM pressure unit (NORM builds), Ba = erg/cm³ (SI builds).

## 8. Deterministic and stochastic controls

The fixture is fully deterministic. The marker lattice, weights, μ and B are
closed-form. No random numbers enter the fixture. `rnd_seed(100)` is set as in
`srcFastWave`, but rnd() is used only by the production periodic-BC boundary
resolution sampling, and the resolution there is uniform.

Bitwise identity between np = 1 and np = 4 is not required, because the
summation order differs.

## 9. Procedure

1. Configure and build each tree (pristine = base checkout; fixed = checkout
   with `fix_v2.patch`) with `./Config.pl -application=test/<input>
   -spice-path=nospice` and then `make -j8 amps`.
2. Run `mpirun -np P ./amps -out <dir>` for P ∈ {1, 4}. For each case the
   driver does the following:
   1. It deletes all particles. It writes `B0·b` into both center-node B
      buffers (`CurrentBOffset` and `PrevBOffset`, which `ProcessCell` reads
      through `CurrentBOffset`). It writes these in all allocated center nodes,
      then calls the production `PIC::BC::ExternalBoundary::UpdateData()`.
   2. It loads the GC marker lattice into the real blocks. Each marker has
      `V = 0`, `v∥ = 0`, `v_drift = 0`, μ, and `f_p`.
   3. It checks the global marker count (`16³·27`). It calls
      `Periodic::ExchangeParticles()` and checks the count again.
   4. It calls `ECSIM::UpdateJMassMatrix()`.
   5. Each rank writes all corner nodes of its real blocks to
      `<case>.rank<r>.dat`. Each row holds the global lattice index, the
      position, `CornerJ`, and, in moments builds, the 10 electron corner
      moments. Rank 0 writes `<case>.meta.json`.
3. `gcv01_oracle.py` merges the rank files. It groups the copies of the same
   physical node (index mod N), checks copy consistency, evaluates the oracle
   and the metrics, and writes `result.json`. A cross-layout comparison of np1
   and np4 is written to `cross_np.json`.

**Moment cases** (moments builds only, fix_v2): for GC markers with V = 0,
the fixed deposit adds `w μ|B| (δ_ij − b_i b_j) W_c` to `RhoUiUj`. After the
division by V and the exchange, the oracle at a node is

```
RhoUiUj_c = μ|B| (δ_ij − b_i b_j) · ñ_c,   ñ_c = Σ_p w_p S_c(X_p)/V
```

`ñ_c` is fixed by the fixture. Two cases are checked:

* **M1 (case c_null_obl, all nodes):** `ñ_c = n0` exactly, by the partition of
  unity of `S_c` on the uniform lattice.
* **M2 (case b_obl_gx, interior nodes):** `ñ_c = n(x_node)` exactly. Per
  cell, the midpoint-rule errors of the quadratic integrand `n·s_g` are equal
  and opposite on the two sides of the node, because n has the same slope on
  both sides.

SI units: `RhoUiUj [Ba] = 10 · n_SI μ_SI B_T (δ−bb)`. This follows from
`1 J/m³ = 10 erg/cm³`. It is consistent with
`μ_G|B_G| = (1e3 μ)(1e4 B) erg = 1e7 μB erg` and
`ñ_G = 1e-6 ñ_SI`.

## 10. Metrics (per configuration, per np, per case)

The node sets are:

* **interior**: nodes off the periodic boundary plane of ĝ; for case c, all
  nodes;
* **sheet**: nodes on the periodic boundary plane of ĝ (gradient cases only).

With `J_floor = 1e-12 · c μ n0 / h`, expressed in `CornerJ` units, the metrics
are:

* `max_rel_err_interior`: max over interior nodes and over the components
  whose oracle is nonzero of `|J_code/J_oracle − 1|`;
* `ratio_interior_{min,max}`: range of `J_code/J_oracle` for the dominant
  component. This is the diagnostic "ratio".
* `max_abs_offaxis_interior`: max of `|J_code,k|` over components k whose
  oracle is zero;
* `max_rel_err_sheet`, `max_abs_offaxis_sheet`: the same quantities on the
  sheet plane;
* `null_max_abs` (case c): max of `|J_code|` over all nodes and components;
* `copy_max_abs_diff`: max over physical nodes of
  `|J(copy) − J(first copy)|`. Copies are the same physical node in different
  blocks, on different ranks, or as periodic images.
* `net_current_abs`: `|Σ_unique nodes J_k|`, maximum over k;
* `n_nodes_unique`: expected `16³ = 4096`; `n_copies`;
* cross-np: `max |J_np4 − J_np1|` over unique nodes;
* moments: `max_rel_err_M` over the six `RhoUiUj` components (all six are
  nonzero for b = (1,2,2)/3).

## 11. Round-off scale (fixed a priori)

The scale is `J_floor = 1e-12 · c μ n0 / h`, which is 10 × `1e-13·cμn0/h`.

Justification. Each node sums `8 cells × 27 = 216` terms
`c m_p×∇S_c/V`, each of size at most `c μ n0 · 1.5/(27h)`. The sum of their
magnitudes is at most `12 c μ n0/h`. The worst-case floating-point error of
the summation is `(N−1)·ε·Σ|terms| ≈ 215 · 1.1e-16 · 12 ≈ 2.8e-13 · cμn0/h`,
which is below `J_floor`. The typical (√N) error is about 2e-14.

For the gradient cases the oracle is `cμn0/(16h)`. The worst-case relative
round-off is therefore about 5e-12, which is far below 1e-10.

The net-current bound is `N_nodes · J_floor`.

## 12. Acceptance criteria (frozen before the first run)

A case passes if all applicable criteria hold:

* **A1** (cases a, b, d): `max_rel_err_interior ≤ 1e-10`.
* **A2** (all cases): `max_abs_offaxis_interior ≤ J_floor` and
  `max_abs_offaxis_sheet ≤ J_floor`.
* **A3** (cases a, b, d): `max_rel_err_sheet ≤ 1e-10` against the sheet
  projection `−cμn0a(L−h)/h (b×ĝ)`.
* **A4** (case c): `null_max_abs ≤ J_floor`.
* **A5** (all): `copy_max_abs_diff ≤ J_floor`.
* **A6** (all): `net_current_abs ≤ n_nodes_unique · J_floor`.
* **A0** (all; integrity): exactly 4096 unique nodes with all three
  components finite; the expected marker count; the geometry check passed;
  `|c_code·1e-2·√(ε0μ0) − 1| ≤ 1e-15` (SI).

For a run (one build, one np): **PASS** if all four cases pass, and in moments
builds M1 and M2 also pass with `max_rel_err_M ≤ 1e-10`.

For a configuration: **PASS** if np1 and np4 both pass and the cross-np
criterion `max |J_np4 − J_np1| ≤ J_floor` holds. The cross-np comparison also
applies to the moments, against
`1e-12 · n0 μ B0 · (unit factor)`, in moments builds.

Expected results:

| tree | NORM | SI | NORM-moments | SI-moments |
|---|---|---|---|---|
| pristine | FAIL (ratio ≈ −0.30, A1) | FAIL (ratio ≈ −1/(3·1e3·c_code) ≈ −1e-14, A1) | FAIL (A1; M1/M2: RhoUiUj = 0) | FAIL |
| fixed (fix_v2) | PASS | PASS | PASS | PASS |

## 13. Expected failure modes

* **Wrong sign** (deposit `+μb`): ratio −1.
* **Partial-sum / one-sided derivative** (legacy closure): ratio about −1/3
  (−8/27 on this lattice).
* **Missing c or missing J/T→erg/G conversion** (SI): ratio about 1e-3, 1/c,
  or 1e-14.
* **Missing exchange** of shared or periodic nodes: interior nodes on block or
  periodic faces have partial sums. This fails A1 on those nodes, A5, and the
  cross-np check.
* **Corner-order mismatch** between the kernel and the `CornerData` order:
  wrong components or sign at nodes, which fails A1 and A2.
* **Non-uniform or stale B buffer** (`CurrentBOffset`): wrong b, which fails
  A1 and A2.
* **Moments**: missing gyrotropic term (`RhoUiUj = 0`, ratio 0), the wrong
  projector `(δ − bb)`, or SI conversion errors (factor 1e7 or 10).

## 14. Required data and hashes

No external data. No `moon_validation_data` package is used.

## 15. Predecessor gates

* **Build:** the configuration builds with the normal AMPS path.
* **Run:** the geometry check (A0) passes.

There is no I-series or U-series predecessor. This is a stand-alone
production-path verification of one kernel. It does not establish linked
qualification, convergence or validation.

## 16. Artifacts and status semantics

The artifacts go to
`<AMPS>/test_output/gc_pic/GCV-01/<UTC timestamp>/<tree>_<build>/`:

* `config.log`, `build.log`;
* `build_manifest.json`: compiler, MPI, macros, source revision, diff hash,
  executable SHA-256;
* `np<P>/`: `stdout.txt`, `stderr.txt`, `*.rank*.dat`, `*.meta.json`,
  `result.json`, `run_manifest.json`;
* `cross_np.json`.

A top-level `summary.json` collects all configurations.

Status semantics:

* **PASS**: every applicable criterion was evaluated and met.
* **FAIL**: the build ran, the data were complete and finite, and at least one
  criterion was not met.
* **ERROR**: a configure, build or run failure; a nonzero exit; missing or
  unparsable output; non-finite values; a node or marker count mismatch; or a
  geometry mismatch.
* **SKIPPED**: a required configuration or capability is unavailable. One
  example is a moments metric in a build with moments OFF. Such a metric is
  marked not applicable, not PASS.

A PASS of GCV-01 verifies one production deposit term. It is not a linked
qualification or validation result, and it says nothing about the GC mover,
the mass-matrix omission (finding F1) or the field solve.

## Running

```sh
test/srcGCMagnetizationCurrent/run_gcv01.sh --tree <AMPS checkout> --label <pristine|fixed> \
    --build <norm|si|norm-moments|si-moments> --out <artifact dir> [--np "1 4"] [--jobs 8]
```

The script runs `Config.pl` in the given checkout. Use a checkout dedicated to
this test.

To collect all configurations below one campaign directory:

```sh
python3 test/srcGCMagnetizationCurrent/gcv01_oracle.py summary --root <artifact dir> --out <artifact dir>/summary.json
```

The oracle uses the Python standard library only.

## 17. Added case (2026-11-27): run-time guard G1 / G2 (proposal D1)

Sections 1 to 16 are unchanged. The criteria A0 to A6 and M1/M2 are unchanged. This section was written
before the first run of the guard cases; its criteria are frozen.

* **Purpose.** Verify the production run-time guard that stops guiding-centre (GC) species with ECSIM
  unless the experimental coupling is explicitly allowed, and that the environment opt-in leaves the
  deposit unchanged. This is production-wiring verification of a guard, not physics.
* **Production entry points.** `PIC::FieldSolver::Electromagnetic::ECSIM::CheckGuidingCenterCouplingAllowed()`
  and `ECSIM::AllowExperimentalGuidingCenterCoupling` (`src/pic/pic_field_solver_ecsim.cpp`, declared in
  `src/pic/pic.h`). The guard is the first statement of `ECSIM::UpdateJMassMatrix()`. A blocked run ends
  in the AMPS `exit()` (`src/general/specfunc.cpp`), which calls `MPI_Abort` with a nonzero code.
* **Configuration.** The NORM build of section 4. One MPI rank, `OMP_NUM_THREADS=1`. The fixture of
  section 5 is unchanged.
* **Driver option.** `-no-gc-override` (`main.cpp`): the driver does not set
  `AllowExperimentalGuidingCenterCoupling`, so the guard decides from the environment variable
  `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM` alone. The driver prints the acknowledgement
  `GCV-01: -no-gc-override: the driver does not set ECSIM::AllowExperimentalGuidingCenterCoupling ...`.
  It also records, as information only, `driver_sets_gc_coupling_flag` and
  `env_AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM_is_1` in every `<case>.meta.json`. The oracle does not read them.
  Without the option the driver behaves exactly as before: it sets the flag.
* **Reference.** The guard contract in `pic.h`: when any species is a GC species, the run stops unless
  the flag is set or `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1`. An allowed run prints a warning once. For G2,
  the oracle of section 6.
* **Cases.**
  * **G1 (negative):** `env -u AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM mpirun -np 1 amps.exe -out DIR -no-gc-override`.
  * **G2 (positive):** `AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1 mpirun -np 1 amps.exe -out DIR -no-gc-override`,
    followed by `gcv01_oracle.py evaluate`.
* **Acceptance criteria.**
  * **G1:** PASS if the exit status is nonzero **and** stdout or stderr contains the production text
    `guiding-centre species with ECSIM are blocked`. FAIL if the exit status is 0, because the run was not
    blocked. ERROR if the exit status is nonzero without that text (the run stopped for another reason),
    or if an output file is missing.
  * **G2:** PASS if the exit status is 0, the driver acknowledgement is present, the guard warning
    `EXPERIMENTAL guiding-centre + ECSIM coupling explicitly allowed` is present, **and** the oracle status
    of the run is PASS (all four cases, A0 to A6 of section 12). ERROR if the exit status is nonzero, the
    oracle status is ERROR, a file is missing, or the acknowledgement is missing (the option was not
    honoured). FAIL if the oracle status is FAIL, or if the warning is missing (the allowed run did not
    pass through the guard).
  * **Guard result:** PASS if G1 and G2 PASS. ERROR if either is ERROR. FAIL otherwise.
* **Information only (G1).** The node-dump and meta files written. None are expected, because the guard
  runs before the first deposit.
* **Why one rank.** The guard condition depends only on the species table, which is the same on every
  rank. With one rank the check does not depend on how `mpirun` forwards the buffered output of a
  multi-rank job that was aborted. The regular np 1 / np 4 runs (section 9) still exercise the allowed
  path on four ranks, through the driver flag.
* **Expected result (final source).** G1 PASS, G2 PASS.
* **Expected failure modes.**
  * The guard was removed or is not called: G1 FAIL.
  * The environment opt-in is ignored: G2 ERROR (nonzero exit).
  * The guard message was changed: G1 ERROR. The text in `gcv01_checks.py` must then be updated to the
    new production message. That is never a PASS.
  * The guard blocks runs without GC species: not covered here.
* **Artifacts.**
  * `<cfg>/guard/negative_np1/` and `<cfg>/guard/positive_np1/`: `stdout.txt`, `stderr.txt`,
    `run_manifest.json`, and for G2 also `*.rank*.dat`, `*.meta.json` and `result.json`.
  * `<cfg>/guard/result.json`, written by `gcv01_checks.py guard`.
* **Status semantics.** As in section 16.
* **Running.** `run_gcv01.sh ... --build norm --guard`. This runs the regular np runs and then G1 and G2
  with the same executable. `run_gcv01.sh` also accepts `--stage build|run|all`. The default is `all`,
  which is the procedure of section 9, unchanged. `build` and `run` split that procedure for the nightly
  stages (section 18).

## 18. Registration and final-source results (2026-11-27)

Sections 1 to 17 are unchanged. GCV-01 stays a provisional label: the nightly name below is a Makefile
target, not a permanent U/I test ID. This registration supersedes only the sentence in the header that
says GCV-01 is not registered in `MakefileTest/Table`. It is still not in the `src/test` registries.

**Registration.** The `MakefileTest/Table` entry is `Name=test/gc-magnetization-current`
(`Family=pic-field-solver`, `Time=30`). It runs in four stages:

| stage | what it does |
|---|---|
| compile | `cd share/Library/src; make LIB`. Then, for each build in turn (norm, si, norm-moments, si-moments): `rm -rf build srcTemp`, then `run_gcv01.sh --stage build --label nightly --out run_test_gc-magnetization-current/configs --jobs $(TESTCOMPILEJOBS)`. A failed build prints the end of its logs and fails the stage. |
| rundir | checks that the four `configs/nightly_<build>/amps.exe` exist. |
| run | `run_gcv01.sh --stage run --np "1 4"`, with `--guard` for norm, then `gcv01_oracle.py summary` writes `summary.json`. |
| check | `gcv01_checks.py nightly-diff` writes `test_gc-magnetization-current.diff`. |

* **Result file.** The `.diff` is empty only when all four configurations PASS by the configuration
  rule of section 12 (np 1, np 4 and cross-np) and the guard result of section 17 is PASS. Otherwise it
  holds one line per failing criterion or missing file. A missing result is never empty (this was
  checked).
* **Python.** `/usr/bin/python3`, standard library only (3.8.10 was tested).
* **MPI.** `mpirun -np 1` and `mpirun -np 4`, as in section 4, with `OMP_NUM_THREADS=1`. The
  program output goes to files only.
* **Makefile.test.** Regenerated with the `Config.pl -install` recipe:
  `g++ -std=c++14 utility/TestScripts/table_parser.cpp -o table_parser; cp MakefileTest/Table .; ./table_parser 2; rm Table`.

**Final-source run.**

* **Command.** `make test_gc-magnetization-current TESTCOMPILEJOBS=8`, in a private copy of the main tree.
* **Source.** HEAD 5ce1335 plus the uncommitted `src` changes (`git diff -- src` SHA-256 8de3fb73…),
  which include the F18 correction and the D1 guard. SHA-256 of the main production sources:
  * `pic_field_solver_ecsim.cpp`: 21a4685d…
  * `ecsim/get_stencil.cpp`: 4dd6e400…
  * `pic.h`: ebecb47a…
  * `pic_deposition_kernels.h`: 04d0ca4e…
* **Toolchain.** GCC/gfortran 9.4.0, Open MPI 4.0.3.
* **Wall time.** 10.7 min: four builds of 2 to 3 min with `-j8`, plus about 1 min of runs.
* **Evidence.** `test_output/gc_pic/GCV-01/20261128T035343Z_final/` (`final_result.json`, per-run
  `result.json`, `cross_np.json`, `guard/result.json`, logs, `executables_sha256.txt`, `provenance/`).

| configuration | np 1 | np 4 | cross-np | max_rel_err_interior / sheet | M1, M2 |
|---|---|---|---|---|---|
| nightly_norm | PASS | PASS | PASS | 1.04e-14 / 8.9e-16 | n/a |
| nightly_si | PASS | PASS | PASS | 8.99e-15 / 1.0e-15 | n/a |
| nightly_norm-moments | PASS | PASS | PASS | 1.04e-14 / 8.9e-16 | 1.0e-15, 1.1e-15 |
| nightly_si-moments | PASS | PASS | PASS | 8.99e-15 / 1.0e-15 | 1.1e-15, 1.1e-15 |

* **Guard (section 17).**
  * G1 **PASS**: exit status 1, the guard text was present, and no node dump or meta file was written.
  * G2 **PASS**: exit status 0, the acknowledgement and the warning were present, and the oracle PASSed
    all four cases.
* **Nightly result file.** Empty (PASS).
* **Information only.** All 80 node-dump files are bit-identical to the fixed tree of campaign
  20261128T020339Z (same build and np). The deposit is unchanged by F18 and by the guard.

Scope: these PASS results verify one production deposit term and the run-time guard (production
wiring). They are not linked qualification, convergence or validation results, and they say nothing
about the GC mover, the mass-matrix omission (F1) or the field solve.

## 19. Added case (2026-11-29): AMR interface (finding F23, Phase 1c)

Sections 1 to 18 are unchanged, and so are their cases, inputs, criteria and results. This section was written
before the first run of the AMR case; the criteria of section 19.10 are frozen. The case is a GCV-01 sub-case,
not a new test ID.

### 19.1 Purpose

The case checks the cell-centred magnetic field that the production deposit
`PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell` (non-AVX) reads at a guiding-centre (GC) marker when
the marker is next to a 2:1 coarse/fine refinement interface. `ProcessCell` builds the interpolation stencil
with `PIC::InterpolationRoutines::CellCentered::Linear::InitStencil`. Near an interface this stencil comes from
`GetTriliniarInterpolationMutiBlockStencil` and contains cells of a neighbouring block, whose `LocalCellID` is
numbered inside that block. Finding F23: the Phase 1/1b code read B through a pointer cache built from the
marker's own block (cells `iCell±1` only), indexed by that `LocalCellID`, so it read a wrong cell or an unfilled
cache slot at interfaces. The Phase 1c fix reads B through the stencil's own cell pointers. On uniform meshes the
fix is bitwise neutral (the regular cases of sections 1 to 18 are that check).

The B at the marker enters four production terms, which are the observables:

* the GC magnetization (dipole) current `J_c += c m_p × ∇S_c / V`, `m_p = −μ w b(X_p)` (criterion R1);
* the gyrotropic corner moments `RhoUiUj += w μ|B| (δ_ij − b_i b_j) W_c / V` (moments build, R2);
* the GC energy diagnostic `Σ w μ|B|` (R4);
* the full-orbit α matrix (not observed: no full-orbit particles are loaded).

The case separates kernel/formula correctness (the value per marker) from production wiring (the stencil at
the interface, the dump of the marker's own corner nodes after the production exchange, np = 1 and np = 4).
It does not test the coarse/fine coupling of the corner current, the mover, the mass matrix or the field solve.

### 19.2 Production entry points

| role | symbol | file |
|---|---|---|
| deposit (tested) | `ECSIM::ProcessCell`, non-AVX | `src/pic/pic_field_solver_ecsim.cpp` |
| B stencil | `CellCentered::Linear::InitStencil`, `GetTriliniarInterpolationStencil`, `GetTriliniarInterpolationMutiBlockStencil` | `src/pic/pic_interpolation_routines.cpp` |
| GC response current (removed by the observable, 19.6) | `ECSIM::GetGCMagneticFieldAndGradient`, `PIC::GYROKINETIC::Implicit::ComputeImplicitResponse` | ECSIM file, `src/pic/gyro/gc_implicit_response.h` |
| driver call | `ECSIM::UpdateJMassMatrix()` (MPI-only loop) | ECSIM file |
| corner exchange | `PIC::Parallel::ProcessCornerBlockBoundaryNodes()` (periodic mode) | `src/pic/pic_parallel.cpp` |
| mesh | `PIC::BC::ExternalBoundary::Periodic::Init` (non-uniform resolution), `mesh->buildMesh()` | `src/pic/pic_bc_periodic.cpp`, `src/meshAMR/meshAMRgeneric.h` |
| energy diagnostic | global `TotalParticleEnergy` (reduced to rank 0 in `UpdateJMassMatrix`) | ECSIM file |

The driver (`gcv01_amr.h`, included by `main.cpp` when `_GCV01_AMR_MODE_` is ON) calls
`Periodic::ExchangeParticles()` and then `UpdateJMassMatrix()`, the order of `PIC::TimeStep`. It contains no
deposition code and no test-only physics.

### 19.3 Configuration

| build | input | unit | moments |
|---|---|---|---|
| AMR-NORM | `input/test/gc-magnetization-amr-norm.input` | NORM | OFF |
| AMR-NORM-moments | `input/test/gc-magnetization-amr-norm-moments.input` | NORM | ON |
| AMR-SI | `input/test/gc-magnetization-amr-si.input` | SI | OFF |

Each input is the corresponding regular input of section 4 with two changes: `MeshType=non_uniform` (with the
uniform mesh type `InitStencil` always uses the single-block trilinear stencil, so F23 cannot occur), and
`define _GCV01_AMR_MODE_ _PIC_MODE_ON_`. Everything else is as in section 4 (GC model ON, ECSIM, periodic BC,
`BlockCells=8,8,8`, `GhostCells=1,1,1`, centre-based B, AVX OFF, MPI build, debugger ON). Each build is run
with `mpirun -np 1` and `-np 4`, `OMP_NUM_THREADS=1`.

Why periodic. With periodic BC ON, `UpdateJMassMatrix` exchanges the corner data with
`ProcessCornerBlockBoundaryNodes`, which merges only identical corner-node objects (same object on one rank,
the same node of other ranks, periodic image pairs). Without periodic BC it uses `SyncMassMatrix` /
`ProcessBlockBoundaryNodes(BPManager)`, an index-based exchange written for neighbours of equal resolution (it
sends the face nodes of a block to `GetNeibFace(face,0,0)` and adds them at the mirrored indices), which is not
meaningful at a refinement jump. The nightly test `Periodic-BC-NonUniform` shows that the periodic BC accepts a
non-uniform interior.

### 19.4 Mesh

User box `[−24h, 24h]³`, periodic, `L = 48h`. The periodic BC adds a ghost-block layer of 8h and requests the
boundary resolution `(√3+0.1)h` in the outer layers, so the coarse cell is h (blocks of 8h, 6 real blocks per
direction). The resolution request is `(√3+0.1)h/2` where `max_i |x_i| < 6.5h` and `(√3+0.1)h` elsewhere. The
mesh builder evaluates the request at every corner node of a block including its ghost layer, so exactly the
2³ coarse blocks of the cube `[−8h, 8h]³` are refined, into 64 fine blocks of 4h with cell h/2. The real mesh
has 208 coarse and 64 fine blocks, one refinement jump, on the six faces of the cube. The driver checks this
geometry (cell sizes h or h/2, fine blocks inside the cube, coarse blocks outside, block counts, levels
`fine = coarse + 1`, the periodic box) and stops with ERROR otherwise.

Corner nodes and centre nodes are shared only between blocks of the same refinement level
(`meshAMRgeneric.h`, `AllocateBlock`). At the interface the coarse and the fine blocks have separate corner-node
objects, and the exchange never merges them.

### 19.5 Fixture

* **Field.** `B(x) = B0 (b0 + G x/h)` in code units, with `b0 = (1,2,2)/3` and
  `G = (1/64) [[1,2,−1],[−1,−2,2],[2,1,1]]` (trace-free, so div B = 0). B0, μ, h, dt and the NORM scales are those
  of section 5. Over the markers `0.76 ≤ |B|/B0 ≤ 1.58`, and the directions b(X_p) span up to 60°. The driver
  writes `B(x)` at the position `x = xmin + (i+½)dx` of every allocated centre node of every allocated block,
  ghost cells included, into both B buffers, and `E = 0` at every corner node. It then calls the production
  `UpdateData()` and checks that every real cell of every local real block still holds the written value
  bitwise (ERROR otherwise). Ghost-cell nodes whose value then differs from the affine value are counted for
  information.
* **Markers.** One GC electron marker per tested cell, `V = 0`, `v∥ = 0`, `v_drift = 0`, μ of section 5,
  weight `w_p = W0 f_p` with `W0 = n0 h³` and `f_p = 1 + id/64`. 44 markers. For each face of the cube (axis a,
  side s, tangential axes `t1 = (a+1) mod 3`, `t2 = (a+2) mod 3`), coordinates in units of h:

  | group | side of the interface | distance from the plane `x_a = 8s` | stencil in production |
  |---|---|---|---|
  | `C_ms` (3 per face) | coarse block `[8,16]` (s=+1) or `[−16,−8]`, tangential `[0,8]²` | 4/64, 16/64, 28/64 (< ½ coarse cell) | multi-block: fine cells of the cube as coarse support (F23-sensitive) |
  | `C_tl` (1) | coarse | 48/64 | single-block trilinear in the coarse block (control) |
  | `F_cs` (1) | fine block `[4,8]` or `[−8,−4]`, tangential `[−4,0]²` | 8/64 (¼ fine cell) | coarse-block stencil (F23-sensitive) |
  | `F_bl` (1) | fine | 24/64 (¾ fine cell) | blend of the coarse and fine stencils (F23-sensitive) |
  | `F_tl` (1) | fine | 48/64 (1½ fine cells) | single-block trilinear in the fine block (control) |

  Tangential positions: coarse markers in the coarse cells (2,2), (2,5), (5,2), (5,5) of the face block, at
  `(2+19/64, 2+37/64)`, `(2+45/64, 5+13/64)`, `(5+29/64, 2+53/64)`, `(5+11/64, 5+27/64)` (paired with the
  distances in the order of the table); fine markers at `−4 + ½(n + φ)` for the fine cells
  (2,2), (2,5), (5,2) with fractions `(23/64, 41/64)`, `(51/64, 9/64)`, `(33/64, 57/64)`. Two far controls:
  `C_far` at `(12+21/64, −13−5/64, 10+43/64)` and `F_far` at `(−1−19/64, 2+13/64, 45/64)`. All coordinates are
  multiples of h/128. The cells of different markers share no corner position, and coarse and fine marker cells
  are on different tangential ranges; the driver checks that no two marker cells share a corner-node object
  (ERROR otherwise), and the oracle checks that they share no corner position.

### 19.6 Independent reference (oracle)

`gcv01_amr_oracle.py` uses only `amr_faces.meta.json` (fixture parameters) and closed-form formulas. It
re-states the marker table of 19.5 and requires meta.json to match it exactly (R0).

For marker p in a cell of size `h_p` (h/2 inside the cube, h outside) with lower corner `x0 = h_p ⌊X_p/h_p⌋`
and `ξ = (X_p − x0)/h_p`:

```
B_p = B0 (b0 + G X_p/h),  b_p = B_p/|B_p|,  m_p = −μ w_p b_p
S_c = Π_d s_d,  s_d = ξ_d (corner index 1) or 1 − ξ_d (index 0),   W_c = S_c(X_p)
J_M,c = c (m_p × ∇S_c) / V,      V = (h_p L)³
```

Why the reference is exact: the production stencils reproduce an affine field exactly. The trilinear stencil
does, and so does the multi-block stencil: its coarse support points are coarse cell centres, or, inside the
fine region, the average of the 8 fine centres around them, which equals the affine value; the blended stencil
is a convex combination of two exact stencils; the gradient probes of `GetGCMagneticFieldAndGradient` are such
stencils too. So `B_h(X_p) = B(X_p)` up to rounding, and a correct deposit equals the reference up to rounding.

The response current. With `v∥ = 0` and `E = 0` the implicit GC response still deposits
`J_c += q w V̂ W_c / V`, `V̂ = −(dt/2)(μ/m)(b·∇|B|) b + (μ/q)(b × ∇|B|)/|B|` (mirror and ∇B-drift terms), which is
not zero for a varying |B|. It is proportional to `W_c`. Because `Σ_c ∇S_c = 0` and `Σ_c W_c = 1`, for a cell
whose corners receive the contribution of one marker only,

```
R = Σ_c J_c  (response current),      Ĵ_c = J_c − W_c R = J_M,c   (exactly in exact arithmetic).
```

The observable of R1 is Ĵ_c. It isolates the dipole term, which is the only term that uses the B of the
`ProcessCell` stencil. R is reported for information.

Moments (moments build): `RhoUiUj_c = μ w|B_p| (δ_ij − b_i b_j) W_c / V`, `Rho_c = m_e w W_c / V`,
`RhoU_c = 0`. Energy: `E = Σ_p μ w_p |B_p|` (v∥ = 0; the polarization term is zero for E = 0).

### 19.7 Units, frames and time

Cartesian simulation frame, static fields, one `UpdateJMassMatrix()` call at fixed positions. Gaussian inside
ECSIM: NORM uses normalized units with `c = 1` (NORM electron mass `m_e/m_p`, from the fixture's mass scale);
SI uses the oracle's own factors `m → cm ×100`, `T → G ×1e4`, `J/T → erg/G ×1e3`, `kg → g ×1e3`,
`C → statC ×0.1c` with `c = 29979245800 cm/s`, checked for exact equality with the executable's
`ECSIM::LightSpeed` in Phase 2 WI-2. CornerJ is in statA/cm², the
moments in Ba and g/cm³, the energy in erg (SI). The production conversion constants in meta.json are checked
against these (R0).

### 19.8 Deterministic and stochastic controls

Deterministic: closed-form positions, weights and field; no random numbers in the fixture (`rnd_seed(100)` as
in section 8). Bitwise identity between np = 1 and np = 4 is not required.

### 19.9 Procedure and metrics

1. Configure and build each tree (fixed = the working copy; pre1c = the same with the Phase-1c production
   change reverse-applied) with `run_gcv01.sh --build amr-norm|amr-norm-moments|amr-si`.
2. Run `mpirun -np P amps.exe -out DIR`, P ∈ {1, 4}. The driver builds and checks the mesh, writes and checks
   the field, loads and checks the markers, calls `ExchangeParticles()` and `UpdateJMassMatrix()`, and dumps
   the 8 corner nodes of each marker's cell from the marker's own block on its own rank
   (`amr_faces.rank<r>.dat`) and `amr_faces.meta.json`.
3. `gcv01_amr_oracle.py evaluate` and `cross` (np1 vs np4).

Metrics: per marker `e_p = max_{c,k} |Ĵ_c,k − J_M,c,k| / max_{c,k} |J_M,c,k|` (R1), the moments error
normalized by `max |RhoUiUj_oracle|` (R2), the `Rho`/`RhoU` error normalized by `max Rho_oracle` (R3), the
relative energy error (R4), the np1/np4 difference normalized per marker as e_p (R5). Reported for
information: per group maxima, `|R|/J_scale`, the raw error `max|J_c − J_M,c|/J_scale` (which contains R).

### 19.10 Acceptance criteria (frozen before the first run)

`TOL = 1e-10`.

* **R0 (integrity, ERROR if violated):** driver complete; 44 markers before and after the exchange; geometry of
  19.4 (208 coarse, 64 fine real blocks, levels); marker table of 19.5; every marker dumped once with 8
  corners from a block of the expected cell size and level, corner positions as computed by the oracle
  (1e-12 h), no shared corner position; finite values; unit constants (19.7); the measured `|R|/J_scale` does
  not exceed its a-priori bound of 19.11 by more than 1e-6 (relative); every a-priori bound ≤ TOL/10
  ("not decidable" otherwise).
* **R1:** `max_p e_p ≤ TOL` over all 44 markers.
* **R2 (moments build):** moments error ≤ TOL.
* **R3 (moments build):** Rho/RhoU error ≤ TOL.
* **R4:** relative energy error ≤ TOL.
* **R5 (configuration):** np1 vs np4 difference ≤ TOL.

A run is PASS if R1, R4 (and R2, R3 in the moments build) pass; a configuration is PASS if np 1 and np 4 PASS
and R5 passes.

Expected results:

| tree | AMR-NORM | AMR-NORM-moments | AMR-SI |
|---|---|---|---|
| fixed (Phase 1c) | PASS | PASS | PASS |
| pre1c | FAIL: R1 for the groups C_ms, F_cs, F_bl (wrong-cell B, error of order the field variation over the misread distance), R4 (also F24: energy counted 8 times); or ERROR if a stale cache slot is not a valid pointer | as AMR-NORM, and R2 | as AMR-NORM |

The control groups (C_tl, F_tl, C_far, F_far) are expected to agree in both trees (information).

### 19.11 Round-off bound (a priori)

The oracle evaluates, from meta.json only and before comparing, for each marker
`δ_p = ε [C_B β_p A_p + C_K A_p + C_D (Σ_c max_k|J_M,c,k| + 2 R_max)] / J_scale` with `ε = 2⁻⁵³`,
`A_p = c μ w max_c|∇S_c| / V`, `β_p = max|B| over the box X_p ± h / |B_p|`,
`R_max = |q| w L V̂_max / V`, `V̂_max = (dt/2)(μ/m)‖G‖_F B0/h + (μ/|q|)‖G‖_F B0/(h|B_p|)`, and the constants
`C_B = 60` (≤ 16 stencil terms, stored-value rounding, |B| and b), `C_K = 10` (cross product and scalings),
`C_D = 20` (the corner sum, the subtraction, the production W_c). Moments: `ε (2 C_B β + 30)`; Rho: `20ε`;
energy: `ε (C_B β_max + 2N + 10)`; cross-np: `2 max δ_p`. Fixture values: `max δ_p = 2.7e-14`, moments
`2.2e-14`, energy `1.8e-14`, `R_max/J_scale ≤ 0.15` (NORM) and `0.28` (SI; Ω_e dt = 1.76). All are below
`TOL/10 = 1e-11`.

### 19.12 Expected failure modes

* F23 (wrong cell or unfilled cache slot): R1 fails for C_ms, F_cs, F_bl; R2 and R4 follow; possibly ERROR
  (crash) if a stale pointer is invalid.
* Wrong stencil weights at the interface (an interpolation-library defect): R1 fails without F23.
* The B stencil does not reproduce an affine field across the interface (e.g. a fine support average not of
  2×2×2 cells): R1 fails for the interface groups.
* Contamination between markers (a corner receives two contributions): R0 (shared node) or R1.
* Ghost cells overwritten by `UpdateData()` with non-affine values and used by a stencil: R1; the ghost-cell
  count of meta.json tells whether ghost values changed.
* F24 (energy summed once per corner): R4 ratio 8.

### 19.13 Not covered; ECSIM on AMR

* The coarse/fine coupling of the corner current. Corner nodes are not shared across levels, and the exchange
  merges only identical objects, so a current deposited next to an interface stays in the node set of its own
  level; hanging fine nodes are not constrained. The observable of this case does not depend on it, and the
  case says nothing about it.
* The ECSIM field operator on AMR. `ECSIM::Init` (in `PIC::Init_AfterParser`) and `ECSIM::Init_IC` contain no
  refinement-dependent code and run in this driver. `cLinearSystemCornerNode::BuildMatrix` maps a stencil
  element outside the block to `GetNeibFace(face,0,0)` with the index shifted by the block size, which assumes a
  neighbour of the same resolution; `GetStencil` has no refinement handling. The driver option
  `-probe-field-matrix` calls `ECSIM::BuildMatrix()` once after the deposit and records whether it returns
  (`run_gcv01.sh --probe`, on 1 and 4 ranks, `probe_np<P>/probe.json`). This is information only. Status of
  the ECSIM field solve on a mesh with refinement jumps: **SKIPPED / NOT VALIDATED**, whatever the probe shows.
* Edge and corner neighbourhoods of the refined cube (stencils that cross two or three faces): not tested.
* The full-orbit α matrix at the interface: not observed (no full-orbit particles).
* The AVX `ProcessCell` (has the same fix): not built (AVX OFF).

### 19.14 Required data, predecessors, artifacts, status

No external data. Predecessors: the build, and R0. Artifacts:
`<AMPS>/test_output/gc_pic/GCV-01/<UTC timestamp>_amr/<tree>_<build>/` with `config.log`, `build.log`,
`build_manifest.json`, `np<P>/{stdout.txt, stderr.txt, amr_faces.rank*.dat, amr_faces.meta.json, result.json,
run_manifest.json}`, `cross_np.json`, `probe_np<P>/` (when run). Status semantics as section 16. A PASS
verifies the B lookup of one production deposit at a refinement jump; it is not a linked qualification,
convergence or validation result.

### 19.15 Running

```sh
test/srcGCMagnetizationCurrent/run_gcv01.sh --tree <AMPS checkout> --label <fixed|pre1c> \
    --build <amr-norm|amr-norm-moments|amr-si> --out <artifact dir> [--np "1 4"] [--jobs 8] [--probe] [--probe-np "1 4"]
python3 test/srcGCMagnetizationCurrent/gcv01_amr_oracle.py summary --root <artifact dir> --out <artifact dir>/summary.json
```

The AMR builds are not registered in `MakefileTest/Table`.

### 19.16 Results (2026-11-29)

Sections 19.1 to 19.15 are unchanged by these results.

* **Evidence.** `test_output/gc_pic/GCV-01/20261129T094623Z_amr/`: `final_result.json`, `amr/` (AMR case),
  `regular/` (the four configurations of section 4, re-run), `bytecmp/`, `executables_sha256.txt`,
  `campaign.log`, `provenance/` (tree patches, campaign and aggregation scripts).
* **Trees.** Private copies of HEAD e5a1d57 plus the working copy (`git diff HEAD`, SHA-256 ac42edab…).
  *fixed*: the working copy (`pic_field_solver_ecsim.cpp` 38383ab6…). *pre1c*: the same, with the Phase-1c
  production diff of `src/pic` reverse-applied (`p1c_production.patch` f81a1fb5…; ECSIM file ceca0112…). The
  test files are identical in both trees. GCC 9.4.0, Open MPI 4.0.3, `make -j8`, `OMP_NUM_THREADS=1`.

| configuration | np 1 | np 4 | R5 | R1 (all 44 markers) | R2 | R3 | R4 (E_code/E_oracle) |
|---|---|---|---|---|---|---|---|
| fixed AMR-NORM | PASS | PASS | PASS (0) | 5.8e-16 | n/a | n/a | 3.0e-16 (1.000000) |
| fixed AMR-NORM-moments | PASS | PASS | PASS (0) | 5.8e-16 | 6.5e-16 | 0 | 3.0e-16 |
| fixed AMR-SI | PASS | PASS | PASS (0) | 4.8e-16 | n/a | n/a | 1.7e-16 |
| pre1c AMR-NORM | FAIL | FAIL | PASS (0) | 0.197 | n/a | n/a | 7.12 (8.1237) |
| pre1c AMR-NORM-moments | FAIL | FAIL | PASS (0) | 0.197 | 0.299 | 0 (PASS) | 7.12 |
| pre1c AMR-SI | FAIL | FAIL | PASS (0) | 0.197 | n/a | n/a | 7.12 |

A-priori bounds: R1 2.6e-14, R2 2.2e-14, R4 1.8e-14 (all below TOL/10 = 1e-11). TOL = 1e-10.

* **pre1c, per group** (max e_p): C_ms 0.197, F_cs 0.182, F_bl 0.031; the controls C_tl, F_tl, C_far, F_far at
  round-off (≤ 4.5e-16), as in the fixed tree. 28 of the 30 F23-sensitive markers fail. The two others
  (marker 4, F_cs on the +x face; marker 7, C_ms on the −x face) agree because the stale slots of the pointer
  cache they read had last been filled while the neighbouring block of the other level was processed (block
  order), so they happened to hold the right cells. The pre1c results are identical on 1 and 4 ranks (no crash).
  The energy ratio 8.124 = 8 (finding F24, energy counted once per corner) × 1.0155 (F23: wrong |B|).
* **Regular cases (sections 1 to 18).** All eight runs of the four configurations PASS in both trees, and the
  node dumps and meta files of the fixed tree are byte-identical to those of the pre1c tree (8 of 8
  comparisons, 112 files): the fix is bitwise neutral on the uniform mesh.
* **Information.** The response current is 1 to 6 % of J_scale (`|R|/J_scale ≤ 0.059`, a-priori bound 0.15 NORM,
  0.28 SI); without removing it the raw error would be ~5e-3, so the decomposition of 19.6 is needed. After
  `UpdateData()` 20888 of 132736 ghost-cell centre nodes of the real blocks differ from the affine value at their
  own position. The count is consistent with the periodic images at the box boundary plus ghost cells at the
  coarse/fine faces (not resolved node by node); R1 PASS shows that the stencils at the markers do not read them.
* **ECSIM field matrix on AMR (19.13, information only).** `ECSIM::Init` and `Init_IC` complete on the AMR
  mesh. `ECSIM::BuildMatrix()`: np 1 returned after 48 s; np 4 stopped with SIGSEGV (rank 2, AMPS signal
  handler, exit code 1). Status of the ECSIM field solve on a mesh with refinement jumps: **SKIPPED / NOT
  VALIDATED**; the layout-dependent crash is a production defect report, not a GCV-01 result.

Scope: these results verify the B lookup of the production GC deposit (dipole current, p⊥ moments, energy
diagnostic) at a 2:1 refinement jump. They are not linked qualification, convergence or validation results.

## Phase 2 stencil cache control

The S₂ build compares the cached and uncached production field gathers
at 56 points across the eight real blocks. It samples the magnetic ramp,
its analytic spline gradient, and two distinct nonuniform electric time
levels. Points include a spline knot followed by the same cell's
interior, a change of cell, and the exact upper block face. The test
requires bitwise equality at every point. The regular GCV-01 cases then
reload their own fields and independently score the resulting current.
