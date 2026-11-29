# PIC deposition tests

`CORE-PIC-DEPOSITION-001` qualifies the dependency-light deposition contract
shared with `CornerBased::InitStencil`. Coordinates are dimensionless cell
coordinates; corner `ix+2*iy+4*iz` receives the tensor-product CIC shape.
Outputs are represented nodal charge and `q*v`, before division by a mesh dual
volume.

The cell-crossing case uses a finite-volume segment current. If `Q_i` is CIC
charge on node `i`, its edge current is built from the prefix of
`Q_i(new)-Q_i(old)`, giving
`dQ_i/dt + I_(i+1/2)-I_(i-1/2)=0` to roundoff even when the segment crosses
several cells. This current is intentionally distinguished from ECSIM's
point-current/susceptibility deposition; the test does not claim that an
implicit point current is an Esirkepov current.

The owner is nonexclusive. `run_test.py` compiles `test_deposition.cpp` and
`test_magnetization_current.cpp` with `native/test_main.cpp` into one private
executable below `work_dir` (`cxx -std=c++17 -O2 -Wall -Wextra -Wpedantic
-Werror`). It never runs `Config.pl` and never touches the root `build/`.

Run from the repository root:

```sh
python3 src/test/run_tests.py --config test/qualification-machine/passion.json \
  --test CORE-PIC-DEPOSITION-001
```

## Case inventory

| Case | What | Where |
|---|---|---|
| `PIC-DEPOSITION-ANALYTIC-001` | One particle reproduces hand-computed tensor-product weights | `test_deposition.cpp` |
| `PIC-DEPOSITION-TOTALS-001` | Total charge and `q*v` preserved | `test_deposition.cpp` |
| `PIC-DEPOSITION-CONTINUITY-001` | Segment current closes nodal continuity across cells | `test_deposition.cpp` |
| `PIC-DEPOSITION-INVALID-001` | Typed rejection for weights and segments | `test_deposition.cpp` |
| `PIC-DEPOSITION-GRADIENT-FD-001` | `grad S_c` equals exact differences of `TrilinearWeights` | `test_magnetization_current.cpp` |
| `PIC-DEPOSITION-MAGNETIZATION-PARTITION-001` | `sum grad S_c = 0`, `sum K_c = 0`, `(1/2) sum x_c x K_c = m` | `test_magnetization_current.cpp` |
| `PIC-DEPOSITION-MAGNETIZATION-ADJOINT-001` | `sum K_c.E_c = m.(curl E_h)(X)` | `test_magnetization_current.cpp` |
| `PIC-DEPOSITION-MAGNETIZATION-LATTICE-001` | Dipole sub-lattice gives the exact current `mu n0 a y` | `test_magnetization_current.cpp` |
| `PIC-DEPOSITION-MAGNETIZATION-INVALID-001` | Typed `Status` for every invalid input, with no partial writes | `test_magnetization_current.cpp` |
| `PIC-DEPOSITION-GRADIENT-FACE-001` | Faces/edges/vertices and tolerance-outside inputs give clipped one-sided values | `test_magnetization_current.cpp` |

## Shape gradient and guiding-centre magnetization current

### Production capability

These cases check two header-only kernels in `src/pic/pic_deposition_kernels.h`:

```text
TrilinearWeightGradients(xi, h, G):       G[c][d] = dS_c/dx_d(X)      [1/length]
DepositMagnetizationCurrent(xi, h, m, K): K[c]    = m x grad S_c(X)   [m/length]
S_c = s_x(ix) s_y(iy) s_z(iz),  s(0) = 1-u,  s(1) = u,  c = ix + 2 iy + 4 iz
dS_c/dx_d = sigma_d(c)/h_d * prod_{e!=d} s_e(c),  sigma_d = +1 if bit d of c is set, else -1
```

`xi` is accepted in `[-tol, 1+tol]^3`, with `tol = 32e-15`. It is then clipped
to `u` in `[0,1]^3`. `h` holds the physical cell sizes, and any consistent
length unit can be used.

`ECSIM::ProcessCell` (`src/pic/pic_field_solver_ecsim.cpp`, non-AVX path)
calls `DepositMagnetizationCurrent` for each guiding-centre (GC) marker with
the moment `m_p = -mu_p w_p b_p`. It adds `c * sum_p K_c / V` to the corner
current, using the Galerkin form `V_c J_c = int S_c curl M dV = m x grad S_c`.

**Scope.** These cases test only the production kernels themselves. They do
not exercise the ProcessCell side of the deposit:

- the moment sign;
- the lexicographic-to-`CornerData` corner map;
- the `c/V` factor and unit conversion;
- the caller's reconstruction of `xi`, which must stay within the `32e-15`
  domain tolerance;
- device (CUDA) compilation.

These remain open in `source_traceability.json` (`pic-core` gaps).

### Rules shared by the six cases

- **No input data.** The cases need no external data, configuration or MPI.
- **Seeded samples.** Each randomized case uses its own fixed
  `std::mt19937_64` seed, `20261127001`–`20261127006`. A sample is
  `ldexp(engine() >> 11, -53)`, so the inputs do not depend on the standard
  library's distribution code. The cases are deterministic.
- **Tolerances.** Each limit is a stated multiple of an a-priori worst-case
  rounding bound, where `u = 2^-53` is the binary64 unit roundoff.
- **Metrics.** Observed maxima are printed as `METRIC <case> <name>=<value>
  limit=<limit>` lines in `deposition-output.txt`.
- **Status.** A case reports `PASS` only if every assertion holds. A violated
  identity is `FAIL`. A compiler failure is `FAIL` for every selected case. An
  infrastructure exception is `ERROR`.
- **Thresholds.** None of the original four cases' thresholds were changed.

### `PIC-DEPOSITION-GRADIENT-FD-001`

- **What.** Checks `G` against finite differences of the separately
  implemented production `TrilinearWeights`.
- **How.** The case uses 2000 interior points `xi` in `[1/8, 7/8]^3`. Each
  `h_d` is drawn log-uniformly from `1e-3` to `1e3`, so sizes are anisotropic
  up to a ratio of `1e6`. The oracle is

  ```text
  FD_c,d = [S_c(xi + delta e_d) - S_c(xi - delta e_d)] / ((xi_d^+ - xi_d^-) h_d),   delta = 1/8
  ```

  It uses the realized step. `S_c` is linear in `xi_d` when the other
  coordinates are fixed, so the difference has no truncation error.
- **Acceptance.** `|G - FD| <= 1e-13 / h_d`. The rounding bound is about
  `36u = 4.0e-15` (relative to `1/h_d`), so the margin is 25x. The observed
  maximum was `6.1e-16`.
- **Why.** Detects a wrong sign, corner order, axis-to-`h` mapping or
  derivative factor in the gradient.

### `PIC-DEPOSITION-MAGNETIZATION-PARTITION-001`

- **What.** Checks three identities that follow from CIC partition of unity
  and linear reproduction:

  ```text
  sum_c grad S_c = grad(sum_c S_c) = 0
  sum_c K_c = m x sum_c grad S_c = 0                         (a dipole carries no net current)
  sum_c x_c,i dS_c/dx_j = delta_ij  =>  (1/2) sum_c x_c x K_c = (1/2)(3m - m) = m
  ```

  The third line holds because `x x (m x g) = m (x.g) - g (x.m)`. It means the
  deposited corner currents carry exactly the marker's magnetic moment. Here
  `x_c = (ix h_x, iy h_y, iz h_z)` in the cell-origin frame. The result does
  not depend on the origin because `sum K_c = 0`.
- **How.** 2000 samples. Each coordinate is exactly 0 (15 %), exactly 1
  (15 %) or interior, so faces, edges and vertices are included. `h` is
  log-uniform from `1e-2` to `1e2`. `m` is random with magnitude between
  `1e-6` and `1e6`.
- **Acceptance.** Each check uses the exact sum of absolute values as its scale:

  | Identity | Scale | Limit | Rounding bound |
  |---|---|---|---|
  | `sum_c grad S_c = 0` | `2/h_d` | `1e-14 * scale` | about `20u` |
  | `sum_c K_c = 0` | `2(abs(m_j)/h_k + abs(m_k)/h_j)` | `1e-14 * scale` | about `12u` |
  | `(1/2) sum_c x_c x K_c = m` | `max(abs(m_i)) (sum_d h_d)(sum_d 1/h_d)` | `1e-13 * scale` | about `22u` |

  Observed maxima were `1.3e-16`, `1.6e-16` and `1.1e-16`.
- **Why.** A zero-net-current check alone would accept an overall factor or a
  sign error. The first-moment check rejects both.

### `PIC-DEPOSITION-MAGNETIZATION-ADJOINT-001`

- **What.** Checks the adjoint identity

  ```text
  sum_c K_c . E_c = m . (curl E_h)(X),   E_h = sum_c E_c S_c
  ```

  It follows from `m.(g x E) = E.(m x g)`. It is the field–particle energy
  exchange of the deposit.
- **How.** 2000 samples drawn as in the partition case, with corner fields of
  magnitude `1e-6` to `1e6`. There are two independent oracles:
  - **Random corner field `E_c`.** `E_h` is recoded in the monomial basis
    `a0 + a1 u + a2 v + a3 w + a4 uv + a5 uw + a6 vw + a7 uvw`. The
    coefficients come from inclusion–exclusion of the corner values. The curl
    uses analytic derivatives, `d/dx_d = (1/h_d) d/du_d`. This is a different
    algebraic form from the kernel's tensor product.
  - **Affine field `E = E0 + G x` sampled at the corners.** The trilinear
    interpolant reproduces it, so the closed-form constant is
    `curl E = (G_zy - G_yz, G_xz - G_zx, G_yx - G_xy)`. No interpolant code is
    involved.
- **Acceptance.** `|lhs - rhs| <= 1e-12 * A`, with
  `A = max(abs(m_i)) * max(abs(E_c,i)) * sum_d 1/h_d`. The worst-case bound,
  dominated by the 8-term alternating `a7`, is about `480u A = 5.3e-14 A`. The
  observed maxima were `1.4e-15 A` (random field) and `4.7e-16 A` (affine
  field).
- **Why.** Detects any single wrong component, sign or corner of the cross
  product. These errors would make the GC current inconsistent with the
  interpolated field that drives the mover.

### `PIC-DEPOSITION-MAGNETIZATION-LATTICE-001`

- **What.** Checks the physical oracle of the deposit. A GC density
  `n(x) = n0(1 + a x)` with uniform `mu` and `b = z` has

  ```text
  M = -mu n(x) z,   J = curl M = (0, -dM_z/dx, 0) = (0, mu n0 a, 0)     (SI, c = 1)
  ```

  This is the diamagnetic current `mu b x grad n`.
- **How.**
  - **Mesh.** A chain of `6 x 2 x 2` cells, open in x and periodic in y and z.
    Cell sizes are `h = (0.5, 1.25, 0.2) m` and the chain starts at
    `x = 0.75 m`.
  - **Markers.** Each cell holds a `4 x 3 x 2` midpoint sub-lattice
    `xi = ((p+1/2)/4, (q+1/2)/3, (r+1/2)/2)`. Each marker has weight
    `w = n(x_p) dV`, with `dV = V/24`, and moment `m = -mu w z`. The values are
    `mu = 1.7 A m^2`, `n0 = 3 m^-3` and `a = 0.2 m^-1`.
  - **Assembly.** CIC-consistent: corner `c` of cell `(i,j,k)` goes to node
    `(i+ix, (j+iy) mod 2, (k+iz) mod 2)`. Each node sum is divided by
    `V = h_x h_y h_z`.
  - **Why the result is exact.** `M_z dS/dx` is linear in x and multilinear in
    y and z within each cell. The midpoint sub-lattice integrates it exactly.
    The y-derivative terms cancel between the two periodic y cells.
  - **Expected values.**
    - Every interior node (`1 <= i <= 5`) has `J = (0, mu n0 a, 0) = (0, 1.02, 0)`.
    - The end nodes carry the discrete surface current `M x n_out`:
      `J_y = +mu n0 (1 + a xbar_0)/h_x` and `-mu n0 (1 + a xbar_5)/h_x`, where
      `xbar` is the end-cell centre.
    - `J_z = 0` exactly.
    - The net chain current is zero.
- **Acceptance.**
  - `J_x` and `J_y` must be within `1e-13 * S_d`, with the a-priori absolute
    scale `S_d = 2 mu n0 (1 + a x_max)/h_{y,x}`. The recursive-sum bound is
    about `200u S_d`, from 192 contributions per node.
  - `J_z` and its net sum must be exactly zero.
  - The observed interior `J_y` is `1.02 +- 8e-15`, an error of
    `2.4e-16 S_d`.
- **Why.** Ties the kernel to the continuum physics `J = curl M`. It also
  checks the sign convention that the ECSIM caller relies on:
  `J_y = +c mu dn/dx` for `b = z`.

### `PIC-DEPOSITION-MAGNETIZATION-INVALID-001`

- **What.** Checks the documented typed rejections of both kernels. Every
  output is filled with a sentinel first, and every rejected call must leave
  all 24 values unchanged. There are 125 sentinel-checked calls plus two
  null-output calls.
- **How.** Each fault is applied to one axis at a time:

  | Input | Fault values | Expected `Status` |
  |---|---|---|
  | `xi` | NaN, `+inf`, `-inf` | `InvalidArgument` |
  | `h` | NaN, `+inf`, `-inf`, `0`, `-0`, `-1`, `-denorm_min` | `InvalidArgument` |
  | `moment` | NaN, `+inf`, `-inf` | `InvalidArgument` |
  | Pointers | null `xi`, `h`, `moment` or output | `InvalidArgument` |
  | Explicit `tolerance` | NaN, `inf`, `-1e-15` | `InvalidArgument` |
  | `xi` outside the domain | `nextafter(-tol, -1)`, `-1e-13`, `-0.5`, `-1e300`, `nextafter(1+tol, 2)`, `1+1e-13`, `1.5`, `1e300` | `OutsideDomain` |

  A positive control then checks that a valid call overwrites every sentinel.
- **Why.** ProcessCell exits on any non-`Success` status, so the status types
  must be correct. A partial write would corrupt the accumulated corner sums.

### `PIC-DEPOSITION-GRADIENT-FACE-001`

- **What.** Checks the one-sided values that clipping is meant to produce.
- **How.** There are three parts:
  - **(a) Exact vertex values.** Hand-derived dyadic tables at `xi = 0` and
    `xi = 1` with `h = (2, 4, 1/2)`. At `xi = 0` only `S_0`, `S_1`, `S_2` and
    `S_4` have nonzero gradients. At `xi = 1` only `S_7`, `S_6`, `S_5` and
    `S_3` do. The case also checks `K = m x g` for `m = (1, 2, 3)` at
    `xi = 0`. All of these use equality with tolerance 0.
  - **(b) One-sided differences.** 1000 points with at least one coordinate
    exactly 0 or 1, with `h` from `1e-3` to `1e3`. The oracle is a forward
    difference at 0, a backward difference at 1, and a central difference in
    the interior, all with step `1/8`. The limit is `1e-13/h_d` (bound about
    `80u`; observed `8.3e-16`).
  - **(c) Clipping.** Each face coordinate is replaced by a value just outside
    the cell but within tolerance: `-0`, `-16e-15` or `-tol` for 0, and
    `1+16e-15` or `1+tol` for 1. Both `G` and `K` must equal the clipped
    values exactly.
- **Why.** Guards the clip that prevents roundoff at a face from producing a
  negative shape or an extrapolated gradient. It also guards the exact
  acceptance boundary.

### Sensitivity check

During development only, the six cases were run against scratch copies of the
header, each with one deliberate defect. These runs are not registered cases.
Every defect made at least one case FAIL:

- flipped cross-product sign, globally or in one component;
- y/z corner-bit swap;
- wrong `h` axis;
- a 0.5 gradient factor;
- removed clipping;
- widened domain tolerance;
- a partial write before validation.
