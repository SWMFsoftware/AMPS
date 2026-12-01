# Guiding-centre implicit-response kernel tests (gate K1)

`CORE-GYRO-IMPLICIT-RESPONSE-001` is gate **K1** of
[`src/pic/gyro/PHASE1_DESIGN.md`](../../../../pic/gyro/PHASE1_DESIGN.md)
(section 5). It verifies the header-only production kernel
[`src/pic/gyro/gc_implicit_response.h`](../../../../pic/gyro/gc_implicit_response.h)
stand-alone, against oracles that do not reuse the kernel's arithmetic.

The owner is nonexclusive, `unit` level, in the `nightly` and `extended`
campaigns:

- `run_test.py` compiles `test_gc_implicit_response.cpp` with
  `native/test_main.cpp` into one private executable below `work_dir`
  (`cxx -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -I src/pic/gyro`).
- It never runs `Config.pl`, never touches the root `build/`, and links no
  AMPS object.
- The header declares `extern bool PolarizationEnabled;`. The production
  definition is in `gyro_mover.cpp`, which is not linked, so the test file
  defines it (`= true`, the production default). The kernel functions take the
  switch as an argument and do not read the variable.
- Each result records the header's SHA-256 (`metrics.kernel_sha256` and the
  first line of `gyro-implicit-output.txt`).

Run from the repository root:

```sh
python3 -B src/test/run_tests.py --config test/qualification-machine/passion.json \
  --test CORE-GYRO-IMPLICIT-RESPONSE-001 --output-dir test_output/core-gyro-implicit-<UTC> --jobs 1
```

## Scope

**Tested.** The kernel functions `ComputeLocalGeometry`,
`ComputeImplicitResponse` and `Evaluate` (`namespace
PIC::GYROKINETIC::Implicit`) implement PHASE1_DESIGN.md sections 2.1-2.3:

```text
B* = B + (m v_par^n/q) curl b,  B*par = b.B*,  E* = E - (mu/q) grad|B|
v_bar = v_par^n + (dt/2)(q/m)(B*.E*)/B*par = p_hat + a.E
V_bar = v_bar B*/B*par + (E* x b)/B*par + v_pol = V_hat + A E
v_pol = (m/(q|B|^2 theta dt))(I - bb)(E - E^n)          (switchable)
```

Here `E = E^{n+theta}` and `gradB[i][j] = d_i B_j`.

**Not tested.** Everything outside the kernel:

- the L1 field access (`GetGCMagneticFieldAndGradient`, `GetGCElectricField`);
- the ECSIM deposit (`ProcessCell`) and the push (`Mover_ECSIM_Implicit`);
- unit conversion;
- the end-to-end gates GCV-03/04/05.

The omitted `db/dt` term (section 2.4) is not tested either. A PASS here is
kernel verification, not linked-runtime qualification.

## Shared rules

- **Units.** The kernel works in SI-form code units. Randomized cases
  alternate two magnitude sets:
  - NORM-like: `q = +-1`, `m` from 5e-4 to 1, `|B|` from 0.1 to 10, `L` from
    1 to 1e3, `v_th` from 1e-3 to 0.3;
  - SI-like: `q = +-e`, `m = m_e` or `m_p`, `|B|` from 1e-9 to 1e-4 T, `L`
    from 1e3 to 1e7 m, `v_th` from 1e4 to 1e7 m/s.

  `Omega dt` runs from 0.1 to 1e3, `theta` is 1/2 or U(0.5, 0.95), and
  `div B = 0`.
- **Combinations.** Charge sign and polarization on/off alternate so that
  every combination is sampled.
- **Conditioning.** `v_par` is reduced until `B*par >= |B|/2` and
  `|B*| <= 2|B|`. This bounds the conditioning `kappa = |B*|/B*par` by 4.
- **Frame and time.** One Cartesian frame. Only `dt` carries time.
- **Determinism.** Each case has its own `std::mt19937_64` seed
  (`20261127101` to `20261127110`). Samples are `ldexp(engine() >> 11, -53)`,
  so the inputs do not depend on library distributions.
- **Oracles.** The oracles run in `long double` from the same binary64 inputs.
- **Acceptance (frozen K1).** `|kernel - oracle| <= 1e-12 * S`, where `S` is an
  a-priori magnitude of the terms that form the compared quantity. The kernel's
  rounding bound is about `30 u kappa S <= 1.3e-14 S` (`u = 2^-53`); the
  long-double oracle adds `<= 1e-17 S`.
- **Scales.** `G = max|gradB_ij|`, `c = m v_par/q`, `k = q dt/(2m)` and
  `c_P = m/(q|B|^2 theta dt)`:

  | Scale | Definition |
  |---|---|
  | `S_B*` | `max abs(B_i) + abs(c) 6G/abs(B)` |
  | `S_h` | `S_B*/B*par` |
  | `S_a` | `abs(k) S_h` |
  | `S_A` | `abs(k) S_h^2 + 1/B*par + abs(c_P)` |
  | `S_E*` | `max abs(E_i) + abs(mu/q) 3G` |
  | `S_vbar` | `abs(v_par) + 3 abs(k) S_h S_E*` |
  | `S_V` | `S_vbar S_h + 2 S_E*/B*par + 3 abs(c_P)(max abs(E_i) + max abs(E^n_i))` |
  | grad\|B\| scale | `3G` |
  | curl b scale | `6G/abs(B)` |

- **Status.** `PASS` means every assertion of the case held. A violated
  identity or a status mismatch is `FAIL`. A compiler failure is `FAIL` for
  every selected case. An adapter or infrastructure exception is `ERROR`.
  Observed maxima are `METRIC` lines in `gyro-implicit-output.txt`; status
  mismatches are `MISMATCH` lines.
- **Data.** No external data, configuration, MPI or predecessor gate.

## Cases

| Case | What | Oracle |
|---|---|---|
| `GYRO-IMPLICIT-JACOBIAN-FD-001` | `A = dV_bar/dE`, `a = dv_bar/dE` | central differences of a direct section 2.2 evaluation |
| `GYRO-IMPLICIT-ENERGY-IDENTITY-001` | section 2.3 energy identity; polarization residual | exact identity |
| `GYRO-IMPLICIT-ECSIM-ALPHA-001` | `(q dt/2m) alpha - A` | closed-form remainder |
| `GYRO-IMPLICIT-GEOMETRY-ANALYTIC-001` | `grad\|B\|`, `curl b`, `B*`, `B*par`, vacuum `b.curl b = 0` | analytic and complex-step derivatives |
| `GYRO-IMPLICIT-UNIFORM-LIMIT-001` | uniform-B `A`, `V_bar`, `v_pol` | closed form |
| `GYRO-IMPLICIT-REJECT-FIELD-001` | `ZeroMagneticField`, `NonPositiveBstarPar` | constructed states |
| `GYRO-IMPLICIT-REJECT-ARGUMENT-001` | `InvalidArgument` domain | documented contract |
| `GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001` | `NonFiniteInput` | documented contract |
| `GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001` | `NonFiniteOutput`; Success implies finite outputs | documented contract |
| `GYRO-IMPLICIT-EVALUATE-001` | `Evaluate`, stored `p_hat`, `V_hat`, `B*`, geometry | affine sum and direct evaluation |

### `GYRO-IMPLICIT-JACOBIAN-FD-001`

- **Oracle.** The section 2.2 equations, coded directly in `long double`: `E*`
  first, then `v_bar`, then `V_bar`, with `v_pol` as a projection
  `(E - E^n) - b(b.(E - E^n))`. It does not use the section 2.3 split. The
  geometry comes from the vector identity
  `curl(B/|B|) = (curl B - grad|B| x b)/|B|` and `grad|B| = (gradB.B)/|B|`.
- **How.** `V_bar(E)` is affine, so the central difference
  `[V(E0 + s e_j) - V(E0 - s e_j)]/(realized 2s)` has no truncation error. Two
  steps, `s = S` and `s = 1024 S`, show this, where
  `S = S_E* + |B| S_V(E0)`. There are 2000 states.
- **Acceptance.** `|A_ij - FD| <= 1e-12 S_A` and `|a_j - FD| <= 1e-12 S_a`.
  Observed: `8.3e-16` and `4.2e-16`.

### `GYRO-IMPLICIT-ENERGY-IDENTITY-001`

- **What.** With `v^{n+1} = 2 v_bar - v^n`:

  ```text
  q E.V_bar = m v_bar (v^{n+1} - v^n)/dt + mu V_bar.grad|B|      (polarization off)
  q E.V_bar - [same right side] = q E*.v_pol                     (polarization on)
  ```

  The second line holds because `E*.(E* x b) = 0`.
- **How.** 2000 states, each evaluated with polarization off and on, from
  `Evaluate` outputs. `grad|B|`, `E*` and `v_pol` come from the independent
  oracle, so a wrong kernel `grad|B|` also fails.
- **Acceptance.** `|lhs - rhs| <= 1e-12 T`, where
  `T = 3|q| max|E_i| S_V + 4 m S_vbar^2/dt + 9 mu G S_V`. Observed: `1.1e-16`
  (off) and `8.5e-17` (on). The parallel-work share of `T` ranges from
  `2e-11` to `0.15`; it is informational.
- **Limitation.** The identity cannot detect a wrong overall coefficient of the
  `E* x b` drift, because that term does no work against `E*`. The Jacobian,
  uniform-limit and ECSIM-alpha cases cover it.

### `GYRO-IMPLICIT-ECSIM-ALPHA-001`

- **What.** At `theta = 1/2`, uniform B, `mu = 0`, `v_par = 0`, with
  polarization on:

  ```text
  (q dt/2m) alpha - A = -(I - bb)/(|B| beta (1+beta^2)) + [b]x/(|B|(1+beta^2))
  beta = q dt |B|/(2m)  (signed),   [b]x v = b x v
  ```
- **How.**
  - `alpha` is transcribed from the non-AVX `ECSIM::ProcessCell` (`c0`, `P`,
    `BB`, `alpha[0..8]`, with `B` already divided by `c = 1`).
  - A transcription self-check requires
    `alpha (I + beta [b]x) = I <= 1e-12 * 3(1+|beta|)`; observed `6.7e-17`.
  - `Omega dt` takes the grid `{0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000}`
    plus 100 log-uniform values in `[0.5, 1e3]`. Each runs with 10 random `b`,
    both charge signs and both magnitude sets: 4440 matrices.
- **Acceptance.** `<= 1e-12 (max|k alpha_ij| + max|A_ij|)`. The `bb` parts are
  of size `beta/|B|` and cancel exactly, so the bound is relative to these term
  magnitudes, not to the remainder itself, which decays as `(Omega dt)^-3`.
  Observed: `6.5e-16`.
- **Decay (informational).**
  `max|k alpha - A|/max|A| * (Omega dt)^3` lies between 8.0 and 13.7 at
  `Omega dt = 1e3`, consistent with the `~9.3 (Omega dt)^-3` of Appendix A.4.

### `GYRO-IMPLICIT-GEOMETRY-ANALYTIC-001`

- **Fields.** Each field is evaluated at 250 points in each magnitude set,
  with `gradB` supplied analytically:

  | Field | `B` | Expected geometry |
  |---|---|---|
  | (a) Vacuum toroidal | `B0 R0 phi_hat/r` | `grad\|B\| = -B0 R0 (x, y, 0)/r^3`, `curl b = z/r` |
  | (b) Linear slab | `B0(1 + x/L) z` | `grad\|B\| = (B0/L, 0, 0)`, `curl b = 0` |
  | (c) Helical with guide field | `(B1 sin kz, B1 cos kz, Bg)` | `curl b = k B1 (sin kz, cos kz, 0)/\|B\|`, `b.curl b = k B1^2/\|B\|^2` |
  | (d) Vacuum dipole | dipole | `grad\|B\|` from `grad\|B\|^2/(2\|B\|)`, `curl b = b x grad\|B\|/\|B\|` |

- **Second oracle.** Complex-step derivatives
  `d_i f = Im f(x + i h e_i)/h` of `|B(x)|` and `b(x) = B(x)/|B(x)|`, with
  `h = 1e-40 L`. There is no subtraction, so no cancellation. The same
  derivatives check the hand-derived `gradB` fixture to `6e-19 G`.
- **Checks.**
  - `|B|`, `b`, `grad|B|` and `curl b`, each against both oracles.
  - `B*` and `B*par` at a random `v_par` with `|c| 6G/|B| <= |B|/2`. This
    includes `B*par` from the complex-step curl b, which is the "B*par from a
    finite-difference curl b" check of the K1 row.
  - For (a) and (d), the vacuum property: `b.curl b = 0`, so
    `B*par = |B|` for every `v_par`.
  - For (c), the twist `b.curl b`.
- **Acceptance.** `1e-12` of the stated scales. Every observed maximum is
  `<= 4.3e-16`.

### `GYRO-IMPLICIT-UNIFORM-LIMIT-001`

- **What.** With `gradB = 0`:
  - `A = k bb + X_b/|B| + c_P (I - bb)`, where `X_b E = E x b`;
  - `a = k b`;
  - `V_bar = v_bar b + E x b/|B| + v_pol`, where `v_bar = v^n + k b.E`.
- **How.** 1000 states, both polarization states. `v_pol` is checked three
  ways: as `V_on - V_off`, as `A_on - A_off = c_P(I - bb)` and as
  `V_hat_on - V_hat_off = -c_P(I - bb)E^n`. Exact numeric equalities are also
  required:
  - `p_hat == v^n`, `B* == B` and `B*par = |B|`;
  - outputs bitwise independent of `mu`, which enters only through products
    with `grad|B| = 0`.
- **Acceptance.** Observed maxima are `<= 6.3e-16` of the scales.

### `GYRO-IMPLICIT-REJECT-FIELD-001`

There are 460 status checks:

- **Zero field.** `B` equal to `+-0` in all 8 signed-zero patterns, with zero
  and nonzero `gradB`. Both functions, both polarization states, must return
  `ZeroMagneticField`.
- **Exact `B*par` values.** The dyadic state `B = (0,1,0)`, `d_z B_x = 1` gives
  `b = curl b = y` exactly and `B*par = 1 + m v/q` exactly. The case tests
  `B*par = 0` and `-1` for both charge signs (must give `NonPositiveBstarPar`)
  and `1/2` and `3/2` (must give `Success`, with `B*par` exact).
- **Random helical states.** 400 states with
  `(m v/q) b.curl b = -lambda |B|`. The values
  `lambda = 1 + 1e-6, 1.5, 10, 1e6` must be rejected; `lambda = 1/2` must be
  accepted.

### `GYRO-IMPLICIT-REJECT-ARGUMENT-001`

K1 v2 keeps the existing case IDs. This case runs 58 checks with
polarization off and on. These must return
`InvalidArgument`:

- null `B` or `gradB` (both functions);
- `dt`, `theta` or `m` in `{0, -0, -denorm_min, -1 (or -0.5 for theta)}`;
- `q` in `{0, -0}`;
- `mu` in `{-denorm_min, -1}`;
- a null `E^n` with polarization enabled.

Positive controls must return `Success`:

- `theta` in `{1/4, 1, nextafter(1,2), 2}` in the local response
  algebra with both polarization settings;
- null `E^n` with polarization off;
- `theta = nextafter(1,0)`;
- `mu = 0` and `mu = -0` (not `< 0`);
- `q > 0`;
- the base state.

The full GC/ECSIM step accepts $1/2 \leq \theta \leq 1$. GCV-19 exercises
the linked time step and checks rejection outside that interval. The
uniform-field case tests the polarization equation at both endpoints
and samples intermediate values.

### `GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001`

There are 162 checks. NaN, `+Inf` and `-Inf` are applied in turn to each
`B_k`, each `gradB_ij` (both functions), `v_par`, `q`, `dt`, `theta`, `m`,
`mu` and `E^n_k`.

- **Expected `NonFiniteInput`.** This follows PHASE1_DESIGN.md section 3 and
  the K1 contract "NaN/Inf inputs -> NonFiniteInput". The kernel's own
  `Status` comment lists `InvalidArgument` for "non-positive dt/theta,
  q == 0, m <= 0, mu < 0", and NaN satisfies
  none of these.
- **Ambiguous inputs.** `-Inf` in `dt`, `theta`, `m` or `mu`, and
  `theta = +Inf` with polarization, violate a documented domain predicate and
  are also non-finite. The contract does not order the two rules, so either
  typed status is accepted. The observed status is recorded as an `OBSERVED`
  line; it is `InvalidArgument` for all 9.
- **Unused `E^n`.** A non-finite `E^n` with polarization off is unused and must
  give `Success` with finite outputs.

### `GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001`

- **Contract.** PHASE1_DESIGN.md section 3: "a non-finite input or output is a
  typed Status". A `Success` must therefore carry only finite fields, and a
  rejection must not name a condition that does not hold.
- **Exact overflow probes.** These finite inputs must return
  `NonFiniteOutput`:
  - `c_P = 2e400` (the polarization tensor overflows);
  - `m v/q = 1e309` (`B*` overflows);
  - `P E^n` about `2e310` (`V_hat` overflows);
  - `(dt/2)(mu/m) B*.grad|B|` about `5e310` (`p_hat` overflows);
  - `d_i b_j = 1e350` (geometry overflows).
- **Representable `|B|` with overflowing `B.B`.** For `|B| = 1e155` and
  `1e200`, either a correct `Success` (finite, unit `b`) or `NonFiniteOutput`
  is accepted.
- **Invariant.** Over 2000 randomized extreme-but-finite inputs (magnitudes
  `1e-160` to `1e300`), `Success` must imply finite outputs from both
  functions.

### `GYRO-IMPLICIT-EVALUATE-001`

1000 states, each with three `E` values (`E`, `-0.37 E`, `1e3 E`):

- **Affine sum.** `Evaluate` equals `p_hat + a.E` and `V_hat + A E`, summed in
  `long double` from the stored coefficients. The scale is the absolute-term
  sum, with bound `gamma_4`; observed `2.5e-16`.
- **Direct evaluation.** `Evaluate` equals the direct section 2.2 evaluation;
  observed `3.9e-16`.
- **Offsets.** `Evaluate(0)` returns `(p_hat, V_hat)` exactly, and these equal
  the direct evaluation at `E = 0`.
- **Stored fields.** `B*`, `B*par` and the stored geometry match the oracle.

## Result on 2026-11-27

Kernel SHA-256: `3c0eaea5e824b72e559f650a428c91464441c9cf417d9d1afca495f99f3d6420`.

**8 PASS, 2 FAIL, 0 ERROR, 0 SKIPPED.** Every algebraic identity holds to at
most `8.3e-16` of its scale.

### `GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001` — FAIL

8 of 162 checks fail: NaN in `dt`, `theta`, `m` or `mu`, with polarization
off and on, returns `InvalidArgument` instead of `NonFiniteInput`.

- **Cause.** The domain predicate `!(dt>0.0) || !(theta>0.0) || !(m>0.0) ||
  ... || !(mu>=0.0)` (header line 112) is evaluated before the finiteness
  check (line 114). It deliberately rejects NaN, but under the wrong label.
- **Impact.** The input is still rejected and no output is used; only the
  diagnostic label is wrong.
- **Minimal fix (kernel owner).** Test the scalar `std::isfinite` (line 114)
  before the domain predicate. Alternatively, amend the documented contract to
  say that a NaN scalar is `InvalidArgument`.

### `GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001` — FAIL

28 of 35 checks fail, all from one root cause: `B.B` overflows when
`max|B_k| > ~1.3e154`.

- **Mechanism.** `ComputeLocalGeometry` then returns `Success` with
  `absB = +Inf` and `b = 0`. Only `grad_absB` and `curl_b` are checked for
  finiteness (line 103). `ComputeImplicitResponse` then computes
  `B*par = b.B* = 0` and returns `NonPositiveBstarPar`, a condition that does
  not hold.
- **Failing checks.** The two probes, each failing in the geometry and in both
  response calls, plus 22 randomized geometry samples.
- **What passes.** All five exact overflow probes return `NonFiniteOutput`,
  and no response `Success` carried a non-finite field.
- **Impact.** None at physical magnitudes: the threshold is far beyond any field in either unit system.
- **Minimal fix (kernel owner).** After line 86, add
  `if (!std::isfinite(g.absB)) return Status::NonFiniteOutput;`, or compute
  `|B|` with scaling.

K1 v2 updates the local theta contract under Phase 2 decision D21.
The other kernel identities and tolerances above apply unchanged.

## Sensitivity check

During development only, the suite was compiled against 18 scratch copies of
the header, each with one deliberate defect. These runs are not registered
cases. Every defect made at least one case other than the two rejection cases
above FAIL:

- `a` built from `b` instead of `B*/B*par`;
- flipped `X_b` sign;
- `theta` missing from `P`;
- flipped `mu` sign in `p_hat`;
- flipped sign of the grad-B drift in `V_hat`;
- wrong `curl b` index;
- transposed `grad|B|`;
- transposed `A` in `Evaluate`;
- `-P E^n` dropped from `V_hat`;
- `B*par = |B|`;
- `c = q v/m`;
- `V_hat` or the `A` parallel part using `b`;
- wrong sign in `d_i b_j`;
- `I + bb` projector;
- no `B*par` check;
- no `mu < 0` check;
- no `theta < 1` check in the historical Phase 1 kernel.
