# `amhd_reference`: independent planar references for the axisymmetric MHD library

This directory holds the **independent reference solutions** ("oracles") that
the planar pack of the new axisymmetric ideal-MHD solver is scored against
(proposal v3, `../AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`, §9.1–9.3,
§10, §10A, §13 and Appendix E1). This is part 1, planar pack only. It
provides:

| Component | Header | Purpose |
|---|---|---|
| `SolveFastShock`, `ComputeJumpResiduals`, `FastMagnetosonicSpeed` | `planar_jump.hpp` | Full ideal-MHD Rankine–Hugoniot fast-shock root (§10, E1) and lab-frame jump residuals |
| `SuddenPistonShock` | `planar_jump.hpp` | Exact gas shock ahead of an impulsively started piston (§9.2) |
| `LocateLeadingFront` | `planar_jump.hpp` | The §9.3 item 3 "leading half-density jump" front locator |
| `SolveGasRiemannStar`, `SolvePistonFace` | `gas_riemann.hpp` | Exact ideal-gas Riemann solver and exact moving-wall (piston) face |
| `RunLagrangianPiston` and `amhd-lagrangian-piston` | `lagrangian_piston.hpp` | Independent Lagrangian gas-dynamics reference for the sudden and smoothly ramped piston (§9.3 items 1–2) |
| `amhd-reference-check-piston` | — | Analytic self-verification of a Lagrangian output file (§9.3 item 1) |

Namespace: `AMPS::MHD::Reference`. Include root: `include/amps_mhd_reference/`.
Units: SI throughout, with lab-frame velocities and positions.

## Independence rules

* Nothing here reads, includes or links the solver under test. That covers
  `../include`, `../src`, `../tests`, `../problems` and the solver-side
  `../analysis`. The older planar fixture
  `srcSEP/validation/physics/bastille_moving_shock/{check_planar_mhd.cpp,planar_mhd.h}`
  was not read either.
* Every formula was derived from the conservation laws and the specification
  text. The only external numerical data are the published Toro (2009)
  Table 4.2 star states, which test the Riemann solver.
* The candidate must never call this library to produce its own states. A
  `ReferenceError` from any routine means "reference unavailable". Treat it as
  SKIP/blocked, never as PASS.
* There are no silent clipping, floors or fallbacks. Every failure throws
  `ReferenceError` with an `ErrorKind`, the detecting routine and numerical
  context.

## Build and test

```bash
# standalone (CMake >= 3.16; GCC 9.4 tested)
cmake -S src/models/axisymmetric_mhd/reference -B <build> -DCMAKE_BUILD_TYPE=Release
cmake --build <build> --parallel 2
cd <build> && ctest -L '^reference$' --output-on-failure          # ~1-2 min
cd <build> && ctest -L '^reference-ladder$' --output-on-failure   # finer levels: minutes to hours
# (-L is a regular expression: a bare "reference" also selects the ladder.)
```

The same file also works through `add_subdirectory(reference)` from a parent
project. Targets:

* `amhd_reference`: STATIC library with PUBLIC include dir `include/`.
* `amhd-lagrangian-piston` and `amhd-reference-check-piston`: the two programs.
* `amhd_reference_header_check`: compiles every public header alone.

All targets use `-std=c++17 -O2 -Wall -Wextra -Werror -pedantic`. The `-O2`
comes after the build-type flags, so it wins. `-ffast-math`/`-Ofast` are
refused at configure time, and `__FAST_MATH__` is refused at compile time.

At configure time the build computes a SHA-256 over all reference sources and
records the enclosing git HEAD. Both go into every Lagrangian output file
(`source_sha256`, `source_git_head`), together with the compiler, the
long-double precision and the exact command line.

## 1. Ideal-MHD fast shock (`SolveFastShock`)

Planar geometry with `x` normal to the shock. The shock moves with lab speed
`V_s > 0` into the upstream state on its `+x` side. Shock-frame normal
velocity is `u = v_x - V_s`, mass flux is `m = rho1 u1 < 0`, and `B_n` is
continuous. The jump conditions are:

```
[rho u] = 0
[rho u^2 + p + |B_t|^2/(2 mu0)] = 0
[rho u v_t - B_n B_t/mu0] = 0                 (two components)
[u B_t - B_n v_t] = 0                         (two components)
[u (gamma p/(gamma-1) + rho|v|^2/2 + |B|^2/mu0) - B_n (v.B)/mu0] = 0
```

For a trial compression `r = rho2/rho1`, the first six conditions give the
downstream state in closed form:

* `u2 = u1/r`
* `B_t2 = B_t1 (m u1 - B_n^2/mu0)/(m u2 - B_n^2/mu0)`
* `v_t2 = v_t1 + B_n (B_t2 - B_t1)/(mu0 m)`
* `p2 = p1 + m(u1 - u2) + (|B_t1|^2 - |B_t2|^2)/(2 mu0)`

`r` is then the root of `G(r)` = energy-flux mismatch.

* **Root finding** runs in long double (x87, 64-bit significand). A uniform
  scan of the caller's bracket with 2048 intervals must find exactly one sign
  change (or exact zero). Zero roots throw `kNoRoot`; more than one throws
  `kNonUniqueRoot`. The root is then bisected to the long-double resolution
  limit.
* **The bracket** must satisfy `1 < lo < hi`. It must also lie below the
  downstream normal-Alfvén singularity `m u2 = B_n^2/mu0`, where `G` has a
  pole whose sign change is not a root. Otherwise the call throws
  `kInvalidInput`.
* **Residual reporting:**
  * The returned double states are re-checked with `ComputeJumpResiduals`.
    That routine evaluates all seven lab-frame residuals
    `R_k = [F_k] - V_s [U_k]` with `U = (rho, rho v, B_y, B_z, E)`.
  * Each residual is normalised by the largest of its four operands (the §13
    "larger flux operand" screen).
  * A component whose operands are all exactly zero is flagged
    `symmetric_zero`; no floor is introduced.
* **Admissibility** is reported, not enforced:
  * `Delta ln(p rho^-gamma) > 0`
  * `u1 > c_f1`
  * `c_f2 > u2 > |v_An2|`
  * `1 < r < (gamma+1)/(gamma-1)`

  The combined flag is `IsAdmissibleFastShock()`.

## 2. Sudden piston (`SuddenPistonShock`)

`U/a1 = 2(M^2-1)/((gamma+1)M)` is the positive root of
`2M^2 - (gamma+1)(U/a1) M - 2 = 0`. It is evaluated as
`M = (b + sqrt(b^2+16))/4` with `b = (gamma+1)U/a1`, which has no cancellation.
The routine returns:

* `V_s = M a1`
* `rho2 = rho1 (gamma+1)M^2/((gamma-1)M^2+2)`
* `p2 = p1 (1 + 2gamma(M^2-1)/(gamma+1))`
* the separation `(V_s - U)t` and the wall work `p2 U t`
* the Mach-equation, mass-flux and momentum-flux residuals.

## 3. Leading-front locator (`LocateLeadingFront`)

This implements the §9.3 item 3 rule: the leading half-density jump between
the ambient state and the extrapolated immediate post-shock state. Cells are
indexed by increasing `x`, the front moves to `+x`, and face `i` lies between
cells `i-1` and `i`. The gradient on face `i` is
`g_i = (rho_{i-1}-rho_i)/(x_i-x_{i-1})`.

1. **Detection.** Scan from the large-x end. The first cell whose density
   exceeds ambient by more than `detection_excess_fraction` (0.05) marks the
   leading compression. At least `min_upstream_cells` (2) ambient cells must
   lie ahead of it.
2. **Transition.** Walk faces downstream, tracking the steepest gradient. The
   transition ends at the first later face with
   `g <= plateau_fraction * g_max` (0.1). The steepest face defines the jump
   position: the midpoint of its two centres.
3. **Ambiguity.** Faces steeper than `ambiguity_fraction * g_max` (0.5) must
   be contiguous. Otherwise the call throws `kAmbiguousFront`, because the
   profile shows a split or double front.
4. **Extrapolation.**
   * Skip `post_shock_gap_cells` (1) and least-squares fit a line over
     `post_shock_window_cells` (6). These are the §13 one-cell gap and
     six-cell fit.
   * The fit gives `rho_post` at the jump position.
   * The call refuses if the window deviates from linear by more than
     `window_linearity_fraction` (0.1) of the jump, or if the jump is smaller
     than twice the detection threshold (a weak precursor).
5. **Crossing.**
   * The half level is `rho_half = rho_amb + (rho_post-rho_amb)/2`.
   * Every window cell must lie above `rho_half`.
   * On the piecewise-linear interpolant between the window and the upstream
     end, the half level must be crossed downward exactly once and never
     upward.
   * The crossing is the answer.

Note on non-uniform meshes: for a step aligned with a face, the piecewise-linear
crossing lies halfway between the two bracketing centres. That is
`(dx_up - dx_dn)/4` ahead of the face. This is a property of the rule (it
appears in the unit test), and it is nearly time-independent for a steady
shock, so it cancels in speeds.

## 4. Exact gas Riemann solver

This follows Toro ch. 4 with `f(p) = f_L(p) + f_R(p) + (v_R - v_L)`, using the
shock and rarefaction branches. The solve proceeds in four steps:

1. **Initial guess.** Start from the linear-acoustic estimate. If that is not
   positive, use the two-rarefaction value instead.
2. **Newton with a bracket safeguard.** The iteration keeps a bracket
   `[lo, hi]` with `f(lo) < 0 < f(hi)`, starting from `lo = 0`. Because `f` is
   concave and increasing, Newton iterates from the left converge
   monotonically. A Newton step that leaves the bracket is replaced by
   bisection. If the bracket is unbounded at that point, the solver throws.
3. **Stopping test.** Iteration stops when the relative Newton step is at most
   `kRiemannRelStepTolerance = 1e-10`. With quadratic convergence, the
   accepted iterate's error is then about `(1e-10)^2`, which is
   machine-exact. The iteration cap is 100.
4. **Contact velocity.** `u*` comes from the wave functions, linearised at the
   last iterate.

Special cases:

* Identical left and right states return the state itself, which is exact.
* Vacuum generation is refused.

The piston face is solved in closed form, with the gas on the right of a wall
moving at `w` and `Delta = w - v_R`:

* **Shock** (`Delta > 0`): `p* = p_R + k + sqrt(k^2 + (rho_R a_R Delta)^2)`,
  with `k = (gamma+1) rho_R Delta^2/4`.
* **Rarefaction** (`Delta < 0`): `p* = p_R [1 + (gamma-1)Delta/(2a_R)]^(2gamma/(gamma-1))`.
  Vacuum is refused.

## 5. Lagrangian piston reference (`amhd-lagrangian-piston`)

### Equations

The mass coordinate `m` [kg m^-2] increases away from the piston. Here
`tau = 1/rho`, `e = p tau/(gamma-1) + v^2/2`, and `v` and `x` are lab-frame.

```
d tau/dt = dv/dm,   dv/dt = -dp/dm,   de/dt = -d(pv)/dm,   dx_face/dt = u*_face
```

The model is an ideal gas only. For the strictly parallel-field case, the
caller adds the constant magnetic stress `B_n^2/(2 mu0)` and the magnetic
energy analytically.

### Discretisation (choices made to differ from the candidate's MC/SSP-RK2)

* **Cells.** Uniform mass intervals `dm = rho1 * 2e9 m / N`, where `N` is the
  value of `--intervals-per-2e9` (the proposal levels are 25600, 51200 and
  102400). The domain must hold a whole number of intervals. The run uses
  `domain_m * N / 2e9` cells.
* **Reconstruction.**
  * Primitive variables `(tau, v, p)` are reconstructed piecewise-linear in
    `m`.
  * Limiting is done in the characteristic variables of the Lagrangian
    system: the entropy wave `dp + C^2 dtau` (speed 0) and the acoustic waves
    `dp +/- C dv` (speeds `+/-C`), where `C = rho a`.
  * The limiter is the van Leer harmonic limiter, and each cell uses its own
    `C`.
  * A non-positive face value throws. There is no positivity fix.
* **Face flux.** The exact Riemann problem gives `(-u*, p*, p* u*)`.
* **Piston face.** The exact one-sided problem with contact velocity `w(t)`.
  No mass crosses the wall. The wall ghost used only for the slope is the
  wall-frame mirror `(tau_0, 2w - v_0, p_0)`, so the entropy slope at the wall
  cell is zero.
* **Piston history.**
  * Sudden start: `w = U` for `t >= 0`.
  * Ramp: `w = U sin^2(pi t/(2T_r))` for `t <= T_r`, then `w = U`.
  * The exact displacement `x_w(t)` is reported and compared with the
    integrated wall face.
* **Time integration.**
  * Three-stage, third-order SSP Runge–Kutta (Shu–Osher), with stage times
    `t`, `t+dt` and `t+dt/2`. It is written in increment form:
    * `U1 = U^n + dt L0`
    * `U2 = U^n + dt(L0+L1)/4`
    * `U^{n+1} = U^n + dt(L0+L1+4L2)/6`
  * The same weighted face fluxes advance the cells, the face positions, the
    wall work `W = ∫ w p_wall dt`, the wall impulse and the far impulse. The
    discrete budgets therefore telescope.
* **Time step.**
  * `dt = cfl * dt_factor * dm / max(C)`, where the maximum covers all
    cells, the wall shock mass flux and the wall star impedance.
  * The default CFL is 0.4, inside the TVD limit 0.5 of a limited MUSCL
    forward-Euler step, which SSP-RK3 preserves.
  * Steps land exactly on `T_r`, 135 s, 180 s and `t_end`. Two equal steps
    replace a sliver step.
* **Far boundary and causal buffer.**
  * Cells whose `(tau, v, e)` are bitwise ambient are "undisturbed". For
    them, the limiter gives zero slope, the Riemann problem is trivial (and
    exact), and the increment-form update reproduces the state bitwise.
  * Updating only an active range that ends 8 cells beyond the last disturbed
    cell is therefore exact. A step can advance the disturbance by at most 6
    cells: 2 per stage. This is verified after every step.
  * The far boundary is the exact stationary upstream state. The run throws
    `CAUSAL_BUFFER_CONSUMED` before the active range could reach the last
    cells, so no artificial far condition is ever evaluated.
  * The output reports the buffer at `t_end` (m and cells) and its minimum
    over the run.
* **Geometry.** Face lab positions are integrated in long double from
  `x_w(0) = 0` with the RK-weighted contact velocities. At every landing time
  the code checks `x_{j+1} - x_j = dm tau_j` (`geometric_consistency_max_rel`).
* **Self-consistency.** The run checks the following against
  `roundoff_tolerance = 8 * steps * DBL_EPSILON` (a bound of a few roundings
  per step on sums of positive cell quantities):
  * lab mass `sum rho dx`
  * volume `sum dm tau` against `L0 - x_w` (exact)
  * momentum `P = I_wall - I_far`
  * energy `E - E0 = W_wall - W_far`

  The integrated wall face must also match the exact `x_w` to 1e-12.

### CLI

```
amhd-lagrangian-piston --output FILE [--intervals-per-2e9 N (25600)] [--dt-factor F (1)]
    [--cfl C (0.4)] [--ramp-s T_r (40; 0 = sudden)] [--U m/s (1.4e6)] [--gamma (5/3)]
    [--rho1 kg/m3 (1e-17)] [--p1 Pa (rho1 a1^2/gamma, a1 = 1.4e6)] [--t-end s (180, >= 180)]
    [--domain-m m (6e8)] [--overwrite] [--progress]
```

Fronts are always measured at 135 s and 180 s (§9.3 item 3) with
`LocateLeadingFront` at its default options, which are recorded in the file.

The program refuses to replace an existing file unless `--overwrite` is
given. It writes `FILE.partial` and renames it on success. Exit codes:

| Code | Meaning |
|---|---|
| 0 | Success. |
| 1 | Usage or configuration error. |
| 2 | Run error. No output is written. |
| 3 | The output is written, but a front was not located or a self-consistency check failed. The file is kept for diagnosis. |

### Output schema `amhd-lagrangian-reference-1`

The file is plain text.

* **Metadata.** `# key=value` lines; the first is `# schema=amhd-lagrangian-reference-1`.
  * Inputs: `U_m_s`, `gamma`, `rho1_kg_m3`, `p1_Pa`, `a1_m_s`, `start`,
    `ramp_s`, `t_end_s`, `front_t1_s`, `front_t2_s`, `domain_m`,
    `intervals_per_2e9`, `cells`, `dm_kg_m2`, `cfl`, `dt_factor`,
    `effective_cfl`.
  * Method identity, and the front-locator options `front_*`.
  * Results: `steps`, `t_final_s`, `min_dt_s`, `max_dt_s`, `wall_position_m`
    (exact `x_w`), `wall_position_integrated_m`, `wall_work_J_m2`,
    `wall_impulse_Pa_s`, `far_impulse_Pa_s`, `far_work_J_m2`.
  * Fronts: `front_135_status`, `front_135_m`, `front_180_status`,
    `front_180_m`, and per front `_rho_post_kg_m3`, `_rho_half_kg_m3`,
    `_transition_faces`, `_window_max_deviation_fraction` and
    `_distance_from_wall_m`. Also `front_speed_135_180_m_s`.
  * Buffer: `front_cell`, `far_buffer_m`, `far_buffer_cells`,
    `min_far_buffer_cells`.
  * Consistency: `geometric_consistency_max_rel`, `mass_budget_rel`,
    `volume_budget_rel`, `momentum_budget_rel`, `energy_budget_rel`,
    `roundoff_tolerance`.
  * Totals and Riemann statistics.
  * Sudden start only: the `exact_*` values and the relative speed and work
    errors.
  * Build identity and `wall_time_s`.
* **Header.** One tab-separated line:
  `x_left_m x_right_m mass_kg_m2 momentum_kg_m_s_m2 energy_J_m2 rho_kg_m3 v_m_s p_Pa`.
* **Rows.** One row per Lagrangian cell at `t_end`, ordered from the piston
  outward. Values are lab-frame, per unit area, printed with `%.17g` so they
  round-trip.
* **Reading.** `ReadLagrangianPistonFile` is a strict reader. It checks the
  schema, the exact header, 8 columns per row and full numeric parsing.

### Self-verification (`amhd-reference-check-piston`)

The checker recomputes from the rows:

* per-row geometric consistency, including shared faces;
* Lagrangian and lab mass;
* the momentum and energy budgets against the recorded boundary integrals;
* the 180 s front, using `LocateLeadingFront` on the row centres. It must
  reproduce the recorded value to 1e-12.

It also verifies the causal buffer. The mode-specific checks are:

* **`--mode sudden`:**
  * front speed (135–180 s) within 0.1 % of the exact `M a1`;
  * wall work within 0.1 % of `p2 U t`.
* **`--mode ramp`:**
  * 180 s front located;
  * wall position equals `--expect-wall-position-m` (224 Mm);
  * integrated wall face equals the analytic `x_w` to 1e-12.

## Verification results

These results come from GCC 9.4.0 at `-O2`, run serially on a shared server
under a load of about 50. Each row below was produced by the stated
commands; nothing has been edited.

**Unit tests (`ctest -L reference`).** All 10 tests pass, taking 48 s in
total.

* `test_planar_jump` (85 checks):
  * **Compressions.** Bn = 0.57 B\*: r = 2.402325903715826; Appendix E1 gives
    2.4023259037158251, a relative difference of 3.7e-16. Bn = 0:
    r = 2.533409393222795; E1 gives 2.5334093932227955.
  * **Residuals.** All seven normalised residuals are <= 2.6e-17.
  * **Physical checks.** Entropy jumps are 0.8705 and 0.9095. Fast ordering
    holds:
    * u1 = 2600 km/s > c_f1 = 1163 or 1049 km/s;
    * c_f2 = 1897 or 1847 > u2 = 1082 or 1026 > |v_An2| = 368 or 0 km/s.
  * **Downstream speed.** v2x = 1517.7155 and 1573.7150 km/s.
  * **Limits and cross-checks.** The hydrodynamic and parallel-field limits
    reproduce the normal-shock and piston closed forms to <= 1e-13.
  * **Sudden piston.** M = 1.8685170918213299 = (4+sqrt 52)/6.
    V_s = 2615.924 km/s. The separation at 180 s is 218.866307 Mm.
    p2/p1 = 4.11420, rho2/rho1 = 2.15139, and the wall work at 180 s is
    12192.4996 J/m2.
* `test_gas_riemann` (34 checks):
  * **Toro tests 1-4** match Table 4.2 to the published digits. For test 5,
    the inputs are rounded star states; the solver gives 1691.647 against the
    published 1691.64, which is inside the computed input-rounding spread of
    0.021.
  * **Other checks** cover manufactured shock and rarefaction problems
    (1e-13), mirror symmetry, and the piston face against the exact sudden
    piston (1e-14).
* `test_leading_front` (33 checks):
  * **Exact answers** (<= 1e-9 cell) for a sharp step, and for a step with a
    +/- linear post-shock gradient on uniform and non-uniform meshes.
  * **tanh profiles.** Width 1 cell with default options: errors 7e-3 and
    4e-3 cell. Width 4 cells with plateau 1e-4: about 3e-4 cell.
  * **Refusals** work for: no front, split front, weak precursor, a second
    step inside the window, missing support on either side, and invalid
    input.

**Sudden start at 25600 per 2e9 m** (7680 cells, 23991 steps, 28 s):

| Quantity | Value |
|---|---|
| Front speed, 135-180 s | 2615.983 km/s against exact 2615.924 km/s (rel. error 2.3e-5; limit 1e-3) |
| Wall work | 12192.388 J/m2 against p2 U t = 12192.500 (rel. error 9.2e-6; limit 1e-3) |
| Budgets | <= 1.8e-15 |
| Geometric consistency | 1.2e-13 |
| Far buffer | 128.75 Mm (1648 cells) |

The sudden start was not re-run at 51200 or 102400. Those rows are
registered as `qualification` CTests.

**Ramp, T_r = 40 s.** The wall is at 224.000000 Mm in every run, and the
integrated wall face matches the analytic x_w to <= 9e-15. All budgets are
<= 3.2e-15 against round-off limits of 4e-11 to 2e-10. Every file passes the
checker (16/16).

| Level (per 2e9 m) | Cells | Steps | Wall time | Front at 135 s [m] | Front at 180 s [m] | Speed 135-180 [m/s] | Wall work [J/m2] |
|---|---|---|---|---|---|---|---|
| 25600 | 7680 | 23027 | 25 s | 296539024.1 | 414313450.1 | 2617209.47 | 10560.12035 |
| 25600, dt/2 | 7680 | 46054 | 50 s | 296539100.3 | 414313513.4 | 2617209.18 | 10560.12038 |
| 51200 | 15360 | 46055 | 99 s | 296537078.9 | 414308176.5 | 2617135.50 | 10560.17629 |
| 51200, dt/2 | 15360 | 92107 | 200 s | 296537103.3 | 414308204.2 | 2617135.58 | 10560.17630 |
| 102400 | 30720 | 92108 | 389 s | 296534593.3 | 414305517.9 | 2617131.66 | 10560.20429 |

* **Front and distance from the wall.** At 102400, the 180 s front is at
  414.3055 Mm, 190.3055 Mm from the wall.
* **Spatial changes.** The front position and the wall work change at first
  order (-5.27 km then -2.66 km; +0.056 then +0.028 J/m2).
* **Speed.** The speed changes by -74 m/s, then -3.9 m/s.
* **Time-step halving** changes the speed by <= 0.3 m/s and the work by
  <= 1.3e-5 J/m2.
* **Reference uncertainty** at 102400, taken as the last spatial change plus
  the temporal change:
  * speed: about 1.5e-6 relative;
  * wall work: about 2.7e-6 relative.

  Both are far inside the 0.1 % requirement of section 9.3 item 2.
* **Strength overshoot.** The ramp shock is about 0.05 % faster than M a1
  between 135 and 180 s. Its post-shock density at 135 s exceeds the
  sudden-start rho2: part of the gas is compressed nearly isentropically by
  the smooth ramp before the shock forms, so the shock temporarily overshoots
  the asymptotic strength. This is why section 9.3 forbids using the
  sudden-start solution as the ramp reference.

**Cost.** Wall time is about 25 s x 4^k for level 25600*2^k at CFL 0.4, so
102400 takes about 6.5 min, and about 13 min with dt/2.

## Limits and known properties

* **Root scan.** `SolveFastShock` uses a finite sign scan, so two roots closer
  than one scan interval (3e-4 in `r` on the benchmark bracket) cannot be
  excluded. Intermediate and slow branches lie beyond the Alfvén singularity
  and are refused by construction.
* **Front-locator defaults.** The defaults suit compressions of at least
  about 1.5 and captured shocks of a few cells. For a well-resolved smooth
  profile (width w >> cell), the 0.1 plateau fraction stops the transition
  about 1.8 w behind the centre, where the tail biases `rho_post`. Use a
  smaller `plateau_fraction` for such profiles (see the unit test).
* **Wall entropy.** The Lagrangian reference has first-order accuracy of the
  entropy slope at the wall cell (mirror ghost). The sudden start shows the
  expected wall-heating entropy layer (§9.2). It is part of the reference's
  physics and numerics; it is not smoothed.
* **Model scope.** Gas only, planar only, uniform mass cells, no remap. The
  §9.3 item 2 comparison on candidate cells by conservative overlap is not
  part of this package.
* **Wall pressure diagnostic.** `wall_pressure_last_step_Pa` is the wall
  pressure at the first stage of the last step (`t_end - dt`), not at `t_end`.
