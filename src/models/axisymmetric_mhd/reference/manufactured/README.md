# Manufactured shock-and-contact reference (`amhd_reference_manufactured`, package R3)

A prescribed axisymmetric flow field that contains an analytic shock front and
an analytic material contact, with exact answers for everything a shock
tracker measures: position, normal, normal speed, upstream and downstream
states, compression, obliquity, characteristic speeds, entropy jump; and the
volume-weighted cell means of the smeared field on a ring mesh, to 1e-12.

**The field is manufactured.  It is NOT a solution of the equations of motion
and must never be presented as one.**  For `kappa = 0` the states on the two
sides of the front satisfy the ideal-MHD jump conditions for the front's own
normal and normal speed, point by point; nothing else about the disturbance
is physical.  The surfaces move by prescription, the sheath and ejecta states
are constant along rays and do not evolve consistently, the contact is not a
material surface of the velocity field (measured: the gas crosses it at 43 to
65 km/s), and the field is not solenoidal (measured in the sheath:
`r div B / |B|` between -0.33 and 3.34).  The background wind alone conserves
mass and balances the pressure gradient against gravity (that is the choice
`p0 = rho0 GM/(3 r0)`: `-dp/dr = 3 p0 r0^3/r^4` equals
`rho GM/r^2 = rho0 r0^2 GM/r^4`), but it is not adiabatic for `gamma = 5/3`
(`p rho^-gamma` grows like `r^(1/3)`).  A solver started from this field will
depart from it.  The package judges a tracker on a frozen field, time cut by
time cut.

**Independence.**  Written from the specification of the construction only.
No file of the solver under test (`src/`, `include/amps_mhd/`, `problems/`,
`apps/`, `tests/` of `src/models/axisymmetric_mhd`) and no shock tracker was read.
The only code used from outside this directory is the error type and the
qualified planar jump roots of the reference package
(`../include/amps_mhd_reference/error.hpp`, `planar_jump.hpp`,
`../src/error.cpp`, `../src/planar_jump.cpp`).  The background wind is this
package's own copy of the formulas.

## Layout

| File | Content |
|---|---|
| `include/amps_mhd_reference_manufactured/parameters.hpp` | `Parameters`, `Component`, `Primitive`, `Validate`, the wind |
| `include/amps_mhd_reference_manufactured/surfaces.hpp` | level functions, `FrontData`, `ContactData` (the exact answers) |
| `include/amps_mhd_reference_manufactured/field.hpp` | sharp and smeared field at a point, regions |
| `include/amps_mhd_reference_manufactured/cell_means.hpp` | cell means with error control, whole-mesh fill, classification |
| `src/internal.hpp` | the defining formulas, written once, in `long double` |
| `src/parameters.cpp`, `surfaces.cpp`, `field.cpp`, `cell_means.cpp` | implementations |
| `tests/manufactured_test_support.hpp` | PASS/FAIL harness, the standard meshes and cuts |
| `tests/test_{jump,geometry,field,quadrature,variants,cuts}.cpp` | six test programs, see "Tests" |

## Build and test

Requirements: C++17, x87 extended `long double`, CMake >= 3.16.  Fast-math is
refused.  Warnings are errors (`-Wall -Wextra -Werror -pedantic
-fno-fast-math -ffp-contract=off`).

Stand-alone (Release is `-O3`):

    cmake -S src/models/axisymmetric_mhd/reference/manufactured -B <build> -DCMAKE_BUILD_TYPE=Release
    cmake --build <build>
    cd <build> && ctest -L '^reference$' --output-on-failure

Sanitizers: `-DCMAKE_BUILD_TYPE=Debug -DAMHD_SANITIZE=ON`
(`-fsanitize=address,undefined`).

Inside the reference package: `add_subdirectory(manufactured)` after the
target `amhd_reference` exists.  The library then links `amhd_reference` for
the error type and the jump roots and uses the parent's
`AMHD_REFERENCE_OPT_FLAG`, `AMHD_SANITIZE` and `BUILD_TESTING`.  Stand-alone
it compiles `../src/error.cpp` and `../src/planar_jump.cpp` itself.  Targets:
`amhd_reference_manufactured` (static library),
`amhd_reference_manufactured_header_check` (every public header compiles
alone).  Tests are registered as `amhd_reference.manufactured.<name>` with the
label `reference`.

Every test prints one `PASS`/`FAIL` line per check, `INFO` lines with measured
values that carry no gate, `SUMMARY` lines with the worst errors, and a final
count; the exit code is 0 only without failures.

## The construction

### Coordinates, units, components

Spherical `(r, theta, phi)`, `theta` the colatitude from the symmetry axis,
axisymmetric, northern hemisphere `0 <= theta <= pi/2`.  SI units.  The nine
primitive components, in this order in every array (`enum Component`):

    q = (rho, p, v_r, v_theta, v_phi, B_r, B_theta, B_phi, C)

Vector components are physical components in the local orthonormal basis.
`C` is a material tag: 0 in the wind and the sheath, 1 in the ejecta.
`v_phi` and `B_phi` are exactly zero everywhere.

### Parameters (`struct Parameters`, defaults)

| Member | Symbol | Default |
|---|---|---|
| `R_sun_m` | R_sun | 6.957e8 m |
| `GM_m3_s2` | GM | 1.3271244e20 m^3 s^-2 |
| `gamma` | gamma | 5/3 |
| `mu0_H_m` | mu0 | 1.25663706212e-6 H/m |
| `r0_Rsun` | r0 | 2.5 R_sun |
| `rho0_kg_m3` | rho0 | 1e-14 kg m^-3 |
| `u0_m_s` | u0 | 6.0e5 m/s |
| `vA0_m_s` | vA0 | 2.0e5 m/s |
| `R0_Rsun` | R0 (and r_ref) | 8 R_sun |
| `V_m_s` | V | 2.0e6 m/s |
| `A` | A | 0.2 |
| `kappa` | kappa | 0 |
| `f_c` | f_c | 0.8 |
| `D` | D | 2 |
| `n_w` | n_w | 1.5 cells |
| `jump_normal_rule` | (see "The sheared variant") | `kUnshearedFront` |

Derived: `p0 = rho0 GM / (3 r0)` (2.5435e-4 Pa), `B0 = sqrt(mu0 rho0) vA0`
(2.2420e-5 T).  `Validate` refuses non-finite values, `gamma <= 1`,
`A` outside `[0, 1)`, `f_c` outside `(0, 1)`, and non-positive `R_sun`, `GM`,
`mu0`, `r0`, `rho0`, `vA0`, `R0`, `V`, `D`, `n_w` (`u0 >= 0`).  The shear
reference radius is `r_ref = R0`, fixed in time; it is not a separate
parameter.

### Background wind (state 1, the upstream state)

With `x = r/r0`:

    v_r = u0,   rho = rho0 x^-2,   p = p0 x^-3,   B_r = B0 x^-2,
    v_theta = v_phi = B_theta = B_phi = 0,   C = 0.

Sound speed `a = sqrt(gamma p0/rho0) x^-1/2` (2.06e5 m/s at r0), Alfven speed
`vA0 / x`.

### Surfaces

    theta'            = theta - kappa ln(r / r_ref)           sheared angle
    r_s(theta', t)    = (R0 + V t)(1 - A sin^2 theta')        front radius
    G_s(r, theta, t)  = r - r_s(theta', t)                    front:   G_s = 0, upstream G_s > 0
    G_c(r, theta, t)  = r - f_c r_s(theta', t)                contact: G_c = 0, ejecta   G_c < 0

Regions of the sharp field: upstream `G_s > 0`; sheath `G_s <= 0 <= G_c`;
ejecta `G_c < 0`.  For `kappa = 0` the front is the single-valued surface
`r = r_s(theta, t)`: a prolate shape, radius `R0 + V t` on the axis and
`(1 - A)(R0 + V t)` at the equator, expanding self-similarly.

Derivatives.  From `sin^2' = 2 sin cos = sin 2 theta'`:

    r_s'      = d r_s/d theta' = -(R0 + V t) A sin 2 theta'
    d r_s/dt  = V (1 - A sin^2 theta')

and with `d theta'/dr = -kappa/r`, `d theta'/d theta = 1`, `d theta'/dt = 0`
(r_ref does not move):

    dG_s/dr           = 1 - r_s' (d theta'/dr) = 1 + kappa r_s'/r
    (1/r) dG_s/dtheta = -r_s'/r
    dG_s/dt           = -d r_s/dt = -V (1 - A sin^2 theta')

The contact has the same formulas with `r_s` replaced by `f_c r_s`.
`|grad G|` cannot vanish: `(1/r) dG/dtheta = 0` implies `dG/dr = 1`.

### Normal, normal speed, distance: sign conventions

* Unit normal `n = grad G / |grad G|` in `(r, theta)` components,
  `grad G = (dG/dr, (1/r) dG/dtheta)`.  `n` points towards increasing `G`:
  from the shocked gas into the upstream wind at the front, from the ejecta
  into the sheath at the contact.
* Normal speed `V_n = -(dG/dt)/|grad G|`.  Derivation: a point `x(t)` that
  stays on the surface has `G(x(t), t) = 0`, so `grad G . dx/dt + dG/dt = 0`
  and `n . dx/dt = -(dG/dt)/|grad G|`.  `V_n > 0`: the surface moves along
  `+n`, into the upstream side.
* Signed normal distance `d = G/|grad G|`, evaluated at the point: first order
  in the distance, exact on the surface, positive on the upstream side.
  Measured against the true distance along the normal at one half-width from
  the front (512 mesh): relative deviation at most 2.3e-4.
* Tangent in the meridional plane `t = (-n_theta, n_r)`, so that
  `n x t = e_phi` (`(n, t, e_phi)` right handed).  For a radial normal
  `t = e_theta`.

For `kappa = 0`, on the surface (`r = r_s`):

    r_s'/r_s = -A sin 2theta / (1 - A sin^2 theta)                 (independent of t)
    n        = (1, -r_s'/r_s) / sqrt(1 + (r_s'/r_s)^2)             i.e.  n ~ e_r - (r_s'/r_s) e_theta
    V_s      = (d r_s/dt) n_r = V (1 - A sin^2 theta) n_r           (independent of t)

`n_theta >= 0` on the northern hemisphere (the radius decreases towards the
equator, the normal leans towards the equator).  The normal is exactly radial
at `theta = 0` and radial to rounding at `theta = pi/2` (3e-17, the rounding
of pi/2).  The contact at the same `theta` has the same normal (the slope
`f_c r_s'/(f_c r_s)` is the same) and `V_c = f_c V_s`.

### The states at a front point

At the front point with parameter `theta'` at time `t`:

1. State 1: the wind at the front point, `rho_1 = rho0 (r0/r_s)^2`, etc.;
   `v_1 = u0 e_r`, `B_1 = B_r1 e_r`.
2. Normal `n` and normal speed `V_s` of the front there.
3. Planar frame of `amps_mhd_reference/planar_jump.hpp`: `x` along `n`, `y`
   along `t`, `z` along `e_phi`.  That code takes the upstream state on the
   `+x` side of a shock moving towards `+x` with lab speed `V_s > 0`, lab-frame
   velocities, and the normal field separately:

       v_x1 = v_1.n = u0 n_r        v_y1 = v_1.t = -u0 n_theta      v_z1 = 0
       B_n  = B_1.n = B_r1 n_r      B_y1 = B_1.t = -B_r1 n_theta    B_z1 = 0

4. State 2: `SolveFastShock(upstream, B_n, V_s, gamma, mu0, lo, hi)`.  It
   solves, in the shock frame (`u = v_x - V_s`, `m = rho u`),

       [rho u] = 0,   [rho u^2 + p + B_t^2/(2 mu0)] = 0,   [rho u v_t - B_n B_t/mu0] = 0,
       [u B_t - B_n v_t] = 0,   [B_n] = 0,
       [u (gamma p/(gamma-1) + rho v^2/2 + B^2/mu0) - B_n (v.B)/mu0] = 0

   for the compression `r = rho_2/rho_1` inside the bracket `(lo, hi)`,
   requiring exactly one root.  Bracket used here: `lo = 1 + 1e-6` (the
   trivial root `r = 1` stays outside; a weaker shock is refused),
   `hi = (gamma+1)/(gamma-1)`, lowered to just below the normal-Alfven
   singularity `r_A = mu0 rho_1 u1^2/B_n^2` if that lies inside (it does not
   for the default parameters: `r_A` lies between 164 and 2640 over the 61
   cuts).
5. Back to `(r, theta)` components, `a = a_x n + a_y t`:

       a_r = a_x n_r - a_y n_theta,      a_theta = a_x n_theta + a_y n_r

   for `v_2` and `B_2` (with `B_x = B_n`).  A non-zero azimuthal component
   from the roots would be reported as `kInternalConsistency`.
6. State 3 (ejecta): state 2 with `rho_3 = D rho_2`, the same `p`, `v`, `B`,
   and `C = 1`.  States 1 and 2 have `C = 0`.

Derived front quantities (`FrontData`):

    u1        = V_s - v_1.n          shock-frame upstream normal speed (> 0)
    u2        = V_s - v_2.n
    r         = rho_2/rho_1          compression
    theta_Bn  = arccos(|B_1.n|/|B_1|) = atan2(|B_1.t|, |B_1.n|)
    c_f1, c_f2   fast speeds along n;   |B_n|/sqrt(mu0 rho_{1,2})   normal Alfven speeds
    entropy jump = ln(p_2/p_1) - gamma ln(rho_2/rho_1)
    residuals    = [F - V_s U] of the seven planar conservation laws (ComputeJumpResiduals)
    admissible_fast_shock = entropy increases, u1 > c_f1, c_f2 > u2 > v_An2, 1 < r < (gamma+1)/(gamma-1)

`theta_Bn` is evaluated with `atan2` because `arccos` loses half the digits
near 0.  Since `B_1` is radial, `theta_Bn = arctan(|n_theta|/|n_r|)`, which
for `kappa = 0` is `arctan(|r_s'|/r_s)`: 0 on the axis and at the equator.
The slope `|r_s'|/r_s = A sin 2theta/(1 - A sin^2 theta)` is largest where
its derivative vanishes, `cos 2theta = -A/(2 - A)`, and equals
`A/sqrt(1 - A)` there, so the largest obliquity is
`arctan(A/sqrt(1 - A)) = 0.219988 rad` (12.60 deg) at `theta = 0.841069 rad`
for `A = 0.2`.  For `kappa = 0`, `u1 = n_r (V (1 - A sin^2 theta) - u0)`.

### The field at a point

For all nine components at `(r, theta, t)`:

    theta' = theta - kappa ln(r/r_ref)
    q1     = wind AT THE POINT (r, theta)
    q2, q3 = states 2 and 3 of the front point with the same theta'
             (kappa = 0: the front point on the same radial ray)
    d_s = G_s/|grad G_s|,   d_c = G_c/|grad G_c|                       at the point
    w_s = n_w h r_s(theta', t),   w_c = n_w h f_c r_s(theta', t)       half-widths
    s_s = (1 - tanh(d_s/w_s))/2,   s_c = (1 - tanh(d_c/w_c))/2         weights
    q   = q1 + s_s (q2 - q1) + s_c (q3 - q2)

`h = ln(r_max/r_min)/N_r` is the logarithmic step of the radial mesh, given by
the caller; a radial cell at radius `r` is `h r` wide, so `w` is `n_w` cells.
Consequences, all checked by the tests:

* `C = s_c`, in `[0, 1]`.
* `q3 - q2` is exactly zero for `p`, `v`, `B`: across the contact only the
  density and the tag change.
* Components that vanish in all three states (`v_phi`, `B_phi`) are exact
  zeros.  Beyond 23 half-widths from a layer its weight is exactly 0 or 1
  (the `long double` tanh saturates); far upstream the field is then exactly
  the wind, bit for bit, with exactly zero `v_theta`, `B_theta`, `C`.
* The vector components of `q2`, `q3` are `(r, theta)` components at the front
  point and are used unchanged as `(r, theta)` components at the field point.
  For `kappa = 0` both points have the same basis.

### The sheared (folded) variant, `kappa != 0`

For large `kappa` the surface folds: some radial rays cross it three times.
The specification asks this variant only for a well-defined field; there are
no exact tracker answers.

Two readings of "the states at the front point with the same theta'" exist,
and the package implements both (`Parameters::jump_normal_rule`).  They are
identical for `kappa = 0`.

* `kUnshearedFront` (default).  The states are those of the unsheared
  construction at parameter `theta'`: normal `~ e_r - (r_s'/r_s) e_theta`,
  normal speed `(d r_s/dt) n_r`.  The shear only moves each state to another
  place.  Defined for every `kappa`.  The jump across the sheared surface is
  then not a Rankine-Hugoniot jump for the surface's own normal.
* `kShearedFront`.  The jump uses the geometric normal and normal speed of the
  sheared surface, `grad G_s = (1 + kappa r_s'/r_s, -r_s'/r_s)` on the surface
  and `V_n = (d r_s/dt)/|grad G_s|`.  Then the jump is a true fast shock for
  the surface's own normal wherever it exists.  **For `kappa = 8` it does not
  exist everywhere**: on the flank where the radius grows with `theta'`,
  `dG_s/dr = 1 + kappa r_s'/r_s` reaches `1 + kappa A/sqrt(1 - A) = 2.79`,
  the normal speed falls to `(d r_s/dt)/2.8` and the wind overtakes the
  surface.  Measured
  (test `variants`): smallest `u1/c_f1 = 0.2547` at `theta' = -0.9260 rad`,
  `t = 0`; `u1 < c_f1` on 16.9 % of the surface parameter.  No fast shock
  exists there and the package refuses (`ReferenceError`) instead of
  inventing a state.  Smallest `u1/c_f1` over `theta'` at t = 0, 1800,
  3600 s, measured: 2.21 (`kappa = 4.5`), 1.85 (5), 1.52 (5.5), 1.22 (6),
  1.08 (6.25), 0.95 (6.5), 0.70 (7), 0.25 (8).  The frame therefore exists
  everywhere up to a `kappa` between 6.25 and 6.5, while the surface folds
  for `kappa > 4.4721`.

The default is the reading under which the `kappa = 8` variant of the
specification is possible.  This is a decision of interpretation and is
flagged as such; `kappa = 6` with `kShearedFront` is the alternative folded
variant in which every jump is a fast shock for the local normal (tested).

Fold geometry.  The front is the curve
`theta' -> (r_s(theta'), Theta(theta'))` with
`Theta = theta' + kappa ln(r_s(theta', t)/r_ref)`.  A ray `theta = const`
crosses it once for every solution of `Theta(theta') = theta`;
`Theta(theta' + pi) = Theta(theta') + pi`, and the number of solutions changes
at the turning points `dTheta/dtheta' = 1 + kappa r_s'/r_s = 0`, which is
`dG_s/dr = 0` on the surface.  Folding needs
`kappa max(A sin 2theta'/(1 - A sin^2 theta')) > 1`; the maximum is
`A/sqrt(1 - A)` (see `theta_Bn` above), so the front folds for
`kappa > sqrt(1 - A)/A = 4.4721` for `A = 0.2` (tested on both sides of the
threshold).  The band of colatitudes with three crossings moves with time,
because `Theta` contains `kappa ln((R0 + V t)/R0)`.

Not regular on the axis: for `kappa != 0` the field has non-zero `v_theta`
and `B_theta` at `theta = 0`.

## Public interface (namespace `AMPS::MHD::Reference::Manufactured`)

    void      Validate(const Parameters&);
    double    WindReferenceRadius_m(const Parameters&);      // r0
    double    FrontInitialRadius_m(const Parameters&);       // R0 = r_ref
    double    WindReferencePressure_Pa(const Parameters&);   // p0
    double    WindReferenceField_T(const Parameters&);       // B0
    Primitive WindState(const Parameters&, double r_m);

    double ShearedAngle(const Parameters&, double r_m, double theta_rad);
    double FrontRadius(const Parameters&, double theta_prime_rad, double time_s);
    double FrontRadiusAngleDerivative(const Parameters&, double theta_prime_rad, double time_s);
    double FrontRadiusTimeDerivative(const Parameters&, double theta_prime_rad, double time_s);
    double ContactRadius(const Parameters&, double theta_prime_rad, double time_s);
    LevelSetSample EvaluateFrontLevelSet(const Parameters&, double r_m, double theta_rad, double time_s);
    LevelSetSample EvaluateContactLevelSet(const Parameters&, double r_m, double theta_rad, double time_s);
    FrontData   ComputeFrontData(const Parameters&, double theta_prime_rad, double time_s);
    ContactData ComputeContactData(const Parameters&, double theta_prime_rad, double time_s);

    Region      ClassifyPoint(const Parameters&, double r_m, double theta_rad, double time_s);
    SharpStates ComputeSharpStates(const Parameters&, double r_m, double theta_rad, double time_s);
    Primitive   SharpField(const Parameters&, double r_m, double theta_rad, double time_s);
    Primitive   SmearedField(const Parameters&, double h, double r_m, double theta_rad, double time_s);
    Primitive   SmearedField(const Parameters&, double h, double r_m, double theta_rad, const FrontData&);
    SmearedSample EvaluateSmearedField(const Parameters&, double h, double r_m, double theta_rad, const FrontData&);

    CellMean  ComputeCellMean(const Parameters&, double h, double r_lo_m, double r_hi_m,
                              double theta_lo_rad, double theta_hi_rad, double time_s,
                              const QuadratureControl& = {});
    Primitive ComputeCellMeanFixedOrder(const Parameters&, double h, double r_lo_m, double r_hi_m,
                                        double theta_lo_rad, double theta_hi_rad, double time_s, int order);
    double    LogarithmicStep(const std::vector<double>& radial_faces_m);
    MeshCellMeans ComputeMeshCellMeans(const Parameters&, const std::vector<double>& radial_faces_m,
                                       const std::vector<double>& theta_faces_rad, double time_s,
                                       const QuadratureControl& = {});
    MeshCellMeans ComputeMeshCellMeansFixedOrder(const Parameters&, const std::vector<double>& radial_faces_m,
                                                 const std::vector<double>& theta_faces_rad, double time_s,
                                                 int order, int sheared_state_table_nodes = 256);
    std::vector<Region> ClassifyMeshCellCentres(const Parameters&, const std::vector<double>& radial_faces_m,
                                                const std::vector<double>& theta_faces_rad, double time_s);

For `kappa = 0` the surface parameter `theta'` is the colatitude `theta`, and
`ComputeFrontData(p, theta, t)`, `ComputeContactData(p, theta, t)` are the
exact answers: radius, `d r_s/d theta`, unit normal, normal speed, the three
states, `u1`, compression, `theta_Bn`, fast and normal Alfven speeds on both
sides, entropy jump, jump residuals, admissibility; for the contact: radius,
normal, normal speed and `v.n` on both sides.

All failures throw `ReferenceError` (`kInvalidInput`, `kNoRoot`,
`kNonUniqueRoot`, `kNonPhysicalState`, `kConvergenceFailure`,
`kInternalConsistency`).  Nothing is clipped, floored or repaired.  A caller
scoring a tracker must treat an exception as "reference unavailable", never as
a pass.  The point-field and cell-mean routines require the jump at the
point's `theta'` to be an admissible fast shock and `rho > 0`, `p > 0`.

Cost: one jump solution takes about 0.1 ms.  For `kappa = 0` one `FrontData`
serves a whole radial ray; use the `SmearedField` overload that takes it.

## Cell means

    <q> = Int_a^b Int_t1^t2 q r^2 sin(theta) dtheta dr / W,
    W   = (b^3 - a^3)/3 (cos t1 - cos t2)
        = (b - a)(a^2 + a b + b^2)/3 * 2 sin((t1 + t2)/2) sin((t2 - t1)/2)

Whole-mesh arrays store cell `(i, j)`, `i` radial, at index
`i * N_theta + j`.  `h` is computed from the radial faces,
`h = ln(r_N/r_0)/N`, and every cell must satisfy
`|ln(r_{i+1}/r_i) - h| <= 1e-12 h`, otherwise `kInvalidInput`.

**Quadrature.**  Two independent tensor Gauss-Legendre rules, `n_low^2` and
`n_high^2` points (nodes by Newton iteration in `long double`).  The mean of
the higher rule is returned;

    estimate_k = | <q_k>_high - <q_k>_low |

is the measured error of the lower rule and a conservative estimate for the
higher one.  A cell is accepted when `estimate_k <= 1e-12 scale_k` for every
component, with the local scale of the specification: the largest absolute
value of the three sharp states of component `k` at the cell centre
`((a+b)/2, (t1+t2)/2)`.  A zero scale demands an exactly zero estimate.
Otherwise the cell is split 2 x 2 and every part is tested with the same
scale and its own volume, to depth 6; then `kConvergenceFailure`.  It is an estimate, not a
bound: a feature much narrower than the node spacing that touches only a
corner of a cell could escape both rules; with `n_w = 1.5` every layer is
resolved.

**Why it converges geometrically.**  `tanh(d/w)` has its nearest poles at
`d/w = +- i pi/2`.  Half a radial cell is `1/(2 n_w) = 1/3` of a half-width,
so in the reference coordinate of a cell the poles are at distance
`(pi/2) 2 n_w = 4.71`; the Bernstein ellipse through them has
`rho = 4.71 + sqrt(4.71^2 + 1) = 9.53` and the error of an n-point rule
falls like `rho^(-2n)`, a factor 91 per order.  This is an expectation; the
orders are chosen from the measurement:

Measured convergence table (test `quadrature`; largest
`|mean_n - mean_24| / local scale` over all cells of 9 whole columns and all
components; cut cells included):

| mesh, t [s] | n=2 | n=3 | n=4 | n=5 | n=6 | n=7 | n=8 | n=10 | n=12 | n=16 |
|---|---|---|---|---|---|---|---|---|---|---|
| 512x128, 0 | 1.49e-04 | 1.19e-06 | 1.53e-08 | 1.82e-10 | 2.03e-12 | 2.14e-14 | 2.22e-16 | 2.19e-16 | 2.19e-16 | 2.19e-16 |
| 512x128, 1800 | 1.40e-04 | 1.41e-06 | 1.60e-08 | 1.56e-10 | 1.53e-12 | 1.64e-14 | 2.82e-16 | 2.82e-16 | 2.82e-16 | 2.15e-16 |
| 512x128, 3600 | 1.40e-04 | 1.01e-06 | 1.17e-08 | 1.42e-10 | 1.76e-12 | 2.13e-14 | 2.73e-16 | 2.73e-16 | 2.19e-16 | 2.73e-16 |
| 1024x256, 0 | 1.16e-04 | 1.06e-06 | 1.18e-08 | 1.29e-10 | 1.38e-12 | 1.65e-14 | 2.22e-16 | 2.19e-16 | 2.22e-16 | 2.22e-16 |
| 1024x256, 1800 | 1.16e-04 | 1.36e-06 | 1.63e-08 | 1.74e-10 | 1.66e-12 | 1.47e-14 | 2.82e-16 | 2.82e-16 | 2.82e-16 | 2.82e-16 |
| 1024x256, 3600 | 9.35e-05 | 1.04e-06 | 1.21e-08 | 1.37e-10 | 1.61e-12 | 1.98e-14 | 3.41e-16 | 2.73e-16 | 2.73e-16 | 2.73e-16 |
| worst | 1.49e-04 | 1.41e-06 | 1.63e-08 | 1.82e-10 | 2.03e-12 | 2.14e-14 | 3.41e-16 | 2.82e-16 | 2.82e-16 | 2.82e-16 |

The error falls by a factor of about 100 per order.  Order 6 misses the gate
(2.0e-12), order 7 is the first below it (2.1e-14), from order 8 on the
entries are the rounding of the double results (one unit in the last place is
2.2e-16).  **Chosen orders: 8 (lower) and 12 (higher).**

**Cost** (one core, this machine): 512 x 128 in 2.0 s, 1024 x 256 in 6.7 s per
time cut (13.6 and 54.5 million field evaluations; 2688 and 5376 jump
solutions, because for `kappa = 0` the angular nodes of a mesh column are
solved once and shared by all its radial cells).

**Sheared variant.**  For `kappa != 0` every quadrature point has its own
`theta'`, and one jump solution per point (about 0.1 ms, 13.6 million points
on the 512 x 128 mesh) would take tens of minutes per mesh and time.  The
whole-mesh routines then read state 2 from a table over one period `pi` of
`theta'` (`QuadratureControl::sheared_state_table_nodes`, default 256
equidistant nodes, 12-point Lagrange interpolation, periodic; 0 selects
direct solutions at every point).  The table is verified at construction
against direct jump solutions at every interval midpoint and must agree to
1e-14 of the largest table value of each component; otherwise the node count
is doubled (up to 16 times the requested number) and finally the call fails
with `kConvergenceFailure`.  Measured: `kappa = 8`, default frame, 256 nodes, error
4.0e-16; `kappa = 6`, sheared frame, 2048 nodes, 5.2e-16.  Means from the
table against means from direct solutions (60 cells): 2.5e-16 of the local
scale.  `ComputeCellMean` (single cell) always uses direct solutions.  For
`kappa = 0` no table is used anywhere.

Sharp classification: `ClassifyMeshCellCentres` returns the region of every
cell centre `((r_i + r_{i+1})/2, (theta_j + theta_{j+1})/2)`.

## Tests

Standard meshes: radial faces logarithmic from 2.5 to 50 R_sun, theta faces
uniform on `[0, pi/2]`; 512 x 128 (`h = 5.851039597e-03`) and 1024 x 256
(`h = 2.925519798e-03`).  Standard cuts: 61 times `t = 0, 60, ..., 3600 s`.
Times are for a Release build on one core.

| Test | Checks | Time | What it establishes |
|---|---|---|---|
| `jump` | 109 | 0.6 s | states 1, 2 satisfy the jump conditions; admissibility; derived quantities; state 3 |
| `geometry` | 94 | 0.1 s | derivatives, normals, normal speeds against differences; exactly radial normal on the axis |
| `field` | 45 | 2.0 s | far field, exact zeros, tag, contact, the blend rebuilt from public pieces |
| `quadrature` | 78 | 52.5 s | convergence table; 1e-12 gate on whole meshes; independent rule; closed-form means |
| `variants` | 51 | 42.3 s | `f_c = 0.97`; `R0 = 45 R_sun`; folded front `kappa = 8` |
| `cuts` | 14 | 3.4 s | the 61 cuts stay inside the mesh; ranges; the two statements about the wind |

Together 391 checks, 0 failures, 101.0 s (g++ 9.4.0, `-O3`, one core).  With
`-DCMAKE_BUILD_TYPE=Debug -DAMHD_SANITIZE=ON` the list passes without a
sanitizer report in 531 s on a free core (quadrature 303 s, variants 198 s);
the test timeout is 300 s, and 1800 s in a sanitizer build.

### `jump` (gate: every residual <= 1e-12 of its scale)

65 colatitudes x 61 cuts = 3965 front points of the default construction; 257
points with `R0 = 45 R_sun`; 1200 points of the sheared frame at `kappa = 6`.
States 1 and 2 are taken as returned, in `(r, theta)` components.

| Quantity | Gate | Measured (worst) |
|---|---|---|
| seven planar residuals of `ComputeJumpResiduals` after projection on `n`, `t` | 1e-12 | 3.8e-16 |
| the same laws in coordinate-free form written in the test (mass, momentum r and theta, induction r and theta, energy) | 1e-12 | 4.6e-16 |
| residual reported by the roots | 1e-12 | 1.1e-16 |
| normal field jump `abs(B2.n - B1.n) / abs(B1)` | 1e-15 | 3.3e-16 |
| admissible fast shock (all flags), one root in the bracket | all | 5422 of 5422 |
| compression between 1 and 4 | all | 3.810695 .. 3.964949 (default), .. 3.985633 (`R0 = 45`), 1.323883 .. 3.999361 (`kappa = 6` sheared frame) |
| `u1`, `u2`, compression, entropy jump, fast and Alfven speeds against formulas in the test | 1e-13 | 3.0e-14 |
| state 1 against a wind formula written in the test | 1e-15 | 4.1e-16 |
| state 3: `rho_3 = D rho_2`, other components identical, tags 0, 0, 1 | exact | exact |

Fast Mach number `u1/c_f1` of the default construction: 7.77 .. 18.42.
Refusals: invalid parameters, a time with `R0 + V t <= 0`, a front slower than
the fast speed (`kNoRoot`).

### `geometry` (gate: relative 1e-8 against 8th-order central differences)

| Quantity | Measured (worst) |
|---|---|
| `d r_s/d theta`, `d r_s/dt` against differences of `FrontRadius` | 2.7e-12, 1.5e-13 |
| gradient of `G_s`, `G_c` (on and off the surfaces; `kappa` = 0, 0.5, 8) | 6.9e-13 |
| unit normal, normal speed against differences of `G` | 4.8e-13, 5.9e-13 |
| exact front and contact data (`kappa = 0`) against differences | normal 6.3e-14, speed 1.7e-13 |
| closed forms `n ~ e_r - (r_s'/r_s) e_theta`, `V_s = (d r_s/dt) n_r`, `V_c = f_c V_s` (gate 1e-15) | 1.6e-16 |
| largest slope `A/sqrt(1 - A)` and largest `theta_Bn = arctan(A/sqrt(1 - A))` (gate 1e-15) | 2.4e-17, 5.6e-17 |
| normal speed = time derivative of the crossing of the surface with the fixed normal line through a surface point (front and contact; `kappa` = 0, 0.5) | 1.6e-13 |
| `theta = 0`, all 61 cuts: `n = (1, 0)`, `d r_s/d theta = 0`, `theta_Bn = 0`, `v_theta2 = B_theta2 = 0` | exact |

### `field`

| Quantity | Gate | Measured (worst) |
|---|---|---|
| more than 20 half-widths from both layers: smeared = sharp state (upstream, ejecta; sheath on the 1024 mesh) | 1e-12 of scale | 2.8e-18 |
| `v_phi`, `B_phi` | exactly 0 | 10200 of 10200 points |
| tag in `[0, 1]`, tag = contact weight, `rho > 0`, `p > 0` | all | all |
| across the contact (+-6 half-widths): `p`, `v`, `B` equal the sheath values | 1e-12 | 8.9e-16 |
| density and tag change across the contact, monotonically | | `rho`: `D rho_2` to `rho_2`, `C`: 1 to 0 |
| weights and field rebuilt in the test from the public level functions | 1e-13 | 8.1e-17, 1.8e-16 |
| weight one half on the front and on the contact | 1e-13 | 6.9e-15, 8.7e-15 |
| beyond 23 half-widths upstream: the field is the wind bit for bit, `v_theta = B_theta = C = 0` | exact | 17 of 17 rays |
| density and tag 6 half-widths from the contact against the one-sided values | 1e-5 | 8.5e-6 |

Along a ray the sheath is `(1 - f_c)/(n_w h)` = 22.8 front half-widths thick
on the 512 mesh, so no sheath point is more than 20 half-widths from both
layers; the sheath far field is checked on the 1024 mesh (45.6 half-widths,
25 sampled points).  Information without a gate: `r div B / |B|` of the sharp
field at t = 1800 s by differences is -0.33 .. 3.34 in the sheath and at most
6e-13 in the wind.

### `quadrature` (gate: error of each mean <= 1e-12 of the local scale)

| Comparison | Cells | Measured (worst) |
|---|---|---|
| A. convergence table (above); default lower order 8 | 9 columns per mesh and time | 3.4e-16 |
| B. two independent rules (8 against 12), whole meshes 512x128 and 1024x256 at t = 0, 1800, 3600 s | all 983040 | 3.1e-16 |
| B. the same over the cells cut by the front or the contact (332 to 665 per mesh and time) | cut cells | 3.1e-16 |
| B. returned means against the fixed rule of order 16, whole meshes (512x128: three times; 1024x256: 1800 s) | all 458752 | 2.9e-16 |
| C. independent rule of order 16 written in the test (own nodes by bisection, own volume, public point function in double), 10 whole columns | 25600 (104 cut) | 6.5e-16 |
| D. far-upstream means at t = 0 against the closed forms `3 rho0 r0^2 (b-a)/(b^3-a^3)`, `3 p0 r0^3 ln(b/a)/(b^3-a^3)`, `u0`; `v_theta`, `B_theta`, `C` exactly zero | 184960 | 2.2e-16 |

No cell of the standard meshes needs subdivision.  Error control: a cut cell
with the orders 2/3 and no subdivision is refused (`kConvergenceFailure`);
with 4/6 it is split into 16 leaves and reproduces the default mean to
7.9e-17.  A radial mesh that is not logarithmic (one face moved by 1e-10) is
refused; the standard faces in double are uniform in `ln r` to 3.7e-14 of `h`
(512) and 7.0e-14 of `h` (1024), against the gate 1e-12 of `h`.

### `variants` (gate: finite, `rho > 0`, `p > 0`; cell means to 1e-12)

| Variant | Measured |
|---|---|
| (i) `f_c = 0.97` | contact 5.206 cells (3.471 half-widths) behind the front on the 512 mesh, 10.412 cells on the 1024 mesh; 512x128 at t = 0, 1800, 3600 s and 1024x256 at 1800 s all admissible; two-rule difference 2.7e-16; the layers overlap (contact weight on the front 1.0e-3) |
| (ii) `R0 = 45 R_sun`, t = 0 | front 18.01 cells (12.00 half-widths) inside the outer boundary at theta = 0, 56.14 cells at pi/2 (512 mesh); admissible; two-rule difference 2.5e-16; the tail of the front layer raises the mean density of the outermost row by 8.9e-11 |
| (iii) `kappa = 8` | at t = 1800 s rays with `0.5059000 <= theta <= 1.0094330 rad` (28.986 .. 57.836 deg) cross the front three times, all others once: 328 of 1024 scanned rays, 41 of the 128 cell-centre rays of the 512 mesh.  The edges from counting sign changes of `G_s` agree with the turning points of the parametric form (0.505900028, 1.009433067 rad) to 4.1e-08 rad.  Field (default jump frame), 512x128 at 1800 s: admissible, 6 cells subdivided, two-rule difference 4.1e-13, 9.8 s |
| (iii) sheared jump frame at `kappa = 8` | no fast shock on 16.9 % of the front (`u1/c_f1` down to 0.2547); refused |
| alternative: `kappa = 6`, sheared jump frame | `u1/c_f1 >= 1.2184`; three crossings for `0 <= theta <= 0.0702383 rad` at t = 1800 s; field admissible, two-rule difference 8.7e-13 |

### `cuts` (default construction, 61 cuts x 257 colatitudes)

| Quantity | Range over hemisphere and sequence |
|---|---|
| front radius | 6.400000 .. 18.349288 R_sun (inside 2.5 .. 50) |
| contact radius | 5.120000 .. 14.679431 R_sun (inside 2.5 .. 50) |
| compression | 3.810695 .. 3.964949 |
| `theta_Bn` | 0 .. 0.219988 rad (12.6044 deg); the maximum equals `arctan(A/sqrt(1 - A))` to 3.9e-7 (sampling) |
| front normal speed `V_s` | 1.600e6 .. 2.000e6 m/s |
| contact normal speed | 1.280e6 .. 1.600e6 m/s |
| `u1` | 1.000e6 .. 1.400e6 m/s; `u1/c_f1` 7.77 .. 18.42; entropy jump 2.09 .. 3.75 |
| normal-Alfven singularity `r_A = (u1/v_An1)^2` | 163.8 .. 2639.7 (above the bracket end 4) |
| `v_2.n - V_c` at the contact | 4.29e4 .. 6.46e4 m/s |
| sheath thickness along a ray, `ln(1/f_c)/h` | 38.137 cells (512), 76.275 cells (1024), at every angle and time; 38 or 39 (76 or 77) cell centres |
| distance to the boundaries | contact >= 122.5 cells from the inner, front >= 171.3 cells from the outer boundary (512 mesh) |

All 15677 jumps are admissible fast shocks.  The wind: `3 p/r` equals
`rho GM/r^2` to 1.0e-16 at 2.5, 8, 20 and 50 R_sun, and `p rho^-gamma` grows
like `r^(2 gamma - 3) = r^(1/3)` (exponent to 8e-20).

## Limits and things not verified

* The field is manufactured (see the top).  In particular `div B != 0` and
  the contact is crossed by the flow.
* The cell-mean error is an estimate from two rules, confirmed by an
  independent rule and by closed forms; it is not a rigorous bound.
* The 1e-12 gate was measured on the two standard meshes (cell aspect
  `r dtheta / dr = 2.1`) with `n_w = 1.5`, at t = 0, 1800 and 3600 s.  Other
  meshes or widths are handled by the error control (subdivision or
  refusal), not by the table.
* On the 512 mesh no sheath point is more than 20 half-widths from both
  layers, so the far-field check of the sheath state exists only on the 1024
  mesh.
* Uniformity in `ln r` is tested relative to `h`
  (`|ln(r_{i+1}/r_i) - h| <= 1e-12 h`).  Faces stored in double carry a
  rounding of about 2e-16 in `ln(r_{i+1}/r_i)`, so a correctly built mesh
  with `h` below about 2e-4 (more than about 10^4 radial cells from 2.5 to
  50 R_sun) could be refused.  This estimate was not tested.
* `kappa != 0`: no exact tracker answers; the field is not regular on the
  axis; the default jump frame is an interpretation (see above).
* The `add_subdirectory` path was exercised with a scratch parent project
  that defines `amhd_reference` from the same two source files; the package
  does not modify `reference/CMakeLists.txt`, so the build from the real
  parent was not run.
* Requires x87 `long double`; only g++ 9.4.0 on x86-64 Linux was tried.
