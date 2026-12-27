# Independent geometry and quadrature oracle (`amhd_reference_geometry`)

Reference values for the ring geometry of the axisymmetric (spherical-meridian)
finite-volume MHD library, obtained by extended-precision numerical quadrature,
plus three analytic test fields with their own checks.  It serves the gates of
`AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`, Section 11, rows "Ring
geometry" and "Flux-function B", and the references of Section 12 items 2-4
and Appendix C4.

**Independence.**  Nothing here includes or links a file of the solver
(`include/`, `src/`, `problems/`, `analysis/`, `tests/`, `archive/` of
`src/models/axisymmetric_mhd`).  The only shared file is the error type of the
reference package, `../include/amps_mhd_reference/error.hpp` with
`../src/error.cpp`.  The ring measures are computed by quadrature of the
literal integrands, not from antiderivatives; the closed forms used to check
them exist only in the tests (`tests/ring_closed_forms.hpp`).

## Layout

| File | Content |
|---|---|
| `include/amps_mhd_reference/ring_quadrature.hpp` | Gauss-Legendre rules, `QuadratureControl`, `QuadratureResult`, `Integrate1D` |
| `include/amps_mhd_reference/ring_measures.hpp` | Part 1: cell, face and edge measures and moments with error estimates |
| `include/amps_mhd_reference/ring_integrals.hpp` | Part 2: adaptive integrals of a field over cell, faces, section, edges |
| `include/amps_mhd_reference/ring_fields.hpp` | Part 3: uniform axial field, flux-function helpers, compact loop, torsional wave |
| `src/ring_core.hpp` | private helpers (two-word pi, compensated sum, angular parametrisation) |
| `src/quadrature.cpp` | rules and the adaptive engine with its error estimate |
| `src/ring_measures.cpp`, `src/ring_integrals.cpp`, `src/ring_fields.cpp` | implementations |
| `tests/geometry_test_support.hpp`, `tests/ring_closed_forms.hpp` | test harness; independent closed forms (tests only) |
| `tests/test_*.cpp` | six test programs, see "Tests" |

## Build and test

Requirements: C++17, x87 extended `long double` (64-bit significand; a
`static_assert` refuses other platforms), CMake >= 3.16.  Fast-math is refused.

Stand-alone (Release is `-O3`):

    cmake -S src/models/axisymmetric_mhd/reference/geometry -B <build> -DCMAKE_BUILD_TYPE=Release
    cmake --build <build>
    cd <build> && ctest -L '^reference$' --output-on-failure

Sanitizers: add `-DCMAKE_BUILD_TYPE=Debug -DAMHD_SANITIZE=ON`
(`-fsanitize=address,undefined`).

Inside the reference package: `add_subdirectory(geometry)` in
`reference/CMakeLists.txt` after the target `amhd_reference` exists.  The
library then links `amhd_reference` for the error type and uses the parent's
`AMHD_REFERENCE_OPT_FLAG` and `AMHD_SANITIZE`.  Tests are registered as
`amhd_reference.geometry.<name>` with the label `reference`.

Every test prints one `PASS`/`FAIL` line per check, `SUMMARY` lines with the
worst errors measured, and a final count; the exit code is 0 only without
failures.

## Geometry conventions

* Coordinates: radius `r` [m], colatitude `theta` [rad] from the `+z` axis,
  `R = r sin(theta)`, `z = r cos(theta)`.  A ring cell is
  `[r_minus, r_plus] x [theta_minus, theta_plus]` revolved by `2 pi`.
* Measures: volume `2 pi r^2 sin(theta) dr dtheta`; radial face
  `2 pi r^2 sin(theta) dtheta` (normal `+r_hat`); angular face
  `2 pi r sin(theta) dr` (normal `+theta_hat`, towards increasing colatitude);
  meridian section `r dr dtheta`; radial edge `dr`; angular edge `r dtheta`;
  ring length `2 pi R`.
* Poles.  `theta == 0` is the north pole.  Every `theta >= kSouthPoleColatitude`
  (the binary64 `M_PI`, as a mesh holds it) is the south pole exactly; values
  above the long double `kPi` are refused.  Other colatitudes are taken as the
  real numbers they are: distances to the south pole and to the equator are
  formed with a two-word pi, so `sin` and `cos` are accurate to rounding next
  to both poles and at the equator.
* Zero-measure objects return exactly `0.0`: the angular face and the ring
  length on the axis.  For a collapsed angular face `mean_R = 0`, `mean_r` is
  the limit (r-weighted mean) and `mean_theta` the face colatitude.

## Part 1: ring measures (`ring_measures.hpp`)

    CellMeasures ComputeCellMeasures(const RingCell&);
    FaceMeasures ComputeRadialFaceMeasures(const RadialFace&);
    FaceMeasures ComputeAngularFaceMeasures(const AngularFace&);
    Estimate     RingLength(long double r, long double theta);

`CellMeasures` holds, each as `Estimate {value, abs_error}`: `volume`,
`meridian_area`, the integrals over the volume of `r`, `theta`, `R`, `z`,
`R^2`, `r^3/3`, `-cos(theta)`, `1/r`, `cot(theta)/r`, and the volume means of
the first seven.  `FaceMeasures` holds `area` and the area integrals and means
of `R`, `r`, `theta`.  The pressure identities of the proposal follow from the
members: `2 * integral_inv_r = A_r(r_plus) - A_r(r_minus)` and
`integral_cot_theta_over_r = A_theta(theta_plus) - A_theta(theta_minus)`,
polar caps included.

Method: fixed tensor Gauss-Legendre rules (4 points in `r`, exact for the
polynomial radial integrands; 16 in `theta`) on 1, 2, 4, ... panels per
direction until two levels agree to the rounding allowance; the integrands are
entire functions resolved at the first level.  Reported relative error
estimates are about 2e-18; an integral that does not settle throws
`ReferenceError(kConvergenceFailure)`.  Invalid input throws `kInvalidInput`.

## Part 2: adaptive integrators (`ring_integrals.hpp`, `ring_quadrature.hpp`)

    QuadratureResult IntegrateCellVolume     (const RingCell&,    f, control);
    QuadratureResult IntegrateMeridianSection(const RingCell&,    f, control);
    QuadratureResult IntegrateRadialFace     (const RadialFace&,  f, control);
    QuadratureResult IntegrateAngularFace    (const AngularFace&, f, control);
    QuadratureResult IntegrateRadialEdge     (const RadialEdge&,  f, control);
    QuadratureResult IntegrateAngularEdge    (const AngularEdge&, f, control);
    QuadratureResult Integrate1D(const Function1D& f, long double a, long double b, control);

`f` is either `long double(long double r, long double theta)` or
`long double(const MeridianPoint&)`; the point carries `r, theta, sin_theta,
cos_theta, R, z` accurate next to the poles and the equator.

`QuadratureControl`: `rel_tol` (of |integral|), `rel_tol_l1` (of the integral
of |f|), `abs_tol`; converged when the error estimate is below the largest of
the three.  `order` (4..32, default 12), `initial_panels` per direction,
`max_evaluations`, `sample_limits`.

`QuadratureResult`: `value` (NaN unless converged), `estimate` (best number
whatever the status), `abs_error`, `l1`, `evaluations`, `panels`, `status`
(`kConverged`, `kMaxEvaluations`, `kMaxDepth`, `kRoundoffLimited`,
`kNonFiniteIntegrand`).  `ValueOrThrow` turns a failure into an exception.
A failed integral never looks like a number.

### Error estimate, and why it has three parts

Global adaptive bisection with n-point tensor Gauss-Legendre rules; the value
of a panel is the sum over its children.  The estimate of a panel is

    max( 2 d / (1 - rho),  2 eta ) + trace

1. `d`: difference between the panel's own rule and its children's sum,
   extrapolated geometrically with `rho = d / d_parent <= 0.9`.
2. `eta`: size of the two highest Legendre modes of the children's node
   values.  On data that do not resolve the integrand the errors of the two
   levels can coincide and `d` is accidentally tiny (measured: `d` 2700 times
   below the true error on a panel clipping the edge of a narrow bump).
3. `trace`: the integrand is also sampled at the panel ends (2-D: on the
   panel edges) and compared with the panel's interpolant.  A Gauss rule has
   no node within 0.9 % (n = 12) of a panel end; a kink or jump inside that
   gap is invisible to the rule and to both levels.  With `d` alone, a quarter
   of 3000 random step and kink integrals were reported as converged with an
   error estimate near 1e-19 and actual errors as large as 5.6e-5.

Evidence: 120000 random 1-D integrals of `(x - c)_+^p`, p = 0..6, orders 6
and 12, tolerances 1e-6, 1e-10, 1e-14 (a sweep outside the test suite; source
and output are kept with the test logs) and the sweeps in the unit tests (6000
in 1-D, 40 random bumps in 2-D) show no case of "actual error > reported
estimate".  It is still an estimate, not a proof.

Consequences:

* A panel is accepted only when the integrand is resolved to the tolerance by
  its degree n-1 interpolant.  For smooth integrands the reported error is far
  above the actual error, and orders below 8 are slow at tight tolerances.
* `sample_limits = true` (default) evaluates the integrand at the limits of
  the domain.  A field that is infinite there is reported as
  `kNonFiniteIntegrand`.  Set it to `false` for integrable singularities at
  the limits; a kink or jump closer to a limit than the first node there is
  then not detected.
* On the axis the volume and radial-face measures vanish: the field is not
  called there and the integrand is taken as 0, its limit for a field bounded
  near the axis.  `cot(theta)/r` is not bounded there: use
  `sample_limits = false` (with the default it is reported as not converged).
* Sampling limit: the one case in which a wrong number comes back with
  status `kConverged`.  The widest gap between sample points in a direction
  is about `0.8/(initial_panels order)` of the domain width (0.065 for the
  defaults).  A feature narrower than that can lie between all sample points
  of the initial pass; the result is then typically an exact 0.  In a sweep
  of 600 random bumps of radius 0.01..0.15 in a unit cell with
  `initial_panels` = 1..8, 56 were missed in this way.  Choose
  `initial_panels` so that the gap is well below the smallest feature of the
  integrand; the caller has to know that size.
* Rounding allowance `16 epsilon L1` is added to every estimate; a tolerance
  below it gives `kRoundoffLimited`.

## Part 3: analytic fields (`ring_fields.hpp`)

### Flux function: sign and orientation

`Psi(R, z)` [Wb] is the magnetic flux through the disc of radius `R` at height
`z`, counted positive along `+z`.  Then

    B_R = -(dPsi/dz)/(2 pi R),      B_z = (dPsi/dR)/(2 pi R),
    B_r = (dPsi/dtheta)/(2 pi r^2 sin(theta)),   B_theta = -(dPsi/dr)/(2 pi r sin(theta)),

and for the faces of a cell (normals `+r_hat` and `+theta_hat`)

    F_r     = integral of B_r dA     = Psi(r, theta_plus) - Psi(r, theta_minus),
    F_theta = integral of B_theta dA = -( Psi(r_plus, theta) - Psi(r_minus, theta) ).

`F_r(r_plus) - F_r(r_minus) + F_theta(theta_plus) - F_theta(theta_minus) = 0`
for every cell.  Example (uniform field `Bz > 0`, `Psi = pi R^2 Bz`): the flux
through a northern polar cap is `+pi R^2 Bz`, through a southern polar cap
`-pi R^2 Bz`, and through a cone in the northern hemisphere
`-pi (R_plus^2 - R_minus^2) Bz`.  The test verifies these signs numerically
and that the opposite sign for `F_theta` contradicts the quadrature.

Functions: `UniformAxialField`, `UniformAxialPsi`; `FluxFunctionAtCorner`,
`RadialFaceFluxFromPsi`, `AngularFaceFluxFromPsi` (corner differences);
`PoloidalFieldFromCylindricalGradient`, `PoloidalFieldFromSphericalGradient`
(analytic derivatives; refused on the axis), `PoloidalFieldFromPsiNumerical`
and `DifferentiateRichardson` (numerical derivatives with an error estimate);
`IntegrateRadialFaceFlux`, `IntegrateAngularFaceFlux` (quadrature of `B.n`);
`CompactFluxLoop` with `CompactLoopPsi`, `CompactLoopGradient`,
`CompactLoopField` (regular on the axis), `TranslateLoop`.

The compact loop is `Psi = A (R/a)^2 (1 - rho^2)^m` for `rho < 1`, zero
outside, `rho^2 = ((R - R0)^2 + (z - z0)^2)/a^2`; `m >= 2` (default 4: `B`
twice continuously differentiable).  `R0 = 0` centres it on the axis.

### Linear torsional Alfven wave

Uniform density `rho`, uniform field `Bz z_hat`, `v_A = Bz / sqrt(mu0 rho)`,
`mu0 = 1.25663706212e-6`:

    dv_phi = eps v_A (R/r_max) cos[k (z - v_A t)],     dB_phi = -sqrt(mu0 rho) dv_phi.

Derivation.  Linearise ideal MHD about the static uniform state for an
axisymmetric, purely toroidal perturbation `v = v_phi phi_hat`,
`b = b_phi phi_hat`.  The azimuthal components of the momentum and induction
equations are

    rho d_t v_phi = (Bz/mu0) d_z b_phi,        d_t b_phi = Bz d_z v_phi,

because `B0.b = 0` (no magnetic-pressure perturbation at first order) and `B0`
is uniform.  Hence `d_t^2 v_phi = v_A^2 d_z^2 v_phi`: any `f(R) g(z - v_A t)`
with `b_phi = -sqrt(mu0 rho) v_phi` is a solution travelling towards `+z`.
`f = R/r_max` keeps `v_phi/R` regular on the axis.  The test checks both
equations by numerical differentiation.

First neglected term.  At second order the toroidal perturbation exerts a
poloidal force density

    rho v_phi^2/R R_hat  -  b_phi^2/(mu0 R) R_hat  -  grad( b_phi^2/(2 mu0) ).

The centrifugal and hoop terms cancel exactly because `b_phi^2/mu0 = rho
v_phi^2`.  What remains is the magnetic-pressure (ponderomotive) force

    -grad[ rho eps^2 v_A^2 (R/r_max)^2 cos^2(k (z - v_A t)) / 2 ],

of relative size `eps R/r_max` against the linear Lorentz force, i.e.
`dB_phi^2/Bz^2 <= eps^2` (1e-8 for eps = 1e-4) against the background magnetic
pressure.  It is poloidal and even in `eps`: it drives density, pressure and
poloidal-field perturbations of order `eps^2` that are identical for `+eps`
and `-eps` and cancel in the antisymmetric response.  The toroidal equations
have no second-order term (`v x b = 0` for parallel toroidal vectors, and the
advective term needs a poloidal velocity), so the first correction to
`dv_phi`, `dB_phi` is of order `eps^3`, a relative `eps^2`.

Functions: `TorsionalWaveAlfvenSpeed`, `TorsionalWaveVphi`,
`TorsionalWaveBphi` (as functions of `(r, theta, t)` or `(MeridianPoint, t)`),
cell integrals `TorsionalWaveAngularMomentum` (`integral rho R v_phi dV`) and
`TorsionalWaveToroidalFlux` (`integral B_phi r dr dtheta`), and the boundary
terms of their evolution laws with `E = -v x B` (`E_r = v_phi B_theta`,
`E_theta = -v_phi B_r`) and the Maxwell stress:

    d/dt integral B_phi r dr dtheta = -[ integral E_theta r dtheta ]_(r-)^(r+) + [ integral E_r dr ]_(theta-)^(theta+)
    d/dt integral rho R v_phi dV    = -[ G_r ]_(r-)^(r+) - [ G_theta ]_(theta-)^(theta+),   G = integral R (-B_phi B_n/mu0) dA

(`TorsionalWaveAngularEdgeEmf`, `TorsionalWaveRadialEdgeEmf`,
`TorsionalWaveRadialFaceAngularMomentumFlux`,
`TorsionalWaveAngularFaceAngularMomentumFlux`).

## Tests

| Test | What it establishes |
|---|---|
| `quadrature_engine` | Gauss-Legendre rules (orders 1..64); known 1-D integrals; tolerance ladders; 6000 random kinks and jumps with "actual <= estimate"; every failure status; refusals |
| `ring_measures` | Part 1 against closed forms: random cells, both polar caps, thin cells, stretched shells, mirror symmetry, pressure identities, Part 1 against Part 2, other charts and rotated axes |
| `ring_sums` | sums over tilings: full shells (uniform and geometric radial spacing, both polar caps), hemispheres, sectors, against analytic solid angle, volume and moments |
| `ring_integrals` | Part 2 on ring objects: elementary fields, compact bumps with known integrals, random bumps, the Gaussian ring of Section 12, tolerance ladder, failure reporting |
| `flux_function` | Stokes: quadrature of `B.n` against corner differences of `Psi` for the uniform field and compact loops off the axis, on the axis and translated; divergence closure; numerical derivatives |
| `torsional_wave` | fields, linearised equations, shell integrals against cylindrical-chart closed forms, cell evolution laws, exact antisymmetry in `eps` |

## Interpretation of "rotated axes"

The Section 11 row "Ring geometry" asks for a cross-check "with rotated axes".
For an axisymmetric ring the proposal does not say which rotation is meant.
It is implemented in `test_ring_measures.cpp` as three independent checks:

1. the polar reflection `theta -> pi - theta` (mirrored cells give mirrored
   measures);
2. the volume from the divergence theorem with a Cartesian direction tilted by
   an arbitrary angle from the symmetry axis and a shifted origin,
   `V = closed integral of ((x - x0).e)(n.e) dA`, the azimuthal integral done
   with a periodic trapezoid rule;
3. the cylindrical chart: volume and meridian area by slices `z = const`,
   zone areas by Archimedes' theorem and cone-frustum areas.

If the proposal means something else (for instance a mesh whose polar axis is
tilted against the symmetry axis), that case is not covered.
