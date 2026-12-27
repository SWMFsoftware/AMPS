# Radial reference code R1

## Purpose

This directory holds an independent reference code for the axisymmetric MHD
library. It computes the response of two spherically symmetric equilibria of an
ideal gas to a small pressure pulse and stores that response in text files. A
two-dimensional solver that runs the same problem on a spherical or cylindrical
mesh can be compared with these files through the evaluator of this library,
which returns point values and volume-weighted cell means.

The code was written without reading the solver that it will judge. The only
file shared with the rest of the reference package is the error type
(`../include/amps_mhd_reference/error.hpp` and `../src/error.cpp`).

Every number in this document was measured by the tests of this directory with
g++ 9.4.0 on x86-64 in the default Release build, pinned to one core of a
shared machine. The tests print the same numbers again whenever they run. The
exceptions are two measurements named under "Production settings" and the
comparison of builds under "Build and run".

## Equations and units

The model is spherically symmetric ideal gas dynamics with the potential of a
point mass and a prescribed heating rate. The unknowns are the primitive
variables density `rho`, radial velocity `v` and pressure `p`, and the
equations are used in their non-conservative form:

    d(rho)/dt + v d(rho)/dr + rho (dv/dr + 2 v / r)     = 0
    dv/dt     + v dv/dr     + (1/rho) dp/dr + GM / r^2  = 0
    dp/dt     + v dp/dr     + gamma p (dv/dr + 2 v / r) = (gamma - 1) Q(r)

All quantities are in SI units: `r` in m, `rho` in kg m^-3, `v` in m s^-1
(positive away from the centre), `p` in Pa, the heating power per unit volume
`Q` in W m^-3, `GM` in m^3 s^-2 and the time `t` in s. The frame is the
inertial frame centred on the point mass, and `t = 0` is the instant at which
the pulse is added.

| Constant | Value |
| --- | --- |
| Solar radius `R_sun` | 6.957e8 m |
| Gravitational parameter `GM` | 1.3271244e20 m^3 s^-2 |
| Adiabatic index `gamma` | 5/3 |
| Reference radius `r0` | 2.5 `R_sun` |
| Reference density `rho0` | 1e-14 kg m^-3 |
| Wind speed `u0` | 6.0e5 m s^-1 |
| Reference pressure `p0 = rho0 GM / (3 r0)` | 2.543e-4 Pa (computed) |
| Heating amplitude `Q0 = u0 p0 / (2 r0)` | 4.387e-8 W m^-3 (computed) |
| Sound speed at `r0`, `sqrt(gamma p0 / rho0)` | 2.059e5 m s^-1 (computed) |

The scaled radius is `x = r / r0`.

## The equilibria

### Wind

The wind is `v = u0`, `rho = rho0 x^-2`, `p = p0 x^-3` with the heating rate
`Q = Q0 x^-4`. It is an exact steady solution, as the three equations show one
by one.

*Continuity.* With `d(rho)/dr = -2 rho0 x^-3 / r0` and `dv/dr = 0` the two terms
are `v d(rho)/dr = -2 u0 rho0 x^-3 / r0` and `rho 2 v / r = +2 u0 rho0 x^-3 / r0`.
Their sum is zero. This is the statement that the mass flux `r^2 rho v` does not
depend on `r`.

*Momentum.* The advection term `v dv/dr` vanishes. The pressure term is
`(1/rho) dp/dr = -3 p0 x^-4 / (r0 rho0 x^-2) = -3 p0 / (rho0 r0) x^-2`, and the
gravity term is `GM / r^2 = GM / r0^2 x^-2`. Both fall as `x^-2`, so they cancel
at every radius if and only if `3 p0 / (rho0 r0) = GM / r0^2`, which is the
definition `p0 = rho0 GM / (3 r0)`.

*Pressure.* The advection term is `v dp/dr = -3 u0 p0 x^-4 / r0` and the
compression term is `gamma p 2 v / r = 2 gamma u0 p0 x^-4 / r0`. Their sum,
`(2 gamma - 3) u0 p0 x^-4 / r0`, must equal `(gamma - 1) Q`. This gives
`Q = Q0 x^-4` with `Q0 = (2 gamma - 3) / (gamma - 1) u0 p0 / r0`, which is
`u0 p0 / (2 r0)` for `gamma = 5/3`.

The sound speed of the wind is `c = sqrt(gamma p0 / rho0) x^-1/2`. The Mach
number is 2.914 at the inner end of the domain and grows outwards, so the wind
is supersonic everywhere in the domain.

### Static atmosphere

The static equilibrium is `v = 0`, `rho = rho0 exp[3 (r0 / r - 1)]`,
`p = cT2 rho` with `cT2 = p0 / rho0 = GM / (3 r0)`, and `Q = 0`. With `v = 0`
and `Q = 0` the continuity and the pressure equation hold term by term. In the
momentum equation `(1/rho) dp/dr = cT2 d(ln rho)/dr = -3 r0 cT2 / r^2`, which
cancels `GM / r^2` because `3 r0 cT2 = GM`. The background is isothermal, the
perturbations are adiabatic, and the sound speed `sqrt(gamma cT2)` is
2.059e5 m s^-1 at every radius.

### Uniform gas (qualification only)

The third state is a uniform gas at rest with the density `rho0` and the
pressure `p0`, without gravity (`GM = 0`) and without heating. Every term of
the three equations vanishes. It exists because the response of this state has
a closed form (test (a) below).

## The pulse and the response

At `t = 0` the pressure is raised by

    dp(r) = eps p_q(r) cos^4[ pi (r - r_c) / (2 w) ]   for |r - r_c| < w,

and by nothing elsewhere. Density and velocity are not changed. `p_q` is the
equilibrium pressure, `eps = 1e-3`, `w = 5 R_sun`, and the centre is
`r_c = 10 R_sun` on the wind and `r_c = 20 R_sun` on the static atmosphere. The
domain is `2.5 R_sun <= r <= 50 R_sun` and the response is taken at
`t = 10,800 s`.

The response is the state of the run that starts with the pulse minus the state
of the run that starts without it. Both runs are made by the same code on the
same points with the same sequence of time steps. The three components are
`d_rho(r)`, `d_v(r)` and `d_p(r)`.

The pulse is three times continuously differentiable. Its fourth derivative
jumps at the two edges of its support, and these jumps travel with the
characteristics.

## Method

The method was fixed by a recorded decision and is not a choice of this code.

* The unknowns are the primitive variables in the non-conservative form above.
* The grid has `N` uniformly spaced points
  `r_i = r_min + (r_max - r_min) i / (N - 1)`. The first and the last point lie
  on the ends of the domain. A grid of `2 N - 1` points contains the grid of `N`
  points bit for bit as every second point.
* Radial derivatives are fourth-order finite differences on five points. With
  the spacing `h`, the centred formula
  `(f[i-2] - 8 f[i-1] + 8 f[i+1] - f[i+2]) / (12 h)` is used at the points
  `2 .. N-3`. The closures are
  `(-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4) / (12 h)` at the point 0,
  `(-3 f0 - 10 f1 + 18 f2 - 6 f3 + f4) / (12 h)` at the point 1, and their
  mirror images at the points `N-2` and `N-1`. All five formulas are exact for
  polynomials of degree four.
* Time integration is the classical fourth-order Runge-Kutta method with a
  fixed step `dt = T / n`. Here `T` is the final time and `n` is the smallest
  whole number for which `dt <= C h / s_max`, where `C` is the Courant number
  and `s_max` is the largest `|v_q| + c_q` of the equilibrium on the grid. The
  step depends on the equilibrium only, so the two runs of a response use the
  same steps.
* There is no limiter, no shock capturing, no filter and no added dissipation.
  A state with a density or pressure that is not positive, or with a value that
  is not finite, stops the run with an error. Nothing is clipped or repaired.
* All arithmetic of the model and of the integrator is `long double` with a
  64-bit significand (x87 extended precision; the code refuses to compile
  otherwise). The two runs are subtracted in that precision and the difference
  is rounded once to binary64. The stored response therefore carries the
  precision of the response itself and not of the background.

## Boundary treatment

*Wind, inner end.* The wind is supersonic, so all three characteristics enter
the domain at the inner end. The three variables of the first point are held at
their equilibrium values.

*Wind, outer end.* All three characteristics leave. The last point is advanced
like any other point, with the one-sided difference formulas.

*Static atmosphere and uniform gas.* The three variables of the first and of
the last point are held at their equilibrium values. This prescribes more than
the one characteristic that enters at each end. It is exact as long as no
disturbance has reached an end, which is the case for the production response
(see the margins in test (e)). Its consequence at much later times is described
under "Limits of validity".

No filter was added. Within the production time no instability was observed:
the unperturbed runs drift at truncation level and converge with the fourth
power of the spacing, and the production responses are exactly zero next to
every end that the pulse has not reached, except for 3.0e-11 of the amplitude
at the inner end of the wind (test (e)).

## Production settings

| Setting | Value |
| --- | --- |
| Points of the base grid `N` | 4751 (4750 intervals of 0.01 `R_sun`, 500 intervals per half-width `w`) |
| Points of the fine grid ("2N") | 9501 (9500 intervals; contains the base grid) |
| Points of the half grid ("N/2") | 2376 (2375 intervals; contained in the base grid) |
| Courant number | 0.5 |
| Final time | 10,800 s |
| Steps of the wind runs, half / base / fine | 1252 / 2503 / 5005 (base step 4.3148 s) |
| Steps of the static runs, half / base / fine | 320 / 640 / 1279 (base step 16.875 s) |
| Wall time of a wind response (two runs), half / base / fine | 0.9 s / 3.4 s / 14.2 s |
| Wall time of a static response (two runs), half / base / fine | 0.2 s / 0.9 s / 3.5 s |

The same `N` and the same Courant number serve both equilibria. The fine grid
has `2 N - 1` points, not `2 N`, so that the grids nest and the two responses
can be compared on identical points without interpolation.

Two measurements were made once with the program `amhd-radial-pulse` and are
not repeated by the tests. First, halving the Courant number to 0.25 on the
base grid changes the response in the volume-weighted L1 norm by at most
9.5e-11 (wind) and 1.8e-11 (static) of its norm, so the error of the time
integration is far below the error of the differences. Second, a build without
optimisation (`-DCMAKE_BUILD_TYPE=Debug`) writes base files that are identical
byte for byte to those of the Release build.

## Contents

| Path | Content |
| --- | --- |
| `include/amps_mhd_reference_radial/model.hpp`, `src/model.cpp` | Constants, the parameter structure with the presets `WindParameters`, `StaticParameters` and `UniformParameters`, the point functions of the equilibria (`rho`, `v`, `p`, `Q`, sound speed), the pulse, and `PrimitiveTimeDerivative`, the right-hand side of the three equations at one point. |
| `src/kernel.hpp` | The arithmetic of that right-hand side, shared by the point function and by the integrator. |
| `include/amps_mhd_reference_radial/solver.hpp`, `src/solver.cpp` | `GridPoints`, `FourthOrderDerivative`, `Run` (one initial state to a final time) and `Response` (both runs and their difference). |
| `include/amps_mhd_reference_radial/response.hpp`, `src/response.cpp` | `ResponseProfile`, `ResponseEvaluator` (point values and volume-weighted means) and `VolumeWeightedL1`. |
| `include/amps_mhd_reference_radial/response_file.hpp`, `src/response_file.cpp` | `WriteResponseFile` and `ReadResponseFile`. |
| `apps/amhd_radial_pulse.cpp` | The program `amhd-radial-pulse`. |
| `tests/` | The test support, the closed-form solution, the shared measurements and the ten tests. |

All names are in the namespace `AMPS::MHD::Reference::Radial`. Invalid input and
failures are reported by throwing `AMPS::MHD::Reference::ReferenceError`; the
library never exits the process.

### The evaluator

`ResponseEvaluator::PointValue(r)` returns the three components at any radius
of the domain. `ResponseEvaluator::CellMean(r_lo, r_hi)` returns their
volume-weighted means, `integral f r^2 dr / integral r^2 dr`, over a spherical
shell. Both use a piecewise polynomial interpolant of degree five, which is
sixth-order accurate: on the grid interval `[r_i, r_i+1]` it is the polynomial
through the six points `i-2 .. i+3`, shifted at the two ends of the grid to stay
inside it. The mean integrates the interpolant times `r^2`, a polynomial of
degree seven on each grid interval, with the four-point Gauss-Legendre rule,
which is exact for that degree. The evaluator does not extrapolate and refuses
radii outside the domain.

### The file

A response file is plain text. It starts with 25 lines of the form `key=value`
that carry the format name and version, the equilibrium, every constant, the
derived pressure `p0` and heating amplitude `Q0`, the pulse, the domain, the
number of points, the Courant number, the number of steps, the time step, the
final time, the filter strength (always 0, because the code has no filter), the
list of columns and a checksum of the data. Then follows one line per point with
seven numbers: the radius, `d_rho`, `d_v`, `d_p` and the analytic equilibrium
values of `rho`, `v` and `p`. Every number is printed with exactly 17
significant digits, which reproduces a binary64 value exactly. The checksum is
the 64-bit FNV-1a hash of the data lines.

The reader refuses a file that cannot be opened, that does not end with a line
feed, that has a missing, repeated, unknown or malformed header key, a number
that is not finite or not completely parsed, a wrong number of lines or columns,
data that do not match the checksum, derived values or equilibrium columns that
do not match the parameters, or radii that are not the uniform grid of the
header.

### The program

    amhd-radial-pulse --equilibrium wind|static --points N --output FILE
                      [--final-time S] [--cfl C]

The program computes one response and writes its file. The defaults are the
production final time of 10,800 s and the production Courant number 0.5. The
exit status is 0 if the file was written, 1 if the computation or the write
failed, and 2 for a usage error. `--help` prints the usage text and exits with
status 0.

## Tests

The tests are plain executables that print one `PASS` or `FAIL` line per check,
`INFO` lines for numbers without a gate, and a summary line. A test exits with
status 0 only if no check failed. The nine tests with the label `reference` are
quick; the test with the label `reference-ladder` makes the production runs.
The letters (a) to (g) are those of the task description of this code.

| CTest name | Label | Checks | Wall time |
| --- | --- | --- | --- |
| `amhd_reference.radial.model` | `reference` | 63 | 0.01 s |
| `amhd_reference.radial.differences` | `reference` | 50 | 0.01 s |
| `amhd_reference.radial.equilibrium_drift` | `reference` | 13 | 25.2 s |
| `amhd_reference.radial.closed_form` | `reference` | 18 | 27.0 s |
| `amhd_reference.radial.convergence` | `reference` | 12 | 2.9 s |
| `amhd_reference.radial.evaluator` | `reference` | 47 | 0.8 s |
| `amhd_reference.radial.pulse_diagnostics` | `reference` | 10 | 8.7 s |
| `amhd_reference.radial.response_file` | `reference` | 57 | 0.03 s |
| `amhd_reference.radial.program` | `reference` | 26 | 0.04 s |
| `amhd_reference.radial.production_ladder` | `reference-ladder` | 33 | 54.6 s |

All 329 checks pass. The nine quick tests take 64.7 s together. The wall times
are those of one run and change by a few percent from run to run.

### (a) Closed-form qualification: `closed_form`

**Gate: the largest error of each component is at most 1e-6 of the largest exact
value of that component.**

The test runs a spherical sound pulse in the uniform gas, with the pulse shape
and half-width of the production problems, on a grid with the production
spacing of 0.01 `R_sun`. The exact linear solution is as follows, with
`c^2 = gamma p / rho`, `F(s) = s dp0(s)` and `G' = F`.

    dp(r, t)     = [ F(r - c t) + F(r + c t) ] / (2 r)
    drho(r, t)   = [ dp(r, t) - dp0(r) ] / c^2
    rho dv(r, t) = [ F(r - c t) - F(r + c t) ] / (2 r c)
                   + [ G(r + c t) - G(r - c t) ] / (2 r^2 c)

The pressure formula holds because `r dp` obeys the plane wave equation. The
density formula is the time integral of `d(dp)/dt = c^2 d(drho)/dt`; the part
`-dp0 / c^2` is the entropy perturbation, which stays where the pulse was put.
The velocity formula is the time integral of `rho d(dv)/dt = -d(dp)/dr`, carried
out term by term. `G` has a closed form because
`cos^4 a = 3/8 + cos(2a)/2 + cos(4a)/8`. Between the two sound pulses a steady
outward flow `r^2 dv = integral of s dp0 ds / (2 rho c)` remains. The derivation
is written out in `tests/sound_pulse_closed_form.hpp`.

The closed form is checked on its own before it is used. The velocity formula
agrees with a direct Gauss-Legendre time integral of the exact pressure gradient
to 1.2e-18 of the velocity scale (gate 1e-15). The three formulas satisfy the
linearised equations, evaluated by numerical differentiation, to 2.7e-9 of the
largest term (gate 1e-7).

The uniform domain is `2.5 R_sun <= r <= 80 R_sun` with the pulse centred at
`40 R_sun`, which gives 7751 points. The comparison is made at
`t = 6 w / c = 101,368.892 s` after 6001 steps, when each sound pulse has
travelled 30 `R_sun`, three times the full width of its support. The ingoing
pulse is then 2.5 `R_sun` and the outgoing pulse 5 `R_sun` away from the nearest
end. The exact solution is linear and the code is not, so the amplitude is
lowered to `eps = 2e-9` and the run is repeated with `eps = 1e-9`.

| Component | Max error, `eps = 2e-9` | Max error, `eps = 1e-9` | Nonlinear part at `eps = 2e-9` | L1 error, `eps = 2e-9` |
| --- | --- | --- | --- | --- |
| `d_rho` | 6.323e-8 | 6.269e-8 | 2.333e-8 | 2.138e-8 |
| `d_v` | 7.402e-8 | 7.339e-8 | 2.332e-8 | 1.501e-8 |
| `d_p` | 6.332e-8 | 6.118e-8 | 2.139e-8 | 2.504e-8 |

The gate is met with a margin of more than a factor of ten. The nonlinear part
is twice the largest change of the response per unit amplitude when `eps` is
halved; it is below the gate, and the error barely changes with `eps`, so the
measured error is the discretisation error. The largest error occurs at
`r = 5.01` to `5.02 R_sun`, at the inner edge of the ingoing pulse. The run of
7751 points and 6001 steps takes 13.5 s for the two runs of one response.

### (b) Convergence: `convergence`

**Gate: the measured order of the volume-weighted L1 error lies between 3.5 and
4.5.**

The closed-form case is run on 776, 1551 and 3101 points with `eps = 2e-9`.

| Points | L1 error `d_rho` | L1 error `d_v` | L1 error `d_p` | Max error `d_rho` | Max error `d_v` | Max error `d_p` |
| --- | --- | --- | --- | --- | --- | --- |
| 776 | 4.270e-5 | 5.101e-5 | 8.540e-5 | 8.818e-5 | 9.957e-5 | 8.818e-5 |
| 1551 | 2.735e-6 | 3.265e-6 | 5.466e-6 | 1.045e-5 | 1.212e-5 | 1.045e-5 |
| 3101 | 1.804e-7 | 2.104e-7 | 3.529e-7 | 1.168e-6 | 1.373e-6 | 1.168e-6 |

The order of the L1 error is 3.965, 3.966 and 3.966 between the first two grids
and 3.922, 3.956 and 3.953 between the last two, for `d_rho`, `d_v` and `d_p`.
The maximum error over the points that are more than 0.4 `w` away from each of
the six edges of the exact response is gated to the same window; its order is
between 3.992 and 4.104. The order of the maximum error over all points is 3.04
to 3.16 and has no gate: it is limited by the jump of the fourth derivative at
the edges of the pulse.

### (c) Equilibria: `model`, `differences`, `equilibrium_drift`

**Gate: the residual of the steady equations with exact derivatives is zero to
rounding.** `model` evaluates the right-hand side of the three equations, the
same arithmetic that the integrator uses, with the closed-form derivatives of
each equilibrium at 401 radii of the domain. Relative to the sum of the
magnitudes of the cancelling terms the largest residual is 1.330e-19 (wind,
momentum equation); the allowance is 32 units of rounding of `long double`,
3.469e-18. The residuals of the uniform state are exactly zero. The closed-form
derivatives agree with numerical derivatives to 1.1e-14 (gate 1e-11).

`model` also compares the right-hand side with the one that follows from the
conservation form of mass, momentum and total energy in spherical symmetry, on
smooth states that are not equilibria and have non-zero gradients, outflow and
inflow. The largest difference is 9.0e-19 of the terms (gate 2048 units of
rounding, 2.2e-16). This check exercises every term, including `v dv/dr`, which
vanishes in both equilibria.

`differences` checks the difference operator and the grid. The five formulas
reproduce the derivatives of polynomials up to degree four to 6.5e-18 and are
not exact for degree five. The measured order on a smooth function is 3.987 and
3.997 for the centred formula and 3.991 and 3.998 for the one-sided formulas
(gate 3.5 to 4.5). The derivative of a constant is exactly zero, the grids nest
bit for bit, held points keep their values exactly, and a pulse of zero
amplitude gives a response that is exactly zero.

**Gate: an unperturbed run drifts only at truncation level, and the drift
converges with an order between 3.5 and 4.5.** The exact equilibrium sampled at
the points is not a steady state of the difference equations, so an unperturbed
run drifts by the truncation error. The drift is the largest over the points of
`|rho - rho_q| / rho_q`, `|v - v_q| / c_q` and `|p - p_q| / p_q` at 10,800 s.
The level gate is ten times `28 (h / r_min)^4 = 7.168e-9`, the relative
truncation error of the centred formula on `p = p0 x^-3` at the inner end.

| Run | Drift `rho` | Drift `v` | Drift `p` |
| --- | --- | --- | --- |
| Wind, 2376 points | 3.097e-8 | 3.830e-8 | 4.990e-8 |
| Wind, 4751 points | 2.055e-9 | 2.775e-9 | 3.456e-9 |
| Wind, 9501 points | 1.326e-10 | 1.865e-10 | 2.292e-10 |
| Static, 2376 points | 4.087e-8 | 4.670e-8 | 6.671e-8 |
| Static, 4751 points | 3.755e-9 | 3.851e-9 | 4.708e-9 |
| Static, 9501 points | 2.812e-10 | 2.727e-10 | 3.153e-10 |

The drift on the production grid is below the level gate of 7.168e-8 for every
variable. The gated order between 4751 and 9501 points is 3.954, 3.895 and 3.915
for the wind and 3.739, 3.820 and 3.900 for the static atmosphere. The order
between 2376 and 4751 points has no gate and is 3.913, 3.787 and 3.852 for the
wind and 3.444, 3.600 and 3.825 for the static atmosphere. The uniform state
does not drift at all: it is an exact fixed point of the difference equations.

The test also reports, without a gate, unperturbed runs to much later times.
They are the basis of the statement on the static atmosphere under "Limits of
validity".

| Run | Final time | Drift `rho` | Drift `v` | Drift `p` |
| --- | --- | --- | --- | --- |
| Wind, 2376 points | 8 x 10,800 s | 1.482e-8 | 7.533e-8 | 4.906e-8 |
| Wind, 2376 points | 16 x 10,800 s | 1.482e-8 | 7.533e-8 | 4.906e-8 |
| Static, 2376 points | 8 x 10,800 s | 5.514e-8 | 5.451e-8 | 9.154e-8 |
| Static, 2376 points | 16 x 10,800 s | 9.058e-7 | 8.923e-7 | 1.513e-6 |
| Static, 476 points | 16 x 10,800 s | 5.422e-3 | 5.459e-3 | 9.030e-3 |
| Static, 476 points | 32 x 10,800 s | stopped at step 1474 of 2046 with a density that is not positive | | |

### (d) Refinement qualification: `production_ladder`

**Gate: for each production pulse and each component, the volume-weighted L1
difference between the response on `N` points and the response on "2N" points is
at most 1e-4 of the L1 norm of the latter.**

The norm is the trapezoidal sum with the weight `r^2` on the points of the
coarser grid, which are points of the finer grid.

| Pulse | Component | `N` against "2N" (4751, 9501 points) | "N/2" against `N` (2376, 4751 points) | Observed order |
| --- | --- | --- | --- | --- |
| Wind | `d_rho` | 1.000e-8 | 1.541e-7 | 3.945 |
| Wind | `d_v` | 3.787e-9 | 5.907e-8 | 3.963 |
| Wind | `d_p` | 2.153e-9 | 3.292e-8 | 3.935 |
| Static | `d_rho` | 6.346e-10 | 9.921e-9 | 3.967 |
| Static | `d_v` | 8.275e-10 | 1.275e-8 | 3.945 |
| Static | `d_p` | 7.972e-10 | 1.246e-8 | 3.967 |

The gate is met with a margin of four orders of magnitude or more. The largest
pointwise difference between the `N` and the "2N" response, relative to the
largest value of the component, is 7.2e-8 for the wind and 6.9e-9 for the static
atmosphere. The numbers of steps and the run times are in the table of the
production settings.

### (e) Diagnostics: `pulse_diagnostics`, repeated by `production_ladder`

*Margins from the characteristic speeds.* The test integrates
`dr/dt = v_q - c_q` from the inner edge of the pulse and `dr/dt = v_q + c_q`
from its outer edge to 10,800 s. It checks that this envelope lies inside the
domain and that the response found on the grid above 1e-6 of its amplitude lies
inside the envelope.

| Pulse | Trailing edge, characteristic | Leading edge, characteristic | Distance to inner end | Distance to outer end | Response above 1e-6 of its amplitude |
| --- | --- | --- | --- | --- | --- |
| Wind | 12.558 `R_sun` | 25.447 `R_sun` | 10.058 `R_sun` | 24.553 `R_sun` | 12.650 to 25.340 `R_sun` |
| Static | 11.804 `R_sun` | 28.196 `R_sun` | 9.304 `R_sun` | 21.804 `R_sun` | 11.900 to 28.090 `R_sun` |

The pulse has therefore reached neither end at 10,800 s. Outside the envelope
the largest value of the response is 3.0e-8 of its amplitude for the wind and
6.2e-9 for the static atmosphere. Within 2 `R_sun` of the inner end it is
3.0e-11 for the wind and exactly zero for the static atmosphere; within
2 `R_sun` of the outer end it is exactly zero for both.

*Amplitudes.* The largest values of `|d_rho|`, `|d_v|` and `|d_p|` are
3.256e-20 kg m^-3, 25.34 m s^-1 and 2.925e-10 Pa for the wind, and
3.981e-19 kg m^-3, 62.45 m s^-1 and 1.112e-8 Pa for the static atmosphere.

*Size of the nonlinear part (no gate).* `R(eps)` is the production response and
`R(eps/2)` the response to half the amplitude on the same grid.

| Pulse | Component | L1 of `R(eps) - 2 R(eps/2)` / L1 of `R(eps)` | Max of `R(eps) - 2 R(eps/2)` / max of `R(eps)` |
| --- | --- | --- | --- |
| Wind | `d_rho` | 1.265e-4 | 1.631e-4 |
| Wind | `d_v` | 7.912e-5 | 1.174e-4 |
| Wind | `d_p` | 8.288e-5 | 1.377e-4 |
| Static | `d_rho` | 3.450e-4 | 4.266e-4 |
| Static | `d_v` | 2.345e-4 | 3.662e-4 |
| Static | `d_p` | 2.079e-4 | 2.488e-4 |

For a response `eps L + eps^2 Q` the difference `R(eps) - 2 R(eps/2)` is
`eps^2 Q / 2`. The quadratic part of the production response is therefore twice
the number in the table.

*Conservation (gate 1e-6, an addition of this code).* The equations conserve
mass and the total energy `p / (gamma - 1) + rho v^2 / 2 - rho GM / r`. The
heating and, as long as the response has not reached an end, the fluxes through
the ends are the same in both runs. The response must therefore carry no net
mass and exactly the energy that the pulse added, the integral of
`dp0 / (gamma - 1)`. The scheme is not conservative, so this is an independent
check of the two production responses, with gravity, flow and heating at work.
The net mass is 2.4e-13 of the integral of `|d_rho|` for the wind and 1.2e-14
for the static atmosphere. The relative energy defect is 1.7e-11 for the wind
and 4.6e-15 for the static atmosphere.

### Evaluator: `evaluator`, repeated by `production_ladder`

**Gate: the interpolation error is below 1e-6 of the response amplitude at the
production resolution.**

The interpolant and the shell means reproduce polynomials up to degree five to
6.7e-17, and the measured order on a smooth function is 5.90 and 5.95 (gate 5.5
to 6.5). The exact sound pulse sampled at the production spacing is evaluated
between the points and compared with the exact solution: the largest error is
1.8e-11 of the amplitude for point values and 8.8e-12 for shell means. In
`production_ladder` every second point of each fine production response is
interpolated from the base grid points and compared with the fine value: the
largest error is 1.8e-11 for the wind and 1.1e-11 for the static atmosphere.

### (f) File round trip: `response_file`

A response written and read back is equal bit for bit, and writing it again
reproduces the file byte for byte, for all three equilibria. The reader refuses
every one of 216 truncated copies of a file, including the copy that lacks only
the final line feed. It also refuses each malformed file of the list given under
"The file" above, including files whose data were altered and whose checksum was
recomputed to match. The writer refuses an inconsistent profile and reports a
path that cannot be opened.

### Program: `program`

Fifteen kinds of usage error exit with status 2 and write no file. `--help`
exits with status 0. A wind and a static file written by the program are equal
bit for bit to the response computed through the library. An output path that
cannot be opened gives status 1.

### (g) Production files: `production_ladder`

The test writes five files into the directory `radial_runs` of the build tree
(CMake cache variable `AMHD_REFERENCE_RADIAL_RUNS_DIR`):

| File | Content | Size |
| --- | --- | --- |
| `pulse_wind_base.txt` | Wind response on 4751 points | 0.77 MB |
| `pulse_wind_fine.txt` | Wind response on 9501 points | 1.5 MB |
| `pulse_static_base.txt` | Static response on 4751 points | 0.77 MB |
| `pulse_static_fine.txt` | Static response on 9501 points | 1.5 MB |
| `qualification.txt` | Measured numbers of (a), (d) and (e) as `key=value` lines, and one verdict line per equilibrium | 5 kB |

Each file is read back and compared bit for bit. The verdict of an equilibrium
is `QUALIFIED` if gate (a) and gate (d) are met and its two files were read back
correctly, and `NOT QUALIFIED` otherwise. A stale `qualification.txt` is removed
at the start of the test, so the file exists only for the run that wrote it. The
measured verdicts are `wind: QUALIFIED` and `static: QUALIFIED`.

## Build and run

The directory builds on its own or as a subdirectory of the reference package.
It needs CMake 3.16 or newer and a C++17 compiler. Warnings are errors, and
`-ffast-math` is refused.

    cmake -S src/models/axisymmetric_mhd/reference/radial -B <build> -DCMAKE_BUILD_TYPE=Release
    cmake --build <build>
    cd <build>
    ctest -L '^reference$' --output-on-failure
    ctest -L '^reference-ladder$' --output-on-failure

The option `-DAMHD_SANITIZE=ON` instruments every target with the address and
undefined-behaviour sanitizers. All ten tests pass in that build without a
report from either sanitizer, and its four production files are identical byte
for byte to those of the Release build. `-DBUILD_TESTING=OFF` builds the
library, the header check and the program only. A parent project that has
defined the target
`amhd_reference` can use `add_subdirectory`; the library then links that target
instead of compiling `../src/error.cpp`, and the variable
`AMHD_REFERENCE_OPT_FLAG` of the parent sets the optimisation level.

A single response is computed by the program, for example:

    <build>/amhd-radial-pulse --equilibrium wind --points 4751 --output wind.txt

## Limits of validity

* **Symmetry and physics.** The code solves spherically symmetric gas dynamics
  only. There is no magnetic field, no rotation, no conduction and no dependence
  on angle. It has no shock capturing and is meant for smooth, small
  perturbations.
* **Amplitude.** The files hold the response of the nonlinear equations to
  `eps = 1e-3`. The response is linear in `eps` only to the accuracy given in
  test (e): the quadratic part is up to 2.5e-4 (wind) and 6.9e-4 (static) of the
  response in the L1 norm. A solver must be run with the same `eps` to be
  compared at a finer level than that.
* **Time.** The response is valid as long as the pulse has not reached an end of
  the domain. At 10,800 s the margins are 10.1 and 24.6 `R_sun` for the wind and
  9.3 and 21.8 `R_sun` for the static atmosphere. Other final times can be
  requested from the program, but only 10,800 s is qualified here.
* **Static atmosphere at late times.** Holding all three variables at both ends
  of the static atmosphere prescribes more than the one entering characteristic,
  and the unperturbed static run becomes unstable long after the production
  time. The test `equilibrium_drift` reports this at every run (table in test
  (c)): on 2376 points the drift of the pressure is 6.7e-8 at the production
  time and 9.2e-8 at eight times that time, still at truncation level, but
  1.5e-6 at sixteen times; on 476 points it is 9.0e-3 at sixteen times, and the
  run to thirty-two times stops with a density that is not positive. The wind
  shows no such growth: its drift on 2376 points is the same to four digits at
  eight and at sixteen times the production time, so its unperturbed run has
  settled to a steady state of the difference equations. The production
  response of the static atmosphere is not affected: at 10,800 s the unperturbed
  run is at truncation level with the expected order, the response is exactly
  zero within 2 `R_sun` of both ends, and it conserves mass and energy to
  1.2e-14 and 4.6e-15. No filter was added, because the method allows one only
  against an instability and none occurs within the qualified time. The static
  case must not be used at final times beyond about eight times the production
  time without a new qualification, which would have to include a filter or
  another boundary treatment.
* **Smoothness of the pulse.** The fourth derivative of the pulse jumps at its
  edges. The maximum error therefore converges with an order of about 3.1 and
  the L1 error with order 4. At the production spacing the maximum error of the
  closed-form case is 7.4e-8 of the amplitude.
* **Scope of the closed-form qualification.** The closed form exists for the
  uniform gas only. For the wind and the static atmosphere the terms of gravity,
  flow and heating are covered by the residuals of the equilibria, by the
  comparison with the conservation form, by the order of the drift, by the
  conservation of mass and energy of the two responses and by the refinement
  qualification, but not by an exact solution of the pulse problem itself.
* **Refinement.** "2N" means `2 N - 1` points, twice the number of intervals.
* **Arithmetic.** The qualification requires a `long double` with a 64-bit
  significand and IEEE semantics. The code refuses to compile without the first
  and the build refuses `-ffast-math`. The measured numbers are for g++ 9.4.0 on
  x86-64; other compilers may differ in the last digits.
* **Evaluator.** The evaluator interpolates inside the domain only and refuses
  to extrapolate. Its error is below 2e-11 of the amplitude at the production
  resolution, far below the discretisation error of the response.
