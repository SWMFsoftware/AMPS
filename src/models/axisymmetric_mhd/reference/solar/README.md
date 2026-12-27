# Independent solar reference package (R2 and R4)

Closed-form integrals of a model solar wind, of a static atmosphere, of a
heating law, of the gravitational potential and of a boundary driver, each
verified against an independent adaptive quadrature.  The package exists to
judge a 2-D axisymmetric MHD solver; it was written without reading that
solver and shares one file with the rest of the reference tree, the error
type (`../include/amps_mhd_reference/error.hpp`, `../src/error.cpp`).  It
does not link the geometry oracle and has its own quadrature.

Namespace `AMPS::MHD::Reference::Solar`, library `amhd_reference_solar`.

| Part | Header | Content |
|------|--------|---------|
| R4 | `include/amps_mhd_reference_solar/wind_profiles.hpp` | constants, wind, static atmosphere, heating, potential, pulse; ring-cell and face integrals |
| R2 | `include/amps_mhd_reference_solar/cap_driver.hpp` | boundary driver: window, time profile, inflow state, moments, flux densities, integrals through r = r0 |

```
CMakeLists.txt
include/amps_mhd_reference_solar/   wind_profiles.hpp  cap_driver.hpp
src/        solar_core.{hpp,cpp}  argument checks, cos difference, sinc, 16-point Gauss rule
            wind_profiles.cpp     Part R4
            cap_driver.cpp        Part R2
tests/      solar_test_support.hpp   PASS/FAIL printing, gates
            adaptive_quadrature.hpp  the test quadrature (Gauss-Kronrod, 1-D and nested 2-D)
            reference_model.hpp      the brief's numbers and formulas written a second time,
                                     the meshes, Ei / Si / Ci for the second evaluations
            test_*.cpp               seven test programs
```

## 1. Conventions

**Geometry.** Spherical coordinates (r, theta, phi), axisymmetric.  A ring
cell is r in [a, b], theta in [t1, t2], all of phi; the factor 2 pi is
included in every integral.  Volume element `r^2 sin(theta) dr dtheta dphi`.
A radial face is the piece of the sphere r = const over the band, area
`r^2 dOmega`; a conical face is theta = const, r in [a, b], area element
`2 pi r sin(theta) dr`.  The solid angle of a band is

```
dOmega = 2 pi (cos t1 - cos t2) = 4 pi sin((t1 + t2)/2) sin((t2 - t1)/2)
```

and the second form is the one evaluated: it does not cancel for a thin band
or next to a pole.

**Numbers.** Parameters are binary64 members of a struct (as a solver holds
them).  Every result is the function of those stored values, evaluated in
x87 extended precision (64-bit significand, epsilon 1.08e-19; a narrower
`long double` is refused at compile time) and returned as `long double`.
Coordinates are `long double` arguments; binary64 mesh values convert
exactly.  Differences of cell bounds are formed first (`b - a`,
`log1p((b - a)/a)`, `(b - a)/(a b)`, the sine of the half band width); no
result is a difference of two antiderivatives.

**Failure behaviour.** Invalid arguments throw
`ReferenceError(ErrorKind::kInvalidInput)`: a non-finite or non-positive
radius, a > b, theta outside [0, pi], t1 > t2, t_a > t_b, a moment order
outside 1..4, g outside [0, 1], inadmissible parameters.  Nothing is clipped
or repaired.  Cells and faces of zero measure return exactly 0.  An
integrand that overflows gives `kNonPhysicalState`, an integral that would
need more than 10^6 Gauss panels `kConvergenceFailure`.

## 2. Part R4: the two equilibria, the potential and the pulse

### 2.1 Parameters and derived constants

Defaults of `SolarParameters` (SI): R_sun = 6.957e8 m, GM = 1.3271244e20
m^3 s^-2, gamma = 5/3, mu0 = 1.25663706212e-6 H m^-1, r0 = 2.5 R_sun,
rho0 = 1e-14 kg m^-3, u0 = 6.0e5 m s^-1, vA0 = 2.0e5 m s^-1.  With
x = r/r0, `Derive()` returns

| Constant | Definition | Value for the defaults (measured, `constants_profiles`) |
|---|---|---|
| p0 | rho0 GM / (3 r0) | 2.54348023573379329862e-4 Pa (quoted 2.54e-4 Pa) |
| cT2 | p0 / rho0 = GM / (3 r0) | 25434802357.3379330169 m^2 s^-2 |
| sound speed | sqrt(gamma p0 / rho0) | 205891.566758402929608 m s^-1 (quoted 206 km/s) |
| B0 | sqrt(mu0 rho0) vA0 | 2.24199648716941565295e-5 T (quoted 22.4 microtesla) |
| Q0 | (2 gamma - 3)/(gamma - 1) u0 p0 / r0 | 4.38720178651797179082e-8 W m^-3 |
| Phi(r0) | -GM / r0 | -76304407072.013799049 J kg^-1 |

r0 = 1739250000 m.  gamma is the binary64 nearest to 5/3, so Q0 differs
from u0 p0 / (2 r0) by 3.3e-16 relative (measured).

### 2.2 Wind

```
v_r = u0,   rho = rho0 x^-2,   p = p0 x^-3,   B_r = B0 x^-2,   Q = Q0 x^-4
```

Derivation (steady, spherically symmetric, purely radial flow and field):

* mass: `d(r^2 rho v_r)/dr = 0` with v_r = u0 gives rho r^2 = rho0 r0^2;
* div B = 0: `d(r^2 B_r)/dr = 0` gives B_r r^2 = B0 r0^2.  A radial field
  that depends on r only has zero curl, so it exerts no force, and v x B = 0;
* radial momentum: `rho v_r dv_r/dr = -dp/dr - rho GM/r^2`; the left side is
  zero, so `dp/dr = -rho0 r0^2 GM r^-4` and, with p -> 0 at infinity,
  `p = rho0 r0^2 GM / (3 r^3) = p0 x^-3` with `p0 = rho0 GM / (3 r0)`;
* energy: `v_r dp/dr + gamma p r^-2 d(r^2 v_r)/dr = (gamma - 1) Q` becomes
  `u0 (-3 p / r) + 2 gamma u0 p / r = (gamma - 1) Q`, so
  `Q = (2 gamma - 3)/(gamma - 1) u0 p / r = Q0 x^-4`.  The heating is what
  keeps a uniform-speed wind steady; for gamma = 5/3, Q0 = u0 p0 / (2 r0).

### 2.3 Static atmosphere

```
v = 0,   rho = rho0 exp[3 (r0/r - 1)],   p = cT2 rho,   B_r = 0  or  B0 x^-2
```

Hydrostatic balance `dp/dr = -rho GM/r^2` with p = cT2 rho gives
`d ln(rho)/dr = -GM/(cT2 r^2)`, hence `rho = rho0 exp[(GM/cT2)(1/r - 1/r0)]`,
and GM/cT2 = 3 r0.  The optional field is the force-free radial field of the
wind (`StaticField::kRadial`).  The exponent is evaluated as
`3 (r0 - r)/r`.

### 2.4 Potential and pulse

`Phi = -GM / r`.  The pulse is a pressure perturbation of the equilibrium q
it is added to,

```
dp = eps p_q(r) cos^4[pi (r - r_c)/(2 w)]   for |r - r_c| < w,   0 elsewhere,
```

eps = 1e-3, w = 5 R_sun, r_c = 10 R_sun on the wind (`WindPulse`) and
20 R_sun on the static atmosphere (`StaticPulse`).  With d the distance to
the nearer edge of the support, `cos[pi (r - r_c)/(2 w)] = sin[pi d/(2 w)]`;
`PulseShape` evaluates the sine form, which keeps its relative accuracy where
the pulse vanishes.

### 2.5 Ring-cell integrals of the wind (closed forms)

All radial integrands are powers of r; the angular integral is dOmega.

| Function | Integral | Closed form |
|---|---|---|
| `WindCellMass` | rho dV | `rho0 r0^2 (b - a) dOmega` |
| `WindCellRadialMomentum` | rho v_r dV | `u0 * mass` |
| `WindCellPressureIntegral` | p dV | `p0 r0^3 ln(b/a) dOmega`, ln as `log1p((b - a)/a)` |
| `WindCellHeatingPower` | Q dV | `Q0 r0^4 (b - a)/(a b) dOmega` |
| `WindCellKineticEnergy` | rho v_r^2/2 dV | `u0^2 mass / 2` |
| `WindCellGravityForce` | rho GM/r^2 dV | `rho0 r0^2 GM (b - a)/(a b) dOmega` |
| `RadialMagneticFlux` | B_r r^2 dOmega on a radial face | `B0 r0^2 dOmega` [Wb], any radius, wind and static with field |
| `WindMassFlux` | rho v_r r^2 dOmega on a radial face | `rho0 u0 r0^2 dOmega` [kg/s], any radius |

`WindCellGravityForce` is the integral of the magnitude of the force density
(which points towards -r), not a vector sum.

**Total heating power of a shell region** a <= r <= b over a band
(`WindShellHeatingPower`):

```
P = Q0 r0^4 (1/a - 1/b) dOmega = Q0 r0^4 (b - a)/(a b) dOmega ;
```

over the whole sphere from r0 to infinity it is 4 pi Q0 r0^3.  For the
domain 2.5..50 R_sun, theta in [0, pi/2], P = 1.37777125514656064704e21 W.

Cell budgets that follow from 2.2 and are checked: momentum,
`[p(a) a^2 - p(b) b^2] dOmega + 2 integral(p/r) dV = integral(rho GM/r^2) dV`,
and energy, the flux of `v_r (rho v_r^2/2 + gamma p/(gamma - 1))` out of
the cell equals `integral(Q) dV - u0 integral(rho GM/r^2) dV`.

### 2.6 Static cell integrals

```
mass = rho0 dOmega I(a, b),   integral of p dV = cT2 * mass,
I(a, b) = integral of r^2 exp[3 (r0/r - 1)] dr over [a, b].
```

**Closed form.** With c = 3 r0 and Ei the exponential integral,

```
F(r) = exp(c/r) (r^3/3 + c r^2/6 + c^2 r/6) - (c^3/6) Ei(c/r),
I(a, b) = exp(-3) [F(b) - F(a)].
```

Check by differentiation: the derivative of the first term is
`exp(c/r) [r^2 - c^3/(6 r)]`, and `d Ei(c/r)/dr = -exp(c/r)/r`, so
`F' = r^2 exp(c/r)`.

**Why the closed form is not the method.** F(b) - F(a) is a difference of two
numbers that agree to about `(b - a)/a` and each of them is itself a sum of
terms of opposite sign.  Measured (`static_cells`): evaluated in binary64 on
the mesh cells the closed form has a worst relative error of 5.19e-13
(N = 1024, cell 1), which does not meet the required 1e-13; in long double it
is good to 2.1e-16 on the mesh cells but falls to 1.0e-7 on a cell of
relative width 1e-12.

**Method chosen.** `StaticRadialIntegral` integrates the positive, analytic
integrand with a fixed 16-point Gauss-Legendre rule on consecutive panels
`[alpha, alpha q]`, `q - 1 = 1 / (4 max(1, r0/alpha))`.  A panel is at most
a quarter of its distance to the only singularity (r = 0), and shorter where
exp(3 r0/r) is steep, so the truncation error of the degree-31 rule is far
below rounding (shown by the refinement check below); the sum of positive
terms has no cancellation, so the relative error is a few epsilon for a cell
of any thinness.  The rule
is built at run time (Newton iteration on the Legendre recurrence) and
checked on the moments of degree 0..31; a failure throws
`kInternalConsistency`.  The optional argument `refinement` cuts every panel
into that many parts and exists so that a test can show the result does not
depend on it.

**Measured accuracy** (every cell of the four radial meshes, 492481 ring
cells): against the Ei closed form in long double, the second independent
evaluation, 2.07e-16 (mass) and 2.08e-16 (integral of p), gate 1e-13;
against adaptive Gauss-Kronrod quadrature 8.5e-19 and 8.6e-19; unchanged to
3.9e-19 under 2, 3 and 5 times finer panels.  The 2e-16 is the cancellation
of the Ei form, not of the Gauss rule.

### 2.7 Pulse integrals

```
PulseRadialIntegral        = integral of dp(r) r^2 dr over [a, b]          [Pa m^3]
PulseCellPressureIntegral  = PulseRadialIntegral * dOmega                  [J]
PulseCellInjectedEnergy    = PulseCellPressureIntegral / (gamma - 1)       [J]
PulseDomainInjectedEnergy  = the same over r_in <= r <= r_out and a band   [J]
```

**Closed form on the wind.** `cos^4 u = 3/8 + cos(2u)/2 + cos(4u)/8` and
`p r^2 = p0 r0^3 / r`, so for [a, b] inside the support

```
integral = eps p0 r0^3 J,
J = (3/8) ln(b/a) + (1/2) D(pi/w) + (1/8) D(2 pi/w),
D(k) = cos(k r_c) [Ci(k b) - Ci(k a)] + sin(k r_c) [Si(k b) - Si(k a)],
```

from `cos(k (r - r_c)) = cos(k r) cos(k r_c) + sin(k r) sin(k r_c)` and the
definitions of the sine and cosine integrals.  On the static atmosphere the
weight is `r^2 exp(c/r)` and there is no closed form in real elementary or
tabulated functions.

**Why the closed form is not the method.** Next to an edge of the support
the integrand vanishes like d^4 while the three terms of J stay of order
one: the sum cancels.  Measured (`pulse`): the Si/Ci form in long double has
a worst relative difference of 2.3e-1 on the mesh cells (cells at the edge
of the support), although its absolute error in the dimensionless J stays
below 4.8e-19.

**Method chosen (both equilibria).** The interval is clipped to the support,
cut at r_c, and each half is integrated in the distance d from its own edge,
where the shape is `sin^4[pi d/(2 w)]`, by the 16-point Gauss rule on panels
no wider than w/4 and no wider than a quarter of the radius (on the static
atmosphere: than the panels of 2.6).  The integrand is
positive and the nodes are formed relative to the edge, so a cell that
overlaps the support by a sliver keeps full relative accuracy.

**Measured accuracy.** Against adaptive quadrature of the literal cos^4
integrand on every mesh cell: 1.9e-16 (wind) and 2.4e-16 (static); the worst
cells are those cut by the edge of the support, where the literal cos^4 of
the reference has lost digits.  Against quadrature written in the distance
variable, for overlaps of 1e-2..1e-10 w: 3.8e-19.  Whole support on the wind
against the Si/Ci form: 1.9e-19.  Unchanged to 3.6e-19 under 2 and 5 times
finer panels.  Injected energy for the domain 2.5..50 R_sun, theta in
[0, pi/2]: 4.8295263996722839767e21 J (wind), 8.80119883412681427517e22 J
(static).

### 2.8 Moments of the potential

Phi does not depend on theta, so the angular factors cancel in every mean.

```
volume mean          = integral(-GM/r) r^2 dr / integral r^2 dr
                     = -GM (b^2 - a^2)/2 / ((b^3 - a^3)/3)
                     = -1.5 GM (a + b)/(a^2 + a b + b^2)

radial-face mean     = -GM / r                         (r is constant on the face)

conical-face mean    = integral(-GM/r) r dr / integral r dr      (weight r dr)
                     = -GM (b - a) / ((b^2 - a^2)/2)
                     = -2 GM / (a + b)
```

Both quotients are evaluated in the reduced form, which has no cancellation;
for a = b they give Phi(a).  Order: Phi(a) < conical mean < volume mean <
Phi(b).

## 3. Part R2: the boundary driver

### 3.1 Driver and inflow state

```
W(theta) = 1                                              theta <= theta_c
         = cos^2[pi (theta - theta_c)/(2 (theta_e - theta_c))]   between
         = 0                                              theta >= theta_e
S(y)     = sin^2(pi y) for 0 < y < 1, 0 otherwise,   y = t/T
g        = W(theta) S(t/T)

v_r = u0 + DU g,   rho = rho0 (1 + G g),   p = p0 (1 + G g),   B_r = B0,
tag C = 1 where g > 0, 0 elsewhere;  transverse components zero.
```

Defaults of `CapDriverParameters`: theta_c = 0.4363323129985824,
theta_e = 0.7853981633974483, T = 3600 s, DU = 1.4e6 m/s, G = 2.  The peak
ratios rho/rho0 and p/p0 at g = 1 are 1 + G = 3 whatever DU is.  W is
evaluated as `sin^2[pi (theta_e - theta)/(2 Delta)]`, Delta = theta_e -
theta_c, and S from the nearer end of the pulse, so both keep their relative
accuracy where they vanish.  g > 0 exactly for theta < theta_e and
0 < t < T.

### 3.2 Moments

```
M_n(t1, t2) = integral of W^n sin(theta) dtheta over [t1, t2]     n = 1..4
T_n(ta, tb) = integral of S(t/T)^n dt over [ta, tb]               n = 1..4
```

**Power identity.**

```
sin^(2n)(x) = sum_{k=0..n} c_k cos(2 k x),
c_0 = C(2n, n)/4^n,   c_k = 2 (-1)^k C(2n, n - k)/4^n,   sum |c_k| = 1.
```

**Window.** The part of the band with theta <= theta_c contributes
`cos t1 - cos min(t2, theta_c)`.  In the taper, with s = theta_e - theta and
lambda = pi/Delta, `W^n = sin^(2n)(lambda s/2) = sum_k c_k cos(k lambda s)`
and `sin(theta) = sin(theta_e - s)`.  Using
`cos(mu s) sin(theta_e - s) = [sin(theta_e + (mu - 1) s) + sin(theta_e - (mu + 1) s)]/2`
and `integral of sin(beta + alpha s) ds = 2 h sin(beta + alpha sbar) sinc(alpha h)`
over an interval with midpoint sbar and half width h:

```
taper part = h sum_k c_k [ sin(theta_e + (k lambda - 1) sbar) sinc((k lambda - 1) h)
                         + sin(theta_e - (k lambda + 1) sbar) sinc((k lambda + 1) h) ]
```

The sinc form has no removable singularity at k lambda = 1.  The band mean
of W^n is `M_n / (cos t1 - cos t2)` (`WindowBandMean`; the limit W^n for a
band of zero width).

**Time profile.** With ya, yb the ends of the interval clipped to [0, 1],

```
T_n = T (yb - ya) sum_k c_k cos(pi k (ya + yb)) sinc(pi k (yb - ya)) ;
whole pulse: T_n = T c_0 = T C(2n, n)/4^n = T/2, 3T/8, 5T/16, 35T/128.
```

**Why the closed forms are guarded.** For a band that overlaps the taper by
sigma at theta_e, `M_n ~ sin(theta_e) (lambda/2)^(2n) sigma^(2n+1)/(2n + 1)`,
while each term of the cosine sum is of order sigma: the sum cancels by a
factor of order sigma^(-2n), without bound.  The same happens to T_n next to
t = 0 and t = T.  Both closed forms return, with the value, the ratio
`cancellation = (bound of the summed terms)/|value|`; the bound is the
length of the interval because the |c_k| sum to one.  Three evaluations are
provided:

* `WindowBandMomentClosedForm`, `TimeProfileMomentClosedForm`: the cosine
  sum alone, with its cancellation;
* `WindowBandMomentGauss`, `TimeProfileMomentGauss`: the 16-point Gauss rule
  in the distance from the edge (s for the window, the phase from the nearer
  end for the pulse), on panels over which the fastest harmonic advances by
  at most 1.5 rad.  The integrands are trigonometric polynomials; the rule
  is exact for them to rounding, and the integrand is positive;
* `WindowBandMoment`, `TimeProfileMoment`: **the reference value**, the
  closed form where `cancellation <= 256` (at most 8 of 64 bits lost), the
  Gauss evaluation elsewhere.

Measured (`cap_window`): the closed form alone misses 1e-12 on 14 of the 580
mesh-band moments that meet the taper (worst 1.1e-12, 7.4e-9, 8.0e-6 for
n = 2, 3, 4, all on band 96 of the 193 mesh, which straddles theta_e and
overlaps the taper by 4.1e-3 rad) and on 42 of the 2540 time moments tried
(worst 1.4e-7, 1.4e-1, 1.1e4 for n = 2, 3, 4, on intervals of one second at
an end of the pulse).  Its error is explained by its cancellation: error /
(epsilon * cancellation) is at most 2.7 (window) and 44 (time).  The guarded
value and the Gauss value meet the gate everywhere (section 5).

### 3.3 Flux densities at r = r0

For the state of 3.1 through the sphere r = r0 (`FluxDensities`):

```
mass              rho v_r
radial momentum   rho v_r^2 + p + B^2/(2 mu0) - B_r^2/mu0 = rho v_r^2 + p - B_r^2/(2 mu0)
fluid energy      v_r (rho v_r^2/2 + gamma p/(gamma - 1))
potential energy  Phi(r0) rho v_r
tagged mass       C rho v_r
```

**The Poynting flux vanishes.** The ideal electric field is E = -v x B.  The
inflow velocity and the field are both radial, so v x B = 0 and E = 0, hence
S = E x B / mu0 = 0.  Equivalently, the radial energy flux of the field,
`[B^2 v_r - (v.B) B_r]/mu0`, is `[B_r^2 v_r - v_r B_r B_r]/mu0 = 0`: the
field energy advected in is cancelled by the work of the magnetic tension.
The magnetic energy flux through the boundary is therefore zero for every g,
and the energy integrals below contain no field term.  The library computes
E and S from the general cross products with the zero transverse components
of the state; they come out exactly 0.

### 3.4 The fluxes as polynomials in g

With `A(g) = (1 + G g)(u0 + DU g) = a0 + a1 g + a2 g^2`,
`a0 = u0, a1 = G u0 + DU, a2 = G DU`:

```
mass              rho0 A(g)
potential energy  Phi(r0) rho0 A(g)
radial momentum   rho0 A(g)(u0 + DU g) + p0 (1 + G g) - B0^2/(2 mu0)
fluid energy      A(g) (b0 + b1 g + b2 g^2),
                  b0 = rho0 u0^2/2 + gamma p0/(gamma - 1),  b1 = rho0 u0 DU,  b2 = rho0 DU^2/2
```

The last line follows from `v_r (rho v_r^2/2 + gamma p/(gamma - 1))
= (u0 + DU g)(1 + G g)[rho0 (u0 + DU g)^2/2 + gamma p0/(gamma - 1)]`.
`CapFluxPolynomials` returns the coefficients (degrees 2, 2, 3 and 4).  For
the defaults:

```
mass          [kg m^-2 s^-1]  6e-9, 2.6e-8, 2.8e-8
momentum      [Pa]            0.00365434802357337933, 0.0245086960471467586, 0.0532, 0.0392
fluid energy  [W m^-2]        1461.52203536006897, 11373.2621532269655, 34540.4361650136551, 49000, 27440
potential     [W m^-2]        -457.826442432082794, -1983.91458387235877, -2136.52339801638637
```

(coefficients that are exact decimals are shown as such; the stored values
are their long double roundings).

### 3.5 Integrals through the inner boundary

All over the band [t1, t2] of the sphere r = r0 (all of phi) and the time
interval [ta, tb].  Because g = W(theta) S(t/T) is a product,

```
integral of g^k r0^2 sin(theta) dtheta dphi dt = 2 pi r0^2 M_k(t1, t2) T_k(ta, tb),
```

so a flux `sum_k f_k g^k` integrates to `2 pi r0^2 sum_k f_k M_k T_k`; the
k = 0 term is the undriven wind.

```
(i)   excess mass    = 2 pi r0^2 rho0 [ (G u0 + DU) M_1 T_1 + G DU M_2 T_2 ]
(ii)  excess energy  = fluid + potential,
      fluid          = 2 pi r0^2 sum_{k=1..4} e_k M_k T_k,   e_k the fluid-energy coefficients
      potential      = Phi(r0) * excess mass
(iii) parcel mass    = 2 pi r0^2 rho0 [ u0 M_0 T_0 + (G u0 + DU) M_1 T_1 + G DU M_2 T_2 ],
      M_0 = cos t1 - cos min(t2, theta_e)   (band inside the window, `WindowSupportBandMeasure`)
      T_0 = length of [ta, tb] inside [0, T]   (`TimeProfileSupportDuration`)
(iv)  undriven mass  = rho0 u0 r0^2 dOmega (tb - ta)
      undriven energy = u0 [rho0 u0^2/2 + gamma p0/(gamma - 1) + Phi(r0) rho0] r0^2 dOmega (tb - ta)
```

(iii) is the integral of C rho v_r: the tag is 1 where g > 0, so the
constant term is integrated over the supports only.  Functions:
`CapExcessMass`, `CapExcessEnergy` (fluid, potential and total),
`CapParcelMass`, `UndrivenMass`, `UndrivenEnergy`.  Use ta = 0 for an
integral from the start of a run.

Default driver, band [0, pi/2], interval [0, T] (measured, `cap_fluxes`):

```
M_1..M_4  = 0.18320887483700625976, 0.158231658933200847753,
            0.146304033896932065943, 0.139063253234890863385
T_1..T_4  = 1800, 1350, 1125, 984.375 s
excess mass      276647028550178.508652 kg
excess energy    4.15095110359870502e26 J  (fluid 4.36204497841626346e26, potential -2.11093874817558444e25)
parcel mass      396892010196387.104492 kg
undriven mass    410542047143789.311432 kg
undriven energy  6.86765405716424777e25 J  (fluid 1.00002708057080057e26, potential -3.13261674854375796e25)
```

## 4. Verification method

**The quadrature** (`tests/adaptive_quadrature.hpp`) is written for this
package and shares nothing with the library.  It is an adaptive
Gauss-Kronrod scheme (10-point Gauss, 21-point Kronrod) in long double.  The
rules are computed at run time (Gauss nodes by Newton iteration, Kronrod
nodes as the roots of the Stieltjes polynomial) and are themselves tested:
against the tabulated QUADPACK K15 rule and by their exactness on monomials.
Known breakpoints are passed explicitly and become panel ends; a 2-D
integral is a nested pair of 1-D integrals with breakpoints in both
variables.  The tests gate the worst stated relative error of their
reference integrals at 1e-15; an integral that does not converge returns NaN
as its value and fails the check that uses it.

The stated error is the sum over panels of |Kronrod - Gauss| plus an "end
defect" (samples just inside both panel ends compared with the interpolant
of the node values) plus a rounding term.  Its limits were measured and are
printed by `quadrature`: with the breakpoints given, 400 of 400 truncated
power integrals have an actual error below the stated one; with a kink at a
position the routine is not told, 20 of 400 converged results exceed the
stated estimate, by at most a factor 39 (worst actual error 3.2e-12), and
with |Kronrod - Gauss| alone 25 of 400 do, by up to a factor 2.8e9 (worst
actual error 5.5e-9).  The estimate is therefore trusted only with
breakpoints, and every integral of this package that has a kink (theta_c,
theta_e, t = 0, t = T, the edges and the centre of the pulse) passes them.

**What is compared.** `tests/reference_model.hpp` holds the numbers and the
formulas of the specification written a second time, literally (cos^2, cos^4
and sin^2 as specified), together with the meshes.  Each library value is
compared with the quadrature of the literal integrand; the metric is
`|library - reference| / |reference|`.  Gate 1e-12 relative for every closed
form, 1e-13 for the static cell integrals.

**Meshes.** Radial faces `r_i = r_in (r_out/r_in)^(i/N)`, r_in = 2.5 R_sun,
r_out = 50 R_sun, N = 256, 512, 769, 1024; colatitude faces uniform on
[0, pi/2] with 64, 128, 193, 256 cells; binary64 face values.  The four
pairs give 492481 ring cells and 493122 radial faces.  1-D factors are
integrated once per radial cell and once per band and multiplied; nested 2-D
quadrature is run on sample cells and on all the 2-D boundary integrals.
Added to the meshes: bands that straddle theta_c, theta_e and both, a band
touching the pole, the whole sphere, thin and wide cells, random cells, time
intervals that straddle 0 and T, slivers at every edge.

**Second evaluations** (tests only): the Ei closed form for the static
integral and the Si/Ci closed form for the pulse on the wind.  Ei by its
series, Si and Ci by series for x <= 4 and by a continued fraction above;
each checked against literature constants, `std::expint`, each other and
quadrature.

**Where the reference limits the comparison.** A literal `cos^2` next to its
zero has an absolute error of one epsilon, so a relative error of
epsilon/value.  Three measured differences are of that origin: pulse cells
cut by the support edge (2.4e-16), a thin band across theta_e (1.8e-15) and
an interval ending just after T (5.1e-16).  In each case the same quantity
is also compared with a quadrature written in the distance from the zero,
which gives 3.8e-19, 6.1e-19 and 8.8e-19.

**The excess fluxes in the 2-D references.** The literal difference
F(g) - F(0) loses a relative epsilon/g, and a nested quadrature evaluates it
where g is arbitrarily small; with the literal difference the inner
integrals do not reach their tolerance (measured: the first version of
`cap_fluxes` reported non-convergence).  The reference therefore forms the
excess from the increments of the state (drho = rho0 G g, dv = DU g,
dp = p0 G g) by the product rule; this is not the library's route, and it is
checked against the literal difference for g >= 0.05 (6.5e-19).  In
addition the driven totals, undriven + excess, are compared with the 2-D
quadrature of the fully literal fluxes, where no subtraction occurs.

**Sensitivity.** Sixteen single faults were injected into scratch copies of
the library (a relative change of 1e-12 to 1e-11 in one coefficient,
exponent or phase; a wrong support of the tag; coarser Gauss panels) and the
tests rerun.  Fourteen were reported as FAIL.  The two that were not are the
coarser-panel faults of the pulse and of the window and time moments: the
16-point rule is still exact to rounding for those integrands on the coarser
panels, and the outputs moved by at most 5e-19.

## 5. Tests

CTest names `amhd_reference.solar.<name>`, label `reference`.  Each program
prints one `PASS`/`FAIL` line per check with the measured value and the
gate, `NOTE` lines for measured facts that are not gated, a `SUMMARY` line
per metric and exits 0 or 1.  Measured with g++ 9.4.0 on x86_64, Release;
times on one loaded core.

| Test | Checks | Time | What is gated | Gate | Measured worst |
|---|---|---|---|---|---|
| `quadrature` | 40 | 0.04 s | K15 nodes and weights, G7 weights against QUADPACK | 1e-17 | 4.9e-19 |
| | | | G7/K15, G10/K21, G15/K31 exact on monomials to degree 3n+1 | 1e-17 | 3.3e-18 |
| | | | 12 known integrals, actual error below the stated one | stated | actual 1.1e-17 |
| | | | 400 truncated powers with the breakpoint given | actual <= stated | 400 of 400, actual 3.1e-18 |
| | | | failures are reported (unresolved, non-finite, inverted, failed inner) | reported | all reported |
| | | | nested 2-D integrals | stated | 3.3e-19 |
| | | | Ei, Si, Ci against constants, `std::expint`, each other, quadrature | 1e-15..1e-17 | 2.7e-18 |
| `constants_profiles` | 73 | 0.03 s | p0, sound speed, B0 to the quoted digits | exact digits | section 2.1 |
| | | | derived constants against the literal formulas | 1e-12 | 6.9e-20 |
| | | | wind, static, potential, pulse at 4000/2001 radii | 1e-12 | 7.3e-17 (pulse), 1.7e-18 (others) |
| | | | equilibrium equations (momentum, energy, hydrostatic) | 1e-12 | 7.5e-18 |
| | | | potential means, 2561 mesh cells, wide and thin shells | 1e-12 | 4.2e-19 |
| | | | solid angle, volume, face areas | 1e-12 | 2.2e-17 |
| | | | 26 refusals of invalid arguments | thrown | all thrown |
| `wind_cells` | 20 | 1.0 s | mass, momentum, integral of p, integral of Q, kinetic energy, gravity, every cell | 1e-12 | 6.9e-19, 6.9e-19, 7.7e-19, 7.4e-19, 6.3e-19, 7.0e-19 |
| | | | magnetic flux, mass flux, every face and band | 1e-12 | 6.1e-19, 6.5e-19 |
| | | | nested 2-D quadrature, 40 sample cells | 1e-12 | 4.7e-19 |
| | | | shell heating power, 4 pi Q0 r0^3 limit | 1e-12 | 4.9e-19, 0 |
| | | | sum over cells = domain; energy and momentum budgets | 1e-12 | 9.3e-20; 1.1e-16, 4.6e-17 |
| `static_cells` | 20 | 1.6 s | mass, integral of p against the Ei form, every cell | 1e-13 | 2.07e-16, 2.08e-16 |
| | | | the same against adaptive quadrature | 1e-13 | 8.5e-19, 8.6e-19 |
| | | | thin cells (1e-4..1e-12), wide cells and cells below r0 | 1e-13 | 4.6e-19, 8.4e-19 (Ei form 8.9e-16) |
| | | | unchanged under finer panels | 1e-17 | 3.9e-19 |
| | | | sum over cells = domain; nested 2-D | 1e-13 | 9.5e-20; 4.9e-19 |
| | | | binary64 Ei form does not meet 1e-13 (recorded) | > 1e-13 | 5.19e-13 |
| `pulse` | 23 | 2.1 s | radial integral, every mesh cell, wind and static | 1e-12 | 1.9e-16, 2.4e-16 |
| | | | integral of dp and injected energy, every ring cell | 1e-12 | 1.9e-16 (wind), 2.4e-16 (static) |
| | | | injected energy of the domain; sum over cells = domain | 1e-12 | 2.8e-19; 9.3e-20 |
| | | | wind, whole support against the Si/Ci form | 1e-12 | 1.9e-19 |
| | | | Si/Ci form per cell where cos^4 averages above 1e-3 | 1e-12 | 3.8e-14 |
| | | | slivers 1e-2..1e-10 w; 300 random pulses | 1e-12 | 3.8e-19; 1.1e-16 |
| | | | unchanged under finer panels | 1e-17 | 3.6e-19 |
| `cap_window` | 64 | 0.17 s | W, S, g point values; next to their zeros | 1e-12 | 4.0e-16; 4.2e-19 |
| | | | M_1..M_4, every mesh band (reference value) | 1e-12 | 3.2e-18, 7.8e-18, 5.8e-18, 8.6e-18 |
| | | | M_1..M_4, Gauss rule alone | 1e-12 | 3.2e-18, 4.0e-18, 5.8e-18, 8.6e-18 |
| | | | closed form alone: error / (epsilon * cancellation) | 64 | 2.7 (window), 44 (time) |
| | | | bands at the pole and across theta_c, theta_e; means | 1e-12 | 1.8e-15 |
| | | | 400 random bands; slivers at theta_e; other windows | 1e-12 | 2.9e-17; 6.1e-19; 4.7e-18 |
| | | | T_1..T_4 on 2540 intervals incl. straddling 0 and T | 1e-12 | 1.7e-16, 4.2e-16, 4.2e-16, 5.1e-16 |
| | | | slivers at the ends of the pulse; whole pulse | 1e-12 | 8.8e-19; 0 |
| | | | 14 refusals | thrown | all thrown |
| `cap_fluxes` | 52 | 3.2 s | inflow state, flux densities, flux polynomials | 1e-12 | 4.1e-19, 1.6e-19, 3.8e-19 |
| | | | flux densities of 500 random radial states (any B_r, either sign of v_r) | 1e-12 | 1.1e-19 |
| | | | E and Poynting flux exactly 0; tag; peak ratios 1 + G | exact | exact |
| | | | excess mass, fluid, gravitational, total energy, 2-D, 1282 mesh cases | 1e-12 | 3.5e-18, 3.4e-18, 3.3e-18, 3.4e-18 |
| | | | the same, 92 special bands and intervals | 1e-12 | 1.7e-18, 2.5e-18, 1.7e-18, 2.6e-18 |
| | | | parcel mass, 2-D, literal tagged flux | 1e-12 | 5.5e-19 |
| | | | driven totals against the literal fluxes, 9 boxes | 1e-12 | 4.4e-19 |
| | | | undriven mass and energy; identities | 1e-12 | 4.6e-19; 2.4e-19 |
| | | | other parameters (G < 0, DU < 0, other gamma, windows) | 1e-12 | 9.1e-19 |
| | | | 10 refusals | thrown | all thrown |

292 checks in all, 0 failures.  The worst stated relative error of any
accepted quadrature is 1.06e-16 (gate 1e-15).

## 6. Build and run

Standalone (CMake >= 3.16, C++17, GCC or Clang on x86 with an 80-bit
`long double`):

```
cmake -S src/models/axisymmetric_mhd/reference/solar -B <build-dir> -DCMAKE_BUILD_TYPE=Release
cmake --build <build-dir>
cd <build-dir> && ctest -L '^reference$' --output-on-failure
```

Options: `-DAMHD_SANITIZE=ON` (address and undefined-behaviour sanitizers,
use with `-DCMAKE_BUILD_TYPE=Debug`), `-DBUILD_TESTING=OFF` (library and
header check only).  Compile flags: `-Wall -Wextra -Werror -pedantic
-fno-fast-math -ffp-contract=off`; `-ffast-math` and `-Ofast` are refused at
configure time.  The target `amhd_reference_solar_header_check` compiles
each public header alone.

From a parent project: `add_subdirectory(solar)`.  If the target
`amhd_reference` exists the package links it for the error type, otherwise
it compiles `../src/error.cpp` itself; `AMHD_REFERENCE_OPT_FLAG`,
`AMHD_SANITIZE` and `BUILD_TESTING` of the parent are honoured.  The parent
`reference/CMakeLists.txt` does not yet include this directory.

A single test program can be run directly, for example
`<build-dir>/amhd_reference_solar_test_static_cells`; it prints every check.

## 7. Limits

* Two families are not closed forms in the library: the static cell
  integrals (2.6) and the pulse integrals (2.7).  Their closed forms exist
  (Ei; Si and Ci on the wind only) and are used as second evaluations in the
  tests, but they cancel on thin cells and at the support edge, so a
  16-point Gauss rule is the reference value.
* The window and time moments are closed forms only where the cosine sum
  loses at most 8 bits; elsewhere the reference value is the Gauss
  evaluation (3.2).
* The stated error of the test quadrature is reliable only when the kinks
  are given as breakpoints (section 4).
* The accuracy statements hold for the x87 extended `long double`; other
  formats with fewer than 64 significand bits are refused at compile time,
  and wider ones have not been measured.
* Results were measured with one compiler (g++ 9.4.0, x86_64) at -O2, -O3
  and in a Debug build with sanitizers.
