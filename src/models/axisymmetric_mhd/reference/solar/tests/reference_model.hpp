// reference_model.hpp -- the model of the brief written a second time for
// the tests: literal point formulas in long double, typed from the
// definitions and not from the library, the meshes of the cell-by-cell
// checks, and the special functions of the second evaluations (Ei, Si, Ci).
// Nothing here is used by the library.

#ifndef AMPS_MHD_REFERENCE_SOLAR_REFERENCE_MODEL_HPP
#define AMPS_MHD_REFERENCE_SOLAR_REFERENCE_MODEL_HPP

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "adaptive_quadrature.hpp"

namespace amhd_solar_test {

// ---------------------------------------------------------------------------
// The numbers of the brief (SI) and the literal formulas
// ---------------------------------------------------------------------------

struct Model {
  // Constants.  The products are exact in binary64 (integers below 2^53).
  long double r_sun = 6.957e8;            // [m]
  long double gm = 1.3271244e20;          // [m^3 s^-2]
  long double gamma = 5.0 / 3.0;          // the binary64 number a solver holds [-]
  long double mu0 = 1.25663706212e-6;     // [H m^-1]
  long double r0 = 2.5 * 6.957e8;         // [m]
  long double rho0 = 1.0e-14;             // [kg m^-3]
  long double u0 = 6.0e5;                 // [m s^-1]
  long double va0 = 2.0e5;                // [m s^-1]
  // Pulse.
  long double eps = 1.0e-3;               // [-]
  long double w = 5.0 * 6.957e8;          // [m]
  long double rc_wind = 10.0 * 6.957e8;   // [m]
  long double rc_static = 20.0 * 6.957e8; // [m]
  // Domain of the meshes.
  long double r_in = 2.5 * 6.957e8;       // [m]
  long double r_out = 50.0 * 6.957e8;     // [m]
  // Driver.
  long double du = 1.4e6;                 // [m s^-1]
  long double big_g = 2.0;                // [-]
  long double duration = 3600.0;          // [s]
  long double theta_c = 0.4363323129985824;  // [rad]
  long double theta_e = 0.7853981633974483;  // [rad]

  // Derived constants, from the formulas of the brief.
  long double P0() const { return rho0 * gm / (3.0L * r0); }
  long double SoundSpeed() const { return std::sqrt(gamma * P0() / rho0); }
  long double B0() const { return std::sqrt(mu0 * rho0) * va0; }
  long double Q0() const { return (2.0L * gamma - 3.0L) / (gamma - 1.0L) * u0 * P0() / r0; }
  long double CT2() const { return P0() / rho0; }
  long double Phi0() const { return -gm / r0; }

  // Wind.
  long double WindRho(long double r) const { return rho0 * std::pow(r / r0, -2.0L); }
  long double WindP(long double r) const { return P0() * std::pow(r / r0, -3.0L); }
  long double WindB(long double r) const { return B0() * std::pow(r / r0, -2.0L); }
  long double WindQ(long double r) const { return Q0() * std::pow(r / r0, -4.0L); }
  // Static atmosphere.
  long double StaticRho(long double r) const { return rho0 * std::exp(3.0L * (r0 / r - 1.0L)); }
  long double StaticP(long double r) const { return CT2() * StaticRho(r); }
  // Potential.
  long double Phi(long double r) const { return -gm / r; }
  // Pulse, with the cosine exactly as the brief writes it.
  long double PulseShape(long double rc, long double r) const {
    if (!(std::fabs(r - rc) < w)) return 0.0L;
    return std::pow(std::cos(kTestPi * (r - rc) / (2.0L * w)), 4.0L);
  }
  long double WindPulse(long double r) const { return eps * WindP(r) * PulseShape(rc_wind, r); }
  long double StaticPulse(long double r) const {
    return eps * StaticP(r) * PulseShape(rc_static, r);
  }
  // Driver, exactly as the brief writes it.
  long double Window(long double theta) const {
    if (theta <= theta_c) return 1.0L;
    if (theta >= theta_e) return 0.0L;
    const long double c = std::cos(kTestPi * (theta - theta_c) / (2.0L * (theta_e - theta_c)));
    return c * c;
  }
  long double TimeProfile(long double y) const {
    if (!(y > 0.0L && y < 1.0L)) return 0.0L;
    const long double s = std::sin(kTestPi * y);
    return s * s;
  }
  long double Modulation(long double theta, long double t) const {
    return Window(theta) * TimeProfile(t / duration);
  }
};

// ---------------------------------------------------------------------------
// Meshes of the cell-by-cell checks (built in binary64, as a solver would)
// ---------------------------------------------------------------------------

/// Radial faces logarithmically spaced from 2.5 R_sun to 50 R_sun, n cells.
inline std::vector<double> LogRadialFaces(int n) {
  const double r_in = 2.5 * 6.957e8, r_out = 50.0 * 6.957e8;
  std::vector<double> faces(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) {
    faces[static_cast<std::size_t>(i)] = r_in * std::pow(r_out / r_in, static_cast<double>(i) / n);
  }
  faces.front() = r_in;
  faces.back() = r_out;
  return faces;
}

/// Colatitude faces uniform on [0, pi/2], n cells.
inline std::vector<double> UniformThetaFaces(int n) {
  const double half_pi = 1.5707963267948966;  // binary64 pi/2
  std::vector<double> faces(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) faces[static_cast<std::size_t>(i)] = half_pi * i / n;
  faces.front() = 0.0;
  faces.back() = half_pi;
  return faces;
}

/// The mesh sizes of the brief; entry k of one list is paired with entry k
/// of the other for the ring cells.
constexpr int kRadialCells[4] = {256, 512, 769, 1024};
constexpr int kThetaCells[4] = {64, 128, 193, 256};

// ---------------------------------------------------------------------------
// Special functions of the second evaluations
// ---------------------------------------------------------------------------

/// Euler-Mascheroni constant.
constexpr long double kEulerGamma = 0.577215664901532860606512090082402431042L;

/// Exponential integral Ei(x), x > 0, from the series
/// Ei(x) = gamma + ln x + sum_{k>=1} x^k / (k k!), all of whose terms are
/// positive, so that nothing cancels (apart from gamma + ln x for x < 1).
inline long double ExpIntegralEi(long double x) {
  if (!(x > 0.0L)) throw std::runtime_error("ExpIntegralEi: x must be positive");
  const long double eps = std::numeric_limits<long double>::epsilon();
  long double sum = 0.0L, power_over_factorial = 1.0L;
  for (int k = 1; k <= 2000; ++k) {
    power_over_factorial *= x / k;
    const long double term = power_over_factorial / k;
    sum += term;
    if (term <= 0.25L * eps * sum) return kEulerGamma + std::log(x) + sum;
  }
  throw std::runtime_error("ExpIntegralEi: series did not converge");
}

/// Sine and cosine integrals Si(x), Ci(x), x > 0.
struct SineCosineIntegrals {
  long double si, ci;
};

/// Power series: Si(x) = sum_{k>=0} (-1)^k x^(2k+1) / ((2k+1)(2k+1)!),
/// Ci(x) = gamma + ln x + sum_{k>=1} (-1)^k x^(2k) / (2k (2k)!).  The terms
/// alternate and grow to about e^x / x before they decay, so the series is
/// only used for small x.
inline SineCosineIntegrals SineCosineSeries(long double x) {
  const long double eps = std::numeric_limits<long double>::epsilon();
  long double si = 0.0L, ci = 0.0L, term = 1.0L;  // term = x^j / j!
  for (int j = 1; j <= 4000; ++j) {
    term *= x / j;
    const long double contribution = term / j;
    if (j % 2 == 1) {
      si += ((j / 2) % 2 == 0 ? 1.0L : -1.0L) * contribution;
    } else {
      ci += ((j / 2) % 2 == 0 ? 1.0L : -1.0L) * contribution;
    }
    if (j > x && contribution <= 0.125L * eps) {
      return SineCosineIntegrals{si, kEulerGamma + std::log(x) + ci};
    }
  }
  throw std::runtime_error("SineCosineSeries: series did not converge");
}

/// Continued fraction of E1(i x) (modified Lentz algorithm):
/// E1(z) = e^-z / (z + 1 - 1/(z + 3 - 4/(z + 5 - 9/(z + 7 - ...)))),
/// E1(i x) = -Ci(x) + i (Si(x) - pi/2).  No cancellation; converges for
/// x > 0, quickly for x of a few units and more.
inline SineCosineIntegrals SineCosineContinuedFraction(long double x) {
  using Complex = std::complex<long double>;
  const long double eps = std::numeric_limits<long double>::epsilon();
  const long double tiny = 1.0e-4000L;
  Complex b(1.0L, x);
  Complex c = 1.0L / tiny;
  Complex d = 1.0L / b;
  Complex h = d;
  for (int i = 1; i <= 200000; ++i) {
    const long double a = -static_cast<long double>(i) * i;
    b += 2.0L;
    d = 1.0L / (a * d + b);
    c = b + a / c;
    const Complex delta = c * d;
    h *= delta;
    if (std::abs(delta - Complex(1.0L, 0.0L)) <= 0.5L * eps) {
      h *= Complex(std::cos(x), -std::sin(x));
      return SineCosineIntegrals{0.5L * kTestPi + h.imag(), -h.real()};
    }
  }
  throw std::runtime_error("SineCosineContinuedFraction: did not converge");
}

/// Where the two evaluations change over.
constexpr long double kSineCosineSwitch = 4.0L;

inline SineCosineIntegrals SineCosine(long double x) {
  if (!(x > 0.0L)) throw std::runtime_error("SineCosine: x must be positive");
  return x <= kSineCosineSwitch ? SineCosineSeries(x) : SineCosineContinuedFraction(x);
}

// ---------------------------------------------------------------------------
// Second evaluations in closed form
// ---------------------------------------------------------------------------

/// Antiderivative of r^2 exp(c/r):
///   F(r) = exp(c/r) (r^3/3 + c r^2/6 + c^2 r/6) - (c^3/6) Ei(c/r).
/// (dF/dr = exp(c/r) [r^2 - c^3/(6 r)] + (c^3/6) exp(c/r)/r.)
inline long double StaticAntiderivative(long double c, long double r) {
  return std::exp(c / r) * (r * r * r / 3.0L + c * r * r / 6.0L + c * c * r / 6.0L) -
         c * c * c / 6.0L * ExpIntegralEi(c / r);
}

/// Integral of r^2 exp[3 (r0/r - 1)] dr over [a, b] from the Ei closed
/// form, e^-3 [F(b) - F(a)] with c = 3 r0.  The difference cancels for a thin
/// cell; in long double it keeps about 15 digits on the meshes of the brief.
inline long double StaticRadialIntegralEi(long double r0, long double a, long double b) {
  const long double c = 3.0L * r0;
  return std::exp(-3.0L) * (StaticAntiderivative(c, b) - StaticAntiderivative(c, a));
}

/// Integral of cos^4[pi (r - rc)/(2 w)] / r dr over [a, b] inside the
/// support, from cos^4 = 3/8 + cos(2 phi)/2 + cos(4 phi)/8 and
/// integral of cos(k (r - rc))/r dr = cos(k rc) Ci(k r) + sin(k rc) Si(k r):
///   (3/8) ln(b/a) + (1/2) D(pi/w) + (1/8) D(2 pi/w),
///   D(k) = cos(k rc) [Ci(k b) - Ci(k a)] + sin(k rc) [Si(k b) - Si(k a)].
/// `terms` receives the sum of the absolute values of the three terms, for
/// the cancellation of the result.
inline long double WindPulseShapeIntegralSiCi(long double rc, long double w, long double a,
                                              long double b, long double* terms) {
  const auto d = [&](long double k) {
    const SineCosineIntegrals fa = SineCosine(k * a), fb = SineCosine(k * b);
    return std::cos(k * rc) * (fb.ci - fa.ci) + std::sin(k * rc) * (fb.si - fa.si);
  };
  const long double t0 = 0.375L * std::log(b / a);
  const long double t1 = 0.5L * d(kTestPi / w);
  const long double t2 = 0.125L * d(2.0L * kTestPi / w);
  *terms = std::fabs(t0) + std::fabs(t1) + std::fabs(t2);
  return t0 + t1 + t2;
}

}  // namespace amhd_solar_test

#endif  // AMPS_MHD_REFERENCE_SOLAR_REFERENCE_MODEL_HPP
