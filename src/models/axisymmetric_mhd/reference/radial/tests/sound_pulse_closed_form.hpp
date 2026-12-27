// sound_pulse_closed_form.hpp -- exact linear response of a uniform gas at
// rest to a spherically symmetric pressure pulse (tests only).
//
// It is written from the formulas alone and takes plain numbers; it does not
// call the library, so that it can serve as the oracle of the closed-form
// qualification.
//
// Problem.  Uniform density rho [kg m^-3] and pressure p [Pa], no gravity, no
// heating, gas at rest.  At t = 0 the pressure is raised by
//     dp0(s) = A cos^4[pi (s - r_c) / (2 w)]  for |s - r_c| < w,  0 elsewhere,
// A = eps p [Pa]; density and velocity are not changed.  To first order in
// eps, with c^2 = gamma p / rho:
//
//   d(drho)/dt = -rho (1/r^2) d(r^2 dv)/dr,
//   rho d(dv)/dt = -d(dp)/dr,
//   d(dp)/dt = -gamma p (1/r^2) d(r^2 dv)/dr = c^2 d(drho)/dt.
//
// Pressure.  r dp obeys the plane wave equation, so with F(s) = s dp0(s)
//     dp(r, t) = [ F(r - c t) + F(r + c t) ] / (2 r),
// valid for all r > 0 as long as c t < r_c - w (the ingoing pulse has not
// reached the centre; F vanishes for s < r_c - w).
//
// Density.  The third equation integrates to dp - dp0 = c^2 (drho - 0):
//     drho(r, t) = [ dp(r, t) - dp0(r) ] / c^2.
// The part -dp0 / c^2 is the entropy perturbation, which stays where the
// pulse was put because the gas is at rest.
//
// Velocity.  rho dv = -integral_0^t d(dp)/dr dtau with
//     d(dp)/dr = [F'(r - c tau) + F'(r + c tau)] / (2 r)
//                - [F(r - c tau) + F(r + c tau)] / (2 r^2).
// With G' = F:
//     integral_0^t F'(r - c tau) dtau = -[F(r - c t) - F(r)] / c,
//     integral_0^t F'(r + c tau) dtau = +[F(r + c t) - F(r)] / c,
//     integral_0^t F (r - c tau) dtau = -[G(r - c t) - G(r)] / c,
//     integral_0^t F (r + c tau) dtau = +[G(r + c t) - G(r)] / c,
// hence
//     rho dv(r, t) = [F(r - c t) - F(r + c t)] / (2 r c)
//                    + [G(r + c t) - G(r - c t)] / (2 r^2 c).
// Between the two pulses F vanishes and G(r + c t) - G(r - c t) is the whole
// integral of F: a steady outward flow r^2 dv = const remains there.  It
// carries the mass that the growing outgoing pulse gains and the ingoing
// pulse loses.
//
// G in closed form.  cos^4(a) = 3/8 + cos(2a)/2 + cos(4a)/8, so with
// u = s - r_c, k1 = pi / w, k2 = 2 pi / w
//     F(s) = A (u + r_c) [3/8 + cos(k1 u)/2 + cos(k2 u)/8],
//     H(u) = (3/8)(u^2/2 + r_c u)
//            + (1/2)[(u + r_c) sin(k1 u)/k1 + cos(k1 u)/k1^2]
//            + (1/8)[(u + r_c) sin(k2 u)/k2 + cos(k2 u)/k2^2],
//     G(s) = A [H(u) - H(-w)] inside the support, 0 below it, A [H(w) - H(-w)]
// above it; d/du[(u + r_c) sin(k u)/k + cos(k u)/k^2] = (u + r_c) cos(k u).
//
// VelocityByQuadrature integrates the pressure gradient over time
// numerically and is the independent check of the velocity formula.

#ifndef AMPS_MHD_REFERENCE_RADIAL_SOUND_PULSE_CLOSED_FORM_HPP
#define AMPS_MHD_REFERENCE_RADIAL_SOUND_PULSE_CLOSED_FORM_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace amhd_radial_test {

/// pi to the precision of long double (test-local).
inline constexpr long double kTestPi = 3.14159265358979323846264338327950288L;

/// Nodes (in [-1, 1]) and weights of the n-point Gauss-Legendre rule, by
/// Newton iteration on the Legendre polynomial P_n (three-term recurrence).
struct GaussLegendreRule {
  std::vector<long double> node;
  std::vector<long double> weight;
};

inline GaussLegendreRule MakeGaussLegendre(int n) {
  GaussLegendreRule rule;
  rule.node.resize(static_cast<std::size_t>(n));
  rule.weight.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    // Chebyshev-like first guess of the i-th root, then Newton.
    long double x = std::cos(kTestPi * (i + 0.75L) / (n + 0.5L));
    long double derivative = 1.0L;
    for (int iteration = 0; iteration < 100; ++iteration) {
      long double p_prev = 1.0L, p_curr = x;  // P_0, P_1
      for (int k = 2; k <= n; ++k) {
        const long double p_next = ((2 * k - 1) * x * p_curr - (k - 1) * p_prev) / k;
        p_prev = p_curr;
        p_curr = p_next;
      }
      derivative = n * (x * p_curr - p_prev) / (x * x - 1.0L);  // P_n'(x)
      const long double step = p_curr / derivative;
      x -= step;
      if (std::fabs(step) < 1.0e-19L) break;
    }
    rule.node[static_cast<std::size_t>(i)] = x;
    rule.weight[static_cast<std::size_t>(i)] = 2.0L / ((1.0L - x * x) * derivative * derivative);
  }
  return rule;
}

/// Integral of f over [a, b] with `panels` equal panels of the given rule.
template <class Function>
long double IntegratePanels(const Function& f, long double a, long double b, int panels,
                            const GaussLegendreRule& rule) {
  long double sum = 0.0L;
  const long double width = (b - a) / panels;
  for (int k = 0; k < panels; ++k) {
    const long double mid = a + (k + 0.5L) * width;
    for (std::size_t q = 0; q < rule.node.size(); ++q) {
      sum += rule.weight[q] * f(mid + 0.5L * width * rule.node[q]);
    }
  }
  return 0.5L * width * sum;
}

/// The exact linear response.
struct SoundPulse {
  long double density_kg_per_m3 = 0.0L;   ///< uniform rho [kg m^-3]
  long double pressure_pa = 0.0L;         ///< uniform p [Pa]
  long double gamma = 0.0L;               ///< adiabatic index
  long double relative_amplitude = 0.0L;  ///< eps
  long double centre_m = 0.0L;            ///< r_c [m]
  long double half_width_m = 0.0L;        ///< w [m]

  /// Sound speed c = sqrt(gamma p / rho) [m s^-1].
  long double SoundSpeed() const { return std::sqrt(gamma * pressure_pa / density_kg_per_m3); }
  /// Amplitude A = eps p [Pa].
  long double Amplitude() const { return relative_amplitude * pressure_pa; }

  /// Initial pulse dp0(s) [Pa].
  long double InitialPressure(long double s) const {
    const long double u = s - centre_m;
    if (!(std::fabs(u) < half_width_m)) return 0.0L;
    const long double c = std::cos(kTestPi * u / (2.0L * half_width_m));
    return Amplitude() * c * c * c * c;
  }

  /// d(dp0)/ds [Pa m^-1]: -4 cos^3 sin times pi / (2 w).
  long double InitialPressureDerivative(long double s) const {
    const long double u = s - centre_m;
    if (!(std::fabs(u) < half_width_m)) return 0.0L;
    const long double a = kTestPi * u / (2.0L * half_width_m);
    const long double c = std::cos(a);
    return -Amplitude() * 4.0L * c * c * c * std::sin(a) * kTestPi / (2.0L * half_width_m);
  }

  /// F(s) = s dp0(s) [Pa m].
  long double F(long double s) const { return s * InitialPressure(s); }
  /// F'(s) = dp0 + s dp0' [Pa].
  long double FPrime(long double s) const {
    return InitialPressure(s) + s * InitialPressureDerivative(s);
  }

  /// H(u), the antiderivative of (u + r_c) cos^4[pi u / (2 w)] [m^2].
  long double H(long double u) const {
    const long double k1 = kTestPi / half_width_m;
    const long double k2 = 2.0L * kTestPi / half_width_m;
    const long double s = u + centre_m;
    return 0.375L * (0.5L * u * u + centre_m * u) +
           0.5L * (s * std::sin(k1 * u) / k1 + std::cos(k1 * u) / (k1 * k1)) +
           0.125L * (s * std::sin(k2 * u) / k2 + std::cos(k2 * u) / (k2 * k2));
  }

  /// G(s) = integral of F from r_c - w to s [Pa m^2].
  long double G(long double s) const {
    const long double u = s - centre_m;
    if (u <= -half_width_m) return 0.0L;
    const long double upper = u >= half_width_m ? half_width_m : u;
    return Amplitude() * (H(upper) - H(-half_width_m));
  }

  /// Pressure response dp(r, t) [Pa].
  long double Pressure(long double r, long double t) const {
    const long double ct = SoundSpeed() * t;
    return (F(r - ct) + F(r + ct)) / (2.0L * r);
  }

  /// Density response drho(r, t) [kg m^-3].
  long double Density(long double r, long double t) const {
    const long double c = SoundSpeed();
    return (Pressure(r, t) - InitialPressure(r)) / (c * c);
  }

  /// Velocity response dv(r, t) [m s^-1], closed form.
  long double Velocity(long double r, long double t) const {
    const long double c = SoundSpeed();
    const long double ct = c * t;
    return ((F(r - ct) - F(r + ct)) / (2.0L * r * c) +
            (G(r + ct) - G(r - ct)) / (2.0L * r * r * c)) /
           density_kg_per_m3;
  }

  /// Exact radial pressure gradient d(dp)/dr at (r, tau) [Pa m^-1].
  long double PressureGradient(long double r, long double tau) const {
    const long double ct = SoundSpeed() * tau;
    return (FPrime(r - ct) + FPrime(r + ct)) / (2.0L * r) -
           (F(r - ct) + F(r + ct)) / (2.0L * r * r);
  }

  /// Velocity from rho dv = -integral_0^t d(dp)/dr dtau by Gauss-Legendre
  /// quadrature.  The interval is cut at the times at which an edge of the
  /// ingoing or outgoing pulse passes r, so that the integrand is analytic on
  /// every piece; each piece is integrated with `panels` panels of the rule.
  long double VelocityByQuadrature(long double r, long double t, const GaussLegendreRule& rule,
                                   int panels) const {
    const long double c = SoundSpeed();
    std::vector<long double> cuts = {0.0L, t};
    const long double edges[2] = {centre_m - half_width_m, centre_m + half_width_m};
    for (const long double edge : edges) {
      const long double t_outgoing = (r - edge) / c;  // r - c tau = edge
      const long double t_ingoing = (edge - r) / c;   // r + c tau = edge
      if (t_outgoing > 0.0L && t_outgoing < t) cuts.push_back(t_outgoing);
      if (t_ingoing > 0.0L && t_ingoing < t) cuts.push_back(t_ingoing);
    }
    std::sort(cuts.begin(), cuts.end());
    long double integral = 0.0L;
    for (std::size_t k = 0; k + 1 < cuts.size(); ++k) {
      if (!(cuts[k + 1] > cuts[k])) continue;
      integral += IntegratePanels([&](long double tau) { return PressureGradient(r, tau); },
                                  cuts[k], cuts[k + 1], panels, rule);
    }
    return -integral / density_kg_per_m3;
  }
};

}  // namespace amhd_radial_test

#endif  // AMPS_MHD_REFERENCE_RADIAL_SOUND_PULSE_CLOSED_FORM_HPP
