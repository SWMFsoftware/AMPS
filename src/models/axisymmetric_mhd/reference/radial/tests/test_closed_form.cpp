// test_closed_form.cpp -- closed-form qualification (test (a)).
//
// A spherical sound pulse in a uniform gas at rest, without gravity and
// heating, with the cos^4 pulse shape and half-width of the production
// problems, on a grid with the production spacing.  The response computed by
// the library (run with the pulse minus run without it) is compared at every
// grid point with the exact linear solution of sound_pulse_closed_form.hpp
// when both sound pulses have travelled six half-widths.
//
// Gate (fixed by the brief): the largest error of each of d_rho, d_v, d_p,
// relative to the largest exact value of that component, is at most 1e-6.
//
// The exact solution is linear; the code solves the nonlinear equations.  The
// pulse amplitude is therefore lowered to 2e-9, and the run is repeated with
// 1e-9: twice the difference of the two responses per unit amplitude is the
// nonlinear part of the first run, which must itself be below the gate.
//
// Before that, the closed form is checked on its own:
//   * the velocity formula against a direct Gauss-Legendre time integral of
//     the exact pressure gradient;
//   * all three formulas against the linearised equations, by numerical
//     differentiation;
//   * the initial values.

#include <cmath>
#include <cstddef>
#include <string>

#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"
#include "sound_pulse_closed_form.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

namespace {

/// Gate of the velocity formula against the quadrature, relative to the
/// velocity scale A / (rho c): rounding of a few hundred extended-precision
/// operations.
constexpr long double kQuadratureGate = 1.0e-15L;
/// Gate of the residuals of the linearised equations evaluated with
/// five-point numerical derivatives of step 2e-3 w (truncation about 1e-9 of
/// the largest term).
constexpr long double kEquationGate = 1.0e-7L;
/// Points and panels of the Gauss-Legendre rule of the time integral.
constexpr int kQuadraturePoints = 24;
constexpr int kQuadraturePanels = 8;

/// Five-point centred derivative of f at x with the step delta.
template <class Function>
long double Derivative(const Function& f, long double x, long double delta) {
  return ((f(x - 2.0L * delta) - f(x + 2.0L * delta)) + 8.0L * (f(x + delta) - f(x - delta))) /
         (12.0L * delta);
}

void CheckClosedFormItself() {
  radial::Parameters q = radial::UniformParameters();
  q.pulse_relative_amplitude = rt::kClosedFormAmplitude;
  const rt::SoundPulse exact = rt::ExactPulseOf(q);
  const long double c = exact.SoundSpeed();
  const long double w = exact.half_width_m;
  const long double velocity_scale = exact.Amplitude() / (exact.density_kg_per_m3 * c);
  const rt::GaussLegendreRule rule = rt::MakeGaussLegendre(kQuadraturePoints);

  // Sum of the weights and exactness of the rule for x^46 (degree 2n - 2).
  long double weight_sum = 0.0L, moment = 0.0L;
  for (std::size_t i = 0; i < rule.node.size(); ++i) {
    weight_sum += rule.weight[i];
    moment += rule.weight[i] * std::pow(rule.node[i], 2 * kQuadraturePoints - 2);
  }
  rt::CheckLE("Gauss-Legendre rule of the test: weights sum to 2 and x^46 is integrated exactly",
              std::fabs(weight_sum - 2.0L) +
                  rt::RelErr(moment, 2.0L / (2 * kQuadraturePoints - 1)),
              1.0e-16L);

  // Velocity: closed form against the time integral of the pressure gradient.
  long double worst_quadrature = 0.0L;
  // Residuals of the three linearised equations.
  long double worst_continuity = 0.0L, worst_momentum = 0.0L, worst_pressure = 0.0L;
  const long double times[] = {0.3L * w / c, 1.0L * w / c, 2.5L * w / c,
                               static_cast<long double>(rt::kClosedFormTravelHalfWidths) * w / c};
  const int radii = 150;
  const long double delta_r = 2.0e-3L * w;
  for (const long double t : times) {
    const long double delta_t = delta_r / c;
    for (int i = 0; i <= radii; ++i) {
      const long double r =
          q.r_min_m + (static_cast<long double>(q.r_max_m) - q.r_min_m) * i / radii;
      const long double by_formula = exact.Velocity(r, t);
      const long double by_quadrature = exact.VelocityByQuadrature(r, t, rule, kQuadraturePanels);
      worst_quadrature =
          std::fmax(worst_quadrature, std::fabs(by_formula - by_quadrature) / velocity_scale);
      if (r - 2.0L * delta_r <= 0.0L) continue;

      // (1/r^2) d(r^2 dv)/dr, d(drho)/dt, d(dv)/dt, d(dp)/dt, d(dp)/dr.
      const long double divergence =
          Derivative([&](long double x) { return x * x * exact.Velocity(x, t); }, r, delta_r) /
          (r * r);
      const long double rho_t =
          Derivative([&](long double s) { return exact.Density(r, s); }, t, delta_t);
      const long double v_t =
          Derivative([&](long double s) { return exact.Velocity(r, s); }, t, delta_t);
      const long double p_t =
          Derivative([&](long double s) { return exact.Pressure(r, s); }, t, delta_t);
      const long double p_r =
          Derivative([&](long double x) { return exact.Pressure(x, t); }, r, delta_r);
      // Scales: the size of the terms for a wave of amplitude A.
      const long double k = 2.0L * rt::kTestPi / w;
      const long double pressure_rate_scale = exact.Amplitude() * c * k;
      worst_continuity =
          std::fmax(worst_continuity, std::fabs(rho_t + exact.density_kg_per_m3 * divergence) /
                                          (pressure_rate_scale / (c * c)));
      worst_momentum = std::fmax(worst_momentum,
                                 std::fabs(exact.density_kg_per_m3 * v_t + p_r) /
                                     (exact.Amplitude() * k));
      worst_pressure =
          std::fmax(worst_pressure, std::fabs(p_t + exact.gamma * exact.pressure_pa * divergence) /
                                        pressure_rate_scale);
      // The analytic pressure gradient used by the quadrature.
      worst_momentum = std::fmax(worst_momentum, std::fabs(exact.PressureGradient(r, t) - p_r) /
                                                     (exact.Amplitude() * k));
    }
  }
  rt::CheckLE("closed-form velocity equals -(1/rho) integral of the exact pressure gradient "
              "(Gauss-Legendre in time)",
              worst_quadrature, kQuadratureGate,
              "velocity formula against the time integral of the pressure gradient");
  rt::CheckLE("exact solution: d(drho)/dt + rho div(dv) = 0", worst_continuity, kEquationGate);
  rt::CheckLE("exact solution: rho d(dv)/dt + d(dp)/dr = 0, and the analytic gradient",
              worst_momentum, kEquationGate);
  rt::CheckLE("exact solution: d(dp)/dt + gamma p div(dv) = 0", worst_pressure, kEquationGate);

  // Initial values and agreement with the library's pulse.
  long double worst_initial = 0.0L;
  for (int i = 0; i <= radii; ++i) {
    const long double r = q.r_min_m + (static_cast<long double>(q.r_max_m) - q.r_min_m) * i / radii;
    worst_initial = std::fmax(
        worst_initial, std::fabs(exact.Pressure(r, 0.0L) - radial::PulsePressurePa(q, r)) /
                           exact.Amplitude());
    worst_initial = std::fmax(worst_initial, std::fabs(exact.Velocity(r, 0.0L)) / velocity_scale);
    worst_initial = std::fmax(worst_initial,
                              std::fabs(exact.Density(r, 0.0L)) * c * c / exact.Amplitude());
  }
  rt::CheckLE("exact solution at t = 0: the library's pulse in p, zero in rho and v",
              worst_initial, 1.0e-17L);

  // Steady flow between the pulses: r^2 dv = (integral of s dp0 ds) / (2 rho c).
  const long double t_late = static_cast<long double>(rt::kClosedFormTravelHalfWidths) * w / c;
  const long double total = exact.G(exact.centre_m + 2.0L * w);
  const long double r_mid = exact.centre_m;
  rt::CheckLE("between the pulses r^2 dv = integral(s dp0 ds) / (2 rho c) and dp = 0",
              rt::RelErr(r_mid * r_mid * exact.Velocity(r_mid, t_late),
                         total / (2.0L * exact.density_kg_per_m3 * c)) +
                  std::fabs(exact.Pressure(r_mid, t_late)) / exact.Amplitude(),
              1.0e-16L);
}

std::string Triple(const long double v[rt::kComponents]) {
  return "d_rho " + rt::Sci(v[0]) + ", d_v " + rt::Sci(v[1]) + ", d_p " + rt::Sci(v[2]);
}

}  // namespace

int main() {
  CheckClosedFormItself();

  const radial::Parameters uniform = radial::UniformParameters();
  const long double r_sun = uniform.solar_radius_m;
  const int points = rt::UniformPointsWithSpacingOf(radial::kProductionNumberOfPoints);
  rt::Check(points > 0, "the uniform domain has a whole number of production intervals",
            std::to_string(points) + " points");
  if (points == 0) return rt::Finish("amhd_reference.radial.closed_form");

  const double eps = rt::kClosedFormAmplitude;
  const rt::ClosedFormResult full =
      rt::MeasureClosedForm(points, eps, radial::kProductionCourantNumber);
  const rt::ClosedFormResult half =
      rt::MeasureClosedForm(points, 0.5 * eps, radial::kProductionCourantNumber);

  rt::Info("grid", std::to_string(points) + " points on [2.5, 80] R_sun, spacing " +
                       rt::Fix(full.spacing_m / r_sun, 4) + " R_sun, Courant number " +
                       rt::Fix(full.courant_number, 2));
  rt::Info("time of the comparison",
           rt::Fix(full.final_time_s, 3) + " s = " + rt::Fix(rt::kClosedFormTravelHalfWidths, 0) +
               " w / c; " + std::to_string(full.steps) + " steps; " + rt::Fix(full.seconds, 1) +
               " s and " + rt::Fix(half.seconds, 1) + " s wall time");
  rt::Check(full.inner_margin_m > 0.0L && full.outer_margin_m > 0.0L,
            "neither sound pulse has reached an end of the domain",
            "margins " + rt::Fix(full.inner_margin_m / r_sun, 3) + " R_sun (inner), " +
                rt::Fix(full.outer_margin_m / r_sun, 3) + " R_sun (outer)");

  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(std::string("closed-form gate, eps = 2e-9: max error of ") + rt::kComponentName[j] +
                    " / max exact",
                full.max_error[j], rt::kClosedFormGate,
                std::string("closed-form max error of ") + rt::kComponentName[j] +
                    " (production spacing, eps = 2e-9)");
  }
  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(std::string("closed-form gate, eps = 1e-9: max error of ") + rt::kComponentName[j] +
                    " / max exact",
                half.max_error[j], rt::kClosedFormGate,
                std::string("closed-form max error of ") + rt::kComponentName[j] +
                    " (production spacing, eps = 1e-9)");
  }
  long double nonlinear[rt::kComponents];
  rt::NonlinearPart(full, half, nonlinear);
  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(std::string("nonlinear part of ") + rt::kComponentName[j] +
                    " at eps = 2e-9 (twice the change on halving eps) is below the gate",
                nonlinear[j], rt::kClosedFormGate,
                "nonlinear part of the eps = 2e-9 response / amplitude");
  }
  rt::Info("volume-weighted L1 error / L1 exact, eps = 2e-9", Triple(full.l1_error));
  rt::Info("radius of the largest error, eps = 2e-9 [R_sun]",
           "d_rho " + rt::Fix(full.r_of_max_error_m[0] / r_sun, 3) + ", d_v " +
               rt::Fix(full.r_of_max_error_m[1] / r_sun, 3) + ", d_p " +
               rt::Fix(full.r_of_max_error_m[2] / r_sun, 3));

  return rt::Finish("amhd_reference.radial.closed_form");
}
