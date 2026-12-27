// test_model.cpp -- parameters, equilibria, pulse and the point kernel.
//
// Oracles:
//   * the constants of the brief (p0 = rho0 GM / (3 r0), about 2.54e-4 Pa;
//     Q0 = (2 gamma - 3)/(gamma - 1) u0 p0 / r0);
//   * the steady equations: the right-hand side kernel of the integrator,
//     evaluated with the exact radial derivatives of an equilibrium, must
//     vanish to rounding (test (c), first part).  The exact derivatives are
//     written here in closed form and are themselves checked against a
//     numerical derivative of the library's point functions;
//   * the conservation laws: for arbitrary smooth states with non-zero
//     gradients of all three variables, the primitive right-hand side of the
//     kernel must equal the one derived here from the conservation form of
//     mass, momentum and total energy in spherical symmetry (an independent
//     way of writing the same physics; it exercises every term, including
//     v dv/dr, which vanishes in both equilibria);
//   * elementary values of the pulse shape;
//   * refusals of invalid input.

#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

#include "amps_mhd_reference_radial/model.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;
using AMPS::MHD::Reference::ErrorKind;

namespace {

/// Gate of the steady residuals: a few rounding units of long double.  Each
/// residual is a sum of at most three terms, each built from a handful of
/// rounded operations.
constexpr long double kResidualGate = 32.0L * LDBL_EPSILON;
/// Gate of the comparison of the closed-form derivatives with numerical ones.
constexpr long double kDerivativeGate = 1.0e-11L;
/// Step of the five-point centred numerical derivative in units of r.  Its
/// truncation error relative to the derivative is delta^4 f'''''/(30 f'),
/// which is 28 (delta/r)^4 = 2.8e-15 for p = p0 (r/r0)^-3 and a few times
/// more for the exponential of the static state; its rounding error is about
/// 1e-19 / 1e-4 = 1e-15.  Both are far below the gate.
constexpr long double kDerivativeStep = 1.0e-4L;
/// Number of radii sampled between the ends of the domain.
constexpr int kSamples = 400;
/// Gate of the comparison of the kernel with the conservation form: the two
/// are algebraically identical, so only rounding remains.  The conversion
/// from the energy equation cancels the kinetic terms, which amplifies the
/// rounding of its roughly twenty operations by the square of the Mach
/// number of the test states (at most about 25).
constexpr long double kConservationFormGate = 2048.0L * LDBL_EPSILON;

/// Exact radial derivative of an equilibrium, from its closed form.
radial::PrimitiveState ExactDerivative(const radial::Parameters& q, long double r) {
  const radial::PrimitiveState state = radial::EquilibriumState(q, r);
  radial::PrimitiveState d;
  switch (q.equilibrium) {
    case radial::Equilibrium::kWind:
      // rho = rho0 (r/r0)^-2, v = u0, p = p0 (r/r0)^-3.
      d.density_kg_per_m3 = -2.0L * state.density_kg_per_m3 / r;
      d.velocity_m_per_s = 0.0L;
      d.pressure_pa = -3.0L * state.pressure_pa / r;
      break;
    case radial::Equilibrium::kStatic: {
      // rho = rho0 exp[3 (r0/r - 1)], p proportional to rho.
      const long double log_slope = -3.0L * static_cast<long double>(q.r0_m) / (r * r);
      d.density_kg_per_m3 = log_slope * state.density_kg_per_m3;
      d.velocity_m_per_s = 0.0L;
      d.pressure_pa = log_slope * state.pressure_pa;
      break;
    }
    case radial::Equilibrium::kUniform:
      break;  // all zero
  }
  return d;
}

/// Five-point centred numerical derivative of f at r with the step delta.
template <class Function>
long double NumericalDerivative(const Function& f, long double r, long double delta) {
  return ((f(r - 2.0L * delta) - f(r + 2.0L * delta)) + 8.0L * (f(r + delta) - f(r - delta))) /
         (12.0L * delta);
}

/// Time derivatives of the primitive variables obtained from the
/// conservation form, for the state u with the radial derivatives d at r:
///
///   d(rho)/dt        = -(1/r^2) d(r^2 rho v)/dr
///   d(rho v)/dt      = -(1/r^2) d(r^2 rho v^2)/dr - dp/dr - rho GM / r^2
///   d(E)/dt          = -(1/r^2) d(r^2 v H)/dr - rho v GM / r^2 + Q,
///   E = p/(gamma-1) + rho v^2 / 2,   H = E + p,
///
/// converted with v_t = [(rho v)_t - v rho_t] / rho and
/// p_t = (gamma - 1) [E_t - (v^2/2) rho_t - rho v v_t].
radial::PrimitiveRate ConservationFormRate(const radial::Parameters& q, long double r,
                                           const radial::PrimitiveState& u,
                                           const radial::PrimitiveState& d) {
  const long double gamma = q.gamma;
  const long double gravity = static_cast<long double>(q.gm_m3_per_s2) / (r * r);
  const long double heating = radial::HeatingRateWPerM3(q, r);
  const long double rho = u.density_kg_per_m3, v = u.velocity_m_per_s, p = u.pressure_pa;
  const long double drho = d.density_kg_per_m3, dv = d.velocity_m_per_s, dp = d.pressure_pa;
  // Fluxes f and their derivatives; (1/r^2) d(r^2 f)/dr = 2 f / r + df/dr.
  const long double mass_flux = rho * v;
  const long double d_mass_flux = drho * v + rho * dv;
  const long double momentum_flux = rho * v * v;
  const long double d_momentum_flux = drho * v * v + 2.0L * rho * v * dv;
  const long double enthalpy = gamma * p / (gamma - 1.0L) + 0.5L * rho * v * v;  // H
  const long double d_enthalpy = gamma * dp / (gamma - 1.0L) + 0.5L * drho * v * v + rho * v * dv;
  const long double energy_flux = v * enthalpy;
  const long double d_energy_flux = dv * enthalpy + v * d_enthalpy;

  const long double rho_t = -(2.0L * mass_flux / r + d_mass_flux);
  const long double momentum_t = -(2.0L * momentum_flux / r + d_momentum_flux) - dp - rho * gravity;
  const long double energy_t =
      -(2.0L * energy_flux / r + d_energy_flux) - rho * v * gravity + heating;
  radial::PrimitiveRate rate;
  rate.density_kg_per_m3_per_s = rho_t;
  rate.velocity_m_per_s2 = (momentum_t - v * rho_t) / rho;
  rate.pressure_pa_per_s =
      (gamma - 1.0L) * (energy_t - 0.5L * v * v * rho_t - rho * v * rate.velocity_m_per_s2);
  return rate;
}

/// The kernel against the conservation form on states that are not
/// equilibria: power laws times oscillations, with outflow and inflow.
void CheckConservationForm(const radial::Parameters& q) {
  const std::string name = radial::ToString(q.equilibrium);
  const long double r0 = q.r0_m;
  const long double p0 = radial::ReferencePressurePa(q);
  const long double rho0 = q.rho0_kg_per_m3;
  const long double c0 = std::sqrt(static_cast<long double>(q.gamma) * p0 / rho0);
  long double worst = 0.0L;
  for (int i = 0; i <= kSamples; ++i) {
    const long double r = static_cast<long double>(q.r_min_m) *
                          std::pow(static_cast<long double>(q.r_max_m) / q.r_min_m,
                                   static_cast<long double>(i) / kSamples);
    const long double x = r / r0;
    // rho = rho0 x^-1.7 (1 + 0.2 sin 3x), v = c0 (1.3 cos 2x - 0.4 x^0.5),
    // p = p0 x^-1.5 (1 + 0.3 cos x), with their derivatives with respect to
    // r.  The sound speed stays above 0.76 c0 and |v| below 3.6 c0 for
    // x <= 32, so the Mach number does not exceed about 5.
    radial::PrimitiveState u, d;
    const long double power_rho = std::pow(x, -1.7L);
    u.density_kg_per_m3 = rho0 * power_rho * (1.0L + 0.2L * std::sin(3.0L * x));
    d.density_kg_per_m3 = rho0 * power_rho *
                          (-1.7L / x * (1.0L + 0.2L * std::sin(3.0L * x)) +
                           0.6L * std::cos(3.0L * x)) /
                          r0;
    u.velocity_m_per_s = c0 * (1.3L * std::cos(2.0L * x) - 0.4L * std::sqrt(x));
    d.velocity_m_per_s = c0 * (-2.6L * std::sin(2.0L * x) - 0.2L / std::sqrt(x)) / r0;
    const long double power_p = std::pow(x, -1.5L);
    u.pressure_pa = p0 * power_p * (1.0L + 0.3L * std::cos(x));
    d.pressure_pa =
        p0 * power_p * (-1.5L / x * (1.0L + 0.3L * std::cos(x)) - 0.3L * std::sin(x)) / r0;

    const radial::PrimitiveRate kernel = radial::PrimitiveTimeDerivative(q, r, u, d);
    const radial::PrimitiveRate reference = ConservationFormRate(q, r, u, d);
    // Scales: the sum of the magnitudes of the terms of each equation.
    const long double v = u.velocity_m_per_s;
    const long double scale_density = std::fabs(v * d.density_kg_per_m3) +
                                      std::fabs(u.density_kg_per_m3 * d.velocity_m_per_s) +
                                      std::fabs(2.0L * u.density_kg_per_m3 * v / r);
    const long double scale_velocity =
        std::fabs(v * d.velocity_m_per_s) + std::fabs(d.pressure_pa / u.density_kg_per_m3) +
        std::fabs(static_cast<long double>(q.gm_m3_per_s2) / (r * r));
    const long double scale_pressure =
        std::fabs(v * d.pressure_pa) +
        static_cast<long double>(q.gamma) * u.pressure_pa *
            (std::fabs(d.velocity_m_per_s) + std::fabs(2.0L * v / r)) +
        std::fabs((static_cast<long double>(q.gamma) - 1.0L) * radial::HeatingRateWPerM3(q, r));
    worst = std::fmax(worst, std::fabs(kernel.density_kg_per_m3_per_s -
                                       reference.density_kg_per_m3_per_s) /
                                 scale_density);
    worst = std::fmax(worst, std::fabs(kernel.velocity_m_per_s2 - reference.velocity_m_per_s2) /
                                 scale_velocity);
    worst = std::fmax(worst, std::fabs(kernel.pressure_pa_per_s - reference.pressure_pa_per_s) /
                                 scale_pressure);
  }
  rt::CheckLE(name + ": kernel equals the conservation form of mass, momentum and energy on "
                     "non-equilibrium states",
              worst, kConservationFormGate,
              "primitive kernel against the conservation form, relative to the terms");
}

void CheckEquilibrium(const radial::Parameters& q) {
  const std::string name = radial::ToString(q.equilibrium);
  const long double r_min = q.r_min_m, r_max = q.r_max_m;
  const long double gamma = q.gamma;
  long double worst[3] = {0.0L, 0.0L, 0.0L};
  long double worst_derivative = 0.0L;
  for (int i = 0; i <= kSamples; ++i) {
    const long double r = r_min * std::pow(r_max / r_min, static_cast<long double>(i) / kSamples);
    const radial::PrimitiveState state = radial::EquilibriumState(q, r);
    const radial::PrimitiveState d = ExactDerivative(q, r);
    const radial::PrimitiveRate rate = radial::PrimitiveTimeDerivative(q, r, state, d);

    // Size of the terms that cancel in each equation.
    const long double v = state.velocity_m_per_s;
    const long double scale_density =
        std::fabs(v * d.density_kg_per_m3) + std::fabs(state.density_kg_per_m3 * 2.0L * v / r);
    const long double scale_velocity =
        std::fabs(d.pressure_pa / state.density_kg_per_m3) +
        std::fabs(static_cast<long double>(q.gm_m3_per_s2) / (r * r));
    const long double scale_pressure =
        std::fabs(v * d.pressure_pa) + std::fabs(gamma * state.pressure_pa * 2.0L * v / r) +
        std::fabs((gamma - 1.0L) * radial::HeatingRateWPerM3(q, r));
    const long double residual[3] = {
        scale_density > 0.0L ? std::fabs(rate.density_kg_per_m3_per_s) / scale_density
                             : std::fabs(rate.density_kg_per_m3_per_s),
        scale_velocity > 0.0L ? std::fabs(rate.velocity_m_per_s2) / scale_velocity
                              : std::fabs(rate.velocity_m_per_s2),
        scale_pressure > 0.0L ? std::fabs(rate.pressure_pa_per_s) / scale_pressure
                              : std::fabs(rate.pressure_pa_per_s)};
    for (int j = 0; j < 3; ++j) {
      if (!(residual[j] <= worst[j])) worst[j] = residual[j];
    }

    // The closed-form derivatives against numerical ones (interior radii).
    if (i > 0 && i < kSamples && q.equilibrium != radial::Equilibrium::kUniform) {
      const long double delta = kDerivativeStep * r;
      const long double numerical_density = NumericalDerivative(
          [&](long double x) { return radial::EquilibriumDensityKgPerM3(q, x); }, r, delta);
      const long double numerical_pressure = NumericalDerivative(
          [&](long double x) { return radial::EquilibriumPressurePa(q, x); }, r, delta);
      const long double e1 = rt::RelErr(numerical_density, d.density_kg_per_m3);
      const long double e2 = rt::RelErr(numerical_pressure, d.pressure_pa);
      if (e1 > worst_derivative) worst_derivative = e1;
      if (e2 > worst_derivative) worst_derivative = e2;
    }
  }
  const char* metric = "steady residual with exact derivatives, relative to the cancelling terms";
  rt::CheckLE(name + ": residual of the continuity equation", worst[0], kResidualGate, metric);
  rt::CheckLE(name + ": residual of the momentum equation", worst[1], kResidualGate, metric);
  rt::CheckLE(name + ": residual of the pressure equation", worst[2], kResidualGate, metric);
  if (q.equilibrium != radial::Equilibrium::kUniform) {
    rt::CheckLE(name + ": closed-form derivatives of rho and p against numerical derivatives",
                worst_derivative, kDerivativeGate);
  }
}

}  // namespace

int main() {
  const radial::Parameters wind = radial::WindParameters();
  const radial::Parameters stat = radial::StaticParameters();
  const radial::Parameters uniform = radial::UniformParameters();

  // --- constants -----------------------------------------------------------
  {
    const long double r0 = 2.5L * 6.957e8L;
    const long double p0 = 1.0e-14L * 1.3271244e20L / (3.0L * r0);
    rt::CheckLE("r0 = 2.5 R_sun", rt::RelErr(wind.r0_m, r0), 4.0L * DBL_EPSILON);
    rt::CheckLE("p0 = rho0 GM / (3 r0) (wind)", rt::RelErr(radial::ReferencePressurePa(wind), p0),
                4.0L * DBL_EPSILON);
    rt::CheckLE("p0 = rho0 GM / (3 r0) (static)",
                rt::RelErr(radial::ReferencePressurePa(stat), p0), 4.0L * DBL_EPSILON);
    rt::CheckLE("p0 of the uniform state is the same number",
                rt::RelErr(radial::ReferencePressurePa(uniform), p0), 4.0L * DBL_EPSILON);
    rt::CheckLE("p0 is about 2.54e-4 Pa (brief)",
                rt::RelErr(radial::ReferencePressurePa(wind), 2.54e-4L), 5.0e-3L);
    rt::Info("p0 [Pa]", rt::Sci(radial::ReferencePressurePa(wind)));
    // gamma = 5/3: (2 gamma - 3)/(gamma - 1) = 1/2.
    const long double q0 = 0.5L * 6.0e5L * p0 / r0;
    rt::CheckLE("Q0 = (2 gamma - 3)/(gamma - 1) u0 p0 / r0 = u0 p0 / (2 r0)",
                rt::RelErr(radial::HeatingAmplitudeWPerM3(wind), q0), 8.0L * DBL_EPSILON);
    rt::Info("Q0 [W m^-3]", rt::Sci(radial::HeatingAmplitudeWPerM3(wind)));
    rt::Check(radial::HeatingAmplitudeWPerM3(stat) == 0.0L &&
                  radial::HeatingAmplitudeWPerM3(uniform) == 0.0L,
              "no heating in the static and uniform states");
    rt::Check(uniform.gm_m3_per_s2 == 0.0, "no gravity in the uniform state");
  }

  // --- values at r0 and scalings ------------------------------------------
  {
    const long double r0 = wind.r0_m;
    const long double p0 = radial::ReferencePressurePa(wind);
    const radial::PrimitiveState w0 = radial::EquilibriumState(wind, r0);
    rt::Check(w0.density_kg_per_m3 == static_cast<long double>(wind.rho0_kg_per_m3) &&
                  w0.velocity_m_per_s == static_cast<long double>(wind.u0_m_per_s) &&
                  w0.pressure_pa == p0,
              "wind at r0: rho0, u0, p0");
    const radial::PrimitiveState s0 = radial::EquilibriumState(stat, r0);
    rt::Check(s0.density_kg_per_m3 == static_cast<long double>(stat.rho0_kg_per_m3) &&
                  s0.velocity_m_per_s == 0.0L && s0.pressure_pa == p0,
              "static at r0: rho0, 0, p0");
    const radial::PrimitiveState w2 = radial::EquilibriumState(wind, 2.0L * r0);
    rt::CheckLE("wind at 2 r0: rho0 / 4",
                rt::RelErr(w2.density_kg_per_m3, w0.density_kg_per_m3 / 4),
                4.0L * LDBL_EPSILON);
    rt::CheckLE("wind at 2 r0: p0 / 8", rt::RelErr(w2.pressure_pa, p0 / 8), 4.0L * LDBL_EPSILON);
    rt::CheckLE("wind at 2 r0: Q0 / 16",
                rt::RelErr(radial::HeatingRateWPerM3(wind, 2.0L * r0),
                           radial::HeatingAmplitudeWPerM3(wind) / 16),
                4.0L * LDBL_EPSILON);
    const radial::PrimitiveState s2 = radial::EquilibriumState(stat, 2.0L * r0);
    rt::CheckLE("static at 2 r0: rho0 exp(-3/2)",
                rt::RelErr(s2.density_kg_per_m3, s0.density_kg_per_m3 * std::exp(-1.5L)),
                8.0L * LDBL_EPSILON);
    rt::CheckLE("static: p / rho = p0 / rho0 at 2 r0",
                rt::RelErr(s2.pressure_pa / s2.density_kg_per_m3, p0 / s0.density_kg_per_m3),
                8.0L * LDBL_EPSILON);
    const long double c0 = radial::EquilibriumSoundSpeedMPerS(wind, r0);
    rt::CheckLE("sound speed at r0: sqrt(gamma p0 / rho0)",
                rt::RelErr(c0, std::sqrt(static_cast<long double>(wind.gamma) * p0 /
                                         wind.rho0_kg_per_m3)),
                4.0L * LDBL_EPSILON);
    rt::Info("sound speed at r0 [m/s]", rt::Sci(c0));
    rt::Info("Mach number of the wind at the inner end of the domain",
             rt::Fix(wind.u0_m_per_s / radial::EquilibriumSoundSpeedMPerS(wind, wind.r_min_m), 4));
    rt::Check(wind.u0_m_per_s > radial::EquilibriumSoundSpeedMPerS(wind, wind.r_min_m),
              "the wind is supersonic at the inner end (sound speed decreases outwards)");
  }

  // --- steady residuals ----------------------------------------------------
  CheckEquilibrium(wind);
  CheckEquilibrium(stat);
  CheckEquilibrium(uniform);

  // --- kernel against the conservation laws --------------------------------
  CheckConservationForm(wind);
  CheckConservationForm(stat);
  CheckConservationForm(uniform);

  // --- pulse ----------------------------------------------------------------
  for (const radial::Parameters& q : {wind, stat, uniform}) {
    const std::string name = radial::ToString(q.equilibrium);
    const long double rc = q.pulse_centre_m, w = q.pulse_half_width_m;
    rt::Check(radial::PulseShape(q, rc) == 1.0L, name + ": pulse shape is 1 at the centre");
    rt::Check(radial::PulseShape(q, rc - w) == 0.0L && radial::PulseShape(q, rc + w) == 0.0L &&
                  radial::PulseShape(q, rc + 1.5L * w) == 0.0L &&
                  radial::PulseShape(q, rc - 1.5L * w) == 0.0L,
              name + ": pulse shape is exactly 0 at and beyond r_c +- w");
    rt::CheckLE(name + ": pulse shape at r_c +- w/2 is cos^4(pi/4) = 1/4",
                std::fabs(radial::PulseShape(q, rc + 0.5L * w) - 0.25L) +
                    std::fabs(radial::PulseShape(q, rc - 0.5L * w) - 0.25L),
                8.0L * LDBL_EPSILON);
    const long double r = rc + 0.3L * w;
    rt::CheckLE(name + ": pulse pressure = eps p_q shape",
                rt::RelErr(radial::PulsePressurePa(q, r),
                           static_cast<long double>(q.pulse_relative_amplitude) *
                               radial::EquilibriumPressurePa(q, r) * radial::PulseShape(q, r)),
                4.0L * LDBL_EPSILON);
    // Smoothness at the edge: the shape behaves as (pi d / (2 w))^4 at the
    // distance d inside the edge.
    const long double d = 1.0e-3L * w;
    const long double expected = std::pow(3.14159265358979323846L * d / (2.0L * w), 4);
    rt::CheckLE(name + ": pulse shape near the edge is (pi d / 2w)^4",
                rt::RelErr(radial::PulseShape(q, rc + w - d), expected), 1.0e-5L);
  }
  rt::CheckLE("wind pulse: r_c = 10 R_sun, w = 5 R_sun, eps = 1e-3",
              rt::RelErr(wind.pulse_centre_m, 10.0L * 6.957e8L) +
                  rt::RelErr(wind.pulse_half_width_m, 5.0L * 6.957e8L) +
                  rt::RelErr(wind.pulse_relative_amplitude, 1.0e-3L),
              8.0L * DBL_EPSILON);
  rt::CheckLE("static pulse: r_c = 20 R_sun, w = 5 R_sun, eps = 1e-3",
              rt::RelErr(stat.pulse_centre_m, 20.0L * 6.957e8L) +
                  rt::RelErr(stat.pulse_half_width_m, 5.0L * 6.957e8L) +
                  rt::RelErr(stat.pulse_relative_amplitude, 1.0e-3L),
              8.0L * DBL_EPSILON);
  rt::CheckLE("domain: 2.5 R_sun to 50 R_sun (wind and static)",
              rt::RelErr(wind.r_min_m, 2.5L * 6.957e8L) +
                  rt::RelErr(wind.r_max_m, 50.0L * 6.957e8L) +
                  rt::RelErr(stat.r_min_m, 2.5L * 6.957e8L) +
                  rt::RelErr(stat.r_max_m, 50.0L * 6.957e8L),
              8.0L * DBL_EPSILON);

  // --- names ----------------------------------------------------------------
  rt::Check(radial::EquilibriumFromString(radial::ToString(radial::Equilibrium::kWind)) ==
                    radial::Equilibrium::kWind &&
                radial::EquilibriumFromString("static") == radial::Equilibrium::kStatic &&
                radial::EquilibriumFromString("uniform") == radial::Equilibrium::kUniform,
            "equilibrium names round trip");

  // --- refusals -------------------------------------------------------------
  RADIAL_EXPECT_THROW(radial::EquilibriumFromString("breeze"), ErrorKind::kInvalidInput,
                      "unknown equilibrium name is refused");
  {
    radial::Parameters q = wind;
    q.gamma = 1.0;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "gamma = 1 is refused");
    q = wind;
    q.rho0_kg_per_m3 = -1.0e-14;
    RADIAL_EXPECT_THROW(radial::EquilibriumDensityKgPerM3(q, q.r0_m), ErrorKind::kInvalidInput,
                        "negative rho0 is refused");
    q = wind;
    q.r_max_m = q.r_min_m;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "empty domain is refused");
    q = wind;
    q.pulse_centre_m = q.r_min_m;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "pulse support outside the domain is refused");
    q = wind;
    q.pulse_relative_amplitude = 1.0;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "pulse amplitude 1 is refused");
    q = wind;
    q.u0_m_per_s = 1.0e5;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "subsonic wind is refused");
    q = uniform;
    q.gm_m3_per_s2 = 1.0;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "uniform state with gravity is refused");
    q = stat;
    q.gm_m3_per_s2 = 0.0;
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "static state without gravity is refused");
    q = wind;
    q.r0_m = std::numeric_limits<double>::quiet_NaN();
    RADIAL_EXPECT_THROW(radial::ValidateParameters(q), ErrorKind::kInvalidInput,
                        "NaN parameter is refused");
  }
  RADIAL_EXPECT_THROW(radial::EquilibriumPressurePa(wind, 0.0L), ErrorKind::kInvalidInput,
                      "radius 0 is refused");
  RADIAL_EXPECT_THROW(radial::PulseShape(wind, -1.0L), ErrorKind::kInvalidInput,
                      "negative radius is refused");
  {
    radial::PrimitiveState bad = radial::EquilibriumState(wind, wind.r0_m);
    bad.density_kg_per_m3 = 0.0L;
    RADIAL_EXPECT_THROW(
        radial::PrimitiveTimeDerivative(wind, wind.r0_m, bad, radial::PrimitiveState{}),
        ErrorKind::kInvalidInput, "kernel refuses rho = 0");
  }

  return rt::Finish("amhd_reference.radial.model");
}
