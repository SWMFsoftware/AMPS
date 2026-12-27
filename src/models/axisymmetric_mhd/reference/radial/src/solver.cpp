// solver.cpp -- grid, fourth-order differences, Runge-Kutta integration and
// the response of the radial reference code (see solver.hpp for the method).

#include "amps_mhd_reference_radial/solver.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "kernel.hpp"

namespace AMPS::MHD::Reference::Radial {

namespace {

using Detail::Real;

std::string Num(Real value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.17Lg", value);
  return buffer;
}

[[noreturn]] void Invalid(const char* where, const std::string& message) {
  throw ReferenceError(ErrorKind::kInvalidInput, where, message);
}

// Coefficients of the five-point fourth-order first-derivative formulas on a
// uniform grid, all over the common denominator 12 h.  They follow from
// requiring exactness for 1, x, x^2, x^3, x^4 on the points 0 .. 4 (h = 1):
//   at point 0:  (-25, 48, -36, 16, -3) / 12
//   at point 1:  ( -3, -10, 18, -6,  1) / 12
//   at point 2:  (  1,  -8,  0,  8, -1) / 12   (the centred formula)
// The formulas for the last two points are the mirror images with the
// opposite sign.  Each row sums to zero, so the derivative can be written
// with differences to the value of the point itself; this makes the
// derivative of a constant exactly zero in floating point.
constexpr Real kStencilDenominator = 12.0L;
constexpr Real kCentredNear = 8.0L;  // weight of f[i+1] - f[i-1]
// Point 0: weights of f1 - f0, f2 - f0, f3 - f0, f4 - f0.
constexpr Real kEdge1 = 48.0L, kEdge2 = -36.0L, kEdge3 = 16.0L, kEdge4 = -3.0L;
// Point 1: weights of f0 - f1, f2 - f1, f3 - f1, f4 - f1.
constexpr Real kNext0 = -3.0L, kNext2 = 18.0L, kNext3 = -6.0L, kNext4 = 1.0L;

/// df/dr at the n >= kMinimumNumberOfPoints points; inv_12h = 1 / (12 h).
void Differentiate(const Real* f, int n, Real inv_12h, Real* df) {
  df[0] = (kEdge1 * (f[1] - f[0]) + kEdge2 * (f[2] - f[0]) + kEdge3 * (f[3] - f[0]) +
           kEdge4 * (f[4] - f[0])) *
          inv_12h;
  df[1] = (kNext0 * (f[0] - f[1]) + kNext2 * (f[2] - f[1]) + kNext3 * (f[3] - f[1]) +
           kNext4 * (f[4] - f[1])) *
          inv_12h;
  for (int i = 2; i < n - 2; ++i) {
    df[i] = ((f[i - 2] - f[i + 2]) + kCentredNear * (f[i + 1] - f[i - 1])) * inv_12h;
  }
  // Mirror images: x -> -x reverses the order of the points and the sign.
  const int m = n - 1;
  df[m - 1] = -(kNext0 * (f[m] - f[m - 1]) + kNext2 * (f[m - 2] - f[m - 1]) +
                kNext3 * (f[m - 3] - f[m - 1]) + kNext4 * (f[m - 4] - f[m - 1])) *
              inv_12h;
  df[m] = -(kEdge1 * (f[m - 1] - f[m]) + kEdge2 * (f[m - 2] - f[m]) + kEdge3 * (f[m - 3] - f[m]) +
            kEdge4 * (f[m - 4] - f[m])) *
          inv_12h;
}

/// The three primitive variables on the grid.
struct Fields {
  std::vector<Real> rho;  // [kg m^-3]
  std::vector<Real> v;    // [m s^-1]
  std::vector<Real> p;    // [Pa]
  explicit Fields(std::size_t n) : rho(n), v(n), p(n) {}
};

/// Everything that does not change during a run.
struct Setup {
  int n = 0;                  // number of points
  Real gamma = 0.0L;          // adiabatic index
  Real inv_12h = 0.0L;        // 1 / (12 h) [m^-1]
  std::vector<Real> inv_r;    // 1 / r_i [m^-1]
  std::vector<Real> gravity;  // GM / r_i^2 [m s^-2]
  std::vector<Real> heating;  // (gamma - 1) Q(r_i) [Pa s^-1]
  int first_evolved = 0;      // first point that is advanced in time
  int last_evolved = 0;       // last point that is advanced in time
  // Work arrays of the derivative of each variable.
  std::vector<Real> drho, dv, dp;
};

/// Time derivatives of all three variables on the grid.  Held points (outside
/// first_evolved .. last_evolved) get the rate zero, which keeps them at
/// their initial (equilibrium) values through every Runge-Kutta stage.
void EvaluateRates(Setup& s, const Fields& u, Fields& rate) {
  Differentiate(u.rho.data(), s.n, s.inv_12h, s.drho.data());
  Differentiate(u.v.data(), s.n, s.inv_12h, s.dv.data());
  Differentiate(u.p.data(), s.n, s.inv_12h, s.dp.data());
  for (int i = 0; i < s.first_evolved; ++i) {
    const std::size_t k = static_cast<std::size_t>(i);
    rate.rho[k] = rate.v[k] = rate.p[k] = 0.0L;
  }
  for (int i = s.first_evolved; i <= s.last_evolved; ++i) {
    const std::size_t k = static_cast<std::size_t>(i);
    Detail::EvaluateRates(s.gamma, s.inv_r[k], s.gravity[k], s.heating[k], u.rho[k], u.v[k],
                          u.p[k], s.drho[k], s.dv[k], s.dp[k], rate.rho[k], rate.v[k],
                          rate.p[k]);
  }
  for (int i = s.last_evolved + 1; i < s.n; ++i) {
    const std::size_t k = static_cast<std::size_t>(i);
    rate.rho[k] = rate.v[k] = rate.p[k] = 0.0L;
  }
}

/// out = base + factor * rate, for the three variables.
void Combine(const Fields& base, Real factor, const Fields& rate, Fields& out) {
  const std::size_t n = base.rho.size();
  for (std::size_t k = 0; k < n; ++k) {
    out.rho[k] = base.rho[k] + factor * rate.rho[k];
    out.v[k] = base.v[k] + factor * rate.v[k];
    out.p[k] = base.p[k] + factor * rate.p[k];
  }
}

void ValidateControl(const char* where, const RunControl& control) {
  if (control.number_of_points < kMinimumNumberOfPoints) {
    Invalid(where, "number_of_points = " + std::to_string(control.number_of_points) +
                       " is below the minimum " + std::to_string(kMinimumNumberOfPoints));
  }
  if (!std::isfinite(control.courant_number) || !(control.courant_number > 0.0) ||
      control.courant_number > kMaximumCourantNumber) {
    Invalid(where, "courant_number must satisfy 0 < C <= " + Num(kMaximumCourantNumber) +
                       ", got " + Num(control.courant_number));
  }
  if (!std::isfinite(control.final_time_s) || control.final_time_s < 0.0) {
    Invalid(where, "final_time_s must be finite and not negative, got " +
                       Num(control.final_time_s));
  }
}

}  // namespace

std::vector<long double> GridPoints(const Parameters& parameters, int number_of_points) {
  ValidateParameters(parameters);
  if (number_of_points < 2) {
    Invalid("GridPoints", "at least two points are needed, got " +
                              std::to_string(number_of_points));
  }
  const Real r_min = parameters.r_min_m;
  const Real length = static_cast<Real>(parameters.r_max_m) - r_min;
  const int intervals = number_of_points - 1;
  std::vector<Real> r(static_cast<std::size_t>(number_of_points));
  for (int i = 0; i < number_of_points; ++i) {
    // (length * i) / intervals: doubling i and intervals gives the same bits,
    // so nested grids share their common points exactly.
    r[static_cast<std::size_t>(i)] = r_min + (length * static_cast<Real>(i)) / intervals;
  }
  r.back() = parameters.r_max_m;
  return r;
}

std::vector<long double> FourthOrderDerivative(const std::vector<long double>& values,
                                               long double spacing_m) {
  if (values.size() < static_cast<std::size_t>(kMinimumNumberOfPoints)) {
    Invalid("FourthOrderDerivative", "at least " + std::to_string(kMinimumNumberOfPoints) +
                                         " values are needed, got " +
                                         std::to_string(values.size()));
  }
  if (!std::isfinite(spacing_m) || !(spacing_m > 0.0L)) {
    Invalid("FourthOrderDerivative", "spacing must be finite and positive, got " +
                                         Num(spacing_m));
  }
  std::vector<Real> derivative(values.size());
  Differentiate(values.data(), static_cast<int>(values.size()),
                1.0L / (kStencilDenominator * spacing_m), derivative.data());
  return derivative;
}

Solution Run(const Parameters& parameters, const RunControl& control,
             InitialState initial_state) {
  const char* where = "Run";
  ValidateParameters(parameters);
  ValidateControl(where, control);

  const int n = control.number_of_points;
  const std::size_t size = static_cast<std::size_t>(n);

  Solution solution;
  solution.r_m = GridPoints(parameters, n);
  solution.spacing_m =
      (static_cast<Real>(parameters.r_max_m) - static_cast<Real>(parameters.r_min_m)) / (n - 1);
  solution.final_time_s = control.final_time_s;

  // Coefficients of the equations and the equilibrium at the points.
  Setup setup;
  setup.n = n;
  setup.gamma = parameters.gamma;
  setup.inv_12h = 1.0L / (kStencilDenominator * solution.spacing_m);
  setup.inv_r.resize(size);
  setup.gravity.resize(size);
  setup.heating.resize(size);
  setup.drho.resize(size);
  setup.dv.resize(size);
  setup.dp.resize(size);
  Fields u(size);
  Real s_max = 0.0L;  // largest |v_q| + c_q [m s^-1]
  for (std::size_t k = 0; k < size; ++k) {
    const Real r = solution.r_m[k];
    setup.inv_r[k] = 1.0L / r;
    setup.gravity[k] = static_cast<Real>(parameters.gm_m3_per_s2) * setup.inv_r[k] * setup.inv_r[k];
    setup.heating[k] = (setup.gamma - 1.0L) * HeatingRateWPerM3(parameters, r);
    const PrimitiveState q = EquilibriumState(parameters, r);
    u.rho[k] = q.density_kg_per_m3;
    u.v[k] = q.velocity_m_per_s;
    u.p[k] = q.pressure_pa;
    const Real speed = std::fabs(q.velocity_m_per_s) +
                       std::sqrt(setup.gamma * q.pressure_pa / q.density_kg_per_m3);
    if (speed > s_max) s_max = speed;
  }
  solution.maximum_signal_speed_m_per_s = s_max;

  // Boundary data (see the header): the inner point is always held; the
  // outer point is held unless the flow leaves supersonically (wind).
  setup.first_evolved = 1;
  setup.last_evolved = parameters.equilibrium == Equilibrium::kWind ? n - 1 : n - 2;

  // Fixed step from the equilibrium, identical for both initial states.
  const Real final_time = control.final_time_s;
  long long steps = 0;
  Real dt = 0.0L;
  if (final_time > 0.0L) {
    const Real dt_limit = static_cast<Real>(control.courant_number) * solution.spacing_m / s_max;
    const Real steps_real = std::ceil(final_time / dt_limit);
    if (!(steps_real <= static_cast<Real>(kMaximumNumberOfSteps))) {
      Invalid(where, "the run needs " + Num(steps_real) + " steps, more than the limit " +
                         std::to_string(kMaximumNumberOfSteps));
    }
    steps = static_cast<long long>(steps_real);
    if (steps < 1) steps = 1;
    dt = final_time / static_cast<Real>(steps);
  }
  solution.number_of_steps = steps;
  solution.time_step_s = dt;

  // The pulse changes the pressure only.
  if (initial_state == InitialState::kEquilibriumWithPulse) {
    for (std::size_t k = 0; k < size; ++k) {
      u.p[k] += PulsePressurePa(parameters, solution.r_m[k]);
    }
  }

  // Classical Runge-Kutta:
  //   k1 = f(u), k2 = f(u + dt/2 k1), k3 = f(u + dt/2 k2), k4 = f(u + dt k3),
  //   u <- u + dt/6 (k1 + 2 k2 + 2 k3 + k4).
  // The equations are autonomous (Q depends on r only), so no stage time is
  // needed.
  Fields k1(size), k2(size), k3(size), k4(size), stage(size);
  const Real half_dt = 0.5L * dt;
  const Real sixth_dt = dt / 6.0L;
  for (long long step = 1; step <= steps; ++step) {
    EvaluateRates(setup, u, k1);
    Combine(u, half_dt, k1, stage);
    EvaluateRates(setup, stage, k2);
    Combine(u, half_dt, k2, stage);
    EvaluateRates(setup, stage, k3);
    Combine(u, dt, k3, stage);
    EvaluateRates(setup, stage, k4);
    for (std::size_t k = 0; k < size; ++k) {
      u.rho[k] += sixth_dt * ((k1.rho[k] + k4.rho[k]) + 2.0L * (k2.rho[k] + k3.rho[k]));
      u.v[k] += sixth_dt * ((k1.v[k] + k4.v[k]) + 2.0L * (k2.v[k] + k3.v[k]));
      u.p[k] += sixth_dt * ((k1.p[k] + k4.p[k]) + 2.0L * (k2.p[k] + k3.p[k]));
      // A non-positive or non-finite state is reported, never repaired.  (A
      // NaN fails both comparisons below.)
      if (!(u.rho[k] > 0.0L) || !(u.p[k] > 0.0L) || !std::isfinite(u.rho[k]) ||
          !std::isfinite(u.p[k]) || !std::isfinite(u.v[k])) {
        throw ReferenceError(
            ErrorKind::kNonPhysicalState, where,
            "step " + std::to_string(step) + " of " + std::to_string(steps) + ", point " +
                std::to_string(k) + " (r = " + Num(solution.r_m[k]) + " m): rho = " +
                Num(u.rho[k]) + " kg/m^3, v = " + Num(u.v[k]) + " m/s, p = " + Num(u.p[k]) +
                " Pa");
      }
    }
  }

  solution.density_kg_per_m3 = std::move(u.rho);
  solution.velocity_m_per_s = std::move(u.v);
  solution.pressure_pa = std::move(u.p);
  return solution;
}

ResponseProfile Response(const Parameters& parameters, const RunControl& control) {
  const char* where = "Response";
  const Solution with_pulse = Run(parameters, control, InitialState::kEquilibriumWithPulse);
  const Solution without_pulse = Run(parameters, control, InitialState::kEquilibrium);
  // The definition of the response requires identical grids and steps.
  if (with_pulse.number_of_steps != without_pulse.number_of_steps ||
      with_pulse.time_step_s != without_pulse.time_step_s ||
      with_pulse.r_m != without_pulse.r_m) {
    throw ReferenceError(ErrorKind::kInternalConsistency, where,
                         "the two runs did not use the same grid and step sequence");
  }

  ResponseProfile profile;
  profile.parameters = parameters;
  profile.number_of_points = control.number_of_points;
  profile.courant_number = control.courant_number;
  profile.final_time_s = control.final_time_s;
  profile.number_of_steps = with_pulse.number_of_steps;
  profile.time_step_s = static_cast<double>(with_pulse.time_step_s);
  profile.filter_strength = 0.0;

  const std::size_t size = with_pulse.r_m.size();
  profile.r_m.resize(size);
  profile.d_density_kg_per_m3.resize(size);
  profile.d_velocity_m_per_s.resize(size);
  profile.d_pressure_pa.resize(size);
  profile.equilibrium_density_kg_per_m3.resize(size);
  profile.equilibrium_velocity_m_per_s.resize(size);
  profile.equilibrium_pressure_pa.resize(size);
  for (std::size_t k = 0; k < size; ++k) {
    const Real r = with_pulse.r_m[k];
    profile.r_m[k] = static_cast<double>(r);
    // Subtract in extended precision, round the difference once.
    profile.d_density_kg_per_m3[k] =
        static_cast<double>(with_pulse.density_kg_per_m3[k] - without_pulse.density_kg_per_m3[k]);
    profile.d_velocity_m_per_s[k] =
        static_cast<double>(with_pulse.velocity_m_per_s[k] - without_pulse.velocity_m_per_s[k]);
    profile.d_pressure_pa[k] =
        static_cast<double>(with_pulse.pressure_pa[k] - without_pulse.pressure_pa[k]);
    const PrimitiveState q = EquilibriumState(parameters, r);
    profile.equilibrium_density_kg_per_m3[k] = static_cast<double>(q.density_kg_per_m3);
    profile.equilibrium_velocity_m_per_s[k] = static_cast<double>(q.velocity_m_per_s);
    profile.equilibrium_pressure_pa[k] = static_cast<double>(q.pressure_pa);
  }
  return profile;
}

}  // namespace AMPS::MHD::Reference::Radial
