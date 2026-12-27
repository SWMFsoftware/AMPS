// test_differences.cpp -- the grid, the fourth-order difference operator and
// the argument checks and elementary properties of Run and Response.
//
// Oracles:
//   * a five-point formula of fourth order is exact for polynomials of degree
//     <= 4 at every point, the four one-sided points included;
//   * on a smooth function its error falls as h^4 (centred and one-sided);
//   * the derivative of a constant is exactly zero;
//   * the grid of 2 N - 1 points contains the grid of N points bit for bit;
//   * a run without time steps returns the initial state; a pulse of zero
//     amplitude gives a response that is exactly zero; held boundary points
//     keep their equilibrium values exactly.

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;
using AMPS::MHD::Reference::ErrorKind;

namespace {

/// Rounding allowance of the polynomial exactness per grid interval, relative
/// to the largest derivative on the grid.  The point values of x^m on [1, 2]
/// carry a relative rounding error of up to one unit eps; a formula with the
/// weights c_j / (12 h) turns it into an error of at most sum|c_j| eps max|f|
/// / (12 h) with sum|c_j| = 128 for the outermost point, and max|f| <= 2
/// max|f'| for m >= 1.  With h = 1 / (n - 1) this is 21.4 eps (n - 1); the
/// allowance is 32 eps (n - 1).
constexpr long double kExactnessAllowancePerInterval = 32.0L * LDBL_EPSILON;

/// Largest error of the difference operator on f(x) = x^degree over n points
/// of [1, 2], relative to the largest derivative.
long double PolynomialError(int degree, int n) {
  const long double h = 1.0L / (n - 1);
  std::vector<long double> f(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) f[static_cast<std::size_t>(i)] = std::pow(1.0L + i * h, degree);
  const std::vector<long double> d = radial::FourthOrderDerivative(f, h);
  long double worst = 0.0L, scale = 0.0L;
  for (int i = 0; i < n; ++i) {
    const long double exact = degree == 0 ? 0.0L : degree * std::pow(1.0L + i * h, degree - 1);
    worst = std::fmax(worst, std::fabs(d[static_cast<std::size_t>(i)] - exact));
    scale = std::fmax(scale, std::fabs(exact));
  }
  return scale > 0.0L ? worst / scale : worst;
}

/// Errors of the operator on sin(3 x) over n points of [0, 1]: the largest
/// over the interior (centred) points and over the four one-sided points.
void SineErrors(int n, long double* interior, long double* one_sided) {
  const long double h = 1.0L / (n - 1);
  const long double k = 3.0L;
  std::vector<long double> f(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) f[static_cast<std::size_t>(i)] = std::sin(k * i * h);
  const std::vector<long double> d = radial::FourthOrderDerivative(f, h);
  *interior = 0.0L;
  *one_sided = 0.0L;
  for (int i = 0; i < n; ++i) {
    const long double e = std::fabs(d[static_cast<std::size_t>(i)] - k * std::cos(k * i * h)) / k;
    if (i < 2 || i > n - 3) {
      *one_sided = std::fmax(*one_sided, e);
    } else {
      *interior = std::fmax(*interior, e);
    }
  }
}

}  // namespace

int main() {
  // --- polynomial exactness -------------------------------------------------
  for (const int n : {radial::kMinimumNumberOfPoints, 17, 40}) {
    for (int degree = 0; degree <= 4; ++degree) {
      rt::CheckLE("derivative of x^" + std::to_string(degree) + " on " + std::to_string(n) +
                      " points is exact",
                  PolynomialError(degree, n), kExactnessAllowancePerInterval * (n - 1),
                  "difference operator on polynomials of degree <= 4, rel err");
    }
  }
  rt::Check(PolynomialError(5, 17) > 1.0e-8L,
            "derivative of x^5 is not exact (the formulas are of order four, not higher)",
            rt::Sci(PolynomialError(5, 17)));
  {
    const std::vector<long double> constant(25, 0.123456789012345678L);
    bool all_zero = true;
    for (const long double v : radial::FourthOrderDerivative(constant, 0.37L)) {
      all_zero = all_zero && v == 0.0L;
    }
    rt::Check(all_zero, "derivative of a constant is exactly zero at every point");
  }

  // --- order of accuracy ----------------------------------------------------
  {
    long double interior[3], one_sided[3];
    const int n[3] = {41, 81, 161};
    for (int level = 0; level < 3; ++level) {
      SineErrors(n[level], &interior[level], &one_sided[level]);
    }
    for (int level = 1; level < 3; ++level) {
      rt::CheckBetween("order of the centred formula, " + std::to_string(n[level - 1]) + " -> " +
                           std::to_string(n[level]) + " points",
                       std::log2(interior[level - 1] / interior[level]), rt::kOrderLow,
                       rt::kOrderHigh);
      rt::CheckBetween("order of the one-sided formulas, " + std::to_string(n[level - 1]) +
                           " -> " + std::to_string(n[level]) + " points",
                       std::log2(one_sided[level - 1] / one_sided[level]), rt::kOrderLow,
                       rt::kOrderHigh);
    }
    rt::Info("error of d/dx sin(3x) on 161 points, centred / one-sided",
             rt::Sci(interior[2]) + " / " + rt::Sci(one_sided[2]));
  }

  // --- grid -----------------------------------------------------------------
  {
    const radial::Parameters q = radial::WindParameters();
    const int n = 476;
    const std::vector<long double> coarse = radial::GridPoints(q, n);
    const std::vector<long double> fine = radial::GridPoints(q, 2 * n - 1);
    bool nested = fine.size() == 2 * coarse.size() - 1;
    for (std::size_t k = 0; nested && k < coarse.size(); ++k) nested = coarse[k] == fine[2 * k];
    rt::Check(nested, "the grid of 2 N - 1 points contains the grid of N points bit for bit");
    rt::Check(coarse.front() == static_cast<long double>(q.r_min_m) &&
                  coarse.back() == static_cast<long double>(q.r_max_m),
              "the first and the last point are the ends of the domain");
    const long double h = (static_cast<long double>(q.r_max_m) - q.r_min_m) / (n - 1);
    long double worst = 0.0L;
    for (std::size_t k = 0; k + 1 < coarse.size(); ++k) {
      worst = std::fmax(worst, std::fabs((coarse[k + 1] - coarse[k]) - h) / h);
    }
    rt::CheckLE("uniform spacing of the grid", worst, 1.0e-15L);
    rt::CheckLE("spacing of 4751 production points is 0.01 R_sun",
                rt::RelErr((static_cast<long double>(q.r_max_m) - q.r_min_m) /
                               (radial::kProductionNumberOfPoints - 1),
                           0.01L * q.solar_radius_m),
                8.0L * DBL_EPSILON);
  }

  // --- refusals -------------------------------------------------------------
  {
    const radial::Parameters q = radial::StaticParameters();
    RADIAL_EXPECT_THROW(radial::FourthOrderDerivative(std::vector<long double>(8, 1.0L), 1.0L),
                        ErrorKind::kInvalidInput, "fewer than 9 values are refused");
    RADIAL_EXPECT_THROW(radial::FourthOrderDerivative(std::vector<long double>(9, 1.0L), 0.0L),
                        ErrorKind::kInvalidInput, "zero spacing is refused");
    RADIAL_EXPECT_THROW(radial::GridPoints(q, 1), ErrorKind::kInvalidInput,
                        "a grid of one point is refused");
    radial::RunControl control;
    control.number_of_points = 8;
    RADIAL_EXPECT_THROW(radial::Run(q, control, radial::InitialState::kEquilibrium),
                        ErrorKind::kInvalidInput, "Run refuses 8 points");
    control = radial::RunControl{};
    control.number_of_points = 65;
    control.courant_number = 0.0;
    RADIAL_EXPECT_THROW(radial::Run(q, control, radial::InitialState::kEquilibrium),
                        ErrorKind::kInvalidInput, "Run refuses a Courant number of 0");
    control.courant_number = 1.5;
    RADIAL_EXPECT_THROW(radial::Run(q, control, radial::InitialState::kEquilibrium),
                        ErrorKind::kInvalidInput, "Run refuses a Courant number above the limit");
    control.courant_number = 0.5;
    control.final_time_s = -1.0;
    RADIAL_EXPECT_THROW(radial::Run(q, control, radial::InitialState::kEquilibrium),
                        ErrorKind::kInvalidInput, "Run refuses a negative final time");
    control.final_time_s = 1.0e16;
    RADIAL_EXPECT_THROW(radial::Run(q, control, radial::InitialState::kEquilibrium),
                        ErrorKind::kInvalidInput, "Run refuses more steps than the limit");
  }

  // --- elementary properties of Run and Response ---------------------------
  for (const radial::Parameters& q :
       {radial::WindParameters(), radial::StaticParameters(), radial::UniformParameters()}) {
    const std::string name = radial::ToString(q.equilibrium);
    radial::RunControl control;
    control.number_of_points = 191;

    // No time steps: the initial state.
    control.final_time_s = 0.0;
    const radial::Solution initial =
        radial::Run(q, control, radial::InitialState::kEquilibriumWithPulse);
    bool same = initial.number_of_steps == 0;
    for (std::size_t k = 0; k < initial.r_m.size(); ++k) {
      const long double r = initial.r_m[k];
      const radial::PrimitiveState e = radial::EquilibriumState(q, r);
      same = same && initial.density_kg_per_m3[k] == e.density_kg_per_m3 &&
             initial.velocity_m_per_s[k] == e.velocity_m_per_s &&
             initial.pressure_pa[k] == e.pressure_pa + radial::PulsePressurePa(q, r);
    }
    rt::Check(same, name + ": a run without steps returns the equilibrium with the pulse added "
                           "to the pressure only");

    // Step count and step size.
    control.final_time_s = 2000.0;
    const radial::Solution with_pulse =
        radial::Run(q, control, radial::InitialState::kEquilibriumWithPulse);
    const radial::Solution without_pulse =
        radial::Run(q, control, radial::InitialState::kEquilibrium);
    const long double limit = static_cast<long double>(control.courant_number) *
                              with_pulse.spacing_m / with_pulse.maximum_signal_speed_m_per_s;
    rt::Check(with_pulse.number_of_steps == without_pulse.number_of_steps &&
                  with_pulse.time_step_s == without_pulse.time_step_s &&
                  with_pulse.number_of_steps > 0,
              name + ": the runs with and without the pulse use the same steps",
              std::to_string(with_pulse.number_of_steps) + " steps");
    rt::Check(with_pulse.time_step_s <= limit &&
                  with_pulse.time_step_s * (with_pulse.number_of_steps - 1) <
                      static_cast<long double>(control.final_time_s) &&
                  with_pulse.time_step_s * with_pulse.number_of_steps >
                      (1.0L - 1.0e-15L) * control.final_time_s &&
                  (with_pulse.number_of_steps - 1) * limit < control.final_time_s,
              name + ": the step is T / n with the smallest n that respects the Courant limit");

    // Held boundary points.
    const radial::PrimitiveState inner = radial::EquilibriumState(q, with_pulse.r_m.front());
    const radial::PrimitiveState outer = radial::EquilibriumState(q, with_pulse.r_m.back());
    const bool inner_held = with_pulse.density_kg_per_m3.front() == inner.density_kg_per_m3 &&
                            with_pulse.velocity_m_per_s.front() == inner.velocity_m_per_s &&
                            with_pulse.pressure_pa.front() == inner.pressure_pa;
    const bool outer_held = with_pulse.density_kg_per_m3.back() == outer.density_kg_per_m3 &&
                            with_pulse.velocity_m_per_s.back() == outer.velocity_m_per_s &&
                            with_pulse.pressure_pa.back() == outer.pressure_pa;
    rt::Check(inner_held, name + ": the inner point keeps its equilibrium values exactly");
    if (q.equilibrium != radial::Equilibrium::kWind) {
      // (The outer point of the wind is advanced with one-sided differences.)
      rt::Check(outer_held, name + ": the outer point keeps its equilibrium values exactly");
    }

    // Zero amplitude: the two runs are the same computation.
    radial::Parameters no_pulse = q;
    no_pulse.pulse_relative_amplitude = 0.0;
    const radial::ResponseProfile zero = radial::Response(no_pulse, control);
    const rt::Amplitudes amplitudes = rt::MeasureAmplitudes(zero);
    rt::Check(amplitudes.value[0] == 0.0L && amplitudes.value[1] == 0.0L &&
                  amplitudes.value[2] == 0.0L,
              name + ": a pulse of zero amplitude gives a response that is exactly zero");
  }

  return rt::Finish("amhd_reference.radial.differences");
}
