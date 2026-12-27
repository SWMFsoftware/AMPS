// test_equilibrium_drift.cpp -- unperturbed runs of the equilibria (test (c),
// second part).
//
// The initial state is the exact equilibrium sampled at the points.  It is
// not a steady state of the difference equations, so an unperturbed run
// drifts by the truncation error of the scheme.  Checked here:
//   * the drift at the production final time is of the size of the
//     truncation error of the difference formula;
//   * it falls with the fourth power of the spacing between the production
//     grid and the fine grid;
//   * the uniform state does not drift at all.
// Reported without a gate: the order between the half and the production
// grid, and the drift of both states at eight, sixteen and (static, coarse
// grid) thirty-two times the production time (see the README, "Limits of
// validity").
//
// Drift measure: the largest over the points of |rho - rho_q| / rho_q,
// |v - v_q| / c_q and |p - p_q| / p_q, with c_q the local sound speed.

#include <cmath>
#include <cstddef>
#include <exception>
#include <string>

#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

namespace {

/// Allowed drift in units of the truncation scale declared below.
constexpr long double kDriftAllowance = 10.0L;
/// Points of the coarse grid (475 intervals of 0.1 R_sun) on which the
/// uniform state and the latest times of the static state are run.
constexpr int kCoarsePoints = 476;

struct Drift {
  long double value[3] = {0.0L, 0.0L, 0.0L};  // rho, v, p
  long long steps = 0;
  double seconds = 0.0;
};

Drift MeasureDrift(const radial::Parameters& q, int points, double final_time_s) {
  radial::RunControl control;
  control.number_of_points = points;
  control.final_time_s = final_time_s;
  const rt::Stopwatch watch;
  const radial::Solution s = radial::Run(q, control, radial::InitialState::kEquilibrium);
  Drift drift;
  drift.seconds = watch.Seconds();
  drift.steps = s.number_of_steps;
  for (std::size_t k = 0; k < s.r_m.size(); ++k) {
    const radial::PrimitiveState e = radial::EquilibriumState(q, s.r_m[k]);
    const long double c = radial::EquilibriumSoundSpeedMPerS(q, s.r_m[k]);
    const long double d[3] = {
        std::fabs(s.density_kg_per_m3[k] - e.density_kg_per_m3) / e.density_kg_per_m3,
        std::fabs(s.velocity_m_per_s[k] - e.velocity_m_per_s) / c,
        std::fabs(s.pressure_pa[k] - e.pressure_pa) / e.pressure_pa};
    for (int j = 0; j < 3; ++j) drift.value[j] = std::fmax(drift.value[j], d[j]);
  }
  return drift;
}

std::string Triple(const long double v[3]) {
  return "rho " + rt::Sci(v[0]) + ", v " + rt::Sci(v[1]) + ", p " + rt::Sci(v[2]);
}

}  // namespace

int main() {
  const int base = radial::kProductionNumberOfPoints;  // N
  const int half = (base + 1) / 2;                      // half the intervals
  const int fine = 2 * base - 1;                        // twice the intervals
  const double final_time = radial::kProductionFinalTimeS;
  const char* variable[3] = {"rho", "v", "p"};

  for (const radial::Parameters& q : {radial::WindParameters(), radial::StaticParameters()}) {
    const std::string name = radial::ToString(q.equilibrium);
    const Drift d_half = MeasureDrift(q, half, final_time);
    const Drift d_base = MeasureDrift(q, base, final_time);
    const Drift d_fine = MeasureDrift(q, fine, final_time);
    rt::Info(name + ": drift on " + std::to_string(half) + " points (" +
                 std::to_string(d_half.steps) + " steps)",
             Triple(d_half.value));
    rt::Info(name + ": drift on " + std::to_string(base) + " points (" +
                 std::to_string(d_base.steps) + " steps, " + rt::Fix(d_base.seconds, 2) + " s)",
             Triple(d_base.value));
    rt::Info(name + ": drift on " + std::to_string(fine) + " points (" +
                 std::to_string(d_fine.steps) + " steps, " + rt::Fix(d_fine.seconds, 2) + " s)",
             Triple(d_fine.value));

    // Truncation scale: the centred formula applied to p = p0 (r/r0)^-3 has
    // the relative error h^4 p'''''/(30 p') = 28 (h/r)^4, largest at the
    // inner end; the gradients of the static state there are of the same
    // size.  The drift may not exceed kDriftAllowance times this number.
    const long double h = (static_cast<long double>(q.r_max_m) - q.r_min_m) / (base - 1);
    const long double truncation = 28.0L * std::pow(h / static_cast<long double>(q.r_min_m), 4);
    for (int j = 0; j < 3; ++j) {
      rt::CheckLE(name + ": drift of " + variable[j] + " at 10800 s on the production grid is at "
                      "truncation level",
                  d_base.value[j], kDriftAllowance * truncation,
                  name + ": drift of the unperturbed run on the production grid");
    }
    for (int j = 0; j < 3; ++j) {
      rt::CheckBetween(name + ": order of the drift of " + variable[j] + ", " +
                           std::to_string(base) + " -> " + std::to_string(fine) + " points",
                       std::log2(d_base.value[j] / d_fine.value[j]), rt::kOrderLow,
                       rt::kOrderHigh);
    }
    long double coarse_order[3];
    for (int j = 0; j < 3; ++j) coarse_order[j] = std::log2(d_half.value[j] / d_base.value[j]);
    rt::Info(name + ": order of the drift, " + std::to_string(half) + " -> " +
                 std::to_string(base) + " points (no gate)",
             "rho " + rt::Fix(coarse_order[0]) + ", v " + rt::Fix(coarse_order[1]) + ", p " +
                 rt::Fix(coarse_order[2]));
  }

  // The uniform state is an exact fixed point of the difference equations.
  {
    const Drift d = MeasureDrift(radial::UniformParameters(), kCoarsePoints, 10.0 * final_time);
    rt::Check(d.value[0] == 0.0L && d.value[1] == 0.0L && d.value[2] == 0.0L,
              "uniform: no drift at all after " + std::to_string(d.steps) + " steps");
  }

  // Later times (no gate; documented limit of validity).  A run that ends in
  // a state that is not physical is reported by Run with an error, which is
  // printed here.
  const auto report_late = [&](const radial::Parameters& q, int points, double factor) {
    const std::string label = std::string(radial::ToString(q.equilibrium)) +
                              ": unperturbed run to " + rt::Fix(factor, 0) + " x 10800 s on " +
                              std::to_string(points) + " points";
    try {
      const Drift d = MeasureDrift(q, points, factor * final_time);
      rt::Info(label, Triple(d.value));
    } catch (const std::exception& error) {
      rt::Info(label, std::string("reported by Run: ") + error.what());
    }
  };
  for (const double factor : {8.0, 16.0}) report_late(radial::WindParameters(), half, factor);
  for (const double factor : {8.0, 16.0}) report_late(radial::StaticParameters(), half, factor);
  for (const double factor : {16.0, 32.0}) {
    report_late(radial::StaticParameters(), kCoarsePoints, factor);
  }

  return rt::Finish("amhd_reference.radial.equilibrium_drift");
}
