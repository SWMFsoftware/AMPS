// test_convergence.cpp -- order of convergence of the scheme on the
// closed-form sound pulse (test (b)).
//
// The uniform problem of the closed-form qualification is run with spacings
// of 0.1, 0.05 and 0.025 R_sun (776, 1551 and 3101 points) and compared with
// the exact solution.
//
// Gate: the observed order of the volume-weighted L1 error of each component
// lies in [3.5, 4.5] for both refinements.
//
// The pulse is three times continuously differentiable: its fourth derivative
// jumps at the edges of its support.  A fourth-order scheme loses accuracy
// there, in a few points next to each of the six edges of the exact response
// (the dispersed short waves of the jump), so the maximum error over all
// points falls more slowly than h^4 while the L1 error keeps the full order.
// Both are measured: the maximum error away from the edges (points further
// than kEdgeExclusion from each of the six) is gated to the same window, the
// maximum error over all points is reported.

#include <cmath>
#include <cstddef>
#include <string>

#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

namespace {

/// Number of grids of the ladder and their points (spacing 0.1, 0.05 and
/// 0.025 R_sun on the uniform domain of 77.5 R_sun).
constexpr int kLevels = 3;
constexpr int kPoints[kLevels] = {776, 1551, 3101};
/// Half-width of the neighbourhood of each edge that is left out of the
/// "away from the edges" maximum, in units of the pulse half-width w.
constexpr long double kEdgeExclusion = 0.4L;

/// Largest pointwise error of a component over the points that are further
/// than kEdgeExclusion w from every edge.
long double MaxAwayFromEdges(const rt::ClosedFormResult& result, int component,
                             long double half_width_m) {
  long double worst = 0.0L;
  for (std::size_t k = 0; k < result.r_m.size(); ++k) {
    bool near_edge = false;
    for (const long double kink : result.kink_m) {
      near_edge = near_edge || std::fabs(result.r_m[k] - kink) < kEdgeExclusion * half_width_m;
    }
    if (!near_edge) worst = std::fmax(worst, result.pointwise_error[component][k]);
  }
  return worst;
}

}  // namespace

int main() {
  const long double w = radial::UniformParameters().pulse_half_width_m;
  rt::ClosedFormResult result[kLevels];
  long double away[kLevels][rt::kComponents];
  for (int level = 0; level < kLevels; ++level) {
    result[level] = rt::MeasureClosedForm(kPoints[level], rt::kClosedFormAmplitude,
                                          radial::kProductionCourantNumber);
    for (int j = 0; j < rt::kComponents; ++j) {
      away[level][j] = MaxAwayFromEdges(result[level], j, w);
    }
    const rt::ClosedFormResult& r = result[level];
    rt::Info(std::to_string(r.points) + " points, " + std::to_string(r.steps) + " steps, " +
                 rt::Fix(r.seconds, 2) + " s",
             "L1 error d_rho " + rt::Sci(r.l1_error[0]) + ", d_v " + rt::Sci(r.l1_error[1]) +
                 ", d_p " + rt::Sci(r.l1_error[2]) + "; max error d_rho " +
                 rt::Sci(r.max_error[0]) + ", d_v " + rt::Sci(r.max_error[1]) + ", d_p " +
                 rt::Sci(r.max_error[2]) + "; max away from the edges d_rho " +
                 rt::Sci(away[level][0]) + ", d_v " + rt::Sci(away[level][1]) + ", d_p " +
                 rt::Sci(away[level][2]));
  }

  for (int level = 1; level < kLevels; ++level) {
    const std::string step =
        std::to_string(kPoints[level - 1]) + " -> " + std::to_string(kPoints[level]) + " points";
    for (int j = 0; j < rt::kComponents; ++j) {
      rt::CheckBetween(std::string("order of the L1 error of ") + rt::kComponentName[j] + ", " +
                           step,
                       std::log2(result[level - 1].l1_error[j] / result[level].l1_error[j]),
                       rt::kOrderLow, rt::kOrderHigh);
    }
    for (int j = 0; j < rt::kComponents; ++j) {
      rt::CheckBetween(std::string("order of the max error of ") + rt::kComponentName[j] +
                           " away from the edges, " + step,
                       std::log2(away[level - 1][j] / away[level][j]), rt::kOrderLow,
                       rt::kOrderHigh);
    }
    std::string all;
    for (int j = 0; j < rt::kComponents; ++j) {
      all += std::string(j > 0 ? ", " : "") + rt::kComponentName[j] + " " +
             rt::Fix(std::log2(result[level - 1].max_error[j] / result[level].max_error[j]));
    }
    rt::Info("order of the max error over all points (limited by the edges, no gate), " + step,
             all);
  }

  return rt::Finish("amhd_reference.radial.convergence");
}
