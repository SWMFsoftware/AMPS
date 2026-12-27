// test_quadrature.cpp -- accuracy of the cell means of the smeared field.
//
// Meshes of the specification: radial faces logarithmic from 2.5 to 50 R_sun,
// theta faces uniform on [0, pi/2]; 512 x 128 and 1024 x 256 cells; times 0,
// 1800 and 3600 s.  Cells cut by a layer are part of every comparison.
//
//   A. Convergence table: error of the tensor Gauss-Legendre rule of order
//      n = 2..16 against order 24, largest over all cells of a set of whole
//      mesh columns and over the nine components, in units of the local
//      scale.  The orders of the error-controlled rule are read off this
//      table; the test fails if the default lower order does not sit at
//      least a factor 10 below the 1e-12 gate.
//   B. Gate: on both whole meshes at the three times the two independent
//      rules of the package (default orders) agree to 1e-12 of the local
//      scale in every cell and every component; no cell needs subdivision.
//      The returned means are also compared, over whole meshes, with the
//      fixed rule of order 16 (512 x 128: three times; 1024 x 256: 1800 s).
//   C. Independent quadrature: on a set of whole columns the means of the
//      package are compared with a tensor rule of order 16 written here,
//      which integrates the public point function (double) with its own
//      nodes and its own cell volume                              (<= 1e-12)
//   D. Far upstream the means equal the closed-form means of the wind.
//   E. Error control: a deliberately poor pair of orders is repaired by
//      subdivision or refused; mesh checks; refusals.

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference_manufactured/cell_means.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Gate of the specification: error of a mean / local scale.
constexpr LD kMeanGate = 1.0e-12L;
// The lower order of the error-controlled rule must leave this margin.
constexpr LD kOrderMargin = 10.0L;
// Reference order of the convergence table and order of the independent rule.
constexpr int kTableReferenceOrder = 24;
constexpr int kIndependentOrder = 16;

void Keep(LD* worst, LD value) {
  if (!(value <= *worst)) *worst = value;
}

// |a - b| in units of the local scale; 0 for equal values, infinity for x/0.
LD Normalized(LD a, LD b, LD scale) {
  if (a == b) return 0.0L;
  if (scale == 0.0L) return HUGE_VALL;
  return std::fabs(a - b) / scale;
}

// Local scale of the specification: the largest absolute value of the three
// sharp states of each component at the cell centre.
void CentreScale(const Parameters& p, const FrontData& centre_front, double r_centre, LD* scale) {
  const Primitive wind = WindState(p, r_centre);
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    scale[k] = std::fmax(std::fabs(static_cast<LD>(wind[k])),
                         std::fmax(std::fabs(static_cast<LD>(centre_front.downstream[k])),
                                   std::fabs(static_cast<LD>(centre_front.ejecta[k]))));
  }
}

// Gauss-Legendre nodes and weights on [-1, 1], written for this test
// (bisection on the sign of P_n between the roots of P_{n-1}, which interlace
// those of P_n, then the weight formula 2 (1 - x^2) / (n P_{n-1}(x))^2).
struct TestRule {
  std::vector<LD> x, w;
};
LD LegendreP(int n, LD x) {
  LD p0 = 1.0L, p1 = x;
  if (n == 0) return p0;
  for (int k = 1; k < n; ++k) {
    const LD p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1);
    p0 = p1;
    p1 = p2;
  }
  return p1;
}
TestRule MakeTestRule(int n) {
  std::vector<LD> roots;  // of P_m, built up from m = 1
  for (int m = 1; m <= n; ++m) {
    std::vector<LD> next(static_cast<std::size_t>(m));
    for (int i = 0; i < m; ++i) {
      LD lo = i == 0 ? -1.0L : roots[static_cast<std::size_t>(i - 1)];
      LD hi = i == m - 1 ? 1.0L : roots[static_cast<std::size_t>(i)];
      const bool lo_negative = LegendreP(m, lo) < 0.0L;
      for (int it = 0; it < 200; ++it) {
        const LD mid = 0.5L * (lo + hi);
        if (!(mid > lo && mid < hi)) break;
        if ((LegendreP(m, mid) < 0.0L) == lo_negative) lo = mid;
        else hi = mid;
      }
      next[static_cast<std::size_t>(i)] = 0.5L * (lo + hi);
    }
    roots = next;
  }
  TestRule rule;
  rule.x = roots;
  for (LD x : roots) {
    const LD pm = LegendreP(n - 1, x);
    rule.w.push_back(2.0L * (1.0L - x * x) / (n * n * pm * pm));
  }
  return rule;
}

// Mean of the nine components over one cell by the test's own tensor rule:
// public point function, own nodes, own volume (the sum of the weights
// r^2 sin theta).  fronts[m] are the front data of the angular nodes.
void IndependentMean(const Parameters& p, double h, const TestRule& rule, double a, double b,
                     const std::vector<double>& theta_nodes,
                     const std::vector<LD>& theta_weights, const std::vector<FrontData>& fronts,
                     LD* mean) {
  LD volume = 0.0L;
  for (std::size_t k = 0; k < kComponentCount; ++k) mean[k] = 0.0L;
  const LD half = 0.5L * (static_cast<LD>(b) - a), mid = 0.5L * (static_cast<LD>(a) + b);
  for (std::size_t l = 0; l < rule.x.size(); ++l) {
    const double r = static_cast<double>(mid + half * rule.x[l]);
    const LD wr = half * rule.w[l] * static_cast<LD>(r) * r;
    for (std::size_t m = 0; m < theta_nodes.size(); ++m) {
      const Primitive q = SmearedField(p, h, r, theta_nodes[m], fronts[m]);
      const LD w = wr * theta_weights[m];
      volume += w;
      for (std::size_t k = 0; k < kComponentCount; ++k) mean[k] += w * q[k];
    }
  }
  for (std::size_t k = 0; k < kComponentCount; ++k) mean[k] /= volume;
}

// True if the surface r = fraction * r_s(theta, t) passes through the cell
// (r_s decreases monotonically with theta on [0, pi/2]).
bool CutBy(const Parameters& p, double fraction, double a, double b, double t1, double t2,
           double time_s) {
  const double r_hi = fraction * FrontRadius(p, t1, time_s);
  const double r_lo = fraction * FrontRadius(p, t2, time_s);
  return r_lo <= b && r_hi >= a;
}

struct MeshCase {
  std::size_t n_r, n_theta;
  std::size_t column_stride;  // columns used by the table and the independent rule
};

}  // namespace

int main() {
  const Parameters p;
  const MeshCase meshes[] = {{512, 128, 16}, {1024, 256, 32}};
  const double times[] = {0.0, 1800.0, 3600.0};
  const QuadratureControl defaults;

  // ---- A. convergence table ---------------------------------------------------
  const int orders[] = {2, 3, 4, 5, 6, 7, 8, 10, 12, 16};
  const int n_orders = static_cast<int>(sizeof(orders) / sizeof(orders[0]));
  std::vector<LD> table_worst(static_cast<std::size_t>(n_orders), 0.0L);
  std::printf("INFO convergence table: max over cells and components of |mean_n - mean_%d| / "
              "local scale\n",
              kTableReferenceOrder);
  std::printf("INFO %-22s", "mesh, time [s], cells");
  for (int n : orders) std::printf(" %9s", mt::Text("n=%d", n).c_str());
  std::printf("\n");
  for (const MeshCase& mesh : meshes) {
    const std::vector<double> radial = mt::StandardRadialFaces(mesh.n_r);
    const std::vector<double> theta = mt::StandardThetaFaces(mesh.n_theta);
    for (double t : times) {
      std::vector<LD> row(static_cast<std::size_t>(n_orders), 0.0L);
      long cells = 0, cut_cells = 0;
      // Every column_stride-th column and the last (equatorial) column.
      std::vector<std::size_t> columns;
      for (std::size_t j = 0; j < mesh.n_theta; j += mesh.column_stride) columns.push_back(j);
      columns.push_back(mesh.n_theta - 1);
      for (std::size_t j : columns) {
        const std::vector<double> column = {theta[j], theta[j + 1]};
        const MeshCellMeans reference =
            ComputeMeshCellMeansFixedOrder(p, radial, column, t, kTableReferenceOrder);
        const FrontData centre = ComputeFrontData(p, 0.5 * (theta[j] + theta[j + 1]), t);
        std::vector<MeshCellMeans> low;
        for (int n : orders) {
          low.push_back(ComputeMeshCellMeansFixedOrder(p, radial, column, t, n));
        }
        for (std::size_t i = 0; i < mesh.n_r; ++i) {
          LD scale[kComponentCount];
          CentreScale(p, centre, 0.5 * (radial[i] + radial[i + 1]), scale);
          ++cells;
          if (CutBy(p, 1.0, radial[i], radial[i + 1], theta[j], theta[j + 1], t) ||
              CutBy(p, p.f_c, radial[i], radial[i + 1], theta[j], theta[j + 1], t)) {
            ++cut_cells;
          }
          for (int o = 0; o < n_orders; ++o) {
            for (std::size_t k = 0; k < kComponentCount; ++k) {
              Keep(&row[static_cast<std::size_t>(o)],
                   Normalized(low[static_cast<std::size_t>(o)].mean[k][i], reference.mean[k][i],
                              scale[k]));
            }
          }
        }
      }
      std::printf("INFO %-22s",
                  mt::Text("%zux%zu %4.0f %ld/%ld", mesh.n_r, mesh.n_theta, t, cells, cut_cells)
                      .c_str());
      for (int o = 0; o < n_orders; ++o) {
        std::printf(" %9.2Le", row[static_cast<std::size_t>(o)]);
        Keep(&table_worst[static_cast<std::size_t>(o)], row[static_cast<std::size_t>(o)]);
      }
      std::printf("\n");
    }
  }
  std::printf("INFO %-22s", "worst");
  for (int o = 0; o < n_orders; ++o) std::printf(" %9.2Le", table_worst[static_cast<std::size_t>(o)]);
  std::printf("\n");
  mt::Info("(cells: cells in the sampled columns / of these cut by the front or the contact)");
  {
    // The defaults must be supported by the table.
    LD low_error = HUGE_VALL, high_error = HUGE_VALL;
    int first_below_gate = 0;
    for (int o = 0; o < n_orders; ++o) {
      if (orders[o] == defaults.order_low) low_error = table_worst[static_cast<std::size_t>(o)];
      if (orders[o] == defaults.order_high) high_error = table_worst[static_cast<std::size_t>(o)];
      if (first_below_gate == 0 && table_worst[static_cast<std::size_t>(o)] <= kMeanGate) {
        first_below_gate = orders[o];
      }
    }
    mt::Info(mt::Text("first tabulated order at or below the 1e-12 gate: %d; default orders of "
                      "the error-controlled rule: %d (lower) and %d (higher)",
                      first_below_gate, defaults.order_low, defaults.order_high));
    mt::CheckLE(mt::Text("table.default_lower_order_%d_has_margin_10", defaults.order_low),
                low_error * kOrderMargin, kMeanGate, "table error of the default lower order x 10");
    mt::CheckLE(mt::Text("table.default_higher_order_%d", defaults.order_high), high_error,
                kMeanGate * 1.0e-3L, "table error of the default higher order");
    mt::CheckLE("table.reference_order_converged_16_vs_24",
                table_worst[static_cast<std::size_t>(n_orders - 1)], kMeanGate * 1.0e-3L);
  }
  mt::Info(mt::Text("elapsed after part A: %.1f s", mt::Elapsed_s()));

  // ---- B. the gate on whole meshes, C. independent rule on whole columns ------
  const TestRule test_rule = MakeTestRule(kIndependentOrder);
  {
    // The test rule integrates polynomials of degree 2n - 1 exactly.
    LD sum_w = 0.0L, sum_x30 = 0.0L;
    for (std::size_t i = 0; i < test_rule.x.size(); ++i) {
      sum_w += test_rule.w[i];
      sum_x30 += test_rule.w[i] * std::pow(test_rule.x[i], 30);
    }
    mt::CheckLE("independent_rule.sum_of_weights", std::fabs(sum_w - 2.0L), 1.0e-17L);
    mt::CheckLE("independent_rule.integral_x30", std::fabs(sum_x30 - 2.0L / 31.0L), 1.0e-17L);
  }
  for (const MeshCase& mesh : meshes) {
    const std::vector<double> radial = mt::StandardRadialFaces(mesh.n_r);
    const std::vector<double> theta = mt::StandardThetaFaces(mesh.n_theta);
    for (double t : times) {
      const std::string label = mt::Text("mesh_%zux%zu.t_%.0f", mesh.n_r, mesh.n_theta, t);
      const double start = mt::Elapsed_s();
      const MeshCellMeans means = ComputeMeshCellMeans(p, radial, theta, t);
      const double fill_time = mt::Elapsed_s() - start;

      // B. statistics of the two-rule difference, all cells and cut cells.
      long cut_front = 0, cut_contact = 0;
      LD worst_cut = 0.0L;
      bool admissible = true;
      for (std::size_t i = 0; i < mesh.n_r; ++i) {
        for (std::size_t j = 0; j < mesh.n_theta; ++j) {
          const std::size_t index = i * mesh.n_theta + j;
          const bool front = CutBy(p, 1.0, radial[i], radial[i + 1], theta[j], theta[j + 1], t);
          const bool contact =
              CutBy(p, p.f_c, radial[i], radial[i + 1], theta[j], theta[j + 1], t);
          if (front) ++cut_front;
          if (contact) ++cut_contact;
          if (front || contact) Keep(&worst_cut, means.normalized_error[index]);
          admissible = admissible && means.mean[kRho][index] > 0.0 &&
                       means.mean[kPressure][index] > 0.0 && means.mean[kVphi][index] == 0.0 &&
                       means.mean[kBphi][index] == 0.0 && means.mean[kTag][index] >= 0.0 &&
                       means.mean[kTag][index] <= 1.0;
        }
      }
      mt::Info(mt::Text("%s: %zu cells, %ld cut by the front, %ld by the contact; orders %d/%d; "
                        "%lld field evaluations, %lld jump solutions, %.1f s; worst cell index "
                        "%zu (i = %zu, j = %zu)",
                        label.c_str(), mesh.n_r * mesh.n_theta, cut_front, cut_contact,
                        means.order_low, means.order_high, means.evaluations,
                        means.jump_solutions, fill_time, means.worst_cell,
                        means.worst_cell / mesh.n_theta, means.worst_cell % mesh.n_theta));
      mt::CheckLE(label + ".two_rules_agree_all_cells", means.max_normalized_error, kMeanGate,
                  "whole meshes: |mean_high - mean_low| / local scale");
      mt::CheckLE(label + ".two_rules_agree_cut_cells", worst_cut, kMeanGate,
                  "cut cells: |mean_high - mean_low| / local scale");
      mt::Check(cut_front > 0 && cut_contact > 0, label + ".cut_cells_included",
                mt::Text("%ld front, %ld contact", cut_front, cut_contact));
      mt::Check(means.subdivided_cells == 0, label + ".no_cell_subdivided",
                mt::Text("%zu", means.subdivided_cells));
      mt::Check(admissible, label + ".means_admissible",
                "rho > 0, p > 0, v_phi = B_phi = 0 exactly, 0 <= C <= 1");
      mt::CheckLE(label + ".h_from_faces",
                  mt::RelErr(means.h, std::log(static_cast<LD>(mt::kOuterRadius_Rsun) /
                                               mt::kInnerRadius_Rsun) /
                                          mesh.n_r),
                  1.0e-15L);
      if (t == 0.0) {
        // Uniformity of the double faces in ln r, as the package tests it
        // (gate of the package: 1e-12 of h).
        LD worst_step = 0.0L;
        for (std::size_t i = 0; i < mesh.n_r; ++i) {
          Keep(&worst_step,
               std::fabs(std::log(static_cast<LD>(radial[i + 1]) / radial[i]) - means.h) /
                   means.h);
        }
        mt::CheckLE(label + ".faces_uniform_in_ln_r", worst_step, 1.0e-12L);
      }

      // B, second part: the returned means against the fixed rule of order
      // 16 of the package, every cell of the mesh.
      if (mesh.n_r == 512 || t == 1800.0) {
        const MeshCellMeans fixed =
            ComputeMeshCellMeansFixedOrder(p, radial, theta, t, kIndependentOrder);
        LD worst_all = 0.0L, worst_cut_cells = 0.0L;
        for (std::size_t j = 0; j < mesh.n_theta; ++j) {
          const FrontData centre = ComputeFrontData(p, 0.5 * (theta[j] + theta[j + 1]), t);
          for (std::size_t i = 0; i < mesh.n_r; ++i) {
            LD scale[kComponentCount];
            CentreScale(p, centre, 0.5 * (radial[i] + radial[i + 1]), scale);
            const std::size_t index = i * mesh.n_theta + j;
            const bool cut =
                CutBy(p, 1.0, radial[i], radial[i + 1], theta[j], theta[j + 1], t) ||
                CutBy(p, p.f_c, radial[i], radial[i + 1], theta[j], theta[j + 1], t);
            for (std::size_t k = 0; k < kComponentCount; ++k) {
              const LD e = Normalized(means.mean[k][index], fixed.mean[k][index], scale[k]);
              Keep(&worst_all, e);
              if (cut) Keep(&worst_cut_cells, e);
            }
          }
        }
        mt::CheckLE(label + ".adaptive_vs_fixed_order_16_all_cells", worst_all, kMeanGate,
                    "whole meshes: returned mean vs fixed order 16 / local scale");
        mt::CheckLE(label + ".adaptive_vs_fixed_order_16_cut_cells", worst_cut_cells, kMeanGate,
                    "cut cells: returned mean vs fixed order 16 / local scale");
      }

      // C. the independent rule on every column_stride-th column (512 mesh:
      // all three times; 1024 mesh: t = 1800 s) and on the last column.
      if (mesh.n_r == 512 || t == 1800.0) {
        LD worst_all = 0.0L, worst_cut_cells = 0.0L;
        long cells = 0, cut_cells = 0;
        std::vector<std::size_t> columns;
        for (std::size_t j = mesh.column_stride / 2; j < mesh.n_theta; j += mesh.column_stride) {
          columns.push_back(j);
        }
        columns.push_back(0);
        columns.push_back(mesh.n_theta - 1);
        for (std::size_t j : columns) {
          const LD half = 0.5L * (static_cast<LD>(theta[j + 1]) - theta[j]);
          const LD mid = 0.5L * (static_cast<LD>(theta[j]) + theta[j + 1]);
          std::vector<double> nodes;
          std::vector<LD> weights;
          std::vector<FrontData> fronts;
          for (std::size_t m = 0; m < test_rule.x.size(); ++m) {
            nodes.push_back(static_cast<double>(mid + half * test_rule.x[m]));
            weights.push_back(half * test_rule.w[m] * std::sin(static_cast<LD>(nodes.back())));
            fronts.push_back(ComputeFrontData(p, nodes.back(), t));
          }
          const FrontData centre = ComputeFrontData(p, 0.5 * (theta[j] + theta[j + 1]), t);
          for (std::size_t i = 0; i < mesh.n_r; ++i) {
            LD own[kComponentCount], scale[kComponentCount];
            IndependentMean(p, means.h, test_rule, radial[i], radial[i + 1], nodes, weights,
                            fronts, own);
            CentreScale(p, centre, 0.5 * (radial[i] + radial[i + 1]), scale);
            const bool cut =
                CutBy(p, 1.0, radial[i], radial[i + 1], theta[j], theta[j + 1], t) ||
                CutBy(p, p.f_c, radial[i], radial[i + 1], theta[j], theta[j + 1], t);
            ++cells;
            if (cut) ++cut_cells;
            for (std::size_t k = 0; k < kComponentCount; ++k) {
              const LD e = Normalized(means.mean[k][i * mesh.n_theta + j], own[k], scale[k]);
              Keep(&worst_all, e);
              if (cut) Keep(&worst_cut_cells, e);
            }
          }
        }
        mt::Info(mt::Text("%s: independent order-%d rule on %zu columns, %ld cells (%ld cut)",
                          label.c_str(), kIndependentOrder, columns.size(), cells, cut_cells));
        mt::CheckLE(label + ".independent_rule_all_cells", worst_all, kMeanGate,
                    "package mean vs independent rule / local scale");
        mt::CheckLE(label + ".independent_rule_cut_cells", worst_cut_cells, kMeanGate,
                    "package mean vs independent rule / local scale (cut cells)");
      }

      // D. far upstream: closed-form means of the wind over a cell,
      //   <rho> = 3 rho0 r0^2 (b - a)/(b^3 - a^3),  <B_r> likewise with B0,
      //   <p>   = 3 p0 r0^3 ln(b/a)/(b^3 - a^3),    <v_r> = u0.
      if (t == 0.0) {
        const LD r0 = WindReferenceRadius_m(p);
        const LD p0 = WindReferencePressure_Pa(p), B0 = WindReferenceField_T(p);
        // Cells whose inner face lies 40 cells outside the apex of the front.
        const double far = FrontRadius(p, 0.0, t) * std::exp(40.0 * means.h);
        LD worst = 0.0L;
        long cells = 0;
        bool zeros = true;
        for (std::size_t i = 0; i < mesh.n_r; ++i) {
          if (radial[i] < far) continue;
          const LD a = radial[i], b = radial[i + 1];
          const LD cube = (b - a) * (a * a + a * b + b * b);  // b^3 - a^3
          const LD rho = 3.0L * p.rho0_kg_m3 * r0 * r0 * (b - a) / cube;
          const LD pressure = 3.0L * p0 * r0 * r0 * r0 * std::log(b / a) / cube;
          const LD field = 3.0L * B0 * r0 * r0 * (b - a) / cube;
          for (std::size_t j = 0; j < mesh.n_theta; ++j) {
            const std::size_t index = i * mesh.n_theta + j;
            ++cells;
            Keep(&worst, mt::RelErr(means.mean[kRho][index], rho));
            Keep(&worst, mt::RelErr(means.mean[kPressure][index], pressure));
            Keep(&worst, mt::RelErr(means.mean[kBr][index], field));
            Keep(&worst, mt::RelErr(means.mean[kVr][index], p.u0_m_s));
            zeros = zeros && means.mean[kVtheta][index] == 0.0 &&
                    means.mean[kBtheta][index] == 0.0 && means.mean[kTag][index] == 0.0;
          }
        }
        mt::CheckLE(label + ".far_upstream_closed_form_means", worst, kMeanGate,
                    "far-upstream means vs closed forms (relative)");
        mt::Check(zeros && cells > 0, label + ".far_upstream_exact_zeros",
                  mt::Text("v_theta = B_theta = C = 0 exactly in %ld cells", cells));
      }
    }
  }
  mt::Info(mt::Text("elapsed after parts B-D: %.1f s", mt::Elapsed_s()));

  // ---- E. error control and refusals --------------------------------------------
  {
    const std::vector<double> radial = mt::StandardRadialFaces(512);
    const double h = LogarithmicStep(radial);
    const double t = 1800.0, theta_lo = 0.6, theta_hi = 0.6 + mt::kHalfPi / 128.0;
    // The radial cell that contains the front at the cell's mid colatitude.
    const double rs = FrontRadius(p, 0.5 * (theta_lo + theta_hi), t);
    std::size_t i = 0;
    while (radial[i + 1] < rs) ++i;
    const CellMean good = ComputeCellMean(p, h, radial[i], radial[i + 1], theta_lo, theta_hi, t);
    mt::Check(good.leaves == 1, "control.default_orders_accept_cut_cell_at_once",
              mt::Text("leaves %d, estimate %.2e", good.leaves, good.max_normalized_error));

    // A poor pair (2, 3): refused without subdivision, repaired with it.
    QuadratureControl poor;
    poor.order_low = 2;
    poor.order_high = 3;
    poor.max_subdivision_depth = 0;
    MANU_EXPECT_THROW(
        ComputeCellMean(p, h, radial[i], radial[i + 1], theta_lo, theta_hi, t, poor),
        ErrorKind::kConvergenceFailure, "control.poor_orders_refused_without_subdivision");
    QuadratureControl medium;
    medium.order_low = 4;
    medium.order_high = 6;
    medium.max_subdivision_depth = 8;
    const CellMean repaired =
        ComputeCellMean(p, h, radial[i], radial[i + 1], theta_lo, theta_hi, t, medium);
    LD worst = 0.0L;
    for (std::size_t k = 0; k < kComponentCount; ++k) {
      Keep(&worst, Normalized(repaired.mean[k], good.mean[k], good.scale[k]));
    }
    mt::Check(repaired.leaves > 1, "control.orders_4_6_subdivide_the_cut_cell",
              mt::Text("%d leaves, %lld evaluations", repaired.leaves, repaired.evaluations));
    mt::CheckLE("control.subdivided_mean_equals_default_mean", worst, kMeanGate);

    // A single cell agrees with the same cell of a mesh fill.
    const std::vector<double> column = {theta_lo, theta_hi};
    const MeshCellMeans strip = ComputeMeshCellMeans(p, radial, column, t);
    LD strip_error = 0.0L;
    for (std::size_t k = 0; k < kComponentCount; ++k) {
      Keep(&strip_error, Normalized(strip.mean[k][i], good.mean[k], good.scale[k]));
    }
    mt::CheckLE("control.single_cell_equals_mesh_cell", strip_error, 1.0e-15L);
    const Primitive fixed = ComputeCellMeanFixedOrder(p, h, radial[i], radial[i + 1], theta_lo,
                                                      theta_hi, t, defaults.order_high);
    LD fixed_error = 0.0L;
    for (std::size_t k = 0; k < kComponentCount; ++k) {
      Keep(&fixed_error, Normalized(fixed[k], good.mean[k], good.scale[k]));
    }
    mt::CheckLE("control.fixed_order_equals_higher_rule", fixed_error, 1.0e-15L);

    // Mesh checks.
    std::vector<double> bent = radial;
    bent[100] *= 1.0 + 1.0e-10;
    MANU_EXPECT_THROW(LogarithmicStep(bent), ErrorKind::kInvalidInput,
                      "mesh.non_logarithmic_faces_refused");
    const std::vector<double> uniform = mt::UniformFaces(radial.front(), radial.back(), 64);
    MANU_EXPECT_THROW(ComputeMeshCellMeans(p, uniform, column, t), ErrorKind::kInvalidInput,
                      "mesh.uniform_radial_faces_refused");
    std::vector<double> unsorted = radial;
    unsorted[7] = unsorted[5];
    MANU_EXPECT_THROW(LogarithmicStep(unsorted), ErrorKind::kInvalidInput,
                      "mesh.unsorted_faces_refused");
    MANU_EXPECT_THROW(ComputeMeshCellMeans(p, radial, {0.3, 0.2}, t), ErrorKind::kInvalidInput,
                      "mesh.unsorted_theta_faces_refused");
    MANU_EXPECT_THROW(ComputeCellMean(p, h, radial[1], radial[0], 0.1, 0.2, t),
                      ErrorKind::kInvalidInput, "cell.inverted_radii_refused");
    MANU_EXPECT_THROW(ComputeCellMean(p, h, radial[0], radial[1], -0.1, 0.2, t),
                      ErrorKind::kInvalidInput, "cell.negative_theta_refused");
    QuadratureControl bad;
    bad.order_low = 12;
    bad.order_high = 8;
    MANU_EXPECT_THROW(ComputeCellMean(p, h, radial[0], radial[1], 0.1, 0.2, t, bad),
                      ErrorKind::kInvalidInput, "control.order_low_above_high_refused");
    MANU_EXPECT_THROW(ComputeCellMeanFixedOrder(p, h, radial[0], radial[1], 0.1, 0.2, t, 65),
                      ErrorKind::kInvalidInput, "control.order_65_refused");

    // Classification of the cell centres agrees with the point classifier.
    const std::vector<double> theta = mt::StandardThetaFaces(128);
    const std::vector<Region> regions = ClassifyMeshCellCentres(p, radial, theta, t);
    long count[4] = {0, 0, 0, 0};
    bool consistent = regions.size() == 512 * 128;
    for (std::size_t ir = 0; ir < 512; ++ir) {
      for (std::size_t j = 0; j < 128; ++j) {
        const Region region = regions[ir * 128 + j];
        ++count[static_cast<int>(region)];
        if ((ir * 131 + j) % 97 == 0) {
          consistent = consistent &&
                       region == ClassifyPoint(p, 0.5 * (radial[ir] + radial[ir + 1]),
                                               0.5 * (theta[j] + theta[j + 1]), t);
        }
      }
    }
    mt::Check(consistent && count[1] > 0 && count[2] > 0 && count[3] > 0,
              "classification.cell_centres",
              mt::Text("512x128 at t = 1800 s: %ld upstream, %ld sheath, %ld ejecta", count[1],
                       count[2], count[3]));
  }

  return mt::Finish("manufactured.quadrature");
}
