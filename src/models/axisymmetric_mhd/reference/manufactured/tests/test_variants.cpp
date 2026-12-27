// test_variants.cpp -- the three constructed variants produce finite,
// admissible fields (rho > 0, p > 0).
//
//   (i)   f_c = 0.97: the contact a few cells behind the front.
//   (ii)  R0 = 45 R_sun at t = 0: the front a few cells inside the outer
//         boundary of the 512 mesh.
//   (iii) kappa = 8: the folded front.  Sign changes of G_s along radial rays
//         are counted; some rays cross the front three times.  The range of
//         colatitudes where this happens at t = 1800 s is reported, from the
//         counts and, independently, from the turning points of the
//         parametric form of the surface.
//
// The folded variant has two possible jump frames (JumpNormalRule).  The
// test measures that the frame of the sheared surface itself admits NO fast
// shock on part of the kappa = 8 front (the package refuses it), shows the
// default frame at kappa = 8, and the sheared frame at kappa = 6, where it
// exists everywhere and the front still folds.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference/planar_jump.hpp"
#include "amps_mhd_reference_manufactured/cell_means.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Gate of the cell means (specification): two-rule difference / local scale.
constexpr double kMeanGate = 1.0e-12;
constexpr double kPi = 2.0 * mt::kHalfPi;

double LogStep(std::size_t n_r) {
  return std::log(mt::kOuterRadius_Rsun / mt::kInnerRadius_Rsun) / static_cast<double>(n_r);
}

// Fills a standard mesh and checks that every mean is finite and admissible.
MeshCellMeans FillAndCheck(const Parameters& p, std::size_t n_r, std::size_t n_theta, double t,
                           const std::string& label) {
  const std::vector<double> radial = mt::StandardRadialFaces(n_r);
  const std::vector<double> theta = mt::StandardThetaFaces(n_theta);
  const double start = mt::Elapsed_s();
  const MeshCellMeans m = ComputeMeshCellMeans(p, radial, theta, t);
  const double seconds = mt::Elapsed_s() - start;
  bool finite = true, positive = true, tag = true, zeros = true;
  double min_rho = HUGE_VAL, min_p = HUGE_VAL, max_tag = 0.0, min_tag = 1.0;
  const std::size_t cells = n_r * n_theta;
  for (std::size_t c = 0; c < cells; ++c) {
    for (std::size_t k = 0; k < kComponentCount; ++k) finite = finite && std::isfinite(m.mean[k][c]);
    positive = positive && m.mean[kRho][c] > 0.0 && m.mean[kPressure][c] > 0.0;
    tag = tag && m.mean[kTag][c] >= 0.0 && m.mean[kTag][c] <= 1.0;
    zeros = zeros && m.mean[kVphi][c] == 0.0 && m.mean[kBphi][c] == 0.0;
    min_rho = std::min(min_rho, m.mean[kRho][c]);
    min_p = std::min(min_p, m.mean[kPressure][c]);
    max_tag = std::max(max_tag, m.mean[kTag][c]);
    min_tag = std::min(min_tag, m.mean[kTag][c]);
  }
  mt::Info(mt::Text("%s: %zu cells, min rho %.4e kg/m^3, min p %.4e Pa, tag %.3g .. %.3g, "
                    "%zu cells subdivided, %lld evaluations, %lld jump solutions, %.1f s",
                    label.c_str(), cells, min_rho, min_p, min_tag, max_tag, m.subdivided_cells,
                    m.evaluations, m.jump_solutions, seconds));
  mt::Check(finite, label + ".all_means_finite");
  mt::Check(positive, label + ".rho_p_positive",
            mt::Text("min rho %.4e, min p %.4e", min_rho, min_p));
  mt::Check(tag, label + ".tag_in_0_1");
  mt::Check(zeros, label + ".v_phi_B_phi_exactly_zero");
  mt::CheckLE(label + ".two_rules_agree", m.max_normalized_error, kMeanGate,
              "variants: |mean_high - mean_low| / local scale");
  return m;
}

// Number of sign changes of G_s along the radial ray of colatitude theta,
// sampled at n + 1 radii uniform in ln r over the standard radial range.
int CountFrontCrossings(const Parameters& p, double theta, double t, int n) {
  const double r_min = mt::kInnerRadius_Rsun * mt::kSolarRadius_m;
  const double span = std::log(mt::kOuterRadius_Rsun / mt::kInnerRadius_Rsun);
  int count = 0;
  bool previous = EvaluateFrontLevelSet(p, r_min, theta, t).G_m > 0.0;
  for (int i = 1; i <= n; ++i) {
    const double r = r_min * std::exp(span * i / n);
    const bool positive = EvaluateFrontLevelSet(p, r, theta, t).G_m > 0.0;
    if (positive != previous) ++count;
    previous = positive;
  }
  return count;
}

// Edges of the colatitude bands with three crossings, from the counts: a scan
// of n_rays rays on [0, pi/2] and bisection of every change of the count.
struct FoldScan {
  std::vector<double> edges;  // ascending
  int rays_one = 0, rays_three = 0, rays_other = 0;
  bool first_ray_three = false;
};
FoldScan ScanFold(const Parameters& p, double t, int n_rays) {
  // 4096 radial samples for the scan (8 per cell of the 512 mesh); 65536 for
  // the bisection, where two crossings about to merge must still be separated.
  const int scan_samples = 4096, bisection_samples = 65536;
  FoldScan out;
  std::vector<double> angle(static_cast<std::size_t>(n_rays));
  std::vector<int> count(static_cast<std::size_t>(n_rays));
  for (int k = 0; k < n_rays; ++k) {
    angle[static_cast<std::size_t>(k)] = mt::kHalfPi * (k + 0.5) / n_rays;
    const int c = CountFrontCrossings(p, angle[static_cast<std::size_t>(k)], t, scan_samples);
    count[static_cast<std::size_t>(k)] = c;
    if (c == 1) ++out.rays_one;
    else if (c == 3) ++out.rays_three;
    else ++out.rays_other;
  }
  out.first_ray_three = count[0] == 3;
  for (int k = 0; k + 1 < n_rays; ++k) {
    const std::size_t i = static_cast<std::size_t>(k);
    if (count[i] == count[i + 1]) continue;
    double lo = angle[i], hi = angle[i + 1];
    const int count_lo = count[i];
    for (int it = 0; it < 60 && hi - lo > 1.0e-10; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (CountFrontCrossings(p, mid, t, bisection_samples) == count_lo) lo = mid;
      else hi = mid;
    }
    out.edges.push_back(0.5 * (lo + hi));
  }
  return out;
}

// Edges of the fold from the parametric form of the surface.  The front is
// the curve theta' -> (r_s(theta'), Theta(theta')) with
//   Theta(theta') = theta' + kappa ln(r_s(theta', t)/r_ref).
// A ray theta = const crosses it once for every solution of Theta = theta;
// the number of solutions changes at the turning points dTheta/dtheta' = 0,
// i.e. 1 + kappa r_s'/r_s = 0 (the radial derivative of G_s vanishes on the
// surface).  Theta(theta' + pi) = Theta(theta') + pi: the edges are the
// values Theta(turning point) modulo pi.  Returned reduced to [0, pi).
std::vector<double> ParametricFoldEdges(const Parameters& p, double t) {
  const LD r_ref = FrontInitialRadius_m(p);
  const auto turning = [&](double theta_prime) {
    return 1.0L + static_cast<LD>(p.kappa) * FrontRadiusAngleDerivative(p, theta_prime, t) /
                      FrontRadius(p, theta_prime, t);
  };
  std::vector<double> edges;
  const int n = 4000;
  for (int k = 0; k < n; ++k) {
    double lo = -mt::kHalfPi + kPi * k / n, hi = -mt::kHalfPi + kPi * (k + 1) / n;
    const LD f_lo = turning(lo), f_hi = turning(hi);
    if ((f_lo < 0.0L) == (f_hi < 0.0L)) continue;
    for (int it = 0; it < 100; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (!(mid > lo && mid < hi)) break;
      if ((turning(mid) < 0.0L) == (f_lo < 0.0L)) lo = mid;
      else hi = mid;
    }
    const double root = 0.5 * (lo + hi);
    const LD theta =
        root + static_cast<LD>(p.kappa) * std::log(static_cast<LD>(FrontRadius(p, root, t)) / r_ref);
    edges.push_back(static_cast<double>(theta - kPi * std::floor(theta / kPi)));
  }
  std::sort(edges.begin(), edges.end());
  return edges;
}

// Smallest ratio u1/c_f1 over one period of the surface parameter when the
// jump frame is the geometric normal and normal speed of the SHEARED front
// (taken from the public level function at the front point), at time t.
struct LocalFrame {
  double min_ratio = HUGE_VAL;
  double theta_prime_at_min = 0.0;
  double time_at_min = 0.0;
  double subfast_fraction = 0.0;  // fraction of the samples with u1 < c_f1
};
LocalFrame MeasureShearedFrame(const Parameters& p) {
  LocalFrame out;
  const LD r_ref = FrontInitialRadius_m(p);
  const int n = 2000;
  long subfast = 0, total = 0;
  for (double t : {0.0, 1800.0, 3600.0}) {
    for (int k = 0; k < n; ++k) {
      const double theta_prime = -mt::kHalfPi + kPi * (k + 0.5) / n;
      const double r = FrontRadius(p, theta_prime, t);
      const double theta =
          static_cast<double>(theta_prime + static_cast<LD>(p.kappa) * std::log(r / r_ref));
      const LevelSetSample ls = EvaluateFrontLevelSet(p, r, theta, t);
      const Primitive wind = WindState(p, r);
      PlanarPrimitiveSI up;
      up.rho_kg_m3 = wind[kRho];
      up.p_Pa = wind[kPressure];
      up.v_m_s = {wind[kVr] * ls.normal_r, -wind[kVr] * ls.normal_theta, 0.0};
      up.Bt_T = {-wind[kBr] * ls.normal_theta, 0.0};
      const double cf = FastMagnetosonicSpeed(up, wind[kBr] * ls.normal_r, p.gamma, p.mu0_H_m);
      const double u1 = ls.normal_speed_m_s - wind[kVr] * ls.normal_r;
      ++total;
      if (u1 < cf) ++subfast;
      if (u1 / cf < out.min_ratio) {
        out.min_ratio = u1 / cf;
        out.theta_prime_at_min = theta_prime;
        out.time_at_min = t;
      }
    }
  }
  out.subfast_fraction = static_cast<double>(subfast) / static_cast<double>(total);
  return out;
}

// The folded-front checks shared by kappa = 8 (default frame) and kappa = 6
// (sheared frame).
void CheckFold(const Parameters& p, const std::string& label, double t) {
  const FoldScan scan = ScanFold(p, t, 1024);
  const std::vector<double> parametric = ParametricFoldEdges(p, t);
  mt::Info(mt::Text("%s at t = %.0f s: of 1024 rays on [0, pi/2], %d cross the front once, %d "
                    "three times, %d otherwise",
                    label.c_str(), t, scan.rays_one, scan.rays_three, scan.rays_other));
  mt::Check(scan.rays_three > 0, label + ".some_rays_cross_three_times",
            mt::Text("%d of 1024 rays", scan.rays_three));
  mt::Check(scan.rays_other == 0 && scan.rays_one > 0, label + ".every_ray_crosses_1_or_3_times");
  // Every edge found by counting is a turning-point value of the parametric
  // form (modulo pi).
  double worst = 0.0;
  for (double edge : scan.edges) {
    double nearest = HUGE_VAL;
    for (double e : parametric) {
      for (double shift : {-kPi, 0.0, kPi}) nearest = std::min(nearest, std::fabs(edge - e - shift));
    }
    worst = std::max(worst, nearest);
  }
  mt::CheckLE(label + ".count_edges_match_parametric_turning_points", worst, 1.0e-6,
              "fold edges: counting vs parametric [rad]");
  // Report the bands with three crossings on [0, pi/2].
  std::vector<double> bounds;
  if (scan.first_ray_three) bounds.push_back(0.0);
  for (double e : scan.edges) bounds.push_back(e);
  if (bounds.size() % 2 == 1) bounds.push_back(mt::kHalfPi);
  for (std::size_t b = 0; b + 1 < bounds.size(); b += 2) {
    mt::Info(mt::Text("%s at t = %.0f s: three crossings for theta in [%.7f, %.7f] rad = "
                      "[%.4f, %.4f] deg",
                      label.c_str(), t, bounds[b], bounds[b + 1], bounds[b] * 90.0 / mt::kHalfPi,
                      bounds[b + 1] * 90.0 / mt::kHalfPi));
  }
  std::string list;
  for (double e : parametric) list += mt::Text(" %.9f", e);
  mt::Info(mt::Text("%s at t = %.0f s: parametric turning-point colatitudes modulo pi [rad]:%s",
                    label.c_str(), t, list.c_str()));
  // The rays through the cell centres of the 512 x 128 mesh.
  int three = 0, other = 0;
  for (int j = 0; j < 128; ++j) {
    const int c = CountFrontCrossings(p, mt::kHalfPi * (j + 0.5) / 128, t, 8192);
    if (c == 3) ++three;
    else if (c != 1) ++other;
  }
  mt::Check(three > 0 && other == 0, label + ".mesh_rays_512x128",
            mt::Text("%d of 128 cell-centre rays cross three times", three));
}

}  // namespace

int main() {
  // ---- (i) the contact a few cells behind the front ---------------------------
  {
    Parameters p;
    p.f_c = 0.97;
    for (std::size_t n_r : {std::size_t{512}, std::size_t{1024}}) {
      const double h = LogStep(n_r);
      // Along a ray the surfaces are ln(1/f_c)/h cells apart, at every angle
      // and time.
      mt::Info(mt::Text("(i) f_c = 0.97 on the %zu mesh: contact %.3f cells = %.3f front "
                        "half-widths behind the front",
                        n_r, std::log(1.0 / p.f_c) / h, std::log(1.0 / p.f_c) / (p.n_w * h)));
    }
    for (double t : {0.0, 1800.0, 3600.0}) {
      FillAndCheck(p, 512, 128, t, mt::Text("i.f_c_0.97.mesh_512x128.t_%.0f", t));
    }
    FillAndCheck(p, 1024, 256, 1800.0, "i.f_c_0.97.mesh_1024x256.t_1800");
    // The two layers overlap: weights on the surfaces.
    const double h = LogStep(512);
    const FrontData front = ComputeFrontData(p, 0.7, 1800.0);
    const SmearedSample on_front = EvaluateSmearedField(p, h, front.radius_m, 0.7, front);
    const SmearedSample on_contact =
        EvaluateSmearedField(p, h, p.f_c * front.radius_m, 0.7, front);
    mt::Info(mt::Text("(i) overlap on the 512 mesh (theta = 0.7, t = 1800 s): contact weight on "
                      "the front %.4e, front weight on the contact %.6f",
                      on_front.contact_weight, on_contact.front_weight));
  }

  // ---- (ii) the front close to the outer boundary -------------------------------
  {
    Parameters p;
    p.R0_Rsun = 45.0;
    const double h = LogStep(512);
    const double r_max = mt::kOuterRadius_Rsun * mt::kSolarRadius_m;
    const double apex = FrontRadius(p, 0.0, 0.0), equator = FrontRadius(p, mt::kHalfPi, 0.0);
    mt::Info(mt::Text("(ii) R0 = 45 R_sun, t = 0, 512 mesh: the front is %.2f cells (%.2f "
                      "half-widths) inside the outer boundary at theta = 0 and %.2f cells at "
                      "theta = pi/2",
                      std::log(r_max / apex) / h, std::log(r_max / apex) / (p.n_w * h),
                      std::log(r_max / equator) / h));
    mt::Check(apex < r_max && p.f_c * equator > mt::kInnerRadius_Rsun * mt::kSolarRadius_m,
              "ii.R0_45.surfaces_inside_the_mesh",
              mt::Text("front %.3f .. %.3f R_sun, contact down to %.3f R_sun",
                       equator / mt::kSolarRadius_m, apex / mt::kSolarRadius_m,
                       p.f_c * equator / mt::kSolarRadius_m));
    const MeshCellMeans m = FillAndCheck(p, 512, 128, 0.0, "ii.R0_45.mesh_512x128.t_0");
    // How much of the front layer reaches the outermost cells: deviation of
    // the mean density of the last radial row from the wind mean
    // 3 rho0 r0^2 (b - a)/(b^3 - a^3).
    const std::vector<double> radial = mt::StandardRadialFaces(512);
    const LD a = radial[511], b = radial[512], r0 = WindReferenceRadius_m(p);
    const LD wind_mean = 3.0L * p.rho0_kg_m3 * r0 * r0 * (b - a) / ((b - a) * (a * a + a * b + b * b));
    LD worst = 0.0L;
    for (std::size_t j = 0; j < 128; ++j) {
      worst = std::fmax(worst, mt::RelErr(m.mean[kRho][511 * 128 + j], wind_mean));
    }
    mt::Info(mt::Text("(ii) outermost radial row: largest relative excess of the mean density "
                      "over the wind %.3Le (the tail of the front layer)",
                      worst));
  }

  // ---- (iii) the folded front, kappa = 8 ----------------------------------------
  {
    Parameters p;
    p.kappa = 8.0;
    CheckFold(p, "iii.kappa_8", 1800.0);

    // The field with the default jump frame (states of the unsheared
    // construction at the same theta').
    const MeshCellMeans m = FillAndCheck(p, 512, 128, 1800.0, "iii.kappa_8.mesh_512x128.t_1800");
    mt::Info(mt::Text("(iii) state table: %d nodes, measured interpolation error %.3e of the "
                      "largest table value",
                      m.state_table_nodes, m.state_table_error));
    mt::CheckLE("iii.kappa_8.state_table_error", m.state_table_error, 1.0e-14);

    // Table against direct jump solutions: single cells (no table) along a
    // ray through the fold and one far from it.
    const std::vector<double> radial = mt::StandardRadialFaces(512);
    const std::vector<double> theta = mt::StandardThetaFaces(128);
    LD worst = 0.0L;
    int compared = 0, cut = 0;
    for (std::size_t j : {std::size_t{20}, std::size_t{64}}) {
      for (std::size_t i = 150; i < 330; i += 6) {
        const CellMean direct = ComputeCellMean(p, m.h, radial[i], radial[i + 1], theta[j],
                                                theta[j + 1], 1800.0);
        ++compared;
        const double tag = m.mean[kTag][i * 128 + j];
        if (tag > 1.0e-6 && tag < 1.0 - 1.0e-6) ++cut;
        for (std::size_t k = 0; k < kComponentCount; ++k) {
          const LD a = m.mean[k][i * 128 + j], b = direct.mean[k];
          if (a == b) continue;
          worst = std::fmax(worst, direct.scale[k] > 0.0 ? std::fabs(a - b) / direct.scale[k]
                                                         : static_cast<LD>(HUGE_VALL));
        }
      }
    }
    mt::Info(mt::Text("(iii) %d cells recomputed with direct jump solutions (%d inside the "
                      "contact layer)",
                      compared, cut));
    mt::CheckLE("iii.kappa_8.table_means_equal_direct_means", worst, kMeanGate,
                "sheared variant: table means vs direct means / local scale");

    // Point values at every 8th cell centre (direct jump solutions).
    long points = 0, good = 0;
    for (std::size_t i = 4; i < 512; i += 8) {
      for (std::size_t j = 4; j < 128; j += 8) {
        const Primitive q = SmearedField(p, m.h, 0.5 * (radial[i] + radial[i + 1]),
                                         0.5 * (theta[j] + theta[j + 1]), 1800.0);
        bool ok = q[kRho] > 0.0 && q[kPressure] > 0.0 && q[kVphi] == 0.0 && q[kBphi] == 0.0 &&
                  q[kTag] >= 0.0 && q[kTag] <= 1.0;
        for (std::size_t k = 0; k < kComponentCount; ++k) ok = ok && std::isfinite(q[k]);
        ++points;
        if (ok) ++good;
      }
    }
    mt::Check(good == points, "iii.kappa_8.point_values_admissible",
              mt::Text("%ld of %ld", good, points));

    // The other jump frame: local normal and normal speed of the sheared
    // front.  Measured: part of the kappa = 8 front is slower than the fast
    // speed relative to the wind, so no fast shock exists there.
    const LocalFrame frame = MeasureShearedFrame(p);
    mt::Info(mt::Text("(iii) kappa = 8, jump frame of the sheared front: smallest u1/c_f1 = "
                      "%.4f at theta' = %.4f rad, t = %.0f s; u1 < c_f1 on %.1f %% of the "
                      "surface parameter (t = 0, 1800, 3600 s)",
                      frame.min_ratio, frame.theta_prime_at_min, frame.time_at_min,
                      100.0 * frame.subfast_fraction));
    Parameters literal = p;
    literal.jump_normal_rule = JumpNormalRule::kShearedFront;
    bool refused = false;
    std::string message = "no exception";
    try {
      ComputeFrontData(literal, frame.theta_prime_at_min, frame.time_at_min);
    } catch (const ReferenceError& e) {
      refused = true;
      message = std::string(ToString(e.kind())) + ": " + std::string(e.what()).substr(0, 120);
    }
    mt::Check(frame.min_ratio < 1.0 && refused,
              "iii.kappa_8.sheared_frame_has_no_fast_shock_and_is_refused",
              mt::Text("u1/c_f1 = %.4f; %s", frame.min_ratio, message.c_str()));
  }

  // ---- the two thresholds in kappa ---------------------------------------------
  {
    // Folding: dG_s/dr = 1 + kappa r_s'/r_s changes sign on the surface iff
    // kappa > sqrt(1 - A)/A (4.4721 for A = 0.2).
    const auto smallest_radial_derivative = [](double kappa) {
      Parameters p;
      p.kappa = kappa;
      double smallest = HUGE_VAL;
      for (int k = 0; k < 20000; ++k) {
        const double theta_prime = -mt::kHalfPi + kPi * (k + 0.5) / 20000;
        const double r = FrontRadius(p, theta_prime, 1800.0);
        const double theta = static_cast<double>(
            theta_prime + static_cast<LD>(kappa) * std::log(static_cast<LD>(r) /
                                                             FrontInitialRadius_m(p)));
        smallest = std::min(smallest, EvaluateFrontLevelSet(p, r, theta, 1800.0).dG_dr);
      }
      return smallest;
    };
    const Parameters defaults;
    const double threshold = std::sqrt(1.0 - defaults.A) / defaults.A;
    const double below = smallest_radial_derivative(0.999 * threshold);
    const double above = smallest_radial_derivative(1.001 * threshold);
    mt::Check(below > 0.0 && above < 0.0, "fold.threshold_kappa_is_sqrt_1_minus_A_over_A",
              mt::Text("kappa = %.5f: smallest dG_s/dr on the front %.3e at 0.999 kappa, %.3e at "
                       "1.001 kappa",
                       threshold, below, above));
    // Existence of the sheared jump frame as a function of kappa.
    std::string scan;
    for (double kappa : {4.5, 5.0, 5.5, 6.0, 6.25, 6.5, 7.0, 8.0}) {
      Parameters p;
      p.kappa = kappa;
      scan += mt::Text("  %.2f: %.4f", kappa, MeasureShearedFrame(p).min_ratio);
    }
    mt::Info("sheared jump frame, smallest u1/c_f1 over theta' at t = 0, 1800, 3600 s, by "
             "kappa:" + scan);
  }

  // ---- (iii, alternative) sheared jump frame at kappa = 6 -------------------------
  {
    Parameters p;
    p.kappa = 6.0;
    p.jump_normal_rule = JumpNormalRule::kShearedFront;
    const LocalFrame frame = MeasureShearedFrame(p);
    mt::Info(mt::Text("(iii-alt) kappa = 6, jump frame of the sheared front: smallest u1/c_f1 = "
                      "%.4f at theta' = %.4f rad, t = %.0f s",
                      frame.min_ratio, frame.theta_prime_at_min, frame.time_at_min));
    mt::Check(frame.min_ratio > 1.0, "iii_alt.kappa_6.sheared_frame_superfast_everywhere",
              mt::Text("smallest u1/c_f1 = %.4f", frame.min_ratio));
    CheckFold(p, "iii_alt.kappa_6", 1800.0);
    const MeshCellMeans m =
        FillAndCheck(p, 512, 128, 1800.0, "iii_alt.kappa_6_sheared_frame.mesh_512x128.t_1800");
    mt::Info(mt::Text("(iii-alt) state table: %d nodes, measured interpolation error %.3e",
                      m.state_table_nodes, m.state_table_error));
    mt::CheckLE("iii_alt.kappa_6.state_table_error", m.state_table_error, 1.0e-14);
  }

  return mt::Finish("manufactured.variants");
}
