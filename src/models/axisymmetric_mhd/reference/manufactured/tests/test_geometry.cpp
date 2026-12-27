// test_geometry.cpp -- geometry of the manufactured surfaces.
//
//   1. d r_s/d theta and d r_s/d t against 8th-order central differences of
//      the front radius                                        (relative 1e-8)
//   2. gradient, unit normal and normal speed of both level functions
//      against 8th-order central differences of the level function itself,
//      on and off the surfaces, for kappa = 0, 0.5 and 8       (1e-8)
//   3. for kappa = 0 the front and contact data (the exact tracker answers)
//      against the same differences and against the closed forms
//      n ~ e_r - (r_s'/r_s) e_theta, V_s = (d r_s/dt) n_r, V_c = f_c V_s
//   4. the normal speed is the time derivative of the position of the surface
//      along the (fixed) normal line through a surface point  (relative 1e-8)
//   5. at theta = 0 the normal is exactly radial.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>

#include "amps_mhd_reference_manufactured/surfaces.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Gate of the specification for analytic derivatives against differences.
constexpr LD kDifferenceGate = 1.0e-8L;

// 8th-order central difference of f at x with step h:
//   f' = [ 4/5 (f1 - f-1) - 1/5 (f2 - f-2) + 4/105 (f3 - f-3) - 1/280 (f4 - f-4) ] / h
// (truncation error h^8 f^(9)/630).
LD Derivative(const std::function<LD(LD)>& f, LD x, LD h) {
  const LD d1 = f(x + h) - f(x - h);
  const LD d2 = f(x + 2.0L * h) - f(x - 2.0L * h);
  const LD d3 = f(x + 3.0L * h) - f(x - 3.0L * h);
  const LD d4 = f(x + 4.0L * h) - f(x - 4.0L * h);
  return (0.8L * d1 - 0.2L * d2 + (4.0L / 105.0L) * d3 - (1.0L / 280.0L) * d4) / h;
}

// Steps of the differences: 1e-3 of the radius, 1e-3 rad, 5 s.  With
// double-rounded function values (1e-16 relative) the rounding error of the
// quotient is about 1e-12 and the truncation error far smaller.
constexpr LD kRadialStepFraction = 1.0e-3L;
constexpr LD kAngleStep_rad = 1.0e-3L;
constexpr LD kTimeStep_s = 5.0L;

using LevelSet = LevelSetSample (*)(const Parameters&, double, double, double);

struct Worst {
  LD dG_dr = 0.0L, dG_dtheta = 0.0L, dG_dt = 0.0L, normal = 0.0L, speed = 0.0L, distance = 0.0L;
  long points = 0;
};
void Keep(LD* worst, LD value) {
  if (!(value <= *worst)) *worst = value;
}

// Compares the analytic level-set sample at (r, theta, t) with differences of G.
void CompareWithDifferences(const Parameters& p, LevelSet level, double r, double theta, double t,
                            Worst* w) {
  const LevelSetSample s = level(p, r, theta, t);
  const LD gr = Derivative(
      [&](LD x) { return static_cast<LD>(level(p, static_cast<double>(x), theta, t).G_m); }, r,
      kRadialStepFraction * r);
  const LD gth = Derivative(
                     [&](LD x) {
                       return static_cast<LD>(level(p, r, static_cast<double>(x), t).G_m);
                     },
                     theta, kAngleStep_rad) /
                 r;
  const LD gt = Derivative(
      [&](LD x) { return static_cast<LD>(level(p, r, theta, static_cast<double>(x)).G_m); }, t,
      kTimeStep_s);
  const LD norm = std::sqrt(gr * gr + gth * gth);
  // The gradient components are compared in units of |grad G| (>= 1 or of
  // order 1 everywhere), the normal components absolutely (unit vector).
  Keep(&w->dG_dr, std::fabs(s.dG_dr - gr) / norm);
  Keep(&w->dG_dtheta, std::fabs(s.dG_dtheta_over_r - gth) / norm);
  Keep(&w->dG_dt, mt::RelErr(s.dG_dt_m_s, gt));
  Keep(&w->normal, std::fabs(s.normal_r - gr / norm));
  Keep(&w->normal, std::fabs(s.normal_theta - gth / norm));
  Keep(&w->speed, mt::RelErr(s.normal_speed_m_s, -gt / norm));
  Keep(&w->distance, mt::RelErr(s.distance_m, static_cast<LD>(s.G_m) / norm));
  ++w->points;
}

void ReportDifferences(const std::string& label, const Worst& w) {
  mt::Info(mt::Text("%s: %ld points", label.c_str(), w.points));
  mt::CheckLE(label + ".dG_dr", w.dG_dr, kDifferenceGate, "level-set gradient vs differences");
  mt::CheckLE(label + ".dG_dtheta_over_r", w.dG_dtheta, kDifferenceGate,
              "level-set gradient vs differences");
  mt::CheckLE(label + ".dG_dt", w.dG_dt, kDifferenceGate, "level-set dG/dt vs differences");
  mt::CheckLE(label + ".unit_normal", w.normal, kDifferenceGate, "unit normal vs differences");
  mt::CheckLE(label + ".normal_speed", w.speed, kDifferenceGate, "normal speed vs differences");
  mt::CheckLE(label + ".distance_is_G_over_gradient", w.distance, kDifferenceGate,
              "distance vs G/|grad G| from differences");
}

// Meridional-plane Cartesian point (varpi, z) of (r, theta) and back.
struct Cart {
  LD x, z;
};
Cart ToCart(LD r, LD theta) { return {r * std::sin(theta), r * std::cos(theta)}; }

// Arc length s along the straight line x0 + s n0 (n0 fixed, Cartesian) at
// which the level function vanishes at time t; Newton iteration with the
// analytic directional derivative grad G . n0.
LD CrossingAlongNormal(const Parameters& p, LevelSet level, const Cart& x0, const Cart& n0,
                       double t, LD s_start) {
  LD s = s_start;
  for (int it = 0; it < 60; ++it) {
    const Cart x{x0.x + s * n0.x, x0.z + s * n0.z};
    const LD r = std::sqrt(x.x * x.x + x.z * x.z);
    const LD theta = std::atan2(x.x, x.z);
    const LevelSetSample ls = level(p, static_cast<double>(r), static_cast<double>(theta), t);
    // e_r = (sin, cos), e_theta = (cos, -sin) in (varpi, z).
    const LD er_n = std::sin(theta) * n0.x + std::cos(theta) * n0.z;
    const LD eth_n = std::cos(theta) * n0.x - std::sin(theta) * n0.z;
    const LD slope = ls.dG_dr * er_n + ls.dG_dtheta_over_r * eth_n;
    const LD step = static_cast<LD>(ls.G_m) / slope;
    s -= step;
    if (std::fabs(step) <= 1.0e-15L * r) return s;
  }
  return std::nan("");
}

// Surface point with parameter theta' (fraction f of the front radius).
struct SurfacePoint {
  double r, theta;
};
SurfacePoint PointOnSurface(const Parameters& p, double fraction, double theta_prime, double t) {
  const LD r = static_cast<LD>(fraction) * FrontRadius(p, theta_prime, t);
  const LD r_ref = FrontInitialRadius_m(p);
  return {static_cast<double>(r),
          static_cast<double>(theta_prime + static_cast<LD>(p.kappa) * std::log(r / r_ref))};
}

}  // namespace

int main() {
  mt::Random random(20261220ULL);
  const double times[] = {0.0, 900.0, 1800.0, 2700.0, 3600.0};

  // ---- 1. derivatives of the front radius --------------------------------
  {
    const Parameters p;
    LD worst_angle = 0.0L, worst_time = 0.0L, worst_contact = 0.0L;
    for (double t : times) {
      for (int k = 0; k < 40; ++k) {
        // Away from 0 and pi/2, where d r_s/d theta vanishes and a relative
        // error has no meaning (theta = 0 is checked exactly below).
        const double theta = random.Uniform(0.05, mt::kHalfPi - 0.05);
        const LD d_angle = Derivative(
            [&](LD x) { return static_cast<LD>(FrontRadius(p, static_cast<double>(x), t)); },
            theta, kAngleStep_rad);
        const LD d_time = Derivative(
            [&](LD x) { return static_cast<LD>(FrontRadius(p, theta, static_cast<double>(x))); },
            t, kTimeStep_s);
        Keep(&worst_angle, mt::RelErr(FrontRadiusAngleDerivative(p, theta, t), d_angle));
        Keep(&worst_time, mt::RelErr(FrontRadiusTimeDerivative(p, theta, t), d_time));
        Keep(&worst_contact, mt::RelErr(ContactRadius(p, theta, t),
                                        static_cast<LD>(p.f_c) * FrontRadius(p, theta, t)));
        const FrontData fd = ComputeFrontData(p, theta, t);
        Keep(&worst_angle, mt::RelErr(fd.dradius_dtheta_m, d_angle));
      }
    }
    mt::CheckLE("radius.d_rs_d_theta", worst_angle, kDifferenceGate,
                "d r_s/d theta vs differences (relative)");
    mt::CheckLE("radius.d_rs_d_t", worst_time, kDifferenceGate,
                "d r_s/d t vs differences (relative)");
    mt::CheckLE("radius.contact_is_fc_rs", worst_contact, 2.0e-16L);
  }

  // ---- 2. both level functions against differences ------------------------
  for (double kappa : {0.0, 0.5, 8.0}) {
    Parameters p;
    p.kappa = kappa;
    Worst front_on, front_off, contact_on, contact_off;
    for (double t : times) {
      for (int k = 0; k < 24; ++k) {
        // Parameters over a full period for the sheared variants.
        const double theta_prime = kappa == 0.0 ? random.Uniform(0.02, mt::kHalfPi - 0.02)
                                                : random.Uniform(-mt::kHalfPi, mt::kHalfPi);
        const SurfacePoint a = PointOnSurface(p, 1.0, theta_prime, t);
        const SurfacePoint b = PointOnSurface(p, p.f_c, theta_prime, t);
        const double off = random.Uniform(0.85, 1.15);
        CompareWithDifferences(p, EvaluateFrontLevelSet, a.r, a.theta, t, &front_on);
        CompareWithDifferences(p, EvaluateFrontLevelSet, a.r * off, a.theta, t, &front_off);
        CompareWithDifferences(p, EvaluateContactLevelSet, b.r, b.theta, t, &contact_on);
        CompareWithDifferences(p, EvaluateContactLevelSet, b.r * off, b.theta, t, &contact_off);
      }
    }
    const std::string label = mt::Text("kappa_%g", kappa);
    ReportDifferences(label + ".front.on_surface", front_on);
    ReportDifferences(label + ".front.off_surface", front_off);
    ReportDifferences(label + ".contact.on_surface", contact_on);
    ReportDifferences(label + ".contact.off_surface", contact_off);
  }

  // ---- 3. kappa = 0: the exact tracker answers -----------------------------
  {
    const Parameters p;
    LD front_normal = 0.0L, front_speed = 0.0L, contact_normal = 0.0L, contact_speed = 0.0L;
    LD closed_normal = 0.0L, closed_speed = 0.0L, closed_contact = 0.0L, on_surface = 0.0L;
    LD sample_match = 0.0L;
    bool signs = true;
    for (double t : times) {
      for (int k = 0; k < 40; ++k) {
        const double theta = random.Uniform(0.02, mt::kHalfPi - 0.02);
        const FrontData fd = ComputeFrontData(p, theta, t);
        const ContactData cd = ComputeContactData(p, theta, t);
        // Differences of the level functions at the surface points.
        const auto difference_normal = [&](LevelSet level, double r, LD* nr, LD* nth, LD* vn) {
          const LD gr = Derivative(
              [&](LD x) { return static_cast<LD>(level(p, static_cast<double>(x), theta, t).G_m); },
              r, kRadialStepFraction * r);
          const LD gth = Derivative([&](LD x) {
            return static_cast<LD>(level(p, r, static_cast<double>(x), t).G_m);
          }, theta, kAngleStep_rad) / r;
          const LD gt = Derivative(
              [&](LD x) { return static_cast<LD>(level(p, r, theta, static_cast<double>(x)).G_m); },
              t, kTimeStep_s);
          const LD norm = std::sqrt(gr * gr + gth * gth);
          *nr = gr / norm;
          *nth = gth / norm;
          *vn = -gt / norm;
        };
        LD nr, nth, vn;
        difference_normal(EvaluateFrontLevelSet, fd.radius_m, &nr, &nth, &vn);
        Keep(&front_normal, std::fabs(fd.normal_r - nr));
        Keep(&front_normal, std::fabs(fd.normal_theta - nth));
        Keep(&front_speed, mt::RelErr(fd.normal_speed_m_s, vn));
        difference_normal(EvaluateContactLevelSet, cd.radius_m, &nr, &nth, &vn);
        Keep(&contact_normal, std::fabs(cd.normal_r - nr));
        Keep(&contact_normal, std::fabs(cd.normal_theta - nth));
        Keep(&contact_speed, mt::RelErr(cd.normal_speed_m_s, vn));

        // Closed forms: n ~ e_r - (r_s'/r_s) e_theta, V_s = (d r_s/dt) n_r,
        // contact: same normal, V_c = f_c V_s, radius f_c r_s.
        const LD slope = static_cast<LD>(FrontRadiusAngleDerivative(p, theta, t)) /
                         FrontRadius(p, theta, t);
        const LD norm = std::sqrt(1.0L + slope * slope);
        Keep(&closed_normal, std::fabs(fd.normal_r - 1.0L / norm));
        Keep(&closed_normal, std::fabs(fd.normal_theta + slope / norm));
        Keep(&closed_speed, mt::RelErr(fd.normal_speed_m_s,
                                       FrontRadiusTimeDerivative(p, theta, t) / norm));
        Keep(&closed_contact, std::fabs(cd.normal_r - fd.normal_r));
        Keep(&closed_contact, std::fabs(cd.normal_theta - fd.normal_theta));
        Keep(&closed_contact,
             mt::RelErr(cd.normal_speed_m_s, static_cast<LD>(p.f_c) * fd.normal_speed_m_s));
        Keep(&closed_contact, mt::RelErr(cd.radius_m, static_cast<LD>(p.f_c) * fd.radius_m));

        // The surface points lie on the surfaces; the level-set sample there
        // carries the same normal and speed as the front data.
        const LevelSetSample fs = EvaluateFrontLevelSet(p, fd.radius_m, theta, t);
        const LevelSetSample cs = EvaluateContactLevelSet(p, cd.radius_m, theta, t);
        Keep(&on_surface, std::fabs(static_cast<LD>(fs.G_m)) / fd.radius_m);
        Keep(&on_surface, std::fabs(static_cast<LD>(cs.G_m)) / cd.radius_m);
        Keep(&sample_match, std::fabs(static_cast<LD>(fs.normal_r) - fd.normal_r));
        Keep(&sample_match, std::fabs(static_cast<LD>(fs.normal_theta) - fd.normal_theta));
        Keep(&sample_match, mt::RelErr(fs.normal_speed_m_s, fd.normal_speed_m_s));
        Keep(&sample_match, std::fabs(static_cast<LD>(cs.normal_r) - cd.normal_r));
        Keep(&sample_match, mt::RelErr(cs.normal_speed_m_s, cd.normal_speed_m_s));

        // Signs: the normal points outwards and towards the equator (the
        // front radius decreases with theta), both surfaces move outwards,
        // the level functions are positive outside.
        signs = signs && fd.normal_r > 0.0 && fd.normal_theta > 0.0 && fd.normal_speed_m_s > 0.0 &&
                cd.normal_speed_m_s > 0.0 && fd.dradius_dtheta_m < 0.0 && fd.normal_is_geometric &&
                EvaluateFrontLevelSet(p, 1.01 * fd.radius_m, theta, t).G_m > 0.0 &&
                EvaluateFrontLevelSet(p, 0.99 * fd.radius_m, theta, t).G_m < 0.0 &&
                EvaluateContactLevelSet(p, 1.01 * cd.radius_m, theta, t).distance_m > 0.0 &&
                EvaluateContactLevelSet(p, 0.99 * cd.radius_m, theta, t).distance_m < 0.0 &&
                fd.colatitude_rad == theta && cd.colatitude_rad == theta;
      }
    }
    mt::CheckLE("exact.front.normal_vs_differences", front_normal, kDifferenceGate,
                "exact normal vs differences");
    mt::CheckLE("exact.front.normal_speed_vs_differences", front_speed, kDifferenceGate,
                "exact normal speed vs differences");
    mt::CheckLE("exact.contact.normal_vs_differences", contact_normal, kDifferenceGate,
                "exact normal vs differences");
    mt::CheckLE("exact.contact.normal_speed_vs_differences", contact_speed, kDifferenceGate,
                "exact normal speed vs differences");
    mt::CheckLE("exact.front.normal_closed_form", closed_normal, 1.0e-15L);
    mt::CheckLE("exact.front.normal_speed_closed_form", closed_speed, 1.0e-15L);
    mt::CheckLE("exact.contact.closed_forms", closed_contact, 1.0e-15L);
    mt::CheckLE("exact.surface_points_on_surfaces", on_surface, 2.0e-16L);
    mt::CheckLE("exact.level_set_sample_matches_data", sample_match, 1.0e-15L);
    mt::Check(signs, "exact.sign_conventions");
  }

  // ---- 4. normal speed = d(position along the normal)/dt -------------------
  for (double kappa : {0.0, 0.5}) {
    Parameters p;
    p.kappa = kappa;
    LD worst_front = 0.0L, worst_contact = 0.0L;
    for (double t : times) {
      for (int k = 0; k < 12; ++k) {
        const double theta_prime = kappa == 0.0 ? random.Uniform(0.0, mt::kHalfPi)
                                                : random.Uniform(-mt::kHalfPi, mt::kHalfPi);
        for (int surface = 0; surface < 2; ++surface) {
          const LevelSet level = surface == 0 ? EvaluateFrontLevelSet : EvaluateContactLevelSet;
          const SurfacePoint pt = PointOnSurface(p, surface == 0 ? 1.0 : p.f_c, theta_prime, t);
          const LevelSetSample ls = level(p, pt.r, pt.theta, t);
          const Cart x0 = ToCart(pt.r, pt.theta);
          // Normal in Cartesian components: n_r e_r + n_theta e_theta.
          const Cart n0{ls.normal_r * std::sin(static_cast<LD>(pt.theta)) +
                            ls.normal_theta * std::cos(static_cast<LD>(pt.theta)),
                        ls.normal_r * std::cos(static_cast<LD>(pt.theta)) -
                            ls.normal_theta * std::sin(static_cast<LD>(pt.theta))};
          const LD speed = Derivative(
              [&](LD time) {
                return CrossingAlongNormal(p, level, x0, n0, static_cast<double>(time),
                                           ls.normal_speed_m_s * (time - t));
              },
              t, kTimeStep_s);
          Keep(surface == 0 ? &worst_front : &worst_contact,
               mt::RelErr(ls.normal_speed_m_s, speed));
        }
      }
    }
    const std::string label = mt::Text("kappa_%g", kappa);
    mt::CheckLE(label + ".front.normal_speed_is_rate_of_position_along_normal", worst_front,
                kDifferenceGate, "normal speed vs d(position along n)/dt");
    mt::CheckLE(label + ".contact.normal_speed_is_rate_of_position_along_normal", worst_contact,
                kDifferenceGate, "normal speed vs d(position along n)/dt");
  }

  // ---- 5. theta = 0: exactly radial normal ----------------------------------
  {
    const Parameters p;
    bool radial = true;
    for (int cut = 0; cut < mt::kCutCount; ++cut) {
      const double t = cut * mt::kCutInterval_s;
      const FrontData fd = ComputeFrontData(p, 0.0, t);
      const ContactData cd = ComputeContactData(p, 0.0, t);
      const LevelSetSample fs = EvaluateFrontLevelSet(p, fd.radius_m, 0.0, t);
      const LevelSetSample cs = EvaluateContactLevelSet(p, cd.radius_m, 0.0, t);
      radial = radial && fd.normal_r == 1.0 && fd.normal_theta == 0.0 && cd.normal_r == 1.0 &&
               cd.normal_theta == 0.0 && fs.normal_r == 1.0 && fs.normal_theta == 0.0 &&
               cs.normal_r == 1.0 && cs.normal_theta == 0.0 && fd.dradius_dtheta_m == 0.0 &&
               fd.theta_Bn_rad == 0.0 && fd.downstream[kVtheta] == 0.0 &&
               fd.downstream[kBtheta] == 0.0 &&
               fd.normal_speed_m_s == FrontRadiusTimeDerivative(p, 0.0, t);
    }
    mt::Check(radial, "axis.normal_exactly_radial_all_61_cuts",
              "n = (1, 0), d r_s/d theta = 0, theta_Bn = 0, v_theta2 = B_theta2 = 0 exactly");
    // At the equator the normal is radial to the rounding of pi/2.
    const FrontData eq = ComputeFrontData(p, mt::kHalfPi, 1800.0);
    mt::CheckLE("equator.normal_theta", std::fabs(eq.normal_theta), 1.0e-15L);
  }

  // ---- the largest slope |r_s'/r_s| = A/sqrt(1 - A) ---------------------------
  // d/dtheta of A sin 2theta/(1 - A sin^2 theta) vanishes at
  // cos 2theta = -A/(2 - A), where the slope is A/sqrt(1 - A).  It fixes the
  // largest obliquity, arctan(A/sqrt(1 - A)), and the shear above which the
  // front folds, kappa > sqrt(1 - A)/A.
  {
    const Parameters p;
    const double theta_max = 0.5 * std::acos(-p.A / (2.0 - p.A));
    const LD closed = p.A / std::sqrt(1.0L - p.A);
    LD sampled = 0.0L;
    for (int k = 0; k <= 20000; ++k) {
      const double theta = mt::kHalfPi * k / 20000;
      sampled = std::fmax(sampled, std::fabs(static_cast<LD>(
                                       FrontRadiusAngleDerivative(p, theta, 1800.0)) /
                                   FrontRadius(p, theta, 1800.0)));
    }
    const LD at_max = std::fabs(static_cast<LD>(FrontRadiusAngleDerivative(p, theta_max, 1800.0)) /
                                FrontRadius(p, theta_max, 1800.0));
    mt::CheckLE("slope.maximum_is_A_over_sqrt_1_minus_A", mt::RelErr(at_max, closed), 1.0e-15L);
    mt::CheckLE("slope.sampled_maximum", mt::RelErr(sampled, closed), 1.0e-8L);
    const FrontData fd = ComputeFrontData(p, theta_max, 1800.0);
    mt::CheckLE("slope.largest_theta_Bn_is_arctan", mt::RelErr(fd.theta_Bn_rad, std::atan(closed)),
                1.0e-15L);
    mt::Info(mt::Text("largest slope |r_s'/r_s| = %.9Lf at theta = %.9f rad; largest theta_Bn = "
                      "%.9f rad; the front folds for kappa > sqrt(1 - A)/A = %.6Lf",
                      closed, theta_max, fd.theta_Bn_rad, 1.0L / closed));
  }

  // ---- information: the first-order distance against the true distance -----
  {
    const Parameters p;
    const double h512 = std::log(mt::kOuterRadius_Rsun / mt::kInnerRadius_Rsun) / 512.0;
    LD worst = 0.0L;
    for (double t : times) {
      for (int k = 0; k <= 32; ++k) {
        const double theta = mt::kHalfPi * k / 32;
        const FrontData fd = ComputeFrontData(p, theta, t);
        const LD half_width = p.n_w * h512 * fd.radius_m;
        const Cart x0 = ToCart(fd.radius_m, theta);
        const Cart n0{fd.normal_r * std::sin(static_cast<LD>(theta)) +
                          fd.normal_theta * std::cos(static_cast<LD>(theta)),
                      fd.normal_r * std::cos(static_cast<LD>(theta)) -
                          fd.normal_theta * std::sin(static_cast<LD>(theta))};
        for (LD s : {-half_width, half_width}) {
          const Cart x{x0.x + s * n0.x, x0.z + s * n0.z};
          const LevelSetSample ls =
              EvaluateFrontLevelSet(p, static_cast<double>(std::sqrt(x.x * x.x + x.z * x.z)),
                                    static_cast<double>(std::atan2(x.x, x.z)), t);
          Keep(&worst, std::fabs(static_cast<LD>(ls.distance_m) - s) / std::fabs(s));
        }
      }
    }
    mt::Info(mt::Text("first-order distance d = G/|grad G| at one half-width (512 mesh) from the "
                      "front along the normal: largest relative deviation from the true distance "
                      "%.3Le",
                      worst));
  }

  return mt::Finish("manufactured.geometry");
}
