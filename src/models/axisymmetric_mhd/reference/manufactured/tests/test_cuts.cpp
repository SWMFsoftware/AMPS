// test_cuts.cpp -- the standard sequence of 61 cuts, t = 0, 60, ..., 3600 s,
// of the default construction (kappa = 0).
//
// Confirms that the front and the contact stay inside the radial range 2.5 to
// 50 R_sun of the standard meshes for every cut, that every jump is an
// admissible fast shock, and reports the ranges over the hemisphere and the
// sequence of: radii, compression, theta_Bn, normal speed V_s, and the sheath
// thickness (front minus contact along a ray) in cells of the 512 and the
// 1024 mesh.  Also checks the two statements the README makes about the
// background wind (momentum balance with gravity, not adiabatic).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference_manufactured/parameters.hpp"
#include "amps_mhd_reference_manufactured/surfaces.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Smallest and largest value seen.
struct Range {
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  void Add(double v) {
    lo = std::min(lo, v);
    hi = std::max(hi, v);
  }
};

double LogStep(std::size_t n_r) {
  return std::log(mt::kOuterRadius_Rsun / mt::kInnerRadius_Rsun) / static_cast<double>(n_r);
}

}  // namespace

int main() {
  const Parameters p;
  const double r_sun = mt::kSolarRadius_m;
  const double r_min = mt::kInnerRadius_Rsun * r_sun, r_max = mt::kOuterRadius_Rsun * r_sun;
  const int n_theta = 256;  // 257 colatitudes on [0, pi/2] per cut

  mt::Info(mt::Text("derived constants: r0 = %.6e m, p0 = %.9e Pa, B0 = %.9e T, sound speed at "
                    "r0 sqrt(gamma p0/rho0) = %.6e m/s",
                    WindReferenceRadius_m(p), WindReferencePressure_Pa(p), WindReferenceField_T(p),
                    std::sqrt(p.gamma * WindReferencePressure_Pa(p) / p.rho0_kg_m3)));

  // What the wind is and is not (README, first section).  The choice
  // p0 = rho0 GM/(3 r0) balances -dp/dr = 3 p/r against rho GM/r^2 at every
  // radius; p rho^-gamma grows like r^(2 gamma - 3) = r^(1/3), so the wind is
  // not adiabatic.
  {
    LD worst_balance = 0.0L, worst_exponent = 0.0L;
    for (double r_rsun : {2.5, 8.0, 20.0, 50.0}) {
      const double r = r_rsun * r_sun;
      const Primitive w = WindState(p, r), w2 = WindState(p, 2.0 * r);
      const LD pressure_force = 3.0L * static_cast<LD>(w[kPressure]) / r;
      const LD gravity = static_cast<LD>(w[kRho]) * p.GM_m3_s2 / (static_cast<LD>(r) * r);
      worst_balance = std::fmax(worst_balance, mt::RelErr(pressure_force, gravity));
      const LD entropy_ratio = (static_cast<LD>(w2[kPressure]) / w[kPressure]) *
                               std::pow(static_cast<LD>(w[kRho]) / w2[kRho], p.gamma);
      worst_exponent = std::fmax(
          worst_exponent,
          std::fabs(std::log(entropy_ratio) / std::log(2.0L) - (2.0L * p.gamma - 3.0L)));
    }
    mt::CheckLE("wind.pressure_gradient_balances_gravity", worst_balance, 1.0e-15L);
    mt::CheckLE("wind.entropy_grows_like_r_to_2gamma_minus_3", worst_exponent, 1.0e-14L);
  }

  Range front_radius, contact_radius, compression, theta_bn, normal_speed, contact_speed, u1,
      mach, entropy, sheath_512, sheath_1024, contact_slip, alfven_compression;
  long points = 0, admissible = 0;
  std::printf("INFO per cut (every 15th): t [s]; front radius at theta = 0 and pi/2 [R_sun]; "
              "contact radius at 0 and pi/2 [R_sun]; compression min..max; V_s min..max [km/s]\n");
  for (int cut = 0; cut < mt::kCutCount; ++cut) {
    const double t = cut * mt::kCutInterval_s;
    Range cut_compression, cut_speed;
    for (int k = 0; k <= n_theta; ++k) {
      const double theta = mt::kHalfPi * k / n_theta;
      const FrontData fd = ComputeFrontData(p, theta, t);
      const ContactData cd = ComputeContactData(p, theta, t);
      ++points;
      if (fd.admissible_fast_shock) ++admissible;
      front_radius.Add(fd.radius_m / r_sun);
      contact_radius.Add(cd.radius_m / r_sun);
      compression.Add(fd.compression);
      cut_compression.Add(fd.compression);
      theta_bn.Add(fd.theta_Bn_rad);
      normal_speed.Add(fd.normal_speed_m_s);
      cut_speed.Add(fd.normal_speed_m_s);
      contact_speed.Add(cd.normal_speed_m_s);
      u1.Add(fd.u1_m_s);
      mach.Add(fd.u1_m_s / fd.fast_speed_upstream_m_s);
      entropy.Add(fd.entropy_jump);
      // Compression at which the downstream normal flow would be Alfvenic,
      // r_A = mu0 rho_1 u1^2/B_n^2 = (u1/v_An1)^2: the upper limit of the
      // fast branch besides (gamma+1)/(gamma-1) = 4.
      alfven_compression.Add(std::pow(fd.u1_m_s / fd.normal_alfven_speed_upstream_m_s, 2));
      // Sheath thickness along the ray, in cells of a logarithmic mesh:
      // ln(r_front / r_contact) / h.
      const double log_thickness = std::log(fd.radius_m / cd.radius_m);
      sheath_512.Add(log_thickness / LogStep(512));
      sheath_1024.Add(log_thickness / LogStep(1024));
      // The contact is not a material surface of the manufactured velocity:
      // v_2 . n minus the normal speed of the contact.
      contact_slip.Add(cd.sheath_normal_velocity_m_s - cd.normal_speed_m_s);
    }
    if (cut % 15 == 0) {
      std::printf("INFO   %6.0f  %8.4f %8.4f  %8.4f %8.4f  %.5f..%.5f  %8.2f..%8.2f\n", t,
                  FrontRadius(p, 0.0, t) / r_sun, FrontRadius(p, mt::kHalfPi, t) / r_sun,
                  ContactRadius(p, 0.0, t) / r_sun, ContactRadius(p, mt::kHalfPi, t) / r_sun,
                  cut_compression.lo, cut_compression.hi, cut_speed.lo / 1.0e3,
                  cut_speed.hi / 1.0e3);
    }
  }

  mt::Info(mt::Text("%d cuts x %d colatitudes = %ld front points", mt::kCutCount, n_theta + 1,
                    points));
  mt::Info(mt::Text("front radius    %.6f .. %.6f R_sun", front_radius.lo, front_radius.hi));
  mt::Info(mt::Text("contact radius  %.6f .. %.6f R_sun", contact_radius.lo, contact_radius.hi));
  mt::Info(mt::Text("compression rho2/rho1  %.6f .. %.6f", compression.lo, compression.hi));
  mt::Info(mt::Text("theta_Bn  %.6f .. %.6f rad = %.4f .. %.4f deg", theta_bn.lo, theta_bn.hi,
                    theta_bn.lo * 90.0 / mt::kHalfPi, theta_bn.hi * 90.0 / mt::kHalfPi));
  mt::Info(mt::Text("front normal speed V_s  %.6e .. %.6e m/s", normal_speed.lo,
                    normal_speed.hi));
  mt::Info(mt::Text("contact normal speed    %.6e .. %.6e m/s", contact_speed.lo,
                    contact_speed.hi));
  mt::Info(mt::Text("shock-frame upstream speed u1  %.6e .. %.6e m/s; fast Mach number u1/c_f1 "
                    "%.4f .. %.4f; entropy jump %.4f .. %.4f",
                    u1.lo, u1.hi, mach.lo, mach.hi, entropy.lo, entropy.hi));
  mt::Info(mt::Text("normal-Alfven singularity r_A = (u1/v_An1)^2  %.1f .. %.1f (far above the "
                    "bracket end 4)",
                    alfven_compression.lo, alfven_compression.hi));
  mt::Info(mt::Text("sheath thickness along a ray: %.4f .. %.4f cells (512 mesh), %.4f .. %.4f "
                    "cells (1024 mesh)",
                    sheath_512.lo, sheath_512.hi, sheath_1024.lo, sheath_1024.hi));
  mt::Info(mt::Text("v_2.n - V_c at the contact  %.4e .. %.4e m/s (manufactured: the contact "
                    "is not a material surface of the sheath velocity)",
                    contact_slip.lo, contact_slip.hi));

  // ---- gates ---------------------------------------------------------------
  mt::Check(front_radius.lo > mt::kInnerRadius_Rsun && front_radius.hi < mt::kOuterRadius_Rsun,
            "cuts.front_inside_2.5_to_50_Rsun",
            mt::Text("%.4f .. %.4f R_sun", front_radius.lo, front_radius.hi));
  mt::Check(contact_radius.lo > mt::kInnerRadius_Rsun &&
                contact_radius.hi < mt::kOuterRadius_Rsun,
            "cuts.contact_inside_2.5_to_50_Rsun",
            mt::Text("%.4f .. %.4f R_sun", contact_radius.lo, contact_radius.hi));
  mt::Check(admissible == points, "cuts.all_jumps_admissible_fast_shocks",
            mt::Text("%ld of %ld", admissible, points));
  mt::Check(compression.lo > 1.0 && compression.hi < 4.0, "cuts.compression_between_1_and_4",
            mt::Text("%.6f .. %.6f", compression.lo, compression.hi));
  mt::Check(theta_bn.lo == 0.0 && theta_bn.hi < mt::kHalfPi, "cuts.theta_Bn_range",
            mt::Text("%.6f .. %.6f rad", theta_bn.lo, theta_bn.hi));
  // The largest obliquity is arctan(A/sqrt(1 - A)) (largest slope of the
  // front); the 257 sampled colatitudes come within 1e-4 of it.
  mt::CheckLE("cuts.theta_Bn_maximum_closed_form",
              mt::RelErr(theta_bn.hi, std::atan(p.A / std::sqrt(1.0L - p.A))), 1.0e-4L);
  mt::Check(alfven_compression.lo > 4.0, "cuts.alfven_singularity_above_bracket",
            mt::Text("smallest r_A = %.1f", alfven_compression.lo));

  // Closed forms of the extremes: the apex moves from R0 to R0 + 3600 V, the
  // equator is at (1 - A) of the apex, the contact at f_c of the front.
  {
    const long double apex0 = 8.0L, apex1 = 8.0L + 2.0e6L * 3600.0L / r_sun;
    mt::CheckLE("cuts.front_radius_extremes_closed_form",
                std::fmax(mt::RelErr(front_radius.lo, 0.8L * apex0),
                          mt::RelErr(front_radius.hi, apex1)),
                1.0e-15L);
    mt::CheckLE("cuts.contact_radius_extremes_closed_form",
                std::fmax(mt::RelErr(contact_radius.lo, 0.8L * 0.8L * apex0),
                          mt::RelErr(contact_radius.hi, 0.8L * apex1)),
                1.0e-15L);
    // The sheath thickness in cells is ln(1/f_c)/h at every angle and time.
    mt::CheckLE("cuts.sheath_thickness_is_ln_1_over_fc_over_h",
                std::fmax(mt::RelErr(sheath_512.lo, std::log(1.25L) / LogStep(512)),
                          mt::RelErr(sheath_512.hi, std::log(1.25L) / LogStep(512))),
                1.0e-14L);
  }

  // ---- distances to the mesh boundaries and whole cells in the sheath -------
  for (std::size_t n_r : {std::size_t{512}, std::size_t{1024}}) {
    const double h = LogStep(n_r);
    const double w = p.n_w * h;  // half-width in units of ln r
    mt::Info(mt::Text("%zu mesh (h = %.9e): the contact stays >= %.2f cells (%.2f half-widths) "
                      "outside the inner boundary, the front >= %.2f cells (%.2f half-widths) "
                      "inside the outer boundary",
                      n_r, h, std::log(contact_radius.lo / mt::kInnerRadius_Rsun) / h,
                      std::log(contact_radius.lo / mt::kInnerRadius_Rsun) / w,
                      std::log(mt::kOuterRadius_Rsun / front_radius.hi) / h,
                      std::log(mt::kOuterRadius_Rsun / front_radius.hi) / w));
    // Cell centres strictly between contact and front on the rays through
    // the column centres of the mesh, all 61 cuts.
    const std::vector<double> faces = mt::LogarithmicFaces(r_min, r_max, n_r);
    const std::size_t n_columns = n_r / 4;
    Range centres;
    for (int cut = 0; cut < mt::kCutCount; ++cut) {
      const double t = cut * mt::kCutInterval_s;
      for (std::size_t j = 0; j < n_columns; ++j) {
        const double theta = mt::kHalfPi * (static_cast<double>(j) + 0.5) / n_columns;
        const double rs = FrontRadius(p, theta, t), rc = ContactRadius(p, theta, t);
        long count = 0;
        for (std::size_t i = 0; i < n_r; ++i) {
          const double centre = 0.5 * (faces[i] + faces[i + 1]);
          if (centre > rc && centre < rs) ++count;
        }
        centres.Add(static_cast<double>(count));
      }
    }
    mt::Info(mt::Text("%zu x %zu mesh: %.0f .. %.0f cell centres between contact and front on "
                      "a column-centre ray (all cuts)",
                      n_r, n_columns, centres.lo, centres.hi));
    mt::Check(centres.lo >= std::floor(std::log(1.25) / h) - 1.0 &&
                  centres.hi <= std::ceil(std::log(1.25) / h) + 1.0,
              mt::Text("cuts.mesh_%zu.cell_centres_in_sheath", n_r),
              mt::Text("%.0f .. %.0f, ln(1/f_c)/h = %.3f", centres.lo, centres.hi,
                       std::log(1.25) / h));
  }

  return mt::Finish("manufactured.cuts");
}
