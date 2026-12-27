// test_field.cpp -- the smeared manufactured field at points.
//
//   1. more than 20 half-widths from both layers the smeared field equals
//      the sharp state of the region                            (<= 1e-12)
//   2. v_phi and B_phi are exactly zero; the tag lies in [0, 1] and equals
//      the contact weight; rho > 0 and p > 0
//   3. across the contact the pressure, velocity and field keep their sheath
//      values to rounding while density and tag change
//   4. the field is the blend q1 + s_s (q2 - q1) + s_c (q3 - q2) of the three
//      sharp states with weights rebuilt here from the public level
//      functions; on a surface the weight is one half
//   5. classification, the one-step and two-step evaluations, refusals.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "amps_mhd_reference_manufactured/field.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Gate of the specification for "equals the sharp state".
constexpr LD kFarFieldGate = 1.0e-12L;
// Distance, in half-widths, beyond which a point counts as far from a layer.
constexpr double kFarWidths = 20.0;

void Keep(LD* worst, LD value) {
  if (!(value <= *worst)) *worst = value;
}

// Largest absolute value of the three sharp states of component k.
LD Scale(const SharpStates& s, std::size_t k) {
  return std::fmax(std::fabs(static_cast<LD>(s.wind[k])),
                   std::fmax(std::fabs(static_cast<LD>(s.downstream[k])),
                             std::fabs(static_cast<LD>(s.ejecta[k]))));
}

// |a - b| in units of the local scale; 0 for 0/0, infinity for x/0.
LD Normalized(LD a, LD b, LD scale) {
  if (a == b) return 0.0L;
  if (scale == 0.0L) return HUGE_VALL;
  return std::fabs(a - b) / scale;
}

double LogStep(std::size_t n_r) {
  return std::log(mt::kOuterRadius_Rsun / mt::kInnerRadius_Rsun) / static_cast<double>(n_r);
}

}  // namespace

int main() {
  const Parameters p;
  mt::Random random(7026122011ULL);
  const double r_min = mt::kInnerRadius_Rsun * mt::kSolarRadius_m;
  const double r_max = mt::kOuterRadius_Rsun * mt::kSolarRadius_m;
  const double times[] = {0.0, 900.0, 1800.0, 2700.0, 3600.0};
  const int n_angles = 16;

  // ---- 1 and 2: far field, exact zeros, tag, positivity ---------------------
  for (std::size_t n_r : {std::size_t{512}, std::size_t{1024}}) {
    const double h = LogStep(n_r);
    LD far_error[3] = {0.0L, 0.0L, 0.0L};  // upstream, sheath, ejecta
    long far_points[3] = {0, 0, 0};
    long points = 0, zero_phi = 0, tag_ok = 0, tag_is_weight = 0, positive = 0, weights_ok = 0;
    LD wind_error = 0.0L;
    for (double t : times) {
      for (int k = 0; k <= n_angles; ++k) {
        const double theta = mt::kHalfPi * k / n_angles;
        const FrontData front = ComputeFrontData(p, theta, t);
        const double rs = front.radius_m, rc = p.f_c * rs;
        const double ws = p.n_w * h * rs;
        for (int sample = 0; sample < 60; ++sample) {
          // A third of the samples anywhere in the mesh (uniform in ln r),
          // a third within 6 half-widths of the front, a third within 6
          // half-widths of the contact.
          double r;
          if (sample % 3 == 0) {
            r = r_min * std::exp(random.Uniform() * std::log(r_max / r_min));
          } else if (sample % 3 == 1) {
            r = rs + random.Uniform(-6.0, 6.0) * ws;
          } else {
            r = rc + random.Uniform(-6.0, 6.0) * p.f_c * ws;
          }
          const SmearedSample s = EvaluateSmearedField(p, h, r, theta, front);
          const SharpStates sharp = ComputeSharpStates(p, r, theta, t);
          ++points;
          if (s.q[kVphi] == 0.0 && s.q[kBphi] == 0.0) ++zero_phi;
          if (s.q[kTag] >= 0.0 && s.q[kTag] <= 1.0) ++tag_ok;
          if (s.q[kTag] == s.contact_weight) ++tag_is_weight;
          if (s.q[kRho] > 0.0 && s.q[kPressure] > 0.0) ++positive;
          if (s.front_weight >= 0.0 && s.front_weight <= 1.0 && s.contact_weight >= 0.0 &&
              s.contact_weight <= 1.0) {
            ++weights_ok;
          }
          const double ds = s.front_distance_m / s.front_half_width_m;
          const double dc = s.contact_distance_m / s.contact_half_width_m;
          if (std::fabs(ds) > kFarWidths && std::fabs(dc) > kFarWidths) {
            const Primitive exact = SharpField(p, r, theta, t);
            const int region = static_cast<int>(sharp.region) - 1;
            ++far_points[region];
            for (std::size_t c = 0; c < kComponentCount; ++c) {
              Keep(&far_error[region], Normalized(s.q[c], exact[c], Scale(sharp, c)));
            }
            if (sharp.region == Region::kUpstream) {
              // State 1 is the wind at the point itself.
              const Primitive wind = WindState(p, r);
              for (std::size_t c = 0; c < kComponentCount; ++c) {
                Keep(&wind_error, Normalized(s.q[c], wind[c], Scale(sharp, c)));
              }
            }
          }
        }
      }
    }
    const std::string label = mt::Text("mesh_%zu", n_r);
    mt::Info(mt::Text("%s: h = %.9e, %ld points; farther than %.0f half-widths from both "
                      "layers: %ld upstream, %ld sheath, %ld ejecta",
                      label.c_str(), h, points, kFarWidths, far_points[0], far_points[1],
                      far_points[2]));
    mt::Check(far_points[0] > 0 && far_points[2] > 0, label + ".far_points_exist",
              mt::Text("upstream %ld, ejecta %ld", far_points[0], far_points[2]));
    mt::CheckLE(label + ".far_upstream_equals_sharp", far_error[0], kFarFieldGate,
                "far field vs sharp state / scale");
    mt::CheckLE(label + ".far_ejecta_equals_sharp", far_error[2], kFarFieldGate,
                "far field vs sharp state / scale");
    if (far_points[1] > 0) {
      mt::CheckLE(label + ".far_sheath_equals_sharp", far_error[1], kFarFieldGate,
                  "far field vs sharp state / scale");
    } else {
      // The sheath is ln(1/f_c)/(n_w h) = 22.9 half-widths thick on the 512
      // mesh: no point is more than 20 from both layers.  Not a failure.
      mt::Info(label + ": the sheath is thinner than 40 half-widths, no sheath point is far "
                       "from both layers");
    }
    mt::CheckLE(label + ".far_upstream_is_wind_at_point", wind_error, kFarFieldGate);
    mt::Check(zero_phi == points, label + ".v_phi_B_phi_exactly_zero",
              mt::Text("%ld of %ld", zero_phi, points));
    mt::Check(tag_ok == points, label + ".tag_in_0_1", mt::Text("%ld of %ld", tag_ok, points));
    mt::Check(tag_is_weight == points, label + ".tag_is_contact_weight",
              mt::Text("%ld of %ld", tag_is_weight, points));
    mt::Check(weights_ok == points, label + ".weights_in_0_1",
              mt::Text("%ld of %ld", weights_ok, points));
    mt::Check(positive == points, label + ".rho_p_positive",
              mt::Text("%ld of %ld", positive, points));
  }
  // The sheath far field needs the 1024 mesh (45.8 half-widths thick).
  {
    const double h = LogStep(1024);
    long count = 0;
    for (int k = 0; k <= n_angles; ++k) {
      const double theta = mt::kHalfPi * k / n_angles;
      const FrontData front = ComputeFrontData(p, theta, 1800.0);
      const SmearedSample s =
          EvaluateSmearedField(p, h, std::sqrt(p.f_c) * front.radius_m, theta, front);
      if (std::fabs(s.front_distance_m / s.front_half_width_m) > kFarWidths &&
          std::fabs(s.contact_distance_m / s.contact_half_width_m) > kFarWidths) {
        ++count;
      }
    }
    mt::Check(count == n_angles + 1, "mesh_1024.sheath_centre_is_far_from_both_layers",
              mt::Text("%ld of %d rays", count, n_angles + 1));
  }

  // Beyond 23 half-widths the long double tanh is exactly 1: upstream of the
  // front the field is then the wind bit for bit, with exact zeros.
  {
    const double h = LogStep(512);
    bool exact = true, saturated = true;
    for (int k = 0; k <= n_angles; ++k) {
      const double theta = mt::kHalfPi * k / n_angles;
      const FrontData front = ComputeFrontData(p, theta, 1800.0);
      const double r = front.radius_m * (1.0 + 23.5 * p.n_w * h * 1.03);
      const SmearedSample s = EvaluateSmearedField(p, h, r, theta, front);
      saturated = saturated && s.front_distance_m / s.front_half_width_m > 23.0;
      exact = exact && s.q == WindState(p, r) && s.front_weight == 0.0 &&
              s.contact_weight == 0.0 && s.q[kVtheta] == 0.0 && s.q[kBtheta] == 0.0 &&
              s.q[kTag] == 0.0;
    }
    mt::Check(saturated && exact, "far_upstream.exactly_the_wind_beyond_23_half_widths");
  }

  // ---- 3. across the contact -------------------------------------------------
  for (std::size_t n_r : {std::size_t{512}, std::size_t{1024}}) {
    const double h = LogStep(n_r);
    LD unchanged = 0.0L, rho_inside = 0.0L, rho_outside = 0.0L, tag_inside = 0.0L,
       tag_outside = 0.0L;
    bool monotone = true;
    for (double t : times) {
      for (int k = 0; k <= n_angles; ++k) {
        const double theta = mt::kHalfPi * k / n_angles;
        const FrontData front = ComputeFrontData(p, theta, t);
        const double rc = p.f_c * front.radius_m;
        const double wc = p.n_w * h * rc;
        double previous_rho = 0.0, previous_tag = 0.0;
        // From 6 half-widths inside to 6 half-widths outside the contact.
        const int steps = 48;
        for (int i = 0; i <= steps; ++i) {
          const double r = rc + (-6.0 + 12.0 * i / steps) * wc;
          const Primitive q = SmearedField(p, h, r, theta, front);
          for (std::size_t c : {kPressure, kVr, kVtheta, kVphi, kBr, kBtheta, kBphi}) {
            const LD scale = std::fabs(static_cast<LD>(front.downstream[c]));
            Keep(&unchanged, Normalized(q[c], front.downstream[c], scale));
          }
          if (i > 0) {
            monotone = monotone && q[kRho] < previous_rho && q[kTag] < previous_tag;
          }
          previous_rho = q[kRho];
          previous_tag = q[kTag];
          if (i == 0) {
            Keep(&rho_inside, mt::RelErr(q[kRho], front.ejecta[kRho]));
            Keep(&tag_inside, std::fabs(q[kTag] - 1.0));
          }
          if (i == steps) {
            Keep(&rho_outside, mt::RelErr(q[kRho], front.downstream[kRho]));
            Keep(&tag_outside, std::fabs(q[kTag]));
          }
        }
      }
    }
    const std::string label = mt::Text("mesh_%zu.contact", n_r);
    mt::CheckLE(label + ".p_v_B_unchanged", unchanged, kFarFieldGate,
                "p, v, B across the contact vs sheath values");
    // tanh(6) = 1 - 1.2e-5: six half-widths away the density and the tag
    // are within 6.2e-6 of the jump from their one-sided values.
    mt::CheckLE(label + ".rho_reaches_ejecta_value", rho_inside, 1.0e-5L);
    mt::CheckLE(label + ".rho_reaches_sheath_value", rho_outside, 1.0e-5L);
    mt::CheckLE(label + ".tag_reaches_1", tag_inside, 1.0e-5L);
    mt::CheckLE(label + ".tag_reaches_0", tag_outside, 1.0e-5L);
    mt::Check(monotone, label + ".rho_and_tag_decrease_outwards");
  }

  // ---- 4. the blend, rebuilt from the public level functions ----------------
  {
    const double h = LogStep(512);
    LD blend = 0.0L, weight = 0.0L, half_front = 0.0L, half_contact = 0.0L, width = 0.0L;
    for (double t : times) {
      for (int k = 0; k <= n_angles; ++k) {
        const double theta = mt::kHalfPi * k / n_angles;
        const FrontData front = ComputeFrontData(p, theta, t);
        const double rs = front.radius_m, rc = p.f_c * rs;
        const double ws = p.n_w * h * rs;
        for (int sample = 0; sample < 40; ++sample) {
          const double r = sample % 2 == 0 ? rs + random.Uniform(-8.0, 8.0) * ws
                                           : rc + random.Uniform(-8.0, 8.0) * p.f_c * ws;
          const SmearedSample s = EvaluateSmearedField(p, h, r, theta, front);
          const LevelSetSample fs = EvaluateFrontLevelSet(p, r, theta, t);
          const LevelSetSample cs = EvaluateContactLevelSet(p, r, theta, t);
          // Widths and weights of the definition.
          const LD w_front = static_cast<LD>(p.n_w) * h * fs.surface_radius_m;
          const LD w_contact = static_cast<LD>(p.n_w) * h * cs.surface_radius_m;
          const LD s_front = 0.5L * (1.0L - std::tanh(static_cast<LD>(fs.distance_m) / w_front));
          const LD s_contact =
              0.5L * (1.0L - std::tanh(static_cast<LD>(cs.distance_m) / w_contact));
          Keep(&width, mt::RelErr(s.front_half_width_m, w_front));
          Keep(&width, mt::RelErr(s.contact_half_width_m, w_contact));
          Keep(&weight, std::fabs(s.front_weight - s_front));
          Keep(&weight, std::fabs(s.contact_weight - s_contact));
          const Primitive wind = WindState(p, r);
          const SharpStates sharp = ComputeSharpStates(p, r, theta, t);
          for (std::size_t c = 0; c < kComponentCount; ++c) {
            const LD expected = wind[c] + s_front * (front.downstream[c] - static_cast<LD>(wind[c])) +
                                s_contact * (front.ejecta[c] - static_cast<LD>(front.downstream[c]));
            Keep(&blend, Normalized(s.q[c], expected, Scale(sharp, c)));
          }
        }
        // On the surfaces the weight is one half.
        const SmearedSample on_front = EvaluateSmearedField(p, h, rs, theta, front);
        const SmearedSample on_contact = EvaluateSmearedField(p, h, rc, theta, front);
        Keep(&half_front, std::fabs(on_front.front_weight - 0.5));
        Keep(&half_contact, std::fabs(on_contact.contact_weight - 0.5));
        const Primitive wind = WindState(p, rs);
        // The contact weight at the front is below 1e-20 on this mesh.
        Keep(&half_front, mt::RelErr(on_front.q[kRho],
                                     0.5L * (static_cast<LD>(wind[kRho]) + front.downstream[kRho])));
        Keep(&half_contact, std::fabs(on_contact.q[kTag] - 0.5));
        Keep(&half_contact,
             mt::RelErr(on_contact.q[kRho], 0.5L * (static_cast<LD>(front.downstream[kRho]) +
                                                    front.ejecta[kRho])));
      }
    }
    mt::CheckLE("blend.half_widths", width, 1.0e-15L);
    mt::CheckLE("blend.weights_from_level_functions", weight, 1.0e-13L,
                "weights vs tanh of public distances");
    mt::CheckLE("blend.field_from_three_states", blend, 1.0e-13L, "field vs rebuilt blend / scale");
    mt::CheckLE("blend.one_half_on_front", half_front, 1.0e-13L);
    mt::CheckLE("blend.one_half_on_contact", half_contact, 1.0e-13L);
  }

  // ---- information: the manufactured field is not solenoidal ------------------
  // div B = (1/r^2) d(r^2 B_r)/dr + (1/(r sin theta)) d(sin theta B_theta)/dtheta
  // of the SHARP field by central differences, in the middle of the sheath
  // (r = 0.9 r_s) and in the wind (r = 1.5 r_s), in units of |B|/r.  The wind
  // is solenoidal (r^2 B_r is constant); the sheath is not, because state 2
  // does not depend on r along a ray.  No gate: this documents that the field
  // is manufactured.
  {
    const auto normalized_divergence = [&p](double r, double theta, double t) {
      const double dr = 1.0e-4 * r, dtheta = 1.0e-4;
      const Primitive rp = SharpField(p, r + dr, theta, t), rm = SharpField(p, r - dr, theta, t);
      const Primitive tp = SharpField(p, r, theta + dtheta, t),
                      tm = SharpField(p, r, theta - dtheta, t);
      const Primitive q = SharpField(p, r, theta, t);
      const LD radial = (static_cast<LD>(r + dr) * (r + dr) * rp[kBr] -
                         static_cast<LD>(r - dr) * (r - dr) * rm[kBr]) /
                        (2.0L * dr * static_cast<LD>(r) * r);
      const LD angular = (std::sin(static_cast<LD>(theta) + dtheta) * tp[kBtheta] -
                          std::sin(static_cast<LD>(theta) - dtheta) * tm[kBtheta]) /
                         (2.0L * dtheta * r * std::sin(static_cast<LD>(theta)));
      return static_cast<double>((radial + angular) * r / std::hypot(q[kBr], q[kBtheta]));
    };
    double sheath_lo = HUGE_VAL, sheath_hi = -HUGE_VAL, wind_worst = 0.0;
    for (int k = 1; k < n_angles; ++k) {
      const double theta = mt::kHalfPi * k / n_angles;
      const double rs = FrontRadius(p, theta, 1800.0);
      const double in_sheath = normalized_divergence(0.9 * rs, theta, 1800.0);
      sheath_lo = std::min(sheath_lo, in_sheath);
      sheath_hi = std::max(sheath_hi, in_sheath);
      wind_worst = std::max(wind_worst, std::fabs(normalized_divergence(1.5 * rs, theta, 1800.0)));
    }
    mt::Info(mt::Text("r div B / |B| of the sharp field at t = 1800 s (differences): %.4f .. %.4f "
                      "in the sheath, at most %.2e in the wind",
                      sheath_lo, sheath_hi, wind_worst));
  }

  // ---- 5. classification, overloads, refusals ---------------------------------
  {
    const double h = LogStep(512);
    bool regions = true, same = true, sharp_ok = true;
    for (int k = 0; k <= n_angles; ++k) {
      const double theta = mt::kHalfPi * k / n_angles;
      const FrontData front = ComputeFrontData(p, theta, 1800.0);
      const double rs = front.radius_m, rc = p.f_c * rs;
      regions = regions && ClassifyPoint(p, 1.001 * rs, theta, 1800.0) == Region::kUpstream &&
                ClassifyPoint(p, 0.999 * rs, theta, 1800.0) == Region::kSheath &&
                ClassifyPoint(p, 1.001 * rc, theta, 1800.0) == Region::kSheath &&
                ClassifyPoint(p, 0.999 * rc, theta, 1800.0) == Region::kEjecta;
      sharp_ok = sharp_ok && SharpField(p, 1.001 * rs, theta, 1800.0) == WindState(p, 1.001 * rs) &&
                 SharpField(p, 0.999 * rs, theta, 1800.0) == front.downstream &&
                 SharpField(p, 0.999 * rc, theta, 1800.0) == front.ejecta;
      for (double r : {0.9 * rc, rc, 0.5 * (rc + rs), rs, 1.1 * rs}) {
        same = same && SmearedField(p, h, r, theta, 1800.0) == SmearedField(p, h, r, theta, front);
      }
    }
    mt::Check(regions, "classify.three_regions");
    mt::Check(sharp_ok, "sharp_field.state_of_region");
    mt::Check(same, "overloads.one_step_equals_two_step_bitwise");

    const FrontData front = ComputeFrontData(p, 0.4, 1800.0);
    MANU_EXPECT_THROW(SmearedField(p, 0.0, front.radius_m, 0.4, 1800.0), ErrorKind::kInvalidInput,
                      "refuse.h_zero");
    MANU_EXPECT_THROW(SmearedField(p, h, -1.0, 0.4, 1800.0), ErrorKind::kInvalidInput,
                      "refuse.negative_radius");
    MANU_EXPECT_THROW(SmearedField(p, h, front.radius_m, 0.5, front), ErrorKind::kInvalidInput,
                      "refuse.front_data_of_another_ray");
    MANU_EXPECT_THROW(ClassifyPoint(p, front.radius_m, std::nan(""), 0.0),
                      ErrorKind::kInvalidInput, "refuse.theta_nan");
  }

  return mt::Finish("manufactured.field");
}
