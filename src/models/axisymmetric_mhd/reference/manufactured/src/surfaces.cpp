// surfaces.cpp -- level functions, normals, normal speeds and the exact jump
// states of the manufactured front and contact (see surfaces.hpp).

#include "amps_mhd_reference_manufactured/surfaces.hpp"

#include <cmath>
#include <string>

#include "internal.hpp"

namespace AMPS::MHD::Reference::Manufactured {

namespace {

using Internal::Constants;
using Internal::Fmt;
using Internal::LD;

// Lower end of the compression bracket handed to SolveFastShock: the trivial
// root r = 1 of the energy mismatch must stay outside.  A fast shock weaker
// than this (compression below 1 + 1e-6) is refused with kNoRoot.
constexpr double kCompressionBracketOffset = 1.0e-6;

// When the downstream normal-Alfven singularity r_A lies below the
// gas-dynamic limit (gamma+1)/(gamma-1), the bracket ends at
// lo + (r_A - lo)(1 - kAlfvenBracketMargin): just below the pole.
constexpr double kAlfvenBracketMargin = 1.0e-6;

void RequirePoint(double r_m, double theta_rad, const char* where) {
  Internal::RequirePositive(r_m, "r_m", where);
  Internal::RequireFinite(theta_rad, "theta_rad", where);
}

// Level function G = r - f r_s(theta', t) of the front (f = 1) or of the
// contact (f = f_c) with its gradient, normal, normal speed and distance.
LevelSetSample EvaluateLevelSet(const Parameters& p, bool contact, double r_m, double theta_rad,
                                double time_s, const char* where) {
  const Constants c = Internal::MakeConstants(p);
  RequirePoint(r_m, theta_rad, where);
  Internal::RequireTime(c, time_s, where);
  const LD f = contact ? c.fc : 1.0L;
  const LD r = r_m;
  const LD theta_prime = Internal::ShearedAngleLD(c, r, theta_rad);
  const Internal::Shape sh = Internal::EvaluateShape(c, theta_prime, time_s);
  const Internal::Gradient g = Internal::EvaluateGradient(c.kappa, f, r, sh.drs);
  LevelSetSample out;
  out.theta_prime_rad = static_cast<double>(theta_prime);
  out.surface_radius_m = static_cast<double>(f * sh.rs);
  out.G_m = static_cast<double>(r - f * sh.rs);
  out.dG_dr = static_cast<double>(g.gr);
  out.dG_dtheta_over_r = static_cast<double>(g.gth);
  out.dG_dt_m_s = static_cast<double>(-f * sh.drs_dt);
  out.gradient_norm = static_cast<double>(g.norm);
  out.normal_r = static_cast<double>(g.gr / g.norm);
  out.normal_theta = static_cast<double>(g.gth / g.norm);
  out.normal_speed_m_s = static_cast<double>(f * sh.drs_dt / g.norm);
  out.distance_m = static_cast<double>((r - f * sh.rs) / g.norm);
  return out;
}

}  // namespace

namespace Internal {

FrontData SolveFront(const Constants& c, LD theta_prime, LD time_s, const char* where) {
  const Shape sh = EvaluateShape(c, theta_prime, time_s);

  // ---- jump frame: unit normal n and normal speed V_s at the front point.
  // On the surface r = r_s the gradient of G_s is (1 + kappa r_s'/r_s,
  // -r_s'/r_s).  kUnshearedFront drops the kappa term: the frame of the
  // unsheared construction at the same parameter.
  const bool sheared_frame = c.sheared && c.rule == JumpNormalRule::kShearedFront;
  const Gradient grad = EvaluateGradient(sheared_frame ? c.kappa : 0.0L, 1.0L, sh.rs, sh.drs);
  const LD nr = grad.gr / grad.norm;
  const LD nth = grad.gth / grad.norm;
  const LD Vs = sh.drs_dt / grad.norm;  // -(dG/dt)/|grad G| with dG/dt = -d r_s/dt

  // ---- state 1: the wind at the front point (v = u0 e_r, B = B_r e_r).
  const Wind wind = EvaluateWind(c, sh.rs);

  // ---- planar frame of the jump roots: x = n, y = t = (-n_theta, n_r), z = e_phi.
  //   v.n = u0 n_r,   v.t = -u0 n_theta,   B.n = B_r n_r,   B.t = -B_r n_theta.
  const LD vx1 = c.u0 * nr;
  const LD vy1 = -c.u0 * nth + 0.0L;
  const LD Bn = wind.Br * nr;
  const LD By1 = -wind.Br * nth + 0.0L;

  FrontData out;
  out.theta_prime_rad = static_cast<double>(theta_prime);
  out.time_s = static_cast<double>(time_s);
  out.radius_m = static_cast<double>(sh.rs);
  out.dradius_dtheta_m = static_cast<double>(sh.drs);
  out.colatitude_rad = static_cast<double>(
      c.sheared ? theta_prime + c.kappa * std::log(sh.rs / c.r_ref) : theta_prime);
  out.normal_r = static_cast<double>(nr);
  out.normal_theta = static_cast<double>(nth);
  out.normal_speed_m_s = static_cast<double>(Vs);
  out.normal_is_geometric = !c.sheared || sheared_frame;

  out.upstream[kRho] = static_cast<double>(wind.rho);
  out.upstream[kPressure] = static_cast<double>(wind.p);
  out.upstream[kVr] = static_cast<double>(c.u0);
  out.upstream[kBr] = static_cast<double>(wind.Br);

  out.planar_upstream.rho_kg_m3 = out.upstream[kRho];
  out.planar_upstream.p_Pa = out.upstream[kPressure];
  out.planar_upstream.v_m_s = {static_cast<double>(vx1), static_cast<double>(vy1), 0.0};
  out.planar_upstream.Bt_T = {static_cast<double>(By1), 0.0};
  out.Bn_T = static_cast<double>(Bn);

  // ---- compression bracket.  The fast-shock root lies in
  // (1, min((gamma+1)/(gamma-1), r_A)), r_A = mu0 rho_1 u1^2 / B_n^2 being
  // the compression at which the downstream normal flow becomes Alfvenic.
  const double bracket_lo = 1.0 + kCompressionBracketOffset;
  double bracket_hi = static_cast<double>((c.gamma + 1.0L) / (c.gamma - 1.0L));
  {
    const LD u1 = static_cast<LD>(out.normal_speed_m_s) - out.planar_upstream.v_m_s[0];
    const LD bn = out.Bn_T;
    if (bn != 0.0L) {
      const LD r_alfven = c.mu0 * out.planar_upstream.rho_kg_m3 * u1 * u1 / (bn * bn);
      if (r_alfven > bracket_lo && r_alfven <= bracket_hi) {
        bracket_hi = static_cast<double>(
            bracket_lo + (r_alfven - bracket_lo) * (1.0L - kAlfvenBracketMargin));
      }
    }
  }

  try {
    out.shock = SolveFastShock(out.planar_upstream, out.Bn_T, out.normal_speed_m_s,
                               c.gamma_double, c.mu0_double, bracket_lo, bracket_hi);
  } catch (const ReferenceError& e) {
    throw ReferenceError(e.kind(), where,
                         "no fast-shock state at theta' = " + Fmt(theta_prime) + " rad, t = " +
                             Fmt(time_s) + " s (r_s = " + Fmt(sh.rs) + " m, n = (" + Fmt(nr) +
                             ", " + Fmt(nth) + "), V_s = " + Fmt(Vs) + " m/s): " + e.what());
  }
  const FastShockSolution& sol = out.shock;
  out.planar_downstream = sol.downstream;

  // The construction has no azimuthal component; the roots must agree.
  if (sol.downstream.v_m_s[2] != 0.0 || sol.downstream.Bt_T[1] != 0.0) {
    throw ReferenceError(ErrorKind::kInternalConsistency, where,
                         "the jump roots returned a non-zero azimuthal component: v_z = " +
                             Fmt(sol.downstream.v_m_s[2]) + " m/s, B_z = " +
                             Fmt(sol.downstream.Bt_T[1]) + " T");
  }

  // ---- state 2 back in (r, theta) components: a = a_x n + a_y t, i.e.
  //   a_r = a_x n_r - a_y n_theta,   a_theta = a_x n_theta + a_y n_r.
  const LD vx2 = sol.downstream.v_m_s[0];
  const LD vy2 = sol.downstream.v_m_s[1];
  const LD By2 = sol.downstream.Bt_T[0];
  const LD bn = out.Bn_T;  // the value the roots were given (continuous)
  out.downstream[kRho] = sol.downstream.rho_kg_m3;
  out.downstream[kPressure] = sol.downstream.p_Pa;
  out.downstream[kVr] = static_cast<double>(vx2 * nr - vy2 * nth);
  out.downstream[kVtheta] = static_cast<double>(vx2 * nth + vy2 * nr + 0.0L);
  out.downstream[kBr] = static_cast<double>(bn * nr - By2 * nth);
  out.downstream[kBtheta] = static_cast<double>(bn * nth + By2 * nr + 0.0L);

  // ---- state 3: state 2 with the density multiplied by D and the tag set.
  out.ejecta = out.downstream;
  out.ejecta[kRho] = static_cast<double>(c.D * static_cast<LD>(out.downstream[kRho]));
  out.ejecta[kTag] = 1.0;

  out.u1_m_s = sol.u1_m_s;
  out.u2_m_s = sol.u2_m_s;
  out.compression = sol.compression_ratio;
  // arccos(|B.n|/|B|) = atan2(|B.t|, |B.n|) for B = B.n n + B.t t.
  out.theta_Bn_rad = static_cast<double>(std::atan2(std::fabs(By1), std::fabs(Bn)));
  out.fast_speed_upstream_m_s = sol.cf1_m_s;
  out.fast_speed_downstream_m_s = sol.cf2_m_s;
  out.normal_alfven_speed_upstream_m_s = sol.vAn1_m_s;
  out.normal_alfven_speed_downstream_m_s = sol.vAn2_m_s;
  out.entropy_jump = sol.entropy_jump;
  out.residuals = sol.residuals;
  out.admissible_fast_shock = sol.IsAdmissibleFastShock();
  return out;
}

StatesLD ToStatesLD(const Constants& c, LD theta_prime, LD time_s, const FrontData& front,
                    const char* where) {
  if (!front.admissible_fast_shock) {
    throw ReferenceError(
        ErrorKind::kNonPhysicalState, where,
        "the jump at theta' = " + Fmt(theta_prime) + " rad, t = " + Fmt(time_s) +
            " s is not an admissible fast shock (compression " + Fmt(front.compression) +
            ", u1 = " + Fmt(front.u1_m_s) + " m/s, c_f1 = " +
            Fmt(front.fast_speed_upstream_m_s) + " m/s, entropy jump " +
            Fmt(front.entropy_jump) + ")");
  }
  const Shape sh = EvaluateShape(c, theta_prime, time_s);
  StatesLD s;
  s.rs = sh.rs;
  s.drs = sh.drs;
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    s.q2[k] = front.downstream[k];
    s.q3[k] = front.ejecta[k];
  }
  return s;
}

}  // namespace Internal

double ShearedAngle(const Parameters& p, double r_m, double theta_rad) {
  static const char* kWhere = "Manufactured::ShearedAngle";
  const Constants c = Internal::MakeConstants(p);
  RequirePoint(r_m, theta_rad, kWhere);
  return static_cast<double>(Internal::ShearedAngleLD(c, r_m, theta_rad));
}

double FrontRadius(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::FrontRadius";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  return static_cast<double>(Internal::EvaluateShape(c, theta_prime_rad, time_s).rs);
}

double FrontRadiusAngleDerivative(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::FrontRadiusAngleDerivative";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  return static_cast<double>(Internal::EvaluateShape(c, theta_prime_rad, time_s).drs);
}

double FrontRadiusTimeDerivative(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::FrontRadiusTimeDerivative";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  return static_cast<double>(Internal::EvaluateShape(c, theta_prime_rad, time_s).drs_dt);
}

double ContactRadius(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::ContactRadius";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  return static_cast<double>(c.fc * Internal::EvaluateShape(c, theta_prime_rad, time_s).rs);
}

LevelSetSample EvaluateFrontLevelSet(const Parameters& p, double r_m, double theta_rad,
                                     double time_s) {
  return EvaluateLevelSet(p, false, r_m, theta_rad, time_s,
                          "Manufactured::EvaluateFrontLevelSet");
}

LevelSetSample EvaluateContactLevelSet(const Parameters& p, double r_m, double theta_rad,
                                       double time_s) {
  return EvaluateLevelSet(p, true, r_m, theta_rad, time_s,
                          "Manufactured::EvaluateContactLevelSet");
}

FrontData ComputeFrontData(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::ComputeFrontData";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  return Internal::SolveFront(c, theta_prime_rad, time_s, kWhere);
}

ContactData ComputeContactData(const Parameters& p, double theta_prime_rad, double time_s) {
  static const char* kWhere = "Manufactured::ComputeContactData";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireFinite(theta_prime_rad, "theta_prime_rad", kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  const FrontData front = Internal::SolveFront(c, theta_prime_rad, time_s, kWhere);
  const Internal::Shape sh = Internal::EvaluateShape(c, theta_prime_rad, time_s);
  // Geometric normal of G_c = r - f_c r_s at the contact point r = f_c r_s:
  // grad G_c = (1 + kappa r_s'/r_s, -r_s'/r_s), the direction of the front
  // normal at the same parameter; V_c = f_c (d r_s/dt)/|grad G_c|.
  const LD rc = c.fc * sh.rs;
  const Internal::Gradient g = Internal::EvaluateGradient(c.kappa, c.fc, rc, sh.drs);
  const LD nr = g.gr / g.norm;
  const LD nth = g.gth / g.norm;
  ContactData out;
  out.theta_prime_rad = theta_prime_rad;
  out.time_s = time_s;
  out.radius_m = static_cast<double>(rc);
  out.dradius_dtheta_m = static_cast<double>(c.fc * sh.drs);
  out.colatitude_rad = static_cast<double>(
      c.sheared ? static_cast<LD>(theta_prime_rad) + c.kappa * std::log(rc / c.r_ref)
                : static_cast<LD>(theta_prime_rad));
  out.normal_r = static_cast<double>(nr);
  out.normal_theta = static_cast<double>(nth);
  out.normal_speed_m_s = static_cast<double>(c.fc * sh.drs_dt / g.norm);
  out.sheath = front.downstream;
  out.ejecta = front.ejecta;
  out.sheath_normal_velocity_m_s = static_cast<double>(
      static_cast<LD>(front.downstream[kVr]) * nr + static_cast<LD>(front.downstream[kVtheta]) * nth);
  out.ejecta_normal_velocity_m_s = static_cast<double>(
      static_cast<LD>(front.ejecta[kVr]) * nr + static_cast<LD>(front.ejecta[kVtheta]) * nth);
  return out;
}

}  // namespace AMPS::MHD::Reference::Manufactured
