// parameters.cpp -- parameter validation, derived constants and the wind of
// the manufactured reference field (see parameters.hpp).

#include "amps_mhd_reference_manufactured/parameters.hpp"

#include <cmath>
#include <limits>
#include <sstream>
#include <string>

#include "internal.hpp"

namespace AMPS::MHD::Reference::Manufactured {

namespace Internal {

std::string Fmt(LD value) {
  std::ostringstream os;
  os.precision(std::numeric_limits<LD>::max_digits10);
  os << value;
  return os.str();
}

void RequireFinite(double value, const char* name, const char* where) {
  if (!std::isfinite(value)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be finite, got " + Fmt(value));
  }
}

void RequirePositive(double value, const char* name, const char* where) {
  if (!std::isfinite(value) || !(value > 0.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be finite and > 0, got " + Fmt(value));
  }
}

Constants MakeConstants(const Parameters& p) {
  Validate(p);
  Constants c;
  c.gamma = p.gamma;
  c.mu0 = p.mu0_H_m;
  c.r0 = static_cast<LD>(p.r0_Rsun) * p.R_sun_m;
  c.rho0 = p.rho0_kg_m3;
  // p0 = rho0 GM / (3 r0): one third of the gravitational potential energy
  // density of the wind at r0 (a convenient, positive reference pressure).
  c.p0 = c.rho0 * p.GM_m3_s2 / (3.0L * c.r0);
  // B0 = sqrt(mu0 rho0) vA0: the radial field whose Alfven speed at r0 is vA0.
  c.B0 = std::sqrt(c.mu0 * c.rho0) * p.vA0_m_s;
  c.u0 = p.u0_m_s;
  c.R0 = static_cast<LD>(p.R0_Rsun) * p.R_sun_m;
  c.r_ref = c.R0;
  c.V = p.V_m_s;
  c.A = p.A;
  c.kappa = p.kappa;
  c.fc = p.f_c;
  c.D = p.D;
  c.nw = p.n_w;
  c.gamma_double = p.gamma;
  c.mu0_double = p.mu0_H_m;
  c.sheared = p.kappa != 0.0;
  c.rule = p.jump_normal_rule;
  if (!std::isfinite(c.p0) || !(c.p0 > 0.0L) || !std::isfinite(c.B0) || !(c.B0 > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, "Manufactured::Validate",
                         "derived wind constants are not finite and positive: p0 = " +
                             Fmt(c.p0) + " Pa, B0 = " + Fmt(c.B0) + " T");
  }
  return c;
}

void RequireTime(const Constants& c, double time_s, const char* where) {
  RequireFinite(time_s, "time_s", where);
  const LD radius_scale = c.R0 + c.V * static_cast<LD>(time_s);
  if (!(radius_scale > 0.0L) || !std::isfinite(radius_scale)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "the front has no positive radius at t = " + Fmt(time_s) +
                             " s: R0 + V t = " + Fmt(radius_scale) + " m");
  }
}

}  // namespace Internal

const char* ComponentName(std::size_t component) noexcept {
  switch (component) {
    case kRho: return "rho";
    case kPressure: return "p";
    case kVr: return "v_r";
    case kVtheta: return "v_theta";
    case kVphi: return "v_phi";
    case kBr: return "B_r";
    case kBtheta: return "B_theta";
    case kBphi: return "B_phi";
    case kTag: return "C";
    default: return "?";
  }
}

void Validate(const Parameters& p) {
  static const char* kWhere = "Manufactured::Validate";
  using Internal::Fmt;
  using Internal::RequireFinite;
  using Internal::RequirePositive;
  RequirePositive(p.R_sun_m, "R_sun_m", kWhere);
  RequirePositive(p.GM_m3_s2, "GM_m3_s2", kWhere);
  RequireFinite(p.gamma, "gamma", kWhere);
  if (!(p.gamma > 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "gamma must be > 1, got " + Fmt(p.gamma));
  }
  RequirePositive(p.mu0_H_m, "mu0_H_m", kWhere);
  RequirePositive(p.r0_Rsun, "r0_Rsun", kWhere);
  RequirePositive(p.rho0_kg_m3, "rho0_kg_m3", kWhere);
  RequireFinite(p.u0_m_s, "u0_m_s", kWhere);
  if (!(p.u0_m_s >= 0.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "u0_m_s must be >= 0 (outward wind), got " + Fmt(p.u0_m_s));
  }
  RequirePositive(p.vA0_m_s, "vA0_m_s", kWhere);
  RequirePositive(p.R0_Rsun, "R0_Rsun", kWhere);
  RequirePositive(p.V_m_s, "V_m_s", kWhere);
  RequireFinite(p.A, "A", kWhere);
  if (!(p.A >= 0.0) || !(p.A < 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "A must satisfy 0 <= A < 1 (positive front radius), got " + Fmt(p.A));
  }
  RequireFinite(p.kappa, "kappa", kWhere);
  RequireFinite(p.f_c, "f_c", kWhere);
  if (!(p.f_c > 0.0) || !(p.f_c < 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "f_c must satisfy 0 < f_c < 1 (contact inside the front), got " +
                             Fmt(p.f_c));
  }
  RequirePositive(p.D, "D", kWhere);
  RequirePositive(p.n_w, "n_w", kWhere);
  if (p.jump_normal_rule != JumpNormalRule::kUnshearedFront &&
      p.jump_normal_rule != JumpNormalRule::kShearedFront) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "unknown jump_normal_rule");
  }
}

double WindReferenceRadius_m(const Parameters& p) {
  return static_cast<double>(Internal::MakeConstants(p).r0);
}

double FrontInitialRadius_m(const Parameters& p) {
  return static_cast<double>(Internal::MakeConstants(p).R0);
}

double WindReferencePressure_Pa(const Parameters& p) {
  return static_cast<double>(Internal::MakeConstants(p).p0);
}

double WindReferenceField_T(const Parameters& p) {
  return static_cast<double>(Internal::MakeConstants(p).B0);
}

Primitive WindState(const Parameters& p, double r_m) {
  static const char* kWhere = "Manufactured::WindState";
  const Internal::Constants c = Internal::MakeConstants(p);
  Internal::RequirePositive(r_m, "r_m", kWhere);
  const Internal::Wind w = Internal::EvaluateWind(c, r_m);
  Primitive q{};
  q[kRho] = static_cast<double>(w.rho);
  q[kPressure] = static_cast<double>(w.p);
  q[kVr] = static_cast<double>(c.u0);
  q[kBr] = static_cast<double>(w.Br);
  return q;
}

}  // namespace AMPS::MHD::Reference::Manufactured
