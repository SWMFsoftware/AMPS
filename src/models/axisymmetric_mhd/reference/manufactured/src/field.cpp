// field.cpp -- the manufactured field at a point, sharp and smeared (see
// field.hpp).  The defining formulas live in internal.hpp.

#include "amps_mhd_reference_manufactured/field.hpp"

#include <cmath>
#include <string>

#include "internal.hpp"

namespace AMPS::MHD::Reference::Manufactured {

namespace {

using Internal::Constants;
using Internal::Fmt;
using Internal::LD;

void RequirePoint(double r_m, double theta_rad, const char* where) {
  Internal::RequirePositive(r_m, "r_m", where);
  Internal::RequireFinite(theta_rad, "theta_rad", where);
}

// Region from the signs of the two level functions at radius r for the front
// radius rs of the point's theta': upstream G_s > 0, ejecta G_c < 0, sheath
// otherwise.
Region RegionOf(const Constants& c, LD r, LD rs) {
  if (r - rs > 0.0L) return Region::kUpstream;
  if (r - c.fc * rs < 0.0L) return Region::kEjecta;
  return Region::kSheath;
}

// The smeared field for the states of the point's theta'; shared body of the
// public overloads.
SmearedSample EvaluateWithFront(const Constants& c, double h, double r_m, double theta_prime_rad,
                                const FrontData& front, const char* where) {
  Internal::RequirePositive(h, "h", where);
  const Internal::StatesLD s =
      Internal::ToStatesLD(c, theta_prime_rad, front.time_s, front, where);
  LD q[kComponentCount];
  Internal::Weights w;
  Internal::EvaluateSmeared(c, h, r_m, s, q, &w);
  SmearedSample out;
  for (std::size_t k = 0; k < kComponentCount; ++k) out.q[k] = static_cast<double>(q[k]);
  out.theta_prime_rad = theta_prime_rad;
  out.front_distance_m = static_cast<double>(w.ds);
  out.contact_distance_m = static_cast<double>(w.dc);
  out.front_half_width_m = static_cast<double>(w.ws);
  out.contact_half_width_m = static_cast<double>(w.wc);
  out.front_weight = static_cast<double>(w.ss);
  out.contact_weight = static_cast<double>(w.sc);
  if (!std::isfinite(out.q[kRho]) || !(out.q[kRho] > 0.0) || !std::isfinite(out.q[kPressure]) ||
      !(out.q[kPressure] > 0.0)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, where,
                         "the smeared field is not admissible at r = " + Fmt(r_m) +
                             " m, theta' = " + Fmt(theta_prime_rad) + " rad: rho = " +
                             Fmt(out.q[kRho]) + " kg/m^3, p = " + Fmt(out.q[kPressure]) + " Pa");
  }
  return out;
}

// Checks that `front` belongs to the sheared angle of the point and to a
// valid time; returns that angle.
double RequireMatchingFront(const Parameters& p, const Constants& c, double r_m,
                            double theta_rad, const FrontData& front, const char* where) {
  RequirePoint(r_m, theta_rad, where);
  Internal::RequireTime(c, front.time_s, where);
  const double theta_prime = ShearedAngle(p, r_m, theta_rad);
  if (front.theta_prime_rad != theta_prime) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "the front data belong to theta' = " + Fmt(front.theta_prime_rad) +
                             " rad, the point has theta' = " + Fmt(theta_prime) + " rad");
  }
  return theta_prime;
}

}  // namespace

Region ClassifyPoint(const Parameters& p, double r_m, double theta_rad, double time_s) {
  static const char* kWhere = "Manufactured::ClassifyPoint";
  const Constants c = Internal::MakeConstants(p);
  RequirePoint(r_m, theta_rad, kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  const LD theta_prime = Internal::ShearedAngleLD(c, r_m, theta_rad);
  return RegionOf(c, r_m, Internal::EvaluateShape(c, theta_prime, time_s).rs);
}

SharpStates ComputeSharpStates(const Parameters& p, double r_m, double theta_rad,
                               double time_s) {
  static const char* kWhere = "Manufactured::ComputeSharpStates";
  const Constants c = Internal::MakeConstants(p);
  RequirePoint(r_m, theta_rad, kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  SharpStates out;
  out.theta_prime_rad = ShearedAngle(p, r_m, theta_rad);
  const FrontData front = Internal::SolveFront(c, out.theta_prime_rad, time_s, kWhere);
  // ToStatesLD enforces the admissibility of the jump.
  Internal::ToStatesLD(c, out.theta_prime_rad, time_s, front, kWhere);
  out.wind = WindState(p, r_m);
  out.downstream = front.downstream;
  out.ejecta = front.ejecta;
  out.region = ClassifyPoint(p, r_m, theta_rad, time_s);
  return out;
}

Primitive SharpField(const Parameters& p, double r_m, double theta_rad, double time_s) {
  const SharpStates s = ComputeSharpStates(p, r_m, theta_rad, time_s);
  switch (s.region) {
    case Region::kUpstream: return s.wind;
    case Region::kSheath: return s.downstream;
    case Region::kEjecta: return s.ejecta;
  }
  throw ReferenceError(ErrorKind::kInternalConsistency, "Manufactured::SharpField",
                       "unknown region");
}

Primitive SmearedField(const Parameters& p, double h, double r_m, double theta_rad,
                       double time_s) {
  static const char* kWhere = "Manufactured::SmearedField";
  const Constants c = Internal::MakeConstants(p);
  RequirePoint(r_m, theta_rad, kWhere);
  Internal::RequireTime(c, time_s, kWhere);
  Internal::RequirePositive(h, "h", kWhere);
  const double theta_prime = ShearedAngle(p, r_m, theta_rad);
  const FrontData front = Internal::SolveFront(c, theta_prime, time_s, kWhere);
  return EvaluateWithFront(c, h, r_m, theta_prime, front, kWhere).q;
}

Primitive SmearedField(const Parameters& p, double h, double r_m, double theta_rad,
                       const FrontData& front) {
  static const char* kWhere = "Manufactured::SmearedField";
  const Constants c = Internal::MakeConstants(p);
  const double theta_prime = RequireMatchingFront(p, c, r_m, theta_rad, front, kWhere);
  return EvaluateWithFront(c, h, r_m, theta_prime, front, kWhere).q;
}

SmearedSample EvaluateSmearedField(const Parameters& p, double h, double r_m, double theta_rad,
                                   const FrontData& front) {
  static const char* kWhere = "Manufactured::EvaluateSmearedField";
  const Constants c = Internal::MakeConstants(p);
  const double theta_prime = RequireMatchingFront(p, c, r_m, theta_rad, front, kWhere);
  return EvaluateWithFront(c, h, r_m, theta_prime, front, kWhere);
}

}  // namespace AMPS::MHD::Reference::Manufactured
