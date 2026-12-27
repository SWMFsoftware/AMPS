// gas_riemann.cpp -- public wrappers of the exact ideal-gas Riemann kernels
// (validation + conversion from density to specific volume).

#include "amps_mhd_reference/gas_riemann.hpp"

#include <cmath>
#include <sstream>
#include <string>

#include "gas_riemann_core.hpp"

namespace AMPS::MHD::Reference {
namespace {

void ValidateGasState(const GasState1D& s, const char* label,
                      const char* where) {
  if (!std::isfinite(s.rho_kg_m3) || !(s.rho_kg_m3 > 0.0) ||
      !std::isfinite(s.p_Pa) || !(s.p_Pa > 0.0) || !std::isfinite(s.v_m_s)) {
    std::ostringstream os;
    os.precision(17);
    os << label << " state must have finite rho > 0, p > 0 and finite v; got rho="
       << s.rho_kg_m3 << " v=" << s.v_m_s << " p=" << s.p_Pa;
    throw ReferenceError(ErrorKind::kInvalidInput, where, os.str());
  }
}

void ValidateGamma(double gamma, const char* where) {
  if (!std::isfinite(gamma) || !(gamma > 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "gamma must be finite and > 1");
  }
}

}  // namespace

GasRiemannStar SolveGasRiemannStar(const GasState1D& left,
                                   const GasState1D& right, double gamma) {
  static const char* kWhere = "SolveGasRiemannStar";
  ValidateGamma(gamma, kWhere);
  ValidateGasState(left, "left", kWhere);
  ValidateGasState(right, "right", kWhere);
  const detail::IdealGasConstants g(gamma);
  const detail::StarResult r = detail::SolveStar(
      1.0 / left.rho_kg_m3, left.v_m_s, left.p_Pa, 1.0 / right.rho_kg_m3,
      right.v_m_s, right.p_Pa, g, kWhere);
  GasRiemannStar out;
  out.p_Pa = r.p;
  out.u_m_s = r.u;
  out.newton_iterations = r.iterations;
  out.trivial = r.trivial;
  return out;
}

PistonFaceSolution SolvePistonFace(const GasState1D& gas_right_of_wall,
                                   double wall_velocity_m_s, double gamma) {
  static const char* kWhere = "SolvePistonFace";
  ValidateGamma(gamma, kWhere);
  ValidateGasState(gas_right_of_wall, "gas", kWhere);
  if (!std::isfinite(wall_velocity_m_s)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "wall velocity must be finite");
  }
  const detail::IdealGasConstants g(gamma);
  const detail::PistonFaceResult r = detail::SolvePistonFaceLagrangian(
      1.0 / gas_right_of_wall.rho_kg_m3, gas_right_of_wall.v_m_s,
      gas_right_of_wall.p_Pa, wall_velocity_m_s, g, kWhere);
  PistonFaceSolution out;
  out.p_Pa = r.p;
  out.rho_star_kg_m3 = 1.0 / r.tau_star;
  out.max_lagrangian_speed = r.max_speed;
  out.shock = r.shock;
  return out;
}

}  // namespace AMPS::MHD::Reference
