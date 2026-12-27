// tests/support/oracle_adapter.cpp -- maps the independent reference library
// (reference/, AMPS::MHD::Reference, exceptions) onto the solver's SI types
// (AMPS::MHD::Primitive, Result<T>).  This is the ONLY translation unit that
// sees both sides; it performs no physics of its own.
#include <cmath>
#include <string>

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference/planar_jump.hpp"
#include "test_support.hpp"

namespace AMPS::MHD::TestSupport {

namespace R = AMPS::MHD::Reference;

namespace {

// E1 fixture-unit upstream state for BDAY-PMHD01/02 and the frozen shock
// speed.  Compression brackets 2.2 < r < 2.8 (E1).
constexpr double kRho1 = 1.0, kP1 = 0.18, kVy1 = 0.1, kVz1 = -0.05, kBy1 = 0.8, kBz1 = 0.4;
constexpr double kShockSpeed = 2.6;
constexpr double kBracketLo = 2.2, kBracketHi = 2.8;

Primitive FromReference(const R::PlanarPrimitiveSI& q) {
  Primitive p;
  p.rho = q.rho_kg_m3;
  p.p = q.p_Pa;
  p.v = {q.v_m_s[0], q.v_m_s[1], q.v_m_s[2]};
  p.B = {0.0, q.Bt_T[0], q.Bt_T[1]};
  return p;
}

}  // namespace

Result<ExactJump> FastShockOracle(const Planar::Units& u, double bn_units, double gamma) {
  try {
    R::PlanarPrimitiveSI up;
    up.rho_kg_m3 = kRho1 * u.d_kg_m3;
    up.p_Pa = kP1 * u.p_Pa();
    up.v_m_s = {0.0, kVy1 * u.u_m_s, kVz1 * u.u_m_s};
    up.Bt_T = {kBy1 * u.B_T(), kBz1 * u.B_T()};
    const double bn = bn_units * u.B_T();
    const R::FastShockSolution s =
        R::SolveFastShock(up, bn, kShockSpeed * u.u_m_s, gamma, u.mu0, kBracketLo, kBracketHi);
    if (!s.IsAdmissibleFastShock())
      return MakeError(Code::nonphysical, "FastShockOracle", "oracle root is not an admissible fast shock");
    ExactJump j;
    j.left = FromReference(s.downstream);  // shock moves toward +x: downstream on the left
    j.right = FromReference(s.upstream);
    j.Bx_T = bn;
    j.speed_m_s = s.shock_speed_m_s;
    j.compression = s.compression_ratio;
    j.max_residual = s.residuals.max_normalized;
    return j;
  } catch (const R::ReferenceError& e) {
    return MakeError(Code::nonphysical, "FastShockOracle", std::string(R::ToString(e.kind())) + ": " + e.what());
  }
}

ExactJump ContactOracle(const Planar::Units& u) {
  // E1: B_x = 0.57, common p = 0.18, v = (0.55, 0.1, -0.05), B_t = (0.8, 0.4),
  // densities 2.4 (left) and 1 (right); the exact solution translates at v_x.
  ExactJump j;
  j.left = u.Scaled(2.4, 0.18, 0.55, 0.1, -0.05, 0.8, 0.4);
  j.right = u.Scaled(1.0, 0.18, 0.55, 0.1, -0.05, 0.8, 0.4);
  j.Bx_T = 0.57 * u.B_T();
  j.speed_m_s = 0.55 * u.u_m_s;
  j.compression = 2.4;
  return j;
}

Result<SuddenPistonExact> SuddenPistonOracle(double gamma, double rho1, double p1, double U) {
  try {
    const R::SuddenPistonSolution s = R::SuddenPistonShock(gamma, rho1, p1, U);
    SuddenPistonExact e;
    e.mach = s.mach;
    e.shock_speed_m_s = s.shock_speed_m_s;
    e.rho2 = s.rho2_kg_m3;
    e.p2 = s.p2_Pa;
    return e;
  } catch (const R::ReferenceError& e) {
    return MakeError(Code::nonphysical, "SuddenPistonOracle", std::string(R::ToString(e.kind())) + ": " + e.what());
  }
}

Result<FrontLocation> LocateFront(const std::vector<double>& x_m, const std::vector<double>& rho,
                                  double rho_ambient) {
  try {
    const R::LeadingFront f = R::LocateLeadingFront(x_m, rho, rho_ambient);
    FrontLocation out;
    out.position_m = f.position_m;
    out.rho_post = f.rho_post_kg_m3;
    out.transition_faces = static_cast<int>(f.transition_faces);
    return out;
  } catch (const R::ReferenceError& e) {
    return MakeError(Code::missing_coverage, "LocateFront", std::string(R::ToString(e.kind())) + ": " + e.what());
  }
}

}  // namespace AMPS::MHD::TestSupport
