// planar.cpp -- planar problem pack (see amps_mhd/problems/planar.hpp).
#include "amps_mhd/problems/planar.hpp"

#include <algorithm>
#include <cmath>

namespace AMPS::MHD::Planar {

namespace {
// pi to binary64 precision (M_PI is not ISO C++).
constexpr double kPi = 3.14159265358979323846;
}  // namespace

double Units::B_T() const { return std::sqrt(mu0 * p_Pa()); }

std::array<double, kComponents> Units::component_scale() const {
  const double du = d_kg_m3 * u_m_s;
  return {d_kg_m3, du, du, du, B_T(), B_T(), p_Pa()};
}

Primitive Units::Scaled(double rho, double p, double vx, double vy, double vz, double by,
                        double bz) const {
  Primitive q;
  q.rho = rho * d_kg_m3;
  q.p = p * p_Pa();
  q.v = {vx * u_m_s, vy * u_m_s, vz * u_m_s};
  q.B = {0.0, by * B_T(), bz * B_T()};
  return q;
}

PlanarCells StepCells(const StepProblem& p, double xj_m, int cells, double gamma, double mu0) {
  PlanarCells c;
  const double dx = p.length_m / cells;
  const auto L = CellIntegrals(p.left, p.Bx_T, dx, gamma, mu0);
  const auto R = CellIntegrals(p.right, p.Bx_T, dx, gamma, mu0);
  for (int k = 0; k < kComponents; ++k) c.q[k].resize(cells);
  for (int i = 0; i < cells; ++i) {
    // Exact fraction of cell i lying left of the jump.  For a face-aligned
    // jump this is exactly 0 or 1; otherwise one cut cell gets a mixture.
    const double f = std::clamp(xj_m / dx - i, 0.0, 1.0);
    for (int k = 0; k < kComponents; ++k) c.q[k][i] = f * L[k] + (1.0 - f) * R[k];
  }
  return c;
}

PlanarConfig StepConfig(const StepProblem& p, int cells, double gamma, double mu0) {
  PlanarConfig c;
  c.cells = cells;
  c.length_m = p.length_m;
  c.gamma = gamma;
  c.mu0 = mu0;
  c.Bx_T = p.Bx_T;
  c.left.kind = PlanarBoundary::Kind::exterior;
  c.left.exterior = p.left;
  c.left.exterior.B.x = p.Bx_T;
  c.right.kind = PlanarBoundary::Kind::exterior;
  c.right.exterior = p.right;
  c.right.exterior.B.x = p.Bx_T;
  return c;
}

Primitive PistonProblem::ambient() const {
  Primitive q;
  q.rho = rho1_kg_m3;
  q.p = p1_Pa();
  q.v = {0.0, 0.0, 0.0};
  q.B = {Bn_T, 0.0, 0.0};
  return q;
}

// Sudden start: w = U for t >= 0 (the impulsive start acts at t = 0+; the
// first stage at t = 0 already sees the moving wall).  Ramp (§9.3):
//   w = U sin^2(pi t / (2 T_r)) for t <= T_r, U afterwards,
//   x_w = U [t/2 - T_r sin(pi t / T_r) / (2 pi)] for t <= T_r,
//   x_w = U (t - T_r/2) afterwards.
// Both expressions are continuous with continuous speed and acceleration at
// t = 0 and t = T_r; the integrator lands exactly on T_r (knot).
double PistonProblem::speed(double t) const {
  if (ramp_s <= 0.0 || t >= ramp_s) return U_m_s;
  if (t <= 0.0) return 0.0;
  const double s = std::sin(kPi * t / (2.0 * ramp_s));
  return U_m_s * s * s;
}

double PistonProblem::displacement(double t) const {
  if (t <= 0.0) return 0.0;
  if (ramp_s <= 0.0) return U_m_s * t;
  if (t >= ramp_s) return U_m_s * (t - 0.5 * ramp_s);
  return U_m_s * (0.5 * t - ramp_s * std::sin(kPi * t / ramp_s) / (2.0 * kPi));
}

PlanarCells PistonCells(const PistonProblem& p, int cells, double mu0) {
  PlanarCells c;
  const double dx = p.length_m / cells;
  const auto A = CellIntegrals(p.ambient(), p.Bn_T, dx, p.gamma, mu0);
  for (int k = 0; k < kComponents; ++k) c.q[k].assign(cells, A[k]);
  return c;
}

PlanarConfig PistonConfig(const PistonProblem& p, int cells, double mu0) {
  PlanarConfig c;
  c.cells = cells;
  c.length_m = p.length_m;
  c.origin_m = 0.0;
  c.gamma = p.gamma;
  c.mu0 = mu0;
  c.Bx_T = p.Bn_T;
  c.left.kind = PlanarBoundary::Kind::moving_wall;
  c.right.kind = PlanarBoundary::Kind::exterior;
  c.right.exterior = p.ambient();
  const PistonProblem copy = p;
  c.motion.speed = [copy](double t) { return copy.speed(t); };
  c.motion.displacement = [copy](double t) { return copy.displacement(t); };
  if (p.ramp_s > 0.0) c.knots_s.push_back(p.ramp_s);
  return c;
}

const std::vector<std::string>& AllowedProblems() {
  // Part 1 of decision 01 (granted 2026-12-18): planar pack only.
  static const std::vector<std::string> names = {"planar-step", "planar-piston"};
  return names;
}

Status CheckAllowed(const std::string& problem) {
  const auto& names = AllowedProblems();
  if (std::find(names.begin(), names.end(), problem) != names.end()) return Status::Ok();
  return MakeError(Code::unsupported, "Planar::CheckAllowed",
                   "problem '" + problem +
                       "' is not in the part-1 allowlist (planar pack only; other packs "
                       "await the owner's part-2 decision)");
}

}  // namespace AMPS::MHD::Planar
