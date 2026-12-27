// riemann.cpp -- the face-solver front end (see riemann.hpp and
// face_solver.hpp): validation, reduction to a stationary face in Heaviside
// units, dispatch to the selected FaceSolver, checks of its answer, and the
// moving-face (Galilean) transform back to the inertial SI flux.  Also the
// exact physical flux and the moving reflecting wall.
//
// Internal units: between ToLocal and ToInertial the magnetic field is
// carried as b = B / sqrt(mu0) (units of sqrt(Pa)), so magnetic pressure is
// b^2/2 and the solver formulas match Miyoshi & Kusano (2005) literally.  All
// velocities handed to a solver are face-rest-frame velocities.
//
// The HLL and HLLD formulas formerly in this file now live in src/solvers/
// (moved unchanged; results are bit-identical).
#include "amps_mhd/riemann.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace AMPS::MHD {

namespace {

using Vec7 = FaceFrameVector;
using Local = FaceFrameState;

bool AllFinite(const Vec7& a) {
  for (double x : a)
    if (!std::isfinite(x)) return false;
  return true;
}

// Map a face-frame flux in Heaviside units to the inertial flux through the
// moving face in SI (see header).
FaceFlux ToInertial(const Vec7& F, double w, double sqrt_mu0) {
  FaceFlux out;
  out.mass = F[0];
  out.momentum = {F[1] + w * F[0], F[2], F[3]};
  out.energy = F[4] + w * F[1] + 0.5 * w * w * F[0];
  out.induction_t1 = F[5] * sqrt_mu0;
  out.induction_t2 = F[6] * sqrt_mu0;
  return out;
}

Local ToLocal(const Primitive& q, double w, double inv_sqrt_mu0) {
  return {q.rho, q.v.x - w, q.v.y, q.v.z, q.p, q.B.y * inv_sqrt_mu0, q.B.z * inv_sqrt_mu0};
}

}  // namespace

FaceFlux PhysicalFlux(const Primitive& q, double Bn_T, double w, double gamma, double mu0) {
  const double s = std::sqrt(mu0);
  const Local L = ToLocal(q, w, 1.0 / s);
  FaceFlux f = ToInertial(FaceFramePhysicalFlux(L, Bn_T / s, gamma), w, s);
  f.branch = Branch::left_exterior;
  return f;
}

Result<FaceFlux> SolveFace(const FaceInput& in, const SolverOptions& opt) {
  if (!opt.solver) return MakeError(Code::invalid_input, "SolveFace", "no face solver selected");
  // Options must be finite: an infinite mu0 would otherwise pass the sign
  // test and turn the SI induction flux (Heaviside value * sqrt(mu0)) into NaN.
  if (!(std::isfinite(opt.gamma) && opt.gamma > 1.0) || !(std::isfinite(opt.mu0) && opt.mu0 > 0.0))
    return MakeError(Code::invalid_input, "SolveFace", "gamma must be finite and exceed 1; mu0 finite and positive");
  if (!Admissible(in.minus) || !Admissible(in.plus))
    return MakeError(Code::nonphysical, "SolveFace", "inadmissible face state (rho, p > 0, finite)");
  if (!std::isfinite(in.Bn_T) || !std::isfinite(in.face_speed_m_s))
    return MakeError(Code::nonphysical, "SolveFace", "non-finite normal field or face speed");
  const double s = std::sqrt(opt.mu0);
  const double w = in.face_speed_m_s;
  FaceFrameProblem problem;
  problem.minus = ToLocal(in.minus, w, 1.0 / s);
  problem.plus = ToLocal(in.plus, w, 1.0 / s);
  problem.bn = in.Bn_T / s;
  problem.gamma = opt.gamma;

  auto r = opt.solver->Solve(problem);
  if (!r.ok()) return r.error();
  const FaceFrameFlux& fan = r.value();
  // The answer is checked here for every solver (contract in face_solver.hpp).
  if (!AllFinite(fan.flux))
    return MakeError(Code::nonphysical, "SolveFace", "non-finite face flux");
  if (!(std::isfinite(fan.S_left) && std::isfinite(fan.S_right) && fan.S_left <= fan.S_right &&
        std::isfinite(fan.S_contact)))
    return MakeError(Code::nonphysical, "SolveFace",
                     "solver '" + opt.solver->Name() + "' returned non-finite or unordered wave speeds");
  FaceFlux out = ToInertial(fan.flux, w, s);
  out.S_left = fan.S_left;
  out.S_right = fan.S_right;
  out.S_contact = fan.S_contact;
  out.max_signal_speed = std::max(std::fabs(fan.S_left), std::fabs(fan.S_right));
  out.branch = fan.branch;
  out.fallback = fan.fallback;
  out.degenerate_limit = fan.degenerate_limit;
  if (fan.uct.provided) {
    if (!(std::isfinite(fan.uct.a_minus) && std::isfinite(fan.uct.a_plus) && std::isfinite(fan.uct.d_minus) &&
          std::isfinite(fan.uct.d_plus)))
      return MakeError(Code::nonphysical, "SolveFace",
                       "solver '" + opt.solver->Name() + "' returned non-finite constrained-transport coefficients");
    out.uct = fan.uct;
  } else {
    out.uct = HllUctCoefficients(fan.S_left, fan.S_right);  // provided stays false
  }
  return out;
}

Result<FaceFlux> SolveMovingWall(const Primitive& interior, double Bn_T, double w,
                                 const SolverOptions& opt, double* discarded) {
  // Invalid data first (a NaN tangential component is a nonphysical state,
  // not an unsupported configuration), then the supported-geometry check.
  if (!Admissible(interior) || !std::isfinite(Bn_T) || !std::isfinite(w))
    return MakeError(Code::nonphysical, "SolveMovingWall", "inadmissible interior state, field or wall speed");
  if (interior.v.y != 0.0 || interior.v.z != 0.0 || interior.B.y != 0.0 || interior.B.z != 0.0)
    return MakeError(Code::unsupported, "SolveMovingWall",
                     "moving wall supports only vanishing tangential velocity and field");
  // Mirror image in the wall rest frame: relative normal velocity reversed,
  // so the lab-frame mirror velocity is 2w - v_n.
  Primitive mirror = interior;
  mirror.v.x = 2.0 * w - interior.v.x;
  FaceInput in;
  in.minus = mirror;
  in.plus = interior;
  in.Bn_T = Bn_T;
  in.face_speed_m_s = w;
  auto r = SolveFace(in, opt);
  if (!r.ok()) return r;
  FaceFlux f = r.value();
  // Recover the face-frame normal momentum flux F'_mn = G_mn - w G_rho and
  // the face-frame energy flux F'_E = G_E - w F'_mn - w^2 G_rho / 2.
  const double Fmn = f.momentum.x - w * f.mass;
  const double FE = f.energy - w * Fmn - 0.5 * w * w * f.mass;
  // The wall gas pressure implied by the solver's normal stress
  // (B_t = 0 at the wall): p_wall = F'_mn + Bn^2/(2 mu0).  For a wall
  // receding faster than the mirror-state HLL fan can represent, the
  // approximate stress p - rho |w| c_f (Davis bounds) becomes nonpositive;
  // that is refused rather than returned as a tension on the wall.
  const double p_wall = Fmn + 0.5 * Bn_T * Bn_T / opt.mu0;
  if (!(p_wall > 0.0))
    return MakeError(Code::nonphysical, "SolveMovingWall",
                     "nonpositive approximate wall pressure (receding wall too fast for the mirror-state solver)");
  // Round-off replaced by the exact wall condition, made dimensionless with
  // the interior state's flux scales (s = max face-frame signal speed):
  //   max( |G_rho| / (rho s),  |F'_E| / (e s) ),
  //   e = rho s^2 / 2 + gamma p / (gamma - 1) + Bn^2 / mu0.
  if (discarded) {
    const double sp = f.max_signal_speed;
    const double e = 0.5 * interior.rho * sp * sp + opt.gamma * interior.p / (opt.gamma - 1.0) +
                     Bn_T * Bn_T / opt.mu0;
    *discarded = std::max(std::fabs(f.mass) / (interior.rho * sp), std::fabs(FE) / (e * sp));
  }
  // Exact impermeable wall: zero mass flux, zero face-frame energy flux;
  // the only inertial energy flux is the wall work rate w * F'_mn, where
  // F'_mn = p_wall + B_t^2/(2mu0) - Bn^2/(2mu0) = p_wall - Bn^2/(2 mu0) here.
  f.mass = 0.0;
  f.momentum = {Fmn, 0.0, 0.0};
  f.energy = w * Fmn;
  f.induction_t1 = 0.0;
  f.induction_t2 = 0.0;
  return f;
}

}  // namespace AMPS::MHD
