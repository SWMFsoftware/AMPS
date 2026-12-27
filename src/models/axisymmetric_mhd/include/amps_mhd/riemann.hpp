// amps_mhd/riemann.hpp
//
// Pure face kernel: approximate Riemann solvers for ideal MHD at one face in
// its local orthonormal frame (proposal draft 3.1, §7 and Appendix A3).
//
// Frame and component convention
//   The caller supplies both face states with vector components already
//   rotated into the right-handed local frame (n, t1, t2): Vec3::x is the
//   component along the face normal n (pointing from the "minus" state to the
//   "plus" state), Vec3::y along t1 and Vec3::z along t2.  The normal field is
//   single-valued at a face: `Bn_T` is authoritative and the B.x members of the
//   two states are ignored (constrained transport and the 1-D planar column
//   both guarantee one shared normal field).
//
// Moving faces
//   A face may translate along n with speed `face_speed_m_s` (w) in the
//   inertial frame in which the state velocities are given.  The kernel
//   solves the Riemann problem in the face rest frame (velocities v - w n,
//   Galilean invariance of non-relativistic MHD) and returns the inertial
//   conservative flux through the MOVING face, i.e. F(U) - w U, via
//     G_rho = F'_rho,  G_m = F'_m + w n F'_rho,
//     G_E   = F'_E + w F'_{m,n} + w^2 F'_rho / 2,
//     G_Bt  = F'_Bt  (the tangential induction flux (u-w)B_t - B_n v_t),
//   where primes denote face-frame fluxes (A3).  Magnetic energy is Galilean
//   invariant in non-relativistic MHD, so no extra magnetic term appears.
//
// Units of the returned flux densities (per unit face area per unit time):
//   mass kg m^-2 s^-1, momentum Pa (= kg m^-1 s^-2), energy W m^-2,
//   tangential induction T m s^-1 (flux of B_t1, B_t2 across the face).
//   The flux of the normal field is identically zero and is not returned.
//
// Solvers
//   The approximate Riemann solver is an object implementing FaceSolver
//   (face_solver.hpp), selected by SolverOptions::solver.  SolveFace is the
//   front end: it validates the request, reduces it to a stationary face in
//   Heaviside units, calls the solver and applies the moving-face transform
//   above.  Built-in solvers (face_solver.hpp, src/solvers/):
//   * "hll"  HLL [Harten, Lax & van Leer 1983] with Davis bounds
//       S_L = min(u_L - c_fL, u_R - c_fR),  S_R = max(u_L + c_fL, u_R + c_fR).
//   * "hlld" HLLD [Miyoshi & Kusano 2005, JCP 208, 315] five-wave solver with
//     the same outer bounds, documented degenerate limits and a FLAGGED HLL
//     substitute for singular, unordered or nonphysical intermediate states.
//   Further solvers are added by implementing FaceSolver; see face_solver.hpp.
//
// The kernel never modifies inputs, never floors a state and never zeroes a
// small physical field.
#pragma once

#include <cstdint>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

struct FaceInput {
  Primitive minus;           // state on the -n side, local (n,t1,t2) components
  Primitive plus;            // state on the +n side
  double Bn_T = 0.0;         // shared normal field, T
  double face_speed_m_s = 0.0;  // face velocity along n in the inertial frame
};

struct SolverOptions {
  // The face solver (never null in a valid request; SolveFace returns
  // Code::invalid_input otherwise).  Default: the built-in "hlld".
  FaceSolverPtr solver = DefaultFaceSolver();
  double gamma = 5.0 / 3.0;
  double mu0 = kMu0;
};

struct FaceFlux {
  double mass = 0.0;       // kg m^-2 s^-1
  Vec3 momentum;           // Pa, components (n, t1, t2)
  double energy = 0.0;     // W m^-2
  double induction_t1 = 0.0;  // T m s^-1, flux of B_t1 across the face
  double induction_t2 = 0.0;  // T m s^-1, flux of B_t2 across the face
  // Diagnostics (face rest frame, m/s).
  double S_left = 0.0, S_right = 0.0, S_contact = 0.0;
  double max_signal_speed = 0.0;  // max(|S_left|, |S_right|)
  Branch branch = Branch::unclassified;
  FallbackReason fallback = FallbackReason::none;  // documented substitute used (HLLD -> HLL)
  bool degenerate_limit = false;  // documented analytic limit used (HLLD: D_K)
  // Upwind constrained-transport coefficients of this fan (face_solver.hpp).
  // Always filled: the solver's own values when it provides them
  // (uct.provided true), otherwise the two-wave values of S_left and S_right.
  UctCoefficients uct;
};

// Solve one face with opt.solver.  Errors: Code::invalid_input for a null
// solver, gamma not finite or <= 1, mu0 not finite or <= 0; Code::nonphysical
// for an inadmissible state, a non-finite normal field or face speed, a
// non-finite flux or invalid wave-speed diagnostics returned by the solver;
// any error the solver itself returns (built-ins: Code::nonphysical for a
// singular HLL fan, S_R - S_L not positive and finite).  A FaceFlux with
// `fallback != none` reports a documented substitution (HLLD -> HLL).
Result<FaceFlux> SolveFace(const FaceInput& in, const SolverOptions& opt);

// Physical (exact) flux of a single state through a face moving with speed w,
// F(U) - w U, in the same units and component convention.  Used by the
// consistency tests and by supersonic upwinding.
FaceFlux PhysicalFlux(const Primitive& q, double Bn_T, double face_speed_m_s, double gamma,
                      double mu0);

// Reflecting, impermeable wall moving with speed w along +n, gas on the plus
// side.  The minus state is the mirror image of `interior` in the wall frame
// (normal relative velocity reversed).  The wall Riemann pressure comes from
// the selected solver; the returned flux has EXACTLY zero mass flux and zero
// face-frame energy flux (no mass crosses the wall, A3/§9.1), so the inertial
// energy flux is the wall work rate w * (normal momentum flux).  Restricted
// to states with vanishing tangential velocity and field at the wall
// (piston configurations); other states return Code::unsupported because a
// moving conducting wall with tangential field needs its own electric
// boundary condition.  Errors: nonphysical for an inadmissible or non-finite
// interior state, field or wall speed, and for a nonpositive approximate wall
// gas pressure (a wall receding too fast for the mirror-state solver: HLL with
// Davis bounds gives p - rho |w| c_f); unsupported as above.  `discarded`
// (optional) receives the dimensionless round-off that the exact wall
// condition replaced: max(|G_rho|/(rho s), |F'_E|/(e s)) with s the maximum
// face-frame signal speed and e = rho s^2/2 + gamma p/(gamma-1) + Bn^2/mu0.
Result<FaceFlux> SolveMovingWall(const Primitive& interior, double Bn_T, double wall_speed_m_s,
                                 const SolverOptions& opt, double* discarded = nullptr);

}  // namespace AMPS::MHD
