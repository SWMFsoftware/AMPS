// amps_mhd_reference/gas_riemann.hpp
//
// Exact Riemann solver for the one-dimensional ideal-gas Euler equations
// (gamma-law gas), used as the face flux of the independent Lagrangian piston
// reference (proposal v3, Section 9.3 item 1) and exposed for unit testing.
//
// Physics (Toro, "Riemann Solvers and Numerical Methods for Fluid Dynamics",
// 3rd ed., ch. 4).  For left/right states K = L, R with density rho_K,
// velocity v_K, pressure p_K and sound speed a_K = sqrt(gamma p_K/rho_K), the
// star pressure p* is the unique root of
//     f(p) = f_L(p) + f_R(p) + (v_R - v_L) = 0,
//     f_K(p) = (p - p_K) sqrt(A_K/(p + B_K))                     p >  p_K (shock)
//            = 2 a_K/(gamma-1) [(p/p_K)^((gamma-1)/(2 gamma)) - 1]  p <= p_K (rarefaction)
//     A_K = 2/((gamma+1) rho_K),  B_K = (gamma-1)/(gamma+1) p_K,
// and the contact (star) velocity is u* = (v_L + v_R)/2 + (f_R(p*) - f_L(p*))/2.
// f is monotone increasing and concave, so Newton iterates started left of
// the root approach it monotonically; a bracket safeguard handles the first
// step from the right.  Vacuum generation (v_R - v_L >= 2(a_L+a_R)/(gamma-1))
// is refused (ErrorKind::kNonPhysicalState): it never occurs in a piston
// compression and has no meaningful Lagrangian flux.
//
// Units: SI (kg m^-3, m s^-1, Pa).  Frame: any inertial frame; u* is returned
// in the frame of the input velocities.

#ifndef AMPS_MHD_REFERENCE_GAS_RIEMANN_HPP
#define AMPS_MHD_REFERENCE_GAS_RIEMANN_HPP

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference {

/// Primitive 1-D gas state (SI).
struct GasState1D {
  double rho_kg_m3 = 0.0;
  double v_m_s = 0.0;
  double p_Pa = 0.0;
};

/// Star (contact) state of the exact Riemann solution.
struct GasRiemannStar {
  double p_Pa = 0.0;          ///< star pressure p*
  double u_m_s = 0.0;         ///< contact velocity u*
  int newton_iterations = 0;  ///< 0 for a trivial (identical-states) problem
  bool trivial = false;       ///< left and right states bitwise identical
};

/// Relative Newton step |p_{k+1} - p_k| / p_{k+1} at which the star-pressure
/// iteration stops.  Newton converges quadratically near the root, so the
/// error of the accepted iterate is ~ K * (1e-10)^2 with K = |f''/(2 f')| p =
/// O(1): far below double precision.  A looser value would not be exact; a
/// tighter one only adds an iteration that changes nothing representable.
constexpr double kRiemannRelStepTolerance = 1.0e-10;

/// Iteration cap (safeguarded Newton never needs more than a few tens of
/// iterations, even when it falls back to bisection); exceeding it throws
/// ErrorKind::kConvergenceFailure.
constexpr int kRiemannMaxIterations = 100;

/// Exact two-state Riemann problem.  Throws kInvalidInput for non-finite or
/// non-positive rho/p or gamma <= 1, kNonPhysicalState for vacuum generation
/// and kConvergenceFailure if the iteration cap is reached.
GasRiemannStar SolveGasRiemannStar(const GasState1D& left,
                                   const GasState1D& right, double gamma);

/// Exact one-sided Riemann problem at a moving impermeable wall (piston).
/// The gas occupies the region to the RIGHT of the wall (+x side); the wall
/// moves with velocity w.  The contact velocity is prescribed (u* = w), so no
/// mass crosses the wall, and the solution is in closed form:
///   Delta = w - v_R > 0 : shock,       p* = p_R + k + sqrt(k^2 + (rho_R a_R Delta)^2),
///                                       k = (gamma+1) rho_R Delta^2 / 4
///   Delta < 0           : rarefaction, p* = p_R [1 + (gamma-1) Delta/(2 a_R)]^(2 gamma/(gamma-1))
///   Delta = 0           : p* = p_R.
/// The wall pressure p* gives the wall force per area and the work rate w p*.
struct PistonFaceSolution {
  double p_Pa = 0.0;               ///< wall (star) pressure
  double rho_star_kg_m3 = 0.0;     ///< density between wall and wave
  double max_lagrangian_speed = 0.0;  ///< max(rho* a*, shock mass flux) [kg m^-2 s^-1]
  bool shock = false;              ///< true when Delta > 0
};

/// Throws kInvalidInput (bad state/gamma/w) or kNonPhysicalState (vacuum when
/// the wall withdraws faster than 2 a_R/(gamma-1) relative to the gas).
PistonFaceSolution SolvePistonFace(const GasState1D& gas_right_of_wall,
                                   double wall_velocity_m_s, double gamma);

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_GAS_RIEMANN_HPP
