// amps_mhd_reference_radial/solver.hpp
//
// Time integration of the radial reference code "R1" and the response.
//
// Method (fixed by a recorded decision):
//   * primitive variables rho, v, p in the non-conservative form of
//     model.hpp;
//   * N uniformly spaced points r_i = r_min + i h, h = (r_max - r_min)/(N-1),
//     the first and the last on the ends of the domain;
//   * fourth-order finite differences: the centred five-point formula at the
//     points 2 .. N-3 and fourth-order five-point one-sided formulas at the
//     points 0, 1, N-2, N-1 (FourthOrderDerivative);
//   * classical fourth-order Runge-Kutta with a fixed step.
// There is no limiter, no shock capturing, no filter and no added
// dissipation.
//
// Boundary data:
//   * wind (supersonic outflow): all three characteristics enter at the inner
//     end, so rho, v and p of the point 0 are held at the equilibrium values;
//     all leave at the outer end, where the point N-1 is advanced with the
//     one-sided differences;
//   * static and uniform: the points 0 and N-1 are held at the equilibrium
//     values.  This prescribes more than the one entering characteristic and
//     is exact only as long as no disturbance has reached an end, which is
//     the regime of the reference.  Measured consequence (README, "Limits of
//     validity"): the unperturbed static run is at truncation level up to
//     eight times the production time and unstable at sixteen times; the
//     production response is not affected.
//
// Time step: dt = T / n with n = ceil[ T / (C h / s_max) ], where T is the
// final time, C the Courant number and s_max the largest |v_q| + c_q of the
// equilibrium (without the pulse) on the grid points.  The step depends on
// the equilibrium only, so the runs with and without the pulse use exactly
// the same sequence of steps, as the definition of the response requires.
//
// Arithmetic: long double (x87 extended, 64-bit significand).  For a pulse of
// relative amplitude 2e-9, as the closed-form qualification uses, one
// binary64 rounding of the background (1.1e-16) is 5e-8 of the response; one
// extended-precision rounding (5.4e-20) is 3e-11 of it.
//
// Failure behaviour: invalid input throws ReferenceError(kInvalidInput); a
// state with rho <= 0, p <= 0 or a non-finite value throws
// kNonPhysicalState with the step and the point.  Nothing is clipped,
// floored or repaired.

#ifndef AMPS_MHD_REFERENCE_RADIAL_SOLVER_HPP
#define AMPS_MHD_REFERENCE_RADIAL_SOLVER_HPP

#include <vector>

#include "amps_mhd_reference_radial/model.hpp"
#include "amps_mhd_reference_radial/response.hpp"

namespace AMPS::MHD::Reference::Radial {

/// Smallest admissible number of grid points: the four one-sided formulas use
/// the five points next to each end and the centred formula needs at least
/// one point of its own.
inline constexpr int kMinimumNumberOfPoints = 9;

/// Largest admissible Courant number [dimensionless].  The interior scheme
/// (centred fourth-order differences, classical Runge-Kutta) is stable up to
/// 2 sqrt(2) / 1.372 = 2.06; half of that leaves room for the one-sided
/// formulas and keeps the time error below the space error.
inline constexpr double kMaximumCourantNumber = 1.0;

/// Largest admissible number of time steps of one run (guards against a
/// mistyped final time or resolution).
inline constexpr long long kMaximumNumberOfSteps = 100000000LL;

/// Number of points of the production (base) grid, both ends included:
/// 4750 intervals of 0.01 R_sun.  The fine grid of the refinement
/// qualification has 2 N - 1 = 9501 points (9500 intervals) and contains the
/// base grid as every second point.
inline constexpr int kProductionNumberOfPoints = 4751;

/// Courant number of the production runs [dimensionless].
inline constexpr double kProductionCourantNumber = 0.5;

/// Resolution and duration of one run.
struct RunControl {
  /// Number of grid points N >= kMinimumNumberOfPoints (both ends included).
  int number_of_points = kProductionNumberOfPoints;
  /// Courant number C, 0 < C <= kMaximumCourantNumber [dimensionless].
  double courant_number = kProductionCourantNumber;
  /// Final time T >= 0 [s].
  double final_time_s = kProductionFinalTimeS;
};

/// Initial state of a run.
enum class InitialState {
  kEquilibrium,          ///< the equilibrium alone (the unperturbed run)
  kEquilibriumWithPulse  ///< the equilibrium with the pressure pulse added
};

/// Result of one run: the state at the final time.
struct Solution {
  /// Radius of the points [m].
  std::vector<long double> r_m;
  /// Density [kg m^-3].
  std::vector<long double> density_kg_per_m3;
  /// Velocity [m s^-1].
  std::vector<long double> velocity_m_per_s;
  /// Pressure [Pa].
  std::vector<long double> pressure_pa;
  /// Number of Runge-Kutta steps taken.
  long long number_of_steps = 0;
  /// Fixed time step [s] (0 if no step was taken).
  long double time_step_s = 0.0L;
  /// Time of the returned state [s] (the requested final time).
  long double final_time_s = 0.0L;
  /// Grid spacing h [m].
  long double spacing_m = 0.0L;
  /// Largest |v_q| + c_q of the equilibrium on the grid [m s^-1].
  long double maximum_signal_speed_m_per_s = 0.0L;
};

/// The grid: r_i = r_min + (r_max - r_min) i / (N - 1) [m], the last point
/// exactly r_max.  A grid of 2 N - 1 points contains the grid of N points
/// bit for bit as its even points.
std::vector<long double> GridPoints(const Parameters& parameters, int number_of_points);

/// Fourth-order derivative of point values on a uniform grid of spacing
/// `spacing_m` [m]; returns df/dr at every point [unit of f per m].  This is
/// the difference operator of the integrator.  Formulas (h = spacing):
///   point 0      (-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4) / (12 h)
///   point 1      ( -3 f0 - 10 f1 + 18 f2 -  6 f3 +   f4) / (12 h)
///   interior     (f[i-2] - 8 f[i-1] + 8 f[i+1] - f[i+2]) / (12 h)
///   point N-2 and N-1: the mirror images of the points 1 and 0.
/// All five are exact for polynomials of degree 4.  They are evaluated as
/// sums of differences, so the derivative of a constant is exactly zero.
/// Throws kInvalidInput for fewer than kMinimumNumberOfPoints values or a
/// spacing that is not finite and positive.
std::vector<long double> FourthOrderDerivative(const std::vector<long double>& values,
                                               long double spacing_m);

/// Integrates one initial state from t = 0 to control.final_time_s.
Solution Run(const Parameters& parameters, const RunControl& control, InitialState initial_state);

/// The response: Run with the pulse minus Run without it, same control.
/// The profile also carries the analytic equilibrium at the points.
ResponseProfile Response(const Parameters& parameters, const RunControl& control);

}  // namespace AMPS::MHD::Reference::Radial

#endif  // AMPS_MHD_REFERENCE_RADIAL_SOLVER_HPP
