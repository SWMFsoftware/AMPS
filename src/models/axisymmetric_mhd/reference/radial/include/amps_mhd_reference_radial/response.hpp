// amps_mhd_reference_radial/response.hpp
//
// The stored response of the radial reference code and its evaluator.
//
// The response is (run with the pulse) minus (run without the pulse) at the
// final time, both runs made by the same code on the same points with the
// same sequence of time steps (see solver.hpp).  It has three components,
//     d_rho(r) [kg m^-3],   d_v(r) [m s^-1],   d_p(r) [Pa],
// known at the N uniformly spaced points r_i = r_min + i h, i = 0 .. N-1,
// h = (r_max - r_min) / (N - 1) [m].
//
// Storage is binary64: the subtraction is done in long double by the solver
// and the difference is rounded once, so a stored value carries the full
// binary64 precision of the response itself, not of the background.  The
// text files hold 17 significant digits and reproduce a profile exactly.
//
// ResponseEvaluator gives
//   * point values at any radius of the domain, and
//   * volume-weighted means over [r_lo, r_hi],
//         mean(f) = integral f r^2 dr / integral r^2 dr,
//     the average over a spherical shell (or over a cell of a spherical mesh
//     whose radial faces are r_lo and r_hi, for a field that depends on r
//     only),
// from a piecewise polynomial interpolant of degree 5 (sixth-order accurate):
// on the grid interval [r_i, r_i+1] the polynomial through the six points
// i-2 .. i+3 (shifted at the two ends of the grid to stay inside it).  The
// interpolant reproduces the stored values at the points and is continuous.
// The mean integrates the interpolant times r^2, a polynomial of degree 7 on
// every grid interval, with the four-point Gauss-Legendre rule, which is
// exact for degree 7.  The only errors of the mean are therefore the
// interpolation error and rounding.
//
// Accuracy: the response is three times continuously differentiable; its
// fourth derivative jumps where the edges of the initial pulse have been
// carried by the characteristics.  The interpolation error is O(h^6) away
// from these places and O(h^4) next to them.  Measured values are in the
// README.

#ifndef AMPS_MHD_REFERENCE_RADIAL_RESPONSE_HPP
#define AMPS_MHD_REFERENCE_RADIAL_RESPONSE_HPP

#include <vector>

#include "amps_mhd_reference_radial/model.hpp"

namespace AMPS::MHD::Reference::Radial {

/// Number of points of the interpolation stencil (polynomial degree 5).
inline constexpr int kInterpolationPoints = 6;

/// A response on its grid, with everything needed to reproduce it.
struct ResponseProfile {
  /// Physical parameters of the two runs.
  Parameters parameters;
  /// Number of grid points N (both ends of the domain included).
  int number_of_points = 0;
  /// Courant number C of the runs: dt <= C h / max(|v_q| + c_q).
  double courant_number = 0.0;
  /// Time of the response [s].
  double final_time_s = 0.0;
  /// Number of Runge-Kutta steps of each run.
  long long number_of_steps = 0;
  /// Fixed time step final_time_s / number_of_steps [s] (0 for no steps).
  double time_step_s = 0.0;
  /// Strength of a filter or dissipation term [dimensionless].  The code has
  /// none; the field exists so that the files state it explicitly and is
  /// always 0.
  double filter_strength = 0.0;

  /// Radius of the points [m], increasing, uniformly spaced.
  std::vector<double> r_m;
  /// Response of the density, d_rho [kg m^-3].
  std::vector<double> d_density_kg_per_m3;
  /// Response of the velocity, d_v [m s^-1].
  std::vector<double> d_velocity_m_per_s;
  /// Response of the pressure, d_p [Pa].
  std::vector<double> d_pressure_pa;
  /// Analytic equilibrium density at the points [kg m^-3].
  std::vector<double> equilibrium_density_kg_per_m3;
  /// Analytic equilibrium velocity at the points [m s^-1].
  std::vector<double> equilibrium_velocity_m_per_s;
  /// Analytic equilibrium pressure at the points [Pa].
  std::vector<double> equilibrium_pressure_pa;
};

/// Checks that a profile is complete and self-consistent: valid parameters,
/// at least kInterpolationPoints points, seven arrays of N finite numbers,
/// r_m equal to r_min + i h to rounding, and the equilibrium columns equal to
/// the analytic equilibrium of `parameters` to rounding.  Throws
/// kInvalidInput otherwise.
void ValidateResponseProfile(const ResponseProfile& profile);

/// The three components of the response at one radius, or their means.
struct ResponseValue {
  long double d_density_kg_per_m3 = 0.0L;  ///< d_rho [kg m^-3]
  long double d_velocity_m_per_s = 0.0L;   ///< d_v [m s^-1]
  long double d_pressure_pa = 0.0L;        ///< d_p [Pa]
};

/// Interpolation and shell means of one stored response.  The evaluator
/// keeps its own copy of the three components; the profile may be destroyed.
class ResponseEvaluator {
 public:
  /// Validates the profile (ValidateResponseProfile).
  explicit ResponseEvaluator(const ResponseProfile& profile);

  /// Response at the radius r_m [m], r_min <= r <= r_max.  Throws
  /// kInvalidInput outside the domain: the reference does not extrapolate.
  ResponseValue PointValue(long double r_m) const;

  /// Volume-weighted mean over the shell r_lo_m <= r <= r_hi_m [m],
  /// integral f r^2 dr / integral r^2 dr.  Requires r_min <= r_lo < r_hi <=
  /// r_max; throws kInvalidInput otherwise.
  ResponseValue CellMean(long double r_lo_m, long double r_hi_m) const;

  /// Inner end of the grid [m].
  long double r_min_m() const { return r_min_m_; }
  /// Outer end of the grid [m].
  long double r_max_m() const { return r_max_m_; }
  /// Grid spacing h [m].
  long double spacing_m() const { return spacing_m_; }
  /// Number of grid points.
  int number_of_points() const { return number_of_points_; }

 private:
  /// Values of the three components of the interpolant of grid interval
  /// `interval` (0 .. N-2) at the radius r_m.
  ResponseValue Interpolate(int interval, long double r_m) const;
  /// Index of the grid interval that contains r_m (clamped to 0 .. N-2).
  int IntervalOf(long double r_m) const;

  long double r_min_m_ = 0.0L;
  long double r_max_m_ = 0.0L;
  long double spacing_m_ = 0.0L;
  int number_of_points_ = 0;
  std::vector<long double> d_density_;
  std::vector<long double> d_velocity_;
  std::vector<long double> d_pressure_;
};

/// Volume-weighted L1 norm of point values on a uniform grid,
///     integral |f| r^2 dr   [unit of f times m^3],
/// by the trapezoidal rule on the points r_m (half weight at the two ends).
/// It is the norm of the refinement qualification.  Throws kInvalidInput for
/// arrays of different length or fewer than two points.
long double VolumeWeightedL1(const std::vector<double>& r_m, const std::vector<double>& values);

}  // namespace AMPS::MHD::Reference::Radial

#endif  // AMPS_MHD_REFERENCE_RADIAL_RESPONSE_HPP
