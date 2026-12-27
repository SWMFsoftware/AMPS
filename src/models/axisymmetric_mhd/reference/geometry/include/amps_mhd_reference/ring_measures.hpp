// amps_mhd_reference/ring_measures.hpp
//
// Ring measures of an axisymmetric spherical-meridian finite-volume mesh,
// obtained by NUMERICAL QUADRATURE of the defining integrals in extended
// precision (proposal v3, Section 5 and Section 11 row "Ring geometry").
// The library under test evaluates the same quantities from closed-form
// antiderivatives; this oracle reaches them by a different route and uses no
// antiderivative anywhere.
//
// Geometry and units
//   Spherical coordinates (r, theta, phi): r > 0 [m], colatitude theta in
//   [0, pi] [rad] measured from the symmetry axis (the +z axis is theta = 0,
//   the "north pole"; the -z axis is theta = pi, the "south pole"), azimuth
//   phi; d/dphi = 0.  Cylindrical radius R = r sin(theta) [m], axial
//   coordinate z = r cos(theta) [m].  A cell is the ring
//       r_minus <= r <= r_plus,  theta_minus <= theta <= theta_plus,  all phi.
//   Every measure contains the full azimuthal factor 2 pi.
//
// Colatitudes are real numbers, with one documented exception at the south pole
//   pi is not representable.  An input colatitude is taken as the exact real
//   number it represents.  sin near the south pole is evaluated from the
//   supplement pi - theta and cos near the equator from the latitude
//   pi/2 - theta, both formed with a two-word pi, so that measures and
//   moments keep full relative accuracy in thin cells next to either pole
//   and next to the equator.  The
//   exception: every theta >= kSouthPoleColatitude (the binary64 number
//   nearest pi, 1.2246e-16 rad below pi) denotes the south pole itself, i.e.
//   exactly pi.  This is what makes "theta_plus = M_PI" a polar cap whose
//   theta_plus face is exactly collapsed.  theta = 0 is the north pole.  A
//   mesh whose last colatitude is not bit-identical to M_PI (for example
//   N * dtheta rounded down by one ulp) must pass kPi or M_PI for that face
//   explicitly; IsOnAxis() tells how the oracle classifies a value.
//
// Zero-measure objects
//   An angular face or a ring edge on the axis has measure exactly 0.0 (not a
//   rounded small number), and so have all its integrated moments.
//
// Accuracy
//   Fixed tensor Gauss-Legendre rules (4 points in r, 16 in theta per panel)
//   are applied on 1, then 2, 4, ... panels per direction until two
//   successive levels agree to the rounding allowance of ring_quadrature.hpp.
//   The r-integrands are polynomials of degree <= 5 (exact for the 4-point
//   rule); the theta-integrands are entire functions whose 16-point
//   truncation error on a panel of width <= pi is below 1e-22 relative.  The
//   level difference verifies this at run time for every call, and the
//   reported abs_error is that difference plus the rounding allowance,
//   typically 2e-18 relative.  All integrands of positive measures are
//   positive, so thin cells do NOT lose accuracy by cancellation.
//
// Failure behaviour
//   Non-finite or out-of-range input (r_minus <= 0, r_plus <= r_minus, theta
//   outside [0, kPi], theta_plus <= theta_minus) throws
//   ReferenceError(kInvalidInput).  If the level sequence did not settle
//   (never observed) the call throws kConvergenceFailure; no partial result
//   is returned.

#ifndef AMPS_MHD_REFERENCE_RING_MEASURES_HPP
#define AMPS_MHD_REFERENCE_RING_MEASURES_HPP

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"

namespace AMPS::MHD::Reference {

/// The x87 extended number nearest pi (it exceeds pi by 5.0e-20).  Passing
/// kPi as a colatitude denotes the south pole exactly.
constexpr long double kPi = 3.141592653589793238462643383279502884L;

/// 2 pi, the azimuthal factor of every ring measure (relative rounding error
/// 1.6e-20, below one unit in the last place).
constexpr long double kTwoPi = 2.0L * kPi;

/// Smallest colatitude that denotes the south pole: the binary64 number
/// nearest pi (= M_PI of <cmath>), converted exactly to long double.
constexpr long double kSouthPoleColatitude =
    static_cast<long double>(static_cast<double>(kPi));

/// One ring cell: r_minus <= r <= r_plus [m], theta_minus <= theta <=
/// theta_plus [rad].  Requires 0 < r_minus < r_plus and
/// 0 <= theta_minus < theta_plus <= kPi.
struct RingCell {
  long double r_minus = 0.0L;
  long double r_plus = 0.0L;
  long double theta_minus = 0.0L;
  long double theta_plus = 0.0L;
};

/// A radial face: the spherical zone r = const [m] between two colatitudes
/// [rad], revolved through 2 pi.  Its normal is +r_hat (toward increasing r).
/// Requires r > 0 and 0 <= theta_minus < theta_plus <= kPi.
struct RadialFace {
  long double r = 0.0L;
  long double theta_minus = 0.0L;
  long double theta_plus = 0.0L;
};

/// An angular face: the conical frustum theta = const [rad] between two radii
/// [m], revolved through 2 pi.  Its normal is +theta_hat (toward increasing
/// colatitude).  It collapses to a segment of the axis, with exactly zero
/// area, when theta is 0 or the south pole.  Requires 0 <= theta <= kPi and
/// 0 < r_minus < r_plus.
struct AngularFace {
  long double theta = 0.0L;
  long double r_minus = 0.0L;
  long double r_plus = 0.0L;
};

/// The meridian trace of a radial face is an arc r = const: an "angular
/// edge", traversed toward increasing theta.
using AngularEdge = RadialFace;
/// The meridian trace of an angular face is a segment theta = const: a
/// "radial edge", traversed toward increasing r.
using RadialEdge = AngularFace;

/// A point of the meridian half-plane with trigonometric values that keep
/// their relative accuracy next to both poles (sin) and next to the equator
/// (cos): sin_theta is evaluated from the smaller pole distance and
/// cos_theta = sin(latitude).
struct MeridianPoint {
  long double r = 0.0L;           ///< spherical radius [m]
  long double theta = 0.0L;       ///< colatitude [rad]
  long double supplement = 0.0L;  ///< pi - theta [rad]; exactly 0 on the south pole
  long double latitude = 0.0L;    ///< pi/2 - theta [rad]; accurate next to the equator
  long double sin_theta = 0.0L;   ///< sin(theta) >= 0; exactly 0 on the axis
  long double cos_theta = 0.0L;   ///< cos(theta)
  long double R = 0.0L;           ///< cylindrical radius r sin(theta) [m]
  long double z = 0.0L;           ///< axial coordinate r cos(theta) [m]
};

/// True if theta denotes the south pole (theta >= kSouthPoleColatitude).
bool IsSouthPole(long double theta) noexcept;

/// True if theta lies on the symmetry axis: theta == 0 or IsSouthPole(theta).
bool IsOnAxis(long double theta) noexcept;

/// pi - theta [rad] as a real number: (kPi - theta) + (pi - kPi) with the
/// second word of pi; exactly 0 if IsSouthPole(theta).  Throws kInvalidInput
/// unless 0 <= theta <= kPi.
long double ColatitudeSupplement(long double theta);

/// pi/2 - theta [rad] as a real number: (kPi/2 - theta) + (pi - kPi)/2;
/// -kPi/2 if IsSouthPole(theta).  Throws kInvalidInput unless
/// 0 <= theta <= kPi.
long double ColatitudeLatitude(long double theta);

/// The point (r, theta) with sin, cos, R and z accurate next to the poles
/// and the equator.  Throws kInvalidInput unless r >= 0 is finite and
/// 0 <= theta <= kPi.
MeridianPoint MakeMeridianPoint(long double r, long double theta);

/// Measures and moments of one ring cell.  dV = 2 pi r^2 sin(theta) dr dtheta.
/// Every member carries its own absolute error estimate.
struct CellMeasures {
  Estimate volume;         ///< V = integral of dV [m^3]
  Estimate meridian_area;  ///< A_phi = integral of r dr dtheta [m^2] (one meridian cross-section)

  // Volume integrals of the listed quantity (unit of the quantity times m^3).
  Estimate integral_r;                  ///< integral of r dV [m^4]
  Estimate integral_theta;              ///< integral of theta dV [rad m^3]
  Estimate integral_R;                  ///< integral of R = r sin(theta) dV [m^4]
  Estimate integral_z;                  ///< integral of z = r cos(theta) dV [m^4] (signed)
  Estimate integral_R2;                 ///< integral of R^2 dV [m^5]
  Estimate integral_r3_over_3;          ///< integral of r^3/3 dV [m^6] (radial volume coordinate)
  Estimate integral_minus_cos_theta;    ///< integral of -cos(theta) dV [m^3] (angular volume coordinate, signed)
  Estimate integral_inv_r;              ///< integral of 1/r dV [m^2]
  Estimate integral_cot_theta_over_r;   ///< integral of cot(theta)/r dV [m^2] (signed; finite at the poles)

  // Volume-weighted means = the integral above divided by V (metric centroids).
  Estimate mean_r;                ///< [m]
  Estimate mean_theta;            ///< [rad]
  Estimate mean_R;                ///< [m] (volume-weighted lever arm)
  Estimate mean_z;                ///< [m]
  Estimate mean_R2;               ///< [m^2]
  Estimate mean_r3_over_3;        ///< [m^3]
  Estimate mean_minus_cos_theta;  ///< [1]
};

/// Area and area-weighted moments of one face (dA includes the factor 2 pi).
struct FaceMeasures {
  /// True for an angular face on the axis.  Then area and the three integrals
  /// are exactly 0.0 with zero error, and the means are the limits for
  /// theta -> pole: mean_R = 0 exactly, mean_r = the r-weighted mean of r
  /// over [r_minus, r_plus] (by quadrature), mean_theta = the input theta.
  bool collapsed = false;
  Estimate area;            ///< integral of dA [m^2]
  Estimate integral_R;      ///< integral of R dA [m^3] (lever-arm moment)
  Estimate integral_r;      ///< integral of r dA [m^3]
  Estimate integral_theta;  ///< integral of theta dA [rad m^2]
  Estimate mean_R;          ///< area-weighted lever arm [m]
  Estimate mean_r;          ///< area-weighted radius [m]
  Estimate mean_theta;      ///< area-weighted colatitude [rad]
};

/// All cell measures by tensor Gauss-Legendre quadrature (see file header).
CellMeasures ComputeCellMeasures(const RingCell& cell);

/// Radial face: dA = 2 pi r^2 sin(theta) dtheta at fixed r.
FaceMeasures ComputeRadialFaceMeasures(const RadialFace& face);

/// Angular face: dA = 2 pi r sin(theta) dr at fixed theta.  Exactly zero on
/// the axis.
FaceMeasures ComputeAngularFaceMeasures(const AngularFace& face);

/// Length 2 pi r sin(theta) [m] of the ring edge through the corner
/// (r, theta): the integral of R dphi over the full azimuth, whose integrand
/// does not depend on phi.  Exactly 0.0 on the axis.  The error estimate is
/// the rounding of the three products and of sin (4 epsilon relative).
/// Throws kInvalidInput unless r > 0 is finite and 0 <= theta <= kPi.
Estimate RingLength(long double r, long double theta);

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_RING_MEASURES_HPP
