// ring_core.hpp -- private helpers shared by the sources of the geometry
// oracle (not installed, not part of the public interface).
//
//   * CompensatedSum       Neumaier summation in long double.
//   * the adaptive engine  on the unit interval / unit square (quadrature.cpp).
//   * the pole-accurate parametrisation of a colatitude interval
//     (ring_measures.cpp), used by the measures and by the field integrators.

#ifndef AMPS_MHD_REFERENCE_GEOMETRY_RING_CORE_HPP
#define AMPS_MHD_REFERENCE_GEOMETRY_RING_CORE_HPP

#include <cmath>
#include <functional>

#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"

namespace AMPS::MHD::Reference::detail {

/// Second word of pi for the x87 extended format: pi - kPi, i.e. the exact
/// pi minus the 64-bit number nearest to it (kPi = 0xc.90fdaa22168c235p-2).
/// Value from 60-digit decimal arithmetic; the unit tests compare it with
/// sinl(kPi), which equals pi - kPi to first order and is computed by the C
/// library with its own, longer representation of pi.
constexpr long double kPiLow = -5.016557612668332023557e-20L;

/// Compensated (Neumaier) summation: the running error of every addition is
/// accumulated separately, so the result has an error of about one unit in
/// the last place of the sum of |terms| independent of the number of terms.
/// Valid because the package is compiled without value-changing
/// floating-point optimisations (no -ffast-math).
class CompensatedSum {
 public:
  void Add(long double v) noexcept {
    const long double t = sum_ + v;
    if (std::fabs(sum_) >= std::fabs(v)) {
      compensation_ += (sum_ - t) + v;
    } else {
      compensation_ += (v - t) + sum_;
    }
    sum_ = t;
  }
  long double Value() const noexcept { return sum_ + compensation_; }

 private:
  long double sum_ = 0.0L;
  long double compensation_ = 0.0L;
};

/// Integrand on the unit interval.  The engine passes both t in (0, 1) and
/// its complement tc = 1 - t, each formed without cancellation, so that the
/// caller can place a point accurately from either end of its interval.
using UnitIntegrand1D = std::function<long double(long double t, long double tc)>;

/// Integrand on the unit square, (u, uc) for the first direction and (t, tc)
/// for the second, with uc = 1 - u and tc = 1 - t.
using UnitIntegrand2D =
    std::function<long double(long double u, long double uc, long double t, long double tc)>;

/// Adaptive integral of g over the unit interval (measure dt).  The caller
/// includes the Jacobian of its map in g, so that the tolerances of `control`
/// apply to the physical integral.  `where` names the public routine in
/// error messages.
QuadratureResult AdaptiveUnitInterval(const UnitIntegrand1D& g, const QuadratureControl& control,
                                      const char* where);

/// Adaptive integral of g over the unit square (measure du dt).
QuadratureResult AdaptiveUnitSquare(const UnitIntegrand2D& g, const QuadratureControl& control,
                                    const char* where);

/// A colatitude interval [theta_minus, theta_plus] described by distances
/// that are all formed without cancellation:
///   north_minus   = theta_minus               (distance of the lower end from the north pole)
///   south_plus    = pi - theta_plus           (distance of the upper end from the south pole)
///   latitude_near = pi/2 - theta of the end that lies nearer to the equator
///   width         = theta_plus - theta_minus
/// The point at parameter t in [0, 1] (tc = 1 - t) has the pole distances
///   north = north_minus + width * t,   south = south_plus + width * tc,
/// both sums of non-negative terms, hence both accurate to rounding however
/// close the interval lies to either pole, and the latitude
///   latitude = latitude_near - width * t      (lower end nearer the equator)
///            = latitude_near + width * tc     (upper end nearer the equator),
/// whose rounding error is epsilon times the larger of |latitude_near| and
/// the width.  sin(theta) is taken from the smaller pole distance and
/// cos(theta) = sin(latitude), so that a thin cell keeps full RELATIVE
/// accuracy of sin next to a pole and of cos (hence of z and of the signed
/// moments) next to the equator.
struct AngularInterval {
  long double north_minus = 0.0L;
  long double south_plus = 0.0L;
  long double latitude_near = 0.0L;
  bool lower_end_nearer_equator = true;
  long double width = 0.0L;
};

/// Validates 0 <= theta_minus < theta_plus <= kPi (finite) and builds the
/// interval; throws kInvalidInput naming `where` otherwise.
AngularInterval MakeAngularInterval(long double theta_minus, long double theta_plus,
                                    const char* where);

/// Validates finite 0 < r_minus < r_plus; throws kInvalidInput otherwise.
void RequireRadialInterval(long double r_minus, long double r_plus, const char* where);

/// Validates finite r > 0; throws kInvalidInput otherwise.
void RequirePositiveRadius(long double r, const char* where);

/// Validates finite 0 <= theta <= kPi; throws kInvalidInput otherwise.
void RequireColatitude(long double theta, const char* where);

/// The meridian point with radius r whose distances from the north pole, the
/// south pole and the equator are `north`, `south` and `latitude`
/// (north + south = pi, latitude = pi/2 - north).  sin(theta) is taken from
/// the smaller pole distance, cos(theta) = sin(latitude).
MeridianPoint PointFromDistances(long double r, long double north, long double south,
                                 long double latitude) noexcept;

/// The point of an angular interval at parameter (t, tc).
inline MeridianPoint PointOnInterval(long double r, const AngularInterval& interval,
                                     long double t, long double tc) noexcept {
  const long double latitude = interval.lower_end_nearer_equator
                                   ? interval.latitude_near - interval.width * t
                                   : interval.latitude_near + interval.width * tc;
  return PointFromDistances(r, interval.north_minus + interval.width * t,
                            interval.south_plus + interval.width * tc, latitude);
}

}  // namespace AMPS::MHD::Reference::detail

#endif  // AMPS_MHD_REFERENCE_GEOMETRY_RING_CORE_HPP
