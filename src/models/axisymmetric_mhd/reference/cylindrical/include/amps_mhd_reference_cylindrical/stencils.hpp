// amps_mhd_reference_cylindrical/stencils.hpp
//
// The one-dimensional uniform-mesh formulas from which the cylindrical
// reference scheme is assembled.  Every coefficient below is the unique
// solution of the stated polynomial-exactness conditions (Taylor matching on a
// uniform mesh of spacing h); tests/test_operators.cpp verifies each formula on
// monomials up to its stated degree and checks that it fails at the next one.
//
// Notation: "average" means the plain mean over one mesh interval of length h,
// "point" means a pointwise value.  No formula contains a limiter, a floor or
// a switch: the reference is meant for smooth solutions only.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_STENCILS_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_STENCILS_HPP

namespace AMPS::MHD::Reference::Cylindrical::Stencil {

/// Point value at an interval edge from five interval averages, biased by one
/// interval to the "upwind" side.  u0 is the average of the interval that
/// touches the edge on the upwind side, u1 and u2 lie progressively farther
/// upwind, d0 touches the edge on the downwind side and d1 lies beyond d0.
/// It is the edge value of the quartic whose five interval averages match,
/// hence exact for polynomials of degree <= 4 (error (h^5/60) f^(5)).
/// The same routine gives both one-sided values: mirror the argument order.
inline double EdgeFromAverages5(double u2, double u1, double u0, double d0,
                                double d1) {
  return (2.0 * u2 - 13.0 * u1 + 47.0 * u0 + 27.0 * d0 - 3.0 * d1) *
         (1.0 / 60.0);
}

/// Second undivided difference a_{-1} - 2 a_0 + a_{+1} = h^2 f'' + O(h^4).
inline double SecondDifference(double am1, double a0, double ap1) {
  return am1 - 2.0 * a0 + ap1;
}

/// Factor of the average <-> midpoint conversion.  For a smooth f the mean
/// over an interval of length h is  f(mid) + (h^2/24) f''(mid) + O(h^4),
/// because the integral of (x - mid)^2 over the interval is h^3/12 and the
/// Taylor coefficient of f'' is 1/2.  Hence
///   point   = average - kAverageToPoint * SecondDifference(averages),
///   average = point   + kAverageToPoint * SecondDifference(points),
/// each with an O(h^4) error and each exact for cubics.
inline constexpr double kAverageToPoint = 1.0 / 24.0;

/// Point value midway between the two central of four equally spaced point
/// values (cubic Lagrange interpolation; exact for degree <= 3, error
/// (3 h^4/128) f^(4)).
inline double Midpoint4(double am1, double a0, double ap1, double ap2) {
  return (9.0 * (a0 + ap1) - (am1 + ap2)) * (1.0 / 16.0);
}

/// h times the derivative midway between the two central of four equally
/// spaced point values ("staggered" difference; exact for degree <= 4, error
/// (3 h^5/640) f^(5)).  Divide the result by h.
inline double StaggeredDifference4(double am1, double a0, double ap1,
                                   double ap2) {
  return (27.0 * (ap1 - a0) - (ap2 - am1)) * (1.0 / 24.0);
}

/// h times the derivative at the central of five equally spaced point values
/// (exact for degree <= 4, error (h^5/30) f^(5)).  The central value has zero
/// weight and is not an argument.
inline double CentralDifference4(double am2, double am1, double ap1,
                                 double ap2) {
  return (8.0 * (ap1 - am1) - (ap2 - am2)) * (1.0 / 12.0);
}

/// h times the derivative at the central of seven equally spaced point values
/// (exact for degree <= 6, error (h^7/140) f^(7)).
inline double CentralDifference6(double am3, double am2, double am1,
                                 double ap1, double ap2, double ap3) {
  return (45.0 * (ap1 - am1) - 9.0 * (ap2 - am2) + (ap3 - am3)) * (1.0 / 60.0);
}

/// Sixth undivided difference = h^6 f^(6) + O(h^8) (binomial coefficients of
/// (1 - 1)^6); it vanishes identically on polynomials of degree <= 5.
inline double SixthDifference(double am3, double am2, double am1, double a0,
                              double ap1, double ap2, double ap3) {
  return (am3 + ap3) - 6.0 * (am2 + ap2) + 15.0 * (am1 + ap1) - 20.0 * a0;
}

/// Integral over the interval between the two central of four equally spaced
/// point values, divided by h (exact for degree <= 3, error (11 h^4/720)
/// f^(4)); the two-interval extension of the trapezoidal rule.
inline double IntervalMean4(double am1, double a0, double ap1, double ap2) {
  return (13.0 * (a0 + ap1) - (am1 + ap2)) * (1.0 / 24.0);
}

/// Weights of the Lagrange interpolant through six equally spaced points with
/// abscissae 0, 1, ..., 5 (in units of the spacing) evaluated at x.
inline void Lagrange6(double x, double w[6]) {
  for (int k = 0; k < 6; ++k) {
    double num = 1.0, den = 1.0;
    for (int m = 0; m < 6; ++m) {
      if (m == k) continue;
      num *= x - m;
      den *= static_cast<double>(k - m);
    }
    w[k] = num / den;
  }
}

}  // namespace AMPS::MHD::Reference::Cylindrical::Stencil

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_STENCILS_HPP
