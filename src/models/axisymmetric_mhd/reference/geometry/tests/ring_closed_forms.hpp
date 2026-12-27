// ring_closed_forms.hpp -- closed-form ring measures, written for the tests
// only and independently of the oracle's sources.
//
// The oracle (ring_measures.cpp) never uses an antiderivative; the tests
// compare its quadrature with the antiderivatives below, evaluated in long
// double.  To be a usable reference down to ~1e-18 the closed forms must not
// lose digits themselves, so every difference is factored:
//   * r_plus^n - r_minus^n = (r_plus - r_minus) * (positive polynomial);
//   * angular integrals over [a, b] are written with the half-width
//     h = (b - a)/2 and the mid-angle m = (a + b)/2, and with the series of
//     x - sin(x) and sin(x) - x cos(x) for small x;
//   * a cell in the southern half is mapped to its mirror image
//     theta -> pi - theta, using pole and equator distances obtained WITHOUT
//     the oracle's two-word pi: pi - theta = asin(sin(theta)) next to the
//     south pole and pi/2 - theta = asin(cos(theta)) next to the equator,
//     where the C library reduces the argument with its own representation
//     of pi.
// The only convention shared with the oracle is the documented one: a
// colatitude >= kSouthPoleColatitude (the binary64 number nearest pi) is the
// south pole itself.

#ifndef AMPS_MHD_REFERENCE_GEOMETRY_RING_CLOSED_FORMS_HPP
#define AMPS_MHD_REFERENCE_GEOMETRY_RING_CLOSED_FORMS_HPP

#include <cmath>

#include "amps_mhd_reference/ring_measures.hpp"

namespace amhd_geometry_test {

/// pi as rounded by the C library (independent of the oracle's constant).
inline long double TestPi() { return std::acos(-1.0L); }

/// Distance pi - theta from the south pole, as a real number.
inline long double TestSupplement(long double theta) {
  if (theta >= AMPS::MHD::Reference::kSouthPoleColatitude) return 0.0L;  // documented convention
  // Beyond 2.5 rad the supplement is < 0.65 rad: sin(theta) = sin(pi - theta)
  // is accurate to rounding and asin is well conditioned there
  // (d asin/dy = 1/cos <= 1.25).  Elsewhere pi - theta >= 0.64 and the plain
  // difference with the rounded pi is accurate to 1e-19 relative.
  if (theta > 2.5L) return std::asin(std::sin(theta));
  return TestPi() - theta;
}

/// Latitude pi/2 - theta, as a real number.
inline long double TestLatitude(long double theta) {
  if (theta >= AMPS::MHD::Reference::kSouthPoleColatitude) return -0.5L * TestPi();
  // Within 0.6 rad of the equator cos(theta) = sin(pi/2 - theta) is accurate
  // to rounding (the C library reduces the argument with its own pi) and asin
  // is well conditioned (d asin/dy <= 1.22).  Elsewhere |pi/2 - theta| >= 0.6
  // and the plain difference with the rounded pi/2 is accurate to 1e-19.
  const long double plain = 0.5L * TestPi() - theta;
  if (std::fabs(plain) < 0.6L) return std::asin(std::cos(theta));
  return plain;
}

/// x - sin(x), by its Taylor series for |x| < 1/2 (no cancellation).
inline long double XMinusSin(long double x) {
  if (std::fabs(x) >= 0.5L) return x - std::sin(x);
  // sum_{k>=1} (-1)^(k+1) x^(2k+1)/(2k+1)!
  long double term = x * x * x / 6.0L, sum = 0.0L;
  for (int k = 1; k <= 16; ++k) {
    sum += term;
    term *= -x * x / ((2 * k + 2) * (2 * k + 3));
  }
  return sum;
}

/// sin(x) - x cos(x), by its Taylor series for |x| < 1/2.
inline long double SinMinusXCos(long double x) {
  if (std::fabs(x) >= 0.5L) return std::sin(x) - x * std::cos(x);
  // sum_{k>=1} (-1)^(k+1) 2k x^(2k+1)/(2k+1)!
  long double power_over_factorial = x * x * x / 6.0L, sum = 0.0L;  // x^(2k+1)/(2k+1)!
  for (int k = 1; k <= 16; ++k) {
    sum += (k % 2 == 1 ? 1.0L : -1.0L) * 2 * k * power_over_factorial;
    power_over_factorial *= x * x / ((2 * k + 2) * (2 * k + 3));
  }
  return sum;
}

/// Integrals over a colatitude interval [theta_minus, theta_plus].
struct AngularIntegrals {
  long double width = 0.0L;       ///< theta_plus - theta_minus
  long double sin1 = 0.0L;        ///< integral of sin(theta)
  long double cos1 = 0.0L;        ///< integral of cos(theta)                 (signed)
  long double sin_cos = 0.0L;     ///< integral of sin(theta) cos(theta)      (signed)
  long double sin2 = 0.0L;        ///< integral of sin^2(theta)
  long double sin3 = 0.0L;        ///< integral of sin^3(theta)
  long double theta_sin = 0.0L;   ///< integral of theta sin(theta)
  long double abs_cos = 0.0L;     ///< integral of |cos(theta)|               (L1 scale)
  long double sin_abs_cos = 0.0L; ///< integral of sin(theta) |cos(theta)|    (L1 scale)
};

/// The integrals over [a, a + width] for a >= 0, stable when the interval is
/// thin and/or next to the north pole or the equator.  Besides the lower end
/// a (its distance from the north pole) the caller passes the latitude
/// lat_a = pi/2 - a of that end and the width, each of which it knows more
/// accurately than a difference formed here would be (a thin cell next to
/// the south pole or the equator: the ends are distances rounded relative to
/// themselves, the width is an exact difference of the inputs).
/// (abs_cos and sin_abs_cos are filled by the caller.)
inline AngularIntegrals NorthForm(long double a, long double lat_a, long double width) {
  const long double b = a + width;
  const long double h = 0.5L * width, m = a + h;
  const long double lat_m = lat_a - h;  // latitude of the mid-angle
  const long double sin_m = std::sin(m), cos_m = std::sin(lat_m), sin_h = std::sin(h);
  const long double sin_a = std::sin(a), sin_b = std::sin(b);
  AngularIntegrals q;
  q.width = width;
  q.sin1 = 2.0L * sin_m * sin_h;  // cos a - cos b
  q.cos1 = 2.0L * cos_m * sin_h;  // sin b - sin a
  // (sin^2 b - sin^2 a)/2 = sin(2m) sin(2h)/2.  sin(2m) is small next to
  // the pole (m -> 0) and next to the equator (2m -> pi); it is evaluated
  // from the distance to whichever is nearer: sin(2m) = sin(pi - 2m) = sin(2 lat_m).
  const long double sin_2m = m <= 0.25L * TestPi() ? std::sin(2.0L * m) : std::sin(2.0L * lat_m);
  q.sin_cos = 0.5L * sin_2m * std::sin(width);
  // h - cos(2m) sin(2h)/2 = (2h - sin 2h)/2 + sin^2(m) sin(2h)
  q.sin2 = 0.5L * XMinusSin(width) + sin_m * sin_m * std::sin(width);
  // (cos a - cos b) [sin^2 a + sin^2 b + sin^2 h + sin^2 m]/3
  q.sin3 = q.sin1 * (sin_a * sin_a + sin_b * sin_b + sin_h * sin_h + sin_m * sin_m) / 3.0L;
  // [sin t - t cos t]_a^b = 2 m sin m sin h + 2 cos m (sin h - h cos h)
  q.theta_sin = 2.0L * m * sin_m * sin_h + 2.0L * cos_m * SinMinusXCos(h);
  return q;
}

/// Closed-form angular integrals of a cell, using the mirror image when the
/// cell lies in the southern half.
inline AngularIntegrals ClosedAngularIntegrals(long double theta_minus, long double theta_plus) {
  const long double pi = TestPi();
  const long double s_minus = TestSupplement(theta_minus), s_plus = TestSupplement(theta_plus);
  const bool plus_on_pole = theta_plus >= AMPS::MHD::Reference::kSouthPoleColatitude;
  // Width: the exact upper end is pi when theta_plus denotes the pole.
  const long double width = plus_on_pole ? s_minus : theta_plus - theta_minus;
  const bool south = theta_minus + theta_plus > pi;  // mid-angle beyond the equator
  AngularIntegrals q;
  if (!south) {
    q = NorthForm(theta_minus, TestLatitude(theta_minus), width);
  } else {
    // Mirror theta' = pi - theta maps [theta_minus, theta_plus] to
    // [s_plus, s_plus + width]; the latitude of the mirrored lower end is
    // pi/2 - s_plus = theta_plus - pi/2 = -latitude(theta_plus).
    const AngularIntegrals n = NorthForm(s_plus, -TestLatitude(theta_plus), width);
    q = n;
    q.cos1 = -n.cos1;                          // cos is odd under the mirror
    q.sin_cos = -n.sin_cos;
    q.theta_sin = pi * n.sin1 - n.theta_sin;   // theta = pi - theta'
  }
  // L1 scales of the signed integrands (needed to a few digits only).
  const long double sin_lo = std::sin(theta_minus <= s_minus ? theta_minus : s_minus);
  const long double sin_hi = std::sin(theta_plus <= s_plus ? theta_plus : s_plus);
  const bool straddles_equator = theta_minus < 0.5L * pi && theta_plus > 0.5L * pi;
  if (straddles_equator) {
    q.abs_cos = (1.0L - sin_lo) + (1.0L - sin_hi);
    q.sin_abs_cos = 0.5L * ((1.0L - sin_lo * sin_lo) + (1.0L - sin_hi * sin_hi));
  } else {
    q.abs_cos = std::fabs(q.cos1);
    q.sin_abs_cos = std::fabs(q.sin_cos);
  }
  return q;
}

/// Factored differences of powers of the radius.
struct RadialIntegrals {
  long double d1 = 0.0L;  ///< r_plus - r_minus
  long double d2 = 0.0L;  ///< r_plus^2 - r_minus^2
  long double d3 = 0.0L;  ///< r_plus^3 - r_minus^3
  long double d4 = 0.0L;
  long double d5 = 0.0L;
  long double d6 = 0.0L;
};

inline RadialIntegrals ClosedRadialIntegrals(long double a, long double b) {
  RadialIntegrals q;
  q.d1 = b - a;
  q.d2 = q.d1 * (b + a);
  q.d3 = q.d1 * (b * b + b * a + a * a);
  q.d4 = q.d1 * (b + a) * (b * b + a * a);
  q.d5 = q.d1 * (b * b * b * b + b * b * b * a + b * b * a * a + b * a * a * a + a * a * a * a);
  q.d6 = q.d3 * (b * b * b + a * a * a);
  return q;
}

/// Closed-form cell measures (same members as CellMeasures, values only),
/// plus the L1 scales of the signed integrals.
struct ClosedCell {
  long double volume, meridian_area;
  long double integral_r, integral_theta, integral_R, integral_z, integral_R2;
  long double integral_r3_over_3, integral_minus_cos_theta, integral_inv_r;
  long double integral_cot_theta_over_r;
  long double scale_z, scale_minus_cos_theta, scale_cot_theta_over_r;
};

inline ClosedCell ClosedCellMeasures(const AMPS::MHD::Reference::RingCell& c) {
  const long double two_pi = 2.0L * TestPi();
  const RadialIntegrals r = ClosedRadialIntegrals(c.r_minus, c.r_plus);
  const AngularIntegrals a = ClosedAngularIntegrals(c.theta_minus, c.theta_plus);
  ClosedCell q;
  q.volume = two_pi * (r.d3 / 3.0L) * a.sin1;
  q.meridian_area = 0.5L * r.d2 * a.width;
  q.integral_r = two_pi * (r.d4 / 4.0L) * a.sin1;
  q.integral_theta = two_pi * (r.d3 / 3.0L) * a.theta_sin;
  q.integral_R = two_pi * (r.d4 / 4.0L) * a.sin2;
  q.integral_z = two_pi * (r.d4 / 4.0L) * a.sin_cos;
  q.integral_R2 = two_pi * (r.d5 / 5.0L) * a.sin3;
  q.integral_r3_over_3 = two_pi * (r.d6 / 18.0L) * a.sin1;
  q.integral_minus_cos_theta = -two_pi * (r.d3 / 3.0L) * a.sin_cos;
  q.integral_inv_r = two_pi * (r.d2 / 2.0L) * a.sin1;
  q.integral_cot_theta_over_r = two_pi * (r.d2 / 2.0L) * a.cos1;
  q.scale_z = two_pi * (r.d4 / 4.0L) * a.sin_abs_cos;
  q.scale_minus_cos_theta = two_pi * (r.d3 / 3.0L) * a.sin_abs_cos;
  q.scale_cot_theta_over_r = two_pi * (r.d2 / 2.0L) * a.abs_cos;
  return q;
}

/// Closed-form face measures: area and the three first moments.
struct ClosedFace {
  long double area, integral_R, integral_r, integral_theta;
};

inline ClosedFace ClosedRadialFace(const AMPS::MHD::Reference::RadialFace& f) {
  const long double two_pi = 2.0L * TestPi();
  const AngularIntegrals a = ClosedAngularIntegrals(f.theta_minus, f.theta_plus);
  ClosedFace q;
  q.area = two_pi * f.r * f.r * a.sin1;
  q.integral_R = two_pi * f.r * f.r * f.r * a.sin2;
  q.integral_r = q.area * f.r;
  q.integral_theta = two_pi * f.r * f.r * a.theta_sin;
  return q;
}

inline ClosedFace ClosedAngularFace(const AMPS::MHD::Reference::AngularFace& f) {
  const long double two_pi = 2.0L * TestPi();
  const RadialIntegrals r = ClosedRadialIntegrals(f.r_minus, f.r_plus);
  const long double s = TestSupplement(f.theta);
  const long double sin_t = std::sin(f.theta <= s ? f.theta : s);
  ClosedFace q;
  q.area = two_pi * sin_t * (r.d2 / 2.0L);
  q.integral_R = two_pi * sin_t * sin_t * (r.d3 / 3.0L);
  q.integral_r = two_pi * sin_t * (r.d3 / 3.0L);
  q.integral_theta = q.area * f.theta;
  return q;
}

}  // namespace amhd_geometry_test

#endif  // AMPS_MHD_REFERENCE_GEOMETRY_RING_CLOSED_FORMS_HPP
