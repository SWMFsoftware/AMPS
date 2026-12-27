// ring_measures.cpp -- ring measures by tensor Gauss-Legendre quadrature of
// the defining integrals (see ring_measures.hpp for conventions, accuracy and
// failure behaviour).  No closed-form antiderivative is used in this file.

#include "amps_mhd_reference/ring_measures.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>

#include "ring_core.hpp"

namespace AMPS::MHD::Reference {

namespace {

constexpr long double kEpsilon = std::numeric_limits<long double>::epsilon();

/// Gauss-Legendre points per panel in r.  Every radial integrand of this file
/// is a polynomial of degree <= 5 (the measure r^2 times r^3/3), for which a
/// rule with >= 3 points is exact; 4 points integrate degree 7 exactly and
/// leave one order of margin.
constexpr int kRadialOrder = 4;

/// Gauss-Legendre points per panel in theta.  The angular integrands are
/// sin(theta) times one of 1, theta, sin, cos, sin^2, cot: entire functions
/// whose 32nd derivative is bounded by 3^32 * pi.  The n-point error bound
/// h^(2n+1) (n!)^4 / ((2n+1) ((2n)!)^3) max|f^(2n)| with n = 16 and panel
/// width h <= pi is below 1e-22, three orders under epsilon.
constexpr int kAngularOrder = 16;

/// Levels of uniform refinement tried before giving up.  Level L uses 2^L
/// panels per direction.  Levels 0 and 1 agree to rounding for every valid
/// input (see the bounds above); the further levels only guard against an
/// unexpected defect and are reported through kConvergenceFailure if they do
/// not settle either.
constexpr int kMaxLevel = 5;

/// Rounding of the product 2 pi * r * sin(theta) in RingLength: two products
/// and the sine, each within one unit in the last place, plus the rounding of
/// the pole distance entering the sine.
constexpr long double kRingLengthRoundoffFactor = 4.0L;

std::string Fmt(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.21Lg", v);
  return buf;
}

const GaussLegendreRule& RadialRule() {
  static const GaussLegendreRule rule(kRadialOrder);
  return rule;
}

const GaussLegendreRule& AngularRule() {
  static const GaussLegendreRule rule(kAngularOrder);
  return rule;
}

/// K integrals (and the integrals of the absolute integrands) on one level.
/// The integrals are accumulated with compensation; the L1 norms only scale
/// the rounding allowance and are accumulated plainly.
template <std::size_t K>
struct LevelSums {
  std::array<detail::CompensatedSum, K> q;
  std::array<long double, K> l1{};
  void Add(std::size_t k, long double term) {
    q[k].Add(term);
    l1[k] += std::fabs(term);
  }
};

/// Runs `integrate_level(level, sums)` for level = 0, 1, ... until two
/// successive levels agree to the rounding allowance in every component, and
/// returns the finer level with error estimate
///     |finer - coarser| + kQuadratureRoundoffFactor * epsilon * L1.
template <std::size_t K, class IntegrateLevel>
std::array<Estimate, K> ConvergedLevels(const IntegrateLevel& integrate_level, const char* where) {
  std::array<long double, K> previous{};
  for (int level = 0; level <= kMaxLevel; ++level) {
    LevelSums<K> sums;
    integrate_level(level, &sums);
    std::array<Estimate, K> out{};
    bool settled = level > 0;
    for (std::size_t k = 0; k < K; ++k) {
      const long double value = sums.q[k].Value();
      const long double allowance = kQuadratureRoundoffFactor * kEpsilon * sums.l1[k];
      const long double difference = std::fabs(value - previous[k]);
      if (!std::isfinite(value)) {
        throw ReferenceError(ErrorKind::kInvalidInput, where,
                             "non-finite measure (overflow of the input radii?)");
      }
      if (level > 0 && difference > allowance) settled = false;
      out[k].value = value;
      out[k].abs_error = difference + allowance;
      previous[k] = value;
    }
    if (settled) return out;
  }
  throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                       "successive quadrature levels did not agree to rounding up to level " +
                           std::to_string(kMaxLevel));
}

/// value = numerator / denominator with first-order error propagation.
Estimate Ratio(const Estimate& numerator, const Estimate& denominator) {
  Estimate out;
  out.value = numerator.value / denominator.value;
  out.abs_error = (numerator.abs_error + std::fabs(out.value) * denominator.abs_error) /
                  std::fabs(denominator.value);
  return out;
}

}  // namespace

namespace detail {

void RequireColatitude(long double theta, const char* where) {
  if (!std::isfinite(theta) || theta < 0.0L || theta > kPi) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "colatitude " + Fmt(theta) + " outside [0, kPi]");
  }
}

void RequirePositiveRadius(long double r, const char* where) {
  if (!std::isfinite(r) || !(r > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where, "radius " + Fmt(r) + " must be finite and > 0");
  }
}

void RequireRadialInterval(long double r_minus, long double r_plus, const char* where) {
  if (!std::isfinite(r_minus) || !std::isfinite(r_plus) || !(r_minus > 0.0L) ||
      !(r_plus > r_minus)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "radii must be finite with 0 < r_minus < r_plus: r_minus=" + Fmt(r_minus) +
                             " r_plus=" + Fmt(r_plus));
  }
}

AngularInterval MakeAngularInterval(long double theta_minus, long double theta_plus,
                                    const char* where) {
  RequireColatitude(theta_minus, where);
  RequireColatitude(theta_plus, where);
  AngularInterval interval;
  interval.north_minus = theta_minus;
  interval.south_plus = ColatitudeSupplement(theta_plus);
  // The end nearer to the equator carries the latitude of the interval.
  const long double latitude_minus = ColatitudeLatitude(theta_minus);
  const long double latitude_plus = ColatitudeLatitude(theta_plus);
  interval.lower_end_nearer_equator = std::fabs(latitude_minus) <= std::fabs(latitude_plus);
  interval.latitude_near = interval.lower_end_nearer_equator ? latitude_minus : latitude_plus;
  // With theta_plus on the south pole the upper end is exactly pi, so the
  // width is the supplement of the lower end; otherwise it is the plain
  // difference of the two real numbers (exact when they are within a factor
  // of two of each other, rounded to one ulp otherwise).
  interval.width =
      IsSouthPole(theta_plus) ? ColatitudeSupplement(theta_minus) : theta_plus - theta_minus;
  if (!(interval.width > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "colatitudes must satisfy theta_minus < theta_plus: theta_minus=" +
                             Fmt(theta_minus) + " theta_plus=" + Fmt(theta_plus));
  }
  return interval;
}

MeridianPoint PointFromDistances(long double r, long double north, long double south,
                                 long double latitude) noexcept {
  MeridianPoint p;
  p.r = r;
  p.theta = north;
  p.supplement = south;
  p.latitude = latitude;
  // sin(pi - s) = sin(s): use the smaller pole distance.
  p.sin_theta = std::sin(north <= south ? north : south);
  // cos(theta) = sin(pi/2 - theta).
  p.cos_theta = std::sin(latitude);
  p.R = r * p.sin_theta;
  p.z = r * p.cos_theta;
  return p;
}

}  // namespace detail

bool IsSouthPole(long double theta) noexcept { return theta >= kSouthPoleColatitude; }

bool IsOnAxis(long double theta) noexcept { return theta == 0.0L || IsSouthPole(theta); }

long double ColatitudeSupplement(long double theta) {
  detail::RequireColatitude(theta, "ColatitudeSupplement");
  if (IsSouthPole(theta)) return 0.0L;
  // kPi - theta is exact for theta >= kPi/2 (Sterbenz) and rounded to one ulp
  // of a number >= pi/2 otherwise; the second word of pi restores the part of
  // pi that kPi cannot hold.  theta < kSouthPoleColatitude here, so the
  // result is >= 1.2e-16 and the correction never cancels it.
  return (kPi - theta) + detail::kPiLow;
}

long double ColatitudeLatitude(long double theta) {
  detail::RequireColatitude(theta, "ColatitudeLatitude");
  if (IsSouthPole(theta)) return -0.5L * kPi;  // the low word is below rounding here
  // kPi/2 - theta is exact for theta in [kPi/4, kPi] (Sterbenz) and rounded to
  // one ulp of a number >= pi/4 otherwise; half the second word of pi
  // restores what kPi/2 cannot hold (2.5e-20, relevant only near the equator).
  return (0.5L * kPi - theta) + 0.5L * detail::kPiLow;
}

MeridianPoint MakeMeridianPoint(long double r, long double theta) {
  if (!std::isfinite(r) || r < 0.0L) {
    throw ReferenceError(ErrorKind::kInvalidInput, "MakeMeridianPoint",
                         "radius " + Fmt(r) + " must be finite and >= 0");
  }
  detail::RequireColatitude(theta, "MakeMeridianPoint");
  return detail::PointFromDistances(r, theta, ColatitudeSupplement(theta),
                                    ColatitudeLatitude(theta));
}

CellMeasures ComputeCellMeasures(const RingCell& cell) {
  const char* where = "ComputeCellMeasures";
  detail::RequireRadialInterval(cell.r_minus, cell.r_plus, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(cell.theta_minus, cell.theta_plus, where);
  const long double dr = cell.r_plus - cell.r_minus;
  const GaussLegendreRule& rule_r = RadialRule();
  const GaussLegendreRule& rule_t = AngularRule();

  // Index of each integral in the level sums.
  enum : std::size_t {
    kVolume, kR1, kTheta, kCylR, kZ, kCylR2, kR3Over3, kMinusCos, kInvR, kCotOverR, kMeridian, kCount
  };

  const auto integrate_level = [&](int level, LevelSums<kCount>* sums) {
    const std::int64_t n = std::int64_t{1} << level;
    const long double inv_n = 1.0L / static_cast<long double>(n);
    for (std::int64_t kt = 0; kt < n; ++kt) {
      for (std::size_t j = 0; j < rule_t.unit_nodes().size(); ++j) {
        // Parameter of the theta node and its complement, both without
        // cancellation (integers are exact in long double).
        const long double t = (static_cast<long double>(kt) + rule_t.unit_nodes()[j]) * inv_n;
        const long double tc =
            (static_cast<long double>(n - 1 - kt) + rule_t.unit_complements()[j]) * inv_n;
        const long double weight_t = rule_t.unit_weights()[j] * inv_n * angle.width;
        // Trigonometric values of this colatitude node (unit radius); the
        // radial loop only scales R and z.
        MeridianPoint p = detail::PointOnInterval(1.0L, angle, t, tc);
        for (std::int64_t ku = 0; ku < n; ++ku) {
          for (std::size_t i = 0; i < rule_r.unit_nodes().size(); ++i) {
            const long double u = (static_cast<long double>(ku) + rule_r.unit_nodes()[i]) * inv_n;
            p.r = cell.r_minus + dr * u;
            p.R = p.r * p.sin_theta;
            p.z = p.r * p.cos_theta;
            const long double weight = weight_t * rule_r.unit_weights()[i] * inv_n * dr;
            // dV per unit (dr dtheta): the defining measure 2 pi r^2 sin(theta).
            const long double dv = weight * kTwoPi * p.r * p.r * p.sin_theta;
            sums->Add(kVolume, dv);
            sums->Add(kR1, dv * p.r);
            sums->Add(kTheta, dv * p.theta);
            sums->Add(kCylR, dv * p.R);
            sums->Add(kZ, dv * p.z);
            sums->Add(kCylR2, dv * p.R * p.R);
            sums->Add(kR3Over3, dv * (p.r * p.r * p.r / 3.0L));
            sums->Add(kMinusCos, dv * (-p.cos_theta));
            sums->Add(kInvR, dv / p.r);
            // cot(theta)/r: sin(theta) > 0 at every (interior) node.
            sums->Add(kCotOverR, dv * (p.cos_theta / (p.sin_theta * p.r)));
            // Meridian cross-section: measure r dr dtheta.
            sums->Add(kMeridian, weight * p.r);
          }
        }
      }
    }
  };
  const std::array<Estimate, kCount> q = ConvergedLevels<kCount>(integrate_level, where);

  CellMeasures out;
  out.volume = q[kVolume];
  out.meridian_area = q[kMeridian];
  out.integral_r = q[kR1];
  out.integral_theta = q[kTheta];
  out.integral_R = q[kCylR];
  out.integral_z = q[kZ];
  out.integral_R2 = q[kCylR2];
  out.integral_r3_over_3 = q[kR3Over3];
  out.integral_minus_cos_theta = q[kMinusCos];
  out.integral_inv_r = q[kInvR];
  out.integral_cot_theta_over_r = q[kCotOverR];
  out.mean_r = Ratio(out.integral_r, out.volume);
  out.mean_theta = Ratio(out.integral_theta, out.volume);
  out.mean_R = Ratio(out.integral_R, out.volume);
  out.mean_z = Ratio(out.integral_z, out.volume);
  out.mean_R2 = Ratio(out.integral_R2, out.volume);
  out.mean_r3_over_3 = Ratio(out.integral_r3_over_3, out.volume);
  out.mean_minus_cos_theta = Ratio(out.integral_minus_cos_theta, out.volume);
  return out;
}

FaceMeasures ComputeRadialFaceMeasures(const RadialFace& face) {
  const char* where = "ComputeRadialFaceMeasures";
  detail::RequirePositiveRadius(face.r, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(face.theta_minus, face.theta_plus, where);
  const GaussLegendreRule& rule_t = AngularRule();

  enum : std::size_t { kArea, kCylR, kR1, kTheta, kCount };
  const auto integrate_level = [&](int level, LevelSums<kCount>* sums) {
    const std::int64_t n = std::int64_t{1} << level;
    const long double inv_n = 1.0L / static_cast<long double>(n);
    for (std::int64_t kt = 0; kt < n; ++kt) {
      for (std::size_t j = 0; j < rule_t.unit_nodes().size(); ++j) {
        const long double t = (static_cast<long double>(kt) + rule_t.unit_nodes()[j]) * inv_n;
        const long double tc =
            (static_cast<long double>(n - 1 - kt) + rule_t.unit_complements()[j]) * inv_n;
        const MeridianPoint p = detail::PointOnInterval(face.r, angle, t, tc);
        // dA per unit dtheta: 2 pi r^2 sin(theta).
        const long double da =
            rule_t.unit_weights()[j] * inv_n * angle.width * kTwoPi * p.r * p.r * p.sin_theta;
        sums->Add(kArea, da);
        sums->Add(kCylR, da * p.R);
        sums->Add(kR1, da * p.r);
        sums->Add(kTheta, da * p.theta);
      }
    }
  };
  const std::array<Estimate, kCount> q = ConvergedLevels<kCount>(integrate_level, where);

  FaceMeasures out;
  out.collapsed = false;
  out.area = q[kArea];
  out.integral_R = q[kCylR];
  out.integral_r = q[kR1];
  out.integral_theta = q[kTheta];
  out.mean_R = Ratio(out.integral_R, out.area);
  out.mean_r = Ratio(out.integral_r, out.area);
  out.mean_theta = Ratio(out.integral_theta, out.area);
  return out;
}

FaceMeasures ComputeAngularFaceMeasures(const AngularFace& face) {
  const char* where = "ComputeAngularFaceMeasures";
  detail::RequireColatitude(face.theta, where);
  detail::RequireRadialInterval(face.r_minus, face.r_plus, where);
  const long double dr = face.r_plus - face.r_minus;
  const GaussLegendreRule& rule_r = RadialRule();
  const bool collapsed = IsOnAxis(face.theta);
  const MeridianPoint direction = MakeMeridianPoint(1.0L, face.theta);  // unit radius: sin, cos only

  // kWeight0, kWeight1: integrals of 2 pi r and 2 pi r^2, i.e. the area and
  // the r-moment per unit sin(theta).  Their ratio is the area-weighted mean
  // radius, which does not depend on theta and therefore survives the
  // collapse of the face onto the axis.
  enum : std::size_t { kArea, kCylR, kR1, kTheta, kWeight0, kWeight1, kCount };
  const auto integrate_level = [&](int level, LevelSums<kCount>* sums) {
    const std::int64_t n = std::int64_t{1} << level;
    const long double inv_n = 1.0L / static_cast<long double>(n);
    for (std::int64_t ku = 0; ku < n; ++ku) {
      for (std::size_t i = 0; i < rule_r.unit_nodes().size(); ++i) {
        const long double u = (static_cast<long double>(ku) + rule_r.unit_nodes()[i]) * inv_n;
        const long double r = face.r_minus + dr * u;
        const long double weight = rule_r.unit_weights()[i] * inv_n * dr;
        // dA per unit dr: 2 pi r sin(theta).
        const long double da = weight * kTwoPi * r * direction.sin_theta;
        sums->Add(kArea, da);
        sums->Add(kCylR, da * (r * direction.sin_theta));
        sums->Add(kR1, da * r);
        sums->Add(kTheta, da * face.theta);
        sums->Add(kWeight0, weight * kTwoPi * r);
        sums->Add(kWeight1, weight * kTwoPi * r * r);
      }
    }
  };
  const std::array<Estimate, kCount> q = ConvergedLevels<kCount>(integrate_level, where);

  FaceMeasures out;
  out.collapsed = collapsed;
  if (collapsed) {
    // Zero-measure object: exact zeros (Estimate() is {0, 0}), limits for the means.
    out.area = Estimate();
    out.integral_R = Estimate();
    out.integral_r = Estimate();
    out.integral_theta = Estimate();
    out.mean_R = Estimate();
    out.mean_r = Ratio(q[kWeight1], q[kWeight0]);
    out.mean_theta.value = face.theta;
    out.mean_theta.abs_error = 0.0L;
    return out;
  }
  out.area = q[kArea];
  out.integral_R = q[kCylR];
  out.integral_r = q[kR1];
  out.integral_theta = q[kTheta];
  out.mean_R = Ratio(out.integral_R, out.area);
  out.mean_r = Ratio(out.integral_r, out.area);
  out.mean_theta = Ratio(out.integral_theta, out.area);
  return out;
}

Estimate RingLength(long double r, long double theta) {
  const char* where = "RingLength";
  detail::RequirePositiveRadius(r, where);
  detail::RequireColatitude(theta, where);
  Estimate out;
  if (IsOnAxis(theta)) return out;  // exactly {0, 0}
  const MeridianPoint p = MakeMeridianPoint(r, theta);
  out.value = kTwoPi * p.R;
  out.abs_error = kRingLengthRoundoffFactor * kEpsilon * out.value;
  return out;
}

}  // namespace AMPS::MHD::Reference
