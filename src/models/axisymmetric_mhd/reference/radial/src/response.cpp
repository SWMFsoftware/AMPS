// response.cpp -- validation, interpolation and shell means of a stored
// response (see response.hpp for the definitions and the accuracy).

#include "amps_mhd_reference_radial/response.hpp"

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

namespace AMPS::MHD::Reference::Radial {

namespace {

using Real = long double;

/// Allowed deviation of a stored radius from r_min + i h, as a multiple of
/// the binary64 rounding unit of r_max.  The stored radii are rounded once
/// from long double, so the true deviation is half a unit.
constexpr double kGridToleranceUlps = 8.0;

/// Allowed relative deviation of a stored equilibrium value from the analytic
/// one.  Values written by this code agree to one binary64 rounding (1.1e-16);
/// the allowance covers a different math library (the static state uses exp).
constexpr double kEquilibriumRelativeTolerance = 1.0e-13;

/// Allowed relative deviation of time_step_s from final_time_s / steps.
constexpr double kTimeStepRelativeTolerance = 1.0e-14;

/// Number of points of the Gauss-Legendre rule of the shell mean.  The
/// integrand (degree-5 interpolant times r^2) has degree 7; a rule with n
/// points is exact up to degree 2 n - 1.
constexpr int kMeanQuadraturePoints = 4;

std::string Num(Real value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.17Lg", value);
  return buffer;
}

[[noreturn]] void Invalid(const char* where, const std::string& message) {
  throw ReferenceError(ErrorKind::kInvalidInput, where, message);
}

void RequireColumn(const char* where, const char* name, const std::vector<double>& column,
                   std::size_t size) {
  if (column.size() != size) {
    Invalid(where, std::string(name) + " has " + std::to_string(column.size()) +
                       " values, expected " + std::to_string(size));
  }
  for (std::size_t k = 0; k < size; ++k) {
    if (!std::isfinite(column[k])) {
      Invalid(where, std::string(name) + "[" + std::to_string(k) + "] is not finite");
    }
  }
}

/// |got - expected| <= tolerance * |expected|, with exact agreement required
/// when the expected value is zero.
bool CloseRelative(Real got, Real expected, Real tolerance) {
  return std::fabs(got - expected) <= tolerance * std::fabs(expected);
}

/// Nodes (in [-1, 1]) and weights of the four-point Gauss-Legendre rule:
/// nodes +-sqrt(3/7 -+ (2/7) sqrt(6/5)), weights (18 +- sqrt(30)) / 36.
struct GaussRule {
  Real node[kMeanQuadraturePoints];
  Real weight[kMeanQuadraturePoints];
};

GaussRule FourPointGaussLegendre() {
  const Real inner = std::sqrt(3.0L / 7.0L - (2.0L / 7.0L) * std::sqrt(6.0L / 5.0L));
  const Real outer = std::sqrt(3.0L / 7.0L + (2.0L / 7.0L) * std::sqrt(6.0L / 5.0L));
  const Real w_inner = (18.0L + std::sqrt(30.0L)) / 36.0L;
  const Real w_outer = (18.0L - std::sqrt(30.0L)) / 36.0L;
  return {{-outer, -inner, inner, outer}, {w_outer, w_inner, w_inner, w_outer}};
}

}  // namespace

void ValidateResponseProfile(const ResponseProfile& profile) {
  const char* where = "ValidateResponseProfile";
  ValidateParameters(profile.parameters);
  const int n = profile.number_of_points;
  if (n < kInterpolationPoints) {
    Invalid(where, "number_of_points = " + std::to_string(n) + " is below the minimum " +
                       std::to_string(kInterpolationPoints));
  }
  if (!std::isfinite(profile.courant_number) || !(profile.courant_number > 0.0)) {
    Invalid(where, "courant_number must be finite and positive");
  }
  if (!std::isfinite(profile.final_time_s) || profile.final_time_s < 0.0) {
    Invalid(where, "final_time_s must be finite and not negative");
  }
  if (profile.number_of_steps < 0) Invalid(where, "number_of_steps must not be negative");
  if ((profile.number_of_steps == 0) != (profile.final_time_s == 0.0)) {
    Invalid(where, "number_of_steps is zero if and only if final_time_s is zero");
  }
  const Real expected_step =
      profile.number_of_steps > 0
          ? static_cast<Real>(profile.final_time_s) / static_cast<Real>(profile.number_of_steps)
          : 0.0L;
  if (!std::isfinite(profile.time_step_s) ||
      !CloseRelative(profile.time_step_s, expected_step, kTimeStepRelativeTolerance)) {
    Invalid(where, "time_step_s = " + Num(profile.time_step_s) +
                       " s differs from final_time_s / number_of_steps = " + Num(expected_step) +
                       " s");
  }
  if (profile.filter_strength != 0.0) {
    Invalid(where, "filter_strength must be 0: this code has no filter, got " +
                       Num(profile.filter_strength));
  }

  const std::size_t size = static_cast<std::size_t>(n);
  RequireColumn(where, "r_m", profile.r_m, size);
  RequireColumn(where, "d_density_kg_per_m3", profile.d_density_kg_per_m3, size);
  RequireColumn(where, "d_velocity_m_per_s", profile.d_velocity_m_per_s, size);
  RequireColumn(where, "d_pressure_pa", profile.d_pressure_pa, size);
  RequireColumn(where, "equilibrium_density_kg_per_m3", profile.equilibrium_density_kg_per_m3,
                size);
  RequireColumn(where, "equilibrium_velocity_m_per_s", profile.equilibrium_velocity_m_per_s,
                size);
  RequireColumn(where, "equilibrium_pressure_pa", profile.equilibrium_pressure_pa, size);

  const Real r_min = profile.parameters.r_min_m;
  const Real length = static_cast<Real>(profile.parameters.r_max_m) - r_min;
  const Real grid_tolerance =
      static_cast<Real>(kGridToleranceUlps) * DBL_EPSILON * profile.parameters.r_max_m;
  for (int i = 0; i < n; ++i) {
    const std::size_t k = static_cast<std::size_t>(i);
    const Real r_expected = r_min + (length * static_cast<Real>(i)) / (n - 1);
    if (!(std::fabs(profile.r_m[k] - r_expected) <= grid_tolerance)) {
      Invalid(where, "r_m[" + std::to_string(i) + "] = " + Num(profile.r_m[k]) +
                         " m is not the uniform grid point " + Num(r_expected) + " m");
    }
    const PrimitiveState q = EquilibriumState(profile.parameters, r_expected);
    if (!CloseRelative(profile.equilibrium_density_kg_per_m3[k], q.density_kg_per_m3,
                       kEquilibriumRelativeTolerance) ||
        !CloseRelative(profile.equilibrium_velocity_m_per_s[k], q.velocity_m_per_s,
                       kEquilibriumRelativeTolerance) ||
        !CloseRelative(profile.equilibrium_pressure_pa[k], q.pressure_pa,
                       kEquilibriumRelativeTolerance)) {
      Invalid(where, "the equilibrium columns at point " + std::to_string(i) +
                         " do not match the analytic " +
                         std::string(ToString(profile.parameters.equilibrium)) +
                         " equilibrium of the stated parameters");
    }
  }
}

ResponseEvaluator::ResponseEvaluator(const ResponseProfile& profile) {
  ValidateResponseProfile(profile);
  number_of_points_ = profile.number_of_points;
  r_min_m_ = profile.parameters.r_min_m;
  r_max_m_ = profile.parameters.r_max_m;
  spacing_m_ = (r_max_m_ - r_min_m_) / (number_of_points_ - 1);
  d_density_.assign(profile.d_density_kg_per_m3.begin(), profile.d_density_kg_per_m3.end());
  d_velocity_.assign(profile.d_velocity_m_per_s.begin(), profile.d_velocity_m_per_s.end());
  d_pressure_.assign(profile.d_pressure_pa.begin(), profile.d_pressure_pa.end());
}

int ResponseEvaluator::IntervalOf(long double r_m) const {
  const Real position = (r_m - r_min_m_) / spacing_m_;  // in units of h
  int interval = static_cast<int>(std::floor(position));
  if (interval < 0) interval = 0;
  if (interval > number_of_points_ - 2) interval = number_of_points_ - 2;
  return interval;
}

ResponseValue ResponseEvaluator::Interpolate(int interval, long double r_m) const {
  // Six-point stencil i-2 .. i+3 of the interval [r_i, r_i+1], shifted to
  // stay inside 0 .. N-1.
  int first = interval - (kInterpolationPoints / 2 - 1);
  if (first < 0) first = 0;
  if (first > number_of_points_ - kInterpolationPoints) {
    first = number_of_points_ - kInterpolationPoints;
  }
  // s: position in units of h measured from the first stencil point, so the
  // stencil points are s = 0, 1, .., 5.
  const Real s = (r_m - r_min_m_) / spacing_m_ - static_cast<Real>(first);
  // Lagrange basis L_m(s) = product over q != m of (s - q) / (m - q).  At a
  // stencil point one factor is exactly zero for every m but one, so the
  // stored value is reproduced exactly.
  Real basis[kInterpolationPoints];
  for (int m = 0; m < kInterpolationPoints; ++m) {
    Real value = 1.0L;
    for (int q = 0; q < kInterpolationPoints; ++q) {
      if (q != m) value *= (s - static_cast<Real>(q)) / static_cast<Real>(m - q);
    }
    basis[m] = value;
  }
  ResponseValue result;
  for (int m = 0; m < kInterpolationPoints; ++m) {
    const std::size_t k = static_cast<std::size_t>(first + m);
    result.d_density_kg_per_m3 += basis[m] * d_density_[k];
    result.d_velocity_m_per_s += basis[m] * d_velocity_[k];
    result.d_pressure_pa += basis[m] * d_pressure_[k];
  }
  return result;
}

ResponseValue ResponseEvaluator::PointValue(long double r_m) const {
  if (!std::isfinite(r_m) || r_m < r_min_m_ || r_m > r_max_m_) {
    Invalid("ResponseEvaluator::PointValue",
            "r = " + Num(r_m) + " m is outside the domain [" + Num(r_min_m_) + ", " +
                Num(r_max_m_) + "] m; the reference does not extrapolate");
  }
  return Interpolate(IntervalOf(r_m), r_m);
}

ResponseValue ResponseEvaluator::CellMean(long double r_lo_m, long double r_hi_m) const {
  const char* where = "ResponseEvaluator::CellMean";
  if (!std::isfinite(r_lo_m) || !std::isfinite(r_hi_m) || !(r_lo_m < r_hi_m)) {
    Invalid(where, "the shell must satisfy r_lo < r_hi, got [" + Num(r_lo_m) + ", " +
                       Num(r_hi_m) + "] m");
  }
  if (r_lo_m < r_min_m_ || r_hi_m > r_max_m_) {
    Invalid(where, "the shell [" + Num(r_lo_m) + ", " + Num(r_hi_m) +
                       "] m is not inside the domain [" + Num(r_min_m_) + ", " + Num(r_max_m_) +
                       "] m; the reference does not extrapolate");
  }
  static const GaussRule rule = FourPointGaussLegendre();
  const int first_interval = IntervalOf(r_lo_m);
  const int last_interval = IntervalOf(r_hi_m);
  ResponseValue integral;  // integral of f r^2 dr [unit of f times m^3]
  for (int interval = first_interval; interval <= last_interval; ++interval) {
    // Part of the shell inside the grid interval: one polynomial piece.
    const Real grid_lo = r_min_m_ + spacing_m_ * static_cast<Real>(interval);
    const Real grid_hi = r_min_m_ + spacing_m_ * static_cast<Real>(interval + 1);
    const Real a = interval == first_interval ? r_lo_m : grid_lo;
    const Real b = interval == last_interval ? r_hi_m : grid_hi;
    if (!(b > a)) continue;  // the shell ends exactly on a grid point
    const Real mid = 0.5L * (a + b);
    const Real half = 0.5L * (b - a);
    for (int q = 0; q < kMeanQuadraturePoints; ++q) {
      const Real r = mid + half * rule.node[q];
      const Real measure = rule.weight[q] * half * r * r;  // weight times r^2 dr
      const ResponseValue f = Interpolate(interval, r);
      integral.d_density_kg_per_m3 += measure * f.d_density_kg_per_m3;
      integral.d_velocity_m_per_s += measure * f.d_velocity_m_per_s;
      integral.d_pressure_pa += measure * f.d_pressure_pa;
    }
  }
  // integral of r^2 dr = (r_hi^3 - r_lo^3) / 3, factored to avoid the
  // cancellation of the cubes for a thin shell.
  const Real volume = (r_hi_m - r_lo_m) *
                      (r_hi_m * r_hi_m + r_hi_m * r_lo_m + r_lo_m * r_lo_m) / 3.0L;
  ResponseValue mean;
  mean.d_density_kg_per_m3 = integral.d_density_kg_per_m3 / volume;
  mean.d_velocity_m_per_s = integral.d_velocity_m_per_s / volume;
  mean.d_pressure_pa = integral.d_pressure_pa / volume;
  return mean;
}

long double VolumeWeightedL1(const std::vector<double>& r_m, const std::vector<double>& values) {
  const char* where = "VolumeWeightedL1";
  if (r_m.size() != values.size() || r_m.size() < 2) {
    Invalid(where, "need two arrays of the same length >= 2, got " + std::to_string(r_m.size()) +
                       " and " + std::to_string(values.size()));
  }
  const std::size_t last = r_m.size() - 1;
  const Real spacing = (static_cast<Real>(r_m[last]) - static_cast<Real>(r_m[0])) /
                       static_cast<Real>(last);
  if (!(spacing > 0.0L)) Invalid(where, "the radii must increase");
  Real sum = 0.0L;
  for (std::size_t k = 0; k <= last; ++k) {
    const Real r = r_m[k];
    const Real weight = (k == 0 || k == last) ? 0.5L : 1.0L;  // trapezoidal rule
    sum += weight * r * r * std::fabs(static_cast<Real>(values[k]));
  }
  return sum * spacing;
}

}  // namespace AMPS::MHD::Reference::Radial
