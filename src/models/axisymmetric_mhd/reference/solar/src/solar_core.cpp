// solar_core.cpp -- implementation of the private helpers (see solar_core.hpp).

#include "solar_core.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace AMPS::MHD::Reference::Solar::detail {

std::string Num(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.21Lg", v);
  return buf;
}

void Invalid(const char* where, const std::string& message) {
  throw ReferenceError(ErrorKind::kInvalidInput, where, message);
}

void RequireFinite(const char* where, const char* name, long double v) {
  if (!std::isfinite(v)) Invalid(where, std::string(name) + " = " + Num(v) + " is not finite");
}

void RequirePositive(const char* where, const char* name, long double v) {
  if (!(std::isfinite(v) && v > 0.0L)) {
    Invalid(where, std::string(name) + " = " + Num(v) + " must be finite and positive");
  }
}

void RequireBand(const char* where, long double t1, long double t2) {
  if (!(std::isfinite(t1) && std::isfinite(t2) && t1 >= 0.0L && t1 <= t2 && t2 <= kPi)) {
    Invalid(where, "band requires 0 <= theta_min <= theta_max <= pi; got theta_min = " +
                       Num(t1) + ", theta_max = " + Num(t2));
  }
}

void RequireRadialInterval(const char* where, long double a, long double b) {
  if (!(std::isfinite(a) && std::isfinite(b) && a > 0.0L && a <= b)) {
    Invalid(where, "radial interval requires 0 < r_min <= r_max; got r_min = " + Num(a) +
                       ", r_max = " + Num(b));
  }
}

void RequireTimeInterval(const char* where, long double t_a, long double t_b) {
  if (!(std::isfinite(t_a) && std::isfinite(t_b) && t_a <= t_b)) {
    Invalid(where, "time interval requires t_a <= t_b; got t_a = " + Num(t_a) + ", t_b = " +
                       Num(t_b));
  }
}

void RequireRefinement(const char* where, int refinement) {
  if (refinement < 1) {
    Invalid(where, "refinement = " + std::to_string(refinement) + " must be >= 1");
  }
}

long double CosDifference(long double t1, long double t2) {
  return 2.0L * std::sin(0.5L * (t1 + t2)) * std::sin(0.5L * (t2 - t1));
}

long double Sinc(long double x) {
  // Below this argument the series is used; its first neglected term is
  // x^6/5040 < 2e-28.
  constexpr long double kSeriesLimit = 1.0e-4L;
  if (std::fabs(x) < kSeriesLimit) {
    const long double x2 = x * x;
    return 1.0L - x2 / 6.0L * (1.0L - x2 / 20.0L);
  }
  return std::sin(x) / x;
}

namespace {

/// Builds the 16-point rule on the unit interval and checks it.
GaussRule BuildGaussRule() {
  constexpr int n = kGaussPoints;
  const long double eps = std::numeric_limits<long double>::epsilon();
  GaussRule rule{};
  // P_n(x) and P_n'(x) from the recurrence
  // (k + 1) P_{k+1} = (2k + 1) x P_k - k P_{k-1} and
  // P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1).
  const auto legendre = [](long double x, long double* derivative) {
    long double p_prev = 1.0L, p = x;
    for (int k = 1; k < n; ++k) {
      const long double p_next = ((2 * k + 1) * x * p - k * p_prev) / (k + 1);
      p_prev = p;
      p = p_next;
    }
    *derivative = n * (x * p - p_prev) / (x * x - 1.0L);
    return p;
  };
  for (int i = 0; i < n / 2; ++i) {
    // i-th largest root of the Legendre polynomial P_n, started from the
    // Tricomi estimate and polished by Newton iteration.
    long double x = std::cos(kPi * (i + 0.75L) / (n + 0.5L));
    long double derivative = 0.0L;
    for (int iteration = 0; iteration < 100; ++iteration) {
      const long double step = legendre(x, &derivative) / derivative;
      x -= step;
      if (std::fabs(step) <= 2.0L * eps) break;
    }
    legendre(x, &derivative);  // derivative at the converged root
    // Weight on [-1, 1]: 2 / ((1 - x^2) P_n'(x)^2); half of it on [0, 1].
    const long double weight = 1.0L / ((1.0L - x * x) * derivative * derivative);
    const std::size_t low = static_cast<std::size_t>(i);
    const std::size_t high = static_cast<std::size_t>(n - 1 - i);
    rule.unit_node[low] = 0.5L * (1.0L - x);   // next to 0: from 1 - x directly
    rule.unit_node[high] = 0.5L * (1.0L + x);
    rule.unit_weight[low] = weight;
    rule.unit_weight[high] = weight;
  }

  // Self-check: the rule must reproduce the monomial moments 1/(k + 1) of the
  // unit interval for every degree it is exact for.  kRuleTolerance allows
  // for the rounding of the nodes (a node error of one epsilon changes the
  // moment of degree 31 by 32 epsilon of its value), of the 16 products and
  // of the powers.
  constexpr long double kRuleTolerance = 256.0L;  // in units of epsilon
  for (int k = 0; k <= 2 * n - 1; ++k) {
    long double moment = 0.0L;
    for (std::size_t i = 0; i < rule.unit_node.size(); ++i) {
      moment += rule.unit_weight[i] * std::pow(rule.unit_node[i], k);
    }
    const long double exact = 1.0L / (k + 1);
    if (!(std::fabs(moment - exact) <= kRuleTolerance * eps * exact)) {
      throw ReferenceError(ErrorKind::kInternalConsistency, "FixedGaussRule",
                           "moment of degree " + std::to_string(k) + " is " + Num(moment) +
                               ", expected " + Num(exact));
    }
  }
  return rule;
}

}  // namespace

const GaussRule& FixedGaussRule() {
  static const GaussRule rule = BuildGaussRule();
  return rule;
}

}  // namespace AMPS::MHD::Reference::Solar::detail
