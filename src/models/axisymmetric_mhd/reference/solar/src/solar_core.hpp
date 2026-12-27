// solar_core.hpp -- private helpers of the solar reference package:
// argument checks, cancellation-free elementary forms and the fixed
// Gauss-Legendre rule used where a closed form cancels.

#ifndef AMPS_MHD_REFERENCE_SOLAR_CORE_HPP
#define AMPS_MHD_REFERENCE_SOLAR_CORE_HPP

#include <array>
#include <cstddef>
#include <string>

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"

namespace AMPS::MHD::Reference::Solar::detail {

/// Full-precision text of a number for error messages.
std::string Num(long double v);

/// Throws ReferenceError(kInvalidInput).
[[noreturn]] void Invalid(const char* where, const std::string& message);

/// Throws kInvalidInput unless v is finite.
void RequireFinite(const char* where, const char* name, long double v);

/// Throws kInvalidInput unless v is finite and > 0.
void RequirePositive(const char* where, const char* name, long double v);

/// Throws kInvalidInput unless 0 <= t1 <= t2 <= pi (kPi accepted).
void RequireBand(const char* where, long double t1, long double t2);

/// Throws kInvalidInput unless 0 < a <= b, both finite.
void RequireRadialInterval(const char* where, long double a, long double b);

/// Throws kInvalidInput unless t_a <= t_b, both finite.
void RequireTimeInterval(const char* where, long double t_a, long double t_b);

/// Throws kInvalidInput unless refinement >= 1.
void RequireRefinement(const char* where, int refinement);

/// cos(t1) - cos(t2) = 2 sin((t1 + t2)/2) sin((t2 - t1)/2): the two factors
/// are each accurate to rounding, so a thin band and a band next to a pole
/// keep their relative accuracy.  [-]
long double CosDifference(long double t1, long double t2);

/// sin(x)/x with the series 1 - x^2/6 + x^4/120 below |x| = 1e-4 (remainder
/// below 2e-28).  [-]
long double Sinc(long double x);

/// Number of points of the fixed Gauss-Legendre rule.  With 16 points the
/// rule integrates polynomials of degree 31 exactly; on the panels used in
/// this package the truncation error is below 1e-25 of the integral (the
/// tests measure it by refining the panels).
constexpr int kGaussPoints = 16;

/// The rule mapped to the unit interval: integral of f over [0, 1] ~
/// sum_i unit_weight[i] f(unit_node[i]).  Nodes ascending in (0, 1).
struct GaussRule {
  std::array<long double, kGaussPoints> unit_node;
  std::array<long double, kGaussPoints> unit_weight;
};

/// The rule, computed once at first use (Newton iteration on the Legendre
/// recurrence, no tabulated numbers) and checked: weights sum to 1 and the
/// monomials u^k, k = 1..31, are integrated to rounding; a failed check
/// throws ReferenceError(kInternalConsistency).
const GaussRule& FixedGaussRule();

/// Integral of f over [lo, hi] with one panel of the fixed rule.  The nodes
/// are lo + (hi - lo) u_i: with lo == 0 they carry full relative accuracy,
/// which is what the integrals from an edge rely on.
template <class F>
long double GaussPanel(const F& f, long double lo, long double hi) {
  const GaussRule& rule = FixedGaussRule();
  const long double width = hi - lo;
  long double sum = 0.0L;
  for (std::size_t i = 0; i < rule.unit_node.size(); ++i) {
    sum += rule.unit_weight[i] * f(lo + width * rule.unit_node[i]);
  }
  return width * sum;
}

/// Integral of f over [lo, hi] with `panels` equal panels of the fixed rule.
/// The panel ends are lo + (hi - lo) j / panels, so the first one is exactly
/// lo and the last one exactly hi.
template <class F>
long double GaussEqualPanels(const F& f, long double lo, long double hi, int panels) {
  const long double width = hi - lo;
  long double total = 0.0L;
  long double left = lo;
  for (int j = 1; j <= panels; ++j) {
    const long double right = j == panels ? hi : lo + width * j / panels;
    total += GaussPanel(f, left, right);
    left = right;
  }
  return total;
}

}  // namespace AMPS::MHD::Reference::Solar::detail

#endif  // AMPS_MHD_REFERENCE_SOLAR_CORE_HPP
