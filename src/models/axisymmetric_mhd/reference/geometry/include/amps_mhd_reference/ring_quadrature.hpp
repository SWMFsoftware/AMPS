// amps_mhd_reference/ring_quadrature.hpp
//
// Extended-precision quadrature engine of the independent geometry oracle
// (proposal v3, Section 11 row "Ring geometry" and Appendix A2 item 1:
// "Verify centroids with independent quadrature").
//
// What is here
//   * GaussLegendreRule      n-point Gauss-Legendre nodes and weights, computed
//                            at run time in long double (no tabulated numbers).
//   * QuadratureControl      requested tolerances and work limits.
//   * QuadratureResult       value, error estimate, status of one integral.
//   * Integrate1D            adaptive integral of f(x) over [a, b].
// The ring-specific integrators (cell volume, faces, meridian section, edges)
// are in ring_integrals.hpp; the ring measures are in ring_measures.hpp.
//
// Method (one algorithm for every adaptive integral of this package)
//   The domain is mapped to the unit interval (1-D) or the unit square (2-D)
//   and cut into `initial_panels` equal panels per direction.  Every panel is
//   integrated with the n-point (tensor) Gauss-Legendre rule, n = `order`.
//   A panel is compared with the sum of the same rule on its 2 (1-D) or 4
//   (2-D) equal children; the children's sum is the value that is used.  The
//   panel with the largest error estimate is subdivided first (global
//   adaptivity) until the summed estimate plus a rounding allowance meets the
//   tolerance.  Nothing is wasted on a subdivision: the children's values
//   become the next level's "own rule".
//
// Reliability of the error estimate
//   The estimate of a panel is the sum of three independent indications
//   (details and the evidence for each in src/quadrature.cpp):
//     1. the difference d of the two subdivision levels, extrapolated as a
//        geometric sequence, 2 d / (1 - rho) with rho = d / d_parent <= 0.9;
//     2. twice the size of the two highest Legendre modes of the children's
//        node values (the larger of 1 and 2 is taken): a small d is trusted
//        only where the data resolve the integrand, because on unresolved
//        data the errors of the two levels can coincide;
//     3. the boundary-gap term: the integrand is also sampled AT the panel
//        ends (in 2-D on the panel edges) and compared with the panel's
//        interpolant, because a Gauss rule has no node within 0.9 % (n = 12)
//        of a panel end and a kink or jump there is invisible to the rule
//        and to both levels.
//   With all three, "actual error <= estimate" held in every one of 120000
//   random 1-D integrals of truncated powers (x - c)_+^p, p = 0..6, and in
//   the random compact-bump integrals of the unit tests; without 2 and 3 a
//   quarter of the same 1-D cases reported convergence with a wrong value.
//   It remains an estimate, not a proof: a feature that lies between ALL
//   sample points is not seen (sampling limit below).
//   Consequences worth knowing:
//     * A panel is accepted only when its integrand is resolved to the
//       tolerance by the interpolating polynomial of degree n-1, although
//       the rule is exact to degree 2n-1.  For smooth integrands the
//       reported error is therefore much larger than the actual error, and
//       low orders (n < 8) need very many panels at tight tolerances.
//     * Integrable endpoint singularities and poles require
//       QuadratureControl::sample_limits = false.
//
// Accuracy and the rounding allowance
//   All arithmetic is IEEE x87 extended precision (64-bit significand,
//   epsilon = 2^-63 ~ 1.08e-19) with compensated (Neumaier) summation.  The
//   rounding allowance is kQuadratureRoundoffFactor * epsilon * L1, where L1
//   is the integral of |f| times the measure.  It is added to every reported
//   error estimate, so an estimate is never reported as zero unless the
//   integrand is identically zero at every node.  A tolerance below that
//   allowance cannot be certified and is reported as kRoundoffLimited.
//
// Failure behaviour (no silent wrong numbers)
//   * Invalid arguments (non-finite limits, a > b, order or tolerance out of
//     range) throw ReferenceError(kInvalidInput).
//   * An integral that does not reach its tolerance does NOT throw: it
//     returns a QuadratureResult whose `status` names the reason and whose
//     `value` is a quiet NaN, so that any comparison against it fails.  The
//     best available number is kept in `estimate` with its `abs_error`.
//     ValueOrThrow() converts such a result into a ReferenceError.
//   * Sampling limit -- the one case in which a wrong number is returned
//     with status kConverged.  The widest gap between the sample points of a
//     direction is about 0.8 / (initial_panels * order) of the domain width
//     (0.065 for the defaults: the nodes are sparsest in the middle of a
//     panel).  A feature narrower than that can lie between ALL sample
//     points of the initial pass; the integrand then looks identically zero
//     (or smooth) and nothing triggers a refinement.  The typical result is
//     an exact 0.  In a sweep of 600 random bumps of radius 0.01..0.15 in a
//     unit cell with initial_panels = 1..8, 56 were missed in this way.
//     Choose `initial_panels` so that the gap is well below the size of the
//     smallest feature of the integrand; the caller has to know that size.
//
// Independence: no header or source of the solver under test is used.

#ifndef AMPS_MHD_REFERENCE_RING_QUADRATURE_HPP
#define AMPS_MHD_REFERENCE_RING_QUADRATURE_HPP

#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference {

// The oracle's accuracy claim (1e-15 or better, so that a 1e-12 gate on a
// binary64 library is meaningful) rests on the x87 extended format, and the
// two-word representation of pi in ring_measures.hpp is specific to it.  On
// a platform whose long double is binary64 or binary128 the package refuses
// to compile rather than silently changing its accuracy.
static_assert(std::numeric_limits<long double>::digits == 64,
              "amhd_reference_geometry requires x87 extended long double "
              "(64-bit significand)");

/// A number with an absolute error estimate (same unit as the value).
struct Estimate {
  long double value = 0.0L;      ///< the result
  long double abs_error = 0.0L;  ///< estimated |result - exact| (truncation + rounding)
};

/// Largest order of a GaussLegendreRule: keeps the Newton iteration for the
/// nodes well conditioned in long double (verified up to 64 points in the
/// unit tests).
constexpr int kMaxQuadratureOrder = 64;
/// Admissible orders of an adaptive integral.  Below 4 points the node-free
/// gap at a panel end exceeds 20 % of the panel and the error estimate (see
/// "Reliability" above) converges too slowly to be of use; the estimate was
/// checked against truncated powers for orders up to 40.
constexpr int kMinQuadratureOrder = 4;
constexpr int kMaxAdaptiveOrder = 32;

/// Largest admissible number of initial panels per direction.
constexpr int kMaxInitialPanels = 1024;

/// Number of successive halvings allowed below an initial panel.  At depth
/// 40 a panel is 2^-40 ~ 9e-13 of the initial one and the node offsets
/// inside it still carry more than 20 significant bits.  A panel that would
/// have to be cut further (jump discontinuity, non-integrable singularity)
/// ends the calculation with kMaxDepth unless the tolerance is already met.
constexpr int kMaxSubdivisionDepth = 40;

/// Rounding allowance in units of epsilon * (integral of |f| d(measure)).
/// One term of a sum is weight * node Jacobian * measure factor * f, about
/// six rounded operations on top of the rounding of the node position, the
/// Gauss weight (a few ulp) and the user function itself; the compensated
/// sums add about one more.  Sixteen half-to-one ulp steps bound this with
/// margin: the allowance is 16 * 1.08e-19 = 1.7e-18 relative to L1.
constexpr long double kQuadratureRoundoffFactor = 16.0L;

/// Why an adaptive integral stopped.
enum class QuadratureStatus {
  kConverged,           ///< error estimate <= requested tolerance
  kMaxEvaluations,      ///< evaluation budget exhausted first
  kMaxDepth,            ///< a panel reached kMaxSubdivisionDepth (singular or discontinuous integrand)
  kRoundoffLimited,     ///< requested tolerance is below the rounding allowance
  kNonFiniteIntegrand   ///< the integrand returned NaN or infinity at a node
};

/// Stable text name of a status (for logs).
const char* ToString(QuadratureStatus status) noexcept;

/// Requested accuracy and work limits of one adaptive integral.  The
/// integral is accepted when
///     abs_error <= max(abs_tol, rel_tol * |integral|, rel_tol_l1 * L1),
/// L1 = integral of |f| d(measure).  Use rel_tol_l1 (or abs_tol) when the
/// integral may vanish by cancellation, e.g. a signed flux through a face.
struct QuadratureControl {
  long double rel_tol = 1.0e-15L;   ///< relative to |integral|; >= 0
  long double rel_tol_l1 = 0.0L;    ///< relative to the integral of |f|; >= 0
  long double abs_tol = 0.0L;       ///< absolute, in the unit of the integral; >= 0
  int order = 12;                   ///< Gauss-Legendre points per direction and panel
  int initial_panels = 1;           ///< equal panels per direction before adaptivity
  std::int64_t max_evaluations = 2000000;  ///< cap on integrand evaluations
  /// Whether the integrand may be evaluated AT the limits of the integration
  /// domain (the end points of an interval, the four sides of a cell or
  /// section).  true (default): the limits are sampled by the boundary-gap
  /// check, so that a kink or jump hidden next to a limit is detected; an
  /// integrand that is not finite there ends in kNonFiniteIntegrand.  false:
  /// the integrand is evaluated strictly inside the domain only, which
  /// allows integrable singularities at the limits (x^-1/2, cot(theta)/r on
  /// the axis); a kink or jump closer to a limit than the first node of the
  /// smallest panel there then goes undetected.
  bool sample_limits = true;
};

/// Outcome of one adaptive integral.
struct QuadratureResult {
  /// The integral if status == kConverged; quiet NaN otherwise.
  long double value = std::numeric_limits<long double>::quiet_NaN();
  /// Best available number whatever the status (NaN only for kNonFiniteIntegrand).
  long double estimate = std::numeric_limits<long double>::quiet_NaN();
  /// Error estimate of `estimate`: summed panel estimates + rounding allowance.
  long double abs_error = std::numeric_limits<long double>::infinity();
  /// Integral of |f| d(measure) on the final panels: the natural scale of the integral.
  long double l1 = 0.0L;
  /// Number of integrand evaluations used (rule nodes and boundary samples).
  std::int64_t evaluations = 0;
  /// Number of panels in the final subdivision.
  std::int64_t panels = 0;
  QuadratureStatus status = QuadratureStatus::kNonFiniteIntegrand;

  bool converged() const noexcept { return status == QuadratureStatus::kConverged; }
};

/// Returns result.value if converged; otherwise throws
/// ReferenceError(kConvergenceFailure) naming `where`, the status, the best
/// estimate and its error estimate.
long double ValueOrThrow(const QuadratureResult& result, const char* where);

/// n-point Gauss-Legendre rule on [-1, 1]: sum_i w_i f(x_i) integrates every
/// polynomial of degree <= 2n-1 exactly.
///
/// The nodes are the roots of the Legendre polynomial P_n, found by Newton
/// iteration on the three-term recurrence from the Tricomi starting values
/// cos(pi (i + 3/4)/(n + 1/2)); the weights are 2 / ((1 - x^2) P_n'(x)^2).
/// Only the positive half is computed and mirrored, so the rule is exactly
/// symmetric.  Throws kInvalidInput unless 1 <= n <= kMaxQuadratureOrder.
class GaussLegendreRule {
 public:
  explicit GaussLegendreRule(int n);

  int size() const noexcept { return static_cast<int>(nodes_.size()); }
  /// Nodes x_i in (-1, 1), ascending.
  const std::vector<long double>& nodes() const noexcept { return nodes_; }
  /// Weights w_i > 0 (sum = 2).
  const std::vector<long double>& weights() const noexcept { return weights_; }
  /// Nodes mapped to the unit interval: tau_i = (1 + x_i)/2.
  const std::vector<long double>& unit_nodes() const noexcept { return unit_nodes_; }
  /// 1 - tau_i = (1 - x_i)/2, formed directly from x_i so that nodes next to
  /// the upper end keep their relative accuracy.
  const std::vector<long double>& unit_complements() const noexcept { return unit_complements_; }
  /// Weights for the unit interval: w_i/2 (sum = 1).
  const std::vector<long double>& unit_weights() const noexcept { return unit_weights_; }

 private:
  std::vector<long double> nodes_, weights_, unit_nodes_, unit_complements_, unit_weights_;
};

/// A real function of one real variable.
using Function1D = std::function<long double(long double x)>;

/// Adaptive integral of f over [a, b] (plain measure dx; the unit of the
/// result is the unit of f times the unit of x).  Requires finite a <= b;
/// a == b returns exactly 0 without evaluating f.  See the file header for
/// the method, accuracy and failure behaviour.
QuadratureResult Integrate1D(const Function1D& f, long double a, long double b,
                             const QuadratureControl& control = QuadratureControl());

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_RING_QUADRATURE_HPP
