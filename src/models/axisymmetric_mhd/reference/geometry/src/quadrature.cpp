// quadrature.cpp -- Gauss-Legendre rules and the adaptive two-level engine of
// the geometry oracle (see ring_quadrature.hpp for the method and policy).

#include "amps_mhd_reference/ring_quadrature.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <queue>
#include <string>
#include <utility>

#include "ring_core.hpp"

namespace AMPS::MHD::Reference {

namespace {

constexpr long double kEpsilon = std::numeric_limits<long double>::epsilon();

/// Newton iteration for a Legendre root: the step is repeated until it is
/// below kNewtonStepTolerance.  Newton converges quadratically, so the error
/// after that step is ~ (1e-12)^2, far below epsilon; kNewtonPolishSteps
/// further steps then only settle the last bits.  The Tricomi start is within
/// ~1/n^2 of the root, so a few iterations suffice; kNewtonMaxIterations is a
/// safeguard whose exhaustion throws.
constexpr long double kNewtonStepTolerance = 1.0e-12L;
constexpr int kNewtonPolishSteps = 2;
constexpr int kNewtonMaxIterations = 100;

std::string Fmt(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.21Lg", v);
  return buf;
}

/// P_n(x) and P_n'(x) from the three-term recurrence
///     (k+1) P_{k+1} = (2k+1) x P_k - k P_{k-1},   P_0 = 1, P_1 = x,
/// and P_n' = n (P_{n-1} - x P_n) / ((1-x)(1+x)), valid for |x| < 1.
void LegendreValueAndDerivative(int n, long double x, long double* value, long double* derivative) {
  long double p_prev = 1.0L;  // P_0
  long double p = x;          // P_1
  for (int k = 1; k < n; ++k) {
    const long double p_next =
        ((2 * k + 1) * x * p - k * p_prev) / static_cast<long double>(k + 1);
    p_prev = p;
    p = p_next;
  }
  *value = p;
  *derivative = n * (p_prev - x * p) / ((1.0L - x) * (1.0L + x));
}

void ValidateControl(const QuadratureControl& c, const char* where) {
  const auto bad_tol = [](long double t) { return !(t >= 0.0L) || !std::isfinite(t); };
  if (bad_tol(c.rel_tol) || bad_tol(c.rel_tol_l1) || bad_tol(c.abs_tol)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "tolerances must be finite and >= 0: rel_tol=" + Fmt(c.rel_tol) +
                             " rel_tol_l1=" + Fmt(c.rel_tol_l1) + " abs_tol=" + Fmt(c.abs_tol));
  }
  if (c.order < kMinQuadratureOrder || c.order > kMaxAdaptiveOrder) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "order=" + std::to_string(c.order) + " outside [" +
                             std::to_string(kMinQuadratureOrder) + ", " +
                             std::to_string(kMaxAdaptiveOrder) + "]");
  }
  if (c.initial_panels < 1 || c.initial_panels > kMaxInitialPanels) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "initial_panels=" + std::to_string(c.initial_panels) + " outside [1, " +
                             std::to_string(kMaxInitialPanels) + "]");
  }
  if (c.max_evaluations < 1) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "max_evaluations=" + std::to_string(c.max_evaluations) + " < 1");
  }
}

/// Rule value and L1 norm of one panel.
struct PanelSum {
  long double q = 0.0L;   ///< sum of weight * g
  long double l1 = 0.0L;  ///< sum of weight * |g|
  long double eta = 0.0L; ///< resolution indicator of the panel data (see SpectralProbe)
  long double trace = 0.0L;  ///< boundary-gap uncertainty of the panel (see BoundaryTrace)
  std::int64_t evaluations = 0;  ///< integrand evaluations spent on the panel
  bool finite = true;     ///< false if g returned NaN or infinity at a node
};

/// Resolution indicator of the node values of one panel.
///
/// The n values of g at the Gauss-Legendre nodes of a panel define its
/// interpolating polynomial of degree n-1, sum_k c_k P_k(x) on x in [-1, 1],
/// with the discrete Legendre coefficients
///     c_k = (2k+1) sum_i omega_i P_k(x_i) g_i        (omega_i: unit weights),
/// exact for k <= n-1 by the degree 2n-1 of the rule.  The probe returns
/// |c_(n-1)| + |c_(n-2)|, the size of the two highest modes that the panel
/// can represent (only |c_1| for n = 2: c_0 is the mean, not a mode).  Two
/// consecutive degrees are used because a single coefficient vanishes by
/// parity or by the phase of a feature relative to the nodes; their sum of
/// magnitudes does not.  Where these modes are not small the data do not
/// resolve the integrand and the agreement of two quadrature levels can be
/// accidental; MakeErrorEstimate uses the indicator for exactly that case.
/// A coefficient at the rounding level of its own sum,
/// kQuadratureRoundoffFactor * epsilon * sum_i |nu_i g_i|, counts as zero:
/// the node values themselves carry a relative rounding error of several
/// epsilon (more for an ill-conditioned integrand such as the far tail of a
/// Gaussian, where the surviving noise is harmless because the values are
/// small), and that noise is not truncation error.

class SpectralProbe {
 public:
  explicit SpectralProbe(const GaussLegendreRule& rule) {
    const std::size_t n = rule.nodes().size();
    const std::size_t first = n >= 3 ? n - 2 : n - 1;  // lowest probed degree
    for (std::size_t degree = first; degree + 1 <= n && degree >= 1; ++degree) {
      std::vector<long double> nu(n);
      for (std::size_t i = 0; i < n; ++i) {
        // Legendre three-term recurrence (j+1) P_(j+1) = (2j+1) x P_j - j P_(j-1).
        const long double x = rule.nodes()[i];
        long double p_prev = 1.0L, p = x;
        for (std::size_t j = 1; j < degree; ++j) {
          const long double p_next = ((2.0L * j + 1.0L) * x * p - j * p_prev) / (j + 1.0L);
          p_prev = p;
          p = p_next;
        }
        nu[i] = (2.0L * degree + 1.0L) * rule.unit_weights()[i] * p;
      }
      nu_.push_back(nu);
    }
  }

  /// |c_(n-1)| + |c_(n-2)| of the n values v[0], v[stride], v[2 stride], ...
  long double Magnitude(const long double* v, std::size_t stride) const {
    long double total = 0.0L;
    for (const std::vector<long double>& nu : nu_) {
      long double c = 0.0L, scale = 0.0L;
      for (std::size_t i = 0; i < nu.size(); ++i) {
        const long double term = nu[i] * v[i * stride];
        c += term;
        scale += std::fabs(term);
      }
      if (std::fabs(c) > kQuadratureRoundoffFactor * kEpsilon * scale) total += std::fabs(c);
    }
    return total;
  }

 private:
  std::vector<std::vector<long double>> nu_;
};

/// Boundary-gap check of a panel.
///
/// A Gauss-Legendre rule has no node within tau_1 * (panel width) of either
/// end of a panel (tau_1 = smallest unit node, 0.0092 for n = 12).  A kink or
/// jump located in that gap is invisible to the rule AND to both subdivision
/// levels: every node of the panel lies on one side of it, the data are those
/// of a smooth function, and the two levels agree while the sliver between
/// the panel end and the kink is integrated with the wrong continuation.
/// (Observed before this check existed: the indicator function of [x0, 1]
/// with x0 just right of a panel midpoint was reported as converged at
/// 4.6e-19 with an error of 5.6e-5.)
///
/// The check therefore samples the integrand AT the panel ends (1-D: the two
/// end points; 2-D: at the tangential nodes on each of the four edges) and
/// compares with the panel's own interpolating polynomial extrapolated to
/// the end.  With mu the mismatch, any function consistent with all samples
/// can hide at most about mu * (gap width) there, and that amount is added
/// to the panel's error estimate.  For data that resolve the integrand mu is
/// at the rounding level and the term vanishes; for a hidden kink it stays
/// until refinement has brought nodes to both sides of the kink.
///
/// The ends of the integration domain itself are sampled only if
/// QuadratureControl::sample_limits is set (the default); see there.
class BoundaryTrace {
 public:
  explicit BoundaryTrace(const GaussLegendreRule& rule) {
    const std::vector<long double>& tau = rule.unit_nodes();
    const std::size_t n = tau.size();
    lower_.assign(n, 1.0L);
    // Lagrange basis polynomials of the unit nodes evaluated at 0:
    // l_i(0) = prod_{j != i} (0 - tau_j) / (tau_i - tau_j).
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        if (j != i) lower_[i] *= -tau[j] / (tau[i] - tau[j]);
      }
    }
    // Distance from a panel end to the nearest node, in panel widths, with
    // the margin kGapSafety: for a jump at the inner edge of the gap the
    // hidden amount is exactly mismatch * distance.
    gap_ = kGapSafety * tau.front();
  }

  /// |extrapolated - sampled| at the lower (upper = false) or upper end of
  /// the n values v[0], v[stride], ...; 0 if at the rounding level.  By the
  /// symmetry of the nodes the weights for the upper end are the mirrored
  /// weights for the lower end.
  long double Mismatch(const long double* v, std::size_t stride, bool upper,
                       long double sampled) const {
    const std::size_t n = lower_.size();
    long double extrapolated = 0.0L, scale = std::fabs(sampled);
    for (std::size_t i = 0; i < n; ++i) {
      const long double term = lower_[upper ? n - 1 - i : i] * v[i * stride];
      extrapolated += term;
      scale += std::fabs(term);
    }
    const long double mismatch = std::fabs(extrapolated - sampled);
    return mismatch > kQuadratureRoundoffFactor * kEpsilon * scale ? mismatch : 0.0L;
  }

  /// Width (with margin) of the node-free gap at a panel end, in panel widths.
  long double gap() const { return gap_; }

  static constexpr long double kGapSafety = 2.0L;

 private:
  std::vector<long double> lower_;
  long double gap_ = 0.0L;
};

/// One panel of the current subdivision.  A panel at depth d covers, in each
/// direction, the interval [k/n, (k+1)/n] of the unit interval with
/// n = initial_panels * 2^d.  Its value `q` is the sum of the rule on its
/// children; `child_q` keeps the children's values, which become their "own
/// rule" values when the panel is subdivided.
struct Region {
  std::array<std::int64_t, 2> k{{0, 0}};
  std::int64_t n = 1;
  int depth = 0;
  std::array<long double, 4> child_q{{0.0L, 0.0L, 0.0L, 0.0L}};
  long double q = 0.0L;    ///< sum of the children's rule values (the value used)
  long double l1 = 0.0L;   ///< sum of the children's L1 norms
  long double difference = 0.0L;  ///< |own rule - q|, the two-level difference (0 at rounding level)
  long double err = 0.0L;  ///< error estimate of q (see MakeErrorEstimate)
};

/// Error estimate of a panel value (the sum over its children).
///
/// Inputs: d, the difference between the panel's own rule and the sum over
/// its children (already set to 0 if at the rounding level); eta and trace,
/// the summed resolution indicators (SpectralProbe) and boundary-gap terms
/// (BoundaryTrace) of the children's data; and the two-level difference of
/// the panel it was cut from.  The estimate is
///
///     max( kDifferenceSafety * d / (1 - rho) ,  kModeSafety * eta )  +  trace.
///
/// The three terms guard against different things, and each was added
/// because the others demonstrably fail without it:
///
/// d / (1 - rho): the two-level difference.  For a smooth integrand the
/// error of the children's sum is smaller than d by the factor 2^(2n), so d
/// is a (very) safe bound.  Where the panel error decays slowly under
/// halving (kink, jump, endpoint singularity w^alpha) successive differences
/// form a geometric sequence with ratio rho = d / d_parent, and what remains
/// after the current level is d (1 + rho + rho^2 + ...) = d / (1 - rho):
///   * rho = d / d_parent, limited to kMaxConvergenceRatio = 0.9 (a tenfold
///     penalty for a panel that is not visibly converging; it is refined
///     first and the penalty disappears as soon as its children converge);
///   * a panel of the initial subdivision has no history; it is given
///     kInitialConvergenceRatio = 0.5, the ratio of a bounded jump, i.e. the
///     slowest decay a bounded piecewise-smooth integrand can show.
/// d is the difference of two errors, each erratic in the position of a
/// kink relative to the nodes; kDifferenceSafety = 2 is the margin for that.
/// This term is the only one that sees an oscillation which aliases to low
/// modes on one level (the nodes of the other level do not alias with it).
///
/// kModeSafety * eta: the highest Legendre modes of the children's data.
/// d is ONE number: where the data do not resolve the integrand the errors
/// of the two levels can coincide, so that d is accidentally tiny while both
/// levels are wrong by the same amount (observed with d alone: a 12-point
/// rule on a panel clipping the edge of a narrow bump, d 2700 times below
/// the true error).  eta does not depend on such a coincidence.  For the
/// truncated powers (x - c)_+^p, p = 0..6, the error of the n-point rule on
/// a panel was scanned over the position c in steps of 5e-5 of the panel:
/// it stays below 2 eta + mismatch * (distance to the first node) for every
/// n <= 40, with the worst ratio 1.0 for p = 0 (a jump at the inner edge of
/// the gap; hence the extra margin kGapSafety in BoundaryTrace) and 0.9 for
/// p >= 1; with eta alone weighted 1 the ratio reaches 1.4 at n = 32, and
/// for n = 48 and 64 it exceeds 1 even with the weight 2.  That is why
/// kModeSafety = 2 and why adaptive orders are limited to
/// kMaxAdaptiveOrder = 32.  For an integrand that is resolved (the normal
/// case on a mesh cell) eta is at the rounding level and the term vanishes.
/// The price: a panel is accepted only when the integrand is resolved to the
/// tolerance by its degree n-1 interpolant, although the rule itself is
/// exact to degree 2n-1; low orders therefore converge slowly here.
///
/// trace: what a kink or jump hidden in the node-free gaps at the panel
/// ends could contribute (BoundaryTrace); added, because it is independent
/// of the error of the rule on the sampled part.
constexpr long double kMaxConvergenceRatio = 0.9L;
constexpr long double kInitialConvergenceRatio = 0.5L;
constexpr long double kDifferenceSafety = 2.0L;
constexpr long double kModeSafety = 2.0L;

long double MakeErrorEstimate(long double difference, long double eta, long double trace,
                              bool has_parent, long double parent_difference) {
  long double base = 0.0L;
  if (difference > 0.0L) {
    const long double rho = has_parent && parent_difference > 0.0L
                                ? std::fmin(difference / parent_difference, kMaxConvergenceRatio)
                                : kInitialConvergenceRatio;
    base = kDifferenceSafety * difference / (1.0L - rho);
  }
  return std::fmax(base, kModeSafety * eta) + trace;
}

/// Evaluates the rule on panel (k, n); dimension-specific.
using PanelEvaluator =
    std::function<PanelSum(const std::array<std::int64_t, 2>& k, std::int64_t n)>;

struct Totals {
  long double integral = 0.0L;
  long double error = 0.0L;
  long double l1 = 0.0L;
};

Totals PreciseTotals(const std::vector<Region>& regions) {
  detail::CompensatedSum integral, error, l1;
  for (const Region& r : regions) {
    integral.Add(r.q);
    error.Add(r.err);
    l1.Add(r.l1);
  }
  return Totals{integral.Value(), error.Value(), l1.Value()};
}

/// Global adaptive integration over the unit interval (dim = 1) or the unit
/// square (dim = 2).  See ring_quadrature.hpp for the algorithm.
QuadratureResult RunAdaptive(const int dim, const PanelEvaluator& eval_panel,
                             const QuadratureControl& control, const char* where) {
  ValidateControl(control, where);
  const int n_children = 1 << dim;
  // Largest cost of one panel: the rule plus the boundary-trace samples
  // (2 end points in 1-D, order points on each of 4 edges in 2-D).  Used for
  // the work limits; the evaluations actually made are counted exactly.
  const std::int64_t evals_per_panel =
      dim == 2 ? static_cast<std::int64_t>(control.order) * (control.order + 4) : control.order + 2;
  const std::int64_t p0 = control.initial_panels;
  const std::int64_t n_initial = dim == 2 ? p0 * p0 : p0;

  // The initial pass (every initial panel and its children) is always done
  // in full; a budget too small for it is a contradiction in the request.
  const std::int64_t initial_cost = n_initial * (1 + n_children) * evals_per_panel;
  if (initial_cost > control.max_evaluations) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "max_evaluations=" + std::to_string(control.max_evaluations) +
                             " is below the cost of the initial pass (" +
                             std::to_string(initial_cost) + " evaluations)");
  }
  // Cost of subdividing one panel: each child needs the rule on its own children.
  const std::int64_t split_cost = static_cast<std::int64_t>(n_children) * n_children * evals_per_panel;

  QuadratureResult result;
  std::vector<Region> regions;
  regions.reserve(static_cast<std::size_t>(n_initial) + 64);
  // Largest error estimate first; each panel is in the heap at most once.
  std::priority_queue<std::pair<long double, std::size_t>> heap;
  bool non_finite = false;

  // Builds the panel (k, n) whose own-rule value is already known;
  // parent_difference is the two-level difference of the panel it was cut
  // from (0 for a panel of the initial subdivision).
  const auto build = [&](const std::array<std::int64_t, 2>& k, std::int64_t n, int depth,
                         long double own_q, long double parent_difference) {
    Region region;
    region.k = k;
    region.n = n;
    region.depth = depth;
    detail::CompensatedSum q, l1;
    long double eta = 0.0L, trace = 0.0L;
    for (int c = 0; c < n_children; ++c) {
      std::array<std::int64_t, 2> kc{{2 * k[0] + (c & 1), dim == 2 ? 2 * k[1] + ((c >> 1) & 1) : 0}};
      const PanelSum s = eval_panel(kc, 2 * n);
      result.evaluations += s.evaluations;
      if (!s.finite) non_finite = true;
      region.child_q[static_cast<std::size_t>(c)] = s.q;
      q.Add(s.q);
      l1.Add(s.l1);
      eta += s.eta;
      trace += s.trace;
    }
    region.q = q.Value();
    region.l1 = l1.Value();
    // A difference at the rounding level carries no information about
    // truncation and is covered by the global rounding allowance.
    region.difference = std::fabs(own_q - region.q);
    if (region.difference <= kQuadratureRoundoffFactor * kEpsilon * region.l1) region.difference = 0.0L;
    region.err = MakeErrorEstimate(region.difference, eta, trace, depth > 0, parent_difference);
    return region;
  };

  for (std::int64_t i = 0; i < p0 && !non_finite; ++i) {
    for (std::int64_t j = 0; j < (dim == 2 ? p0 : 1) && !non_finite; ++j) {
      const std::array<std::int64_t, 2> k{{i, j}};
      const PanelSum own = eval_panel(k, p0);
      result.evaluations += own.evaluations;
      if (!own.finite) non_finite = true;
      regions.push_back(build(k, p0, 0, own.q, 0.0L));
      if (regions.back().err > 0.0L) heap.emplace(regions.back().err, regions.size() - 1);
    }
  }

  Totals totals = PreciseTotals(regions);
  std::size_t next_precise = 2 * regions.size();
  bool budget_exhausted = false;

  const auto target_of = [&control](const Totals& t) {
    return std::fmax(control.abs_tol,
                     std::fmax(control.rel_tol * std::fabs(t.integral), control.rel_tol_l1 * t.l1));
  };
  // Truncation budget: what is left of the target after the rounding
  // allowance.  If nothing is left, the adaptivity still runs until every
  // panel is at the rounding level, to deliver the best estimate.
  const auto truncation_goal = [&target_of](const Totals& t) {
    return std::fmax(target_of(t) - kQuadratureRoundoffFactor * kEpsilon * t.l1, 0.0L);
  };

  while (!non_finite) {
    if (totals.error <= truncation_goal(totals)) {
      // The running sums carry the rounding of many updates: confirm with
      // freshly compensated sums before accepting.
      totals = PreciseTotals(regions);
      if (totals.error <= truncation_goal(totals)) break;
    }
    if (heap.empty()) break;  // only depth-limited panels carry error
    const std::size_t index = heap.top().second;
    if (regions[index].depth >= kMaxSubdivisionDepth) {
      heap.pop();  // cannot be refined; its error stays in the total
      continue;
    }
    if (result.evaluations + split_cost > control.max_evaluations) {
      budget_exhausted = true;
      break;
    }
    heap.pop();
    const Region parent = regions[index];
    totals.integral -= parent.q;
    totals.error -= parent.err;
    totals.l1 -= parent.l1;
    for (int c = 0; c < n_children; ++c) {
      const std::array<std::int64_t, 2> kc{
          {2 * parent.k[0] + (c & 1), dim == 2 ? 2 * parent.k[1] + ((c >> 1) & 1) : 0}};
      const Region child = build(kc, 2 * parent.n, parent.depth + 1,
                                 parent.child_q[static_cast<std::size_t>(c)], parent.difference);
      std::size_t slot = index;
      if (c == 0) {
        regions[index] = child;
      } else {
        regions.push_back(child);
        slot = regions.size() - 1;
      }
      totals.integral += child.q;
      totals.error += child.err;
      totals.l1 += child.l1;
      if (child.err > 0.0L) heap.emplace(child.err, slot);
    }
    if (regions.size() >= next_precise) {
      totals = PreciseTotals(regions);
      next_precise = 2 * regions.size();
    }
  }

  result.panels = static_cast<std::int64_t>(regions.size());
  if (non_finite) {
    result.status = QuadratureStatus::kNonFiniteIntegrand;
    return result;  // value and estimate stay NaN, abs_error stays infinite
  }

  totals = PreciseTotals(regions);
  const long double roundoff = kQuadratureRoundoffFactor * kEpsilon * totals.l1;
  result.estimate = totals.integral;
  result.abs_error = totals.error + roundoff;
  result.l1 = totals.l1;
  if (result.abs_error <= target_of(totals)) {
    result.status = QuadratureStatus::kConverged;
    result.value = result.estimate;
  } else if (budget_exhausted) {
    result.status = QuadratureStatus::kMaxEvaluations;
  } else if (totals.error > 0.0L) {
    result.status = QuadratureStatus::kMaxDepth;
  } else {
    result.status = QuadratureStatus::kRoundoffLimited;
  }
  return result;
}

}  // namespace

const char* ToString(QuadratureStatus status) noexcept {
  switch (status) {
    case QuadratureStatus::kConverged: return "CONVERGED";
    case QuadratureStatus::kMaxEvaluations: return "MAX_EVALUATIONS";
    case QuadratureStatus::kMaxDepth: return "MAX_DEPTH";
    case QuadratureStatus::kRoundoffLimited: return "ROUNDOFF_LIMITED";
    case QuadratureStatus::kNonFiniteIntegrand: return "NON_FINITE_INTEGRAND";
  }
  return "UNKNOWN";
}

long double ValueOrThrow(const QuadratureResult& result, const char* where) {
  if (result.converged()) return result.value;
  throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                       std::string("quadrature status ") + ToString(result.status) +
                           ": best estimate " + Fmt(result.estimate) + " +/- " +
                           Fmt(result.abs_error) + " (L1 " + Fmt(result.l1) + ", " +
                           std::to_string(result.evaluations) + " evaluations, " +
                           std::to_string(result.panels) + " panels)");
}

GaussLegendreRule::GaussLegendreRule(int n) {
  if (n < 1 || n > kMaxQuadratureOrder) {
    throw ReferenceError(ErrorKind::kInvalidInput, "GaussLegendreRule",
                         "order " + std::to_string(n) + " outside [1, " +
                             std::to_string(kMaxQuadratureOrder) + "]");
  }
  const std::size_t size = static_cast<std::size_t>(n);
  nodes_.assign(size, 0.0L);
  weights_.assign(size, 0.0L);
  const int positive = n / 2;  // number of strictly positive roots
  for (int i = 0; i < positive; ++i) {
    // i-th largest root; Tricomi's starting value.
    long double x = std::cos(kPi * (i + 0.75L) / (n + 0.5L));
    long double value = 0.0L, derivative = 0.0L;
    int polish = -1;  // < 0 until the step tolerance has been met
    for (int it = 0; it < kNewtonMaxIterations; ++it) {
      LegendreValueAndDerivative(n, x, &value, &derivative);
      const long double step = value / derivative;
      x -= step;
      if (polish < 0 && std::fabs(step) <= kNewtonStepTolerance) polish = 0;
      else if (polish >= 0) ++polish;
      if (polish >= kNewtonPolishSteps) break;
    }
    if (polish < kNewtonPolishSteps || !(x > 0.0L && x < 1.0L)) {
      throw ReferenceError(ErrorKind::kConvergenceFailure, "GaussLegendreRule",
                           "Newton iteration for root " + std::to_string(i) + " of P_" +
                               std::to_string(n) + " did not converge (x=" + Fmt(x) + ")");
    }
    LegendreValueAndDerivative(n, x, &value, &derivative);
    const long double w = 2.0L / ((1.0L - x) * (1.0L + x) * derivative * derivative);
    const std::size_t hi = size - 1 - static_cast<std::size_t>(i);
    const std::size_t lo = static_cast<std::size_t>(i);
    nodes_[hi] = x;
    nodes_[lo] = -x;
    weights_[hi] = w;
    weights_[lo] = w;
  }
  if (n % 2 == 1) {
    // The middle root of an odd rule is exactly 0.
    long double value = 0.0L, derivative = 0.0L;
    LegendreValueAndDerivative(n, 0.0L, &value, &derivative);
    nodes_[size / 2] = 0.0L;
    weights_[size / 2] = 2.0L / (derivative * derivative);
  }
  unit_nodes_.resize(size);
  unit_complements_.resize(size);
  unit_weights_.resize(size);
  for (std::size_t i = 0; i < size; ++i) {
    unit_nodes_[i] = 0.5L * (1.0L + nodes_[i]);
    unit_complements_[i] = 0.5L * (1.0L - nodes_[i]);
    unit_weights_[i] = 0.5L * weights_[i];
  }
}

namespace detail {

QuadratureResult AdaptiveUnitInterval(const UnitIntegrand1D& g, const QuadratureControl& control,
                                      const char* where) {
  ValidateControl(control, where);
  const GaussLegendreRule rule(control.order);
  const std::vector<long double>& tau = rule.unit_nodes();
  const std::vector<long double>& tau_c = rule.unit_complements();
  const std::vector<long double>& omega = rule.unit_weights();
  const SpectralProbe probe(rule);
  const BoundaryTrace trace(rule);
  std::vector<long double> values(tau.size());
  const PanelEvaluator eval = [&](const std::array<std::int64_t, 2>& k, std::int64_t n) {
    // Panel [k/n, (k+1)/n]: t = (k + tau)/n and 1 - t = ((n-1-k) + (1-tau))/n
    // are both sums of non-negative terms (k and n are exact integers).
    const long double inv_n = 1.0L / static_cast<long double>(n);
    const long double k_lo = static_cast<long double>(k[0]);
    const long double k_hi = static_cast<long double>(n - 1 - k[0]);
    PanelSum s;
    CompensatedSum q, l1;
    for (std::size_t i = 0; i < tau.size(); ++i) {
      const long double v = g((k_lo + tau[i]) * inv_n, (k_hi + tau_c[i]) * inv_n);
      if (!std::isfinite(v)) s.finite = false;
      values[i] = v;
      q.Add(omega[i] * v);
      l1.Add(omega[i] * std::fabs(v));
    }
    s.q = q.Value() * inv_n;
    s.l1 = l1.Value() * inv_n;
    s.eta = probe.Magnitude(values.data(), 1) * inv_n;  // sup-norm of the modes times the width
    s.evaluations = static_cast<std::int64_t>(tau.size());
    // Boundary-gap check at the two ends, k/n and (k+1)/n; the limits of the
    // domain (0 and 1) only if they may be sampled.
    long double mismatch = 0.0L;
    for (int end = 0; end < 2; ++end) {
      const std::int64_t node = k[0] + end;  // end point is node/n
      if ((node == 0 || node == n) && !control.sample_limits) continue;
      const long double v = g(static_cast<long double>(node) * inv_n,
                              static_cast<long double>(n - node) * inv_n);
      ++s.evaluations;
      if (!std::isfinite(v)) s.finite = false;
      mismatch += trace.Mismatch(values.data(), 1, end == 1, v);
    }
    s.trace = mismatch * (trace.gap() * inv_n);
    return s;
  };
  return RunAdaptive(1, eval, control, where);
}

QuadratureResult AdaptiveUnitSquare(const UnitIntegrand2D& g, const QuadratureControl& control,
                                    const char* where) {
  ValidateControl(control, where);
  const GaussLegendreRule rule(control.order);
  const std::vector<long double>& tau = rule.unit_nodes();
  const std::vector<long double>& tau_c = rule.unit_complements();
  const std::vector<long double>& omega = rule.unit_weights();
  const std::size_t m = tau.size();
  std::vector<long double> u(m), uc(m), t(m), tc(m);
  const SpectralProbe probe(rule);
  const BoundaryTrace trace(rule);
  std::vector<long double> values(m * m);  // values[j * m + i] = g(u_i, t_j)
  const PanelEvaluator eval = [&](const std::array<std::int64_t, 2>& k, std::int64_t n) {
    // Panel [k0/n, (k0+1)/n] x [k1/n, (k1+1)/n]; node parameters and their
    // complements as in the 1-D case.
    const long double inv_n = 1.0L / static_cast<long double>(n);
    const long double ku_lo = static_cast<long double>(k[0]);
    const long double ku_hi = static_cast<long double>(n - 1 - k[0]);
    const long double kt_lo = static_cast<long double>(k[1]);
    const long double kt_hi = static_cast<long double>(n - 1 - k[1]);
    for (std::size_t j = 0; j < m; ++j) {
      u[j] = (ku_lo + tau[j]) * inv_n;
      uc[j] = (ku_hi + tau_c[j]) * inv_n;
      t[j] = (kt_lo + tau[j]) * inv_n;
      tc[j] = (kt_hi + tau_c[j]) * inv_n;
    }
    PanelSum s;
    CompensatedSum q, l1;
    // The second coordinate is the outer loop: consecutive evaluations share
    // (t, tc), which lets a caller reuse what depends on the second
    // coordinate only (the ring integrators cache the trigonometry of theta).
    for (std::size_t j = 0; j < m; ++j) {
      CompensatedSum row_q, row_l1;
      for (std::size_t i = 0; i < m; ++i) {
        const long double v = g(u[i], uc[i], t[j], tc[j]);
        if (!std::isfinite(v)) s.finite = false;
        values[j * m + i] = v;
        row_q.Add(omega[i] * v);
        row_l1.Add(omega[i] * std::fabs(v));
      }
      q.Add(omega[j] * row_q.Value());
      l1.Add(omega[j] * row_l1.Value());
    }
    // Resolution indicator: the highest modes along the first coordinate in
    // every row, and along the second coordinate in every column, each
    // averaged over the other coordinate with the quadrature weights (no
    // cancellation between rows or columns).
    long double modes = 0.0L;
    for (std::size_t j = 0; j < m; ++j) modes += omega[j] * probe.Magnitude(&values[j * m], 1);
    for (std::size_t i = 0; i < m; ++i) modes += omega[i] * probe.Magnitude(&values[i], m);
    s.q = q.Value() * inv_n * inv_n;
    s.l1 = l1.Value() * inv_n * inv_n;
    s.eta = modes * inv_n * inv_n;
    s.evaluations = static_cast<std::int64_t>(m * m);
    // Boundary-gap check on the four edges: the integrand is sampled on the
    // edge at the tangential nodes and compared with the row (column) data
    // extrapolated in the normal direction; the mismatch is integrated along
    // the edge and multiplied by the width of the node-free strip.
    long double mismatch = 0.0L;
    for (int end = 0; end < 2; ++end) {
      // Edges u = (k0 + end)/n: one sample per row j.
      const std::int64_t node_u = k[0] + end;
      if (!((node_u == 0 || node_u == n) && !control.sample_limits)) {
        const long double ue = static_cast<long double>(node_u) * inv_n;
        const long double uec = static_cast<long double>(n - node_u) * inv_n;
        for (std::size_t j = 0; j < m; ++j) {
          const long double v = g(ue, uec, t[j], tc[j]);
          if (!std::isfinite(v)) s.finite = false;
          mismatch += omega[j] * trace.Mismatch(&values[j * m], 1, end == 1, v);
        }
        s.evaluations += static_cast<std::int64_t>(m);
      }
      // Edges t = (k1 + end)/n: one sample per column i.
      const std::int64_t node_t = k[1] + end;
      if (!((node_t == 0 || node_t == n) && !control.sample_limits)) {
        const long double te = static_cast<long double>(node_t) * inv_n;
        const long double tec = static_cast<long double>(n - node_t) * inv_n;
        for (std::size_t i = 0; i < m; ++i) {
          const long double v = g(u[i], uc[i], te, tec);
          if (!std::isfinite(v)) s.finite = false;
          mismatch += omega[i] * trace.Mismatch(&values[i], m, end == 1, v);
        }
        s.evaluations += static_cast<std::int64_t>(m);
      }
    }
    s.trace = mismatch * (trace.gap() * inv_n * inv_n);
    return s;
  };
  return RunAdaptive(2, eval, control, where);
}

}  // namespace detail

QuadratureResult Integrate1D(const Function1D& f, long double a, long double b,
                             const QuadratureControl& control) {
  const char* where = "Integrate1D";
  if (!std::isfinite(a) || !std::isfinite(b) || a > b) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "limits must be finite with a <= b: a=" + Fmt(a) + " b=" + Fmt(b));
  }
  if (!f) throw ReferenceError(ErrorKind::kInvalidInput, where, "empty integrand");
  if (a == b) {
    ValidateControl(control, where);
    QuadratureResult zero;
    zero.value = 0.0L;
    zero.estimate = 0.0L;
    zero.abs_error = 0.0L;
    zero.status = QuadratureStatus::kConverged;
    return zero;
  }
  const long double width = b - a;
  // x is placed from the nearer end of [a, b], so that points next to either
  // end keep their distance from it to rounding.
  const detail::UnitIntegrand1D g = [&](long double t, long double tc) {
    const long double x = t <= tc ? a + width * t : b - width * tc;
    return f(x) * width;
  };
  return detail::AdaptiveUnitInterval(g, control, where);
}

}  // namespace AMPS::MHD::Reference
