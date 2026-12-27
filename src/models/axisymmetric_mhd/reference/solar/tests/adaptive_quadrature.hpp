// adaptive_quadrature.hpp -- the independent adaptive quadrature of the
// solar-reference tests (header only, tests only; the library does not use
// it and it does not use the library).
//
// Method
//   Globally adaptive Gauss-Kronrod quadrature in long double.  A panel is
//   integrated with the (2n+1)-point Kronrod rule K and with the n-point
//   Gauss rule G embedded in it (default n = 10: K21 exact to degree 31, G10
//   to degree 19).  The panel with the largest error estimate is bisected
//   until the summed estimate meets the tolerance.  Known breakpoints of the
//   integrand (kinks of the window, ends of the pulses) are passed
//   explicitly and become panel ends.
//
// Error estimate (stated, and tested in test_quadrature.cpp)
//   abs_error = sum over panels of ( |K - G| + end defect )
//               + kRoundoffFactor * epsilon * L1,        L1 = integral of |f|.
//   * |K - G| is the error of the lower-order rule G, so it overestimates
//     the error of K, which is the value returned; QUADPACK's sharpening of
//     this estimate is deliberately not applied.
//   * End defect.  A Kronrod rule has no node within 0.22 % (K21) of a panel
//     end.  A kink that falls into that gap is invisible to K and to G: both
//     integrate the smooth continuation of the integrand exactly and agree
//     to rounding while both are wrong, and bisection puts a panel end next
//     to a kink sooner or later.  The integrand is therefore also sampled
//     next to both panel ends, at a distance kEndOffset of the panel width
//     inside the panel, and compared with the polynomial that interpolates
//     the node values; the defect times the width of the gap is added to
//     the panel's estimate.  The samples are taken just inside the panel,
//     not on its ends, so that a jump placed exactly on a breakpoint is seen
//     from the correct side.
//   * The last term is the rounding allowance of the weighted sums.
//
// What the estimate is worth (measured by test_quadrature.cpp, which prints
// these numbers on every run)
//   * Integrand smooth inside every panel, i.e. every breakpoint given: in
//     400 random truncated powers (x - c)_+^p, p = 1..5, with the breakpoint
//     c, no result exceeded its stated estimate.  This is how every test of
//     the package uses the quadrature.
//   * Kink at an unknown position (same integrals, no breakpoint): 20 of
//     400 converged results exceeded the stated estimate, by at most a
//     factor 39.  With |K - G| alone it was 25 of 400, by up to a factor
//     2.8e9 (actual relative error 5.5e-9 reported as converged at 1e-16).
//   It is an estimate, not a bound, and it is not reliable without the
//   breakpoints: a feature that falls between all sample points is not seen.
//
// Failure behaviour
//   A result that did not reach its tolerance has converged == false and
//   value == NaN (the best number is kept in `estimate`), so that any
//   comparison against it fails; the tests check `converged` explicitly.
//
// The rules are computed at run time (no tabulated numbers):
//   * Gauss nodes: Newton iteration on the Legendre recurrence;
//   * Kronrod nodes: roots of the Stieltjes polynomial E_{n+1}, which is
//     defined by the orthogonality of P_n E_{n+1} to all polynomials of
//     degree <= n and found here from the linear system for its Legendre
//     coefficients; the roots interlace with the Gauss nodes;
//   * Kronrod weights: integrals of the Lagrange basis polynomials.
//   BuildKronrodRule verifies the result (positive weights, exactness for
//   the Legendre polynomials up to degree 3n+1) and throws on failure.

#ifndef AMPS_MHD_REFERENCE_SOLAR_ADAPTIVE_QUADRATURE_HPP
#define AMPS_MHD_REFERENCE_SOLAR_ADAPTIVE_QUADRATURE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace amhd_solar_test {

/// pi for the tests (typed independently of the library).
constexpr long double kTestPi = 3.14159265358979323846264338327950288419716939937510L;

/// Rounding allowance of an integral in units of epsilon * L1: the weighted
/// sum of a panel has 21 rounded products and additions of terms of one
/// sign, and the node positions are rounded once.  It does not cover an
/// integrand that amplifies the rounding of its argument.
constexpr long double kRoundoffFactor = 16.0L;

/// Distance of the two end samples of a panel from its ends, in units of the
/// panel width (2^-30).  A kink closer to a panel end than this is not seen;
/// its contribution to the integral is below (2^-30 width)^2.
constexpr long double kEndOffset = 9.31322574615478515625e-10L;

/// Neumaier-compensated accumulator.
class CompensatedSum {
 public:
  void Add(long double v) {
    const long double t = sum_ + v;
    comp_ += std::fabs(sum_) >= std::fabs(v) ? (sum_ - t) + v : (v - t) + sum_;
    sum_ = t;
  }
  long double Value() const { return sum_ + comp_; }

 private:
  long double sum_ = 0.0L, comp_ = 0.0L;
};

/// Legendre polynomials P_0..P_max at x into p (size max + 1).
inline void LegendreValues(int max_degree, long double x, std::vector<long double>* p) {
  p->assign(static_cast<std::size_t>(max_degree) + 1, 0.0L);
  (*p)[0] = 1.0L;
  if (max_degree >= 1) (*p)[1] = x;
  for (int k = 1; k < max_degree; ++k) {
    const std::size_t u = static_cast<std::size_t>(k);
    (*p)[u + 1] = ((2 * k + 1) * x * (*p)[u] - k * (*p)[u - 1]) / (k + 1);
  }
}

/// n-point Gauss-Legendre rule on [-1, 1], nodes ascending.
inline void GaussLegendre(int n, std::vector<long double>* nodes,
                          std::vector<long double>* weights) {
  const long double eps = std::numeric_limits<long double>::epsilon();
  nodes->assign(static_cast<std::size_t>(n), 0.0L);
  weights->assign(static_cast<std::size_t>(n), 0.0L);
  std::vector<long double> p;
  for (int i = 0; i < (n + 1) / 2; ++i) {
    long double x = std::cos(kTestPi * (i + 0.75L) / (n + 0.5L));  // i-th largest root
    long double derivative = 1.0L;
    for (int iteration = 0; iteration < 100; ++iteration) {
      LegendreValues(n, x, &p);
      const std::size_t un = static_cast<std::size_t>(n);
      derivative = n * (x * p[un] - p[un - 1]) / (x * x - 1.0L);
      const long double step = p[un] / derivative;
      x -= step;
      if (std::fabs(step) <= 2.0L * eps) break;
    }
    if (2 * i + 1 == n) x = 0.0L;  // the middle root of an odd rule
    LegendreValues(n, x, &p);
    const std::size_t un = static_cast<std::size_t>(n);
    derivative = n * (x * p[un] - p[un - 1]) / (x * x - 1.0L);
    const long double w = 2.0L / ((1.0L - x * x) * derivative * derivative);
    (*nodes)[static_cast<std::size_t>(n - 1 - i)] = x;
    (*nodes)[static_cast<std::size_t>(i)] = -x;
    (*weights)[static_cast<std::size_t>(n - 1 - i)] = w;
    (*weights)[static_cast<std::size_t>(i)] = w;
  }
}

/// A Gauss-Kronrod pair on [-1, 1].
struct KronrodRule {
  int gauss_points = 0;
  std::vector<long double> node;            ///< 2n+1 nodes, ascending
  std::vector<long double> kronrod_weight;  ///< 2n+1 weights of K
  std::vector<long double> gauss_weight;    ///< weights of G at its nodes, 0 at the others
  /// Values at the end sample xi = 1 - 2 kEndOffset of the Lagrange basis
  /// polynomials of the 2n+1 nodes: sum_i end_weight[i] f(x_i) is the
  /// interpolant there.  By symmetry the mirrored weights give xi = -1 + 2 kEndOffset.
  std::vector<long double> end_weight;
  long double end_abscissa = 0.0L;  ///< 1 - 2 kEndOffset
};

/// Builds and verifies the pair (G_n, K_{2n+1}); throws std::runtime_error
/// if the construction or the verification fails.
inline KronrodRule BuildKronrodRule(int n) {
  if (n < 2 || n > 30) throw std::runtime_error("BuildKronrodRule: n out of range");
  std::vector<long double> gauss_x, gauss_w;
  GaussLegendre(n, &gauss_x, &gauss_w);
  // Helper rule that integrates every product needed below exactly
  // (degree <= 3n + 1 < 2 m).
  const int m = 2 * n + 2;
  std::vector<long double> hx, hw;
  GaussLegendre(m, &hx, &hw);

  // Stieltjes polynomial E = P_{n+1} + sum_j e_j P_j, j = n-1, n-3, ... >= 0
  // (the parity of n + 1), with integral of P_n E P_k = 0 for k = 0..n.  By
  // parity only the odd k give conditions, as many as there are unknowns.
  std::vector<int> unknown, condition;
  for (int j = n - 1; j >= 0; j -= 2) unknown.push_back(j);
  for (int k = 1; k <= n; k += 2) condition.push_back(k);
  const std::size_t size = unknown.size();
  if (condition.size() != size) throw std::runtime_error("BuildKronrodRule: system not square");
  std::vector<std::vector<long double>> matrix(size, std::vector<long double>(size + 1, 0.0L));
  std::vector<long double> p;
  for (std::size_t q = 0; q < hx.size(); ++q) {
    LegendreValues(n + 1, hx[q], &p);
    const std::size_t un = static_cast<std::size_t>(n);
    for (std::size_t row = 0; row < size; ++row) {
      const long double common = hw[q] * p[un] * p[static_cast<std::size_t>(condition[row])];
      for (std::size_t col = 0; col < size; ++col) {
        matrix[row][col] += common * p[static_cast<std::size_t>(unknown[col])];
      }
      matrix[row][size] -= common * p[un + 1];
    }
  }
  // Gaussian elimination with partial pivoting.
  for (std::size_t col = 0; col < size; ++col) {
    std::size_t pivot = col;
    for (std::size_t row = col + 1; row < size; ++row) {
      if (std::fabs(matrix[row][col]) > std::fabs(matrix[pivot][col])) pivot = row;
    }
    if (matrix[pivot][col] == 0.0L) throw std::runtime_error("BuildKronrodRule: singular system");
    std::swap(matrix[col], matrix[pivot]);
    for (std::size_t row = col + 1; row < size; ++row) {
      const long double factor = matrix[row][col] / matrix[col][col];
      for (std::size_t k = col; k <= size; ++k) matrix[row][k] -= factor * matrix[col][k];
    }
  }
  std::vector<long double> coefficient(size, 0.0L);
  for (std::size_t back = size; back-- > 0;) {
    long double s = matrix[back][size];
    for (std::size_t k = back + 1; k < size; ++k) s -= matrix[back][k] * coefficient[k];
    coefficient[back] = s / matrix[back][back];
  }
  const auto stieltjes = [&](long double x) {
    std::vector<long double> values;
    LegendreValues(n + 1, x, &values);
    long double e = values[static_cast<std::size_t>(n) + 1];
    for (std::size_t col = 0; col < size; ++col) {
      e += coefficient[col] * values[static_cast<std::size_t>(unknown[col])];
    }
    return e;
  };

  // One root of E in each interval between consecutive points of
  // {-1, Gauss nodes, +1}: bisection to the last bit.
  KronrodRule rule;
  rule.gauss_points = n;
  const std::size_t total = static_cast<std::size_t>(2 * n + 1);
  rule.node.assign(total, 0.0L);
  rule.kronrod_weight.assign(total, 0.0L);
  rule.gauss_weight.assign(total, 0.0L);
  for (int i = 0; i <= n; ++i) {
    long double left = i == 0 ? -1.0L : gauss_x[static_cast<std::size_t>(i - 1)];
    long double right = i == n ? 1.0L : gauss_x[static_cast<std::size_t>(i)];
    long double f_left = stieltjes(left);
    const long double f_right = stieltjes(right);
    if (!(f_left * f_right < 0.0L)) {
      throw std::runtime_error("BuildKronrodRule: the Stieltjes roots do not interlace");
    }
    for (int iteration = 0; iteration < 200; ++iteration) {
      const long double mid = 0.5L * (left + right);
      if (!(mid > left && mid < right)) break;
      const long double f_mid = stieltjes(mid);
      if (f_mid == 0.0L) {
        left = right = mid;
        break;
      }
      if ((f_mid < 0.0L) == (f_left < 0.0L)) {
        left = mid;
        f_left = f_mid;
      } else {
        right = mid;
      }
    }
    rule.node[static_cast<std::size_t>(2 * i)] = 0.5L * (left + right);
  }
  for (int i = 0; i < n; ++i) {
    rule.node[static_cast<std::size_t>(2 * i + 1)] = gauss_x[static_cast<std::size_t>(i)];
    rule.gauss_weight[static_cast<std::size_t>(2 * i + 1)] = gauss_w[static_cast<std::size_t>(i)];
  }
  // The rule is symmetric: enforce it exactly.
  for (std::size_t i = 0; i < total / 2; ++i) {
    const long double x = 0.5L * (rule.node[total - 1 - i] - rule.node[i]);
    rule.node[i] = -x;
    rule.node[total - 1 - i] = x;
  }
  rule.node[total / 2] = 0.0L;

  // Kronrod weights: integrals of the Lagrange basis polynomials (degree 2n).
  for (std::size_t i = 0; i < total; ++i) {
    long double w = 0.0L;
    for (std::size_t q = 0; q < hx.size(); ++q) {
      long double basis = 1.0L;
      for (std::size_t j = 0; j < total; ++j) {
        if (j != i) basis *= (hx[q] - rule.node[j]) / (rule.node[i] - rule.node[j]);
      }
      w += hw[q] * basis;
    }
    rule.kronrod_weight[i] = w;
  }
  for (std::size_t i = 0; i < total / 2; ++i) {
    const long double w = 0.5L * (rule.kronrod_weight[i] + rule.kronrod_weight[total - 1 - i]);
    rule.kronrod_weight[i] = w;
    rule.kronrod_weight[total - 1 - i] = w;
  }

  // Lagrange basis at the end sample.
  rule.end_abscissa = 1.0L - 2.0L * kEndOffset;
  rule.end_weight.assign(total, 0.0L);
  for (std::size_t i = 0; i < total; ++i) {
    long double basis = 1.0L;
    for (std::size_t j = 0; j < total; ++j) {
      if (j != i) basis *= (rule.end_abscissa - rule.node[j]) / (rule.node[i] - rule.node[j]);
    }
    rule.end_weight[i] = basis;
  }

  // Verification: positive weights, and the integrals of the Legendre
  // polynomials (2 for P_0, 0 for the others) up to the degree of exactness.
  constexpr long double kRuleDefect = 1.0e-17L;
  for (int degree = 0; degree <= 3 * n + 1; ++degree) {
    long double kronrod = 0.0L, gauss = 0.0L;
    for (std::size_t i = 0; i < total; ++i) {
      if (!(rule.kronrod_weight[i] > 0.0L)) {
        throw std::runtime_error("BuildKronrodRule: non-positive Kronrod weight");
      }
      LegendreValues(std::max(degree, 1), rule.node[i], &p);
      kronrod += rule.kronrod_weight[i] * p[static_cast<std::size_t>(degree)];
      gauss += rule.gauss_weight[i] * p[static_cast<std::size_t>(degree)];
    }
    const long double exact = degree == 0 ? 2.0L : 0.0L;
    if (!(std::fabs(kronrod - exact) <= kRuleDefect) ||
        (degree <= 2 * n - 1 && !(std::fabs(gauss - exact) <= kRuleDefect))) {
      throw std::runtime_error("BuildKronrodRule: rule not exact at degree " +
                               std::to_string(degree));
    }
  }
  return rule;
}

/// The rule used by the tests: G10 / K21.
inline const KronrodRule& DefaultRule() {
  static const KronrodRule rule = BuildKronrodRule(10);
  return rule;
}

/// Requested accuracy and work limit of one adaptive integral: accepted when
/// abs_error <= max(abs_tol, rel_tol * |integral|).
struct QuadratureOptions {
  long double rel_tol = 1.0e-16L;
  long double abs_tol = 0.0L;
  int max_panels = 4000;
  const KronrodRule* rule = nullptr;  ///< nullptr: DefaultRule()
  /// Include the end defect in the error estimate (see the file header).
  /// false exists only so that test_quadrature.cpp can measure what the
  /// estimate is worth without it.
  bool end_samples = true;
};

/// Outcome of one adaptive integral.
struct QuadratureResult {
  long double value = std::numeric_limits<long double>::quiet_NaN();     ///< NaN unless converged
  long double estimate = std::numeric_limits<long double>::quiet_NaN();  ///< best number
  long double abs_error = std::numeric_limits<long double>::infinity();  ///< stated estimate
  long double l1 = 0.0L;          ///< integral of |f|
  long evaluations = 0;
  int panels = 0;
  bool converged = false;
  /// abs_error / |estimate| (0 for an exact zero).
  long double RelError() const {
    if (abs_error == 0.0L) return 0.0L;
    return estimate == 0.0L ? std::numeric_limits<long double>::infinity()
                            : abs_error / std::fabs(estimate);
  }
};

/// Adaptive integral of f over [a, b], a <= b.  `breakpoints` inside (a, b)
/// become panel ends (others are ignored).
template <class F>
QuadratureResult Integrate(const F& f, long double a, long double b,
                           const std::vector<long double>& breakpoints = {},
                           const QuadratureOptions& options = QuadratureOptions()) {
  struct Panel {
    long double a, b, kronrod, error, l1;
  };
  const KronrodRule& rule = options.rule != nullptr ? *options.rule : DefaultRule();
  const long double eps = std::numeric_limits<long double>::epsilon();
  QuadratureResult result;
  if (!(a <= b)) return result;
  if (a == b) {
    result.value = result.estimate = 0.0L;
    result.abs_error = 0.0L;
    result.converged = true;
    return result;
  }
  bool finite = true;
  const std::size_t count = rule.node.size();
  std::vector<long double> fx(count, 0.0L);
  // Width of the node-free gap at a panel end, in units of the half width.
  const long double gap = 1.0L - rule.node.back();
  const auto evaluate = [&](long double pa, long double pb) {
    const long double half = 0.5L * (pb - pa), mid = 0.5L * (pa + pb);
    long double kronrod = 0.0L, gauss = 0.0L, l1 = 0.0L;
    long double left_interpolant = 0.0L, right_interpolant = 0.0L;
    for (std::size_t i = 0; i < count; ++i) {
      fx[i] = f(mid + half * rule.node[i]);
      if (!std::isfinite(fx[i])) finite = false;
      kronrod += rule.kronrod_weight[i] * fx[i];
      gauss += rule.gauss_weight[i] * fx[i];
      l1 += rule.kronrod_weight[i] * std::fabs(fx[i]);
      right_interpolant += rule.end_weight[i] * fx[i];
      left_interpolant += rule.end_weight[count - 1 - i] * fx[i];
    }
    long double end_defect = 0.0L;
    if (options.end_samples) {
      const long double f_left = f(mid - half * rule.end_abscissa);
      const long double f_right = f(mid + half * rule.end_abscissa);
      if (!std::isfinite(f_left) || !std::isfinite(f_right)) finite = false;
      end_defect = half * gap *
                   (std::fabs(f_left - left_interpolant) + std::fabs(f_right - right_interpolant));
      result.evaluations += 2;
    }
    result.evaluations += static_cast<long>(count);
    return Panel{pa, pb, half * kronrod, std::fabs(half * (kronrod - gauss)) + end_defect,
                 half * l1};
  };
  const auto by_error = [](const Panel& x, const Panel& y) { return x.error < y.error; };

  std::vector<long double> ends{a};
  std::vector<long double> inside(breakpoints);
  std::sort(inside.begin(), inside.end());
  for (long double c : inside) {
    if (c > ends.back() && c < b) ends.push_back(c);
  }
  ends.push_back(b);
  std::vector<Panel> heap;
  for (std::size_t i = 0; i + 1 < ends.size(); ++i) heap.push_back(evaluate(ends[i], ends[i + 1]));
  std::make_heap(heap.begin(), heap.end(), by_error);

  const auto totals = [&](long double* value, long double* error, long double* l1) {
    CompensatedSum sv, se, sl;
    for (const Panel& panel : heap) {
      sv.Add(panel.kronrod);
      se.Add(panel.error);
      sl.Add(panel.l1);
    }
    *value = sv.Value();
    *l1 = sl.Value();
    *error = se.Value() + kRoundoffFactor * eps * *l1;
  };
  long double value = 0.0L, error = 0.0L, l1 = 0.0L;
  while (true) {
    totals(&value, &error, &l1);
    if (!finite) break;
    if (error <= std::fmax(options.abs_tol, options.rel_tol * std::fabs(value))) {
      result.converged = true;
      break;
    }
    if (static_cast<int>(heap.size()) >= options.max_panels) break;
    std::pop_heap(heap.begin(), heap.end(), by_error);
    const Panel worst = heap.back();
    heap.pop_back();
    const long double mid = 0.5L * (worst.a + worst.b);
    if (!(mid > worst.a && mid < worst.b)) {  // panel cannot be halved any more
      heap.push_back(worst);
      break;
    }
    heap.push_back(evaluate(worst.a, mid));
    std::push_heap(heap.begin(), heap.end(), by_error);
    heap.push_back(evaluate(mid, worst.b));
    std::push_heap(heap.begin(), heap.end(), by_error);
  }
  result.estimate = value;
  result.abs_error = error;
  result.l1 = l1;
  result.panels = static_cast<int>(heap.size());
  if (result.converged) result.value = value;
  return result;
}

/// Nested adaptive integral of f(x, y) over [xa, xb] x [ya, yb]: the outer
/// rule integrates over x the inner adaptive integrals over y.  The inner
/// integrals are requested ten times more accurately than the outer one and
/// their tolerance, relative to the outer L1, is added to the stated error.
template <class F>
QuadratureResult Integrate2D(const F& f, long double xa, long double xb,
                             const std::vector<long double>& x_breakpoints, long double ya,
                             long double yb, const std::vector<long double>& y_breakpoints,
                             const QuadratureOptions& options = QuadratureOptions()) {
  QuadratureOptions inner_options = options;
  inner_options.rel_tol = 0.1L * options.rel_tol;
  inner_options.abs_tol = 0.0L;
  bool inner_converged = true;
  long inner_evaluations = 0;
  const auto outer = [&](long double x) {
    const QuadratureResult inner =
        Integrate([&](long double y) { return f(x, y); }, ya, yb, y_breakpoints, inner_options);
    if (!inner.converged) inner_converged = false;
    inner_evaluations += inner.evaluations;
    return inner.estimate;
  };
  QuadratureResult result = Integrate(outer, xa, xb, x_breakpoints, options);
  result.abs_error += inner_options.rel_tol * result.l1;
  result.evaluations = inner_evaluations;
  if (!inner_converged) {
    result.converged = false;
    result.value = std::numeric_limits<long double>::quiet_NaN();
  }
  return result;
}

}  // namespace amhd_solar_test

#endif  // AMPS_MHD_REFERENCE_SOLAR_ADAPTIVE_QUADRATURE_HPP
