// test_quadrature.cpp -- self-test of the tools that judge the library: the
// adaptive Gauss-Kronrod quadrature of the tests and the special functions
// of the second evaluations (adaptive_quadrature.hpp, reference_model.hpp).
// The library is not involved.
//
// Oracles:
//   * the Gauss-Kronrod pair G7/K15 against the published QUADPACK values
//     (15 digits), and the exactness of the pairs used (Legendre
//     polynomials up to degree 3n+1, first non-exact degree 3n+3);
//   * elementary integrals with closed-form values: smooth, oscillatory,
//     kinked with and without the breakpoint, vanishing like a high power;
//   * the stated error estimate must cover the actual error whenever the
//     result is reported as converged;
//   * an integral that does not reach its tolerance must say so and must
//     not return a number;
//   * nested 2-D integrals with closed-form values;
//   * Ei, Si, Ci: known values, the two Si/Ci evaluations against each
//     other, and all three against the quadrature of their defining
//     integrands.

#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#include "adaptive_quadrature.hpp"
#include "reference_model.hpp"
#include "solar_test_support.hpp"

namespace st = amhd_solar_test;

namespace {

/// Gate on the defects of a rule and on the special functions: two orders
/// below the 1e-15 that the quadrature is accepted at.
constexpr long double kToolGate = 1.0e-17L;

void TestRules() {
  // Published nodes and weights of the 15-point Kronrod rule and weights of
  // the 7-point Gauss rule (QUADPACK, routine QK15), positive half, from the
  // outermost node to the centre.
  const long double xgk[8] = {0.991455371120812639L, 0.949107912342758525L,
                              0.864864423359769073L, 0.741531185599394440L,
                              0.586087235467691130L, 0.405845151377397167L,
                              0.207784955007898468L, 0.0L};
  const long double wgk[8] = {0.022935322010529225L, 0.063092092629978553L,
                              0.104790010322250184L, 0.140653259715525919L,
                              0.169004726639267903L, 0.190350578064785410L,
                              0.204432940075298892L, 0.209482141084727828L};
  const long double wg[4] = {0.129484966168869693L, 0.279705391489276668L,
                             0.381830050505118945L, 0.417959183673469388L};
  const st::KronrodRule k15 = st::BuildKronrodRule(7);
  long double node_diff = 0.0L, weight_diff = 0.0L, gauss_diff = 0.0L;
  for (int i = 0; i < 8; ++i) {
    const std::size_t u = static_cast<std::size_t>(14 - i);  // positive half, outermost first
    node_diff = std::fmax(node_diff, std::fabs(k15.node[u] - xgk[i]));
    weight_diff = std::fmax(weight_diff, std::fabs(k15.kronrod_weight[u] - wgk[i]));
    if (i % 2 == 1) {
      gauss_diff = std::fmax(gauss_diff, std::fabs(k15.gauss_weight[u] - wg[i / 2]));
    }
  }
  // The published values are rounded to 18 digits.
  st::CheckLE("K15 nodes against QUADPACK", node_diff, 1.0e-17L, "rule defect");
  st::CheckLE("K15 weights against QUADPACK", weight_diff, 1.0e-17L, "rule defect");
  st::CheckLE("G7 weights against QUADPACK", gauss_diff, 1.0e-17L, "rule defect");

  for (int n : {7, 10, 15}) {
    const st::KronrodRule rule = st::BuildKronrodRule(n);
    const std::string tag = "G" + std::to_string(n) + "/K" + std::to_string(2 * n + 1);
    // Monomials: exact for every degree <= 3n+1 (odd degrees vanish by
    // symmetry), not exact for the next even degree.
    long double worst = 0.0L;
    for (int degree = 0; degree <= 3 * n + 1; degree += 2) {
      long double s = 0.0L;
      for (std::size_t i = 0; i < rule.node.size(); ++i) {
        s += rule.kronrod_weight[i] * std::pow(rule.node[i], degree);
      }
      worst = std::fmax(worst, st::RelErr(s, 2.0L / (degree + 1)));
    }
    st::CheckLE(tag + " monomials to degree 3n+1", worst, kToolGate, "rule defect");
    const int next = 3 * n + 1 + (n % 2 == 0 ? 1 : 2);  // first even degree above 3n+1
    long double s = 0.0L;
    for (std::size_t i = 0; i < rule.node.size(); ++i) {
      s += rule.kronrod_weight[i] * std::pow(rule.node[i], next);
    }
    const long double defect = st::RelErr(s, 2.0L / (next + 1));
    st::Check(defect > 1.0e-15L, tag + " is not exact at degree " + std::to_string(next),
              "relative defect " + st::Sci(defect));
  }
}

/// One integral with a known value: converged, actual error within the
/// stated estimate and within the acceptance level of the tests.
template <class F>
void Known(const std::string& name, const F& f, long double a, long double b,
           const std::vector<long double>& breaks, long double exact) {
  const st::QuadratureResult r = st::Integrate(f, a, b, breaks);
  const long double actual = std::fabs(r.estimate - exact);
  const bool ok = r.converged && actual <= r.abs_error &&
                  actual <= st::kQuadratureAccept * std::fabs(exact);
  st::RecordWorst("known integral, relative error", actual / std::fabs(exact));
  st::Check(ok, name,
            "error " + st::Sci(actual / std::fabs(exact)) + ", stated " + st::Sci(r.RelError()) +
                ", panels " + std::to_string(r.panels));
}

void TestKnownIntegrals() {
  const long double pi = st::kTestPi;
  Known("x^7 on [0,2]", [](long double x) { return std::pow(x, 7.0L); }, 0.0L, 2.0L, {}, 32.0L);
  Known("1/x on [1,20]", [](long double x) { return 1.0L / x; }, 1.0L, 20.0L, {},
        std::log(20.0L));
  Known("exp on [0,1]", [](long double x) { return std::exp(x); }, 0.0L, 1.0L, {},
        std::expm1(1.0L));
  Known("sin on [0,pi/2]", [](long double x) { return std::sin(x); }, 0.0L, 0.5L * pi, {}, 1.0L);
  Known("sin^8(pi y) on [0,1]", [pi](long double y) { return std::pow(std::sin(pi * y), 8.0L); },
        0.0L, 1.0L, {}, 35.0L / 128.0L);
  Known("cos(40 x) + 1 on [0,1]", [](long double x) { return std::cos(40.0L * x) + 1.0L; }, 0.0L,
        1.0L, {}, std::sin(40.0L) / 40.0L + 1.0L);
  Known("x^-4 on [1,20]", [](long double x) { return std::pow(x, -4.0L); }, 1.0L, 20.0L, {},
        (1.0L - std::pow(20.0L, -3.0L)) / 3.0L);
  // Kinks: with the breakpoint (two smooth pieces) and without it.
  const auto kink = [](long double x) { return std::fabs(x - 1.0L / 3.0L); };
  Known("|x - 1/3| with breakpoint", kink, 0.0L, 1.0L, {1.0L / 3.0L}, 5.0L / 18.0L);
  Known("|x - 1/3| without breakpoint", kink, 0.0L, 1.0L, {}, 5.0L / 18.0L);
  // A window-like integrand: 1, then cos^2 taper, then 0 (kinks in the
  // second derivative), with its breakpoints.
  const auto window = [pi](long double x) {
    if (x <= 1.0L) return 1.0L;
    if (x >= 2.0L) return 0.0L;
    const long double c = std::cos(0.5L * pi * (x - 1.0L));
    return c * c;
  };
  // The interval is not symmetric about the taper (a symmetric rule would
  // integrate the symmetric case exactly whatever the kinks).
  Known("1 / cos^2 taper / 0 with breakpoints", window, 0.0L, 2.7L, {1.0L, 2.0L}, 1.5L);
  Known("1 / cos^2 taper / 0 without breakpoints", window, 0.0L, 2.7L, {}, 1.5L);
  // An integrand that vanishes like the eighth power at the lower limit, on
  // a sliver: the relative tolerance must still be met.
  Known("x^8 on [0,1e-3]", [](long double x) { return std::pow(x, 8.0L); }, 0.0L, 1.0e-3L, {},
        1.0e-27L / 9.0L);
  // Empty interval.
  const st::QuadratureResult empty = st::Integrate([](long double) { return 1.0L; }, 2.0L, 2.0L);
  st::Check(empty.converged && empty.value == 0.0L && empty.evaluations == 0,
            "empty interval gives exactly 0 without evaluations");
}

/// Rounding floor of the honesty sweeps, relative to the integral.  The
/// integrand (x - c)^p amplifies the rounding of a node x by p x/(x - c), up
/// to several hundred epsilon on the narrowest support, which no error
/// estimate of the quadrature can know; below this level an "actual error"
/// is the integrand's rounding, not the rule's.  It is the level at which
/// the tests accept a quadrature (kQuadratureAccept).
constexpr long double kHonestyFloor = st::kQuadratureAccept;

/// Outcome of one sweep over 400 truncated powers (x - c)_+^p, p = 1..5,
/// with a random kink position and alternating tolerances 1e-16 and 1e-12.
struct Sweep {
  int converged = 0;
  int exceeded = 0;                 ///< converged with actual error > stated estimate (and > floor)
  long double worst_ratio = 0.0L;   ///< largest actual/stated among those
  long double worst_error = 0.0L;   ///< largest actual relative error of a converged result
};

Sweep HonestySweep(bool with_breakpoint, bool end_samples) {
  st::Random random(20261220ULL);
  Sweep sweep;
  for (int trial = 0; trial < 400; ++trial) {
    const long double c = random.Uniform(0.05L, 0.95L);
    const int p = 1 + static_cast<int>(random.Next() % 5);
    const auto f = [c, p](long double x) {
      return x > c ? std::pow(x - c, static_cast<long double>(p)) : 0.0L;
    };
    const long double exact = std::pow(1.0L - c, static_cast<long double>(p + 1)) / (p + 1);
    st::QuadratureOptions options;
    options.rel_tol = trial % 2 == 0 ? 1.0e-16L : 1.0e-12L;
    options.end_samples = end_samples;
    const std::vector<long double> breaks =
        with_breakpoint ? std::vector<long double>{c} : std::vector<long double>{};
    const st::QuadratureResult r = st::Integrate(f, 0.0L, 1.0L, breaks, options);
    if (!r.converged) continue;
    ++sweep.converged;
    const long double actual = std::fabs(r.value - exact);
    sweep.worst_error = std::fmax(sweep.worst_error, actual / exact);
    if (actual > r.abs_error && actual > kHonestyFloor * exact) {
      ++sweep.exceeded;
      sweep.worst_ratio = std::fmax(sweep.worst_ratio, actual / r.abs_error);
    }
  }
  return sweep;
}

void TestHonesty() {
  // The way the tests use the quadrature: every breakpoint is given, the
  // integrand is smooth inside every panel.  The stated estimate must hold.
  const Sweep given = HonestySweep(true, true);
  st::Check(given.exceeded == 0 && given.converged == 400,
            "400 truncated powers with the breakpoint: actual error <= stated estimate",
            std::to_string(given.converged) + " converged, worst actual " +
                st::Sci(given.worst_error));
  // A kink at an unknown position.  The estimate is not a bound there; the
  // numbers are measured and reported, and the guard below only keeps the
  // end defect from being lost in a later change: without it the stated
  // estimate is exceeded by ten orders of magnitude, with it by less than
  // two.
  const Sweep hidden = HonestySweep(false, true);
  const Sweep bare = HonestySweep(false, false);
  st::Note("kink at an unknown position, estimate with the end defect: " +
           std::to_string(hidden.exceeded) + " of " + std::to_string(hidden.converged) +
           " converged results exceed the stated estimate, by at most a factor " +
           st::Sci(hidden.worst_ratio) + "; worst actual relative error " +
           st::Sci(hidden.worst_error));
  st::Note("kink at an unknown position, |K - G| alone: " + std::to_string(bare.exceeded) +
           " of " + std::to_string(bare.converged) +
           " converged results exceed the stated estimate, by at most a factor " +
           st::Sci(bare.worst_ratio) + "; worst actual relative error " +
           st::Sci(bare.worst_error));
  st::CheckLE("end defect keeps a hidden kink within two orders of the stated estimate",
              hidden.worst_ratio, 100.0L);
  st::Check(bare.worst_ratio > 1.0e6L,
            "the sweep does exercise the node-free gap at the panel ends",
            "worst actual/stated without the end defect " + st::Sci(bare.worst_ratio));
}

void TestFailureReporting() {
  // An endpoint with an infinite derivative that the panel budget cannot
  // resolve.
  st::QuadratureOptions options;
  options.max_panels = 6;
  const st::QuadratureResult r =
      st::Integrate([](long double x) { return std::sqrt(x); }, 0.0L, 1.0L, {}, options);
  st::Check(!r.converged && std::isnan(r.value) && std::isfinite(r.estimate) &&
                r.abs_error > 1.0e-9L,
            "unresolved integral is reported and returns NaN",
            "estimate " + st::Full(r.estimate) + ", stated error " + st::Sci(r.abs_error));
  // A non-finite integrand.
  const st::QuadratureResult bad = st::Integrate(
      [](long double x) { return x > 0.5L ? std::numeric_limits<long double>::infinity() : 1.0L; },
      0.0L, 1.0L);
  st::Check(!bad.converged && std::isnan(bad.value), "non-finite integrand is reported");
  // Inverted limits.
  const st::QuadratureResult inverted = st::Integrate([](long double) { return 1.0L; }, 1.0L, 0.0L);
  st::Check(!inverted.converged && std::isnan(inverted.value), "inverted limits are reported");
  // A failed inner integral makes the nested integral fail.
  st::QuadratureOptions tight;
  tight.max_panels = 2;
  const st::QuadratureResult nested = st::Integrate2D(
      [](long double x, long double y) { return x * std::sqrt(y); }, 0.0L, 1.0L, {}, 0.0L, 1.0L,
      {}, tight);
  st::Check(!nested.converged && std::isnan(nested.value),
            "nested integral reports a failed inner integral");
}

void TestNested() {
  const long double pi = st::kTestPi;
  const auto check = [](const std::string& name, const st::QuadratureResult& r,
                        long double exact) {
    const long double actual = std::fabs(r.estimate - exact) / std::fabs(exact);
    st::RecordWorst("known integral, relative error", actual);
    st::Check(r.converged && actual <= st::kQuadratureAccept &&
                  std::fabs(r.estimate - exact) <= r.abs_error,
              name, "error " + st::Sci(actual) + ", stated " + st::Sci(r.RelError()));
  };
  // Separable: integral of x^2 sin(y) over [1,2] x [0,pi/2] = 7/3.
  check("2-D x^2 sin y",
        st::Integrate2D([](long double x, long double y) { return x * x * std::sin(y); }, 1.0L,
                        2.0L, {}, 0.0L, 0.5L * pi, {}),
        7.0L / 3.0L);
  // Not separable: integral of exp(x y) over [0,1]^2 = Ei(1) - gamma.
  check("2-D exp(x y)",
        st::Integrate2D([](long double x, long double y) { return std::exp(x * y); }, 0.0L, 1.0L,
                        {}, 0.0L, 1.0L, {}),
        st::ExpIntegralEi(1.0L) - st::kEulerGamma);
  // Not separable, with breakpoints in both directions:
  // integral of (x + y)_{x>1, y>1} over [0,2]^2 = 3.
  check("2-D piecewise with breakpoints",
        st::Integrate2D(
            [](long double x, long double y) { return x > 1.0L && y > 1.0L ? x + y : 0.0L; },
            0.0L, 2.0L, {1.0L}, 0.0L, 2.0L, {1.0L}),
        3.0L);
}

void TestSpecialFunctions() {
  const long double pi = st::kTestPi;
  // Known values (20 digits).
  st::CheckLE("Ei(1)", st::RelErr(st::ExpIntegralEi(1.0L), 1.89511781635593675547L), kToolGate,
              "special function, relative error");
  st::CheckLE("Si(pi)", st::RelErr(st::SineCosine(pi).si, 1.85193705198246617036L), kToolGate,
              "special function, relative error");
  st::CheckLE("Ci(pi)", st::RelErr(st::SineCosine(pi).ci, 0.0736679120464254860L), 1.0e-16L,
              "special function, relative error");
  // Ei against the C++17 library function and against its integrand.
  long double worst_std = 0.0L, worst_quad = 0.0L;
  for (long double x : {0.15L, 0.3L, 0.75L, 1.0L, 1.5L, 2.0L, 3.0L, 6.0L}) {
    worst_std = std::fmax(worst_std, st::RelErr(st::ExpIntegralEi(x), std::expint(x)));
    const st::QuadratureResult r =
        st::Integrate([](long double t) { return std::exp(t) / t; }, 0.1L, x);
    const long double difference = st::ExpIntegralEi(x) - st::ExpIntegralEi(0.1L);
    if (!r.converged) worst_quad = HUGE_VALL;
    worst_quad = std::fmax(worst_quad, st::RelErr(difference, r.estimate));
  }
  st::CheckLE("Ei series against std::expint", worst_std, 1.0e-15L);
  st::CheckLE("Ei differences against quadrature of exp(t)/t", worst_quad, 1.0e-16L,
              "special function, relative error");
  // Si, Ci: series against continued fraction where both work.
  long double worst_pair = 0.0L;
  for (long double x : {3.0L, 4.0L, 5.0L, 6.0L, 8.0L}) {
    const st::SineCosineIntegrals a = st::SineCosineSeries(x);
    const st::SineCosineIntegrals b = st::SineCosineContinuedFraction(x);
    worst_pair = std::fmax(worst_pair, std::fabs(a.si - b.si));
    worst_pair = std::fmax(worst_pair, std::fabs(a.ci - b.ci));
  }
  st::CheckLE("Si, Ci: series against continued fraction, x = 3..8", worst_pair, 1.0e-16L);
  // Si, Ci differences against the quadrature of their integrands over the
  // argument range of the wind pulse (pi .. 6 pi).
  long double worst_si = 0.0L, worst_ci = 0.0L;
  const long double grid[] = {pi, 4.0L, 2.0L * pi, 3.0L * pi, 12.0L, 6.0L * pi};
  for (std::size_t i = 0; i + 1 < sizeof(grid) / sizeof(grid[0]); ++i) {
    const long double a = grid[i], b = grid[i + 1];
    const st::QuadratureResult rs =
        st::Integrate([](long double t) { return std::sin(t) / t; }, a, b);
    const st::QuadratureResult rc =
        st::Integrate([](long double t) { return std::cos(t) / t; }, a, b);
    if (!rs.converged || !rc.converged) worst_si = HUGE_VALL;
    worst_si = std::fmax(worst_si, std::fabs(st::SineCosine(b).si - st::SineCosine(a).si -
                                             rs.estimate));
    worst_ci = std::fmax(worst_ci, std::fabs(st::SineCosine(b).ci - st::SineCosine(a).ci -
                                             rc.estimate));
  }
  st::CheckLE("Si differences against quadrature of sin(t)/t", worst_si, 1.0e-17L,
              "special function, absolute error");
  st::CheckLE("Ci differences against quadrature of cos(t)/t", worst_ci, 1.0e-17L,
              "special function, absolute error");
}

}  // namespace

int main() {
  try {
    TestRules();
    TestKnownIntegrals();
    TestHonesty();
    TestFailureReporting();
    TestNested();
    TestSpecialFunctions();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.quadrature");
}
