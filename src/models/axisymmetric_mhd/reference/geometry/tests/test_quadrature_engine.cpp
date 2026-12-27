// test_quadrature_engine.cpp -- Gauss-Legendre rules and the adaptive 1-D
// engine of the geometry oracle.
//
// Oracles:
//   * exactness of the n-point rule for monomials of degree <= 2n-1, and the
//     classical error constant of the first monomial it does NOT integrate
//     (degree 2n), which identifies the rule as Gauss-Legendre;
//   * elementary integrals with closed-form values (smooth, oscillatory,
//     kinked, endpoint-singular);
//   * the reported error estimate must bound the actual error whenever the
//     status is kConverged ("honest estimate");
//   * every way of not reaching the tolerance must be reported explicitly
//     (status != kConverged and value = NaN), never as a number.

#include <cmath>
#include <cstdio>
#include <string>

#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"
#include "geometry_test_support.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

/// Gate on the relative defect of a rule (weights sum, monomial moments).
/// The oracle's accuracy target is 1e-15; the rule itself must be two orders
/// better so that it never limits an integral.
constexpr long double kRuleGate = 1.0e-17L;

void TestRules() {
  const int orders[] = {1, 2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64};
  for (int n : orders) {
    const ref::GaussLegendreRule rule(n);
    bool ordered = rule.size() == n;
    long double sum_w = 0.0L, worst_moment = 0.0L, worst_odd = 0.0L, asymmetry = 0.0L;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      const long double x = rule.nodes()[u];
      if (!(x > -1.0L && x < 1.0L) || !(rule.weights()[u] > 0.0L)) ordered = false;
      if (i > 0 && !(x > rule.nodes()[u - 1])) ordered = false;
      sum_w += rule.weights()[u];
      const std::size_t mirror = static_cast<std::size_t>(n - 1 - i);
      asymmetry = std::fmax(asymmetry, std::fabs(x + rule.nodes()[mirror]));
      asymmetry = std::fmax(asymmetry, std::fabs(rule.weights()[u] - rule.weights()[mirror]));
      // Unit-interval form must be consistent with the [-1, 1] form.
      if (std::fabs(rule.unit_nodes()[u] + rule.unit_complements()[u] - 1.0L) > 2.2e-19L) ordered = false;
    }
    for (int k = 0; k <= 2 * n - 1; ++k) {
      long double s = 0.0L;
      for (int i = 0; i < n; ++i) {
        const std::size_t u = static_cast<std::size_t>(i);
        s += rule.weights()[u] * std::pow(rule.nodes()[u], k);
      }
      if (k % 2 == 0) {
        worst_moment = std::fmax(worst_moment, gt::RelErr(s, 2.0L / (k + 1)));
      } else {
        worst_odd = std::fmax(worst_odd, std::fabs(s));
      }
    }
    const std::string tag = "GL rule n=" + std::to_string(n);
    gt::Check(ordered, tag + " nodes ascending in (-1,1), weights > 0, unit form consistent");
    gt::Check(asymmetry == 0.0L, tag + " exactly symmetric");
    gt::CheckLE(tag + " |sum w - 2|/2", gt::RelErr(sum_w, 2.0L), kRuleGate);
    gt::CheckLE(tag + " even monomials up to degree 2n-1, rel err", worst_moment, kRuleGate);
    gt::CheckLE(tag + " odd monomials, abs err", worst_odd, kRuleGate);
    gt::RecordWorst("Gauss-Legendre rule defect (all orders)",
                    std::fmax(std::fmax(worst_moment, worst_odd), gt::RelErr(sum_w, 2.0L)));
  }
  // The first monomial that is not integrated exactly has the classical
  // Gauss-Legendre error  2^(2n+1) (n!)^4 / ((2n+1) ((2n)!)^2).
  for (int n = 1; n <= 8; ++n) {
    const ref::GaussLegendreRule rule(n);
    long double s = 0.0L;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      s += rule.weights()[u] * std::pow(rule.nodes()[u], 2 * n);
    }
    const long double defect = 2.0L / (2 * n + 1) - s;
    const long double fact_n = std::tgamma(static_cast<long double>(n + 1));
    const long double fact_2n = std::tgamma(static_cast<long double>(2 * n + 1));
    const long double expected =
        std::pow(2.0L, 2 * n + 1) * std::pow(fact_n, 4) / ((2 * n + 1) * fact_2n * fact_2n);
    gt::CheckLE("GL rule n=" + std::to_string(n) + " degree-2n error equals the classical constant",
                gt::RelErr(defect, expected), 1.0e-12L);
  }
  GEOM_EXPECT_THROW(ref::GaussLegendreRule(0), ref::ErrorKind::kInvalidInput, "GL rule n=0 refused");
  GEOM_EXPECT_THROW(ref::GaussLegendreRule(ref::kMaxQuadratureOrder + 1),
                    ref::ErrorKind::kInvalidInput, "GL rule above the maximum order refused");
}

struct Known {
  const char* name;
  ref::Function1D f;
  long double a, b;
  long double exact;
  ref::QuadratureControl control;
  long double gate;  // on |estimate - exact| / scale
  bool scale_l1;     // scale = L1 instead of |exact|
};

/// Runs one known integral: must converge, the actual error must be within
/// the reported estimate and within the gate.
void RunKnown(const Known& k) {
  const ref::QuadratureResult q = ref::Integrate1D(k.f, k.a, k.b, k.control);
  const long double scale = k.scale_l1 ? q.l1 : std::fabs(k.exact);
  const long double err = std::fabs(q.estimate - k.exact);
  // The exact value is itself rounded to long double: allow 2 epsilon of it.
  const long double exact_rounding = 2.2e-19L * std::fabs(k.exact);
  const std::string tag = std::string("1-D ") + k.name;
  gt::Check(q.converged() && q.value == q.estimate, tag + " converged",
            std::string("status ") + ref::ToString(q.status) + ", " +
                std::to_string(q.evaluations) + " evaluations, " + std::to_string(q.panels) +
                " panels");
  gt::CheckLE(tag + " actual error / scale", err / scale, k.gate);
  gt::Check(err <= q.abs_error + exact_rounding, tag + " error estimate bounds the actual error",
            "actual " + gt::Sci(err) + ", estimate " + gt::Sci(q.abs_error));
  // Summary metric: one for the integrals requested at the rounding level,
  // one (relative to the requested gate) for the deliberately loose ones.
  if (k.gate <= 1.0e-16L) {
    gt::RecordWorst("1-D known integrals requested at 1e-17: actual error / scale", err / scale);
  } else {
    gt::RecordWorst("1-D singular integrals at loose tolerance: actual error / requested gate",
                    err / scale / k.gate);
  }
}

void TestKnownIntegrals() {
  ref::QuadratureControl tight;
  tight.rel_tol = 1.0e-17L;
  ref::QuadratureControl tight_l1 = tight;
  tight_l1.rel_tol = 0.0L;
  tight_l1.rel_tol_l1 = 1.0e-17L;
  ref::QuadratureControl medium;
  medium.rel_tol = 1.0e-13L;

  const long double third = 1.0L / 3.0L;
  const Known cases[] = {
      {"x^7 on [0,1]", [](long double x) { return std::pow(x, 7); }, 0.0L, 1.0L, 0.125L, tight,
       1.0e-17L, false},
      {"sin on [0,pi]", [](long double x) { return std::sin(x); }, 0.0L, ref::kPi, 2.0L, tight,
       1.0e-17L, false},
      {"exp on [0,2]", [](long double x) { return std::exp(x); }, 0.0L, 2.0L, std::expm1(2.0L),
       tight, 1.0e-17L, false},
      {"Runge 1/(1+25x^2) on [-1,1]",
       [](long double x) { return 1.0L / (1.0L + 25.0L * x * x); }, -1.0L, 1.0L,
       0.4L * std::atan(5.0L), tight, 1.0e-17L, false},
      {"kink |x-1/3| on [0,1]", [third](long double x) { return std::fabs(x - third); }, 0.0L,
       1.0L, 5.0L / 18.0L, tight, 1.0e-17L, false},
      {"sqrt(x) on [0,1] (endpoint singularity)", [](long double x) { return std::sqrt(x); },
       0.0L, 1.0L, 2.0L / 3.0L, medium, 1.0e-13L, false},
      {"cos(40x) on [0,10] (oscillatory, L1 scale)",
       [](long double x) { return std::cos(40.0L * x); }, 0.0L, 10.0L, std::sin(400.0L) / 40.0L,
       tight_l1, 1.0e-17L, true},
      {"1/sqrt(x) on [0,1] at 1e-5 (integrable singularity)",
       [](long double x) { return 1.0L / std::sqrt(x); }, 0.0L, 1.0L, 2.0L,
       [] {
         ref::QuadratureControl c;
         c.rel_tol = 1.0e-5L;
         c.sample_limits = false;  // infinite at x = 0
         return c;
       }(),
       1.0e-5L, false},
  };
  for (const Known& k : cases) RunKnown(k);

  // A narrow Gaussian (sigma = 1e-3 of the interval): found when the initial
  // subdivision resolves its width.  The tails beyond 300 sigma are < 1e-19500.
  {
    const long double sigma = 1.0e-3L, centre = 0.3L;
    const ref::Function1D bump = [=](long double x) {
      const long double s = (x - centre) / sigma;
      return std::exp(-0.5L * s * s);
    };
    ref::QuadratureControl c = tight;
    c.initial_panels = 64;
    Known k{"narrow Gaussian sigma=1e-3, initial_panels=64", bump, 0.0L, 1.0L,
            sigma * std::sqrt(ref::kTwoPi), c, 1.0e-17L, false};
    RunKnown(k);
  }
  // Documented sampling limit (information only, not a check): a bump of
  // width 1e-5 of the interval lies between all nodes of a single initial
  // panel and of its two children, and the integral is then reported as zero.
  {
    const long double sigma = 1.0e-5L, centre = 0.3L;
    const ref::Function1D bump = [=](long double x) {
      const long double s = (x - centre) / sigma;
      return std::exp(-0.5L * s * s);
    };
    const ref::QuadratureResult coarse = ref::Integrate1D(bump, 0.0L, 1.0L, tight);
    ref::QuadratureControl fine;
    fine.rel_tol = 1.0e-15L;
    fine.initial_panels = 1024;
    const ref::QuadratureResult resolved = ref::Integrate1D(bump, 0.0L, 1.0L, fine);
    std::printf("INFO sampling limit, Gaussian sigma=1e-5 (exact %.6Le): initial_panels=1 -> status %s, "
                "estimate %.6Le; initial_panels=1024 -> status %s, estimate %.6Le\n",
                sigma * std::sqrt(ref::kTwoPi), ref::ToString(coarse.status), coarse.estimate,
                ref::ToString(resolved.status), resolved.estimate);
  }
}

void TestToleranceLadder() {
  // exp(x) cos(5x) on [0,2]: antiderivative exp(x) (cos 5x + 5 sin 5x)/26.
  const ref::Function1D f = [](long double x) { return std::exp(x) * std::cos(5.0L * x); };
  const long double exact =
      (std::exp(2.0L) * (std::cos(10.0L) + 5.0L * std::sin(10.0L)) - 1.0L) / 26.0L;
  // The error estimate requires interpolation-grade resolution (degree
  // order-1), so the reachable tolerance within the default budget depends
  // on the order: the ladders stop where an order becomes impractical.
  const struct {
    int order, tightest_exponent;
  } ladders[] = {{4, 6}, {6, 10}, {8, 15}, {12, 17}, {20, 17}};
  for (const auto& ladder : ladders) {
    const int order = ladder.order;
    long double worst_ratio = 0.0L;  // actual error / requested tolerance
    bool all_ok = true;
    std::int64_t evaluations_first = 0, evaluations_last = 0;
    for (int e = 4; e <= ladder.tightest_exponent; ++e) {
      ref::QuadratureControl c;
      c.order = order;
      c.rel_tol = std::pow(10.0L, -e);
      const ref::QuadratureResult q = ref::Integrate1D(f, 0.0L, 2.0L, c);
      const long double err = std::fabs(q.estimate - exact);
      const long double target = c.rel_tol * std::fabs(exact);
      if (!q.converged() || !(q.abs_error <= target) || !(err <= q.abs_error + 2.2e-19L)) all_ok = false;
      worst_ratio = std::fmax(worst_ratio, err / target);
      if (e == 4) evaluations_first = q.evaluations;
      evaluations_last = q.evaluations;
    }
    gt::Check(all_ok, "tolerance ladder 1e-4..1e-" + std::to_string(ladder.tightest_exponent) +
                          ", order " + std::to_string(order) +
                          ": converged, estimate <= tolerance, actual <= estimate",
              std::to_string(evaluations_first) + " -> " + std::to_string(evaluations_last) +
                  " evaluations");
    gt::CheckLE("tolerance ladder order " + std::to_string(order) + ": actual error / requested tolerance",
                worst_ratio, 1.0L);
  }
}

/// Kinks and jumps at arbitrary positions.  f = (x - c)_+^p on [0, 1] has
/// the exact integral (1 - c)^(p+1)/(p+1).  Every result, converged or not,
/// must satisfy "actual error <= reported estimate".  The first three cases
/// are the ones that exposed the blind spots of a plain two-level estimate
/// (reported as converged at 1e-19 with the errors quoted).
void TestKinksAndJumps() {
  struct Case {
    const char* name;
    long double c;
    int p, order;
    long double rel_tol;
  };
  const Case regressions[] = {
      {"jump at 0.736384, order 6 (plain two-level estimate: error 5.6e-5)", 0.736384L, 0, 6, 1.0e-10L},
      {"kink at 0.249048, order 12 (plain two-level estimate: error 4.5e-7)", 0.249048L, 1, 12, 1.0e-10L},
      {"jump just right of the midpoint, 0.501, order 12", 0.501L, 0, 12, 1.0e-10L},
      {"cubic kink at 0.122652, order 6 (plain two-level estimate: error 7.5e-12)", 0.122652L, 3, 6, 1.0e-10L},
  };
  for (const Case& k : regressions) {
    const long double c0 = k.c;
    const int p = k.p;
    ref::QuadratureControl control;
    control.order = k.order;
    control.rel_tol = k.rel_tol;
    const ref::QuadratureResult q = ref::Integrate1D(
        [c0, p](long double x) { return x > c0 ? std::pow(x - c0, p) : 0.0L; }, 0.0L, 1.0L, control);
    const long double exact = std::pow(1.0L - c0, p + 1) / (p + 1);
    const long double err = std::fabs(q.estimate - exact);
    gt::Check(q.converged() && err <= q.abs_error && err <= k.rel_tol * exact, std::string("1-D ") + k.name,
              std::string("status ") + ref::ToString(q.status) + ", actual " + gt::Sci(err) + ", estimate " +
                  gt::Sci(q.abs_error) + ", " + std::to_string(q.evaluations) + " evaluations");
  }

  gt::Random rng(20261218u);
  for (long double rel_tol : {1.0e-6L, 1.0e-10L}) {
    int cases = 0, converged = 0, dishonest = 0, beyond_tolerance = 0;
    long double worst = 0.0L;
    for (int i = 0; i < 3000; ++i) {
      const long double c0 = rng.Uniform();
      const int p = static_cast<int>(7.0L * rng.Uniform());  // 0..6
      ref::QuadratureControl control;
      control.order = i % 3 == 0 ? 6 : 12;
      control.rel_tol = rel_tol;
      const ref::QuadratureResult q = ref::Integrate1D(
          [c0, p](long double x) { return x > c0 ? std::pow(x - c0, p) : 0.0L; }, 0.0L, 1.0L, control);
      const long double exact = std::pow(1.0L - c0, p + 1) / (p + 1);
      const long double err = std::fabs(q.estimate - exact);
      ++cases;
      if (q.converged()) {
        ++converged;
        if (err > rel_tol * exact + 2.2e-19L * exact) ++beyond_tolerance;
      }
      if (err > q.abs_error + 2.2e-19L * exact) ++dishonest;
      if (q.abs_error > 0.0L) worst = std::fmax(worst, err / q.abs_error);
    }
    const std::string tag = "3000 random truncated powers (x-c)_+^p, p = 0..6, orders 6 and 12, rel_tol " +
                            gt::Sci(rel_tol);
    gt::Check(dishonest == 0, tag + ": actual error <= reported estimate in every case",
              std::to_string(converged) + " of " + std::to_string(cases) + " converged, " +
                  std::to_string(dishonest) + " with an understated error");
    gt::Check(beyond_tolerance == 0, tag + ": every converged result is within the tolerance");
    gt::CheckLE(tag + ": worst actual error / reported estimate", worst, 1.0L,
                "random kinks and jumps: actual error / reported estimate");
  }
}

/// A failed integral must carry status != kConverged, value NaN and must
/// make ValueOrThrow throw kConvergenceFailure.
void ExpectFailure(const std::string& name, const ref::QuadratureResult& q,
                   ref::QuadratureStatus expected) {
  bool threw = false;
  try {
    (void)ref::ValueOrThrow(q, "test");
  } catch (const ref::ReferenceError& e) {
    threw = e.kind() == ref::ErrorKind::kConvergenceFailure;
  }
  gt::Check(q.status == expected && !q.converged() && std::isnan(q.value) && threw, name,
            std::string("status ") + ref::ToString(q.status) + " (expected " +
                ref::ToString(expected) + "), value " + gt::Full(q.value) + ", best estimate " +
                gt::Full(q.estimate) + " +/- " + gt::Sci(q.abs_error) + ", " +
                std::to_string(q.evaluations) + " evaluations");
}

void TestFailureReporting() {
  ref::QuadratureControl c;  // default rel_tol 1e-15
  ref::QuadratureControl open = c;  // the limits themselves are not sampled
  open.sample_limits = false;

  // An integrand that is infinite at a limit: explicit failure by default.
  {
    const ref::QuadratureResult q =
        ref::Integrate1D([](long double x) { return 1.0L / std::sqrt(x); }, 0.0L, 1.0L, c);
    gt::Check(q.status == ref::QuadratureStatus::kNonFiniteIntegrand && std::isnan(q.value),
              "1/sqrt(x) on [0,1] with sample_limits (default): NON_FINITE_INTEGRAND");
  }

  // Non-integrable singularity: the estimate grows without bound.
  const ref::QuadratureResult inv_x =
      ref::Integrate1D([](long double x) { return 1.0L / x; }, 0.0L, 1.0L, open);
  gt::Check(!inv_x.converged() && std::isnan(inv_x.value) &&
                (inv_x.status == ref::QuadratureStatus::kMaxDepth ||
                 inv_x.status == ref::QuadratureStatus::kMaxEvaluations),
            "1/x on [0,1] is reported as a failure",
            std::string("status ") + ref::ToString(inv_x.status));

  // Integrable singularity at a tolerance the depth limit cannot deliver.
  ExpectFailure("1/sqrt(x) on [0,1] at 1e-15: MAX_DEPTH",
                ref::Integrate1D([](long double x) { return 1.0L / std::sqrt(x); }, 0.0L, 1.0L, open),
                ref::QuadratureStatus::kMaxDepth);

  // Jump at a non-dyadic point: failure at a tight tolerance ...
  const ref::Function1D step = [](long double x) { return x < 1.0L / 3.0L ? 1.0L : 3.0L; };
  ExpectFailure("step function at 1e-15: MAX_DEPTH", ref::Integrate1D(step, 0.0L, 1.0L, c),
                ref::QuadratureStatus::kMaxDepth);
  // ... and an honest answer at a loose one (exact integral 1/3 + 2 = 7/3).
  {
    ref::QuadratureControl loose;
    loose.rel_tol = 1.0e-9L;
    const ref::QuadratureResult q = ref::Integrate1D(step, 0.0L, 1.0L, loose);
    const long double err = std::fabs(q.estimate - 7.0L / 3.0L);
    gt::Check(q.converged() && err <= q.abs_error && q.abs_error <= 1.0e-9L * 7.0L / 3.0L,
              "step function at 1e-9 converges with an honest estimate",
              "actual " + gt::Sci(err) + ", estimate " + gt::Sci(q.abs_error));
  }

  // Evaluation budget.
  {
    ref::QuadratureControl small = c;
    small.max_evaluations = 200;
    ExpectFailure("cos(1000x) with 200 evaluations: MAX_EVALUATIONS",
                  ref::Integrate1D([](long double x) { return std::cos(1000.0L * x); }, 0.0L, 10.0L,
                                   small),
                  ref::QuadratureStatus::kMaxEvaluations);
  }

  // Non-finite integrand values.
  {
    const ref::QuadratureResult q =
        ref::Integrate1D([](long double x) { return std::log(x - 0.5L); }, 0.0L, 1.0L, c);
    gt::Check(q.status == ref::QuadratureStatus::kNonFiniteIntegrand && std::isnan(q.value) &&
                  std::isnan(q.estimate) && std::isinf(q.abs_error),
              "log(x - 1/2) on [0,1]: NON_FINITE_INTEGRAND with NaN value and estimate");
  }

  // Tolerance below the rounding allowance: refused, but the best estimate is good.
  {
    ref::QuadratureControl impossible;
    impossible.rel_tol = 1.0e-20L;
    const ref::QuadratureResult q =
        ref::Integrate1D([](long double x) { return std::exp(x); }, 0.0L, 2.0L, impossible);
    ExpectFailure("exp at rel_tol 1e-20: ROUNDOFF_LIMITED", q,
                  ref::QuadratureStatus::kRoundoffLimited);
    gt::CheckLE("exp at rel_tol 1e-20: best estimate still accurate",
                gt::RelErr(q.estimate, std::expm1(2.0L)), 1.0e-17L);
  }

  // Exact zeros.
  {
    const ref::QuadratureResult q = ref::Integrate1D([](long double) { return 0.0L; }, 0.0L, 1.0L, c);
    gt::Check(q.converged() && q.value == 0.0L && q.abs_error == 0.0L,
              "identically zero integrand gives exactly 0 with zero error estimate");
    int calls = 0;
    const ref::QuadratureResult e = ref::Integrate1D(
        [&calls](long double) {
          ++calls;
          return 1.0L;
        },
        2.0L, 2.0L, c);
    gt::Check(e.converged() && e.value == 0.0L && calls == 0,
              "empty interval a == b gives exactly 0 without evaluating f");
  }

  // Invalid requests.
  const ref::Function1D one = [](long double) { return 1.0L; };
  GEOM_EXPECT_THROW(ref::Integrate1D(one, 1.0L, 0.0L, c), ref::ErrorKind::kInvalidInput,
                    "a > b refused");
  GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, std::nanl(""), c), ref::ErrorKind::kInvalidInput,
                    "NaN limit refused");
  GEOM_EXPECT_THROW(ref::Integrate1D(ref::Function1D(), 0.0L, 1.0L, c),
                    ref::ErrorKind::kInvalidInput, "empty callable refused");
  {
    ref::QuadratureControl bad = c;
    bad.order = 1;
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "order below the minimum refused");
    bad = c;
    bad.order = ref::kMaxAdaptiveOrder + 1;
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "order above the maximum refused");
    bad = c;
    bad.initial_panels = 0;
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "initial_panels = 0 refused");
    bad = c;
    bad.rel_tol = -1.0e-10L;
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "negative tolerance refused");
    bad = c;
    bad.abs_tol = std::nanl("");
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "NaN tolerance refused");
    bad = c;
    bad.max_evaluations = 10;  // below the 3 * (12 + 2) evaluations of the initial pass
    GEOM_EXPECT_THROW(ref::Integrate1D(one, 0.0L, 1.0L, bad), ref::ErrorKind::kInvalidInput,
                      "budget below the initial pass refused");
  }
}

}  // namespace

int main() {
  TestRules();
  TestKnownIntegrals();
  TestToleranceLadder();
  TestKinksAndJumps();
  TestFailureReporting();
  return gt::Finish("geometry.quadrature_engine");
}
