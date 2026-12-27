// test_leading_front.cpp -- LocateLeadingFront on manufactured profiles with
// known answers (Section 9.3 item 3 rule).
//
// "Known answer" for the piecewise-linear half-density rule: when the
// post-shock window is exactly linear and the jump sits at a face, the
// extrapolated post-shock density is exact, and the crossing is a closed-form
// linear interpolation between the two centres bracketing the jump.  For
// smooth (tanh) profiles the exact half level is known analytically
// (rho_amb + (rho_plateau - rho_amb)/2) and the residual error comes only from
// the exponentially small tail in the fit window; the tolerances below are
// derived from that tail.

#include <cmath>
#include <cstdio>
#include <vector>

#include "amps_mhd_reference/planar_jump.hpp"
#include "test_support.hpp"

namespace ref = AMPS::MHD::Reference;

namespace {

constexpr double kDx = 78125.0;  // 2e9 m / 25600, the coarsest reference cell [m]
constexpr std::size_t kCells = 200;

std::vector<double> UniformCentres(double x0) {
  std::vector<double> x(kCells);
  for (std::size_t i = 0; i < kCells; ++i) x[i] = x0 + (static_cast<double>(i) + 0.5) * kDx;
  return x;
}

// Crossing of level `level` by the piecewise-linear interpolant, scanning from
// the large-x end (independent, brute-force evaluation for the expected value).
double LinearCrossing(const std::vector<double>& x, const std::vector<double>& r,
                      double level) {
  for (std::size_t i = x.size() - 1; i > 0; --i) {
    if (r[i - 1] >= level && r[i] < level)
      return x[i - 1] + (r[i - 1] - level) / (r[i - 1] - r[i]) * (x[i] - x[i - 1]);
  }
  return std::nan("");
}

void TestSharpStep() {
  // rho = 2 for x < x_f, 1 for x > x_f; x_f is a face (between centres 119, 120).
  const std::vector<double> x = UniformCentres(1.0e8);
  std::vector<double> rho(kCells);
  for (std::size_t i = 0; i < kCells; ++i) rho[i] = i < 120 ? 2.0 : 1.0;
  const double x_f = 1.0e8 + 120.0 * kDx;
  const ref::LeadingFront f = ref::LocateLeadingFront(x, rho, 1.0);
  std::printf("sharp step: position-x_f = %.3e m, rho_post=%.17g, transition faces=%zu\n",
              f.position_m - x_f, f.rho_post_kg_m3, f.transition_faces);
  EXPECT_ABS(f.position_m, x_f, 1e-9 * kDx, "sharp step at face");
  EXPECT_REL(f.rho_post_kg_m3, 2.0, 1e-14, "sharp step rho_post");
  EXPECT_TRUE(f.transition_faces == 1, "sharp step: one transition face");
}

void TestStepWithLinearGradient(double g_per_cell, bool nonuniform) {
  // Ambient 1 ahead of the face x_f; behind it rho = 2.5 + g (x_f - x)/dx_b
  // where dx_b is the downstream cell width (uniform, or 1/2.15 of the
  // upstream width as in the Lagrangian reference after compression).
  const double rho_amb = 1.0, rho_p = 2.5;
  const std::size_t k = 120;  // first upstream cell
  const double dx_up = kDx, dx_dn = nonuniform ? kDx / 2.15 : kDx;
  std::vector<double> x(kCells), rho(kCells);
  const double x_f = 3.0e8;
  for (std::size_t i = 0; i < kCells; ++i) {
    if (i < k) {
      x[i] = x_f - (static_cast<double>(k - i) - 0.5) * dx_dn;
      rho[i] = rho_p + g_per_cell * (x_f - x[i]) / dx_dn;
    } else {
      x[i] = x_f + (static_cast<double>(i - k) + 0.5) * dx_up;
      rho[i] = rho_amb;
    }
  }
  const ref::LeadingFront f = ref::LocateLeadingFront(x, rho, rho_amb);
  // Jump position = midpoint of the steepest face centres.
  const double x_jump = 0.5 * (x[k - 1] + x[k]);
  const double rho_post = rho_p + g_per_cell * (x_f - x_jump) / dx_dn;
  const double half = rho_amb + 0.5 * (rho_post - rho_amb);
  const double expected = x[k - 1] + (rho[k - 1] - half) / (rho[k - 1] - rho[k]) * (x[k] - x[k - 1]);
  std::printf("step+gradient g=%+.3f/cell %s: position=%.17g expected=%.17g (x_f=%.17g)\n",
              g_per_cell, nonuniform ? "nonuniform" : "uniform", f.position_m, expected, x_f);
  // Exact data on an exact line: only least-squares rounding (~1e-15) enters.
  EXPECT_ABS(f.position_m, expected, 1e-9 * dx_dn, "step + linear post-shock gradient");
  EXPECT_REL(f.rho_post_kg_m3, rho_post, 1e-13, "extrapolated post-shock density");
  EXPECT_TRUE(f.window_max_deviation_fraction < 1e-12, "window is exactly linear");
  // Sanity bound relative to the true face: the piecewise-linear crossing of
  // a face-aligned step lies halfway between the two bracketing centres, i.e.
  // (dx_up - dx_dn)/4 ahead of the face on a non-uniform mesh, and the
  // post-shock gradient moves it by less than |g| cells of the upstream width.
  EXPECT_TRUE(std::fabs(f.position_m - x_f) <=
                  0.25 * std::fabs(dx_up - dx_dn) + std::fabs(g_per_cell) * dx_up,
              "position within (dx_up - dx_dn)/4 + |g| dx of the face");
}

void TestTanh(double width_cells, double offset_cells, const ref::FrontLocatorOptions& opt,
              double tol_cells, const char* label) {
  // rho = 1 + (1 - tanh((x - x0)/w))/2: plateau 2 behind, ambient 1 ahead,
  // exact half level 1.5 at x0.
  const std::vector<double> x = UniformCentres(0.0);
  const double x0 = 120.0 * kDx + offset_cells * kDx;
  const double w = width_cells * kDx;
  std::vector<double> rho(kCells);
  for (std::size_t i = 0; i < kCells; ++i) rho[i] = 1.0 + 0.5 * (1.0 - std::tanh((x[i] - x0) / w));
  const ref::LeadingFront f = ref::LocateLeadingFront(x, rho, 1.0, opt);
  // Expected: the same piecewise-linear rule with the EXACT plateau (2.0).
  const double expected = LinearCrossing(x, rho, 1.5);
  std::printf("%s: position-expected = %+.3e cells (position-x0 = %+.3e cells), rho_post-2 = %.2e,"
              " transition faces=%zu, window %zu..%zu\n",
              label, (f.position_m - expected) / kDx, (f.position_m - x0) / kDx,
              f.rho_post_kg_m3 - 2.0, f.transition_faces, f.window_last_cell,
              f.window_first_cell);
  EXPECT_ABS(f.position_m, expected, tol_cells * kDx, label);
}

void TestRefusals() {
  const std::vector<double> x = UniformCentres(0.0);
  // No front: ambient with 1e-3 relative noise (below the 5 % threshold).
  {
    std::vector<double> rho(kCells);
    for (std::size_t i = 0; i < kCells; ++i) rho[i] = 1.0 + 1e-3 * std::sin(0.7 * static_cast<double>(i));
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kNoFront,
                      "uniform ambient");
  }
  // Double (split) front: two comparable steep faces separated by a shallow one.
  {
    std::vector<double> rho(kCells, 1.0);
    for (std::size_t i = 0; i < kCells; ++i) {
      if (i <= 117) rho[i] = 2.0;
      else if (i == 118) rho[i] = 1.5;
      else if (i == 119) rho[i] = 1.45;
    }
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kAmbiguousFront,
                      "split front");
  }
  // Weak precursor plateau (6 %) ahead of the main shock.
  {
    std::vector<double> rho(kCells, 1.0);
    for (std::size_t i = 0; i < kCells; ++i) {
      if (i < 100) rho[i] = 2.5;
      else if (i < 130) rho[i] = 1.06;
    }
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kAmbiguousFront,
                      "weak precursor");
  }
  // Second step inside the fit window.
  {
    std::vector<double> rho(kCells, 1.0);
    for (std::size_t i = 0; i < kCells; ++i) {
      if (i < 116) rho[i] = 3.0;
      else if (i < 120) rho[i] = 2.0;
    }
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kAmbiguousFront,
                      "second step in window");
  }
  // Front too close to the small-x end: no room for gap + window.
  {
    std::vector<double> rho(kCells, 1.0);
    for (std::size_t i = 0; i < 4; ++i) rho[i] = 2.0;
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kInsufficientSupport,
                      "no post-shock support");
  }
  // Compression touching the large-x end: no ambient ahead.
  {
    std::vector<double> rho(kCells, 2.0);
    rho[kCells - 1] = 1.0;
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kInsufficientSupport,
                      "no ambient support ahead");
  }
  // Invalid inputs.
  {
    std::vector<double> rho(kCells, 1.0);
    std::vector<double> xb = x;
    xb[50] = xb[49];
    EXPECT_THROW_KIND(ref::LocateLeadingFront(xb, rho, 1.0), ref::ErrorKind::kInvalidInput,
                      "non-increasing x");
    rho.pop_back();
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho, 1.0), ref::ErrorKind::kInvalidInput,
                      "size mismatch");
    std::vector<double> rho2(kCells, 1.0);
    rho2[3] = -1.0;
    EXPECT_THROW_KIND(ref::LocateLeadingFront(x, rho2, 1.0), ref::ErrorKind::kInvalidInput,
                      "negative density");
  }
}

}  // namespace

int main() {
  TestSharpStep();
  TestStepWithLinearGradient(+0.01, false);
  TestStepWithLinearGradient(-0.01, false);
  TestStepWithLinearGradient(+0.01, true);
  TestStepWithLinearGradient(-0.02, true);

  const ref::FrontLocatorOptions defaults;
  // Candidate-like 2-4 cell shock (w = 1 cell) with default options.  The
  // transition ends ~1.8 w behind x0, so the nearest window cell lies ~2.5
  // cells behind x0, where the tanh tail 2 - rho = (1 + tanh(-2.5))/2 = 6.7e-3.
  // The fitted line through the decaying tail extrapolates to a plateau low by
  // at most ~that amount, lowering the half level by <= 3.4e-3; the
  // interpolant slope at the crossing is tanh(0.5) = 0.46 per cell, so the
  // crossing moves by <= 7.3e-3 cells.  Tolerance 0.01 cell.
  TestTanh(1.0, 0.0, defaults, 1e-2, "tanh w=1 cell, x0 at face, defaults");
  TestTanh(1.0, 0.3, defaults, 1e-2, "tanh w=1 cell, x0 offset 0.3, defaults");
  TestTanh(0.5, 0.5, defaults, 1e-2, "tanh w=0.5 cell, x0 at centre, defaults");
  // Well-resolved profile (w = 4 cells): with plateau_fraction 1e-4 the
  // transition extends to |x - x0| >= w acosh(100) ~ 5.3 w = 21 cells, where
  // the tail is ~ 2 e^{-10.6} ~ 5e-5; the shift is < 3 * 5e-5 / (0.5/w) cells
  // = 1.2e-3 cells.  Tolerance 0.005 cell.
  ref::FrontLocatorOptions wide;
  wide.plateau_fraction = 1e-4;
  wide.ambiguity_fraction = 0.5;
  TestTanh(4.0, 0.0, wide, 5e-3, "tanh w=4 cells, x0 at face, plateau 1e-4");
  TestTanh(4.0, 0.37, wide, 5e-3, "tanh w=4 cells, x0 offset 0.37, plateau 1e-4");
  TestRefusals();
  return amhd_reference_test::Finish("test_leading_front");
}
