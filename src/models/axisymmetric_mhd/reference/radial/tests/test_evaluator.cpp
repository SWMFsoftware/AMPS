// test_evaluator.cpp -- point values and volume-weighted shell means of a
// stored response.
//
// Oracles:
//   * the interpolant has degree 5: polynomials of degree <= 5 are reproduced
//     at every radius, the ends of the grid included, and their shell means
//     (weight r^2 dr) equal the elementary integrals;
//   * on a smooth function the interpolation error falls as h^6;
//   * the exact closed-form sound-pulse response (three times continuously
//     differentiable, as the production responses are), sampled on a grid
//     with the production spacing: interpolated values and shell means are
//     compared with the exact function and with its shell means by composite
//     Gauss-Legendre quadrature.  Gate: 1e-6 of the response amplitude;
//   * additivity of the shell integral; refusals.
// The interpolation error of the two production responses themselves is
// measured by the production ladder (decimation of the fine response).

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/response.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"
#include "sound_pulse_closed_form.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;
using AMPS::MHD::Reference::ErrorKind;

namespace {

using Field = std::function<long double(long double r_m)>;

/// Gate for data that the interpolant must reproduce: the stored values are
/// binary64, and a six-point interpolation amplifies their rounding by at
/// most a few units.
constexpr long double kReproductionGate = 64.0L * DBL_EPSILON;

/// A consistent profile whose three response columns are the given fields.
radial::ResponseProfile MakeProfile(const radial::Parameters& q, int points, const Field& d_rho,
                                    const Field& d_v, const Field& d_p) {
  radial::ResponseProfile profile;
  profile.parameters = q;
  profile.number_of_points = points;
  profile.courant_number = radial::kProductionCourantNumber;
  const std::vector<long double> r = radial::GridPoints(q, points);
  for (const long double radius : r) {
    const radial::PrimitiveState e = radial::EquilibriumState(q, radius);
    profile.r_m.push_back(static_cast<double>(radius));
    profile.d_density_kg_per_m3.push_back(static_cast<double>(d_rho(radius)));
    profile.d_velocity_m_per_s.push_back(static_cast<double>(d_v(radius)));
    profile.d_pressure_pa.push_back(static_cast<double>(d_p(radius)));
    profile.equilibrium_density_kg_per_m3.push_back(static_cast<double>(e.density_kg_per_m3));
    profile.equilibrium_velocity_m_per_s.push_back(static_cast<double>(e.velocity_m_per_s));
    profile.equilibrium_pressure_pa.push_back(static_cast<double>(e.pressure_pa));
  }
  return profile;
}

/// Integral of x^m r^2 dr over [r_lo, r_hi] divided by the integral of r^2 dr,
/// with x = (r - r_min) / length: the exact shell mean of a monomial.
long double MonomialShellMean(int m, long double r_min, long double length, long double r_lo,
                              long double r_hi) {
  // r = r_min + length x, r^2 = r_min^2 + 2 r_min length x + length^2 x^2.
  const auto antiderivative = [&](long double x) {
    return length * (r_min * r_min * std::pow(x, m + 1) / (m + 1) +
                     2.0L * r_min * length * std::pow(x, m + 2) / (m + 2) +
                     length * length * std::pow(x, m + 3) / (m + 3));
  };
  const long double x_lo = (r_lo - r_min) / length, x_hi = (r_hi - r_min) / length;
  const long double volume = (r_hi - r_lo) * (r_hi * r_hi + r_hi * r_lo + r_lo * r_lo) / 3.0L;
  return (antiderivative(x_hi) - antiderivative(x_lo)) / volume;
}

void CheckPolynomials() {
  const radial::Parameters q = radial::StaticParameters();
  const long double r_min = q.r_min_m, r_max = q.r_max_m, length = r_max - r_min;
  const int points = 41;
  const long double h = length / (points - 1);
  for (int m = 0; m <= 5; ++m) {
    // Three different multiples of x^m in the three columns.
    const auto mono = [&](long double scale) {
      return [=](long double r) { return scale * std::pow((r - r_min) / length, m); };
    };
    const radial::ResponseEvaluator evaluator(
        MakeProfile(q, points, mono(1.0L), mono(-2.0L), mono(0.5L)));
    long double worst = 0.0L;
    for (int i = 0; i <= 4 * (points - 1); ++i) {
      const long double r =
          std::fmin(r_min + 0.25L * h * i + (i % 4 == 0 ? 0.0L : 0.013L * h), r_max);
      const radial::ResponseValue v = evaluator.PointValue(r);
      const long double exact = std::pow((r - r_min) / length, m);
      worst = std::fmax(worst, std::fabs(v.d_density_kg_per_m3 - exact));
      worst = std::fmax(worst, std::fabs(v.d_velocity_m_per_s + 2.0L * exact) / 2.0L);
      worst = std::fmax(worst, std::fabs(v.d_pressure_pa - 0.5L * exact) / 0.5L);
    }
    rt::CheckLE("x^" + std::to_string(m) + " is reproduced at every radius (41 points)", worst,
                kReproductionGate, "interpolation of polynomials of degree <= 5, abs err");

    // Shell means: inside one interval, across the shifted end stencils,
    // between grid points, over many intervals and over the whole domain.
    const long double shells[][2] = {{r_min + 3.2L * h, r_min + 3.7L * h},
                                     {r_min, r_min + 0.4L * h},
                                     {r_max - 1.3L * h, r_max},
                                     {r_min + 5.0L * h, r_min + 9.0L * h},
                                     {r_min + 0.31L * h, r_max - 7.77L * h},
                                     {r_min, r_max}};
    long double worst_mean = 0.0L;
    for (const auto& shell : shells) {
      const radial::ResponseValue mean = evaluator.CellMean(shell[0], shell[1]);
      const long double exact = MonomialShellMean(m, r_min, length, shell[0], shell[1]);
      worst_mean = std::fmax(worst_mean, std::fabs(mean.d_density_kg_per_m3 - exact));
      worst_mean = std::fmax(worst_mean, std::fabs(mean.d_velocity_m_per_s + 2.0L * exact) / 2.0L);
      worst_mean = std::fmax(worst_mean, std::fabs(mean.d_pressure_pa - 0.5L * exact) / 0.5L);
    }
    rt::CheckLE("shell means of x^" + std::to_string(m) + " equal the elementary integrals",
                worst_mean, kReproductionGate,
                "shell means of polynomials of degree <= 5, abs err");
  }
}

void CheckOrder() {
  const radial::Parameters q = radial::StaticParameters();
  const long double r_min = q.r_min_m, length = static_cast<long double>(q.r_max_m) - r_min;
  // exp(2.5 x): no derivative vanishes anywhere, so the leading error term
  // h^6 f''''''/720 is present at every point of every grid.
  const auto smooth = [&](long double r) { return std::exp(2.5L * (r - r_min) / length); };
  long double error[3];
  const int points[3] = {41, 81, 161};
  for (int level = 0; level < 3; ++level) {
    const radial::ResponseEvaluator evaluator(
        MakeProfile(q, points[level], smooth, smooth, smooth));
    const long double h = length / (points[level] - 1);
    error[level] = 0.0L;
    for (int i = 0; i < points[level] - 1; ++i) {
      for (const long double offset : {0.25L, 0.5L, 0.75L}) {
        const long double r = r_min + (i + offset) * h;
        error[level] = std::fmax(error[level],
                                 std::fabs(evaluator.PointValue(r).d_pressure_pa - smooth(r)));
      }
    }
  }
  for (int level = 1; level < 3; ++level) {
    rt::CheckBetween("interpolation order on a smooth function, " +
                         std::to_string(points[level - 1]) + " -> " +
                         std::to_string(points[level]) + " points (expected 6)",
                     std::log2(error[level - 1] / error[level]), 5.5L, 6.5L);
  }
  rt::Info("interpolation error of exp(2.5 x) on 161 points", rt::Sci(error[2]));
}

/// Interpolated values and shell means of the exact sound-pulse response on
/// a grid with the production spacing.
void CheckProductionSpacing(long double travel_half_widths) {
  const radial::Parameters q = radial::UniformParameters();
  const rt::SoundPulse exact = rt::ExactPulseOf(q);
  const long double t = travel_half_widths * exact.half_width_m / exact.SoundSpeed();
  const int points = rt::UniformPointsWithSpacingOf(radial::kProductionNumberOfPoints);
  const Field field[rt::kComponents] = {[&](long double r) { return exact.Density(r, t); },
                                        [&](long double r) { return exact.Velocity(r, t); },
                                        [&](long double r) { return exact.Pressure(r, t); }};
  const radial::ResponseProfile profile = MakeProfile(q, points, field[0], field[1], field[2]);
  const rt::Amplitudes amplitude = rt::MeasureAmplitudes(profile);
  const radial::ResponseEvaluator evaluator(profile);
  const long double h = evaluator.spacing_m();
  const std::string tag = "exact sound pulse after " + rt::Fix(travel_half_widths, 1) +
                          " w / c on " + std::to_string(points) + " points (spacing 0.01 R_sun)";

  // Point values between the grid points.
  long double worst[rt::kComponents] = {0.0L, 0.0L, 0.0L};
  for (int i = 0; i < points - 1; ++i) {
    for (const long double offset : {0.1L, 0.25L, 0.5L, 0.75L, 0.9L}) {
      const long double r = evaluator.r_min_m() + (i + offset) * h;
      const radial::ResponseValue v = evaluator.PointValue(r);
      const long double value[rt::kComponents] = {v.d_density_kg_per_m3, v.d_velocity_m_per_s,
                                                  v.d_pressure_pa};
      for (int j = 0; j < rt::kComponents; ++j) {
        worst[j] = std::fmax(worst[j], std::fabs(value[j] - field[j](r)) / amplitude.value[j]);
      }
    }
  }
  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(tag + ": interpolation error of " + rt::kComponentName[j] + " / amplitude",
                worst[j], rt::kInterpolationGate,
                std::string("interpolation error of the exact sound pulse at the production "
                            "spacing, ") +
                    rt::kComponentName[j]);
  }

  // Shell means over shells that are not aligned with the grid: 0.37 R_sun
  // wide (37 intervals) and a thin one of 0.3 intervals.  The exact mean is a
  // composite 8-point Gauss-Legendre quadrature with panels of h / 4.
  const rt::GaussLegendreRule rule = rt::MakeGaussLegendre(8);
  long double worst_mean[rt::kComponents] = {0.0L, 0.0L, 0.0L};
  const long double widths[] = {37.0L * h, 0.3L * h};
  for (const long double width : widths) {
    const int shells = width > h ? 200 : 2000;
    for (int s = 0; s < shells; ++s) {
      const long double lo =
          evaluator.r_min_m() +
          (evaluator.r_max_m() - evaluator.r_min_m() - width) * (s + 0.137L) / shells;
      const long double hi = lo + width;
      const radial::ResponseValue mean = evaluator.CellMean(lo, hi);
      const long double value[rt::kComponents] = {mean.d_density_kg_per_m3,
                                                  mean.d_velocity_m_per_s, mean.d_pressure_pa};
      const long double volume = (hi - lo) * (hi * hi + hi * lo + lo * lo) / 3.0L;
      const int panels = static_cast<int>(std::ceil(4.0L * width / h));
      for (int j = 0; j < rt::kComponents; ++j) {
        const long double exact_mean =
            rt::IntegratePanels([&](long double r) { return field[j](r) * r * r; }, lo, hi, panels,
                                rule) /
            volume;
        worst_mean[j] =
            std::fmax(worst_mean[j], std::fabs(value[j] - exact_mean) / amplitude.value[j]);
      }
    }
  }
  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(tag + ": error of the shell mean of " + rt::kComponentName[j] + " / amplitude",
                worst_mean[j], rt::kInterpolationGate,
                std::string("shell-mean error of the exact sound pulse at the production "
                            "spacing, ") +
                    rt::kComponentName[j]);
  }

  // Stored values are returned at the grid points.
  long double worst_node = 0.0L;
  for (std::size_t k = 0; k < profile.r_m.size(); k += 7) {
    const radial::ResponseValue v = evaluator.PointValue(profile.r_m[k]);
    worst_node = std::fmax(worst_node, std::fabs(v.d_pressure_pa - profile.d_pressure_pa[k]) /
                                           amplitude.value[2]);
    worst_node = std::fmax(worst_node, std::fabs(v.d_velocity_m_per_s -
                                                 profile.d_velocity_m_per_s[k]) /
                                           amplitude.value[1]);
  }
  rt::CheckLE(tag + ": stored values are returned at the grid points", worst_node,
              kReproductionGate);

  // Additivity: the integrals over two adjacent shells add up to the
  // integral over their union.
  const long double a = evaluator.r_min_m() + 1234.3L * h, b = a + 17.77L * h, c = b + 0.6L * h;
  const auto integral = [&](long double lo, long double hi) {
    return evaluator.CellMean(lo, hi).d_pressure_pa * (hi - lo) *
           (hi * hi + hi * lo + lo * lo) / 3.0L;
  };
  rt::CheckLE(tag + ": shell integrals are additive",
              std::fabs(integral(a, b) + integral(b, c) - integral(a, c)) /
                  (amplitude.value[2] * (c - a) * c * c),
              64.0L * LDBL_EPSILON);
}

void CheckRefusals() {
  const radial::Parameters q = radial::StaticParameters();
  const Field zero = [](long double) { return 0.0L; };
  const radial::ResponseProfile good = MakeProfile(q, 21, zero, zero, zero);
  const radial::ResponseEvaluator evaluator(good);
  const long double r_min = q.r_min_m, r_max = q.r_max_m;
  RADIAL_EXPECT_THROW(evaluator.PointValue(0.999L * r_min), ErrorKind::kInvalidInput,
                      "point below the domain is refused (no extrapolation)");
  RADIAL_EXPECT_THROW(evaluator.PointValue(1.001L * r_max), ErrorKind::kInvalidInput,
                      "point above the domain is refused (no extrapolation)");
  RADIAL_EXPECT_THROW(evaluator.PointValue(std::numeric_limits<long double>::quiet_NaN()),
                      ErrorKind::kInvalidInput, "NaN radius is refused");
  RADIAL_EXPECT_THROW(evaluator.CellMean(2.0L * r_min, 2.0L * r_min), ErrorKind::kInvalidInput,
                      "empty shell is refused");
  RADIAL_EXPECT_THROW(evaluator.CellMean(3.0L * r_min, 2.0L * r_min), ErrorKind::kInvalidInput,
                      "reversed shell is refused");
  RADIAL_EXPECT_THROW(evaluator.CellMean(0.5L * r_min, 2.0L * r_min), ErrorKind::kInvalidInput,
                      "shell reaching below the domain is refused");
  RADIAL_EXPECT_THROW(evaluator.CellMean(2.0L * r_min, 1.001L * r_max), ErrorKind::kInvalidInput,
                      "shell reaching above the domain is refused");
  rt::Check(evaluator.PointValue(r_min).d_pressure_pa == 0.0L &&
                evaluator.PointValue(r_max).d_pressure_pa == 0.0L &&
                evaluator.CellMean(r_min, r_max).d_pressure_pa == 0.0L,
            "the ends of the domain and the whole domain are accepted");

  radial::ResponseProfile bad = MakeProfile(q, 5, zero, zero, zero);
  RADIAL_EXPECT_THROW(radial::ResponseEvaluator{bad}, ErrorKind::kInvalidInput,
                      "profile with fewer than 6 points is refused");
  bad = good;
  bad.r_m[7] *= 1.0 + 1.0e-9;
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile whose radii are not the uniform grid is refused");
  bad = good;
  bad.equilibrium_pressure_pa[3] *= 1.0 + 1.0e-9;
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile whose equilibrium column is not the analytic one is refused");
  bad = good;
  bad.d_velocity_m_per_s[0] = std::numeric_limits<double>::infinity();
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile with a non-finite value is refused");
  bad = good;
  bad.d_pressure_pa.pop_back();
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile with a short column is refused");
  bad = good;
  bad.filter_strength = 0.01;
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile that claims a filter is refused");
  bad = good;
  bad.number_of_steps = 10;
  RADIAL_EXPECT_THROW(radial::ValidateResponseProfile(bad), ErrorKind::kInvalidInput,
                      "profile with steps but no final time is refused");

  // The norm of the refinement qualification.
  const std::vector<double> ones(good.r_m.size(), -1.0);
  const long double exact = (r_max * r_max * r_max - r_min * r_min * r_min) / 3.0L;
  // Trapezoidal rule for r^2: error = h^2 (r_max - r_min) / 6 exactly.
  const long double h = (r_max - r_min) / 20.0L;
  rt::CheckLE("VolumeWeightedL1 of -1 is the trapezoidal integral of r^2 dr",
              rt::RelErr(radial::VolumeWeightedL1(good.r_m, ones),
                         exact + h * h * (r_max - r_min) / 6.0L),
              8.0L * DBL_EPSILON);
  RADIAL_EXPECT_THROW(radial::VolumeWeightedL1(good.r_m, std::vector<double>(3, 1.0)),
                      ErrorKind::kInvalidInput,
                      "VolumeWeightedL1 refuses arrays of different length");
}

}  // namespace

int main() {
  CheckPolynomials();
  CheckOrder();
  // Two instants: overlapping pulses soon after the start, and the time of
  // the closed-form qualification.
  CheckProductionSpacing(0.5L);
  CheckProductionSpacing(static_cast<long double>(rt::kClosedFormTravelHalfWidths));
  CheckRefusals();
  return rt::Finish("amhd_reference.radial.evaluator");
}
