// test_cap_window.cpp -- the angular window W, the time profile S, the
// modulation g = W S, and their moments
//     M_n = integral of W^n sin(theta) dtheta over a band,
//     T_n = integral of S(t/T)^n dt over an interval,          n = 1..4.
//
// Oracles:
//   * point values: the literal formulas of the brief (cos^2 and sin^2 as
//     written), exact values at the breakpoints, series next to the edges;
//   * moments: the adaptive quadrature of the literal integrand with the
//     breakpoints theta_c, theta_e (0, T) as panel ends, on every band of
//     the four theta meshes, on bands that straddle the breakpoints, on a
//     band touching the pole, on intervals that straddle 0 and T;
//   * the three evaluations of a moment (guarded reference value, closed
//     form alone, Gauss rule alone) against the same quadrature: the closed
//     form alone is measured, with its cancellation, and reported where it
//     does not meet the gate;
//   * slivers at the outer edge of the window and at the ends of the pulse:
//     adaptive quadrature in the distance from the edge;
//   * elementary totals: T_n over the whole pulse is T C(2n, n)/4^n.

#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "adaptive_quadrature.hpp"
#include "amps_mhd_reference_solar/cap_driver.hpp"
#include "reference_model.hpp"
#include "solar_test_support.hpp"

namespace ref = AMPS::MHD::Reference;
namespace sol = AMPS::MHD::Reference::Solar;
namespace st = amhd_solar_test;

namespace {

const sol::CapDriverParameters kDriver;
const st::Model kModel;

/// Adaptive integral of the literal W^n sin(theta) over a band.
long double QuadWindow(int n, long double t1, long double t2, long double* worst_estimate) {
  const st::QuadratureResult r = st::Integrate(
      [n](long double theta) {
        return std::pow(kModel.Window(theta), static_cast<long double>(n)) * std::sin(theta);
      },
      t1, t2, {kModel.theta_c, kModel.theta_e});
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

/// Adaptive integral of the literal S(t/T)^n over a time interval.
long double QuadTime(int n, long double ta, long double tb, long double* worst_estimate) {
  const st::QuadratureResult r = st::Integrate(
      [n](long double t) {
        return std::pow(kModel.TimeProfile(t / kModel.duration), static_cast<long double>(n));
      },
      ta, tb, {0.0L, kModel.duration});
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

void TestPointFunctions() {
  const long double pi = st::kTestPi;
  st::Worst window, profile, modulation;
  for (int i = 0; i <= 4000; ++i) {
    const long double theta = pi * i / 4000.0L;
    window.Add(st::RelErr(sol::CapWindow(kDriver, theta), kModel.Window(theta)),
               "theta = " + st::Full(theta));
  }
  for (int i = -1000; i <= 5000; ++i) {
    const long double y = i / 4000.0L;
    const long double t = y * kModel.duration;
    profile.Add(st::RelErr(sol::CapTimeProfilePhase(y), kModel.TimeProfile(y)),
                "y = " + st::Full(y));
    profile.Add(st::RelErr(sol::CapTimeProfile(kDriver, t), kModel.TimeProfile(t / kModel.duration)),
                "t = " + st::Full(t));
  }
  st::Random random(9ULL);
  for (int i = 0; i < 2000; ++i) {
    const long double theta = random.Uniform(0.0L, 1.0L);
    const long double t = random.Uniform(-0.2L, 1.2L) * kModel.duration;
    modulation.Add(st::RelErr(sol::CapModulation(kDriver, theta, t), kModel.Modulation(theta, t)),
                   "trial " + std::to_string(i));
  }
  const char* metric = "window and time profile, point values";
  st::CheckLE("W(theta) at 4001 colatitudes (" + window.where + ")", window.value, st::kGate,
              metric);
  st::CheckLE("S(y) and S(t/T) at 6001 phases (" + profile.where + ")", profile.value, st::kGate,
              metric);
  st::CheckLE("g(theta, t) at 2000 random points", modulation.value, st::kGate, metric);

  // Exact values at the breakpoints and outside.
  const long double tc = kDriver.theta_core_rad, te = kDriver.theta_edge_rad;
  const long double duration = kDriver.duration_s;
  st::Check(sol::CapWindow(kDriver, 0.0L) == 1.0L && sol::CapWindow(kDriver, tc) == 1.0L &&
                sol::CapWindow(kDriver, te) == 0.0L && sol::CapWindow(kDriver, 1.0L) == 0.0L &&
                sol::CapWindow(kDriver, 3.141592653589793L) == 0.0L,
            "W is exactly 1 up to theta_c and exactly 0 from theta_e");
  st::Check(sol::CapTimeProfile(kDriver, 0.0L) == 0.0L &&
                sol::CapTimeProfile(kDriver, duration) == 0.0L &&
                sol::CapTimeProfile(kDriver, -1.0L) == 0.0L &&
                sol::CapTimeProfile(kDriver, 2.0L * duration) == 0.0L &&
                sol::CapTimeProfilePhase(0.0L) == 0.0L && sol::CapTimeProfilePhase(1.0L) == 0.0L,
            "S is exactly 0 at the ends of the pulse and outside");
  st::Check(sol::CapTimeProfile(kDriver, 0.5L * duration) == 1.0L &&
                sol::CapTimeProfilePhase(0.5L) == 1.0L &&
                sol::CapModulation(kDriver, 0.1L, 0.5L * duration) == 1.0L,
            "S(1/2) = 1 and g = 1 at the centre of the cap at mid-pulse");
  // The middle of the taper: W = cos^2(pi/4) = 1/2.
  st::CheckLE("W at the middle of the taper = 1/2",
              st::RelErr(sol::CapWindow(kDriver, 0.5L * (tc + te)), 0.5L), st::kGate, metric);
  // Next to the outer edge W = sin^2[pi s/(2 Delta)], s = theta_e - theta,
  // and next to the end of the pulse S = sin^2[pi (T - t)/T]: series, with
  // the distance that the rounded argument actually has.
  const auto sin2 = [](long double x) {
    const long double sine = x * (1.0L - x * x / 6.0L * (1.0L - x * x / 20.0L));  // x <= 3e-3
    return sine * sine;
  };
  long double worst_edge = 0.0L;
  for (long double fraction : {1.0e-3L, 1.0e-6L, 1.0e-9L, 1.0e-12L}) {
    const long double theta = te - fraction * (te - tc);
    worst_edge = std::fmax(worst_edge, st::RelErr(sol::CapWindow(kDriver, theta),
                                                  sin2(pi * (te - theta) / (2.0L * (te - tc)))));
    const long double t = duration - fraction * duration;
    worst_edge = std::fmax(worst_edge, st::RelErr(sol::CapTimeProfile(kDriver, t),
                                                  sin2(pi * (duration - t) / duration)));
    const long double early = fraction * duration;
    worst_edge = std::fmax(worst_edge,
                           st::RelErr(sol::CapTimeProfile(kDriver, early), sin2(pi * early / duration)));
  }
  st::CheckLE("W and S at distances 1e-3..1e-12 from their zeros (series of sin^2)", worst_edge,
              st::kGate, metric);
}

void TestWindowMomentsOnMeshes() {
  const long double eps = std::numeric_limits<long double>::epsilon();
  long double worst_estimate = 0.0L;
  st::Worst guarded[4], gauss[4], closed[4], closed_scaled, mean, refinement, additivity;
  int bands = 0, closed_used = 0, closed_fails = 0, taper_bands = 0;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    for (int n = 1; n <= 4; ++n) {
      st::CompensatedSum total;
      for (std::size_t j = 0; j + 1 < t.size(); ++j) {
        const long double t1 = t[j], t2 = t[j + 1];
        const auto label = [&] {
          return "n = " + std::to_string(n) + ", N = " + std::to_string(st::kThetaCells[mesh]) +
                 ", band " + std::to_string(j);
        };
        const long double reference = QuadWindow(n, t1, t2, &worst_estimate);
        const long double value = sol::WindowBandMoment(kDriver, n, t1, t2);
        const sol::ClosedFormValue cf = sol::WindowBandMomentClosedForm(kDriver, n, t1, t2);
        const long double g16 = sol::WindowBandMomentGauss(kDriver, n, t1, t2);
        total.Add(value);
        guarded[n - 1].AddLazy(st::RelErr(value, reference), label);
        gauss[n - 1].AddLazy(st::RelErr(g16, reference), label);
        const long double cf_error = st::RelErr(cf.value, reference);
        closed[n - 1].AddLazy(cf_error, label);
        if (reference != 0.0L) {
          // Error of the closed form in units of (epsilon * cancellation).
          closed_scaled.AddLazy(cf_error / (eps * cf.cancellation), label);
        }
        refinement.AddLazy(st::RelErr(sol::WindowBandMomentGauss(kDriver, n, t1, t2, 3), g16),
                           label);
        // Band mean against the ratio of two quadratures.
        const st::QuadratureResult measure =
            st::Integrate([](long double x) { return std::sin(x); }, t1, t2);
        mean.AddLazy(st::RelErr(sol::WindowBandMean(kDriver, n, t1, t2),
                                reference / measure.value),
                     label);
        ++bands;
        if (t2 > kModel.theta_c && t1 < kModel.theta_e) {
          ++taper_bands;
          if (cf.cancellation <= sol::kMaxClosedFormCancellation) ++closed_used;
          if (!(cf_error <= st::kGate)) ++closed_fails;
        }
      }
      additivity.Add(st::RelErr(total.Value(),
                                sol::WindowBandMoment(kDriver, n, t.front(), t.back())),
                     "n = " + std::to_string(n) + ", N = " + std::to_string(st::kThetaCells[mesh]));
    }
  }
  st::Note(std::to_string(bands) + " band moments on the four theta meshes; " +
           std::to_string(taper_bands) + " of them meet the taper, of which the closed form is "
           "used for " + std::to_string(closed_used) + " and the Gauss rule for " +
           std::to_string(taper_bands - closed_used));
  for (int n = 1; n <= 4; ++n) {
    const std::string name = "window moment M_" + std::to_string(n);
    st::CheckLE(name + ", every mesh band (" + guarded[n - 1].where + ")", guarded[n - 1].value,
                st::kGate, name + " (reference value)");
    st::CheckLE(name + ", Gauss rule alone, every mesh band (" + gauss[n - 1].where + ")",
                gauss[n - 1].value, st::kGate, name + " (Gauss rule alone)");
  }
  // The closed form alone: measured.  It is not required to meet the gate
  // where it cancels; what is required is that its error is explained by
  // its cancellation, which is what the guard relies on.
  for (int n = 1; n <= 4; ++n) {
    st::Note("closed form alone, M_" + std::to_string(n) + ": worst relative difference " +
             st::Sci(closed[n - 1].value) + " (" + closed[n - 1].where + ")" +
             (closed[n - 1].value <= st::kGate ? ", gate 1e-12 met" : ", gate 1e-12 NOT met"));
  }
  st::Note("closed form alone: gate 1e-12 not met on " + std::to_string(closed_fails) + " of " +
           std::to_string(taper_bands) + " band moments that meet the taper");
  st::CheckLE("closed form alone: error / (epsilon * cancellation), every mesh band (" +
                  closed_scaled.where + ")",
              closed_scaled.value, 64.0L, "window closed form, error in units of eps*cancellation");
  st::CheckLE("Gauss rule unchanged by 3 times more panels (" + refinement.where + ")",
              refinement.value, 1.0e-17L, "window moments, change under refinement");
  st::CheckLE("band means of W^n, every mesh band (" + mean.where + ")", mean.value, st::kGate,
              "window band means");
  st::CheckLE("sum over the bands = [0, pi/2] as one band (" + additivity.where + ")",
              additivity.value, st::kGate, "additivity, relative difference");
  st::CheckLE("quadrature error estimates of the mesh bands", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestSpecialBands() {
  const long double tc = kModel.theta_c, te = kModel.theta_e;
  const long double degree = st::kTestPi / 180.0L;
  struct Band {
    const char* name;
    long double t1, t2;
  };
  const Band bands[] = {
      {"touching the pole, inside the core", 0.0L, 10.0L * degree},
      {"pole to theta_c", 0.0L, tc},
      {"straddling theta_c", 20.0L * degree, 30.0L * degree},
      {"thin, straddling theta_c", tc - 1.0e-4L, tc + 1.0e-4L},
      {"the whole taper", tc, te},
      {"inside the taper", 30.0L * degree, 40.0L * degree},
      {"straddling theta_e", 40.0L * degree, 50.0L * degree},
      {"thin, straddling theta_e", te - 1.0e-4L, te + 1.0e-4L},
      {"straddling both breakpoints", 20.0L * degree, 50.0L * degree},
      {"pole to equator", 0.0L, 0.5L * st::kTestPi},
      {"the whole sphere", 0.0L, 3.141592653589793L},
      {"last tenth of the taper", te - 0.1L * (te - tc), te},
      {"first tenth of the taper", tc, tc + 0.1L * (te - tc)},
  };
  long double worst_estimate = 0.0L;
  st::Worst worst, gauss, mean;
  for (const Band& band : bands) {
    for (int n = 1; n <= 4; ++n) {
      const std::string label = std::string(band.name) + ", n = " + std::to_string(n);
      const long double reference = QuadWindow(n, band.t1, band.t2, &worst_estimate);
      worst.Add(st::RelErr(sol::WindowBandMoment(kDriver, n, band.t1, band.t2), reference), label);
      gauss.Add(st::RelErr(sol::WindowBandMomentGauss(kDriver, n, band.t1, band.t2), reference),
                label);
      const st::QuadratureResult measure =
          st::Integrate([](long double x) { return std::sin(x); }, band.t1, band.t2);
      mean.Add(st::RelErr(sol::WindowBandMean(kDriver, n, band.t1, band.t2),
                          reference / measure.value),
               label);
    }
  }
  st::CheckLE("bands at the pole and across the breakpoints, n = 1..4 (" + worst.where + ")",
              worst.value, st::kGate, "window moments, special bands");
  st::CheckLE("the same bands, Gauss rule alone (" + gauss.where + ")", gauss.value, st::kGate,
              "window moments, special bands");
  st::CheckLE("band means on the same bands (" + mean.where + ")", mean.value, st::kGate,
              "window band means");

  // Random bands anywhere in [0, pi].
  st::Random random(31ULL);
  st::Worst random_worst;
  for (int trial = 0; trial < 400; ++trial) {
    const long double t1 = random.Uniform(0.0L, 1.2L);
    const long double t2 = t1 + random.LogUniform(1.0e-5L, 1.5L);
    const int n = 1 + trial % 4;
    random_worst.Add(st::RelErr(sol::WindowBandMoment(kDriver, n, t1, t2),
                                QuadWindow(n, t1, t2, &worst_estimate)),
                     "trial " + std::to_string(trial));
  }
  st::CheckLE("400 random bands (" + random_worst.where + ")", random_worst.value, st::kGate,
              "window moments, special bands");

  // Slivers at the outer edge: [theta_e - sigma, theta_e + something].
  // Reference in the distance s from the edge, where
  // W = sin^2[pi s/(2 Delta)] and the literal cosine has lost its digits.
  st::Worst sliver;
  const long double lambda = st::kTestPi / (te - tc);
  for (long double sigma : {1.0e-2L, 1.0e-4L, 1.0e-6L, 1.0e-8L, 1.0e-10L}) {
    const long double t1 = te - sigma;      // rounded; the overlap is recomputed
    const long double overlap = te - t1;    // exact
    for (int n = 1; n <= 4; ++n) {
      const st::QuadratureResult q = st::Integrate(
          [&](long double s) {
            const long double w = std::sin(0.5L * lambda * s);
            return std::pow(w * w, static_cast<long double>(n)) * std::sin(te - s);
          },
          0.0L, overlap);
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      sliver.Add(st::RelErr(sol::WindowBandMoment(kDriver, n, t1, te + 0.1L), q.value),
                 "sigma = " + st::Sci(sigma) + ", n = " + std::to_string(n));
    }
  }
  st::CheckLE("bands overlapping the taper by 1e-2..1e-10 rad at theta_e (" + sliver.where + ")",
              sliver.value, st::kGate, "window moments, slivers at theta_e");
  st::CheckLE("quadrature error estimates of the special bands", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");

  // Exact values.
  bool exact = true;
  for (int n = 1; n <= 4; ++n) {
    if (sol::WindowBandMoment(kDriver, n, te, 1.2L) != 0.0L) exact = false;       // outside
    if (sol::WindowBandMoment(kDriver, n, 0.3L, 0.3L) != 0.0L) exact = false;     // zero width
    if (sol::WindowBandMean(kDriver, n, 0.2L, 0.2L) != 1.0L) exact = false;       // limit, core
    if (sol::WindowBandMean(kDriver, n, 1.0L, 1.0L) != 0.0L) exact = false;       // limit, outside
    if (sol::WindowBandMean(kDriver, n, 0.0L, 0.0L) != 1.0L) exact = false;       // on the pole
    if (sol::WindowBandMomentClosedForm(kDriver, n, te, 1.2L).cancellation != 1.0L) exact = false;
  }
  st::Check(exact, "bands outside the window and bands of zero width: exact values and limits");
  // Inside the core every moment is the band's cos difference.
  const long double core = sol::WindowBandMoment(kDriver, 3, 0.1L, 0.3L);
  st::CheckLE("inside the core M_n = cos(theta_min) - cos(theta_max)",
              st::RelErr(core, std::cos(0.1L) - std::cos(0.3L)), st::kGate,
              "window moments, special bands");
  st::CheckLE("support measure = integral of sin over theta < theta_e",
              st::RelErr(sol::WindowSupportBandMeasure(kDriver, 0.5L, 1.2L),
                         std::cos(0.5L) - std::cos(te)),
              st::kGate, "window moments, special bands");
  st::Check(sol::WindowSupportBandMeasure(kDriver, te, 1.2L) == 0.0L &&
                sol::WindowSupportBandMeasure(kDriver, 0.2L, 0.2L) == 0.0L,
            "support measure is exactly 0 outside the window");
  // Ordering: 0 <= W <= 1, so M_4 <= M_3 <= M_2 <= M_1 <= measure.
  const long double m1 = sol::WindowBandMoment(kDriver, 1, 0.3L, 0.9L);
  const long double m2 = sol::WindowBandMoment(kDriver, 2, 0.3L, 0.9L);
  const long double m3 = sol::WindowBandMoment(kDriver, 3, 0.3L, 0.9L);
  const long double m4 = sol::WindowBandMoment(kDriver, 4, 0.3L, 0.9L);
  st::Check(m4 < m3 && m3 < m2 && m2 < m1 && m1 < std::cos(0.3L) - std::cos(0.9L),
            "M_4 < M_3 < M_2 < M_1 < band measure");
}

void TestOtherWindows() {
  // Other window parameters: a taper that starts on the pole, a narrow
  // taper, a taper that ends on the south pole, and the resonant width
  // Delta = pi (the harmonic k = 1 has frequency 1, the sinc form covers it).
  struct Window {
    const char* name;
    double theta_c, theta_e;
  };
  const Window windows[] = {{"taper from the pole", 0.0, 0.6},
                            {"narrow taper", 1.0, 1.001},
                            {"taper to the south pole", 2.0, 3.141592653589793},
                            {"Delta = pi", 0.0, 3.141592653589793},
                            {"Delta = pi/2", 0.5, 0.5 + 1.5707963267948966}};
  st::Random random(64ULL);
  long double worst_estimate = 0.0L;
  st::Worst worst, gauss;
  for (const Window& window : windows) {
    sol::CapDriverParameters driver;
    driver.theta_core_rad = window.theta_c;
    driver.theta_edge_rad = window.theta_e;
    const long double tc = driver.theta_core_rad, te = driver.theta_edge_rad;
    for (int trial = 0; trial < 40; ++trial) {
      long double t1 = random.Uniform(0.0L, 3.0L), t2 = random.Uniform(0.0L, 3.14L);
      if (t1 > t2) std::swap(t1, t2);
      if (trial == 0) {
        t1 = tc;
        t2 = te;
      }
      const int n = 1 + trial % 4;
      const st::QuadratureResult q = st::Integrate(
          [&](long double theta) {
            long double w = 1.0L;
            if (theta >= te) {
              w = 0.0L;
            } else if (theta > tc) {
              const long double c = std::cos(st::kTestPi * (theta - tc) / (2.0L * (te - tc)));
              w = c * c;
            }
            return std::pow(w, static_cast<long double>(n)) * std::sin(theta);
          },
          t1, t2, {tc, te});
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      const std::string label = std::string(window.name) + ", trial " + std::to_string(trial);
      worst.Add(st::RelErr(sol::WindowBandMoment(driver, n, t1, t2), q.value), label);
      gauss.Add(st::RelErr(sol::WindowBandMomentGauss(driver, n, t1, t2), q.value), label);
    }
  }
  st::CheckLE("other windows, 200 bands (" + worst.where + ")", worst.value, st::kGate,
              "window moments, other parameters");
  st::CheckLE("other windows, Gauss rule alone (" + gauss.where + ")", gauss.value, st::kGate,
              "window moments, other parameters");
  st::CheckLE("quadrature error estimates of the other windows", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestTimeMoments() {
  const long double eps = std::numeric_limits<long double>::epsilon();
  const long double duration = kModel.duration;
  long double worst_estimate = 0.0L;
  st::Worst guarded[4], gauss[4], closed[4], closed_scaled, refinement;
  int intervals = 0, closed_used = 0, closed_fails = 0;
  const auto run = [&](long double ta, long double tb, const std::string& name) {
    for (int n = 1; n <= 4; ++n) {
      const std::string label = name + ", n = " + std::to_string(n);
      const long double reference = QuadTime(n, ta, tb, &worst_estimate);
      const long double value = sol::TimeProfileMoment(kDriver, n, ta, tb);
      const sol::ClosedFormValue cf = sol::TimeProfileMomentClosedForm(kDriver, n, ta, tb);
      const long double g16 = sol::TimeProfileMomentGauss(kDriver, n, ta, tb);
      guarded[n - 1].Add(st::RelErr(value, reference), label);
      gauss[n - 1].Add(st::RelErr(g16, reference), label);
      const long double cf_error = st::RelErr(cf.value, reference);
      closed[n - 1].Add(cf_error, label);
      if (reference != 0.0L) closed_scaled.Add(cf_error / (eps * cf.cancellation), label);
      refinement.Add(st::RelErr(sol::TimeProfileMomentGauss(kDriver, n, ta, tb, 3), g16), label);
      ++intervals;
      if (reference != 0.0L) {
        if (cf.cancellation <= sol::kMaxClosedFormCancellation) ++closed_used;
        if (!(cf_error <= st::kGate)) ++closed_fails;
      }
    }
  };
  // Steps of a uniform partition of [-T/4, 5T/4] whose ends do not fall on
  // 0 or T (97 and 250 steps), and the cumulative intervals [0, t].
  for (int steps : {97, 250}) {
    for (int i = 0; i < steps; ++i) {
      const long double ta = duration * (-0.25L + 1.5L * i / steps);
      const long double tb = duration * (-0.25L + 1.5L * (i + 1) / steps);
      run(ta, tb, "step " + std::to_string(i) + " of " + std::to_string(steps));
    }
  }
  for (int i = 1; i <= 80; ++i) {
    run(0.0L, duration * i / 64.0L, "[0, " + std::to_string(i) + " T/64]");
  }
  // Intervals that straddle 0, T or both, and intervals outside.
  run(-0.5L * duration, 0.3L * duration, "[-T/2, 0.3 T]");
  run(0.7L * duration, 1.5L * duration, "[0.7 T, 1.5 T]");
  run(-duration, 2.0L * duration, "[-T, 2 T]");
  run(0.0L, duration, "[0, T]");
  run(-2.0L * duration, -duration, "[-2 T, -T]");
  run(1.5L * duration, 3.0L * duration, "[1.5 T, 3 T]");
  run(0.0L, 1.0L, "[0, 1 s]");
  run(duration - 1.0L, duration + 5.0L, "[T - 1 s, T + 5 s]");
  st::Random random(12ULL);
  for (int trial = 0; trial < 200; ++trial) {
    long double ta = random.Uniform(-0.3L, 1.3L) * duration;
    long double tb = random.Uniform(-0.3L, 1.3L) * duration;
    if (ta > tb) std::swap(ta, tb);
    run(ta, tb, "random " + std::to_string(trial));
  }
  st::Note(std::to_string(intervals) + " time moments; of those that are not zero the closed "
           "form is used for " + std::to_string(closed_used));
  for (int n = 1; n <= 4; ++n) {
    const std::string name = "time moment T_" + std::to_string(n);
    st::CheckLE(name + " (" + guarded[n - 1].where + ")", guarded[n - 1].value, st::kGate,
                name + " (reference value)");
    st::CheckLE(name + ", Gauss rule alone (" + gauss[n - 1].where + ")", gauss[n - 1].value,
                st::kGate, name + " (Gauss rule alone)");
  }
  for (int n = 1; n <= 4; ++n) {
    st::Note("closed form alone, T_" + std::to_string(n) + ": worst relative difference " +
             st::Sci(closed[n - 1].value) + " (" + closed[n - 1].where + ")" +
             (closed[n - 1].value <= st::kGate ? ", gate 1e-12 met" : ", gate 1e-12 NOT met"));
  }
  st::Note("closed form alone: gate 1e-12 not met on " + std::to_string(closed_fails) +
           " of the time moments");
  st::CheckLE("closed form alone: error / (epsilon * cancellation) (" + closed_scaled.where + ")",
              closed_scaled.value, 64.0L, "time closed form, error in units of eps*cancellation");
  st::CheckLE("Gauss rule unchanged by 3 times more panels (" + refinement.where + ")",
              refinement.value, 1.0e-17L, "time moments, change under refinement");

  // Slivers at the start and at the end of the pulse, in the phase measured
  // from the nearer end.
  st::Worst sliver;
  for (long double fraction : {1.0e-2L, 1.0e-4L, 1.0e-6L, 1.0e-8L, 1.0e-10L}) {
    const long double tau = fraction * duration;        // overlap at the start
    const long double late = duration - tau;            // rounded
    const long double overlap = duration - late;        // exact overlap at the end
    for (int n = 1; n <= 4; ++n) {
      const auto integrand = [n, duration](long double t) {
        const long double s = std::sin(st::kTestPi * t / duration);
        return std::pow(s * s, static_cast<long double>(n));
      };
      const st::QuadratureResult q_start = st::Integrate(integrand, 0.0L, tau);
      const st::QuadratureResult q_end = st::Integrate(integrand, 0.0L, overlap);
      if (!q_start.converged || !q_end.converged) worst_estimate = HUGE_VALL;
      worst_estimate =
          std::fmax(worst_estimate, std::fmax(q_start.RelError(), q_end.RelError()));
      const std::string label = "fraction " + st::Sci(fraction) + ", n = " + std::to_string(n);
      sliver.Add(st::RelErr(sol::TimeProfileMoment(kDriver, n, -5.0L, tau), q_start.value), label);
      sliver.Add(st::RelErr(sol::TimeProfileMoment(kDriver, n, late, duration + 7.0L),
                            q_end.value),
                 label);
    }
  }
  st::CheckLE("intervals overlapping the pulse by 1e-2..1e-10 T at its ends (" + sliver.where +
                  ")",
              sliver.value, st::kGate, "time moments, slivers at the ends of the pulse");
  st::CheckLE("quadrature error estimates of the time moments", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");

  // Elementary totals: integral of sin^(2n)(pi y) over [0, 1] = C(2n, n)/4^n.
  const long double totals[4] = {0.5L, 0.375L, 0.3125L, 35.0L / 128.0L};
  long double worst_total = 0.0L;
  bool exact = true;
  for (int n = 1; n <= 4; ++n) {
    worst_total =
        std::fmax(worst_total, st::RelErr(sol::TimeProfileMoment(kDriver, n, 0.0L, duration),
                                          totals[n - 1] * duration));
    worst_total = std::fmax(
        worst_total, st::RelErr(sol::TimeProfileMoment(kDriver, n, -duration, 3.0L * duration),
                                totals[n - 1] * duration));
    if (sol::TimeProfileMoment(kDriver, n, -5.0L, 0.0L) != 0.0L) exact = false;
    if (sol::TimeProfileMoment(kDriver, n, duration, duration + 9.0L) != 0.0L) exact = false;
    if (sol::TimeProfileMoment(kDriver, n, 100.0L, 100.0L) != 0.0L) exact = false;
  }
  st::CheckLE("whole pulse: T_n = T C(2n, n)/4^n", worst_total, st::kGate,
              "time moments, elementary totals");
  st::Check(exact, "intervals outside the pulse and of zero length give exactly 0");
  st::Check(sol::TimeProfileSupportDuration(kDriver, -10.0L, 100.0L) == 100.0L &&
                sol::TimeProfileSupportDuration(kDriver, 3000.0L, 9000.0L) == 600.0L &&
                sol::TimeProfileSupportDuration(kDriver, 4000.0L, 9000.0L) == 0.0L,
            "support duration is the length of the interval inside [0, T]");
}

void TestRefusals() {
  const auto kind = ref::ErrorKind::kInvalidInput;
  SOLAR_EXPECT_THROW(sol::WindowBandMoment(kDriver, 0, 0.1L, 0.2L), kind, "refuses n = 0");
  SOLAR_EXPECT_THROW(sol::WindowBandMoment(kDriver, 5, 0.1L, 0.2L), kind, "refuses n = 5");
  SOLAR_EXPECT_THROW(sol::TimeProfileMoment(kDriver, 7, 0.0L, 1.0L), kind,
                     "time moment refuses n = 7");
  SOLAR_EXPECT_THROW(sol::WindowBandMoment(kDriver, 1, 0.3L, 0.2L), kind,
                     "refuses theta_min > theta_max");
  SOLAR_EXPECT_THROW(sol::WindowBandMomentGauss(kDriver, 1, 0.1L, 3.3L), kind,
                     "refuses theta > pi");
  SOLAR_EXPECT_THROW(sol::WindowBandMean(kDriver, 2, -0.1L, 0.2L), kind, "refuses theta < 0");
  SOLAR_EXPECT_THROW(sol::CapWindow(kDriver, 4.0L), kind, "W refuses theta > pi");
  SOLAR_EXPECT_THROW(sol::TimeProfileMoment(kDriver, 1, 2.0L, 1.0L), kind, "refuses t_a > t_b");
  SOLAR_EXPECT_THROW(
      sol::TimeProfileMomentGauss(kDriver, 1, 0.0L, std::numeric_limits<long double>::infinity()),
      kind, "refuses an infinite time");
  SOLAR_EXPECT_THROW(sol::WindowBandMomentGauss(kDriver, 1, 0.1L, 0.7L, 0), kind,
                     "refuses refinement = 0");
  sol::CapDriverParameters bad = kDriver;
  bad.theta_edge_rad = bad.theta_core_rad;
  SOLAR_EXPECT_THROW(sol::CapWindow(bad, 0.2L), kind, "refuses theta_e = theta_c");
  bad = kDriver;
  bad.duration_s = 0.0;
  SOLAR_EXPECT_THROW(sol::CapTimeProfile(bad, 1.0L), kind, "refuses T = 0");
  bad = kDriver;
  bad.compression = -1.0;
  SOLAR_EXPECT_THROW(sol::ValidateDriver(bad), kind, "refuses G = -1");
  bad = kDriver;
  bad.theta_edge_rad = 3.5;
  SOLAR_EXPECT_THROW(sol::WindowBandMoment(bad, 1, 0.1L, 0.2L), kind, "refuses theta_e > pi");
}

}  // namespace

int main() {
  try {
    TestPointFunctions();
    TestWindowMomentsOnMeshes();
    TestSpecialBands();
    TestOtherWindows();
    TestTimeMoments();
    TestRefusals();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.cap_window");
}
