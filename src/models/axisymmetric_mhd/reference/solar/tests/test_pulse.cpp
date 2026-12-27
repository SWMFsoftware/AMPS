// test_pulse.cpp -- integrals of the pressure pulse
//     dp(r) = eps p_q(r) cos^4[pi (r - r_c)/(2 w)],  |r - r_c| < w,
// over ring cells, and the injected energy integral of dp dV / (gamma - 1)
// per cell and over the whole domain, for the pulse on the wind and for the
// pulse on the static atmosphere.
//
// Oracles:
//   * every radial cell of the four meshes and every ring cell of the four
//     mesh pairs: the library against the adaptive quadrature of the literal
//     integrand of the brief (cos^4 as written), with the edges and the
//     centre of the support as breakpoints;
//   * the pulse on the wind has a closed form with the sine and cosine
//     integrals (reference_model.hpp); it is compared over the whole support
//     (no cancellation) and cell by cell (where it cancels: reported);
//   * cells that overlap the support by a sliver, down to 1e-10 of the half
//     width: adaptive quadrature in the distance from the edge;
//   * additivity over the cells of a mesh; other pulse parameters; refusals.

#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "adaptive_quadrature.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "reference_model.hpp"
#include "solar_test_support.hpp"

namespace ref = AMPS::MHD::Reference;
namespace sol = AMPS::MHD::Reference::Solar;
namespace st = amhd_solar_test;

namespace {

const sol::SolarParameters kParams;
const st::Model kModel;

const sol::Equilibrium kEquilibria[2] = {sol::Equilibrium::kWind, sol::Equilibrium::kStatic};
const char* const kName[2] = {"wind", "static"};

sol::PulseParameters Pulse(int which) {
  return which == 0 ? sol::WindPulse(kParams) : sol::StaticPulse(kParams);
}

/// Literal equilibrium pressure of the brief.
long double LiteralPressure(int which, long double r) {
  return which == 0 ? kModel.WindP(r) : kModel.StaticP(r);
}

/// Literal dp(r) r^2 for arbitrary pulse parameters, cos^4 as written.
long double LiteralIntegrand(int which, long double eps, long double rc, long double w,
                             long double r) {
  if (!(std::fabs(r - rc) < w)) return 0.0L;
  return eps * LiteralPressure(which, r) *
         std::pow(std::cos(st::kTestPi * (r - rc) / (2.0L * w)), 4.0L) * r * r;
}

/// Adaptive integral of the literal dp r^2 over [a, b] for the default
/// pulse of equilibrium `which`; a failure makes *worst_estimate infinite.
long double Quad(int which, long double a, long double b, long double* worst_estimate) {
  const long double rc = which == 0 ? kModel.rc_wind : kModel.rc_static;
  const long double w = kModel.w, eps = kModel.eps;
  const st::QuadratureResult r = st::Integrate(
      [=](long double x) { return LiteralIntegrand(which, eps, rc, w, x); }, a, b,
      {rc - w, rc, rc + w});
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

void TestRadialCells() {
  long double worst_estimate = 0.0L;
  st::Worst worst[2], refinement;
  long inside[2] = {0, 0};
  long double smallest_overlap = 1.0L;
  std::string smallest_where = "-";
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    for (int which = 0; which < 2; ++which) {
      const sol::PulseParameters pulse = Pulse(which);
      const long double lo = static_cast<long double>(pulse.center_m) - pulse.half_width_m;
      const long double hi = static_cast<long double>(pulse.center_m) + pulse.half_width_m;
      for (std::size_t i = 0; i + 1 < r.size(); ++i) {
        const long double a = r[i], b = r[i + 1];
        const auto label = [&] {
          return std::string(kName[which]) + ", N = " + std::to_string(st::kRadialCells[mesh]) +
                 ", cell " + std::to_string(i);
        };
        const long double library =
            sol::PulseRadialIntegral(kParams, pulse, kEquilibria[which], a, b);
        worst[which].AddLazy(st::RelErr(library, Quad(which, a, b, &worst_estimate)), label);
        if (library != 0.0L) {
          ++inside[which];
          for (int factor : {2, 5}) {
            refinement.AddLazy(
                st::RelErr(sol::PulseRadialIntegral(kParams, pulse, kEquilibria[which], a, b,
                                                    factor),
                           library),
                label);
          }
        }
        // Cells cut by an edge of the support: the part inside, as a
        // fraction of the cell.
        for (long double edge : {lo, hi}) {
          if (a < edge && edge < b) {
            const long double overlap = (edge == lo ? b - edge : edge - a) / (b - a);
            if (overlap < smallest_overlap) {
              smallest_overlap = overlap;
              smallest_where = label();
            }
          }
        }
      }
    }
  }
  st::Note(std::to_string(inside[0]) + " (wind) and " + std::to_string(inside[1]) +
           " (static) radial cells of the four meshes meet the support; smallest overlap of a "
           "cut cell: " +
           st::Sci(smallest_overlap) + " of the cell (" + smallest_where + ")");
  for (int which = 0; which < 2; ++which) {
    st::CheckLE(std::string("pulse on the ") + kName[which] +
                    ": radial integral, every mesh cell (" + worst[which].where + ")",
                worst[which].value, st::kGate,
                std::string("pulse on the ") + kName[which] + ", radial integral");
  }
  st::CheckLE("Gauss rule unchanged by 2 and 5 times finer panels (" + refinement.where + ")",
              refinement.value, 1.0e-17L, "pulse radial integral, change under refinement");
  st::CheckLE("quadrature error estimates of the radial cells", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestRingCellsAndDomain() {
  const long double two_pi = 2.0L * st::kTestPi;
  const long double gamma = kModel.gamma;
  long double worst_estimate = 0.0L;
  st::Worst pressure[2], energy[2], additivity, domain_check;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nr = r.size() - 1, nt = t.size() - 1;
    const std::string mesh_name =
        std::to_string(st::kRadialCells[mesh]) + " x " + std::to_string(st::kThetaCells[mesh]);
    std::vector<long double> band(nt);
    for (std::size_t j = 0; j < nt; ++j) {
      const st::QuadratureResult q =
          st::Integrate([](long double x) { return std::sin(x); }, t[j], t[j + 1]);
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      band[j] = q.value;
    }
    for (int which = 0; which < 2; ++which) {
      const sol::PulseParameters pulse = Pulse(which);
      std::vector<long double> radial(nr);
      for (std::size_t i = 0; i < nr; ++i) radial[i] = Quad(which, r[i], r[i + 1], &worst_estimate);
      st::CompensatedSum total;
      for (std::size_t i = 0; i < nr; ++i) {
        for (std::size_t j = 0; j < nt; ++j) {
          const sol::RingCell cell{r[i], r[i + 1], t[j], t[j + 1]};
          const auto label = [&] {
            return mesh_name + " cell (" + std::to_string(i) + ", " + std::to_string(j) + ")";
          };
          const long double reference = two_pi * radial[i] * band[j];
          const long double dp =
              sol::PulseCellPressureIntegral(kParams, pulse, kEquilibria[which], cell);
          const long double injected =
              sol::PulseCellInjectedEnergy(kParams, pulse, kEquilibria[which], cell);
          pressure[which].AddLazy(st::RelErr(dp, reference), label);
          energy[which].AddLazy(st::RelErr(injected, reference / (gamma - 1.0L)), label);
          total.Add(injected);
        }
      }
      // The whole domain: one adaptive integral over 2.5..50 R_sun, the
      // domain call of the library, and the sum over the cells.
      const long double band_all = Quad(
          which, r.front(), r.back(), &worst_estimate);
      const st::QuadratureResult theta_all =
          st::Integrate([](long double x) { return std::sin(x); }, t.front(), t.back());
      if (!theta_all.converged) worst_estimate = HUGE_VALL;
      const long double library = sol::PulseDomainInjectedEnergy(
          kParams, pulse, kEquilibria[which], r.front(), r.back(), t.front(), t.back());
      domain_check.Add(
          st::RelErr(library, two_pi * band_all * theta_all.value / (gamma - 1.0L)),
          mesh_name + " " + kName[which]);
      additivity.Add(st::RelErr(total.Value(), library), mesh_name + " " + kName[which]);
      if (mesh == 0) {
        st::Note(std::string("injected energy of the pulse on the ") + kName[which] +
                 ", domain 2.5..50 R_sun, theta in [0, pi/2]: " + st::Full(library) + " J");
      }
    }
  }
  for (int which = 0; which < 2; ++which) {
    const std::string name = std::string("pulse on the ") + kName[which];
    st::CheckLE(name + ": integral of dp, every ring cell (" + pressure[which].where + ")",
                pressure[which].value, st::kGate, name + ", cell integral of dp");
    st::CheckLE(name + ": injected energy, every ring cell (" + energy[which].where + ")",
                energy[which].value, st::kGate, name + ", injected energy per cell");
  }
  st::CheckLE("injected energy of the whole domain against adaptive quadrature (" +
                  domain_check.where + ")",
              domain_check.value, st::kGate, "pulse, injected energy of the domain");
  st::CheckLE("sum over the cells = domain as one cell (" + additivity.where + ")",
              additivity.value, st::kGate, "additivity, relative difference");
  st::CheckLE("quadrature error estimates of the ring cells", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestWindClosedForm() {
  // dp r^2 = eps p0 r0^3 cos^4(...) / r on the wind: the shape integral
  // J(a, b) = integral of cos^4[pi (r - r_c)/(2 w)] / r dr has a closed form
  // with Si and Ci.
  const sol::PulseParameters pulse = sol::WindPulse(kParams);
  const long double rc = kModel.rc_wind, w = kModel.w;
  const long double scale = kModel.eps * kModel.P0() * kModel.r0 * kModel.r0 * kModel.r0;
  const long double eps = std::numeric_limits<long double>::epsilon();
  // Whole support: the three terms are of order one and of one sign pattern.
  long double terms = 0.0L;
  const long double closed = scale * st::WindPulseShapeIntegralSiCi(rc, w, rc - w, rc + w, &terms);
  const long double library = sol::PulseRadialIntegral(kParams, pulse, sol::Equilibrium::kWind,
                                                       kModel.r_in, kModel.r_out);
  st::CheckLE("pulse on the wind, whole support: library against the Si/Ci closed form",
              st::RelErr(library, closed), st::kGate, "pulse on the wind, Si/Ci closed form");
  st::Note("whole support: closed form " + st::Full(closed) + " Pa m^3 per steradian, sum of "
           "|terms| / |value| = " + st::Sci(scale * terms / std::fabs(closed)));
  // Cell by cell.  The closed form is a difference of O(1) function values,
  // so its error is absolute: a few epsilon in J whatever the size of J.
  st::Worst absolute, relative_all, relative_well;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      const long double a = std::fmax(static_cast<long double>(r[i]), rc - w);
      const long double b = std::fmin(static_cast<long double>(r[i + 1]), rc + w);
      if (!(a < b)) continue;
      const auto label = [&] {
        return "N = " + std::to_string(st::kRadialCells[mesh]) + ", cell " + std::to_string(i);
      };
      const long double j_closed = st::WindPulseShapeIntegralSiCi(rc, w, a, b, &terms);
      const long double j_library = sol::PulseRadialIntegral(
                                        kParams, pulse, sol::Equilibrium::kWind, r[i], r[i + 1]) /
                                    scale;
      absolute.AddLazy(std::fabs(j_closed - j_library), label);
      relative_all.AddLazy(st::RelErr(j_closed, j_library), label);
      // "Well conditioned": the result is at least 1e-3 of the cell's log width.
      if (j_library >= 1.0e-3L * std::log(b / a)) {
        relative_well.AddLazy(st::RelErr(j_closed, j_library), label);
      }
    }
  }
  st::CheckLE("Si/Ci closed form, every mesh cell: absolute difference in J (" + absolute.where +
                  ")",
              absolute.value, 64.0L * eps, "pulse on the wind, Si/Ci closed form, absolute in J");
  st::CheckLE("Si/Ci closed form, cells where cos^4 averages above 1e-3 (" + relative_well.where +
                  ")",
              relative_well.value, st::kGate, "pulse on the wind, Si/Ci closed form");
  st::Note("Si/Ci closed form in long double, all mesh cells: worst relative difference " +
           st::Sci(relative_all.value) + " (" + relative_all.where +
           "): it cancels at the edges of the support, which is why the library integrates");
}

void TestSlivers() {
  // A cell [edge - sigma, edge + something] (outer edge) or
  // [edge - something, edge + sigma] (inner edge) overlaps the support by
  // sigma.  Reference: adaptive quadrature in the distance d from the edge,
  // where cos[pi (r - r_c)/(2 w)] = sin[pi d/(2 w)] and the literal cosine
  // has lost its digits.
  long double worst_estimate = 0.0L;
  st::Worst worst, leading;
  for (int which = 0; which < 2; ++which) {
    const sol::PulseParameters pulse = Pulse(which);
    const long double rc = pulse.center_m, w = pulse.half_width_m;
    for (int side = 0; side < 2; ++side) {
      const long double edge = side == 0 ? rc - w : rc + w;
      for (long double fraction : {1.0e-2L, 1.0e-4L, 1.0e-6L, 1.0e-8L, 1.0e-10L}) {
        // Cell bounds; the overlap actually realised is recomputed exactly.
        const long double a = side == 0 ? edge - 0.3L * w : edge - fraction * w;
        const long double b = side == 0 ? edge + fraction * w : edge + 0.3L * w;
        const long double sigma = side == 0 ? b - edge : edge - a;
        const std::string label = std::string(kName[which]) + (side == 0 ? " inner" : " outer") +
                                  " edge, overlap " + st::Sci(fraction) + " w";
        const st::QuadratureResult q = st::Integrate(
            [&](long double d) {
              const long double r = side == 0 ? edge + d : edge - d;
              const long double s = std::sin(st::kTestPi * d / (2.0L * w));
              return kModel.eps * LiteralPressure(which, r) * r * r * s * s * s * s;
            },
            0.0L, sigma);
        if (!q.converged) worst_estimate = HUGE_VALL;
        worst_estimate = std::fmax(worst_estimate, q.RelError());
        const long double library =
            sol::PulseRadialIntegral(kParams, pulse, kEquilibria[which], a, b);
        worst.Add(st::RelErr(library, q.value), label);
        // Leading order: eps p_q(edge) edge^2 [pi/(2 w)]^4 sigma^5 / 5, with
        // a relative correction of the order of sigma / w.
        const long double k = st::kTestPi / (2.0L * w);
        const long double first = kModel.eps * LiteralPressure(which, edge) * edge * edge * k *
                                  k * k * k * std::pow(sigma, 5.0L) / 5.0L;
        leading.Add(st::RelErr(library, first) / (sigma / w), label);
      }
    }
  }
  st::CheckLE("cells overlapping the support by 1e-2..1e-10 w (" + worst.where + ")",
              worst.value, st::kGate, "pulse, sliver cells");
  st::CheckLE("slivers follow the leading order sigma^5/5, deviation in units of sigma/w (" +
                  leading.where + ")",
              leading.value, 20.0L);
  st::CheckLE("quadrature error estimates of the slivers", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestOtherParameters() {
  // Random pulses (also wider than their centre radius) and random cells.
  st::Random random(404ULL);
  long double worst_estimate = 0.0L;
  st::Worst worst;
  int nonzero = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int which = trial % 2;
    sol::PulseParameters pulse;
    pulse.amplitude = static_cast<double>(random.Uniform(-0.5L, 0.5L));
    pulse.center_m = static_cast<double>(random.LogUniform(3.0L, 40.0L) * kModel.r_sun);
    pulse.half_width_m = static_cast<double>(random.LogUniform(0.2L, 30.0L) * kModel.r_sun);
    const long double a = random.LogUniform(0.8L * kModel.r0, 45.0L * kModel.r_sun);
    const long double b = a * (1.0L + random.LogUniform(1.0e-3L, 10.0L));
    const long double eps = pulse.amplitude, rc = pulse.center_m, w = pulse.half_width_m;
    const st::QuadratureResult q = st::Integrate(
        [=](long double x) { return LiteralIntegrand(which, eps, rc, w, x); }, a, b,
        {rc - w, rc, rc + w});
    if (!q.converged) worst_estimate = HUGE_VALL;
    worst_estimate = std::fmax(worst_estimate, q.RelError());
    const long double library = sol::PulseRadialIntegral(kParams, pulse, kEquilibria[which], a, b);
    if (library != 0.0L) ++nonzero;
    worst.Add(st::RelErr(library, q.value), "trial " + std::to_string(trial));
  }
  st::CheckLE("300 random pulses and cells, " + std::to_string(nonzero) +
                  " of them meeting the support (" + worst.where + ")",
              worst.value, st::kGate, "pulse, other parameters");
  st::CheckLE("quadrature error estimates of the random pulses", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");

  // Exact zeros and refusals.
  const sol::PulseParameters wp = sol::WindPulse(kParams);
  const long double rs = kModel.r_sun;
  const bool zeros =
      sol::PulseRadialIntegral(kParams, wp, sol::Equilibrium::kWind, 2.5L * rs, 5.0L * rs) ==
          0.0L &&
      sol::PulseRadialIntegral(kParams, wp, sol::Equilibrium::kWind, 15.0L * rs, 50.0L * rs) ==
          0.0L &&
      sol::PulseRadialIntegral(kParams, wp, sol::Equilibrium::kWind, 7.0L * rs, 7.0L * rs) ==
          0.0L &&
      sol::PulseCellInjectedEnergy(kParams, wp, sol::Equilibrium::kWind,
                                   sol::RingCell{6.0L * rs, 9.0L * rs, 0.5L, 0.5L}) == 0.0L;
  st::Check(zeros, "cells outside the support and cells of zero measure give exactly 0");
  SOLAR_EXPECT_THROW(
      sol::PulseRadialIntegral(kParams, wp, sol::Equilibrium::kWind, 6.0L * rs, 9.0L * rs, 0),
      ref::ErrorKind::kInvalidInput, "refuses refinement = 0");
  SOLAR_EXPECT_THROW(sol::PulseDomainInjectedEnergy(kParams, wp, sol::Equilibrium::kWind,
                                                    6.0L * rs, 9.0L * rs, 0.5L, 3.5L),
                     ref::ErrorKind::kInvalidInput, "refuses theta > pi");
  sol::PulseParameters bad = wp;
  bad.center_m = -1.0;
  SOLAR_EXPECT_THROW(sol::PulseCellPressureIntegral(kParams, bad, sol::Equilibrium::kStatic,
                                                    sol::RingCell{6.0L * rs, 9.0L * rs, 0.1L,
                                                                  0.2L}),
                     ref::ErrorKind::kInvalidInput, "refuses a negative centre radius");
}

}  // namespace

int main() {
  try {
    TestRadialCells();
    TestRingCellsAndDomain();
    TestWindClosedForm();
    TestSlivers();
    TestOtherParameters();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.pulse");
}
