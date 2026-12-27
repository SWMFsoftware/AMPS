// test_constants_profiles.cpp -- derived constants, point functions of both
// equilibria, of the heating law, of the potential and of the pulse, the
// equations the equilibria have to satisfy, the moments of the potential,
// the ring geometry helpers and the refusal of invalid arguments.
//
// Oracles:
//   * the constants of the brief: p0 = 2.54e-4 Pa, sound speed 206 km/s,
//     B0 = 22.4 microtesla to the quoted digits, and the formulas of the
//     brief written a second time (reference_model.hpp);
//   * the literal point formulas of the brief (pow, cos^4 as written);
//   * the steady equations in integral form, by adaptive quadrature of the
//     library's own point functions:
//         momentum   p(a) - p(b) = integral of rho GM / r^2 dr   (both equilibria),
//         energy     u0 [p(b) - p(a)] + 2 gamma u0 integral of p/r dr
//                        = (gamma - 1) integral of Q dr           (wind),
//         mass and magnetic flux  rho v_r r^2, B_r r^2 independent of r;
//   * the potential moments against ratios of adaptive quadratures;
//   * solid angle, volume and face areas against adaptive quadrature and
//     against elementary values.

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

/// Formats v with the given printf format (for the quoted-digit checks).
std::string Format(const char* format, long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), format, v);
  return buf;
}

/// Converged adaptive integral, or NaN with a recorded failure.
template <class F>
long double Quad(const F& f, long double a, long double b, long double* worst_estimate,
                 const std::vector<long double>& breaks = {}) {
  const st::QuadratureResult r = st::Integrate(f, a, b, breaks);
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

void TestConstants() {
  const sol::DerivedConstants d = sol::Derive(kParams);
  // Quoted values of the brief, to the quoted digits.
  st::Check(Format("%.2Le", d.p0_Pa) == "2.54e-04", "p0 = 2.54e-4 Pa to the quoted digits",
            "p0 = " + st::Full(d.p0_Pa) + " Pa");
  st::Check(Format("%.0Lf", d.sound_speed0_m_s / 1.0e3L) == "206",
            "base sound speed = 206 km/s to the quoted digits",
            "c_s = " + st::Full(d.sound_speed0_m_s) + " m/s");
  st::Check(Format("%.1Lf", d.b0_T / 1.0e-6L) == "22.4",
            "B0 = 22.4 microtesla to the quoted digits", "B0 = " + st::Full(d.b0_T) + " T");
  st::Note("Q0 = " + st::Full(d.q0_W_m3) + " W m^-3, cT2 = " +
           st::Full(d.isothermal_speed2_m2_s2) + " m^2 s^-2, Phi(r0) = " +
           st::Full(d.phi0_J_kg) + " J kg^-1, r0 = " + st::Full(kParams.r0_m) + " m");
  // The same constants from the formulas typed a second time.
  const char* metric = "derived constants, relative difference";
  st::CheckLE("p0 against rho0 GM / (3 r0)", st::RelErr(d.p0_Pa, kModel.P0()), st::kGate, metric);
  st::CheckLE("sound speed against sqrt(gamma p0 / rho0)",
              st::RelErr(d.sound_speed0_m_s, kModel.SoundSpeed()), st::kGate, metric);
  st::CheckLE("B0 against sqrt(mu0 rho0) vA0", st::RelErr(d.b0_T, kModel.B0()), st::kGate,
              metric);
  st::CheckLE("Q0 against (2 gamma - 3)/(gamma - 1) u0 p0 / r0",
              st::RelErr(d.q0_W_m3, kModel.Q0()), st::kGate, metric);
  st::CheckLE("cT2 against p0 / rho0", st::RelErr(d.isothermal_speed2_m2_s2, kModel.CT2()),
              st::kGate, metric);
  st::CheckLE("Phi(r0) against -GM / r0", st::RelErr(d.phi0_J_kg, kModel.Phi0()), st::kGate,
              metric);
  // Consistency of the constants: Alfven speed, Q0 for gamma = 5/3.
  const long double alfven = d.b0_T / std::sqrt(static_cast<long double>(kParams.mu0_H_m) *
                                                kParams.rho0_kg_m3);
  st::CheckLE("B0 / sqrt(mu0 rho0) = vA0", st::RelErr(alfven, kParams.alfven_speed0_m_s),
              st::kGate, metric);
  // gamma is the binary64 number next to 5/3, so (2 gamma - 3)/(gamma - 1)
  // differs from 1/2 by a few units of the binary64 rounding.
  st::CheckLE("Q0 against u0 p0 / (2 r0) (gamma = 5/3)",
              st::RelErr(d.q0_W_m3, 0.5L * kParams.u0_m_s * d.p0_Pa / kParams.r0_m), 1.0e-15L);
  st::Check(kParams.r0_m == 2.5 * kParams.solar_radius_m, "default r0 = 2.5 R_sun");
  const sol::PulseParameters wind_pulse = sol::WindPulse(kParams);
  const sol::PulseParameters static_pulse = sol::StaticPulse(kParams);
  st::Check(wind_pulse.amplitude == 1.0e-3 && wind_pulse.center_m == 10.0 * 6.957e8 &&
                wind_pulse.half_width_m == 5.0 * 6.957e8 && static_pulse.amplitude == 1.0e-3 &&
                static_pulse.center_m == 20.0 * 6.957e8 &&
                static_pulse.half_width_m == 5.0 * 6.957e8 &&
                sol::PulseParameters().center_m == wind_pulse.center_m,
            "pulse defaults: eps = 1e-3, w = 5 R_sun, r_c = 10 R_sun (wind), 20 R_sun (static)");
}

void TestPointFunctions() {
  st::Random random(11ULL);
  st::Worst wind, heating, stat, potential, pulse_wind, pulse_static;
  const sol::PulseParameters wp = sol::WindPulse(kParams), sp = sol::StaticPulse(kParams);
  bool exact = true;
  for (int i = 0; i < 4000; ++i) {
    // Half of the points on the logarithmic range of the meshes, half random.
    const long double r = i % 2 == 0
                              ? kModel.r_in * std::pow(kModel.r_out / kModel.r_in, i / 3998.0L)
                              : random.LogUniform(0.2L * kModel.r_in, 4.0L * kModel.r_out);
    const std::string label = "r = " + st::Full(r);
    const sol::RadialState w = sol::WindState(kParams, r);
    wind.Add(st::RelErr(w.rho_kg_m3, kModel.WindRho(r)), label);
    wind.Add(st::RelErr(w.p_Pa, kModel.WindP(r)), label);
    wind.Add(st::RelErr(w.b_r_T, kModel.WindB(r)), label);
    if (w.v_r_m_s != kModel.u0) exact = false;
    heating.Add(st::RelErr(sol::WindHeatingRate(kParams, r), kModel.WindQ(r)), label);
    const sol::RadialState s0 = sol::StaticState(kParams, r);
    const sol::RadialState s1 = sol::StaticState(kParams, r, sol::StaticField::kRadial);
    stat.Add(st::RelErr(s0.rho_kg_m3, kModel.StaticRho(r)), label);
    stat.Add(st::RelErr(s0.p_Pa, kModel.StaticP(r)), label);
    stat.Add(st::RelErr(s1.b_r_T, kModel.WindB(r)), label);
    if (s0.v_r_m_s != 0.0L || s1.v_r_m_s != 0.0L || s0.b_r_T != 0.0L ||
        s1.rho_kg_m3 != s0.rho_kg_m3 || s1.p_Pa != s0.p_Pa) {
      exact = false;
    }
    if (sol::EquilibriumPressure(kParams, sol::Equilibrium::kWind, r) != w.p_Pa ||
        sol::EquilibriumPressure(kParams, sol::Equilibrium::kStatic, r) != s0.p_Pa) {
      exact = false;
    }
    potential.Add(st::RelErr(sol::Potential(kParams, r), kModel.Phi(r)), label);
  }
  // Pulse: points across both supports (well inside, where the literal cos^4
  // of the brief is itself accurate), and exact zeros outside.
  for (int i = 0; i <= 2000; ++i) {
    const long double xi = -0.999L + 1.998L * i / 2000.0L;  // (r - r_c)/w
    const long double rw = kModel.rc_wind + xi * kModel.w;
    const long double rs = kModel.rc_static + xi * kModel.w;
    pulse_wind.Add(st::RelErr(sol::PulsePressure(kParams, wp, sol::Equilibrium::kWind, rw),
                              kModel.WindPulse(rw)),
                   "xi = " + st::Full(xi));
    pulse_static.Add(st::RelErr(sol::PulsePressure(kParams, sp, sol::Equilibrium::kStatic, rs),
                                kModel.StaticPulse(rs)),
                     "xi = " + st::Full(xi));
  }
  const char* metric = "point functions, relative difference";
  st::CheckLE("wind rho, p, B_r at 4000 radii (" + wind.where + ")", wind.value, st::kGate,
              metric);
  st::CheckLE("wind heating rate Q at 4000 radii", heating.value, st::kGate, metric);
  st::CheckLE("static rho, p, B_r at 4000 radii (" + stat.where + ")", stat.value, st::kGate,
              metric);
  st::CheckLE("potential at 4000 radii", potential.value, st::kGate, metric);
  st::CheckLE("pulse on the wind at 2001 radii (" + pulse_wind.where + ")", pulse_wind.value,
              st::kGate, metric);
  st::CheckLE("pulse on the static atmosphere at 2001 radii (" + pulse_static.where + ")",
              pulse_static.value, st::kGate, metric);
  st::Check(exact, "v_r, the field-free B_r and the field switch are exact");

  // Values at the centre, on the edges of the support and outside.
  const long double rc = wp.center_m, w = wp.half_width_m;
  const bool zeros = sol::PulseShape(wp, rc - w) == 0.0L && sol::PulseShape(wp, rc + w) == 0.0L &&
                     sol::PulseShape(wp, rc + 1.5L * w) == 0.0L &&
                     sol::PulseShape(wp, 0.5L * (rc - w)) == 0.0L &&
                     sol::PulseShape(sp, kModel.rc_static - w) == 0.0L &&
                     sol::PulseShape(sp, kModel.rc_static + w) == 0.0L &&
                     sol::PulsePressure(kParams, sp, sol::Equilibrium::kStatic, rc) == 0.0L;
  st::Check(zeros, "pulse is exactly 0 on the edges of the support and outside");
  st::Check(sol::PulseShape(wp, rc) == 1.0L && sol::PulseShape(sp, kModel.rc_static) == 1.0L,
            "pulse shape is exactly 1 at the centre");
  st::CheckLE("pulse at the centre = eps p_q(r_c)",
              st::RelErr(sol::PulsePressure(kParams, wp, sol::Equilibrium::kWind, rc),
                         kModel.eps * kModel.WindP(rc)),
              st::kGate, metric);
  // Next to the edge the shape is sin^4(x), x = pi d/(2 w), d the distance
  // from the edge: the library must follow it to rounding where the literal
  // cosine has lost its digits.  A radius cannot be placed closer to the
  // edge than its own rounding allows, so the reference uses the distance
  // that the rounded radius actually has (the difference is exact).
  long double worst_edge = 0.0L;
  const auto sin4 = [w](long double d) {
    const long double x = st::kTestPi * d / (2.0L * w);
    const long double sine = x * (1.0L - x * x / 6.0L * (1.0L - x * x / 20.0L));  // x <= 2e-3
    return sine * sine * sine * sine;
  };
  for (long double fraction : {1.0e-3L, 1.0e-6L, 1.0e-9L, 1.0e-12L}) {
    const long double outer = (rc + w) - fraction * w;  // just inside the outer edge
    const long double inner = (rc - w) + fraction * w;  // just inside the inner edge
    worst_edge =
        std::fmax(worst_edge, st::RelErr(sol::PulseShape(wp, outer), sin4((rc + w) - outer)));
    worst_edge =
        std::fmax(worst_edge, st::RelErr(sol::PulseShape(wp, inner), sin4(inner - (rc - w))));
  }
  st::CheckLE("pulse shape at distances 1e-3..1e-12 w from the edges (series of sin^4)",
              worst_edge, st::kGate, metric);
}

void TestEquilibriumEquations() {
  // Integral forms of the steady equations on intervals of the domain, with
  // the library's point functions as integrands.
  const long double gm = kParams.gm_m3_s2, gamma = kParams.gamma, u0 = kParams.u0_m_s;
  const long double edges[] = {1.0L, 1.003L, 1.5L, 4.0L, 9.0L, 20.0L};  // in units of r0
  long double worst_estimate = 0.0L;
  st::Worst wind_momentum, wind_energy, static_momentum;
  for (std::size_t i = 0; i + 1 < sizeof(edges) / sizeof(edges[0]); ++i) {
    for (std::size_t j = i + 1; j < sizeof(edges) / sizeof(edges[0]); ++j) {
      const long double a = edges[i] * kParams.r0_m, b = edges[j] * kParams.r0_m;
      const std::string label =
          "[" + st::Full(edges[i]) + ", " + st::Full(edges[j]) + "] r0";
      // Wind, momentum: u0 is uniform, so rho u du/dr = 0 = -dp/dr - rho GM/r^2.
      const long double weight = Quad(
          [&](long double r) { return sol::WindState(kParams, r).rho_kg_m3 * gm / (r * r); }, a, b,
          &worst_estimate);
      const long double drop =
          sol::WindState(kParams, a).p_Pa - sol::WindState(kParams, b).p_Pa;
      wind_momentum.Add(st::RelErr(drop, weight), label);
      // Wind, energy: u dp/dr + gamma p (2 u / r) = (gamma - 1) Q.
      const long double compression =
          Quad([&](long double r) { return sol::WindState(kParams, r).p_Pa / r; }, a, b,
               &worst_estimate);
      const long double heat = Quad([&](long double r) { return sol::WindHeatingRate(kParams, r); },
                                    a, b, &worst_estimate);
      const long double lhs = -u0 * drop + 2.0L * gamma * u0 * compression;
      // Relative to the larger of the two terms on the left (they have
      // opposite signs).
      wind_energy.Add(std::fabs(lhs - (gamma - 1.0L) * heat) /
                          (2.0L * gamma * u0 * compression),
                      label);
      // Static atmosphere, hydrostatic balance.
      const long double static_weight = Quad(
          [&](long double r) { return sol::StaticState(kParams, r).rho_kg_m3 * gm / (r * r); }, a,
          b, &worst_estimate);
      const long double static_drop =
          sol::StaticState(kParams, a).p_Pa - sol::StaticState(kParams, b).p_Pa;
      static_momentum.Add(st::RelErr(static_drop, static_weight), label);
    }
  }
  const char* metric = "equilibrium equations, relative residual";
  st::CheckLE("wind momentum: p(a) - p(b) = integral of rho GM/r^2 (" + wind_momentum.where +
                  ")",
              wind_momentum.value, st::kGate, metric);
  st::CheckLE("wind energy: u0 dp + 2 gamma u0 integral p/r = (gamma-1) integral Q (" +
                  wind_energy.where + ")",
              wind_energy.value, st::kGate, metric);
  st::CheckLE("static atmosphere: p(a) - p(b) = integral of rho GM/r^2 (" +
                  static_momentum.where + ")",
              static_momentum.value, st::kGate, metric);
  st::CheckLE("quadrature error estimates of the three balances", worst_estimate,
              st::kQuadratureAccept);

  // Mass flux and magnetic flux per steradian are independent of r, and the
  // static atmosphere is isothermal.
  const sol::DerivedConstants d = sol::Derive(kParams);
  const long double r0 = kParams.r0_m;
  st::Worst mass_flux, magnetic_flux, isothermal;
  for (int i = 0; i <= 400; ++i) {
    const long double r = kModel.r_in * std::pow(kModel.r_out / kModel.r_in, i / 400.0L);
    const sol::RadialState w = sol::WindState(kParams, r);
    const sol::RadialState s = sol::StaticState(kParams, r, sol::StaticField::kRadial);
    mass_flux.Add(st::RelErr(w.rho_kg_m3 * w.v_r_m_s * r * r, kParams.rho0_kg_m3 * u0 * r0 * r0),
                  st::Full(r));
    magnetic_flux.Add(st::RelErr(w.b_r_T * r * r, d.b0_T * r0 * r0), st::Full(r));
    magnetic_flux.Add(st::RelErr(s.b_r_T * r * r, d.b0_T * r0 * r0), st::Full(r));
    isothermal.Add(st::RelErr(s.p_Pa / s.rho_kg_m3, d.isothermal_speed2_m2_s2), st::Full(r));
  }
  st::CheckLE("wind: rho v_r r^2 independent of r", mass_flux.value, st::kGate, metric);
  st::CheckLE("wind and static field: B_r r^2 independent of r", magnetic_flux.value, st::kGate,
              metric);
  st::CheckLE("static atmosphere: p / rho = cT2 at every r", isothermal.value, st::kGate, metric);
  // Base values.
  const sol::RadialState base = sol::WindState(kParams, r0);
  const sol::RadialState static_base = sol::StaticState(kParams, r0, sol::StaticField::kRadial);
  st::Check(base.rho_kg_m3 == kParams.rho0_kg_m3 && base.p_Pa == d.p0_Pa &&
                base.b_r_T == d.b0_T && static_base.rho_kg_m3 == kParams.rho0_kg_m3 &&
                static_base.p_Pa == d.p0_Pa && static_base.b_r_T == d.b0_T &&
                sol::WindHeatingRate(kParams, r0) == d.q0_W_m3 &&
                sol::Potential(kParams, r0) == d.phi0_J_kg,
            "values at r0 are rho0, p0, B0, Q0, Phi(r0) exactly");
}

void TestPotentialMoments() {
  long double worst_estimate = 0.0L;
  st::Worst volume, cone;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      const long double a = r[i], b = r[i + 1];
      const auto label = [&] {
        return "N = " + std::to_string(st::kRadialCells[mesh]) + ", cell " + std::to_string(i);
      };
      // Volume mean: [integral Phi r^2 dr] / [integral r^2 dr] (theta cancels).
      const long double num =
          Quad([](long double x) { return kModel.Phi(x) * x * x; }, a, b, &worst_estimate);
      const long double den = Quad([](long double x) { return x * x; }, a, b, &worst_estimate);
      volume.AddLazy(st::RelErr(sol::PotentialCellVolumeMean(kParams, a, b), num / den), label);
      // Conical face, weight r dr.
      const long double cnum =
          Quad([](long double x) { return kModel.Phi(x) * x; }, a, b, &worst_estimate);
      const long double cden = Quad([](long double x) { return x; }, a, b, &worst_estimate);
      cone.AddLazy(st::RelErr(sol::PotentialConicalFaceMean(kParams, a, b), cnum / cden), label);
    }
  }
  // Wide intervals.
  for (long double ratio : {1.5L, 2.0L, 20.0L, 1000.0L}) {
    const long double a = kModel.r_in, b = ratio * kModel.r_in;
    const long double num =
        Quad([](long double x) { return kModel.Phi(x) * x * x; }, a, b, &worst_estimate);
    const long double den = Quad([](long double x) { return x * x; }, a, b, &worst_estimate);
    volume.Add(st::RelErr(sol::PotentialCellVolumeMean(kParams, a, b), num / den),
               "ratio " + st::Full(ratio));
    const long double cnum =
        Quad([](long double x) { return kModel.Phi(x) * x; }, a, b, &worst_estimate);
    const long double cden = Quad([](long double x) { return x; }, a, b, &worst_estimate);
    cone.Add(st::RelErr(sol::PotentialConicalFaceMean(kParams, a, b), cnum / cden),
             "ratio " + st::Full(ratio));
  }
  const char* metric = "potential moments, relative difference";
  st::CheckLE("volume mean of Phi, 2561 mesh cells and wide shells (" + volume.where + ")",
              volume.value, st::kGate, metric);
  st::CheckLE("conical-face mean of Phi, 2561 mesh cells and wide shells (" + cone.where + ")",
              cone.value, st::kGate, metric);
  st::CheckLE("quadrature error estimates of the potential moments", worst_estimate,
              st::kQuadratureAccept);

  // Thin cells: the form is free of cancellation, so the mean tends to
  // Phi(a) (1 - delta/2 + ...) to rounding.  Exact reference to second
  // order: -1.5 GM (2 + d)/(a (3 + 3 d + d^2)), d = (b - a)/a.
  st::Worst thin;
  for (long double delta : {1.0e-3L, 1.0e-6L, 1.0e-9L, 1.0e-12L, 1.0e-15L}) {
    const long double a = 7.0L * kModel.r_sun;
    const long double b = a * (1.0L + delta);
    const long double d = (b - a) / a;  // the width actually realised
    const long double expected_volume =
        -1.5L * kModel.gm * (2.0L + d) / (a * (3.0L + 3.0L * d + d * d));
    const long double expected_cone = -2.0L * kModel.gm / (a * (2.0L + d));
    thin.Add(st::RelErr(sol::PotentialCellVolumeMean(kParams, a, b), expected_volume),
             "delta " + st::Sci(delta));
    thin.Add(st::RelErr(sol::PotentialConicalFaceMean(kParams, a, b), expected_cone),
             "delta " + st::Sci(delta));
  }
  st::CheckLE("thin cells, relative width 1e-3..1e-15: no cancellation", thin.value, st::kGate,
              metric);
  const long double a = 3.0L * kModel.r_sun;
  st::Check(st::RelErr(sol::PotentialCellVolumeMean(kParams, a, a), kModel.Phi(a)) <= 1.0e-18L &&
                st::RelErr(sol::PotentialConicalFaceMean(kParams, a, a), kModel.Phi(a)) <=
                    1.0e-18L,
            "zero-width cell: both means are Phi(a)");
  // Radial face: Phi is constant on it, so the area mean over any band is
  // Phi(r); checked as a ratio of quadratures over theta.
  st::Worst face;
  for (long double r : {kModel.r_in, 7.3L * kModel.r_sun, kModel.r_out}) {
    const long double num = Quad([r](long double t) { return kModel.Phi(r) * std::sin(t); },
                                 0.2L, 1.1L, &worst_estimate);
    const long double den =
        Quad([](long double t) { return std::sin(t); }, 0.2L, 1.1L, &worst_estimate);
    face.Add(st::RelErr(sol::PotentialRadialFaceMean(kParams, r), num / den), st::Full(r));
  }
  st::CheckLE("radial-face mean of Phi", face.value, st::kGate, metric);
  // Ordering: the volume mean lies between the face values, and above the
  // conical mean in magnitude ordering |Phi|: weights r^2 favour large r.
  const long double b = 2.0L * a;
  const long double vm = sol::PotentialCellVolumeMean(kParams, a, b);
  const long double cm = sol::PotentialConicalFaceMean(kParams, a, b);
  st::Check(kModel.Phi(a) < cm && cm < vm && vm < kModel.Phi(b),
            "Phi(a) < conical mean < volume mean < Phi(b) for b = 2a");
}

void TestGeometry() {
  const long double pi = st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst solid, volume, areas;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    for (std::size_t j = 0; j + 1 < t.size(); ++j) {
      const long double q = Quad([](long double x) { return std::sin(x); }, t[j], t[j + 1],
                                 &worst_estimate);
      solid.AddLazy(st::RelErr(sol::BandSolidAngle(t[j], t[j + 1]), 2.0L * pi * q), [&] {
        return "N = " + std::to_string(st::kThetaCells[mesh]) + ", band " + std::to_string(j);
      });
    }
  }
  // Caps at the pole: 2 pi (1 - cos t) = 4 pi sin^2(t/2), down to widths
  // where 1 - cos t would lose every digit.
  for (long double width : {1.0e-2L, 1.0e-5L, 1.0e-8L, 1.0e-11L}) {
    const long double s = std::sin(0.5L * width);
    solid.Add(st::RelErr(sol::BandSolidAngle(0.0L, width), 4.0L * pi * s * s),
              "north cap " + st::Sci(width));
    // South cap [M_PI - width, M_PI] with the binary64 M_PI as its upper
    // bound.  M_PI lies delta = pi - M_PI = 1.22e-16 short of the pole, and
    // the band is taken as the real numbers it is given: its solid angle is
    // the cap from the lower bound to the pole minus the cap from M_PI to
    // the pole, 4 pi [sin^2((width + delta)/2) - sin^2(delta/2)].
    const long double south = 3.141592653589793;         // binary64 pi
    const long double delta = 1.2246467991473531772e-16L;  // pi - south
    const long double lower = south - width;             // exact in long double
    const long double c = std::sin(0.5L * ((south - lower) + delta));
    const long double sliver = std::sin(0.5L * delta);
    solid.Add(st::RelErr(sol::BandSolidAngle(lower, south), 4.0L * pi * (c * c - sliver * sliver)),
              "south cap " + st::Sci(width));
  }
  st::CheckLE("solid angle of 641 mesh bands and of polar caps down to 1e-11 rad (" +
                  solid.where + ")",
              solid.value, st::kGate, "geometry, relative difference");
  st::CheckLE("full sphere = 4 pi (binary64 M_PI as the south pole)",
              st::RelErr(sol::BandSolidAngle(0.0L, 3.141592653589793), 4.0L * pi), st::kGate,
              "geometry, relative difference");
  st::Check(sol::BandSolidAngle(0.3L, 0.3L) == 0.0L && sol::BandSolidAngle(0.0L, 0.0L) == 0.0L,
            "zero-width band has exactly zero solid angle");
  // Volume and areas of sample cells.
  st::Random random(5ULL);
  for (int trial = 0; trial < 200; ++trial) {
    const long double a = random.LogUniform(kModel.r_in, kModel.r_out);
    const long double b = a * (1.0L + random.LogUniform(1.0e-6L, 2.0L));
    const long double t1 = random.Uniform(0.0L, 3.0L);
    const long double t2 = t1 + random.Uniform(0.0L, 3.14L - t1);
    const sol::RingCell cell{a, b, t1, t2};
    const long double qr = Quad([](long double x) { return x * x; }, a, b, &worst_estimate);
    const long double qt =
        Quad([](long double x) { return std::sin(x); }, t1, t2, &worst_estimate);
    volume.Add(st::RelErr(sol::RingCellVolume(cell), 2.0L * pi * qr * qt),
               "trial " + std::to_string(trial));
    areas.Add(st::RelErr(sol::RadialFaceArea(a, t1, t2), 2.0L * pi * a * a * qt),
              "trial " + std::to_string(trial));
    const long double ql = Quad([](long double x) { return x; }, a, b, &worst_estimate);
    areas.Add(st::RelErr(sol::ConicalFaceArea(t2, a, b), 2.0L * pi * std::sin(t2) * ql),
              "trial " + std::to_string(trial));
  }
  st::CheckLE("ring-cell volume, 200 random cells", volume.value, st::kGate,
              "geometry, relative difference");
  st::CheckLE("radial and conical face areas, 200 random cells", areas.value, st::kGate,
              "geometry, relative difference");
  st::CheckLE("quadrature error estimates of the geometry checks", worst_estimate,
              st::kQuadratureAccept);
}

void TestRefusals() {
  const auto kind = ref::ErrorKind::kInvalidInput;
  const long double nan = std::numeric_limits<long double>::quiet_NaN();
  const long double r = 5.0L * kModel.r_sun;
  SOLAR_EXPECT_THROW(sol::WindState(kParams, 0.0L), kind, "refuses r = 0");
  SOLAR_EXPECT_THROW(sol::StaticState(kParams, -r), kind, "refuses r < 0");
  SOLAR_EXPECT_THROW(sol::Potential(kParams, nan), kind, "refuses r = NaN");
  SOLAR_EXPECT_THROW(sol::WindHeatingRate(kParams, HUGE_VALL), kind, "refuses r = infinity");
  SOLAR_EXPECT_THROW(sol::BandSolidAngle(-0.1L, 0.5L), kind, "refuses theta < 0");
  SOLAR_EXPECT_THROW(sol::BandSolidAngle(0.5L, 3.2L), kind, "refuses theta > pi");
  SOLAR_EXPECT_THROW(sol::BandSolidAngle(0.6L, 0.5L), kind, "refuses theta_min > theta_max");
  SOLAR_EXPECT_THROW(sol::WindCellMass(kParams, sol::RingCell{2.0L * r, r, 0.1L, 0.2L}), kind,
                     "refuses r_min > r_max");
  SOLAR_EXPECT_THROW(sol::WindCellPressureIntegral(kParams, sol::RingCell{0.0L, r, 0.1L, 0.2L}),
                     kind, "refuses r_min = 0");
  SOLAR_EXPECT_THROW(sol::StaticCellMass(kParams, sol::RingCell{r, 2.0L * r, 0.3L, 0.2L}), kind,
                     "refuses an inverted band in a cell");
  SOLAR_EXPECT_THROW(sol::PotentialCellVolumeMean(kParams, 2.0L * r, r), kind,
                     "potential mean refuses r_min > r_max");
  SOLAR_EXPECT_THROW(sol::PotentialConicalFaceMean(kParams, -r, r), kind,
                     "conical mean refuses r_min < 0");
  SOLAR_EXPECT_THROW(sol::ConicalFaceArea(4.0L, r, 2.0L * r), kind,
                     "conical face refuses theta > pi");
  SOLAR_EXPECT_THROW(sol::StaticRadialIntegral(kParams, r, 2.0L * r, 0), kind,
                     "refuses refinement = 0");
  sol::SolarParameters bad = kParams;
  bad.gamma = 1.0;
  SOLAR_EXPECT_THROW(sol::Derive(bad), kind, "refuses gamma = 1");
  bad = kParams;
  bad.rho0_kg_m3 = 0.0;
  SOLAR_EXPECT_THROW(sol::WindState(bad, r), kind, "refuses rho0 = 0");
  bad = kParams;
  bad.r0_m = -1.0;
  SOLAR_EXPECT_THROW(sol::WindCellMass(bad, sol::RingCell{r, 2.0L * r, 0.1L, 0.2L}), kind,
                     "refuses r0 < 0");
  bad = kParams;
  bad.gm_m3_s2 = std::numeric_limits<double>::infinity();
  SOLAR_EXPECT_THROW(sol::Potential(bad, r), kind, "refuses GM = infinity");
  sol::PulseParameters pulse = sol::WindPulse(kParams);
  pulse.half_width_m = 0.0;
  SOLAR_EXPECT_THROW(sol::PulseShape(pulse, r), kind, "refuses a pulse of zero width");
  pulse = sol::WindPulse(kParams);
  pulse.amplitude = std::numeric_limits<double>::quiet_NaN();
  SOLAR_EXPECT_THROW(
      sol::PulseRadialIntegral(kParams, pulse, sol::Equilibrium::kWind, r, 2.0L * r), kind,
      "refuses a NaN amplitude");
  SOLAR_EXPECT_THROW(sol::PulseRadialIntegral(kParams, sol::WindPulse(kParams),
                                              sol::Equilibrium::kWind, 2.0L * r, r),
                     kind, "pulse integral refuses r_min > r_max");
  // The validators themselves: the defaults pass, each bad member is named.
  bool defaults_pass = true;
  try {
    sol::ValidateParameters(kParams);
    sol::ValidatePulse(sol::WindPulse(kParams));
    sol::ValidatePulse(sol::StaticPulse(kParams));
  } catch (const ref::ReferenceError&) {
    defaults_pass = false;
  }
  st::Check(defaults_pass, "the default parameters and pulses pass their validators");
  bad = kParams;
  bad.u0_m_s = -6.0e5;
  SOLAR_EXPECT_THROW(sol::ValidateParameters(bad), kind, "validator refuses u0 < 0");
  bad = kParams;
  bad.mu0_H_m = std::numeric_limits<double>::quiet_NaN();
  SOLAR_EXPECT_THROW(sol::ValidateParameters(bad), kind, "validator refuses mu0 = NaN");
  bad = kParams;
  bad.gamma = 0.8;
  SOLAR_EXPECT_THROW(sol::ValidateParameters(bad), kind, "validator refuses gamma < 1");
  pulse = sol::WindPulse(kParams);
  pulse.center_m = -1.0;
  SOLAR_EXPECT_THROW(sol::ValidatePulse(pulse), kind, "validator refuses r_c < 0");
  pulse = sol::WindPulse(kParams);
  pulse.half_width_m = std::numeric_limits<double>::infinity();
  SOLAR_EXPECT_THROW(sol::ValidatePulse(pulse), kind, "validator refuses w = infinity");
  // An integrand that overflows is reported, not returned.
  SOLAR_EXPECT_THROW(
      sol::StaticRadialIntegral(kParams, kParams.r0_m / 5000.0L, kParams.r0_m / 4990.0L),
      ref::ErrorKind::kNonPhysicalState, "static integral reports an overflowing integrand");
}

}  // namespace

int main() {
  try {
    TestConstants();
    TestPointFunctions();
    TestEquilibriumEquations();
    TestPotentialMoments();
    TestGeometry();
    TestRefusals();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.constants_profiles");
}
