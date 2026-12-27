// test_torsional_wave.cpp -- the linear torsional Alfven wave reference
// (proposal v3, Section 12 item 4 and Appendix C4).
//
// Wave (uniform density rho, uniform axial field Bz, v_A = Bz/sqrt(mu0 rho)):
//     dv_phi = eps v_A (R/r_max) cos[k (z - v_A t)],
//     dB_phi = -sqrt(mu0 rho) dv_phi.
// Checked here:
//   1. the fields against the formulas written out again in this file;
//   2. the linearised equations rho d_t v_phi = (Bz/mu0) d_z b_phi and
//      d_t b_phi = Bz d_z v_phi by numerical differentiation;
//   3. the cell integrals of angular momentum and toroidal flux, summed over
//      a mesh of the shell r0..2 r0, against closed forms obtained in the
//      cylindrical chart (slices z = const), a different chart from the
//      spherical quadrature;
//   4. the integral evolution laws of one cell (including polar caps),
//          d/dt  integral B_phi r dr dtheta
//              = -[integral E_theta r dtheta]_(r-)^(r+) + [integral E_r dr]_(theta-)^(theta+),
//          d/dt  integral rho R v_phi dV
//              = -[G_r]_(r-)^(r+) - [G_theta]_(theta-)^(theta+),
//      with E = -v x B and G = integral of R (-B_phi B_n/mu0) dA; the time
//      derivative of the travelling wave is omega times the same integral a
//      quarter period later (checked against a numerical time derivative);
//   5. linearity in eps (exact antisymmetry) and periodicity.

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference/ring_fields.hpp"
#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "geometry_test_support.hpp"
#include "ring_closed_forms.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

/// Vacuum permeability typed again here (CODATA 2018), not taken from the library.
constexpr long double kTestMu0 = 1.25663706212e-6L;  // [T m A^-1]

/// Section 12 item 4: shell r0 <= r <= 2 r0, r_max = 2 r0, k = 2 pi / r0, eps = 1e-4.
ref::TorsionalWave MakeWave(long double r0, long double epsilon) {
  ref::TorsionalWave w;
  w.rho_kg_m3 = 1.0e-12L;
  w.Bz_T = 1.0e-4L;
  w.epsilon = epsilon;
  w.r_max_m = 2.0L * r0;
  w.k_rad_m = 2.0L * gt::TestPi() / r0;
  return w;
}

ref::QuadratureControl CellControl() {
  ref::QuadratureControl c;
  c.rel_tol = 0.0L;
  c.rel_tol_l1 = 1.0e-15L;
  c.order = 16;
  return c;
}

/// integral_(-1)^(1) (1 - x^2)^n cos(kappa x) dx for n = 1, 2 (elementary;
/// they are sqrt(pi) Gamma(n+1) (2/kappa)^(n+1/2) J_(n+1/2)(kappa)).
long double Lens1(long double kappa) {
  return 4.0L * (std::sin(kappa) - kappa * std::cos(kappa)) / (kappa * kappa * kappa);
}
long double Lens2(long double kappa) {
  return 16.0L * ((3.0L / (kappa * kappa) - 1.0L) * std::sin(kappa) - 3.0L * std::cos(kappa) / kappa) /
         (kappa * kappa * kappa);
}

void TestFields(const ref::TorsionalWave& w, long double r0) {
  const long double v_a = w.Bz_T / std::sqrt(kTestMu0 * w.rho_kg_m3);
  gt::CheckLE("Alfven speed = Bz / sqrt(mu0 rho)", gt::RelErr(ref::TorsionalWaveAlfvenSpeed(w), v_a), 4.0e-19L);
  const long double period = 2.0L * gt::TestPi() / (w.k_rad_m * v_a);  // [s]
  gt::Random rng(4u);
  long double worst_v = 0.0L, worst_b = 0.0L, worst_forms = 0.0L, worst_period = 0.0L, worst_amplitude = 0.0L;
  for (int i = 0; i < 2000; ++i) {
    const long double r = rng.Uniform(r0, 2.0L * r0), theta = rng.Uniform(0.0L, 3.14159L);
    const long double t = rng.Uniform(-2.0L, 2.0L) * period;
    const long double R = r * std::sin(theta), z = r * std::cos(theta);
    const long double v_expected = w.epsilon * v_a * (R / w.r_max_m) * std::cos(w.k_rad_m * (z - v_a * t));
    const long double v_scale = std::fabs(w.epsilon) * v_a;  // amplitude at R = r_max
    const long double v = ref::TorsionalWaveVphi(w, r, theta, t);
    const long double b = ref::TorsionalWaveBphi(w, r, theta, t);
    const ref::MeridianPoint p = ref::MakeMeridianPoint(r, theta);
    worst_v = std::fmax(worst_v, std::fabs(v - v_expected) / v_scale);
    worst_b = std::fmax(worst_b, std::fabs(b + std::sqrt(kTestMu0 * w.rho_kg_m3) * v) / (std::sqrt(kTestMu0 * w.rho_kg_m3) * v_scale));
    worst_forms = std::fmax(worst_forms, (std::fabs(v - ref::TorsionalWaveVphi(w, p, t)) +
                                          std::fabs(b - ref::TorsionalWaveBphi(w, p, t)) / std::sqrt(kTestMu0 * w.rho_kg_m3)) / v_scale);
    worst_period = std::fmax(worst_period, std::fabs(ref::TorsionalWaveVphi(w, r, theta, t + period) - v) / v_scale);
    worst_amplitude = std::fmax(worst_amplitude, std::fabs(b) / w.Bz_T);
  }
  // The phase k z is of order 2 pi * (2 r0 / r0): its rounding (a few
  // epsilon of the phase) is the floor of these comparisons.
  gt::CheckLE("dv_phi = eps v_A (R/r_max) cos[k (z - v_A t)] at 2000 points / amplitude", worst_v, 1.0e-16L,
              "torsional wave fields vs formulas / amplitude");
  gt::CheckLE("dB_phi = -sqrt(mu0 rho) dv_phi at 2000 points / amplitude", worst_b, 4.0e-19L,
              "torsional wave fields vs formulas / amplitude");
  gt::CheckLE("(r, theta, t) and (MeridianPoint, t) forms agree", worst_forms, 4.0e-19L);
  gt::CheckLE("period 2 pi / (k v_A): v_phi(t + T) = v_phi(t) / amplitude", worst_period, 1.0e-16L);
  gt::Check(worst_amplitude <= std::fabs(w.epsilon) * (1.0L + 1.0e-15L),
            "|dB_phi| / Bz <= eps everywhere in the shell (size of the perturbation)",
            "max " + gt::Sci(worst_amplitude) + " for eps = " + gt::Sci(w.epsilon));

  // Linearised azimuthal momentum and induction equations, by numerical
  // differentiation of the oracle's fields in t and z at fixed R:
  //     rho d_t v_phi = (Bz/mu0) d_z b_phi,     d_t b_phi = Bz d_z v_phi.
  long double worst_momentum = 0.0L, worst_induction = 0.0L;
  for (int i = 0; i < 200; ++i) {
    const long double R = rng.Uniform(0.05L, 1.9L) * r0, z = rng.Uniform(-1.9L, 1.9L) * r0;
    const long double t = rng.Uniform(0.0L, 1.0L) * period;
    const auto field = [&](bool magnetic, long double zz, long double tt) {
      const long double r = std::hypot(R, zz), theta = std::atan2(R, zz);
      return magnetic ? ref::TorsionalWaveBphi(w, r, theta, tt) : ref::TorsionalWaveVphi(w, r, theta, tt);
    };
    const long double dt_v = ref::DifferentiateRichardson([&](long double tt) { return field(false, z, tt); }, t, 0.05L * period).value;
    const long double dt_b = ref::DifferentiateRichardson([&](long double tt) { return field(true, z, tt); }, t, 0.05L * period).value;
    const long double dz_v = ref::DifferentiateRichardson([&](long double zz) { return field(false, zz, t); }, z, 0.05L * r0).value;
    const long double dz_b = ref::DifferentiateRichardson([&](long double zz) { return field(true, zz, t); }, z, 0.05L * r0).value;
    // Scales: amplitude times omega (momentum per mass), times k (induction).
    const long double omega = w.k_rad_m * v_a, v_scale = std::fabs(w.epsilon) * v_a;
    worst_momentum = std::fmax(worst_momentum, std::fabs(w.rho_kg_m3 * dt_v - w.Bz_T / kTestMu0 * dz_b) /
                                                   (w.rho_kg_m3 * v_scale * omega));
    worst_induction = std::fmax(worst_induction, std::fabs(dt_b - w.Bz_T * dz_v) / (w.Bz_T * v_scale * w.k_rad_m));
  }
  gt::CheckLE("linearised momentum equation rho d_t v_phi = (Bz/mu0) d_z b_phi (200 points) / scale", worst_momentum,
              1.0e-13L, "linearised equations residual / scale");
  gt::CheckLE("linearised induction equation d_t b_phi = Bz d_z v_phi (200 points) / scale", worst_induction,
              1.0e-13L, "linearised equations residual / scale");
}

void TestShellIntegrals(const ref::TorsionalWave& w, long double r0) {
  const long double pi = gt::TestPi();
  const long double v_a = w.Bz_T / std::sqrt(kTestMu0 * w.rho_kg_m3);
  const long double period = 2.0L * pi / (w.k_rad_m * v_a);
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  const int nr = 4, nt = 8;
  const ref::QuadratureControl control = CellControl();
  for (long double fraction : {0.0L, 0.13L, 0.5L}) {
    const long double t = fraction * period;
    long double sum_L = 0.0L, sum_F = 0.0L, abs_L = 0.0L, abs_F = 0.0L;
    bool converged = true;
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nt; ++j) {
        const ref::RingCell cell{static_cast<double>(r0) * (1.0 + static_cast<double>(i) / nr),
                                 static_cast<double>(r0) * (1.0 + static_cast<double>(i + 1) / nr),
                                 j == 0 ? 0.0 : m_pi * j / nt, j == nt - 1 ? m_pi : m_pi * (j + 1) / nt};
        const ref::QuadratureResult L = ref::TorsionalWaveAngularMomentum(w, cell, t, control);
        const ref::QuadratureResult F = ref::TorsionalWaveToroidalFlux(w, cell, t, control);
        converged = converged && L.converged() && F.converged();
        sum_L += L.estimate;
        sum_F += F.estimate;
        abs_L += L.l1;
        abs_F += F.l1;
      }
    }
    // Cylindrical chart.  Ball of radius a, slices z = const (disc radius^2 = a^2 - z^2):
    //   integral R^2 cos(k(z - c)) dV      = cos(k c) (pi/2) a^5 Lens2(k a),
    //   integral R cos(k(z - c)) dR dz     = cos(k c) (1/2)  a^3 Lens1(k a)   (half-disc of the meridian plane);
    // the shell is the difference of the balls of radii 2 r0 and r0.
    const long double a1 = static_cast<double>(r0), a2 = 2.0L * a1;
    const long double phase = std::cos(w.k_rad_m * v_a * t);
    const long double L_exact = w.rho_kg_m3 * w.epsilon * v_a / w.r_max_m * phase * 0.5L * pi *
                                (std::pow(a2, 5) * Lens2(w.k_rad_m * a2) - std::pow(a1, 5) * Lens2(w.k_rad_m * a1));
    const long double F_exact = -std::sqrt(kTestMu0 * w.rho_kg_m3) * w.epsilon * v_a / w.r_max_m * phase * 0.5L *
                                (a2 * a2 * a2 * Lens1(w.k_rad_m * a2) - a1 * a1 * a1 * Lens1(w.k_rad_m * a1));
    const std::string tag = "shell r0..2 r0, " + std::to_string(nr) + " x " + std::to_string(nt) + " cells, t = " +
                            gt::Sci(fraction) + " T";
    gt::Check(converged, tag + ": all cell integrals converged at 1e-15 of their scale");
    gt::CheckLE(tag + ": sum of cell angular momenta vs cylindrical-chart closed form / sum of cell scales",
                std::fabs(sum_L - L_exact) / abs_L, 1.0e-14L, "shell sums of L_z and toroidal flux vs closed forms / scale");
    gt::CheckLE(tag + ": sum of cell toroidal fluxes vs cylindrical-chart closed form / sum of cell scales",
                std::fabs(sum_F - F_exact) / abs_F, 1.0e-14L, "shell sums of L_z and toroidal flux vs closed forms / scale");
  }
  // For k = 2 pi / r0 the closed forms reduce to
  //   L_z(shell) = -(3/4) rho eps v_A r0^4 cos(omega t) / pi^3.
  {
    const long double a1 = static_cast<double>(r0);
    const long double reduced = -0.75L * w.rho_kg_m3 * w.epsilon * v_a * a1 * a1 * a1 * a1 / (pi * pi * pi);
    const long double general = w.rho_kg_m3 * w.epsilon * v_a / w.r_max_m * 0.5L * pi *
                                (std::pow(2.0L * a1, 5) * Lens2(4.0L * pi) - std::pow(a1, 5) * Lens2(2.0L * pi));
    gt::CheckLE("closed form for k = 2 pi/r0: L_z(shell, t=0) = -(3/4) rho eps v_A r0^4 / pi^3",
                gt::RelErr(general, reduced), 1.0e-15L);
  }
}

void TestEvolutionLaws(const ref::TorsionalWave& w, long double r0) {
  const long double v_a = w.Bz_T / std::sqrt(kTestMu0 * w.rho_kg_m3);
  const long double omega = w.k_rad_m * v_a;
  const long double period = 2.0L * gt::TestPi() / omega;
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  const double a = static_cast<double>(r0);
  const ref::QuadratureControl control = CellControl();
  struct Named {
    const char* name;
    ref::RingCell cell;
  };
  const Named cells[] = {
      {"ordinary cell", {1.2 * a, 1.35 * a, 0.7, 0.9}},
      {"north polar cap", {1.0 * a, 1.2 * a, 0.0, 0.25}},
      {"south polar cap", {1.7 * a, 2.0 * a, 2.9, m_pi}},
      {"cell across the equator", {1.5 * a, 1.6 * a, 1.45, 1.7}},
      {"thick cell (a wavelength wide)", {1.0 * a, 2.0 * a, 0.4, 1.3}},
  };
  const long double t = 0.21L * period;
  for (const Named& n : cells) {
    const ref::RingCell& c = n.cell;
    // d/dt of a cell integral of the travelling wave = omega * the same
    // integral a quarter period later (cos' = -sin, shifted phase).
    const ref::QuadratureResult F_shift = ref::TorsionalWaveToroidalFlux(w, c, t + 0.25L * period, control);
    const ref::QuadratureResult L_shift = ref::TorsionalWaveAngularMomentum(w, c, t + 0.25L * period, control);
    // Faraday: line integrals of E = -v x B around the meridian cell.
    const ref::QuadratureResult e_out = ref::TorsionalWaveAngularEdgeEmf(w, {c.r_plus, c.theta_minus, c.theta_plus}, t, control);
    const ref::QuadratureResult e_in = ref::TorsionalWaveAngularEdgeEmf(w, {c.r_minus, c.theta_minus, c.theta_plus}, t, control);
    const ref::QuadratureResult e_hi = ref::TorsionalWaveRadialEdgeEmf(w, {c.theta_plus, c.r_minus, c.r_plus}, t, control);
    const ref::QuadratureResult e_lo = ref::TorsionalWaveRadialEdgeEmf(w, {c.theta_minus, c.r_minus, c.r_plus}, t, control);
    // Angular momentum: Maxwell-stress fluxes through the four faces.
    const ref::QuadratureResult g_out = ref::TorsionalWaveRadialFaceAngularMomentumFlux(w, {c.r_plus, c.theta_minus, c.theta_plus}, t, control);
    const ref::QuadratureResult g_in = ref::TorsionalWaveRadialFaceAngularMomentumFlux(w, {c.r_minus, c.theta_minus, c.theta_plus}, t, control);
    const ref::QuadratureResult g_hi = ref::TorsionalWaveAngularFaceAngularMomentumFlux(w, {c.theta_plus, c.r_minus, c.r_plus}, t, control);
    const ref::QuadratureResult g_lo = ref::TorsionalWaveAngularFaceAngularMomentumFlux(w, {c.theta_minus, c.r_minus, c.r_plus}, t, control);
    const bool converged = F_shift.converged() && L_shift.converged() && e_out.converged() && e_in.converged() &&
                           e_hi.converged() && e_lo.converged() && g_out.converged() && g_in.converged() &&
                           g_hi.converged() && g_lo.converged();
    gt::Check(converged, std::string(n.name) + ": cell, face and edge integrals converged");
    const long double faraday = omega * F_shift.estimate - (-(e_out.estimate - e_in.estimate) + (e_hi.estimate - e_lo.estimate));
    const long double faraday_scale = omega * F_shift.l1 + e_out.l1 + e_in.l1 + e_hi.l1 + e_lo.l1;
    gt::CheckLE(std::string(n.name) + ": Faraday law d/dt(toroidal flux) = -[EMF_theta]_r + [EMF_r]_theta / summed scales",
                std::fabs(faraday) / faraday_scale, 1.0e-14L, "cell evolution laws (Faraday, angular momentum) residual / summed scales");
    const long double torque = omega * L_shift.estimate + (g_out.estimate - g_in.estimate) + (g_hi.estimate - g_lo.estimate);
    const long double torque_scale = omega * L_shift.l1 + g_out.l1 + g_in.l1 + g_hi.l1 + g_lo.l1;
    gt::CheckLE(std::string(n.name) + ": angular momentum law d/dt(L_z) = -[G_r]_r - [G_theta]_theta / summed scales",
                std::fabs(torque) / torque_scale, 1.0e-14L, "cell evolution laws (Faraday, angular momentum) residual / summed scales");
  }
  // The quarter-period identity itself, against a numerical time derivative.
  {
    const ref::RingCell c = cells[0].cell;
    const ref::Estimate dF = ref::DifferentiateRichardson(
        [&](long double tt) { return ref::TorsionalWaveToroidalFlux(w, c, tt, control).estimate; }, t, 0.04L * period);
    const ref::Estimate dL = ref::DifferentiateRichardson(
        [&](long double tt) { return ref::TorsionalWaveAngularMomentum(w, c, tt, control).estimate; }, t, 0.04L * period);
    const ref::QuadratureResult F_shift = ref::TorsionalWaveToroidalFlux(w, c, t + 0.25L * period, control);
    const ref::QuadratureResult L_shift = ref::TorsionalWaveAngularMomentum(w, c, t + 0.25L * period, control);
    gt::CheckLE("numerical d/dt of the cell toroidal flux = omega * flux(t + T/4) / scale",
                std::fabs(dF.value - omega * F_shift.estimate) / (omega * F_shift.l1), 1.0e-12L);
    gt::CheckLE("numerical d/dt of the cell angular momentum = omega * L_z(t + T/4) / scale",
                std::fabs(dL.value - omega * L_shift.estimate) / (omega * L_shift.l1), 1.0e-12L);
  }
  // Polar details: the EMF along the axis and the stress flux through the
  // collapsed face vanish exactly.
  {
    const ref::QuadratureResult axis_emf = ref::TorsionalWaveRadialEdgeEmf(w, {0.0, a, 2.0 * a}, t, control);
    const ref::QuadratureResult axis_flux = ref::TorsionalWaveAngularFaceAngularMomentumFlux(w, {m_pi, a, 2.0 * a}, t, control);
    gt::Check(axis_emf.converged() && axis_emf.value == 0.0L && axis_flux.converged() && axis_flux.value == 0.0L,
              "on the axis: EMF along the radial edge and stress flux through the collapsed face are exactly 0");
  }
}

void TestLinearity(long double r0) {
  const ref::TorsionalWave plus = MakeWave(r0, 1.0e-4L), minus = MakeWave(r0, -1.0e-4L);
  const double a = static_cast<double>(r0);
  const ref::RingCell c{1.1 * a, 1.4 * a, 0.3, 0.8};
  const ref::QuadratureControl control = CellControl();
  const long double t = 1234.5L;
  const ref::QuadratureResult Lp = ref::TorsionalWaveAngularMomentum(plus, c, t, control);
  const ref::QuadratureResult Lm = ref::TorsionalWaveAngularMomentum(minus, c, t, control);
  const ref::QuadratureResult Fp = ref::TorsionalWaveToroidalFlux(plus, c, t, control);
  const ref::QuadratureResult Fm = ref::TorsionalWaveToroidalFlux(minus, c, t, control);
  gt::Check(Lp.converged() && Lm.converged() && Lp.value == -Lm.value && Fp.converged() && Fm.converged() &&
                Fp.value == -Fm.value && Lp.value != 0.0L && Fp.value != 0.0L,
            "eps -> -eps flips the cell angular momentum and toroidal flux exactly (bit for bit)",
            "L_z = " + gt::Sci(Lp.value) + " kg m^2 s^-1, flux = " + gt::Sci(Fp.value) + " Wb");
  // Refusals.
  const ref::ErrorKind bad = ref::ErrorKind::kInvalidInput;
  ref::TorsionalWave w = plus;
  w.rho_kg_m3 = 0.0L;
  GEOM_EXPECT_THROW(ref::TorsionalWaveAlfvenSpeed(w), bad, "wave with zero density refused");
  w = plus;
  w.r_max_m = -1.0L;
  GEOM_EXPECT_THROW(ref::TorsionalWaveAngularMomentum(w, c, 0.0L), bad, "wave with negative r_max refused");
  w = plus;
  w.k_rad_m = std::nanl("");
  GEOM_EXPECT_THROW(ref::TorsionalWaveToroidalFlux(w, c, 0.0L), bad, "wave with NaN wavenumber refused");
}

}  // namespace

int main() {
  const long double r0 = 7.0e8L;  // [m]
  const ref::TorsionalWave wave = MakeWave(r0, 1.0e-4L);
  TestFields(wave, r0);
  TestShellIntegrals(wave, r0);
  TestEvolutionLaws(wave, r0);
  TestLinearity(r0);
  return gt::Finish("geometry.torsional_wave");
}
