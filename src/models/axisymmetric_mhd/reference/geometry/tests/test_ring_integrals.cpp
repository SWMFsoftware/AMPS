// test_ring_integrals.cpp -- the generic adaptive integrators over ring
// cells, faces, meridian sections and edges (Part 2).
//
// Oracles:
//   * integrals of elementary fields with closed-form values over ordinary
//     cells, both polar caps and a cell across the equator;
//   * compact bumps inside a cell whose integrals are known exactly: a
//     polynomial bump (1 - rho^2)^m, a C-infinity bump exp(1 - 1/(1 - rho^2))
//     (its radial integral is 1 minus the Euler-Gompertz constant) and the
//     Gaussian ring of proposal v3, Section 12 item 2;
//   * additivity: per-cell integrals over a mesh add up to the integral over
//     the union;
//   * the reported error estimate bounds the actual error on convergence, and
//     every failure to converge is reported explicitly (status and NaN value).

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"
#include "geometry_test_support.hpp"
#include "ring_closed_forms.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

/// Gate on |integral - closed form| / L1 for smooth fields requested at
/// 1e-16 of L1 (the closed forms themselves carry a few epsilon).
constexpr long double kSmoothGate = 1.0e-15L;

/// The Euler-Gompertz constant delta = e E_1(1) = integral_0^inf e^-t/(1+t) dt
/// (OEIS A073003), to long double precision.  With u = 1 - rho^2 the radial
/// integral of the C-infinity bump is
///     2 integral_0^1 exp(1 - 1/(1 - rho^2)) rho drho = integral_0^1 e^(1 - 1/u) du = 1 - delta.
constexpr long double kEulerGompertz = 0.596347362323194074341078499369L;

ref::QuadratureControl SmoothControl() {
  ref::QuadratureControl c;
  c.rel_tol = 0.0L;
  c.rel_tol_l1 = 1.0e-16L;
  return c;
}

/// Records one comparison with a closed form; returns |error| / L1.
long double Compare(const ref::QuadratureResult& q, long double exact, bool* all_converged,
                    bool* all_honest) {
  if (!q.converged()) *all_converged = false;
  const long double err = std::fabs(q.estimate - exact);
  // Closed forms: allow 8 epsilon of the scale for their own rounding.
  if (!(err <= q.abs_error + 8.7e-19L * q.l1)) *all_honest = false;
  return err / q.l1;
}

void TestElementaryFields() {
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  struct Named {
    const char* name;
    ref::RingCell cell;
  };
  const Named cells[] = {
      {"ordinary cell 1..2 m, theta 0.4..1.4", {1.0L, 2.0L, 0.4L, 1.4L}},
      {"north polar cap 1.7e9..3.5e10 m, theta 0..0.3", {1.7e9L, 3.5e10L, 0.0L, 0.3L}},
      {"south polar cap 1..2 m, theta 2.6..M_PI", {1.0L, 2.0L, 2.6L, m_pi}},
      {"cell across the equator 3..4 m, theta 1.2..2.0", {3.0L, 4.0L, 1.2L, 2.0L}},
  };
  const ref::QuadratureControl control = SmoothControl();
  for (const Named& n : cells) {
    const ref::RingCell& c = n.cell;
    const long double two_pi = 2.0L * gt::TestPi();
    const gt::AngularIntegrals a = gt::ClosedAngularIntegrals(c.theta_minus, c.theta_plus);
    const gt::RadialIntegrals r = gt::ClosedRadialIntegrals(c.r_minus, c.r_plus);
    const long double L = c.r_minus;  // e-folding length of the exponential fields [m]
    const ref::MeridianPoint pm = ref::MakeMeridianPoint(1.0L, c.theta_minus);
    const ref::MeridianPoint pp = ref::MakeMeridianPoint(1.0L, c.theta_plus);
    // Antiderivatives used below:
    //   int r^2 e^(-r/L) dr = -L e^(-r/L) (r^2 + 2 L r + 2 L^2)
    //   int r   e^(-r/L) dr = -L e^(-r/L) (r + L)
    const auto e2 = [L](long double x) { return -L * std::exp(-x / L) * (x * x + 2.0L * L * x + 2.0L * L * L); };
    const auto e1 = [L](long double x) { return -L * std::exp(-x / L) * (x + L); };
    const long double log_ratio = std::log(c.r_plus / c.r_minus);

    bool converged = true, honest = true;
    long double worst = 0.0L;
    const auto track = [&](const ref::QuadratureResult& q, long double exact) {
      worst = std::fmax(worst, Compare(q, exact, &converged, &honest));
    };

    // Volume integrals (measure 2 pi r^2 sin(theta) dr dtheta).
    track(ref::IntegrateCellVolume(
              c, ref::ScalarField([](long double rr, long double th) { return rr * rr * std::cos(th) * std::cos(th); }),
              control),
          two_pi * (r.d5 / 5.0L) * (a.sin1 - a.sin3));  // cos^2 sin = sin - sin^3
    track(ref::IntegrateCellVolume(
              c, ref::PointField([L](const ref::MeridianPoint& p) { return std::exp(-p.r / L) * p.sin_theta; }),
              control),
          two_pi * (e2(c.r_plus) - e2(c.r_minus)) * a.sin2);
    track(ref::IntegrateCellVolume(
              c, ref::PointField([](const ref::MeridianPoint& p) { return p.z / (p.r * p.r * p.r); }), control),
          two_pi * r.d1 * a.sin_cos);  // cos(theta)/r^2 * r^2 sin(theta)

    // Meridian section (measure r dr dtheta).
    track(ref::IntegrateMeridianSection(
              c, ref::ScalarField([](long double rr, long double) { return 1.0L / (rr * rr); }), control),
          log_ratio * a.width);
    track(ref::IntegrateMeridianSection(
              c, ref::PointField([](const ref::MeridianPoint& p) { return p.z; }), control),
          (r.d3 / 3.0L) * a.cos1);

    // Radial faces (measure 2 pi r^2 sin(theta) dtheta) at both radii.
    for (long double rf : {c.r_minus, c.r_plus}) {
      const ref::RadialFace f{rf, c.theta_minus, c.theta_plus};
      track(ref::IntegrateRadialFace(f, ref::PointField([](const ref::MeridianPoint& p) { return p.cos_theta; }),
                                     control),
            two_pi * rf * rf * a.sin_cos);
      track(ref::IntegrateRadialFace(
                f, ref::ScalarField([](long double, long double th) { return std::exp(std::cos(th)); }), control),
            two_pi * rf * rf * (std::exp(pm.cos_theta) - std::exp(pp.cos_theta)));
      // Angular edge = the same arc (measure r dtheta).
      track(ref::IntegrateAngularEdge(f, ref::PointField([](const ref::MeridianPoint& p) { return p.R; }), control),
            rf * rf * a.sin1);
      track(ref::IntegrateAngularEdge(f, ref::ScalarField([](long double, long double) { return 1.0L; }), control),
            rf * a.width);
    }

    // Angular faces (measure 2 pi r sin(theta) dr) and radial edges (dr).
    for (long double tf : {c.theta_minus, c.theta_plus}) {
      const ref::AngularFace f{tf, c.r_minus, c.r_plus};
      const ref::MeridianPoint pf = ref::MakeMeridianPoint(1.0L, tf);
      if (!ref::IsOnAxis(tf)) {
        track(ref::IntegrateAngularFace(f, ref::ScalarField([](long double rr, long double) { return rr * rr; }),
                                        control),
              two_pi * pf.sin_theta * (r.d4 / 4.0L));
        track(ref::IntegrateAngularFace(
                  f, ref::PointField([L](const ref::MeridianPoint& p) { return std::exp(-p.r / L); }), control),
              two_pi * pf.sin_theta * (e1(c.r_plus) - e1(c.r_minus)));
      }
      // Radial edges exist on the axis too: z = +-r there.
      track(ref::IntegrateRadialEdge(f, ref::ScalarField([](long double rr, long double) { return 1.0L / rr; }),
                                     control),
            log_ratio);
      track(ref::IntegrateRadialEdge(f, ref::PointField([](const ref::MeridianPoint& p) { return p.z; }), control),
            pf.cos_theta * r.d2 / 2.0L);
    }

    gt::Check(converged, std::string(n.name) + ": all volume, section, face and edge integrals converged");
    gt::CheckLE(std::string(n.name) + ": elementary fields vs closed forms, / L1", worst, kSmoothGate,
                "elementary fields over cells, faces and edges vs closed forms, error / L1");
    gt::Check(honest, std::string(n.name) + ": error estimates bound the actual errors");
  }

  // The two forms of the integrand give the same number.
  {
    const ref::RingCell c{1.0L, 2.0L, 0.4L, 1.4L};
    const ref::QuadratureResult a = ref::IntegrateCellVolume(
        c, ref::ScalarField([](long double rr, long double th) { return rr * std::sin(th); }), control);
    const ref::QuadratureResult b =
        ref::IntegrateCellVolume(c, ref::PointField([](const ref::MeridianPoint& p) { return p.R; }), control);
    gt::CheckLE("f(r, theta) and f(MeridianPoint) forms agree", gt::RelErr(a.value, b.value), 4.0e-19L);
  }
}

/// A disc of radius a centred at (R0, z0) in the meridian plane.
struct Disc {
  long double R0, z0, a;
  long double Rho2(const ref::MeridianPoint& p) const {
    const long double dR = (p.R - R0) / a, dz = (p.z - z0) / a;
    return dR * dR + dz * dz;
  }
};

void TestCompactBumps() {
  const long double pi = gt::TestPi();
  // One cell that contains the whole bump: r in [1, 2] m, theta in [0.4, 1.4].
  const ref::RingCell cell{1.0L, 2.0L, 0.4L, 1.4L};
  const Disc disc{1.2L, 0.8L, 0.2L};  // |centre| = 1.44 m, theta = 0.98 rad: well inside

  // Polynomial bump (1 - rho^2)^m: five continuous derivatives for m = 6.
  //   volume integral  = 2 pi R0 * pi a^2/(m+1)   (the R-weighted disc integral)
  //   section integral = pi a^2/(m+1)
  {
    const int m = 6;
    const ref::PointField bump = [disc, m](const ref::MeridianPoint& p) {
      const long double q = 1.0L - disc.Rho2(p);
      return q > 0.0L ? std::pow(q, m) : 0.0L;
    };
    ref::QuadratureControl c;
    c.rel_tol = 1.0e-12L;
    const long double section_exact = pi * disc.a * disc.a / (m + 1);
    const ref::QuadratureResult v = ref::IntegrateCellVolume(cell, bump, c);
    const ref::QuadratureResult s = ref::IntegrateMeridianSection(cell, bump, c);
    gt::Check(v.converged() && s.converged(), "polynomial bump (1-rho^2)^6 inside a cell: converged at 1e-12",
              std::to_string(v.evaluations) + " + " + std::to_string(s.evaluations) + " evaluations, " +
                  std::to_string(v.panels) + " + " + std::to_string(s.panels) + " panels");
    const long double ev = gt::RelErr(v.estimate, 2.0L * pi * disc.R0 * section_exact);
    const long double es = gt::RelErr(s.estimate, section_exact);
    gt::CheckLE("polynomial bump: volume integral vs 2 pi^2 R0 a^2/(m+1)", ev, 1.0e-12L,
                "compact bumps inside a cell, rel err (requested 1e-12)");
    gt::CheckLE("polynomial bump: meridian-section integral vs pi a^2/(m+1)", es, 1.0e-12L,
                "compact bumps inside a cell, rel err (requested 1e-12)");
    gt::Check(ev * std::fabs(v.estimate) <= v.abs_error && es * std::fabs(s.estimate) <= s.abs_error,
              "polynomial bump: error estimates bound the actual errors",
              "volume: actual " + gt::Sci(ev * std::fabs(v.estimate)) + ", estimate " + gt::Sci(v.abs_error));
  }

  // C-infinity bump exp(1 - 1/(1 - rho^2)).
  {
    const ref::PointField bump = [disc](const ref::MeridianPoint& p) {
      const long double q = 1.0L - disc.Rho2(p);
      return q > 0.0L ? std::exp(1.0L - 1.0L / q) : 0.0L;
    };
    // Its radial integral by the 1-D engine, and against the literature value.
    ref::QuadratureControl c1;
    c1.rel_tol = 1.0e-16L;
    const ref::QuadratureResult j = ref::Integrate1D(
        [](long double u) { return u > 0.0L ? std::exp(1.0L - 1.0L / u) : 0.0L; }, 0.0L, 1.0L, c1);
    gt::Check(j.converged(), "integral_0^1 e^(1-1/u) du converged");
    gt::CheckLE("integral_0^1 e^(1-1/u) du vs 1 - (Euler-Gompertz constant)",
                gt::RelErr(j.estimate, 1.0L - kEulerGompertz), 1.0e-15L);
    ref::QuadratureControl c;
    c.rel_tol = 1.0e-12L;
    const long double section_exact = pi * disc.a * disc.a * (1.0L - kEulerGompertz);
    const ref::QuadratureResult v = ref::IntegrateCellVolume(cell, bump, c);
    const ref::QuadratureResult s = ref::IntegrateMeridianSection(cell, bump, c);
    gt::Check(v.converged() && s.converged(), "C-infinity bump inside a cell: converged at 1e-12",
              std::to_string(v.evaluations) + " + " + std::to_string(s.evaluations) + " evaluations");
    const long double ev = gt::RelErr(v.estimate, 2.0L * pi * disc.R0 * section_exact);
    const long double es = gt::RelErr(s.estimate, section_exact);
    gt::CheckLE("C-infinity bump: volume integral vs 2 pi^2 R0 a^2 (1 - delta)", ev, 1.0e-12L,
                "compact bumps inside a cell, rel err (requested 1e-12)");
    gt::CheckLE("C-infinity bump: meridian-section integral vs pi a^2 (1 - delta)", es, 1.0e-12L,
                "compact bumps inside a cell, rel err (requested 1e-12)");
    gt::Check(ev * std::fabs(v.estimate) <= v.abs_error && es * std::fabs(s.estimate) <= s.abs_error,
              "C-infinity bump: error estimates bound the actual errors");
  }

  // A bump much narrower than the cell: found once the initial subdivision
  // resolves it (a = 0.02 m in a cell of 1 m x ~1.4 m).
  {
    const Disc small{1.2L, 0.8L, 0.02L};
    const int m = 6;
    const ref::PointField bump = [small, m](const ref::MeridianPoint& p) {
      const long double q = 1.0L - small.Rho2(p);
      return q > 0.0L ? std::pow(q, m) : 0.0L;
    };
    ref::QuadratureControl c;
    c.rel_tol = 1.0e-10L;
    c.initial_panels = 16;
    const ref::QuadratureResult s = ref::IntegrateMeridianSection(cell, bump, c);
    const long double exact = pi * small.a * small.a / (m + 1);
    gt::Check(s.converged(), "narrow bump (a = 0.02 m) with initial_panels = 16: converged at 1e-10",
              std::to_string(s.evaluations) + " evaluations, " + std::to_string(s.panels) + " panels");
    gt::CheckLE("narrow bump: meridian-section integral vs pi a^2/(m+1)", gt::RelErr(s.estimate, exact),
                1.0e-10L);
  }

  // Random bumps of finite smoothness, (1 - rho^2)^m with m = 2..6, anywhere
  // inside the cell (so that the kink along the bump edge crosses the panels
  // at arbitrary positions and angles).  Every result must satisfy "actual
  // error <= reported estimate"; a plain two-level estimate failed this in
  // about 2 % of such cases, by factors up to 1e4.
  {
    gt::Random rng(902922080503ull);
    int cases = 0, converged = 0, dishonest = 0, beyond_tolerance = 0;
    long double worst = 0.0L;
    const long double rel_tol = 1.0e-6L;
    for (int i = 0; i < 40; ++i) {
      const long double a = rng.LogUniform(0.03L, 0.15L);
      const long double rc = 1.0L + a + (1.0L - 2.0L * a) * rng.Uniform();
      const long double half_angle = 1.05L * a / rc;
      const long double tc = 0.4L + half_angle + (1.0L - 2.0L * half_angle) * rng.Uniform();
      const Disc random_disc{rc * std::sin(tc), rc * std::cos(tc), a};
      const int m = 2 + static_cast<int>(5.0L * rng.Uniform());
      const ref::PointField bump = [random_disc, m](const ref::MeridianPoint& p) {
        const long double q = 1.0L - random_disc.Rho2(p);
        return q > 0.0L ? std::pow(q, m) : 0.0L;
      };
      ref::QuadratureControl c;
      c.rel_tol = rel_tol;
      c.initial_panels = 8;  // panels of 0.125 m: every bump is sampled
      const ref::QuadratureResult s = ref::IntegrateMeridianSection(cell, bump, c);
      const long double exact = pi * a * a / (m + 1);
      const long double err = std::fabs(s.estimate - exact);
      ++cases;
      if (s.converged()) {
        ++converged;
        if (err > rel_tol * exact) ++beyond_tolerance;
      }
      if (err > s.abs_error) ++dishonest;
      if (s.abs_error > 0.0L) worst = std::fmax(worst, err / s.abs_error);
    }
    gt::Check(dishonest == 0 && beyond_tolerance == 0,
              "40 random bumps (1-rho^2)^m, m = 2..6, at 1e-6: actual error <= reported estimate in every case",
              std::to_string(converged) + " of " + std::to_string(cases) + " converged, " +
                  std::to_string(dishonest) + " with an understated error");
    gt::CheckLE("random bumps: worst actual error / reported estimate", worst, 1.0L,
                "random compact bumps: actual error / reported estimate");
  }

  // The Gaussian ring of Section 12 item 2: centre (R, z) = (1.4, 0.5) r0,
  // sigma = 0.04 r0, in the shell r0 <= r <= 2 r0 (r0 = 1 m).  Its integral
  // over all space is 2 pi R0 * 2 pi sigma^2; the shell boundaries are more
  // than 12 sigma away, so the truncated tails are below e^-72 relative.
  {
    const long double R0 = 1.4L, z0 = 0.5L, sigma = 0.04L;
    const ref::PointField gauss = [=](const ref::MeridianPoint& p) {
      const long double dR = p.R - R0, dz = p.z - z0;
      return std::exp(-(dR * dR + dz * dz) / (2.0L * sigma * sigma));
    };
    const long double exact = 2.0L * pi * R0 * 2.0L * pi * sigma * sigma;
    // (a) cell by cell on a 16 x 32 mesh of the shell, default panels.
    ref::QuadratureControl c;
    c.rel_tol = 0.0L;
    c.rel_tol_l1 = 1.0e-13L;
    c.abs_tol = 1.0e-16L * exact;  // cells that see only the far tail
    const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
    long double sum = 0.0L, compensation = 0.0L, sum_error = 0.0L;
    bool converged = true;
    std::int64_t evaluations = 0;
    for (int i = 0; i < 16; ++i) {
      for (int k = 0; k < 32; ++k) {
        const ref::RingCell mesh_cell{1.0 + i / 16.0, 1.0 + (i + 1) / 16.0, k == 0 ? 0.0 : m_pi * k / 32,
                                      k == 31 ? m_pi : m_pi * (k + 1) / 32};
        const ref::QuadratureResult q = ref::IntegrateCellVolume(mesh_cell, gauss, c);
        converged = converged && q.converged();
        evaluations += q.evaluations;
        sum_error += q.abs_error;
        const long double t = sum + q.estimate;  // Neumaier
        compensation += std::fabs(sum) >= std::fabs(q.estimate) ? (sum - t) + q.estimate : (q.estimate - t) + sum;
        sum = t;
      }
    }
    sum += compensation;
    gt::Check(converged, "Gaussian ring (Section 12): 512 per-cell volume integrals converged",
              std::to_string(evaluations) + " evaluations");
    gt::CheckLE("Gaussian ring: sum of per-cell integrals vs 4 pi^2 R0 sigma^2", gt::RelErr(sum, exact),
                1.0e-13L, "Gaussian ring of Section 12, rel err");
    gt::Check(std::fabs(sum - exact) <= sum_error, "Gaussian ring: summed error estimates bound the actual error",
              "actual " + gt::Sci(std::fabs(sum - exact)) + ", estimate " + gt::Sci(sum_error));
    // (b) the whole shell as one cell, with the initial subdivision resolving sigma.
    ref::QuadratureControl whole;
    whole.rel_tol = 1.0e-13L;
    whole.initial_panels = 8;
    const ref::QuadratureResult q = ref::IntegrateCellVolume({1.0L, 2.0L, 0.0L, m_pi}, gauss, whole);
    gt::Check(q.converged(), "Gaussian ring: whole shell as one cell, initial_panels = 8, converged",
              std::to_string(q.evaluations) + " evaluations, " + std::to_string(q.panels) + " panels");
    gt::CheckLE("Gaussian ring: whole-shell integral vs 4 pi^2 R0 sigma^2", gt::RelErr(q.estimate, exact),
                1.0e-13L, "Gaussian ring of Section 12, rel err");
  }
}

void TestToleranceLadder2D() {
  // f = exp(-r) sin(theta) cos(3 theta + 1): the reference is the same
  // integral at the tightest tolerance with a different order (20 instead of
  // 12), i.e. different nodes.
  const ref::RingCell c{1.0L, 3.0L, 0.2L, 2.9L};
  const ref::PointField f = [](const ref::MeridianPoint& p) {
    return std::exp(-p.r) * p.sin_theta * std::cos(3.0L * p.theta + 1.0L);
  };
  ref::QuadratureControl reference_control;
  reference_control.rel_tol = 0.0L;
  reference_control.rel_tol_l1 = 1.0e-17L;
  reference_control.order = 20;
  const ref::QuadratureResult reference = ref::IntegrateCellVolume(c, f, reference_control);
  gt::Check(reference.converged(), "2-D ladder: order-20 reference converged at 1e-17 of L1");
  bool all_ok = true;
  long double worst_ratio = 0.0L;
  std::int64_t first = 0, last = 0;
  for (int e = 3; e <= 16; ++e) {
    ref::QuadratureControl control;
    control.rel_tol = 0.0L;
    control.rel_tol_l1 = std::pow(10.0L, -e);
    const ref::QuadratureResult q = ref::IntegrateCellVolume(c, f, control);
    const long double err = std::fabs(q.estimate - reference.estimate);
    const long double target = control.rel_tol_l1 * q.l1;
    if (!q.converged() || !(q.abs_error <= target) || !(err <= q.abs_error + reference.abs_error)) all_ok = false;
    worst_ratio = std::fmax(worst_ratio, err / target);
    if (e == 3) first = q.evaluations;
    last = q.evaluations;
  }
  gt::Check(all_ok, "2-D tolerance ladder 1e-3..1e-16 (order 12): converged, estimate <= tolerance, actual <= estimate",
            std::to_string(first) + " -> " + std::to_string(last) + " evaluations");
  gt::CheckLE("2-D tolerance ladder: actual error / requested tolerance", worst_ratio, 1.0L,
              "2-D tolerance ladder, actual error / requested tolerance");
}

void TestFailureReporting() {
  const ref::RingCell cell{1.0L, 2.0L, 0.4L, 1.4L};
  const Disc disc{1.2L, 0.8L, 0.2L};
  const long double pi = gt::TestPi();
  // Indicator of a disc: a jump across a curve.  A tensor rule converges only
  // linearly on it, so a tight tolerance must end in an explicit failure ...
  const ref::PointField indicator = [disc](const ref::MeridianPoint& p) {
    return disc.Rho2(p) < 1.0L ? 1.0L : 0.0L;
  };
  {
    ref::QuadratureControl tight;
    tight.rel_tol = 1.0e-12L;
    tight.max_evaluations = 200000;
    const ref::QuadratureResult q = ref::IntegrateMeridianSection(cell, indicator, tight);
    gt::Check(q.status == ref::QuadratureStatus::kMaxEvaluations && std::isnan(q.value) &&
                  std::isfinite(q.estimate),
              "discontinuous field at 1e-12 with 2e5 evaluations: MAX_EVALUATIONS, value NaN",
              "best estimate " + gt::Full(q.estimate) + " +/- " + gt::Sci(q.abs_error) + " (exact " +
                  gt::Full(pi * disc.a * disc.a) + ")");
    gt::Check(std::fabs(q.estimate - pi * disc.a * disc.a) <= q.abs_error,
              "discontinuous field: the error estimate of the failed result still bounds the actual error");
    bool threw = false;
    try {
      (void)ref::ValueOrThrow(q, "test");
    } catch (const ref::ReferenceError& e) {
      threw = e.kind() == ref::ErrorKind::kConvergenceFailure;
    }
    gt::Check(threw, "ValueOrThrow turns the failed result into ReferenceError(CONVERGENCE_FAILURE)");
  }
  // ... and an honest answer at a loose one.
  {
    ref::QuadratureControl loose;
    loose.rel_tol = 2.0e-2L;
    const ref::QuadratureResult q = ref::IntegrateMeridianSection(cell, indicator, loose);
    const long double err = std::fabs(q.estimate - pi * disc.a * disc.a);
    gt::Check(q.converged() && err <= q.abs_error && q.abs_error <= 2.0e-2L * std::fabs(q.estimate),
              "discontinuous field at 2e-2: converged with an honest estimate",
              "actual " + gt::Sci(err) + ", estimate " + gt::Sci(q.abs_error) + ", " +
                  std::to_string(q.evaluations) + " evaluations");
  }
  // Non-finite field values.
  {
    const ref::QuadratureResult q = ref::IntegrateCellVolume(
        cell, ref::ScalarField([](long double rr, long double) { return std::sqrt(1.5L - rr); }));
    gt::Check(q.status == ref::QuadratureStatus::kNonFiniteIntegrand && std::isnan(q.value) &&
                  std::isnan(q.estimate),
              "field returning NaN in part of the cell: NON_FINITE_INTEGRAND, value and estimate NaN");
  }
  // Tolerance below the rounding allowance.
  {
    ref::QuadratureControl impossible;
    impossible.rel_tol = 1.0e-19L;
    const ref::QuadratureResult q = ref::IntegrateCellVolume(
        cell, ref::ScalarField([](long double rr, long double) { return rr; }), impossible);
    gt::Check(q.status == ref::QuadratureStatus::kRoundoffLimited && std::isnan(q.value),
              "volume integral at rel_tol 1e-19: ROUNDOFF_LIMITED, value NaN",
              "best estimate " + gt::Full(q.estimate) + " +/- " + gt::Sci(q.abs_error));
  }
  // A field that is singular on the axis but integrable against the measure
  // (cot(theta)/r over a polar cap) converges when the cell sides are not
  // sampled (sample_limits = false): nodes are never on the axis.
  {
    const ref::RingCell cap{1.0L, 2.0L, 0.0L, 0.5L};
    ref::QuadratureControl open = SmoothControl();
    open.sample_limits = false;
    const ref::QuadratureResult q = ref::IntegrateCellVolume(
        cap, ref::PointField([](const ref::MeridianPoint& p) { return p.cos_theta / (p.sin_theta * p.r); }),
        open);
    // With the default (sides sampled, the axis taken as zero measure) the
    // same field does not converge: it is refused, not integrated wrongly.
    ref::QuadratureControl sampled = SmoothControl();
    sampled.max_evaluations = 50000;
    const ref::QuadratureResult refused = ref::IntegrateCellVolume(
        cap, ref::PointField([](const ref::MeridianPoint& p) { return p.cos_theta / (p.sin_theta * p.r); }),
        sampled);
    gt::Check(!refused.converged() && std::isnan(refused.value),
              "cot(theta)/r over a polar cap with the sides sampled: reported as a failure",
              std::string("status ") + ref::ToString(refused.status));
    const long double exact = gt::TestPi() * 3.0L * std::sin(0.5L);  // pi (r+^2 - r-^2) sin(theta+)
    gt::Check(q.converged(), "cot(theta)/r over a polar cap (singular field, regular integrand): converged");
    gt::CheckLE("cot(theta)/r over a polar cap vs pi (r+^2 - r-^2) sin(theta+)", gt::RelErr(q.estimate, exact),
                kSmoothGate);
  }
  // Invalid requests.
  const ref::ScalarField one = [](long double, long double) { return 1.0L; };
  const ref::ErrorKind bad = ref::ErrorKind::kInvalidInput;
  GEOM_EXPECT_THROW(ref::IntegrateCellVolume({2.0L, 1.0L, 0.1L, 0.2L}, one), bad, "volume integral over an invalid cell refused");
  GEOM_EXPECT_THROW(ref::IntegrateMeridianSection({1.0L, 2.0L, 0.3L, 0.2L}, one), bad,
                    "section integral over an invalid cell refused");
  GEOM_EXPECT_THROW(ref::IntegrateRadialFace({-1.0L, 0.1L, 0.2L}, one), bad, "radial-face integral at r < 0 refused");
  GEOM_EXPECT_THROW(ref::IntegrateAngularFace({3.5L, 1.0L, 2.0L}, one), bad, "angular-face integral at theta > pi refused");
  GEOM_EXPECT_THROW(ref::IntegrateRadialEdge({0.5L, 2.0L, 1.0L}, one), bad, "radial-edge integral with reversed radii refused");
  GEOM_EXPECT_THROW(ref::IntegrateAngularEdge({1.0L, 0.2L, 0.2L}, one), bad, "angular-edge integral of zero length refused");
  GEOM_EXPECT_THROW(ref::IntegrateCellVolume({1.0L, 2.0L, 0.1L, 0.2L}, ref::ScalarField()), bad,
                    "empty field callable refused");
  {
    ref::QuadratureControl small;
    small.max_evaluations = 500;  // below 5 * 12 * (12 + 4) = 960
    GEOM_EXPECT_THROW(ref::IntegrateCellVolume({1.0L, 2.0L, 0.1L, 0.2L}, one, small), bad,
                      "2-D budget below the initial pass refused");
  }
}

}  // namespace

int main() {
  TestElementaryFields();
  TestCompactBumps();
  TestToleranceLadder2D();
  TestFailureReporting();
  return gt::Finish("geometry.ring_integrals");
}
