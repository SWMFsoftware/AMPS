// test_linear_ring.cpp -- check (d), part 3: the finite-volume solver against
// an analytic solution of the ring problem itself.
//
// For a small amplitude the magnetic-ring problem is linear and has the
// Hankel-Fourier solution of linear_ring.hpp (a superposition of the fast and
// slow eigenmodes verified in test_operators/test_bessel_mode, evaluated by
// quadrature, with no mesh and no time stepping).  The test compares exactly
// the delivered quantities: the 32 x 32 conservative bin integrals of all
// seven perturbations and the time-integrated flank transport.
//
//   1. The spectral solution at t = 0 reproduces the closed-form bin
//      integrals of the Gaussian overpressure; all other bins vanish.
//   2. Its quadrature is converged: default against refined controls.
//   3. Conservation at t_end over a region that contains the whole pulse
//      ([0.9, 1.9] x [0, 1] r0: the fast front is 10 sigma inside it; the
//      comparison window itself is left by about 1e-4 of the pulse, which is
//      reported): the integrals of delta rho and delta B_z vanish, that of
//      delta E equals its initial value, that of rho v_z vanishes.
//   4. The finite-volume response per unit amplitude, [q(+eps) - q(-eps)]/(2 eps)
//      with eps = 1e-4 (odd nonlinear terms are O(eps^2) = 1e-8 relative),
//      converges to the spectral solution at the formal order of the scheme.
//      Gates: sum|difference| / sum|linear| <= 2e-3 at 128 cells per r0 and
//      <= 1e-4 at 256, observed order >= 3.5; with --fine also <= 5e-6 at 512.
//      The flank energy and mass transports obey the same gates.
// A control with the flank normal reversed / a 1 % wrong sound speed in the
// spectral solution shows that the comparison can fail.
//
// Options: --quick (coarse meshes, order gates not run), --fine (adds the
// 512 cells per r0 comparison, about one minute).

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/linear_ring.hpp"
#include "amps_mhd_reference_cylindrical/ring_problem.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

const double kPi = std::acos(-1.0);

/// sum |a - b| / sum |b| for quantity q.
double RelDiff(const std::vector<cyl::RingBin>& a, const std::vector<cyl::RingBin>& b, int q) {
  cyl::CompensatedSum diff, norm;
  for (std::size_t k = 0; k < b.size(); ++k) {
    diff.Add(std::fabs(a[k].integral[static_cast<std::size_t>(q)] -
                       b[k].integral[static_cast<std::size_t>(q)]));
    norm.Add(std::fabs(b[k].integral[static_cast<std::size_t>(q)]));
  }
  return diff.value() / norm.value();
}

double Sum(const std::vector<cyl::RingBin>& a, int q) {
  cyl::CompensatedSum s;
  for (const cyl::RingBin& b : a) s.Add(b.integral[static_cast<std::size_t>(q)]);
  return s.value();
}

struct Response {
  std::vector<cyl::RingBin> bins;
  double flank_inner_energy = 0.0, flank_outer_energy = 0.0;
  double flank_inner_mass = 0.0, flank_outer_mass = 0.0;
  bool self_checks_ok = true;
};

/// Finite-volume response per unit amplitude at `cells` cells per r0.
Response FiniteVolumeResponse(int cells, double eps) {
  cyl::RingConfig c;
  c.cells_per_r0 = cells;
  c.amplitude = eps;
  const cyl::RingResult plus = cyl::RunRing(c);
  c.amplitude = -eps;
  const cyl::RingResult minus = cyl::RunRing(c);
  Response r;
  r.bins = plus.bins;
  for (std::size_t k = 0; k < r.bins.size(); ++k)
    for (int q = 0; q < cyl::kRingQuantities; ++q)
      r.bins[k].integral[static_cast<std::size_t>(q)] =
          (plus.bins[k].integral[static_cast<std::size_t>(q)] -
           minus.bins[k].integral[static_cast<std::size_t>(q)]) / (2.0 * eps);
  r.flank_inner_energy = (plus.flank_inner.energy_J - minus.flank_inner.energy_J) / (2.0 * eps);
  r.flank_outer_energy = (plus.flank_outer.energy_J - minus.flank_outer.energy_J) / (2.0 * eps);
  r.flank_inner_mass = (plus.flank_inner.mass_kg - minus.flank_inner.mass_kg) / (2.0 * eps);
  r.flank_outer_mass = (plus.flank_outer.mass_kg - minus.flank_outer.mass_kg) / (2.0 * eps);
  r.self_checks_ok = plus.failed_checks.empty() && minus.failed_checks.empty();
  return r;
}

/// Largest of the seven bin differences and the four flank differences.
double WorstDifference(const Response& fv, const cyl::LinearRingResult& lin, std::string& detail) {
  double worst = 0.0;
  detail.clear();
  for (int q = 0; q < cyl::kRingQuantities; ++q) {
    const double d = RelDiff(fv.bins, lin.bins, q);
    detail += std::string(" ") + cyl::RingQuantityNames()[static_cast<std::size_t>(q)] + " " +
              Reporter::Num(d);
    worst = std::fmax(worst, d);
  }
  const double f[4] = {
      std::fabs(fv.flank_inner_energy / lin.flank_inner_energy_J - 1.0),
      std::fabs(fv.flank_outer_energy / lin.flank_outer_energy_J - 1.0),
      std::fabs(fv.flank_inner_mass / lin.flank_inner_mass_kg - 1.0),
      std::fabs(fv.flank_outer_mass / lin.flank_outer_mass_kg - 1.0)};
  detail += " flankE_in " + Reporter::Num(f[0]) + " flankE_out " + Reporter::Num(f[1]) +
            " flankM_in " + Reporter::Num(f[2]) + " flankM_out " + Reporter::Num(f[3]);
  for (double v : f) worst = std::fmax(worst, v);
  return worst;
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  bool fine = false;
  for (int i = 1; i < argc; ++i)
    if (std::strcmp(argv[i], "--fine") == 0) fine = true;
  Reporter rep;
  const cyl::RingConfig c;  // magnetic-ring-1 defaults
  const double t_end = cyl::RingEndTime_s(c);
  const double p0 = cyl::RingPressure_Pa(c);

  // ---- 1. t = 0 against the closed form ----
  {
    const cyl::LinearRingResult l0 = cyl::SolveLinearRing(c, 0.0);
    const double s = c.sigma * c.r0_m, rc = c.ring_r * c.r0_m, zc = c.ring_z * c.r0_m;
    const double root = s * std::sqrt(2.0);
    cyl::CompensatedSum diff, norm;
    for (const cyl::RingBin& b : l0.bins) {
      const double gr = rc * s * std::sqrt(kPi / 2.0) *
                            (std::erf((b.r_hi_m - rc) / root) - std::erf((b.r_lo_m - rc) / root)) -
                        s * s * (std::exp(-(b.r_hi_m - rc) * (b.r_hi_m - rc) / (2.0 * s * s)) -
                                 std::exp(-(b.r_lo_m - rc) * (b.r_lo_m - rc) / (2.0 * s * s)));
      const double gz = s * std::sqrt(kPi / 2.0) *
                        (std::erf((b.z_hi_m - zc) / root) - std::erf((b.z_lo_m - zc) / root));
      const double exact = 2.0 * kPi * p0 * gr * gz;
      diff.Add(std::fabs(b.integral[cyl::kRingPressure] - exact));
      norm.Add(std::fabs(exact));
    }
    rep.AtMost("linear solution at t = 0: bins of dp against the closed form",
               diff.value() / norm.value(), 1e-10);
    double others = 0.0;
    for (int q : {cyl::kRingMomentumR, cyl::kRingMomentumZ, cyl::kRingFieldR, cyl::kRingFieldZ,
                  cyl::kRingDensity})
      others = std::fmax(others, l0.norm[static_cast<std::size_t>(q)]);
    // Scales: norm of dp is 0.12 J per unit amplitude; the other quantities
    // have norms 1e-4 .. 0.1 at t_end.
    rep.AtMost("linear solution at t = 0: all other bins vanish (largest norm)", others, 1e-13);
  }

  // ---- 2. quadrature convergence, 3. conservation ----
  const cyl::LinearRingResult lin = cyl::SolveLinearRing(c, t_end);
  rep.Info("spectral quadrature: " + std::to_string(lin.k_points) + " k points, " +
           std::to_string(lin.kappa_points) + " kappa points, " +
           std::to_string(lin.radial_points) + " radial points");
  {
    cyl::LinearRingOptions o;
    if (quick) {
      // Different but not costlier controls.
      o.panel_phase_rad = 2.0;
      o.grading_levels = 0;
      o.gauss_points = 6;
    } else {
      o.cutoff_sigmas = 10.0;
      o.radial_extent_sigmas = 9.0;
      o.panel_phase_rad = 1.7;
      o.gauss_points = 10;
      o.grading_levels = 0;
      o.bin_gauss_points = 8;
    }
    const cyl::LinearRingResult refined = cyl::SolveLinearRing(c, t_end, o);
    double worst = 0.0;
    for (int q = 0; q < cyl::kRingQuantities; ++q)
      worst = std::fmax(worst, RelDiff(lin.bins, refined.bins, q));
    worst = std::fmax(worst,
                      std::fabs(lin.flank_inner_energy_J / refined.flank_inner_energy_J - 1.0));
    worst = std::fmax(worst,
                      std::fabs(lin.flank_outer_energy_J / refined.flank_outer_energy_J - 1.0));
    rep.AtMost("linear solution: default against independent quadrature controls", worst, 1e-9);
  }
  {
    // Fraction of the pulse outside the comparison window at t_end (the fast
    // front is only 3.75 sigma from the window edge): information.
    const cyl::LinearRingResult l0 = cyl::SolveLinearRing(c, 0.0);
    rep.Info("comparison window at t_end: sum(drho)/N = " +
             Reporter::Num(Sum(lin.bins, cyl::kRingDensity) / lin.norm[cyl::kRingDensity]) +
             ", sum(dE)/sum(dE at t=0) - 1 = " +
             Reporter::Num(Sum(lin.bins, cyl::kRingEnergy) / Sum(l0.bins, cyl::kRingEnergy) -
                           1.0) +
             " (the pulse tail leaves the window)");
    // Conservation over a region containing the whole pulse.
    cyl::RingConfig wide = c;
    wide.window_r_lo = 0.9;
    wide.window_r_hi = 1.9;
    wide.window_z_lo = 0.0;
    wide.window_z_hi = 1.0;
    wide.bins_r = 4;
    wide.bins_z = 4;
    const cyl::LinearRingResult w0 = cyl::SolveLinearRing(wide, 0.0);
    const cyl::LinearRingResult w1 = cyl::SolveLinearRing(wide, t_end);
    rep.AtMost("linear solution: integral of drho over [0.9,1.9]x[0,1] vanishes (mass)",
               std::fabs(Sum(w1.bins, cyl::kRingDensity)) / w1.norm[cyl::kRingDensity], 1e-9);
    rep.AtMost("linear solution: integral of dBz over [0.9,1.9]x[0,1] vanishes (axial flux)",
               std::fabs(Sum(w1.bins, cyl::kRingFieldZ)) / w1.norm[cyl::kRingFieldZ], 1e-9);
    rep.AtMost("linear solution: integral of rho v_z vanishes (symmetry)",
               std::fabs(Sum(w1.bins, cyl::kRingMomentumZ)) / w1.norm[cyl::kRingMomentumZ],
               1e-9);
    rep.AtMost("linear solution: integral of dE over [0.9,1.9]x[0,1] is conserved",
               std::fabs(Sum(w1.bins, cyl::kRingEnergy) / Sum(w0.bins, cyl::kRingEnergy) - 1.0),
               1e-9);
  }
  rep.Info("linear response per unit amplitude: flank energy inner " +
           Reporter::Num(lin.flank_inner_energy_J) + " J, outer " +
           Reporter::Num(lin.flank_outer_energy_J) + " J (positive = away from the ring)");
  rep.Check(lin.flank_inner_energy_J > 0.0 && lin.flank_outer_energy_J > 0.0,
            "linear solution: both flank energy transports point away from the ring",
            "inner " + Reporter::Num(lin.flank_inner_energy_J) + " J, outer " +
                Reporter::Num(lin.flank_outer_energy_J) + " J per unit amplitude");

  // ---- 4. finite-volume solver against the spectral solution ----
  const double eps = 1e-4;
  std::vector<int> meshes = quick ? std::vector<int>{64} : std::vector<int>{128, 256};
  if (fine && !quick) meshes.push_back(512);
  std::vector<double> worst;
  for (int cells : meshes) {
    const Response fv = FiniteVolumeResponse(cells, eps);
    std::string detail;
    worst.push_back(WorstDifference(fv, lin, detail));
    rep.Info("finite volume at " + std::to_string(cells) + " cells per r0 vs linear:" + detail);
    rep.Check(fv.self_checks_ok, "finite-volume self-checks at " + std::to_string(cells),
              fv.self_checks_ok ? "all passed" : "at least one failed");
    // Fourth-order convergence from 2e-3 at 128: /16 per doubling, with a
    // margin of about 1.3 at each level.
    const double gate = cells == 64 ? 2e-2 : cells == 128 ? 2e-3 : cells == 256 ? 1e-4 : 5e-6;
    rep.AtMost("(d) finite volume vs linear solution, " + std::to_string(cells) +
                   " cells per r0: worst of 7 bin norms and 4 flank transports",
               worst.back(), gate);
  }
  if (!quick) {
    rep.AtLeast("(d) observed order towards the linear solution, 128 -> 256",
                std::log2(worst[0] / worst[1]), 3.5);
    if (fine)
      rep.AtLeast("(d) observed order towards the linear solution, 256 -> 512",
                  std::log2(worst[1] / worst[2]), 3.5);
    else
      rep.NotRun("(d) finite volume vs linear solution at 512 cells per r0",
                 "run with --fine (ctest label reference-ladder)");
  } else {
    rep.NotRun("(d) observed order towards the linear solution", "reduced --quick mode");
  }

  // ---- control ----
  {
    cyl::RingConfig wrong = c;
    wrong.sound_speed_m_s = 1.01 * c.sound_speed_m_s;
    // Keep p0 (hence the initial data) fixed: p0 = rho a^2 / gamma.
    wrong.gamma = c.gamma * 1.01 * 1.01;
    const cyl::LinearRingResult lw = cyl::SolveLinearRing(wrong, t_end);
    double d = 0.0;
    for (int q = 0; q < cyl::kRingQuantities; ++q) d = std::fmax(d, RelDiff(lw.bins, lin.bins, q));
    rep.AtLeast("control: a 1 % change of the sound speed changes the linear bins", d, 5e-3);
  }
  return rep.Finish("test_linear_ring");
}
