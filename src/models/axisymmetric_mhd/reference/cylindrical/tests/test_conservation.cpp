// test_conservation.cpp -- checks (b) and (c):
//   (b) div B = 0 to round-off after evolution;
//   (c) mass, z-momentum and total energy change by exactly the boundary
//       receipts (and R-momentum by receipts plus the geometric source), to
//       round-off.
// The budgets are only informative when something actually crosses the
// boundary, so three cases with non-trivial receipts are used:
//   1. the ring problem on a domain so small that the pulse leaves it (the
//      boundary monitor of RunRing must then report the disturbance);
//   2. a finite-amplitude Bessel eigenmode with its time-dependent exterior;
//   3. the homologous expansion (strong through-flow, non-uniform field).

#include <cmath>
#include <limits>
#include <string>

#include "amps_mhd_reference_cylindrical/ring_problem.hpp"
#include "amps_mhd_reference_cylindrical/solver.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

const double kGamma = 5.0 / 3.0;
const double kMu0 = 1.25663706212e-6;
const double kEps = std::numeric_limits<double>::epsilon();

/// Evolve `field` (initial and exterior data) and report budgets.
void RunAnalytic(Reporter& rep, const std::string& tag, const cyl::AnalyticField& field,
                 const cyl::GridSpec& g, double speed, double t_end) {
  cyl::Solver s(g, kGamma, kMu0, field);
  s.Initialize(field, 0.0);
  const int steps =
      static_cast<int>(std::ceil(t_end * speed * (1.0 / g.dr_m() + 1.0 / g.dz_m()) / 0.8));
  const double dt = t_end / steps;
  const cyl::Hydro4 t0 = s.Totals();
  for (int n = 0; n < steps; ++n) s.Step(dt);
  const cyl::Hydro4 t1 = s.Totals(), rc = s.BoundaryReceipts();
  const double src = s.RadialMomentumSourceIntegral();
  const double tol = 8.0 * steps * kEps;
  const double m0 = t0[cyl::kMass], e0 = t0[cyl::kEnergy], pm = m0 * speed;
  rep.Info(tag + ": steps " + std::to_string(steps) + ", receipts / totals: mass " +
           Reporter::Num(rc[cyl::kMass] / m0) + ", energy " +
           Reporter::Num(rc[cyl::kEnergy] / e0) + ", z-momentum " +
           Reporter::Num(rc[cyl::kMomentumZ] / pm));
  rep.AtLeast(tag + ": receipts are non-trivial (|mass receipt| / total mass)",
              std::fabs(rc[cyl::kMass]) / m0, 1e6 * tol);
  rep.AtMost(tag + ": (c) mass budget",
             std::fabs(t1[cyl::kMass] - t0[cyl::kMass] - rc[cyl::kMass]) / m0, tol);
  rep.AtMost(tag + ": (c) z-momentum budget",
             std::fabs(t1[cyl::kMomentumZ] - t0[cyl::kMomentumZ] - rc[cyl::kMomentumZ]) / pm,
             tol);
  rep.AtMost(tag + ": (c) energy budget",
             std::fabs(t1[cyl::kEnergy] - t0[cyl::kEnergy] - rc[cyl::kEnergy]) / e0, tol);
  rep.AtMost(tag + ": R-momentum budget with the geometric source",
             std::fabs(t1[cyl::kMomentumR] - t0[cyl::kMomentumR] - rc[cyl::kMomentumR] - src) /
                 pm,
             tol);
  rep.AtMost(tag + ": (b) relative divergence of B", s.MaxRelativeDivergence(), 8.0 * kEps);
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  Reporter rep;
  const double rho0 = 1.0, va = 1.0, a = 1.5;
  const double b0 = std::sqrt(kMu0 * rho0) * va, p0 = rho0 * a * a / kGamma;

  // ---- 1. ring pulse leaving a small domain ----
  {
    cyl::RingConfig c;
    c.r_min = 1.2;
    c.r_max = 1.6;
    c.z_min = 0.3;
    c.z_max = 0.7;
    c.window_r_lo = 1.3;
    c.window_r_hi = 1.5;
    c.window_z_lo = 0.4;
    c.window_z_hi = 0.6;
    c.bins_r = 8;
    c.bins_z = 8;
    c.flank_z_lo = 0.45;
    c.flank_z_hi = 0.55;
    c.cells_per_r0 = quick ? 80 : 160;
    const cyl::RingResult r = cyl::RunRing(c);
    const std::string tag = "ring on a small domain";
    rep.Info(tag + ": " + std::to_string(r.grid.nr) + " x " + std::to_string(r.grid.nz) +
             " cells, " + std::to_string(r.steps) + " steps, boundary perturbation " +
             Reporter::Num(r.boundary_max_rel_perturbation));
    bool boundary_flagged = false;
    for (const std::string& s : r.failed_checks)
      if (s == "boundary_max_rel_perturbation") boundary_flagged = true;
    rep.Check(boundary_flagged, tag + ": the boundary monitor reports the disturbance",
              "boundary_max_rel_perturbation = " +
                  Reporter::Num(r.boundary_max_rel_perturbation) + " > " +
                  Reporter::Num(r.boundary_tolerance));
    rep.AtLeast(tag + ": receipts are non-trivial (|energy receipt| / total energy)",
                std::fabs(r.receipts[cyl::kEnergy]) / r.totals_initial[cyl::kEnergy],
                1e6 * r.roundoff_tolerance);
    rep.AtMost(tag + ": (c) mass budget", r.mass_budget_rel, r.roundoff_tolerance);
    rep.AtMost(tag + ": (c) z-momentum budget", r.z_momentum_budget_rel, r.roundoff_tolerance);
    rep.AtMost(tag + ": (c) energy budget", r.energy_budget_rel, r.roundoff_tolerance);
    rep.AtMost(tag + ": R-momentum budget with the geometric source", r.r_momentum_budget_rel,
               r.roundoff_tolerance);
    rep.AtMost(tag + ": (b) relative divergence of B", r.max_rel_divergence,
               r.divergence_tolerance);
  }

  // ---- 2. finite-amplitude Bessel eigenmode, open analytic boundaries ----
  {
    const int n = quick ? 16 : 48;
    const cyl::BesselModeField mode(rho0, p0, b0, kGamma, kMu0, 3.0 * std::acos(-1.0),
                                    2.0 * std::acos(-1.0), cyl::BesselModeField::Branch::kFast,
                                    0.02, 0.3);
    RunAnalytic(rep, "Bessel mode, amplitude 0.02", mode, {1.0, 2.0, 0.1, 0.9, n, n}, 2.0,
                quick ? 0.05 : 0.2);
  }

  // ---- 3. homologous expansion with a cusp field ----
  {
    const int n = quick ? 12 : 32;
    const cyl::HomologousField h(rho0, p0, b0, 0.5 * b0, 0.2, 0.4, kGamma);
    // Largest signal speed: |v| <= sqrt(2^2 + 0.6^2)/0.2 at the far corner plus
    // the fast speed; 14 m/s is a safe bound for the step size.
    RunAnalytic(rep, "homologous expansion", h, {1.0, 2.0, 0.0, 1.0, n, n}, 14.0,
                quick ? 0.01 : 0.05);
  }
  return rep.Finish("test_conservation");
}
