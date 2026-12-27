// test_background.cpp -- check (a): a uniform state at rest with a uniform
// axial field is preserved to round-off for many steps.
//
// In cylindrical finite volumes this is not automatic: the R-momentum flux
// difference -(R_{f+1} - R_f) P_t / dr must cancel the geometric source
// +P_t / R integrated over the cell.  The solver uses the physical total
// pressure (no equilibrium subtraction), so the test measures that balance.
// Three geometries/states are run: the ring mesh, a mesh close to the axis
// (strong curvature: R spans a factor of eight) and a magnetically dominated
// state.  A control with a slightly wrong exterior pressure shows that the
// check does trip when the state is not an equilibrium.

#include <cmath>
#include <limits>
#include <string>

#include "amps_mhd_reference_cylindrical/solver.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

const double kGamma = 5.0 / 3.0;
const double kMu0 = 1.25663706212e-6;

struct Deviation {
  double density = 0.0, pressure = 0.0, speed = 0.0, bz = 0.0, br = 0.0, worst = 0.0;
  double divergence = 0.0, mass_budget = 0.0, energy_budget = 0.0;
};

/// Run `steps` steps from the uniform state (rho0, p_initial, bz0) inside an
/// exterior with pressure p_exterior and return the largest relative
/// deviations of the centre values from the initial state.
Deviation Run(const cyl::GridSpec& g, double rho0, double p_initial, double p_exterior,
              double bz0, int steps) {
  const cyl::UniformAxialField exterior(rho0, p_exterior, bz0);
  const cyl::UniformAxialField initial(rho0, p_initial, bz0);
  cyl::Solver s(g, kGamma, kMu0, exterior);
  s.Initialize(initial, 0.0);
  const double speed =
      std::sqrt(kGamma * std::fmax(p_initial, p_exterior) / rho0 + bz0 * bz0 / (kMu0 * rho0));
  const double dt = 0.8 / (speed * (1.0 / g.dr_m() + 1.0 / g.dz_m()));
  const cyl::Hydro4 t0 = s.Totals();
  for (int n = 0; n < steps; ++n) s.Step(dt);
  const cyl::Solver::CenterValues& c = s.EvaluateCenters();
  Deviation d;
  for (int i = 0; i < g.nr; ++i)
    for (int j = 0; j < g.nz; ++j) {
      d.density = std::fmax(d.density, std::fabs(c.u[cyl::kMass](i, j) - rho0) / rho0);
      d.pressure = std::fmax(d.pressure, std::fabs(c.p(i, j) - p_initial) / p_initial);
      d.speed = std::fmax(d.speed, std::hypot(c.v_r(i, j), c.v_z(i, j)) / speed);
      d.bz = std::fmax(d.bz, std::fabs(c.b_z(i, j) - bz0) / std::fabs(bz0));
      d.br = std::fmax(d.br, std::fabs(c.b_r(i, j)) / std::fabs(bz0));
    }
  d.worst = std::fmax(std::fmax(d.density, d.pressure),
                      std::fmax(d.speed, std::fmax(d.bz, d.br)));
  d.divergence = s.MaxRelativeDivergence();
  const cyl::Hydro4 t1 = s.Totals(), rc = s.BoundaryReceipts();
  d.mass_budget = std::fabs(t1[cyl::kMass] - t0[cyl::kMass] - rc[cyl::kMass]) / t0[cyl::kMass];
  d.energy_budget =
      std::fabs(t1[cyl::kEnergy] - t0[cyl::kEnergy] - rc[cyl::kEnergy]) / t0[cyl::kEnergy];
  return d;
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  Reporter rep;
  const int steps = quick ? 60 : 2000;
  const int n = quick ? 24 : 64;
  // Round-off budget: a few rounding errors of relative size epsilon per
  // stage and cell, accumulating at worst linearly: 8 per step over the
  // kFullSteps steps of the full test, i.e. 3.6e-12.  The reduced --quick run
  // takes fewer steps but is held to the same absolute bound, not to a bound
  // scaled with its step count: part of the deviation does not grow with the
  // number of steps.  (The pressure is the small difference E - |B|^2/(2 mu0)
  // - kinetic energy; in the magnetically dominated state E/p = 15 and its
  // rounding error saturates near 100 eps E/p = 3e-13 within tens of steps.)
  const int kFullSteps = 2000;
  const double tol = 8.0 * kFullSteps * std::numeric_limits<double>::epsilon();
  rep.Info("steps = " + std::to_string(steps) + ", cells = " + std::to_string(n) + " x " +
           std::to_string(n) + ", tolerance 8*2000*eps = " + Reporter::Num(tol));

  const double rho0 = 1.0, a = 1.5;
  const double p0 = rho0 * a * a / kGamma;
  struct Case {
    const char* name;
    cyl::GridSpec grid;
    double va;
  };
  const Case cases[] = {
      {"ring mesh, vA = 1 m/s", {0.9, 1.9, 0.0, 1.0, n, n}, 1.0},
      {"near-axis mesh (R from 0.15 to 1.15 m), vA = 1 m/s", {0.15, 1.15, 0.0, 1.0, n, n}, 1.0},
      {"ring mesh, magnetically dominated (vA = 6 m/s)", {0.9, 1.9, 0.0, 1.0, n, n}, 6.0},
      {"anisotropic cells (dr = dz/3)", {0.9, 1.9, 0.0, 1.0, 3 * n / 2, n / 2}, 1.0},
  };
  for (const Case& cs : cases) {
    const double bz0 = std::sqrt(kMu0 * rho0) * cs.va;
    const Deviation d = Run(cs.grid, rho0, p0, p0, bz0, steps);
    const std::string tag = std::string("(a) ") + cs.name + ": ";
    rep.AtMost(tag + "max relative change of rho, p, v/c_f, B_z, B_R", d.worst, tol);
    rep.Info(tag + "rho " + Reporter::Num(d.density) + " p " + Reporter::Num(d.pressure) +
             " v/c_f " + Reporter::Num(d.speed) + " B_z " + Reporter::Num(d.bz) + " B_R " +
             Reporter::Num(d.br));
    rep.AtMost(tag + "relative divergence of B", d.divergence,
               8.0 * std::numeric_limits<double>::epsilon());
    rep.AtMost(tag + "mass and energy budgets", std::fmax(d.mass_budget, d.energy_budget), tol);
  }
  {
    // Control: an exterior pressure 1e-6 higher than the interior is not an
    // equilibrium; the same measurement must exceed the tolerance by orders
    // of magnitude.
    const double bz0 = std::sqrt(kMu0 * rho0);
    const Deviation d =
        Run({0.9, 1.9, 0.0, 1.0, n, n}, rho0, p0, p0 * (1.0 + 1e-6), bz0, quick ? 20 : 100);
    rep.AtLeast("control: 1e-6 pressure mismatch at the boundary is detected", d.worst,
                1000.0 * tol);
  }
  return rep.Finish("test_background");
}
