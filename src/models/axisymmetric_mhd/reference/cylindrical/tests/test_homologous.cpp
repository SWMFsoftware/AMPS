// test_homologous.cpp -- check (d), part 1: an EXACT NONLINEAR solution of the
// cylindrical MHD equations with a non-uniform magnetic field.
//
// HomologousField (analytic_fields.hpp): v = x/(t + t0) about (0, z_c),
// rho = rho0 s^3, p = p0 s^(3 gamma), psi = bz0 s^2 R^2/2 - g s^3 R^2 (z - z_c),
// s = t0/(t + t0).  Every term of the equations is active: advection of all
// conserved quantities, the pressure and Maxwell stresses in both directions,
// the geometric source P_t/R, the energy flux including (v.B) B and the
// induction equation.  The field is a polynomial of degree three in (R, z),
// the conserved densities times R are polynomials of degree <= 5 and the
// fluxes vary smoothly, so the spatial truncation error of the scheme is at
// round-off level for this solution and the measured error is that of the
// time integration: it must fall as dt^4 on a fixed mesh.
//
// The test measures, against the exact cell averages and nodal psi,
//   * the error at three time steps on a fixed mesh and its order (4);
//   * the error at a fixed ratio dt/h on three meshes with the exact solution
//     imposed in a frame of six interior layers (tests/exact_frame.hpp): the
//     order of the interior discretisation, again 4;
//   * for information, the same refinement with the solver's built-in
//     treatment of a time-dependent exterior.  Its order in the maximum norm
//     is below 4 (measured 2.5 to 2.8): the exterior cells are advanced with
//     the analytic time derivative, which matches the interior Runge-Kutta
//     stages only to O(dt^3) (README.md, "Limits").  Only an absolute error
//     bound is asserted for it.  The magnetic-ring problem has a stationary
//     exterior and is not affected.
// A control run with a wrong adiabatic index shows that the test can fail.

#include <cmath>
#include <string>

#include "amps_mhd_reference_cylindrical/solver.hpp"
#include "exact_frame.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

const double kGamma = 5.0 / 3.0;
const double kMu0 = 1.25663706212e-6;

/// Largest error of the five unknown arrays relative to the largest exact
/// value of each (max over the five).  With frame > 0 the exact solution is
/// imposed in that many outermost interior layers after every step and the
/// error is measured over the central half of the domain in each direction
/// (cells [n/4, 3n/4), the same physical region on every mesh; n/4 >= frame
/// is required so that the region contains no frame cell).
double RunError(int n, int steps, double t_end, double solver_gamma, int frame = 0) {
  const double rho0 = 1.0, a = 1.5;
  const double b0 = std::sqrt(kMu0 * rho0), p0 = rho0 * a * a / kGamma;
  const cyl::HomologousField h(rho0, p0, b0, 0.5 * b0, 0.2, 0.4, kGamma);
  const cyl::GridSpec g{1.0, 2.0, 0.0, 1.0, n, n};
  cyl::Solver s(g, solver_gamma, kMu0, h);
  s.Initialize(h, 0.0);
  const double dt = t_end / steps;
  cyl::Solver exact(g, solver_gamma, kMu0, h);
  for (int k = 0; k < steps; ++k) {
    s.Step(dt);
    if (frame > 0 && k + 1 < steps) {
      exact.Initialize(h, s.time_s());
      amhd_cylindrical_test::CopyFrame(exact, s, frame);
    }
  }
  exact.Initialize(h, t_end);
  double worst = 0.0;
  for (int k = 0; k < cyl::kNumHydro; ++k) {
    double err = 0.0, norm = 0.0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        if (frame > 0 && (i < n / 4 || i >= 3 * n / 4 || j < n / 4 || j >= 3 * n / 4)) continue;
        err = std::fmax(err, std::fabs(s.state().q[static_cast<std::size_t>(k)](i, j) -
                                       exact.state().q[static_cast<std::size_t>(k)](i, j)));
        norm = std::fmax(norm, std::fabs(exact.state().q[static_cast<std::size_t>(k)](i, j)));
      }
    worst = std::fmax(worst, err / norm);
  }
  double err = 0.0, norm = 0.0;
  for (int i = 0; i <= n; ++i)
    for (int j = 0; j <= n; ++j) {
      if (frame > 0 && (i < n / 4 || i > 3 * n / 4 || j < n / 4 || j > 3 * n / 4)) continue;
      err = std::fmax(err, std::fabs(s.state().psi(i, j) - exact.state().psi(i, j)));
      norm = std::fmax(norm, std::fabs(exact.state().psi(i, j)));
    }
  return std::fmax(worst, err / norm);
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  Reporter rep;
  // In 0.05 s the expansion factor 1/s = 1.25: density falls by 49 %, the
  // pressure by 67 % and the field by 36 to 49 %: a strongly nonlinear change.
  const double t_end = 0.05;

  // ---- temporal order on a fixed mesh ----
  const int n = quick ? 12 : 16;
  const int base = quick ? 30 : 40;
  const double e1 = RunError(n, base, t_end, kGamma);
  const double e2 = RunError(n, 2 * base, t_end, kGamma);
  const double e3 = RunError(n, 4 * base, t_end, kGamma);
  rep.Info("mesh " + std::to_string(n) + "^2, steps " + std::to_string(base) + " / " +
           std::to_string(2 * base) + " / " + std::to_string(4 * base) + ": max rel error " +
           Reporter::Num(e1) + " / " + Reporter::Num(e2) + " / " + Reporter::Num(e3));
  rep.Within("(d) homologous: temporal order, steps x2", std::log2(e1 / e2), 3.7, 4.3);
  rep.Within("(d) homologous: temporal order, steps x4", std::log2(e2 / e3), 3.7, 4.3);
  // Absolute bound 2e-10 at the full test's smallest step 0.05 s / 160,
  // scaled with dt^4 for the --quick run (measured: 9.9e-11 at that step).
  const double dt_small = t_end / (4 * base), dt_full = 0.05 / 160.0;
  rep.AtMost("(d) homologous: max relative error at the smallest step", e3,
             2e-10 * std::pow(dt_small / dt_full, 4));

  // ---- fixed dt/h on three meshes, exact frame of six layers ----
  {
    const int frame = amhd_cylindrical_test::kFrameWidth;
    const int m0 = 24;  // n/4 = 6 = frame width
    const double g1 = RunError(m0, 5 * m0 / 2, t_end, kGamma, frame);
    const double g2 = RunError(2 * m0, 5 * m0, t_end, kGamma, frame);
    rep.Info("fixed dt/h with exact frame: " + std::to_string(m0) + "^2 " + Reporter::Num(g1) +
             ", " + std::to_string(2 * m0) + "^2 " + Reporter::Num(g2));
    // On 24^2 only 12 x 12 cells are free and the measurement region touches
    // the frame; the first doubling is pre-asymptotic (measured order 4.85),
    // so only the lower bound is asserted for it.
    rep.AtLeast("(d) homologous: order at fixed dt/h with exact frame, 24^2 -> 48^2",
                std::log2(g1 / g2), 3.7);
    if (!quick) {
      const double g3 = RunError(4 * m0, 10 * m0, t_end, kGamma, frame);
      rep.Info("fixed dt/h with exact frame: " + std::to_string(4 * m0) + "^2 " +
               Reporter::Num(g3));
      rep.Within("(d) homologous: order at fixed dt/h with exact frame, 48^2 -> 96^2",
                 std::log2(g2 / g3), 3.7, 4.3);
    } else {
      rep.NotRun("(d) homologous: second doubling at fixed dt/h", "reduced --quick mode");
    }
  }

  // ---- fixed dt/h, built-in time-dependent exterior (information) ----
  if (!quick) {
    const double f1 = e1;  // 16^2, 40 steps
    const double f2 = RunError(32, 80, t_end, kGamma);
    const double f3 = RunError(64, 160, t_end, kGamma);
    rep.Info("built-in time-dependent exterior at fixed dt/h: 16^2 " + Reporter::Num(f1) +
             ", 32^2 " + Reporter::Num(f2) + ", 64^2 " + Reporter::Num(f3) +
             "; observed max-norm orders " + Reporter::Num(std::log2(f1 / f2)) + " and " +
             Reporter::Num(std::log2(f2 / f3)) + " (below the formal 4: see README, Limits)");
    rep.AtMost("(d) homologous: built-in exterior, max relative error on 64^2, 160 steps", f3,
               1e-9);
  } else {
    rep.NotRun("(d) homologous: built-in exterior at fixed dt/h", "reduced --quick mode");
  }

  // ---- control ----
  // Evolving with gamma = 1.4 while the reference solution assumes 5/3 must
  // give an O(1) relative error of the energy.
  const double wrong = RunError(n, base, t_end, 1.4);
  rep.AtLeast("control: a wrong adiabatic index is detected", wrong, 1e-3);
  return rep.Finish("test_homologous");
}
