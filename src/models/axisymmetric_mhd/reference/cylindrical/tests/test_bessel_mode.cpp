// test_bessel_mode.cpp -- check (d), part 2: accuracy and measured order of
// convergence on a problem with a known solution in cylindrical geometry
// with a magnetic field.
//
// The standing fast and slow magnetosonic eigenmodes of the uniform axial
// state (BesselModeField; derivation in README.md) are exact solutions of the
// linearised equations.  They involve the Bessel functions J0 and J1, i.e.
// the cylindrical divergence and the geometric source term act at leading
// order, and both magnetic pressure and magnetic tension enter the dispersion
// relation  omega^4 - omega^2 k^2 (a^2 + vA^2) + a^2 vA^2 k^2 kz^2 = 0.
//
// The nonlinear solver is run with amplitudes +eps and -eps and the results
// are subtracted: the even (quadratic) part of the nonlinear response
// cancels, leaving the linear response with a relative contamination of
// O(eps^2) = 1e-10.  The half difference is compared with the exact cell
// averages (nodal values for psi) in the L1 norm.  Two treatments of the
// time-dependent boundary data are measured:
//   * "frame": the exact mode is imposed in six interior layers after every
//     step (tests/exact_frame.hpp) and the error is taken over the central
//     half of the domain: the order of the interior discretisation;
//   * "built-in": the solver's own time-dependent exterior, error over the
//     whole domain (its stage mismatch is confined to boundary layers and
//     costs a few tenths of an order in L1).
//
// Gates: observed order >= 3.7 (frame) and >= 3.5 (built-in) for both
// branches (the scheme is formally fourth order: fifth-order reconstruction,
// fourth-order quadratures and Runge-Kutta), and absolute error bounds on the
// finest mesh.  A control with a wrong frequency (3 % off) must fail the
// error bound by orders of magnitude.

#include <cmath>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/solver.hpp"
#include "exact_frame.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

const double kGamma = 5.0 / 3.0;
const double kMu0 = 1.25663706212e-6;
const double kPi = std::acos(-1.0);

/// Sum over the five unknown arrays of the relative L1 error of the
/// antisymmetrised response.  `time_scale` stretches the time at which the
/// exact solution is evaluated (1 = correct; used by the control).
double ModeError(cyl::BesselModeField::Branch branch, int n, double t_end, double time_scale,
                 int frame = 0) {
  const double rho0 = 1.0, a = 1.5, eps = 1e-5;
  const double b0 = std::sqrt(kMu0 * rho0), p0 = rho0 * a * a / kGamma;
  const double kr = 3.0 * kPi, kz = 2.0 * kPi;  // 1.5 and 1 wavelengths across the domain
  const cyl::BesselModeField fp(rho0, p0, b0, kGamma, kMu0, kr, kz, branch, eps, 0.3);
  const cyl::BesselModeField fm(rho0, p0, b0, kGamma, kMu0, kr, kz, branch, -eps, 0.3);
  const cyl::GridSpec g{1.0, 2.0, 0.0, 1.0, n, n};
  // Fast speed sqrt(a^2 + vA^2) = 1.803 m/s; 1.9 m/s bounds the signal speed.
  const int steps = static_cast<int>(std::ceil(t_end * 1.9 * 2.0 * n / 0.8));
  const double dt = t_end / steps;
  cyl::Solver sp(g, kGamma, kMu0, fp), sm(g, kGamma, kMu0, fm);
  sp.Initialize(fp, 0.0);
  sm.Initialize(fm, 0.0);
  cyl::Solver ep(g, kGamma, kMu0, fp), em(g, kGamma, kMu0, fm);
  for (int k = 0; k < steps; ++k) {
    sp.Step(dt);
    sm.Step(dt);
    if (frame > 0 && k + 1 < steps) {
      ep.Initialize(fp, sp.time_s());
      em.Initialize(fm, sm.time_s());
      amhd_cylindrical_test::CopyFrame(ep, sp, frame);
      amhd_cylindrical_test::CopyFrame(em, sm, frame);
    }
  }
  // With a frame the error is measured over the central half of the domain
  // in each direction (the same physical region on every mesh).
  const int lo = frame > 0 ? n / 4 : 0, hi = frame > 0 ? 3 * n / 4 : n;
  ep.Initialize(fp, t_end * time_scale);
  em.Initialize(fm, t_end * time_scale);
  double total = 0.0;
  for (int k = 0; k < cyl::kNumHydro; ++k) {
    const std::size_t kk = static_cast<std::size_t>(k);
    double err = 0.0, norm = 0.0;
    for (int i = lo; i < hi; ++i)
      for (int j = lo; j < hi; ++j) {
        const double num = 0.5 * (sp.state().q[kk](i, j) - sm.state().q[kk](i, j));
        const double ex = 0.5 * (ep.state().q[kk](i, j) - em.state().q[kk](i, j));
        err += std::fabs(num - ex);
        norm += std::fabs(ex);
      }
    total += err / norm;
  }
  double err = 0.0, norm = 0.0;
  for (int i = lo; i <= hi; ++i)
    for (int j = lo; j <= hi; ++j) {
      const double num = 0.5 * (sp.state().psi(i, j) - sm.state().psi(i, j));
      const double ex = 0.5 * (ep.state().psi(i, j) - em.state().psi(i, j));
      err += std::fabs(num - ex);
      norm += std::fabs(ex);
    }
  return total + err / norm;
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  Reporter rep;
  // The frame variant needs n/4 >= 6 cells.
  const std::vector<int> meshes = quick ? std::vector<int>{24, 48} : std::vector<int>{32, 64, 128};
  // t = 0.2 s: 0.63 fast periods (omega_f = 19.69 rad/s), 0.17 slow periods.
  const double t_end = quick ? 0.1 : 0.2;
  const int frame = amhd_cylindrical_test::kFrameWidth;
  for (int b = 0; b < 2; ++b) {
    const auto branch =
        b == 0 ? cyl::BesselModeField::Branch::kFast : cyl::BesselModeField::Branch::kSlow;
    const std::string tag = b == 0 ? "fast mode" : "slow mode";
    for (int variant = 0; variant < 2; ++variant) {
      const std::string name = tag + (variant == 0 ? ", exact frame" : ", built-in exterior");
      std::vector<double> err;
      for (int n : meshes) err.push_back(ModeError(branch, n, t_end, 1.0, variant == 0 ? frame : 0));
      std::string text = name + ": summed relative L1 error";
      for (std::size_t k = 0; k < meshes.size(); ++k)
        text += "  n=" + std::to_string(meshes[k]) + ": " + Reporter::Num(err[k]);
      rep.Info(text);
      if (!quick) {
        const double o1 = std::log2(err[0] / err[1]), o2 = std::log2(err[1] / err[2]);
        rep.Info(name + ": observed order 32->64 " + Reporter::Num(o1) + ", 64->128 " +
                 Reporter::Num(o2));
        const double gate = variant == 0 ? 3.7 : 3.5;
        rep.AtLeast("(d) " + name + ": observed order 32 -> 64", o1, gate);
        rep.AtLeast("(d) " + name + ": observed order 64 -> 128", o2, gate);
        // Five relative L1 errors summed; 2e-5 means 4e-6 on average.
        rep.AtMost("(d) " + name + ": summed relative L1 error on 128^2", err[2], 2e-5);
      } else {
        // Coarse meshes (5 to 10 cells per radial half wavelength): only the
        // decrease is asserted; the order gates need the fine meshes.
        rep.AtLeast("(d) " + name + ": error decreases by > 8x from 24^2 to 48^2",
                    err[0] / err[1], 8.0);
        rep.NotRun("(d) " + name + ": observed order on 32/64/128", "reduced --quick mode");
      }
    }
  }
  {
    const int n = quick ? 24 : 64;
    const double good = ModeError(cyl::BesselModeField::Branch::kFast, n, t_end, 1.0);
    const double bad = ModeError(cyl::BesselModeField::Branch::kFast, n, t_end, 1.03);
    rep.AtLeast("control: a 3 % frequency error is detected (error ratio)", bad / good, 20.0);
  }
  return rep.Finish("test_bessel_mode");
}
