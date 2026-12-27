// test_operators.cpp -- building blocks of the cylindrical reference:
//   * every stencil of stencils.hpp is exact up to its stated polynomial
//     degree and has the stated leading error at the next degree;
//   * the Gauss-Legendre rule; Bessel J0/J1 against the power series, the
//     C++17 library function and known zeros;
//   * the analytic fields satisfy the PDEs they are claimed to satisfy: the
//     homologous field the full nonlinear cylindrical MHD equations, the
//     Bessel eigenmode the equations to first order in its amplitude.  The
//     residuals are evaluated here with finite differences of the analytic
//     point values, independently of the solver;
//   * input validation and (in bounds-checked builds) array range checks.

#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/analytic_fields.hpp"
#include "amps_mhd_reference_cylindrical/grid.hpp"
#include "amps_mhd_reference_cylindrical/stencils.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
namespace st = AMPS::MHD::Reference::Cylindrical::Stencil;
using amhd_cylindrical_test::Reporter;

namespace {

const double kGamma = 5.0 / 3.0;
const double kMu0 = 1.25663706212e-6;

double Pow(double x, int d) { return d == 0 ? 1.0 : std::pow(x, d); }

/// Mean of x^d over [a, a + 1].
double Mean(double a, int d) { return (Pow(a + 1.0, d + 1) - Pow(a, d + 1)) / (d + 1); }

double Factorial(int n) {
  double f = 1.0;
  for (int k = 2; k <= n; ++k) f *= k;
  return f;
}

/// Report exactness of a formula for monomials x^0..x^exact (unit spacing,
/// shifted origin x0 to avoid accidental symmetry) and its error at degree
/// exact + 1, which must equal `coefficient` times the (exact+1)-th derivative
/// (= (exact+1)! for the monomial).
void CheckStencil(Reporter& rep, const std::string& name, int exact, double coefficient,
                  const std::function<double(int, double)>& formula,
                  const std::function<double(int, double)>& truth) {
  const double x0 = 0.3;
  double worst = 0.0;
  for (int d = 0; d <= exact; ++d)
    worst = std::fmax(worst, std::fabs(formula(d, x0) - truth(d, x0)));
  rep.AtMost(name + " exact to degree " + std::to_string(exact), worst, 2e-13);
  const double err = formula(exact + 1, x0) - truth(exact + 1, x0);
  rep.AtMost(name + " leading error coefficient",
             std::fabs(std::fabs(err) / Factorial(exact + 1) - coefficient), 1e-12);
}

/// Pointwise conserved variables, fluxes and source of the cylindrical
/// equations (solver.hpp) from an analytic point state.
struct PointTerms {
  double u[4];    // rho, rho v_R, rho v_z, E
  double rfr[4];  // R * F_R
  double fz[4];   // F_z
  double psi, v_r, v_z, p_total;
};

PointTerms Terms(const cyl::AnalyticField& f, double r, double z, double t) {
  cyl::PointState w;
  f.Evaluate(r, z, t, w, nullptr);
  PointTerms o;
  const double b2 = w.b_r * w.b_r + w.b_z * w.b_z;
  const double e = w.p / (kGamma - 1.0) + 0.5 * w.rho * (w.v_r * w.v_r + w.v_z * w.v_z) +
                   0.5 * b2 / kMu0;
  const double pt = w.p + 0.5 * b2 / kMu0;
  const double vb = w.v_r * w.b_r + w.v_z * w.b_z;
  o.u[0] = w.rho;
  o.u[1] = w.rho * w.v_r;
  o.u[2] = w.rho * w.v_z;
  o.u[3] = e;
  o.rfr[0] = r * w.rho * w.v_r;
  o.rfr[1] = r * (w.rho * w.v_r * w.v_r + pt - w.b_r * w.b_r / kMu0);
  o.rfr[2] = r * (w.rho * w.v_r * w.v_z - w.b_r * w.b_z / kMu0);
  o.rfr[3] = r * ((e + pt) * w.v_r - vb * w.b_r / kMu0);
  o.fz[0] = w.rho * w.v_z;
  o.fz[1] = w.rho * w.v_r * w.v_z - w.b_z * w.b_r / kMu0;
  o.fz[2] = w.rho * w.v_z * w.v_z + pt - w.b_z * w.b_z / kMu0;
  o.fz[3] = (e + pt) * w.v_z - vb * w.b_z / kMu0;
  o.psi = w.psi;
  o.v_r = w.v_r;
  o.v_z = w.v_z;
  o.p_total = pt;
  return o;
}

/// Largest residual of the five evolution equations over a lattice of sample
/// points, each divided by the largest |dU/dt| (or |dpsi/dt|) over the
/// lattice.  Derivatives by fourth-order central differences with step h.
/// Also returns, through the last three arguments, the largest mismatch of
/// the reported field against the curl of psi and of the reported rates
/// against the time difference.
double PdeResidual(const cyl::AnalyticField& f, double t, double h, double ht,
                   double& curl_mismatch, double& rate_mismatch) {
  double res[5] = {0, 0, 0, 0, 0}, scale[5] = {0, 0, 0, 0, 0};
  curl_mismatch = 0.0;
  rate_mismatch = 0.0;
  double b_scale = 0.0, rate_scale[7] = {0, 0, 0, 0, 0, 0, 0}, rate_err[7] = {0, 0, 0, 0, 0, 0, 0};
  double curl_err = 0.0;
  for (int a = 0; a < 5; ++a) {
    for (int b = 0; b < 5; ++b) {
      const double r = 1.07 + 0.19 * a, z = 0.03 + 0.21 * b;
      const PointTerms c0 = Terms(f, r, z, t);
      auto d4 = [](double m2, double m1, double p1, double p2, double step) {
        return st::CentralDifference4(m2, m1, p1, p2) / step;
      };
      const PointTerms tm2 = Terms(f, r, z, t - 2 * ht), tm1 = Terms(f, r, z, t - ht);
      const PointTerms tp1 = Terms(f, r, z, t + ht), tp2 = Terms(f, r, z, t + 2 * ht);
      const PointTerms rm2 = Terms(f, r - 2 * h, z, t), rm1 = Terms(f, r - h, z, t);
      const PointTerms rp1 = Terms(f, r + h, z, t), rp2 = Terms(f, r + 2 * h, z, t);
      const PointTerms zm2 = Terms(f, r, z - 2 * h, t), zm1 = Terms(f, r, z - h, t);
      const PointTerms zp1 = Terms(f, r, z + h, t), zp2 = Terms(f, r, z + 2 * h, t);
      for (int k = 0; k < 4; ++k) {
        const double dudt = d4(tm2.u[k], tm1.u[k], tp1.u[k], tp2.u[k], ht);
        const double div_r = d4(rm2.rfr[k], rm1.rfr[k], rp1.rfr[k], rp2.rfr[k], h) / r;
        const double div_z = d4(zm2.fz[k], zm1.fz[k], zp1.fz[k], zp2.fz[k], h);
        const double source = (k == 1) ? c0.p_total / r : 0.0;
        res[k] = std::fmax(res[k], std::fabs(dudt + div_r + div_z - source));
        scale[k] = std::fmax(scale[k], std::fabs(dudt));
      }
      const double dpsi_dt = d4(tm2.psi, tm1.psi, tp1.psi, tp2.psi, ht);
      const double dpsi_dr = d4(rm2.psi, rm1.psi, rp1.psi, rp2.psi, h);
      const double dpsi_dz = d4(zm2.psi, zm1.psi, zp1.psi, zp2.psi, h);
      res[4] = std::fmax(res[4], std::fabs(dpsi_dt + c0.v_r * dpsi_dr + c0.v_z * dpsi_dz));
      scale[4] = std::fmax(scale[4], std::fabs(dpsi_dt));
      // Field against the curl of psi; rates against the time difference.
      cyl::PointState w, dw, wm2, wm1, wp1, wp2;
      f.Evaluate(r, z, t, w, &dw);
      f.Evaluate(r, z, t - 2 * ht, wm2, nullptr);
      f.Evaluate(r, z, t - ht, wm1, nullptr);
      f.Evaluate(r, z, t + ht, wp1, nullptr);
      f.Evaluate(r, z, t + 2 * ht, wp2, nullptr);
      curl_err = std::fmax(curl_err, std::fabs(w.b_r + dpsi_dz / r));
      curl_err = std::fmax(curl_err, std::fabs(w.b_z - dpsi_dr / r));
      b_scale = std::fmax(b_scale, std::hypot(w.b_r, w.b_z));
      const double an[7] = {dw.rho, dw.v_r, dw.v_z, dw.p, dw.psi, dw.b_r, dw.b_z};
      const double fd[7] = {d4(wm2.rho, wm1.rho, wp1.rho, wp2.rho, ht),
                            d4(wm2.v_r, wm1.v_r, wp1.v_r, wp2.v_r, ht),
                            d4(wm2.v_z, wm1.v_z, wp1.v_z, wp2.v_z, ht),
                            d4(wm2.p, wm1.p, wp1.p, wp2.p, ht),
                            d4(wm2.psi, wm1.psi, wp1.psi, wp2.psi, ht),
                            d4(wm2.b_r, wm1.b_r, wp1.b_r, wp2.b_r, ht),
                            d4(wm2.b_z, wm1.b_z, wp1.b_z, wp2.b_z, ht)};
      for (int k = 0; k < 7; ++k) {
        rate_err[k] = std::fmax(rate_err[k], std::fabs(an[k] - fd[k]));
        rate_scale[k] = std::fmax(rate_scale[k], std::fabs(an[k]));
      }
    }
  }
  curl_mismatch = curl_err / b_scale;
  for (int k = 0; k < 7; ++k)
    if (rate_scale[k] > 0.0) rate_mismatch = std::fmax(rate_mismatch, rate_err[k] / rate_scale[k]);
  double worst = 0.0;
  for (int k = 0; k < 5; ++k) worst = std::fmax(worst, res[k] / scale[k]);
  return worst;
}

}  // namespace

int main() {
  Reporter rep;

  // ---- stencils (coefficients: see stencils.hpp) ----
  CheckStencil(rep, "EdgeFromAverages5", 4, 1.0 / 60.0,
               [](int d, double x0) {
                 return st::EdgeFromAverages5(Mean(x0 - 3, d), Mean(x0 - 2, d), Mean(x0 - 1, d),
                                              Mean(x0, d), Mean(x0 + 1, d));
               },
               [](int d, double x0) { return Pow(x0, d); });
  CheckStencil(rep, "EdgeFromAverages5 (mirrored)", 4, 1.0 / 60.0,
               [](int d, double x0) {
                 return st::EdgeFromAverages5(Mean(x0 + 2, d), Mean(x0 + 1, d), Mean(x0, d),
                                              Mean(x0 - 1, d), Mean(x0 - 2, d));
               },
               [](int d, double x0) { return Pow(x0, d); });
  CheckStencil(rep, "average -> point", 3, 3.0 / 640.0,
               [](int d, double x0) {
                 return Mean(x0, d) - st::kAverageToPoint *
                                          st::SecondDifference(Mean(x0 - 1, d), Mean(x0, d),
                                                               Mean(x0 + 1, d));
               },
               [](int d, double x0) { return Pow(x0 + 0.5, d); });
  CheckStencil(rep, "point -> average", 3, 17.0 / 5760.0,
               [](int d, double x0) {
                 return Pow(x0 + 0.5, d) +
                        st::kAverageToPoint * st::SecondDifference(Pow(x0 - 0.5, d),
                                                                   Pow(x0 + 0.5, d),
                                                                   Pow(x0 + 1.5, d));
               },
               [](int d, double x0) { return Mean(x0, d); });
  CheckStencil(rep, "Midpoint4", 3, 3.0 / 128.0,
               [](int d, double x0) {
                 return st::Midpoint4(Pow(x0 - 1, d), Pow(x0, d), Pow(x0 + 1, d), Pow(x0 + 2, d));
               },
               [](int d, double x0) { return Pow(x0 + 0.5, d); });
  CheckStencil(rep, "StaggeredDifference4", 4, 3.0 / 640.0,
               [](int d, double x0) {
                 return st::StaggeredDifference4(Pow(x0 - 1, d), Pow(x0, d), Pow(x0 + 1, d),
                                                 Pow(x0 + 2, d));
               },
               [](int d, double x0) { return d == 0 ? 0.0 : d * Pow(x0 + 0.5, d - 1); });
  CheckStencil(rep, "CentralDifference4", 4, 1.0 / 30.0,
               [](int d, double x0) {
                 return st::CentralDifference4(Pow(x0 - 2, d), Pow(x0 - 1, d), Pow(x0 + 1, d),
                                               Pow(x0 + 2, d));
               },
               [](int d, double x0) { return d == 0 ? 0.0 : d * Pow(x0, d - 1); });
  CheckStencil(rep, "CentralDifference6", 6, 1.0 / 140.0,
               [](int d, double x0) {
                 return st::CentralDifference6(Pow(x0 - 3, d), Pow(x0 - 2, d), Pow(x0 - 1, d),
                                               Pow(x0 + 1, d), Pow(x0 + 2, d), Pow(x0 + 3, d));
               },
               [](int d, double x0) { return d == 0 ? 0.0 : d * Pow(x0, d - 1); });
  CheckStencil(rep, "SixthDifference", 5, 1.0,
               [](int d, double x0) {
                 return st::SixthDifference(Pow(x0 - 3, d), Pow(x0 - 2, d), Pow(x0 - 1, d),
                                            Pow(x0, d), Pow(x0 + 1, d), Pow(x0 + 2, d),
                                            Pow(x0 + 3, d));
               },
               [](int, double) { return 0.0; });
  CheckStencil(rep, "IntervalMean4", 3, 11.0 / 720.0,
               [](int d, double x0) {
                 return st::IntervalMean4(Pow(x0 - 1, d), Pow(x0, d), Pow(x0 + 1, d),
                                          Pow(x0 + 2, d));
               },
               [](int d, double x0) { return Mean(x0, d); });
  {
    // Lagrange6 reproduces quintics at an arbitrary abscissa; weights sum to 1.
    double w[6];
    st::Lagrange6(2.37, w);
    double sum = 0.0, worst = 0.0;
    for (int k = 0; k < 6; ++k) sum += w[k];
    for (int d = 0; d <= 5; ++d) {
      double v = 0.0;
      for (int k = 0; k < 6; ++k) v += w[k] * Pow(k, d);
      worst = std::fmax(worst, std::fabs(v - Pow(2.37, d)) / Pow(2.37, d));
    }
    rep.AtMost("Lagrange6 weights sum to one", std::fabs(sum - 1.0), 1e-14);
    rep.AtMost("Lagrange6 exact to degree 5", worst, 1e-13);
  }

  // ---- Gauss-Legendre ----
  {
    double worst_sum = 0.0, worst_exact = 0.0;
    for (int n = 1; n <= 12; ++n) {
      const cyl::GaussLegendreRule g = cyl::MakeGaussLegendreRule(n);
      double sum = 0.0;
      for (double w : g.w) sum += w;
      worst_sum = std::fmax(worst_sum, std::fabs(sum - 1.0));
      // int_{-1/2}^{1/2} x^d dx = 2 (1/2)^(d+1)/(d+1) for even d, 0 for odd d.
      for (int d = 0; d <= 2 * n - 1; ++d) {
        double v = 0.0;
        for (std::size_t k = 0; k < g.x.size(); ++k) v += g.w[k] * Pow(g.x[k], d);
        const double exact = (d % 2 == 0) ? 2.0 * Pow(0.5, d + 1) / (d + 1) : 0.0;
        worst_exact = std::fmax(worst_exact, std::fabs(v - exact));
      }
    }
    rep.AtMost("Gauss-Legendre weights sum to one (n = 1..12)", worst_sum, 4e-15);
    rep.AtMost("Gauss-Legendre exact to degree 2n-1 (n = 1..12)", worst_exact, 4e-15);
    const cyl::GaussLegendreRule g2 = cyl::MakeGaussLegendreRule(2);
    rep.AtMost("Gauss-Legendre 2-point abscissa 1/(2 sqrt 3)",
               std::fabs(g2.x[1] - 0.5 / std::sqrt(3.0)), 1e-15);
  }

  // ---- Bessel functions ----
  {
    // Power series J_n(x) = sum (-1)^m (x/2)^(2m+n) / (m! (m+n)!), accurate
    // for x <= 10 (terms peak near 1e3, cancellation loses ~3 digits at most).
    double worst_series = 0.0;
    for (double x = 0.0; x <= 10.0; x += 0.37) {
      double j0 = 1.0, j1 = 0.5 * x, t0 = 1.0, t1 = 0.5 * x;
      for (int m = 1; m < 60; ++m) {
        t0 *= -(0.25 * x * x) / (static_cast<double>(m) * m);
        t1 *= -(0.25 * x * x) / (static_cast<double>(m) * (m + 1));
        j0 += t0;
        j1 += t1;
      }
      double a = 0.0, b = 0.0;
      cyl::BesselJ01(x, a, b);
      worst_series = std::fmax(worst_series, std::fmax(std::fabs(a - j0), std::fabs(b - j1)));
    }
    rep.AtMost("BesselJ01 against the power series, 0 <= x <= 10", worst_series, 1e-12);
    double worst_lib = 0.0;
    for (double x = 0.0; x <= 480.0; x += 0.731) {
      double a = 0.0, b = 0.0;
      cyl::BesselJ01(x, a, b);
      worst_lib = std::fmax(worst_lib, std::fabs(a - std::cyl_bessel_j(0.0, x)));
      worst_lib = std::fmax(worst_lib, std::fabs(b - std::cyl_bessel_j(1.0, x)));
    }
    // The library function itself is accurate to about 1.4e-13 at large
    // arguments (measured against the 300-digit series below), so this is a
    // consistency check at 1e-12; the accuracy check follows.
    rep.AtMost("BesselJ01 against std::cyl_bessel_j, 0 <= x <= 480", worst_lib, 1e-12);
    // Reference values: the power series summed in 300-digit decimal
    // arithmetic (python3 decimal module), rounded to double.
    struct Ref {
      double x, j0, j1;
    };
    const Ref refs[] = {{100.0, 0.019985850304223122, -0.077145352014112156},
                        {250.25, -0.014544124120026990, -0.048324067521795286},
                        {480.5, -0.021192572787581108, 0.029571631967646003}};
    double worst_ref = 0.0;
    for (const Ref& r : refs) {
      double a = 0.0, b = 0.0;
      cyl::BesselJ01(r.x, a, b);
      worst_ref = std::fmax(worst_ref, std::fmax(std::fabs(a - r.j0), std::fabs(b - r.j1)));
    }
    rep.AtMost("BesselJ01 against 300-digit series values at x = 100, 250.25, 480.5", worst_ref,
               2e-15);
    double a = 0.0, b = 0.0;
    cyl::BesselJ01(2.404825557695773, a, b);  // first zero of J0
    rep.AtMost("J0 at its first zero 2.404825557695773", std::fabs(a), 1e-15);
    cyl::BesselJ01(3.831705970207512, a, b);  // first positive zero of J1
    rep.AtMost("J1 at its first zero 3.831705970207512", std::fabs(b), 1e-15);
    bool refused = false;
    try {
      cyl::BesselJ01(-1.0, a, b);
    } catch (const AMPS::MHD::Reference::ReferenceError&) {
      refused = true;
    }
    rep.Check(refused, "BesselJ01 refuses a negative argument", "ReferenceError thrown");
  }

  // ---- analytic fields against the PDEs (finite differences) ----
  const double rho0 = 1.0, va = 1.0, a = 1.5;
  const double b0 = std::sqrt(kMu0 * rho0) * va, p0 = rho0 * a * a / kGamma;
  {
    const cyl::HomologousField h(rho0, p0, b0, 0.5 * b0, 0.2, 0.4, kGamma);
    double curl = 0.0, rate = 0.0;
    // Time step 2e-4 s: the fourth-order time difference of s^5 = (t0/(t+t0))^5
    // has a relative truncation error (ht^4/30) 3024/(t+t0)^4 = 1.7e-10.
    const double res = PdeResidual(h, 0.03, 1e-3, 2e-4, curl, rate);
    rep.AtMost("homologous field: residual of the nonlinear cylindrical MHD equations", res,
               1e-8);
    rep.AtMost("homologous field: B equals the curl of psi", curl, 1e-9);
    rep.AtMost("homologous field: analytic rates equal the time difference", rate, 1e-8);
  }
  for (int branch = 0; branch < 2; ++branch) {
    const auto br = branch == 0 ? cyl::BesselModeField::Branch::kFast
                                : cyl::BesselModeField::Branch::kSlow;
    const std::string tag = branch == 0 ? "fast" : "slow";
    // The mode solves the equations to first order in its amplitude: the
    // residual relative to the O(amplitude) rates must be proportional to the
    // amplitude.  Two amplitudes are used; both are large enough that the
    // rounding of the finite differences (about 2e-12 / amplitude, dominated
    // by psi, whose perturbation is the smallest fraction of its background)
    // is negligible.
    double res[2] = {0.0, 0.0};
    const double amps[2] = {1e-2, 1e-3};
    for (int k = 0; k < 2; ++k) {
      const cyl::BesselModeField m(rho0, p0, b0, kGamma, kMu0, 3.0 * std::acos(-1.0),
                                   2.0 * std::acos(-1.0), br, amps[k], 0.3);
      const std::array<double, 2> er = m.EigenResiduals();
      double curl = 0.0, rate = 0.0;
      res[k] = PdeResidual(m, 0.05, 1e-3, 1e-4, curl, rate);
      if (k == 0) {
        rep.AtMost("Bessel " + tag + " mode: eigen-equation residuals", std::fmax(er[0], er[1]),
                   1e-14);
        rep.AtMost("Bessel " + tag + " mode: B equals the curl of psi", curl, 1e-9);
        rep.AtMost("Bessel " + tag + " mode: analytic rates equal the time difference", rate,
                   1e-8);
      }
    }
    rep.AtMost("Bessel " + tag + " mode: residual of the equations / amplitude, amplitude 1e-2",
               res[0] / amps[0], 3.0);
    rep.Within("Bessel " + tag + " mode: residual is second order (ratio for amplitude / 10)",
               res[1] / res[0], 0.08, 0.125);
  }
  {
    // A deliberately wrong field must NOT satisfy the equations: the fast
    // eigenvector evolved with the slow frequency is not a solution.  This
    // shows that the residual check above can fail.
    class WrongMode : public cyl::AnalyticField {
     public:
      WrongMode(const cyl::BesselModeField& f, double ratio) : f_(f), ratio_(ratio) {}
      void Evaluate(double r, double z, double t, cyl::PointState& v,
                    cyl::PointState* rate) const override {
        f_.Evaluate(r, z, ratio_ * t, v, rate);
        if (rate) {
          rate->rho *= ratio_;
          rate->v_r *= ratio_;
          rate->v_z *= ratio_;
          rate->p *= ratio_;
          rate->psi *= ratio_;
          rate->b_r *= ratio_;
          rate->b_z *= ratio_;
        }
      }

     private:
      const cyl::BesselModeField& f_;
      double ratio_;
    };
    const cyl::BesselModeField m(rho0, p0, b0, kGamma, kMu0, 3.0 * std::acos(-1.0),
                                 2.0 * std::acos(-1.0), cyl::BesselModeField::Branch::kFast,
                                 1e-6, 0.3);
    const WrongMode wrong(m, 0.5);
    double curl = 0.0, rate = 0.0;
    const double res = PdeResidual(wrong, 0.05, 1e-3, 1e-4, curl, rate);
    rep.AtLeast("control: a mode with the wrong frequency violates the equations", res, 0.1);
  }

  // ---- input validation ----
  {
    auto refused = [](const cyl::GridSpec& g) {
      try {
        cyl::ValidateGrid(g);
      } catch (const AMPS::MHD::Reference::ReferenceError& e) {
        return e.kind() == AMPS::MHD::Reference::ErrorKind::kInvalidInput;
      }
      return false;
    };
    cyl::GridSpec ok{0.9, 1.9, 0.0, 1.0, 64, 64};
    bool accepted = true;
    try {
      cyl::ValidateGrid(ok);
    } catch (...) {
      accepted = false;
    }
    rep.Check(accepted, "ValidateGrid accepts the default ring mesh", "no exception");
    cyl::GridSpec axis{0.03, 1.03, 0.0, 1.0, 64, 64};  // r_min - 3 dr < 0
    rep.Check(refused(axis), "ValidateGrid refuses exterior layers reaching the axis",
              "INVALID_INPUT");
    cyl::GridSpec few{0.9, 1.9, 0.0, 1.0, 4, 64};
    rep.Check(refused(few), "ValidateGrid refuses fewer than 6 cells", "INVALID_INPUT");
    cyl::GridSpec empty{1.9, 0.9, 0.0, 1.0, 64, 64};
    rep.Check(refused(empty), "ValidateGrid refuses an empty domain", "INVALID_INPUT");
  }
#ifdef AMHD_CYLINDRICAL_BOUNDS_CHECK
  {
    cyl::Array2D arr(-3, 5, -3, 7);
    bool thrown = false;
    try {
      arr(5, 0) = 1.0;
    } catch (const AMPS::MHD::Reference::ReferenceError&) {
      thrown = true;
    }
    rep.Check(thrown, "Array2D range check trips on an out-of-range index", "ReferenceError");
  }
#else
  rep.NotRun("Array2D range check", "build without AMHD_CYLINDRICAL_BOUNDS_CHECK (non-Debug)");
#endif

  return rep.Finish("test_operators");
}
