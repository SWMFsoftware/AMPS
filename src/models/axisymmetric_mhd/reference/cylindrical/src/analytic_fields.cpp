// analytic_fields.cpp -- Gauss-Legendre rule, Bessel J0/J1 and the analytic
// states declared in analytic_fields.hpp.  SI units throughout.

#include "amps_mhd_reference_cylindrical/analytic_fields.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace AMPS::MHD::Reference::Cylindrical {

namespace {

const double kPi = std::acos(-1.0);

void RequirePositive(double v, const char* name, const char* where) {
  if (!(v > 0.0) || !std::isfinite(v))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be positive and finite, got " +
                             std::to_string(v));
}

void RequireFinite(double v, const char* name, const char* where) {
  if (!std::isfinite(v))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be finite");
}

}  // namespace

GaussLegendreRule MakeGaussLegendreRule(int n) {
  const char* where = "Cylindrical::MakeGaussLegendreRule";
  if (n < 1 || n > 64)
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "number of points must be in [1, 64], got " +
                             std::to_string(n));
  GaussLegendreRule rule;
  rule.x.resize(static_cast<std::size_t>(n));
  rule.w.resize(static_cast<std::size_t>(n));
  for (int k = 0; k < n; ++k) {
    // Chebyshev-like starting guess for the k-th root of P_n (largest first).
    double x = std::cos(kPi * (k + 0.75) / (n + 0.5));
    double dp = 0.0;
    // Newton iteration; quadratic convergence reaches round-off in <= 6
    // iterations from this guess, 100 is a guard against a stalled loop.
    bool converged = false;
    for (int it = 0; it < 100; ++it) {
      // Three-term recurrence (m+1) P_{m+1} = (2m+1) x P_m - m P_{m-1}.
      double p_prev = 1.0, p_cur = x;
      for (int m = 1; m < n; ++m) {
        const double p_next = ((2 * m + 1) * x * p_cur - m * p_prev) / (m + 1);
        p_prev = p_cur;
        p_cur = p_next;
      }
      if (n == 1) p_prev = 1.0;
      // P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1).
      dp = n * (x * p_cur - p_prev) / (x * x - 1.0);
      const double dx = p_cur / dp;
      x -= dx;
      if (std::fabs(dx) <= 4.0 * std::numeric_limits<double>::epsilon()) {
        converged = true;
        break;
      }
    }
    if (!converged)
      throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                           "Newton iteration for a Legendre root stalled");
    // Recompute P_n' at the converged root for the weight 2/((1-x^2) P_n'^2).
    double p_prev = 1.0, p_cur = x;
    for (int m = 1; m < n; ++m) {
      const double p_next = ((2 * m + 1) * x * p_cur - m * p_prev) / (m + 1);
      p_prev = p_cur;
      p_cur = p_next;
    }
    if (n == 1) p_prev = 1.0;
    dp = n * (x * p_cur - p_prev) / (x * x - 1.0);
    const double w = 2.0 / ((1.0 - x * x) * dp * dp);
    // Map from [-1, 1] to [-1/2, 1/2]; store in increasing order.
    rule.x[static_cast<std::size_t>(n - 1 - k)] = 0.5 * x;
    rule.w[static_cast<std::size_t>(n - 1 - k)] = 0.5 * w;
  }
  return rule;
}

void BesselJ01(double x, double& j0, double& j1) {
  const char* where = "Cylindrical::BesselJ01";
  if (!std::isfinite(x) || x < 0.0 || x > 500.0)
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "argument must be in [0, 500], got " + std::to_string(x));
  // The integrand cos(n s - x sin s) is even and 2 pi periodic in s, so the
  // M-point midpoint rule on [0, pi] is the 2M-point rule on a full period.
  // Its error is the sum of the aliased Fourier coefficients, which are Bessel
  // functions of order >= 2M - 1.  For order m > e x / 2 these decay faster
  // than (e x / (2 m))^m; with M = ceil(x) + 40 the order is >= 2x + 79 and
  // the bound is below (e/4)^79 ~ 6e-14 times a factor that itself vanishes
  // for x -> 0, in practice below 1e-16 for all x in range (verified against
  // the power series and the library function in tests/test_operators.cpp).
  //
  // The nodes s_k = pi (k + 1/2)/M are symmetric about pi/2, so with M even
  // only the first half is summed: cos(x sin s) is even about pi/2, and in
  // cos(s - x sin s) = cos s cos(x sin s) + sin s sin(x sin s) the first term
  // is odd about pi/2 and cancels.  Hence
  //   J0 = (2/M) sum_{k < M/2} cos(x sin s_k),
  //   J1 = (2/M) sum_{k < M/2} sin(s_k) sin(x sin s_k).
  int m = static_cast<int>(std::ceil(x)) + 40;
  if (m % 2 != 0) ++m;
  // sin(s_k) depends on M only; tabulate it once per M (per thread).
  thread_local std::vector<std::vector<double>> sine_tables;
  const std::size_t slot = static_cast<std::size_t>(m / 2);
  if (sine_tables.size() <= slot) sine_tables.resize(slot + 1);
  std::vector<double>& sines = sine_tables[slot];
  if (sines.empty()) {
    sines.resize(slot);
    for (int k = 0; k < m / 2; ++k) sines[static_cast<std::size_t>(k)] = std::sin(kPi * (k + 0.5) / m);
  }
  double s0 = 0.0, s1 = 0.0;
  for (const double sn : sines) {
    const double xs = x * sn;
    s0 += std::cos(xs);
    s1 += sn * std::sin(xs);
  }
  j0 = 2.0 * s0 / m;
  j1 = 2.0 * s1 / m;
}

// ---------------------------------------------------------------------------

UniformAxialField::UniformAxialField(double rho_kg_m3, double p_Pa, double bz_T)
    : rho_(rho_kg_m3), p_(p_Pa), bz_(bz_T) {
  const char* where = "Cylindrical::UniformAxialField";
  RequirePositive(rho_, "density", where);
  RequirePositive(p_, "pressure", where);
  RequireFinite(bz_, "axial field", where);
}

void UniformAxialField::Evaluate(double r_m, double, double, PointState& value,
                                 PointState* rate) const {
  value.rho = rho_;
  value.v_r = 0.0;
  value.v_z = 0.0;
  value.p = p_;
  value.psi = 0.5 * bz_ * r_m * r_m;  // flux of a uniform B_z through the disc / 2 pi
  value.b_r = 0.0;
  value.b_z = bz_;
  if (rate) *rate = PointState{};
}

RingPressureField::RingPressureField(double rho_kg_m3, double p0_Pa, double bz_T,
                                     double amplitude, double ring_r_m,
                                     double ring_z_m, double sigma_m)
    : rho_(rho_kg_m3),
      p0_(p0_Pa),
      bz_(bz_T),
      amplitude_(amplitude),
      rc_(ring_r_m),
      zc_(ring_z_m),
      sigma_(sigma_m) {
  const char* where = "Cylindrical::RingPressureField";
  RequirePositive(rho_, "density", where);
  RequirePositive(p0_, "pressure", where);
  RequireFinite(bz_, "axial field", where);
  RequirePositive(sigma_, "sigma", where);
  RequireFinite(rc_, "ring radius", where);
  RequireFinite(zc_, "ring height", where);
  if (!std::isfinite(amplitude_) || !(amplitude_ > -1.0))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "amplitude must exceed -1 (positive pressure)");
}

void RingPressureField::Evaluate(double r_m, double z_m, double, PointState& value,
                                 PointState* rate) const {
  const double dr = r_m - rc_, dz = z_m - zc_;
  value.rho = rho_;
  value.v_r = 0.0;
  value.v_z = 0.0;
  value.p = p0_ * (1.0 + amplitude_ * std::exp(-(dr * dr + dz * dz) /
                                               (2.0 * sigma_ * sigma_)));
  value.psi = 0.5 * bz_ * r_m * r_m;
  value.b_r = 0.0;
  value.b_z = bz_;
  if (rate) *rate = PointState{};
}

// ---------------------------------------------------------------------------

BesselModeField::BesselModeField(double rho_kg_m3, double p0_Pa, double bz_T,
                                 double gamma, double mu0, double k_r_per_m,
                                 double k_z_per_m, Branch branch,
                                 double amplitude, double phase_rad)
    : rho_(rho_kg_m3),
      p0_(p0_Pa),
      bz_(bz_T),
      a2_(0.0),
      va2_(0.0),
      kr_(k_r_per_m),
      kz_(k_z_per_m),
      amplitude_(amplitude),
      phase_(phase_rad) {
  const char* where = "Cylindrical::BesselModeField";
  RequirePositive(rho_, "density", where);
  RequirePositive(p0_, "pressure", where);
  RequirePositive(std::fabs(bz_), "|axial field|", where);
  RequirePositive(gamma - 1.0, "gamma - 1", where);
  RequirePositive(mu0, "mu0", where);
  RequirePositive(kr_, "radial wavenumber", where);
  RequirePositive(kz_, "axial wavenumber", where);
  RequireFinite(amplitude_, "amplitude", where);
  RequireFinite(phase_, "phase", where);
  a2_ = gamma * p0_ / rho_;          // sound speed squared [m^2 s^-2]
  va2_ = bz_ * bz_ / (mu0 * rho_);   // Alfven speed squared [m^2 s^-2]
  // Symmetric 2x2 problem  omega^2 (X, Z) = [[A, B], [B, C]] (X, Z).
  const double k2 = kr_ * kr_ + kz_ * kz_;
  const double A = a2_ * kr_ * kr_ + va2_ * k2;
  const double B = a2_ * kr_ * kz_;
  const double C = a2_ * kz_ * kz_;
  const double disc = std::sqrt((A - C) * (A - C) + 4.0 * B * B);
  // Fast root: no cancellation.  Slow root from the product of the roots
  // (A C - B^2 = a^2 vA^2 k^2 kz^2 > 0), which avoids the subtraction
  // (A + C) - disc.
  const double w2_fast = 0.5 * ((A + C) + disc);
  const double w2_slow = (A * C - B * B) / w2_fast;
  const double w2 = (branch == Branch::kFast) ? w2_fast : w2_slow;
  omega_ = std::sqrt(w2);
  // Eigenvector from whichever row is better conditioned.
  double x1 = w2 - C, z1 = B;   // second row: (w2 - C) Z = B X
  double x2 = B, z2 = w2 - A;   // first row:  (w2 - A) X = B Z
  double X = x1, Z = z1;
  if (std::hypot(x2, z2) > std::hypot(x1, z1)) {
    X = x2;
    Z = z2;
  }
  // Normalise the compression: kR X + kZ Z = -1/gamma gives
  // delta p = -rho0 a^2 (kR X + kz Z) J0 cos T = p0 J0 cos T per unit amplitude.
  const double compression = kr_ * X + kz_ * Z;
  if (!(std::fabs(compression) > 1e-12 * std::hypot(X, Z) * std::sqrt(k2)))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "mode is incompressible; cannot normalise by pressure");
  const double scale = -(1.0 / gamma) / compression;
  x_ = X * scale;  // [m]
  z_ = Z * scale;  // [m]
}

std::array<double, 2> BesselModeField::EigenResiduals() const {
  const double k2 = kr_ * kr_ + kz_ * kz_;
  const double A = a2_ * kr_ * kr_ + va2_ * k2;
  const double B = a2_ * kr_ * kz_;
  const double C = a2_ * kz_ * kz_;
  const double w2 = omega_ * omega_;
  const double norm = w2 * std::hypot(x_, z_);
  return {std::fabs(w2 * x_ - (A * x_ + B * z_)) / norm,
          std::fabs(w2 * z_ - (B * x_ + C * z_)) / norm};
}

void BesselModeField::Evaluate(double r_m, double z_m, double t_s,
                               PointState& value, PointState* rate) const {
  auto it = bessel_cache_.find(r_m);
  if (it == bessel_cache_.end()) {
    std::array<double, 2> j{};
    BesselJ01(kr_ * r_m, j[0], j[1]);
    it = bessel_cache_.emplace(r_m, j).first;
  }
  const double j0 = it->second[0], j1 = it->second[1];
  const double c = std::cos(kz_ * z_m), s = std::sin(kz_ * z_m);
  const double ph = omega_ * t_s + phase_;
  const double T = std::cos(ph);
  const double Td = -omega_ * std::sin(ph);    // dT/dt
  const double Tdd = -omega_ * omega_ * T;     // d2T/dt2
  const double ax = amplitude_ * x_, az = amplitude_ * z_;
  // Spatial factors of each perturbation (multiply by T, Td or Tdd).
  const double f_rho = (p0_ / a2_) * amplitude_ * j0 * c;  // p0/a^2 = rho0/gamma
  const double f_p = p0_ * amplitude_ * j0 * c;
  const double f_vr = ax * j1 * c;   // xi_R / T
  const double f_vz = az * j0 * s;   // xi_z / T
  const double f_psi = -r_m * bz_ * ax * j1 * c;
  const double f_br = -bz_ * kz_ * ax * j1 * s;
  const double f_bz = -bz_ * kr_ * ax * j0 * c;
  value.rho = rho_ + f_rho * T;
  value.p = p0_ + f_p * T;
  value.v_r = f_vr * Td;
  value.v_z = f_vz * Td;
  value.psi = 0.5 * bz_ * r_m * r_m + f_psi * T;
  value.b_r = f_br * T;
  value.b_z = bz_ + f_bz * T;
  if (rate) {
    rate->rho = f_rho * Td;
    rate->p = f_p * Td;
    rate->v_r = f_vr * Tdd;
    rate->v_z = f_vz * Tdd;
    rate->psi = f_psi * Td;
    rate->b_r = f_br * Td;
    rate->b_z = f_bz * Td;
  }
}

// ---------------------------------------------------------------------------

HomologousField::HomologousField(double rho_kg_m3, double p0_Pa, double bz_T,
                                 double cusp_gradient_T_per_m, double t0_s,
                                 double z_center_m, double gamma)
    : rho_(rho_kg_m3),
      p0_(p0_Pa),
      bz_(bz_T),
      g_(cusp_gradient_T_per_m),
      t0_(t0_s),
      zc_(z_center_m),
      gamma_(gamma) {
  const char* where = "Cylindrical::HomologousField";
  RequirePositive(rho_, "density", where);
  RequirePositive(p0_, "pressure", where);
  RequireFinite(bz_, "axial field", where);
  RequireFinite(g_, "cusp gradient", where);
  RequirePositive(t0_, "expansion time", where);
  RequireFinite(zc_, "expansion centre", where);
  RequirePositive(gamma_ - 1.0, "gamma - 1", where);
}

void HomologousField::Evaluate(double r_m, double z_m, double t_s,
                               PointState& value, PointState* rate) const {
  if (!(t_s + t0_ > 0.0))
    throw ReferenceError(ErrorKind::kInvalidInput, "Cylindrical::HomologousField",
                         "time must exceed -t0");
  const double s = t0_ / (t_s + t0_);   // scale factor, 1 at t = 0
  const double ds = -s * s / t0_;       // ds/dt
  const double dzc = z_m - zc_;
  const double s2 = s * s, s3 = s2 * s;
  value.rho = rho_ * s3;
  value.p = p0_ * std::pow(s, 3.0 * gamma_);
  value.v_r = r_m * s / t0_;
  value.v_z = dzc * s / t0_;
  value.psi = 0.5 * bz_ * s2 * r_m * r_m - g_ * s3 * r_m * r_m * dzc;
  value.b_r = g_ * s3 * r_m;
  value.b_z = bz_ * s2 - 2.0 * g_ * s3 * dzc;
  if (rate) {
    rate->rho = 3.0 * rho_ * s2 * ds;
    rate->p = 3.0 * gamma_ * p0_ * std::pow(s, 3.0 * gamma_ - 1.0) * ds;
    rate->v_r = r_m * ds / t0_;
    rate->v_z = dzc * ds / t0_;
    rate->psi = (bz_ * s * r_m * r_m - 3.0 * g_ * s2 * r_m * r_m * dzc) * ds;
    rate->b_r = 3.0 * g_ * s2 * r_m * ds;
    rate->b_z = (2.0 * bz_ * s - 6.0 * g_ * s2 * dzc) * ds;
  }
}

}  // namespace AMPS::MHD::Reference::Cylindrical
