// amps_mhd_reference_cylindrical/analytic_fields.hpp
//
// Pointwise analytic MHD states in cylindrical (R, z) geometry.  They serve
// three purposes in the cylindrical reference:
//   1. initial data (cell integrals are obtained by Gauss-Legendre quadrature
//      of the pointwise state, the flux function is sampled at the nodes);
//   2. exterior data: the state outside the computational domain, including
//      its time derivative (see Solver: the exterior cells are advanced with
//      the analytic rate by the same Runge-Kutta stages as the interior);
//   3. exact solutions against which the scheme itself is verified.
//
// Conventions (SI, laboratory frame, axisymmetric, no phi components):
//   rho [kg m^-3], v_r, v_z [m s^-1], p [Pa] (thermal), b_r, b_z [T],
//   psi [T m^2] = R A_phi = (poloidal flux through the disc of radius R)/(2 pi),
//   so that  B_R = -(1/R) dpsi/dz  and  B_z = (1/R) dpsi/dR.
// A field must return b_r, b_z consistent with its own psi.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_ANALYTIC_FIELDS_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_ANALYTIC_FIELDS_HPP

#include <array>
#include <unordered_map>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

/// Primitive state at one point (or its partial time derivative at fixed
/// (R, z), in the same units per second).
struct PointState {
  double rho = 0.0;  ///< mass density [kg m^-3]
  double v_r = 0.0;  ///< radial velocity [m s^-1]
  double v_z = 0.0;  ///< axial velocity [m s^-1]
  double p = 0.0;    ///< thermal pressure [Pa]
  double psi = 0.0;  ///< flux function per radian [T m^2]
  double b_r = 0.0;  ///< radial magnetic field [T]
  double b_z = 0.0;  ///< axial magnetic field [T]
};

/// Interface of an analytic state.
class AnalyticField {
 public:
  virtual ~AnalyticField() = default;
  /// State at (r_m, z_m, t_s).  If rate != nullptr it receives the partial
  /// time derivative of every member at fixed position.
  virtual void Evaluate(double r_m, double z_m, double t_s, PointState& value,
                        PointState* rate) const = 0;
  /// True if the state does not depend on time (rates identically zero); the
  /// solver then skips the exterior-rate quadrature.
  virtual bool IsStationary() const { return false; }
};

/// Gauss-Legendre rule with n points on [-1/2, 1/2]: abscissae x_k and weights
/// w_k with sum(w_k) = 1, exact for polynomials of degree <= 2n - 1.  The
/// abscissae are the roots of the Legendre polynomial P_n found by Newton
/// iteration to machine precision (no tabulated constants).  Throws
/// ReferenceError(kInvalidInput) unless 1 <= n <= 64.
struct GaussLegendreRule {
  std::vector<double> x;  ///< abscissae in (-1/2, 1/2), increasing
  std::vector<double> w;  ///< weights, sum = 1
};
GaussLegendreRule MakeGaussLegendreRule(int n);

/// Bessel functions J0(x) and J1(x) of the first kind for x >= 0 from the
/// integral representation J_n(x) = (1/pi) int_0^pi cos(n s - x sin s) ds,
/// evaluated with the midpoint rule.  The integrand is an entire periodic
/// function, so the rule converges geometrically; the number of points is
/// chosen from x so that the truncation error is below 1e-16.  Throws
/// ReferenceError(kInvalidInput) for x < 0 or x > 500 or non-finite x.
void BesselJ01(double x, double& j0, double& j1);

// ---------------------------------------------------------------------------
// Concrete fields
// ---------------------------------------------------------------------------

/// Uniform stationary state at rest with a uniform axial field B_z = bz0:
/// psi = bz0 R^2 / 2.  This is the unperturbed exterior of magnetic-ring-1.
class UniformAxialField : public AnalyticField {
 public:
  UniformAxialField(double rho_kg_m3, double p_Pa, double bz_T);
  void Evaluate(double r_m, double z_m, double t_s, PointState& value,
                PointState* rate) const override;
  bool IsStationary() const override { return true; }

 private:
  double rho_, p_, bz_;
};

/// Initial state of magnetic-ring-1 (proposal v3 Section 12 item 2, B2): the
/// uniform axial state with, at constant density, the Gaussian overpressure
///   p = p0 (1 + A exp(-[(R - R_c)^2 + (z - z_c)^2] / (2 sigma^2))).
/// Time independent (it is only used at t = 0).
class RingPressureField : public AnalyticField {
 public:
  RingPressureField(double rho_kg_m3, double p0_Pa, double bz_T,
                    double amplitude, double ring_r_m, double ring_z_m,
                    double sigma_m);
  void Evaluate(double r_m, double z_m, double t_s, PointState& value,
                PointState* rate) const override;
  bool IsStationary() const override { return true; }

 private:
  double rho_, p0_, bz_, amplitude_, rc_, zc_, sigma_;
};

/// Standing magnetosonic eigenmode of the LINEARISED equations about the
/// uniform axial state (derivation in README.md, "Linear eigenmodes").  With
/// the displacement
///   xi_R = X J1(kR R) cos(kz z) T(t),   xi_z = Z J0(kR R) sin(kz z) T(t),
///   T(t) = cos(omega t + phase),
/// the perturbations are
///   v = d xi / dt,
///   delta rho = -rho0 (kR X + kz Z) J0 cos(kz z) T,  delta p = a^2 delta rho,
///   delta psi = -R B0 xi_R,
///   delta B_R = -B0 kz X J1 sin(kz z) T,  delta B_z = -B0 kR X J0 cos(kz z) T,
/// and (X, Z) is an eigenvector of
///   omega^2 X = (a^2 kR^2 + vA^2 k^2) X + a^2 kR kz Z,
///   omega^2 Z = a^2 kR kz X + a^2 kz^2 Z,          k^2 = kR^2 + kz^2,
/// i.e. omega^4 - omega^2 k^2 (a^2 + vA^2) + a^2 vA^2 k^2 kz^2 = 0 (fast and
/// slow branch).  The eigenvector is normalised by kR X + kz Z = -1/gamma, so
/// that the field returned is the background plus
///   delta p = amplitude * p0 * J0(kR R) cos(kz z) T(t)
/// (and the other perturbations in proportion); it satisfies the nonlinear
/// equations up to a residual of O(amplitude^2).
class BesselModeField : public AnalyticField {
 public:
  enum class Branch { kFast, kSlow };
  BesselModeField(double rho_kg_m3, double p0_Pa, double bz_T, double gamma,
                  double mu0, double k_r_per_m, double k_z_per_m, Branch branch,
                  double amplitude, double phase_rad);
  void Evaluate(double r_m, double z_m, double t_s, PointState& value,
                PointState* rate) const override;
  double omega_rad_s() const { return omega_; }
  /// Residuals of the two eigen-equations divided by omega^2 |(X, Z)|; both
  /// must be at round-off level (checked by the unit test).
  std::array<double, 2> EigenResiduals() const;

 private:
  double rho_, p0_, bz_, a2_, va2_, kr_, kz_, amplitude_, phase_;
  double omega_ = 0.0, x_ = 0.0, z_ = 0.0;  // eigenvector with kR X + kz Z = -1/gamma
  // J0, J1 are memoised per radius: the solver evaluates the field on a
  // tensor grid of quadrature abscissae at every Runge-Kutta stage.
  mutable std::unordered_map<double, std::array<double, 2>> bessel_cache_;
};

/// Exact NONLINEAR solution: homologous (uniform, isotropic) expansion about
/// the point (R, z) = (0, z_c) carrying a frozen-in current-free field.
/// With s(t) = t0 / (t + t0):
///   v_R = R s / t0,  v_z = (z - z_c) s / t0          (v = x / (t + t0)),
///   rho = rho0 s^3,  p = p0 s^(3 gamma)              (uniform, adiabatic),
///   psi = bz0 s^2 R^2 / 2 - g s^3 R^2 (z - z_c),
///   B_R = g s^3 R,   B_z = bz0 s^2 - 2 g s^3 (z - z_c).
/// The field is the superposition of a uniform axial field and the potential
/// "cusp" field g (R, -2 (z - z_c)); it is curl free, so J x B = 0 although
/// magnetic pressure and tension are separately non-uniform, and the fluid is
/// force free: Dv/Dt = 0.  Flux freezing under v = x/(t + t0) maps B(x, 0) to
/// s^2 B(s x, 0).  (Derivation and check in README.md.)
class HomologousField : public AnalyticField {
 public:
  HomologousField(double rho_kg_m3, double p0_Pa, double bz_T,
                  double cusp_gradient_T_per_m, double t0_s, double z_center_m,
                  double gamma);
  void Evaluate(double r_m, double z_m, double t_s, PointState& value,
                PointState* rate) const override;

 private:
  double rho_, p0_, bz_, g_, t0_, zc_, gamma_;
};

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_ANALYTIC_FIELDS_HPP
