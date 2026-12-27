// amps_mhd_reference_manufactured/surfaces.hpp
//
// The two manufactured surfaces (shock front and material contact), their
// level functions, normals and normal speeds, and the exact states attached
// to them.  The field is manufactured; see parameters.hpp.
//
// Construction (all variants)
//   sheared angle      theta' = theta - kappa ln(r / r_ref),  r_ref = R0
//   front radius       r_s(theta', t) = (R0 + V t)(1 - A sin^2 theta')
//   front level        G_s(r, theta, t) = r - r_s(theta', t)
//   contact level      G_c(r, theta, t) = r - f_c r_s(theta', t)
// The front is G_s = 0 and "upstream" is G_s > 0; the contact is G_c = 0 and
// "ejecta" is G_c < 0.  Between them (G_s <= 0 <= G_c) lies the "sheath".
//
// Derivatives (r_s' = d r_s/d theta' = -(R0 + V t) A sin 2 theta'):
//   dG_s/dr           = 1 + kappa r_s'/r
//   (1/r) dG_s/dtheta = -r_s'/r
//   dG_s/dt           = -d r_s/dt = -V (1 - A sin^2 theta')
// and the same with r_s replaced by f_c r_s for the contact.
//
// Sign conventions
//   * Unit normal n = grad G / |grad G| in (r, theta) components,
//     grad G = (dG/dr, (1/r) dG/dtheta).  n points towards increasing G:
//     from the shocked gas into the upstream wind (front), from the ejecta
//     into the sheath (contact).
//   * Normal speed V_n = -(dG/dt) / |grad G|: positive when the surface moves
//     along +n (into the upstream side).
//   * Signed normal distance d = G / |grad G| (first order in G, exact on the
//     surface): d > 0 on the upstream side.
//   * Tangential unit vector in the meridional plane t = (-n_theta, n_r) in
//     (r, theta) components, so that (n, t, e_phi) is right handed:
//     n x t = e_phi.  For a radial normal t = e_theta.
//   * Planar jump frame of amps_mhd_reference/planar_jump.hpp: x along n,
//     y along t, z along e_phi; the upstream state lies on the +x side and
//     the shock moves towards +x with lab speed V_s > 0.

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_SURFACES_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_SURFACES_HPP

#include "amps_mhd_reference/planar_jump.hpp"
#include "amps_mhd_reference_manufactured/parameters.hpp"

namespace AMPS::MHD::Reference::Manufactured {

/// Sheared angle theta' = theta - kappa ln(r / r_ref) [rad]; for kappa = 0
/// the argument theta_rad is returned unchanged (bit for bit).
double ShearedAngle(const Parameters& parameters, double r_m, double theta_rad);

/// Front radius r_s(theta', t) = (R0 + V t)(1 - A sin^2 theta') [m].
/// Throws kInvalidInput unless R0 + V t > 0.
double FrontRadius(const Parameters& parameters, double theta_prime_rad, double time_s);
/// d r_s / d theta' = -(R0 + V t) A sin(2 theta') [m rad^-1].
double FrontRadiusAngleDerivative(const Parameters& parameters, double theta_prime_rad,
                                  double time_s);
/// d r_s / d t = V (1 - A sin^2 theta') [m s^-1].
double FrontRadiusTimeDerivative(const Parameters& parameters, double theta_prime_rad,
                                 double time_s);
/// Contact radius f_c r_s(theta', t) [m].
double ContactRadius(const Parameters& parameters, double theta_prime_rad, double time_s);

/// A level function and everything derived from it at one point (r, theta, t).
struct LevelSetSample {
  double theta_prime_rad = 0.0;    ///< sheared angle of the point
  double surface_radius_m = 0.0;   ///< r_s(theta', t) (front) or f_c r_s (contact)
  double G_m = 0.0;                ///< level function [m]
  double dG_dr = 0.0;              ///< dG/dr [1]
  double dG_dtheta_over_r = 0.0;   ///< (1/r) dG/dtheta [1]
  double dG_dt_m_s = 0.0;          ///< dG/dt [m s^-1]
  double gradient_norm = 0.0;      ///< |grad G| [1], never zero
  double normal_r = 0.0;           ///< n_r
  double normal_theta = 0.0;       ///< n_theta
  double normal_speed_m_s = 0.0;   ///< V_n = -(dG/dt)/|grad G| [m s^-1]
  double distance_m = 0.0;         ///< d = G/|grad G| [m]
};

/// Level function G_s of the front at (r, theta, t), any kappa.
/// Throws kInvalidInput for non-finite arguments, r <= 0 or R0 + V t <= 0.
LevelSetSample EvaluateFrontLevelSet(const Parameters& parameters, double r_m, double theta_rad,
                                     double time_s);
/// Level function G_c of the contact at (r, theta, t), any kappa.
LevelSetSample EvaluateContactLevelSet(const Parameters& parameters, double r_m,
                                       double theta_rad, double time_s);

/// Everything known about the front at the surface point with parameter
/// theta' at time t.  For kappa = 0 (theta' = theta, the colatitude) these are
/// the EXACT answers a shock tracker has to reproduce.
///
/// States: "upstream" is state 1 (the wind at the front point), "downstream"
/// state 2 (fast-shock solution of SolveFastShock for state 1 in the planar
/// frame x = n, y = t, shock speed V_s, transformed back to (r, theta)
/// components), "ejecta" state 3 (state 2 with rho multiplied by D and C = 1).
struct FrontData {
  double theta_prime_rad = 0.0;        ///< surface parameter theta'
  double time_s = 0.0;
  double radius_m = 0.0;               ///< r_s(theta', t)
  double dradius_dtheta_m = 0.0;       ///< d r_s / d theta'
  /// Colatitude of the front point, theta' + kappa ln(r_s / r_ref); equals
  /// theta' for kappa = 0.
  double colatitude_rad = 0.0;

  /// Unit normal (n_r, n_theta) and normal speed V_s [m s^-1] of the jump
  /// frame.  For kappa = 0, and for JumpNormalRule::kShearedFront, this is the
  /// geometric normal and normal speed of the surface G_s = 0 at the front
  /// point (normal_is_geometric = true).  For kappa != 0 with
  /// kUnshearedFront it is the normal of the unsheared construction at the
  /// same parameter (normal_is_geometric = false).
  double normal_r = 0.0;
  double normal_theta = 0.0;
  double normal_speed_m_s = 0.0;
  bool normal_is_geometric = true;

  Primitive upstream{};    ///< state 1 at the front point
  Primitive downstream{};  ///< state 2
  Primitive ejecta{};      ///< state 3

  double Bn_T = 0.0;       ///< B_1 . n (continuous across the front) [T]
  /// Shock-frame upstream normal speed u1 = V_s - v_1 . n > 0 [m s^-1].
  double u1_m_s = 0.0;
  /// Shock-frame downstream normal speed u2 = V_s - v_2 . n > 0 [m s^-1].
  double u2_m_s = 0.0;
  double compression = 0.0;  ///< rho_2 / rho_1
  /// Obliquity theta_Bn = arccos(|B_1 . n| / |B_1|) [rad], in [0, pi/2];
  /// evaluated as atan2(|B_1 . t|, |B_1 . n|), the same angle without the
  /// loss of accuracy of arccos near 0.
  double theta_Bn_rad = 0.0;
  double fast_speed_upstream_m_s = 0.0;           ///< c_f1 along n
  double fast_speed_downstream_m_s = 0.0;         ///< c_f2 along n
  double normal_alfven_speed_upstream_m_s = 0.0;  ///< |B_n| / sqrt(mu0 rho_1)
  double normal_alfven_speed_downstream_m_s = 0.0;  ///< |B_n| / sqrt(mu0 rho_2)
  /// Entropy jump ln(p_2/p_1) - gamma ln(rho_2/rho_1) (= Delta s / c_v).
  double entropy_jump = 0.0;

  /// Residuals [F - V_s U] of the seven jump conditions between the planar
  /// states below, as returned by ComputeJumpResiduals.
  JumpResiduals residuals;
  /// entropy increases, u1 > c_f1, c_f2 > u2 > v_An2, 1 < r < (gamma+1)/(gamma-1).
  bool admissible_fast_shock = false;

  /// The planar states handed to and returned by SolveFastShock (lab frame;
  /// v = (v.n, v.t, 0), Bt = (B.t, 0)) and its full record, for provenance.
  PlanarPrimitiveSI planar_upstream;
  PlanarPrimitiveSI planar_downstream;
  FastShockSolution shock;
};

/// Front data at the surface parameter theta_prime_rad and time time_s.
/// For kappa = 0 the parameter is the colatitude theta.
///
/// Compression bracket handed to SolveFastShock: lower end 1 + 1e-6 (the
/// trivial root r = 1 is excluded; a weaker shock is refused), upper end
/// (gamma+1)/(gamma-1), lowered to just below the normal-Alfven singularity
/// r_A = mu0 rho_1 u1^2 / B_n^2 when that lies inside.
///
/// Throws ReferenceError: kInvalidInput (arguments, R0 + V t <= 0, the front
/// does not overtake the wind, sub-Alfvenic normal flow), kNoRoot /
/// kNonUniqueRoot (no fast shock in the bracket), kNonPhysicalState,
/// kInternalConsistency (a non-zero azimuthal component came back).  The
/// admissibility flags are reported, not enforced, here.
FrontData ComputeFrontData(const Parameters& parameters, double theta_prime_rad, double time_s);

/// Everything known about the contact at the surface point with parameter
/// theta' at time t (exact for every kappa; for kappa = 0, theta' = theta).
struct ContactData {
  double theta_prime_rad = 0.0;
  double time_s = 0.0;
  double radius_m = 0.0;            ///< f_c r_s(theta', t)
  double dradius_dtheta_m = 0.0;    ///< f_c d r_s / d theta'
  double colatitude_rad = 0.0;      ///< theta' + kappa ln(f_c r_s / r_ref)
  double normal_r = 0.0;            ///< geometric unit normal of G_c = 0
  double normal_theta = 0.0;
  double normal_speed_m_s = 0.0;    ///< V_c = -(dG_c/dt)/|grad G_c|
  Primitive sheath{};               ///< state 2 at this parameter
  Primitive ejecta{};               ///< state 3 at this parameter
  /// Normal component of the material velocity on the two sides,
  /// v_2 . n and v_3 . n [m s^-1].  They are equal (state 3 has the velocity
  /// of state 2) but in general NOT equal to normal_speed_m_s: the field is
  /// manufactured, the contact is not a material surface of that velocity.
  double sheath_normal_velocity_m_s = 0.0;
  double ejecta_normal_velocity_m_s = 0.0;
};

/// Contact data at the surface parameter theta_prime_rad and time time_s.
/// Throws as ComputeFrontData (the states come from the front at theta').
ContactData ComputeContactData(const Parameters& parameters, double theta_prime_rad,
                               double time_s);

}  // namespace AMPS::MHD::Reference::Manufactured

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_SURFACES_HPP
