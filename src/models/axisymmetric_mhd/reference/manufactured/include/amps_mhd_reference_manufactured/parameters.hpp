// amps_mhd_reference_manufactured/parameters.hpp
//
// Reference package R3: a MANUFACTURED axisymmetric flow field that contains
// an analytic shock front and an analytic material contact.  The field is NOT
// a solution of the equations of motion and is never claimed to be one: it is
// a prescribed function of (r, theta, t) whose surfaces, normals, speeds and
// jump states are known in closed form (the jump states from the independent
// Rankine-Hugoniot roots of the reference package), so that a shock tracker
// can be judged against exact answers.
//
// This header: the parameter record, the primitive-state layout and the
// background wind.
//
// Conventions (whole package)
//   * SI units: r [m], theta [rad], t [s], rho [kg m^-3], p [Pa],
//     v [m s^-1], B [T], mu0 [H m^-1].
//   * Spherical coordinates (r, theta, phi), theta the colatitude measured
//     from the symmetry axis; axisymmetry (no phi dependence); the package is
//     specified on the northern hemisphere 0 <= theta <= pi/2.
//   * Vector components are physical components in the local orthonormal
//     basis (e_r, e_theta, e_phi).
//
// Independence: written from the specification of the manufactured field
// only.  No file of the solver under test and no shock tracker was read.  The
// only code used from outside this directory is the error type and the planar
// jump roots of the reference package (amps_mhd_reference/error.hpp,
// amps_mhd_reference/planar_jump.hpp).

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_PARAMETERS_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_PARAMETERS_HPP

#include <array>
#include <cstddef>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference::Manufactured {

/// Index of a primitive component in every state array of the package.
enum Component : std::size_t {
  kRho = 0,       ///< mass density rho [kg m^-3]
  kPressure = 1,  ///< thermal pressure p [Pa]
  kVr = 2,        ///< radial velocity v_r [m s^-1]
  kVtheta = 3,    ///< colatitudinal velocity v_theta [m s^-1]
  kVphi = 4,      ///< azimuthal velocity v_phi [m s^-1]; exactly zero everywhere
  kBr = 5,        ///< radial field B_r [T]
  kBtheta = 6,    ///< colatitudinal field B_theta [T]
  kBphi = 7,      ///< azimuthal field B_phi [T]; exactly zero everywhere
  kTag = 8,       ///< material tag C [1]: 0 in the wind and the sheath, 1 in the ejecta
  kComponentCount = 9
};

/// The nine primitive components q = (rho, p, v_r, v_theta, v_phi, B_r,
/// B_theta, B_phi, C) in the order of Component.
using Primitive = std::array<double, kComponentCount>;

/// Short text name of a component ("rho", "p", "v_r", ...); "?" if out of range.
const char* ComponentName(std::size_t component) noexcept;

/// Which normal and normal speed enter the Rankine-Hugoniot jump at the front
/// point with surface parameter theta'.  The two rules are IDENTICAL for
/// kappa = 0 (the only case with exact tracker answers); they differ only for
/// the sheared (folded) variant.
enum class JumpNormalRule {
  /// The jump states are those of the UNSHEARED construction at the same
  /// parameter: normal proportional to e_r - (r_s'/r_s) e_theta and normal
  /// speed (d r_s/dt) n_r.  The shear then only moves each state to another
  /// place.  Defined for every kappa.  Default.
  kUnshearedFront,
  /// The jump uses the geometric normal and normal speed of the SHEARED
  /// surface G_s = 0 at the front point.  For large shear part of the folded
  /// front moves through the wind slower than the fast speed and no fast
  /// shock exists there; the package then refuses (ReferenceError) instead
  /// of inventing a state.
  kShearedFront
};

/// All parameters of the manufactured field.  Every default is the value of
/// the specification.
struct Parameters {
  // ---- physical constants ------------------------------------------------
  /// Solar radius R_sun [m]; the unit of the two length parameters below.
  double R_sun_m = 6.957e8;
  /// Gravitational parameter GM of the Sun [m^3 s^-2]; enters only the
  /// reference pressure p0 = rho0 GM / (3 r0).
  double GM_m3_s2 = 1.3271244e20;
  /// Ratio of specific heats gamma [1].
  double gamma = 5.0 / 3.0;
  /// Vacuum permeability mu0 [H m^-1].
  double mu0_H_m = 1.25663706212e-6;

  // ---- background wind (the upstream state) --------------------------------
  /// Reference radius of the wind r0 [R_sun]; r0 = r0_Rsun * R_sun_m.
  double r0_Rsun = 2.5;
  /// Wind density at r0, rho0 [kg m^-3].
  double rho0_kg_m3 = 1.0e-14;
  /// Wind speed u0 [m s^-1], radial, uniform.
  double u0_m_s = 6.0e5;
  /// Alfven speed of the wind at r0, vA0 [m s^-1]; B0 = sqrt(mu0 rho0) vA0.
  double vA0_m_s = 2.0e5;

  // ---- manufactured surfaces -----------------------------------------------
  /// Apex radius of the front at t = 0, R0 [R_sun].  R0 is also the reference
  /// radius of the shear, r_ref = R0 (fixed in time).
  double R0_Rsun = 8.0;
  /// Radial speed of the apex of the front, V [m s^-1].
  double V_m_s = 2.0e6;
  /// Asphericity A [1] of r_s = (R0 + V t)(1 - A sin^2 theta'); 0 <= A < 1.
  double A = 0.2;
  /// Shear kappa [1] of theta' = theta - kappa ln(r / r_ref).  0: the front is
  /// the single-valued surface r = r_s(theta, t).
  double kappa = 0.0;
  /// Contact fraction f_c [1]: the contact is r = f_c r_s(theta', t); 0 < f_c < 1.
  double f_c = 0.8;
  /// Contact density ratio D [1]: rho_ejecta = D rho_downstream; D > 0.
  double D = 2.0;
  /// Smearing half-width n_w [cells of the logarithmic radial mesh]; > 0.
  double n_w = 1.5;
  /// Jump frame of the sheared variant; irrelevant for kappa = 0.
  JumpNormalRule jump_normal_rule = JumpNormalRule::kUnshearedFront;
};

/// Checks every parameter (finite; R_sun, GM, mu0, r0, rho0, vA0, R0, V, D,
/// n_w > 0; gamma > 1; u0 >= 0; 0 <= A < 1; 0 < f_c < 1; kappa finite).
/// Throws ReferenceError(kInvalidInput) naming the offending parameter.
void Validate(const Parameters& parameters);

/// r0 [m] = r0_Rsun * R_sun_m.
double WindReferenceRadius_m(const Parameters& parameters);
/// R0 [m] = R0_Rsun * R_sun_m (also r_ref of the shear).
double FrontInitialRadius_m(const Parameters& parameters);
/// p0 [Pa] = rho0 GM / (3 r0).
double WindReferencePressure_Pa(const Parameters& parameters);
/// B0 [T] = sqrt(mu0 rho0) vA0.
double WindReferenceField_T(const Parameters& parameters);

/// Background wind at radius r_m > 0 (independent of theta and t), x = r/r0:
///   rho = rho0 x^-2,  p = p0 x^-3,  v_r = u0,  B_r = B0 x^-2,
///   v_theta = v_phi = B_theta = B_phi = 0,  C = 0.
/// This is the upstream state "1" everywhere outside the front.
/// Throws ReferenceError(kInvalidInput) unless r_m is finite and > 0.
Primitive WindState(const Parameters& parameters, double r_m);

}  // namespace AMPS::MHD::Reference::Manufactured

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_PARAMETERS_HPP
