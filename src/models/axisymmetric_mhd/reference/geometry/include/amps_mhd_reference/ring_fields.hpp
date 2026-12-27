// amps_mhd_reference/ring_fields.hpp
//
// Analytic test fields for the axisymmetric spherical-meridian mesh, with the
// exact face fluxes and cell integrals that the library under test stores
// (proposal v3, Sections 6 and 12, Appendix C4).  Geometry and units as in
// ring_measures.hpp: SI, r [m], theta [rad] from the +z axis, R = r sin(theta),
// z = r cos(theta), right-handed (r, theta, phi) and (R, phi, z).
//
// (a) Uniform axial field B = Bz z_hat:
//         B_r = Bz cos(theta),  B_theta = -Bz sin(theta),  Psi = pi R^2 Bz.
// (b) A general flux function Psi(R, z) [Wb], the magnetic flux through the
//     disc of radius R centred on the axis at height z, counted positive along
//     +z_hat; Psi = 0 on the axis.  With it
//         B_r     =  (dPsi/dtheta) / (2 pi r^2 sin(theta)),
//         B_theta = -(dPsi/dr)     / (2 pi r   sin(theta)),
//     equivalently B_R = -(dPsi/dz)/(2 pi R), B_z = (dPsi/dR)/(2 pi R), and the
//     exact face fluxes are corner differences (Stokes):
//         radial face  (normal +r_hat):     F_r     = Psi(r, theta_plus) - Psi(r, theta_minus),
//         angular face (normal +theta_hat): F_theta = -(Psi(r_plus, theta) - Psi(r_minus, theta)).
//     A compact polynomial loop is provided as a concrete Psi.
// (c) The linear torsional Alfven wave of Section 12 in a uniform medium with
//     uniform axial field:
//         dv_phi = epsilon v_A (R / r_max) cos[k (z - v_A t)],
//         dB_phi = -sqrt(mu0 rho) dv_phi,   v_A = Bz / sqrt(mu0 rho),
//     with its exact cell integrals, face torques and edge electromotive
//     forces by adaptive quadrature.
//
// The sign and orientation conventions above are not assumed: the unit tests
// verify them numerically by comparing the quadrature of B.n over faces with
// the corner differences of Psi, for cells that include both polar caps.
//
// Failure behaviour: invalid parameters throw ReferenceError(kInvalidInput);
// the quadrature-based functions return a QuadratureResult (see
// ring_quadrature.hpp: value = NaN unless converged).

#ifndef AMPS_MHD_REFERENCE_RING_FIELDS_HPP
#define AMPS_MHD_REFERENCE_RING_FIELDS_HPP

#include <functional>

#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"

namespace AMPS::MHD::Reference {

/// Vacuum permeability [H m^-1 = N A^-2]: the CODATA 2018 value frozen by
/// proposal v3, Section 10 (same value as BenchmarkUnits::kMu0_H_m).
constexpr long double kMu0 = 1.25663706212e-6L;

/// Poloidal (meridional) magnetic field components in the spherical basis [T].
struct PoloidalField {
  long double B_r = 0.0L;      ///< component along +r_hat
  long double B_theta = 0.0L;  ///< component along +theta_hat (increasing colatitude)
};

/// Poloidal field as a function of the meridian point.
using PoloidalFieldFunction = std::function<PoloidalField(const MeridianPoint& point)>;

/// Rotation of cylindrical components (B_R along +R_hat, B_z along +z_hat) to
/// the spherical basis:  B_r = B_R sin(theta) + B_z cos(theta),
/// B_theta = B_R cos(theta) - B_z sin(theta).
PoloidalField SphericalFromCylindrical(const MeridianPoint& point, long double B_R,
                                       long double B_z);

// ---------------------------------------------------------------------------
// (a) Uniform axial field
// ---------------------------------------------------------------------------

/// B = Bz z_hat [T] in spherical components: B_r = Bz cos(theta),
/// B_theta = -Bz sin(theta).
PoloidalField UniformAxialField(long double Bz_T, const MeridianPoint& point);
PoloidalField UniformAxialField(long double Bz_T, long double r, long double theta);

/// Flux function of the uniform axial field: Psi = pi R^2 Bz [Wb].
long double UniformAxialPsi(long double Bz_T, long double R, long double z);

// ---------------------------------------------------------------------------
// (b) General flux function
// ---------------------------------------------------------------------------

/// Flux function Psi(R [m], z [m]) [Wb]: flux through the disc of radius R at
/// height z, positive along +z_hat.
using FluxFunction = std::function<long double(long double R, long double z)>;

/// Gradient of Psi in cylindrical coordinates [Wb m^-1].
struct FluxGradient {
  long double dPsi_dR = 0.0L;
  long double dPsi_dz = 0.0L;
};

/// Psi at the mesh corner (r, theta), using the pole-accurate R and z.
long double FluxFunctionAtCorner(const FluxFunction& psi, long double r, long double theta);

/// Exact flux through a radial face along +r_hat [Wb]:
/// Psi(r, theta_plus) - Psi(r, theta_minus).
long double RadialFaceFluxFromPsi(const FluxFunction& psi, const RadialFace& face);

/// Exact flux through an angular face along +theta_hat [Wb]:
/// -(Psi(r_plus, theta) - Psi(r_minus, theta)).  For a regular field (Psi = 0
/// on the axis) this is exactly zero on a collapsed face.
long double AngularFaceFluxFromPsi(const FluxFunction& psi, const AngularFace& face);

/// B from analytic cylindrical derivatives of Psi:
///     B_R = -(dPsi/dz)/(2 pi R),  B_z = (dPsi/dR)/(2 pi R),
/// rotated to (B_r, B_theta).  Throws kInvalidInput on the axis (R = 0),
/// where the quotient is 0/0; use the analytic polar limit there.
PoloidalField PoloidalFieldFromCylindricalGradient(const MeridianPoint& point,
                                                   const FluxGradient& gradient);

/// B from analytic spherical derivatives of Psi (Appendix C4, literally):
///     B_r = (dPsi/dtheta)/(2 pi r^2 sin(theta)) [dPsi/dtheta in Wb rad^-1],
///     B_theta = -(dPsi/dr)/(2 pi r sin(theta))  [dPsi/dr in Wb m^-1].
/// Throws kInvalidInput on the axis.
PoloidalField PoloidalFieldFromSphericalGradient(const MeridianPoint& point,
                                                 long double dPsi_dr,
                                                 long double dPsi_dtheta);

/// First derivative g'(x) by central differences with Richardson (Ridders)
/// extrapolation: D(h) = (g(x+h) - g(x-h))/(2h) is evaluated for the steps
/// h, h/kRichardsonStepRatio, ... and the h^2, h^4, ... error terms are
/// eliminated in a Neville tableau of kRichardsonRows rows (2 * rows
/// evaluations of g, always: no early termination).  The returned abs_error
/// is the smallest difference between neighbouring tableau entries plus a
/// rounding allowance of 16 epsilon max|g| / step.  g must be smooth on
/// [x-h, x+h]; h > 0 is the largest step used, a fraction of the length
/// scale of g.  It is an estimate, not a bound.  Throws kInvalidInput for
/// non-finite arguments or h <= 0, kNonPhysicalState if g returns a
/// non-finite value.
Estimate DifferentiateRichardson(const Function1D& g, long double x, long double h);

/// Ratio of successive steps and number of steps of DifferentiateRichardson.
/// A ratio of 1.4 (step squared ~ halved) and 12 rows reach the rounding
/// floor of long double for analytic functions from h ~ 0.1 length scales.
constexpr long double kRichardsonStepRatio = 1.4L;
constexpr int kRichardsonRows = 12;

/// (B_r, B_theta) with error estimates.
struct PoloidalFieldEstimate {
  Estimate B_r;      ///< [T]
  Estimate B_theta;  ///< [T]
};

/// B from NUMERICAL derivatives of Psi at an off-axis point.  dPsi/dR and
/// dPsi/dz are obtained with DifferentiateRichardson; the largest step is
/// step_m for z and min(step_m, R/2) for R, so that Psi is never sampled at
/// R <= 0.  The error estimates are the propagated derivative estimates.
/// Throws kInvalidInput on the axis or for step_m <= 0.
PoloidalFieldEstimate PoloidalFieldFromPsiNumerical(const FluxFunction& psi,
                                                    const MeridianPoint& point,
                                                    long double step_m);

/// Flux of B through a radial face along +r_hat by quadrature: integral of
/// B_r * 2 pi r^2 sin(theta) dtheta [Wb].
QuadratureResult IntegrateRadialFaceFlux(const RadialFace& face, const PoloidalFieldFunction& B,
                                         const QuadratureControl& control = QuadratureControl());

/// Flux of B through an angular face along +theta_hat by quadrature: integral
/// of B_theta * 2 pi r sin(theta) dr [Wb].  Exactly zero on the axis.
QuadratureResult IntegrateAngularFaceFlux(const AngularFace& face, const PoloidalFieldFunction& B,
                                          const QuadratureControl& control = QuadratureControl());

/// A compact poloidal flux loop:
///     Psi(R, z) = amplitude_Wb (R/a)^2 (1 - rho^2)^m   for rho < 1,  else 0,
///     rho^2 = ((R - R0)^2 + (z - z0)^2)/a^2,  a = radius_m,  m = exponent.
/// The factor (R/a)^2 makes Psi proportional to R^2 near the axis, so the
/// field is regular there whether the loop is centred on the axis (R0 = 0),
/// overlaps it, or sits off it (R0 > a).  Psi has m - 1 continuous
/// derivatives across rho = 1 and B has m - 2; inside the support Psi is a
/// polynomial.  Requires radius_m > 0, R0_m >= 0, 2 <= exponent <= 16.
struct CompactFluxLoop {
  long double amplitude_Wb = 0.0L;  ///< flux scale [Wb]
  long double R0_m = 0.0L;          ///< cylindrical radius of the centre [m]
  long double z0_m = 0.0L;          ///< height of the centre [m]
  long double radius_m = 0.0L;      ///< support radius a [m]
  int exponent = 4;                 ///< m (default: B twice continuously differentiable)
};

/// Psi of the loop [Wb].
long double CompactLoopPsi(const CompactFluxLoop& loop, long double R, long double z);

/// Analytic cylindrical gradient of the loop's Psi [Wb m^-1].
FluxGradient CompactLoopGradient(const CompactFluxLoop& loop, long double R, long double z);

/// The loop's field [T] from the analytic derivatives with the factor 1/R
/// cancelled analytically, so that it is defined and regular on the axis:
///     B_z = amplitude/(pi a^2) [q^m - m q^(m-1) R (R - R0)/a^2],
///     B_R = amplitude m q^(m-1) R (z - z0)/(pi a^4),   q = 1 - rho^2.
PoloidalField CompactLoopField(const CompactFluxLoop& loop, const MeridianPoint& point);

/// The loop translated rigidly along the axis: Psi(R, z, t) = Psi_0(R, z - vz t),
/// i.e. the same loop with z0 replaced by z0 + vz_m_s * t_s.
CompactFluxLoop TranslateLoop(const CompactFluxLoop& loop, long double vz_m_s, long double t_s);

// ---------------------------------------------------------------------------
// (c) Linear torsional Alfven wave (Section 12)
// ---------------------------------------------------------------------------

/// Parameters of the wave.  Requires rho_kg_m3 > 0, r_max_m > 0 and finite
/// values; Bz_T, epsilon and k_rad_m may have either sign.
struct TorsionalWave {
  long double rho_kg_m3 = 0.0L;  ///< uniform mass density [kg m^-3]
  long double Bz_T = 0.0L;       ///< uniform axial field [T]
  long double epsilon = 0.0L;    ///< dimensionless amplitude
  long double r_max_m = 0.0L;    ///< normalisation radius of the lever arm [m]
  long double k_rad_m = 0.0L;    ///< axial wavenumber [rad m^-1]
};

/// Signed Alfven speed v_A = Bz / sqrt(mu0 rho) [m s^-1].  The wave phase
/// k (z - v_A t) moves along the direction of the background field.
long double TorsionalWaveAlfvenSpeed(const TorsionalWave& wave);

/// dv_phi = epsilon v_A (R/r_max) cos[k (z - v_A t)] [m s^-1], along +phi_hat.
long double TorsionalWaveVphi(const TorsionalWave& wave, const MeridianPoint& point,
                              long double t_s);
long double TorsionalWaveVphi(const TorsionalWave& wave, long double r, long double theta,
                              long double t_s);

/// dB_phi = -sqrt(mu0 rho) dv_phi [T], along +phi_hat.
long double TorsionalWaveBphi(const TorsionalWave& wave, const MeridianPoint& point,
                              long double t_s);
long double TorsionalWaveBphi(const TorsionalWave& wave, long double r, long double theta,
                              long double t_s);

/// Axial angular momentum of a cell, L_z = integral of rho R dv_phi dV [kg m^2 s^-1].
QuadratureResult TorsionalWaveAngularMomentum(
    const TorsionalWave& wave, const RingCell& cell, long double t_s,
    const QuadratureControl& control = QuadratureControl());

/// Toroidal magnetic flux through the meridian cross-section of a cell,
/// F_phi = integral of dB_phi r dr dtheta [Wb], positive along +phi_hat.
QuadratureResult TorsionalWaveToroidalFlux(
    const TorsionalWave& wave, const RingCell& cell, long double t_s,
    const QuadratureControl& control = QuadratureControl());

/// Flux of axial angular momentum through a radial face along +r_hat [N m]:
/// integral of R (-dB_phi B_r/mu0) dA.  (The advective part rho R v_phi v_r
/// vanishes because the wave has no meridional velocity.)  The angular
/// momentum of a cell obeys
///     dL_z/dt = -[G_r(r_plus) - G_r(r_minus)] - [G_theta(theta_plus) - G_theta(theta_minus)].
QuadratureResult TorsionalWaveRadialFaceAngularMomentumFlux(
    const TorsionalWave& wave, const RadialFace& face, long double t_s,
    const QuadratureControl& control = QuadratureControl());

/// Flux of axial angular momentum through an angular face along +theta_hat
/// [N m]: integral of R (-dB_phi B_theta/mu0) dA.  Exactly zero on the axis.
QuadratureResult TorsionalWaveAngularFaceAngularMomentumFlux(
    const TorsionalWave& wave, const AngularFace& face, long double t_s,
    const QuadratureControl& control = QuadratureControl());

/// Electromotive force along a radial edge [V]: integral of E_r dr with the
/// ideal electric field E = -v x B, E_r = dv_phi B_theta.
QuadratureResult TorsionalWaveRadialEdgeEmf(
    const TorsionalWave& wave, const RadialEdge& edge, long double t_s,
    const QuadratureControl& control = QuadratureControl());

/// Electromotive force along an angular edge [V]: integral of E_theta r dtheta,
/// E_theta = -dv_phi B_r.  With both edge integrals the toroidal flux obeys
/// (Section 6)
///     dF_phi/dt = -[EMF_theta(r_plus) - EMF_theta(r_minus)]
///                 +[EMF_r(theta_plus) - EMF_r(theta_minus)].
QuadratureResult TorsionalWaveAngularEdgeEmf(
    const TorsionalWave& wave, const AngularEdge& edge, long double t_s,
    const QuadratureControl& control = QuadratureControl());

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_RING_FIELDS_HPP
