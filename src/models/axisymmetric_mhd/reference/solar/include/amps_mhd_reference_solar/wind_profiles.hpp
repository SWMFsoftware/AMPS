// amps_mhd_reference_solar/wind_profiles.hpp
//
// Part R4 of the independent solar reference package: two spherically
// symmetric equilibria of ideal MHD with gravity, the heating law that keeps
// the first one steady, the gravitational potential and a compact pressure
// pulse, with their integrals over the ring cells and faces of an
// axisymmetric spherical mesh.
//
// The model (x = r / r0, SI units, derivations in README.md)
//   Wind (steady, uniform speed, radial field):
//       v_r = u0,  rho = rho0 x^-2,  p = p0 x^-3,  B_r = B0 x^-2,
//       volumetric heating Q = Q0 x^-4  [W m^-3],
//       p0 = rho0 GM / (3 r0),  Q0 = (2 gamma - 3)/(gamma - 1) u0 p0 / r0.
//   Static atmosphere (isothermal, at rest, no heating):
//       rho = rho0 exp[3 (r0/r - 1)],  p = cT2 rho,  cT2 = p0 / rho0,
//       either without magnetic field or with the same B_r = B0 x^-2.
//   Potential: Phi = -GM / r  [J kg^-1].
//   Pulse: dp = eps p_q(r) cos^4[pi (r - r_c)/(2 w)] for |r - r_c| < w, zero
//       elsewhere; p_q is the pressure of the equilibrium it is added to.
//   Every vector component that is not named is zero.
//
// Geometry convention
//   Spherical coordinates (r, theta, phi), axisymmetric.  A ring cell is
//   r in [r_min, r_max], theta in [theta_min, theta_max], all of phi (the
//   factor 2 pi is included in every integral).  Volume element
//   r^2 sin(theta) dr dtheta dphi.  A radial face is the piece of the sphere
//   r = const over the band (area r^2 dOmega); a conical face is theta =
//   const, r in [r_min, r_max] (area element 2 pi r sin(theta) dr).  The solid
//   angle of a band is dOmega = 2 pi (cos theta_min - cos theta_max).
//
// Numbers
//   Parameters are binary64 (as a solver holds them); every result is the
//   function of those stored values, evaluated in long double and returned
//   as long double.  Coordinates are long double arguments (binary64 mesh
//   values convert exactly).  The formulas are arranged so that no result
//   loses digits to cancellation: differences of the cell bounds are formed
//   first (b - a, log1p((b - a)/a), sin of the half band width), never
//   differences of antiderivatives.  Two integrals have no closed form that
//   survives a thin cell or the edge of the pulse (README.md, "Static cell
//   integrals" and "Pulse"); they are evaluated by a fixed 16-point
//   Gauss-Legendre rule on panels chosen so that the truncation error is far
//   below the rounding error.
//
// Failure behaviour
//   Invalid arguments (non-finite or non-positive radius, r_min > r_max,
//   theta outside [0, pi], theta_min > theta_max, inadmissible parameters)
//   throw ReferenceError(ErrorKind::kInvalidInput).  Nothing is clipped or
//   repaired.  Zero-measure cells and faces (r_min == r_max or theta_min ==
//   theta_max) return exactly 0.
//
// Independence: written without reading or including the solver under test;
// the only shared file is the error type of the reference package.

#ifndef AMPS_MHD_REFERENCE_SOLAR_WIND_PROFILES_HPP
#define AMPS_MHD_REFERENCE_SOLAR_WIND_PROFILES_HPP

#include <limits>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference::Solar {

// The accuracy statements of this package (guarded closed forms, Gauss rules
// with nodes relative to the pulse edge) are measured with the x87 extended
// format.  A long double with fewer than 64 significand bits would silently
// lose that margin, so it is refused.
static_assert(std::numeric_limits<long double>::digits >= 64,
              "amhd_reference_solar requires a long double with at least a "
              "64-bit significand (x87 extended)");

/// pi rounded to long double.
constexpr long double kPi = 3.141592653589793238462643383279502884L;

// ---------------------------------------------------------------------------
// Parameters and derived constants
// ---------------------------------------------------------------------------

/// Physical parameters of the wind and of the static atmosphere (SI).
struct SolarParameters {
  double solar_radius_m = 6.957e8;        ///< R_sun [m]
  double gm_m3_s2 = 1.3271244e20;         ///< GM of the Sun [m^3 s^-2]
  double gamma = 5.0 / 3.0;               ///< ratio of specific heats [-]
  double mu0_H_m = 1.25663706212e-6;      ///< vacuum permeability [H m^-1]
  double r0_m = 2.5 * 6.957e8;            ///< base radius r0 = 2.5 R_sun [m]
  double rho0_kg_m3 = 1.0e-14;            ///< base mass density [kg m^-3]
  double u0_m_s = 6.0e5;                  ///< wind speed [m s^-1]
  double alfven_speed0_m_s = 2.0e5;       ///< base Alfven speed vA0 [m s^-1]
};

/// Throws kInvalidInput unless every parameter is finite and positive and
/// gamma > 1.
void ValidateParameters(const SolarParameters& params);

/// Constants derived from SolarParameters.
struct DerivedConstants {
  long double p0_Pa;                    ///< base pressure rho0 GM / (3 r0) [Pa]
  long double isothermal_speed2_m2_s2;  ///< cT2 = p0 / rho0 = GM / (3 r0) [m^2 s^-2]
  long double sound_speed0_m_s;         ///< adiabatic base sound speed sqrt(gamma p0 / rho0) [m s^-1]
  long double b0_T;                     ///< base field sqrt(mu0 rho0) vA0 [T]
  long double q0_W_m3;                  ///< base heating rate (2 gamma - 3)/(gamma - 1) u0 p0 / r0 [W m^-3]
  long double phi0_J_kg;                ///< potential at the base, -GM / r0 [J kg^-1]
};

/// Derived constants of a parameter set (validates the parameters).
DerivedConstants Derive(const SolarParameters& params);

// ---------------------------------------------------------------------------
// Point functions
// ---------------------------------------------------------------------------

/// State of a spherically symmetric, purely radial configuration at one
/// radius.  The transverse components of v and B are zero.
struct RadialState {
  long double rho_kg_m3;  ///< mass density [kg m^-3]
  long double v_r_m_s;    ///< radial velocity [m s^-1]
  long double p_Pa;       ///< gas pressure [Pa]
  long double b_r_T;      ///< radial magnetic field [T]
};

/// Magnetic field of the static atmosphere.
enum class StaticField {
  kNone,   ///< no magnetic field
  kRadial  ///< the wind's field B_r = B0 (r0/r)^2
};

/// Which equilibrium a pressure refers to.
enum class Equilibrium {
  kWind,   ///< p = p0 (r0/r)^3
  kStatic  ///< p = cT2 rho0 exp[3 (r0/r - 1)]
};

/// Wind at radius r [m]: v_r = u0, rho = rho0 x^-2, p = p0 x^-3, B_r = B0 x^-2.
RadialState WindState(const SolarParameters& params, long double r_m);

/// Heating rate of the wind, Q0 x^-4 [W m^-3], at radius r [m].
long double WindHeatingRate(const SolarParameters& params, long double r_m);

/// Static atmosphere at radius r [m]: v_r = 0, rho = rho0 exp[3 (r0/r - 1)],
/// p = cT2 rho, B_r = 0 or B0 x^-2.
RadialState StaticState(const SolarParameters& params, long double r_m,
                        StaticField field = StaticField::kNone);

/// Pressure [Pa] of the chosen equilibrium at radius r [m].
long double EquilibriumPressure(const SolarParameters& params, Equilibrium equilibrium,
                                long double r_m);

/// Gravitational potential -GM / r [J kg^-1] at radius r [m].
long double Potential(const SolarParameters& params, long double r_m);

/// Compact pressure pulse.  The defaults are the pulse on the wind
/// (eps = 1e-3, r_c = 10 R_sun, w = 5 R_sun).
struct PulseParameters {
  double amplitude = 1.0e-3;          ///< eps: peak of dp / p_q [-]
  double center_m = 10.0 * 6.957e8;   ///< r_c [m]
  double half_width_m = 5.0 * 6.957e8;  ///< w: the pulse is zero for |r - r_c| >= w [m]
};

/// Pulse on the wind: eps = 1e-3, r_c = 10 R_sun, w = 5 R_sun of `params`.
PulseParameters WindPulse(const SolarParameters& params);

/// Pulse on the static atmosphere: eps = 1e-3, r_c = 20 R_sun, w = 5 R_sun.
PulseParameters StaticPulse(const SolarParameters& params);

/// Throws kInvalidInput unless the amplitude is finite and the centre and
/// half width are finite and positive.
void ValidatePulse(const PulseParameters& pulse);

/// Shape factor cos^4[pi (r - r_c)/(2 w)] for |r - r_c| < w, exactly 0
/// elsewhere [-].  Evaluated as sin^4[pi (w - |r - r_c|)/(2 w)], which keeps
/// its relative accuracy next to the edges of the support.
long double PulseShape(const PulseParameters& pulse, long double r_m);

/// Pressure perturbation dp = eps p_q(r) * PulseShape [Pa].
long double PulsePressure(const SolarParameters& params, const PulseParameters& pulse,
                          Equilibrium equilibrium, long double r_m);

// ---------------------------------------------------------------------------
// Ring geometry
// ---------------------------------------------------------------------------

/// Ring cell [r_min, r_max] x [theta_min, theta_max] x [0, 2 pi).
/// Requires 0 < r_min <= r_max and 0 <= theta_min <= theta_max <= pi (the
/// binary64 M_PI and the long double kPi are both accepted as the pole).
struct RingCell {
  long double r_min_m;        ///< inner radius [m]
  long double r_max_m;        ///< outer radius [m]
  long double theta_min_rad;  ///< smaller colatitude [rad]
  long double theta_max_rad;  ///< larger colatitude [rad]
};

/// Solid angle of the band [theta_min, theta_max], all of phi [sr]:
/// 2 pi (cos theta_min - cos theta_max), evaluated as
/// 4 pi sin((theta_min + theta_max)/2) sin((theta_max - theta_min)/2), which
/// does not cancel for a thin band or next to a pole.
long double BandSolidAngle(long double theta_min_rad, long double theta_max_rad);

/// Volume of a ring cell [m^3]: (b - a)(a^2 + a b + b^2)/3 times the solid angle.
long double RingCellVolume(const RingCell& cell);

/// Area of the radial face r = const over a band [m^2]: r^2 dOmega.
long double RadialFaceArea(long double r_m, long double theta_min_rad,
                           long double theta_max_rad);

/// Area of the conical face theta = const, r in [r_min, r_max] [m^2]:
/// pi sin(theta) (r_max - r_min)(r_max + r_min).
long double ConicalFaceArea(long double theta_rad, long double r_min_m, long double r_max_m);

// ---------------------------------------------------------------------------
// Ring-cell integrals of the wind (closed forms)
// ---------------------------------------------------------------------------

/// Mass, integral of rho dV = rho0 r0^2 (b - a) dOmega [kg].
long double WindCellMass(const SolarParameters& params, const RingCell& cell);

/// Radial momentum, integral of rho v_r dV = u0 * mass [kg m s^-1].
long double WindCellRadialMomentum(const SolarParameters& params, const RingCell& cell);

/// Integral of p dV = p0 r0^3 ln(b/a) dOmega [J].
long double WindCellPressureIntegral(const SolarParameters& params, const RingCell& cell);

/// Integral of Q dV = Q0 r0^4 (b - a)/(a b) dOmega [W].
long double WindCellHeatingPower(const SolarParameters& params, const RingCell& cell);

/// Kinetic energy, integral of rho v_r^2 / 2 dV = u0^2 mass / 2 [J].
long double WindCellKineticEnergy(const SolarParameters& params, const RingCell& cell);

/// Integral of rho GM / r^2 dV = rho0 r0^2 GM (b - a)/(a b) dOmega [N]: the
/// magnitude of the gravitational force density, which points towards -r,
/// summed over the cell (not a vector sum).
long double WindCellGravityForce(const SolarParameters& params, const RingCell& cell);

/// Total heating power of the shell region a <= r <= b over a band [W]:
/// Q0 r0^4 (b - a)/(a b) dOmega (the same closed form as the cell integral).
long double WindShellHeatingPower(const SolarParameters& params, long double r_min_m,
                                  long double r_max_m, long double theta_min_rad,
                                  long double theta_max_rad);

// ---------------------------------------------------------------------------
// Ring-cell integrals of the static atmosphere
// ---------------------------------------------------------------------------

/// Radial integral of the static density profile,
///     integral of r^2 exp[3 (r0/r - 1)] dr over [r_min, r_max]   [m^3].
/// Method: 16-point Gauss-Legendre on panels [alpha, alpha q] with
/// q - 1 <= 1 / (4 max(1, r0/alpha)).  The integrand is positive and analytic
/// away from r = 0, so the rule keeps full relative accuracy for a cell of
/// any thinness, where the closed form with the exponential integral Ei
/// cancels (README.md).  `refinement` >= 1 cuts every panel into that many
/// equal parts; it exists so that the tests can show that the result does
/// not depend on it (truncation error below rounding).  Throws
/// kConvergenceFailure if more than kMaxGaussPanels panels would be needed
/// and kNonPhysicalState if the integrand overflows (r_min far below r0).
long double StaticRadialIntegral(const SolarParameters& params, long double r_min_m,
                                 long double r_max_m, int refinement = 1);

/// Mass of the static atmosphere in a ring cell,
/// rho0 * StaticRadialIntegral * dOmega [kg].
long double StaticCellMass(const SolarParameters& params, const RingCell& cell);

/// Integral of p dV of the static atmosphere = cT2 * mass [J].
long double StaticCellPressureIntegral(const SolarParameters& params, const RingCell& cell);

// ---------------------------------------------------------------------------
// Fluxes through a radial face (independent of its radius)
// ---------------------------------------------------------------------------

/// Radial magnetic flux through a radial face over a band,
/// B_r r^2 dOmega = B0 r0^2 dOmega [Wb]; the same for the wind and for the
/// static atmosphere with field.
long double RadialMagneticFlux(const SolarParameters& params, long double theta_min_rad,
                               long double theta_max_rad);

/// Mass flux of the wind through a radial face over a band,
/// rho v_r r^2 dOmega = rho0 u0 r0^2 dOmega [kg s^-1].
long double WindMassFlux(const SolarParameters& params, long double theta_min_rad,
                         long double theta_max_rad);

// ---------------------------------------------------------------------------
// Pulse integrals
// ---------------------------------------------------------------------------

/// Radial integral of the pulse, integral of dp(r) r^2 dr over
/// [r_min, r_max] [Pa m^3 = J sr^-1].  Exactly 0 if the interval does not
/// meet the support.  Method: the interval is clipped to the support, cut at
/// r_c, and each half is integrated in the distance d from its edge of the
/// support (the shape is sin^4[pi d/(2 w)]) with the 16-point Gauss-Legendre
/// rule on panels no wider than w/4 and no wider than the static-profile
/// panels.  Nodes are formed relative to the edge, so that a cell that
/// overlaps the support by a sliver keeps full relative accuracy.
/// `refinement` as in StaticRadialIntegral.
long double PulseRadialIntegral(const SolarParameters& params, const PulseParameters& pulse,
                                Equilibrium equilibrium, long double r_min_m,
                                long double r_max_m, int refinement = 1);

/// Integral of dp dV over a ring cell [J].
long double PulseCellPressureIntegral(const SolarParameters& params,
                                      const PulseParameters& pulse, Equilibrium equilibrium,
                                      const RingCell& cell);

/// Energy injected into a ring cell, integral of dp dV / (gamma - 1) [J].
long double PulseCellInjectedEnergy(const SolarParameters& params,
                                    const PulseParameters& pulse, Equilibrium equilibrium,
                                    const RingCell& cell);

/// Energy injected into the whole domain r_in <= r <= r_out over a band [J]
/// (the same integral as for a cell; the support may lie partly outside).
long double PulseDomainInjectedEnergy(const SolarParameters& params,
                                      const PulseParameters& pulse, Equilibrium equilibrium,
                                      long double r_in_m, long double r_out_m,
                                      long double theta_min_rad, long double theta_max_rad);

// ---------------------------------------------------------------------------
// Moments of the potential (independent of theta)
// ---------------------------------------------------------------------------

/// Volume mean of Phi over a ring cell with radii a <= b [J kg^-1]:
/// -1.5 GM (a + b)/(a^2 + a b + b^2); for a == b the limit -GM/a.
long double PotentialCellVolumeMean(const SolarParameters& params, long double r_min_m,
                                    long double r_max_m);

/// Area mean of Phi over a radial face [J kg^-1]: -GM / r.
long double PotentialRadialFaceMean(const SolarParameters& params, long double r_m);

/// Area mean of Phi over a conical face, weight r dr, radii a <= b
/// [J kg^-1]: -2 GM / (a + b).
long double PotentialConicalFaceMean(const SolarParameters& params, long double r_min_m,
                                     long double r_max_m);

/// Largest number of Gauss panels of one radial integral.
constexpr int kMaxGaussPanels = 1000000;

}  // namespace AMPS::MHD::Reference::Solar

#endif  // AMPS_MHD_REFERENCE_SOLAR_WIND_PROFILES_HPP
