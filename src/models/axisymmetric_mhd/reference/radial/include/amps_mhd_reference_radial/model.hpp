// amps_mhd_reference_radial/model.hpp
//
// Physical model of the independent radial reference code "R1": spherically
// symmetric ideal gas dynamics with the potential of a point mass and a
// prescribed heating rate, written for the primitive variables
//
//     d(rho)/dt + v d(rho)/dr + rho   (dv/dr + 2 v / r)            = 0
//     dv/dt     + v dv/dr     + (1/rho) dp/dr + GM / r^2           = 0
//     dp/dt     + v dp/dr     + gamma p (dv/dr + 2 v / r)          = (gamma - 1) Q(r)
//
// This header holds
//   * the constants of the problem (named, with units),
//   * the parameter structure and its three presets,
//   * the point functions of the three equilibria and of the pressure pulse,
//   * the right-hand side of the three equations at one point (the kernel
//     that the time integrator also uses).
//
// Units: SI throughout.  r [m], rho [kg m^-3], v [m s^-1] (positive away from
// the centre), p [Pa], Q [W m^-3] (heating power per unit volume), GM
// [m^3 s^-2], t [s].  There is no frame other than the inertial frame centred
// on the point mass; t = 0 is the instant at which the pulse is added.
//
// Arithmetic: parameters are stored as binary64 numbers (they are written to
// the result files with 17 significant digits and read back exactly).  Every
// function evaluates in long double (x87 extended on x86-64), so the
// equilibria satisfy the steady equations to about 1e-19.
//
// Failure behaviour: every function validates its arguments and throws
// AMPS::MHD::Reference::ReferenceError (kInvalidInput) instead of returning a
// number that does not mean what its name says.  Nothing here exits the
// process.
//
// Independence: written without reading the solver that this reference will
// later judge.  The only shared file is the error type of the reference
// package.

#ifndef AMPS_MHD_REFERENCE_RADIAL_MODEL_HPP
#define AMPS_MHD_REFERENCE_RADIAL_MODEL_HPP

#include <string>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference::Radial {

// ---------------------------------------------------------------------------
// Constants of the problem (defaults of the parameter structure)
// ---------------------------------------------------------------------------

/// Solar radius R_sun [m].
inline constexpr double kSolarRadiusM = 6.957e8;
/// Gravitational parameter GM of the point mass [m^3 s^-2].
inline constexpr double kGravitationalParameterM3PerS2 = 1.3271244e20;
/// Adiabatic index gamma [dimensionless].
inline constexpr double kAdiabaticIndex = 5.0 / 3.0;
/// Reference radius r0 in solar radii [dimensionless]; r0 = 2.5 R_sun.
inline constexpr double kReferenceRadiusSolarRadii = 2.5;
/// Reference density rho0 at r0 [kg m^-3].
inline constexpr double kReferenceDensityKgPerM3 = 1.0e-14;
/// Wind speed u0 [m s^-1].
inline constexpr double kWindSpeedMPerS = 6.0e5;
/// Relative amplitude eps of the pressure pulse [dimensionless].
inline constexpr double kPulseRelativeAmplitude = 1.0e-3;
/// Half-width w of the pulse support in solar radii [dimensionless].
inline constexpr double kPulseHalfWidthSolarRadii = 5.0;
/// Centre r_c of the pulse on the wind in solar radii [dimensionless].
inline constexpr double kWindPulseCentreSolarRadii = 10.0;
/// Centre r_c of the pulse on the static equilibrium in solar radii.
inline constexpr double kStaticPulseCentreSolarRadii = 20.0;
/// Inner end of the domain in solar radii [dimensionless].
inline constexpr double kDomainInnerSolarRadii = 2.5;
/// Outer end of the domain in solar radii [dimensionless].
inline constexpr double kDomainOuterSolarRadii = 50.0;
/// Time at which the production response is defined [s].
inline constexpr double kProductionFinalTimeS = 10800.0;
/// Outer end of the domain of the uniform (closed-form) problem in solar
/// radii.  It is longer than the production domain so that the two sound
/// pulses can travel six half-widths w without reaching an end.
inline constexpr double kUniformDomainOuterSolarRadii = 80.0;
/// Centre r_c of the pulse of the uniform problem in solar radii.
inline constexpr double kUniformPulseCentreSolarRadii = 40.0;
/// Ratio GM / (r0 p0 / rho0) that makes both equilibria steady: the reference
/// pressure is p0 = rho0 GM / (kPressureScaleDivisor r0) [dimensionless].
inline constexpr double kPressureScaleDivisor = 3.0;

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

/// The three background states.
enum class Equilibrium {
  kWind,    ///< v = u0, rho = rho0 x^-2, p = p0 x^-3, Q = Q0 x^-4, x = r/r0
  kStatic,  ///< v = 0, rho = rho0 exp[3 (r0/r - 1)], p = (p0/rho0) rho, Q = 0
  kUniform  ///< v = 0, rho = rho0, p = uniform_pressure_pa, GM = 0, Q = 0
};

/// Text name used in files and on the command line: "wind", "static",
/// "uniform".
const char* ToString(Equilibrium equilibrium) noexcept;

/// Inverse of ToString.  Throws kInvalidInput for any other text.
Equilibrium EquilibriumFromString(const std::string& name);

/// All physical parameters of one problem.  The defaults are the wind
/// problem of the brief; use the presets below for the other two.
struct Parameters {
  /// Background state.
  Equilibrium equilibrium = Equilibrium::kWind;
  /// Solar radius [m]; only a length unit for input and output.
  double solar_radius_m = kSolarRadiusM;
  /// Gravitational parameter GM [m^3 s^-2]; must be 0 for kUniform.
  double gm_m3_per_s2 = kGravitationalParameterM3PerS2;
  /// Adiabatic index gamma [dimensionless], > 1.
  double gamma = kAdiabaticIndex;
  /// Reference radius r0 [m] (x = r / r0).
  double r0_m = kReferenceRadiusSolarRadii * kSolarRadiusM;
  /// Reference density rho0 [kg m^-3].
  double rho0_kg_per_m3 = kReferenceDensityKgPerM3;
  /// Wind speed u0 [m s^-1]; used by kWind only.
  double u0_m_per_s = kWindSpeedMPerS;
  /// Pressure of the uniform gas [Pa]; used by kUniform only.  The wind and
  /// the static state take p0 = rho0 GM / (3 r0) instead, see
  /// ReferencePressurePa.  The default is that value for the default
  /// constants, so that the three presets have the same sound speed at r0.
  double uniform_pressure_pa = kReferenceDensityKgPerM3 * kGravitationalParameterM3PerS2 /
                               (kPressureScaleDivisor * kReferenceRadiusSolarRadii * kSolarRadiusM);
  /// Relative amplitude eps of the pulse [dimensionless], |eps| < 1.
  double pulse_relative_amplitude = kPulseRelativeAmplitude;
  /// Half-width w of the pulse support [m], > 0.
  double pulse_half_width_m = kPulseHalfWidthSolarRadii * kSolarRadiusM;
  /// Centre r_c of the pulse [m].
  double pulse_centre_m = kWindPulseCentreSolarRadii * kSolarRadiusM;
  /// Inner end of the domain [m], > 0.
  double r_min_m = kDomainInnerSolarRadii * kSolarRadiusM;
  /// Outer end of the domain [m], > r_min_m.
  double r_max_m = kDomainOuterSolarRadii * kSolarRadiusM;
};

/// Wind problem of the brief (pulse centred at 10 R_sun).
Parameters WindParameters();
/// Static problem of the brief (pulse centred at 20 R_sun).
Parameters StaticParameters();
/// Uniform gas at rest without gravity and heating, for the closed-form
/// qualification.  Same constants, pulse shape, amplitude and half-width; the
/// domain is [2.5, 80] R_sun and the pulse is centred at 40 R_sun.  (The
/// qualification itself lowers the amplitude, see the README.)
Parameters UniformParameters();

/// Checks a parameter set.  Throws kInvalidInput when
///   * a number is not finite, or gamma <= 1, or a length, density or
///     pressure that must be positive is not;
///   * the domain is empty or the pulse support [r_c - w, r_c + w] does not
///     lie inside it (the reference is defined only for a pulse that starts
///     away from the boundaries);
///   * kUniform is requested with GM != 0, or kWind / kStatic with GM <= 0;
///   * kWind is not supersonic at the inner end of the domain, u0 <=
///     c(r_min): the boundary treatment (all variables prescribed at the inner
///     end, none at the outer end) is only correct for supersonic outflow.
void ValidateParameters(const Parameters& parameters);

/// Reference pressure p0 [Pa].  kWind and kStatic: rho0 GM / (3 r0), the
/// value for which both are steady.  kUniform: uniform_pressure_pa.
long double ReferencePressurePa(const Parameters& parameters);

/// Amplitude Q0 [W m^-3] of the heating rate Q = Q0 x^-4 of the wind,
/// Q0 = (2 gamma - 3) / (gamma - 1) * u0 p0 / r0.  Zero for the other two
/// states.
long double HeatingAmplitudeWPerM3(const Parameters& parameters);

// ---------------------------------------------------------------------------
// Point functions
// ---------------------------------------------------------------------------

/// Primitive state, or the radial derivative of one.
struct PrimitiveState {
  long double density_kg_per_m3 = 0.0L;  ///< rho [kg m^-3] (derivative: [kg m^-4])
  long double velocity_m_per_s = 0.0L;   ///< v [m s^-1]    (derivative: [s^-1])
  long double pressure_pa = 0.0L;        ///< p [Pa]        (derivative: [Pa m^-1])
};

/// Time derivative of the primitive state.
struct PrimitiveRate {
  long double density_kg_per_m3_per_s = 0.0L;  ///< d(rho)/dt [kg m^-3 s^-1]
  long double velocity_m_per_s2 = 0.0L;        ///< dv/dt [m s^-2]
  long double pressure_pa_per_s = 0.0L;        ///< dp/dt [Pa s^-1]
};

/// Equilibrium density rho_q(r) [kg m^-3] at the radius r_m [m] > 0.
long double EquilibriumDensityKgPerM3(const Parameters& parameters, long double r_m);
/// Equilibrium velocity v_q(r) [m s^-1].
long double EquilibriumVelocityMPerS(const Parameters& parameters, long double r_m);
/// Equilibrium pressure p_q(r) [Pa].
long double EquilibriumPressurePa(const Parameters& parameters, long double r_m);
/// Prescribed heating rate Q(r) [W m^-3].
long double HeatingRateWPerM3(const Parameters& parameters, long double r_m);
/// The three equilibrium values at once.
PrimitiveState EquilibriumState(const Parameters& parameters, long double r_m);
/// Adiabatic sound speed of the equilibrium, sqrt(gamma p_q / rho_q) [m s^-1].
long double EquilibriumSoundSpeedMPerS(const Parameters& parameters, long double r_m);

/// Shape of the pulse [dimensionless]: cos^4[pi (r - r_c) / (2 w)] for
/// |r - r_c| < w and exactly 0 elsewhere.  It is three times continuously
/// differentiable; its fourth derivative jumps at r_c +- w.
long double PulseShape(const Parameters& parameters, long double r_m);

/// Pressure pulse dp(r) = eps p_q(r) PulseShape(r) [Pa], added to the
/// equilibrium pressure at t = 0.  Density and velocity are not changed.
long double PulsePressurePa(const Parameters& parameters, long double r_m);

/// Right-hand side of the three equations at one point: the time derivatives
/// of rho, v and p for the state `state` at the radius r_m [m] whose radial
/// derivatives are `radial_derivative`.  This is the kernel that the time
/// integrator evaluates at every grid point; calling it with an equilibrium
/// state and its exact derivatives returns the residual of the steady
/// equations.  Throws kInvalidInput for r <= 0 or rho <= 0.
PrimitiveRate PrimitiveTimeDerivative(const Parameters& parameters, long double r_m,
                                      const PrimitiveState& state,
                                      const PrimitiveState& radial_derivative);

}  // namespace AMPS::MHD::Reference::Radial

#endif  // AMPS_MHD_REFERENCE_RADIAL_MODEL_HPP
