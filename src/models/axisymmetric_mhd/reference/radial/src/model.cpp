// model.cpp -- parameters, equilibria, pulse and the point kernel of the
// radial reference code (see model.hpp for the equations and the units).

#include "amps_mhd_reference_radial/model.hpp"

#include <cmath>
#include <cstdio>
#include <string>

#include "kernel.hpp"

namespace AMPS::MHD::Reference::Radial {

namespace {

using Detail::Real;

/// pi to the precision of long double.
constexpr Real kPi = 3.14159265358979323846264338327950288L;

/// Exponents of the wind equilibrium, rho = rho0 x^-2 and p = p0 x^-3.  The
/// density exponent is the one of a constant mass flux r^2 rho u0; the
/// pressure exponent is the one for which the pressure force x^-2 has the
/// radial dependence of gravity.  The static state uses the same number 3 as
/// the ratio GM / (r0 p0 / rho0) (kPressureScaleDivisor).
constexpr int kWindDensityExponent = 2;
constexpr int kWindPressureExponent = 3;

/// x^n for a small non-negative integer n by repeated multiplication.
Real IntegerPower(Real x, int n) {
  Real result = 1.0L;
  for (int i = 0; i < n; ++i) result *= x;
  return result;
}

std::string Num(Real value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.17Lg", value);
  return buffer;
}

[[noreturn]] void Invalid(const char* where, const std::string& message) {
  throw ReferenceError(ErrorKind::kInvalidInput, where, message);
}

/// Throws unless r is a finite positive radius [m].
void RequireRadius(const char* where, Real r_m) {
  if (!std::isfinite(r_m) || !(r_m > 0.0L)) {
    Invalid(where, "radius must be finite and positive, got r = " + Num(r_m) + " m");
  }
}

/// x = r / r0 [dimensionless].
Real ScaledRadius(const Parameters& q, Real r_m) { return r_m / static_cast<Real>(q.r0_m); }

/// Common radial factor of density and pressure of the static state
/// [dimensionless].  Isothermal hydrostatic balance with p / rho = GM / (3 r0)
/// reads d ln(rho)/dr = -3 r0 / r^2, hence rho / rho0 = exp[3 (r0 / r - 1)].
Real StaticStratification(const Parameters& q, Real r_m) {
  return std::exp(static_cast<Real>(kPressureScaleDivisor) *
                  (1.0L / ScaledRadius(q, r_m) - 1.0L));
}

/// p0 without validation (ValidateParameters itself needs it).
Real ReferencePressureUnchecked(const Parameters& q) {
  if (q.equilibrium == Equilibrium::kUniform) return static_cast<Real>(q.uniform_pressure_pa);
  // Momentum balance of both stratified states: (1/rho) dp/dr = -GM / r^2
  // requires p0 / rho0 = GM / (3 r0); see the README for the derivation.
  return static_cast<Real>(q.rho0_kg_per_m3) * static_cast<Real>(q.gm_m3_per_s2) /
         (static_cast<Real>(kPressureScaleDivisor) * static_cast<Real>(q.r0_m));
}

}  // namespace

const char* ToString(Equilibrium equilibrium) noexcept {
  switch (equilibrium) {
    case Equilibrium::kWind: return "wind";
    case Equilibrium::kStatic: return "static";
    case Equilibrium::kUniform: return "uniform";
  }
  return "unknown";
}

Equilibrium EquilibriumFromString(const std::string& name) {
  if (name == "wind") return Equilibrium::kWind;
  if (name == "static") return Equilibrium::kStatic;
  if (name == "uniform") return Equilibrium::kUniform;
  Invalid("EquilibriumFromString",
          "unknown equilibrium '" + name + "' (expected wind, static or uniform)");
}

Parameters WindParameters() {
  Parameters q;  // the defaults are the wind problem
  q.equilibrium = Equilibrium::kWind;
  q.pulse_centre_m = kWindPulseCentreSolarRadii * kSolarRadiusM;
  return q;
}

Parameters StaticParameters() {
  Parameters q;
  q.equilibrium = Equilibrium::kStatic;
  q.pulse_centre_m = kStaticPulseCentreSolarRadii * kSolarRadiusM;
  return q;
}

Parameters UniformParameters() {
  Parameters q;
  q.equilibrium = Equilibrium::kUniform;
  q.gm_m3_per_s2 = 0.0;  // no gravity
  q.r_max_m = kUniformDomainOuterSolarRadii * kSolarRadiusM;
  q.pulse_centre_m = kUniformPulseCentreSolarRadii * kSolarRadiusM;
  return q;
}

void ValidateParameters(const Parameters& q) {
  const char* where = "ValidateParameters";
  const struct {
    const char* name;
    double value;
  } numbers[] = {{"solar_radius_m", q.solar_radius_m},
                 {"gm_m3_per_s2", q.gm_m3_per_s2},
                 {"gamma", q.gamma},
                 {"r0_m", q.r0_m},
                 {"rho0_kg_per_m3", q.rho0_kg_per_m3},
                 {"u0_m_per_s", q.u0_m_per_s},
                 {"uniform_pressure_pa", q.uniform_pressure_pa},
                 {"pulse_relative_amplitude", q.pulse_relative_amplitude},
                 {"pulse_half_width_m", q.pulse_half_width_m},
                 {"pulse_centre_m", q.pulse_centre_m},
                 {"r_min_m", q.r_min_m},
                 {"r_max_m", q.r_max_m}};
  for (const auto& number : numbers) {
    if (!std::isfinite(number.value)) {
      Invalid(where, std::string(number.name) + " is not finite");
    }
  }
  if (!(q.solar_radius_m > 0.0)) Invalid(where, "solar_radius_m must be positive");
  if (!(q.gamma > 1.0)) Invalid(where, "gamma must exceed 1, got " + Num(q.gamma));
  if (!(q.r0_m > 0.0)) Invalid(where, "r0_m must be positive");
  if (!(q.rho0_kg_per_m3 > 0.0)) Invalid(where, "rho0_kg_per_m3 must be positive");
  if (!(q.r_min_m > 0.0) || !(q.r_max_m > q.r_min_m)) {
    Invalid(where, "domain must satisfy 0 < r_min < r_max, got [" + Num(q.r_min_m) + ", " +
                       Num(q.r_max_m) + "] m");
  }
  if (!(q.pulse_half_width_m > 0.0)) Invalid(where, "pulse_half_width_m must be positive");
  if (!(std::fabs(q.pulse_relative_amplitude) < 1.0)) {
    Invalid(where, "pulse_relative_amplitude must satisfy |eps| < 1 (positive pressure), got " +
                       Num(q.pulse_relative_amplitude));
  }
  const Real support_lo = static_cast<Real>(q.pulse_centre_m) - q.pulse_half_width_m;
  const Real support_hi = static_cast<Real>(q.pulse_centre_m) + q.pulse_half_width_m;
  if (support_lo < q.r_min_m || support_hi > q.r_max_m) {
    Invalid(where, "pulse support [" + Num(support_lo) + ", " + Num(support_hi) +
                       "] m must lie inside the domain [" + Num(q.r_min_m) + ", " +
                       Num(q.r_max_m) + "] m");
  }
  switch (q.equilibrium) {
    case Equilibrium::kUniform:
      if (q.gm_m3_per_s2 != 0.0) {
        Invalid(where, "the uniform state has no gravity: gm_m3_per_s2 must be 0");
      }
      if (!(q.uniform_pressure_pa > 0.0)) Invalid(where, "uniform_pressure_pa must be positive");
      break;
    case Equilibrium::kStatic:
      if (!(q.gm_m3_per_s2 > 0.0)) Invalid(where, "gm_m3_per_s2 must be positive (static)");
      break;
    case Equilibrium::kWind: {
      if (!(q.gm_m3_per_s2 > 0.0)) Invalid(where, "gm_m3_per_s2 must be positive (wind)");
      if (!(q.u0_m_per_s > 0.0)) Invalid(where, "u0_m_per_s must be positive (wind)");
      // c^2 = gamma p / rho = gamma (p0 / rho0) / x decreases outwards, so the
      // flow is supersonic everywhere if it is at the inner end.
      const Real c2_inner = static_cast<Real>(q.gamma) * ReferencePressureUnchecked(q) /
                            static_cast<Real>(q.rho0_kg_per_m3) /
                            (static_cast<Real>(q.r_min_m) / static_cast<Real>(q.r0_m));
      if (!(static_cast<Real>(q.u0_m_per_s) * q.u0_m_per_s > c2_inner)) {
        Invalid(where, "the wind must be supersonic at r_min: u0 = " + Num(q.u0_m_per_s) +
                           " m/s, sound speed = " + Num(std::sqrt(c2_inner)) + " m/s");
      }
      break;
    }
    default:
      Invalid(where, "unknown equilibrium");
  }
}

long double ReferencePressurePa(const Parameters& q) {
  ValidateParameters(q);
  return ReferencePressureUnchecked(q);
}

long double HeatingAmplitudeWPerM3(const Parameters& q) {
  ValidateParameters(q);
  if (q.equilibrium != Equilibrium::kWind) return 0.0L;
  // Pressure equation of the wind: v dp/dr + gamma p 2 v / r
  //   = (u0 p0 / r0) x^-4 (2 gamma - 3) = (gamma - 1) Q0 x^-4.
  const Real gamma = q.gamma;
  return (Detail::kSphericalFactor * gamma - kWindPressureExponent) / (gamma - 1.0L) *
         static_cast<Real>(q.u0_m_per_s) * ReferencePressureUnchecked(q) /
         static_cast<Real>(q.r0_m);
}

long double EquilibriumDensityKgPerM3(const Parameters& q, long double r_m) {
  ValidateParameters(q);
  RequireRadius("EquilibriumDensityKgPerM3", r_m);
  const Real rho0 = q.rho0_kg_per_m3;
  switch (q.equilibrium) {
    case Equilibrium::kWind:
      return rho0 / IntegerPower(ScaledRadius(q, r_m), kWindDensityExponent);
    case Equilibrium::kStatic:
      return rho0 * StaticStratification(q, r_m);
    case Equilibrium::kUniform:
      return rho0;
  }
  Invalid("EquilibriumDensityKgPerM3", "unknown equilibrium");
}

long double EquilibriumVelocityMPerS(const Parameters& q, long double r_m) {
  ValidateParameters(q);
  RequireRadius("EquilibriumVelocityMPerS", r_m);
  return q.equilibrium == Equilibrium::kWind ? static_cast<Real>(q.u0_m_per_s) : 0.0L;
}

long double EquilibriumPressurePa(const Parameters& q, long double r_m) {
  ValidateParameters(q);
  RequireRadius("EquilibriumPressurePa", r_m);
  const Real p0 = ReferencePressureUnchecked(q);
  switch (q.equilibrium) {
    case Equilibrium::kWind:
      return p0 / IntegerPower(ScaledRadius(q, r_m), kWindPressureExponent);
    case Equilibrium::kStatic:
      // p = (p0 / rho0) rho: the same exponential as the density.
      return p0 * StaticStratification(q, r_m);
    case Equilibrium::kUniform:
      return p0;
  }
  Invalid("EquilibriumPressurePa", "unknown equilibrium");
}

long double HeatingRateWPerM3(const Parameters& q, long double r_m) {
  RequireRadius("HeatingRateWPerM3", r_m);
  const Real q0 = HeatingAmplitudeWPerM3(q);  // validates; 0 unless wind
  if (q.equilibrium != Equilibrium::kWind) return 0.0L;
  // v dp/dr and gamma p 2 v / r both vary as x^-(3 + 1).
  return q0 / IntegerPower(ScaledRadius(q, r_m), kWindPressureExponent + 1);
}

PrimitiveState EquilibriumState(const Parameters& q, long double r_m) {
  PrimitiveState state;
  state.density_kg_per_m3 = EquilibriumDensityKgPerM3(q, r_m);
  state.velocity_m_per_s = EquilibriumVelocityMPerS(q, r_m);
  state.pressure_pa = EquilibriumPressurePa(q, r_m);
  return state;
}

long double EquilibriumSoundSpeedMPerS(const Parameters& q, long double r_m) {
  const PrimitiveState state = EquilibriumState(q, r_m);
  return std::sqrt(static_cast<Real>(q.gamma) * state.pressure_pa / state.density_kg_per_m3);
}

long double PulseShape(const Parameters& q, long double r_m) {
  ValidateParameters(q);
  RequireRadius("PulseShape", r_m);
  const Real offset = r_m - static_cast<Real>(q.pulse_centre_m);  // r - r_c [m]
  const Real w = q.pulse_half_width_m;
  if (!(std::fabs(offset) < w)) return 0.0L;
  const Real c = std::cos(kPi * offset / (2.0L * w));
  const Real c2 = c * c;
  return c2 * c2;
}

long double PulsePressurePa(const Parameters& q, long double r_m) {
  return static_cast<Real>(q.pulse_relative_amplitude) * EquilibriumPressurePa(q, r_m) *
         PulseShape(q, r_m);
}

PrimitiveRate PrimitiveTimeDerivative(const Parameters& q, long double r_m,
                                      const PrimitiveState& state,
                                      const PrimitiveState& radial_derivative) {
  const char* where = "PrimitiveTimeDerivative";
  ValidateParameters(q);
  RequireRadius(where, r_m);
  if (!(state.density_kg_per_m3 > 0.0L) || !std::isfinite(state.density_kg_per_m3)) {
    Invalid(where, "density must be finite and positive, got " + Num(state.density_kg_per_m3));
  }
  const Real gamma = q.gamma;
  const Real inv_r = 1.0L / r_m;
  const Real gravity = static_cast<Real>(q.gm_m3_per_s2) * inv_r * inv_r;
  const Real heating_term = (gamma - 1.0L) * HeatingRateWPerM3(q, r_m);
  PrimitiveRate rate;
  Detail::EvaluateRates(gamma, inv_r, gravity, heating_term, state.density_kg_per_m3,
                        state.velocity_m_per_s, state.pressure_pa,
                        radial_derivative.density_kg_per_m3, radial_derivative.velocity_m_per_s,
                        radial_derivative.pressure_pa, rate.density_kg_per_m3_per_s,
                        rate.velocity_m_per_s2, rate.pressure_pa_per_s);
  return rate;
}

}  // namespace AMPS::MHD::Reference::Radial
