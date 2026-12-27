// wind_profiles.cpp -- Part R4: equilibria, heating, potential, pulse and
// their ring integrals (formulas and derivations: README.md).
//
// Every formula is evaluated in long double from the binary64 parameters.
// Conventions used below: a = r_min, b = r_max, x = r / r0,
// dOmega = 2 pi (cos theta_min - cos theta_max).

#include "amps_mhd_reference_solar/wind_profiles.hpp"

#include <cmath>
#include <string>

#include "solar_core.hpp"

namespace AMPS::MHD::Reference::Solar {

namespace {

using detail::Invalid;
using detail::Num;

/// Largest relative growth of a Gauss panel in radius, q - 1, where the
/// integrand varies like a power of r (README.md, "Static cell integrals").
constexpr long double kPanelGrowth = 0.25L;

/// Largest width of a Gauss panel across the pulse, in units of its half
/// width w: the shape sin^4[pi d/(2 w)] has harmonics up to cos(2 pi d / w),
/// so a panel of w/4 spans a quarter of the shortest period.
constexpr long double kPulsePanelFraction = 0.25L;

void RequireRadius(const char* where, long double r) {
  detail::RequirePositive(where, "r", r);
}

void RequireCell(const char* where, const RingCell& cell) {
  detail::RequireRadialInterval(where, cell.r_min_m, cell.r_max_m);
  detail::RequireBand(where, cell.theta_min_rad, cell.theta_max_rad);
}

/// (b - a)/(a b) = 1/a - 1/b without cancellation [m^-1].
long double InverseDifference(long double a, long double b) { return (b - a) / (a * b); }

/// Width of the Gauss panel that starts at radius r [m] for an integrand
/// r^k exp(c/r) with c = 3 r0 (static profile, `static_profile` true) or a
/// plain power of r (false):  r kPanelGrowth / max(1, r0/r).
long double PanelWidth(long double r, long double r0, bool static_profile) {
  const long double stiffness = static_profile ? std::fmax(1.0L, r0 / r) : 1.0L;
  return r * kPanelGrowth / stiffness;
}

/// r^2 times the pressure of the equilibrium [Pa m^2], the radial weight of
/// the pulse integrals.
long double PressureTimesR2(const DerivedConstants& d, long double r0, Equilibrium equilibrium,
                            long double r) {
  if (equilibrium == Equilibrium::kWind) return d.p0_Pa * r0 * (r0 / r) * r0;
  return d.p0_Pa * r * r * std::exp(3.0L * (r0 - r) / r);
}

}  // namespace

// ---------------------------------------------------------------------------
// Parameters and derived constants
// ---------------------------------------------------------------------------

void ValidateParameters(const SolarParameters& params) {
  const char* where = "ValidateParameters";
  detail::RequirePositive(where, "solar_radius_m", params.solar_radius_m);
  detail::RequirePositive(where, "gm_m3_s2", params.gm_m3_s2);
  detail::RequirePositive(where, "mu0_H_m", params.mu0_H_m);
  detail::RequirePositive(where, "r0_m", params.r0_m);
  detail::RequirePositive(where, "rho0_kg_m3", params.rho0_kg_m3);
  detail::RequirePositive(where, "u0_m_s", params.u0_m_s);
  detail::RequirePositive(where, "alfven_speed0_m_s", params.alfven_speed0_m_s);
  if (!(std::isfinite(params.gamma) && params.gamma > 1.0)) {
    Invalid(where, "gamma = " + Num(params.gamma) + " must be finite and > 1");
  }
}

DerivedConstants Derive(const SolarParameters& params) {
  ValidateParameters(params);
  const long double gm = params.gm_m3_s2, r0 = params.r0_m, rho0 = params.rho0_kg_m3;
  const long double gamma = params.gamma, mu0 = params.mu0_H_m, u0 = params.u0_m_s;
  const long double va0 = params.alfven_speed0_m_s;
  DerivedConstants d{};
  d.isothermal_speed2_m2_s2 = gm / (3.0L * r0);
  d.p0_Pa = rho0 * d.isothermal_speed2_m2_s2;
  d.sound_speed0_m_s = std::sqrt(gamma * d.isothermal_speed2_m2_s2);
  d.b0_T = std::sqrt(mu0 * rho0) * va0;
  d.q0_W_m3 = (2.0L * gamma - 3.0L) / (gamma - 1.0L) * u0 * d.p0_Pa / r0;
  d.phi0_J_kg = -gm / r0;
  return d;
}

// ---------------------------------------------------------------------------
// Point functions
// ---------------------------------------------------------------------------

RadialState WindState(const SolarParameters& params, long double r_m) {
  RequireRadius("WindState", r_m);
  const DerivedConstants d = Derive(params);
  const long double inv_x = static_cast<long double>(params.r0_m) / r_m;  // 1/x = r0/r
  RadialState state{};
  state.rho_kg_m3 = params.rho0_kg_m3 * inv_x * inv_x;
  state.v_r_m_s = params.u0_m_s;
  state.p_Pa = d.p0_Pa * inv_x * inv_x * inv_x;
  state.b_r_T = d.b0_T * inv_x * inv_x;
  return state;
}

long double WindHeatingRate(const SolarParameters& params, long double r_m) {
  RequireRadius("WindHeatingRate", r_m);
  const DerivedConstants d = Derive(params);
  const long double inv_x = static_cast<long double>(params.r0_m) / r_m;
  const long double inv_x2 = inv_x * inv_x;
  return d.q0_W_m3 * inv_x2 * inv_x2;
}

RadialState StaticState(const SolarParameters& params, long double r_m, StaticField field) {
  RequireRadius("StaticState", r_m);
  const DerivedConstants d = Derive(params);
  const long double r0 = params.r0_m;
  RadialState state{};
  // 3 (r0/r - 1) = 3 (r0 - r)/r: the difference is formed first.
  state.rho_kg_m3 = params.rho0_kg_m3 * std::exp(3.0L * (r0 - r_m) / r_m);
  state.v_r_m_s = 0.0L;
  state.p_Pa = d.isothermal_speed2_m2_s2 * state.rho_kg_m3;
  const long double inv_x = r0 / r_m;
  state.b_r_T = field == StaticField::kRadial ? d.b0_T * inv_x * inv_x : 0.0L;
  return state;
}

long double EquilibriumPressure(const SolarParameters& params, Equilibrium equilibrium,
                                long double r_m) {
  return equilibrium == Equilibrium::kWind ? WindState(params, r_m).p_Pa
                                           : StaticState(params, r_m).p_Pa;
}

long double Potential(const SolarParameters& params, long double r_m) {
  RequireRadius("Potential", r_m);
  ValidateParameters(params);
  return -static_cast<long double>(params.gm_m3_s2) / r_m;
}

PulseParameters WindPulse(const SolarParameters& params) {
  PulseParameters pulse;
  pulse.center_m = 10.0 * params.solar_radius_m;
  pulse.half_width_m = 5.0 * params.solar_radius_m;
  return pulse;
}

PulseParameters StaticPulse(const SolarParameters& params) {
  PulseParameters pulse;
  pulse.center_m = 20.0 * params.solar_radius_m;
  pulse.half_width_m = 5.0 * params.solar_radius_m;
  return pulse;
}

void ValidatePulse(const PulseParameters& pulse) {
  const char* where = "ValidatePulse";
  detail::RequireFinite(where, "amplitude", pulse.amplitude);
  detail::RequirePositive(where, "center_m", pulse.center_m);
  detail::RequirePositive(where, "half_width_m", pulse.half_width_m);
}

long double PulseShape(const PulseParameters& pulse, long double r_m) {
  RequireRadius("PulseShape", r_m);
  ValidatePulse(pulse);
  const long double w = pulse.half_width_m;
  // Distance to the nearer edge of the support [m]; r - r_c and the second
  // difference are exact in long double for binary64 arguments.
  const long double d = w - std::fabs(r_m - static_cast<long double>(pulse.center_m));
  if (!(d > 0.0L)) return 0.0L;
  // cos[pi (r - r_c)/(2 w)] = sin[pi d/(2 w)].
  const long double s = std::sin(kPi * d / (2.0L * w));
  const long double s2 = s * s;
  return s2 * s2;
}

long double PulsePressure(const SolarParameters& params, const PulseParameters& pulse,
                          Equilibrium equilibrium, long double r_m) {
  const long double shape = PulseShape(pulse, r_m);
  return pulse.amplitude * EquilibriumPressure(params, equilibrium, r_m) * shape;
}

// ---------------------------------------------------------------------------
// Ring geometry
// ---------------------------------------------------------------------------

long double BandSolidAngle(long double theta_min_rad, long double theta_max_rad) {
  detail::RequireBand("BandSolidAngle", theta_min_rad, theta_max_rad);
  return 2.0L * kPi * detail::CosDifference(theta_min_rad, theta_max_rad);
}

long double RingCellVolume(const RingCell& cell) {
  RequireCell("RingCellVolume", cell);
  const long double a = cell.r_min_m, b = cell.r_max_m;
  return (b - a) * (a * a + a * b + b * b) / 3.0L *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double RadialFaceArea(long double r_m, long double theta_min_rad,
                           long double theta_max_rad) {
  RequireRadius("RadialFaceArea", r_m);
  return r_m * r_m * BandSolidAngle(theta_min_rad, theta_max_rad);
}

long double ConicalFaceArea(long double theta_rad, long double r_min_m, long double r_max_m) {
  detail::RequireBand("ConicalFaceArea", theta_rad, theta_rad);
  detail::RequireRadialInterval("ConicalFaceArea", r_min_m, r_max_m);
  return kPi * std::sin(theta_rad) * (r_max_m - r_min_m) * (r_max_m + r_min_m);
}

// ---------------------------------------------------------------------------
// Ring-cell integrals of the wind
// ---------------------------------------------------------------------------

long double WindCellMass(const SolarParameters& params, const RingCell& cell) {
  RequireCell("WindCellMass", cell);
  ValidateParameters(params);
  const long double r0 = params.r0_m;
  // rho r^2 = rho0 r0^2 is constant: integral = rho0 r0^2 (b - a) dOmega.
  return params.rho0_kg_m3 * r0 * r0 * (cell.r_max_m - cell.r_min_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double WindCellRadialMomentum(const SolarParameters& params, const RingCell& cell) {
  return params.u0_m_s * WindCellMass(params, cell);
}

long double WindCellPressureIntegral(const SolarParameters& params, const RingCell& cell) {
  RequireCell("WindCellPressureIntegral", cell);
  const DerivedConstants d = Derive(params);
  const long double r0 = params.r0_m, a = cell.r_min_m, b = cell.r_max_m;
  // p r^2 = p0 r0^3 / r: integral = p0 r0^3 ln(b/a) dOmega, with
  // ln(b/a) = log1p((b - a)/a) so that a thin cell does not cancel.
  return d.p0_Pa * r0 * r0 * r0 * std::log1p((b - a) / a) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double WindCellHeatingPower(const SolarParameters& params, const RingCell& cell) {
  RequireCell("WindCellHeatingPower", cell);
  const DerivedConstants d = Derive(params);
  const long double r0 = params.r0_m;
  const long double r02 = r0 * r0;
  // Q r^2 = Q0 r0^4 / r^2: integral = Q0 r0^4 (1/a - 1/b) dOmega.
  return d.q0_W_m3 * r02 * r02 * InverseDifference(cell.r_min_m, cell.r_max_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double WindCellKineticEnergy(const SolarParameters& params, const RingCell& cell) {
  const long double u0 = params.u0_m_s;
  return 0.5L * u0 * u0 * WindCellMass(params, cell);
}

long double WindCellGravityForce(const SolarParameters& params, const RingCell& cell) {
  RequireCell("WindCellGravityForce", cell);
  ValidateParameters(params);
  const long double r0 = params.r0_m;
  // rho GM / r^2 * r^2 = rho0 r0^2 GM / r^2: integral = rho0 r0^2 GM (1/a - 1/b) dOmega.
  return params.rho0_kg_m3 * r0 * r0 * params.gm_m3_s2 *
         InverseDifference(cell.r_min_m, cell.r_max_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double WindShellHeatingPower(const SolarParameters& params, long double r_min_m,
                                  long double r_max_m, long double theta_min_rad,
                                  long double theta_max_rad) {
  return WindCellHeatingPower(params, RingCell{r_min_m, r_max_m, theta_min_rad, theta_max_rad});
}

// ---------------------------------------------------------------------------
// Ring-cell integrals of the static atmosphere
// ---------------------------------------------------------------------------

long double StaticRadialIntegral(const SolarParameters& params, long double r_min_m,
                                 long double r_max_m, int refinement) {
  const char* where = "StaticRadialIntegral";
  detail::RequireRadialInterval(where, r_min_m, r_max_m);
  detail::RequireRefinement(where, refinement);
  ValidateParameters(params);
  const long double r0 = params.r0_m;
  // Integrand r^2 exp[3 (r0 - r)/r]  [m^2]; positive, analytic for r > 0.
  const auto integrand = [r0](long double r) { return r * r * std::exp(3.0L * (r0 - r) / r); };
  long double total = 0.0L;
  long double left = r_min_m;
  int panels = 0;
  while (left < r_max_m) {
    long double right = left + PanelWidth(left, r0, true);
    if (!(right > left)) {
      throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                           "panel of zero width at r = " + Num(left));
    }
    if (right > r_max_m) right = r_max_m;
    total += detail::GaussEqualPanels(integrand, left, right, refinement);
    left = right;
    if (++panels > kMaxGaussPanels) {
      throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                           "more than " + std::to_string(kMaxGaussPanels) +
                               " panels needed for r_min = " + Num(r_min_m) + ", r_max = " +
                               Num(r_max_m));
    }
  }
  if (!std::isfinite(total)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, where,
                         "the integrand overflows for r_min = " + Num(r_min_m) +
                             " (r0 = " + Num(r0) + ")");
  }
  return total;
}

long double StaticCellMass(const SolarParameters& params, const RingCell& cell) {
  RequireCell("StaticCellMass", cell);
  return params.rho0_kg_m3 * StaticRadialIntegral(params, cell.r_min_m, cell.r_max_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double StaticCellPressureIntegral(const SolarParameters& params, const RingCell& cell) {
  RequireCell("StaticCellPressureIntegral", cell);
  // p = cT2 rho and p0 = cT2 rho0: integral of p dV = p0 * radial integral * dOmega.
  return Derive(params).p0_Pa * StaticRadialIntegral(params, cell.r_min_m, cell.r_max_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

// ---------------------------------------------------------------------------
// Fluxes through a radial face
// ---------------------------------------------------------------------------

long double RadialMagneticFlux(const SolarParameters& params, long double theta_min_rad,
                               long double theta_max_rad) {
  const DerivedConstants d = Derive(params);
  const long double r0 = params.r0_m;
  // B_r r^2 = B0 r0^2 at every radius.
  return d.b0_T * r0 * r0 * BandSolidAngle(theta_min_rad, theta_max_rad);
}

long double WindMassFlux(const SolarParameters& params, long double theta_min_rad,
                         long double theta_max_rad) {
  ValidateParameters(params);
  const long double r0 = params.r0_m;
  // rho v_r r^2 = rho0 u0 r0^2 at every radius.
  return params.rho0_kg_m3 * static_cast<long double>(params.u0_m_s) * r0 * r0 *
         BandSolidAngle(theta_min_rad, theta_max_rad);
}

// ---------------------------------------------------------------------------
// Pulse integrals
// ---------------------------------------------------------------------------

long double PulseRadialIntegral(const SolarParameters& params, const PulseParameters& pulse,
                                Equilibrium equilibrium, long double r_min_m,
                                long double r_max_m, int refinement) {
  const char* where = "PulseRadialIntegral";
  detail::RequireRadialInterval(where, r_min_m, r_max_m);
  detail::RequireRefinement(where, refinement);
  ValidatePulse(pulse);
  const DerivedConstants d = Derive(params);
  const long double r0 = params.r0_m;
  const long double center = pulse.center_m, w = pulse.half_width_m;
  // Edges of the support; sums of two binary64 numbers, exact in long double
  // unless their exponents differ by more than 11 bits.
  const long double support_min = center - w, support_max = center + w;
  const long double lo = std::fmax(r_min_m, support_min);
  const long double hi = std::fmin(r_max_m, support_max);
  if (!(lo < hi)) return 0.0L;

  const bool static_profile = equilibrium == Equilibrium::kStatic;
  const long double max_width = kPulsePanelFraction * w;
  const long double phase_factor = kPi / (2.0L * w);  // [rad m^-1]

  // One half of the pulse, r in [r_a, r_b] on one side of the centre.
  // `rising` is true for the inner half, where the distance from the edge of
  // the support is d = r - support_min, and false for the outer half, where
  // d = support_max - r.  The integrand is p_q(r) r^2 sin^4(phase_factor d).
  const auto half = [&](long double r_a, long double r_b, bool rising) {
    if (!(r_a < r_b)) return 0.0L;
    const long double edge = rising ? support_min : support_max;
    const auto integrand = [&](long double dist) {
      const long double r = rising ? edge + dist : edge - dist;
      const long double s = std::sin(phase_factor * dist);
      const long double s2 = s * s;
      return PressureTimesR2(d, r0, equilibrium, r) * s2 * s2;
    };
    long double total = 0.0L;
    long double left = r_a;
    int panels = 0;
    while (left < r_b) {
      long double right = left + std::fmin(max_width, PanelWidth(left, r0, static_profile));
      if (!(right > left)) {
        throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                             "panel of zero width at r = " + Num(left));
      }
      if (right > r_b) right = r_b;
      // The same panel in the distance variable (ascending).
      const long double d_lo = rising ? left - edge : edge - right;
      const long double d_hi = rising ? right - edge : edge - left;
      total += detail::GaussEqualPanels(integrand, d_lo, d_hi, refinement);
      left = right;
      if (++panels > kMaxGaussPanels) {
        throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                             "more than " + std::to_string(kMaxGaussPanels) +
                                 " panels needed for r_min = " + Num(r_min_m) +
                                 ", r_max = " + Num(r_max_m));
      }
    }
    return total;
  };

  const long double inner = half(lo, std::fmin(hi, center), true);
  const long double outer = half(std::fmax(lo, center), hi, false);
  const long double total = pulse.amplitude * (inner + outer);
  if (!std::isfinite(total)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, where,
                         "the integrand overflows for r_min = " + Num(r_min_m));
  }
  return total;
}

long double PulseCellPressureIntegral(const SolarParameters& params,
                                      const PulseParameters& pulse, Equilibrium equilibrium,
                                      const RingCell& cell) {
  RequireCell("PulseCellPressureIntegral", cell);
  return PulseRadialIntegral(params, pulse, equilibrium, cell.r_min_m, cell.r_max_m) *
         BandSolidAngle(cell.theta_min_rad, cell.theta_max_rad);
}

long double PulseCellInjectedEnergy(const SolarParameters& params,
                                    const PulseParameters& pulse, Equilibrium equilibrium,
                                    const RingCell& cell) {
  const long double gamma = params.gamma;
  return PulseCellPressureIntegral(params, pulse, equilibrium, cell) / (gamma - 1.0L);
}

long double PulseDomainInjectedEnergy(const SolarParameters& params,
                                      const PulseParameters& pulse, Equilibrium equilibrium,
                                      long double r_in_m, long double r_out_m,
                                      long double theta_min_rad, long double theta_max_rad) {
  return PulseCellInjectedEnergy(params, pulse, equilibrium,
                                 RingCell{r_in_m, r_out_m, theta_min_rad, theta_max_rad});
}

// ---------------------------------------------------------------------------
// Moments of the potential
// ---------------------------------------------------------------------------

long double PotentialCellVolumeMean(const SolarParameters& params, long double r_min_m,
                                    long double r_max_m) {
  detail::RequireRadialInterval("PotentialCellVolumeMean", r_min_m, r_max_m);
  ValidateParameters(params);
  const long double a = r_min_m, b = r_max_m;
  // [integral of (-GM/r) r^2 dr] / [integral of r^2 dr]
  //   = -GM (b^2 - a^2)/2 / ((b^3 - a^3)/3) = -1.5 GM (a + b)/(a^2 + a b + b^2):
  // the common factor (b - a) is divided out analytically.
  return -1.5L * params.gm_m3_s2 * (a + b) / (a * a + a * b + b * b);
}

long double PotentialRadialFaceMean(const SolarParameters& params, long double r_m) {
  return Potential(params, r_m);
}

long double PotentialConicalFaceMean(const SolarParameters& params, long double r_min_m,
                                     long double r_max_m) {
  detail::RequireRadialInterval("PotentialConicalFaceMean", r_min_m, r_max_m);
  ValidateParameters(params);
  // [integral of (-GM/r) r dr] / [integral of r dr] = -GM (b - a) / ((b^2 - a^2)/2).
  return -2.0L * params.gm_m3_s2 / (r_min_m + r_max_m);
}

}  // namespace AMPS::MHD::Reference::Solar
