// amps_mhd_reference_solar/cap_driver.hpp
//
// Part R2 of the independent solar reference package: the driver that
// modulates the wind at the inner boundary r = r0 inside a polar cap, its
// angular and time moments, the flux densities of the prescribed inflow
// state and the integrals of those fluxes through the boundary.
//
// The driver (derivations in README.md)
//   angular window  W(theta) = 1                              theta <= theta_c
//                            = cos^2[pi (theta - theta_c) / (2 (theta_e - theta_c))]
//                                                   theta_c < theta < theta_e
//                            = 0                              theta >= theta_e
//   time profile    S(y) = sin^2(pi y) for 0 < y < 1, 0 otherwise, y = t / T
//   modulation      g(theta, t) = W(theta) S(t / T),  0 <= g <= 1
//   inflow state    v_r = u0 + DU g,  rho = rho0 (1 + G g),  p = p0 (1 + G g),
//                   B_r = B0, transverse components zero,
//                   material tag C = 1 where g > 0, 0 elsewhere.
//
// Moments
//   M_n(t1, t2) = integral of W^n sin(theta) dtheta over the band [t1, t2]
//   T_n(ta, tb) = integral of S(t/T)^n dt over [ta, tb]            (n = 1..4)
//   Both have closed forms (finite cosine sums).  Next to the outer edge of
//   the window and next to the ends of the pulse the integrand vanishes like
//   a high power of the distance and the cosine sum cancels: the closed form
//   then loses relative accuracy without bound (README.md, "Why the closed
//   forms are guarded").  Three evaluations are therefore provided:
//     * ...ClosedForm  the cosine sum, with a measure of its cancellation;
//     * ...Gauss       a 16-point Gauss-Legendre rule in the distance from
//                      the edge, exact to rounding for these trigonometric
//                      polynomials, with full relative accuracy everywhere;
//     * the unsuffixed function: the closed form where it loses at most
//       8 bits (kMaxClosedFormCancellation), the Gauss evaluation elsewhere.
//       This is the reference value.
//
// Numbers, failure behaviour and independence: as in wind_profiles.hpp.

#ifndef AMPS_MHD_REFERENCE_SOLAR_CAP_DRIVER_HPP
#define AMPS_MHD_REFERENCE_SOLAR_CAP_DRIVER_HPP

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"

namespace AMPS::MHD::Reference::Solar {

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

/// Parameters of the boundary driver.
struct CapDriverParameters {
  double delta_u_m_s = 1.4e6;                   ///< DU: velocity amplitude [m s^-1]
  double compression = 2.0;                     ///< G: rho/rho0 - 1 = p/p0 - 1 at g = 1 [-]
  double duration_s = 3600.0;                   ///< T: duration of the pulse [s]
  double theta_core_rad = 0.4363323129985824;   ///< theta_c = 25 degrees [rad]
  double theta_edge_rad = 0.7853981633974483;   ///< theta_e = 45 degrees [rad]
};

/// Throws kInvalidInput unless 0 <= theta_c < theta_e <= pi, T > 0, G > -1
/// (positive density and pressure at g = 1) and DU is finite.
void ValidateDriver(const CapDriverParameters& driver);

/// Largest moment order with a closed form here.
constexpr int kMaxMomentOrder = 4;

/// Largest cancellation (bound of the terms / |result|) at which the closed
/// form of a moment is used by the unsuffixed functions: 2^8, i.e. at most 8
/// of the 64 significand bits are lost.
constexpr long double kMaxClosedFormCancellation = 256.0L;

// ---------------------------------------------------------------------------
// Point functions
// ---------------------------------------------------------------------------

/// Angular window W(theta) [-], theta in [0, pi].  Inside the taper it is
/// evaluated as sin^2[pi (theta_e - theta)/(2 (theta_e - theta_c))], which
/// keeps its relative accuracy next to theta_e.
long double CapWindow(const CapDriverParameters& driver, long double theta_rad);

/// Time profile S(y) = sin^2(pi y) for 0 < y < 1, exactly 0 otherwise [-].
long double CapTimeProfilePhase(long double y);

/// Time profile S(t / T) [-]; for t > T/2 it is evaluated from T - t, which
/// keeps its relative accuracy next to the end of the pulse.
long double CapTimeProfile(const CapDriverParameters& driver, long double t_s);

/// Modulation g(theta, t) = W(theta) S(t / T) [-].
long double CapModulation(const CapDriverParameters& driver, long double theta_rad,
                          long double t_s);

/// Prescribed state at the inner boundary.  Transverse components are zero.
struct InflowState {
  long double rho_kg_m3;  ///< rho0 (1 + G g) [kg m^-3]
  long double v_r_m_s;    ///< u0 + DU g [m s^-1]
  long double p_Pa;       ///< p0 (1 + G g) [Pa]
  long double b_r_T;      ///< B0 [T]
  long double tag;        ///< material tag C: 1 if g > 0, else 0 [-]
};

/// Inflow state for a modulation value g in [0, 1] (g = 0: undriven wind).
InflowState CapInflowState(const SolarParameters& params, const CapDriverParameters& driver,
                           long double g);

/// Inflow state at colatitude theta [rad] and time t [s].
InflowState CapInflowStateAt(const SolarParameters& params, const CapDriverParameters& driver,
                             long double theta_rad, long double t_s);

/// Peak density ratio rho/rho0 at g = 1: 1 + G, for any DU [-].
long double CapPeakDensityRatio(const CapDriverParameters& driver);

/// Peak pressure ratio p/p0 at g = 1: 1 + G, for any DU [-].
long double CapPeakPressureRatio(const CapDriverParameters& driver);

// ---------------------------------------------------------------------------
// Moments of the window and of the time profile
// ---------------------------------------------------------------------------

/// A closed-form value with a measure of how much it cancelled.
struct ClosedFormValue {
  long double value;         ///< the cosine sum
  /// (bound of the summed terms) / |value| >= 1; the relative rounding error
  /// of `value` is a few long double epsilons times this number.  Infinite
  /// if the value is zero while the terms are not.
  long double cancellation;
};

/// M_n = integral of W^n sin(theta) dtheta over [theta_min, theta_max] [-],
/// n = 1..4.  The band may lie anywhere in [0, pi] and straddle theta_c and
/// theta_e.  Reference value: closed form, guarded as described above.
long double WindowBandMoment(const CapDriverParameters& driver, int n,
                             long double theta_min_rad, long double theta_max_rad);

/// The same moment from the closed form alone (no guard).
ClosedFormValue WindowBandMomentClosedForm(const CapDriverParameters& driver, int n,
                                           long double theta_min_rad,
                                           long double theta_max_rad);

/// The same moment from the Gauss-Legendre rule alone (core part exact).
/// `refinement` >= 1 multiplies the number of panels (tests only).
long double WindowBandMomentGauss(const CapDriverParameters& driver, int n,
                                  long double theta_min_rad, long double theta_max_rad,
                                  int refinement = 1);

/// Band mean of W^n, M_n / (cos theta_min - cos theta_max) [-]; for a band of
/// zero width the limit W(theta_min)^n.
long double WindowBandMean(const CapDriverParameters& driver, int n,
                           long double theta_min_rad, long double theta_max_rad);

/// Integral of sin(theta) dtheta over the part of the band where W > 0
/// (theta < theta_e) [-]: the "n = 0" moment that the tagged flux needs.
long double WindowSupportBandMeasure(const CapDriverParameters& driver,
                                     long double theta_min_rad, long double theta_max_rad);

/// T_n = integral of S(t/T)^n dt over [t_a, t_b] [s], n = 1..4; the interval
/// may straddle 0 and T.  Reference value: closed form, guarded.
long double TimeProfileMoment(const CapDriverParameters& driver, int n, long double t_a_s,
                              long double t_b_s);

/// The same moment from the closed form alone (no guard).
ClosedFormValue TimeProfileMomentClosedForm(const CapDriverParameters& driver, int n,
                                            long double t_a_s, long double t_b_s);

/// The same moment from the Gauss-Legendre rule alone.
long double TimeProfileMomentGauss(const CapDriverParameters& driver, int n, long double t_a_s,
                                   long double t_b_s, int refinement = 1);

/// Length of the part of [t_a, t_b] inside the pulse (0 < t < T) [s].
long double TimeProfileSupportDuration(const CapDriverParameters& driver, long double t_a_s,
                                       long double t_b_s);

// ---------------------------------------------------------------------------
// Flux densities at r = r0
// ---------------------------------------------------------------------------

/// Flux densities of a purely radial state through the sphere r = r0
/// (normal +r).  Components of vectors are (r, theta, phi).
struct BoundaryFluxDensities {
  long double mass;              ///< rho v_r [kg m^-2 s^-1]
  long double radial_momentum;   ///< rho v_r^2 + p - B_r^2/(2 mu0) [Pa]
  long double fluid_energy;      ///< v_r (rho v_r^2/2 + gamma p/(gamma - 1)) [W m^-2]
  long double poynting;          ///< (E x B)_r / mu0 [W m^-2]; 0 for flow along the field
  long double potential_energy;  ///< Phi(r0) rho v_r [W m^-2]
  long double tagged_mass;       ///< C rho v_r [kg m^-2 s^-1]
  long double electric_field[3]; ///< E = -v x B [V m^-1]; 0 for flow along the field
};

/// Flux densities of a state at the inner boundary.  The electric field and
/// the Poynting flux are computed from the general expressions with the zero
/// transverse components of the state, not set by hand.
BoundaryFluxDensities FluxDensities(const SolarParameters& params, const InflowState& state);

/// Flux densities of the driven state for a modulation value g in [0, 1].
BoundaryFluxDensities CapFluxDensities(const SolarParameters& params,
                                       const CapDriverParameters& driver, long double g);

/// The flux densities as polynomials in g: flux(g) = sum_k coeff[k] g^k.
struct FluxPolynomials {
  long double mass[3];              ///< rho v_r, degree 2
  long double radial_momentum[4];   ///< rho v_r^2 + p - B_r^2/(2 mu0), degree 3
  long double fluid_energy[5];      ///< v_r (rho v_r^2/2 + gamma p/(gamma - 1)), degree 4
  long double potential_energy[3];  ///< Phi(r0) rho v_r, degree 2
};

/// Coefficients of the flux polynomials (README.md, "Boundary integrals").
FluxPolynomials CapFluxPolynomials(const SolarParameters& params,
                                   const CapDriverParameters& driver);

// ---------------------------------------------------------------------------
// Integrals through the inner boundary
// ---------------------------------------------------------------------------
// All of them are over the band [theta_min, theta_max] of the sphere r = r0
// (all of phi) and over the time interval [t_a, t_b]; use t_a = 0 for the
// integral "from the start of the run".

/// An energy split into the fluid part and the gravitational part.
struct EnergyThroughBoundary {
  long double fluid_J;      ///< integral of v_r (rho v_r^2/2 + gamma p/(gamma - 1)) r0^2 dOmega dt
  long double potential_J;  ///< integral of Phi(r0) rho v_r r0^2 dOmega dt
  long double total_J;      ///< fluid_J + potential_J
};

/// Excess mass: integral of (rho v_r - rho0 u0) r0^2 dOmega dt [kg].
long double CapExcessMass(const SolarParameters& params, const CapDriverParameters& driver,
                          long double theta_min_rad, long double theta_max_rad,
                          long double t_a_s, long double t_b_s);

/// Excess energy: integral of the difference of [fluid energy flux +
/// Phi(r0) rho v_r] between the driven and the undriven state, times r0^2 [J].
EnergyThroughBoundary CapExcessEnergy(const SolarParameters& params,
                                      const CapDriverParameters& driver,
                                      long double theta_min_rad, long double theta_max_rad,
                                      long double t_a_s, long double t_b_s);

/// Parcel mass: integral of C rho v_r r0^2 dOmega dt [kg].
long double CapParcelMass(const SolarParameters& params, const CapDriverParameters& driver,
                          long double theta_min_rad, long double theta_max_rad,
                          long double t_a_s, long double t_b_s);

/// Mass of the undriven wind through the band during the interval:
/// rho0 u0 r0^2 dOmega (t_b - t_a) [kg].
long double UndrivenMass(const SolarParameters& params, long double theta_min_rad,
                         long double theta_max_rad, long double t_a_s, long double t_b_s);

/// Energy of the undriven wind through the band during the interval [J].
EnergyThroughBoundary UndrivenEnergy(const SolarParameters& params, long double theta_min_rad,
                                     long double theta_max_rad, long double t_a_s,
                                     long double t_b_s);

}  // namespace AMPS::MHD::Reference::Solar

#endif  // AMPS_MHD_REFERENCE_SOLAR_CAP_DRIVER_HPP
