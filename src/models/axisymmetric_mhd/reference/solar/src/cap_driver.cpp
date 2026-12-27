// cap_driver.cpp -- Part R2: the boundary driver, its moments, the flux
// densities of the inflow state and their integrals through r = r0
// (formulas and derivations: README.md).
//
// Notation: theta_c, theta_e the core and edge colatitudes of the window,
// Delta = theta_e - theta_c, lambda = pi / Delta, s = theta_e - theta the
// distance from the outer edge, y = t / T the phase of the pulse.

#include "amps_mhd_reference_solar/cap_driver.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <string>

#include "solar_core.hpp"

namespace AMPS::MHD::Reference::Solar {

namespace {

using detail::Invalid;
using detail::Num;

/// Largest phase advance of the fastest harmonic across one Gauss panel
/// [rad].  The integrands are trigonometric polynomials whose fastest
/// harmonic has the angular frequency mu given below; with mu L <= 1.5 the
/// error of the 16-point rule is below (mu L)^32 (16!)^4 / (33 (32!)^3)
/// ~ 1e-49 of the panel width.
constexpr long double kMaxPanelPhase = 1.5L;

void RequireOrder(const char* where, int n) {
  if (n < 1 || n > kMaxMomentOrder) {
    Invalid(where, "moment order n = " + std::to_string(n) + " must be in 1.." +
                       std::to_string(kMaxMomentOrder));
  }
}

void RequireModulation(const char* where, long double g) {
  if (!(std::isfinite(g) && g >= 0.0L && g <= 1.0L)) {
    Invalid(where, "modulation g = " + Num(g) + " must lie in [0, 1]");
  }
}

/// Coefficients c_k, k = 0..n, of sin^(2n)(x) = sum_k c_k cos(2 k x):
///   c_0 = C(2n, n) / 4^n,   c_k = 2 (-1)^k C(2n, n - k) / 4^n.
/// The sum of |c_k| is 1 (it is cos^(2n) at 0).
std::array<long double, kMaxMomentOrder + 1> PowerCoefficients(int n) {
  // Row 2n of Pascal's triangle.
  std::array<long double, 2 * kMaxMomentOrder + 1> binomial{};
  binomial[0] = 1.0L;
  for (int row = 1; row <= 2 * n; ++row) {
    for (int j = row; j >= 1; --j) {
      binomial[static_cast<std::size_t>(j)] += binomial[static_cast<std::size_t>(j - 1)];
    }
  }
  const long double scale = std::ldexp(1.0L, -2 * n);  // 4^-n, exact
  std::array<long double, kMaxMomentOrder + 1> c{};
  c[0] = binomial[static_cast<std::size_t>(n)] * scale;
  for (int k = 1; k <= n; ++k) {
    const long double sign = k % 2 == 0 ? 1.0L : -1.0L;
    c[static_cast<std::size_t>(k)] =
        2.0L * sign * binomial[static_cast<std::size_t>(n - k)] * scale;
  }
  return c;
}

/// Number of equal Gauss panels for an interval of the given length and an
/// integrand whose fastest harmonic has angular frequency mu.
int PanelCount(const char* where, long double length, long double mu, int refinement) {
  const long double wanted = std::ceil(length * mu / kMaxPanelPhase);
  if (!(wanted * refinement <= kMaxGaussPanels)) {
    throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                         "more than " + std::to_string(kMaxGaussPanels) + " panels needed");
  }
  const int panels = wanted < 1.0L ? 1 : static_cast<int>(wanted);
  return panels * refinement;
}

/// A piece of the band inside the taper, expressed by the distance from the
/// outer edge: s in [s_lo, s_hi], 0 <= s_lo < s_hi <= Delta.
struct TaperPiece {
  bool present = false;
  long double s_lo = 0.0L;
  long double s_hi = 0.0L;
};

/// The decomposition of a band into the core part (W = 1) and the taper.
struct BandPieces {
  long double core = 0.0L;  ///< integral of sin(theta) over the part with theta <= theta_c
  TaperPiece taper;
};

BandPieces SplitBand(const CapDriverParameters& driver, long double t1, long double t2) {
  const long double theta_c = driver.theta_core_rad, theta_e = driver.theta_edge_rad;
  BandPieces pieces;
  if (t1 < theta_c) pieces.core = detail::CosDifference(t1, std::fmin(t2, theta_c));
  const long double tau1 = std::fmax(t1, theta_c), tau2 = std::fmin(t2, theta_e);
  if (tau1 < tau2) {
    pieces.taper.present = true;
    // Differences of binary64 numbers: exact in long double.
    pieces.taper.s_lo = theta_e - tau2;
    pieces.taper.s_hi = theta_e - tau1;
  }
  return pieces;
}

/// Closed form of the taper part of M_n and the bound of its terms.
///   W^n = sin^(2n)(lambda s / 2) = sum_k c_k cos(k lambda s),
///   sin(theta) = sin(theta_e - s),
///   cos(mu s) sin(theta_e - s) = [sin(theta_e + (mu - 1) s) + sin(theta_e - (mu + 1) s)] / 2,
///   integral of sin(beta + alpha s) ds over [s_lo, s_hi]
///       = 2 h sin(beta + alpha sbar) sinc(alpha h),  sbar the midpoint, h the half width.
/// Every term is bounded by |c_k| h per sine, so the sum of the bounds is
/// 2 h = s_hi - s_lo.
void TaperClosedForm(const CapDriverParameters& driver, int n, const TaperPiece& piece,
                     long double* value, long double* bound) {
  const long double theta_e = driver.theta_edge_rad;
  const long double lambda =
      kPi / (theta_e - static_cast<long double>(driver.theta_core_rad));
  const long double h = 0.5L * (piece.s_hi - piece.s_lo);
  const long double sbar = 0.5L * (piece.s_lo + piece.s_hi);
  const auto c = PowerCoefficients(n);
  long double sum = 0.0L;
  for (int k = 0; k <= n; ++k) {
    const long double mu = k * lambda;
    const long double term =
        std::sin(theta_e + (mu - 1.0L) * sbar) * detail::Sinc((mu - 1.0L) * h) +
        std::sin(theta_e - (mu + 1.0L) * sbar) * detail::Sinc((mu + 1.0L) * h);
    sum += c[static_cast<std::size_t>(k)] * term;
  }
  *value = h * sum;
  *bound = 2.0L * h;
}

/// Gauss evaluation of the taper part of M_n: integral over s of
/// sin^(2n)(lambda s / 2) sin(theta_e - s), positive integrand, nodes
/// relative to s_lo (which is exactly 0 for a band that ends at theta_e).
long double TaperGauss(const CapDriverParameters& driver, int n, const TaperPiece& piece,
                       int refinement) {
  const long double theta_e = driver.theta_edge_rad;
  const long double lambda =
      kPi / (theta_e - static_cast<long double>(driver.theta_core_rad));
  const auto integrand = [&](long double s) {
    const long double w = std::sin(0.5L * lambda * s);
    long double power = 1.0L;
    for (int j = 0; j < n; ++j) power *= w * w;
    return power * std::sin(theta_e - s);
  };
  // Fastest harmonic: cos(n lambda s) times sin(theta_e - s).
  const int panels = PanelCount("WindowBandMomentGauss", piece.s_hi - piece.s_lo,
                                n * lambda + 1.0L, refinement);
  return detail::GaussEqualPanels(integrand, piece.s_lo, piece.s_hi, panels);
}

/// The interval [t_a, t_b] clipped to the pulse [0, T].
struct ClippedInterval {
  bool present = false;
  long double t_lo = 0.0L;
  long double t_hi = 0.0L;
};

ClippedInterval ClipToPulse(const CapDriverParameters& driver, long double t_a,
                            long double t_b) {
  ClippedInterval clip;
  clip.t_lo = std::fmax(t_a, 0.0L);
  clip.t_hi = std::fmin(t_b, static_cast<long double>(driver.duration_s));
  clip.present = clip.t_lo < clip.t_hi;
  return clip;
}

/// sin^(2n)(pi y)  [-].
long double SinPower(long double y, int n) {
  const long double s = std::sin(kPi * y);
  long double power = 1.0L;
  for (int j = 0; j < n; ++j) power *= s * s;
  return power;
}

/// The coefficients of the mass flux and of the energy fluxes in g, shared
/// by the polynomial accessor and the boundary integrals.
FluxPolynomials BuildFluxPolynomials(const SolarParameters& params,
                                     const CapDriverParameters& driver) {
  const DerivedConstants d = Derive(params);
  ValidateDriver(driver);
  const long double rho0 = params.rho0_kg_m3, u0 = params.u0_m_s, gamma = params.gamma;
  const long double mu0 = params.mu0_H_m;
  const long double du = driver.delta_u_m_s, big_g = driver.compression;
  FluxPolynomials poly{};
  // A(g) = (1 + G g)(u0 + DU g) = a0 + a1 g + a2 g^2  [m s^-1]: rho v_r / rho0.
  const long double a0 = u0, a1 = big_g * u0 + du, a2 = big_g * du;
  poly.mass[0] = rho0 * a0;
  poly.mass[1] = rho0 * a1;
  poly.mass[2] = rho0 * a2;
  // Momentum: rho v_r^2 + p - B0^2/(2 mu0)
  //   = rho0 A(g)(u0 + DU g) + p0 (1 + G g) - B0^2/(2 mu0).
  poly.radial_momentum[0] = rho0 * a0 * u0 + d.p0_Pa - d.b0_T * d.b0_T / (2.0L * mu0);
  poly.radial_momentum[1] = rho0 * (a0 * du + a1 * u0) + d.p0_Pa * big_g;
  poly.radial_momentum[2] = rho0 * (a1 * du + a2 * u0);
  poly.radial_momentum[3] = rho0 * a2 * du;
  // Fluid energy: v_r (rho v_r^2/2 + gamma p/(gamma - 1))
  //   = A(g) [rho0 (u0 + DU g)^2/2 + gamma p0/(gamma - 1)] = A(g) (b0 + b1 g + b2 g^2).
  const long double b0 = 0.5L * rho0 * u0 * u0 + gamma * d.p0_Pa / (gamma - 1.0L);
  const long double b1 = rho0 * u0 * du;
  const long double b2 = 0.5L * rho0 * du * du;
  poly.fluid_energy[0] = a0 * b0;
  poly.fluid_energy[1] = a0 * b1 + a1 * b0;
  poly.fluid_energy[2] = a0 * b2 + a1 * b1 + a2 * b0;
  poly.fluid_energy[3] = a1 * b2 + a2 * b1;
  poly.fluid_energy[4] = a2 * b2;
  // Potential energy: Phi(r0) rho v_r = Phi(r0) rho0 A(g).
  for (int k = 0; k < 3; ++k) poly.potential_energy[k] = d.phi0_J_kg * poly.mass[k];
  return poly;
}

}  // namespace

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

void ValidateDriver(const CapDriverParameters& driver) {
  const char* where = "ValidateDriver";
  detail::RequireFinite(where, "delta_u_m_s", driver.delta_u_m_s);
  detail::RequirePositive(where, "duration_s", driver.duration_s);
  const long double theta_c = driver.theta_core_rad, theta_e = driver.theta_edge_rad;
  if (!(std::isfinite(theta_c) && std::isfinite(theta_e) && theta_c >= 0.0L &&
        theta_c < theta_e && theta_e <= kPi)) {
    Invalid(where, "window requires 0 <= theta_c < theta_e <= pi; got theta_c = " +
                       Num(theta_c) + ", theta_e = " + Num(theta_e));
  }
  if (!(std::isfinite(driver.compression) && driver.compression > -1.0)) {
    Invalid(where, "compression G = " + Num(driver.compression) + " must be finite and > -1");
  }
}

// ---------------------------------------------------------------------------
// Point functions
// ---------------------------------------------------------------------------

long double CapWindow(const CapDriverParameters& driver, long double theta_rad) {
  ValidateDriver(driver);
  detail::RequireBand("CapWindow", theta_rad, theta_rad);
  const long double theta_c = driver.theta_core_rad, theta_e = driver.theta_edge_rad;
  if (theta_rad <= theta_c) return 1.0L;
  if (theta_rad >= theta_e) return 0.0L;
  // cos[pi (theta - theta_c)/(2 Delta)] = sin[pi (theta_e - theta)/(2 Delta)].
  const long double s = std::sin(kPi * (theta_e - theta_rad) / (2.0L * (theta_e - theta_c)));
  return s * s;
}

long double CapTimeProfilePhase(long double y) {
  detail::RequireFinite("CapTimeProfilePhase", "y", y);
  if (!(y > 0.0L && y < 1.0L)) return 0.0L;
  // sin(pi y) = sin(pi (1 - y)); the smaller argument is the accurate one.
  const long double s = std::sin(kPi * (y <= 0.5L ? y : 1.0L - y));
  return s * s;
}

long double CapTimeProfile(const CapDriverParameters& driver, long double t_s) {
  ValidateDriver(driver);
  detail::RequireFinite("CapTimeProfile", "t", t_s);
  const long double duration = driver.duration_s;
  if (!(t_s > 0.0L && t_s < duration)) return 0.0L;
  // Phase measured from the nearer end of the pulse: T - t is exact for
  // binary64 arguments.
  const long double y = (2.0L * t_s <= duration ? t_s : duration - t_s) / duration;
  const long double s = std::sin(kPi * y);
  return s * s;
}

long double CapModulation(const CapDriverParameters& driver, long double theta_rad,
                          long double t_s) {
  return CapWindow(driver, theta_rad) * CapTimeProfile(driver, t_s);
}

InflowState CapInflowState(const SolarParameters& params, const CapDriverParameters& driver,
                           long double g) {
  RequireModulation("CapInflowState", g);
  ValidateDriver(driver);
  const DerivedConstants d = Derive(params);
  const long double compression = 1.0L + driver.compression * g;
  InflowState state{};
  state.rho_kg_m3 = params.rho0_kg_m3 * compression;
  state.v_r_m_s = params.u0_m_s + driver.delta_u_m_s * g;
  state.p_Pa = d.p0_Pa * compression;
  state.b_r_T = d.b0_T;
  state.tag = g > 0.0L ? 1.0L : 0.0L;
  return state;
}

InflowState CapInflowStateAt(const SolarParameters& params, const CapDriverParameters& driver,
                             long double theta_rad, long double t_s) {
  return CapInflowState(params, driver, CapModulation(driver, theta_rad, t_s));
}

long double CapPeakDensityRatio(const CapDriverParameters& driver) {
  ValidateDriver(driver);
  return 1.0L + driver.compression;
}

long double CapPeakPressureRatio(const CapDriverParameters& driver) {
  ValidateDriver(driver);
  return 1.0L + driver.compression;
}

// ---------------------------------------------------------------------------
// Moments of the window
// ---------------------------------------------------------------------------

ClosedFormValue WindowBandMomentClosedForm(const CapDriverParameters& driver, int n,
                                           long double theta_min_rad,
                                           long double theta_max_rad) {
  const char* where = "WindowBandMomentClosedForm";
  ValidateDriver(driver);
  RequireOrder(where, n);
  detail::RequireBand(where, theta_min_rad, theta_max_rad);
  const BandPieces pieces = SplitBand(driver, theta_min_rad, theta_max_rad);
  long double taper = 0.0L, bound = 0.0L;
  if (pieces.taper.present) TaperClosedForm(driver, n, pieces.taper, &taper, &bound);
  ClosedFormValue result{};
  result.value = pieces.core + taper;
  // The core part is a product of two sines (no cancellation); it counts
  // once in the bound.
  const long double total_bound = pieces.core + bound;
  if (total_bound == 0.0L) {
    result.cancellation = 1.0L;  // empty band or band outside the window: exact 0
  } else if (result.value == 0.0L) {
    result.cancellation = std::numeric_limits<long double>::infinity();
  } else {
    result.cancellation = total_bound / std::fabs(result.value);
  }
  return result;
}

long double WindowBandMomentGauss(const CapDriverParameters& driver, int n,
                                  long double theta_min_rad, long double theta_max_rad,
                                  int refinement) {
  const char* where = "WindowBandMomentGauss";
  ValidateDriver(driver);
  RequireOrder(where, n);
  detail::RequireBand(where, theta_min_rad, theta_max_rad);
  detail::RequireRefinement(where, refinement);
  const BandPieces pieces = SplitBand(driver, theta_min_rad, theta_max_rad);
  long double taper = 0.0L;
  if (pieces.taper.present) taper = TaperGauss(driver, n, pieces.taper, refinement);
  return pieces.core + taper;
}

long double WindowBandMoment(const CapDriverParameters& driver, int n,
                             long double theta_min_rad, long double theta_max_rad) {
  const ClosedFormValue closed =
      WindowBandMomentClosedForm(driver, n, theta_min_rad, theta_max_rad);
  // A value that is not positive although terms were summed has lost all its
  // digits; `cancellation` is then infinite or meaningless.
  if (closed.cancellation <= kMaxClosedFormCancellation && closed.value >= 0.0L) {
    return closed.value;
  }
  return WindowBandMomentGauss(driver, n, theta_min_rad, theta_max_rad);
}

long double WindowBandMean(const CapDriverParameters& driver, int n,
                           long double theta_min_rad, long double theta_max_rad) {
  const long double moment = WindowBandMoment(driver, n, theta_min_rad, theta_max_rad);
  const long double measure = detail::CosDifference(theta_min_rad, theta_max_rad);
  if (measure > 0.0L) return moment / measure;
  // Zero measure (zero width, or both bounds on the same pole): the limit.
  const long double w = CapWindow(driver, theta_min_rad);
  long double power = 1.0L;
  for (int j = 0; j < n; ++j) power *= w;
  return power;
}

long double WindowSupportBandMeasure(const CapDriverParameters& driver,
                                     long double theta_min_rad, long double theta_max_rad) {
  ValidateDriver(driver);
  detail::RequireBand("WindowSupportBandMeasure", theta_min_rad, theta_max_rad);
  const long double theta_e = driver.theta_edge_rad;
  if (!(theta_min_rad < theta_e)) return 0.0L;
  return detail::CosDifference(theta_min_rad, std::fmin(theta_max_rad, theta_e));
}

// ---------------------------------------------------------------------------
// Moments of the time profile
// ---------------------------------------------------------------------------

ClosedFormValue TimeProfileMomentClosedForm(const CapDriverParameters& driver, int n,
                                            long double t_a_s, long double t_b_s) {
  const char* where = "TimeProfileMomentClosedForm";
  ValidateDriver(driver);
  RequireOrder(where, n);
  detail::RequireTimeInterval(where, t_a_s, t_b_s);
  const ClippedInterval clip = ClipToPulse(driver, t_a_s, t_b_s);
  ClosedFormValue result{};
  if (!clip.present) {
    result.value = 0.0L;
    result.cancellation = 1.0L;
    return result;
  }
  const long double duration = driver.duration_s;
  // S^n = sin^(2n)(pi y) = sum_k c_k cos(2 pi k y), and
  // integral of cos(2 pi k y) dy over [ya, yb]
  //     = (yb - ya) cos(pi k (ya + yb)) sinc(pi k (yb - ya)).
  const long double width = (clip.t_hi - clip.t_lo) / duration;  // yb - ya
  const long double sum_y = (clip.t_lo + clip.t_hi) / duration;  // ya + yb
  const auto c = PowerCoefficients(n);
  long double sum = 0.0L;
  for (int k = 0; k <= n; ++k) {
    sum += c[static_cast<std::size_t>(k)] * std::cos(kPi * k * sum_y) *
           detail::Sinc(kPi * k * width);
  }
  result.value = duration * width * sum;
  // Each term is bounded by |c_k| T (yb - ya) and the |c_k| sum to 1.
  const long double bound = duration * width;
  result.cancellation = result.value == 0.0L ? std::numeric_limits<long double>::infinity()
                                             : bound / std::fabs(result.value);
  return result;
}

long double TimeProfileMomentGauss(const CapDriverParameters& driver, int n, long double t_a_s,
                                   long double t_b_s, int refinement) {
  const char* where = "TimeProfileMomentGauss";
  ValidateDriver(driver);
  RequireOrder(where, n);
  detail::RequireTimeInterval(where, t_a_s, t_b_s);
  detail::RequireRefinement(where, refinement);
  const ClippedInterval clip = ClipToPulse(driver, t_a_s, t_b_s);
  if (!clip.present) return 0.0L;
  const long double duration = driver.duration_s;
  const long double half = 0.5L * duration;
  const auto integrand = [n](long double y) { return SinPower(y, n); };
  const long double mu = 2.0L * n * kPi;  // fastest harmonic cos(2 pi n y)
  long double total = 0.0L;
  // First half of the pulse, in the phase y = t/T measured from its start.
  if (clip.t_lo < half) {
    const long double y_lo = clip.t_lo / duration;
    const long double y_hi = std::fmin(clip.t_hi, half) / duration;
    total += detail::GaussEqualPanels(integrand, y_lo, y_hi,
                                      PanelCount(where, y_hi - y_lo, mu, refinement));
  }
  // Second half, in the phase 1 - y = (T - t)/T measured from its end
  // (S is symmetric about y = 1/2); T - t is exact for binary64 arguments.
  if (clip.t_hi > half) {
    const long double y_lo = (duration - clip.t_hi) / duration;
    const long double y_hi = (duration - std::fmax(clip.t_lo, half)) / duration;
    total += detail::GaussEqualPanels(integrand, y_lo, y_hi,
                                      PanelCount(where, y_hi - y_lo, mu, refinement));
  }
  return duration * total;
}

long double TimeProfileMoment(const CapDriverParameters& driver, int n, long double t_a_s,
                              long double t_b_s) {
  const ClosedFormValue closed = TimeProfileMomentClosedForm(driver, n, t_a_s, t_b_s);
  if (closed.cancellation <= kMaxClosedFormCancellation && closed.value >= 0.0L) {
    return closed.value;
  }
  return TimeProfileMomentGauss(driver, n, t_a_s, t_b_s);
}

long double TimeProfileSupportDuration(const CapDriverParameters& driver, long double t_a_s,
                                       long double t_b_s) {
  ValidateDriver(driver);
  detail::RequireTimeInterval("TimeProfileSupportDuration", t_a_s, t_b_s);
  const ClippedInterval clip = ClipToPulse(driver, t_a_s, t_b_s);
  return clip.present ? clip.t_hi - clip.t_lo : 0.0L;
}

// ---------------------------------------------------------------------------
// Flux densities at r = r0
// ---------------------------------------------------------------------------

BoundaryFluxDensities FluxDensities(const SolarParameters& params, const InflowState& state) {
  const DerivedConstants d = Derive(params);
  const long double gamma = params.gamma, mu0 = params.mu0_H_m;
  // Vectors in components (r, theta, phi); the transverse ones are zero.
  const long double v[3] = {state.v_r_m_s, 0.0L, 0.0L};
  const long double b[3] = {state.b_r_T, 0.0L, 0.0L};
  BoundaryFluxDensities flux{};
  // E = -v x B.
  flux.electric_field[0] = -(v[1] * b[2] - v[2] * b[1]);
  flux.electric_field[1] = -(v[2] * b[0] - v[0] * b[2]);
  flux.electric_field[2] = -(v[0] * b[1] - v[1] * b[0]);
  // Radial Poynting flux (E x B)_r / mu0.
  flux.poynting = (flux.electric_field[1] * b[2] - flux.electric_field[2] * b[1]) / mu0;
  const long double rho = state.rho_kg_m3, vr = state.v_r_m_s, p = state.p_Pa;
  flux.mass = rho * vr;
  // Radial component of the total stress: rho v_r v_r + p + B^2/(2 mu0) - B_r B_r/mu0.
  const long double b_squared = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
  flux.radial_momentum = rho * vr * vr + p + b_squared / (2.0L * mu0) - b[0] * b[0] / mu0;
  flux.fluid_energy = vr * (0.5L * rho * vr * vr + gamma * p / (gamma - 1.0L));
  flux.potential_energy = d.phi0_J_kg * flux.mass;
  flux.tagged_mass = state.tag * flux.mass;
  return flux;
}

BoundaryFluxDensities CapFluxDensities(const SolarParameters& params,
                                       const CapDriverParameters& driver, long double g) {
  return FluxDensities(params, CapInflowState(params, driver, g));
}

FluxPolynomials CapFluxPolynomials(const SolarParameters& params,
                                   const CapDriverParameters& driver) {
  return BuildFluxPolynomials(params, driver);
}

// ---------------------------------------------------------------------------
// Integrals through the inner boundary
// ---------------------------------------------------------------------------
// With g = W(theta) S(t/T) the integral of g^k over the band and the interval
// factorises: 2 pi r0^2 M_k T_k.  A flux polynomial sum_k c_k g^k therefore
// integrates to 2 pi r0^2 sum_k c_k M_k T_k; the k = 0 term is the undriven
// wind and is removed from the excess integrals.

long double CapExcessMass(const SolarParameters& params, const CapDriverParameters& driver,
                          long double theta_min_rad, long double theta_max_rad,
                          long double t_a_s, long double t_b_s) {
  const FluxPolynomials poly = BuildFluxPolynomials(params, driver);
  const long double r0 = params.r0_m;
  long double sum = 0.0L;
  for (int k = 1; k <= 2; ++k) {
    sum += poly.mass[k] * WindowBandMoment(driver, k, theta_min_rad, theta_max_rad) *
           TimeProfileMoment(driver, k, t_a_s, t_b_s);
  }
  return 2.0L * kPi * r0 * r0 * sum;
}

EnergyThroughBoundary CapExcessEnergy(const SolarParameters& params,
                                      const CapDriverParameters& driver,
                                      long double theta_min_rad, long double theta_max_rad,
                                      long double t_a_s, long double t_b_s) {
  const FluxPolynomials poly = BuildFluxPolynomials(params, driver);
  const long double r0 = params.r0_m;
  long double fluid = 0.0L, potential = 0.0L;
  for (int k = 1; k <= 4; ++k) {
    const long double moment = WindowBandMoment(driver, k, theta_min_rad, theta_max_rad) *
                               TimeProfileMoment(driver, k, t_a_s, t_b_s);
    fluid += poly.fluid_energy[k] * moment;
    if (k <= 2) potential += poly.potential_energy[k] * moment;
  }
  const long double area = 2.0L * kPi * r0 * r0;
  EnergyThroughBoundary energy{};
  energy.fluid_J = area * fluid;
  energy.potential_J = area * potential;
  energy.total_J = energy.fluid_J + energy.potential_J;
  return energy;
}

long double CapParcelMass(const SolarParameters& params, const CapDriverParameters& driver,
                          long double theta_min_rad, long double theta_max_rad,
                          long double t_a_s, long double t_b_s) {
  const FluxPolynomials poly = BuildFluxPolynomials(params, driver);
  const long double r0 = params.r0_m;
  // C = 1 where W > 0 and S > 0: the k = 0 term is integrated over the
  // supports only.
  long double sum = poly.mass[0] *
                    WindowSupportBandMeasure(driver, theta_min_rad, theta_max_rad) *
                    TimeProfileSupportDuration(driver, t_a_s, t_b_s);
  for (int k = 1; k <= 2; ++k) {
    sum += poly.mass[k] * WindowBandMoment(driver, k, theta_min_rad, theta_max_rad) *
           TimeProfileMoment(driver, k, t_a_s, t_b_s);
  }
  return 2.0L * kPi * r0 * r0 * sum;
}

long double UndrivenMass(const SolarParameters& params, long double theta_min_rad,
                         long double theta_max_rad, long double t_a_s, long double t_b_s) {
  detail::RequireTimeInterval("UndrivenMass", t_a_s, t_b_s);
  return WindMassFlux(params, theta_min_rad, theta_max_rad) * (t_b_s - t_a_s);
}

EnergyThroughBoundary UndrivenEnergy(const SolarParameters& params, long double theta_min_rad,
                                     long double theta_max_rad, long double t_a_s,
                                     long double t_b_s) {
  detail::RequireTimeInterval("UndrivenEnergy", t_a_s, t_b_s);
  const DerivedConstants d = Derive(params);
  const long double rho0 = params.rho0_kg_m3, u0 = params.u0_m_s, gamma = params.gamma;
  const long double r0 = params.r0_m;
  const long double weight =
      r0 * r0 * BandSolidAngle(theta_min_rad, theta_max_rad) * (t_b_s - t_a_s);  // [m^2 s]
  EnergyThroughBoundary energy{};
  energy.fluid_J = u0 * (0.5L * rho0 * u0 * u0 + gamma * d.p0_Pa / (gamma - 1.0L)) * weight;
  energy.potential_J = d.phi0_J_kg * rho0 * u0 * weight;
  energy.total_J = energy.fluid_J + energy.potential_J;
  return energy;
}

}  // namespace AMPS::MHD::Reference::Solar
