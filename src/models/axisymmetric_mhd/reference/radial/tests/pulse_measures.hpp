// pulse_measures.hpp -- the measurements shared by the self-tests and by the
// production ladder (tests only):
//   * the closed-form qualification (error against the exact sound pulse),
//   * the refinement ratios between nested grids,
//   * the size of the nonlinear part (eps against eps / 2),
//   * the edges of a response and the envelope given by the characteristics,
//   * the conservation of mass and of total energy by a response,
//   * the interpolation error of a grid, measured by decimating a finer one.
// Every number returned here is measured from runs of the library.

#ifndef AMPS_MHD_REFERENCE_RADIAL_PULSE_MEASURES_HPP
#define AMPS_MHD_REFERENCE_RADIAL_PULSE_MEASURES_HPP

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/model.hpp"
#include "amps_mhd_reference_radial/response.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "radial_test_support.hpp"
#include "sound_pulse_closed_form.hpp"

namespace amhd_radial_test {

namespace radial = AMPS::MHD::Reference::Radial;

/// Number of components of a response (d_rho, d_v, d_p).
inline constexpr int kComponents = 3;
/// Names of the components in the order used everywhere below.
inline constexpr const char* kComponentName[kComponents] = {"d_rho", "d_v", "d_p"};

// ---------------------------------------------------------------------------
// Gates and settings fixed by the brief or declared here before measuring
// ---------------------------------------------------------------------------

/// Gate of the closed-form qualification: maximum error of each component
/// relative to the largest exact value of that component.
inline constexpr long double kClosedFormGate = 1.0e-6L;
/// Gate of the refinement qualification: volume-weighted L1 difference
/// between the N and the 2N response relative to the L1 norm of the latter.
inline constexpr long double kRefinementGate = 1.0e-4L;
/// Gate of the interpolation error of the evaluator relative to the response
/// amplitude at the production resolution.
inline constexpr long double kInterpolationGate = 1.0e-6L;
/// Accepted window of a measured order of convergence of the fourth-order
/// scheme ("about 4").
inline constexpr long double kOrderLow = 3.5L;
inline constexpr long double kOrderHigh = 4.5L;

/// Relative amplitude of the pulse of the closed-form qualification.  The
/// nonlinear part of the response is about 12 eps of the amplitude (measured
/// by halving eps) and the rounding of the extended-precision background
/// about 4e-18 / eps (measured in the undisturbed part of the domain), so
/// 2e-9 keeps the first near 2.4e-8 and the second near 2e-9, both far below
/// the gate.
inline constexpr double kClosedFormAmplitude = 2.0e-9;
/// Distance travelled by the two sound pulses at the time of the comparison,
/// in half-widths w of the pulse: 6 w = 30 R_sun, three times the full width
/// 2 w of the support.
inline constexpr double kClosedFormTravelHalfWidths = 6.0;

/// Level, relative to the largest value of a component, above which a point
/// is counted as part of the response when its edges are located.
inline constexpr long double kEdgeThreshold = 1.0e-6L;
/// Width of the zones next to the two ends of the domain in which the
/// response is inspected for an influence of the boundaries, in solar radii.
inline constexpr double kEndZoneSolarRadii = 2.0;
/// Gate of the conservation check of a production response (mass and total
/// energy, see MeasureInvariants), declared before the first measurement.
/// The scheme is not conservative, so the two integrals are kept only to
/// truncation error; the gate is the one of the closed-form qualification.
inline constexpr long double kInvariantGate = 1.0e-6L;

/// The three components of a profile as an array of columns.
inline const std::vector<double>& Column(const radial::ResponseProfile& profile, int component) {
  switch (component) {
    case 0: return profile.d_density_kg_per_m3;
    case 1: return profile.d_velocity_m_per_s;
    default: return profile.d_pressure_pa;
  }
}

/// Largest absolute value of each component.
struct Amplitudes {
  long double value[kComponents] = {0.0L, 0.0L, 0.0L};
};

inline Amplitudes MeasureAmplitudes(const radial::ResponseProfile& profile) {
  Amplitudes amplitudes;
  for (int j = 0; j < kComponents; ++j) {
    for (const double v : Column(profile, j)) {
      if (std::fabs(v) > amplitudes.value[j]) amplitudes.value[j] = std::fabs(v);
    }
  }
  return amplitudes;
}

// ---------------------------------------------------------------------------
// Closed-form qualification
// ---------------------------------------------------------------------------

/// The exact sound pulse of a uniform parameter set (plain numbers only).
inline SoundPulse ExactPulseOf(const radial::Parameters& q) {
  SoundPulse exact;
  exact.density_kg_per_m3 = q.rho0_kg_per_m3;
  exact.pressure_pa = q.uniform_pressure_pa;
  exact.gamma = q.gamma;
  exact.relative_amplitude = q.pulse_relative_amplitude;
  exact.centre_m = q.pulse_centre_m;
  exact.half_width_m = q.pulse_half_width_m;
  return exact;
}

/// Number of points of the uniform (closed-form) domain that gives the same
/// spacing as `production_points` points on the production domain.  Returns
/// 0 if the spacing does not divide the uniform domain.
inline int UniformPointsWithSpacingOf(int production_points) {
  const radial::Parameters production = radial::WindParameters();
  const radial::Parameters uniform = radial::UniformParameters();
  const long double spacing =
      (static_cast<long double>(production.r_max_m) - production.r_min_m) /
      (production_points - 1);
  const long double length = static_cast<long double>(uniform.r_max_m) - uniform.r_min_m;
  const long double intervals = std::round(length / spacing);
  if (std::fabs(intervals * spacing - length) > 1.0e-12L * length) return 0;
  return static_cast<int>(intervals) + 1;
}

struct ClosedFormResult {
  int points = 0;                    ///< grid points of the uniform domain
  double relative_amplitude = 0.0;   ///< eps of the run
  double courant_number = 0.0;
  double final_time_s = 0.0;         ///< time of the comparison [s]
  long long steps = 0;
  double seconds = 0.0;              ///< wall time of the two runs [s]
  long double spacing_m = 0.0L;
  /// max |numerical - exact| / max |exact| of each component.
  long double max_error[kComponents] = {0.0L, 0.0L, 0.0L};
  /// Volume-weighted L1 norm of the error over that of the exact response.
  long double l1_error[kComponents] = {0.0L, 0.0L, 0.0L};
  /// Radius of the largest error of each component [m].
  long double r_of_max_error_m[kComponents] = {0.0L, 0.0L, 0.0L};
  /// Largest exact value of each component.
  long double exact_amplitude[kComponents] = {0.0L, 0.0L, 0.0L};
  /// Distance of the ingoing pulse from the inner end and of the outgoing
  /// pulse from the outer end at the final time [m].
  long double inner_margin_m = 0.0L;
  long double outer_margin_m = 0.0L;
  /// Radius of the grid points [m].
  std::vector<long double> r_m;
  /// |numerical - exact| / max |exact| of each component at every point.
  std::vector<long double> pointwise_error[kComponents];
  /// Radii of the six places at which the fourth derivative of the exact
  /// response jumps (edges of the entropy part and of the two sound pulses).
  long double kink_m[6] = {0.0L, 0.0L, 0.0L, 0.0L, 0.0L, 0.0L};
  /// The numerical response divided by eps (for the halving comparison).
  std::vector<long double> scaled[kComponents];
  /// The exact response divided by eps at the points.
  long double scaled_exact_amplitude[kComponents] = {0.0L, 0.0L, 0.0L};
};

/// Runs the uniform problem with the given number of points, pulse amplitude
/// and Courant number until both sound pulses have travelled
/// kClosedFormTravelHalfWidths half-widths, and compares the response with
/// the exact linear solution at every grid point.
inline ClosedFormResult MeasureClosedForm(int points, double relative_amplitude,
                                          double courant_number) {
  radial::Parameters q = radial::UniformParameters();
  q.pulse_relative_amplitude = relative_amplitude;
  const SoundPulse exact = ExactPulseOf(q);
  const long double c = exact.SoundSpeed();

  radial::RunControl control;
  control.number_of_points = points;
  control.courant_number = courant_number;
  control.final_time_s =
      static_cast<double>(kClosedFormTravelHalfWidths * q.pulse_half_width_m / c);

  ClosedFormResult result;
  result.points = points;
  result.relative_amplitude = relative_amplitude;
  result.courant_number = courant_number;
  result.final_time_s = control.final_time_s;
  const Stopwatch watch;
  const radial::ResponseProfile profile = radial::Response(q, control);
  result.seconds = watch.Seconds();
  result.steps = profile.number_of_steps;
  result.spacing_m = (static_cast<long double>(q.r_max_m) - q.r_min_m) / (points - 1);

  const long double t = control.final_time_s;
  const long double travel = c * t;
  result.inner_margin_m = (exact.centre_m - exact.half_width_m - travel) - q.r_min_m;
  result.outer_margin_m = q.r_max_m - (exact.centre_m + exact.half_width_m + travel);
  const long double edge_lo = exact.centre_m - exact.half_width_m;
  const long double edge_hi = exact.centre_m + exact.half_width_m;
  const long double kinks[6] = {edge_lo - travel, edge_hi - travel, edge_lo,
                                edge_hi,          edge_lo + travel, edge_hi + travel};
  for (int i = 0; i < 6; ++i) result.kink_m[i] = kinks[i];

  const std::size_t size = profile.r_m.size();
  std::vector<double> error[kComponents], reference[kComponents];
  result.r_m.assign(profile.r_m.begin(), profile.r_m.end());
  for (int j = 0; j < kComponents; ++j) {
    error[j].resize(size);
    reference[j].resize(size);
    result.scaled[j].resize(size);
    result.pointwise_error[j].resize(size);
  }
  for (std::size_t k = 0; k < size; ++k) {
    const long double r = profile.r_m[k];
    const long double exact_value[kComponents] = {exact.Density(r, t), exact.Velocity(r, t),
                                                  exact.Pressure(r, t)};
    for (int j = 0; j < kComponents; ++j) {
      const long double numerical = Column(profile, j)[k];
      const long double difference = std::fabs(numerical - exact_value[j]);
      error[j][k] = static_cast<double>(difference);
      result.pointwise_error[j][k] = difference;  // normalised below
      reference[j][k] = static_cast<double>(exact_value[j]);
      result.scaled[j][k] = numerical / relative_amplitude;
      if (difference > result.max_error[j]) {
        result.max_error[j] = difference;
        result.r_of_max_error_m[j] = r;
      }
      if (std::fabs(exact_value[j]) > result.exact_amplitude[j]) {
        result.exact_amplitude[j] = std::fabs(exact_value[j]);
      }
    }
  }
  for (int j = 0; j < kComponents; ++j) {
    for (long double& e : result.pointwise_error[j]) e /= result.exact_amplitude[j];
    result.max_error[j] /= result.exact_amplitude[j];
    result.l1_error[j] = radial::VolumeWeightedL1(profile.r_m, error[j]) /
                         radial::VolumeWeightedL1(profile.r_m, reference[j]);
    result.scaled_exact_amplitude[j] = result.exact_amplitude[j] / relative_amplitude;
  }
  return result;
}

/// Size of the nonlinear part of the closed-form run `full` from the run
/// `half` made on the same grid with half the pulse amplitude.  Writing the
/// response as R(eps) = eps L + eps^2 Q + ..., the responses per unit
/// amplitude differ by R(eps)/eps - R(eps/2)/(eps/2) = eps Q / 2, half of the
/// nonlinear part eps Q of R(eps)/eps.  Returned: twice the largest
/// difference, relative to the largest exact response per unit amplitude.
/// For a linear response it is zero.
inline void NonlinearPart(const ClosedFormResult& full, const ClosedFormResult& half,
                          long double nonlinear[kComponents]) {
  for (int j = 0; j < kComponents; ++j) {
    long double worst = 0.0L;
    for (std::size_t k = 0; k < full.scaled[j].size(); ++k) {
      const long double d = std::fabs(full.scaled[j][k] - half.scaled[j][k]);
      if (d > worst) worst = d;
    }
    nonlinear[j] = 2.0L * worst / full.scaled_exact_amplitude[j];
  }
}

// ---------------------------------------------------------------------------
// Refinement between nested grids
// ---------------------------------------------------------------------------

/// True if `fine` has 2 N - 1 points and contains the N points of `coarse`
/// bit for bit as its even points.
inline bool GridsNest(const radial::ResponseProfile& coarse, const radial::ResponseProfile& fine) {
  if (fine.r_m.size() != 2 * coarse.r_m.size() - 1) return false;
  for (std::size_t k = 0; k < coarse.r_m.size(); ++k) {
    if (coarse.r_m[k] != fine.r_m[2 * k]) return false;
  }
  return true;
}

struct RefinementResult {
  /// L1(coarse - fine) / L1(fine) on the coarse points, weight r^2 dr.
  long double ratio[kComponents] = {0.0L, 0.0L, 0.0L};
  /// max |coarse - fine| / max |fine| on the coarse points.
  long double max_ratio[kComponents] = {0.0L, 0.0L, 0.0L};
};

/// Compares two responses on the points of the coarser one (every second
/// point of the finer one).  The caller has checked GridsNest.
inline RefinementResult MeasureRefinement(const radial::ResponseProfile& coarse,
                                          const radial::ResponseProfile& fine) {
  RefinementResult result;
  const std::size_t size = coarse.r_m.size();
  for (int j = 0; j < kComponents; ++j) {
    std::vector<double> difference(size), fine_on_coarse(size);
    long double max_difference = 0.0L, max_fine = 0.0L;
    for (std::size_t k = 0; k < size; ++k) {
      const long double f = Column(fine, j)[2 * k];
      const long double d = static_cast<long double>(Column(coarse, j)[k]) - f;
      difference[k] = static_cast<double>(d);
      fine_on_coarse[k] = static_cast<double>(f);
      if (std::fabs(d) > max_difference) max_difference = std::fabs(d);
      if (std::fabs(f) > max_fine) max_fine = std::fabs(f);
    }
    result.ratio[j] = radial::VolumeWeightedL1(coarse.r_m, difference) /
                      radial::VolumeWeightedL1(coarse.r_m, fine_on_coarse);
    result.max_ratio[j] = max_difference / max_fine;
  }
  return result;
}

/// Diagnostic (e) of a production response: `full` is the response to the
/// pulse of amplitude eps, `half` the one to eps / 2 on the same grid.
/// Returns L1(full - 2 half) / L1(full) and max |full - 2 half| / max |full|.
/// For R(eps) = eps L + eps^2 Q + ... the difference full - 2 half is
/// eps^2 Q / 2: the quadratic part of the production response is twice the
/// returned number.
inline RefinementResult MeasureNonlinearPart(const radial::ResponseProfile& full,
                                             const radial::ResponseProfile& half) {
  RefinementResult result;
  const std::size_t size = full.r_m.size();
  for (int j = 0; j < kComponents; ++j) {
    std::vector<double> difference(size);
    long double max_difference = 0.0L, max_full = 0.0L;
    for (std::size_t k = 0; k < size; ++k) {
      const long double f = Column(full, j)[k];
      const long double d = f - 2.0L * static_cast<long double>(Column(half, j)[k]);
      difference[k] = static_cast<double>(d);
      if (std::fabs(d) > max_difference) max_difference = std::fabs(d);
      if (std::fabs(f) > max_full) max_full = std::fabs(f);
    }
    result.ratio[j] = radial::VolumeWeightedL1(full.r_m, difference) /
                      radial::VolumeWeightedL1(full.r_m, Column(full, j));
    result.max_ratio[j] = max_difference / max_full;
  }
  return result;
}

// ---------------------------------------------------------------------------
// Edges of the response and the envelope of the characteristics
// ---------------------------------------------------------------------------

struct Edges {
  long double trailing_m = 0.0L;  ///< innermost radius of the response [m]
  long double leading_m = 0.0L;   ///< outermost radius of the response [m]
};

/// Innermost and outermost grid point at which at least one component
/// exceeds `threshold` times its largest value.
inline Edges MeasureEdges(const radial::ResponseProfile& profile, long double threshold) {
  const Amplitudes amplitudes = MeasureAmplitudes(profile);
  Edges edges;
  bool found = false;
  for (std::size_t k = 0; k < profile.r_m.size(); ++k) {
    bool above = false;
    for (int j = 0; j < kComponents; ++j) {
      above = above || std::fabs(Column(profile, j)[k]) > threshold * amplitudes.value[j];
    }
    if (!above) continue;
    if (!found) edges.trailing_m = profile.r_m[k];
    edges.leading_m = profile.r_m[k];
    found = true;
  }
  return edges;
}

/// Envelope of the response from the characteristic speeds of the
/// equilibrium: the trailing edge follows dr/dt = v_q - c_q from r_c - w, the
/// leading edge dr/dt = v_q + c_q from r_c + w (linear theory; the entropy
/// part moves with v_q and stays between the two).  The two ordinary
/// differential equations are integrated with the classical Runge-Kutta
/// method in `steps` steps.
inline Edges CharacteristicEnvelope(const radial::Parameters& q, long double time_s,
                                    int steps = 20000) {
  const auto integrate = [&](long double r, long double sign) {
    const auto speed = [&](long double radius) {
      return radial::EquilibriumVelocityMPerS(q, radius) +
             sign * radial::EquilibriumSoundSpeedMPerS(q, radius);
    };
    const long double dt = time_s / steps;
    for (int i = 0; i < steps; ++i) {
      const long double k1 = speed(r);
      const long double k2 = speed(r + 0.5L * dt * k1);
      const long double k3 = speed(r + 0.5L * dt * k2);
      const long double k4 = speed(r + dt * k3);
      r += dt * (k1 + 2.0L * k2 + 2.0L * k3 + k4) / 6.0L;
    }
    return r;
  };
  Edges envelope;
  envelope.trailing_m =
      integrate(static_cast<long double>(q.pulse_centre_m) - q.pulse_half_width_m, -1.0L);
  envelope.leading_m =
      integrate(static_cast<long double>(q.pulse_centre_m) + q.pulse_half_width_m, +1.0L);
  return envelope;
}

/// Largest value of any component outside [envelope.trailing, envelope.leading],
/// relative to the largest value of that component: what the scheme leaks
/// beyond the domain of dependence of the pulse.
inline long double LargestOutside(const radial::ResponseProfile& profile, const Edges& envelope) {
  const Amplitudes amplitudes = MeasureAmplitudes(profile);
  long double worst = 0.0L;
  for (std::size_t k = 0; k < profile.r_m.size(); ++k) {
    if (profile.r_m[k] >= envelope.trailing_m && profile.r_m[k] <= envelope.leading_m) continue;
    for (int j = 0; j < kComponents; ++j) {
      const long double v = std::fabs(Column(profile, j)[k]) / amplitudes.value[j];
      if (v > worst) worst = v;
    }
  }
  return worst;
}

/// Largest value of any component within `distance_m` of the inner end and of
/// the outer end of the domain, relative to the largest value of that
/// component.  Exactly zero means that the two runs are still identical bit
/// for bit there: nothing of the pulse has arrived.
struct NearEnds {
  long double inner = 0.0L;
  long double outer = 0.0L;
};

inline NearEnds LargestNearEnds(const radial::ResponseProfile& profile, long double distance_m) {
  const Amplitudes amplitudes = MeasureAmplitudes(profile);
  NearEnds result;
  for (std::size_t k = 0; k < profile.r_m.size(); ++k) {
    const bool near_inner = profile.r_m[k] - profile.r_m.front() <= distance_m;
    const bool near_outer = profile.r_m.back() - profile.r_m[k] <= distance_m;
    if (!near_inner && !near_outer) continue;
    for (int j = 0; j < kComponents; ++j) {
      const long double v = std::fabs(Column(profile, j)[k]) / amplitudes.value[j];
      if (near_inner && v > result.inner) result.inner = v;
      if (near_outer && v > result.outer) result.outer = v;
    }
  }
  return result;
}

// ---------------------------------------------------------------------------
// Conservation of mass and of total energy by a response
// ---------------------------------------------------------------------------

/// The equations conserve mass and total energy:
///
///   d(rho)/dt + (1/r^2) d(r^2 rho v)/dr = 0,
///   d(E)/dt   + (1/r^2) d(r^2 v (E + p))/dr = Q(r),
///   E = p / (gamma - 1) + rho v^2 / 2 - rho GM / r   [J m^-3].
///
/// The run with the pulse and the run without it have the same heating and,
/// as long as the response has not reached an end of the domain, the same
/// fluxes through the two ends.  The differences of their mass and of their
/// energy therefore keep the initial values: zero for the mass (the pulse
/// changes the pressure only) and the integral of dp0 / (gamma - 1) for the
/// energy.  The integrals are trapezoidal sums with the weight r^2 (the
/// factor 4 pi is common to all of them and omitted).  The energy of the
/// unperturbed run is taken from the analytic equilibrium columns, from
/// which that run differs by its drift (below 1e-8, see equilibrium_drift).
struct Invariants {
  /// |integral of d_rho| / integral of |d_rho|.
  long double mass_defect = 0.0L;
  /// |integral of dE - integral of dp0 / (gamma - 1)| / the latter.
  long double energy_defect = 0.0L;
};

inline Invariants MeasureInvariants(const radial::ResponseProfile& profile) {
  const radial::Parameters& q = profile.parameters;
  const long double gamma = q.gamma;
  const long double gm = q.gm_m3_per_s2;
  const std::size_t n = profile.r_m.size();
  long double mass = 0.0L, mass_abs = 0.0L, energy = 0.0L, initial_energy = 0.0L;
  for (std::size_t k = 0; k < n; ++k) {
    const long double r = profile.r_m[k];
    const long double weight = (k == 0 || k + 1 == n ? 0.5L : 1.0L) * r * r;
    const long double rho_q = profile.equilibrium_density_kg_per_m3[k];
    const long double v_q = profile.equilibrium_velocity_m_per_s[k];
    const long double d_rho = profile.d_density_kg_per_m3[k];
    const long double d_v = profile.d_velocity_m_per_s[k];
    const long double d_p = profile.d_pressure_pa[k];
    // Change of the kinetic energy density, all orders kept:
    // (rho_q + d_rho) (v_q + d_v)^2 / 2 - rho_q v_q^2 / 2.
    const long double d_kinetic =
        0.5L * d_rho * (v_q + d_v) * (v_q + d_v) + 0.5L * rho_q * d_v * (2.0L * v_q + d_v);
    mass += weight * d_rho;
    mass_abs += weight * std::fabs(d_rho);
    energy += weight * (d_p / (gamma - 1.0L) + d_kinetic - d_rho * gm / r);
    initial_energy += weight * radial::PulsePressurePa(q, r) / (gamma - 1.0L);
  }
  Invariants result;
  result.mass_defect = std::fabs(mass) / mass_abs;
  result.energy_defect = std::fabs(energy - initial_energy) / initial_energy;
  return result;
}

// ---------------------------------------------------------------------------
// Interpolation error of a grid, by decimation of a nested finer one
// ---------------------------------------------------------------------------

/// The profile on every second point of `fine` (the same response sampled on
/// the coarser nested grid).
inline radial::ResponseProfile Decimate(const radial::ResponseProfile& fine) {
  radial::ResponseProfile coarse = fine;
  coarse.number_of_points = (fine.number_of_points + 1) / 2;
  std::vector<double>* const out[] = {&coarse.r_m,
                                      &coarse.d_density_kg_per_m3,
                                      &coarse.d_velocity_m_per_s,
                                      &coarse.d_pressure_pa,
                                      &coarse.equilibrium_density_kg_per_m3,
                                      &coarse.equilibrium_velocity_m_per_s,
                                      &coarse.equilibrium_pressure_pa};
  const std::vector<double>* const in[] = {&fine.r_m,
                                           &fine.d_density_kg_per_m3,
                                           &fine.d_velocity_m_per_s,
                                           &fine.d_pressure_pa,
                                           &fine.equilibrium_density_kg_per_m3,
                                           &fine.equilibrium_velocity_m_per_s,
                                           &fine.equilibrium_pressure_pa};
  for (int column = 0; column < 7; ++column) {
    out[column]->clear();
    for (std::size_t k = 0; k < in[column]->size(); k += 2) {
      out[column]->push_back((*in[column])[k]);
    }
  }
  return coarse;
}

/// Interpolation error of the evaluator on the grid of every second point of
/// `fine`: the response `fine` is sampled on that coarser grid, interpolated
/// back to the omitted points and compared with the values stored there.
/// Returns, per component, the largest difference relative to the largest
/// value of the component.
inline Amplitudes InterpolationErrorByDecimation(const radial::ResponseProfile& fine) {
  const radial::ResponseEvaluator evaluator(Decimate(fine));
  const Amplitudes amplitudes = MeasureAmplitudes(fine);
  Amplitudes error;
  for (std::size_t k = 1; k < fine.r_m.size(); k += 2) {
    const radial::ResponseValue value = evaluator.PointValue(fine.r_m[k]);
    const long double interpolated[kComponents] = {value.d_density_kg_per_m3,
                                                   value.d_velocity_m_per_s, value.d_pressure_pa};
    for (int j = 0; j < kComponents; ++j) {
      const long double d = std::fabs(interpolated[j] - Column(fine, j)[k]) / amplitudes.value[j];
      if (d > error.value[j]) error.value[j] = d;
    }
  }
  return error;
}

}  // namespace amhd_radial_test

#endif  // AMPS_MHD_REFERENCE_RADIAL_PULSE_MEASURES_HPP
