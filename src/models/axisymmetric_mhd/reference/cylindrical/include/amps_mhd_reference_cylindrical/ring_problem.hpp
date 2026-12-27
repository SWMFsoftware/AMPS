// amps_mhd_reference_cylindrical/ring_problem.hpp
//
// The magnetic-ring-1 verification problem (proposal v3, Section 12 item 2 and
// Appendix B2) solved with the independent cylindrical reference solver, and
// the comparison data derived from it:
//
//   * conservative integrals of the perturbation over 32 x 32 uniform (R, z)
//     bins of the window 1.15 <= R/r0 <= 1.65, 0.25 <= z/r0 <= 0.75;
//   * the time-integrated transport of energy (and, as diagnostics, mass and
//     z-momentum) through the two flank cylinders R = 1.34 r0 and R = 1.46 r0,
//     0.4 <= z/r0 <= 0.6, full 2 pi, normal pointing away from the ring;
//   * the reference's own consistency diagnostics.
//
// Problem (SI): uniform rho0, at rest, uniform axial field
// B_z0 = sqrt(mu0 rho0) vA, pressure p0 = rho0 a^2 / gamma; at t = 0 and at
// constant density p = p0 (1 + A exp(-[(R - R_c)^2 + (z - z_c)^2]/(2 sigma^2)));
// no gravity, no heating; evolve to t_end = t_end_factor * r0 / sqrt(a^2 + vA^2).
// The exterior of the computational domain is the unperturbed state; the
// domain must be large enough that the disturbance never reaches its boundary
// (monitored: boundary_max_rel_perturbation).

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_RING_PROBLEM_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_RING_PROBLEM_HPP

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/solver.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

/// Number of bin-integrated perturbation quantities and their order.
inline constexpr int kRingQuantities = 7;
enum RingQuantity {
  kRingPressure = 0,   ///< integral of (p - p0) dV            [Pa m^3 = J]
  kRingMomentumR = 1,  ///< integral of rho v_R dV             [kg m s^-1]
  kRingMomentumZ = 2,  ///< integral of rho v_z dV             [kg m s^-1]
  kRingFieldR = 3,     ///< integral of B_R dV                 [T m^3]
  kRingFieldZ = 4,     ///< integral of (B_z - B_z0) dV        [T m^3]
  kRingDensity = 5,    ///< integral of (rho - rho0) dV        [kg]
  kRingEnergy = 6      ///< integral of (E - E0) dV            [J]
};
/// Short names ("dp", "rho_vR", ...) and table column names with units.
const std::array<const char*, kRingQuantities>& RingQuantityNames();
const std::array<const char*, kRingQuantities>& RingQuantityColumns();

/// All inputs.  Lengths are given in units of r0; defaults are the
/// magnetic-ring-1 fixture of Appendix B2.
struct RingConfig {
  // ---- physics ----
  double r0_m = 1.0;                  ///< length unit r0 [m]
  double rho0_kg_m3 = 1.0;            ///< background density
  double alfven_speed_m_s = 1.0;      ///< vA, defines B_z0 = sqrt(mu0 rho0) vA
  double sound_speed_m_s = 1.5;       ///< a, defines p0 = rho0 a^2 / gamma
  double gamma = 5.0 / 3.0;           ///< adiabatic index
  double mu0_H_m = 1.25663706212e-6;  ///< permeability frozen by proposal Section 4
  double amplitude = 0.2;             ///< relative overpressure A at the ring centre
  double ring_r = 1.4;                ///< ring radius R_c / r0
  double ring_z = 0.5;                ///< ring height z_c / r0
  double sigma = 0.04;                ///< Gaussian standard deviation / r0
  double t_end_factor = 0.1;          ///< t_end = factor * r0 / sqrt(a^2 + vA^2)
  // ---- comparison geometry (units of r0) ----
  double window_r_lo = 1.15, window_r_hi = 1.65;
  double window_z_lo = 0.25, window_z_hi = 0.75;
  int bins_r = 32, bins_z = 32;
  double flank_inner_r = 1.34, flank_outer_r = 1.46;
  double flank_z_lo = 0.4, flank_z_hi = 0.6;
  // ---- numerics ----
  double r_min = 0.9, r_max = 1.9;    ///< domain / r0
  double z_min = 0.0, z_max = 1.0;
  int cells_per_r0 = 512;             ///< uniform cells per r0 in R and in z
  /// dt * alpha0 * (1/dr + 1/dz) with alpha0 the largest initial signal speed
  /// sqrt(a^2 max(1, 1 + A) + vA^2); must be in (0, 1].
  double cfl = 0.8;
  /// Number of equal time steps; 0 derives it from cfl.  (Separate temporal
  /// refinement: double it at fixed mesh.)
  std::int64_t steps = 0;
  int gauss_points = 6;               ///< initial-data quadrature, per direction
  int flank_panels = 40;              ///< Gauss panels along z on each flank
  int flank_gauss_points = 6;         ///< points per panel
  bool progress = false;              ///< progress lines on stderr
};

/// One comparison bin.
struct RingBin {
  int ir = 0, iz = 0;
  double r_lo_m = 0.0, r_hi_m = 0.0, z_lo_m = 0.0, z_hi_m = 0.0;
  double volume_m3 = 0.0;  ///< pi (r_hi^2 - r_lo^2)(z_hi - z_lo)
  std::array<double, kRingQuantities> integral{};
};

/// Transport through one flank over [0, t_end] and the full 2 pi, counted
/// positive along the normal that points away from the ring.
struct RingFlank {
  double r_m = 0.0;
  int normal_sign = 0;  ///< -1: normal is -R (inner flank); +1: normal is +R
  double energy_J = 0.0;
  double mass_kg = 0.0;
  double z_momentum_kg_m_s = 0.0;
  /// True if the flank coincides with cell faces; then the *_face values are
  /// the exact time integrals of the scheme's own numerical face fluxes.
  bool face_aligned = false;
  double energy_face_J = 0.0;
  double mass_face_kg = 0.0;
  double z_momentum_face_kg_m_s = 0.0;
};

struct RingResult {
  // derived physics
  double bz0_T = 0.0, p0_Pa = 0.0, e0_J_m3 = 0.0, fast_speed_m_s = 0.0;
  double t_end_s = 0.0;
  // mesh and time stepping
  GridSpec grid;
  std::int64_t steps = 0;
  double dt_s = 0.0;
  double cfl_initial = 0.0;       ///< dt alpha0 (1/dr + 1/dz), alpha0 analytic
  double max_cfl_observed = 0.0;  ///< with the measured alpha of each step
  double t_final_s = 0.0;
  int cells_per_bin_r = 0, cells_per_bin_z = 0;
  // comparison data
  std::vector<RingBin> bins;      ///< row order: ir outer, iz inner
  std::array<double, kRingQuantities> norm{};  ///< sum over bins of |integral|
  RingFlank flank_inner, flank_outer;
  // self-consistency diagnostics
  double max_rel_divergence = 0.0;
  double divergence_tolerance = 0.0;
  double mass_budget_rel = 0.0, z_momentum_budget_rel = 0.0;
  double r_momentum_budget_rel = 0.0, energy_budget_rel = 0.0;
  double roundoff_tolerance = 0.0;
  double boundary_max_rel_perturbation = 0.0;
  double boundary_tolerance = 0.0;
  double initial_window_dp_J = 0.0;        ///< bins of (p - p0) at t = 0, summed
  double initial_window_dp_exact_J = 0.0;  ///< the same integral in closed form
  double initial_window_dp_rel_error = 0.0;
  double initial_bin_operator_tolerance = 0.0;
  double z_mirror_asymmetry = 0.0;         ///< see RunRing
  Hydro4 totals_initial{}, totals_final{}, receipts{};
  double min_density_kg_m3 = 0.0, min_pressure_Pa = 0.0;
  double max_speed_m_s = 0.0;
  double wall_time_s = 0.0;
  /// Names of the self-checks that exceeded their tolerance (empty = all OK).
  std::vector<std::string> failed_checks;
};

/// Derived constants of a configuration.
double RingAxialField_T(const RingConfig& c);
double RingPressure_Pa(const RingConfig& c);
double RingEndTime_s(const RingConfig& c);

/// Validate `c`, build the aligned mesh and run the problem.  Throws
/// ReferenceError(kInvalidInput) for bad input or a mesh whose cell edges do
/// not coincide with the bin edges; other ReferenceErrors for run failures.
/// Self-check failures do not throw: they are listed in failed_checks.
RingResult RunRing(const RingConfig& c);

/// The mesh RunRing uses for `c` (throws like RunRing on misalignment).
GridSpec MakeRingGrid(const RingConfig& c);

/// Bin integrals of the perturbation for the solver's current state (the same
/// routine RunRing applies at t = 0 and at t_end).
std::vector<RingBin> ComputeRingBins(const RingConfig& c, Solver& solver);

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_RING_PROBLEM_HPP
