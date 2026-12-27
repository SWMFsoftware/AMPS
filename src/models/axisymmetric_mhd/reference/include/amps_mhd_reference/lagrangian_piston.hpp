// amps_mhd_reference/lagrangian_piston.hpp
//
// Independent Lagrangian gas-dynamics reference for the planar piston tests
// of proposal v3, Section 9.3 items 1-2 (and the analytic check of 9.2).
//
// Governing equations (planar, ideal gamma-law gas, no magnetic field; the
// strictly parallel-field case adds the constant magnetic stress and energy
// analytically on the caller's side).  Mass coordinate m [kg m^-2] = mass per
// unit area measured from the piston, increasing away from it:
//     d tau/dt = d v/dm,        tau = 1/rho              [m^3 kg^-1]
//     d v/dt   = -d p/dm                                  [m s^-1]
//     d e/dt   = -d (p v)/dm,   e = p tau/(gamma-1) + v^2/2   [J kg^-1]
// v is the LABORATORY velocity; positions are laboratory positions x [m].
// Cell lab faces move with the contact velocity of the face Riemann problem:
//     d x_{j+1/2}/dt = u*_{j+1/2}.
//
// Discretisation (documented in README.md):
//   * uniform mass intervals dm = rho1 * 2e9 m / intervals_per_2e9;
//   * cell averages of (tau, v, e); primitive (tau, v, p) reconstruction that
//     is piecewise linear in m, limited in the CHARACTERISTIC variables of the
//     Lagrangian system (entropy wave dp + C^2 dtau, acoustic waves dp +/- C dv,
//     C = rho a) with the van Leer harmonic limiter;
//   * face fluxes (-u*, p*, p* u*) from the exact Riemann solver;
//   * piston face: exact one-sided Riemann problem with contact velocity w(t);
//   * time integration: three-stage, third-order SSP Runge-Kutta
//     (Shu-Osher), written in increment form so that a cell with zero flux
//     divergence is reproduced bitwise;
//   * far boundary: the exact stationary upstream state; the run refuses to
//     continue before any disturbance could reach the last cells.
//
// Units: SI throughout.  Frame: laboratory; the piston starts at x = 0.

#ifndef AMPS_MHD_REFERENCE_LAGRANGIAN_PISTON_HPP
#define AMPS_MHD_REFERENCE_LAGRANGIAN_PISTON_HPP

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference/planar_jump.hpp"

namespace AMPS::MHD::Reference {

/// Output schema identifier written as "# schema=..." in every file.
constexpr const char* kLagrangianPistonSchema = "amhd-lagrangian-reference-1";

/// Length of ambient gas that defines the resolution unit (Section 9.3 item 2:
/// "uniform mass intervals per initial 2e9 m").
constexpr double kResolutionReferenceLength_m = 2.0e9;

/// Section 9.1 default ambient sound speed a1 = U = 1400 km/s.
constexpr double kDefaultAmbientSoundSpeed_m_s = 1.4e6;

/// Run configuration (SI).  Defaults are the Section 9.1 / 9.3 values.
struct LagrangianPistonConfig {
  double piston_speed_m_s = 1.4e6;  ///< U, final piston speed
  double gamma = 5.0 / 3.0;
  double rho1_kg_m3 = 1.0e-17;      ///< ambient density
  /// Ambient pressure; default rho1 a1^2/gamma with a1 = 1.4e6 m/s.
  double p1_Pa = 1.0e-17 * 1.4e6 * 1.4e6 / (5.0 / 3.0);
  /// Ramp duration T_r [s]; 0 selects the sudden start (w = U for t >= 0).
  /// Ramp: w = U sin^2(pi t/(2 T_r)) for t <= T_r, w = U afterwards.
  double ramp_s = 40.0;
  double t_end_s = 180.0;
  double front_t1_s = 135.0;        ///< first front-measurement time
  double front_t2_s = 180.0;        ///< second front-measurement time
  double domain_m = 6.0e8;          ///< initial Lagrangian domain length
  std::int64_t intervals_per_2e9 = 25600;
  /// Courant number with respect to the largest Lagrangian wave speed
  /// (rho a in cells, shock mass flux and star impedance at the piston).
  /// Default 0.4: inside the forward-Euler TVD limit 0.5 of a slope-limited
  /// MUSCL update, which SSP-RK3 preserves.
  double cfl = 0.4;
  /// Extra factor on the time step (1, or 0.5 for the temporal refinement of
  /// Section 9.3 item 2).  Effective Courant number = cfl * dt_factor.
  double dt_factor = 1.0;
  FrontLocatorOptions front_options;  ///< used at front_t1_s and front_t2_s
  bool progress = false;              ///< print progress lines to stderr
};

/// One front measurement.
struct LagrangianFrontRecord {
  double time_s = 0.0;
  bool ok = false;
  double position_m = 0.0;  ///< NaN when !ok
  std::string error;        ///< ReferenceError text when !ok
  LeadingFront detail;
};

/// Result of a run: final profile at t_end plus scalar diagnostics.
struct LagrangianPistonResult {
  std::size_t cells = 0;
  double dm_kg_m2 = 0.0;
  std::int64_t steps = 0;
  double t_final_s = 0.0;
  double min_dt_s = 0.0;
  double max_dt_s = 0.0;

  // Final profile, one entry per Lagrangian cell, piston outward (lab frame).
  std::vector<double> x_left_m, x_right_m;
  std::vector<double> mass_kg_m2, momentum_kg_m_s_m2, energy_J_m2;
  std::vector<double> rho_kg_m3, v_m_s, p_Pa;

  // Piston.
  double wall_position_exact_m = 0.0;       ///< analytic x_w(t_end)
  double wall_position_integrated_m = 0.0;  ///< RK-integrated wall face
  double wall_work_J_m2 = 0.0;              ///< integral of w p_wall dt
  double wall_impulse_Pa_s = 0.0;           ///< integral of p_wall dt
  double wall_pressure_final_Pa = 0.0;      ///< p_wall at the last stage-1 evaluation
  double far_impulse_Pa_s = 0.0;            ///< integral of p_far dt (= p1 t)
  double far_work_J_m2 = 0.0;               ///< integral of u_far p_far dt (= 0)

  // Fronts (Section 9.3 item 3 rule, LocateLeadingFront).
  LagrangianFrontRecord front1, front2;
  double front_speed_m_s = 0.0;  ///< (x2 - x1)/(t2 - t1); NaN if a front failed

  // Causal buffer at t_end and its minimum over the run.
  std::int64_t front_cell = -1;          ///< largest disturbed cell index
  double far_buffer_m = 0.0;             ///< x_far - right face of front_cell
  std::int64_t far_buffer_cells = 0;
  std::int64_t min_far_buffer_cells = 0;

  // Self-consistency (relative; tolerance below).
  double geometric_consistency_max_rel = 0.0;  ///< max |dx - dm tau|/(dm tau)
  double wall_position_rel_error = 0.0;        ///< |integrated - exact|/exact
  double mass_budget_rel = 0.0;      ///< |sum rho dx - M0|/M0 (lab mass)
  double volume_budget_rel = 0.0;    ///< |sum dm tau - (x_far - x_wall)|/L0
  double momentum_budget_rel = 0.0;  ///< |P - (I_wall - I_far)|/scale
  double energy_budget_rel = 0.0;    ///< |E - E0 - (W_wall - W_far)|/scale
  double roundoff_tolerance = 0.0;   ///< kRoundoffUlpsPerStep * steps * eps
  double total_mass_kg_m2 = 0.0;
  double initial_energy_J_m2 = 0.0;
  double final_energy_J_m2 = 0.0;
  double final_momentum_kg_m_s_m2 = 0.0;

  // Riemann-solver statistics.
  std::int64_t riemann_solves = 0;
  std::int64_t riemann_trivial = 0;
  std::int64_t riemann_newton_iterations = 0;
  int riemann_max_iterations = 0;

  double wall_time_s = 0.0;
};

/// Rounding allowance per time step used for the budget and geometric
/// tolerances: each step rounds every updated cell quantity a few times
/// (flux difference, scaling, accumulation), so the relative drift of a sum
/// of positive cell quantities is bounded by ~3 eps per step; 8 leaves margin.
constexpr double kRoundoffUlpsPerStep = 8.0;

/// Run the reference.  Throws ReferenceError on invalid configuration,
/// non-physical states, Riemann failures, causal-buffer exhaustion or
/// internal-consistency violations.  A front that cannot be located is NOT
/// thrown: it is recorded in front1/front2 (ok = false) so the profile can
/// still be written for diagnosis; callers must treat it as a failure.
LagrangianPistonResult RunLagrangianPiston(const LagrangianPistonConfig& config);

/// Piston velocity w(t) and exact displacement x_w(t) of a configuration.
double PistonVelocity_m_s(const LagrangianPistonConfig& config, double t_s);
double PistonDisplacement_m(const LagrangianPistonConfig& config, double t_s);

// ---------------------------------------------------------------------------
// Output file (schema amhd-lagrangian-reference-1)
// ---------------------------------------------------------------------------

struct MetadataEntry {
  std::string key;
  std::string value;
};

/// Column names of the per-cell table, in order.
const std::array<const char*, 8>& LagrangianPistonColumns();

/// Metadata lines for a finished run.  `build_identity` entries (source
/// digest, compiler, ...) are appended verbatim.
std::vector<MetadataEntry> DescribeLagrangianPistonRun(
    const LagrangianPistonConfig& config, const LagrangianPistonResult& result,
    const std::vector<MetadataEntry>& build_identity);

/// Write "# key=value" metadata, a tab-separated header and one %.17g row per
/// cell.  Written to "<path>.partial" and renamed on success.  Refuses
/// (kIo) to replace an existing file unless overwrite is true.
void WriteLagrangianPistonFile(const std::string& path,
                               const std::vector<MetadataEntry>& metadata,
                               const LagrangianPistonResult& result,
                               bool overwrite);

/// Parsed output file.
struct LagrangianPistonFile {
  std::vector<MetadataEntry> metadata;
  std::vector<std::array<double, 8>> rows;
  /// Value of a metadata key; throws kIo if absent.
  const std::string& Get(const std::string& key) const;
  /// Numeric value of a metadata key; throws kIo if absent or unparsable.
  double GetDouble(const std::string& key) const;
  bool Has(const std::string& key) const;
};

/// Strict reader: checks the schema line, the exact column header, the
/// column count and full numeric parsing of every row.  Throws kIo.
LagrangianPistonFile ReadLagrangianPistonFile(const std::string& path);

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_LAGRANGIAN_PISTON_HPP
