// amps_mhd/analysis/planar_metrics.hpp
//
// Scoring operators for planar columns (proposal §§9.2, 9.3, 10).  These
// functions only READ a completed column; analysis failure never modifies
// the plasma state.  Units: every scaled error is a conserved cell average
// divided by its §10 unit (d, du, du, du, B*, B*, p*).
#pragma once

#include <array>
#include <string>
#include <vector>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Analysis {

// ---------------------------------------------------------------------------
// §10 frozen step score
// ---------------------------------------------------------------------------
struct StepScore {
  // Profile L1: sum over components and cells of |error|/unit * dx / L.
  double profile_l1 = 0.0;
  // Local maximum of |error|/unit over components and cell centers farther
  // than `exclusion_m` from the exact jump (strictly greater distance).
  double local_max = 0.0;
  int local_cell = -1;
  int local_component = -1;
  double local_x_m = 0.0;     // lab position of the worst cell center
  double local_signed = 0.0;  // signed scaled error of the worst entry
  std::string local_side;     // "left" (x < jump) or "right" (x > jump)
  // Same maximum restricted to each side.
  double local_max_left = 0.0, local_max_right = 0.0;
  // Density midpoint: |x_numerical - x_exact| / dx; crossings counted.
  // +infinity when no crossing was found (midpoint_crossings == 0).
  double midpoint_cells = 0.0;
  int midpoint_crossings = 0;
  // Max over all cells of |p - p_right| / p* (meaningful for the contact).
  double contact_pressure_defect = 0.0;
  // Max over components of the ledger closure (see LedgerRow).
  double conservation_residual = 0.0;
  // Max over components of |inflow - V t (U_L - U_R)| / (L unit).
  double boundary_error = 0.0;
};

// Score a fixed-grid step column at its current time against the exact
// translated step: jump at x0 + V t (lab coordinates; the column's origin_m is
// honoured).  A translating grid is refused with Code::unsupported: the
// frozen §10 score is defined on the fixed grid only.
Result<StepScore> ScoreStep(const PlanarColumn& column, const Planar::StepProblem& problem,
                            const Planar::Units& units, double exclusion_m);

// Signed scaled errors of every cell (for profile archives).
struct ProfileRow {
  double x_m = 0.0;
  std::array<double, kComponents> signed_error{};  // (numerical - exact)/unit
};
std::vector<ProfileRow> StepErrorProfile(const PlanarColumn& column,
                                         const Planar::StepProblem& problem,
                                         const Planar::Units& units);

// ---------------------------------------------------------------------------
// Pistons
// ---------------------------------------------------------------------------
// Exact sudden-start solution (supplied by the independent oracle).
struct SuddenExact {
  double shock_speed_m_s = 0.0;  // M a1
  double rho2 = 0.0, p2 = 0.0;   // downstream state (velocity = U)
};

// Exact cell integrals of the sudden-start similarity solution on the
// column's current (translated) cells: uniform downstream state between the
// wall and x_s = M a1 t, ambient beyond; exact cut-cell fraction.
std::vector<std::array<double, kComponents>> SuddenExactCells(const PlanarColumn& column,
                                                              const Planar::PistonProblem& p,
                                                              const SuddenExact& exact);

// §9.2 wall-heating diagnostic.
struct WallHeating {
  double local_max = 0.0;  // max scaled conserved error outside +-exclusion of the exact shock
  int local_cell = -1;
  int local_component = -1;
  double local_distance_from_wall_m = 0.0;
  double integrated_abs = 0.0;  // sum over scored cells/components of |err| dx / L
  // Wall cell (cell 0) signed errors.
  double wall_density_rel = 0.0;   // (rho - rho2)/rho2
  double wall_pressure_rel = 0.0;  // (p - p2)/p2
  double wall_entropy_proxy = 0.0; // ln[(p/p2)(rho2/rho)^gamma]
  double wall_velocity_rel = 0.0;  // (v - U)/U
};
struct WallHeatingRow {
  double distance_from_wall_m = 0.0;
  double density_rel = 0.0, pressure_rel = 0.0, entropy_proxy = 0.0, velocity_rel = 0.0;
  std::array<double, kComponents> conserved_error{};  // scaled by §10 units
};
Result<WallHeating> ScoreWallHeating(const PlanarColumn& column, const Planar::PistonProblem& p,
                                     const SuddenExact& exact, const Planar::Units& units,
                                     double exclusion_m, std::vector<WallHeatingRow>* rows);

// ---------------------------------------------------------------------------
// Conservative remap of a reference onto candidate cells (§9.3 item 2)
// ---------------------------------------------------------------------------
// Reference cells are given by their lab edges (size n+1, increasing) and
// per-area integrals of each component (size n).  Candidate cells are given
// by their edges.  Outside the reference support the value `outside`
// (per-volume density) is used; the caller must justify it (causal buffer).
// order 0: piecewise-constant reference (exact overlap integrals);
// order 1: minmod-limited piecewise-linear reference integrated exactly.
// The difference between the two orders is the remap uncertainty.
// Errors (Code::invalid_input): fewer than one reference or candidate cell,
// ref_edges.size() != ref_integrals.size() + 1, non-finite or non-increasing
// edges, an order other than 0 or 1.
Result<std::vector<double>> RemapConservative(const std::vector<double>& ref_edges,
                                      const std::vector<double>& ref_integrals,
                                      const std::vector<double>& cand_edges, double outside,
                                      int order);

}  // namespace AMPS::MHD::Analysis
