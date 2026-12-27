// amps_mhd/planar_column.hpp
//
// One-dimensional planar finite-volume ideal-MHD column (proposal draft 3.1,
// §§7, 9.1, 10 and Appendix A2 "Cartesian test specialization").
//
// Geometry and state
//   N cells of equal width dx on a segment of length L.  The whole grid may
//   translate RIGIDLY along +x with a prescribed speed w(t) (all faces move
//   together, so cell widths never change).  Unit cross-section.  The normal
//   field B_x is uniform and constant (div B = 0 in 1-D).  Each cell stores the
//   INTEGRALS over the cell per unit area (A2: "store volume integrals"):
//     mass [kg m^-2], momentum x,y,z [kg m^-1 s^-1], energy [J m^-2],
//     B_y, B_z [T m].
//   All conserved quantities are LABORATORY-frame quantities.  The update is
//     d/dt (cell integral) = -(G_{i+1/2} - G_{i-1/2}),  G = F(U) - w U,
//   i.e. the relative flux through moving faces; no accelerating-frame body
//   force is introduced (§9.1).
//
// Boundaries
//   * exterior: a fixed laboratory primitive state supplies the ghost cells
//     (exact far-field data, e.g. the frozen §10 benchmark and the undisturbed
//     upstream gas of the piston tests).
//   * moving_wall (left end only): impermeable reflecting wall that moves with
//     the grid (speed w).  Implemented by SolveMovingWall (zero mass flux,
//     work rate w * normal stress).  Requires vanishing tangential velocity and
//     field next to the wall.
//
// Numerics (A2/A3, §7)
//   * reconstruction: constant (first order) or monotonized-central (MC)
//     limited piecewise-linear primitives (rho, v, p, B_t).  A reconstructed
//     face state with rho <= 0 or p <= 0 makes that cell's slope zero for the
//     stage and is counted (no floor is ever applied).
//   * face solver: any FaceSolver object (face_solver.hpp; built-ins "hll"
//     and "hlld"), called through SolveFace (riemann.hpp).  Documented
//     substitutions reported by the solver (HLLD->HLL) are counted by reason
//     with the first location.
//   * optional stage-flux correction: any FluxCorrection object
//     (flux_correction.hpp; built-in "shock-layer"), applied to the interior
//     face fluxes of each stage after the face solves.  Default: none.
//   * time integration: forward Euler (historical comparison only) or the
//     two-stage SSP Runge-Kutta scheme
//       Y = U + dt L(U, t),  U^{n+1} = (U + Y + dt L(Y, t+dt)) / 2,
//     with boundary data (wall speed) evaluated at the stage times and the
//     ledger weighted by the same stage weights.
//   * timestep: cellwise  dt = CFL * min_i 2 dx / (alpha_{i-1/2} + alpha_{i+1/2})
//     (proposal §7; alpha_f = max |u - w| + c_f over the two face states), or
//     global  dt = CFL * dx / max_f alpha_f  (bit-compatible with the
//     historical fixture).  Every stage is re-checked against the theoretical
//     forward-Euler admissibility limit of the spatial operator: Courant
//     number 1 for piecewise-constant data and 1/2 for MUSCL data.  A stage
//     exceeding it, or producing an inadmissible state, rejects the whole
//     candidate; dt is halved and the step retried (at most `max_halvings`
//     times).  The accepted parent is never modified by a rejected attempt.
//   * exact landing on every requested knot (output times, ramp end).
//
// Ledger
//   For each of the 7 conserved components the column keeps the initial and
//   current domain integrals and the time-integrated net boundary inflow
//   (left face minus right face), with compensated sums and the sum of
//   absolute operands.  Closure residual = current - initial - inflow.
//   The time-integrated inertial energy flux through a moving wall is the
//   piston work [J m^-2].
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "amps_mhd/components.hpp"
#include "amps_mhd/flux_correction.hpp"
#include "amps_mhd/riemann.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

enum class Reconstruction : std::uint8_t { constant = 0, mc = 1 };
enum class Integrator : std::uint8_t { euler = 0, ssprk2 = 1 };
enum class TimestepRule : std::uint8_t { cellwise = 0, global = 1 };

const char* ReconstructionName(Reconstruction r);
const char* IntegratorName(Integrator i);
const char* TimestepRuleName(TimestepRule r);

// Component order of the planar conserved vector (cell integrals per area):
// see components.hpp (kMass ... kEnergy, kComponents = 7).
const char* ComponentName(int c);

struct PlanarBoundary {
  enum class Kind : std::uint8_t { exterior = 0, moving_wall = 1 } kind = Kind::exterior;
  Primitive exterior;  // laboratory state for Kind::exterior (B.x ignored)
};

// Rigid translation of the grid.  speed(t) in m/s, displacement(t) in m with
// displacement(0) == 0.  Both must be supplied together when the grid moves.
struct GridMotion {
  std::function<double(double)> speed;
  std::function<double(double)> displacement;
  bool moving() const { return static_cast<bool>(speed); }
};

struct PlanarConfig {
  int cells = 0;
  double length_m = 0.0;
  double origin_m = 0.0;  // lab position of the left end at t = 0
  double gamma = 5.0 / 3.0;
  double mu0 = kMu0;
  double Bx_T = 0.0;      // uniform normal field
  // Face solver; must not be null.  Default: the built-in "hlld".  Any
  // FaceSolver may be supplied, registered or not (face_solver.hpp).
  FaceSolverPtr solver = DefaultFaceSolver();
  // Optional stage-flux correction applied to the interior face fluxes of
  // every stage (flux_correction.hpp).  Null (the default) means "none": the
  // update is then exactly the uncorrected scheme, bit for bit.
  FluxCorrectionPtr flux_correction;
  Reconstruction reconstruction = Reconstruction::mc;
  Integrator integrator = Integrator::ssprk2;
  TimestepRule timestep = TimestepRule::cellwise;
  double cfl = 0.35;
  int max_halvings = 8;
  PlanarBoundary left, right;
  GridMotion motion;
  std::vector<double> knots_s;  // times the integrator must land on exactly
  // Attempt log (§10A start-up record): every accepted and rejected attempt is
  // recorded while fewer than `attempt_log_min_steps` steps have been accepted
  // OR the time is below `attempt_log_min_time_s` (whichever ends later).
  int attempt_log_min_steps = 0;
  double attempt_log_min_time_s = 0.0;
  // TEST FIXTURE HOOK (E4 fault injection; null in every production use).
  // Called once per stage evaluation with (stage, stage time); returning true
  // makes that stage report Code::retry_step ("injected fault") so tests can
  // verify atomic rejection, halving, exhaustion and parent preservation
  // through the real advancement path.  It cannot alter any physical value.
  std::function<bool(int, double)> stage_fault;
};

// Per-cell integrals per unit area, one contiguous vector per component (A2).
struct PlanarCells {
  std::array<std::vector<double>, kComponents> q;
  int size() const { return static_cast<int>(q[0].size()); }
};

// Conservation ledger of one component (cell integrals per unit area).
//   residual = current - initial - inflow  (zero up to round-off),
//   inflow   = integral over time of (left-face flux - right-face flux).
// closure_relative() normalizes by the same operand scale as the frozen §10
// fixture: sum|initial cells| + sum|current cells| + |inflow|.
struct LedgerRow {
  double initial = 0.0;       // domain integral at t=0
  double initial_abs = 0.0;   // sum of |initial cell integrals|
  double current = 0.0;       // domain integral now (compensated sum)
  double current_abs = 0.0;   // sum of |current cell integrals|
  double inflow = 0.0;        // time-integrated (left flux - right flux)
  double left_receipt = 0.0;  // time-integrated flux through the left face (+x)
  double right_receipt = 0.0; // time-integrated flux through the right face (+x)
  double residual() const { return current - initial - inflow; }
  double closure_relative() const {
    const double scale = initial_abs + current_abs + (inflow < 0 ? -inflow : inflow);
    const double r = residual();
    return scale > 0.0 ? (r < 0 ? -r : r) / scale : 0.0;
  }
};

// One step attempt (accepted or rejected) for the start-up record.
struct AttemptRecord {
  double t_s = 0.0;             // time at the start of the attempt
  double dt_s = 0.0;            // attempted step
  bool accepted = false;
  double stage_courant[2] = {0.0, 0.0};  // cellwise Courant number per stage
  std::uint64_t fallbacks = 0;  // solver substitutions (HLLD->HLL) during the attempt
  std::uint64_t slope_reductions = 0;
  std::string reason;           // rejection reason (empty if accepted)
};

struct ColumnDiagnostics {
  std::uint64_t accepted_steps = 0;
  std::uint64_t rejected_attempts = 0;
  std::uint64_t face_solves = 0;
  std::uint64_t solver_fallbacks = 0;                  // documented substitutions (HLLD->HLL)
  std::array<std::uint64_t, kFallbackReasonCount> fallback_by_reason{};  // indexed by FallbackReason
  std::int64_t first_fallback_face = -1;
  double first_fallback_time_s = -1.0;
  std::uint64_t degenerate_limit_faces = 0;
  std::uint64_t slope_reductions = 0;
  std::array<std::uint64_t, kBranchCount> branch_counts{};  // indexed by Branch
  double min_internal_energy_fraction = 1.0;          // min (p/(gamma-1))/E
  double max_wall_discard = 0.0;                      // see SolveMovingWall
  double last_dt_s = 0.0;
  std::string last_rejection;                          // reason of the last rejection
  // Stage-flux correction counters, summed over every stage evaluation
  // (including stages of attempts that were later rejected).  All zero when
  // no correction is configured.
  FluxCorrectionStats correction;
  std::vector<AttemptRecord> attempts;                 // start-up attempt log
};

// Called after every accepted step (diagnostics only; must not mutate).
using StepObserver = std::function<void(const class PlanarColumn&)>;

class PlanarColumn {
 public:
  // Validates the configuration and the initial cell integrals.  Every cell
  // must be admissible; nothing is repaired.
  static Result<PlanarColumn> Create(const PlanarConfig& config, PlanarCells initial);

  // Advance to `t_end_s` (> current time), landing exactly on it and on every
  // configured knot in between.  On failure the column keeps its last
  // accepted state and the error describes the first failed invariant.
  Status AdvanceTo(double t_end_s, const StepObserver& observer = nullptr);

  double time() const { return time_; }
  double dx() const { return dx_; }
  const PlanarConfig& config() const { return config_; }
  const PlanarCells& cells() const { return cells_; }
  const ColumnDiagnostics& diagnostics() const { return diag_; }
  const std::array<LedgerRow, kComponents>& ledger() const { return ledger_; }
  double wall_work_J_m2() const { return wall_work_.Value(); }
  // Lab position of the left end of the grid at the current time.
  double left_position_m() const;
  // Lab x of cell centre i at the current time.
  double cell_center_m(int i) const;
  // Primitive state of cell i (cell average).
  Result<Primitive> primitive(int i) const;

 private:
  PlanarColumn() = default;
  struct BoundaryFluxes {
    std::array<double, kComponents> left{}, right{};  // flux through the end faces, +x
  };
  Status Operator(const PlanarCells& u, double t, double dt_check, int stage,
                  PlanarCells& rate, BoundaryFluxes& boundary_flux,
                  double& wall_energy_flux, double& stage_courant);
  Result<double> PlanningTimestep(const PlanarCells& u, double t) const;
  Status Validate(const PlanarCells& u, int stage, double* min_internal) const;
  void RecomputeLedgerCurrent();

  PlanarConfig config_;
  PlanarCells cells_;
  double time_ = 0.0;
  double dx_ = 0.0;
  SolverOptions solver_;
  std::array<LedgerRow, kComponents> ledger_{};
  std::array<CompensatedSum, kComponents> left_sum_{}, right_sum_{};
  CompensatedSum wall_work_;
  ColumnDiagnostics diag_;
  // Exterior ghost primitives in the canonical cell representation: the
  // exterior state is converted to cell integrals over dx and back exactly as
  // a cell is, so a cell initialized with the same state has bit-identical
  // primitives (uniform preservation and exact far-field receipts).
  Primitive left_ghost_, right_ghost_;
  std::vector<Primitive> w_;        // scratch: primitives with 2 ghosts each side
  std::vector<Primitive> wl_, wr_;  // scratch: reconstructed face states
  std::vector<std::array<double, kComponents>> flux_;  // scratch face fluxes
};

// Helpers shared by problem packs and tests.
// Cell integrals (per area) of a uniform primitive state over width dx.
std::array<double, kComponents> CellIntegrals(const Primitive& q, double Bx, double dx,
                                              double gamma, double mu0);

}  // namespace AMPS::MHD
