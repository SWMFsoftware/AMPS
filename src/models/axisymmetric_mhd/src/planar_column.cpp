// planar_column.cpp -- one-dimensional planar finite-volume ideal-MHD column.
// See planar_column.hpp for the physical model, storage and numerics.
#include "amps_mhd/planar_column.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace AMPS::MHD {

const char* ReconstructionName(Reconstruction r) {
  return r == Reconstruction::constant ? "constant" : "mc";
}
const char* IntegratorName(Integrator i) { return i == Integrator::euler ? "euler" : "ssprk2"; }
const char* TimestepRuleName(TimestepRule r) {
  return r == TimestepRule::cellwise ? "cellwise" : "global";
}
const char* ComponentName(int c) {
  static const char* names[kComponents] = {"mass", "momentum_x", "momentum_y", "momentum_z",
                                           "B_y",  "B_z",        "energy"};
  return (c >= 0 && c < kComponents) ? names[c] : "unknown";
}

namespace {

// Forward-Euler admissibility limits of the spatial operator, expressed as
// the cellwise Courant number  nu_i = dt (alpha_{i-1/2} + alpha_{i+1/2}) / (2 dx).
// For piecewise-constant data the HLL/HLLD update is a convex combination of
// admissible Riemann-fan averages when nu <= 1; MUSCL data halve the bound
// (each face value carries half of the cell's limited slope), giving 1/2.
// The planning CFL (0.35 in every frozen test) sits well inside these limits;
// a stage that exceeds them is rejected and the step is retried with half dt.
constexpr double kStageCourantConstant = 1.0;
constexpr double kStageCourantMuscl = 0.5;

// Monotonized-central limiter (A2 item 4): minmod of twice the left
// difference, the central secant and twice the right difference; opposite
// signs (an extremum) give zero slope.
inline double McSlope(double dl, double dr) {
  if (dl * dr <= 0.0) return 0.0;
  const double s = (dl > 0.0) ? 1.0 : -1.0;
  return s * std::min({2.0 * std::fabs(dl), 2.0 * std::fabs(dr), 0.5 * std::fabs(dl + dr)});
}

// Davis bound alpha_f = max(|S_L|, |S_R|) for two cell-average states at a
// face moving with speed w (used to PLAN the timestep before reconstruction).
double DavisAlpha(const Primitive& a, const Primitive& b, double Bx, double w, double gamma,
                  double mu0) {
  const double ca = FastSpeed(a.rho, a.p, Bx, a.B.y * a.B.y + a.B.z * a.B.z, gamma, mu0);
  const double cb = FastSpeed(b.rho, b.p, Bx, b.B.y * b.B.y + b.B.z * b.B.z, gamma, mu0);
  const double sl = std::min(a.v.x - w - ca, b.v.x - w - cb);
  const double sr = std::max(a.v.x - w + ca, b.v.x - w + cb);
  return std::max(std::fabs(sl), std::fabs(sr));
}

// Mirror image of an interior state in a reflecting wall moving at speed w
// along x: the normal velocity relative to the wall is reversed.
inline Primitive Mirror(const Primitive& q, double w) {
  Primitive m = q;
  m.v.x = 2.0 * w - q.v.x;
  return m;
}

}  // namespace

std::array<double, kComponents> CellIntegrals(const Primitive& q, double Bx, double dx,
                                              double gamma, double mu0) {
  Primitive full = q;
  full.B.x = Bx;
  const Conserved u = ToConserved(full, gamma, mu0);
  return {u.rho * dx, u.m.x * dx, u.m.y * dx, u.m.z * dx, u.B.y * dx, u.B.z * dx, u.E * dx};
}

// ---------------------------------------------------------------------------
// Construction and validation
// ---------------------------------------------------------------------------

Result<PlanarColumn> PlanarColumn::Create(const PlanarConfig& c, PlanarCells initial) {
  const char* op = "PlanarColumn::Create";
  if (c.cells < 1) return MakeError(Code::invalid_input, op, "cells must be >= 1");
  if (!(std::isfinite(c.length_m) && c.length_m > 0.0))
    return MakeError(Code::invalid_input, op, "length_m must be finite and positive");
  if (!std::isfinite(c.origin_m)) return MakeError(Code::invalid_input, op, "origin_m not finite");
  if (!(c.gamma > 1.0 && std::isfinite(c.gamma)))
    return MakeError(Code::invalid_input, op, "gamma must exceed 1");
  if (!(c.mu0 > 0.0 && std::isfinite(c.mu0)))
    return MakeError(Code::invalid_input, op, "mu0 must be positive");
  if (!std::isfinite(c.Bx_T)) return MakeError(Code::invalid_input, op, "Bx_T not finite");
  if (!(c.cfl > 0.0 && c.cfl <= 1.0))
    return MakeError(Code::invalid_input, op, "cfl must lie in (0, 1]");
  const double stage_limit =
      c.reconstruction == Reconstruction::constant ? kStageCourantConstant : kStageCourantMuscl;
  if (c.cfl > stage_limit)
    return MakeError(Code::invalid_input, op,
                     "cfl exceeds the forward-Euler admissibility limit of the reconstruction");
  if (!c.solver) return MakeError(Code::invalid_input, op, "no face solver selected");
  if (c.max_halvings < 0 || c.max_halvings > 60)
    return MakeError(Code::invalid_input, op, "max_halvings must lie in [0, 60]");
  if (c.right.kind != PlanarBoundary::Kind::exterior)
    return MakeError(Code::unsupported, op, "the right boundary must be an exterior state");
  if (c.left.kind == PlanarBoundary::Kind::moving_wall && !c.motion.moving())
    return MakeError(Code::invalid_input, op, "a moving wall requires a grid motion law");
  if (c.motion.moving() != static_cast<bool>(c.motion.displacement))
    return MakeError(Code::invalid_input, op, "grid motion needs both speed and displacement");
  for (const PlanarBoundary* b : {&c.left, &c.right})
    if (b->kind == PlanarBoundary::Kind::exterior && !Admissible(b->exterior))
      return MakeError(Code::invalid_input, op, "exterior boundary state is inadmissible");
  for (std::size_t k = 0; k < c.knots_s.size(); ++k) {
    if (!(std::isfinite(c.knots_s[k]) && c.knots_s[k] > 0.0))
      return MakeError(Code::invalid_input, op, "knots must be finite and positive");
    if (k > 0 && !(c.knots_s[k] > c.knots_s[k - 1]))
      return MakeError(Code::invalid_input, op, "knots must be strictly increasing");
  }
  if (c.motion.moving()) {
    const double d0 = c.motion.displacement(0.0);
    if (d0 != 0.0) return MakeError(Code::invalid_input, op, "displacement(0) must be exactly 0");
  }
  for (int k = 0; k < kComponents; ++k)
    if (static_cast<int>(initial.q[k].size()) != c.cells)
      return MakeError(Code::invalid_input, op, "initial component size differs from cells");

  PlanarColumn col;
  col.config_ = c;
  col.cells_ = std::move(initial);
  col.dx_ = c.length_m / c.cells;
  col.solver_.solver = c.solver;
  col.solver_.gamma = c.gamma;
  col.solver_.mu0 = c.mu0;
  const std::size_t n = static_cast<std::size_t>(c.cells);
  col.w_.resize(n + 4);
  col.wl_.resize(n);
  col.wr_.resize(n);
  col.flux_.resize(n + 1);
  for (int side = 0; side < 2; ++side) {
    const PlanarBoundary& b = side == 0 ? c.left : c.right;
    Primitive& g = side == 0 ? col.left_ghost_ : col.right_ghost_;
    if (b.kind != PlanarBoundary::Kind::exterior) continue;
    const auto I = CellIntegrals(b.exterior, c.Bx_T, col.dx_, c.gamma, c.mu0);
    Conserved u;
    u.rho = I[kMass] / col.dx_;
    u.m = {I[kMomX] / col.dx_, I[kMomY] / col.dx_, I[kMomZ] / col.dx_};
    u.B = {c.Bx_T, I[kBy] / col.dx_, I[kBz] / col.dx_};
    u.E = I[kEnergy] / col.dx_;
    auto r = ToPrimitive(u, c.gamma, c.mu0);
    if (!r.ok()) return MakeError(Code::invalid_input, op, "exterior state: " + r.error().detail);
    g = r.value();
  }
  double min_internal = 1.0;
  Status s = col.Validate(col.cells_, -1, &min_internal);
  if (!s.ok()) {
    Error e = s.error();
    e.code = Code::invalid_input;
    e.operation = op;
    return e;
  }
  col.diag_.min_internal_energy_fraction = min_internal;
  col.RecomputeLedgerCurrent();
  for (int k = 0; k < kComponents; ++k) {
    col.ledger_[k].initial = col.ledger_[k].current;
    col.ledger_[k].initial_abs = col.ledger_[k].current_abs;
  }
  return col;
}

Status PlanarColumn::Validate(const PlanarCells& u, int stage, double* min_internal) const {
  const int n = config_.cells;
  for (int i = 0; i < n; ++i) {
    Conserved c;
    c.rho = u.q[kMass][i] / dx_;
    c.m = {u.q[kMomX][i] / dx_, u.q[kMomY][i] / dx_, u.q[kMomZ][i] / dx_};
    c.B = {config_.Bx_T, u.q[kBy][i] / dx_, u.q[kBz][i] / dx_};
    c.E = u.q[kEnergy][i] / dx_;
    double frac = 1.0;
    auto r = ToPrimitive(c, config_.gamma, config_.mu0, &frac);
    if (!r.ok())
      return MakeError(Code::retry_step, "PlanarColumn::Validate", r.error().detail, i, stage);
    if (min_internal) *min_internal = std::min(*min_internal, frac);
  }
  return Status::Ok();
}

void PlanarColumn::RecomputeLedgerCurrent() {
  for (int k = 0; k < kComponents; ++k) {
    CompensatedSum s;
    for (double x : cells_.q[k]) s.Add(x);
    ledger_[k].current = s.Value();
    ledger_[k].current_abs = s.AbsoluteScale();
    ledger_[k].left_receipt = left_sum_[k].Value();
    ledger_[k].right_receipt = right_sum_[k].Value();
    // Difference of two compensated sums: the inflow is formed once, here.
    CompensatedSum in;
    in.Add(ledger_[k].left_receipt);
    in.Add(-ledger_[k].right_receipt);
    ledger_[k].inflow = in.Value();
  }
}

double PlanarColumn::left_position_m() const {
  return config_.origin_m + (config_.motion.moving() ? config_.motion.displacement(time_) : 0.0);
}

double PlanarColumn::cell_center_m(int i) const { return left_position_m() + (i + 0.5) * dx_; }

Result<Primitive> PlanarColumn::primitive(int i) const {
  if (i < 0 || i >= config_.cells)
    return MakeError(Code::invalid_input, "PlanarColumn::primitive", "cell index out of range", i);
  Conserved c;
  c.rho = cells_.q[kMass][i] / dx_;
  c.m = {cells_.q[kMomX][i] / dx_, cells_.q[kMomY][i] / dx_, cells_.q[kMomZ][i] / dx_};
  c.B = {config_.Bx_T, cells_.q[kBy][i] / dx_, cells_.q[kBz][i] / dx_};
  c.E = cells_.q[kEnergy][i] / dx_;
  return ToPrimitive(c, config_.gamma, config_.mu0);
}

// ---------------------------------------------------------------------------
// Timestep planning (before reconstruction)
// ---------------------------------------------------------------------------

Result<double> PlanarColumn::PlanningTimestep(const PlanarCells& u, double t) const {
  const int n = config_.cells;
  const double w = config_.motion.moving() ? config_.motion.speed(t) : 0.0;
  if (!std::isfinite(w))
    return MakeError(Code::nonphysical, "PlanarColumn::PlanningTimestep", "non-finite grid speed");
  // Cell-average primitives (exact copies of the accepted state).
  auto prim = [&](int i) {
    Conserved c;
    c.rho = u.q[kMass][i] / dx_;
    c.m = {u.q[kMomX][i] / dx_, u.q[kMomY][i] / dx_, u.q[kMomZ][i] / dx_};
    c.B = {config_.Bx_T, u.q[kBy][i] / dx_, u.q[kBz][i] / dx_};
    c.E = u.q[kEnergy][i] / dx_;
    return ToPrimitive(c, config_.gamma, config_.mu0);
  };
  const double g = config_.gamma, mu0 = config_.mu0, Bx = config_.Bx_T;
  if (config_.timestep == TimestepRule::global) {
    // Historical fixture rule: one global speed, max over cells and the two
    // exterior ghost states of |u - w| + c_f, dt = dx * (cfl / max).
    double amax = 0.0;
    auto speed = [&](const Primitive& q) {
      const double cf = FastSpeed(q.rho, q.p, Bx, q.B.y * q.B.y + q.B.z * q.B.z, g, mu0);
      return std::max(-(q.v.x - w - cf), q.v.x - w + cf);
    };
    if (config_.left.kind == PlanarBoundary::Kind::exterior) amax = std::max(amax, speed(left_ghost_));
    if (config_.right.kind == PlanarBoundary::Kind::exterior) amax = std::max(amax, speed(right_ghost_));
    for (int i = 0; i < n; ++i) {
      auto r = prim(i);
      if (!r.ok()) return r.error();
      amax = std::max(amax, speed(r.value()));
    }
    if (!(amax > 0.0 && std::isfinite(amax)))
      return MakeError(Code::singular, "PlanarColumn::PlanningTimestep", "zero signal speed");
    return dx_ * (config_.cfl / amax);
  }
  // Cellwise rule of proposal §7: dt = CFL min_i 2 dx / (alpha_{i-1/2} + alpha_{i+1/2}),
  // alpha_f the Davis bound including both states (cell averages here).
  double prev_alpha = 0.0;
  double min_dt = std::numeric_limits<double>::infinity();
  Primitive left_state;
  for (int f = 0; f <= n; ++f) {
    Primitive a, b;
    if (f == 0) {
      auto rb = prim(0);
      if (!rb.ok()) return rb.error();
      b = rb.value();
      a = (config_.left.kind == PlanarBoundary::Kind::exterior) ? left_ghost_ : Mirror(b, w);
    } else {
      a = left_state;
      if (f == n) {
        b = right_ghost_;
      } else {
        auto rb = prim(f);
        if (!rb.ok()) return rb.error();
        b = rb.value();
      }
    }
    const double alpha = DavisAlpha(a, b, Bx, w, g, mu0);
    if (f > 0) {
      const double denom = prev_alpha + alpha;
      if (denom > 0.0) min_dt = std::min(min_dt, 2.0 * dx_ / denom);
    }
    prev_alpha = alpha;
    left_state = b;
  }
  if (!(std::isfinite(min_dt) && min_dt > 0.0))
    return MakeError(Code::singular, "PlanarColumn::PlanningTimestep", "no finite signal speed");
  return config_.cfl * min_dt;
}

// ---------------------------------------------------------------------------
// Spatial operator L(U, t): rate of change of every cell integral
// ---------------------------------------------------------------------------

Status PlanarColumn::Operator(const PlanarCells& u, double t, double dt_check, int stage,
                              PlanarCells& rate, BoundaryFluxes& inflow,
                              double& wall_energy_flux, double& stage_courant) {
  const char* op = "PlanarColumn::Operator";
  const int n = config_.cells;
  const double Bx = config_.Bx_T;
  const double w = config_.motion.moving() ? config_.motion.speed(t) : 0.0;
  if (!std::isfinite(w)) return MakeError(Code::nonphysical, op, "non-finite grid speed", -1, stage);
  if (config_.stage_fault && config_.stage_fault(stage, t))
    return MakeError(Code::retry_step, op, "injected fault (test fixture)", -1, stage);

  // 1. Cell-average primitives with two ghost layers each side.
  for (int i = 0; i < n; ++i) {
    Conserved c;
    c.rho = u.q[kMass][i] / dx_;
    c.m = {u.q[kMomX][i] / dx_, u.q[kMomY][i] / dx_, u.q[kMomZ][i] / dx_};
    c.B = {Bx, u.q[kBy][i] / dx_, u.q[kBz][i] / dx_};
    c.E = u.q[kEnergy][i] / dx_;
    auto r = ToPrimitive(c, config_.gamma, config_.mu0);
    if (!r.ok()) return MakeError(Code::retry_step, op, r.error().detail, i, stage);
    w_[i + 2] = r.value();
  }
  if (config_.left.kind == PlanarBoundary::Kind::exterior) {
    w_[0] = w_[1] = left_ghost_;
  } else {
    // Reflecting wall: mirror ghosts (used only for the slope of cell 0).
    w_[1] = Mirror(w_[2], w);
    w_[0] = Mirror(n > 1 ? w_[3] : w_[2], w);
  }
  w_[n + 2] = w_[n + 3] = right_ghost_;
  for (auto& q : w_) q.B.x = Bx;

  // 2. Reconstruction of the two face values of every physical cell.
  for (int i = 0; i < n; ++i) {
    const Primitive& qm = w_[i + 1];
    const Primitive& q0 = w_[i + 2];
    const Primitive& qp = w_[i + 3];
    if (config_.reconstruction == Reconstruction::constant) {
      wl_[i] = wr_[i] = q0;
      continue;
    }
    const double sr = McSlope(q0.rho - qm.rho, qp.rho - q0.rho);
    const double sp = McSlope(q0.p - qm.p, qp.p - q0.p);
    const double su = McSlope(q0.v.x - qm.v.x, qp.v.x - q0.v.x);
    const double sv = McSlope(q0.v.y - qm.v.y, qp.v.y - q0.v.y);
    const double sw = McSlope(q0.v.z - qm.v.z, qp.v.z - q0.v.z);
    const double sby = McSlope(q0.B.y - qm.B.y, qp.B.y - q0.B.y);
    const double sbz = McSlope(q0.B.z - qm.B.z, qp.B.z - q0.B.z);
    Primitive l = q0, r = q0;
    l.rho -= 0.5 * sr;  r.rho += 0.5 * sr;
    l.p -= 0.5 * sp;    r.p += 0.5 * sp;
    l.v.x -= 0.5 * su;  r.v.x += 0.5 * su;
    l.v.y -= 0.5 * sv;  r.v.y += 0.5 * sv;
    l.v.z -= 0.5 * sw;  r.v.z += 0.5 * sw;
    l.B.y -= 0.5 * sby; r.B.y += 0.5 * sby;
    l.B.z -= 0.5 * sbz; r.B.z += 0.5 * sbz;
    if (!Admissible(l) || !Admissible(r)) {
      // Reduce the slope to the valid cell average (A2/§7 step 1); recorded.
      l = r = q0;
      ++diag_.slope_reductions;
    }
    wl_[i] = l;
    wr_[i] = r;
  }

  // 3. Face fluxes (all faces translate with the grid speed w).
  wall_energy_flux = 0.0;
  double prev_alpha = 0.0;
  stage_courant = 0.0;
  for (int f = 0; f <= n; ++f) {
    FaceFlux ff;
    if (f == 0 && config_.left.kind == PlanarBoundary::Kind::moving_wall) {
      double discarded = 0.0;
      auto r = SolveMovingWall(wl_[0], Bx, w, solver_, &discarded);
      if (!r.ok()) {
        Error e = r.error();
        if (e.code == Code::nonphysical) e.code = Code::retry_step;
        e.index = 0;
        e.stage = stage;
        return e;
      }
      ff = r.value();
      wall_energy_flux = ff.energy;
      diag_.max_wall_discard = std::max(diag_.max_wall_discard, discarded);
    } else {
      FaceInput in;
      in.minus = (f == 0) ? w_[1] : wr_[f - 1];
      in.plus = (f == n) ? w_[n + 2] : wl_[f];
      in.Bn_T = Bx;
      in.face_speed_m_s = w;
      auto r = SolveFace(in, solver_);
      if (!r.ok()) {
        Error e = r.error();
        if (e.code == Code::nonphysical) e.code = Code::retry_step;
        e.index = f;
        e.stage = stage;
        return e;
      }
      ff = r.value();
    }
    ++diag_.face_solves;
    ++diag_.branch_counts[static_cast<int>(ff.branch)];
    if (ff.degenerate_limit) ++diag_.degenerate_limit_faces;
    if (ff.fallback != FallbackReason::none) {
      ++diag_.solver_fallbacks;
      ++diag_.fallback_by_reason[static_cast<int>(ff.fallback)];
      if (diag_.first_fallback_face < 0) {
        diag_.first_fallback_face = f;
        diag_.first_fallback_time_s = t;
      }
    }
    flux_[f] = {ff.mass, ff.momentum.x, ff.momentum.y, ff.momentum.z, ff.induction_t1,
                ff.induction_t2, ff.energy};
    const double alpha = ff.max_signal_speed;
    if (f > 0) stage_courant = std::max(stage_courant, dt_check * (prev_alpha + alpha) / (2.0 * dx_));
    prev_alpha = alpha;
  }

  // 3b. Optional stage-flux correction (flux_correction.hpp).  It sees the
  // cell-average primitives of the physical cells and may change interior
  // face fluxes only.  The column enforces that part of the contract itself:
  // a correction that touches an end face or returns a non-finite flux is
  // refused, because boundary receipts and the wall work depend on it.
  if (config_.flux_correction) {
    FluxLine line;
    line.cells = &w_[2];
    line.n = n;
    line.Bn_T = Bx;
    line.face_speed_m_s = w;
    line.gamma = config_.gamma;
    line.mu0 = config_.mu0;
    const std::array<double, kComponents> end_left = flux_[0], end_right = flux_[n];
    Status cs = config_.flux_correction->Apply(line, flux_.data(), &diag_.correction);
    if (!cs.ok()) {
      Error e = cs.error();
      if (e.code == Code::nonphysical) e.code = Code::retry_step;
      e.stage = stage;
      return e;
    }
    if (flux_[0] != end_left || flux_[n] != end_right)
      return MakeError(Code::invalid_input, op, "the flux correction modified an end face", -1, stage);
    for (int f = 1; f < n; ++f)
      for (int k = 0; k < kComponents; ++k)
        if (!std::isfinite(flux_[f][k]))
          return MakeError(Code::retry_step, op, "non-finite corrected flux", f, stage);
  }

  // 4. Recheck the admissibility bound with the actual stage wave speeds.
  const double limit = config_.reconstruction == Reconstruction::constant ? kStageCourantConstant
                                                                          : kStageCourantMuscl;
  if (!(stage_courant <= limit))
    return MakeError(Code::retry_step, op, "stage Courant number exceeds the admissibility limit",
                     -1, stage);

  // 5. Conservative differences of the relative fluxes.
  for (int k = 0; k < kComponents; ++k) {
    for (int i = 0; i < n; ++i) rate.q[k][i] = flux_[i][k] - flux_[i + 1][k];
    inflow.left[k] = flux_[0][k];
    inflow.right[k] = flux_[n][k];
  }
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// Time advancement with atomic rejection and exact landing
// ---------------------------------------------------------------------------

Status PlanarColumn::AdvanceTo(double t_end, const StepObserver& observer) {
  const char* op = "PlanarColumn::AdvanceTo";
  if (!std::isfinite(t_end) || !(t_end > time_)) {
    Error e = MakeError(Code::invalid_input, op, "target time must be finite and later than now");
    e.epoch = diag_.accepted_steps;
    return e;
  }
  const int n = config_.cells;
  PlanarCells rate, stage, next;
  for (int k = 0; k < kComponents; ++k) {
    rate.q[k].assign(n, 0.0);
    stage.q[k].assign(n, 0.0);
    next.q[k].assign(n, 0.0);
  }
  while (time_ < t_end) {
    // Next landing point: the earlier of t_end and the first knot after now.
    double land = t_end;
    for (double k : config_.knots_s)
      if (k > time_) {
        land = std::min(land, k);
        break;
      }
    auto planned = PlanningTimestep(cells_, time_);
    if (!planned.ok()) {
      Error e = planned.error();
      e.epoch = diag_.accepted_steps;
      return e;
    }
    double dt = planned.value();
    bool landing = false;
    if (dt >= land - time_) {
      dt = land - time_;
      landing = true;
    }
    bool accepted = false;
    for (int attempt = 0; attempt <= config_.max_halvings; ++attempt) {
      if (!(dt > 0.0) || !(time_ + dt > time_)) {
        Error e = MakeError(Code::singular, op, "timestep below the time resolution");
        e.epoch = diag_.accepted_steps;
        return e;
      }
      BoundaryFluxes in1{}, in2{};
      double we1 = 0.0, we2 = 0.0, c1 = 0.0, c2 = 0.0;
      double min_internal = diag_.min_internal_energy_fraction;
      const std::uint64_t fallbacks0 = diag_.solver_fallbacks, reductions0 = diag_.slope_reductions;
      const bool euler = config_.integrator == Integrator::euler;
      Status s = Operator(cells_, time_, dt, 0, rate, in1, we1, c1);
      if (s.ok()) {
        for (int k = 0; k < kComponents; ++k)
          for (int i = 0; i < n; ++i) stage.q[k][i] = cells_.q[k][i] + dt * rate.q[k][i];
        s = Validate(stage, 0, euler ? &min_internal : nullptr);
      }
      if (s.ok() && !euler) {
        s = Operator(stage, time_ + dt, dt, 1, rate, in2, we2, c2);
        if (s.ok()) {
          for (int k = 0; k < kComponents; ++k)
            for (int i = 0; i < n; ++i)
              next.q[k][i] = 0.5 * (cells_.q[k][i] + stage.q[k][i] + dt * rate.q[k][i]);
          s = Validate(next, 1, &min_internal);
        }
      }
      const bool log_attempt =
          diag_.accepted_steps < static_cast<std::uint64_t>(std::max(0, config_.attempt_log_min_steps)) ||
          time_ < config_.attempt_log_min_time_s;
      if (log_attempt) {
        AttemptRecord rec;
        rec.t_s = time_;
        rec.dt_s = dt;
        rec.accepted = s.ok();
        rec.stage_courant[0] = c1;
        rec.stage_courant[1] = c2;
        rec.fallbacks = diag_.solver_fallbacks - fallbacks0;
        rec.slope_reductions = diag_.slope_reductions - reductions0;
        if (!s.ok()) rec.reason = s.error().Describe();
        diag_.attempts.push_back(std::move(rec));
      }
      if (!s.ok()) {
        if (s.error().code != Code::retry_step) {
          Error e = s.error();
          e.epoch = diag_.accepted_steps;
          return e;  // parent state untouched
        }
        ++diag_.rejected_attempts;
        diag_.last_rejection = s.error().Describe();
        dt *= 0.5;
        landing = false;
        continue;
      }
      // Commit: the candidate passed every check; swap without allocation.
      if (!euler) {
        std::swap(cells_, next);
        // SSPRK2 stage weights 1/2, 1/2 for every boundary contribution.
        for (int k = 0; k < kComponents; ++k) {
          left_sum_[k].Add(0.5 * dt * in1.left[k]);
          left_sum_[k].Add(0.5 * dt * in2.left[k]);
          right_sum_[k].Add(0.5 * dt * in1.right[k]);
          right_sum_[k].Add(0.5 * dt * in2.right[k]);
        }
        wall_work_.Add(0.5 * dt * we1);
        wall_work_.Add(0.5 * dt * we2);
      } else {
        std::swap(cells_, stage);
        for (int k = 0; k < kComponents; ++k) {
          left_sum_[k].Add(dt * in1.left[k]);
          right_sum_[k].Add(dt * in1.right[k]);
        }
        wall_work_.Add(dt * we1);
      }
      diag_.min_internal_energy_fraction = min_internal;
      time_ = landing ? land : time_ + dt;
      diag_.last_dt_s = dt;
      ++diag_.accepted_steps;
      RecomputeLedgerCurrent();
      accepted = true;
      break;
    }
    if (!accepted) {
      Error e = MakeError(Code::exhausted, op,
                          "step rejected after the maximum number of halvings; last: " +
                              diag_.last_rejection);
      e.epoch = diag_.accepted_steps;
      return e;
    }
    if (observer) observer(*this);
  }
  return Status::Ok();
}

}  // namespace AMPS::MHD
