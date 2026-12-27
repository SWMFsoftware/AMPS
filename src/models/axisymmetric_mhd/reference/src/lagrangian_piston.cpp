// lagrangian_piston.cpp -- independent Lagrangian gas-dynamics reference for
// the planar piston tests (proposal v3, Section 9.3 items 1-2).  The
// governing equations and the discretisation are summarised in
// lagrangian_piston.hpp and documented in README.md; this file states the
// numerical details next to the code that implements them.
//
// Indexing
//   Cells j = 0 .. N-1 from the piston outward, uniform mass dm [kg m^-2].
//   Face f = 0 .. N; face f is the LEFT face of cell f.  Face 0 is the piston
//   (wall); face N is the far material face.
//   Conserved cell averages per unit mass: tau [m^3/kg], v [m/s], e [J/kg].
//   Semi-discrete form (F = face values from the Riemann problem):
//     d tau_j/dt = (u*_{j+1} - u*_j)/dm
//     d v_j/dt   = -(p*_{j+1} - p*_j)/dm
//     d e_j/dt   = -((p*u*)_{j+1} - (p*u*)_j)/dm
//     d x_f/dt   = u*_f
//
// Undisturbed region and active range
//   The initial state is uniform.  A cell whose (tau, v, e) are bitwise equal
//   to the ambient values is "undisturbed".  For such cells the limiter gives
//   zero slopes (one one-sided difference is exactly zero), the Riemann
//   problem between identical states is trivial (returned exactly), the flux
//   divergence is exactly zero and the increment-form RK update reproduces the
//   state bitwise.  Hence skipping cells beyond the disturbance is EXACT, not
//   an approximation.  The stencil of one RK stage reaches two cells
//   (reconstruction uses j-1..j+1; a face uses the reconstructions of both
//   neighbours), so a step (three stages) can disturb at most six new cells.
//   The active range extends kActiveMargin = 8 cells past the last disturbed
//   cell; after every step the code verifies that the two outermost active
//   cells are still undisturbed and throws kInternalConsistency otherwise.
//
// Far boundary
//   The cells beyond the active range ARE the exact stationary upstream state.
//   The run throws kCausalBufferConsumed before the active range (plus
//   kFarReserveCells) would reach the last cell, so no artificial far boundary
//   condition is ever evaluated.

#include <algorithm>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <string>

#include "amps_mhd_reference/lagrangian_piston.hpp"
#include "gas_riemann_core.hpp"

namespace AMPS::MHD::Reference {
namespace {

using LD = long double;
constexpr const char* kWhere = "RunLagrangianPiston";
constexpr LD kPi = 3.141592653589793238462643383279502884L;

/// Cells beyond the last disturbed cell that are kept in the active range
/// (6 = maximal growth per three-stage step, + 2 cells of verified slack).
constexpr std::size_t kActiveMargin = 8;
/// Untouched ambient cells that must remain beyond the active range + 1.
constexpr std::size_t kFarReserveCells = 2;
/// cells = domain_m * intervals_per_2e9 / 2e9 must be an integer to this
/// relative tolerance (protects against a domain that is not a whole number
/// of mass intervals).
constexpr double kIntegralCellCountTolerance = 1.0e-9;
/// Hard cap on the number of steps (a run needing more is misconfigured).
constexpr std::int64_t kMaxSteps = 200000000;

std::string Fmt(double v) {
  std::ostringstream os;
  os.precision(17);
  os << v;
  return os.str();
}

[[noreturn]] void Fail(ErrorKind kind, const std::string& msg) {
  throw ReferenceError(kind, kWhere, msg);
}

/// van Leer (harmonic) limiter of two one-sided differences:
///   phi(a, b) = 2ab/(a+b) if ab > 0, else 0.
/// It is symmetric, returns 0 at extrema and when either difference is 0,
/// and is bounded by 2 min(|a|, |b|) (TVD region of Sweby's diagram).
inline double VanLeer(double a, double b) {
  const double ab = a * b;
  return ab > 0.0 ? 2.0 * ab / (a + b) : 0.0;
}

void ValidateConfig(const LagrangianPistonConfig& c) {
  auto positive = [](double v, const char* name) {
    if (!std::isfinite(v) || !(v > 0.0))
      Fail(ErrorKind::kInvalidInput,
           std::string(name) + " must be finite and > 0, got " + Fmt(v));
  };
  positive(c.piston_speed_m_s, "piston_speed_m_s (U)");
  if (!std::isfinite(c.gamma) || !(c.gamma > 1.0))
    Fail(ErrorKind::kInvalidInput, "gamma must be finite and > 1");
  positive(c.rho1_kg_m3, "rho1_kg_m3");
  positive(c.p1_Pa, "p1_Pa");
  if (!std::isfinite(c.ramp_s) || c.ramp_s < 0.0)
    Fail(ErrorKind::kInvalidInput, "ramp_s must be finite and >= 0");
  positive(c.t_end_s, "t_end_s");
  positive(c.front_t1_s, "front_t1_s");
  if (!(c.front_t1_s < c.front_t2_s) || !(c.front_t2_s <= c.t_end_s))
    Fail(ErrorKind::kInvalidInput,
         "front times must satisfy 0 < t1 < t2 <= t_end; got t1=" +
             Fmt(c.front_t1_s) + " t2=" + Fmt(c.front_t2_s) +
             " t_end=" + Fmt(c.t_end_s));
  positive(c.domain_m, "domain_m");
  if (c.intervals_per_2e9 < 1)
    Fail(ErrorKind::kInvalidInput, "intervals_per_2e9 must be >= 1");
  if (!std::isfinite(c.cfl) || !(c.cfl > 0.0) || !(c.cfl <= 1.0))
    Fail(ErrorKind::kInvalidInput, "cfl must lie in (0, 1]");
  if (!std::isfinite(c.dt_factor) || !(c.dt_factor > 0.0) ||
      !(c.dt_factor <= 1.0))
    Fail(ErrorKind::kInvalidInput, "dt_factor must lie in (0, 1]");
}

std::size_t CellCount(const LagrangianPistonConfig& c) {
  const LD exact = static_cast<LD>(c.domain_m) *
                   static_cast<LD>(c.intervals_per_2e9) /
                   static_cast<LD>(kResolutionReferenceLength_m);
  const LD rounded = std::round(exact);
  if (!(rounded >= 1.0L) ||
      std::fabs(exact - rounded) > kIntegralCellCountTolerance * rounded)
    Fail(ErrorKind::kInvalidInput,
         "domain_m * intervals_per_2e9 / 2e9 = " +
             Fmt(static_cast<double>(exact)) +
             " is not a whole number of mass intervals");
  const std::size_t n = static_cast<std::size_t>(rounded);
  if (n < kActiveMargin + kFarReserveCells + 4)
    Fail(ErrorKind::kInvalidInput,
         "domain holds only " + std::to_string(n) + " cells; at least " +
             std::to_string(kActiveMargin + kFarReserveCells + 4) +
             " are required");
  return n;
}

class Solver {
 public:
  explicit Solver(const LagrangianPistonConfig& c);
  LagrangianPistonResult Run();

 private:
  void EvaluateStage(const std::vector<double>& T, const std::vector<double>& V,
                     const std::vector<double>& E, double ts, std::size_t na,
                     int stage, double& cmax);
  bool Disturbed(std::size_t j) const {
    return tau_[j] != tau1_ || vel_[j] != 0.0 || ene_[j] != e1_;
  }
  double GeometricConsistency() const;
  LagrangianFrontRecord MeasureFront(double t) const;

  LagrangianPistonConfig cfg_;
  detail::IdealGasConstants g_;
  std::size_t N_;
  double dm_;
  double tau1_, e1_;
  double p1_eff_;  // ambient pressure as recovered by the stage (bitwise)
  double C1_;      // ambient Lagrangian sound speed rho1 a1 [kg m^-2 s^-1]

  // U^n and stage states (only the active range is ever written).
  std::vector<double> tau_, vel_, ene_;
  std::vector<double> stau_, svel_, sene_;
  // Stage primitives and reconstructed face values per cell.
  std::vector<double> P_, C_;
  std::vector<double> wl_t_, wl_v_, wl_p_, wr_t_, wr_v_, wr_p_;
  // Face fluxes of the current stage and the RK-weighted accumulation.
  std::vector<double> fu_, fp_, fpu_;
  std::vector<double> gu_, gp_, gpu_;
  // Face lab positions (long double accumulators).
  std::vector<LD> xf_;

  LD W_wall_ = 0.0L, I_wall_ = 0.0L, I_far_ = 0.0L, W_far_ = 0.0L;
  std::int64_t front_ = -1;
  double p_wall_stage1_ = 0.0;
  double current_time_ = 0.0;

  std::int64_t riemann_solves_ = 0, riemann_trivial_ = 0, riemann_iters_ = 0;
  int riemann_max_it_ = 0;
};

Solver::Solver(const LagrangianPistonConfig& c)
    : cfg_(c), g_(c.gamma), N_(CellCount(c)) {
  dm_ = c.rho1_kg_m3 * (kResolutionReferenceLength_m /
                        static_cast<double>(c.intervals_per_2e9));
  tau1_ = 1.0 / c.rho1_kg_m3;
  e1_ = c.p1_Pa * tau1_ / g_.gm1;  // v = 0
  // Ambient pressure exactly as the stage recovers it from (tau, v, e); used
  // for the far-face impulse so that the momentum budget is self-consistent.
  p1_eff_ = g_.gm1 * (e1_ - 0.5 * 0.0 * 0.0) / tau1_;
  C1_ = std::sqrt(g_.gamma * p1_eff_ / tau1_);

  tau_.assign(N_, tau1_);
  vel_.assign(N_, 0.0);
  ene_.assign(N_, e1_);
  stau_ = tau_;
  svel_ = vel_;
  sene_ = ene_;
  P_.assign(N_, 0.0);
  C_.assign(N_, 0.0);
  wl_t_.assign(N_, 0.0);
  wl_v_.assign(N_, 0.0);
  wl_p_.assign(N_, 0.0);
  wr_t_.assign(N_, 0.0);
  wr_v_.assign(N_, 0.0);
  wr_p_.assign(N_, 0.0);
  fu_.assign(N_ + 1, 0.0);
  fp_.assign(N_ + 1, 0.0);
  fpu_.assign(N_ + 1, 0.0);
  gu_.assign(N_ + 1, 0.0);
  gp_.assign(N_ + 1, 0.0);
  gpu_.assign(N_ + 1, 0.0);
  // Initial faces: x_f = f * dm * tau1 so that x_{f+1} - x_f = dm tau_j holds
  // at t = 0 (x_N equals domain_m to double rounding).
  xf_.resize(N_ + 1);
  const LD dx0 = static_cast<LD>(dm_) * static_cast<LD>(tau1_);
  for (std::size_t f = 0; f <= N_; ++f) xf_[f] = static_cast<LD>(f) * dx0;
}

// Evaluate face fluxes for the state (T, V, E) at stage time ts.  Cells
// 0..na-1 are updated by the caller; faces 0..na are produced here.
// Primitives are needed for cells 0..na+1 (cells na and na+1 are undisturbed
// ambient by the active-range invariant).  cmax accumulates the largest
// Lagrangian wave speed (rho a, wall shock mass flux, wall star impedance).
void Solver::EvaluateStage(const std::vector<double>& T,
                           const std::vector<double>& V,
                           const std::vector<double>& E, double ts,
                           std::size_t na, int stage, double& cmax) {
  const double gamma = g_.gamma, gm1 = g_.gm1;
  const std::size_t last = na;  // last cell needing face values

  // --- Primitive recovery: p = (gamma-1)(e - v^2/2)/tau. ---
  for (std::size_t j = 0; j <= last + 1; ++j) {
    const double tau = T[j], v = V[j];
    const double p = gm1 * (E[j] - 0.5 * v * v) / tau;
    if (!(tau > 0.0) || !(p > 0.0) || !std::isfinite(p) || !std::isfinite(tau)) {
      std::ostringstream os;
      os.precision(17);
      os << "non-physical cell state at t=" << ts << " s (stage " << stage
         << "), cell " << j << ": tau=" << tau << " v=" << v << " e=" << E[j]
         << " -> p=" << p;
      Fail(ErrorKind::kNonPhysicalState, os.str());
    }
    P_[j] = p;
    const double C = std::sqrt(gamma * p / tau);  // rho a
    C_[j] = C;
    if (C > cmax) cmax = C;
  }

  // --- Characteristic-limited reconstruction in mass coordinates. ---
  // Lagrangian system in (tau, v, p): eigenvalues 0, +C, -C with left
  // eigenvectors giving the characteristic increments
  //   alpha0 = C^2 dtau + dp   (entropy wave, speed 0)
  //   alphaP = C dv + dp       (acoustic wave, speed +C)
  //   alphaM = -C dv + dp      (acoustic wave, speed -C)
  // Each is limited with van Leer using the cell's own C (frozen
  // linearisation) and mapped back:
  //   dp = (alphaP + alphaM)/2, dv = (alphaP - alphaM)/(2C),
  //   dtau = (alpha0 - dp)/C^2.
  // Wall ghost (j = -1): mirror image in the wall frame,
  //   (tau, v, p)_{-1} = (tau_0, 2w - v_0, p_0).
  const double w = PistonVelocity_m_s(cfg_, ts);
  for (std::size_t j = 0; j <= last; ++j) {
    const double t0 = T[j], v0 = V[j], p0 = P_[j], C = C_[j];
    double tm, vm, pm;
    if (j == 0) {
      tm = t0;
      vm = 2.0 * w - v0;
      pm = p0;
    } else {
      tm = T[j - 1];
      vm = V[j - 1];
      pm = P_[j - 1];
    }
    const double tp = T[j + 1], vp = V[j + 1], pp = P_[j + 1];
    const double dLt = t0 - tm, dLv = v0 - vm, dLp = p0 - pm;
    const double dRt = tp - t0, dRv = vp - v0, dRp = pp - p0;
    const double C2 = C * C;
    const double s0 = VanLeer(C2 * dLt + dLp, C2 * dRt + dRp);
    const double sP = VanLeer(C * dLv + dLp, C * dRv + dRp);
    const double sM = VanLeer(-C * dLv + dLp, -C * dRv + dRp);
    const double dp = 0.5 * (sP + sM);
    const double dv = (sP - sM) / (2.0 * C);
    const double dtau = (s0 - dp) / C2;
    const double lt = t0 - 0.5 * dtau, lv = v0 - 0.5 * dv, lp = p0 - 0.5 * dp;
    const double rt = t0 + 0.5 * dtau, rv = v0 + 0.5 * dv, rp = p0 + 0.5 * dp;
    if (!(lt > 0.0) || !(lp > 0.0) || !(rt > 0.0) || !(rp > 0.0)) {
      std::ostringstream os;
      os.precision(17);
      os << "reconstruction produced a non-positive face value at t=" << ts
         << " s (stage " << stage << "), cell " << j << ": left(tau=" << lt
         << ", p=" << lp << ") right(tau=" << rt << ", p=" << rp
         << "); no positivity fix-up is applied by design";
      Fail(ErrorKind::kNonPhysicalState, os.str());
    }
    wl_t_[j] = lt;
    wl_v_[j] = lv;
    wl_p_[j] = lp;
    wr_t_[j] = rt;
    wr_v_[j] = rv;
    wr_p_[j] = rp;
  }

  // --- Piston face: exact one-sided Riemann problem, contact velocity w. ---
  {
    const detail::PistonFaceResult r = detail::SolvePistonFaceLagrangian(
        wl_t_[0], wl_v_[0], wl_p_[0], w, g_, kWhere);
    fu_[0] = w;
    fp_[0] = r.p;
    fpu_[0] = r.p * w;
    if (r.max_speed > cmax) cmax = r.max_speed;
    if (stage == 1) p_wall_stage1_ = r.p;
  }

  // --- Interior faces 1..na: exact two-state Riemann problems. ---
  for (std::size_t f = 1; f <= na; ++f) {
    const detail::StarResult s =
        detail::SolveStar(wr_t_[f - 1], wr_v_[f - 1], wr_p_[f - 1], wl_t_[f],
                          wl_v_[f], wl_p_[f], g_, kWhere);
    fu_[f] = s.u;
    fp_[f] = s.p;
    fpu_[f] = s.p * s.u;
    ++riemann_solves_;
    if (s.trivial) ++riemann_trivial_;
    riemann_iters_ += s.iterations;
    if (s.iterations > riemann_max_it_) riemann_max_it_ = s.iterations;
  }
}

double Solver::GeometricConsistency() const {
  LD worst = 0.0L;
  for (std::size_t j = 0; j < N_; ++j) {
    const LD dx = xf_[j + 1] - xf_[j];
    const LD ref = static_cast<LD>(dm_) * static_cast<LD>(tau_[j]);
    const LD rel = std::fabs(dx - ref) / ref;
    if (rel > worst) worst = rel;
  }
  return static_cast<double>(worst);
}

LagrangianFrontRecord Solver::MeasureFront(double t) const {
  LagrangianFrontRecord rec;
  rec.time_s = t;
  std::vector<double> xc(N_), rho(N_);
  for (std::size_t j = 0; j < N_; ++j) {
    xc[j] = static_cast<double>(0.5L * (xf_[j] + xf_[j + 1]));
    rho[j] = 1.0 / tau_[j];
  }
  try {
    rec.detail = LocateLeadingFront(xc, rho, cfg_.rho1_kg_m3, cfg_.front_options);
    rec.position_m = rec.detail.position_m;
    rec.ok = true;
  } catch (const ReferenceError& e) {
    rec.ok = false;
    rec.position_m = std::numeric_limits<double>::quiet_NaN();
    rec.error = e.what();
  }
  return rec;
}

LagrangianPistonResult Solver::Run() {
  const auto wall_start = std::chrono::steady_clock::now();
  LagrangianPistonResult res;
  res.cells = N_;
  res.dm_kg_m2 = dm_;

  // Landing targets: ramp end (if inside the run), both front times, t_end.
  std::vector<double> targets;
  if (cfg_.ramp_s > 0.0 && cfg_.ramp_s < cfg_.t_end_s)
    targets.push_back(cfg_.ramp_s);
  targets.push_back(cfg_.front_t1_s);
  targets.push_back(cfg_.front_t2_s);
  targets.push_back(cfg_.t_end_s);
  std::sort(targets.begin(), targets.end());
  targets.erase(std::unique(targets.begin(), targets.end()), targets.end());

  double t = 0.0;
  std::size_t next_target = 0;
  std::int64_t steps = 0;
  double min_dt = std::numeric_limits<double>::infinity(), max_dt = 0.0;
  double geom_worst = 0.0;
  std::int64_t min_buffer = static_cast<std::int64_t>(N_) - 1;
  bool have_front1 = false, have_front2 = false;
  const double courant = cfg_.cfl * cfg_.dt_factor;

  while (next_target < targets.size()) {
    if (++steps > kMaxSteps)
      Fail(ErrorKind::kInternalConsistency,
           "step cap " + std::to_string(kMaxSteps) + " exceeded at t=" + Fmt(t));
    current_time_ = t;

    // ---- Active range and causal-buffer guard. ----
    const std::size_t na =
        static_cast<std::size_t>(front_ + 1) + kActiveMargin;
    if (na + 2 + kFarReserveCells > N_)
      Fail(ErrorKind::kCausalBufferConsumed,
           "at t=" + Fmt(t) + " s the disturbance (last disturbed cell " +
               std::to_string(front_) + " of " + std::to_string(N_) +
               ") is within " + std::to_string(kActiveMargin + kFarReserveCells + 2) +
               " cells of the far end; enlarge --domain-m");

    // ---- Stage 1 at t: fluxes, then the time step. ----
    double cmax = C1_;
    EvaluateStage(tau_, vel_, ene_, t, na, 1, cmax);
    const double target = targets[next_target];
    const double remaining = target - t;
    double dt = courant * dm_ / cmax;
    bool land = false;
    if (!(dt > 0.0) || !std::isfinite(dt))
      Fail(ErrorKind::kInternalConsistency,
           "invalid time step " + Fmt(dt) + " at t=" + Fmt(t));
    if (dt >= remaining) {
      dt = remaining;
      land = true;
    } else if (2.0 * dt > remaining) {
      dt = 0.5 * remaining;  // two equal steps instead of a sliver
    }
    min_dt = std::min(min_dt, dt);
    max_dt = std::max(max_dt, dt);

    // SSP-RK3 (Shu-Osher) in increment form:
    //   U1 = U^n + dt L0
    //   U2 = U^n + dt (L0 + L1)/4                    (stage time t + dt/2)
    //   U^{n+1} = U^n + dt (L0 + L1 + 4 L2)/6
    // Algebraically identical to the convex Shu-Osher form; a zero flux
    // divergence leaves U^n bitwise unchanged.  The same weighted face
    // fluxes G = F0 + F1 + 4 F2 drive the cell update, the face positions and
    // the wall/far budgets, so the discrete budgets telescope exactly up to
    // rounding.
    for (std::size_t f = 0; f <= na; ++f) {
      gu_[f] = fu_[f];
      gp_[f] = fp_[f];
      gpu_[f] = fpu_[f];
    }
    const double c1 = dt / dm_;
    for (std::size_t j = 0; j < na; ++j) {
      stau_[j] = tau_[j] + c1 * (fu_[j + 1] - fu_[j]);
      svel_[j] = vel_[j] - c1 * (fp_[j + 1] - fp_[j]);
      sene_[j] = ene_[j] - c1 * (fpu_[j + 1] - fpu_[j]);
    }

    // ---- Stage 2 at t + dt. ----
    double cdummy = 0.0;
    EvaluateStage(stau_, svel_, sene_, t + dt, na, 2, cdummy);
    for (std::size_t f = 0; f <= na; ++f) {
      gu_[f] += fu_[f];
      gp_[f] += fp_[f];
      gpu_[f] += fpu_[f];
    }
    const double c2 = dt / (4.0 * dm_);
    for (std::size_t j = 0; j < na; ++j) {
      stau_[j] = tau_[j] + c2 * (gu_[j + 1] - gu_[j]);
      svel_[j] = vel_[j] - c2 * (gp_[j + 1] - gp_[j]);
      sene_[j] = ene_[j] - c2 * (gpu_[j + 1] - gpu_[j]);
    }

    // ---- Stage 3 at t + dt/2. ----
    EvaluateStage(stau_, svel_, sene_, t + 0.5 * dt, na, 3, cdummy);
    for (std::size_t f = 0; f <= na; ++f) {
      gu_[f] += 4.0 * fu_[f];
      gp_[f] += 4.0 * fp_[f];
      gpu_[f] += 4.0 * fpu_[f];
    }
    const double c3 = dt / (6.0 * dm_);
    for (std::size_t j = 0; j < na; ++j) {
      tau_[j] += c3 * (gu_[j + 1] - gu_[j]);
      vel_[j] -= c3 * (gp_[j + 1] - gp_[j]);
      ene_[j] -= c3 * (gpu_[j + 1] - gpu_[j]);
    }
    // Face trajectories and boundary integrals with the same weights.
    const LD dt6 = static_cast<LD>(dt) / 6.0L;
    for (std::size_t f = 0; f <= na; ++f) xf_[f] += dt6 * static_cast<LD>(gu_[f]);
    W_wall_ += dt6 * static_cast<LD>(gpu_[0]);
    I_wall_ += dt6 * static_cast<LD>(gp_[0]);
    // Far face N is undisturbed: u = 0, p = p1 exactly.
    I_far_ += static_cast<LD>(dt) * static_cast<LD>(p1_eff_);
    W_far_ += 0.0L;

    t = land ? target : t + dt;

    // ---- Advance the disturbance front (monotone, verified). ----
    {
      std::int64_t nf = front_;
      for (std::size_t j = na; j-- > static_cast<std::size_t>(front_ + 1);) {
        if (Disturbed(j)) {
          nf = static_cast<std::int64_t>(j);
          break;
        }
      }
      if (nf + 3 > static_cast<std::int64_t>(na))
        Fail(ErrorKind::kInternalConsistency,
             "disturbance reached active cell " + std::to_string(nf) +
                 " of active range " + std::to_string(na) +
                 " in one step: stencil-growth assumption violated");
      front_ = nf;
      const std::int64_t buffer = static_cast<std::int64_t>(N_) - 1 - front_;
      if (buffer < min_buffer) min_buffer = buffer;
    }

    // ---- Events at landing targets. ----
    if (land) {
      geom_worst = std::max(geom_worst, GeometricConsistency());
      if (t == cfg_.front_t1_s && !have_front1) {
        res.front1 = MeasureFront(t);
        have_front1 = true;
      }
      if (t == cfg_.front_t2_s && !have_front2) {
        res.front2 = MeasureFront(t);
        have_front2 = true;
      }
      if (cfg_.progress) {
        std::fprintf(stderr,
                     "[amhd-lagrangian-piston] t=%.6f s steps=%lld "
                     "disturbed_cells=%lld/%zu wall_work=%.9e J/m2\n",
                     t, static_cast<long long>(steps),
                     static_cast<long long>(front_ + 1), N_,
                     static_cast<double>(W_wall_));
      }
      ++next_target;
    }
  }
  if (!have_front1 || !have_front2)
    Fail(ErrorKind::kInternalConsistency, "front measurement times were not landed");

  // ---- Final diagnostics. ----
  res.steps = steps;
  res.t_final_s = t;
  res.min_dt_s = min_dt;
  res.max_dt_s = max_dt;
  res.wall_position_exact_m = PistonDisplacement_m(cfg_, t);
  res.wall_position_integrated_m = static_cast<double>(xf_[0]);
  res.wall_position_rel_error = static_cast<double>(
      std::fabs(xf_[0] - static_cast<LD>(res.wall_position_exact_m)) /
      std::fabs(static_cast<LD>(res.wall_position_exact_m)));
  res.wall_work_J_m2 = static_cast<double>(W_wall_);
  res.wall_impulse_Pa_s = static_cast<double>(I_wall_);
  res.wall_pressure_final_Pa = p_wall_stage1_;
  res.far_impulse_Pa_s = static_cast<double>(I_far_);
  res.far_work_J_m2 = static_cast<double>(W_far_);

  if (res.front1.ok && res.front2.ok) {
    res.front_speed_m_s = (res.front2.position_m - res.front1.position_m) /
                          (res.front2.time_s - res.front1.time_s);
  } else {
    res.front_speed_m_s = std::numeric_limits<double>::quiet_NaN();
  }

  res.front_cell = front_;
  res.far_buffer_cells = static_cast<std::int64_t>(N_) - 1 - front_;
  res.min_far_buffer_cells = min_buffer;
  res.far_buffer_m = static_cast<double>(
      xf_[N_] - xf_[static_cast<std::size_t>(front_ + 1)]);

  res.geometric_consistency_max_rel = std::max(geom_worst, GeometricConsistency());
  res.roundoff_tolerance =
      kRoundoffUlpsPerStep * static_cast<double>(steps) * DBL_EPSILON;

  // Budgets (long double sums over all cells).
  LD M0 = static_cast<LD>(N_) * static_cast<LD>(dm_);
  LD lab_mass = 0.0L, volume = 0.0L, P = 0.0L, Pabs = 0.0L, E = 0.0L;
  for (std::size_t j = 0; j < N_; ++j) {
    lab_mass += (xf_[j + 1] - xf_[j]) / static_cast<LD>(tau_[j]);
    volume += static_cast<LD>(dm_) * static_cast<LD>(tau_[j]);
    P += static_cast<LD>(dm_) * static_cast<LD>(vel_[j]);
    Pabs += std::fabs(static_cast<LD>(dm_) * static_cast<LD>(vel_[j]));
    E += static_cast<LD>(dm_) * static_cast<LD>(ene_[j]);
  }
  const LD E0 = static_cast<LD>(N_) * static_cast<LD>(dm_) * static_cast<LD>(e1_);
  const LD L0 = static_cast<LD>(N_) * static_cast<LD>(dm_) * static_cast<LD>(tau1_);
  res.total_mass_kg_m2 = static_cast<double>(M0);
  res.mass_budget_rel = static_cast<double>(std::fabs(lab_mass - M0) / M0);
  res.volume_budget_rel = static_cast<double>(
      std::fabs(volume - (L0 - static_cast<LD>(res.wall_position_exact_m))) / L0);
  {
    const LD expected = I_wall_ - I_far_;
    const LD scale = std::max({Pabs, std::fabs(I_wall_), std::fabs(I_far_)});
    res.momentum_budget_rel = static_cast<double>(std::fabs(P - expected) / scale);
  }
  {
    const LD expected = W_wall_ - W_far_;
    const LD scale = std::max({E0, E, std::fabs(W_wall_)});
    res.energy_budget_rel =
        static_cast<double>(std::fabs((E - E0) - expected) / scale);
  }
  res.initial_energy_J_m2 = static_cast<double>(E0);
  res.final_energy_J_m2 = static_cast<double>(E);
  res.final_momentum_kg_m_s_m2 = static_cast<double>(P);

  // Final per-cell profile.
  res.x_left_m.resize(N_);
  res.x_right_m.resize(N_);
  res.mass_kg_m2.resize(N_);
  res.momentum_kg_m_s_m2.resize(N_);
  res.energy_J_m2.resize(N_);
  res.rho_kg_m3.resize(N_);
  res.v_m_s.resize(N_);
  res.p_Pa.resize(N_);
  for (std::size_t j = 0; j < N_; ++j) {
    res.x_left_m[j] = static_cast<double>(xf_[j]);
    res.x_right_m[j] = static_cast<double>(xf_[j + 1]);
    res.mass_kg_m2[j] = dm_;
    res.momentum_kg_m_s_m2[j] = dm_ * vel_[j];
    res.energy_J_m2[j] = dm_ * ene_[j];
    res.rho_kg_m3[j] = 1.0 / tau_[j];
    res.v_m_s[j] = vel_[j];
    res.p_Pa[j] = g_.gm1 * (ene_[j] - 0.5 * vel_[j] * vel_[j]) / tau_[j];
  }

  res.riemann_solves = riemann_solves_;
  res.riemann_trivial = riemann_trivial_;
  res.riemann_newton_iterations = riemann_iters_;
  res.riemann_max_iterations = riemann_max_it_;
  res.wall_time_s = std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - wall_start)
                        .count();
  return res;
}

}  // namespace

double PistonVelocity_m_s(const LagrangianPistonConfig& c, double t_s) {
  if (c.ramp_s == 0.0) return c.piston_speed_m_s;  // sudden: w = U for t >= 0
  if (t_s >= c.ramp_s) return c.piston_speed_m_s;
  const LD s = std::sin(kPi * static_cast<LD>(t_s) / (2.0L * c.ramp_s));
  return static_cast<double>(static_cast<LD>(c.piston_speed_m_s) * s * s);
}

double PistonDisplacement_m(const LagrangianPistonConfig& c, double t_s) {
  const LD U = c.piston_speed_m_s, t = t_s, Tr = c.ramp_s;
  if (c.ramp_s == 0.0) return static_cast<double>(U * t);
  if (t_s <= c.ramp_s)
    return static_cast<double>(
        U * (t / 2.0L - Tr * std::sin(kPi * t / Tr) / (2.0L * kPi)));
  return static_cast<double>(U * (t - Tr / 2.0L));
}

LagrangianPistonResult RunLagrangianPiston(const LagrangianPistonConfig& config) {
  ValidateConfig(config);
  Solver solver(config);
  return solver.Run();
}

}  // namespace AMPS::MHD::Reference
