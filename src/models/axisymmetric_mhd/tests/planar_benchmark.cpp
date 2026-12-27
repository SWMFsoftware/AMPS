// tests/planar_benchmark.cpp -- §10 frozen planar benchmark BDAY-PMHD01..04
// on the NEW library (thin fixture adapter, proposal E1 last paragraph).
//
// Roles
//   --role release     frozen §10 rows for one scheme (default hlld2).  Rows
//                      are scored exactly as in the frozen fixture; nothing
//                      is relaxed.  Deep rows include the strict 0.015 local
//                      gate for every translating case.
//   --role historical  first-order HLL (hll1) replay of the archived failure:
//                      the frozen rows (truthful status, the local rows FAIL)
//                      plus reproduction rows comparing the deep local maxima
//                      with the archived 0.0396833978 and 0.0165470622 (E1).
//   --role matrix      §10 "diagnose before choosing a repair": one scheme at
//                      identical output times 0, 15, 45, 90, 135, 180 s with
//                      signed error profiles, start-up attempt and error
//                      records (first 32 accepted steps and the first second),
//                      the downstream material-trajectory probe of §10A, a
//                      translated sub-cell initialization and the mirrored
//                      problem.  DIAGNOSTIC rows only (no release vote).
//
// Option
//   --expected-fail R[,R...]  (release role) rows that a versioned owner
//                      decision records as FAIL: the step-start local rows of
//                      hlld2 (accepted limitation) and the known failures of
//                      an experimental method (DECISIONS.md item 19).  The
//                      rows are scored and written exactly as before; only the
//                      executable's exit status changes: 0 when the FAIL rows
//                      are exactly the listed ones, 1 otherwise.
//
// Exact states come from the independent oracle (reference/), the score is
// the frozen definition (analysis/planar_metrics), and every step traverses
// the production column (src/planar_column.cpp).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <sstream>

#include "amps_mhd/analysis/characteristics.hpp"
#include "amps_mhd/analysis/planar_metrics.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Clock = std::chrono::steady_clock;

namespace {

// Frozen §10 constants (proposal §10 table; fixture check_planar_mhd.cpp).
constexpr double kLengthM = 2e9;
constexpr double kJumpM = 7e8;
constexpr double kEndS = 180.0;
constexpr double kCfl = 0.35;
constexpr double kGamma = 5.0 / 3.0;
constexpr double kExclusionM = 1.6e8;
constexpr double kRatioGate = 0.95;
constexpr double kFinestL1Gate = 0.025;
constexpr double kLocalGate = 0.015;  // strict
constexpr double kMidpointCellsGate = 4.0;
constexpr double kContactPressureGate = 5e-13;  // units of p*
constexpr double kConservationGate = 3e-12;
constexpr double kBoundaryGate = 3e-9;
// Archived deep local maxima of the historical fixture (proposal E1, ten
// significant digits as published).  Reproduction tolerance: two units of
// the last published digit, i.e. 2e-10 absolute; this admits only
// round-off-level differences between the two implementations.
constexpr double kArchivedLocal[2] = {0.0396833978, 0.0165470622};
constexpr double kReproductionTol = 2e-10;

struct CaseDef {
  std::string id;
  bool contact = false;
  double bn = 0.0;
};

struct LevelResult {
  int cells = 0;
  Analysis::StepScore score;
  ColumnDiagnostics diag;
  double wall_s = 0.0;
};

Result<Planar::StepProblem> MakeProblem(const CaseDef& c, const Planar::Units& u, bool mirror) {
  ExactJump j;
  if (c.contact) {
    j = ContactOracle(u);
  } else {
    auto r = FastShockOracle(u, c.bn, kGamma);
    if (!r.ok()) return r.error();
    j = r.value();
  }
  Planar::StepProblem p;
  p.left = j.left;
  p.right = j.right;
  p.Bx_T = j.Bx_T;
  p.x0_m = kJumpM;
  p.length_m = kLengthM;
  p.exact_speed_m_s = j.speed_m_s;
  if (mirror) {
    // Reflection x -> L - x: v_x -> -v_x, B_x -> -B_x (ideal MHD is invariant
    // with B transformed as a polar vector); left and right states swap.
    Planar::StepProblem m = p;
    m.left = p.right;
    m.right = p.left;
    m.left.v.x = -p.right.v.x;
    m.right.v.x = -p.left.v.x;
    m.Bx_T = -p.Bx_T;
    m.x0_m = kLengthM - kJumpM;
    m.exact_speed_m_s = -p.exact_speed_m_s;
    return m;
  }
  return p;
}

Result<PlanarColumn> Build(const Planar::StepProblem& p, int n, const Scheme& s,
                           double offset_cells, const std::vector<double>& knots) {
  Planar::StepProblem q = p;
  q.x0_m += offset_cells * (p.length_m / n);
  PlanarConfig cfg = Planar::StepConfig(q, n, kGamma, kMu0);
  Apply(s, cfg);
  cfg.cfl = kCfl;
  cfg.knots_s = knots;
  return PlanarColumn::Create(cfg, Planar::StepCells(q, q.x0_m, n, kGamma, kMu0));
}

std::string Location(const Analysis::StepScore& s, double dx) {
  std::ostringstream o;
  o << "cell " << s.local_cell << " x=" << s.local_x_m / 1e6 << " Mm (" << s.local_side
    << ", " << ComponentName(s.local_component) << ", signed " << s.local_signed
    << ", dx=" << dx / 1e6 << " Mm)";
  return o.str();
}

// Evolve one level to 180 s and score it (release/historical roles).
Result<LevelResult> RunLevel(const Planar::StepProblem& p, int n, const Scheme& s) {
  const auto t0 = Clock::now();
  auto col = Build(p, n, s, 0.0, {});
  if (!col.ok()) return col.error();
  Status st = col.value().AdvanceTo(kEndS);
  if (!st.ok()) return st.error();
  auto sc = Analysis::ScoreStep(col.value(), p, Planar::Units(), kExclusionM);
  if (!sc.ok()) return sc.error();
  LevelResult r;
  r.cells = n;
  r.score = sc.value();
  r.diag = col.value().diagnostics();
  r.wall_s = Seconds(t0);
  return r;
}

ResultRow Base(const std::string& name, const std::string& oracle) {
  ResultRow r;
  r.name = name;
  r.oracle = oracle;
  return r;
}

void AddLevels(ResultRow& r, const std::vector<LevelResult>& L) {
  for (const auto& l : L) {
    const std::string n = std::to_string(l.cells);
    r.extra.push_back({"l1_" + n, l.score.profile_l1});
    r.extra.push_back({"local_" + n, l.score.local_max});
    r.extra.push_back({"local_left_" + n, l.score.local_max_left});
    r.extra.push_back({"local_right_" + n, l.score.local_max_right});
    r.extra.push_back({"midpoint_cells_" + n, l.score.midpoint_cells});
    r.extra.push_back({"steps_" + n, static_cast<double>(l.diag.accepted_steps)});
    r.extra.push_back({"rejected_" + n, static_cast<double>(l.diag.rejected_attempts)});
    r.extra.push_back({"solver_fallbacks_" + n, static_cast<double>(l.diag.solver_fallbacks)});
    r.extra.push_back({"slope_reductions_" + n, static_cast<double>(l.diag.slope_reductions)});
    r.extra.push_back({"min_internal_fraction_" + n, l.diag.min_internal_energy_fraction});
    r.extra.push_back({"wall_s_" + n, l.wall_s});
  }
}

// Frozen §10 rows for one case on one mesh set.  Returns false on ERROR.
bool ScoreCase(RunContext& ctx, const std::string& prefix, const CaseDef& c, bool deep,
               const Scheme& s, std::vector<LevelResult>* keep) {
  const auto t0 = Clock::now();
  const std::string mesh = deep ? "deep" : "bounded";
  const std::string base = prefix + "." + c.id + "." + mesh;
  const std::string oracle = c.contact ? "exact translated contact (E1 values)"
                                       : "independent RH root (reference/planar_jump)";
  const std::vector<int> levels = deep ? std::vector<int>{1600, 3200, 6400}
                                       : std::vector<int>{400, 800, 1600};
  auto prob = MakeProblem(c, Planar::Units(), false);
  std::vector<LevelResult> L;
  std::string error;
  if (!prob.ok()) error = prob.error().Describe();
  for (int n : levels) {
    if (!error.empty()) break;
    auto r = RunLevel(prob.value(), n, s);
    if (!r.ok()) {
      error = r.error().Describe();
      break;
    }
    std::cout << "EVIDENCE " << base << ' ' << n << " l1=" << r.value().score.profile_l1
              << " local=" << r.value().score.local_max << " mid=" << r.value().score.midpoint_cells
              << " cons=" << r.value().score.conservation_residual
              << " bnd=" << r.value().score.boundary_error
              << " pdef=" << r.value().score.contact_pressure_defect
              << " steps=" << r.value().diag.accepted_steps
              << " fallbacks=" << r.value().diag.solver_fallbacks << " wall_s=" << r.value().wall_s << '\n';
    L.push_back(r.value());
  }
  const double elapsed = Seconds(t0);
  if (!error.empty()) {
    ResultRow r = Base(base, oracle);
    r.status = "ERROR";
    r.reason = error;
    r.elapsed_s = elapsed;
    Emit(ctx, r);
    return false;
  }
  const auto& fin = L.back().score;
  const double dx_fin = kLengthM / L.back().cells;
  bool all = true;
  auto finish = [&](ResultRow& r, bool pass) {
    r.status = pass ? "PASS" : "FAIL";
    r.elapsed_s = elapsed;
    AddLevels(r, L);
    all = all && pass;
    Emit(ctx, r);
  };
  {
    ResultRow r = Base(base + ".convergence", oracle);
    const double r1 = L[1].score.profile_l1 / L[0].score.profile_l1;
    const double r2 = L[2].score.profile_l1 / L[1].score.profile_l1;
    r.measured = fin.profile_l1;
    r.unit = "scaled L1";
    r.threshold = kFinestL1Gate;
    r.comparison = "<";
    r.reason = "successive ratios " + Fmt(r1) + ", " + Fmt(r2) + " (each < 0.95 required)";
    r.extra.push_back({"ratio_1", r1});
    r.extra.push_back({"ratio_2", r2});
    finish(r, r1 < kRatioGate && r2 < kRatioGate && fin.profile_l1 < kFinestL1Gate);
  }
  {
    ResultRow r = Base(base + ".position", oracle);
    double worst = 0.0;
    bool unique = true;
    for (const auto& l : L) {
      worst = std::max(worst, l.score.midpoint_cells);
      unique = unique && l.score.midpoint_crossings == 1;
    }
    r.measured = worst;
    r.unit = "cells";
    r.threshold = kMidpointCellsGate;
    r.comparison = "<=";
    if (!unique) {
      // The frozen fixture treats a missing or repeated crossing as an
      // error of the measurement (Require), not as a FAIL.
      r.status = "ERROR";
      r.reason = "density midpoint crossing missing or not unique";
      r.elapsed_s = elapsed;
      AddLevels(r, L);
      Emit(ctx, r);
      all = false;
    } else {
      finish(r, worst <= kMidpointCellsGate);
    }
  }
  {
    ResultRow r = Base(base + ".conservation", "compensated ledger closure");
    double worst = 0.0;
    for (const auto& l : L) worst = std::max(worst, l.score.conservation_residual);
    r.measured = worst;
    r.unit = "relative";
    r.threshold = kConservationGate;
    r.comparison = "<=";
    finish(r, worst <= kConservationGate);
  }
  {
    ResultRow r = Base(base + ".boundary", "exact boundary support V t (U_L - U_R)");
    double worst = 0.0;
    for (const auto& l : L) worst = std::max(worst, l.score.boundary_error);
    r.measured = worst;
    r.unit = "unit x L";
    r.threshold = kBoundaryGate;
    r.comparison = "<=";
    finish(r, worst <= kBoundaryGate);
  }
  if (c.contact) {
    ResultRow r = Base(base + ".contact_pressure", oracle);
    r.measured = fin.contact_pressure_defect;
    r.unit = "p*";
    r.threshold = kContactPressureGate;
    r.comparison = "<=";
    finish(r, fin.contact_pressure_defect <= kContactPressureGate);
  }
  if (deep) {
    ResultRow r = Base(base + ".local", oracle);
    r.measured = fin.local_max;
    r.unit = "scaled conserved";
    r.threshold = kLocalGate;
    r.comparison = "<";
    r.max_location = Location(fin, dx_fin);
    r.reason = "left side " + Fmt(fin.local_max_left) + ", right side " + Fmt(fin.local_max_right);
    finish(r, fin.local_max < kLocalGate);
  }
  if (keep) *keep = L;
  std::cout << '[' << c.id << ' ' << mesh << "] " << (all ? "PASS" : "FAIL") << " (frozen fixture combination)\n";
  return true;
}

// BDAY-PMHD04: uniform preservation, rewind, invalid state, atomic rejection.
void Refusal(RunContext& ctx, const std::string& prefix, const Scheme& s) {
  const auto t0 = Clock::now();
  Planar::Units u;
  ResultRow r = Base(prefix + ".PMHD04.refusal", "exact invariance of a uniform state");
  r.unit = "checks failed";
  r.threshold = 0;
  r.comparison = "==";
  const Primitive q = u.Scaled(1.2, 0.31, 0.3, 0.2, -0.7, -0.4, 0.6);
  Planar::StepProblem p;
  p.left = p.right = q;
  p.Bx_T = -0.3 * u.B_T();
  // Fixture geometry: 16 cells of width 0.1 L each.
  p.length_m = 16 * 0.1 * u.length_m;
  p.x0_m = 0.0;
  PlanarConfig cfg = Planar::StepConfig(p, 16, kGamma, kMu0);
  Apply(s, cfg);
  cfg.cfl = kCfl;
  std::vector<std::string> failed;
  auto col = PlanarColumn::Create(cfg, Planar::StepCells(p, 0.0, 16, kGamma, kMu0));
  if (!col.ok()) {
    r.status = "ERROR";
    r.reason = col.error().Describe();
    Emit(ctx, r);
    return;
  }
  PlanarColumn& c = col.value();
  const PlanarCells initial = c.cells();
  Status st = c.AdvanceTo(kEndS);
  if (!st.ok()) failed.push_back("uniform advance: " + st.error().Describe());
  if (c.diagnostics().accepted_steps == 0) failed.push_back("no steps taken");
  for (int k = 0; k < kComponents; ++k) {
    if (c.cells().q[k] != initial.q[k]) failed.push_back(std::string("uniform state changed: ") + ComponentName(k));
    if (c.ledger()[k].inflow != 0.0) failed.push_back(std::string("nonzero ledger: ") + ComponentName(k));
  }
  // Rewind must be refused without any change.
  const PlanarCells held = c.cells();
  const double held_t = c.time();
  Status back = c.AdvanceTo(0.0);
  if (back.ok() || back.error().code != Code::invalid_input) failed.push_back("rewind not refused");
  // Invalid density / pressure must be refused at construction.
  for (int which = 0; which < 2; ++which) {
    PlanarCells bad = Planar::StepCells(p, 0.0, 16, kGamma, kMu0);
    if (which == 0) bad.q[kMass][5] = 0.0;
    else bad.q[kEnergy][5] = 0.0;  // zero total energy -> negative pressure
    auto b = PlanarColumn::Create(cfg, bad);
    if (b.ok() || b.error().code != Code::invalid_input)
      failed.push_back(which == 0 ? "zero density accepted" : "negative pressure accepted");
  }
  // Atomic rejection through the real advancement path: inject a fault in
  // every stage evaluation; the step must be exhausted after 1 + 8 attempts
  // and leave state, time and ledger bitwise unchanged.
  {
    PlanarConfig fc = cfg;
    int calls = 0;
    fc.stage_fault = [&calls](int, double) { ++calls; return true; };
    auto f = PlanarColumn::Create(fc, Planar::StepCells(p, 0.0, 16, kGamma, kMu0));
    if (!f.ok()) failed.push_back("fault column: " + f.error().Describe());
    else {
      const PlanarCells before = f.value().cells();
      Status fs = f.value().AdvanceTo(1.0);
      if (fs.ok() || fs.error().code != Code::exhausted) failed.push_back("injected faults not exhausted");
      if (f.value().cells().q != before.q || f.value().time() != 0.0) failed.push_back("rejected attempt changed state");
      if (f.value().diagnostics().rejected_attempts != 9) failed.push_back("expected 9 rejected attempts");
      for (int k = 0; k < kComponents; ++k)
        if (f.value().ledger()[k].inflow != 0.0) failed.push_back("rejected attempt changed ledger");
    }
  }
  if (c.cells().q != held.q || c.time() != held_t) failed.push_back("refusal changed the accepted state");
  r.measured = static_cast<double>(failed.size());
  r.status = failed.empty() ? "PASS" : "FAIL";
  for (const auto& f : failed) r.reason += (r.reason.empty() ? "" : "; ") + f;
  if (failed.empty()) r.reason = "uniform steps " + std::to_string(c.diagnostics().accepted_steps);
  r.elapsed_s = Seconds(t0);
  Emit(ctx, r);
}

// ---------------------------------------------------------------------------
// Diagnostic matrix
// ---------------------------------------------------------------------------
void Matrix(RunContext& ctx, const CaseDef& c, const Scheme& s, const std::string& dir) {
  const auto t0 = Clock::now();
  const std::vector<double> times = {15.0, 45.0, 90.0, 135.0, 180.0};
  const std::string base = "matrix." + s.name + "." + c.id;
  auto prob = MakeProblem(c, Planar::Units(), false);
  if (!prob.ok()) {
    ResultRow r = Base(base, "oracle");
    r.status = "ERROR";
    r.reason = prob.error().Describe();
    Emit(ctx, r);
    return;
  }
  const Planar::StepProblem& p = prob.value();
  const Planar::Units u;
  // Downstream lab speed v2x for the §10A material-trajectory probe.
  const double v2x = p.left.v.x;
  for (int n : {1600, 3200, 6400}) {
    const double dx = kLengthM / n;
    PlanarConfig cfg = Planar::StepConfig(p, n, kGamma, kMu0);
    Apply(s, cfg);
    cfg.cfl = kCfl;
    cfg.knots_s = times;
    cfg.attempt_log_min_steps = 32;  // §10A: first 32 accepted steps ...
    cfg.attempt_log_min_time_s = 1.0;  // ... and the first second, whichever ends later
    // Every failure writes an ERROR row under the row's own name (the
    // inventory requires DIAGNOSTIC there, so the receipt fails visibly).
    const std::string row_name = base + "." + std::to_string(n) + ".local";
    auto emit_error = [&](const std::string& why) {
      ResultRow r = Base(row_name, "oracle");
      r.status = "ERROR";
      r.reason = why;
      r.elapsed_s = Seconds(t0);
      Emit(ctx, r);
    };
    auto col = PlanarColumn::Create(cfg, Planar::StepCells(p, p.x0_m, n, kGamma, kMu0));
    if (!col.ok()) {
      emit_error(col.error().Describe());
      continue;
    }
    PlanarColumn& C = col.value();
    // Start-up error window: +-40 cells around the exact jump after each of
    // the first 32 accepted steps / first second.
    std::vector<std::vector<double>> startup;
    auto observer = [&](const PlanarColumn& cc) {
      if (cc.diagnostics().accepted_steps > 32 && cc.time() > 1.0) return;
      const double xj = p.x0_m + p.exact_speed_m_s * cc.time();
      const int j = static_cast<int>(xj / dx);
      const auto prof = Analysis::StepErrorProfile(cc, p, u);
      for (int i = std::max(0, j - 40); i < std::min(n, j + 40); ++i) {
        std::vector<double> row = {static_cast<double>(cc.diagnostics().accepted_steps), cc.time(),
                                   static_cast<double>(i - j), prof[i].x_m};
        for (double e : prof[i].signed_error) row.push_back(e);
        startup.push_back(row);
      }
    };
    std::vector<std::vector<double>> traj;
    // t = 0 profile (initialization error is exactly zero by construction).
    bool failed = false;
    for (double t : times) {
      Status st = C.AdvanceTo(t, observer);
      if (!st.ok()) {
        emit_error("t=" + Fmt(t) + " s: " + st.error().Describe());
        failed = true;
        break;
      }
      const auto prof = Analysis::StepErrorProfile(C, p, u);
      if (n == 6400 || t == 180.0) {
        std::vector<std::vector<double>> rows;
        for (const auto& pr : prof) {
          std::vector<double> row = {pr.x_m};
          for (double e : pr.signed_error) row.push_back(e);
          rows.push_back(row);
        }
        WriteTable(dir + "/" + base + "." + std::to_string(n) + ".t" + std::to_string(static_cast<int>(t)) + ".tsv",
                   {"x_m", "mass", "momentum_x", "momentum_y", "momentum_z", "B_y", "B_z", "energy"}, rows);
      }
      // §10A probe: worst signed momentum_x and density error within 30 Mm of
      // the predicted material trajectory x0 + v2x t (contact: no probe).
      if (!c.contact) {
        const double xm = p.x0_m + v2x * t;
        double best = 0.0, bx = 0.0, rho_at = 0.0;
        int at = -1;
        for (int i = 0; i < n; ++i) {
          const auto& pr = prof[i];
          if (std::fabs(pr.x_m - xm) <= 3e7 && std::fabs(pr.signed_error[kMomX]) > std::fabs(best)) {
            best = pr.signed_error[kMomX];
            bx = pr.x_m;
            rho_at = pr.signed_error[kMass];
            at = i;
          }
        }
        // Characteristic amplitudes of the local defect about the exact
        // downstream state (regular basis only; PMHD02 has B_n = 0 where
        // the Alfven, slow and entropy speeds coincide).
        std::vector<double> row = {static_cast<double>(n), t, xm, bx, best, rho_at,
                                   (p.x0_m + p.exact_speed_m_s * t - bx)};
        Analysis::CharacteristicProjection cp;
        if (at >= 0) {
          auto q = C.primitive(at);
          if (q.ok()) cp = Analysis::ProjectCharacteristics(p.left, q.value(), p.Bx_T, kGamma, kMu0, u);
        }
        row.push_back(cp.regular ? 1.0 : 0.0);
        for (int k = 0; k < 7; ++k) row.push_back(cp.regular ? cp.amplitude[k] : std::nan(""));
        traj.push_back(row);
      }
    }
    if (failed) continue;  // never score a column that stopped before 180 s
    auto sc = Analysis::ScoreStep(C, p, u, kExclusionM);
    if (!sc.ok()) {
      emit_error(sc.error().Describe());
      continue;
    }
    ResultRow r = Base(row_name, "independent RH root / exact contact");
    r.status = "DIAGNOSTIC";
    r.measured = sc.value().local_max;
    r.unit = "scaled conserved";
    r.threshold = kLocalGate;
    r.comparison = "<";
    r.max_location = Location(sc.value(), dx);
    r.reason = "matrix replay with output knots (no release vote)";
    r.extra = {{"l1", sc.value().profile_l1},
               {"local_left", sc.value().local_max_left},
               {"local_right", sc.value().local_max_right},
               {"steps", static_cast<double>(C.diagnostics().accepted_steps)},
               {"rejected", static_cast<double>(C.diagnostics().rejected_attempts)},
               {"solver_fallbacks", static_cast<double>(C.diagnostics().solver_fallbacks)},
               {"degenerate_limit_faces", static_cast<double>(C.diagnostics().degenerate_limit_faces)},
               {"slope_reductions", static_cast<double>(C.diagnostics().slope_reductions)}};
    for (int b = 0; b < kBranchCount; ++b)
      r.extra.push_back({std::string("branch_") + BranchName(static_cast<Branch>(b)),
                         static_cast<double>(C.diagnostics().branch_counts[b])});
    r.elapsed_s = Seconds(t0);
    Emit(ctx, r);
    // Start-up records.
    std::vector<std::vector<double>> att;
    for (const auto& a : C.diagnostics().attempts)
      att.push_back({a.t_s, a.dt_s, a.accepted ? 1.0 : 0.0, a.stage_courant[0], a.stage_courant[1],
                     static_cast<double>(a.fallbacks), static_cast<double>(a.slope_reductions)});
    WriteTable(dir + "/" + base + "." + std::to_string(n) + ".attempts.tsv",
               {"t_s", "dt_s", "accepted", "courant_stage0", "courant_stage1", "fallbacks", "slope_reductions"}, att);
    WriteTable(dir + "/" + base + "." + std::to_string(n) + ".startup.tsv",
               {"step", "t_s", "cell_offset", "x_m", "mass", "momentum_x", "momentum_y", "momentum_z", "B_y", "B_z", "energy"},
               startup);
    if (!traj.empty())
      WriteTable(dir + "/" + base + "." + std::to_string(n) + ".trajectory.tsv",
                 {"cells", "t_s", "x_material_m", "x_peak_m", "momentum_x_err", "mass_err", "lag_from_shock_m",
                  "basis_regular", "amp_fast-", "amp_alfven-", "amp_slow-", "amp_entropy", "amp_slow+", "amp_alfven+",
                  "amp_fast+"},
                 traj);
  }
  // Translated sub-cell initialization (0.37 cell offset, exact averages)
  // and the mirrored problem, finest deep mesh only.
  for (int variant = 0; variant < 2; ++variant) {
    const int n = 6400;
    const double dx = kLengthM / n;
    ResultRow r = Base(base + (variant == 0 ? ".subcell_offset" : ".mirror") + ".6400.local", "oracle");
    auto fail = [&](const std::string& why) {
      r.status = "ERROR";
      r.reason = why;
      r.elapsed_s = Seconds(t0);
      Emit(ctx, r);
    };
    auto pm = MakeProblem(c, u, variant == 1);
    if (!pm.ok()) {
      fail(pm.error().Describe());
      continue;
    }
    Planar::StepProblem q = pm.value();
    if (variant == 0) q.x0_m += 0.37 * dx;
    auto col = Build(q, n, s, 0.0, {});
    if (!col.ok()) {
      fail(col.error().Describe());
      continue;
    }
    Status st = col.value().AdvanceTo(kEndS);
    if (!st.ok()) {
      fail(st.error().Describe());
      continue;
    }
    auto sc = Analysis::ScoreStep(col.value(), q, u, kExclusionM);
    if (!sc.ok()) {
      fail(sc.error().Describe());
      continue;
    }
    r.status = "DIAGNOSTIC";
    r.measured = sc.value().local_max;
    r.unit = "scaled conserved";
    r.threshold = kLocalGate;
    r.comparison = "<";
    r.max_location = Location(sc.value(), dx);
    r.reason = variant == 0 ? "jump offset by 0.37 cell with exact cut-cell averages"
                            : "mirrored problem (shock moving toward -x)";
    r.extra = {{"l1", sc.value().profile_l1}};
    r.elapsed_s = Seconds(t0);
    Emit(ctx, r);
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv,
                          {"group-dir", "group", "test-name", "role", "scheme", "cases", "mesh", "variant", "expected-fail"},
                          {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "planar_benchmark"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  // Parameter study only: register a shock-layer variant before the scheme
  // name is resolved (see RegisterShockLayerVariant).
  if (a.has("variant")) {
    Status vs = RegisterShockLayerVariant(a.get("variant"));
    if (!vs.ok()) {
      std::cerr << vs.error().Describe() << '\n';
      return 2;
    }
  }
  const std::string role = a.get("role", "release");
  auto scheme = SchemeByName(a.get("scheme", role == "historical" ? "hll1" : "hlld2"));
  if (!scheme.ok()) {
    std::cerr << scheme.error().Describe() << '\n';
    return 2;
  }
  std::vector<CaseDef> cases;
  for (const auto& id : a.list("cases")) {
    if (id == "PMHD01") cases.push_back({id, false, 0.57});
    else if (id == "PMHD02") cases.push_back({id, false, 0.0});
    else if (id == "PMHD03") cases.push_back({id, true, 0.57});
    else if (id == "PMHD04") cases.push_back({id, false, 0.0});
    else {
      std::cerr << "unknown case " << id << '\n';
      return 2;
    }
  }
  const std::string mesh = a.get("mesh", "bounded");
  if (mesh != "bounded" && mesh != "deep") {
    std::cerr << "mesh must be bounded or deep\n";
    return 2;
  }
  RunContext& C = ctx.value();
  int reproduction_failures = 0;
  const std::string prefix = role == "historical" ? "historical" : scheme.value().name;
  if (role == "matrix") {
    auto dir = C.ArtifactDir();
    if (!dir.ok()) {
      std::cerr << dir.error().Describe() << '\n';
      return 2;
    }
    for (const auto& c : cases)
      if (c.id != "PMHD04") Matrix(C, c, scheme.value(), dir.value());
  } else if (role == "release" || role == "historical") {
    for (const auto& c : cases) {
      if (c.id == "PMHD04") {
        Refusal(C, prefix, scheme.value());
        continue;
      }
      std::vector<LevelResult> L;
      ScoreCase(C, prefix, c, mesh == "deep", scheme.value(), &L);
      if (role == "historical" && mesh == "deep" && !c.contact && L.size() == 3) {
        const double archived = kArchivedLocal[c.bn != 0.0 ? 0 : 1];
        ResultRow r = Base(prefix + "." + c.id + ".deep.reproduction",
                           "archived fixture output (proposal E1, 18 Dec 2026)");
        r.measured = L.back().score.local_max;
        r.unit = "scaled conserved";
        r.threshold = archived;
        r.comparison = "within 2e-10 of";
        r.status = std::fabs(r.measured - archived) <= kReproductionTol ? "PASS" : "FAIL";
        reproduction_failures += r.status != "PASS";
        r.reason = "difference " + Fmt(r.measured - archived);
        Emit(C, r);
      }
    }
  } else {
    std::cerr << "role must be release, historical or matrix\n";
    return 2;
  }
  // Exit status: 1 if any FAIL or ERROR row was written (diagnostic rows
  // never fail the executable); the group receipt decides release.  In the
  // historical role the frozen local rows are EXPECTED to fail (the archived
  // failure must persist); the executable then fails only on an ERROR or a
  // failed reproduction, and the receipt checks every row's status.
  if (role == "historical") return (C.count("ERROR") + reproduction_failures) ? 1 : 0;
  // --expected-fail ROW[,ROW...]: rows recorded as FAIL by a versioned owner
  // decision (an accepted limitation of the default candidate, or the known
  // failures of an experimental method; DECISIONS.md item 19).  The rows are
  // still written as FAIL.  The executable then exits 0 only when the set of
  // FAIL rows is EXACTLY the expected one: an expected row that no longer
  // fails, or any other failing row, gives exit 1.  The group receipt checks
  // the same statuses independently against its inventory.
  if (a.has("expected-fail")) {
    std::vector<std::string> expected = a.list("expected-fail");
    std::vector<std::string> failed = C.names("FAIL");
    std::sort(expected.begin(), expected.end());
    std::sort(failed.begin(), failed.end());
    if (failed != expected) {
      std::cerr << "FAIL rows differ from --expected-fail: written {";
      for (const auto& n : failed) std::cerr << ' ' << n;
      std::cerr << " }, expected {";
      for (const auto& n : expected) std::cerr << ' ' << n;
      std::cerr << " }\n";
    } else if (!failed.empty()) {
      std::cout << "expected FAIL rows present (recorded as FAIL, no change of status):";
      for (const auto& n : failed) std::cout << ' ' << n;
      std::cout << '\n';
    }
    return (failed != expected || C.count("ERROR")) ? 1 : 0;
  }
  return (C.count("FAIL") + C.count("ERROR")) ? 1 : 0;
}
