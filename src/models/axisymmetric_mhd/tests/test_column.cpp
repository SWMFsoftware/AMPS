// tests/test_column.cpp -- unit tests of the planar column through its
// production advancement path (src/planar_column.cpp).
//
// Each check is an invariant with an exact or independent expectation:
//   gcl_uniform_translation  uniform state on a translating mesh with exterior
//                            boundaries stays bitwise uniform; zero receipts
//   galilean_column          a fixed-grid run equals the same physical problem
//                            on a grid translating at constant w (lab states)
//                            after the Galilean map of conserved variables
//   mirror_symmetry          x -> L-x reflection of PMHD01 (short run)
//   stationary_contact_hlld  HLLD keeps a stationary contact exactly
//   conservation_closure     ledger closure on a nonuniform problem
//   wall_mass_and_work_bn0, _bn01
//                            moving wall: zero mass receipt (bitwise) and the
//                            accumulated work equals the wall energy receipt
//   exact_landing            knots and the target are hit exactly
//   halving_retry            three injected stage faults: the step is retried
//                            and accepted with exactly dt/8 (exhaustion and the
//                            bitwise-unchanged parent are checked by the
//                            PMHD04 refusal row of amhd-planar-benchmark)
//   ramp_wall_position_180s  closed-form x_w(180 s) = 224 Mm
//   characteristic_projection  entropy-mode attribution; B_n = 0 irregular
//   config_refusals          invalid configurations are refused with codes
#include <algorithm>
#include <chrono>
#include <functional>
#include <cmath>
#include <iostream>
#include <string>

#include "amps_mhd/analysis/characteristics.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Clock = std::chrono::steady_clock;

namespace {

constexpr double kGamma = 5.0 / 3.0;
// Round-off tolerance for comparisons of two different but algebraically
// equivalent evaluation orders over O(10^3) steps: 1e-11 of the §10 unit.
constexpr double kRoundoffTol = 1e-11;

struct Checker {
  RunContext* ctx;
  int failures = 0;
  void Row(const std::string& name, bool pass, double measured, const std::string& unit,
           double threshold, const std::string& cmp, const std::string& reason,
           const std::string& oracle, double elapsed) {
    ResultRow r;
    r.name = "column." + name;
    r.status = pass ? "PASS" : "FAIL";
    r.measured = measured;
    r.unit = unit;
    r.threshold = threshold;
    r.comparison = cmp;
    r.reason = reason;
    r.oracle = oracle;
    r.elapsed_s = elapsed;
    failures += !pass;
    Emit(*ctx, r);
  }
  void Error(const std::string& name, const std::string& why) {
    ResultRow r;
    r.name = "column." + name;
    r.status = "ERROR";
    r.reason = why;
    failures += 1;
    Emit(*ctx, r);
  }
};

Planar::Units U;

PlanarConfig Hlld2(PlanarConfig c) {
  c.solver = FindFaceSolver("hlld").value();
  c.reconstruction = Reconstruction::mc;
  c.integrator = Integrator::ssprk2;
  c.timestep = TimestepRule::cellwise;
  c.cfl = 0.35;
  return c;
}

void GclUniform(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.3, 0.4, 0.7, -0.2, 0.1, 0.5, -0.3);
  p.Bx_T = 0.4 * U.B_T();
  p.length_m = 2e8;
  PlanarConfig c = Hlld2(Planar::StepConfig(p, 64, kGamma, kMu0));
  Planar::PistonProblem ramp;  // borrow the exact ramp kinematics
  ramp.ramp_s = 40.0;
  c.motion.speed = [ramp](double t) { return ramp.speed(t); };
  c.motion.displacement = [ramp](double t) { return ramp.displacement(t); };
  c.knots_s = {40.0};
  auto col = PlanarColumn::Create(c, Planar::StepCells(p, 0.0, 64, kGamma, kMu0));
  if (!col.ok()) return ck.Error("gcl_uniform_translation", col.error().Describe());
  const PlanarCells init = col.value().cells();
  Status s = col.value().AdvanceTo(60.0);
  if (!s.ok()) return ck.Error("gcl_uniform_translation", s.error().Describe());
  double worst = 0.0;
  const auto scale = U.component_scale();
  const double dx = col.value().dx();
  for (int k = 0; k < kComponents; ++k)
    for (int i = 0; i < 64; ++i)
      worst = std::max(worst, std::fabs(col.value().cells().q[k][i] - init.q[k][i]) / (dx * scale[k]));
  double inflow = 0.0;
  for (int k = 0; k < kComponents; ++k) inflow = std::max(inflow, std::fabs(col.value().ledger()[k].inflow));
  ck.Row("gcl_uniform_translation", worst == 0.0 && inflow == 0.0, worst, "scaled change", 0.0, "==",
         "steps " + std::to_string(col.value().diagnostics().accepted_steps) + ", max |inflow| " + Fmt(inflow),
         "exact: uniform state is invariant under rigid translation", Seconds(t0));
}

// Galilean map of planar cell integrals from the lab frame to a frame moving
// with constant velocity w along x: m' = m - rho w, E' = E - m_x w + rho w^2/2.
void ToMovingFrame(PlanarCells& c, double w) {
  for (int i = 0; i < c.size(); ++i) {
    const double rho = c.q[kMass][i], mx = c.q[kMomX][i];
    c.q[kEnergy][i] += -mx * w + 0.5 * rho * w * w;
    c.q[kMomX][i] = mx - rho * w;
  }
}

void GalileanColumn(Checker& ck) {
  const auto t0 = Clock::now();
  const double w = 0.8 * U.u_m_s;
  Planar::StepProblem lab;
  lab.left = U.Scaled(2.0, 1.0, 0.9, 0.2, -0.1, 0.6, 0.2);
  lab.right = U.Scaled(1.0, 0.3, 0.1, -0.3, 0.2, 0.9, -0.4);
  lab.Bx_T = 0.5 * U.B_T();
  lab.length_m = 4e8;
  lab.x0_m = 2e8;
  const int n = 200;
  const double tend = 40.0;
  // (a) translating grid at constant w, lab-frame states.
  PlanarConfig ca = Hlld2(Planar::StepConfig(lab, n, kGamma, kMu0));
  ca.motion.speed = [w](double) { return w; };
  ca.motion.displacement = [w](double t) { return w * t; };
  // (b) fixed grid, states seen from the frame moving with w.
  Planar::StepProblem mov = lab;
  mov.left.v.x -= w;
  mov.right.v.x -= w;
  PlanarConfig cb = Hlld2(Planar::StepConfig(mov, n, kGamma, kMu0));
  // Use one fixed timestep rule so both runs take identical steps: the
  // global rule depends only on relative speeds, identical in both frames.
  ca.timestep = cb.timestep = TimestepRule::global;
  auto A = PlanarColumn::Create(ca, Planar::StepCells(lab, lab.x0_m, n, kGamma, kMu0));
  auto B = PlanarColumn::Create(cb, Planar::StepCells(mov, mov.x0_m, n, kGamma, kMu0));
  if (!A.ok() || !B.ok()) return ck.Error("galilean_column", "construction failed");
  Status sa = A.value().AdvanceTo(tend), sb = B.value().AdvanceTo(tend);
  if (!sa.ok() || !sb.ok()) return ck.Error("galilean_column", "advance failed");
  PlanarCells mapped = A.value().cells();
  ToMovingFrame(mapped, w);
  const auto scale = U.component_scale();
  const double dx = A.value().dx();
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k)
    for (int i = 0; i < n; ++i)
      worst = std::max(worst, std::fabs(mapped.q[k][i] - B.value().cells().q[k][i]) / (dx * scale[k]));
  const bool same_steps = A.value().diagnostics().accepted_steps == B.value().diagnostics().accepted_steps;
  ck.Row("galilean_column", worst <= kRoundoffTol && same_steps, worst, "scaled difference", kRoundoffTol, "<=",
         "steps " + std::to_string(A.value().diagnostics().accepted_steps) + " vs " +
             std::to_string(B.value().diagnostics().accepted_steps),
         "Galilean invariance of non-relativistic MHD (independent of the solver)", Seconds(t0));
}

void Mirror(Checker& ck) {
  const auto t0 = Clock::now();
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("mirror_symmetry", j.error().Describe());
  Planar::StepProblem p;
  p.left = j.value().left;
  p.right = j.value().right;
  p.Bx_T = j.value().Bx_T;
  p.length_m = 2e9;
  p.x0_m = 7e8;
  Planar::StepProblem m = p;
  m.left = p.right;
  m.right = p.left;
  m.left.v.x = -p.right.v.x;
  m.right.v.x = -p.left.v.x;
  m.Bx_T = -p.Bx_T;
  m.x0_m = 2e9 - 7e8;
  const int n = 400;
  auto A = PlanarColumn::Create(Hlld2(Planar::StepConfig(p, n, kGamma, kMu0)), Planar::StepCells(p, p.x0_m, n, kGamma, kMu0));
  auto B = PlanarColumn::Create(Hlld2(Planar::StepConfig(m, n, kGamma, kMu0)), Planar::StepCells(m, m.x0_m, n, kGamma, kMu0));
  if (!A.ok() || !B.ok()) return ck.Error("mirror_symmetry", "construction failed");
  if (!A.value().AdvanceTo(30.0).ok() || !B.value().AdvanceTo(30.0).ok()) return ck.Error("mirror_symmetry", "advance failed");
  const auto scale = U.component_scale();
  const double dx = A.value().dx();
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k) {
    const double sign = (k == kMomX) ? -1.0 : 1.0;
    for (int i = 0; i < n; ++i)
      worst = std::max(worst, std::fabs(A.value().cells().q[k][i] - sign * B.value().cells().q[k][n - 1 - i]) / (dx * scale[k]));
  }
  ck.Row("mirror_symmetry", worst <= kRoundoffTol, worst, "scaled difference", kRoundoffTol, "<=",
         "PMHD01 states, 400 cells, 30 s", "reflection symmetry of ideal MHD", Seconds(t0));
}

void StationaryContact(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = U.Scaled(2.4, 0.18, 0.0, 0.1, -0.05, 0.8, 0.4);
  p.right = U.Scaled(1.0, 0.18, 0.0, 0.1, -0.05, 0.8, 0.4);
  p.Bx_T = 0.57 * U.B_T();
  p.length_m = 2e8;
  p.x0_m = 1e8;
  auto A = PlanarColumn::Create(Hlld2(Planar::StepConfig(p, 100, kGamma, kMu0)), Planar::StepCells(p, p.x0_m, 100, kGamma, kMu0));
  if (!A.ok()) return ck.Error("stationary_contact_hlld", A.error().Describe());
  const PlanarCells init = A.value().cells();
  if (!A.value().AdvanceTo(60.0).ok()) return ck.Error("stationary_contact_hlld", "advance failed");
  const auto scale = U.component_scale();
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k)
    for (int i = 0; i < 100; ++i)
      worst = std::max(worst, std::fabs(A.value().cells().q[k][i] - init.q[k][i]) / (A.value().dx() * scale[k]));
  // HLLD resolves an isolated stationary contact exactly (Miyoshi & Kusano
  // 2005 §3.2); only round-off in the flux evaluation can remain.
  ck.Row("stationary_contact_hlld", worst <= 1e-13, worst, "scaled change", 1e-13, "<=",
         "contact with Bn = 0.57 B*, MC + SSPRK2, 60 s", "exact stationary contact", Seconds(t0));
}

void Conservation(Checker& ck) {
  const auto t0 = Clock::now();
  const int n = 300;
  Planar::StepProblem p;
  p.left = U.Scaled(1.0, 0.5, 0.0, 0.0, 0.0, 0.7, 0.1);
  p.right = p.left;
  p.Bx_T = 0.3 * U.B_T();
  p.length_m = 3e8;
  PlanarConfig c = Hlld2(Planar::StepConfig(p, n, kGamma, kMu0));
  PlanarCells cells = Planar::StepCells(p, 0.0, n, kGamma, kMu0);
  const double dx = p.length_m / n;
  for (int i = 0; i < n; ++i) {  // smooth large-amplitude perturbation
    const double x = (i + 0.5) / n;
    Primitive q = U.Scaled(1.0 + 0.5 * std::sin(6.283185307179586 * 3 * x), 0.5 + 0.2 * std::cos(6.283185307179586 * 2 * x),
                           0.3 * std::sin(6.283185307179586 * x), 0.2, -0.1, 0.7 + 0.3 * std::sin(6.283185307179586 * 5 * x), 0.1);
    const auto I = CellIntegrals(q, p.Bx_T, dx, kGamma, kMu0);
    for (int k = 0; k < kComponents; ++k) cells.q[k][i] = I[k];
  }
  auto A = PlanarColumn::Create(c, cells);
  if (!A.ok()) return ck.Error("conservation_closure", A.error().Describe());
  if (!A.value().AdvanceTo(100.0).ok()) return ck.Error("conservation_closure", "advance failed");
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k) worst = std::max(worst, A.value().ledger()[k].closure_relative());
  ck.Row("conservation_closure", worst <= 3e-12, worst, "relative", 3e-12, "<=",
         "nonuniform smooth state with exterior boundaries", "compensated ledger identity", Seconds(t0));
}

void WallMassAndWork(Checker& ck) {
  const auto t0 = Clock::now();
  for (double bn : {0.0, 0.1}) {
    Planar::PistonProblem pp;
    pp.Bn_T = bn * U.B_T();
    pp.ramp_s = 40.0;
    pp.length_m = 5e8;
    const int n = 400;
    auto A = PlanarColumn::Create(Hlld2(Planar::PistonConfig(pp, n, kMu0)), Planar::PistonCells(pp, n, kMu0));
    const std::string row = std::string("wall_mass_and_work_bn") + (bn == 0.0 ? "0" : "01");
    if (!A.ok()) return ck.Error(row, A.error().Describe());
    if (!A.value().AdvanceTo(60.0).ok()) return ck.Error(row, "advance failed");
    const auto& L = A.value().ledger();
    const double mass_receipt = L[kMass].left_receipt;
    const double work = A.value().wall_work_J_m2();
    const double rel = std::fabs(work - L[kEnergy].left_receipt) / std::fabs(work);
    bool bt_zero = true;
    for (int i = 0; i < n; ++i) bt_zero = bt_zero && A.value().cells().q[kBy][i] == 0.0 && A.value().cells().q[kBz][i] == 0.0;
    ck.Row(std::string("wall_mass_and_work_bn") + (bn == 0.0 ? "0" : "01"),
           mass_receipt == 0.0 && rel <= 1e-14 && bt_zero, rel, "relative", 1e-14, "<=",
           "wall mass receipt " + Fmt(mass_receipt) + " (must be exactly 0); transverse field stays 0: " +
               (bt_zero ? "yes" : "no"),
           "impermeable wall identity", Seconds(t0));
  }
}

void Landing(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::PistonProblem pp;
  pp.ramp_s = 40.0;
  pp.length_m = 5e8;
  PlanarConfig c = Hlld2(Planar::PistonConfig(pp, 200, kMu0));
  c.knots_s = {0.1 * 3.0, 40.0, 41.0 / 3.0 * 3.0};  // includes non-representable 0.3
  std::sort(c.knots_s.begin(), c.knots_s.end());
  std::vector<double> landed;
  auto A = PlanarColumn::Create(c, Planar::PistonCells(pp, 200, kMu0));
  if (!A.ok()) return ck.Error("exact_landing", A.error().Describe());
  bool ok = true;
  for (double k : c.knots_s) {
    Status s = A.value().AdvanceTo(k);
    ok = ok && s.ok() && A.value().time() == k;
  }
  const double target = 59.999999999;
  ok = ok && A.value().AdvanceTo(target).ok() && A.value().time() == target;
  const double xw = A.value().left_position_m();
  const double exact = pp.U_m_s * (target - 20.0);
  const double rel = std::fabs(xw - exact) / exact;
  ck.Row("exact_landing", ok && rel <= 1e-15, rel, "relative wall position", 1e-15, "<=",
         "knots 0.3, 40, 41 s and target 59.999999999 s hit exactly", "exact arithmetic of the landing rule",
         Seconds(t0));
  // §9.3: x_w(180 s) = 224 Mm exactly from the ramp law.
  const double x180 = pp.displacement(180.0);
  ck.Row("ramp_wall_position_180s", std::fabs(x180 - 2.24e8) <= 1e-7, std::fabs(x180 - 2.24e8), "m", 1e-7, "<=",
         "x_w(180) = U (180 - T_r/2) = 224 Mm", "closed form", 0.0);
}

void Halving(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.0, 0.5, 0.2, 0.0, 0.0, 0.3, 0.0);
  p.Bx_T = 0.2 * U.B_T();
  p.length_m = 1e8;
  PlanarConfig c = Hlld2(Planar::StepConfig(p, 32, kGamma, kMu0));
  int calls = 0;
  c.stage_fault = [&calls](int, double) { return ++calls <= 3; };  // first 3 attempts fail
  auto A = PlanarColumn::Create(c, Planar::StepCells(p, 0.0, 32, kGamma, kMu0));
  if (!A.ok()) return ck.Error("halving_retry", A.error().Describe());
  PlanarConfig c2 = c;
  c2.stage_fault = nullptr;
  bool ok = true;
  double dt_ref = 0.0, dt_got = 0.0;
  // Reference planned dt: the first step of an identical column without faults.
  {
    auto F = PlanarColumn::Create(c2, Planar::StepCells(p, 0.0, 32, kGamma, kMu0));
    if (!F.ok()) return ck.Error("halving_retry", F.error().Describe());
    bool first = true;
    // Advance until the first step completes, then compare dt.
    Status s = F.value().AdvanceTo(1.0, [&](const PlanarColumn& cc) {
      if (first) dt_ref = cc.diagnostics().last_dt_s;
      first = false;
    });
    ok = ok && s.ok();
  }
  {
    bool first = true;
    Status s = A.value().AdvanceTo(1.0, [&](const PlanarColumn& cc) {
      if (first) dt_got = cc.diagnostics().last_dt_s;
      first = false;
    });
    ok = ok && s.ok() && A.value().diagnostics().rejected_attempts == 3;
  }
  const double ratio = dt_got / dt_ref;
  ok = ok && ratio == 0.125;
  ck.Row("halving_retry", ok, ratio, "dt / planned dt", 0.125, "==",
         "3 injected stage faults then acceptance", "exact halving rule", Seconds(t0));
}

void Refusals(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.0, 0.5, 0.0, 0.0, 0.0, 0.3, 0.0);
  p.length_m = 1e8;
  const PlanarCells cells = Planar::StepCells(p, 0.0, 16, kGamma, kMu0);
  struct Case {
    const char* what;
    Code expect;
    std::function<void(PlanarConfig&)> edit;
  };
  const std::vector<Case> cases = {
      {"zero cells", Code::invalid_input, [](PlanarConfig& c) { c.cells = 0; }},
      {"cfl above MUSCL limit", Code::invalid_input, [](PlanarConfig& c) { c.cfl = 0.6; }},
      {"gamma <= 1", Code::invalid_input, [](PlanarConfig& c) { c.gamma = 1.0; }},
      {"NaN normal field", Code::invalid_input, [](PlanarConfig& c) { c.Bx_T = std::nan(""); }},
      {"moving wall without motion", Code::invalid_input,
       [](PlanarConfig& c) { c.left.kind = PlanarBoundary::Kind::moving_wall; }},
      {"right moving wall", Code::unsupported, [](PlanarConfig& c) { c.right.kind = PlanarBoundary::Kind::moving_wall; }},
      {"unsorted knots", Code::invalid_input, [](PlanarConfig& c) { c.knots_s = {5.0, 3.0}; }},
      {"negative max_halvings", Code::invalid_input, [](PlanarConfig& c) { c.max_halvings = -1; }},
      {"inadmissible exterior", Code::invalid_input, [](PlanarConfig& c) { c.left.exterior.p = -1.0; }},
  };
  int bad = 0;
  std::string detail;
  for (const auto& cs : cases) {
    PlanarConfig c = Hlld2(Planar::StepConfig(p, 16, kGamma, kMu0));
    cs.edit(c);
    auto r = PlanarColumn::Create(c, cells);
    if (r.ok() || r.error().code != cs.expect) {
      ++bad;
      detail += std::string(cs.what) + "; ";
    }
  }
  ck.Row("config_refusals", bad == 0, bad, "unrefused cases", 0, "==",
         bad ? "not refused: " + detail : std::to_string(cases.size()) + " invalid configurations refused",
         "explicit validation contract", Seconds(t0));
}

// The diagnostic characteristic projection must attribute a pure density
// perturbation at fixed p, v, B entirely to the entropy family (its right
// eigenvector is exactly (1,0,...,0)), and must declare the basis irregular
// when B_n = 0 (Alfven, slow and entropy speeds coincide).
void Characteristics(Checker& ck) {
  const auto t0 = Clock::now();
  const Primitive base = U.Scaled(2.4, 1.85, 1.5, 0.12, -0.04, 1.9, 0.95);
  Primitive pert = base;
  pert.rho += 1e-3 * U.d_kg_m3;
  const auto cp = Analysis::ProjectCharacteristics(base, pert, 0.57 * U.B_T(), kGamma, kMu0, U);
  double other = 0.0;
  for (int k = 0; k < 7; ++k)
    if (k != 3) other = std::max(other, std::fabs(cp.amplitude[k]));
  const double ent_err = std::fabs(std::fabs(cp.amplitude[3]) - 1e-3);
  const auto deg = Analysis::ProjectCharacteristics(base, pert, 0.0, kGamma, kMu0, U);
  const bool ok = cp.regular && ent_err <= 1e-12 && other <= 1e-12 && !deg.regular;
  ck.Row("characteristic_projection", ok, std::max(ent_err, other), "amplitude error", 1e-12, "<=",
         std::string("entropy amplitude ") + Fmt(cp.amplitude[3]) + ", B_n = 0 basis regular: " +
             (deg.regular ? "yes (WRONG)" : "no"),
         "exact entropy eigenvector", Seconds(t0));
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"),
                              args.value().get("test-name", "column"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Checker ck{&ctx.value()};
  GclUniform(ck);
  GalileanColumn(ck);
  Mirror(ck);
  StationaryContact(ck);
  Conservation(ck);
  WallMassAndWork(ck);
  Landing(ck);
  Halving(ck);
  Refusals(ck);
  Characteristics(ck);
  return ck.failures ? 1 : 0;
}
