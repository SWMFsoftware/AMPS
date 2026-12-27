// tests/test_solver_registry.cpp -- the extensible face-solver design
// (amps_mhd/face_solver.hpp) and the generic solver contract.
//
// Owner instruction, 18 December 2026: "do not hardwire the Riemann solver --
// the design should allow adding other solvers in the future".  This test
// demonstrates and guards that property:
//
//   A. Registry.  The built-ins "hll" and "hlld" are registered, "hlld" is
//      the default; null, malformed and duplicate registrations and unknown
//      look-ups are refused with Code::invalid_input; an isolated registry
//      does not leak into the global one.
//   B. Front end.  SolveFace and PlanarColumn::Create refuse a null solver;
//      SolveFace rejects an answer that violates the solver contract (NaN
//      flux, unordered or non-finite wave speeds) and propagates a solver's
//      own error unchanged.  Deliberately broken solvers are the negative
//      controls.
//   C. Extension.  A solver written HERE, outside the library -- the Rusanov
//      (local Lax-Friedrichs) flux, "test.rusanov" -- is registered at run
//      time and used through the unchanged front end and column.  Its moving-
//      face SI flux is compared with an INDEPENDENT oracle evaluated directly
//      in SI units in this file (no Heaviside units, no Galilean transform,
//      no library physics):
//        G = (G(U_L) + G(U_R))/2 - s (U_R - U_L)/2,   G(U) = F(U) - w U,
//        s = max(|u_L - w| + c_fL, |u_R - w| + c_fR),
//      which is the face-frame Rusanov flux mapped to the inertial frame
//      (the dissipation term is Galilean invariant component by component).
//   D. Generic contract, run on EVERY solver registered in the global
//      registry (the built-ins plus test.rusanov), so that a future built-in
//      solver is exercised as soon as it is registered:
//        D1 consistency: equal states give the exact SI physical flux of
//           the independent oracle (several states, Bn of both signs and 0,
//           moving faces);
//        D2 mirror symmetry: the reflection x -> -x (u -> -u, Bn -> -Bn,
//           w -> -w, states swapped) maps the flux to -R F, where R flips
//           the sign of the normal momentum component;
//        D3 uniform preservation: a uniform column (orders 1 and 2) stays
//           bitwise uniform with zero conservation residual;
//        D4 evolution: a magnetized shock tube (both orders) advances
//           without error and closes the conservation ledger to the §10
//           conservation limit 3e-12.
//
// Units: d = 1e-17 kg m^-3, u = 1e6 m s^-1, p* = d u^2, B* = sqrt(mu0 p*);
// all test states are O(1) in these units, so errors in flux units are
// relative to the natural flux scale (as in test_face_kernel.cpp).
// Tolerances (fixed before the first run; same values as the corresponding
// face-kernel checks): consistency and oracle 1e-12, mirror 1e-13 in flux
// units; conservation 3e-12 relative (§10).
//
// Output: "PASS|FAIL <name> | measured | threshold" per check and a SUMMARY
// line; exit status 1 if any check fails.
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/riemann.hpp"

using namespace AMPS::MHD;

namespace {

constexpr double kGamma = 5.0 / 3.0;
constexpr double kDensityUnit = 1e-17;
constexpr double kSpeedUnit = 1e6;
const double kPressureUnit = kDensityUnit * kSpeedUnit * kSpeedUnit;
const double kFieldUnit = std::sqrt(kMu0 * kPressureUnit);
constexpr double kConsistencyTol = 1e-12;  // flux units
constexpr double kOracleTol = 1e-12;       // flux units
constexpr double kMirrorTol = 1e-13;       // flux units
constexpr double kConservationTol = 3e-12; // relative ledger closure (§10)

int g_pass = 0, g_fail = 0;

void Report(const std::string& name, bool ok, const std::string& measured, const std::string& threshold) {
  std::printf("%s %s | %s | %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(), threshold.c_str());
  (ok ? g_pass : g_fail)++;
}
std::string E3(double x) {
  char b[64];
  std::snprintf(b, sizeof b, "%.3e", x);
  return b;
}

Primitive Prim(double rho, double p, double vx, double vy, double vz, double bn, double by, double bz) {
  Primitive q;
  q.rho = rho * kDensityUnit;
  q.p = p * kPressureUnit;
  q.v = {vx * kSpeedUnit, vy * kSpeedUnit, vz * kSpeedUnit};
  q.B = {bn * kFieldUnit, by * kFieldUnit, bz * kFieldUnit};
  return q;
}

// ---------------------------------------------------------------------------
// Independent SI oracle (shares no code with the library).
// Vector order: mass, momentum (n, t1, t2), energy, B_t1, B_t2.
// ---------------------------------------------------------------------------
using F7 = std::array<double, 7>;
namespace ref {
F7 Conserved(const Primitive& q) {
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double B2 = q.B.x * q.B.x + q.B.y * q.B.y + q.B.z * q.B.z;
  const double E = q.p / (kGamma - 1.0) + 0.5 * q.rho * v2 + 0.5 * B2 / kMu0;
  return {q.rho, q.rho * q.v.x, q.rho * q.v.y, q.rho * q.v.z, E, q.B.y, q.B.z};
}
// G = F(U) - w U through a face moving with w along x; Bn replaces q.B.x.
F7 Flux(Primitive q, double Bn, double w) {
  q.B.x = Bn;
  const double B2 = q.B.x * q.B.x + q.B.y * q.B.y + q.B.z * q.B.z;
  const double Pt = q.p + 0.5 * B2 / kMu0;
  const double vB = q.v.x * q.B.x + q.v.y * q.B.y + q.v.z * q.B.z;
  const F7 U = Conserved(q);
  const F7 F = {q.rho * q.v.x,
                q.rho * q.v.x * q.v.x + Pt - q.B.x * q.B.x / kMu0,
                q.rho * q.v.x * q.v.y - q.B.x * q.B.y / kMu0,
                q.rho * q.v.x * q.v.z - q.B.x * q.B.z / kMu0,
                (U[4] + Pt) * q.v.x - q.B.x * vB / kMu0,
                q.v.x * q.B.y - q.B.x * q.v.y,
                q.v.x * q.B.z - q.B.x * q.v.z};
  F7 G;
  for (int k = 0; k < 7; ++k) G[k] = F[k] - w * U[k];
  return G;
}
double FastSpeed(const Primitive& q, double Bn) {
  const double a2 = kGamma * q.p / q.rho;
  const double b2 = (Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z) / (kMu0 * q.rho);
  const double bn2 = Bn * Bn / (kMu0 * q.rho);
  return std::sqrt(0.5 * (a2 + b2 + std::sqrt((a2 + b2) * (a2 + b2) - 4.0 * a2 * bn2)));
}
F7 Rusanov(Primitive L, Primitive R, double Bn, double w) {
  L.B.x = R.B.x = Bn;
  const double s = std::fmax(std::fabs(L.v.x - w) + FastSpeed(L, Bn), std::fabs(R.v.x - w) + FastSpeed(R, Bn));
  const F7 GL = Flux(L, Bn, w), GR = Flux(R, Bn, w), UL = Conserved(L), UR = Conserved(R);
  F7 G;
  for (int k = 0; k < 7; ++k) G[k] = 0.5 * (GL[k] + GR[k]) - 0.5 * s * (UR[k] - UL[k]);
  return G;
}
}  // namespace ref

const F7 kFluxUnit = {kDensityUnit * kSpeedUnit, kPressureUnit, kPressureUnit, kPressureUnit,
                      kPressureUnit * kSpeedUnit, kFieldUnit * kSpeedUnit, kFieldUnit * kSpeedUnit};
F7 ToF7(const FaceFlux& f) {
  return {f.mass, f.momentum.x, f.momentum.y, f.momentum.z, f.energy, f.induction_t1, f.induction_t2};
}
double ErrUnits(const F7& a, const F7& b) {
  double e = 0.0;
  for (int k = 0; k < 7; ++k) e = std::fmax(e, std::fabs(a[k] - b[k]) / kFluxUnit[k]);
  return std::isfinite(e) ? e : std::numeric_limits<double>::infinity();
}

FaceInput Face(const Primitive& L, const Primitive& R, double Bn, double w) {
  FaceInput in;
  in.minus = L;
  in.plus = R;
  in.Bn_T = Bn;
  in.face_speed_m_s = w;
  return in;
}
SolverOptions Options(FaceSolverPtr s) {
  SolverOptions o;
  o.solver = std::move(s);
  o.gamma = kGamma;
  o.mu0 = kMu0;
  return o;
}

// ---------------------------------------------------------------------------
// Solvers defined outside the library
// ---------------------------------------------------------------------------
// Rusanov / local Lax-Friedrichs [Rusanov 1961], written as a user would
// write a new solver: only the face-frame problem, using the public helpers.
class TestRusanov final : public FaceSolver {
 public:
  std::string Name() const override { return "test.rusanov"; }
  std::string Description() const override { return "Rusanov (local Lax-Friedrichs); test-only extension example"; }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    const FaceFrameVector FL = FaceFramePhysicalFlux(p.minus, p.bn, p.gamma);
    const FaceFrameVector FR = FaceFramePhysicalFlux(p.plus, p.bn, p.gamma);
    const FaceFrameVector UL = FaceFrameConserved(p.minus, p.bn, p.gamma);
    const FaceFrameVector UR = FaceFrameConserved(p.plus, p.bn, p.gamma);
    const double s = std::fmax(std::fabs(p.minus.u) + FaceFrameFastSpeed(p.minus, p.bn, p.gamma),
                               std::fabs(p.plus.u) + FaceFrameFastSpeed(p.plus, p.bn, p.gamma));
    FaceFrameFlux f;
    for (int k = 0; k < 7; ++k) f.flux[k] = 0.5 * (FL[k] + FR[k]) - 0.5 * s * (UR[k] - UL[k]);
    f.S_left = -s;
    f.S_right = s;
    f.S_contact = 0.0;
    f.branch = Branch::unclassified;
    return f;
  }
};

// Negative controls: each violates one clause of the solver contract.
class BrokenSolver final : public FaceSolver {
 public:
  enum class Mode { nan_flux, unordered_speeds, nan_contact, own_error };
  explicit BrokenSolver(Mode m) : mode_(m) {}
  std::string Name() const override { return "test.broken"; }
  std::string Description() const override { return "contract violation (negative control)"; }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    if (mode_ == Mode::own_error) return MakeError(Code::singular, "BrokenSolver", "deliberate");
    FaceFrameFlux f;
    f.flux = FaceFramePhysicalFlux(p.minus, p.bn, p.gamma);
    f.S_left = -1.0;
    f.S_right = 1.0;
    if (mode_ == Mode::nan_flux) f.flux[4] = std::numeric_limits<double>::quiet_NaN();
    if (mode_ == Mode::unordered_speeds) std::swap(f.S_left, f.S_right);
    if (mode_ == Mode::nan_contact) f.S_contact = std::numeric_limits<double>::quiet_NaN();
    return f;
  }

 private:
  Mode mode_;
};

// A solver whose Name() is chosen by the test (registry refusals).
class NamedSolver final : public FaceSolver {
 public:
  explicit NamedSolver(std::string n) : name_(std::move(n)) {}
  std::string Name() const override { return name_; }
  std::string Description() const override { return "name-rule probe"; }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem&) const override {
    return MakeError(Code::unsupported, "NamedSolver", "not a solver");
  }

 private:
  std::string name_;
};

// ---------------------------------------------------------------------------
// A. Registry
// ---------------------------------------------------------------------------
void CheckRegistry() {
  const auto builtins = BuiltinFaceSolvers();
  std::string names;
  for (const auto& s : builtins) names += (names.empty() ? "" : ",") + s->Name();
  Report("registry.builtins", builtins.size() == 2 && names == "hll,hlld", names, "exactly hll,hlld");
  Report("registry.default_is_hlld", DefaultFaceSolver() && DefaultFaceSolver()->Name() == "hlld",
         DefaultFaceSolver() ? DefaultFaceSolver()->Name() : "null", "hlld");
  const auto hll = FindFaceSolver("hll"), hlld = FindFaceSolver("hlld");
  Report("registry.global_finds_builtin_instances",
         hll.ok() && hlld.ok() && hll.value() == builtins[0] && hlld.value() == builtins[1],
         hll.ok() && hlld.ok() ? "same instances" : "lookup failed", "Find returns the built-in instances");

  int bad = 0;
  std::string first;
  auto refuse = [&](const std::string& what, const Status& s) {
    if (s.ok() || s.error().code != Code::invalid_input) {
      ++bad;
      if (first.empty()) first = what;
    }
  };
  FaceSolverRegistry reg;
  refuse("null", reg.Register(nullptr));
  for (const char* n : {"", "HLL", "1abc", "has space", "a/b", "-x", "_x"})
    refuse(std::string("name '") + n + "'", reg.Register(std::make_shared<NamedSolver>(n)));
  refuse("65 characters", reg.Register(std::make_shared<NamedSolver>("a" + std::string(64, 'b'))));
  refuse("duplicate hlld", reg.Register(std::make_shared<NamedSolver>("hlld")));
  const auto unknown = reg.Find("no-such-solver");
  if (unknown.ok() || unknown.error().code != Code::invalid_input ||
      unknown.error().detail.find("hll, hlld") == std::string::npos) {
    ++bad;
    if (first.empty()) first = "unknown look-up";
  }
  Report("registry.refusals", bad == 0, std::to_string(bad) + " not refused" + (first.empty() ? "" : "; first: " + first),
         "Code::invalid_input for null, malformed, over-long, duplicate and unknown names");

  const bool accepted = reg.Register(std::make_shared<NamedSolver>("x9_.-ok")).ok();
  const bool isolated = !FindFaceSolver("x9_.-ok").ok();
  Report("registry.isolated_instance", accepted && isolated && reg.Names().size() == 3,
         std::string("accepted=") + (accepted ? "1" : "0") + " leaked_to_global=" + (isolated ? "0" : "1"),
         "a valid name is accepted by an isolated registry and does not appear globally");
}

// ---------------------------------------------------------------------------
// B. Front end
// ---------------------------------------------------------------------------
void CheckFrontEnd() {
  const Primitive q = Prim(1.0, 0.6, 0.3, -0.2, 0.1, 0.8, 0.5, -0.4);
  SolverOptions none = Options(nullptr);
  const auto r0 = SolveFace(Face(q, q, q.B.x, 0.0), none);
  Report("frontend.null_solver", !r0.ok() && r0.error().code == Code::invalid_input,
         r0.ok() ? "flux returned" : CodeName(r0.error().code), "Code::invalid_input");

  PlanarConfig c;
  c.cells = 8;
  c.length_m = 8e6;
  c.Bx_T = q.B.x;
  c.solver = nullptr;
  c.left.exterior = c.right.exterior = q;
  PlanarCells cells;
  const auto I = CellIntegrals(q, q.B.x, 1e6, kGamma, kMu0);
  for (int k = 0; k < kComponents; ++k) cells.q[k].assign(8, I[k]);
  const auto col = PlanarColumn::Create(c, cells);
  Report("frontend.column_null_solver", !col.ok() && col.error().code == Code::invalid_input,
         col.ok() ? "column created" : col.error().Describe(), "Code::invalid_input");

  struct Case {
    const char* name;
    BrokenSolver::Mode mode;
    Code expected;
  };
  for (const Case& k : {Case{"nan_flux", BrokenSolver::Mode::nan_flux, Code::nonphysical},
                        Case{"unordered_speeds", BrokenSolver::Mode::unordered_speeds, Code::nonphysical},
                        Case{"nan_contact", BrokenSolver::Mode::nan_contact, Code::nonphysical},
                        Case{"own_error_propagated", BrokenSolver::Mode::own_error, Code::singular}}) {
    const auto r = SolveFace(Face(q, q, q.B.x, 0.0), Options(std::make_shared<BrokenSolver>(k.mode)));
    Report(std::string("frontend.contract.") + k.name, !r.ok() && r.error().code == k.expected,
           r.ok() ? "flux returned" : r.error().Describe(), std::string("Code::") + CodeName(k.expected));
  }
}

// ---------------------------------------------------------------------------
// C. Extension by a solver defined outside the library
// ---------------------------------------------------------------------------
void CheckExtension() {
  const Status reg = FaceSolverRegistry::Global().Register(std::make_shared<TestRusanov>());
  const auto found = FindFaceSolver("test.rusanov");
  Report("extension.register_global", reg.ok() && found.ok(),
         reg.ok() ? "registered" : reg.error().Describe(), "test.rusanov registered and found");
  if (!found.ok()) return;

  // Moving-face SI flux of the user solver against the independent oracle.
  std::mt19937_64 g(20261218);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  auto rnd = [&](double lo, double hi) { return lo + (hi - lo) * U(g); };
  double worst = 0.0;
  int n = 0, errors = 0;
  for (int i = 0; i < 400; ++i) {
    const double bn = (i % 5 == 0) ? 0.0 : rnd(-1.5, 1.5);
    const Primitive L = Prim(rnd(0.2, 3), rnd(0.1, 3), rnd(-2, 2), rnd(-1, 1), rnd(-1, 1), bn, rnd(-1.5, 1.5), rnd(-1.5, 1.5));
    const Primitive R = Prim(rnd(0.2, 3), rnd(0.1, 3), rnd(-2, 2), rnd(-1, 1), rnd(-1, 1), bn, rnd(-1.5, 1.5), rnd(-1.5, 1.5));
    const double w = (i % 3 == 0) ? 0.0 : rnd(-2, 2) * kSpeedUnit;
    const auto r = SolveFace(Face(L, R, L.B.x, w), Options(found.value()));
    if (!r.ok()) {
      ++errors;
      continue;
    }
    worst = std::fmax(worst, ErrUnits(ToF7(r.value()), ref::Rusanov(L, R, L.B.x, w)));
    ++n;
  }
  Report("extension.rusanov_vs_si_oracle", errors == 0 && worst <= kOracleTol,
         E3(worst) + " over " + std::to_string(n) + " random moving faces, " + std::to_string(errors) + " errors",
         "<= " + E3(kOracleTol) + " flux units");

  // A wall boundary with the user solver (mirror state through the front end).
  const Primitive gas = Prim(1.0, 0.6, 0.4, 0.0, 0.0, 0.3, 0.0, 0.0);
  const auto wall = SolveMovingWall(gas, gas.B.x, 0.7 * kSpeedUnit, Options(found.value()));
  Report("extension.moving_wall",
         wall.ok() && wall.value().mass == 0.0 && wall.value().energy == 0.7 * kSpeedUnit * wall.value().momentum.x,
         wall.ok() ? "mass flux " + E3(wall.value().mass) : wall.error().Describe(),
         "zero mass flux, energy flux = w * normal stress");
}

// ---------------------------------------------------------------------------
// D. Generic contract on every registered solver
// ---------------------------------------------------------------------------
std::vector<Primitive> ContractStates() {
  return {Prim(1.0, 0.6, 0.3, -0.2, 0.1, 0.8, 0.5, -0.4),  Prim(0.8, 1.1, -0.25, 0.15, -0.3, -0.7, -0.3, 0.6),
          Prim(0.7, 0.3, 4.0, 0.5, -0.3, -0.6, 0.2, 0.3),   Prim(1.3, 0.9, -4.5, 0.1, 0.2, 0.5, -0.3, 0.1),
          Prim(1.0, 1.0, 0.2, 0.3, -0.1, 0.0, 0.7, 0.2),    Prim(1.2, 0.8, -0.4, 0.2, 0.0, 0.0, 0.0, 0.0),
          Prim(1.0, 0.1, 0.1, 0.0, 0.0, 1.5, 0.0, 0.0)};
}

Primitive Reflect(Primitive q) {
  q.v.x = -q.v.x;
  q.B.x = -q.B.x;
  return q;
}

void CheckConsistencyAndMirror(const FaceSolverPtr& s) {
  const std::string tag = "[" + s->Name() + "]";
  double worst = 0.0;
  int errors = 0;
  for (const Primitive& q : ContractStates())
    for (double w : {0.0, 0.37, -1.2, 5.5}) {
      const auto r = SolveFace(Face(q, q, q.B.x, w * kSpeedUnit), Options(s));
      if (!r.ok()) {
        ++errors;
        continue;
      }
      worst = std::fmax(worst, ErrUnits(ToF7(r.value()), ref::Flux(q, q.B.x, w * kSpeedUnit)));
    }
  Report("contract.consistency" + tag, errors == 0 && worst <= kConsistencyTol,
         E3(worst) + ", " + std::to_string(errors) + " errors", "<= " + E3(kConsistencyTol) + " flux units");

  // Mirror: F(R(U_R), R(U_L); -Bn, -w) = -M F(U_L, U_R; Bn, w), where M flips
  // the sign of the normal momentum flux (the normal momentum itself flips
  // and so does the flux direction).
  std::mt19937_64 g(7);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  auto rnd = [&](double lo, double hi) { return lo + (hi - lo) * U(g); };
  double mworst = 0.0;
  int merrors = 0;
  for (int i = 0; i < 300; ++i) {
    const double bn = (i % 4 == 0) ? 0.0 : rnd(-1.5, 1.5);
    const Primitive L = Prim(rnd(0.2, 3), rnd(0.1, 3), rnd(-2, 2), rnd(-1, 1), rnd(-1, 1), bn, rnd(-1.5, 1.5), rnd(-1.5, 1.5));
    const Primitive R = Prim(rnd(0.2, 3), rnd(0.1, 3), rnd(-2, 2), rnd(-1, 1), rnd(-1, 1), bn, rnd(-1.5, 1.5), rnd(-1.5, 1.5));
    const double w = (i % 3 == 0) ? 0.0 : rnd(-2, 2) * kSpeedUnit;
    const auto a = SolveFace(Face(L, R, L.B.x, w), Options(s));
    const auto b = SolveFace(Face(Reflect(R), Reflect(L), -L.B.x, -w), Options(s));
    if (!a.ok() || !b.ok()) {
      ++merrors;
      continue;
    }
    F7 fa = ToF7(a.value()), fb = ToF7(b.value());
    for (int k = 0; k < 7; ++k) fa[k] = (k == 1) ? fa[k] : -fa[k];
    mworst = std::fmax(mworst, ErrUnits(fa, fb));
  }
  Report("contract.mirror" + tag, merrors == 0 && mworst <= kMirrorTol,
         E3(mworst) + " over 300 random faces, " + std::to_string(merrors) + " errors",
         "<= " + E3(kMirrorTol) + " flux units");
}

void ApplyOrder(PlanarConfig& c, int order) {
  c.reconstruction = order == 1 ? Reconstruction::constant : Reconstruction::mc;
  c.integrator = order == 1 ? Integrator::euler : Integrator::ssprk2;
  c.timestep = order == 1 ? TimestepRule::global : TimestepRule::cellwise;
  c.cfl = order == 1 ? 0.8 : 0.35;
}

void CheckColumn(const FaceSolverPtr& s) {
  for (int order : {1, 2}) {
    const std::string tag = "[" + s->Name() + ",order" + std::to_string(order) + "]";
    // D3 uniform preservation.
    {
      const Primitive q = Prim(1.0, 0.6, 0.3, -0.2, 0.1, 0.8, 0.5, -0.4);
      PlanarConfig c;
      c.cells = 32;
      c.length_m = 3.2e7;
      c.Bx_T = q.B.x;
      c.gamma = kGamma;
      c.solver = s;
      ApplyOrder(c, order);
      c.left.exterior = c.right.exterior = q;
      PlanarCells cells;
      const auto I = CellIntegrals(q, q.B.x, c.length_m / c.cells, kGamma, kMu0);
      for (int k = 0; k < kComponents; ++k) cells.q[k].assign(c.cells, I[k]);
      auto col = PlanarColumn::Create(c, cells);
      bool ok = col.ok();
      std::string m = ok ? "" : col.error().Describe();
      if (ok) {
        const Status st = col.value().AdvanceTo(20.0);
        ok = st.ok();
        if (!ok) m = st.error().Describe();
      }
      int changed = 0;
      double resid = 0.0;
      if (ok) {
        for (int k = 0; k < kComponents; ++k) {
          for (double x : col.value().cells().q[k])
            if (x != I[k]) ++changed;
          resid = std::fmax(resid, std::fabs(col.value().ledger()[k].residual()));
        }
        m = std::to_string(changed) + " changed values, max |residual| " + E3(resid) + ", " +
            std::to_string(col.value().diagnostics().accepted_steps) + " steps";
      }
      Report("contract.uniform_preservation" + tag, ok && changed == 0 && resid == 0.0, m,
             "bitwise uniform, zero residual");
    }
    // D4 evolution of a magnetized shock tube (Brio & Wu type, gamma 5/3).
    {
      Planar::StepProblem p;
      p.Bx_T = 0.75 * kFieldUnit;
      p.length_m = 4e8;
      p.x0_m = 2e8;
      p.left = Prim(1.0, 1.0, 0.0, 0.0, 0.0, 0.75, 1.0, 0.0);
      p.right = Prim(0.125, 0.1, 0.0, 0.0, 0.0, 0.75, -1.0, 0.0);
      PlanarConfig c = Planar::StepConfig(p, 400, kGamma, kMu0);
      c.solver = s;
      ApplyOrder(c, order);
      auto col = PlanarColumn::Create(c, Planar::StepCells(p, p.x0_m, 400, kGamma, kMu0));
      bool ok = col.ok();
      std::string m = ok ? "" : col.error().Describe();
      double closure = 0.0;
      if (ok) {
        const Status st = col.value().AdvanceTo(60.0);  // fastest wave ~2u: stays inside
        ok = st.ok();
        if (!ok) m = st.error().Describe();
      }
      if (ok) {
        for (int k = 0; k < kComponents; ++k)
          closure = std::fmax(closure, col.value().ledger()[k].closure_relative());
        m = "closure " + E3(closure) + ", " + std::to_string(col.value().diagnostics().accepted_steps) +
            " steps, " + std::to_string(col.value().diagnostics().solver_fallbacks) + " fallbacks";
      }
      Report("contract.shock_tube_conservation" + tag, ok && closure <= kConservationTol, m,
             "advances without error; closure <= " + E3(kConservationTol));
    }
  }
}

}  // namespace

int main() {
  std::printf("test_solver_registry: extensible face-solver interface and generic contract\n");
  CheckRegistry();
  CheckFrontEnd();
  CheckExtension();
  const auto names = FaceSolverRegistry::Global().Names();
  std::string list;
  for (const auto& n : names) list += (list.empty() ? "" : ",") + n;
  std::printf("generic contract over registered solvers: %s\n", list.c_str());
  for (const auto& n : names) {
    const auto s = FindFaceSolver(n);
    if (!s.ok()) {
      Report("contract.lookup[" + n + "]", false, s.error().Describe(), "registered solver found");
      continue;
    }
    CheckConsistencyAndMirror(s.value());
    CheckColumn(s.value());
  }
  std::printf("SUMMARY test_solver_registry: PASS=%d FAIL=%d\n", g_pass, g_fail);
  return g_fail == 0 ? 0 : 1;
}
