// tests/test_flux_correction.cpp -- tests of the stage-flux correction
// interface (include/amps_mhd/flux_correction.hpp) and of the built-in
// "shock-layer" correction, through the production column path.
//
// Every row states an invariant with an exact or independent expectation.
// Rows marked (negative) show that a check can fail: either the correction
// must refuse to act, or the measured defect must be present without it.
//
//   registry                 names, reserved names, duplicates, parameters,
//                            frozen defaults of the built-in
//   relative_flux_identity   closed-form flux == every registered face
//                            solver on equal states; exact oracle jumps obey
//                            F_b - F_a = s (U_b - U_a)
//   fast_eigenvector         l (A - lambda I) = 0 against a finite-difference
//                            Jacobian of the closed-form flux; degenerate
//                            state flagged
//   frame_map                Galilean flux map: inverse and covariance
//   projected_layer_on_line  a smeared exact fast shock (both directions):
//                            corrected fluxes lie on the jump-condition line
//   refuses_non_shock_layers (negative) end states violating the jump
//                            conditions, an expansion, a contact, a
//                            stationary shock, a wide layer, a non-uniform
//                            downstream state and a second feature nearby
//                            leave every flux bitwise
//   weight_continuity        the applied change is continuous across the
//                            residual and compactness windows (no hard
//                            switch)
//   end_faces_untouched      a correction that modifies an end face is
//                            refused by the column
//   inactive_uniform         uniform flow on a translating grid: bitwise
//   inactive_contact         moving contact (PMHD03 states): bitwise
//   inactive_smooth_compression  resolved compressive wave: bitwise
//   inactive_formed_shock    (negative) shock formed from a smooth
//                            compression (smooth piston): never converted,
//                            bitwise
//   galilean_column          Galilean invariance with the correction active
//   mirror_symmetry          x -> L-x symmetry with the correction active
//   conservation_closure     ledger closure with the correction active
//   wall_mass_and_work       moving wall: the layer at the wall is declined;
//                            zero mass receipt, work identity
//   startup_emission         frozen-benchmark start-up defect removed
//   startup_emission_control (negative) the same measurement WITHOUT the
//                            correction exceeds the gate
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/analysis/planar_metrics.hpp"
#include "amps_mhd/flux_correction.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Clock = std::chrono::steady_clock;

namespace {

constexpr double kGamma = 5.0 / 3.0;
// Same round-off tolerance as tests/test_column.cpp: two algebraically
// equivalent evaluation orders over O(10^3) steps, in the §10 unit.
constexpr double kRoundoffTol = 1e-11;
// Frozen §10 local gate and exclusion band (unchanged; used by the emission
// rows exactly as tests/planar_benchmark.cpp uses them).
constexpr double kLocalGate = 0.015;
constexpr double kExclusionM = 1.6e8;
// Frozen §10 conservation gate.
constexpr double kClosureGate = 3e-12;

Planar::Units U;

struct Checker {
  RunContext* ctx;
  int failures = 0;
  void Row(const std::string& name, bool pass, double measured, const std::string& unit,
           double threshold, const std::string& cmp, const std::string& reason,
           const std::string& oracle, double elapsed) {
    ResultRow r;
    r.name = "correction." + name;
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
    r.name = "correction." + name;
    r.status = "ERROR";
    r.reason = why;
    failures += 1;
    Emit(*ctx, r);
  }
};

FluxCorrectionPtr ShockLayerBuiltin() { return FindFluxCorrection("shock-layer").value(); }

PlanarConfig Hlld2(PlanarConfig c, bool corrected) {
  c.solver = FindFaceSolver("hlld").value();
  c.flux_correction = corrected ? ShockLayerBuiltin() : FluxCorrectionPtr();
  c.reconstruction = Reconstruction::mc;
  c.integrator = Integrator::ssprk2;
  c.timestep = TimestepRule::cellwise;
  c.cfl = 0.35;
  return c;
}

// Deterministic pseudo-random numbers in [0, 1) (64-bit LCG; no <random> so
// the sequence is identical on every platform).
struct Lcg {
  std::uint64_t s = 0x9E3779B97F4A7C15ull;
  double next() {
    s = s * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>(s >> 11) / 9007199254740992.0;
  }
  double in(double a, double b) { return a + (b - a) * next(); }
};

Primitive RandomState(Lcg& g, bool with_bt) {
  return U.Scaled(g.in(0.3, 3.0), g.in(0.1, 2.0), g.in(-1.5, 1.5), g.in(-1.0, 1.0), g.in(-1.0, 1.0),
                  with_bt ? g.in(-1.0, 1.0) : 0.0, with_bt ? g.in(-1.0, 1.0) : 0.0);
}

LineVector FluxOf(const FaceFlux& f) {
  return {f.mass, f.momentum.x, f.momentum.y, f.momentum.z, f.induction_t1, f.induction_t2, f.energy};
}

// Scale of each flux component in fixture units (component scale times u*).
std::array<double, kComponents> FluxScale() {
  auto s = U.component_scale();
  for (double& x : s) x *= U.u_m_s;
  return s;
}

bool BitwiseEqual(const PlanarCells& a, const PlanarCells& b) {
  for (int k = 0; k < kComponents; ++k)
    if (a.q[k] != b.q[k]) return false;
  return true;
}

// ---------------------------------------------------------------------------
// Interface and registry
// ---------------------------------------------------------------------------
class NamedDummy final : public FluxCorrection {
 public:
  explicit NamedDummy(std::string n, bool touch_end = false) : n_(std::move(n)), touch_end_(touch_end) {}
  std::string Name() const override { return n_; }
  std::string Description() const override { return "test fixture"; }
  Status Apply(const FluxLine& line, LineVector* flux, FluxCorrectionStats* stats) const override {
    if (stats) ++stats->calls;
    if (touch_end_) flux[line.n][kMass] += 1.0;  // violates the contract on purpose
    return Status::Ok();
  }

 private:
  std::string n_;
  bool touch_end_;
};

void Registry(Checker& ck) {
  const auto t0 = Clock::now();
  int bad = 0;
  std::string why;
  auto expect = [&](bool cond, const char* what) {
    if (!cond) {
      ++bad;
      why += std::string(why.empty() ? "" : "; ") + what;
    }
  };
  FluxCorrectionRegistry reg;  // isolated: built-ins only
  const auto names = reg.Names();
  expect(names.size() == 2 && names[0] == "none" && names[1] == "shock-layer", "built-in names");
  auto none = reg.Find("none");
  expect(none.ok() && !none.value(), "'none' is the null correction");
  auto sl = reg.Find("shock-layer");
  expect(sl.ok() && sl.value() && sl.value()->Name() == "shock-layer", "built-in lookup");
  auto unknown = reg.Find("no-such-correction");
  expect(!unknown.ok() && unknown.error().code == Code::invalid_input &&
             unknown.error().detail.find("shock-layer") != std::string::npos,
         "unknown name refused with the registered list");
  expect(!reg.Register(nullptr).ok(), "null refused");
  expect(!reg.Register(std::make_shared<NamedDummy>("none")).ok(), "reserved 'none' refused");
  expect(!reg.Register(std::make_shared<NamedDummy>("Bad Name")).ok(), "malformed name refused");
  expect(!reg.Register(std::make_shared<NamedDummy>("shock-layer")).ok(), "duplicate refused");
  expect(reg.Register(std::make_shared<NamedDummy>("dummy")).ok() && reg.Find("dummy").ok(),
         "a new correction registers and resolves");
  expect(!FluxCorrectionRegistry().Find("dummy").ok(), "registries are independent");
  // Parameter variants.
  ShockLayerParameters p;
  expect(p.Validate().empty(), "default parameters valid");
  expect(!MakeShockLayerCorrection("shock-layer", p).ok(), "built-in name is reserved for frozen defaults");
  expect(!MakeShockLayerCorrection("none", p).ok(), "'none' reserved in the factory");
  auto variant = MakeShockLayerCorrection("shock-layer-test-variant", p);
  expect(variant.ok() && variant.value()->Name() == "shock-layer-test-variant", "variant factory");
  ShockLayerParameters q = p;
  q.half_width_faces = 0;
  expect(!MakeShockLayerCorrection("x1", q).ok(), "empty stencil refused");
  q = p;
  q.residual_zero = q.residual_full;
  expect(!MakeShockLayerCorrection("x2", q).ok(), "empty residual window refused");
  q = p;
  q.neighbourhood_faces = 65;
  expect(!MakeShockLayerCorrection("x3", q).ok(), "neighbourhood above 64 faces refused");
  q = p;
  q.seed_compression = 0.0;
  expect(!MakeShockLayerCorrection("x4", q).ok(), "zero seed threshold refused");
  q = p;
  q.outside_zero = q.outside_full;
  expect(!MakeShockLayerCorrection("x5", q).ok(), "empty compactness window refused");
  // Frozen defaults: a silent change of the built-in parameters must fail
  // here.  Literal values, not read from the library.
  expect(p.seed_compression == 0.05 && p.half_width_faces == 2 && p.pad_cells == 2 &&
             p.neighbourhood_faces == 16 && p.outside_full == 0.03 && p.outside_zero == 0.07 &&
             p.residual_full == 1e-2 && p.residual_zero == 1e-1 && p.min_grid_speed == 1e-2,
         "frozen default parameters");
  // Scheme-name suffix used by every benchmark driver.
  auto sch = SchemeByName("hlld2+shock-layer");
  expect(sch.ok() && sch.value().flux_correction && sch.value().flux_correction->Name() == "shock-layer",
         "scheme suffix selects the correction");
  auto plain = SchemeByName("hlld2");
  expect(plain.ok() && !plain.value().flux_correction, "no suffix means no correction");
  expect(!SchemeByName("hlld2+none").ok() && !SchemeByName("hlld2+nope").ok(), "bad suffix refused");
  // The default column configuration has no correction.
  expect(!PlanarConfig().flux_correction, "default configuration: none");
  ck.Row("registry", bad == 0, bad, "failed expectations", 0.0, "==", bad ? why : "25 expectations",
         "interface contract (flux_correction.hpp)", Seconds(t0));
}

// ---------------------------------------------------------------------------
// Closed-form pieces
// ---------------------------------------------------------------------------
void RelativeFluxIdentity(Checker& ck) {
  const auto t0 = Clock::now();
  const auto fs = FluxScale();
  Lcg g;
  double worst = 0.0;
  int n_checked = 0;
  // (a) Consistency: every registered solver returns the physical flux for
  // equal states, at any face speed.
  for (const std::string& name : FaceSolverRegistry::Global().Names()) {
    SolverOptions opt;
    opt.solver = FindFaceSolver(name).value();
    opt.gamma = kGamma;
    opt.mu0 = kMu0;
    for (int i = 0; i < 200; ++i) {
      const Primitive q = RandomState(g, i % 4 != 0);
      const double Bn = (i % 5 == 0 ? 0.0 : g.in(-1.0, 1.0)) * U.B_T();
      const double w = g.in(-1.0, 1.0) * U.u_m_s;
      FaceInput in;
      in.minus = in.plus = q;
      in.Bn_T = Bn;
      in.face_speed_m_s = w;
      auto r = SolveFace(in, opt);
      if (!r.ok()) return ck.Error("relative_flux_identity", r.error().Describe());
      const LineVector a = FluxOf(r.value());
      const LineVector b = ShockLayer::RelativeFlux(q, Bn, w, kGamma, kMu0);
      for (int k = 0; k < kComponents; ++k) worst = std::max(worst, std::fabs(a[k] - b[k]) / fs[k]);
      ++n_checked;
    }
  }
  // (b) Independent oracle: exact fast shocks obey the jump conditions with
  // the oracle's speed, in the laboratory frame of a fixed face.
  double worst_rh = 0.0;
  for (double bn : {0.0, 0.57}) {
    auto j = FastShockOracle(U, bn, kGamma);
    if (!j.ok()) return ck.Error("relative_flux_identity", j.error().Describe());
    const auto& J = j.value();
    const LineVector Ua = ShockLayer::ConservedDensities(J.left, J.Bx_T, kGamma, kMu0);
    const LineVector Ub = ShockLayer::ConservedDensities(J.right, J.Bx_T, kGamma, kMu0);
    const LineVector Fa = ShockLayer::RelativeFlux(J.left, J.Bx_T, 0.0, kGamma, kMu0);
    const LineVector Fb = ShockLayer::RelativeFlux(J.right, J.Bx_T, 0.0, kGamma, kMu0);
    for (int k = 0; k < kComponents; ++k)
      worst_rh = std::max(worst_rh, std::fabs(Fb[k] - Fa[k] - J.speed_m_s * (Ub[k] - Ua[k])) / fs[k]);
  }
  const bool ok = worst <= 1e-12 && worst_rh <= 1e-9;
  ck.Row("relative_flux_identity", ok, worst, "scaled flux difference", 1e-12, "<=",
         std::to_string(n_checked) + " solver comparisons; oracle jump residual " + Fmt(worst_rh) + " (<= 1e-9)",
         "solver consistency and the independent jump oracle", Seconds(t0));
}

void FastEigenvector(Checker& ck) {
  const auto t0 = Clock::now();
  Lcg g;
  g.s += 17;
  const auto us = U.component_scale();
  const auto fs = FluxScale();
  double worst = 0.0;
  for (int i = 0; i < 120; ++i) {
    const Primitive q = RandomState(g, i % 3 != 0);
    const double Bn = (i % 4 == 0 ? 0.0 : g.in(-1.0, 1.0)) * U.B_T();
    const double w = g.in(-0.5, 0.5) * U.u_m_s;
    const LineVector U0 = ShockLayer::ConservedDensities(q, Bn, kGamma, kMu0);
    // Central-difference Jacobian of the closed-form flux in scaled conserved
    // variables (independent of the analytic eigenvector).
    double A[kComponents][kComponents];
    for (int c = 0; c < kComponents; ++c) {
      LineVector F[2];
      const double h = 1e-6 * us[c];
      for (int sgn = 0; sgn < 2; ++sgn) {
        LineVector u = U0;
        u[c] += (sgn == 0 ? h : -h);
        Conserved cv;
        cv.rho = u[kMass];
        cv.m = {u[kMomX], u[kMomY], u[kMomZ]};
        cv.B = {Bn, u[kBy], u[kBz]};
        cv.E = u[kEnergy];
        auto pr = ToPrimitive(cv, kGamma, kMu0);
        if (!pr.ok()) return ck.Error("fast_eigenvector", pr.error().Describe());
        F[sgn] = ShockLayer::RelativeFlux(pr.value(), Bn, w, kGamma, kMu0);
      }
      for (int r = 0; r < kComponents; ++r) A[r][c] = (F[0][r] - F[1][r]) / (2.0 * h) * us[c] / fs[r];
    }
    const double cf = FastSpeed(q.rho, q.p, Bn, q.B.y * q.B.y + q.B.z * q.B.z, kGamma, kMu0);
    for (int sign : {+1, -1}) {
      bool ok = false;
      const LineVector l = ShockLayer::FastLeftEigenvector(q, Bn, sign, kGamma, kMu0, &ok);
      if (!ok) continue;  // degenerate states are tested below
      const double lam = (q.v.x - w + sign * cf) / U.u_m_s;
      // Scaled covector acting on scaled fluxes.
      double ls[kComponents], norm = 0.0;
      for (int k = 0; k < kComponents; ++k) {
        ls[k] = l[k] * fs[k];
        norm = std::max(norm, std::fabs(ls[k]));
      }
      for (int c = 0; c < kComponents; ++c) {
        double lA = 0.0;
        for (int r = 0; r < kComponents; ++r) lA += ls[r] * A[r][c];
        // l A = lambda l, with l on scaled U: l_U[c] us[c] = ls[c] us[c]/fs[c] = ls[c]/u*.
        const double rhs = lam * ls[c];
        worst = std::max(worst, std::fabs(lA - rhs) / norm);
      }
    }
  }
  // Degenerate limit: no transverse field and Alfven speed above the sound
  // speed (fast = Alfven along the field) must be flagged, never used.
  bool ok_deg = true;
  const Primitive d = U.Scaled(1.0, 0.1, 0.2, 0.0, 0.0, 0.0, 0.0);
  ShockLayer::FastLeftEigenvector(d, 2.0 * U.B_T(), +1, kGamma, kMu0, &ok_deg);
  // Acoustic limit (no field at all) must be regular.
  bool ok_gas = false;
  ShockLayer::FastLeftEigenvector(d, 0.0, +1, kGamma, kMu0, &ok_gas);
  const bool pass = worst <= 1e-6 && !ok_deg && ok_gas;
  ck.Row("fast_eigenvector", pass, worst, "relative |l A - lambda l|", 1e-6, "<=",
         std::string("degenerate state flagged: ") + (ok_deg ? "no (WRONG)" : "yes") + "; gas limit regular: " +
             (ok_gas ? "yes" : "no (WRONG)"),
         "finite-difference Jacobian of the closed-form flux", Seconds(t0));
}

void FrameMap(Checker& ck) {
  const auto t0 = Clock::now();
  const auto fs = FluxScale();
  Lcg g;
  g.s += 99;
  double worst_inv = 0.0, worst_cov = 0.0;
  for (int i = 0; i < 200; ++i) {
    const Primitive q = RandomState(g, true);
    const double Bn = g.in(-1.0, 1.0) * U.B_T();
    const double w = g.in(-1.0, 1.0) * U.u_m_s, V = g.in(-2.0, 2.0) * U.u_m_s;
    const LineVector F = ShockLayer::RelativeFlux(q, Bn, w, kGamma, kMu0);
    const LineVector back = ShockLayer::ToFrame(ShockLayer::ToFrame(F, V), -V);
    Primitive qv = q;
    qv.v.x -= V;
    const LineVector Fv = ShockLayer::RelativeFlux(qv, Bn, w - V, kGamma, kMu0);
    const LineVector mapped = ShockLayer::ToFrame(F, V);
    for (int k = 0; k < kComponents; ++k) {
      worst_inv = std::max(worst_inv, std::fabs(back[k] - F[k]) / fs[k]);
      worst_cov = std::max(worst_cov, std::fabs(mapped[k] - Fv[k]) / fs[k]);
    }
  }
  ck.Row("frame_map", worst_inv <= 1e-13 && worst_cov <= 1e-13, std::max(worst_inv, worst_cov),
         "scaled flux difference", 1e-13, "<=",
         "inverse " + Fmt(worst_inv) + ", covariance with the boosted state " + Fmt(worst_cov),
         "Galilean transformation of the ideal-MHD flux", Seconds(t0));
}

// ---------------------------------------------------------------------------
// Unit-level behaviour on synthetic lines
// ---------------------------------------------------------------------------
// A line of n cells holding state `a` for i < i0, `b` for i >= i0 + mixed,
// and `mixed` cells in between on the straight conserved-variable segment.
// Returns primitives; the face fluxes are the HLLD fluxes of the cell pairs
// (first-order data: what a solver would hand to the correction).
struct SyntheticLine {
  std::vector<Primitive> cells;
  std::vector<LineVector> flux;
  FluxLine line;
};

// HLLD face fluxes of a given line of cells (first-order data).
Result<SyntheticLine> LineFromCells(std::vector<Primitive> cells, double Bn, double face_speed) {
  SyntheticLine s;
  s.cells = std::move(cells);
  const int n = static_cast<int>(s.cells.size());
  SolverOptions opt;
  opt.solver = FindFaceSolver("hlld").value();
  opt.gamma = kGamma;
  opt.mu0 = kMu0;
  s.flux.resize(n + 1);
  for (int f = 0; f <= n; ++f) {
    FaceInput in;
    in.minus = s.cells[std::max(0, f - 1)];
    in.plus = s.cells[std::min(n - 1, f)];
    in.Bn_T = Bn;
    in.face_speed_m_s = face_speed;
    auto r = SolveFace(in, opt);
    if (!r.ok()) return r.error();
    s.flux[f] = FluxOf(r.value());
  }
  s.line.cells = s.cells.data();
  s.line.n = n;
  s.line.Bn_T = Bn;
  s.line.face_speed_m_s = face_speed;
  s.line.gamma = kGamma;
  s.line.mu0 = kMu0;
  return s;
}

Result<SyntheticLine> MakeLine(const Primitive& a, const Primitive& b, double Bn, int n, int i0, int mixed,
                               double face_speed) {
  SyntheticLine s;
  s.cells.resize(n);
  const LineVector Ua = ShockLayer::ConservedDensities(a, Bn, kGamma, kMu0);
  const LineVector Ub = ShockLayer::ConservedDensities(b, Bn, kGamma, kMu0);
  for (int i = 0; i < n; ++i) {
    double theta = 0.0;
    if (i >= i0 + mixed)
      theta = 1.0;
    else if (i >= i0)
      theta = (i - i0 + 1.0) / (mixed + 1.0);
    Conserved c;
    LineVector u;
    for (int k = 0; k < kComponents; ++k) u[k] = Ua[k] + theta * (Ub[k] - Ua[k]);
    c.rho = u[kMass];
    c.m = {u[kMomX], u[kMomY], u[kMomZ]};
    c.B = {Bn, u[kBy], u[kBz]};
    c.E = u[kEnergy];
    if (theta == 0.0)
      s.cells[i] = a;
    else if (theta == 1.0)
      s.cells[i] = b;
    else {
      auto p = ToPrimitive(c, kGamma, kMu0);
      if (!p.ok()) return p.error();
      s.cells[i] = p.value();
    }
    s.cells[i].B.x = Bn;
  }
  return LineFromCells(std::move(s.cells), Bn, face_speed);
}

// Mirror image of a state (x -> -x, B_x -> -B_x; tangential components kept).
Primitive MirrorState(Primitive q) {
  q.v.x = -q.v.x;
  return q;
}

void ProjectedLayerOnLine(Checker& ck) {
  const auto t0 = Clock::now();
  const auto fs = FluxScale();
  double worst = 0.0, worst_before = 0.0;
  std::uint64_t corrected = 0;
  for (double bn : {0.0, 0.57}) {
    auto j = FastShockOracle(U, bn, kGamma);
    if (!j.ok()) return ck.Error("projected_layer_on_line", j.error().Describe());
    for (int dir = 0; dir < 2; ++dir) {  // 0: right-running (as given); 1: mirrored, left-running
      const Primitive a = dir == 0 ? j.value().left : MirrorState(j.value().right);
      const Primitive b = dir == 0 ? j.value().right : MirrorState(j.value().left);
      const double Bn = dir == 0 ? j.value().Bx_T : -j.value().Bx_T;
      auto L = MakeLine(a, b, Bn, 40, 18, 2, 0.0);
      if (!L.ok()) return ck.Error("projected_layer_on_line", L.error().Describe());
      SyntheticLine s = L.value();
      const std::vector<LineVector> before = s.flux;
      FluxCorrectionStats st;
      Status ap = ShockLayerBuiltin()->Apply(s.line, s.flux.data(), &st);
      if (!ap.ok()) return ck.Error("projected_layer_on_line", ap.error().Describe());
      corrected += st.faces_corrected;
      // Distance of every flux from the line F_a + g (F_b - F_a): remove the
      // component along the chord (least squares in scaled units).
      const LineVector Fa = ShockLayer::RelativeFlux(a, Bn, 0.0, kGamma, kMu0);
      const LineVector Fb = ShockLayer::RelativeFlux(b, Bn, 0.0, kGamma, kMu0);
      auto off_line = [&](const LineVector& F) {
        double cc = 0.0, fc = 0.0;
        for (int k = 0; k < kComponents; ++k) {
          const double c = (Fb[k] - Fa[k]) / fs[k];
          cc += c * c;
          fc += (F[k] - Fa[k]) / fs[k] * c;
        }
        double r2 = 0.0;
        for (int k = 0; k < kComponents; ++k) {
          const double r = (F[k] - Fa[k]) / fs[k] - fc / cc * (Fb[k] - Fa[k]) / fs[k];
          r2 += r * r;
        }
        return std::sqrt(r2);
      };
      for (int f = 0; f <= 40; ++f) {
        worst = std::max(worst, off_line(s.flux[f]));
        worst_before = std::max(worst_before, off_line(before[f]));
      }
    }
  }
  // Non-vacuous: the uncorrected fluxes of the mixed states are off the line.
  // Four lines, each with one five-face stencil (peak +/- 2 faces).
  const bool pass = worst <= 1e-12 && worst_before > 1e-3 && corrected == 4 * 5;
  ck.Row("projected_layer_on_line", pass, worst, "scaled distance from the jump line", 1e-12, "<=",
         "before the correction " + Fmt(worst_before) + " (> 1e-3 required); faces corrected " +
             std::to_string(corrected),
         "exact jump conditions of the independent oracle states", Seconds(t0));
}

void RefusesNonShockLayers(Checker& ck) {
  const auto t0 = Clock::now();
  int bad = 0;
  std::string why;
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("refuses_non_shock_layers", j.error().Describe());
  const auto& J = j.value();
  auto untouched = [&](const char* what, const Primitive& a, const Primitive& b, double Bn, double w,
                       std::uint64_t FluxCorrectionStats::*counter) {
    auto L = MakeLine(a, b, Bn, 40, 18, 2, w);
    if (!L.ok()) {
      ++bad;
      why += std::string(what) + ": " + L.error().Describe() + "; ";
      return;
    }
    SyntheticLine s = L.value();
    const std::vector<LineVector> before = s.flux;
    FluxCorrectionStats st;
    ShockLayerBuiltin()->Apply(s.line, s.flux.data(), &st);
    const bool same = s.flux == before;  // bitwise
    const bool counted = counter == nullptr || st.*counter >= 1;
    if (!same || !counted || st.faces_corrected != 0) {
      ++bad;
      why += std::string(what) + (same ? ": not counted under the expected reason; " : ": flux changed; ");
    }
  };
  // (1) End states that violate the jump conditions: the downstream pressure
  // is twice the exact value (a mismatch far above the residual window).
  // Strong compression, so a seed exists.
  Primitive wrong = J.left;
  wrong.p *= 2.0;
  untouched("pressure doubled", wrong, J.right, J.Bx_T, 0.0, &FluxCorrectionStats::rejected_jump_conditions);
  // (2) The reversed jump (an expansion shock): no compression, no seed.
  untouched("expansion", J.right, J.left, J.Bx_T, 0.0, nullptr);
  // (3) A contact: no velocity jump at all.
  const ExactJump c = ContactOracle(U);
  untouched("contact", c.left, c.right, c.Bx_T, 0.0, nullptr);
  // (4) The exact shock seen from faces that move with it: stationary in the
  // grid, left to the base scheme.
  untouched("grid-stationary shock", J.left, J.right, J.Bx_T, J.speed_m_s,
            &FluxCorrectionStats::rejected_slow_in_grid);
  // (5) Not compact.  The correction assumes two uniform states joined by a
  // layer no wider than its stencil; each of these violates that picture and
  // must be left alone (counted under rejected_length):
  //   (a) a layer of eight mixed cells (a compression that is still resolved);
  //   (b) the exact compact shock with a smooth 6% per cell density ramp
  //       over the ten downstream cells next to it (a wave still arriving
  //       behind a young shock);
  //   (c) the compact shock with a contact six cells ahead of it.
  auto untouched_cells = [&](const char* what, std::vector<Primitive> cells) {
    auto L = LineFromCells(std::move(cells), J.Bx_T, 0.0);
    if (!L.ok()) {
      ++bad;
      why += std::string(what) + ": " + L.error().Describe() + "; ";
      return;
    }
    SyntheticLine s = L.value();
    const std::vector<LineVector> before = s.flux;
    FluxCorrectionStats st;
    ShockLayerBuiltin()->Apply(s.line, s.flux.data(), &st);
    if (s.flux != before || st.rejected_length < 1 || st.faces_corrected != 0) {
      ++bad;
      why += std::string(what) + (s.flux == before ? ": not counted as not compact; " : ": flux changed; ");
    }
  };
  {
    auto wide = MakeLine(J.left, J.right, J.Bx_T, 40, 14, 8, 0.0);
    if (!wide.ok()) return ck.Error("refuses_non_shock_layers", wide.error().Describe());
    untouched_cells("wide layer", wide.value().cells);
    auto base = MakeLine(J.left, J.right, J.Bx_T, 40, 18, 2, 0.0);
    if (!base.ok()) return ck.Error("refuses_non_shock_layers", base.error().Describe());
    std::vector<Primitive> ramp = base.value().cells;
    for (int i = 8; i < 18; ++i) ramp[i].rho *= 1.0 + 0.06 * (18 - i);
    for (int i = 0; i < 8; ++i) ramp[i].rho *= 1.6;
    untouched_cells("non-uniform downstream state", ramp);
    std::vector<Primitive> contact = base.value().cells;
    for (int i = 27; i < 40; ++i) contact[i].rho *= 3.0;
    untouched_cells("second feature nearby", contact);
  }
  // (6) A uniform line and a line that is too short.
  untouched("uniform", J.left, J.left, J.Bx_T, 0.0, nullptr);
  {
    auto L = MakeLine(J.left, J.right, J.Bx_T, 3, 1, 1, 0.0);
    if (L.ok()) {
      SyntheticLine s = L.value();
      const std::vector<LineVector> before = s.flux;
      ShockLayerBuiltin()->Apply(s.line, s.flux.data(), nullptr);
      if (s.flux != before) {
        ++bad;
        why += "3-cell line changed; ";
      }
    }
  }
  ck.Row("refuses_non_shock_layers", bad == 0, bad, "layers wrongly corrected", 0.0, "==",
         bad ? why : "9 negative cases left bitwise unchanged", "contract: inactive means bitwise inactive",
         Seconds(t0));
}

void WeightContinuity(Checker& ck) {
  const auto t0 = Clock::now();
  const auto fs = FluxScale();
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("weight_continuity", j.error().Describe());
  const auto& J = j.value();
  // Scan a downstream pressure error from 0 to 100%: the jump-condition
  // residual sweeps through the whole window (weight 1 -> 0).  The applied
  // change must vary continuously: no increment between adjacent samples may
  // be a sizeable fraction of the full change.
  const int samples = 2001;
  std::vector<double> change(samples, 0.0);
  for (int i = 0; i < samples; ++i) {
    Primitive a = J.left;
    a.p *= 1.0 + 1.0 * i / (samples - 1.0);
    auto L = MakeLine(a, J.right, J.Bx_T, 40, 18, 2, 0.0);
    if (!L.ok()) return ck.Error("weight_continuity", L.error().Describe());
    SyntheticLine s = L.value();
    const std::vector<LineVector> before = s.flux;
    ShockLayerBuiltin()->Apply(s.line, s.flux.data(), nullptr);
    double c2 = 0.0;
    for (int f = 0; f <= 40; ++f)
      for (int k = 0; k < kComponents; ++k) {
        const double d = (s.flux[f][k] - before[f][k]) / fs[k];
        c2 += d * d;
      }
    change[i] = std::sqrt(c2);
  }
  double max_step = 0.0;
  for (int i = 1; i < samples; ++i) max_step = std::max(max_step, std::fabs(change[i] - change[i - 1]));
  const double full = change[0];
  const double end = change[samples - 1];
  // 2000 intervals: a hard switch would show one increment equal to `full`.
  const double ratio = max_step / full;

  // Second scan, through the compactness window: the exact compact shock
  // with a density ramp over the ten downstream cells next to it, of slope 0
  // to 6% per cell (the last value is refusal case 5b).  The comparison is
  // against the same line WITHOUT the ramp-induced change of the solver
  // fluxes, so only the correction's own change is measured.
  auto base = MakeLine(J.left, J.right, J.Bx_T, 40, 18, 2, 0.0);
  if (!base.ok()) return ck.Error("weight_continuity", base.error().Describe());
  std::vector<double> change2(samples, 0.0);
  for (int i = 0; i < samples; ++i) {
    const double slope = 0.06 * i / (samples - 1.0);
    std::vector<Primitive> cells = base.value().cells;
    for (int c = 8; c < 18; ++c) cells[c].rho *= 1.0 + slope * (18 - c);
    for (int c = 0; c < 8; ++c) cells[c].rho *= 1.0 + slope * 10;
    auto L = LineFromCells(std::move(cells), J.Bx_T, 0.0);
    if (!L.ok()) return ck.Error("weight_continuity", L.error().Describe());
    SyntheticLine s = L.value();
    const std::vector<LineVector> before = s.flux;
    ShockLayerBuiltin()->Apply(s.line, s.flux.data(), nullptr);
    double c2 = 0.0;
    for (int f = 0; f <= 40; ++f)
      for (int k = 0; k < kComponents; ++k) {
        const double d = (s.flux[f][k] - before[f][k]) / fs[k];
        c2 += d * d;
      }
    change2[i] = std::sqrt(c2);
  }
  double max_step2 = 0.0;
  for (int i = 1; i < samples; ++i) max_step2 = std::max(max_step2, std::fabs(change2[i] - change2[i - 1]));
  const double full2 = change2[0];
  const double end2 = change2[samples - 1];
  const double ratio2 = max_step2 / full2;

  const double worst = std::max(ratio, ratio2);
  const bool pass = full > 1e-3 && end == 0.0 && full2 > 1e-3 && end2 == 0.0 && worst <= 0.05;
  ck.Row("weight_continuity", pass, worst, "largest increment / full change", 0.05, "<=",
         "residual scan: full " + Fmt(full) + ", end " + Fmt(end) + ", ratio " + Fmt(ratio) +
             "; compactness scan: full " + Fmt(full2) + ", end " + Fmt(end2) + ", ratio " + Fmt(ratio2) +
             " (both ends must be exactly 0)",
         "continuity of the weight (no on/off switch)", Seconds(t0));
}

void EndFacesUntouched(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.0, 0.5, 0.2, 0.0, 0.0, 0.3, 0.1);
  p.Bx_T = 0.3 * U.B_T();
  p.length_m = 1e8;
  PlanarConfig c = Hlld2(Planar::StepConfig(p, 32, kGamma, kMu0), false);
  c.flux_correction = std::make_shared<NamedDummy>("touches-end", true);
  auto A = PlanarColumn::Create(c, Planar::StepCells(p, 0.0, 32, kGamma, kMu0));
  if (!A.ok()) return ck.Error("end_faces_untouched", A.error().Describe());
  const PlanarCells before = A.value().cells();
  Status s = A.value().AdvanceTo(1.0);
  const bool refused = !s.ok() && s.error().code == Code::invalid_input;
  const bool parent_kept = BitwiseEqual(before, A.value().cells()) && A.value().time() == 0.0;
  ck.Row("end_faces_untouched", refused && parent_kept, refused ? 0.0 : 1.0, "accepted violations", 0.0, "==",
         s.ok() ? "the violating correction was accepted (WRONG)" : s.error().Describe(),
         "contract: end faces are never modified", Seconds(t0));
}

// ---------------------------------------------------------------------------
// Bitwise inactivity through the column
// ---------------------------------------------------------------------------
// Runs the same problem with and without the correction and compares cells
// bit for bit.  Returns false in `ran` on a construction/advance error.
struct PairResult {
  bool ran = false, identical = false;
  FluxCorrectionStats stats;
  std::uint64_t steps = 0;
  std::string error;
};

PairResult RunPair(PlanarConfig base, const PlanarCells& init, double t_end) {
  PairResult r;
  auto A = PlanarColumn::Create(Hlld2(base, false), init);
  auto B = PlanarColumn::Create(Hlld2(base, true), init);
  if (!A.ok() || !B.ok()) {
    r.error = "construction failed";
    return r;
  }
  Status sa = A.value().AdvanceTo(t_end), sb = B.value().AdvanceTo(t_end);
  if (!sa.ok() || !sb.ok()) {
    r.error = !sa.ok() ? sa.error().Describe() : sb.error().Describe();
    return r;
  }
  r.ran = true;
  r.identical = BitwiseEqual(A.value().cells(), B.value().cells()) &&
                A.value().diagnostics().accepted_steps == B.value().diagnostics().accepted_steps;
  r.stats = B.value().diagnostics().correction;
  r.steps = B.value().diagnostics().accepted_steps;
  return r;
}

void InactiveUniform(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.3, 0.4, 0.7, -0.2, 0.1, 0.5, -0.3);
  p.Bx_T = 0.4 * U.B_T();
  p.length_m = 2e8;
  PlanarConfig c = Planar::StepConfig(p, 64, kGamma, kMu0);
  const double w = 0.6 * U.u_m_s;
  c.motion.speed = [w](double) { return w; };
  c.motion.displacement = [w](double t) { return w * t; };
  const PairResult r = RunPair(c, Planar::StepCells(p, 0.0, 64, kGamma, kMu0), 60.0);
  if (!r.ran) return ck.Error("inactive_uniform", r.error);
  const bool pass = r.identical && r.stats.calls > 0 && r.stats.seed_faces == 0 && r.stats.faces_corrected == 0;
  ck.Row("inactive_uniform", pass, r.identical ? 0.0 : 1.0, "bitwise differences", 0.0, "==",
         "steps " + std::to_string(r.steps) + ", correction calls " + std::to_string(r.stats.calls) +
             ", seeds " + std::to_string(r.stats.seed_faces),
         "identical run without the correction", Seconds(t0));
}

void InactiveContact(Checker& ck) {
  const auto t0 = Clock::now();
  const ExactJump j = ContactOracle(U);
  Planar::StepProblem p;
  p.left = j.left;
  p.right = j.right;
  p.Bx_T = j.Bx_T;
  p.length_m = 2e9;
  p.x0_m = 7e8;
  const int n = 400;
  const PairResult r = RunPair(Planar::StepConfig(p, n, kGamma, kMu0), Planar::StepCells(p, p.x0_m, n, kGamma, kMu0), 60.0);
  if (!r.ran) return ck.Error("inactive_contact", r.error);
  const bool pass = r.identical && r.stats.calls > 0 && r.stats.faces_corrected == 0;
  ck.Row("inactive_contact", pass, r.identical ? 0.0 : 1.0, "bitwise differences", 0.0, "==",
         "PMHD03 states, 400 cells, 60 s; steps " + std::to_string(r.steps) + ", seeds " +
             std::to_string(r.stats.seed_faces) + ", faces corrected " + std::to_string(r.stats.faces_corrected),
         "identical run without the correction", Seconds(t0));
}

void InactiveSmoothCompression(Checker& ck) {
  const auto t0 = Clock::now();
  // A smooth velocity bump on a uniform magnetized gas: its leading half is
  // compressive.  Amplitude 0.5 u* over a half-width of 40 cells gives at
  // most about 1% of the fast speed per face, a resolved compression.  The
  // run is short enough that steepening does not reach the seed threshold.
  const int n = 400;
  Planar::StepProblem p;
  p.left = p.right = U.Scaled(1.0, 0.6, 0.0, 0.0, 0.0, 0.5, 0.2);
  p.Bx_T = 0.4 * U.B_T();
  p.length_m = 4e8;
  PlanarCells cells = Planar::StepCells(p, 0.0, n, kGamma, kMu0);
  const double dx = p.length_m / n;
  double max_compression = 0.0;
  const double cf = FastSpeed(p.left.rho, p.left.p, p.Bx_T,
                              p.left.B.y * p.left.B.y + p.left.B.z * p.left.B.z, kGamma, kMu0);
  double prev_u = 0.0;
  for (int i = 0; i < n; ++i) {
    const double z = (i + 0.5 - 0.5 * n) / 40.0;
    Primitive q = p.left;
    q.v.x = 0.5 * U.u_m_s * std::exp(-z * z);
    const auto I = CellIntegrals(q, p.Bx_T, dx, kGamma, kMu0);
    for (int k = 0; k < kComponents; ++k) cells.q[k][i] = I[k];
    if (i > 0) max_compression = std::max(max_compression, (prev_u - q.v.x) / cf);
    prev_u = q.v.x;
  }
  const PairResult r = RunPair(Planar::StepConfig(p, n, kGamma, kMu0), cells, 8.0);
  if (!r.ran) return ck.Error("inactive_smooth_compression", r.error);
  // Non-vacuous: compressive faces exist (initial maximum above 0.5% per
  // face) and stay below the seed threshold (no seed during the run).
  const bool pass = r.identical && r.stats.calls > 0 && r.stats.seed_faces == 0 && max_compression > 5e-3;
  ck.Row("inactive_smooth_compression", pass, r.identical ? 0.0 : 1.0, "bitwise differences", 0.0, "==",
         "initial largest face compression " + Fmt(max_compression) + " c_f (seed threshold 0.05); steps " +
             std::to_string(r.steps) + ", seeds " + std::to_string(r.stats.seed_faces),
         "identical run without the correction", Seconds(t0));
}

// ---------------------------------------------------------------------------
// Invariances and conservation with the correction ACTIVE
// ---------------------------------------------------------------------------
void ToMovingFrame(PlanarCells& c, double w) {
  for (int i = 0; i < c.size(); ++i) {
    const double rho = c.q[kMass][i], mx = c.q[kMomX][i];
    c.q[kEnergy][i] += -mx * w + 0.5 * rho * w * w;
    c.q[kMomX][i] = mx - rho * w;
  }
}

// Exact PMHD01 fast shock, 400 cells.  Used by the Galilean, mirror and
// conservation rows: the shock layer is corrected at every stage.
Planar::StepProblem ShockProblem(const ExactJump& j) {
  Planar::StepProblem p;
  p.left = j.left;
  p.right = j.right;
  p.Bx_T = j.Bx_T;
  p.length_m = 2e9;
  p.x0_m = 7e8;
  p.exact_speed_m_s = j.speed_m_s;
  return p;
}

void GalileanColumn(Checker& ck) {
  const auto t0 = Clock::now();
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("galilean_column", j.error().Describe());
  const double w = 0.8 * U.u_m_s;
  const Planar::StepProblem lab = ShockProblem(j.value());
  const int n = 400;
  const double tend = 30.0;
  // (a) translating grid at constant w, laboratory states.
  PlanarConfig ca = Hlld2(Planar::StepConfig(lab, n, kGamma, kMu0), true);
  ca.motion.speed = [w](double) { return w; };
  ca.motion.displacement = [w](double t) { return w * t; };
  // (b) fixed grid, states seen from the frame moving with w.
  Planar::StepProblem mov = lab;
  mov.left.v.x -= w;
  mov.right.v.x -= w;
  PlanarConfig cb = Hlld2(Planar::StepConfig(mov, n, kGamma, kMu0), true);
  ca.timestep = cb.timestep = TimestepRule::global;  // identical steps in both frames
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
  const auto& da = A.value().diagnostics();
  const auto& db = B.value().diagnostics();
  const bool same_steps = da.accepted_steps == db.accepted_steps;
  const bool active = da.correction.faces_corrected > 0 &&
                      da.correction.faces_corrected == db.correction.faces_corrected;
  ck.Row("galilean_column", worst <= kRoundoffTol && same_steps && active, worst, "scaled difference",
         kRoundoffTol, "<=",
         "steps " + std::to_string(da.accepted_steps) + " vs " + std::to_string(db.accepted_steps) +
             "; faces corrected " + std::to_string(da.correction.faces_corrected) + " vs " +
             std::to_string(db.correction.faces_corrected),
         "Galilean invariance of non-relativistic MHD", Seconds(t0));
}

void MirrorSymmetry(Checker& ck) {
  const auto t0 = Clock::now();
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("mirror_symmetry", j.error().Describe());
  const Planar::StepProblem p = ShockProblem(j.value());
  Planar::StepProblem m = p;
  m.left = p.right;
  m.right = p.left;
  m.left.v.x = -p.right.v.x;
  m.right.v.x = -p.left.v.x;
  m.Bx_T = -p.Bx_T;
  m.x0_m = 2e9 - 7e8;
  const int n = 400;
  auto A = PlanarColumn::Create(Hlld2(Planar::StepConfig(p, n, kGamma, kMu0), true), Planar::StepCells(p, p.x0_m, n, kGamma, kMu0));
  auto B = PlanarColumn::Create(Hlld2(Planar::StepConfig(m, n, kGamma, kMu0), true), Planar::StepCells(m, m.x0_m, n, kGamma, kMu0));
  if (!A.ok() || !B.ok()) return ck.Error("mirror_symmetry", "construction failed");
  if (!A.value().AdvanceTo(30.0).ok() || !B.value().AdvanceTo(30.0).ok())
    return ck.Error("mirror_symmetry", "advance failed");
  const auto scale = U.component_scale();
  const double dx = A.value().dx();
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k) {
    const double sign = (k == kMomX) ? -1.0 : 1.0;
    for (int i = 0; i < n; ++i)
      worst = std::max(worst, std::fabs(A.value().cells().q[k][i] - sign * B.value().cells().q[k][n - 1 - i]) / (dx * scale[k]));
  }
  const auto& da = A.value().diagnostics().correction;
  const auto& db = B.value().diagnostics().correction;
  const bool active = da.faces_corrected > 0 && da.faces_corrected == db.faces_corrected;
  ck.Row("mirror_symmetry", worst <= kRoundoffTol && active, worst, "scaled difference", kRoundoffTol, "<=",
         "PMHD01 states, 400 cells, 30 s; faces corrected " + std::to_string(da.faces_corrected) + " vs " +
             std::to_string(db.faces_corrected) + " (left-running shock in the mirrored run)",
         "reflection symmetry of ideal MHD", Seconds(t0));
}

void ConservationClosure(Checker& ck) {
  const auto t0 = Clock::now();
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("conservation_closure", j.error().Describe());
  const Planar::StepProblem p = ShockProblem(j.value());
  const int n = 400;
  auto A = PlanarColumn::Create(Hlld2(Planar::StepConfig(p, n, kGamma, kMu0), true), Planar::StepCells(p, p.x0_m, n, kGamma, kMu0));
  if (!A.ok()) return ck.Error("conservation_closure", A.error().Describe());
  if (!A.value().AdvanceTo(120.0).ok()) return ck.Error("conservation_closure", "advance failed");
  double worst = 0.0;
  for (int k = 0; k < kComponents; ++k) worst = std::max(worst, A.value().ledger()[k].closure_relative());
  const auto& d = A.value().diagnostics().correction;
  ck.Row("conservation_closure", worst <= kClosureGate && d.faces_corrected > 0, worst, "relative closure",
         kClosureGate, "<=",
         "faces corrected " + std::to_string(d.faces_corrected) + ", largest weight " + Fmt(d.max_weight),
         "ledger identity: change = boundary receipts", Seconds(t0));
}

void WallMassAndWork(Checker& ck) {
  const auto t0 = Clock::now();
  // Sudden piston: the shock is born at the moving wall.  A layer there has
  // no downstream end cell, so the correction must decline (counted), and
  // the wall face must stay exactly as the wall solver left it: zero mass
  // receipt and work equal to the wall energy receipt.
  Planar::PistonProblem pp;
  pp.ramp_s = 0.0;
  pp.length_m = 5e8;
  const int n = 400;
  auto A = PlanarColumn::Create(Hlld2(Planar::PistonConfig(pp, n, kMu0), true), Planar::PistonCells(pp, n, kMu0));
  if (!A.ok()) return ck.Error("wall_mass_and_work", A.error().Describe());
  Status s = A.value().AdvanceTo(60.0);
  if (!s.ok()) return ck.Error("wall_mass_and_work", s.error().Describe());
  const auto& L = A.value().ledger();
  const double mass_receipt = L[kMass].left_receipt;
  const double work = A.value().wall_work_J_m2();
  const double rel = std::fabs(work - L[kEnergy].left_receipt) / std::fabs(work);
  const auto& d = A.value().diagnostics().correction;
  ck.Row("wall_mass_and_work", mass_receipt == 0.0 && rel <= 1e-14 && d.rejected_at_line_end > 0, rel, "relative",
         1e-14, "<=",
         "wall mass receipt " + Fmt(mass_receipt) + " (must be exactly 0); layers declined at the wall " +
             std::to_string(d.rejected_at_line_end) + ", layers corrected later " +
             std::to_string(d.layers_corrected),
         "impermeable wall identity", Seconds(t0));
}

// A shock that forms from a smooth compression takes the base scheme's
// profile, with its oscillation train, before it is compact.  The correction
// must not convert it: the run is bitwise the run without the correction.
// (negative) Non-vacuous: the shock is seen (peaks are found) and every one
// is declined as not compact.
void InactiveFormedShock(Checker& ck) {
  const auto t0 = Clock::now();
  Planar::PistonProblem pp;
  pp.ramp_s = 40.0;  // the frozen smooth piston (section 9.3)
  const int n = 1600;
  const PairResult r = RunPair(Planar::PistonConfig(pp, n, kMu0), Planar::PistonCells(pp, n, kMu0), 120.0);
  if (!r.ran) return ck.Error("inactive_formed_shock", r.error);
  const bool pass = r.identical && r.stats.layers_found > 0 && r.stats.rejected_length > 0 &&
                    r.stats.layers_corrected == 0 && r.stats.faces_corrected == 0;
  ck.Row("inactive_formed_shock", pass, r.identical ? 0.0 : 1.0, "bitwise differences", 0.0, "==",
         "steps " + std::to_string(r.steps) + ", peaks found " + std::to_string(r.stats.layers_found) +
             ", declined as not compact " + std::to_string(r.stats.rejected_length) + ", corrected " +
             std::to_string(r.stats.layers_corrected),
         "identical run without the correction", Seconds(t0));
}

// ---------------------------------------------------------------------------
// The defect itself, with its negative control
// ---------------------------------------------------------------------------
void StartupEmission(Checker& ck) {
  // Frozen PMHD01 problem at 1,600 cells (a bounded mesh), scored with the
  // frozen local metric at 180 s.  With the correction the row must pass the
  // frozen gate; the control row repeats the identical measurement without
  // the correction and must NOT pass it, which shows the measurement detects
  // the defect and that the correction is what removes it.
  auto j = FastShockOracle(U, 0.57, kGamma);
  if (!j.ok()) return ck.Error("startup_emission", j.error().Describe());
  const Planar::StepProblem p = ShockProblem(j.value());
  const int n = 1600;
  double local[2] = {0.0, 0.0};
  for (int corrected = 0; corrected < 2; ++corrected) {
    const auto t0 = Clock::now();
    const char* row = corrected ? "startup_emission" : "startup_emission_control";
    auto A = PlanarColumn::Create(Hlld2(Planar::StepConfig(p, n, kGamma, kMu0), corrected != 0),
                                  Planar::StepCells(p, p.x0_m, n, kGamma, kMu0));
    if (!A.ok()) return ck.Error(row, A.error().Describe());
    Status s = A.value().AdvanceTo(180.0);
    if (!s.ok()) return ck.Error(row, s.error().Describe());
    auto sc = Analysis::ScoreStep(A.value(), p, U, kExclusionM);
    if (!sc.ok()) return ck.Error(row, sc.error().Describe());
    local[corrected] = sc.value().local_max;
    if (corrected)
      ck.Row(row, local[1] < kLocalGate, local[1], "scaled conserved", kLocalGate, "<",
             "PMHD01, 1,600 cells, 180 s; faces corrected " +
                 std::to_string(A.value().diagnostics().correction.faces_corrected),
             "exact travelling shock (independent oracle)", Seconds(t0));
    else
      ck.Row(row, local[0] >= kLocalGate, local[0], "scaled conserved", kLocalGate, ">=",
             "negative control: the uncorrected scheme must show the defect", "exact travelling shock (independent oracle)",
             Seconds(t0));
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"),
                              args.value().get("test-name", "flux_correction"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Checker ck{&ctx.value()};
  Registry(ck);
  RelativeFluxIdentity(ck);
  FastEigenvector(ck);
  FrameMap(ck);
  ProjectedLayerOnLine(ck);
  RefusesNonShockLayers(ck);
  WeightContinuity(ck);
  EndFacesUntouched(ck);
  InactiveUniform(ck);
  InactiveContact(ck);
  InactiveSmoothCompression(ck);
  InactiveFormedShock(ck);
  GalileanColumn(ck);
  MirrorSymmetry(ck);
  ConservationClosure(ck);
  WallMassAndWork(ck);
  StartupEmission(ck);
  return ck.failures ? 1 : 0;
}
