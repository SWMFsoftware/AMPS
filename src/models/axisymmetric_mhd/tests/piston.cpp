// tests/piston.cpp -- §9.1-9.3 piston tests on the production planar column.
//
// Configuration (frozen in §9.1): wall at x = 0, gas at rest, gamma = 5/3,
// rho1 = d, a1 = U = 1400 km/s, p1 = d a1^2/gamma, zero transverse velocity
// and field, B_n = 0 and 0.1 B*, translating Cartesian grid of 2e9 m, exact
// upstream state at the far face, score at 180 s, 1600/3200/6400 cells,
// CFL 0.35, the candidate's numerical branch and limiter.
//
// Roles
//   --role uniform        translating-mesh identity with exterior boundaries
//   --role sudden         §9.2 rows: 1% shock speed and work gates (release
//                         row on the finest grid; every level reported),
//                         conservation and far-boundary checks on every level,
//                         constant-field invariance, and the wall-heating
//                         DIAGNOSTIC (no release vote) with profiles.
//   --role sudden-matrix  the same for hll1, hlld1, hll2 (DIAGNOSTIC only).
//   --role ramp           §9.3 rows against the independent Lagrangian
//                         reference (--reference-dir): reference
//                         qualification, speed (135-180 s) and work (0-180 s)
//                         within 1% including reference uncertainty, and the
//                         strict local gate (max + uncertainty < 0.015) on
//                         6,400 cells for each field case.
//   --role resolution-study
//                         DIAGNOSTIC tool, no vote (DECISIONS item 20): the
//                         §9.3 local comparison with a free ambient sound
//                         speed, ramp time, end time, domain length, meshes
//                         and exclusion bands, against Lagrangian reference
//                         files of the same problem.  Options:
//                           --a1-m-s A --ramp-s T --t-end-s T --length-m L
//                           --cells N[,N...] --band-m B[,B...]
//                           --reference F[,F...]   coarse to fine; the last
//                               file is the comparison solution and the one
//                               before it gives the spatial uncertainty
//                           --reference-dt F       optional: the last level
//                               with another time-step factor (temporal term)
//                           --profile-dir D        optional: one table per
//                               mesh with the candidate, the reference and
//                               its uncertainty in every cell (scaled units)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

#include "amps_mhd/analysis/planar_metrics.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/sha256.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Clock = std::chrono::steady_clock;

namespace {

constexpr double kEndS = 180.0;
constexpr double kCfl = 0.35;
constexpr double kExclusionM = 1.6e8;
constexpr double kSpeedWorkGate = 0.01;       // 1% (§9.2, §9.3 item 3)
constexpr double kLocalGate = 0.015;          // strict (§9.3 item 4)
constexpr double kConservationGate = 3e-12;   // §10 conservation criterion
constexpr double kBoundaryGate = 3e-9;        // §10 boundary criterion
constexpr double kRefLocalUncertainty = 0.0015;  // §9.3 item 2
constexpr double kRefSpeedWorkUncertainty = 0.001;  // 0.1%, §9.3 item 2
constexpr double kRefSuddenCheck = 0.001;     // reference sudden-start verification, 0.1%
const std::vector<int> kLevels = {1600, 3200, 6400};

struct FieldCase {
  std::string tag;   // "bn0" or "bn01"
  double bn_units;   // B_n / B*
};
const std::vector<FieldCase> kFields = {{"bn0", 0.0}, {"bn01", 0.1}};

Planar::PistonProblem Problem(const FieldCase& f, double ramp_s) {
  Planar::Units u;
  Planar::PistonProblem p;
  p.rho1_kg_m3 = u.d_kg_m3;
  p.U_m_s = 1.4e6;
  p.a1_m_s = 1.4e6;
  p.Bn_T = f.bn_units * u.B_T();
  p.ramp_s = ramp_s;
  p.length_m = 2e9;
  p.gamma = 5.0 / 3.0;
  return p;
}

// Exact far-face receipts for undisturbed ambient gas swept by a face that
// has moved x_w(t): mass -rho1 x_w, x-momentum (p1 - Bn^2/2mu0) t, energy
// -E1 x_w (E1 includes Bn^2/2mu0), transverse components zero.
std::array<double, kComponents> ExactFarReceipt(const Planar::PistonProblem& p, double t) {
  const double xw = p.displacement(t);
  const auto A = CellIntegrals(p.ambient(), p.Bn_T, 1.0, p.gamma, kMu0);
  const double stress = p.p1_Pa() - p.Bn_T * p.Bn_T / (2.0 * kMu0);
  return {-A[kMass] * xw, stress * t, 0.0, 0.0, 0.0, 0.0, -A[kEnergy] * xw};
}

struct Run {
  bool ok = false;
  std::string error;
  int cells = 0;
  double front_135 = 0, front_180 = 0;  // lab front positions
  double work = 0;
  double conservation = 0, boundary = 0;
  bool bt_zero = true;
  double wall_rho = 0, wall_p = 0;
  ColumnDiagnostics diag;
  double wall_s = 0;
  std::vector<double> edges;  // candidate cell edges at 180 s
  std::array<std::vector<double>, kComponents> avg;  // cell averages at 180 s
};

Result<FrontLocation> CandidateFront(const PlanarColumn& c, double rho_amb) {
  std::vector<double> x(c.config().cells), r(c.config().cells);
  for (int i = 0; i < c.config().cells; ++i) {
    x[i] = c.cell_center_m(i);
    r[i] = c.cells().q[kMass][i] / c.dx();
  }
  return LocateFront(x, r, rho_amb);
}

// `t_end_s` and `t_mid_s` default to the frozen §9.2/§9.3 times (180 s and
// 135 s); only the resolution study passes other values.  The members
// front_135/front_180 then hold the fronts at t_mid_s/t_end_s.
Run Evolve(const Planar::PistonProblem& p, int n, const Scheme& s, PlanarColumn* keep = nullptr,
           double t_end_s = kEndS, double t_mid_s = 135.0) {
  const auto t0 = Clock::now();
  Run out;
  out.cells = n;
  PlanarConfig cfg = Planar::PistonConfig(p, n, kMu0);
  Apply(s, cfg);
  cfg.cfl = kCfl;
  std::vector<double> knots = cfg.knots_s;
  knots.push_back(t_mid_s);
  std::sort(knots.begin(), knots.end());
  cfg.knots_s = knots;
  auto col = PlanarColumn::Create(cfg, Planar::PistonCells(p, n, kMu0));
  if (!col.ok()) {
    out.error = col.error().Describe();
    return out;
  }
  PlanarColumn& C = col.value();
  Status st = C.AdvanceTo(t_mid_s);
  if (st.ok()) {
    auto f = CandidateFront(C, p.rho1_kg_m3);
    if (!f.ok()) out.error = "front at " + Fmt(t_mid_s) + " s: " + f.error().Describe();
    else out.front_135 = f.value().position_m;
    // t_mid_s == t_end_s (resolution study): the column is already there.
    if (t_end_s > t_mid_s) st = C.AdvanceTo(t_end_s);
  }
  if (!st.ok()) {
    out.error = st.error().Describe();
    return out;
  }
  if (!out.error.empty()) return out;
  auto f = CandidateFront(C, p.rho1_kg_m3);
  if (!f.ok()) {
    out.error = "front at " + Fmt(t_end_s) + " s: " + f.error().Describe();
    return out;
  }
  out.front_180 = f.value().position_m;
  out.work = C.wall_work_J_m2();
  const auto far = ExactFarReceipt(p, t_end_s);
  const auto scale = Planar::Units().component_scale();
  for (int k = 0; k < kComponents; ++k) {
    out.conservation = std::max(out.conservation, C.ledger()[k].closure_relative());
    out.boundary = std::max(out.boundary, std::fabs(C.ledger()[k].right_receipt - far[k]) / (p.length_m * scale[k]));
  }
  for (int i = 0; i < n; ++i) out.bt_zero = out.bt_zero && C.cells().q[kBy][i] == 0.0 && C.cells().q[kBz][i] == 0.0;
  auto w = C.primitive(0);
  if (w.ok()) {
    out.wall_rho = w.value().rho;
    out.wall_p = w.value().p;
  }
  out.edges.resize(n + 1);
  for (int i = 0; i <= n; ++i) out.edges[i] = C.left_position_m() + i * C.dx();
  for (int k = 0; k < kComponents; ++k) {
    out.avg[k].resize(n);
    for (int i = 0; i < n; ++i) out.avg[k][i] = C.cells().q[k][i] / C.dx();
  }
  out.diag = C.diagnostics();
  out.wall_s = Seconds(t0);
  out.ok = true;
  if (keep) *keep = std::move(C);
  return out;
}

ResultRow Row(const std::string& name, const std::string& oracle) {
  ResultRow r;
  r.name = name;
  r.oracle = oracle;
  return r;
}

// ---------------------------------------------------------------------------
// uniform
// ---------------------------------------------------------------------------
void Uniform(RunContext& ctx) {
  for (const auto& f : kFields) {
    const auto t0 = Clock::now();
    Planar::PistonProblem p = Problem(f, 40.0);
    PlanarConfig cfg = Planar::PistonConfig(p, 1600, kMu0);
    Apply(SchemeByName("hlld2").value(), cfg);
    cfg.cfl = kCfl;
    cfg.left.kind = PlanarBoundary::Kind::exterior;  // compatible open boundary
    cfg.left.exterior = p.ambient();
    auto col = PlanarColumn::Create(cfg, Planar::PistonCells(p, 1600, kMu0));
    ResultRow r = Row("piston.uniform_translation." + f.tag, "exact invariance under rigid translation");
    if (!col.ok() || !col.value().AdvanceTo(kEndS).ok()) {
      r.status = "ERROR";
      r.reason = "construction or advance failed";
      Emit(ctx, r);
      continue;
    }
    const PlanarCells init = Planar::PistonCells(p, 1600, kMu0);
    double worst = 0.0;
    for (int k = 0; k < kComponents; ++k)
      for (int i = 0; i < 1600; ++i) worst = std::max(worst, std::fabs(col.value().cells().q[k][i] - init.q[k][i]));
    double inflow = 0.0;
    for (int k = 0; k < kComponents; ++k) inflow = std::max(inflow, std::fabs(col.value().ledger()[k].inflow));
    r.measured = worst;
    r.unit = "max |change| of cell integrals";
    r.threshold = 0.0;
    r.comparison = "==";
    r.status = (worst == 0.0 && inflow == 0.0) ? "PASS" : "FAIL";
    r.reason = "ramp motion, x_w(180) = " + Fmt(col.value().left_position_m()) + " m; max |net inflow| " + Fmt(inflow);
    r.elapsed_s = Seconds(t0);
    Emit(ctx, r);
  }
}

// ---------------------------------------------------------------------------
// sudden start
// ---------------------------------------------------------------------------
void Sudden(RunContext& ctx, const Scheme& s, bool diagnostic_only) {
  auto dir = ctx.ArtifactDir();
  const std::string pre = (diagnostic_only ? "matrix.piston_sudden." : s.name + ".piston_sudden.");
  for (const auto& f : kFields) {
    const auto t0 = Clock::now();
    const Planar::PistonProblem p = Problem(f, 0.0);
    const std::string base = pre + (diagnostic_only ? s.name + "." : "") + f.tag;
    auto ex = SuddenPistonOracle(p.gamma, p.rho1_kg_m3, p.p1_Pa(), p.U_m_s);
    if (!ex.ok()) {
      ResultRow r = Row(base, "sudden-start oracle");
      r.status = "ERROR";
      r.reason = ex.error().Describe();
      Emit(ctx, r);
      continue;
    }
    const auto& E = ex.value();
    const double magnetic_stress = p.Bn_T * p.Bn_T / (2.0 * kMu0);
    const double exact_work = p.U_m_s * (E.p2 - magnetic_stress) * kEndS;
    std::vector<Run> runs;
    std::vector<Analysis::WallHeating> heat;
    std::string error;
    for (int n : kLevels) {
      PlanarColumn keep = PlanarColumn::Create(Planar::PistonConfig(p, 8, kMu0), Planar::PistonCells(p, 8, kMu0)).value();
      Run r = Evolve(p, n, s, &keep);
      if (!r.ok) {
        error = "N=" + std::to_string(n) + ": " + r.error;
        break;
      }
      Analysis::SuddenExact se{E.shock_speed_m_s, E.rho2, E.p2};
      std::vector<Analysis::WallHeatingRow> rows;
      auto wh = Analysis::ScoreWallHeating(keep, p, se, Planar::Units(), kExclusionM, &rows);
      if (!wh.ok()) {
        error = wh.error().Describe();
        break;
      }
      heat.push_back(wh.value());
      if (dir.ok()) {
        std::vector<std::vector<double>> t;
        for (const auto& w : rows) {
          std::vector<double> v = {w.distance_from_wall_m, w.density_rel, w.pressure_rel, w.entropy_proxy, w.velocity_rel};
          for (double e : w.conserved_error) v.push_back(e);
          t.push_back(v);
        }
        WriteTable(dir.value() + "/" + base + "." + std::to_string(n) + ".wall_heating.tsv",
                   {"distance_from_wall_m", "density_rel", "pressure_rel", "entropy_proxy", "velocity_rel", "mass",
                    "momentum_x", "momentum_y", "momentum_z", "B_y", "B_z", "energy"},
                   t);
      }
      std::cout << "EVIDENCE " << base << ' ' << n << " front=" << r.front_180 << " speed=" << r.front_180 / kEndS
                << " exact=" << E.shock_speed_m_s << " work=" << r.work << " exact=" << exact_work
                << " wall_local=" << wh.value().local_max << " wall_rho_rel=" << wh.value().wall_density_rel
                << " steps=" << r.diag.accepted_steps << " rejected=" << r.diag.rejected_attempts
                << " wall_s=" << r.wall_s << '\n';
      runs.push_back(std::move(r));
    }
    if (!error.empty()) {
      ResultRow r = Row(base, "sudden-start oracle");
      r.status = "ERROR";
      r.reason = error;
      Emit(ctx, r);
      continue;
    }
    const Run& fin = runs.back();
    auto extras = [&](ResultRow& r) {
      for (std::size_t i = 0; i < runs.size(); ++i) {
        const std::string n = std::to_string(runs[i].cells);
        r.extra.push_back({"speed_rel_" + n, runs[i].front_180 / kEndS / E.shock_speed_m_s - 1.0});
        r.extra.push_back({"work_rel_" + n, runs[i].work / exact_work - 1.0});
        r.extra.push_back({"wall_cell_rho_" + n, runs[i].wall_rho});
        r.extra.push_back({"wall_cell_p_" + n, runs[i].wall_p});
        r.extra.push_back({"wall_local_" + n, heat[i].local_max});
        r.extra.push_back({"wall_integrated_" + n, heat[i].integrated_abs});
        r.extra.push_back({"steps_" + n, static_cast<double>(runs[i].diag.accepted_steps)});
        r.extra.push_back({"rejected_" + n, static_cast<double>(runs[i].diag.rejected_attempts)});
        r.extra.push_back({"solver_fallbacks_" + n, static_cast<double>(runs[i].diag.solver_fallbacks)});
        r.extra.push_back({"wall_s_" + n, runs[i].wall_s});
      }
    };
    const double elapsed = Seconds(t0);
    const std::string vote = diagnostic_only ? "DIAGNOSTIC" : "";
    {
      ResultRow r = Row(base + ".speed", "exact similarity solution, M a1 (reference/planar_jump)");
      r.measured = std::fabs(fin.front_180 / kEndS / E.shock_speed_m_s - 1.0);
      r.unit = "relative";
      r.threshold = kSpeedWorkGate;
      r.comparison = "<=";
      r.status = vote.empty() ? (r.measured <= kSpeedWorkGate ? "PASS" : "FAIL") : vote;
      r.reason = "finest grid; displacement / elapsed time";
      r.elapsed_s = elapsed;
      extras(r);
      Emit(ctx, r);
    }
    {
      ResultRow r = Row(base + ".work", "exact U (p2 - Bn^2/2mu0) t");
      r.measured = std::fabs(fin.work / exact_work - 1.0);
      r.unit = "relative";
      r.threshold = kSpeedWorkGate;
      r.comparison = "<=";
      r.status = vote.empty() ? (r.measured <= kSpeedWorkGate ? "PASS" : "FAIL") : vote;
      r.reason = "finest grid; independently accumulated moving-face energy flux";
      r.elapsed_s = elapsed;
      Emit(ctx, r);
    }
    {
      ResultRow r = Row(base + ".conservation", "compensated ledger closure");
      double worst = 0.0;
      for (const auto& x : runs) worst = std::max(worst, x.conservation);
      r.measured = worst;
      r.unit = "relative";
      r.threshold = kConservationGate;
      r.comparison = "<=";
      r.status = vote.empty() ? (worst <= kConservationGate ? "PASS" : "FAIL") : vote;
      r.reason = "every level";
      Emit(ctx, r);
    }
    {
      ResultRow r = Row(base + ".boundary", "exact ambient sweep of the far face");
      double worst = 0.0;
      bool bt = true;
      for (const auto& x : runs) {
        worst = std::max(worst, x.boundary);
        bt = bt && x.bt_zero;
      }
      r.measured = worst;
      r.unit = "unit x L";
      r.threshold = kBoundaryGate;
      r.comparison = "<=";
      r.status = vote.empty() ? ((worst <= kBoundaryGate && bt) ? "PASS" : "FAIL") : vote;
      r.reason = std::string("every level; transverse field exactly zero (constant-field solution): ") + (bt ? "yes" : "NO");
      Emit(ctx, r);
    }
    {
      // §9.2: the all-cell local measurement including the wall cell, as a
      // wall-heating diagnostic with no release vote.
      const auto& h = heat.back();
      ResultRow r = Row(base + ".wall_heating", "exact similarity solution");
      r.status = "DIAGNOSTIC";
      r.measured = h.local_max;
      r.unit = "scaled conserved";
      r.threshold = kLocalGate;
      r.comparison = "<";
      std::ostringstream loc;
      loc << "cell " << h.local_cell << ", " << h.local_distance_from_wall_m / 1e6 << " Mm from wall, "
          << ComponentName(h.local_component);
      r.max_location = loc.str();
      r.reason = std::string(h.local_max < kLocalGate ? "below" : "EXCEEDS") +
                 " 0.015 (diagnostic only, no release vote); wall cell density " + Fmt(h.wall_density_rel) +
                 ", pressure " + Fmt(h.wall_pressure_rel) + ", entropy proxy " + Fmt(h.wall_entropy_proxy) +
                 ", velocity " + Fmt(h.wall_velocity_rel);
      for (std::size_t i = 0; i < heat.size(); ++i) {
        const std::string n = std::to_string(runs[i].cells);
        r.extra.push_back({"local_" + n, heat[i].local_max});
        r.extra.push_back({"integrated_abs_" + n, heat[i].integrated_abs});
        r.extra.push_back({"wall_density_rel_" + n, heat[i].wall_density_rel});
        r.extra.push_back({"wall_pressure_rel_" + n, heat[i].wall_pressure_rel});
        r.extra.push_back({"wall_entropy_proxy_" + n, heat[i].wall_entropy_proxy});
        r.extra.push_back({"peak_distance_m_" + n, heat[i].local_distance_from_wall_m});
      }
      Emit(ctx, r);
    }
  }
}

// ---------------------------------------------------------------------------
// ramp
// ---------------------------------------------------------------------------
struct Reference {
  std::map<std::string, std::string> meta;
  std::vector<double> edges;                        // lab edges (n+1)
  std::vector<double> mass, momentum, energy;       // per-area integrals (gas only)
  std::string sha256;
  double num(const std::string& k) const {
    auto it = meta.find(k);
    return it == meta.end() ? std::nan("") : std::strtod(it->second.c_str(), nullptr);
  }
};

Result<Reference> ReadReference(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return MakeError(Code::io_failure, "ReadReference", "cannot open " + path);
  std::ostringstream all;
  all << in.rdbuf();
  Reference r;
  r.sha256 = Sha256Hex(all.str());
  std::istringstream is(all.str());
  std::string line;
  std::vector<std::string> header;
  int ix_l = -1, ix_r = -1, ix_m = -1, ix_p = -1, ix_e = -1;
  while (std::getline(is, line)) {
    if (line.empty()) continue;
    if (line[0] == '#') {
      const auto eq = line.find('=');
      if (eq != std::string::npos) {
        std::string k = line.substr(1, eq - 1);
        k.erase(0, k.find_first_not_of(' '));
        r.meta[k] = line.substr(eq + 1);
      }
      continue;
    }
    if (header.empty()) {
      std::istringstream hs(line);
      std::string h;
      while (hs >> h) header.push_back(h);
      for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] == "x_left_m") ix_l = static_cast<int>(i);
        if (header[i] == "x_right_m") ix_r = static_cast<int>(i);
        if (header[i] == "mass_kg_m2") ix_m = static_cast<int>(i);
        if (header[i] == "momentum_kg_m_s_m2") ix_p = static_cast<int>(i);
        if (header[i] == "energy_J_m2") ix_e = static_cast<int>(i);
      }
      if (ix_l < 0 || ix_r < 0 || ix_m < 0 || ix_p < 0 || ix_e < 0)
        return MakeError(Code::corrupt, "ReadReference", "missing required columns in " + path);
      continue;
    }
    std::istringstream ls(line);
    std::vector<double> v;
    double x;
    while (ls >> x) v.push_back(x);
    if (v.size() != header.size()) return MakeError(Code::corrupt, "ReadReference", "ragged row in " + path);
    if (r.edges.empty()) r.edges.push_back(v[ix_l]);
    else if (std::fabs(v[ix_l] - r.edges.back()) > 1e-6 * std::fabs(v[ix_l] - v[ix_r]))
      return MakeError(Code::corrupt, "ReadReference", "reference cells are not contiguous in " + path);
    r.edges.push_back(v[ix_r]);
    r.mass.push_back(v[ix_m]);
    r.momentum.push_back(v[ix_p]);
    r.energy.push_back(v[ix_e]);
  }
  if (r.mass.empty()) return MakeError(Code::corrupt, "ReadReference", "no cells in " + path);
  return r;
}

// Reference cell averages on candidate cells (component order of the column).
Result<std::array<std::vector<double>, kComponents>> RemapReference(const Reference& R,
                                                                    const Planar::PistonProblem& p,
                                                                    const std::vector<double>& cand_edges,
                                                                    int order) {
  const auto A = CellIntegrals(p.ambient(), p.Bn_T, 1.0, p.gamma, kMu0);
  const double magnetic = p.Bn_T * p.Bn_T / (2.0 * kMu0);
  std::array<std::vector<double>, kComponents> out;
  auto rm = Analysis::RemapConservative(R.edges, R.mass, cand_edges, A[kMass], order);
  auto rp = Analysis::RemapConservative(R.edges, R.momentum, cand_edges, A[kMomX], order);
  // Gas energy outside the reference support: ambient gas energy only.
  auto re = Analysis::RemapConservative(R.edges, R.energy, cand_edges, A[kEnergy] - magnetic, order);
  for (const auto* r : {&rm, &rp, &re})
    if (!r->ok()) return r->error();
  const auto& m = rm.value();
  const auto& px = rp.value();
  const auto& e = re.value();
  const std::size_t n = cand_edges.size() - 1;
  for (int k = 0; k < kComponents; ++k) out[k].assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double dx = cand_edges[i + 1] - cand_edges[i];
    out[kMass][i] = m[i] / dx;
    out[kMomX][i] = px[i] / dx;
    // The parallel-field reference adds the constant magnetic energy
    // analytically (§9.3 item 1); transverse components are exactly zero.
    out[kEnergy][i] = e[i] / dx + magnetic;
  }
  return out;
}

void Ramp(RunContext& ctx, const Scheme& s, const std::string& refdir) {
  const auto t0 = Clock::now();
  const auto scale = Planar::Units().component_scale();
  // Reference ladder: 25600, 51200, 102400 intervals and 102400 with dt/2;
  // plus the sudden-start verification run of the same code.
  const std::vector<std::string> names = {"ramp_25600_dt1.txt", "ramp_51200_dt1.txt", "ramp_102400_dt1.txt",
                                          "ramp_102400_dt0.5.txt"};
  std::vector<Reference> ref;
  std::string error;
  for (const auto& nm : names) {
    auto r = ReadReference(refdir + "/" + nm);
    if (!r.ok()) {
      error = r.error().Describe();
      break;
    }
    ref.push_back(r.value());
  }
  // §9.3 item 1: the reference's sudden start must have been verified
  // analytically (marker written by tests/verify_lagrangian_sudden.sh holding
  // the SHA-256 of the verified file, which must match the file present).
  if (error.empty()) {
    std::ifstream mk(refdir + "/sudden_25600.verified");
    std::string marked;
    mk >> marked;
    auto sud = ReadReference(refdir + "/sudden_25600.txt");
    if (marked.empty() || !sud.ok() || sud.value().sha256 != marked)
      error = "sudden-start verification of the reference (§9.3 item 1) missing, failed or stale";
  }
  ResultRow q = Row(s.name + ".piston_ramp.reference", "independent Lagrangian gas code (reference/)");
  q.predecessor = "lagrangian_sudden_verification; reference ladder fixture";
  if (!error.empty()) {
    q.status = "SKIP";
    q.reason = "reference unavailable: " + error;
    Emit(ctx, q);
  }
  // Reference qualification on the front, speed and work (field-independent
  // gas quantities) and the local uncertainty per field case below.
  double front_unc = 0.0, speed_unc = 0.0, work_unc = 0.0;
  bool speed_decreasing = false, work_decreasing = false;
  if (error.empty()) {
    const double F1 = ref[0].num("front_180_m"), F2 = ref[1].num("front_180_m"), F3 = ref[2].num("front_180_m"),
                 F3h = ref[3].num("front_180_m");
    const double V1 = ref[0].num("front_speed_135_180_m_s"), V2 = ref[1].num("front_speed_135_180_m_s"),
                 V3 = ref[2].num("front_speed_135_180_m_s"), V3h = ref[3].num("front_speed_135_180_m_s");
    const double W1 = ref[0].num("wall_work_J_m2"), W2 = ref[1].num("wall_work_J_m2"), W3 = ref[2].num("wall_work_J_m2"),
                 W3h = ref[3].num("wall_work_J_m2");
    front_unc = std::fabs(F3 - F2) + std::fabs(F3h - F3);
    speed_unc = (std::fabs(V3 - V2) + std::fabs(V3h - V3)) / std::fabs(V3);
    work_unc = (std::fabs(W3 - W2) + std::fabs(W3h - W3)) / std::fabs(W3);
    speed_decreasing = std::fabs(V3 - V2) < std::fabs(V2 - V1);
    work_decreasing = std::fabs(W3 - W2) < std::fabs(W2 - W1);
    const bool finite = std::isfinite(front_unc) && std::isfinite(speed_unc) && std::isfinite(work_unc);
    // §9.3 item 2: the estimate is accepted only when successive changes
    // decrease (applied to speed and work here; to the local field below).
    const bool ok = finite && speed_unc <= kRefSpeedWorkUncertainty && work_unc <= kRefSpeedWorkUncertainty &&
                    speed_decreasing && work_decreasing;
    q.measured = std::max(speed_unc, work_unc);
    q.unit = "relative";
    q.threshold = kRefSpeedWorkUncertainty;
    q.comparison = "<=";
    q.status = ok ? "PASS" : "SKIP";
    q.reason = "speed uncertainty " + Fmt(speed_unc) + " (successive changes decreasing: " +
               (speed_decreasing ? "yes" : "no") + "), work uncertainty " + Fmt(work_unc) +
               " (decreasing: " + (work_decreasing ? "yes" : "no") + "), front uncertainty " + Fmt(front_unc) +
               " m";
    for (std::size_t i = 0; i < ref.size(); ++i) q.digests.push_back({names[i], ref[i].sha256});
    q.extra = {{"front_180_25600", F1}, {"front_180_51200", F2}, {"front_180_102400", F3}, {"front_180_102400_dt05", F3h},
               {"speed_25600", V1}, {"speed_51200", V2}, {"speed_102400", V3}, {"speed_102400_dt05", V3h},
               {"work_25600", W1}, {"work_51200", W2}, {"work_102400", W3}, {"work_102400_dt05", W3h},
               {"far_buffer_m_102400", ref[2].num("far_buffer_m")}};
    if (!ok) q.reason = "reference not qualified: " + q.reason;
    q.elapsed_s = Seconds(t0);
    Emit(ctx, q);
  }
  const bool qualified = error.empty() && q.status == "PASS";
  for (const auto& f : kFields) {
    const auto tf = Clock::now();
    const Planar::PistonProblem p = Problem(f, 40.0);
    const std::string base = s.name + ".piston_ramp." + f.tag;
    if (!qualified) {
      for (const char* what : {".speed", ".work", ".local"}) {
        ResultRow r = Row(base + what, "independent Lagrangian reference");
        r.status = "SKIP";
        r.predecessor = q.name;
        r.reason = "reference not qualified; §9.3 item 2: the driven row is SKIP and release stays blocked";
        Emit(ctx, r);
      }
      continue;
    }
    const double magnetic = p.Bn_T * p.Bn_T / (2.0 * kMu0);
    const double xw = p.displacement(kEndS);
    const double ref_work = ref[2].num("wall_work_J_m2") - magnetic * xw;  // add the constant stress work
    const double ref_speed = ref[2].num("front_speed_135_180_m_s");
    const double ref_front = ref[2].num("front_180_m");
    std::vector<Run> runs;
    for (int n : kLevels) {
      Run r = Evolve(p, n, s);
      if (!r.ok) {
        error = r.error;
        break;
      }
      runs.push_back(std::move(r));
    }
    // An infrastructure failure gives ERROR on each of the case's three
    // inventory rows (never a missing or renamed row).
    auto emit_errors = [&](const std::string& why) {
      for (const char* what : {".speed", ".work", ".local"}) {
        ResultRow r = Row(base + what, "independent Lagrangian reference");
        r.status = "ERROR";
        r.predecessor = q.name;
        r.reason = why;
        r.elapsed_s = Seconds(tf);
        Emit(ctx, r);
      }
    };
    if (!error.empty()) {
      emit_errors(error);
      error.clear();
      continue;
    }
    // Local comparison on every level, scored mask fixed from the reference.
    struct Local {
      double max_err = 0, max_with_unc = 0, unc_max = 0, left = 0, right = 0;
      int cell = -1, comp = -1, n_left = 0, n_right = 0;
      double x = 0;
      bool spatial_decreasing = true;
    };
    std::vector<Local> locs;
    for (const auto& run : runs) {
      Local L;
      const auto m3 = RemapReference(ref[2], p, run.edges, 0);
      const auto m2 = RemapReference(ref[1], p, run.edges, 0);
      const auto m1 = RemapReference(ref[0], p, run.edges, 0);
      const auto m3h = RemapReference(ref[3], p, run.edges, 0);
      const auto m3l = RemapReference(ref[2], p, run.edges, 1);
      for (const auto* m : {&m3, &m2, &m1, &m3h, &m3l})
        if (!m->ok() && error.empty()) error = m->error().Describe();
      if (!error.empty()) break;
      const auto& r3 = m3.value();
      const auto& r2 = m2.value();
      const auto& r1 = m1.value();
      const auto& r3h = m3h.value();
      const auto& r3l = m3l.value();
      double d32 = 0, d21 = 0;
      const double band = kExclusionM - front_unc;
      for (int i = 0; i < run.cells; ++i) {
        const double xc = 0.5 * (run.edges[i] + run.edges[i + 1]);
        if (!(std::fabs(xc - ref_front) > band)) continue;
        const bool left = xc < ref_front;
        (left ? L.n_left : L.n_right)++;
        for (int k = 0; k < kComponents; ++k) {
          const double err = std::fabs(run.avg[k][i] - r3[k][i]) / scale[k];
          const double unc = (std::fabs(r3[k][i] - r2[k][i]) + std::fabs(r3h[k][i] - r3[k][i]) +
                              std::fabs(r3l[k][i] - r3[k][i])) / scale[k];
          d32 = std::max(d32, std::fabs(r3[k][i] - r2[k][i]) / scale[k]);
          d21 = std::max(d21, std::fabs(r2[k][i] - r1[k][i]) / scale[k]);
          L.unc_max = std::max(L.unc_max, unc);
          (left ? L.left : L.right) = std::max(left ? L.left : L.right, err + unc);
          if (err + unc > L.max_with_unc) {
            L.max_with_unc = err + unc;
            L.max_err = err;
            L.cell = i;
            L.comp = k;
            L.x = xc;
          }
        }
      }
      L.spatial_decreasing = d32 < d21;
      locs.push_back(L);
    }
    if (!error.empty()) {
      emit_errors("remap: " + error);
      error.clear();
      continue;
    }
    const Run& fin = runs.back();
    const Local& LF = locs.back();
    const double cand_speed = (fin.front_180 - fin.front_135) / 45.0;
    const double speed_rel = std::fabs(cand_speed / ref_speed - 1.0) + speed_unc;
    const double work_rel = std::fabs(fin.work / ref_work - 1.0) + work_unc;
    auto add_levels = [&](ResultRow& r) {
      for (std::size_t i = 0; i < runs.size(); ++i) {
        const std::string n = std::to_string(runs[i].cells);
        r.extra.push_back({"speed_rel_" + n, (runs[i].front_180 - runs[i].front_135) / 45.0 / ref_speed - 1.0});
        r.extra.push_back({"work_rel_" + n, runs[i].work / ref_work - 1.0});
        r.extra.push_back({"local_" + n, locs[i].max_with_unc});
        r.extra.push_back({"local_wall_side_" + n, locs[i].left});
        r.extra.push_back({"local_upstream_side_" + n, locs[i].right});
        r.extra.push_back({"scored_wall_side_cells_" + n, static_cast<double>(locs[i].n_left)});
        r.extra.push_back({"scored_upstream_cells_" + n, static_cast<double>(locs[i].n_right)});
        r.extra.push_back({"front_180_" + n, runs[i].front_180});
        r.extra.push_back({"steps_" + n, static_cast<double>(runs[i].diag.accepted_steps)});
        r.extra.push_back({"solver_fallbacks_" + n, static_cast<double>(runs[i].diag.solver_fallbacks)});
        r.extra.push_back({"wall_s_" + n, runs[i].wall_s});
      }
      for (std::size_t i = 0; i < ref.size(); ++i) r.digests.push_back({names[i], ref[i].sha256});
    };
    {
      ResultRow r = Row(base + ".speed", "independent Lagrangian reference (102,400 intervals)");
      r.predecessor = q.name;
      r.measured = speed_rel;
      r.unit = "relative incl. reference uncertainty";
      r.threshold = kSpeedWorkGate;
      r.comparison = "<=";
      r.status = speed_rel <= kSpeedWorkGate ? "PASS" : "FAIL";
      r.reason = "finest grid; average lab speed 135-180 s, candidate " + Fmt(cand_speed) + " m/s, reference " + Fmt(ref_speed);
      r.elapsed_s = Seconds(tf);
      add_levels(r);
      Emit(ctx, r);
    }
    {
      ResultRow r = Row(base + ".work", "independent Lagrangian reference + analytic magnetic stress work");
      r.predecessor = q.name;
      r.measured = work_rel;
      r.unit = "relative incl. reference uncertainty";
      r.threshold = kSpeedWorkGate;
      r.comparison = "<=";
      r.status = work_rel <= kSpeedWorkGate ? "PASS" : "FAIL";
      r.reason = "finest grid; cumulative wall work 0-180 s, candidate " + Fmt(fin.work) + " J/m2, reference " + Fmt(ref_work);
      r.elapsed_s = Seconds(tf);
      Emit(ctx, r);
    }
    {
      ResultRow r = Row(base + ".local", "independent Lagrangian reference, conservative overlap remap");
      r.predecessor = q.name;
      r.measured = LF.max_with_unc;
      r.unit = "scaled conserved + reference uncertainty";
      r.threshold = kLocalGate;
      r.comparison = "<";
      std::ostringstream loc;
      loc << "cell " << LF.cell << " x=" << LF.x / 1e6 << " Mm (" << (LF.x < ref_front ? "wall side" : "upstream side")
          << ", " << ComponentName(LF.comp) << ", error " << LF.max_err << ")";
      r.max_location = loc.str();
      const bool support = LF.n_left > 0 && LF.n_right > 0;
      const bool unc_ok = LF.unc_max <= kRefLocalUncertainty && LF.spatial_decreasing;
      if (!support) {
        r.status = "SKIP";
        r.reason = "missing scored support on one side blocks the test";
      } else if (!unc_ok) {
        r.status = "SKIP";
        r.reason = "reference local uncertainty " + Fmt(LF.unc_max) + " exceeds 0.0015 or successive changes do not "
                   "decrease; driven row blocked (§9.3 item 2)";
      } else {
        r.status = LF.max_with_unc < kLocalGate ? "PASS" : "FAIL";
        r.reason = "wall side " + Fmt(LF.left) + ", upstream side " + Fmt(LF.right) + ", reference uncertainty max " +
                   Fmt(LF.unc_max) + ", band 160 Mm minus front uncertainty " + Fmt(front_unc) + " m";
      }
      r.elapsed_s = Seconds(tf);
      add_levels(r);
      Emit(ctx, r);
    }
  }
}


// ---------------------------------------------------------------------------
// resolution-study (DIAGNOSTIC; no vote)
// ---------------------------------------------------------------------------
// The §9.3 local comparison with free problem parameters.  Purpose (DECISIONS
// item 20): measure the local error behind a smoothly driven shock at the
// cell sizes, driver rise time and Mach number of a part-2 problem BEFORE
// that problem's mesh is fixed.  Ideal MHD has no intrinsic length, so only
// ratios matter: cells per ramp distance, U/a1 and t_end/T_r.
//
// What is the same as in the frozen §9.3 rows: the production column and
// scheme, the piston law, the conservative overlap remap of the reference
// onto the candidate cells, the §10 component scales (d, d u*, p*), the
// definition "error + reference uncertainty", a fixed physical exclusion band
// about the reference front.
// What differs, and is recorded in every row:
//   * every row is DIAGNOSTIC;
//   * B_n = 0 only (the reference is a gas code; a parallel field does not
//     enter the planar solution);
//   * the comparison solution is the last file of --reference and the file
//     before it gives the spatial uncertainty (two levels, not three); the
//     temporal term is included only when --reference-dt is given;
//   * the reference front is located in the comparison file's own profile at
//     t_end with the candidate's LocateFront rule (the reference program
//     reports fronts at 135 s and 180 s only);
//   * the exclusion bands are those of --band-m.
// Units: SI throughout; errors are scaled conserved components (§10 units).
// Frame: laboratory, wall starting at x = 0 and moving towards +x.
// Failure behaviour: an unreadable reference, a refused column or a front
// that cannot be located gives an ERROR row for that mesh; nothing is
// guessed.
int ResolutionStudy(RunContext& ctx, const Scheme& s, const Args& a) {
  const auto scale = Planar::Units().component_scale();
  const auto a1 = a.real("a1-m-s", 1.4e6);
  const auto ramp = a.real("ramp-s", 40.0);
  const auto tend = a.real("t-end-s", kEndS);
  const auto length = a.real("length-m", 2e9);
  for (const auto* v : {&a1, &ramp, &tend, &length})
    if (!v->ok()) {
      std::cerr << v->error().Describe() << '\n';
      return 2;
    }
  if (!(a1.value() > 0.0) || !(ramp.value() > 0.0) || !(tend.value() > ramp.value()) || !(length.value() > 0.0)) {
    std::cerr << "resolution-study needs a1 > 0, ramp > 0, t_end > ramp and length > 0\n";
    return 2;
  }
  std::vector<int> cells;
  for (const auto& c : a.list("cells")) cells.push_back(std::atoi(c.c_str()));
  std::vector<double> bands;
  for (const auto& b : a.list("band-m")) bands.push_back(std::strtod(b.c_str(), nullptr));
  const std::vector<std::string> ref_names = a.list("reference");
  if (cells.empty() || bands.empty() || ref_names.size() < 2) {
    std::cerr << "resolution-study needs --cells, --band-m and at least two --reference files\n";
    return 2;
  }
  for (int n : cells)
    if (n < 8) {
      std::cerr << "resolution-study: a mesh needs at least 8 cells\n";
      return 2;
    }
  Planar::Units u;
  Planar::PistonProblem p;
  p.rho1_kg_m3 = u.d_kg_m3;
  p.U_m_s = 1.4e6;
  p.a1_m_s = a1.value();
  p.Bn_T = 0.0;
  p.ramp_s = ramp.value();
  p.length_m = length.value();
  p.gamma = 5.0 / 3.0;
  const double t_end = tend.value();
  // The study does not use the front speed, so the intermediate front time of
  // Evolve is set to the end time: a mesh on which no front can be located at
  // t_end then reports exactly that (ERROR row, "front at <t_end> s").
  const double t_mid = t_end;
  const std::string tag = a.get("tag", "study");

  // References: every file must describe this problem at this end time.
  std::string error;
  std::vector<Reference> ref;
  auto read_checked = [&](const std::string& path) -> bool {
    auto r = ReadReference(path);
    if (!r.ok()) {
      error = r.error().Describe();
      return false;
    }
    const Reference& R = r.value();
    auto differs = [](double x, double y) { return !(std::fabs(x - y) <= 1e-12 * std::fabs(y)); };
    if (differs(R.num("U_m_s"), p.U_m_s) || differs(R.num("gamma"), p.gamma) ||
        differs(R.num("rho1_kg_m3"), p.rho1_kg_m3) || differs(R.num("p1_Pa"), p.p1_Pa()) ||
        differs(R.num("ramp_s"), p.ramp_s) || differs(R.num("t_end_s"), t_end)) {
      error = "reference " + path + " describes another problem (U, gamma, rho1, p1, ramp or t_end differ)";
      return false;
    }
    ref.push_back(R);
    return true;
  };
  for (const auto& nm : ref_names)
    if (!read_checked(nm)) break;
  const bool with_dt = error.empty() && a.has("reference-dt");
  if (with_dt) read_checked(a.get("reference-dt"));
  const std::size_t i_fine = ref_names.size() - 1, i_coarse = ref_names.size() - 2, i_dt = ref_names.size();

  // Reference front at t_end from the comparison profile itself.
  double ref_front = 0.0, ref_front_coarse = 0.0;
  auto ref_front_of = [&](const Reference& R, double& out) {
    std::vector<double> x(R.mass.size()), r(R.mass.size());
    for (std::size_t i = 0; i < R.mass.size(); ++i) {
      x[i] = 0.5 * (R.edges[i] + R.edges[i + 1]);
      r[i] = R.mass[i] / (R.edges[i + 1] - R.edges[i]);
    }
    auto f = LocateFront(x, r, p.rho1_kg_m3);
    if (!f.ok()) error = "reference front: " + f.error().Describe();
    else out = f.value().position_m;
  };
  if (error.empty()) ref_front_of(ref[i_fine], ref_front);
  if (error.empty()) ref_front_of(ref[i_coarse], ref_front_coarse);
  const double front_unc = std::fabs(ref_front - ref_front_coarse);
  const double xw = p.displacement(t_end);
  const double ref_work = error.empty() ? ref[i_fine].num("wall_work_J_m2") : 0.0;
  const double ref_work_unc =
      error.empty() ? std::fabs(ref[i_fine].num("wall_work_J_m2") / ref[i_coarse].num("wall_work_J_m2") - 1.0) : 0.0;

  for (int n : cells) {
    const auto tf = Clock::now();
    const double dx = p.length_m / n;
    auto base_row = [&](std::size_t ib) {
      ResultRow r = Row(tag + ".piston_resolution." + std::to_string(n) + ".band" + std::to_string(ib),
                        "independent Lagrangian gas code (reference/), two spatial levels");
      r.status = "DIAGNOSTIC";
      r.unit = "scaled conserved incl. reference uncertainty";
      r.threshold = kLocalGate;
      r.comparison = "none (diagnostic; the §9.3 gate value is shown for orientation)";
      return r;
    };
    auto emit_error = [&](const std::string& why) {
      for (std::size_t ib = 0; ib < bands.size(); ++ib) {
        ResultRow r = base_row(ib);
        r.status = "ERROR";
        r.reason = why;
        r.elapsed_s = Seconds(tf);
        Emit(ctx, r);
      }
    };
    if (!error.empty()) {
      emit_error(error);
      continue;
    }
    Run run = Evolve(p, n, s, nullptr, t_end, t_mid);
    if (!run.ok) {
      emit_error(run.error);
      continue;
    }
    const auto mf = RemapReference(ref[i_fine], p, run.edges, 0);
    const auto mc = RemapReference(ref[i_coarse], p, run.edges, 0);
    const auto ml = RemapReference(ref[i_fine], p, run.edges, 1);
    const auto md = with_dt ? RemapReference(ref[i_dt], p, run.edges, 0) : mf;
    std::string remap_error;
    for (const auto* m : {&mf, &mc, &ml, &md})
      if (!m->ok() && remap_error.empty()) remap_error = m->error().Describe();
    if (!remap_error.empty()) {
      emit_error("remap: " + remap_error);
      continue;
    }
    const auto& rf = mf.value();
    const auto& rc = mc.value();
    const auto& rl = ml.value();
    const auto& rd = md.value();
    if (a.has("profile-dir")) {
      // Cell table for position-resolved analysis: the three gas components
      // in §10 scaled units, candidate and reference, and the reference
      // uncertainty (spatial + remap [+ temporal]) of each.
      std::vector<std::vector<double>> table;
      for (int i = 0; i < n; ++i) {
        const double xc = 0.5 * (run.edges[i] + run.edges[i + 1]);
        std::vector<double> row = {xc, (xc - xw) / (ref_front - xw)};
        for (int k : {static_cast<int>(kMass), static_cast<int>(kMomX), static_cast<int>(kEnergy)}) {
          row.push_back(run.avg[k][i] / scale[k]);
          row.push_back(rf[k][i] / scale[k]);
          row.push_back((std::fabs(rf[k][i] - rc[k][i]) + std::fabs(rl[k][i] - rf[k][i]) +
                         std::fabs(rd[k][i] - rf[k][i])) / scale[k]);
        }
        table.push_back(row);
      }
      const Status ws = WriteTable(a.get("profile-dir") + "/" + tag + "_" + std::to_string(n) + ".tsv",
                                   {"x_m", "sheath_fraction_from_wall", "mass", "mass_ref", "mass_unc", "momentum_x",
                                    "momentum_x_ref", "momentum_x_unc", "energy", "energy_ref", "energy_unc"},
                                   table);
      if (!ws.ok()) {
        emit_error("profile: " + ws.error().Describe());
        continue;
      }
    }
    for (std::size_t ib = 0; ib < bands.size(); ++ib) {
      const double band = bands[ib] - front_unc;
      double max_with_unc = 0, max_err = 0, unc_at_max = 0, unc_max = 0, left = 0, right = 0, x_max = 0;
      double rel_rho_max = 0, l1_rho = 0;
      int comp = -1, cell = -1, n_left = 0, n_right = 0;
      for (int i = 0; i < n; ++i) {
        const double xc = 0.5 * (run.edges[i] + run.edges[i + 1]);
        if (!(std::fabs(xc - ref_front) > band)) continue;
        const bool is_left = xc < ref_front;
        (is_left ? n_left : n_right)++;
        if (is_left) {
          l1_rho += std::fabs(run.avg[kMass][i] - rf[kMass][i]) / scale[kMass];
          rel_rho_max = std::max(rel_rho_max, std::fabs(run.avg[kMass][i] / rf[kMass][i] - 1.0));
        }
        for (int k = 0; k < kComponents; ++k) {
          const double err = std::fabs(run.avg[k][i] - rf[k][i]) / scale[k];
          const double unc = (std::fabs(rf[k][i] - rc[k][i]) + std::fabs(rl[k][i] - rf[k][i]) +
                              std::fabs(rd[k][i] - rf[k][i])) / scale[k];
          unc_max = std::max(unc_max, unc);
          (is_left ? left : right) = std::max(is_left ? left : right, err + unc);
          if (err + unc > max_with_unc) {
            max_with_unc = err + unc;
            max_err = err;
            unc_at_max = unc;
            comp = k;
            cell = i;
            x_max = xc;
          }
        }
      }
      ResultRow r = base_row(ib);
      r.measured = max_with_unc;
      r.elapsed_s = Seconds(tf);
      if (n_left < 1) {
        // No scored cell behind the shock: the measurement does not exist.
        r.status = "SKIP";
        r.reason = "no candidate cell centre lies between the wall and the exclusion band";
      } else {
        r.reason = "cells " + std::to_string(n) + ", dx " + Fmt(dx) + " m, band " + Fmt(bands[ib]) + " m, t_end " +
                   Fmt(t_end) + " s, ramp " + Fmt(p.ramp_s) + " s, a1 " + Fmt(p.a1_m_s) + " m/s; error " +
                   Fmt(max_err) + " + uncertainty " + Fmt(unc_at_max) + "; wall side " + Fmt(left) +
                   ", upstream side " + Fmt(right);
        if (cell >= 0)
          r.max_location = "component " + std::string(ComponentName(comp)) + ", cell " + std::to_string(cell) + ", x " +
                           Fmt(x_max) + " m, fraction of the sheath from the wall " +
                           Fmt((x_max - xw) / (ref_front - xw));
      }
      r.extra = {{"dx_m", dx},
                 {"band_m", bands[ib]},
                 {"max_error", max_err},
                 {"uncertainty_at_max", unc_at_max},
                 {"uncertainty_max", unc_max},
                 {"wall_side", left},
                 {"upstream_side", right},
                 {"scored_wall_side_cells", static_cast<double>(n_left)},
                 {"scored_upstream_cells", static_cast<double>(n_right)},
                 {"density_relative_to_reference_max_wall_side", rel_rho_max},
                 {"density_l1_wall_side", n_left ? l1_rho / n_left : 0.0},
                 {"reference_front_m", ref_front},
                 {"reference_front_uncertainty_m", front_unc},
                 {"wall_m", xw},
                 {"sheath_cells", (ref_front - xw) / dx},
                 {"front_error_cells", (run.front_180 - ref_front) / dx},
                 {"work_relative", run.work / ref_work - 1.0},
                 {"reference_work_uncertainty", ref_work_unc},
                 {"temporal_term_included", with_dt ? 1.0 : 0.0},
                 {"steps", static_cast<double>(run.diag.accepted_steps)},
                 {"solver_fallbacks", static_cast<double>(run.diag.solver_fallbacks)},
                 {"wall_s", run.wall_s}};
      for (std::size_t i = 0; i < ref.size(); ++i)
        r.digests.push_back({i < ref_names.size() ? ref_names[i] : a.get("reference-dt"), ref[i].sha256});
      Emit(ctx, r);
    }
  }
  return ctx.count("ERROR") ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv,
                          {"group-dir", "group", "test-name", "role", "scheme", "reference-dir", "variant", "a1-m-s",
                           "ramp-s", "t-end-s", "length-m", "cells", "band-m", "reference", "reference-dt", "tag",
                           "profile-dir"},
                          {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "piston"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  RunContext& C = ctx.value();
  // Parameter study only: register a shock-layer variant before the scheme
  // name is resolved (see RegisterShockLayerVariant).
  if (a.has("variant")) {
    Status vs = RegisterShockLayerVariant(a.get("variant"));
    if (!vs.ok()) {
      std::cerr << vs.error().Describe() << '\n';
      return 2;
    }
  }
  const std::string role = a.get("role");
  if (role == "uniform") {
    Uniform(C);
  } else if (role == "sudden") {
    auto s = SchemeByName(a.get("scheme", "hlld2"));
    if (!s.ok()) return 2;
    Sudden(C, s.value(), false);
  } else if (role == "sudden-matrix") {
    for (const char* n : {"hll1", "hlld1", "hll2"}) Sudden(C, SchemeByName(n).value(), true);
  } else if (role == "ramp") {
    auto s = SchemeByName(a.get("scheme", "hlld2"));
    if (!s.ok() || a.get("reference-dir").empty()) {
      std::cerr << "ramp needs --scheme and --reference-dir\n";
      return 2;
    }
    Ramp(C, s.value(), a.get("reference-dir"));
  } else if (role == "resolution-study") {
    auto s = SchemeByName(a.get("scheme", "hlld2"));
    if (!s.ok()) return 2;
    return ResolutionStudy(C, s.value(), a);
  } else {
    std::cerr << "role must be uniform, sudden, sudden-matrix, ramp or resolution-study\n";
    return 2;
  }
  return (C.count("FAIL") + C.count("ERROR") + C.count("SKIP")) ? 1 : 0;
}
