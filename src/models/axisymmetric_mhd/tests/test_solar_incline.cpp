// tests/test_solar_incline.cpp -- part D of DECISIONS.md item 40 (item 31,
// reading af): a known answer FROM THE SOLVER for the second reading of the
// front.  STATUS: stage B, EXPERIMENTAL.
//
// THE PROBLEM.  Gas at rest without a magnetic field, gamma = 5/3, on the
// mesh of the cap campaign (examples/solar-cap-1.in with its nr and ntheta
// replaced: 2.5 to 50 solar radii with logarithmic spacing, from the axis to
// the equator).  Inside the slab |z| < z1, z = r cos(theta) being the height
// above the equatorial plane, density and pressure are higher than outside
// by one factor, 11 * 3^5 = 2,673.  The slab drives a plane shock of Mach 3
// along +z into the gas at rest.  A plane normal to the axis is
// axisymmetric, so the exact solution of the one-dimensional Riemann problem
// is the exact solution on this mesh, and the front crosses the radial
// column at colatitude theta at exactly the angle theta.
//
// THE EXACT SOLUTION (the oracle).  With a0 the sound speed of the gas at
// rest (and of the slab, whose density and pressure are higher by the same
// factor), and xi = (z - z1) / t:
//   xi >= 3 a0              the gas at rest (rho0, p0)
//   2 a0 <= xi < 3 a0       behind the shock: 3 rho0, 11 p0, velocity 2 a0
//   5 a0/3 <= xi < 2 a0     expanded slab gas: 99 rho0, 11 p0, velocity 2 a0
//   -a0 < xi < 5 a0/3       the rarefaction: u = (3/4)(a0 + xi), a = a0 - u/3,
//                           rho = rho_slab (a/a0)^3, p = p_slab (a/a0)^5
//   xi <= -a0               the slab at rest
// The star pressure and the contact velocity are taken from the exact
// Riemann solver of the reference package (amps_mhd_reference/gas_riemann.hpp,
// qualified in part 1) and must equal 11 p0 and 2 a0 to 1e-9; the shock speed
// and the compression follow from them by the jump conditions.  Front:
// r_s = (z1 + 3 a0 t) / cos(theta), normal along z, normal speed 3 a0,
// compression 3.  The solution holds until the rarefaction reaches the
// equatorial plane at t = z1 / a0; the run ends before that.
//
// THE RUN.  The numerical options are those of the campaign, taken from the
// resolved example deck: the HLLD pair with the shock-front switch
// pressure-jump-1 at the threshold 5, the MC limiter, SSPRK2, the Courant
// number 0.35, five-point quadrature of the start state.  Changed for this
// problem: no gravity, no heating, nothing subtracted; both radial
// boundaries are `exterior` and take the exact solution at the time of the
// stage; the axis and the `reflect` equator stay.  One passive tag marks the
// slab gas, so that the tracker finds the material boundary as it does in
// the cap.  An output every 60 s is appended to a series archive by the
// recorder that amhd-run uses, with the tracker options of the cap run (the
// half-angle of the second normal, Solar::kSecondNormalHalfAngle_rad).
// THE RUN STARTS A SHOCK FROM A JUMP.  That is outside the qualified scope
// of DECISIONS.md item 19; the problem says so (InitialDataContainJump).  No
// row here judges the state behind the front.
//
// ROWS, on 512x128 and on 1,024x256 (three each):
//   incline.<mesh>.front_radius   tracked radius against the exact one,
//                                 relative; gate 1%
//   incline.<mesh>.normal_speed   second normal speed against 3 a0, relative;
//                                 gate 2%
//   incline.<mesh>.compression    compression_jump against 3, relative;
//                                 gate 2%
// Every value is read from tracks/surfaces.tsv of the published archive and
// taken to the fixed angles 0, 15, 35, 45 and 55 degrees by the stencil of
// definition 6 (linear between the two neighbouring columns).
//
// SCORED OUTPUTS, fixed from the exact solution before any run (reading
// af).  At a fixed angle an output is scored when the exact distance along
// the column between the shock and the contact, in radial cells, is at least
//   N(theta) = (quiet + gap + fit + margin) + margin + 2
//              + (1.5 + 4.5) m(theta),     m = 1 + (dtheta / dln r) tan(theta).
// The first bracket is the reach of the tracker's downstream sets beyond the
// layer (13 cells with the widths of definition 9); the second margin is
// what the indicator adds to a layer on each side; 2 cells are slack; 1.5 m
// and 4.5 m are the part of the shock layer inward of the front and half the
// band of the material boundary, both as measured in the run of record at
// normal incidence and scaled by the number of radial cells that a layer of
// one cell normal to a front inclined by theta covers along the column.
// The distance does not depend on the angle; N does.  A scored output at
// which a column of the stencil is not valid or lacks the second reading is
// counted as missing, and one missing output makes the three rows of the
// mesh FAIL.
//
// DIAGNOSTICS (no vote), prefixes incline.first. and incline.order.: the
// three differences angle by angle with the scored interval; the first
// reading (normal speed and fitted compression) against the exact answer;
// the direction of both normals against the axis; the two fitted upstream
// states against the gas at rest; the density behind the front cell by cell
// at the last output; the run counters; and the ratio of the largest
// differences of the two meshes.
//
// STATUS RULES.  ERROR: the deck cannot be resolved, the oracle is not the
// one stated, the solver refuses a step, the archive cannot be written or
// read, or the table and the tracker's own record disagree.  FAIL: a
// criterion evaluated and not met.  Units: SI; angles in radians inside,
// degrees in row texts; times in seconds from the start.
//
//   usage: amhd-test-solar-incline --group-dir DIR --group solar
//          --test-name NAME --examples DIR [--construction-only 1]
// --construction-only 1 (development) prints the oracle and the scored
// intervals of both meshes, creates no solver, writes no row and ends with
// status 3.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "amps_mhd/analysis/cap_metrics.hpp"
#include "amps_mhd/analysis/meridian_tracker.hpp"
#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_series.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/reader.hpp"
#include "amps_mhd/status.hpp"
#include "amps_mhd_reference/gas_riemann.hpp"
#include "support/cap_campaign_matrix.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Analysis::CapGrid;

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
const double kNaN = std::numeric_limits<double>::quiet_NaN();

// ---------------------------------------------------------------------------
// The numbers of reading af
// ---------------------------------------------------------------------------
constexpr double kSolarRadius_m = 6.957e8;             // the unit of the deck's radii [m]
constexpr double kGamma = 5.0 / 3.0;                   // ratio of specific heats
constexpr double kAmbientDensity_kg_m3 = 1.0e-18;      // gas at rest
constexpr double kAmbientPressure_Pa = 1.5e-7;         // gas at rest; sound speed 5.0e5 m/s
constexpr double kSlabFactor = 2673.0;                 // 11 * 3^5: slab over ambient, density and pressure alike
constexpr double kSlabHalfWidth_m = 5.0 * kSolarRadius_m;  // z1
constexpr double kStride_s = 60.0;                     // one output every 60 s
constexpr int kOutputs = 115;                          // the last at 6,900 s, before z1 / a0 = 6,957 s
// What the exact solution must be, to kOracleTolerance (relative).
constexpr double kExactPressureRatio = 11.0;           // p* / p0
constexpr double kExactContactMach = 2.0;              // u* / a0
constexpr double kExactShockMach = 3.0;                // S / a0
constexpr double kExactCompression = 3.0;              // rho behind the shock over rho0
constexpr double kOracleTolerance = 1e-9;
// The two meshes and the fixed angles [degrees].
struct MeshSize {
  int nr, ntheta;
  const char* name;
};
constexpr std::array<MeshSize, 2> kMeshes = {{{512, 128, "512x128"}, {1024, 256, "1024x256"}}};
constexpr std::array<double, 5> kAnglesDeg = {0.0, 15.0, 35.0, 45.0, 55.0};
// Gates (item 40, part D: the numbers of section 16).
constexpr double kGateRadius = 0.01;       // tracked radius, relative
constexpr double kGateSpeed = 0.02;        // second normal speed, relative
constexpr double kGateCompression = 0.02;  // compression_jump, relative
// The rule of the scored outputs (header, SCORED OUTPUTS) [radial cells].
constexpr double kShockLayerInwardCells = 1.5;  // per unit of m(theta)
constexpr double kBandHalfCells = 4.5;          // per unit of m(theta)
constexpr double kSlackCells = 2.0;
// Cells behind the exact front whose density is reported at the last output,
// and the first of them that counts for the value of the diagnostic.
constexpr int kBehindCells = 24, kBehindFirstCounted = 13;
// The table and the tracker's own record must agree to this relative
// difference (the table carries every digit of a double).
constexpr double kTableTolerance = 1e-12;

std::string Fmt17(double x) {
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.17g", x);
  return buffer;
}
std::string Fmt6(double x) {
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.6g", x);
  return buffer;
}

// ---------------------------------------------------------------------------
// The exact solution
// ---------------------------------------------------------------------------
struct Exact {
  double a0 = 0.0;              // sound speed of the gas at rest and of the slab [m/s]
  double rho_slab = 0.0, p_slab = 0.0;
  double p_star = 0.0;          // pressure between the rarefaction and the shock [Pa]
  double u_star = 0.0;          // velocity there, the speed of the contact [m/s]
  double shock_speed = 0.0;     // S [m/s]
  double rho_shocked = 0.0;     // density behind the shock [kg/m^3]
  double rho_expanded = 0.0;    // density of the slab gas behind the contact [kg/m^3]
  double tail = 0.0;            // xi of the tail of the rarefaction [m/s]; its head is -a0
  double end_s = 0.0;           // z1 / a0: the rarefaction reaches the equatorial plane [s]
};

// Builds the oracle and checks that it is the one of the header.  The star
// state comes from the reference package; an exception of it passes on.
Exact MakeExact() {
  Exact e;
  e.a0 = std::sqrt(kGamma * kAmbientPressure_Pa / kAmbientDensity_kg_m3);
  e.rho_slab = kSlabFactor * kAmbientDensity_kg_m3;
  e.p_slab = kSlabFactor * kAmbientPressure_Pa;
  const Reference::GasRiemannStar star = Reference::SolveGasRiemannStar(
      Reference::GasState1D{e.rho_slab, 0.0, e.p_slab}, Reference::GasState1D{kAmbientDensity_kg_m3, 0.0, kAmbientPressure_Pa}, kGamma);
  e.p_star = star.p_Pa;
  e.u_star = star.u_m_s;
  // The jump conditions of a shock that runs into gas at rest (Toro 2009,
  // eqs. 3.55 and 3.59 with the gas ahead at rest).
  const double ratio = e.p_star / kAmbientPressure_Pa;
  e.shock_speed = e.a0 * std::sqrt((kGamma + 1.0) / (2.0 * kGamma) * ratio + (kGamma - 1.0) / (2.0 * kGamma));
  e.rho_shocked = kAmbientDensity_kg_m3 * ((kGamma + 1.0) * ratio + (kGamma - 1.0)) / ((kGamma - 1.0) * ratio + (kGamma + 1.0));
  // The slab gas expands isentropically to the star pressure.
  e.rho_expanded = e.rho_slab * std::pow(e.p_star / e.p_slab, 1.0 / kGamma);
  e.tail = e.u_star - std::sqrt(kGamma * e.p_star / e.rho_expanded);
  e.end_s = kSlabHalfWidth_m / e.a0;
  const auto near = [](double value, double expected) { return std::fabs(value / expected - 1.0) <= kOracleTolerance; };
  Require(near(ratio, kExactPressureRatio) && near(e.u_star / e.a0, kExactContactMach) && near(e.shock_speed / e.a0, kExactShockMach) &&
              near(e.rho_shocked / kAmbientDensity_kg_m3, kExactCompression),
          "the exact solution is not the Mach 3 shock of reading af: p*/p0 = " + Fmt17(ratio) + ", u*/a0 = " + Fmt17(e.u_star / e.a0) +
              ", S/a0 = " + Fmt17(e.shock_speed / e.a0) + ", compression = " + Fmt17(e.rho_shocked / kAmbientDensity_kg_m3));
  Require(kStride_s * kOutputs < e.end_s, "the last output lies after the rarefaction has reached the equatorial plane");
  return e;
}

// The gas at height z [m] above the equatorial plane at time t [s]: density
// [kg/m^3], pressure [Pa], velocity along z [m/s] and the fraction of slab
// gas.  For t <= 0 it is the start state.  Valid for t < Exact::end_s.
struct Gas {
  double rho = 0.0, p = 0.0, v_z = 0.0, slab = 0.0;
};
Gas ExactGas(const Exact& e, double z_m, double t_s) {
  const double s = std::fabs(z_m) - kSlabHalfWidth_m;  // beyond the edge of the slab [m]
  const Gas ambient{kAmbientDensity_kg_m3, kAmbientPressure_Pa, 0.0, 0.0};
  const Gas slab{e.rho_slab, e.p_slab, 0.0, 1.0};
  Gas g;
  if (!(t_s > 0.0)) {
    g = s < 0.0 ? slab : ambient;
  } else {
    const double xi = s / t_s;
    if (xi >= e.shock_speed) {
      g = ambient;
    } else if (xi >= e.u_star) {
      g = Gas{e.rho_shocked, e.p_star, e.u_star, 0.0};
    } else if (xi >= e.tail) {
      g = Gas{e.rho_expanded, e.p_star, e.u_star, 1.0};
    } else if (xi > -e.a0) {
      // The rarefaction that runs into the slab at rest (Toro 2009, eq. 4.56).
      const double u = 2.0 / (kGamma + 1.0) * (e.a0 + xi);
      const double a = e.a0 - 0.5 * (kGamma - 1.0) * u;
      const double scale = a / e.a0;
      g = Gas{e.rho_slab * std::pow(scale, 2.0 / (kGamma - 1.0)), e.p_slab * std::pow(scale, 2.0 * kGamma / (kGamma - 1.0)), u, 1.0};
    } else {
      g = slab;
    }
  }
  if (z_m < 0.0) g.v_z = -g.v_z;  // the mirror image below the plane
  return g;
}

// The problem of the solver: the exact solution as start state and as the
// state beyond both radial boundaries.
class InclinedShock final : public MeridianProblem {
 public:
  explicit InclinedShock(const Exact& e) : e_(e) {}
  std::string Name() const override { return "fixture/inclined-plane-shock(mach 3, slab half-width 5 solar radii)"; }
  // The slab is a step: the run starts a shock from a jump (DECISIONS.md
  // item 19; item 31, reading af).
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const double cosine = std::cos(at.x2), sine = std::sin(at.x2);
    const Gas g = ExactGas(e_, at.x1 * cosine, at.time_s);
    MeridianState s;
    s.rho = g.rho;
    s.p = g.p;
    // A velocity along z in the components along (r, theta, phi).
    s.v = Vec3{g.v_z * cosine, -g.v_z * sine, 0.0};
    s.B = Vec3{0.0, 0.0, 0.0};
    s.fraction[0] = g.slab;
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& /*at*/) const override { return 0.0; }

 private:
  Exact e_;
};

// ---------------------------------------------------------------------------
// Mesh and options of the campaign
// ---------------------------------------------------------------------------
struct Setup {
  MeridianMesh mesh;
  MeridianOptions options;
  double dlnr = 0.0, dtheta = 0.0;  // widths of a cell in ln r and in theta [1, rad]
};

Setup MakeSetup(const std::string& examples, const MeshSize& size) {
  std::string text = ReadFile(examples + "/solar-cap-1.in");
  Require(!text.empty(), "the example deck cannot be read");
  text = WithDeckValue(text, "nr", std::to_string(size.nr));
  text = WithDeckValue(text, "ntheta", std::to_string(size.ntheta));
  Require(!text.empty(), "the example deck has no single nr or ntheta key");
  text = WithShockSwitch(text, true);
  const ConfigSchema schema = Take(Solar::CapDeckSchema(), "cap deck schema");
  const ParsedConfig parsed = Take(ParseConfig(text, schema), "parsing the deck");
  const Solar::CapDeck deck = Take(Solar::ResolveCapDeck(parsed), "resolving the deck");
  MeridianOptions o = deck.options;
  // The method must be the campaign's: the HLLD pair with the shock-front
  // switch, limited linear reconstruction (the MC limiter), the Courant
  // number and the quadrature of the start state.
  Require(o.face.solver && o.face.solver->Name() == "hlld" && o.shock_switch == MeridianShockSwitch::pressure_jump_1 &&
              o.shock_switch_threshold == kCampaignShockThreshold && o.order == 2 &&
              o.cfl == 0.35 && o.quadrature_points == 5 && o.lower == MeridianBoundary::axis && o.upper == MeridianBoundary::reflect &&
              std::fabs(o.face.gamma - kGamma) <= 1e-15,
          "the example deck does not resolve to the method of the campaign");
  // What the plane shock changes.
  o.inner = MeridianBoundary::exterior;  // the exact solution beyond r_min
  o.outer = MeridianBoundary::exterior;  // and beyond r_max
  o.gm_m3_s2 = 0.0;                      // no gravity
  o.heating = false;                     // no heating
  o.subtract_equilibrium = false;        // nothing is subtracted: the gas at rest is uniform
  o.transport = MeridianTransport::full;
  o.tags = 1;                            // the slab gas
  o.sector_cells = 0;
  Setup s{Take(Solar::MakeCapMesh(deck), "cap mesh"), o, 0.0, 0.0};
  const std::vector<double>& r = s.mesh.r_face_m();
  const std::vector<double>& theta = s.mesh.theta_face_rad();
  Require(static_cast<int>(r.size()) == size.nr + 1 && static_cast<int>(theta.size()) == size.ntheta + 1, "the cap mesh has another size");
  s.dlnr = std::log(r.back() / r.front()) / size.nr;
  s.dtheta = (theta.back() - theta.front()) / size.ntheta;
  for (int i = 0; i < size.nr; ++i)
    Require(std::fabs(std::log(r[static_cast<std::size_t>(i) + 1] / r[static_cast<std::size_t>(i)]) - s.dlnr) <= 1e-9 * s.dlnr,
            "the cap mesh is not logarithmic in radius");
  for (int j = 0; j < size.ntheta; ++j)
    Require(std::fabs(theta[static_cast<std::size_t>(j) + 1] - theta[static_cast<std::size_t>(j)] - s.dtheta) <= 1e-9 * s.dtheta,
            "the cap mesh is not uniform in angle");
  return s;
}

// ---------------------------------------------------------------------------
// The scored outputs (header, SCORED OUTPUTS)
// ---------------------------------------------------------------------------
// Radial cells that the tracker needs between the exact shock and the exact
// contact at the colatitude theta [rad].
double RequiredCells(const Setup& s, double theta_rad) {
  const Analysis::TrackerOptions t;  // the widths of definition 9, as the recorder uses them
  const double margin = 0.5 * t.detection_width;
  const double reach = t.quiet_cells + t.gap_cells + t.fit_cells + margin;
  const double m = 1.0 + s.dtheta / s.dlnr * std::tan(theta_rad);
  return reach + margin + kSlackCells + (kShockLayerInwardCells + kBandHalfCells) * m;
}
// Exact distance between shock and contact along any column at time t [s],
// in radial cells.  It does not depend on the angle.
double SeparationCells(const Exact& e, const Setup& s, double t_s) {
  return std::log((kSlabHalfWidth_m + e.shock_speed * t_s) / (kSlabHalfWidth_m + e.u_star * t_s)) / s.dlnr;
}
// The first scored output of an angle (kOutputs + 1 when there is none).
int FirstScored(const Exact& e, const Setup& s, double theta_rad) {
  const double needed = RequiredCells(s, theta_rad);
  for (int k = 1; k <= kOutputs; ++k)
    if (SeparationCells(e, s, k * kStride_s) >= needed) return k;
  return kOutputs + 1;
}

// ---------------------------------------------------------------------------
// One run
// ---------------------------------------------------------------------------
struct Table {
  std::map<std::string, std::size_t> column;
  std::vector<std::vector<std::string>> rows;
  const std::string& At(std::size_t row, const char* name) const {
    const auto it = column.find(name);
    if (it == column.end()) throw std::runtime_error(std::string("fixture: the table has no column ") + name);
    return rows[row][it->second];
  }
};
std::vector<std::string> SplitTabs(const std::string& line) {
  std::vector<std::string> fields;
  std::size_t begin = 0;
  for (;;) {
    const std::size_t tab = line.find('\t', begin);
    fields.push_back(line.substr(begin, tab == std::string::npos ? std::string::npos : tab - begin));
    if (tab == std::string::npos) break;
    begin = tab + 1;
  }
  return fields;
}
Table ParseTable(const std::string& text) {
  Table table;
  std::istringstream in(text);
  std::string line;
  Require(static_cast<bool>(std::getline(in, line)), "tracks/surfaces.tsv has no header");
  const std::vector<std::string> header = SplitTabs(line);
  for (std::size_t n = 0; n < header.size(); ++n) table.column[header[n]] = n;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    table.rows.push_back(SplitTabs(line));
    Require(table.rows.back().size() == header.size(), "a row of tracks/surfaces.tsv has another number of fields than the header");
  }
  return table;
}
double TableValue(const std::string& token) {
  if (token == "NaN") return kNaN;
  char* end = nullptr;
  const double value = std::strtod(token.c_str(), &end);
  Require(end != token.c_str() && *end == '\0', "the table field '" + token + "' is not a number");
  return value;
}
long TableIndex(const std::string& token) {
  char* end = nullptr;
  const long value = std::strtol(token.c_str(), &end, 10);
  Require(end != token.c_str() && *end == '\0', "the table field '" + token + "' is not a whole number");
  return value;
}

// What the published table says of the front in one column of one cut.
struct FrontRow {
  bool present = false, valid = false;
  std::string reason = "no_row", second = "none";
  double radius_m = kNaN, normal_speed2_m_s = kNaN, compression_jump = kNaN;
};

struct Run {
  std::string name;
  Setup setup;
  CapGrid grid;
  std::vector<Analysis::TrackedCut> tracked;      // the tracker's own record, [cut]
  std::vector<std::vector<FrontRow>> front;       // from the published table, [cut][column]
  std::vector<double> rho_last;                   // cell densities of the last output [kg/m^3], k = i * Ntheta + j
  MeridianCounters counters;
  double wall_s = 0.0;
};

Run MakeRun(const Exact& e, const std::string& examples, const MeshSize& size, const std::string& scratch) {
  const auto t0 = std::chrono::steady_clock::now();
  // The mesh has no empty state, so the run is made around its setup.
  Run run{size.name, MakeSetup(examples, size), CapGrid(), {}, {}, {}, MeridianCounters(), 0.0};
  run.grid.r_face_m = run.setup.mesh.r_face_m();
  run.grid.theta_face_rad = run.setup.mesh.theta_face_rad();
  const auto problem = std::make_shared<InclinedShock>(e);
  MeridianSolver solver = Take(MeridianSolver::Create(run.setup.mesh, problem, run.setup.options, 0.0), "creating the solver");

  // The archive, written as amhd-run writes that of a cap run.
  const std::string directory = scratch + "/" + size.name;
  fs::remove_all(directory);
  fs::create_directories(scratch);
  SeriesRunInfo info;
  info.run_id = std::string("inclined-plane-shock:") + size.name;
  info.code_revision = "known-answer-test";
  info.code_tree_digest = std::string(64, '0');
  info.compiler = "not recorded by this test";
  info.frame = "nonrotating-inertial-polar-axis-1";
  info.origin = "controlled";
  info.clock = "model-elapsed-seconds-1";
  info.eos = "ideal-gas-constant-gamma-1";
  info.composition = "unspecified";
  info.tag_names = {"ejecta"};
  info.capabilities = {"fields", "caches", "regions", "ledger", "tracks"};
  info.capability_mask = 31;
  info.scope = "stage-B:experimental:serial:nonrotating";
  // The second reading of the front, with the half-angle of the cap run.
  info.tracker.surface_fit_half_angle_rad = Solar::kSecondNormalHalfAngle_rad;
  info.config_text = std::string("incline_mesh=") + size.name + "\nrun_sector_cells=0\nschema=amhd-incline-1\n";
  MeridianSeriesRecorder recorder = Take(MeridianSeriesRecorder::Create(directory, solver, info), "creating the archive");
  Need(recorder.Append(solver), "cut 0");
  for (int k = 1; k <= kOutputs; ++k) {
    Need(solver.AdvanceTo(k * kStride_s), "advancing to output " + std::to_string(k));
    Need(recorder.Append(solver), "output " + std::to_string(k));
  }
  const std::string identity = Take(recorder.Publish(), "publishing the archive");
  run.tracked = recorder.tracked();
  Require(run.tracked.size() == static_cast<std::size_t>(kOutputs) + 1, "the tracker has another number of cuts than the run");
  run.counters = solver.counters();
  run.rho_last = Take(solver.Primitives(), "primitives of the last output").rho;
  Require(run.rho_last.size() == static_cast<std::size_t>(size.nr) * static_cast<std::size_t>(size.ntheta),
          "the primitives have another size than the mesh");

  // The table of the published archive, through the reader.
  const Archive::Series series = Take(Archive::Series::Open(directory, identity, Archive::kSeriesSchema), "opening the archive");
  const Archive::TextPtr text = Take(series.bundle().ReadText("tracks/surfaces.tsv"), "reading tracks/surfaces.tsv");
  const Table table = ParseTable(*text);
  const std::size_t nt = static_cast<std::size_t>(size.ntheta);
  run.front.assign(static_cast<std::size_t>(kOutputs) + 1, std::vector<FrontRow>(nt));
  for (std::size_t n = 0; n < table.rows.size(); ++n) {
    if (table.At(n, "type") != "shock") continue;
    const long ordinal = TableIndex(table.At(n, "ordinal")), column = TableIndex(table.At(n, "column"));
    Require(ordinal >= 0 && ordinal <= kOutputs && column >= 0 && static_cast<std::size_t>(column) < nt,
            "a row of tracks/surfaces.tsv names a cut or a column outside the run");
    FrontRow& f = run.front[static_cast<std::size_t>(ordinal)][static_cast<std::size_t>(column)];
    Require(!f.present, "tracks/surfaces.tsv has two rows of a front for one column of one cut");
    f.present = true;
    f.valid = table.At(n, "valid") == "1";
    f.reason = table.At(n, "reason");
    f.second = table.At(n, "second_reading");
    f.radius_m = TableValue(table.At(n, "radius_m"));
    f.normal_speed2_m_s = TableValue(table.At(n, "normal_speed2_m_s"));
    f.compression_jump = TableValue(table.At(n, "compression_jump"));
    // The table must say what the tracker's own record says.
    const Analysis::ShockPoint& p = run.tracked[static_cast<std::size_t>(ordinal)].front[static_cast<std::size_t>(column)];
    const auto same = [](double a, double b) {
      return (std::isnan(a) && std::isnan(b)) || std::fabs(a - b) <= kTableTolerance * std::max(std::fabs(a), std::fabs(b));
    };
    Require(f.second == Analysis::SecondReadingName(p.second) && same(f.radius_m, p.radius_m) &&
                same(f.normal_speed2_m_s, p.normal_speed2_m_s) && same(f.compression_jump, p.compression_jump) &&
                f.valid == (p.status == Analysis::TrackStatus::resolved),
            "tracks/surfaces.tsv and the tracker's record disagree in cut " + std::to_string(ordinal) + ", column " +
                std::to_string(column));
  }
  run.wall_s = Since(t0);
  return run;
}

// ---------------------------------------------------------------------------
// Scores of one run
// ---------------------------------------------------------------------------
struct AngleScore {
  int first_scored = 0;       // ordinal of the first scored output
  double required_cells = 0.0;
  long scored = 0, missing = 0;
  Worst radius, speed, compression;          // the judged differences
  Worst first_speed, first_compression;      // the first reading (no vote)
};
struct Scores {
  std::array<AngleScore, kAnglesDeg.size()> at;
  long scored = 0, missing = 0;
  std::map<std::string, long> reasons;       // of the missing outputs
  Worst radius, speed, compression, first_speed, first_compression;
  Worst normal_deg, normal2_deg;             // direction of the two normals against the axis [degrees]
  Worst p_quiet, p_far, rho_quiet, rho_far;  // fitted upstream state against the gas at rest, relative
};

// Angle [degrees] between a unit vector with the components (n_r, n_theta)
// at the colatitude theta and the axis +z, whose components there are
// (cos(theta), -sin(theta)).
double AngleToAxisDeg(double n_r, double n_theta, double theta_rad) {
  const double dot = n_r * std::cos(theta_rad) - n_theta * std::sin(theta_rad);
  return std::acos(std::max(-1.0, std::min(1.0, dot))) * 180.0 / kPi;
}

Scores Score(const Exact& e, const Run& run) {
  Scores out;
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const double angle = kAnglesDeg[n] * kPi / 180.0;
    AngleScore& a = out.at[n];
    a.required_cells = RequiredCells(run.setup, angle);
    a.first_scored = FirstScored(e, run.setup, angle);
    const Analysis::AngleStencil stencil = Take(Analysis::FixedAngleStencil(run.grid, angle), "angle stencil");
    const bool one = stencil.j_high == stencil.j_low;
    const std::size_t columns[2] = {stencil.j_low, stencil.j_high};
    const double weights[2] = {one ? 1.0 : stencil.w_low, one ? 0.0 : stencil.w_high};
    const int used = one ? 1 : 2;
    for (int k = a.first_scored; k <= kOutputs; ++k) {
      const double t = k * kStride_s;
      const auto where = [&] {
        return run.name + ", " + Fmt6(kAnglesDeg[n]) + " degrees, output " + std::to_string(k) + " (" + Fmt6(t) + " s)";
      };
      ++a.scored;
      ++out.scored;
      // Every column of the stencil must be valid and carry the second reading.
      std::string lack;
      for (int c = 0; c < used && lack.empty(); ++c) {
        const FrontRow& f = run.front[static_cast<std::size_t>(k)][columns[c]];
        if (!f.present) lack = "no_row";
        else if (!f.valid) lack = "not_valid:" + f.reason;
        else if (f.second != "ok") lack = "second_reading:" + f.second;
        else if (!std::isfinite(f.radius_m) || !std::isfinite(f.normal_speed2_m_s) || !std::isfinite(f.compression_jump)) lack = "not_a_number";
      }
      if (!lack.empty()) {
        ++a.missing;
        ++out.missing;
        ++out.reasons[lack];
        continue;
      }
      // To the fixed angle, as definition 6 takes a number of a column there.
      double radius = 0.0, speed = 0.0, compression = 0.0, first_speed = 0.0, first_compression = 0.0;
      for (int c = 0; c < used; ++c) {
        const FrontRow& f = run.front[static_cast<std::size_t>(k)][columns[c]];
        const Analysis::ShockPoint& p = run.tracked[static_cast<std::size_t>(k)].front[columns[c]];
        radius += weights[c] * f.radius_m;
        speed += weights[c] * f.normal_speed2_m_s;
        compression += weights[c] * f.compression_jump;
        first_speed += weights[c] * p.normal_speed_m_s;
        first_compression += weights[c] * p.compression;
        // Per column: the normals and the fitted upstream states.
        out.normal_deg.Add(AngleToAxisDeg(p.normal_r, p.normal_theta, p.theta_rad), where);
        out.normal2_deg.Add(AngleToAxisDeg(p.normal2_r, p.normal2_theta, p.theta_rad), where);
        out.rho_quiet.Add(std::fabs(p.upstream[0] / kAmbientDensity_kg_m3 - 1.0), where);
        out.rho_far.Add(std::fabs(p.upstream_far[0] / kAmbientDensity_kg_m3 - 1.0), where);
        out.p_quiet.Add(std::fabs(p.upstream[1] / kAmbientPressure_Pa - 1.0), where);
        out.p_far.Add(std::fabs(p.upstream_far[1] / kAmbientPressure_Pa - 1.0), where);
      }
      const double exact_radius = (kSlabHalfWidth_m + e.shock_speed * t) / std::cos(angle);
      const double d_radius = std::fabs(radius / exact_radius - 1.0);
      const double d_speed = std::fabs(speed / e.shock_speed - 1.0);
      const double d_compression = std::fabs(compression / kExactCompression - 1.0);
      const double d_first_speed = std::fabs(first_speed / e.shock_speed - 1.0);
      const double d_first_compression = std::fabs(first_compression / kExactCompression - 1.0);
      a.radius.Add(d_radius, where);
      a.speed.Add(d_speed, where);
      a.compression.Add(d_compression, where);
      a.first_speed.Add(d_first_speed, where);
      a.first_compression.Add(d_first_compression, where);
      out.radius.Add(d_radius, where);
      out.speed.Add(d_speed, where);
      out.compression.Add(d_compression, where);
      out.first_speed.Add(d_first_speed, where);
      out.first_compression.Add(d_first_compression, where);
    }
  }
  return out;
}

// The value of a largest difference, NaN where nothing entered it.
double ValueOf(const Worst& w) { return w.count > 0 ? w.value : kNaN; }

const char* const kFixture =
    "plane gas shock of Mach 3 inclined to the radial columns (DECISIONS.md item 40, part D; item 31, reading af): slab |z| < 5 solar "
    "radii with 2,673 times the density and the pressure of the gas at rest, gamma 5/3, no field, the mesh and the method of the "
    "campaign, exact solution beyond both radial boundaries, outputs every 60 s to 6,900 s; fixed angles 0, 15, 35, 45 and 55 degrees; "
    "the run starts a shock from a jump (outside the qualified scope of item 19) and no row judges the state behind the front";

// The three voting rows and the diagnostics of one mesh.
void MeshRows(Rows& rows, const Exact& e, const Run& run, const Scores& s, std::chrono::steady_clock::time_point t0) {
  const std::string prefix = "incline." + run.name + ".";
  const std::string first = "incline.first." + run.name + ".";
  const bool complete = s.scored > 0 && s.missing == 0;
  Extra extra = {{"scored_outputs", static_cast<double>(s.scored)}, {"missing_outputs", static_cast<double>(s.missing)}};
  for (const auto& reason : s.reasons) extra.push_back({"missing." + reason.first, static_cast<double>(reason.second)});
  const std::string missing = s.missing == 0 ? std::string()
                                             : "; " + std::to_string(s.missing) + " scored outputs have a column that is not valid or "
                                                   "lacks the second reading, which fails the row";
  const auto judge = [&](const char* name, const Worst& w, double gate, const char* what, const char* oracle) {
    rows.Judge(prefix + name, complete && w.count > 0 && w.value <= gate, ValueOf(w), gate, "<=", "1", oracle,
               std::string(what) + ", largest over the scored outputs of the five fixed angles; " + kFixture + missing, w.where, Since(t0),
               extra);
  };
  judge("front_radius", s.radius, kGateRadius, "tracked radius of the front against the exact radius (z1 + S t) / cos(theta), relative",
        "exact Riemann solution (amps_mhd_reference/gas_riemann.hpp)");
  judge("normal_speed", s.speed, kGateSpeed, "second normal speed of the front against the exact shock speed S, relative",
        "exact Riemann solution (amps_mhd_reference/gas_riemann.hpp)");
  judge("compression", s.compression, kGateCompression,
        "compression of the ideal jump for the far upstream fit, the second normal and its speed against the exact compression 3, "
        "relative; not a measurement of the state behind the front",
        "exact Riemann solution (amps_mhd_reference/gas_riemann.hpp)");

  // ---- diagnostics (no vote) -------------------------------------------------
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const AngleScore& a = s.at[n];
    const double ratio = a.radius.count > 0
                             ? std::max({a.radius.value / kGateRadius, a.speed.value / kGateSpeed, a.compression.value / kGateCompression})
                             : kNaN;
    rows.Diagnostic(first + "angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), ratio, "gate",
                    std::string("largest of the three judged differences at this fixed angle, each over its limit, with the first reading "
                                "beside it; ") + run.name,
                    Since(t0),
                    {{"front_radius", ValueOf(a.radius)}, {"normal_speed", ValueOf(a.speed)}, {"compression", ValueOf(a.compression)},
                     {"first_reading_normal_speed", ValueOf(a.first_speed)}, {"first_reading_compression", ValueOf(a.first_compression)},
                     {"scored_outputs", static_cast<double>(a.scored)}, {"missing_outputs", static_cast<double>(a.missing)},
                     {"first_scored_s", a.first_scored <= kOutputs ? a.first_scored * kStride_s : kNaN},
                     {"required_cells", a.required_cells}});
  }
  rows.Diagnostic(first + "normal_speed", ValueOf(s.first_speed), "1",
                  std::string("first reading: normal speed with the normal over six columns against the exact shock speed, relative, "
                              "over the scored outputs; ") + run.name + "; " + s.first_speed.where, Since(t0));
  rows.Diagnostic(first + "compression", ValueOf(s.first_compression), "1",
                  std::string("first reading: fitted density ratio against the exact compression 3, relative, over the scored outputs; ") +
                      run.name + "; " + s.first_compression.where, Since(t0));
  rows.Diagnostic(first + "normal_direction", ValueOf(s.normal2_deg), "degree",
                  std::string("largest angle between the second normal and the axis, which is the exact normal, over the columns of the "
                              "scored outputs; the first normal is in the additional records; ") + run.name + "; " + s.normal2_deg.where,
                  Since(t0), {{"first_normal", ValueOf(s.normal_deg)}});
  rows.Diagnostic(first + "upstream_state", ValueOf(s.p_far), "1",
                  std::string("largest relative difference of the pressure of the far upstream fit from the gas at rest, over the columns "
                              "of the scored outputs; the quiet-cell fit and the densities are in the additional records; ") + run.name +
                      "; " + s.p_far.where,
                  Since(t0),
                  {{"pressure_quiet_fit", ValueOf(s.p_quiet)}, {"density_far_fit", ValueOf(s.rho_far)}, {"density_quiet_fit", ValueOf(s.rho_quiet)}});

  // The density behind the front, cell by cell, at the last output.  Cell 1
  // is the cell below the one that holds the exact front radius of the column.
  const std::vector<double>& r = run.grid.r_face_m;
  const std::size_t nt = run.grid.ntheta();
  const double t_last = kOutputs * kStride_s;
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const Analysis::AngleStencil stencil = Take(Analysis::FixedAngleStencil(run.grid, kAnglesDeg[n] * kPi / 180.0), "angle stencil");
    const std::size_t j = stencil.j_low;
    const double theta = Analysis::CapCentreAngle(run.grid, j);
    const double exact_radius = (kSlabHalfWidth_m + e.shock_speed * t_last) / std::cos(theta);
    const auto above = std::upper_bound(r.begin(), r.end(), exact_radius);
    Extra cells;
    double largest = kNaN;
    if (above != r.begin() && above != r.end()) {
      const long row = static_cast<long>(above - r.begin()) - 1;
      for (int c = 1; c <= kBehindCells; ++c) {
        const long i = row - c;
        if (i < 0) break;
        const double d = run.rho_last[static_cast<std::size_t>(i) * nt + j] / e.rho_shocked - 1.0;
        char name[16];
        std::snprintf(name, sizeof name, "cell_%02d", c);
        cells.push_back({name, d});
        if (c >= kBehindFirstCounted && !(std::fabs(d) <= largest)) largest = std::fabs(d);
      }
    }
    rows.Diagnostic(first + "density_behind.angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), largest, "1",
                    "density over the exact density behind the shock, less one, in the " + std::to_string(kBehindCells) +
                        " cells below the cell that holds the exact front, in column " + std::to_string(j) + " at " + Fmt6(t_last) +
                        " s; the value is the largest magnitude from cell " + std::to_string(kBehindFirstCounted) +
                        " on, the cells are in the additional records; " + run.name,
                    Since(t0), cells);
  }
  rows.Diagnostic(first + "run", static_cast<double>(run.counters.steps), "steps",
                  std::string("accepted steps of the run; rejected attempts, substitutes of the face solver and the wall time are in the "
                              "additional records; ") + run.name,
                  Since(t0),
                  {{"rejected_attempts", static_cast<double>(run.counters.halvings)},
                   {"face_fallbacks", static_cast<double>(run.counters.face_fallbacks)}, {"wall_s", run.wall_s}});
}

// incline.order.<quantity>: the largest difference on 512x128 over that on
// 1,024x256.  A value of 2 is first order in the cell width.
void OrderRows(Rows& rows, const Scores& coarse, const Scores& fine, std::chrono::steady_clock::time_point t0) {
  struct Item {
    const char* name;
    Worst Scores::*record;
  };
  static const Item kItems[] = {{"front_radius", &Scores::radius}, {"normal_speed", &Scores::speed}, {"compression", &Scores::compression}};
  for (const Item& item : kItems) {
    const double a = ValueOf(coarse.*(item.record)), b = ValueOf(fine.*(item.record));
    rows.Diagnostic(std::string("incline.order.") + item.name, b > 0.0 ? a / b : kNaN, "1",
                    "largest difference of this quantity on 512x128 over that on 1,024x256, each over its own scored outputs", Since(t0),
                    {{"on_512x128", a}, {"on_1024x256", b}});
  }
}

// Development: prints the oracle and the scored intervals of both meshes.
// No solver is created and no row is written.  Returns the exit status.
int Construction(const std::string& examples) {
  try {
    const Exact e = MakeExact();
    std::cout << "[construction] a0 " << Fmt17(e.a0) << " m/s; p*/p0 " << Fmt17(e.p_star / kAmbientPressure_Pa) << "; u*/a0 "
              << Fmt17(e.u_star / e.a0) << "; S/a0 " << Fmt17(e.shock_speed / e.a0) << "; compression "
              << Fmt17(e.rho_shocked / kAmbientDensity_kg_m3) << "; expanded slab gas over rho0 "
              << Fmt17(e.rho_expanded / kAmbientDensity_kg_m3) << "; tail of the rarefaction over a0 " << Fmt17(e.tail / e.a0)
              << "; the rarefaction reaches the plane at " << Fmt17(e.end_s) << " s; last output " << Fmt6(kOutputs * kStride_s) << " s\n";
    for (const MeshSize& size : kMeshes) {
      const Setup s = MakeSetup(examples, size);
      std::cout << "[construction] " << size.name << ": dln r " << Fmt17(s.dlnr) << ", dtheta " << Fmt17(s.dtheta)
                << " rad; separation of shock and contact at the last output " << Fmt6(SeparationCells(e, s, kOutputs * kStride_s))
                << " cells\n";
      for (const double degrees : kAnglesDeg) {
        const double angle = degrees * kPi / 180.0;
        const int first = FirstScored(e, s, angle);
        std::cout << "[construction]   " << Fmt6(degrees) << " degrees: needs " << Fmt6(RequiredCells(s, angle)) << " cells; ";
        if (first > kOutputs)
          std::cout << "no scored output\n";
        else
          std::cout << "scored outputs " << first << " to " << kOutputs << " (" << Fmt6(first * kStride_s) << " s to "
                    << Fmt6(kOutputs * kStride_s) << " s), " << kOutputs - first + 1 << " outputs; exact front radius "
                    << Fmt6((kSlabHalfWidth_m + e.shock_speed * first * kStride_s) / std::cos(angle) / kSolarRadius_m) << " to "
                    << Fmt6((kSlabHalfWidth_m + e.shock_speed * kOutputs * kStride_s) / std::cos(angle) / kSolarRadius_m)
                    << " solar radii\n";
      }
    }
  } catch (const std::exception& ex) {
    std::cerr << "[construction] " << ex.what() << '\n';
    return 2;
  }
  return 3;
}

std::vector<std::string> RowNames(const MeshSize& size) {
  const std::string prefix = std::string("incline.") + size.name + ".";
  return {prefix + "front_radius", prefix + "normal_speed", prefix + "compression"};
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "examples", "construction-only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const char* usage =
      "usage: amhd-test-solar-incline --group-dir DIR --group solar --test-name NAME --examples DIR [--construction-only 1]\n";
  if (a.get("examples").empty() || (a.has("construction-only") && a.get("construction-only") != "1")) {
    std::cerr << usage;
    return 2;
  }
  if (a.has("construction-only")) return Construction(a.get("examples"));
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "incline"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  const auto t0 = std::chrono::steady_clock::now();
  const std::string scratch = ctx.value().group_dir() + "/incline";

  // One family per mesh, so that a run that cannot be made leaves the rows
  // of the other mesh as they are.
  std::array<std::unique_ptr<Scores>, kMeshes.size()> scores;
  for (std::size_t n = 0; n < kMeshes.size(); ++n) {
    RunFamily(rows, RowNames(kMeshes[n]), [&] {
      const Exact e = MakeExact();
      const Run run = MakeRun(e, a.get("examples"), kMeshes[n], scratch);
      auto s = std::make_unique<Scores>(Score(e, run));
      std::cerr << "[incline] " << run.name << ": " << run.counters.steps << " steps, " << Fmt6(run.wall_s) << " s; scored " << s->scored
                << ", missing " << s->missing << "; front radius " << Fmt6(ValueOf(s->radius)) << ", normal speed " << Fmt6(ValueOf(s->speed))
                << ", compression " << Fmt6(ValueOf(s->compression)) << '\n';
      MeshRows(rows, e, run, *s, t0);
      scores[n] = std::move(s);
    });
  }
  if (scores[0] && scores[1]) {
    try {
      OrderRows(rows, *scores[0], *scores[1], t0);
    } catch (const std::exception& ex) {
      std::cerr << "diagnostics incline.order not written: " << ex.what() << '\n';
    }
  }
  return rows.not_pass ? 1 : 0;
}
