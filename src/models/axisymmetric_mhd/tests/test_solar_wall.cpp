// tests/test_solar_wall.cpp -- DECISIONS.md item 44 (item 31, reading ag): a
// known answer FROM THE SOLVER for the second reading of the front, in place
// of the test of item 40, part D (tests/test_solar_incline.cpp, whose six
// rows failed and whose record stays).  STATUS: stage B, EXPERIMENTAL.
//
// THE PROBLEM.  One uniform gas without a magnetic field, gamma = 5/3, fills
// the mesh of the cap campaign (examples/solar-cap-1.in with its nr and
// ntheta replaced: 2.5 to 50 solar radii with logarithmic spacing, from the
// axis to the equator).  It moves toward the equatorial plane at twice its
// sound speed: v_z = -u, z = r cos(theta) being the height above the plane,
// which is v_r = -u cos(theta) and v_theta = +u sin(theta).  The equatorial
// plane is the `reflect` boundary of the campaign, so the gas stops there
// and a plane shock leaves the plane along +z.  A plane normal to the axis
// is axisymmetric, so the exact one-dimensional solution is the exact
// solution on this mesh, and the front crosses the radial column at
// colatitude theta at exactly the angle theta.
//
// THE EXACT SOLUTION (the oracle).  The gas and its mirror image are two
// streams at -u and +u.  The star pressure and the velocity between the two
// shocks come from the exact Riemann solver of the reference package
// (amps_mhd_reference/gas_riemann.hpp, qualified in part 1); with a0 the
// sound speed of the gas ahead they must be 11 p0 and zero to 1e-9.  The
// speed of the front and the density behind it follow by the jump
// conditions and must be W = a0 and 3 rho0 to 1e-9:
//   z > W t     the gas ahead: rho0, p0, v_z = -u = -2 a0
//   z <= W t    gas at rest: 3 rho0, 11 p0
// Shock Mach number 3 in the gas ahead, compression 3.  Front in the column
// at colatitude theta: r_s = W t / cos(theta), normal along z, normal speed
// W.  Neither the solver nor the tracker enters the oracle.
//
// THE RUN.  The numerical options are those of the campaign, taken from the
// resolved example deck: the HLLD pair with the shock-front switch
// pressure-jump-1 at the threshold 5, the MC limiter, SSPRK2, the Courant
// number 0.35, five-point quadrature of the start state.  Changed for this
// problem: no gravity, no heating, nothing subtracted, no passive tag; both
// radial boundaries are `exterior` and take the exact solution at the time
// of the stage; the axis and the `reflect` equator stay.  The solver is
// stopped at every multiple of 600 s up to 9,000 s, at 9,420 s, and then
// every 60 s to 11,160 s.  From 9,420 s on every stop is appended to a
// series archive by the recorder that amhd-run uses, with the tracker
// options of the cap run (the half-angle of the second normal,
// Solar::kSecondNormalHalfAngle_rad): 30 cuts, outputs 157 to 186 counted
// every 60 s from the start.  No material boundary is tracked.
// THE SHOCK STARTS AT ONCE AT THE PLANE: there the gas meets its mirror
// image with a jump of 2 u in normal velocity, which is the sudden piston
// seen from the piston.  DECISIONS.md item 19 counts that as a start from a
// jump; the owner set its condition aside for this test and for nothing
// else (item 44).  The problem says so (InitialDataContainJump).  No row
// here judges the state behind the front.
//
// ROWS, on 512x128 and on 1,024x256 (three each):
//   wall.<mesh>.front_radius   tracked radius against W t / cos(theta),
//                              relative; gate 1%
//   wall.<mesh>.normal_speed   second normal speed against W, relative;
//                              gate 2%
//   wall.<mesh>.compression    compression_jump against 3, relative; gate 2%
// Every value is read from tracks/surfaces.tsv of the published archive and
// taken to the fixed angles 0, 15, 35, 45 and 55 degrees by the stencil of
// definition 6 (linear between the two neighbouring columns).
//
// SCORED OUTPUTS: the 24 outputs 160 to 183 (9,600 s to 10,980 s), the same
// on both meshes and at all five angles; fixed in item 44 from the exact
// solution before any run.  Output 183 is the last at which the exact front
// in the column at 55 degrees plus the half-angle of the second normal keeps
//   N = (quiet + gap + fit + margin) + margin + 2 + 1.5 m,
//   m = 1 + (dtheta / dln r) tan(theta),
// radial cells of 512x128 inside the outer boundary.  The first bracket is
// the reach of the tracker's upstream sets beyond the layer (13 cells with
// the widths of definition 9); the second margin is what the indicator adds
// to a layer; 2 cells are slack; 1.5 m is the part of the layer on one side
// of the front.  The program evaluates this rule and stops when it does not
// give 183; it does not derive the scored outputs from it.
//
// A SCORED SAMPLE (one angle at one scored output) has a value when every
// column of its stencil has a row of the front that is valid, carries the
// second reading and holds three finite numbers; otherwise it is missing,
// with the reason.  The three rows of a mesh are FAIL when, at any angle,
// fewer than 18 of the 24 scored outputs have a value (item 44, choice 1).
// Otherwise each row is judged on the samples that have a value: its value
// is the largest difference over them.
//
// DIAGNOSTICS (no vote; item 31, reading ag).  A cell is AHEAD of the front
// when the height of its centroid exceeds W t by at least 6 r_c dtheta, and
// BEHIND when W t exceeds that height by as much (r_c dtheta is the longer
// side of a cell).
//   wall.first.<mesh>.*     the three differences angle by angle; the first
//                           reading (normal speed and fitted compression)
//                           against the exact answer; the direction of both
//                           normals against the axis; the density behind the
//                           front cell by cell at the last output; the run
//                           counters.
//   wall.missing.<mesh>.*   the missing samples of each angle by reason; for
//                           a folded ridge the columns with two layers.
//   wall.upstream.<mesh>.*  the gas ahead of the front against the uniform
//                           flow, in the cells and in the tracker's upstream
//                           fits; compression candidates ahead of the front.
//   wall.start.<mesh>.*     every 600 s: pressure and speed behind the
//                           front, density on the plane, and the place of
//                           the density step against the exact front.
//   wall.order.<quantity>   the value of a row on 512x128 over that on
//                           1,024x256 (family `order`, from the rows that
//                           the two runs wrote into the group).
//
// STATUS RULES.  ERROR: the deck cannot be resolved, the oracle or the rule
// of the scored outputs is not the one stated, the solver refuses a step,
// the archive cannot be written or read, or the table and the tracker's own
// record disagree.  FAIL: a criterion evaluated and not met.  Units: SI;
// angles in radians inside, degrees in row texts; times in seconds from the
// start.
//
//   usage: amhd-test-solar-wall --group-dir DIR --group solar --test-name NAME
//          --examples DIR --only <512x128|1024x256|order|wiring>
//          amhd-test-solar-wall --examples DIR --construction-only 1
// --only 512x128 | 1024x256   one run and the rows of that mesh.
// --only order                no solver: wall.order.* from the rows in DIR.
// --only wiring               (development) the same path on 128x32; every
//                             number is written as a diagnostic under
//                             wall.wiring., no voting row.  On that mesh the
//                             stencils of the tracker do not fit at the
//                             steep angles; its numbers say nothing.
// --construction-only 1       (development) prints the oracle, the rule of
//                             the scored outputs and the geometry of the
//                             scored samples; creates no solver, writes no
//                             row and ends with status 3.
// Exit status: 0 no row other than PASS or DIAGNOSTIC; 1 otherwise; 2 usage
// or an infrastructure failure outside a row; 3 construction only.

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
#include <set>
#include <sstream>
#include <string>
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
#include "support/json_lite.hpp"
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
// The numbers of item 44
// ---------------------------------------------------------------------------
constexpr double kSolarRadius_m = 6.957e8;            // the unit of the deck's radii [m]
constexpr double kInnerRadius_m = 2.5 * kSolarRadius_m;   // r_min of the campaign's mesh [m]
constexpr double kOuterRadius_m = 50.0 * kSolarRadius_m;  // r_max of the campaign's mesh [m]
constexpr double kGamma = 5.0 / 3.0;                  // ratio of specific heats
constexpr double kAheadDensity_kg_m3 = 1.0e-18;       // the gas ahead of the front
constexpr double kAheadPressure_Pa = 1.35e-6;         // its pressure; sound speed 1.5e6 m/s
constexpr double kInflowMach = 2.0;                   // its speed toward the plane over its sound speed
// What the exact solution must be, to kOracleTolerance.
constexpr double kExactPressureRatio = 11.0;          // p* / p0
constexpr double kExactFrontMach = 1.0;               // W / a0
constexpr double kExactCompression = 3.0;             // density behind the front over rho0
constexpr double kOracleTolerance = 1e-9;
// Outputs, counted every kStride_s from the start.
constexpr double kStride_s = 60.0;
constexpr int kFirstArchived = 157;                   // 9,420 s: cut 0 of the archive
constexpr int kFirstScored = 160;                     // 9,600 s
constexpr int kLastScored = 183;                      // 10,980 s
constexpr int kLastArchived = 186;                    // 11,160 s: the end of the run
constexpr int kArchived = kLastArchived - kFirstArchived + 1;  // 30 cuts
constexpr int kScoredOutputs = kLastScored - kFirstScored + 1;  // 24
// Item 44, choice 1: at every angle at least this many of the scored outputs
// must have a value, or the three rows of the mesh are FAIL.
constexpr int kNeededOutputs = 18;
// The rule that fixed the last scored output (header, SCORED OUTPUTS): widths
// of 512x128 and the numbers that are not tracker widths [radial cells].
constexpr int kRuleNr = 512, kRuleNtheta = 128;
constexpr double kRuleSlackCells = 2.0;
constexpr double kRuleLayerSideCells = 1.5;           // per unit of m(theta)
// Stops of the solver before the archive begins, and the times of the
// diagnostics wall.start. [s]: every multiple of kStartStride_s.
constexpr double kStartStride_s = 600.0;
constexpr int kStopsBeforeArchive = 15;               // 600 s to 9,000 s
constexpr int kStartSamples = 18;                     // 600 s to 10,800 s
// Cells ahead of and behind the front, for the diagnostics: the height of the
// centroid differs from W t by at least this many times r_c dtheta.
constexpr double kClearCells = 6.0;
// The meshes.  The third is the development run of `--only wiring`.
struct MeshSize {
  int nr, ntheta;
  const char* name;
};
constexpr std::array<MeshSize, 2> kMeshes = {{{512, 128, "512x128"}, {1024, 256, "1024x256"}}};
constexpr MeshSize kWiringMesh = {128, 32, "128x32"};
constexpr std::array<double, 5> kAnglesDeg = {0.0, 15.0, 35.0, 45.0, 55.0};
// The angles of wall.start.<mesh>.front.angle<A> [degrees].
constexpr std::array<double, 3> kStartAnglesDeg = {0.0, 35.0, 55.0};
// Gates (item 44: those of item 40, part D, which are the numbers of section 16).
constexpr double kGateRadius = 0.01;       // tracked radius, relative
constexpr double kGateSpeed = 0.02;        // second normal speed, relative
constexpr double kGateCompression = 0.02;  // compression_jump, relative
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
double Radians(double degrees) { return degrees * kPi / 180.0; }
double Degrees(double radians) { return radians * 180.0 / kPi; }

// ---------------------------------------------------------------------------
// The exact solution
// ---------------------------------------------------------------------------
struct Exact {
  double a0 = 0.0;            // sound speed of the gas ahead [m/s]
  double u = 0.0;             // its speed toward the plane [m/s]
  double p_star = 0.0;        // pressure behind the front [Pa]
  double u_star = 0.0;        // velocity along z behind the front [m/s]; zero
  double front_speed = 0.0;   // W: speed of the front along +z [m/s]
  double rho_behind = 0.0;    // density behind the front [kg/m^3]
};

// Builds the oracle and checks that it is the one of the header.  The star
// state comes from the reference package; an exception of it passes on.
Exact MakeExact() {
  Exact e;
  e.a0 = std::sqrt(kGamma * kAheadPressure_Pa / kAheadDensity_kg_m3);
  e.u = kInflowMach * e.a0;
  // Along z: the mirror image below the plane moves up at +u (the left
  // state), the gas above the plane moves down at -u (the right state).
  const Reference::GasRiemannStar star =
      Reference::SolveGasRiemannStar(Reference::GasState1D{kAheadDensity_kg_m3, e.u, kAheadPressure_Pa},
                                     Reference::GasState1D{kAheadDensity_kg_m3, -e.u, kAheadPressure_Pa}, kGamma);
  e.p_star = star.p_Pa;
  e.u_star = star.u_m_s;
  // The jump conditions of the shock that runs into the right state (Toro
  // 2009, eqs. 4.57 and 4.59): its speed and the density behind it.
  const double ratio = e.p_star / kAheadPressure_Pa;
  e.front_speed = -e.u + e.a0 * std::sqrt((kGamma + 1.0) / (2.0 * kGamma) * ratio + (kGamma - 1.0) / (2.0 * kGamma));
  e.rho_behind = kAheadDensity_kg_m3 * ((kGamma + 1.0) * ratio + (kGamma - 1.0)) / ((kGamma - 1.0) * ratio + (kGamma + 1.0));
  const auto near = [](double value, double expected) { return std::fabs(value / expected - 1.0) <= kOracleTolerance; };
  Require(near(ratio, kExactPressureRatio) && std::fabs(e.u_star) <= kOracleTolerance * e.a0 &&
              near(e.front_speed / e.a0, kExactFrontMach) && near(e.rho_behind / kAheadDensity_kg_m3, kExactCompression),
          "the exact solution is not the Mach 3 shock of item 44: p*/p0 = " + Fmt17(ratio) + ", u*/a0 = " + Fmt17(e.u_star / e.a0) +
              ", W/a0 = " + Fmt17(e.front_speed / e.a0) + ", compression = " + Fmt17(e.rho_behind / kAheadDensity_kg_m3));
  return e;
}

// The gas at height z [m] above the equatorial plane at time t [s]: density
// [kg/m^3], pressure [Pa] and velocity along z [m/s].  For t <= 0 it is the
// start state, the gas ahead everywhere.
struct Gas {
  double rho = 0.0, p = 0.0, v_z = 0.0;
};
Gas ExactGas(const Exact& e, double z_m, double t_s) {
  if (!(t_s > 0.0) || z_m > e.front_speed * t_s) return Gas{kAheadDensity_kg_m3, kAheadPressure_Pa, -e.u};
  return Gas{e.rho_behind, e.p_star, 0.0};
}

// The problem of the solver: the exact solution as start state and as the
// state beyond both radial boundaries.
class WallShock final : public MeridianProblem {
 public:
  explicit WallShock(const Exact& e) : e_(e) {}
  std::string Name() const override { return "fixture/plane-shock-off-the-reflecting-plane(mach 3, inflow mach 2)"; }
  // The start state is uniform, but the shock starts at once where the gas
  // meets its mirror image at the reflecting plane: a start from a jump by
  // DECISIONS.md item 19 (the sudden piston), set aside for this test alone
  // by item 44.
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
  // What this problem changes.
  o.inner = MeridianBoundary::exterior;  // the exact solution beyond r_min
  o.outer = MeridianBoundary::exterior;  // and beyond r_max
  o.gm_m3_s2 = 0.0;                      // no gravity
  o.heating = false;                     // no heating
  o.subtract_equilibrium = false;        // nothing is subtracted
  o.transport = MeridianTransport::full;
  o.tags = 0;                            // one gas: no passive tag
  o.sector_cells = 0;
  Setup s{Take(Solar::MakeCapMesh(deck), "cap mesh"), o, 0.0, 0.0};
  const std::vector<double>& r = s.mesh.r_face_m();
  const std::vector<double>& theta = s.mesh.theta_face_rad();
  Require(static_cast<int>(r.size()) == size.nr + 1 && static_cast<int>(theta.size()) == size.ntheta + 1, "the cap mesh has another size");
  Require(std::fabs(r.front() / kInnerRadius_m - 1.0) <= 1e-12 && std::fabs(r.back() / kOuterRadius_m - 1.0) <= 1e-12 &&
              theta.front() == 0.0 && std::fabs(theta.back() / (0.5 * kPi) - 1.0) <= 1e-12,
          "the cap mesh does not reach from 2.5 to 50 solar radii and from the axis to the equator");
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
// The rule of the scored outputs (header, SCORED OUTPUTS); item 44
// ---------------------------------------------------------------------------
// Widths of 512x128 on the domain of the campaign [1, rad].
double RuleDlnr() { return std::log(kOuterRadius_m / kInnerRadius_m) / kRuleNr; }
double RuleDtheta() { return 0.5 * kPi / kRuleNtheta; }
// Radial cells that a layer one cell thick, normal to a front inclined by
// theta [rad], covers along the column.  The ratio of the widths is the same
// on every mesh of the campaign.
double LayerCells(double theta_rad) { return 1.0 + RuleDtheta() / RuleDlnr() * std::tan(theta_rad); }
// Radial cells of 512x128 that the tracker needs between the exact front and
// a radial boundary in the column at theta [rad].
double RuleCells(double theta_rad) {
  const Analysis::TrackerOptions t;  // the widths of definition 9, as the recorder uses them
  const double margin = 0.5 * t.detection_width;
  const double reach = t.quiet_cells + t.gap_cells + t.fit_cells + margin;
  return reach + margin + kRuleSlackCells + kRuleLayerSideCells * LayerCells(theta_rad);
}
// The steepest column whose radius enters a scored number [rad]: the last
// fixed angle plus the half-angle of the second normal.
double RuleEdge() { return Radians(kAnglesDeg.back()) + Solar::kSecondNormalHalfAngle_rad; }
// The largest height of the front [m] at which the column at RuleEdge still
// has RuleCells cells of 512x128 inside the outer boundary.
double RuleHeight() { return kOuterRadius_m * std::cos(RuleEdge()) * std::exp(-RuleCells(RuleEdge()) * RuleDlnr()); }
// The last output that the rule allows.
int RuleLastOutput(const Exact& e) { return static_cast<int>(std::floor(RuleHeight() / e.front_speed / kStride_s + 1e-12)); }
// The constants of this program are those of item 44, or the test stops.
void CheckRule(const Exact& e) {
  const int last = RuleLastOutput(e);
  Require(last == kLastScored && kScoredOutputs == 24 && kFirstArchived == kFirstScored - 3 && kLastArchived == kLastScored + 3,
          "the rule of item 44 gives output " + std::to_string(last) + " as the last scored one, not " + std::to_string(kLastScored));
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

// wall.start.: the state of the solver at one multiple of kStartStride_s.
struct StartSample {
  double t_s = 0.0;
  long behind = 0;                              // cells behind the front
  double p_high = kNaN, p_low = kNaN;           // largest and smallest p / p* - 1 over them
  double speed = kNaN;                          // largest |v| / a0 over them
  long plane = 0;                               // of them, cells of the angular row on the plane
  double plane_high = kNaN, plane_low = kNaN;   // largest and smallest rho / rho_behind - 1 over those
  // Per angle of kStartAnglesDeg: the density step less the exact front in
  // radial cells, and as a fraction of the radius over dtheta tan(theta).
  std::array<double, kStartAnglesDeg.size()> offset_cells{{kNaN, kNaN, kNaN}}, offset_launch{{kNaN, kNaN, kNaN}};
};

struct Run {
  std::string name;
  Setup setup;
  CapGrid grid;
  std::vector<Analysis::TrackedCut> tracked;      // the tracker's own record, [cut]
  std::vector<std::vector<FrontRow>> front;       // from the published table, [cut][column]
  std::vector<double> rho_last;                   // cell densities of the last output [kg/m^3], k = i * Ntheta + j
  std::vector<StartSample> start;                 // wall.start., in order of time
  std::array<std::size_t, kStartAnglesDeg.size()> start_column{{0, 0, 0}};  // their columns
  Worst ahead_density, ahead_pressure, ahead_velocity;  // the cells ahead at the scored outputs
  long ahead_cells = 0;                           // cells that entered them, summed over the scored outputs
  MeridianCounters counters;
  double wall_s = 0.0;
};

// True when the centroid of cell (i, j) lies ahead of (side = +1) or behind
// (side = -1) the exact front at time t by the margin of the header.
bool Clear(const Exact& e, const Setup& s, int i, int j, double t_s, int side) {
  const double r = s.mesh.centroid_r_m(i);
  const double height = r * std::cos(s.mesh.centroid_theta_rad(j));
  return side * (height - e.front_speed * t_s) >= kClearCells * r * s.dtheta;
}

// The column whose centroid angle is nearest `theta_rad`.
std::size_t NearestColumn(const MeridianMesh& mesh, double theta_rad) {
  std::size_t best = 0;
  for (int j = 1; j < mesh.ntheta(); ++j)
    if (std::fabs(mesh.centroid_theta_rad(j) - theta_rad) < std::fabs(mesh.centroid_theta_rad(static_cast<int>(best)) - theta_rad))
      best = static_cast<std::size_t>(j);
  return best;
}

// wall.start. of the accepted state of `solver`.
StartSample TakeStart(const Exact& e, const Run& run, const MeridianSolver& solver) {
  const Setup& s = run.setup;
  const MeridianMesh& mesh = s.mesh;
  const MeridianPrimitives w = Take(solver.Primitives(), "primitives for wall.start");
  StartSample out;
  out.t_s = solver.solution().time_s;
  const int nr = mesh.nr(), nt = mesh.ntheta();
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nt; ++j) {
      if (!Clear(e, s, i, j, out.t_s, -1)) continue;
      const std::size_t c = mesh.cell(i, j);
      const double v_phi = w.omega[c] * mesh.mean_lever_arm_m(i, j);
      const double dp = w.p[c] / e.p_star - 1.0;
      const double speed = std::sqrt(w.v_r[c] * w.v_r[c] + w.v_theta[c] * w.v_theta[c] + v_phi * v_phi) / e.a0;
      if (out.behind == 0 || dp > out.p_high) out.p_high = dp;
      if (out.behind == 0 || dp < out.p_low) out.p_low = dp;
      if (out.behind == 0 || speed > out.speed) out.speed = speed;
      ++out.behind;
      if (j == nt - 1) {
        const double d = w.rho[c] / e.rho_behind - 1.0;
        if (out.plane == 0 || d > out.plane_high) out.plane_high = d;
        if (out.plane == 0 || d < out.plane_low) out.plane_low = d;
        ++out.plane;
      }
    }
  }
  // The density step against the exact front.
  const double half = 2.0 * kAheadDensity_kg_m3;  // between rho0 and 3 rho0
  for (std::size_t n = 0; n < kStartAnglesDeg.size(); ++n) {
    const int j = static_cast<int>(run.start_column[n]);
    const double theta = mesh.centroid_theta_rad(j);
    const double exact_radius = e.front_speed * out.t_s / std::cos(theta);
    if (!(exact_radius > mesh.centroid_r_m(0) && exact_radius < mesh.centroid_r_m(nr - 1))) continue;  // not inside the mesh
    for (int i = nr - 2; i >= 0; --i) {
      const double inner = w.rho[mesh.cell(i, j)], outer = w.rho[mesh.cell(i + 1, j)];
      if (!(inner >= half && outer < half)) continue;
      const double r0 = mesh.centroid_r_m(i), r1 = mesh.centroid_r_m(i + 1);
      const double radius = r0 + (half - inner) / (outer - inner) * (r1 - r0);
      out.offset_cells[n] = std::log(radius / exact_radius) / s.dlnr;
      if (kStartAnglesDeg[n] > 0.0) out.offset_launch[n] = (radius / exact_radius - 1.0) / (s.dtheta * std::tan(theta));
      break;
    }
  }
  return out;
}

// wall.upstream.: the cells ahead of the front at a scored output against the
// uniform flow.
void TakeAhead(const Exact& e, Run* run, const MeridianSolver& solver, int output) {
  const Setup& s = run->setup;
  const MeridianMesh& mesh = s.mesh;
  const MeridianPrimitives w = Take(solver.Primitives(), "primitives for wall.upstream");
  const double t = solver.solution().time_s;
  const int nr = mesh.nr(), nt = mesh.ntheta();
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nt; ++j) {
      if (!Clear(e, s, i, j, t, +1)) continue;
      const std::size_t c = mesh.cell(i, j);
      const double theta = mesh.centroid_theta_rad(j);
      const auto where = [&run, &mesh, i, j, theta, output] {
        return run->name + ", cell (" + std::to_string(i) + ", " + std::to_string(j) + ") at " +
               Fmt6(mesh.centroid_r_m(i) / kSolarRadius_m) + " solar radii and " + Fmt6(Degrees(theta)) + " degrees, output " +
               std::to_string(output);
      };
      // The uniform flow at the centroid, components along (r, theta).
      const double dv_r = w.v_r[c] + e.u * std::cos(theta), dv_theta = w.v_theta[c] - e.u * std::sin(theta);
      const double v_phi = w.omega[c] * mesh.mean_lever_arm_m(i, j);
      run->ahead_density.Add(std::fabs(w.rho[c] / kAheadDensity_kg_m3 - 1.0), where);
      run->ahead_pressure.Add(std::fabs(w.p[c] / kAheadPressure_Pa - 1.0), where);
      run->ahead_velocity.Add(std::sqrt(dv_r * dv_r + dv_theta * dv_theta + v_phi * v_phi) / e.a0, where);
      ++run->ahead_cells;
    }
  }
}

Run MakeRun(const Exact& e, const std::string& examples, const MeshSize& size, const std::string& scratch) {
  const auto t0 = std::chrono::steady_clock::now();
  // The mesh has no empty state, so the run is made around its setup.
  Run run{size.name, MakeSetup(examples, size), CapGrid(), {}, {}, {}, {}, {{0, 0, 0}}, Worst(), Worst(), Worst(), 0, MeridianCounters(), 0.0};
  run.grid.r_face_m = run.setup.mesh.r_face_m();
  run.grid.theta_face_rad = run.setup.mesh.theta_face_rad();
  for (std::size_t n = 0; n < kStartAnglesDeg.size(); ++n) run.start_column[n] = NearestColumn(run.setup.mesh, Radians(kStartAnglesDeg[n]));
  const auto problem = std::make_shared<WallShock>(e);
  MeridianSolver solver = Take(MeridianSolver::Create(run.setup.mesh, problem, run.setup.options, 0.0), "creating the solver");

  // The archive, written as amhd-run writes that of a cap run, without a tag.
  const std::string directory = scratch + "/" + size.name;
  fs::remove_all(directory);
  fs::create_directories(scratch);
  SeriesRunInfo info;
  info.run_id = std::string("wall-shock:") + size.name;
  info.code_revision = "known-answer-test";
  info.code_tree_digest = std::string(64, '0');
  info.compiler = "not recorded by this test";
  info.frame = "nonrotating-inertial-polar-axis-1";
  info.origin = "controlled";
  info.clock = "model-elapsed-seconds-1";
  info.eos = "ideal-gas-constant-gamma-1";
  info.composition = "unspecified";
  info.capabilities = {"fields", "caches", "regions", "ledger", "tracks"};
  info.capability_mask = 31;
  info.scope = "stage-B:experimental:serial:nonrotating";
  // The second reading of the front, with the half-angle of the cap run.
  info.tracker.surface_fit_half_angle_rad = Solar::kSecondNormalHalfAngle_rad;
  info.config_text = std::string("run_sector_cells=0\nschema=amhd-wall-1\nwall_mesh=") + size.name + "\n";
  MeridianSeriesRecorder recorder = Take(MeridianSeriesRecorder::Create(directory, solver, info), "creating the archive");

  const auto progress = [&](const char* what) {
    std::cerr << "[wall] " << run.name << ": " << what << " at " << Fmt6(solver.solution().time_s) << " s, " << solver.counters().steps
              << " steps, " << Fmt6(Since(t0)) << " s of wall time\n";
  };
  // Before the archive: a stop at every multiple of kStartStride_s.
  for (int k = 1; k <= kStopsBeforeArchive; ++k) {
    Need(solver.AdvanceTo(k * kStartStride_s), "advancing to " + Fmt6(k * kStartStride_s) + " s");
    run.start.push_back(TakeStart(e, run, solver));
    progress("stop");
  }
  // The archive: every output from kFirstArchived to kLastArchived.
  const int outputs_per_start = static_cast<int>(kStartStride_s / kStride_s);
  for (int k = kFirstArchived; k <= kLastArchived; ++k) {
    Need(solver.AdvanceTo(k * kStride_s), "advancing to output " + std::to_string(k));
    Need(recorder.Append(solver), "output " + std::to_string(k));
    if (k >= kFirstScored && k <= kLastScored) TakeAhead(e, &run, solver, k);
    if (k % outputs_per_start == 0 && static_cast<int>(run.start.size()) < kStartSamples) {
      run.start.push_back(TakeStart(e, run, solver));
      progress("output");
    }
  }
  progress("end of the run");
  Require(static_cast<int>(run.start.size()) == kStartSamples, "the run has another number of samples of wall.start than the header says");
  for (int n = 0; n < kStartSamples; ++n)
    Require(run.start[static_cast<std::size_t>(n)].t_s == (n + 1) * kStartStride_s, "a sample of wall.start is not at its multiple of 600 s");
  const std::string identity = Take(recorder.Publish(), "publishing the archive");
  run.tracked = recorder.tracked();
  Require(run.tracked.size() == static_cast<std::size_t>(kArchived), "the tracker has another number of cuts than the archive");
  run.counters = solver.counters();
  run.rho_last = Take(solver.Primitives(), "primitives of the last output").rho;
  Require(run.rho_last.size() == static_cast<std::size_t>(size.nr) * static_cast<std::size_t>(size.ntheta),
          "the primitives have another size than the mesh");

  // The table of the published archive, through the reader.
  const Archive::Series series = Take(Archive::Series::Open(directory, identity, Archive::kSeriesSchema), "opening the archive");
  const Archive::TextPtr text = Take(series.bundle().ReadText("tracks/surfaces.tsv"), "reading tracks/surfaces.tsv");
  const Table table = ParseTable(*text);
  const std::size_t nt = static_cast<std::size_t>(size.ntheta);
  run.front.assign(static_cast<std::size_t>(kArchived), std::vector<FrontRow>(nt));
  for (std::size_t n = 0; n < table.rows.size(); ++n) {
    if (table.At(n, "type") != "shock") continue;
    const long ordinal = TableIndex(table.At(n, "ordinal")), column = TableIndex(table.At(n, "column"));
    Require(ordinal >= 0 && ordinal < kArchived && column >= 0 && static_cast<std::size_t>(column) < nt,
            "a row of tracks/surfaces.tsv names a cut or a column outside the run");
    // Cut `ordinal` of the archive is output kFirstArchived + ordinal.
    Require(std::fabs(TableValue(table.At(n, "t_s")) - (kFirstArchived + ordinal) * kStride_s) <= 1e-9 * kStride_s,
            "a row of tracks/surfaces.tsv has another time than its cut");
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
  long with_value = 0, missing = 0;          // of the kScoredOutputs outputs
  std::map<std::string, long> reasons;       // of the missing ones
  Worst radius, speed, compression;          // the judged differences
  Worst first_speed, first_compression;      // the first reading (no vote)
};
// The columns of one ridge that hold two layers of their own, at one output.
struct Fold {
  int output = 0;
  std::vector<int> columns;
};
struct Scores {
  std::array<AngleScore, kAnglesDeg.size()> at;
  long with_value = 0, missing = 0;
  bool enough = true;                        // every angle has at least kNeededOutputs outputs with a value
  std::string short_angles;                  // the angles that have fewer, for the row text
  Worst radius, speed, compression, first_speed, first_compression;
  Worst normal_deg, normal2_deg;             // direction of the two normals against the axis [degrees]
  // The fitted upstream states against the uniform flow: density and
  // pressure relative, velocity over a0.
  Worst far_density, far_pressure, far_velocity, quiet_density, quiet_pressure, quiet_velocity;
  // Compression candidates whose maximum lies in a cell ahead of the front.
  long candidates_ahead = 0, outputs_with_candidates_ahead = 0, fronts_ahead = 0;
  Worst drop_ahead;                          // their velocity drop over a0
  std::vector<Fold> folds;                   // scored outputs with a folded front point in a stencil column
};

// Angle [degrees] between a unit vector with the components (n_r, n_theta)
// at the colatitude theta and the axis +z, whose components there are
// (cos(theta), -sin(theta)).
double AngleToAxisDeg(double n_r, double n_theta, double theta_rad) {
  const double dot = n_r * std::cos(theta_rad) - n_theta * std::sin(theta_rad);
  return Degrees(std::acos(std::max(-1.0, std::min(1.0, dot))));
}

// The columns of `ridge` that hold two or more layers of their own in `cut`.
// A candidate whose maximum lies inside the layer of a stronger candidate of
// its column has no layer of its own (meridian_tracker.hpp, COMPRESSION).
std::vector<int> DoubledColumns(const Analysis::TrackedCut& cut, int ridge, int ntheta) {
  std::vector<std::vector<const Analysis::CompressionCandidate*>> by_column(static_cast<std::size_t>(ntheta));
  for (const Analysis::CompressionCandidate& c : cut.candidates)
    if (c.column >= 0 && c.column < ntheta) by_column[static_cast<std::size_t>(c.column)].push_back(&c);
  std::vector<int> doubled;
  for (int j = 0; j < ntheta; ++j) {
    int layers = 0;
    for (const Analysis::CompressionCandidate* p : by_column[static_cast<std::size_t>(j)]) {
      if (p->ridge != ridge) continue;
      bool own = true;
      for (const Analysis::CompressionCandidate* q : by_column[static_cast<std::size_t>(j)])
        if (q != p && q->peak_indicator_s > p->peak_indicator_s && p->i_peak >= q->i_inner && p->i_peak <= q->i_outer) own = false;
      if (own) ++layers;
    }
    if (layers >= 2) doubled.push_back(j);
  }
  return doubled;
}

Scores Score(const Exact& e, const Run& run) {
  Scores out;
  const MeridianMesh& mesh = run.setup.mesh;
  const int nt = mesh.ntheta();
  // The stencils of the five angles.
  struct Stencil {
    std::size_t columns[2];
    double weights[2];
    int used;
  };
  std::array<Stencil, kAnglesDeg.size()> stencils;
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const Analysis::AngleStencil s = Take(Analysis::FixedAngleStencil(run.grid, Radians(kAnglesDeg[n])), "angle stencil");
    const bool one = s.j_high == s.j_low;
    stencils[n] = Stencil{{s.j_low, s.j_high}, {one ? 1.0 : s.w_low, one ? 0.0 : s.w_high}, one ? 1 : 2};
  }
  for (int k = kFirstScored; k <= kLastScored; ++k) {
    const double t = k * kStride_s;
    const std::size_t cut = static_cast<std::size_t>(k - kFirstArchived);
    const Analysis::TrackedCut& tracked = run.tracked[cut];
    // ---- the samples of the five angles ---------------------------------------
    std::set<int> folded_ridges;
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      const double angle = Radians(kAnglesDeg[n]);
      const Stencil& st = stencils[n];
      AngleScore& a = out.at[n];
      const auto where = [&run, n, k, t] {
        return run.name + ", " + Fmt6(kAnglesDeg[n]) + " degrees, output " + std::to_string(k) + " (" + Fmt6(t) + " s)";
      };
      // Every column of the stencil must be valid and carry the second reading.
      std::string lack;
      for (int c = 0; c < st.used; ++c) {
        const FrontRow& f = run.front[cut][st.columns[c]];
        const Analysis::ShockPoint& p = tracked.front[st.columns[c]];
        if (p.status == Analysis::TrackStatus::folded && p.ridge >= 0) folded_ridges.insert(p.ridge);
        if (p.i_peak >= 0 && Clear(e, run.setup, p.i_peak, p.column, t, +1)) ++out.fronts_ahead;
        if (!lack.empty()) continue;
        if (!f.present) lack = "no_row";
        else if (!f.valid) lack = "not_valid:" + f.reason;
        else if (f.second != "ok") lack = "second_reading:" + f.second;
        else if (!std::isfinite(f.radius_m) || !std::isfinite(f.normal_speed2_m_s) || !std::isfinite(f.compression_jump)) lack = "not_a_number";
      }
      if (!lack.empty()) {
        ++a.missing;
        ++out.missing;
        ++a.reasons[lack];
        continue;
      }
      ++a.with_value;
      ++out.with_value;
      // To the fixed angle, as definition 6 takes a number of a column there.
      double radius = 0.0, speed = 0.0, compression = 0.0, first_speed = 0.0, first_compression = 0.0;
      for (int c = 0; c < st.used; ++c) {
        const FrontRow& f = run.front[cut][st.columns[c]];
        const Analysis::ShockPoint& p = tracked.front[st.columns[c]];
        radius += st.weights[c] * f.radius_m;
        speed += st.weights[c] * f.normal_speed2_m_s;
        compression += st.weights[c] * f.compression_jump;
        first_speed += st.weights[c] * p.normal_speed_m_s;
        first_compression += st.weights[c] * p.compression;
        // Per column: the normals and the fitted upstream states against the
        // uniform flow at the centroid angle of the column.
        out.normal_deg.Add(AngleToAxisDeg(p.normal_r, p.normal_theta, p.theta_rad), where);
        out.normal2_deg.Add(AngleToAxisDeg(p.normal2_r, p.normal2_theta, p.theta_rad), where);
        const double v0_r = -e.u * std::cos(p.theta_rad), v0_theta = e.u * std::sin(p.theta_rad);
        const auto velocity = [&](const std::array<double, Analysis::kTrackComponents>& state) {
          const double dr = state[Analysis::kTrackVr] - v0_r, dt = state[Analysis::kTrackVtheta] - v0_theta, dp = state[Analysis::kTrackVphi];
          return std::sqrt(dr * dr + dt * dt + dp * dp) / e.a0;
        };
        out.far_density.Add(std::fabs(p.upstream_far[Analysis::kTrackRho] / kAheadDensity_kg_m3 - 1.0), where);
        out.far_pressure.Add(std::fabs(p.upstream_far[Analysis::kTrackP] / kAheadPressure_Pa - 1.0), where);
        out.far_velocity.Add(velocity(p.upstream_far), where);
        out.quiet_density.Add(std::fabs(p.upstream[Analysis::kTrackRho] / kAheadDensity_kg_m3 - 1.0), where);
        out.quiet_pressure.Add(std::fabs(p.upstream[Analysis::kTrackP] / kAheadPressure_Pa - 1.0), where);
        out.quiet_velocity.Add(velocity(p.upstream), where);
      }
      const double exact_radius = e.front_speed * t / std::cos(angle);
      const double d_radius = std::fabs(radius / exact_radius - 1.0);
      const double d_speed = std::fabs(speed / e.front_speed - 1.0);
      const double d_compression = std::fabs(compression / kExactCompression - 1.0);
      const double d_first_speed = std::fabs(first_speed / e.front_speed - 1.0);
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
    // ---- a folded ridge in a stencil column: its columns with two layers ------
    if (!folded_ridges.empty()) {
      Fold fold;
      fold.output = k;
      for (const int ridge : folded_ridges) {
        const std::vector<int> doubled = DoubledColumns(tracked, ridge, nt);
        fold.columns.insert(fold.columns.end(), doubled.begin(), doubled.end());
      }
      std::sort(fold.columns.begin(), fold.columns.end());
      out.folds.push_back(fold);
    }
    // ---- compression candidates ahead of the front ----------------------------
    long ahead = 0;
    for (const Analysis::CompressionCandidate& c : tracked.candidates) {
      if (!Clear(e, run.setup, c.i_peak, c.column, t, +1)) continue;
      ++ahead;
      out.drop_ahead.Add(c.velocity_drop_m_s / e.a0, [&run, &mesh, c, k] {
        return run.name + ", column " + std::to_string(c.column) + " (" + Fmt6(Degrees(mesh.centroid_theta_rad(c.column))) +
               " degrees), cell " + std::to_string(c.i_peak) + ", output " + std::to_string(k);
      });
    }
    out.candidates_ahead += ahead;
    if (ahead > 0) ++out.outputs_with_candidates_ahead;
  }
  // Item 44, choice 1.
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    Require(out.at[n].with_value + out.at[n].missing == kScoredOutputs, "an angle has another number of scored outputs than 24");
    if (out.at[n].with_value >= kNeededOutputs) continue;
    out.enough = false;
    out.short_angles += (out.short_angles.empty() ? "" : ", ") + Fmt6(kAnglesDeg[n]) + " degrees (" + std::to_string(out.at[n].with_value) + ")";
  }
  return out;
}

// The value of a largest difference, NaN where nothing entered it.
double ValueOf(const Worst& w) { return w.count > 0 ? w.value : kNaN; }

const char* const kFixture =
    "plane gas shock of Mach 3 that leaves the reflecting equatorial plane (DECISIONS.md item 44; item 31, reading ag): one uniform gas, "
    "gamma 5/3, no field, moving toward the plane at twice its sound speed, on the mesh and with the method of the campaign, exact "
    "solution beyond both radial boundaries; scored at the outputs 160 to 183 (9,600 s to 10,980 s) and at the fixed angles 0, 15, 35, "
    "45 and 55 degrees; the shock starts at once at the plane (a start from a jump by DECISIONS.md item 19, whose condition item 44 "
    "sets aside for this test alone) and no row judges the state behind the front";

// Names of the rows of one run.  The run of `--only wiring` writes
// diagnostics alone, under wall.wiring.
struct Names {
  bool wiring = false;
  std::string mesh;
  std::string Row(const char* quantity) const { return std::string(wiring ? "wall.wiring." : "wall.") + mesh + "." + quantity; }
  std::string Diagnostic(const char* kind) const { return std::string(wiring ? "wall.wiring." : "wall.") + kind + "." + mesh + "."; }
};

// The three voting rows and the diagnostics of one mesh.
void MeshRows(Rows& rows, const Names& names, const Exact& e, const Run& run, const Scores& s, std::chrono::steady_clock::time_point t0) {
  const std::string first = names.Diagnostic("first"), missing_prefix = names.Diagnostic("missing");
  const std::string upstream = names.Diagnostic("upstream"), start = names.Diagnostic("start");
  Extra counts = {{"samples_with_value", static_cast<double>(s.with_value)}, {"missing_samples", static_cast<double>(s.missing)},
                  {"needed_outputs_per_angle", static_cast<double>(kNeededOutputs)}};
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
    counts.push_back({"outputs_with_value.angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), static_cast<double>(s.at[n].with_value)});
  const std::string rule = "; at each angle at least " + std::to_string(kNeededOutputs) + " of the " + std::to_string(kScoredOutputs) +
                           " scored outputs must have all three numbers" +
                           (s.enough ? std::string() : ", and fewer have them at " + s.short_angles + ", which fails the row");
  const auto judge = [&](const char* name, const Worst& w, double gate, const char* what) {
    const std::string reason = std::string(what) + ", largest over the scored samples that have all three numbers; " + kFixture + rule;
    if (names.wiring) {
      rows.Diagnostic(names.Row(name), ValueOf(w), "1", "WIRING RUN ON 128x32, NOT A ROW: " + reason + "; " + w.where, Since(t0), counts);
      return;
    }
    rows.Judge(names.Row(name), s.enough && w.count > 0 && w.value <= gate, ValueOf(w), gate, "<=", "1",
               "exact Riemann solution (amps_mhd_reference/gas_riemann.hpp)", reason, w.where, Since(t0), counts);
  };
  judge("front_radius", s.radius, kGateRadius, "tracked radius of the front against the exact radius W t / cos(theta), relative");
  judge("normal_speed", s.speed, kGateSpeed, "second normal speed of the front against the exact speed W of the front, relative");
  judge("compression", s.compression, kGateCompression,
        "compression of the ideal jump for the far upstream fit, the second normal and its speed against the exact compression 3, "
        "relative; not a measurement of the state behind the front");

  // ---- wall.first. ----------------------------------------------------------------
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const AngleScore& a = s.at[n];
    const std::string angle = "angle" + std::to_string(static_cast<int>(kAnglesDeg[n]));
    const double ratio = a.radius.count > 0
                             ? std::max({a.radius.value / kGateRadius, a.speed.value / kGateSpeed, a.compression.value / kGateCompression})
                             : kNaN;
    rows.Diagnostic(first + angle, ratio, "gate",
                    std::string("largest of the three judged differences at this fixed angle, each over its limit, with the first reading "
                                "beside it; ") + run.name,
                    Since(t0),
                    {{"front_radius", ValueOf(a.radius)}, {"normal_speed", ValueOf(a.speed)}, {"compression", ValueOf(a.compression)},
                     {"first_reading_normal_speed", ValueOf(a.first_speed)}, {"first_reading_compression", ValueOf(a.first_compression)},
                     {"outputs_with_value", static_cast<double>(a.with_value)}, {"missing_outputs", static_cast<double>(a.missing)}});
    // wall.missing.<mesh>.angle<A>: the missing outputs of the angle by reason.
    Extra reasons;
    for (const auto& reason : a.reasons) reasons.push_back({"missing." + reason.first, static_cast<double>(reason.second)});
    rows.Diagnostic(missing_prefix + angle, static_cast<double>(a.missing), "outputs",
                    "scored outputs of this fixed angle, of " + std::to_string(kScoredOutputs) +
                        ", at which a column of the stencil is not valid or lacks the second reading; by reason in the additional "
                        "records; " + run.name,
                    Since(t0), reasons);
  }
  rows.Diagnostic(first + "normal_speed", ValueOf(s.first_speed), "1",
                  std::string("first reading: normal speed with the normal over six columns against the exact speed of the front, "
                              "relative, over the scored samples that have a value; ") + run.name + "; " + s.first_speed.where, Since(t0));
  rows.Diagnostic(first + "compression", ValueOf(s.first_compression), "1",
                  std::string("first reading: fitted density ratio against the exact compression 3, relative, over the scored samples "
                              "that have a value; ") + run.name + "; " + s.first_compression.where, Since(t0));
  rows.Diagnostic(first + "normal_direction", ValueOf(s.normal2_deg), "degree",
                  std::string("largest angle between the second normal and the axis, which is the exact normal, over the columns of the "
                              "scored samples that have a value; the first normal is in the additional records; ") + run.name + "; " +
                      s.normal2_deg.where,
                  Since(t0), {{"first_normal", ValueOf(s.normal_deg)}});

  // The density behind the front, cell by cell, at the last output.  Cell 1
  // is the cell below the one that holds the exact front radius of the column.
  const std::vector<double>& r = run.grid.r_face_m;
  const std::size_t nt = run.grid.ntheta();
  const double t_last = kLastArchived * kStride_s;
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
    const Analysis::AngleStencil stencil = Take(Analysis::FixedAngleStencil(run.grid, Radians(kAnglesDeg[n])), "angle stencil");
    const std::size_t j = stencil.j_low;
    const double theta = Analysis::CapCentreAngle(run.grid, j);
    const double exact_radius = e.front_speed * t_last / std::cos(theta);
    const auto above = std::upper_bound(r.begin(), r.end(), exact_radius);
    Extra cells;
    double largest = kNaN;
    if (above != r.begin() && above != r.end()) {
      const long row = static_cast<long>(above - r.begin()) - 1;
      for (int c = 1; c <= kBehindCells; ++c) {
        const long i = row - c;
        if (i < 0) break;
        const double d = run.rho_last[static_cast<std::size_t>(i) * nt + j] / e.rho_behind - 1.0;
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
                  std::string("accepted steps of the run; rejected attempts, substitutes of the face solver, faces of the shock-front "
                              "switch and the wall time are in the additional records; ") + run.name,
                  Since(t0),
                  {{"rejected_attempts", static_cast<double>(run.counters.halvings)},
                   {"face_fallbacks", static_cast<double>(run.counters.face_fallbacks)},
                   {"shock_faces", static_cast<double>(run.counters.shock_faces)}, {"wall_s", run.wall_s}});

  // ---- wall.missing.<mesh>.folded ----------------------------------------------
  {
    Extra extra;
    for (const Fold& fold : s.folds) {
      const std::string output = "output" + std::to_string(fold.output);
      extra.push_back({output + ".columns_with_two_layers", static_cast<double>(fold.columns.size())});
      for (const int j : fold.columns)
        extra.push_back({output + ".column" + std::to_string(j) + "_deg", Degrees(run.setup.mesh.centroid_theta_rad(j))});
    }
    rows.Diagnostic(missing_prefix + "folded", static_cast<double>(s.folds.size()), "outputs",
                    "scored outputs, of " + std::to_string(kScoredOutputs) +
                        ", at which a column of a stencil holds a front point with the status folded; for each of them the columns "
                        "of that ridge with two layers of their own and their colatitude are in the additional records; " + run.name,
                    Since(t0), extra);
  }

  // ---- wall.upstream. ------------------------------------------------------------
  const std::string ahead = "over the cells whose centroid lies at least " + Fmt6(kClearCells) +
                            " times r dtheta above the exact front, at the scored outputs; " + run.name + "; ";
  rows.Diagnostic(upstream + "density", ValueOf(run.ahead_density), "1",
                  "largest relative difference of the density of the gas ahead of the front from that of the uniform flow, " + ahead +
                      run.ahead_density.where,
                  Since(t0), {{"cells_summed_over_outputs", static_cast<double>(run.ahead_cells)}});
  rows.Diagnostic(upstream + "pressure", ValueOf(run.ahead_pressure), "1",
                  "largest relative difference of the pressure of the gas ahead of the front from that of the uniform flow, " + ahead +
                      run.ahead_pressure.where,
                  Since(t0), {{"cells_summed_over_outputs", static_cast<double>(run.ahead_cells)}});
  rows.Diagnostic(upstream + "velocity", ValueOf(run.ahead_velocity), "a0",
                  "largest difference of the velocity of the gas ahead of the front from that of the uniform flow at the centroid of "
                  "the cell, over the sound speed of the gas ahead, " + ahead + run.ahead_velocity.where,
                  Since(t0), {{"cells_summed_over_outputs", static_cast<double>(run.ahead_cells)}});
  rows.Diagnostic(upstream + "far_fit", ValueOf(s.far_pressure), "1",
                  std::string("largest relative difference of the pressure of the tracker's far upstream fit from that of the uniform "
                              "flow, over the columns of the scored samples that have a value; density (relative) and velocity (over "
                              "the sound speed ahead) of that fit and the three of the quiet-cell fit are in the additional records; ") +
                      run.name + "; " + s.far_pressure.where,
                  Since(t0),
                  {{"density_far_fit", ValueOf(s.far_density)}, {"velocity_far_fit", ValueOf(s.far_velocity)},
                   {"pressure_quiet_fit", ValueOf(s.quiet_pressure)}, {"density_quiet_fit", ValueOf(s.quiet_density)},
                   {"velocity_quiet_fit", ValueOf(s.quiet_velocity)}});
  rows.Diagnostic(upstream + "candidates", static_cast<double>(s.candidates_ahead), "candidates",
                  std::string("compression candidates of the tracker whose maximum lies in a cell at least ") + Fmt6(kClearCells) +
                      " times r dtheta above the exact front, summed over the scored outputs; the largest velocity drop among them "
                      "over the sound speed ahead, the scored outputs that have one, and the stencil columns whose front point is "
                      "one are in the additional records; " + run.name + (s.drop_ahead.count > 0 ? "; " + s.drop_ahead.where : std::string()),
                  Since(t0),
                  {{"largest_velocity_drop", ValueOf(s.drop_ahead)},
                   {"scored_outputs_with_one", static_cast<double>(s.outputs_with_candidates_ahead)},
                   {"stencil_columns_whose_front_is_one", static_cast<double>(s.fronts_ahead)}});

  // ---- wall.start. ---------------------------------------------------------------
  const auto key = [](const StartSample& sample, const char* what) { return "t" + std::to_string(std::lround(sample.t_s)) + "." + what; };
  const std::string behind = "over the cells whose centroid lies at least " + Fmt6(kClearCells) +
                             " times r dtheta below the exact front, at every multiple of 600 s from 600 s to 10,800 s; the value is "
                             "the largest magnitude over those times, the times are in the additional records; " + run.name;
  {
    Extra extra;
    double largest = kNaN;
    for (const StartSample& sample : run.start) {
      extra.push_back({key(sample, "high"), sample.p_high});
      extra.push_back({key(sample, "low"), sample.p_low});
      extra.push_back({key(sample, "cells"), static_cast<double>(sample.behind)});
      for (const double v : {sample.p_high, sample.p_low})
        if (std::isfinite(v) && !(std::fabs(v) <= largest)) largest = std::fabs(v);
    }
    rows.Diagnostic(start + "pressure_behind", largest, "1",
                    "pressure behind the front over the exact pressure there, less one: the largest and the smallest " + behind, Since(t0),
                    extra);
  }
  {
    Extra extra;
    double largest = kNaN;
    for (const StartSample& sample : run.start) {
      extra.push_back({key(sample, "speed"), sample.speed});
      if (std::isfinite(sample.speed) && !(sample.speed <= largest)) largest = sample.speed;
    }
    rows.Diagnostic(start + "speed_behind", largest, "a0",
                    "speed of the gas behind the front, which is at rest in the exact solution, over the sound speed of the gas ahead: "
                    "the largest " + behind,
                    Since(t0), extra);
  }
  {
    Extra extra;
    double largest = kNaN;
    for (const StartSample& sample : run.start) {
      extra.push_back({key(sample, "high"), sample.plane_high});
      extra.push_back({key(sample, "low"), sample.plane_low});
      extra.push_back({key(sample, "cells"), static_cast<double>(sample.plane)});
      for (const double v : {sample.plane_high, sample.plane_low})
        if (std::isfinite(v) && !(std::fabs(v) <= largest)) largest = std::fabs(v);
    }
    rows.Diagnostic(start + "plane_density", largest, "1",
                    "density in the row of cells on the equatorial plane over the exact density behind the front, less one: the largest "
                    "and the smallest " + behind,
                    Since(t0), extra);
  }
  for (std::size_t n = 0; n < kStartAnglesDeg.size(); ++n) {
    Extra extra;
    for (const StartSample& sample : run.start) {
      extra.push_back({key(sample, "cells"), sample.offset_cells[n]});
      if (kStartAnglesDeg[n] > 0.0) extra.push_back({key(sample, "launch_cells"), sample.offset_launch[n]});
    }
    const int j = static_cast<int>(run.start_column[n]);
    rows.Diagnostic(start + "front.angle" + std::to_string(static_cast<int>(kStartAnglesDeg[n])), run.start.back().offset_cells[n], "cells",
                    "radius at which the density falls through twice the density ahead (the outermost such place of the column, linear "
                    "between two centroids) less the exact radius of the front, in radial cells, in column " + std::to_string(j) + " at " +
                        Fmt6(Degrees(run.setup.mesh.centroid_theta_rad(j))) +
                        " degrees; the value is that at 10,800 s; every multiple of 600 s at which the exact radius lies inside the "
                        "mesh is in the additional records, with the same difference as a fraction of the radius over dtheta "
                        "tan(theta), the offset in cells of the plane where that part of the front started; " + run.name,
                    Since(t0), extra);
  }
}

// ---------------------------------------------------------------------------
// Family `order`: wall.order.<quantity> from the rows of the two runs
// ---------------------------------------------------------------------------
// The rows that the group holds so far, by name.
std::map<std::string, JsonValue> GroupRows(const std::string& group_dir) {
  std::map<std::string, JsonValue> found;
  const fs::path rows = fs::path(group_dir) / "rows";
  if (!fs::exists(rows)) return found;
  for (const auto& entry : fs::directory_iterator(rows)) {
    if (entry.path().extension() != ".jsonl") continue;
    std::istringstream in(ReadFile(entry.path().string()));
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      JsonValue row;
      std::string error;
      Require(ParseJson(line, &row, &error), "a row of " + entry.path().string() + " is not JSON: " + error);
      const std::string name = row.String("name");
      if (!name.empty()) found[name] = row;
    }
  }
  return found;
}

// The largest difference on 512x128 over that on 1,024x256.  A value of 2 is
// first order in the cell width.  A row that does not exist, or has no
// number, leaves NaN.
void OrderRows(Rows& rows, const std::string& group_dir, std::chrono::steady_clock::time_point t0) {
  const std::map<std::string, JsonValue> group = GroupRows(group_dir);
  for (const char* quantity : {"front_radius", "normal_speed", "compression"}) {
    double value[2] = {kNaN, kNaN};
    std::string status[2];
    for (std::size_t n = 0; n < kMeshes.size(); ++n) {
      const auto found = group.find(std::string("wall.") + kMeshes[n].name + "." + quantity);
      if (found == group.end()) {
        status[n] = "no row";
        continue;
      }
      status[n] = found->second.String("status");
      value[n] = found->second.Number("measured");
    }
    rows.Diagnostic(std::string("wall.order.") + quantity, value[1] > 0.0 ? value[0] / value[1] : kNaN, "1",
                    std::string("value of the row wall.<mesh>.") + quantity + " on 512x128 (" + status[0] + ") over that on 1,024x256 (" +
                        status[1] + "), each the largest difference over its own scored samples",
                    Since(t0), {{"on_512x128", value[0]}, {"on_1024x256", value[1]}});
  }
}

// ---------------------------------------------------------------------------
// Development: the oracle, the rule and the geometry of the scored samples
// ---------------------------------------------------------------------------
// No solver is created and no row is written.  Returns the exit status.
int Construction(const std::string& examples) {
  try {
    const Exact e = MakeExact();
    std::cout << "[construction] gas ahead: rho0 " << Fmt17(kAheadDensity_kg_m3) << " kg/m3, p0 " << Fmt17(kAheadPressure_Pa) << " Pa, a0 "
              << Fmt17(e.a0) << " m/s, speed toward the plane " << Fmt17(e.u) << " m/s\n";
    std::cout << "[construction] oracle: p*/p0 " << Fmt17(e.p_star / kAheadPressure_Pa) << "; u*/a0 " << Fmt17(e.u_star / e.a0) << "; W/a0 "
              << Fmt17(e.front_speed / e.a0) << "; compression " << Fmt17(e.rho_behind / kAheadDensity_kg_m3) << "; shock Mach number "
              << Fmt17((e.front_speed + e.u) / e.a0) << "\n";
    CheckRule(e);
    std::cout << "[construction] rule: stencil edge " << Fmt17(Degrees(RuleEdge())) << " degrees; m " << Fmt6(LayerCells(RuleEdge()))
              << "; cells needed " << Fmt6(RuleCells(RuleEdge())) << "; W t at most " << Fmt6(RuleHeight() / kSolarRadius_m)
              << " solar radii = " << Fmt6(RuleHeight() / e.front_speed) << " s; last scored output " << RuleLastOutput(e) << "\n";
    std::cout << "[construction] scored outputs " << kFirstScored << " to " << kLastScored << " (" << Fmt6(kFirstScored * kStride_s) << " s to "
              << Fmt6(kLastScored * kStride_s) << " s), " << kScoredOutputs << " outputs; archive outputs " << kFirstArchived << " to "
              << kLastArchived << " (" << Fmt6(kFirstArchived * kStride_s) << " s to " << Fmt6(kLastArchived * kStride_s) << " s), "
              << kArchived << " cuts; at least " << kNeededOutputs << " outputs with a value at every angle\n";
    for (const int k : {kFirstArchived, kFirstScored, kLastScored, kLastArchived}) {
      const double height = e.front_speed * k * kStride_s;
      std::cout << "[construction]   output " << k << ": front height " << Fmt6(height / kSolarRadius_m) << " solar radii, leaves the mesh at "
                << Fmt6(Degrees(std::acos(height / kOuterRadius_m))) << " degrees\n";
    }
    for (const MeshSize& size : kMeshes) {
      const Setup s = MakeSetup(examples, size);
      CapGrid grid;
      grid.r_face_m = s.mesh.r_face_m();
      grid.theta_face_rad = s.mesh.theta_face_rad();
      std::cout << "[construction] " << size.name << ": dln r " << Fmt17(s.dlnr) << ", dtheta " << Fmt17(s.dtheta) << " rad, ratio "
                << Fmt6(s.dtheta / s.dlnr) << "\n";
      for (const double degrees : kAnglesDeg) {
        const double angle = Radians(degrees);
        const Analysis::AngleStencil stencil = Take(Analysis::FixedAngleStencil(grid, angle), "angle stencil");
        std::cout << "[construction]   " << Fmt6(degrees) << " degrees: columns " << stencil.j_low << " and " << stencil.j_high << ", weights "
                  << Fmt6(stencil.w_low) << " and " << Fmt6(stencil.w_high) << "; needs " << Fmt6(RuleCells(angle)) << " cells of 512x128;";
        for (const int k : {kFirstScored, kLastScored}) {
          const double height = e.front_speed * k * kStride_s, radius = height / std::cos(angle);
          std::cout << " output " << k << ": front at " << Fmt6(radius / kSolarRadius_m) << " solar radii, started "
                    << Fmt6(height * std::tan(angle) / kSolarRadius_m) << " from the axis, " << Fmt6(std::log(kOuterRadius_m / radius) / s.dlnr)
                    << " cells to the outer boundary, moves " << Fmt6(e.front_speed * kStride_s / std::cos(angle) / (radius * s.dlnr))
                    << " cells per output;";
        }
        if (degrees > 0.0) std::cout << " launch cells crossed " << Fmt6(1.0 / (s.dtheta * std::tan(angle)));
        std::cout << "\n";
      }
      for (const double degrees : kStartAnglesDeg) {
        const std::size_t j = NearestColumn(s.mesh, Radians(degrees));
        std::cout << "[construction]   wall.start front at " << Fmt6(degrees) << " degrees: column " << j << " at "
                  << Fmt6(Degrees(s.mesh.centroid_theta_rad(static_cast<int>(j)))) << " degrees\n";
      }
    }
  } catch (const std::exception& ex) {
    std::cerr << "[construction] " << ex.what() << '\n';
    return 2;
  }
  return 3;
}

std::vector<std::string> RowNames(const Names& names) {
  if (names.wiring) return {};
  return {names.Row("front_radius"), names.Row("normal_speed"), names.Row("compression")};
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "examples", "only", "construction-only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const char* usage =
      "usage: amhd-test-solar-wall --group-dir DIR --group solar --test-name NAME --examples DIR --only <512x128|1024x256|order|wiring>\n"
      "       amhd-test-solar-wall --examples DIR --construction-only 1\n";
  if (a.get("examples").empty() || (a.has("construction-only") && a.get("construction-only") != "1")) {
    std::cerr << usage;
    return 2;
  }
  if (a.has("construction-only")) return Construction(a.get("examples"));
  const std::string only = a.get("only");
  const MeshSize* size = nullptr;
  for (const MeshSize& m : kMeshes)
    if (only == m.name) size = &m;
  const bool wiring = only == "wiring";
  if (wiring) size = &kWiringMesh;
  if (!size && only != "order") {
    std::cerr << usage;
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "wall-" + only));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  const auto t0 = std::chrono::steady_clock::now();

  if (only == "order") {
    // Diagnostics alone: a failure here is one of the test infrastructure.
    try {
      OrderRows(rows, ctx.value().group_dir(), t0);
    } catch (const std::exception& ex) {
      std::cerr << "ERROR: wall.order not written: " << ex.what() << '\n';
      return 2;
    }
    return rows.not_pass ? 1 : 0;
  }

  const Names names{wiring, size->name};
  const std::string scratch = ctx.value().group_dir() + "/wall";
  bool completed = false;
  RunFamily(rows, RowNames(names), [&] {
    const Exact e = MakeExact();
    CheckRule(e);
    const Run run = MakeRun(e, a.get("examples"), *size, scratch);
    const Scores s = Score(e, run);
    std::cerr << "[wall] " << run.name << ": " << run.counters.steps << " steps, " << Fmt6(run.wall_s) << " s; samples with a value "
              << s.with_value << ", missing " << s.missing << "; front radius " << Fmt6(ValueOf(s.radius)) << ", normal speed "
              << Fmt6(ValueOf(s.speed)) << ", compression " << Fmt6(ValueOf(s.compression)) << '\n';
    MeshRows(rows, names, e, run, s, t0);
    completed = true;
  });
  // The wiring run has no voting row that an exception would turn into ERROR.
  if (!completed && wiring) return 2;
  return rows.not_pass ? 1 : 0;
}
