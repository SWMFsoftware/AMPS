// tests/test_solar_campaign.cpp -- the cap campaign of part 2, stage B: the
// writer of its decks and the scorer of its archives (proposal sections 11
// and 16; DECISIONS.md item 30, run matrix, definitions 6 to 8 and the stop
// rule; item 31, reading y with its two additions; item 35 for the rows of
// the shock-front switch; item 38 for the finer comparison; items 40 and 41
// with reading ae for the rows of the second reading of the front).  STATUS:
// stage B, EXPERIMENTAL.  This program runs no solver.  The runs are made by amhd-run
// from the decks written here; the scorer reads what those runs published,
// through the standalone reader and the inspection tool only.
//
// THREE MODES.
//   --write-decks DIR --examples EXAMPLES [--matrix development --stop-s T]
//       writes DIR/<case>.in for every case of the run matrix and
//       DIR/cases.tsv (columns: case, deck, compare; compare = 1 for a run
//       with --compare-columns).  cases.tsv lists the cases in the order in
//       which the campaign starts them (RunOrder of the matrix header: the
//       finer mesh first).  No row is written.
//   --run --group-dir G --group solar --campaign DIR --expected FILE
//   --examples EXAMPLES --amhd-run PROGRAM --script tests/run_cap_campaign.sh
//   --cores LIST [--matrix development --stop-s T]
//       the step of the group that MAKES the campaign: it applies the stop
//       rule and the budget rule of the timing pilot to the rows the group
//       has so far and, when both allow it, writes the decks into DIR/decks
//       and starts the script, which runs every case into DIR/<case>.  When
//       a rule holds the campaign back it prints the reason, runs nothing
//       and ends with status 0: the scorer then writes the rows as SKIP.
//       No row is written here.  Exit status: 0 when the campaign was
//       held back or the script ended with 0 (every case complete), 1
//       when the script ended otherwise, 3 when this step itself failed.
//   --group-dir G --group solar --test-name NAME --campaign DIR
//   --expected tests/expected/solar.txt --amhd-inspect PROGRAM
//   [--matrix development --stop-s T]
//       scores the campaign in DIR, where case <case> was run with
//       `amhd-run --input <case>.in --output DIR/<case>` (and
//       --compare-columns where cases.tsv says so).
//
// THE RUN MATRIX (item 30; reading y; items 35 and 38).  Meshes coarse
// 256x64, mid 512x128, fine 1,024x256, the face-phase mesh 769x193 and the
// finer mesh 2,048x512.  Eighteen cases:
//   <drive>-<mesh>           drive none | uniform | localized on coarse, mid
//                            and fine, each as a comparison run (arms full
//                            and columns in lockstep)
//   localized-phase          769x193, one arm
//   localized-fine-halfcfl   Courant number 0.175, one arm
//   localized-fine-cadence   an output every 30 s, one arm
//   localized-fine-extended  the fewest whole cells appended that bring the
//                            outer radius to at least 60 solar radii, one arm
//   twowave-mid              the two-wave face solver with its own edge
//                            rule, comparison run
//   firstorder-mid           first-order reconstruction, comparison run
//   noswitch-mid, -fine      the localized drive without the shock-front
//                            switch on the mid and on the fine mesh, one arm
//                            each (DECISIONS.md item 35)
//   localized-finer          the localized drive on the finer mesh, one arm
//                            (DECISIONS.md item 38)
// Every case states the key shock_switch: pressure-jump-1 with the threshold
// 5 where the HLLD pair is used, `none` in twowave-mid and in the two
// noswitch cases (tests/support/cap_campaign_matrix.hpp).
// Every case runs to 10,800 s with an output every 60 s unless stated.  The
// DEVELOPMENT matrix (second addition to reading y) is the same eighteen
// cases on 64x16, 128x32, 256x64, 193x49 and 512x128 with the stop time of
// --stop-s.  It exists to exercise this program; every row it writes says so
// and none is a row of record.  The stop rule is not applied to it.  With
// the development matrix alone, --sizes NAME=NRxNTHETA[,NAME=...] replaces
// the mesh of the named levels (coarse, mid, fine, phase, finer), so that the
// scorer can be rehearsed on archives that already exist (item 31, reading
// ad).
//
// ROWS (47 voting rows and eight families of diagnostics).  How each is
// measured is recorded in reading y; the gates are those of item 30.  The two
// rows and the diagnostics of the shock-front switch are those of item 35;
// the eleven rows cap.finer.* and the diagnostics cap.angle.* and cap.order.*
// are those of item 38; the eleven rows that end in .r2 and the diagnostics
// cap.r2.* are those of item 40.
//   cap.zero_drive.preserved, cap.zero_drive.no_tag, cap.ledger,
//   cap.sector35.ledger, cap.ct_drift, cap.heating.integral, cap.tag.bounds,
//   cap.outflow.no_incoming, cap.ordering, cap.sheath.moving_volume,
//   cap.u16.front_radius, .contact_radius, .normal_speed, .compression,
//   .obliquity, .sheath_inventory, .thickness, .separation, .face_phase,
//   .timestep, .cadence, .outer_extension, columns.uniform_null.shock;
//   cap.zero_drive.no_switch, cap.front.odd_even (item 35);
//   cap.finer.front_radius, .contact_radius, .normal_speed, .compression,
//   .obliquity, .sheath_inventory, .thickness, .separation, .core_samples,
//   .core, .odd_even (item 38);
//   cap.u16.normal_speed.r2, .compression.r2, .obliquity.r2, .face_phase.r2,
//   .timestep.r2, .cadence.r2, .outer_extension.r2, cap.finer.normal_speed.r2,
//   .compression.r2, .obliquity.r2, .core.r2 (item 40);
//   diagnostics cap.unresolved.*, cap.layer.*, cap.lateral.*, cap.control.*,
//   cap.switch.*, cap.angle.*, cap.order.*, cap.r2.*.
//
// THE SECOND READING OF THE FRONT (items 40 and 41; item 31, reading ae).
// The tracker of the cap run writes, beside what it wrote before, a normal
// fitted over a fixed angle, the normal speed with that normal, the obliquity
// of the far upstream fit with it and the compression of the ideal fast jump
// for that upstream state and that speed (columns normal_speed2_m_s,
// obliquity2_rad, compression_jump and second_reading of
// tracks/surfaces.tsv).  compression_jump IS NOT A MEASUREMENT OF THE PLASMA
// BEHIND THE FRONT.  The 36 rows above do not read these columns.
//   * The second sample of an output and a fixed angle is the sample of the
//     first reading in which the normal speed, the compression and the
//     obliquity of the front are those three columns where second_reading is
//     `ok` and missing elsewhere, evaluated by the same function.
//   * The scored samples are those of the first reading, on both runs.  A
//     scored sample whose second sample lacks a value on either run is
//     counted as missing; one such sample makes every .r2 row of that
//     comparison FAIL.  The value of a row is the largest difference over the
//     samples that have both.
//   * cap.<u16|finer>.<normal_speed|compression|obliquity>.r2 have the gates
//     of section 16 (2%, 2%, 2 degrees).  The composite rows .face_phase.r2,
//     .timestep.r2, .cadence.r2, .outer_extension.r2 and cap.finer.core.r2 are
//     the rows of the same name without .r2 with these three differences
//     taken from the second sample and the other four unchanged.
//   * An arm that such a row reads must have been written with the
//     half-angle of item 40: its table has the seven columns and its largest
//     normal2_points is 2k + 1, k being the number of column widths that fit
//     into the half-angle.  Otherwise the rows that read it are ERROR.
//   * Predecessors, after the stop rule and the budget rule: the eight rows
//     track.r2.* and the rows wall.* of the meshes concerned (both meshes
//     for cap.u16.*.r2, 1,024x256 for cap.finer.*.r2).  One of them without a
//     PASS row makes the rows SKIP.  These rows are no predecessors of the
//     36 rows above.
//   * cap.r2.<pair>.angle<A> (no vote), pair mid_fine or fine_finer: the
//     largest of the three differences of the second reading at one fixed
//     angle, each over its limit, with the values of both readings.
//   * cap.r2.fitted_over_jump.<mesh>.angle<A> (no vote), mesh mid, fine or
//     finer: the mean of the fitted compression over compression_jump, less
//     one, over the scored samples of the angle.
//   * cap.r2.extrapolated.angle<A> (no vote): the mean of (2 X_finer -
//     X_fine) over compression_jump of the finer run, less one, X being the
//     fitted compression.
//
// THE FINER COMPARISON (item 38; item 31, reading ad).  "The comparison" is
// the arm full of localized-fine against the arm full of localized-finer,
// with the scored sample of definition 7 on these two runs.
//   * cap.finer.<quantity> and cap.finer.separation are the eight rows of the
//     base comparison on this pair, with the gates of section 16.
//   * cap.finer.core_samples is the smaller of the two numbers of scored
//     samples of the comparison at 0 and at 15 degrees; it passes at or above
//     60 (a choice of item 38: one hour of outputs).
//   * cap.finer.core is the largest of the seven differences, each over its
//     limit, over the scored samples of the comparison at 0 and 15 degrees
//     alone, the sector left out; it passes at or below 1 and is FAIL when
//     either angle has no scored sample.
//   * cap.finer.odd_even is the odd-even measure below on the arm
//     localized-finer/full, with the gate of cap.front.odd_even; the arm
//     fails the row without a voting output at or after 5,400 s.
//   * cap.angle.<pair>.angle<A> (no vote), pair mid_fine or fine_finer: at
//     one fixed angle the largest of the seven differences, each over its
//     limit, with the seven components and the number of scored samples.
//   * cap.order.angle<A>.<quantity> (no vote) for front_radius, normal_speed
//     and compression: over the outputs at which the sample of that angle is
//     scored on localized-mid, localized-fine and localized-finer alike, the
//     mean of (coarser - finer)/finer for the pairs mid/fine and fine/finer,
//     and the base-2 logarithm of the ratio of the absolute values of the two
//     means, which is the observed order where both means are of one kind.
// The rows cap.u16.* keep 512x128 against 1,024x256, and cap.front.odd_even
// keeps its ten voting arms.
//
// THE ODD-EVEN MEASURE of an output (item 35, definition 1), from the arrays
// `p` and `rho` of the archive alone, without the tracker:
//   * a column takes part when its steepest one-cell pressure ratio
//     p(i)/p(i+1) is at least 2; s is the row i of that ratio;
//   * a cell (i, j) takes part when s(j) - 10 <= i <= m - 2, where m is the
//     smallest s over the columns j-2 .. j+2, all of which take part;
//   * d(i, j) = [rho(i,j-2) - 4 rho(i,j-1) + 6 rho(i,j) - 4 rho(i,j+1)
//     + rho(i,j+2)] / (16 rho(i,j)), with mirror columns beyond the axis and
//     beyond the equator.  For a pure alternation of relative amplitude A it
//     is A; for a smooth profile it is of fourth order in the column width;
//   * the measure is the root mean square of d over the cells that take
//     part; an output votes when at least 16 cells take part;
//   * band: columns whose centre lies below 20 degrees with the localized
//     drive, every column with the uniform drive.
// The lower bound s(j) - 10 is taken as written: where it is below the first
// row, the cells from the first row on take part.  (The script of the design
// analysis, cure-design/b5.py, left such a column out; the two differ only
// in outputs whose steepest pressure drop lies within ten rows of the base.)
//
// STATUS RULES.
//   SKIP   a predecessor of the campaign (the stop rule of item 30) has no
//          row in the group or a row that is not PASS, or the timing pilot
//          has no row or projects a cost outside its budget (item 30, choice
//          h): every voting row is SKIP and names the first such row, and
//          nothing is read.
//   ERROR  a case that a row needs was not run, did not complete, or left an
//          archive the reader refuses; a table that cannot be parsed; the
//          inspection tool cannot be run.  For a .r2 row also: an arm it reads
//          was not written with the second reading of item 40.
//   FAIL   the criterion was evaluated and not met.  A comparison row without
//          a single scored sample is FAIL (definition 7).  A .r2 row is FAIL
//          also when a scored sample lacks the second reading on either run.
// Units: SI; angles in radians inside, degrees in row texts; times in
// seconds since the start of a run.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/analysis/cap_metrics.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/reader.hpp"
#include "amps_mhd/schema.hpp"
#include "amps_mhd/status.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "support/cap_campaign_matrix.hpp"
#include "support/child_process.hpp"
#include "support/json_lite.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Analysis::CapCut;
using Analysis::CapGrid;
using Analysis::CapSample;
using Analysis::CapSampleStatus;
using Analysis::CapSector;
using Analysis::CapSurface;
namespace R4 = AMPS::MHD::Reference::Solar;

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kInf = std::numeric_limits<double>::infinity();

// Fixed angles of definition 6 [degrees].
constexpr std::array<double, 8> kAnglesDeg = {0.0, 15.0, 25.0, 30.0, 35.0, 40.0, 45.0, 60.0};

// Gates of item 30 (section 16 and section 11 of the proposal).
constexpr double kGateRadius = 0.01;         // front and contact radius, relative
constexpr double kGateSpeed = 0.02;          // normal speed of the front, relative
constexpr double kGateCompression = 0.02;    // compression, relative
constexpr double kGateObliquityDeg = 2.0;    // obliquity [degrees]
constexpr double kGateInventory = 0.03;      // each sheath inventory, relative
constexpr double kGateThickness = 0.05;      // thickness, relative
constexpr double kGateLedger = 1e-10;        // campaign ledgers
constexpr double kGateDrift = 1e-12;         // drift of the flux imbalance
constexpr double kGateImbalance = 1e-10;     // instantaneous relative flux imbalance
constexpr double kGateHeating = 1e-12;       // heating integral, relative
constexpr double kGateTag = 1e-13;           // tag fraction outside [0, 1]
constexpr double kGatePreserved = 1e-10;     // zero drive
constexpr double kGateMovingVolume = 0.01;   // moving-volume balance
// Item 35: the odd-even measure of the shock front (a choice recorded there:
// one tenth of the smallest gate of section 16).
constexpr double kGateOddEven = 1e-3;
// The finer comparison (item 38).  The core of the drive is judged at the
// fixed angles 0 and 15 degrees, the first two entries of kAnglesDeg; each
// must hold at least this many scored samples (a choice of item 38: one hour
// of outputs every 60 s).
constexpr std::array<std::size_t, 2> kCoreAngles = {0, 1};
constexpr long kGateCoreSamples = 60;
static_assert(kAnglesDeg[kCoreAngles[0]] == 0.0 && kAnglesDeg[kCoreAngles[1]] == 15.0,
              "the core of the drive is judged at 0 and 15 degrees (DECISIONS.md item 38)");

// The second reading of the front (DECISIONS.md items 40 and 41; item 31,
// reading ae).  The half-angle over which the tracker of the cap run fits
// the second normal [degrees], and the relative tolerance with which it
// compares angles.  The scorer states both itself and does not take them
// from the solar pack: it checks from the table of an archive that the run
// was made with them (RequireSecond).
constexpr double kSecondHalfAngleDeg = 2.109375;
constexpr double kSecondAngleTolerance = 1e-9;
// The mesh of an arm counts as uniform in angle when every column width
// differs from the mean width by at most this fraction of it.
constexpr double kSecondUniformColumns = 1e-9;

// Constants of the odd-even measure (item 35, definition 1).
constexpr double kOddEvenPressureRatio = 2.0;  // steepest one-cell ratio p(i)/p(i+1) of a column that takes part
constexpr long kOddEvenRowsBehind = 10;        // cells from s(j) - 10 ...
constexpr long kOddEvenRowsClear = 2;          // ... to m - 2 take part
constexpr long kOddEvenMinCells = 16;          // an output votes with at least this many cells
constexpr double kOddEvenBandDeg = 20.0;       // localized drive: columns whose centre lies below this colatitude
constexpr double kOddEvenLateTime_s = 5400.0;  // every voting arm needs a voting output at or after this time
// Diagnostics cap.switch.*: rows on either side of the cell of a tracked
// front within which marked cells are counted.  A choice of the diagnostic;
// no row votes on it.
constexpr long kSwitchFrontWindow = 8;
// Bit 5 of the archive array `flags` (amps_mhd/analysis/region_map.hpp,
// kFlagShockSwitch): a face of the cell took the two-wave flux of the
// shock-front switch in the evaluation of the cut.
constexpr std::uint32_t kFlagShockSwitchBit = 1u << 5;

std::string Number17(double x) {
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.17g", x);
  return buffer;
}

// The shortest of the two decimal forms that reads back as the same binary64
// (0.35 stays "0.35" in a deck).
std::string DeckNumber(double x) {
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.15g", x);
  return std::strtod(buffer, nullptr) == x ? std::string(buffer) : Number17(x);
}

// The deck of a case: the card of the example with the keys of the case.
std::string DeckText(const std::string& card, const Case& c, const Matrix& m) {
  std::string deck = card;
  const auto set = [&](const char* key, const std::string& value) {
    deck = WithDeckValue(deck, key, value);
    Require(!deck.empty(), std::string("the card has no single key ") + key);
  };
  int nr = c.size.nr;
  if (c.extended) {
    const std::pair<int, double> extension = Extension(c.size.nr);
    nr += extension.first;
    set("r_max_m", Number17(extension.second));
  }
  set("nr", std::to_string(nr));
  set("ntheta", std::to_string(c.size.ntheta));
  set("drive", c.drive);
  set("solver", c.solver);
  set("induction", c.induction);
  set("reconstruction", c.reconstruction);
  set("cfl", DeckNumber(c.cfl));
  set("stop_s", DeckNumber(m.stop_s));
  set("output_stride_s", DeckNumber(c.stride_s));
  set("transport", "full");
  // Every deck states the shock-front switch (item 35, "The campaign").
  return WithShockSwitch(deck, c.shock_switch);
}

int WriteDecks(const std::string& directory, const std::string& examples, const Matrix& m) {
  const std::string card = ReadFile(examples + "/solar-cap-1.in");
  Require(!card.empty(), "the example deck " + examples + "/solar-cap-1.in cannot be read");
  fs::create_directories(directory);
  std::string list = "case\tdeck\tcompare\n";
  // The list is in the order of the run (the finer mesh first; see the
  // matrix header).  The order changes no result.
  for (const Case& c : RunOrder(m)) {
    Require(WriteFile(directory + "/" + c.name + ".in", DeckText(card, c, m)), "writing the deck of case " + c.name);
    list += c.name + "\t" + c.name + ".in\t" + (c.compare ? "1" : "0") + "\n";
  }
  Require(WriteFile(directory + "/cases.tsv", list), "writing cases.tsv");
  std::cout << "wrote " << Cases(m).size() << " decks and cases.tsv into " << directory << '\n';
  return 0;
}

// ---------------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------------
struct Table {
  std::map<std::string, std::size_t> column;
  std::vector<std::vector<std::string>> rows;
  const std::string& At(std::size_t row, const char* name) const {
    const auto it = column.find(name);
    if (it == column.end()) throw std::runtime_error(std::string("fixture: a table has no column ") + name);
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

Table ParseTable(const std::string& text, const std::string& what) {
  Table table;
  std::istringstream in(text);
  std::string line;
  Require(static_cast<bool>(std::getline(in, line)), what + " has no header");
  const std::vector<std::string> header = SplitTabs(line);
  for (std::size_t n = 0; n < header.size(); ++n) table.column[header[n]] = n;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::vector<std::string> fields = SplitTabs(line);
    Require(fields.size() == header.size(), what + " is not rectangular");
    table.rows.push_back(std::move(fields));
  }
  return table;
}

// A number of a table; the token NaN is a number that does not exist.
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

// ---------------------------------------------------------------------------
// One arm of one case, as its archive gives it
// ---------------------------------------------------------------------------
struct ArmData {
  std::string label;  // <case>/<arm>
  Case run;
  std::string arm, directory;
  std::map<std::string, std::string> manifest, config;
  std::unique_ptr<Archive::Series> series;
  std::unique_ptr<Archive::Window> window;
  CapGrid grid;
  std::size_t nr = 0, nt = 0, cuts = 0, sector_cells = 0;
  double gamma = 0.0, mu0 = 0.0;
  bool has_tag = false;
  std::vector<double> time_s;                           // per cut
  std::vector<std::vector<CapSurface>> front, contact;  // [cut][column]
  // The second reading of the front (item 40; item 31, reading ae), from the
  // seven columns that tracks/surfaces.tsv gained.  `has_second` is false for
  // an archive without them.  The three numbers of a column exist where its
  // second_reading is `ok` and are NaN elsewhere.
  struct SecondFront {
    std::string reading = "none";    // the column second_reading; `none` where the table has no row of a front
    double normal_speed_m_s = kNaN;  // normal_speed2_m_s [m/s]
    double compression_jump = kNaN;  // compression of the ideal fast jump [1]; not a measurement
    double obliquity_rad = kNaN;     // obliquity2_rad [rad]
  };
  bool has_second = false;
  long largest_second_points = 0;                // largest normal2_points over the rows of a front
  std::vector<std::vector<SecondFront>> second;  // [cut][column]

  // A cell array of one cut.  The pointer keeps the array alive.
  Archive::ArrayPtr Read(std::size_t k, const char* name, std::size_t components = 1) const {
    Archive::ArrayPtr array = Take(window->Read(k, name), label + ": reading " + name + " of cut " + std::to_string(k));
    Require(array->f64() && array->f64()->size() == nr * nt * components, label + ": array " + name + " has another shape");
    return array;
  }
  // The cell flags (u32) of one cut.
  Archive::ArrayPtr ReadFlags(std::size_t k) const {
    Archive::ArrayPtr array = Take(window->Read(k, "flags"), label + ": reading flags of cut " + std::to_string(k));
    Require(array->u32() && array->u32()->size() == nr * nt, label + ": array flags has another shape or type");
    return array;
  }
};

std::string Where(const ArmData& a, std::size_t k, std::size_t i, std::size_t j) {
  return a.label + ", cut " + std::to_string(k) + " (" + Number17(a.time_s[k]) + " s), cell (" + std::to_string(i) + ", " +
         std::to_string(j) + ")";
}

// Fills the surfaces of every cut from the two tables of the archive.
void LoadSurfaces(ArmData* a) {
  a->front.assign(a->cuts, std::vector<CapSurface>(a->nt));
  a->contact.assign(a->cuts, std::vector<CapSurface>(a->nt));
  const Archive::TextPtr surfaces_text = Take(a->series->bundle().ReadText("tracks/surfaces.tsv"), a->label + ": surface table");
  const Archive::TextPtr limits_text = Take(a->series->bundle().ReadText("tracks/limits.tsv"), a->label + ": limit table");
  const Table surfaces = ParseTable(*surfaces_text, a->label + ": tracks/surfaces.tsv");
  const Table limits = ParseTable(*limits_text, a->label + ": tracks/limits.tsv");
  // The seven columns of the second reading (item 40): all of them or none.
  static const char* const kSecondColumns[] = {"normal2_r",      "normal2_theta",    "normal2_points", "normal_speed2_m_s",
                                               "obliquity2_rad", "compression_jump", "second_reading"};
  int second_columns = 0;
  for (const char* name : kSecondColumns) second_columns += surfaces.column.count(name) ? 1 : 0;
  Require(second_columns == 0 || second_columns == 7,
          a->label + ": tracks/surfaces.tsv has some of the seven columns of the second reading and not all of them");
  a->has_second = second_columns == 7;
  a->largest_second_points = 0;
  a->second.assign(a->cuts, std::vector<ArmData::SecondFront>(a->has_second ? a->nt : 0));
  const auto slot = [&](long ordinal, long column, bool shock) -> CapSurface& {
    Require(ordinal >= 0 && static_cast<std::size_t>(ordinal) < a->cuts && column >= 0 && static_cast<std::size_t>(column) < a->nt,
            a->label + ": a table row names a cut or a column outside the archive");
    return shock ? a->front[static_cast<std::size_t>(ordinal)][static_cast<std::size_t>(column)]
                 : a->contact[static_cast<std::size_t>(ordinal)][static_cast<std::size_t>(column)];
  };
  for (std::size_t n = 0; n < surfaces.rows.size(); ++n) {
    const std::string& type = surfaces.At(n, "type");
    Require(type == "shock" || type == "contact", a->label + ": unknown surface type " + type);
    const bool shock = type == "shock";
    CapSurface& s = slot(TableIndex(surfaces.At(n, "ordinal")), TableIndex(surfaces.At(n, "column")), shock);
    s.valid = surfaces.At(n, "valid") == "1";
    s.radius_m = TableValue(surfaces.At(n, "radius_m"));
    s.normal_r = TableValue(surfaces.At(n, "normal_r"));
    s.normal_theta = TableValue(surfaces.At(n, "normal_theta"));
    s.normal_speed_m_s = TableValue(surfaces.At(n, "normal_speed_m_s"));
    if (shock) {
      s.compression = TableValue(surfaces.At(n, "compression"));
      s.obliquity_rad = TableValue(surfaces.At(n, "obliquity_rad"));
      // Location error of the front: the distance between its two tracked
      // positions (reading y).
      s.location_error_m = std::fabs(s.radius_m - TableValue(surfaces.At(n, "pressure_midpoint_m")));
      if (a->has_second) {
        // `slot` has checked both indices.
        ArmData::SecondFront& s2 = a->second[static_cast<std::size_t>(TableIndex(surfaces.At(n, "ordinal")))]
                                            [static_cast<std::size_t>(TableIndex(surfaces.At(n, "column")))];
        s2.reading = surfaces.At(n, "second_reading");
        // The three numbers are taken where the reading is `ok` and are
        // missing elsewhere (reading ae).
        if (s2.reading == "ok") {
          s2.normal_speed_m_s = TableValue(surfaces.At(n, "normal_speed2_m_s"));
          s2.compression_jump = TableValue(surfaces.At(n, "compression_jump"));
          s2.obliquity_rad = TableValue(surfaces.At(n, "obliquity2_rad"));
        }
        a->largest_second_points = std::max(a->largest_second_points, TableIndex(surfaces.At(n, "normal2_points")));
      }
    } else {
      // Location error of the material boundary: half its mixing width.
      s.location_error_m = 0.5 * TableValue(surfaces.At(n, "width_m"));
    }
  }
  // Limits.  A front needs its four stencils, a material boundary its two.
  struct Seen {
    int stencils = 0;
  };
  std::map<std::tuple<long, long, long>, Seen> seen;  // (ordinal, track, column)
  for (std::size_t n = 0; n < limits.rows.size(); ++n) {
    const long ordinal = TableIndex(limits.At(n, "ordinal")), track = TableIndex(limits.At(n, "track_id")),
               column = TableIndex(limits.At(n, "column"));
    Require(track == 1 || track == 2, a->label + ": unknown track in the limit table");
    CapSurface& s = slot(ordinal, column, track == 1);
    const std::string& side = limits.At(n, "side");
    const std::string& stencil = limits.At(n, "stencil");
    const long first = TableIndex(limits.At(n, "first_cell")), last = TableIndex(limits.At(n, "last_cell"));
    Require(first >= 0 && last >= first && static_cast<std::size_t>(last) < a->nr, a->label + ": a limit stencil leaves the mesh");
    ++seen[{ordinal, track, column}].stencils;
    const auto take_state = [&] {
      s.side_rho_kg_m3 = TableValue(limits.At(n, "rho_kg_m3"));
      s.side_v_r_m_s = TableValue(limits.At(n, "v_r_m_s"));
      s.side_v_theta_m_s = TableValue(limits.At(n, "v_theta_m_s"));
    };
    if (track == 1) {
      if (side == "upstream" && stencil == "quiet") take_state();
      // Extraction width of the front: from its radius to the inner end of
      // its inner independent stencil (reading y).
      if (side == "downstream" && stencil == "far") s.extraction_width_m = s.radius_m - a->grid.r_face_m[static_cast<std::size_t>(first)];
    } else {
      // Extraction width of the material boundary: from its radius to the
      // outer end of its outer stencil.
      if (side == "outside") {
        take_state();
        s.extraction_width_m = a->grid.r_face_m[static_cast<std::size_t>(last) + 1] - s.radius_m;
      }
    }
  }
  for (const auto& entry : seen) {
    const long track = std::get<1>(entry.first);
    CapSurface& s = slot(std::get<0>(entry.first), std::get<2>(entry.first), track == 1);
    s.limits = entry.second.stencils == (track == 1 ? 4 : 2) && std::isfinite(s.extraction_width_m) &&
               std::isfinite(s.location_error_m);
  }
}

// The campaign directory with the arms loaded so far.
class Campaign {
 public:
  Campaign(std::string directory, Matrix matrix) : directory_(std::move(directory)), matrix_(matrix), cases_(Cases(matrix)) {}

  const Matrix& matrix() const { return matrix_; }
  const std::vector<Case>& cases() const { return cases_; }
  const std::string& directory() const { return directory_; }

  // The manifest of a case; throws when the case was not run.
  const std::map<std::string, std::string>& Manifest(const std::string& name) {
    auto it = manifests_.find(name);
    if (it != manifests_.end()) return it->second;
    const std::string path = directory_ + "/" + name + "/manifest.txt";
    Require(fs::exists(path), "case " + name + " was not run: " + path + " does not exist");
    return manifests_[name] = KeyValues(ReadFile(path));
  }
  // True when the manifest of a case that was run records a refusal.
  bool Refused(const std::string& name) {
    const auto& manifest = Manifest(name);
    const auto status = manifest.find("exit_status");
    return status == manifest.end() || status->second != "0";
  }

  // An arm of a complete case; throws (ERROR of the rows that need it) when
  // the case was not run, did not complete or its archive is refused.
  const ArmData& Arm(const std::string& name, const std::string& arm) {
    const std::string key = name + "/" + arm;
    const auto failed = failures_.find(key);
    if (failed != failures_.end()) throw std::runtime_error(failed->second);
    auto it = arms_.find(key);
    if (it != arms_.end()) return *it->second;
    try {
      arms_[key] = Load(name, arm);
    } catch (const std::exception& e) {
      failures_[key] = e.what();
      throw;
    }
    return *arms_[key];
  }

 private:
  std::unique_ptr<ArmData> Load(const std::string& name, const std::string& arm) {
    auto a = std::make_unique<ArmData>();
    a->label = name + "/" + arm;
    a->run = FindCase(cases_, name);
    a->arm = arm;
    a->manifest = Manifest(name);
    const auto value = [&](const std::string& key) {
      const auto it = a->manifest.find(key);
      return it == a->manifest.end() ? std::string() : it->second;
    };
    Require(value("exit_status") == "0" && value("run_complete") == "true",
            "case " + name + " did not complete: exit_status=" + value("exit_status") + ", run_complete=" + value("run_complete") +
                ", failure=" + value("failure"));
    const std::string identity = value(arm + "_series_identity");
    Require(identity.size() == 64, "the manifest of case " + name + " has no series identity of arm " + arm);
    a->directory = directory_ + "/" + name + "/" + arm;
    a->series = std::make_unique<Archive::Series>(
        Take(Archive::Series::Open(a->directory, identity, Archive::kSeriesSchema), "opening the series " + a->directory));
    const Archive::SeriesInfo& info = a->series->info();
    const Archive::Geometry& geometry = a->series->geometry();
    a->grid.r_face_m = geometry.r_face_m;
    a->grid.theta_face_rad = geometry.theta_face_rad;
    a->nr = a->grid.nr();
    a->nt = a->grid.ntheta();
    a->cuts = info.cuts;
    a->gamma = info.gamma;
    a->mu0 = info.mu0_H_m;
    a->has_tag = !info.tag_names.empty();
    a->config = KeyValues(*Take(a->series->Config(), a->label + ": config.txt"));
    const auto sector = a->config.find("run_sector_cells");
    Require(sector != a->config.end(), a->label + ": config.txt has no run_sector_cells");
    a->sector_cells = static_cast<std::size_t>(TableIndex(sector->second));
    // The mesh and the cuts must be those of the case.
    const std::size_t expected_nr =
        static_cast<std::size_t>(a->run.size.nr + (a->run.extended ? Extension(a->run.size.nr).first : 0));
    Require(a->nr == expected_nr && a->nt == static_cast<std::size_t>(a->run.size.ntheta), a->label + ": the archive has another mesh");
    const std::size_t expected_cuts = static_cast<std::size_t>(std::llround(matrix_.stop_s / a->run.stride_s)) + 1;
    Require(a->cuts == expected_cuts,
            a->label + ": the archive has " + std::to_string(a->cuts) + " cuts, expected " + std::to_string(expected_cuts));
    a->window = std::make_unique<Archive::Window>(
        Take(a->series->Cover(info.coverage_begin_s, info.coverage_end_s, Archive::Uses()), a->label + ": covering the series"));
    for (std::size_t k = 0; k < a->cuts; ++k) {
      const double t = Take(a->window->Cut(k), a->label + ": cut header").elapsed_s;
      Require(std::fabs(t - static_cast<double>(k) * a->run.stride_s) <= 1e-6,
              a->label + ": cut " + std::to_string(k) + " is not at its output time");
      a->time_s.push_back(t);
    }
    LoadSurfaces(a.get());
    return a;
  }

  std::string directory_;
  Matrix matrix_;
  std::vector<Case> cases_;
  std::map<std::string, std::map<std::string, std::string>> manifests_;
  std::map<std::string, std::unique_ptr<ArmData>> arms_;
  std::map<std::string, std::string> failures_;
};

// ---------------------------------------------------------------------------
// Invariants of one arm (one pass over its cuts)
// ---------------------------------------------------------------------------
struct ArmInvariants {
  Worst preserved;          // zero drive: change against cut 0
  Worst tag;                // driven: tag fraction outside [0, 1]
  long incoming = 0;        // cells of the outermost row that are not superfast outward
  std::string incoming_where;
  Worst table_drift, table_relative, reader_relative;  // magnetic flux imbalance
  double heating_booked_J = 0.0, heating_reference_J = 0.0;
  Worst solver_domain, solver_sector;  // cumulative residual over cumulative scale, last cut
  Worst replay_domain, replay_sector;  // largest interval closure of the inspection tool
  double replay_intervals = 0.0;
};

double Ratio(double residual, double scale) { return scale > 0.0 ? std::fabs(residual) / scale : (residual == 0.0 ? 0.0 : kInf); }

ArmInvariants MeasureInvariants(const ArmData& a, const std::string& inspect, const std::string& scratch) {
  ArmInvariants out;
  const std::size_t cells = a.nr * a.nt;
  const bool zero_drive = a.run.drive == "none";
  const auto config_number = [&](const char* key) {
    const auto it = a.config.find(key);
    Require(it != a.config.end(), a.label + ": config.txt has no " + key);
    return TableValue(it->second);
  };
  const double u0 = config_number("u0_m_s");

  Archive::ArrayPtr rho0, p0, v0, b0;
  if (zero_drive) {
    rho0 = a.Read(0, "rho");
    p0 = a.Read(0, "p");
    v0 = a.Read(0, "v", 3);
    b0 = a.Read(0, "B", 3);
  }
  for (std::size_t k = 0; k < a.cuts; ++k) {
    const Archive::ArrayPtr rho_a = a.Read(k, "rho"), p_a = a.Read(k, "p"), v_a = a.Read(k, "v", 3), b_a = a.Read(k, "B", 3);
    const std::vector<double>&rho = *rho_a->f64(), &p = *p_a->f64(), &v = *v_a->f64(), &b = *b_a->f64();
    // cap.outflow.no_incoming: the outermost radial row must leave faster
    // than the fast speed along the radius.
    for (std::size_t j = 0; j < a.nt; ++j) {
      const std::size_t c = (a.nr - 1) * a.nt + j;
      const double a2 = a.gamma * p[c] / rho[c];
      const double b2 = (b[3 * c] * b[3 * c] + b[3 * c + 1] * b[3 * c + 1] + b[3 * c + 2] * b[3 * c + 2]) / (a.mu0 * rho[c]);
      const double br2 = b[3 * c] * b[3 * c] / (a.mu0 * rho[c]);
      const double root = (a2 + b2) * (a2 + b2) - 4.0 * a2 * br2;
      const double fast = std::sqrt(0.5 * (a2 + b2 + std::sqrt(root > 0.0 ? root : 0.0)));
      if (!(v[3 * c] > fast)) {
        if (out.incoming == 0) out.incoming_where = Where(a, k, a.nr - 1, j);
        ++out.incoming;
      }
    }
    // cap.zero_drive.preserved: every cut after the first against cut 0.
    if (zero_drive && k > 0) {
      const std::vector<double>&r0 = *rho0->f64(), &q0 = *p0->f64(), &w0 = *v0->f64(), &c0 = *b0->f64();
      for (std::size_t c = 0; c < cells; ++c) {
        double dv2 = 0.0, db2 = 0.0, b02 = 0.0;
        for (int d = 0; d < 3; ++d) {
          const std::size_t n = 3 * c + static_cast<std::size_t>(d);
          dv2 += (v[n] - w0[n]) * (v[n] - w0[n]);
          db2 += (b[n] - c0[n]) * (b[n] - c0[n]);
          b02 += c0[n] * c0[n];
        }
        const double worst = std::max({std::fabs(rho[c] - r0[c]) / r0[c], std::fabs(p[c] - q0[c]) / q0[c], std::sqrt(dv2) / u0,
                                       b02 > 0.0 ? std::sqrt(db2 / b02) : (db2 > 0.0 ? kInf : 0.0)});
        out.preserved.Add(worst, [&] { return Where(a, k, c / a.nt, c % a.nt); });
      }
    }
    // cap.tag.bounds.
    if (a.has_tag) {
      const Archive::ArrayPtr tag_a = a.Read(k, "tag_mass_0"), mass_a = a.Read(k, "mass");
      const std::vector<double>&tag = *tag_a->f64(), &mass = *mass_a->f64();
      for (std::size_t c = 0; c < cells; ++c) {
        const double fraction = tag[c] / mass[c];
        const double excursion = fraction < 0.0 ? -fraction : (fraction > 1.0 ? fraction - 1.0 : (std::isnan(fraction) ? kNaN : 0.0));
        out.tag.Add(excursion, [&] { return Where(a, k, c / a.nt, c % a.nt); });
      }
    }
    // cap.ct_drift: the reader's own measure of the stored fluxes.
    const Archive::FluxImbalance imbalance = Take(a.window->MeasureFluxImbalance(k), a.label + ": flux imbalance");
    out.reader_relative.Add(imbalance.max_relative, [&] { return Where(a, k, imbalance.i, imbalance.j); });
    if (k == 0) continue;  // no interval ends at cut 0
    // The ledger table of the interval that ends at this cut.
    const Table ledger = ParseTable(*Take(a.window->Ledger(k), a.label + ": ledger table"), a.label + ": ledger.tsv");
    std::map<std::string, std::pair<double, double>> cumulative;  // ledger|region|quantity -> (residual, scale)
    for (std::size_t n = 0; n < ledger.rows.size(); ++n) {
      const std::string& quantity = ledger.At(n, "quantity");
      const std::string& term = ledger.At(n, "term");
      const double value = TableValue(ledger.At(n, "value"));
      if (quantity == "heating") {
        if (term == "booked") out.heating_booked_J += value;
      } else if (quantity == "magnetic_flux_imbalance") {
        const auto where = [&] { return a.label + ", cut " + std::to_string(k); };
        if (term == "max_drift") out.table_drift.Add(value, where);
        if (term == "max_relative") out.table_relative.Add(value, where);
      } else if (k + 1 == a.cuts && (term == "cumulative_residual" || term == "cumulative_scale")) {
        auto& entry = cumulative[ledger.At(n, "ledger") + " " + ledger.At(n, "region") + " " + quantity];
        (term == "cumulative_residual" ? entry.first : entry.second) = value;
      }
    }
    for (const auto& entry : cumulative) {
      const bool sector = entry.first.find(" sector ") != std::string::npos;
      (sector ? out.solver_sector : out.solver_domain)
          .Add(Ratio(entry.second.first, entry.second.second), [&] { return a.label + ", " + entry.first + ", last cut"; });
    }
  }
  Require(out.solver_domain.count > 0 && out.solver_sector.count > 0, a.label + ": the last ledger table has no cumulative terms");
  // cap.heating.integral: the closed form of the reference of the wind over
  // the shell and the band of the mesh, times the elapsed time.
  R4::SolarParameters wind;
  wind.gm_m3_s2 = config_number("gm_m3_s2");
  wind.gamma = config_number("gamma");
  wind.mu0_H_m = a.mu0;
  wind.r0_m = config_number("r_min_m");
  wind.rho0_kg_m3 = config_number("rho0_kg_m3");
  wind.u0_m_s = u0;
  wind.alfven_speed0_m_s = config_number("alfven0_m_s");
  out.heating_reference_J = static_cast<double>(
      R4::WindShellHeatingPower(wind, a.grid.r_face_m.front(), a.grid.r_face_m.back(), a.grid.theta_face_rad.front(),
                                a.grid.theta_face_rad.back()) *
      static_cast<long double>(a.time_s.back() - a.time_s.front()));
  // cap.ledger and cap.sector35.ledger: the ledger re-added from the archive
  // alone by the inspection tool.
  std::string tag = a.label;
  std::replace(tag.begin(), tag.end(), '/', '-');
  const std::string report = scratch + "/replay-" + tag + ".json";
  fs::remove(report);
  const ChildOutcome replay = RunProgram(
      inspect, {"--series", a.directory + "/series.txt", "--expected-digest", a.series->identity(), "--replay-ledger", "--report", report},
      scratch + "/replay-" + tag + ".log");
  Require(replay.exit_status == 0, a.label + ": amhd-inspect --replay-ledger ended with status " + std::to_string(replay.exit_status) +
                                       ": " + replay.messages);
  JsonValue json;
  std::string json_error;
  Require(ParseJson(ReadFile(report), &json, &json_error), a.label + ": the replay report is not JSON: " + json_error);
  const JsonValue* closures = json.Get("closures");
  Require(closures && closures->kind == JsonValue::Kind::array, a.label + ": the replay report has no closures");
  out.replay_intervals = json.Number("intervals_replayed");
  Require(out.replay_intervals == static_cast<double>(a.cuts - 1), a.label + ": the replay did not cover every interval");
  for (const JsonValue& entry : closures->array) {
    const std::string region = entry.String("region");
    const double closure = entry.Number("max_closure");
    Require(std::isfinite(closure) && (region == "domain" || region == "sector"), a.label + ": a closure of the replay report is unusable");
    (region == "sector" ? out.replay_sector : out.replay_domain).Add(closure, [&] {
      return a.label + ", " + entry.String("ledger") + " " + region + " " + entry.String("quantity") + ", cut " +
             std::to_string(static_cast<long>(entry.Number("cut")));
    });
  }
  Require(out.replay_domain.count > 0 && out.replay_sector.count > 0, a.label + ": the replay covered no domain or no sector");
  return out;
}

// ---------------------------------------------------------------------------
// The odd-even measure of one arm (item 35, definition 1; file header)
// ---------------------------------------------------------------------------
struct OddEven {
  double largest = kNaN;        // largest measure over the outputs that vote (NaN: no output votes)
  std::string where;            // the output of the largest measure
  long cells_at_largest = 0;    // cells that take part in that output
  long voting = 0;              // outputs that vote
  long late_voting = 0;         // of those, at or after kOddEvenLateTime_s
  double first_voting_s = kNaN, last_voting_s = kNaN;
};

// `whole_cap`: every column is in the band (uniform drive); otherwise the
// columns whose centre lies below kOddEvenBandDeg (localized drive).
OddEven MeasureOddEven(const ArmData& a, bool whole_cap) {
  OddEven out;
  const long nr = static_cast<long>(a.nr), nt = static_cast<long>(a.nt);
  Require(nr >= 2 && nt >= 5, a.label + ": the mesh is too small for the odd-even measure");
  std::vector<char> in_band(a.nt, 1);
  if (!whole_cap)
    for (std::size_t j = 0; j < a.nt; ++j)
      in_band[j] = 0.5 * (a.grid.theta_face_rad[j] + a.grid.theta_face_rad[j + 1]) * 180.0 / kPi < kOddEvenBandDeg ? 1 : 0;
  // Column x with the mirror columns beyond the axis (x < 0) and beyond the
  // equator (x >= nt): -1 -> 0, -2 -> 1, nt -> nt - 1, nt + 1 -> nt - 2.
  const auto mirror = [&](long x) { return x < 0 ? -x - 1 : x >= nt ? 2 * nt - 1 - x : x; };
  std::vector<long> steepest(a.nt);
  std::vector<char> takes_part(a.nt);
  for (std::size_t k = 0; k < a.cuts; ++k) {
    const Archive::ArrayPtr rho_a = a.Read(k, "rho"), p_a = a.Read(k, "p");
    const std::vector<double>&rho = *rho_a->f64(), &p = *p_a->f64();
    const auto at = [&](long i, long j) { return static_cast<std::size_t>(i) * a.nt + static_cast<std::size_t>(j); };
    // The steepest one-cell pressure drop of every column (the first row
    // that reaches the largest ratio).
    for (long j = 0; j < nt; ++j) {
      double best = -kInf;
      long row = 0;
      for (long i = 0; i + 1 < nr; ++i) {
        const double ratio = p[at(i, j)] / p[at(i + 1, j)];
        if (ratio > best) {
          best = ratio;
          row = i;
        }
      }
      steepest[static_cast<std::size_t>(j)] = row;
      takes_part[static_cast<std::size_t>(j)] = best >= kOddEvenPressureRatio ? 1 : 0;
    }
    double sum = 0.0;
    long cells = 0;
    for (long j = 0; j < nt; ++j) {
      if (!in_band[static_cast<std::size_t>(j)]) continue;
      const long column[5] = {mirror(j - 2), mirror(j - 1), j, mirror(j + 1), mirror(j + 2)};
      bool all = true;
      long smallest = steepest[static_cast<std::size_t>(j)];
      for (long c : column) {
        all = all && takes_part[static_cast<std::size_t>(c)] != 0;
        smallest = std::min(smallest, steepest[static_cast<std::size_t>(c)]);
      }
      if (!all) continue;
      const long low = std::max(0L, steepest[static_cast<std::size_t>(j)] - kOddEvenRowsBehind), high = smallest - kOddEvenRowsClear;
      for (long i = low; i <= high; ++i) {
        const double centre = rho[at(i, j)];
        const double d = (rho[at(i, column[0])] - 4.0 * rho[at(i, column[1])] + 6.0 * centre - 4.0 * rho[at(i, column[3])] +
                          rho[at(i, column[4])]) /
                         (16.0 * centre);
        sum += d * d;
        ++cells;
      }
    }
    if (cells < kOddEvenMinCells) continue;  // the output does not vote
    const double measure = std::sqrt(sum / static_cast<double>(cells));
    ++out.voting;
    if (a.time_s[k] >= kOddEvenLateTime_s) ++out.late_voting;
    if (out.voting == 1) out.first_voting_s = a.time_s[k];
    out.last_voting_s = a.time_s[k];
    if (!(measure <= out.largest)) {  // also true for the first value, while `largest` is NaN
      out.largest = measure;
      out.cells_at_largest = cells;
      out.where = a.label + ", cut " + std::to_string(k) + " (" + Number17(a.time_s[k]) + " s), " + std::to_string(cells) + " cells";
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Where the shock-front switch acted in one arm (diagnostics cap.switch.*),
// from flag bit 5 of the archive, the tracked fronts and the tag
// ---------------------------------------------------------------------------
struct SwitchUse {
  double first_marked_s = kNaN;       // time of the first cut with a marked cell
  double largest_cell_share = 0.0;    // largest share of marked cells in one cut
  long fronts = 0;                    // valid tracked fronts over all cuts and columns
  long fronts_marked = 0;             // of those, the cell of the front is marked
  long front_window_cells = 0;        // marked cells within kSwitchFrontWindow rows of the cell of a valid front
  long mixing_largest = 0;            // most marked cells with a tag fraction between 0.1 and 0.9 in one cut
  double mixing_largest_s = kNaN;
  long mixing_total = 0;              // the same summed over the cuts
};

SwitchUse MeasureSwitchUse(const ArmData& a) {
  SwitchUse out;
  const std::size_t cells = a.nr * a.nt;
  for (std::size_t k = 0; k < a.cuts; ++k) {
    const Archive::ArrayPtr flags_a = a.ReadFlags(k);
    const std::vector<std::uint32_t>& flags = *flags_a->u32();
    long marked = 0;
    for (std::uint32_t f : flags) marked += (f & kFlagShockSwitchBit) ? 1 : 0;
    if (marked > 0 && !(out.first_marked_s == out.first_marked_s)) out.first_marked_s = a.time_s[k];
    out.largest_cell_share = std::max(out.largest_cell_share, static_cast<double>(marked) / static_cast<double>(cells));
    // The tracked front of every column: the cell that holds its radius.
    for (std::size_t j = 0; j < a.nt; ++j) {
      const CapSurface& front = a.front[k][j];
      if (!front.valid) continue;
      const std::vector<double>& r = a.grid.r_face_m;
      const auto above = std::upper_bound(r.begin(), r.end(), front.radius_m);
      if (above == r.begin() || above == r.end()) continue;  // a radius outside the mesh holds no cell
      const long row = static_cast<long>(above - r.begin()) - 1;
      ++out.fronts;
      if (flags[static_cast<std::size_t>(row) * a.nt + j] & kFlagShockSwitchBit) ++out.fronts_marked;
      const long low = std::max(0L, row - kSwitchFrontWindow), high = std::min(static_cast<long>(a.nr) - 1, row + kSwitchFrontWindow);
      for (long i = low; i <= high; ++i)
        if (flags[static_cast<std::size_t>(i) * a.nt + j] & kFlagShockSwitchBit) ++out.front_window_cells;
    }
    // Marked cells inside the mixing layer of the material boundary: a tag
    // fraction between the two thresholds of the region map (0.1 and 0.9).
    if (a.has_tag && marked > 0) {
      const Archive::ArrayPtr mass_a = a.Read(k, "mass"), tag_a = a.Read(k, "tag_mass_0");
      const std::vector<double>&mass = *mass_a->f64(), &tag = *tag_a->f64();
      long mixing = 0;
      for (std::size_t c = 0; c < cells; ++c) {
        if (!(flags[c] & kFlagShockSwitchBit)) continue;
        const double fraction = tag[c] / mass[c];
        if (fraction > 0.1 && fraction < 0.9) ++mixing;
      }
      out.mixing_total += mixing;
      if (mixing > out.mixing_largest) {
        out.mixing_largest = mixing;
        out.mixing_largest_s = a.time_s[k];
      }
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Samples of one arm at the fixed angles and in the sector
// ---------------------------------------------------------------------------
struct ArmSamples {
  std::vector<std::array<CapSample, kAnglesDeg.size()>> at;  // [cut][angle]
  std::vector<CapSector> sector;                             // [cut]
  // The second sample (item 31, reading ae), for an arm with the seven
  // columns; empty otherwise.  It is the same cut with the normal speed, the
  // compression and the obliquity of the front taken from the second reading,
  // evaluated by the same function.  ONLY THOSE THREE NUMBERS OF IT ARE USED:
  // its status and its inventories are not.  `second_missing` is empty where
  // the three exist; otherwise it holds the second_reading of the first
  // column of the stencil that is not `ok`.
  std::vector<std::array<CapSample, kAnglesDeg.size()>> second;           // [cut][angle]
  std::vector<std::array<std::string, kAnglesDeg.size()>> second_missing;  // [cut][angle]
};

ArmSamples MeasureSamples(const ArmData& a) {
  ArmSamples out;
  std::array<Analysis::AngleStencil, kAnglesDeg.size()> stencils;
  for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
    stencils[n] = Take(Analysis::FixedAngleStencil(a.grid, kAnglesDeg[n] * kPi / 180.0), a.label + ": angle stencil");
  out.at.resize(a.cuts);
  out.sector.resize(a.cuts);
  if (a.has_second) {
    out.second.resize(a.cuts);
    out.second_missing.resize(a.cuts);
  }
  for (std::size_t k = 0; k < a.cuts; ++k) {
    CapCut cut;
    cut.time_s = a.time_s[k];
    cut.front = a.front[k];
    cut.contact = a.contact[k];
    // The arrays are needed only where a material boundary exists.
    bool any = false;
    for (const CapSurface& s : cut.contact) any = any || s.valid;
    Archive::ArrayPtr mass, pr, etot;
    if (any) {
      mass = a.Read(k, "mass");
      pr = a.Read(k, "pr");
      etot = a.Read(k, "etot");
      cut.arrays = {{mass->f64(), pr->f64(), etot->f64()}};
    }
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
      out.at[k][n] = Take(Analysis::EvaluateFixedAngle(a.grid, cut, stencils[n]), a.label + ": fixed angle");
    out.sector[k] = Take(Analysis::EvaluateSector(a.grid, cut, a.sector_cells), a.label + ": sector");
    if (!a.has_second) continue;
    // The second sample.  No cell array is given: its inventories are not
    // used and stay NaN.
    CapCut second;
    second.time_s = cut.time_s;
    second.front = cut.front;
    second.contact = cut.contact;
    for (std::size_t j = 0; j < a.nt; ++j) {
      const ArmData::SecondFront& s2 = a.second[k][j];
      second.front[j].normal_speed_m_s = s2.normal_speed_m_s;
      second.front[j].compression = s2.compression_jump;
      second.front[j].obliquity_rad = s2.obliquity_rad;
    }
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      const CapSample s = Take(Analysis::EvaluateFixedAngle(a.grid, second, stencils[n]), a.label + ": fixed angle, second reading");
      out.second[k][n] = s;
      if (std::isfinite(s.normal_speed_m_s) && std::isfinite(s.compression) && std::isfinite(s.obliquity_rad)) continue;
      std::string reason = "not_a_number";
      for (const std::size_t j : {stencils[n].j_low, stencils[n].j_high}) {
        if (a.second[k][j].reading != "ok") {
          reason = a.second[k][j].reading;
          break;
        }
      }
      out.second_missing[k][n] = reason;
    }
  }
  return out;
}

// The seven quantities of section 16 in the order of the rows.
enum Quantity : int { kFrontRadius = 0, kContactRadius, kNormalSpeed, kCompression, kObliquity, kInventory, kThickness, kQuantities };
constexpr std::array<const char*, kQuantities> kQuantityName = {"front_radius", "contact_radius", "normal_speed", "compression",
                                                                "obliquity",    "sheath_inventory", "thickness"};
constexpr std::array<double, kQuantities> kQuantityGate = {kGateRadius,       kGateRadius,    kGateSpeed,    kGateCompression,
                                                           kGateObliquityDeg, kGateInventory, kGateThickness};
constexpr std::array<const char*, kQuantities> kQuantityUnit = {"1", "1", "1", "1", "degree", "1", "1"};
// The three quantities that the second reading of the front replaces (item
// 40, part B), in the order of the second records of a comparison, and what
// each is in a row text.
constexpr int kSecondQuantities = 3;
constexpr std::array<Quantity, kSecondQuantities> kSecondQuantity = {kNormalSpeed, kCompression, kObliquity};
constexpr std::array<const char*, kSecondQuantities> kSecondText = {
    "the normal speed with the second normal",
    "the compression of the ideal fast jump for the far upstream fit, the second normal and its speed (not a measurement of the "
    "plasma behind the front)",
    "the obliquity of the far upstream fit with the second normal"};
// The place of quantity q among the second records; -1 for the four
// quantities that the second reading does not touch.
constexpr int SecondSlot(std::size_t q) {
  return q == kNormalSpeed ? 0 : q == kCompression ? 1 : q == kObliquity ? 2 : -1;
}
static_assert(SecondSlot(kSecondQuantity[0]) == 0 && SecondSlot(kSecondQuantity[1]) == 1 && SecondSlot(kSecondQuantity[2]) == 2,
              "the second records are in the order of kSecondQuantity");

// Two runs compared at the output times both have.
struct Comparison {
  std::string label;
  std::array<Worst, kQuantities> worst;        // obliquity in degrees
  Worst sector_inventory;                      // the three inventories of the sector
  std::array<Worst, 3> layer;                  // layer variants: angles and sector, the three inventories
  long scored = 0, sector_scored = 0, common_outputs = 0;
  double min_separation = kInf;
  std::string min_separation_where;
  std::array<long, kAnglesDeg.size()> unscored{};
  std::array<double, kAnglesDeg.size()> first_scored_s{};
  double first_scored_any_s = kNaN, last_scored_any_s = kNaN;
  // The same record angle by angle (item 38): the scored samples of each
  // fixed angle and the largest of each of the seven differences there.  The
  // sector is not an angle and is not in it.
  std::array<long, kAnglesDeg.size()> scored_at{};
  std::array<std::array<Worst, kQuantities>, kAnglesDeg.size()> worst_at;
  // Reasons of the samples not scored, per run: [run][status].
  std::array<std::map<std::string, long>, 2> reasons;
  // ---- the second reading of the front (item 40, part B; reading ae) --------
  // Over the scored samples above, which stay those of the first reading: the
  // differences of the three quantities of kSecondQuantity between the second
  // samples of the two runs, obliquity in degrees.  A scored sample whose
  // second sample lacks a value on either run is counted in `missing2` and
  // enters no difference.  `missing2_reasons` are those samples per run by
  // the second_reading that is not `ok`: [run][reason].
  bool has_second = false;  // both runs carry the seven columns
  std::array<Worst, kSecondQuantities> worst2;
  std::array<std::array<Worst, kSecondQuantities>, kAnglesDeg.size()> worst2_at;
  long missing2 = 0;
  std::array<long, kAnglesDeg.size()> missing2_at{};
  std::array<std::map<std::string, long>, 2> missing2_reasons;
  // Largest of the seven differences over its gate (the sector included
  // when `with_sector`).
  double Normalized(bool with_sector) const {
    double worst_ratio = 0.0;
    for (std::size_t q = 0; q < kQuantities; ++q) worst_ratio = std::max(worst_ratio, worst[q].value / kQuantityGate[q]);
    if (with_sector) worst_ratio = std::max(worst_ratio, sector_inventory.value / kGateInventory);
    return worst_ratio;
  }
  // Largest of the seven differences at the fixed angle `n`, each over its
  // gate, and the quantity that gives it; NaN and -1 without a scored sample.
  std::pair<double, int> NormalizedAt(std::size_t n) const {
    if (scored_at[n] == 0) return {kNaN, -1};
    double worst_ratio = -1.0;
    int which = -1;
    for (int q = 0; q < kQuantities; ++q) {
      const double ratio = worst_at[n][static_cast<std::size_t>(q)].value / kQuantityGate[static_cast<std::size_t>(q)];
      // A ratio that is not a number decides: the criterion cannot be met.
      if (std::isnan(ratio)) return {kNaN, q};
      if (ratio > worst_ratio) {
        worst_ratio = ratio;
        which = q;
      }
    }
    return {worst_ratio, which};
  }
  // The record of quantity q at the fixed angle n with the second reading:
  // the second record for the three quantities it replaces, the first record
  // for the other four.
  const Worst& RecordAt2(std::size_t n, std::size_t q) const {
    const int slot = SecondSlot(q);
    return slot < 0 ? worst_at[n][q] : worst2_at[n][static_cast<std::size_t>(slot)];
  }
  // Normalized() with the three differences taken from the second reading.
  // NaN when one of the three has no sample with both values.
  double Normalized2(bool with_sector) const {
    double worst_ratio = 0.0;
    for (std::size_t q = 0; q < kQuantities; ++q) {
      const int slot = SecondSlot(q);
      if (slot >= 0 && worst2[static_cast<std::size_t>(slot)].count == 0) return kNaN;
      const double value = slot < 0 ? worst[q].value : worst2[static_cast<std::size_t>(slot)].value;
      worst_ratio = std::max(worst_ratio, value / kQuantityGate[q]);
    }
    if (with_sector) worst_ratio = std::max(worst_ratio, sector_inventory.value / kGateInventory);
    return worst_ratio;
  }
  // NormalizedAt() with the three differences taken from the second reading.
  // NaN with the quantity when one of the three has no sample with both
  // values at the angle.
  std::pair<double, int> NormalizedAt2(std::size_t n) const {
    if (scored_at[n] == 0) return {kNaN, -1};
    double worst_ratio = -1.0;
    int which = -1;
    for (int q = 0; q < kQuantities; ++q) {
      const Worst& record = RecordAt2(n, static_cast<std::size_t>(q));
      const bool second = SecondSlot(static_cast<std::size_t>(q)) >= 0;
      const double ratio = second && record.count == 0 ? kNaN : record.value / kQuantityGate[static_cast<std::size_t>(q)];
      if (std::isnan(ratio)) return {kNaN, q};
      if (ratio > worst_ratio) {
        worst_ratio = ratio;
        which = q;
      }
    }
    return {worst_ratio, which};
  }
};

Comparison Compare(const ArmData& test, const ArmSamples& test_samples, const ArmData& reference, const ArmSamples& reference_samples) {
  Comparison out;
  out.label = test.label + " against " + reference.label;
  out.has_second = test.has_second && reference.has_second;
  for (double& t : out.first_scored_s) t = kNaN;
  std::map<long long, std::size_t> reference_cut;  // time in microseconds -> ordinal
  for (std::size_t k = 0; k < reference.cuts; ++k) reference_cut[std::llround(reference.time_s[k] * 1e6)] = k;
  for (std::size_t k = 0; k < test.cuts; ++k) {
    const auto match = reference_cut.find(std::llround(test.time_s[k] * 1e6));
    if (match == reference_cut.end()) continue;
    ++out.common_outputs;
    const std::size_t kr = match->second;
    const double t = test.time_s[k];
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      const CapSample& a = test_samples.at[k][n];
      const CapSample& b = reference_samples.at[kr][n];
      if (a.status != CapSampleStatus::scored || b.status != CapSampleStatus::scored) {
        ++out.unscored[n];
        if (a.status != CapSampleStatus::scored) ++out.reasons[0][Analysis::CapSampleStatusName(a.status)];
        if (b.status != CapSampleStatus::scored) ++out.reasons[1][Analysis::CapSampleStatusName(b.status)];
        continue;
      }
      ++out.scored;
      ++out.scored_at[n];
      if (std::isnan(out.first_scored_s[n])) out.first_scored_s[n] = t;
      if (std::isnan(out.first_scored_any_s)) out.first_scored_any_s = t;
      out.last_scored_any_s = t;
      const auto where = [&] { return out.label + ", " + Number17(kAnglesDeg[n]) + " degrees, " + Number17(t) + " s"; };
      const Analysis::CapDifference d = Analysis::CompareSamples(a, b);
      out.worst[kFrontRadius].Add(d.front_radius, where);
      out.worst[kContactRadius].Add(d.contact_radius, where);
      out.worst[kNormalSpeed].Add(d.normal_speed, where);
      out.worst[kCompression].Add(d.compression, where);
      out.worst[kObliquity].Add(d.obliquity_rad * 180.0 / kPi, where);
      out.worst[kThickness].Add(d.thickness, where);
      for (std::size_t q = 0; q < Analysis::kCapInventories; ++q) {
        out.worst[kInventory].Add(d.inventory[q], where);
        for (std::size_t f = 0; f < out.layer.size(); ++f) out.layer[f].Add(d.layer[f][q], where);
      }
      // The same differences in the record of this angle.
      std::array<Worst, kQuantities>& here = out.worst_at[n];
      here[kFrontRadius].Add(d.front_radius, where);
      here[kContactRadius].Add(d.contact_radius, where);
      here[kNormalSpeed].Add(d.normal_speed, where);
      here[kCompression].Add(d.compression, where);
      here[kObliquity].Add(d.obliquity_rad * 180.0 / kPi, where);
      here[kThickness].Add(d.thickness, where);
      for (std::size_t q = 0; q < Analysis::kCapInventories; ++q) here[kInventory].Add(d.inventory[q], where);
      // The second reading at this scored sample (reading ae).
      if (out.has_second) {
        const std::string& lack_a = test_samples.second_missing[k][n];
        const std::string& lack_b = reference_samples.second_missing[kr][n];
        bool both = lack_a.empty() && lack_b.empty();
        Analysis::CapDifference d2;
        if (both) {
          d2 = Analysis::CompareSamples(test_samples.second[k][n], reference_samples.second[kr][n]);
          // A difference that is not a number is a missing value as well; it
          // must not enter a largest value.
          both = std::isfinite(d2.normal_speed) && std::isfinite(d2.compression) && std::isfinite(d2.obliquity_rad);
          if (!both) ++out.missing2_reasons[0]["difference_not_a_number"];
        } else {
          if (!lack_a.empty()) ++out.missing2_reasons[0][lack_a];
          if (!lack_b.empty()) ++out.missing2_reasons[1][lack_b];
        }
        if (!both) {
          ++out.missing2;
          ++out.missing2_at[n];
        } else {
          const std::array<double, kSecondQuantities> values = {d2.normal_speed, d2.compression, d2.obliquity_rad * 180.0 / kPi};
          for (std::size_t slot = 0; slot < values.size(); ++slot) {
            out.worst2[slot].Add(values[slot], where);
            out.worst2_at[n][slot].Add(values[slot], where);
          }
        }
      }
      for (const CapSample* s : {&a, &b}) {
        if (s->separation_ratio < out.min_separation) {
          out.min_separation = s->separation_ratio;
          out.min_separation_where = where();
        }
      }
    }
    const CapSector& sa = test_samples.sector[k];
    const CapSector& sb = reference_samples.sector[kr];
    if (sa.exists && sb.exists) {
      ++out.sector_scored;
      const auto where = [&] { return out.label + ", sector, " + Number17(t) + " s"; };
      for (std::size_t q = 0; q < Analysis::kCapInventories; ++q) {
        out.sector_inventory.Add(Analysis::CapRelativeDifference(sa.inventory[q], sb.inventory[q]), where);
        for (std::size_t f = 0; f < out.layer.size(); ++f)
          out.layer[f].Add(Analysis::CapRelativeDifference(sa.layer[f][q], sb.layer[f][q]), where);
      }
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// The scorer
// ---------------------------------------------------------------------------
struct Scorer {
  Rows& rows;
  Campaign& campaign;
  std::string inspect, scratch;
  std::map<std::string, ArmInvariants> invariants;
  std::map<std::string, ArmSamples> samples;
  std::map<std::string, OddEven> odd_even;
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();

  const ArmInvariants& Invariants(const ArmData& a) {
    auto it = invariants.find(a.label);
    if (it == invariants.end()) it = invariants.emplace(a.label, MeasureInvariants(a, inspect, scratch)).first;
    return it->second;
  }
  const ArmSamples& Samples(const ArmData& a) {
    auto it = samples.find(a.label);
    if (it == samples.end()) it = samples.emplace(a.label, MeasureSamples(a)).first;
    return it->second;
  }
  Comparison Pair(const std::string& test_case, const std::string& test_arm, const std::string& reference_case,
                  const std::string& reference_arm) {
    const ArmData& test = campaign.Arm(test_case, test_arm);
    const ArmData& reference = campaign.Arm(reference_case, reference_arm);
    return Compare(test, Samples(test), reference, Samples(reference));
  }
  std::string Note(const std::string& text) const { return campaign.matrix().Label() + text; }

  // Every arm of the cases that `wanted` accepts.
  template <class Wanted, class Body>
  void ForArms(const Wanted& wanted, const Body& body) {
    for (const Case& c : campaign.cases())
      if (wanted(c))
        for (const std::string& arm : c.Arms()) body(campaign.Arm(c.name, arm));
  }

  // ---- rows of the invariants -------------------------------------------------
  void ZeroDrive() {
    Worst preserved;
    long tags = 0;
    std::string tag_where;
    ForArms([](const Case& c) { return c.drive == "none"; }, [&](const ArmData& a) {
      preserved.Merge(Invariants(a).preserved);
      const auto passive = a.manifest.find("passive_tags");
      const bool manifest_tag = passive == a.manifest.end() || passive->second != "0";
      if (a.has_tag || manifest_tag) {
        if (tags == 0) tag_where = a.label;
        tags += (a.has_tag ? 1 : 0) + (manifest_tag && a.arm == "full" ? 1 : 0);
      }
    });
    rows.Judge("cap.zero_drive.preserved", preserved.value <= kGatePreserved, preserved.value, kGatePreserved, "<=", "1",
               "cut 0 of the same archive (item 30, definition 2; reading y)",
               Note("largest change of density, pressure, velocity over u0 and field over the field of cut 0, drive none, both arms, "
                    "three meshes, every cut after the first"),
               preserved.where, Since(t0), {{"values", static_cast<double>(preserved.count)}});
    rows.Judge("cap.zero_drive.no_tag", tags == 0, static_cast<double>(tags), 0.0, "==", "archives and manifests",
               "section 9.4: zero drive disables the tracer",
               Note("archives of the zero-drive cases that hold a tag, plus manifests whose passive_tags is not 0"), tag_where, Since(t0));
  }

  void Ledgers() {
    Worst domain, sector;
    long arms = 0;
    ForArms([](const Case&) { return true; }, [&](const ArmData& a) {
      const ArmInvariants& v = Invariants(a);
      ++arms;
      domain.Merge(v.replay_domain);
      domain.Merge(v.solver_domain);
      sector.Merge(v.replay_sector);
      sector.Merge(v.solver_sector);
    });
    rows.Judge("cap.ledger", domain.value <= kGateLedger, domain.value, kGateLedger, "<=", "1",
               "amhd-inspect --replay-ledger and the solver's cumulative ledger (item 30, definition 11; reading y)",
               Note("larger of the largest interval closure of the domain, both ledgers, re-added from the archive, and of the solver's "
                    "cumulative residual over its cumulative scale in the last cut; every arm of every case"),
               domain.where, Since(t0), {{"arms", static_cast<double>(arms)}});
    rows.Judge("cap.sector35.ledger", sector.value <= kGateLedger, sector.value, kGateLedger, "<=", "1",
               "amhd-inspect --replay-ledger and the solver's cumulative ledger of the fixed sector (item 31, reading b; reading y)",
               Note("the same for the fixed 35 degree sector; every arm of every case"), sector.where, Since(t0),
               {{"arms", static_cast<double>(arms)}});
  }

  void Drift() {
    Worst drift, table_relative, reader_relative;
    ForArms([](const Case&) { return true; }, [&](const ArmData& a) {
      const ArmInvariants& v = Invariants(a);
      drift.Merge(v.table_drift);
      table_relative.Merge(v.table_relative);
      reader_relative.Merge(v.reader_relative);
    });
    const bool met = drift.value <= kGateDrift && reader_relative.value <= kGateImbalance;
    rows.Judge("cap.ct_drift", met, drift.value, kGateDrift, "<=", "1", "constrained transport keeps the flux imbalance of every cell (section 11)",
               Note("largest drift the ledger tables report; the row also needs the largest relative imbalance that the reader recomputes "
                    "from the stored fluxes at or below 1e-10; every arm of every case"),
               drift.value <= kGateDrift ? reader_relative.where : drift.where, Since(t0),
               {{"reader_max_relative", reader_relative.value}, {"table_max_relative", table_relative.value}, {"gate_relative", kGateImbalance}});
  }

  void Heating() {
    Worst heating;
    ForArms([](const Case&) { return true; }, [&](const ArmData& a) {
      const ArmInvariants& v = Invariants(a);
      heating.Add(Analysis::CapRelativeDifference(v.heating_booked_J, v.heating_reference_J), [&] { return a.label; });
    });
    rows.Judge("cap.heating.integral", heating.value <= kGateHeating, heating.value, kGateHeating, "<=", "1",
               "closed-form heating power of the reference of the wind (R4) over the shell and the band of the mesh, times the elapsed time",
               Note("relative difference of the heating booked in the ledger tables, summed over the run; every arm of every case"),
               heating.where, Since(t0), {{"arms", static_cast<double>(heating.count)}});
  }

  void TagBounds() {
    Worst tag;
    ForArms([](const Case& c) { return c.drive != "none"; }, [&](const ArmData& a) {
      Require(a.has_tag, a.label + ": a driven case without a tag");
      tag.Merge(Invariants(a).tag);
    });
    rows.Judge("cap.tag.bounds", tag.value <= kGateTag, tag.value, kGateTag, "<=", "1", "a mass fraction lies in [0, 1] (section 11)",
               Note("largest excursion of tag_mass_0 / mass below 0 or above 1; every arm of the driven cases, every cut and cell"),
               tag.where, Since(t0), {{"values", static_cast<double>(tag.count)}});
  }

  void Outflow() {
    long incoming = 0, refused = 0;
    std::string where;
    for (const Case& c : campaign.cases()) {
      if (campaign.Refused(c.name)) {  // throws when the case was not run
        if (where.empty()) where = "case " + c.name + ": the manifest records a refusal";
        ++refused;
        continue;
      }
      for (const std::string& arm : c.Arms()) {
        const ArmInvariants& v = Invariants(campaign.Arm(c.name, arm));
        if (v.incoming > 0 && where.empty()) where = v.incoming_where;
        incoming += v.incoming;
      }
    }
    rows.Judge("cap.outflow.no_incoming", incoming + refused == 0, static_cast<double>(incoming + refused), 0.0, "==", "cells and cases",
               "the outer boundary stays superfast outward (section 11)",
               Note("cells of the outermost radial row whose radial velocity does not exceed the fast speed along the radius, from the "
                    "cached primitives, plus cases whose manifest records a refusal; every arm of every case, every cut"),
               where, Since(t0), {{"incoming_cells", static_cast<double>(incoming)}, {"refused_cases", static_cast<double>(refused)}});
  }

  void Ordering() {
    long violations = 0, columns = 0;
    std::string where;
    const auto nine = [](const Case& c) { return c.drive != "none" && c.compare && c.solver == "hlld" && c.reconstruction == "mc"; };
    ForArms(nine, [&](const ArmData& a) {
      const double r_inner = a.grid.r_face_m.front();
      for (std::size_t k = 0; k < a.cuts; ++k) {
        for (std::size_t j = 0; j < a.nt; ++j) {
          const CapSurface& f = a.front[k][j];
          const CapSurface& c = a.contact[k][j];
          if (!f.valid || !c.valid) continue;
          ++columns;
          if (!(r_inner < c.radius_m && c.radius_m < f.radius_m)) {
            if (violations == 0) where = a.label + ", cut " + std::to_string(k) + ", column " + std::to_string(j);
            ++violations;
          }
        }
      }
    });
    rows.Judge("cap.ordering", violations == 0 && columns > 0, static_cast<double>(violations), 0.0, "==", "columns",
               "inner boundary, then material boundary, then front (section 11)",
               Note(columns > 0 ? "columns in which the inner boundary radius, the material boundary and the front are not in that order; "
                                  "every arm of the driven comparison runs, every cut and column with both surfaces valid"
                                : "no column of any driven comparison run has both surfaces valid, so the order cannot be shown"),
               where, Since(t0), {{"columns_examined", static_cast<double>(columns)}});
  }

  void MovingVolume() {
    Worst balance;
    long intervals = 0;
    for (const char* name : {"localized-mid", "localized-fine"}) {
      const ArmData& a = campaign.Arm(name, "full");
      Require(a.sector_cells >= 1 && a.sector_cells < a.nt, a.label + ": the sector leaves no column beyond its conical face");
      Analysis::CapSheathRates previous;
      for (std::size_t k = 0; k < a.cuts; ++k) {
        CapCut cut;
        cut.time_s = a.time_s[k];
        cut.front = a.front[k];
        cut.contact = a.contact[k];
        // The rates need both surfaces in every column up to the one beyond
        // the conical face; the arrays are read only then.
        bool complete = true;
        for (std::size_t j = 0; j <= a.sector_cells; ++j) complete = complete && cut.front[j].valid && cut.contact[j].valid;
        Analysis::CapSheathRates rates;
        if (complete) {
          const Archive::ArrayPtr mass = a.Read(k, "mass"), rho = a.Read(k, "rho"), v = a.Read(k, "v", 3);
          cut.arrays[Analysis::kCapMass] = mass->f64();
          std::vector<double> v_theta(a.nr * a.nt);
          for (std::size_t c = 0; c < v_theta.size(); ++c) v_theta[c] = (*v->f64())[3 * c + 1];
          rates = Take(Analysis::SheathMassRates(a.grid, cut, a.sector_cells, *rho->f64(), v_theta), a.label + ": sheath rates");
        }
        if (k > 0 && previous.exists && rates.exists) {
          const Analysis::CapMassBalance b =
              Take(Analysis::SheathMassBalance(previous, a.time_s[k - 1], rates, a.time_s[k]), a.label + ": sheath balance");
          ++intervals;
          balance.Add(b.relative, [&] { return a.label + ", interval ending at " + Number17(a.time_s[k]) + " s"; });
        }
        previous = rates;
      }
    }
    rows.Judge("cap.sheath.moving_volume", intervals > 0 && balance.value <= kGateMovingVolume, intervals > 0 ? balance.value : kNaN,
               kGateMovingVolume, "<=", "1", "mass balance of the moving sheath volume of the fixed sector (section 11; reading y)",
               Note(intervals > 0 ? "largest residual of the change of the remapped sheath mass against the mass entering through the front "
                                    "and the material boundary and leaving through the conical face, over the sum of the absolute "
                                    "inventories and transfers; localized drive, coupled arm, mid and fine mesh.  Momentum and energy "
                                    "of the sheath are not formed (reading y)"
                                  : "no pair of consecutive cuts has both surfaces with their limits in every column of the sector"),
               balance.where, Since(t0), {{"intervals", static_cast<double>(intervals)}});
  }

  // ---- rows of section 16 -------------------------------------------------------
  // The eight rows of a base comparison under `prefix`: the seven quantities
  // of section 16 and the separation of definition 7.  The base comparison of
  // item 30 writes them as cap.u16.*, the finer comparison of item 38 as
  // cap.finer.*, which that item defines "as cap.u16.*, on the comparison".
  void ComparisonRows(const std::string& prefix, const Comparison& c) {
    const bool any = c.scored > 0;
    const std::string none = "no sample is scored at any angle (definition 7): " + c.label;
    for (int q = 0; q < kQuantities; ++q) {
      const std::size_t n = static_cast<std::size_t>(q);
      Worst w = c.worst[n];
      if (q == kInventory) w.Merge(c.sector_inventory);
      rows.Judge(prefix + kQuantityName[n], any && w.value <= kQuantityGate[n], any ? w.value : kNaN, kQuantityGate[n],
                 "<=", kQuantityUnit[n], "the finer run (section 16)",
                 Note(any ? std::string("largest difference over the scored samples at the fixed angles") +
                                (q == kInventory ? " and in the sector, the three inventories" : "") + ": " + c.label
                          : none),
                 w.where, Since(t0),
                 {{"scored_samples", static_cast<double>(c.scored)}, {"sector_samples", static_cast<double>(c.sector_scored)},
                  {"first_scored_s", c.first_scored_any_s}, {"last_scored_s", c.last_scored_any_s}});
    }
    rows.Judge(prefix + "separation", any && c.min_separation > 1.0, any ? c.min_separation : kNaN, 1.0, ">", "1", "definition 7 of item 30",
               Note(any ? "smallest ratio of the thickness to the combined extraction widths and location errors over the scored samples "
                          "of both meshes: " + c.label
                        : none),
               c.min_separation_where, Since(t0), {{"scored_samples", static_cast<double>(c.scored)}});
  }
  // What a comparison did not score, under `prefix` (no vote): the outputs
  // by fixed angle, and the samples of each of its two runs by reason.
  // `run_name` are the two runs as parts of a row name, test run first;
  // `what` names the comparison in the row text.
  void Unresolved(const std::string& prefix, const Comparison& c, const std::array<const char*, 2>& run_name, const std::string& what) {
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      Extra extra = {{"first_scored_s", c.first_scored_s[n]}, {"common_outputs", static_cast<double>(c.common_outputs)}};
      rows.Diagnostic(prefix + "angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), static_cast<double>(c.unscored[n]),
                      "outputs", Note("outputs not scored at this angle in " + what + ", with the first scored time"), Since(t0),
                      extra);
    }
    for (std::size_t run = 0; run < 2; ++run)
      for (const auto& reason : c.reasons[run])
        rows.Diagnostic(prefix + run_name[run] + "." + reason.first, static_cast<double>(reason.second), "samples",
                        Note("samples of this run that are not scored for this reason, over all fixed angles and outputs"), Since(t0));
  }
  void Base() {
    const Comparison c = Pair("localized-mid", "full", "localized-fine", "full");
    ComparisonRows("cap.u16.", c);
    // Diagnostics of the base comparison.
    Unresolved("cap.unresolved.", c, {"mid", "fine"}, "the base comparison");
    static const char* const kLayerName[3] = {"05", "10", "20"};
    for (std::size_t f = 0; f < c.layer.size(); ++f)
      rows.Diagnostic(std::string("cap.layer.exclude") + kLayerName[f], c.layer[f].count > 0 ? c.layer[f].value : kNaN, "1",
                      Note("largest difference of the three inventories, at the fixed angles and in the sector, with the part within this "
                           "percentage of the local thickness from the material boundary left out; " + c.layer[f].where),
                      Since(t0));
  }

  // ---- rows of the finer comparison (item 38; item 31, reading ad) --------------
  // The arm full of localized-fine against the arm full of localized-finer:
  // the eight rows of the base comparison on this pair, the number of scored
  // samples in the core of the drive and the comparison in the core alone.
  void Finer() {
    const Comparison c = Pair("localized-fine", "full", "localized-finer", "full");
    ComparisonRows("cap.finer.", c);

    // cap.finer.core_samples: the core of the drive is judged at 0 and at 15
    // degrees; each needs kGateCoreSamples scored samples.
    const std::size_t a0 = kCoreAngles[0], a1 = kCoreAngles[1];
    const long n0 = c.scored_at[a0], n1 = c.scored_at[a1];
    const long fewest = std::min(n0, n1);
    rows.Judge("cap.finer.core_samples", fewest >= kGateCoreSamples, static_cast<double>(fewest), static_cast<double>(kGateCoreSamples),
               ">=", "samples", "an hour of outputs in the core of the drive (DECISIONS.md item 38, a choice)",
               Note("the smaller of the two numbers of scored samples at 0 and at 15 degrees: " + c.label),
               std::string(n0 <= n1 ? "0" : "15") + " degrees", Since(t0),
               {{"scored_samples_angle0", static_cast<double>(n0)}, {"scored_samples_angle15", static_cast<double>(n1)},
                {"first_scored_s_angle0", c.first_scored_s[a0]}, {"first_scored_s_angle15", c.first_scored_s[a1]},
                {"common_outputs", static_cast<double>(c.common_outputs)}});

    // cap.finer.core: the largest of the seven differences, each over its
    // limit, over the scored samples of the two angles; the sector is left
    // out.  FAIL when either angle has no scored sample (reading ad).
    const std::pair<double, int> r0 = c.NormalizedAt(a0), r1 = c.NormalizedAt(a1);
    const bool both = n0 > 0 && n1 > 0;
    double core = kNaN;
    std::string where;
    if (both) {
      // The larger of the two ratios; one that is not a number decides.
      const bool at_first = std::isnan(r0.first) || (!std::isnan(r1.first) && r0.first >= r1.first);
      const std::pair<double, int>& worst = at_first ? r0 : r1;
      core = worst.first;
      where = c.worst_at[at_first ? a0 : a1][static_cast<std::size_t>(worst.second)].where;
    }
    Extra extra = {{"scored_samples_angle0", static_cast<double>(n0)}, {"scored_samples_angle15", static_cast<double>(n1)},
                   {"ratio_angle0", r0.first}, {"ratio_angle15", r1.first}};
    for (int q = 0; q < kQuantities; ++q) {
      const std::size_t n = static_cast<std::size_t>(q);
      const double v0 = c.worst_at[a0][n].value, v1 = c.worst_at[a1][n].value;
      extra.push_back({kQuantityName[n], !both || std::isnan(v0) || std::isnan(v1) ? kNaN : std::max(v0, v1)});
    }
    const std::string missing = n0 == 0 && n1 == 0 ? "0 and at 15 degrees" : n0 == 0 ? "0 degrees" : "15 degrees";
    rows.Judge("cap.finer.core", both && core <= 1.0, core, 1.0, "<=", "gate",
               "the finer run (section 16), at 0 and at 15 degrees alone (DECISIONS.md item 38)",
               Note(both ? "largest of the seven differences, each over its limit, over the scored samples at 0 and at 15 degrees, the "
                           "sector left out: " + c.label
                         : "no sample is scored at " + missing + " (definition 7): " + c.label),
               where, Since(t0), extra);

    Unresolved("cap.unresolved.finer.", c, {"fine", "finer"}, "the finer comparison (item 38)");
  }

  // ---- rows of the second reading of the front (item 40, part B; reading ae) --
  // An arm that a row of the second reading reads must have been written with
  // the half-angle of item 40: its table has the seven columns, and its
  // largest normal2_points is 2k + 1, where k is the number of column widths
  // that fit into the half-angle.  Otherwise an exception, which makes the
  // rows that read the arm ERROR.
  void RequireSecond(const ArmData& a) const {
    Require(a.has_second, a.label + ": tracks/surfaces.tsv has not the seven columns of the second reading; the archive was not "
                                    "written with the second reading of DECISIONS.md item 40");
    const std::vector<double>& theta = a.grid.theta_face_rad;
    const double width = (theta.back() - theta.front()) / static_cast<double>(a.nt);
    for (std::size_t j = 0; j < a.nt; ++j)
      Require(std::fabs((theta[j + 1] - theta[j]) - width) <= kSecondUniformColumns * width,
              a.label + ": the columns are not of one width, so the number of samples of the second normal cannot be checked");
    const long k = static_cast<long>(std::floor(kSecondHalfAngleDeg * kPi / 180.0 * (1.0 + kSecondAngleTolerance) / width));
    Require(a.largest_second_points == 2 * k + 1,
            a.label + ": the largest normal2_points is " + std::to_string(a.largest_second_points) + " and not " +
                std::to_string(2 * k + 1) + "; the archive was not written with the half-angle " + Number17(kSecondHalfAngleDeg) +
                " degrees of DECISIONS.md item 40");
  }
  // The comparison of two arms for the rows of the second reading.
  Comparison SecondPair(const std::string& test_case, const std::string& reference_case) {
    const ArmData& test = campaign.Arm(test_case, "full");
    const ArmData& reference = campaign.Arm(reference_case, "full");
    RequireSecond(test);
    RequireSecond(reference);
    return Compare(test, Samples(test), reference, Samples(reference));
  }
  // What every row of the second reading reports beside its value: the
  // scored samples, those that lack the second reading, and the latter per
  // run by reason.
  static Extra SecondExtra(const Comparison& c) {
    Extra extra = {{"scored_samples", static_cast<double>(c.scored)}, {"missing_second_samples", static_cast<double>(c.missing2)}};
    static const char* const kRun[2] = {"missing.test_run.", "missing.reference_run."};
    for (std::size_t run = 0; run < 2; ++run)
      for (const auto& reason : c.missing2_reasons[run]) extra.push_back({kRun[run] + reason.first, static_cast<double>(reason.second)});
    return extra;
  }
  static std::string SecondMissingText(const Comparison& c) {
    return c.missing2 == 0 ? std::string()
                           : "; " + std::to_string(c.missing2) + " scored samples lack the second reading on a run, which fails the row";
  }
  // The three rows <prefix><quantity>.r2 of one comparison.
  void SecondRows(const std::string& prefix, const Comparison& c) {
    const bool any = c.scored > 0;
    for (std::size_t slot = 0; slot < kSecondQuantity.size(); ++slot) {
      const std::size_t q = kSecondQuantity[slot];
      const Worst& w = c.worst2[slot];
      const bool has = w.count > 0;
      Extra extra = SecondExtra(c);
      extra.push_back({"first_reading", any ? c.worst[q].value : kNaN});
      rows.Judge(prefix + kQuantityName[q] + ".r2", any && c.missing2 == 0 && has && w.value <= kQuantityGate[q], has ? w.value : kNaN,
                 kQuantityGate[q], "<=", kQuantityUnit[q],
                 "the finer run (section 16), with the second reading of the front (DECISIONS.md item 40)",
                 Note(any ? std::string("largest difference over the scored samples at the fixed angles, ") + kSecondText[slot] + ": " +
                                c.label + SecondMissingText(c)
                          : "no sample is scored at any angle (definition 7): " + c.label),
                 w.where, Since(t0), extra);
    }
  }
  // The seven differences of a composite row of the second reading, for its
  // additional records.
  static void SecondComponents(const Comparison& c, Extra* extra) {
    for (std::size_t q = 0; q < kQuantities; ++q) {
      const int slot = SecondSlot(q);
      if (slot < 0) {
        extra->push_back({kQuantityName[q], c.worst[q].value});
      } else {
        const Worst& w = c.worst2[static_cast<std::size_t>(slot)];
        extra->push_back({std::string(kQuantityName[q]) + ".r2", w.count > 0 ? w.value : kNaN});
      }
    }
  }
  void SecondBase() {
    SecondRows("cap.u16.", SecondPair("localized-mid", "localized-fine"));
  }
  // The row `row` (.r2) of one variation: Variation() with the three
  // differences taken from the second reading.
  void SecondVariation(const char* row, const char* test_case, bool with_sector, const char* what) {
    const Comparison c = SecondPair(test_case, "localized-fine");
    const bool any = c.scored > 0;
    const double normalized = c.Normalized2(with_sector);
    Extra extra = SecondExtra(c);
    extra.push_back({"sector_inventory", c.sector_inventory.value});
    SecondComponents(c, &extra);
    rows.Judge(row, any && c.missing2 == 0 && normalized <= 1.0, any ? normalized : kNaN, 1.0, "<=", "gate",
               "the unchanged localized run on the fine mesh (section 16), with the second reading of the front (DECISIONS.md item 40)",
               Note(any ? std::string("largest of the seven differences, each over its limit, with the normal speed, the compression and "
                                      "the obliquity taken from the second reading") +
                              (with_sector ? ", the sector included" : ", the sector left out (second addition to reading y)") + "; " +
                              what + ": " + c.label + SecondMissingText(c)
                        : "no sample is scored at any angle (definition 7): " + c.label),
               "", Since(t0), extra);
  }
  // The four rows of the finer comparison with the second reading.
  void SecondFiner() {
    const Comparison c = SecondPair("localized-fine", "localized-finer");
    SecondRows("cap.finer.", c);

    // cap.finer.core.r2: cap.finer.core with the three differences taken
    // from the second reading.  FAIL when either angle has no scored sample,
    // and when a scored sample of the comparison lacks the second reading.
    const std::size_t a0 = kCoreAngles[0], a1 = kCoreAngles[1];
    const long n0 = c.scored_at[a0], n1 = c.scored_at[a1];
    const std::pair<double, int> r0 = c.NormalizedAt2(a0), r1 = c.NormalizedAt2(a1);
    const bool both = n0 > 0 && n1 > 0;
    double core = kNaN;
    std::string where;
    if (both) {
      // The larger of the two ratios; one that is not a number decides.
      const bool at_first = std::isnan(r0.first) || (!std::isnan(r1.first) && r0.first >= r1.first);
      const std::pair<double, int>& worst = at_first ? r0 : r1;
      core = worst.first;
      where = c.RecordAt2(at_first ? a0 : a1, static_cast<std::size_t>(worst.second)).where;
    }
    Extra extra = SecondExtra(c);
    extra.push_back({"scored_samples_angle0", static_cast<double>(n0)});
    extra.push_back({"scored_samples_angle15", static_cast<double>(n1)});
    extra.push_back({"missing_second_samples_angle0", static_cast<double>(c.missing2_at[a0])});
    extra.push_back({"missing_second_samples_angle15", static_cast<double>(c.missing2_at[a1])});
    extra.push_back({"ratio_angle0", r0.first});
    extra.push_back({"ratio_angle15", r1.first});
    for (std::size_t q = 0; q < kQuantities; ++q) {
      const Worst& w0 = c.RecordAt2(a0, q);
      const Worst& w1 = c.RecordAt2(a1, q);
      const bool second = SecondSlot(q) >= 0;
      const bool exists = both && !(second && (w0.count == 0 || w1.count == 0)) && !std::isnan(w0.value) && !std::isnan(w1.value);
      extra.push_back({std::string(kQuantityName[q]) + (second ? ".r2" : ""), exists ? std::max(w0.value, w1.value) : kNaN});
    }
    const std::string missing = n0 == 0 && n1 == 0 ? "0 and at 15 degrees" : n0 == 0 ? "0 degrees" : "15 degrees";
    rows.Judge("cap.finer.core.r2", both && c.missing2 == 0 && core <= 1.0, core, 1.0, "<=", "gate",
               "the finer run (section 16), at 0 and at 15 degrees alone (DECISIONS.md item 38), with the second reading of the front "
               "(DECISIONS.md item 40)",
               Note(both ? "largest of the seven differences, each over its limit, over the scored samples at 0 and at 15 degrees, the "
                           "sector left out, with the normal speed, the compression and the obliquity taken from the second reading: " +
                               c.label + SecondMissingText(c)
                         : "no sample is scored at " + missing + " (definition 7): " + c.label),
               where, Since(t0), extra);
  }

  // ---- diagnostics of the second reading (no vote; prefix cap.r2.) -----------
  // cap.r2.<pair>.angle<A>: one comparison angle by angle.  The value is the
  // largest of the three differences of the second reading at the angle,
  // each over its limit; the three differences of both readings are in the
  // additional records (obliquity in degrees, the others relative).
  void SecondAngles(const std::string& pair, const std::string& test_case, const std::string& reference_case) {
    const Comparison c = SecondPair(test_case, reference_case);
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      double ratio = kNaN;
      std::string where = "no scored sample has the second reading on both runs";
      Extra extra = {{"scored_samples", static_cast<double>(c.scored_at[n])},
                     {"missing_second_samples", static_cast<double>(c.missing2_at[n])}};
      for (std::size_t slot = 0; slot < kSecondQuantity.size(); ++slot) {
        const std::size_t q = kSecondQuantity[slot];
        const Worst& w = c.worst2_at[n][slot];
        const double value = w.count > 0 ? w.value : kNaN;
        extra.push_back({std::string(kQuantityName[q]) + ".r2", value});
        extra.push_back({kQuantityName[q], c.scored_at[n] > 0 ? c.worst_at[n][q].value : kNaN});
        if (w.count > 0 && !(value / kQuantityGate[q] <= ratio)) {
          ratio = value / kQuantityGate[q];
          where = w.where;
        }
      }
      rows.Diagnostic("cap.r2." + pair + ".angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), ratio, "gate",
                      Note("largest of the three differences of the second reading of the front at this fixed angle, each over its "
                           "limit: " + c.label + "; " + where),
                      Since(t0), extra);
    }
  }
  // Calls body(n, k, kr) for every fixed angle n and every pair of cuts, k of
  // `test` and kr of `reference`, at an output time both runs have and at
  // which the sample of the first reading is scored on both.
  template <class Body>
  void ForScored(const ArmData& test, const ArmData& reference, const Body& body) {
    const ArmSamples& on_test = Samples(test);
    const ArmSamples& on_reference = Samples(reference);
    std::map<long long, std::size_t> reference_cut;  // time in microseconds -> ordinal
    for (std::size_t k = 0; k < reference.cuts; ++k) reference_cut[std::llround(reference.time_s[k] * 1e6)] = k;
    for (std::size_t k = 0; k < test.cuts; ++k) {
      const auto match = reference_cut.find(std::llround(test.time_s[k] * 1e6));
      if (match == reference_cut.end()) continue;
      for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
        if (on_test.at[k][n].status == CapSampleStatus::scored && on_reference.at[match->second][n].status == CapSampleStatus::scored)
          body(n, k, match->second);
    }
  }
  // Mean and largest magnitude of a number over the samples of one angle.
  struct SecondMean {
    double sum = 0.0, largest = 0.0;
    long count = 0, missing = 0;
    void Add(double v) {
      sum += v;
      largest = std::max(largest, std::fabs(v));
      ++count;
    }
    double Mean() const { return count > 0 ? sum / static_cast<double>(count) : kNaN; }
    Extra Records() const {
      return {{"samples", static_cast<double>(count)}, {"largest_magnitude", count > 0 ? largest : kNaN},
              {"missing_second_samples", static_cast<double>(missing)}};
    }
  };
  // cap.r2.fitted_over_jump.<mesh>.angle<A>: on one run of a comparison
  // (`of_reference` chooses which), over the scored samples of the angle, the
  // mean of the fitted compression over compression_jump, less one.
  void FittedOverJump(const char* mesh, const std::string& test_case, const std::string& reference_case, bool of_reference) {
    const ArmData& test = campaign.Arm(test_case, "full");
    const ArmData& reference = campaign.Arm(reference_case, "full");
    RequireSecond(test);
    RequireSecond(reference);
    const ArmSamples& on = Samples(of_reference ? reference : test);
    std::array<SecondMean, kAnglesDeg.size()> mean;
    ForScored(test, reference, [&](std::size_t n, std::size_t k, std::size_t kr) {
      const std::size_t cut = of_reference ? kr : k;
      const double fitted = on.at[cut][n].compression, jump = on.second[cut][n].compression;
      if (!on.second_missing[cut][n].empty() || !std::isfinite(fitted) || !(jump > 0.0)) {
        ++mean[n].missing;
        return;
      }
      mean[n].Add(fitted / jump - 1.0);
    });
    const std::string label = (of_reference ? reference : test).label;
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
      rows.Diagnostic(std::string("cap.r2.fitted_over_jump.") + mesh + ".angle" + std::to_string(static_cast<int>(kAnglesDeg[n])),
                      mean[n].Mean(), "1",
                      Note("mean of the fitted compression over the compression of the ideal jump, less one, on " + label +
                           ", over the samples of this angle that are scored in the comparison " + test.label + " against " +
                           reference.label + "; the largest magnitude is in the additional records"),
                      Since(t0), mean[n].Records());
  }
  // cap.r2.extrapolated.angle<A>: over the scored samples of the finer
  // comparison, the mean of (2 X_finer - X_fine) over compression_jump of the
  // finer run, less one, X being the fitted compression: the first-order
  // extrapolation of the fitted compression from the two finest meshes.
  void Extrapolated() {
    const ArmData& fine = campaign.Arm("localized-fine", "full");
    const ArmData& finer = campaign.Arm("localized-finer", "full");
    RequireSecond(fine);
    RequireSecond(finer);
    const ArmSamples& on_fine = Samples(fine);
    const ArmSamples& on_finer = Samples(finer);
    std::array<SecondMean, kAnglesDeg.size()> mean;
    ForScored(fine, finer, [&](std::size_t n, std::size_t k, std::size_t kr) {
      const double x_fine = on_fine.at[k][n].compression, x_finer = on_finer.at[kr][n].compression;
      const double jump = on_finer.second[kr][n].compression;
      if (!on_finer.second_missing[kr][n].empty() || !std::isfinite(x_fine) || !std::isfinite(x_finer) || !(jump > 0.0)) {
        ++mean[n].missing;
        return;
      }
      mean[n].Add((2.0 * x_finer - x_fine) / jump - 1.0);
    });
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n)
      rows.Diagnostic("cap.r2.extrapolated.angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), mean[n].Mean(), "1",
                      Note("mean of (2 X_finer - X_fine) over the compression of the ideal jump of " + finer.label +
                           ", less one, X being the fitted compression of " + finer.label + " and of " + fine.label +
                           ", over the scored samples of this angle in the finer comparison; the largest magnitude is in the "
                           "additional records"),
                      Since(t0), mean[n].Records());
  }

  // cap.angle.<pair>.angle<A> (no vote; item 38): one comparison angle by
  // angle.  The value is the largest of the seven differences at the angle,
  // each over its limit; the differences themselves are in the extras
  // (obliquity in degrees, the others relative).
  void Angles(const std::string& pair, const Comparison& c) {
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      const std::pair<double, int> ratio = c.NormalizedAt(n);
      Extra extra = {{"scored_samples", static_cast<double>(c.scored_at[n])}, {"first_scored_s", c.first_scored_s[n]}};
      for (int q = 0; q < kQuantities; ++q)
        extra.push_back({kQuantityName[static_cast<std::size_t>(q)], c.scored_at[n] > 0 ? c.worst_at[n][static_cast<std::size_t>(q)].value : kNaN});
      rows.Diagnostic("cap.angle." + pair + ".angle" + std::to_string(static_cast<int>(kAnglesDeg[n])), ratio.first, "gate",
                      Note("largest of the seven differences at this fixed angle, each over its limit, the sector left out: " + c.label +
                           (ratio.second >= 0 ? "; " + c.worst_at[n][static_cast<std::size_t>(ratio.second)].where : "; no scored sample")),
                      Since(t0), extra);
    }
  }

  // cap.order.angle<A>.<quantity> (no vote; item 38; reading ad): the three
  // meshes 512x128, 1,024x256 and 2,048x512 of the localized drive, coupled
  // arm.  Over the output times at which the sample of the angle is scored on
  // all three runs:
  //   m1 = mean of (mid - fine) / fine,   m2 = mean of (fine - finer) / finer,
  // both with their signs, and the value log2(|m1| / |m2|).  With a mesh
  // width halved from one run to the next this is the observed order of
  // convergence where m1 and m2 have the same sign; it has no value when no
  // such output exists or a mean is zero or not finite.
  void Orders() {
    const ArmData& mid = campaign.Arm("localized-mid", "full");
    const ArmData& fine = campaign.Arm("localized-fine", "full");
    const ArmData& finer = campaign.Arm("localized-finer", "full");
    const ArmSamples& on_mid = Samples(mid);
    const ArmSamples& on_fine = Samples(fine);
    const ArmSamples& on_finer = Samples(finer);
    const auto ordinals = [](const ArmData& a) {
      std::map<long long, std::size_t> at;  // time in microseconds -> ordinal
      for (std::size_t k = 0; k < a.cuts; ++k) at[std::llround(a.time_s[k] * 1e6)] = k;
      return at;
    };
    const std::map<long long, std::size_t> fine_at = ordinals(fine), finer_at = ordinals(finer);
    struct Field {
      const char* name;
      double CapSample::*value;  // front radius [m], normal speed [m/s], compression [1]
    };
    static const Field kFields[] = {{"front_radius", &CapSample::front_radius_m},
                                    {"normal_speed", &CapSample::normal_speed_m_s},
                                    {"compression", &CapSample::compression}};
    for (std::size_t n = 0; n < kAnglesDeg.size(); ++n) {
      for (const Field& field : kFields) {
        double sum1 = 0.0, sum2 = 0.0, first_s = kNaN, last_s = kNaN;
        long outputs = 0;
        for (std::size_t k = 0; k < mid.cuts; ++k) {
          const long long key = std::llround(mid.time_s[k] * 1e6);
          const auto kf = fine_at.find(key), kr = finer_at.find(key);
          if (kf == fine_at.end() || kr == finer_at.end()) continue;
          const CapSample& a = on_mid.at[k][n];
          const CapSample& b = on_fine.at[kf->second][n];
          const CapSample& c = on_finer.at[kr->second][n];
          if (a.status != CapSampleStatus::scored || b.status != CapSampleStatus::scored || c.status != CapSampleStatus::scored) continue;
          const double va = a.*(field.value), vb = b.*(field.value), vc = c.*(field.value);
          sum1 += (va - vb) / vb;
          sum2 += (vb - vc) / vc;
          if (outputs == 0) first_s = mid.time_s[k];
          last_s = mid.time_s[k];
          ++outputs;
        }
        const double mean1 = outputs > 0 ? sum1 / static_cast<double>(outputs) : kNaN;
        const double mean2 = outputs > 0 ? sum2 / static_cast<double>(outputs) : kNaN;
        const bool defined = outputs > 0 && std::isfinite(mean1) && std::isfinite(mean2) && mean1 != 0.0 && mean2 != 0.0;
        rows.Diagnostic("cap.order.angle" + std::to_string(static_cast<int>(kAnglesDeg[n])) + "." + field.name,
                        defined ? std::log2(std::fabs(mean1) / std::fabs(mean2)) : kNaN, "1",
                        Note(std::string("base-2 logarithm of |m1| / |m2|: m1 is the mean of (localized-mid - localized-fine) / "
                                         "localized-fine and m2 the mean of (localized-fine - localized-finer) / localized-finer of this "
                                         "quantity at this fixed angle, with their signs, over the outputs at which the sample is scored "
                                         "on all three runs (coupled arms); an order of convergence only where m1 and m2 have the same "
                                         "sign") +
                             (outputs > 0 ? "" : "; no output is scored on all three runs")),
                        Since(t0),
                        {{"outputs", static_cast<double>(outputs)}, {"mean_mid_fine", mean1}, {"mean_fine_finer", mean2},
                         {"same_sign", defined ? ((mean1 > 0.0) == (mean2 > 0.0) ? 1.0 : 0.0) : kNaN}, {"first_s", first_s},
                         {"last_s", last_s}});
      }
    }
  }

  void Variation(const char* row, const char* test_case, bool with_sector, const char* what) {
    const Comparison c = Pair(test_case, "full", "localized-fine", "full");
    const bool any = c.scored > 0;
    const double normalized = c.Normalized(with_sector);
    Extra extra = {{"scored_samples", static_cast<double>(c.scored)}, {"sector_inventory", c.sector_inventory.value}};
    for (int q = 0; q < kQuantities; ++q) extra.push_back({kQuantityName[static_cast<std::size_t>(q)], c.worst[static_cast<std::size_t>(q)].value});
    rows.Judge(row, any && normalized <= 1.0, any ? normalized : kNaN, 1.0, "<=", "gate", "the unchanged localized run on the fine mesh (section 16)",
               Note(any ? std::string("largest of the seven differences, each over its limit") +
                              (with_sector ? ", the sector included" : ", the sector left out (second addition to reading y)") + "; " +
                              what + ": " + c.label
                        : "no sample is scored at any angle (definition 7): " + c.label),
               "", Since(t0), extra);
  }

  void UniformNull() {
    const Comparison c = Pair("uniform-fine", "columns", "uniform-fine", "full");
    const bool any = c.scored > 0;
    const double normalized = c.Normalized(true);
    Extra extra = {{"scored_samples", static_cast<double>(c.scored)}, {"sector_inventory", c.sector_inventory.value}};
    for (int q = 0; q < kQuantities; ++q) extra.push_back({kQuantityName[static_cast<std::size_t>(q)], c.worst[static_cast<std::size_t>(q)].value});
    for (const char* mesh : {"uniform-mid", "uniform-coarse"}) {
      const Comparison coarser = Pair(mesh, "columns", mesh, "full");
      extra.push_back({std::string(mesh) + "_normalized", coarser.scored > 0 ? coarser.Normalized(true) : kNaN});
    }
    rows.Judge("columns.uniform_null.shock", any && normalized <= 1.0, any ? normalized : kNaN, 1.0, "<=", "gate",
               "the coupled arm of the same run: a uniform drive has no lateral gradient (section 2)",
               Note(any ? "largest of the seven differences, each over its limit, matched columns against the coupled cap with the uniform "
                          "drive on the fine mesh, the sector included: " + c.label
                        : "no sample is scored at any angle: " + c.label),
               "", Since(t0), extra);
  }

  // ---- rows and diagnostics of the shock-front switch (item 35) ----------------------
  // A counter of an arm in the manifest of its case; throws when the key is
  // missing or is not a count.
  double ManifestCount(const std::string& name, const std::string& key) {
    const auto& manifest = campaign.Manifest(name);
    const auto it = manifest.find(key);
    Require(it != manifest.end(), "the manifest of case " + name + " has no " + key);
    const long value = TableIndex(it->second);
    Require(value >= 0, "the manifest of case " + name + " has a negative " + key);
    return static_cast<double>(value);
  }
  // The name of a case as a part of a row name ('-' becomes '_').
  static std::string RowPart(std::string name) {
    std::replace(name.begin(), name.end(), '-', '_');
    return name;
  }
  const OddEven& Alternation(const ArmData& a) {
    auto it = odd_even.find(a.label);
    if (it == odd_even.end()) it = odd_even.emplace(a.label, MeasureOddEven(a, a.run.drive == "uniform")).first;
    return it->second;
  }

  // cap.zero_drive.no_switch: the faces that the switch gave the two-wave
  // flux over the whole run of the six arms without drive.
  void ZeroDriveSwitch() {
    double faces = 0.0, marked = 0.0;
    long arms = 0;
    std::string where;
    for (const Case& c : campaign.cases()) {
      if (c.drive != "none") continue;
      // The count means something only when the switch was on in the run.
      const auto& manifest = campaign.Manifest(c.name);
      const auto stated = manifest.find("shock_switch");
      Require(stated != manifest.end() && stated->second == "pressure-jump-1",
              "the manifest of case " + c.name + " does not record shock_switch=pressure-jump-1");
      for (const std::string& arm : c.Arms()) {
        campaign.Arm(c.name, arm);  // the case must be complete and its archive readable
        const double arm_faces = ManifestCount(c.name, arm + "_shock_faces");
        if (arm_faces > 0.0 && where.empty()) where = c.name + "/" + arm;
        faces += arm_faces;
        marked += ManifestCount(c.name, arm + "_shock_cells");
        ++arms;
      }
    }
    Require(arms > 0, "the matrix has no case without drive");
    rows.Judge("cap.zero_drive.no_switch", faces == 0.0, faces, 0.0, "==", "faces",
               "the quiet wind holds no strong shock (DECISIONS.md item 35)",
               Note("faces that took the two-wave flux of the shock-front switch, summed over the two stage evaluations of every "
                    "accepted step, drive none, both arms, three meshes; from the counters of the run manifests"),
               where, Since(t0), {{"arms", static_cast<double>(arms)}, {"marked_cells", marked}});
  }

  // cap.front.odd_even: the measure of definition 1, largest over the ten
  // voting arms and their outputs.
  void OddEvenRow() {
    static const char* const kVotingCases[] = {"localized-coarse",       "localized-mid",          "localized-phase",
                                               "localized-fine",         "localized-fine-halfcfl", "localized-fine-cadence",
                                               "localized-fine-extended", "uniform-coarse",        "uniform-mid",
                                               "uniform-fine"};
    double largest = kNaN;
    std::string where, without_late;
    long voting = 0;
    Extra extra;
    for (const char* name : kVotingCases) {
      const OddEven& m = Alternation(campaign.Arm(name, "full"));
      extra.push_back({RowPart(name), m.largest});
      voting += m.voting;
      if (m.late_voting == 0) without_late += (without_late.empty() ? "" : ", ") + std::string(name);
      if (m.voting > 0 && !(m.largest <= largest)) {
        largest = m.largest;
        where = m.where;
      }
    }
    extra.push_back({"voting_outputs", static_cast<double>(voting)});
    const bool met = without_late.empty() && largest <= kGateOddEven;
    rows.Judge("cap.front.odd_even", met, largest, kGateOddEven, "<=", "1",
               "a front without an alternation from column to column (DECISIONS.md item 35, definition 1)",
               Note(std::string("largest root mean square of the fourth difference of the density across five columns over 16 times "
                                "the density, in the rows behind the steepest pressure drop, over the outputs that vote; coupled arm "
                                "of the seven localized cases (columns below 20 degrees) and of the three uniform cases (every column)") +
                    (without_late.empty() ? std::string()
                                          : "; NOT MET whatever the value: no output at or after 5,400 s votes in " + without_late)),
               where, Since(t0), extra);
  }

  // cap.finer.odd_even (item 38): the measure of definition 1 of item 35 on
  // the one arm of the finer mesh, with the gate of cap.front.odd_even.  The
  // row cap.front.odd_even keeps its ten voting arms.
  void FinerOddEven() {
    const OddEven& m = Alternation(campaign.Arm("localized-finer", "full"));
    const bool met = m.late_voting > 0 && m.largest <= kGateOddEven;
    rows.Judge("cap.finer.odd_even", met, m.largest, kGateOddEven, "<=", "1",
               "a front without an alternation from column to column (DECISIONS.md item 35, definition 1; item 38)",
               Note(std::string("largest root mean square of the fourth difference of the density across five columns over 16 times "
                                "the density, in the rows behind the steepest pressure drop, over the outputs that vote; coupled arm "
                                "of localized-finer, columns below 20 degrees") +
                    (m.late_voting > 0 ? std::string() : "; NOT MET whatever the value: no output at or after 5,400 s votes")),
               m.where, Since(t0),
               {{"voting_outputs", static_cast<double>(m.voting)}, {"late_voting_outputs", static_cast<double>(m.late_voting)},
                {"first_voting_s", m.first_voting_s}, {"last_voting_s", m.last_voting_s},
                {"cells_at_largest", static_cast<double>(m.cells_at_largest)}});
  }

  // Diagnostics cap.switch.* of one coupled arm and, for the uniform drive,
  // the difference of the marks between its two arms.
  void SwitchDiagnostics() {
    for (const Case& c : campaign.cases()) {
      if (c.drive == "none") continue;
      const std::string prefix = "cap.switch." + RowPart(c.name) + ".";
      const ArmData& a = campaign.Arm(c.name, "full");
      const double solves = ManifestCount(c.name, "full_face_solves"), faces = ManifestCount(c.name, "full_shock_faces");
      rows.Diagnostic(prefix + "faces_share", solves > 0.0 ? faces / solves : kNaN, "1",
                      Note("faces that took the two-wave flux of the switch over the Riemann problems of the accepted steps, coupled "
                           "arm, whole run (counters of the manifest)"),
                      Since(t0), {{"shock_faces", faces}, {"face_solves", solves}, {"shock_cells", ManifestCount(c.name, "full_shock_cells")},
                                  {"switch_stated", c.shock_switch ? 1.0 : 0.0}});
      const OddEven& m = Alternation(a);
      rows.Diagnostic(prefix + "odd_even", m.largest, "1",
                      Note("the odd-even measure of definition 1 of item 35 of this arm, largest over its voting outputs" +
                           (m.voting > 0 ? ": " + m.where : std::string(": no output votes"))),
                      Since(t0), {{"voting_outputs", static_cast<double>(m.voting)}, {"late_voting_outputs", static_cast<double>(m.late_voting)},
                                  {"first_voting_s", m.first_voting_s}, {"last_voting_s", m.last_voting_s}});
      if (!c.shock_switch) continue;  // no mark exists without the switch
      const SwitchUse u = MeasureSwitchUse(a);
      rows.Diagnostic(prefix + "marked_per_front_column", u.fronts > 0 ? static_cast<double>(u.front_window_cells) / static_cast<double>(u.fronts) : kNaN,
                      "cells",
                      Note("cells with flag bit 5 within 8 rows of the cell of a valid tracked front, per such front, over all cuts"),
                      Since(t0), {{"valid_fronts", static_cast<double>(u.fronts)}, {"first_marked_s", u.first_marked_s},
                                  {"largest_cell_share", u.largest_cell_share}});
      rows.Diagnostic(prefix + "front_cell_marked_share", u.fronts > 0 ? static_cast<double>(u.fronts_marked) / static_cast<double>(u.fronts) : kNaN,
                      "1", Note("share of the valid tracked fronts whose own cell has flag bit 5, over all cuts"), Since(t0),
                      {{"valid_fronts", static_cast<double>(u.fronts)}});
      rows.Diagnostic(prefix + "marked_in_mixing_layer", static_cast<double>(u.mixing_largest), "cells",
                      Note("most cells with flag bit 5 and a tag fraction between 0.1 and 0.9 in one cut"), Since(t0),
                      {{"at_s", u.mixing_largest_s}, {"sum_over_cuts", static_cast<double>(u.mixing_total)}});
      if (c.drive == "uniform") {
        // A uniform drive has no dependence on the polar angle, so the two
        // arms should mark the same cells.
        const ArmData& columns = campaign.Arm(c.name, "columns");
        long differ = 0, first_cut = -1;
        for (std::size_t k = 0; k < a.cuts; ++k) {
          const Archive::ArrayPtr full_flags = a.ReadFlags(k), column_flags = columns.ReadFlags(k);
          const std::vector<std::uint32_t>&f = *full_flags->u32(), &g = *column_flags->u32();
          for (std::size_t cell = 0; cell < f.size(); ++cell)
            if ((f[cell] ^ g[cell]) & kFlagShockSwitchBit) {
              if (first_cut < 0) first_cut = static_cast<long>(k);
              ++differ;
            }
        }
        rows.Diagnostic(prefix + "mark_difference", static_cast<double>(differ), "cells",
                        Note("cells whose flag bit 5 differs between the coupled arm and the matched columns, summed over the cuts"),
                        Since(t0), {{"first_cut", static_cast<double>(first_cut)}});
      }
    }
  }

  // Seven diagnostics of one comparison under a prefix.
  void Report(const std::string& prefix, const Comparison& c, const std::string& what) {
    for (int q = 0; q < kQuantities; ++q) {
      const std::size_t n = static_cast<std::size_t>(q);
      rows.Diagnostic(prefix + kQuantityName[n], c.scored > 0 ? c.worst[n].value : kNaN, kQuantityUnit[n],
                      Note(what + ": " + c.label + (c.scored > 0 ? "; " + c.worst[n].where : "; no scored sample")), Since(t0),
                      {{"scored_samples", static_cast<double>(c.scored)}, {"first_scored_s", c.first_scored_any_s},
                       {"last_scored_s", c.last_scored_any_s}, {"sector_inventory", c.sector_inventory.value}});
    }
  }
};

// The predecessors of the campaign (the stop rule of item 30; second
// addition to reading y), in the order of the frozen inventory.
bool IsPredecessor(const std::string& name) {
  static const std::set<std::string> named = {"pulse.reference_qualified.wind",
                                              "wind.constants",
                                              "wind.initial.cell_integrals",
                                              "wind.initial.radial_flux",
                                              "wind.potential_moments",
                                              "wind.heating.cell_integrals",
                                              "pulse.wind.response.subtracted",
                                              "pulse.wind.response.plain",
                                              "columns.suppression",
                                              "columns.lockstep",
                                              "columns.uniform_null.smooth",
                                              "columns.fault.polar_source_kept"};
  if (named.count(name)) return true;
  // The known-answer rows of the second reading are predecessors of the rows
  // of the second reading alone (item 31, reading ae): the stop rule keeps
  // the rows it had.
  if (name.compare(0, 9, "track.r2.") == 0) return false;
  for (const char* prefix : {"boundary.", "quiet.", "cap.deck.", "cap.driver.", "cap.boundary.", "track."})
    if (name.compare(0, std::string(prefix).size(), prefix) == 0) return true;
  return false;
}

// The rows the group has so far, by name (the rows of this test itself
// excluded).
std::map<std::string, JsonValue> GroupRows(const std::string& group_dir, const std::string& own_test) {
  std::map<std::string, JsonValue> found;
  const fs::path rows = fs::path(group_dir) / "rows";
  if (!fs::exists(rows)) return found;
  for (const auto& entry : fs::directory_iterator(rows)) {
    if (entry.path().extension() != ".jsonl" || entry.path().stem() == own_test) continue;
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

// Why the campaign may not be run or scored: the name of the row that holds
// it back and what was found, or two empty strings.  First the stop rule of
// item 30 (every predecessor of the frozen inventory must have a PASS row),
// then the budget rule of the timing pilot (item 30, choice h; reading z).
std::pair<std::string, std::string> HeldBack(const std::string& expected_file, const std::map<std::string, JsonValue>& group) {
  std::istringstream in(ReadFile(expected_file));
  std::string line;
  long listed = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream fields(line);
    std::string name;
    fields >> name;
    if (name == "prefix" || !IsPredecessor(name)) continue;
    ++listed;
    const auto found = group.find(name);
    if (found == group.end()) return {name, "has no row in this group (stop rule of DECISIONS.md item 30)"};
    if (found->second.String("status") != "PASS")
      return {name, "is " + found->second.String("status") + " (stop rule of DECISIONS.md item 30)"};
  }
  Require(listed > 0, "the inventory " + expected_file + " lists no predecessor of the campaign");
  for (const char* name : {"cap.pilot.projected_core_hours", "cap.pilot.projected_GiB"}) {
    const auto found = group.find(name);
    if (found == group.end()) return {name, "has no row in this group: the timing pilot precedes the campaign (item 20, term 7)"};
    if (found->second.String("reason").compare(0, 13, "NOT THE PILOT") == 0) return {name, "is not the pilot of item 30"};
    const JsonValue* extra = found->second.Get("extra");
    if (!extra || extra->Number("within_budget") != 1.0)
      return {name, "projects " + Number17(found->second.Number("measured")) + " " + found->second.String("unit") +
                        ", outside the budget of item 30: the projection is reported and the owner decides"};
  }
  return {std::string(), std::string()};
}

// The predecessors of the rows of the second reading (item 40, parts C and
// D; item 31, reading ae): the eight known-answer rows of the tracker and the
// rows of the plane shock, on both of its meshes for cap.u16.*.r2
// (`with_512`) and on 1,024x256 alone for cap.finer.*.r2.  The plane shock
// is the one of DECISIONS.md item 44 (rows wall.*, tests/test_solar_wall.cpp),
// which replaced that of part D (rows incline.*) on 25 December 2026.
std::vector<std::string> SecondPredecessors(bool with_512) {
  std::vector<std::string> names = {"track.r2.normal",          "track.r2.speed",          "track.r2.compression",
                                    "track.r2.obliquity",       "track.r2.inclined.normal", "track.r2.inclined.speed",
                                    "track.r2.inclined.compression", "track.r2.inclined.obliquity"};
  for (const char* mesh : {"512x128", "1024x256"}) {
    if (!with_512 && std::string(mesh) == "512x128") continue;
    for (const char* quantity : {"front_radius", "normal_speed", "compression"})
      names.push_back(std::string("wall.") + mesh + "." + quantity);
  }
  return names;
}
// The first of `names` without a PASS row in the group, with what is wrong
// with it; two empty strings when every one has passed.
std::pair<std::string, std::string> FirstNotPassed(const std::vector<std::string>& names, const std::map<std::string, JsonValue>& group) {
  for (const std::string& name : names) {
    const auto found = group.find(name);
    if (found == group.end()) return {name, "has no row in this group (DECISIONS.md item 40; item 31, reading ae)"};
    if (found->second.String("status") != "PASS")
      return {name, "is " + found->second.String("status") + " (DECISIONS.md item 40; item 31, reading ae)"};
  }
  return {std::string(), std::string()};
}

// The eleven rows of the second reading by comparison.
const std::vector<std::string>& SecondBaseRows() {
  static const std::vector<std::string> names = {"cap.u16.normal_speed.r2", "cap.u16.compression.r2", "cap.u16.obliquity.r2"};
  return names;
}
const std::vector<std::string>& SecondFinerRows() {
  static const std::vector<std::string> names = {"cap.finer.normal_speed.r2", "cap.finer.compression.r2", "cap.finer.obliquity.r2",
                                                 "cap.finer.core.r2"};
  return names;
}

const std::vector<std::string>& VotingRows() {
  static const std::vector<std::string> names = {
      "cap.zero_drive.preserved", "cap.zero_drive.no_tag",   "cap.ledger",           "cap.sector35.ledger",  "cap.ct_drift",
      "cap.heating.integral",     "cap.tag.bounds",          "cap.outflow.no_incoming", "cap.ordering",       "cap.sheath.moving_volume",
      "cap.u16.front_radius",     "cap.u16.contact_radius",  "cap.u16.normal_speed", "cap.u16.compression",  "cap.u16.obliquity",
      "cap.u16.sheath_inventory", "cap.u16.thickness",       "cap.u16.separation",   "cap.u16.face_phase",   "cap.u16.timestep",
      "cap.u16.cadence",          "cap.u16.outer_extension", "columns.uniform_null.shock", "cap.zero_drive.no_switch",
      "cap.front.odd_even",
      // The finer comparison (item 38).
      "cap.finer.front_radius",   "cap.finer.contact_radius", "cap.finer.normal_speed", "cap.finer.compression",
      "cap.finer.obliquity",      "cap.finer.sheath_inventory", "cap.finer.thickness", "cap.finer.separation",
      "cap.finer.core_samples",   "cap.finer.core",          "cap.finer.odd_even",
      // The second reading of the front (item 40).
      "cap.u16.normal_speed.r2",  "cap.u16.compression.r2",  "cap.u16.obliquity.r2",  "cap.u16.face_phase.r2",
      "cap.u16.timestep.r2",      "cap.u16.cadence.r2",      "cap.u16.outer_extension.r2",
      "cap.finer.normal_speed.r2", "cap.finer.compression.r2", "cap.finer.obliquity.r2", "cap.finer.core.r2"};
  return names;
}

// --sizes: replaces the mesh of the levels named in `text`, which reads
// LEVEL=NRxNTHETA[,LEVEL=NRxNTHETA...] with LEVEL one of coarse, mid, fine,
// phase, finer.  False when the text is not of that form.  It exists for the
// development matrix alone, to rehearse the scorer on archives that already
// exist (item 31, reading ad).
bool SetSizes(const std::string& text, Matrix* m) {
  if (text.empty()) return false;
  std::stringstream in(text);
  std::string item;
  while (std::getline(in, item, ',')) {
    const std::size_t equals = item.find('=');
    const std::size_t times = equals == std::string::npos ? std::string::npos : item.find('x', equals);
    if (times == std::string::npos) return false;
    const std::string level = item.substr(0, equals), nr_text = item.substr(equals + 1, times - equals - 1), nt_text = item.substr(times + 1);
    const auto count = [](const std::string& token) -> long {
      if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos || token.size() > 7) return -1;
      return std::strtol(token.c_str(), nullptr, 10);
    };
    const long nr = count(nr_text), nt = count(nt_text);
    if (nr < 1 || nt < 1) return false;
    Size* size = level == "coarse" ? &m->coarse
                 : level == "mid" ? &m->mid
                 : level == "fine" ? &m->fine
                 : level == "phase" ? &m->phase
                 : level == "finer" ? &m->finer
                 : nullptr;
    if (!size) return false;
    *size = {static_cast<int>(nr), static_cast<int>(nt)};
  }
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv,
                          {"group-dir", "group", "test-name", "campaign", "expected", "amhd-inspect", "examples", "write-decks", "matrix",
                           "stop-s", "sizes", "amhd-run", "script", "cores"},
                          {"run"});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const char* usage =
      "usage: amhd-test-solar-campaign --write-decks DIR --examples DIR [--matrix development --stop-s T]\n"
      "       amhd-test-solar-campaign --run --group-dir DIR --group solar --campaign DIR --expected FILE --examples DIR\n"
      "                                --amhd-run PROGRAM --script FILE --cores LIST [--matrix development --stop-s T]\n"
      "       amhd-test-solar-campaign --group-dir DIR --group solar --test-name NAME --campaign DIR --expected FILE\n"
      "                                --amhd-inspect PROGRAM [--matrix development --stop-s T]\n"
      "       with --matrix development also: --sizes LEVEL=NRxNTHETA[,...], LEVEL one of coarse, mid, fine, phase, finer\n";
  Matrix matrix;
  const std::string kind = a.get("matrix", "formal");
  if (kind == "development") {
    matrix.development = true;
    matrix.coarse = {64, 16};
    matrix.mid = {128, 32};
    matrix.fine = {256, 64};
    matrix.phase = {193, 49};
    matrix.finer = {512, 128};
    char* end = nullptr;
    const std::string stop = a.get("stop-s");
    matrix.stop_s = std::strtod(stop.c_str(), &end);
    // The stop time must hold a whole number of both output strides.
    if (stop.empty() || *end != '\0' || !(matrix.stop_s >= 60.0) || std::fmod(matrix.stop_s, 60.0) != 0.0) {
      std::cerr << "--matrix development needs --stop-s, a multiple of 60 seconds\n" << usage;
      return 2;
    }
    // Meshes named on the command line replace those of the development
    // matrix (reading ad).  The run matrix of record takes no such option.
    if (a.has("sizes") && !SetSizes(a.get("sizes"), &matrix)) {
      std::cerr << "--sizes needs LEVEL=NRxNTHETA[,LEVEL=NRxNTHETA...]\n" << usage;
      return 2;
    }
  } else if (kind != "formal" || a.has("stop-s") || a.has("sizes")) {
    std::cerr << usage;
    return 2;
  }

  if (a.has("write-decks")) {
    if (a.get("examples").empty()) {
      std::cerr << usage;
      return 2;
    }
    try {
      return WriteDecks(a.get("write-decks"), a.get("examples"), matrix);
    } catch (const std::exception& e) {
      std::cerr << e.what() << '\n';
      return 3;
    }
  }

  if (a.has("run")) {
    // The step that makes the campaign.  It writes no row.
    if (a.get("campaign").empty() || a.get("expected").empty() || a.get("examples").empty() || a.get("amhd-run").empty() ||
        a.get("script").empty() || a.get("cores").empty() || a.get("group-dir").empty()) {
      std::cerr << usage;
      return 2;
    }
    try {
      if (!matrix.development) {
        const std::pair<std::string, std::string> held = HeldBack(a.get("expected"), GroupRows(a.get("group-dir"), "cap-campaign"));
        if (!held.first.empty()) {
          std::cout << "the cap campaign is not run: " << held.first << " " << held.second << '\n';
          return 0;
        }
      }
      const std::string decks = a.get("campaign") + "/decks";
      if (!fs::exists(decks + "/cases.tsv")) WriteDecks(decks, a.get("examples"), matrix);
      const ChildOutcome made =
          RunProgram("/bin/sh", {a.get("script"), a.get("amhd-run"), decks, a.get("campaign"), a.get("cores")},
                     a.get("campaign") + "/campaign-run.log");
      std::cout << made.messages;
      return made.exit_status == 0 ? 0 : 1;
    } catch (const std::exception& e) {
      std::cerr << e.what() << '\n';
      return 3;
    }
  }

  if (a.get("campaign").empty() || a.get("expected").empty() || a.get("amhd-inspect").empty()) {
    std::cerr << usage;
    return 2;
  }
  const std::string test_name = a.get("test-name", "cap-campaign");
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), test_name);
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();

  // The two rules come first: nothing of the campaign is read while a
  // predecessor is open or the pilot is outside its budget.
  std::pair<std::string, std::string> held;
  std::map<std::string, JsonValue> group;
  try {
    group = GroupRows(ctx.value().group_dir(), test_name);
    held = HeldBack(a.get("expected"), group);
  } catch (const std::exception& e) {
    for (const std::string& name : VotingRows()) rows.Error(name, std::string("test infrastructure: ") + e.what());
    return 1;
  }
  if (!held.first.empty() && matrix.development) {
    // The development matrix is not the campaign: the rules are reported and
    // not applied (second addition to reading y).
    std::cout << "development matrix: the campaign would be held back, " << held.first << " " << held.second << '\n';
  } else if (!held.first.empty()) {
    for (const std::string& name : VotingRows())
      rows.Skip(name, "the cap campaign is not run or scored: " + held.first + " " + held.second, held.first);
    return 1;
  }

  Campaign campaign(a.get("campaign"), matrix);
  Scorer scorer{rows, campaign, a.get("amhd-inspect"), ctx.value().group_dir() + "/campaign-scoring", {}, {}, {}};
  fs::create_directories(scorer.scratch);
  RunFamily(rows, {"cap.zero_drive.preserved", "cap.zero_drive.no_tag"}, [&] { scorer.ZeroDrive(); });
  RunFamily(rows, {"cap.ledger", "cap.sector35.ledger"}, [&] { scorer.Ledgers(); });
  RunFamily(rows, {"cap.ct_drift"}, [&] { scorer.Drift(); });
  RunFamily(rows, {"cap.heating.integral"}, [&] { scorer.Heating(); });
  RunFamily(rows, {"cap.tag.bounds"}, [&] { scorer.TagBounds(); });
  RunFamily(rows, {"cap.outflow.no_incoming"}, [&] { scorer.Outflow(); });
  RunFamily(rows, {"cap.ordering"}, [&] { scorer.Ordering(); });
  RunFamily(rows, {"cap.sheath.moving_volume"}, [&] { scorer.MovingVolume(); });
  RunFamily(rows,
            {"cap.u16.front_radius", "cap.u16.contact_radius", "cap.u16.normal_speed", "cap.u16.compression", "cap.u16.obliquity",
             "cap.u16.sheath_inventory", "cap.u16.thickness", "cap.u16.separation"},
            [&] { scorer.Base(); });
  RunFamily(rows, {"cap.u16.face_phase"}, [&] { scorer.Variation("cap.u16.face_phase", "localized-phase", false, "the face-phase mesh"); });
  RunFamily(rows, {"cap.u16.timestep"}, [&] { scorer.Variation("cap.u16.timestep", "localized-fine-halfcfl", true, "half the Courant number"); });
  RunFamily(rows, {"cap.u16.cadence"}, [&] { scorer.Variation("cap.u16.cadence", "localized-fine-cadence", true, "an output every 30 s"); });
  RunFamily(rows, {"cap.u16.outer_extension"},
            [&] { scorer.Variation("cap.u16.outer_extension", "localized-fine-extended", true, "the extended outer radius"); });
  RunFamily(rows, {"columns.uniform_null.shock"}, [&] { scorer.UniformNull(); });
  RunFamily(rows, {"cap.zero_drive.no_switch"}, [&] { scorer.ZeroDriveSwitch(); });
  RunFamily(rows, {"cap.front.odd_even"}, [&] { scorer.OddEvenRow(); });
  // The finer comparison (item 38): 1,024x256 against 2,048x512.
  RunFamily(rows,
            {"cap.finer.front_radius", "cap.finer.contact_radius", "cap.finer.normal_speed", "cap.finer.compression",
             "cap.finer.obliquity", "cap.finer.sheath_inventory", "cap.finer.thickness", "cap.finer.separation",
             "cap.finer.core_samples", "cap.finer.core"},
            [&] { scorer.Finer(); });
  RunFamily(rows, {"cap.finer.odd_even"}, [&] { scorer.FinerOddEven(); });
  // The second reading of the front (item 40, part B; item 31, reading ae).
  // Its rows have a rule of their own, applied here, after the stop rule and
  // the budget rule: the known-answer rows of parts C and D.  A predecessor
  // without a PASS row makes them SKIP and is named.  The development matrix
  // reports the rule and does not apply it, like the two rules above.
  const std::pair<std::string, std::string> held_base = FirstNotPassed(SecondPredecessors(true), group);
  const std::pair<std::string, std::string> held_finer = FirstNotPassed(SecondPredecessors(false), group);
  const auto second_family = [&](const std::vector<std::string>& names, const std::pair<std::string, std::string>& held2,
                                 const std::function<void()>& body) {
    if (!held2.first.empty() && !matrix.development) {
      for (const std::string& name : names)
        rows.Skip(name, "the second reading of the front is not judged: " + held2.first + " " + held2.second, held2.first);
      return;
    }
    RunFamily(rows, names, body);
  };
  if (matrix.development && !held_base.first.empty())
    std::cout << "development matrix: the rows of the second reading would be held back, " << held_base.first << " "
              << held_base.second << '\n';
  second_family(SecondBaseRows(), held_base, [&] { scorer.SecondBase(); });
  second_family({"cap.u16.face_phase.r2"}, held_base,
                [&] { scorer.SecondVariation("cap.u16.face_phase.r2", "localized-phase", false, "the face-phase mesh"); });
  second_family({"cap.u16.timestep.r2"}, held_base,
                [&] { scorer.SecondVariation("cap.u16.timestep.r2", "localized-fine-halfcfl", true, "half the Courant number"); });
  second_family({"cap.u16.cadence.r2"}, held_base,
                [&] { scorer.SecondVariation("cap.u16.cadence.r2", "localized-fine-cadence", true, "an output every 30 s"); });
  second_family({"cap.u16.outer_extension.r2"}, held_base, [&] {
    scorer.SecondVariation("cap.u16.outer_extension.r2", "localized-fine-extended", true, "the extended outer radius");
  });
  second_family(SecondFinerRows(), held_finer, [&] { scorer.SecondFiner(); });
  // Diagnostics without a vote; a failure here is reported and judged nowhere.
  try {
    scorer.Report("cap.lateral.", scorer.Pair("localized-fine", "columns", "localized-fine", "full"),
                  "matched columns against the coupled cap, localized drive, fine mesh, relative to the coupled value");
    scorer.Report("cap.control.twowave.", scorer.Pair("twowave-mid", "full", "localized-mid", "full"),
                  "the two-wave face solver against the unchanged localized run on the mid mesh");
    scorer.Report("cap.control.firstorder.", scorer.Pair("firstorder-mid", "full", "localized-mid", "full"),
                  "first-order reconstruction against the unchanged localized run on the mid mesh");
    // The controls of the shock-front switch (item 35): the HLLD pair without
    // it, which is the configuration of the first formal run.
    scorer.Report("cap.control.noswitch_mid.", scorer.Pair("noswitch-mid", "full", "localized-mid", "full"),
                  "the HLLD pair without the shock-front switch against the localized run with it on the mid mesh");
    scorer.Report("cap.control.noswitch_fine.", scorer.Pair("noswitch-fine", "full", "localized-fine", "full"),
                  "the HLLD pair without the shock-front switch against the localized run with it on the fine mesh");
  } catch (const std::exception& e) {
    std::cerr << "diagnostics not written: " << e.what() << '\n';
  }
  // The two mesh comparisons angle by angle and the observed order over the
  // three meshes (item 38; prefixes cap.angle. and cap.order.).  The pair
  // that needs no finer run has its own block, so that it is written when
  // the finer run is missing.
  try {
    scorer.Angles("mid_fine", scorer.Pair("localized-mid", "full", "localized-fine", "full"));
  } catch (const std::exception& e) {
    std::cerr << "diagnostics cap.angle.mid_fine not written: " << e.what() << '\n';
  }
  try {
    scorer.Angles("fine_finer", scorer.Pair("localized-fine", "full", "localized-finer", "full"));
    scorer.Orders();
  } catch (const std::exception& e) {
    std::cerr << "diagnostics of the finer comparison not written: " << e.what() << '\n';
  }
  // The second reading of the front (prefix cap.r2.; item 31, reading ae).
  // The pair that needs no finer run has its own block.
  try {
    scorer.SecondAngles("mid_fine", "localized-mid", "localized-fine");
    scorer.FittedOverJump("mid", "localized-mid", "localized-fine", false);
  } catch (const std::exception& e) {
    std::cerr << "diagnostics cap.r2 of the base comparison not written: " << e.what() << '\n';
  }
  try {
    scorer.SecondAngles("fine_finer", "localized-fine", "localized-finer");
    scorer.FittedOverJump("fine", "localized-fine", "localized-finer", false);
    scorer.FittedOverJump("finer", "localized-fine", "localized-finer", true);
    scorer.Extrapolated();
  } catch (const std::exception& e) {
    std::cerr << "diagnostics cap.r2 of the finer comparison not written: " << e.what() << '\n';
  }
  // Where the switch acted and the odd-even measure of every driven case,
  // the controls included (prefix cap.switch.).
  try {
    scorer.SwitchDiagnostics();
  } catch (const std::exception& e) {
    std::cerr << "diagnostics of the shock-front switch not written: " << e.what() << '\n';
  }
  return rows.not_pass ? 1 : 0;
}
