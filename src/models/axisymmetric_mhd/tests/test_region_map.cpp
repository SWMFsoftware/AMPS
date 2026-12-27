// tests/test_region_map.cpp -- verification of Analysis::ClassifyRegions
// (amps_mhd/analysis/region_map.hpp, analysis/region_map.cpp): the region
// code, the validity and the flag word of every cell of one cut.
// Part 2, stage B.  STATUS: EXPERIMENTAL; a stand-alone counted-check program,
// registered as the CTest test `analysis.region_map` (cmake/AmhdTests.cmake):
// a supporting check without rows, outside every receipt group.  No
// command-line arguments.
//
// Oracle (none is the code under test)
//   The header comment of amps_mhd/analysis/region_map.hpp is the contract:
//   the five classification rules applied in order (the first that applies
//   wins), the validity rule, the five flag bits and the failure behaviour.
//   Every expected value of this file is derived by hand from those rules and
//   written out:
//     * the region code of every cell of a column as a literal string in
//       which character i is the code of cell i (a ruler above each group of
//       strings gives the cell index);
//     * the validity of a cell from its EXPECTED code by the header's rule
//       (1 for the codes 1, 2 and 3, 0 otherwise);
//     * the cells that carry each flag bit as hand-written lists of cells.
//   Nothing is computed by calling the function under test or by repeating
//   its loops.  The TrackedCut inputs are built here by plain struct
//   assignment; the tracker does not run.  Fields of a TrackedCut that the
//   header does not name (normals, side states, speeds, ridges) keep their
//   defaults.
//
// Units and geometry
//   Radii in metres, angles in radians.  Every mesh has 24 radial cells with
//   faces at r = 10, 11, ..., 34 m, so that cell i spans [10 + i, 11 + i) m;
//   the angular faces differ by case (4 or 6 columns).  Every tracked radius
//   (front or material boundary) is placed strictly inside a cell, so that no
//   expectation depends on which cell owns a radius that lies on a face, a
//   point the header leaves open.  The TrackedCut margin is 2 cells (detection
//   width 4) unless a case says otherwise.
//
// Coverage (items of the work package)
//   ambient.*          a column without candidate and tag: code 1, valid 1
//   resolved.*         a resolved front: widened layer 4, below it 2, above 1;
//                      the same with status speed_unresolved; margin 0
//   unresolved.*       a candidate whose front is not resolved: 5 at or below
//                      the outermost widened layer, 4 in it with
//                      kFlagMissingSupport, 1 above it
//   two_candidates     "outermost" is the higher widened layer; cells between
//                      two layers are unresolved
//   tags.*             the tag thresholds, their exact values and the order of
//                      the rules (a layer wins over the tag, the tag over the
//                      sheath); non-default RegionOptions
//   contact            the band of the material boundary, kFlagCutByContact and
//                      kFlagMissingSupport for a boundary that is not resolved
//   composite          front, sheath, band and ejecta in one column
//   axis.*             kFlagAxisLimit on meshes that touch both, one or no axis
//   fallback.*         kFlagSolverFallback from marked radial / conical faces
//   switch.*           kFlagShockSwitch from MarkShockSwitch: the same face
//                      rule, nothing else of the map changed, and its refusals
//   refuse.*           Code::invalid_input for inputs that do not fit the mesh
//                      and for thresholds outside 0 < tag_ambient < tag_ejecta < 1
//   Every accepted case also checks the array sizes, that no code 0 (or any
//   code above 5) appears, that `cells_by_region` equals a count made here
//   from the returned `region` array and that it sums to the number of cells,
//   and that no bit outside the five named flags is set.
//
// Readings of the header that this file relies on (the header leaves them
// open; each is the reading of this file, open to the owner)
//   (a) kFlagMissingSupport is named for "a column in which a front or a
//       material boundary was found but not resolved (a side set is missing,
//       the layer is folded or crossed, the sides are not distinct, or the
//       bracket is missing): no one-sided state exists there".  Two cases are
//       not settled by that text: a front with status normal_unresolved (not
//       in the list, and its side states exist: the tracker gives that status
//       only after the sides were established), and a column whose candidates
//       all have their upstream side inward (front status no_candidate: no
//       front was found, yet rule 5 applies).  In those two cases this file
//       judges the region codes and every other flag, but NOT this bit.
//   (b) A material-boundary band that reaches beyond the last cell of the
//       mesh can only come from a cut of another mesh; the header refuses "a
//       tracked cut of another mesh" and says "nothing is clamped", so such a
//       band is expected to be refused with Code::invalid_input.
//   (c) "Both may be empty" does not say whether ONE fallback array may be
//       empty while the other is not.  If it may, the marks of the other array
//       still set kFlagSolverFallback ("at least one of the four faces of the
//       cell is marked in the fallback arrays the caller passes"); if it may
//       not, the empty array does not fit the mesh and the call is refused.
//       Either outcome passes; accepting the call and ignoring the marks does
//       not.
//   (d) A widened layer that reaches beyond the first or the last cell covers
//       the cells of the widened range that exist.
//
// Report
//   Every check prints one line
//     PASS|FAIL <name> | measured: <...> | expected: <...>
//   and at the end one line
//     SUMMARY test_region_map: PASS=<n> FAIL=<n> SKIP=0
//   Nothing is skipped.  Exit status 0 when every check passed, 1 when any
//   check FAILed.  If the test program itself fails (a mesh of this file is
//   refused by MeridianMesh, an expectation of this file does not fit its
//   mesh, or an exception of the standard library) it prints one line
//   `ERROR ...` and returns 3; the checks after that point were not run.
//   Deterministic, one thread.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/analysis/meridian_tracker.hpp"
#include "amps_mhd/analysis/region_map.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/status.hpp"

using namespace AMPS::MHD;
using Analysis::CompressionCandidate;
using Analysis::ContactPoint;
using Analysis::RegionMap;
using Analysis::RegionOptions;
using Analysis::ShockPoint;
using Analysis::TrackedCut;
using Analysis::TrackStatus;

namespace {

// Exit status of this program when it fails itself (status ERROR), as
// distinct from 1 (a check FAILed).
constexpr int kExitTestError = 3;

// pi [rad], typed here.  The mesh puts an angular face on the axis only when
// its coordinate is exactly 0 or exactly the binary64 value nearest pi; this
// literal rounds to that value, which the assertion confirms at compile time.
constexpr double kTestPi = 3.14159265358979323846;
static_assert(kTestPi == kPi, "the typed pi must be the binary64 value nearest pi");

// Radial geometry of every mesh of this file: kNr cells, face i at
// kFirstFaceM + i metres (integers, exact in binary64).
constexpr int kNr = 24;
constexpr double kFirstFaceM = 10.0;  // [m]

// The five flag bits of the header, together.
constexpr std::uint32_t kNamedFlags = Analysis::kFlagCutByFront | Analysis::kFlagCutByContact |
                                      Analysis::kFlagAxisLimit | Analysis::kFlagMissingSupport |
                                      Analysis::kFlagSolverFallback;

// A column of 24 cells that are all smooth ambient (code 1).
const char kAllAmbient[] = "111111111111111111111111";

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------
struct Checks {
  int pass = 0, fail = 0;
  void Report(const std::string& name, bool ok, const std::string& measured, const std::string& expected) {
    std::printf("%s %s | measured: %s | expected: %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(),
                expected.c_str());
    std::fflush(stdout);
    ++(ok ? pass : fail);
  }
};

// ---------------------------------------------------------------------------
// Cells and lists of cells
// ---------------------------------------------------------------------------
using Cell = std::pair<int, int>;  // (i, j): radial index, angular index (column)
using CellList = std::vector<Cell>;

// The cells (i_first .. i_last, j), both ends included.
CellList Cells(int j, int i_first, int i_last) {
  CellList out;
  for (int i = i_first; i <= i_last; ++i) out.emplace_back(i, j);
  return out;
}

// The concatenation of several lists.
CellList Join(std::initializer_list<CellList> parts) {
  CellList out;
  for (const CellList& part : parts) out.insert(out.end(), part.begin(), part.end());
  return out;
}

// Orders a list by column, then by radial index (the order in which
// CellsWithBit lists measured cells), so that lists can be compared.
CellList Sorted(CellList cells) {
  std::sort(cells.begin(), cells.end(), [](const Cell& a, const Cell& b) {
    return a.second != b.second ? a.second < b.second : a.first < b.first;
  });
  return cells;
}

// Text of a sorted list, by column, with runs of consecutive radial indices:
// "j=2: 2..8, 13..19; j=3: 11", or "none".
std::string CellText(const CellList& cells) {
  if (cells.empty()) return "none";
  std::string text;
  std::size_t k = 0;
  while (k < cells.size()) {
    const int j = cells[k].second;
    if (!text.empty()) text += "; ";
    text += "j=" + std::to_string(j) + ":";
    bool first_run = true;
    while (k < cells.size() && cells[k].second == j) {
      const int start = cells[k].first;
      int end = start;
      while (k + 1 < cells.size() && cells[k + 1].second == j && cells[k + 1].first == end + 1) {
        ++k;
        ++end;
      }
      text += first_run ? " " : ", ";
      text += start == end ? std::to_string(start) : std::to_string(start) + ".." + std::to_string(end);
      first_run = false;
      ++k;
    }
  }
  return text;
}

// ---------------------------------------------------------------------------
// Meshes (spherical; radii [m], angles [rad])
// ---------------------------------------------------------------------------
std::vector<double> RadialFaces() {
  std::vector<double> r(static_cast<std::size_t>(kNr) + 1);
  for (int i = 0; i <= kNr; ++i) r[static_cast<std::size_t>(i)] = kFirstFaceM + i;
  return r;
}

MeridianMesh MakeMesh(const std::string& what, std::vector<double> theta_faces_rad) {
  Result<MeridianMesh> mesh = MeridianMesh::FromFaces(RadialFaces(), std::move(theta_faces_rad));
  if (!mesh.ok()) throw std::runtime_error("mesh " + what + " refused: " + mesh.error().Describe());
  return std::move(mesh).value();
}

// 24 x 4 cells, theta from 0.5 to 1.5 rad: touches neither axis.
MeridianMesh InteriorMesh() { return MakeMesh("interior", {0.5, 0.75, 1.0, 1.25, 1.5}); }

// 24 x 6 cells, theta from exactly 0 to exactly pi: touches both axes.
MeridianMesh FullMesh() {
  return MakeMesh("full", {0.0, kTestPi / 6.0, kTestPi / 3.0, kTestPi / 2.0, 2.0 * kTestPi / 3.0,
                           5.0 * kTestPi / 6.0, kTestPi});
}

// 24 x 4 cells, theta from exactly 0 to pi/2: touches the axis at theta = 0 only.
MeridianMesh NorthMesh() {
  return MakeMesh("north", {0.0, kTestPi / 8.0, kTestPi / 4.0, 3.0 * kTestPi / 8.0, kTestPi / 2.0});
}

// 24 x 4 cells, theta from pi/2 to exactly pi: touches the axis at theta = pi only.
MeridianMesh SouthMesh() {
  return MakeMesh("south", {kTestPi / 2.0, 5.0 * kTestPi / 8.0, 3.0 * kTestPi / 4.0, 7.0 * kTestPi / 8.0, kTestPi});
}

// ---------------------------------------------------------------------------
// Hand-built tracked cuts
// ---------------------------------------------------------------------------
// A cut of `mesh` in which nothing was found: one front point and one contact
// point per column, each with its column set and status no_candidate, no
// candidate, the margin `margin_cells` (detection width twice that).
TrackedCut EmptyCut(const MeridianMesh& mesh, int margin_cells) {
  TrackedCut cut;
  cut.time_s = 0.0;
  cut.detection_width = 2 * margin_cells;
  cut.margin_cells = margin_cells;
  for (int j = 0; j < mesh.ntheta(); ++j) {
    ShockPoint front;
    front.status = TrackStatus::no_candidate;
    front.column = j;
    front.theta_rad = mesh.centroid_theta_rad(j);
    cut.front.push_back(front);
    ContactPoint contact;
    contact.status = TrackStatus::no_candidate;
    contact.column = j;
    contact.theta_rad = mesh.centroid_theta_rad(j);
    cut.contact.push_back(contact);
  }
  return cut;
}

// Adds a compression candidate with the layer i_inner..i_outer (cells,
// inclusive) to column j and keeps the documented order (by column, then
// radius).  The peak is the middle cell; the centre is that cell's midpoint.
void AddCandidate(TrackedCut* cut, int j, int i_inner, int i_outer, bool upstream_outward) {
  CompressionCandidate c;
  c.column = j;
  c.i_inner = i_inner;
  c.i_outer = i_outer;
  c.i_peak = (i_inner + i_outer) / 2;
  c.upstream_outward = upstream_outward;
  c.centre_m = kFirstFaceM + c.i_peak + 0.5;
  cut->candidates.push_back(c);
  std::stable_sort(cut->candidates.begin(), cut->candidates.end(),
                   [](const CompressionCandidate& a, const CompressionCandidate& b) {
                     return a.column != b.column ? a.column < b.column : a.i_peak < b.i_peak;
                   });
}

// Makes the layer i_inner..i_outer of column j the front of that column with
// the status `status` and the tracked radius `radius_m` [m].  The radius is
// set whatever the status, as the tracker sets it once a front is chosen.
void SetFront(TrackedCut* cut, int j, TrackStatus status, int i_inner, int i_outer, double radius_m) {
  ShockPoint& p = cut->front[static_cast<std::size_t>(j)];
  p.status = status;
  p.i_inner = i_inner;
  p.i_outer = i_outer;
  p.i_peak = (i_inner + i_outer) / 2;
  p.radius_m = radius_m;
}

// A candidate with the upstream side outward that is the front of its column.
void AddFront(TrackedCut* cut, int j, TrackStatus status, int i_inner, int i_outer, double radius_m) {
  AddCandidate(cut, j, i_inner, i_outer, true);
  SetFront(cut, j, status, i_inner, i_outer, radius_m);
}

// The material boundary of column j: status, band (cells, inclusive; -1 for
// no band) and tracked radius [m].
void SetContact(TrackedCut* cut, int j, TrackStatus status, int band_inner, int band_outer, double radius_m) {
  ContactPoint& p = cut->contact[static_cast<std::size_t>(j)];
  p.status = status;
  p.i_band_inner = band_inner;
  p.i_band_outer = band_outer;
  p.radius_m = radius_m;
}

// Sets the tag fraction of the cells (i_first .. i_last, j) to `value`.
void SetTag(std::vector<double>* tag, const MeridianMesh& mesh, int j, int i_first, int i_last, double value) {
  for (int i = i_first; i <= i_last; ++i) (*tag)[mesh.cell(i, j)] = value;
}

Result<RegionMap> Classify(const MeridianMesh& mesh, const TrackedCut& cut, const std::vector<double>& tag = {},
                           const std::vector<std::uint8_t>& radial_fallback = {},
                           const std::vector<std::uint8_t>& conical_fallback = {},
                           const RegionOptions& options = RegionOptions()) {
  return Analysis::ClassifyRegions(mesh, cut, tag, radial_fallback, conical_fallback, options);
}

// ---------------------------------------------------------------------------
// Judging one accepted case
// ---------------------------------------------------------------------------
struct Expected {
  // One string per column j; character i is the expected code of cell (i, j).
  std::vector<std::string> columns;
  // Cells that carry each flag bit; every other cell must not carry it.
  CellList cut_by_front, cut_by_contact, axis_limit, missing_support, solver_fallback;
  // False only for the cases of reading (a) of the header comment.
  bool judge_missing_support = true;
};

// The validity rule of the header applied to an expected column: 1 for the
// codes 1, 2 and 3, 0 otherwise.
std::string ValidityOf(const std::string& codes) {
  std::string valid = codes;
  for (char& c : valid) c = (c == '1' || c == '2' || c == '3') ? '1' : '0';
  return valid;
}

// Returned codes of column j, one character per cell ('?' for a value that is
// not one decimal digit).
std::string ColumnCodes(const MeridianMesh& mesh, const RegionMap& map, int j) {
  std::string text;
  for (int i = 0; i < mesh.nr(); ++i) {
    const unsigned code = map.region[mesh.cell(i, j)];
    text += code <= 9 ? static_cast<char>('0' + code) : '?';
  }
  return text;
}

// Returned validity of column j ('?' for a value other than 0 and 1).
std::string ColumnValid(const MeridianMesh& mesh, const RegionMap& map, int j) {
  std::string text;
  for (int i = 0; i < mesh.nr(); ++i) {
    const unsigned v = map.valid[mesh.cell(i, j)];
    text += v <= 1 ? static_cast<char>('0' + v) : '?';
  }
  return text;
}

// Cells whose returned flag word has `bit` set, by column then radius.
CellList CellsWithBit(const MeridianMesh& mesh, const RegionMap& map, std::uint32_t bit) {
  CellList out;
  for (int j = 0; j < mesh.ntheta(); ++j)
    for (int i = 0; i < mesh.nr(); ++i)
      if ((map.flags[mesh.cell(i, j)] & bit) != 0) out.emplace_back(i, j);
  return out;
}

std::string CountsText(const std::array<std::uint64_t, Analysis::kRegionCodes>& counts) {
  std::string text = "[";
  for (std::size_t k = 0; k < counts.size(); ++k) text += (k ? " " : "") + std::to_string(counts[k]);
  return text + "]";
}

// Runs every check of one accepted case.  The number of checks does not
// depend on the outcome: when the call was refused, every check after
// `.accepted` FAILs with "no map".
void Judge(Checks& checks, const std::string& name, const MeridianMesh& mesh, const Result<RegionMap>& result,
           const Expected& expected) {
  const int nr = mesh.nr(), nt = mesh.ntheta();
  const std::size_t cells = mesh.cells();
  // The expectations must fit the mesh; a mismatch is a defect of this
  // program (status ERROR), not of the code under test.
  if (expected.columns.size() != static_cast<std::size_t>(nt))
    throw std::logic_error(name + ": " + std::to_string(expected.columns.size()) + " expected columns for " +
                           std::to_string(nt) + " columns");
  for (const std::string& column : expected.columns)
    if (column.size() != static_cast<std::size_t>(nr) || column.find_first_not_of("012345") != std::string::npos)
      throw std::logic_error(name + ": the expected column '" + column + "' is not " + std::to_string(nr) + " codes");

  const bool accepted = result.ok();
  checks.Report(name + ".accepted", accepted, accepted ? "accepted" : "refused: " + result.error().Describe(),
                "accepted");
  static const RegionMap kNoMap;  // stands for the map that a refused call did not return
  const RegionMap& map = accepted ? result.value() : kNoMap;
  const bool sized = map.region.size() == cells && map.valid.size() == cells && map.flags.size() == cells;
  const std::string no_map = "no map of the mesh's size";
  checks.Report(name + ".sizes", sized,
                "region " + std::to_string(map.region.size()) + ", valid " + std::to_string(map.valid.size()) +
                    ", flags " + std::to_string(map.flags.size()),
                "each " + std::to_string(cells));

  // Region code and validity of every cell, column by column.
  for (int j = 0; j < nt; ++j) {
    const std::string& want = expected.columns[static_cast<std::size_t>(j)];
    const std::string got = sized ? ColumnCodes(mesh, map, j) : no_map;
    checks.Report(name + ".region.j" + std::to_string(j), got == want, got, want);
  }
  for (int j = 0; j < nt; ++j) {
    const std::string want = ValidityOf(expected.columns[static_cast<std::size_t>(j)]);
    const std::string got = sized ? ColumnValid(mesh, map, j) : no_map;
    checks.Report(name + ".valid.j" + std::to_string(j), got == want, got, want);
  }

  // Codes 1..5 only (code 0 is never produced); the census.
  std::size_t outside_codes = 0;
  std::array<std::uint64_t, Analysis::kRegionCodes> own{};  // counted here from the returned region array
  for (const std::uint8_t code : map.region) {
    if (code == 0 || code > 5) ++outside_codes;
    if (code < own.size()) ++own[code];
  }
  checks.Report(name + ".codes_1_to_5", sized && outside_codes == 0,
                sized ? std::to_string(outside_codes) + " cells with code 0 or above 5" : no_map,
                "0 cells with code 0 or above 5");
  checks.Report(name + ".cells_by_region", sized && map.cells_by_region == own, CountsText(map.cells_by_region),
                CountsText(own) + " (counted here from region)");
  std::uint64_t sum = 0;
  for (const std::uint64_t n : map.cells_by_region) sum += n;
  checks.Report(name + ".cells_by_region_sum", sized && sum == cells, std::to_string(sum), std::to_string(cells));

  // Flags.
  const auto flag_check = [&](const std::string& bit_name, std::uint32_t bit, const CellList& want_cells) {
    const CellList want = Sorted(want_cells);
    if (!sized) {
      checks.Report(name + ".flag." + bit_name, false, no_map, CellText(want));
      return;
    }
    const CellList got = CellsWithBit(mesh, map, bit);
    checks.Report(name + ".flag." + bit_name, got == want, CellText(got), CellText(want));
  };
  flag_check("cut_by_front", Analysis::kFlagCutByFront, expected.cut_by_front);
  flag_check("cut_by_contact", Analysis::kFlagCutByContact, expected.cut_by_contact);
  flag_check("axis_limit", Analysis::kFlagAxisLimit, expected.axis_limit);
  if (expected.judge_missing_support)
    flag_check("missing_support", Analysis::kFlagMissingSupport, expected.missing_support);
  flag_check("solver_fallback", Analysis::kFlagSolverFallback, expected.solver_fallback);
  std::size_t other_bits = 0;
  for (const std::uint32_t f : map.flags)
    if ((f & ~kNamedFlags) != 0) ++other_bits;
  checks.Report(name + ".flag.no_other_bits", sized && other_bits == 0,
                sized ? std::to_string(other_bits) + " cells with a bit outside the five flags" : no_map,
                "0 cells with a bit outside the five flags");
}

// ---------------------------------------------------------------------------
// Item 1: no candidate, no tag
// ---------------------------------------------------------------------------
void AmbientCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  const TrackedCut cut = EmptyCut(mesh, 2);
  // Rule 1 needs a layer, a band or a tag strictly between the thresholds;
  // rule 2 a tag >= 0.9; rule 3 a resolved front; rule 4 applies: code 1.
  // The interior mesh touches no axis, no surface is found, no fallback is
  // passed: no flag.
  Expected e;
  e.columns.assign(4, kAllAmbient);
  Judge(checks, "ambient.no_tag", mesh, Classify(mesh, cut), e);
  // A tag of 0 everywhere is "untagged" as an empty tag is.
  Judge(checks, "ambient.zero_tag", mesh, Classify(mesh, cut, std::vector<double>(mesh.cells(), 0.0)), e);
  // A tag of exactly tag_ambient = 0.1 is not strictly above it (rule 1) and
  // not at least 0.9 (rule 2): rule 4, code 1.
  Judge(checks, "ambient.tag_at_tag_ambient", mesh, Classify(mesh, cut, std::vector<double>(mesh.cells(), 0.1)), e);
}

// ---------------------------------------------------------------------------
// Items 2 and 3: resolved fronts
// ---------------------------------------------------------------------------
// Column 0 without a candidate; in columns 1, 2 and 3 one candidate each that
// is the front of its column, with the status `status`:
//   column 1  layer 10..12, tracked radius 21.5 m  (cell 11, [21, 22) m)
//   column 2  layer  1..3,  tracked radius 12.5 m  (cell 2): the widened layer is cut by the inner edge
//   column 3  layer 20..22, tracked radius 31.25 m (cell 21): the widened layer is cut by the outer edge
TrackedCut ThreeFronts(const MeridianMesh& mesh, TrackStatus status, int margin_cells) {
  TrackedCut cut = EmptyCut(mesh, margin_cells);
  AddFront(&cut, 1, status, 10, 12, 21.5);
  AddFront(&cut, 2, status, 1, 3, 12.5);
  AddFront(&cut, 3, status, 20, 22, 31.25);
  return cut;
}

void ResolvedCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  // Margin 2.  Column 1: widened layer 8..14 -> 4 (rule 1); 0..7 are inside
  // the front -> 2 (rule 3); 15..23 outside -> 1.  Column 2: widened -1..5,
  // i.e. cells 0..5 -> 4; 6..23 -> 1; no cell is inside.  Column 3: widened
  // 18..24, i.e. cells 18..23 -> 4; 0..17 -> 2.  kFlagCutByFront in the
  // cells of the three tracked radii; the fronts are resolved and no material
  // boundary was found: no kFlagMissingSupport.
  Expected wide;
  //                  0         1         2
  //                  012345678901234567890123
  wide.columns = {kAllAmbient,
                  "222222224444444111111111",
                  "444444111111111111111111",
                  "222222222222222222444444"};
  wide.cut_by_front = {{11, 1}, {2, 2}, {21, 3}};
  Judge(checks, "resolved.margin2", mesh, Classify(mesh, ThreeFronts(mesh, TrackStatus::resolved, 2)), wide);
  // speed_unresolved is resolved in space (header): the same map and flags.
  Judge(checks, "resolved.speed_unresolved", mesh,
        Classify(mesh, ThreeFronts(mesh, TrackStatus::speed_unresolved, 2)), wide);

  // Margin 0: the layers themselves.  Column 1: 10..12 -> 4, 0..9 -> 2,
  // 13..23 -> 1.  Column 2: 1..3 -> 4, 0 -> 2, 4..23 -> 1.  Column 3:
  // 20..22 -> 4, 0..19 -> 2, 23 -> 1.
  Expected narrow;
  //                    0         1         2
  //                    012345678901234567890123
  narrow.columns = {kAllAmbient,
                    "222222222244411111111111",
                    "244411111111111111111111",
                    "222222222222222222224441"};
  narrow.cut_by_front = {{11, 1}, {2, 2}, {21, 3}};
  Judge(checks, "resolved.margin0", mesh, Classify(mesh, ThreeFronts(mesh, TrackStatus::resolved, 0)), narrow);
}

// ---------------------------------------------------------------------------
// Item 4: a candidate whose front is not resolved
// ---------------------------------------------------------------------------
// Column 1: one candidate, layer 10..12, made the front with `status`; the
// tracked radius 21.5 m is set as the tracker sets it, and must not give
// kFlagCutByFront because the front is not resolved.  Rule 5: widened layer
// 8..14 -> 4; 15..23 lie outside the outermost widened layer -> 1; 0..7 lie
// inside it -> 5.
Expected UnresolvedExpected(bool judge_missing_support) {
  Expected e;
  //               0         1         2
  //               012345678901234567890123
  e.columns = {kAllAmbient, "555555554444444111111111", kAllAmbient, kAllAmbient};
  e.missing_support = Cells(1, 8, 14);
  e.judge_missing_support = judge_missing_support;
  return e;
}

void UnresolvedCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  // The statuses the header names under kFlagMissingSupport: the transition
  // cells of column 1 carry it.
  const std::vector<std::pair<TrackStatus, std::string>> named = {
      {TrackStatus::side_missing, "side_missing"},
      {TrackStatus::folded, "folded"},
      {TrackStatus::crosses_layer, "crosses_layer"},
      {TrackStatus::sides_not_distinct, "sides_not_distinct"}};
  for (const auto& [status, status_name] : named) {
    TrackedCut cut = EmptyCut(mesh, 2);
    AddFront(&cut, 1, status, 10, 12, 21.5);
    Judge(checks, "unresolved." + status_name, mesh, Classify(mesh, cut), UnresolvedExpected(true));
  }
  // normal_unresolved: not resolved in space, so rule 5 gives the same codes
  // and no kFlagCutByFront; kFlagMissingSupport is not judged (reading (a)).
  {
    TrackedCut cut = EmptyCut(mesh, 2);
    AddFront(&cut, 1, TrackStatus::normal_unresolved, 10, 12, 21.5);
    Judge(checks, "unresolved.normal_unresolved", mesh, Classify(mesh, cut), UnresolvedExpected(false));
  }
  // A candidate whose upstream side is inward: the column has a candidate
  // (rule 4 does not apply) and no resolved front (front status
  // no_candidate), so rule 5 gives the same codes.  kFlagMissingSupport is
  // not judged (reading (a)).
  {
    TrackedCut cut = EmptyCut(mesh, 2);
    AddCandidate(&cut, 1, 10, 12, false);
    Judge(checks, "unresolved.no_front_inward_candidate", mesh, Classify(mesh, cut), UnresolvedExpected(false));
  }
}

// ---------------------------------------------------------------------------
// Item 5: two candidates in one column
// ---------------------------------------------------------------------------
void TwoCandidateCase(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  TrackedCut cut = EmptyCut(mesh, 2);
  // Every column 1..3 has the layers 4..6 and 15..17, widened to 2..8 and
  // 13..19.
  //   column 1  the inner layer is the resolved front (radius 15.5 m, cell 5);
  //             the outer candidate has its upstream side inward.  Rule 3:
  //             0..1 inside the front -> 2; 9..12 and 20..23 outside it -> 1.
  //   column 2  both upstream outward, the outer one is the front with status
  //             side_missing.  Rule 5: the outermost widened layer is 13..19;
  //             20..23 -> 1; 0..1 and 9..12 lie inside it -> 5.  Every
  //             transition cell carries kFlagMissingSupport.
  //   column 3  both upstream outward, the outer one is the resolved front
  //             (radius 26.5 m, cell 16).  Rule 3: 0..1 and 9..12 -> 2,
  //             20..23 -> 1.
  AddFront(&cut, 1, TrackStatus::resolved, 4, 6, 15.5);
  AddCandidate(&cut, 1, 15, 17, false);
  AddCandidate(&cut, 2, 4, 6, true);
  AddFront(&cut, 2, TrackStatus::side_missing, 15, 17, 26.5);
  AddCandidate(&cut, 3, 4, 6, true);
  AddFront(&cut, 3, TrackStatus::resolved, 15, 17, 26.5);
  Expected e;
  //               0         1         2
  //               012345678901234567890123
  e.columns = {kAllAmbient,
               "224444444111144444441111",
               "554444444555544444441111",
               "224444444222244444441111"};
  e.cut_by_front = {{5, 1}, {16, 3}};
  e.missing_support = Join({Cells(2, 2, 8), Cells(2, 13, 19)});
  Judge(checks, "two_candidates", mesh, Classify(mesh, cut), e);
}

// ---------------------------------------------------------------------------
// Item 6: tag fractions and the order of the rules
// ---------------------------------------------------------------------------
void TagCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  const double just_above_ambient = std::nextafter(0.1, 1.0);  // smallest binary64 above 0.1
  const double just_below_ejecta = std::nextafter(0.9, 0.0);   // largest binary64 below 0.9

  // Default thresholds (tag_ejecta 0.9, tag_ambient 0.1), margin 2.
  //   column 0  no candidate; the tags of the thresholds:
  //               i  0    1     2    3    4    5     6    7    8        9        10..23
  //               t  1.0  0.95  0.9  0.5  0.1  0.05  0.0  1.0  0.1+ulp  0.9-ulp  0.0
  //             -> 3 (>= 0.9), 3, 3 (exactly 0.9 is ejecta), 4 (strictly
  //             between), 1 (exactly 0.1 is not transition and falls through
  //             to rule 4), 1, 1, 3, 4, 4, then 1.
  //   column 1  layer 10..12, resolved front (21.5 m, cell 11), widened 8..14:
  //               i 3: 1.0 below the front -> 3 (rule 2 before rule 3)
  //               i 5: 0.1 below the front -> 2 (falls through to rule 3)
  //               i 6: 0.9 below the front -> 3
  //               i 9 and 14: 1.0 inside the widened layer -> 4 (rule 1 before rule 2)
  //               i 15: 0.1 above the front -> 1; i 17: 1.0 above -> 3; i 19: 0.5 above -> 4
  //   column 2  the same layer, front side_missing: rule 5 below 15.
  //               i 3: 1.0 -> 3 (rule 2 before rule 5); i 5: 0.5 -> 4; i 17: 1.0 -> 3; i 19: 0.5 -> 4.
  //             Every transition cell of column 2 carries kFlagMissingSupport,
  //             including the cells 5 and 19 that are transition by their tag.
  //   column 3  no candidate, every tag exactly 0.9 -> 3.
  {
    TrackedCut cut = EmptyCut(mesh, 2);
    AddFront(&cut, 1, TrackStatus::resolved, 10, 12, 21.5);
    AddFront(&cut, 2, TrackStatus::side_missing, 10, 12, 21.5);
    std::vector<double> tag(mesh.cells(), 0.0);
    const double column0[10] = {1.0, 0.95, 0.9, 0.5, 0.1, 0.05, 0.0, 1.0, just_above_ambient, just_below_ejecta};
    for (int i = 0; i < 10; ++i) tag[mesh.cell(i, 0)] = column0[i];
    SetTag(&tag, mesh, 1, 3, 3, 1.0);
    SetTag(&tag, mesh, 1, 5, 5, 0.1);
    SetTag(&tag, mesh, 1, 6, 6, 0.9);
    SetTag(&tag, mesh, 1, 9, 9, 1.0);
    SetTag(&tag, mesh, 1, 14, 14, 1.0);
    SetTag(&tag, mesh, 1, 15, 15, 0.1);
    SetTag(&tag, mesh, 1, 17, 17, 1.0);
    SetTag(&tag, mesh, 1, 19, 19, 0.5);
    SetTag(&tag, mesh, 2, 3, 3, 1.0);
    SetTag(&tag, mesh, 2, 5, 5, 0.5);
    SetTag(&tag, mesh, 2, 17, 17, 1.0);
    SetTag(&tag, mesh, 2, 19, 19, 0.5);
    SetTag(&tag, mesh, 3, 0, kNr - 1, 0.9);
    Expected e;
    //               0         1         2
    //               012345678901234567890123
    e.columns = {"333411134411111111111111",
                 "222322324444444113141111",
                 "555354554444444113141111",
                 "333333333333333333333333"};
    e.cut_by_front = {{11, 1}};
    e.missing_support = Join({Cells(2, 5, 5), Cells(2, 8, 14), Cells(2, 19, 19)});
    Judge(checks, "tags.default_thresholds", mesh, Classify(mesh, cut, tag), e);
  }

  // Non-default thresholds tag_ejecta 0.75, tag_ambient 0.25 on the same
  // tags of column 0, no candidate anywhere:
  //   i  0     1    2     3    4    5    6    7    8    9..23
  //   t  0.75  0.5  0.25  0.8  0.2  0.9  0.1  0.7  0.3  0.0
  //   -> 3 (exactly tag_ejecta), 4, 1 (exactly tag_ambient), 3, 1, 3, 1, 4, 4, then 1.
  // With the default thresholds the same tags give 4 4 4 4 4 3 1 4 4, then 1.
  {
    const TrackedCut cut = EmptyCut(mesh, 2);
    std::vector<double> tag(mesh.cells(), 0.0);
    const double column0[9] = {0.75, 0.5, 0.25, 0.8, 0.2, 0.9, 0.1, 0.7, 0.3};
    for (int i = 0; i < 9; ++i) tag[mesh.cell(i, 0)] = column0[i];
    RegionOptions options;
    options.tag_ejecta = 0.75;
    options.tag_ambient = 0.25;
    Expected custom;
    //                    0         1         2
    //                    012345678901234567890123
    custom.columns = {"341313144111111111111111", kAllAmbient, kAllAmbient, kAllAmbient};
    Judge(checks, "tags.custom_thresholds", mesh, Classify(mesh, cut, tag, {}, {}, options), custom);
    Expected standard;
    standard.columns = {"444443144111111111111111", kAllAmbient, kAllAmbient, kAllAmbient};
    Judge(checks, "tags.custom_tags_default_thresholds", mesh, Classify(mesh, cut, tag), standard);
  }
}

// ---------------------------------------------------------------------------
// Item 7: the band of the material boundary
// ---------------------------------------------------------------------------
// Tag of every column used: 1.0 in cells 0..6, 0.7 in 7, 0.3 in 8, 0.0 in
// 9..23; the band of the 0.9 and the 0.1 crossing is cells 6..9 (cell 6 is
// the last with tag >= 0.9, cell 9 the first with tag < 0.1), the tracked
// radius 17.75 m (cell 7).
std::vector<double> BoundaryTag(const MeridianMesh& mesh, int j_first, int j_last) {
  std::vector<double> tag(mesh.cells(), 0.0);
  for (int j = j_first; j <= j_last; ++j) {
    SetTag(&tag, mesh, j, 0, 6, 1.0);
    SetTag(&tag, mesh, j, 7, 7, 0.7);
    SetTag(&tag, mesh, j, 8, 8, 0.3);
  }
  return tag;
}

void ContactCase(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  TrackedCut cut = EmptyCut(mesh, 2);  // no compression candidate anywhere
  //   column 0  resolved, band 6..9: the band is transition although cell 6
  //             has tag 1.0 (>= 0.9) and cell 9 tag 0.0 (<= 0.1): 0..5 -> 3,
  //             6..9 -> 4, 10..23 -> 1; kFlagCutByContact in cell 7.
  //   column 1  bracket_missing with the band set: the same codes; the band
  //             carries kFlagMissingSupport; no kFlagCutByContact.
  //   column 2  speed_unresolved (resolved in space): as column 0.
  //   column 3  bracket_missing without a band (as the tracker leaves it):
  //             cells 7 and 8 are transition by their tag and carry
  //             kFlagMissingSupport; 0..6 -> 3, 9..23 -> 1.
  SetContact(&cut, 0, TrackStatus::resolved, 6, 9, 17.75);
  SetContact(&cut, 1, TrackStatus::bracket_missing, 6, 9, 17.75);
  SetContact(&cut, 2, TrackStatus::speed_unresolved, 6, 9, 17.75);
  SetContact(&cut, 3, TrackStatus::bracket_missing, -1, -1, 17.75);
  Expected e;
  //               0         1         2
  //               012345678901234567890123
  e.columns = {"333333444411111111111111",
               "333333444411111111111111",
               "333333444411111111111111",
               "333333344111111111111111"};
  e.cut_by_contact = {{7, 0}, {7, 2}};
  e.missing_support = Join({Cells(1, 6, 9), Cells(3, 7, 8)});
  Judge(checks, "contact", mesh, Classify(mesh, cut, BoundaryTag(mesh, 0, 3)), e);
}

// Front, sheath, band and ejecta in one column (the order of an ejecta
// driving a shock), with the boundary tag of BoundaryTag in columns 1..3 and
// a front layer 16..18 (widened 14..20, radius 27.5 m, cell 17):
//   column 1  front resolved, boundary resolved: 0..5 -> 3 (rule 2 before
//             rule 3), 6..9 band -> 4, 10..13 -> 2, 14..20 -> 4, 21..23 -> 1.
//   column 2  front side_missing, boundary resolved: 10..13 -> 5 (rule 5);
//             every transition cell (band and layer) carries
//             kFlagMissingSupport.
//   column 3  front resolved, boundary bracket_missing with the band set:
//             codes as column 1; every transition cell carries
//             kFlagMissingSupport.
void CompositeCase(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();
  TrackedCut cut = EmptyCut(mesh, 2);
  AddFront(&cut, 1, TrackStatus::resolved, 16, 18, 27.5);
  AddFront(&cut, 2, TrackStatus::side_missing, 16, 18, 27.5);
  AddFront(&cut, 3, TrackStatus::resolved, 16, 18, 27.5);
  SetContact(&cut, 1, TrackStatus::resolved, 6, 9, 17.75);
  SetContact(&cut, 2, TrackStatus::resolved, 6, 9, 17.75);
  SetContact(&cut, 3, TrackStatus::bracket_missing, 6, 9, 17.75);
  Expected e;
  //               0         1         2
  //               012345678901234567890123
  e.columns = {kAllAmbient,
               "333333444422224444444111",
               "333333444455554444444111",
               "333333444422224444444111"};
  e.cut_by_front = {{17, 1}, {17, 3}};
  e.cut_by_contact = {{7, 1}, {7, 2}};
  e.missing_support = Join({Cells(2, 6, 9), Cells(2, 14, 20), Cells(3, 6, 9), Cells(3, 14, 20)});
  Judge(checks, "composite", mesh, Classify(mesh, cut, BoundaryTag(mesh, 1, 3)), e);
}

// ---------------------------------------------------------------------------
// Item 8: kFlagAxisLimit
// ---------------------------------------------------------------------------
void AxisCases(Checks& checks) {
  // Nothing found, no tag: every cell is 1; only the axis flag is set, in
  // every cell of a column whose first angular face is exactly 0 or whose
  // last one is exactly pi.  The interior mesh (no axis) is judged by the
  // ambient.* cases: no cell carries the flag there.
  {
    const MeridianMesh mesh = FullMesh();
    Expected e;
    e.columns.assign(6, kAllAmbient);
    e.axis_limit = Join({Cells(0, 0, kNr - 1), Cells(5, 0, kNr - 1)});
    Judge(checks, "axis.both", mesh, Classify(mesh, EmptyCut(mesh, 2)), e);
  }
  {
    const MeridianMesh mesh = NorthMesh();
    Expected e;
    e.columns.assign(4, kAllAmbient);
    e.axis_limit = Cells(0, 0, kNr - 1);
    Judge(checks, "axis.theta_0_only", mesh, Classify(mesh, EmptyCut(mesh, 2)), e);
  }
  {
    const MeridianMesh mesh = SouthMesh();
    Expected e;
    e.columns.assign(4, kAllAmbient);
    e.axis_limit = Cells(3, 0, kNr - 1);
    Judge(checks, "axis.theta_pi_only", mesh, Classify(mesh, EmptyCut(mesh, 2)), e);
  }
}

// ---------------------------------------------------------------------------
// Item 8: kFlagSolverFallback
// ---------------------------------------------------------------------------
// A radial face (i_face, j) belongs to the cells (i_face - 1, j) and
// (i_face, j); a conical face (i, j_face) to the cells (i, j_face - 1) and
// (i, j_face); a face on the edge of the mesh to the one cell that exists.
void FallbackCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();  // 24 x 4: 100 radial faces, 120 conical faces
  const TrackedCut cut = EmptyCut(mesh, 2);
  const std::vector<std::uint8_t> no_radial(mesh.radial_faces(), 0), no_conical(mesh.conical_faces(), 0);
  Expected e;
  e.columns.assign(4, kAllAmbient);

  // Interior faces: radial (7, 2) -> cells (6, 2), (7, 2); conical (15, 1)
  // -> cells (15, 0), (15, 1).  Any nonzero value marks a face.
  {
    std::vector<std::uint8_t> radial = no_radial, conical = no_conical;
    radial[mesh.radial_face(7, 2)] = 1;
    conical[mesh.conical_face(15, 1)] = 255;
    e.solver_fallback = {{6, 2}, {7, 2}, {15, 0}, {15, 1}};
    Judge(checks, "fallback.interior_faces", mesh, Classify(mesh, cut, {}, radial, conical), e);
  }
  // Faces on the edges of the mesh: radial (0, 3) -> (0, 3); radial (24, 0)
  // -> (23, 0); conical (20, 0) -> (20, 0); conical (11, 4) -> (11, 3).
  {
    std::vector<std::uint8_t> radial = no_radial, conical = no_conical;
    radial[mesh.radial_face(0, 3)] = 1;
    radial[mesh.radial_face(kNr, 0)] = 1;
    conical[mesh.conical_face(20, 0)] = 1;
    conical[mesh.conical_face(11, 4)] = 1;
    e.solver_fallback = {{0, 3}, {23, 0}, {20, 0}, {11, 3}};
    Judge(checks, "fallback.edge_faces", mesh, Classify(mesh, cut, {}, radial, conical), e);
  }
  // Both arrays passed, nothing marked: no flag.  (Both empty: every other
  // case of this file.)
  {
    e.solver_fallback.clear();
    Judge(checks, "fallback.nothing_marked", mesh, Classify(mesh, cut, {}, no_radial, no_conical), e);
  }
  // One array marked, the other empty (reading (c)): refused with
  // invalid_input, or accepted with the flag exactly in the cells of the
  // marked face.
  const auto one_empty = [&](const std::string& name, const Result<RegionMap>& r, CellList want_cells) {
    const CellList want = Sorted(std::move(want_cells));
    const std::string expected = "refused invalid_input, or accepted with kFlagSolverFallback at " + CellText(want);
    if (!r.ok()) {
      checks.Report(name, r.error().code == Code::invalid_input, "refused " + std::string(CodeName(r.error().code)),
                    expected);
      return;
    }
    const RegionMap& map = r.value();
    if (map.flags.size() != mesh.cells()) {
      checks.Report(name, false, "accepted, flags of size " + std::to_string(map.flags.size()), expected);
      return;
    }
    const CellList got = CellsWithBit(mesh, map, Analysis::kFlagSolverFallback);
    checks.Report(name, got == want, "accepted, kFlagSolverFallback at " + CellText(got), expected);
  };
  {
    std::vector<std::uint8_t> radial = no_radial;
    radial[mesh.radial_face(7, 2)] = 1;
    one_empty("fallback.conical_empty", Classify(mesh, cut, {}, radial, {}), {{6, 2}, {7, 2}});
  }
  {
    std::vector<std::uint8_t> conical = no_conical;
    conical[mesh.conical_face(15, 1)] = 1;
    one_empty("fallback.radial_empty", Classify(mesh, cut, {}, {}, conical), {{15, 0}, {15, 1}});
  }
}

// ---------------------------------------------------------------------------
// Item 9: kFlagShockSwitch (MarkShockSwitch; DECISIONS.md item 35)
// ---------------------------------------------------------------------------
// The sixth flag is added to a finished map by a call of its own.  A marked
// face belongs to the same cells as in item 8.  The call must set the bit in
// those cells and nowhere else, leave every other bit, the regions, the
// validity and the counts as they were, and refuse arrays that do not fit.
void SwitchCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();  // 24 x 4
  const TrackedCut cut = EmptyCut(mesh, 2);
  // The map before the call: one fallback face, so that another flag is set
  // in some cells (radial (7, 2) -> cells (6, 2) and (7, 2)).
  std::vector<std::uint8_t> fallback(mesh.radial_faces(), 0);
  fallback[mesh.radial_face(7, 2)] = 1;
  const Result<RegionMap> base = Classify(mesh, cut, {}, fallback, {});
  if (!base.ok()) {
    checks.Report("switch.base_map", false, "refused " + std::string(CodeName(base.error().code)), "a region map to mark");
    return;
  }
  // The bit is set exactly in `want`, and everything else equals `before`.
  const auto judge = [&](const std::string& name, const RegionMap& before, const RegionMap& after, const Status& st, CellList want) {
    want = Sorted(std::move(want));
    if (!st.ok()) {
      checks.Report(name, false, "refused " + std::string(CodeName(st.error().code)), "kFlagShockSwitch at " + CellText(want));
      return;
    }
    const CellList got = CellsWithBit(mesh, after, Analysis::kFlagShockSwitch);
    bool rest_kept = after.region == before.region && after.valid == before.valid && after.cells_by_region == before.cells_by_region &&
                     after.flags.size() == before.flags.size();
    for (std::size_t c = 0; rest_kept && c < after.flags.size(); ++c)
      rest_kept = (after.flags[c] & ~Analysis::kFlagShockSwitch) == (before.flags[c] & ~Analysis::kFlagShockSwitch);
    checks.Report(name, got == want && rest_kept,
                  "kFlagShockSwitch at " + CellText(got) + (rest_kept ? ", the rest of the map kept" : ", THE REST OF THE MAP CHANGED"),
                  "kFlagShockSwitch at " + CellText(want) + ", the rest of the map kept");
  };
  const std::vector<std::uint8_t> no_radial(mesh.radial_faces(), 0), no_conical(mesh.conical_faces(), 0);
  // Interior faces; the cell (7, 2) then carries both face flags.
  {
    std::vector<std::uint8_t> radial = no_radial, conical = no_conical;
    radial[mesh.radial_face(8, 2)] = 1;      // cells (7, 2) and (8, 2)
    conical[mesh.conical_face(15, 1)] = 255;  // cells (15, 0) and (15, 1); any nonzero value marks
    RegionMap map = base.value();
    const Status st = Analysis::MarkShockSwitch(mesh, radial, conical, &map);
    judge("switch.interior_faces", base.value(), map, st, {{7, 2}, {8, 2}, {15, 0}, {15, 1}});
  }
  // Faces on the edges of the mesh belong to the one cell that exists.
  {
    std::vector<std::uint8_t> radial = no_radial, conical = no_conical;
    radial[mesh.radial_face(0, 3)] = 1;
    radial[mesh.radial_face(kNr, 0)] = 1;
    conical[mesh.conical_face(20, 0)] = 1;
    conical[mesh.conical_face(11, 4)] = 1;
    RegionMap map = base.value();
    const Status st = Analysis::MarkShockSwitch(mesh, radial, conical, &map);
    judge("switch.edge_faces", base.value(), map, st, {{0, 3}, {23, 0}, {20, 0}, {11, 3}});
  }
  // Nothing marked, and both arrays empty: no bit.
  {
    RegionMap map = base.value();
    const Status st = Analysis::MarkShockSwitch(mesh, no_radial, no_conical, &map);
    judge("switch.nothing_marked", base.value(), map, st, {});
    RegionMap map2 = base.value();
    const Status st2 = Analysis::MarkShockSwitch(mesh, {}, {}, &map2);
    judge("switch.both_empty", base.value(), map2, st2, {});
  }
  // One array empty marks no face of its kind.
  {
    std::vector<std::uint8_t> radial = no_radial;
    radial[mesh.radial_face(8, 2)] = 1;
    RegionMap map = base.value();
    const Status st = Analysis::MarkShockSwitch(mesh, radial, {}, &map);
    judge("switch.conical_empty", base.value(), map, st, {{7, 2}, {8, 2}});
  }
  // Refusals: Code::invalid_input and an unchanged map.
  const auto refused = [&](const std::string& name, const std::vector<std::uint8_t>& radial, const std::vector<std::uint8_t>& conical,
                           RegionMap* map, const RegionMap* before) {
    const Status st = Analysis::MarkShockSwitch(mesh, radial, conical, map);
    const bool unchanged = !map || !before || (map->flags == before->flags && map->region == before->region && map->valid == before->valid);
    checks.Report("switch.refuse." + name, !st.ok() && st.error().code == Code::invalid_input && unchanged,
                  (st.ok() ? std::string("accepted") : "refused " + std::string(CodeName(st.error().code))) +
                      (unchanged ? "" : ", THE MAP CHANGED"),
                  "refused invalid_input, the map unchanged");
  };
  {
    std::vector<std::uint8_t> marked_radial = no_radial;
    marked_radial[mesh.radial_face(8, 2)] = 1;
    RegionMap map = base.value();
    refused("null_map", marked_radial, no_conical, nullptr, nullptr);
    refused("radial_size", std::vector<std::uint8_t>(mesh.radial_faces() + 1, 1), no_conical, &map, &base.value());
    refused("conical_size", marked_radial, std::vector<std::uint8_t>(mesh.conical_faces() - 1, 1), &map, &base.value());
    RegionMap short_map = base.value();
    short_map.flags.pop_back();
    const RegionMap short_before = short_map;
    refused("flags_size", marked_radial, no_conical, &short_map, &short_before);
  }
}

// ---------------------------------------------------------------------------
// Item 10: refusals
// ---------------------------------------------------------------------------
void Refused(Checks& checks, const std::string& name, const Result<RegionMap>& r) {
  const std::string measured =
      r.ok() ? "accepted" : "refused " + std::string(CodeName(r.error().code)) + " (" + r.error().detail + ")";
  checks.Report("refuse." + name, !r.ok() && r.error().code == Code::invalid_input, measured,
                "refused invalid_input");
}

void RefusalCases(Checks& checks) {
  const MeridianMesh mesh = InteriorMesh();  // 24 x 4: 96 cells, 100 radial faces, 120 conical faces
  const TrackedCut base = ThreeFronts(mesh, TrackStatus::resolved, 2);
  const std::vector<double> tag(mesh.cells(), 0.0);
  const std::vector<std::uint8_t> radial(mesh.radial_faces(), 0), conical(mesh.conical_faces(), 0);

  // Control: the base inputs are accepted, so that each refusal below is due
  // to the one change it names.
  {
    const Result<RegionMap> r = Classify(mesh, base, tag, radial, conical);
    checks.Report("refuse.control_accepted", r.ok(), r.ok() ? "accepted" : "refused: " + r.error().Describe(),
                  "accepted");
  }

  // Tag array of the wrong size.
  Refused(checks, "tag_one_value_short", Classify(mesh, base, std::vector<double>(mesh.cells() - 1, 0.0), radial,
                                                  conical));
  Refused(checks, "tag_one_value_extra", Classify(mesh, base, std::vector<double>(mesh.cells() + 1, 0.0), radial,
                                                  conical));

  // front / contact with the wrong number of columns.
  {
    TrackedCut cut = base;
    cut.front.pop_back();
    Refused(checks, "front_one_column_short", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    ShockPoint extra;
    extra.column = mesh.ntheta();
    cut.front.push_back(extra);
    Refused(checks, "front_one_column_extra", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    cut.front.clear();
    Refused(checks, "front_empty", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    cut.contact.pop_back();
    Refused(checks, "contact_one_column_short", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    ContactPoint extra;
    extra.column = mesh.ntheta();
    cut.contact.push_back(extra);
    Refused(checks, "contact_one_column_extra", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    cut.contact.clear();
    Refused(checks, "contact_empty", Classify(mesh, cut, tag, radial, conical));
  }

  // A candidate outside the mesh: the column of an existing candidate moved
  // to -1 or to 4 (one past the last column), or a candidate added to column
  // 0, which has no front, so that only the candidate's cell range is wrong.
  {
    TrackedCut cut = base;
    cut.candidates.front().column = -1;
    Refused(checks, "candidate_column_negative", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    cut.candidates.back().column = mesh.ntheta();
    Refused(checks, "candidate_column_past_last", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    AddCandidate(&cut, 0, -1, 2, true);
    Refused(checks, "candidate_inner_negative", Classify(mesh, cut, tag, radial, conical));
  }
  {
    TrackedCut cut = base;
    AddCandidate(&cut, 0, kNr - 3, kNr, true);
    Refused(checks, "candidate_outer_past_last", Classify(mesh, cut, tag, radial, conical));
  }
  // Reading (b): a resolved material boundary whose band reaches the cell
  // index 24 of a 24-cell column.
  {
    TrackedCut cut = base;
    SetContact(&cut, 0, TrackStatus::resolved, kNr - 4, kNr, 31.5);
    Refused(checks, "contact_band_past_last", Classify(mesh, cut, tag, radial, conical));
  }

  // Fallback arrays of the wrong size (both passed).
  const std::size_t nrf = mesh.radial_faces(), ncf = mesh.conical_faces();
  Refused(checks, "radial_fallback_one_short",
          Classify(mesh, base, tag, std::vector<std::uint8_t>(nrf - 1, 0), conical));
  Refused(checks, "radial_fallback_one_extra",
          Classify(mesh, base, tag, std::vector<std::uint8_t>(nrf + 1, 0), conical));
  Refused(checks, "conical_fallback_one_short",
          Classify(mesh, base, tag, radial, std::vector<std::uint8_t>(ncf - 1, 0)));
  Refused(checks, "conical_fallback_one_extra",
          Classify(mesh, base, tag, radial, std::vector<std::uint8_t>(ncf + 1, 0)));
  Refused(checks, "fallback_sizes_swapped",
          Classify(mesh, base, tag, std::vector<std::uint8_t>(ncf, 0), std::vector<std::uint8_t>(nrf, 0)));

  // Thresholds outside 0 < tag_ambient < tag_ejecta < 1.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const struct {
    const char* name;
    double tag_ejecta, tag_ambient;
  } thresholds[] = {{"thresholds_equal", 0.5, 0.5},
                    {"thresholds_ambient_zero", 0.9, 0.0},
                    {"thresholds_ejecta_one", 1.0, 0.1},
                    {"thresholds_reversed", 0.1, 0.9},
                    {"thresholds_ambient_negative", 0.9, -0.1},
                    {"thresholds_ejecta_above_one", 1.5, 0.1},
                    {"thresholds_ambient_nan", 0.9, nan},
                    {"thresholds_ejecta_nan", nan, 0.1}};
  for (const auto& t : thresholds) {
    RegionOptions options;
    options.tag_ejecta = t.tag_ejecta;
    options.tag_ambient = t.tag_ambient;
    Refused(checks, t.name, Classify(mesh, base, tag, radial, conical, options));
  }
}

}  // namespace

int main() {
  Checks checks;
  // A failure of this program itself (a mesh of this file refused, an
  // expectation that does not fit its mesh, an exception of the standard
  // library) is status ERROR with exit status kExitTestError; the checks
  // after the last line printed were not run, and no SUMMARY line is printed.
  try {
    AmbientCases(checks);
    ResolvedCases(checks);
    UnresolvedCases(checks);
    TwoCandidateCase(checks);
    TagCases(checks);
    ContactCase(checks);
    CompositeCase(checks);
    AxisCases(checks);
    FallbackCases(checks);
    SwitchCases(checks);
    RefusalCases(checks);
  } catch (const std::exception& e) {
    std::printf("ERROR test_region_map: exception after PASS=%d FAIL=%d, the remaining checks were not run: %s\n",
                checks.pass, checks.fail, e.what());
    return kExitTestError;
  }
  std::printf("SUMMARY test_region_map: PASS=%d FAIL=%d SKIP=0\n", checks.pass, checks.fail);
  return checks.fail == 0 ? 0 : 1;
}
