// tests/test_solar_switch.cpp
//
// Stage B, group `solar`: the fifteen rows of the shock-front switch that
// need no campaign (DECISIONS.md item 35, table "Rows added to the group
// `solar`" and definitions 2 and 3; item 31, reading aa for the code and
// reading ab for the fixture of every row).  The two remaining rows of item
// 35, cap.front.odd_even and cap.zero_drive.no_switch, are scored on the
// archives of the cap campaign by tests/test_solar_campaign.cpp.
//
//   amhd-test-solar-switch --group-dir DIR --group solar --test-name NAME
//                          --examples DIR [--only FAMILY]
//
// FAMILY is one of sensor, faces, identity, quirk, configuration; without
// --only every family runs.  --examples names the directory of the card
// solar-cap-1.in, which the families sensor, identity and configuration read.
//
// What is under test
// ------------------
// MeridianOptions::shock_switch = pressure_jump_1 of MeridianSolver
// (amps_mhd/meridian_solver.hpp): at every evaluation of the live state a
// sensor marks the cells of a strong shock, a face of a marked cell takes the
// flux of the registered two-wave solver "hll" in place of the configured
// face solver, and an edge that touches such a face is rebuilt as a two-wave
// stencil (A4).  Further: the test hook MeridianOptions::
// shock_switch_test_cells, which marks listed cells in place of the sensor;
// the counters shock_cells and shock_faces; the marks of the operator sample
// (shock_cell, radial_switched, conical_switched); the two deck keys
// shock_switch and shock_switch_threshold (amps_mhd/problems/solar_deck.hpp);
// the restart layouts AMHDRST3 and AMHDRST4 (amps_mhd/meridian_restart.hpp).
// Every judged number comes from the production code through its public
// interface: Primitives(), SampleOperator(), the measures of the mesh, the
// counters, the ledger, Snapshot() / Restore(), EncodeRestart /
// DecodeRestart, and the deck layer that amhd-run uses.
//
// The test's own rules (written here from item 35; no production code of the
// sensor, of the face rule or of the edge rule is called or included)
// ------------------------------------------------------------------------
//   Sensor.  sigma = |p(i+1,j) - p(i-1,j)| / min(p(i+1,j), p(i-1,j))
//                  + |p(i,j+1) - p(i,j-1)| / min(p(i,j+1), p(i,j-1))
//            div v = [ A_r(i+1,j) (v1(i,j) + v1(i+1,j))/2 - A_r(i,j) (v1(i-1,j) + v1(i,j))/2
//                    + A_t(i,j+1) (v2(i,j) + v2(i,j+1))/2 - A_t(i,j) (v2(i,j-1) + v2(i,j))/2 ] / V
//            A cell is marked when sigma > epsilon AND div v < 0, both
//            strict.  In column mode the second term of sigma and the two
//            conical faces of div v are left out.  p [Pa], v1 = v_r (v_x on
//            the slab) and v2 = v_theta (v_y) [m/s] are the solver's
//            recovered primitives; A_r, A_t [m^2] and V [m^3] the measures of
//            the mesh; sigma is dimensionless and div v is in 1/s.  The
//            differences are those of the two neighbours, not halved (item
//            35).  A neighbour beyond a boundary is the ghost value of reading
//            ab: the cell itself beyond `copy` (and beyond `outflow`, also a
//            zero-gradient continuation), the image beyond `periodic`, the
//            mirror cell with v2 reversed beyond the axis and beyond
//            `reflect`, and the problem's own state beyond a boundary whose
//            ghost cells come from the problem (`exterior`, `inflow`).
//   Faces.   A face is switched when at least one of the two cells it
//            separates is marked.  Never switched: a collapsed face on the
//            axis, a face of an `inflow`, `outflow` or `reflect` boundary,
//            and in column mode every conical face (none carries a flux).  A
//            face of an `exterior` or `copy` boundary follows its one
//            interior cell; a periodic face follows its two cells.
//   Edges.   An edge is rebuilt when a face that meets at it is switched.  A
//            face beyond a `copy` boundary counts as the face it copies, a
//            face beyond a periodic boundary as its image (reading ab).
//            Choices of this file, for the kinds that ab does not name: a
//            face beyond `outflow` counts as the face it continues (a
//            zero-gradient continuation, like `copy`); a face beyond the axis
//            or a mirror wall counts as its mirror image (such an edge carries
//            exactly zero voltage in every solver); a face beyond `exterior`
//            or `inflow` counts as not switched (its data come from the
//            problem, and such an edge carries the problem's voltage).
//
// The rows
// --------
// family sensor
//   switch.sensor.definition   cells whose mark in the operator sample of the
//       start state differs from the test's sensor, full transport, epsilon =
//       5, over the fifteen fields and three meshes below; in addition every
//       field that must mark has a marked cell and no other field has one.
//   switch.sensor.columns      the same in column mode against the formula
//       without the polar terms; in addition, for every field that does not
//       depend on the polar coordinate, the full and the column solver mark
//       the same cells.
//   switch.sensor.quiet_wind   cells marked in the operator sample of the
//       start state of the quiet wind (the card with drive=none and the
//       switch at epsilon = 5) on 256x64, 512x128 and 1,024x256, full and
//       column transport.  The largest sigma of the test's formula and the
//       cells the test's formula marks are reported.
// family faces
//   switch.face.two_wave       three solvers hold one smooth start state: A
//       with the HLLD pair, B with the two-wave pair ("hll"), C with the HLLD
//       pair, the switch and a test list.  At every face the five fluxes and
//       the toroidal induction flux of C must equal those of B where the
//       test's face rule switches the face and those of A elsewhere, bit for
//       bit; the switch marks of C must equal the rule, and the cell marks of
//       C the list.  The row requires a switched radial and a switched
//       conical face at which A and B differ in at least one bit.
//   switch.edge.two_wave       judged as DECISIONS.md item 36 says (owner,
//       22 December 2026), bit for bit.  (1) At first order, where the
//       stencil of an edge reads only the faces that touch it: the voltage
//       of C equals that of B at an edge that the test's edge rule rebuilds
//       and that of A at EVERY other edge.  (2) At second order: C equals B
//       at a rebuilt edge, and C equals A at every edge none of whose eight
//       stencil faces is switched.  The number of the row is the count of
//       edges that break (1) or (2).  An edge at second order that touches
//       no switched face but has one among the eight faces of its stencil
//       (two faces away along a fan; those faces enter the limited slopes)
//       reads the weights of the solver that served that face, as rule A4
//       has it for a fallback face; no run of the three holds its
//       reference, so it is counted and reported with its largest
//       difference from A and compared with nothing.  The row requires, at
//       each order, a rebuilt edge at which A and B differ.  Kept as an
//       additional record without a vote: the number as reading ab first
//       had it (A at every other edge at second order too).
// family identity
//   switch.off.identity        200 accepted steps of the card on 64x16 with
//       drive=localized, once with shock_switch=none and once with
//       pressure-jump-1 at the threshold 1e300: the state arrays, the clock,
//       the effective and the raw ledger, the boundary totals, the drift
//       scale and every counter bit for bit; the run with the switch marks
//       no cell.
//   switch.quiet.preserved     the card with drive=none (balance=steady-wind-1,
//       the subtracted mode) on 64x16 and 256x64, full and columns, every
//       cell in the test list, 100 accepted steps, judged as DECISIONS.md
//       item 36 says (owner, 22 December 2026): the number of the row is the
//       count of state array elements whose VALUE differs from the start
//       state (a zero of either sign is zero) plus the count of elements
//       whose BITS differ from the same run without the switch after the
//       same 100 steps (the clock of each run counts as one element).  The
//       counter of switched faces must equal the faces the face rule
//       switches times two evaluations per accepted step.  Reported: the
//       elements whose zero changed sign (the stored conical flux of a
//       radial field starts as -0 and is +0 after the first induction
//       update, with or without the switch), and, without a vote, the
//       number as reading ab first had it (bits against the start state).
// family quirk (definition 2: Quirk 1994; Hanawa, Mikami & Matsumoto 2008)
//   switch.planar.symmetry     definition 2 without the perturbed cells, hydro
//       and parallel, with the switch, to 0.4 s: every row of the state
//       arrays and of the marks of the final operator sample equals the
//       first row bit for bit; at least one cell is marked.
//   switch.quirk.hydro         |s(50,1) - s(50,0)| at 0.4 s with s = p /
//       rho^gamma in Pa (kg/m^3)^-gamma, with the switch, no field.
//   switch.quirk.parallel      the same with the field along the shock normal.
//   switch.quirk.ledger        the largest |residual| / scale over the lines of
//       the effective ledger of the parallel run at 0.4 s; a line of zero
//       scale must have a residual of exactly zero.
//   switch.quirk.ct_drift      the counter max_flux_drift of that run.
//   switch.restart.bitwise     a second run of that case, written to restart
//       bytes at 0.2 s, decoded, restored into a new solver and continued to
//       0.4 s, against the uninterrupted run: the restart bytes of the two
//       final states bit for bit; the record at 0.2 s is AMHDRST4 and its
//       counters of the switch are not zero.
//   switch.fault.off           definition 3: the judged number of the hydro
//       run without the switch must exceed 0.05 and that of the same run with
//       the switch must not.
// family configuration
//   switch.configuration       wrong outcomes among the deck, solver and
//       restart cases of reading ab (listed at ConfigurationRow).
// Gates: the constants below, from the table of item 35.
//
// Fixtures (reading ab; a choice that ab leaves open is marked "choice")
// --------------------------------------------------------------------
// Common: gamma = 5/3, mu0 = kMu0 of the library, the HLLD pair, second
// order with the MC limiter, Courant number 0.35, unless a row says
// otherwise.
//
// Sensor fields (switch.sensor.*).  Piecewise constant by cell, with every
// step on a cell face, so that the solver's cell integrals are exact; rho0 =
// 1 kg/m^3, p0 = 1 Pa, U = 0.1 m/s, no magnetic field (the sensor reads only
// p and v).  A band (choice) is a run of cells first <= k < end along one
// coordinate whose value is `ratio` times the value outside; along a
// coordinate with nk cells first = nk/4 and end = 3 nk/4.  The velocity
// along that coordinate is +U before the band, -U from its first cell to
// its middle (k < nk/2), +U from the middle to its end and -U after it: the
// flow converges on both faces of the band (high pressure on the low side at
// one face and on the high side at the other) and diverges at the middle and
// outside, where the pressure is uniform.  A band rather than a single step
// keeps the same fields on periodic and non-periodic meshes: a single step
// on a periodic coordinate is two steps.  Fields, each across the first and
// across the second coordinate:
//   p3            pressure ratio 3, converging          sigma = 2        no mark
//   p7            pressure ratio 7, converging          sigma = 6        marks
//   p7.diverging  pressure ratio 7, flow reversed       div v > 0        no mark
//   p7.still      pressure ratio 7, no flow             div v = 0        no mark
//   rho7          density ratio 7 at uniform pressure, converging        no mark
//   p.below       pressure ratio 6(1 - 1e-6)            sigma = 5 - 6e-6 no mark
//   p.above       pressure ratio 6(1 + 1e-6)            sigma = 5 + 6e-6 marks
// and `corner`: pressure 3.6 against 1 in the rectangle where both bands
// overlap, converging flow along both coordinates; only the four cells at
// its corners reach sigma = 2.6 + 2.6 = 5.2 and are marked.
// Meshes: the slab of 32x16 cells on 0 <= x <= 1 m, 0 <= y <= 0.5 m with
// `copy` boundaries in x and periodic boundaries in y; the same slab with
// `copy` boundaries in y; the spherical mesh of 32x16 cells between 1 m and
// 2 m and from the axis to the equator with `exterior` radial boundaries,
// the axis and a `reflect` equator.  A point outside the mesh takes the
// state of the nearest cell, so the field is uniform along the normal next
// to an `exterior` boundary and its ghost value is the fixture's state of
// the boundary cell.  On the sphere the polar velocity is odd through the
// axis and the equator, as their ghost cells make it.
// Column mode: the solver refuses data with a polar velocity in column mode
// (Create, "column mode needs data with purely radial flow and field"), so
// there every field is taken with its polar velocity set to zero (choice);
// the column formula reads no polar velocity.  A field "must mark" in column
// mode when it must mark in full mode and has no band across the second
// coordinate (the column formula has no polar term); every other field must
// mark nothing in column mode.
//
// Smooth states (switch.face.two_wave, switch.edge.two_wave).  No gate
// depends on them.  The slab, with xi = (x - x_lo)/L_x and eta = (y -
// y_w)/L_y, y_w the mirror wall when the slab has one (else y_lo), and
// B_ref = sqrt(mu0) T:
//   rho = 1 + 0.2 cos(2 pi xi) cos(2 pi eta)              [kg/m^3]
//   p   = 1 + 0.15 sin(2 pi xi) cos(2 pi eta)             [Pa]
//   v_x = 0.3 + 0.1 cos(2 pi xi) cos(2 pi eta)            [m/s]
//   v_y = 0.2 sin(2 pi eta) (1 + 0.5 cos(2 pi xi))        [m/s]
//   v_z = 0.1 + 0.25 sin(2 pi xi) cos(2 pi eta)           [m/s]
//   A_z = B_ref L_y [0.8 eta + 0.05 sin(2 pi eta) (1 + 0.3 cos(2 pi xi))]  [Wb per m of depth]
//   B_x = dA_z/dy, B_y = -dA_z/dx                         [T]
//   B_z = B_ref [0.3 + 0.2 cos(2 pi xi) cos(2 pi eta)]    [T]
// Admissible for the kinds of the slab: every function has the period L_x in
// x and L_y in y (A_z apart from its linear term), so it continues smoothly
// through a periodic boundary; v_y and B_y are odd and everything else even
// about eta = 0, and A_z is exactly zero along the wall (eta is computed as
// exactly 0 there), so the wall carries exactly zero magnetic flux, as kind
// `reflect` requires; `copy` and `exterior` accept any state (an exterior
// ghost cell takes these functions at its own centroid).
// The sphere, r in [1, 2] m, s = (r - 1 m)/(1 m), theta_e the equator face:
//   rho     = 1 + 0.2 cos(2 theta) cos(pi s)
//   p       = 1 + 0.15 cos(2 theta) sin(pi s)
//   v_r     = 3 [1 + 0.1 cos(2 theta) cos(pi s)]
//   v_theta = 0.3 sin(2 theta) (1 + 0.2 s)
//   v_phi   = Omega R, Omega = 0.2 [1 + 0.3 cos(2 theta) s] rad/s, R = r sin(theta)
//   Psi     = Psi0 (1 - cos theta) + Psi1 q(s) sin^2(theta) sin(theta_e - theta),
//             q = 1 + 0.5 s, Psi0 = 2 pi 0.5 B_ref (1 m)^2, Psi1 = 2 pi 0.2 B_ref (1 m)^2
//   B_r     = (dPsi/dtheta) / (2 pi r^2 sin theta),  B_theta = -(dPsi/dr) / (2 pi r sin theta)
//   B_phi   = beta R, beta = 0.3 B_ref [1 + 0.2 cos(2 theta) s] / (1 m)
// Admissible: Psi is exactly 0 on the axis for every r (a flux function
// constant along the axis) and exactly Psi0 (1 - cos theta_e) on the equator
// for every r (exactly zero flux through the mirror wall); v_theta and
// B_theta are odd through the axis and the equator, the rest even, and
// Omega and beta are regular there; v_r is at least 2.7 m/s while the fast
// speed is below 2 m/s everywhere, so the flow is superfast at the
// `inflow` face (as kind inflow requires) and at the `outflow` face (no
// characteristic enters); `exterior` accepts any state.
// Meshes and boundaries (inner, outer, lower, upper; choice of sizes): the
// slab of 24x16 cells on [0, 1.5] x [0, 1] m as (copy, exterior, periodic,
// periodic), (periodic, periodic, reflect, exterior) and (exterior, copy,
// copy, reflect); the spherical mesh of 24x16 cells between 1 and 2 m from
// the axis to the equator as (inflow, outflow, axis, reflect) and as
// (exterior, exterior, axis, reflect).
// Lists of the test hook: `scattered` (choice: the cells with (3 i + 5 j)
// divisible by 7), `every` cell, and `frame` (the cells next to each of the
// four boundaries).
//
// Definition 2 (family quirk): the slab of 128x16 cells on 0 <= x <= 1 m,
// -1/16 <= y <= 1/16 m, faces at whole multiples of 1/128 m; `copy` in x,
// periodic in y.  Cells left of the face x = 51/128 m: rho = 3.692 kg/m^3,
// v_x = -0.625 m/s, p = 26.85 Pa; right of it rho = 1 kg/m^3, v_x = -5 m/s,
// p = 0.6 Pa; in the cells (50, j) with j even, rho = 3.557 kg/m^3, v_x =
// -0.406 m/s, p = 25.54 Pa.  `parallel`: B_x = sqrt(mu0) T.  The flux
// function at the face y_k is k times the flux of one row of cells, B_x dy
// rounded to 48 significant bits (choice): then every row of radial faces
// holds the same flux bit for bit, which switch.planar.symmetry needs, and
// B_x differs from sqrt(mu0) T by less than 2^-48 of itself.  HLLD pair,
// order 2, Courant number 0.35, `pressure-jump-1` with epsilon = 5.  Every
// run of the family lands on 0.2 s and then on 0.4 s (choice: the restart
// row needs both of its runs to land on 0.2 s, and the other runs are made
// alike).  The judged number at the start is checked to be 0.037 (to the two
// digits definition 2 gives); otherwise the fixture is wrong and the family
// is ERROR.
//
// Cap decks (families sensor, identity, configuration): the card
// examples/solar-cap-1.in with nr, ntheta, drive and transport replaced
// (tests/support/child_process.hpp, WithDeckValue) and, for a run with the
// switch, the lines `shock_switch=pressure-jump-1` and
// `shock_switch_threshold=...` appended (the card does not contain the two
// keys); resolved by Solar::CapDeckSchema, ParseConfig, ResolveCapDeck,
// MakeCapMesh and MakeCapProblem.  The test list of switch.quiet.preserved
// is set on the resolved options (no deck key exists for it).
//
// Units: SI throughout; times in seconds from the start of a run (0 s).
// Status rules (root AGENTS.md): PASS when the criterion was evaluated and
// met, FAIL when it was evaluated and not met.  A failure of the
// infrastructure, or a fixture that does not do what its row needs (a
// refused creation, a run that cannot be advanced, a control that does not
// hold, a start value that is not the one of definition 2), throws from
// Take / Need / Require and leaves every unwritten row of its family ERROR,
// never PASS.  No gate is loosened here: every gate is a constant below with
// its source in item 35.  Deterministic, one thread.
#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/sha256.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

using Clock = std::chrono::steady_clock;
using Sample = MeridianSolver::OperatorSample;

// ---------------------------------------------------------------------------
// Gates of DECISIONS.md item 35 (table "Rows added to the group `solar`").
// ---------------------------------------------------------------------------
// switch.sensor.*, switch.face.two_wave, switch.edge.two_wave,
// switch.off.identity, switch.quiet.preserved, switch.planar.symmetry,
// switch.restart.bitwise, switch.configuration: exact (0 cells, 0 bits,
// 0 wrong outcomes).
constexpr double kExactGate = 0.0;
// switch.quirk.hydro, switch.quirk.parallel and the two sides of
// switch.fault.off (definition 3): the criterion of the Athena++ test.
constexpr double kQuirkGate = 0.05;
// switch.quirk.ledger, as cap.ledger.
constexpr double kLedgerGate = 1e-10;
// switch.quirk.ct_drift, as cap.ct_drift.
constexpr double kDriftGate = 1e-12;

// The threshold epsilon of the sensor wherever a row evaluates it (item 35).
constexpr double kEpsilon = 5.0;
// A threshold that no sigma reaches (reading ab, switch.off.identity).
constexpr double kUnreachableThreshold = 1e300;
// Its deck spelling and the one of kEpsilon.
const char kUnreachableText[] = "1e300";
const char kEpsilonText[] = "5";

// Lines that turn the switch on in a deck (the card has neither key).
std::string SwitchLines(const std::string& threshold) {
  return "shock_switch=pressure-jump-1\nshock_switch_threshold=" + threshold + "\n";
}

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
bool SameBitsAt(const std::vector<double>& a, const std::vector<double>& b, std::size_t k) {
  return std::memcmp(&a[k], &b[k], sizeof(double)) == 0;
}
std::uint64_t BitDifferences(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return std::max(a.size(), b.size()) + 1;
  std::uint64_t n = 0;
  for (std::size_t k = 0; k < a.size(); ++k)
    if (!SameBitsAt(a, b, k)) ++n;
  return n;
}
double Count(std::uint64_t n) { return static_cast<double>(n); }
std::string Cell(int i, int j) { return "(" + std::to_string(i) + ", " + std::to_string(j) + ")"; }

// A running count with the first place where it grew.
struct Tally {
  std::uint64_t n = 0;
  std::string first;
  void Add(std::uint64_t k, const std::string& where) {
    if (k > 0 && first.empty()) first = where;
    n += k;
  }
};

// ---------------------------------------------------------------------------
// Boundary layout and the test's own face and edge rules (header)
// ---------------------------------------------------------------------------
struct Layout {
  int nr = 0, nt = 0;
  MeridianBoundary inner = MeridianBoundary::exterior, outer = MeridianBoundary::exterior;
  MeridianBoundary lower = MeridianBoundary::axis, upper = MeridianBoundary::axis;
  bool columns = false;
};
Layout LayoutOf(const MeridianMesh& mesh, const MeridianOptions& o) {
  Layout L;
  L.nr = mesh.nr();
  L.nt = mesh.ntheta();
  L.inner = o.inner;
  L.outer = o.outer;
  L.lower = o.lower;
  L.upper = o.upper;
  L.columns = o.transport == MeridianTransport::columns;
  return L;
}

// Marks per cell (1: marked), indexed like MeridianMesh::cell(i, j) = i nt + j.
using Marks = std::vector<std::uint8_t>;
bool Marked(const Layout& L, const Marks& m, int i, int j) {
  return m[static_cast<std::size_t>(i) * static_cast<std::size_t>(L.nt) + static_cast<std::size_t>(j)] != 0;
}

// The face rule for the radial face (i_f, j), 0 <= i_f <= nr, 0 <= j < nt;
// it separates the cells (i_f - 1, j) and (i_f, j).
bool RadialRule(const Layout& L, const Marks& m, int i_f, int j) {
  if (i_f > 0 && i_f < L.nr) return Marked(L, m, i_f - 1, j) || Marked(L, m, i_f, j);
  const bool inner = i_f == 0;
  const MeridianBoundary kind = inner ? L.inner : L.outer;
  // exterior, copy: the one interior cell.
  if (kind == MeridianBoundary::exterior || kind == MeridianBoundary::copy) return Marked(L, m, inner ? 0 : L.nr - 1, j);
  // periodic: the two cells the face separates, (nr - 1, j) and (0, j).
  if (kind == MeridianBoundary::periodic) return Marked(L, m, L.nr - 1, j) || Marked(L, m, 0, j);
  // inflow, outflow: no Riemann problem is posed.  (axis and reflect do not
  // exist on radial boundaries.)
  return false;
}

// The face rule for the conical face (i, j_f), 0 <= i < nr, 0 <= j_f <= nt;
// it separates the cells (i, j_f - 1) and (i, j_f).
bool ConicalRule(const Layout& L, const Marks& m, int i, int j_f) {
  if (L.columns) return false;  // column mode: no conical face carries a flux
  if (j_f > 0 && j_f < L.nt) return Marked(L, m, i, j_f - 1) || Marked(L, m, i, j_f);
  const bool lower = j_f == 0;
  const MeridianBoundary kind = lower ? L.lower : L.upper;
  if (kind == MeridianBoundary::exterior || kind == MeridianBoundary::copy) return Marked(L, m, i, lower ? 0 : L.nt - 1);
  if (kind == MeridianBoundary::periodic) return Marked(L, m, i, L.nt - 1) || Marked(L, m, i, 0);
  // axis: a collapsed face; reflect: a mirror wall.
  return false;
}

// The face rule for a radial face whose angular index may lie beyond an
// angular boundary (header, "Edges").
bool RadialRuleBeyond(const Layout& L, const Marks& m, int i_f, int j) {
  if (j < 0 || j >= L.nt) {
    const bool low = j < 0;
    const MeridianBoundary kind = low ? L.lower : L.upper;
    if (kind == MeridianBoundary::periodic)
      j = low ? j + L.nt : j - L.nt;  // the image
    else if (kind == MeridianBoundary::copy)
      j = low ? 0 : L.nt - 1;  // the face it copies
    else if (kind == MeridianBoundary::axis || kind == MeridianBoundary::reflect)
      j = low ? -1 - j : 2 * L.nt - 1 - j;  // the mirror image
    else
      return false;  // exterior: data of the problem
  }
  return RadialRule(L, m, i_f, j);
}

// The same for a conical face whose radial index may lie beyond a radial
// boundary.
bool ConicalRuleBeyond(const Layout& L, const Marks& m, int i, int j_f) {
  if (i < 0 || i >= L.nr) {
    const bool low = i < 0;
    const MeridianBoundary kind = low ? L.inner : L.outer;
    if (kind == MeridianBoundary::periodic)
      i = low ? i + L.nr : i - L.nr;  // the image
    else if (kind == MeridianBoundary::copy || kind == MeridianBoundary::outflow)
      i = low ? 0 : L.nr - 1;  // the face it copies (continues)
    else
      return false;  // exterior, inflow: data of the problem
  }
  return ConicalRule(L, m, i, j_f);
}

// The edge rule for the edge (i, j), 0 <= i <= nr, 0 <= j <= nt: the radial
// faces (i, j - 1) and (i, j) and the conical faces (i - 1, j) and (i, j)
// meet at it.
bool EdgeRule(const Layout& L, const Marks& m, int i, int j) {
  return RadialRuleBeyond(L, m, i, j - 1) || RadialRuleBeyond(L, m, i, j) || ConicalRuleBeyond(L, m, i - 1, j) ||
         ConicalRuleBeyond(L, m, i, j);
}

// switch.edge.two_wave at second order (DECISIONS.md item 36): whether a
// switched face lies two faces away from the edge along one of its fans
// (conical faces (i - 2, j) and (i + 1, j), radial faces (i, j - 2) and
// (i, j + 1)).  Those faces are the outer neighbours in the limited slopes
// of the second-order edge stencil (A4); their upwind velocities carry the
// weights of the solver that served them.  With the four faces of EdgeRule
// they are the eight faces the stencil of the edge reads.  An edge that is
// not rebuilt and for which this is false must equal A bit for bit; one for
// which it is true is counted and compared with nothing.
bool SlopeNeighbourSwitched(const Layout& L, const Marks& m, int i, int j) {
  return ConicalRuleBeyond(L, m, i - 2, j) || ConicalRuleBeyond(L, m, i + 1, j) || RadialRuleBeyond(L, m, i, j - 2) ||
         RadialRuleBeyond(L, m, i, j + 1);
}

// ---------------------------------------------------------------------------
// The test's own sensor (header, "Sensor")
// ---------------------------------------------------------------------------
// Pressure [Pa] and the velocities along the two mesh directions [m/s].
struct PV {
  double p = 0.0, v1 = 0.0, v2 = 0.0;
};

struct SensorState {
  const MeridianMesh* mesh = nullptr;
  Layout layout;
  const MeridianPrimitives* prim = nullptr;
  // Ghost value of the cell (i, j), one index outside the mesh, beyond a
  // boundary whose ghost cells come from the problem.
  std::function<PV(int, int)> from_problem;
};

// The value the sensor reads for the cell (i, j); at most one index lies
// outside the mesh, by one cell.
PV ValueAt(const SensorState& s, int i, int j) {
  const Layout& L = s.layout;
  if (i < 0 || i >= L.nr) {
    const bool low = i < 0;
    const MeridianBoundary kind = low ? L.inner : L.outer;
    if (kind == MeridianBoundary::periodic) return ValueAt(s, low ? i + L.nr : i - L.nr, j);
    if (kind == MeridianBoundary::copy || kind == MeridianBoundary::outflow) return ValueAt(s, low ? 0 : L.nr - 1, j);
    return s.from_problem(i, j);  // exterior, inflow
  }
  if (j < 0 || j >= L.nt) {
    const bool low = j < 0;
    const MeridianBoundary kind = low ? L.lower : L.upper;
    if (kind == MeridianBoundary::periodic) return ValueAt(s, i, low ? j + L.nt : j - L.nt);
    if (kind == MeridianBoundary::copy) return ValueAt(s, i, low ? 0 : L.nt - 1);
    if (kind == MeridianBoundary::axis || kind == MeridianBoundary::reflect) {
      PV mirror = ValueAt(s, i, low ? -1 - j : 2 * L.nt - 1 - j);
      mirror.v2 = -mirror.v2;  // the polar velocity is odd through the axis and a mirror wall
      return mirror;
    }
    return s.from_problem(i, j);  // exterior
  }
  const std::size_t c = s.mesh->cell(i, j);
  return PV{s.prim->p[c], s.prim->v_r[c], s.prim->v_theta[c]};
}

struct SensorValue {
  double sigma = 0.0;       // dimensionless
  double divergence = 0.0;  // 1/s
  bool marked = false;
};
SensorValue EvaluateSensor(const SensorState& s, int i, int j, bool columns, double epsilon) {
  const MeridianMesh& m = *s.mesh;
  const PV c = ValueAt(s, i, j), west = ValueAt(s, i - 1, j), east = ValueAt(s, i + 1, j);
  SensorValue r;
  r.sigma = std::fabs(east.p - west.p) / std::fmin(east.p, west.p);
  double outflow = m.area_r_m2(i + 1, j) * (0.5 * (c.v1 + east.v1)) - m.area_r_m2(i, j) * (0.5 * (west.v1 + c.v1));
  if (!columns) {
    const PV south = ValueAt(s, i, j - 1), north = ValueAt(s, i, j + 1);
    r.sigma += std::fabs(north.p - south.p) / std::fmin(north.p, south.p);
    outflow += m.area_theta_m2(i, j + 1) * (0.5 * (c.v2 + north.v2)) - m.area_theta_m2(i, j) * (0.5 * (south.v2 + c.v2));
  }
  r.divergence = outflow / m.volume_m3(i, j);
  r.marked = r.sigma > epsilon && r.divergence < 0.0;
  return r;
}

// ---------------------------------------------------------------------------
// A problem that is piecewise constant by cell
// ---------------------------------------------------------------------------
// The state of a point is the state of the cell that contains it; a point
// outside the mesh takes the nearest cell.  The poloidal field is either
// zero or uniform along the first coordinate of the slab, given as the flux
// of one row of cells `row_flux_Wb` [Wb per m of depth]; the flux function
// at the face y_k is then exactly k times it (header, definition 2).
int CellIndex(const std::vector<double>& face, double x) {
  const int n = static_cast<int>(face.size()) - 1;
  const int k = static_cast<int>(std::upper_bound(face.begin(), face.end(), x) - face.begin()) - 1;
  return std::min(std::max(k, 0), n - 1);
}
int NearestFace(const std::vector<double>& face, double x) {
  const int n = static_cast<int>(face.size()) - 1;
  int k = static_cast<int>(std::lower_bound(face.begin(), face.end(), x) - face.begin());
  k = std::min(std::max(k, 0), n);
  if (k > 0 && std::fabs(face[static_cast<std::size_t>(k) - 1] - x) < std::fabs(face[static_cast<std::size_t>(k)] - x)) --k;
  return k;
}

class CellwiseField final : public MeridianProblem {
 public:
  using CellState = std::function<MeridianState(int, int)>;
  CellwiseField(std::string name, std::vector<double> x1_face, std::vector<double> x2_face, CellState cell, double row_flux_Wb)
      : name_(std::move(name)), x1_(std::move(x1_face)), x2_(std::move(x2_face)), cell_(std::move(cell)), row_flux_(row_flux_Wb) {
    // B_x [T] of the uniform field: the row flux over the (uniform) row height.
    bx_ = row_flux_ == 0.0 ? 0.0 : row_flux_ / (x2_[1] - x2_[0]);
  }
  std::string Name() const override { return name_; }
  // Steps on cell faces: the data contain jumps (item 19 label).
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override { return Cell(CellIndex(x1_, at.x1), CellIndex(x2_, at.x2)); }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    return row_flux_ == 0.0 ? 0.0 : row_flux_ * static_cast<double>(NearestFace(x2_, at.x2));
  }
  // The state of the cell (i, j), indices clamped to the mesh.
  MeridianState Cell(int i, int j) const {
    const int n1 = static_cast<int>(x1_.size()) - 1, n2 = static_cast<int>(x2_.size()) - 1;
    MeridianState s = cell_(std::min(std::max(i, 0), n1 - 1), std::min(std::max(j, 0), n2 - 1));
    s.B = Vec3{bx_, 0.0, 0.0};
    return s;
  }

 private:
  std::string name_;
  std::vector<double> x1_, x2_;
  CellState cell_;
  double row_flux_ = 0.0, bx_ = 0.0;
};

std::vector<double> UniformFaces(int n, double lo, double width) {
  std::vector<double> f(static_cast<std::size_t>(n) + 1);
  for (int k = 0; k <= n; ++k) f[static_cast<std::size_t>(k)] = lo + width * static_cast<double>(k) / static_cast<double>(n);
  return f;
}

// ---------------------------------------------------------------------------
// family sensor: switch.sensor.definition, switch.sensor.columns
// ---------------------------------------------------------------------------
constexpr double kRho0 = 1.0;  // kg/m^3
constexpr double kP0 = 1.0;    // Pa
constexpr double kU = 0.1;     // m/s

// A band of cells first <= k < end; the flow along its coordinate (header).
struct Band {
  int first = 0, middle = 0, end = 0;
  bool Inside(int k) const { return k >= first && k < end; }
  double Sign(int k) const { return k < first ? 1.0 : k < middle ? -1.0 : k < end ? 1.0 : -1.0; }
};
Band BandOf(int n) { return Band{n / 4, n / 2, 3 * n / 4}; }

struct SensorField {
  std::string name;
  bool across1 = false, across2 = false;  // a band along the first / the second coordinate
  double ratio = 1.0;                     // inside over outside
  bool density = false;                   // the band is in density at uniform pressure
  double flow = 1.0;                      // +1 converging on the band's faces, -1 diverging, 0 no flow
  bool marks = false;                     // full mode: must mark (else must mark nothing)
};

std::vector<SensorField> SensorFields() {
  const double below = 6.0 * (1.0 - 1e-6), above = 6.0 * (1.0 + 1e-6);
  std::vector<SensorField> f;
  for (int d = 1; d <= 2; ++d) {
    const bool a1 = d == 1, a2 = d == 2;
    const std::string along = d == 1 ? ".x1" : ".x2";
    f.push_back({"p3" + along, a1, a2, 3.0, false, 1.0, false});
    f.push_back({"p7" + along, a1, a2, 7.0, false, 1.0, true});
    f.push_back({"p7.diverging" + along, a1, a2, 7.0, false, -1.0, false});
    f.push_back({"p7.still" + along, a1, a2, 7.0, false, 0.0, false});
    f.push_back({"rho7" + along, a1, a2, 7.0, true, 1.0, false});
    f.push_back({"p.below" + along, a1, a2, below, false, 1.0, false});
    f.push_back({"p.above" + along, a1, a2, above, false, 1.0, true});
  }
  f.push_back({"corner", true, true, 3.6, false, 1.0, true});
  return f;
}

MeridianState FieldCell(const SensorField& f, const Band& b1, const Band& b2, bool polar_velocity, int i, int j) {
  const bool inside = (!f.across1 || b1.Inside(i)) && (!f.across2 || b2.Inside(j));
  MeridianState s;
  s.rho = (f.density && inside) ? f.ratio * kRho0 : kRho0;
  s.p = (!f.density && inside) ? f.ratio * kP0 : kP0;
  if (f.flow != 0.0) {
    s.v.x = f.across1 ? f.flow * kU * b1.Sign(i) : 0.0;
    s.v.y = (f.across2 && polar_velocity) ? f.flow * kU * b2.Sign(j) : 0.0;
  }
  return s;
}

struct SensorMesh {
  std::string name;
  MeridianMesh mesh;
  MeridianBoundary inner, outer, lower, upper;
};
std::vector<SensorMesh> SensorMeshes() {
  const MeridianMesh slab = Take(MeridianMesh::CartesianFromFaces(UniformFaces(32, 0.0, 1.0), UniformFaces(16, 0.0, 0.5)), "sensor slab");
  MeridianMeshSpec spec;
  spec.r_min_m = 1.0;
  spec.r_max_m = 2.0;
  spec.theta_min_rad = 0.0;
  spec.theta_max_rad = 0.5 * kPi;
  spec.nr = 32;
  spec.ntheta = 16;
  spec.spacing = RadialSpacing::uniform;
  const MeridianMesh sphere = Take(MeridianMesh::Create(spec), "sensor sphere");
  std::vector<SensorMesh> m;
  m.push_back({"slab 32x16, copy x, periodic y", slab, MeridianBoundary::copy, MeridianBoundary::copy, MeridianBoundary::periodic,
               MeridianBoundary::periodic});
  m.push_back({"slab 32x16, copy x, copy y", slab, MeridianBoundary::copy, MeridianBoundary::copy, MeridianBoundary::copy,
               MeridianBoundary::copy});
  m.push_back({"sphere 32x16, exterior r, axis, reflect equator", sphere, MeridianBoundary::exterior, MeridianBoundary::exterior,
               MeridianBoundary::axis, MeridianBoundary::reflect});
  return m;
}

struct SensorTally {
  std::uint64_t fields = 0, cells = 0, solver_marked = 0, test_marked = 0;
  Tally differing;                 // cells whose mark differs from the test's sensor
  Tally must_mark_without;         // fields that must mark and have no marked cell
  Tally must_not_with;             // fields that must not mark and have a marked cell
  double smallest_marked_sigma = std::numeric_limits<double>::infinity();
  double largest_unmarked_converging_sigma = 0.0;  // cells with div v < 0 that the solver did not mark
};

// One field on one mesh in one mode: the solver's marks, checked against the
// test's sensor into `t`.
Marks EvaluateField(const SensorMesh& sm, const SensorField& f, bool columns, SensorTally* t) {
  const MeridianMesh& mesh = sm.mesh;
  const Band b1 = BandOf(mesh.nr()), b2 = BandOf(mesh.ntheta());
  const bool polar_velocity = !columns;
  auto problem = std::make_shared<CellwiseField>(
      "fixture/switch-sensor(" + f.name + (columns ? ", no polar velocity" : "") + ")", mesh.r_face_m(), mesh.theta_face_rad(),
      [f, b1, b2, polar_velocity](int i, int j) { return FieldCell(f, b1, b2, polar_velocity, i, j); }, 0.0);
  MeridianOptions o;
  o.inner = sm.inner;
  o.outer = sm.outer;
  o.lower = sm.lower;
  o.upper = sm.upper;
  o.transport = columns ? MeridianTransport::columns : MeridianTransport::full;
  o.shock_switch = MeridianShockSwitch::pressure_jump_1;
  o.shock_switch_threshold = kEpsilon;
  const std::string what = f.name + " on the " + sm.name + (columns ? ", columns" : ", full");
  const MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, o, 0.0), "create " + what);
  const MeridianPrimitives prim = Take(s.Primitives(), "primitives of " + what);
  const Sample op = Take(s.SampleOperator(), "operator sample of " + what);
  Require(op.shock_cell.size() == mesh.cells() && prim.p.size() == mesh.cells(), "sizes of the operator sample of " + what);
  SensorState st;
  st.mesh = &mesh;
  st.layout = LayoutOf(mesh, o);
  st.prim = &prim;
  st.from_problem = [&problem](int i, int j) {
    const MeridianState c = problem->Cell(i, j);
    return PV{c.p, c.v.x, c.v.y};
  };
  const bool must_mark = columns ? (f.marks && !f.across2) : f.marks;
  std::uint64_t marked_here = 0;
  for (int i = 0; i < mesh.nr(); ++i)
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const SensorValue v = EvaluateSensor(st, i, j, columns, kEpsilon);
      const bool solver = op.shock_cell[mesh.cell(i, j)] != 0;
      ++t->cells;
      if (solver) {
        ++marked_here;
        ++t->solver_marked;
        t->smallest_marked_sigma = std::fmin(t->smallest_marked_sigma, v.sigma);
      } else if (v.divergence < 0.0) {
        t->largest_unmarked_converging_sigma = std::fmax(t->largest_unmarked_converging_sigma, v.sigma);
      }
      if (v.marked) ++t->test_marked;
      if (solver != v.marked)
        t->differing.Add(1, what + ", cell " + Cell(i, j) + ": solver " + (solver ? "marks" : "does not mark") + ", sigma " +
                                Fmt(v.sigma) + ", div v " + Fmt(v.divergence) + " 1/s");
    }
  ++t->fields;
  if (must_mark && marked_here == 0) t->must_mark_without.Add(1, what);
  if (!must_mark && marked_here > 0) t->must_not_with.Add(1, what + " (" + std::to_string(marked_here) + " cells)");
  return op.shock_cell;
}

void SensorRows(Rows& rows) {
  const auto t0 = Clock::now();
  const std::vector<SensorMesh> meshes = SensorMeshes();
  const std::vector<SensorField> fields = SensorFields();
  SensorTally full, cols;
  Tally symmetric;  // cells marked differently by the full and the column solver, fields without polar dependence
  std::uint64_t symmetric_fields = 0;
  for (const SensorMesh& sm : meshes)
    for (const SensorField& f : fields) {
      const Marks a = EvaluateField(sm, f, false, &full);
      const Marks b = EvaluateField(sm, f, true, &cols);
      if (f.across2) continue;  // depends on the polar coordinate
      ++symmetric_fields;
      for (std::size_t c = 0; c < a.size(); ++c)
        if (a[c] != b[c]) symmetric.Add(1, f.name + " on the " + sm.name + ", cell index " + std::to_string(c));
    }
  const double elapsed = Since(t0);
  const std::string fixture =
      std::to_string(fields.size()) +
      " piecewise-constant fields (bands of pressure ratio 3, 7 with converging, diverging and no flow, 6(1 - 1e-6) and "
      "6(1 + 1e-6), a density band of ratio 7 at uniform pressure, each across either coordinate, and a corner of 3.6 against 1) "
      "on three meshes (slab 32x16 with copy x and periodic y, the same with copy y, sphere 32x16 with exterior radial "
      "boundaries, the axis and a reflect equator); epsilon = 5; the marks of the operator sample of the start state against "
      "the test's own formula from the recovered primitives and the mesh's areas and volumes";
  const auto extras = [](const SensorTally& t) {
    return Extra{{"fields", Count(t.fields)},
                 {"cells_evaluated", Count(t.cells)},
                 {"cells_marked_by_solver", Count(t.solver_marked)},
                 {"cells_marked_by_test", Count(t.test_marked)},
                 {"cells_differing", Count(t.differing.n)},
                 {"fields_that_must_mark_without_mark", Count(t.must_mark_without.n)},
                 {"fields_that_must_not_mark_with_mark", Count(t.must_not_with.n)},
                 {"smallest_sigma_of_a_marked_cell", t.smallest_marked_sigma},
                 {"largest_sigma_of_an_unmarked_cell_with_negative_divergence", t.largest_unmarked_converging_sigma}};
  };
  const auto where = [](const SensorTally& t) {
    return !t.differing.first.empty() ? t.differing.first
                                      : !t.must_mark_without.first.empty() ? "no mark: " + t.must_mark_without.first
                                                                           : !t.must_not_with.first.empty() ? "marked: " + t.must_not_with.first : "";
  };
  {
    const bool met = full.differing.n == 0 && full.must_mark_without.n == 0 && full.must_not_with.n == 0;
    rows.Judge("switch.sensor.definition", met, Count(full.differing.n), kExactGate, "==", "cells whose mark differs",
               "the test's own evaluation of the sensor of DECISIONS.md item 35 (sigma > 5 and div v < 0), ghost values of reading ab",
               fixture + "; full transport; every field that must mark has a marked cell: " + (full.must_mark_without.n == 0 ? "yes" : "no") +
                   "; no other field has one: " + (full.must_not_with.n == 0 ? "yes" : "no"),
               where(full), elapsed, extras(full));
  }
  {
    const bool met = cols.differing.n == 0 && cols.must_mark_without.n == 0 && cols.must_not_with.n == 0 && symmetric.n == 0;
    Extra e = extras(cols);
    e.push_back({"fields_without_polar_dependence", Count(symmetric_fields)});
    e.push_back({"cells_marked_differently_full_and_columns", Count(symmetric.n)});
    rows.Judge("switch.sensor.columns", met, Count(cols.differing.n + symmetric.n), kExactGate, "==",
               "cells whose mark differs (column formula, and full against columns)",
               "the test's sensor without the polar terms; for data that do not depend on the polar coordinate the full sensor",
               fixture + "; column mode, each field with its polar velocity set to zero (column mode refuses a polar velocity); "
                         "the fields across x1 must mark (p7, p.above) or not as in full mode, every other field must mark nothing: " +
                   (cols.must_mark_without.n == 0 && cols.must_not_with.n == 0 ? "yes" : "no") + "; the " +
                   std::to_string(symmetric_fields) + " fields without polar dependence marked alike by the full and the column solver: " +
                   (symmetric.n == 0 ? "yes" : "no"),
               symmetric.first.empty() ? where(cols) : where(cols).empty() ? "full against columns: " + symmetric.first : where(cols),
               elapsed, e);
  }
}

// ---------------------------------------------------------------------------
// Cap decks (header)
// ---------------------------------------------------------------------------
// The card with the stated values replaced and `appended` added at the end.
std::string CardWith(const std::string& card, const std::vector<std::pair<std::string, std::string>>& values,
                     const std::string& appended = "") {
  std::string text = card;
  for (const auto& kv : values) {
    text = WithDeckValue(text, kv.first, kv.second);
    Require(!text.empty(), "the card has no single line " + kv.first + "=");
  }
  if (!text.empty() && text.back() != '\n') text += '\n';
  return text + appended;
}

// Parses and resolves a deck text through the production path.
Result<Solar::CapDeck> ResolveText(const std::string& text) {
  const Result<ConfigSchema> schema = Solar::CapDeckSchema();
  if (!schema.ok()) return schema.error();
  const Result<ParsedConfig> parsed = ParseConfig(text, schema.value());
  if (!parsed.ok()) return parsed.error();
  return Solar::ResolveCapDeck(parsed.value());
}

struct Cap {
  Solar::CapDeck deck;
  MeridianMesh mesh;
  Solar::ProblemPtr problem;
};
Cap ResolveCap(const std::string& text, const std::string& what) {
  Solar::CapDeck deck = Take(ResolveText(text), "resolving the deck of " + what);
  MeridianMesh mesh = Take(Solar::MakeCapMesh(deck), "cap mesh of " + what);
  Solar::ProblemPtr problem = Take(Solar::MakeCapProblem(deck), "cap problem of " + what);
  return Cap{std::move(deck), std::move(mesh), std::move(problem)};
}
std::string CapText(const std::string& card, int nr, int nt, const std::string& drive, const std::string& transport,
                    const std::string& appended) {
  return CardWith(card, {{"nr", std::to_string(nr)}, {"ntheta", std::to_string(nt)}, {"drive", drive}, {"transport", transport}}, appended);
}

// ---------------------------------------------------------------------------
// family sensor: switch.sensor.quiet_wind
// ---------------------------------------------------------------------------
// The ghost value beyond the inner (`inflow`) boundary of the cap, which the
// solver takes from the problem's state at the centroid of the ghost cell:
// here the state at the volume centroid <r> = (3/4)(b^4 - a^4)/(b^3 - a^3)
// of the geometric mirror cell a = r0^2/r1 <= r <= b = r0, at the cell's
// centroid colatitude (used only for the reported sigma).
PV WindGhost(const MeridianProblem& problem, const MeridianMesh& mesh, int j) {
  const double r0 = mesh.r_face_m()[0], r1 = mesh.r_face_m()[1];
  const double a = r0 * (r0 / r1), b = r0;
  const double rc = 0.75 * (a + b) * (a * a + b * b) / (a * a + a * b + b * b);
  const double th = mesh.centroid_theta_rad(j);
  MeridianPoint at;
  at.time_s = 0.0;
  at.x1 = rc;
  at.x2 = th;
  at.R_m = rc * std::sin(th);
  at.z_m = rc * std::cos(th);
  const MeridianState s = Take(problem.State(at), "wind state at a ghost cell");
  return PV{s.p, s.v.x, s.v.y};
}

void QuietWindRow(Rows& rows, const std::string& card) {
  const auto t0 = Clock::now();
  const int sizes[3][2] = {{256, 64}, {512, 128}, {1024, 256}};
  std::uint64_t marked = 0, test_marked = 0;
  std::string first;
  double sigma_max = 0.0;
  std::string sigma_where;
  Extra extra;
  for (const auto& size : sizes)
    for (const char* transport : {"full", "columns"}) {
      const std::string tag = std::to_string(size[0]) + "x" + std::to_string(size[1]) + "_" + transport;
      const Cap cap = ResolveCap(CapText(card, size[0], size[1], "none", transport, SwitchLines(kEpsilonText)), "the quiet wind " + tag);
      Require(cap.deck.options.shock_switch == MeridianShockSwitch::pressure_jump_1 && cap.deck.options.shock_switch_threshold == kEpsilon,
              "the quiet-wind deck states the switch at epsilon = 5");
      Require(cap.deck.setup.driver.drive == Solar::Drive::none && cap.deck.options.subtract_equilibrium, "the quiet-wind deck has drive=none");
      const MeridianSolver s = Take(MeridianSolver::Create(cap.mesh, cap.problem, cap.deck.options, cap.deck.start_s), "create " + tag);
      const MeridianPrimitives prim = Take(s.Primitives(), "primitives of " + tag);
      const Sample op = Take(s.SampleOperator(), "operator sample of " + tag);
      Require(op.shock_cell.size() == cap.mesh.cells(), "size of the marks of " + tag);
      SensorState st;
      st.mesh = &cap.mesh;
      st.layout = LayoutOf(cap.mesh, cap.deck.options);
      st.prim = &prim;
      st.from_problem = [&cap](int, int j) { return WindGhost(*cap.problem, cap.mesh, j); };
      const bool columns = cap.deck.options.transport == MeridianTransport::columns;
      std::uint64_t here = 0;
      double sigma_here = 0.0;
      for (int i = 0; i < cap.mesh.nr(); ++i)
        for (int j = 0; j < cap.mesh.ntheta(); ++j) {
          const SensorValue v = EvaluateSensor(st, i, j, columns, kEpsilon);
          if (v.marked) ++test_marked;
          if (op.shock_cell[cap.mesh.cell(i, j)] != 0) {
            ++here;
            if (first.empty()) first = tag + ", cell " + Cell(i, j);
          }
          if (v.sigma > sigma_here) sigma_here = v.sigma;
          if (v.sigma > sigma_max) {
            sigma_max = v.sigma;
            sigma_where = tag + ", cell " + Cell(i, j);
          }
        }
      marked += here;
      extra.push_back({"cells_marked_" + tag, Count(here)});
      extra.push_back({"largest_sigma_" + tag, sigma_here});
    }
  extra.push_back({"largest_sigma", sigma_max});
  extra.push_back({"cells_marked_by_the_test_formula", Count(test_marked)});
  rows.Judge("switch.sensor.quiet_wind", marked == 0, Count(marked), kExactGate, "==", "cells marked",
             "exact: the quiet wind has no shock (DECISIONS.md item 35)",
             "the card with drive=none (subtraction) and shock_switch=pressure-jump-1 at epsilon = 5 on 256x64, 512x128 and "
             "1,024x256, full and column transport: the marks of the operator sample of the start state; the largest sigma of "
             "the test's formula is " +
                 Fmt(sigma_max) + " (" + sigma_where + "; inner ghost: the wind at the centroid of the mirror cell)",
             first, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// family faces: smooth states (header)
// ---------------------------------------------------------------------------
const double kTwoPi = 2.0 * kPi;

class SmoothSlab final : public MeridianProblem {
 public:
  SmoothSlab(double x_lo, double x_hi, double y_lo, double y_hi, double y_wall)
      : x_lo_(x_lo), lx_(x_hi - x_lo), ly_(y_hi - y_lo), y_w_(y_wall), b_ref_(std::sqrt(kMu0)) {}
  std::string Name() const override { return "fixture/switch-smooth-slab"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const double xi = (at.x1 - x_lo_) / lx_, eta = (at.x2 - y_w_) / ly_;
    const double cx = std::cos(kTwoPi * xi), sx = std::sin(kTwoPi * xi);
    const double cy = std::cos(kTwoPi * eta), sy = std::sin(kTwoPi * eta);
    MeridianState s;
    s.rho = 1.0 + 0.2 * cx * cy;
    s.p = 1.0 + 0.15 * sx * cy;
    s.v = Vec3{0.3 + 0.1 * cx * cy, 0.2 * sy * (1.0 + 0.5 * cx), 0.1 + 0.25 * sx * cy};
    s.B = Vec3{b_ref_ * (0.8 + 0.05 * kTwoPi * cy * (1.0 + 0.3 * cx)), b_ref_ * (ly_ / lx_) * 0.05 * 0.3 * kTwoPi * sy * sx,
               b_ref_ * (0.3 + 0.2 * cx * cy)};
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    const double xi = (at.x1 - x_lo_) / lx_, eta = (at.x2 - y_w_) / ly_;
    return b_ref_ * ly_ * (0.8 * eta + 0.05 * std::sin(kTwoPi * eta) * (1.0 + 0.3 * std::cos(kTwoPi * xi)));
  }

 private:
  double x_lo_, lx_, ly_, y_w_, b_ref_;
};

class SmoothSphere final : public MeridianProblem {
 public:
  SmoothSphere(double r_lo, double r_hi, double theta_equator)
      : r_lo_(r_lo), dr_(r_hi - r_lo), th_e_(theta_equator), b_ref_(std::sqrt(kMu0)),
        psi0_(kTwoPi * 0.5 * b_ref_ * 1.0), psi1_(kTwoPi * 0.2 * b_ref_ * 1.0) {}
  std::string Name() const override { return "fixture/switch-smooth-sphere"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const double r = at.x1, th = at.x2, R = at.R_m;
    const double s = (r - r_lo_) / dr_, c2 = std::cos(2.0 * th);
    const double q = 1.0 + 0.5 * s, dq_dr = 0.5 / dr_;
    const double st = std::sin(th), ct = std::cos(th), se = std::sin(th_e_ - th), ce = std::cos(th_e_ - th);
    MeridianState x;
    x.rho = 1.0 + 0.2 * c2 * std::cos(kPi * s);
    x.p = 1.0 + 0.15 * c2 * std::sin(kPi * s);
    const double omega = 0.2 * (1.0 + 0.3 * c2 * s);       // rad/s
    const double beta = 0.3 * b_ref_ * (1.0 + 0.2 * c2 * s);  // T/m (radius scale 1 m)
    x.v = Vec3{3.0 * (1.0 + 0.1 * c2 * std::cos(kPi * s)), 0.3 * std::sin(2.0 * th) * (1.0 + 0.2 * s), omega * R};
    const double br = (psi0_ + psi1_ * q * (2.0 * ct * se - st * ce)) / (kTwoPi * r * r);
    const double bt = -psi1_ * dq_dr * st * se / (kTwoPi * r);
    x.B = Vec3{br, bt, beta * R};
    return x;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    const double th = at.x2, s = (at.x1 - r_lo_) / dr_, st = std::sin(th);
    return psi0_ * (1.0 - std::cos(th)) + psi1_ * (1.0 + 0.5 * s) * st * st * std::sin(th_e_ - th);
  }

 private:
  double r_lo_, dr_, th_e_, b_ref_, psi0_, psi1_;
};

struct FaceCase {
  std::string name;
  MeridianMesh mesh;
  std::shared_ptr<const MeridianProblem> problem;
  MeridianBoundary inner, outer, lower, upper;
};
std::vector<FaceCase> FaceCases() {
  const std::vector<double> x = UniformFaces(24, 0.0, 1.5), y = UniformFaces(16, 0.0, 1.0);
  const MeridianMesh slab = Take(MeridianMesh::CartesianFromFaces(x, y), "smooth slab");
  MeridianMeshSpec spec;
  spec.r_min_m = 1.0;
  spec.r_max_m = 2.0;
  spec.theta_min_rad = 0.0;
  spec.theta_max_rad = 0.5 * kPi;
  spec.nr = 24;
  spec.ntheta = 16;
  spec.spacing = RadialSpacing::uniform;
  const MeridianMesh sphere = Take(MeridianMesh::Create(spec), "smooth sphere");
  const double th_e = sphere.theta_face_rad().back();
  const auto slab_state = [&](double y_wall) { return std::make_shared<SmoothSlab>(x.front(), x.back(), y.front(), y.back(), y_wall); };
  const auto sphere_state = std::make_shared<SmoothSphere>(1.0, 2.0, th_e);
  using B = MeridianBoundary;
  std::vector<FaceCase> c;
  c.push_back({"slab_copy_exterior_periodic_periodic", slab, slab_state(y.front()), B::copy, B::exterior, B::periodic, B::periodic});
  c.push_back({"slab_periodic_periodic_reflect_exterior", slab, slab_state(y.front()), B::periodic, B::periodic, B::reflect, B::exterior});
  c.push_back({"slab_exterior_copy_copy_reflect", slab, slab_state(y.back()), B::exterior, B::copy, B::copy, B::reflect});
  c.push_back({"sphere_inflow_outflow_axis_reflect", sphere, sphere_state, B::inflow, B::outflow, B::axis, B::reflect});
  c.push_back({"sphere_exterior_exterior_axis_reflect", sphere, sphere_state, B::exterior, B::exterior, B::axis, B::reflect});
  return c;
}

// The three test lists of reading ab.
std::vector<std::pair<std::string, std::vector<std::size_t>>> TestLists(const MeridianMesh& m) {
  std::vector<std::size_t> scattered, every, frame;
  for (int i = 0; i < m.nr(); ++i)
    for (int j = 0; j < m.ntheta(); ++j) {
      const std::size_t c = m.cell(i, j);
      if ((3 * i + 5 * j) % 7 == 0) scattered.push_back(c);
      every.push_back(c);
      if (i == 0 || i == m.nr() - 1 || j == 0 || j == m.ntheta() - 1) frame.push_back(c);
    }
  return {{"scattered", scattered}, {"every", every}, {"frame", frame}};
}

bool SameRadialFace(const Sample& a, const Sample& b, std::size_t f) {
  for (int q = 0; q < 5; ++q)
    if (!SameBitsAt(a.radial_flux[static_cast<std::size_t>(q)], b.radial_flux[static_cast<std::size_t>(q)], f)) return false;
  return SameBitsAt(a.radial_induction_phi, b.radial_induction_phi, f);
}
bool SameConicalFace(const Sample& a, const Sample& b, std::size_t f) {
  for (int q = 0; q < 5; ++q)
    if (!SameBitsAt(a.conical_flux[static_cast<std::size_t>(q)], b.conical_flux[static_cast<std::size_t>(q)], f)) return false;
  return SameBitsAt(a.conical_induction_phi, b.conical_induction_phi, f);
}
void RequireShapes(const Sample& s, const MeridianMesh& m, const std::string& what) {
  bool ok = s.emf_V.size() == m.edges() && s.radial_induction_phi.size() == m.radial_faces() &&
            s.conical_induction_phi.size() == m.conical_faces() && s.shock_cell.size() == m.cells() &&
            s.radial_switched.size() == m.radial_faces() && s.conical_switched.size() == m.conical_faces() &&
            s.radial_fallback.size() == m.radial_faces() && s.conical_fallback.size() == m.conical_faces();
  for (int q = 0; q < 5; ++q)
    ok = ok && s.radial_flux[static_cast<std::size_t>(q)].size() == m.radial_faces() &&
         s.conical_flux[static_cast<std::size_t>(q)].size() == m.conical_faces();
  Require(ok, "the operator sample of " + what + " has the shape of the mesh");
}
std::uint64_t Nonzero(const std::vector<std::uint8_t>& v) {
  std::uint64_t n = 0;
  for (std::uint8_t x : v) n += x != 0 ? 1 : 0;
  return n;
}

// A face of a kind that is never switched.
bool NeverSwitchedRadial(const Layout& L, int i_f) {
  const auto no_riemann = [](MeridianBoundary b) { return b == MeridianBoundary::inflow || b == MeridianBoundary::outflow; };
  return (i_f == 0 && no_riemann(L.inner)) || (i_f == L.nr && no_riemann(L.outer));
}
bool NeverSwitchedConical(const Layout& L, int j_f) {
  const auto never = [](MeridianBoundary b) { return b == MeridianBoundary::axis || b == MeridianBoundary::reflect; };
  return L.columns || (j_f == 0 && never(L.lower)) || (j_f == L.nt && never(L.upper));
}

void FaceEdgeRows(Rows& rows) {
  const auto t0 = Clock::now();
  const FaceSolverPtr hlld = Take(FindFaceSolver("hlld"), "the registered face solver hlld");
  const FaceSolverPtr hll = Take(FindFaceSolver("hll"), "the registered two-wave solver hll");
  // Faces.
  Tally face_flux, face_mark, cell_mark;
  std::uint64_t never_kind_switched = 0, switched_r = 0, switched_t = 0, switched_r_ab = 0, switched_t_ab = 0, faces = 0;
  std::uint64_t fallbacks_a = 0, fallbacks_c = 0, marks_ab = 0;
  // Edges.
  Tally edge_rebuilt, edge_other;
  std::uint64_t edges = 0, rebuilt = 0, rebuilt_ab = 0, other_slope = 0, other_plain = 0;
  // Edges that touch no switched face but read one in their limited slopes
  // (second order), whether their voltage differs from A or not.
  std::uint64_t slope_only = 0;
  // Second order, judged (DECISIONS.md item 36): edges none of whose eight
  // stencil faces is switched and whose voltage differs from A.
  Tally edge_plain;
  // First order, judged (item 36): the stencil of an edge has no slopes and
  // reads the four faces that touch it only, so C must equal B at a rebuilt
  // edge and A at every other edge.
  Tally edge_first;
  std::uint64_t first_edges = 0, first_rebuilt = 0, first_rebuilt_ab = 0;
  double other_worst = 0.0;  // largest |V_C - V_A| [V] at those other edges (diagnostic)
  double emf_scale = 0.0;    // largest |V_A| [V] over every edge of every case, for scale
  Extra face_extra, edge_extra;
  for (const FaceCase& fc : FaceCases()) {
    const MeridianMesh& mesh = fc.mesh;
    MeridianOptions oa;
    oa.face.solver = hlld;
    oa.inner = fc.inner;
    oa.outer = fc.outer;
    oa.lower = fc.lower;
    oa.upper = fc.upper;
    MeridianOptions ob = oa;
    ob.face.solver = hll;
    const MeridianSolver sa = Take(MeridianSolver::Create(mesh, fc.problem, oa, 0.0), "create A on " + fc.name);
    const MeridianSolver sb = Take(MeridianSolver::Create(mesh, fc.problem, ob, 0.0), "create B on " + fc.name);
    const Sample A = Take(sa.SampleOperator(), "operator sample of A on " + fc.name);
    const Sample B = Take(sb.SampleOperator(), "operator sample of B on " + fc.name);
    RequireShapes(A, mesh, "A on " + fc.name);
    RequireShapes(B, mesh, "B on " + fc.name);
    // The same two solvers at first order (piecewise constant states).
    MeridianOptions oa1 = oa, ob1 = ob;
    oa1.order = 1;
    ob1.order = 1;
    const MeridianSolver sa1 = Take(MeridianSolver::Create(mesh, fc.problem, oa1, 0.0), "create A at first order on " + fc.name);
    const MeridianSolver sb1 = Take(MeridianSolver::Create(mesh, fc.problem, ob1, 0.0), "create B at first order on " + fc.name);
    const Sample A1 = Take(sa1.SampleOperator(), "operator sample of A at first order on " + fc.name);
    const Sample B1 = Take(sb1.SampleOperator(), "operator sample of B at first order on " + fc.name);
    RequireShapes(A1, mesh, "A at first order on " + fc.name);
    RequireShapes(B1, mesh, "B at first order on " + fc.name);
    marks_ab += Nonzero(A.shock_cell) + Nonzero(A.radial_switched) + Nonzero(A.conical_switched) + Nonzero(B.shock_cell) +
                Nonzero(B.radial_switched) + Nonzero(B.conical_switched);
    fallbacks_a += Nonzero(A.radial_fallback) + Nonzero(A.conical_fallback);
    std::uint64_t case_sw_r = 0, case_sw_t = 0, case_face_bad = 0, case_rebuilt = 0, case_edge_bad = 0, case_other_bad = 0;
    for (const auto& list : TestLists(mesh)) {
      MeridianOptions oc = oa;
      oc.shock_switch = MeridianShockSwitch::pressure_jump_1;
      oc.shock_switch_threshold = kEpsilon;
      oc.shock_switch_test_cells = std::make_shared<const std::vector<std::size_t>>(list.second);
      const std::string what = fc.name + ", list " + list.first;
      const MeridianSolver sc = Take(MeridianSolver::Create(mesh, fc.problem, oc, 0.0), "create C on " + what);
      const Sample C = Take(sc.SampleOperator(), "operator sample of C on " + what);
      RequireShapes(C, mesh, "C on " + what);
      fallbacks_c += Nonzero(C.radial_fallback) + Nonzero(C.conical_fallback);
      const Layout L = LayoutOf(mesh, oc);
      Marks marks(mesh.cells(), 0);
      for (std::size_t c : list.second) marks[c] = 1;
      for (std::size_t c = 0; c < mesh.cells(); ++c)
        if ((C.shock_cell[c] != 0) != (marks[c] != 0)) cell_mark.Add(1, what + ", cell index " + std::to_string(c));
      // ---- faces: C against B where the rule switches, against A elsewhere ----
      for (int i_f = 0; i_f <= mesh.nr(); ++i_f)
        for (int j = 0; j < mesh.ntheta(); ++j) {
          const std::size_t f = mesh.radial_face(i_f, j);
          const bool sw = RadialRule(L, marks, i_f, j);
          ++faces;
          if (!SameRadialFace(C, sw ? B : A, f)) {
            face_flux.Add(1, what + ", radial face " + Cell(i_f, j) + (sw ? ", switched: C differs from B" : ", not switched: C differs from A"));
            ++case_face_bad;
          }
          if ((C.radial_switched[f] != 0) != sw) face_mark.Add(1, what + ", radial face " + Cell(i_f, j));
          if (C.radial_switched[f] != 0 && NeverSwitchedRadial(L, i_f)) ++never_kind_switched;
          if (sw) {
            ++switched_r;
            ++case_sw_r;
            if (!SameRadialFace(A, B, f)) ++switched_r_ab;
          }
        }
      for (int i = 0; i < mesh.nr(); ++i)
        for (int j_f = 0; j_f <= mesh.ntheta(); ++j_f) {
          const std::size_t f = mesh.conical_face(i, j_f);
          const bool sw = ConicalRule(L, marks, i, j_f);
          ++faces;
          if (!SameConicalFace(C, sw ? B : A, f)) {
            face_flux.Add(1, what + ", conical face " + Cell(i, j_f) + (sw ? ", switched: C differs from B" : ", not switched: C differs from A"));
            ++case_face_bad;
          }
          if ((C.conical_switched[f] != 0) != sw) face_mark.Add(1, what + ", conical face " + Cell(i, j_f));
          if (C.conical_switched[f] != 0 && NeverSwitchedConical(L, j_f)) ++never_kind_switched;
          if (sw) {
            ++switched_t;
            ++case_sw_t;
            if (!SameConicalFace(A, B, f)) ++switched_t_ab;
          }
        }
      // ---- edges: C against B where the rule rebuilds, against A elsewhere ----
      for (int i = 0; i <= mesh.nr(); ++i)
        for (int j = 0; j <= mesh.ntheta(); ++j) {
          const std::size_t e = mesh.edge(i, j);
          const bool re = EdgeRule(L, marks, i, j);
          emf_scale = std::fmax(emf_scale, std::fabs(A.emf_V[e]));
          ++edges;
          if (re) {
            ++rebuilt;
            ++case_rebuilt;
            if (!SameBitsAt(A.emf_V, B.emf_V, e)) ++rebuilt_ab;
            if (!SameBitsAt(C.emf_V, B.emf_V, e)) {
              edge_rebuilt.Add(1, what + ", rebuilt edge " + Cell(i, j) + ": C " + Fmt(C.emf_V[e]) + " V, B " + Fmt(B.emf_V[e]) + " V");
              ++case_edge_bad;
            }
          } else if (SlopeNeighbourSwitched(L, marks, i, j)) {
            ++slope_only;
          }
          if (!re && !SameBitsAt(C.emf_V, A.emf_V, e)) {
            const bool slope = SlopeNeighbourSwitched(L, marks, i, j);
            edge_other.Add(1, what + ", edge " + Cell(i, j) + " (not rebuilt): C " + Fmt(C.emf_V[e]) + " V, A " + Fmt(A.emf_V[e]) +
                                  " V; a switched face two faces away along a fan: " + (slope ? "yes" : "no"));
            ++(slope ? other_slope : other_plain);
            if (!slope) edge_plain.Add(1, what + ", edge " + Cell(i, j) + " (no switched face among its eight stencil faces): C " + Fmt(C.emf_V[e]) +
                                              " V, A " + Fmt(A.emf_V[e]) + " V");
            other_worst = std::fmax(other_worst, std::fabs(C.emf_V[e] - A.emf_V[e]));
            ++case_edge_bad;
            ++case_other_bad;
          }
        }
      // ---- the same edges at first order: C against B where the rule rebuilds, against A at EVERY other edge ----
      MeridianOptions oc1 = oc;
      oc1.order = 1;
      const MeridianSolver sc1 = Take(MeridianSolver::Create(mesh, fc.problem, oc1, 0.0), "create C at first order on " + what);
      const Sample C1 = Take(sc1.SampleOperator(), "operator sample of C at first order on " + what);
      RequireShapes(C1, mesh, "C at first order on " + what);
      for (int i = 0; i <= mesh.nr(); ++i)
        for (int j = 0; j <= mesh.ntheta(); ++j) {
          const std::size_t e = mesh.edge(i, j);
          const bool re = EdgeRule(L, marks, i, j);
          ++first_edges;
          if (re) {
            ++first_rebuilt;
            if (!SameBitsAt(A1.emf_V, B1.emf_V, e)) ++first_rebuilt_ab;
          }
          if (!SameBitsAt(C1.emf_V, re ? B1.emf_V : A1.emf_V, e))
            edge_first.Add(1, what + ", first order, edge " + Cell(i, j) + (re ? " (rebuilt): C " : " (not rebuilt): C ") + Fmt(C1.emf_V[e]) +
                                  " V, expected " + Fmt((re ? B1 : A1).emf_V[e]) + " V");
        }
    }
    face_extra.push_back({"switched_radial_faces_" + fc.name, Count(case_sw_r)});
    face_extra.push_back({"switched_conical_faces_" + fc.name, Count(case_sw_t)});
    face_extra.push_back({"faces_differing_" + fc.name, Count(case_face_bad)});
    edge_extra.push_back({"rebuilt_edges_" + fc.name, Count(case_rebuilt)});
    edge_extra.push_back({"edges_differing_" + fc.name, Count(case_edge_bad)});
    edge_extra.push_back({"edges_not_rebuilt_differing_from_A_" + fc.name, Count(case_other_bad)});
  }
  const double elapsed = Since(t0);
  const std::string fixture =
      "one smooth start state with every component of velocity and field (functions in the header) in three solvers, A: hlld, "
      "B: hll, C: hlld with pressure-jump-1 and the test hook; the slab 24x16 as (copy, exterior, periodic, periodic), "
      "(periodic, periodic, reflect, exterior) and (exterior, copy, copy, reflect), the sphere 24x16 as (inflow, outflow, axis, "
      "reflect) and (exterior, exterior, axis, reflect); lists: scattered, every cell, the cells next to each boundary; one "
      "operator sample of the start state each";
  {
    const std::uint64_t bad = face_flux.n + face_mark.n + cell_mark.n;
    const bool nonvacuous = switched_r_ab > 0 && switched_t_ab > 0;
    face_extra.insert(face_extra.begin(),
                      {{"faces_compared", Count(faces)},
                       {"faces_whose_fluxes_differ_from_the_expected_solver", Count(face_flux.n)},
                       {"faces_whose_switch_mark_differs_from_the_rule", Count(face_mark.n)},
                       {"cells_whose_mark_differs_from_the_list", Count(cell_mark.n)},
                       {"switched_faces_of_a_never_switched_kind", Count(never_kind_switched)},
                       {"switched_radial_faces", Count(switched_r)},
                       {"switched_conical_faces", Count(switched_t)},
                       {"switched_radial_faces_where_A_and_B_differ", Count(switched_r_ab)},
                       {"switched_conical_faces_where_A_and_B_differ", Count(switched_t_ab)},
                       {"marks_in_A_or_B", Count(marks_ab)},
                       {"face_fallbacks_A", Count(fallbacks_a)},
                       {"face_fallbacks_C", Count(fallbacks_c)}});
    rows.Judge("switch.face.two_wave", bad == 0 && nonvacuous, Count(bad), kExactGate, "==",
               "faces or cells that differ (fluxes, switch marks, cell marks)",
               "the solvers A (hlld) and B (hll) on the same state, and the test's face rule (DECISIONS.md item 35)",
               fixture + "; the five fluxes and the toroidal induction flux of C against B at a switched face and against A elsewhere, "
                         "bit for bit, and the marks of C against the rule and the list; a switched radial and a switched conical face "
                         "at which A and B differ exist: " +
                   (nonvacuous ? "yes" : "no"),
               !face_flux.first.empty() ? face_flux.first : !face_mark.first.empty() ? face_mark.first : cell_mark.first, elapsed,
               face_extra);
  }
  {
    // The number of the row (DECISIONS.md item 36): second order, rebuilt
    // edges that differ from B and edges outside every eight-face stencil of
    // a switched face that differ from A; first order, every edge that
    // differs from its expected run.  The comparison must be able to fail at
    // each order.
    const std::uint64_t bad = edge_rebuilt.n + edge_plain.n + edge_first.n;
    const bool nonvacuous = rebuilt_ab > 0 && first_rebuilt_ab > 0;
    // As reading ab first had it (no vote): A at every other edge at second order.
    const std::uint64_t as_first_written = edge_rebuilt.n + edge_other.n;
    edge_extra.insert(edge_extra.begin(),
                      {{"edges_compared", Count(edges)},
                       {"rebuilt_edges", Count(rebuilt)},
                       {"rebuilt_edges_where_A_and_B_differ", Count(rebuilt_ab)},
                       {"rebuilt_edges_where_C_differs_from_B", Count(edge_rebuilt.n)},
                       {"other_edges_where_C_differs_from_A", Count(edge_other.n)},
                       {"of_those_with_a_switched_face_two_faces_away", Count(other_slope)},
                       {"of_those_without", Count(other_plain)},
                       {"largest_difference_from_A_at_those_edges_V", other_worst},
                       {"largest_voltage_of_A_V", emf_scale},
                       {"other_edges_with_a_switched_face_two_faces_away", Count(slope_only)},
                       {"first_order_edges_compared", Count(first_edges)},
                       {"first_order_rebuilt_edges", Count(first_rebuilt)},
                       {"first_order_rebuilt_edges_where_A_and_B_differ", Count(first_rebuilt_ab)},
                       {"first_order_edges_where_C_differs_from_its_expected_solver", Count(edge_first.n)},
                       {"second_order_edges_outside_the_stencil_where_C_differs_from_A", Count(edge_plain.n)},
                       {"comparison_can_fail_at_both_orders", nonvacuous ? 1.0 : 0.0},
                       {"number_as_reading_ab_first_had_it_no_vote", Count(as_first_written)}});
    rows.Judge("switch.edge.two_wave", bad == 0 && nonvacuous, Count(bad), kExactGate, "==", "edges whose voltage differs",
               "the voltages of the solvers A (hlld) and B (hll) on the same state, and the test's edge rule (DECISIONS.md items 35 "
               "and 36)",
               fixture + ", at second and at first order; judged as DECISIONS.md item 36 says, bit for bit. First order, where an "
                         "edge reads only the faces that touch it: the voltage of C against B at an edge the rule rebuilds and against A "
                         "at every other edge, " +
                   std::to_string(edge_first.n) + " of " + std::to_string(first_edges) + " edges differ (" + std::to_string(first_rebuilt_ab) +
                   " of " + std::to_string(first_rebuilt) + " rebuilt edges are edges at which A and B differ). Second order: C against B "
                   "at a rebuilt edge (" +
                   std::to_string(rebuilt) + " edges, " + std::to_string(edge_rebuilt.n) + " differ; A and B differ at " +
                   std::to_string(rebuilt_ab) + "), and against A at an edge none of whose eight stencil faces is switched (" +
                   std::to_string(edges - rebuilt - slope_only) + " edges, " + std::to_string(edge_plain.n) + " differ). Compared with "
                   "nothing: " +
                   std::to_string(slope_only) +
                   " edges at second order that touch no switched face and read one in their limited slopes, two faces away along a "
                   "fan (" +
                   std::to_string(other_slope) + " of them differ from A, by at most " + Fmt(other_worst) +
                   " V). The comparison can fail at each order: " + (nonvacuous ? "yes" : "no") +
                   ". Without a vote, the number as reading ab first had it (A at every other edge at second order too): " +
                   std::to_string(as_first_written),
               !edge_first.first.empty() ? edge_first.first : !edge_rebuilt.first.empty() ? edge_rebuilt.first : edge_plain.first, elapsed,
               edge_extra);
  }
}

// ---------------------------------------------------------------------------
// family identity: switch.off.identity, switch.quiet.preserved
// ---------------------------------------------------------------------------
// Elements whose VALUE differs (a != b, or a NaN on either side whose bits
// differ); a change of the sign of a zero alone is not counted.  Diagnostic
// only: no row is judged on it.
std::uint64_t ValueDifferences(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return std::max(a.size(), b.size()) + 1;
  std::uint64_t n = 0;
  for (std::size_t k = 0; k < a.size(); ++k)
    if (!SameBitsAt(a, b, k) && !(a[k] == b[k])) ++n;
  return n;
}

// The state arrays of a solution: integrals, tagged masses and magnetic
// fluxes.  Counts elements whose bits differ, or with `values_only` those
// whose value differs (ValueDifferences).
std::uint64_t ArrayDifferences(const MeridianSolution& a, const MeridianSolution& b, int tags, Tally* where, bool values_only = false) {
  std::uint64_t n = 0;
  const auto add = [&](const char* name, const std::vector<double>& x, const std::vector<double>& y) {
    const std::uint64_t k = values_only ? ValueDifferences(x, y) : BitDifferences(x, y);
    if (where) where->Add(k, name);
    n += k;
  };
  add("mass", a.mass, b.mass);
  add("pr", a.pr, b.pr);
  add("ptheta", a.ptheta, b.ptheta);
  add("lz", a.lz, b.lz);
  add("etot", a.etot, b.etot);
  for (int q = 0; q < tags; ++q) add("tag_mass", a.tag_mass[static_cast<std::size_t>(q)], b.tag_mass[static_cast<std::size_t>(q)]);
  add("flux_r", a.fluxes.flux_r, b.fluxes.flux_r);
  add("flux_theta", a.fluxes.flux_theta, b.fluxes.flux_theta);
  add("flux_phi", a.fluxes.flux_phi, b.fluxes.flux_phi);
  return n;
}
std::uint64_t LedgerDifferences(const MeridianLedger& a, const MeridianLedger& b) {
  std::uint64_t n = 0;
  const auto line = [&](const MeridianLedgerLine& x, const MeridianLedgerLine& y) {
    for (const auto& pair : {std::make_pair(x.initial, y.initial), std::make_pair(x.current, y.current), std::make_pair(x.boundary, y.boundary),
                             std::make_pair(x.source, y.source), std::make_pair(x.equilibrium, y.equilibrium),
                             std::make_pair(x.residual, y.residual), std::make_pair(x.scale, y.scale)})
      n += SameBits(pair.first, pair.second) ? 0 : 1;
  };
  line(a.mass, b.mass);
  line(a.pr, b.pr);
  line(a.ptheta, b.ptheta);
  line(a.lz, b.lz);
  line(a.etot, b.etot);
  line(a.flux_phi, b.flux_phi);
  for (int q = 0; q < kMeridianMaxTags; ++q) line(a.tag[static_cast<std::size_t>(q)], b.tag[static_cast<std::size_t>(q)]);
  return n;
}
std::uint64_t CounterDifferences(const MeridianCounters& a, const MeridianCounters& b) {
  std::uint64_t n = 0;
  for (const auto& pair : {std::make_pair(a.steps, b.steps), std::make_pair(a.halvings, b.halvings), std::make_pair(a.face_solves, b.face_solves),
                           std::make_pair(a.face_fallbacks, b.face_fallbacks), std::make_pair(a.degenerate_limits, b.degenerate_limits),
                           std::make_pair(a.compatible_hll_edges, b.compatible_hll_edges), std::make_pair(a.shock_cells, b.shock_cells),
                           std::make_pair(a.shock_faces, b.shock_faces), std::make_pair(a.slope_reductions, b.slope_reductions)})
    n += pair.first == pair.second ? 0 : 1;
  for (const auto& pair : {std::make_pair(a.min_rho, b.min_rho), std::make_pair(a.min_p, b.min_p),
                           std::make_pair(a.min_internal_fraction, b.min_internal_fraction),
                           std::make_pair(a.max_flux_imbalance, b.max_flux_imbalance), std::make_pair(a.max_flux_drift, b.max_flux_drift),
                           std::make_pair(a.last_dt_s, b.last_dt_s)})
    n += SameBits(pair.first, pair.second) ? 0 : 1;
  n += a.last_rejection == b.last_rejection ? 0 : 1;
  return n;
}
std::uint64_t TotalsDifferences(const MeridianBoundaryTotals& a, const MeridianBoundaryTotals& b) {
  std::uint64_t n = SameBits(a.heating_J, b.heating_J) ? 0 : 1;
  for (std::size_t side = 0; side < 4; ++side)
    for (std::size_t q = 0; q < static_cast<std::size_t>(kMeridianLedgerQuantities); ++q)
      n += (SameBits(a.effective[side][q], b.effective[side][q]) ? 0 : 1) + (SameBits(a.raw[side][q], b.raw[side][q]) ? 0 : 1);
  return n;
}

void OffIdentityRow(Rows& rows, const std::string& card) {
  const auto t0 = Clock::now();
  constexpr int kSteps = 200;
  const Cap off = ResolveCap(CapText(card, 64, 16, "localized", "full", ""), "the driven cap without the switch");
  const Cap on = ResolveCap(CapText(card, 64, 16, "localized", "full", SwitchLines(kUnreachableText)), "the driven cap with the switch");
  Require(off.deck.options.shock_switch == MeridianShockSwitch::none && off.deck.options.shock_switch_threshold == 0.0,
          "the card without the two keys resolves to shock_switch=none");
  Require(on.deck.options.shock_switch == MeridianShockSwitch::pressure_jump_1 && on.deck.options.shock_switch_threshold == kUnreachableThreshold,
          "the deck with the two keys resolves to pressure-jump-1 at 1e300");
  Require(off.deck.setup.driver.drive == Solar::Drive::localized, "the card has drive=localized");
  MeridianSolver a = Take(MeridianSolver::Create(off.mesh, off.problem, off.deck.options, off.deck.start_s), "create the run without the switch");
  MeridianSolver b = Take(MeridianSolver::Create(on.mesh, on.problem, on.deck.options, on.deck.start_s), "create the run with the switch");
  for (int k = 0; k < kSteps; ++k) {
    Need(a.StepToward(off.deck.stop_s), "a step of the run without the switch");
    Need(b.StepToward(on.deck.stop_s), "a step of the run with the switch");
  }
  Require(a.counters().steps == static_cast<std::uint64_t>(kSteps) && b.counters().steps == static_cast<std::uint64_t>(kSteps),
          "both runs have 200 accepted steps");
  Tally arrays;
  const std::uint64_t state = ArrayDifferences(a.solution(), b.solution(), a.options().tags, &arrays);
  const std::uint64_t clock = (SameBits(a.solution().time_s, b.solution().time_s) ? 0 : 1) + (a.solution().generation == b.solution().generation ? 0 : 1);
  const std::uint64_t ledger = LedgerDifferences(a.Ledger(), b.Ledger()) + LedgerDifferences(a.RawLedger(), b.RawLedger());
  const std::uint64_t totals = TotalsDifferences(a.BoundaryTotals(), b.BoundaryTotals());
  const std::uint64_t drift = BitDifferences(a.Snapshot().edge_abs_Wb, b.Snapshot().edge_abs_Wb);
  const std::uint64_t counters = CounterDifferences(a.counters(), b.counters());
  const std::uint64_t total = state + clock + ledger + totals + drift + counters;
  const bool none_marked = b.counters().shock_cells == 0 && b.counters().shock_faces == 0;
  rows.Judge("switch.off.identity", total == 0 && none_marked, Count(total), kExactGate, "==", "differing values",
             "the same run with shock_switch=none (exact: a switch that marks nothing changes nothing)",
             "the card on 64x16 with drive=localized, 200 accepted steps, shock_switch=none against pressure-jump-1 with the threshold "
             "1e300: state arrays, clock, effective and raw ledger, boundary totals, drift scale and every counter bit for bit; the "
             "run with the switch marked no cell and switched no face: " +
                 std::string(none_marked ? "yes" : "no"),
             arrays.first, Since(t0),
             {{"state_array_elements", Count(state)},
              {"clock", Count(clock)},
              {"ledger_values", Count(ledger)},
              {"boundary_totals", Count(totals)},
              {"drift_scale_elements", Count(drift)},
              {"counters", Count(counters)},
              {"shock_cells_with_switch", Count(b.counters().shock_cells)},
              {"shock_faces_with_switch", Count(b.counters().shock_faces)},
              {"time_s", a.solution().time_s},
              {"steps", Count(a.counters().steps)}});
}

void QuietPreservedRow(Rows& rows, const std::string& card) {
  const auto t0 = Clock::now();
  constexpr int kSteps = 100;
  const int sizes[2][2] = {{64, 16}, {256, 64}};
  std::uint64_t counter_misses = 0;
  // The number of the row (DECISIONS.md item 36) is the sum of two counts:
  // elements whose VALUE differs from the start state (a zero of either sign
  // is zero), and elements whose BITS differ from the same run without the
  // switch after the same 100 steps (the clock of a run counts as one
  // element).
  std::uint64_t values_changed = 0, against_control = 0;
  // Without a vote: elements whose bits differ from the start state, as
  // reading ab first judged the row, in the run with the switch and in the
  // run without it.  The difference from values_changed is the elements
  // whose zero changed sign.
  std::uint64_t changed = 0, control_changed = 0;
  Tally where;
  Extra extra;
  for (const auto& size : sizes)
    for (const char* transport : {"full", "columns"}) {
      const std::string tag = std::to_string(size[0]) + "x" + std::to_string(size[1]) + "_" + transport;
      MeridianSolution control_end;  // the state of the run without the switch after its 100 steps
      {
        const Cap plain = ResolveCap(CapText(card, size[0], size[1], "none", transport, ""), "the quiet wind without the switch " + tag);
        MeridianSolver c = Take(MeridianSolver::Create(plain.mesh, plain.problem, plain.deck.options, plain.deck.start_s), "create the control " + tag);
        const MeridianSolution start = c.solution();
        for (int k = 0; k < kSteps; ++k) Need(c.StepToward(plain.deck.stop_s), "a step of the control " + tag);
        const std::uint64_t m = ArrayDifferences(start, c.solution(), plain.deck.options.tags, nullptr);
        control_changed += m;
        extra.push_back({"changed_elements_without_switch_" + tag, Count(m)});
        control_end = c.solution();
      }
      const Cap cap = ResolveCap(CapText(card, size[0], size[1], "none", transport, SwitchLines(kEpsilonText)), "the quiet wind " + tag);
      Require(cap.deck.options.subtract_equilibrium && cap.deck.options.shock_switch == MeridianShockSwitch::pressure_jump_1,
              "the quiet-wind deck is subtracted and states the switch");
      MeridianOptions o = cap.deck.options;
      std::vector<std::size_t> every(cap.mesh.cells());
      for (std::size_t c = 0; c < every.size(); ++c) every[c] = c;
      o.shock_switch_test_cells = std::make_shared<const std::vector<std::size_t>>(every);
      MeridianSolver s = Take(MeridianSolver::Create(cap.mesh, cap.problem, o, cap.deck.start_s), "create " + tag);
      const MeridianSolution start = s.solution();
      for (int k = 0; k < kSteps; ++k) Need(s.StepToward(cap.deck.stop_s), "a step of " + tag);
      const std::uint64_t n = ArrayDifferences(start, s.solution(), o.tags, nullptr);
      changed += n;
      Tally here_value, here_control;
      const std::uint64_t v = ArrayDifferences(start, s.solution(), o.tags, &here_value, true);
      if (v > 0) where.Add(v, tag + ", a value differs from the start state in " + here_value.first);
      values_changed += v;
      const bool same_clock = SameBits(control_end.time_s, s.solution().time_s);
      const std::uint64_t ac = ArrayDifferences(control_end, s.solution(), o.tags, &here_control) + (same_clock ? 0 : 1);
      if (ac > 0)
        where.Add(ac, tag + ", bits differ from the run without the switch in " + (here_control.first.empty() ? std::string("the clock") : here_control.first));
      against_control += ac;
      // Faces the rule switches when every cell is marked.
      const Layout L = LayoutOf(cap.mesh, o);
      const Marks all(cap.mesh.cells(), 1);
      std::uint64_t switchable = 0;
      for (int i_f = 0; i_f <= L.nr; ++i_f)
        for (int j = 0; j < L.nt; ++j) switchable += RadialRule(L, all, i_f, j) ? 1 : 0;
      for (int i = 0; i < L.nr; ++i)
        for (int j_f = 0; j_f <= L.nt; ++j_f) switchable += ConicalRule(L, all, i, j_f) ? 1 : 0;
      const std::uint64_t steps = s.counters().steps;
      const std::uint64_t expected_faces = 2 * steps * switchable, expected_cells = 2 * steps * cap.mesh.cells();
      const bool counts_ok = steps == static_cast<std::uint64_t>(kSteps) && switchable > 0 && s.counters().shock_faces == expected_faces &&
                             s.counters().shock_cells == expected_cells;
      if (!counts_ok) {
        ++counter_misses;
        where.Add(1, tag + ": shock_faces " + std::to_string(s.counters().shock_faces) + " against " + std::to_string(expected_faces) +
                         ", shock_cells " + std::to_string(s.counters().shock_cells) + " against " + std::to_string(expected_cells));
      }
      extra.push_back({"changed_elements_" + tag, Count(n)});
      extra.push_back({"elements_whose_value_changed_" + tag, Count(v)});
      extra.push_back({"elements_whose_bits_differ_from_the_run_without_the_switch_" + tag, Count(ac)});
      extra.push_back({"shock_faces_" + tag, Count(s.counters().shock_faces)});
      extra.push_back({"switchable_faces_" + tag, Count(switchable)});
      extra.push_back({"compatible_hll_edges_" + tag, Count(s.counters().compatible_hll_edges)});
      extra.push_back({"time_s_" + tag, s.solution().time_s});
    }
  const std::uint64_t bad = values_changed + against_control;
  extra.insert(extra.begin(), {{"elements_whose_value_differs_from_the_start", Count(values_changed)},
                               {"elements_whose_bits_differ_from_the_run_without_the_switch", Count(against_control)},
                               {"runs_whose_counters_miss", Count(counter_misses)},
                               {"elements_whose_zero_changed_sign", Count(changed - values_changed)},
                               {"number_as_reading_ab_first_had_it_no_vote", Count(changed)}});
  rows.Judge("switch.quiet.preserved", bad == 0 && counter_misses == 0, Count(bad), kExactGate, "==",
             "state array elements whose value changed or whose bits differ from the run without the switch",
             "exact: the quiet wind with subtraction is preserved (as cap.zero_drive.preserved); a switched face subtracts the "
             "two-wave flux of the quiet state; the same run without the switch (DECISIONS.md items 35 and 36)",
             "the card with drive=none (balance=steady-wind-1) on 64x16 and 256x64, full and columns, pressure-jump-1 at 5 with every "
             "cell in the test list, 100 accepted steps; judged as DECISIONS.md item 36 says: elements of the state arrays whose "
             "value differs from the start state, a zero of either sign being zero, " +
                 std::to_string(values_changed) + ", plus elements (and clocks) whose bits differ from the same run without the switch "
                 "after the same 100 steps, " +
                 std::to_string(against_control) + "; the counter of switched faces equals the faces of the face rule times two "
                 "evaluations per accepted step (and the counter of marked cells every cell times two) in all four runs: " +
                 std::string(counter_misses == 0 ? "yes" : "no") + "; reported: " + std::to_string(changed - values_changed) +
                 " elements changed only the sign of a zero; without a vote, the number as reading ab first had it (bits against "
                 "the start state): " +
                 std::to_string(changed) + " with the switch and " + std::to_string(control_changed) + " in the same runs without it",
             where.first, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// family quirk (definition 2)
// ---------------------------------------------------------------------------
constexpr int kQuirkNx = 128, kQuirkNy = 16;
constexpr int kQuirkShockFace = 51;  // the face x = 51/128 m
constexpr int kQuirkColumn = 50;     // the column of cells just left of it
constexpr double kQuirkHalf_s = 0.2, kQuirkEnd_s = 0.4;
constexpr double kQuirkStart = 0.037;      // definition 2: the judged number at the start
constexpr double kQuirkStartDigits = 5e-4; // half a unit of its last digit

// A binary64 number rounded to `bits` significant bits.
double RoundToBits(double x, int bits) {
  int e = 0;
  std::frexp(x, &e);
  return std::ldexp(std::round(std::ldexp(x, bits - e)), e - bits);
}

MeridianState QuirkCell(bool perturbed, int i, int j) {
  MeridianState s;
  if (i < kQuirkShockFace) {
    s.rho = 3.692;
    s.v.x = -0.625;
    s.p = 26.85;
    if (perturbed && i == kQuirkColumn && j % 2 == 0) {
      s.rho = 3.557;
      s.v.x = -0.406;
      s.p = 25.54;
    }
  } else {
    s.rho = 1.0;
    s.v.x = -5.0;
    s.p = 0.6;
  }
  return s;
}

struct QuirkSetup {
  MeridianMesh mesh;
  std::shared_ptr<const CellwiseField> problem;
  MeridianOptions options;
  std::string name;
};
QuirkSetup Quirk(bool field, bool perturbed, bool with_switch) {
  std::vector<double> x(kQuirkNx + 1), y(kQuirkNy + 1);
  for (int k = 0; k <= kQuirkNx; ++k) x[static_cast<std::size_t>(k)] = static_cast<double>(k) / 128.0;
  for (int k = 0; k <= kQuirkNy; ++k) y[static_cast<std::size_t>(k)] = static_cast<double>(k - kQuirkNy / 2) / 128.0;
  const double dy = y[1] - y[0];
  const double row_flux = field ? RoundToBits(std::sqrt(kMu0) * dy, 48) : 0.0;
  const std::string name = std::string("quirk ") + (field ? "parallel" : "hydro") + (perturbed ? "" : " unperturbed") +
                           (with_switch ? " with the switch" : " without the switch");
  auto problem = std::make_shared<const CellwiseField>(std::string("fixture/switch-quirk(") + (field ? "parallel" : "hydro") +
                                                           (perturbed ? ")" : ", unperturbed)"),
                                                       x, y, [perturbed](int i, int j) { return QuirkCell(perturbed, i, j); }, row_flux);
  MeridianOptions o;
  o.face.solver = Take(FindFaceSolver("hlld"), "the registered face solver hlld");
  o.face.gamma = 5.0 / 3.0;
  o.face.mu0 = kMu0;
  o.order = 2;
  o.cfl = 0.35;
  o.inner = o.outer = MeridianBoundary::copy;
  o.lower = o.upper = MeridianBoundary::periodic;
  if (with_switch) {
    o.shock_switch = MeridianShockSwitch::pressure_jump_1;
    o.shock_switch_threshold = kEpsilon;
  }
  return QuirkSetup{Take(MeridianMesh::CartesianFromFaces(x, y), "quirk slab"), problem, o, name};
}

// s = p / rho^gamma of the cell (50, j).
double Entropy(const MeridianPrimitives& p, const MeridianMesh& m, int j, double gamma) {
  const std::size_t c = m.cell(kQuirkColumn, j);
  return p.p[c] / std::pow(p.rho[c], gamma);
}
// The judged number of definition 2: |s(50, 1) - s(50, 0)|.
double QuirkNumber(const MeridianSolver& s) {
  const MeridianPrimitives p = Take(s.Primitives(), "primitives");
  const double g = s.options().face.gamma;
  return std::fabs(Entropy(p, s.mesh(), 1, g) - Entropy(p, s.mesh(), 0, g));
}
// The largest |s(50, j + 1) - s(50, j)| over the rows, the pair (15, 0)
// across the periodic boundary included.
double NeighbourRows(const MeridianSolver& s, std::string* where) {
  const MeridianPrimitives p = Take(s.Primitives(), "primitives");
  const double g = s.options().face.gamma;
  double worst = 0.0;
  for (int j = 0; j < kQuirkNy; ++j) {
    const int k = (j + 1) % kQuirkNy;
    const double d = std::fabs(Entropy(p, s.mesh(), k, g) - Entropy(p, s.mesh(), j, g));
    if (!(d <= worst)) {
      worst = d;
      *where = "rows " + std::to_string(j) + " and " + std::to_string(k) + " of column 50";
    }
  }
  return worst;
}

struct QuirkOutcome {
  double start = 0.0, final = 0.0, neighbours = 0.0;
  std::string neighbours_where;
  std::uint64_t steps = 0, halvings = 0, shock_cells = 0, shock_faces = 0, fallbacks = 0;
};
// Advances a solver of definition 2 to 0.2 s and then to 0.4 s.
QuirkOutcome Advance(MeridianSolver& s, const std::string& name) {
  QuirkOutcome q;
  q.start = QuirkNumber(s);
  Require(std::fabs(q.start - kQuirkStart) <= kQuirkStartDigits,
          name + ": the judged number at the start is " + Fmt(q.start) + ", not the 0.037 of definition 2");
  Need(s.AdvanceTo(kQuirkHalf_s), name + ": advancing to 0.2 s");
  Need(s.AdvanceTo(kQuirkEnd_s), name + ": advancing to 0.4 s");
  q.final = QuirkNumber(s);
  q.neighbours = NeighbourRows(s, &q.neighbours_where);
  q.steps = s.counters().steps;
  q.halvings = s.counters().halvings;
  q.shock_cells = s.counters().shock_cells;
  q.shock_faces = s.counters().shock_faces;
  q.fallbacks = s.counters().face_fallbacks;
  return q;
}
QuirkOutcome RunQuirk(const QuirkSetup& q) {
  MeridianSolver s = Take(MeridianSolver::Create(q.mesh, q.problem, q.options, 0.0), "create " + q.name);
  return Advance(s, q.name);
}
Extra QuirkExtra(const QuirkOutcome& q) {
  return {{"value_at_start", q.start},
          {"value_at_0.4_s", q.final},
          {"largest_neighbour_row_difference_column_50", q.neighbours},
          {"steps", Count(q.steps)},
          {"rejected_attempts", Count(q.halvings)},
          {"shock_cells", Count(q.shock_cells)},
          {"shock_faces", Count(q.shock_faces)},
          {"face_fallbacks", Count(q.fallbacks)}};
}

// Elements (i, j) of an array laid out as index = i * rows + j whose bits
// differ from the element (i, 0) of the first row.
template <class T>
std::uint64_t RowDifferences(const std::vector<T>& v, int columns, int row_count) {
  Require(v.size() == static_cast<std::size_t>(columns) * static_cast<std::size_t>(row_count), "an array of the planar run has the shape of the mesh");
  std::uint64_t n = 0;
  for (int i = 0; i < columns; ++i) {
    const std::size_t base = static_cast<std::size_t>(i) * static_cast<std::size_t>(row_count);
    for (int j = 1; j < row_count; ++j)
      if (std::memcmp(&v[base + static_cast<std::size_t>(j)], &v[base], sizeof(T)) != 0) ++n;
  }
  return n;
}

void PlanarSymmetryRow(Rows& rows) {
  const auto t0 = Clock::now();
  std::uint64_t differing = 0;
  Tally where;
  bool marked_in_both = true;
  Extra extra;
  for (bool field : {false, true}) {
    const QuirkSetup q = Quirk(field, false, true);
    MeridianSolver s = Take(MeridianSolver::Create(q.mesh, q.problem, q.options, 0.0), "create " + q.name);
    Need(s.AdvanceTo(kQuirkHalf_s), q.name + ": advancing to 0.2 s");
    Need(s.AdvanceTo(kQuirkEnd_s), q.name + ": advancing to 0.4 s");
    const Sample op = Take(s.SampleOperator(), "final operator sample of " + q.name);
    const MeridianSolution& u = s.solution();
    const int nr = q.mesh.nr(), nt = q.mesh.ntheta();
    const auto add = [&](const std::string& name, std::uint64_t k) {
      where.Add(k, q.name + ", " + name);
      differing += k;
    };
    add("mass", RowDifferences(u.mass, nr, nt));
    add("pr", RowDifferences(u.pr, nr, nt));
    add("ptheta", RowDifferences(u.ptheta, nr, nt));
    add("lz", RowDifferences(u.lz, nr, nt));
    add("etot", RowDifferences(u.etot, nr, nt));
    add("flux_phi", RowDifferences(u.fluxes.flux_phi, nr, nt));
    add("flux_r", RowDifferences(u.fluxes.flux_r, nr + 1, nt));
    add("flux_theta", RowDifferences(u.fluxes.flux_theta, nr, nt + 1));
    add("shock_cell", RowDifferences(op.shock_cell, nr, nt));
    add("radial_switched", RowDifferences(op.radial_switched, nr + 1, nt));
    add("conical_switched", RowDifferences(op.conical_switched, nr, nt + 1));
    const std::uint64_t marked = Nonzero(op.shock_cell);
    if (marked == 0) marked_in_both = false;
    const std::string tag = field ? "parallel" : "hydro";
    extra.push_back({"cells_marked_at_0.4_s_" + tag, Count(marked)});
    extra.push_back({"steps_" + tag, Count(s.counters().steps)});
    extra.push_back({"shock_faces_" + tag, Count(s.counters().shock_faces)});
  }
  rows.Judge("switch.planar.symmetry", differing == 0 && marked_in_both, Count(differing), kExactGate, "==",
             "elements that differ from the first row",
             "exact: data that do not depend on y stay independent of y bit for bit",
             "definition 2 without its perturbed cells, hydro and parallel, pressure-jump-1 at 5, to 0.4 s (landing on 0.2 s): every "
             "row of mass, pr, ptheta, lz, etot, flux_phi, flux_r, flux_theta and of the marks shock_cell, radial_switched and "
             "conical_switched of the final operator sample against the first row; at least one cell marked in both runs: " +
                 std::string(marked_in_both ? "yes" : "no"),
             where.first, Since(t0), extra);
}

// Number of bits in which two byte strings differ (a length difference counts
// eight bits per missing byte).
std::uint64_t ByteBitDifferences(const std::vector<std::uint8_t>& a, const std::vector<std::uint8_t>& b) {
  const std::size_t n = std::min(a.size(), b.size());
  std::uint64_t bits = 8 * static_cast<std::uint64_t>(std::max(a.size(), b.size()) - n);
  for (std::size_t k = 0; k < n; ++k) bits += std::bitset<8>(static_cast<unsigned>(a[k] ^ b[k])).count();
  return bits;
}
std::string Magic(const std::vector<std::uint8_t>& bytes) {
  return bytes.size() >= 8 ? std::string(bytes.begin(), bytes.begin() + 8) : std::string();
}

void QuirkRows(Rows& rows) {
  PlanarSymmetryRow(rows);
  const std::string def2 =
      "definition 2 (128x16 slab, copy x, periodic y, Mach 6 shock at x = 51/128 m, every second row of column 50 perturbed), "
      "hlld, order 2, Courant number 0.35, pressure-jump-1 at 5, to 0.4 s (landing on 0.2 s)";
  const std::string oracle = "the criterion of the Athena++ test quirk (DECISIONS.md item 35)";
  const std::string unit = "Pa (kg/m^3)^-gamma";

  // ---- switch.quirk.hydro ---------------------------------------------------------
  const auto th = Clock::now();
  const QuirkOutcome hydro = RunQuirk(Quirk(false, true, true));
  rows.Judge("switch.quirk.hydro", hydro.final <= kQuirkGate, hydro.final, kQuirkGate, "<=", unit, oracle,
             def2 + ", no field: |p/rho^gamma in cell (50, 1) - p/rho^gamma in cell (50, 0)| at 0.4 s; at the start " + Fmt(hydro.start),
             hydro.neighbours_where, Since(th), QuirkExtra(hydro));

  // ---- the parallel run with the switch (P): quirk.parallel, ledger, ct_drift ------------
  const auto tp = Clock::now();
  const QuirkSetup pset = Quirk(true, true, true);
  MeridianSolver P = Take(MeridianSolver::Create(pset.mesh, pset.problem, pset.options, 0.0), "create " + pset.name);
  const QuirkOutcome par = Advance(P, pset.name);
  rows.Judge("switch.quirk.parallel", par.final <= kQuirkGate, par.final, kQuirkGate, "<=", unit, oracle,
             def2 + ", B_x = sqrt(mu0) T: |p/rho^gamma in cell (50, 1) - p/rho^gamma in cell (50, 0)| at 0.4 s; at the start " +
                 Fmt(par.start),
             par.neighbours_where, Since(tp), QuirkExtra(par));
  {
    const MeridianLedger L = P.Ledger();
    const char* const names[6] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
    const MeridianLedgerLine* lines[6] = {&L.mass, &L.pr, &L.ptheta, &L.lz, &L.etot, &L.flux_phi};
    double worst = 0.0;
    std::string where;
    Extra extra;
    const auto take = [&](const std::string& name, const MeridianLedgerLine& line) {
      const double c = Closure(line);
      extra.push_back({"closure_" + name, c});
      if (!(c <= worst)) {
        worst = c;
        where = name;
      }
    };
    for (int q = 0; q < 6; ++q) take(names[q], *lines[q]);
    for (int q = 0; q < kMeridianMaxTags; ++q) take("tag" + std::to_string(q), L.tag[static_cast<std::size_t>(q)]);
    rows.Judge("switch.quirk.ledger", worst <= kLedgerGate, worst, kLedgerGate, "<=", "of the summed absolute operands",
               "identity of the scheme: current = initial + boundary + source + equilibrium (as cap.ledger)",
               "the run of switch.quirk.parallel at 0.4 s: |residual| / scale of every line of the effective ledger (mass, momenta, "
               "energy, toroidal flux and the four tag lines); a line of zero scale must have a residual of exactly zero",
               where, Since(tp), extra);
  }
  {
    const double drift = P.counters().max_flux_drift;
    rows.Judge("switch.quirk.ct_drift", drift <= kDriftGate, drift, kDriftGate, "<=", "of the local scale (DECISIONS.md item 26)",
               "constrained transport keeps the flux sum of every cell (as cap.ct_drift)",
               "the run of switch.quirk.parallel at 0.4 s: the counter max_flux_drift", "", Since(tp),
               {{"max_flux_imbalance", P.counters().max_flux_imbalance}, {"steps", Count(P.counters().steps)}});
  }

  // ---- switch.restart.bitwise: a second run of the same case, restarted at 0.2 s ------------
  {
    const auto tr = Clock::now();
    MeridianSolver Q = Take(MeridianSolver::Create(pset.mesh, pset.problem, pset.options, 0.0), "create the run to be restarted");
    Need(Q.AdvanceTo(kQuirkHalf_s), "the run to be restarted: advancing to 0.2 s");
    const std::vector<std::uint8_t> half = EncodeRestart(Q.Snapshot());
    const MeridianRestart record = Take(DecodeRestart(half), "decoding the restart bytes at 0.2 s");
    MeridianSolver R = Take(MeridianSolver::Restore(pset.mesh, pset.problem, pset.options, record), "restoring the run at 0.2 s");
    Need(R.AdvanceTo(kQuirkEnd_s), "the restored run: advancing to 0.4 s");
    const std::vector<std::uint8_t> a = EncodeRestart(P.Snapshot()), b = EncodeRestart(R.Snapshot());
    const std::uint64_t bits = ByteBitDifferences(a, b);
    const bool layout = Magic(half) == "AMHDRST4";
    const bool counters = record.counters.shock_cells > 0 && record.counters.shock_faces > 0;
    rows.Judge("switch.restart.bitwise", bits == 0 && layout && counters, Count(bits), kExactGate, "==", "bits",
               "the uninterrupted run (C5)",
               "the case of switch.quirk.parallel run a second time to 0.2 s, written to restart bytes, decoded, restored into a new "
               "solver and continued to 0.4 s, against the uninterrupted run, which also landed on 0.2 s: the restart bytes of the two "
               "final states; the record at 0.2 s is of layout AMHDRST4: " +
                   std::string(layout ? "yes" : "no (" + Magic(half) + ")") + "; its counters of the switch are not zero: " +
                   (counters ? "yes" : "no"),
               "", Since(tr),
               {{"record_bytes_at_0.2_s", Count(half.size())},
                {"final_record_bytes", Count(a.size())},
                {"shock_cells_at_0.2_s", Count(record.counters.shock_cells)},
                {"shock_faces_at_0.2_s", Count(record.counters.shock_faces)},
                {"steps_uninterrupted", Count(P.counters().steps)},
                {"steps_restored", Count(R.counters().steps)}});
  }

  // ---- switch.fault.off (definition 3) -----------------------------------------------------
  {
    const auto tf = Clock::now();
    const QuirkOutcome off = RunQuirk(Quirk(false, true, false));
    // Reported beside it: the parallel case without the switch.  A failure
    // of that run does not decide this row; it is stated in the text.
    double parallel_off = std::numeric_limits<double>::quiet_NaN();
    std::string parallel_note = "";
    try {
      parallel_off = RunQuirk(Quirk(true, true, false)).final;
    } catch (const std::exception& e) {
      parallel_note = "; the parallel run without the switch could not be completed: " + std::string(e.what());
    }
    const bool seen = off.final > kQuirkGate, cured = hydro.final <= kQuirkGate;
    Extra extra = QuirkExtra(off);
    extra.push_back({"hydro_with_switch", hydro.final});
    extra.push_back({"parallel_with_switch", par.final});
    extra.push_back({"parallel_without_switch", parallel_off});
    rows.Judge("switch.fault.off", seen && cured, off.final, kQuirkGate, ">", unit,
               "fault control (item 30, definition 12): the defect must be seen without the switch and the row of the switch must hold",
               "definition 3: the run of switch.quirk.hydro with shock_switch=none gives " + Fmt(off.final) + " (must exceed 0.05: " +
                   (seen ? "yes" : "no") + "); with the switch " + Fmt(hydro.final) + " (must not: " + (cured ? "yes" : "no") +
                   "); the parallel case gives " + Fmt(parallel_off) + " without and " + Fmt(par.final) + " with the switch" +
                   parallel_note,
               off.neighbours_where, Since(tf), extra);
  }
}

// ---------------------------------------------------------------------------
// family configuration: switch.configuration
// ---------------------------------------------------------------------------
// Counted outcomes with the list of the wrong ones.
struct Outcomes {
  std::uint64_t made = 0, wrong = 0;
  std::string wrong_list;
  void Expect(bool ok, const std::string& what) {
    ++made;
    if (ok) return;
    ++wrong;
    wrong_list += (wrong_list.empty() ? "" : "; ") + what;
  }
};
template <class T>
bool RefusedWith(const Result<T>& r, Code code) {
  return !r.ok() && r.error().code == code;
}

// A slab with a uniform superfast state and a uniform field along x, for the
// refusals of the boundary audit with the switch: inflow at x = 0, outflow
// at x = 1 m (v_x = 5 m/s against a fast speed of 1.4 m/s); the field B_x =
// 0.5 sqrt(mu0) T crosses no face of constant y, so a mirror wall carries
// exactly zero flux.
std::shared_ptr<const CellwiseField> UniformSlab(const MeridianMesh& m) {
  const double row_flux = RoundToBits(0.5 * std::sqrt(kMu0) * (m.theta_face_rad()[1] - m.theta_face_rad()[0]), 48);
  return std::make_shared<const CellwiseField>("fixture/switch-uniform-slab", m.r_face_m(), m.theta_face_rad(),
                                               [](int, int) {
                                                 MeridianState s;
                                                 s.rho = 1.0;
                                                 s.p = 1.0;
                                                 s.v.x = 5.0;
                                                 return s;
                                               },
                                               row_flux);
}

// Reading ab, switch.configuration:
//   deck     the card resolves to none (threshold 0); the card with the two
//            keys resolves to pressure_jump_1 at 5; refused with
//            invalid_input (by the parser or by the resolution): the switch
//            without a threshold; a threshold without the switch (5 and 0
//            alone, 5 and 0 beside shock_switch=none); the thresholds 0, -1,
//            inf and nan with the switch; the switch with solver=hll (and
//            induction=uct-hll, so that the pair itself is valid); an unknown
//            token of shock_switch.
//   solver   the refusals of reading aa at creation: with pressure_jump_1 a
//            threshold inf, nan, 0, -1 (invalid_input), the face solver hll
//            (invalid_input), the boundary audit on a mesh with an exterior,
//            a copy or a periodic boundary (unsupported); with none a
//            threshold of 5 or NaN, or a test list (invalid_input); a test list with an
//            index that is not a cell (invalid_input); accepted: the audit
//            with the switch on the boundaries of the cap, and a test list
//            with a valid index.
//   restart  a record of a run with the switch is refused by a solver without
//            it and by one with the threshold 6 (generation_conflict); a run
//            without the switch writes AMHDRST3 and one with it AMHDRST4; the
//            four fields of the switch block survive encoding and decoding.
// Controls (Require, ERROR when they do not hold): the configurations that
// the refusals modify are accepted without the modification.
void ConfigurationRow(Rows& rows, const std::string& card) {
  const auto t0 = Clock::now();
  Outcomes out;
  // ---- deck ----------------------------------------------------------------------
  const auto refused = [&](const std::string& text) { return RefusedWith(ResolveText(text), Code::invalid_input); };
  {
    const auto r = ResolveText(card);
    out.Expect(r.ok() && r.value().options.shock_switch == MeridianShockSwitch::none && SameBits(r.value().options.shock_switch_threshold, 0.0),
               "deck: the card resolves to shock_switch=none with the threshold 0");
    const auto s = ResolveText(card + SwitchLines(kEpsilonText));
    out.Expect(s.ok() && s.value().options.shock_switch == MeridianShockSwitch::pressure_jump_1 &&
                   SameBits(s.value().options.shock_switch_threshold, kEpsilon),
               "deck: the card with the two keys resolves to pressure-jump-1 at 5");
  }
  out.Expect(refused(card + "shock_switch=pressure-jump-1\n"), "deck: the switch without a threshold is refused");
  out.Expect(refused(card + "shock_switch_threshold=5\n"), "deck: a threshold of 5 without the switch is refused");
  out.Expect(refused(card + "shock_switch_threshold=0\n"), "deck: a threshold of 0 without the switch is refused");
  out.Expect(refused(card + "shock_switch=none\nshock_switch_threshold=5\n"), "deck: a threshold of 5 beside shock_switch=none is refused");
  out.Expect(refused(card + "shock_switch=none\nshock_switch_threshold=0\n"), "deck: a threshold of 0 beside shock_switch=none is refused");
  for (const char* t : {"0", "-1", "inf", "nan"})
    out.Expect(refused(card + SwitchLines(t)), std::string("deck: the threshold ") + t + " with the switch is refused");
  {
    const std::string hll_card = CardWith(card, {{"solver", "hll"}, {"induction", "uct-hll"}});
    Require(ResolveText(hll_card).ok(), "control: the card with solver=hll and induction=uct-hll resolves without the switch");
    out.Expect(refused(hll_card + SwitchLines(kEpsilonText)), "deck: the switch with solver=hll is refused");
  }
  out.Expect(refused(card + "shock_switch=pressure-jump-2\nshock_switch_threshold=5\n"), "deck: an unknown token of shock_switch is refused");
  const std::uint64_t deck_cases = out.made;

  // ---- solver ----------------------------------------------------------------------
  const FaceSolverPtr hll = Take(FindFaceSolver("hll"), "the registered two-wave solver hll");
  const Cap cap = ResolveCap(CardWith(card, {{"nr", "64"}, {"ntheta", "16"}, {"drive", "none"}}), "the quiet cap 64x16");
  const auto create = [](const MeridianMesh& m, const std::shared_ptr<const MeridianProblem>& p, const MeridianOptions& o) {
    return MeridianSolver::Create(m, p, o, 0.0);
  };
  const MeridianOptions base = cap.deck.options;
  MeridianOptions on = base;
  on.shock_switch = MeridianShockSwitch::pressure_jump_1;
  on.shock_switch_threshold = kEpsilon;
  Require(create(cap.mesh, cap.problem, base).ok(), "control: the cap without the switch is accepted");
  Require(create(cap.mesh, cap.problem, on).ok(), "control: the cap with the switch at 5 is accepted");
  for (double t : {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN(), 0.0, -1.0}) {
    MeridianOptions o = on;
    o.shock_switch_threshold = t;
    out.Expect(RefusedWith(create(cap.mesh, cap.problem, o), Code::invalid_input),
               "solver: the threshold " + Fmt(t) + " with the switch is refused with invalid_input");
  }
  {
    MeridianOptions o = base;
    o.face.solver = hll;
    Require(create(cap.mesh, cap.problem, o).ok(), "control: the cap with the face solver hll and without the switch is accepted");
    o.shock_switch = MeridianShockSwitch::pressure_jump_1;
    o.shock_switch_threshold = kEpsilon;
    out.Expect(RefusedWith(create(cap.mesh, cap.problem, o), Code::invalid_input), "solver: the switch with the face solver hll is refused with invalid_input");
  }
  // With shock_switch=none every threshold other than zero is refused; a NaN
  // is "other than zero" as well (reading aa).
  for (double t : {kEpsilon, std::numeric_limits<double>::quiet_NaN()}) {
    MeridianOptions o = base;
    o.shock_switch_threshold = t;
    out.Expect(RefusedWith(create(cap.mesh, cap.problem, o), Code::invalid_input),
               "solver: the threshold " + Fmt(t) + " with shock_switch=none is refused with invalid_input");
  }
  const auto list = [](std::vector<std::size_t> cells) { return std::make_shared<const std::vector<std::size_t>>(std::move(cells)); };
  {
    MeridianOptions o = base;
    o.shock_switch_test_cells = list({cap.mesh.cell(3, 4)});
    out.Expect(RefusedWith(create(cap.mesh, cap.problem, o), Code::invalid_input), "solver: a test list with shock_switch=none is refused with invalid_input");
  }
  {
    MeridianOptions o = on;
    o.shock_switch_test_cells = list({cap.mesh.cell(3, 4), cap.mesh.cells()});
    out.Expect(RefusedWith(create(cap.mesh, cap.problem, o), Code::invalid_input),
               "solver: a test list with an index that is not a cell is refused with invalid_input");
  }
  {
    MeridianOptions o = on;
    o.audit_boundary = true;
    out.Expect(create(cap.mesh, cap.problem, o).ok(), "solver: the boundary audit with the switch is accepted on the boundaries of the cap");
  }
  {
    MeridianOptions o = on;
    o.shock_switch_test_cells = list({cap.mesh.cell(3, 4)});
    out.Expect(create(cap.mesh, cap.problem, o).ok(), "solver: a test list with a valid index is accepted");
  }
  {
    const MeridianMesh slab = Take(MeridianMesh::CartesianFromFaces(UniformFaces(16, 0.0, 1.0), UniformFaces(8, 0.0, 0.5)), "audit slab");
    const auto problem = UniformSlab(slab);
    using B = MeridianBoundary;
    const struct {
      const char* kind;
      B inner, outer, lower, upper;
    } cases[3] = {{"exterior", B::inflow, B::outflow, B::reflect, B::exterior},
                  {"copy", B::inflow, B::outflow, B::reflect, B::copy},
                  {"periodic", B::periodic, B::periodic, B::reflect, B::reflect}};
    for (const auto& c : cases) {
      MeridianOptions o;
      o.inner = c.inner;
      o.outer = c.outer;
      o.lower = c.lower;
      o.upper = c.upper;
      o.audit_boundary = true;
      Require(create(slab, problem, o).ok(), std::string("control: the slab with a boundary of kind ") + c.kind + " and the audit is accepted without the switch");
      MeridianOptions w = o;
      w.audit_boundary = false;
      w.shock_switch = MeridianShockSwitch::pressure_jump_1;
      w.shock_switch_threshold = kEpsilon;
      Require(create(slab, problem, w).ok(), std::string("control: the slab with a boundary of kind ") + c.kind + " and the switch is accepted without the audit");
      w.audit_boundary = true;
      out.Expect(RefusedWith(create(slab, problem, w), Code::unsupported),
                 std::string("solver: the boundary audit with the switch on a mesh with a boundary of kind ") + c.kind + " is refused with unsupported");
    }
  }
  const std::uint64_t solver_cases = out.made - deck_cases;

  // ---- restart ---------------------------------------------------------------------
  {
    MeridianOptions o = on;
    o.shock_switch_test_cells = list({cap.mesh.cell(10, 5), cap.mesh.cell(30, 8)});
    MeridianSolver s = Take(create(cap.mesh, cap.problem, o), "create the quiet cap with the switch and a test list");
    for (int k = 0; k < 2; ++k) Need(s.StepToward(cap.deck.stop_s), "a step of the quiet cap with the switch");
    const MeridianRestart snap = s.Snapshot();
    Require(snap.counters.shock_cells > 0 && snap.counters.shock_faces > 0, "the run with the switch has counted marked cells and switched faces");
    const std::vector<std::uint8_t> bytes = EncodeRestart(snap);
    out.Expect(Magic(bytes) == "AMHDRST4", "restart: a run with the switch writes AMHDRST4");
    const Result<MeridianRestart> back = DecodeRestart(bytes);
    out.Expect(back.ok() && back.value().shock_switch == snap.shock_switch && back.value().shock_switch == static_cast<int>(MeridianShockSwitch::pressure_jump_1) &&
                   SameBits(back.value().shock_switch_threshold, kEpsilon) && back.value().counters.shock_cells == snap.counters.shock_cells &&
                   back.value().counters.shock_faces == snap.counters.shock_faces,
               "restart: the four fields of the switch survive encoding and decoding");
    Require(back.ok(), "the restart bytes of the run with the switch decode");
    Require(MeridianSolver::Restore(cap.mesh, cap.problem, o, back.value()).ok(), "control: the record is restored by a solver with the same options");
    out.Expect(RefusedWith(MeridianSolver::Restore(cap.mesh, cap.problem, base, back.value()), Code::generation_conflict),
               "restart: the record is refused by a solver without the switch with generation_conflict");
    MeridianOptions other = o;
    other.shock_switch_threshold = 6.0;
    out.Expect(RefusedWith(MeridianSolver::Restore(cap.mesh, cap.problem, other, back.value()), Code::generation_conflict),
               "restart: the record is refused by a solver with the threshold 6 with generation_conflict");
    MeridianSolver plain = Take(create(cap.mesh, cap.problem, base), "create the quiet cap without the switch");
    for (int k = 0; k < 2; ++k) Need(plain.StepToward(cap.deck.stop_s), "a step of the quiet cap without the switch");
    const std::vector<std::uint8_t> plain_bytes = EncodeRestart(plain.Snapshot());
    out.Expect(Magic(plain_bytes) == "AMHDRST3", "restart: a run without the switch writes AMHDRST3");
    // A record of layout AMHDRST4 whose switch block is all zero (reading aa:
    // one encoding per record).  The encoder never writes one, so it is put
    // together here from the record without the switch: the other magic, the
    // same fields, a switch block (the switch, the threshold as binary64,
    // the marked cells, the switched faces; each in eight little-endian
    // bytes, as every number of this format, a signed integer sign-extended)
    // and a new digest of all bytes before it.  Control: the same bytes with
    // a stated switch are accepted.
    const auto with_block = [&](std::int32_t sw, double threshold) {
      const std::size_t digest = Sha256::kDigestBytes;
      Require(plain_bytes.size() > 12 + digest, "the record without the switch has a frame");
      std::vector<std::uint8_t> b(plain_bytes.begin(), plain_bytes.end() - static_cast<std::ptrdiff_t>(digest));
      const char magic[8] = {'A', 'M', 'H', 'D', 'R', 'S', 'T', '4'};
      std::memcpy(b.data(), magic, 8);
      const auto put = [&b](std::uint64_t v, int bytes) {
        for (int k = 0; k < bytes; ++k) b.push_back(static_cast<std::uint8_t>((v >> (8 * k)) & 0xffu));
      };
      std::uint64_t threshold_bits = 0;
      std::memcpy(&threshold_bits, &threshold, sizeof threshold_bits);
      put(static_cast<std::uint64_t>(static_cast<std::int64_t>(sw)), 8);
      put(threshold_bits, 8);
      put(0, 8);
      put(0, 8);
      Sha256 h;
      h.Update(b.data(), b.size());
      const Sha256::Digest d = h.Finish();
      b.insert(b.end(), d.begin(), d.end());
      return b;
    };
    const Result<MeridianRestart> stated = DecodeRestart(with_block(static_cast<std::int32_t>(MeridianShockSwitch::pressure_jump_1), kEpsilon));
    Require(stated.ok() && stated.value().shock_switch == static_cast<int>(MeridianShockSwitch::pressure_jump_1) &&
                SameBits(stated.value().shock_switch_threshold, kEpsilon),
            "control: the record put together with a stated switch block is decoded");
    out.Expect(RefusedWith(DecodeRestart(with_block(0, 0.0)), Code::corrupt),
               "restart: a record of layout AMHDRST4 whose switch block is all zero is refused by the decoder with corrupt");
  }
  const std::uint64_t restart_cases = out.made - deck_cases - solver_cases;

  rows.Judge("switch.configuration", out.wrong == 0, Count(out.wrong), kExactGate, "==", "wrong outcomes",
             "the resolutions and refusals of DECISIONS.md item 35 and item 31, readings aa and ab",
             std::to_string(out.made) + " cases (" + std::to_string(deck_cases) + " of the deck, " + std::to_string(solver_cases) +
                 " of the solver, " + std::to_string(restart_cases) + " of the restart record; listed in the program)" +
                 (out.wrong == 0 ? std::string("; every outcome as stated") : "; wrong: " + out.wrong_list),
             out.wrong_list, Since(t0),
             {{"cases", Count(out.made)}, {"deck_cases", Count(deck_cases)}, {"solver_cases", Count(solver_cases)}, {"restart_cases", Count(restart_cases)}});
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "examples"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const std::string only = a.get("only");
  const std::vector<std::string> families = {"sensor", "faces", "identity", "quirk", "configuration"};
  if (!only.empty() && std::find(families.begin(), families.end(), only) == families.end()) {
    std::cerr << "usage: amhd-test-solar-switch --group-dir DIR --group solar --test-name NAME --examples DIR "
                 "[--only sensor|faces|identity|quirk|configuration]\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "switch"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  // The card, read when a family needs it (an unreadable card is ERROR of that family).
  const std::string examples = a.get("examples");
  const auto card = [&examples]() {
    Require(!examples.empty(), "--examples DIR is needed by this family");
    std::string text = ReadFile(examples + "/solar-cap-1.in");
    Require(!text.empty(), "the example deck " + examples + "/solar-cap-1.in cannot be read");
    if (text.back() != '\n') text += '\n';
    return text;
  };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("sensor"))
    RunFamily(rows, {"switch.sensor.definition", "switch.sensor.columns", "switch.sensor.quiet_wind"}, [&] {
      SensorRows(rows);
      QuietWindRow(rows, card());
    });
  if (want("faces")) RunFamily(rows, {"switch.face.two_wave", "switch.edge.two_wave"}, [&] { FaceEdgeRows(rows); });
  if (want("identity"))
    RunFamily(rows, {"switch.off.identity", "switch.quiet.preserved"}, [&] {
      const std::string text = card();
      OffIdentityRow(rows, text);
      QuietPreservedRow(rows, text);
    });
  if (want("quirk"))
    RunFamily(rows,
              {"switch.planar.symmetry", "switch.quirk.hydro", "switch.quirk.parallel", "switch.quirk.ledger", "switch.quirk.ct_drift",
               "switch.restart.bitwise", "switch.fault.off"},
              [&] { QuirkRows(rows); });
  if (want("configuration")) RunFamily(rows, {"switch.configuration"}, [&] { ConfigurationRow(rows, card()); });
  return rows.not_pass ? 1 : 0;
}
