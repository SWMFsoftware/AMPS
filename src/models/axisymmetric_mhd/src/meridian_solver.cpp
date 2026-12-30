// src/meridian_solver.cpp -- unsplit finite-volume ideal-MHD update on the
// meridian mesh with upwind constrained transport.  The method, the stored
// unknowns, the boundary kinds and the recorded deviations from the
// proposal's wording are described in include/amps_mhd/meridian_solver.hpp.
//
// Layout of this file
//   1. padded work arrays and index helpers; then the two classes:
//      1a. Piece -- one rectangle of cells with its arrays and the routines
//          that loop over them;
//      1b. MeridianSolver::Impl, the driver -- the stepping, the ledgers and
//          the public calls.  It runs the phases of its pieces and calls a
//          MeridianPieceTransport (src/meridian_transport.hpp) where data
//          cross the seams between them.  A mesh has one piece unless the
//          caller gives a layout (amps_mhd/meridian_layout.hpp), and all
//          pieces live in this process unless the caller gives a group of
//          processes (amps_mhd/process_group.hpp;
//          PARALLELIZATION_PROPOSAL_v1.md; DECISIONS.md items 67, 71, 75
//          and 79).
//   2. the driver's checks of the options; the piece's ghost geometry,
//      potential moments, the problem's tables, what crosses a seam, recovery,
//      ghost cells, slopes
//   3. the spatial operator: the five phases of the piece (recovery; slopes
//      and marks; raw and effective fluxes of the faces; edge voltages; cell
//      rates and ledger rates) and the driver's Evaluate, which runs them
//   4. initial data and the quiet reference
//   5. time stepping (plan, attempt, commit; lockstep), ledgers and accessors
//
// Local frames handed to the face solver (right-handed, (n, t1, t2)):
//   radial face   (r, theta, phi)
//   conical face  (theta, phi, r)
// so that, with FaceFlux::induction_t1/t2 the fluxes of B_t1/B_t2 across the
// face (A4: F_r(B_theta) = -E_phi, F_theta(B_r) = +E_phi, F_r(B_phi) =
// E_theta, F_theta(B_phi) = -E_r):
//   radial face:   induction_t2 = flux of B_phi across r
//   conical face:  induction_t1 = flux of B_phi across theta
// The poloidal induction fluxes of the faces are not used: the poloidal field
// changes only through the shared edge voltage.
//
// Raw, quiet and effective quantities (stage B; design A, N11)
// ------------------------------------------------------------
// "Raw" is the flux, voltage or source of the live state alone.  "Quiet" is
// the same quantity of the problem's quiet state, evaluated once at creation
// (and once more with the two-wave face flux, for faces on which the live
// solve falls back).  "Effective" is what the update applies:
//   without a quiet reference:  effective = raw (the energy flux of a face
//       plus the face potential times its mass flux when gravity is on);
//   with a quiet reference:     effective = raw - quiet (+ the problem's
//       reference mass flux for mass), the energy flux again with the face
//       potential times (raw - quiet) mass flux.
// A tag flux is the donor fraction, chosen by the sign of the effective mass
// flux, times that flux.  The effective ledger books effective quantities;
// the raw ledger books raw ones and the cell-summed difference.
#include "amps_mhd/meridian_solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <type_traits>
#include <utility>

#include "amps_mhd/meridian_audit.hpp"
#include "amps_mhd/meridian_window.hpp"
#include "meridian_transport.hpp"

namespace AMPS::MHD {

const char* MeridianBoundaryName(MeridianBoundary b) {
  switch (b) {
    case MeridianBoundary::axis: return "axis";
    case MeridianBoundary::exterior: return "exterior";
    case MeridianBoundary::copy: return "copy";
    case MeridianBoundary::periodic: return "periodic";
    case MeridianBoundary::inflow: return "inflow";
    case MeridianBoundary::outflow: return "outflow";
    case MeridianBoundary::reflect: return "reflect";
  }
  return "unknown";
}

const char* MeridianTransportName(MeridianTransport t) {
  switch (t) {
    case MeridianTransport::full: return "full";
    case MeridianTransport::columns: return "columns";
  }
  return "unknown";
}

const char* MeridianShockSwitchName(MeridianShockSwitch s) {
  switch (s) {
    case MeridianShockSwitch::none: return "none";
    case MeridianShockSwitch::pressure_jump_1: return "pressure-jump-1";
  }
  return "unknown";
}

// Default inflow state: the point state at the centroid of the face.
Result<MeridianState> MeridianProblem::InflowState(const MeridianBoundaryFace& face) const {
  MeridianPoint at;
  at.time_s = face.time_s;
  at.x1 = face.x1;
  at.x2 = face.x2_centroid;
  at.R_m = face.x1 * std::sin(face.x2_centroid);
  at.z_m = face.x1 * std::cos(face.x2_centroid);
  return face.quiet ? QuietState(at) : State(at);
}

namespace {

constexpr int G = 2;  // ghost layers (A2)

// Primitive variables of a cell, in the order used by every work array.
enum Var : int {
  kRho = 0,  // kg m^-3
  kVr = 1,   // m s^-1
  kVt = 2,   // m s^-1
  kOm = 3,   // v_phi / R, s^-1 (m s^-1 on the slab, where R = 1)
  kP = 4,    // Pa
  kBr = 5,   // T
  kBt = 6,   // T
  kBe = 7,   // B_phi / R, T m^-1 (T on the slab)
  kFirstTag = 8
};

// The boundary audit reads the padded work arrays in this order.
static_assert(kRho == MeridianPrimitiveIndex::rho && kVr == MeridianPrimitiveIndex::v_r && kVt == MeridianPrimitiveIndex::v_theta &&
                  kOm == MeridianPrimitiveIndex::omega && kP == MeridianPrimitiveIndex::p && kBr == MeridianPrimitiveIndex::B_r &&
                  kBt == MeridianPrimitiveIndex::B_theta && kBe == MeridianPrimitiveIndex::beta &&
                  kFirstTag == MeridianPrimitiveIndex::first_tag,
              "the audit's primitive order must be the solver's");

// Ledger quantities.
enum Quantity : int { qMass = 0, qPr = 1, qPt = 2, qLz = 3, qE = 4, qFphi = 5, qFirstTag = 6 };
constexpr int kQuantities = qFirstTag + kMeridianMaxTags;
static_assert(kQuantities == kMeridianLedgerQuantities, "the restart record and the ledger must agree");

// Boundary sides, in the order of MeridianBoundaryTotals.
enum Side : int { sInner = 0, sOuter = 1, sLower = 2, sUpper = 3 };

// Gauss-Legendre rules on [0, 1].  The three-point rule is the stage A rule
// and is kept digit for digit; the five-point rule serves the stage B packs,
// whose cell integrals are compared with closed forms at 1e-12.
const double kGauss3X[3] = {0.5 - 0.5 * 0.7745966692414834, 0.5, 0.5 + 0.5 * 0.7745966692414834};
const double kGauss3W[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
const double kGauss5X[5] = {0.5 - 0.5 * 0.9061798459386640, 0.5 - 0.5 * 0.5384693101056831, 0.5,
                            0.5 + 0.5 * 0.5384693101056831, 0.5 + 0.5 * 0.9061798459386640};
const double kGauss5W[5] = {0.5 * 0.2369268850561891, 0.5 * 0.4786286704993665, 0.5 * 0.5688888888888889,
                            0.5 * 0.4786286704993665, 0.5 * 0.2369268850561891};

Error Fail(Code code, const char* op, const std::string& detail, std::int64_t index = -1) {
  return MakeError(code, std::string("MeridianSolver::") + op, detail, index);
}

// Limited slope of q about x0 (monotonized central, header comment): zero at
// an extremum; otherwise the smallest in magnitude of the central secant and
// the two one-sided differences scaled so that the face values at xfm and xfp
// stay between the neighbouring means (factor 2 on a uniform mesh).
inline double LimitedSlope(double qm, double q0, double qp, double xm, double x0, double xp, double xfm, double xfp) {
  const double dl = (q0 - qm) / (x0 - xm), dr = (qp - q0) / (xp - x0);
  if (!(dl * dr > 0.0)) return 0.0;
  const double dc = (qp - qm) / (xp - xm);
  const double a = dl * ((x0 - xm) / (x0 - xfm)), b = dr * ((xp - x0) / (xfp - x0));
  double s = std::fabs(a) < std::fabs(b) ? a : b;
  if (std::fabs(dc) < std::fabs(s)) s = dc;
  return s;
}

// Fast magnetosonic speed [m/s] along a direction in which the field
// component is bn [T], for a state of density rho, pressure p and field
// magnitude squared b2 [T^2]:
//   c_f^2 = ( a^2 + b^2 + sqrt((a^2 + b^2)^2 - 4 a^2 b_n^2) ) / 2,
// a^2 = gamma p / rho, b^2 = B^2/(mu0 rho), b_n^2 = B_n^2/(mu0 rho).
inline double NormalFastSpeed(double rho, double p, double bn, double b2, double gamma, double mu0) {
  const double a2 = gamma * p / rho, bb = b2 / (mu0 * rho), bn2 = bn * bn / (mu0 * rho);
  const double disc = std::max(0.0, (a2 + bb) * (a2 + bb) - 4.0 * a2 * bn2);
  return std::sqrt(0.5 * (a2 + bb + std::sqrt(disc)));
}

// The ledger terms of one evaluation: sums over the cells and over the
// boundary faces of one piece.  The driver adds them over the pieces
// (MeridianSolver::Impl::MergedRates).
struct LedgerRates {
  // Ledger rates of the effective ledger: inflow through the non-axis
  // boundaries and the applied sources; and each with every operand taken by
  // absolute value before it is summed (each boundary face, each cell
  // source): the scale of the ledger line (DECISIONS.md item 25).
  std::array<double, kQuantities> boundary{}, source{};
  std::array<double, kQuantities> boundary_abs{}, source_abs{};
  // Raw ledger: boundary and source of the live state alone, and the
  // correction, the sum over the cells of (applied rate - raw rate).
  std::array<double, kQuantities> raw_boundary{}, raw_source{}, correction{};
  std::array<double, kQuantities> raw_boundary_abs{}, raw_source_abs{}, correction_abs{};
  // Per side (Side), effective and raw.
  std::array<std::array<double, kQuantities>, 4> side_eff{}, side_raw{};
  // Fixed sector (effective).
  std::array<double, kQuantities> sector_boundary{}, sector_source{};
  std::array<double, kQuantities> sector_boundary_abs{}, sector_source_abs{};
};

// Rates of change and the by-products of one operator evaluation.
struct Rates : LedgerRates {
  // Applied rates (what the update uses).
  std::vector<double> dmass, dpr, dpt, dlz, de, dfphi;        // per cell
  std::array<std::vector<double>, kMeridianMaxTags> dtag;     // per cell
  std::vector<double> emf;                                    // per edge, V (applied)
  std::vector<double> dfr, dft;                               // per face, Wb/s
  // Rates of the unsubtracted operator, kept apart only with a quiet
  // reference (otherwise the applied arrays are the raw ones).
  std::vector<double> raw_dmass, raw_dpr, raw_dpt, raw_dlz, raw_de, raw_dfphi, raw_emf;
  // Step record (MeridianStepFluxes), as rates; filled when requested.
  std::vector<double> rec_mass_r, rec_mass_t, rec_ref_r, rec_ref_t, rec_e_r, rec_e_t;
  // Audit taps: the transfer rate into the domain that the cell update
  // consumed, per side, quantity and position along the side; filled when
  // the boundary audit is on.
  std::array<std::array<std::vector<double>, kQuantities>, 4> applied;
  double dt_unit = 0.0;                                       // min over the piece's cells of 2V / sum(A alpha), s
  std::uint64_t face_solves = 0, fallbacks = 0, degenerate = 0, hll_edges = 0, slope_reductions = 0;
  // Shock-front switch: cells the sensor marked and faces switched to the
  // two-wave flux in this evaluation (zero without the switch).
  std::uint64_t shock_cells = 0, shock_faces = 0;
  double min_rho = 0.0, min_p = 0.0, min_frac = 1.0;
};

// What a stored evaluation of the quiet state keeps (design A, N11): the
// face-integrated fluxes with the configured face solver and with the
// two-wave flux, the toroidal induction fluxes, the edge voltages in the
// default and in the two-wave composition, and the cell sources.
struct QuietOperator {
  std::vector<double> IR[5], IT[5];        // default stencil
  std::vector<double> IRh[5], ITh[5];      // two-wave flux at every face
  std::vector<double> FbR, FbT, FbRh, FbTh;
  std::vector<double> emf, emf_h;          // per edge, V
  std::vector<double> src_r, src_t;        // geometric sources per cell (N)
  std::vector<double> raw_dmass;           // unsubtracted mass rate per cell (fault control only)
  // Quiet primitives and slopes (padded), kept for the boundary audit.
  std::vector<double> W, Sr, St;
};

// Every loop of the solver that can fail, in the order in which a solver in
// one piece runs them.  A piece that fails notes the loop and the position in
// it, counted over the whole mesh; the smallest pair is the failure that the
// solver in one piece reports (MeridianOutcome, PARALLELIZATION_PROPOSAL_v1.md
// Section 4.6).  Only failures between two agreements are ever compared.
enum Loop : int {
  // creation
  lSetup, lReferenceR, lReferenceT, lReferenceSum, lReferenceColumns, lHeating,
  lCorners, lCornersAxis, lCornersWall, lCells, lColumnData,
  // one evaluation
  lRecover, lGhostR, lGhostT, lFacesR, lFacesT, lGhostFacesR, lGhostFacesT, lEdges,
  // the stage and the candidate
  lAudit, lTagRange
};

// The arrays of a solution by number: 0 to 7 as listed, 8 + q the tag q.
constexpr int kStateArrays = 8;
template <class Solution>
auto& StateArray(Solution& u, int n) {
  switch (n) {
    case 0: return u.mass;
    case 1: return u.pr;
    case 2: return u.ptheta;
    case 3: return u.lz;
    case 4: return u.etot;
    case 5: return u.fluxes.flux_r;
    case 6: return u.fluxes.flux_theta;
    case 7: return u.fluxes.flux_phi;
    default: return u.tag_mass[static_cast<std::size_t>(n - kStateArrays)];
  }
}
// The array that a ledger quantity sums.
constexpr int StateArrayOf(int q) { return q <= qE ? q : q == qFphi ? 7 : kStateArrays + (q - qFirstTag); }

// Potential moments of `nr` rows of cells between the faces r[0] .. r[nr]
// (A2 items 3 and 5; design A, N11).  With a and b the radial faces of a cell:
//   volume mean of 1/r    = int r dr / int r^2 dr = (3/2)(a + b)/(a^2 + a b + b^2)
//   area mean on r = a    = 1/a
//   conical-face mean     = int dr / int r dr     = 2/(a + b)      (area element r dr)
//   volume mean of 1/r^2  = int dr / int r^2 dr   = 3/(a^2 + a b + b^2)
// These closed forms have no cancellation.  All zero for gm = 0.
struct PotentialMoments {
  std::vector<double> cell, radial_face, conical_face;  // of -GM/r [J/kg]
  std::vector<double> attraction;                       // of GM/r^2 per cell [m/s^2]
};
PotentialMoments FormPotentialMoments(double gm, const double* r, int nr) {
  PotentialMoments m;
  m.cell.assign(nr, 0.0);
  m.radial_face.assign(nr + 1, 0.0);
  m.conical_face.assign(nr, 0.0);
  m.attraction.assign(nr, 0.0);
  if (!(gm > 0.0)) return m;
  for (int i = 0; i <= nr; ++i) m.radial_face[i] = -gm / r[i];
  for (int i = 0; i < nr; ++i) {
    const double a = r[i], b = r[i + 1], p3 = a * a + a * b + b * b;
    m.cell[i] = -gm * 1.5 * (a + b) / p3;
    m.conical_face[i] = -2.0 * gm / (a + b);
    m.attraction[i] = 3.0 * gm / p3;
  }
  return m;
}

// Which objects of the mesh an array has one value for.
enum class Shape { cell, radial_face, conical_face, edge };
constexpr Shape StateShape(int n) { return n == 5 ? Shape::radial_face : n == 6 ? Shape::conical_face : Shape::cell; }

}  // namespace

namespace {

// ---------------------------------------------------------------------------
// 1a. One piece of the mesh
// ---------------------------------------------------------------------------
// A Piece holds everything of the solver that belongs to one rectangle of
// cells (PARALLELIZATION_PROPOSAL_v1.md, Sections 4.2 and 4.10; DECISIONS.md
// items 67, 71 and 75): its window of the mesh, its part of the stored state
// and of the stage arrays, the tables of the problem's data, the work arrays
// of one evaluation and the stored operator of the quiet state.  Its routines
// are the phases of one evaluation and the loops over its own cells.  A piece
// knows nothing of the time step, of the ledgers or of other pieces: the
// driver (MeridianSolver::Impl) runs its phases, and a MeridianPieceTransport
// carries what crosses a seam.
//
// Sides.  Each side of a piece (inner and outer in radius, lower and upper in
// angle) is either a boundary of the mesh, with the boundary kind of the
// options, or a SEAM, beyond which another piece continues the mesh.  A solver
// in one piece has no seam, and the arrays of its piece are the arrays of the
// mesh.
//
// Ownership (amps_mhd/meridian_layout.hpp).  The piece owns the faces and
// edges on its outer and upper seams and computes them.  Those on its inner
// and lower seams belong to the pieces there: this piece receives their fluxes
// and voltages and computes none of them.  Its loops over radial faces and
// over the rows of edges therefore start at `rf0`, those over conical faces
// and over the columns of edges at `cf0`.  Both pieces store the magnetic flux
// of a seam face and advance it with the same voltages.
//
// Corners.  Where a radial and an angular seam cross, four pieces meet at one
// edge.  Its owner is the piece inside and below it; the voltage reaches the
// other three over the seams, the diagonal one in two steps
// (src/meridian_transport.hpp).  The two by two cells diagonally beyond a
// corner arrive in the same way, as ghost rows of the angular neighbour.
//
// Indices i, j are those of the piece.  An index that leaves the piece (in an
// error) or enters it (in an option) is an index of the mesh.
struct Piece final : MeridianSeamPiece {
  Piece(const MeridianWindow& w, std::shared_ptr<const MeridianProblem> p, const MeridianOptions& o)
      : win(w), problem(std::move(p)), opt(o) {}

  int number = 0;  // in the layout
  // The piece's view of the mesh (amps_mhd/meridian_window.hpp): its own
  // indices for the arrays below, the geometry of the whole mesh.
  MeridianWindow win;
  std::shared_ptr<const MeridianProblem> problem;
  // The options of the run.  They belong to the driver, which outlives the
  // piece and never changes them.
  const MeridianOptions& opt;
  // Which sides are seams; the first radial face (and row of edges) that the
  // piece owns: 0, or 1 behind an inner seam; and the first conical face (and
  // column of edges): 0, or 1 behind a lower seam.
  bool seam_inner = false, seam_outer = false, seam_lower = false, seam_upper = false;
  int rf0 = 0, cf0 = 0;
  // What the loops since the last agreement came to; the driver collects it.
  MeridianOutcome outcome;
  // The rates of the evaluation in progress (k0 or k1), for the exchanges.
  Rates* now = nullptr;

  MeridianSolution sol;
  MeridianSolution quiet;  // the quiet state (cell integrals and fluxes)
  int nr = 0, nt = 0, nv = 0, ntag = 0;
  bool columns = false;   // MeridianTransport::columns
  bool gravity = false;   // gm_m3_s2 > 0

  // Padded coordinates: faces rf[i_f + G], i_f = -G .. nr + G; cell centroids
  // rc[i + G] and conical-face centroids rcf[i + G], i = -G .. nr + G - 1;
  // the same for theta (the centroid of a radial face in theta is the cell's).
  std::vector<double> rf, rc, rcf, tf, tc;

  // Potential moments (zero without gravity).  ONE set of numbers serves the
  // initial data, the recovery, the face flux and the restart identity:
  //   phi_cell[i]   exact volume mean of -GM/r over a cell of radial index i,
  //                 -GM (3/2)(a + b)/(a^2 + a b + b^2)            [J/kg]
  //   phi_rface[i]  exact area mean over the radial face i, -GM/r_i
  //   phi_cface[i]  exact area mean over a conical face of radial index i
  //                 (weight r dr), -2 GM/(a + b)
  //   grav_cell[i]  volume mean of GM/r^2, 3 GM/(a^2 + a b + b^2)  [m/s^2]
  std::vector<double> phi_cell, phi_rface, phi_cface, grav_cell;

  // Problem data fixed at creation: the reference mass flux of every face
  // [kg/s] (zero if the problem has none) and the heating of every cell [W].
  std::vector<double> FrefR, FrefT;
  bool has_fref = false;
  std::vector<double> heatW;
  std::vector<double> psi;  // flux function at the corners [Wb], during creation only

  // Work arrays of one evaluation.
  std::vector<double> W, Sr, St;                       // padded cells x nv
  std::vector<double> IR[5], IT[5];                    // RAW face-integrated fluxes: mass, pr, pt, lz, e
  std::vector<double> IRe[5], ITe[5];                  // EFFECTIVE fluxes (see the file comment)
  std::array<std::vector<double>, kMeridianMaxTags> IRtag, ITtag;   // tag fluxes (effective)
  std::array<std::vector<double>, kMeridianMaxTags> tagRm, tagRp, tagTm, tagTp;  // donor fractions per face side
  std::vector<double> FbR, FbT;                        // raw flux of B_phi across the face, T m/s
  std::vector<double> FbRe, FbTe;                      // effective
  std::vector<double> alphaR, alphaT;                  // bounding signal speed per face
  // Face data for the edge voltage; radial faces padded in theta, conical
  // faces padded in r: transverse upwind velocity, face-normal field, the
  // solver's coefficients, the two-wave coefficients, fallback flag.
  // (uR_vh, uT_vh: the same transverse velocity formed with the two-wave
  // weights, for edges that are rebuilt as a two-wave stencil.)
  std::vector<double> uR_v, uR_vh, uR_b, uR_am, uR_ap, uR_dm, uR_dp, uR_hm, uR_hp, uR_hd;
  std::vector<double> uT_v, uT_vh, uT_b, uT_am, uT_ap, uT_dm, uT_dp, uT_hm, uT_hp, uT_hd;
  std::vector<unsigned char> uR_fb, uT_fb;
  std::vector<unsigned char> edge_hll;                 // per edge: rebuilt as a two-wave stencil in this evaluation
  // Shock-front switch (MeridianOptions::shock_switch), of the evaluation in
  // progress: per cell, 1 where the sensor (or the test list) marks the cell;
  // per radial and per conical face, 1 where the face took the two-wave flux
  // because of a marked cell.  All zero without the switch and in a quiet
  // pass.  Nothing of this is kept between evaluations.
  std::vector<std::uint8_t> shock_cell, swR, swT;
  // The marks of the first row of cells beyond an outer seam and of the first
  // column beyond an upper seam, which the piece's faces on those seams need.
  // They are formed here from the two rows or columns received, by the
  // operations of the piece that owns the cells.
  std::vector<std::uint8_t> shock_row, shock_column;
  // What the face solver reported per face (diagnostics; SampleOperator).
  std::vector<std::uint8_t> repR_branch, repR_reason, repR_deg, repT_branch, repT_reason, repT_deg;
  SolverOptions two_wave;                              // the registered two-wave face solver ("hll")

  Rates k0, k1;
  bool has_quiet = false;   // equilibrium-preserving mode
  QuietOperator kq;
  // Drift of the flux imbalance by the normalization of proposal section 11
  // (MeridianCounters::max_flux_drift; DECISIONS.md item 26).
  std::vector<double> edge_abs_Wb;     // per edge: sum over accepted steps of 0.5 dt (|V0| + |V1|) [Wb]
  std::vector<double> cell_sum0_Wb;    // per cell: signed flux sum of the start state [Wb]
  std::vector<double> cell_scale0_Wb;  // per cell: sum of |face flux| of the start state [Wb]
  MeridianSolution stageY, stageZ;
  // Candidate of the attempt in progress (between Attempt and Commit).
  Rates check;                 // only the minima are used
  MeridianStepFluxes last_step;

  // ---- index helpers ---------------------------------------------------------
  std::size_t pc(int i, int j) const { return (static_cast<std::size_t>(i + G) * (nt + 2 * G) + (j + G)) * nv; }
  std::size_t ru(int i_face, int j) const { return static_cast<std::size_t>(i_face) * (nt + 2 * G) + (j + G); }
  std::size_t cu(int i, int j_face) const { return static_cast<std::size_t>(i + G) * (nt + 1) + j_face; }
  bool sph() const { return win.spherical(); }
  bool axis_face(int j_face) const { return win.axis_face(j_face); }
  // A conical face that is a mirror wall (kind `reflect`).
  bool wall_face(int j_face) const {
    return (j_face == 0 && !seam_lower && opt.lower == MeridianBoundary::reflect) ||
           (j_face == nt && !seam_upper && opt.upper == MeridianBoundary::reflect);
  }

  MeridianPoint Point(double t, double x1, double x2) const {
    MeridianPoint p;
    p.time_s = t;
    p.x1 = x1;
    p.x2 = x2;
    if (sph()) {
      p.R_m = x1 * std::sin(x2);
      p.z_m = x1 * std::cos(x2);
    } else {
      p.R_m = 1.0;
      p.z_m = 0.0;
    }
    return p;
  }
  // Corner ring (i_f, j_f) of the physical mesh, with the exact sine and
  // cosine of the face so that R is exactly zero on the axis.
  MeridianPoint Corner(double t, int i_face, int j_face) const {
    MeridianPoint p;
    p.time_s = t;
    p.x1 = win.r_face_m()[i_face];
    p.x2 = win.theta_face_rad()[j_face];
    if (sph()) {
      p.R_m = p.x1 * win.sin_face(j_face);
      p.z_m = p.x1 * win.cos_face(j_face);
    } else {
      p.R_m = 1.0;
      p.z_m = 0.0;
    }
    return p;
  }
  // The face (i_face = 0 or nr, j) of a radial boundary, for InflowState.
  MeridianBoundaryFace BoundaryFace(double t, bool inner, int j, bool quiet_data) const {
    MeridianBoundaryFace f;
    f.time_s = t;
    f.inner = inner;
    f.x1 = win.r_face_m()[inner ? 0 : nr];
    f.x2_lo = win.theta_face_rad()[j];
    f.x2_hi = win.theta_face_rad()[j + 1];
    f.x2_centroid = tc[j + G];
    f.quiet = quiet_data;
    return f;
  }
  // Point state of the live or of the quiet data.
  Result<MeridianState> ProblemState(const MeridianPoint& at, bool quiet_data) const {
    return quiet_data ? problem->QuietState(at) : problem->State(at);
  }

  // An error of this piece with its place in the program with one piece.
  Error Stop(Loop loop, std::int64_t position, Error e) {
    outcome.loop = loop;
    outcome.position = position;
    return e;
  }
  // The index in the mesh of a cell, face or edge of the piece, for errors.
  std::int64_t at_cell(int i, int j) const { return static_cast<std::int64_t>(win.mesh_cell(i, j)); }
  std::int64_t at_radial_face(int i_face, int j) const { return static_cast<std::int64_t>(win.mesh_radial_face(i_face, j)); }
  std::int64_t at_conical_face(int i, int j_face) const { return static_cast<std::int64_t>(win.mesh_conical_face(i, j_face)); }
  std::int64_t at_edge(int i_face, int j_face) const { return static_cast<std::int64_t>(win.mesh_edge(i_face, j_face)); }

  // Derives the piece's sizes, sides and switches, builds its padded
  // coordinates and the potential moments, and sizes its work arrays.  The
  // driver has checked the options before it calls this
  // (MeridianSolver::Impl::Setup).
  Status Setup();
  void Allocate(Rates* k) const;
  // Sets what the piece does not compute itself to NaN (at the end of Setup).
  void MarkForeign();
  // The problem's fixed data: the reference mass flux of the owned faces;
  // then, with that of the seam received, its checks and the heating.
  Status ReferenceFlux();
  Status ProblemTables();
  // The initial (quiet_data = false) or the quiet state at the start time of
  // the run `start_s` [s]: the flux function at the owned corners; then, with
  // the corners of the seam received, the magnetic fluxes and the cell
  // integrals.
  Status CornerFlux(bool quiet_data, double start_s);
  Status BuildState(bool quiet_data, double start_s, MeridianSolution* out);
  Status CheckColumnData();
  Status Recover(const MeridianSolution& U, Rates* k);
  // Ghost cells on the physical sides of the mesh, in two passes (the former
  // FillGhostCells): the radial pass, then the angular pass over every
  // column, the radial ghost columns included.
  Status GhostCellFromProblem(double t, int i, int j, bool quiet_data);
  void CopyCell(int i, int j, int is, int js, bool flip_v, bool flip_b);
  Status GhostCellsRadial(double t, bool quiet_data);
  Status GhostCellsAngular(double t, bool quiet_data);
  void Slopes(Rates* k);
  void MarkShockCells(Rates* k);
  bool Marked(int i, int j) const;
  // What crosses the seams (src/meridian_transport.hpp): rows across a radial
  // seam, columns across an angular one.
  void SeamRuns(MeridianExchange what, MeridianSeam side, bool outgoing, std::vector<MeridianSeamRun>* runs) override;
  void SeamRows(MeridianExchange what, bool outer, bool outgoing, std::vector<MeridianSeamRun>* runs);
  void SeamColumns(MeridianExchange what, bool upper, bool outgoing, std::vector<MeridianSeamRun>* runs);
  // The spatial operator, in the five phases A to E of
  // PARALLELIZATION_PROPOSAL_v1.md, Section 4.4 (comment at Evaluate).
  // `quiet_pass` evaluates the quiet state with the quiet boundary data and
  // stores the result in `kq` instead of forming effective quantities.
  Status PhaseRecover(const MeridianSolution& U, Rates* k);                              // A
  void PhaseSlopesAndMarks(Rates* k, bool quiet_pass);                                   // B
  Status PhaseFaces(const MeridianSolution& U, double t, Rates* k, bool quiet_pass);     // C
  void EffectiveFluxes(Rates* k);                                                        // last part of C
  Status PhaseEdges(double t, Rates* k, bool quiet_pass);                                // D
  Status PhaseRates(const MeridianSolution& U, Rates* k, bool quiet_pass);               // E
  void Combine(const MeridianSolution& a, double dt, const Rates& k, MeridianSolution* out) const;
  // The parts of a step that touch only the piece's own arrays: the
  // candidate (U + Y + dt K1)/2, its validation, and its acceptance.
  void FormCandidate(double dt);
  Status CheckCandidate();
  void Accept(double dt, double time_after);
  // The drift of the flux imbalance: the measures of the start state, and
  // the largest drift now (comment at the definition).
  void StartDriftMeasure();
  double FluxDrift() const;
  // Fault control stale_cell_field (tests only): the fluxes of the start state.
  MeridianFluxes stale_fluxes;
  bool stale_ready = false;
  // Discrete kinetic and magnetic energy [J] of a cell and its field values.
  void CellField(const MeridianFluxes& f, int i, int j, double* br, double* bt, double* be) const {
    *br = win.cell_Br_T(i, j, f.flux_r[win.radial_face(i, j)], f.flux_r[win.radial_face(i + 1, j)]);
    *bt = win.cell_Btheta_T(i, j, f.flux_theta[win.conical_face(i, j)], f.flux_theta[win.conical_face(i, j + 1)]);
    *be = f.flux_phi[win.cell(i, j)] / win.lever_section_m3(i, j);
  }
};

}  // namespace

// ---------------------------------------------------------------------------
// 1b. The driver
// ---------------------------------------------------------------------------
// MeridianSolver::Impl holds what belongs to the run and not to a piece: the
// mesh, the options, the stepping (plan, attempt, commit), the ledgers and
// their accumulators, the counters, the boundary audit and the public calls.
// It runs the phases of an evaluation over its pieces and calls the transport
// between them (Evaluate).
//
// Several pieces (DECISIONS.md items 71 and 75).  The state that the pieces
// hold is the state of the solver in one piece, bit for bit, and so is
// everything the driver derives from it:
//   * the time step, the counters, the smallest and largest values (minima,
//     maxima and counts are exact);
//   * the failure that is reported (Settle);
//   * the inventories, which are summed over the cells in the storage order
//     of the mesh, whatever the pieces are (InventoryOf): a restart compares
//     them bit for bit;
//   * the boundary audit, whose entries are collected for the whole boundary;
//   * the arrays of the public calls (Gather), each value from its owner.
// The one exception is what the ledgers book in every step: the sum of the
// boundary fluxes, of the sources and of the correction is formed in each
// piece and then added in the order of the pieces (MergedRates).  Its last
// digits depend on the layout.  No ledger enters the state.
//
// Several processes (item 79).  With a group, process n holds piece n and
// nothing of the others; a process beyond the last piece holds none.  Every
// process has a driver, and all drivers run the same program.  They stay in
// step because each of their decisions rests on values that are the same
// everywhere:
//   * what the caller gives (compared in Create and at every call that steps);
//   * the agreements: the failure of an evaluation and the bound of the step
//     (MeridianPieceTransport::Agree);
//   * the partial sums, counts and extremes of all pieces, which every process
//     receives when a step is accepted (Commit).  Each then books the same
//     numbers in the same order, so the clock, the counters, the ledgers'
//     accumulators and the audit are the same everywhere;
//   * what the root found and tells the others (FromRoot): the sums over the
//     whole mesh, the answer of the stage hook, the checks of a restart.
// Arrays of the whole mesh exist on the root only.  A routine marked
// "collective" sends messages: every process must reach it.
struct MeridianSolver::Impl {
  Impl(MeridianMesh m, std::shared_ptr<const MeridianProblem> p, MeridianOptions o, MeridianLayout l, std::shared_ptr<ProcessGroup> g)
      : mesh(std::move(m)), problem(std::move(p)), opt(std::move(o)), layout(l), group(std::move(g)),
        number(group ? group->NextNumber() : 0), transport(group ? MakeMessageTransport(group) : MakeLocalTransport()) {}

  // `mesh` and `opt` are members of this object, which is created on the
  // heap and never moved, so the pointers of the pieces' windows and their
  // references to the options stay valid.
  MeridianMesh mesh;
  std::shared_ptr<const MeridianProblem> problem;
  MeridianOptions opt;
  MeridianLayout layout;
  // The processes that share this solver; null for a solver in one process.
  std::shared_ptr<ProcessGroup> group;
  // The number of this solver among those of the group, from 1, the same on
  // every process; 0 without a group.
  std::uint64_t number;
  // The pieces that live in this process, in the order of their numbers; made
  // by Setup.  Without a group: all of them.
  std::vector<std::unique_ptr<Piece>> pieces;
  // What crosses the seams between pieces (src/meridian_transport.hpp).
  std::unique_ptr<MeridianPieceTransport> transport;

  // The clock: time [s] and generation of the accepted state, which every
  // piece's state carries as well.
  double now_s = 0.0;
  std::uint64_t generation = 0;
  double Time() const { return now_s; }
  std::uint64_t Generation() const { return generation; }
  void SetClock(double time_s, std::uint64_t accepted) {
    now_s = time_s;
    generation = accepted;
    nothing.time_s = time_s;
    nothing.generation = accepted;
  }
  // The bound of the last evaluation for the whole mesh:
  // min over cells of 2V / sum(A alpha) [s].
  double dt_unit = 0.0;

  // Whether this process receives what is gathered.
  bool Root() const { return IsRoot(group.get()); }
  // The number of this process among those of a group; piece 0 is the root's.
  int Me() const { return group ? group->rank() : 0; }

  // Runs `work(piece)`, which returns a Status, on every piece of this process
  // that has not failed since the last agreement.  A piece that fails notes
  // the place of its failure (Piece::Stop).
  template <class Work>
  void Run(Work work) {
    for (auto& p : pieces)
      if (p->outcome.status.ok()) p->outcome.status = work(*p);
  }
  // The agreement: the outcome of everything since the last one, for the
  // whole mesh.  Of several failures it is the one that the solver in one
  // piece meets first.  Every piece starts afresh.  `bound` as in
  // MeridianPieceTransport::Agree.  Collective.
  Status Settle(double* bound = nullptr);
  // The outcome that the root found, on every process.  Collective.
  Status FromRoot(const Status& mine) const { return AMPS::MHD::FromRoot(group.get(), mine); }

  // ---- the whole mesh from its pieces ------------------------------------------
  // An array of the given shape in piece n: the first cell of the piece in the
  // mesh; its rows and columns; the first row and column that the piece owns (1
  // behind a seam that has faces or edges of this shape on it, otherwise 0);
  // and the columns of that array in the mesh.  Every process can form it for
  // every piece.
  struct Extent {
    int i0, j0;
    int first_row, rows, first_column, columns, mesh_columns;
    std::size_t stored() const { return static_cast<std::size_t>(rows) * static_cast<std::size_t>(columns); }
    std::size_t owned() const { return static_cast<std::size_t>(rows - first_row) * static_cast<std::size_t>(columns - first_column); }
  };
  Extent ExtentOf(int n, Shape s) const {
    const bool by_radial_face = s == Shape::radial_face || s == Shape::edge;    // one row more than the cells
    const bool by_conical_face = s == Shape::conical_face || s == Shape::edge;  // one column more
    const int a = layout.radial_part(n), b = layout.angular_part(n), more = by_conical_face ? 1 : 0;
    // The layout that does not cut knows no numbers of cells.
    const bool is_cut = layout.pieces() > 1;
    const int i0 = is_cut ? layout.radial_cut(a) : 0, i1 = is_cut ? layout.radial_cut(a + 1) : mesh.nr();
    const int j0 = is_cut ? layout.angular_cut(b) : 0, j1 = is_cut ? layout.angular_cut(b + 1) : mesh.ntheta();
    return {i0, j0,
            by_radial_face && a > 0 ? 1 : 0, i1 - i0 + (by_radial_face ? 1 : 0),
            by_conical_face && b > 0 ? 1 : 0, j1 - j0 + more,
            mesh.ntheta() + more};
  }
  // Offset of a value in an array stored by rows of `columns` values.
  static std::ptrdiff_t Offset(int row, int column, int columns) { return static_cast<std::ptrdiff_t>(row) * columns + column; }
  std::size_t Size(Shape s) const {
    return s == Shape::cell ? mesh.cells() : s == Shape::radial_face ? mesh.radial_faces() : s == Shape::conical_face ? mesh.conical_faces() : mesh.edges();
  }
  // Labels of the messages below; the transport uses others.
  enum Label : int { gLabel = 200, dLabel = 201 };

  // The array of the mesh from the array `get(piece)` of every piece, each
  // value taken from its owner.  An array that the pieces do not have is
  // empty.  Collective; on another process than the root the result is empty.
  template <class Get>
  auto Gather(Shape shape, Get get) const {
    using Array = std::decay_t<decltype(get(std::declval<const Piece&>()))>;
    using Value = typename Array::value_type;
    if (pieces.empty()) return Array();
    if (!Root()) {
      // The values that this piece owns, row after row.  Piece n is n's.
      const Array& mine = get(*pieces.front());
      if (!mine.empty()) {
        const Extent e = ExtentOf(Me(), shape);
        Array packed(e.owned());
        for (int i = e.first_row; i < e.rows; ++i)
          std::copy_n(mine.begin() + Offset(i, e.first_column, e.columns), e.columns - e.first_column,
                      packed.begin() + Offset(i - e.first_row, 0, e.columns - e.first_column));
        group->Swap({{0, gLabel, packed.data(), packed.size() * sizeof(Value), nullptr, 0}});
      }
      return Array();
    }
    Array out = get(*pieces.front());  // a copy: with one piece, the answer
    if (layout.pieces() == 1 || out.empty()) return out;
    out.assign(Size(shape), Value());
    for (const auto& p : pieces) {
      const auto& mine = get(*p);
      const Extent e = ExtentOf(p->number, shape);
      for (int i = e.first_row; i < e.rows; ++i)
        std::copy_n(mine.begin() + Offset(i, e.first_column, e.columns), e.columns - e.first_column,
                    out.begin() + Offset(i + e.i0, e.first_column + e.j0, e.mesh_columns));
    }
    if (!group) return out;
    std::vector<Array> theirs(static_cast<std::size_t>(layout.pieces()));
    std::vector<ProcessMessage> messages;
    for (int n = 1; n < layout.pieces(); ++n) {
      Array& packed = theirs[static_cast<std::size_t>(n)];
      packed.resize(ExtentOf(n, shape).owned());
      messages.push_back({n, gLabel, nullptr, 0, packed.data(), packed.size() * sizeof(Value)});
    }
    group->Swap(messages);
    for (int n = 1; n < layout.pieces(); ++n) {
      const Array& packed = theirs[static_cast<std::size_t>(n)];
      const Extent e = ExtentOf(n, shape);
      const int wide = e.columns - e.first_column;
      for (int i = e.first_row; i < e.rows; ++i)
        std::copy_n(packed.begin() + Offset(i - e.first_row, 0, wide), wide, out.begin() + Offset(i + e.i0, e.first_column + e.j0, e.mesh_columns));
    }
    return out;
  }
  // The part of an array of the mesh that piece n stores, its copies of the
  // faces and edges on its seams included.
  std::vector<double> Part(int n, Shape shape, const std::vector<double>& whole) const {
    const Extent e = ExtentOf(n, shape);
    std::vector<double> mine(e.stored());
    for (int i = 0; i < e.rows; ++i)
      std::copy_n(whole.begin() + Offset(i + e.i0, e.j0, e.mesh_columns), e.columns, mine.begin() + Offset(i, 0, e.columns));
    return mine;
  }
  // The way back: every piece's `put(piece)` becomes its part of the array
  // `whole`, which is read on the root only.  Collective.
  template <class Put>
  void Deal(Shape shape, const std::vector<double>& whole, Put put) {
    if (!Root()) {
      if (pieces.empty()) return;
      std::vector<double> mine(ExtentOf(Me(), shape).stored());
      group->Swap({{0, dLabel, nullptr, 0, mine.data(), mine.size() * sizeof(double)}});
      put(*pieces.front()) = std::move(mine);
      return;
    }
    for (auto& p : pieces) put(*p) = Part(p->number, shape, whole);
    if (!group) return;
    std::vector<std::vector<double>> theirs(static_cast<std::size_t>(layout.pieces()));
    std::vector<ProcessMessage> messages;
    for (int n = 1; n < layout.pieces(); ++n) {
      std::vector<double>& part = theirs[static_cast<std::size_t>(n)];
      part = Part(n, shape, whole);
      messages.push_back({n, dLabel, part.data(), part.size() * sizeof(double), nullptr, 0});
    }
    group->Swap(messages);
  }

  // A state of the whole mesh.  Collective; the arrays are on the root.
  MeridianSolution GatherSolution(const MeridianSolution Piece::*U) const;
  // The accepted state of the whole mesh, on the root: the piece's own object
  // when it is the mesh, otherwise a copy, which is formed when it is asked for
  // and kept until the state changes.  Collective.
  const MeridianSolution& Whole() const;
  // What this process holds of a state (header, solution() and
  // quiet_solution()).  No message.
  const MeridianSolution& Held(const MeridianSolution Piece::*U) const;
  mutable MeridianSolution whole_sol;
  mutable bool whole_fresh = false;
  MeridianSolution whole_quiet;      // of a mesh in several pieces within this process
  // What a process without a piece holds: empty arrays, and the clock.
  MeridianSolution nothing, nothing_quiet;
  std::vector<double> whole_heat_W;  // of a mesh in several pieces; on the root
  // The heating of all cells [W], and the sum of the absolute values.
  double heat_total_W = 0.0, heat_abs_W = 0.0;
  // The potential moments of the whole mesh, from the routine that the pieces
  // use (FormPotentialMoments).
  PotentialMoments potential;

  // The inventories of a state, over the whole mesh and over the fixed sector
  // (zero without one): the sum over the cells, and the sum with every cell by
  // absolute value, which is the inventory part of the ledger scale.
  struct Inventory {
    std::array<double, kQuantities> total{}, gross{}, sector_total{}, sector_gross{};
  };
  // Of the state `whole`, which is read on the root only.  Collective.
  Inventory InventoryOf(const MeridianSolution& whole) const;
  // The sum of the array `whole` of the mesh over the cells (i, j) with
  // j < j_end, in storage order; or the sum of the absolute values.
  CompensatedSum CellSum(const std::vector<double>& whole, int j_end, bool absolute = false) const;
  // Of the accepted state; kept until it changes.  Collective.
  const Inventory& Now() const;
  mutable Inventory now_sums;
  mutable bool now_fresh = false;
  // The accepted state is another one than before.
  void StateChanged() {
    whole_fresh = false;
    now_fresh = false;
  }

  // What the pieces contribute to the books of an accepted step.
  struct Extremes {
    double min_rho, min_p, min_fraction;  // of the accepted state
    double flux_imbalance, flux_drift;    // the largest of the piece's cells
  };
  struct StepShare {
    LedgerRates stage[2];
    // In the order of MeridianCounters: face solves, fallbacks, degenerate
    // limits, two-wave edges, shock cells, shock faces, slope reductions; of
    // both stages.
    std::array<std::uint64_t, 7> counts;
    Extremes extremes;
  };
  // One block per piece of the layout, in the order of their numbers.  The
  // blocks of this process's pieces are filled; after the call every process
  // has all of them.  Collective.
  template <class Block>
  void ShareBlocks(std::vector<Block>* blocks) const {
    static_assert(std::is_trivially_copyable<Block>::value, "a block is sent as bytes");
    if (group) group->ShareWithAll(blocks->data(), sizeof(Block), static_cast<int>(blocks->size()));
  }
  // The ledger terms of an evaluation (stage 0 or 1) for the whole mesh.
  static LedgerRates MergedRates(const std::vector<StepShare>& shares, int stage);
  // The transfers that the update consumed, for the whole boundary; `room` is
  // where they are put together from several pieces.
  const MeridianBoundaryAudit::Entries& AppliedEntries(const Rates Piece::*k, MeridianBoundaryAudit::Entries* room) const;
  // The part of piece n of one side of the mesh: whether the piece touches the
  // side, and its positions there (columns on the radial sides, rows on the
  // angular ones).
  struct SidePart {
    bool touches;
    int first, count;
  };
  SidePart SideOf(int n, int side) const;
  // Boundary entries of all pieces: in every set each process has filled those
  // of its piece, at their places in the mesh, and receives the others.
  // Collective.
  void ShareEntries(const std::vector<MeridianBoundaryAudit::Entries*>& sets) const;

  MeridianCounters counters;
  double start_s = 0.0;  // start time of the run (kept for the restart identity)
  std::array<double, kQuantities> initial_total{};
  std::array<double, kQuantities> initial_gross{};  // sum over the cells of |initial integral|
  std::array<double, kQuantities> quiet_total{};
  std::array<double, kQuantities> sector_initial_total{}, sector_initial_gross{};
  // Effective ledger (acc_eq is never added to: its line must stay zero).
  std::array<CompensatedSum, kQuantities> acc_boundary, acc_source, acc_eq;
  // Raw ledger.
  std::array<CompensatedSum, kQuantities> acc_raw_boundary, acc_raw_source, acc_corr;
  // Sector ledger, per-side totals, heating integral.
  std::array<CompensatedSum, kQuantities> acc_sec_boundary, acc_sec_source;
  std::array<std::array<CompensatedSum, kQuantities>, 4> acc_side_eff, acc_side_raw;
  CompensatedSum acc_heating;
  // True once a step has been accepted: the piece's `last_step` then holds
  // the fluxes of that step.
  bool last_step_valid = false;
  MeridianBoundaryAudit audit;
  MeridianBoundaryAudit::Entries applied_room[2];

  // Whether all processes were given the same arguments; the same answer on
  // each.  Collective.
  Status CompareArguments(double start_s) const;
  Status CompareTimes(const char* operation, double time_s) const;
  static Status CompareArms(const char* operation, const std::vector<MeridianSolver*>& arms, double time_s);
  // Checks the options against the mesh and the problem, then makes the
  // pieces.  The order of the checks is the order of the errors a caller sees.
  Status Setup();
  Status Initialize(double start_s);
  // One evaluation of the spatial operator on the state `U` of every piece at
  // the time t [s], with its results in `k` and in `dt_unit`: the phases of the
  // pieces, and the calls of the transport between them (comment at the
  // definition).
  Status Evaluate(const MeridianSolution Piece::*U, double t, Rates Piece::*k, bool quiet_pass = false);
  // One step in three parts, so that several solver objects can be advanced
  // in lockstep (v3 §2).  Plan evaluates the first stage on the accepted
  // state and returns the CFL bound.  Attempt tries exactly `dt`: it returns
  // Ok with *rejected = false when a complete candidate is ready, Ok with
  // *rejected = true (and the reason in *why) when the attempt must be
  // retried with a smaller step, and an error for a failure that no retry
  // cures.  Commit makes the candidate the accepted state and books the
  // ledgers; NoteRejection records a discarded attempt.
  Status Plan(double* dt_cfl);
  Status Attempt(double dt, int attempt, bool* rejected, Error* why);
  void Commit(double dt, double time_after);
  void NoteRejection(const Error& why);
  // One step of at most dt_max.  If the step is limited by dt_max and
  // `land_s` is finite, the accepted time is set to `land_s` exactly (declared
  // output and stop times are landed on without rounding drift, A4).
  Status StepOnce(double dt_max, double land_s);
  MeridianLedger MakeLedger(const std::array<double, kQuantities>& initial, const std::array<double, kQuantities>& initial_abs,
                            const std::array<double, kQuantities>& now, const std::array<double, kQuantities>& now_abs,
                            const std::array<CompensatedSum, kQuantities>& boundary,
                            const std::array<CompensatedSum, kQuantities>& source,
                            const std::array<CompensatedSum, kQuantities>* extra) const;
  // Whether a restart record belongs to this run and holds a state that can be
  // continued.  Reads the record; no message.
  Status CheckRecord(const MeridianRestart& snap) const;
  // Rebuilds the boundary transfers of one stage for the audit.
  Status AuditStage(int stage, const MeridianSolution Piece::*U, double t);
  // The view of one stage of one piece handed to the boundary audit.
  MeridianAuditStage AuditView(const Piece& p, const MeridianSolution& U, double t) const;
};

Status MeridianSolver::Impl::Settle(double* bound) {
  MeridianOutcome first;
  for (auto& p : pieces) {
    if (!p->outcome.status.ok() && (first.status.ok() || p->outcome.Before(first))) first = p->outcome;
    p->outcome = MeridianOutcome();
  }
  return transport->Agree(first, bound);
}

// Every process forms one number from all that it was given; the numbers must
// agree.  What two processes read differently from a deck or from a file is
// refused here instead of ending in processes that wait for each other.  The
// values of the problem's functions and of the stage hook are not compared.
Status MeridianSolver::Impl::CompareArguments(double start) const {
  if (!group) return Status::Ok();
  std::uint64_t mark = 14695981039346656037u;  // FNV-1a, by bytes
  const auto bytes = [&](const void* data, std::size_t count) {
    const unsigned char* b = static_cast<const unsigned char*>(data);
    for (std::size_t n = 0; n < count; ++n) mark = (mark ^ b[n]) * 1099511628211u;
  };
  const auto real = [&](double x) { bytes(&x, sizeof x); };
  const auto whole = [&](std::int64_t x) { bytes(&x, sizeof x); };
  const auto text = [&](const std::string& t) {
    whole(static_cast<std::int64_t>(t.size()));
    bytes(t.data(), t.size());
  };
  whole(mesh.spherical());
  for (const std::vector<double>* v : {&mesh.r_face_m(), &mesh.theta_face_rad()}) {
    whole(static_cast<std::int64_t>(v->size()));
    bytes(v->data(), v->size() * sizeof(double));
  }
  text(problem ? problem->Name() : std::string());
  text(problem ? problem->QuietName() : std::string());
  text(opt.face.solver ? opt.face.solver->Name() : std::string());
  for (double x : {opt.face.gamma, opt.face.mu0, opt.cfl, opt.gm_m3_s2, opt.shock_switch_threshold, start}) real(x);
  for (std::int64_t x : {static_cast<std::int64_t>(opt.order), static_cast<std::int64_t>(opt.max_halvings), static_cast<std::int64_t>(opt.inner),
                         static_cast<std::int64_t>(opt.outer), static_cast<std::int64_t>(opt.lower), static_cast<std::int64_t>(opt.upper),
                         static_cast<std::int64_t>(opt.tags), static_cast<std::int64_t>(opt.subtract_equilibrium), static_cast<std::int64_t>(opt.heating),
                         static_cast<std::int64_t>(opt.transport), static_cast<std::int64_t>(opt.quadrature_points),
                         static_cast<std::int64_t>(opt.sector_cells), static_cast<std::int64_t>(opt.audit_boundary),
                         static_cast<std::int64_t>(opt.record_step_fluxes), opt.force_two_wave_radial_face,
                         static_cast<std::int64_t>(opt.shock_switch), static_cast<std::int64_t>(opt.polar_source_at_face_centroid),
                         static_cast<std::int64_t>(opt.freeze_fluid), static_cast<std::int64_t>(opt.fault),
                         static_cast<std::int64_t>(static_cast<bool>(opt.stage_fault)), static_cast<std::int64_t>(layout.nr()),
                         static_cast<std::int64_t>(layout.ntheta()), static_cast<std::int64_t>(layout.pr()), static_cast<std::int64_t>(layout.ptheta())})
    whole(x);
  // No list and an empty list are two things: with a list the sensor is off.
  whole(opt.shock_switch_test_cells ? static_cast<std::int64_t>(opt.shock_switch_test_cells->size()) : -1);
  if (opt.shock_switch_test_cells)
    for (std::size_t c : *opt.shock_switch_test_cells) whole(static_cast<std::int64_t>(c));
  if (!SameOnAll(group.get(), mark))
    return Fail(Code::invalid_input, "Create", "the processes do not give the same mesh, problem, options, start time and layout");
  if (layout.pieces() > group->size())
    return Fail(Code::invalid_input, "Create",
                "the layout has " + std::to_string(layout.pieces()) + " pieces and the group " + std::to_string(group->size()) +
                    " processes: each piece needs a process");
  return Status::Ok();
}
Status MeridianSolver::Impl::CompareTimes(const char* operation, double time_s) const {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &time_s, sizeof bits);
  if (SameOnAll(group.get(), bits)) return Status::Ok();
  return Fail(Code::invalid_input, operation, "the processes do not give the same time");
}
// Of a lockstep call: which solvers, in which order, and the time.  Asked before
// anything that depends on the list, on the group of the first solver.
Status MeridianSolver::Impl::CompareArms(const char* operation, const std::vector<MeridianSolver*>& arms, double time_s) {
  ProcessGroup* const group = arms.front()->impl_->group.get();
  if (group == nullptr) return Status::Ok();
  std::uint64_t mark = 14695981039346656037u;  // FNV-1a, by numbers
  for (const MeridianSolver* a : arms) {
    const bool known = a && a->impl_ && a->impl_->group.get() == group;
    mark = (mark ^ (known ? a->impl_->number : 0)) * 1099511628211u;
  }
  mark = (mark ^ arms.size()) * 1099511628211u;
  if (!SameOnAll(group, mark)) return Fail(Code::invalid_input, operation, "the processes do not give the same solvers in the same order");
  return arms.front()->impl_->CompareTimes(operation, time_s);
}

// ---------------------------------------------------------------------------
// 2. Ghost geometry, potential moments, recovery, ghost cells, slopes
// ---------------------------------------------------------------------------
Status MeridianSolver::Impl::Setup() {
  // The sizes and switches that the checks read.  A piece derives its own
  // from its window in Piece::Setup.
  const int nr = mesh.nr(), nt = mesh.ntheta(), ntag = opt.tags;
  const bool gravity = opt.gm_m3_s2 > 0.0;
  const bool has_quiet = opt.subtract_equilibrium;
  const auto sph = [&]() { return mesh.spherical(); };
  const auto axis_face = [&](int j_face) { return mesh.axis_face(j_face); };
  const char* op = "Create";
  if (nr < 2 || nt < 2) return Fail(Code::invalid_input, op, "at least two cells are needed in each direction");
  if (!problem) return Fail(Code::invalid_input, op, "no problem supplied");
  if (!opt.face.solver) return Fail(Code::invalid_input, op, "no face solver selected");
  if (opt.order != 1 && opt.order != 2) return Fail(Code::invalid_input, op, "order must be 1 or 2");
  if (!(opt.cfl > 0.0 && opt.cfl <= 1.0)) return Fail(Code::invalid_input, op, "cfl must lie in (0, 1]");
  if (opt.max_halvings < 0 || opt.max_halvings > 30) return Fail(Code::invalid_input, op, "max_halvings must lie in 0..30");
  if (ntag < 0 || ntag > kMeridianMaxTags) return Fail(Code::invalid_input, op, "number of tags out of range");
  if (!(std::isfinite(opt.face.gamma) && opt.face.gamma > 1.0) || !(std::isfinite(opt.face.mu0) && opt.face.mu0 > 0.0))
    return Fail(Code::invalid_input, op, "gamma must be finite and exceed 1; mu0 finite and positive");
  if (!std::isfinite(opt.gm_m3_s2) || opt.gm_m3_s2 < 0.0) return Fail(Code::invalid_input, op, "GM must be finite and not negative");
  if (gravity && !sph()) return Fail(Code::unsupported, op, "point-mass gravity exists on the spherical mesh only");
  if (opt.quadrature_points != 3 && opt.quadrature_points != 5)
    return Fail(Code::invalid_input, op, "quadrature_points must be 3 or 5");
  if (opt.sector_cells < 0 || opt.sector_cells > nt) return Fail(Code::invalid_input, op, "sector_cells must lie in 0..ntheta");
  if (opt.force_two_wave_radial_face < -1 || opt.force_two_wave_radial_face >= static_cast<std::int64_t>(mesh.radial_faces()))
    return Fail(Code::invalid_input, op, "force_two_wave_radial_face is not a radial face of the mesh");
  // Shock-front switch (header, MeridianOptions::shock_switch).
  if (opt.shock_switch == MeridianShockSwitch::none) {
    // A NaN threshold is "other than zero" as well.
    if (!(opt.shock_switch_threshold == 0.0))
      return Fail(Code::invalid_input, op, "shock_switch_threshold is stated but shock_switch is none");
    if (opt.shock_switch_test_cells)
      return Fail(Code::invalid_input, op, "a test list of shock cells needs shock_switch = pressure_jump_1");
  } else if (opt.shock_switch == MeridianShockSwitch::pressure_jump_1) {
    if (!(std::isfinite(opt.shock_switch_threshold) && opt.shock_switch_threshold > 0.0))
      return Fail(Code::invalid_input, op, "shock_switch_threshold must be finite and positive");
    if (opt.face.solver->Name() == "hll")
      return Fail(Code::invalid_input, op,
                  "the shock-front switch replaces the face solver by the two-wave solver 'hll' at marked cells; with the "
                  "face solver 'hll' there is nothing to switch to");
    const auto not_rebuilt = [](MeridianBoundary b) {
      return b == MeridianBoundary::exterior || b == MeridianBoundary::copy || b == MeridianBoundary::periodic;
    };
    if (opt.audit_boundary && (not_rebuilt(opt.inner) || not_rebuilt(opt.outer) || not_rebuilt(opt.lower) || not_rebuilt(opt.upper)))
      return Fail(Code::unsupported, op,
                  "the boundary audit does not rebuild a boundary face that the shock-front switch may change (boundary "
                  "kinds exterior, copy and periodic)");
    if (opt.shock_switch_test_cells)
      for (std::size_t c : *opt.shock_switch_test_cells)
        if (c >= mesh.cells())
          return Fail(Code::invalid_input, op, "the test list of shock cells names an index that is not a cell of the mesh",
                      static_cast<std::int64_t>(c));
  } else {
    return Fail(Code::invalid_input, op, "unknown shock_switch");
  }
  // Boundary kinds must fit the mesh.
  const auto radial_kind = [](MeridianBoundary b) { return b != MeridianBoundary::axis && b != MeridianBoundary::reflect; };
  const auto angular_kind = [](MeridianBoundary b) { return b != MeridianBoundary::inflow && b != MeridianBoundary::outflow; };
  if (opt.inner == MeridianBoundary::axis || opt.outer == MeridianBoundary::axis)
    return Fail(Code::invalid_input, op, "a radial boundary cannot be an axis");
  if (!radial_kind(opt.inner) || !radial_kind(opt.outer))
    return Fail(Code::invalid_input, op, "a radial boundary cannot be a mirror wall (kind reflect)");
  if (!angular_kind(opt.lower) || !angular_kind(opt.upper))
    return Fail(Code::invalid_input, op, "the kinds inflow and outflow exist on radial boundaries only");
  const bool lower_on_axis = axis_face(0), upper_on_axis = axis_face(nt);
  if ((opt.lower == MeridianBoundary::axis) != lower_on_axis || (opt.upper == MeridianBoundary::axis) != upper_on_axis)
    return Fail(Code::invalid_input, op,
                "an angular boundary is of kind axis exactly when its face lies on the polar axis");
  const bool rper = opt.inner == MeridianBoundary::periodic || opt.outer == MeridianBoundary::periodic;
  const bool tper = opt.lower == MeridianBoundary::periodic || opt.upper == MeridianBoundary::periodic;
  if ((rper || tper) && sph()) return Fail(Code::invalid_input, op, "periodic boundaries exist on the slab only");
  if (rper && opt.inner != opt.outer) return Fail(Code::invalid_input, op, "periodic boundaries come in pairs");
  if (tper && opt.lower != opt.upper) return Fail(Code::invalid_input, op, "periodic boundaries come in pairs");
  // Design A, N11: "A problem that supplies no F_ref cannot run tags with
  // subtraction: the run is refused."
  const bool has_fref = problem->HasReferenceMassFlux();
  if (has_quiet && ntag > 0 && !has_fref)
    return Fail(Code::unsupported, op,
                "tags in the equilibrium-preserving mode need the problem's reference mass flux, and this problem has none");
  // The layout (amps_mhd/meridian_layout.hpp).
  if (layout.pieces() > 1) {
    if (layout.nr() != nr || layout.ntheta() != nt)
      return Fail(Code::invalid_input, op, "the layout was made for a mesh with other numbers of cells");
    // A periodic boundary joins the first and the last cell of a direction;
    // the pieces that hold them exchange nothing (PA-12 of the proposal).
    if (rper && layout.pr() > 1) return Fail(Code::unsupported, op, "a mesh with periodic radial boundaries cannot be cut in radius");
    if (tper && layout.ptheta() > 1) return Fail(Code::unsupported, op, "a mesh with periodic angular boundaries cannot be cut in angle");
  }

  // ---- the pieces ----------------------------------------------------------------
  potential = FormPotentialMoments(opt.gm_m3_s2, mesh.r_face_m().data(), nr);
  std::vector<MeridianSeamPiece*> parties;
  for (int n = 0; n < layout.pieces(); ++n) {
    MeridianWindow window = MeridianWindow::Whole(mesh);
    if (layout.pieces() > 1) {
      const Extent e = ExtentOf(n, Shape::cell);
      const auto made = MeridianWindow::Create(mesh, e.i0, e.rows, e.j0, e.columns);
      if (!made.ok()) return made.error();
      window = made.value();
    }
    if (group && n != group->rank()) continue;  // lives in another process
    pieces.push_back(std::make_unique<Piece>(window, problem, opt));
    pieces.back()->number = n;
    parties.push_back(pieces.back().get());
  }
  Run([](Piece& p) { return p.Setup(); });
  Status st = Settle();
  if (!st.ok()) return st;
  st = transport->Attach(layout, parties);
  if (!st.ok()) return st;
  Run([](Piece& p) { return p.ReferenceFlux(); });
  transport->Exchange(MeridianExchange::reference_flux);
  Run([](Piece& p) { return p.ProblemTables(); });
  st = Settle();
  if (!st.ok()) return st;
  if (opt.heating) {
    const std::vector<double> heat = Gather(Shape::cell, [](const Piece& p) -> const std::vector<double>& { return p.heatW; });
    double sums[2] = {0.0, 0.0};
    if (Root()) {
      const CompensatedSum total = CellSum(heat, nt);
      sums[0] = total.Value();
      sums[1] = total.AbsoluteScale();
    }
    if (group) group->Broadcast(0, sums, sizeof sums);
    heat_total_W = sums[0];
    heat_abs_W = sums[1];
    if (layout.pieces() > 1) whole_heat_W = heat;
  }
  return Status::Ok();
}

Status Piece::Setup() {
  nr = win.nr();
  nt = win.ntheta();
  ntag = opt.tags;
  nv = kFirstTag + ntag;
  columns = opt.transport == MeridianTransport::columns;
  gravity = opt.gm_m3_s2 > 0.0;
  has_quiet = opt.subtract_equilibrium;
  has_fref = problem->HasReferenceMassFlux();
  seam_inner = !win.touches_inner();
  seam_outer = !win.touches_outer();
  seam_lower = !win.touches_lower();
  seam_upper = !win.touches_upper();
  rf0 = seam_inner ? 1 : 0;
  cf0 = seam_lower ? 1 : 0;
  now = &k0;
  const char* op = "Create";
  // Periodic boundaries come in pairs, and never across a cut (checked by the
  // driver).
  const bool rper = opt.inner == MeridianBoundary::periodic || opt.outer == MeridianBoundary::periodic;
  const bool tper = opt.lower == MeridianBoundary::periodic || opt.upper == MeridianBoundary::periodic;
  {
    auto hll = FindFaceSolver("hll");
    if (!hll.ok()) return Stop(lSetup, 0, Fail(Code::invalid_input, op, "the two-wave face solver 'hll' is not registered"));
    two_wave = opt.face;
    two_wave.solver = hll.value();
  }

  // ---- padded radial coordinates ---------------------------------------------
  // Beyond a boundary of the mesh the coordinates are continued by a mirror
  // rule.  Beyond a seam they are the true ones of the neighbour's cells,
  // which the mesh holds.
  const double* r = win.r_face_m();
  rf.assign(nr + 1 + 2 * G, 0.0);
  for (int i = 0; i <= nr; ++i) rf[i + G] = r[i];
  for (int k = 1; k <= G; ++k) {
    if (rper) {
      rf[G - k] = r[0] - (r[nr] - r[nr - k]);
      rf[nr + G + k] = r[nr] + (r[k] - r[0]);
    } else if (sph()) {
      // Geometric mirror: always positive, and it continues a logarithmic mesh.
      rf[G - k] = r[0] * (r[0] / r[k]);
      rf[nr + G + k] = r[nr] * (r[nr] / r[nr - k]);
    } else {
      rf[G - k] = 2.0 * r[0] - r[k];
      rf[nr + G + k] = 2.0 * r[nr] - r[nr - k];
    }
    if (seam_inner) rf[G - k] = r[-k];
    if (seam_outer) rf[nr + G + k] = r[nr + k];
  }
  rc.assign(nr + 2 * G, 0.0);
  rcf.assign(nr + 2 * G, 0.0);
  for (int i = -G; i < nr + G; ++i) {
    if ((i >= 0 || seam_inner) && (i < nr || seam_outer)) {
      rc[i + G] = win.centroid_r_m(i);
      rcf[i + G] = win.conical_face_centroid_r_m(i);
      continue;
    }
    const double a = rf[i + G], b = rf[i + G + 1];
    if (sph()) {
      const double p2 = b + a, p3 = b * b + b * a + a * a, p4 = (b + a) * (b * b + a * a);
      rc[i + G] = 0.75 * p4 / p3;           // volume centroid <r>
      rcf[i + G] = 2.0 * p3 / (3.0 * p2);   // area centroid of the conical face
    } else {
      rc[i + G] = rcf[i + G] = 0.5 * (a + b);
    }
  }
  // ---- padded angular coordinates (the same two rules) -----------------------
  const double* th = win.theta_face_rad();
  const double tlen = th[nt] - th[0];
  tf.assign(nt + 1 + 2 * G, 0.0);
  tc.assign(nt + 2 * G, 0.0);
  for (int j = 0; j <= nt; ++j) tf[j + G] = th[j];
  for (int j = 0; j < nt; ++j) tc[j + G] = win.centroid_theta_rad(j);
  for (int k = 1; k <= G; ++k) {
    if (tper) {
      tf[G - k] = th[0] - (th[nt] - th[nt - k]);
      tf[nt + G + k] = th[nt] + (th[k] - th[0]);
      tc[G - k] = tc[nt + G - k] - tlen;
      tc[nt + G + k - 1] = tc[G + k - 1] + tlen;
    } else {
      // Mirror image about the boundary face (the reflection through the
      // axis for an axis boundary, through the wall for a mirror wall).
      tf[G - k] = 2.0 * th[0] - th[k];
      tf[nt + G + k] = 2.0 * th[nt] - th[nt - k];
      tc[G - k] = 2.0 * th[0] - tc[G + k - 1];
      tc[nt + G + k - 1] = 2.0 * th[nt] - tc[nt + G - k];
    }
    if (seam_lower) {
      tf[G - k] = th[-k];
      tc[G - k] = win.centroid_theta_rad(-k);
    }
    if (seam_upper) {
      tf[nt + G + k] = th[nt + k];
      tc[nt + G + k - 1] = win.centroid_theta_rad(nt + k - 1);
    }
  }

  // ---- potential moments -------------------------------------------------------
  // The same arrays are read by the initial data, the recovery and the face
  // fluxes.
  {
    PotentialMoments m = FormPotentialMoments(opt.gm_m3_s2, r, nr);
    phi_cell = std::move(m.cell);
    phi_rface = std::move(m.radial_face);
    phi_cface = std::move(m.conical_face);
    grav_cell = std::move(m.attraction);
  }

  // ---- the problem's tables (filled by ReferenceFlux and ProblemTables) ----------
  FrefR.assign(win.radial_faces(), 0.0);
  FrefT.assign(win.conical_faces(), 0.0);
  heatW.clear();
  if (opt.heating) heatW.assign(win.cells(), 0.0);
  psi.assign(win.edges(), 0.0);

  // ---- work arrays -------------------------------------------------------------
  const std::size_t ncp = static_cast<std::size_t>(nr + 2 * G) * (nt + 2 * G) * nv;
  W.assign(ncp, 0.0);
  Sr.assign(ncp, 0.0);
  St.assign(ncp, 0.0);
  for (int q = 0; q < 5; ++q) {
    IR[q].assign(win.radial_faces(), 0.0);
    IT[q].assign(win.conical_faces(), 0.0);
    IRe[q].assign(win.radial_faces(), 0.0);
    ITe[q].assign(win.conical_faces(), 0.0);
  }
  for (int q = 0; q < ntag; ++q) {
    IRtag[q].assign(win.radial_faces(), 0.0);
    ITtag[q].assign(win.conical_faces(), 0.0);
    tagRm[q].assign(win.radial_faces(), 0.0);
    tagRp[q].assign(win.radial_faces(), 0.0);
    tagTm[q].assign(win.conical_faces(), 0.0);
    tagTp[q].assign(win.conical_faces(), 0.0);
  }
  FbR.assign(win.radial_faces(), 0.0);
  FbT.assign(win.conical_faces(), 0.0);
  FbRe.assign(win.radial_faces(), 0.0);
  FbTe.assign(win.conical_faces(), 0.0);
  alphaR.assign(win.radial_faces(), 0.0);
  alphaT.assign(win.conical_faces(), 0.0);
  const std::size_t nru = static_cast<std::size_t>(nr + 1) * (nt + 2 * G), ncu = static_cast<std::size_t>(nr + 2 * G) * (nt + 1);
  for (std::vector<double>* v : {&uR_v, &uR_vh, &uR_b, &uR_dm, &uR_dp, &uR_hd}) v->assign(nru, 0.0);
  for (std::vector<double>* v : {&uR_am, &uR_ap, &uR_hm, &uR_hp}) v->assign(nru, 0.5);
  for (std::vector<double>* v : {&uT_v, &uT_vh, &uT_b, &uT_dm, &uT_dp, &uT_hd}) v->assign(ncu, 0.0);
  for (std::vector<double>* v : {&uT_am, &uT_ap, &uT_hm, &uT_hp}) v->assign(ncu, 0.5);
  uR_fb.assign(nru, 0);
  uT_fb.assign(ncu, 0);
  edge_hll.assign(win.edges(), 0);
  shock_cell.assign(win.cells(), 0);
  shock_row.assign(seam_outer ? static_cast<std::size_t>(nt) : 0, 0);
  shock_column.assign(seam_upper ? static_cast<std::size_t>(nr) : 0, 0);
  swR.assign(win.radial_faces(), 0);
  swT.assign(win.conical_faces(), 0);
  for (std::vector<std::uint8_t>* v : {&repR_branch, &repR_reason, &repR_deg}) v->assign(win.radial_faces(), 0);
  for (std::vector<std::uint8_t>* v : {&repT_branch, &repT_reason, &repT_deg}) v->assign(win.conical_faces(), 0);
  Allocate(&k0);
  Allocate(&k1);
  if (has_quiet) {
    for (int q = 0; q < 5; ++q) {
      kq.IR[q].assign(win.radial_faces(), 0.0);
      kq.IT[q].assign(win.conical_faces(), 0.0);
      kq.IRh[q].assign(win.radial_faces(), 0.0);
      kq.ITh[q].assign(win.conical_faces(), 0.0);
    }
    for (std::vector<double>* v : {&kq.FbR, &kq.FbRh}) v->assign(win.radial_faces(), 0.0);
    for (std::vector<double>* v : {&kq.FbT, &kq.FbTh}) v->assign(win.conical_faces(), 0.0);
    for (std::vector<double>* v : {&kq.emf, &kq.emf_h}) v->assign(win.edges(), 0.0);
    for (std::vector<double>* v : {&kq.src_r, &kq.src_t, &kq.raw_dmass}) v->assign(win.cells(), 0.0);
  }
  if (opt.record_step_fluxes) {
    for (std::vector<double>* v : {&last_step.mass_r, &last_step.reference_mass_r, &last_step.fluid_energy_r}) v->assign(win.radial_faces(), 0.0);
    for (std::vector<double>* v : {&last_step.mass_theta, &last_step.reference_mass_theta, &last_step.fluid_energy_theta})
      v->assign(win.conical_faces(), 0.0);
    last_step.heating_J.assign(win.cells(), 0.0);
  }
  MarkForeign();
  return Status::Ok();
}

// Everything that belongs to another piece is NaN from the start: what this
// piece receives before it reads it, and what it neither receives nor may
// read (for example the donor fractions of a face on the inner or the lower
// seam, whose tag flux the owner forms).  An exchange that is missing, and a
// use of a value that nobody provides, then spoil the result instead of
// passing unnoticed.
void Piece::MarkForeign() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto blank = [&](std::vector<double>& v, std::size_t first, std::size_t count) {
    if (!v.empty()) std::fill_n(v.begin() + static_cast<std::ptrdiff_t>(first), count, nan);
  };
  const std::size_t faces = static_cast<std::size_t>(nt), edges = faces + 1;
  if (seam_inner) {
    // The first row of radial faces and of edges is that of the seam.
    for (int q = 0; q < 5; ++q)
      for (std::vector<double>* v : {&IR[q], &IRe[q], &kq.IR[q], &kq.IRh[q]}) blank(*v, 0, faces);
    for (int q = 0; q < ntag; ++q)
      for (std::vector<double>* v : {&IRtag[q], &tagRm[q], &tagRp[q]}) blank(*v, 0, faces);
    for (std::vector<double>* v : {&FrefR, &FbR, &FbRe, &alphaR, &kq.FbR, &kq.FbRh}) blank(*v, 0, faces);
    for (std::vector<double>* v : {&uR_v, &uR_vh, &uR_b, &uR_am, &uR_ap, &uR_dm, &uR_dp, &uR_hm, &uR_hp, &uR_hd})
      blank(*v, 0, faces + 2 * G);
    for (std::vector<double>* v : {&psi, &kq.emf, &kq.emf_h, &k0.emf, &k1.emf, &k0.raw_emf, &k1.raw_emf}) blank(*v, 0, edges);
    for (Rates* k : {&k0, &k1})
      for (std::vector<double>* v : {&k->rec_mass_r, &k->rec_ref_r, &k->rec_e_r}) blank(*v, 0, faces);
  }
  // The two rows of cells and of conical faces beyond each seam.
  const std::size_t cells = G * (faces + 2 * G) * static_cast<std::size_t>(nv), conical = G * edges;
  const auto beyond = [&](int row) {
    for (std::vector<double>* v : {&W, &Sr, &St}) blank(*v, pc(row, -G), cells);
    for (std::vector<double>* v : {&uT_v, &uT_vh, &uT_b, &uT_am, &uT_ap, &uT_dm, &uT_dp, &uT_hm, &uT_hp, &uT_hd})
      blank(*v, cu(row, 0), conical);
  };
  if (seam_inner) beyond(-G);
  if (seam_outer) beyond(nr);
  if (seam_lower) {
    // The first column of conical faces and of edges is that of the seam.
    for (int i = 0; i < nr; ++i) {
      const std::size_t f = win.conical_face(i, 0);
      for (int q = 0; q < 5; ++q)
        for (std::vector<double>* v : {&IT[q], &ITe[q], &kq.IT[q], &kq.ITh[q]}) blank(*v, f, 1);
      for (int q = 0; q < ntag; ++q)
        for (std::vector<double>* v : {&ITtag[q], &tagTm[q], &tagTp[q]}) blank(*v, f, 1);
      for (std::vector<double>* v : {&FrefT, &FbT, &FbTe, &alphaT, &kq.FbT, &kq.FbTh}) blank(*v, f, 1);
      for (Rates* k : {&k0, &k1})
        for (std::vector<double>* v : {&k->rec_mass_t, &k->rec_ref_t, &k->rec_e_t}) blank(*v, f, 1);
    }
    for (int i = -G; i < nr + G; ++i)
      for (std::vector<double>* v : {&uT_v, &uT_vh, &uT_b, &uT_am, &uT_ap, &uT_dm, &uT_dp, &uT_hm, &uT_hp, &uT_hd}) blank(*v, cu(i, 0), 1);
    for (int i = 0; i <= nr; ++i)
      for (std::vector<double>* v : {&psi, &kq.emf, &kq.emf_h, &k0.emf, &k1.emf, &k0.raw_emf, &k1.raw_emf}) blank(*v, win.edge(i, 0), 1);
  }
  // The two columns of cells and of radial faces beyond each angular seam.
  const auto beside = [&](int column) {
    for (int i = -G; i < nr + G; ++i)
      for (std::vector<double>* v : {&W, &Sr, &St}) blank(*v, pc(i, column), G * static_cast<std::size_t>(nv));
    for (int i = 0; i <= nr; ++i)
      for (std::vector<double>* v : {&uR_v, &uR_vh, &uR_b, &uR_am, &uR_ap, &uR_dm, &uR_dp, &uR_hm, &uR_hp, &uR_hd}) blank(*v, ru(i, column), G);
  };
  if (seam_lower) beside(-G);
  if (seam_upper) beside(nt);
}

// The reference mass flux of the faces that the piece owns.
Status Piece::ReferenceFlux() {
  if (!has_fref) return Status::Ok();
  const char* op = "Create";
  const double* r = win.r_face_m();
  const double* th = win.theta_face_rad();
  for (int i = rf0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) {
      MeridianFaceBox box;
      box.radial = true;
      box.x1_lo = box.x1_hi = r[i];
      box.x2_lo = th[j];
      box.x2_hi = th[j + 1];
      const auto v = problem->ReferenceMassFluxKgS(box);
      const std::int64_t at = at_radial_face(i, j);
      if (!v.ok()) return Stop(lReferenceR, at, v.error());
      if (!std::isfinite(v.value())) return Stop(lReferenceR, at, Fail(Code::invalid_input, op, "non-finite reference mass flux", at));
      FrefR[win.radial_face(i, j)] = v.value();
    }
  for (int i = 0; i < nr; ++i)
    for (int j = cf0; j <= nt; ++j) {
      if (axis_face(j) || wall_face(j)) continue;  // no area, or no mass through a wall
      MeridianFaceBox box;
      box.radial = false;
      box.x1_lo = r[i];
      box.x1_hi = r[i + 1];
      box.x2_lo = box.x2_hi = th[j];
      const auto v = problem->ReferenceMassFluxKgS(box);
      const std::int64_t at = at_conical_face(i, j);
      if (!v.ok()) return Stop(lReferenceT, at, v.error());
      if (!std::isfinite(v.value())) return Stop(lReferenceT, at, Fail(Code::invalid_input, op, "non-finite reference mass flux", at));
      FrefT[win.conical_face(i, j)] = v.value();
    }
  return Status::Ok();
}

// The checks of the reference mass flux, and the heating of the cells.
Status Piece::ProblemTables() {
  const char* op = "Create";
  if (has_fref) {
    // Zero discrete divergence, bit for bit: the reference flux must not
    // change the mass of any cell (design A, N11, "F_ref is a reference face
    // mass flux with zero discrete divergence in every cell").
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        const double d = (FrefR[win.radial_face(i, j)] - FrefR[win.radial_face(i + 1, j)]) +
                         (FrefT[win.conical_face(i, j)] - FrefT[win.conical_face(i, j + 1)]);
        if (d != 0.0)
          return Stop(lReferenceSum, at_cell(i, j),
                      Fail(Code::invalid_input, op, "the reference mass flux has a nonzero discrete divergence in a cell", at_cell(i, j)));
      }
    if (columns)
      for (double x : FrefT)
        if (x != 0.0)
          return Stop(lReferenceColumns, 0, Fail(Code::invalid_input, op, "column mode admits no reference mass flux across conical faces"));
  }
  if (opt.heating) {
    const double* r = win.r_face_m();
    const double* th = win.theta_face_rad();
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        MeridianCellBox box;
        box.x1_lo = r[i];
        box.x1_hi = r[i + 1];
        box.x2_lo = th[j];
        box.x2_hi = th[j + 1];
        const auto v = problem->HeatingW(box);
        const std::int64_t at = at_cell(i, j);
        if (!v.ok()) return Stop(lHeating, at, v.error());
        if (!std::isfinite(v.value())) return Stop(lHeating, at, Fail(Code::invalid_input, op, "non-finite heating of a cell", at));
        heatW[win.cell(i, j)] = v.value();
      }
  }
  return Status::Ok();
}

// What crosses the seams, as places in the arrays of this piece.  Two kinds:
//   * the faces, or the edges, that lie on the seam: outward only, from the
//     piece that owns them (its outer or upper side) to the piece beyond (its
//     inner or lower side);
//   * the G rows or columns of cells and of edge data next to the seam, both
//     ways: the last G of the lower piece are the ghost ones before the first
//     of the upper piece, and the first G of the upper piece are the ghost
//     ones after the last of the lower one.
// A piece sends only what it owns or has received before (the two passes of an
// exchange, src/meridian_transport.hpp).
void Piece::SeamRuns(MeridianExchange what, MeridianSeam side, bool outgoing, std::vector<MeridianSeamRun>* runs) {
  switch (side) {
    case MeridianSeam::inner: return SeamRows(what, false, outgoing, runs);
    case MeridianSeam::outer: return SeamRows(what, true, outgoing, runs);
    case MeridianSeam::lower: return SeamColumns(what, false, outgoing, runs);
    case MeridianSeam::upper: return SeamColumns(what, true, outgoing, runs);
  }
}

// A radial seam.  The arrays are stored by radial rows, so every row is one
// run.  Behind a lower seam the first conical face and the first edge of a row
// belong to the piece there: this piece does not send them, and the piece
// beyond the seam gets them, where it needs them, over its own lower seam.
void Piece::SeamRows(MeridianExchange what, bool outer, bool outgoing, std::vector<MeridianSeamRun>* runs) {
  const auto add = [&](auto& v, std::size_t first, std::size_t count) {
    runs->push_back({reinterpret_cast<unsigned char*>(v.data() + first), count * sizeof(v[0])});
  };
  // Outward data leave through the outer side and arrive at the inner one.
  const bool outward = outer == outgoing;
  const int seam = outer ? nr : 0;                                              // the row on the seam
  const int rows = outgoing ? (outer ? nr - G : 0) : (outer ? nr : -G);         // the first of the G rows
  const std::size_t nf = static_cast<std::size_t>(nt);                          // radial faces of a row
  const std::size_t ne = static_cast<std::size_t>(nt + 1 - cf0);                // its conical faces and edges, from cf0 on
  switch (what) {
    case MeridianExchange::flux_function:
      if (outward) add(psi, win.edge(seam, cf0), ne);
      break;
    case MeridianExchange::reference_flux:
      if (outward) add(FrefR, win.radial_face(seam, 0), nf);
      break;
    case MeridianExchange::cells_radial:
      for (int k = 0; k < G; ++k) add(W, pc(rows + k, 0), nf * static_cast<std::size_t>(nv));
      break;
    case MeridianExchange::cells_angular:
      break;
    case MeridianExchange::quiet_faces:
    case MeridianExchange::faces:
      if (outward) {
        // The raw fluxes serve the raw ledger and the stored operator of the
        // quiet state; the effective ones and the bounding speed the update.
        const std::size_t f = win.radial_face(seam, 0);
        for (int q = 0; q < 5; ++q) add(IR[q], f, nf);
        add(FbR, f, nf);
        if (what == MeridianExchange::faces) {
          for (int q = 0; q < 5; ++q) add(IRe[q], f, nf);
          add(FbRe, f, nf);
          for (int q = 0; q < ntag; ++q) add(IRtag[q], f, nf);
          add(alphaR, f, nf);
        }
      }
      // The edge data of the conical faces next to the seam.
      for (int k = 0; k < G; ++k) {
        const std::size_t u = cu(rows + k, cf0);
        for (std::vector<double>* v : {&uT_v, &uT_vh, &uT_b, &uT_am, &uT_ap, &uT_dm, &uT_dp, &uT_hm, &uT_hp, &uT_hd}) add(*v, u, ne);
        add(uT_fb, u, ne);
      }
      break;
    case MeridianExchange::voltages:
      if (outward) {
        add(now->emf, win.edge(seam, cf0), ne);
        if (has_quiet) add(now->raw_emf, win.edge(seam, cf0), ne);
      }
      break;
  }
}

// An angular seam.  A column has one value (of cells and of edge data: G
// neighbouring ones) in every radial row, and each is a run.  The columns of
// edges run over all rows, that of an inner seam included: its values came
// with the first pass of the same exchange, and the one on the angular seam is
// the corner that the piece beyond needs.  The columns of cells run over the
// ghost rows as well, for the corners of the ghost layers.  The edge data are
// those of the radial faces that the piece owns; the piece beyond an angular
// seam owns the same rows.
void Piece::SeamColumns(MeridianExchange what, bool upper, bool outgoing, std::vector<MeridianSeamRun>* runs) {
  const auto add = [&](auto& v, std::size_t first, std::size_t count) {
    runs->push_back({reinterpret_cast<unsigned char*>(v.data() + first), count * sizeof(v[0])});
  };
  // Outward data leave through the upper side and arrive at the lower one.
  const bool outward = upper == outgoing;
  const int seam = upper ? nt : 0;                                              // the column on the seam
  const int columns_from = outgoing ? (upper ? nt - G : 0) : (upper ? nt : -G);  // the first of the G columns
  const auto on_faces = [&](std::vector<double>& v) {
    for (int i = 0; i < nr; ++i) add(v, win.conical_face(i, seam), 1);
  };
  const auto on_edges = [&](std::vector<double>& v) {
    for (int i = 0; i <= nr; ++i) add(v, win.edge(i, seam), 1);
  };
  switch (what) {
    case MeridianExchange::flux_function:
      if (outward) on_edges(psi);
      break;
    case MeridianExchange::reference_flux:
      if (outward) on_faces(FrefT);
      break;
    case MeridianExchange::cells_radial:
      break;
    case MeridianExchange::cells_angular:
      for (int i = -G; i < nr + G; ++i) add(W, pc(i, columns_from), static_cast<std::size_t>(G) * nv);
      break;
    case MeridianExchange::quiet_faces:
    case MeridianExchange::faces:
      if (outward) {
        // The same values as on a radial seam (SeamRows).
        for (int q = 0; q < 5; ++q) on_faces(IT[q]);
        on_faces(FbT);
        if (what == MeridianExchange::faces) {
          for (int q = 0; q < 5; ++q) on_faces(ITe[q]);
          on_faces(FbTe);
          for (int q = 0; q < ntag; ++q) on_faces(ITtag[q]);
          on_faces(alphaT);
        }
      }
      // The edge data of the radial faces next to the seam.
      for (int i = rf0; i <= nr; ++i) {
        const std::size_t u = ru(i, columns_from);
        for (std::vector<double>* v : {&uR_v, &uR_vh, &uR_b, &uR_am, &uR_ap, &uR_dm, &uR_dp, &uR_hm, &uR_hp, &uR_hd}) add(*v, u, G);
        add(uR_fb, u, G);
      }
      break;
    case MeridianExchange::voltages:
      if (outward) {
        on_edges(now->emf);
        if (has_quiet) on_edges(now->raw_emf);
      }
      break;
  }
}

void Piece::Allocate(Rates* k) const {
  for (std::vector<double>* v : {&k->dmass, &k->dpr, &k->dpt, &k->dlz, &k->de, &k->dfphi}) v->assign(win.cells(), 0.0);
  for (int q = 0; q < ntag; ++q) k->dtag[q].assign(win.cells(), 0.0);
  k->emf.assign(win.edges(), 0.0);
  k->dfr.assign(win.radial_faces(), 0.0);
  k->dft.assign(win.conical_faces(), 0.0);
  if (has_quiet) {
    for (std::vector<double>* v : {&k->raw_dmass, &k->raw_dpr, &k->raw_dpt, &k->raw_dlz, &k->raw_de, &k->raw_dfphi}) v->assign(win.cells(), 0.0);
    k->raw_emf.assign(win.edges(), 0.0);
  }
  if (opt.record_step_fluxes) {
    for (std::vector<double>* v : {&k->rec_mass_r, &k->rec_ref_r, &k->rec_e_r}) v->assign(win.radial_faces(), 0.0);
    for (std::vector<double>* v : {&k->rec_mass_t, &k->rec_ref_t, &k->rec_e_t}) v->assign(win.conical_faces(), 0.0);
  }
  if (opt.audit_boundary)
    for (int q = 0; q < kQuantities; ++q) {
      k->applied[sInner][q].assign(nt, 0.0);
      k->applied[sOuter][q].assign(nt, 0.0);
      k->applied[sLower][q].assign(nr, 0.0);
      k->applied[sUpper][q].assign(nr, 0.0);
    }
}

// Cell primitives of the physical cells from the stored integrals (header,
// step 1).  No floor: a non-positive density or pressure is an error that
// rejects the stage.  With gravity the stored energy is the combined energy
// and the fluid energy is  stored - M Phi_cell  (the one potential moment of
// the cell, the same number the initial data added).
Status Piece::Recover(const MeridianSolution& U, Rates* k) {
  const double gm1 = opt.face.gamma - 1.0, mu0 = opt.face.mu0;
  double min_rho = std::numeric_limits<double>::infinity(), min_p = min_rho, min_frac = min_rho;
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = win.cell(i, j);
      const double M = U.mass[c], V = win.volume_m3(i, j);
      if (!(M > 0.0) || !std::isfinite(M))
        return Stop(lRecover, at_cell(i, j), Fail(Code::nonphysical, "Recover", "non-positive or non-finite cell mass", at_cell(i, j)));
      const double R2 = win.mean_lever_arm2_m2(i, j);
      double br, bt, be;
      CellField(U.fluxes, i, j, &br, &bt, &be);
      if (opt.fault == MeridianFault::stale_cell_field && stale_ready) {
        // Fault control (tests only): a poloidal cell field that is not the
        // one of the current staggered fluxes.
        double unused;
        CellField(stale_fluxes, i, j, &br, &bt, &unused);
      }
      const double ke = (U.pr[c] * U.pr[c] + U.ptheta[c] * U.ptheta[c]) / (2.0 * M) + U.lz[c] * U.lz[c] / (2.0 * M * R2);
      const double me = V * (br * br + bt * bt + be * be * R2) / (2.0 * mu0);
      // Fluid energy (gas + kinetic + magnetic) of the cell.
      const double efl = gravity ? U.etot[c] - M * phi_cell[i] : U.etot[c];
      const double eint = efl - ke - me;
      const double p = gm1 * eint / V;
      if (!(p > 0.0) || !std::isfinite(p))
        return Stop(lRecover, at_cell(i, j),
                    Fail(Code::nonphysical, "Recover", "non-positive thermal pressure from energy recovery", at_cell(i, j)));
      double* w = &W[pc(i, j)];
      w[kRho] = M / V;
      w[kVr] = U.pr[c] / M;
      w[kVt] = U.ptheta[c] / M;
      w[kOm] = U.lz[c] / (M * R2);
      w[kP] = p;
      w[kBr] = br;
      w[kBt] = bt;
      w[kBe] = be;
      for (int q = 0; q < ntag; ++q) {
        const double f = U.tag_mass[q][c] / M;
        if (!std::isfinite(f)) return Stop(lRecover, at_cell(i, j), Fail(Code::nonphysical, "Recover", "non-finite tag fraction", at_cell(i, j)));
        w[kFirstTag + q] = f;
      }
      min_rho = std::min(min_rho, w[kRho]);
      min_p = std::min(min_p, p);
      if (efl > 0.0) min_frac = std::min(min_frac, eint / efl);
    }
  if (k) {
    k->min_rho = min_rho;
    k->min_p = min_p;
    k->min_frac = min_frac;
  }
  return Status::Ok();
}

// Two layers of ghost cells on the physical sides of the piece.  Radial ghosts
// first (physical rows), then the angular ghosts of every radial row including
// the radial ghost rows, so that the corners follow the angular rule.
// `quiet_data` selects the problem's quiet state for the kinds that take
// their ghost cells from the problem.
//
// The two passes are two routines because they are the two passes of the
// cell exchange X1 of PARALLELIZATION_PROPOSAL_v1.md, Section 4.4: on a mesh
// in several pieces the rows received from a radial neighbour must be in
// place before the angular pass copies them into the corners.  On one piece
// GhostCellsRadial followed by GhostCellsAngular is the former
// FillGhostCells, statement for statement.
//
// The ghost cell (i, j) from the problem's state at the cell's centroid.
// The operation named in the error stays "FillGhostCells": the text of an
// error is part of the restart record's history of rejections.
Status Piece::GhostCellFromProblem(double t, int i, int j, bool quiet_data) {
  const MeridianPoint at = Point(t, rc[i + G], tc[j + G]);
  const auto s = ProblemState(at, quiet_data);
  if (!s.ok()) return s.error();
  const MeridianState& q = s.value();
  if (!(q.rho > 0.0 && q.p > 0.0) || !std::isfinite(q.rho) || !std::isfinite(q.p) || !Finite(q.v) || !Finite(q.B))
    return Fail(Code::invalid_input, "FillGhostCells", "the exterior state is not admissible");
  double* w = &W[pc(i, j)];
  w[kRho] = q.rho;
  w[kVr] = q.v.x;
  w[kVt] = q.v.y;
  w[kOm] = q.v.z / at.R_m;
  w[kP] = q.p;
  w[kBr] = q.B.x;
  w[kBt] = q.B.y;
  w[kBe] = q.B.z / at.R_m;
  for (int n = 0; n < ntag; ++n) w[kFirstTag + n] = q.fraction[n];
  return Status::Ok();
}

// Copies a cell; `flip_v` and `flip_b` reverse the polar velocity and the
// polar field (the odd components of a reflection through the axis or
// through a mirror wall).
void Piece::CopyCell(int i, int j, int is, int js, bool flip_v, bool flip_b) {
  const double* s = &W[pc(is, js)];
  double* w = &W[pc(i, j)];
  for (int n = 0; n < nv; ++n) w[n] = s[n];
  if (flip_v) w[kVt] = -w[kVt];
  if (flip_b) w[kBt] = -w[kBt];
}

// Radial pass: the two ghost layers beyond the inner and the outer boundary,
// for the physical columns.  Beyond a seam the layers come from the piece
// there (MeridianExchange::cells_radial), and nothing is done here.
Status Piece::GhostCellsRadial(double t, bool quiet_data) {
  const auto from_problem = [](MeridianBoundary b) { return b == MeridianBoundary::exterior || b == MeridianBoundary::inflow; };
  const auto zero_gradient = [](MeridianBoundary b) { return b == MeridianBoundary::copy || b == MeridianBoundary::outflow; };
  for (int k = 1; k <= G; ++k)
    for (int j = 0; j < nt; ++j) {
      // Position of this pair of ghost cells in the loop over the whole mesh.
      const std::int64_t at = 2 * (static_cast<std::int64_t>(k - 1) * win.mesh().ntheta() + (j + win.j0()));
      // inner
      if (seam_inner) {
        // received
      } else if (from_problem(opt.inner)) {
        const Status st = GhostCellFromProblem(t, -k, j, quiet_data);
        if (!st.ok()) return Stop(lGhostR, at, st.error());
      } else if (zero_gradient(opt.inner)) {
        CopyCell(-k, j, 0, j, false, false);
      } else {
        CopyCell(-k, j, nr - k, j, false, false);  // periodic
      }
      // outer
      if (seam_outer) {
        // received
      } else if (from_problem(opt.outer)) {
        const Status st = GhostCellFromProblem(t, nr + k - 1, j, quiet_data);
        if (!st.ok()) return Stop(lGhostR, at + 1, st.error());
      } else if (zero_gradient(opt.outer)) {
        CopyCell(nr + k - 1, j, nr - 1, j, false, false);
      } else {
        CopyCell(nr + k - 1, j, k - 1, j, false, false);
      }
    }
  return Status::Ok();
}

// Angular pass: the two ghost layers beyond the lower and the upper boundary,
// for every radial row, the ghost rows included.  The ghost rows beyond a
// radial seam are completed here by the same rule as in the piece that owns
// them, from the same values.  Beyond an angular seam the layers come from the
// piece there (MeridianExchange::cells_angular), and nothing is done here.
Status Piece::GhostCellsAngular(double t, bool quiet_data) {
  // Fault control equator_parity (tests only): the mirror wall keeps the sign
  // of v_theta.
  const bool wall_flip_v = opt.fault != MeridianFault::equator_parity;
  for (int k = 1; k <= G; ++k)
    for (int i = -G; i < nr + G; ++i) {
      // Position in the loop over the whole mesh and its ghost rows.
      const std::int64_t at = 2 * (static_cast<std::int64_t>(k - 1) * (win.mesh().nr() + 2 * G) + (i + win.i0() + G));
      if (!seam_lower) {
        switch (opt.lower) {
          case MeridianBoundary::axis: CopyCell(i, -k, i, k - 1, true, true); break;
          case MeridianBoundary::reflect: CopyCell(i, -k, i, k - 1, wall_flip_v, true); break;
          case MeridianBoundary::copy: CopyCell(i, -k, i, 0, false, false); break;
          case MeridianBoundary::periodic: CopyCell(i, -k, i, nt - k, false, false); break;
          case MeridianBoundary::exterior: {
            const Status st = GhostCellFromProblem(t, i, -k, quiet_data);
            if (!st.ok()) return Stop(lGhostT, at, st.error());
            break;
          }
          case MeridianBoundary::inflow:
          case MeridianBoundary::outflow: break;  // refused by Setup
        }
      }
      if (!seam_upper) {
        switch (opt.upper) {
          case MeridianBoundary::axis: CopyCell(i, nt + k - 1, i, nt - k, true, true); break;
          case MeridianBoundary::reflect: CopyCell(i, nt + k - 1, i, nt - k, wall_flip_v, true); break;
          case MeridianBoundary::copy: CopyCell(i, nt + k - 1, i, nt - 1, false, false); break;
          case MeridianBoundary::periodic: CopyCell(i, nt + k - 1, i, k - 1, false, false); break;
          case MeridianBoundary::exterior: {
            const Status st = GhostCellFromProblem(t, i, nt + k - 1, quiet_data);
            if (!st.ok()) return Stop(lGhostT, at + 1, st.error());
            break;
          }
          case MeridianBoundary::inflow:
          case MeridianBoundary::outflow: break;  // refused by Setup
        }
      }
    }
  return Status::Ok();
}

// Limited slopes in r and theta for the piece's cells and one ghost layer.  At
// a seam the ghost layer holds the neighbour's first cells, and their slopes
// are the neighbour's own: the same operations on the same numbers.  (The four
// corner cells of the layer have no use: no face of the piece touches them.)
// A cell whose reconstructed density or pressure is not positive at one of
// its four face points keeps its mean (slopes dropped, counted): §7,
// "reduce the slope toward its valid cell average and record the reduction".
// In column mode no angular slope exists: a column must not see its
// neighbours (v3 §2).
void Piece::Slopes(Rates* k) {
  if (opt.order == 1) {
    std::fill(Sr.begin(), Sr.end(), 0.0);
    std::fill(St.begin(), St.end(), 0.0);
    return;
  }
  for (int i = -1; i <= nr; ++i)
    for (int j = -1; j <= nt; ++j) {
      const double* w0 = &W[pc(i, j)];
      const double* wrm = &W[pc(i - 1, j)];
      const double* wrp = &W[pc(i + 1, j)];
      const double* wtm = &W[pc(i, j - 1)];
      const double* wtp = &W[pc(i, j + 1)];
      double* sr = &Sr[pc(i, j)];
      double* st = &St[pc(i, j)];
      const double xm = rc[i - 1 + G], x0 = rc[i + G], xp = rc[i + 1 + G], xfm = rf[i + G], xfp = rf[i + 1 + G];
      const double ym = tc[j - 1 + G], y0 = tc[j + G], yp = tc[j + 1 + G], yfm = tf[j + G], yfp = tf[j + 1 + G];
      for (int n = 0; n < nv; ++n) {
        sr[n] = LimitedSlope(wrm[n], w0[n], wrp[n], xm, x0, xp, xfm, xfp);
        st[n] = columns ? 0.0 : LimitedSlope(wtm[n], w0[n], wtp[n], ym, y0, yp, yfm, yfp);
      }
      // Face points: the two radial faces at the cell's theta centroid and
      // the two conical faces at their own radial centroid.
      const double dxc = rcf[i + G] - x0;
      bool ok = true;
      for (int n : {static_cast<int>(kRho), static_cast<int>(kP)}) {
        const double a = w0[n] + sr[n] * (xfm - x0), b = w0[n] + sr[n] * (xfp - x0);
        const double c = w0[n] + sr[n] * dxc + st[n] * (yfm - y0), d = w0[n] + sr[n] * dxc + st[n] * (yfp - y0);
        if (!(a > 0.0 && b > 0.0 && c > 0.0 && d > 0.0)) ok = false;
      }
      if (!ok) {
        for (int n = 0; n < nv; ++n) sr[n] = st[n] = 0.0;
        if (k && i >= 0 && i < nr && j >= 0 && j < nt) ++k->slope_reductions;
      }
    }
}

// ---------------------------------------------------------------------------
// 2a. The sensor of the shock-front switch (MeridianOptions::shock_switch;
//     DECISIONS.md item 35)
// ---------------------------------------------------------------------------
// Marks in `shock_cell` the cells of a strong shock, from the primitives W of
// the evaluation in progress.  W must hold the recovered physical cells and
// the ghost cells of this evaluation (Recover, GhostCellsRadial,
// GhostCellsAngular): the stencil reaches one cell beyond every boundary.
//
// The criterion is equation (B1) of Mignone et al. (2012, ApJS 198, 7,
// Appendix B).  A cell (i, j) is marked when both hold:
//   sigma = |p(i+1,j) - p(i-1,j)| / min(p(i+1,j), p(i-1,j))
//         + |p(i,j+1) - p(i,j-1)| / min(p(i,j+1), p(i,j-1))  >  threshold
//   div v < 0.
// p is the gas pressure [Pa]; sigma is dimensionless.  The differences are
// those of the two neighbours, not halved (DECISIONS.md item 35, reading of
// the paper's "standard central difference operator").  Every pressure in W
// is finite and positive, so the denominators are positive and sigma is
// finite.  Both comparisons are strict.
//
// The divergence [1/s] is the surface sum of the face-normal velocity over
// the four faces of the cell, divided by the cell volume; the velocity on a
// face is the mean of the two cells that share it.  It is formed with the
// operations of the archive array `div_v` (meridian_series.cpp), in the same
// order, with ghost cells where that formula uses the cell's own value.
//
// Column mode (v3 section 2) has no polar transport: the polar term of sigma
// and the two conical faces of the divergence are left out, so that data
// which do not depend on theta mark the same cells in both modes.
//
// With the test list (MeridianOptions::shock_switch_test_cells) the listed
// cells are marked instead and the sensor is not evaluated.
//
// Nothing is kept between calls: the marks of a stage belong to that stage.
//
// Beyond an outer seam the first row of the neighbour's cells is marked as
// well (`shock_row`), and beyond an upper seam the first column
// (`shock_column`), because the piece solves the faces on those seams.  The
// stencil there reaches the second row or column received, and at the end of
// the row or column a ghost cell in the corner.  The cell beyond both seams is
// not marked: no face of the piece touches it.
void Piece::MarkShockCells(Rates* k) {
  std::fill(shock_cell.begin(), shock_cell.end(), static_cast<std::uint8_t>(0));
  std::fill(shock_row.begin(), shock_row.end(), static_cast<std::uint8_t>(0));
  std::fill(shock_column.begin(), shock_column.end(), static_cast<std::uint8_t>(0));
  const int rows = seam_outer ? nr + 1 : nr;
  // The cells of the row i that get a mark.
  const auto width_of = [&](int i) { return seam_upper && i < nr ? nt + 1 : nt; };
  const auto mark = [&](int i, int j) {
    (i == nr ? shock_row[static_cast<std::size_t>(j)] : j == nt ? shock_column[static_cast<std::size_t>(i)] : shock_cell[win.cell(i, j)]) = 1;
  };
  if (opt.shock_switch_test_cells) {
    // Indices of the mesh, checked in MeridianSolver::Impl::Setup.
    const std::size_t width = static_cast<std::size_t>(win.mesh().ntheta());
    for (std::size_t c : *opt.shock_switch_test_cells) {
      const int i = static_cast<int>(c / width) - win.i0(), j = static_cast<int>(c % width) - win.j0();
      if (i >= 0 && i < rows && j >= 0 && j < width_of(i)) mark(i, j);
    }
  } else {
    const double threshold = opt.shock_switch_threshold;
    for (int i = 0; i < rows; ++i)
      for (int j = 0, width_i = width_of(i); j < width_i; ++j) {
        const double* w = &W[pc(i, j)];
        const double* wrm = &W[pc(i - 1, j)];  // radial neighbours (ghost cells beyond the boundary)
        const double* wrp = &W[pc(i + 1, j)];
        double sigma = std::fabs(wrp[kP] - wrm[kP]) / std::min(wrp[kP], wrm[kP]);
        const double vr_in = 0.5 * (wrm[kVr] + w[kVr]);
        const double vr_out = 0.5 * (w[kVr] + wrp[kVr]);
        double outflow;  // surface sum of the face-normal velocity, m^3/s
        if (columns) {
          outflow = win.area_r_m2(i + 1, j) * vr_out - win.area_r_m2(i, j) * vr_in;
        } else {
          const double* wtm = &W[pc(i, j - 1)];  // polar neighbours
          const double* wtp = &W[pc(i, j + 1)];
          sigma += std::fabs(wtp[kP] - wtm[kP]) / std::min(wtp[kP], wtm[kP]);
          const double vt_low = 0.5 * (wtm[kVt] + w[kVt]);
          const double vt_high = 0.5 * (w[kVt] + wtp[kVt]);
          outflow = win.area_r_m2(i + 1, j) * vr_out - win.area_r_m2(i, j) * vr_in + win.area_theta_m2(i, j + 1) * vt_high -
                    win.area_theta_m2(i, j) * vt_low;
        }
        if (sigma > threshold && outflow / win.volume_m3(i, j) < 0.0) mark(i, j);
      }
  }
  std::uint64_t marked = 0;
  for (std::uint8_t m : shock_cell) marked += m;
  k->shock_cells = marked;
}

// ---------------------------------------------------------------------------
// 3. The spatial operator
// ---------------------------------------------------------------------------
//
// One evaluation is five phases (PARALLELIZATION_PROPOSAL_v1.md, Section 4.4).
// Each phase is a routine of the piece because, on a mesh in several pieces,
// data cross the seams between the phases.  The driver's Evaluate runs the
// phases and calls the transport at each of those points; the transport of a
// mesh in one piece moves nothing (src/meridian_transport.hpp).
//
//   phase                  what it forms                      after it, between pieces
//   A  PhaseRecover        primitives of the cells            agreement 1: did a piece fail?
//      GhostCellsRadial,   ghost cells on physical sides      X1: cells, radial pass, then
//      GhostCellsAngular                                          angular pass with the ghost rows
//   B  PhaseSlopesAndMarks limited slopes; shock marks        -
//   C  PhaseFaces          the Riemann problem of every face  X2: results of seam faces
//                          it owns; the effective fluxes
//   D  PhaseEdges          ghost face data on physical sides; X3: voltages of seam edges
//                          the voltages of its edges, raw
//                          and applied
//   E  PhaseRates          curl, cell rates, sources, step    agreement 2: failure, and the
//                          bound, sums                        smallest step bound
//
// The statements are those of the single routine that Evaluate was until step
// MP1 (DECISIONS.md item 67).  Their order is unchanged but for two blocks:
// the effective fluxes and the applied voltages are formed by the owner of a
// face or edge before they are sent, at the end of phases C and D instead of
// the start of phase E (item 71).  Nothing between the two places reads or
// writes them.
Status MeridianSolver::Impl::Evaluate(const MeridianSolution Piece::*U, double t, Rates Piece::*k, bool quiet_pass) {
  // Phase A and agreement 1: a state that cannot be recovered on one piece
  // ends the evaluation on all.
  Run([&](Piece& p) { return p.PhaseRecover(p.*U, &(p.*k)); });
  Status st = Settle();
  if (!st.ok()) return st;
  // From here to agreement 2 a piece that fails computes nothing more, and
  // still takes part in every exchange (src/meridian_transport.hpp).  A piece
  // that then computes with what the failed one left behind can only fail in
  // a later loop, so the agreement still finds the first failure.
  Run([&](Piece& p) { return p.GhostCellsRadial(t, quiet_pass); });
  transport->Exchange(MeridianExchange::cells_radial);
  Run([&](Piece& p) { return p.GhostCellsAngular(t, quiet_pass); });
  transport->Exchange(MeridianExchange::cells_angular);
  Run([&](Piece& p) {
    p.PhaseSlopesAndMarks(&(p.*k), quiet_pass);
    return p.PhaseFaces(p.*U, t, &(p.*k), quiet_pass);
  });
  transport->Exchange(quiet_pass ? MeridianExchange::quiet_faces : MeridianExchange::faces);
  Run([&](Piece& p) { return p.PhaseEdges(t, &(p.*k), quiet_pass); });
  // The quiet pass stores its voltages with their owners, which are the only
  // ones to subtract them; nothing crosses the seams.
  if (!quiet_pass) transport->Exchange(MeridianExchange::voltages);
  Run([&](Piece& p) { return p.PhaseRates(p.*U, &(p.*k), quiet_pass); });
  // Agreement 2: the outcome, and the bound of the time step.  The bound of
  // the mesh is the smallest of the pieces' bounds.  The quiet pass forms none
  // (PhaseRates returns before it).
  if (quiet_pass) return Settle();
  double least = std::numeric_limits<double>::infinity();
  for (const auto& p : pieces)
    if (p->outcome.status.ok()) least = std::min(least, ((*p).*k).dt_unit);
  st = Settle(&least);
  if (st.ok()) dt_unit = least;
  return st;
}

// ---- phase A: the counters of the evaluation are cleared and the cells recovered --
Status Piece::PhaseRecover(const MeridianSolution& U, Rates* k) {
  now = k;
  k->face_solves = k->fallbacks = k->degenerate = k->hll_edges = k->slope_reductions = 0;
  k->shock_cells = k->shock_faces = 0;
  return Recover(U, k);
}

// ---- phase B: slopes, and the marks of the shock-front switch ----------------------
void Piece::PhaseSlopesAndMarks(Rates* k, bool quiet_pass) {
  Slopes(k);

  // ---- shock-front switch (header, MeridianOptions::shock_switch) ---------------
  // The sensor runs on the live state only; the quiet pass is never switched
  // (it stores the two-wave flux and voltage of every face and edge beside
  // its own, which is what a switched live face or edge subtracts).
  const bool switch_on = opt.shock_switch != MeridianShockSwitch::none;
  const bool switching = switch_on && !quiet_pass;
  if (switching)
    MarkShockCells(k);
  else if (switch_on) {
    std::fill(shock_cell.begin(), shock_cell.end(), static_cast<std::uint8_t>(0));
    std::fill(shock_row.begin(), shock_row.end(), static_cast<std::uint8_t>(0));
    std::fill(shock_column.begin(), shock_column.end(), static_cast<std::uint8_t>(0));
  }
}

  // Whether the cell (i, j) is marked.  A cell beyond an outer or an upper seam
  // is a cell of the piece there (the piece never asks beyond an inner or a
  // lower seam, where it solves no face, nor for a cell beyond two seams).  A
  // cell beyond a periodic boundary is the image of a cell of
  // the mesh; a cell beyond any other boundary is a ghost cell and is never
  // marked, so that a face of an `exterior` or `copy` boundary follows its one
  // interior cell.
bool Piece::Marked(int i, int j) const {
  if (i == nr && seam_outer) return shock_row[static_cast<std::size_t>(j)] != 0;
  if (j == nt && seam_upper) return shock_column[static_cast<std::size_t>(i)] != 0;
  if (i < 0 || i >= nr) {
    if (opt.inner != MeridianBoundary::periodic) return false;
    i = i < 0 ? i + nr : i - nr;
  }
  if (j < 0 || j >= nt) {
    if (opt.lower != MeridianBoundary::periodic) return false;
    j = j < 0 ? j + nt : j - nt;
  }
  return shock_cell[win.cell(i, j)] != 0;
}

// ---- phase C: the faces --------------------------------------------------------------
// Reads the primitives and slopes of the two cells of each face (ghost cells
// included), the marks, and the face's own magnetic flux in U.  Writes the
// raw fluxes IR/IT, the toroidal induction fluxes FbR/FbT, the bounding
// speeds, the donor fractions of the tags, the flags, and the edge data
// uR_*/uT_* of the faces that the piece owns; in the quiet pass also the
// two-wave fluxes of kq, and otherwise the effective fluxes (EffectiveFluxes).
// The radial faces on an inner seam and the conical faces on a lower seam
// belong to the pieces there and are skipped.
Status Piece::PhaseFaces(const MeridianSolution& U, double t, Rates* k, bool quiet_pass) {
  const double mu0 = opt.face.mu0, gamma = opt.face.gamma;
  const MeridianFault fault = opt.fault;
  // The sensor runs on the live state only (PhaseSlopesAndMarks).
  const bool switching = opt.shock_switch != MeridianShockSwitch::none && !quiet_pass;
  std::vector<double> ql(nv), qr(nv);
  const auto eval = [&](int i, int j, double dx, double dy, std::vector<double>& q) {
    const double* w = &W[pc(i, j)];
    const double* sr = &Sr[pc(i, j)];
    const double* sth = &St[pc(i, j)];
    for (int n = 0; n < nv; ++n) q[n] = w[n] + sr[n] * dx + sth[n] * dy;
  };

  // ---- radial faces: frame (n, t1, t2) = (r, theta, phi) -----------------------
  for (int i = rf0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t f = win.radial_face(i, j);
      const std::int64_t f_mesh = at_radial_face(i, j);  // for errors and for the test hook
      const double xf = rf[i + G];
      eval(i - 1, j, xf - rc[i - 1 + G], 0.0, ql);
      eval(i, j, xf - rc[i + G], 0.0, qr);
      if (columns) {
        // Matched columns (v3 §2): no transverse velocity or field exists.
        ql[kVt] = ql[kOm] = ql[kBt] = ql[kBe] = 0.0;
        qr[kVt] = qr[kOm] = qr[kBt] = qr[kBe] = 0.0;
      }
      const double area = win.area_r_m2(i, j);
      // Lever arms of the toroidal components (DECISIONS.md item 27; v3 A2
      // item 5: "the flux of azimuthal momentum times face lever arm
      // integrated with the correct weight").  The face state carries
      // v_phi = Omega L and B_phi = beta L with L the ROOT-MEAN-SQUARE lever
      // arm of the face [m].  For face-constant Omega and beta this makes
      // exact: the angular-momentum flux area L (flux of v_phi), which is
      // proportional to <R^2>; and every term quadratic in the toroidal
      // components (total pressure, energy flux).  The toroidal induction
      // flux is a line integral along the meridian trace, proportional to
      // the LINE mean of R, and takes the factor `line` (exactly 1 on the
      // slab).  The area mean used until 20 December 2026 differs from both
      // by O((cell width / R)^2), which is of order one in the columns next
      // to the polar axis and does not decrease with the win.
      const double lever = win.radial_face_rms_lever_arm_m(i, j);
      const double line = win.radial_face_line_lever_arm_m(i, j) / lever;
      const double bn = U.fluxes.flux_r[f] / area;
      const bool at_inner = i == 0, at_outer = i == nr && !seam_outer;  // faces on a boundary of the mesh
      const bool is_inflow = (at_inner && opt.inner == MeridianBoundary::inflow) || (at_outer && opt.outer == MeridianBoundary::inflow);
      const bool is_outflow = (at_inner && opt.inner == MeridianBoundary::outflow) || (at_outer && opt.outer == MeridianBoundary::outflow);
      FaceFlux fl;       // the flux the live (or quiet) state uses
      FaceFlux fl2;      // quiet pass only: the two-wave flux of the same face problem
      // Shock-front switch: this face separates the cells (i-1, j) and (i, j).
      // A face of an inflow or outflow boundary poses no Riemann problem and
      // is never switched.
      const bool switched = switching && !(is_inflow || is_outflow) && (Marked(i - 1, j) || Marked(i, j));
      if (is_inflow || is_outflow) {
        // No Riemann problem: every characteristic crosses the face in one
        // direction, so the flux is the physical flux of the upwind state.
        Primitive q;
        if (is_inflow) {
          // v3 §8: "Use superfast inflow at the inner face."  The upwind
          // state is the one the problem prescribes for the whole face.
          const auto s = problem->InflowState(BoundaryFace(t, at_inner, j, quiet_pass));
          if (!s.ok()) return Stop(lFacesR, f_mesh, s.error());
          const MeridianState& b = s.value();
          if (!(b.rho > 0.0 && b.p > 0.0) || !std::isfinite(b.rho) || !std::isfinite(b.p) || !Finite(b.v) || !Finite(b.B))
            return Stop(lFacesR, f_mesh, Fail(Code::invalid_input, "Evaluate", "the prescribed inflow state is not admissible", f_mesh));
          q.rho = b.rho;
          q.p = b.p;
          q.v = {b.v.x, b.v.y, b.v.z};
          q.B = {bn, b.B.y, b.B.z};
          if (columns) {
            // Matched columns carry no transverse velocity or field (v3 §2).
            q.v.y = q.v.z = 0.0;
            q.B.y = q.B.z = 0.0;
          }
          // The upwind side supplies the transverse velocity of the edge
          // voltage and the donor fractions of the tags.
          std::vector<double>& up = at_inner ? ql : qr;
          up[kVt] = columns ? 0.0 : b.v.y;
          for (int n = 0; n < ntag; ++n) up[kFirstTag + n] = b.fraction[n];
        } else {
          // v3 §8: "an outgoing-superfast outer boundary".  The upwind state
          // is the interior face state; the other side has no data.
          const std::vector<double>& in_side = at_outer ? ql : qr;
          q.rho = in_side[kRho];
          q.p = in_side[kP];
          q.v = {in_side[kVr], in_side[kVt], in_side[kOm] * lever};
          q.B = {bn, in_side[kBt], in_side[kBe] * lever};
          if (!(q.rho > 0.0 && q.p > 0.0) || !std::isfinite(q.rho) || !std::isfinite(q.p))
            return Stop(lFacesR, f_mesh, Fail(Code::nonphysical, "Evaluate", "inadmissible state at an outflow face", f_mesh));
          if (at_outer)
            qr = ql;
          else
            ql = qr;
        }
        const double cf = NormalFastSpeed(q.rho, q.p, bn, bn * bn + q.B.y * q.B.y + q.B.z * q.B.z, gamma, mu0);
        // Speed of the flow in the direction the boundary kind requires:
        // into the domain for inflow, out of it for outflow.
        const double along = (at_inner == is_inflow) ? q.v.x : -q.v.x;
        if (!(along > cf)) {
          if (is_inflow)
            return Stop(lFacesR, f_mesh,
                        Fail(Code::unsupported, "Evaluate",
                             "the prescribed inflow is not faster than the fast speed along the normal (an inflow boundary needs "
                             "superfast inflow; v3 B3 item 3)",
                             f_mesh));
          return Stop(lFacesR, f_mesh,
                      Fail(Code::missing_coverage, "Evaluate",
                           "a characteristic enters through an outflow boundary, for which no external data exist (v3 §8)", f_mesh));
        }
        fl = PhysicalFlux(q, bn, 0.0, gamma, mu0);
        fl.S_left = q.v.x - cf;
        fl.S_right = q.v.x + cf;
        fl.S_contact = q.v.x;
        fl.max_signal_speed = std::fabs(q.v.x) + cf;
        const bool upwind_minus = q.v.x > 0.0;
        fl.branch = upwind_minus ? Branch::left_exterior : Branch::right_exterior;
        fl.fallback = FallbackReason::none;
        fl.degenerate_limit = false;
        fl.uct.a_minus = upwind_minus ? 1.0 : 0.0;
        fl.uct.a_plus = upwind_minus ? 0.0 : 1.0;
        fl.uct.d_minus = fl.uct.d_plus = 0.0;
        fl.uct.provided = true;
        fl2 = fl;
      } else {
        FaceInput in;
        in.minus.rho = ql[kRho];
        in.minus.p = ql[kP];
        in.minus.v = {ql[kVr], ql[kVt], ql[kOm] * lever};
        in.minus.B = {bn, ql[kBt], ql[kBe] * lever};
        in.plus.rho = qr[kRho];
        in.plus.p = qr[kP];
        in.plus.v = {qr[kVr], qr[kVt], qr[kOm] * lever};
        in.plus.B = {bn, qr[kBt], qr[kBe] * lever};
        in.Bn_T = bn;
        in.face_speed_m_s = 0.0;
        // Test hook (header): this face takes the two-wave flux and is
        // flagged as a fallback.  The quiet pass never forces a face; its
        // two-wave variant below serves the forced live face.
        const bool forced = !quiet_pass && opt.force_two_wave_radial_face == f_mesh;
        const auto r = SolveFace(in, (forced || switched) ? two_wave : opt.face);
        if (!r.ok()) {
          Error e = r.error();
          e.index = f_mesh;
          e.detail += " (radial face)";
          return Stop(lFacesR, f_mesh, std::move(e));
        }
        fl = r.value();
        if (forced) fl.fallback = FallbackReason::other;
        ++k->face_solves;
        if (quiet_pass) {
          const auto r2 = SolveFace(in, two_wave);
          if (!r2.ok()) {
            Error e = r2.error();
            e.index = f_mesh;
            e.detail += " (radial face, two-wave flux of the quiet state)";
            return Stop(lFacesR, f_mesh, std::move(e));
          }
          fl2 = r2.value();
        }
      }
      if (fl.fallback != FallbackReason::none) ++k->fallbacks;
      if (fl.degenerate_limit) ++k->degenerate;
      // A switched face is counted apart: it is not a fallback of the face
      // solver, and `fl.fallback` stays what the two-wave solver reported.
      swR[f] = switched ? 1 : 0;
      if (switched) ++k->shock_faces;
      repR_branch[f] = static_cast<std::uint8_t>(fl.branch);
      repR_reason[f] = static_cast<std::uint8_t>(fl.fallback);
      repR_deg[f] = fl.degenerate_limit ? 1 : 0;
      const double lz_arm = fault == MeridianFault::no_lever_arm ? 1.0 : lever;
      IR[qMass][f] = area * fl.mass;
      IR[qPr][f] = area * fl.momentum.x;
      IR[qPt][f] = area * fl.momentum.y;
      IR[qLz][f] = area * lz_arm * fl.momentum.z;
      IR[qE][f] = area * fl.energy;
      for (int q = 0; q < ntag; ++q) {
        tagRm[q][f] = ql[kFirstTag + q];
        tagRp[q][f] = qr[kFirstTag + q];
      }
      FbR[f] = fl.induction_t2 * line;  // times the meridian arc below: int E_theta r d(theta)
      alphaR[f] = fl.max_signal_speed;
      const std::size_t u = ru(i, j);
      const UctCoefficients h = (is_inflow || is_outflow) ? fl.uct : HllUctCoefficients(fl.S_left, fl.S_right);
      uR_v[u] = fl.uct.a_minus * ql[kVt] + fl.uct.a_plus * qr[kVt];  // transverse (polar) upwind velocity
      uR_vh[u] = h.a_minus * ql[kVt] + h.a_plus * qr[kVt];           // the same with the two-wave weights
      uR_b[u] = bn;
      uR_am[u] = fl.uct.a_minus;
      uR_ap[u] = fl.uct.a_plus;
      uR_dm[u] = fl.uct.d_minus;
      uR_dp[u] = fl.uct.d_plus;
      uR_hm[u] = h.a_minus;
      uR_hp[u] = h.a_plus;
      uR_hd[u] = h.d_minus;
      // The mark that selects the two-wave stencil of the edges at this face
      // (A4) and the two-wave quiet counterpart: a fallback of the face
      // solver or a face switched at a shock.
      uR_fb[u] = (fl.fallback != FallbackReason::none || switched) ? 1 : 0;
      if (fault == MeridianFault::radial_only) {
        uR_v[u] = uR_vh[u] = 0.0;
        IR[qPt][f] = 0.0;
      }
      if (columns) {
        // No polar or azimuthal momentum, no toroidal induction (v3 §2).
        IR[qPt][f] = IR[qLz][f] = 0.0;
        FbR[f] = 0.0;
        uR_v[u] = uR_vh[u] = 0.0;
      }
      if (quiet_pass && has_quiet) {
        kq.IRh[qMass][f] = area * fl2.mass;
        kq.IRh[qPr][f] = area * fl2.momentum.x;
        kq.IRh[qPt][f] = columns ? 0.0 : area * fl2.momentum.y;
        kq.IRh[qLz][f] = columns ? 0.0 : area * lz_arm * fl2.momentum.z;
        kq.IRh[qE][f] = area * fl2.energy;
        kq.FbRh[f] = columns ? 0.0 : fl2.induction_t2 * line;
      }
    }

  // ---- conical faces: frame (n, t1, t2) = (theta, phi, r) ----------------------
  for (int i = 0; i < nr; ++i)
    for (int j = cf0; j <= nt; ++j) {
      const std::size_t f = win.conical_face(i, j);
      const std::int64_t f_mesh = at_conical_face(i, j);
      const std::size_t u = cu(i, j);
      if (axis_face(j) || columns) {
        // Collapsed face: zero area, no flux, no Riemann problem (§6).  In
        // column mode no exchange crosses any conical face (v3 §2).
        for (int q = 0; q < 5; ++q) IT[q][f] = 0.0;
        for (int q = 0; q < ntag; ++q) tagTm[q][f] = tagTp[q][f] = 0.0;
        FbT[f] = 0.0;
        alphaT[f] = 0.0;
        repT_branch[f] = static_cast<std::uint8_t>(Branch::unclassified);
        repT_reason[f] = static_cast<std::uint8_t>(FallbackReason::none);
        repT_deg[f] = 0;
        uT_v[u] = uT_vh[u] = uT_b[u] = uT_dm[u] = uT_dp[u] = uT_hd[u] = 0.0;
        uT_am[u] = uT_ap[u] = uT_hm[u] = uT_hp[u] = 0.5;
        uT_fb[u] = 0;
        swT[f] = 0;  // no Riemann problem: never switched
        if (quiet_pass && has_quiet) {
          for (int q = 0; q < 5; ++q) kq.ITh[q][f] = 0.0;
          kq.FbTh[f] = 0.0;
        }
        continue;
      }
      const double yf = tf[j + G], dxc = rcf[i + G] - rc[i + G];
      eval(i, j - 1, dxc, yf - tc[j - 1 + G], ql);
      eval(i, j, dxc, yf - tc[j + G], qr);
      if (ntag > 0 && dxc != 0.0) {
        // Tag fractions are taken at the cell's own centroid radius, without
        // the radial offset to the centroid of the conical face.  The limiter
        // bounds each slope separately: with the theta slope alone the face
        // value lies between the means of the two cells that share the face,
        // which is what keeps a fraction inside [0, 1] (section 7).  With the
        // offset term added, the face value of a cell next to an untagged
        // one can fall below zero by (radial slope) x (offset); the untagged
        // cell then receives a negative tag flux that no shorter time step
        // removes.  The offset is of second order in the radial cell size, so
        // the order of the tag flux is unchanged; it is zero on the slab,
        // where this branch is never taken.  DECISIONS.md item 31, reading o.
        const double dyl = yf - tc[j - 1 + G], dyr = yf - tc[j + G];
        const std::size_t cl = pc(i, j - 1), cr = pc(i, j);
        for (int n = 0; n < ntag; ++n) {
          ql[kFirstTag + n] = W[cl + kFirstTag + n] + St[cl + kFirstTag + n] * dyl;
          qr[kFirstTag + n] = W[cr + kFirstTag + n] + St[cr + kFirstTag + n] * dyr;
        }
      }
      const bool wall = wall_face(j);
      if (wall) {
        // Mirror wall: the state beyond the wall is the exact mirror image of
        // the interior face state (v_theta and B_theta odd), formed here so
        // that the symmetry holds bit for bit and not only to rounding.
        const bool interior_minus = j == nt;
        std::vector<double>& in_side = interior_minus ? ql : qr;
        std::vector<double>& out_side = interior_minus ? qr : ql;
        out_side = in_side;
        if (fault != MeridianFault::equator_parity) out_side[kVt] = -in_side[kVt];
        out_side[kBt] = -in_side[kBt];
      }
      const double area = win.area_theta_m2(i, j);
      // Lever arms as on the radial faces (DECISIONS.md item 27): the rms
      // lever arm for the face state and the angular-momentum flux, and the
      // line factor for the toroidal induction flux.  An axis face never
      // reaches this point (handled above), so `lever` is positive.
      const double lever = win.conical_face_rms_lever_arm_m(i, j);
      const double line = win.conical_face_line_lever_arm_m(i, j) / lever;
      const double bn = U.fluxes.flux_theta[f] / area;
      FaceInput in;
      in.minus.rho = ql[kRho];
      in.minus.p = ql[kP];
      in.minus.v = {ql[kVt], ql[kOm] * lever, ql[kVr]};
      in.minus.B = {bn, ql[kBe] * lever, ql[kBr]};
      in.plus.rho = qr[kRho];
      in.plus.p = qr[kP];
      in.plus.v = {qr[kVt], qr[kOm] * lever, qr[kVr]};
      in.plus.B = {bn, qr[kBe] * lever, qr[kBr]};
      in.Bn_T = bn;
      in.face_speed_m_s = 0.0;
      // Shock-front switch: this face separates the cells (i, j-1) and (i, j).
      // A mirror wall is never switched: its two sides are mirror images, so
      // no alternation crosses it.
      const bool switched = switching && !wall && (Marked(i, j - 1) || Marked(i, j));
      const auto r = SolveFace(in, switched ? two_wave : opt.face);
      if (!r.ok()) {
        Error e = r.error();
        e.index = f_mesh;
        e.detail += " (conical face)";
        return Stop(lFacesT, f_mesh, std::move(e));
      }
      const FaceFlux& fl = r.value();
      FaceFlux fl2;
      if (quiet_pass && has_quiet) {
        const auto r2 = SolveFace(in, two_wave);
        if (!r2.ok()) {
          Error e = r2.error();
          e.index = f_mesh;
          e.detail += " (conical face, two-wave flux of the quiet state)";
          return Stop(lFacesT, f_mesh, std::move(e));
        }
        fl2 = r2.value();
      }
      ++k->face_solves;
      if (fl.fallback != FallbackReason::none) ++k->fallbacks;
      if (fl.degenerate_limit) ++k->degenerate;
      swT[f] = switched ? 1 : 0;  // counted apart from the fallbacks, as on the radial faces
      if (switched) ++k->shock_faces;
      repT_branch[f] = static_cast<std::uint8_t>(fl.branch);
      repT_reason[f] = static_cast<std::uint8_t>(fl.fallback);
      repT_deg[f] = fl.degenerate_limit ? 1 : 0;
      const double lz_arm = fault == MeridianFault::no_lever_arm ? 1.0 : lever;
      IT[qMass][f] = area * fl.mass;
      IT[qPt][f] = area * fl.momentum.x;
      IT[qLz][f] = area * lz_arm * fl.momentum.y;
      IT[qPr][f] = area * fl.momentum.z;
      IT[qE][f] = area * fl.energy;
      for (int q = 0; q < ntag; ++q) {
        tagTm[q][f] = ql[kFirstTag + q];
        tagTp[q][f] = qr[kFirstTag + q];
      }
      FbT[f] = fl.induction_t1 * line;  // times dr below: int E_r dr
      alphaT[f] = fl.max_signal_speed;
      const UctCoefficients h = HllUctCoefficients(fl.S_left, fl.S_right);
      uT_v[u] = fl.uct.a_minus * ql[kVr] + fl.uct.a_plus * qr[kVr];  // transverse (radial) upwind velocity
      uT_vh[u] = h.a_minus * ql[kVr] + h.a_plus * qr[kVr];           // the same with the two-wave weights
      uT_b[u] = bn;
      uT_am[u] = fl.uct.a_minus;
      uT_ap[u] = fl.uct.a_plus;
      uT_dm[u] = fl.uct.d_minus;
      uT_dp[u] = fl.uct.d_plus;
      uT_hm[u] = h.a_minus;
      uT_hp[u] = h.a_plus;
      uT_hd[u] = h.d_minus;
      uT_fb[u] = (fl.fallback != FallbackReason::none || switched) ? 1 : 0;  // as uR_fb
      if (quiet_pass && has_quiet) {
        kq.ITh[qMass][f] = area * fl2.mass;
        kq.ITh[qPt][f] = area * fl2.momentum.x;
        kq.ITh[qLz][f] = area * lz_arm * fl2.momentum.y;
        kq.ITh[qPr][f] = area * fl2.momentum.z;
        kq.ITh[qE][f] = area * fl2.energy;
        kq.FbTh[f] = fl2.induction_t1 * line;
      }
      if (wall && fault != MeridianFault::equator_parity) {
        // A wall carries the normal momentum flux (the pressure on the wall)
        // and nothing else: with v_n = 0 and B_n = 0 on it, the fluxes of
        // mass, energy, tangential momentum and magnetic flux vanish.  They
        // are set to exact zeros; the mirror Riemann problem gives them only
        // to rounding.
        IT[qMass][f] = IT[qLz][f] = IT[qPr][f] = IT[qE][f] = 0.0;
        FbT[f] = 0.0;
        if (quiet_pass && has_quiet) {
          kq.ITh[qMass][f] = kq.ITh[qLz][f] = kq.ITh[qPr][f] = kq.ITh[qE][f] = 0.0;
          kq.FbTh[f] = 0.0;
        }
      }
      if (fault == MeridianFault::radial_only) {
        // No transport and no force across the face; the face still supplies
        // the radial upwind velocity for the edge voltage.
        for (int q = 0; q < 5; ++q) IT[q][f] = 0.0;
        FbT[f] = 0.0;
        uT_dm[u] = uT_dp[u] = uT_hd[u] = 0.0;
      }
    }
  if (!quiet_pass) EffectiveFluxes(k);
  return Status::Ok();
}

// The effective fluxes of the owned faces, from the raw ones, the stored
// fluxes of the quiet state and the reference mass flux; and the fluxes of
// the tags.  The owner of a face forms them before they are sent, so a face on
// a seam has one value of each (DECISIONS.md item 71).
void Piece::EffectiveFluxes(Rates* k) {
  const MeridianFault fault = opt.fault;
  // ---- effective fluxes (file comment; design A, N11) ---------------------------
  // "The quiet counterpart uses the live face's stencil": a live face that
  // fell back to the two-wave flux subtracts the two-wave flux of the quiet
  // state, any other face the stored default one.
  const bool record = opt.record_step_fluxes;
  for (int i = rf0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t f = win.radial_face(i, j);
      double fluid_e;  // applied flux of the fluid and magnetic energy, without the potential part
      if (!has_quiet) {
        for (int q = 0; q < 5; ++q) IRe[q][f] = IR[q][f];
        fluid_e = IR[qE][f];
        if (gravity) IRe[qE][f] += phi_rface[i] * IR[qMass][f];
        FbRe[f] = FbR[f];
      } else {
        const bool fb = uR_fb[ru(i, j)] != 0;
        const std::vector<double>* Q = fb ? kq.IRh : kq.IR;
        const double dm = IR[qMass][f] - Q[qMass][f];
        IRe[qMass][f] = dm + FrefR[f];
        IRe[qPr][f] = IR[qPr][f] - Q[qPr][f];
        IRe[qPt][f] = IR[qPt][f] - Q[qPt][f];
        IRe[qLz][f] = IR[qLz][f] - Q[qLz][f];
        fluid_e = IR[qE][f] - Q[qE][f];
        IRe[qE][f] = gravity ? fluid_e + phi_rface[i] * dm : fluid_e;
        FbRe[f] = FbR[f] - (fb ? kq.FbRh[f] : kq.FbR[f]);
      }
      // Tags: the fraction of the donor, chosen by the sign of the EFFECTIVE
      // mass flux, times that flux.  Never subtracted.
      const double donor_sign = fault == MeridianFault::donor_by_numerical_flux ? IR[qMass][f] : IRe[qMass][f];
      for (int q = 0; q < ntag; ++q) IRtag[q][f] = IRe[qMass][f] * (donor_sign >= 0.0 ? tagRm[q][f] : tagRp[q][f]);
      if (record) {
        k->rec_mass_r[f] = IRe[qMass][f];
        k->rec_ref_r[f] = has_quiet ? FrefR[f] : 0.0;
        k->rec_e_r[f] = fluid_e;
      }
    }
  for (int i = 0; i < nr; ++i)
    for (int j = cf0; j <= nt; ++j) {
      const std::size_t f = win.conical_face(i, j);
      double fluid_e;
      if (!has_quiet) {
        for (int q = 0; q < 5; ++q) ITe[q][f] = IT[q][f];
        fluid_e = IT[qE][f];
        if (gravity) ITe[qE][f] += phi_cface[i] * IT[qMass][f];
        FbTe[f] = FbT[f];
      } else {
        const bool fb = uT_fb[cu(i, j)] != 0;
        const std::vector<double>* Q = fb ? kq.ITh : kq.IT;
        const double dm = IT[qMass][f] - Q[qMass][f];
        ITe[qMass][f] = dm + FrefT[f];
        ITe[qPr][f] = IT[qPr][f] - Q[qPr][f];
        ITe[qPt][f] = IT[qPt][f] - Q[qPt][f];
        ITe[qLz][f] = IT[qLz][f] - Q[qLz][f];
        fluid_e = IT[qE][f] - Q[qE][f];
        ITe[qE][f] = gravity ? fluid_e + phi_cface[i] * dm : fluid_e;
        FbTe[f] = FbT[f] - (fb ? kq.FbTh[f] : kq.FbT[f]);
      }
      const double donor_sign = fault == MeridianFault::donor_by_numerical_flux ? IT[qMass][f] : ITe[qMass][f];
      for (int q = 0; q < ntag; ++q) ITtag[q][f] = ITe[qMass][f] * (donor_sign >= 0.0 ? tagTm[q][f] : tagTp[q][f]);
      if (record) {
        k->rec_mass_t[f] = ITe[qMass][f];
        k->rec_ref_t[f] = has_quiet ? FrefT[f] : 0.0;
        k->rec_e_t[f] = fluid_e;
      }
    }
}

// ---- phase D: ghost face data on the physical sides, and one voltage per edge --------
// Reads the edge data uR_*/uT_* of the faces (PhaseFaces), and those of the
// conical faces beyond a radial seam and of the radial faces beyond an angular
// seam, which were received.  Writes the same data for the faces beyond the
// physical boundaries, then for every edge that the piece owns the raw
// voltage, its two-wave mark and the applied voltage; in the quiet pass the
// two voltages of kq.  The edges on an inner and on a lower seam belong to the
// pieces there.  An edge reads faces of its own two rows and columns and of
// one more on each side, never one that lies beyond two seams.
Status Piece::PhaseEdges(double t, Rates* k, bool quiet_pass) {
  const MeridianFault fault = opt.fault;
  const auto from_problem = [](MeridianBoundary b) { return b == MeridianBoundary::exterior || b == MeridianBoundary::inflow; };

  // ---- ghost face data for the edge reconstruction -----------------------------
  // Radial faces beyond the two angular boundaries (beyond a seam they were
  // received).
  const bool wall_odd_v = fault != MeridianFault::equator_parity;
  for (int i = rf0; i <= nr; ++i)
    for (int kk = 1; kk <= G; ++kk) {
      const std::int64_t at = 2 * (static_cast<std::int64_t>(i + win.i0()) * G + (kk - 1));  // position in this loop
      const auto fill = [&](int jg, int js, MeridianBoundary kind) -> Status {
        const std::size_t u = ru(i, jg);
        if (kind == MeridianBoundary::exterior) {
          const auto s = ProblemState(Point(t, rf[i + G], tc[jg + G]), quiet_pass);
          if (!s.ok()) return s.error();
          uR_v[u] = uR_vh[u] = s.value().v.y;
          uR_b[u] = s.value().B.x;
          uR_am[u] = uR_ap[u] = uR_hm[u] = uR_hp[u] = 0.5;
          uR_dm[u] = uR_dp[u] = uR_hd[u] = 0.0;
          uR_fb[u] = 0;
          return Status::Ok();
        }
        const std::size_t s = ru(i, js);
        // v_theta is odd through the axis and through a mirror wall.
        const bool odd = kind == MeridianBoundary::axis || (kind == MeridianBoundary::reflect && wall_odd_v);
        uR_v[u] = odd ? -uR_v[s] : uR_v[s];
        uR_vh[u] = odd ? -uR_vh[s] : uR_vh[s];
        uR_b[u] = uR_b[s];
        uR_am[u] = uR_am[s];
        uR_ap[u] = uR_ap[s];
        uR_dm[u] = uR_dm[s];
        uR_dp[u] = uR_dp[s];
        uR_hm[u] = uR_hm[s];
        uR_hp[u] = uR_hp[s];
        uR_hd[u] = uR_hd[s];
        uR_fb[u] = uR_fb[s];
        return Status::Ok();
      };
      const auto mirror = [](MeridianBoundary b) { return b == MeridianBoundary::axis || b == MeridianBoundary::reflect; };
      const int lo_src = mirror(opt.lower) ? kk - 1 : opt.lower == MeridianBoundary::periodic ? nt - kk : 0;
      const int hi_src = mirror(opt.upper) ? nt - kk : opt.upper == MeridianBoundary::periodic ? kk - 1 : nt - 1;
      Status s1 = seam_lower ? Status::Ok() : fill(-kk, lo_src, opt.lower);
      if (!s1.ok()) return Stop(lGhostFacesR, at, s1.error());
      s1 = seam_upper ? Status::Ok() : fill(nt + kk - 1, hi_src, opt.upper);
      if (!s1.ok()) return Stop(lGhostFacesR, at + 1, s1.error());
    }
  // Conical faces beyond the two radial boundaries (beyond a seam they were
  // received).
  for (int j = cf0; j <= nt; ++j)
    for (int kk = 1; kk <= G; ++kk) {
      const std::int64_t at = 2 * (static_cast<std::int64_t>(j + win.j0()) * G + (kk - 1));
      const auto fill = [&](int ig, int is, MeridianBoundary kind) -> Status {
        const std::size_t u = cu(ig, j);
        if (from_problem(kind)) {
          uT_am[u] = uT_ap[u] = uT_hm[u] = uT_hp[u] = 0.5;
          uT_dm[u] = uT_dp[u] = uT_hd[u] = 0.0;
          uT_fb[u] = 0;
          if (axis_face(j) || columns) {
            uT_v[u] = uT_vh[u] = uT_b[u] = 0.0;
            return Status::Ok();
          }
          const auto s = ProblemState(Point(t, rcf[ig + G], tf[j + G]), quiet_pass);
          if (!s.ok()) return s.error();
          uT_v[u] = uT_vh[u] = s.value().v.x;
          uT_b[u] = s.value().B.y;
          return Status::Ok();
        }
        const std::size_t s = cu(is, j);
        uT_v[u] = uT_v[s];
        uT_vh[u] = uT_vh[s];
        uT_b[u] = uT_b[s];
        uT_am[u] = uT_am[s];
        uT_ap[u] = uT_ap[s];
        uT_dm[u] = uT_dm[s];
        uT_dp[u] = uT_dp[s];
        uT_hm[u] = uT_hm[s];
        uT_hp[u] = uT_hp[s];
        uT_hd[u] = uT_hd[s];
        uT_fb[u] = uT_fb[s];
        return Status::Ok();
      };
      const int lo_src = opt.inner == MeridianBoundary::periodic ? nr - kk : 0;
      const int hi_src = opt.outer == MeridianBoundary::periodic ? kk - 1 : nr - 1;
      Status s1 = seam_inner ? Status::Ok() : fill(-kk, lo_src, opt.inner);
      if (!s1.ok()) return Stop(lGhostFacesT, at, s1.error());
      s1 = seam_outer ? Status::Ok() : fill(nr + kk - 1, hi_src, opt.outer);
      if (!s1.ok()) return Stop(lGhostFacesT, at + 1, s1.error());
    }

  // ---- one voltage per edge (A4) ------------------------------------------------
  // E_phi = -[a_r^W (v_r B_theta)^W + a_r^E (v_r B_theta)^E]
  //         +[a_th^S (v_theta B_r)^S + a_th^N (v_theta B_r)^N]
  //         +[d_r^E B_theta^E - d_r^W B_theta^W] - [d_th^N B_r^N - d_th^S B_r^S],
  // W/E: the two conical faces of the edge, reconstructed in r to the edge;
  // S/N: the two radial faces, reconstructed in theta.  The weights a and the
  // dissipation speeds d of each fan are the means over the two faces of that
  // fan that meet at the edge.  The metric enters only through the ring
  // length of the assembled voltage.
  //
  // The RAW voltage of the evaluated state goes to `raw_emf` (which is the
  // applied array itself when there is no quiet reference).  The quiet pass
  // stores two voltages per edge instead: the one of its own stencil and the
  // one of the two-wave stencil, so that a live edge that is rebuilt as a
  // two-wave stencil finds its matching quiet counterpart (design A, N11).
  const bool second = opt.order == 2;
  std::vector<double>& raw_emf = has_quiet ? k->raw_emf : k->emf;
  for (int i = rf0; i <= nr; ++i)
    for (int j = cf0; j <= nt; ++j) {
      const std::size_t e = win.edge(i, j);
      if (axis_face(j) || wall_face(j) || columns) {
        // Exactly zero on the axis, on a mirror wall (v_theta and B_theta
        // vanish there by symmetry) and everywhere in column mode (no
        // induction, v3 §2).
        raw_emf[e] = 0.0;
        edge_hll[e] = 0;
        if (quiet_pass) kq.emf[e] = kq.emf_h[e] = 0.0;
        continue;
      }
      const bool prescribed = (i == 0 && from_problem(opt.inner)) || (i == nr && !seam_outer && from_problem(opt.outer)) ||
                              (j == 0 && opt.lower == MeridianBoundary::exterior) ||
                              (j == nt && !seam_upper && opt.upper == MeridianBoundary::exterior);
      if (prescribed) {
        const auto v = quiet_pass ? problem->QuietBoundaryVoltageV(Corner(t, i, j)) : problem->BoundaryVoltageV(Corner(t, i, j));
        if (!v.ok()) return Stop(lEdges, at_edge(i, j), v.error());
        if (!std::isfinite(v.value()))
          return Stop(lEdges, at_edge(i, j), Fail(Code::invalid_input, "Evaluate", "non-finite boundary voltage", at_edge(i, j)));
        raw_emf[e] = v.value();
        edge_hll[e] = 0;
        if (quiet_pass) kq.emf[e] = kq.emf_h[e] = v.value();
        continue;
      }
      const double xe = rf[i + G], ye = tf[j + G];
      const std::size_t rs = ru(i, j - 1), rn = ru(i, j), cw = cu(i - 1, j), ce = cu(i, j);
      // A4: an edge that touches a fallback face is rebuilt as a compatible
      // two-wave (HLL) stencil: the two-wave weights and dissipation speeds
      // of all four faces, and transverse velocities upwinded with those same
      // weights.  Its voltage is then the one the two-wave solver would give.
      const bool hll = uR_fb[rs] || uR_fb[rn] || uT_fb[cw] || uT_fb[ce];
      const auto stencil = [&](bool two) -> double {
        const std::vector<double>& tv = two ? uT_vh : uT_v;  // radial velocity on conical faces
        const std::vector<double>& rv = two ? uR_vh : uR_v;  // polar velocity on radial faces
        // W and E states from the conical faces (i-1, j) and (i, j).
        const auto conical = [&](int ic, double* v, double* b) {
          const std::size_t u0 = cu(ic, j);
          double sv = 0.0, sb = 0.0;
          if (second) {
            const std::size_t um = cu(ic - 1, j), up = cu(ic + 1, j);
            const double xm = rcf[ic - 1 + G], x0 = rcf[ic + G], xp = rcf[ic + 1 + G];
            sv = LimitedSlope(tv[um], tv[u0], tv[up], xm, x0, xp, rf[ic + G], rf[ic + 1 + G]);
            sb = LimitedSlope(uT_b[um], uT_b[u0], uT_b[up], xm, x0, xp, rf[ic + G], rf[ic + 1 + G]);
          }
          *v = tv[u0] + sv * (xe - rcf[ic + G]);
          *b = uT_b[u0] + sb * (xe - rcf[ic + G]);
        };
        // S and N states from the radial faces (i, j-1) and (i, j).
        const auto radial = [&](int jc, double* v, double* b) {
          const std::size_t u0 = ru(i, jc);
          double sv = 0.0, sb = 0.0;
          if (second) {
            const std::size_t um = ru(i, jc - 1), up = ru(i, jc + 1);
            const double ym = tc[jc - 1 + G], y0 = tc[jc + G], yp = tc[jc + 1 + G];
            sv = LimitedSlope(rv[um], rv[u0], rv[up], ym, y0, yp, tf[jc + G], tf[jc + 1 + G]);
            sb = LimitedSlope(uR_b[um], uR_b[u0], uR_b[up], ym, y0, yp, tf[jc + G], tf[jc + 1 + G]);
          }
          *v = rv[u0] + sv * (ye - tc[jc + G]);
          *b = uR_b[u0] + sb * (ye - tc[jc + G]);
        };
        double vW, bW, vE, bE, vS, bS, vN, bN;
        conical(i - 1, &vW, &bW);
        conical(i, &vE, &bE);
        radial(j - 1, &vS, &bS);
        radial(j, &vN, &bN);
        const double arW = 0.5 * (two ? uR_hm[rs] + uR_hm[rn] : uR_am[rs] + uR_am[rn]);
        const double arE = 0.5 * (two ? uR_hp[rs] + uR_hp[rn] : uR_ap[rs] + uR_ap[rn]);
        const double drW = 0.5 * (two ? uR_hd[rs] + uR_hd[rn] : uR_dm[rs] + uR_dm[rn]);
        const double drE = 0.5 * (two ? uR_hd[rs] + uR_hd[rn] : uR_dp[rs] + uR_dp[rn]);
        const double atS = 0.5 * (two ? uT_hm[cw] + uT_hm[ce] : uT_am[cw] + uT_am[ce]);
        const double atN = 0.5 * (two ? uT_hp[cw] + uT_hp[ce] : uT_ap[cw] + uT_ap[ce]);
        const double dtS = 0.5 * (two ? uT_hd[cw] + uT_hd[ce] : uT_dm[cw] + uT_dm[ce]);
        const double dtN = 0.5 * (two ? uT_hd[cw] + uT_hd[ce] : uT_dp[cw] + uT_dp[ce]);
        double ephi = -(arW * vW * bW + arE * vE * bE) + (atS * vS * bS + atN * vN * bN) + (drE * bE - drW * bW) -
                      (dtN * bN - dtS * bS);
        if (fault == MeridianFault::wrong_emf_sign) ephi = -ephi;
        return ephi;
      };
      if (quiet_pass) {
        kq.emf[e] = win.ring_length_m(i, j) * stencil(hll);
        kq.emf_h[e] = win.ring_length_m(i, j) * stencil(true);
        raw_emf[e] = kq.emf[e];
        edge_hll[e] = hll ? 1 : 0;
      } else {
        if (hll) ++k->hll_edges;
        raw_emf[e] = win.ring_length_m(i, j) * stencil(hll);
        edge_hll[e] = hll ? 1 : 0;
      }
    }
  // Applied edge voltage: raw minus the quiet voltage of the same stencil.
  // Formed by the owner of the edge, before the voltages are sent.
  if (has_quiet && !quiet_pass)
    for (int i = rf0; i <= nr; ++i)
      for (int j = cf0; j <= nt; ++j) {
        const std::size_t e = win.edge(i, j);
        k->emf[e] = k->raw_emf[e] - (edge_hll[e] ? kq.emf_h[e] : kq.emf[e]);
      }
  return Status::Ok();
}

// ---- phase E: curl, cell rates, sources, step bound, ledger rates --------------------
// Reads the results of PhaseFaces and PhaseEdges, those of an inner or a lower
// seam as received from their owner, and the stored operator of the quiet
// state.  In the quiet pass it stores that operator and returns.  Otherwise it
// writes the rates of *k: the applied rates of the cells and of all faces that
// the piece stores, the copies on its seams included; the bound of the time
// step over its cells; and its share of the sums of the ledgers.
Status Piece::PhaseRates(const MeridianSolution& U, Rates* k, bool quiet_pass) {
  const double mu0 = opt.face.mu0;
  const MeridianFault fault = opt.fault;
  // Geometric sources (§5) of one cell: cell-centred stresses times the exact
  // integrals of 1/r and cot(theta)/r.  Both integrals vanish on the slab.
  const auto geometric = [&](int i, int j, double* sr, double* sth) {
    *sr = *sth = 0.0;
    if (fault == MeridianFault::omit_curvature) return;
    const double* w = &W[pc(i, j)];
    const double R2 = win.mean_lever_arm2_m2(i, j);
    const double bphi2 = w[kBe] * w[kBe] * R2;
    const double ptot = w[kP] + (w[kBr] * w[kBr] + w[kBt] * w[kBt] + bphi2) / (2.0 * mu0);
    const double tens = fault == MeridianFault::omit_tension ? 0.0 : 1.0 / mu0;
    const double Ttt = w[kRho] * w[kVt] * w[kVt] + ptot - tens * w[kBt] * w[kBt];
    const double Tpp = w[kRho] * w[kOm] * w[kOm] * R2 + ptot - tens * bphi2;
    const double Trt = w[kRho] * w[kVr] * w[kVt] - tens * w[kBr] * w[kBt];
    const double inv_r = win.inv_r_integral_m2(i, j), cot_r = win.cot_over_r_integral_m2(i, j);
    *sr = (Ttt + Tpp) * inv_r;
    *sth = fault == MeridianFault::radial_only ? 0.0 : Tpp * cot_r - Trt * inv_r;
    if (opt.polar_source_at_face_centroid && fault != MeridianFault::radial_only) {
      // The stresses of the polar source at the radius of the centroid of
      // the cell's conical faces (header, MeridianOptions): the cell values
      // moved by their limited radial slopes, formed exactly as the state of
      // a conical face is formed when the data do not depend on theta.
      const double dxc = rcf[i + G] - rc[i + G];
      const double* s = &Sr[pc(i, j)];
      const auto at = [&](int n) { return w[n] + s[n] * dxc; };
      const double rho_f = at(kRho), vr_f = at(kVr), vt_f = at(kVt), om_f = at(kOm), p_f = at(kP);
      const double br_f = at(kBr), bt_f = at(kBt), be_f = at(kBe);
      const double bphi2_f = be_f * be_f * R2;
      const double ptot_f = p_f + (br_f * br_f + bt_f * bt_f + bphi2_f) / (2.0 * mu0);
      const double Tpp_f = rho_f * om_f * om_f * R2 + ptot_f - tens * bphi2_f;
      const double Trt_f = rho_f * vr_f * vt_f - tens * br_f * bt_f;
      *sth = Tpp_f * cot_r - Trt_f * inv_r;
    }
    // Column mode suppresses the whole polar momentum equation (v3 §2); the
    // radial curvature force with the transverse diagonal stresses stays.
    if (columns && fault != MeridianFault::column_polar_source) *sth = 0.0;
  };

  // ---- quiet pass: store the operator of the quiet state and return ------------
  if (quiet_pass) {
    for (int q = 0; q < 5; ++q) {
      kq.IR[q] = IR[q];
      kq.IT[q] = IT[q];
    }
    kq.FbR = FbR;
    kq.FbT = FbT;
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        const std::size_t c = win.cell(i, j);
        geometric(i, j, &kq.src_r[c], &kq.src_t[c]);
        kq.raw_dmass[c] = (IR[qMass][win.radial_face(i, j)] - IR[qMass][win.radial_face(i + 1, j)]) +
                          (IT[qMass][win.conical_face(i, j)] - IT[qMass][win.conical_face(i, j + 1)]);
      }
    kq.W = W;
    kq.Sr = Sr;
    kq.St = St;
    return Status::Ok();
  }

  const bool tap = opt.audit_boundary;
  // The fault controls below name the middle of the mesh.  In the piece's
  // indices that is the radial face `i_mid`, the column `j_mid`.
  const int i_mid = win.mesh().nr() / 2 - win.i0(), j_mid = win.mesh().ntheta() / 2 - win.j0();
  const bool holds_mid = j_mid >= 0 && j_mid < nt;  // the column is one of the piece's
  if (fault == MeridianFault::boundary_face_omitted && !seam_inner && holds_mid) {
    // Fault control (tests only): one face of the inner boundary is left out
    // of the update and of both ledgers.  Only a check that rebuilds the
    // boundary transfers from upstream data can see it.
    const std::size_t f = win.radial_face(0, j_mid);
    for (int q = 0; q < 5; ++q) IR[q][f] = IRe[q][f] = 0.0;
    for (int q = 0; q < ntag; ++q) IRtag[q][f] = 0.0;
    FbR[f] = FbRe[f] = 0.0;
  }
  // ---- curl of the edge voltages (Faraday, §6) ----------------------------------
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) k->dfr[win.radial_face(i, j)] = -(k->emf[win.edge(i, j + 1)] - k->emf[win.edge(i, j)]);
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j <= nt; ++j) k->dft[win.conical_face(i, j)] = k->emf[win.edge(i + 1, j)] - k->emf[win.edge(i, j)];
  if (fault == MeridianFault::doubled_edge && i_mid >= 0 && i_mid <= nr && holds_mid)  // every piece that stores the face
    k->dfr[win.radial_face(i_mid, j_mid)] -= k->emf[win.edge(i_mid, j_mid + 1)];

  // ---- cell rates: flux differences and sources -----------------------------------
  double dt_min = std::numeric_limits<double>::infinity();
  CompensatedSum src_r, src_t, src_e;              // applied sources (effective ledger)
  CompensatedSum raw_src_r, raw_src_t, raw_src_e;  // sources of the live state alone (raw ledger)
  std::array<CompensatedSum, kQuantities> corr;    // sum over cells of (applied rate - raw rate)
  std::array<CompensatedSum, kQuantities> sec_src; // applied sources inside the fixed sector
  // The end of the fixed sector among the piece's columns: the sector is the
  // columns j < sector.  Below 1 the piece has none of it; above nt it has all
  // of the piece and ends further on.
  const int sector = opt.sector_cells - win.j0();
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = win.cell(i, j);
      const std::size_t rm = win.radial_face(i, j), rp = win.radial_face(i + 1, j);
      const std::size_t tm = win.conical_face(i, j), tp = win.conical_face(i, j + 1);
      const auto diff = [&](int q) { return (IRe[q][rm] - IRe[q][rp]) + (ITe[q][tm] - ITe[q][tp]); };
      k->dmass[c] = diff(qMass);
      k->dpr[c] = diff(qPr);
      k->dpt[c] = diff(qPt);
      k->dlz[c] = diff(qLz);
      k->de[c] = diff(qE);
      for (int q = 0; q < ntag; ++q) k->dtag[q][c] = (IRtag[q][rm] - IRtag[q][rp]) + (ITtag[q][tm] - ITtag[q][tp]);
      // Toroidal flux: d/dt int B_phi dA = -D_r(len_r F_r) - D_theta(len_theta F_theta).
      const double lr_m = win.meridian_length_r_m(i, j), lr_p = win.meridian_length_r_m(i + 1, j), lt = win.meridian_length_theta_m(i);
      k->dfphi[c] = (lr_m * FbRe[rm] - lr_p * FbRe[rp]) + lt * (FbTe[tm] - FbTe[tp]);

      // Sources.  `sr`, `sth`: geometric sources of the live state.  `gr`:
      // gravitational force on the cell, -M <GM/r^2> (momentum keeps
      // -rho grad Phi, v3 §4).  Applied: the same minus their quiet values;
      // the mass difference M - M_quiet times the cell's <GM/r^2> for gravity.
      double sr, sth;
      geometric(i, j, &sr, &sth);
      const double gr = gravity ? -U.mass[c] * grav_cell[i] : 0.0;
      double ar = sr, at = sth;
      if (has_quiet) {
        ar = sr - kq.src_r[c];
        at = sth - kq.src_t[c];
        if (gravity) ar += -(U.mass[c] - quiet.mass[c]) * grav_cell[i];
      } else if (gravity) {
        ar += gr;
      }
      if (fault != MeridianFault::omit_curvature || gravity || has_quiet) {
        k->dpr[c] += ar;
        k->dpt[c] += at;
        src_r.Add(ar);
        src_t.Add(at);
      }
      // Prescribed heating: the same in the live and in the quiet state, so
      // it drops out of the subtracted mode (design A, N11).
      const double heat = opt.heating ? heatW[c] : 0.0;
      const double heat_applied = has_quiet ? 0.0 : heat;
      if (opt.heating && !has_quiet) {
        k->de[c] += heat;
        src_e.Add(heat);
      }
      if (sector > 0 && j < sector) {
        sec_src[qPr].Add(ar);
        sec_src[qPt].Add(at);
        sec_src[qE].Add(heat_applied);
      }

      if (has_quiet) {
        // The unsubtracted operator of the live state, and the correction of
        // the raw ledger (A2 item 5: "Store the reference correction as its
        // own ledger term").
        const auto rawdiff = [&](int q) { return (IR[q][rm] - IR[q][rp]) + (IT[q][tm] - IT[q][tp]); };
        k->raw_dmass[c] = rawdiff(qMass);
        k->raw_dpr[c] = rawdiff(qPr) + (sr + gr);
        k->raw_dpt[c] = rawdiff(qPt) + sth;
        k->raw_dlz[c] = rawdiff(qLz);
        double raw_e = rawdiff(qE);
        if (gravity)
          raw_e += (phi_rface[i] * IR[qMass][rm] - phi_rface[i + 1] * IR[qMass][rp]) + phi_cface[i] * (IT[qMass][tm] - IT[qMass][tp]);
        k->raw_de[c] = raw_e + heat;
        k->raw_dfphi[c] = (lr_m * FbR[rm] - lr_p * FbR[rp]) + lt * (FbT[tm] - FbT[tp]);
        corr[qMass].Add(k->dmass[c] - k->raw_dmass[c]);
        corr[qPr].Add(k->dpr[c] - k->raw_dpr[c]);
        corr[qPt].Add(k->dpt[c] - k->raw_dpt[c]);
        corr[qLz].Add(k->dlz[c] - k->raw_dlz[c]);
        corr[qE].Add(k->de[c] - k->raw_de[c]);
        corr[qFphi].Add(k->dfphi[c] - k->raw_dfphi[c]);
        raw_src_r.Add(sr + gr);
        raw_src_t.Add(sth);
        raw_src_e.Add(heat);
      }

      // Fault controls (tests only), applied to the update and booked nowhere.
      if (fault == MeridianFault::gravity_twice && gravity) {
        // The gravitational work of the applied mass flux, -sum_f F_f (Phi_f - Phi_i)
        // with F_f outward, which the face potential flux already contains.
        k->de[c] += -(IRe[qMass][rp] * (phi_rface[i + 1] - phi_cell[i]) - IRe[qMass][rm] * (phi_rface[i] - phi_cell[i]) +
                      (ITe[qMass][tp] - ITe[qMass][tm]) * (phi_cface[i] - phi_cell[i]));
      }
      if (fault == MeridianFault::mass_correction_twice && has_quiet) k->dmass[c] -= kq.raw_dmass[c];

      // Audit taps: the transfer into the domain that this cell's update just
      // consumed from each of its boundary faces (amps_mhd/meridian_audit.hpp).
      if (tap) {
        if (i == 0 && !seam_inner) {
          for (int q = 0; q < 5; ++q) k->applied[sInner][q][j] = IRe[q][rm];
          k->applied[sInner][qFphi][j] = lr_m * FbRe[rm];
          for (int q = 0; q < ntag; ++q) k->applied[sInner][qFirstTag + q][j] = IRtag[q][rm];
        }
        if (i == nr - 1 && !seam_outer) {
          for (int q = 0; q < 5; ++q) k->applied[sOuter][q][j] = -IRe[q][rp];
          k->applied[sOuter][qFphi][j] = -lr_p * FbRe[rp];
          for (int q = 0; q < ntag; ++q) k->applied[sOuter][qFirstTag + q][j] = -IRtag[q][rp];
        }
        if (j == 0 && !seam_lower) {
          for (int q = 0; q < 5; ++q) k->applied[sLower][q][i] = ITe[q][tm];
          k->applied[sLower][qFphi][i] = lt * FbTe[tm];
          for (int q = 0; q < ntag; ++q) k->applied[sLower][qFirstTag + q][i] = ITtag[q][tm];
        }
        if (j == nt - 1 && !seam_upper) {
          for (int q = 0; q < 5; ++q) k->applied[sUpper][q][i] = -ITe[q][tp];
          k->applied[sUpper][qFphi][i] = -lt * FbTe[tp];
          for (int q = 0; q < ntag; ++q) k->applied[sUpper][qFirstTag + q][i] = -ITtag[q][tp];
        }
      }

      const double sum = win.area_r_m2(i, j) * alphaR[rm] + win.area_r_m2(i + 1, j) * alphaR[rp] +
                         win.area_theta_m2(i, j) * alphaT[tm] + win.area_theta_m2(i, j + 1) * alphaT[tp];
      if (sum > 0.0) dt_min = std::min(dt_min, 2.0 * win.volume_m3(i, j) / sum);
    }
  k->dt_unit = dt_min;
  k->boundary.fill(0.0);
  k->source.fill(0.0);
  k->boundary_abs.fill(0.0);
  k->source_abs.fill(0.0);
  k->source[qPr] = src_r.Value();
  k->source[qPt] = src_t.Value();
  k->source[qE] = src_e.Value();
  k->source_abs[qPr] = src_r.AbsoluteScale();  // sum over the cells of |source|
  k->source_abs[qPt] = src_t.AbsoluteScale();
  k->source_abs[qE] = src_e.AbsoluteScale();
  for (int q = 0; q < kQuantities; ++q) {
    k->sector_source[q] = sec_src[q].Value();
    k->sector_source_abs[q] = sec_src[q].AbsoluteScale();
    k->correction[q] = corr[q].Value();
    k->correction_abs[q] = corr[q].AbsoluteScale();
  }
  if (fault == MeridianFault::reversed_face && i_mid >= 1 && i_mid <= nr && holds_mid) {  // the piece of that cell
    // The low-index cell of one interior radial face adds the flux it should subtract.
    const std::size_t f = win.radial_face(i_mid, j_mid), c = win.cell(i_mid - 1, j_mid);
    k->dmass[c] += 2.0 * IRe[qMass][f];
    k->dpr[c] += 2.0 * IRe[qPr][f];
    k->dpt[c] += 2.0 * IRe[qPt][f];
    k->dlz[c] += 2.0 * IRe[qLz][f];
    k->de[c] += 2.0 * IRe[qE][f];
  }

  // ---- ledger rates: inflow through the non-axis boundaries -----------------------
  // A side that is a seam is no boundary: nothing is booked there.
  // b: effective (applied) fluxes; braw: fluxes of the live state alone, the
  // energy with its potential part.  A tag has only the effective form.
  std::array<CompensatedSum, kQuantities> b, braw, bsec;
  std::array<std::array<CompensatedSum, kQuantities>, 4> bs, bsraw;
  const auto raw_energy_r = [&](std::size_t f, int i_face) { return gravity ? IR[qE][f] + phi_rface[i_face] * IR[qMass][f] : IR[qE][f]; };
  const auto raw_energy_t = [&](std::size_t f, int i) { return gravity ? IT[qE][f] + phi_cface[i] * IT[qMass][f] : IT[qE][f]; };
  const auto book = [&](int side, int q, double eff, double raw, bool in_sector) {
    b[q].Add(eff);
    bs[side][q].Add(eff);
    braw[q].Add(raw);
    bsraw[side][q].Add(raw);
    if (in_sector) bsec[q].Add(eff);
  };
  for (int j = 0; j < nt; ++j) {
    const std::size_t f0 = win.radial_face(0, j), f1 = win.radial_face(nr, j);
    const bool in_sector = sector > 0 && j < sector;
    const bool in = !seam_inner, out = !seam_outer;
    for (int q = 0; q < 5; ++q) {
      if (in) book(sInner, q, IRe[q][f0], q == qE ? raw_energy_r(f0, 0) : IR[q][f0], in_sector);
      if (out) book(sOuter, q, -IRe[q][f1], q == qE ? -raw_energy_r(f1, nr) : -IR[q][f1], in_sector);
    }
    for (int q = 0; q < ntag; ++q) {
      if (in) book(sInner, qFirstTag + q, IRtag[q][f0], IRtag[q][f0], in_sector);
      if (out) book(sOuter, qFirstTag + q, -IRtag[q][f1], -IRtag[q][f1], in_sector);
    }
    if (in) book(sInner, qFphi, win.meridian_length_r_m(0, j) * FbRe[f0], win.meridian_length_r_m(0, j) * FbR[f0], in_sector);
    if (out) book(sOuter, qFphi, -win.meridian_length_r_m(nr, j) * FbRe[f1], -win.meridian_length_r_m(nr, j) * FbR[f1], in_sector);
  }
  for (int i = 0; i < nr; ++i) {
    const std::size_t f0 = win.conical_face(i, 0), f1 = win.conical_face(i, nt);
    const bool low = !seam_lower, up = !seam_upper;
    for (int q = 0; q < 5; ++q) {
      if (low) book(sLower, q, ITe[q][f0], q == qE ? raw_energy_t(f0, i) : IT[q][f0], sector > 0);
      if (up) book(sUpper, q, -ITe[q][f1], q == qE ? -raw_energy_t(f1, i) : -IT[q][f1], false);
    }
    for (int q = 0; q < ntag; ++q) {
      if (low) book(sLower, qFirstTag + q, ITtag[q][f0], ITtag[q][f0], sector > 0);
      if (up) book(sUpper, qFirstTag + q, -ITtag[q][f1], -ITtag[q][f1], false);
    }
    if (low) book(sLower, qFphi, win.meridian_length_theta_m(i) * FbTe[f0], win.meridian_length_theta_m(i) * FbT[f0], sector > 0);
    if (up) book(sUpper, qFphi, -win.meridian_length_theta_m(i) * FbTe[f1], -win.meridian_length_theta_m(i) * FbT[f1], false);
    if (sector > 0 && sector <= nt) {
      // The conical face that closes the fixed sector (an interior face
      // unless the sector is the whole domain): outflow toward +theta.  The
      // piece that owns the face books it, and no other.
      const std::size_t fs = win.conical_face(i, sector);
      for (int q = 0; q < 5; ++q) bsec[q].Add(-ITe[q][fs]);
      for (int q = 0; q < ntag; ++q) bsec[qFirstTag + q].Add(-ITtag[q][fs]);
      bsec[qFphi].Add(-win.meridian_length_theta_m(i) * FbTe[fs]);
    }
  }
  for (int q = 0; q < kQuantities; ++q) {
    k->boundary[q] = b[q].Value();
    k->boundary_abs[q] = b[q].AbsoluteScale();  // sum over the boundary faces of |flux|
    k->sector_boundary[q] = bsec[q].Value();
    k->sector_boundary_abs[q] = bsec[q].AbsoluteScale();
    for (int s = 0; s < 4; ++s) {
      k->side_eff[s][q] = bs[s][q].Value();
      k->side_raw[s][q] = bsraw[s][q].Value();
    }
    if (has_quiet) {
      k->raw_boundary[q] = braw[q].Value();
      k->raw_boundary_abs[q] = braw[q].AbsoluteScale();
    } else {
      // Without a quiet reference the two ledgers coincide.
      k->raw_boundary[q] = k->boundary[q];
      k->raw_boundary_abs[q] = k->boundary_abs[q];
    }
  }
  if (has_quiet) {
    k->raw_source.fill(0.0);
    k->raw_source_abs.fill(0.0);
    k->raw_source[qPr] = raw_src_r.Value();
    k->raw_source[qPt] = raw_src_t.Value();
    k->raw_source[qE] = raw_src_e.Value();
    k->raw_source_abs[qPr] = raw_src_r.AbsoluteScale();
    k->raw_source_abs[qPt] = raw_src_t.AbsoluteScale();
    k->raw_source_abs[qE] = raw_src_e.AbsoluteScale();
  } else {
    k->raw_source = k->source;
    k->raw_source_abs = k->source_abs;
  }

  // ---- kinematic test: the fluid is held fixed ------------------------------------
  if (opt.freeze_fluid) {
    for (std::vector<double>* v : {&k->dmass, &k->dpr, &k->dpt, &k->dlz, &k->de}) std::fill(v->begin(), v->end(), 0.0);
    for (int q = 0; q < ntag; ++q) std::fill(k->dtag[q].begin(), k->dtag[q].end(), 0.0);
    for (int q = 0; q < kQuantities; ++q)
      if (q != qFphi) {
        k->boundary[q] = k->source[q] = k->boundary_abs[q] = k->source_abs[q] = 0.0;
        k->raw_boundary[q] = k->raw_source[q] = k->raw_boundary_abs[q] = k->raw_source_abs[q] = 0.0;
        k->correction[q] = k->correction_abs[q] = 0.0;
        k->sector_boundary[q] = k->sector_source[q] = k->sector_boundary_abs[q] = k->sector_source_abs[q] = 0.0;
        for (int s = 0; s < 4; ++s) k->side_eff[s][q] = k->side_raw[s][q] = 0.0;
      }
  }
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// 4. Initial data and the quiet reference
// ---------------------------------------------------------------------------
// Cell integrals and magnetic fluxes of the problem's initial state
// (quiet_data = false) or of its quiet state: poloidal fluxes from corner
// values of the flux function, cell integrals by Gauss quadrature in the
// volume coordinates, the toroidal flux by quadrature over the section, and
// the stored energy from the mean pressure and the discrete kinetic and
// magnetic energies that Recover uses (plus M Phi_cell with gravity), so that
// recovery returns the mean pressure.  Both states go through this one
// routine, so a problem whose quiet state equals its initial state gets two
// bitwise identical sets of integrals.
//
// In two parts, because the corners on a seam have one owner: CornerFlux asks
// the problem for the flux function at the corners that the piece owns; the
// driver then has the corners of the seams sent; BuildState forms the rest.
// The two pieces at a seam thus form the flux of a seam face from the same
// two numbers.
Status Piece::CornerFlux(bool quiet_data, double start_s) {
  for (int i = rf0; i <= nr; ++i)
    for (int j = cf0; j <= nt; ++j) {
      const auto v = quiet_data ? problem->QuietPsiWb(Corner(start_s, i, j)) : problem->PsiWb(Corner(start_s, i, j));
      if (!v.ok()) return Stop(lCorners, at_edge(i, j), v.error());
      if (!std::isfinite(v.value()))
        return Stop(lCorners, at_edge(i, j),
                    Fail(Code::invalid_input, "Create", "the flux function is not finite at a corner", at_edge(i, j)));
      psi[win.edge(i, j)] = v.value();
    }
  return Status::Ok();
}

Status Piece::BuildState(bool quiet_data, double start_s, MeridianSolution* out) {
  const char* op = "Create";
  const double gm1 = opt.face.gamma - 1.0, mu0 = opt.face.mu0;
  for (std::vector<double>* v : {&out->mass, &out->pr, &out->ptheta, &out->lz, &out->etot}) v->assign(win.cells(), 0.0);
  for (int q = 0; q < ntag; ++q) out->tag_mass[q].assign(win.cells(), 0.0);
  out->fluxes.flux_r.assign(win.radial_faces(), 0.0);
  out->fluxes.flux_theta.assign(win.conical_faces(), 0.0);
  out->fluxes.flux_phi.assign(win.cells(), 0.0);

  // ---- poloidal fluxes from corner values of the flux function ------------------
  // The checks along an angular boundary run over j first, then over i.
  const auto along = [&](int i, int j) { return static_cast<std::int64_t>(j + win.j0()) * win.mesh().nr() + (i + win.i0()); };
  for (int j = 0; j <= nt; ++j) {
    if (!axis_face(j)) continue;
    for (int i = 0; i < nr; ++i)
      if (psi[win.edge(i + 1, j)] != psi[win.edge(i, j)])
        return Stop(lCornersAxis, along(i, j),
                    Fail(Code::invalid_input, op, "the flux function varies along the axis: a collapsed face would carry flux",
                         at_conical_face(i, j)));
  }
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) out->fluxes.flux_r[win.radial_face(i, j)] = psi[win.edge(i, j + 1)] - psi[win.edge(i, j)];
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j <= nt; ++j) out->fluxes.flux_theta[win.conical_face(i, j)] = -(psi[win.edge(i + 1, j)] - psi[win.edge(i, j)]);
  // A mirror wall carries no normal magnetic flux (header, kind reflect).
  for (int j = 0; j <= nt; ++j) {
    if (!wall_face(j)) continue;
    for (int i = 0; i < nr; ++i)
      if (out->fluxes.flux_theta[win.conical_face(i, j)] != 0.0)
        return Stop(lCornersWall, along(i, j),
                    Fail(Code::invalid_input, op, "magnetic flux crosses a mirror wall (kind reflect needs exactly zero normal flux)",
                         at_conical_face(i, j)));
  }

  // ---- cell integrals by n x n Gauss quadrature ---------------------------------
  // Radially the rule is applied on panels: the whole cell, or its parts
  // between the breakpoints the problem declares (MeridianProblem::
  // RadialBreakpoints).  A panel [ra, rb] carries the share of the cell's
  // volume (r^3 difference; width on the slab) for the volume integrals and
  // the share of its radial width for the section integral.  A cell without a
  // breakpoint is one panel with both shares exactly 1, so its sums are the
  // same operations as without the hook.
  const int n = opt.quadrature_points;
  const double* GX = n == 3 ? kGauss3X : kGauss5X;
  const double* GW = n == 3 ? kGauss3W : kGauss5W;
  const double* r = win.r_face_m();
  const double* th = win.theta_face_rad();
  std::vector<double> breaks = problem->RadialBreakpoints();
  for (double x : breaks)
    if (!std::isfinite(x)) return Stop(lCells, -1, Fail(Code::invalid_input, op, "a radial breakpoint of the problem is not finite"));
  std::sort(breaks.begin(), breaks.end());
  std::vector<double> panel;  // panel edges of the current radial cell
  for (int i = 0; i < nr; ++i) {
    panel.assign(1, r[i]);
    for (double x : breaks)
      if (x > panel.back() && x < r[i + 1]) panel.push_back(x);
    panel.push_back(r[i + 1]);
    const int panels = static_cast<int>(panel.size()) - 1;
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = win.cell(i, j);
      const std::int64_t c_mesh = at_cell(i, j);
      const double V = win.volume_m3(i, j);
      double mass = 0.0, pr = 0.0, pt = 0.0, lz = 0.0, pbar = 0.0, fphi = 0.0;
      std::array<double, kMeridianMaxTags> tag{};
      for (int k = 0; k < panels; ++k) {
        const double ra = panel[k], rb = panel[k + 1];
        double vshare = 1.0, sshare = 1.0;
        if (panels > 1) {
          sshare = (rb - ra) / (r[i + 1] - r[i]);
          vshare = sph() ? (rb * rb * rb - ra * ra * ra) / (r[i + 1] * r[i + 1] * r[i + 1] - r[i] * r[i] * r[i]) : sshare;
        }
        for (int a = 0; a < n; ++a)
          for (int b = 0; b < n; ++b) {
            // (1) Volume-weighted node: uniform in the volume coordinates
            //     r^3/3 and -cos(theta) (in x and y on the slab).
            double x1, x2;
            if (sph()) {
              const double r3 = ra * ra * ra + GX[a] * (rb * rb * rb - ra * ra * ra);
              x1 = std::cbrt(r3);
              // theta from 1 - cos(theta) (northern cells) or 1 + cos(theta)
              // (southern cells), both formed without cancellation.
              const double deta = win.eta_width(j);
              if (th[j] + th[j + 1] <= kPi) {
                const double sh = std::sin(0.5 * th[j]);
                x2 = 2.0 * std::asin(std::sqrt(0.5 * (2.0 * sh * sh + GX[b] * deta)));
              } else {
                const double chh = std::cos(0.5 * th[j + 1]);
                x2 = kPi - 2.0 * std::asin(std::sqrt(0.5 * (2.0 * chh * chh + (1.0 - GX[b]) * deta)));
              }
            } else {
              x1 = ra + GX[a] * (rb - ra);
              x2 = th[j] + GX[b] * (th[j + 1] - th[j]);
            }
            const MeridianPoint at = Point(start_s, x1, x2);
            const auto s = ProblemState(at, quiet_data);
            if (!s.ok()) return Stop(lCells, c_mesh, s.error());
            const MeridianState& q = s.value();
            if (!(q.rho > 0.0 && q.p > 0.0) || !std::isfinite(q.rho) || !std::isfinite(q.p) || !Finite(q.v) || !Finite(q.B))
              return Stop(lCells, c_mesh,
                          Fail(Code::invalid_input, op,
                               quiet_data ? "the quiet state is not admissible (rho, p > 0, finite)"
                                          : "the initial state is not admissible (rho, p > 0, finite)",
                               c_mesh));
            const double w0 = GW[a] * GW[b];
            const double w = w0 * vshare;  // times exactly 1 in a cell of one panel
            mass += w * q.rho;
            pr += w * q.rho * q.v.x;
            pt += w * q.rho * q.v.y;
            lz += w * q.rho * at.R_m * q.v.z;
            pbar += w * q.p;
            for (int m = 0; m < ntag; ++m) {
              if (!(q.fraction[m] >= 0.0 && q.fraction[m] <= 1.0))
                return Stop(lCells, c_mesh, Fail(Code::invalid_input, op, "a tag fraction lies outside [0, 1]", c_mesh));
              tag[m] += w * q.rho * q.fraction[m];
            }
            // (2) Section node for the toroidal flux, int B_phi dA_phi with
            //     dA_phi = r dr dtheta (dx dy on the slab): uniform in r and theta.
            const double y1 = ra + GX[a] * (rb - ra), y2 = th[j] + GX[b] * (th[j + 1] - th[j]);
            const auto sb = ProblemState(Point(start_s, y1, y2), quiet_data);
            if (!sb.ok()) return Stop(lCells, c_mesh, sb.error());
            if (!std::isfinite(sb.value().B.z))
              return Stop(lCells, c_mesh, Fail(Code::invalid_input, op, "non-finite toroidal field", c_mesh));
            fphi += w0 * sshare * (sph() ? y1 : 1.0) * sb.value().B.z;
          }
      }
      out->mass[c] = V * mass;
      out->pr[c] = V * pr;
      out->ptheta[c] = V * pt;
      out->lz[c] = V * lz;
      for (int m = 0; m < ntag; ++m) out->tag_mass[m][c] = V * tag[m];
      out->fluxes.flux_phi[c] = fphi * (r[i + 1] - r[i]) * (th[j + 1] - th[j]);
      // Stored energy from the mean pressure and the discrete kinetic and
      // magnetic energies used by Recover, so that recovery returns `pbar`.
      double br, bt, be;
      CellField(out->fluxes, i, j, &br, &bt, &be);
      const double R2 = win.mean_lever_arm2_m2(i, j), M = out->mass[c];
      const double ke = (out->pr[c] * out->pr[c] + out->ptheta[c] * out->ptheta[c]) / (2.0 * M) + out->lz[c] * out->lz[c] / (2.0 * M * R2);
      const double me = V * (br * br + bt * bt + be * be * R2) / (2.0 * mu0);
      out->etot[c] = V * pbar / gm1 + ke + me;
      // With gravity the stored energy is the combined energy: the potential
      // energy of the cell is its mass times the ONE cell potential moment.
      if (gravity) out->etot[c] += M * phi_cell[i];
    }
  }
  return Status::Ok();
}

// Matched columns carry radial flow and radial field only (v3 §2).
Status Piece::CheckColumnData() {
  const auto all_zero = [](const std::vector<double>& v) {
    for (double x : v)
      if (x != 0.0) return false;
    return true;
  };
  for (const MeridianSolution* u : {&sol, &quiet})
    if (!all_zero(u->ptheta) || !all_zero(u->lz) || !all_zero(u->fluxes.flux_theta) || !all_zero(u->fluxes.flux_phi))
      return Stop(lColumnData, 0,
                  Fail(Code::invalid_input, "Create",
                       "column mode needs data with purely radial flow and field (no polar or azimuthal momentum or magnetic flux)"));
  return Status::Ok();
}

// Reference of the drift measure: the signed flux sum and the unsigned
// scale of every cell of the start state.  Both are functions of the
// problem's data, so a restart recomputes them here.
void Piece::StartDriftMeasure() {
  edge_abs_Wb.assign(win.edges(), 0.0);
  cell_sum0_Wb.assign(win.cells(), 0.0);
  cell_scale0_Wb.assign(win.cells(), 0.0);
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = win.cell(i, j);
      cell_sum0_Wb[c] = CellFluxSum(win, sol.fluxes, i, j);
      cell_scale0_Wb[c] = std::fabs(sol.fluxes.flux_r[win.radial_face(i, j)]) + std::fabs(sol.fluxes.flux_r[win.radial_face(i + 1, j)]) +
                          std::fabs(sol.fluxes.flux_theta[win.conical_face(i, j)]) +
                          std::fabs(sol.fluxes.flux_theta[win.conical_face(i, j + 1)]);
    }
}

Status MeridianSolver::Impl::Initialize(double start) {
  const char* op = "Create";
  if (!std::isfinite(start)) return Fail(Code::invalid_input, op, "the start time is not finite");
  start_s = start;
  Status st;
  for (bool quiet_data : {false, true}) {
    MeridianSolution Piece::*const into = quiet_data ? &Piece::quiet : &Piece::sol;
    Run([&](Piece& p) { return p.CornerFlux(quiet_data, start_s); });
    transport->Exchange(MeridianExchange::flux_function);
    Run([&](Piece& p) { return p.BuildState(quiet_data, start_s, &(p.*into)); });
    st = Settle();
    if (!st.ok()) return st;
    for (auto& p : pieces) {
      ((*p).*into).time_s = start_s;
      ((*p).*into).generation = 0;
    }
  }
  for (auto& p : pieces) std::vector<double>().swap(p->psi);  // not needed any more
  if (opt.fault == MeridianFault::quiet_from_perturbed) {
    // Fault control (tests only): the reference is the initial state, so an
    // initial perturbation becomes part of what is subtracted.
    for (auto& p : pieces) p->quiet = p->sol;
  }
  if (opt.transport == MeridianTransport::columns) {
    Run([](Piece& p) { return p.CheckColumnData(); });
    st = Settle();
    if (!st.ok()) return st;
  }
  for (auto& p : pieces) {
    p->stageY = p->sol;
    p->stageZ = p->sol;
  }
  SetClock(start_s, 0);
  nothing_quiet = nothing;
  StateChanged();
  const Inventory& start_sums = Now();
  initial_total = start_sums.total;
  initial_gross = start_sums.gross;
  sector_initial_total = start_sums.sector_total;
  sector_initial_gross = start_sums.sector_gross;
  if (layout.pieces() == 1) {
    quiet_total = InventoryOf(Held(&Piece::quiet)).total;
  } else {
    MeridianSolution whole = GatherSolution(&Piece::quiet);
    quiet_total = InventoryOf(whole).total;
    if (!group) whole_quiet = std::move(whole);
  }

  // The operator of the quiet state, evaluated once with the quiet boundary
  // data (design A, N11: "The reference operator K_q is evaluated from it
  // once, with those callbacks").  A restart rebuilds it here from the
  // problem's data, never from the checkpoint's disturbed state.
  if (opt.subtract_equilibrium) {
    st = Evaluate(&Piece::quiet, start_s, &Piece::k0, true);
    if (!st.ok()) return st;
  }
  // The operator of the initial state: validates it and sets the first CFL
  // bound.
  st = Evaluate(&Piece::sol, start_s, &Piece::k0);
  if (!st.ok()) return st;
  std::vector<Extremes> extremes(static_cast<std::size_t>(layout.pieces()));
  for (auto& p : pieces) {
    extremes[static_cast<std::size_t>(p->number)] = {p->k0.min_rho, p->k0.min_p, p->k0.min_frac,
                                                     MeasureFluxImbalance(p->win, p->sol.fluxes).max_relative, 0.0};
    p->StartDriftMeasure();
  }
  ShareBlocks(&extremes);
  counters.min_rho = extremes.front().min_rho;
  counters.min_p = extremes.front().min_p;
  counters.min_internal_fraction = extremes.front().min_fraction;
  counters.max_flux_imbalance = 0.0;
  for (const Extremes& e : extremes) {
    counters.min_rho = std::min(counters.min_rho, e.min_rho);
    counters.min_p = std::min(counters.min_p, e.min_p);
    counters.min_internal_fraction = std::min(counters.min_internal_fraction, e.min_fraction);
    counters.max_flux_imbalance = std::max(counters.max_flux_imbalance, e.flux_imbalance);
  }
  counters.max_flux_drift = 0.0;
  if (opt.fault == MeridianFault::stale_cell_field) {
    // Fault control (tests only): remember the fluxes of the start state.
    for (auto& p : pieces) {
      p->stale_fluxes = p->sol.fluxes;
      p->stale_ready = true;
    }
  }
  audit.Reset(mesh.nr(), mesh.ntheta(), opt.tags, opt.audit_boundary);
  last_step_valid = false;
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// 5. Time stepping, ledgers and accessors
// ---------------------------------------------------------------------------
CompensatedSum MeridianSolver::Impl::CellSum(const std::vector<double>& whole, int j_end, bool absolute) const {
  CompensatedSum total;
  const int nt = mesh.ntheta();
  for (int i = 0; i < mesh.nr(); ++i) {
    const double* row = whole.data() + Offset(i, 0, nt);
    for (int j = 0; j < j_end; ++j) total.Add(absolute ? std::fabs(row[j]) : row[j]);
  }
  return total;
}

// The root sums, because it has the cells of the mesh in their order.
MeridianSolver::Impl::Inventory MeridianSolver::Impl::InventoryOf(const MeridianSolution& whole) const {
  Inventory out;
  if (Root())
    for (int q = 0; q < qFirstTag + opt.tags; ++q) {
      const std::vector<double>& cells = StateArray(whole, StateArrayOf(q));
      out.total[q] = CellSum(cells, mesh.ntheta()).Value();
      out.gross[q] = CellSum(cells, mesh.ntheta(), true).Value();
      if (opt.sector_cells == 0) continue;
      out.sector_total[q] = CellSum(cells, opt.sector_cells).Value();
      out.sector_gross[q] = CellSum(cells, opt.sector_cells, true).Value();
    }
  static_assert(std::is_trivially_copyable<Inventory>::value, "an inventory is sent as bytes");
  if (group) group->Broadcast(0, &out, sizeof out);
  return out;
}

const MeridianSolver::Impl::Inventory& MeridianSolver::Impl::Now() const {
  if (!now_fresh) {
    now_sums = InventoryOf(Whole());
    now_fresh = true;
  }
  return now_sums;
}

MeridianSolution MeridianSolver::Impl::GatherSolution(const MeridianSolution Piece::*U) const {
  MeridianSolution out;
  if (pieces.empty()) return out;
  out.time_s = ((*pieces.front()).*U).time_s;
  out.generation = ((*pieces.front()).*U).generation;
  for (int n = 0; n < kStateArrays + opt.tags; ++n)
    StateArray(out, n) = Gather(StateShape(n), [&](const Piece& p) -> const std::vector<double>& { return StateArray(p.*U, n); });
  return out;
}

const MeridianSolution& MeridianSolver::Impl::Whole() const {
  if (layout.pieces() == 1 && !pieces.empty()) return pieces.front()->sol;
  if (!whole_fresh) {
    whole_sol = GatherSolution(&Piece::sol);
    whole_fresh = true;
  }
  return whole_sol;
}

const MeridianSolution& MeridianSolver::Impl::Held(const MeridianSolution Piece::*U) const {
  const bool quiet = U == &Piece::quiet;
  if (pieces.empty()) return quiet ? nothing_quiet : nothing;
  if (pieces.size() == 1) return (*pieces.front()).*U;
  return quiet ? whole_quiet : Whole();  // several pieces in one process, without a group
}

// Partial sums of the pieces, added in the order of the pieces with a
// compensated sum (PARALLELIZATION_PROPOSAL_v1.md, Section 4.7).  With one
// piece its sums are the answer as they stand.
LedgerRates MeridianSolver::Impl::MergedRates(const std::vector<StepShare>& shares, int stage) {
  if (shares.size() == 1) return shares.front().stage[stage];
  LedgerRates out;
  const auto merge = [&](auto line) {  // line(rates) is one of the arrays of sums
    for (int q = 0; q < kQuantities; ++q) {
      CompensatedSum total;
      for (const StepShare& share : shares) total.Add(line(share.stage[stage])[q]);
      line(out)[q] = total.Value();
    }
  };
  for (std::array<double, kQuantities> LedgerRates::*m :
       {&LedgerRates::boundary, &LedgerRates::source, &LedgerRates::boundary_abs, &LedgerRates::source_abs, &LedgerRates::raw_boundary,
        &LedgerRates::raw_source, &LedgerRates::correction, &LedgerRates::raw_boundary_abs, &LedgerRates::raw_source_abs,
        &LedgerRates::correction_abs, &LedgerRates::sector_boundary, &LedgerRates::sector_source, &LedgerRates::sector_boundary_abs,
        &LedgerRates::sector_source_abs})
    merge([m](auto& rates) -> auto& { return rates.*m; });
  for (int side = 0; side < 4; ++side) {
    merge([side](auto& rates) -> auto& { return rates.side_eff[side]; });
    merge([side](auto& rates) -> auto& { return rates.side_raw[side]; });
  }
  return out;
}

const MeridianBoundaryAudit::Entries& MeridianSolver::Impl::AppliedEntries(const Rates Piece::*k, MeridianBoundaryAudit::Entries* room) const {
  if (layout.pieces() == 1 && !group) return ((*pieces.front()).*k).applied;
  for (int side = 0; side < 4; ++side)
    for (int q = 0; q < kQuantities; ++q) {
      std::vector<double>& whole = (*room)[side][q];
      whole.assign(static_cast<std::size_t>(side == sInner || side == sOuter ? mesh.ntheta() : mesh.nr()), 0.0);
      for (const auto& p : pieces) {
        const SidePart part = SideOf(p->number, side);
        if (part.touches) std::copy_n(((*p).*k).applied[side][q].begin(), part.count, whole.begin() + part.first);
      }
    }
  return *room;
}

MeridianSolver::Impl::SidePart MeridianSolver::Impl::SideOf(int n, int side) const {
  const Extent e = ExtentOf(n, Shape::cell);
  switch (side) {
    case sInner: return {layout.radial_part(n) == 0, e.j0, e.columns};
    case sOuter: return {layout.radial_part(n) == layout.pr() - 1, e.j0, e.columns};
    case sLower: return {layout.angular_part(n) == 0, e.i0, e.rows};
    default: return {layout.angular_part(n) == layout.ptheta() - 1, e.i0, e.rows};
  }
}

void MeridianSolver::Impl::ShareEntries(const std::vector<MeridianBoundaryAudit::Entries*>& sets) const {
  if (!group) return;
  // The values of piece n, one after the other; a quantity that the audit does
  // not use has no values.
  const auto each_part = [&](int n, auto work) {
    for (MeridianBoundaryAudit::Entries* set : sets)
      for (int side = 0; side < 4; ++side) {
        const SidePart part = SideOf(n, side);
        if (!part.touches) continue;
        for (std::vector<double>& values : (*set)[side])
          if (!values.empty()) work(values.data() + part.first, static_cast<std::size_t>(part.count));
      }
  };
  std::size_t longest = 0;  // the blocks have one size
  for (int n = 0; n < layout.pieces(); ++n) {
    std::size_t length = 0;
    each_part(n, [&](double*, std::size_t count) { length += count; });
    longest = std::max(longest, length);
  }
  if (longest == 0) return;
  std::vector<double> blocks(longest * static_cast<std::size_t>(layout.pieces()));
  if (!pieces.empty()) {
    double* to = blocks.data() + longest * static_cast<std::size_t>(Me());
    each_part(Me(), [&](double* values, std::size_t count) { to = std::copy_n(values, count, to); });
  }
  group->ShareWithAll(blocks.data(), longest * sizeof(double), layout.pieces());
  for (int n = 0; n < layout.pieces(); ++n) {
    const double* from = blocks.data() + longest * static_cast<std::size_t>(n);
    each_part(n, [&](double* values, std::size_t count) {
      std::copy_n(from, count, values);
      from += count;
    });
  }
}

// Largest drift of a cell's signed flux sum of the accepted state, by the
// normalization of proposal section 11 ("compare the signed flux sum against
// its initial value, scaled by the initial sum of absolute face fluxes plus
// cumulative absolute time-integrated edge contributions with incidence
// multiplicity ... An identically zero scale requires exact zero residual").
// Every edge of a cell enters two of its faces, hence the factor 2.  The
// ratio cannot exceed 1 in exact arithmetic; 1 is recorded for a changed sum
// on a zero scale.
//
// Binary64 underflow.  At the outermost reach of the numerical tail of a
// compact field the fluxes of a cell are subnormal numbers (below the
// smallest normal number, 2.2e-308).  There binary64 has no relative
// precision: one rounding is 4.9e-324 whatever the operand, and the scale
// above can itself round to zero.  Neither a relative gate nor the exact-zero
// rule can be evaluated on such numbers, so a change of the signed sum below
// kFluxUnderflowWb is counted as zero.  Any flux of a calculation is hundreds
// of orders of magnitude larger; the instantaneous gate (imbalance against
// the mesh scale) is unaffected.  DECISIONS.md item 26.
constexpr double kFluxUnderflowWb = std::numeric_limits<double>::min();  // smallest normal binary64 number, read as Wb

double Piece::FluxDrift() const {
  double worst = 0.0;
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = win.cell(i, j);
      const double change = std::fabs(CellFluxSum(win, sol.fluxes, i, j) - cell_sum0_Wb[c]);
      if (change < kFluxUnderflowWb) continue;  // underflow range: counted as zero (see above)
      const double scale = cell_scale0_Wb[c] + 2.0 * (edge_abs_Wb[win.edge(i, j)] + edge_abs_Wb[win.edge(i + 1, j)] +
                                                      edge_abs_Wb[win.edge(i, j + 1)] + edge_abs_Wb[win.edge(i + 1, j + 1)]);
      if (scale > 0.0)
        worst = std::fmax(worst, change / scale);
      else if (change != 0.0)
        worst = std::fmax(worst, 1.0);
    }
  return worst;
}

// out = a + dt * k, with k the APPLIED rates.  `out` must already have the
// right shapes.  (Until 20 December 2026 a stored rate was subtracted here,
// cell by cell; the quiet reference now enters at the faces, in Evaluate.)
void Piece::Combine(const MeridianSolution& a, double dt, const Rates& k, MeridianSolution* out) const {
  const auto axpy = [&](const std::vector<double>& x, const std::vector<double>& d, std::vector<double>& y) {
    const std::size_t n = x.size();
    for (std::size_t m = 0; m < n; ++m) y[m] = x[m] + dt * d[m];
  };
  axpy(a.mass, k.dmass, out->mass);
  axpy(a.pr, k.dpr, out->pr);
  axpy(a.ptheta, k.dpt, out->ptheta);
  axpy(a.lz, k.dlz, out->lz);
  axpy(a.etot, k.de, out->etot);
  for (int q = 0; q < ntag; ++q) axpy(a.tag_mass[q], k.dtag[q], out->tag_mass[q]);
  axpy(a.fluxes.flux_r, k.dfr, out->fluxes.flux_r);
  axpy(a.fluxes.flux_theta, k.dft, out->fluxes.flux_theta);
  axpy(a.fluxes.flux_phi, k.dfphi, out->fluxes.flux_phi);
}

// The view of one stage for the boundary audit: the padded primitives and
// slopes that the stage's faces were built from (they are still in the work
// arrays right after Evaluate), the stage's magnetic fluxes, and the same of
// the quiet state.
MeridianAuditStage MeridianSolver::Impl::AuditView(const Piece& p, const MeridianSolution& U, double t) const {
  MeridianAuditStage v;
  v.window = p.win;
  v.problem = problem.get();
  v.options = &opt;
  v.time_s = t;
  v.start_s = start_s;
  v.ghost = G;
  v.nv = p.nv;
  v.tags = p.ntag;
  v.W = p.W.data();
  v.Sr = p.Sr.data();
  v.St = p.St.data();
  v.fluxes = &U.fluxes;
  if (p.has_quiet) {
    v.Wq = p.kq.W.data();
    v.Srq = p.kq.Sr.data();
    v.Stq = p.kq.St.data();
    v.quiet_fluxes = &p.quiet.fluxes;
  }
  v.rf = p.rf.data();
  v.rc = p.rc.data();
  v.rcf = p.rcf.data();
  v.tf = p.tf.data();
  v.tc = p.tc.data();
  v.phi_rface = p.phi_rface.data();
  v.phi_cface = p.phi_cface.data();
  return v;
}

// Every piece rebuilds the transfers through its part of the boundary.
Status MeridianSolver::Impl::AuditStage(int stage, const MeridianSolution Piece::*U, double t) {
  Run([&](Piece& p) -> Status {
    std::int64_t at = 0;
    const Status st = audit.Stage(stage, AuditView(p, p.*U, t), &at);
    return st.ok() ? st : Status(p.Stop(lAudit, at, st.error()));
  });
  return Settle();
}

Status MeridianSolver::Impl::Plan(double* dt_cfl) {
  // Stage 1 on the accepted state.  It does not depend on dt, so it is
  // computed once per step.  A failure here means the accepted state itself
  // is invalid, which no retry can cure.
  Status st = Evaluate(&Piece::sol, Time(), &Piece::k0);
  if (!st.ok()) return st;
  const double bound = opt.cfl * dt_unit;
  if (!(bound > 0.0) || !std::isfinite(bound)) return Fail(Code::nonphysical, "Step", "no positive time-step bound");
  if (opt.audit_boundary) {
    st = AuditStage(0, &Piece::sol, Time());
    if (!st.ok()) return st;
  }
  *dt_cfl = bound;
  return Status::Ok();
}

Status MeridianSolver::Impl::Attempt(double dt, int attempt, bool* rejected, Error* why) {
  const char* op = "Step";
  *rejected = false;
  // Planning and admissibility, as in the qualified planar column
  // (src/planar_column.cpp): the step is planned with the configured CFL
  // number on the wave speeds of the accepted state; a stage is rejected when
  // its own cellwise Courant number  dt sum(A alpha) / (2 V)  exceeds the
  // forward-Euler admissibility limit, 1 for piecewise-constant data and 1/2
  // for limited linear data.
  const double stage_limit = opt.order == 1 ? 1.0 : 0.5;
  const double t1 = Time() + dt;
  if (!(t1 > Time())) return Fail(Code::exhausted, op, "the time step has no representable duration");
  for (auto& p : pieces) p->Combine(p->sol, dt, p->k0, &p->stageY);  // Y = U + dt K0
  Status st = Evaluate(&Piece::stageY, t1, &Piece::k1);
  if (!st.ok()) {
    // Invalid input, a missing capability and an incoming characteristic at
    // an outflow boundary (no external data, v3 §8) are not cured by a
    // smaller step: they end the step with the accepted state unchanged.
    const Code c = st.error().code;
    if (c == Code::invalid_input || c == Code::unsupported || c == Code::missing_coverage) return st;
    *rejected = true;
    *why = st.error();
    return Status::Ok();
  }
  if (!(dt <= stage_limit * dt_unit)) {
    // §7: the bound is rechecked with the wave speeds of the second stage.
    *rejected = true;
    *why = Fail(Code::retry_step, op, "the stage Courant number exceeds the admissibility limit in the second stage");
    return Status::Ok();
  }
  if (opt.stage_fault) {
    // Test fixture hook: the trial arrays are written, the parent is not.
    // It is asked once, on the root, whatever the number of pieces.
    std::uint8_t injected = Root() && opt.stage_fault(attempt, dt) ? 1 : 0;
    if (group) group->Broadcast(0, &injected, sizeof injected);
    if (injected != 0) {
      *rejected = true;
      *why = Fail(Code::retry_step, op, "injected fault (test hook)");
      return Status::Ok();
    }
  }
  if (opt.audit_boundary) {
    // The work arrays still hold the second stage: rebuild its boundary
    // transfers now, before the candidate is recovered into them.
    st = AuditStage(1, &Piece::stageY, t1);
    if (!st.ok()) return st;
  }
  for (auto& p : pieces) p->FormCandidate(dt);
  Run([](Piece& p) { return p.CheckCandidate(); });
  st = Settle();
  if (!st.ok()) {
    *rejected = true;
    *why = st.error();
  }
  return Status::Ok();
}

// Z = (U + Y + dt K1) / 2.
void Piece::FormCandidate(double dt) {
  Combine(stageY, dt, k1, &stageZ);
  const auto half = [](const std::vector<double>& u, std::vector<double>& z) {
    for (std::size_t m = 0; m < u.size(); ++m) z[m] = 0.5 * (u[m] + z[m]);
  };
  for (int n = 0; n < kStateArrays + ntag; ++n) half(StateArray(sol, n), StateArray(stageZ, n));
}

Status Piece::CheckCandidate() {
  Status st = Recover(stageZ, &check);
  if (!st.ok()) return st;
  // Tag fractions must stay in [0, 1]; nothing is clipped (§7).
  for (int q = 0; q < ntag; ++q)
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        const std::size_t c = win.cell(i, j);
        const double f = stageZ.tag_mass[q][c] / stageZ.mass[c];
        if (!(f >= -1e-13 && f <= 1.0 + 1e-13))
          return Stop(lTagRange, static_cast<std::int64_t>(q) * static_cast<std::int64_t>(win.mesh().cells()) + at_cell(i, j),
                      Fail(Code::nonphysical, "Step", "a tag fraction left [0, 1]", at_cell(i, j)));
      }
  return Status::Ok();
}

// The candidate becomes the accepted state of the piece.
void Piece::Accept(double dt, double time_after) {
  for (int n = 0; n < kStateArrays + ntag; ++n) std::swap(StateArray(sol, n), StateArray(stageZ, n));
  sol.time_s = time_after;
  ++sol.generation;
  // Scale of the flux drift (section 11): the absolute time-integrated
  // voltage of every edge in this step, with the Runge-Kutta weights.
  for (std::size_t e = 0; e < edge_abs_Wb.size(); ++e) edge_abs_Wb[e] += 0.5 * dt * (std::fabs(k0.emf[e]) + std::fabs(k1.emf[e]));
  if (opt.record_step_fluxes) {
    const auto mix = [&](const std::vector<double>& a, const std::vector<double>& b, std::vector<double>& out) {
      for (std::size_t m = 0; m < out.size(); ++m) out[m] = 0.5 * dt * (a[m] + b[m]);
    };
    mix(k0.rec_mass_r, k1.rec_mass_r, last_step.mass_r);
    mix(k0.rec_mass_t, k1.rec_mass_t, last_step.mass_theta);
    mix(k0.rec_ref_r, k1.rec_ref_r, last_step.reference_mass_r);
    mix(k0.rec_ref_t, k1.rec_ref_t, last_step.reference_mass_theta);
    mix(k0.rec_e_r, k1.rec_e_r, last_step.fluid_energy_r);
    mix(k0.rec_e_t, k1.rec_e_t, last_step.fluid_energy_theta);
    for (std::size_t c = 0; c < last_step.heating_J.size(); ++c) last_step.heating_J[c] = (opt.heating && !has_quiet) ? dt * heatW[c] : 0.0;
    last_step.dt_s = dt;
    last_step.generation = sol.generation;
  }
}

// Commit: the candidate is accepted on every piece, then the ledgers and the
// counters are booked.
void MeridianSolver::Impl::Commit(double dt, double time_after) {
  for (auto& p : pieces) p->Accept(dt, time_after);
  SetClock(time_after, generation + 1);
  StateChanged();
  // What the books need of every piece.  Each face, edge and cell is counted
  // by the piece that owns it.
  std::vector<StepShare> shares(static_cast<std::size_t>(layout.pieces()));
  for (const auto& piece : pieces) {
    const Piece& p = *piece;
    StepShare& share = shares[static_cast<std::size_t>(p.number)];
    share.stage[0] = p.k0;
    share.stage[1] = p.k1;
    share.counts = {p.k0.face_solves + p.k1.face_solves,
                    p.k0.fallbacks + p.k1.fallbacks,
                    p.k0.degenerate + p.k1.degenerate,
                    p.k0.hll_edges + p.k1.hll_edges,
                    p.k0.shock_cells + p.k1.shock_cells,
                    p.k0.shock_faces + p.k1.shock_faces,
                    p.k0.slope_reductions + p.k1.slope_reductions};
    share.extremes = {p.check.min_rho, p.check.min_p, p.check.min_frac, MeasureFluxImbalance(p.win, p.sol.fluxes).max_relative, p.FluxDrift()};
  }
  ShareBlocks(&shares);
  const LedgerRates a = MergedRates(shares, 0), b = MergedRates(shares, 1);  // the two stages
  std::array<double, kQuantities> boundary_increment{};
  for (int q = 0; q < kQuantities; ++q) {
    // The net increment of the accepted step, and for the scale the
    // same combination of the unsigned operands (DECISIONS.md item 25).
    boundary_increment[q] = 0.5 * dt * (a.boundary[q] + b.boundary[q]);
    acc_boundary[q].AddWithScale(boundary_increment[q], 0.5 * dt * (a.boundary_abs[q] + b.boundary_abs[q]));
    acc_source[q].AddWithScale(0.5 * dt * (a.source[q] + b.source[q]), 0.5 * dt * (a.source_abs[q] + b.source_abs[q]));
    acc_raw_boundary[q].AddWithScale(0.5 * dt * (a.raw_boundary[q] + b.raw_boundary[q]),
                                     0.5 * dt * (a.raw_boundary_abs[q] + b.raw_boundary_abs[q]));
    acc_raw_source[q].AddWithScale(0.5 * dt * (a.raw_source[q] + b.raw_source[q]), 0.5 * dt * (a.raw_source_abs[q] + b.raw_source_abs[q]));
    acc_corr[q].AddWithScale(0.5 * dt * (a.correction[q] + b.correction[q]), 0.5 * dt * (a.correction_abs[q] + b.correction_abs[q]));
    if (opt.sector_cells > 0) {
      acc_sec_boundary[q].AddWithScale(0.5 * dt * (a.sector_boundary[q] + b.sector_boundary[q]),
                                       0.5 * dt * (a.sector_boundary_abs[q] + b.sector_boundary_abs[q]));
      acc_sec_source[q].AddWithScale(0.5 * dt * (a.sector_source[q] + b.sector_source[q]),
                                     0.5 * dt * (a.sector_source_abs[q] + b.sector_source_abs[q]));
    }
    for (int s = 0; s < 4; ++s) {
      acc_side_eff[s][q].Add(0.5 * dt * (a.side_eff[s][q] + b.side_eff[s][q]));
      acc_side_raw[s][q].Add(0.5 * dt * (a.side_raw[s][q] + b.side_raw[s][q]));
    }
  }
  // The prescribed heating does not depend on the state or on the stage.
  if (opt.heating) acc_heating.AddWithScale(dt * heat_total_W, dt * heat_abs_W);
  ++counters.steps;
  double drift = 0.0;
  for (const StepShare& share : shares) {
    counters.face_solves += share.counts[0];
    counters.face_fallbacks += share.counts[1];
    counters.degenerate_limits += share.counts[2];
    counters.compatible_hll_edges += share.counts[3];
    counters.shock_cells += share.counts[4];
    counters.shock_faces += share.counts[5];
    counters.slope_reductions += share.counts[6];
    const Extremes& e = share.extremes;
    counters.min_rho = std::min(counters.min_rho, e.min_rho);
    counters.min_p = std::min(counters.min_p, e.min_p);
    counters.min_internal_fraction = std::min(counters.min_internal_fraction, e.min_fraction);
    counters.max_flux_imbalance = std::max(counters.max_flux_imbalance, e.flux_imbalance);
    drift = std::fmax(drift, e.flux_drift);
  }
  counters.max_flux_drift = std::max(counters.max_flux_drift, drift);
  counters.last_dt_s = dt;
  if (opt.record_step_fluxes) last_step_valid = true;
  if (opt.audit_boundary) {
    const MeridianBoundaryAudit::Entries& applied0 = AppliedEntries(&Piece::k0, &applied_room[0]);
    const MeridianBoundaryAudit::Entries& applied1 = AppliedEntries(&Piece::k1, &applied_room[1]);
    const auto rebuilt0 = audit.StageEntries(0), rebuilt1 = audit.StageEntries(1);
    ShareEntries({&applied_room[0], &applied_room[1], rebuilt0[0], rebuilt0[1], rebuilt1[0], rebuilt1[1]});
    audit.Commit(dt, Generation(), applied0, applied1, boundary_increment);
  }
}

// Rejected: the candidate is discarded whole; the parent was not touched.
// Only the rejection history changes (C5: the reason is preserved without
// advancing time).
void MeridianSolver::Impl::NoteRejection(const Error& why) {
  ++counters.halvings;
  counters.last_rejection = why.Describe();
}

Status MeridianSolver::Impl::StepOnce(double dt_max, double land_s) {
  const char* op = "Step";
  if (!(dt_max > 0.0) || !std::isfinite(dt_max)) return Fail(Code::invalid_input, op, "the step must have a positive finite duration");
  double dt_cfl = 0.0;
  Status st = Plan(&dt_cfl);
  if (!st.ok()) {
    if (st.error().code == Code::missing_coverage) counters.last_rejection = st.error().Describe();
    return st;
  }
  double dt = std::min(dt_max, dt_cfl);
  const bool clipped = dt == dt_max;
  for (int attempt = 0; attempt <= opt.max_halvings; ++attempt) {
    bool rejected = false;
    Error why = Fail(Code::retry_step, op, "stage rejected");
    st = Attempt(dt, attempt, &rejected, &why);
    if (!st.ok()) {
      // v3 §8: "reject the interval": the reason is kept, time does not advance.
      if (st.error().code == Code::missing_coverage) counters.last_rejection = st.error().Describe();
      return st;
    }
    if (!rejected) {
      Commit(dt, (clipped && attempt == 0 && std::isfinite(land_s)) ? land_s : Time() + dt);
      return Status::Ok();
    }
    NoteRejection(why);
    if (attempt == opt.max_halvings) {
      Error e = Fail(Code::exhausted, op, "retries exhausted; last rejection: " + why.Describe(), why.index);
      e.epoch = Generation();
      return e;
    }
    dt *= 0.5;
  }
  return Fail(Code::exhausted, op, "retries exhausted");
}

// ---- public interface --------------------------------------------------------
MeridianSolver::MeridianSolver(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
MeridianSolver::~MeridianSolver() = default;
MeridianSolver::MeridianSolver(MeridianSolver&&) noexcept = default;
MeridianSolver& MeridianSolver::operator=(MeridianSolver&&) noexcept = default;

Result<MeridianSolver> MeridianSolver::Create(MeridianMesh mesh, std::shared_ptr<const MeridianProblem> problem,
                                              MeridianOptions options, double start_s, const MeridianLayout& layout,
                                              std::shared_ptr<ProcessGroup> processes) {
  std::unique_ptr<Impl> impl(new Impl(std::move(mesh), std::move(problem), std::move(options), layout, std::move(processes)));
  Status st = impl->CompareArguments(start_s);
  if (!st.ok()) return st.error();
  st = impl->Setup();
  if (!st.ok()) return st.error();
  st = impl->Initialize(start_s);
  if (!st.ok()) return st.error();
  return MeridianSolver(std::move(impl));
}

Status MeridianSolver::Step(double dt_max_s) {
  const Status st = impl_->CompareTimes("Step", dt_max_s);
  if (!st.ok()) return st;
  return impl_->StepOnce(dt_max_s, std::numeric_limits<double>::quiet_NaN());
}

Status MeridianSolver::StepToward(double time_s) {
  const Status st = impl_->CompareTimes("StepToward", time_s);
  if (!st.ok()) return st;
  if (!std::isfinite(time_s) || !(time_s > impl_->Time()))
    return Fail(Code::invalid_input, "StepToward", "the target time must be finite and later than now");
  return impl_->StepOnce(time_s - impl_->Time(), time_s);
}

Status MeridianSolver::AdvanceTo(double time_s) {
  Status st = impl_->CompareTimes("AdvanceTo", time_s);
  if (!st.ok()) return st;
  if (!std::isfinite(time_s) || time_s < impl_->Time())
    return Fail(Code::invalid_input, "AdvanceTo", "the target time must be finite and not earlier than now");
  while (impl_->Time() < time_s) {
    st = impl_->StepOnce(time_s - impl_->Time(), time_s);
    if (!st.ok()) return st;
  }
  return Status::Ok();
}

// ---- lockstep (v3 §2) ----------------------------------------------------------
// "Use the common minimum step.  If either arm rejects, both retry."  Every
// arm plans on its own accepted state; the smallest bound is attempted by
// all; the first rejection of an attempt discards it for every arm, and each
// arm records the rejection.  Nothing is committed until every arm has a
// complete candidate, so on any error no arm has advanced.
Status MeridianSolver::StepLockstep(const std::vector<MeridianSolver*>& arms, double land_s) {
  const char* op = "StepLockstep";
  if (arms.empty()) return Fail(Code::invalid_input, op, "no solver given");
  if (arms[0] && arms[0]->impl_) {
    const Status alike = Impl::CompareArms(op, arms, land_s);
    if (!alike.ok()) return alike;
  }
  for (const MeridianSolver* a : arms)
    if (!a || !a->impl_) return Fail(Code::invalid_input, op, "a null solver was given");
  // One group for all: the arms' messages are then sent in one order.
  for (const MeridianSolver* a : arms)
    if (a->impl_->group != arms[0]->impl_->group)
      return Fail(Code::invalid_input, op, "the solvers do not share one group of processes");
  const double now = arms[0]->impl_->Time();
  for (const MeridianSolver* a : arms) {
    const double its_time = a->impl_->Time();
    if (std::memcmp(&its_time, &now, sizeof(double)) != 0)
      return Fail(Code::invalid_input, op, "the solvers do not stand at the same time");
  }
  // One layout for all: on several processes every process then steps the
  // same part of every arm (PARALLELIZATION_PROPOSAL_v1.md, Section 4.8).
  for (const MeridianSolver* a : arms)
    if (a->impl_->layout != arms[0]->impl_->layout)
      return Fail(Code::invalid_input, op, "the solvers are cut into different pieces");
  if (!std::isfinite(land_s) || !(land_s > now))
    return Fail(Code::invalid_input, op, "the target time must be finite and later than now");
  double dt_cfl = std::numeric_limits<double>::infinity();
  int max_halvings = arms[0]->impl_->opt.max_halvings;
  for (MeridianSolver* a : arms) {
    double bound = 0.0;
    const Status st = a->impl_->Plan(&bound);
    if (!st.ok()) {
      if (st.error().code == Code::missing_coverage) a->impl_->counters.last_rejection = st.error().Describe();
      return st;
    }
    dt_cfl = std::min(dt_cfl, bound);
    max_halvings = std::min(max_halvings, a->impl_->opt.max_halvings);
  }
  const double dt_max = land_s - now;
  double dt = std::min(dt_max, dt_cfl);
  const bool clipped = dt == dt_max;
  for (int attempt = 0; attempt <= max_halvings; ++attempt) {
    bool any_rejected = false;
    Error why = Fail(Code::retry_step, op, "stage rejected");
    for (MeridianSolver* a : arms) {
      bool rejected = false;
      Error reason = why;
      const Status st = a->impl_->Attempt(dt, attempt, &rejected, &reason);
      if (!st.ok()) {
        if (st.error().code == Code::missing_coverage) a->impl_->counters.last_rejection = st.error().Describe();
        return st;
      }
      if (rejected) {
        any_rejected = true;
        why = reason;
        break;  // the attempt is void for every arm; the others need not finish it
      }
    }
    if (!any_rejected) {
      const double after = clipped && attempt == 0 ? land_s : now + dt;
      for (MeridianSolver* a : arms) a->impl_->Commit(dt, after);
      return Status::Ok();
    }
    for (MeridianSolver* a : arms) a->impl_->NoteRejection(why);
    if (attempt == max_halvings) {
      Error e = Fail(Code::exhausted, op, "retries exhausted; last rejection: " + why.Describe(), why.index);
      e.epoch = arms[0]->impl_->Generation();
      return e;
    }
    dt *= 0.5;
  }
  return Fail(Code::exhausted, op, "retries exhausted");
}

Status MeridianSolver::AdvanceLockstep(const std::vector<MeridianSolver*>& arms, double time_s) {
  if (arms.empty() || !arms[0] || !arms[0]->impl_) return Fail(Code::invalid_input, "AdvanceLockstep", "no solver given");
  const Status alike = Impl::CompareArms("AdvanceLockstep", arms, time_s);
  if (!alike.ok()) return alike;
  if (!std::isfinite(time_s) || time_s < arms[0]->impl_->Time())
    return Fail(Code::invalid_input, "AdvanceLockstep", "the target time must be finite and not earlier than now");
  while (arms[0]->impl_->Time() < time_s) {
    const Status st = StepLockstep(arms, time_s);
    if (!st.ok()) return st;
  }
  return Status::Ok();
}

const MeridianMesh& MeridianSolver::mesh() const { return impl_->mesh; }
const MeridianOptions& MeridianSolver::options() const { return impl_->opt; }
const MeridianLayout& MeridianSolver::layout() const { return impl_->layout; }
const std::shared_ptr<ProcessGroup>& MeridianSolver::processes() const { return impl_->group; }
double MeridianSolver::time_s() const { return impl_->Time(); }
std::uint64_t MeridianSolver::generation() const { return impl_->Generation(); }
const MeridianSolution& MeridianSolver::solution() const { return impl_->Held(&Piece::sol); }
const MeridianSolution& MeridianSolver::quiet_solution() const { return impl_->Held(&Piece::quiet); }
// What the calls whose result the root receives return on the other processes.
static Error NotTheRoot(const char* operation) {
  return Fail(Code::unsupported, operation, "the result is given on the root process only");
}
Result<const MeridianSolution*> MeridianSolver::WholeSolution() const {
  const MeridianSolution& whole = impl_->Whole();
  if (!impl_->Root()) return NotTheRoot("WholeSolution");
  return &whole;
}
const MeridianCounters& MeridianSolver::counters() const { return impl_->counters; }
FluxImbalance MeridianSolver::Imbalance() const {
  const Impl& s = *impl_;
  const MeridianSolution& whole = s.Whole();
  FluxImbalance out;
  if (s.Root()) out = MeasureFluxImbalance(s.mesh, whole.fluxes);
  static_assert(std::is_trivially_copyable<FluxImbalance>::value, "the measure is sent as bytes");
  if (s.group) s.group->Broadcast(0, &out, sizeof out);
  return out;
}
double MeridianSolver::cell_potential_J_kg(int i) const { return impl_->potential.cell[static_cast<std::size_t>(i)]; }
double MeridianSolver::radial_face_potential_J_kg(int i_face) const { return impl_->potential.radial_face[static_cast<std::size_t>(i_face)]; }
double MeridianSolver::conical_face_potential_J_kg(int i) const { return impl_->potential.conical_face[static_cast<std::size_t>(i)]; }
const std::vector<double>& MeridianSolver::heating_W() const {
  // Several pieces in this process, or none: the driver's array, which is
  // empty in a process without a piece.
  return impl_->pieces.size() == 1 ? impl_->pieces.front()->heatW : impl_->whole_heat_W;
}
Result<const std::vector<double>*> MeridianSolver::WholeHeating_W() const {
  if (!impl_->Root()) return NotTheRoot("WholeHeating_W");
  return impl_->layout.pieces() == 1 ? &impl_->pieces.front()->heatW : &impl_->whole_heat_W;
}
MeridianAuditReport MeridianSolver::AuditReport() const { return impl_->audit.Report(); }

Result<MeridianStepFluxes> MeridianSolver::LastStepFluxes() const {
  if (!impl_->opt.record_step_fluxes)
    return Fail(Code::unsupported, "LastStepFluxes", "the step fluxes are not recorded (MeridianOptions::record_step_fluxes)");
  if (!impl_->last_step_valid) return Fail(Code::missing_coverage, "LastStepFluxes", "no step has been accepted yet");
  const Impl& s = *impl_;
  MeridianStepFluxes out;
  if (s.Root()) {
    out.dt_s = s.pieces.front()->last_step.dt_s;
    out.generation = s.pieces.front()->last_step.generation;
  }
  const auto gather = [&](Shape shape, std::vector<double> MeridianStepFluxes::*m) {
    out.*m = s.Gather(shape, [m](const Piece& p) -> const std::vector<double>& { return p.last_step.*m; });
  };
  for (auto m : {&MeridianStepFluxes::mass_r, &MeridianStepFluxes::reference_mass_r, &MeridianStepFluxes::fluid_energy_r}) gather(Shape::radial_face, m);
  for (auto m : {&MeridianStepFluxes::mass_theta, &MeridianStepFluxes::reference_mass_theta, &MeridianStepFluxes::fluid_energy_theta})
    gather(Shape::conical_face, m);
  gather(Shape::cell, &MeridianStepFluxes::heating_J);
  if (!s.Root()) return NotTheRoot("LastStepFluxes");
  return out;
}

// One ledger from its inventories, at the start and now, of the whole mesh or
// of the fixed sector, and from its accumulators.  `extra` is the third term
// of the identity (the equilibrium term of the effective ledger, which stays
// zero, or the correction of the raw ledger); null for none.
MeridianLedger MeridianSolver::Impl::MakeLedger(const std::array<double, kQuantities>& initial,
                                                const std::array<double, kQuantities>& initial_abs,
                                                const std::array<double, kQuantities>& now, const std::array<double, kQuantities>& now_abs,
                                                const std::array<CompensatedSum, kQuantities>& boundary,
                                                const std::array<CompensatedSum, kQuantities>& source,
                                                const std::array<CompensatedSum, kQuantities>* extra) const {
  const auto line = [&](int q) {
    MeridianLedgerLine l;
    l.initial = initial[q];
    l.current = now[q];
    l.boundary = boundary[q].Value();
    l.source = source[q].Value();
    l.equilibrium = extra ? (*extra)[q].Value() : 0.0;
    l.residual = l.current - l.initial - l.boundary - l.source - l.equilibrium;
    // Sum of the absolute operands: every cell's integral at the start and
    // now, and the unsigned boundary, source and third terms.
    l.scale = now_abs[q] + initial_abs[q] + boundary[q].AbsoluteScale() + source[q].AbsoluteScale() +
              (extra ? (*extra)[q].AbsoluteScale() : 0.0);
    return l;
  };
  MeridianLedger out;
  out.mass = line(qMass);
  out.pr = line(qPr);
  out.ptheta = line(qPt);
  out.lz = line(qLz);
  out.etot = line(qE);
  out.flux_phi = line(qFphi);
  for (int q = 0; q < opt.tags; ++q) out.tag[q] = line(qFirstTag + q);
  return out;
}

MeridianLedger MeridianSolver::Ledger() const {
  const Impl& s = *impl_;
  const Impl::Inventory& now = s.Now();
  return s.MakeLedger(s.initial_total, s.initial_gross, now.total, now.gross, s.acc_boundary, s.acc_source, &s.acc_eq);
}

MeridianLedger MeridianSolver::RawLedger() const {
  const Impl& s = *impl_;
  const Impl::Inventory& now = s.Now();
  MeridianLedger raw = s.MakeLedger(s.initial_total, s.initial_gross, now.total, now.gross, s.acc_raw_boundary, s.acc_raw_source, &s.acc_corr);
  // A tag has only the effective form (header): its raw line repeats it.
  const MeridianLedger eff = Ledger();
  for (int q = 0; q < s.opt.tags; ++q) raw.tag[q] = eff.tag[q];
  return raw;
}

Result<MeridianLedger> MeridianSolver::SectorLedger() const {
  const Impl& s = *impl_;
  if (s.opt.sector_cells <= 0) return Fail(Code::unsupported, "SectorLedger", "no fixed sector was requested (MeridianOptions::sector_cells)");
  const Impl::Inventory& now = s.Now();
  return s.MakeLedger(s.sector_initial_total, s.sector_initial_gross, now.sector_total, now.sector_gross, s.acc_sec_boundary, s.acc_sec_source, nullptr);
}

MeridianBoundaryTotals MeridianSolver::BoundaryTotals() const {
  const Impl& s = *impl_;
  MeridianBoundaryTotals out;
  for (int side = 0; side < 4; ++side)
    for (int q = 0; q < kQuantities; ++q) {
      out.effective[side][q] = s.acc_side_eff[side][q].Value();
      out.raw[side][q] = s.acc_side_raw[side][q].Value();
    }
  out.heating_J = s.acc_heating.Value();
  return out;
}

Result<MeridianPrimitives> MeridianSolver::Primitives() const {
  Impl& s = *impl_;
  s.Run([](Piece& p) { return p.Recover(p.sol, nullptr); });
  const Status st = s.Settle();
  if (!st.ok()) return st.error();
  MeridianPrimitives out;
  // Component w of the primitives of every cell.
  const auto gather = [&](int w) {
    return s.Gather(Shape::cell, [w](const Piece& p) {
      std::vector<double> mine(p.win.cells());
      for (int i = 0; i < p.nr; ++i)
        for (int j = 0; j < p.nt; ++j) mine[p.win.cell(i, j)] = p.W[p.pc(i, j) + static_cast<std::size_t>(w)];
      return mine;
    });
  };
  out.rho = gather(kRho);
  out.p = gather(kP);
  out.v_r = gather(kVr);
  out.v_theta = gather(kVt);
  out.omega = gather(kOm);
  out.B_r = gather(kBr);
  out.B_theta = gather(kBt);
  out.beta = gather(kBe);
  for (int q = 0; q < s.opt.tags; ++q) out.fraction[q] = gather(kFirstTag + q);
  if (!s.Root()) return NotTheRoot("Primitives");
  return out;
}

// ---- restart (C5) --------------------------------------------------------------
MeridianRestart MeridianSolver::Snapshot() const {
  const Impl& s = *impl_;
  MeridianRestart out;
  // The arrays first: every process takes part in gathering them.
  out.solution = s.Whole();
  out.edge_abs_Wb = s.Gather(Shape::edge, [](const Piece& p) -> const std::vector<double>& { return p.edge_abs_Wb; });
  if (!s.Root()) return MeridianRestart();
  out.spherical = s.mesh.spherical();
  out.r_face_m = s.mesh.r_face_m();
  out.theta_face_rad = s.mesh.theta_face_rad();
  out.problem = s.problem->Name();
  out.face_solver = s.opt.face.solver->Name();
  out.gamma = s.opt.face.gamma;
  out.mu0 = s.opt.face.mu0;
  out.order = s.opt.order;
  out.max_halvings = s.opt.max_halvings;
  out.tags = s.opt.tags;
  out.cfl = s.opt.cfl;
  out.inner = static_cast<int>(s.opt.inner);
  out.outer = static_cast<int>(s.opt.outer);
  out.lower = static_cast<int>(s.opt.lower);
  out.upper = static_cast<int>(s.opt.upper);
  out.subtract_equilibrium = s.opt.subtract_equilibrium;
  out.freeze_fluid = s.opt.freeze_fluid;
  out.fault = static_cast<int>(s.opt.fault);
  out.start_s = s.start_s;
  // Stage B identity: the stored-energy convention and its potential moment,
  // the quiet state, and the options that change the operator.
  out.gm_m3_s2 = s.opt.gm_m3_s2;
  const bool gravity = s.opt.gm_m3_s2 > 0.0;
  out.energy_convention = gravity ? 1 : 0;
  out.heating = s.opt.heating;
  out.transport = static_cast<int>(s.opt.transport);
  out.quadrature_points = s.opt.quadrature_points;
  out.sector_cells = s.opt.sector_cells;
  out.audit_boundary = s.opt.audit_boundary;
  out.force_two_wave_radial_face = s.opt.force_two_wave_radial_face;
  out.polar_source_at_face_centroid = s.opt.polar_source_at_face_centroid;
  out.shock_switch = static_cast<int>(s.opt.shock_switch);
  out.shock_switch_threshold = s.opt.shock_switch_threshold;
  out.quiet = s.problem->QuietName();
  if (gravity) out.potential_cell_J_kg = s.potential.cell;
  out.quiet_total = s.quiet_total;
  for (int q = 0; q < kQuantities; ++q) {
    out.boundary[q] = s.acc_boundary[q].Raw();
    out.source[q] = s.acc_source[q].Raw();
    out.equilibrium[q] = s.acc_eq[q].Raw();
    out.raw_boundary[q] = s.acc_raw_boundary[q].Raw();
    out.raw_source[q] = s.acc_raw_source[q].Raw();
    out.correction[q] = s.acc_corr[q].Raw();
    out.sector_boundary[q] = s.acc_sec_boundary[q].Raw();
    out.sector_source[q] = s.acc_sec_source[q].Raw();
    out.sector_initial_total[q] = s.sector_initial_total[q];
    for (int side = 0; side < 4; ++side) {
      out.side_effective[side][q] = s.acc_side_eff[side][q].Raw();
      out.side_raw[side][q] = s.acc_side_raw[side][q].Raw();
    }
    out.initial_total[q] = s.initial_total[q];
  }
  out.heating_acc = s.acc_heating.Raw();
  s.audit.Save(&out);
  out.counters = s.counters;
  return out;
}

Status MeridianSolver::Impl::CheckRecord(const MeridianRestart& snap) const {
  const char* op = "Restore";
  // ---- identity: every field must agree (C5: "Reject altered source history
  // and changed physical parameters") ------------------------------------------
  const auto differs = [&](const char* what) {
    return Fail(Code::generation_conflict, op, std::string("the restart was written by a different run: ") + what);
  };
  const auto same_bits = [](const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
  };
  if (snap.spherical != mesh.spherical()) return differs("geometry");
  if (!same_bits(snap.r_face_m, mesh.r_face_m())) return differs("radial faces");
  if (!same_bits(snap.theta_face_rad, mesh.theta_face_rad())) return differs("angular faces");
  if (snap.problem != problem->Name()) return differs("problem");
  if (snap.face_solver != opt.face.solver->Name()) return differs("face solver");
  if (!(snap.gamma == opt.face.gamma)) return differs("gamma");
  if (!(snap.mu0 == opt.face.mu0)) return differs("mu0");
  if (snap.order != opt.order) return differs("order");
  if (snap.max_halvings != opt.max_halvings) return differs("max_halvings");
  if (snap.tags != opt.tags) return differs("tags");
  if (!(snap.cfl == opt.cfl)) return differs("cfl");
  if (snap.inner != static_cast<int>(opt.inner) || snap.outer != static_cast<int>(opt.outer) ||
      snap.lower != static_cast<int>(opt.lower) || snap.upper != static_cast<int>(opt.upper))
    return differs("boundary kinds");
  if (snap.subtract_equilibrium != opt.subtract_equilibrium) return differs("equilibrium subtraction");
  if (snap.freeze_fluid != opt.freeze_fluid) return differs("kinematic mode");
  if (snap.fault != static_cast<int>(opt.fault)) return differs("fault control");
  // Stage B identity.
  const bool gravity = opt.gm_m3_s2 > 0.0;
  const std::vector<double> moments = gravity ? potential.cell : std::vector<double>();  // of this run; none without gravity
  if (snap.energy_convention != (gravity ? 1 : 0))
    return differs("stored-energy convention (fluid energy against combined energy with the potential)");
  if (!(snap.gm_m3_s2 == opt.gm_m3_s2)) return differs("GM");
  if (!same_bits(snap.potential_cell_J_kg, moments)) return differs("potential moments");
  if (snap.heating != opt.heating) return differs("heating");
  if (snap.transport != static_cast<int>(opt.transport)) return differs("transport (full or columns)");
  if (snap.quadrature_points != opt.quadrature_points) return differs("quadrature of the initial data");
  if (snap.sector_cells != opt.sector_cells) return differs("fixed sector");
  if (snap.audit_boundary != opt.audit_boundary) return differs("boundary audit");
  if (snap.force_two_wave_radial_face != opt.force_two_wave_radial_face) return differs("forced two-wave face (test hook)");
  if (snap.polar_source_at_face_centroid != opt.polar_source_at_face_centroid) return differs("evaluation point of the polar geometric source");
  if (snap.shock_switch != static_cast<int>(opt.shock_switch)) return differs("shock-front switch");
  if (std::memcmp(&snap.shock_switch_threshold, &opt.shock_switch_threshold, sizeof(double)) != 0)
    return differs("threshold of the shock-front switch");
  if (snap.quiet != problem->QuietName()) return differs("quiet state (name)");
  for (int q = 0; q < kQuantities; ++q)
    if (std::memcmp(&snap.quiet_total[q], &quiet_total[q], sizeof(double)) != 0) return differs("quiet state (inventory)");
  // The initial totals are a function of the identity: a difference means
  // the problem's data changed although its name did not.
  for (int q = 0; q < kQuantities; ++q)
    if (std::memcmp(&snap.initial_total[q], &initial_total[q], sizeof(double)) != 0) return differs("initial inventory");
  for (int q = 0; q < kQuantities; ++q)
    if (std::memcmp(&snap.sector_initial_total[q], &sector_initial_total[q], sizeof(double)) != 0)
      return differs("initial inventory of the fixed sector");

  // ---- accepted state ------------------------------------------------------------
  const MeridianSolution& u = snap.solution;
  const std::size_t n = mesh.cells();
  const auto bad = [&](const char* what) { return Fail(Code::corrupt, op, std::string("the restart state is unusable: ") + what); };
  if (u.mass.size() != n || u.pr.size() != n || u.ptheta.size() != n || u.lz.size() != n || u.etot.size() != n)
    return bad("cell arrays of the wrong size");
  for (int q = 0; q < kMeridianMaxTags; ++q)
    if (u.tag_mass[q].size() != (q < opt.tags ? n : std::size_t{0})) return bad("tag arrays of the wrong size");
  if (u.fluxes.flux_r.size() != mesh.radial_faces() || u.fluxes.flux_theta.size() != mesh.conical_faces() ||
      u.fluxes.flux_phi.size() != n)
    return bad("flux arrays of the wrong size");
  if (!std::isfinite(u.time_s) || u.time_s < snap.start_s) return bad("the clock is not finite or precedes the start");
  if (u.generation != snap.counters.steps) return bad("the generation does not equal the number of accepted steps");
  const auto finite3 = [](const std::array<double, 3>& a) { return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]); };
  for (int q = 0; q < kQuantities; ++q) {
    if (!finite3(snap.boundary[q]) || !finite3(snap.source[q]) || !finite3(snap.equilibrium[q]) || !finite3(snap.raw_boundary[q]) ||
        !finite3(snap.raw_source[q]) || !finite3(snap.correction[q]) || !finite3(snap.sector_boundary[q]) ||
        !finite3(snap.sector_source[q]) || !finite3(snap.audit_mismatch[q]) || !finite3(snap.audit_expected[q]) ||
        !finite3(snap.audit_aggregate[q]) || !finite3(snap.audit_operand[q]))
      return bad("a ledger accumulator is not finite");
    for (int side = 0; side < 4; ++side)
      if (!finite3(snap.side_effective[side][q]) || !finite3(snap.side_raw[side][q])) return bad("a boundary total is not finite");
  }
  if (!finite3(snap.heating_acc) || !std::isfinite(snap.audit_worst)) return bad("a ledger accumulator is not finite");
  if (snap.edge_abs_Wb.size() != mesh.edges()) return bad("the drift scale does not have the edge shape of the mesh");
  for (double a : snap.edge_abs_Wb)
    if (!(a >= 0.0) || !std::isfinite(a)) return bad("a drift scale is negative or not finite");
  return Status::Ok();
}

// What a process needs of a record besides its part of the arrays: the clock,
// the accumulators, the counters and the audit.  Calls visit(field) for each,
// and visit(text) for the one string.
template <class Record, class Visit>
static void VisitBooks(Record& r, Visit visit) {
  visit(r.solution.time_s);
  visit(r.solution.generation);
  for (auto* a : {&r.boundary, &r.source, &r.equilibrium, &r.raw_boundary, &r.raw_source, &r.correction, &r.sector_boundary, &r.sector_source,
                  &r.audit_mismatch, &r.audit_expected, &r.audit_aggregate, &r.audit_operand})
    visit(*a);
  visit(r.side_effective);
  visit(r.side_raw);
  visit(r.heating_acc);
  visit(r.audit_entries);
  visit(r.audit_worst);
  visit(r.audit_worst_generation);
  visit(r.audit_worst_where);
  auto& c = r.counters;
  for (auto* n : {&c.steps, &c.halvings, &c.face_solves, &c.face_fallbacks, &c.degenerate_limits, &c.compatible_hll_edges, &c.shock_cells,
                  &c.shock_faces, &c.slope_reductions})
    visit(*n);
  for (auto* x : {&c.min_rho, &c.min_p, &c.min_internal_fraction, &c.max_flux_imbalance, &c.max_flux_drift, &c.last_dt_s}) visit(*x);
  visit(c.last_rejection);
}

// The books of the root's record `mine` into `*received` on the other
// processes.  Collective.
static void BroadcastBooks(ProcessGroup* group, const MeridianRestart& mine, MeridianRestart* received) {
  if (group == nullptr) return;
  std::string packed;
  if (group->root())
    VisitBooks(mine, [&](auto& field) {
      if constexpr (std::is_same<std::decay_t<decltype(field)>, std::string>::value) {
        packed += field;  // last: its length is what remains
      } else {
        static_assert(std::is_trivially_copyable<std::decay_t<decltype(field)>>::value, "a field is sent as bytes");
        packed.append(reinterpret_cast<const char*>(&field), sizeof field);
      }
    });
  BroadcastText(group, 0, &packed);
  if (group->root()) return;
  std::size_t at = 0;
  VisitBooks(*received, [&](auto& field) {
    if constexpr (std::is_same<std::decay_t<decltype(field)>, std::string>::value) {
      field = packed.substr(at);
    } else {
      std::memcpy(&field, packed.data() + at, sizeof field);
      at += sizeof field;
    }
  });
}

// With a group the root's record is the one that counts: the root checks it
// and gives every process its part.
Result<MeridianSolver> MeridianSolver::Restore(MeridianMesh mesh, std::shared_ptr<const MeridianProblem> problem,
                                               MeridianOptions options, const MeridianRestart& record, const MeridianLayout& layout,
                                               std::shared_ptr<ProcessGroup> processes) {
  const char* op = "Restore";
  // The run is rebuilt from its identity first: this validates the inputs,
  // allocates the work arrays and recomputes the quiet state with its stored
  // operator and the initial totals exactly as the original run did.  The
  // reference is therefore rebuilt from the quiet identity, never from the
  // disturbed state of the record (design A, N11).
  double start_s = record.start_s;
  if (processes) processes->Broadcast(0, &start_s, sizeof start_s);
  if (!std::isfinite(start_s)) return Fail(Code::corrupt, op, "the recorded start time is not finite");
  auto made = Create(std::move(mesh), std::move(problem), std::move(options), start_s, layout, std::move(processes));
  if (!made.ok()) return made.error();
  MeridianSolver solver = std::move(made.value());
  Impl& s = *solver.impl_;
  Status st = s.FromRoot(s.Root() ? s.CheckRecord(record) : Status::Ok());
  if (!st.ok()) return st.error();
  MeridianRestart received;  // on another process than the root: the books
  BroadcastBooks(s.group.get(), record, &received);
  const MeridianRestart& snap = s.Root() ? record : received;

  // The record holds the whole mesh; every piece takes its part, whatever the
  // layout of the run that wrote it.
  const MeridianSolution& u = snap.solution;
  for (int a = 0; a < kStateArrays + s.opt.tags; ++a)
    s.Deal(StateShape(a), StateArray(u, a), [a](Piece& p) -> std::vector<double>& { return StateArray(p.sol, a); });
  for (auto& p : s.pieces) {
    p->sol.time_s = u.time_s;
    p->sol.generation = u.generation;
  }
  s.SetClock(u.time_s, u.generation);
  s.StateChanged();
  // Validation of the accepted state through the real operator (positive
  // density and pressure, finite fluxes, a positive time-step bound).
  const auto bad = [&](const std::string& what) { return Fail(Code::corrupt, op, "the restart state is unusable: " + what); };
  st = s.Evaluate(&Piece::sol, s.Time(), &Piece::k0);
  if (!st.ok()) return bad(st.error().Describe());
  const double bound = s.opt.cfl * s.dt_unit;
  if (!(bound > 0.0) || !std::isfinite(bound)) return bad("no positive time-step bound");
  for (int q = 0; q < kQuantities; ++q) {
    s.acc_boundary[q] = CompensatedSum::FromRaw(snap.boundary[q]);
    s.acc_source[q] = CompensatedSum::FromRaw(snap.source[q]);
    s.acc_eq[q] = CompensatedSum::FromRaw(snap.equilibrium[q]);
    s.acc_raw_boundary[q] = CompensatedSum::FromRaw(snap.raw_boundary[q]);
    s.acc_raw_source[q] = CompensatedSum::FromRaw(snap.raw_source[q]);
    s.acc_corr[q] = CompensatedSum::FromRaw(snap.correction[q]);
    s.acc_sec_boundary[q] = CompensatedSum::FromRaw(snap.sector_boundary[q]);
    s.acc_sec_source[q] = CompensatedSum::FromRaw(snap.sector_source[q]);
    for (int side = 0; side < 4; ++side) {
      s.acc_side_eff[side][q] = CompensatedSum::FromRaw(snap.side_effective[side][q]);
      s.acc_side_raw[side][q] = CompensatedSum::FromRaw(snap.side_raw[side][q]);
    }
  }
  s.acc_heating = CompensatedSum::FromRaw(snap.heating_acc);
  s.audit.Load(snap);
  s.Deal(Shape::edge, snap.edge_abs_Wb, [](Piece& p) -> std::vector<double>& { return p.edge_abs_Wb; });
  s.counters = snap.counters;
  return solver;
}

Result<MeridianSolver::OperatorSample> MeridianSolver::SampleOperator() const {
  Impl& s = *impl_;
  const Status st = s.Evaluate(&Piece::sol, s.Time(), &Piece::k0);
  if (!st.ok()) return st.error();
  OperatorSample out;
  // The unsubtracted operator: with a quiet reference the raw rates are kept
  // apart; without one the applied rates are the raw ones.
  const bool raw = s.opt.subtract_equilibrium;
  using Array = std::vector<double>;
  using Flags = std::vector<std::uint8_t>;
  const auto rate = [&](Shape shape, Array Rates::*with_quiet, Array Rates::*without) {
    const auto m = raw ? with_quiet : without;
    return s.Gather(shape, [m](const Piece& p) -> const Array& { return p.k0.*m; });
  };
  out.dmass = rate(Shape::cell, &Rates::raw_dmass, &Rates::dmass);
  out.dpr = rate(Shape::cell, &Rates::raw_dpr, &Rates::dpr);
  out.dptheta = rate(Shape::cell, &Rates::raw_dpt, &Rates::dpt);
  out.dlz = rate(Shape::cell, &Rates::raw_dlz, &Rates::dlz);
  out.detot = rate(Shape::cell, &Rates::raw_de, &Rates::de);
  out.emf_V = rate(Shape::edge, &Rates::raw_emf, &Rates::emf);
  out.dflux_phi = rate(Shape::cell, &Rates::raw_dfphi, &Rates::dfphi);
  out.dt_cfl_s = s.opt.cfl * s.dt_unit;
  for (int q = 0; q < 5; ++q) {
    out.radial_flux[q] = s.Gather(Shape::radial_face, [q](const Piece& p) -> const Array& { return p.IR[q]; });
    out.conical_flux[q] = s.Gather(Shape::conical_face, [q](const Piece& p) -> const Array& { return p.IT[q]; });
  }
  out.radial_induction_phi = s.Gather(Shape::radial_face, [](const Piece& p) -> const Array& { return p.FbR; });
  out.conical_induction_phi = s.Gather(Shape::conical_face, [](const Piece& p) -> const Array& { return p.FbT; });
  out.radial_effective_mass = s.Gather(Shape::radial_face, [](const Piece& p) -> const Array& { return p.IRe[qMass]; });
  out.conical_effective_mass = s.Gather(Shape::conical_face, [](const Piece& p) -> const Array& { return p.ITe[qMass]; });
  for (int q = 0; q < s.opt.tags; ++q) {
    out.radial_tag_flux[q] = s.Gather(Shape::radial_face, [q](const Piece& p) -> const Array& { return p.IRtag[q]; });
    out.conical_tag_flux[q] = s.Gather(Shape::conical_face, [q](const Piece& p) -> const Array& { return p.ITtag[q]; });
  }
  const auto flags = [&](Shape shape, Flags Piece::*m) { return s.Gather(shape, [m](const Piece& p) -> const Flags& { return p.*m; }); };
  out.radial_branch = flags(Shape::radial_face, &Piece::repR_branch);
  out.radial_fallback = flags(Shape::radial_face, &Piece::repR_reason);
  out.radial_degenerate = flags(Shape::radial_face, &Piece::repR_deg);
  out.conical_branch = flags(Shape::conical_face, &Piece::repT_branch);
  out.conical_fallback = flags(Shape::conical_face, &Piece::repT_reason);
  out.conical_degenerate = flags(Shape::conical_face, &Piece::repT_deg);
  out.shock_cell = flags(Shape::cell, &Piece::shock_cell);
  out.radial_switched = flags(Shape::radial_face, &Piece::swR);
  out.conical_switched = flags(Shape::conical_face, &Piece::swT);
  if (!s.Root()) return NotTheRoot("SampleOperator");
  return out;
}

}  // namespace AMPS::MHD
