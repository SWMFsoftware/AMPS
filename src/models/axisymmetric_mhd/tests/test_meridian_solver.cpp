// tests/test_meridian_solver.cpp -- the two-dimensional update of part 2,
// stage A, against the qualified planar kernel, a separately coded corner
// reference and exact identities (proposal draft 3.1, sections 6, 7, 11,
// Appendices A4, C5, E4; DECISIONS.md items 20-22).
//
// STATUS OF THE GATES: proposed by the implementer in DECISIONS.md item 21
// and approved by the owner on 20 December 2026, before this file was first
// run.  A change of any number or choice needs a versioned decision.
// This file was written and compiled before the solver had produced any
// result (term 4 of item 20); every fixture and number below was fixed then.
//
// Production path.  Every row drives the production classes MeridianMesh,
// MeridianSolver (Create, SampleOperator, Step, AdvanceTo, Snapshot,
// Restore), the registered face solvers and, for the restart rows, the byte
// format of amps_mhd/meridian_restart.hpp.  The only test hooks used are the
// documented ones: MeridianOptions::fault and MeridianOptions::stage_fault.
//
// Units.  The slab fixtures use  rho0 = 1e-17 kg m^-3, u0 = 1e6 m s^-1,
// p0 = rho0 u0^2, B0 = sqrt(mu0 p0), a line length of 1e9 m and gamma = 5/3,
// so that no test passes because a number happens to be of order one.  A
// "flux unit" is rho0 u0 (mass), p0 (momentum), p0 u0 (energy) or B0 u0
// (induction, i.e. electric field), per unit face area.  On the slab the
// depth is 1 m, an edge has the length 1 m, and components are (x, y, z).
//
// ROWS (names frozen in tests/expected/meridian.txt)
//
// edge.constant_state
//   A uniform oblique state on the slab (uniform periodic mesh and a
//   stretched mesh with zero-gradient boundaries; "hll" and "hlld"; orders 1
//   and 2).  Oracle: closed form, E_z = -(v_x B_y - v_y B_x) on every edge and
//   zero rate of change of every cell integral.  Gate: 1e-12 flux units.
//
// edge.limit_{x,y}.{hlld,hll}.order{1,2}
//   One-dimensional data with an oblique field on the slab, all boundaries
//   periodic.  The data (LineFixture) have a smooth half, where the limited
//   slopes are active, and a rough half with jumps between neighbouring
//   cells, where every wave branch and the flagged HLL substitute occur.
//   Oracle: the planar face solver SolveFace applied to face states that
//   this file reconstructs itself (its own monotonized-central limiter on the
//   primitive variables).  In the x limit the edge voltage must equal minus
//   the flux of B_y; in the y limit the data are rotated cyclically (line
//   normal along y, first transverse direction along z, second along x) and
//   the voltage must equal plus the flux of B_x (A4: F_r(B_theta) = -E_phi,
//   F_theta(B_r) = +E_phi).  Gate: 1e-12 flux units.
//
// limit.fluid_rates_{x,y}
//   (a) the rates of change of mass, the three momenta, energy and the
//   toroidal flux of the same samples against differences of the same
//   reference fluxes; (b) ONE forced common step of the two-dimensional
//   solver and of the qualified PlanarColumn (same solver, order, exterior
//   states), far from the ends of the line: the changes of every cell
//   integral per unit area and time are compared.  Gate: 1e-12 flux units.
//   The forced step is a tenth of the cell crossing time of the fastest
//   signal, below both codes' own bounds; the row is ERROR if either code
//   took a different step.
//
// edge.four_state_corner.{hll,hlld}
//   Four constant states around one corner of the slab (the normal field of
//   each face family is continuous, everything else jumps).  Oracle: the
//   composition of Mignone & Del Zanna (2021) written out in this file from
//   the proposal's A4 text: the x fan contributes -v_x B_y and the
//   dissipation of B_y across x, the y fan +v_y B_x and the dissipation of
//   B_x across y, with the two parallel-face means of the weights and
//   dissipation speeds and transverse velocities upwinded on the faces.
//   For "hll" the weights and dissipation speeds are the closed forms of A4
//   from Davis bounds recomputed here.  For "hlld" they are the ones the
//   face solver reports (checked against the published closed forms by
//   amhd-test-uct); a corner that touches a face with the HLL substitute
//   must give exactly the two-wave voltage (A4: "recomputes a compatible HLL
//   stencil").  Both kinds of corner must occur among the random draws,
//   otherwise the row is ERROR.  Gate: 1e-12 flux units.
//
// degeneracy.meridian.{pole,equator}
//   The planar degeneracy exercise of section 7 replayed through the
//   spherical update: equal states on faces whose normal is parallel to the
//   field, a/vA in {1, 1 - 1e-6, 1 + 1e-6}, transverse field 0 or 1e-8 of the
//   normal one, both polarities, normal flow 0 and vA/4, both solvers.
//   "pole": radial faces next to both poles in a purely radial field.
//   "equator": the conical faces on the equator of a wedge in a purely
//   polar field.  Oracle: the physical flux of the equal state, coded here.
//   Required: face flux within 1e-12 flux units; the branch, fallback and
//   degenerate-limit report of the face equal to those of the planar kernel
//   for the same state (at zero flow the contact is stationary and either
//   neighbouring branch is accepted, as in the planar exercise); one step
//   that stays admissible, closes the ledgers within 1e-10 and keeps the
//   induction gates.  HLL substitutions are counted in the row, not judged.
//
// fault.reversed_face, fault.doubled_edge
//   Each injected defect must trip its named invariant (E4) and the same
//   run without the defect must not: mass ledger closure (1e-10) and the
//   instantaneous flux imbalance (1e-10).
//
// rejection.parent_unchanged, rejection.halvings_bounded
//   The stage hook rejects attempts (section 7, "Rejection is atomic").  A
//   step whose every attempt is rejected ends with Code::exhausted after
//   exactly 1 + max_halvings attempts with halved steps and leaves the
//   accepted arrays, clock, generation and ledger bitwise unchanged; a later
//   step is bitwise the one of a run that never failed.  A step rejected m
//   times is accepted with dt / 2^m for m <= 8 and refused for m = 9.
//
// restart.bitwise_replay, restart.after_rejection
//   C5.  A run written to a restart file at a knot and continued by a new
//   solver object must equal the uninterrupted run bit for bit (state,
//   clock, generation, ledger words, counters).  Negative controls: a
//   damaged byte, a changed generation and a changed physical parameter are
//   refused.  After a rejected candidate: the reason is preserved, the clock
//   is not advanced, and the continued run is again bitwise identical.
//
// tag.bounds, tag.inert_unchanged
//   A discontinuous tag carried by a two-dimensional flow stays in [0, 1]
//   (allowance 1e-13 for rounding of the ratio of two integrals, the same
//   number the update itself accepts); adding the tag leaves every fluid
//   and magnetic array bitwise unchanged (B2).
//
// Determinism: fixed seeds (a 64-bit mixing generator written out below), a
// single thread, no dependence on the clock.  An exception is an
// infrastructure failure: the rows of that family are written as ERROR.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/riemann.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using Clock = std::chrono::steady_clock;

namespace {

// ---------------------------------------------------------------------------
// Gates of DECISIONS.md item 21 (proposed; not approved)
// ---------------------------------------------------------------------------
constexpr double kFluxUnitGate = 1e-12;  // voltages, rates and equal-state fluxes, in flux units
constexpr double kLedgerGate = 1e-10;    // ledger closure / summed absolute operands
constexpr double kDriftGate = 1e-12;     // flux imbalance of a cell / its sum of unsigned fluxes
constexpr double kInstantGate = 1e-10;   // flux imbalance / largest sum of unsigned fluxes of the mesh
constexpr double kTagAllowance = 1e-13;  // rounding of a ratio of two integrals (the update's own number)

// ---------------------------------------------------------------------------
// Units of the slab fixtures (SI)
// ---------------------------------------------------------------------------
constexpr double kGamma = 5.0 / 3.0;
constexpr double kRho0 = 1e-17;   // kg m^-3
constexpr double kU0 = 1e6;       // m s^-1
constexpr double kLine_m = 1e9;   // m
const double kP0 = kRho0 * kU0 * kU0;       // Pa
const double kB0 = std::sqrt(kMu0 * kP0);   // T

// ---------------------------------------------------------------------------
// Deterministic numbers in (-1, 1): the splitmix64 sequence, written out so
// that the fixtures do not depend on a library's distribution classes.
// ---------------------------------------------------------------------------
struct Draw {
  std::uint64_t state;
  explicit Draw(std::uint64_t seed) : state(seed) {}
  double operator()() {
    state += 0x9E3779B97F4A7C15ull;
    std::uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    z ^= z >> 31;
    return (static_cast<double>(z >> 11) + 0.5) / 9007199254740992.0 * 2.0 - 1.0;
  }
};

// ---------------------------------------------------------------------------
// Independent textbook formulas (no library helper is used)
// ---------------------------------------------------------------------------
// Fast magnetosonic speed along a direction with normal field bn.
double FastSpeed(double rho, double p, double bn, double bt1, double bt2) {
  const double a2 = kGamma * p / rho;
  const double b2 = (bn * bn + bt1 * bt1 + bt2 * bt2) / (kMu0 * rho);
  const double bn2 = bn * bn / (kMu0 * rho);
  const double disc = std::max(0.0, (a2 + b2) * (a2 + b2) - 4.0 * a2 * bn2);
  return std::sqrt(0.5 * (a2 + b2 + std::sqrt(disc)));
}

// Physical flux of one state through a fixed face, components (n, t1, t2):
// mass, the three momenta, energy, and the fluxes of B_t1 and B_t2.
struct PhysFlux {
  double mass, mn, mt1, mt2, energy, ind1, ind2;
};
PhysFlux PhysicalFluxOf(const Primitive& q, double bn) {
  const double b2 = bn * bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double ptot = q.p + b2 / (2.0 * kMu0);
  const double e = q.p / (kGamma - 1.0) + 0.5 * q.rho * (q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z) + b2 / (2.0 * kMu0);
  const double vb = q.v.x * bn + q.v.y * q.B.y + q.v.z * q.B.z;
  PhysFlux f;
  f.mass = q.rho * q.v.x;
  f.mn = q.rho * q.v.x * q.v.x + ptot - bn * bn / kMu0;
  f.mt1 = q.rho * q.v.x * q.v.y - bn * q.B.y / kMu0;
  f.mt2 = q.rho * q.v.x * q.v.z - bn * q.B.z / kMu0;
  f.energy = (e + ptot) * q.v.x - bn * vb / kMu0;
  f.ind1 = q.v.x * q.B.y - bn * q.v.y;
  f.ind2 = q.v.x * q.B.z - bn * q.v.z;
  return f;
}

// Monotonized-central slope per cell width on a uniform line (van Leer
// 1977): zero at an extremum, otherwise the smallest in magnitude of the
// central difference and twice each one-sided difference.
double McSlope(double qm, double q0, double qp) {
  const double dl = q0 - qm, dr = qp - q0;
  if (!(dl * dr > 0.0)) return 0.0;
  const double m = std::min(std::min(2.0 * std::fabs(dl), 2.0 * std::fabs(dr)), 0.5 * std::fabs(dl + dr));
  return dl > 0.0 ? m : -m;
}

FaceSolverPtr SolverNamed(const std::string& name) { return Take(FindFaceSolver(name), "face solver " + name); }
SolverOptions FaceOptions(const std::string& name) {
  SolverOptions so;
  so.solver = SolverNamed(name);
  so.gamma = kGamma;
  so.mu0 = kMu0;
  return so;
}

// ---------------------------------------------------------------------------
// A slab problem with one state per cell.  The poloidal field is given by
// its normal components: B_x per row (a function of y only) and B_y per
// column (a function of x only), which is the general divergence-free
// piecewise-constant field on a rectangular mesh; the flux function is
//   A(x_i, y_j) = sum_{k<j} B_x[k] dy_k - sum_{k<i} B_y[k] dx_k .
// Outside the mesh the nearest cell is continued (zero-gradient exterior).
// ---------------------------------------------------------------------------
class CellwiseSlab final : public MeridianProblem {
 public:
  CellwiseSlab(std::string name, std::vector<double> xf, std::vector<double> yf, std::vector<MeridianState> cells,
               const std::vector<double>& bx_row, const std::vector<double>& by_col)
      : name_(std::move(name)), xf_(std::move(xf)), yf_(std::move(yf)), cells_(std::move(cells)) {
    nx_ = static_cast<int>(xf_.size()) - 1;
    ny_ = static_cast<int>(yf_.size()) - 1;
    Require(nx_ >= 1 && ny_ >= 1, "slab faces");
    Require(static_cast<int>(bx_row.size()) == ny_ && static_cast<int>(by_col.size()) == nx_, "slab field sizes");
    Require(cells_.size() == static_cast<std::size_t>(nx_) * ny_, "slab cell count");
    ax_.assign(nx_ + 1, 0.0);
    ay_.assign(ny_ + 1, 0.0);
    for (int i = 0; i < nx_; ++i) ax_[i + 1] = ax_[i] - by_col[i] * (xf_[i + 1] - xf_[i]);
    for (int j = 0; j < ny_; ++j) ay_[j + 1] = ay_[j] + bx_row[j] * (yf_[j + 1] - yf_[j]);
    for (int i = 0; i < nx_; ++i)
      for (int j = 0; j < ny_; ++j) {
        cells_[static_cast<std::size_t>(i) * ny_ + j].B.x = bx_row[j];
        cells_[static_cast<std::size_t>(i) * ny_ + j].B.y = by_col[i];
      }
  }
  std::string Name() const override { return name_; }
  // Piecewise-constant data: every cell boundary may carry a jump.
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    return cells_[static_cast<std::size_t>(Cell(xf_, at.x1)) * ny_ + Cell(yf_, at.x2)];
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return ax_[Face(xf_, at.x1)] + ay_[Face(yf_, at.x2)]; }
  const MeridianState& cell(int i, int j) const { return cells_[static_cast<std::size_t>(i) * ny_ + j]; }

 private:
  // Index of the cell that contains x, clamped to the mesh.
  static int Cell(const std::vector<double>& f, double x) {
    const int n = static_cast<int>(f.size()) - 1;
    const int k = static_cast<int>(std::upper_bound(f.begin(), f.end(), x) - f.begin()) - 1;
    return std::min(std::max(k, 0), n - 1);
  }
  // Index of the face nearest to x.
  static int Face(const std::vector<double>& f, double x) {
    const int n = static_cast<int>(f.size()) - 1;
    int k = static_cast<int>(std::lower_bound(f.begin(), f.end(), x) - f.begin());
    k = std::min(std::max(k, 0), n);
    if (k > 0 && std::fabs(f[k - 1] - x) < std::fabs(f[k] - x)) --k;
    return k;
  }
  std::string name_;
  std::vector<double> xf_, yf_;
  std::vector<MeridianState> cells_;
  std::vector<double> ax_, ay_;
  int nx_ = 0, ny_ = 0;
};

MeridianOptions SlabOptions(const std::string& solver, int order, MeridianBoundary along_x, MeridianBoundary along_y) {
  MeridianOptions o;
  o.face = FaceOptions(solver);
  o.order = order;
  o.inner = o.outer = along_x;
  o.lower = o.upper = along_y;
  return o;
}

// ---------------------------------------------------------------------------
// One-dimensional fixtures
// ---------------------------------------------------------------------------
// State along a line with normal n and transverse directions (t1, t2).
struct LineState {
  double rho, p, vn, v1, v2, b1, b2;
};
Primitive ToPrimitive(const LineState& q, double bn) {
  Primitive w;
  w.rho = q.rho;
  w.p = q.p;
  w.v = {q.vn, q.v1, q.v2};
  w.B = {bn, q.b1, q.b2};
  return w;
}

struct LineFixture {
  std::vector<LineState> q;
  double bn = 0.0;   // normal field, T
  double h = 0.0;    // cell size, m
  double smax = 0.0; // bound of every signal speed in any direction: largest |v| + sqrt(a^2 + B^2/(mu0 rho)), m/s
};

// n cells: a smooth periodic part everywhere and, in the second half, an
// added rough part that jumps from cell to cell.
LineFixture MakeLine(int n, std::uint64_t seed) {
  const double two_pi = 2.0 * 3.14159265358979323846;
  Draw u(seed);
  LineFixture L;
  L.bn = 0.75 * kB0;
  L.h = kLine_m / n;
  double ph[7];
  for (double& x : ph) x = two_pi * 0.5 * (u() + 1.0);
  L.q.resize(n);
  for (int i = 0; i < n; ++i) {
    const double x = (i + 0.5) / n;
    const double rough = i >= n / 2 ? 1.0 : 0.0;
    LineState s;
    s.rho = kRho0 * (1.2 + 0.4 * std::sin(two_pi * x + ph[0]) + rough * 0.3 * u());
    s.p = kP0 * (1.0 + 0.3 * std::sin(two_pi * 2.0 * x + ph[1]) + rough * 0.25 * u());
    s.vn = kU0 * (0.3 * std::sin(two_pi * x + ph[2]) + rough * 0.6 * u());
    s.v1 = kU0 * (0.4 * std::sin(two_pi * 2.0 * x + ph[3]) + rough * 0.5 * u());
    s.v2 = kU0 * (0.3 * std::sin(two_pi * x + ph[4]) + rough * 0.5 * u());
    s.b1 = kB0 * (0.6 * std::sin(two_pi * x + ph[5]) + rough * 0.7 * u());
    s.b2 = kB0 * (0.5 * std::sin(two_pi * 2.0 * x + ph[6]) + rough * 0.7 * u());
    L.q[i] = s;
    // The fast speed across a field of the full strength bounds the fast
    // speed along every direction.
    L.smax = std::max(L.smax, std::sqrt(s.vn * s.vn + s.v1 * s.v1 + s.v2 * s.v2) +
                                  FastSpeed(s.rho, s.p, 0.0, std::sqrt(L.bn * L.bn + s.b1 * s.b1 + s.b2 * s.b2), 0.0));
  }
  return L;
}

enum class Along { x, y };
const char* AlongName(Along a) { return a == Along::x ? "x" : "y"; }

struct SlabCase {
  MeridianMesh mesh;
  std::shared_ptr<CellwiseSlab> problem;
};

// The slab that carries a line fixture along x (or, rotated cyclically,
// along y), `across` cells wide in the other direction, square cells.
//   x limit: (n, t1, t2) = (x, y, z);   y limit: (n, t1, t2) = (y, z, x).
SlabCase LineSlab(const LineFixture& L, Along dir, int across) {
  const int n = static_cast<int>(L.q.size());
  const int nx = dir == Along::x ? n : across, ny = dir == Along::x ? across : n;
  MeridianMesh mesh = Take(MeridianMesh::CreateCartesian(0.0, nx * L.h, nx, 0.0, ny * L.h, ny), "slab mesh");
  std::vector<MeridianState> cells(static_cast<std::size_t>(nx) * ny);
  std::vector<double> bx_row(ny), by_col(nx);
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j) {
      const LineState& s = L.q[dir == Along::x ? i : j];
      MeridianState m;
      m.rho = s.rho;
      m.p = s.p;
      if (dir == Along::x) {
        m.v = {s.vn, s.v1, s.v2};
        m.B = {L.bn, s.b1, s.b2};
        bx_row[j] = L.bn;
        by_col[i] = s.b1;
      } else {
        m.v = {s.v2, s.vn, s.v1};
        m.B = {s.b2, L.bn, s.b1};
        bx_row[j] = s.b2;
        by_col[i] = L.bn;
      }
      cells[static_cast<std::size_t>(i) * ny + j] = m;
    }
  auto problem = std::make_shared<CellwiseSlab>(std::string("line-fixture-") + AlongName(dir), mesh.r_face_m(),
                                                mesh.theta_face_rad(), std::move(cells), bx_row, by_col);
  return SlabCase{std::move(mesh), std::move(problem)};
}

// Reference fluxes of the line: n + 1 faces, face k between the cells k - 1
// and k.  The neighbours wrap around (periodic) or repeat the end cell.
struct LineFluxes {
  std::vector<FaceFlux> f;
  long fallbacks = 0;
};
LineFluxes ReferenceFluxes(const LineFixture& L, int order, bool periodic, const SolverOptions& so) {
  const int n = static_cast<int>(L.q.size());
  const auto at = [&](int k) -> const LineState& {
    if (periodic) return L.q[((k % n) + n) % n];
    return L.q[std::min(std::max(k, 0), n - 1)];
  };
  // Left and right values of a cell at its two faces.
  const auto trace = [&](int k, double side) {
    const LineState& m = at(k - 1);
    const LineState& c = at(k);
    const LineState& p = at(k + 1);
    LineState out = c;
    if (order == 2) {
      out.rho = c.rho + side * 0.5 * McSlope(m.rho, c.rho, p.rho);
      out.p = c.p + side * 0.5 * McSlope(m.p, c.p, p.p);
      out.vn = c.vn + side * 0.5 * McSlope(m.vn, c.vn, p.vn);
      out.v1 = c.v1 + side * 0.5 * McSlope(m.v1, c.v1, p.v1);
      out.v2 = c.v2 + side * 0.5 * McSlope(m.v2, c.v2, p.v2);
      out.b1 = c.b1 + side * 0.5 * McSlope(m.b1, c.b1, p.b1);
      out.b2 = c.b2 + side * 0.5 * McSlope(m.b2, c.b2, p.b2);
    }
    return out;
  };
  LineFluxes out;
  out.f.resize(n + 1);
  for (int k = 0; k <= n; ++k) {
    FaceInput in;
    in.minus = ToPrimitive(trace(k - 1, +1.0), L.bn);
    in.plus = ToPrimitive(trace(k, -1.0), L.bn);
    in.Bn_T = L.bn;
    in.face_speed_m_s = 0.0;
    out.f[k] = Take(SolveFace(in, so), "reference face " + std::to_string(k));
    if (out.f[k].fallback != FallbackReason::none) ++out.fallbacks;
  }
  return out;
}

// One sample of the periodic slab against the reference fluxes: the edge
// voltages (`edge`) and the cell rates (`rate`), both in flux units.
void SampleAgainstLine(const LineFixture& L, Along dir, const std::string& solver, int order, Worst* edge, Worst* rate,
                       long* fallbacks) {
  const int across = 4;
  SlabCase c = LineSlab(L, dir, across);
  const MeridianMesh mesh = c.mesh;
  MeridianSolver s = Take(MeridianSolver::Create(std::move(c.mesh), c.problem,
                                                 SlabOptions(solver, order, MeridianBoundary::periodic, MeridianBoundary::periodic), 0.0),
                          "line slab");
  const MeridianSolver::OperatorSample op = Take(s.SampleOperator(), "sample");
  const LineFluxes ref = ReferenceFluxes(L, order, true, FaceOptions(solver));
  *fallbacks += ref.fallbacks;
  const int nx = mesh.nr(), ny = mesh.ntheta();
  const std::string tag = std::string(AlongName(dir)) + " limit " + solver + " order " + std::to_string(order);
  // Edge voltages.  x limit: E_z = -F(B_y) = -induction_t1; y limit:
  // E_z = +F(B_x) = +induction_t2.
  for (int i = 0; i <= nx; ++i)
    for (int j = 0; j <= ny; ++j) {
      const double want = dir == Along::x ? -ref.f[i].induction_t1 : ref.f[j].induction_t2;
      const double got = op.emf_V[mesh.edge(i, j)] / mesh.ring_length_m(i, j);
      edge->Add(std::fabs(got - want) / (kB0 * kU0),
                [&] { return tag + " edge (" + std::to_string(i) + "," + std::to_string(j) + ")"; });
    }
  // Cell rates per unit face area.
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j) {
      const std::size_t cidx = mesh.cell(i, j);
      const int k = dir == Along::x ? i : j;
      const FaceFlux& lo = ref.f[k];
      const FaceFlux& hi = ref.f[k + 1];
      // Area of the two faces across the line (unit depth) [m^2].
      const double area = dir == Along::x ? mesh.area_r_m2(i, j) : mesh.area_theta_m2(i, j);
      const double dmass = -(hi.mass - lo.mass), dmn = -(hi.momentum.x - lo.momentum.x),
                   dm1 = -(hi.momentum.y - lo.momentum.y), dm2 = -(hi.momentum.z - lo.momentum.z),
                   de = -(hi.energy - lo.energy), di1 = -(hi.induction_t1 - lo.induction_t1),
                   di2 = -(hi.induction_t2 - lo.induction_t2);
      // x limit: (n, t1, t2) = (x, y, z);  y limit: (n, t1, t2) = (y, z, x).
      const double got_n = dir == Along::x ? op.dpr[cidx] : op.dptheta[cidx];
      const double got_1 = dir == Along::x ? op.dptheta[cidx] : op.dlz[cidx];
      const double got_2 = dir == Along::x ? op.dlz[cidx] : op.dpr[cidx];
      // B_z is the second transverse component in the x limit, the first in the y limit.
      const double want_bz = dir == Along::x ? di2 : di1;
      const auto where = [&](const char* what) {
        return [&, what] { return tag + " " + what + " cell (" + std::to_string(i) + "," + std::to_string(j) + ")"; };
      };
      rate->Add(std::fabs(op.dmass[cidx] / area - dmass) / (kRho0 * kU0), where("mass"));
      rate->Add(std::fabs(got_n / area - dmn) / kP0, where("normal momentum"));
      rate->Add(std::fabs(got_1 / area - dm1) / kP0, where("first transverse momentum"));
      rate->Add(std::fabs(got_2 / area - dm2) / kP0, where("second transverse momentum"));
      rate->Add(std::fabs(op.detot[cidx] / area - de) / (kP0 * kU0), where("energy"));
      rate->Add(std::fabs(op.dflux_phi[cidx] / area - want_bz) / (kB0 * kU0), where("toroidal flux"));
    }
}

// One forced common step of the slab and of the planar column; the changes
// of the cell integrals per unit area and time, in flux units, away from the
// ends of the line.
void StepAgainstColumn(const LineFixture& L, Along dir, const std::string& solver, int order, Worst* worst) {
  const int n = static_cast<int>(L.q.size());
  const int margin = 8, across = 4;
  Require(n > 4 * margin, "line too short for the interior comparison");
  const double dt = 0.1 * L.h / L.smax;
  const std::string tag = std::string(AlongName(dir)) + " limit " + solver + " order " + std::to_string(order);

  // ---- the slab: exterior along the line, periodic across ---------------------
  SlabCase c = LineSlab(L, dir, across);
  const MeridianMesh mesh = c.mesh;
  const MeridianOptions opt = dir == Along::x ? SlabOptions(solver, order, MeridianBoundary::exterior, MeridianBoundary::periodic)
                                              : SlabOptions(solver, order, MeridianBoundary::periodic, MeridianBoundary::exterior);
  MeridianSolver s = Take(MeridianSolver::Create(std::move(c.mesh), c.problem, opt, 0.0), "column slab");
  const MeridianSolution before = s.solution();
  Need(s.Step(dt), "slab step");
  Require(s.counters().steps == 1 && s.counters().halvings == 0 && s.counters().last_dt_s == dt,
          tag + ": the slab did not take the forced step");
  const MeridianSolution& after = s.solution();

  // ---- the planar column ----------------------------------------------------------
  PlanarConfig cfg;
  cfg.cells = n;
  cfg.length_m = n * L.h;
  cfg.gamma = kGamma;
  cfg.mu0 = kMu0;
  cfg.Bx_T = L.bn;
  cfg.solver = SolverNamed(solver);
  cfg.reconstruction = order == 1 ? Reconstruction::constant : Reconstruction::mc;
  cfg.integrator = Integrator::ssprk2;
  cfg.timestep = TimestepRule::cellwise;
  cfg.left.exterior = ToPrimitive(L.q.front(), L.bn);
  cfg.right.exterior = ToPrimitive(L.q.back(), L.bn);
  const double dx = cfg.length_m / n;
  PlanarCells init;
  for (auto& v : init.q) v.resize(n);
  for (int k = 0; k < n; ++k) {
    const std::array<double, kComponents> u = CellIntegrals(ToPrimitive(L.q[k], L.bn), L.bn, dx, kGamma, kMu0);
    for (int m = 0; m < kComponents; ++m) init.q[m][k] = u[m];
  }
  PlanarColumn col = Take(PlanarColumn::Create(cfg, init), "planar column");
  Need(col.AdvanceTo(dt), "planar step");
  Require(col.diagnostics().accepted_steps == 1 && col.diagnostics().rejected_attempts == 0 &&
              col.diagnostics().last_dt_s == dt && col.time() == dt,
          tag + ": the planar column did not take the forced step");
  const PlanarCells& fin = col.cells();
  const auto planar_rate = [&](int m, int k) { return (fin.q[m][k] - init.q[m][k]) / dt; };

  // ---- comparison -----------------------------------------------------------------
  const int nx = mesh.nr(), ny = mesh.ntheta();
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j) {
      const int k = dir == Along::x ? i : j;
      if (k < margin || k >= n - margin) continue;
      const std::size_t cidx = mesh.cell(i, j);
      // Width of the cell across the line [m]: integrals per unit area of the
      // line's cross-section.
      const double w = dir == Along::x ? mesh.dtheta_rad(j) : mesh.dr_m(i);
      const auto slab_rate = [&](const std::vector<double>& a, const std::vector<double>& b) { return (a[cidx] - b[cidx]) / (w * dt); };
      const auto where = [&](const char* what) {
        return [&, what] { return tag + " step " + what + " cell (" + std::to_string(i) + "," + std::to_string(j) + ")"; };
      };
      const double mn = slab_rate(dir == Along::x ? after.pr : after.ptheta, dir == Along::x ? before.pr : before.ptheta);
      const double m1 = slab_rate(dir == Along::x ? after.ptheta : after.lz, dir == Along::x ? before.ptheta : before.lz);
      const double m2 = slab_rate(dir == Along::x ? after.lz : after.pr, dir == Along::x ? before.lz : before.pr);
      worst->Add(std::fabs(slab_rate(after.mass, before.mass) - planar_rate(kMass, k)) / (kRho0 * kU0), where("mass"));
      worst->Add(std::fabs(mn - planar_rate(kMomX, k)) / kP0, where("normal momentum"));
      worst->Add(std::fabs(m1 - planar_rate(kMomY, k)) / kP0, where("first transverse momentum"));
      worst->Add(std::fabs(m2 - planar_rate(kMomZ, k)) / kP0, where("second transverse momentum"));
      worst->Add(std::fabs(slab_rate(after.etot, before.etot) - planar_rate(kEnergy, k)) / (kP0 * kU0), where("energy"));
      // Out-of-plane field B_z: second transverse (planar B_z) in the x limit,
      // first transverse (planar B_y) in the y limit.
      const double bz = slab_rate(after.fluxes.flux_phi, before.fluxes.flux_phi);
      worst->Add(std::fabs(bz - planar_rate(dir == Along::x ? kBz : kBy, k)) / (kB0 * kU0), where("out-of-plane field"));
      // In-plane transverse field: the flux through the faces along the line
      // (per unit depth, no further division).
      if (dir == Along::x) {
        for (int jf = j; jf <= j + 1; ++jf) {
          const std::size_t f = mesh.conical_face(i, jf);
          const double r = (after.fluxes.flux_theta[f] - before.fluxes.flux_theta[f]) / dt;
          worst->Add(std::fabs(r - planar_rate(kBy, k)) / (kB0 * kU0), where("in-plane transverse field"));
        }
      } else {
        for (int fi = i; fi <= i + 1; ++fi) {
          const std::size_t f = mesh.radial_face(fi, j);
          const double r = (after.fluxes.flux_r[f] - before.fluxes.flux_r[f]) / dt;
          worst->Add(std::fabs(r - planar_rate(kBz, k)) / (kB0 * kU0), where("in-plane transverse field"));
        }
      }
    }
}

void OneDimensionalLimits(Rows& rows) {
  const LineFixture L = MakeLine(48, 20261219ull);
  for (Along dir : {Along::x, Along::y}) {
    const auto t_dir = Clock::now();
    Worst rate_all;
    long fb_all = 0;
    for (const char* solver : {"hlld", "hll"})
      for (int order : {1, 2}) {
        const auto t0 = Clock::now();
        Worst edge, rate;
        long fb = 0;
        SampleAgainstLine(L, dir, solver, order, &edge, &rate, &fb);
        fb_all += fb;
        rate_all.Merge(rate);
        const std::string name = std::string("edge.limit_") + AlongName(dir) + "." + solver + ".order" + std::to_string(order);
        rows.Judge(name, edge.value <= kFluxUnitGate, edge.value, kFluxUnitGate, "<=", "B0 u0 (flux unit of the induction equation)",
                   "planar face solver on states reconstructed by this test",
                   dir == Along::x ? "edge voltage equals minus the planar flux of B_y (A4)"
                                   : "edge voltage equals plus the planar flux of B_x (A4)",
                   edge.where, Since(t0),
                   {{"edges", static_cast<double>(edge.count)}, {"reference_faces_with_hll_substitute", static_cast<double>(fb)}});
      }
    // (b) one forced common step against the planar column.
    Worst step;
    for (const char* solver : {"hlld", "hll"})
      for (int order : {1, 2}) StepAgainstColumn(L, dir, solver, order, &step);
    const double measured = std::max(rate_all.value, step.value);
    rows.Judge(std::string("limit.fluid_rates_") + AlongName(dir), measured <= kFluxUnitGate, measured, kFluxUnitGate, "<=",
               "flux unit of each quantity", "planar face solver (rates) and PlanarColumn (one forced common step)",
               "rates of every cell integral equal the planar flux differences; one common step equals the planar column",
               rate_all.value >= step.value ? rate_all.where : step.where, Since(t_dir),
               {{"operator_rates_max", rate_all.value},
                {"common_step_max", step.value},
                {"rate_comparisons", static_cast<double>(rate_all.count)},
                {"step_comparisons", static_cast<double>(step.count)},
                {"reference_faces_with_hll_substitute", static_cast<double>(fb_all)}});
  }
}

// ---------------------------------------------------------------------------
// edge.constant_state
// ---------------------------------------------------------------------------
void ConstantState(Rows& rows) {
  const auto t0 = Clock::now();
  MeridianState q;
  q.rho = 1.3 * kRho0;
  q.p = 0.9 * kP0;
  q.v = {0.3 * kU0, -0.4 * kU0, 0.2 * kU0};
  q.B = {0.7 * kB0, 0.5 * kB0, -0.3 * kB0};
  const double ez = -(q.v.x * q.B.y - q.v.y * q.B.x);  // V/m
  Worst edge, rate;
  struct Variant {
    const char* name;
    MeridianMesh mesh;
    MeridianBoundary kind;
  };
  const double h = kLine_m / 12.0;
  std::vector<Variant> variants;
  variants.push_back({"uniform periodic", Take(MeridianMesh::CreateCartesian(0.0, 12 * h, 12, 0.0, 10 * h, 10), "mesh"),
                      MeridianBoundary::periodic});
  variants.push_back({"stretched zero-gradient",
                      Take(MeridianMesh::CartesianFromFaces({0.0, 0.7 * h, 1.1 * h, 2.6 * h, 3.0 * h, 4.9 * h, 5.5 * h, 7.0 * h},
                                                            {-2.0 * h, -1.2 * h, -0.9 * h, 0.4 * h, 1.0 * h, 2.9 * h}),
                           "mesh"),
                      MeridianBoundary::copy});
  for (const Variant& v : variants) {
    const int nx = v.mesh.nr(), ny = v.mesh.ntheta();
    for (const char* solver : {"hll", "hlld"})
      for (int order : {1, 2}) {
        auto problem = std::make_shared<CellwiseSlab>("constant-state", v.mesh.r_face_m(), v.mesh.theta_face_rad(),
                                                      std::vector<MeridianState>(static_cast<std::size_t>(nx) * ny, q),
                                                      std::vector<double>(ny, q.B.x), std::vector<double>(nx, q.B.y));
        MeridianSolver s = Take(MeridianSolver::Create(v.mesh, problem, SlabOptions(solver, order, v.kind, v.kind), 0.0), "constant state");
        const MeridianSolver::OperatorSample op = Take(s.SampleOperator(), "sample");
        const std::string tag = std::string(v.name) + " " + solver + " order " + std::to_string(order);
        for (int i = 0; i <= nx; ++i)
          for (int j = 0; j <= ny; ++j)
            edge.Add(std::fabs(op.emf_V[v.mesh.edge(i, j)] / v.mesh.ring_length_m(i, j) - ez) / (kB0 * kU0),
                     [&] { return tag + " edge (" + std::to_string(i) + "," + std::to_string(j) + ")"; });
        for (int i = 0; i < nx; ++i)
          for (int j = 0; j < ny; ++j) {
            const std::size_t c = v.mesh.cell(i, j);
            // All four faces of the cell [m^2].
            const double area = v.mesh.area_r_m2(i, j) + v.mesh.area_r_m2(i + 1, j) + v.mesh.area_theta_m2(i, j) +
                                v.mesh.area_theta_m2(i, j + 1);
            const auto where = [&] { return tag + " cell (" + std::to_string(i) + "," + std::to_string(j) + ")"; };
            rate.Add(std::fabs(op.dmass[c]) / (area * kRho0 * kU0), where);
            rate.Add(std::fabs(op.dpr[c]) / (area * kP0), where);
            rate.Add(std::fabs(op.dptheta[c]) / (area * kP0), where);
            rate.Add(std::fabs(op.dlz[c]) / (area * kP0), where);
            rate.Add(std::fabs(op.detot[c]) / (area * kP0 * kU0), where);
            rate.Add(std::fabs(op.dflux_phi[c]) / (area * kB0 * kU0), where);
          }
      }
  }
  rows.Judge("edge.constant_state", edge.value <= kFluxUnitGate && rate.value <= kFluxUnitGate, edge.value, kFluxUnitGate, "<=",
             "B0 u0 (flux unit of the induction equation)", "closed form E_z = -(v_x B_y - v_y B_x); a uniform state is stationary",
             "every edge voltage equals the closed form and every cell rate vanishes", edge.where, Since(t0),
             {{"edges", static_cast<double>(edge.count)}, {"cell_rates_max_flux_units", rate.value}});
}

// ---------------------------------------------------------------------------
// edge.four_state_corner.{hll,hlld}
// ---------------------------------------------------------------------------
// Weights and dissipation speeds of one fan (A4).
struct Fan {
  double am, ap, dm, dp;
};
// Two-wave closed forms of A4 from Davis bounds recomputed here.
Fan TwoWaveFan(const Primitive& minus, const Primitive& plus, double bn) {
  const double cl = FastSpeed(minus.rho, minus.p, bn, minus.B.y, minus.B.z);
  const double cr = FastSpeed(plus.rho, plus.p, bn, plus.B.y, plus.B.z);
  const double sl = std::min(minus.v.x - cl, plus.v.x - cr), sr = std::max(minus.v.x + cl, plus.v.x + cr);
  const double sp = std::max(0.0, sr), sm = std::max(0.0, -sl);
  Fan f;
  f.am = sp / (sp + sm);
  f.ap = sm / (sp + sm);
  f.dm = f.dp = sp * sm / (sp + sm);
  return f;
}

struct CornerStates {
  // Quadrants: s/n = south/north (low/high y), w/e = west/east (low/high x).
  MeridianState sw, se, nw, ne;
  double bx_s, bx_n;  // B_x of the two rows (continuous across x)
  double by_w, by_e;  // B_y of the two columns (continuous across y)
};

// Primitive of a quadrant in the frame of an x face, (n, t1, t2) = (x, y, z),
// or of a y face, (n, t1, t2) = (y, z, x).
Primitive FrameX(const MeridianState& q, double bx, double by) {
  Primitive w;
  w.rho = q.rho;
  w.p = q.p;
  w.v = {q.v.x, q.v.y, q.v.z};
  w.B = {bx, by, q.B.z};
  return w;
}
Primitive FrameY(const MeridianState& q, double bx, double by) {
  Primitive w;
  w.rho = q.rho;
  w.p = q.p;
  w.v = {q.v.y, q.v.z, q.v.x};
  w.B = {by, q.B.z, bx};
  return w;
}

struct CornerReference {
  double ez = 0.0;        // V/m
  bool fallback = false;  // a face of the corner used the HLL substitute
};

// The composition of A4 at the corner shared by the four quadrants.
CornerReference CornerVoltage(const CornerStates& c, const std::string& solver) {
  const SolverOptions so = FaceOptions(solver);
  // The four faces that meet at the corner and their two states.
  struct Face {
    Primitive minus, plus;
    double bn;
  };
  const Face xs{FrameX(c.sw, c.bx_s, c.by_w), FrameX(c.se, c.bx_s, c.by_e), c.bx_s};  // x face of the south row
  const Face xn{FrameX(c.nw, c.bx_n, c.by_w), FrameX(c.ne, c.bx_n, c.by_e), c.bx_n};  // x face of the north row
  const Face yw{FrameY(c.sw, c.bx_s, c.by_w), FrameY(c.nw, c.bx_n, c.by_w), c.by_w};  // y face of the west column
  const Face ye{FrameY(c.se, c.bx_s, c.by_e), FrameY(c.ne, c.bx_n, c.by_e), c.by_e};  // y face of the east column
  CornerReference out;
  Fan fan[4];
  const Face* faces[4] = {&xs, &xn, &yw, &ye};
  if (solver != "hll") {
    for (int k = 0; k < 4; ++k) {
      FaceInput in;
      in.minus = faces[k]->minus;
      in.plus = faces[k]->plus;
      in.Bn_T = faces[k]->bn;
      const FaceFlux f = Take(SolveFace(in, so), "corner face");
      if (f.fallback != FallbackReason::none) out.fallback = true;
      fan[k] = Fan{f.uct.a_minus, f.uct.a_plus, f.uct.d_minus, f.uct.d_plus};
    }
  }
  if (solver == "hll" || out.fallback)
    for (int k = 0; k < 4; ++k) fan[k] = TwoWaveFan(faces[k]->minus, faces[k]->plus, faces[k]->bn);
  const Fan& fxs = fan[0];
  const Fan& fxn = fan[1];
  const Fan& fyw = fan[2];
  const Fan& fye = fan[3];
  // Means over the two parallel faces of each fan.
  const double ax_w = 0.5 * (fxs.am + fxn.am), ax_e = 0.5 * (fxs.ap + fxn.ap);
  const double dx_w = 0.5 * (fxs.dm + fxn.dm), dx_e = 0.5 * (fxs.dp + fxn.dp);
  const double ay_s = 0.5 * (fyw.am + fye.am), ay_n = 0.5 * (fyw.ap + fye.ap);
  const double dy_s = 0.5 * (fyw.dm + fye.dm), dy_n = 0.5 * (fyw.dp + fye.dp);
  // Transverse velocities upwinded on the faces with each face's own weights:
  // v_x on the two y faces, v_y on the two x faces.
  const double vx_w = fyw.am * c.sw.v.x + fyw.ap * c.nw.v.x, vx_e = fye.am * c.se.v.x + fye.ap * c.ne.v.x;
  const double vy_s = fxs.am * c.sw.v.y + fxs.ap * c.se.v.y, vy_n = fxn.am * c.nw.v.y + fxn.ap * c.ne.v.y;
  // x fan: -v_x B_y and the dissipation of B_y across x; y fan: +v_y B_x and
  // minus the dissipation of B_x across y.
  out.ez = -(ax_w * vx_w * c.by_w + ax_e * vx_e * c.by_e) + (ay_s * vy_s * c.bx_s + ay_n * vy_n * c.bx_n) +
           (dx_e * c.by_e - dx_w * c.by_w) - (dy_n * c.bx_n - dy_s * c.bx_s);
  return out;
}

CornerStates DrawCorner(Draw& u) {
  CornerStates c;
  for (MeridianState* q : {&c.sw, &c.se, &c.nw, &c.ne}) {
    q->rho = kRho0 * (1.6 + 1.4 * u());
    q->p = kP0 * (1.525 + 1.475 * u());
    q->v = {0.8 * kU0 * u(), 0.8 * kU0 * u(), 0.8 * kU0 * u()};
    q->B = {0.0, 0.0, 1.5 * kB0 * u()};
  }
  c.bx_s = 1.5 * kB0 * u();
  c.bx_n = 1.5 * kB0 * u();
  c.by_w = 1.5 * kB0 * u();
  c.by_e = 1.5 * kB0 * u();
  return c;
}

void FourStateCorner(Rows& rows) {
  const int n = 8, half = 4, draws = 240;
  const double h = kLine_m / n;
  const MeridianMesh mesh = Take(MeridianMesh::CreateCartesian(0.0, n * h, n, 0.0, n * h, n), "corner mesh");
  for (const char* solver : {"hll", "hlld"}) {
    const auto t0 = Clock::now();
    Draw u(0xC0FFEE2026ull);
    Worst worst;
    long regular = 0, with_fallback = 0;
    for (int d = 0; d < draws; ++d) {
      const CornerStates c = DrawCorner(u);
      const CornerReference ref = CornerVoltage(c, solver);
      ++(ref.fallback ? with_fallback : regular);
      std::vector<MeridianState> cells(static_cast<std::size_t>(n) * n);
      std::vector<double> bx_row(n), by_col(n);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          cells[static_cast<std::size_t>(i) * n + j] = i < half ? (j < half ? c.sw : c.nw) : (j < half ? c.se : c.ne);
      for (int j = 0; j < n; ++j) bx_row[j] = j < half ? c.bx_s : c.bx_n;
      for (int i = 0; i < n; ++i) by_col[i] = i < half ? c.by_w : c.by_e;
      auto problem = std::make_shared<CellwiseSlab>("four-state-corner", mesh.r_face_m(), mesh.theta_face_rad(), cells, bx_row, by_col);
      for (int order : {1, 2}) {
        MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, SlabOptions(solver, order, MeridianBoundary::copy, MeridianBoundary::copy), 0.0),
                                "corner slab");
        const MeridianSolver::OperatorSample op = Take(s.SampleOperator(), "sample");
        const double got = op.emf_V[mesh.edge(half, half)] / mesh.ring_length_m(half, half);
        worst.Add(std::fabs(got - ref.ez) / (kB0 * kU0), [&] {
          return std::string(solver) + " draw " + std::to_string(d) + " order " + std::to_string(order) +
                 (ref.fallback ? " (two-wave stencil)" : "");
        });
      }
    }
    const std::string name = std::string("edge.four_state_corner.") + solver;
    if (std::string(solver) == "hlld" && (regular == 0 || with_fallback == 0)) {
      rows.Error(name, "the random corners did not contain both a regular corner and one with the HLL substitute");
      continue;
    }
    rows.Judge(name, worst.value <= kFluxUnitGate, worst.value, kFluxUnitGate, "<=", "B0 u0 (flux unit of the induction equation)",
               "composition of A4 written out in this test (two-wave closed forms; solver-reported coefficients for regular hlld corners)",
               "the shared corner voltage equals the separately coded composition for both orders", worst.where, Since(t0),
               {{"corners", static_cast<double>(draws)},
                {"regular_corners", static_cast<double>(regular)},
                {"corners_with_hll_substitute", static_cast<double>(with_fallback)}});
  }
}

// ---------------------------------------------------------------------------
// Bitwise comparison helpers
// ---------------------------------------------------------------------------
long DifferingWords(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return static_cast<long>(std::max(a.size(), b.size()));
  long n = 0;
  for (std::size_t k = 0; k < a.size(); ++k)
    if (std::memcmp(&a[k], &b[k], sizeof(double)) != 0) ++n;
  return n;
}
// Fluid and magnetic arrays and the clock.
long DifferingState(const MeridianSolution& a, const MeridianSolution& b, bool with_tags) {
  long n = DifferingWords(a.mass, b.mass) + DifferingWords(a.pr, b.pr) + DifferingWords(a.ptheta, b.ptheta) +
           DifferingWords(a.lz, b.lz) + DifferingWords(a.etot, b.etot) + DifferingWords(a.fluxes.flux_r, b.fluxes.flux_r) +
           DifferingWords(a.fluxes.flux_theta, b.fluxes.flux_theta) + DifferingWords(a.fluxes.flux_phi, b.fluxes.flux_phi);
  if (with_tags)
    for (int q = 0; q < kMeridianMaxTags; ++q) n += DifferingWords(a.tag_mass[q], b.tag_mass[q]);
  if (std::memcmp(&a.time_s, &b.time_s, sizeof(double)) != 0) ++n;
  if (a.generation != b.generation) ++n;
  return n;
}
long DifferingLedger(const MeridianRestart& a, const MeridianRestart& b) {
  long n = 0;
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    n += std::memcmp(a.boundary[q].data(), b.boundary[q].data(), 3 * sizeof(double)) != 0;
    n += std::memcmp(a.source[q].data(), b.source[q].data(), 3 * sizeof(double)) != 0;
    n += std::memcmp(a.equilibrium[q].data(), b.equilibrium[q].data(), 3 * sizeof(double)) != 0;
    n += std::memcmp(&a.initial_total[q], &b.initial_total[q], sizeof(double)) != 0;
  }
  return n;
}
long DifferingBytes(const std::vector<std::uint8_t>& a, const std::vector<std::uint8_t>& b) {
  if (a.size() != b.size()) return static_cast<long>(std::max(a.size(), b.size()));
  long n = 0;
  for (std::size_t k = 0; k < a.size(); ++k) n += a[k] != b[k];
  return n;
}

// ---------------------------------------------------------------------------
// A smooth two-dimensional flow on the periodic slab, used by the fault,
// rejection, restart and tag rows.  The field is separable (B_x depends on
// y, B_y on x), so it is divergence free on the mesh; velocity, density and
// pressure vary in both directions.  The optional tag is 1 inside a
// rectangle and 0 outside.
// ---------------------------------------------------------------------------
SlabCase SmoothSlab(int nx, int ny, bool with_tag) {
  const double two_pi = 2.0 * 3.14159265358979323846;
  const double h = kLine_m / nx;
  MeridianMesh mesh = Take(MeridianMesh::CreateCartesian(0.0, nx * h, nx, 0.0, ny * h, ny), "smooth slab mesh");
  std::vector<MeridianState> cells(static_cast<std::size_t>(nx) * ny);
  std::vector<double> bx_row(ny), by_col(nx);
  for (int j = 0; j < ny; ++j) bx_row[j] = kB0 * (0.6 + 0.3 * std::sin(two_pi * (j + 0.5) / ny));
  for (int i = 0; i < nx; ++i) by_col[i] = kB0 * (0.4 + 0.3 * std::cos(two_pi * (i + 0.5) / nx));
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j) {
      const double x = two_pi * (i + 0.5) / nx, y = two_pi * (j + 0.5) / ny;
      MeridianState q;
      q.rho = kRho0 * (1.2 + 0.3 * std::sin(x) * std::cos(y));
      q.p = kP0 * (1.0 + 0.2 * std::cos(x + y));
      q.v = {kU0 * (0.5 + 0.2 * std::sin(y)), kU0 * (0.3 + 0.2 * std::cos(x)), kU0 * 0.2 * std::sin(x - y)};
      q.B = {0.0, 0.0, kB0 * 0.3 * std::cos(x) * std::sin(y)};
      if (with_tag) q.fraction[0] = (i >= nx / 4 && i < nx / 2 && j >= ny / 4 && j < 3 * ny / 4) ? 1.0 : 0.0;
      cells[static_cast<std::size_t>(i) * ny + j] = q;
    }
  auto problem = std::make_shared<CellwiseSlab>("smooth-slab", mesh.r_face_m(), mesh.theta_face_rad(), std::move(cells), bx_row, by_col);
  return SlabCase{std::move(mesh), std::move(problem)};
}

MeridianSolver SmoothSolver(const SlabCase& c, MeridianOptions opt) {
  return Take(MeridianSolver::Create(c.mesh, c.problem, std::move(opt), 0.0), "smooth slab");
}

double InstantImbalance(const MeridianSolver& s) {
  const FluxImbalance m = s.Imbalance();
  return m.max_unsigned_Wb > 0.0 ? m.max_abs_Wb / m.max_unsigned_Wb : (m.max_abs_Wb == 0.0 ? 0.0 : 1.0);
}
double Closure(const MeridianLedgerLine& l) { return l.scale > 0.0 ? std::fabs(l.residual) / l.scale : std::fabs(l.residual); }
// Largest closure residual of the fluid and toroidal-flux ledgers.
double WorstClosure(const MeridianLedger& l) {
  return std::max({Closure(l.mass), Closure(l.pr), Closure(l.ptheta), Closure(l.lz), Closure(l.etot), Closure(l.flux_phi)});
}

// ---------------------------------------------------------------------------
// fault.reversed_face, fault.doubled_edge
// ---------------------------------------------------------------------------
void Faults(Rows& rows) {
  const SlabCase c = SmoothSlab(16, 12, false);
  const MeridianOptions base = SlabOptions("hlld", 2, MeridianBoundary::periodic, MeridianBoundary::periodic);
  const int steps = 4;
  const auto run = [&](MeridianFault fault) {
    MeridianOptions o = base;
    o.fault = fault;
    MeridianSolver s = SmoothSolver(c, o);
    for (int k = 0; k < steps; ++k) Need(s.Step(1e300), "fault run step");
    return s;
  };
  {
    const auto t0 = Clock::now();
    const MeridianSolver clean = run(MeridianFault::none), bad = run(MeridianFault::reversed_face);
    const double ok = Closure(clean.Ledger().mass), tripped = Closure(bad.Ledger().mass);
    rows.Judge("fault.reversed_face", tripped > kLedgerGate && ok <= kLedgerGate, tripped, kLedgerGate, ">",
               "summed absolute operands of the mass ledger", "conservation identity (opposite transfer through a shared face)",
               "a face that adds to both of its cells breaks the mass ledger; the same run without the defect closes",
               "radial face (nr/2, ntheta/2)", Since(t0), {{"closure_without_fault", ok}});
  }
  {
    const auto t0 = Clock::now();
    const MeridianSolver clean = run(MeridianFault::none), bad = run(MeridianFault::doubled_edge);
    const double ok = InstantImbalance(clean), tripped = InstantImbalance(bad);
    rows.Judge("fault.doubled_edge", tripped > kInstantGate && ok <= kInstantGate, tripped, kInstantGate, ">",
               "largest sum of unsigned face fluxes of a cell", "signed flux curl (divergence of the staggered field)",
               "a face that counts one edge voltage twice breaks the flux balance; the same run without the defect keeps it",
               "radial face (nr/2, ntheta/2)", Since(t0), {{"imbalance_without_fault", ok}});
  }
}

// ---------------------------------------------------------------------------
// rejection.parent_unchanged, rejection.halvings_bounded
// ---------------------------------------------------------------------------
void Rejection(Rows& rows) {
  const SlabCase c = SmoothSlab(16, 12, false);
  const MeridianOptions base = SlabOptions("hlld", 2, MeridianBoundary::periodic, MeridianBoundary::periodic);
  {
    const auto t0 = Clock::now();
    // Two accepted steps, then a step whose every attempt is rejected.
    std::vector<double> attempted;
    bool reject_all = false;
    MeridianOptions o = base;
    o.stage_fault = [&](int, double dt) {
      if (reject_all) attempted.push_back(dt);
      return reject_all;
    };
    MeridianSolver s = SmoothSolver(c, o);
    MeridianSolver twin = SmoothSolver(c, base);  // never fails
    for (int k = 0; k < 2; ++k) {
      Need(s.Step(1e300), "step");
      Need(twin.Step(1e300), "twin step");
    }
    const MeridianRestart parent = s.Snapshot();
    reject_all = true;
    const Status st = s.Step(1e300);
    reject_all = false;
    const MeridianRestart kept = s.Snapshot();
    long differing = DifferingState(parent.solution, kept.solution, true) + DifferingLedger(parent, kept);
    bool halved = attempted.size() == static_cast<std::size_t>(base.max_halvings) + 1;
    for (std::size_t k = 1; k < attempted.size(); ++k) halved = halved && attempted[k] == 0.5 * attempted[k - 1];
    const bool exhausted = !st.ok() && st.error().code == Code::exhausted;
    const bool history = kept.counters.halvings == parent.counters.halvings + attempted.size() && !kept.counters.last_rejection.empty() &&
                         kept.counters.steps == parent.counters.steps;
    // The next step is the one of a run that never failed.
    Need(s.Step(1e300), "step after the failure");
    Need(twin.Step(1e300), "twin step");
    const long after = DifferingState(s.solution(), twin.solution(), true) + DifferingLedger(s.Snapshot(), twin.Snapshot());
    rows.Judge("rejection.parent_unchanged", differing == 0 && after == 0 && exhausted && halved && history,
               static_cast<double>(differing + after), 0.0, "==", "differing binary64 words", "the parent state before the rejected step",
               "a step whose every attempt is rejected leaves the accepted state bitwise unchanged and reports exhaustion",
               "", Since(t0),
               {{"attempts", static_cast<double>(attempted.size())},
                {"reported_exhausted", exhausted ? 1.0 : 0.0},
                {"each_attempt_halved", halved ? 1.0 : 0.0},
                {"rejection_history_kept", history ? 1.0 : 0.0},
                {"words_differing_after_next_step", static_cast<double>(after)}});
  }
  {
    const auto t0 = Clock::now();
    // A step rejected m times: accepted with dt / 2^m for m <= max_halvings.
    std::uint64_t most = 0;
    bool consistent = true;
    double planned = 0.0;
    for (int m = 0; m <= base.max_halvings + 1; ++m) {
      int calls = 0;
      MeridianOptions o = base;
      o.stage_fault = [&calls, m](int attempt, double) {
        ++calls;
        return attempt < m;
      };
      MeridianSolver s = SmoothSolver(c, o);
      const Status st = s.Step(1e300);
      if (m == 0) planned = s.counters().last_dt_s;
      if (m <= base.max_halvings) {
        const bool ok = st.ok() && s.counters().steps == 1 && s.counters().halvings == static_cast<std::uint64_t>(m) &&
                        s.counters().last_dt_s == std::ldexp(planned, -m) && calls == m + 1;
        consistent = consistent && ok;
        if (st.ok()) most = std::max(most, s.counters().halvings);
      } else {
        const bool ok = !st.ok() && st.error().code == Code::exhausted && s.counters().steps == 0 &&
                        calls == base.max_halvings + 1 && s.solution().generation == 0;
        consistent = consistent && ok;
      }
    }
    rows.Judge("rejection.halvings_bounded", consistent && most == static_cast<std::uint64_t>(base.max_halvings),
               static_cast<double>(most), static_cast<double>(base.max_halvings), "<=", "halvings of one accepted step",
               "section 7: retry with half the timestep, at most eight halvings",
               "m rejections give an accepted step of dt / 2^m for m <= 8; nine rejections end the step with exhaustion",
               "", Since(t0), {{"every_case_consistent", consistent ? 1.0 : 0.0}});
  }
}

// ---------------------------------------------------------------------------
// restart.bitwise_replay, restart.after_rejection
// ---------------------------------------------------------------------------
void Restart(Rows& rows, const std::string& scratch_dir) {
  const SlabCase c = SmoothSlab(16, 12, true);
  MeridianOptions base = SlabOptions("hlld", 2, MeridianBoundary::periodic, MeridianBoundary::periodic);
  base.tags = 1;
  // Knots: the first lies inside a step of the free run, so it is landed on.
  const double t_cell = (kLine_m / 16) / (1.5 * kU0);
  const double knot = 2.3 * t_cell * 0.35, stop = 2.0 * knot;
  {
    const auto t0 = Clock::now();
    MeridianSolver a = SmoothSolver(c, base);
    Need(a.AdvanceTo(knot), "run to the knot");
    const std::string path = scratch_dir + "/restart_at_knot.bin";
    Need(WriteRestartFile(path, a.Snapshot()), "write restart");
    Need(a.AdvanceTo(stop), "uninterrupted run");
    const MeridianRestart record = Take(ReadRestartFile(path), "read restart");
    MeridianSolver b = Take(MeridianSolver::Restore(c.mesh, c.problem, base, record), "restore");
    const bool clock_at_knot = b.solution().time_s == knot;
    Need(b.AdvanceTo(stop), "continued run");
    const long differing = DifferingBytes(EncodeRestart(a.Snapshot()), EncodeRestart(b.Snapshot()));
    // Negative controls.
    std::vector<std::uint8_t> bytes = EncodeRestart(record);
    bytes[bytes.size() / 2] ^= 0x01;
    const auto damaged = DecodeRestart(bytes);
    const bool refuses_damage = !damaged.ok() && damaged.error().code == Code::corrupt;
    MeridianRestart stale = record;
    stale.solution.generation += 1;
    const auto r_stale = MeridianSolver::Restore(c.mesh, c.problem, base, stale);
    const bool refuses_generation = !r_stale.ok() && r_stale.error().code == Code::corrupt;
    MeridianOptions other = base;
    other.face.gamma = 1.4;
    const auto r_other = MeridianSolver::Restore(c.mesh, c.problem, other, record);
    const bool refuses_parameter = !r_other.ok() && r_other.error().code == Code::generation_conflict;
    rows.Judge("restart.bitwise_replay", differing == 0 && clock_at_knot && refuses_damage && refuses_generation && refuses_parameter,
               static_cast<double>(differing), 0.0, "==", "differing bytes of the complete restart record", "the uninterrupted run",
               "a run continued from a restart file written at a knot equals the uninterrupted run bit for bit; "
               "a damaged record, a changed generation and a changed physical parameter are refused",
               "", Since(t0),
               {{"steps", static_cast<double>(a.counters().steps)},
                {"clock_restored_at_knot", clock_at_knot ? 1.0 : 0.0},
                {"damaged_record_refused", refuses_damage ? 1.0 : 0.0},
                {"changed_generation_refused", refuses_generation ? 1.0 : 0.0},
                {"changed_parameter_refused", refuses_parameter ? 1.0 : 0.0}});
  }
  {
    const auto t0 = Clock::now();
    // (1) A run in which the third step is rejected once and then accepted.
    int step_index = 0;
    MeridianOptions with_hook = base;
    with_hook.stage_fault = [&step_index](int attempt, double) { return step_index == 2 && attempt == 0; };
    MeridianSolver a = SmoothSolver(c, with_hook);
    for (step_index = 0; step_index < 3; ++step_index) Need(a.Step(1e300), "step");
    const std::string path = scratch_dir + "/restart_after_rejection.bin";
    Need(WriteRestartFile(path, a.Snapshot()), "write restart");
    const MeridianRestart record = Take(ReadRestartFile(path), "read restart");
    const bool reason_kept = record.counters.halvings == 1 && !record.counters.last_rejection.empty();
    for (; step_index < 6; ++step_index) Need(a.Step(1e300), "uninterrupted step");
    MeridianSolver b = Take(MeridianSolver::Restore(c.mesh, c.problem, base, record), "restore");
    for (int k = 3; k < 6; ++k) Need(b.Step(1e300), "continued step");
    const long differing = DifferingBytes(EncodeRestart(a.Snapshot()), EncodeRestart(b.Snapshot()));
    // (2) A step that exhausts its retries: the clock does not advance, the
    // reason is kept, and a restart from that record continues as a run that
    // never failed.
    bool reject_all = false;
    MeridianOptions failing = base;
    failing.stage_fault = [&reject_all](int, double) { return reject_all; };
    MeridianSolver f = SmoothSolver(c, failing);
    MeridianSolver twin = SmoothSolver(c, base);
    for (int k = 0; k < 2; ++k) {
      Need(f.Step(1e300), "step");
      Need(twin.Step(1e300), "twin step");
    }
    const double clock_before = f.solution().time_s;
    reject_all = true;
    const Status st = f.Step(1e300);
    reject_all = false;
    const MeridianRestart stopped = Take(DecodeRestart(EncodeRestart(f.Snapshot())), "record after exhaustion");
    const bool clock_held = !st.ok() && stopped.solution.time_s == clock_before && stopped.solution.generation == 2 &&
                            !stopped.counters.last_rejection.empty();
    MeridianSolver g = Take(MeridianSolver::Restore(c.mesh, c.problem, base, stopped), "restore after exhaustion");
    Need(g.Step(1e300), "step after restore");
    Need(twin.Step(1e300), "twin step");
    const long differing2 = DifferingState(g.solution(), twin.solution(), true) + DifferingLedger(g.Snapshot(), twin.Snapshot());
    rows.Judge("restart.after_rejection", differing == 0 && differing2 == 0 && reason_kept && clock_held,
               static_cast<double>(differing + differing2), 0.0, "==", "differing bytes / binary64 words", "the uninterrupted run",
               "a restart written after a rejected candidate keeps the reason, does not advance the clock and continues bit for bit",
               "", Since(t0),
               {{"reason_kept_after_accepted_retry", reason_kept ? 1.0 : 0.0},
                {"clock_held_and_reason_kept_after_exhaustion", clock_held ? 1.0 : 0.0},
                {"words_differing_after_exhaustion_restart", static_cast<double>(differing2)}});
  }
}

// ---------------------------------------------------------------------------
// tag.bounds, tag.inert_unchanged
// ---------------------------------------------------------------------------
void Tags(Rows& rows) {
  const SlabCase c = SmoothSlab(24, 16, true);
  MeridianOptions with_tag = SlabOptions("hlld", 2, MeridianBoundary::periodic, MeridianBoundary::periodic);
  with_tag.tags = 1;
  MeridianOptions without = with_tag;
  without.tags = 0;
  const int steps = 40;
  const auto t0 = Clock::now();
  MeridianSolver a = SmoothSolver(c, with_tag), b = SmoothSolver(c, without);
  Worst excursion;
  long differing = 0;
  for (int k = 0; k < steps; ++k) {
    Need(a.Step(1e300), "tagged step");
    Need(b.Step(1e300), "untagged step");
    differing += DifferingState(a.solution(), b.solution(), false);
    const MeridianSolution& u = a.solution();
    for (std::size_t m = 0; m < u.mass.size(); ++m) {
      const double f = u.tag_mass[0][m] / u.mass[m];
      excursion.Add(std::max(std::max(-f, f - 1.0), 0.0), [&] { return "step " + std::to_string(k + 1) + " cell " + std::to_string(m); });
    }
  }
  const double tag_closure = Closure(a.Ledger().tag[0]);
  rows.Judge("tag.bounds", excursion.value <= kTagAllowance && tag_closure <= kLedgerGate, excursion.value, kTagAllowance, "<=",
             "tag mass fraction outside [0, 1]", "identity: a mass fraction lies in [0, 1]",
             "a discontinuous tag carried by a two-dimensional flow stays in [0, 1] and its ledger closes", excursion.where, Since(t0),
             {{"steps", static_cast<double>(steps)}, {"tag_ledger_closure", tag_closure}, {"halvings", static_cast<double>(a.counters().halvings)}});
  rows.Judge("tag.inert_unchanged", differing == 0 && a.counters().halvings == 0 && b.counters().halvings == 0,
             static_cast<double>(differing), 0.0, "==", "differing binary64 words over all steps", "the same run without the tag",
             "adding one inert tag leaves every fluid and magnetic array bitwise unchanged", "", Since(t0),
             {{"steps", static_cast<double>(steps)}});
}

// ---------------------------------------------------------------------------
// degeneracy.meridian.{pole,equator}
// ---------------------------------------------------------------------------
// Spherical problem of the replay: uniform density and pressure, a uniform
// velocity component, and either a purely radial field
//   B_r = s B* (r*/r)^2,  Psi = 2 pi s B* r*^2 (1 - cos theta)
// or a purely polar field with B_theta sin(theta) uniform,
//   B_theta = s B* / sin(theta),  Psi = -pi s B* (r^2 - r*^2),
// plus an optional weak toroidal field B_phi = beta R.
class ReplayProblem final : public MeridianProblem {
 public:
  enum class Kind { radial_field, polar_field };
  ReplayProblem(Kind kind, double rho, double p, double flow, double b_star, double r_star, double beta)
      : kind_(kind), rho_(rho), p_(p), flow_(flow), b_(b_star), r_(r_star), beta_(beta) {}
  std::string Name() const override { return kind_ == Kind::radial_field ? "replay-radial-field" : "replay-polar-field"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    MeridianState q;
    q.rho = rho_;
    q.p = p_;
    if (kind_ == Kind::radial_field) {
      q.v = {flow_, 0.0, 0.0};
      q.B = {b_ * (r_ / at.x1) * (r_ / at.x1), 0.0, beta_ * at.R_m};
    } else {
      q.v = {0.0, flow_, 0.0};
      q.B = {0.0, b_ / std::sin(at.x2), beta_ * at.R_m};
    }
    return q;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    if (kind_ == Kind::radial_field) {
      const double s = std::sin(0.5 * at.x2);  // 1 - cos(theta) = 2 sin^2(theta/2), exact at both poles
      return 2.0 * kPi * b_ * r_ * r_ * (at.R_m == 0.0 ? (at.x2 < 1.0 ? 0.0 : 2.0) : 2.0 * s * s);
    }
    return -kPi * b_ * (at.x1 - r_) * (at.x1 + r_);
  }

 private:
  Kind kind_;
  double rho_, p_, flow_, b_, r_, beta_;
};

// Whether the branch reported at a face of the two-dimensional update is
// the one the planar kernel reports for the same equal state.  At zero
// normal flow the contact is stationary and either neighbouring branch is
// the correct answer (section 7 exercise, tests/test_degeneracy.cpp).
bool BranchAgrees(std::uint8_t got, Branch want, bool stationary_contact) {
  if (got == static_cast<std::uint8_t>(want)) return true;
  if (!stationary_contact) return false;
  const auto pair = [&](Branch a, Branch b) {
    return (want == a || want == b) && (got == static_cast<std::uint8_t>(a) || got == static_cast<std::uint8_t>(b));
  };
  return pair(Branch::left_double_star, Branch::right_double_star) || pair(Branch::zero_bn_left_star, Branch::zero_bn_right_star);
}

void DegeneracyReplay(Rows& rows) {
  const double rho = kRho0;
  const double va = kU0;                       // Alfven speed at the target faces
  const double b_target = std::sqrt(kMu0 * rho) * va;  // normal field there
  for (const bool pole : {true, false}) {
    const auto t0 = Clock::now();
    const std::string name = pole ? "degeneracy.meridian.pole" : "degeneracy.meridian.equator";
    // Meshes.  Pole: a full shell; the target faces are the radial faces
    // i = nr/2 of the two rings next to the poles.  Equator: a wedge between
    // 45 and 135 degrees; the target faces are the conical faces on the
    // equator (j = ntheta/2), every radial cell.
    MeridianMeshSpec spec;
    spec.r_min_m = 1.0e9;
    spec.r_max_m = 2.0e9;
    spec.nr = 8;
    spec.ntheta = 16;
    if (!pole) {
      spec.theta_min_rad = 0.25 * kPi;
      spec.theta_max_rad = 0.75 * kPi;
    }
    const MeridianMesh mesh = Take(MeridianMesh::Create(spec), "replay mesh");
    const int nr = mesh.nr(), nt = mesh.ntheta(), it = nr / 2, jt = nt / 2;
    const double r_target = mesh.r_face_m()[it];
    Worst flux;
    long faces = 0, branch_mismatch = 0, substitutes = 0, degenerate = 0, steps_bad = 0;
    double worst_closure = 0.0, worst_drift = 0.0, worst_instant = 0.0, min_p = 1e300;
    for (const char* solver : {"hlld", "hll"})
      for (const double delta : {0.0, -1e-6, 1e-6})
        for (const double polarity : {1.0, -1.0})
          for (const double bt_ratio : {0.0, 1e-8})
            for (const double mach : {0.0, 0.25}) {
              const double a = va * (1.0 + delta), p = rho * a * a / kGamma, flow = mach * va;
              // Field scale: |B_n| = b_target on the target faces.  The polar
              // field has B_theta = B*/sin(theta) on a conical face.
              const double b_star = polarity * b_target * (pole ? 1.0 : mesh.sin_face(jt));
              // Weak toroidal field: |B_phi| = bt_ratio |B_n| at the lever arm of a target face.
              // (The rms lever arm: the one that carries the toroidal components of a face state, DECISIONS.md item 27.)
              const double lever_ref = pole ? mesh.radial_face_rms_lever_arm_m(it, 0) : mesh.conical_face_rms_lever_arm_m(it, jt);
              const double beta = bt_ratio * b_target / lever_ref;
              auto problem = std::make_shared<ReplayProblem>(pole ? ReplayProblem::Kind::radial_field : ReplayProblem::Kind::polar_field,
                                                             rho, p, flow, b_star, r_target, beta);
              MeridianOptions o;
              o.face = FaceOptions(solver);
              o.order = 2;
              o.inner = o.outer = MeridianBoundary::exterior;
              o.lower = o.upper = pole ? MeridianBoundary::axis : MeridianBoundary::exterior;
              MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, o, 0.0), "replay solver");
              const MeridianSolver::OperatorSample op = Take(s.SampleOperator(), "sample");
              const MeridianFluxes& stored = s.solution().fluxes;
              const std::string tag = std::string(solver) + " a/vA-1=" + Fmt(delta) + " polarity " + Fmt(polarity) + " Bt/Bn " +
                                      Fmt(bt_ratio) + " flow " + Fmt(mach);
              // One target face: the equal state, its physical flux, and the
              // planar kernel's report for it.
              const auto check = [&](bool radial, int i, int j) {
                const std::size_t f = radial ? mesh.radial_face(i, j) : mesh.conical_face(i, j);
                const double area = radial ? mesh.area_r_m2(i, j) : mesh.area_theta_m2(i, j);
                // Lever arms of the face (DECISIONS.md item 27).  For a
                // face-constant beta = B_phi / R the face means are
                //   <B_phi^2> = beta^2 <R^2>            -> state with the rms lever arm,
                //   int R (flux of v_phi) dA / area     -> that flux times the rms lever arm,
                //   int E_pol dl / length               -> the induction flux times line / rms.
                const double lever = radial ? mesh.radial_face_rms_lever_arm_m(i, j) : mesh.conical_face_rms_lever_arm_m(i, j);
                const double line =
                    (radial ? mesh.radial_face_line_lever_arm_m(i, j) : mesh.conical_face_line_lever_arm_m(i, j)) / lever;
                const double bn = (radial ? stored.flux_r[f] : stored.flux_theta[f]) / area;
                // Toroidal field at the face from the two adjacent cells' stored flux.
                const std::size_t c0 = radial ? mesh.cell(i - 1, j) : mesh.cell(i, j - 1), c1 = mesh.cell(i, j);
                const double beta0 = stored.flux_phi[c0] / (radial ? mesh.lever_section_m3(i - 1, j) : mesh.lever_section_m3(i, j - 1));
                const double beta1 = stored.flux_phi[c1] / mesh.lever_section_m3(i, j);
                const double bphi = 0.5 * (beta0 + beta1) * lever;
                // Equal state in the face frame.  Radial face: (n, t1, t2) =
                // (r, theta, phi); conical face: (theta, phi, r).
                Primitive q;
                q.rho = rho;
                q.p = p;
                q.v = {flow, 0.0, 0.0};
                q.B = radial ? Vec3{bn, 0.0, bphi} : Vec3{bn, bphi, 0.0};
                const PhysFlux want = PhysicalFluxOf(q, bn);
                const std::array<std::vector<double>, 5>& got = radial ? op.radial_flux : op.conical_flux;
                // Stored order: mass, radial momentum, polar momentum, axial angular momentum, energy.
                const double want_pr = radial ? want.mn : want.mt2, want_pt = radial ? want.mt1 : want.mn;
                const double want_lz = (radial ? want.mt2 : want.mt1) * lever;
                const double want_ind = (radial ? want.ind2 : want.ind1) * line;  // flux of B_phi, as a mean along the meridian trace
                const auto where = [&](const char* what) {
                  return [&, what] {
                    return tag + " " + (radial ? "radial" : "conical") + " face (" + std::to_string(i) + "," + std::to_string(j) + ") " + what;
                  };
                };
                flux.Add(std::fabs(got[0][f] / area - want.mass) / (rho * va), where("mass"));
                flux.Add(std::fabs(got[1][f] / area - want_pr) / (rho * va * va), where("radial momentum"));
                flux.Add(std::fabs(got[2][f] / area - want_pt) / (rho * va * va), where("polar momentum"));
                flux.Add(std::fabs(got[3][f] / area - want_lz) / (rho * va * va * lever), where("axial angular momentum"));
                flux.Add(std::fabs(got[4][f] / area - want.energy) / (rho * va * va * va), where("energy"));
                flux.Add(std::fabs((radial ? op.radial_induction_phi[f] : op.conical_induction_phi[f]) - want_ind) / (b_target * va),
                         where("toroidal induction"));
                // The planar kernel on the same equal state.
                FaceInput in;
                in.minus = in.plus = q;
                in.Bn_T = bn;
                const FaceFlux planar = Take(SolveFace(in, o.face), "planar kernel on the equal state");
                const std::uint8_t b = radial ? op.radial_branch[f] : op.conical_branch[f];
                const std::uint8_t fb = radial ? op.radial_fallback[f] : op.conical_fallback[f];
                const std::uint8_t dg = radial ? op.radial_degenerate[f] : op.conical_degenerate[f];
                if (!BranchAgrees(b, planar.branch, mach == 0.0) || fb != static_cast<std::uint8_t>(planar.fallback) ||
                    dg != (planar.degenerate_limit ? 1 : 0))
                  ++branch_mismatch;
                if (fb != static_cast<std::uint8_t>(FallbackReason::none)) ++substitutes;
                if (dg) ++degenerate;
                ++faces;
              };
              if (pole) {
                check(true, it, 0);
                check(true, it, nt - 1);
              } else {
                for (int i = 0; i < nr; ++i) check(false, i, jt);
              }
              // One step: finite conservative update, positive pressure, induction gates.
              const Status st = s.Step(1e300);
              if (!st.ok() || !(s.counters().min_p > 0.0) || !(s.counters().min_rho > 0.0)) {
                ++steps_bad;
              } else {
                min_p = std::min(min_p, s.counters().min_p / p);
                worst_closure = std::max(worst_closure, WorstClosure(s.Ledger()));
                // DECISIONS.md item 26: the section 11 drift (until 20 December 2026: max_flux_imbalance).
                worst_drift = std::max(worst_drift, s.counters().max_flux_drift);
                worst_instant = std::max(worst_instant, InstantImbalance(s));
              }
            }
    const bool met = flux.value <= kFluxUnitGate && branch_mismatch == 0 && steps_bad == 0 && worst_closure <= kLedgerGate &&
                     worst_drift <= kDriftGate && worst_instant <= kInstantGate;
    rows.Judge(name, met, flux.value, kFluxUnitGate, "<=", "flux unit (rho vA, rho vA^2, rho vA^3, B_n vA)",
               "physical flux of the equal state, coded in this test; branch report of the planar kernel",
               pole ? "radial faces next to both poles, field along the normal: physical flux, branch report, admissible step, ledgers, induction gates"
                    : "conical faces on the equator, field along the normal: physical flux, branch report, admissible step, ledgers, induction gates",
               flux.where, Since(t0),
               {{"target_faces", static_cast<double>(faces)},
                {"branch_report_mismatches", static_cast<double>(branch_mismatch)},
                {"faces_with_hll_substitute", static_cast<double>(substitutes)},
                {"faces_at_degenerate_limit", static_cast<double>(degenerate)},
                {"steps_not_admissible", static_cast<double>(steps_bad)},
                {"ledger_closure_max", worst_closure},
                {"flux_imbalance_drift_max", worst_drift},
                {"flux_imbalance_instant_max", worst_instant},
                {"min_pressure_over_initial", min_p}});
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "solver"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  auto scratch = ctx.value().ArtifactDir();
  if (!scratch.ok()) {
    std::cerr << scratch.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  RunFamily(rows, {"edge.constant_state"}, [&] { ConstantState(rows); });
  RunFamily(rows,
         {"edge.limit_x.hlld.order1", "edge.limit_x.hlld.order2", "edge.limit_x.hll.order1", "edge.limit_x.hll.order2",
          "edge.limit_y.hlld.order1", "edge.limit_y.hlld.order2", "edge.limit_y.hll.order1", "edge.limit_y.hll.order2",
          "limit.fluid_rates_x", "limit.fluid_rates_y"},
         [&] { OneDimensionalLimits(rows); });
  RunFamily(rows, {"edge.four_state_corner.hll", "edge.four_state_corner.hlld"}, [&] { FourStateCorner(rows); });
  RunFamily(rows, {"degeneracy.meridian.pole", "degeneracy.meridian.equator"}, [&] { DegeneracyReplay(rows); });
  RunFamily(rows, {"fault.reversed_face", "fault.doubled_edge"}, [&] { Faults(rows); });
  RunFamily(rows, {"rejection.parent_unchanged", "rejection.halvings_bounded"}, [&] { Rejection(rows); });
  RunFamily(rows, {"restart.bitwise_replay", "restart.after_rejection"}, [&] { Restart(rows, scratch.value()); });
  RunFamily(rows, {"tag.bounds", "tag.inert_unchanged"}, [&] { Tags(rows); });
  return rows.not_pass ? 1 : 0;
}
