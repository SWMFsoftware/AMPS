// tests/test_parallel_seams.cpp -- the rows of the groups `parallel` and
// `parallel-mpi` that look inside the pieces of the two-dimensional solver:
// what the two pieces at a seam hold of the same face, edge or cell, and what
// happens to the invariants when an exchange is disturbed.
//
// The program is built twice.  Without MPI it writes, for the group `parallel`,
//   copies   seam.copies, seam.trace
//   stokes   seam.flux_ct.stokes
//   faults   fault.ghost_wrong_neighbour, fault.face_copy, fault.voltage_not_sent
// and with AMHD_PARALLEL_TESTS_MPI=1, on four processes, for `parallel-mpi`,
//   copies   mpi.np4.seam_trace
//   stokes   mpi.np4.stokes
//
// The rows, gates, cases, grids and witnesses are those of Sections 4.3, 4.6
// and 5.2 of PARALLEL_TEST_PROPOSAL_v1.md (DECISIONS.md item 83); the pieces of
// fault.voltage_not_sent are those of PT-08 (items 84 and 85).
//
// How it looks inside.  The arrays of a piece are private to the source file of
// the solver, and the library does not return them.  This program compiles that
// source file into itself.  It tests the same source as the library, but not
// the same object file; all other rows of the two groups use the library.
//
// How it disturbs an exchange.  The solver calls an object for everything that
// crosses a seam (src/meridian_transport.hpp).  The fault rows put an object of
// their own before it, which passes every call on and then changes one thing in
// one piece.  The solver itself is not changed.

// The solver keeps its pieces in an unnamed namespace.  Compiled into another
// file, the members that have such types draw this warning; it says that they
// could not be shared between two files, which nothing here does.
#pragma GCC diagnostic ignored "-Wsubobject-linkage"
#include "meridian_solver.cpp"

#include "support/parallel_cases.hpp"

namespace AMPS::MHD {
// The private member `impl_` of the solver.  An explicit instantiation may name
// a private member; the friend function that it defines returns the object.
template <auto Member>
struct OpenSolver {
  friend auto& ImplOf(const MeridianSolver& s) { return *(s.*Member); }
};
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wnon-template-friend"
auto& ImplOf(const MeridianSolver& s);
#pragma GCC diagnostic pop
template struct OpenSolver<&MeridianSolver::impl_>;

// Inside the namespaces of the solver's source file, so that `Piece` and the
// numbers of the quantities are visible.
namespace {
namespace SeamTests {

using namespace TestSupport;
namespace P = TestSupport::Parallel;
using P::Case;
using P::Crew;
using P::Grid;
using P::Place;
using P::Tally;

// ---------------------------------------------------------------------------
// What a piece holds, on the indices of the whole mesh
// ---------------------------------------------------------------------------
// A layer has one place for every pair (i, j) with 0 <= i <= nr, 0 <= j <= nt
// of the mesh; cells, faces and edges use the part that they need.  Places
// that a piece does not hold carry a mark: a pattern of bits that no
// computation makes.  A value that the solver marked as foreign is not that
// pattern, and is compared.
struct Layer {
  const char* name;
  bool on_seam;               // an object that two pieces hold (seam.copies), or what a piece holds beyond its seam (seam.trace)
  std::vector<double> value;
};
using Sheet = std::vector<Layer>;
double Absent() {
  const std::uint64_t bits = 0x7ff8dead00000001u;
  double v;
  std::memcpy(&v, &bits, sizeof v);
  return v;
}
bool Same(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

class SheetMaker {
 public:
  SheetMaker(const Piece& p, const MeridianMesh& m) : p_(p), nr_(m.nr()), nt_(m.ntheta()), i0_(p.win.i0()), j0_(p.win.j0()) {}
  // `at(i, j)`: the value for the indices i, j of the piece, i_lo <= i < i_hi,
  // j_lo <= j < j_hi, of which those outside the mesh are left out.
  // `rows`, `columns`: how many the mesh has of the object.
  template <class At>
  void Add(const char* name, bool copy, int i_lo, int i_hi, int j_lo, int j_hi, int rows, int columns, At at) {
    Layer l{name, copy, std::vector<double>(static_cast<std::size_t>((nr_ + 1) * (nt_ + 1)), Absent())};
    for (int i = std::max(i_lo, -i0_); i < std::min(i_hi, rows - i0_); ++i)
      for (int j = std::max(j_lo, -j0_); j < std::min(j_hi, columns - j0_); ++j)
        l.value[static_cast<std::size_t>((i + i0_) * (nt_ + 1) + j + j0_)] = at(i, j);
    sheet.push_back(std::move(l));
  }
  // An array with one value for every radial face, conical face or edge that
  // the piece stores.  An array that this run does not use is empty.
  void Radial(const char* name, const std::vector<double>& a) {
    if (!a.empty()) Add(name, true, 0, p_.nr + 1, 0, p_.nt, nr_ + 1, nt_, [&](int i, int j) { return a[p_.win.radial_face(i, j)]; });
  }
  void Conical(const char* name, const std::vector<double>& a) {
    if (!a.empty()) Add(name, true, 0, p_.nr, 0, p_.nt + 1, nr_, nt_ + 1, [&](int i, int j) { return a[p_.win.conical_face(i, j)]; });
  }
  void Edge(const char* name, const std::vector<double>& a) {
    if (!a.empty()) Add(name, true, 0, p_.nr + 1, 0, p_.nt + 1, nr_ + 1, nt_ + 1, [&](int i, int j) { return a[p_.win.edge(i, j)]; });
  }
  Sheet sheet;

 private:
  const Piece& p_;
  int nr_, nt_, i0_, j0_;
};

// Row seam.copies: every face and edge that the piece stores.
Sheet Copies(const Piece& p, const MeridianMesh& m) {
  SheetMaker s(p, m);
  for (int q = 0; q < 5; ++q) {
    s.Radial("raw flux through a radial face", p.IR[q]);
    s.Conical("raw flux through a conical face", p.IT[q]);
    s.Radial("effective flux through a radial face", p.IRe[q]);
    s.Conical("effective flux through a conical face", p.ITe[q]);
  }
  for (int q = 0; q < p.ntag; ++q) {
    s.Radial("tag flux through a radial face", p.IRtag[q]);
    s.Conical("tag flux through a conical face", p.ITtag[q]);
  }
  s.Radial("raw induction flux of a radial face", p.FbR);
  s.Conical("raw induction flux of a conical face", p.FbT);
  s.Radial("effective induction flux of a radial face", p.FbRe);
  s.Conical("effective induction flux of a conical face", p.FbTe);
  s.Radial("magnetic flux of a radial face", p.sol.fluxes.flux_r);
  s.Conical("magnetic flux of a conical face", p.sol.fluxes.flux_theta);
  s.Edge("voltage of the first stage", p.k0.emf);
  s.Edge("raw voltage of the first stage", p.k0.raw_emf);
  if (p.sol.generation == 0) return std::move(s.sheet);  // no step yet, so no second stage
  s.Edge("voltage of the second stage", p.k1.emf);
  s.Edge("raw voltage of the second stage", p.k1.raw_emf);
  return std::move(s.sheet);
}
// Row seam.trace: ghost cells, their slopes, the marks beyond a seam, and the
// flag of every edge.
Sheet Traces(const Piece& p, const MeridianMesh& m) {
  SheetMaker s(p, m);
  const int NR = m.nr(), NT = m.ntheta();
  for (int v = 0; v < p.nv; ++v)
    s.Add("primitive of a cell", true, -G, p.nr + G, -G, p.nt + G, NR, NT, [&](int i, int j) { return p.W[p.pc(i, j) + static_cast<std::size_t>(v)]; });
  if (p.opt.order == 2)
    for (int v = 0; v < p.nv; ++v)
      for (auto a : {&Piece::Sr, &Piece::St})
        s.Add("slope in a cell", true, -1, p.nr + 1, -1, p.nt + 1, NR, NT, [&](int i, int j) { return (p.*a)[p.pc(i, j) + static_cast<std::size_t>(v)]; });
  // The first row beyond an outer and the first column beyond an upper seam;
  // no face needs the cell beyond both, and the piece does not form it.
  if (!p.shock_cell.empty())
    s.Add("mark of a cell", true, 0, p.nr + (p.seam_outer ? 1 : 0), 0, p.nt + (p.seam_upper ? 1 : 0), NR, NT, [&](int i, int j) {
      if (i == p.nr && j == p.nt) return Absent();
      if (i == p.nr) return static_cast<double>(p.shock_row[static_cast<std::size_t>(j)]);
      if (j == p.nt) return static_cast<double>(p.shock_column[static_cast<std::size_t>(i)]);
      return static_cast<double>(p.shock_cell[p.win.cell(i, j)]);
    });
  // Only the owner composes the voltage of an edge: against one piece only.
  s.Add("two-wave flag of an edge", false, p.rf0, p.nr + 1, p.cf0, p.nt + 1, NR + 1, NT + 1,
        [&](int i, int j) { return static_cast<double>(p.edge_hll[p.win.edge(i, j)]); });
  return std::move(s.sheet);
}

// The sheets of all pieces, by their numbers.  On processes only the root gets
// them, which always has a piece.
using MakeSheet = Sheet (*)(const Piece&, const MeridianMesh&);
std::vector<Sheet> AllSheets(const MeridianSolver& s, const Crew& crew, MakeSheet make) {
  std::vector<Sheet> out;
  for (const auto& p : ImplOf(s).pieces) out.push_back(make(*p, s.mesh()));
  if (!crew.group()) return out;
  // One piece in each of the first processes, and every one forms the same list
  // of layers; the processes beyond the last piece have none.
  std::vector<double> mine;
  if (!out.empty())
    for (const Layer& l : out.front()) mine.insert(mine.end(), l.value.begin(), l.value.end());
  const auto all = crew.Everyone(mine);
  if (!crew.root()) return {};
  const Sheet form = out.front();  // for the names and sizes
  out.clear();
  for (int n = 0; n < s.layout().pieces(); ++n) {
    const std::vector<double>& theirs = all[static_cast<std::size_t>(n)];
    Sheet sheet = form;
    std::size_t at = 0;
    for (Layer& l : sheet) {
      Require(at + l.value.size() <= theirs.size(), "every process holds the same layers");
      std::copy_n(theirs.begin() + static_cast<std::ptrdiff_t>(at), l.value.size(), l.value.begin());
      at += l.value.size();
    }
    Require(at == theirs.size(), "every process holds the same layers");
    out.push_back(std::move(sheet));
  }
  return out;
}

// Every value that two pieces hold must be the same in both, and every value of
// a piece that of the solver in one piece.  Returns how many values are held by
// two pieces.  On processes the root compares for all.
std::uint64_t CompareSheets(const MeridianSolver& one, const MeridianSolver& cut, const Crew& crew, MakeSheet make, const Place& at, Tally* t) {
  const Sheet whole = make(*ImplOf(one).pieces.front(), one.mesh());
  const std::vector<Sheet> sheets = AllSheets(cut, crew, make);
  if (!crew.root()) return 1;
  std::uint64_t shared = 0;
  for (std::size_t n = 0; n < sheets.size(); ++n) {
    Require(sheets[n].size() == whole.size(), "a piece has the layers of the whole mesh");
    for (std::size_t l = 0; l < whole.size(); ++l) {
      const Layer &a = whole[l], &b = sheets[n][l];
      const auto name = [&](std::size_t k, const std::string& other) {
        const std::size_t wide = static_cast<std::size_t>(one.mesh().ntheta() + 1);
        return std::string(b.name) + " (" + std::to_string(k / wide) + ", " + std::to_string(k % wide) + "), piece " + std::to_string(n) + " against " + other;
      };
      for (std::size_t k = 0; k < b.value.size(); ++k) {
        if (Same(b.value[k], Absent())) continue;
        ++t->compared;
        if (!Same(a.value[k], b.value[k])) t->Miss(1, at.Text() + ", " + name(k, "one piece"));
        if (!b.on_seam) continue;
        for (std::size_t o = n + 1; o < sheets.size(); ++o) {
          const double other = sheets[o][l].value[k];
          if (Same(other, Absent())) continue;
          ++shared;
          ++t->compared;
          if (!Same(other, b.value[k])) t->Miss(1, at.Text() + ", " + name(k, "piece " + std::to_string(o)));
        }
      }
    }
  }
  return shared;
}

// The number of pieces in the solver itself (Section 2, rule 6).
void RequirePieces(const MeridianSolver& s, Grid g, const Crew& crew) {
  const auto& pieces = ImplOf(s).pieces;
  bool right = static_cast<int>(pieces.size()) == (!crew.group() ? g.pieces() : crew.rank() < g.pieces() ? 1 : 0);
  for (std::size_t n = 0; right && n < pieces.size(); ++n) {
    const P::Block b = P::BlockOf(s.mesh(), g, crew.group() ? crew.rank() : static_cast<int>(n));
    right = b.any && pieces[n]->nr == b.nr() && pieces[n]->nt == b.nt() && pieces[n]->win.i0() == b.i0 && pieces[n]->win.j0() == b.j0;
  }
  if (!crew.All(right)) throw std::runtime_error("the mesh is not cut as asked: grid " + g.Name());
}

// The grids of Section 3 that have a seam.
std::vector<Grid> GridsHere(const Case& c, const Crew& crew) {
  std::vector<Grid> grids = crew.group() ? P::SharedGrids(c, crew.size()) : P::LocalGrids(c);
  grids.erase(std::remove(grids.begin(), grids.end(), Grid{1, 1}), grids.end());
  return grids;
}

// ---------------------------------------------------------------------------
// seam.copies and seam.trace
// ---------------------------------------------------------------------------
void SeamRows(const P::Writer& w, const Crew& crew) {
  const auto t0 = P::Clock::now();
  Tally copies, traces;
  std::string missing;
  for (const char* family : {"cap", "rough_shell", "torsional"}) {
    P::Seen seen;
    for (const Case& c : P::CasesOf(family)) {
      for (Grid g : GridsHere(c, crew)) {
        P::Solvers one = P::MakeOne(c), cut = P::MakeCut(c, g, crew.group());
        RequirePieces(cut.front(), g, crew);
        const MeridianSolution start = one.front().solution();
        // An evaluation of the accepted state in both solvers.  It changes
        // nothing that a step uses.
        const auto evaluate = [&](const Place& at) {
          Require(one.front().SampleOperator().ok(), "the operator of the solver in one piece: " + at.Text());
          Require(crew.All(cut.front().SampleOperator().ok() || !crew.root()), "the operator of the cut solver: " + at.Text());
        };
        const auto compare = [&](int step) {
          const Place at{c.name, g, step};
          // The copies as the step left them: those of its last evaluation,
          // which made the update.  At the start nothing has been evaluated.
          if (step == 0) evaluate(at);
          const std::uint64_t a = CompareSheets(one.front(), cut.front(), crew, Copies, at, &copies);
          // At the end of a step the cells of a piece already have the new
          // state, but its ghost cells are filled in the next evaluation.
          if (step > 0) evaluate(at);
          const std::uint64_t b = CompareSheets(one.front(), cut.front(), crew, Traces, at, &traces);
          Require(a > 0 && b > 0, "two pieces hold the same objects: " + at.Text());
        };
        compare(0);
        for (int step = 1; step <= c.steps; ++step) {
          const Status a = P::Advance(&one, c.stop_s), b = P::Advance(&cut, c.stop_s);
          copies.Same(P::Full(a) == P::Full(b), {c.name, g, step}, "outcome of the step: [" + P::Full(a) + "] [" + P::Full(b) + "]");
          if (!crew.All(P::Full(a) == P::Full(b)) || !a.ok()) break;
          compare(step);
        }
        seen.Add(one, c, start);
      }
    }
    missing += seen.Missing(family);
  }
  if (!crew.group()) {
    w.Zero("seam.copies", copies, Since(t0), missing);
    w.Zero("seam.trace", traces, Since(t0), missing);
    return;
  }
  // One row takes both on processes.
  Tally both = copies;
  both.compared += traces.compared;
  if (both.differ == 0) both.first = traces.first;
  both.differ += traces.differ;
  w.Zero("mpi.np4.seam_trace", both, Since(t0), missing);
}

// ---------------------------------------------------------------------------
// seam.flux_ct.stokes
// ---------------------------------------------------------------------------
// A gas that moves in all directions in a field that is given by an arbitrary
// smooth flux function [Wb], zero on the axis:
//   Psi = pi R^2 B0 (1 + 0.3 z + 0.2 R^2 - 0.1 z^3),   R and z in m, B0 in T.
class StokesProblem final : public MeridianProblem {
 public:
  std::string Name() const override { return "parallel-test-stokes"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    MeridianState s;
    const double sine = std::sin(at.x2);
    s.rho = 1.0 + 0.2 * at.z_m;
    s.p = 1.0 + 0.1 * at.x1;
    s.v = {0.3 + 0.1 * at.z_m, 0.2 * sine, 0.4 * sine * at.x1};
    s.B = {0.0, 0.0, 0.2 * P::UnitField() * sine};
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    const double R2 = at.R_m * at.R_m, z = at.z_m;
    return kPi * R2 * 0.5 * P::UnitField() * (1.0 + 0.3 * z + 0.2 * R2 - 0.1 * z * z * z);
  }
};
void StokesRow(const P::Writer& w, const Crew& crew, const std::string& name) {
  const auto t0 = P::Clock::now();
  constexpr int kSteps = 4;
  Tally t;
  double most = 0.0;  // the largest voltage met, so that the rates are not all zero
  for (int order : {1, 2}) {
    Case c = P::OneArm("stokes", "stokes" + P::OrderText(order), P::ShellMesh(30, 18), std::make_shared<StokesProblem>(), P::CommonOptions(order), 1.0, kSteps);
    const MeridianMesh& m = c.mesh();
    const int nr = m.nr(), nt = m.ntheta();
    const std::size_t wide = static_cast<std::size_t>(nt + 1);
    const auto index = [wide](int i, int j) { return static_cast<std::size_t>(i) * wide + static_cast<std::size_t>(j); };
    // The flux function at every corner, evaluated here.
    std::vector<double> psi(static_cast<std::size_t>(nr + 1) * wide);
    for (int i = 0; i <= nr; ++i)
      for (int j = 0; j <= nt; ++j) {
        MeridianPoint at;
        at.x1 = m.r_face_m()[static_cast<std::size_t>(i)];
        at.x2 = m.theta_face_rad()[static_cast<std::size_t>(j)];
        at.R_m = at.x1 * m.sin_face(j);
        at.z_m = at.x1 * m.cos_face(j);
        psi[index(i, j)] = Take(c.arms.front().problem->PsiWb(at), "flux function");
      }
    for (Grid g : GridsHere(c, crew)) {
      P::Solvers cut = P::MakeCut(c, g, crew.group());
      RequirePieces(cut.front(), g, crew);
      // A face counts as one at a seam when an end of it lies on a seam.
      const auto at_seam = [&](int i, int j) {
        bool on = false;
        for (int a = 1; a < g.r; ++a) on = on || i == a * nr / g.r;
        for (int b = 1; b < g.t; ++b) on = on || j == b * nt / g.t;
        return on;
      };
      for (int step = 0; step <= kSteps; ++step) {
        if (step > 0) Need(P::Advance(&cut, c.stop_s), c.name);
        const Place at{c.name, g, step};
        Require(crew.All(cut.front().SampleOperator().ok() || !crew.root()), "the operator of the cut solver");
        const auto make = [](const Piece& p, const MeridianMesh& mesh) {
          SheetMaker s(p, mesh);
          s.Radial("magnetic flux", p.sol.fluxes.flux_r);
          s.Conical("magnetic flux", p.sol.fluxes.flux_theta);
          s.Radial("rate", p.k0.dfr);
          s.Conical("rate", p.k0.dft);
          s.Edge("voltage", p.k0.emf);
          return std::move(s.sheet);
        };
        const std::vector<Sheet> sheets = AllSheets(cut.front(), crew, make);
        if (!crew.root()) continue;
        // The voltage of an edge from its owner: the piece with the lowest
        // number among those that hold it.
        std::vector<double> volt(psi.size(), Absent());
        for (std::size_t n = sheets.size(); n-- > 0;)
          for (std::size_t k = 0; k < volt.size(); ++k)
            if (!Same(sheets[n][4].value[k], Absent())) volt[k] = sheets[n][4].value[k];
        for (double v : volt) most = std::max(most, std::fabs(v));
        // The ends of a radial face lie in the direction of the angle, those of
        // a conical face in that of the radius.  Outward flux through a radial
        // face is the flux function at its upper end minus that at its lower
        // end; through a conical face, toward larger angle, that at the inner
        // end minus that at the outer end.  The voltage 2 pi R E_phi lowers
        // the flux function: the rates follow with the opposite sign.
        for (std::size_t n = 0; n < sheets.size(); ++n)
          for (int i = 0; i <= nr; ++i)
            for (int j = 0; j <= nt; ++j) {
              const std::size_t here = index(i, j);
              const std::string where = " of piece " + std::to_string(n) + ", (" + std::to_string(i) + ", " + std::to_string(j) + ")";
              const auto check = [&](double got, double plus, double minus, const char* what) {
                t.Value(P::Over(got - (plus - minus), std::fabs(plus) + std::fabs(minus)), at, what + where);
              };
              if (j < nt && !Same(sheets[n][0].value[here], Absent()) && (at_seam(i, j) || at_seam(i, j + 1))) {
                const std::size_t upper = index(i, j + 1);
                if (step == 0) check(sheets[n][0].value[here], psi[upper], psi[here], "flux of a radial face");
                check(sheets[n][2].value[here], volt[here], volt[upper], "rate of a radial face");
              }
              if (i < nr && !Same(sheets[n][1].value[here], Absent()) && (at_seam(i, j) || at_seam(i + 1, j))) {
                const std::size_t outer = index(i + 1, j);
                if (step == 0) check(sheets[n][1].value[here], psi[here], psi[outer], "flux of a conical face");
                check(sheets[n][3].value[here], volt[outer], volt[here], "rate of a conical face");
              }
            }
      }
    }
  }
  P::Writer x = w;
  x.AtMost(name, t, 1e-13, "difference / summed absolute operands", Since(t0), most > 0.0 || !crew.root() ? "" : "a voltage did not occur; ",
           {{"largest_voltage_V", most}});
}

// ---------------------------------------------------------------------------
// Fault controls (Section 4.6)
// ---------------------------------------------------------------------------
// Passes every call on.  While `active`, `disturb` is called after an exchange.
class Between final : public MeridianPieceTransport {
 public:
  using Disturb = std::function<void(MeridianExchange)>;
  Between(std::unique_ptr<MeridianPieceTransport> inner, Disturb disturb) : inner_(std::move(inner)), disturb_(std::move(disturb)) {}
  bool active = false;
  Status Attach(const MeridianLayout& l, const std::vector<MeridianSeamPiece*>& p) override { return inner_->Attach(l, p); }
  void Exchange(MeridianExchange what) override {
    inner_->Exchange(what);
    if (active) disturb_(what);
  }
  Status Agree(const MeridianOutcome& mine, double* bound) override { return inner_->Agree(mine, bound); }

 private:
  std::unique_ptr<MeridianPieceTransport> inner_;
  Disturb disturb_;
};
constexpr int kDisturbedStep = 20;  // the disturbance of the cap has passed the seams

struct Tripped {
  Tally tally;       // of the comparison, right after the step
  int disturbed = 0; // how often something was changed
};
// Runs the cap to the end of step 20 on `g`, disturbed during that step when
// `with` is set, and returns what `judge` finds then.
Tripped Disturbed(Grid g, bool with, const std::function<bool(MeridianExchange, std::vector<std::unique_ptr<Piece>>&)>& change,
                  const std::function<void(const MeridianSolver&, const MeridianSolver&, const Place&, Tally*)>& judge) {
  const Crew alone;
  const Case c = P::CapCase(2, false);
  Tripped out;
  P::Solvers one = P::MakeOne(c), cut = P::MakeCut(c, g, nullptr);
  RequirePieces(cut.front(), g, alone);
  auto& inside = ImplOf(cut.front());
  auto between = std::make_unique<Between>(std::move(inside.transport), [&](MeridianExchange what) { out.disturbed += change(what, inside.pieces) ? 1 : 0; });
  Between* const handle = between.get();
  inside.transport = std::move(between);
  for (int step = 1; step <= kDisturbedStep; ++step) {
    handle->active = with && step == kDisturbedStep;
    Need(P::Advance(&one, c.stop_s), c.name);
    const Status b = P::Advance(&cut, c.stop_s);
    if (step < kDisturbedStep) Need(b, c.name + " on " + g.Name());
  }
  judge(one.front(), cut.front(), {c.name, g, kDisturbedStep}, &out.tally);
  return out;
}
// A run of incoming bytes of piece `p` across `side`.
std::vector<MeridianSeamRun> Incoming(Piece& p, MeridianExchange what, MeridianSeam side) {
  std::vector<MeridianSeamRun> runs;
  p.SeamRuns(what, side, false, &runs);
  return runs;
}
void FaultRows(const P::Writer& w) {
  const Crew alone;
  Rows& rows = *w.rows;
  // A row passes when its quantity breaks the gate with the defect and keeps
  // it without; a defect that was never planted is no control.
  const auto put = [&](const std::string& name, const Tripped& bad, const Tripped& good, double with, double without, double gate, const std::string& unit,
                       const std::string& what, P::Clock::time_point t0) {
    if (bad.disturbed == 0 || good.disturbed != 0 || good.tally.compared == 0) return rows.Error(name, "the defect was not planted as declared");
    rows.Judge(name, with > gate && without <= gate, with, gate, ">", unit, "the same run without the defect",
               what + "; without the defect " + std::to_string(without), bad.tally.differ > 0 ? bad.tally.first : bad.tally.where, Since(t0),
               {{"without_the_defect", without}, {"times_planted", static_cast<double>(bad.disturbed)}});
  };
  RunFamily(rows, {"fault.ghost_wrong_neighbour"}, [&] {
    const auto t0 = P::Clock::now();
    const auto change = [](MeridianExchange what, std::vector<std::unique_ptr<Piece>>& pieces) {
      if (what != MeridianExchange::cells_radial) return false;
      const auto inner = Incoming(*pieces[1], what, MeridianSeam::inner), outer = Incoming(*pieces[1], what, MeridianSeam::outer);
      Require(inner.size() == outer.size() && !inner.empty(), "the ghost rows of both sides have the same form");
      for (std::size_t n = 0; n < inner.size(); ++n) {
        Require(inner[n].bytes == outer[n].bytes, "the ghost rows of both sides have the same length");
        std::swap_ranges(inner[n].data, inner[n].data + inner[n].bytes, outer[n].data);
      }
      return true;
    };
    const Grid g{4, 1};
    const auto judge = [&](const MeridianSolver& one, const MeridianSolver& cut, const Place& at, Tally* t) { P::SameState(one, cut, g, alone, at, t); };
    const Tripped bad = Disturbed(g, true, change, judge), good = Disturbed(g, false, change, judge);
    put("fault.ghost_wrong_neighbour", bad, good, static_cast<double>(bad.tally.differ), static_cast<double>(good.tally.differ), 0.0, "values that differ",
        "the comparison of fields.identical after the step with the defect", t0);
  });
  RunFamily(rows, {"fault.face_copy"}, [&] {
    const auto t0 = P::Clock::now();
    const auto change = [](MeridianExchange what, std::vector<std::unique_ptr<Piece>>& pieces) {
      if (what != MeridianExchange::faces) return false;
      Piece& beyond = *pieces[1];
      std::size_t largest = beyond.win.radial_face(0, 0);
      for (int j = 0; j < beyond.nt; ++j)
        if (std::fabs(beyond.IRe[qE][beyond.win.radial_face(0, j)]) > std::fabs(beyond.IRe[qE][largest])) largest = beyond.win.radial_face(0, j);
      beyond.IRe[qE][largest] *= 1.0 + 1e-9;
      return true;
    };
    const auto judge = [&](const MeridianSolver& one, const MeridianSolver& cut, const Place& at, Tally* t) { CompareSheets(one, cut, alone, Copies, at, t); };
    const Tripped bad = Disturbed({2, 1}, true, change, judge), good = Disturbed({2, 1}, false, change, judge);
    put("fault.face_copy", bad, good, static_cast<double>(bad.tally.differ), static_cast<double>(good.tally.differ), 0.0, "values that differ",
        "the comparison of seam.copies after the step with the defect", t0);
  });
  RunFamily(rows, {"fault.voltage_not_sent"}, [&] {
    const auto t0 = P::Clock::now();
    const auto change = [](MeridianExchange what, std::vector<std::unique_ptr<Piece>>& pieces) {
      if (what != MeridianExchange::voltages) return false;
      const auto runs = Incoming(*pieces[1], what, MeridianSeam::inner);
      Require(!runs.empty(), "the piece beyond receives voltages");
      for (const MeridianSeamRun& r : runs) std::memset(r.data, 0, r.bytes);
      return true;
    };
    const Grid g{4, 1};
    // The flux of the cells at the seam against that of the start, which is
    // that of the solver in one piece at the same start.
    const Case c = P::CapCase(2, false);
    const auto judge = [&](const MeridianSolver&, const MeridianSolver& cut, const Place& at, Tally* t) {
      Tally start;
      P::FluxWatch watch(P::CellsAtSeams(c.mesh(), g), &start, t);
      const P::Solvers fresh = P::MakeCut(c, g, nullptr);
      watch.Start(P::OwnersFluxes(fresh.front(), g, alone), c.mesh().ntheta(), at);
      watch.After(P::OwnersFluxes(cut, g, alone), P::EdgeAbs(cut, alone), c.mesh().nr(), c.mesh().ntheta(), at);
    };
    const Tripped bad = Disturbed(g, true, change, judge), good = Disturbed(g, false, change, judge);
    put("fault.voltage_not_sent", bad, good, bad.tally.largest, good.tally.largest, 1.0, "largest ratio to its limit, as seam.flux_ct.drift",
        "the drift of the flux after the step with the defect", t0);
  });
}

int Run(int argc, char** argv) {
#if defined(AMHD_PARALLEL_TESTS_MPI) && AMHD_PARALLEL_TESTS_MPI
  const P::MpiCrew crew(MPI_COMM_WORLD);
  constexpr bool kProcesses = true;
#else
  const Crew crew;
  constexpr bool kProcesses = false;
#endif
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  const std::string only = args.ok() ? args.value().get("only") : "";
  if (!args.ok() || (!only.empty() && only != "copies" && only != "stokes" && (kProcesses || only != "faults"))) {
    if (crew.root())
      std::cerr << "usage: --group-dir DIR --group GROUP --test-name NAME [--only copies|stokes" << (kProcesses ? "]" : "|faults]") << '\n';
    return 2;
  }
  if (kProcesses && crew.size() != 4) {
    if (crew.root()) std::cerr << "the rows of this program are those of 4 processes\n";
    return 2;
  }
  // Only the root has the rows.
  const Args& a = args.value();
  Result<RunContext> ctx = MakeError(Code::unsupported, "test", "not the root");
  if (crew.root()) ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "seams"));
  if (!crew.All(ctx.ok() || !crew.root())) {
    if (crew.root()) std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  if (ctx.ok()) rows.ctx = &ctx.value();
  P::Writer w;
  w.rows = crew.root() ? &rows : nullptr;
  w.crew = &crew;
  const auto want = [&](const char* part) { return only.empty() || only == part; };
  // An exception on one of several processes ends all of them (main): the
  // others would wait for it.  The rows are then missing, and the receipt says so.
  const auto family = [&](const std::vector<std::string>& names, const std::function<void()>& body) { kProcesses ? body() : RunFamily(rows, names, body); };
  if (want("copies")) family({"seam.copies", "seam.trace"}, [&] { SeamRows(w, crew); });
  if (want("stokes")) family({"seam.flux_ct.stokes"}, [&] { StokesRow(w, crew, kProcesses ? "mpi.np4.stokes" : "seam.flux_ct.stokes"); });
  if (!kProcesses && want("faults")) FaultRows(w);
  return crew.All(rows.not_pass == 0) ? 0 : 1;
}

}  // namespace SeamTests
}  // namespace
}  // namespace AMPS::MHD

int main(int argc, char** argv) {
#if defined(AMHD_PARALLEL_TESTS_MPI) && AMHD_PARALLEL_TESTS_MPI
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  int status = 2;
  try {
    status = AMPS::MHD::SeamTests::Run(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 3);
  }
  MPI_Finalize();
  return status;
#else
  return AMPS::MHD::SeamTests::Run(argc, argv);
#endif
}
