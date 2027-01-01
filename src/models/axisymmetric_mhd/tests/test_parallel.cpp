// tests/test_parallel.cpp -- the group `parallel`: the two-dimensional solver
// with its mesh cut into pieces that all live in this process, against the
// solver in one piece.  Everything here goes through the public interface of
// the library.  tests/test_parallel_seams.cpp has the rows of the group that
// look inside the pieces.
//
// The rows, gates, cases, grids and witnesses are those of Section 4 of
// PARALLEL_TEST_PROPOSAL_v1.md (DECISIONS.md item 83) with the changes PT-08 to
// PT-14 of the owner (items 84 and 85).  The comparisons and the
// runs are in tests/support/parallel_cases.hpp, which the rows on several
// processes use as well (tests/test_parallel_mpi.cpp).
//
//   geometry    window.geometry, layout.*
//   equality    fields, masks, counters and bookkeeping.*, ledger.*
//   situations  options.global_index, partition.*
//   failures    rejection.global, error.identity
//   restart     restart.*
//   flux        seam.flux_ct.initial, seam.flux_ct.drift
#include <sys/stat.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>

#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_window.hpp"
#include "amps_mhd/sha256.hpp"
#include "support/parallel_cases.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using namespace AMPS::MHD::TestSupport::Parallel;

namespace {

const Crew kAlone;  // one process, no group

// ---------------------------------------------------------------------------
// geometry
// ---------------------------------------------------------------------------
// Every measure that a window forwards, for all pieces of `g`, and two rows and
// columns beyond each side as far as the mesh has them.
void WindowsOf(const MeridianMesh& m, const std::string& name, Grid g, Tally* t) {
  constexpr int kGhost = 2;  // layers of ghost cells of the solver
  const Place at{name, g, 0};
  for (int n = 0; n < g.pieces(); ++n) {
    const Block b = BlockOf(m, g, n);
    const MeridianWindow w = Take(MeridianWindow::Create(m, b.i0, b.nr(), b.j0, b.nt()), "window");
    t->Same(w.nr() == b.nr() && w.ntheta() == b.nt() && w.i0() == b.i0 && w.j0() == b.j0 && w.spherical() == m.spherical(), at, "size and place");
    t->Same(w.cells() == static_cast<std::size_t>(b.nr() * b.nt()) && w.radial_faces() == static_cast<std::size_t>((b.nr() + 1) * b.nt()) &&
                w.conical_faces() == static_cast<std::size_t>(b.nr() * (b.nt() + 1)) &&
                w.edges() == static_cast<std::size_t>((b.nr() + 1) * (b.nt() + 1)),
            at, "numbers of cells, faces and edges");
    t->Same(w.touches_inner() == (b.i0 == 0) && w.touches_outer() == (b.i1 == m.nr()) && w.touches_lower() == (b.j0 == 0) &&
                w.touches_upper() == (b.j1 == m.ntheta()),
            at, "sides on the boundary");
    const int i_lo = std::max(-kGhost, -b.i0), i_hi = std::min(b.nr() + kGhost, m.nr() - b.i0);
    const int j_lo = std::max(-kGhost, -b.j0), j_hi = std::min(b.nt() + kGhost, m.ntheta() - b.j0);
    for (int i = i_lo; i <= i_hi; ++i) {
      const int I = i + b.i0;
      const bool cell_i = i < i_hi;
      t->Bits(w.r_face_m()[i], m.r_face_m()[static_cast<std::size_t>(I)], at, "radius of a face");
      if (cell_i) {
        t->Bits(w.meridian_length_theta_m(i), m.meridian_length_theta_m(I), at, "length of a conical face");
        t->Bits(w.centroid_r_m(i), m.centroid_r_m(I), at, "radial centroid");
        t->Bits(w.conical_face_centroid_r_m(i), m.conical_face_centroid_r_m(I), at, "centroid of a conical face");
      }
      for (int j = j_lo; j <= j_hi; ++j) {
        const int J = j + b.j0;
        const bool cell_j = j < j_hi;
        t->Bits(w.ring_length_m(i, j), m.ring_length_m(I, J), at, "length of an edge");
        if (cell_j) {
          t->Bits(w.area_r_m2(i, j), m.area_r_m2(I, J), at, "area of a radial face");
          t->Bits(w.meridian_length_r_m(i, j), m.meridian_length_r_m(I, J), at, "length of a radial face");
          t->Bits(w.radial_face_rms_lever_arm_m(i, j), m.radial_face_rms_lever_arm_m(I, J), at, "rms lever arm of a radial face");
          t->Bits(w.radial_face_line_lever_arm_m(i, j), m.radial_face_line_lever_arm_m(I, J), at, "line lever arm of a radial face");
        }
        if (cell_i) {
          t->Bits(w.area_theta_m2(i, j), m.area_theta_m2(I, J), at, "area of a conical face");
          t->Bits(w.conical_face_rms_lever_arm_m(i, j), m.conical_face_rms_lever_arm_m(I, J), at, "rms lever arm of a conical face");
          t->Bits(w.conical_face_line_lever_arm_m(i, j), m.conical_face_line_lever_arm_m(I, J), at, "line lever arm of a conical face");
        }
        if (cell_i && cell_j) {
          t->Bits(w.volume_m3(i, j), m.volume_m3(I, J), at, "volume");
          t->Bits(w.lever_section_m3(i, j), m.lever_section_m3(I, J), at, "lever section");
          t->Bits(w.mean_lever_arm2_m2(i, j), m.mean_lever_arm2_m2(I, J), at, "mean square lever arm");
          t->Bits(w.inv_r_integral_m2(i, j), m.inv_r_integral_m2(I, J), at, "integral of 1/r");
          t->Bits(w.cot_over_r_integral_m2(i, j), m.cot_over_r_integral_m2(I, J), at, "integral of cot(theta)/r");
          t->Bits(w.cell_Br_T(i, j, 0.3, 1.7), m.cell_Br_T(I, J, 0.3, 1.7), at, "radial field of a cell");
          t->Bits(w.cell_Btheta_T(i, j, 0.3, 1.7), m.cell_Btheta_T(I, J, 0.3, 1.7), at, "polar field of a cell");
        }
      }
    }
    for (int j = j_lo; j <= j_hi; ++j) {
      const int J = j + b.j0;
      t->Bits(w.theta_face_rad()[j], m.theta_face_rad()[static_cast<std::size_t>(J)], at, "angle of a face");
      t->Bits(w.sin_face(j), m.sin_face(J), at, "sine of a face");
      t->Bits(w.cos_face(j), m.cos_face(J), at, "cosine of a face");
      t->Same(w.axis_face(j) == m.axis_face(J), at, "face on the axis");
      if (j == j_hi) continue;
      t->Bits(w.eta_width(j), m.eta_width(J), at, "width in the cosine");
      t->Bits(w.centroid_theta_rad(j), m.centroid_theta_rad(J), at, "angular centroid");
    }
    // Indices: those of the window count its own cells, faces and edges, those
    // of the mesh are found from the position.
    std::size_t cell = 0, radial = 0, conical = 0, edge = 0;
    const std::size_t nt = static_cast<std::size_t>(m.ntheta());
    for (int i = 0; i <= b.nr(); ++i)
      for (int j = 0; j <= b.nt(); ++j) {
        const std::size_t I = static_cast<std::size_t>(i + b.i0), J = static_cast<std::size_t>(j + b.j0);
        t->Same(w.edge(i, j) == edge++ && w.mesh_edge(i, j) == I * (nt + 1) + J, at, "index of an edge");
        if (j < b.nt()) t->Same(w.radial_face(i, j) == radial++ && w.mesh_radial_face(i, j) == I * nt + J, at, "index of a radial face");
        if (i < b.nr()) t->Same(w.conical_face(i, j) == conical++ && w.mesh_conical_face(i, j) == I * (nt + 1) + J, at, "index of a conical face");
        if (i < b.nr() && j < b.nt()) t->Same(w.cell(i, j) == cell++ && w.mesh_cell(i, j) == I * nt + J, at, "index of a cell");
      }
  }
}
void WindowRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  for (const Case& c : {ShockCase(2), RoughShellCase(2), TorsionalCase(2), CapCase(2, false)})
    for (Grid g : LocalGrids(c)) WindowsOf(c.mesh(), c.family, g, &t);
  w.Zero("window.geometry", t, Since(t0), "");
}

// `layout.ownership`.  The rule of the frozen proposal, applied by itself: the
// owner of a face or an edge is the owner of the cell with the lowest index
// among the physical cells that touch it.  The pieces are found from the cuts.
void OwnershipRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  std::uint64_t layouts = 0;
  for (int nr = 4; nr <= 41; ++nr)
    for (int nt = 4; nt <= 41; ++nt)
      for (int pr = 1; pr <= nr / kMeridianMinimumCut; ++pr)
        for (int pt = 1; pt <= nt / kMeridianMinimumCut; ++pt) {
          ++layouts;
          const Grid g{pr, pt};
          const Place at{"mesh " + std::to_string(nr) + "x" + std::to_string(nt), g, 0};
          const MeridianLayout l = Take(MeridianLayout::Create(nr, nt, pr, pt), "layout");
          // The owner of every cell from the blocks: exactly one each.
          std::vector<int> owner(static_cast<std::size_t>(nr * nt), -1);
          bool one_each = true;
          for (int a = 0; a < pr; ++a)
            for (int b = 0; b < pt; ++b)
              for (int i = l.radial_cut(a); i < l.radial_cut(a + 1); ++i)
                for (int j = l.angular_cut(b); j < l.angular_cut(b + 1); ++j) {
                  int& o = owner[static_cast<std::size_t>(i * nt + j)];
                  one_each = one_each && o == -1;
                  o = a * pt + b;
                }
          t.Same(one_each && std::count(owner.begin(), owner.end(), -1) == 0, at, "a cell with no owner or with two");
          t.Same(l.pieces() == pr * pt && l.radial_cut(0) == 0 && l.radial_cut(pr) == nr && l.angular_cut(0) == 0 && l.angular_cut(pt) == nt, at,
                 "the cuts span the mesh");
          for (int a = 0; a < pr; ++a) t.Same(l.radial_cut(a + 1) - l.radial_cut(a) >= kMeridianMinimumCut || pr == 1, at, "a part is too thin");
          for (int b = 0; b < pt; ++b) t.Same(l.angular_cut(b + 1) - l.angular_cut(b) >= kMeridianMinimumCut || pt == 1, at, "a part is too thin");
          // The lowest incident cell of the element between the cells i_a, i_b
          // and j_a, j_b, of which only those inside the mesh are physical.
          const auto lowest = [&](int i_a, int i_b, int j_a, int j_b) {
            int best = nr * nt;
            for (int i : {i_a, i_b})
              for (int j : {j_a, j_b})
                if (i >= 0 && i < nr && j >= 0 && j < nt) best = std::min(best, i * nt + j);
            return owner[static_cast<std::size_t>(best)];
          };
          for (int i = 0; i <= nr; ++i)
            for (int j = 0; j <= nt; ++j) {
              if (i < nr && j < nt) t.Same(l.owner_of_cell(i, j) == owner[static_cast<std::size_t>(i * nt + j)], at, "owner of a cell");
              if (j < nt) t.Same(l.owner_of_radial_face(i, j) == lowest(i - 1, i, j, j), at, "owner of a radial face");
              if (i < nr) t.Same(l.owner_of_conical_face(i, j) == lowest(i, i, j - 1, j), at, "owner of a conical face");
              t.Same(l.owner_of_edge(i, j) == lowest(i - 1, i, j - 1, j), at, "owner of an edge");
            }
        }
  w.Zero("layout.ownership", t, Since(t0), "", {{"layouts", static_cast<double>(layouts)}});
}

// `layout.one_piece`: the record holds every accumulator of a run.
void OnePieceRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  for (const char* family : {"constant", "torsional", "cap"})
    for (const Case& c : CasesOf(family)) {
      Solvers one = MakeOne(c), laid = MakeCut(c, {1, 1}, nullptr);
      for (int step = 1; step <= c.steps; ++step) {
        const Status a = Advance(&one, c.stop_s), b = Advance(&laid, c.stop_s);
        t.Same(Full(a) == Full(b), {c.name, {1, 1}, step}, "outcome of the step");
        if (!a.ok() || !b.ok()) break;
      }
      t.Array(EncodeRestart(one.front().Snapshot()), EncodeRestart(laid.front().Snapshot()), {c.name, {1, 1}, c.steps}, "byte of the restart record");
    }
  w.Zero("layout.one_piece", t, Since(t0), "");
}

void RefusalsRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  // Grids that a layout refuses.
  struct Bad {
    int nr, nt, pr, pt;
  };
  for (const Bad& b : {Bad{32, 16, 9, 1}, Bad{32, 16, 1, 5}, Bad{31, 16, 8, 1}, Bad{32, 15, 1, 4}, Bad{32, 16, 0, 1}, Bad{32, 16, 1, 0},
                       Bad{32, 16, -1, 2}, Bad{0, 16, 1, 1}, Bad{32, 0, 1, 1}, Bad{3, 16, 2, 1}}) {
    const auto l = MeridianLayout::Create(b.nr, b.nt, b.pr, b.pt);
    t.Same(!l.ok() && l.error().code == Code::invalid_input,
           {"mesh " + std::to_string(b.nr) + "x" + std::to_string(b.nt), {b.pr, b.pt}, 0}, "a layout is not refused: " + Full(StatusOf(l)));
  }
  // Layouts that fit a mesh, but not that of the solver.
  const auto refused = [&](const Case& c, int nr, int nt, Grid g, Code code, const std::string& what) {
    const Arm& a = c.arms.front();
    const auto s = MeridianSolver::Create(*a.mesh, a.problem, a.opt, a.start_s, Take(MeridianLayout::Create(nr, nt, g.r, g.t), "layout"));
    t.Same(!s.ok() && s.error().code == code, {c.name, g, 0}, what + " is not refused as documented: " + Full(StatusOf(s)));
  };
  const Case cap = CapCase(2, false);
  refused(cap, 33, 16, {2, 1}, Code::invalid_input, "a layout for another number of rows");
  refused(cap, 32, 17, {1, 2}, Code::invalid_input, "a layout for another number of columns");
  refused(cap, 16, 32, {2, 2}, Code::invalid_input, "a layout for the turned mesh");
  // Smaller than the mesh: every piece lies inside it, so that nothing but the
  // comparison of the two sizes can refuse these.
  refused(cap, 31, 16, {2, 1}, Code::invalid_input, "a layout for fewer rows");
  refused(cap, 32, 15, {1, 2}, Code::invalid_input, "a layout for fewer columns");
  refused(cap, 24, 12, {2, 2}, Code::invalid_input, "a layout for fewer rows and columns");
  const Case y_periodic = ConstantCase(2, MeridianBoundary::copy, MeridianBoundary::periodic);
  const Case x_periodic = ConstantCase(2, MeridianBoundary::periodic, MeridianBoundary::copy);
  refused(y_periodic, 31, 17, {1, 2}, Code::unsupported, "a cut across the periodic direction y");
  refused(y_periodic, 31, 17, {2, 2}, Code::unsupported, "a cut across the periodic direction y");
  refused(x_periodic, 31, 17, {2, 1}, Code::unsupported, "a cut across the periodic direction x");
  refused(x_periodic, 31, 17, {2, 2}, Code::unsupported, "a cut across the periodic direction x");
  // The same at a restart.
  Solvers one = MakeOne(cap);
  Need(Advance(&one, cap.stop_s), "step");
  const Arm& a = cap.arms.front();
  for (const int nr : {31, 33}) {
    const auto s = MeridianSolver::Restore(*a.mesh, a.problem, a.opt, one.front().Snapshot(), Take(MeridianLayout::Create(nr, 16, 2, 1), "layout"));
    t.Same(!s.ok() && s.error().code == Code::invalid_input, {cap.name, {2, 1}, 1},
           "a restart with a layout for " + std::to_string(nr) + " rows is not refused as documented: " + Full(StatusOf(s)));
  }
  // Two solvers in lockstep that are cut in two ways.
  Solvers wide = MakeCut(cap, {2, 1}, nullptr), high = MakeCut(cap, {1, 2}, nullptr);
  for (const Status& st : {MeridianSolver::StepLockstep({&wide.front(), &high.front()}, cap.stop_s),
                           MeridianSolver::AdvanceLockstep({&wide.front(), &high.front()}, cap.stop_s)})
    t.Same(!st.ok() && st.error().code == Code::invalid_input, {cap.name, {2, 1}, 0}, "a lockstep of two layouts is not refused as documented: " + Full(st));
  Writer x = w;
  x.oracle = "the codes that the headers of the layout and of the solver document";
  x.Zero("layout.refusals", t, Since(t0), "");
}

// ---------------------------------------------------------------------------
// equality
// ---------------------------------------------------------------------------
std::vector<std::string> EqualityNames(const std::string& family) {
  std::vector<std::string> out = {"fields.identical." + family, "masks.identical." + family, "counters.identical." + family};
  if (family != "loop") out.push_back("ledger.closure." + family);
  return out;
}
void EqualityRows(Rows& rows, const Writer& w) {
  Tally books, sides;
  const auto start = Clock::now();
  bool complete = true;
  for (const std::string& family : Families()) {
    bool done = false;
    RunFamily(rows, EqualityNames(family), [&] {
      const auto t0 = Clock::now();
      Tally fields, masks, counters, closure, difference;
      Seen seen;
      Judged j;
      j.fields = &fields;
      j.masks = &masks;
      j.counters = &counters;
      j.books = &books;
      j.sides = &sides;
      j.closure = &closure;
      j.difference = &difference;
      for (const Case& c : CasesOf(family)) Walk(c, LocalGrids(c), kAlone, j, &seen);
      const std::string missing = seen.Missing(family);
      const double s = Since(t0);  // of the whole case: its rows are judged together
      w.Zero("fields.identical." + family, fields, s, missing, seen.Numbers());
      w.Zero("masks.identical." + family, masks, s, missing, seen.Numbers());
      w.Zero("counters.identical." + family, counters, s, missing, seen.Numbers());
      if (family != "loop") {  // its fluid is frozen: the ledger closes by construction
        w.AtMost("ledger.closure." + family, closure, kLedgerLimit, "residual / scale", s, missing);
        w.Measured("ledger.difference." + family, difference, "difference / scale", "ledger terms against one piece", s);
      }
      done = true;
    });
    complete = complete && done;
  }
  RunFamily(rows, {"bookkeeping.identical", "bookkeeping.side_totals"}, [&] {
    Require(complete, "a case of the group did not end");
    w.Zero("bookkeeping.identical", books, Since(start), "");
    w.AtMost("bookkeeping.side_totals", sides, kLedgerLimit, "difference / scale", Since(start), "");
  });
}

// ---------------------------------------------------------------------------
// situations
// ---------------------------------------------------------------------------
// Options that name a face or cells of the mesh, set where the grids cut.
void GlobalIndexRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  Judged j;
  j.fields = j.masks = j.counters = &t;
  std::uint64_t forced = 0, marked = 0;
  for (int order : {1, 2})
    for (Case c : {ConstantCase(order, MeridianBoundary::copy, MeridianBoundary::copy), ShockCase(order)}) {
      const int nr = c.mesh().nr(), nt = c.mesh().ntheta(), i = nr / 2, k = nt / 2;  // the seams of 2x2
      const std::string name = c.name;
      // A two-wave face on the radial seam, beside it, inside a piece, and at
      // the corner of four pieces.
      for (const auto& f : std::vector<std::pair<int, int>>{{i, 2}, {i + 1, 2}, {i - 1, 2}, {i / 2, 3}, {i, k}, {i, k - 1}}) {
        c.arms.front().opt.force_two_wave_radial_face = f.first * nt + f.second;
        c.name = name + ", two-wave face (" + std::to_string(f.first) + ", " + std::to_string(f.second) + ")";
        Seen seen;
        Walk(c, {{2, 1}, {1, 2}, {2, 2}, {3, 3}}, kAlone, j, &seen);
        forced += seen.fallbacks;
      }
      c.arms.front().opt.force_two_wave_radial_face = -1;
      // Listed cells on both sides of the radial and of the angular seam.
      std::vector<std::size_t> cells;
      for (int d : {-1, 0}) {
        cells.push_back(static_cast<std::size_t>((i + d) * nt + 3));
        cells.push_back(static_cast<std::size_t>(5 * nt + k + d));
        for (int e : {-1, 0}) cells.push_back(static_cast<std::size_t>((i + d) * nt + k + e));
      }
      std::sort(cells.begin(), cells.end());
      for (std::size_t alone = 0; alone <= cells.size(); ++alone) {  // each by itself, then all
        const std::vector<std::size_t> list = alone < cells.size() ? std::vector<std::size_t>{cells[alone]} : cells;
        MeridianOptions& o = c.arms.front().opt;
        o.shock_switch = MeridianShockSwitch::pressure_jump_1;
        o.shock_switch_threshold = 1.0;
        o.shock_switch_test_cells = std::make_shared<const std::vector<std::size_t>>(list);
        c.name = name + ", listed cells from " + std::to_string(list.front());
        Seen seen;
        Walk(c, {{2, 1}, {1, 2}, {2, 2}, {3, 3}}, kAlone, j, &seen);
        marked += seen.marked;
      }
    }
  std::string missing;
  if (forced == 0) missing += "a forced face did not occur; ";
  if (marked == 0) missing += "a listed cell did not occur; ";
  w.Zero("options.global_index", t, Since(t0), missing, {{"forced_faces", static_cast<double>(forced)}, {"marked_cells", static_cast<double>(marked)}});
}
void PartitionRows(Rows& rows, const Writer& w) {
  RunFamily(rows, {"partition.pole"}, [&] {
    const auto t0 = Clock::now();
    Tally t;
    Seen torsional, rough;
    PoleCuts(kAlone, {{1, 4}, {2, 4}}, &t, &torsional, &rough);
    w.Zero("partition.pole", t, Since(t0), torsional.Missing("torsional") + rough.Missing("rough_shell"));
  });
  RunFamily(rows, {"partition.driver_seam"}, [&] {
    const auto t0 = Clock::now();
    Tally t;
    Seen seen;
    DriverCuts(kAlone, &t, &seen);
    w.Zero("partition.driver_seam", t, Since(t0), seen.Missing("cap"));
  });
  RunFamily(rows, {"partition.lower_wall"}, [&] {
    const auto t0 = Clock::now();
    Tally t;
    Seen seen;
    WallCuts(kAlone, &t, &seen);
    w.Zero("partition.lower_wall", t, Since(t0), seen.Missing("wall"));
  });
  RunFamily(rows, {"partition.shock_seam"}, [&] {
    const auto t0 = Clock::now();
    Tally t;
    std::uint64_t both = 0;
    const std::string missing = ShockCuts(kAlone, &t, &both);
    w.Zero("partition.shock_seam", t, Since(t0), missing, {{"pairs_of_marked_cells_across_a_seam", static_cast<double>(both)}});
  });
}

// ---------------------------------------------------------------------------
// failures
// ---------------------------------------------------------------------------
void RejectionRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  const Rejections r = RejectedSteps(kAlone, LocalGrids, &t);
  std::string missing;
  if (r.by_hook == 0) missing += "a rejection by the hook did not occur; ";
  if (r.by_cell == 0) missing += "a rejection that came from a cell did not occur; ";
  w.Zero("rejection.global", t, Since(t0), missing,
         {{"rejected_by_the_hook", static_cast<double>(r.by_hook)}, {"rejected_by_a_cell", static_cast<double>(r.by_cell)}});
}
void ErrorRow(const Writer& w) {
  const auto t0 = Clock::now();
  Tally t;
  const Planting p = PlantedFailures(kAlone, LocalGrids, &t);
  std::string missing;
  if (p.trials == 0) missing += "failures in two pieces at once did not occur; ";
  if (p.higher_first == 0) missing += "a first failure in the piece with the higher number did not occur; ";
  if (p.two_loops == 0) missing += "failures in two loops at once did not occur; ";
  if (p.exhausted == 0) missing += "a step that no halving saves did not occur; ";
  w.Zero("error.identity", t, Since(t0), missing,
         {{"failures_in_two_pieces", static_cast<double>(p.trials)}, {"first_in_the_higher_piece", static_cast<double>(p.higher_first)},
          {"failures_in_two_loops", static_cast<double>(p.two_loops)}});
}

// ---------------------------------------------------------------------------
// restart
// ---------------------------------------------------------------------------
const std::vector<std::pair<Grid, Grid>> kChanges = {{{1, 1}, {2, 2}}, {{2, 2}, {1, 1}}, {{3, 1}, {1, 3}}, {{3, 3}, {2, 1}}};

std::string FileText(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  Require(!bytes.empty(), path + " can be read");
  return bytes;
}
void PutText(const std::string& path, const std::string& bytes) {
  std::ofstream out(path, std::ios::binary);
  out << bytes;
  Require(static_cast<bool>(out.flush()), path + " is written");
}
// Copies the bundle `from`, written by a run in several pieces, to `to` with
// another word for the partition.  Returns the identity of the copy.
std::string CopyWithWord(const std::string& from, const std::string& to, const std::string& word) {
  Require(mkdir(to.c_str(), 0755) == 0, to + " is made");
  for (const char* file : {kRestartPayloadRecordPath, kRestartPayloadConfigPath, "index.tsv"}) PutText(to + "/" + file, FileText(from + "/" + file));
  std::string root = FileText(from + "/" + kRestartPayloadRootName);
  const std::string old = std::string("partition=") + kRestartPayloadDecomposed;
  const std::size_t at = root.find(old);
  Require(at != std::string::npos, "the bundle names its partition");
  root.replace(at, old.size(), "partition=" + word);
  PutText(to + "/" + kRestartPayloadRootName, root);
  PutText(to + "/SEALED", Sha256Hex(root) + "\n");
  return Sha256Hex(root);
}
void RestartRows(Rows& rows, const Writer& w, const std::string& artifacts) {
  RunFamily(rows, {"restart.layout_change", "restart.ledger_closure"}, [&] {
    const auto t0 = Clock::now();
    Tally same, closure;
    for (const RestartCase& r : RestartCases())
      for (const auto& change : kChanges) Continued(r, change.first, change.second, kAlone, nullptr, &same, &closure);
    w.Zero("restart.layout_change", same, Since(t0), "");
    w.AtMost("restart.ledger_closure", closure, kLedgerLimit, "residual or difference / scale", Since(t0), "");
  });
  RunFamily(rows, {"restart.payload"}, [&] {
    const auto t0 = Clock::now();
    Tally t;
    int bundles = 0;
    std::string last;  // a complete bundle, for the refusals below
    // Through a bundle on disk: written with the word for the partition of the
    // run, read back, and the record taken from what was read.
    const std::string config = "restart.payload of the group parallel\n", program(64, 'a');
    const Carry through_disk = [&](const MeridianRestart& record, const Case& c, Grid from) {
      const std::string word = from.pieces() > 1 ? kRestartPayloadDecomposed : kRestartPayloadPartition;
      const std::string dir = artifacts + "/bundle-" + std::to_string(bundles++);
      RestartCursor cursor;  // of a run whose only output has been reached
      cursor.output_cursor = cursor.outputs_total = 1;
      const std::string identity = Take(WriteRestartPayload(dir, record, config, program, cursor, word), "writing " + dir);
      const RestartPayload read = Take(ReadRestartPayload(dir, identity), "reading " + dir);
      const Place at{c.name, from, 0};
      t.Same(read.partition == word, at, "the word for the partition: " + read.partition);
      t.Same(read.resolved_config == config && read.executable_sha256 == program, at, "the other texts of the bundle");
      t.Array(EncodeRestart(record), EncodeRestart(read.record), at, "byte of the record read back");
      last = dir;
      return read.record;
    };
    for (const RestartCase& r : RestartCases())
      for (const auto& change : kChanges) Continued(r, change.first, change.second, kAlone, through_disk, &t, nullptr);
    // A word that nobody knows: refused when it is written, and when it stands
    // in a bundle that is complete and sealed.  The altered bundle gets the
    // identity and the seal of its own root file, so that only the word is
    // wrong; the same copy with the word unchanged is accepted.
    Solvers one = MakeOne(CapCase(2, false));
    const Place here{"a bundle", {1, 1}, 0};
    RestartCursor cursor;
    cursor.output_cursor = cursor.outputs_total = 1;
    const auto unknown = WriteRestartPayload(artifacts + "/unknown-word", one.front().Snapshot(), config, program, cursor, "in-two-halves");
    t.Same(!unknown.ok() && unknown.error().detail.find("partition") != std::string::npos, here,
           "an unknown word for the partition is written: " + Full(StatusOf(unknown)));
    for (const std::string word : {kRestartPayloadDecomposed, "in-two-halves"}) {
      const std::string copy = artifacts + "/copy-" + word;
      const std::string identity = CopyWithWord(last, copy, word);
      const auto read = ReadRestartPayload(copy, identity);
      if (word == kRestartPayloadDecomposed) {
        t.Same(read.ok(), here, "the copy with the known word is accepted: " + Full(StatusOf(read)));
      } else {
        t.Same(!read.ok() && read.error().code == Code::unsupported && read.error().detail.find("partition") != std::string::npos, here,
               "a bundle with an unknown word is not refused for it: " + Full(StatusOf(read)));
      }
    }
    w.Zero("restart.payload", t, Since(t0), "", {{"bundles", static_cast<double>(bundles)}});
  });
}

// ---------------------------------------------------------------------------
// flux
// ---------------------------------------------------------------------------
void FluxRows(const Writer& w) {
  const auto t0 = Clock::now();
  Tally start, drift;
  Judged j;
  j.flux_start = &start;
  j.flux_drift = &drift;
  std::string missing;
  for (const char* family : {"torsional", "ring", "loop", "cap"}) {
    Seen seen;
    for (const Case& c : CasesOf(family)) Walk(c, LocalGrids(c), kAlone, j, &seen);
    missing += seen.Missing(family);
  }
  w.AtMost("seam.flux_ct.initial", start, kFluxStartLimit, "signed / unsigned sum", Since(t0), missing);
  w.AtMost("seam.flux_ct.drift", drift, 1.0, "largest ratio to its limit (1e-12 of the local scale, 1e-10 of the mesh scale)", Since(t0), missing);
}

}  // namespace

int main(int argc, char** argv) {
  const std::vector<std::string> parts = {"geometry", "equality", "situations", "failures", "restart", "flux"};
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const std::string only = a.get("only");
  if (!only.empty() && std::find(parts.begin(), parts.end(), only) == parts.end()) {
    std::cerr << "usage: amhd-test-parallel --group-dir DIR --group parallel --test-name NAME "
                 "[--only geometry|equality|situations|failures|restart|flux]\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "parallel"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const auto want = [&](const char* part) { return only.empty() || only == part; };
  Rows rows;
  rows.ctx = &ctx.value();
  Writer w;
  w.rows = &rows;
  w.crew = &kAlone;
  if (want("geometry")) {
    RunFamily(rows, {"window.geometry"}, [&] { WindowRow(w); });
    RunFamily(rows, {"layout.ownership"}, [&] { OwnershipRow(w); });
    RunFamily(rows, {"layout.one_piece"}, [&] { OnePieceRow(w); });
    RunFamily(rows, {"layout.refusals"}, [&] { RefusalsRow(w); });
  }
  if (want("equality")) EqualityRows(rows, w);
  if (want("situations")) {
    RunFamily(rows, {"options.global_index"}, [&] { GlobalIndexRow(w); });
    PartitionRows(rows, w);
  }
  if (want("failures")) {
    RunFamily(rows, {"rejection.global"}, [&] { RejectionRow(w); });
    RunFamily(rows, {"error.identity"}, [&] { ErrorRow(w); });
  }
  if (want("restart")) {
    const auto dir = ctx.value().ArtifactDir();
    if (!dir.ok()) {
      std::cerr << dir.error().Describe() << '\n';
      return 2;
    }
    RestartRows(rows, w, dir.value());
  }
  if (want("flux")) RunFamily(rows, {"seam.flux_ct.initial", "seam.flux_ct.drift"}, [&] { FluxRows(w); });
  return rows.not_pass ? 1 : 0;
}
