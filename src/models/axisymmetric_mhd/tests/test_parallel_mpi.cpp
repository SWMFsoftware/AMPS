// tests/test_parallel_mpi.cpp -- the group `parallel-mpi`: the two-dimensional
// solver whose pieces live on several MPI processes, against the solver in one
// piece, which every process makes for itself.  Everything here goes through
// the public interface of the library.
//
// The rows, gates, cases, grids and witnesses are those of Section 5 of
// PARALLEL_TEST_PROPOSAL_v1.md (DECISIONS.md item 83) with the changes PT-08 to
// PT-14 of the owner (items 84 and 85).  The comparisons and the
// runs are in tests/support/parallel_cases.hpp, which the rows inside one
// process use as well (tests/test_parallel.cpp).
//
//   mpirun -np N amhd-test-parallel-mpi --group-dir DIR --group parallel-mpi
//          --test-name NAME --only common|situations|faults|scaling
//
//   common      mpi.npN.*, for the number N of processes that it runs on
//   situations  mpi.np4.partition.*, mpi.np4.series   on 4 processes
//   faults      mpi.np4.fault.*           on 4 processes
//   scaling     mpi.scaling.npN           a measurement without a gate
//
// The other rows of the group: mpi.np4.seam_trace and mpi.np4.stokes in
// tests/test_parallel_seams.cpp, mpi.run.* in tests/test_parallel_run.cpp.
//
// The root writes the rows.  Every process compares what it holds; the numbers
// are added by messages of this program, not of the group under test.  An
// exception on one process ends all of them, since the others would wait for
// it: the rows are then missing, and the receipt of the group says so.
#define AMHD_PARALLEL_TESTS_MPI 1

#include <mpi.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <filesystem>
#include <iostream>

#include "amps_mhd/meridian_series.hpp"
#include "support/parallel_cases.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
using namespace AMPS::MHD::TestSupport::Parallel;

namespace {

// ---------------------------------------------------------------------------
// mpi.npN.group: the operations of ProcessGroup by themselves
// ---------------------------------------------------------------------------
// Bytes that depend on the seed and on their place, so that a message from
// another process, under another label or at another place is seen.
std::vector<unsigned char> Noise(std::uint64_t seed, std::size_t bytes) {
  std::mt19937_64 rng(seed);
  std::vector<unsigned char> out(bytes);
  for (std::size_t n = 0; n < bytes; n += 8) {
    const std::uint64_t v = rng();
    std::memcpy(&out[n], &v, std::min<std::size_t>(8, bytes - n));
  }
  return out;
}
// A place for so many bytes between two guards.
struct Room {
  static constexpr std::size_t kGuard = 16;
  explicit Room(std::size_t bytes) : all(bytes + 2 * kGuard, 0xA5) {}
  std::vector<unsigned char> all;
  unsigned char* data() { return all.data() + kGuard; }
  bool Holds(const std::vector<unsigned char>& expected) const {
    std::vector<unsigned char> whole(kGuard, 0xA5);
    whole.insert(whole.end(), expected.begin(), expected.end());
    whole.insert(whole.end(), kGuard, 0xA5);
    return all == whole;
  }
};
const std::vector<std::size_t> kLengths = {0, 1, std::size_t{1} << 20};  // no byte, one byte, 1 MiB

std::uint64_t SeedOf(int from, int to, int label) { return static_cast<std::uint64_t>(from) * 10007 + static_cast<std::uint64_t>(to) * 101 + static_cast<std::uint64_t>(label); }
std::vector<unsigned char> MessageOf(int from, int to, int label) {
  const std::uint64_t seed = SeedOf(from, to, label);
  return Noise(seed, kLengths[seed % kLengths.size()]);
}
// All pairs of processes at once, under several labels.  Processes with an odd
// number list their messages in the other order.
void SwapOnce(ProcessGroup& g, const std::vector<int>& labels, const Place& at, Tally* t) {
  std::vector<std::vector<unsigned char>> out, expected;
  std::vector<Room> in;
  for (int p = 0; p < g.size(); ++p)
    for (int label : labels) {
      if (p == g.rank()) continue;
      out.push_back(MessageOf(g.rank(), p, label));
      expected.push_back(MessageOf(p, g.rank(), label));
      in.emplace_back(expected.back().size());
    }
  std::vector<ProcessMessage> list;
  std::size_t n = 0;
  for (int p = 0; p < g.size(); ++p)
    for (int label : labels) {
      if (p == g.rank()) continue;
      list.push_back({p, label, out[n].data(), out[n].size(), in[n].data(), expected[n].size()});
      ++n;
    }
  if (g.rank() % 2 == 1) std::reverse(list.begin(), list.end());
  g.Swap(list);
  for (std::size_t k = 0; k < n; ++k) t->Same(in[k].Holds(expected[k]), at, "message " + std::to_string(k) + " of a swap");
}
// Every operation.  `rank`, `size`: what MPI says of the communicator.
void Operations(ProcessGroup& g, int rank, int size, const std::string& name, Tally* t) {
  const Place at{name, {size, 1}, 0};
  t->Same(g.rank() == rank && g.size() == size && g.root() == (rank == 0), at, "number, size and root");
  g.Swap({});
  for (const std::vector<int>& labels : {std::vector<int>{0}, std::vector<int>{0, 1, 2, 77, 32767}}) SwapOnce(g, labels, at, t);

  // The smallest number.  Each process has the smallest value in one place; the
  // last digits decide in another; infinities; whole numbers beyond 2^53.
  const double inf = std::numeric_limits<double>::infinity();
  const auto real = [&](int p, int k) {
    if (k < size) return k == p ? 1.0 : 2.0 + p;
    if (k == size) return 1.0 + static_cast<double>((p * 3 + 1) % 5) * std::numeric_limits<double>::epsilon();
    if (k == size + 1) return inf;
    if (k == size + 2) return p == size - 1 ? -inf : 0.0;
    return p == size - 1 ? 5e-324 : 1e-300;
  };
  const auto whole = [&](int p, int k) {
    const std::int64_t top = std::numeric_limits<std::int64_t>::max();
    if (k < size) return k == p ? -top : -top + 1 + p;
    return top - (p * 3 + 1) % 5;
  };
  for (int count : {0, 1, size + 4}) {
    std::vector<double> a(static_cast<std::size_t>(count) + 1, 7.0), ea = a;  // the last one must not be touched
    std::vector<std::int64_t> b(static_cast<std::size_t>(count) + 1, 7), eb = b;
    for (int k = 0; k < count; ++k) {
      const std::size_t n = static_cast<std::size_t>(k);
      a[n] = real(rank, k);
      b[n] = whole(rank, k);
      ea[n] = real(0, k);
      eb[n] = whole(0, k);
      for (int p = 1; p < size; ++p) {
        ea[n] = std::min(ea[n], real(p, k));
        eb[n] = std::min(eb[n], whole(p, k));
      }
    }
    g.Least(a.data(), count);
    g.Least(b.data(), count);
    t->Array(ea, a, at, "smallest real number");
    t->Array(eb, b, at, "smallest whole number");
  }

  // A copy from every process to all, and blocks that all share.
  for (std::size_t n : kLengths) {
    for (int from = 0; from < size; ++from) {
      const std::vector<unsigned char> theirs = Noise(static_cast<std::uint64_t>(from) + 100, n);
      Room room(n);
      if (rank == from) std::copy(theirs.begin(), theirs.end(), room.data());
      g.Broadcast(from, room.data(), n);
      t->Same(room.Holds(theirs), at, "copy of " + std::to_string(n) + " bytes from process " + std::to_string(from));
    }
    for (int count : {1, size}) {
      std::vector<unsigned char> expected;
      Room room(n * static_cast<std::size_t>(count));
      for (int p = 0; p < count; ++p) {
        const std::vector<unsigned char> theirs = Noise(static_cast<std::uint64_t>(p) + 200, n);
        if (p == rank) std::copy(theirs.begin(), theirs.end(), room.data() + expected.size());
        expected.insert(expected.end(), theirs.begin(), theirs.end());
      }
      g.ShareWithAll(room.data(), n, count);
      t->Same(room.Holds(expected), at, std::to_string(count) + " shared blocks of " + std::to_string(n) + " bytes");
    }
  }

  // Every set of failing processes: the failure of the lowest one, everywhere,
  // with all its fields; and what the root found.
  for (int set = 0; set < (1 << size); ++set) {
    const auto failure = [&](int p) {
      Error e = MakeError(p % 2 ? Code::exhausted : Code::nonphysical, "work of process " + std::to_string(p), std::string(static_cast<std::size_t>(p) * 90, 'x'),
                          (std::int64_t{1} << 40) + p, p - 1);
      e.epoch = static_cast<std::uint64_t>(set);
      return Status(e);
    };
    Status expected = Status::Ok();
    for (int p = size; p-- > 0;)
      if (set >> p & 1) expected = failure(p);
    const Status mine = set >> rank & 1 ? failure(rank) : Status::Ok();
    t->Same(Full(FirstFailure(&g, mine)) == Full(expected), at, "first failure of the set " + std::to_string(set));
    t->Same(Full(FromRoot(&g, mine)) == Full(set & 1 ? failure(0) : Status::Ok()), at, "outcome of the root for the set " + std::to_string(set));
  }
  // Whether a number is the same on all: any one process may have another.
  for (std::uint64_t bits : {std::uint64_t{0}, ~std::uint64_t{0}, std::uint64_t{1} << 63}) {
    t->Same(SameOnAll(&g, bits), at, "the same number on all");
    for (int who = 0; who < size && size > 1; ++who)
      for (std::uint64_t change : {std::uint64_t{1}, std::uint64_t{1} << 63})
        t->Same(!SameOnAll(&g, rank == who ? bits ^ change : bits), at, "another number on process " + std::to_string(who));
  }
}
// Messages of the application on the communicator that it gave, between the
// same processes, under a label that the group uses at the same time: first
// awaited from anywhere before the group works, then sent before it works.
void BesideTheApplication(MPI_Comm comm, ProcessGroup& g, Tally* t) {
  const int rank = g.rank(), size = g.size(), label = 1;
  const std::size_t n = 5000;
  const Place at{"beside messages of the application", {size, 1}, 0};
  for (bool awaited_first : {true, false}) {
    std::vector<std::vector<unsigned char>> out;
    std::vector<Room> in(static_cast<std::size_t>(size), Room(n));
    std::vector<MPI_Request> requests;
    for (int p = 0; p < size; ++p) out.push_back(Noise(SeedOf(rank, p, 5000), n));
    const auto receive = [&] {
      for (int p = 0; p < size; ++p)
        if (p != rank) {
          requests.emplace_back();
          MPI_Irecv(in[static_cast<std::size_t>(p)].data(), static_cast<int>(n), MPI_BYTE, awaited_first ? MPI_ANY_SOURCE : p,
                    awaited_first ? MPI_ANY_TAG : label, comm, &requests.back());
        }
    };
    const auto send = [&] {
      for (int p = 0; p < size; ++p)
        if (p != rank) {
          requests.emplace_back();
          MPI_Isend(out[static_cast<std::size_t>(p)].data(), static_cast<int>(n), MPI_BYTE, p, label, comm, &requests.back());
        }
    };
    awaited_first ? receive() : send();
    for (int round = 0; round < 3; ++round) SwapOnce(g, {label, 2}, at, t);
    double least = rank;
    g.Least(&least, 1);
    t->Same(least == 0.0, at, "smallest number");
    awaited_first ? send() : receive();
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    // One message from every other process; which came first is open when they
    // were awaited from anywhere.
    for (int p = 0; p < size; ++p) {
      if (p == rank) continue;
      const std::vector<unsigned char> theirs = Noise(SeedOf(p, rank, 5000), n);
      int found = 0;
      for (int k = 0; k < size; ++k)
        if (k != rank && (awaited_first || k == p) && in[static_cast<std::size_t>(k)].Holds(theirs)) ++found;
      t->Same(found == 1, at, "the application's own message from process " + std::to_string(p));
    }
    MPI_Barrier(comm);  // nobody sends for the second way while another still awaits any message of the first
  }
}
void RefusedAlike(const Status& s, const MpiCrew& crew, const Place& at, const std::string& what, Tally* t, Code code = Code::invalid_input) {
  t->Same(!s.ok() && s.error().code == code, at, what + " is not refused: " + Full(s));
  t->Same(crew.TextOfRoot(Full(s)) == Full(s), at, what + " has another text here: " + Full(s));
}
void GroupRow(const Writer& w, const MpiCrew& crew, const std::string& name) {
  const auto t0 = Clock::now();
  Tally t;
  MPI_Comm application = MPI_COMM_NULL;
  MPI_Comm_dup(MPI_COMM_WORLD, &application);
  // Whole messages, and the same cut into parts.
  for (std::size_t part : {kMpiPartBytes, std::size_t{300000}}) {
    const auto g = Take(MakeMpiProcessGroup(application, part), "group");
    Operations(*g, crew.rank(), crew.size(), "messages in parts of " + std::to_string(part) + " bytes", &t);
    BesideTheApplication(application, *g, &t);
  }
  // Another length of the parts on one process, one that is not allowed among them.
  for (int who : std::set<int>{0, crew.size() - 1})
    for (std::size_t other : {std::size_t{1001}, std::size_t{0}, kMpiPartBytes + 1}) {
      if (crew.size() == 1 && other == 1001) continue;
      const auto g = MakeMpiProcessGroup(application, crew.rank() == who ? other : 1000);
      RefusedAlike(StatusOf(g), crew, {"parts of " + std::to_string(other) + " bytes on process " + std::to_string(who) + ", 1000 elsewhere", {crew.size(), 1}, 0},
                   "the group", &t);
    }
  // A part of the processes: all but the first, numbered the other way round.
  if (crew.size() > 1) {
    MPI_Comm some = MPI_COMM_NULL;
    MPI_Comm_split(application, crew.root() ? MPI_UNDEFINED : 1, -crew.rank(), &some);
    if (some != MPI_COMM_NULL) {
      int rank = 0, size = 0;
      MPI_Comm_rank(some, &rank);
      MPI_Comm_size(some, &size);
      {
        const auto g = Take(MakeMpiProcessGroup(some), "group of a part of the processes");
        Operations(*g, rank, size, "a part of the processes", &t);
        BesideTheApplication(some, *g, &t);
      }
      MPI_Comm_free(&some);
    }
  }
  MPI_Comm_free(&application);
  Writer x = w;
  x.oracle = "what each process gave, known to all from its number";
  x.Zero(name, t, Since(t0), "");
}

// ---------------------------------------------------------------------------
// Equality, ledgers and flux on N processes
// ---------------------------------------------------------------------------
void EqualityRows(const Writer& w, const MpiCrew& crew, const std::string& np) {
  const auto t0 = Clock::now();
  Tally fields, masks, counters, books, closure, sides, digits, copies, start, drift;
  Judged j;
  j.fields = &fields;
  j.masks = &masks;
  j.counters = &counters;
  j.books = &books;
  j.closure = &closure;
  j.sides = &sides;
  j.digits = &digits;
  if (crew.size() > 1) j.copies = &copies;
  j.flux_start = &start;
  j.flux_drift = &drift;
  j.every_cell = true;
  std::string missing;
  Extra numbers;
  for (const std::string& family : Families()) {
    Seen seen;
    for (const Case& c : CasesOf(family)) Walk(c, SharedGrids(c, crew.size()), crew, j, &seen);
    const std::string not_met = seen.Missing(family);
    if (!not_met.empty()) missing += family + ": " + not_met;
  }
  const double s = Since(t0);  // of all cases: the rows are judged together
  w.Zero(np + "fields", fields, s, missing);
  w.Zero(np + "masks", masks, s, missing);
  w.Zero(np + "counters", counters, s, missing);
  w.Zero(np + "bookkeeping", books, s, missing);
  w.AtMost(np + "ledger_closure", closure, kLedgerLimit, "residual / scale", s, missing);
  w.AtMost(np + "side_totals", sides, kLedgerLimit, "difference / scale", s, missing);
  Writer x = w;
  x.oracle = "the same grid cut inside one process, on every process";
  x.Zero(np + "ledger_digits", digits, s, missing);
  if (crew.size() > 1) {
    x.oracle = "the other process at the seam";
    x.Zero(np + "seam_copies", copies, s, missing);
  }
  // Three limits in one row: the largest ratio to its own limit.  The drift is
  // collected as such a ratio already.
  Tally flux = drift;
  flux.compared += start.compared;
  if (start.largest / kFluxStartLimit > flux.largest) {
    flux.largest = start.largest / kFluxStartLimit;
    flux.where = start.where + " at the start";
  }
  w.AtMost(np + "flux_ct", flux, 1.0, "largest ratio to its limit (1e-13 at the start, 1e-12 of the local scale, 1e-10 of the mesh scale)", s, missing);
}

void FailureRows(const Writer& w, const MpiCrew& crew, const std::string& np) {
  const auto grids = [&](const Case& c) { return SharedGrids(c, crew.size()); };
  {
    const auto t0 = Clock::now();
    Tally t;
    const Rejections r = RejectedSteps(crew, grids, &t);
    std::string missing;
    if (r.by_hook == 0) missing += "a rejection by the hook did not occur; ";
    if (r.by_cell == 0) missing += "a rejection that came from a cell did not occur; ";
    w.Zero(np + "rejection", t, Since(t0), missing,
           {{"rejected_by_the_hook", static_cast<double>(r.by_hook)}, {"rejected_by_a_cell", static_cast<double>(r.by_cell)}});
  }
  const auto t0 = Clock::now();
  Tally t;
  const Planting p = PlantedFailures(crew, grids, &t);
  std::string missing;
  if (p.exhausted == 0) missing += "a step that no halving saves did not occur; ";
  if (crew.size() > 1 && p.trials == 0) missing += "failures on two processes at once did not occur; ";
  if (crew.size() > 1 && p.higher_first == 0) missing += "a first failure on the process with the higher number did not occur; ";
  if (crew.size() > 1 && p.two_loops == 0) missing += "failures in two loops at once did not occur; ";
  w.Zero(np + "error", t, Since(t0), missing,
         {{"failures_in_two_pieces", static_cast<double>(p.trials)}, {"first_in_the_higher_piece", static_cast<double>(p.higher_first)},
          {"failures_in_two_loops", static_cast<double>(p.two_loops)}});
}

void RestartRows(const Writer& w, const MpiCrew& crew, const std::string& np) {
  const auto t0 = Clock::now();
  Tally same, closure;
  for (const RestartCase& r : RestartCases()) {
    const std::vector<Grid> grids = SharedGrids(r.c, crew.size());
    for (std::size_t n = 0; n < grids.size(); ++n)
      Continued(r, grids[n], n + 1 < grids.size() ? grids[n + 1] : Grid{1, 1}, crew, nullptr, &same, &closure);
  }
  // A record that belongs to another run, and a damaged one.  Only the root has
  // it; every process must refuse with the root's error.
  const Case cap = CapCase(2, false);
  const Arm& a = cap.arms.front();
  for (Grid g : SharedGrids(cap, crew.size())) {
    Solvers first = MakeCut(cap, g, crew.group());
    Need(Advance(&first, cap.stop_s), cap.name);
    const MeridianRestart record = first.front().Snapshot();
    MeridianOptions other = a.opt;
    other.cfl = 0.3;
    RefusedAlike(StatusOf(MeridianSolver::Restore(*a.mesh, a.problem, other, record, LayoutOf(*a.mesh, g), crew.group())), crew, {cap.name, g, 1},
                 "the record of another run", &same, Code::generation_conflict);
    MeridianRestart damaged = record;
    if (crew.root()) damaged.solution.mass.pop_back();
    RefusedAlike(StatusOf(MeridianSolver::Restore(*a.mesh, a.problem, a.opt, damaged, LayoutOf(*a.mesh, g), crew.group())), crew, {cap.name, g, 1},
                 "a damaged record", &same, Code::corrupt);
  }
  w.Zero(np + "restart", same, Since(t0), "");
  w.AtMost(np + "restart_closure", closure, kLedgerLimit, "residual or difference / scale", Since(t0), "");
}

// ---------------------------------------------------------------------------
// mpi.npN.arguments
// ---------------------------------------------------------------------------
// The call must be refused on every process, with the code and the text that
// the root has.
void ArgumentsRow(const Writer& w, const MpiCrew& crew, const std::string& name) {
  const auto t0 = Clock::now();
  Tally t;
  const Case cap = CapCase(2, false), pair = PairCase(2);
  const auto up = [](double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); };
  // Two meshes that differ from that of the cap in the last digit of one face.
  const auto other_mesh = [&](bool radial) {
    std::vector<double> x = cap.mesh().r_face_m(), y = cap.mesh().theta_face_rad();
    double& face = radial ? x[17] : y[7];
    face = up(face);
    return std::make_shared<const MeridianMesh>(Take(MeridianMesh::FromFaces(x, y), "mesh"));
  };
  const auto mesh_r = other_mesh(true), mesh_theta = other_mesh(false);
  using Cells = std::vector<std::size_t>;
  const auto cells = [](Cells list) { return std::make_shared<const Cells>(std::move(list)); };
  const FaceSolverPtr hll = Take(FindFaceSolver("hll"), "the face solver hll");
  // Each differs in one thing, by the last digit where it is a real number.
  // Every member of MeridianOptions is here.  `everywhere`: what all processes
  // are given besides, when the member needs another base than the cap's.
  struct Change {
    const char* what;
    std::function<void(MeridianOptions*)> make;
    std::function<void(MeridianOptions*)> everywhere = nullptr;
  };
  using O = MeridianOptions;
  const std::vector<Change> changes = {
      {"another face solver", [&](O* o) { o->face.solver = hll; }},
      {"another gamma", [&](O* o) { o->face.gamma = up(o->face.gamma); }},
      {"another mu0", [&](O* o) { o->face.mu0 = up(o->face.mu0); }},
      {"another order", [](O* o) { o->order = 1; }},
      {"another Courant number", [&](O* o) { o->cfl = up(o->cfl); }},
      {"another number of halvings", [](O* o) { --o->max_halvings; }},
      {"another inner boundary", [](O* o) { o->inner = MeridianBoundary::copy; }},
      {"another outer boundary", [](O* o) { o->outer = MeridianBoundary::copy; }},
      {"another lower boundary", [](O* o) { o->lower = MeridianBoundary::copy; }},
      {"another upper boundary", [](O* o) { o->upper = MeridianBoundary::copy; }},
      {"another number of tags", [](O* o) { ++o->tags; }},
      {"another subtraction of the equilibrium", [](O* o) { o->subtract_equilibrium = !o->subtract_equilibrium; }},
      {"another GM", [&](O* o) { o->gm_m3_s2 = up(o->gm_m3_s2); }},
      {"another heating", [](O* o) { o->heating = !o->heating; }},
      {"another transport", [](O* o) { o->transport = MeridianTransport::columns; }},
      {"another quadrature", [](O* o) { o->quadrature_points = o->quadrature_points == 3 ? 5 : 3; }},
      {"another sector", [](O* o) { ++o->sector_cells; }},
      {"another audit", [](O* o) { o->audit_boundary = !o->audit_boundary; }},
      {"another record of the step fluxes", [](O* o) { o->record_step_fluxes = !o->record_step_fluxes; }},
      {"another two-wave face", [](O* o) { o->force_two_wave_radial_face = 3; }},
      {"another shock switch", [](O* o) { o->shock_switch = MeridianShockSwitch::none; }, [](O* o) { o->shock_switch = MeridianShockSwitch::pressure_jump_1; }},
      {"another threshold of the switch", [&](O* o) { o->shock_switch_threshold = up(o->shock_switch_threshold); }},
      {"another marked cell", [&](O* o) { o->shock_switch_test_cells = cells({5, 7}); }, [&](O* o) { o->shock_switch_test_cells = cells({5, 6}); }},
      {"one marked cell more", [&](O* o) { o->shock_switch_test_cells = cells({5, 6}); }, [&](O* o) { o->shock_switch_test_cells = cells({5}); }},
      {"an empty list of marked cells for none", [&](O* o) { o->shock_switch_test_cells = cells({}); }},
      {"another place of the polar source", [](O* o) { o->polar_source_at_face_centroid = !o->polar_source_at_face_centroid; }},
      {"another fluid", [](O* o) { o->freeze_fluid = !o->freeze_fluid; }},
      {"another fault", [](O* o) { o->fault = MeridianFault::doubled_edge; }},
      {"a hook for none", [](O* o) { o->stage_fault = [](int, double) { return false; }; }}};
  std::vector<Grid> grids = SharedGrids(cap, crew.size());
  {
    // More pieces than processes, the same everywhere.
    const Grid g{crew.size() + 1, 1};
    const Arm& a = cap.arms.front();
    RefusedAlike(StatusOf(MeridianSolver::Create(*a.mesh, a.problem, a.opt, a.start_s, LayoutOf(*a.mesh, g), crew.group())), crew, {cap.name, g, 0},
                 "one piece more than processes", &t);
  }
  {
    // Lockstep calls whose second solver is missing, or belongs to another
    // group, on one process or on all.  The groups are new, so that the second
    // solvers of both have the same number in their group.
    const auto g1 = Take(MakeMpiProcessGroup(MPI_COMM_WORLD), "group"), g2 = Take(MakeMpiProcessGroup(MPI_COMM_WORLD), "group");
    const Grid g = grids.back();
    Solvers p = MakeCut(pair, g, g1), q = MakeCut(pair, g, g2);
    const std::vector<MeridianSolver*> usual = {&p[0], &p[1]}, none = {&p[0], nullptr}, foreign = {&p[0], &q[1]};
    for (int who : std::set<int>{-1, 0, crew.size() - 1})
      for (bool missing : {true, false}) {
        const bool odd = who < 0 || crew.rank() == who;
        const Place at{pair.name, g, 0};
        const std::string what = std::string(missing ? "a missing second solver" : "a second solver of another group") +
                                 (who < 0 ? " on every process" : " on process " + std::to_string(who));
        const std::vector<MeridianSolver*>& mine = !odd ? usual : missing ? none : foreign;
        RefusedAlike(MeridianSolver::StepLockstep(mine, pair.stop_s), crew, at, "StepLockstep with " + what, &t);
        RefusedAlike(MeridianSolver::AdvanceLockstep(mine, pair.stop_s), crew, at, "AdvanceLockstep with " + what, &t);
      }
  }
  for (int who : std::set<int>{0, crew.size() - 1})
    for (Grid g : grids) {
      const std::string on = " on process " + std::to_string(who);
      const bool changed = crew.rank() == who;
      const auto refused = [&](const std::string& what, const Arm& a, Grid mine) {
        const auto s = MeridianSolver::Create(*a.mesh, a.problem, a.opt, a.start_s, LayoutOf(*a.mesh, mine), crew.group());
        RefusedAlike(StatusOf(s), crew, {cap.name, g, 0}, what + on, &t);
      };
      const Arm& same = cap.arms.front();
      for (const Change& change : changes) {
        Arm a = same;
        if (change.everywhere) change.everywhere(&a.opt);
        if (changed) change.make(&a.opt);
        refused(change.what, a, g);
      }
      Arm radial = same, angular = same, later_start = same;
      if (changed) {
        radial.mesh = mesh_r;
        angular.mesh = mesh_theta;
        later_start.start_s = up(same.start_s);
      }
      refused("another radial face", radial, g);
      refused("another angular face", angular, g);
      refused("another start time", later_start, g);
      Arm named = same, quiet_named = same;
      if (changed) {
        const auto x = std::make_shared<Watched>(same.problem), y = std::make_shared<Watched>(same.problem);
        x->suffix = y->quiet_suffix = "-other";
        named.problem = x;
        quiet_named.problem = y;
      }
      refused("another name of the problem", named, g);
      refused("another name of the quiet state", quiet_named, g);
      refused("a layout with another number of pieces", same, !changed ? g : g.pieces() > 1 ? Grid{1, 1} : Grid{2, 1});
      // As many pieces, cut in another way.
      if (g.pieces() > 1) refused("a layout of another shape", same, !changed ? g : g.r != g.t ? Grid{g.t, g.r} : Grid{g.pieces(), 1});
      // Calls that step: another time, and the arms in another order.  Refused,
      // and nothing is changed: the solvers then step as those in one piece.
      Solvers one = MakeOne(pair), cut = MakeCut(pair, g, crew.group());
      const auto unchanged = [&](const Place& at) {
        for (std::size_t n = 0; n < one.size(); ++n) SameState(one[n], cut[n], g, crew, at, &t);
      };
      for (int step = 1; step <= 2; ++step) {
        const Place at{pair.name, g, step};
        MeridianSolver &a = cut[0], &b = cut[1];
        const bool odd = crew.rank() == who;
        const double later = a.time_s() + 100.0, mine = odd ? up(later) : later;
        RefusedAlike(a.StepToward(mine), crew, at, "StepToward with another time" + on, &t);
        RefusedAlike(a.AdvanceTo(mine), crew, at, "AdvanceTo with another time" + on, &t);
        RefusedAlike(a.Step(odd ? 0.5 : 0.25), crew, at, "Step with another length" + on, &t);
        RefusedAlike(MeridianSolver::StepLockstep({&a, &b}, mine), crew, at, "StepLockstep with another time" + on, &t);
        RefusedAlike(MeridianSolver::AdvanceLockstep({&a, &b}, mine), crew, at, "AdvanceLockstep with another time" + on, &t);
        const std::vector<MeridianSolver*> usual = {&a, &b}, turned = {&b, &a};
        RefusedAlike(MeridianSolver::StepLockstep(odd ? turned : usual, later), crew, at, "StepLockstep with the arms swapped" + on, &t);
        RefusedAlike(MeridianSolver::AdvanceLockstep(odd ? turned : usual, later), crew, at, "AdvanceLockstep with the arms swapped" + on, &t);
        unchanged(at);
        const Status x = Advance(&one, pair.stop_s), y = Advance(&cut, pair.stop_s);
        if (!SameOutcome(x, y, crew, at, "outcome of a step after the refusals", &t)) break;
        unchanged(at);
      }
      // What only the root receives.
      const MeridianSolver& s = cut.front();
      const Place at{pair.name, g, 2};
      const auto only_root = [&](const Status& got, const char* what) {
        if (crew.root()) t.Same(got.ok(), at, std::string(what) + " is refused on the root: " + Full(got));
        else t.Same(!got.ok() && got.error().code == Code::unsupported && got.error().detail.find("on the root process only") != std::string::npos, at,
                    std::string(what) + " is not refused as documented: " + Full(got));
      };
      only_root(StatusOf(s.SampleOperator()), "SampleOperator");
      only_root(StatusOf(s.Primitives()), "Primitives");
      only_root(StatusOf(s.LastStepFluxes()), "LastStepFluxes");
      const MeridianRestart record = s.Snapshot();
      t.Same(crew.root() ? record.edge_abs_Wb.size() == s.mesh().edges() : EncodeRestart(record) == EncodeRestart(MeridianRestart()), at,
             "the record is whole on the root and empty elsewhere");
    }
  Writer x = w;
  x.oracle = "the header of the solver; the text on the root";
  x.Zero(name, t, Since(t0), "");
}

// ---------------------------------------------------------------------------
// On 4 processes: cuts through the pole, the driver and the shock
// ---------------------------------------------------------------------------
// A series that cannot be opened, extended or published.  Only the root touches
// the file system: every process must refuse with the root's error.  The root
// takes the write permission from one directory between two calls.
void SeriesRow(const Writer& w, const MpiCrew& crew, const std::string& group_dir) {
  namespace fs = std::filesystem;
  const auto t0 = Clock::now();
  Tally t;
  std::string unmet;
  // Below <group-dir>/artifacts/, a new directory for each run; nothing is removed.
  std::string where;
  if (crew.root()) {
    std::string pattern = group_dir + "/artifacts/series-XXXXXX";
    fs::create_directories(group_dir + "/artifacts");
    if (::mkdtemp(&pattern[0]) != nullptr) where = pattern;
  }
  where = crew.TextOfRoot(where);
  Require(!where.empty(), "a directory for the series");
  // Whether the permission had an effect: it has none for the superuser.
  const auto lock = [&](const std::string& directory) {
    if (crew.root() && (::chmod(directory.c_str(), 0555) != 0 || ::access(directory.c_str(), W_OK) == 0)) unmet = "the directory could not be locked";
    MPI_Barrier(MPI_COMM_WORLD);
  };
  const Case cap = CapCase(2, false);
  for (Grid g : SharedGrids(cap, crew.size())) {
    for (const std::string what : {"open", "append", "publish"}) {
      const std::string parent = where + "/" + g.Name() + "-" + what;
      if (crew.root()) fs::create_directories(parent);
      Solvers s = MakeCut(cap, g, crew.group());
      SeriesRunInfo info;
      info.run_id = "test:parallel.series";
      info.code_revision = info.compiler = info.scope = "test";
      info.code_tree_digest = std::string(64, '0');
      info.frame = "nonrotating-inertial-polar-axis-1";
      info.origin = "controlled";
      info.clock = "model-elapsed-seconds-1";
      info.eos = "ideal-gas-constant-gamma-1";
      info.composition = "unspecified";
      for (int q = 0; q < cap.opt().tags; ++q) info.tag_names.push_back("tag" + std::to_string(q));
      info.capabilities = {"fields"};
      info.capability_mask = 1;
      info.config_text = "schema=test-1\n";
      info.track = false;
      const Place at{cap.name, g, 0};
      if (what == "open") {
        lock(parent);
        RefusedAlike(StatusOf(MeridianSeriesRecorder::Create(parent + "/series", s.front(), info)), crew, at, "opening the series", &t, Code::io_failure);
        continue;
      }
      MeridianSeriesRecorder recorder = Take(MeridianSeriesRecorder::Create(parent + "/series", s.front(), info), "recorder");
      Need(recorder.Append(s.front()), "the first cut");
      Need(Advance(&s, cap.stop_s), cap.name);
      std::string partial;
      if (crew.root())
        for (const auto& entry : fs::directory_iterator(parent)) partial = entry.path().string();
      lock(what == "append" ? partial + "/epochs" : parent);
      if (what == "append")
        RefusedAlike(recorder.Append(s.front()), crew, at, "a cut that cannot be written", &t, Code::io_failure);
      else
        RefusedAlike(StatusOf(recorder.Publish()), crew, at, "publishing the series", &t, Code::io_failure);
      // Give the permission back, so that the recorder can remove its files.
      if (crew.root()) ::chmod((what == "append" ? partial + "/epochs" : parent).c_str(), 0755);
    }
  }
  unmet = crew.TextOfRoot(unmet);
  w.Zero("mpi.np4.series", t, Since(t0), unmet);
}
void SituationRows(const Writer& w, const MpiCrew& crew, const std::string& group_dir) {
  SeriesRow(w, crew, group_dir);
  {
    const auto t0 = Clock::now();
    Tally t;
    Seen torsional, rough;
    PoleCuts(crew, {{1, 4}, {2, 2}}, &t, &torsional, &rough);
    w.Zero("mpi.np4.partition.pole", t, Since(t0), torsional.Missing("torsional") + rough.Missing("rough_shell"));
  }
  {
    const auto t0 = Clock::now();
    Tally t;
    Seen seen;
    DriverCuts(crew, &t, &seen);
    w.Zero("mpi.np4.partition.driver_seam", t, Since(t0), seen.Missing("cap"));
  }
  {
    const auto t0 = Clock::now();
    Tally t;
    Seen seen;
    WallCuts(crew, &t, &seen);
    w.Zero("mpi.np4.partition.lower_wall", t, Since(t0), seen.Missing("wall"));
  }
  const auto t0 = Clock::now();
  Tally t;
  std::uint64_t both = 0;
  const std::string missing = ShockCuts(crew, &t, &both);
  w.Zero("mpi.np4.partition.shock_seam", t, Since(t0), missing, {{"pairs_of_marked_cells_across_a_seam", static_cast<double>(both)}});
}

// ---------------------------------------------------------------------------
// Fault controls on 4 processes
// ---------------------------------------------------------------------------
// Stands between the solvers and the group.  It passes every call on, and
// disturbs one thing while `active` is set.
class Disturbed final : public ProcessGroup {
 public:
  explicit Disturbed(std::shared_ptr<ProcessGroup> inner) : inner_(std::move(inner)) {}
  enum class Defect { none, message_lost, wrong_partner, agreement_misses_process };
  Defect defect = Defect::none;
  bool active = false;
  int lost = -1;                     // the exchange whose messages are lost, counted from the start of the step
  std::vector<double> bytes;         // of every exchange of the step: what this process receives
  int planted = 0;                   // how often this process has changed something

  int size() const override { return inner_->size(); }
  int rank() const override { return inner_->rank(); }
  void Swap(const std::vector<ProcessMessage>& messages) override {
    inner_->Swap(messages);
    if (!active) return;
    double received = 0.0;
    for (const ProcessMessage& m : messages) received += static_cast<double>(m.in_bytes);
    if (defect == Defect::message_lost && static_cast<int>(bytes.size()) == lost)
      for (const ProcessMessage& m : messages) {
        if (m.in_bytes > 0) std::memset(m.in, 0, m.in_bytes);
        planted += m.in_bytes > 0 ? 1 : 0;
      }
    // Two messages of one length from two neighbours: of all exchanges on 4x1
    // only the ghost rows of cells have that; fluxes and voltages go outward.
    if (defect == Defect::wrong_partner && rank() == 1 && messages.size() == 2 && messages[0].partner != messages[1].partner &&
        messages[0].in_bytes == messages[1].in_bytes && messages[0].in_bytes > 0) {
      unsigned char* const a = static_cast<unsigned char*>(messages[0].in);
      std::swap_ranges(a, a + messages[0].in_bytes, static_cast<unsigned char*>(messages[1].in));
      ++planted;
    }
    bytes.push_back(received);
  }
  void Least(double* values, int count) override {
    if (!active || defect != Defect::agreement_misses_process) return inner_->Least(values, count);
    // First the true answer; then the processes that have a smallest value
    // give none, and the answer is taken again.
    const std::vector<double> mine(values, values + count);
    std::vector<double> least = mine;
    inner_->Least(least.data(), count);
    for (int k = 0; k < count; ++k)
      if (mine[static_cast<std::size_t>(k)] == least[static_cast<std::size_t>(k)] && std::isfinite(values[k])) {
        values[k] = std::numeric_limits<double>::infinity();
        ++planted;
      }
    inner_->Least(values, count);
  }
  void Least(std::int64_t* values, int count) override { inner_->Least(values, count); }
  void Broadcast(int from, void* data, std::size_t n) override { inner_->Broadcast(from, data, n); }
  void ShareWithAll(void* blocks, std::size_t n, int count) override { inner_->ShareWithAll(blocks, n, count); }

 private:
  std::shared_ptr<ProcessGroup> inner_;
};
struct AfterTheStep {
  bool refused = false;    // the solver refused step 20
  bool clock = false;      // the clock differs from that of the solver in one piece
  Tally fields;            // merged over the processes
  double planted = 0.0;    // on all processes
  std::vector<double> bytes;  // of every exchange of the step, on all processes
};
constexpr int kDisturbedStep = 20;
// Runs the cap to the end of step 20 on `g`, with the defect in that step.
AfterTheStep WithDefect(const MpiCrew& crew, Disturbed* between, Grid g, Disturbed::Defect defect, int lost) {
  const Case c = CapCase(2, false);
  Solvers one = MakeOne(c), cut = MakeCut(c, g, crew.group());
  between->defect = defect;
  between->lost = lost;
  between->bytes.clear();
  between->planted = 0;
  AfterTheStep out;
  for (int step = 1; step <= kDisturbedStep; ++step) {
    between->active = step == kDisturbedStep;
    Need(Advance(&one, c.stop_s), c.name);
    const Status s = Advance(&cut, c.stop_s);
    between->active = false;
    if (step < kDisturbedStep) Need(s, c.name + " on " + g.Name());
    else out.refused = !crew.All(s.ok());
  }
  SameState(one.front(), cut.front(), g, crew, {c.name, g, kDisturbedStep}, &out.fields);
  crew.Merge(&out.fields);
  const double a = one.front().time_s(), b = cut.front().time_s();
  out.clock = !crew.All(std::memcmp(&a, &b, sizeof a) == 0);
  for (const auto& p : crew.Everyone({static_cast<double>(between->planted)})) out.planted += p.front();
  for (const auto& theirs : crew.Everyone(between->bytes)) {
    if (out.bytes.size() < theirs.size()) out.bytes.resize(theirs.size(), 0.0);
    for (std::size_t n = 0; n < theirs.size(); ++n) out.bytes[n] += theirs[n];
  }
  between->defect = Disturbed::Defect::none;
  return out;
}
void FaultRows(const Writer& w) {
  using Defect = Disturbed::Defect;
  Disturbed* between = nullptr;
  const MpiCrew crew(MPI_COMM_WORLD, [&](std::shared_ptr<ProcessGroup> inner) {
    const auto made = std::make_shared<Disturbed>(std::move(inner));
    between = made.get();
    return made;
  });
  // The measured value: how many of the planted defects went unnoticed, plus
  // the differences of the run without a defect.  Gate 0.
  const auto put = [&](const std::string& name, int tried, int unnoticed, const AfterTheStep& good, const std::string& reason, Clock::time_point t0, Extra extra) {
    if (w.rows == nullptr) return;
    if (tried == 0 || good.fields.compared == 0 || good.planted != 0.0) return w.rows->Error(name, "the defect was not planted as declared");
    const double without = static_cast<double>(good.fields.differ) + (good.refused ? 1.0 : 0.0);
    extra.insert(extra.begin(), {{"defects", static_cast<double>(tried)}, {"differences_without_a_defect", without}});
    w.rows->Judge(name, unnoticed == 0 && without == 0.0, unnoticed + without, 0.0, "==", "defects not noticed, and differences without one",
                  "the solver in one piece, in the same program", reason, unnoticed > 0 || without > 0 ? good.fields.first : "", Since(t0), extra);
  };
  {
    const auto t0 = Clock::now();
    const Grid g{2, 2};
    const AfterTheStep good = WithDefect(crew, between, g, Defect::none, -1);
    int tried = 0, unnoticed = 0, refused = 0;
    std::string which;
    double fewest = std::numeric_limits<double>::infinity();
    for (std::size_t n = 0; n < good.bytes.size(); ++n) {
      if (good.bytes[n] == 0.0) continue;  // an exchange that carries nothing on this grid
      const AfterTheStep bad = WithDefect(crew, between, g, Defect::message_lost, static_cast<int>(n));
      Require(bad.planted > 0.0, "the messages were lost");
      ++tried;
      refused += bad.refused ? 1 : 0;
      if (!bad.refused) fewest = std::min(fewest, static_cast<double>(bad.fields.differ));
      if (!bad.refused && bad.fields.differ == 0) {
        ++unnoticed;
        which += " " + std::to_string(n);
      }
    }
    put("mpi.np4.fault.message_lost", tried, unnoticed, good,
        which.empty() ? "the loss of every exchange is noticed" : "the loss of these exchanges of the step is not noticed:" + which, t0,
        {{"refused_steps", static_cast<double>(refused)}, {"fewest_values_that_differ", std::isfinite(fewest) ? fewest : 0.0}});
  }
  {
    const auto t0 = Clock::now();
    const Grid g{4, 1};
    const AfterTheStep good = WithDefect(crew, between, g, Defect::none, -1), bad = WithDefect(crew, between, g, Defect::wrong_partner, -1);
    const bool noticed = bad.refused || bad.fields.differ > 0;
    put("mpi.np4.fault.wrong_partner", bad.planted > 0.0 ? 1 : 0, noticed ? 0 : 1, good, bad.refused ? "the solver refuses the step" : "first difference: " + bad.fields.first, t0,
        {{"values_that_differ", static_cast<double>(bad.fields.differ)}});
  }
  const auto t0 = Clock::now();
  const Grid g{2, 2};
  const AfterTheStep good = WithDefect(crew, between, g, Defect::none, -1), bad = WithDefect(crew, between, g, Defect::agreement_misses_process, -1);
  put("mpi.np4.fault.agreement_misses_process", bad.planted > 0.0 ? 1 : 0, bad.clock ? 0 : 1, good, bad.clock ? "the clock differs" : "the clock does not differ", t0,
      {{"values_that_differ", static_cast<double>(bad.fields.differ)}});
}

// ---------------------------------------------------------------------------
// mpi.scaling.npN: a measurement
// ---------------------------------------------------------------------------
void ScalingRow(const Writer& w, const MpiCrew& crew) {
  constexpr int kNotTimed = 5, kTimed = 60;
  const Grid g{crew.size(), 1};
  const Case c = CapCase(2, false, 0.35, 0.0, 512, 128);
  Solvers s = MakeCut(c, g, crew.group());
  for (int n = 0; n < kNotTimed; ++n) Need(Advance(&s, c.stop_s), c.name);
  MPI_Barrier(crew.comm());
  const double begin = MPI_Wtime();
  for (int n = 0; n < kTimed; ++n) Need(Advance(&s, c.stop_s), c.name);
  double seconds = MPI_Wtime() - begin;
  MPI_Allreduce(MPI_IN_PLACE, &seconds, 1, MPI_DOUBLE, MPI_MAX, crew.comm());
  if (w.rows)
    w.rows->Diagnostic("mpi.scaling.np" + std::to_string(crew.size()), kTimed / seconds, "steps per second",
                       "cap on 512x128 cells, second order, grid " + g.Name() + ", " + std::to_string(kTimed) + " steps", seconds,
                       {{"processes", static_cast<double>(crew.size())}, {"seconds_per_step", seconds / kTimed}});
}

int Run(int argc, char** argv) {
  const MpiCrew crew(MPI_COMM_WORLD);
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  const std::string only = args.ok() ? args.value().get("only") : "";
  const bool four = only == "situations" || only == "faults";
  if (!args.ok() || (only != "common" && only != "scaling" && !four)) {
    if (crew.root()) std::cerr << "usage: mpirun -np N amhd-test-parallel-mpi --group-dir DIR --group parallel-mpi --test-name NAME --only common|situations|faults|scaling\n";
    return 2;
  }
  if (four && crew.size() != 4) {
    if (crew.root()) std::cerr << "the rows of --only " << only << " are those of 4 processes\n";
    return 2;
  }
  const Args& a = args.value();
  Result<RunContext> ctx = MakeError(Code::unsupported, "test", "not the root");
  if (crew.root()) ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "mpi"));
  if (!crew.All(ctx.ok() || !crew.root())) {
    if (crew.root()) std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  if (ctx.ok()) rows.ctx = &ctx.value();
  Writer w;
  w.rows = crew.root() ? &rows : nullptr;
  w.crew = &crew;
  w.oracle = "the solver in one piece, made by every process for itself";
  const std::string np = "mpi.np" + std::to_string(crew.size()) + ".";
  if (only == "common") {
    GroupRow(w, crew, np + "group");
    EqualityRows(w, crew, np);
    FailureRows(w, crew, np);
    RestartRows(w, crew, np);
    if (crew.size() > 1) ArgumentsRow(w, crew, np + "arguments");
  }
  if (only == "situations") SituationRows(w, crew, a.get("group-dir"));
  if (only == "faults") FaultRows(w);
  if (only == "scaling") ScalingRow(w, crew);
  return crew.All(rows.not_pass == 0) ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  int status = 2;
  try {
    status = Run(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 3);
  }
  MPI_Finalize();
  return status;
}
