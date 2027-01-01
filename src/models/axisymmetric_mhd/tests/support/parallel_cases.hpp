// tests/support/parallel_cases.hpp
//
// What the test programs of the groups `parallel` and `parallel-mpi` share:
// the cases, the counting of differences, the comparison of a solver that is
// cut into pieces with the solver in one piece, and the runs behind the rows
// that exist both inside one process and on several.
//
// The rows, their gates, the cases, the grids and the witnesses are those of
// PARALLEL_TEST_PROPOSAL_v1.md, approved by the owner before any program of
// these groups was written (DECISIONS.md item 83), with the changes PT-08 to
// PT-14, approved after the first runs (items 84 and 85).  Section numbers
// below are those of that document.  Nothing here may be tuned to an output.
//
// Two kinds of solver appear everywhere:
//   one   the solver in one piece, without a layout and without a group of
//         processes.  It is the reference (Section 2, rule 1).  With several
//         processes, each of them makes it for itself.
//   cut   the solver under test, on a process grid pr x ptheta; its pieces
//         live in this process, or one in each process of the crew.
//
// The header needs no MPI.  The programs that use MPI define
// AMHD_PARALLEL_TESTS_MPI as 1 before they include it and get MpiCrew.
#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_layout.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/process_group.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"

#if defined(AMHD_PARALLEL_TESTS_MPI) && AMHD_PARALLEL_TESTS_MPI
#include <mpi.h>
#include "amps_mhd/mpi_process_group.hpp"
#endif

namespace AMPS::MHD::TestSupport::Parallel {

using Problem = std::shared_ptr<const MeridianProblem>;
using Clock = std::chrono::steady_clock;

// ---------------------------------------------------------------------------
// A process grid, and where in a run a value was compared
// ---------------------------------------------------------------------------
struct Grid {
  int r = 1, t = 1;
  int pieces() const { return r * t; }
  std::string Name() const { return std::to_string(r) + "x" + std::to_string(t); }
  bool operator==(const Grid& o) const { return r == o.r && t == o.t; }
};

struct Place {
  std::string name;  // of the case
  Grid grid;
  int step = 0;      // accepted steps asked for so far; 0 is the start
  std::string Text() const { return name + ", grid " + grid.Name() + ", step " + std::to_string(step); }
};

// ---------------------------------------------------------------------------
// Counting (Section 2, rules 2 to 5)
// ---------------------------------------------------------------------------
// The differences of one row: how many values were compared, how many of them
// differ, and where the first one is.  Values are compared by their bits.
// For rows with a limit: the largest value and where it was found.
struct Tally {
  std::uint64_t compared = 0, differ = 0;
  std::string first;
  double largest = 0.0;
  std::string where;

  void Miss(std::uint64_t values, const std::string& text) {
    if (differ == 0) first = text;
    differ += values;
  }
  // One value, or one statement that must hold.
  void Same(bool same, const Place& at, const std::string& what) {
    ++compared;
    if (!same) Miss(1, at.Text() + ", " + what);
  }
  template <class T>
  void Bits(const T& a, const T& b, const Place& at, const std::string& what) {
    static_assert(std::is_trivially_copyable<T>::value, "compared as bytes");
    Same(std::memcmp(&a, &b, sizeof(T)) == 0, at, what);
  }
  // `n` values; the index of the first difference is named.
  template <class T>
  void Array(const T* a, const T* b, std::size_t n, const Place& at, const char* what) {
    compared += n;
    if (n == 0 || std::memcmp(a, b, n * sizeof(T)) == 0) return;
    for (std::size_t k = 0; k < n; ++k)
      if (std::memcmp(a + k, b + k, sizeof(T)) != 0) Miss(1, at.Text() + ", " + what + "[" + std::to_string(k) + "]");
  }
  // Two arrays that must have the same length as well.
  template <class T>
  void Array(const std::vector<T>& a, const std::vector<T>& b, const Place& at, const char* what) {
    if (a.size() != b.size()) {
      ++compared;
      Miss(1, at.Text() + ", " + what + " has " + std::to_string(b.size()) + " values instead of " + std::to_string(a.size()));
      return;
    }
    Array(a.data(), b.data(), a.size(), at, what);
  }
  // A value that has a limit.  A value that is not a number counts as infinite.
  void Value(double v, const Place& at, const std::string& what) {
    ++compared;
    if (std::isnan(v)) v = std::numeric_limits<double>::infinity();
    if (v > largest || where.empty()) {
      largest = std::max(v, largest);
      where = at.Text() + ", " + what;
    }
  }
};

// |x| over its scale.  A scale of zero requires x to be exactly zero (§11).
inline double Over(double x, double scale) {
  if (scale > 0.0) return std::fabs(x) / scale;
  return x == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
}

// Every field of an outcome.
inline std::string Full(const Status& s) {
  if (s.ok()) return "ok";
  const Error& e = s.error();
  return std::string(CodeName(e.code)) + " | " + e.operation + " | " + e.detail + " | index " + std::to_string(e.index) + " stage " +
         std::to_string(e.stage) + " epoch " + std::to_string(e.epoch);
}
template <class T>
Status StatusOf(const Result<T>& r) {
  return r.ok() ? Status::Ok() : Status(r.error());
}

// ---------------------------------------------------------------------------
// The processes that share the solvers under test
// ---------------------------------------------------------------------------
// This class stands for one process without a group: all pieces live here.
// MpiCrew below is the other kind.  Its agreements are the test's own; they
// use nothing of the ProcessGroup under test.
class Crew {
 public:
  virtual ~Crew() = default;
  virtual int rank() const { return 0; }
  virtual int size() const { return 1; }
  bool root() const { return rank() == 0; }
  // The group that the solvers get; null without processes.
  virtual std::shared_ptr<ProcessGroup> group() const { return nullptr; }
  // True on every process when it is true on all.
  virtual bool All(bool mine) const { return mine; }
  // Adds the tallies of all processes; every process gets the result.
  virtual void Merge(Tally*) const {}
  // The array of every process, in their order, on every process.
  virtual std::vector<std::vector<double>> Everyone(const std::vector<double>& mine) const { return {mine}; }
  // The array of the root on every process.
  virtual void FromRootToAll(std::vector<double>*) const {}
  virtual std::string TextOfRoot(const std::string& mine) const { return mine; }
};

#if defined(AMHD_PARALLEL_TESTS_MPI) && AMHD_PARALLEL_TESTS_MPI
class MpiCrew final : public Crew {
 public:
  // Collective.  `wrap`, when given, puts an object of the test between the
  // solvers and the group (fault controls).
  using Wrap = std::function<std::shared_ptr<ProcessGroup>(std::shared_ptr<ProcessGroup>)>;
  explicit MpiCrew(MPI_Comm comm, const Wrap& wrap = nullptr) {
    MPI_Comm_dup(comm, &comm_);  // for the agreements of the test
    MPI_Comm_rank(comm_, &rank_);
    MPI_Comm_size(comm_, &size_);
    group_ = Take(MakeMpiProcessGroup(comm), "group of processes");
    if (wrap) group_ = wrap(group_);
  }
  // Collective.  The solvers made with the group must have ended.
  ~MpiCrew() override {
    group_.reset();
    MPI_Comm_free(&comm_);
  }
  MpiCrew(const MpiCrew&) = delete;
  MpiCrew& operator=(const MpiCrew&) = delete;
  int rank() const override { return rank_; }
  int size() const override { return size_; }
  std::shared_ptr<ProcessGroup> group() const override { return group_; }
  MPI_Comm comm() const { return comm_; }
  bool All(bool mine) const override {
    int v = mine ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_INT, MPI_MIN, comm_);
    return v == 1;
  }
  void Merge(Tally* t) const override {
    // The text of the lowest process that has a difference, or of the one with
    // the largest value.
    int with = t->differ > 0 ? rank_ : size_;
    MPI_Allreduce(MPI_IN_PLACE, &with, 1, MPI_INT, MPI_MIN, comm_);
    if (with < size_) t->first = Text(with, "process " + std::to_string(rank_) + ": " + t->first);
    std::uint64_t sums[2] = {t->compared, t->differ};
    MPI_Allreduce(MPI_IN_PLACE, sums, 2, MPI_UINT64_T, MPI_SUM, comm_);
    t->compared = sums[0];
    t->differ = sums[1];
    double most = t->largest;
    MPI_Allreduce(MPI_IN_PLACE, &most, 1, MPI_DOUBLE, MPI_MAX, comm_);
    int holder = t->largest == most && !t->where.empty() ? rank_ : size_;
    MPI_Allreduce(MPI_IN_PLACE, &holder, 1, MPI_INT, MPI_MIN, comm_);
    if (holder < size_) t->where = Text(holder, "process " + std::to_string(rank_) + ": " + t->where);
    t->largest = most;
  }
  std::vector<std::vector<double>> Everyone(const std::vector<double>& mine) const override {
    int n = static_cast<int>(mine.size());
    std::vector<int> counts(static_cast<std::size_t>(size_)), at(counts.size());
    MPI_Allgather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, comm_);
    int total = 0;
    for (std::size_t p = 0; p < counts.size(); ++p) {
      at[p] = total;
      total += counts[p];
    }
    std::vector<double> all(static_cast<std::size_t>(total) + 1);
    MPI_Allgatherv(mine.data(), n, MPI_DOUBLE, all.data(), counts.data(), at.data(), MPI_DOUBLE, comm_);
    std::vector<std::vector<double>> out;
    for (std::size_t p = 0; p < counts.size(); ++p) out.emplace_back(all.begin() + at[p], all.begin() + at[p] + counts[p]);
    return out;
  }
  void FromRootToAll(std::vector<double>* v) const override {
    long n = static_cast<long>(v->size());
    MPI_Bcast(&n, 1, MPI_LONG, 0, comm_);
    v->resize(static_cast<std::size_t>(n));
    if (n > 0) MPI_Bcast(v->data(), static_cast<int>(n), MPI_DOUBLE, 0, comm_);
  }
  std::string TextOfRoot(const std::string& mine) const override { return Text(0, mine); }

 private:
  std::string Text(int from, std::string text) const {
    int n = static_cast<int>(text.size());
    MPI_Bcast(&n, 1, MPI_INT, from, comm_);
    text.resize(static_cast<std::size_t>(n));
    if (n > 0) MPI_Bcast(&text[0], n, MPI_CHAR, from, comm_);
    return text;
  }
  MPI_Comm comm_ = MPI_COMM_NULL;
  int rank_ = 0, size_ = 1;
  std::shared_ptr<ProcessGroup> group_;
};
#endif

// ---------------------------------------------------------------------------
// The cases (Section 3)
// ---------------------------------------------------------------------------
// One solver of a case.  Only `pair` has two of them.
struct Arm {
  std::shared_ptr<const MeridianMesh> mesh;
  Problem problem;
  MeridianOptions opt;
  double start_s = 0.0;
};
struct Case {
  std::string family;  // the name in the rows
  std::string name;    // the family with the order and what else varies
  std::vector<Arm> arms;
  double stop_s = 0.0;
  int steps = 12;      // the run ends earlier when the solver refuses a step
  const MeridianMesh& mesh() const { return *arms.front().mesh; }
  const MeridianOptions& opt() const { return arms.front().opt; }
};

// A slab whose data are functions of position, continued outside by the same
// functions.  Uniform poloidal field (bx, by) [T] with the flux function
// A = bx y - by x [T m]; and A += arch sin(2 pi x) y (top - y), a field that
// crosses the conical faces between the walls y = 0 and y = top, and not these.
class SlabData final : public MeridianProblem {
 public:
  std::function<MeridianState(double, double)> state;  // without B.x and B.y
  double bx = 0.0, by = 0.0, arch = 0.0, top = 0.0;
  std::string Name() const override { return "parallel-test-slab"; }
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    MeridianState s = state(at.x1, at.x2);
    s.B.x = bx + arch * std::sin(2.0 * kPi * at.x1) * (top - 2.0 * at.x2);
    s.B.y = by - arch * 2.0 * kPi * std::cos(2.0 * kPi * at.x1) * at.x2 * (top - at.x2);
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    return bx * at.x2 - by * at.x1 + arch * std::sin(2.0 * kPi * at.x1) * at.x2 * (top - at.x2);
  }
};
// The same on a full shell, in a uniform axial field `axial_T`; the azimuthal
// velocity is made to vanish on the axis.
class ShellData final : public MeridianProblem {
 public:
  std::function<MeridianState(double, double)> state;
  double axial_T = 0.0;
  std::string Name() const override { return "parallel-test-shell"; }
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    MeridianState s = state(at.x1, at.x2);
    s.B = {axial_T * std::cos(at.x2), -axial_T * std::sin(at.x2), 0.0};
    s.v.z *= std::sin(at.x2);
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return kPi * axial_T * at.R_m * at.R_m; }
};

// Field of unit Alfven speed at unit density [T].
inline double UnitField() { return std::sqrt(kMu0); }

inline std::shared_ptr<const MeridianMesh> SlabMesh(int nx, int ny) {
  return std::make_shared<const MeridianMesh>(Take(MeridianMesh::CreateCartesian(0.0, 1.0, nx, 0.0, 0.4, ny), "slab"));
}
// Full shell with both poles, inner radius 1 m.
inline std::shared_ptr<const MeridianMesh> ShellMesh(int nr, int ntheta, double ratio = 2.0) {
  MeridianMeshSpec s;
  s.r_min_m = 1.0;
  s.r_max_m = ratio;
  s.nr = nr;
  s.ntheta = ntheta;
  return std::make_shared<const MeridianMesh>(Take(MeridianMesh::Create(s), "shell"));
}
inline std::shared_ptr<const MeridianMesh> SunMesh(int nr, int ntheta) {
  return std::make_shared<const MeridianMesh>(SolarMesh(nr, ntheta));
}
// Options shared by all cases: `hlld`, and the transfers of the last step.
inline MeridianOptions CommonOptions(int order) {
  MeridianOptions o;
  o.face.solver = Take(FindFaceSolver("hlld"), "face solver");
  o.face.gamma = 5.0 / 3.0;
  o.face.mu0 = kMu0;
  o.order = order;
  o.record_step_fluxes = true;
  return o;
}
inline std::string OrderText(int order) { return ", order " + std::to_string(order); }
inline Case OneArm(std::string family, std::string name, std::shared_ptr<const MeridianMesh> mesh, Problem problem, MeridianOptions opt,
                   double stop_s, int steps) {
  Case c;
  c.family = std::move(family);
  c.name = std::move(name);
  c.arms.push_back({std::move(mesh), std::move(problem), std::move(opt), 0.0});
  c.stop_s = stop_s;
  c.steps = steps;
  return c;
}

// `r` and `t`: the kind of the two boundaries in x (radial) and in y (angular).
inline Case ConstantCase(int order, MeridianBoundary r, MeridianBoundary t) {
  auto p = std::make_shared<SlabData>();
  p->state = [](double, double) {
    MeridianState s;
    s.rho = 1.0;
    s.p = 0.7;
    s.v = {0.3, -0.2, 0.1};
    s.B = {0.0, 0.0, 0.4 * UnitField()};
    return s;
  };
  p->bx = 0.6 * UnitField();
  p->by = 0.3 * UnitField();
  MeridianOptions o = CommonOptions(order);
  o.inner = o.outer = r;
  o.lower = o.upper = t;
  const auto word = [](MeridianBoundary b) { return b == MeridianBoundary::periodic ? "periodic" : "open"; };
  return OneArm("constant", "constant" + OrderText(order) + ", " + word(r) + " in x, " + word(t) + " in y", SlabMesh(31, 17), p, o, 1.0, 12);
}
// The front stands on the middle seam at the start and is not straight.
inline Case ShockCase(int order) {
  auto p = std::make_shared<SlabData>();
  p->state = [](double x, double y) {
    MeridianState s;
    const bool behind = x < 0.45 + 0.05 * std::sin(2.0 * kPi * y / 0.4);
    s.rho = behind ? 4.0 : 1.0 + 0.1 * std::cos(2.0 * kPi * y / 0.4);
    s.p = behind ? 30.0 : 0.1;
    s.v = {behind ? 4.0 : 0.0, behind ? 0.2 : 0.0, 0.1 * y};
    s.B = {0.0, 0.0, (behind ? 1.0 : 0.3) * UnitField()};
    s.fraction[0] = behind ? 1.0 : 0.0;
    s.fraction[1] = y < 0.2 ? 0.25 : 0.75;
    return s;
  };
  p->bx = 0.5 * UnitField();
  p->by = 0.4 * UnitField();
  MeridianOptions o = CommonOptions(order);
  o.tags = 2;
  o.inner = o.outer = o.lower = o.upper = MeridianBoundary::copy;
  o.shock_switch = MeridianShockSwitch::pressure_jump_1;
  o.shock_switch_threshold = 1.0;
  return OneArm("shock", "shock" + OrderText(order), SlabMesh(33, 20), p, o, 0.08, 16);
}
// The shock with a mirror wall on the lower side of the mesh, or on both, and a
// field that crosses the conical faces between them.
inline Case WallCase(int order, bool both) {
  Case c = ShockCase(order);
  Arm& a = c.arms.front();
  auto p = std::make_shared<SlabData>(static_cast<const SlabData&>(*a.problem));
  p->by = 0.0;
  p->arch = 3.0 * UnitField();
  p->top = a.mesh->theta_face_rad().back();
  a.problem = p;
  a.opt.lower = MeridianBoundary::reflect;
  if (both) a.opt.upper = MeridianBoundary::reflect;
  c.family = "wall";
  c.name = std::string("shock beside ") + (both ? "two walls" : "a lower wall") + OrderText(order);
  return c;
}
// Every cell has its own state: pressures over six decades, densities over
// 2 x `rho_decades`.  The seeds are fixed (Section 2, rule 9).
inline std::vector<MeridianState> RoughStates(int cells, double rho_decades, unsigned seed, bool with_field) {
  std::mt19937 rng(seed);
  const auto u = [&rng] { return std::uniform_real_distribution<double>(-1.0, 1.0)(rng); };
  std::vector<MeridianState> out;
  for (int n = 0; n < cells; ++n) {
    MeridianState s;
    s.rho = std::pow(10.0, rho_decades * u());
    s.p = std::pow(10.0, 3.0 * u());
    s.v.x = u();
    s.v.y = u();
    s.v.z = u();
    if (with_field) s.B.z = 0.3 * u() * UnitField();
    s.fraction[0] = 0.5 * (1.0 + u());
    out.push_back(s);
  }
  return out;
}
inline int IndexIn(double x, int n) { return std::min(n - 1, std::max(0, static_cast<int>(x * n))); }
inline Case RoughSlabCase(int order) {
  constexpr int nx = 34, ny = 18;
  auto p = std::make_shared<SlabData>();
  const auto cells = std::make_shared<const std::vector<MeridianState>>(RoughStates(nx * ny, 1.5, 17, true));
  p->state = [cells](double x, double y) { return (*cells)[static_cast<std::size_t>(IndexIn(x, nx) * ny + IndexIn(y / 0.4, ny))]; };
  p->bx = 0.2 * UnitField();
  p->by = -0.1 * UnitField();
  MeridianOptions o = CommonOptions(order);
  o.tags = 1;
  o.inner = o.outer = o.lower = o.upper = MeridianBoundary::copy;
  return OneArm("rough_slab", "rough_slab" + OrderText(order), SlabMesh(nx, ny), p, o, 0.05, 25);
}
// With the radius ratio 30 the cells are wide: the centroid of a conical face
// lies far from that of the cell, and slopes are dropped for positivity.
inline Case RoughShellCase(int order) {
  constexpr int nr = 29, nt = 18;
  constexpr double ratio = 30.0;
  auto p = std::make_shared<ShellData>();
  const auto cells = std::make_shared<const std::vector<MeridianState>>(RoughStates(nr * nt, 2.1, 12, false));
  p->state = [cells](double r, double theta) {
    return (*cells)[static_cast<std::size_t>(IndexIn((r - 1.0) / (ratio - 1.0), nr) * nt + IndexIn(theta / kPi, nt))];
  };
  p->axial_T = 0.3 * UnitField();
  MeridianOptions o = CommonOptions(order);
  o.tags = 1;
  return OneArm("rough_shell", "rough_shell" + OrderText(order), ShellMesh(nr, nt, ratio), p, o, 0.05, 25);
}
inline Case TorsionalCase(int order) {
  Meridian::TorsionalWaveParameters p;
  p.epsilon = 0.1;
  return OneArm("torsional", "torsional" + OrderText(order), ShellMesh(30, 18), Take(Meridian::MakeTorsionalWave(p), "torsional wave"),
                CommonOptions(order), 0.5, 12);
}
inline Case RingCase(int order) {
  Meridian::MagneticRingParameters p;
  p.sigma_r0 = 0.15;
  p.amplitude = 0.6;
  return OneArm("ring", "ring" + OrderText(order), ShellMesh(32, 20), Take(Meridian::MakeMagneticRing(p), "ring"), CommonOptions(order), 0.5, 12);
}
inline Case LoopCase() {
  Meridian::FluxLoopParameters p;
  p.amplitude_Wb = 1e-5;
  p.R0_m = 1.2;
  p.z0_m = 0.3;
  p.radius_m = 0.4;
  p.vz_m_s = 1.0;
  MeridianOptions o = CommonOptions(2);
  o.freeze_fluid = true;
  return OneArm("loop", "loop" + OrderText(2), ShellMesh(29, 17), Take(Meridian::MakeFluxLoop(p), "loop"), o, 0.3, 12);
}
inline MeridianOptions WindOptions(const Solar::WindSetup& s, int order, int sector_cells) {
  MeridianOptions o = SolarOptions(s.wind, true);
  o.face.solver = Take(FindFaceSolver("hlld"), "face solver");
  o.order = order;
  o.tags = 1;
  o.audit_boundary = true;
  o.record_step_fluxes = true;
  o.sector_cells = sector_cells;
  return o;
}
inline Case PulseCase(int order) {
  Solar::WindSetup s;
  s.pulse.epsilon = 0.3;
  s.pulse.centre_m = 10.0 * Solar::kSolarRadius_m;
  s.pulse.half_width_m = 6.0 * Solar::kSolarRadius_m;
  return OneArm("pulse", "pulse" + OrderText(order), SunMesh(32, 17), Take(Solar::MakeWind(s), "wind"), WindOptions(s, order, 4), 1e5, 12);
}
// `edge`: where the driven cap ends, in columns of the mesh; 0 keeps the angle
// of the problem pack (45 degrees, the middle of the 16 columns).
inline Case CapCase(int order, bool columns, double cfl = 0.35, double edge = 0.0, int nr = 32, int nt = 16) {
  Solar::WindSetup s;
  s.driver.drive = Solar::Drive::localized;
  s.driver.duration_s = 1200.0;
  std::string name = (columns ? "columns" : "cap") + OrderText(order);
  if (edge > 0.0) {
    s.driver.edge_angle_rad = edge * 0.5 * kPi / nt;
    s.driver.core_angle_rad = 0.5 * s.driver.edge_angle_rad;
    name += ", drive to column " + std::to_string(edge).substr(0, 4);
  }
  MeridianOptions o = WindOptions(s, order, 5);
  if (cfl != 0.35) name += ", Courant number " + std::to_string(cfl).substr(0, 4);
  o.cfl = cfl;
  o.transport = columns ? MeridianTransport::columns : MeridianTransport::full;
  o.shock_switch = MeridianShockSwitch::pressure_jump_1;
  o.shock_switch_threshold = 0.5;
  return OneArm(columns ? "columns" : "cap", name, SunMesh(nr, nt), Take(Solar::MakeWind(s), "wind"), o, 1e5, 40);
}
inline Case PairCase(int order) {
  Case c = CapCase(order, false);
  c.arms.push_back(CapCase(order, true).arms.front());
  c.family = "pair";
  c.name = "pair" + OrderText(order);
  return c;
}

inline const std::vector<std::string>& Families() {
  static const std::vector<std::string> names = {"constant", "shock", "rough_slab", "rough_shell", "torsional", "ring",
                                                 "loop",     "pulse", "cap",        "columns",     "pair"};
  return names;
}
inline std::vector<Case> CasesOf(const std::string& family) {
  if (family == "loop") return {LoopCase()};
  std::vector<Case> out;
  for (int order : {1, 2}) {
    if (family == "constant") {
      const MeridianBoundary open = MeridianBoundary::copy, periodic = MeridianBoundary::periodic;
      out.push_back(ConstantCase(order, open, open));
      out.push_back(ConstantCase(order, open, periodic));
      out.push_back(ConstantCase(order, periodic, open));
    } else if (family == "shock") out.push_back(ShockCase(order));
    else if (family == "rough_slab") out.push_back(RoughSlabCase(order));
    else if (family == "rough_shell") out.push_back(RoughShellCase(order));
    else if (family == "torsional") out.push_back(TorsionalCase(order));
    else if (family == "ring") out.push_back(RingCase(order));
    else if (family == "pulse") out.push_back(PulseCase(order));
    else if (family == "cap") out.push_back(CapCase(order, false));
    else if (family == "columns") out.push_back(CapCase(order, true));
    else if (family == "pair") out.push_back(PairCase(order));
    else throw std::runtime_error("no such case: " + family);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Grids (Section 3)
// ---------------------------------------------------------------------------
// Whether the case allows the grid: a direction with periodic boundaries is
// not cut (PA-12), and a part has at least four cells.
inline bool Allows(const Case& c, Grid g) {
  if (g.r > 1 && (c.opt().inner == MeridianBoundary::periodic || c.mesh().nr() / g.r < kMeridianMinimumCut)) return false;
  return g.t == 1 || (c.opt().lower != MeridianBoundary::periodic && c.mesh().ntheta() / g.t >= kMeridianMinimumCut);
}
inline std::vector<Grid> AllowedOf(const Case& c, const std::vector<Grid>& wanted) {
  std::vector<Grid> out;
  for (Grid g : wanted)
    if (Allows(c, g) && std::find(out.begin(), out.end(), g) == out.end()) out.push_back(g);
  return out;
}
// In one process: the list of Section 3 and the finest grid of the mesh.
inline std::vector<Grid> LocalGrids(const Case& c) {
  const int r = c.opt().inner == MeridianBoundary::periodic ? 1 : c.mesh().nr() / kMeridianMinimumCut;
  const int t = c.opt().lower == MeridianBoundary::periodic ? 1 : c.mesh().ntheta() / kMeridianMinimumCut;
  return AllowedOf(c, {{2, 1}, {3, 1}, {4, 1}, {1, 2}, {1, 3}, {1, 4}, {2, 2}, {3, 3}, {r, t}});
}
// On `processes` processes: every grid with at most so many pieces.
inline std::vector<Grid> SharedGrids(const Case& c, int processes) {
  std::vector<Grid> wanted;
  for (int r = 1; r <= processes; ++r)
    for (int t = 1; r * t <= processes; ++t) wanted.push_back({r, t});
  return AllowedOf(c, wanted);
}

// ---------------------------------------------------------------------------
// The part of the mesh that a piece has, worked out here from the grid alone
// ---------------------------------------------------------------------------
struct Block {
  int i0 = 0, i1 = 0, j0 = 0, j1 = 0;
  bool any = false;
  int nr() const { return i1 - i0; }
  int nt() const { return j1 - j0; }
};
inline Block BlockOf(const MeridianMesh& m, Grid g, int piece) {
  if (piece >= g.pieces()) return {};
  const int a = piece / g.t, b = piece % g.t;
  return {a * m.nr() / g.r, (a + 1) * m.nr() / g.r, b * m.ntheta() / g.t, (b + 1) * m.ntheta() / g.t, true};
}
// The number of the piece that has the cell.
inline int PieceOf(const MeridianMesh& m, Grid g, int i, int j) {
  for (int n = 0; n < g.pieces(); ++n) {
    const Block b = BlockOf(m, g, n);
    if (i >= b.i0 && i < b.i1 && j >= b.j0 && j < b.j1) return n;
  }
  throw std::runtime_error("a cell without a piece");
}
// What solution() returns on this process: the whole mesh without a group, the
// block of the piece with one.
inline Block HeldBlock(const MeridianMesh& m, Grid g, const Crew& crew) {
  return crew.group() ? BlockOf(m, g, crew.rank()) : Block{0, m.nr(), 0, m.ntheta(), true};
}

// ---------------------------------------------------------------------------
// Making and stepping the solvers of a case
// ---------------------------------------------------------------------------
using Solvers = std::vector<MeridianSolver>;

inline MeridianLayout LayoutOf(const MeridianMesh& m, Grid g) {
  return Take(MeridianLayout::Create(m.nr(), m.ntheta(), g.r, g.t), "layout " + g.Name());
}
inline Solvers MakeOne(const Case& c) {
  Solvers out;
  for (const Arm& a : c.arms) out.push_back(Take(MeridianSolver::Create(*a.mesh, a.problem, a.opt, a.start_s), c.name + " in one piece"));
  return out;
}
inline Solvers MakeCut(const Case& c, Grid g, const std::shared_ptr<ProcessGroup>& group) {
  Solvers out;
  for (const Arm& a : c.arms)
    out.push_back(Take(MeridianSolver::Create(*a.mesh, a.problem, a.opt, a.start_s, LayoutOf(*a.mesh, g), group), c.name + " on " + g.Name()));
  return out;
}
inline Status Advance(Solvers* s, double stop_s) {
  if (s->size() == 1) return s->front().StepToward(stop_s);
  std::vector<MeridianSolver*> arms;
  for (MeridianSolver& x : *s) arms.push_back(&x);
  return MeridianSolver::StepLockstep(arms, stop_s);
}

// A problem that forwards to another one, remembers its calls, and fails or
// returns a value that is not a number at chosen calls.
class Watched final : public MeridianProblem {
 public:
  enum Kind { state, inflow, voltage };
  struct Call {
    int kind;
    double x1, x2;  // where: the point, or the lower corner of the face
    bool operator<(const Call& o) const { return std::tie(kind, x1, x2) < std::tie(o.kind, o.x1, o.x2); }
    bool operator==(const Call& o) const { return kind == o.kind && x1 == o.x1 && x2 == o.x2; }
  };
  explicit Watched(Problem base) : base_(std::move(base)) {}
  mutable std::vector<Call> calls;
  mutable bool record = false;
  bool armed = false;
  bool not_a_number = false;  // otherwise an error
  std::set<Call> targets;
  std::string suffix, quiet_suffix;  // added to the two names

  std::string Name() const override { return base_->Name() + suffix; }
  bool InitialDataContainJump() const override { return base_->InitialDataContainJump(); }
  std::string QuietName() const override { return base_->QuietName() + quiet_suffix; }
  bool HasReferenceMassFlux() const override { return base_->HasReferenceMassFlux(); }
  std::vector<double> RadialBreakpoints() const override { return base_->RadialBreakpoints(); }
  Result<MeridianState> State(const MeridianPoint& at) const override { return Pass({state, at.x1, at.x2}, base_->State(at)); }
  Result<double> PsiWb(const MeridianPoint& at) const override { return base_->PsiWb(at); }
  Result<double> BoundaryVoltageV(const MeridianPoint& at) const override { return Pass({voltage, at.x1, at.x2}, base_->BoundaryVoltageV(at)); }
  Result<MeridianState> QuietState(const MeridianPoint& at) const override { return base_->QuietState(at); }
  Result<double> QuietPsiWb(const MeridianPoint& at) const override { return base_->QuietPsiWb(at); }
  Result<double> QuietBoundaryVoltageV(const MeridianPoint& at) const override { return base_->QuietBoundaryVoltageV(at); }
  Result<double> ReferenceMassFluxKgS(const MeridianFaceBox& f) const override { return base_->ReferenceMassFluxKgS(f); }
  Result<MeridianState> InflowState(const MeridianBoundaryFace& f) const override {
    if (f.quiet) return base_->InflowState(f);
    return Pass({inflow, f.inner ? 0.0 : 1.0, f.x2_lo}, base_->InflowState(f));
  }
  Result<double> HeatingW(const MeridianCellBox& b) const override { return base_->HeatingW(b); }

 private:
  static void Spoil(double* v) { *v = std::numeric_limits<double>::quiet_NaN(); }
  // Both: at some points the solver uses the toroidal field alone.
  static void Spoil(MeridianState* s) { s->rho = s->B.z = std::numeric_limits<double>::quiet_NaN(); }
  template <class T>
  Result<T> Pass(const Call& c, Result<T> value) const {
    if (record) calls.push_back(c);
    if (!armed || !targets.count(c)) return value;
    if (!not_a_number)
      return MakeError(Code::nonphysical, "planted", "kind " + std::to_string(c.kind) + " at " + std::to_string(c.x1) + ", " + std::to_string(c.x2));
    if (value.ok()) Spoil(&value.value());
    return value;
  }
  Problem base_;
};

// The index of the cell of `faces` that holds x.
inline int CellAt(const std::vector<double>& faces, double x) {
  const int n = static_cast<int>(std::upper_bound(faces.begin(), faces.end(), x) - faces.begin()) - 1;
  return std::min(static_cast<int>(faces.size()) - 2, std::max(0, n));
}

// Section 2, rule 6: the number and the sizes of the pieces, not only the
// layout that the solver reports.  Throws when the mesh is not cut as asked.
//
// On several processes the arrays of solution() have the sizes of the piece.
// In one process a solver shows its pieces by the order in which it asks the
// problem for the initial state: all cells of one piece, then all of the next,
// each in the order of its rows.
inline void RequireCut(const Case& c, Grid g, const Crew& crew) {
  const MeridianMesh& m = c.mesh();
  const Arm& arm = c.arms.front();
  const auto watched = std::make_shared<Watched>(arm.problem);
  watched->record = true;
  MeridianSolver s = Take(MeridianSolver::Create(m, watched, arm.opt, arm.start_s, LayoutOf(m, g), crew.group()), c.name + " on " + g.Name());
  bool right = s.layout().pr() == g.r && s.layout().ptheta() == g.t && s.processes() == crew.group();
  std::vector<std::pair<int, int>> expected, seen;
  for (int n = 0; n < g.pieces(); ++n) {
    if (crew.group() && n != crew.rank()) continue;
    const Block b = BlockOf(m, g, n);
    for (int i = b.i0; i < b.i1; ++i)
      for (int j = b.j0; j < b.j1; ++j) expected.push_back({i, j});
  }
  for (const Watched::Call& call : watched->calls) {
    if (call.kind != Watched::state) continue;
    const std::pair<int, int> cell{CellAt(m.r_face_m(), call.x1), CellAt(m.theta_face_rad(), call.x2)};
    if (seen.empty() || seen.back() != cell) seen.push_back(cell);
    if (seen.size() == expected.size()) break;
  }
  right = right && seen == expected;
  if (crew.group()) {
    const Block b = BlockOf(m, g, crew.rank());
    const std::size_t nr = static_cast<std::size_t>(b.nr()), nt = static_cast<std::size_t>(b.nt());
    right = right && s.solution().mass.size() == nr * nt && s.solution().fluxes.flux_r.size() == (b.any ? (nr + 1) * nt : 0) &&
            s.solution().fluxes.flux_theta.size() == (b.any ? nr * (nt + 1) : 0);
  }
  if (!crew.All(right)) throw std::runtime_error("the mesh is not cut as asked: " + c.name + " on " + g.Name());
}

// ---------------------------------------------------------------------------
// Comparisons
// ---------------------------------------------------------------------------
// The part of `whole` in the block `b` against the array of the block.
// `more_r`, `more_t`: 1 when the array has a row or a column more than cells.
inline void SameBlock(const std::vector<double>& whole, const std::vector<double>& mine, const Block& b, int nt, int more_r, int more_t,
                      const Place& at, const char* what, Tally* t) {
  if (!b.any || whole.empty()) return t->Same(mine.empty(), at, std::string(what) + " is empty");
  const std::size_t rows = static_cast<std::size_t>(b.nr() + more_r), columns = static_cast<std::size_t>(b.nt() + more_t);
  const std::size_t wide = static_cast<std::size_t>(nt + more_t);
  if (mine.size() != rows * columns) return t->Same(false, at, std::string("the size of ") + what);
  for (std::size_t i = 0; i < rows; ++i)
    t->Array(&whole[(static_cast<std::size_t>(b.i0) + i) * wide + static_cast<std::size_t>(b.j0)], &mine[i * columns], columns, at, what);
}
inline void SameState(const MeridianSolver& one, const MeridianSolver& cut, Grid g, const Crew& crew, const Place& at, Tally* t) {
  const MeridianSolution &a = one.solution(), &b = cut.solution();
  const Block held = HeldBlock(one.mesh(), g, crew);
  const int nt = one.mesh().ntheta();
  SameBlock(a.mass, b.mass, held, nt, 0, 0, at, "mass", t);
  SameBlock(a.pr, b.pr, held, nt, 0, 0, at, "radial momentum", t);
  SameBlock(a.ptheta, b.ptheta, held, nt, 0, 0, at, "polar momentum", t);
  SameBlock(a.lz, b.lz, held, nt, 0, 0, at, "angular momentum", t);
  SameBlock(a.etot, b.etot, held, nt, 0, 0, at, "energy", t);
  SameBlock(a.fluxes.flux_r, b.fluxes.flux_r, held, nt, 1, 0, at, "radial magnetic flux", t);
  SameBlock(a.fluxes.flux_theta, b.fluxes.flux_theta, held, nt, 0, 1, at, "conical magnetic flux", t);
  SameBlock(a.fluxes.flux_phi, b.fluxes.flux_phi, held, nt, 0, 0, at, "toroidal magnetic flux", t);
  for (int q = 0; q < kMeridianMaxTags; ++q) SameBlock(a.tag_mass[q], b.tag_mass[q], held, nt, 0, 0, at, "tag mass", t);
  t->Bits(a.time_s, b.time_s, at, "time of the state");
  t->Same(a.generation == b.generation, at, "number of steps of the state");
  t->Bits(one.time_s(), cut.time_s(), at, "clock");
  t->Same(one.generation() == cut.generation(), at, "generation");
}
inline void SameCounters(const MeridianSolver& one, const MeridianSolver& cut, const Place& at, Tally* t) {
  const MeridianCounters &a = one.counters(), &b = cut.counters();
  using C = MeridianCounters;
  const std::pair<std::uint64_t C::*, const char*> whole[] = {
      {&C::steps, "accepted steps"}, {&C::halvings, "rejected attempts"}, {&C::face_solves, "face solves"}, {&C::face_fallbacks, "fallbacks"},
      {&C::degenerate_limits, "analytic limits"}, {&C::compatible_hll_edges, "two-wave edges"}, {&C::shock_cells, "marked cells"},
      {&C::shock_faces, "switched faces"}, {&C::slope_reductions, "dropped slopes"}};
  for (const auto& w : whole) t->Same(a.*w.first == b.*w.first, at, std::string("counter of ") + w.second);
  const std::pair<double C::*, const char*> real[] = {{&C::min_rho, "smallest density"}, {&C::min_p, "smallest pressure"},
      {&C::min_internal_fraction, "smallest internal fraction"}, {&C::max_flux_imbalance, "largest flux imbalance"},
      {&C::max_flux_drift, "largest flux drift"}, {&C::last_dt_s, "last step"}};
  for (const auto& r : real) t->Bits(a.*r.first, b.*r.first, at, r.second);
  t->Same(a.last_rejection == b.last_rejection, at, "text of the last rejection: [" + a.last_rejection + "] [" + b.last_rejection + "]");
}
// The rows `bookkeeping.identical`.  `whole_sides`: for every side of the mesh,
// whether one and the same piece has had it since the start of the run.
inline std::array<bool, 4> SidesOfOnePiece(Grid g) { return {g.t == 1, g.t == 1, g.r == 1, g.r == 1}; }
inline void SameBooks(const MeridianSolver& one, const MeridianSolver& cut, const std::array<bool, 4>& whole_sides, const Place& at, Tally* t) {
  const MeridianAuditReport a = one.AuditReport(), b = cut.AuditReport();
  t->Same(a.enabled == b.enabled, at, "audit on or off");
  t->Same(a.entries == b.entries, at, "entries of the audit");
  t->Array(a.mismatch.data(), b.mismatch.data(), a.mismatch.size(), at, "audit mismatch");
  t->Array(a.expected_abs.data(), b.expected_abs.data(), a.expected_abs.size(), at, "audit expected");
  t->Array(a.operand_abs.data(), b.operand_abs.data(), a.operand_abs.size(), at, "audit operands");
  t->Bits(a.worst, b.worst, at, "worst entry of the audit");
  t->Same(a.worst_generation == b.worst_generation && a.worst_stage == b.worst_stage && a.worst_side == b.worst_side &&
              a.worst_index == b.worst_index && a.worst_quantity == b.worst_quantity,
          at, "place of the worst entry of the audit");
  const MeridianBoundaryTotals p = one.BoundaryTotals(), q = cut.BoundaryTotals();
  t->Bits(p.heating_J, q.heating_J, at, "integral of the heating");
  for (std::size_t side = 0; side < 4; ++side) {
    if (!whole_sides[side]) continue;
    t->Array(p.effective[side].data(), q.effective[side].data(), p.effective[side].size(), at, "effective total of a side");
    t->Array(p.raw[side].data(), q.raw[side].data(), p.raw[side].size(), at, "raw total of a side");
  }
  const FluxImbalance x = one.Imbalance(), y = cut.Imbalance();
  t->Bits(x.max_abs_Wb, y.max_abs_Wb, at, "largest imbalance of the flux");
  t->Bits(x.max_relative, y.max_relative, at, "largest relative imbalance of the flux");
  t->Bits(x.max_unsigned_Wb, y.max_unsigned_Wb, at, "largest unsigned sum of the flux");
  t->Same(x.worst_cell == y.worst_cell && x.nonzero_on_zero_scale == y.nonzero_on_zero_scale, at, "place of the largest imbalance");
}
// What only the root receives: true where there is something to compare.
template <class T>
bool Received(const Result<T>& one, const Result<T>& cut, const Crew& crew, const Place& at, const char* what, Tally* t) {
  if (!one.ok() || crew.root()) {
    t->Same(Full(StatusOf(one)) == Full(StatusOf(cut)), at, std::string("outcome of ") + what + ": " + Full(StatusOf(cut)));
    return one.ok() && cut.ok();
  }
  return false;
}
// The operator of the accepted state: values into `fields`, flags into `masks`;
// either may be null.
inline void SameOperator(const MeridianSolver& one, const MeridianSolver& cut, const Crew& crew, const Place& at, Tally* fields, Tally* masks) {
  const auto ra = one.SampleOperator(), rb = cut.SampleOperator();
  if (!Received(ra, rb, crew, at, "SampleOperator", fields ? fields : masks)) return;
  using S = MeridianSolver::OperatorSample;
  const S &a = ra.value(), &b = rb.value();
  if (fields) {
    const std::pair<std::vector<double> S::*, const char*> values[] = {{&S::dmass, "rate of mass"}, {&S::dpr, "rate of radial momentum"},
        {&S::dptheta, "rate of polar momentum"}, {&S::dlz, "rate of angular momentum"}, {&S::detot, "rate of energy"}, {&S::emf_V, "voltage"},
        {&S::dflux_phi, "rate of toroidal flux"}, {&S::radial_induction_phi, "radial induction flux"},
        {&S::conical_induction_phi, "conical induction flux"}, {&S::radial_effective_mass, "radial effective mass flux"},
        {&S::conical_effective_mass, "conical effective mass flux"}};
    for (const auto& v : values) fields->Array(a.*v.first, b.*v.first, at, v.second);
    for (std::size_t q = 0; q < 5; ++q) {
      fields->Array(a.radial_flux[q], b.radial_flux[q], at, "radial face flux");
      fields->Array(a.conical_flux[q], b.conical_flux[q], at, "conical face flux");
    }
    for (std::size_t q = 0; q < kMeridianMaxTags; ++q) {
      fields->Array(a.radial_tag_flux[q], b.radial_tag_flux[q], at, "radial tag flux");
      fields->Array(a.conical_tag_flux[q], b.conical_tag_flux[q], at, "conical tag flux");
    }
    fields->Bits(a.dt_cfl_s, b.dt_cfl_s, at, "bound of the step");
  }
  if (masks) {
    const std::pair<std::vector<std::uint8_t> S::*, const char*> flags[] = {{&S::shock_cell, "marked cell"},
        {&S::radial_switched, "switched radial face"}, {&S::conical_switched, "switched conical face"},
        {&S::radial_fallback, "fallback of a radial face"}, {&S::conical_fallback, "fallback of a conical face"},
        {&S::radial_branch, "branch of a radial face"}, {&S::conical_branch, "branch of a conical face"},
        {&S::radial_degenerate, "limit of a radial face"}, {&S::conical_degenerate, "limit of a conical face"}};
    for (const auto& f : flags) masks->Array(a.*f.first, b.*f.first, at, f.second);
  }
}
inline void SamePrimitives(const MeridianSolver& one, const MeridianSolver& cut, const Crew& crew, const Place& at, Tally* t) {
  const auto a = one.Primitives(), b = cut.Primitives();
  if (!Received(a, b, crew, at, "Primitives", t)) return;
  using P = MeridianPrimitives;
  for (auto m : {&P::rho, &P::p, &P::v_r, &P::v_theta, &P::omega, &P::B_r, &P::B_theta, &P::beta})
    t->Array(a.value().*m, b.value().*m, at, "primitive variable");
  for (std::size_t q = 0; q < kMeridianMaxTags; ++q) t->Array(a.value().fraction[q], b.value().fraction[q], at, "tag fraction");
}
inline void SameStepFluxes(const MeridianSolver& one, const MeridianSolver& cut, const Crew& crew, const Place& at, Tally* t) {
  const auto a = one.LastStepFluxes(), b = cut.LastStepFluxes();
  if (!Received(a, b, crew, at, "LastStepFluxes", t)) return;
  using F = MeridianStepFluxes;
  for (auto m : {&F::mass_r, &F::mass_theta, &F::reference_mass_r, &F::reference_mass_theta, &F::fluid_energy_r, &F::fluid_energy_theta, &F::heating_J})
    t->Array(a.value().*m, b.value().*m, at, "transfer of the last step");
  t->Bits(a.value().dt_s, b.value().dt_s, at, "length of the last step");
  t->Same(a.value().generation == b.value().generation, at, "generation of the last step");
}

// ---- ledgers (Section 4.2) -------------------------------------------------
using LineList = std::vector<std::pair<std::string, MeridianLedgerLine>>;
inline LineList LinesOf(const MeridianLedger& l, const std::string& kind) {
  LineList out = {{kind + " mass", l.mass}, {kind + " radial momentum", l.pr}, {kind + " polar momentum", l.ptheta},
                  {kind + " angular momentum", l.lz}, {kind + " energy", l.etot}, {kind + " toroidal flux", l.flux_phi}};
  for (std::size_t q = 0; q < kMeridianMaxTags; ++q) out.push_back({kind + " tag " + std::to_string(q), l.tag[q]});
  return out;
}
// All ledgers of a solver, always in the same order.  Collective.
inline LineList AllLines(const MeridianSolver& s) {
  LineList out = LinesOf(s.Ledger(), "effective");
  for (auto& x : LinesOf(s.RawLedger(), "raw")) out.push_back(x);
  const auto sector = s.SectorLedger();
  if (sector.ok())
    for (auto& x : LinesOf(sector.value(), "sector")) out.push_back(x);
  return out;
}
inline void Closure(const MeridianSolver& s, const Place& at, Tally* t) {
  for (const auto& l : AllLines(s)) t->Value(Over(l.second.residual, l.second.scale), at, l.first + " ledger");
}
inline void Difference(const MeridianSolver& one, const MeridianSolver& cut, const Place& at, Tally* t) {
  const LineList a = AllLines(one), b = AllLines(cut);
  Require(a.size() == b.size(), "the ledgers have the same lines");
  for (std::size_t n = 0; n < a.size(); ++n) {
    const MeridianLedgerLine &x = a[n].second, &y = b[n].second;
    for (double d : {x.initial - y.initial, x.current - y.current, x.boundary - y.boundary, x.source - y.source, x.equilibrium - y.equilibrium,
                     x.residual - y.residual, x.scale - y.scale})
      t->Value(Over(d, x.scale), at, a[n].first + " ledger");
  }
}
// The totals of the four sides are accumulated apart from the ledger.  Their
// sum against its boundary term, and each side against the run in one piece.
// A tag has no raw total of its own (the header of the solver says so).
inline void SideTotals(const MeridianSolver& one, const MeridianSolver& cut, const Place& at, Tally* t) {
  const MeridianBoundaryTotals a = one.BoundaryTotals(), b = cut.BoundaryTotals();
  const LineList effective = LinesOf(cut.Ledger(), "effective"), raw = LinesOf(cut.RawLedger(), "raw");
  const auto check = [&](const auto& x, const auto& y, const LineList& lines, std::size_t quantities) {
    for (std::size_t q = 0; q < quantities; ++q) {
      const double scale = lines[q].second.scale;
      double sum = 0.0;
      for (std::size_t side = 0; side < 4; ++side) {
        sum += y[side][q];
        t->Value(Over(x[side][q] - y[side][q], scale), at, lines[q].first + ", side " + std::to_string(side) + " against one piece");
      }
      t->Value(Over(sum - lines[q].second.boundary, scale), at, lines[q].first + ", the four sides against the ledger");
    }
  };
  check(a.effective, b.effective, effective, effective.size());
  check(a.raw, b.raw, raw, 6);
}

// ---------------------------------------------------------------------------
// Magnetic flux of single cells (Section 4.3)
// ---------------------------------------------------------------------------
// The fluxes of a cut solver over the whole mesh, every seam face with the
// value of its owner, the piece below it.  Without a group the solver gathers
// them so itself; with one the test takes them from every process.
inline MeridianFluxes OwnersFluxes(const MeridianSolver& cut, Grid g, const Crew& crew) {
  if (!crew.group()) return cut.solution().fluxes;
  const MeridianMesh& m = cut.mesh();
  const int nt = m.ntheta();
  const auto r = crew.Everyone(cut.solution().fluxes.flux_r), th = crew.Everyone(cut.solution().fluxes.flux_theta);
  MeridianFluxes out;
  out.flux_r.assign(m.radial_faces(), std::numeric_limits<double>::quiet_NaN());
  out.flux_theta.assign(m.conical_faces(), std::numeric_limits<double>::quiet_NaN());
  // From the last piece to the first: the owner of a seam face has the lower
  // number and writes last.
  for (int n = g.pieces(); n-- > 0;) {
    const Block b = BlockOf(m, g, n);
    const std::size_t p = static_cast<std::size_t>(n);
    for (int i = 0; i <= b.nr(); ++i)
      for (int j = 0; j < b.nt(); ++j)
        out.flux_r[static_cast<std::size_t>((b.i0 + i) * nt + b.j0 + j)] = r[p][static_cast<std::size_t>(i * b.nt() + j)];
    for (int i = 0; i < b.nr(); ++i)
      for (int j = 0; j <= b.nt(); ++j)
        out.flux_theta[static_cast<std::size_t>((b.i0 + i) * (nt + 1) + b.j0 + j)] = th[p][static_cast<std::size_t>(i * (b.nt() + 1) + j)];
  }
  return out;
}
struct FluxSum {
  double sum = 0.0, unsigned_sum = 0.0;  // outward minus inward, and of the absolute values [Wb]
};
// Formed here, not by the library: outward through the outer radial and the
// upper conical face, inward through the others.
inline FluxSum SumOf(const MeridianFluxes& f, int nt, int i, int j) {
  const double inner = f.flux_r[static_cast<std::size_t>(i * nt + j)], outer = f.flux_r[static_cast<std::size_t>((i + 1) * nt + j)];
  const double lower = f.flux_theta[static_cast<std::size_t>(i * (nt + 1) + j)], upper = f.flux_theta[static_cast<std::size_t>(i * (nt + 1) + j + 1)];
  return {(outer - inner) + (upper - lower), std::fabs(outer) + std::fabs(inner) + std::fabs(upper) + std::fabs(lower)};
}
constexpr double kFluxStartLimit = 1e-13;  // §11: initial imbalance over the face scale
constexpr double kFluxDriftLimit = 1e-12;  // §11: drift over the local scale (DECISIONS.md item 26)
constexpr double kFluxMeshLimit = 1e-10;   // §11: imbalance over the largest unsigned sum of the mesh
constexpr double kLedgerLimit = 1e-10;     // §11: closure over the summed absolute operands

// The flux of a set of cells of one cut solver, followed from its start.
class FluxWatch {
 public:
  // `cells`: indices i * ntheta + j.  Values go to the tallies as they are for
  // the start, and as ratios to their limits for the drift.
  FluxWatch(std::vector<int> cells, Tally* start, Tally* drift) : cells_(std::move(cells)), start_(start), drift_(drift) {}

  void Start(const MeridianFluxes& f, int nt, const Place& at) {
    for (int c : cells_) {
      const FluxSum s = SumOf(f, nt, c / nt, c % nt);
      first_.push_back(s);
      start_->Value(Over(s.sum, s.unsigned_sum), at, "cell " + std::to_string(c));
    }
  }
  // `edge_abs_Wb`: per edge, the absolute time-integrated voltage so far, as
  // the restart record has it.  Each of the four edges of a cell enters two of
  // its faces.
  void After(const MeridianFluxes& f, const std::vector<double>& edge_abs_Wb, int nr, int nt, const Place& at) {
    double mesh_scale = 0.0;
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) mesh_scale = std::max(mesh_scale, SumOf(f, nt, i, j).unsigned_sum);
    for (std::size_t n = 0; n < cells_.size(); ++n) {
      const int i = cells_[n] / nt, j = cells_[n] % nt;
      const FluxSum s = SumOf(f, nt, i, j);
      double scale = first_[n].unsigned_sum;
      for (int a : {0, 1})
        for (int b : {0, 1}) scale += 2.0 * edge_abs_Wb[static_cast<std::size_t>((i + a) * (nt + 1) + j + b)];
      double change = std::fabs(s.sum - first_[n].sum);
      if (change < std::numeric_limits<double>::min()) change = 0.0;  // item 26: subnormal numbers carry no relative precision
      const std::string cell = "cell " + std::to_string(cells_[n]);
      drift_->Value(Over(change, scale) / kFluxDriftLimit, at, "drift of " + cell);
      drift_->Value(Over(s.sum, mesh_scale) / kFluxMeshLimit, at, "imbalance of " + cell);
    }
  }

 private:
  std::vector<int> cells_;
  std::vector<FluxSum> first_;
  Tally *start_, *drift_;
};
// The cells on both sides of every seam of a grid, from pole to pole and from
// the inner to the outer boundary.
inline std::vector<int> CellsAtSeams(const MeridianMesh& m, Grid g) {
  std::set<int> out;
  const int nr = m.nr(), nt = m.ntheta();
  for (int a = 1; a < g.r; ++a)
    for (int j = 0; j < nt; ++j)
      for (int i : {a * nr / g.r - 1, a * nr / g.r}) out.insert(i * nt + j);
  for (int b = 1; b < g.t; ++b)
    for (int i = 0; i < nr; ++i)
      for (int j : {b * nt / g.t - 1, b * nt / g.t}) out.insert(i * nt + j);
  return {out.begin(), out.end()};
}
// The absolute time-integrated voltages of the edges, on every process.
inline std::vector<double> EdgeAbs(const MeridianSolver& s, const Crew& crew) {
  std::vector<double> v = s.Snapshot().edge_abs_Wb;
  crew.FromRootToAll(&v);
  Require(v.size() == s.mesh().edges(), "the record has a value for every edge");
  return v;
}

// ---------------------------------------------------------------------------
// Witnesses (Section 3): what the run in one piece did
// ---------------------------------------------------------------------------
struct Seen {
  std::uint64_t steps = 0, rejections = 0, fallbacks = 0, dropped = 0, marked = 0, switched = 0, audited = 0;
  bool field_at_both_poles = false;  // toroidal field in the first and in the last column
  bool flux_changed = false;         // poloidal flux at a radial seam
  bool arms_differ = false;
  void Add(const Solvers& one, const Case& c, const MeridianSolution& start) {
    for (const MeridianSolver& s : one) {
      const MeridianCounters& k = s.counters();
      steps += k.steps;
      rejections += k.halvings;
      fallbacks += k.face_fallbacks;
      dropped += k.slope_reductions;
      marked += k.shock_cells;
      switched += k.shock_faces;
      audited += s.AuditReport().entries;
    }
    const MeridianSolution& now = one.front().solution();
    const std::size_t nt = static_cast<std::size_t>(c.mesh().ntheta()), nr = static_cast<std::size_t>(c.mesh().nr());
    bool lower = false, upper = false;
    for (std::size_t i = 0; i < nr; ++i) {
      lower = lower || now.fluxes.flux_phi[i * nt] != 0.0;
      upper = upper || now.fluxes.flux_phi[i * nt + nt - 1] != 0.0;
    }
    field_at_both_poles = field_at_both_poles || (lower && upper);
    for (std::size_t j = 0; j < nt; ++j)  // the seam of the grid 2x1
      flux_changed = flux_changed || now.fluxes.flux_r[nr / 2 * nt + j] != start.fluxes.flux_r[nr / 2 * nt + j];
    if (one.size() > 1) arms_differ = arms_differ || one[0].solution().etot != one[1].solution().etot;
  }
  // What the case should have done and did not; empty when it did.
  std::string Missing(const std::string& family) const {
    const auto need = [](bool met, const char* what) { return met ? std::string() : std::string(what) + " did not occur; "; };
    if (family == "shock" || family == "wall") return need(marked, "a marked cell") + need(switched, "a switched face");
    if (family == "rough_slab") return need(rejections, "a rejected attempt") + need(fallbacks, "a fallback");
    if (family == "rough_shell") return need(rejections, "a rejected attempt") + need(fallbacks, "a fallback") + need(dropped, "a dropped slope");
    if (family == "torsional") return need(field_at_both_poles, "toroidal field at both poles");
    if (family == "ring" || family == "loop") return need(flux_changed, "a change of the poloidal flux at a radial seam");
    if (family == "pulse") return need(audited, "an entry of the audit");
    if (family == "cap") return need(marked, "a marked cell") + need(audited, "an entry of the audit");
    if (family == "columns") return need(marked, "a marked cell");
    if (family == "pair") return need(arms_differ, "a difference between the arms");
    return "";
  }
  Extra Numbers() const {
    return {{"steps", static_cast<double>(steps)}, {"rejected_attempts", static_cast<double>(rejections)},
            {"fallbacks", static_cast<double>(fallbacks)}, {"dropped_slopes", static_cast<double>(dropped)},
            {"marked_cells", static_cast<double>(marked)}, {"switched_faces", static_cast<double>(switched)},
            {"audit_entries", static_cast<double>(audited)}};
  }
};

// ---------------------------------------------------------------------------
// The walk: one case, the solver in one piece and all grids side by side
// ---------------------------------------------------------------------------
// What a walk judges.  A null tally is not formed.
struct Judged {
  Tally *fields = nullptr, *masks = nullptr, *counters = nullptr, *books = nullptr;
  Tally *closure = nullptr, *difference = nullptr, *sides = nullptr;
  Tally *digits = nullptr;       // against the same grid cut inside this process (Section 5.1)
  Tally *copies = nullptr;       // the two copies of the flux of a seam face, on processes
  Tally *flux_start = nullptr, *flux_drift = nullptr;
  bool every_cell = false;       // flux of all cells, not only of those at a seam
};
// The magnetic flux of every seam face as its two pieces hold it (processes).
inline void SeamCopies(const MeridianSolver& cut, Grid g, const Crew& crew, const Place& at, Tally* t) {
  const auto r = crew.Everyone(cut.solution().fluxes.flux_r), th = crew.Everyone(cut.solution().fluxes.flux_theta);
  if (!crew.root()) return;  // every process has the same arrays now
  const MeridianMesh& m = cut.mesh();
  for (int a = 0; a < g.r; ++a)
    for (int b = 0; b < g.t; ++b) {
      const std::size_t n = static_cast<std::size_t>(a * g.t + b), up = n + static_cast<std::size_t>(g.t), beside = n + 1;
      const Block mine = BlockOf(m, g, static_cast<int>(n));
      const std::size_t nr = static_cast<std::size_t>(mine.nr()), nt = static_cast<std::size_t>(mine.nt());
      if (a + 1 < g.r) t->Array(&r[n][nr * nt], &r[up][0], nt, at, "flux of a radial seam face");
      if (b + 1 < g.t) {
        const std::size_t other = static_cast<std::size_t>(BlockOf(m, g, static_cast<int>(beside)).nt()) + 1;
        for (std::size_t i = 0; i < nr; ++i) t->Array(&th[n][i * (nt + 1) + nt], &th[beside][i * other], 1, at, "flux of a conical seam face");
      }
    }
}
inline void SameDigits(const MeridianSolver& twin, const MeridianSolver& cut, const Crew& crew, const Place& at, Tally* t) {
  const LineList a = AllLines(twin), b = AllLines(cut);
  Require(a.size() == b.size(), "the ledgers have the same lines");
  for (std::size_t n = 0; n < a.size(); ++n) {
    static_assert(sizeof(MeridianLedgerLine) == 7 * sizeof(double), "a line is compared as seven numbers");
    double x[7], y[7];
    std::memcpy(x, &a[n].second, sizeof x);
    std::memcpy(y, &b[n].second, sizeof y);
    t->Array(x, y, 7, at, ("digits of the " + a[n].first + " ledger").c_str());
  }
  const MeridianBoundaryTotals p = twin.BoundaryTotals(), q = cut.BoundaryTotals();
  for (std::size_t side = 0; side < 4; ++side) {
    t->Array(p.effective[side].data(), q.effective[side].data(), p.effective[side].size(), at, "digits of a side");
    t->Array(p.raw[side].data(), q.raw[side].data(), p.raw[side].size(), at, "raw digits of a side");
  }
  const auto x = twin.AuditReport().aggregate, y = cut.AuditReport().aggregate;
  t->Array(x.data(), y.data(), x.size(), at, "aggregate of the audit");
  const MeridianRestart record = cut.Snapshot();
  if (crew.root()) t->Array(EncodeRestart(twin.Snapshot()), EncodeRestart(record), at, "byte of the restart record");
}

// Steps the case in one piece and on every grid of `grids`, compares after
// every step, and adds what the run in one piece did to `seen`.
inline void Walk(const Case& c, const std::vector<Grid>& grids, const Crew& crew, const Judged& j, Seen* seen) {
  // The number of accepted steps, for the comparison "in the middle".
  int accepted = 0;
  {
    Solvers probe = MakeOne(c);
    while (accepted < c.steps && Advance(&probe, c.stop_s).ok()) ++accepted;
  }
  Solvers one = MakeOne(c);
  const MeridianSolution start = one.front().solution();
  struct Cut {
    Grid grid;
    Solvers cut, twin;
    std::vector<FluxWatch> flux;
    bool alive = true;  // the same on every process
  };
  std::vector<Cut> cuts;
  const int nr = c.mesh().nr(), nt = c.mesh().ntheta();
  for (Grid g : grids) {
    RequireCut(c, g, crew);
    Cut x{g, MakeCut(c, g, crew.group()), {}, {}, true};
    if (j.digits) x.twin = MakeCut(c, g, nullptr);
    if (j.flux_start) {
      std::vector<int> cells = CellsAtSeams(c.mesh(), g);
      if (j.every_cell) {
        cells.clear();
        const Block b = HeldBlock(c.mesh(), g, crew);
        for (int i = b.i0; i < b.i1; ++i)
          for (int k = b.j0; k < b.j1; ++k) cells.push_back(i * nt + k);
      }
      for (std::size_t n = 0; n < x.cut.size(); ++n) x.flux.emplace_back(cells, j.flux_start, j.flux_drift);
    }
    cuts.push_back(std::move(x));
  }
  // `whole`: also what is compared at the start and at the end only.
  const auto compare = [&](Cut& x, int step, bool whole, bool middle) {
    for (std::size_t n = 0; n < one.size(); ++n) {
      const Place at{c.name + (one.size() > 1 ? ", arm " + std::to_string(n) : ""), x.grid, step};
      if (j.fields) SameState(one[n], x.cut[n], x.grid, crew, at, j.fields);
      if (j.counters) SameCounters(one[n], x.cut[n], at, j.counters);
      if (j.books) SameBooks(one[n], x.cut[n], SidesOfOnePiece(x.grid), at, j.books);
      if (j.copies) SeamCopies(x.cut[n], x.grid, crew, at, j.copies);
      if (j.flux_start) {
        const MeridianFluxes f = OwnersFluxes(x.cut[n], x.grid, crew);
        if (step == 0) x.flux[n].Start(f, nt, at);
        else x.flux[n].After(f, EdgeAbs(x.cut[n], crew), nr, nt, at);
      }
      if (j.fields && whole) {
        SamePrimitives(one[n], x.cut[n], crew, at, j.fields);
        if (step > 0) SameStepFluxes(one[n], x.cut[n], crew, at, j.fields);
      }
      if ((j.fields && whole) || (j.masks && (whole || middle))) SameOperator(one[n], x.cut[n], crew, at, whole ? j.fields : nullptr, j.masks);
      if (step == 0 || !whole) continue;
      if (j.closure) Closure(x.cut[n], at, j.closure);
      if (j.difference) Difference(one[n], x.cut[n], at, j.difference);
      if (j.sides) SideTotals(one[n], x.cut[n], at, j.sides);
      if (j.digits) SameDigits(x.twin[n], x.cut[n], crew, at, j.digits);
    }
  };
  for (Cut& x : cuts) compare(x, 0, true, false);
  // One step more than was accepted, when the solver refused the next one: the
  // refusal and the state that it leaves are compared as well.
  const int last = std::min(c.steps, accepted + 1);
  Tally* const outcome = j.fields ? j.fields : j.counters ? j.counters : j.flux_drift ? nullptr : j.masks;
  for (int step = 1; step <= last; ++step) {
    const Status a = Advance(&one, c.stop_s);
    for (Cut& x : cuts) {
      if (!x.alive) continue;
      const Status b = Advance(&x.cut, c.stop_s);
      if (!x.twin.empty()) (void)Advance(&x.twin, c.stop_s);
      const Place at{c.name, x.grid, step};
      const bool same = Full(a) == Full(b);
      if (outcome) outcome->Same(same, at, "outcome of the step: [" + Full(a) + "] [" + Full(b) + "]");
      // Processes that received something else could take different ways, and
      // the solvers must not be used any more.
      x.alive = crew.All(same);
      if (!x.alive) {
        Require(outcome != nullptr, "a cut solver ends a step like the one in one piece: " + at.Text());
        continue;
      }
      compare(x, step, step == last, step == accepted / 2);
    }
  }
  if (seen) seen->Add(one, c, start);
}

// ---------------------------------------------------------------------------
// Rejected steps and failures (Section 4.4)
// ---------------------------------------------------------------------------
// One comparison of the outcome of a call, of the state and of the counters.
// False on every process when the outcome differs anywhere.
inline bool SameOutcome(const Status& a, const Status& b, const Crew& crew, const Place& at, const std::string& what, Tally* t) {
  const bool same = Full(a) == Full(b);
  t->Same(same, at, what + ": [" + Full(a) + "] [" + Full(b) + "]");
  return crew.All(same);
}
struct Rejections {
  std::uint64_t by_hook = 0, by_cell = 0;
};
// `rejection.global`.  The hook of the stage is asked on the root only: on the
// other processes it would accept, and on several arms only the first has it,
// so an attempt that all of them discard was agreed upon.
inline Rejections RejectedSteps(const Crew& crew, const std::function<std::vector<Grid>(const Case&)>& grids, Tally* t) {
  Rejections found;
  // `reference` is made in one piece and `c` on the grids; they differ in the
  // hook only.
  const auto follow = [&](const Case& reference, const Case& c, bool hook) {
    for (Grid g : grids(c)) {
      Solvers one = MakeOne(reference), cut = MakeCut(c, g, crew.group());
      for (int step = 1; step <= c.steps; ++step) {
        const Place at{c.name, g, step};
        const std::uint64_t before = one.front().counters().halvings;
        const Status a = Advance(&one, c.stop_s), b = Advance(&cut, c.stop_s);
        if (!SameOutcome(a, b, crew, at, "outcome of the step", t)) break;
        for (std::size_t n = 0; n < one.size(); ++n) {
          SameState(one[n], cut[n], g, crew, at, t);
          SameCounters(one[n], cut[n], at, t);
        }
        const MeridianCounters& k = one.front().counters();
        // The text of a rejection that comes from a cell or a face names it.
        const bool named = k.last_rejection.find("[index ") != std::string::npos;
        const bool injected = k.last_rejection.find("injected fault") != std::string::npos;
        if (k.halvings > before && hook && injected) found.by_hook += k.halvings - before;
        if (k.halvings > before && !hook && named) found.by_cell += k.halvings - before;
        if (!a.ok()) break;
      }
    }
  };
  for (int order : {1, 2}) {
    for (Case c : {CapCase(order, false), PairCase(order)})
      for (int times : {1, 2}) {
        c.steps = 3;
        Case reference = c, shared = c;
        const bool asked = crew.root();
        reference.arms.front().opt.stage_fault = [times](int attempt, double) { return attempt < times; };
        shared.arms.front().opt.stage_fault = [times, asked](int attempt, double) { return asked && attempt < times; };
        shared.name += ", the hook rejects " + std::to_string(times);
        follow(reference, shared, true);
      }
    for (const Case& c : {CapCase(order, false, 0.49), RoughSlabCase(order)}) follow(c, c, false);
  }
  return found;
}

struct Planting {
  std::uint64_t trials = 0;       // failures planted in two pieces at once
  std::uint64_t higher_first = 0; // of those, the failure that comes first in one piece lies in the piece with the higher number
  std::uint64_t two_loops = 0;    // of those, an inflow state in one piece and a boundary voltage in another
  std::uint64_t exhausted = 0;
};
// `error.identity`.  The calls of the problem are recorded in one piece, in
// their order; two of them, in different pieces of the grid, are made to fail.
// Both are of one kind, or an inflow state and a boundary voltage: these belong
// to two loops of one evaluation, and the pieces agree only after both, so that
// the earlier loop must win whatever the positions are.
inline Planting PlantedFailures(const Crew& crew, const std::function<std::vector<Grid>(const Case&)>& grids, Tally* t) {
  Planting found;
  std::mt19937 rng(4711);  // the same on every process
  const auto piece_of = [](const Case& c, Grid g, const Watched::Call& call) {
    const MeridianMesh& m = c.mesh();
    // An inflow face is on the inner (0) or the outer boundary.
    const int i = call.kind == Watched::inflow ? (call.x1 == 0.0 ? 0 : m.nr() - 1) : CellAt(m.r_face_m(), call.x1);
    return PieceOf(m, g, i, CellAt(m.theta_face_rad(), call.kind == Watched::inflow ? call.x2 * (1.0 + 1e-12) : call.x2));
  };
  struct Plan {
    Case c;
    int kind;        // of the failure that comes first in one piece
    int other_kind;  // of the second one
    bool at_creation;
  };
  // The shock with prescribed states outside supplies boundary voltages on all
  // four sides; the drive of the cap supplies inflow states.
  Case box = ShockCase(2);
  MeridianOptions& o = box.arms.front().opt;
  o.inner = o.outer = o.lower = o.upper = MeridianBoundary::exterior;
  box.name += ", states prescribed outside";
  Case driven = CapCase(2, false);
  driven.arms.front().start_s = 300.0;  // the drive is on
  driven.name += ", from 300 s";
  const std::vector<Plan> plans = {{CapCase(2, false), Watched::state, Watched::state, true},
                                   {RoughSlabCase(1), Watched::state, Watched::state, true},
                                   {driven, Watched::inflow, Watched::inflow, false},
                                   {box, Watched::voltage, Watched::voltage, false},
                                   {driven, Watched::inflow, Watched::voltage, false},
                                   {box, Watched::state, Watched::state, false}};
  for (const Plan& plan : plans) {
    const Case& c = plan.c;
    // The calls in one piece, each at its first occurrence.
    const auto recorder = std::make_shared<Watched>(c.arms.front().problem);
    Case watched = c;
    watched.arms.front().problem = recorder;
    recorder->record = plan.at_creation;
    Solvers one = MakeOne(watched);
    recorder->record = !plan.at_creation;
    if (!plan.at_creation) Need(Advance(&one, c.stop_s), c.name);
    std::vector<Watched::Call> pool;
    std::set<Watched::Call> known;
    for (const Watched::Call& call : recorder->calls)
      if ((call.kind == plan.kind || call.kind == plan.other_kind) && known.insert(call).second) pool.push_back(call);
    Require(pool.size() >= 8, "the problem is asked at several places: " + c.name);
    for (Grid g : grids(c))
      // The states outside the mesh are read in four loops, two of cells and two
      // of edges: more pairs, so that each loop has its share.
      for (int trial = 0; trial < (plan.at_creation || plan.kind != Watched::state ? 8 : 64); ++trial) {
        std::size_t first = 0, second = 0;
        for (int draw = 0; draw < 400; ++draw) {
          std::size_t x = rng() % pool.size(), y = rng() % pool.size();
          if (x > y) std::swap(x, y);
          if (x == y || pool[x].kind != plan.kind || pool[y].kind != plan.other_kind) continue;
          // Without an exit below, the last such pair is taken: on some grids
          // all calls of these kinds lie in one piece.
          first = x;
          second = y;
          const int a = piece_of(c, g, pool[first]), b = piece_of(c, g, pool[second]);
          // In every other trial the piece with the higher number comes first.
          if (g.pieces() == 1 || (a != b && (trial % 2 == 0 || a > b || draw >= 200))) break;
        }
        Require(pool[first].kind == plan.kind && pool[second].kind == plan.other_kind, "two failures of the kinds asked for: " + c.name);
        const int a = piece_of(c, g, pool[first]), b = piece_of(c, g, pool[second]);
        if (a != b) ++found.trials;
        if (a > b) ++found.higher_first;
        if (a != b && plan.kind != plan.other_kind) ++found.two_loops;
        const auto plant = [&](const Case& from) {
          const auto p = std::make_shared<Watched>(from.arms.front().problem);
          p->targets = {pool[first], pool[second]};
          // Not for states outside the mesh: at some of these points the solver
          // uses no value of the state, and a number that is none does no harm.
          p->not_a_number = trial % 4 >= 2 && (plan.at_creation || plan.kind != Watched::state);
          return p;
        };
        const auto pa = plant(c), pb = plant(c);
        Case x = c, y = c;
        x.arms.front().problem = pa;
        y.arms.front().problem = pb;
        const Arm &ax = x.arms.front(), &ay = y.arms.front();
        const Place at{c.name + ", failures of the kinds " + std::to_string(plan.kind) + " and " + std::to_string(plan.other_kind) + ", trial " + std::to_string(trial), g, plan.at_creation ? 0 : 1};
        pa->armed = pb->armed = plan.at_creation;
        auto sa = MeridianSolver::Create(*ax.mesh, ax.problem, ax.opt, ax.start_s);
        auto sb = MeridianSolver::Create(*ay.mesh, ay.problem, ay.opt, ay.start_s, LayoutOf(*ay.mesh, g), crew.group());
        const bool alike = SameOutcome(StatusOf(sa), StatusOf(sb), crew, at, "outcome of the creation", t);
        if (plan.at_creation) {
          Require(!sa.ok(), "the planted failure ends the creation: " + at.Text());
          continue;
        }
        if (!alike || !sa.ok()) continue;
        MeridianSolver &p = sa.value(), &q = sb.value();
        pa->armed = pb->armed = true;
        const Status one_step = p.StepToward(c.stop_s), cut_step = q.StepToward(c.stop_s);
        Require(!one_step.ok(), "the planted failure ends the step: " + at.Text());
        if (!SameOutcome(one_step, cut_step, crew, at, "outcome of the step", t)) continue;
        SameState(p, q, g, crew, at, t);
        SameCounters(p, q, at, t);
        // The state that is left can be stepped on.
        pa->armed = pb->armed = false;
        if (!SameOutcome(p.StepToward(c.stop_s), q.StepToward(c.stop_s), crew, at, "outcome of the step after it", t)) continue;
        SameState(p, q, g, crew, at, t);
        SameCounters(p, q, at, t);
      }
  }
  // A step that no halving saves.
  Case c = CapCase(2, false);
  c.name += ", every attempt rejected";
  c.arms.front().opt.stage_fault = [](int, double) { return true; };
  for (Grid g : grids(c)) {
    Solvers one = MakeOne(c), cut = MakeCut(c, g, crew.group());
    const Place at{c.name, g, 1};
    const Status a = Advance(&one, c.stop_s);
    Require(!a.ok() && a.error().code == Code::exhausted, "the solver gives up");
    ++found.exhausted;
    if (!SameOutcome(a, Advance(&cut, c.stop_s), crew, at, "outcome of the step", t)) continue;
    SameState(one.front(), cut.front(), g, crew, at, t);
    SameCounters(one.front(), cut.front(), at, t);
  }
  return found;
}

// ---------------------------------------------------------------------------
// Restart on another grid (Section 4.4)
// ---------------------------------------------------------------------------
struct RestartCase {
  Case c;
  int written_after = 0;  // steps
};
// The three cases, written halfway, and the cap with a Courant number of 0.49,
// written right after a step with rejected attempts.
inline std::vector<RestartCase> RestartCases() {
  std::vector<RestartCase> out;
  for (int order : {1, 2})
    for (Case c : {TorsionalCase(order), PulseCase(order), CapCase(order, false)}) out.push_back({c, c.steps / 2});
  const Case hard = CapCase(2, false, 0.49);
  Solvers one = MakeOne(hard);
  std::uint64_t before = 0;
  for (int step = 1; step < hard.steps; ++step) {
    Need(Advance(&one, hard.stop_s), hard.name);
    const std::uint64_t now = one.front().counters().halvings;
    if (now > before) {
      out.push_back({hard, step});
      break;
    }
    before = now;
  }
  Require(out.size() == 7, "a step of the cap with the Courant number 0.49 has rejected attempts");
  // A start time that is not zero; slopes reduced and attempts rejected before
  // the record is written.
  Case rough = RoughShellCase(2);
  rough.arms.front().start_s = 0.01;
  rough.stop_s += 0.01;
  rough.name += ", from 0.01 s";
  rough.steps = 4;
  out.push_back({rough, 3});
  return out;
}
// How a record gets from the run that wrote it to the one that continues it.
using Carry = std::function<MeridianRestart(const MeridianRestart&, const Case&, Grid from)>;
// Writes on `from`, continues on `to`, and compares the end with the
// uninterrupted run in one piece.  A null tally is not formed.
inline void Continued(const RestartCase& r, Grid from, Grid to, const Crew& crew, const Carry& carry, Tally* same, Tally* closure) {
  const Case& c = r.c;
  const Arm& arm = c.arms.front();
  Solvers one = MakeOne(c);
  for (int step = 1; step <= r.written_after; ++step) Need(Advance(&one, c.stop_s), c.name);
  MeridianRestart record;
  {
    Solvers first = MakeCut(c, from, crew.group());
    for (int step = 1; step <= r.written_after; ++step) Need(Advance(&first, c.stop_s), c.name);
    record = first.front().Snapshot();
  }
  if (carry) record = carry(record, c, from);
  const Place at{c.name + ", written on " + from.Name() + " after step " + std::to_string(r.written_after), to, c.steps};
  auto restored = MeridianSolver::Restore(*arm.mesh, arm.problem, arm.opt, record, LayoutOf(*arm.mesh, to), crew.group());
  same->Same(restored.ok(), at, "the record is accepted: " + Full(StatusOf(restored)));
  if (!crew.All(restored.ok())) return;
  MeridianSolver& s = restored.value();
  // Right after the restart, and at the end.
  const Place begin{at.name, to, r.written_after};
  SameState(one.front(), s, to, crew, begin, same);
  SameCounters(one.front(), s, begin, same);
  for (int step = r.written_after + 1; step <= c.steps; ++step) Need(Advance(&one, c.stop_s), c.name);
  for (int step = r.written_after + 1; step <= c.steps; ++step)
    if (!SameOutcome(Status::Ok(), s.StepToward(c.stop_s), crew, at, "outcome of a step", same)) return;
  SameState(one.front(), s, to, crew, at, same);
  SameCounters(one.front(), s, at, same);
  // A side counts as that of one piece when it was so before and after.
  std::array<bool, 4> sides = SidesOfOnePiece(from);
  for (std::size_t n = 0; n < 4; ++n) sides[n] = sides[n] && SidesOfOnePiece(to)[n];
  SameBooks(one.front(), s, sides, at, same);
  if (closure) {
    Closure(s, at, closure);
    SideTotals(one.front(), s, at, closure);
  }
}

// ---------------------------------------------------------------------------
// Cuts through the pole, the driver and the shock (Section 4.5)
// ---------------------------------------------------------------------------
inline void PoleCuts(const Crew& crew, const std::vector<Grid>& grids, Tally* fields, Seen* torsional, Seen* rough) {
  Judged j;
  j.fields = fields;
  for (int order : {1, 2}) {
    Walk(TorsionalCase(order), grids, crew, j, torsional);
    Walk(RoughShellCase(order), grids, crew, j, rough);
  }
}
// The end of the drive in columns of the 16: inside a piece, on the middle
// seam, and half a column to either side of it.
inline void DriverCuts(const Crew& crew, Tally* fields, Seen* seen) {
  Judged j;
  j.fields = fields;
  for (int order : {1, 2})
    for (double edge : {10.5, 8.0, 7.5, 8.5}) Walk(CapCase(order, false, 0.35, edge), {{1, 2}, {1, 4}}, crew, j, seen);
}
// A mirror wall on the lower side, and on both.  Behind a cut the lower side of
// a piece is a seam, although the option says that the lower side is a wall.
inline void WallCuts(const Crew& crew, Tally* fields, Seen* seen) {
  Judged j;
  j.fields = fields;
  for (int order : {1, 2})
    for (bool both : {false, true}) Walk(WallCase(order, both), {{1, 2}, {1, 4}, {2, 2}}, crew, j, seen);
}
// Returns the grids on which no step had marked cells on both sides of a seam.
inline std::string ShockCuts(const Crew& crew, Tally* fields, std::uint64_t* both_sides) {
  Judged j;
  j.fields = fields;
  std::string missing;
  const std::vector<std::pair<std::string, std::vector<Grid>>> plan = {{"shock", {{2, 1}, {1, 2}, {2, 2}}}, {"cap", {{4, 1}, {1, 3}, {1, 4}}}};
  for (const auto& p : plan) {
    std::vector<std::uint64_t> met(p.second.size(), 0);
    for (int order : {1, 2}) {
      const Case c = p.first == "shock" ? ShockCase(order) : CapCase(order, false);
      Walk(c, p.second, crew, j, nullptr);
      Solvers one = MakeOne(c);
      const int nr = c.mesh().nr(), nt = c.mesh().ntheta();
      for (int step = 1; step <= c.steps; ++step) {
        Need(Advance(&one, c.stop_s), c.name);
        const auto sample = Take(one.front().SampleOperator(), "operator");
        const auto marked = [&](int i, int k) { return sample.shock_cell[static_cast<std::size_t>(i * nt + k)] != 0; };
        for (std::size_t n = 0; n < p.second.size(); ++n) {
          const Grid g = p.second[n];
          for (int a = 1; a < g.r; ++a)
            for (int k = 0; k < nt; ++k) met[n] += marked(a * nr / g.r - 1, k) && marked(a * nr / g.r, k);
          for (int b = 1; b < g.t; ++b)
            for (int i = 0; i < nr; ++i) met[n] += marked(i, b * nt / g.t - 1) && marked(i, b * nt / g.t);
        }
      }
    }
    for (std::size_t n = 0; n < met.size(); ++n) {
      *both_sides += met[n];
      if (met[n] == 0) missing += "no marked cells on both sides of a seam for " + p.first + " on " + p.second[n].Name() + "; ";
    }
  }
  return missing;
}

// ---------------------------------------------------------------------------
// Writing rows
// ---------------------------------------------------------------------------
// `rows` is null on a process that does not write (all but the root).
struct Writer {
  Rows* rows = nullptr;
  const Crew* crew = nullptr;
  std::string oracle = "the solver in one piece, in the same program";

  // Section 2, rules 3 and 5: the number of differences, gate 0.  `missing`:
  // what the case should have done and did not.
  void Zero(const std::string& name, Tally t, double elapsed, const std::string& missing, Extra extra = {}) const {
    crew->Merge(&t);
    if (!rows) return;
    if (!Usable(name, t, missing)) return;
    extra.insert(extra.begin(), {"compared", static_cast<double>(t.compared)});
    rows->Judge(name, t.differ == 0, static_cast<double>(t.differ), 0.0, "==", "values that differ", oracle,
                t.differ == 0 ? std::to_string(t.compared) + " values compared, all equal" : "first difference: " + t.first, t.first, elapsed, extra);
  }
  // A value with a limit.
  void AtMost(const std::string& name, Tally t, double limit, const std::string& unit, double elapsed, const std::string& missing,
              Extra extra = {}) const {
    crew->Merge(&t);
    if (!rows) return;
    if (!Usable(name, t, missing)) return;
    extra.insert(extra.begin(), {"compared", static_cast<double>(t.compared)});
    rows->Judge(name, t.largest <= limit, t.largest, limit, "<=", unit, "identities of section 11 of the frozen proposal, formed by the test",
                "largest of " + std::to_string(t.compared) + " values", t.where, elapsed, extra);
  }
  void Measured(const std::string& name, Tally t, const std::string& unit, const std::string& reason, double elapsed) const {
    crew->Merge(&t);
    if (rows) rows->Diagnostic(name, t.largest, unit, reason + (t.where.empty() ? "" : "; largest at " + t.where), elapsed);
  }

 private:
  bool Usable(const std::string& name, const Tally& t, const std::string& missing) const {
    if (t.compared == 0) rows->Error(name, "nothing was compared");
    else if (!missing.empty()) rows->Error(name, "the case did not exercise what it is named for: " + missing);
    return t.compared > 0 && missing.empty();
  }
};

}  // namespace AMPS::MHD::TestSupport::Parallel
