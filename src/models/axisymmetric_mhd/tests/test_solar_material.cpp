// tests/test_solar_material.cpp
//
// Stage B, group `solar`: the material rows of DECISIONS.md item 30 (proposal
// section 11, "piston and material").
//   material.tracer.speed     a tagged block carried through the quiet wind:
//       both half-value crossings of the tag fraction against exact
//       translation at u0;
//   material.tracer.bounds    its fractions stay in [0, 1] at every accepted
//       step;
//   material.tracer.mass      its tagged mass is conserved (ledger of the tag);
//   material.contact.position a 2:1 density contact at uniform pressure,
//       velocity and field on the Cartesian slab, moved along +x, -x, +y and
//       -y: the half-value crossings of the density against exact translation,
//       and pressure and velocity left undisturbed.
//
// Fixtures: item 30 (the block has fraction 1 between 5 and 8 solar radii, on
// 512x128, for 10,800 s) and item 31, reading r.  Oracles: exact translation
// (closed form).  Production code under test: MeridianSolver with tags; the
// wind of the pack amps_mhd/problems/solar.hpp for the block, a fixture
// problem with uniform data for the slab.  Units SI; deterministic, one
// thread.
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

using Clock = std::chrono::steady_clock;
const double kRs = Solar::kSolarRadius_m;

// Gates of item 30.
const double kCrossingGate = 0.01;     // of the distance travelled
const double kFractionGate = 1e-13;    // allowance of item 21
const double kTagMassGate = 1e-10;     // of the summed absolute operands
const double kContactGate = 1.0;       // cells
const double kUndisturbedGate = 1e-10; // of the scales

// ---------------------------------------------------------------------------
// The tagged block in the quiet wind
// ---------------------------------------------------------------------------
// Radius at which the values f (one per radial cell, at the cell centroids)
// cross one half between the cells k and k + 1, by linear interpolation.
double CrossingBetween(const MeridianMesh& mesh, const std::vector<double>& f, int k) {
  const double r0 = mesh.centroid_r_m(k), r1 = mesh.centroid_r_m(k + 1);
  return r0 + (0.5 - f[k]) / (f[k + 1] - f[k]) * (r1 - r0);
}

void TracerRows(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const double inner = 5.0 * kRs, outer = 8.0 * kRs, final_s = 10800.0;
  const MeridianMesh mesh = SolarMesh(512, 128);
  auto p = std::make_shared<Decorated>(Take(Solar::MakeWind(Solar::WindSetup{}), "wind"));
  p->name_suffix = "+tagged-block(5,8)";
  p->state = [=](const MeridianPoint& at, MeridianState* st) { st->fraction[0] = (at.x1 >= inner && at.x1 <= outer) ? 1.0 : 0.0; };
  p->breakpoints = {inner, outer};  // the two faces of the block: the initial quadrature is split there
  MeridianOptions o = SolarOptions(w, true);
  o.tags = 1;
  MeridianSolver s = Take(MeridianSolver::Create(mesh, p, o, 0.0), "create");
  const int nr = mesh.nr(), nt = mesh.ntheta();

  CompensatedSum initial_tagged;
  for (std::size_t c = 0; c < mesh.cells(); ++c) initial_tagged.Add(s.solution().tag_mass[0][c]);
  // Exact tagged mass of the block: the wind's mass between the two radii.
  const double exact_tagged = w.rho0_kg_m3 * w.r0_m * w.r0_m * (outer - inner) * 2.0 * kPi * (1.0 - std::cos(mesh.theta_face_rad().back()));

  // Fractions after every accepted step.
  double lowest = std::numeric_limits<double>::infinity(), highest = -lowest;
  std::string where_low, where_high;
  const auto scan = [&] {
    const MeridianSolution& u = s.solution();
    for (std::size_t c = 0; c < mesh.cells(); ++c) {
      const double f = u.tag_mass[0][c] / u.mass[c];
      if (!(f >= lowest)) {
        lowest = f;
        where_low = "cell index " + std::to_string(c) + ", generation " + std::to_string(u.generation);
      }
      if (!(f <= highest)) {
        highest = f;
        where_high = "cell index " + std::to_string(c) + ", generation " + std::to_string(u.generation);
      }
    }
  };
  scan();
  while (s.solution().time_s < final_s) {
    Need(s.StepToward(final_s), "step");
    scan();
  }

  // ---- the two half-value crossings in every column -------------------------
  const MeridianPrimitives prim = Take(s.Primitives(), "primitives");
  const double distance = w.u0_m_s * final_s;
  Worst crossing;
  long columns_without_two = 0;
  double trailing_sum = 0.0, leading_sum = 0.0;
  std::vector<double> f(nr);
  for (int j = 0; j < nt; ++j) {
    for (int i = 0; i < nr; ++i) f[i] = prim.fraction[0][mesh.cell(i, j)];
    int rising = 0, falling = 0;
    double r_rise = 0.0, r_fall = 0.0;
    for (int i = 0; i + 1 < nr; ++i) {
      if (f[i] < 0.5 && f[i + 1] >= 0.5) {
        ++rising;
        r_rise = CrossingBetween(mesh, f, i);
      }
      if (f[i] >= 0.5 && f[i + 1] < 0.5) {
        ++falling;
        r_fall = CrossingBetween(mesh, f, i);
      }
    }
    if (rising != 1 || falling != 1) {
      ++columns_without_two;
      continue;
    }
    crossing.Add(std::fabs(r_rise - (inner + distance)) / distance, [&] { return "trailing face, column " + std::to_string(j); });
    crossing.Add(std::fabs(r_fall - (outer + distance)) / distance, [&] { return "leading face, column " + std::to_string(j); });
    trailing_sum += r_rise;
    leading_sum += r_fall;
  }
  const double elapsed = Since(t0);
  const std::string fixture = "quiet wind with subtraction, 512x128, tag fraction 1 between 5 and 8 solar radii at the start, 10,800 s";
  rows.Judge("material.tracer.speed", columns_without_two == 0 && crossing.value <= kCrossingGate, crossing.value, kCrossingGate, "<=",
             "of the distance travelled", "exact translation at u0: the faces of the block at 5 and 8 solar radii plus u0 t",
             fixture + "; the radius at which the fraction crosses one half, by linear interpolation between cell centroids, both faces, "
                       "every column; columns with exactly one crossing of each kind: " +
                 (columns_without_two == 0 ? "all" : "not all"),
             crossing.where, elapsed,
             {{"distance_travelled_solar_radii", distance / kRs},
              {"mean_trailing_crossing_solar_radii", trailing_sum / (nt - columns_without_two) / kRs},
              {"exact_trailing_solar_radii", (inner + distance) / kRs},
              {"mean_leading_crossing_solar_radii", leading_sum / (nt - columns_without_two) / kRs},
              {"exact_leading_solar_radii", (outer + distance) / kRs},
              {"columns_without_two_crossings", static_cast<double>(columns_without_two)},
              {"steps", static_cast<double>(s.counters().steps)}});

  const double excess = std::fmax(highest - 1.0, -lowest);
  rows.Judge("material.tracer.bounds", excess <= kFractionGate, excess, kFractionGate, "<=", "fraction outside [0, 1]",
             "a mass fraction lies in [0, 1]",
             fixture + "; the fraction of every cell after every accepted step; rejected attempts: " + std::to_string(s.counters().halvings) +
                 ", cells with reduced slopes: " + std::to_string(s.counters().slope_reductions),
             highest - 1.0 >= -lowest ? where_high : where_low, elapsed,
             {{"lowest_fraction", lowest},
              {"highest_fraction_minus_one", highest - 1.0},
              {"rejected_attempts", static_cast<double>(s.counters().halvings)},
              {"slope_reductions", static_cast<double>(s.counters().slope_reductions)},
              {"face_fallbacks", static_cast<double>(s.counters().face_fallbacks)}});

  const MeridianLedgerLine line = s.Ledger().tag[0];
  CompensatedSum final_tagged;
  for (std::size_t c = 0; c < mesh.cells(); ++c) final_tagged.Add(s.solution().tag_mass[0][c]);
  const double closure = Closure(line);
  rows.Judge("material.tracer.mass", closure <= kTagMassGate, closure, kTagMassGate, "<=", "of the summed absolute operands (definition 11)",
             "identity: the tagged mass changes only by what crosses the boundaries",
             fixture + "; residual of the tag's ledger over its scale; the block does not reach a boundary, so the total itself must not change",
             "", elapsed,
             {{"initial_kg", initial_tagged.Value()},
              {"final_kg", final_tagged.Value()},
              {"relative_change_of_the_total", (final_tagged.Value() - initial_tagged.Value()) / initial_tagged.Value()},
              {"initial_against_closed_form", (initial_tagged.Value() - exact_tagged) / exact_tagged},
              {"ledger_boundary_kg", line.boundary},
              {"ledger_source_kg", line.source},
              {"ledger_scale_kg", line.scale}});
}

// ---------------------------------------------------------------------------
// The density contact on the Cartesian slab
// ---------------------------------------------------------------------------
// Uniform pressure, velocity and field; the density is 2 rho0 in a band
// across the direction of motion and rho0 elsewhere.  The band's faces lie on
// cell faces at the start.  Periodic in both directions.
struct SlabCase {
  bool along_x;
  double sign;
  const char* name;
};
const int kAlong = 128, kAcross = 8;  // cells along and across the motion
const int kBandFirst = 32, kBandEnd = 64;
const double kCell_m = 1.0e8;
const double kTravelCells = 40.37;

class SlabContact final : public MeridianProblem {
 public:
  SlabContact(const SlabCase& c, const Solar::WindParameters& w) : c_(c), w_(w) {}
  std::string Name() const override { return std::string("fixture/slab-contact(") + c_.name + ")"; }
  bool InitialDataContainJump() const override { return true; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const double x = c_.along_x ? at.x1 : at.x2;
    MeridianState s;
    s.rho = (x >= kBandFirst * kCell_m && x < kBandEnd * kCell_m) ? 2.0 * w_.rho0_kg_m3 : w_.rho0_kg_m3;
    s.p = w_.p0_Pa();
    s.v = c_.along_x ? Vec3{c_.sign * w_.u0_m_s, 0.0, 0.0} : Vec3{0.0, c_.sign * w_.u0_m_s, 0.0};
    s.B = Vec3{Bx(), By(), 0.0};
    return s;
  }
  // Flux function of the uniform in-plane field: A = B_x y - B_y x.
  Result<double> PsiWb(const MeridianPoint& at) const override { return Bx() * at.x2 - By() * at.x1; }
  // The band's faces: on the slab the first coordinate is x, so they are
  // breakpoints only when the motion is along x; along y they lie on cell
  // faces and need none.
  std::vector<double> RadialBreakpoints() const override {
    if (!c_.along_x) return {};
    return {kBandFirst * kCell_m, kBandEnd * kCell_m};
  }
  double Bx() const { return 0.6 * w_.B0_T(); }
  double By() const { return 0.8 * w_.B0_T(); }

 private:
  SlabCase c_;
  Solar::WindParameters w_;
};

void ContactRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const SlabCase cases[4] = {{true, 1.0, "+x"}, {true, -1.0, "-x"}, {false, 1.0, "+y"}, {false, -1.0, "-y"}};
  Worst position, disturbed;
  bool two_crossings = true;
  Extra extra;
  for (const SlabCase& c : cases) {
    const int nx = c.along_x ? kAlong : kAcross, ny = c.along_x ? kAcross : kAlong;
    const MeridianMesh mesh = Take(MeridianMesh::CreateCartesian(0.0, nx * kCell_m, nx, 0.0, ny * kCell_m, ny), "slab");
    MeridianOptions o;
    o.face.gamma = w.gamma;
    o.face.mu0 = w.mu0;
    o.inner = o.outer = o.lower = o.upper = MeridianBoundary::periodic;
    const auto problem = std::make_shared<SlabContact>(c, w);
    MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, o, 0.0), std::string("create ") + c.name);
    const double final_s = kTravelCells * kCell_m / w.u0_m_s;
    Need(s.AdvanceTo(final_s), std::string("advance ") + c.name);
    const MeridianPrimitives prim = Take(s.Primitives(), "primitives");
    const double length = kAlong * kCell_m, shift = c.sign * kTravelCells * kCell_m;
    const auto wrap = [&](double x) { return x - length * std::floor(x / length); };
    // Exact positions of the two faces of the band: where the density rises
    // (its first face) and where it falls (its end), seen along +coordinate.
    const double exact_rise = wrap(kBandFirst * kCell_m + shift), exact_fall = wrap(kBandEnd * kCell_m + shift);
    const double half = 1.5 * w.rho0_kg_m3;
    Worst here;
    for (int line = 0; line < kAcross; ++line) {
      const auto rho = [&](int k) {
        const int m = ((k % kAlong) + kAlong) % kAlong;
        return prim.rho[c.along_x ? mesh.cell(m, line) : mesh.cell(line, m)];
      };
      int rising = 0, falling = 0;
      double x_rise = 0.0, x_fall = 0.0;
      for (int k = 0; k < kAlong; ++k) {
        const double a = rho(k), b = rho(k + 1);
        const double x = (k + 0.5) * kCell_m + (half - a) / (b - a) * kCell_m;  // between the centres of k and k + 1
        if (a < half && b >= half) {
          ++rising;
          x_rise = wrap(x);
        }
        if (a >= half && b < half) {
          ++falling;
          x_fall = wrap(x);
        }
      }
      if (rising != 1 || falling != 1) {
        two_crossings = false;
        continue;
      }
      const auto apart = [&](double a, double b) {
        const double d = std::fabs(a - b);
        return std::fmin(d, length - d);  // distance on the periodic line
      };
      here.Add(apart(x_rise, exact_rise) / kCell_m, [&] { return std::string(c.name) + ", rising face, line " + std::to_string(line); });
      here.Add(apart(x_fall, exact_fall) / kCell_m, [&] { return std::string(c.name) + ", falling face, line " + std::to_string(line); });
    }
    position.Merge(here);
    // Pressure, velocity and field against their uniform values.
    Worst d;
    const double p0 = w.p0_Pa(), v0 = w.u0_m_s, b0 = w.B0_T();
    for (std::size_t cell = 0; cell < mesh.cells(); ++cell) {
      const double va = c.along_x ? prim.v_r[cell] : prim.v_theta[cell], vt = c.along_x ? prim.v_theta[cell] : prim.v_r[cell];
      d.Add(std::fabs(prim.p[cell] - p0) / p0, [&] { return std::string(c.name) + ", pressure, cell index " + std::to_string(cell); });
      d.Add(std::fabs(va - c.sign * v0) / v0, [&] { return std::string(c.name) + ", velocity along, cell index " + std::to_string(cell); });
      d.Add(std::fabs(vt) / v0, [&] { return std::string(c.name) + ", velocity across, cell index " + std::to_string(cell); });
    }
    double field = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells(); ++cell)
      field = std::fmax(field, std::hypot(prim.B_r[cell] - problem->Bx(), prim.B_theta[cell] - problem->By()) / b0);
    disturbed.Merge(d);
    const std::string tag = c.name;
    extra.push_back({"position_cells_" + tag, here.value});
    extra.push_back({"pressure_and_velocity_" + tag, d.value});
    extra.push_back({"field_" + tag, field});
    extra.push_back({"steps_" + tag, static_cast<double>(s.counters().steps)});
    extra.push_back({"face_fallbacks_" + tag, static_cast<double>(s.counters().face_fallbacks)});
  }
  extra.push_back({"pressure_and_velocity_worst", disturbed.value});
  rows.Judge("material.contact.position", two_crossings && position.value <= kContactGate && disturbed.value <= kUndisturbedGate, position.value,
             kContactGate, "<=", "cells", "exact translation of the contact with the uniform flow",
             std::string("2:1 density band at uniform pressure, velocity and oblique field on a periodic slab, ") + std::to_string(kAlong) + " by " +
                 std::to_string(kAcross) + " cells, moved by " + std::to_string(kTravelCells) +
                 " cells along +x, -x, +y and -y: half-value crossing of the density at both faces of the band; exactly one crossing of each "
                 "kind on every line: " +
                 (two_crossings ? "yes" : "no") + "; pressure and velocity undisturbed to 1e-10 of their scales: " +
                 (disturbed.value <= kUndisturbedGate ? "yes" : "no") + " (" + disturbed.where + ")",
             position.where, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "material"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("tracer"))
    RunFamily(rows, {"material.tracer.speed", "material.tracer.bounds", "material.tracer.mass"}, [&] { TracerRows(rows); });
  if (want("contact")) RunFamily(rows, {"material.contact.position"}, [&] { ContactRow(rows); });
  return rows.not_pass ? 1 : 0;
}
