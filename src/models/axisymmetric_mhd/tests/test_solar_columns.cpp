// tests/test_solar_columns.cpp
//
// Stage B, group `solar`: the matched radial columns of proposal section 2
// (rows of DECISIONS.md item 30 that need no external reference).
//   columns.suppression            column mode carries nothing across conical
//       faces and no transverse component, at every accepted step; its
//       radial curvature source is the one of the full operator;
//   columns.lockstep               the full and the column arm advance with
//       the common smallest step and both retry when either rejects;
//   columns.uniform_null.smooth    under the uniform drive the full run and
//       the columns agree while the flow is smooth (the null of section 2);
//   columns.fault.polar_source_kept  fault control of that null.
// The row columns.uniform_null.shock belongs to the cap campaign.
//
// Fixtures: DECISIONS.md item 30 (definitions 1, 2, 12) and item 31, readings
// k and n.  Production code under test: MeridianSolver (transport = columns,
// StepLockstep) with the pack amps_mhd/problems/solar.hpp.  Units SI;
// deterministic, one thread.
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
const double kCurvatureGate = 1e-12;
const double kNullGate = 1e-10;

std::shared_ptr<const MeridianProblem> Wind(Solar::Drive drive, bool pulse = false) {
  Solar::WindSetup s;
  s.driver.drive = drive;
  if (pulse) {
    s.pulse.epsilon = 1e-3;
    s.pulse.centre_m = 10.0 * kRs;
    s.pulse.half_width_m = 5.0 * kRs;
  }
  return Take(Solar::MakeWind(s), "wind");
}

MeridianOptions Options(bool subtract, MeridianTransport transport, bool tagged) {
  const Solar::WindParameters w;
  MeridianOptions o = SolarOptions(w, subtract);
  o.transport = transport;
  o.tags = tagged ? 1 : 0;
  return o;
}

std::uint64_t CountNonzero(const std::vector<double>& v) {
  std::uint64_t n = 0;
  for (double x : v)
    if (x != 0.0) ++n;
  return n;
}

// ---------------------------------------------------------------------------
// columns.suppression
// ---------------------------------------------------------------------------
void SuppressionRow(Rows& rows) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(256, 64);
  // (a) The localized drive in column mode: nothing crosses a conical face.
  std::uint64_t nonzero = 0, steps = 0;
  bool radial_flux_kept = true;
  {
    MeridianSolver s = Take(MeridianSolver::Create(mesh, Wind(Solar::Drive::localized), Options(true, MeridianTransport::columns, true), 0.0),
                            "create columns");
    const std::vector<double> flux_r0 = s.solution().fluxes.flux_r;
    while (s.solution().time_s < 1800.0) {
      Need(s.StepToward(1800.0), "step");
      const MeridianSolution& u = s.solution();
      nonzero += CountNonzero(u.ptheta) + CountNonzero(u.lz) + CountNonzero(u.fluxes.flux_theta) + CountNonzero(u.fluxes.flux_phi);
      const MeridianPrimitives p = Take(s.Primitives(), "primitives");
      nonzero += CountNonzero(p.v_theta) + CountNonzero(p.omega) + CountNonzero(p.B_theta) + CountNonzero(p.beta);
      const auto op = Take(s.SampleOperator(), "operator");
      for (int q = 0; q < 5; ++q) nonzero += CountNonzero(op.conical_flux[q]);
      nonzero += CountNonzero(op.conical_induction_phi) + CountNonzero(op.conical_effective_mass) + CountNonzero(op.conical_tag_flux[0]);
      nonzero += CountNonzero(op.emf_V) + CountNonzero(op.dptheta) + CountNonzero(op.dlz) + CountNonzero(op.dflux_phi);
      if (!SameBits(u.fluxes.flux_r, flux_r0)) radial_flux_kept = false;
      ++steps;
    }
  }
  // (b) The radial curvature source: on data that do not depend on theta the
  // radial momentum rate of the column operator equals the one of the full
  // operator, to rounding of the pressure force on the cell's inner face.
  Worst curvature;
  {
    const MeridianSolver full = Take(MeridianSolver::Create(mesh, Wind(Solar::Drive::none, true), Options(false, MeridianTransport::full, false), 0.0),
                                     "create full");
    const MeridianSolver cols = Take(
        MeridianSolver::Create(mesh, Wind(Solar::Drive::none, true), Options(false, MeridianTransport::columns, false), 0.0), "create columns");
    const auto a = Take(full.SampleOperator(), "operator of the full run");
    const auto b = Take(cols.SampleOperator(), "operator of the columns");
    const MeridianPrimitives p = Take(full.Primitives(), "primitives");
    for (int i = 0; i < mesh.nr(); ++i)
      for (int j = 0; j < mesh.ntheta(); ++j) {
        const std::size_t c = mesh.cell(i, j);
        curvature.Add(std::fabs(a.dpr[c] - b.dpr[c]) / (p.p[c] * mesh.area_r_m2(i, j)),
                      [&] { return "cell (" + std::to_string(i) + ", " + std::to_string(j) + ")"; });
      }
  }
  const bool ok = nonzero == 0 && radial_flux_kept && curvature.value <= kCurvatureGate;
  rows.Judge("columns.suppression", ok, curvature.value, kCurvatureGate, "<=", "of the pressure force on the cell's inner face",
             "exact zeros of column mode; the radial momentum rate of the full operator on data that do not depend on theta",
             std::string("localized drive in column mode with subtraction, 256x64, 1,800 s, every accepted step: conical-face fluxes, "
                         "voltages, transverse velocity and field and the polar momentum exactly zero: ") +
                 (nonzero == 0 ? "yes" : "no") + "; radial magnetic flux unchanged bit for bit: " + (radial_flux_kept ? "yes" : "no") +
                 "; the measure is the radial curvature source against the full operator on the pulsed wind",
             curvature.where, Since(t0),
             {{"nonzero_entries", static_cast<double>(nonzero)}, {"accepted_steps", static_cast<double>(steps)}});
}

// ---------------------------------------------------------------------------
// columns.lockstep
// ---------------------------------------------------------------------------
void LockstepRow(Rows& rows) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(256, 64);
  MeridianOptions of = Options(true, MeridianTransport::full, true), oc = Options(true, MeridianTransport::columns, true);
  // One attempt of the column arm is rejected by the test hook, once the run
  // has passed 300 s.
  auto armed = std::make_shared<bool>(false);
  auto forced = std::make_shared<int>(0);
  oc.stage_fault = [armed, forced](int attempt, double) {
    if (*armed && attempt == 0 && *forced == 0) {
      ++*forced;
      return true;
    }
    return false;
  };
  const auto problem = Wind(Solar::Drive::localized);
  MeridianSolver full = Take(MeridianSolver::Create(mesh, problem, of, 0.0), "create full");
  MeridianSolver cols = Take(MeridianSolver::Create(mesh, problem, oc, 0.0), "create columns");
  std::uint64_t steps = 0, clock_mismatch = 0, step_mismatch = 0, bound_exceeded = 0, rejection_mismatch = 0, not_smallest = 0;
  bool halved_seen = false;
  while (full.solution().time_s < 600.0) {
    if (full.solution().time_s >= 300.0) *armed = true;
    // Each arm's own bound for the next step, from its own operator.
    const double bf = Take(full.SampleOperator(), "operator of the full run").dt_cfl_s;
    const double bc = Take(cols.SampleOperator(), "operator of the columns").dt_cfl_s;
    const double smallest = std::fmin(bf, bc);
    const std::uint64_t hf = full.counters().halvings, hc = cols.counters().halvings;
    Need(MeridianSolver::StepLockstep({&full, &cols}, 600.0), "lockstep");
    ++steps;
    if (full.solution().time_s != cols.solution().time_s || full.solution().generation != cols.solution().generation) ++clock_mismatch;
    const double dt = full.counters().last_dt_s;
    if (dt != cols.counters().last_dt_s) ++step_mismatch;
    if (dt > bf || dt > bc) ++bound_exceeded;
    const std::uint64_t df = full.counters().halvings - hf, dc = cols.counters().halvings - hc;
    if (df != dc) ++rejection_mismatch;
    // Without a rejection and away from the landing time the step is the
    // smaller of the two bounds; after m rejections it is that over 2^m.
    const bool landing = full.solution().time_s == 600.0;
    if (!landing && dt != std::ldexp(smallest, -static_cast<int>(df))) ++not_smallest;
    if (df > 0) halved_seen = true;
  }
  const bool forced_once = *forced == 1 && halved_seen;
  const std::uint64_t failed = clock_mismatch + step_mismatch + bound_exceeded + rejection_mismatch + not_smallest + (forced_once ? 0 : 1) +
                               (full.counters().halvings == cols.counters().halvings ? 0 : 1);
  rows.Judge("columns.lockstep", failed == 0, static_cast<double>(failed), 0.0, "==", "failed conditions",
             "the rule of section 2: the common smallest step, and both arms retry when either rejects",
             "localized drive, full and columns, with subtraction, 256x64 to 600 s, one attempt of the column arm rejected by the test hook",
             "", Since(t0),
             {{"accepted_steps", static_cast<double>(steps)},
              {"clock_mismatches", static_cast<double>(clock_mismatch)},
              {"step_mismatches", static_cast<double>(step_mismatch)},
              {"steps_above_an_arms_bound", static_cast<double>(bound_exceeded)},
              {"rejection_count_mismatches", static_cast<double>(rejection_mismatch)},
              {"steps_not_the_smallest_bound", static_cast<double>(not_smallest)},
              {"rejections_full", static_cast<double>(full.counters().halvings)},
              {"rejections_columns", static_cast<double>(cols.counters().halvings)},
              {"forced_rejection_seen_by_both", forced_once ? 1.0 : 0.0}});
}

// ---------------------------------------------------------------------------
// columns.uniform_null.smooth, columns.fault.polar_source_kept
// ---------------------------------------------------------------------------
// The uniform drive, full against columns in lockstep, compared at 300 s.
ScaledDifference UniformNull(int nr, int nt, bool subtract, MeridianFault column_fault, std::uint64_t* steps = nullptr) {
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(nr, nt);
  const auto problem = Wind(Solar::Drive::uniform);
  MeridianOptions oc = Options(subtract, MeridianTransport::columns, true);
  oc.fault = column_fault;
  MeridianSolver full = Take(MeridianSolver::Create(mesh, problem, Options(subtract, MeridianTransport::full, true), 0.0), "create full");
  MeridianSolver cols = Take(MeridianSolver::Create(mesh, problem, oc, 0.0), "create columns");
  Need(MeridianSolver::AdvanceLockstep({&full, &cols}, 300.0), "lockstep to 300 s");
  if (steps) *steps = full.counters().steps;
  return Compare(mesh, Take(full.Primitives(), "primitives"), Take(cols.Primitives(), "primitives"),
                 [&](double r) { return Solar::WindAt(w, r); }, w.u0_m_s);
}

void NullRows(Rows& rows) {
  double base = 0.0;
  {
    const auto t0 = Clock::now();
    Worst worst;
    Extra extra;
    const struct {
      int nr, nt;
      bool subtract;
      const char* tag;
    } runs[4] = {{256, 64, true, "256x64_subtracted"}, {512, 128, true, "512x128_subtracted"}, {1024, 256, true, "1024x256_subtracted"},
                 {256, 64, false, "256x64_plain"}};
    for (const auto& r : runs) {
      std::uint64_t steps = 0;
      const ScaledDifference d = UniformNull(r.nr, r.nt, r.subtract, MeridianFault::none, &steps);
      const std::string tag = r.tag;
      for (const Worst* x : {&d.rho, &d.p, &d.v, &d.B}) worst.Add(x->value, [&] { return tag + " " + x->where; });
      extra.push_back({"rho_" + tag, d.rho.value});
      extra.push_back({"p_" + tag, d.p.value});
      extra.push_back({"v_" + tag, d.v.value});
      extra.push_back({"B_" + tag, d.B.value});
      extra.push_back({"steps_" + tag, static_cast<double>(steps)});
      if (tag == "256x64_subtracted") base = d.largest();
    }
    rows.Judge("columns.uniform_null.smooth", worst.value <= kNullGate, worst.value, kNullGate, "<=", "of the scales of definition 2",
               "the null of section 2: under a drive that does not depend on angle the full run equals the columns",
               "uniform drive, full against columns in lockstep, at 300 s: with subtraction on 256x64, 512x128 and 1,024x256, and without "
               "subtraction on 256x64",
               worst.where, Since(t0), extra);
  }
  {
    const auto t0 = Clock::now();
    const ScaledDifference d = UniformNull(256, 64, true, MeridianFault::column_polar_source);
    const double with = d.largest();
    rows.Judge("columns.fault.polar_source_kept", with > kNullGate && base <= kNullGate, with, kNullGate, ">",
               "of the scales of definition 2", "fault control: the null must be violated with the defect and hold without it",
               "the 256x64 run with subtraction of columns.uniform_null.smooth, the polar geometric source kept in the column arm", "",
               Since(t0), {{"without_defect", base}, {"with_defect", with}, {"rho", d.rho.value}, {"p", d.p.value}, {"v", d.v.value}, {"B", d.B.value}});
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "columns"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("suppression")) RunFamily(rows, {"columns.suppression"}, [&] { SuppressionRow(rows); });
  if (want("lockstep")) RunFamily(rows, {"columns.lockstep"}, [&] { LockstepRow(rows); });
  if (want("null")) RunFamily(rows, {"columns.uniform_null.smooth", "columns.fault.polar_source_kept"}, [&] { NullRows(rows); });
  return rows.not_pass ? 1 : 0;
}
