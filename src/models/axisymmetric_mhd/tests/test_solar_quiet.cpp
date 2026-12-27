// tests/test_solar_quiet.cpp
//
// Stage B, group `solar`: the quiet-state rows of DECISIONS.md item 30 that
// need no external reference (design A, phase DP1a).  Every oracle here is an
// exact identity of the scheme:
//   quiet.wind.preserved, quiet.hydrostatic.preserved.zero_field,
//   quiet.hydrostatic.preserved.radial_field
//       a quiet state advanced with subtraction does not change;
//   quiet.ledgers.agree, quiet.ledger.effective_equilibrium_zero
//       the effective and the raw ledger close and give one inventory;
//   quiet.energy.work_form
//       the flux form of the energy update equals the work form, per cell;
//   quiet.restart.reference_rebuilt
//       a restart continues bit for bit and rebuilds the quiet reference;
//   quiet.tag.uniform_fractions, quiet.tag.donor_one_face,
//   quiet.tag.refused_without_reference_flux
//       the shared mass and tag flux;
//   quiet.audit.boundary_entries
//       the boundary audit;
//   quiet.fault.gravity_twice, .mass_correction_twice,
//   .donor_by_numerical_flux, .face_omitted
//       fault controls: the named invariant fails with the defect and holds
//       in the same run without it (definition 12).
// The rows quiet.pulse.injected_energy and quiet.fault.perturbed_reference
// need the references R4 and R1 and live in tests/test_solar_pulse.cpp.
//
// Fixtures: DECISIONS.md item 30 (definitions 1, 2, 4, 5, 11, 12) and item
// 31, readings i, k, l, m and o.  Production code under test: MeridianSolver
// with the pack amps_mhd/problems/solar.hpp; the adapter Decorated
// (support/solar_fixtures.hpp) only changes stated parts of the data.
//
// Units SI.  Stochastic controls: none (deterministic, one thread).
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_restart.hpp"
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
const double kStop = 10800.0;  // s (item 30)

// Gates of item 30 (none is a choice of this file).
const double kPreservedGate = 1e-10;
const double kLedgerGate = 1e-12;
const double kWorkFormGate = 1e-12;
const double kTagGate = 1e-13;
const double kDonorGate = 1e-14;
const double kAuditGate = 1e-12;

Solar::PulseParameters WindPulse() {
  Solar::PulseParameters p;  // definition 4
  p.epsilon = 1e-3;
  p.centre_m = 10.0 * kRs;
  p.half_width_m = 5.0 * kRs;
  return p;
}

std::shared_ptr<const MeridianProblem> Wind(bool pulse, Solar::Drive drive = Solar::Drive::none) {
  Solar::WindSetup s;
  if (pulse) s.pulse = WindPulse();
  s.driver.drive = drive;
  return Take(Solar::MakeWind(s), "wind");
}

MeridianSolver Make(const MeridianMesh& mesh, const std::shared_ptr<const MeridianProblem>& problem, const MeridianOptions& o) {
  return Take(MeridianSolver::Create(mesh, problem, o, 0.0), "create solver");
}

const char* const kLineNames[6] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
const MeridianLedgerLine& Line(const MeridianLedger& l, int q) {
  switch (q) {
    case 0: return l.mass;
    case 1: return l.pr;
    case 2: return l.ptheta;
    case 3: return l.lz;
    case 4: return l.etot;
    case 5: return l.flux_phi;
    default: return l.tag[q - 6];
  }
}

// ---------------------------------------------------------------------------
// Preservation of a quiet state
// ---------------------------------------------------------------------------
struct Preserved {
  ScaledDifference diff;
  bool bits = false, values = false;
  std::uint64_t steps = 0;
};
Preserved RunPreserved(const MeridianMesh& mesh, const std::shared_ptr<const MeridianProblem>& problem, const MeridianOptions& o,
                       const std::function<Solar::RadialProfile(double)>& quiet_at, double speed_scale) {
  MeridianSolver s = Make(mesh, problem, o);
  const MeridianSolution start = s.solution();
  const MeridianPrimitives p0 = Take(s.Primitives(), "primitives");
  Need(s.AdvanceTo(kStop), "advance");
  Preserved out;
  out.diff = Compare(mesh, Take(s.Primitives(), "primitives"), p0, quiet_at, speed_scale);
  out.bits = SameSolution(s.solution(), start, true);
  out.values = SameSolution(s.solution(), start, false);
  out.steps = s.counters().steps;
  return out;
}

void PreservedRows(Rows& rows) {
  const Solar::WindParameters w;
  const int sizes[2][2] = {{256, 64}, {512, 128}};
  {
    const auto t0 = Clock::now();
    Worst worst;
    Extra extra;
    bool bits = true, values = true;
    for (const auto& n : sizes) {
      const MeridianMesh mesh = SolarMesh(n[0], n[1]);
      const Preserved r = RunPreserved(mesh, Wind(false), SolarOptions(w, true), [&](double rr) { return Solar::WindAt(w, rr); }, w.u0_m_s);
      const std::string tag = std::to_string(n[0]) + "x" + std::to_string(n[1]);
      for (const Worst* x : {&r.diff.rho, &r.diff.p, &r.diff.v, &r.diff.B}) worst.Add(x->value, [&] { return tag + " " + x->where; });
      extra.push_back({"rho_" + tag, r.diff.rho.value});
      extra.push_back({"p_" + tag, r.diff.p.value});
      extra.push_back({"v_" + tag, r.diff.v.value});
      extra.push_back({"B_" + tag, r.diff.B.value});
      extra.push_back({"steps_" + tag, static_cast<double>(r.steps)});
      extra.push_back({"unchanged_bit_for_bit_" + tag, r.bits ? 1.0 : 0.0});
      extra.push_back({"unchanged_as_numbers_" + tag, r.values ? 1.0 : 0.0});
      bits = bits && r.bits;
      values = values && r.values;
    }
    rows.Judge("quiet.wind.preserved", worst.value <= kPreservedGate, worst.value, kPreservedGate, "<=", "of the scales of definition 2",
               "exact stationary state (the start state itself)",
               std::string("wind with subtraction, 10,800 s, 256x64 and 512x128; unchanged as numbers: ") + (values ? "yes" : "no") +
                   "; bit for bit including the sign of zeros: " + (bits ? "yes" : "no"),
               worst.where, Since(t0), extra);
  }
  for (int field = 0; field < 2; ++field) {
    const auto t0 = Clock::now();
    const std::string name = field ? "quiet.hydrostatic.preserved.radial_field" : "quiet.hydrostatic.preserved.zero_field";
    Worst worst;
    Extra extra;
    bool bits = true, values = true;
    for (const auto& n : sizes) {
      const MeridianMesh mesh = SolarMesh(n[0], n[1]);
      Solar::HydrostaticSetup h;
      h.radial_field = field == 1;
      const Preserved r = RunPreserved(mesh, Take(Solar::MakeHydrostatic(h), "static control"), StaticOptions(w, true),
                                       [&](double rr) { return Solar::HydrostaticAt(w, rr, field == 1); }, w.sound0_m_s());
      const std::string tag = std::to_string(n[0]) + "x" + std::to_string(n[1]);
      for (const Worst* x : {&r.diff.rho, &r.diff.p, &r.diff.v, &r.diff.B}) worst.Add(x->value, [&] { return tag + " " + x->where; });
      extra.push_back({"rho_" + tag, r.diff.rho.value});
      extra.push_back({"p_" + tag, r.diff.p.value});
      extra.push_back({"v_" + tag, r.diff.v.value});
      extra.push_back({"B_" + tag, r.diff.B.value});
      extra.push_back({"steps_" + tag, static_cast<double>(r.steps)});
      extra.push_back({"unchanged_bit_for_bit_" + tag, r.bits ? 1.0 : 0.0});
      extra.push_back({"unchanged_as_numbers_" + tag, r.values ? 1.0 : 0.0});
      bits = bits && r.bits;
      values = values && r.values;
    }
    rows.Judge(name, worst.value <= kPreservedGate, worst.value, kPreservedGate, "<=", "of the scales of definition 2",
               "exact stationary state (the start state itself)",
               std::string("static control with subtraction, 10,800 s, 256x64 and 512x128; unchanged as numbers: ") + (values ? "yes" : "no") +
                   "; bit for bit including the sign of zeros: " + (bits ? "yes" : "no"),
               worst.where, Since(t0), extra);
  }
}

// ---------------------------------------------------------------------------
// Ledgers and the work form of the energy
// ---------------------------------------------------------------------------
// Work form of the last accepted step (amps_mhd/meridian_solver.hpp,
// MeridianStepFluxes), written here from the recorded face fluxes and the
// potential moments, not from the solver's update: for a cell i, with F
// outward,  d(stored - M Phi_i) = -sum F_E - sum (F_m - F_ref)(Phi_f - Phi_i) + heat.
// Returns the largest |difference| over the summed absolute operands.
Worst WorkForm(const MeridianSolver& s, const MeridianSolution& before) {
  const MeridianStepFluxes f = Take(s.LastStepFluxes(), "step fluxes");
  const MeridianMesh& m = s.mesh();
  const MeridianSolution& after = s.solution();
  Require(f.generation == after.generation, "the recorded fluxes belong to the last accepted step");
  Worst worst;
  for (int i = 0; i < m.nr(); ++i) {
    const double pc = s.cell_potential_J_kg(i);
    const double dpl = s.radial_face_potential_J_kg(i) - pc, dph = s.radial_face_potential_J_kg(i + 1) - pc;
    const double dpt = s.conical_face_potential_J_kg(i) - pc;
    for (int j = 0; j < m.ntheta(); ++j) {
      const std::size_t c = m.cell(i, j);
      const std::size_t rm = m.radial_face(i, j), rp = m.radial_face(i + 1, j), tm = m.conical_face(i, j), tp = m.conical_face(i, j + 1);
      const double terms[9] = {f.fluid_energy_r[rm],
                               -f.fluid_energy_r[rp],
                               f.fluid_energy_theta[tm],
                               -f.fluid_energy_theta[tp],
                               (f.mass_r[rm] - f.reference_mass_r[rm]) * dpl,
                               -(f.mass_r[rp] - f.reference_mass_r[rp]) * dph,
                               (f.mass_theta[tm] - f.reference_mass_theta[tm]) * dpt,
                               -(f.mass_theta[tp] - f.reference_mass_theta[tp]) * dpt,
                               f.heating_J[c]};
      const double ea = after.etot[c], ma = after.mass[c] * pc, eb = before.etot[c], mb = before.mass[c] * pc;
      CompensatedSum sum;
      for (double t : terms) sum.Add(t);
      const double change = (ea - ma) - (eb - mb);
      const double scale = std::fabs(ea) + std::fabs(ma) + std::fabs(eb) + std::fabs(mb) + sum.AbsoluteScale();
      worst.Add(std::fabs(change - sum.Value()) / scale,
                [&] { return "cell (" + std::to_string(i) + ", " + std::to_string(j) + ") generation " + std::to_string(after.generation); });
    }
  }
  return worst;
}

struct LedgerMeasure {
  Worst closure;       // |residual| / D of either ledger
  Worst inventory;         // |predicted_eff - predicted_raw| / max(D): the measure of the row (DECISIONS.md item 32)
  Worst inventory_smaller; // the same gap over min(D), the measure of reading m before item 32: reported, not judged
  bool equilibrium_zero = true;
  Extra extra;
};
LedgerMeasure MeasureLedgers(const MeridianSolver& s, int tags) {
  const MeridianLedger eff = s.Ledger(), raw = s.RawLedger();
  LedgerMeasure m;
  for (int q = 0; q < 6 + tags; ++q) {
    const MeridianLedgerLine& a = Line(eff, q);
    const MeridianLedgerLine& b = Line(raw, q);
    const std::string name = q < 6 ? kLineNames[q] : "tag" + std::to_string(q - 6);
    m.closure.Add(Closure(a), [&] { return "effective ledger, " + name; });
    m.closure.Add(Closure(b), [&] { return "raw ledger, " + name; });
    const double pa = a.initial + a.boundary + a.source + a.equilibrium, pb = b.initial + b.boundary + b.source + b.equilibrium;
    const double D = std::fmin(a.scale, b.scale), Dmax = std::fmax(a.scale, b.scale);
    const double gap = std::fabs(pa - pb);
    const auto over = [gap](double d) { return d > 0.0 ? gap / d : (gap == 0.0 ? 0.0 : std::numeric_limits<double>::infinity()); };
    m.inventory.Add(over(Dmax), [&] { return name; });
    m.inventory_smaller.Add(over(D), [&] { return name; });
    m.extra.push_back({"inventory_gap_over_smaller_scale_" + name, over(D)});
    m.extra.push_back({"inventory_gap_over_larger_scale_" + name, over(Dmax)});
    m.extra.push_back({"scale_effective_" + name, a.scale});
    m.extra.push_back({"scale_raw_" + name, b.scale});
    if (a.equilibrium != 0.0) m.equilibrium_zero = false;
    m.extra.push_back({"closure_effective_" + name, Closure(a)});
    m.extra.push_back({"closure_raw_" + name, Closure(b)});
    m.extra.push_back({"raw_correction_" + name, b.equilibrium});
  }
  return m;
}

void LedgerRows(Rows& rows) {
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(256, 64);
  Worst work;
  LedgerMeasure ledger;
  Extra work_extra;
  const auto t0 = Clock::now();
  for (int subtract = 1; subtract >= 0; --subtract) {
    MeridianOptions o = SolarOptions(w, subtract == 1);
    o.record_step_fluxes = true;
    MeridianSolver s = Make(mesh, Wind(true), o);
    Worst here;
    while (s.solution().time_s < kStop) {
      const MeridianSolution before = s.solution();
      Need(s.StepToward(kStop), "step");
      here.Merge(WorkForm(s, before));
    }
    work_extra.push_back({subtract ? "subtracted" : "plain", here.value});
    work_extra.push_back({subtract ? "steps_subtracted" : "steps_plain", static_cast<double>(s.counters().steps)});
    const std::string mode = subtract ? "with subtraction: " : "without subtraction: ";
    work.Add(here.value, [&] { return mode + here.where; });
    if (subtract) ledger = MeasureLedgers(s, 0);
  }
  const double elapsed = Since(t0);
  const double agree = std::fmax(ledger.closure.value, ledger.inventory.value);
  Extra e = ledger.extra;
  e.push_back({"closure_worst", ledger.closure.value});
  e.push_back({"inventory_gap_worst_over_larger_scale", ledger.inventory.value});
  e.push_back({"inventory_gap_worst_over_smaller_scale", ledger.inventory_smaller.value});
  rows.Judge("quiet.ledgers.agree", agree <= kLedgerGate, agree, kLedgerGate, "<=", "of the ledger scale D (definition 11)",
             "identity: change = boundary + source (+ correction)",
             "pulsed wind with subtraction, 256x64, 10,800 s: closure of each ledger against its own scale, and the gap between their "
             "inventories against the larger of the two scales (item 32); the gap over the smaller scale is in the extra columns",
             ledger.closure.value >= ledger.inventory.value ? ledger.closure.where : "inventory gap, " + ledger.inventory.where, elapsed, e);
  rows.Judge("quiet.ledger.effective_equilibrium_zero", ledger.equilibrium_zero, ledger.equilibrium_zero ? 0.0 : 1.0, 0.0, "==",
             "nonzero equilibrium terms (0 or 1)", "identity: the effective ledger has no equilibrium term",
             "the same run; the correction terms of the raw ledger are in the extra columns of quiet.ledgers.agree", "", elapsed);
  rows.Judge("quiet.energy.work_form", work.value <= kWorkFormGate, work.value, kWorkFormGate, "<=", "of the cell's summed absolute operands",
             "identity of N11: flux form = work form",
             "pulsed wind, 256x64, 10,800 s, every cell and accepted step, with and without subtraction", work.where, elapsed, work_extra);
}

// ---------------------------------------------------------------------------
// Restart
// ---------------------------------------------------------------------------
void RestartRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(256, 64);
  const MeridianOptions o = SolarOptions(w, true);
  MeridianSolver a = Make(mesh, Wind(true), o);
  Need(a.AdvanceTo(3600.0), "advance to the restart");
  const MeridianRestart record = Take(DecodeRestart(EncodeRestart(a.Snapshot())), "restart bytes");
  MeridianSolver b = Take(MeridianSolver::Restore(mesh, Wind(true), o, record), "restore");
  // The reference of the restored run: rebuilt from the quiet identity.
  const bool quiet_same = SameSolution(b.quiet_solution(), a.quiet_solution(), true);
  const bool quiet_not_state = !SameValues(b.quiet_solution().etot, record.solution.etot);
  Need(a.AdvanceTo(5400.0), "advance the uninterrupted run");
  Need(b.AdvanceTo(5400.0), "advance the restored run");
  const bool arrays = SameSolution(a.solution(), b.solution(), true) && a.solution().time_s == b.solution().time_s &&
                      a.solution().generation == b.solution().generation;
  const MeridianLedger la = a.Ledger(), lb = b.Ledger(), ra = a.RawLedger(), rb = b.RawLedger();
  bool ledgers = true;
  for (int q = 0; q < 6; ++q)
    ledgers = ledgers && Line(la, q).boundary == Line(lb, q).boundary && Line(la, q).source == Line(lb, q).source &&
              Line(la, q).residual == Line(lb, q).residual && Line(ra, q).boundary == Line(rb, q).boundary &&
              Line(ra, q).equilibrium == Line(rb, q).equilibrium && Line(ra, q).residual == Line(rb, q).residual;
  // Another quiet identity under the same problem name: refused.
  auto renamed = std::make_shared<Decorated>(Wind(true));
  renamed->quiet_suffix = " (another quiet state)";
  const auto r1 = MeridianSolver::Restore(mesh, renamed, o, record);
  const bool refused_name = !r1.ok() && r1.error().code == Code::generation_conflict;
  // The same quiet name with another quiet density: refused by the inventory.
  auto altered = std::make_shared<Decorated>(Wind(true));
  altered->quiet = [](const MeridianPoint&, MeridianState* s) { s->rho *= 1.0 + 1e-9; };
  const auto r2 = MeridianSolver::Restore(mesh, altered, o, record);
  const bool refused_data = !r2.ok() && r2.error().code == Code::generation_conflict;
  const bool ok = quiet_same && quiet_not_state && arrays && ledgers && refused_name && refused_data;
  rows.Judge("quiet.restart.reference_rebuilt", ok, ok ? 0.0 : 1.0, 0.0, "==", "failed conditions (0 or 1)",
             "the uninterrupted run; the quiet identity",
             "pulsed wind with subtraction, 256x64, restart at 3,600 s through the byte format, compared at 5,400 s",
             std::string(ok ? "" : "failed:") + (quiet_same ? "" : " rebuilt quiet state differs") +
                 (quiet_not_state ? "" : " quiet state equals the stored disturbed state") + (arrays ? "" : " arrays differ") +
                 (ledgers ? "" : " ledgers differ") + (refused_name ? "" : " another quiet name accepted") +
                 (refused_data ? "" : " another quiet density accepted"),
             Since(t0),
             {{"quiet_rebuilt_bit_for_bit", quiet_same ? 1.0 : 0.0},
              {"arrays_bit_for_bit", arrays ? 1.0 : 0.0},
              {"ledgers_identical", ledgers ? 1.0 : 0.0},
              {"other_quiet_name_refused", refused_name ? 1.0 : 0.0},
              {"other_quiet_data_refused", refused_data ? 1.0 : 0.0}});
}

// ---------------------------------------------------------------------------
// Tags
// ---------------------------------------------------------------------------
const double kFractions[3] = {0.0, 0.4, 1.0};

// The quiet wind carrying the first `ntags` of three tags of constant fraction.
std::shared_ptr<const MeridianProblem> UniformlyTaggedWind(int ntags = 3) {
  auto p = std::make_shared<Decorated>(Wind(false));
  p->name_suffix = ntags == 3 ? " + uniform tags 0, 0.4, 1" : " + uniform tags 0, 0.4";
  const auto set = [ntags](MeridianState* s) {
    for (int q = 0; q < ntags; ++q) s->fraction[q] = kFractions[q];
  };
  p->state = [set](const MeridianPoint&, MeridianState* s) { set(s); };
  p->quiet = [set](const MeridianPoint&, MeridianState* s) { set(s); };
  p->inflow = [set](const MeridianBoundaryFace&, MeridianState* s) { set(s); };
  return p;
}

// Largest departure of a tag fraction from its constant, over all cells.
Worst FractionError(const MeridianSolver& s) {
  const MeridianPrimitives p = Take(s.Primitives(), "primitives");
  const MeridianMesh& m = s.mesh();
  Worst worst;
  for (int q = 0; q < s.options().tags; ++q)
    for (int i = 0; i < m.nr(); ++i)
      for (int j = 0; j < m.ntheta(); ++j)
        worst.Add(std::fabs(p.fraction[q][m.cell(i, j)] - kFractions[q]),
                  [&] { return "tag " + std::to_string(q) + " cell (" + std::to_string(i) + ", " + std::to_string(j) + ")"; });
  return worst;
}

MeridianOptions TagOptions(const MeridianMesh& mesh, MeridianFault fault, int ntags = 3) {
  const Solar::WindParameters w;
  MeridianOptions o = SolarOptions(w, true);
  o.tags = ntags;
  o.force_two_wave_radial_face = static_cast<std::int64_t>(mesh.radial_face(mesh.nr() / 2, mesh.ntheta() / 2));
  o.fault = fault;
  return o;
}

void UniformTagRows(Rows& rows) {
  const MeridianMesh mesh = SolarMesh(256, 64);
  {
    const auto t0 = Clock::now();
    const MeridianOptions o = TagOptions(mesh, MeridianFault::none);
    MeridianSolver s = Make(mesh, UniformlyTaggedWind(), o);
    Need(s.AdvanceTo(5400.0), "advance to the restart");
    const MeridianRestart record = Take(DecodeRestart(EncodeRestart(s.Snapshot())), "restart bytes");
    MeridianSolver r = Take(MeridianSolver::Restore(mesh, UniformlyTaggedWind(), o, record), "restore");
    Need(r.AdvanceTo(kStop), "advance after the restart");
    const Worst e = FractionError(r);
    const LedgerMeasure l = MeasureLedgers(r, 3);
    rows.Judge("quiet.tag.uniform_fractions", e.value <= kTagGate, e.value, kTagGate, "<=", "tag fraction",
               "exact preservation of constant fractions",
               "fractions 0, 0.4 and 1 in the quiet wind with subtraction, 256x64, 10,800 s, one radial face forced to the two-wave "
               "flux, restart at 5,400 s",
               e.where, Since(t0),
               {{"fallback_faces_counted", static_cast<double>(r.counters().face_fallbacks)},
                {"ledger_closure_worst", l.closure.value},
                {"steps", static_cast<double>(r.counters().steps)}});
  }
  {
    // Fault: the quiet mass rate is removed a second time, cell by cell.
    // With the defect the tag of fraction 1 leaves [0, 1] in the first step
    // and the solver stops by its own bound on tag fractions, whose allowance
    // is the gate of this row.  The row records that stop and takes its
    // number from the same run without the tag of fraction 1 (DECISIONS.md
    // item 31, reading o).
    const auto t0 = Clock::now();
    double without = 0.0;
    {
      MeridianSolver s = Make(mesh, UniformlyTaggedWind(), TagOptions(mesh, MeridianFault::none));
      Need(s.AdvanceTo(1800.0), "advance without the defect");
      without = FractionError(s).value;
    }
    bool stopped_by_bound = false;
    double with3 = 0.0, stop_s = 1800.0;
    std::string stop_reason;
    {
      MeridianSolver s = Make(mesh, UniformlyTaggedWind(), TagOptions(mesh, MeridianFault::mass_correction_twice));
      const Status st = s.AdvanceTo(1800.0);
      if (st.ok()) {
        with3 = FractionError(s).value;
      } else {
        stop_reason = s.counters().last_rejection;
        stopped_by_bound = st.error().code == Code::exhausted && stop_reason.find("a tag fraction left [0, 1]") != std::string::npos;
        Require(stopped_by_bound, "the run with the defect stopped for another reason: " + st.error().Describe());
        stop_s = s.solution().time_s;
      }
    }
    Worst with2;
    {
      MeridianSolver s = Make(mesh, UniformlyTaggedWind(2), TagOptions(mesh, MeridianFault::mass_correction_twice, 2));
      Need(s.AdvanceTo(1800.0), "advance with the defect, tags 0 and 0.4");
      with2 = FractionError(s);
    }
    const double number = stopped_by_bound ? with2.value : with3;
    const bool caught = (stopped_by_bound || with3 > kTagGate) && number > kTagGate && without <= kTagGate;
    rows.Judge("quiet.fault.mass_correction_twice", caught, number, kTagGate, ">", "tag fraction",
               "fault control: the uniform fractions must be violated with the defect and hold without it",
               std::string("the fixture of quiet.tag.uniform_fractions, 1,800 s, with and without the defect") +
                   (stopped_by_bound ? "; with the tag of fraction 1 the solver's bound on tag fractions stops the run, and the number is "
                                       "that of the tags 0 and 0.4"
                                     : ""),
               stopped_by_bound ? with2.where : "", Since(t0),
               {{"without_defect", without},
                {"with_defect_tags_0_and_0.4", with2.value},
                {"stopped_by_fraction_bound_with_tag_1", stopped_by_bound ? 1.0 : 0.0},
                {"time_of_that_stop_s", stop_s}});
  }
}

// One face on which the effective mass flux has the sign opposite to the
// numerical one (reading m): first order on 64x16.
struct DonorMeasure {
  double rule = 0.0;       // |tag flux - 0.75 F_eff| / |0.75 F_eff|
  double assembly = 0.0;   // |F_eff - (F_num - F_q + F_ref)| / (|F_num| + |F_q| + |F_ref|)
  double f_num = 0.0, f_quiet = 0.0, f_ref = 0.0, f_eff = 0.0, tag = 0.0;
};
DonorMeasure RunDonor(MeridianFault fault) {
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(64, 16);
  const int ic = mesh.nr() / 2, jc = mesh.ntheta() / 2;
  const double r_face = mesh.r_face_m()[ic], r_below = mesh.r_face_m()[ic - 1];
  const double t_lo = mesh.theta_face_rad()[jc], t_hi = mesh.theta_face_rad()[jc + 1];
  const auto build = [&](bool live) {
    auto p = std::make_shared<Decorated>(Wind(false));
    p->name_suffix = live ? " + one-face donor fixture" : " + one-face donor fixture, quiet copy";
    p->reference_scale = 1.0 / 1.3;
    p->state = [=](const MeridianPoint& at, MeridianState* s) {
      s->fraction[0] = at.x1 < r_face ? 0.25 : 0.75;
      if (live && at.x1 > r_below && at.x1 < r_face && at.x2 > t_lo && at.x2 < t_hi) s->rho *= 0.2 / 1.3;
    };
    p->quiet = [=](const MeridianPoint& at, MeridianState* s) { s->fraction[0] = at.x1 < r_face ? 0.25 : 0.75; };
    p->inflow = [](const MeridianBoundaryFace&, MeridianState* s) { s->fraction[0] = 0.25; };
    return p;
  };
  MeridianOptions o = SolarOptions(w, true);
  o.order = 1;
  o.tags = 1;
  o.fault = fault;
  const MeridianSolver live = Make(mesh, build(true), o);
  // The quiet counterpart, taken separately: the unsubtracted flux of a run
  // that starts from the quiet state.
  MeridianOptions oq = o;
  oq.fault = MeridianFault::none;
  const MeridianSolver quiet = Make(mesh, build(false), oq);
  const auto sl = Take(live.SampleOperator(), "operator of the live state");
  const auto sq = Take(quiet.SampleOperator(), "operator of the quiet state");
  const std::size_t f = mesh.radial_face(ic, jc);
  MeridianFaceBox box;
  box.radial = true;
  box.x1_lo = box.x1_hi = r_face;
  box.x2_lo = t_lo;
  box.x2_hi = t_hi;
  DonorMeasure m;
  m.f_num = sl.radial_flux[0][f];
  m.f_quiet = sq.radial_flux[0][f];
  m.f_ref = Take(build(true)->ReferenceMassFluxKgS(box), "reference flux");
  m.f_eff = sl.radial_effective_mass[f];
  m.tag = sl.radial_tag_flux[0][f];
  Require(m.f_num > 0.0, "the numerical mass flux of the fixture face is outward");
  Require(m.f_eff < 0.0, "the effective mass flux of the fixture face is inward");
  m.rule = std::fabs(m.tag - 0.75 * m.f_eff) / std::fabs(0.75 * m.f_eff);
  m.assembly = std::fabs(m.f_eff - (m.f_num - m.f_quiet + m.f_ref)) / (std::fabs(m.f_num) + std::fabs(m.f_quiet) + std::fabs(m.f_ref));
  return m;
}

void DonorRows(Rows& rows) {
  {
    const auto t0 = Clock::now();
    const DonorMeasure m = RunDonor(MeridianFault::none);
    const double worst = std::fmax(m.rule, m.assembly);
    rows.Judge("quiet.tag.donor_one_face", worst <= kDonorGate, worst, kDonorGate, "<=", "relative",
               "the donor rule of N11: tag flux = fraction of the donor chosen by the sign of the effective flux, times that flux",
               "64x16, first order, one face with numerical flux outward and effective flux inward, fractions 0.25 below and 0.75 above",
               m.rule >= m.assembly ? "tag flux against 0.75 times the effective flux" : "effective flux against its three parts", Since(t0),
               {{"rule", m.rule},
                {"assembly", m.assembly},
                {"numerical_over_reference", m.f_num / m.f_ref},
                {"quiet_over_reference", m.f_quiet / m.f_ref},
                {"effective_over_reference", m.f_eff / m.f_ref},
                {"tag_over_effective", m.tag / m.f_eff}});
  }
  {
    const auto t0 = Clock::now();
    const DonorMeasure good = RunDonor(MeridianFault::none), bad = RunDonor(MeridianFault::donor_by_numerical_flux);
    const bool caught = bad.rule > kDonorGate && good.rule <= kDonorGate;
    rows.Judge("quiet.fault.donor_by_numerical_flux", caught, bad.rule, kDonorGate, ">", "relative",
               "fault control: the one-face tag rate must be violated with the defect and hold without it",
               "the fixture of quiet.tag.donor_one_face with the donor chosen by the sign of the numerical flux", "", Since(t0),
               {{"without_defect", good.rule}, {"with_defect", bad.rule}, {"tag_over_effective_with_defect", bad.tag / bad.f_eff}});
  }
  {
    // Tags in the equilibrium-preserving mode need a reference mass flux.
    const auto t0 = Clock::now();
    const Solar::WindParameters w;
    auto p = std::make_shared<Decorated>(Wind(false));
    p->has_reference = 0;
    MeridianOptions o = SolarOptions(w, true);
    o.tags = 1;
    const auto made = MeridianSolver::Create(SolarMesh(64, 16), p, o, 0.0);
    const bool refused = !made.ok() && made.error().code == Code::unsupported;
    // The same request is accepted without tags, and with tags without subtraction.
    MeridianOptions no_tags = o;
    no_tags.tags = 0;
    MeridianOptions plain = o;
    plain.subtract_equilibrium = false;
    const bool others = MeridianSolver::Create(SolarMesh(64, 16), p, no_tags, 0.0).ok() &&
                        MeridianSolver::Create(SolarMesh(64, 16), p, plain, 0.0).ok();
    rows.Judge("quiet.tag.refused_without_reference_flux", refused && others, refused && others ? 0.0 : 1.0, 0.0, "==",
               "failed conditions (0 or 1)", "the rule of N11",
               "tags with subtraction and a problem without a reference mass flux; the same without tags and without subtraction is accepted",
               made.ok() ? "the run was accepted" : made.error().Describe(), Since(t0));
  }
}

// ---------------------------------------------------------------------------
// Boundary audit
// ---------------------------------------------------------------------------
struct AuditMeasure {
  Worst ratio;      // X / T per quantity
  Worst aggregate;  // accumulated |signed step sum - ledger increment| / T
  Extra extra;
};
void AddAudit(const MeridianSolver& s, int tags, const std::string& run, AuditMeasure* m) {
  const MeridianAuditReport a = s.AuditReport();
  Require(a.enabled && a.entries > 0, "the audit ran");
  for (int q = 0; q < 6 + tags; ++q) {
    const std::string name = q < 6 ? kLineNames[q] : "tag" + std::to_string(q - 6);
    const double T = a.expected_abs[q];
    const auto over = [T](double x) { return T > 0.0 ? x / T : (x == 0.0 ? 0.0 : std::numeric_limits<double>::infinity()); };
    m->ratio.Add(over(a.mismatch[q]), [&] { return run + ", " + name; });
    m->aggregate.Add(over(a.aggregate[q]), [&] { return run + ", " + name; });
    m->extra.push_back({"X_over_T_" + run + "_" + name, over(a.mismatch[q])});
    m->extra.push_back({"X_over_operands_" + run + "_" + name, a.operand_abs[q] > 0.0 ? a.mismatch[q] / a.operand_abs[q] : a.mismatch[q]});
  }
  m->extra.push_back({"entries_" + run, static_cast<double>(a.entries)});
  m->extra.push_back({"largest_single_entry_" + run, a.worst});
}

// The uniform drive with subtraction for `stop` seconds; optionally with one
// forced rejection and one restart in the middle.
// With `stopped` given, a run that cannot reach `stop` is returned as it
// stands, with the reason (a fault may empty a cell); otherwise that is an
// error of the test.
MeridianSolver DrivenAuditRun(const MeridianMesh& mesh, double stop, MeridianFault fault, bool disturb, std::string* stopped = nullptr) {
  const Solar::WindParameters w;
  MeridianOptions o = SolarOptions(w, true);
  o.tags = 1;
  o.audit_boundary = true;
  o.fault = fault;
  auto rejections = std::make_shared<int>(0);
  auto armed = std::make_shared<bool>(false);
  if (disturb)
    o.stage_fault = [rejections, armed](int attempt, double) {
      if (*armed && attempt == 0 && *rejections == 0) {
        ++*rejections;
        return true;
      }
      return false;
    };
  const auto problem = Wind(false, Solar::Drive::uniform);
  MeridianSolver s = Make(mesh, problem, o);
  if (!disturb) {
    const Status st = s.AdvanceTo(stop);
    if (!st.ok()) {
      Require(stopped != nullptr, "advance: " + st.error().Describe());
      *stopped = st.error().Describe();
    }
    return s;
  }
  Need(s.AdvanceTo(0.25 * stop), "advance to the forced rejection");
  *armed = true;
  Need(s.AdvanceTo(0.5 * stop), "advance through the forced rejection");
  Require(*rejections == 1 && s.counters().halvings >= 1, "one attempt was rejected");
  const MeridianRestart record = Take(DecodeRestart(EncodeRestart(s.Snapshot())), "restart bytes");
  MeridianSolver r = Take(MeridianSolver::Restore(mesh, problem, o, record), "restore");
  Need(r.AdvanceTo(stop), "advance after the restart");
  return r;
}

void AuditRows(Rows& rows) {
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(256, 64);
  {
    const auto t0 = Clock::now();
    AuditMeasure m;
    {
      MeridianOptions o = SolarOptions(w, false);
      o.audit_boundary = true;
      MeridianSolver s = Make(mesh, Wind(true), o);
      Need(s.AdvanceTo(kStop), "advance");
      AddAudit(s, 0, "plain_pulse", &m);
    }
    AddAudit(DrivenAuditRun(mesh, 3600.0, MeridianFault::none, false), 1, "uniform_drive", &m);
    AddAudit(DrivenAuditRun(mesh, 3600.0, MeridianFault::none, true), 1, "uniform_drive_rejection_restart", &m);
    const double worst = std::fmax(m.ratio.value, m.aggregate.value);
    Extra e = m.extra;
    e.push_back({"X_over_T_worst", m.ratio.value});
    e.push_back({"aggregate_over_T_worst", m.aggregate.value});
    rows.Judge("quiet.audit.boundary_entries", worst <= kAuditGate, worst, kAuditGate, "<=", "of the summed expected transfers T",
               "boundary transfers rebuilt by separate code (amps_mhd/meridian_audit.hpp)",
               "256x64: pulsed wind without subtraction, 10,800 s; uniform drive with subtraction, 3,600 s, also with one forced "
               "rejection and one restart; entry by entry and signed step sums against the ledger",
               m.ratio.value >= m.aggregate.value ? m.ratio.where : "signed sums, " + m.aggregate.where, Since(t0), e);
  }
  {
    // Fault: one inner boundary face is left out of the update and of the ledger.
    const auto t0 = Clock::now();
    // With the defect the cell behind the omitted face empties and the run
    // stops by itself after a few steps; the audit is read where it stopped
    // (DECISIONS.md item 31, reading o).
    double measure[2] = {0.0, 0.0}, ledger[2] = {0.0, 0.0}, reached[2] = {0.0, 0.0}, steps[2] = {0.0, 0.0};
    std::string where, stopped;
    for (int with = 0; with < 2; ++with) {
      AuditMeasure m;
      const MeridianSolver s =
          DrivenAuditRun(mesh, 1800.0, with ? MeridianFault::boundary_face_omitted : MeridianFault::none, false, with ? &stopped : nullptr);
      AddAudit(s, 1, "run", &m);
      measure[with] = m.ratio.value;
      ledger[with] = MeasureLedgers(s, 1).closure.value;
      reached[with] = s.solution().time_s;
      steps[with] = static_cast<double>(s.counters().steps);
      if (with) where = m.ratio.where;
    }
    const bool caught = measure[1] > kAuditGate && measure[0] <= kAuditGate;
    rows.Judge("quiet.fault.face_omitted", caught, measure[1], kAuditGate, ">", "of the summed expected transfers T",
               "fault control: the audit must be violated with the defect and hold without it",
               std::string("uniform drive with subtraction, 256x64, 1,800 s; the ledger closes in both runs, which is why the audit rebuilds "
                           "upstream") +
                   (stopped.empty() ? "" : "; with the defect the run stopped by itself: " + stopped),
               where, Since(t0),
               {{"without_defect", measure[0]},
                {"with_defect", measure[1]},
                {"ledger_closure_without_defect", ledger[0]},
                {"ledger_closure_with_defect", ledger[1]},
                {"time_reached_without_defect_s", reached[0]},
                {"time_reached_with_defect_s", reached[1]},
                {"accepted_steps_with_defect", steps[1]}});
  }
}

// Fault: the gravitational work is added although the face flux carries the potential.
void GravityTwiceRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(256, 64);
  double measure[2] = {0.0, 0.0};
  for (int with = 0; with < 2; ++with) {
    MeridianOptions o = SolarOptions(w, true);
    o.fault = with ? MeridianFault::gravity_twice : MeridianFault::none;
    MeridianSolver s = Make(mesh, Wind(true), o);
    Need(s.AdvanceTo(1800.0), "advance");
    measure[with] = std::fmax(Closure(s.Ledger().etot), Closure(s.RawLedger().etot));
  }
  const bool caught = measure[1] > kLedgerGate && measure[0] <= kLedgerGate;
  rows.Judge("quiet.fault.gravity_twice", caught, measure[1], kLedgerGate, ">", "of the ledger scale D",
             "fault control: the energy ledger must be violated with the defect and hold without it",
             "pulsed wind with subtraction, 256x64, 1,800 s", "energy line of the effective or the raw ledger", Since(t0),
             {{"without_defect", measure[0]}, {"with_defect", measure[1]}});
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "quiet"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("preserved"))
    RunFamily(rows, {"quiet.wind.preserved", "quiet.hydrostatic.preserved.zero_field", "quiet.hydrostatic.preserved.radial_field"},
              [&] { PreservedRows(rows); });
  if (want("ledger"))
    RunFamily(rows, {"quiet.ledgers.agree", "quiet.ledger.effective_equilibrium_zero", "quiet.energy.work_form"}, [&] { LedgerRows(rows); });
  if (want("restart")) RunFamily(rows, {"quiet.restart.reference_rebuilt"}, [&] { RestartRow(rows); });
  if (want("tags"))
    RunFamily(rows, {"quiet.tag.uniform_fractions", "quiet.fault.mass_correction_twice"}, [&] { UniformTagRows(rows); });
  if (want("donor"))
    RunFamily(rows, {"quiet.tag.donor_one_face", "quiet.fault.donor_by_numerical_flux", "quiet.tag.refused_without_reference_flux"},
              [&] { DonorRows(rows); });
  if (want("audit")) RunFamily(rows, {"quiet.audit.boundary_entries", "quiet.fault.face_omitted"}, [&] { AuditRows(rows); });
  if (want("gravity")) RunFamily(rows, {"quiet.fault.gravity_twice"}, [&] { GravityTwiceRow(rows); });
  return rows.not_pass ? 1 : 0;
}
