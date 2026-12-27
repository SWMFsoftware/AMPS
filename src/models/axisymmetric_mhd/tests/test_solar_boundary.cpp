// tests/test_solar_boundary.cpp
//
// Stage B, group `solar`: the boundary rows of DECISIONS.md item 30 that need
// no external reference.
//   boundary.inflow.prescribed_state   the flux through every inner boundary
//       face is the physical flux of the state the problem prescribes for
//       that face, written here apart from the solver; the boundary edge
//       voltage of the field-parallel inflow is exactly zero;
//   boundary.inflow.subfast_refused    an inflow slower than the fast speed is
//       refused before the first step;
//   boundary.outflow.incoming_rejected a characteristic entering through the
//       outer boundary stops the run with its reason and leaves the accepted
//       state untouched;
//   boundary.equator.mirror            a hemisphere with a mirror equator
//       against the full shell with data even about the equator;
//   boundary.open_flux                 the magnetic flux entering through the
//       inner boundary leaves through the outer one;
//   boundary.fault.equator_parity      fault control of the mirror row.
// The row boundary.outer_extension is judged against the reference R1 and
// lives in tests/test_solar_pulse.cpp.
//
// Fixtures: DECISIONS.md item 30 (definitions 1, 2, 4, 12) and item 31,
// readings j, n and o.  Production code under test: MeridianSolver with the pack
// amps_mhd/problems/solar.hpp.  Units SI; frame: the inertial frame of the
// point mass, spherical r, theta; deterministic, one thread.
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
const double kInf = std::numeric_limits<double>::infinity();

// Gates of item 30.
const double kFluxGate = 1e-12;
const double kMirrorGate = 1e-12;
const double kOpenFluxGate = 1e-12;

std::shared_ptr<const MeridianProblem> Wind(const Solar::WindSetup& s) { return Take(Solar::MakeWind(s), "wind"); }

// ---------------------------------------------------------------------------
// boundary.inflow.prescribed_state
// ---------------------------------------------------------------------------
// Physical flux of ideal MHD through a face with unit normal along r, per
// unit area, of a state with velocity (vr, vt, vp) and field (br, bt, bp):
// mass, radial momentum, polar momentum, azimuthal momentum and the energy of
// fluid and field (the potential part is carried apart by the solver):
//   energy flux = (rho v^2/2 + gamma p/(gamma - 1) + B^2/mu0) v_r - B_r (v.B)/mu0.
struct OwnFlux {
  double mass, pr, pt, pp, energy;
};
OwnFlux FluxOf(const MeridianState& s, double br, double gamma, double mu0) {
  const double bt = s.B.y, bp = s.B.z;
  const double b2 = br * br + bt * bt + bp * bp;
  const double v2 = s.v.x * s.v.x + s.v.y * s.v.y + s.v.z * s.v.z;
  const double ptot = s.p + 0.5 * b2 / mu0;
  const double vb = s.v.x * br + s.v.y * bt + s.v.z * bp;
  OwnFlux f;
  f.mass = s.rho * s.v.x;
  f.pr = s.rho * s.v.x * s.v.x + ptot - br * br / mu0;
  f.pt = s.rho * s.v.x * s.v.y - br * bt / mu0;
  f.pp = s.rho * s.v.x * s.v.z - br * bp / mu0;
  f.energy = (0.5 * s.rho * v2 + gamma * s.p / (gamma - 1.0) + b2 / mu0) * s.v.x - br * vb / mu0;
  return f;
}

struct InflowMeasure {
  Worst flux;                 // |applied - expected| / flux scale of the face
  std::uint64_t nonzero_voltages = 0;
  std::uint64_t faces = 0;
};
// Compares the sampled operator of `s` at its accepted time with the
// prescribed state of every inner boundary face.
void CheckInflow(const MeridianSolver& s, const std::shared_ptr<const MeridianProblem>& problem, const Solar::WindParameters& w,
                 const std::string& run, InflowMeasure* m) {
  const MeridianMesh& mesh = s.mesh();
  const auto op = Take(s.SampleOperator(), "operator");
  const double t = s.solution().time_s;
  for (int j = 0; j < mesh.ntheta(); ++j) {
    MeridianBoundaryFace face;
    face.time_s = t;
    face.inner = true;
    face.x1 = mesh.r_face_m()[0];
    face.x2_lo = mesh.theta_face_rad()[j];
    face.x2_hi = mesh.theta_face_rad()[j + 1];
    face.x2_centroid = 0.5 * (face.x2_lo + face.x2_hi);
    const MeridianState b = Take(problem->InflowState(face), "prescribed state");
    const std::size_t f = mesh.radial_face(0, j);
    const double area = mesh.area_r_m2(0, j);
    const OwnFlux e = FluxOf(b, b.B.x, w.gamma, w.mu0);
    const double expected[5] = {e.mass * area, e.pr * area, e.pt * area, e.pp * area, e.energy * area};
    // Scale of a face: its own flux for mass, radial momentum and energy; its
    // radial momentum flux for the two transverse momenta, whose expected
    // flux is zero (the applied angular momentum flux carries the lever arm,
    // which is at most r).
    const double scale[5] = {std::fabs(expected[0]), std::fabs(expected[1]), std::fabs(expected[1]),
                             std::fabs(expected[1]) * face.x1, std::fabs(expected[4])};
    static const char* const names[5] = {"mass", "radial momentum", "polar momentum", "angular momentum", "energy"};
    for (int q = 0; q < 5; ++q) {
      const double applied = op.radial_flux[q][f];
      const double want = q == 3 ? 0.0 : expected[q];
      Require(q != 3 || expected[3] == 0.0, "the prescribed inflow has no azimuthal momentum flux");
      m->flux.Add(std::fabs(applied - want) / scale[q], [&] { return run + ", face " + std::to_string(j) + ", " + names[q]; });
    }
    if (s.options().subtract_equilibrium) {
      // The applied mass flux is the effective one: prescribed minus the
      // prescribed quiet flux plus the reference flux.
      MeridianBoundaryFace qface = face;
      qface.quiet = true;
      const MeridianState bq = Take(problem->InflowState(qface), "prescribed quiet state");
      MeridianFaceBox box;
      box.radial = true;
      box.x1_lo = box.x1_hi = face.x1;
      box.x2_lo = face.x2_lo;
      box.x2_hi = face.x2_hi;
      const double reference = Take(problem->ReferenceMassFluxKgS(box), "reference mass flux");
      const double want = expected[0] - bq.rho * bq.v.x * area + reference;
      m->flux.Add(std::fabs(op.radial_effective_mass[f] - want) / scale[0],
                  [&] { return run + ", face " + std::to_string(j) + ", effective mass"; });
    }
    ++m->faces;
  }
  for (int j = 0; j <= mesh.ntheta(); ++j)
    if (op.emf_V[mesh.edge(0, j)] != 0.0) ++m->nonzero_voltages;
}

void PrescribedStateRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  InflowMeasure m;
  Extra extra;
  bool base_field_kept = true;
  // (a) The localized drive without subtraction on 256x64, sampled at the
  // start, at half drive and at the peak, after the flow has turned sideways.
  {
    Solar::WindSetup setup;
    setup.driver.drive = Solar::Drive::localized;
    const auto problem = Wind(setup);
    const MeridianMesh mesh = SolarMesh(256, 64);
    MeridianOptions o = SolarOptions(w, false);
    o.tags = 1;
    MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, o, 0.0), "create solver");
    const std::vector<double> base_flux(s.solution().fluxes.flux_r.begin(), s.solution().fluxes.flux_r.begin() + mesh.ntheta());
    for (double t : {0.0, 900.0, 1800.0}) {
      if (t > 0.0) Need(s.AdvanceTo(t), "advance");
      InflowMeasure here;
      CheckInflow(s, problem, w, "256x64 localized, plain, t=" + std::to_string(static_cast<int>(t)) + " s", &here);
      extra.push_back({"plain_256x64_t" + std::to_string(static_cast<int>(t)), here.flux.value});
      m.flux.Merge(here.flux);
      m.nonzero_voltages += here.nonzero_voltages;
      m.faces += here.faces;
    }
    // Largest polar speed reached: the check after the start is not trivial.
    const MeridianPrimitives p = Take(s.Primitives(), "primitives");
    double vt = 0.0;
    for (double v : p.v_theta) vt = std::fmax(vt, std::fabs(v));
    extra.push_back({"largest_polar_speed_m_s_at_1800s", vt});
    for (int j = 0; j < mesh.ntheta(); ++j)
      if (s.solution().fluxes.flux_r[mesh.radial_face(0, j)] != base_flux[j]) base_field_kept = false;
  }
  // (b) The peak of the drive on the first operator, with subtraction, on
  // 256x64 and on 769x193, where faces straddle the edges of the window; and
  // the uniform drive.
  for (int n = 0; n < 3; ++n) {
    Solar::WindSetup setup;
    setup.driver.drive = n == 2 ? Solar::Drive::uniform : Solar::Drive::localized;
    const auto problem = Wind(setup);
    const MeridianMesh mesh = n == 1 ? SolarMesh(769, 193) : SolarMesh(256, 64);
    MeridianOptions o = SolarOptions(w, true);
    o.tags = 1;
    const MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, o, 1800.0), "create solver at the peak");
    const std::string run = std::string(n == 1 ? "769x193" : "256x64") + (n == 2 ? " uniform" : " localized") + ", subtracted, peak";
    InflowMeasure here;
    CheckInflow(s, problem, w, run, &here);
    extra.push_back({n == 0 ? "subtracted_256x64_peak" : n == 1 ? "subtracted_769x193_peak" : "subtracted_256x64_uniform_peak", here.flux.value});
    m.flux.Merge(here.flux);
    m.nonzero_voltages += here.nonzero_voltages;
    m.faces += here.faces;
  }
  extra.push_back({"faces_checked", static_cast<double>(m.faces)});
  extra.push_back({"nonzero_boundary_voltages", static_cast<double>(m.nonzero_voltages)});
  extra.push_back({"base_radial_flux_unchanged", base_field_kept ? 1.0 : 0.0});
  const bool ok = m.flux.value <= kFluxGate && m.nonzero_voltages == 0 && base_field_kept;
  rows.Judge("boundary.inflow.prescribed_state", ok, m.flux.value, kFluxGate, "<=", "of the flux scale of the face",
             "physical flux of the prescribed state, written apart from the solver",
             std::string("localized and uniform drive, 256x64 and 769x193, with and without subtraction; boundary edge voltages exactly "
                         "zero: ") +
                 (m.nonzero_voltages == 0 ? "yes" : "no") + "; radial flux of the base unchanged bit for bit: " + (base_field_kept ? "yes" : "no"),
             m.flux.where, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// boundary.inflow.subfast_refused
// ---------------------------------------------------------------------------
void SubfastRow(Rows& rows) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(64, 16);
  int failed = 0;
  std::string detail;
  double fast = 0.0;
  for (int subtract = 0; subtract < 2; ++subtract) {
    Solar::WindSetup slow;
    slow.wind.u0_m_s = 150e3;  // below the fast speed at the base (reading n)
    fast = std::fmax(slow.wind.sound0_m_s(), slow.wind.alfven0_m_s);
    Require(slow.wind.u0_m_s < fast, "the fixture's inflow is slower than the fast speed");
    const auto refused = MeridianSolver::Create(mesh, Wind(slow), SolarOptions(slow.wind, subtract == 1), 0.0);
    if (refused.ok() || refused.error().code != Code::unsupported) {
      ++failed;
      detail += refused.ok() ? " accepted a sub-fast inflow;" : " wrong reason: " + refused.error().Describe() + ";";
    } else if (detail.empty()) {
      detail = refused.error().Describe();
    }
    Solar::WindSetup usual;
    if (!MeridianSolver::Create(mesh, Wind(usual), SolarOptions(usual.wind, subtract == 1), 0.0).ok()) {
      ++failed;
      detail += " refused the superfast wind;";
    }
  }
  rows.Judge("boundary.inflow.subfast_refused", failed == 0, static_cast<double>(failed), 0.0, "==", "failed conditions",
             "the rule of v3 B3 item 3", "wind with u0 = 150 km/s refused at creation, with and without subtraction; 600 km/s accepted",
             detail, Since(t0), {{"fast_speed_at_base_m_s", fast}});
}

// ---------------------------------------------------------------------------
// boundary.outflow.incoming_rejected
// ---------------------------------------------------------------------------
void IncomingRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  // Reading o: gas in pressure balance with the wind and 400 times thinner
  // is carried along with it; its sound speed is twenty times the wind's and
  // exceeds the flow speed.  (Gas that is only slower or hotter does not do:
  // the wind behind sweeps it up, and an expansion never carries a sub-fast
  // state past the place where it started.)
  const MeridianMesh mesh = SolarMesh(256, 16);
  Solar::WindSetup setup;
  auto problem = std::make_shared<Decorated>(Wind(setup));
  problem->name_suffix = " + thin shell 40 to 49 Rs";
  problem->state = [](const MeridianPoint& at, MeridianState* s) {
    if (at.x1 > 40.0 * kRs && at.x1 < 49.0 * kRs) s->rho /= 400.0;
  };
  MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, SolarOptions(w, false), 0.0), "create solver");
  // Superfast at the outer boundary at the start: the run begins.
  Need(s.StepToward(1e9), "first step");
  Status st = Status::Ok();
  MeridianSolution before;
  const double limit_s = 86400.0;
  while (s.solution().time_s < limit_s) {
    before = s.solution();
    st = s.StepToward(limit_s);
    if (!st.ok()) break;
  }
  Require(!st.ok(), "the thin shell reached the outer boundary within a day");
  const bool reason = st.error().code == Code::missing_coverage;
  const bool unchanged = SameSolution(s.solution(), before, true) && s.solution().time_s == before.time_s &&
                         s.solution().generation == before.generation;
  const bool kept = s.counters().last_rejection == st.error().Describe();
  // A second call fails in the same way and still changes nothing.
  const Status again = s.StepToward(limit_s);
  const bool repeat = !again.ok() && again.error().code == Code::missing_coverage && SameSolution(s.solution(), before, true);
  const int failed = (reason ? 0 : 1) + (unchanged ? 0 : 1) + (kept ? 0 : 1) + (repeat ? 0 : 1);
  rows.Judge("boundary.outflow.incoming_rejected", failed == 0, static_cast<double>(failed), 0.0, "==", "failed conditions",
             "constructed state: gas slower than its own fast speed carried to the outer boundary",
             "wind without subtraction, 256x16, density divided by 400 between 40 and 49 Rs at unchanged pressure and velocity; reason "
             "'missing coverage', arrays, clock and generation unchanged, reason kept, a repeated call the same",
             st.error().Describe(), Since(t0),
             {{"time_of_refusal_s", s.solution().time_s},
              {"accepted_steps", static_cast<double>(s.counters().steps)},
              {"reason_is_missing_coverage", reason ? 1.0 : 0.0},
              {"accepted_state_unchanged", unchanged ? 1.0 : 0.0},
              {"reason_kept", kept ? 1.0 : 0.0}});
}

// ---------------------------------------------------------------------------
// boundary.equator.mirror, boundary.open_flux, boundary.fault.equator_parity
// ---------------------------------------------------------------------------
// The wind with the pulse of definition 4 times cos^4[pi (theta - 90 deg) /
// (2 x 30 deg)] within 30 degrees of the equator (reading j).
std::shared_ptr<const MeridianProblem> EquatorPulse() {
  Solar::WindSetup setup;
  setup.pulse.epsilon = 1e-3;
  setup.pulse.centre_m = 10.0 * kRs;
  setup.pulse.half_width_m = 5.0 * kRs;
  const Solar::WindParameters w = setup.wind;
  auto p = std::make_shared<Decorated>(Wind(setup));
  p->name_suffix = " + equatorial angular factor";
  p->state = [w](const MeridianPoint& at, MeridianState* s) {
    const double pq = Solar::WindAt(w, at.x1).p;
    const double d = std::fabs(at.x2 - 0.5 * kPi), half = kPi / 6.0;
    double factor = 0.0;
    if (d < half) {
      const double c = std::cos(0.5 * kPi * d / half);
      factor = c * c * c * c;
    }
    s->p = pq + (s->p - pq) * factor;
  };
  return p;
}

// One half of a pole-to-pole state, indexed like the hemisphere: the northern
// cells, or the southern cells seen in the mirror (v_theta and B_theta change
// sign).
MeridianPrimitives HalfOf(const MeridianMesh& shell, const MeridianPrimitives& p, const MeridianMesh& hemi, bool south) {
  MeridianPrimitives out;
  const std::size_t n = hemi.cells();
  for (std::vector<double>* v : {&out.rho, &out.p, &out.v_r, &out.v_theta, &out.omega, &out.B_r, &out.B_theta, &out.beta}) v->resize(n);
  const double odd = south ? -1.0 : 1.0;
  for (int i = 0; i < hemi.nr(); ++i)
    for (int j = 0; j < hemi.ntheta(); ++j) {
      const std::size_t a = hemi.cell(i, j), b = shell.cell(i, south ? shell.ntheta() - 1 - j : j);
      out.rho[a] = p.rho[b];
      out.p[a] = p.p[b];
      out.v_r[a] = p.v_r[b];
      out.v_theta[a] = odd * p.v_theta[b];
      out.omega[a] = p.omega[b];
      out.B_r[a] = p.B_r[b];
      out.B_theta[a] = odd * p.B_theta[b];
      out.beta[a] = p.beta[b];
    }
  return out;
}

struct HemisphereRun {
  MeridianPrimitives prim;
  std::uint64_t nonzero_equator = 0;  // equator faces with a nonzero magnetic or mass flux, over all steps
  Worst open_flux;                    // |signed sum| / unsigned sum of the boundary fluxes, per output
  double largest_polar_speed = 0.0;
  std::uint64_t steps = 0;
};
HemisphereRun RunHemisphere(const MeridianMesh& mesh, MeridianFault fault, const FaceSolverPtr& face) {
  const Solar::WindParameters w;
  MeridianOptions o = SolarOptions(w, false);
  o.record_step_fluxes = true;
  o.fault = fault;
  o.face.solver = face;
  MeridianSolver s = Take(MeridianSolver::Create(mesh, EquatorPulse(), o, 0.0), "create hemisphere");
  HemisphereRun out;
  const int nr = mesh.nr(), nt = mesh.ntheta();
  const auto open = [&](double t) {
    CompensatedSum sum;
    for (int j = 0; j < nt; ++j) {
      sum.Add(s.solution().fluxes.flux_r[mesh.radial_face(nr, j)]);
      sum.Add(-s.solution().fluxes.flux_r[mesh.radial_face(0, j)]);
    }
    const double scale = sum.AbsoluteScale();
    out.open_flux.Add(scale > 0.0 ? std::fabs(sum.Value()) / scale : kInf, [&] { return "t = " + std::to_string(static_cast<int>(t)) + " s"; });
  };
  open(0.0);
  for (int n = 1; n <= 30; ++n) {
    const double target = 60.0 * n;
    while (s.solution().time_s < target) {
      Need(s.StepToward(target), "step");
      const MeridianStepFluxes f = Take(s.LastStepFluxes(), "step fluxes");
      for (int i = 0; i < nr; ++i) {
        const std::size_t c = mesh.conical_face(i, nt);
        if (s.solution().fluxes.flux_theta[c] != 0.0) ++out.nonzero_equator;
        if (f.mass_theta[c] != 0.0) ++out.nonzero_equator;
      }
    }
    open(target);
  }
  out.prim = Take(s.Primitives(), "primitives");
  for (double v : out.prim.v_theta) out.largest_polar_speed = std::fmax(out.largest_polar_speed, std::fabs(v));
  out.steps = s.counters().steps;
  return out;
}

// The hemisphere against the full shell with one face solver.
struct MirrorMeasure {
  ScaledDifference against_north;   // hemisphere - northern half of the shell: the measure of the row
  double shell_asymmetry = 0.0;     // northern half - mirrored southern half of the shell itself
  double with_fault = 0.0;          // the measure with the parity defect in the hemisphere
  HemisphereRun good, bad;
  std::uint64_t shell_steps = 0;
};
MirrorMeasure Mirror(const FaceSolverPtr& face) {
  const Solar::WindParameters w;
  const MeridianMesh hemi = SolarMesh(256, 64), shell = SolarMesh(256, 128, kPi);
  // The full shell, pole to pole, the same data (even about the equator), on
  // the same output times as the hemisphere so that both take the same steps
  // (reading o).
  MeridianOptions o = SolarOptions(w, false);
  o.upper = MeridianBoundary::axis;
  o.face.solver = face;
  MeridianSolver full = Take(MeridianSolver::Create(shell, EquatorPulse(), o, 0.0), "create full shell");
  for (int n = 1; n <= 30; ++n) Need(full.AdvanceTo(60.0 * n), "advance the full shell");
  const MeridianPrimitives all = Take(full.Primitives(), "primitives");
  const MeridianPrimitives north = HalfOf(shell, all, hemi, false), south = HalfOf(shell, all, hemi, true);
  const auto quiet_at = [&](double r) { return Solar::WindAt(w, r); };
  MirrorMeasure m;
  m.shell_steps = full.counters().steps;
  m.shell_asymmetry = Compare(hemi, north, south, quiet_at, w.u0_m_s).largest();
  m.good = RunHemisphere(hemi, MeridianFault::none, face);
  m.against_north = Compare(hemi, m.good.prim, north, quiet_at, w.u0_m_s);
  m.bad = RunHemisphere(hemi, MeridianFault::equator_parity, face);
  m.with_fault = Compare(hemi, m.bad.prim, north, quiet_at, w.u0_m_s).largest();
  return m;
}

void EquatorRows(Rows& rows) {
  const auto t0 = Clock::now();
  // Judged (owner's decision, DECISIONS.md item 32): the comparison in which
  // the hemisphere and the full shell both use the two-wave face solver.
  // With the contact-resolving default a face on the equator of the full
  // shell picks its star state by the sign of a contact speed that is zero to
  // rounding, so that shell is not its own mirror image to the precision of
  // the gate (item 31, reading o).  The default-solver comparison is made as
  // well and reported; the exactly zero flux through the equator of the
  // hemisphere is required with both solvers.
  const MirrorMeasure d = Mirror(MeridianOptions().face.solver);
  const MirrorMeasure h = Mirror(Take(FindFaceSolver("hll"), "two-wave face solver"));
  const double measure = h.against_north.largest();
  const Worst* which = &h.against_north.rho;
  for (const Worst* x : {&h.against_north.p, &h.against_north.v, &h.against_north.B})
    if (x->value > which->value) which = x;
  const bool zero_flux = h.good.nonzero_equator == 0 && d.good.nonzero_equator == 0;
  const double elapsed = Since(t0);
  rows.Judge("boundary.equator.mirror", measure <= kMirrorGate && zero_flux, measure, kMirrorGate, "<=",
             "of the background scales (definition 2)",
             "the mirror identity: the full shell 256x128 with data even about the equator, both runs with the two-wave face solver (item 32)",
             std::string("hemisphere 256x64 with a mirror equator against the northern half of the shell, 1,800 s; magnetic and mass "
                         "flux through every equator face of the hemisphere exactly zero at every accepted step, with the two-wave and "
                         "with the default face solver: ") +
                 (zero_flux ? "yes" : "no") +
                 "; the extra columns give the same comparison with the default solver and each shell's own departure from its mirror image",
             which->where, elapsed,
             {{"rho", h.against_north.rho.value},
              {"p", h.against_north.p.value},
              {"v", h.against_north.v.value},
              {"B", h.against_north.B.value},
              {"nonzero_equator_entries", static_cast<double>(h.good.nonzero_equator)},
              {"largest_polar_speed_m_s", h.good.largest_polar_speed},
              {"steps_hemisphere", static_cast<double>(h.good.steps)},
              {"steps_shell", static_cast<double>(h.shell_steps)},
              {"shell_north_against_mirrored_south", h.shell_asymmetry},
              {"default_solver_measure", d.against_north.largest()},
              {"default_solver_shell_north_against_mirrored_south", d.shell_asymmetry},
              {"default_solver_nonzero_equator_entries", static_cast<double>(d.good.nonzero_equator)}});
  // The open flux is judged on the hemisphere run with the default face
  // solver, the solver of the cap campaign (item 32 does not concern this row).
  rows.Judge("boundary.open_flux", d.good.open_flux.value <= kOpenFluxGate, d.good.open_flux.value, kOpenFluxGate, "<=",
             "of the unsigned sum of the boundary fluxes", "identity: no flux leaves through the axis or the mirror equator",
             "the hemisphere run of the mirror fixture with the default face solver, the start and every 60 s to 1,800 s; outer fluxes "
             "positive, inner negative",
             d.good.open_flux.where, elapsed, {{"two_wave", h.good.open_flux.value}});
  // Fault: v_theta mirrored with the wrong parity at the equator.
  rows.Judge("boundary.fault.equator_parity", h.with_fault > kMirrorGate && measure <= kMirrorGate, h.with_fault, kMirrorGate, ">",
             "of the background scales (definition 2)",
             "fault control: the mirror identity must be violated with the defect and hold without it",
             "the hemisphere run of boundary.equator.mirror (two-wave face solver, item 32) with the parity of v_theta reversed at the equator",
             "", elapsed,
             {{"without_defect", measure},
              {"with_defect", h.with_fault},
              {"nonzero_equator_entries_with_defect", static_cast<double>(h.bad.nonzero_equator)},
              {"default_solver_without_defect", d.against_north.largest()},
              {"default_solver_with_defect", d.with_fault}});
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "boundary"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("inflow")) {
    RunFamily(rows, {"boundary.inflow.prescribed_state"}, [&] { PrescribedStateRow(rows); });
    RunFamily(rows, {"boundary.inflow.subfast_refused"}, [&] { SubfastRow(rows); });
  }
  if (want("outflow")) RunFamily(rows, {"boundary.outflow.incoming_rejected"}, [&] { IncomingRow(rows); });
  if (want("equator"))
    RunFamily(rows, {"boundary.equator.mirror", "boundary.open_flux", "boundary.fault.equator_parity"}, [&] { EquatorRows(rows); });
  return rows.not_pass ? 1 : 0;
}
