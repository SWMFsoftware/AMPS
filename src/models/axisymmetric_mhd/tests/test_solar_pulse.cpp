// tests/test_solar_pulse.cpp
//
// Stage B, group `solar`: the small pressure pulse on the wind and on the
// static control (DECISIONS.md item 30, definition 4), judged by the
// independent radial reference R1 (reference/radial), and the rows that share
// its runs.  One family per invocation (--only):
//
//   reference               pulse.reference_qualified.wind / .hydrostatic
//       R1's own qualification, by the measures of reading d;
//   energy                  quiet.pulse.injected_energy
//       the energy the pulse adds to the initial state against the
//       quadrature of R4 (reference/solar);
//   wind-subtracted         pulse.wind.response.subtracted,
//                           pulse.wind.order.subtracted,
//                           quiet.fault.perturbed_reference;
//   wind-plain              pulse.wind.response.plain, pulse.wind.order.plain,
//                           wind.plain.order, boundary.outer_extension;
//   hydrostatic-subtracted  pulse.hydrostatic.response.subtracted, .order.subtracted;
//   hydrostatic-plain       pulse.hydrostatic.response.plain, .order.plain,
//                           hydrostatic.plain.order;
//   difference              the diagnostic rows pulse.difference.<equilibrium>.<mesh>:
//       the responses of the two modes against each other (no vote), from
//       the files the four run families leave in <group-dir>/pulse.
//
// Definitions (item 30, definitions 1 to 4; item 31, readings c, d and q).
//   response    the run with the pulse minus the run without it, in the same
//               mode, on the same mesh, at 10,800 s;
//   error       for each of density, radial velocity and pressure: the sum
//               over all cells of volume * |response - R1 cell mean|, over the
//               same sum of |R1 cell mean| (the reference response norm).  The
//               R1 cell mean is the volume-weighted mean of the R1 response
//               over the radial extent of the cell (N = 4,751 points);
//   refinement  R1's own difference between N and 2N points (reading d);
//   response row  error on 1,024x256 plus refinement <= 3 %, each variable;
//   order row     log2 of the ratio of the errors of two meshes >= 1.8 on
//               both pairs, each variable; SKIP when the refinement exceeds
//               one tenth of the error on 1,024x256.
//
// Production code under test: MeridianSolver with the pack
// amps_mhd/problems/solar.hpp and the options every solar run uses.  The
// static control carries the radial field of section 8 (reading q).  Units SI;
// frame: inertial, centred on the point mass; deterministic, one thread.
//
// Development aid: --development-levels N (1 or 2) runs only the N coarsest
// meshes, prints the measures and writes NO row: a row needs all three meshes.
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd_reference_radial/model.hpp"
#include "amps_mhd_reference_radial/response.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "pulse_measures.hpp"  // reference/radial/tests: R1's own qualification measures
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;
namespace R4 = AMPS::MHD::Reference::Solar;

namespace {

using Clock = std::chrono::steady_clock;
const double kRs = Solar::kSolarRadius_m;
const double kFinal_s = 10800.0;

// Gates of item 30.
const double kResponseGate = 0.03;
const double kOrderGate = 1.8;
const double kExtensionGate = 0.1;
const double kEnergyGate = 1e-12;
const double kExemptLevel = 1e-12;  // a steady-state component at or below it on all meshes counts as met

struct Level {
  int nr, nt;
  const char* name;
};
const Level kLevels[3] = {{256, 64, "256x64"}, {512, 128, "512x128"}, {1024, 256, "1024x256"}};

enum class Eq { wind, hydrostatic };
const char* Name(Eq e) { return e == Eq::wind ? "wind" : "hydrostatic"; }

// Components in the order of the R1 files: density, radial velocity, pressure.
const char* const kVar[3] = {"rho", "v_r", "p"};

Solar::PulseParameters PulseOf(Eq e) {
  Solar::PulseParameters p;
  p.epsilon = 1e-3;
  p.centre_m = (e == Eq::wind ? 10.0 : 20.0) * kRs;
  p.half_width_m = 5.0 * kRs;
  return p;
}

std::shared_ptr<const MeridianProblem> Problem(Eq e, bool pulse) {
  if (e == Eq::wind) {
    Solar::WindSetup s;
    if (pulse) s.pulse = PulseOf(e);
    return Take(Solar::MakeWind(s), "wind");
  }
  Solar::HydrostaticSetup s;
  s.radial_field = true;  // reading q
  if (pulse) s.pulse = PulseOf(e);
  return Take(Solar::MakeHydrostatic(s), "static control");
}

MeridianOptions Options(Eq e, bool subtract) {
  const Solar::WindParameters w;
  return e == Eq::wind ? SolarOptions(w, subtract) : StaticOptions(w, subtract);
}

// ---------------------------------------------------------------------------
// The reference R1 and its qualification (reading d)
// ---------------------------------------------------------------------------
struct ClosedForm {
  double error[3] = {0, 0, 0};       // largest error / largest exact value, amplitude 2e-9
  double half_error[3] = {0, 0, 0};  // the same at half the amplitude
  double nonlinear[3] = {0, 0, 0};   // twice the change on halving the amplitude
  bool inside = false;               // neither sound pulse has reached an end of the domain
  int points = 0;
  bool met = false;
};
const ClosedForm& TheClosedForm() {
  static const ClosedForm value = [] {
    ClosedForm c;
    c.points = rt::UniformPointsWithSpacingOf(radial::kProductionNumberOfPoints);
    Require(c.points > 0, "the uniform domain of the closed-form case has a whole number of production intervals");
    const rt::ClosedFormResult full = rt::MeasureClosedForm(c.points, rt::kClosedFormAmplitude, radial::kProductionCourantNumber);
    const rt::ClosedFormResult half = rt::MeasureClosedForm(c.points, 0.5 * rt::kClosedFormAmplitude, radial::kProductionCourantNumber);
    long double nonlinear[rt::kComponents];
    rt::NonlinearPart(full, half, nonlinear);
    c.inside = full.inner_margin_m > 0.0L && full.outer_margin_m > 0.0L;
    c.met = c.inside;
    for (int q = 0; q < 3; ++q) {
      c.error[q] = static_cast<double>(full.max_error[q]);
      c.half_error[q] = static_cast<double>(half.max_error[q]);
      c.nonlinear[q] = static_cast<double>(nonlinear[q]);
      c.met = c.met && full.max_error[q] <= rt::kClosedFormGate;
    }
    return c;
  }();
  return value;
}

struct Reference {
  radial::Parameters q;
  radial::ResponseProfile base, fine;
  double refinement[3] = {0, 0, 0};  // L1(N - 2N) / L1(2N), volume weighted
  bool nested = false;
  bool qualified = false;
  double largest_refinement() const { return std::fmax(refinement[0], std::fmax(refinement[1], refinement[2])); }
};

// The reference's parameters must be the pack's numbers, bit for bit.
void RequireSameConstants(const radial::Parameters& q, Eq e) {
  const Solar::WindParameters w;
  const Solar::PulseParameters pulse = PulseOf(e);
  Require(q.gm_m3_per_s2 == w.gm_m3_s2 && q.gamma == w.gamma && q.r0_m == w.r0_m && q.rho0_kg_per_m3 == w.rho0_kg_m3 &&
              (e != Eq::wind || q.u0_m_per_s == w.u0_m_s),
          "the constants of R1 are the constants of the pack");
  Require(q.pulse_relative_amplitude == pulse.epsilon && q.pulse_centre_m == pulse.centre_m && q.pulse_half_width_m == pulse.half_width_m,
          "the pulse of R1 is the pulse of the pack");
  Require(q.r_min_m == 2.5 * kRs && q.r_max_m == 50.0 * kRs, "the domain of R1 is the domain of definition 1");
}

Reference BuildReference(Eq e) {
  Reference r;
  r.q = e == Eq::wind ? radial::WindParameters() : radial::StaticParameters();
  RequireSameConstants(r.q, e);
  radial::RunControl control;  // production Courant number and final time
  Require(control.final_time_s == kFinal_s, "R1's production time is the time of definition 4");
  control.number_of_points = radial::kProductionNumberOfPoints;
  r.base = radial::Response(r.q, control);
  control.number_of_points = 2 * radial::kProductionNumberOfPoints - 1;
  r.fine = radial::Response(r.q, control);
  r.nested = rt::GridsNest(r.base, r.fine);
  if (r.nested) {
    const rt::RefinementResult m = rt::MeasureRefinement(r.base, r.fine);
    for (int q = 0; q < 3; ++q) r.refinement[q] = static_cast<double>(m.ratio[q]);
  }
  r.qualified = r.nested && TheClosedForm().met && r.largest_refinement() <= static_cast<double>(rt::kRefinementGate);
  return r;
}

void ReferenceRow(Rows& rows, Eq e) {
  const auto t0 = Clock::now();
  const Reference r = BuildReference(e);
  const ClosedForm& c = TheClosedForm();
  const double gate = static_cast<double>(rt::kRefinementGate);
  Extra extra = {{"refinement_rho", r.refinement[0]},   {"refinement_v", r.refinement[1]},   {"refinement_p", r.refinement[2]},
                 {"closed_form_rho", c.error[0]},       {"closed_form_v", c.error[1]},       {"closed_form_p", c.error[2]},
                 {"closed_form_half_amplitude_rho", c.half_error[0]}, {"closed_form_half_amplitude_v", c.half_error[1]},
                 {"closed_form_half_amplitude_p", c.half_error[2]},   {"closed_form_nonlinear_rho", c.nonlinear[0]},
                 {"closed_form_nonlinear_v", c.nonlinear[1]},         {"closed_form_nonlinear_p", c.nonlinear[2]},
                 {"closed_form_gate", static_cast<double>(rt::kClosedFormGate)},
                 {"closed_form_points", static_cast<double>(c.points)},
                 {"points", static_cast<double>(r.base.number_of_points)},
                 {"points_fine", static_cast<double>(r.fine.number_of_points)},
                 {"steps", static_cast<double>(r.base.number_of_steps)},
                 {"filter_strength", r.base.filter_strength}};
  rows.Judge(std::string("pulse.reference_qualified.") + Name(e), r.qualified, r.largest_refinement(), gate, "<=",
             "of the response norm (volume-weighted L1 of the 2N response)",
             "R1's own qualification: a spherical sound pulse in a uniform gas at rest (closed form) and refinement from N to 2N points",
             std::string("pulse response of the ") + Name(e) + " at 10,800 s on N = " + std::to_string(r.base.number_of_points) +
                 " and 2N points; the grids nest: " + (r.nested ? "yes" : "no") +
                 "; closed-form error of density, velocity and pressure at most 1e-6 of the largest exact value, neither pulse at an end of "
                 "the domain: " +
                 (c.met ? "yes" : "no"),
             "", Since(t0), extra);
}

// ---------------------------------------------------------------------------
// Solver runs
// ---------------------------------------------------------------------------
struct Outcome {
  MeridianPrimitives initial, final;
  std::uint64_t steps = 0, halvings = 0, fallbacks = 0;
  double seconds = 0.0;
};

Outcome Advance(const MeridianMesh& mesh, Eq e, bool pulse, bool subtract, MeridianFault fault, const std::string& label) {
  const auto t0 = Clock::now();
  MeridianOptions o = Options(e, subtract);
  o.fault = fault;
  MeridianSolver s = Take(MeridianSolver::Create(mesh, Problem(e, pulse), o, 0.0), "create " + label);
  Outcome out;
  out.initial = Take(s.Primitives(), "initial primitives");
  Need(s.AdvanceTo(kFinal_s), "advance " + label);
  out.final = Take(s.Primitives(), "final primitives");
  out.steps = s.counters().steps;
  out.halvings = s.counters().halvings;
  out.fallbacks = s.counters().face_fallbacks;
  out.seconds = Since(t0);
  std::cerr << "  [run] " << label << ": " << out.steps << " steps, " << out.halvings << " halvings, " << out.fallbacks << " fallbacks, "
            << out.seconds << " s" << std::endl;
  return out;
}

// Response per cell: the run with the pulse minus the run without it.
struct Response {
  std::vector<double> q[3];  // rho, v_r, p
};
Response Subtract(const MeridianPrimitives& a, const MeridianPrimitives& b) {
  Response r;
  const std::size_t n = a.rho.size();
  for (auto& v : r.q) v.resize(n);
  for (std::size_t c = 0; c < n; ++c) {
    r.q[0][c] = a.rho[c] - b.rho[c];
    r.q[1][c] = a.v_r[c] - b.v_r[c];
    r.q[2][c] = a.p[c] - b.p[c];
  }
  return r;
}

// R1 cell means of the response on the radial cells of a mesh.
struct Means {
  std::vector<double> q[3];  // one value per radial index
};
Means ReferenceMeans(const MeridianMesh& mesh, const radial::ResponseEvaluator& eval) {
  Means m;
  for (auto& v : m.q) v.assign(mesh.nr(), 0.0);
  const std::vector<double>& r = mesh.r_face_m();
  for (int i = 0; i < mesh.nr(); ++i) {
    if (r[i + 1] > static_cast<double>(eval.r_max_m())) break;  // cells of an extended mesh beyond R1's domain
    const radial::ResponseValue v = eval.CellMean(r[i], r[i + 1]);
    m.q[0][i] = static_cast<double>(v.d_density_kg_per_m3);
    m.q[1][i] = static_cast<double>(v.d_velocity_m_per_s);
    m.q[2][i] = static_cast<double>(v.d_pressure_pa);
  }
  return m;
}

// Volume-weighted sums over the cells whose outer face lies at or below
// `r_limit_m`: |a - reference mean| and |reference mean|.
struct Sums {
  double difference[3] = {0, 0, 0}, norm[3] = {0, 0, 0};
  double error(int q) const { return difference[q] / norm[q]; }
  double largest_error() const { return std::fmax(error(0), std::fmax(error(1), error(2))); }
};
Sums Measure(const MeridianMesh& mesh, const Response& a, const Means& ref, double r_limit_m = std::numeric_limits<double>::infinity()) {
  Sums s;
  for (int q = 0; q < 3; ++q) {
    CompensatedSum d, n;
    for (int i = 0; i < mesh.nr(); ++i) {
      if (mesh.r_face_m()[i + 1] > r_limit_m) break;
      for (int j = 0; j < mesh.ntheta(); ++j) {
        const double V = mesh.volume_m3(i, j);
        d.Add(V * std::fabs(a.q[q][mesh.cell(i, j)] - ref.q[q][i]));
        n.Add(V * std::fabs(ref.q[q][i]));
      }
    }
    s.difference[q] = d.Value();
    s.norm[q] = n.Value();
  }
  return s;
}

// ---------------------------------------------------------------------------
// Files for the diagnostic rows pulse.difference.*
// ---------------------------------------------------------------------------
// <group-dir>/pulse/response-<equilibrium>-<mode>.bin: the run token, then for
// each mesh the response of the three variables and the reference norms.
std::string ResponsePath(const std::string& group_dir, Eq e, bool subtract) {
  return group_dir + "/pulse/response-" + Name(e) + (subtract ? "-subtracted" : "-plain") + ".bin";
}
struct Stored {
  Response response[3];
  double norm[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
};
void WriteStored(const std::string& group_dir, const std::string& token, Eq e, bool subtract, const Stored& st) {
  Need(MakeDirectories(group_dir + "/pulse"), "directory of the response files");
  std::ofstream f(ResponsePath(group_dir, e, subtract), std::ios::binary | std::ios::trunc);
  const std::uint64_t n = token.size();
  f.write(reinterpret_cast<const char*>(&n), sizeof n);
  f.write(token.data(), static_cast<std::streamsize>(n));
  for (int l = 0; l < 3; ++l) {
    f.write(reinterpret_cast<const char*>(st.norm[l]), sizeof st.norm[l]);
    for (int q = 0; q < 3; ++q) {
      const std::uint64_t m = st.response[l].q[q].size();
      f.write(reinterpret_cast<const char*>(&m), sizeof m);
      f.write(reinterpret_cast<const char*>(st.response[l].q[q].data()), static_cast<std::streamsize>(m * sizeof(double)));
    }
  }
  Require(f.good(), "the response file is written");
}
// False when the file is absent or belongs to another run token.
bool ReadStored(const std::string& group_dir, const std::string& token, Eq e, bool subtract, Stored* st) {
  std::ifstream f(ResponsePath(group_dir, e, subtract), std::ios::binary);
  if (!f) return false;
  std::uint64_t n = 0;
  f.read(reinterpret_cast<char*>(&n), sizeof n);
  if (!f || n != token.size()) return false;
  std::string t(n, '\0');
  f.read(&t[0], static_cast<std::streamsize>(n));
  if (!f || t != token) return false;
  for (int l = 0; l < 3; ++l) {
    f.read(reinterpret_cast<char*>(st->norm[l]), sizeof st->norm[l]);
    for (int q = 0; q < 3; ++q) {
      std::uint64_t m = 0;
      f.read(reinterpret_cast<char*>(&m), sizeof m);
      if (!f || m != static_cast<std::uint64_t>(kLevels[l].nr) * kLevels[l].nt) return false;
      st->response[l].q[q].resize(m);
      f.read(reinterpret_cast<char*>(st->response[l].q[q].data()), static_cast<std::streamsize>(m * sizeof(double)));
    }
  }
  return static_cast<bool>(f);
}

void DifferenceRows(Rows& rows, const std::string& group_dir, const std::string& token) {
  for (Eq e : {Eq::wind, Eq::hydrostatic}) {
    const auto t0 = Clock::now();
    Stored a, b;
    if (!ReadStored(group_dir, token, e, true, &a) || !ReadStored(group_dir, token, e, false, &b)) {
      std::cerr << "pulse.difference." << Name(e) << ": the responses of both modes of this run are not on file; no diagnostic row\n";
      continue;
    }
    for (int l = 0; l < 3; ++l) {
      const MeridianMesh mesh = SolarMesh(kLevels[l].nr, kLevels[l].nt);
      double worst = 0.0;
      Extra extra;
      for (int q = 0; q < 3; ++q) {
        CompensatedSum d;
        for (int i = 0; i < mesh.nr(); ++i)
          for (int j = 0; j < mesh.ntheta(); ++j) {
            const std::size_t c = mesh.cell(i, j);
            d.Add(mesh.volume_m3(i, j) * std::fabs(a.response[l].q[q][c] - b.response[l].q[q][c]));
          }
        const double value = d.Value() / a.norm[l][q];
        extra.push_back({kVar[q], value});
        worst = std::fmax(worst, value);
      }
      rows.Diagnostic(std::string("pulse.difference.") + Name(e) + "." + kLevels[l].name, worst, "of the reference response norm",
                      "response with subtraction minus response without it at 10,800 s, volume-weighted L1, the largest of density, radial "
                      "velocity and pressure; no vote",
                      Since(t0), extra);
    }
  }
}

// ---------------------------------------------------------------------------
// Steady-state measures of the run without the pulse and without subtraction
// ---------------------------------------------------------------------------
// Volume-weighted L1 departure from the initial state, scaled as in
// definition 2: density, pressure and field by the quiet value of the cell,
// velocity by `speed_scale`.  Components: rho, p, v_r, v_theta, B_r, B_theta.
// Also the largest speed over `speed_scale`.
struct Departure {
  double l1[6] = {0, 0, 0, 0, 0, 0};
  double largest_speed = 0.0;
};
const char* const kComponent[6] = {"rho", "p", "v_r", "v_theta", "B_r", "B_theta"};
Departure MeasureDeparture(const MeridianMesh& mesh, const Outcome& run, double speed_scale) {
  CompensatedSum sum[6], volume;
  Departure d;
  for (int i = 0; i < mesh.nr(); ++i)
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const std::size_t c = mesh.cell(i, j);
      const double V = mesh.volume_m3(i, j);
      const MeridianPrimitives &a = run.final, &b = run.initial;
      const double field = std::hypot(b.B_r[c], b.B_theta[c]);
      Require(field > 0.0, "the quiet field of a steady-state run is not zero");
      sum[0].Add(V * std::fabs(a.rho[c] - b.rho[c]) / b.rho[c]);
      sum[1].Add(V * std::fabs(a.p[c] - b.p[c]) / b.p[c]);
      sum[2].Add(V * std::fabs(a.v_r[c] - b.v_r[c]) / speed_scale);
      sum[3].Add(V * std::fabs(a.v_theta[c] - b.v_theta[c]) / speed_scale);
      sum[4].Add(V * std::fabs(a.B_r[c] - b.B_r[c]) / field);
      sum[5].Add(V * std::fabs(a.B_theta[c] - b.B_theta[c]) / field);
      volume.Add(V);
      d.largest_speed = std::fmax(d.largest_speed, std::hypot(a.v_r[c], a.v_theta[c]) / speed_scale);
    }
  for (int k = 0; k < 6; ++k) d.l1[k] = sum[k].Value() / volume.Value();
  return d;
}

double Order(double coarse, double fine) { return std::log2(coarse / fine); }

std::string Tag(int level) { return kLevels[level].name; }

// ---------------------------------------------------------------------------
// One run family: an equilibrium in one mode
// ---------------------------------------------------------------------------
struct FamilyNames {
  std::string response, order;
};
FamilyNames NamesOf(Eq e, bool subtract) {
  const std::string tail = subtract ? "subtracted" : "plain";
  return {std::string("pulse.") + Name(e) + ".response." + tail, std::string("pulse.") + Name(e) + ".order." + tail};
}

void RunFamilyBody(Rows& rows, Eq e, bool subtract, int levels, const std::string& group_dir, const std::string& token) {
  const auto t0 = Clock::now();
  const bool judge = levels == 3;
  const FamilyNames names = NamesOf(e, subtract);
  const std::string mode = subtract ? "with subtraction" : "without subtraction";
  const Solar::WindParameters w;
  const double speed_scale = e == Eq::wind ? w.u0_m_s : w.sound0_m_s();

  // The reference first (term 2 of item 20).
  const Reference ref = BuildReference(e);
  std::cerr << "[" << Name(e) << ", " << mode << "] R1 refinement rho " << ref.refinement[0] << " v " << ref.refinement[1] << " p "
            << ref.refinement[2] << ", qualified: " << (ref.qualified ? "yes" : "no") << std::endl;
  const radial::ResponseEvaluator eval(ref.base);

  Sums error[3];
  Departure departure[3];
  Stored stored;
  Outcome quiet512, pulsed512;  // kept for the outer-extension row
  Response response1024;
  Outcome quiet1024;
  std::uint64_t steps[3] = {0, 0, 0};
  for (int l = 0; l < levels; ++l) {
    const MeridianMesh mesh = SolarMesh(kLevels[l].nr, kLevels[l].nt);
    const std::string label = std::string(Name(e)) + " " + mode + " " + kLevels[l].name;
    Outcome pulsed = Advance(mesh, e, true, subtract, MeridianFault::none, label + " with the pulse");
    Outcome quiet = Advance(mesh, e, false, subtract, MeridianFault::none, label + " without the pulse");
    const Response response = Subtract(pulsed.final, quiet.final);
    const Means means = ReferenceMeans(mesh, eval);
    error[l] = Measure(mesh, response, means);
    departure[l] = MeasureDeparture(mesh, quiet, speed_scale);
    steps[l] = pulsed.steps;
    stored.response[l] = response;
    for (int q = 0; q < 3; ++q) stored.norm[l][q] = error[l].norm[q];
    std::cerr << "[" << label << "] error rho " << error[l].error(0) << " v_r " << error[l].error(1) << " p " << error[l].error(2)
              << "; departure of the run without the pulse: rho " << departure[l].l1[0] << " p " << departure[l].l1[1] << " v_r "
              << departure[l].l1[2] << " largest speed " << departure[l].largest_speed << std::endl;
    if (l == 1) {
      quiet512 = quiet;
      pulsed512 = pulsed;
    }
    if (l == 2) {
      response1024 = response;
      quiet1024 = std::move(quiet);
    }
  }
  if (!judge) {
    for (int l = 1; l < levels; ++l)
      std::cerr << "[development] order " << kLevels[l - 1].name << " -> " << kLevels[l].name << ": rho "
                << Order(error[l - 1].error(0), error[l].error(0)) << " v_r " << Order(error[l - 1].error(1), error[l].error(1)) << " p "
                << Order(error[l - 1].error(2), error[l].error(2)) << std::endl;
    std::cerr << "[development] fewer than three meshes: no row is written" << std::endl;
    return;
  }
  WriteStored(group_dir, token, e, subtract, stored);

  // ---- the response row and the order row ---------------------------------
  Extra extra;
  for (int l = 0; l < 3; ++l)
    for (int q = 0; q < 3; ++q) extra.push_back({std::string("error_") + kVar[q] + "_" + Tag(l), error[l].error(q)});
  for (int q = 0; q < 3; ++q) extra.push_back({std::string("reference_refinement_") + kVar[q], ref.refinement[q]});
  for (int l = 0; l < 3; ++l) extra.push_back({"steps_" + Tag(l), static_cast<double>(steps[l])});
  const std::string fixture = std::string("pulse of definition 4 on the ") + Name(e) + (e == Eq::hydrostatic ? " (radial field)" : "") + ", " + mode +
                              ", 10,800 s; response = run with the pulse minus run without it";
  double response_measure = 0.0;
  int response_var = 0;
  for (int q = 0; q < 3; ++q) {
    const double v = error[2].error(q) + ref.refinement[q];
    if (!(v <= response_measure)) {
      response_measure = v;
      response_var = q;
    }
  }
  bool order_skipped = false;
  double order_measure = std::numeric_limits<double>::infinity();
  std::string order_where;
  for (int q = 0; q < 3; ++q) {
    if (ref.refinement[q] > 0.1 * error[2].error(q)) order_skipped = true;
    for (int l = 1; l < 3; ++l) {
      const double o = Order(error[l - 1].error(q), error[l].error(q));
      extra.push_back({std::string("order_") + kVar[q] + "_" + Tag(l - 1) + "_to_" + Tag(l), o});
      if (!(o >= order_measure)) {
        order_measure = o;
        order_where = std::string(kVar[q]) + ", " + Tag(l - 1) + " to " + Tag(l);
      }
    }
  }
  const double elapsed = Since(t0);
  const std::string predecessor = std::string("pulse.reference_qualified.") + Name(e);
  if (!ref.qualified) {
    rows.Skip(names.response, "the reference R1 did not meet its own qualification", predecessor);
    rows.Skip(names.order, "the reference R1 did not meet its own qualification", predecessor);
  } else {
    rows.Judge(names.response, response_measure <= kResponseGate, response_measure, kResponseGate, "<=", "of the reference response norm",
               "R1 (reference/radial), N = 4,751 points, cell means over the radial cells",
               fixture + "; on 1,024x256: volume-weighted L1 difference from R1 plus R1's own refinement difference, the largest of density, "
                         "radial velocity and pressure",
               kVar[response_var], elapsed, extra);
    if (order_skipped)
      rows.Skip(names.order, "R1's refinement difference exceeds one tenth of the error on 1,024x256 (the rule of item 30)", predecessor);
    else
      rows.Judge(names.order, order_measure >= kOrderGate, order_measure, kOrderGate, ">=", "order (definition 3)",
                 "R1 (reference/radial), N = 4,751 points, cell means over the radial cells",
                 fixture + "; the smallest order of the volume-weighted L1 error over density, radial velocity and pressure and over both "
                           "pairs of meshes",
                 order_where, elapsed, extra);
  }

  // ---- rows that share these runs -----------------------------------------
  if (e == Eq::wind && subtract) {
    // quiet.fault.perturbed_reference: the perturbed state stored as the
    // reference; named row: the 3 % response row on 1,024x256 (definition 12).
    const std::string name = "quiet.fault.perturbed_reference";
    if (!ref.qualified) {
      rows.Skip(name, "the reference R1 did not meet its own qualification", predecessor);
    } else {
      const auto t1 = Clock::now();
      const MeridianMesh mesh = SolarMesh(kLevels[2].nr, kLevels[2].nt);
      const Outcome bad = Advance(mesh, e, true, true, MeridianFault::quiet_from_perturbed, "wind with subtraction 1024x256, the pulse stored as the reference");
      const Sums s = Measure(mesh, Subtract(bad.final, quiet1024.final), ReferenceMeans(mesh, eval));
      double with = 0.0;
      for (int q = 0; q < 3; ++q) with = std::fmax(with, s.error(q) + ref.refinement[q]);
      rows.Judge(name, with > kResponseGate && response_measure <= kResponseGate, with, kResponseGate, ">", "of the reference response norm",
                 "fault control: the response row must be violated with the defect and hold without it",
                 "the 1,024x256 run of pulse.wind.response.subtracted with the perturbed initial state stored as the quiet reference", "",
                 Since(t1),
                 {{"without_defect", response_measure}, {"with_defect", with}, {"rho", s.error(0)}, {"v_r", s.error(1)}, {"p", s.error(2)},
                  {"steps", static_cast<double>(bad.steps)}});
    }
  }
  if (!subtract) {
    // Steady state without subtraction: the departure of the run without the
    // pulse from the exact state it started from.
    const auto t1 = Clock::now();
    Extra se;
    for (int l = 0; l < 3; ++l) {
      for (int k = 0; k < 6; ++k) se.push_back({std::string(kComponent[k]) + "_" + Tag(l), departure[l].l1[k]});
      se.push_back({"largest_speed_" + Tag(l), departure[l].largest_speed});
    }
    double smallest = std::numeric_limits<double>::infinity();
    std::string where;
    const auto take = [&](const char* what, double a, double b, double c) {
      for (int l = 1; l < 3; ++l) {
        const double coarse = l == 1 ? a : b, fine = l == 1 ? b : c;
        const double o = Order(coarse, fine);
        se.push_back({std::string("order_") + what + "_" + Tag(l - 1) + "_to_" + Tag(l), o});
        if (!(o >= smallest)) {
          smallest = o;
          where = std::string(what) + ", " + Tag(l - 1) + " to " + Tag(l);
        }
      }
    };
    if (e == Eq::wind) {
      int exempt = 0;
      for (int k = 0; k < 6; ++k) {
        if (departure[0].l1[k] <= kExemptLevel && departure[1].l1[k] <= kExemptLevel && departure[2].l1[k] <= kExemptLevel) {
          ++exempt;
          se.push_back({std::string("at_or_below_1e-12_") + kComponent[k], 1.0});
          continue;
        }
        take(kComponent[k], departure[0].l1[k], departure[1].l1[k], departure[2].l1[k]);
      }
      Require(exempt < 6, "at least one component of the wind departs from the exact state above 1e-12");
      rows.Judge("wind.plain.order", smallest >= kOrderGate, smallest, kOrderGate, ">=", "order (definition 3)",
                 "the exact wind: the state the run starts from",
                 "wind without subtraction and without the pulse at 10,800 s on 256x64, 512x128 and 1,024x256: volume-weighted L1 departure "
                 "of every scaled variable, the smallest order over the variables and both pairs; a component at or below 1e-12 on all three "
                 "meshes counts as met (" +
                     std::to_string(exempt) + " of 6)",
                 where, Since(t1), se);
    } else {
      take("largest_speed", departure[0].largest_speed, departure[1].largest_speed, departure[2].largest_speed);
      take("rho", departure[0].l1[0], departure[1].l1[0], departure[2].l1[0]);
      take("p", departure[0].l1[1], departure[1].l1[1], departure[2].l1[1]);
      rows.Judge("hydrostatic.plain.order", smallest >= kOrderGate, smallest, kOrderGate, ">=", "order (definition 3)",
                 "the exact static state: the state the run starts from",
                 "static control (radial field) without subtraction and without the pulse at 10,800 s on 256x64, 512x128 and 1,024x256: the "
                 "largest speed over the sound speed and the volume-weighted L1 departure of density and pressure, the smallest order over "
                 "the three measures and both pairs",
                 where, Since(t1), se);
    }
  }
  if (e == Eq::wind && !subtract) {
    // boundary.outer_extension (reading c): the wind pulse without subtraction
    // on 512x128 and on the same mesh extended to at least 60 solar radii.
    const std::string name = "boundary.outer_extension";
    if (!ref.qualified) {
      rows.Skip(name, "the reference R1 did not meet its own qualification", predecessor);
    } else {
      const auto t1 = Clock::now();
      const MeridianMesh base = SolarMesh(kLevels[1].nr, kLevels[1].nt);
      const MeridianMesh ext = ExtendedSolarMesh(kLevels[1].nr, kLevels[1].nt, 60.0 * kRs);
      for (int i = 0; i <= base.nr(); ++i)
        Require(std::memcmp(&base.r_face_m()[i], &ext.r_face_m()[i], sizeof(double)) == 0, "the extended mesh keeps every radial face bit for bit");
      const Outcome far = Advance(ext, e, true, false, MeridianFault::none, "wind without subtraction 512x128 extended, with the pulse");
      const double limit = 40.0 * kRs;
      const Means means = ReferenceMeans(base, eval);
      const Sums own = Measure(base, Subtract(pulsed512.final, quiet512.final), means, limit);
      // The extended run against the unextended one over the common cells
      // with r <= 40 solar radii, in the same norm.
      double difference[3] = {0, 0, 0};
      const std::vector<double>* a[3] = {&far.final.rho, &far.final.v_r, &far.final.p};
      const std::vector<double>* b[3] = {&pulsed512.final.rho, &pulsed512.final.v_r, &pulsed512.final.p};
      int cells = 0;
      for (int q = 0; q < 3; ++q) {
        CompensatedSum d;
        cells = 0;
        for (int i = 0; i < base.nr(); ++i) {
          if (base.r_face_m()[i + 1] > limit) break;
          ++cells;
          for (int j = 0; j < base.ntheta(); ++j)
            d.Add(base.volume_m3(i, j) * std::fabs((*a[q])[ext.cell(i, j)] - (*b[q])[base.cell(i, j)]));
        }
        difference[q] = d.Value() / own.norm[q];
      }
      double worst = 0.0;
      int var = 0;
      for (int q = 0; q < 3; ++q) {
        const double ratio = difference[q] / own.error(q);
        if (!(ratio <= worst)) {
          worst = ratio;
          var = q;
        }
      }
      rows.Judge(name, worst <= kExtensionGate, worst, kExtensionGate, "<=", "of the run's own error against R1",
                 "the run itself on the mesh extended by whole cells of the same ratio",
                 "wind pulse without subtraction on 512x128 at 10,800 s against the same run on the mesh extended to " +
                     std::to_string(ext.r_face_m().back() / kRs) + " solar radii (" + std::to_string(ext.nr() - base.nr()) +
                     " cells added); common cells with r <= 40 solar radii; the largest ratio over density, radial velocity and pressure",
                 kVar[var], Since(t1),
                 {{"difference_rho", difference[0]}, {"difference_v_r", difference[1]}, {"difference_p", difference[2]},
                  {"own_error_rho", own.error(0)},   {"own_error_v_r", own.error(1)},   {"own_error_p", own.error(2)},
                  {"radial_cells_compared", static_cast<double>(cells)}, {"steps_extended", static_cast<double>(far.steps)},
                  {"steps_unextended", static_cast<double>(pulsed512.steps)}});
    }
  }
}

// ---------------------------------------------------------------------------
// quiet.pulse.injected_energy
// ---------------------------------------------------------------------------
void EnergyRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  R4::SolarParameters rp;
  rp.solar_radius_m = kRs;
  rp.gm_m3_s2 = w.gm_m3_s2;
  rp.gamma = w.gamma;
  rp.mu0_H_m = w.mu0;
  rp.r0_m = w.r0_m;
  rp.rho0_kg_m3 = w.rho0_kg_m3;
  rp.u0_m_s = w.u0_m_s;
  rp.alfven_speed0_m_s = w.alfven0_m_s;
  const Level meshes[4] = {kLevels[0], kLevels[1], kLevels[2], {769, 193, "769x193"}};
  Worst worst;
  Extra extra;
  for (Eq e : {Eq::wind, Eq::hydrostatic}) {
    const Solar::PulseParameters sp = PulseOf(e);
    R4::PulseParameters pulse;
    pulse.amplitude = sp.epsilon;
    pulse.center_m = sp.centre_m;
    pulse.half_width_m = sp.half_width_m;
    const R4::Equilibrium eq = e == Eq::wind ? R4::Equilibrium::kWind : R4::Equilibrium::kStatic;
    for (const Level& level : meshes) {
      const MeridianMesh mesh = SolarMesh(level.nr, level.nt);
      // With subtraction the solver holds both states: the one with the pulse
      // and the quiet one it subtracts.
      const MeridianSolver s = Take(MeridianSolver::Create(mesh, Problem(e, true), Options(e, true), 0.0), "create");
      const MeridianSolution &u = s.solution(), &q = s.quiet_solution();
      CompensatedSum sum;
      for (std::size_t c = 0; c < mesh.cells(); ++c) sum.Add(u.etot[c] - q.etot[c]);
      const long double exact = R4::PulseDomainInjectedEnergy(rp, pulse, eq, mesh.r_face_m().front(), mesh.r_face_m().back(),
                                                              mesh.theta_face_rad().front(), mesh.theta_face_rad().back());
      const double rel = static_cast<double>(std::fabs((static_cast<long double>(sum.Value()) - exact) / exact));
      const std::string tag = std::string(Name(e)) + "_" + level.name;
      worst.Add(rel, [&] { return std::string(Name(e)) + " " + level.name; });
      extra.push_back({"relative_" + tag, rel});
      extra.push_back({"injected_J_" + tag, sum.Value()});
    }
  }
  rows.Judge("quiet.pulse.injected_energy", worst.value <= kEnergyGate, worst.value, kEnergyGate, "<=", "relative",
             "R4: the integral of the pressure perturbation over the domain, over gamma - 1, by its qualified quadrature",
             "stored energy of the state with the pulse minus the quiet state the solver subtracts, summed over all cells; wind and static "
             "control (radial field), four meshes",
             worst.where, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "development-levels"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  if (only.empty()) {
    std::cerr << "--only is required: reference, energy, wind-subtracted, wind-plain, hydrostatic-subtracted, hydrostatic-plain, difference\n";
    return 2;
  }
  int levels = 3;
  const std::string dev = args.value().get("development-levels");
  if (!dev.empty()) {
    levels = dev == "1" ? 1 : dev == "2" ? 2 : 0;
    if (levels == 0) {
      std::cerr << "--development-levels takes 1 or 2\n";
      return 2;
    }
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "pulse-" + only));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string group_dir = ctx.value().group_dir(), token = ctx.value().token();
  Rows rows;
  rows.ctx = &ctx.value();
  if (only == "reference") {
    RunFamily(rows, {"pulse.reference_qualified.wind"}, [&] { ReferenceRow(rows, Eq::wind); });
    RunFamily(rows, {"pulse.reference_qualified.hydrostatic"}, [&] { ReferenceRow(rows, Eq::hydrostatic); });
  } else if (only == "energy") {
    RunFamily(rows, {"quiet.pulse.injected_energy"}, [&] { EnergyRow(rows); });
  } else if (only == "difference") {
    RunFamily(rows, {}, [&] { DifferenceRows(rows, group_dir, token); });
  } else {
    Eq e = Eq::wind;
    bool subtract = true;
    if (only == "wind-subtracted") {
    } else if (only == "wind-plain") {
      subtract = false;
    } else if (only == "hydrostatic-subtracted") {
      e = Eq::hydrostatic;
    } else if (only == "hydrostatic-plain") {
      e = Eq::hydrostatic;
      subtract = false;
    } else {
      std::cerr << "unknown family '" << only << "'\n";
      return 2;
    }
    const FamilyNames n = NamesOf(e, subtract);
    std::vector<std::string> names = {n.response, n.order};
    if (e == Eq::wind && subtract) names.push_back("quiet.fault.perturbed_reference");
    if (e == Eq::wind && !subtract) {
      names.push_back("wind.plain.order");
      names.push_back("boundary.outer_extension");
    }
    if (e == Eq::hydrostatic && !subtract) names.push_back("hydrostatic.plain.order");
    if (levels < 3) names.clear();  // development: no row is owed
    RunFamily(rows, names, [&] { RunFamilyBody(rows, e, subtract, levels, group_dir, token); });
    if (levels < 3) return 3;
  }
  return rows.not_pass ? 1 : 0;
}
