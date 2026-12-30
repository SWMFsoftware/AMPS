// apps/run.cpp -- amhd-run: offline driver.  This file holds the command
// line and the planar path; the spherical-meridian path of part 2, stage A,
// is apps/run_meridian.cpp.
//
//   amhd-run --input DECK --output DIR
//            [--max-outputs N] [--restart BUNDLE --restart-identity HEX]
//            [--compare-columns] [--grid PRxPTHETA]
//
// The deck is a strict key=value file (proposal Appendix B1, parser in
// src/config.cpp).  Its `problem` selects the path and the deck schema:
//   planar-step, planar-piston     the planar pack of part 1 (below);
//   the stage A meridian problems  Run::MeridianProblems(), run_meridian.cpp;
//   solar-cap-1                    the cap of part 2, stage B, run_solar.cpp;
//                                  only in a build with the solar packs
//                                  (AMHD_SOLAR=ON).
// Every other problem is refused with exit status 2 ("unsupported"), and so
// is a geometry that does not belong to the problem.  --max-outputs,
// --restart and --restart-identity exist for the two-dimensional paths only,
// --compare-columns for the cap path only.  DIR must not exist: no run
// overwrites an earlier result.
//
// Several processes (EXPERIMENTAL; DECISIONS.md items 65 and 79).  Built with
// AMHD_MPI=1 this is an MPI program:
//   mpirun -np N amhd-run --input DECK --output DIR [--grid PRxPTHETA] ...
// The two-dimensional paths then cut the mesh into PR parts in radius and
// PTHETA in angle, one piece for each process; processes beyond the pieces
// wait.  Without --grid: radial slabs, one for each process, as many as the
// mesh allows.  The planar path runs on one process.  The root process alone
// reads the deck and the bundle, writes the files and prints; its command line
// counts.  Every process ends with the same exit status.  Such runs are
// development evidence and qualify nothing.  A program built without MPI
// refuses --grid.
//
// Outputs in DIR (planar path):
//   input.txt       verbatim input bytes
//   resolved.txt    canonical resolved deck (all keys, defaults included)
//   manifest.txt    SHA-256 of input, resolved deck and executable; mu0;
//                   face solver name and description; stage-flux
//                   correction name, description and counters ("none"
//                   without one); whether the initial data contain a shock
//                   jump and the limitation label that goes with it
//                   (DECISIONS.md item 20, term 5); for planar-piston the
//                   ramp time that the answer was taken from and the status
//                   of that rule; library scope; exit classification
//   series.tsv      one row per output time: steps, rejected attempts,
//                   solver fallbacks (HLLD->HLL), ledger residuals, wall
//                   work, positions
//   profile_<k>.tsv cell-centre primitives at output k (SI)
//
// Exit status: 0 success; 1 physical/numerical refusal during evolution
// (state at the last accepted step is written); 2 invalid or unsupported
// input; 3 the system refused a resource: a file-system failure, an output
// directory that exists, or memory that ran out (see main).
#ifdef AMHD_MPI_ENABLED
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <memory>
#include <new>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/sha256.hpp"
#ifdef AMHD_MPI_ENABLED
#include "amps_mhd/mpi_process_group.hpp"
#endif
#include "run_shared.hpp"

using namespace AMPS::MHD;
using Run::Fail;

namespace {

// The white space that the strict parser removes around a line, a key and a
// value (IsAsciiSpace in src/config.cpp): space, tab, line feed, vertical
// tab, form feed and carriage return.
constexpr char kDeckSpace[] = " \t\n\v\f\r";

// `text` without the deck white space at its two ends.
std::string TrimDeckSpace(const std::string& text) {
  const std::size_t first = text.find_first_not_of(kDeckSpace);
  if (first == std::string::npos) return std::string();
  return text.substr(first, text.find_last_not_of(kDeckSpace) - first + 1);
}

// Find the value of `problem=` by a plain scan, only to choose which strict
// schema to apply; the strict parse below re-validates everything.  Lines,
// comments, keys and values are separated exactly as the strict parser
// separates them, so that a `problem` line it accepts selects the same
// problem here.  Of several `problem` lines the last one is returned; the
// strict parser then refuses the duplicate.
std::string PeekProblem(const std::string& text) {
  std::istringstream is(text);
  std::string raw, found;
  while (std::getline(is, raw)) {
    const std::string line = TrimDeckSpace(raw);
    if (line.empty() || line[0] == '#') continue;
    const std::size_t eq = line.find('=');
    if (eq == std::string::npos) continue;
    if (TrimDeckSpace(line.substr(0, eq)) != "problem") continue;
    found = TrimDeckSpace(line.substr(eq + 1));
  }
  return found;
}

Result<ConfigSchema> MakeSchema(const std::string& problem) {
  ConfigSchema c;
  std::vector<Status> st;
  st.push_back(c.AddEnumeration("schema", {"amhd-run-1"}));
  st.push_back(c.AddString("problem"));
  st.push_back(c.AddEnumeration("geometry", {"planar"}));
  st.push_back(c.AddEnumeration("frame", {"controlled-inertial"}));
  st.push_back(c.AddCount("cells", "", {1, 10000000}));
  st.push_back(c.AddReal("length_m", "_m", RealRange::Positive()));
  st.push_back(c.AddReal("gamma", "", RealRange::Make(1.0, false, 10.0, true)));
  // Every solver registered when the schema is built is a valid token, so a
  // solver added to the registry needs no change here (face_solver.hpp).
  st.push_back(c.AddEnumeration("solver", FaceSolverRegistry::Global().Names(), std::string("hlld")));
  // Optional stage-flux correction (flux_correction.hpp); "none" by default.
  // Every registered correction is a valid token.
  st.push_back(c.AddEnumeration("flux_correction", FluxCorrectionRegistry::Global().Names(), std::string("none")));
  st.push_back(c.AddEnumeration("reconstruction", {"constant", "mc"}, std::string("mc")));
  st.push_back(c.AddEnumeration("integrator", {"euler", "ssprk2"}, std::string("ssprk2")));
  st.push_back(c.AddEnumeration("timestep", {"cellwise", "global"}, std::string("cellwise")));
  st.push_back(c.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true), 0.35));
  st.push_back(c.AddCount("max_halvings", "", {0, 60}, 8));
  st.push_back(c.AddReal("start_s", "_s", RealRange::Closed(0.0, 0.0), 0.0));
  st.push_back(c.AddReal("stop_s", "_s", RealRange::Positive()));
  st.push_back(c.AddReal("output_stride_s", "_s", RealRange::Positive()));
  if (problem == "planar-step") {
    st.push_back(c.AddReal("bx_T", "_T", RealRange::Any()));
    st.push_back(c.AddReal("jump_m", "_m", RealRange::NonNegative()));
    for (const char* side : {"left", "right"}) {
      const std::string s = side;
      st.push_back(c.AddReal(s + "_rho_kg_m3", "_kg_m3", RealRange::Positive()));
      st.push_back(c.AddReal(s + "_p_Pa", "_Pa", RealRange::Positive()));
      st.push_back(c.AddReal(s + "_vx_m_s", "_m_s", RealRange::Any()));
      st.push_back(c.AddReal(s + "_vy_m_s", "_m_s", RealRange::Any()));
      st.push_back(c.AddReal(s + "_vz_m_s", "_m_s", RealRange::Any()));
      st.push_back(c.AddReal(s + "_by_T", "_T", RealRange::Any()));
      st.push_back(c.AddReal(s + "_bz_T", "_T", RealRange::Any()));
    }
  } else if (problem == "planar-piston") {
    st.push_back(c.AddReal("rho1_kg_m3", "_kg_m3", RealRange::Positive()));
    st.push_back(c.AddReal("a1_m_s", "_m_s", RealRange::Positive()));
    st.push_back(c.AddReal("piston_speed_m_s", "_m_s", RealRange::Positive()));
    st.push_back(c.AddReal("bn_T", "_T", RealRange::Any()));
    st.push_back(c.AddReal("ramp_s", "_s", RealRange::NonNegative()));
  }
  for (const auto& s : st)
    if (!s.ok()) return s.error();
  return c;
}

// ---------------------------------------------------------------------------
// Class of the initial data (DECISIONS.md item 20, term 5)
// ---------------------------------------------------------------------------
// Whether the initial data of a planar problem contain a shock jump.  The
// scope rule is DECISIONS.md item 19: "The qualified scope is smoothly driven
// shocks and contacts.  A shock started from a jump in the initial data is
// outside it."
//
// planar-step: two constant states meet at `jump_m`.  The answer is "no" when
// the states are equal and when they differ in density alone, which is the
// contact that item 19 keeps inside the scope.  Every other difference is
// answered "yes" without solving the Riemann problem, so a step that opens
// into rarefactions only is labelled as well: the label may be carried
// without need, it is never omitted.  (The normal field is shared by both
// states by construction.)
bool StepContainsShockJump(const Planar::StepProblem& p) {
  const Primitive& l = p.left;
  const Primitive& r = p.right;
  const bool density_alone = l.p == r.p && l.v.x == r.v.x && l.v.y == r.v.y && l.v.z == r.v.z && l.B.y == r.B.y &&
                             l.B.z == r.B.z;
  return !density_alone;
}

// planar-piston: gas at rest in front of a wall.  Without a ramp the wall
// speed jumps to its final value at the first instant (the sudden start);
// with a ramp the wall speed rises continuously.
//
// RULE OF DECISIONS.md item 29 (owner's decision, 20 December 2026): every
// planar-piston run carries a label until a threshold for the ramp time is
// set.
//   ramp_s = 0   the sudden start: a jump, with the label of item 19;
//   ramp_s > 0   `unclassified`, with the label kLimitationUnclassifiedRamp.
// Why no positive ramp is recorded as "no jump": a ramp far shorter than the
// time the gas needs to respond starts what is in effect a shock from a
// jump.  Measured example: with ramp_s = 1e-9 s in the deck
// examples/planar-piston-ramp.in, every value of the four profiles agrees
// with the sudden start to better than 1e-9 of the largest value of its
// column.  How long a ramp must be before the shock counts as smoothly
// driven is a decision about the qualified scope (item 19) and belongs to
// its owner; no threshold is invented here.  The qualified smooth piston of
// proposal section 9.3 is therefore labelled too: the label states that the
// question is open, not that the run is outside the scope.  The manifest of
// every planar-piston run also records the ramp time itself and the rule in
// force (the function PistonManifestLines below), so that each run can be
// judged afterwards.
Run::InitialDataClass PistonInitialDataClass(const Planar::PistonProblem& p) {
  return p.ramp_s <= 0.0 ? Run::InitialDataClass::jump : Run::InitialDataClass::unclassified;
}

// Value of the manifest key `piston_ramp_rule`: the rule above.  It changes
// when the owner sets a threshold.
constexpr char kPistonRampRule[] = "every-run-labelled";

// The two manifest lines that only planar-piston runs carry, each
// LF-terminated: the ramp time [s] with 17 significant digits (the binary64
// value, round trip exact) and the name of the rule that turned it into
// `initial_data_contain_shock_jump`.
std::string PistonManifestLines(const Planar::PistonProblem& p) {
  char ramp[40];
  std::snprintf(ramp, sizeof ramp, "%.17g", p.ramp_s);
  return std::string("piston_ramp_s=") + ramp + "\npiston_ramp_rule=" + kPistonRampRule + "\n";
}

// ---------------------------------------------------------------------------
// Command line
// ---------------------------------------------------------------------------
constexpr char kUsage[] =
    "usage: amhd-run --input DECK --output DIR [--max-outputs N] [--restart BUNDLE --restart-identity HEX] "
#ifdef AMHD_MPI_ENABLED
    "[--compare-columns] [--grid PRxPTHETA]";
#else
    "[--compare-columns]";
#endif
// The one option that takes no value.
constexpr char kCompareColumns[] = "--compare-columns";
constexpr char kGrid[] = "--grid";

// The value of --max-outputs: a decimal count 1 .. Run::kMaxOutputs without
// sign or leading zero.  Returns 0 for anything else.
std::uint64_t ParseMaxOutputs(const std::string& text) {
  if (text.empty() || text[0] == '0') return 0;
  std::uint64_t value = 0;
  for (char ch : text) {
    if (ch < '0' || ch > '9') return 0;
    value = 10 * value + static_cast<std::uint64_t>(ch - '0');
    if (static_cast<double>(value) > Run::kMaxOutputs) return 0;  // also keeps `value` from overflowing
  }
  return value;
}

// "PRxPTHETA", two counts from 1 to 9999 without a sign or a leading zero.
bool ParseGrid(const std::string& text, int* pr, int* ptheta) {
  const auto count = [](const std::string& digits) {
    if (digits.empty() || digits.size() > 4 || digits[0] == '0') return 0;
    int value = 0;
    for (char ch : digits) {
      if (ch < '0' || ch > '9') return 0;
      value = 10 * value + (ch - '0');
    }
    return value;
  };
  const std::size_t x = text.find('x');
  if (x == std::string::npos) return false;
  *pr = count(text.substr(0, x));
  *ptheta = count(text.substr(x + 1));
  return *pr > 0 && *ptheta > 0;
}

// Every option but --compare-columns takes one value; each may be given
// once.  Returns "" on success and the complaint otherwise.
std::string ParseArguments(const std::vector<std::string>& words, Run::Arguments* args) {
  if (words.empty()) return kUsage;
  for (std::size_t i = 0; i < words.size(); i += 2) {
    const std::string& k = words[i];
    if (k == kCompareColumns) {
      if (args->compare_columns) return "option " + k + " given twice";
      args->compare_columns = true;
      --i;  // this option has no value: the next option follows it directly
      continue;
    }
    if (i + 1 >= words.size()) return kUsage;
    const std::string& v = words[i + 1];
    if (v.empty()) return "option " + k + " needs a value";
    if (k == kGrid) {
      if (!args->processes) return "--grid needs an amhd-run that was built with MPI (AMHD_MPI=1); this one runs in one process";
      if (args->grid_r != 0) return "option " + k + " given twice";
      if (!ParseGrid(v, &args->grid_r, &args->grid_theta))
        return "--grid needs PRxPTHETA, two counts from 1 to 9999, e.g. 4x2; it is '" + v + "'";
      continue;
    }
    if (k == "--max-outputs") {
      if (args->max_outputs != 0) return "option " + k + " given twice";
      args->max_outputs = ParseMaxOutputs(v);
      if (args->max_outputs == 0)
        return "--max-outputs needs a count from 1 to " + std::to_string(static_cast<int>(Run::kMaxOutputs));
      continue;
    }
    std::string* target = k == "--input"              ? &args->input
                          : k == "--output"           ? &args->output
                          : k == "--restart"          ? &args->restart
                          : k == "--restart-identity" ? &args->restart_identity
                                                      : nullptr;
    if (target == nullptr) return "unknown option " + k;
    if (!target->empty()) return "option " + k + " given twice";
    *target = v;
  }
  if (args->input.empty() || args->output.empty()) return kUsage;
  return std::string();
}

// The program proper.  A failed allocation leaves it as std::bad_alloc; see main.
// `words`: the command line without the program's name.  `args` comes with the
// processes of the run.
int Main(const std::vector<std::string>& words, Run::Arguments args) {
  const std::string complaint = ParseArguments(words, &args);
  if (!complaint.empty()) return Fail(2, complaint);
  const std::string& input = args.input;
  const std::string& output = args.output;
  ProcessGroup* const group = args.processes.get();
  std::string text;
  const int unread = Run::OnRoot(group, [&] {
    std::ifstream in(input, std::ios::binary);
    if (!in) return Fail(3, "cannot read " + input);
    std::ostringstream buf;
    buf << in.rdbuf();
    text = buf.str();
    return 0;
  });
  if (unread != 0) return unread;
  BroadcastText(group, 0, &text);

  const std::string problem = PeekProblem(text);
  // The problem selects the path; each path applies its own strict schema,
  // which admits only the geometry of that path.
#if AMHD_SOLAR_ENABLED
  // The cap of stage B exists only in a build with the solar packs.
  if (Run::IsSolarProblem(problem)) return Run::RunSolar(text, problem, args);
#endif
  if (Run::IsMeridianProblem(problem)) {
    if (args.compare_columns) return Fail(2, std::string(kCompareColumns) + " exists for the problem solar-cap-1 only");
    return Run::RunMeridian(text, problem, args);
  }
  if (!Planar::CheckAllowed(problem).ok()) {
    std::string enabled;
    for (const std::string& name : Planar::AllowedProblems()) enabled += (enabled.empty() ? "" : ", ") + name;
    for (const std::string& name : Run::MeridianProblems()) enabled += ", " + name;
#if AMHD_SOLAR_ENABLED
    for (const std::string& name : Run::SolarProblems()) enabled += ", " + name;
#endif
    return Fail(2, MakeError(Code::unsupported, "amhd-run", "problem '" + problem + "' is not enabled; enabled: " + enabled)
                       .Describe());
  }
  if (args.compare_columns) return Fail(2, std::string(kCompareColumns) + " exists for the problem solar-cap-1 only");
  if (!args.restart.empty() || !args.restart_identity.empty() || args.max_outputs != 0)
    return Fail(2, "--max-outputs, --restart and --restart-identity exist for the spherical-meridian problems only");
  if (args.grid_r != 0) return Fail(2, std::string(kGrid) + " exists for the two-dimensional problems only");
  if (group != nullptr && group->size() > 1)
    return Fail(2, "the planar problems run on one process; this run has " + std::to_string(group->size()));
  auto schema = MakeSchema(problem);
  if (!schema.ok()) return Fail(2, schema.error().Describe());
  auto cfg = ParseConfig(text, schema.value());
  if (!cfg.ok()) return Fail(2, cfg.error().Describe());
  const ParsedConfig& d = cfg.value();
  auto R = [&](const std::string& k) { return d.GetReal(k).value(); };

  PlanarConfig pc;
  PlanarCells cells;
  const int n = static_cast<int>(d.GetCount("cells").value());
  const double gamma = R("gamma");
  Run::InitialDataClass data_class = Run::InitialDataClass::no_jump;  // class of the initial data, set by the problem below
  std::string piston_manifest_lines;  // planar-piston only: what the answer was taken from
  if (problem == "planar-step") {
    Planar::StepProblem p;
    p.Bx_T = R("bx_T");
    p.length_m = R("length_m");
    p.x0_m = R("jump_m");
    if (p.x0_m > p.length_m) return Fail(2, "jump_m lies outside the domain");
    for (int side = 0; side < 2; ++side) {
      const std::string s = side ? "right" : "left";
      Primitive& q = side ? p.right : p.left;
      q.rho = R(s + "_rho_kg_m3");
      q.p = R(s + "_p_Pa");
      q.v = {R(s + "_vx_m_s"), R(s + "_vy_m_s"), R(s + "_vz_m_s")};
      q.B = {p.Bx_T, R(s + "_by_T"), R(s + "_bz_T")};
    }
    data_class = Run::ClassOfJump(StepContainsShockJump(p));
    pc = Planar::StepConfig(p, n, gamma, kMu0);
    cells = Planar::StepCells(p, p.x0_m, n, gamma, kMu0);
  } else {
    Planar::PistonProblem p;
    p.rho1_kg_m3 = R("rho1_kg_m3");
    p.a1_m_s = R("a1_m_s");
    p.U_m_s = R("piston_speed_m_s");
    p.Bn_T = R("bn_T");
    p.ramp_s = R("ramp_s");
    p.length_m = R("length_m");
    p.gamma = gamma;
    data_class = PistonInitialDataClass(p);
    piston_manifest_lines = PistonManifestLines(p);
    pc = Planar::PistonConfig(p, n, kMu0);
    cells = Planar::PistonCells(p, n, kMu0);
  }
  {
    // The token was validated against the registry names; the lookup cannot
    // fail unless the registry changed in between, which is reported.
    auto solver = FindFaceSolver(d.GetEnumeration("solver").value());
    if (!solver.ok()) return Fail(2, solver.error().Describe());
    pc.solver = solver.value();
    auto correction = FindFluxCorrection(d.GetEnumeration("flux_correction").value());
    if (!correction.ok()) return Fail(2, correction.error().Describe());
    pc.flux_correction = correction.value();  // null for "none"
  }
  pc.reconstruction = d.GetEnumeration("reconstruction").value() == "mc" ? Reconstruction::mc : Reconstruction::constant;
  pc.integrator = d.GetEnumeration("integrator").value() == "euler" ? Integrator::euler : Integrator::ssprk2;
  pc.timestep = d.GetEnumeration("timestep").value() == "global" ? TimestepRule::global : TimestepRule::cellwise;
  pc.cfl = R("cfl");
  pc.max_halvings = static_cast<int>(d.GetCount("max_halvings").value());
  const double stop = R("stop_s"), stride = R("output_stride_s");
  // Output times k * stride (k = 1, 2, ...) and stop; all become exact knots.
  // The number of profiles is bounded (each is a full-column file).
  const Result<std::vector<double>> schedule = Run::OutputTimes(stop, stride);
  if (!schedule.ok()) return Fail(2, schedule.error().Describe());
  const std::vector<double>& outputs = schedule.value();
  for (double t : outputs) pc.knots_s.push_back(t);
  std::sort(pc.knots_s.begin(), pc.knots_s.end());
  pc.knots_s.erase(std::unique(pc.knots_s.begin(), pc.knots_s.end()), pc.knots_s.end());
  auto col = PlanarColumn::Create(pc, cells);
  if (!col.ok()) return Fail(2, col.error().Describe());

  // Exclusive creation: an existing directory or file of that name is the
  // refusal, with the reason of the operating system in the message.
  const Status created = Run::CreateOutputDirectory(output);
  if (!created.ok()) return Fail(3, created.error().Describe());
  // Every file is checked after writing; a failed write is exit status 3.
  {
    std::ofstream in_copy(output + "/input.txt", std::ios::binary);
    in_copy << text;
    std::ofstream resolved(output + "/resolved.txt");
    resolved << d.canonical_text();
    if (!in_copy.flush() || !resolved.flush()) return Fail(3, "cannot write input copies in " + output);
  }
  auto id = ExecutableIdentity();

  std::ofstream series(output + "/series.tsv");
  series << "t_s\taccepted_steps\trejected_attempts\tsolver_fallbacks\tslope_reductions\tleft_position_m\twall_work_J_m2";
  for (int k = 0; k < kComponents; ++k) series << "\tresidual_" << ComponentName(k);
  series << "\tmin_internal_fraction\n";
  int code = 0;
  std::string failure;
  int index = 0;
  for (double t : outputs) {
    Status s = col.value().AdvanceTo(t);
    const PlanarColumn& c = col.value();
    char line[64];
    std::snprintf(line, sizeof line, "%.17g", c.time());
    series << line << '\t' << c.diagnostics().accepted_steps << '\t' << c.diagnostics().rejected_attempts << '\t'
           << c.diagnostics().solver_fallbacks << '\t' << c.diagnostics().slope_reductions;
    std::snprintf(line, sizeof line, "\t%.17g\t%.17g", c.left_position_m(), c.wall_work_J_m2());
    series << line;
    for (int k = 0; k < kComponents; ++k) {
      std::snprintf(line, sizeof line, "\t%.17g", c.ledger()[k].residual());
      series << line;
    }
    std::snprintf(line, sizeof line, "\t%.17g\n", c.diagnostics().min_internal_energy_fraction);
    series << line;
    std::ofstream prof(output + "/profile_" + std::to_string(index++) + ".tsv");
    std::snprintf(line, sizeof line, "%.17g", c.time());
    prof << "# t_s=" << line << "\nx_m\trho_kg_m3\tp_Pa\tvx_m_s\tvy_m_s\tvz_m_s\tbx_T\tby_T\tbz_T\n";
    for (int i = 0; i < c.config().cells; ++i) {
      auto q = c.primitive(i);
      if (!q.ok()) continue;
      const Primitive& p = q.value();
      std::snprintf(line, sizeof line, "%.17g", c.cell_center_m(i));
      prof << line;
      for (double v : {p.rho, p.p, p.v.x, p.v.y, p.v.z, c.config().Bx_T, p.B.y, p.B.z}) {
        std::snprintf(line, sizeof line, "\t%.17g", v);
        prof << line;
      }
      prof << '\n';
    }
    if (!prof.flush() || !series.flush()) return Fail(3, "cannot write output files in " + output);
    if (!s.ok()) {
      code = 1;
      failure = s.error().Describe();
      break;
    }
  }
  std::ofstream man(output + "/manifest.txt");
  man << "schema=" << Run::kManifestSchema << "\nproblem=" << problem << "\ninput_sha256=" << d.input_sha256()
      << "\nresolved_sha256=" << d.canonical_sha256()
      << "\nexecutable=" << (id.ok() ? id.value().first : "unknown")
      << "\nexecutable_sha256=" << (id.ok() ? id.value().second : "unknown") << "\nmu0_H_m=" << Run::kMu0ManifestText
      << "\nsolver=" << pc.solver->Name() << "\nsolver_description=" << pc.solver->Description()
      << "\nflux_correction=" << (pc.flux_correction ? pc.flux_correction->Name() : std::string("none"))
      << "\nflux_correction_description="
      << (pc.flux_correction ? pc.flux_correction->Description() : std::string("no stage-flux correction"))
      << "\nflux_correction_layers_corrected=" << col.value().diagnostics().correction.layers_corrected
      << "\nflux_correction_faces_corrected=" << col.value().diagnostics().correction.faces_corrected << '\n'
      << Run::InitialDataManifestLines(data_class) << piston_manifest_lines
      << "scope=planar pack only (owner decision 01, part 1, 2026-12-18); serial; offline"
      << "\nexit_status=" << code << "\nfailure=" << failure << '\n';
  if (!man.flush()) return Fail(3, "cannot write manifest in " + output);
  if (code) Run::Say("evolution refused: " + failure);
  return code;
}

// Printed when memory runs out.  A fixed text written with fputs: nothing
// may be allocated while it is reported.
constexpr char kOutOfMemoryMessage[] =
    "amhd-run: out of memory (std::bad_alloc): the run needs more memory than the system provides; "
    "nothing further was written\n";

}  // namespace

// Both paths run inside one handler for std::bad_alloc.  The library reports
// every expected refusal through Status and Result<T> (status.hpp) and does
// not catch a failed allocation; without this handler an oversized deck
// ended in std::terminate and an abort signal instead of an exit status.
// No other exception is caught: one would be a programming error and must
// not be turned into an ordinary exit status.
// Exit status 3: the system refused a resource.  Both paths allocate the
// storage of the run (mesh and solver, or the planar column) before they
// create the output directory, so a deck that is too large for the machine
// leaves no output directory.  If memory runs out later, during the
// evolution, the directory keeps what was complete at that moment and has no
// manifest, exactly as after a failed write; nothing is removed.
#ifdef AMHD_MPI_ENABLED
int main(int argc, char** argv) {
  // Only this thread calls MPI (the reader of the archive starts others).
  int provided = MPI_THREAD_SINGLE;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  int code = Run::kExitFileSystem;
  // Declared here, so that it outlives everything that uses it: its end is a
  // call that all processes make together, which must not happen while an
  // exception leaves the block below in one of them.
  std::shared_ptr<ProcessGroup> processes;
  try {
    const Result<std::shared_ptr<ProcessGroup>> made = MakeMpiProcessGroup(MPI_COMM_WORLD);
    if (!made.ok() || provided < MPI_THREAD_FUNNELED) {
      Fail(code, made.ok() ? "the MPI library does not support MPI_THREAD_FUNNELED" : made.error().Describe());
      MPI_Abort(MPI_COMM_WORLD, code);
    }
    processes = made.value();
    Run::Arguments args;
    args.processes = processes;
    ProcessGroup& group = *processes;
    Run::Speaks() = group.root();
    args.mpi_library = MpiLibraryVersion();
    std::vector<char> hosts(static_cast<std::size_t>(group.size()) * MPI_MAX_PROCESSOR_NAME, '\0');
    const std::string host = MpiProcessorName();
    std::copy_n(host.begin(), std::min<std::size_t>(host.size(), MPI_MAX_PROCESSOR_NAME - 1),
                hosts.begin() + static_cast<std::ptrdiff_t>(group.rank()) * MPI_MAX_PROCESSOR_NAME);
    group.ShareWithAll(hosts.data(), MPI_MAX_PROCESSOR_NAME, group.size());
    for (int n = 0; n < group.size(); ++n)
      args.mpi_hosts += (n == 0 ? "" : ",") + std::string(hosts.data() + static_cast<std::size_t>(n) * MPI_MAX_PROCESSOR_NAME);
    // The command line of the root counts: MPI may start each process with
    // its own.
    std::vector<std::string> words(argv + std::min(argc, 1), argv + argc);
    std::int64_t count = static_cast<std::int64_t>(words.size());
    group.Broadcast(0, &count, sizeof count);
    words.resize(static_cast<std::size_t>(count));
    for (std::string& word : words) BroadcastText(&group, 0, &word);
    code = Main(words, std::move(args));
  } catch (const std::bad_alloc&) {
    // The other processes may be waiting for this one: all end here.
    std::fputs(kOutOfMemoryMessage, stderr);
    MPI_Abort(MPI_COMM_WORLD, Run::kExitFileSystem);
  }
  processes.reset();
  MPI_Finalize();
  return code;
}
#else
int main(int argc, char** argv) {
  try {
    return Main(std::vector<std::string>(argv + std::min(argc, 1), argv + argc), Run::Arguments());
  } catch (const std::bad_alloc&) {
    std::fputs(kOutOfMemoryMessage, stderr);
    return Run::kExitFileSystem;
  }
}
#endif
