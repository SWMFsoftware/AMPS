// apps/run_meridian.cpp -- the spherical-meridian path of amhd-run (part 2,
// stage A; DECISIONS.md items 20-22).  STATUS: stage A, EXPERIMENTAL.
//
// A deck whose `problem` is one of the stage A problems runs MeridianSolver
// on a spherical-meridian mesh.  The problems are the non-solar packs of
// amps_mhd/problems/meridian.hpp:
//
//   magnetic-ring-1                 the frozen profile of Appendix B2.  The
//                                   named problem supplies every constant;
//                                   the deck chooses the cell counts, the
//                                   numerical method and the output stride.
//   axial_wave/uniform-axial-field  the four problems of the pack
//   axial_wave/rest-gas             `axial_wave`, selected by the name the
//   axial_wave/torsional-wave       pack itself gives them
//   axial_wave/flux-loop            (MeridianProblem::Name()); the deck
//                                   states the mesh and every parameter.
//
// PROPOSED: the four axial_wave tokens are enabled HERE, by the list in
// MeridianProblems() below.  The pack's own allowlist
// (Meridian::AllowedProblems()) names only the versioned profile
// magnetic-ring-1; whether the four belong in it is the pack owner's
// decision.
//
// Deck keys (schema amhd-run-1; strict parser of src/config.cpp: an unknown
// key, a missing key, a unit mismatch or a value outside its range is
// refused).  "ring" = magnetic-ring-1, "axial" = the four axial_wave
// problems.  A key marked "fixed" is listed in the resolved deck with the
// value of the named profile, and a deck that states another value is
// refused.
//
//   schema            amhd-run-1
//   problem           one of the five tokens above
//   geometry          spherical-axisymmetric
//   frame             controlled-inertial
//   nr, ntheta        cells along r and theta, 2 .. 2^20 each, and at most
//                     kMaxCells = 2^24 cells in all (nr * ntheta)
//   r_min_m, r_max_m  radial range [m], 0 < r_min < r_max; ring: fixed 1, 2
//   r_spacing         uniform | log (default uniform); ring: fixed uniform
//   theta_min_rad,    angular range [rad], 0 <= min < max <= pi, defaults 0
//   theta_max_rad     and pi (the full shell); ring: fixed 0 and pi
//   gamma             ratio of specific heats, (1, 10]; ring: fixed 5/3
//   solver            a registered face solver (default hlld)
//   reconstruction    constant | mc (default mc): order 1 or 2
//   integrator        ssprk2 (the only one the solver has)
//   cfl               (0, 1], default 0.35
//   max_halvings      0 .. 30, default 8
//   start_s           0 (fixed)
//   stop_s            stop time [s], > 0; ring: fixed 0.1 r0 / sqrt(a^2 + v_A^2)
//   output_stride_s   output stride [s], > 0; ring: default stop_s
//   rho_kg_m3         density [kg m^-3], > 0; ring: fixed 1
//   sound_m_s         sound speed a [m s^-1], > 0; ring: fixed 1.5
//   alfven_m_s        Alfven speed v_A [m s^-1], > 0 (uniform-axial-field,
//                     torsional-wave); ring: fixed 1
//   wave_amplitude    torsional-wave: v_phi / v_A at R = r_max_m, either sign
//   wavenumber_rad_m  torsional-wave: wavenumber along z [rad m^-1], > 0
//   loop_amplitude_Wb, loop_axis_distance_m (>= 0), loop_height_m,
//   loop_radius_m (> 0), loop_exponent (3 .. 16), loop_speed_m_s
//                     flux-loop: amplitude A, centre (R_0, z_0), support
//                     radius a, exponent m and translation speed v_z of
//                     amps_mhd/problems/meridian.hpp
//   r0_m, ring_amplitude, ring_axis_distance_m, ring_height_m, ring_sigma_m
//                     ring only, all fixed: 1 m, 0.2, 1.4 m, 0.5 m, 0.04 m
//
// What the deck cannot choose (derived, and recorded in the manifest):
//   * boundaries: both radial boundaries are `exterior` (the problem's own
//     analytic state); an angular boundary is `axis` exactly when its face
//     lies on the polar axis and `exterior` otherwise.  A boundary that is
//     not on the axis but closer to it than one angular cell width is
//     `exterior` too, and the program says so in one line on the error
//     stream (it is probably a mistyped 0 or pi);
//   * no passive tags, no equilibrium subtraction;
//   * the flux loop is the kinematic induction problem: the fluid is held
//     fixed (MeridianOptions::freeze_fluid), as its pack requires;
//   * mu0 is kMu0.
//
// Outputs in DIR (all times in seconds since the start, SI throughout):
//   input.txt       verbatim input bytes
//   resolved.txt    canonical resolved deck
//   series.tsv      one row per output time reached: counters, the smallest
//                   density and pressure, and the residual and scale of every
//                   conservation ledger line
//   restart/NNNNN/  one sealed bundle `amhd-restart-1` per output (and number
//                   00000 for the initial state): the complete accepted
//                   generation, see amps_mhd/meridian_output.hpp
//   restart/refused/  only after a refusal during evolution: the same kind of
//                   bundle for the last accepted state, which lies at or
//                   after the last output reached and keeps the reason of
//                   the rejected candidate.  It is evidence: the bundle is
//                   marked `resumable=false` and a resume from it is refused,
//                   also when the refusal came on the first step after an
//                   output and the clock of the record is that output time.
//   restart.tsv     one row per bundle written, with a first column that is
//                   unique in the file: the number of outputs reached for a
//                   bundle taken at an output, the word `refused` for the
//                   bundle restart/refused; then time, directory, identity
//   manifest.txt    identities, method, the class of the initial data and
//                   its limitation label, how far the run got
// No series archive `amhd-series-1` is written (see kSeriesArchiveReason).
//
// Resuming: `--restart BUNDLE --restart-identity HEX` continues the run of
// that bundle with the SAME deck and the SAME executable into a NEW output
// directory; anything else is refused (exit status 2), and so is an output
// directory at or below BUNDLE (a sealed bundle is never written into).
// `--max-outputs N` stops a run cleanly after N outputs.  One process, fixed
// order of operations: the resumed run repeats the uninterrupted one bit for
// bit.  LIMIT OF THAT STATEMENT: the identity that is compared covers the
// executable file, not the shared libraries it loads (the C mathematical
// library and the C++ runtime are linked dynamically).  A resume on a host
// whose shared mathematical library differs passes every check and need not
// be bitwise identical (amps_mhd/meridian_output.hpp, "What bit for bit
// covers").
//
// Several processes (a program built with AMHD_MPI=1; EXPERIMENTAL): head of
// apps/run.cpp.  The files are those of the run in one process, but for the
// last digits of the ledger columns and what the manifest and the key
// `partition` of the bundles say about the processes.  A bundle can be
// continued on any number of processes, with any grid.
//
// Exit status: apps/run_shared.hpp.  After a refusal during evolution (1)
// the series row and the bundle restart/refused of the last accepted step
// are written and the manifest carries the reason.  Memory that runs out is
// exit status 3 (apps/run.cpp, main).
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <system_error>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/state.hpp"
#include "run_shared.hpp"

namespace AMPS::MHD::Run {
namespace {

// ---- deck tokens ---------------------------------------------------------------
constexpr char kGeometry[] = "spherical-axisymmetric";
// The named profile of Appendix B2 (Meridian::AllowedProblems()).
constexpr char kRing[] = "magnetic-ring-1";
// The problems of the pack `axial_wave`, under the pack's own names.
constexpr char kUniformField[] = "axial_wave/uniform-axial-field";
constexpr char kRestGas[] = "axial_wave/rest-gas";
constexpr char kTorsionalWave[] = "axial_wave/torsional-wave";
constexpr char kFluxLoop[] = "axial_wave/flux-loop";

// ---- limits and defaults of the numerical method --------------------------------
// The solver needs two cells in each direction and accepts 0..30 halvings
// (MeridianSolver::Create); the defaults are those of Appendix B1.
constexpr std::uint64_t kMinCells = 2;
constexpr std::uint64_t kMaxHalvingsLimit = 30;
constexpr std::uint64_t kDefaultMaxHalvings = 8;
constexpr double kDefaultCfl = 0.35;
constexpr double kMaxGamma = 10.0;  // as in the planar path
constexpr std::uint64_t kMinLoopExponent = 3, kMaxLoopExponent = 16;  // Meridian::MakeFluxLoop

// Why this path writes no series archive.  Recorded in every manifest.
constexpr char kSeriesArchiveReason[] =
    "the schema amhd-series-1 requires the records region, valid and flags in every cut; the stage A solver has "
    "no region classifier, no validity mask and no per-cell flag record, and no value is invented for them";

// ---------------------------------------------------------------------------
// Deck schema of one problem
// ---------------------------------------------------------------------------
Result<ConfigSchema> MakeSchema(const std::string& problem) {
  ConfigSchema c;
  std::vector<Status> st;
  const auto real = [&](const char* key, const char* unit, const RealRange& range) {
    st.push_back(c.AddReal(key, unit, range));
  };
  // A value that the named profile fixes: it appears in the resolved deck,
  // and a deck that states another value is refused as out of range.
  const auto fixed = [&](const char* key, const char* unit, double value) {
    st.push_back(c.AddReal(key, unit, RealRange::Closed(value, value), value));
  };

  st.push_back(c.AddEnumeration("schema", {"amhd-run-1"}));
  st.push_back(c.AddString("problem"));
  st.push_back(c.AddEnumeration("geometry", {kGeometry}));
  st.push_back(c.AddEnumeration("frame", {"controlled-inertial"}));
  st.push_back(c.AddCount("nr", "", {kMinCells, static_cast<std::uint64_t>(kMeridianMaxCellsPerDirection)}));
  st.push_back(c.AddCount("ntheta", "", {kMinCells, static_cast<std::uint64_t>(kMeridianMaxCellsPerDirection)}));
  // Every solver registered when the schema is built is a valid token
  // (face_solver.hpp); nothing here names a particular solver but the default.
  st.push_back(c.AddEnumeration("solver", FaceSolverRegistry::Global().Names(), std::string("hlld")));
  st.push_back(c.AddEnumeration("reconstruction", {"constant", "mc"}, std::string("mc")));
  st.push_back(c.AddEnumeration("integrator", {"ssprk2"}, std::string("ssprk2")));
  st.push_back(c.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true), kDefaultCfl));
  st.push_back(c.AddCount("max_halvings", "", {0, kMaxHalvingsLimit}, kDefaultMaxHalvings));
  fixed("start_s", "_s", 0.0);

  if (problem == kRing) {
    // Appendix B2.  The numbers are read from the pack's own defaults, which
    // are what Meridian::MakeProblem builds the profile from.
    const Meridian::MagneticRingParameters ring;
    const Meridian::AxialBackground& b = ring.background;
    fixed("r0_m", "_m", b.r0_m);
    fixed("r_min_m", "_m", b.r0_m);
    fixed("r_max_m", "_m", ring.r_max_r0 * b.r0_m);
    st.push_back(c.AddEnumeration("r_spacing", {"uniform"}, std::string("uniform")));
    fixed("theta_min_rad", "_rad", 0.0);
    fixed("theta_max_rad", "_rad", kPi);
    fixed("gamma", "", b.gamma);
    fixed("rho_kg_m3", "_kg_m3", b.rho_kg_m3);
    fixed("sound_m_s", "_m_s", b.sound_m_s);
    fixed("alfven_m_s", "_m_s", b.alfven_m_s);
    fixed("ring_amplitude", "", ring.amplitude);
    fixed("ring_axis_distance_m", "_m", ring.centre_R_r0 * b.r0_m);
    fixed("ring_height_m", "_m", ring.centre_z_r0 * b.r0_m);
    fixed("ring_sigma_m", "_m", ring.sigma_r0 * b.r0_m);
    fixed("stop_s", "_s", ring.stop_s());
    // "initial and final output only" unless the deck asks for more.
    st.push_back(c.AddReal("output_stride_s", "_s", RealRange::Positive(), ring.stop_s()));
  } else {
    real("r_min_m", "_m", RealRange::Positive());
    real("r_max_m", "_m", RealRange::Positive());
    st.push_back(c.AddEnumeration("r_spacing", {"uniform", "log"}, std::string("uniform")));
    st.push_back(c.AddReal("theta_min_rad", "_rad", RealRange::Closed(0.0, kPi), 0.0));
    st.push_back(c.AddReal("theta_max_rad", "_rad", RealRange::Closed(0.0, kPi), kPi));
    real("gamma", "", RealRange::Make(1.0, false, kMaxGamma, true));
    real("rho_kg_m3", "_kg_m3", RealRange::Positive());
    real("sound_m_s", "_m_s", RealRange::Positive());
    real("stop_s", "_s", RealRange::Positive());
    real("output_stride_s", "_s", RealRange::Positive());
    // The Alfven speed exists where the problem has the axial field.
    if (problem == kUniformField || problem == kTorsionalWave) real("alfven_m_s", "_m_s", RealRange::Positive());
    if (problem == kTorsionalWave) {
      real("wave_amplitude", "", RealRange::Any());
      real("wavenumber_rad_m", "_rad_m", RealRange::Positive());
    }
    if (problem == kFluxLoop) {
      real("loop_amplitude_Wb", "_Wb", RealRange::Any());
      real("loop_axis_distance_m", "_m", RealRange::NonNegative());
      real("loop_height_m", "_m", RealRange::Any());
      real("loop_radius_m", "_m", RealRange::Positive());
      st.push_back(c.AddCount("loop_exponent", "", {kMinLoopExponent, kMaxLoopExponent}));
      real("loop_speed_m_s", "_m_s", RealRange::Any());
    }
  }
  for (const Status& s : st)
    if (!s.ok()) return s.error();
  return c;
}

// ---------------------------------------------------------------------------
// The problem of a parsed deck
// ---------------------------------------------------------------------------
Result<Meridian::ProblemPtr> MakeDeckProblem(const std::string& problem, const ParsedConfig& d) {
  // The named profile takes no parameter: its keys are fixed by the schema to
  // the constants the pack builds it from.
  if (problem == kRing) return Meridian::MakeProblem(problem);

  const auto R = [&](const char* key) { return d.GetReal(key).value(); };
  // The length unit r0_m of the background is not a deck key here: none of
  // the four problems reads it once the wavenumber is stated explicitly.
  Meridian::AxialBackground b;
  b.rho_kg_m3 = R("rho_kg_m3");
  b.sound_m_s = R("sound_m_s");
  b.gamma = R("gamma");
  b.mu0 = kMu0;
  // Problems without the axial field do not read the Alfven speed.
  b.alfven_m_s = (problem == kUniformField || problem == kTorsionalWave) ? R("alfven_m_s") : 0.0;

  Result<Meridian::ProblemPtr> made = MakeError(Code::unsupported, "amhd-run", "problem '" + problem + "' is not enabled");
  if (problem == kUniformField) {
    made = Meridian::MakeUniformAxialField(b);
  } else if (problem == kRestGas) {
    made = Meridian::MakeRestGas(b);
  } else if (problem == kTorsionalWave) {
    Meridian::TorsionalWaveParameters p;
    p.background = b;
    p.epsilon = R("wave_amplitude");
    p.r_max_m = R("r_max_m");  // section 12 normalises by the outer radius of the shell
    p.k_rad_m = R("wavenumber_rad_m");
    made = Meridian::MakeTorsionalWave(p);
  } else if (problem == kFluxLoop) {
    Meridian::FluxLoopParameters p;
    p.background = b;
    p.amplitude_Wb = R("loop_amplitude_Wb");
    p.R0_m = R("loop_axis_distance_m");
    p.z0_m = R("loop_height_m");
    p.radius_m = R("loop_radius_m");
    p.exponent = static_cast<int>(d.GetCount("loop_exponent").value());
    p.vz_m_s = R("loop_speed_m_s");
    made = Meridian::MakeFluxLoop(p);
  }
  if (!made.ok()) return made;
  // The deck token of these problems IS the name the pack gives the object.
  if (made.value()->Name() != problem)
    return MakeError(Code::unsupported, "amhd-run",
                     "problem '" + problem + "' built an object named '" + made.value()->Name() + "'");
  return made;
}

// ---------------------------------------------------------------------------
// series.tsv
// ---------------------------------------------------------------------------
struct LedgerColumn {
  const char* name;  // quantity and SI unit
  MeridianLedgerLine MeridianLedger::*line;
};
constexpr LedgerColumn kLedgerColumns[] = {
    {"mass_kg", &MeridianLedger::mass},        {"pr_kg_m_s", &MeridianLedger::pr},
    {"ptheta_kg_m_s", &MeridianLedger::ptheta}, {"lz_kg_m2_s", &MeridianLedger::lz},
    {"etot_J", &MeridianLedger::etot},          {"flux_phi_Wb", &MeridianLedger::flux_phi}};

std::string SeriesHeader() {
  std::string h = "t_s\taccepted_steps\trejected_attempts\tsolver_fallbacks\tdegenerate_limits\tcompatible_hll_edges"
                  "\tslope_reductions\tlast_dt_s\tmin_rho_kg_m3\tmin_p_Pa\tmin_internal_fraction"
                  "\tmax_flux_imbalance\tmax_flux_drift";
  for (const LedgerColumn& q : kLedgerColumns) h += std::string("\tresidual_") + q.name + "\tscale_" + q.name;
  return h + "\n";
}

// The row of the accepted state of `solver` (see MeridianCounters and
// MeridianLedgerLine for the meaning of each column).  Every process calls it.
std::string SeriesRow(const MeridianSolver& solver) {
  const MeridianCounters& n = solver.counters();
  const MeridianLedger ledger = solver.Ledger();
  std::string row = G17(solver.time_s());
  for (std::uint64_t count : {n.steps, n.halvings, n.face_fallbacks, n.degenerate_limits, n.compatible_hll_edges,
                              n.slope_reductions})
    row += "\t" + std::to_string(count);
  for (double value : {n.last_dt_s, n.min_rho, n.min_p, n.min_internal_fraction, n.max_flux_imbalance, n.max_flux_drift})
    row += "\t" + G17(value);
  for (const LedgerColumn& q : kLedgerColumns) row += "\t" + G17((ledger.*q.line).residual) + "\t" + G17((ledger.*q.line).scale);
  return row + "\n";
}

}  // namespace

// Exactly the tokens for which MakeSchema and MakeDeckProblem have a branch.
// The named profile is, in addition, subject to the pack's own allowlist
// (Meridian::MakeProblem refuses a name that is not enabled there).
// PROPOSED: the four axial_wave tokens are enabled by this list alone.  The
// pack's allowlist (Meridian::AllowedProblems()) names only the versioned
// profile magnetic-ring-1 and was not changed.
const std::vector<std::string>& MeridianProblems() {
  static const std::vector<std::string> names = {kRing, kUniformField, kRestGas, kTorsionalWave, kFluxLoop};
  return names;
}

bool IsMeridianProblem(const std::string& problem) {
  for (const std::string& name : MeridianProblems())
    if (name == problem) return true;
  return false;
}

int RunMeridian(const std::string& text, const std::string& problem, const Arguments& arguments) {
  // ---- the deck -------------------------------------------------------------
  const Result<ConfigSchema> schema = MakeSchema(problem);
  if (!schema.ok()) return Fail(kExitInvalidInput, schema.error().Describe());
  const Result<ParsedConfig> parsed = ParseConfig(text, schema.value());
  if (!parsed.ok()) return Fail(kExitInvalidInput, parsed.error().Describe());
  const ParsedConfig& d = parsed.value();
  const auto R = [&](const char* key) { return d.GetReal(key).value(); };

  // ---- mesh -----------------------------------------------------------------
  {
    // Each count is at most 2^20 (the schema), so the product cannot wrap.
    const std::uint64_t cells = d.GetCount("nr").value() * d.GetCount("ntheta").value();
    if (cells > kMaxCells)
      return Fail(kExitInvalidInput, MakeError(Code::invalid_input, "amhd-run",
                                               "nr * ntheta = " + std::to_string(cells) + " cells exceeds the limit of " +
                                                   std::to_string(kMaxCells) + " cells of one run")
                                         .Describe());
  }
  MeridianMeshSpec spec;
  spec.r_min_m = R("r_min_m");
  spec.r_max_m = R("r_max_m");
  spec.theta_min_rad = R("theta_min_rad");
  spec.theta_max_rad = R("theta_max_rad");
  spec.nr = static_cast<int>(d.GetCount("nr").value());
  spec.ntheta = static_cast<int>(d.GetCount("ntheta").value());
  spec.spacing = d.GetEnumeration("r_spacing").value() == "log" ? RadialSpacing::logarithmic : RadialSpacing::uniform;
  // The mesh refuses r_max <= r_min and theta_max <= theta_min itself.
  Result<MeridianMesh> mesh = MeridianMesh::Create(spec);
  if (!mesh.ok()) return Fail(kExitInvalidInput, mesh.error().Describe());

  // ---- problem and method -----------------------------------------------------
  const Result<Meridian::ProblemPtr> made = MakeDeckProblem(problem, d);
  if (!made.ok()) return Fail(kExitInvalidInput, made.error().Describe());
  const Meridian::ProblemPtr pack = made.value();

  MeridianOptions options;
  {
    // The token was validated against the registry names; the lookup cannot
    // fail unless the registry changed in between, which is reported.
    Result<FaceSolverPtr> solver = FindFaceSolver(d.GetEnumeration("solver").value());
    if (!solver.ok()) return Fail(kExitInvalidInput, solver.error().Describe());
    options.face.solver = solver.value();
  }
  options.face.gamma = R("gamma");
  options.face.mu0 = kMu0;
  options.order = d.GetEnumeration("reconstruction").value() == "mc" ? 2 : 1;
  options.cfl = R("cfl");
  options.max_halvings = static_cast<int>(d.GetCount("max_halvings").value());
  options.inner = options.outer = MeridianBoundary::exterior;
  // An angular boundary on the polar axis must be `axis`; elsewhere the
  // problem's analytic state is the exterior.
  options.lower = spec.theta_min_rad == 0.0 ? MeridianBoundary::axis : MeridianBoundary::exterior;
  options.upper = spec.theta_max_rad == kPi ? MeridianBoundary::axis : MeridianBoundary::exterior;
  {
    // A boundary that misses the axis by less than one angular cell width
    // (of a uniform division of the angular range [rad]) is treated as the
    // deck states it, as an exterior boundary; the run is told, because a
    // mistyped 0 or pi looks exactly like this.
    const double cell_width_rad = (spec.theta_max_rad - spec.theta_min_rad) / spec.ntheta;
    const auto notice = [&](const char* key, const char* boundary, double angle_rad) {
      Say(std::string("notice: ") + key + "=" + G17(angle_rad) + " is not on the polar axis but closer to it than one angular cell width (" +
          G17(cell_width_rad) + " rad); the " + boundary + " angular boundary is 'exterior', not 'axis'");
    };
    if (spec.theta_min_rad != 0.0 && spec.theta_min_rad < cell_width_rad) notice("theta_min_rad", "lower", spec.theta_min_rad);
    if (spec.theta_max_rad != kPi && kPi - spec.theta_max_rad < cell_width_rad) notice("theta_max_rad", "upper", spec.theta_max_rad);
  }
  options.tags = 0;
  options.subtract_equilibrium = false;
  options.freeze_fluid = problem == kFluxLoop;  // the kinematic induction problem

  const double start_s = R("start_s");
  const Result<std::vector<double>> schedule = OutputTimes(R("stop_s"), R("output_stride_s"));
  if (!schedule.ok()) return Fail(kExitInvalidInput, schedule.error().Describe());
  const std::vector<double>& outputs = schedule.value();
  const std::uint64_t outputs_total = outputs.size();

  // ---- the processes and the pieces of the mesh -------------------------------
  ProcessGroup* const group = arguments.processes.get();
  const Result<MeridianLayout> cut = ChooseLayout(arguments, spec.nr, spec.ntheta);
  if (!cut.ok()) return Fail(kExitInvalidInput, cut.error().Describe());
  const MeridianLayout& layout = cut.value();

  // The source identity of the run.  Without it no restart record can name
  // its writer, so the run does not start.
  const Result<std::pair<std::string, std::string>> executable = ExecutableOfRun(group);
  if (!executable.ok())
    return Fail(executable.error().code == Code::invalid_input ? kExitInvalidInput : kExitFileSystem, executable.error().Describe());
  const std::string& executable_sha256 = executable.value().second;

  // ---- the solver: from the initial data or from a restart --------------------
  if (arguments.restart.empty() != arguments.restart_identity.empty())
    return Fail(kExitInvalidInput, "--restart and --restart-identity must be given together");
  const bool resumed = !arguments.restart.empty();
  std::uint64_t cursor = 0;  // outputs of the run that exist so far
  std::unique_ptr<MeridianSolver> solver;
  std::string resumed_partition = "none";  // how the run that wrote the bundle was cut
  if (resumed) {
    RestartPayload payload;  // on the root
    const int refused = OnRoot(group, [&] {
      Result<RestartPayload> read = ReadRestartPayload(arguments.restart, arguments.restart_identity);
      if (!read.ok()) return Fail(RestartExit(read.error()), read.error().Describe());
      payload = std::move(read).value();
      // A sealed bundle is never written into: an output directory at or below
      // the restart directory would add an entry to its tree, and the reader
      // refuses a bundle whose tree is not exactly its inventory.
      const Result<bool> inside = LiesAtOrBelow(arguments.output, arguments.restart);
      if (!inside.ok()) return Fail(kExitFileSystem, inside.error().Describe());
      if (inside.value())
        return Fail(kExitInvalidInput, "--output " + arguments.output + " lies at or below the restart bundle " +
                                           arguments.restart + "; a sealed bundle is never written into");
      RestartExpectation expected;
      expected.executable_sha256 = executable_sha256;
      expected.resolved_config = d.canonical_text();
      expected.spherical = mesh.value().spherical();
      expected.r_face_m = mesh.value().r_face_m();
      expected.theta_face_rad = mesh.value().theta_face_rad();
      expected.start_s = start_s;
      expected.output_times_s = outputs;
      const Status belongs = CheckRestartPayload(payload, expected);
      if (!belongs.ok()) return Fail(kExitInvalidInput, belongs.error().Describe());
      cursor = payload.cursor.output_cursor;
      if (cursor == outputs_total)
        return Fail(kExitInvalidInput, "the restart is the last output of a complete run: nothing is left to compute");
      resumed_partition = payload.partition;
      return kExitSuccess;
    });
    if (refused != kExitSuccess) return refused;
    if (group != nullptr) group->Broadcast(0, &cursor, sizeof cursor);
    BroadcastText(group, 0, &resumed_partition);
    // The solver compares the record's own identity block field by field.
    Result<MeridianSolver> restored = MeridianSolver::Restore(mesh.value(), pack, options, payload.record, layout, arguments.processes);
    if (!restored.ok()) return Fail(kExitInvalidInput, restored.error().Describe());
    // A guard, not a working check: with the present MeridianSolver::Restore,
    // which takes the solution of the record over unchanged, and after
    // ReadRestartPayload has compared the same digest with the same record,
    // this comparison cannot fail, and no test makes it fail.  It is kept
    // against a later Restore that would alter the state it is given.
    const Result<const MeridianSolution*> whole = restored.value().WholeSolution();
    const int altered = OnRoot(group, [&] {
      if (FieldDigestHex(*whole.value()) == payload.field_digest) return kExitSuccess;
      return Fail(kExitInvalidInput, "the restored state does not have the field digest of the restart");
    });
    if (altered != kExitSuccess) return altered;
    solver = std::make_unique<MeridianSolver>(std::move(restored).value());
  } else {
    Result<MeridianSolver> created = MeridianSolver::Create(mesh.value(), pack, options, start_s, layout, arguments.processes);
    if (!created.ok()) return Fail(kExitInvalidInput, created.error().Describe());
    solver = std::make_unique<MeridianSolver>(std::move(created).value());
  }
  const std::uint64_t first_cursor = cursor;

  // ---- output directory -------------------------------------------------------
  // Exclusive creation: an existing directory or file of that name is the
  // refusal.  Messages keep the reason the operating system gave.
  const std::string& output = arguments.output;
  std::ofstream series, records;  // open on the root
  const int unwritable = OnRoot(group, [&] {
    const Status created = CreateOutputDirectory(output);
    if (!created.ok()) return Fail(kExitFileSystem, created.error().Describe());
    const Status restart_directory = MakeDirectories(output + "/" + kRestartDirectory);
    if (!restart_directory.ok()) return Fail(kExitFileSystem, restart_directory.error().Describe());
    // Every file is checked after writing; a failed write is exit status 3.
    std::ofstream in_copy(output + "/input.txt", std::ios::binary);
    in_copy << text;
    std::ofstream resolved(output + "/resolved.txt", std::ios::binary);
    resolved << d.canonical_text();
    if (!in_copy.flush() || !resolved.flush()) return Fail(kExitFileSystem, "cannot write input copies in " + output);
    series.open(output + "/series.tsv", std::ios::binary);
    series << SeriesHeader();
    records.open(output + "/restart.tsv", std::ios::binary);
    records << "output\tt_s\tdirectory\tidentity\n";
    return kExitSuccess;
  });
  if (unwritable != kExitSuccess) return unwritable;

  // Writes the accepted state as the sealed bundle `name` (relative to the
  // output directory), with `cursor` as the number of outputs reached, and
  // lists it in restart.tsv under `key`, the entry of the first column, which
  // is unique in the file.  `resumable` is recorded in the bundle (root key
  // `resumable`): false for the state of a refused run.  Every process calls
  // it; the root writes, and it alone knows what it wrote.
  struct Written {
    std::string directory = "none", identity = "none";
  };
  Written last_output;    // the bundle of the last output reached
  Written refused_state;  // the bundle of a refused run's last accepted state
  std::uint64_t bundles_written = 0;
  const auto write_restart = [&](const std::string& name, const std::string& key, bool resumable,
                                 Written* written) -> Status {
    RestartCursor at;
    at.output_cursor = cursor;
    at.outputs_total = outputs_total;
    at.has_next_knot = cursor < outputs_total;
    if (at.has_next_knot) at.next_knot_s = outputs[cursor];
    at.resumable = resumable;
    const MeridianRestart record = solver->Snapshot();
    const auto write = [&]() -> Status {
      const Result<std::string> identity =
          WriteRestartPayload(output + "/" + name, record, d.canonical_text(), executable_sha256, at, PartitionOf(layout, resumed_partition));
      if (!identity.ok()) return identity.error();
      records << key << '\t' << G17(solver->time_s()) << '\t' << name << '\t' << identity.value() << '\n';
      if (!records.flush()) return MakeError(Code::io_failure, "amhd-run", "cannot write restart.tsv");
      written->directory = name;
      written->identity = identity.value();
      ++bundles_written;
      return Status::Ok();
    };
    return FromRoot(group, IsRoot(group) ? write() : Status::Ok());
  };

  // ---- evolution --------------------------------------------------------------
  int code = kExitSuccess;
  std::string failure;
  // A new run records its initial state (output number 0); a resumed run
  // starts from a record that exists already.
  if (!resumed) {
    const Status written = write_restart(RestartName(cursor), std::to_string(cursor), true, &last_output);
    if (!written.ok()) return Fail(kExitFileSystem, written.error().Describe());
  }
  while (cursor < outputs_total &&
         (arguments.max_outputs == 0 || cursor - first_cursor < arguments.max_outputs)) {
    const Status advanced = solver->AdvanceTo(outputs[cursor]);
    // On a refusal the solver keeps the last accepted state: the row below
    // is the row of that state.
    const std::string row = SeriesRow(*solver);
    const int unwritten = OnRoot(group, [&] {
      series << row;
      return series.flush() ? kExitSuccess : Fail(kExitFileSystem, "cannot write series.tsv in " + output);
    });
    if (unwritten != kExitSuccess) return unwritten;
    if (!advanced.ok()) {
      code = kExitEvolutionRefused;
      failure = advanced.error().Describe();
      // C5: "Preserve the rejected candidate's reason without advancing
      // time."  The record of the last accepted state holds both.  It is
      // evidence, marked not resumable.
      const Status written =
          write_restart(std::string(kRestartDirectory) + "/" + kRefusedBundle, kRefusedBundle, false, &refused_state);
      if (!written.ok()) {
        // No manifest will carry the reason of the refusal: print it first.
        Say("evolution refused: " + failure);
        return Fail(kExitFileSystem, written.error().Describe());
      }
      break;
    }
    ++cursor;
    const Status written = write_restart(RestartName(cursor), std::to_string(cursor), true, &last_output);
    if (!written.ok()) return Fail(kExitFileSystem, written.error().Describe());
  }

  // ---- manifest ---------------------------------------------------------------
  const int unrecorded = OnRoot(group, [&] {
    std::ofstream man(output + "/manifest.txt", std::ios::binary);
    man << "schema=" << ManifestSchema(arguments, resumed_partition) << "\nproblem=" << problem << "\nproblem_name=" << pack->Name()
        << "\ngeometry=" << kGeometry << "\ninput_sha256=" << d.input_sha256()
        << "\nresolved_sha256=" << d.canonical_sha256() << "\nexecutable=" << executable.value().first
        << "\nexecutable_sha256=" << executable_sha256 << "\nmu0_H_m=" << kMu0ManifestText
        << "\nsolver=" << options.face.solver->Name() << "\nsolver_description=" << options.face.solver->Description()
        // Term 5 of DECISIONS.md item 20: no stage-flux correction exists in two dimensions.
        << "\nflux_correction=none"
        << "\nboundary_inner=" << MeridianBoundaryName(options.inner) << "\nboundary_outer=" << MeridianBoundaryName(options.outer)
        << "\nboundary_lower=" << MeridianBoundaryName(options.lower) << "\nboundary_upper=" << MeridianBoundaryName(options.upper)
        << "\nfreeze_fluid=" << (options.freeze_fluid ? "true" : "false") << '\n'
        << InitialDataManifestLines(ClassOfJump(pack->InitialDataContainJump()))
        << "geometry_digest=" << GeometryDigestHex(mesh.value().spherical(), mesh.value().r_face_m(), mesh.value().theta_face_rad())
        << "\nseries_archive=not-written\nseries_archive_reason=" << kSeriesArchiveReason
        << "\nresumed_from=" << (resumed ? arguments.restart : std::string("none"))
        << "\nresumed_from_identity=" << (resumed ? arguments.restart_identity : std::string("none"))
        << "\nfirst_output=" << first_cursor << "\noutputs_reached=" << cursor << "\noutputs_total=" << outputs_total
        << "\nrun_complete=" << (cursor == outputs_total ? "true" : "false")
        << "\nrestart_bundles_written=" << bundles_written << "\nlast_restart_directory=" << last_output.directory
        << "\nlast_restart_identity=" << last_output.identity
        << "\nrefused_state_directory=" << refused_state.directory << "\nrefused_state_identity=" << refused_state.identity << '\n'
        << ProcessesManifestLines(arguments, layout, spec.nr, spec.ntheta, resumed_partition)
        << "scope=stage A, EXPERIMENTAL: non-solar meridian packs (DECISIONS.md items 20-22); " << HowComputed(arguments, layout, resumed_partition) << "; offline"
        << "\nexit_status=" << code << "\nfailure=" << failure << '\n';
    return man.flush() ? kExitSuccess : Fail(kExitFileSystem, "cannot write manifest in " + output);
  });
  if (unrecorded != kExitSuccess) return unrecorded;
  if (code != kExitSuccess) Say("evolution refused: " + failure);
  return code;
}

}  // namespace AMPS::MHD::Run
