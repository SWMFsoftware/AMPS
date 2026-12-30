// apps/run_solar.cpp -- the cap path of amhd-run (part 2, stage B;
// DECISIONS.md item 30 and item 31, reading v).  STATUS: stage B,
// EXPERIMENTAL; nothing verified.  Compiled only with the solar packs
// (AMHD_SOLAR=ON).
//
// A deck whose `problem` is solar-cap-1 (proposal Appendix B1) runs
// MeridianSolver on the driven cap of the solar pack.  The deck layer
// amps_mhd/problems/solar_deck.hpp owns the key schema and the resolution of
// a deck into mesh, problem and options; the tests use the same layer, so the
// run that a deck describes is the run that the tests check.  The keys, the
// keys that problem version 1 fixes and what the deck cannot choose are
// listed in that header.
//
// Arms (proposal section 2 and Appendix E2).  A run has one arm, with the
// transport the deck states (`full`: the coupled cap; `columns`: matched
// radial columns).  With --compare-columns it has two: the deck must state
// transport=full, and the second arm is the same deck with
// transport=columns.  The two arms advance in LOCKSTEP
// (MeridianSolver::AdvanceLockstep): both take the common smallest step and
// both retry when either rejects, so that they differ by the lateral coupling
// alone and not by their step sequences.  An arm is named by its transport.
//
// Every arm also carries the ledger of the fixed 35 degree sector of section
// 16 (Solar::CapSectorCells; DECISIONS.md item 31, reading b).  It is
// bookkeeping and does not enter the update.
//
// Outputs in DIR (all times in seconds since the start, SI throughout):
//   input.txt          verbatim input bytes
//   resolved.txt       canonical resolved deck
//   series-ARM.tsv     one row per output time reached by the arm: counters,
//                      the smallest density and pressure, and the residual
//                      and scale of every line of the conservation ledger, of
//                      the whole domain and of the fixed sector
//   restart/ARM/NNNNN/ a CHECKPOINT of the arm: one sealed bundle
//                      `amhd-restart-1` holding the complete accepted
//                      generation (amps_mhd/meridian_output.hpp).  NNNNN is
//                      the number of outputs reached.  A checkpoint is
//                      written for the initial state (00000), at the first
//                      output at or after each multiple of
//                      checkpoint_stride_s, and at the last output this
//                      invocation reaches.  A checkpoint is always taken at
//                      an output, so the checkpoint stride never changes the
//                      sequence of steps.
//   restart/ARM/refused/  only after a refusal during evolution: the same
//                      kind of bundle for the last accepted state, marked
//                      `resumable=false`, which keeps the reason of the
//                      rejected candidate (C5).  In a comparison run both
//                      arms stand at the same last commonly accepted step.
//   restart.tsv        one row per bundle written: arm, the number of outputs
//                      reached (or the word `refused`), time, directory,
//                      identity
//   manifest.txt       identities, method, arms, the class of the initial
//                      data and its limitation label, how far the run got,
//                      wall seconds and the peak resident memory
//   ARM/               the SERIES ARCHIVE `amhd-series-1` of the arm
//                      (amps_mhd/meridian_series.hpp; DECISIONS.md item 31,
//                      reading w): cut 0 is the state this invocation starts
//                      from and every output reached is one further cut.  It
//                      is published when the invocation ends, by a rename of
//                      a sealed partial directory, so an interrupted run
//                      leaves no directory of this name.  E2 reads
//                      DIR/full/series.txt.  Its identity is in the manifest.
//                      A resumed run writes a series of its own that starts
//                      at its checkpoint.
//
// Run labels (DECISIONS.md item 30, definition 13; item 20, term 5).  A run
// with drive=none is recorded initial_data_contain_shock_jump=false.  A
// driven run is recorded `unclassified` with the second label of item 29:
// the drive is a ramp, and no approved rule decides from the rise time
// whether a ramp drives its shock smoothly.  Every manifest carries
// flux_correction=none: no stage-flux correction exists in two dimensions,
// and the deck has no key that could ask for one.
//
// Resuming.  `--restart BUNDLE --restart-identity HEX` continues a run of ONE
// arm from a checkpoint with the SAME deck and the SAME executable into a NEW
// output directory, under the rules of the stage A path
// (apps/run_meridian.cpp): anything else is refused with exit status 2, and
// the resumed run repeats the uninterrupted one bit for bit (one process,
// fixed order of operations; the limit of that statement is in
// amps_mhd/meridian_output.hpp, "What bit for bit covers").  A COMPARISON RUN
// IS NOT RESUMED by this program: the restart payload holds one arm, and
// --restart together with --compare-columns is refused.  The checkpoints of
// a comparison run record the resolved deck followed by the line
// `compare_columns=true`, so that a run of one arm refuses them as another
// configuration: continued alone, an arm would take other steps than the
// pair.  `--max-outputs N` stops a run cleanly after N outputs.
//
// Several processes (a program built with AMHD_MPI=1; EXPERIMENTAL): head of
// apps/run.cpp.  The files are those of the run in one process, but for the
// last digits of the ledger terms, the scope of the cuts of the series
// (kSeriesScopeDecomposed) and what the manifest and the key `partition` of
// the bundles say about the processes.  Both arms of a comparison run are cut
// alike.  A checkpoint can be continued on any number of processes; a run that
// continues one of a cut run keeps the labels of a cut run.  The manifest's
// peak memory is that of the root process, which holds the arrays
// of the whole mesh when it writes.
//
// Exit status: apps/run_shared.hpp.  After a refusal during evolution (1)
// the series rows and the bundles restart/ARM/refused of the last accepted
// step are written, the series archive is published with the cuts reached
// (the refused state is not a cut) and the manifest carries the reason.
// Memory that runs out is exit status 3 (apps/run.cpp, main).
#include <sys/resource.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_series.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/source_identity.hpp"
#include "amps_mhd/state.hpp"
#include "run_shared.hpp"

namespace AMPS::MHD::Run {
namespace {

constexpr char kGeometry[] = "spherical-axisymmetric";

// Relative margin of the checkpoint rule: an output counts as "at or after"
// a multiple of the checkpoint stride when it reaches it to this relative
// margin, so that a stride which divides the output times up to rounding
// does not delay a checkpoint by one output.
constexpr double kCheckpointMargin = 1e-12;

// The line appended to the resolved deck in the restart payloads of a
// comparison run (header, "Resuming").
constexpr char kCompareColumnsLine[] = "compare_columns=true\n";

// ---------------------------------------------------------------------------
// The series archive of an arm (DECISIONS.md item 31, reading w)
// ---------------------------------------------------------------------------
// Tokens of the series root.  The cap is a controlled solution: its clock
// has no physical origin and its gas no stated composition (C2 allows the
// identifiers `controlled` and `unspecified` for such a series).
constexpr char kSeriesFrame[] = "nonrotating-inertial-polar-axis-1";
constexpr char kSeriesOrigin[] = "controlled";
constexpr char kSeriesClock[] = "model-elapsed-seconds-1";
constexpr char kSeriesEos[] = "ideal-gas-constant-gamma-1";
constexpr char kSeriesComposition[] = "unspecified";
constexpr char kSeriesScope[] = "stage-B:experimental:serial:nonrotating";
constexpr char kSeriesScopeDecomposed[] = "stage-B:experimental:decomposed:nonrotating";  // PartitionOf, apps/run_shared.hpp
// What every cut of this path holds; bit i of the capability mask is entry i.
const std::vector<std::string>& SeriesCapabilities() {
  static const std::vector<std::string> names = {"fields", "caches", "regions", "ledger", "tracks"};
  return names;
}
constexpr std::uint64_t kSeriesCapabilityMask = 31;  // all five
// Name of the one passive tag of a driven cap: the gas the driver injects.
constexpr char kTagName[] = "ejecta";

// The configuration record of the series of `arm`: the resolved deck with
// the keys of the run that the deck does not hold -- which arm this is,
// whether it ran beside its twin, and the number of leading angular cells of
// the fixed sector, which the ledger replay of amhd-inspect reads.  Strict
// `key=value` text in ascending key order (the archive's metadata rules).
// Code::invalid_input when the resolved deck already holds one of the keys.
Result<std::string> SeriesConfigText(const std::string& canonical_deck, const std::string& arm, bool compare, int sector_cells) {
  std::map<std::string, std::string> entries;
  std::size_t begin = 0;
  while (begin < canonical_deck.size()) {
    const std::size_t end = canonical_deck.find('\n', begin);
    const std::string line = canonical_deck.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
    const std::size_t equals = line.find('=');
    if (equals == std::string::npos || equals == 0)
      return MakeError(Code::invalid_input, "amhd-run", "the resolved deck has a line without a key: '" + line + "'");
    entries[line.substr(0, equals)] = line.substr(equals + 1);
    if (end == std::string::npos) break;
    begin = end + 1;
  }
  const std::pair<const char*, std::string> added[] = {{"run_arm", arm},
                                                       {"run_compare_columns", compare ? "true" : "false"},
                                                       {"run_sector_cells", std::to_string(sector_cells)}};
  for (const auto& entry : added) {
    if (!entries.emplace(entry.first, entry.second).second)
      return MakeError(Code::invalid_input, "amhd-run", std::string("the resolved deck already holds the key '") + entry.first + "'");
  }
  std::string text;
  for (const auto& entry : entries) text += entry.first + "=" + entry.second + "\n";
  return text;
}

// ---------------------------------------------------------------------------
// series-ARM.tsv
// ---------------------------------------------------------------------------
struct LedgerColumn {
  const char* name;  // quantity and SI unit
  MeridianLedgerLine MeridianLedger::*line;
};
constexpr LedgerColumn kLedgerColumns[] = {
    {"mass_kg", &MeridianLedger::mass},        {"pr_kg_m_s", &MeridianLedger::pr},
    {"ptheta_kg_m_s", &MeridianLedger::ptheta}, {"lz_kg_m2_s", &MeridianLedger::lz},
    {"etot_J", &MeridianLedger::etot},          {"flux_phi_Wb", &MeridianLedger::flux_phi}};

// Column name of passive tag `q` [kg].
std::string TagColumn(int q) { return "tag" + std::to_string(q) + "_kg"; }

// Header of the table of an arm with `tags` passive tags.  The columns of the
// whole domain come first, then the same lines for the fixed sector with the
// prefix `sector_`.
std::string SeriesHeader(int tags) {
  // shock_cells and shock_faces: the counters of the shock-front switch
  // (MeridianCounters), zero in a run without it.
  std::string h = "t_s\taccepted_steps\trejected_attempts\tsolver_fallbacks\tdegenerate_limits\tcompatible_hll_edges"
                  "\tshock_cells\tshock_faces"
                  "\tslope_reductions\tlast_dt_s\tmin_rho_kg_m3\tmin_p_Pa\tmin_internal_fraction"
                  "\tmax_flux_imbalance\tmax_flux_drift";
  for (const char* region : {"", "sector_"}) {
    for (const LedgerColumn& q : kLedgerColumns)
      h += std::string("\t") + region + "residual_" + q.name + "\t" + region + "scale_" + q.name;
    for (int q = 0; q < tags; ++q) h += std::string("\t") + region + "residual_" + TagColumn(q) + "\t" + region + "scale_" + TagColumn(q);
  }
  return h + "\n";
}

// Residual and scale of every line of `ledger`, in the order of the header.
std::string LedgerCells(const MeridianLedger& ledger, int tags) {
  std::string cells;
  for (const LedgerColumn& q : kLedgerColumns) cells += "\t" + G17((ledger.*q.line).residual) + "\t" + G17((ledger.*q.line).scale);
  for (int q = 0; q < tags; ++q)
    cells += "\t" + G17(ledger.tag[static_cast<std::size_t>(q)].residual) + "\t" + G17(ledger.tag[static_cast<std::size_t>(q)].scale);
  return cells;
}

// The row of the accepted state of `solver` (see MeridianCounters and
// MeridianLedgerLine for the meaning of each column).  Code::unsupported if
// the solver carries no fixed sector, which this path always requests.  Every
// process calls it.
Result<std::string> SeriesRow(const MeridianSolver& solver) {
  const MeridianCounters& n = solver.counters();
  const int tags = solver.options().tags;
  const Result<MeridianLedger> sector = solver.SectorLedger();
  if (!sector.ok()) return sector.error();
  std::string row = G17(solver.time_s());
  for (std::uint64_t count : {n.steps, n.halvings, n.face_fallbacks, n.degenerate_limits, n.compatible_hll_edges,
                              n.shock_cells, n.shock_faces, n.slope_reductions})
    row += "\t" + std::to_string(count);
  for (double value : {n.last_dt_s, n.min_rho, n.min_p, n.min_internal_fraction, n.max_flux_imbalance, n.max_flux_drift})
    row += "\t" + G17(value);
  row += LedgerCells(solver.Ledger(), tags);
  row += LedgerCells(sector.value(), tags);
  return row + "\n";
}

// ---------------------------------------------------------------------------
// Checkpoints
// ---------------------------------------------------------------------------
// Number of multiples m >= 1 of the checkpoint stride [s] that the time
// `time_s` [s] has reached, to the relative margin kCheckpointMargin.  Both
// arguments are positive or zero and finite; the stride is positive (the deck
// schema guarantees it).
double CheckpointsDue(double time_s, double stride_s) {
  return std::floor(time_s / (stride_s * (1.0 - kCheckpointMargin)));
}

// Directory of the bundle of arm `arm` taken when `cursor` outputs were
// reached, relative to the output directory: restart/ARM/NNNNN.
std::string CheckpointName(const std::string& arm, std::uint64_t cursor) {
  char number[32];
  std::snprintf(number, sizeof number, "%0*llu", kCursorDigits, static_cast<unsigned long long>(cursor));
  return std::string(kRestartDirectory) + "/" + arm + "/" + number;
}

// A bundle that was written.
struct Written {
  std::string directory = "none", identity = "none";
};

// One arm of the run.
struct Arm {
  std::string name;         // "full" or "columns" (MeridianTransportName)
  MeridianOptions options;  // complete options of its solver
  std::unique_ptr<MeridianSolver> solver;
  std::ofstream series;     // series-<name>.tsv; open on the root process
  Written last_checkpoint;  // the last checkpoint written by this invocation
  Written refused_state;    // the bundle of a refused run's last accepted state
  std::optional<MeridianSeriesRecorder> archive;  // the series DIR/<name>/ while it is being written
  std::string archive_identity = "none";          // of the published series
  std::uint64_t archive_cuts = 0;
};

}  // namespace

const std::vector<std::string>& SolarProblems() {
  static const std::vector<std::string> names = {Solar::kCapProblem};
  return names;
}

bool IsSolarProblem(const std::string& problem) {
  for (const std::string& name : SolarProblems())
    if (name == problem) return true;
  return false;
}

int RunSolar(const std::string& text, const std::string& problem, const Arguments& arguments) {
  const auto wall_start = std::chrono::steady_clock::now();

  // ---- the deck -------------------------------------------------------------
  const Result<ConfigSchema> schema = Solar::CapDeckSchema();
  if (!schema.ok()) return Fail(kExitInvalidInput, schema.error().Describe());
  const Result<ParsedConfig> parsed = ParseConfig(text, schema.value());
  if (!parsed.ok()) return Fail(kExitInvalidInput, parsed.error().Describe());
  const ParsedConfig& d = parsed.value();
  {
    // Each count is at most 2^20 (the schema), so the product cannot wrap.
    const std::uint64_t cells = d.GetCount("nr").value() * d.GetCount("ntheta").value();
    if (cells > kMaxCells)
      return Fail(kExitInvalidInput, MakeError(Code::invalid_input, "amhd-run",
                                               "nr * ntheta = " + std::to_string(cells) + " cells exceeds the limit of " +
                                                   std::to_string(kMaxCells) + " cells of one run")
                                         .Describe());
  }
  const Result<Solar::CapDeck> resolved = Solar::ResolveCapDeck(d);
  if (!resolved.ok()) return Fail(kExitInvalidInput, resolved.error().Describe());
  const Solar::CapDeck& deck = resolved.value();

  // ---- mesh and problem -------------------------------------------------------
  const Result<MeridianMesh> mesh = Solar::MakeCapMesh(deck);
  if (!mesh.ok()) return Fail(kExitInvalidInput, mesh.error().Describe());
  const Result<Solar::ProblemPtr> made = Solar::MakeCapProblem(deck);
  if (!made.ok()) return Fail(kExitInvalidInput, made.error().Describe());
  const Solar::ProblemPtr pack = made.value();

  // ---- arms -----------------------------------------------------------------
  const bool compare = arguments.compare_columns;
  if (compare && deck.options.transport != MeridianTransport::full)
    return Fail(kExitInvalidInput,
                "--compare-columns runs the coupled deck beside its twin of matched columns: the deck must state "
                "transport=full");
  if (compare && (!arguments.restart.empty() || !arguments.restart_identity.empty()))
    return Fail(kExitInvalidInput,
                "a comparison run is not resumed by this program: --restart and --restart-identity cannot be given "
                "with --compare-columns (the restart payload holds one arm)");
  std::vector<Arm> arms(compare ? 2 : 1);
  arms[0].options = deck.options;
  // The fixed sector of section 16, in every arm.
  arms[0].options.sector_cells = Solar::CapSectorCells(deck);
  arms[0].name = MeridianTransportName(arms[0].options.transport);
  if (compare) {
    arms[1].options = arms[0].options;
    arms[1].options.transport = MeridianTransport::columns;
    arms[1].name = MeridianTransportName(arms[1].options.transport);
  }
  // The configuration that the restart payloads of this run record.
  const std::string payload_config = d.canonical_text() + (compare ? kCompareColumnsLine : "");

  const double start_s = deck.start_s;
  const Result<std::vector<double>> schedule = OutputTimes(deck.stop_s, deck.output_stride_s);
  if (!schedule.ok()) return Fail(kExitInvalidInput, schedule.error().Describe());
  const std::vector<double>& outputs = schedule.value();
  const std::uint64_t outputs_total = outputs.size();

  // ---- the processes and the pieces of the mesh -------------------------------
  ProcessGroup* const group = arguments.processes.get();
  const int nr = mesh.value().nr(), ntheta = mesh.value().ntheta();
  const Result<MeridianLayout> cut = ChooseLayout(arguments, nr, ntheta);
  if (!cut.ok()) return Fail(kExitInvalidInput, cut.error().Describe());
  const MeridianLayout& layout = cut.value();

  // The source identity of the run.  Without it no restart record can name
  // its writer, so the run does not start.
  const Result<std::pair<std::string, std::string>> executable = ExecutableOfRun(group);
  if (!executable.ok())
    return Fail(executable.error().code == Code::invalid_input ? kExitInvalidInput : kExitFileSystem, executable.error().Describe());
  const std::string& executable_sha256 = executable.value().second;

  // ---- the solvers: from the initial data or from a checkpoint ------------------
  if (arguments.restart.empty() != arguments.restart_identity.empty())
    return Fail(kExitInvalidInput, "--restart and --restart-identity must be given together");
  const bool resumed = !arguments.restart.empty();
  std::uint64_t cursor = 0;  // outputs of the run that exist so far
  std::string resumed_partition = "none";  // how the run that wrote the bundle was cut
  if (resumed) {
    // One arm (a comparison run was refused above).  The rules are those of
    // the stage A path.
    RestartPayload payload;  // on the root
    const int refused = OnRoot(group, [&] {
      Result<RestartPayload> read = ReadRestartPayload(arguments.restart, arguments.restart_identity);
      if (!read.ok()) return Fail(RestartExit(read.error()), read.error().Describe());
      payload = std::move(read).value();
      // A sealed bundle is never written into.
      const Result<bool> inside = LiesAtOrBelow(arguments.output, arguments.restart);
      if (!inside.ok()) return Fail(kExitFileSystem, inside.error().Describe());
      if (inside.value())
        return Fail(kExitInvalidInput, "--output " + arguments.output + " lies at or below the restart bundle " +
                                           arguments.restart + "; a sealed bundle is never written into");
      RestartExpectation expected;
      expected.executable_sha256 = executable_sha256;
      expected.resolved_config = payload_config;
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
    // The solver compares the record's own identity block field by field
    // (transport, sector, gravity, heating and quadrature among them).
    Result<MeridianSolver> restored = MeridianSolver::Restore(mesh.value(), pack, arms[0].options, payload.record, layout,
                                                              arguments.processes);
    if (!restored.ok()) return Fail(kExitInvalidInput, restored.error().Describe());
    // A guard against a later Restore that would alter the state it is given
    // (see the same comparison in apps/run_meridian.cpp).
    const Result<const MeridianSolution*> whole = restored.value().WholeSolution();
    const int altered = OnRoot(group, [&] {
      if (FieldDigestHex(*whole.value()) == payload.field_digest) return kExitSuccess;
      return Fail(kExitInvalidInput, "the restored state does not have the field digest of the restart");
    });
    if (altered != kExitSuccess) return altered;
    arms[0].solver = std::make_unique<MeridianSolver>(std::move(restored).value());
  } else {
    for (Arm& arm : arms) {
      Result<MeridianSolver> created = MeridianSolver::Create(mesh.value(), pack, arm.options, start_s, layout, arguments.processes);
      if (!created.ok()) return Fail(kExitInvalidInput, created.error().Describe());
      arm.solver = std::make_unique<MeridianSolver>(std::move(created).value());
    }
  }
  const std::uint64_t first_cursor = cursor;
  std::vector<MeridianSolver*> pair;  // the arms of a comparison run, for the lockstep
  for (Arm& arm : arms) pair.push_back(arm.solver.get());

  // ---- output directory -------------------------------------------------------
  // Exclusive creation: an existing directory or file of that name is the
  // refusal.  Messages keep the reason the operating system gave.
  const std::string& output = arguments.output;
  std::ofstream records;  // open on the root
  const int unwritable = OnRoot(group, [&] {
    const Status created = CreateOutputDirectory(output);
    if (!created.ok()) return Fail(kExitFileSystem, created.error().Describe());
    for (const Arm& arm : arms) {
      const Status made_directory = MakeDirectories(output + "/" + kRestartDirectory + "/" + arm.name);
      if (!made_directory.ok()) return Fail(kExitFileSystem, made_directory.error().Describe());
    }
    // Every file is checked after writing; a failed write is exit status 3.
    std::ofstream in_copy(output + "/input.txt", std::ios::binary);
    in_copy << text;
    std::ofstream resolved_copy(output + "/resolved.txt", std::ios::binary);
    resolved_copy << d.canonical_text();
    if (!in_copy.flush() || !resolved_copy.flush()) return Fail(kExitFileSystem, "cannot write input copies in " + output);
    for (Arm& arm : arms) {
      arm.series.open(output + "/series-" + arm.name + ".tsv", std::ios::binary);
      arm.series << SeriesHeader(arm.options.tags);
      if (!arm.series.flush()) return Fail(kExitFileSystem, "cannot write series-" + arm.name + ".tsv in " + output);
    }
    records.open(output + "/restart.tsv", std::ios::binary);
    records << "arm\toutput\tt_s\tdirectory\tidentity\n";
    return kExitSuccess;
  });
  if (unwritable != kExitSuccess) return unwritable;

  // The series archive of every arm.  Cut 0 is the state the invocation
  // starts from.  A recorder that is not published removes its partial
  // directory when it goes out of scope, so every early return below leaves
  // no archive behind.  A run that MPI ends (memory that is not there in
  // another process than the root) leaves the partial directory, which no
  // reader accepts.
  for (Arm& arm : arms) {
    SeriesRunInfo info;
    info.run_id = problem + ":" + d.canonical_sha256().substr(0, 16) + ":" + arm.name;
    info.code_revision = kSourceRevision;
    info.code_tree_digest = kSourceTreeDigest;
    info.compiler = kCompilerIdentity;
    info.frame = kSeriesFrame;
    info.origin = kSeriesOrigin;
    info.clock = kSeriesClock;
    info.eos = kSeriesEos;
    info.composition = kSeriesComposition;
    for (int q = 0; q < arm.options.tags; ++q) info.tag_names.push_back(q == 0 ? std::string(kTagName) : kTagName + std::to_string(q));
    info.capabilities = SeriesCapabilities();
    info.capability_mask = kSeriesCapabilityMask;
    info.scope = PartitionOf(layout, resumed_partition) == std::string(kRestartPayloadDecomposed) ? kSeriesScopeDecomposed : kSeriesScope;
    // The second reading of the front in the tracks (DECISIONS.md item 40).
    info.tracker.surface_fit_half_angle_rad = Solar::kSecondNormalHalfAngle_rad;
    const Result<std::string> config = SeriesConfigText(d.canonical_text(), arm.name, compare, arm.options.sector_cells);
    if (!config.ok()) return Fail(kExitInvalidInput, config.error().Describe());
    info.config_text = config.value();
    Result<MeridianSeriesRecorder> recorder = MeridianSeriesRecorder::Create(output + "/" + arm.name, *arm.solver, info);
    if (!recorder.ok()) return Fail(kExitFileSystem, recorder.error().Describe());
    arm.archive.emplace(std::move(recorder.value()));
    const Status first_cut = arm.archive->Append(*arm.solver);
    if (!first_cut.ok()) return Fail(kExitFileSystem, first_cut.error().Describe());
  }

  // Writes the accepted state of `arm` as the sealed bundle `name` (relative
  // to the output directory), with `cursor` as the number of outputs reached,
  // and lists it in restart.tsv under `key`.  The pair (arm, key) is unique in
  // that file.  `resumable` is recorded in the bundle: false for the state of
  // a refused run.  Every process calls it; the root writes, and it alone knows
  // what it wrote.
  std::uint64_t bundles_written = 0;
  const auto write_bundle = [&](Arm& arm, const std::string& name, const std::string& key, bool resumable,
                                Written* written) -> Status {
    RestartCursor at;
    at.output_cursor = cursor;
    at.outputs_total = outputs_total;
    at.has_next_knot = cursor < outputs_total;
    if (at.has_next_knot) at.next_knot_s = outputs[cursor];
    at.resumable = resumable;
    const MeridianRestart record = arm.solver->Snapshot();
    const auto write = [&]() -> Status {
      const Result<std::string> identity =
          WriteRestartPayload(output + "/" + name, record, payload_config, executable_sha256, at, PartitionOf(layout, resumed_partition));
      if (!identity.ok()) return identity.error();
      records << arm.name << '\t' << key << '\t' << G17(arm.solver->time_s()) << '\t' << name << '\t'
              << identity.value() << '\n';
      if (!records.flush()) return MakeError(Code::io_failure, "amhd-run", "cannot write restart.tsv");
      written->directory = name;
      written->identity = identity.value();
      ++bundles_written;
      return Status::Ok();
    };
    return FromRoot(group, IsRoot(group) ? write() : Status::Ok());
  };
  // A checkpoint: the bundle of every arm at the present output.
  std::uint64_t checkpoint_cursor = cursor;  // output number of the last checkpoint that exists
  const auto write_checkpoint = [&]() -> Status {
    for (Arm& arm : arms) {
      const Status written = write_bundle(arm, CheckpointName(arm.name, cursor), std::to_string(cursor), true, &arm.last_checkpoint);
      if (!written.ok()) return written;
    }
    checkpoint_cursor = cursor;
    return Status::Ok();
  };

  // ---- evolution --------------------------------------------------------------
  int code = kExitSuccess;
  std::string failure;
  // A new run records its initial state (output number 0); a resumed run
  // starts from a checkpoint that exists already.
  if (!resumed) {
    const Status written = write_checkpoint();
    if (!written.ok()) return Fail(kExitFileSystem, written.error().Describe());
  }
  while (cursor < outputs_total && (arguments.max_outputs == 0 || cursor - first_cursor < arguments.max_outputs)) {
    const double previous_s = cursor == 0 ? start_s : outputs[cursor - 1];
    // One arm advances alone, as in every test of the pack; two arms advance
    // in lockstep.  On a refusal every arm keeps its last accepted state, and
    // in lockstep that is the same step for both.
    const Status advanced =
        compare ? MeridianSolver::AdvanceLockstep(pair, outputs[cursor]) : arms[0].solver->AdvanceTo(outputs[cursor]);
    for (Arm& arm : arms) {
      const Result<std::string> row = SeriesRow(*arm.solver);
      if (!row.ok()) return Fail(kExitFileSystem, row.error().Describe());
      const int unwritten = OnRoot(group, [&] {
        arm.series << row.value();
        return arm.series.flush() ? kExitSuccess : Fail(kExitFileSystem, "cannot write series-" + arm.name + ".tsv in " + output);
      });
      if (unwritten != kExitSuccess) return unwritten;
    }
    if (!advanced.ok()) {
      code = kExitEvolutionRefused;
      failure = advanced.error().Describe();
      // C5: "Preserve the rejected candidate's reason without advancing
      // time."  The record of the last accepted state holds both.  It is
      // evidence, marked not resumable.
      for (Arm& arm : arms) {
        const Status written = write_bundle(arm, std::string(kRestartDirectory) + "/" + arm.name + "/" + kRefusedBundle,
                                            kRefusedBundle, false, &arm.refused_state);
        if (!written.ok()) {
          // No manifest will carry the reason of the refusal: print it first.
          Say("evolution refused: " + failure);
          return Fail(kExitFileSystem, written.error().Describe());
        }
      }
      break;
    }
    ++cursor;
    for (Arm& arm : arms) {
      const Status cut = arm.archive->Append(*arm.solver);
      if (!cut.ok()) return Fail(kExitFileSystem, cut.error().Describe());
    }
    // A checkpoint at the first output at or after each multiple of the
    // checkpoint stride.
    if (CheckpointsDue(outputs[cursor - 1], deck.checkpoint_stride_s) > CheckpointsDue(previous_s, deck.checkpoint_stride_s)) {
      const Status written = write_checkpoint();
      if (!written.ok()) return Fail(kExitFileSystem, written.error().Describe());
    }
  }
  // The last output this invocation reached is always a checkpoint, so that a
  // run stopped by --max-outputs can be continued and the final state is kept.
  if (code == kExitSuccess && checkpoint_cursor != cursor) {
    const Status written = write_checkpoint();
    if (!written.ok()) return Fail(kExitFileSystem, written.error().Describe());
  }

  // ---- the series archives ----------------------------------------------------
  // Published with the cuts reached, after a refusal as well: the refused
  // state is not a cut.  Publishing completes the tracks over all cuts.
  for (Arm& arm : arms) {
    arm.archive_cuts = arm.archive->cuts();
    const Result<std::string> identity = arm.archive->Publish();
    if (!identity.ok()) {
      if (code != kExitSuccess) Say("evolution refused: " + failure);
      return Fail(kExitFileSystem, identity.error().Describe());
    }
    arm.archive_identity = identity.value();
    arm.archive.reset();
  }

  // ---- manifest ---------------------------------------------------------------
  const MeridianOptions& options = arms[0].options;
  const bool driven = deck.setup.driver.drive != Solar::Drive::none;
  std::string arm_names;
  for (const Arm& arm : arms) arm_names += (arm_names.empty() ? "" : ",") + arm.name;
  // Peak resident memory of the process [kB] (getrusage; 0 if the system does
  // not report it) and wall seconds of this invocation (E2: "Record wall
  // seconds per case independent of the physics time").
  struct rusage usage {};
  const long peak_resident_kB = ::getrusage(RUSAGE_SELF, &usage) == 0 ? usage.ru_maxrss : 0;
  const double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_start).count();

  const int unrecorded = OnRoot(group, [&] {
    std::ofstream man(output + "/manifest.txt", std::ios::binary);
    man << "schema=" << ManifestSchema(arguments, resumed_partition) << "\nproblem=" << problem << "\nproblem_name=" << pack->Name()
        << "\ngeometry=" << kGeometry << "\ninput_sha256=" << d.input_sha256()
        << "\nresolved_sha256=" << d.canonical_sha256() << "\nexecutable=" << executable.value().first
        << "\nexecutable_sha256=" << executable_sha256 << "\nmu0_H_m=" << kMu0ManifestText
        << "\nsolver=" << options.face.solver->Name() << "\nsolver_description=" << options.face.solver->Description()
        // Item 20, term 5, and item 30: no stage-flux correction exists in two
        // dimensions; `shock-layer` is off in every stage B run.
        << "\nflux_correction=none"
        // The shock-front switch (DECISIONS.md item 35): a second device that
        // selects between two registered face solvers at the faces of marked
        // cells; it changes no flux formula.  The threshold is 0 without it.
        << "\nshock_switch=" << MeridianShockSwitchName(options.shock_switch)
        << "\nshock_switch_threshold=" << G17(options.shock_switch_threshold)
        << "\nreconstruction_order=" << options.order << "\ndrive=" << Solar::DriveName(deck.setup.driver.drive)
        << "\ncompare_columns=" << (compare ? "true" : "false") << "\narms=" << arm_names
        << "\nsubtract_equilibrium=" << (options.subtract_equilibrium ? "true" : "false")
        << "\ngravity_gm_m3_s2=" << G17(options.gm_m3_s2) << "\nheating=" << (options.heating ? "true" : "false")
        << "\npassive_tags=" << options.tags << "\nquadrature_points=" << options.quadrature_points
        << "\npolar_source=" << (options.polar_source_at_face_centroid ? "conical-face-centroid" : "volume-centroid")
        << "\nsector_cells=" << options.sector_cells
        << "\nsector_upper_face_rad=" << G17(deck.theta_face_rad[static_cast<std::size_t>(options.sector_cells)])
        << "\nboundary_inner=" << MeridianBoundaryName(options.inner) << "\nboundary_outer=" << MeridianBoundaryName(options.outer)
        << "\nboundary_lower=" << MeridianBoundaryName(options.lower) << "\nboundary_upper=" << MeridianBoundaryName(options.upper)
        << '\n'
        // Definition 13 of item 30: a driven cap run is a ramp and is not classified.
        << InitialDataManifestLines(driven ? InitialDataClass::unclassified : InitialDataClass::no_jump)
        << "geometry_digest=" << GeometryDigestHex(mesh.value().spherical(), mesh.value().r_face_m(), mesh.value().theta_face_rad())
        << "\nsource_revision=" << kSourceRevision << "\nsource_tree_digest=" << kSourceTreeDigest
        << "\nsource_files=" << kSourceFileCount << "\ncompiler=" << kCompilerIdentity
        << "\nseries_archive=written\nseries_schema=amhd-series-1"
        << "\nresumed_from=" << (resumed ? arguments.restart : std::string("none"))
        << "\nresumed_from_identity=" << (resumed ? arguments.restart_identity : std::string("none"))
        << "\nfirst_output=" << first_cursor << "\noutputs_reached=" << cursor << "\noutputs_total=" << outputs_total
        << "\nrun_complete=" << (cursor == outputs_total ? "true" : "false")
        << "\nrestart_bundles_written=" << bundles_written;
    for (const Arm& arm : arms) {
      const MeridianCounters& n = arm.solver->counters();
      man << '\n' << arm.name << "_accepted_steps=" << n.steps << '\n' << arm.name << "_rejected_attempts=" << n.halvings
          << '\n' << arm.name << "_solver_fallbacks=" << n.face_fallbacks << '\n' << arm.name << "_face_solves=" << n.face_solves
          << '\n' << arm.name << "_shock_cells=" << n.shock_cells << '\n' << arm.name << "_shock_faces=" << n.shock_faces
          << '\n' << arm.name << "_last_checkpoint_directory=" << arm.last_checkpoint.directory
          << '\n' << arm.name << "_last_checkpoint_identity=" << arm.last_checkpoint.identity
          << '\n' << arm.name << "_refused_state_directory=" << arm.refused_state.directory
          << '\n' << arm.name << "_refused_state_identity=" << arm.refused_state.identity
          << '\n' << arm.name << "_series_directory=" << arm.name
          << '\n' << arm.name << "_series_identity=" << arm.archive_identity
          << '\n' << arm.name << "_series_cuts=" << arm.archive_cuts;
    }
    man << "\nwall_s=" << G17(wall_s) << "\npeak_resident_kB=" << peak_resident_kB << '\n'
        << ProcessesManifestLines(arguments, layout, nr, ntheta, resumed_partition)
        << "scope=stage B, EXPERIMENTAL: the driven cap of the solar pack (DECISIONS.md items 20 and 30); "
           "non-rotating; " << HowComputed(arguments, layout, resumed_partition) << "; offline"
        << "\nexit_status=" << code << "\nfailure=" << failure << '\n';
    return man.flush() ? kExitSuccess : Fail(kExitFileSystem, "cannot write manifest in " + output);
  });
  if (unrecorded != kExitSuccess) return unrecorded;
  if (code != kExitSuccess) Say("evolution refused: " + failure);
  return code;
}

}  // namespace AMPS::MHD::Run
