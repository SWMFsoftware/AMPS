// apps/run_shared.hpp -- what the paths of amhd-run have in common: the planar
// path (apps/run.cpp), the spherical-meridian path of part 2, stage A
// (apps/run_meridian.cpp) and the cap path of part 2, stage B
// (apps/run_solar.cpp, only in a build with the solar packs).
//
//   * the command line;
//   * the exit status;
//   * the creation of the output directory;
//   * the output schedule of a run;
//   * the manifest schema token, the text of mu0 and the manifest entry for
//     the class of the initial data (DECISIONS.md item 20, term 5);
//   * what the two-dimensional paths share: the bound on the cell count, the
//     layout of the restart bundles, the exact number format and the checks
//     of a restart;
//   * a run on several processes: who prints, reads and writes, how the mesh
//     is cut, and what the manifest says about it.
//
// Nothing here holds state but Speaks().  Times are in seconds since the start
// of the run.
#pragma once

#include <sys/stat.h>

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_layout.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/process_group.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Run {

// ---------------------------------------------------------------------------
// Exit status of amhd-run
// ---------------------------------------------------------------------------
inline constexpr int kExitSuccess = 0;
// A physical or numerical refusal during evolution; what was reached at the
// last accepted step is written.
inline constexpr int kExitEvolutionRefused = 1;
// Invalid or unsupported input: deck, command line, or a restart that is
// damaged or does not belong to the run.
inline constexpr int kExitInvalidInput = 2;
// The system refused a resource: the file system refused an operation, the
// output directory exists, or memory ran out (std::bad_alloc, caught in main).
inline constexpr int kExitFileSystem = 3;

// Whether this process prints: true but in the processes of a run on several
// that are not its root (set once, in main), so that a message that all find
// appears once.
inline bool& Speaks() {
  static bool speaks = true;
  return speaks;
}
// Prints `message` on the error stream.
inline void Say(const std::string& message) {
  if (Speaks()) std::cerr << "amhd-run: " << message << '\n';
}
// Prints `message` on the error stream and returns `code`.
inline int Fail(int code, const std::string& message) {
  Say(message);
  return code;
}

// ---------------------------------------------------------------------------
// Output directory
// ---------------------------------------------------------------------------
// Creates the output directory `path` for this invocation alone.  Both paths
// of amhd-run call it, and neither writes anything before it succeeds.
//
// The last component is created with one mkdir(2), which is exclusive: when
// anything has that name already (a directory, a regular file, a symbolic
// link, also a dangling one) the call fails with EEXIST and the run is
// refused.  Of two invocations given the same --output exactly one proceeds;
// a test for existence followed by a creation that accepts an existing
// directory could let both through.  Missing parent directories are created
// first, and those may exist.
//
// Code::io_failure in every failing case.  The detail begins with "output
// directory exists" for EEXIST and otherwise carries the reason the operating
// system gave.  Trailing slashes are not part of the name.
inline Status CreateOutputDirectory(const std::string& path) {
  const char* op = "CreateOutputDirectory";
  std::size_t length = path.size();
  while (length > 1 && path[length - 1] == '/') --length;
  const std::string leaf = path.substr(0, length);
  if (leaf.empty()) return MakeError(Code::invalid_input, op, "empty path");
  const std::size_t slash = leaf.find_last_of('/');
  if (slash != std::string::npos && slash > 0) {
    const Status parents = MakeDirectories(leaf.substr(0, slash));
    if (!parents.ok()) return parents;
  }
  if (::mkdir(leaf.c_str(), 0755) != 0) {
    if (errno == EEXIST) return MakeError(Code::io_failure, op, "output directory exists; refusing to overwrite " + leaf);
    return MakeError(Code::io_failure, op, "cannot create " + leaf + ": " + std::strerror(errno));
  }
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// Command line
// ---------------------------------------------------------------------------
//   amhd-run --input DECK --output DIR
//            [--max-outputs N] [--restart BUNDLE --restart-identity HEX]
//            [--compare-columns] [--grid PRxPTHETA]
// --max-outputs, --restart and --restart-identity exist for the
// two-dimensional paths only, --compare-columns for the cap path only, and
// --grid for the two-dimensional paths of a program built with MPI.
struct Arguments {
  std::string input;             // --input: the deck
  std::string output;            // --output: the directory to create
  // --restart: directory of a restart payload `amhd-restart-1` written by an
  // earlier run of the same deck ("" = start from the initial data), and
  // --restart-identity: its identity (64 lowercase hex characters), taken
  // from that run's restart.tsv or manifest.  Both or neither.
  std::string restart;
  std::string restart_identity;
  // --max-outputs N: stop cleanly after N outputs of this invocation
  // (N >= 1).  0 = not given: run to the end of the schedule.
  std::uint64_t max_outputs = 0;
  // --compare-columns (the one option without a value; proposal Appendix E2):
  // besides the coupled run of the deck, run its twin of matched radial
  // columns in lockstep (apps/run_solar.cpp).
  bool compare_columns = false;
  // --grid PRxPTHETA: the number of parts in radius and in angle; 0 = not
  // given (ChooseLayout).
  int grid_r = 0, grid_theta = 0;

  // Not of the command line: the processes of the run and what the manifest
  // says about them, set in main.  Null and empty in a program without MPI,
  // which runs in one process.
  std::shared_ptr<ProcessGroup> processes;
  std::string mpi_library;  // version text of the MPI library
  std::string mpi_hosts;    // machine of every process, in their order, separated by commas
};

// ---------------------------------------------------------------------------
// A run on several processes (DECISIONS.md items 65 and 79; EXPERIMENTAL,
// development evidence only)
// ---------------------------------------------------------------------------
// Every process runs the same program on the same deck.  The solver, the
// recorder of the archive and what is derived from the deck are the matter of
// all; files are read and written by the root alone, and only the root prints.
// Every decision to end the run is the same on every process, because it rests
// on what the root sent (OnRoot) or on what all compute alike.

// Work of the root alone that ends in an exit status (0: go on), which every
// process receives.  `work` prints its own message.  Without a group: work().
template <class Work>
int OnRoot(ProcessGroup* group, Work work) {
  std::int64_t code = IsRoot(group) ? work() : 0;
  if (group != nullptr) group->Broadcast(0, &code, sizeof code);
  return static_cast<int>(code);
}

// Path and SHA-256 of the executable of the run.  Code::invalid_input when the
// processes do not run the same file: equal results rest on that.
inline Result<std::pair<std::string, std::string>> ExecutableOfRun(ProcessGroup* group) {
  const Result<std::pair<std::string, std::string>> own = ExecutableIdentity();
  Status st = FirstFailure(group, own.ok() ? Status::Ok() : Status(own.error()));
  if (!st.ok()) return st.error();
  std::string of_root = own.value().second;
  BroadcastText(group, 0, &of_root);
  st = FirstFailure(group, of_root == own.value().second
                               ? Status::Ok()
                               : Status(MakeError(Code::invalid_input, "amhd-run", "the processes do not run the same executable file")));
  if (!st.ok()) return st.error();
  return own;
}

// How a mesh of nr x ntheta cells is cut: the grid of the command line, or
// radial slabs, one for each process and at most as many as the mesh allows
// (at least kMeridianMinimumCut cells each).  One piece without a group.
// Code::invalid_input for a grid that the mesh or the number of processes does
// not allow.
inline Result<MeridianLayout> ChooseLayout(const Arguments& arguments, int nr, int ntheta) {
  const int size = arguments.processes ? arguments.processes->size() : 1;
  const bool given = arguments.grid_r > 0;
  const int pr = given ? arguments.grid_r : std::max(1, std::min(size, nr / kMeridianMinimumCut));
  const int ptheta = given ? arguments.grid_theta : 1;
  const Result<MeridianLayout> made = MeridianLayout::Create(nr, ntheta, pr, ptheta);
  if (!made.ok()) return made;
  if (made.value().pieces() > size)
    return MakeError(Code::invalid_input, "amhd-run",
                     "--grid " + std::to_string(pr) + "x" + std::to_string(ptheta) + " has " + std::to_string(made.value().pieces()) +
                         " pieces and the run " + std::to_string(size) + " processes: each piece needs a process");
  return made.value().pieces() == 1 ? MeridianLayout() : made.value();
}

// Value of `partition` of the restart bundles of a run: with several pieces,
// or when it continues a bundle of such a run, the accumulators of its ledgers
// contain sums over pieces.  The label therefore stays through every later
// restart (DECISIONS.md item 80).
// `resumed_partition`: of the bundle the run was resumed from, or "none".
inline const char* PartitionOf(const MeridianLayout& layout, const std::string& resumed_partition) {
  return layout.pieces() > 1 || resumed_partition == kRestartPayloadDecomposed ? kRestartPayloadDecomposed : kRestartPayloadPartition;
}

// The words of the manifest's scope for how the run was computed.
inline std::string HowComputed(const Arguments& arguments, const MeridianLayout& layout, const std::string& resumed_partition) {
  if (!arguments.processes || arguments.processes->size() == 1)
    return resumed_partition == kRestartPayloadDecomposed ? "1 process, continues a run on several pieces, development evidence" : "serial";
  return std::to_string(arguments.processes->size()) + " processes, " + std::to_string(layout.pieces()) +
         (layout.pieces() == 1 ? " piece" : " pieces") + ", development evidence";
}

// Whether the manifest says how the run was shared out: it has several
// processes, or it continues a bundle with the partition of a cut run.  Any
// other run writes the manifest of a program without MPI.
inline bool TellsProcesses(const Arguments& arguments, const std::string& resumed_partition) {
  return arguments.processes && (arguments.processes->size() > 1 || resumed_partition == kRestartPayloadDecomposed);
}

// The lines that such a manifest adds, each LF-terminated; otherwise empty.
inline std::string ProcessesManifestLines(const Arguments& arguments, const MeridianLayout& layout, int nr, int ntheta,
                                          const std::string& resumed_partition) {
  if (!TellsProcesses(arguments, resumed_partition)) return std::string();
  // First index of every part and the end of the last.
  const auto cuts = [&](int parts, int cells, auto cut) {
    std::string text = "0";
    for (int part = 1; part < parts; ++part) text += "," + std::to_string(cut(part));
    return text + "," + std::to_string(cells);
  };
  return "mpi_processes=" + std::to_string(arguments.processes->size()) + "\nmpi_grid=" + std::to_string(layout.pr()) + "x" +
         std::to_string(layout.ptheta()) + "\nmpi_radial_cuts=" + cuts(layout.pr(), nr, [&](int a) { return layout.radial_cut(a); }) +
         "\nmpi_angular_cuts=" + cuts(layout.ptheta(), ntheta, [&](int b) { return layout.angular_cut(b); }) +
         "\nmpi_library=" + arguments.mpi_library + "\nmpi_hosts=" + arguments.mpi_hosts + "\nrestart_partition=" + PartitionOf(layout, resumed_partition) +
         "\nresumed_from_partition=" + resumed_partition + "\n";
}

// ---------------------------------------------------------------------------
// Output schedule
// ---------------------------------------------------------------------------
// Largest number of outputs of one run (each output is a file per cell).
inline constexpr double kMaxOutputs = 10000.0;
// A multiple of the stride is an output only while it lies below the stop
// time by more than this relative margin, so that a stride that divides the
// stop time up to rounding does not produce a second output next to the last.
inline constexpr double kStopMargin = 1e-15;

// Output times [s] of a run that starts at 0: k * stride_s for k = 1, 2, ...
// while below stop_s, then stop_s itself; ascending, the last one is stop_s.
// The integrator lands exactly on each.  No output is taken at the start.
// Both arguments must be positive and finite (the deck schema guarantees
// it).  Code::invalid_input when more than kMaxOutputs would result.
inline Result<std::vector<double>> OutputTimes(double stop_s, double stride_s) {
  if (!(stop_s / stride_s <= kMaxOutputs))
    return MakeError(Code::invalid_input, "OutputTimes",
                     "stop_s / output_stride_s exceeds " + std::to_string(static_cast<int>(kMaxOutputs)) + " outputs");
  std::vector<double> times;
  for (long k = 1; static_cast<double>(k) * stride_s < stop_s * (1.0 - kStopMargin); ++k)
    times.push_back(static_cast<double>(k) * stride_s);
  times.push_back(stop_s);
  return times;
}

// ---------------------------------------------------------------------------
// Manifest
// ---------------------------------------------------------------------------
// Schema token of manifest.txt.  Version 2 added the two keys below to the
// key set of version 1; the spherical-meridian path has further keys of its
// own (apps/run_meridian.cpp).  Version 3 has the keys of version 2 and a
// third value, `unclassified`, of `initial_data_contain_shock_jump`
// (DECISIONS.md item 29): a reader that knows `true` and `false` only must
// not take the new value for either.
inline constexpr const char* kManifestSchema = "amhd-run-manifest-3";
// Version 4 is written on the two-dimensional paths where TellsProcesses says
// so: the keys of version 3 and those of ProcessesManifestLines (DECISIONS.md
// items 79 and 80).
inline constexpr const char* kManifestSchemaProcesses = "amhd-run-manifest-4";
inline const char* ManifestSchema(const Arguments& arguments, const std::string& resumed_partition) {
  return TellsProcesses(arguments, resumed_partition) ? kManifestSchemaProcesses : kManifestSchema;
}

// Value of the manifest key `mu0_H_m` in both paths: the decimal text of the
// vacuum permeability kMu0 [H/m] (amps_mhd/state.hpp), as the planar manifest
// has printed it since part 1.  The text is a second spelling of that
// constant; tests/test_run_meridian.cpp checks that it converts to kMu0 bit
// for bit, so the two cannot drift apart unnoticed.
inline constexpr const char* kMu0ManifestText = "1.25663706212e-6";

// Scope rule in software (DECISIONS.md item 20, term 5): "Each run manifest
// records whether the initial data contain a shock jump, and such runs carry
// the limitation label."  The rule itself is DECISIONS.md item 19: "The
// qualified scope is smoothly driven shocks and contacts.  A shock started
// from a jump in the initial data is outside it."
//
// PROPOSED WORDING.  No label text existed in the code or the receipts when
// this was written; the line below is composed from the phrases of item 19
// and of the receipts ("ACCEPTED LIMITATION") and awaits the owner's
// approval.  It is a statement about scope, never a result.
inline constexpr const char* kLimitationNone = "none";
inline constexpr const char* kLimitationInitialJump =
    "ACCEPTED LIMITATION: a shock started from a jump in the initial data is outside the qualified scope "
    "(DECISIONS.md item 19)";

// A driven piston whose speed rises over a ramp.  The owner decided on
// 20 December 2026 (DECISIONS.md item 29) that EVERY planar-piston run
// carries a label until a threshold for the ramp time is set: a ramp far
// shorter than the time the gas needs to respond starts what is in effect a
// shock from a jump (measured: ramp_s = 1e-9 s reproduces the sudden start
// to 3.6e-10), and no approved rule separates such a ramp from a smooth one.
// The line states that open question; it does not say that the run is
// outside the qualified scope.  PROPOSED WORDING, like the line above.
inline constexpr const char* kLimitationUnclassifiedRamp =
    "NOT CLASSIFIED: a piston with a ramp is inside the qualified scope only if the ramp drives the shock smoothly, "
    "and no approved rule decides that from the ramp time (DECISIONS.md items 19 and 29)";

// Class of the initial data as the manifest states it.
enum class InitialDataClass {
  no_jump,       // `false`, label `none`
  jump,          // `true`, the limitation label of item 19
  unclassified,  // `unclassified`, the label of item 29 (a piston with a ramp)
};
inline InitialDataClass ClassOfJump(bool initial_data_contain_shock_jump) {
  return initial_data_contain_shock_jump ? InitialDataClass::jump : InitialDataClass::no_jump;
}

// The two manifest lines, each LF-terminated.
inline std::string InitialDataManifestLines(InitialDataClass c) {
  const char* value = "false";
  const char* label = kLimitationNone;
  if (c == InitialDataClass::jump) {
    value = "true";
    label = kLimitationInitialJump;
  } else if (c == InitialDataClass::unclassified) {
    value = "unclassified";
    label = kLimitationUnclassifiedRamp;
  }
  return std::string("initial_data_contain_shock_jump=") + value + "\nlimitation_label=" + label + "\n";
}

// ---------------------------------------------------------------------------
// Shared by the two-dimensional paths (apps/run_meridian.cpp, stage A, and
// apps/run_solar.cpp, stage B)
// ---------------------------------------------------------------------------
// Largest number of cells of one run, nr * ntheta.  PROPOSED value: it bounds
// the resources of a run and says nothing about physics.  2^24 cells is 32
// times the finest mesh the proposal names for this solver (512 x 1024,
// Appendix B2).  A run of 256 x 512 cells was measured at about 1.2 kB of
// memory and 72 bytes of restart record per cell, which puts a run at the
// bound near 20 GB of memory and 1.2 GB per output.  Without it the limit of
// the mesh for each direction (kMeridianMaxCellsPerDirection) admits 2^40
// cells, a deck that no machine holds.  A deck above the bound is refused as
// invalid input (exit status 2); a deck below it that the machine still
// cannot hold ends with exit status 3 (apps/run.cpp, main).
inline constexpr std::uint64_t kMaxCells = std::uint64_t{1} << 24;

// Layout of the restart bundles inside the output directory.
inline constexpr char kRestartDirectory[] = "restart";
// Digits of a bundle directory name: output numbers run to kMaxOutputs.
inline constexpr int kCursorDigits = 5;
// Bundle of the last accepted state of a refused run, inside kRestartDirectory.
inline constexpr char kRefusedBundle[] = "refused";

// Directory of the restart bundle number `cursor`, relative to the output
// directory (stage A layout: restart/NNNNN).
inline std::string RestartName(std::uint64_t cursor) {
  char name[32];
  std::snprintf(name, sizeof name, "%s/%0*llu", kRestartDirectory, kCursorDigits, static_cast<unsigned long long>(cursor));
  return name;
}

// `%.17g`: the shortest fixed format that returns every binary64 exactly.
inline std::string G17(double value) {
  char text[40];
  std::snprintf(text, sizeof text, "%.17g", value);
  return text;
}

// Exit status for a refused restart: a file-system failure is 3, a payload
// that is damaged, foreign or of another schema is invalid input.
inline int RestartExit(const Error& error) { return error.code == Code::io_failure ? kExitFileSystem : kExitInvalidInput; }

// Whether the path `output` (which need not exist) names the existing
// directory `bundle` or a place inside it.  Both are compared as canonical
// absolute paths: symbolic links, `.` and `..` are resolved for every
// component that exists (all of `bundle`; of `output` its leading part that
// exists), and the remaining components are normalised as text.
// Code::io_failure when the file system cannot resolve a path.
inline Result<bool> LiesAtOrBelow(const std::string& output, const std::string& bundle) {
  namespace fs = std::filesystem;
  const auto unresolved = [](const std::string& path, const std::error_code& why) {
    return MakeError(Code::io_failure, "amhd-run", "cannot resolve the path " + path + ": " + why.message());
  };
  std::error_code ec;
  const fs::path inner = fs::canonical(bundle, ec);
  if (ec) return unresolved(bundle, ec);
  const fs::path absolute = fs::absolute(output, ec);
  if (ec) return unresolved(output, ec);
  const fs::path outer = fs::weakly_canonical(absolute, ec);
  if (ec) return unresolved(output, ec);
  // `outer` is at or below `inner` when every component of `inner` leads it.
  fs::path::const_iterator b = outer.begin();
  for (fs::path::const_iterator a = inner.begin(); a != inner.end(); ++a, ++b)
    if (b == outer.end() || *a != *b) return false;
  return true;
}

// ---------------------------------------------------------------------------
// The spherical-meridian path (apps/run_meridian.cpp)
// ---------------------------------------------------------------------------
// Deck tokens (`problem=`) that select it.
const std::vector<std::string>& MeridianProblems();
bool IsMeridianProblem(const std::string& problem);
// Runs the deck `text` (the verbatim input bytes) whose problem token is
// `problem`; returns the exit status of amhd-run.
int RunMeridian(const std::string& text, const std::string& problem, const Arguments& arguments);

// ---------------------------------------------------------------------------
// The cap path of stage B (apps/run_solar.cpp)
// ---------------------------------------------------------------------------
// Defined only in a build with the solar packs (CMake option AMHD_SOLAR;
// apps/run.cpp refers to them under AMHD_SOLAR_ENABLED).  A build without the
// packs has no such code, and its amhd-run refuses the problem as not
// enabled.
// Deck tokens (`problem=`) that select it: solar-cap-1.
const std::vector<std::string>& SolarProblems();
bool IsSolarProblem(const std::string& problem);
// Runs the deck `text` (the verbatim input bytes) whose problem token is
// `problem`; returns the exit status of amhd-run.
int RunSolar(const std::string& text, const std::string& problem, const Arguments& arguments);

}  // namespace AMPS::MHD::Run
