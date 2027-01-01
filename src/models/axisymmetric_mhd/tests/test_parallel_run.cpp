// tests/test_parallel_run.cpp
//
// The six rows `mpi.run.` of the group `parallel-mpi`: the PROGRAM amhd-run on
// several MPI processes against the same program on one.  STATUS: EXPERIMENTAL
// (step MP4).  The rows, their gates and their exemptions are frozen in
// PARALLEL_TEST_PROPOSAL_v1.md, Section 5.3, with the case of two programs of
// PT-13 (DECISIONS.md items 84 and 85); the rules for every row are in its
// Section 2.
//
//   amhd-test-parallel-run --group-dir DIR --group parallel-mpi --test-name NAME
//       --run PROGRAM --launcher NAME --examples DIR
//       [--only ring|cap|restart|labels|refusals|failure]
//
// This program is serial and holds nothing of MPI.  It starts
//   <launcher> -np N --bind-to none <amhd-run> ...
// and, for the reference, amhd-run without the launcher.
//
//   mpi.run.ring, mpi.run.cap   the magnetic ring; the driven cap with both
//       arms, a tag and the shock-front switch.  4 processes with --grid 2x2,
//       4x1 and 1x4 against one process: exit status, set of files, every table
//       entry, every array element, every key and every value of the records.
//   mpi.run.restart    stopped on 4 processes, continued on 2 and on 1, against
//       the uninterrupted run on one process.  Ring: 4 -> 2 -> 1 and 4 -> 1;
//       cap in one arm: 4 -> 2 and 4 -> 1.
//   mpi.run.labels     what the files say about how the run was made.
//   mpi.run.refusals   runs that must not start.
//   mpi.run.failure    a run that the solver refuses in the middle, and an
//       output directory that cannot be made.
//
// Measured value: the number of values that differ.  Gate: 0.  A row that
// compared nothing, or whose case did not do what it is named for, is ERROR.
//
// Entries that differ by design, and the condition that each must still meet
//   * Ledger terms: columns (sector_)residual_* and (sector_)scale_* of the
//     series tables, the terms of kLedgerTerms in ledger.tsv of an archive, and
//     the accumulators of a restart record (Accumulators).  Every line closes
//     within 1e-10 of its scale (section 11).  For ring and cap each digit is
//     also that of the library's solver, which this program builds from the same
//     deck, cuts into the same grid without processes, and advances to the same
//     times.  WITNESS: on at least one grid these digits are not those of the
//     run in one piece.  So equal digits say that amhd-run used the grid.
//   * Digests: each is computed here from the bytes of the directory that it
//     stands in.  Those of the field and of the geometry are composed here from
//     the documented byte strings (amps_mhd/meridian_output.hpp).
//   * The words on how the run was made: from the command line (Words).
//   * wall_s and peak_resident_kB: free, but the keys must be there.
// The surface tables of an archive (tracks/) are fits in time over all cuts of
// that archive.  They are compared for whole runs, not for the parts of a run
// that was stopped; of those only the digests are checked.
//
// Children.  Each has a time limit and a session of its own.  When it has ended,
// a process that is left in that session counts as a difference and is ended by
// its process number.  When this program is killed, the kernel sends SIGTERM to
// the child, and the launcher ends its processes.
//
// Files: <group-dir>/artifacts/<test-name>/<family>/, or <family>-2 and so on
// when that exists.  Nothing is removed or overwritten.  Units: SI; times in
// seconds since the start of a run.
#include <sys/prctl.h>
#include <sys/stat.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/meridian_layout.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/sha256.hpp"
#include "amps_mhd/state.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

constexpr double kClosureLimit = 1e-10;  // of the scale of a ledger line (section 11)
// Time limits [s] of one child.  They only end what waits for ever.  amhd-run
// waits until each file of a bundle is on the disk, so that a run of one second
// took minutes beside other programs that keep the disk busy.
constexpr double kRunLimit_s = 600.0;      // for one that computes
constexpr double kRefusalLimit_s = 120.0;  // for one that must not start
constexpr double kGrace_s = 5.0;           // for processes to disappear after a stop
constexpr int kProcesses = 4;              // of the rows in Section 5.3
constexpr int kMinimumCut = 4;             // cells of a part of a cut direction (typed here)
constexpr char kSerialPartition[] = "serial-one-process";
constexpr char kCutPartition[] = "decomposed-whole-mesh";
constexpr char kSerialWords[] = "; serial; ";  // in the scope of the manifest of a run on one process
const std::vector<std::string> kNewKeys = {"mpi_processes", "mpi_grid", "mpi_radial_cuts", "mpi_angular_cuts", "mpi_library", "mpi_hosts",
                                           "restart_partition", "resumed_from_partition"};
const std::set<std::string> kLedgerTerms = {"boundary", "source", "equilibrium", "residual", "cumulative_residual", "cumulative_scale",
                                            "inflow_inner", "inflow_outer", "inflow_lower", "inflow_upper"};

// ---------------------------------------------------------------------------
// What a row found
// ---------------------------------------------------------------------------
struct Tally {
  long compared = 0, different = 0;
  std::string first;      // the first difference
  double closure = 0.0;   // largest residual over scale of a ledger line
  std::string closure_at;

  // `n` values of which `wrong` differ; `what` names the first of them.
  void Add(long n, long wrong, const std::function<std::string()>& what) {
    compared += n;
    if (wrong == 0) return;
    const std::string text = what();
    if (different == 0) first = text;
    different += wrong;
    if (++shown_ <= 40) std::cerr << "DIFFERENCE  " << text << '\n';
  }
  void Same(const std::string& where, const std::string& got, const std::string& expected) {
    Add(1, got == expected ? 0 : 1, [&] {
      // Of a long text the part around the first character that differs.
      std::size_t at = 0;
      while (at < std::min(got.size(), expected.size()) && got[at] == expected[at]) ++at;
      const std::size_t from = std::max(got.size(), expected.size()) > 200 && at > 80 ? at - 80 : 0;
      const auto part = [&](const std::string& text) { return (from > 0 ? "'..." : "'") + text.substr(from, 200) + "'"; };
      return where + ": " + part(got) + " instead of " + part(expected);
    });
  }
  // One line of a ledger.  A line without a scale must have the residual zero.
  void Closes(const std::string& where, double residual, double scale) {
    const double ratio = scale > 0.0 ? std::fabs(residual) / scale : residual == 0.0 && scale == 0.0 ? 0.0 : INFINITY;
    if (!(ratio <= closure)) {
      closure = ratio;
      closure_at = where;
    }
    Add(1, ratio <= kClosureLimit ? 0 : 1, [&] { return where + ": the ledger closes to " + Fmt(ratio) + " of its scale only"; });
  }

 private:
  int shown_ = 0;
};

// Writes a row.  `unmet`: what the case failed to exercise ("" if nothing).
void Finish(Rows& rows, const std::string& name, const Tally& t, const std::string& unmet, const std::string& oracle, double elapsed_s,
            Extra extra) {
  if (t.compared == 0 || !unmet.empty()) {
    rows.Error(name, (unmet.empty() ? "no value was compared" : "the case did not do what it is named for: " + unmet) +
                         (t.different == 0 ? "" : "; besides, " + std::to_string(t.different) + " values differ, the first: " + t.first));
    return;
  }
  extra.insert(extra.begin(), {"values_compared", static_cast<double>(t.compared)});
  if (!t.closure_at.empty()) extra.push_back({"largest_ledger_closure", t.closure});
  rows.Judge(name, t.different == 0, static_cast<double>(t.different), 0.0, "==", "differing values", oracle,
             t.different == 0 ? std::to_string(t.compared) + " values, none different" : "first difference: " + t.first,
             t.different == 0 ? t.closure_at : t.first, elapsed_s, std::move(extra));
}

// ---------------------------------------------------------------------------
// Text
// ---------------------------------------------------------------------------
std::string G17(double x) {
  char text[40];
  std::snprintf(text, sizeof text, "%.17g", x);
  return text;
}
std::string Padded(int n, int digits) {
  char text[32];
  std::snprintf(text, sizeof text, "%0*d", digits, n);
  return text;
}
std::vector<std::string> Split(const std::string& text, char at) {
  std::vector<std::string> parts(1);
  for (const char c : text) {
    if (c == at)
      parts.emplace_back();
    else
      parts.back() += c;
  }
  return parts;
}
bool Begins(const std::string& text, const std::string& head) { return text.compare(0, head.size(), head) == 0; }
bool Ends(const std::string& text, const std::string& tail) {
  return text.size() >= tail.size() && text.compare(text.size() - tail.size(), tail.size(), tail) == 0;
}

// A tab-separated table, the header as line 0 and the end of the text as a last
// empty line.  A text without tabs is a table of one column.
using Table = std::vector<std::vector<std::string>>;
Table ReadTable(const std::string& text) {
  Table table;
  for (const std::string& line : Split(text, '\n')) table.push_back(Split(line, '\t'));
  return table;
}

// The entries of a key=value text, in their order.
using Entries = std::vector<std::pair<std::string, std::string>>;
Entries ReadEntries(const std::string& text) {
  Entries entries;
  for (const std::string& line : Split(text, '\n')) {
    const std::size_t eq = line.find('=');
    if (!line.empty()) entries.push_back({line.substr(0, eq), eq == std::string::npos ? std::string() : line.substr(eq + 1)});
  }
  return entries;
}
std::string KeysOf(const Entries& entries) {
  std::string keys;
  for (const auto& e : entries) keys += e.first + " ";
  return keys;
}

// ---------------------------------------------------------------------------
// Decks: an example with some keys changed, added or (value "") left out
// ---------------------------------------------------------------------------
std::string Deck(const std::string& examples, const std::string& name, Entries changes) {
  const std::string text = ReadFile(examples + "/" + name);
  Require(!text.empty(), "the example deck " + examples + "/" + name + " cannot be read");
  std::string out;
  for (const std::string& line : Split(text.substr(0, text.find_last_not_of('\n') + 1), '\n')) {
    std::string kept = line + "\n";
    for (auto& change : changes) {
      if (!Begins(line, change.first + "=")) continue;
      kept = change.second.empty() ? "" : change.first + "=" + change.second + "\n";
      change.first.clear();
    }
    out += kept;
  }
  for (const auto& change : changes)
    if (!change.first.empty()) out += change.first + "=" + change.second + "\n";
  return out;
}

// ---------------------------------------------------------------------------
// Child processes with a time limit
// ---------------------------------------------------------------------------
struct Ending {
  int exit_status = -1;  // -1: stopped at the limit, or ended by a signal
  bool in_time = false;
  int left_behind = 0;  // processes of its session that outlived it
  double seconds = 0.0;
  std::string out, err;
};

// The live processes of the session `session` (field 6 of /proc/N/stat).
std::vector<pid_t> ProcessesOfSession(pid_t session) {
  std::vector<pid_t> found;
  std::error_code ec;
  for (fs::directory_iterator at("/proc", ec), end; !ec && at != end; at.increment(ec)) {
    const std::string name = at->path().filename().string();
    if (name.find_first_not_of("0123456789") != std::string::npos) continue;
    const std::string stat = ReadFile("/proc/" + name + "/stat");
    const std::size_t after = stat.rfind(')');  // the name of the program may hold blanks
    if (after == std::string::npos) continue;
    std::istringstream fields(stat.substr(after + 1));
    std::string state;
    long parent = 0, group = 0, of_session = 0;
    fields >> state >> parent >> group >> of_session;
    if (of_session == session && state != "Z" && state != "X") found.push_back(static_cast<pid_t>(std::stol(name)));
  }
  return found;
}

// Runs `command` (looked up in PATH) for at most `limit_s`; its two output
// streams go to `log`.out and `log`.err.  `patient`: tells Open MPI not to end
// the other processes when one returns a status other than 0, so that one that
// waits is seen; the launcher then returns 0 whatever the processes return.
Ending RunBounded(const std::vector<std::string>& command, const std::string& log, double limit_s, bool patient = false) {
  Ending ending;
  std::vector<char*> argv;
  for (const std::string& word : command) argv.push_back(const_cast<char*>(word.c_str()));
  argv.push_back(nullptr);
  const std::string out = log + ".out", err = log + ".err";
  const auto t0 = std::chrono::steady_clock::now();
  const pid_t self = ::getpid();
  const pid_t child = ::fork();
  if (child == 0) {
    ::setsid();
    ::prctl(PR_SET_PDEATHSIG, SIGTERM);
    if (::getppid() != self) ::_exit(127);  // the parent ended before the line above
    if (patient) ::setenv("OMPI_MCA_orte_abort_on_non_zero_status", "0", 1);
    // A plugin of the hardware library of Open MPI asks the X server and
    // writes "No protocol specified" on the error stream: left out.
    ::setenv("HWLOC_COMPONENTS", "-gl", 0);
    const int in = ::open("/dev/null", O_RDONLY);
    const int to = ::open(out.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644), errors = ::open(err.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644);
    if (in < 0 || to < 0 || errors < 0 || ::dup2(in, 0) < 0 || ::dup2(to, 1) < 0 || ::dup2(errors, 2) < 0) ::_exit(127);
    ::execvp(argv[0], argv.data());
    ::_exit(127);
  }
  Require(child > 0, "a child process cannot be started");
  const auto pause = [] { std::this_thread::sleep_for(std::chrono::milliseconds(5)); };
  int status = 0;
  bool ended = false;
  const auto wait_until = [&](double deadline_s) {
    while (!(ended = ended || ::waitpid(child, &status, WNOHANG) == child) && Since(t0) < deadline_s) pause();
  };
  wait_until(limit_s);
  ending.in_time = ended;
  if (!ended) {
    ::kill(child, SIGTERM);  // the launcher ends its processes
    wait_until(limit_s + kGrace_s);
  }
  if (ended && ending.in_time && WIFEXITED(status)) ending.exit_status = WEXITSTATUS(status);
  ending.seconds = Since(t0);
  // Whatever is left of the session: a moment to end by itself, then by force.
  std::vector<pid_t> left = ProcessesOfSession(child);
  for (const auto t1 = std::chrono::steady_clock::now(); ended && !left.empty() && Since(t1) < kGrace_s; left = ProcessesOfSession(child)) pause();
  ending.left_behind = static_cast<int>(left.size());
  for (const pid_t one : left) ::kill(one, SIGKILL);
  if (!ended) ::waitpid(child, &status, 0);
  ending.out = ReadFile(out);
  ending.err = ReadFile(err);
  return ending;
}

// What amhd-run, and anything but the launcher, wrote on the error stream.  The
// launcher puts what it has to say between two lines of dashes.
std::vector<std::string> Messages(const std::string& err) {
  std::vector<std::string> messages;
  bool launcher = false;
  for (const std::string& line : Split(err, '\n')) {
    if (line.size() >= 20 && line.find_first_not_of('-') == std::string::npos)
      launcher = !launcher;
    else if (!line.empty() && (!launcher || Begins(line, "amhd-run: ")))
      messages.push_back(line);
  }
  return messages;
}
std::string Joined(const std::vector<std::string>& lines) {
  std::string text;
  for (const std::string& line : lines) text += (text.empty() ? "" : " | ") + line;
  return text;
}

// ---------------------------------------------------------------------------
// The runs
// ---------------------------------------------------------------------------
// One invocation of amhd-run, as the table of runs below names it.
struct Job {
  std::string deck;      // name of the deck
  int processes = 0;     // 0: without the launcher
  std::string grid;      // value of --grid, "" when it is not given
  int max_outputs = 0;   // 0: to the end
  std::string from;      // the run whose last bundle it continues, "" for none
  bool compare = false;  // --compare-columns
};

struct Run {
  std::string name, directory;
  Job job;
  const Run* from = nullptr;
  Ending ending;
  std::string bundle = "none", identity = "none";  // what it was told to continue
  std::set<std::string> files;                     // relative names; those of directories end with '/'
  std::map<std::string, std::string> text;         // of every file
  std::map<std::string, MeridianRestart> records;  // of every record.bin that decodes
  // How the command line cuts the mesh (Section 11.11.11 of the manual).
  int nr = 0, ntheta = 0, pr = 1, ptheta = 1;

  std::string at(const std::string& file) const {
    const auto it = text.find(file);
    return it == text.end() ? std::string() : it->second;
  }
  // The partition of its bundles: from the first cut of a chain on.
  bool decomposed() const { return pr * ptheta > 1 || (from && from->decomposed()); }
  std::vector<std::string> bundles() const {  // directories with a seal, each with a trailing '/'
    std::vector<std::string> found;
    for (const std::string& file : files)
      if (Ends(file, "/SEALED")) found.push_back(file.substr(0, file.size() - 6));
    return found;
  }
  std::string root_of(const std::string& bundle_directory) const {
    return bundle_directory + (files.count(bundle_directory + "restart.txt") ? "restart.txt" : "series.txt");
  }
};

// First cell of every part and the end of the last, cut(a) = floor(a n / parts).
// Written here a second time; the case is an ERROR if a part is too small.
std::vector<int> Cuts(int n, int parts) {
  std::vector<int> cuts;
  for (int a = 0; a <= parts; ++a) cuts.push_back(static_cast<int>(static_cast<long>(a) * n / parts));
  for (int a = 0; parts > 1 && a < parts; ++a) Require(cuts[a + 1] - cuts[a] >= kMinimumCut, "a part of the mesh has too few cells");
  return cuts;
}

const std::map<std::string, Job>& Jobs() {
  static const std::map<std::string, Job> jobs = {
      // Rows ring and cap.
      {"ring", {"ring", 0, "", 0, "", false}},
      {"ring-2x2", {"ring", 4, "2x2", 0, "", false}},
      {"ring-4x1", {"ring", 4, "4x1", 0, "", false}},
      {"ring-1x4", {"ring", 4, "1x4", 0, "", false}},
      {"pair", {"cap", 0, "", 0, "", true}},
      {"pair-2x2", {"cap", 4, "2x2", 0, "", true}},
      {"pair-4x1", {"cap", 4, "4x1", 0, "", true}},
      {"pair-1x4", {"cap", 4, "1x4", 0, "", true}},
      // Row restart.  A bundle of a comparison run is not resumed: one arm.
      {"ring-stop", {"ring", 4, "2x2", 1, "", false}},
      {"ring-stop-np2", {"ring", 2, "1x2", 1, "ring-stop", false}},
      {"ring-stop-np2-one", {"ring", 0, "", 0, "ring-stop-np2", false}},
      {"ring-stop-np1", {"ring", 1, "", 0, "ring-stop", false}},
      {"cap", {"cap", 0, "", 0, "", false}},
      {"cap-stop", {"cap", 4, "4x1", 1, "", false}},
      {"cap-stop-np2", {"cap", 2, "", 0, "cap-stop", false}},
      {"cap-stop-one", {"cap", 0, "", 0, "cap-stop", false}},
      // Row labels, beside those above: one process under the launcher; one
      // piece on several processes, which is no cut; and what continues them.
      {"ring-np1", {"ring", 1, "", 1, "", false}},
      {"ring-np1-one", {"ring", 0, "1x1", 1, "ring-np1", false}},
      {"ring-np1-np4", {"ring", 4, "1x4", 1, "ring-np1", false}},
      {"ring-np4-1x1", {"ring", 4, "1x1", 1, "", false}},
      {"ring-np4-1x1-one", {"ring", 0, "", 1, "ring-np4-1x1", false}},
      {"cap-np4-1x1", {"cap", 4, "1x1", 1, "", false}},
      {"cap-np4-1x1-one", {"cap", 0, "", 0, "cap-np4-1x1", false}},
      // Row failure.
      {"refused-loop", {"refused-loop", 0, "", 0, "", false}},
      {"refused-loop-2x2", {"refused-loop", 4, "2x2", 0, "", false}},
      {"refused-cap", {"refused-cap", 0, "", 0, "", false}},
      {"refused-cap-2x2", {"refused-cap", 4, "2x2", 0, "", false}},
  };
  return jobs;
}

class Bench {
 public:
  std::string program, launcher, directory;
  std::string program_sha256, launcher_version;
  std::map<std::string, std::string> decks;  // name -> text
  double seconds_running = 0.0;
  int started = 0;

  void Open(const std::string& examples) {
    Need(MakeDirectories(directory + "/logs"), "the directory " + directory);
    const std::string bytes = ReadFile(program);
    Require(!bytes.empty(), "the program " + program + " cannot be read");
    program_sha256 = Sha256Hex(bytes);
    // Small meshes whose sizes are multiples of 4 or 2 in no direction.
    decks["ring"] = Deck(examples, "meridian-magnetic-ring.in", {{"nr", "35"}, {"ntheta", "37"}, {"output_stride_s", "0.02"}});
    decks["cap"] = Deck(examples, "solar-cap-1.in",
                        {{"nr", "49"}, {"ntheta", "23"}, {"stop_s", "1800"}, {"output_stride_s", "900"}, {"checkpoint_stride_s", "900"},
                         {"shock_switch", "pressure-jump-1"}, {"shock_switch_threshold", "0.5"}});
    // A flux loop far too strong for the kinematic problem: refused after some steps.
    decks["refused-loop"] =
        Deck(examples, "meridian-torsional-wave.in",
             {{"problem", "axial_wave/flux-loop"}, {"nr", "16"}, {"ntheta", "32"}, {"stop_s", "0.1"}, {"output_stride_s", "0.05"},
              {"alfven_m_s", ""}, {"wave_amplitude", ""}, {"wavenumber_rad_m", ""}, {"loop_amplitude_Wb", "1e-3"},
              {"loop_axis_distance_m", "0.9"}, {"loop_height_m", "1"}, {"loop_radius_m", "0.3"}, {"loop_exponent", "6"}, {"loop_speed_m_s", "1"}});
    // The driven cap without retries at a Courant number just too large:
    // refused after an output.
    decks["refused-cap"] = Deck(examples, "solar-cap-1.in",
                                {{"nr", "48"}, {"ntheta", "24"}, {"cfl", "0.49"}, {"max_halvings", "0"}, {"stop_s", "900"},
                                 {"output_stride_s", "300"}, {"checkpoint_stride_s", "900"}});
    decks["planar"] = Deck(examples, "planar-brio-wu.in", {{"cells", "64"}});
    for (const auto& deck : decks) Require(WriteFile(DeckFile(deck.first), deck.second), "the deck " + deck.first + " cannot be written");
    // Without a launcher, or without room for the processes, there is no test.
    const Ending version = RunBounded({launcher, "--version"}, directory + "/logs/launcher-version", kRefusalLimit_s);
    Require(version.exit_status == 0, "the launcher " + launcher + " does not start: " + version.err);
    for (const std::string& word : Split(Split(version.out, '\n')[0], ' '))
      if (word.find('.') != std::string::npos && word.find_first_not_of("0123456789.") == std::string::npos) launcher_version = word;
    const Ending room = RunBounded(Launch(kProcesses, {"true"}), directory + "/logs/launcher-room", kRefusalLimit_s);
    Require(room.exit_status == 0, launcher + " does not start " + std::to_string(kProcesses) + " processes: " + room.err);
  }
  std::string DeckFile(const std::string& name) const { return directory + "/" + name + ".in"; }
  std::vector<std::string> Launch(int processes, std::vector<std::string> command) const {
    if (processes > 0) command.insert(command.begin(), {launcher, "-np", std::to_string(processes), "--bind-to", "none"});
    return command;
  }
  // The run `name` of the table.  Each is made once, when a row first asks.
  const Run& Do(const std::string& name) {
    const auto known = done_.find(name);
    if (known != done_.end()) return known->second;
    const Job& job = Jobs().at(name);
    const Run* from = job.from.empty() ? nullptr : &Do(job.from);
    Run& run = done_[name];
    run.name = name;
    run.job = job;
    run.from = from;
    run.directory = directory + "/" + name;
    std::vector<std::string> command = {program, "--input", DeckFile(job.deck), "--output", run.directory};
    if (!job.grid.empty()) command.insert(command.end(), {"--grid", job.grid});
    if (job.max_outputs > 0) command.insert(command.end(), {"--max-outputs", std::to_string(job.max_outputs)});
    if (job.compare) command.push_back("--compare-columns");
    if (from) {
      // The last bundle that restart.tsv of the earlier run lists.  If it left
      // none, this run is not started and counts as one that failed.
      const Table listed = ReadTable(from->at("restart.tsv"));
      if (listed.size() < 3 || listed[listed.size() - 2].size() < 4) return run;
      const std::vector<std::string>& last = listed[listed.size() - 2];
      run.bundle = from->directory + "/" + last[last.size() - 2];
      run.identity = last.back();
      command.insert(command.end(), {"--restart", run.bundle, "--restart-identity", run.identity});
    }
    run.ending = RunBounded(Launch(job.processes, command), directory + "/logs/" + name, kRunLimit_s);
    seconds_running += run.ending.seconds;
    ++started;
    std::cerr << "run " << name << ": exit status " << run.ending.exit_status << ", " << Fmt(run.ending.seconds) << " s\n";
    Read(run);
    return run;
  }
  // A run that the test itself rests on: it must end with `exit_status`.
  const Run& Reference(const std::string& name, int exit_status = 0) {
    const Run& run = Do(name);
    Require(run.ending.exit_status == exit_status, "the reference run " + name + " on one process ended with " +
                                                       std::to_string(run.ending.exit_status) + ": " + Joined(Messages(run.ending.err)));
    return run;
  }

 private:
  std::map<std::string, Run> done_;

  static void Read(Run& run) {
    std::error_code ec;
    for (fs::recursive_directory_iterator at(run.directory, ec), end; !ec && at != end; at.increment(ec)) {
      const std::string name = at->path().string().substr(run.directory.size() + 1);
      run.files.insert(at->is_directory() ? name + "/" : name);
      if (!at->is_directory()) run.text[name] = ReadFile(at->path().string());
      if (!Ends(name, "/record.bin")) continue;
      const std::string& bytes = run.text[name];
      Result<MeridianRestart> record = DecodeRestart(std::vector<std::uint8_t>(bytes.begin(), bytes.end()));
      if (record.ok()) run.records[name] = std::move(record).value();
    }
    const std::map<std::string, std::string> resolved = KeyValues(run.at("resolved.txt"));
    if (!resolved.count("nr")) return;
    run.nr = std::stoi(resolved.at("nr"));
    run.ntheta = std::stoi(resolved.at("ntheta"));
    const std::vector<std::string> grid = Split(run.job.grid, 'x');
    run.pr = grid.size() == 2 ? std::stoi(grid[0]) : std::max(1, std::min(run.job.processes, run.nr / kMinimumCut));
    run.ptheta = grid.size() == 2 ? std::stoi(grid[1]) : 1;
  }
};

// The exit status, and no process that waits or is left.
void EndsLike(Tally& t, const Run& run, int exit_status) {
  t.Same(run.name + ", ended within " + Fmt(kRunLimit_s) + " s", run.ending.in_time ? "yes" : "no", "yes");
  t.Same(run.name + ", processes left behind", std::to_string(run.ending.left_behind), "0");
  t.Same(run.name + ", exit status", std::to_string(run.ending.exit_status), std::to_string(exit_status));
}

// ---------------------------------------------------------------------------
// Restart records
// ---------------------------------------------------------------------------
// The ledger accumulators of a record (sum, compensation, absolute scale): what
// a cut mesh adds up in another order.
std::vector<std::pair<std::string, std::array<double, 3>*>> Accumulators(MeridianRestart& r) {
  std::vector<std::pair<std::string, std::array<double, 3>*>> all;
  const auto add = [&](const std::string& name, std::array<std::array<double, 3>, kMeridianLedgerQuantities>& of) {
    for (int q = 0; q < kMeridianLedgerQuantities; ++q) all.push_back({name + "[" + std::to_string(q) + "]", &of[static_cast<std::size_t>(q)]});
  };
  add("boundary", r.boundary);
  add("source", r.source);
  add("equilibrium", r.equilibrium);
  add("raw_boundary", r.raw_boundary);
  add("raw_source", r.raw_source);
  add("correction", r.correction);
  add("sector_boundary", r.sector_boundary);
  add("sector_source", r.sector_source);
  add("audit_aggregate", r.audit_aggregate);
  for (std::size_t side = 0; side < 4; ++side) {
    add("side_effective[" + std::to_string(side) + "]", r.side_effective[side]);
    add("side_raw[" + std::to_string(side) + "]", r.side_raw[side]);
  }
  return all;
}
std::vector<std::pair<std::string, std::vector<double>*>> Arrays(MeridianRestart& r) {
  MeridianSolution& u = r.solution;
  std::vector<std::pair<std::string, std::vector<double>*>> all = {
      {"mass", &u.mass}, {"pr", &u.pr}, {"ptheta", &u.ptheta}, {"lz", &u.lz}, {"etot", &u.etot}};
  for (std::size_t q = 0; q < u.tag_mass.size(); ++q) all.push_back({"tag_mass[" + std::to_string(q) + "]", &u.tag_mass[q]});
  all.insert(all.end(), {{"flux_r", &u.fluxes.flux_r}, {"flux_theta", &u.fluxes.flux_theta}, {"flux_phi", &u.fluxes.flux_phi},
                         {"edge_abs_Wb", &r.edge_abs_Wb}, {"r_face_m", &r.r_face_m}, {"theta_face_rad", &r.theta_face_rad},
                         {"potential_cell_J_kg", &r.potential_cell_J_kg}});
  return all;
}

// The elements of two arrays, `width` bytes each.
void SameArray(Tally& t, const std::string& where, const void* got, std::size_t got_bytes, const void* expected, std::size_t bytes,
               std::size_t width) {
  t.Same(where + ", number of bytes", std::to_string(got_bytes), std::to_string(bytes));
  if (got_bytes != bytes) return;
  const char *a = static_cast<const char*>(got), *b = static_cast<const char*>(expected);
  long wrong = 0;
  std::size_t first = 0;
  for (std::size_t k = 0; k < bytes / width; ++k)
    if (std::memcmp(a + k * width, b + k * width, width) != 0 && wrong++ == 0) first = k;
  t.Add(static_cast<long>(bytes / width), wrong, [&] {
    std::string text = where + ", element " + std::to_string(first) + " (" + std::to_string(wrong) + " differ)";
    if (width != sizeof(double)) return text;
    double x, y;
    std::memcpy(&x, a + first * width, width);
    std::memcpy(&y, b + first * width, width);
    return text + ": " + G17(x) + " instead of " + G17(y);
  });
}

// Every value of two records but the accumulators.  What has no name here
// (identity, clock, counters, bookkeeping) is compared as words of 8 bytes of
// the encoded record, with the arrays taken out, so that no field is forgotten.
void SameRecord(Tally& t, const std::string& where, MeridianRestart got, MeridianRestart expected) {
  const auto a = Arrays(got), b = Arrays(expected);
  for (std::size_t k = 0; k < a.size(); ++k) {
    SameArray(t, where + " " + a[k].first, a[k].second->data(), a[k].second->size() * sizeof(double), b[k].second->data(),
              b[k].second->size() * sizeof(double), sizeof(double));
    a[k].second->clear();
    b[k].second->clear();
  }
  t.Same(where + " clock", G17(got.solution.time_s), G17(expected.solution.time_s));
  t.Same(where + " accepted steps", std::to_string(got.counters.steps), std::to_string(expected.counters.steps));
  t.Same(where + " last rejection", got.counters.last_rejection, expected.counters.last_rejection);
  for (const auto& one : Accumulators(got)) one.second->fill(0.0);
  for (const auto& one : Accumulators(expected)) one.second->fill(0.0);
  const std::vector<std::uint8_t> x = EncodeRestart(got), y = EncodeRestart(expected);
  SameArray(t, where + " identity, counters and bookkeeping", x.data() + 12, x.size() - 12 - Sha256::kDigestBytes, y.data() + 12,
            y.size() - 12 - Sha256::kDigestBytes, 8);
}

// The three ledgers of a record and the totals of the four sides.  The sums over
// the cells are formed here.  Quantities: mass, pr, ptheta, lz, etot, flux_phi,
// tags.  The scale lacks the unsigned initial sum, so the check is stricter
// than that of the solver's own ledger.
void RecordCloses(Tally& t, const std::string& where, const MeridianRestart& r) {
  const MeridianSolution& u = r.solution;
  std::vector<const std::vector<double>*> cells = {&u.mass, &u.pr, &u.ptheta, &u.lz, &u.etot, &u.fluxes.flux_phi};
  for (int q = 0; q < r.tags; ++q) cells.push_back(&u.tag_mass[static_cast<std::size_t>(q)]);
  const std::size_t ntheta = r.theta_face_rad.size() - 1;
  for (std::size_t q = 0; q < cells.size(); ++q) {
    long double now[2] = {0, 0}, unsigned_now[2] = {0, 0};  // whole mesh, sector
    for (std::size_t k = 0; k < cells[q]->size(); ++k)
      for (int part = 0; part < (static_cast<int>(k % ntheta) < r.sector_cells ? 2 : 1); ++part) {
        now[part] += (*cells[q])[k];
        unsigned_now[part] += std::fabs((*cells[q])[k]);
      }
    const std::string line = where + " quantity " + std::to_string(q) + ", ";
    const auto closes = [&](const std::string& ledger, int part, double initial, std::initializer_list<const std::array<double, 3>*> terms) {
      long double residual = now[part] - initial, scale = unsigned_now[part] + std::fabs(initial);
      for (const std::array<double, 3>* term : terms) {
        residual -= static_cast<long double>((*term)[0]) + (*term)[1];
        scale += (*term)[2];
      }
      t.Closes(line + ledger, static_cast<double>(residual), static_cast<double>(scale));
    };
    closes("effective ledger", 0, r.initial_total[q], {&r.boundary[q], &r.source[q], &r.equilibrium[q]});
    if (q < 6) closes("raw ledger", 0, r.initial_total[q], {&r.raw_boundary[q], &r.raw_source[q], &r.correction[q]});  // a tag has none
    if (r.sector_cells > 0) closes("sector ledger", 1, r.sector_initial_total[q], {&r.sector_boundary[q], &r.sector_source[q]});
    const auto sides = [&](const std::string& name, const std::array<double, 3>& total, const auto& side) {
      long double sum = static_cast<long double>(total[0]) + total[1];
      for (std::size_t s = 0; s < 4; ++s) sum -= static_cast<long double>(side[s][q][0]) + side[s][q][1];
      t.Closes(line + name, static_cast<double>(sum), total[2]);
    };
    sides("sum of the four sides", r.boundary[q], r.side_effective);
    if (q < 6) sides("sum of the four sides, raw", r.raw_boundary[q], r.side_raw);
  }
}

// ---------------------------------------------------------------------------
// Ledger terms: their digits, and whether the ledgers close
// ---------------------------------------------------------------------------
// Place of a term ("series.tsv line 2 residual_mass_kg") -> its digits.
using Digits = std::map<std::string, std::string>;

bool IsLedgerColumn(const std::string& name) {
  const std::string plain = Begins(name, "sector_") ? name.substr(7) : name;
  return Begins(plain, "residual_") || Begins(plain, "scale_");
}

void RecordDigits(const std::string& file, MeridianRestart record, Digits& digits) {
  for (const auto& one : Accumulators(record))
    for (std::size_t m = 0; m < 3; ++m) digits[file + " " + one.first + "[" + std::to_string(m) + "]"] = G17((*one.second)[m]);
}

// All ledger terms that a run wrote.  With `t` every line is judged.
Digits WrittenDigits(const Run& run, Tally* t) {
  Digits digits;
  for (const auto& file : run.text) {
    const std::string where = run.name + ": " + file.first;
    if (Begins(file.first, "series") && Ends(file.first, ".tsv")) {
      const Table table = ReadTable(file.second);
      for (std::size_t n = 1; n + 1 < table.size(); ++n) {
        std::map<std::string, double> row;
        for (std::size_t k = 0; k < std::min(table[n].size(), table[0].size()); ++k) {
          if (!IsLedgerColumn(table[0][k])) continue;
          digits[file.first + " line " + std::to_string(n) + " " + table[0][k]] = table[n][k];
          row[table[0][k]] = std::strtod(table[n][k].c_str(), nullptr);
        }
        for (const auto& entry : row) {
          const std::size_t at = entry.first.find("residual_");
          if (t == nullptr || at == std::string::npos) continue;
          const auto scale = row.find(std::string(entry.first).replace(at, 9, "scale_"));
          t->Closes(where + " line " + std::to_string(n) + " " + entry.first, entry.second, scale == row.end() ? NAN : scale->second);
        }
      }
    } else if (Ends(file.first, "/ledger.tsv")) {
      // revision ledger region quantity unit t_start_s t_finish_s term value
      std::map<std::string, std::map<std::string, double>> lines;
      for (const auto& row : ReadTable(file.second)) {
        if (row.size() != 9 || !kLedgerTerms.count(row[7])) continue;
        const std::string line = row[1] + " " + row[2] + " " + row[3];
        digits[file.first + " " + line + " " + row[7]] = row[8];
        lines[line][row[7]] = std::strtod(row[8].c_str(), nullptr);
      }
      for (auto& line : lines) {
        if (t == nullptr) continue;
        const double scale = line.second.count("cumulative_scale") ? line.second["cumulative_scale"] : NAN;
        for (const char* term : {"residual", "cumulative_residual"}) t->Closes(where + " " + line.first + " " + term, line.second[term], scale);
      }
    }
  }
  for (const auto& record : run.records) {
    RecordDigits(record.first, record.second, digits);
    if (t != nullptr) RecordCloses(*t, run.name + ": " + record.first, record.second);
  }
  return digits;
}

// ---- the same from the library's solver ----------------------------------------
constexpr MeridianLedgerLine MeridianLedger::*kLines[6] = {&MeridianLedger::mass, &MeridianLedger::pr,   &MeridianLedger::ptheta,
                                                           &MeridianLedger::lz,   &MeridianLedger::etot, &MeridianLedger::flux_phi};
constexpr const char* kLineNames[6] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
constexpr const char* kLineUnits[6] = {"kg", "kg_m_s", "kg_m_s", "kg_m2_s", "J", "Wb"};
constexpr const char* kSides[4] = {"inflow_inner", "inflow_outer", "inflow_lower", "inflow_upper"};
const MeridianLedgerLine& LineOf(const MeridianLedger& ledger, int q) {
  return q < 6 ? ledger.*kLines[q] : ledger.tag[static_cast<std::size_t>(q - 6)];
}

struct Books {
  MeridianLedger effective, raw, sector;
  MeridianBoundaryTotals sides;
};

// The terms of ledger.tsv (archive/README.md) for the interval between two cuts.
void IntervalDigits(const std::string& file, const Books& from, const Books& to, int tags, Digits& digits) {
  for (int q = 0; q < 6 + tags; ++q) {
    const std::string name = q < 6 ? kLineNames[q] : "tag_" + std::to_string(q - 6);
    const auto book = [&](const std::string& ledger, const MeridianLedger& a, const MeridianLedger& b, const auto* sides_a, const auto* sides_b) {
      const MeridianLedgerLine &x = LineOf(a, q), &y = LineOf(b, q);
      const std::string line = file + " " + ledger + " " + name + " ";
      double inflow = 0.0;
      if (sides_a == nullptr) {
        inflow = y.boundary - x.boundary;
        digits[line + "boundary"] = G17(inflow);
      } else {
        for (std::size_t s = 0; s < 4; ++s) {
          const double side = (*sides_b)[s][static_cast<std::size_t>(q)] - (*sides_a)[s][static_cast<std::size_t>(q)];
          digits[line + kSides[s]] = G17(side);
          inflow += side;
        }
      }
      const double source = y.source - x.source, equilibrium = y.equilibrium - x.equilibrium;
      digits[line + "source"] = G17(source);
      digits[line + "equilibrium"] = G17(equilibrium);
      digits[line + "residual"] = G17(y.current - x.current - inflow - source - equilibrium);
      digits[line + "cumulative_residual"] = G17(y.residual);
      digits[line + "cumulative_scale"] = G17(y.scale);
    };
    book("effective domain", from.effective, to.effective, &from.sides.effective, &to.sides.effective);
    if (q < 6) book("raw domain", from.raw, to.raw, &from.sides.raw, &to.sides.raw);
    book("effective sector", from.sector, to.sector, static_cast<decltype(&from.sides.raw)>(nullptr), static_cast<decltype(&from.sides.raw)>(nullptr));
  }
}

// The ledger digits of the library's solver on the deck of the whole run
// `whole`, cut into pr x ptheta pieces in this process.  The solver is made here
// from the deck as apps/run_meridian.cpp and apps/run_solar.cpp make it.
Digits LibraryDigits(const Run& whole, const std::string& deck_text, int pr, int ptheta) {
  const MeridianLayout layout = Take(MeridianLayout::Create(whole.nr, whole.ntheta, pr, ptheta), "the layout");
  const bool cap = whole.job.deck == "cap";
  std::vector<std::unique_ptr<MeridianSolver>> arms;
  std::vector<std::string> names;  // of the arms, "" for the ring
  double stop_s = 0.0, stride_s = 0.0;
  const auto make = [&](const std::string& name, const MeridianMesh& mesh, std::shared_ptr<const MeridianProblem> problem,
                        const MeridianOptions& options) {
    names.push_back(name);
    arms.push_back(std::make_unique<MeridianSolver>(Take(MeridianSolver::Create(mesh, std::move(problem), options, 0.0, layout), "the solver of the test")));
  };
  if (cap) {
    const ParsedConfig parsed = Take(ParseConfig(deck_text, Take(Solar::CapDeckSchema(), "cap deck schema")), "parsing the deck");
    const Solar::CapDeck deck = Take(Solar::ResolveCapDeck(parsed), "resolving the deck");
    const MeridianMesh mesh = Take(Solar::MakeCapMesh(deck), "cap mesh");
    const Solar::ProblemPtr problem = Take(Solar::MakeCapProblem(deck), "cap problem");
    MeridianOptions options = deck.options;
    options.sector_cells = Solar::CapSectorCells(deck);
    make("full", mesh, problem, options);
    options.transport = MeridianTransport::columns;
    if (whole.job.compare) make("columns", mesh, problem, options);
    stop_s = deck.stop_s;
    stride_s = deck.output_stride_s;
  } else {
    // Appendix B2: the shell 1 m .. 2 m with both poles; the other values are
    // those of the named profile and the defaults of the deck.
    MeridianMeshSpec spec;
    spec.r_min_m = 1.0;
    spec.r_max_m = 2.0;
    spec.theta_min_rad = 0.0;
    spec.theta_max_rad = kPi;
    spec.nr = whole.nr;
    spec.ntheta = whole.ntheta;
    MeridianOptions options;
    options.face.solver = Take(FindFaceSolver("hlld"), "the face solver");
    options.face.gamma = 5.0 / 3.0;
    options.face.mu0 = kMu0;
    options.order = 2;
    options.cfl = 0.35;
    options.max_halvings = 8;
    options.inner = options.outer = MeridianBoundary::exterior;
    options.lower = options.upper = MeridianBoundary::axis;
    options.subtract_equilibrium = false;
    make("", Take(MeridianMesh::Create(spec), "ring mesh"), Take(Meridian::MakeProblem("magnetic-ring-1"), "ring problem"), options);
    stop_s = Meridian::MagneticRingParameters().stop_s();
    stride_s = std::stod(KeyValues(deck_text).at("output_stride_s"));
  }
  std::vector<MeridianSolver*> pair;
  for (const auto& arm : arms) {
    Require(arm->layout().pieces() == pr * ptheta, "the solver of the test is not cut");
    pair.push_back(arm.get());
  }
  std::vector<double> times;
  for (int k = 1; k * stride_s < stop_s; ++k) times.push_back(k * stride_s);
  times.push_back(stop_s);

  Digits digits;
  std::vector<Books> before(arms.size());
  for (std::size_t cut = 0; cut <= times.size(); ++cut) {
    if (cut > 0)
      Need(arms.size() > 1 ? MeridianSolver::AdvanceLockstep(pair, times[cut - 1]) : arms[0]->AdvanceTo(times[cut - 1]), "advancing the solver of the test");
    for (std::size_t a = 0; a < arms.size(); ++a) {
      const MeridianSolver& solver = *arms[a];
      const int tags = solver.options().tags;
      Books now;
      now.effective = solver.Ledger();
      if (cap) {
        now.raw = solver.RawLedger();
        now.sector = Take(solver.SectorLedger(), "the sector ledger");
        now.sides = solver.BoundaryTotals();
        IntervalDigits(names[a] + "/epochs/" + Padded(static_cast<int>(cut), 10) + "/ledger.tsv", cut > 0 ? before[a] : now, now, tags, digits);
      }
      for (int q = 0; cut > 0 && q < 6 + tags; ++q) {
        const std::string column = q < 6 ? std::string(kLineNames[q]) + "_" + kLineUnits[q] : "tag" + std::to_string(q - 6) + "_kg";
        const std::string line = (cap ? "series-" + names[a] + ".tsv" : "series.tsv") + " line " + std::to_string(cut) + " ";
        digits[line + "residual_" + column] = G17(LineOf(now.effective, q).residual);
        digits[line + "scale_" + column] = G17(LineOf(now.effective, q).scale);
        if (!cap) continue;
        digits[line + "sector_residual_" + column] = G17(LineOf(now.sector, q).residual);
        digits[line + "sector_scale_" + column] = G17(LineOf(now.sector, q).scale);
      }
      RecordDigits("restart/" + names[a] + (cap ? "/" : "") + Padded(static_cast<int>(cut), 5) + "/record.bin", solver.Snapshot(), digits);
      before[a] = now;
    }
  }
  return digits;
}

// ---------------------------------------------------------------------------
// What a file must say by itself: computed from the bytes of the same directory
// or from the command line
// ---------------------------------------------------------------------------
using Own = std::map<std::string, std::map<std::string, std::string>>;  // file -> key -> value

// The words on how the run was made (Section 11.11.11 of the manual).
// `serial_scope`: the scope of a run of the same path on one process.
Own Words(const Run& run, const std::string& serial_scope, const std::string& launcher_version) {
  Own own;
  const int size = std::max(1, run.job.processes), pieces = run.pr * run.ptheta;
  const bool continues_cut = run.from != nullptr && run.from->decomposed();
  const bool version4 = size > 1 || continues_cut;
  std::map<std::string, std::string>& manifest = own["manifest.txt"];
  manifest["schema"] = version4 ? "amhd-run-manifest-4" : "amhd-run-manifest-3";
  std::string how = "serial";
  if (size > 1)
    how = std::to_string(size) + " processes, " + std::to_string(pieces) + (pieces == 1 ? " piece" : " pieces") + ", development evidence";
  else if (continues_cut)
    how = "1 process, continues a run on several pieces, development evidence";
  const std::size_t at = serial_scope.find(kSerialWords);
  Require(at != std::string::npos, "the manifest of a run on one process does not say `serial`");
  manifest["scope"] = serial_scope.substr(0, at) + "; " + how + "; " + serial_scope.substr(at + std::strlen(kSerialWords));
  if (version4) {
    const auto cuts = [](int n, int parts) {
      std::string text;
      for (const int cut : Cuts(n, parts)) text += (text.empty() ? "" : ",") + std::to_string(cut);
      return text;
    };
    char host[256] = "";
    ::gethostname(host, sizeof host - 1);
    std::string hosts = host;
    for (int n = 1; n < size; ++n) hosts += std::string(",") + host;
    const std::map<std::string, std::string> got = KeyValues(run.at("manifest.txt"));
    const std::string library = got.count("mpi_library") ? got.at("mpi_library") : "";
    manifest["mpi_processes"] = std::to_string(size);
    manifest["mpi_grid"] = std::to_string(run.pr) + "x" + std::to_string(run.ptheta);
    manifest["mpi_radial_cuts"] = cuts(run.nr, run.pr);
    manifest["mpi_angular_cuts"] = cuts(run.ntheta, run.ptheta);
    // The text of the library itself is not known here, only its version.
    manifest["mpi_library"] = !library.empty() && library.find(launcher_version) != std::string::npos ? library : "a text with " + launcher_version;
    manifest["mpi_hosts"] = hosts;
    manifest["restart_partition"] = run.decomposed() ? kCutPartition : kSerialPartition;
    manifest["resumed_from_partition"] = run.from == nullptr ? "none" : continues_cut ? kCutPartition : kSerialPartition;
  }
  for (const std::string& file : run.files) {
    if (Ends(file, "/restart.txt")) own[file]["partition"] = run.decomposed() ? kCutPartition : kSerialPartition;
    if (Ends(file, "/epoch.txt"))
      own[file]["scope"] = std::string("stage-B:experimental:") + (run.decomposed() ? "decomposed" : "serial") + ":nonrotating";
  }
  return own;
}

// Bytes of a digest: 64-bit little-endian integers, binary64 as they are.
struct Bytes {
  std::string text;
  void U64(std::uint64_t v) {
    for (int k = 0; k < 8; ++k) text += static_cast<char>(v >> (8 * k) & 0xff);
  }
  void F64(double x) {
    std::uint64_t v;
    std::memcpy(&v, &x, 8);
    U64(v);
  }
  void Array(const std::vector<double>& a) {
    U64(a.size());
    for (const double x : a) F64(x);
  }
};
std::string FieldDigest(const MeridianSolution& u) {
  Bytes b{"amhd-field-digest-1\n"};
  b.U64(u.generation);
  b.F64(u.time_s);
  for (const auto* a : {&u.mass, &u.pr, &u.ptheta, &u.lz, &u.etot}) b.Array(*a);
  for (const auto& tag : u.tag_mass) b.Array(tag);
  for (const auto* a : {&u.fluxes.flux_r, &u.fluxes.flux_theta, &u.fluxes.flux_phi}) b.Array(*a);
  return Sha256Hex(b.text);
}
std::string GeometryDigest(const MeridianRestart& r) {
  Bytes b{"amhd-geometry-digest-1\n"};
  b.U64(r.spherical ? 1 : 0);
  b.Array(r.r_face_m);
  b.Array(r.theta_face_rad);
  return Sha256Hex(b.text);
}

// The outputs first .. last of the reference that a run covers: 0 .. all for a
// whole run; a run that continues output `first` starts from that state.
struct Part {
  int first = 0, last = 0, total = 0;
  bool whole() const { return first == 0 && last == total; }
};

// Digests, and the positions that a part of a run has to state.
void AddOwn(const Run& run, const Part& part, const std::string& program_sha256, Own& own) {
  const auto sha = [&](const std::string& file) { return Sha256Hex(run.at(file)); };
  int restarts = 0;
  for (const std::string& bundle : run.bundles()) {
    const std::string root = run.root_of(bundle);
    own[root]["index_digest"] = sha(bundle + "index.tsv");
    own[root]["config_digest"] = sha(bundle + "config.txt");
    if (Ends(root, "restart.txt")) {
      ++restarts;
      const std::string& bytes = run.at(bundle + "record.bin");
      own[root]["record_digest"] = Sha256Hex(bytes.substr(0, bytes.size() - std::min(bytes.size(), Sha256::kDigestBytes)));
      own[root]["executable_sha256"] = program_sha256;
      const auto record = run.records.find(bundle + "record.bin");
      if (record == run.records.end()) continue;
      own[root]["field_digest"] = FieldDigest(record->second.solution);
      own[root]["geometry_digest"] = own["manifest.txt"]["geometry_digest"] = GeometryDigest(record->second);
      continue;
    }
    // The cuts of a series form a chain: each names the digest of the rows of
    // the index that belong to the one before.
    std::string grid, before(64, '0');
    std::vector<std::string> rows = Split(run.at(bundle + "index.tsv"), '\n');
    const auto digest_of = [&](const std::string& prefix) {
      std::string text;
      for (const std::string& row : rows)
        if (Begins(row, prefix)) text += row + "\n";
      return Sha256Hex(text);
    };
    grid = digest_of("grid/");
    const int cuts = part.last - part.first + 1;
    for (int n = 0; n < cuts; ++n) {
      const std::string cut = "epochs/" + Padded(n, 10) + "/";
      auto& epoch = own[bundle + cut + "epoch.txt"];
      epoch["ordinal"] = std::to_string(n);
      epoch["predecessor_digest"] = before;
      epoch["grid_digest"] = grid;
      before = digest_of(cut);
    }
    own[root]["cuts"] = std::to_string(cuts);
    own[root]["coverage_begin_s"] = KeyValues(run.at(bundle + "epochs/" + Padded(0, 10) + "/epoch.txt"))["elapsed_s"];
    own[root]["coverage_end_s"] = KeyValues(run.at(bundle + "epochs/" + Padded(cuts - 1, 10) + "/epoch.txt"))["elapsed_s"];
  }
  auto& manifest = own["manifest.txt"];
  manifest["input_sha256"] = sha("input.txt");
  manifest["resolved_sha256"] = sha("resolved.txt");
  manifest["executable_sha256"] = program_sha256;
  manifest["resumed_from"] = run.bundle;
  manifest["resumed_from_identity"] = run.identity;
  manifest["first_output"] = std::to_string(part.first);
  manifest["outputs_reached"] = std::to_string(part.last);
  manifest["run_complete"] = part.last == part.total ? "true" : "false";
  manifest["restart_bundles_written"] = std::to_string(restarts);
  for (const auto& entry : ReadEntries(run.at("manifest.txt"))) {
    const std::string& key = entry.first;
    if (key == "wall_s" || key == "peak_resident_kB") manifest[key] = entry.second;  // free
    // ARM_..., "" for the ring.
    const std::string arm = key.substr(0, key.find('_'));
    const auto last = run.records.find("restart/" + arm + "/" + Padded(part.last, 5) + "/record.bin");
    if (key == "last_restart_directory") manifest[key] = "restart/" + Padded(part.last, 5);
    if (Ends(key, "_last_checkpoint_directory")) manifest[key] = "restart/" + arm + "/" + Padded(part.last, 5);
    if (Ends(key, "_series_cuts")) manifest[key] = std::to_string(part.last - part.first + 1);
    if (last != run.records.end()) {
      const MeridianCounters& n = last->second.counters;
      const std::map<std::string, std::uint64_t> counts = {{"_accepted_steps", n.steps},          {"_rejected_attempts", n.halvings},
                                                           {"_solver_fallbacks", n.face_fallbacks}, {"_face_solves", n.face_solves},
                                                           {"_shock_cells", n.shock_cells},       {"_shock_faces", n.shock_faces}};
      const auto count = counts.find(key.substr(arm.size()));
      if (count != counts.end()) manifest[key] = std::to_string(count->second);
    }
  }
  // X_identity belongs to X_directory.
  const std::map<std::string, std::string> got = KeyValues(run.at("manifest.txt"));
  for (const auto& entry : got) {
    if (!Ends(entry.first, "_identity") || entry.first == "resumed_from_identity") continue;
    const auto directory = got.find(entry.first.substr(0, entry.first.size() - 8) + "directory");
    const std::string name = directory == got.end() ? "" : directory->second;
    manifest[entry.first] = name == "none" ? "none" : sha(run.root_of(name + "/"));
  }
}

// The manifest that is expected: the entries of the reference, those of `own` in
// their place, and in version 4 the new keys before `scope`.
Entries ExpectedEntries(const std::string& file, const std::string& reference, const Own& own) {
  Entries expected = ReadEntries(reference);
  const auto mine = own.find(file);
  if (mine == own.end()) return expected;
  if (mine->second.count(kNewKeys[0])) {
    const auto scope = std::find_if(expected.begin(), expected.end(), [](const auto& e) { return e.first == "scope"; });
    Entries added;
    for (const std::string& key : kNewKeys) added.push_back({key, ""});
    expected.insert(scope, added.begin(), added.end());
  }
  for (auto& entry : expected) {
    const auto value = mine->second.find(entry.first);
    if (value != mine->second.end()) entry.second = value->second;
  }
  return expected;
}

// ---------------------------------------------------------------------------
// A directory against that of the reference
// ---------------------------------------------------------------------------
// Where the file `path` of the reference stands in a run that covers `part`; ""
// when it does not belong there.
std::string PlaceOf(const std::string& path, const Part& part) {
  std::vector<std::string> p = Split(path, '/');
  const auto number = [](const std::string& s) { return !s.empty() && s.find_first_not_of("0123456789") == std::string::npos ? std::stoi(s) : -1; };
  if (p[0] == "restart") {  // restart/NNNNN/ or restart/ARM/NNNNN/
    for (std::size_t k = 1; k < std::min<std::size_t>(p.size(), 3); ++k) {
      const int n = number(p[k]);
      if (n >= 0) return n <= part.last && (n > part.first || part.first == 0) ? path : "";
    }
  } else if (p.size() > 2 && p[1] == "epochs" && number(p[2]) >= 0) {  // ARM/epochs/NNNNNNNNNN/
    const int n = number(p[2]);
    if (n < part.first || n > part.last) return "";
    p[2] = Padded(n - part.first, 10);
    std::string moved = p[0];
    for (std::size_t k = 1; k < p.size(); ++k) moved += "/" + p[k];
    return moved;
  }
  return path;
}

void SameTable(Tally& t, const std::string& where, const Table& got, const Table& expected,
               const std::function<bool(const std::vector<std::string>&, std::size_t)>& exempt) {
  t.Same(where + ", number of lines", std::to_string(got.size()), std::to_string(expected.size()));
  for (std::size_t n = 0; n < std::min(got.size(), expected.size()); ++n) {
    const std::vector<std::string>&a = got[n], &b = expected[n];
    if (a.size() != b.size()) t.Same(where + " line " + std::to_string(n) + ", number of columns", std::to_string(a.size()), std::to_string(b.size()));
    for (std::size_t k = 0; k < std::min(a.size(), b.size()); ++k)
      if (n == 0 || !exempt(b, k))
        t.Same(where + " line " + std::to_string(n) + ", column " + (k < expected[0].size() ? expected[0][k] : "?"), a[k], b[k]);
  }
}

void SameEntries(Tally& t, const std::string& where, const std::string& got, const Entries& expected) {
  const Entries entries = ReadEntries(got);
  t.Same(where + ", keys", KeysOf(entries), KeysOf(expected));
  const std::map<std::string, std::string> values(entries.begin(), entries.end());
  for (const auto& entry : expected) {
    const auto value = values.find(entry.first);
    t.Same(where + " " + entry.first, value == values.end() ? "(no such key)" : value->second, entry.second);
  }
}

// Every file of `run` against `whole`, the uninterrupted run on one process.
void SameOutputs(Tally& t, const Bench& bench, const Run& run, const Run& whole, const Part& part) {
  Own own = Words(run, KeyValues(whole.at("manifest.txt"))["scope"], bench.launcher_version);
  AddOwn(run, part, bench.program_sha256, own);
  const auto nothing_exempt = [](const std::vector<std::string>&, std::size_t) { return false; };
  std::set<std::string> placed;
  for (const std::string& original : whole.files) {
    const std::string file = PlaceOf(original, part);
    if (file.empty()) continue;
    placed.insert(file);
    const std::string where = run.name + ": " + file;
    t.Same(where, run.files.count(file) ? "present" : "missing", "present");
    if (file.back() == '/' || !run.files.count(file)) continue;
    const std::string got = run.at(file), expected = whole.at(original);
    const std::size_t slash = file.rfind('/');
    const std::string base = slash == std::string::npos ? file : file.substr(slash + 1);
    const std::string folder = file.substr(0, file.size() - base.size());
    if (base == "manifest.txt" || base == "restart.txt" || base == "series.txt" || base == "epoch.txt") {
      SameEntries(t, where, got, ExpectedEntries(file, expected, own));
    } else if (base == "SEALED") {
      t.Same(where, got, Sha256Hex(run.at(run.root_of(folder))) + "\n");
    } else if (base == "record.bin") {
      const auto mine = run.records.find(file);
      t.Same(where, mine == run.records.end() ? "damaged" : "decoded", "decoded");
      if (mine != run.records.end()) SameRecord(t, where, mine->second, whole.records.at(original));
    } else if (folder.empty() && Begins(base, "series")) {
      const Table all = ReadTable(expected);
      Table lines = {all[0]};
      for (std::size_t n = 1; n < all.size(); ++n)
        if (n + 1 == all.size() || (static_cast<int>(n) > part.first && static_cast<int>(n) <= part.last)) lines.push_back(all[n]);
      SameTable(t, where, ReadTable(got), lines, [&](const auto&, std::size_t k) { return IsLedgerColumn(all[0][k]); });
    } else if (base == "restart.tsv") {
      Table lines;
      for (auto& row : ReadTable(expected)) {
        if (!lines.empty() && row.size() > 1) {
          if (PlaceOf(row[row.size() - 2] + "/", part).empty()) continue;
          row.back() = Sha256Hex(run.at(run.root_of(row[row.size() - 2] + "/")));  // the identity of the bundle
        }
        lines.push_back(row);
      }
      SameTable(t, where, ReadTable(got), lines, nothing_exempt);
    } else if (base == "index.tsv") {
      Table lines;
      for (auto& row : ReadTable(expected)) {
        if (!lines.empty() && row.size() == 7) {
          const std::string path = PlaceOf(folder + row[0], part);
          if (path.empty()) continue;
          row[0] = path.substr(folder.size());
          row[5] = std::to_string(run.at(path).size());
          row[6] = Sha256Hex(run.at(path));
        }
        lines.push_back(row);
      }
      SameTable(t, where, ReadTable(got), lines, nothing_exempt);
    } else if (base == "ledger.tsv") {
      // The first cut of a series that continues a run has no interval before
      // it: only its digests and its closure are checked.
      if (part.first == 0 || PlaceOf(original, {part.first, part.first, part.total}).empty())
        SameTable(t, where, ReadTable(got), ReadTable(expected),
                  [](const std::vector<std::string>& row, std::size_t k) { return k == 8 && kLedgerTerms.count(row[7]) > 0; });
    } else if (Ends(folder, "/tracks/")) {
      if (part.whole()) SameTable(t, where, ReadTable(got), ReadTable(expected), nothing_exempt);
    } else if (Ends(base, ".bin")) {
      SameArray(t, where, got.data(), got.size(), expected.data(), expected.size(),
                base == "flags.bin" ? 4 : base == "region.bin" || base == "valid.bin" ? 1 : 8);
    } else {  // input.txt, resolved.txt, config.txt
      SameTable(t, where, ReadTable(got), ReadTable(expected), nothing_exempt);
    }
  }
  for (const std::string& file : run.files)
    if (!placed.count(file)) t.Same(run.name + ": " + file, "present", "no such file");
}

// WITNESS that a run was computed on a cut mesh: how many of the ledger terms
// that it wrote have other digits than in the run `whole` in one piece.
long UnlikeOnePiece(const Digits& written, const Digits& one_piece) {
  long unlike = 0;
  for (const auto& term : written) {
    const auto one = one_piece.find(term.first);
    if (one != one_piece.end() && one->second != term.second) ++unlike;
  }
  return unlike;
}

// The same as a condition of a row: when there is none, `unmet` says so.  A run
// that left no ledger term at all is one that failed: this is a difference (FAIL)
// and not a missed witness (ERROR).
long CutShows(Tally& t, const Run& run, const Run& whole, std::string& unmet) {
  const Digits written = WrittenDigits(run, nullptr);
  const long unlike = UnlikeOnePiece(written, WrittenDigits(whole, nullptr));
  t.Same(run.name + ", wrote ledger terms", written.empty() ? "no" : "yes", "yes");
  if (!written.empty() && unlike == 0) unmet = "the ledger digits of " + run.name + " are those in one piece, so that nothing shows that its mesh was cut";
  return unlike;
}

int OutputsOf(const Run& whole) { return std::stoi(KeyValues(whole.at("manifest.txt")).at("outputs_total")); }

// ---------------------------------------------------------------------------
// mpi.run.ring and mpi.run.cap
// ---------------------------------------------------------------------------
void GridRow(Rows& rows, Bench& bench, const std::string& name, const std::string& reference) {
  const auto t0 = std::chrono::steady_clock::now();
  Tally t;
  Extra extra;
  const Run& whole = bench.Reference(reference);
  const Part all = {0, OutputsOf(whole), OutputsOf(whole)};
  const Digits one_piece = WrittenDigits(whole, nullptr);
  bool cut_shows = false;
  for (const char* grid : {"2x2", "4x1", "1x4"}) {
    const Run& run = bench.Do(reference + "-" + grid);
    const int pr = grid[0] - '0', ptheta = grid[2] - '0';
    // The pieces: four, each of at least 4 x 4 cells (Cuts throws otherwise).
    Require(pr * ptheta == kProcesses && Cuts(whole.nr, pr).back() == whole.nr && Cuts(whole.ntheta, ptheta).back() == whole.ntheta, "four pieces");
    EndsLike(t, run, whole.ending.exit_status);
    SameOutputs(t, bench, run, whole, all);
    const Digits written = WrittenDigits(run, &t), library = LibraryDigits(whole, bench.decks.at(whole.job.deck), pr, ptheta);
    for (const auto& term : library) {
      const auto mine = written.find(term.first);
      t.Same(run.name + ": " + term.first + " (digits of the library's solver on the same grid)", mine == written.end() ? "(missing)" : mine->second,
             term.second);
    }
    for (const auto& term : written)
      if (!library.count(term.first)) t.Same(run.name + ": " + term.first, "present", "no such ledger term");
    const long unlike_one_piece = UnlikeOnePiece(library, one_piece);
    cut_shows = cut_shows || unlike_one_piece > 0;
    extra.push_back({"ledger_terms_" + std::string(grid), static_cast<double>(library.size())});
    extra.push_back({"ledger_terms_unlike_one_piece_" + std::string(grid), static_cast<double>(unlike_one_piece)});
  }
  std::string unmet;
  if (!cut_shows) unmet = "on no grid the ledger digits differ from those in one piece, so that they cannot show that the grid was used";
  if (all.total < 2 || whole.records.empty()) unmet = "the run has fewer than two outputs or no restart bundle";
  std::uint64_t steps = 0, marked = 0, tags = 0;
  for (const auto& record : whole.records) {
    steps = std::max(steps, record.second.counters.steps);
    marked = std::max(marked, record.second.counters.shock_cells);
    tags = std::max(tags, static_cast<std::uint64_t>(record.second.tags));
  }
  if (whole.job.compare && (marked == 0 || tags == 0 || !whole.files.count("full/") || !whole.files.count("columns/")))
    unmet = "the cap has no marked cell, no tag or not both arms";
  extra.push_back({"outputs", static_cast<double>(all.total)});
  extra.push_back({"accepted_steps", static_cast<double>(steps)});
  extra.push_back({"marked_cells", static_cast<double>(marked)});
  Finish(rows, name, t, unmet, "amhd-run on one process without the launcher; the library's solver on the same grid in one process", Since(t0), extra);
}

// ---------------------------------------------------------------------------
// mpi.run.restart
// ---------------------------------------------------------------------------
void RestartRow(Rows& rows, Bench& bench) {
  const auto t0 = std::chrono::steady_clock::now();
  Tally t;
  Extra extra;
  std::string unmet;
  int continued = 0;
  for (const char* name : {"ring-stop", "ring-stop-np2", "ring-stop-np2-one", "ring-stop-np1", "cap-stop", "cap-stop-np2", "cap-stop-one"}) {
    const Run& run = bench.Do(name);
    const Run& whole = bench.Reference(run.job.deck);
    Part part;
    part.total = OutputsOf(whole);
    for (const Run* before = run.from; before != nullptr; before = before->from) part.first += before->job.max_outputs;
    part.last = run.job.max_outputs > 0 ? part.first + run.job.max_outputs : part.total;
    Require(part.first < part.last && part.last <= part.total && (run.job.max_outputs == 0 || part.last < part.total), "the parts of the run");
    EndsLike(t, run, 0);
    SameOutputs(t, bench, run, whole, part);
    WrittenDigits(run, &t);
    continued += part.first > 0 ? 1 : 0;
    if (part.first == 0) extra.push_back({"ledger_terms_unlike_one_piece_" + run.name, static_cast<double>(CutShows(t, run, whole, unmet))});
  }
  extra.insert(extra.begin(), {"continued_runs", static_cast<double>(continued)});
  Finish(rows, "mpi.run.restart", t, unmet, "the uninterrupted run of amhd-run on one process", Since(t0), extra);
}

// ---------------------------------------------------------------------------
// mpi.run.labels
// ---------------------------------------------------------------------------
void LabelsRow(Rows& rows, Bench& bench) {
  const auto t0 = std::chrono::steady_clock::now();
  Tally t;
  std::map<std::string, int> kinds;  // how many runs were expected to say what
  for (const char* name : {"ring", "ring-np1", "ring-np1-one", "ring-np1-np4", "ring-np4-1x1", "ring-np4-1x1-one", "ring-stop", "ring-stop-np2",
                           "ring-stop-np2-one", "ring-stop-np1", "cap", "cap-np4-1x1", "cap-np4-1x1-one", "cap-stop", "cap-stop-np2", "cap-stop-one"}) {
    const Run& run = bench.Do(name);
    const Run& serial = bench.Reference(run.job.deck);
    EndsLike(t, run, 0);
    const Own words = Words(run, KeyValues(serial.at("manifest.txt"))["scope"], bench.launcher_version);
    // The keys of version 3, and in version 4 the new ones directly before `scope`.
    t.Same(run.name + ": manifest.txt, keys", KeysOf(ReadEntries(run.at("manifest.txt"))),
           KeysOf(ExpectedEntries("manifest.txt", serial.at("manifest.txt"), words)));
    std::size_t bundles = 0;
    for (const auto& file : words) {
      std::map<std::string, std::string> got = KeyValues(run.at(file.first));
      for (const auto& entry : file.second)
        t.Same(run.name + ": " + file.first + " " + entry.first, got.count(entry.first) ? got[entry.first] : "(no such key)", entry.second);
      bundles += Ends(file.first, "/restart.txt") ? 1 : 0;
    }
    t.Same(run.name + ", has a restart bundle", bundles > 0 ? "yes" : "no", "yes");
    ++kinds[words.at("manifest.txt").at("schema")];
    ++kinds[run.decomposed() ? kCutPartition : kSerialPartition];
  }
  std::string unmet;
  for (const char* kind : {"amhd-run-manifest-3", "amhd-run-manifest-4", kCutPartition, kSerialPartition})
    if (kinds[kind] == 0) unmet = std::string("no run was expected to say ") + kind;
  for (const char* name : {"ring", "cap"}) CutShows(t, bench.Do(std::string(name) + "-stop"), bench.Do(name), unmet);
  Finish(rows, "mpi.run.labels", t, unmet,
         "Section 11.11.11 of the manual, applied to the command line", Since(t0),
         {{"runs_version_3", static_cast<double>(kinds["amhd-run-manifest-3"])},
          {"runs_version_4", static_cast<double>(kinds["amhd-run-manifest-4"])},
          {"runs_decomposed", static_cast<double>(kinds[kCutPartition])}});
}

// ---------------------------------------------------------------------------
// mpi.run.refusals
// ---------------------------------------------------------------------------
void RefusalsRow(Rows& rows, Bench& bench) {
  const auto t0 = std::chrono::steady_clock::now();
  Tally t;
  struct Case {
    const char *name, *deck;
    int processes;
    const char* grid;
    bool twice;                      // see below
    int exit_status;                 // documented: manual, Sections 6.1, 11.11.7 and 11.11.11
    std::vector<std::string> words;  // of the message
  };
  const std::string missing = bench.DeckFile("not-there");
  const Case cases[] = {
      {"planar", "planar", 4, "", true, 2, {"planar", "one process", "4"}},
      {"more-pieces-ring", "ring", 4, "3x2", true, 2, {"--grid 3x2", "6 pieces", "4 processes"}},
      {"more-pieces-cap", "cap", 4, "1x5", false, 2, {"--grid 1x5", "5 pieces", "4 processes"}},
      {"more-pieces-np1", "ring", 1, "2x1", false, 2, {"--grid 2x1", "2 pieces", "1 processes"}},
      {"no-grid-word", "ring", 4, "2by2", true, 2, {"--grid", "PRxPTHETA", "'2by2'"}},
      {"no-grid-zero", "cap", 4, "0x4", false, 2, {"--grid", "PRxPTHETA", "'0x4'"}},
      {"no-grid-half", "cap", 4, "2x", false, 2, {"--grid", "PRxPTHETA", "'2x'"}},
      {"missing-deck", "not-there", 4, "", true, 3, {"cannot read", missing}},
  };
  for (const Case& c : cases) {
    // First as a user starts it, for the exit status that the launcher returns.
    // Then, once for each kind of refusal, with a launcher that ends no process,
    // so that one is seen that would wait while the others have ended.
    for (const bool patient : {false, true}) {
      if (patient && !c.twice) continue;
      const std::string name = std::string("refusal-") + c.name + (patient ? "-patient" : "");
      const std::string parent = bench.directory + "/" + name;
      Need(MakeDirectories(parent), "the directory " + parent);
      std::vector<std::string> command = {bench.program, "--input", bench.DeckFile(c.deck), "--output", parent + "/out"};
      if (*c.grid != '\0') command.insert(command.end(), {"--grid", c.grid});
      const Ending ending = RunBounded(bench.Launch(c.processes, command), bench.directory + "/logs/" + name, kRefusalLimit_s, patient);
      ++bench.started;
      const std::vector<std::string> messages = Messages(ending.err);
      t.Same(name + ", ended within " + Fmt(kRefusalLimit_s) + " s", ending.in_time ? "yes" : "no", "yes");
      t.Same(name + ", processes left behind", std::to_string(ending.left_behind), "0");
      if (!patient) t.Same(name + ", exit status", std::to_string(ending.exit_status), std::to_string(c.exit_status));
      t.Same(name + ", number of messages [" + Joined(messages) + "]", std::to_string(messages.size()), "1");
      const std::string message = messages.empty() ? "" : messages[0];
      t.Same(name + ", who speaks", message.substr(0, 10), "amhd-run: ");
      for (const std::string& word : c.words)
        t.Same(name + ", the message [" + message + "] names '" + word + "'", message.find(word) == std::string::npos ? "no" : "yes", "yes");
      t.Same(name + ", standard output", ending.out, "");
      std::string left;
      for (const auto& entry : fs::directory_iterator(parent)) left += entry.path().filename().string() + " ";
      t.Same(name + ", files left behind", left, "");
    }
  }
  // Two programs in one launch: amhd-run, and a copy of it with one byte more at
  // its end, which is loaded and runs, but has another digest.
  {
    const std::string name = "refusal-two-programs", parent = bench.directory + "/" + name, other = parent + "-copy";
    Need(MakeDirectories(parent), "the directory " + parent);
    Require(WriteFile(other, ReadFile(bench.program) + "\n") && ::chmod(other.c_str(), 0755) == 0, "the copy of the program is written");
    std::vector<std::string> command = {bench.launcher, "--bind-to", "none"};
    for (const std::string& program : {bench.program, other}) {
      if (program == other) command.push_back(":");
      command.insert(command.end(), {"-np", "2", program, "--input", bench.DeckFile("ring"), "--output", parent + "/out"});
    }
    const Ending ending = RunBounded(command, bench.directory + "/logs/" + name, kRefusalLimit_s);
    ++bench.started;
    const std::vector<std::string> messages = Messages(ending.err);
    t.Same(name + ", ended within " + Fmt(kRefusalLimit_s) + " s", ending.in_time ? "yes" : "no", "yes");
    t.Same(name + ", processes left behind", std::to_string(ending.left_behind), "0");
    t.Same(name + ", exit status", std::to_string(ending.exit_status), "2");
    t.Same(name + ", number of messages [" + Joined(messages) + "]", std::to_string(messages.size()), "1");
    t.Same(name + ", files left behind", fs::is_empty(parent) ? "" : "some", "");
  }
  Finish(rows, "mpi.run.refusals", t, "", "Sections 6.1, 11.11.7 and 11.11.11 of the manual", Since(t0),
         {{"cases", static_cast<double>(std::size(cases))}});
}

// ---------------------------------------------------------------------------
// mpi.run.failure
// ---------------------------------------------------------------------------
void FailureRow(Rows& rows, Bench& bench) {
  const auto t0 = std::chrono::steady_clock::now();
  Tally t;
  Extra extra;
  std::string unmet;
  // `one` on one process ended as documented, with one message.
  const auto same = [&](const std::string& name, const Ending& one, const Ending& many, int documented) {
    const std::vector<std::string> expected = Messages(one.err), got = Messages(many.err);
    if (one.exit_status != documented || expected.size() != 1 || !Begins(expected[0], "amhd-run: "))
      unmet = name + " on one process: exit status " + std::to_string(one.exit_status) + ", messages [" + Joined(expected) + "]";
    t.Same(name + ", ended in time", many.in_time ? "yes" : "no", "yes");
    t.Same(name + ", processes left behind", std::to_string(many.left_behind), "0");
    t.Same(name + ", exit status", std::to_string(many.exit_status), std::to_string(one.exit_status));
    t.Same(name + ", number of messages [" + Joined(got) + "]", std::to_string(got.size()), std::to_string(expected.size()));
    for (std::size_t k = 0; k < std::min(got.size(), expected.size()); ++k) t.Same(name + ", message", got[k], expected[k]);
  };
  for (const char* name : {"refused-loop", "refused-cap"}) {
    const Run &one = bench.Do(name), &many = bench.Do(std::string(name) + "-2x2");
    same(name, one.ending, many.ending, 1);
    // In the middle: after accepted steps; and on a mesh that was cut.
    std::uint64_t steps = 0;
    for (const auto& record : one.records)
      if (record.first.find("/refused/") != std::string::npos) steps = record.second.counters.steps;
    if (steps == 0) unmet = std::string(name) + " was not refused after accepted steps";
    t.Same(many.name + ": manifest.txt", many.files.count("manifest.txt") ? "present" : "missing", "present");
    if (many.files.count("manifest.txt") && KeyValues(many.at("manifest.txt"))["mpi_grid"] != "2x2")
      unmet = many.name + " does not say that the mesh was cut";
    // The loop has a frozen fluid: its ledgers hold nothing that could differ.
    if (one.job.deck == "refused-cap") CutShows(t, many, one, unmet);
    extra.push_back({std::string("steps_before_") + name, static_cast<double>(steps)});
  }
  // An output directory that exists, and one that would lie below a file.  Both
  // runs get the same name, so that the messages can be equal.
  const std::string exists = bench.directory + "/exists", file = bench.directory + "/a-file";
  Need(MakeDirectories(exists), "the directory " + exists);
  Require(WriteFile(file, "This is a file, not a directory.\n"), "the file " + file);
  for (const char* deck : {"ring", "cap"}) {
    for (const std::string& target : {exists, file + "/out"}) {
      const std::string name = std::string("unwritable-") + deck + (target == exists ? "-exists" : "-below-a-file");
      const std::vector<std::string> command = {bench.program, "--input", bench.DeckFile(deck), "--output", target};
      std::vector<std::string> cut = command;
      cut.insert(cut.end(), {"--grid", "2x2"});
      const Ending one = RunBounded(command, bench.directory + "/logs/" + name, kRefusalLimit_s);
      same(name, one, RunBounded(bench.Launch(kProcesses, cut), bench.directory + "/logs/" + name + "-2x2", kRefusalLimit_s), 3);
      bench.started += 2;
    }
  }
  Finish(rows, "mpi.run.failure", t, unmet, "amhd-run on one process without the launcher", Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  const auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "run", "launcher", "examples", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const std::string only = a.get("only");
  const std::vector<std::pair<std::string, std::function<void(Rows&, Bench&)>>> families = {
      {"ring", [](Rows& rows, Bench& bench) { GridRow(rows, bench, "mpi.run.ring", "ring"); }},
      {"cap", [](Rows& rows, Bench& bench) { GridRow(rows, bench, "mpi.run.cap", "pair"); }},
      {"restart", RestartRow},
      {"labels", LabelsRow},
      {"refusals", RefusalsRow},
      {"failure", FailureRow}};
  const bool known = std::any_of(families.begin(), families.end(), [&](const auto& family) { return family.first == only; });
  if (a.get("run").empty() || a.get("launcher").empty() || a.get("examples").empty() || (!only.empty() && !known)) {
    std::cerr << "usage: amhd-test-parallel-run --group-dir DIR --group parallel-mpi --test-name NAME --run PROGRAM --launcher NAME "
                 "--examples DIR [--only ring|cap|restart|labels|refusals|failure]\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "run"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  std::vector<std::string> all_rows;  // of this call
  for (const auto& family : families)
    if (only.empty() || only == family.first) all_rows.push_back("mpi.run." + family.first);

  RunFamily(rows, all_rows, [&] {
    Bench bench;
    bench.program = fs::canonical(a.get("run")).string();
    bench.launcher = a.get("launcher");
    // A directory that does not exist yet; absolute, because the manifests
    // hold paths.
    const std::string base = fs::absolute(Take(ctx.value().ArtifactDir(), "the artifact directory")).string() + "/" + (only.empty() ? "all" : only);
    bench.directory = base;
    for (int n = 2; fs::exists(bench.directory); ++n) bench.directory = base + "-" + std::to_string(n);
    bench.Open(a.get("examples"));
    for (const auto& family : families)
      if (only.empty() || only == family.first) RunFamily(rows, {"mpi.run." + family.first}, [&] { family.second(rows, bench); });
    std::cerr << bench.started << " runs of amhd-run\n";
  });
  return rows.not_pass ? 1 : 0;
}
