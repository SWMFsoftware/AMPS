// tests/test_run_meridian.cpp -- verification of the spherical-meridian path
// of amhd-run (apps/run_meridian.cpp), of the manifest entry for the class
// of the initial data in both paths (DECISIONS.md item 20, term 5) and of the
// restart payload `amhd-restart-1` (amps_mhd/meridian_output.hpp).
// Part 2, stage A.  STATUS: EXPERIMENTAL; CTest label `run2d`, which belongs
// to no receipt group and to no approved inventory.
//
//   amhd-test-run-meridian --amhd-run PROGRAM --examples DIR --scratch DIR
//                          --only deck|manifest|restart|payload|examples
//
// amhd-run is exercised as a program: every case starts it as a child process
// and judges its exit status, its messages and the files it wrote.
//
// Oracles (none is the code under test)
//   deck      The rules of the deck, stated here case by case: every refused
//             deck differs from a deck that is first shown to be accepted by
//             the one change the case names, must exit with status 2, must
//             name the offending key and must leave no output directory.
//             The expanded defaults of magnetic-ring-1 are the constants of
//             proposal Appendix B2, typed here from the proposal.  The output
//             schedule is compared with lists written out here.
//   manifest  The class of the initial data follows from the physics of the
//             deck (a shock tube starts from a jump; a contact, a uniform
//             state and the smooth stage A packs do not).  The piston cases
//             follow the owner's rule of DECISIONS.md item 29: every
//             planar-piston run carries a label, the sudden start that of a
//             jump and every ramp, however long, the line that says it is
//             not classified; no ramp may be recorded as "no jump".
//   restart   (a) The uninterrupted run of the same program; arrays, clock,
//             ledger words and counters are compared bit for bit after the
//             records were read through the archive's read-only reader and
//             decoded with DecodeRestart.  (b) A run of MeridianSolver set up
//             in this file directly from the meaning of the deck, without
//             the driver; every deck key that reaches the solver has a value
//             here that is not the default of the pack or of the solver, so
//             that a key the driver dropped shows.  (c) series.tsv against
//             the restart record of the same output.  (d) Controls that must
//             be refused or must differ.
//   payload   The format as documented in amps_mhd/meridian_output.hpp:
//             bundles written here with the archive's writer, digests
//             recomputed here from the documented byte strings.
//   examples  The example decks run to completion.
//
// Every check prints one line
//   PASS|FAIL <name> | measured: <...> | expected: <...>
// and the program returns 1 if any check FAILs.  Nothing is skipped.  If
// the test program itself fails (an exception of the standard library, for
// example over a file that a broken program under test did not write) it
// prints one line `ERROR ...` and returns 3; the checks after that point
// were not run.
// SCRATCH is removed and created anew; its last path component must be
// `run2d-scratch` so that a mistyped path cannot remove anything else.
//
// All runs of one invocation are made on one host: "bit for bit" below is a
// statement about that (see amps_mhd/meridian_output.hpp, "What bit for bit
// covers").
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"
#include "amps_mhd/reader.hpp"
#include "amps_mhd/schema.hpp"
#include "amps_mhd/sha256.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/writer.hpp"
#include "run_shared.hpp"

using namespace AMPS::MHD;
namespace fs = std::filesystem;

namespace {

constexpr char kScratchName[] = "run2d-scratch";

// Exit status of this program when it fails itself (status ERROR), as
// distinct from 1 (a check FAILed) and 2 (wrong command line).
constexpr int kExitTestError = 3;

// pi [rad], typed here (not taken from the library under test).
constexpr double kTestPi = 3.14159265358979323846;

// Address space [bytes] of a child that must run out of memory: 256 MiB.
// The program and its shared libraries need a small part of it; a run of
// 2^24 meridian cells or 10^7 planar cells needs several times more.
constexpr std::uint64_t kSmallAddressSpace = std::uint64_t{256} << 20;

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------
struct Checks {
  int pass = 0, fail = 0;
  void Report(const std::string& name, bool ok, const std::string& measured, const std::string& expected) {
    std::printf("%s %s | measured: %s | expected: %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(),
                expected.c_str());
    std::fflush(stdout);
    ++(ok ? pass : fail);
  }
};

// What every case needs.
struct Setup {
  std::string amhd_run;  // the program under test
  std::string examples;  // directory of the example decks
  std::string scratch;   // directory of this family's files
};

// ---------------------------------------------------------------------------
// Files and child processes
// ---------------------------------------------------------------------------
std::string ReadFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

void WriteFile(const std::string& path, const std::string& bytes) {
  std::ofstream out(path, std::ios::binary);
  out << bytes;
}

struct Outcome {
  int exit_status = -1;  // -1: the child did not exit normally
  std::string messages;  // standard output and standard error
};

// Runs `program` with `arguments`; both output streams go to `log`.  With
// `address_space` > 0 the child may not map more than that many bytes
// (RLIMIT_AS), so that an allocation beyond it fails as it does on a machine
// with too little memory.
Outcome RunProgram(const std::string& program, const std::vector<std::string>& arguments, const std::string& log,
                   std::uint64_t address_space = 0) {
  Outcome outcome;
  std::vector<char*> argv;
  argv.push_back(const_cast<char*>(program.c_str()));
  for (const std::string& a : arguments) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    const int fd = ::open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || ::dup2(fd, 1) < 0 || ::dup2(fd, 2) < 0) ::_exit(127);
    if (address_space != 0) {
      struct rlimit limit;
      limit.rlim_cur = limit.rlim_max = static_cast<rlim_t>(address_space);
      if (::setrlimit(RLIMIT_AS, &limit) != 0) ::_exit(126);
    }
    ::execv(program.c_str(), argv.data());
    ::_exit(127);
  }
  int status = 0;
  if (child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status)) outcome.exit_status = WEXITSTATUS(status);
  outcome.messages = ReadFile(log);
  return outcome;
}

// amhd-run on the deck text `deck`: writes <scratch>/<name>.in, runs into
// the directory `output` (plus `extra` arguments); messages in
// <scratch>/<name>.log.
Outcome RunDeckInto(const Setup& at, const std::string& name, const std::string& deck, const std::string& output,
                    const std::vector<std::string>& extra = {}, std::uint64_t address_space = 0) {
  const std::string input = at.scratch + "/" + name + ".in";
  WriteFile(input, deck);
  std::vector<std::string> arguments = {"--input", input, "--output", output};
  arguments.insert(arguments.end(), extra.begin(), extra.end());
  return RunProgram(at.amhd_run, arguments, at.scratch + "/" + name + ".log", address_space);
}

// The same into <scratch>/<name>.
Outcome RunDeck(const Setup& at, const std::string& name, const std::string& deck,
                const std::vector<std::string>& extra = {}, std::uint64_t address_space = 0) {
  return RunDeckInto(at, name, deck, at.scratch + "/" + name, extra, address_space);
}

// `key=value` lines of a manifest or of a resolved deck.
std::map<std::string, std::string> KeyValues(const std::string& text) {
  std::map<std::string, std::string> entries;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line)) {
    const std::size_t eq = line.find('=');
    if (eq != std::string::npos) entries[line.substr(0, eq)] = line.substr(eq + 1);
  }
  return entries;
}

// The value of `key`, or the text "(absent)" for the report line.  A check
// that a value is PRESENT, or that it DIFFERS from something, must not rest
// on this function alone: "(absent)" is neither empty nor equal to any
// expected text.  Such checks use Filled().
std::string Value(const std::map<std::string, std::string>& entries, const std::string& key) {
  const auto it = entries.find(key);
  return it == entries.end() ? std::string("(absent)") : it->second;
}

// True when `key` is present and its value is not empty.
bool Filled(const std::map<std::string, std::string>& entries, const std::string& key) {
  const auto it = entries.find(key);
  return it != entries.end() && !it->second.empty();
}

// Rows of a tab-separated file without its header line.
std::vector<std::vector<std::string>> TsvRows(const std::string& path) {
  std::vector<std::vector<std::string>> rows;
  std::istringstream in(ReadFile(path));
  std::string line;
  bool header = true;
  while (std::getline(in, line)) {
    if (header) {
      header = false;
      continue;
    }
    std::vector<std::string> fields;
    std::istringstream cells(line);
    std::string cell;
    while (std::getline(cells, cell, '\t')) fields.push_back(cell);
    rows.push_back(fields);
  }
  return rows;
}

// Directory and identity of the restart bundle of output number `number` of
// the run in `run_directory`, from its restart.tsv ("" if it is not listed).
struct Listed {
  std::string directory, identity;
};
Listed ListedRestart(const std::string& run_directory, std::uint64_t number) {
  for (const auto& row : TsvRows(run_directory + "/restart.tsv"))
    if (row.size() == 4 && row[0] == std::to_string(number)) return {run_directory + "/" + row[2], row[3]};
  return {};
}

std::string G17(double value) {
  char text[40];
  std::snprintf(text, sizeof text, "%.17g", value);
  return text;
}

// The digests of meridian_output.hpp, computed here from the documented byte
// strings.
class Bytes {
 public:
  void Text(const std::string& text) { hash_.Update(text); }
  void U64(std::uint64_t v) {
    unsigned char b[8];
    for (int k = 0; k < 8; ++k) b[k] = static_cast<unsigned char>((v >> (8 * k)) & 0xffu);
    hash_.Update(b, 8);
  }
  void Numbers(const std::vector<double>& values) {
    U64(values.size());
    for (double x : values) {
      std::uint64_t bits = 0;
      std::memcpy(&bits, &x, 8);
      U64(bits);
    }
  }
  void Number(double x) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &x, 8);
    U64(bits);
  }
  std::string Hex() { return DigestHex(hash_.Finish()); }

 private:
  Sha256 hash_;
};

// ---------------------------------------------------------------------------
// Decks
// ---------------------------------------------------------------------------
// One deck as ordered lines, so that a case can change exactly one of them.
using Deck = std::vector<std::pair<std::string, std::string>>;

std::string Text(const Deck& deck) {
  std::string text;
  for (const auto& entry : deck) text += entry.first + "=" + entry.second + "\n";
  return text;
}
Deck With(Deck deck, const std::string& key, const std::string& value) {
  for (auto& entry : deck)
    if (entry.first == key) {
      entry.second = value;
      return deck;
    }
  deck.push_back({key, value});
  return deck;
}
Deck Without(Deck deck, const std::string& key) {
  Deck kept;
  for (const auto& entry : deck)
    if (entry.first != key) kept.push_back(entry);
  return kept;
}
Deck Renamed(Deck deck, const std::string& key, const std::string& new_key) {
  for (auto& entry : deck)
    if (entry.first == key) entry.first = new_key;
  return deck;
}

// The named profile of Appendix B2 on a small mesh, three outputs.
constexpr int kRingNr = 16, kRingNtheta = 32;
constexpr double kRingStride_s = 0.02;
Deck RingDeck() {
  return {{"schema", "amhd-run-1"},  {"problem", "magnetic-ring-1"}, {"geometry", "spherical-axisymmetric"},
          {"frame", "controlled-inertial"}, {"nr", "16"}, {"ntheta", "32"}, {"output_stride_s", "0.02"}};
}

// A torsional wave of the pack axial_wave, two outputs.  Every key that
// reaches the pack or the solver has a value that is NOT the default of the
// pack (problems/meridian.hpp: rho 1, v_A 1, a 1.5, gamma 5/3, amplitude
// 1e-4, normalising radius 2 m, wavenumber 2 pi) nor of the mesh (inner
// radius 1 m), so that a key the driver failed to pass on changes the run.
constexpr double kWaveStop_s = 0.1, kWaveStride_s = 0.05;
constexpr int kWaveNr = 12, kWaveNtheta = 24;
constexpr double kWaveRmin_m = 1.25, kWaveRmax_m = 2.5, kWaveGamma = 1.4, kWaveRho_kg_m3 = 2.5, kWaveSound_m_s = 2.0,
                 kWaveAlfven_m_s = 1.25, kWaveAmplitude = 2e-4, kWaveNumber_rad_m = 5.0;
Deck WaveDeck() {
  return {{"schema", "amhd-run-1"},
          {"problem", "axial_wave/torsional-wave"},
          {"geometry", "spherical-axisymmetric"},
          {"frame", "controlled-inertial"},
          {"r_min_m", "1.25"},
          {"r_max_m", "2.5"},
          {"nr", "12"},
          {"ntheta", "24"},
          {"gamma", "1.4"},
          {"rho_kg_m3", "2.5"},
          {"sound_m_s", "2"},
          {"alfven_m_s", "1.25"},
          {"wave_amplitude", "2e-4"},
          {"wavenumber_rad_m", "5"},
          {"stop_s", "0.1"},
          {"output_stride_s", "0.05"}};
}

// A weak flux loop on the same shell and background (the kinematic induction
// problem; its field is far below sqrt(mu0 rho) a, as section 12 intends).
// The exponent is not the pack's default 6, and no other loop key is zero.
constexpr double kLoopAmplitude_Wb = 3e-7, kLoopAxisDistance_m = 1.1, kLoopHeight_m = 0.8, kLoopRadius_m = 0.4,
                 kLoopSpeed_m_s = 1.5;
constexpr int kLoopExponent = 5;
Deck LoopDeck() {
  Deck deck = Without(Without(Without(WaveDeck(), "alfven_m_s"), "wave_amplitude"), "wavenumber_rad_m");
  for (const auto& entry : Deck{{"problem", "axial_wave/flux-loop"}, {"loop_amplitude_Wb", "3e-7"},
                                {"loop_axis_distance_m", "1.1"}, {"loop_height_m", "0.8"}, {"loop_radius_m", "0.4"},
                                {"loop_exponent", "5"}, {"loop_speed_m_s", "1.5"}})
    deck = With(deck, entry.first, entry.second);
  return deck;
}

// A flux loop that the solver must refuse.  The loop problem holds the fluid
// fixed; this loop is far stronger than the kinematic test intends (its
// field pressure exceeds the gas pressure), and the run stops with exhausted
// retries after a few accepted steps.  Used for the record of a refused run.
Deck RefusedLoopDeck() {
  return {{"schema", "amhd-run-1"},
          {"problem", "axial_wave/flux-loop"},
          {"geometry", "spherical-axisymmetric"},
          {"frame", "controlled-inertial"},
          {"r_min_m", "1"},
          {"r_max_m", "2"},
          {"nr", "16"},
          {"ntheta", "32"},
          {"gamma", "1.6666666666666667"},
          {"rho_kg_m3", "1"},
          {"sound_m_s", "1.5"},
          {"loop_amplitude_Wb", "1e-3"},
          {"loop_axis_distance_m", "0.9"},
          {"loop_height_m", "1"},
          {"loop_radius_m", "0.3"},
          {"loop_exponent", "6"},
          {"loop_speed_m_s", "1"},
          {"stop_s", "0.1"},
          {"output_stride_s", "0.05"}};
}

// A planar shock tube (Brio & Wu 1988 in SI units, as examples/planar-brio-wu.in)
// on a short column.
Deck StepDeck() {
  return {{"schema", "amhd-run-1"},     {"problem", "planar-step"},   {"geometry", "planar"},
          {"frame", "controlled-inertial"}, {"cells", "64"},          {"length_m", "1"},
          {"gamma", "2"},               {"stop_s", "0.02"},           {"output_stride_s", "0.02"},
          {"bx_T", "8.407486826885308e-4"}, {"jump_m", "0.5"},
          {"left_rho_kg_m3", "1"},      {"left_p_Pa", "1"},           {"left_vx_m_s", "0"},
          {"left_vy_m_s", "0"},         {"left_vz_m_s", "0"},         {"left_by_T", "1.1209982435847077e-3"},
          {"left_bz_T", "0"},           {"right_rho_kg_m3", "0.125"}, {"right_p_Pa", "0.1"},
          {"right_vx_m_s", "0"},        {"right_vy_m_s", "0"},        {"right_vz_m_s", "0"},
          {"right_by_T", "-1.1209982435847077e-3"}, {"right_bz_T", "0"}};
}
// The same column with the right state equal to the left one (density,
// pressure and transverse field are the three entries in which they differ).
Deck UniformStepDeck() {
  return With(With(With(StepDeck(), "right_rho_kg_m3", "1"), "right_p_Pa", "1"), "right_by_T", "1.1209982435847077e-3");
}

// A piston of proposal section 9.3 (as examples/planar-piston-ramp.in) on a
// short column and for a short time.
Deck PistonDeck(const std::string& ramp_s) {
  return {{"schema", "amhd-run-1"}, {"problem", "planar-piston"}, {"geometry", "planar"},
          {"frame", "controlled-inertial"}, {"cells", "64"}, {"length_m", "2e9"},
          {"gamma", "1.6666666666666667"}, {"stop_s", "10"}, {"output_stride_s", "10"},
          {"rho1_kg_m3", "1e-17"}, {"a1_m_s", "1400000"}, {"piston_speed_m_s", "1400000"},
          {"bn_T", "0"}, {"ramp_s", ramp_s}};
}

// ---------------------------------------------------------------------------
// Family `deck`
// ---------------------------------------------------------------------------
// The deck must be refused: exit status 2, every word of `must_name` in the
// message, and no output directory.  `address_space` limits the memory of the
// child (see RunProgram); a deck that is refused needs none.
void Refused(Checks& checks, const Setup& at, const std::string& name, const Deck& deck,
             const std::vector<std::string>& must_name, const std::vector<std::string>& extra = {},
             std::uint64_t address_space = 0) {
  const Outcome outcome = RunDeck(at, name, Text(deck), extra, address_space);
  bool named = true;
  for (const std::string& word : must_name) named = named && outcome.messages.find(word) != std::string::npos;
  const bool no_output = !fs::exists(at.scratch + "/" + name);
  std::string expected = "exit 2, message names";
  for (const std::string& word : must_name) expected += " '" + word + "'";
  checks.Report("deck.refused." + name, outcome.exit_status == 2 && named && no_output,
                "exit " + std::to_string(outcome.exit_status) + (no_output ? ", no output directory" : ", OUTPUT WRITTEN") +
                    ", message: " + outcome.messages.substr(0, outcome.messages.find('\n')),
                expected + ", no output directory");
}

void DeckFamily(Checks& checks, const Setup& at) {
  // ---- the decks that every refusal case starts from are accepted ------------
  const Outcome ring = RunDeck(at, "ring", Text(RingDeck()));
  checks.Report("deck.accepted.ring", ring.exit_status == 0, "exit " + std::to_string(ring.exit_status) + " " + ring.messages,
                "exit 0");
  const Outcome wave = RunDeck(at, "wave", Text(WaveDeck()));
  checks.Report("deck.accepted.wave", wave.exit_status == 0, "exit " + std::to_string(wave.exit_status) + " " + wave.messages,
                "exit 0");
  const Outcome step = RunDeck(at, "step", Text(StepDeck()));
  checks.Report("deck.accepted.planar_step", step.exit_status == 0,
                "exit " + std::to_string(step.exit_status) + " " + step.messages, "exit 0");

  // ---- the other problems of the pack axial_wave run as well ------------------
  // Each deck is the wave deck with the keys of its own problem; the manifest
  // must name the object the pack built.
  {
    const Deck background = Without(Without(WaveDeck(), "wave_amplitude"), "wavenumber_rad_m");
    const std::vector<std::pair<std::string, Deck>> cases = {
        {"axial_wave/uniform-axial-field", background},
        {"axial_wave/rest-gas", Without(background, "alfven_m_s")},
        {"axial_wave/flux-loop", LoopDeck()}};
    for (const auto& one : cases) {
      const std::string name = "pack_" + one.first.substr(one.first.find('/') + 1);
      const Outcome outcome = RunDeck(at, name, Text(With(one.second, "problem", one.first)));
      const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/" + name + "/manifest.txt"));
      const bool loop_case = one.first == "axial_wave/flux-loop";
      checks.Report("deck.accepted." + name,
                    outcome.exit_status == 0 && Value(manifest, "problem_name") == one.first &&
                        Value(manifest, "run_complete") == "true" && Value(manifest, "freeze_fluid") == (loop_case ? "true" : "false"),
                    "exit " + std::to_string(outcome.exit_status) + ", problem_name=" + Value(manifest, "problem_name") +
                        ", freeze_fluid=" + Value(manifest, "freeze_fluid") + " " + outcome.messages,
                    std::string("exit 0, the pack's object of that name, the fluid ") + (loop_case ? "held fixed" : "free"));
    }
  }

  // ---- the resolved deck of the named profile lists the B2 constants ----------
  // Appendix B2: r0 = 1 m, r_max = 2 m, rho = 1 kg/m3, v_A = 1 m/s,
  // a = 1.5 m/s, gamma = 5/3, uniform spacing, full shell, the method of B1
  // (hlld, mc, ssprk2, cfl 0.35, 8 halvings) and the stop time of section 12,
  // 0.1 r0 / sqrt(a^2 + v_A^2).
  {
    const std::map<std::string, std::string> resolved = KeyValues(ReadFile(at.scratch + "/ring/resolved.txt"));
    const std::map<std::string, std::string> b2 = {
        {"r0_m", "1"}, {"r_min_m", "1"}, {"r_max_m", "2"}, {"rho_kg_m3", "1"}, {"alfven_m_s", "1"},
        {"sound_m_s", "1.5"}, {"gamma", G17(5.0 / 3.0)}, {"r_spacing", "uniform"}, {"theta_min_rad", "0"},
        {"theta_max_rad", G17(3.14159265358979323846)}, {"solver", "hlld"}, {"reconstruction", "mc"},
        {"integrator", "ssprk2"}, {"cfl", G17(0.35)}, {"max_halvings", "8"}, {"start_s", "0"},
        {"stop_s", G17(0.1 * 1.0 / std::sqrt(1.5 * 1.5 + 1.0 * 1.0))},
        {"ring_amplitude", G17(0.2)}, {"ring_axis_distance_m", G17(1.4)}, {"ring_height_m", "0.5"},
        {"ring_sigma_m", G17(0.04)}};
    std::string wrong;
    for (const auto& entry : b2)
      if (Value(resolved, entry.first) != entry.second)
        wrong += " " + entry.first + "=" + Value(resolved, entry.first) + " (B2: " + entry.second + ")";
    checks.Report("deck.ring.resolved_lists_b2", wrong.empty(), wrong.empty() ? "all " + std::to_string(b2.size()) + " agree" : wrong,
                  "every B2 constant and B1 method default in resolved.txt");
  }

  // ---- refusals: one change each -----------------------------------------------
  const Deck w = WaveDeck();
  Refused(checks, at, "unknown_key", With(w, "gravity", "point-mass"), {"gravity", "unknown key"});
  Refused(checks, at, "missing_key", Without(w, "sound_m_s"), {"sound_m_s", "missing"});
  Refused(checks, at, "wrong_unit", Renamed(w, "r_max_m", "r_max_km"), {"r_max_km", "unit"});
  Refused(checks, at, "cfl_above_one", With(w, "cfl", "1.5"), {"cfl"});
  Refused(checks, at, "one_radial_cell", With(w, "nr", "1"), {"nr"});
  Refused(checks, at, "negative_density", With(w, "rho_kg_m3", "-1"), {"rho_kg_m3"});
  Refused(checks, at, "angle_above_pi", With(w, "theta_max_rad", "3.2"), {"theta_max_rad"});
  Refused(checks, at, "fractional_count", With(w, "ntheta", "32.5"), {"ntheta"});
  Refused(checks, at, "unknown_solver", With(w, "solver", "roe"), {"solver", "not one of"});
  Refused(checks, at, "unknown_integrator", With(w, "integrator", "euler"), {"integrator", "not one of"});
  Refused(checks, at, "planar_geometry_for_meridian_problem", With(w, "geometry", "planar"), {"geometry", "not one of"});
  Refused(checks, at, "meridian_geometry_for_planar_problem", With(StepDeck(), "geometry", "spherical-axisymmetric"),
          {"geometry", "not one of"});
  Refused(checks, at, "key_of_another_problem", With(w, "loop_radius_m", "0.3"), {"loop_radius_m", "unknown key"});
  Refused(checks, at, "inverted_radii", With(w, "r_max_m", "0.5"), {"r_min < r_max"});
  // A problem token that no build enables.
  Refused(checks, at, "unknown_problem", With(w, "problem", "no-such-problem"), {"no-such-problem", "not enabled"});
  // The token of the cap of stage B on this deck of another problem.  A build
  // without the solar packs does not enable the token.  A build with them
  // applies the strict schema of the cap deck (apps/run_solar.cpp), which
  // this deck does not satisfy: its values are not those of the card and it
  // lacks keys of the card, so the deck parser refuses it.  Either way the
  // deck is refused with exit status 2 and nothing is written.
#if AMHD_SOLAR_ENABLED
  Refused(checks, at, "cap_problem_token", With(w, "problem", "solar-cap-1"), {"invalid_input", "ParseConfig"});
#else
  Refused(checks, at, "cap_problem_token", With(w, "problem", "solar-cap-1"), {"solar-cap-1", "not enabled"});
#endif
  // The cell count: each direction admits 2^20 cells, both together 2^24
  // (kMaxCells of apps/run_shared.hpp; 4096 * 4096 is the bound itself).
  // The children are limited to kSmallAddressSpace so that a program that
  // failed to refuse these decks would stop at once instead of computing on
  // tens of gigabytes; the refusal itself needs no memory.
  Refused(checks, at, "cell_count_one_row_above_the_limit", With(With(w, "nr", "4096"), "ntheta", "4097"),
          {"16781312 cells", "16777216"}, {}, kSmallAddressSpace);
  Refused(checks, at, "cell_count_of_both_direction_limits", With(With(w, "nr", "1048576"), "ntheta", "1048576"),
          {"1099511627776 cells", "16777216"}, {}, kSmallAddressSpace);
  // More than 10000 outputs (0.1 s in strides of 1e-6 s).
  Refused(checks, at, "too_many_outputs", With(w, "output_stride_s", "1e-6"), {"10000 outputs"});
  // The named profile: its constants cannot be changed, and solar keys are
  // refused (B2: "Reject solar keys for this input").
  const Deck r = RingDeck();
  Refused(checks, at, "ring_changed_constant", With(r, "gamma", "1.4"), {"gamma"});
  Refused(checks, at, "ring_changed_domain", With(r, "r_max_m", "3"), {"r_max_m"});
  Refused(checks, at, "ring_solar_key", With(r, "gm_m3_s2", "1.3271244e20"), {"gm_m3_s2", "unknown key"});
  // The command line.
  Refused(checks, at, "max_outputs_zero", r, {"--max-outputs"}, {"--max-outputs", "0"});
  Refused(checks, at, "restart_without_identity", r, {"--restart-identity"}, {"--restart", at.scratch + "/ring/restart/00001"});
  Refused(checks, at, "restart_option_for_planar", StepDeck(), {"spherical-meridian"}, {"--max-outputs", "1"});
  Refused(checks, at, "unknown_option", r, {"unknown option"}, {"--overwrite", "yes"});

  // ---- an existing output directory is never overwritten -----------------------
  {
    const std::string before = ReadFile(at.scratch + "/ring/manifest.txt");
    const Outcome again = RunDeck(at, "ring", Text(RingDeck()));
    checks.Report("deck.existing_output_refused",
                  again.exit_status == 3 && ReadFile(at.scratch + "/ring/manifest.txt") == before && !before.empty() &&
                      again.messages.find("output directory exists") != std::string::npos,
                  "exit " + std::to_string(again.exit_status) + " " + again.messages.substr(0, again.messages.find('\n')),
                  "exit 3, 'output directory exists', earlier result untouched");
  }
  // The same for the planar path, and for a regular file of that name in
  // both paths: whatever has the name already, the run is refused and the
  // thing is left as it was.
  {
    const std::string before = ReadFile(at.scratch + "/step/manifest.txt");
    const Outcome again = RunDeck(at, "step", Text(StepDeck()));
    checks.Report("deck.planar.existing_output_refused",
                  again.exit_status == 3 && ReadFile(at.scratch + "/step/manifest.txt") == before && !before.empty() &&
                      again.messages.find("output directory exists") != std::string::npos,
                  "exit " + std::to_string(again.exit_status) + " " + again.messages.substr(0, again.messages.find('\n')),
                  "exit 3, 'output directory exists', earlier result untouched");
    const std::string content = "a file that was here first\n";
    for (const auto& one : std::vector<std::pair<std::string, Deck>>{{"deck.existing_file_as_output_refused", RingDeck()},
                                                                     {"deck.planar.existing_file_as_output_refused", StepDeck()}}) {
      const std::string name = one.first.find("planar") != std::string::npos ? "file_in_the_way_planar" : "file_in_the_way";
      WriteFile(at.scratch + "/" + name, content);
      const Outcome outcome = RunDeck(at, name, Text(one.second));
      checks.Report(one.first,
                    outcome.exit_status == 3 && fs::is_regular_file(at.scratch + "/" + name) &&
                        ReadFile(at.scratch + "/" + name) == content &&
                        outcome.messages.find("output directory exists") != std::string::npos,
                    "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages.substr(0, outcome.messages.find('\n')),
                    "exit 3, 'output directory exists', the file untouched");
    }
  }
  // Parent directories that do not exist are created (only the last
  // component must be new).
  {
    const std::string output = at.scratch + "/new_parent/second/run";
    const Outcome outcome = RunDeckInto(at, "new_parents", Text(RingDeck()), output);
    checks.Report("deck.accepted.output_below_new_parent_directories",
                  outcome.exit_status == 0 && fs::is_regular_file(output + "/manifest.txt"),
                  "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages, "exit 0 and a manifest in the new directory");
  }

  // ---- the white space of the strict parser around the problem line ------------
  // The parser removes space, tab, vertical tab, form feed and carriage
  // return around a line, a key and a value; the scan that selects the path
  // must read the same problem (it once kept a trailing form feed).
  {
    const std::string text = Text(Without(WaveDeck(), "problem")) + "\v  problem\t= axial_wave/torsional-wave \f\r\n";
    const Outcome outcome = RunDeck(at, "white_space", text);
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/white_space/manifest.txt"));
    checks.Report("deck.accepted.parser_white_space_around_problem",
                  outcome.exit_status == 0 && Value(manifest, "problem") == "axial_wave/torsional-wave",
                  "exit " + std::to_string(outcome.exit_status) + ", problem=" + Value(manifest, "problem") + " " + outcome.messages,
                  "exit 0 with the problem of the line");
  }

  // ---- an angular boundary that just misses the axis ----------------------------
  // 1e-3 rad and the binary64 number below pi are closer to the axis than one
  // cell width (pi / 24) without being on it.  The boundaries are exterior,
  // as the deck states, and the program says so on the error stream.
  {
    const Deck deck = With(With(WaveDeck(), "theta_min_rad", "1e-3"), "theta_max_rad", "3.1415926535897927");
    const Outcome outcome = RunDeck(at, "near_axis", Text(deck));
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/near_axis/manifest.txt"));
    const auto says = [&](const std::string& words) { return outcome.messages.find(words) != std::string::npos; };
    checks.Report("deck.near_axis_boundary.notice",
                  outcome.exit_status == 0 && says("notice: theta_min_rad=0.001 ") && says("the lower angular boundary") &&
                      says("notice: theta_max_rad=3.1415926535897927 ") && says("the upper angular boundary") &&
                      Value(manifest, "boundary_lower") == "exterior" && Value(manifest, "boundary_upper") == "exterior",
                  "exit " + std::to_string(outcome.exit_status) + ", boundaries " + Value(manifest, "boundary_lower") + "/" +
                      Value(manifest, "boundary_upper") + ", messages: " + outcome.messages.substr(0, 160),
                  "exit 0, exterior boundaries, one notice per boundary naming its key and angle");
    // Control: the full shell (boundaries on the axis) gets no notice.
    checks.Report("deck.near_axis_boundary.no_notice_on_the_axis", wave.exit_status == 0 && wave.messages.find("notice") == std::string::npos,
                  wave.messages.empty() ? "no message" : wave.messages.substr(0, 120), "no notice for theta 0 .. pi");
  }

  // ---- memory -------------------------------------------------------------------
  // A deck of exactly kMaxCells cells passes the deck validation (it is not
  // exit status 2) and is then too large for a process limited to
  // kSmallAddressSpace: exit status 3, a message, no output directory.  The
  // same deck with one more row of cells is refused by the validation (case
  // cell_count_one_row_above_the_limit above), so the pair locates the bound.
  {
    const Outcome outcome = RunDeck(at, "at_the_cell_limit", Text(With(With(w, "nr", "4096"), "ntheta", "4096")), {}, kSmallAddressSpace);
    checks.Report("deck.memory.deck_at_the_cell_limit_passes_validation",
                  outcome.exit_status == 3 && outcome.messages.find("out of memory") != std::string::npos &&
                      !fs::exists(at.scratch + "/at_the_cell_limit"),
                  "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages.substr(0, 120),
                  "exit 3 'out of memory' under a 256 MiB address space, no output directory");
    // The planar path under the same limit (10^7 cells, the most its schema admits).
    const Outcome planar = RunDeck(at, "planar_out_of_memory", Text(With(StepDeck(), "cells", "10000000")), {}, kSmallAddressSpace);
    checks.Report("deck.memory.planar_out_of_memory",
                  planar.exit_status == 3 && planar.messages.find("out of memory") != std::string::npos &&
                      !fs::exists(at.scratch + "/planar_out_of_memory"),
                  "exit " + std::to_string(planar.exit_status) + " " + planar.messages.substr(0, 120),
                  "exit 3 'out of memory' under a 256 MiB address space, no output directory");
    // Control: the limit itself does not stop an ordinary run.
    const Outcome small = RunDeck(at, "small_under_the_limit", Text(RingDeck()), {}, kSmallAddressSpace);
    checks.Report("deck.memory.control_small_run_under_the_same_limit", small.exit_status == 0,
                  "exit " + std::to_string(small.exit_status) + " " + small.messages.substr(0, 120), "exit 0");
  }
}

// ---------------------------------------------------------------------------
// The output schedule (Run::OutputTimes of apps/run_shared.hpp)
// ---------------------------------------------------------------------------
// `expected` is the list written out by the case; the comparison is bitwise.
void ScheduleIs(Checks& checks, const std::string& name, double stop_s, double stride_s, const std::vector<double>& expected) {
  const Result<std::vector<double>> got = Run::OutputTimes(stop_s, stride_s);
  std::string measured = got.ok() ? std::to_string(got.value().size()) + " outputs:" : got.error().Describe();
  if (got.ok())
    for (std::size_t i = 0; i < got.value().size() && i < 6; ++i) measured += " " + G17(got.value()[i]);
  std::string wanted = std::to_string(expected.size()) + " outputs:";
  for (double t : expected) wanted += " " + G17(t);
  checks.Report("deck.schedule." + name,
                got.ok() && got.value().size() == expected.size() &&
                    std::memcmp(got.value().data(), expected.data(), expected.size() * sizeof(double)) == 0,
                measured, wanted);
}

void ScheduleChecks(Checks& checks) {
  // Binary fractions: nothing rounds.
  ScheduleIs(checks, "stride_divides_stop_exactly", 0.5, 0.25, {0.25, 0.5});
  // 3 * 0.3 is 0.8999999999999999 in binary64, one unit in the last place
  // BELOW 0.9: the multiple must not become an output of its own next to the
  // stop time.
  ScheduleIs(checks, "third_multiple_rounds_below_stop", 0.9, 0.3, {1 * 0.3, 2 * 0.3, 0.9});
  // 3 * 0.1 is 0.30000000000000004, ABOVE 0.3.
  ScheduleIs(checks, "third_multiple_rounds_above_stop", 0.3, 0.1, {1 * 0.1, 2 * 0.1, 0.3});
  // A stop time that is not a multiple: the remainder is the last interval.
  ScheduleIs(checks, "remainder_is_the_last_interval", 0.07, 0.02, {1 * 0.02, 2 * 0.02, 3 * 0.02, 0.07});
  // A stride beyond the stop time: the stop time alone.
  ScheduleIs(checks, "stride_beyond_stop", 0.03, 1e300, {0.03});
  // The limit of 10000 outputs: reached exactly, and exceeded by one.
  {
    const Result<std::vector<double>> most = Run::OutputTimes(10000.0, 1.0);
    const Result<std::vector<double>> more = Run::OutputTimes(10001.0, 1.0);
    checks.Report("deck.schedule.limit_of_10000_outputs",
                  most.ok() && most.value().size() == 10000 && most.value().front() == 1.0 && most.value().back() == 10000.0 &&
                      !more.ok() && more.error().code == Code::invalid_input,
                  (most.ok() ? std::to_string(most.value().size()) + " outputs accepted" : most.error().Describe()) + "; 10001: " +
                      (more.ok() ? "ACCEPTED" : more.error().Describe()),
                  "10000 outputs accepted, 10001 refused as invalid input");
  }
}

// ---------------------------------------------------------------------------
// Family `manifest`
// ---------------------------------------------------------------------------
// Runs the deck and compares the class of the initial data in its manifest
// with `jump`, the answer that follows from the physics of the deck.
void JumpClass(Checks& checks, const Setup& at, const std::string& name, const Deck& deck, bool jump) {
  const Outcome outcome = RunDeck(at, name, Text(deck));
  const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/" + name + "/manifest.txt"));
  const std::string recorded = Value(manifest, "initial_data_contain_shock_jump");
  const std::string label = Value(manifest, "limitation_label");
  // A run from a jump carries a label; a run without one carries `none`.
  const bool label_ok = jump ? (Filled(manifest, "limitation_label") && label != "none") : label == "none";
  checks.Report("manifest.jump_class." + name,
                outcome.exit_status == 0 && recorded == (jump ? "true" : "false") && label_ok,
                "exit " + std::to_string(outcome.exit_status) + ", initial_data_contain_shock_jump=" + recorded +
                    ", limitation_label=" + label,
                std::string("exit 0, ") + (jump ? "true with a limitation label" : "false with limitation_label=none"));
}

void ManifestFamily(Checks& checks, const Setup& at) {
  // Two-dimensional packs of stage A: smooth initial data.
  JumpClass(checks, at, "ring", RingDeck(), false);
  JumpClass(checks, at, "torsional_wave", WaveDeck(), false);
  // Planar: a shock tube starts from a jump.
  JumpClass(checks, at, "shock_tube", StepDeck(), true);
  // Equal states: nothing jumps.
  JumpClass(checks, at, "uniform_step", UniformStepDeck(), false);
  // A contact: the states differ in density alone (inside the scope, item 19).
  JumpClass(checks, at, "contact", With(UniformStepDeck(), "right_rho_kg_m3", "0.125"), false);
  // A pressure step alone starts a shock.
  JumpClass(checks, at, "pressure_step", With(UniformStepDeck(), "right_p_Pa", "0.1"), true);
  // A velocity step alone (colliding or receding streams).
  JumpClass(checks, at, "velocity_step", With(UniformStepDeck(), "right_vx_m_s", "-0.5"), true);
  // A step in one transverse component alone, of the velocity or of the
  // field.  With a normal field such a step is not a stationary
  // discontinuity: it sends out Alfven and compressive waves.  It is not the
  // contact of item 19, so the run carries the label.  One case per
  // component the rule compares.
  JumpClass(checks, at, "transverse_velocity_step_y", With(UniformStepDeck(), "right_vy_m_s", "0.5"), true);
  JumpClass(checks, at, "transverse_velocity_step_z", With(UniformStepDeck(), "right_vz_m_s", "0.5"), true);
  JumpClass(checks, at, "transverse_field_step_y", With(UniformStepDeck(), "right_by_T", "-1.1209982435847077e-3"), true);
  JumpClass(checks, at, "transverse_field_step_z", With(UniformStepDeck(), "right_bz_T", "1.1209982435847077e-3"), true);

  // The piston (DECISIONS.md item 29: every planar-piston run carries a
  // label until a threshold for the ramp time is set).  A ramp time of 0 is
  // the sudden start: a jump, with the same label as the shock tube above.
  // Every positive ramp time is `unclassified` and carries a different
  // line, which says that it is not classified: 40 s, the ramp of proposal
  // section 9.3, and equally 1e-9 s, which is a sudden start in all but
  // name.  No ramp may read `false` or carry `none`.  Every piston manifest
  // also records the ramp time itself and the name of the rule, so that a
  // run can be judged again when a threshold exists.
  {
    struct PistonCase {
      const char* name;
      const char* ramp_s;   // as the deck states it
      double ramp_value_s;  // the same number
      const char* recorded; // expected value of initial_data_contain_shock_jump
    };
    const std::string jump_label =
        Value(KeyValues(ReadFile(at.scratch + "/shock_tube/manifest.txt")), "limitation_label");
    for (const PistonCase& one : {PistonCase{"sudden_start_is_a_jump", "0", 0.0, "true"},
                                  PistonCase{"tiny_ramp_is_labelled", "1e-9", 1e-9, "unclassified"},
                                  PistonCase{"long_ramp_is_labelled", "40", 40.0, "unclassified"}}) {
      const std::string name = std::string("piston_") + one.name;
      const Outcome outcome = RunDeck(at, name, Text(PistonDeck(one.ramp_s)));
      const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/" + name + "/manifest.txt"));
      const std::string label = Value(manifest, "limitation_label");
      const bool sudden = std::string(one.recorded) == "true";
      const bool label_ok = !label.empty() && label != "none" && !jump_label.empty() && jump_label != "none" &&
                            (sudden ? label == jump_label : (label != jump_label && label.rfind("NOT CLASSIFIED", 0) == 0));
      checks.Report(std::string("manifest.piston_rule.") + one.name,
                    outcome.exit_status == 0 && Value(manifest, "initial_data_contain_shock_jump") == one.recorded && label_ok &&
                        Value(manifest, "piston_ramp_s") == G17(one.ramp_value_s) &&
                        Value(manifest, "piston_ramp_rule") == "every-run-labelled",
                    "exit " + std::to_string(outcome.exit_status) + ", initial_data_contain_shock_jump=" +
                        Value(manifest, "initial_data_contain_shock_jump") + ", limitation_label=" + label.substr(0, 24) +
                        ", piston_ramp_s=" + Value(manifest, "piston_ramp_s") + ", piston_ramp_rule=" +
                        Value(manifest, "piston_ramp_rule"),
                    std::string("exit 0; ") + one.recorded +
                        (sudden ? " with the label of a jump" : " with the line that says it is not classified") +
                        "; piston_ramp_s=" + G17(one.ramp_value_s) + " and piston_ramp_rule=every-run-labelled recorded");
    }
    // A run that is not a piston has neither line.
    const std::map<std::string, std::string> step = KeyValues(ReadFile(at.scratch + "/shock_tube/manifest.txt"));
    const std::map<std::string, std::string> ring = KeyValues(ReadFile(at.scratch + "/ring/manifest.txt"));
    const bool absent = step.count("piston_ramp_s") == 0 && step.count("piston_ramp_rule") == 0 &&
                        ring.count("piston_ramp_s") == 0 && ring.count("piston_ramp_rule") == 0 && !step.empty() && !ring.empty();
    checks.Report("manifest.piston_lines_only_for_the_piston", absent, absent ? "absent in both" : "present",
                  "no piston_ramp_s and no piston_ramp_rule in a planar-step and in a meridian manifest");
  }

  // The two lines both paths write, for each of the three answers.  No
  // stage A meridian pack starts from a jump, so the labelled case of the
  // two-dimensional path cannot be reached through the program; this is the
  // function it calls, with the mapping from the pack's yes or no.
  const std::map<std::string, std::string> yes = KeyValues(Run::InitialDataManifestLines(Run::InitialDataClass::jump));
  const std::map<std::string, std::string> no = KeyValues(Run::InitialDataManifestLines(Run::InitialDataClass::no_jump));
  const std::map<std::string, std::string> open =
      KeyValues(Run::InitialDataManifestLines(Run::InitialDataClass::unclassified));
  checks.Report("manifest.lines_for_every_answer",
                yes.size() == 2 && no.size() == 2 && open.size() == 2 && Value(yes, "initial_data_contain_shock_jump") == "true" &&
                    Value(no, "initial_data_contain_shock_jump") == "false" &&
                    Value(open, "initial_data_contain_shock_jump") == "unclassified" && Value(no, "limitation_label") == "none" &&
                    Filled(yes, "limitation_label") && Value(yes, "limitation_label") != "none" &&
                    Filled(open, "limitation_label") && Value(open, "limitation_label") != "none" &&
                    Value(open, "limitation_label") != Value(yes, "limitation_label") &&
                    Run::ClassOfJump(true) == Run::InitialDataClass::jump &&
                    Run::ClassOfJump(false) == Run::InitialDataClass::no_jump,
                "jump: " + Value(yes, "limitation_label") + "; no jump: " + Value(no, "limitation_label") +
                    "; not classified: " + Value(open, "limitation_label"),
                "a label for a jump, `none` without, a different label when not classified");

  // The schema token, typed here and not taken from the program's constant:
  // version 3 is the one whose `initial_data_contain_shock_jump` has the
  // third value `unclassified` (DECISIONS.md item 29).  Both paths write it.
  {
    const std::string planar = Value(KeyValues(ReadFile(at.scratch + "/shock_tube/manifest.txt")), "schema");
    const std::string meridian = Value(KeyValues(ReadFile(at.scratch + "/ring/manifest.txt")), "schema");
    checks.Report("manifest.schema_token", planar == "amhd-run-manifest-3" && meridian == "amhd-run-manifest-3",
                  "planar: " + planar + "; meridian: " + meridian, "amhd-run-manifest-3 in both paths");
  }

  // A two-dimensional run says in its manifest that it wrote no series
  // archive, and none exists in its output.
  {
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/ring/manifest.txt"));
    bool series_root = false;
    for (const auto& entry : fs::recursive_directory_iterator(at.scratch + "/ring"))
      series_root = series_root || entry.path().filename() == "series.txt";
    checks.Report("manifest.no_series_archive",
                  Value(manifest, "series_archive") == "not-written" &&
                      Value(manifest, "series_archive_reason").find("region") != std::string::npos && !series_root,
                  "series_archive=" + Value(manifest, "series_archive") + (series_root ? ", a series.txt exists" : ", no series.txt"),
                  "not-written, with the reason, and no series root file");
  }

  // ---- what the meridian manifest says about the run ------------------------------
  // The wave deck is a full shell: both angular boundaries lie on the axis.
  // The face solver is the token of the deck (the default, and `hll` when the
  // deck says so).  The geometry digest is recomputed here from the documented
  // byte string over the faces of a mesh built here from the deck's numbers.
  {
    const Outcome other = RunDeck(at, "torsional_wave_hll", Text(With(WaveDeck(), "solver", "hll")));
    const std::map<std::string, std::string> wave = KeyValues(ReadFile(at.scratch + "/torsional_wave/manifest.txt"));
    const std::map<std::string, std::string> hll = KeyValues(ReadFile(at.scratch + "/torsional_wave_hll/manifest.txt"));
    checks.Report("manifest.meridian.boundaries",
                  Value(wave, "boundary_inner") == "exterior" && Value(wave, "boundary_outer") == "exterior" &&
                      Value(wave, "boundary_lower") == "axis" && Value(wave, "boundary_upper") == "axis",
                  Value(wave, "boundary_inner") + "/" + Value(wave, "boundary_outer") + "/" + Value(wave, "boundary_lower") + "/" +
                      Value(wave, "boundary_upper"),
                  "inner/outer/lower/upper = exterior/exterior/axis/axis for the full shell");
    checks.Report("manifest.meridian.solver_of_the_deck",
                  other.exit_status == 0 && Value(wave, "solver") == "hlld" && Value(hll, "solver") == "hll" &&
                      Filled(wave, "solver_description") && Filled(hll, "solver_description") &&
                      Value(wave, "solver_description") != Value(hll, "solver_description"),
                  "default deck: solver=" + Value(wave, "solver") + "; deck with solver=hll: solver=" + Value(hll, "solver"),
                  "hlld by default, hll when the deck says so, each with its own description");
    MeridianMeshSpec spec;
    spec.r_min_m = kWaveRmin_m;
    spec.r_max_m = kWaveRmax_m;
    spec.nr = kWaveNr;
    spec.ntheta = kWaveNtheta;  // full shell and uniform spacing are the defaults of the specification
    const Result<MeridianMesh> mesh = MeridianMesh::Create(spec);
    std::string digest = "(no mesh)";
    if (mesh.ok()) {
      Bytes g;
      g.Text("amhd-geometry-digest-1\n");
      g.U64(1);  // spherical
      g.Numbers(mesh.value().r_face_m());
      g.Numbers(mesh.value().theta_face_rad());
      digest = g.Hex();
    }
    checks.Report("manifest.meridian.geometry_digest", mesh.ok() && Value(wave, "geometry_digest") == digest,
                  Value(wave, "geometry_digest").substr(0, 16), digest.substr(0, 16) + " (the documented digest of the deck's faces)");
  }

  // ---- mu0 is printed the same way in both paths ---------------------------------
  {
    const std::map<std::string, std::string> meridian = KeyValues(ReadFile(at.scratch + "/ring/manifest.txt"));
    const std::map<std::string, std::string> planar = KeyValues(ReadFile(at.scratch + "/shock_tube/manifest.txt"));
    const double parsed = std::strtod(Run::kMu0ManifestText, nullptr);
    const double mu0 = kMu0;
    checks.Report("manifest.mu0_same_text_in_both_paths",
                  Value(meridian, "mu0_H_m") == Value(planar, "mu0_H_m") && Value(planar, "mu0_H_m") == "1.25663706212e-6" &&
                      std::memcmp(&parsed, &mu0, sizeof parsed) == 0,
                  "meridian " + Value(meridian, "mu0_H_m") + ", planar " + Value(planar, "mu0_H_m") + ", text converts to " + G17(parsed),
                  "1.25663706212e-6 in both, and that text is kMu0 = " + G17(mu0) + " bit for bit");
  }
}

// ---------------------------------------------------------------------------
// Reading a restart bundle with the archive reader and DecodeRestart
// ---------------------------------------------------------------------------
struct Record {
  bool ok = false;
  std::string error;
  std::vector<std::uint8_t> bytes;  // record.bin
  MeridianRestart restart;          // decoded
  std::string config;               // config.txt
  std::map<std::string, std::string> root;
};

// The closed key set of restart.txt as documented in meridian_output.hpp.
const std::vector<std::string>& DocumentedRootKeys() {
  static const std::vector<std::string> keys = {"schema",        "index_digest",    "config_digest", "executable_sha256",
                                                "record_digest", "geometry_digest", "field_digest",  "time_s",
                                                "generation",    "output_cursor",   "outputs_total", "next_knot_s",
                                                "resumable",     "partition"};
  return keys;
}

Record ReadRecord(const Listed& listed) {
  Record record;
  const Result<Archive::Bundle> bundle =
      Archive::Bundle::Open(listed.directory, "restart.txt", listed.identity, "amhd-restart-1");
  if (!bundle.ok()) {
    record.error = bundle.error().Describe();
    return record;
  }
  const Result<Archive::ArrayPtr> array = bundle.value().ReadArray("record.bin");
  const Result<Archive::TextPtr> config = bundle.value().ReadText("config.txt");
  if (!array.ok() || !config.ok() || array.value()->u8() == nullptr) {
    record.error = "record.bin or config.txt could not be read";
    return record;
  }
  record.bytes = *array.value()->u8();
  record.config = *config.value();
  for (const std::string& key : DocumentedRootKeys()) {
    const Result<std::string> value = bundle.value().root().GetText(key);
    if (!value.ok()) {
      record.error = "root key " + key + ": " + value.error().detail;
      return record;
    }
    record.root[key] = value.value();
  }
  Result<MeridianRestart> decoded = DecodeRestart(record.bytes);
  if (!decoded.ok()) {
    record.error = decoded.error().Describe();
    return record;
  }
  record.restart = std::move(decoded).value();
  record.ok = true;
  return record;
}

// The mesh keys reach the mesh: a sector of the shell with logarithmic radial
// spacing.  The faces recorded by the run are compared with the formulas of
// the deck keys, written out here: r_i = r_min (r_max / r_min)^(i / nr) and
// theta_j = theta_min + (theta_max - theta_min) j / ntheta, with the four end
// faces exactly the numbers of the deck.  The interior faces are compared to
// kFaceTolerance, relative: the mesh may form them with other rounding.
constexpr double kFaceTolerance = 1e-14;
void DeckMeshKeys(Checks& checks, const Setup& at) {
  const double r_min = kWaveRmin_m, r_max = kWaveRmax_m, theta_min = 0.5, theta_max = 2.5;
  const int nr = kWaveNr, ntheta = kWaveNtheta;
  const Deck deck = With(With(With(WaveDeck(), "r_spacing", "log"), "theta_min_rad", "0.5"), "theta_max_rad", "2.5");
  const Outcome outcome = RunDeck(at, "sector_log", Text(deck));
  const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/sector_log/manifest.txt"));
  const Record record = ReadRecord(ListedRestart(at.scratch + "/sector_log", 0));
  double worst = 0.0;
  bool sizes = false, ends = false;
  if (record.ok) {
    const std::vector<double>& r = record.restart.r_face_m;
    const std::vector<double>& th = record.restart.theta_face_rad;
    sizes = r.size() == static_cast<std::size_t>(nr) + 1 && th.size() == static_cast<std::size_t>(ntheta) + 1;
    if (sizes) {
      ends = r.front() == r_min && r.back() == r_max && th.front() == theta_min && th.back() == theta_max;
      for (int i = 0; i <= nr; ++i)
        worst = std::fmax(worst, std::fabs(r[i] / (r_min * std::pow(r_max / r_min, static_cast<double>(i) / nr)) - 1.0));
      for (int j = 0; j <= ntheta; ++j)
        worst = std::fmax(worst, std::fabs(th[j] / (theta_min + (theta_max - theta_min) * j / ntheta) - 1.0));
    }
  }
  checks.Report("deck.mesh_keys.sector_with_log_spacing",
                outcome.exit_status == 0 && outcome.messages.find("notice") == std::string::npos && record.ok && sizes && ends &&
                    worst <= kFaceTolerance &&
                    Value(manifest, "boundary_lower") == "exterior" && Value(manifest, "boundary_upper") == "exterior" &&
                    Value(manifest, "boundary_inner") == "exterior" && Value(manifest, "boundary_outer") == "exterior",
                "exit " + std::to_string(outcome.exit_status) + ", largest relative face difference " + G17(worst) +
                    (ends ? ", end faces exact" : ", END FACES DIFFER") + ", angular boundaries " + Value(manifest, "boundary_lower") +
                    "/" + Value(manifest, "boundary_upper") + " " + record.error,
                "exit 0, faces of the deck's formulas within " + G17(kFaceTolerance) +
                    ", exact end faces, exterior boundaries far from the axis and no notice");
}

// Number of elements whose bits differ (a different length counts as one).
std::size_t Differing(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return 1;
  std::size_t n = 0;
  for (std::size_t i = 0; i < a.size(); ++i) n += std::memcmp(&a[i], &b[i], sizeof(double)) != 0;
  return n;
}

// Arrays of the accepted state, bit for bit.  Returns the names of the arrays
// that differ with their counts ("" when all agree).
std::string StateDifferences(const MeridianSolution& a, const MeridianSolution& b) {
  std::string out;
  const auto add = [&](const char* name, const std::vector<double>& x, const std::vector<double>& y) {
    const std::size_t n = Differing(x, y);
    if (n != 0) out += std::string(" ") + name + ":" + std::to_string(n);
  };
  add("mass", a.mass, b.mass);
  add("pr", a.pr, b.pr);
  add("ptheta", a.ptheta, b.ptheta);
  add("lz", a.lz, b.lz);
  add("etot", a.etot, b.etot);
  for (int q = 0; q < kMeridianMaxTags; ++q) add("tag_mass", a.tag_mass[q], b.tag_mass[q]);
  add("flux_r", a.fluxes.flux_r, b.fluxes.flux_r);
  add("flux_theta", a.fluxes.flux_theta, b.fluxes.flux_theta);
  add("flux_phi", a.fluxes.flux_phi, b.fluxes.flux_phi);
  if (std::memcmp(&a.time_s, &b.time_s, sizeof(double)) != 0) out += " clock";
  if (a.generation != b.generation) out += " generation";
  return out;
}

// Ledger words and counters of two records, bit for bit.
std::string LedgerDifferences(const MeridianRestart& a, const MeridianRestart& b) {
  std::string out;
  if (std::memcmp(&a.boundary, &b.boundary, sizeof a.boundary) != 0) out += " boundary";
  if (std::memcmp(&a.source, &b.source, sizeof a.source) != 0) out += " source";
  if (std::memcmp(&a.equilibrium, &b.equilibrium, sizeof a.equilibrium) != 0) out += " equilibrium";
  if (std::memcmp(&a.initial_total, &b.initial_total, sizeof a.initial_total) != 0) out += " initial_total";
  const MeridianCounters& m = a.counters;
  const MeridianCounters& n = b.counters;
  if (m.steps != n.steps || m.halvings != n.halvings || m.face_solves != n.face_solves ||
      m.face_fallbacks != n.face_fallbacks || m.degenerate_limits != n.degenerate_limits ||
      m.compatible_hll_edges != n.compatible_hll_edges || m.slope_reductions != n.slope_reductions)
    out += " counters";
  if (m.last_rejection != n.last_rejection) out += " last_rejection";
  const double x[] = {m.min_rho, m.min_p, m.min_internal_fraction, m.max_flux_imbalance, m.max_flux_drift, m.last_dt_s};
  const double y[] = {n.min_rho, n.min_p, n.min_internal_fraction, n.max_flux_imbalance, n.max_flux_drift, n.last_dt_s};
  if (std::memcmp(x, y, sizeof x) != 0) out += " extrema";
  return out;
}

// ---------------------------------------------------------------------------
// Family `restart`
// ---------------------------------------------------------------------------
// The numerical method of a deck (keys solver, reconstruction, cfl,
// max_halvings).  The defaults are those of Appendix B1.
struct Method {
  std::string solver = "hlld";
  int order = 2;  // reconstruction=mc; 1 is reconstruction=constant
  double cfl = 0.35;
  int max_halvings = 8;
};

// The mesh keys of a deck.  The defaults are the full shell with uniform
// radial spacing.
struct MeshKeys {
  double r_min_m = 1.0, r_max_m = 2.0;
  double theta_min_rad = 0.0, theta_max_rad = kTestPi;
  int nr = 0, ntheta = 0;
  bool log_spacing = false;
};

// One run, stated twice: as the deck that is given to the program, and as the
// objects that deck means, set up here without the driver.
struct Case {
  std::string name;
  Deck deck;
  Meridian::ProblemPtr problem;  // null when the pack refused the parameters
  MeshKeys mesh;
  double gamma = 0.0;
  Method method;
  bool freeze_fluid = false;    // the flux loop: the fluid is held fixed
  std::vector<double> knots_s;  // output times [s]
};

// The solver of a case: started from the initial data (`from` null) or
// restored from a record.  The boundaries follow the rule of the deck:
// radial boundaries exterior, an angular boundary `axis` exactly when it
// lies on the axis.
Result<MeridianSolver> MakeSolver(const Case& c, const MeridianRestart* from) {
  if (!c.problem) return MakeError(Code::invalid_input, "test", "the pack refused the problem of case " + c.name);
  MeridianMeshSpec spec;
  spec.r_min_m = c.mesh.r_min_m;
  spec.r_max_m = c.mesh.r_max_m;
  spec.theta_min_rad = c.mesh.theta_min_rad;
  spec.theta_max_rad = c.mesh.theta_max_rad;
  spec.nr = c.mesh.nr;
  spec.ntheta = c.mesh.ntheta;
  spec.spacing = c.mesh.log_spacing ? RadialSpacing::logarithmic : RadialSpacing::uniform;
  const Result<MeridianMesh> mesh = MeridianMesh::Create(spec);
  if (!mesh.ok()) return mesh.error();
  const Result<FaceSolverPtr> face = FindFaceSolver(c.method.solver);
  if (!face.ok()) return face.error();
  MeridianOptions o;
  o.face.solver = face.value();
  o.face.gamma = c.gamma;
  o.face.mu0 = kMu0;
  o.order = c.method.order;
  o.cfl = c.method.cfl;
  o.max_halvings = c.method.max_halvings;
  o.inner = o.outer = MeridianBoundary::exterior;
  o.lower = c.mesh.theta_min_rad == 0.0 ? MeridianBoundary::axis : MeridianBoundary::exterior;
  o.upper = c.mesh.theta_max_rad == kTestPi ? MeridianBoundary::axis : MeridianBoundary::exterior;
  o.freeze_fluid = c.freeze_fluid;
  if (from != nullptr) return MeridianSolver::Restore(mesh.value(), c.problem, o, *from);
  return MeridianSolver::Create(mesh.value(), c.problem, o, 0.0);
}

// The solver of a case advanced through its output times.  `ok` means that
// every knot was reached; `refused` that the solver stopped before one, in
// which case `solution` is its last accepted state and `error` the reason.
struct Direct {
  bool ok = false, refused = false;
  std::string error;
  MeridianSolution solution;
};
Direct DirectRun(const Case& c) {
  Direct out;
  Result<MeridianSolver> solver = MakeSolver(c, nullptr);
  if (!solver.ok()) {
    out.error = solver.error().Describe();
    return out;
  }
  for (double t : c.knots_s) {
    const Status advanced = solver.value().AdvanceTo(t);
    if (!advanced.ok()) {
      out.error = advanced.error().Describe();
      out.refused = true;
      out.solution = solver.value().solution();
      return out;
    }
  }
  out.solution = solver.value().solution();
  out.ok = true;
  return out;
}

// ---- the cases -------------------------------------------------------------------
// The named profile of Appendix B2 on a small mesh.  Every constant is typed
// here from the proposal: r0 = 1 m, shell 1 m .. 2 m, rho = 1 kg/m3,
// v_A = 1 m/s, a = 1.5 m/s, gamma = 5/3, overpressure 0.2 around
// (R, z) = (1.4, 0.5) r0 with width 0.04 r0, stop time 0.1 r0 / sqrt(a^2 + v_A^2).
Case RingCase() {
  Case c;
  c.name = "ring";
  c.deck = RingDeck();
  Meridian::MagneticRingParameters p;
  p.background.r0_m = 1.0;
  p.background.rho_kg_m3 = 1.0;
  p.background.alfven_m_s = 1.0;
  p.background.sound_m_s = 1.5;
  p.background.gamma = 5.0 / 3.0;
  p.amplitude = 0.2;
  p.centre_R_r0 = 1.4;
  p.centre_z_r0 = 0.5;
  p.sigma_r0 = 0.04;
  p.r_max_r0 = 2.0;
  const Result<Meridian::ProblemPtr> problem = Meridian::MakeMagneticRing(p);
  if (problem.ok()) c.problem = problem.value();
  c.mesh.nr = kRingNr;
  c.mesh.ntheta = kRingNtheta;
  c.gamma = 5.0 / 3.0;
  c.knots_s = {1.0 * kRingStride_s, 2.0 * kRingStride_s, 0.1 * 1.0 / std::sqrt(1.5 * 1.5 + 1.0 * 1.0)};
  return c;
}
// The ring with another Courant number and retry limit.
Case RingCase(const std::string& name, const char* cfl_text, double cfl, int max_halvings) {
  Case c = RingCase();
  c.name = name;
  c.deck = With(With(c.deck, "cfl", cfl_text), "max_halvings", std::to_string(max_halvings));
  c.method.cfl = cfl;
  c.method.max_halvings = max_halvings;
  return c;
}

// The background of the wave and loop decks.  The Alfven speed is set for
// the wave; the loop and the gas at rest do not read it (the driver passes
// none), and the comparison would show it if they did.
Meridian::AxialBackground WaveBackground() {
  Meridian::AxialBackground b;
  b.rho_kg_m3 = kWaveRho_kg_m3;
  b.sound_m_s = kWaveSound_m_s;
  b.alfven_m_s = kWaveAlfven_m_s;
  b.gamma = kWaveGamma;
  return b;
}
Case WaveCase() {
  Case c;
  c.name = "wave";
  c.deck = WaveDeck();
  Meridian::TorsionalWaveParameters p;
  p.background = WaveBackground();
  p.epsilon = kWaveAmplitude;
  p.r_max_m = kWaveRmax_m;  // the amplitude is stated at the outer radius of the shell
  p.k_rad_m = kWaveNumber_rad_m;
  const Result<Meridian::ProblemPtr> problem = Meridian::MakeTorsionalWave(p);
  if (problem.ok()) c.problem = problem.value();
  c.mesh.r_min_m = kWaveRmin_m;
  c.mesh.r_max_m = kWaveRmax_m;
  c.mesh.nr = kWaveNr;
  c.mesh.ntheta = kWaveNtheta;
  c.gamma = kWaveGamma;
  c.knots_s = {kWaveStride_s, kWaveStop_s};
  return c;
}
// The wave on a sector of the shell with logarithmic radial spacing: both
// angular boundaries are exterior.
Case SectorCase() {
  Case c = WaveCase();
  c.name = "sector";
  c.deck = With(With(With(c.deck, "r_spacing", "log"), "theta_min_rad", "0.5"), "theta_max_rad", "2.5");
  c.mesh.log_spacing = true;
  c.mesh.theta_min_rad = 0.5;
  c.mesh.theta_max_rad = 2.5;
  return c;
}
// The wave with the other face solver, first-order reconstruction, a Courant
// number of 1 and ONE retry.  A planned step at Courant number 1 is rejected
// in the second stage now and then and halved; with one retry the run
// completes, with none it cannot start (case `refused_at_output`).
Case MethodCase() {
  Case c = WaveCase();
  c.name = "method";
  c.deck = With(With(With(With(c.deck, "solver", "hll"), "reconstruction", "constant"), "cfl", "1"), "max_halvings", "1");
  c.method.solver = "hll";
  c.method.order = 1;
  c.method.cfl = 1.0;
  c.method.max_halvings = 1;
  return c;
}
// The weak flux loop (kinematic induction: the fluid is held fixed).
Case LoopCase() {
  Case c = WaveCase();
  c.name = "loop";
  c.deck = LoopDeck();
  Meridian::FluxLoopParameters p;
  p.background = WaveBackground();
  p.amplitude_Wb = kLoopAmplitude_Wb;
  p.R0_m = kLoopAxisDistance_m;
  p.z0_m = kLoopHeight_m;
  p.radius_m = kLoopRadius_m;
  p.exponent = kLoopExponent;
  p.vz_m_s = kLoopSpeed_m_s;
  const Result<Meridian::ProblemPtr> problem = Meridian::MakeFluxLoop(p);
  c.problem = problem.ok() ? problem.value() : nullptr;
  c.freeze_fluid = true;
  return c;
}
// The flux loop that the solver refuses between two outputs (RefusedLoopDeck).
Case RefusedLoopCase() {
  Case c;
  c.name = "refused";
  c.deck = RefusedLoopDeck();
  Meridian::FluxLoopParameters p;  // background: rho 1, a 1.5, gamma 5/3, as the deck states them
  p.background.rho_kg_m3 = 1.0;
  p.background.sound_m_s = 1.5;
  p.background.gamma = 1.6666666666666667;
  p.amplitude_Wb = 1e-3;
  p.R0_m = 0.9;
  p.z0_m = 1.0;
  p.radius_m = 0.3;
  p.exponent = 6;
  p.vz_m_s = 1.0;
  const Result<Meridian::ProblemPtr> problem = Meridian::MakeFluxLoop(p);
  if (problem.ok()) c.problem = problem.value();
  c.mesh.nr = 16;
  c.mesh.ntheta = 32;
  c.gamma = 1.6666666666666667;
  c.freeze_fluid = true;
  c.knots_s = {0.05, 0.1};
  return c;
}

// ---- stop and resume ---------------------------------------------------------------
// Uninterrupted run, run stopped after `stop_after` outputs, resumed run:
// the records of every later output must agree bit for bit.  Returns the
// record of the stopped run at its last output (for further cases).
Record StopAndResume(Checks& checks, const Setup& at, const Case& c, std::uint64_t stop_after) {
  const std::string& name = c.name;
  const Deck& deck = c.deck;
  const std::uint64_t outputs_total = c.knots_s.size();
  const std::string full = name + "_full", half = name + "_stopped", resumed = name + "_resumed";
  const Outcome a = RunDeck(at, full, Text(deck));
  const Outcome b = RunDeck(at, half, Text(deck), {"--max-outputs", std::to_string(stop_after)});
  const std::map<std::string, std::string> stopped = KeyValues(ReadFile(at.scratch + "/" + half + "/manifest.txt"));
  checks.Report("restart." + name + ".stopped_run",
                a.exit_status == 0 && b.exit_status == 0 && Value(stopped, "run_complete") == "false" &&
                    Value(stopped, "outputs_reached") == std::to_string(stop_after) &&
                    Value(stopped, "outputs_total") == std::to_string(outputs_total),
                "exits " + std::to_string(a.exit_status) + ", " + std::to_string(b.exit_status) + "; run_complete=" +
                    Value(stopped, "run_complete") + " outputs_reached=" + Value(stopped, "outputs_reached") + " of " +
                    Value(stopped, "outputs_total"),
                "both exit 0; stopped run incomplete at output " + std::to_string(stop_after) + " of " +
                    std::to_string(outputs_total));

  const Listed from = ListedRestart(at.scratch + "/" + half, stop_after);
  const Outcome r = RunDeck(at, resumed, Text(deck), {"--restart", from.directory, "--restart-identity", from.identity});
  const std::map<std::string, std::string> done = KeyValues(ReadFile(at.scratch + "/" + resumed + "/manifest.txt"));
  checks.Report("restart." + name + ".resumed_run",
                r.exit_status == 0 && Value(done, "run_complete") == "true" &&
                    Value(done, "first_output") == std::to_string(stop_after) && !from.identity.empty() &&
                    Value(done, "resumed_from_identity") == from.identity,
                "exit " + std::to_string(r.exit_status) + " " + r.messages + "; run_complete=" + Value(done, "run_complete") +
                    " first_output=" + Value(done, "first_output"),
                "exit 0, complete, resumed at output " + std::to_string(stop_after));

  for (std::uint64_t k = stop_after + 1; k <= outputs_total; ++k) {
    const Listed la = ListedRestart(at.scratch + "/" + full, k), lb = ListedRestart(at.scratch + "/" + resumed, k);
    const Record ra = ReadRecord(la), rb = ReadRecord(lb);
    const std::string tag = "restart." + name + ".output_" + std::to_string(k);
    if (!ra.ok || !rb.ok) {
      checks.Report(tag + ".readable", false, ra.error + " | " + rb.error, "both records readable");
      continue;
    }
    const std::string state = StateDifferences(ra.restart.solution, rb.restart.solution);
    checks.Report(tag + ".arrays_bitwise", state.empty(), state.empty() ? "0 differing elements; clock and generation equal" : "differ:" + state,
                  "every array, the clock and the generation bit for bit");
    const std::string ledger = LedgerDifferences(ra.restart, rb.restart) +
                               (Differing(ra.restart.edge_abs_Wb, rb.restart.edge_abs_Wb) ? " edge_abs_Wb" : "");
    checks.Report(tag + ".ledger_words_bitwise", ledger.empty(), ledger.empty() ? "all equal" : "differ:" + ledger,
                  "ledger accumulators (3 words each), initial totals, counters and rejection reason equal");
    checks.Report(tag + ".record_bytes", ra.bytes == rb.bytes && la.identity == lb.identity,
                  std::to_string(ra.bytes.size()) + " and " + std::to_string(rb.bytes.size()) + " bytes, identities " +
                      la.identity.substr(0, 12) + " and " + lb.identity.substr(0, 12),
                  "identical record bytes and identical bundle identity");
  }
  // The rows of the later outputs in series.tsv are the same text.
  {
    const auto rows_a = TsvRows(at.scratch + "/" + full + "/series.tsv"), rows_b = TsvRows(at.scratch + "/" + resumed + "/series.tsv");
    bool same = rows_a.size() == outputs_total && rows_b.size() == outputs_total - stop_after;
    for (std::size_t i = 0; same && i < rows_b.size(); ++i) same = rows_a[stop_after + i] == rows_b[i];
    checks.Report("restart." + name + ".series_rows", same,
                  std::to_string(rows_a.size()) + " rows uninterrupted, " + std::to_string(rows_b.size()) + " rows resumed",
                  "the resumed rows equal the uninterrupted rows of the same outputs");
  }
  return ReadRecord(from);
}

// The driver does what the deck says: the last record of the uninterrupted
// run against the solver set up here from the meaning of the deck.
void EqualsDirect(Checks& checks, const Setup& at, const Case& c) {
  const Record last = ReadRecord(ListedRestart(at.scratch + "/" + c.name + "_full", c.knots_s.size()));
  const Direct direct = DirectRun(c);
  const std::string differ = last.ok && direct.ok ? StateDifferences(last.restart.solution, direct.solution) : " (not comparable)";
  checks.Report("restart." + c.name + ".equals_direct_solver", last.ok && direct.ok && differ.empty(),
                last.ok && direct.ok ? (differ.empty() ? "0 differing elements" : "differ:" + differ) : last.error + " " + direct.error,
                "the last record equals MeridianSolver set up here from the numbers of the deck, bit for bit");
}

// series.tsv of the uninterrupted run against the restart records of the
// same outputs.  The record is the independent source: the clock and the
// counters are read from it, and the conservation ledger is evaluated by a
// solver that this file restores from it.  Columns are found by the names in
// the header line, so two columns written in each other's place fail here.
// The table of column names is typed from the documented layout (13 columns
// of clock and counters, then residual and scale of six ledger quantities).
void SeriesAgainstRecords(Checks& checks, const Setup& at, const Case& c) {
  const std::string run = at.scratch + "/" + c.name + "_full";
  std::vector<std::string> header;
  {
    std::istringstream text(ReadFile(run + "/series.tsv"));
    std::string line, cell;
    std::getline(text, line);
    std::istringstream cells(line);
    while (std::getline(cells, cell, '\t')) header.push_back(cell);
  }
  constexpr std::size_t kColumns = 13 + 2 * 6;
  const auto rows = TsvRows(run + "/series.tsv");
  std::string shape, counters_wrong, ledger_wrong;
  if (header.size() != kColumns) shape += " header has " + std::to_string(header.size()) + " columns";
  if (rows.size() != c.knots_s.size()) shape += " " + std::to_string(rows.size()) + " rows";
  std::size_t counters_compared = 0, ledger_compared = 0;
  for (std::size_t k = 1; shape.empty() && k <= rows.size(); ++k) {
    const Record record = ReadRecord(ListedRestart(run, k));
    if (!record.ok || rows[k - 1].size() != header.size()) {
      shape += " output " + std::to_string(k) + ": " + (record.ok ? "row length" : record.error);
      break;
    }
    std::map<std::string, std::string> row;
    for (std::size_t i = 0; i < header.size(); ++i) row[header[i]] = rows[k - 1][i];
    const MeridianCounters& n = record.restart.counters;
    // The clock of the record must be the output time of the deck as well.
    if (record.restart.solution.time_s != c.knots_s[k - 1]) counters_wrong += " (record " + std::to_string(k) + " is not at its output time)";
    const std::vector<std::pair<std::string, std::string>> want = {
        {"t_s", G17(record.restart.solution.time_s)},
        {"accepted_steps", std::to_string(n.steps)},
        {"rejected_attempts", std::to_string(n.halvings)},
        {"solver_fallbacks", std::to_string(n.face_fallbacks)},
        {"degenerate_limits", std::to_string(n.degenerate_limits)},
        {"compatible_hll_edges", std::to_string(n.compatible_hll_edges)},
        {"slope_reductions", std::to_string(n.slope_reductions)},
        {"last_dt_s", G17(n.last_dt_s)},
        {"min_rho_kg_m3", G17(n.min_rho)},
        {"min_p_Pa", G17(n.min_p)},
        {"min_internal_fraction", G17(n.min_internal_fraction)},
        {"max_flux_imbalance", G17(n.max_flux_imbalance)},
        {"max_flux_drift", G17(n.max_flux_drift)}};
    for (const auto& one : want) {
      ++counters_compared;
      if (!Filled(row, one.first) || Value(row, one.first) != one.second)
        counters_wrong += " " + one.first + "[" + std::to_string(k) + "]=" + Value(row, one.first) + " (record: " + one.second + ")";
    }
    const Result<MeridianSolver> restored = MakeSolver(c, &record.restart);
    if (!restored.ok()) {
      ledger_wrong += " (output " + std::to_string(k) + " not restored: " + restored.error().Describe() + ")";
      continue;
    }
    const MeridianLedger ledger = restored.value().Ledger();
    const std::vector<std::pair<std::string, const MeridianLedgerLine*>> lines = {
        {"mass_kg", &ledger.mass},     {"pr_kg_m_s", &ledger.pr}, {"ptheta_kg_m_s", &ledger.ptheta},
        {"lz_kg_m2_s", &ledger.lz},    {"etot_J", &ledger.etot},  {"flux_phi_Wb", &ledger.flux_phi}};
    for (const auto& line : lines)
      for (const auto& part : {std::make_pair(std::string("residual_"), line.second->residual),
                               std::make_pair(std::string("scale_"), line.second->scale)}) {
        ++ledger_compared;
        const std::string column = part.first + line.first;
        if (!Filled(row, column) || Value(row, column) != G17(part.second))
          ledger_wrong += " " + column + "[" + std::to_string(k) + "]=" + Value(row, column) + " (record: " + G17(part.second) + ")";
      }
  }
  checks.Report("restart." + c.name + ".series_clock_and_counters", shape.empty() && counters_wrong.empty() && counters_compared > 0,
                shape + (counters_wrong.empty() ? " " + std::to_string(counters_compared) + " entries equal" : counters_wrong.substr(0, 300)),
                "t_s and the 12 counter columns of every row equal the restart record of the same output");
  checks.Report("restart." + c.name + ".series_ledger", shape.empty() && ledger_wrong.empty() && ledger_compared > 0,
                shape + (ledger_wrong.empty() ? " " + std::to_string(ledger_compared) + " entries equal" : ledger_wrong.substr(0, 300)),
                "residual and scale of the six ledger lines equal the ledger of a solver restored here from the record");
}

// The three together.
Record ResumeCase(Checks& checks, const Setup& at, const Case& c, std::uint64_t stop_after) {
  const Record stopped = StopAndResume(checks, at, c, stop_after);
  EqualsDirect(checks, at, c);
  SeriesAgainstRecords(checks, at, c);
  return stopped;
}

// The entries of the first column of restart.tsv, and whether each occurs once.
struct FirstColumn {
  std::vector<std::string> keys;
  bool unique = true;
};
FirstColumn RestartKeys(const std::string& run_directory) {
  FirstColumn out;
  for (const auto& row : TsvRows(run_directory + "/restart.tsv")) {
    const std::string key = row.empty() ? std::string() : row[0];
    for (const std::string& seen : out.keys) out.unique = out.unique && seen != key;
    out.keys.push_back(key);
  }
  return out;
}
std::string Joined(const std::vector<std::string>& words) {
  std::string text;
  for (const std::string& word : words) text += (text.empty() ? "" : ",") + word;
  return text;
}

void RestartFamily(Checks& checks, const Setup& at) {
  // ---- stop at an output and resume; the solver without the driver; series.tsv ----
  const Case ring = RingCase();
  ResumeCase(checks, at, ring, 1);
  ResumeCase(checks, at, WaveCase(), 1);
  ResumeCase(checks, at, SectorCase(), 1);
  ResumeCase(checks, at, LoopCase(), 1);
  {
    // The other face solver, first order, Courant number 1, one retry.
    const Case method = MethodCase();
    ResumeCase(checks, at, method, 1);
    const Record last = ReadRecord(ListedRestart(at.scratch + "/method_full", 2));
    checks.Report("restart.method.a_step_used_its_one_retry", last.ok && last.restart.counters.halvings >= 1,
                  last.ok ? std::to_string(last.restart.counters.halvings) + " rejected attempts in " +
                                std::to_string(last.restart.counters.steps) + " steps"
                          : last.error,
                  "at least one rejected attempt, so that max_halvings=1 was needed");
  }

  // ---- a chain of restarts, and a restart from the initial state -------------------
  {
    const Listed first = ListedRestart(at.scratch + "/ring_stopped", 1);
    const Outcome a = RunDeck(at, "ring_chain_a", Text(RingDeck()),
                              {"--restart", first.directory, "--restart-identity", first.identity, "--max-outputs", "1"});
    const Listed second = ListedRestart(at.scratch + "/ring_chain_a", 2);
    const Outcome b = RunDeck(at, "ring_chain_b", Text(RingDeck()), {"--restart", second.directory, "--restart-identity", second.identity});
    const Listed start = ListedRestart(at.scratch + "/ring_full", 0);
    const Outcome c = RunDeck(at, "ring_from_start", Text(RingDeck()), {"--restart", start.directory, "--restart-identity", start.identity});
    const Listed full = ListedRestart(at.scratch + "/ring_full", 3);
    const Record want = ReadRecord(full);
    const Listed chained = ListedRestart(at.scratch + "/ring_chain_b", 3), restarted = ListedRestart(at.scratch + "/ring_from_start", 3);
    const Record got_chain = ReadRecord(chained), got_start = ReadRecord(restarted);
    checks.Report("restart.ring.two_restarts_in_a_row",
                  a.exit_status == 0 && b.exit_status == 0 && want.ok && got_chain.ok && want.bytes == got_chain.bytes &&
                      chained.identity == full.identity,
                  "exits " + std::to_string(a.exit_status) + ", " + std::to_string(b.exit_status) + "; last identity " +
                      chained.identity.substr(0, 12) + ", uninterrupted " + full.identity.substr(0, 12),
                  "stopped at outputs 1 and 2, the last record is the uninterrupted one bit for bit");
    checks.Report("restart.ring.from_the_initial_state",
                  c.exit_status == 0 && want.ok && got_start.ok && want.bytes == got_start.bytes && restarted.identity == full.identity,
                  "exit " + std::to_string(c.exit_status) + "; last identity " + restarted.identity.substr(0, 12) + ", uninterrupted " +
                      full.identity.substr(0, 12),
                  "resumed from output 0, the last record is the uninterrupted one bit for bit");
  }

  // ---- control: the comparison can fail ------------------------------------------
  // Another Courant number gives another trajectory; the same comparison
  // must find it.
  {
    const Outcome other = RunDeck(at, "ring_other_cfl", Text(With(RingDeck(), "cfl", "0.3")));
    const Record a = ReadRecord(ListedRestart(at.scratch + "/ring_full", 3));
    const Record b = ReadRecord(ListedRestart(at.scratch + "/ring_other_cfl", 3));
    const std::string differ = a.ok && b.ok ? StateDifferences(a.restart.solution, b.restart.solution) : "";
    checks.Report("restart.control.comparison_detects_another_run", other.exit_status == 0 && a.ok && b.ok && !differ.empty(),
                  differ.empty() ? "no difference found" : "differ:" + differ, "arrays of a run with cfl 0.3 differ");
  }

  // ---- restart after rejected candidates ---------------------------------------
  // With second-order reconstruction a stage is admissible up to a cellwise
  // Courant number 1/2; a planned 0.8 is rejected and halved through the
  // production path.  The record taken after such steps keeps the count and
  // the reason of the rejections, and the resumed run repeats them.
  {
    const Record stopped = ResumeCase(checks, at, RingCase("rejected", "0.8", 0.8, 8), 1);
    checks.Report("restart.rejected.record_follows_a_rejection",
                  stopped.ok && stopped.restart.counters.halvings >= 1 && !stopped.restart.counters.last_rejection.empty(),
                  stopped.ok ? std::to_string(stopped.restart.counters.halvings) + " rejected attempts before the record; reason: " +
                                   stopped.restart.counters.last_rejection
                             : stopped.error,
                  "at least one rejected attempt with its reason in the record resumed from");
  }

  // ---- a changed deck is refused -------------------------------------------------
  // The record every case below tries to resume from: the wave stopped after
  // its first output (shown above to resume with the unchanged deck).
  const Deck wave = WaveDeck();
  const Listed from = ListedRestart(at.scratch + "/wave_stopped", 1);
  const std::vector<std::string> resume = {"--restart", from.directory, "--restart-identity", from.identity};
  const auto refused = [&](const std::string& name, const Deck& deck, const std::string& key) {
    const Outcome outcome = RunDeck(at, name, Text(deck), resume);
    const bool no_output = !fs::exists(at.scratch + "/" + name);
    checks.Report("restart.changed_deck." + name,
                  outcome.exit_status == 2 && no_output && outcome.messages.find("'" + key + "'") != std::string::npos,
                  "exit " + std::to_string(outcome.exit_status) + (no_output ? ", no output directory, " : ", OUTPUT WRITTEN, ") +
                      outcome.messages.substr(0, outcome.messages.find('\n')),
                  "exit 2, message names '" + key + "', no output directory");
  };
  refused("mesh", With(wave, "nr", "18"), "nr");
  refused("mesh_spacing", With(wave, "r_spacing", "log"), "r_spacing");
  refused("physical_parameter", With(wave, "wave_amplitude", "3e-4"), "wave_amplitude");
  refused("density", With(wave, "rho_kg_m3", "1.5"), "rho_kg_m3");
  refused("solver", With(wave, "solver", "hll"), "solver");
  refused("order", With(wave, "reconstruction", "constant"), "reconstruction");
  refused("stop_time", With(wave, "stop_s", "0.2"), "stop_s");

  // ---- faults ------------------------------------------------------------------
  const auto faulty = [&](const std::string& name, const std::string& file, int how, const std::string& word) {
    const std::string copy = at.scratch + "/" + name + "_bundle";
    fs::copy(from.directory, copy, fs::copy_options::recursive);
    std::string bytes = ReadFile(copy + "/" + file);
    const std::size_t before = bytes.size();
    if (before == 0) {
      checks.Report("restart.fault." + name, false, "the file " + file + " of the bundle is missing or empty", "a file to damage");
      return;
    }
    if (how == 0) bytes[bytes.size() / 2] = static_cast<char>(bytes[bytes.size() / 2] ^ 0x01);  // one flipped bit
    if (how == 1) bytes.pop_back();                                                            // one byte short
    WriteFile(copy + "/" + file, bytes);
    const Outcome outcome = RunDeck(at, name, Text(wave), {"--restart", copy, "--restart-identity", from.identity});
    const bool no_output = !fs::exists(at.scratch + "/" + name);
    checks.Report("restart.fault." + name,
                  outcome.exit_status == 2 && no_output && outcome.messages.find(word) != std::string::npos,
                  "exit " + std::to_string(outcome.exit_status) + (no_output ? ", no output directory, " : ", OUTPUT WRITTEN, ") +
                      outcome.messages.substr(0, 200),
                  "exit 2, message names '" + word + "', no output directory");
  };
  faulty("record_one_bit_flipped", "record.bin", 0, "record.bin");
  faulty("record_truncated", "record.bin", 1, "record.bin");
  faulty("config_one_bit_flipped", "config.txt", 0, "config.txt");
  faulty("root_one_bit_flipped", "restart.txt", 0, "the seal");
  {
    const std::string wrong(64, '0');
    const Outcome outcome = RunDeck(at, "wrong_identity", Text(wave), {"--restart", from.directory, "--restart-identity", wrong});
    checks.Report("restart.fault.wrong_identity",
                  outcome.exit_status == 2 && !fs::exists(at.scratch + "/wrong_identity") &&
                      outcome.messages.find("not the expected digest") != std::string::npos,
                  "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages.substr(0, 160),
                  "exit 2, the reader names the identity that is not the expected digest, no output directory");
  }
  // A bundle that does not exist is a file-system failure.
  {
    const Outcome outcome = RunDeck(at, "missing_bundle", Text(wave),
                                    {"--restart", at.scratch + "/no_such_bundle", "--restart-identity", from.identity});
    checks.Report("restart.fault.missing_bundle", outcome.exit_status == 3 && !fs::exists(at.scratch + "/missing_bundle"),
                  "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages.substr(0, 160), "exit 3, no output directory");
  }
  // A complete run has nothing to resume.
  {
    const Listed last = ListedRestart(at.scratch + "/wave_full", 2);
    const Outcome outcome = RunDeck(at, "nothing_left", Text(wave), {"--restart", last.directory, "--restart-identity", last.identity});
    checks.Report("restart.refused.complete_run",
                  outcome.exit_status == 2 && !fs::exists(at.scratch + "/nothing_left") &&
                      outcome.messages.find("nothing is left to compute") != std::string::npos,
                  "exit " + std::to_string(outcome.exit_status) + " " + outcome.messages.substr(0, outcome.messages.find('\n')),
                  "exit 2 'nothing is left to compute', no output directory");
  }
  // Another executable (the same program with one byte appended: it runs
  // the same code but is not the same file) may not continue the run.
  {
    const std::string other = at.scratch + "/amhd-run-other";
    WriteFile(other, ReadFile(at.amhd_run) + std::string(1, '\0'));
    ::chmod(other.c_str(), 0755);
    const std::string input = at.scratch + "/other_executable.in";
    WriteFile(input, Text(wave));
    const Outcome fresh = RunProgram(other, {"--input", input, "--output", at.scratch + "/other_executable_fresh"},
                                     at.scratch + "/other_executable_fresh.log");
    const Outcome outcome =
        RunProgram(other, {"--input", input, "--output", at.scratch + "/other_executable", "--restart", from.directory,
                           "--restart-identity", from.identity},
                   at.scratch + "/other_executable.log");
    checks.Report("restart.refused.another_executable",
                  fresh.exit_status == 0 && outcome.exit_status == 2 && !fs::exists(at.scratch + "/other_executable") &&
                      outcome.messages.find("another executable") != std::string::npos,
                  "fresh run exit " + std::to_string(fresh.exit_status) + ", resume exit " + std::to_string(outcome.exit_status) +
                      " " + outcome.messages.substr(0, 120),
                  "the copy runs a fresh deck (exit 0) and is refused the restart (exit 2)");
  }

  // ---- an output directory at or below the restart bundle is refused -------------
  // A directory created inside a sealed bundle makes the bundle unreadable
  // (its tree is no longer its inventory).  The path is compared in canonical
  // form: the second spelling leaves the bundle and enters it again.
  {
    const std::string leaf = fs::path(from.directory).filename().string();
    const std::vector<std::pair<std::string, std::string>> spellings = {
        {"directly_inside", from.directory + "/newrun"},
        {"through_dot_dot", from.directory + "/../" + leaf + "/deeper/newrun"}};
    for (const auto& one : spellings) {
      const Outcome outcome = RunDeckInto(at, "inside_bundle_" + one.first, Text(wave), one.second, resume);
      const Record intact = ReadRecord(from);
      checks.Report("restart.output_inside_bundle_refused." + one.first,
                    outcome.exit_status == 2 && outcome.messages.find("at or below the restart bundle") != std::string::npos &&
                        !fs::exists(from.directory + "/newrun") && !fs::exists(from.directory + "/deeper") && intact.ok,
                    "exit " + std::to_string(outcome.exit_status) + ", bundle " + (intact.ok ? "still readable" : "DAMAGED: " + intact.error) +
                        ", " + outcome.messages.substr(0, 60),
                    "exit 2, nothing created, the bundle still opens with its identity");
    }
  }

  // ---- a refused run keeps its last accepted state and the reason ---------------
  // C5: "Preserve the rejected candidate's reason without advancing time."
  // The refusal comes BETWEEN two outputs here.
  {
    const Case loop = RefusedLoopCase();
    const Outcome outcome = RunDeck(at, "refused", Text(loop.deck));
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/refused/manifest.txt"));
    const std::size_t rows = TsvRows(at.scratch + "/refused/series.tsv").size();
    checks.Report("restart.refused_run.reported",
                  outcome.exit_status == 1 && Value(manifest, "exit_status") == "1" && Value(manifest, "run_complete") == "false" &&
                      Value(manifest, "outputs_reached") == "0" && Filled(manifest, "failure") && rows == 1 &&
                      Value(manifest, "refused_state_directory") == "restart/refused",
                  "exit " + std::to_string(outcome.exit_status) + ", outputs_reached=" + Value(manifest, "outputs_reached") + ", " +
                      std::to_string(rows) + " series row(s), failure: " + Value(manifest, "failure").substr(0, 100),
                  "exit 1 before the first output, with the reason, one series row and the bundle restart/refused");
    const Listed listed = {at.scratch + "/refused/restart/refused", Value(manifest, "refused_state_identity")};
    const Record record = ReadRecord(listed);
    // The solver without the driver: the same loop, the fluid held fixed.
    const Direct direct = DirectRun(loop);
    const std::string differ = record.ok && direct.refused ? StateDifferences(record.restart.solution, direct.solution) : " (not comparable)";
    checks.Report("restart.refused_run.last_accepted_state",
                  record.ok && direct.refused && differ.empty() && record.restart.solution.generation > 0 &&
                      record.restart.solution.time_s > 0.0 && record.restart.solution.time_s < loop.knots_s[0] &&
                      !record.restart.counters.last_rejection.empty() && Value(record.root, "output_cursor") == "0" &&
                      Value(record.root, "resumable") == "false",
                  record.ok ? "generation " + std::to_string(record.restart.solution.generation) + " at " +
                                  G17(record.restart.solution.time_s) + " s, " + (differ.empty() ? "0 differing elements" : "differ:" + differ) +
                                  ", resumable=" + Value(record.root, "resumable") + ", reason: " +
                                  record.restart.counters.last_rejection.substr(0, 90)
                            : record.error,
                  "the record is the state where the directly driven solver is refused too, bit for bit, before the first output, "
                  "with the reason of the rejected candidate, marked resumable=false");
    const Outcome resumed = RunDeck(at, "refused_resumed", Text(loop.deck),
                                    {"--restart", listed.directory, "--restart-identity", listed.identity});
    checks.Report("restart.refused_run.not_resumable",
                  resumed.exit_status == 2 && !fs::exists(at.scratch + "/refused_resumed") &&
                      resumed.messages.find("marked not resumable") != std::string::npos,
                  "exit " + std::to_string(resumed.exit_status) + " " + resumed.messages.substr(0, 200),
                  "exit 2, the record is marked not resumable, no output directory");
  }

  // ---- a run that is refused ON an output time ----------------------------------
  // The ring with a Courant number of 1 and NO retry: the first planned step
  // is rejected in its second stage (second order admits 1/2), nothing can be
  // retried, and the run is refused at t = 0, the time of "output 0".  The
  // record of the refusal has the clock, the generation and the cursor of the
  // resumable record of the initial state; only the mark tells them apart,
  // and a resume from it must be refused.  (The same deck with the default
  // eight retries is the case `rejected` above, which completes.)
  {
    const Case c = RingCase("refused_at_output", "1", 1.0, 0);
    const std::string run = at.scratch + "/refused_at_output";
    const Outcome outcome = RunDeck(at, c.name, Text(c.deck));
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(run + "/manifest.txt"));
    const Listed refused_bundle = {run + "/restart/refused", Value(manifest, "refused_state_identity")};
    const Record record = ReadRecord(refused_bundle);
    const Record initial = ReadRecord(ListedRestart(run, 0));
    const Direct direct = DirectRun(c);
    const std::string differ = record.ok && direct.refused ? StateDifferences(record.restart.solution, direct.solution) : " (not comparable)";
    checks.Report("restart.refused_at_output.record",
                  outcome.exit_status == 1 && Value(manifest, "outputs_reached") == "0" && record.ok && direct.refused && differ.empty() &&
                      record.restart.solution.generation == 0 && record.restart.solution.time_s == 0.0 &&
                      record.restart.counters.halvings == 1 && !record.restart.counters.last_rejection.empty() &&
                      Value(record.root, "resumable") == "false",
                  record.ok ? "exit " + std::to_string(outcome.exit_status) + ", generation " +
                                  std::to_string(record.restart.solution.generation) + " at " + G17(record.restart.solution.time_s) +
                                  " s, " + std::to_string(record.restart.counters.halvings) + " rejected attempt(s), resumable=" +
                                  Value(record.root, "resumable") + (differ.empty() ? ", 0 differing elements" : ", differ:" + differ)
                            : "exit " + std::to_string(outcome.exit_status) + " " + record.error,
                  "exit 1 at t = 0 after one rejected attempt, the state of the directly driven solver (refused too), "
                  "marked resumable=false");
    checks.Report("restart.refused_at_output.same_clock_as_the_resumable_record",
                  record.ok && initial.ok && StateDifferences(record.restart.solution, initial.restart.solution).empty() &&
                      Value(initial.root, "resumable") == "true" && Value(initial.root, "output_cursor") == Value(record.root, "output_cursor") &&
                      Value(initial.root, "next_knot_s") == Value(record.root, "next_knot_s") &&
                      Value(initial.root, "time_s") == Value(record.root, "time_s"),
                  record.ok && initial.ok ? "restart/00000: resumable=" + Value(initial.root, "resumable") + ", time_s=" +
                                                Value(initial.root, "time_s") + "; restart/refused: resumable=" +
                                                Value(record.root, "resumable") + ", time_s=" + Value(record.root, "time_s")
                                          : record.error + " " + initial.error,
                  "same state, clock, cursor and next knot; they differ in `resumable` (true for 00000, false for refused)");
    const FirstColumn keys = RestartKeys(run);
    checks.Report("restart.refused_at_output.restart_tsv_keys_unique",
                  keys.unique && keys.keys == std::vector<std::string>{"0", "refused"},
                  "first column: " + Joined(keys.keys), "0,refused (each once)");
    const Outcome resumed = RunDeck(at, "refused_at_output_resumed", Text(c.deck),
                                    {"--restart", refused_bundle.directory, "--restart-identity", refused_bundle.identity});
    checks.Report("restart.refused_at_output.not_resumable",
                  resumed.exit_status == 2 && !fs::exists(at.scratch + "/refused_at_output_resumed") &&
                      resumed.messages.find("marked not resumable") != std::string::npos,
                  "exit " + std::to_string(resumed.exit_status) + " " + resumed.messages.substr(0, 200),
                  "exit 2, the record is marked not resumable, no output directory");
    // The first column is unique in an ordinary run as well.
    const FirstColumn ordinary = RestartKeys(at.scratch + "/ring_full");
    checks.Report("restart.ring.restart_tsv_keys_unique", ordinary.unique && ordinary.keys == std::vector<std::string>{"0", "1", "2", "3"},
                  "first column: " + Joined(ordinary.keys), "0,1,2,3 (each once)");
  }
}

// ---------------------------------------------------------------------------
// Family `payload`: the format of amhd-restart-1 as documented
// ---------------------------------------------------------------------------
// Writes a bundle `amhd-restart-1` with the archive's writer from the given
// parts; returns its identity ("" and the error on failure).
std::string WriteBundle(const std::string& directory, const std::vector<std::uint8_t>& record, const std::string& config,
                        const std::map<std::string, std::string>& root, std::string* error) {
  Result<Archive::BundleWriter> writer = Archive::BundleWriter::Create(directory, "amhd-restart-1", "restart.txt");
  if (!writer.ok()) {
    *error = writer.error().Describe();
    return std::string();
  }
  Archive::Metadata fields;
  Status s = writer.value().AddText("config.txt", Archive::Kind::config, config);
  if (s.ok())
    s = writer.value().AddArray("record.bin", Archive::ArrayRef::U8("record.bin", {static_cast<std::uint64_t>(record.size())}, "1", record));
  for (const auto& entry : root)
    if (s.ok() && entry.first != "schema" && entry.first != "index_digest") s = fields.Set(entry.first, entry.second);
  if (!s.ok()) {
    *error = s.error().Describe();
    return std::string();
  }
  const Result<std::string> identity = writer.value().Publish(fields);
  if (!identity.ok()) {
    *error = identity.error().Describe();
    return std::string();
  }
  return identity.value();
}

void PayloadFamily(Checks& checks, const Setup& at) {
  // A real record to work with: the wave run stopped after its first output.
  const Outcome run = RunDeck(at, "wave", Text(WaveDeck()), {"--max-outputs", "1"});
  const Listed listed = ListedRestart(at.scratch + "/wave", 1);
  const Record original = ReadRecord(listed);
  checks.Report("payload.source_record", run.exit_status == 0 && original.ok,
                "exit " + std::to_string(run.exit_status) + " " + original.error, "a stopped run with a readable record");
  if (!original.ok) return;

  // ---- the glue reader agrees with the archive reader and the decoder ----------
  const Result<RestartPayload> read = ReadRestartPayload(listed.directory, listed.identity);
  {
    const bool ok = read.ok() && read.value().identity == listed.identity && read.value().resolved_config == original.config &&
                    StateDifferences(read.value().record.solution, original.restart.solution).empty() &&
                    read.value().cursor.output_cursor == 1 && read.value().cursor.outputs_total == 2 &&
                    read.value().cursor.has_next_knot && read.value().cursor.next_knot_s == kWaveStop_s &&
                    read.value().record.solution.time_s == kWaveStride_s && read.value().cursor.resumable &&
                    Value(original.root, "resumable") == "true" && Value(original.root, "partition") == "serial-one-process";
    checks.Report("payload.read_back", ok,
                  read.ok() ? "cursor " + std::to_string(read.value().cursor.output_cursor) + " of " +
                                  std::to_string(read.value().cursor.outputs_total) + ", clock " +
                                  G17(read.value().record.solution.time_s) + " s, next knot " + G17(read.value().cursor.next_knot_s) + " s"
                            : read.error().Describe(),
                  "output 1 of 2 at 0.05 s, next knot 0.1 s, resumable, partition serial-one-process, same arrays and deck "
                  "as the archive reader returns");
  }
  if (!read.ok()) return;

  // ---- the documented digests ----------------------------------------------------
  {
    const MeridianRestart& r = original.restart;
    Bytes g;
    g.Text("amhd-geometry-digest-1\n");
    g.U64(1);  // spherical
    g.Numbers(r.r_face_m);
    g.Numbers(r.theta_face_rad);
    Bytes f;
    f.Text("amhd-field-digest-1\n");
    f.U64(r.solution.generation);
    f.Number(r.solution.time_s);
    f.Numbers(r.solution.mass);
    f.Numbers(r.solution.pr);
    f.Numbers(r.solution.ptheta);
    f.Numbers(r.solution.lz);
    f.Numbers(r.solution.etot);
    for (int q = 0; q < kMeridianMaxTags; ++q) f.Numbers(r.solution.tag_mass[q]);
    f.Numbers(r.solution.fluxes.flux_r);
    f.Numbers(r.solution.fluxes.flux_theta);
    f.Numbers(r.solution.fluxes.flux_phi);
    const std::string geometry = g.Hex(), field = f.Hex();
    // The faces of the deck's mesh, built here from the numbers of the deck.
    MeridianMeshSpec spec;
    spec.r_min_m = kWaveRmin_m;
    spec.r_max_m = kWaveRmax_m;
    spec.nr = kWaveNr;
    spec.ntheta = kWaveNtheta;
    const Result<MeridianMesh> mesh = MeridianMesh::Create(spec);
    const bool faces = mesh.ok() && Differing(mesh.value().r_face_m(), r.r_face_m) == 0 &&
                       Differing(mesh.value().theta_face_rad(), r.theta_face_rad) == 0;
    checks.Report("payload.digests_as_documented",
                  faces && geometry == Value(original.root, "geometry_digest") && field == Value(original.root, "field_digest") &&
                      Sha256Hex(original.config) == Value(original.root, "config_digest") &&
                      RestartDigestHex(original.bytes) == Value(original.root, "record_digest"),
                  "geometry " + geometry.substr(0, 12) + " / " + Value(original.root, "geometry_digest").substr(0, 12) + ", field " +
                      field.substr(0, 12) + " / " + Value(original.root, "field_digest").substr(0, 12),
                  "the four digests of restart.txt equal the ones recomputed from the documented byte strings");
  }

  // ---- bundles written here: one accepted, the others refused -------------------
  std::string error;
  int serial = 0;
  // A refused variant must be refused with the class `refusal` (corrupt
  // unless the case says otherwise) and name `word`.
  const auto variant = [&](const std::string& name, const std::vector<std::uint8_t>& record, const std::string& config,
                           const std::map<std::string, std::string>& root, bool accepted, const std::string& word,
                           Code refusal = Code::corrupt) {
    const std::string directory = at.scratch + "/variant_" + std::to_string(++serial);
    const std::string identity = WriteBundle(directory, record, config, root, &error);
    if (identity.empty()) {
      checks.Report("payload." + name, false, "the bundle could not be written: " + error, "a sealed bundle");
      return;
    }
    const Result<RestartPayload> got = ReadRestartPayload(directory, identity);
    const bool ok = accepted ? got.ok()
                             : (!got.ok() && got.error().code == refusal && got.error().detail.find(word) != std::string::npos);
    checks.Report("payload." + name, ok, got.ok() ? "accepted" : got.error().Describe(),
                  accepted ? "accepted" : std::string("refused as ") + CodeName(refusal) + ", naming '" + word + "'");
  };
  const std::string other_digest = Sha256Hex(std::string("another digest"));
  variant("rewritten_bundle_accepted", original.bytes, original.config, original.root, true, "");
  {
    // The same parts give the same root bytes, hence the same identity.
    const std::string identity = WriteBundle(at.scratch + "/same_parts", original.bytes, original.config, original.root, &error);
    checks.Report("payload.same_parts_same_identity", identity == listed.identity, identity, listed.identity);
  }
  {
    // One bit of the record flipped before the bundle is sealed: the bundle
    // hashes are consistent, the record's own digest is not.
    std::vector<std::uint8_t> damaged = original.bytes;
    damaged[damaged.size() / 2] ^= 0x01u;
    variant("record_damaged_before_sealing", damaged, original.config, original.root, false, "record.bin");
  }
  {
    std::vector<std::uint8_t> shorter = original.bytes;
    shorter.pop_back();
    variant("record_truncated_before_sealing", shorter, original.config, original.root, false, "record.bin");
  }
  const auto with = [&](const std::string& key, const std::string& value) {
    std::map<std::string, std::string> root = original.root;
    root[key] = value;
    return root;
  };
  variant("wrong_field_digest", original.bytes, original.config, with("field_digest", other_digest), false, "field_digest");
  variant("wrong_geometry_digest", original.bytes, original.config, with("geometry_digest", other_digest), false, "geometry_digest");
  variant("wrong_record_digest", original.bytes, original.config, with("record_digest", other_digest), false, "record_digest");
  variant("wrong_config_digest", original.bytes, original.config + "extra=1\n", original.root, false, "config_digest");
  variant("wrong_clock", original.bytes, original.config, with("time_s", G17(0.06)), false, "time_s");
  variant("wrong_generation", original.bytes, original.config, with("generation", "1"), false, "generation");
  variant("cursor_beyond_total", original.bytes, original.config, with("output_cursor", "3"), false, "output_cursor");
  variant("knot_not_later", original.bytes, original.config, with("next_knot_s", G17(kWaveStride_s)), false, "next knot");
  variant("knot_missing_before_the_end", original.bytes, original.config, with("next_knot_s", "none"), false, "next knot");
  variant("unknown_root_key", original.bytes, original.config, with("note", "1"), false, "note");
  {
    // The key set is closed in both directions: a missing key is refused too.
    std::map<std::string, std::string> root = original.root;
    root.erase("resumable");
    variant("missing_root_key", original.bytes, original.config, root, false, "resumable");
  }
  variant("resumable_neither_true_nor_false", original.bytes, original.config, with("resumable", "yes"), false, "resumable");
  // A record marked not resumable is a well-formed payload: it is read (and
  // refused later, when a run asks to continue from it).
  variant("not_resumable_record_is_readable", original.bytes, original.config, with("resumable", "false"), true, "");
  // The record of a partitioned run cannot be read by this stage.
  variant("partition_of_another_kind", original.bytes, original.config, with("partition", "mpi-4-ranks"), false, "partition",
          Code::unsupported);

  // ---- belonging to a run -------------------------------------------------------
  RestartExpectation same;
  same.executable_sha256 = read.value().executable_sha256;
  same.resolved_config = read.value().resolved_config;
  same.spherical = true;
  same.r_face_m = read.value().record.r_face_m;
  same.theta_face_rad = read.value().record.theta_face_rad;
  same.start_s = 0.0;
  same.output_times_s = {kWaveStride_s, kWaveStop_s};
  const auto belongs_to = [&](const std::string& name, const RestartPayload& payload, const RestartExpectation& expected,
                              bool accepted, const std::string& word, Code refusal) {
    const Status s = CheckRestartPayload(payload, expected);
    const bool ok = accepted ? s.ok() : (!s.ok() && s.error().code == refusal && s.error().detail.find(word) != std::string::npos);
    checks.Report("payload.belongs." + name, ok, s.ok() ? "accepted" : s.error().Describe(),
                  accepted ? "accepted" : std::string(CodeName(refusal)) + " naming '" + word + "'");
  };
  const auto belongs = [&](const std::string& name, const RestartExpectation& expected, bool accepted, const std::string& word) {
    belongs_to(name, read.value(), expected, accepted, word, Code::generation_conflict);
  };
  belongs("same_run", same, true, "");
  {
    // The same payload, of the same run, on the schedule, marked as evidence
    // only: nothing but the mark stands between it and a resume.
    RestartPayload marked = read.value();
    marked.cursor.resumable = false;
    belongs_to("record_marked_not_resumable", marked, same, false, "not resumable", Code::unsupported);
  }
  {
    RestartExpectation e = same;
    e.executable_sha256 = other_digest;
    belongs("another_executable", e, false, "another executable");
  }
  {
    RestartExpectation e = same;
    const std::size_t at_key = e.resolved_config.find("cfl=");
    e.resolved_config.insert(at_key + 4, "1");  // cfl=0.35 -> cfl=10.35: one changed value
    belongs("changed_deck_value", e, false, "'cfl'");
  }
  {
    RestartExpectation e = same;
    e.r_face_m[3] = std::nextafter(e.r_face_m[3], 2.0);  // one face moved by one unit in the last place
    belongs("one_face_moved_by_one_ulp", e, false, "face coordinates");
  }
  {
    RestartExpectation e = same;
    e.output_times_s = {kWaveStride_s, 0.075, kWaveStop_s};
    belongs("another_number_of_outputs", e, false, "outputs");
  }
  {
    RestartExpectation e = same;
    e.output_times_s = {0.04, kWaveStop_s};
    belongs("record_not_on_the_schedule", e, false, "clock of the record");
  }
  {
    RestartExpectation e = same;
    e.output_times_s = {kWaveStride_s, 0.2};
    belongs("another_next_knot", e, false, "next knot");
  }

  // ---- writing is refused when the cursor contradicts itself or the target exists
  {
    RestartCursor cursor = read.value().cursor;
    const Result<std::string> exists =
        WriteRestartPayload(listed.directory, read.value().record, original.config, read.value().executable_sha256, cursor);
    cursor.has_next_knot = false;  // but output 1 of 2 has a next knot
    const Result<std::string> inconsistent = WriteRestartPayload(at.scratch + "/inconsistent_cursor", read.value().record,
                                                                 original.config, read.value().executable_sha256, cursor);
    checks.Report("payload.write_refusals",
                  !exists.ok() && !inconsistent.ok() && inconsistent.error().code == Code::invalid_input &&
                      !fs::exists(at.scratch + "/inconsistent_cursor") && ReadRecord(listed).ok,
                  std::string(exists.ok() ? "existing target ACCEPTED" : "existing target refused") + "; " +
                      (inconsistent.ok() ? "inconsistent cursor ACCEPTED" : inconsistent.error().Describe()),
                  "both refused, nothing written, the existing bundle intact");
  }
}

// ---------------------------------------------------------------------------
// Family `examples`
// ---------------------------------------------------------------------------
void ExamplesFamily(Checks& checks, const Setup& at) {
  // The deck that Appendix B2 distributes "with exactly the following
  // choices": the six lines, typed here from the proposal.
  {
    const std::string b2 = "schema=amhd-run-1\nproblem=magnetic-ring-1\ngeometry=spherical-axisymmetric\n"
                           "frame=controlled-inertial\nnr=256\nntheta=512\n";
    const std::string file = ReadFile(at.examples + "/magnetic-ring-1.in");
    checks.Report("examples.magnetic-ring-1.is_the_deck_of_appendix_b2", file == b2,
                  std::to_string(file.size()) + " bytes" + (file == b2 ? ", identical" : ", DIFFERENT"),
                  std::to_string(b2.size()) + " bytes: the six lines of Appendix B2");
  }
  // magnetic-ring-1 is that deck on its 256 x 512 mesh ("initial and final
  // output only"): about half a minute on one core.  The other two are small.
  for (const char* name : {"magnetic-ring-1", "meridian-magnetic-ring", "meridian-torsional-wave"}) {
    const std::string deck = ReadFile(at.examples + "/" + name + ".in");
    const Outcome outcome = RunDeck(at, name, deck);
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(at.scratch + "/" + name + "/manifest.txt"));
    const std::size_t rows = TsvRows(at.scratch + "/" + name + "/series.tsv").size();
    checks.Report(std::string("examples.") + name,
                  !deck.empty() && outcome.exit_status == 0 && Value(manifest, "run_complete") == "true" &&
                      Value(manifest, "exit_status") == "0" && std::to_string(rows) == Value(manifest, "outputs_total"),
                  "exit " + std::to_string(outcome.exit_status) + ", run_complete=" + Value(manifest, "run_complete") + ", " +
                      std::to_string(rows) + " series rows of " + Value(manifest, "outputs_total") + " outputs " + outcome.messages,
                  "the example deck runs to completion with one series row per output");
  }
  // B2: "initial and final output only".
  {
    const std::string run = at.scratch + "/magnetic-ring-1";
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(run + "/manifest.txt"));
    const std::map<std::string, std::string> resolved = KeyValues(ReadFile(run + "/resolved.txt"));
    const FirstColumn keys = RestartKeys(run);
    checks.Report("examples.magnetic-ring-1.initial_and_final_output_only",
                  Value(manifest, "outputs_total") == "1" && keys.keys == std::vector<std::string>{"0", "1"} &&
                      Value(resolved, "nr") == "256" && Value(resolved, "ntheta") == "512" &&
                      Value(resolved, "output_stride_s") == Value(resolved, "stop_s") && Filled(resolved, "stop_s"),
                  "outputs_total=" + Value(manifest, "outputs_total") + ", bundles " + Joined(keys.keys) + ", mesh " +
                      Value(resolved, "nr") + " x " + Value(resolved, "ntheta"),
                  "one output at the stop time, bundles 0 (initial) and 1 (final), 256 x 512 cells");
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::map<std::string, std::string> options;
  for (int i = 1; i + 1 < argc; i += 2) options[argv[i]] = argv[i + 1];
  const std::string only = Value(options, "--only");
  Setup at;
  at.amhd_run = Value(options, "--amhd-run");
  at.examples = Value(options, "--examples");
  at.scratch = Value(options, "--scratch");
  const bool known = only == "deck" || only == "manifest" || only == "restart" || only == "payload" || only == "examples";
  if (argc != 9 || !known || fs::path(at.scratch).filename().string() != kScratchName) {
    std::fprintf(stderr,
                 "usage: amhd-test-run-meridian --amhd-run PROGRAM --examples DIR --scratch DIR/%s "
                 "--only deck|manifest|restart|payload|examples\n",
                 kScratchName);
    return 2;
  }
  // Each family has its own directory under SCRATCH, emptied before use.
  at.scratch += "/" + only;
  std::error_code ignored;
  fs::remove_all(at.scratch, ignored);
  fs::create_directories(at.scratch);

  Checks checks;
  // A check whose prerequisite is missing (for example a bundle that a run
  // of a broken program did not write) can end in an exception of the
  // standard library, such as std::filesystem::filesystem_error.  That is a
  // failure of this test program, not a result of the program under test:
  // status ERROR and exit status kExitTestError.  The checks after the last
  // line printed were not run, and no SUMMARY line is printed.
  try {
    if (only == "deck") {
      DeckFamily(checks, at);
      DeckMeshKeys(checks, at);
      ScheduleChecks(checks);
    }
    if (only == "manifest") ManifestFamily(checks, at);
    if (only == "restart") RestartFamily(checks, at);
    if (only == "payload") PayloadFamily(checks, at);
    if (only == "examples") ExamplesFamily(checks, at);
  } catch (const std::exception& e) {
    std::printf("ERROR test_run_meridian %s: exception after PASS=%d FAIL=%d, the remaining checks were not run: %s\n",
                only.c_str(), checks.pass, checks.fail, e.what());
    return kExitTestError;
  }
  std::printf("SUMMARY test_run_meridian %s: PASS=%d FAIL=%d SKIP=0\n", only.c_str(), checks.pass, checks.fail);
  return checks.fail == 0 ? 0 : 1;
}
