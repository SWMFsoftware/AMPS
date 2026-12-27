// tests/test_solar_scope.cpp
//
// The three scope rows of part 2, stage B (DECISIONS.md item 30, family
// "Scope", and item 31, reading v; proposal B4 and item 20, term 5).  They
// are judged on the PROGRAM amhd-run as a user runs it: the test starts it as
// a child process and reads the files it leaves.
//
//   amhd-test-solar-scope --group-dir DIR --group solar --test-name NAME
//                         --amhd-run PROGRAM --examples DIR
//                         [--solar-off-build DIR] [--only labels|disabled]
//
// Family `labels` (short runs of the example deck examples/solar-cap-1.in on
// 256 x 64, stopped after one output: each of the three drives with one arm,
// and the localized drive in comparison mode):
//   scope.run_labels        number of manifests whose class of the initial
//                           data and limitation label differ from definition
//                           13 of item 30: drive=none is recorded `false`
//                           with the label `none`; a driven run is recorded
//                           `unclassified` with the second label of item 29,
//                           word for word.  Gate: zero.
//   scope.shock_layer_off   number of manifests without the line
//                           `flux_correction=none`, plus one if a deck that
//                           states a key `flux_correction` is accepted.
//                           Gate: zero.
// Family `disabled` (a second build tree with the solar packs off, made by
// tests/scope_solar_off_build.sh):
//   scope.solar_disabled    number of failed checks; gate zero.  The checks:
//                           its amhd-run refuses examples/solar-cap-1.in,
//                           with and without --compare-columns, with exit
//                           status 2, names the problem as not enabled and
//                           creates no output directory; the tree has no
//                           build target with `solar` in its name and no
//                           CTest test of the group `solar` or of the solar
//                           reference; and it runs
//                           examples/magnetic-ring-1.in to the same series
//                           table, byte for byte, as the build with the
//                           packs on.
//
// Oracle: the rule itself (item 30 calls these rows exact).  The label text
// is typed here and not taken from the program's source.
//
// Status rules: a child that cannot be started, a run that should succeed and
// does not, or a file that should exist and does not is an infrastructure
// failure (ERROR of the family's rows).  Without --solar-off-build, or
// without the program and the two lists in that tree, scope.solar_disabled is
// SKIP: the capability to judge it was unavailable.  Never PASS.
//
// Files: every run goes into <group-dir>/scope/<family>/, which the family
// removes first so that a repeated development run starts clean.  Units: SI;
// times in seconds since the start of a run.
#include <chrono>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/result_row.hpp"
#include "amps_mhd/status.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

// Exit status of amhd-run for invalid or unsupported input (apps/run_shared.hpp).
constexpr int kExitInvalidInput = 2;

// The second label of DECISIONS.md item 29, typed here.
constexpr char kUnclassifiedLabel[] =
    "NOT CLASSIFIED: a piston with a ramp is inside the qualified scope only if the ramp drives the shock smoothly, "
    "and no approved rule decides that from the ramp time (DECISIONS.md items 19 and 29)";

struct Setup {
  std::string amhd_run;   // the program of this build (solar packs on)
  std::string examples;   // directory of the example decks
  std::string scratch;    // <group-dir>/scope/<family>
  std::string off_build;  // build tree with the solar packs off ("" = not given)
};

// A clean directory for one family.
void Prepare(const std::string& scratch) {
  std::error_code ec;
  fs::remove_all(scratch, ec);
  Need(MakeDirectories(scratch), "scratch directory " + scratch);
}

// ---------------------------------------------------------------------------
// Family `labels`
// ---------------------------------------------------------------------------
void LabelRows(Rows& rows, const Setup& at) {
  const auto t0 = std::chrono::steady_clock::now();
  Prepare(at.scratch);
  const std::string card = ReadFile(at.examples + "/solar-cap-1.in");
  Require(!card.empty(), "the example deck " + at.examples + "/solar-cap-1.in cannot be read");

  struct Case {
    const char* name;
    const char* drive;
    bool compare;
  };
  const std::vector<Case> cases = {{"none", "none", false},
                                   {"uniform", "uniform", false},
                                   {"localized", "localized", false},
                                   {"localized-compared", "localized", true}};
  int wrong_labels = 0, without_none = 0;
  Extra extra;
  std::string where_labels, where_none;
  for (const Case& c : cases) {
    const std::string deck = WithDeckValue(card, "drive", c.drive);
    Require(!deck.empty(), "the example deck has no single line drive=");
    const std::string input = at.scratch + "/" + c.name + ".in", output = at.scratch + "/" + c.name;
    Require(WriteFile(input, deck), "cannot write " + input);
    std::vector<std::string> arguments = {"--input", input, "--output", output, "--max-outputs", "1"};
    if (c.compare) arguments.push_back("--compare-columns");
    const ChildOutcome run = RunProgram(at.amhd_run, arguments, at.scratch + "/" + c.name + ".log");
    Require(run.exit_status == 0, std::string("amhd-run on the case ") + c.name + " ended with status " +
                                      std::to_string(run.exit_status) + ": " + run.messages);
    const std::string manifest_text = ReadFile(output + "/manifest.txt");
    Require(!manifest_text.empty(), "no manifest in " + output);
    const std::map<std::string, std::string> manifest = KeyValues(manifest_text);
    const auto value = [&](const char* key) {
      const auto it = manifest.find(key);
      return it == manifest.end() ? std::string("(absent)") : it->second;
    };
    // The run that was asked for is the run that was made.
    Require(value("drive") == c.drive, std::string("the manifest of the case ") + c.name + " records drive=" + value("drive"));
    Require(value("compare_columns") == (c.compare ? "true" : "false"),
            std::string("the manifest of the case ") + c.name + " records compare_columns=" + value("compare_columns"));
    // Definition 13 of item 30.
    const bool driven = std::string(c.drive) != "none";
    const std::string want_class = driven ? "unclassified" : "false";
    const std::string want_label = driven ? kUnclassifiedLabel : "none";
    const bool labels_ok = value("initial_data_contain_shock_jump") == want_class && value("limitation_label") == want_label;
    if (!labels_ok) {
      ++wrong_labels;
      where_labels += std::string(where_labels.empty() ? "" : "; ") + c.name + ": initial_data_contain_shock_jump=" +
                      value("initial_data_contain_shock_jump");
    }
    const bool none_ok = value("flux_correction") == "none";
    if (!none_ok) {
      ++without_none;
      where_none += std::string(where_none.empty() ? "" : "; ") + c.name + ": flux_correction=" + value("flux_correction");
    }
    extra.push_back({std::string("labels_as_ruled_") + c.name, labels_ok ? 1.0 : 0.0});
    extra.push_back({std::string("flux_correction_none_") + c.name, none_ok ? 1.0 : 0.0});
    std::cerr << "  [labels] " << c.name << ": class " << value("initial_data_contain_shock_jump") << ", flux_correction "
              << value("flux_correction") << ", arms " << value("arms") << '\n';
  }
  // A deck that asks for a correction must be refused: the deck has no such key.
  int accepted_key = 0;
  {
    const std::string input = at.scratch + "/correction-key.in", output = at.scratch + "/correction-key";
    Require(WriteFile(input, card + "flux_correction=shock-layer\n"), "cannot write " + input);
    const ChildOutcome run =
        RunProgram(at.amhd_run, {"--input", input, "--output", output, "--max-outputs", "1"}, at.scratch + "/correction-key.log");
    Require(run.exit_status >= 0, "amhd-run could not be started on the deck with the key flux_correction");
    const bool refused = run.exit_status == kExitInvalidInput && !fs::exists(output) &&
                         run.messages.find("flux_correction") != std::string::npos;
    if (!refused) {
      accepted_key = 1;
      where_none += std::string(where_none.empty() ? "" : "; ") + "a deck with the key flux_correction ended with status " +
                    std::to_string(run.exit_status);
    }
    extra.push_back({"deck_with_correction_key_refused", refused ? 1.0 : 0.0});
  }
  const std::string fixture =
      "amhd-run on examples/solar-cap-1.in (256 x 64), stopped after one output: drive none, uniform and localized with "
      "one arm, and localized in comparison mode";
  rows.Judge("scope.run_labels", wrong_labels == 0, wrong_labels, 0.0, "==", "manifests",
             "definition 13 of DECISIONS.md item 30 and the second label of item 29",
             fixture + "; a manifest counts when its class of the initial data or its limitation label differs from the rule",
             where_labels, Since(t0), extra);
  rows.Judge("scope.shock_layer_off", without_none + accepted_key == 0, without_none + accepted_key, 0.0, "==", "violations",
             "DECISIONS.md item 30, row 'Manifest of every stage B run'",
             fixture + "; manifests without flux_correction=none, plus one if a deck that states the key flux_correction "
                       "is accepted",
             where_none, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// Family `disabled`
// ---------------------------------------------------------------------------
// The names in the listing `ctest -N` ("  Test  #12: meridian.kernel").
std::vector<std::string> TestNames(const std::string& listing) {
  std::vector<std::string> names;
  std::istringstream in(listing);
  std::string line;
  while (std::getline(in, line)) {
    const std::size_t hash = line.find("Test");
    const std::size_t colon = line.find(": ");
    if (hash == std::string::npos || line.find('#') == std::string::npos || colon == std::string::npos) continue;
    names.push_back(line.substr(colon + 2));
  }
  return names;
}

// The names in the listing `cmake --build DIR --target help` ("... amhd-run").
std::vector<std::string> TargetNames(const std::string& listing) {
  std::vector<std::string> names;
  std::istringstream in(listing);
  std::string line;
  while (std::getline(in, line)) {
    if (line.compare(0, 4, "... ") != 0) continue;
    std::string name = line.substr(4);
    const std::size_t space = name.find(' ');  // "... all (the default if no target is provided)"
    if (space != std::string::npos) name.erase(space);
    names.push_back(name);
  }
  return names;
}

void DisabledRow(Rows& rows, const Setup& at) {
  const auto t0 = std::chrono::steady_clock::now();
  const std::string name = "scope.solar_disabled";
  const std::string off_run = at.off_build + "/amhd-run";
  const std::string targets_text = at.off_build.empty() ? std::string() : ReadFile(at.off_build + ".targets.txt");
  const std::string tests_text = at.off_build.empty() ? std::string() : ReadFile(at.off_build + ".tests.txt");
  if (at.off_build.empty() || !fs::exists(off_run) || targets_text.empty() || tests_text.empty()) {
    rows.Skip(name,
              "no build tree with the solar packs off was provided (--solar-off-build; the program amhd-run and the "
              "lists of targets and tests made by tests/scope_solar_off_build.sh)",
              "solar.scope_solar_off_build");
    return;
  }
  Prepare(at.scratch);
  int failed = 0;
  std::string where;
  Extra extra;
  const auto check = [&](const std::string& what, bool ok, const std::string& seen) {
    extra.push_back({what, ok ? 1.0 : 0.0});
    std::cerr << "  [disabled] " << (ok ? "ok   " : "FAILED ") << what << (ok ? "" : ": " + seen) << '\n';
    if (ok) return;
    ++failed;
    where += (where.empty() ? "" : "; ") + what;
  };

  // ---- the cap deck is refused ------------------------------------------------
  const std::string cap = at.examples + "/solar-cap-1.in";
  Require(!ReadFile(cap).empty(), "the example deck " + cap + " cannot be read");
  for (const bool compare : {false, true}) {
    const std::string tag = compare ? "cap_compared" : "cap";
    const std::string output = at.scratch + "/" + tag;
    std::vector<std::string> arguments = {"--input", cap, "--output", output};
    if (compare) arguments.push_back("--compare-columns");
    const ChildOutcome run = RunProgram(off_run, arguments, at.scratch + "/" + tag + ".log");
    Require(run.exit_status >= 0, "the amhd-run of the tree without the packs could not be started");
    check(tag + "_exit_status_2", run.exit_status == kExitInvalidInput, "exit status " + std::to_string(run.exit_status));
    check(tag + "_named_not_enabled",
          run.messages.find("solar-cap-1") != std::string::npos && run.messages.find("not enabled") != std::string::npos,
          run.messages);
    check(tag + "_no_output_directory", !fs::exists(output), output + " exists");
  }

  // ---- the tree holds nothing solar ---------------------------------------------
  const std::vector<std::string> targets = TargetNames(targets_text), tests = TestNames(tests_text);
  bool has_run_target = false;
  int solar_targets = 0, solar_tests = 0, meridian_tests = 0;
  std::string first_target, first_test;
  for (const std::string& target : targets) {
    if (target == "amhd-run") has_run_target = true;
    if (target.find("solar") != std::string::npos && solar_targets++ == 0) first_target = target;
  }
  for (const std::string& test : tests) {
    if (test.compare(0, 9, "meridian.") == 0) ++meridian_tests;
    // The group `solar` and the unit tests of the solar reference package.
    if ((test.compare(0, 6, "solar.") == 0 || test.find("amhd_reference.solar.") != std::string::npos) && solar_tests++ == 0)
      first_test = test;
  }
  // The two lists must be real lists: the program's own target and the stage
  // A group are in them.
  Require(has_run_target, "the target list of the tree without the packs does not name amhd-run");
  Require(meridian_tests > 0, "the test list of the tree without the packs names no test of the group meridian");
  check("no_solar_build_target", solar_targets == 0, std::to_string(solar_targets) + " targets, first " + first_target);
  check("no_solar_test", solar_tests == 0, std::to_string(solar_tests) + " tests, first " + first_test);
  extra.push_back({"targets_listed", static_cast<double>(targets.size())});
  extra.push_back({"tests_listed", static_cast<double>(tests.size())});

  // ---- a stage A run is the same in both builds -----------------------------------
  const std::string ring = at.examples + "/magnetic-ring-1.in";
  std::string series[2];
  for (int k = 0; k < 2; ++k) {
    const std::string tag = k == 0 ? "ring_packs_on" : "ring_packs_off";
    const std::string output = at.scratch + "/" + tag;
    const ChildOutcome run = RunProgram(k == 0 ? at.amhd_run : off_run, {"--input", ring, "--output", output}, at.scratch + "/" + tag + ".log");
    Require(run.exit_status == 0, "amhd-run on examples/magnetic-ring-1.in (" + tag + ") ended with status " +
                                      std::to_string(run.exit_status) + ": " + run.messages);
    series[k] = ReadFile(output + "/series.tsv");
    Require(!series[k].empty(), "no series table in " + output);
  }
  check("ring_series_identical", series[0] == series[1], "the two series tables differ");
  extra.push_back({"ring_series_bytes", static_cast<double>(series[0].size())});

  rows.Judge(name, failed == 0, failed, 0.0, "==", "failed checks", "DECISIONS.md item 30, row 'Build without the solar pack'; B4",
             "a second build tree with AMHD_SOLAR=OFF: its amhd-run refuses examples/solar-cap-1.in (with and without "
             "--compare-columns) with exit status 2, names the problem as not enabled and creates no output directory; "
             "the tree has no build target with 'solar' in its name and no test of the group solar or of the solar "
             "reference; examples/magnetic-ring-1.in gives the same series table byte for byte in both builds",
             where, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "amhd-run", "examples", "solar-off-build"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  if (a.get("amhd-run").empty() || a.get("examples").empty()) {
    std::cerr << "usage: amhd-test-solar-scope --group-dir DIR --group solar --test-name NAME --amhd-run PROGRAM "
                 "--examples DIR [--solar-off-build DIR] [--only labels|disabled]\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "scope"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = a.get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Setup at;
  at.amhd_run = a.get("amhd-run");
  at.examples = a.get("examples");
  at.off_build = a.get("solar-off-build");
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("labels")) {
    at.scratch = ctx.value().group_dir() + "/scope/labels";
    RunFamily(rows, {"scope.run_labels", "scope.shock_layer_off"}, [&] { LabelRows(rows, at); });
  }
  if (want("disabled")) {
    at.scratch = ctx.value().group_dir() + "/scope/disabled";
    RunFamily(rows, {"scope.solar_disabled"}, [&] { DisabledRow(rows, at); });
  }
  return rows.not_pass ? 1 : 0;
}
