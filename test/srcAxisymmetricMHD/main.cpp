// test/srcAxisymmetricMHD/main.cpp -- the runner of the stand-alone tests of
// the axisymmetric ideal-MHD library (src/models/axisymmetric_mhd).
//
// What it is
//   The executable `amps` of the AMPS test application test/axisymmetric-mhd.
//   It holds no solver code and uses nothing of AMPS.  It reads the library's
//   test table (src/models/axisymmetric_mhd/tests/test_table.txt) and the
//   record of a build of the library (<build>/identity/build_config.txt,
//   written by the library's makefile), and starts every selected test as a
//   process of its own.  It takes the place of CTest for the make build of
//   the library (DECISIONS.md items 49, 50 and 52 of the library;
//   NIGHTLY_TEST_PROPOSAL_v1.md, step N2).  It judges no physics: the test
//   programs write their rows and receipts themselves, exactly as under CTest.
//
// Use
//   amps [--build <build directory>] [options]
//     --build DIR          a build tree of the library's makefile.  Default:
//                          build/main/axisymmetric_mhd below the current
//                          directory -- the tree that `make amps` of the test
//                          application makes -- when it exists; otherwise
//                          --build is required
//     --source DIR         the library; default: the line "library:" of the
//                          build's record
//     --table FILE         default: <source>/tests/test_table.txt
//     --record FILE        default: <build>/identity/build_config.txt
//     --set NAME=VALUE     gives a variable that the table declares another
//                          value, e.g. --set make=gmake (may be repeated)
//     --group NAME         select every test of this group (may be repeated)
//     --test NAME          select this test (may be repeated)
//     --tier NAME          run the steps of this tier of the table one after
//                          another (see "Tiers" below); not together with
//                          --group or --test
//                          Without --group, --test and --tier every test is
//                          selected.
//     --jobs N             run up to N tests at a time; default 1.  A test with
//                          the key `processes` counts as that many tests
//     --out DIR            where the run directory is made; default
//                          <build>/runner
//     --results FILE       write the rows that the AMPS nightly routine reads
//                          (see "Rows for the nightly" below) into FILE, which
//                          must not exist
//     --results-label NAME put NAME/ in front of every test name of that file
//                          (for a second run on another build in one night);
//                          only with --results
//     --output-on-failure  print the end of the log of a test that failed
//     --list               print the selected tests in the form of `ctest -N`
//                          (with --tier: step by step)
//     --list-json          print them with every property, as JSON
//     --help
//
// What it does with a test, and why (each rule is the one CTest applies to
// the same property; the table's header describes the keys)
//   group, dir, run/args  the test's group, its working directory and its
//                         command; the command is started directly, without
//                         a shell.
//   limit                 seconds.  A test over its limit is stopped together
//                         with its child processes and has the status
//                         TIMEOUT: it is asked to end (SIGTERM) and, if it
//                         has not ended 10 s later, ended by force (SIGKILL).
//                         `none` means 10,000,000 s, the value CTest computes
//                         for a test without a limit.
//   sets-up / needs / cleans-up
//                         fixtures.  When a selected test needs a fixture,
//                         the tests that set it up and clean it up are added
//                         to the run.  A test starts only after every test
//                         that sets up a fixture it needs has PASSED; if one
//                         of them did not pass, the test is NOT RUN.  A test
//                         that cleans up a fixture starts after every test
//                         that sets it up or needs it has ended, whatever
//                         their status, and always runs.
//   after                 the test starts only after the named tests have
//                         ended, whatever their status.  Only tests of the
//                         run count.
//   alone                 the test runs while no other test runs.
//   processes             how many of the places of --jobs the test takes while
//                         it runs; default 1.  For a test that starts several
//                         processes, such as an MPI run.  The test starts when
//                         that many places are free.  When the number is larger
//                         than --jobs, the test starts when nothing else runs,
//                         and nothing is started beside it.  While a test that
//                         is ready waits for free places, no test behind it in
//                         the table is started, so that small tests cannot keep
//                         it waiting.  The rule for `alone` stands above this
//                         one: a ready test with `alone` goes first, also
//                         before a test that waits for places.  (CTest:
//                         PROCESSORS.  That nothing behind a waiting test is
//                         started is a rule of this runner.)  The runner only
//                         counts; it does not check how many processes the test
//                         starts.
//   exit                  the exit status the test must end with; default 0;
//                         `any` when the status is not judged.
//   output-has            a text that the output of the test must hold
//                         (standard output followed by standard error).
//   A test is PASSED only when it ended by itself within its limit, with the
//   required exit status, and its output holds the required text.
//
// Directories that the tests write into
//   The table names them in `directory` lines (the former CMake build made
//   the same directories when a build was configured).  The runner makes them, with
//   their parents, before it starts the first test of a run.  It makes none
//   when it only lists, and none outside the build tree.
//
// Tiers (`tier` lines of the table; DECISIONS.md item 61 of the library)
//   A tier is a named list of steps.  A step holds the tests of the groups
//   and the tests its lines name and, as in a run with --group, the tests
//   that set up and clean up the fixtures they need.  With --tier the steps
//   run one after another, in the order of their first line: a step starts
//   when every test of the step before it has ended.  Within a step the rules
//   above hold.  Two rules are added:
//   - A test runs at most once in a run of a tier.  A later step that would
//     bring a test again uses the result the test already has: a test that
//     needs a fixture whose setup did not pass is NOT RUN.
//   - The cleanup tests of a fixture that a step names `without-cleanup` are
//     not brought into that step, unless the step names them itself (the
//     rule of CTest's option -FC).
//   Every name of every tier line is checked against the table when the
//   table is read; a wrong one stops the runner with exit status 2.
//
// Rows for the nightly (--results; NIGHTLY_TEST_PROPOSAL_v1.md, section 3.4)
//   One JSON object a line, in the form the reader `amps-results` of the
//   AMPS nightly routine reads (utility/nightly/DESIGN.md): test, status
//   (PASS or FAILED), stage, reason, duration_s, cases_total, cases_failed,
//   log.  The file is written when the run has ended, also after a stop
//   signal.  It holds:
//   - one row per test of the run, in the order in which the tests ended.
//     PASSED is PASS; every other status is FAILED.  For a test that is over
//     its limit, ended by a signal, could not be started, was not run or was
//     interrupted the stage is `run` and the reason begins with "error:";
//     for a wrong exit status or a missing text the stage is `check`.  A
//     test <group>.<x> that wrote <build>/results/<group>/current/rows/<x>.jsonl
//     (the library's convention) gets the counts of that file: cases_total
//     the rows that are not DIAGNOSTIC, cases_failed those that are FAIL or
//     ERROR.  A file with a line that is not a JSON object with a status
//     gives no counts, and the reason names the line.  The runner judges
//     nothing by these counts;
//   - for every group of the run whose receipt was written by this run
//     (<build>/results/<group>/current/receipt.txt, modified at or after the
//     start of the run), one row per row that the inventory the receipt
//     names records as LIMITATION or FAIL, with the test name
//     "<group>: <row>".  It is FAILED with the reason "accepted limitation,
//     recorded as FAIL" or "the inventory requires FAIL" and the inventory's
//     line when the row has the status FAIL, PASS when the row is PASS (the
//     receipt then fails, and its test says so), and FAILED with the status
//     found otherwise.  A row that was not written, was written more than
//     once, or cannot be judged because a rows file of the group cannot be
//     read is FAILED with a reason that begins with "error:"; so is every
//     recorded row of a receipt or an inventory that cannot be read.
//   The test of a receipt is itself a row: PASS exactly when the receipt
//   passes.  No family is written: the nightly's entry gives it.
//
// Records (nothing is ever overwritten)
//   <out>/run-<UTC time>-<process id>/
//     logs/<test>.log          standard output and standard error of a test;
//                              for a test with `output-has` the standard
//                              error is in logs/<test>.stderr.log
//     tests.tsv                one line per test of the run, written when the
//                              test ends: sequence, name, group, status,
//                              detail, exit status, seconds, log
//     summary.txt              what was run and the counts
//   and the file of --results, when it is given.
//
// Exit status
//   0  every test of the run PASSED
//   1  at least one test is FAILED, TIMEOUT, NOT RUN or INTERRUPTED
//   2  wrong command line; the table or the build's record cannot be read
//      or is not consistent; the run directory or the file of --results
//      cannot be made (a file of --results that exists is never replaced),
//      or the file of --results cannot be written when the run has ended
//   3  no test was selected (also: a tier that has no step in this build)
//
// Failure behaviour
//   Nothing is guessed.  An unknown key, an unknown name in braces or in a
//   condition, a test named twice, a fixture that no test sets up or cleans
//   up, a predecessor that the table does not hold, a `directory` line that
//   names a place outside the build tree or a directory that cannot be made:
//   each stops the runner with exit status 2 before any test is started.  A
//   program that cannot be started is a FAILED test, never a pass.  On SIGINT,
//   SIGTERM or SIGHUP the running tests are stopped, the records are written
//   and the status is 1 (a signal that was ignored when the runner was started
//   stays ignored).
//
// Requires a POSIX system (fork, execvp, process groups) and C++17.

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------
// The limit of a test whose table entry says `limit none`, in seconds.  It is
// the number CTest 3.16 prints for a test without the property TIMEOUT
// ("Test timeout computed to be: 10000000"), so that both runners agree.
const long kNoLimitSeconds = 10000000L;
// Seconds between the request to end (SIGTERM) and the forced end (SIGKILL)
// of a test that is over its limit or is interrupted.
const int kGraceSeconds = 10;
// The largest value of --jobs and of the key `processes`.
const long kMostPlaces = 1024;
// Pause of the scheduling loop when nothing changed, in nanoseconds (20 ms).
const long kIdleNanoseconds = 20000000L;
// Most bytes of a log printed with --output-on-failure.
const std::size_t kLogTailBytes = 65536;
// The build tree that `make amps` of the test application makes, relative to
// the AMPS root (test/srcAxisymmetricMHD/makefile, MHDTEST_TREE); the default
// of --build, taken below the current directory.
const char* const kApplicationBuild = "build/main/axisymmetric_mhd";
// Deepest nesting of arrays and objects accepted in a row of the library.
const int kDeepestJson = 64;

const int kExitPass = 0;
const int kExitTestFailed = 1;
const int kExitUnusable = 2;
const int kExitNothingSelected = 3;

// An error of the command line, the table or the build's record.
struct Unusable {
  std::string text;
};

[[noreturn]] void Stop(const std::string& text) { throw Unusable{text}; }

// Set by the signal handler; the scheduling loop reads it.
volatile std::sig_atomic_t g_stop_signal = 0;

void OnStopSignal(int signal_number) { g_stop_signal = signal_number; }

// ---------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------
std::string Trim(const std::string& text) {
  const char* blanks = " \t";
  const std::size_t first = text.find_first_not_of(blanks);
  if (first == std::string::npos) return std::string();
  const std::size_t last = text.find_last_not_of(blanks);
  return text.substr(first, last - first + 1);
}

std::vector<std::string> Words(const std::string& text) {
  std::vector<std::string> words;
  std::istringstream in(text);
  std::string word;
  while (in >> word) words.push_back(word);
  return words;
}

bool ReadFile(const std::string& path, std::string* content) {
  std::ifstream in(path.c_str(), std::ios::in | std::ios::binary);
  if (!in) return false;
  std::ostringstream buffer;
  buffer << in.rdbuf();
  *content = buffer.str();
  return true;
}

bool IsDirectory(const std::string& path) {
  struct stat info;
  return stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
}

// Makes `path` and its missing parents.  Returns false with errno set.
bool MakeDirectories(const std::string& path) {
  std::string partial;
  for (std::size_t i = 0; i <= path.size(); ++i) {
    if (i == path.size() || path[i] == '/') {
      if (!partial.empty() && !IsDirectory(partial) && mkdir(partial.c_str(), 0777) != 0 && errno != EEXIST) return false;
    }
    if (i < path.size()) partial += path[i];
  }
  return IsDirectory(path);
}

// An absolute form of `path` (the current directory is put in front of a
// relative one).  Nothing is resolved: a build directory may be a link.
std::string Absolute(const std::string& path) {
  if (!path.empty() && path[0] == '/') return path;
  char buffer[4096];
  if (getcwd(buffer, sizeof buffer) == nullptr) Stop("the current directory cannot be read");
  return std::string(buffer) + "/" + path;
}

// Names of tests, groups and fixtures: letters, digits, '.', '_', '-', '+'.
// They are used as file names of logs, so nothing else is allowed.
bool IsPlainName(const std::string& name) {
  if (name.empty()) return false;
  for (const char c : name) {
    const bool ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '.' || c == '_' ||
                    c == '-' || c == '+';
    if (!ok) return false;
  }
  return name != "." && name != "..";
}

std::string JsonString(const std::string& text) {
  std::string out = "\"";
  for (const char c : text) {
    const unsigned char u = static_cast<unsigned char>(c);
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (u < 0x20) {
      char code[8];
      std::snprintf(code, sizeof code, "\\u%04x", static_cast<unsigned>(u));
      out += code;
    } else {
      out += c;
    }
  }
  return out + "\"";
}

std::string JsonList(const std::vector<std::string>& items) {
  std::string out = "[";
  for (std::size_t i = 0; i < items.size(); ++i) out += (i ? ", " : "") + JsonString(items[i]);
  return out + "]";
}

std::string At(const std::string& file, int line) { return file + ", line " + std::to_string(line) + ": "; }

// ---------------------------------------------------------------------------
// The build's record
// ---------------------------------------------------------------------------
// The library's makefile writes <build>/identity/build_config.txt with lines
// "key: value".  A key becomes a name by putting it in lower case and writing
// '_' for every run of other characters: "build type" -> build_type,
// "compiler command" -> compiler_command, "flags, main" -> flags_main.
// The table uses these names in conditions and in braces.
std::string FactName(const std::string& key) {
  std::string name;
  for (const char c : key) {
    const char lower = (c >= 'A' && c <= 'Z') ? static_cast<char>(c - 'A' + 'a') : c;
    if ((lower >= 'a' && lower <= 'z') || (lower >= '0' && lower <= '9')) {
      name += lower;
    } else if (!name.empty() && name.back() != '_') {
      name += '_';
    }
  }
  while (!name.empty() && name.back() == '_') name.pop_back();
  return name;
}

std::map<std::string, std::string> ReadRecord(const std::string& path) {
  std::string content;
  if (!ReadFile(path, &content)) Stop("the record of the build cannot be read: " + path);
  std::map<std::string, std::string> facts;
  std::istringstream in(content);
  std::string line;
  int number = 0;
  while (std::getline(in, line)) {
    ++number;
    if (Trim(line).empty()) continue;
    const std::size_t colon = line.find(':');
    if (colon == std::string::npos) Stop(At(path, number) + "not of the form \"key: value\"");
    const std::string name = FactName(line.substr(0, colon));
    if (name.empty()) Stop(At(path, number) + "no key before the colon");
    if (facts.count(name)) Stop(At(path, number) + "the key \"" + name + "\" is given twice");
    facts[name] = Trim(line.substr(colon + 1));
  }
  if (facts.empty()) Stop("the record of the build is empty: " + path);
  return facts;
}

// ---------------------------------------------------------------------------
// The test table
// ---------------------------------------------------------------------------
struct Test {
  std::string name;
  std::string group;
  std::string directory;             // working directory, absolute
  long limit_seconds = 0;            // kNoLimitSeconds for `limit none`
  bool limit_is_none = false;
  std::vector<std::string> sets_up;  // fixtures
  std::vector<std::string> needs;
  std::vector<std::string> cleans_up;
  std::vector<std::string> after;    // predecessors named in the table
  bool alone = false;
  int processes = 1;                 // `processes`: the places of --jobs it takes while it runs
  bool any_exit = false;             // `exit any`
  int exit_status = 0;               // the required exit status otherwise
  bool has_text = false;             // `output-has`
  std::string text;
  std::vector<std::string> command;  // program and arguments
  int line = 0;                      // of the `test` line, for messages
};

// A step of a tier: the `tier` lines of the table with the same tier and
// step name (see "Tiers" at the head of this file).
struct Step {
  std::string name;
  std::vector<std::string> groups;           // `tier <tier> <step> group <group>`
  std::vector<std::string> tests;            // `tier <tier> <step> tests <test> ...`
  std::vector<std::string> without_cleanup;  // `tier <tier> <step> without-cleanup <fixture> ...`
  int line = 0;                              // of the first line of the step, for messages
};

struct Tier {
  std::string name;
  std::vector<Step> steps;                   // in the order of their first line
};

struct Table {
  std::string path;
  std::vector<Test> tests;                 // the tests of THIS build, in the order of the table
  std::set<std::string> every_test;        // every test the table declares, also those of other builds
  std::set<std::string> every_fixture;     // every fixture that some declared test sets up or cleans up
  std::map<std::string, std::string> variables;  // name -> value in use
  std::vector<std::string> directories;    // the `directory` lines of THIS build: absolute paths below the build tree
  std::vector<Tier> tiers;                 // the tier lines of THIS build (their condition holds)
  std::set<std::string> every_tier;        // every tier the table names, also in lines of other builds only
};

// Whether one condition, "name=value" or "name!=value", holds.
bool Holds(const std::string& condition, const std::map<std::string, std::string>& facts, const std::string& where) {
  const std::size_t unequal = condition.find("!=");
  const std::size_t equal = condition.find('=');
  if (equal == std::string::npos || equal == 0) Stop(where + "the condition \"" + condition + "\" is not name=value or name!=value");
  const bool negated = unequal != std::string::npos && unequal + 1 == equal;
  const std::string name = condition.substr(0, negated ? unequal : equal);
  const std::string value = condition.substr(equal + 1);
  const auto fact = facts.find(name);
  if (fact == facts.end()) Stop(where + "the condition \"" + condition + "\" names \"" + name + "\", which the build's record and the table do not define");
  return negated ? fact->second != value : fact->second == value;
}

// Replaces every {name} in `word` by its value.
std::string Substitute(const std::string& word, const std::map<std::string, std::string>& values, const std::string& where) {
  std::string out;
  std::size_t i = 0;
  while (i < word.size()) {
    if (word[i] == '}') Stop(where + "a closing brace without an opening one in \"" + word + "\"");
    if (word[i] != '{') {
      out += word[i++];
      continue;
    }
    const std::size_t close = word.find('}', i);
    if (close == std::string::npos) Stop(where + "an opening brace without a closing one in \"" + word + "\"");
    const std::string name = word.substr(i + 1, close - i - 1);
    const auto value = values.find(name);
    if (value == values.end()) Stop(where + "\"{" + name + "}\" is not defined (in \"" + word + "\")");
    out += value->second;
    i = close + 1;
  }
  return out;
}

// What a block of the table has collected before it is closed.
struct Block {
  Test test;
  bool open = false;
  bool exists = true;                       // false when an `only` condition does not hold
  std::set<std::string> given;              // scalar keys given by a line without a condition
  std::set<std::string> have;               // scalar keys that have a value
  std::vector<std::string> raw_command;     // before {name} is replaced
  std::string raw_directory;
};

// Reads the table.  `facts` are the names of the build's record; `overrides`
// are the --set values; `fixed` are build, source, runner and table.
Table ReadTable(const std::string& path, std::map<std::string, std::string> facts, const std::map<std::string, std::string>& overrides,
                const std::map<std::string, std::string>& fixed) {
  std::string content;
  if (!ReadFile(path, &content)) Stop("the test table cannot be read: " + path);
  Table table;
  table.path = path;
  Block block;
  bool a_test_seen = false;

  const auto close_block = [&]() {
    if (!block.open) return;
    Test& t = block.test;
    const std::string where = At(path, t.line) + "test " + t.name + ": ";
    for (const std::string& fixture : t.sets_up) table.every_fixture.insert(fixture);
    for (const std::string& fixture : t.cleans_up) table.every_fixture.insert(fixture);
    if (block.exists) {
      for (const char* key : {"group", "dir", "limit", "run"})
        if (!block.have.count(key)) Stop(where + "the key \"" + key + "\" is missing");
      std::map<std::string, std::string> values = facts;
      for (const auto& item : fixed) values[item.first] = item.second;
      t.directory = Substitute(block.raw_directory, values, where);
      for (const std::string& word : block.raw_command) t.command.push_back(Substitute(word, values, where));
      table.tests.push_back(t);
    }
    block = Block();
  };

  std::istringstream in(content);
  std::string raw;
  int number = 0;
  while (std::getline(in, raw)) {
    ++number;
    const std::string where = At(path, number);
    if (raw.find('\r') != std::string::npos) Stop(where + "a carriage return");
    std::string line = Trim(raw);
    if (line.empty() || line[0] == '#') continue;

    // A condition in brackets in front of a line of a block.
    bool applies = true;
    bool conditional = false;
    if (line[0] == '[') {
      const std::size_t close = line.find(']');
      if (close == std::string::npos) Stop(where + "\"[\" without \"]\"");
      const std::vector<std::string> conditions = Words(line.substr(1, close - 1));
      if (conditions.empty()) Stop(where + "an empty condition");
      for (const std::string& condition : conditions) applies = Holds(condition, facts, where) && applies;
      conditional = true;
      line = Trim(line.substr(close + 1));
      if (line.empty()) Stop(where + "nothing after the condition");
    }

    const std::size_t blank = line.find_first_of(" \t");
    const std::string key = line.substr(0, blank);
    const std::string rest = blank == std::string::npos ? std::string() : Trim(line.substr(blank));
    const std::vector<std::string> words = Words(rest);

    if (key == "variable") {
      if (conditional) Stop(where + "a variable cannot have a condition");
      if (a_test_seen) Stop(where + "variables are declared before the first test");
      if (words.size() < 2) Stop(where + "expected: variable <name> <default>");
      const std::string& name = words[0];
      if (FactName(name) != name) Stop(where + "the name of a variable holds only lower-case letters, digits and '_'");
      if (facts.count(name) || fixed.count(name)) Stop(where + "\"" + name + "\" is already defined");
      const auto given = overrides.find(name);
      const std::string value = given != overrides.end() ? given->second : Trim(rest.substr(name.size()));
      facts[name] = value;
      table.variables[name] = value;
      continue;
    }
    if (key == "directory") {
      // A directory that the tests write into.  The runner makes it before
      // the first test of a run; CMake makes it when a build is configured.
      if (a_test_seen) Stop(where + "directories are declared before the first test");
      if (words.size() != 1) Stop(where + "expected: directory <path>");
      if (!applies) continue;
      std::map<std::string, std::string> values = facts;
      for (const auto& item : fixed) values[item.first] = item.second;
      const std::string directory = Substitute(words[0], values, where);
      // Only below the build tree, and without ".." on the way: the runner
      // makes no directory anywhere else.
      const std::string build = fixed.at("build") + "/";
      const bool below_build = directory.size() > build.size() && directory.compare(0, build.size(), build) == 0;
      if (!below_build || ("/" + directory + "/").find("/../") != std::string::npos)
        Stop(where + "the directory \"" + directory + "\" is not below the build directory");
      if (std::find(table.directories.begin(), table.directories.end(), directory) != table.directories.end())
        Stop(where + "the directory \"" + directory + "\" is named twice");
      table.directories.push_back(directory);
      continue;
    }
    if (key == "tier") {
      // A line of a step of a tier.  The names are checked against the tests
      // once the whole table has been read (below).
      if (a_test_seen) Stop(where + "tiers are declared before the first test");
      if (words.size() < 4)
        Stop(where + "expected: tier <tier> <step> group <group>, tier <tier> <step> tests <test> ... or tier <tier> <step> without-cleanup <fixture> ...");
      const std::string& tier_name = words[0];
      const std::string& step_name = words[1];
      const std::string& kind = words[2];
      if (!IsPlainName(tier_name) || !IsPlainName(step_name)) Stop(where + "the names of a tier and a step hold only letters, digits, '.', '_', '-', '+'");
      if (kind != "group" && kind != "tests" && kind != "without-cleanup")
        Stop(where + "unknown kind \"" + kind + "\" of a tier line; it is group, tests or without-cleanup");
      if (kind == "group" && words.size() != 4) Stop(where + "expected: tier <tier> <step> group <group> (one group a line)");
      for (std::size_t w = 3; w < words.size(); ++w)
        if (!IsPlainName(words[w])) Stop(where + "\"" + words[w] + "\" is not a name");
      table.every_tier.insert(tier_name);
      if (!applies) continue;
      Tier* tier = nullptr;
      for (Tier& candidate : table.tiers)
        if (candidate.name == tier_name) tier = &candidate;
      if (tier == nullptr) {
        table.tiers.push_back(Tier());
        tier = &table.tiers.back();
        tier->name = tier_name;
      }
      Step* step = nullptr;
      for (Step& candidate : tier->steps)
        if (candidate.name == step_name) step = &candidate;
      if (step == nullptr) {
        tier->steps.push_back(Step());
        step = &tier->steps.back();
        step->name = step_name;
        step->line = number;
      }
      std::vector<std::string>& list = kind == "group" ? step->groups : kind == "tests" ? step->tests : step->without_cleanup;
      list.insert(list.end(), words.begin() + 3, words.end());
      continue;
    }
    if (key == "test") {
      if (conditional) Stop(where + "a condition belongs on the line `only` of a test");
      close_block();
      a_test_seen = true;
      if (words.size() != 1 || !IsPlainName(words[0])) Stop(where + "expected: test <name> (letters, digits, '.', '_', '-', '+')");
      if (!table.every_test.insert(words[0]).second) Stop(where + "the test " + words[0] + " is declared twice");
      block.open = true;
      block.test.name = words[0];
      block.test.line = number;
      continue;
    }
    if (!block.open) Stop(where + "\"" + key + "\" outside a test");
    Test& t = block.test;

    // Keys with one value: a second line without a condition is an error; a
    // line with a condition that holds replaces the value.
    const bool scalar = key == "group" || key == "dir" || key == "limit" || key == "alone" || key == "processes" || key == "exit" ||
                        key == "output-has" || key == "run";
    if (scalar) {
      if (!conditional && !block.given.insert(key).second) Stop(where + "the key \"" + key + "\" is given twice for the test " + t.name);
      if (!applies) continue;
      block.have.insert(key);
    }

    if (key == "only") {
      if (conditional) Stop(where + "the conditions of `only` are written after it, not in brackets");
      if (words.empty()) Stop(where + "expected: only <condition> ...");
      for (const std::string& condition : words) block.exists = Holds(condition, facts, where) && block.exists;
    } else if (key == "group") {
      if (words.size() != 1 || !IsPlainName(words[0])) Stop(where + "expected: group <name>");
      t.group = words[0];
    } else if (key == "dir") {
      if (words.size() != 1) Stop(where + "expected: dir <directory>");
      block.raw_directory = words[0];
    } else if (key == "limit") {
      if (words.size() != 1) Stop(where + "expected: limit <seconds> or limit none");
      if (words[0] == "none") {
        t.limit_is_none = true;
        t.limit_seconds = kNoLimitSeconds;
      } else {
        char* end = nullptr;
        const long seconds = std::strtol(words[0].c_str(), &end, 10);
        if (*end != '\0' || seconds <= 0) Stop(where + "the limit must be a whole number of seconds above 0, or none");
        t.limit_is_none = false;
        t.limit_seconds = seconds;
      }
    } else if (key == "alone") {
      if (words.size() != 1 || (words[0] != "yes" && words[0] != "no")) Stop(where + "expected: alone yes or alone no");
      t.alone = words[0] == "yes";
    } else if (key == "processes") {
      if (words.size() != 1) Stop(where + "expected: processes <number>");
      char* end = nullptr;
      const long processes = std::strtol(words[0].c_str(), &end, 10);
      if (*end != '\0' || processes < 1 || processes > kMostPlaces)
        Stop(where + "the number of processes must be a whole number from 1 to " + std::to_string(kMostPlaces));
      t.processes = static_cast<int>(processes);
    } else if (key == "exit") {
      if (words.size() != 1) Stop(where + "expected: exit <status> or exit any");
      if (words[0] == "any") {
        t.any_exit = true;
      } else {
        char* end = nullptr;
        const long status = std::strtol(words[0].c_str(), &end, 10);
        if (*end != '\0' || status < 0 || status > 255) Stop(where + "the exit status must be 0 to 255, or any");
        t.any_exit = false;
        t.exit_status = static_cast<int>(status);
      }
    } else if (key == "output-has") {
      if (rest.empty()) Stop(where + "expected: output-has <text>");
      t.has_text = true;
      t.text = rest;
    } else if (key == "run") {
      if (words.empty()) Stop(where + "expected: run <program> [argument ...]");
      block.raw_command = words;
    } else if (key == "args") {
      if (words.empty()) Stop(where + "expected: args <argument> ...");
      if (!block.have.count("run")) Stop(where + "`args` before `run`");
      if (applies) block.raw_command.insert(block.raw_command.end(), words.begin(), words.end());
    } else if (key == "sets-up" || key == "needs" || key == "cleans-up" || key == "after") {
      if (words.empty()) Stop(where + "expected: " + key + " <name> ...");
      for (const std::string& word : words)
        if (!IsPlainName(word)) Stop(where + "\"" + word + "\" is not a name");
      // The fixtures of a line whose condition does not hold are still part
      // of the table: another build has them.
      if (!applies) {
        if (key == "sets-up" || key == "cleans-up") table.every_fixture.insert(words.begin(), words.end());
        continue;
      }
      std::vector<std::string>& list = key == "sets-up" ? t.sets_up : key == "needs" ? t.needs : key == "cleans-up" ? t.cleans_up : t.after;
      list.insert(list.end(), words.begin(), words.end());
    } else {
      Stop(where + "unknown key \"" + key + "\"");
    }
  }
  close_block();

  for (const auto& item : overrides)
    if (!table.variables.count(item.first)) Stop("--set " + item.first + ": the table declares no variable of this name");
  for (const Test& t : table.tests) {
    const std::string where = At(path, t.line) + "test " + t.name + ": ";
    for (const std::string& fixture : t.needs)
      if (!table.every_fixture.count(fixture)) Stop(where + "no test sets up or cleans up the fixture " + fixture);
    for (const std::string& name : t.after)
      if (!table.every_test.count(name)) Stop(where + "the predecessor " + name + " is not a test of the table");
  }
  // The tiers of this build.  Every group and test a step names must be one
  // of this build (a line for another build needs a condition), every
  // fixture must be one of the table, and no test may be selected by two
  // steps of a tier.
  for (const Tier& tier : table.tiers) {
    std::map<std::string, std::string> chosen_by;  // test -> the step that selects it
    for (const Step& step : tier.steps) {
      const std::string where = At(path, step.line) + "tier " + tier.name + ", step " + step.name + ": ";
      if (step.groups.empty() && step.tests.empty()) Stop(where + "the step selects no test: it needs a line with group or tests");
      std::vector<std::string> selected;
      for (const std::string& group : step.groups) {
        bool known = false;
        for (const Test& t : table.tests) {
          if (t.group != group) continue;
          known = true;
          selected.push_back(t.name);
        }
        if (!known) Stop(where + "no test of this build is in the group " + group);
      }
      for (const std::string& name : step.tests) {
        bool known = false;
        for (const Test& t : table.tests) known = known || t.name == name;
        if (!known)
          Stop(where + "this build has no test " + name + (table.every_test.count(name) ? " (it is a test of another build: the line needs a condition)" : ""));
        selected.push_back(name);
      }
      for (const std::string& fixture : step.without_cleanup)
        if (!table.every_fixture.count(fixture)) Stop(where + "no test sets up or cleans up the fixture " + fixture);
      for (const std::string& name : selected) {
        const auto earlier = chosen_by.find(name);
        if (earlier != chosen_by.end() && earlier->second != step.name) Stop(where + "the test " + name + " is selected also by the step " + earlier->second);
        chosen_by[name] = step.name;
      }
    }
  }
  return table;
}

// ---------------------------------------------------------------------------
// Order: what a test waits for
// ---------------------------------------------------------------------------
struct Order {
  // For test i (an index into Table::tests):
  std::vector<std::set<int>> waits_for;      // tests that must have ended before i starts
  std::vector<std::set<int>> must_pass;      // of those, the ones that must have PASSED (setup of a needed fixture)
  std::vector<std::set<int>> brings;         // tests added to a run that holds i (setup and cleanup of needed fixtures)
};

Order MakeOrder(const Table& table) {
  const int n = static_cast<int>(table.tests.size());
  std::map<std::string, int> index;
  std::map<std::string, std::vector<int>> setup, user, cleanup;
  for (int i = 0; i < n; ++i) {
    const Test& t = table.tests[i];
    index[t.name] = i;
    for (const std::string& f : t.sets_up) setup[f].push_back(i);
    for (const std::string& f : t.needs) user[f].push_back(i);
    for (const std::string& f : t.cleans_up) cleanup[f].push_back(i);
  }
  Order order;
  order.waits_for.resize(n);
  order.must_pass.resize(n);
  order.brings.resize(n);
  for (int i = 0; i < n; ++i) {
    const Test& t = table.tests[i];
    for (const std::string& f : t.needs) {
      for (const int s : setup[f]) {
        if (s == i) continue;
        order.waits_for[i].insert(s);
        order.must_pass[i].insert(s);
        order.brings[i].insert(s);
      }
      for (const int c : cleanup[f])
        if (c != i) order.brings[i].insert(c);
    }
    for (const std::string& f : t.cleans_up) {
      for (const int s : setup[f])
        if (s != i) order.waits_for[i].insert(s);
      for (const int u : user[f])
        if (u != i) order.waits_for[i].insert(u);
    }
    for (const std::string& name : t.after) {
      const auto found = index.find(name);
      if (found != index.end() && found->second != i) order.waits_for[i].insert(found->second);  // a test of another build is no predecessor here
    }
  }
  return order;
}

// The tests of the run: the selected ones and, repeatedly, the tests that set
// up and clean up the fixtures they need.
std::vector<bool> RunSet(const Table& table, const Order& order, const std::vector<std::string>& groups, const std::vector<std::string>& names) {
  const int n = static_cast<int>(table.tests.size());
  for (const std::string& g : groups) {
    bool known = false;
    for (const Test& t : table.tests) known = known || t.group == g;
    if (!known) Stop("--group " + g + ": no test of this build is in that group");
  }
  for (const std::string& name : names) {
    bool known = false;
    for (const Test& t : table.tests) known = known || t.name == name;
    if (!known) Stop("--test " + name + ": this build has no test of that name");
  }
  std::vector<bool> in_run(n, false);
  std::vector<int> pending;
  for (int i = 0; i < n; ++i) {
    const Test& t = table.tests[i];
    const bool all = groups.empty() && names.empty();
    if (all || std::find(groups.begin(), groups.end(), t.group) != groups.end() || std::find(names.begin(), names.end(), t.name) != names.end()) {
      in_run[i] = true;
      pending.push_back(i);
    }
  }
  while (!pending.empty()) {
    const int i = pending.back();
    pending.pop_back();
    for (const int j : order.brings[i]) {
      if (in_run[j]) continue;
      in_run[j] = true;
      pending.push_back(j);
    }
  }
  return in_run;
}

// The tests of each step of a tier (see "Tiers" at the head of this file).
// A step holds the tests of its groups and its named tests and, repeatedly,
// the tests that set up and clean up the fixtures they need -- the same
// tests as order.brings -- except the cleanup tests of a fixture the step
// names `without-cleanup` (unless the step selects them itself) and except
// tests that an earlier step holds: those run once, in the earlier step.
std::vector<std::vector<bool>> TierSteps(const Table& table, const Tier& tier) {
  const int n = static_cast<int>(table.tests.size());
  std::map<std::string, std::vector<int>> setup, cleanup;
  for (int i = 0; i < n; ++i) {
    for (const std::string& f : table.tests[i].sets_up) setup[f].push_back(i);
    for (const std::string& f : table.tests[i].cleans_up) cleanup[f].push_back(i);
  }
  std::vector<bool> earlier(n, false);
  std::vector<std::vector<bool>> steps;
  for (const Step& step : tier.steps) {
    std::vector<bool> in_step(n, false);
    std::vector<int> pending;
    const auto add = [&](int j) {
      if (earlier[j] || in_step[j]) return;
      in_step[j] = true;
      pending.push_back(j);
    };
    for (int i = 0; i < n; ++i) {
      const Test& t = table.tests[i];
      const bool by_group = std::find(step.groups.begin(), step.groups.end(), t.group) != step.groups.end();
      const bool by_name = std::find(step.tests.begin(), step.tests.end(), t.name) != step.tests.end();
      if (by_group || by_name) add(i);
    }
    while (!pending.empty()) {
      const int i = pending.back();
      pending.pop_back();
      for (const std::string& f : table.tests[i].needs) {
        for (const int s : setup[f])
          if (s != i) add(s);
        const bool kept_out = std::find(step.without_cleanup.begin(), step.without_cleanup.end(), f) != step.without_cleanup.end();
        if (kept_out) continue;
        for (const int c : cleanup[f])
          if (c != i) add(c);
      }
    }
    for (int i = 0; i < n; ++i)
      if (in_step[i]) earlier[i] = true;
    steps.push_back(in_step);
  }
  return steps;
}

// The tests in the order of a run, each with the name of its step (empty
// without --tier): the table's order without a tier, step by step with one.
struct Listed {
  int index;
  std::string step;
};

std::vector<Listed> Listing(const std::vector<std::vector<bool>>& steps, const std::vector<std::string>& step_names) {
  std::vector<Listed> listing;
  for (std::size_t k = 0; k < steps.size(); ++k)
    for (std::size_t i = 0; i < steps[k].size(); ++i)
      if (steps[k][i]) listing.push_back(Listed{static_cast<int>(i), step_names[k]});
  return listing;
}

// ---------------------------------------------------------------------------
// Listings
// ---------------------------------------------------------------------------
// The form of `ctest -N`: "  Test #12: meridian.kernel".  A test of the
// library (tests/test_solar_scope.cpp) reads the listing of a build without
// the solar part in this form.
// With a tier, a line "Step <name>:" stands in front of the tests of each
// step; without one the output is that of step N2, unchanged.
void ListPlain(const Table& table, const std::vector<Listed>& listing, const std::string& build) {
  std::printf("Test project %s\n", build.c_str());
  int count = 0;
  std::string step;
  for (const Listed& item : listing) {
    if (item.step != step) {
      step = item.step;
      std::printf("Step %s:\n", step.c_str());
    }
    std::printf("  Test #%d: %s\n", ++count, table.tests[item.index].name.c_str());
  }
  std::printf("\nTotal Tests: %d\n", count);
}

// With a tier, the top level also holds "tier", and each test "step".
void ListJson(const Table& table, const Order& order, const std::vector<Listed>& listing, const std::string& tier,
              const std::map<std::string, std::string>& fixed, const std::map<std::string, std::string>& facts) {
  std::printf("{\n");
  for (const auto& item : fixed) std::printf("  %s: %s,\n", JsonString(item.first).c_str(), JsonString(item.second).c_str());
  std::printf("  \"record\": {");
  bool first = true;
  for (const auto& item : facts) {
    std::printf("%s%s: %s", first ? "" : ", ", JsonString(item.first).c_str(), JsonString(item.second).c_str());
    first = false;
  }
  std::printf("},\n  \"variables\": {");
  first = true;
  for (const auto& item : table.variables) {
    std::printf("%s%s: %s", first ? "" : ", ", JsonString(item.first).c_str(), JsonString(item.second).c_str());
    first = false;
  }
  std::printf("},\n  \"directories\": %s,\n", JsonList(table.directories).c_str());
  if (!tier.empty()) std::printf("  \"tier\": %s,\n", JsonString(tier).c_str());
  std::printf("  \"tests\": [\n");
  first = true;
  for (const Listed& item : listing) {
    const int i = item.index;
    const Test& t = table.tests[i];
    std::vector<std::string> waits;
    for (const int j : order.waits_for[i]) waits.push_back(table.tests[j].name);
    std::printf("%s    {\"name\": %s, \"group\": %s, \"dir\": %s, \"limit_s\": %s,\n", first ? "" : ",\n", JsonString(t.name).c_str(),
                JsonString(t.group).c_str(), JsonString(t.directory).c_str(), t.limit_is_none ? "null" : std::to_string(t.limit_seconds).c_str());
    std::printf("     \"sets_up\": %s, \"needs\": %s, \"cleans_up\": %s,\n", JsonList(t.sets_up).c_str(), JsonList(t.needs).c_str(),
                JsonList(t.cleans_up).c_str());
    std::printf("     \"after\": %s, \"waits_for\": %s, \"alone\": %s, \"processes\": %d,\n", JsonList(t.after).c_str(),
                JsonList(waits).c_str(), t.alone ? "true" : "false", t.processes);
    std::printf("     \"exit\": %s, \"output_has\": %s,\n", t.any_exit ? "\"any\"" : std::to_string(t.exit_status).c_str(),
                t.has_text ? JsonString(t.text).c_str() : "null");
    if (!tier.empty()) std::printf("     \"step\": %s,\n", JsonString(item.step).c_str());
    std::printf("     \"command\": %s}", JsonList(t.command).c_str());
    first = false;
  }
  std::printf("\n  ]\n}\n");
}

// ---------------------------------------------------------------------------
// Reading the rows of the library (only for --results)
// ---------------------------------------------------------------------------
// The test programs write one JSON object a line (the library's
// include/amps_mhd/result_row.hpp).  The runner reads only the top-level
// members whose value is a string -- of them it uses "name" and "status" --
// and reads past every other value without interpreting it.  The grammar is
// that of RFC 8259; a line that does not follow it is reported, never
// guessed at.
class JsonLine {
 public:
  explicit JsonLine(const std::string& text) : s_(text) {}

  // Reads the line as one object.  Returns false when it is not one.
  bool Object(std::map<std::string, std::string>* strings) {
    i_ = 0;
    Blank();
    if (!ObjectValue(strings, 0)) return false;
    Blank();
    return i_ == s_.size();
  }

 private:
  void Blank() {
    while (i_ < s_.size() && (s_[i_] == ' ' || s_[i_] == '\t' || s_[i_] == '\n' || s_[i_] == '\r')) ++i_;
  }
  bool Take(char c) {
    if (i_ >= s_.size() || s_[i_] != c) return false;
    ++i_;
    return true;
  }
  bool Hex4(unsigned* code) {
    if (i_ + 4 > s_.size()) return false;
    *code = 0;
    for (int k = 0; k < 4; ++k) {
      const char c = s_[i_++];
      const unsigned digit = (c >= '0' && c <= '9') ? static_cast<unsigned>(c - '0')
                             : (c >= 'a' && c <= 'f') ? static_cast<unsigned>(c - 'a' + 10)
                             : (c >= 'A' && c <= 'F') ? static_cast<unsigned>(c - 'A' + 10)
                                                      : 16u;
      if (digit > 15u) return false;
      *code = *code * 16u + digit;
    }
    return true;
  }
  static void Utf8(unsigned code, std::string* out) {
    if (code < 0x80u) {
      *out += static_cast<char>(code);
    } else if (code < 0x800u) {
      *out += static_cast<char>(0xC0u | (code >> 6));
      *out += static_cast<char>(0x80u | (code & 0x3Fu));
    } else if (code < 0x10000u) {
      *out += static_cast<char>(0xE0u | (code >> 12));
      *out += static_cast<char>(0x80u | ((code >> 6) & 0x3Fu));
      *out += static_cast<char>(0x80u | (code & 0x3Fu));
    } else {
      *out += static_cast<char>(0xF0u | (code >> 18));
      *out += static_cast<char>(0x80u | ((code >> 12) & 0x3Fu));
      *out += static_cast<char>(0x80u | ((code >> 6) & 0x3Fu));
      *out += static_cast<char>(0x80u | (code & 0x3Fu));
    }
  }
  // A string; its value is put into `out` (escapes resolved, UTF-8).
  bool String(std::string* out) {
    if (!Take('"')) return false;
    out->clear();
    while (i_ < s_.size()) {
      const char c = s_[i_++];
      if (c == '"') return true;
      if (static_cast<unsigned char>(c) < 0x20u) return false;  // a control character must be escaped
      if (c != '\\') {
        *out += c;
        continue;
      }
      if (i_ >= s_.size()) return false;
      const char e = s_[i_++];
      if (e == '"' || e == '\\' || e == '/') {
        *out += e;
      } else if (e == 'b') {
        *out += '\b';
      } else if (e == 'f') {
        *out += '\f';
      } else if (e == 'n') {
        *out += '\n';
      } else if (e == 'r') {
        *out += '\r';
      } else if (e == 't') {
        *out += '\t';
      } else if (e == 'u') {
        unsigned code = 0;
        if (!Hex4(&code)) return false;
        if (code >= 0xD800u && code <= 0xDBFFu) {  // a high surrogate needs its low one
          unsigned low = 0;
          if (!Take('\\') || !Take('u') || !Hex4(&low) || low < 0xDC00u || low > 0xDFFFu) return false;
          code = 0x10000u + ((code - 0xD800u) << 10) + (low - 0xDC00u);
        } else if (code >= 0xDC00u && code <= 0xDFFFu) {
          return false;
        }
        Utf8(code, out);
      } else {
        return false;
      }
    }
    return false;  // no closing quote
  }
  bool Digits() {
    const std::size_t start = i_;
    while (i_ < s_.size() && s_[i_] >= '0' && s_[i_] <= '9') ++i_;
    return i_ > start;
  }
  // -?(0|[1-9][0-9]*)(.[0-9]+)?([eE][+-]?[0-9]+)?
  bool Number() {
    Take('-');
    if (Take('0')) {
      // nothing more in the integer part
    } else if (i_ < s_.size() && s_[i_] >= '1' && s_[i_] <= '9') {
      Digits();
    } else {
      return false;
    }
    if (Take('.') && !Digits()) return false;
    if (i_ < s_.size() && (s_[i_] == 'e' || s_[i_] == 'E')) {
      ++i_;
      if (!Take('+')) Take('-');
      if (!Digits()) return false;
    }
    return true;
  }
  bool Literal(const char* word) {
    const std::size_t length = std::strlen(word);
    if (s_.compare(i_, length, word) != 0) return false;
    i_ += length;
    return true;
  }
  bool Value(int depth) {
    if (i_ >= s_.size()) return false;
    const char c = s_[i_];
    std::string ignored;
    if (c == '"') return String(&ignored);
    if (c == '{') return ObjectValue(nullptr, depth + 1);
    if (c == '[') return Array(depth + 1);
    if (c == 't') return Literal("true");
    if (c == 'f') return Literal("false");
    if (c == 'n') return Literal("null");
    return Number();
  }
  // An object; with `strings`, its members whose value is a string are kept.
  bool ObjectValue(std::map<std::string, std::string>* strings, int depth) {
    if (depth > kDeepestJson || !Take('{')) return false;
    Blank();
    if (Take('}')) return true;
    while (true) {
      Blank();
      std::string key;
      if (!String(&key)) return false;
      Blank();
      if (!Take(':')) return false;
      Blank();
      if (strings != nullptr && i_ < s_.size() && s_[i_] == '"') {
        std::string value;
        if (!String(&value)) return false;
        (*strings)[key] = value;
      } else if (!Value(depth)) {
        return false;
      }
      Blank();
      if (Take('}')) return true;
      if (!Take(',')) return false;
    }
  }
  bool Array(int depth) {
    if (depth > kDeepestJson || !Take('[')) return false;
    Blank();
    if (Take(']')) return true;
    while (true) {
      Blank();
      if (!Value(depth)) return false;
      Blank();
      if (Take(']')) return true;
      if (!Take(',')) return false;
    }
  }

  const std::string s_;
  std::size_t i_ = 0;
};

// The counts of one rows file (see "Rows for the nightly").  `known` is
// false when the file does not exist (no counts are given then) or when a
// line of it is not a row (`problem` says which).
struct RowCounts {
  bool known = false;
  int total = 0;   // rows that are not DIAGNOSTIC
  int failed = 0;  // rows that are FAIL or ERROR
  std::string problem;
};

RowCounts CountRows(const std::string& path) {
  RowCounts counts;
  struct stat info;
  if (stat(path.c_str(), &info) != 0) return counts;  // the test wrote no rows file
  std::string content;
  if (!ReadFile(path, &content)) {
    counts.problem = "the rows file " + path + " cannot be read";
    return counts;
  }
  std::istringstream in(content);
  std::string line;
  int number = 0;
  while (std::getline(in, line)) {
    ++number;
    if (Trim(line).empty()) continue;
    std::map<std::string, std::string> members;
    if (!JsonLine(line).Object(&members) || !members.count("status")) {
      counts.problem = "line " + std::to_string(number) + " of the rows file " + path + " is not a row (a JSON object with a status)";
      return counts;
    }
    const std::string& status = members["status"];
    if (status == "DIAGNOSTIC") continue;
    ++counts.total;
    if (status == "FAIL" || status == "ERROR") ++counts.failed;
  }
  counts.known = true;
  return counts;
}

// One row for the nightly, as one JSON line.  `seconds` < 0: no duration;
// a stage or a log that is empty is left out.
std::string ResultLine(const std::string& test, const std::string& status, const std::string& stage, const std::string& reason, double seconds,
                       const RowCounts& counts, const std::string& log) {
  std::string line = "{\"test\": " + JsonString(test) + ", \"status\": " + JsonString(status);
  if (!stage.empty()) line += ", \"stage\": " + JsonString(stage);
  line += ", \"reason\": " + JsonString(reason);
  if (seconds >= 0.0) {
    char text[32];
    std::snprintf(text, sizeof text, "%.2f", seconds);
    line += std::string(", \"duration_s\": ") + text;
  }
  if (counts.known) line += ", \"cases_total\": " + std::to_string(counts.total) + ", \"cases_failed\": " + std::to_string(counts.failed);
  if (!log.empty()) line += ", \"log\": " + JsonString(log);
  return line + "}\n";
}

// The rows that the inventory of `group` records as LIMITATION or FAIL, one
// line each (see "Rows for the nightly").  Nothing for a group whose receipt
// was not written by this run.  Returns the lines.
std::vector<std::string> RecordedRows(const std::string& prefix, const std::string& group, const std::string& build, const std::string& source,
                                      std::time_t run_start) {
  std::vector<std::string> lines;
  const RowCounts none{};
  const std::string current = build + "/results/" + group + "/current";
  const std::string receipt = current + "/receipt.txt";
  struct stat info;
  if (stat(receipt.c_str(), &info) != 0 || info.st_mtime < run_start) return lines;
  const std::string about = prefix + group + ": recorded rows";
  std::string text;
  if (!ReadFile(receipt, &text)) {
    lines.push_back(ResultLine(about, "FAILED", "check", "error: the receipt " + receipt + " cannot be read", -1.0, none, ""));
    return lines;
  }
  // The first line: "receipt group_dir=<dir> inventory=<path> rows=<n> ...".
  const std::string first = text.substr(0, text.find('\n'));
  const std::size_t key = first.find(" inventory=");
  if (key == std::string::npos) {
    lines.push_back(ResultLine(about, "FAILED", "check", "error: the receipt " + receipt + " names no inventory", -1.0, none, receipt));
    return lines;
  }
  const std::size_t from = key + std::strlen(" inventory=");
  const std::size_t to = first.find(" rows=", from);
  const std::string inventory = first.substr(from, to == std::string::npos ? std::string::npos : to - from);
  std::string inventory_text;
  if (inventory.empty() || !ReadFile(inventory, &inventory_text)) {
    lines.push_back(ResultLine(about, "FAILED", "check", "error: the inventory " + inventory + " that the receipt names cannot be read", -1.0, none, receipt));
    return lines;
  }
  const std::string shown = inventory.compare(0, source.size() + 1, source + "/") == 0 ? inventory.substr(source.size() + 1) : inventory;

  // The recorded rows: "<row> LIMITATION" and "<row> FAIL" (a '#' begins a comment).
  struct Recorded {
    std::string row, kind;
    int line;
  };
  std::vector<Recorded> recorded;
  {
    std::istringstream in(inventory_text);
    std::string line;
    int number = 0;
    while (std::getline(in, line)) {
      ++number;
      const std::vector<std::string> words = Words(line.substr(0, line.find('#')));
      if (words.size() == 2 && (words[1] == "LIMITATION" || words[1] == "FAIL")) recorded.push_back(Recorded{words[0], words[1], number});
    }
  }
  if (recorded.empty()) return lines;

  // The statuses of the rows of the group: every *.jsonl file of rows/.
  std::map<std::string, std::vector<std::string>> statuses;
  std::string problem;
  const std::string rows_directory = current + "/rows";
  std::vector<std::string> files;
  if (DIR* directory = opendir(rows_directory.c_str())) {
    while (const struct dirent* entry = readdir(directory)) {
      const std::string name = entry->d_name;
      if (name.size() > 6 && name.compare(name.size() - 6, 6, ".jsonl") == 0) files.push_back(name);
    }
    closedir(directory);
  } else {
    problem = "the rows directory " + rows_directory + " cannot be read";
  }
  std::sort(files.begin(), files.end());
  for (const std::string& name : files) {
    if (!problem.empty()) break;
    std::string content;
    if (!ReadFile(rows_directory + "/" + name, &content)) {
      problem = "the rows file " + rows_directory + "/" + name + " cannot be read";
      break;
    }
    std::istringstream in(content);
    std::string line;
    int number = 0;
    while (std::getline(in, line)) {
      ++number;
      if (Trim(line).empty()) continue;
      std::map<std::string, std::string> members;
      if (!JsonLine(line).Object(&members) || !members.count("name") || !members.count("status")) {
        problem = "line " + std::to_string(number) + " of the rows file " + rows_directory + "/" + name + " is not a row";
        break;
      }
      statuses[members["name"]].push_back(members["status"]);
    }
  }

  for (const Recorded& r : recorded) {
    const std::string test = prefix + group + ": " + r.row;
    const std::string where = " (" + shown + ", line " + std::to_string(r.line) + ")";
    const std::string what = r.kind == "LIMITATION" ? "accepted limitation, recorded as FAIL" : "the inventory requires FAIL";
    if (!problem.empty()) {
      lines.push_back(ResultLine(test, "FAILED", "check", "error: " + problem + "; " + what + where, -1.0, none, receipt));
      continue;
    }
    const auto found = statuses.find(r.row);
    if (found == statuses.end()) {
      lines.push_back(ResultLine(test, "FAILED", "check", "error: no row of this name was written; " + what + where, -1.0, none, receipt));
    } else if (found->second.size() != 1) {
      lines.push_back(ResultLine(test, "FAILED", "check",
                                 "error: the row was written " + std::to_string(found->second.size()) + " times; " + what + where, -1.0, none, receipt));
    } else if (found->second[0] == "FAIL") {
      lines.push_back(ResultLine(test, "FAILED", "check", what + where, -1.0, none, receipt));
    } else if (found->second[0] == "PASS") {
      lines.push_back(ResultLine(test, "PASS", "", "the row is PASS, but it is recorded as FAIL" + where + "; the receipt reports the change", -1.0, none, receipt));
    } else {
      lines.push_back(ResultLine(test, "FAILED", "check", "the row is " + found->second[0] + "; " + what + where, -1.0, none, receipt));
    }
  }
  return lines;
}

// ---------------------------------------------------------------------------
// Running
// ---------------------------------------------------------------------------
using Clock = std::chrono::steady_clock;

enum class State { kNotInRun, kWaiting, kRunning, kEnded };

struct Slot {
  State state = State::kNotInRun;
  std::string status;        // PASSED, FAILED, TIMEOUT, NOT RUN, INTERRUPTED
  std::string detail;
  std::string stage;         // of a status other than PASSED, for --results: run or check
  int exit_status = -1;      // -1: none (not started, or ended by a signal)
  double seconds = 0.0;
  pid_t pid = -1;
  Clock::time_point started;
  bool over_limit = false;       // SIGTERM was sent because of the limit
  bool interrupted = false;      // SIGTERM was sent because the runner was told to stop
  bool forced = false;           // SIGKILL was sent
  Clock::time_point asked_to_end;
  std::string log;               // standard output (and standard error unless split)
  std::string error_log;         // standard error, only for a test with `output-has`
};

double SecondsSince(const Clock::time_point& start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

// Sends `signal_number` to the test and to the processes it started (its
// process group).
void Signal(const Slot& slot, int signal_number) {
  if (slot.pid <= 0) return;
  if (kill(-slot.pid, signal_number) != 0) kill(slot.pid, signal_number);
}

// Starts a test.  Returns false, with `why`, when the program could not be
// started; nothing of the test is left running then.
bool Start(const Test& t, Slot* slot, const std::string& logs, std::string* why) {
  slot->log = logs + "/" + t.name + ".log";
  slot->error_log = t.has_text ? logs + "/" + t.name + ".stderr.log" : std::string();
  // O_EXCL: a log of this run directory is never written twice.
  const int out = open(slot->log.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_APPEND, 0666);
  if (out < 0) {
    *why = "cannot create " + slot->log + ": " + std::strerror(errno);
    return false;
  }
  int err = out;
  if (t.has_text) {
    err = open(slot->error_log.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_APPEND, 0666);
    if (err < 0) {
      *why = "cannot create " + slot->error_log + ": " + std::strerror(errno);
      close(out);
      return false;
    }
  }
  // A pipe that the exec closes by itself: when the child cannot enter the
  // directory or start the program it writes the stage and errno here, so
  // that this failure is told apart from an exit status of the program.
  int report[2];
  if (pipe(report) != 0 || fcntl(report[1], F_SETFD, FD_CLOEXEC) != 0) {
    *why = std::string("cannot make a pipe: ") + std::strerror(errno);
    close(out);
    if (err != out) close(err);
    return false;
  }
  std::vector<char*> argv;
  for (const std::string& word : t.command) argv.push_back(const_cast<char*>(word.c_str()));
  argv.push_back(nullptr);

  std::fflush(nullptr);
  const pid_t pid = fork();
  if (pid < 0) {
    *why = std::string("cannot fork: ") + std::strerror(errno);
    close(out);
    if (err != out) close(err);
    close(report[0]);
    close(report[1]);
    return false;
  }
  if (pid == 0) {
    // The child.  Only async-signal-safe calls from here to the exec.
    close(report[0]);
    setpgid(0, 0);  // a process group of its own, so that the limit ends the whole test
    int stage = 1;
    const int null_input = open("/dev/null", O_RDONLY);
    if (null_input >= 0 && dup2(null_input, 0) >= 0 && dup2(out, 1) >= 0 && dup2(err, 2) >= 0) {
      stage = 2;
      if (chdir(t.directory.c_str()) == 0) {
        stage = 3;
        close(out);
        if (err != out) close(err);
        close(null_input);
        execvp(argv[0], argv.data());
      }
    }
    const int failure[2] = {stage, errno};
    const ssize_t written = write(report[1], failure, sizeof failure);
    (void)written;
    _exit(127);
  }
  // The runner.
  setpgid(pid, pid);  // also here: whichever of the two runs first, the group exists before a signal is sent
  close(report[1]);
  close(out);
  if (err != out) close(err);
  int failure[2] = {0, 0};
  ssize_t got;
  do {
    got = read(report[0], failure, sizeof failure);
  } while (got < 0 && errno == EINTR);
  close(report[0]);
  if (got > 0) {
    int ignored;
    while (waitpid(pid, &ignored, 0) < 0 && errno == EINTR) {
    }
    const char* what = failure[0] == 1 ? "cannot set up the output of the test" : failure[0] == 2 ? "cannot enter the directory " : "cannot start ";
    *why = std::string(what) + (failure[0] == 2 ? t.directory : failure[0] == 3 ? t.command[0] : std::string()) + ": " + std::strerror(failure[1]);
    return false;
  }
  slot->pid = pid;
  slot->started = Clock::now();
  slot->state = State::kRunning;
  return true;
}

// The verdict of a test that has ended; `wait_status` is from waitpid.
void Judge(const Test& t, Slot* slot, int wait_status) {
  slot->seconds = SecondsSince(slot->started);
  slot->state = State::kEnded;
  if (WIFEXITED(wait_status)) slot->exit_status = WEXITSTATUS(wait_status);
  slot->stage = "run";  // a test that did not end by itself
  if (slot->interrupted) {
    slot->status = "INTERRUPTED";
    slot->detail = "the runner was told to stop";
    return;
  }
  if (slot->over_limit) {
    slot->status = "TIMEOUT";
    slot->detail = "over the limit of " + std::to_string(t.limit_seconds) + " s; stopped" + (slot->forced ? " by force" : "");
    return;
  }
  if (WIFSIGNALED(wait_status)) {
    slot->status = "FAILED";
    slot->detail = "ended by signal " + std::to_string(WTERMSIG(wait_status));
    return;
  }
  if (!WIFEXITED(wait_status)) {
    slot->status = "FAILED";
    slot->detail = "ended in an unknown way";
    return;
  }
  slot->stage = "check";  // it ended by itself; what follows judges its result
  if (!t.any_exit && slot->exit_status != t.exit_status) {
    slot->status = "FAILED";
    slot->detail = "exit status " + std::to_string(slot->exit_status) + ", required " + std::to_string(t.exit_status);
    return;
  }
  if (t.has_text) {
    std::string output, errors;
    if (!ReadFile(slot->log, &output) || !ReadFile(slot->error_log, &errors)) {
      slot->status = "FAILED";
      slot->detail = "the output of the test cannot be read";
      return;
    }
    if ((output + errors).find(t.text) == std::string::npos) {
      slot->status = "FAILED";
      slot->detail = "the output does not hold the text \"" + t.text + "\"";
      return;
    }
  }
  slot->stage.clear();
  slot->status = "PASSED";
}

std::string UtcNow(const char* format) {
  const std::time_t now = std::time(nullptr);
  struct tm parts;
  gmtime_r(&now, &parts);
  char text[64];
  std::strftime(text, sizeof text, format, &parts);
  return text;
}

void PrintLogTail(const std::string& path) {
  if (path.empty()) return;
  std::string content;
  if (!ReadFile(path, &content)) return;
  const std::size_t from = content.size() > kLogTailBytes ? content.size() - kLogTailBytes : 0;
  std::printf("---- %s%s\n%s%s---- end\n", path.c_str(), from ? " (the end of it)" : "", content.substr(from).c_str(),
              (!content.empty() && content.back() != '\n') ? "\n" : "");
}

struct Options {
  std::string build, source, table, record, out, tier, results, results_label;
  std::map<std::string, std::string> set;
  std::vector<std::string> groups, tests;
  int jobs = 1;
  bool output_on_failure = false;
  bool list = false;
  bool list_json = false;
  bool help = false;
};

// Runs the tests of the steps, one step after another (one step without
// --tier).  `step_names` holds the names of the steps (empty without a tier).
// Returns the exit status of the runner.
int RunTests(const Table& table, const Order& order, const std::vector<std::vector<bool>>& steps, const std::vector<std::string>& step_names,
             const Options& options, const std::map<std::string, std::string>& fixed, const std::string& command_line) {
  const int n = static_cast<int>(table.tests.size());
  std::vector<bool> in_run(n, false);
  for (const std::vector<bool>& step : steps)
    for (int i = 0; i < n; ++i)
      if (step[i]) in_run[i] = true;
  int total = 0;
  for (int i = 0; i < n; ++i) total += in_run[i] ? 1 : 0;

  // The directories that the tests write into (the `directory` lines of the
  // table).  They are made first, so that a failure here leaves nothing.
  for (const std::string& directory : table.directories)
    if (!MakeDirectories(directory)) Stop("cannot make the directory " + directory + ", which the table names: " + std::strerror(errno));

  // The directory of this run.  It must be new.
  if (!MakeDirectories(options.out)) Stop("cannot make the directory " + options.out + ": " + std::strerror(errno));
  const std::string run_directory = options.out + "/run-" + UtcNow("%Y%m%dT%H%M%SZ") + "-" + std::to_string(static_cast<long>(getpid()));
  if (mkdir(run_directory.c_str(), 0777) != 0) Stop("cannot make the run directory " + run_directory + ": " + std::strerror(errno));
  const std::string logs = run_directory + "/logs";
  if (mkdir(logs.c_str(), 0777) != 0) Stop("cannot make " + logs + ": " + std::strerror(errno));
  // The table of the tests is written line by line as the tests end, so that
  // a run that is cut short still leaves a record.  O_CLOEXEC: the tests do
  // not inherit this file.
  const std::string rows_path = run_directory + "/tests.tsv";
  const int rows_descriptor = open(rows_path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_APPEND | O_CLOEXEC, 0666);
  FILE* rows = rows_descriptor >= 0 ? fdopen(rows_descriptor, "a") : nullptr;
  if (rows == nullptr) Stop("cannot write " + rows_path + ": " + std::strerror(errno));
  std::fputs("sequence\tname\tgroup\tstatus\tdetail\texit\tseconds\tlog\n", rows);
  std::fflush(rows);
  // The file of the rows for the nightly (--results).  It is made before any
  // test starts, so that a file that exists already stops the runner with
  // nothing run; it is filled when the run has ended.
  FILE* results = nullptr;
  if (!options.results.empty()) {
    const int descriptor = open(options.results.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0666);
    if (descriptor < 0)
      Stop("cannot make the file " + options.results + " for --results: " +
           (errno == EEXIST ? std::string("it exists already, and it is never replaced") : std::string(std::strerror(errno))));
    results = fdopen(descriptor, "w");
    if (results == nullptr) Stop("cannot write " + options.results + ": " + std::strerror(errno));
  }
  const std::string started_utc = UtcNow("%Y-%m-%dT%H:%M:%SZ");
  const std::time_t run_start = std::time(nullptr);

  std::vector<Slot> slots(n);  // every test starts as kNotInRun; a step makes its own tests kWaiting

  // A signal that was ignored when the runner was started stays ignored (a
  // runner under nohup is not stopped by the hang-up of its terminal).
  struct sigaction action;
  std::memset(&action, 0, sizeof action);
  action.sa_handler = OnStopSignal;
  sigemptyset(&action.sa_mask);
  for (const int signal_number : {SIGINT, SIGTERM, SIGHUP}) {
    struct sigaction present;
    if (sigaction(signal_number, nullptr, &present) == 0 && present.sa_handler == SIG_IGN) continue;
    sigaction(signal_number, &action, nullptr);
  }

  // Two counts of what runs.  `running` is the number of tests; it answers
  // "does anything run?".  `places` is the sum of their `processes`; it is
  // what --jobs limits.  In a table without that key the two are equal.
  int ended = 0, running = 0, places = 0;
  bool stopping = false;
  std::map<std::string, int> counts;
  std::vector<int> end_order;  // the tests in the order in which they ended
  const auto record = [&](int i) {
    const Test& t = table.tests[i];
    const Slot& s = slots[i];
    ++ended;
    ++counts[s.status];
    end_order.push_back(i);
    char seconds[32];
    std::snprintf(seconds, sizeof seconds, "%.2f", s.seconds);
    std::fprintf(rows, "%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", ended, t.name.c_str(), t.group.c_str(), s.status.c_str(), s.detail.c_str(),
                 s.exit_status >= 0 ? std::to_string(s.exit_status).c_str() : "-", seconds, s.log.empty() ? "-" : s.log.c_str());
    std::fflush(rows);
    std::printf("[%3d/%d] %-11s %-52s %9s s%s%s\n", ended, total, s.status.c_str(), t.name.c_str(), seconds, s.detail.empty() ? "" : "  ",
                s.detail.c_str());
    if (options.output_on_failure && s.status != "PASSED") {
      PrintLogTail(s.log);
      PrintLogTail(s.error_log);
    }
    std::fflush(stdout);
  };
  // Closes a test that never starts.
  const auto close_unstarted = [&](int i, const std::string& detail) {
    Slot& s = slots[i];
    s.state = State::kEnded;
    s.status = "NOT RUN";
    s.detail = detail;
    s.stage = "run";
    record(i);
  };

  for (std::size_t k = 0; k < steps.size(); ++k) {
    const std::vector<bool>& in_step = steps[k];
    int step_total = 0;
    for (int i = 0; i < n; ++i) step_total += in_step[i] ? 1 : 0;
    if (!step_names[k].empty()) {
      std::printf("step %s: %d tests\n", step_names[k].c_str(), step_total);
      std::fflush(stdout);
    }
    if (step_total == 0) continue;
    if (stopping) {
      // The runner was told to stop during an earlier step.
      for (int i = 0; i < n; ++i)
        if (in_step[i]) close_unstarted(i, "the runner was told to stop");
      continue;
    }
    for (int i = 0; i < n; ++i)
      if (in_step[i]) slots[i].state = State::kWaiting;

    while (true) {
      int step_ended = 0;
      for (int i = 0; i < n; ++i) step_ended += (in_step[i] && slots[i].state == State::kEnded) ? 1 : 0;
      if (step_ended == step_total) break;
      bool changed = false;

      // 1. Tests that have ended.
      for (int i = 0; i < n; ++i) {
        Slot& s = slots[i];
        if (s.state != State::kRunning) continue;
        int wait_status = 0;
        const pid_t got = waitpid(s.pid, &wait_status, WNOHANG);
        if (got == 0 || (got < 0 && errno == EINTR)) continue;
        if (got < 0) {
          s.state = State::kEnded;
          s.status = "FAILED";
          s.detail = std::string("the test was lost: ") + std::strerror(errno);
          s.stage = "run";
          s.seconds = SecondsSince(s.started);
        } else {
          // A test that was stopped may leave processes that did not end at
          // the request (SIGTERM).  Its program has ended; what is left of its
          // process group is ended by force, so that nothing of a stopped test
          // keeps running.  When nothing is left the call fails, which is fine.
          if (s.over_limit || s.interrupted) kill(-s.pid, SIGKILL);
          Judge(table.tests[i], &s, wait_status);
        }
        --running;
        places -= table.tests[i].processes;
        record(i);
        changed = true;
      }

      // 2. A request to stop the runner: end what runs, start nothing more.
      if (g_stop_signal != 0 && !stopping) {
        stopping = true;
        std::printf("signal %d: stopping the tests that run\n", static_cast<int>(g_stop_signal));
        for (int i = 0; i < n; ++i) {
          Slot& s = slots[i];
          if (s.state == State::kRunning && !s.over_limit) {
            s.interrupted = true;
            s.asked_to_end = Clock::now();
            Signal(s, SIGTERM);
          } else if (s.state == State::kWaiting) {
            close_unstarted(i, "the runner was told to stop");
          }
        }
        changed = true;
      }

      // 3. Time limits, and the forced end of a test that does not end.
      for (int i = 0; i < n; ++i) {
        Slot& s = slots[i];
        if (s.state != State::kRunning) continue;
        if (!s.over_limit && !s.interrupted && SecondsSince(s.started) > static_cast<double>(table.tests[i].limit_seconds)) {
          s.over_limit = true;
          s.asked_to_end = Clock::now();
          Signal(s, SIGTERM);
        }
        if ((s.over_limit || s.interrupted) && !s.forced && SecondsSince(s.asked_to_end) > kGraceSeconds) {
          s.forced = true;
          Signal(s, SIGKILL);
        }
      }

      // 4. Tests that can start.
      // 4a. Which waiting tests are ready, in the order of the table; a test
      //     whose fixture was not set up is closed here.  A test that is not
      //     part of the run up to this step (another step will hold it, or no
      //     step does) is no predecessor; a test of an earlier step has ended.
      std::vector<int> ready_tests;
      for (int i = 0; i < n && !stopping; ++i) {
        Slot& s = slots[i];
        if (s.state != State::kWaiting) continue;
        bool ready = true;
        std::string failed_setup;
        for (const int j : order.waits_for[i]) {
          if (slots[j].state == State::kNotInRun) continue;
          if (slots[j].state != State::kEnded) {
            ready = false;
          } else if (order.must_pass[i].count(j) && slots[j].status != "PASSED" && failed_setup.empty()) {
            failed_setup = table.tests[j].name + " (" + slots[j].status + ")";
          }
        }
        if (!failed_setup.empty()) {
          // As CTest: a test whose fixture was not set up is not started.  It
          // does not wait for the other tests it would have waited for.
          close_unstarted(i, "a fixture it needs was not set up: " + failed_setup);
          changed = true;
        } else if (ready) {
          ready_tests.push_back(i);
        }
      }
      // 4b. A ready test that must run alone goes first: nothing else is
      //     started until it has run, so that it cannot be kept waiting for
      //     ever, and it starts only when nothing runs.  While a test that
      //     runs alone is running, nothing is started.
      bool alone_runs = false;
      for (int j = 0; j < n; ++j) alone_runs = alone_runs || (slots[j].state == State::kRunning && table.tests[j].alone);
      int first_alone = -1;
      for (const int i : ready_tests)
        if (table.tests[i].alone && first_alone < 0) first_alone = i;
      std::vector<int> to_start;
      if (alone_runs) {
        // nothing
      } else if (first_alone >= 0) {
        if (running == 0) to_start.push_back(first_alone);
      } else {
        to_start = ready_tests;
      }
      // 4c. The tests start in this order while there are free places.
      //     Why a waiting test blocks those behind it: the loop ends at the
      //     first test that does not fit, also when one behind it would fit.
      //     That one would take places the first one waits for, and others
      //     could follow it, so that a test that needs many places would start
      //     only after all the small ones.  As it is, the running tests end
      //     and their places become free for it.  The runner need not remember
      //     which test waits: every pass lists the ready tests anew in the
      //     order of the table, and the waiting one stands again before the
      //     tests behind it.
      //     Why a wide test starts at zero: a test that needs more places than
      //     --jobs never fits.  Without a rule of its own it would never start.
      //     It starts when nothing runs; `places` is then above --jobs until
      //     it has ended, so that nothing is started beside it.
      //     Point 5 rests on this: when nothing runs, `places` is 0, and a
      //     ready test either fits or is a wide one, so it is started.
      for (const int i : to_start) {
        const int needed = table.tests[i].processes;
        const bool fits = needed <= options.jobs - places;
        const bool too_wide = needed > options.jobs;
        if (!fits && !(too_wide && running == 0)) break;
        Slot& s = slots[i];
        std::string why;
        if (Start(table.tests[i], &s, logs, &why)) {
          ++running;
          places += needed;
        } else {
          s.state = State::kEnded;
          s.status = "FAILED";
          s.detail = why;
          s.stage = "run";
          record(i);
        }
        changed = true;
      }

      // 5. Nothing runs and nothing can start: the table holds a circle.
      if (!changed && running == 0) {
        for (int i = 0; i < n; ++i)
          if (slots[i].state == State::kWaiting) close_unstarted(i, "it waits for a test that waits for it (a circle in the table)");
        changed = true;
      }
      if (!changed) {
        struct timespec pause = {0, kIdleNanoseconds};
        nanosleep(&pause, nullptr);
      }
    }
  }

  std::fclose(rows);
  const int passed = counts["PASSED"];
  const bool all_passed = passed == total;
  std::ofstream summary((run_directory + "/summary.txt").c_str());
  summary << "runner: " << fixed.at("runner") << "\ncommand: " << command_line << "\ntable: " << table.path << "\nbuild: " << fixed.at("build")
          << "\nsource: " << fixed.at("source") << "\ndirectories of the table: " << table.directories.size() << "\njobs: " << options.jobs << "\nstarted: " << started_utc << "\nended: "
          << UtcNow("%Y-%m-%dT%H:%M:%SZ") << "\ntests: " << total << "\npassed: " << passed << "\nfailed: " << counts["FAILED"]
          << "\nover the time limit: " << counts["TIMEOUT"] << "\nnot run: " << counts["NOT RUN"] << "\ninterrupted: " << counts["INTERRUPTED"]
          << "\nresult: " << (all_passed ? "PASS" : "FAIL") << "\n";
  for (int i = 0; i < n; ++i)
    if (in_run[i] && slots[i].status != "PASSED") summary << "not passed: " << table.tests[i].name << " (" << slots[i].status << ")\n";
  if (!options.tier.empty()) {
    summary << "tier: " << options.tier << "\n";
    for (std::size_t k = 0; k < steps.size(); ++k)
      summary << "step " << step_names[k] << ": " << std::count(steps[k].begin(), steps[k].end(), true) << " tests\n";
  }

  // The rows for the nightly.
  if (results != nullptr) {
    const std::string prefix = options.results_label.empty() ? std::string() : options.results_label + "/";
    const std::string build = fixed.at("build");
    int written = 0;
    for (const int i : end_order) {
      const Test& t = table.tests[i];
      const Slot& s = slots[i];
      RowCounts row_counts;
      if (t.name.compare(0, t.group.size() + 1, t.group + ".") == 0)
        row_counts = CountRows(build + "/results/" + t.group + "/current/rows/" + t.name.substr(t.group.size() + 1) + ".jsonl");
      std::string reason;
      if (s.status != "PASSED") {
        reason = (s.stage == "run" ? "error: " : "") + s.status + ": " + s.detail;
        if (row_counts.known && row_counts.failed > 0)
          reason += "; rows FAIL or ERROR: " + std::to_string(row_counts.failed) + " of " + std::to_string(row_counts.total);
      }
      if (!row_counts.problem.empty()) reason += (reason.empty() ? "" : "; ") + row_counts.problem;
      const std::string status = s.status == "PASSED" ? "PASS" : "FAILED";
      const std::string stage = s.status == "PASSED" ? std::string() : (s.stage.empty() ? std::string("run") : s.stage);
      std::fputs(ResultLine(prefix + t.name, status, stage, reason, s.status == "NOT RUN" ? -1.0 : s.seconds, row_counts, s.log).c_str(), results);
      ++written;
    }
    // The recorded rows, group by group in the order of the table.
    std::vector<std::string> groups;
    for (int i = 0; i < n; ++i)
      if (in_run[i] && std::find(groups.begin(), groups.end(), table.tests[i].group) == groups.end()) groups.push_back(table.tests[i].group);
    for (const std::string& group : groups) {
      for (const std::string& line : RecordedRows(prefix, group, build, fixed.at("source"), run_start)) {
        std::fputs(line.c_str(), results);
        ++written;
      }
    }
    const bool write_failed = std::ferror(results) != 0;
    if (std::fclose(results) != 0 || write_failed) {
      std::fprintf(stderr, "amps: cannot write the file %s of --results\n", options.results.c_str());
      summary << "rows for the nightly: NOT WRITTEN to " << options.results << "\n";
      summary.close();
      return kExitUnusable;
    }
    summary << "rows for the nightly: " << written << " in " << options.results << "\n";
    std::printf("rows for the nightly: %d in %s\n", written, options.results.c_str());
  }
  summary.close();

  std::printf("\n%d tests: %d passed, %d failed, %d over the time limit, %d not run%s\n", total, passed, counts["FAILED"], counts["TIMEOUT"],
              counts["NOT RUN"], counts["INTERRUPTED"] ? (", " + std::to_string(counts["INTERRUPTED"]) + " interrupted").c_str() : "");
  for (int i = 0; i < n; ++i)
    if (in_run[i] && slots[i].status != "PASSED") std::printf("  not passed: %s (%s)\n", table.tests[i].name.c_str(), slots[i].status.c_str());
  std::printf("records: %s\n", run_directory.c_str());
  return all_passed ? kExitPass : kExitTestFailed;
}

// ---------------------------------------------------------------------------
// Command line
// ---------------------------------------------------------------------------
const char* const kUsage =
    "usage: amps [--build <build directory>] [--source DIR] [--table FILE] [--record FILE]\n"
    "            [--set NAME=VALUE]... [--group NAME]... [--test NAME]... | [--tier NAME]\n"
    "            [--jobs N] [--out DIR] [--results FILE [--results-label NAME]]\n"
    "            [--output-on-failure] [--list | --list-json]\n"
    "Runs the stand-alone tests of the axisymmetric MHD library that the library's\n"
    "test table lists, on a build made by the library's makefile.  Without --build\n"
    "the build is build/main/axisymmetric_mhd below the current directory (the tree\n"
    "of `make amps` of the test application).  --tier runs the steps of a tier of\n"
    "the table one after another; --results writes the rows of the AMPS nightly.\n"
    "Exit status: 0 every test passed; 1 a test did not pass; 2 unusable command line,\n"
    "table, build record or file of --results; 3 no test selected.\n";

Options ParseOptions(int argc, char** argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string word = argv[i];
    const auto value = [&]() -> std::string {
      if (i + 1 >= argc) Stop(word + " needs a value");
      return argv[++i];
    };
    if (word == "--build") {
      options.build = value();
    } else if (word == "--source") {
      options.source = value();
    } else if (word == "--table") {
      options.table = value();
    } else if (word == "--record") {
      options.record = value();
    } else if (word == "--out") {
      options.out = value();
    } else if (word == "--group") {
      options.groups.push_back(value());
    } else if (word == "--test") {
      options.tests.push_back(value());
    } else if (word == "--tier") {
      if (!options.tier.empty()) Stop("--tier may be given once");
      options.tier = value();
    } else if (word == "--results") {
      if (!options.results.empty()) Stop("--results may be given once");
      options.results = value();
    } else if (word == "--results-label") {
      if (!options.results_label.empty()) Stop("--results-label may be given once");
      options.results_label = value();
    } else if (word == "--set") {
      const std::string pair = value();
      const std::size_t equal = pair.find('=');
      if (equal == std::string::npos || equal == 0) Stop("--set needs NAME=VALUE");
      options.set[pair.substr(0, equal)] = pair.substr(equal + 1);
    } else if (word == "--jobs") {
      const std::string text = value();
      char* end = nullptr;
      const long jobs = std::strtol(text.c_str(), &end, 10);
      if (*end != '\0' || jobs < 1 || jobs > kMostPlaces) Stop("--jobs needs a whole number from 1 to " + std::to_string(kMostPlaces));
      options.jobs = static_cast<int>(jobs);
    } else if (word == "--output-on-failure") {
      options.output_on_failure = true;
    } else if (word == "--list") {
      options.list = true;
    } else if (word == "--list-json") {
      options.list_json = true;
    } else if (word == "--help" || word == "-h") {
      options.help = true;
    } else {
      Stop("unknown option " + word);
    }
  }
  return options;
}

// The path of this program, for the name {runner} of the table.
std::string RunnerPath(const char* argv0) {
  char buffer[4096];
  const ssize_t length = readlink("/proc/self/exe", buffer, sizeof buffer - 1);
  if (length > 0) return std::string(buffer, static_cast<std::size_t>(length));
  if (argv0 != nullptr && std::strchr(argv0, '/') != nullptr) {
    char resolved[4096];
    if (realpath(argv0, resolved) != nullptr) return resolved;
    return Absolute(argv0);
  }
  return std::string();  // not known; a table that uses {runner} then needs the runner started by its path
}

int Main(int argc, char** argv) {
  const Options given = ParseOptions(argc, argv);
  if (given.help) {
    std::fputs(kUsage, stdout);
    return kExitPass;
  }
  Options options = given;
  if (!options.tier.empty() && (!options.groups.empty() || !options.tests.empty())) Stop("--tier cannot be given together with --group or --test");
  if (!options.tier.empty() && !IsPlainName(options.tier)) Stop("--tier " + options.tier + ": not a name");
  if (!options.results_label.empty() && options.results.empty()) Stop("--results-label needs --results");
  if (!options.results_label.empty() && !IsPlainName(options.results_label))
    Stop("--results-label " + options.results_label + ": only letters, digits, '.', '_', '-', '+'");
  if (!options.results.empty()) options.results = Absolute(options.results);
  if (options.build.empty()) {
    // The default: the build of the test application below the current
    // directory (`make amps` from the AMPS root makes it).
    const std::string application_build = Absolute(kApplicationBuild);
    if (!IsDirectory(application_build))
      Stop("--build <build directory> is required: the default, " + application_build + " (the build that `make amps` of the test application makes), does not exist");
    options.build = application_build;
  }
  options.build = Absolute(options.build);
  if (!IsDirectory(options.build)) Stop("the build directory does not exist: " + options.build);
  if (options.record.empty()) options.record = options.build + "/identity/build_config.txt";
  const std::map<std::string, std::string> facts = ReadRecord(options.record);
  if (options.source.empty()) {
    const auto library = facts.find("library");
    if (library == facts.end()) Stop("the record of the build names no library, and --source is not given");
    options.source = library->second;
  }
  options.source = Absolute(options.source);
  if (!IsDirectory(options.source)) Stop("the library directory does not exist: " + options.source);
  if (options.table.empty()) options.table = options.source + "/tests/test_table.txt";
  options.table = Absolute(options.table);
  options.out = Absolute(options.out.empty() ? options.build + "/runner" : options.out);

  std::map<std::string, std::string> fixed;
  fixed["build"] = options.build;
  fixed["source"] = options.source;
  fixed["table"] = options.table;
  const std::string runner = RunnerPath(argc > 0 ? argv[0] : nullptr);
  if (!runner.empty()) fixed["runner"] = runner;
  for (const auto& item : fixed)
    if (facts.count(item.first)) Stop("the record of the build defines \"" + item.first + "\", a name the runner defines itself");

  const Table table = ReadTable(options.table, facts, options.set, fixed);
  const Order order = MakeOrder(table);
  // What runs: one step without --tier; the steps of the tier with it.
  std::vector<std::vector<bool>> steps;
  std::vector<std::string> step_names;
  bool tier_without_steps = false;
  if (options.tier.empty()) {
    steps.push_back(RunSet(table, order, options.groups, options.tests));
    step_names.push_back(std::string());
  } else {
    if (!table.every_tier.count(options.tier)) Stop("--tier " + options.tier + ": the table declares no tier of this name");
    const Tier* tier = nullptr;
    for (const Tier& candidate : table.tiers)
      if (candidate.name == options.tier) tier = &candidate;
    if (tier == nullptr) {
      tier_without_steps = true;  // its lines are all for other builds
    } else {
      steps = TierSteps(table, *tier);
      for (const Step& step : tier->steps) step_names.push_back(step.name);
    }
  }
  const std::vector<Listed> listing = Listing(steps, step_names);
  if (options.list_json) {
    ListJson(table, order, listing, options.tier, fixed, facts);
    return kExitPass;
  }
  if (options.list) {
    ListPlain(table, listing, options.build);
    return kExitPass;
  }
  if (listing.empty()) {
    std::fprintf(stderr, "amps: no test was selected%s\n",
                 tier_without_steps ? (" (the tier " + options.tier + " has no step in this build)").c_str() : "");
    return kExitNothingSelected;
  }
  if (!fixed.count("runner")) fixed["runner"] = "(unknown)";
  std::string command_line;
  for (int i = 0; i < argc; ++i) command_line += std::string(i ? " " : "") + argv[i];
  return RunTests(table, order, steps, step_names, options, fixed, command_line);
}

}  // namespace

int main(int argc, char** argv) {
  try {
    return Main(argc, argv);
  } catch (const Unusable& problem) {
    std::fprintf(stderr, "amps: %s\n", problem.text.c_str());
    return kExitUnusable;
  }
}
