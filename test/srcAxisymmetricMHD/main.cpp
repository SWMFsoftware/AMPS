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
//   amps --build <build directory> [options]
//     --build DIR          a build tree of the library's makefile (required)
//     --source DIR         the library; default: the line "library:" of the
//                          build's record
//     --table FILE         default: <source>/tests/test_table.txt
//     --record FILE        default: <build>/identity/build_config.txt
//     --set NAME=VALUE     gives a variable that the table declares another
//                          value, e.g. --set make=gmake (may be repeated)
//     --group NAME         select every test of this group (may be repeated)
//     --test NAME          select this test (may be repeated)
//                          Without --group and --test every test is selected.
//     --jobs N             run up to N tests at a time; default 1
//     --out DIR            where the run directory is made; default
//                          <build>/runner
//     --output-on-failure  print the end of the log of a test that failed
//     --list               print the selected tests in the form of `ctest -N`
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
//   exit                  the exit status the test must end with; default 0;
//                         `any` when the status is not judged.
//   output-has            a text that the output of the test must hold
//                         (standard output followed by standard error).
//   A test is PASSED only when it ended by itself within its limit, with the
//   required exit status, and its output holds the required text.
//
// Directories that the tests write into
//   The table names them in `directory` lines (CMake makes the same
//   directories when a build is configured).  The runner makes them, with
//   their parents, before it starts the first test of a run.  It makes none
//   when it only lists, and none outside the build tree.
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
//
// Exit status
//   0  every test of the run PASSED
//   1  at least one test is FAILED, TIMEOUT, NOT RUN or INTERRUPTED
//   2  wrong command line; the table or the build's record cannot be read
//      or is not consistent; the run directory cannot be made
//   3  no test was selected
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
// Pause of the scheduling loop when nothing changed, in nanoseconds (20 ms).
const long kIdleNanoseconds = 20000000L;
// Most bytes of a log printed with --output-on-failure.
const std::size_t kLogTailBytes = 65536;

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
  bool any_exit = false;             // `exit any`
  int exit_status = 0;               // the required exit status otherwise
  bool has_text = false;             // `output-has`
  std::string text;
  std::vector<std::string> command;  // program and arguments
  int line = 0;                      // of the `test` line, for messages
};

struct Table {
  std::string path;
  std::vector<Test> tests;                 // the tests of THIS build, in the order of the table
  std::set<std::string> every_test;        // every test the table declares, also those of other builds
  std::set<std::string> every_fixture;     // every fixture that some declared test sets up or cleans up
  std::map<std::string, std::string> variables;  // name -> value in use
  std::vector<std::string> directories;    // the `directory` lines of THIS build: absolute paths below the build tree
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
    const bool scalar = key == "group" || key == "dir" || key == "limit" || key == "alone" || key == "exit" || key == "output-has" || key == "run";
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

// ---------------------------------------------------------------------------
// Listings
// ---------------------------------------------------------------------------
// The form of `ctest -N`: "  Test #12: meridian.kernel".  A test of the
// library (tests/test_solar_scope.cpp) reads the listing of a build without
// the solar part in this form.
void ListPlain(const Table& table, const std::vector<bool>& in_run, const std::string& build) {
  std::printf("Test project %s\n", build.c_str());
  int count = 0;
  for (std::size_t i = 0; i < table.tests.size(); ++i) {
    if (!in_run[i]) continue;
    std::printf("  Test #%d: %s\n", ++count, table.tests[i].name.c_str());
  }
  std::printf("\nTotal Tests: %d\n", count);
}

void ListJson(const Table& table, const Order& order, const std::vector<bool>& in_run, const std::map<std::string, std::string>& fixed,
              const std::map<std::string, std::string>& facts) {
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
  std::printf("},\n  \"directories\": %s,\n  \"tests\": [\n", JsonList(table.directories).c_str());
  first = true;
  for (std::size_t i = 0; i < table.tests.size(); ++i) {
    if (!in_run[i]) continue;
    const Test& t = table.tests[i];
    std::vector<std::string> waits;
    for (const int j : order.waits_for[i]) waits.push_back(table.tests[j].name);
    std::printf("%s    {\"name\": %s, \"group\": %s, \"dir\": %s, \"limit_s\": %s,\n", first ? "" : ",\n", JsonString(t.name).c_str(),
                JsonString(t.group).c_str(), JsonString(t.directory).c_str(), t.limit_is_none ? "null" : std::to_string(t.limit_seconds).c_str());
    std::printf("     \"sets_up\": %s, \"needs\": %s, \"cleans_up\": %s,\n", JsonList(t.sets_up).c_str(), JsonList(t.needs).c_str(),
                JsonList(t.cleans_up).c_str());
    std::printf("     \"after\": %s, \"waits_for\": %s, \"alone\": %s,\n", JsonList(t.after).c_str(), JsonList(waits).c_str(),
                t.alone ? "true" : "false");
    std::printf("     \"exit\": %s, \"output_has\": %s,\n", t.any_exit ? "\"any\"" : std::to_string(t.exit_status).c_str(),
                t.has_text ? JsonString(t.text).c_str() : "null");
    std::printf("     \"command\": %s}", JsonList(t.command).c_str());
    first = false;
  }
  std::printf("\n  ]\n}\n");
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
  std::string build, source, table, record, out;
  std::map<std::string, std::string> set;
  std::vector<std::string> groups, tests;
  int jobs = 1;
  bool output_on_failure = false;
  bool list = false;
  bool list_json = false;
  bool help = false;
};

// Runs the tests of `in_run`.  Returns the exit status of the runner.
int RunTests(const Table& table, const Order& order, const std::vector<bool>& in_run, const Options& options,
             const std::map<std::string, std::string>& fixed, const std::string& command_line) {
  const int n = static_cast<int>(table.tests.size());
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
  const std::string started_utc = UtcNow("%Y-%m-%dT%H:%M:%SZ");

  std::vector<Slot> slots(n);
  for (int i = 0; i < n; ++i)
    if (in_run[i]) slots[i].state = State::kWaiting;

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

  int ended = 0, running = 0;
  bool stopping = false;
  std::map<std::string, int> counts;
  const auto record = [&](int i) {
    const Test& t = table.tests[i];
    const Slot& s = slots[i];
    ++ended;
    ++counts[s.status];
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

  while (ended < total) {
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
          s.state = State::kEnded;
          s.status = "NOT RUN";
          s.detail = "the runner was told to stop";
          record(i);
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
    //     whose fixture was not set up is closed here.
    std::vector<int> ready_tests;
    for (int i = 0; i < n && !stopping; ++i) {
      Slot& s = slots[i];
      if (s.state != State::kWaiting) continue;
      bool ready = true;
      std::string failed_setup;
      for (const int j : order.waits_for[i]) {
        if (!in_run[j]) continue;
        if (slots[j].state != State::kEnded) {
          ready = false;
        } else if (order.must_pass[i].count(j) && slots[j].status != "PASSED" && failed_setup.empty()) {
          failed_setup = table.tests[j].name + " (" + slots[j].status + ")";
        }
      }
      if (!failed_setup.empty()) {
        // As CTest: a test whose fixture was not set up is not started.  It
        // does not wait for the other tests it would have waited for.
        s.state = State::kEnded;
        s.status = "NOT RUN";
        s.detail = "a fixture it needs was not set up: " + failed_setup;
        record(i);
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
    for (const int i : to_start) {
      if (running >= options.jobs) break;
      Slot& s = slots[i];
      std::string why;
      if (Start(table.tests[i], &s, logs, &why)) {
        ++running;
      } else {
        s.state = State::kEnded;
        s.status = "FAILED";
        s.detail = why;
        record(i);
      }
      changed = true;
    }

    // 5. Nothing runs and nothing can start: the table holds a circle.
    if (!changed && running == 0 && ended < total) {
      for (int i = 0; i < n; ++i) {
        Slot& s = slots[i];
        if (s.state != State::kWaiting) continue;
        s.state = State::kEnded;
        s.status = "NOT RUN";
        s.detail = "it waits for a test that waits for it (a circle in the table)";
        record(i);
      }
    }
    if (!changed && ended < total) {
      struct timespec pause = {0, kIdleNanoseconds};
      nanosleep(&pause, nullptr);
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
    "usage: amps --build <build directory> [--source DIR] [--table FILE] [--record FILE]\n"
    "            [--set NAME=VALUE]... [--group NAME]... [--test NAME]... [--jobs N]\n"
    "            [--out DIR] [--output-on-failure] [--list | --list-json]\n"
    "Runs the stand-alone tests of the axisymmetric MHD library that the library's\n"
    "test table lists, on a build made by the library's makefile.\n"
    "Exit status: 0 every test passed; 1 a test did not pass; 2 unusable command line,\n"
    "table or build record; 3 no test selected.\n";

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
    } else if (word == "--set") {
      const std::string pair = value();
      const std::size_t equal = pair.find('=');
      if (equal == std::string::npos || equal == 0) Stop("--set needs NAME=VALUE");
      options.set[pair.substr(0, equal)] = pair.substr(equal + 1);
    } else if (word == "--jobs") {
      const std::string text = value();
      char* end = nullptr;
      const long jobs = std::strtol(text.c_str(), &end, 10);
      if (*end != '\0' || jobs < 1 || jobs > 1024) Stop("--jobs needs a whole number from 1 to 1024");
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
  if (options.build.empty()) Stop("--build <build directory> is required");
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
  const std::vector<bool> in_run = RunSet(table, order, options.groups, options.tests);
  if (options.list_json) {
    ListJson(table, order, in_run, fixed, facts);
    return kExitPass;
  }
  if (options.list) {
    ListPlain(table, in_run, options.build);
    return kExitPass;
  }
  if (std::find(in_run.begin(), in_run.end(), true) == in_run.end()) {
    std::fprintf(stderr, "amps: no test was selected\n");
    return kExitNothingSelected;
  }
  if (!fixed.count("runner")) fixed["runner"] = "(unknown)";
  std::string command_line;
  for (int i = 0; i < argc; ++i) command_line += std::string(i ? " " : "") + argv[i];
  return RunTests(table, order, in_run, options, fixed, command_line);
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
