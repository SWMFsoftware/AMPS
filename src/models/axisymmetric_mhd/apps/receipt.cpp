// apps/receipt.cpp -- amhd-receipt: run-directory setup and the mandatory
// per-group receipt check (proposal Appendix E2/E4).
//
//   amhd-receipt --begin --group-dir DIR
//       Archive an existing DIR as DIR/../run-<old token> (never overwrite),
//       then create DIR with a fresh random run token.
//   amhd-receipt --check --group-dir DIR --expected FILE
//       Compare the rows written in DIR/rows/*.jsonl during THIS run against
//       an independent expected inventory.  Nonzero exit for any missing,
//       duplicated, unexpected, blocked (SKIP), unsuccessful (status differs
//       from the inventory), stale (token differs) or rebuilt (executable
//       digest differs) row.  Writes DIR/receipt.txt.  The last line is
//       "RECEIPT PASS", "RECEIPT PASS WITH <n> ACCEPTED LIMITATION(S)" or
//       "RECEIPT FAIL"; accepted limitations are listed by name.
//   amhd-receipt --wrap NAME --group-dir DIR --group G -- CMD [ARGS...]
//       Run a unit-test executable that prints its own PASS/FAIL lines and
//       write ONE row named NAME from its exit status: 0 -> PASS, 1 -> FAIL,
//       anything else (crash, signal, usage error) -> ERROR.  The row carries
//       the wrapped executable's path and SHA-256, so the receipt detects a
//       rebuilt binary.
//   amhd-receipt --self-test --scratch DIR
//       Exercises the checker on synthetic infrastructure fixtures: a
//       complete set must be accepted; an omitted deep-mesh row, a stale
//       successful receipt, a changed executable digest, a FAIL row, a SKIP
//       row and a duplicated row must each be rejected.  An accepted
//       limitation must be reported as such, and is rejected when its row
//       passes, is missing or is blocked.
//
// Inventory format (one entry per line, '#' comments):
//   <row-name> <PASS|FAIL|DIAGNOSTIC>      the row must exist with that status
//   <row-name> LIMITATION                  an ACCEPTED LIMITATION: the row
//                                          must exist with status FAIL.  It
//                                          was removed from the mandatory set
//                                          by a versioned owner decision; it
//                                          stays FAIL on record and is listed
//                                          in the receipt, which then reads
//                                          "PASS WITH n ACCEPTED LIMITATION(S)"
//                                          and never a plain PASS.  If the row
//                                          stops failing the receipt FAILS,
//                                          so the inventory cannot go stale.
//   prefix <row-prefix> DIAGNOSTIC         any number of DIAGNOSTIC rows with
//                                          that prefix are allowed (matrix)
#include <dirent.h>
#include <limits.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/result_row.hpp"
#include "amps_mhd/sha256.hpp"

using namespace AMPS::MHD;

namespace {

// Minimal extraction of top-level string fields from one JSON row written by
// RowToJson (flat object; nested objects/arrays are skipped).  Rows are
// produced by this library only; anything unparsable is an error.
bool ExtractString(const std::string& line, const std::string& key, std::string& out) {
  const std::string pat = "\"" + key + "\":\"";
  const std::size_t p = line.find(pat);
  if (p == std::string::npos) return false;
  std::string v;
  for (std::size_t i = p + pat.size(); i < line.size(); ++i) {
    const char c = line[i];
    if (c == '\\' && i + 1 < line.size()) {
      const char n = line[++i];
      v += (n == 'n') ? '\n' : (n == 't') ? '\t' : n;
      continue;
    }
    if (c == '"') {
      out = v;
      return true;
    }
    v += c;
  }
  return false;
}

std::string ReadFile(const std::string& path, bool& ok) {
  std::ifstream in(path, std::ios::binary);
  ok = static_cast<bool>(in);
  std::ostringstream ss;
  if (ok) ss << in.rdbuf();
  return ss.str();
}

std::string NewToken() {
  unsigned char b[16] = {0};
  std::FILE* f = std::fopen("/dev/urandom", "rb");
  const bool ok = f && std::fread(b, 1, sizeof b, f) == sizeof b;
  if (f) std::fclose(f);
  std::string seed(reinterpret_cast<char*>(b), sizeof b);
  if (!ok) seed += std::to_string(std::time(nullptr)) + std::to_string(::getpid());
  seed += std::to_string(std::time(nullptr));
  return Sha256Hex(seed).substr(0, 32);
}

bool IsDir(const std::string& p) {
  struct stat st;
  return ::stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

int Begin(const std::string& dir) {
  if (IsDir(dir)) {
    std::string old;
    std::ifstream t(dir + "/token");
    t >> old;
    if (old.empty()) old = "untokened";
    // Parent of the group directory, tolerating trailing slashes and a bare
    // relative name ("current" -> ".").
    std::string trimmed = dir;
    while (trimmed.size() > 1 && trimmed.back() == '/') trimmed.pop_back();
    const auto slash = trimmed.find_last_of('/');
    const std::string parent =
        slash == std::string::npos ? "." : (slash == 0 ? "/" : trimmed.substr(0, slash));
    std::string target = parent + "/run-" + old;
    for (int k = 1; IsDir(target); ++k) target = parent + "/run-" + old + "." + std::to_string(k);
    if (std::rename(dir.c_str(), target.c_str()) != 0) {
      std::cerr << "cannot archive " << dir << " to " << target << '\n';
      return 2;
    }
    std::cout << "archived previous run to " << target << '\n';
  }
  Status s = MakeDirectories(dir + "/rows");
  if (!s.ok()) {
    std::cerr << s.error().Describe() << '\n';
    return 2;
  }
  const std::string token = NewToken();
  std::ofstream out(dir + "/token");
  out << token << '\n';
  if (!out) {
    std::cerr << "cannot write token\n";
    return 2;
  }
  std::cout << "run token " << token << " in " << dir << '\n';
  return 0;
}

struct Expectation {
  std::string status;       // required status of the row
  bool prefix = false;
  bool limitation = false;  // inventory class LIMITATION (required status FAIL)
};

struct CheckResult {
  std::vector<std::string> problems;
  // Rows of class LIMITATION found with the required status FAIL, by name.
  std::vector<std::string> limitations;
  std::map<std::string, int> counts;
  int rows = 0;
};

CheckResult Check(const std::string& dir, const std::string& expected_path, bool verify_digest) {
  CheckResult r;
  bool ok = false;
  std::string token;
  {
    std::ifstream t(dir + "/token");
    t >> token;
  }
  if (token.empty()) r.problems.push_back("missing run token (group setup did not run)");
  std::map<std::string, Expectation> exact;
  std::vector<std::pair<std::string, std::string>> prefixes;
  const std::string inv = ReadFile(expected_path, ok);
  if (!ok) r.problems.push_back("cannot read inventory " + expected_path);
  std::istringstream is(inv);
  std::string line;
  while (std::getline(is, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ls(line);
    std::string a, b, c, extra;
    ls >> a >> b >> c >> extra;
    if (a == "prefix" && !b.empty() && c == "DIAGNOSTIC" && extra.empty()) {
      prefixes.push_back({b, c});
    } else if (!a.empty() && (b == "PASS" || b == "FAIL" || b == "DIAGNOSTIC") && c.empty()) {
      if (exact.count(a)) r.problems.push_back("inventory lists " + a + " twice");
      exact[a] = {b, false, false};
    } else if (!a.empty() && a != "prefix" && b == "LIMITATION" && c.empty()) {
      if (exact.count(a)) r.problems.push_back("inventory lists " + a + " twice");
      exact[a] = {"FAIL", false, true};
    } else {
      r.problems.push_back("malformed inventory line: " + line);
    }
  }
  // Collect rows.
  std::map<std::string, int> seen;
  std::map<std::string, std::string> digest_cache;
  DIR* d = ::opendir((dir + "/rows").c_str());
  if (!d) r.problems.push_back("missing rows directory");
  while (d) {
    dirent* e = ::readdir(d);
    if (!e) break;
    const std::string fn = e->d_name;
    if (fn.size() < 6 || fn.substr(fn.size() - 6) != ".jsonl") continue;
    const std::string text = ReadFile(dir + "/rows/" + fn, ok);
    std::istringstream rs(text);
    while (std::getline(rs, line)) {
      if (line.empty()) continue;
      ++r.rows;
      std::string name, status, tok, exe, sha;
      if (!ExtractString(line, "name", name) || !ExtractString(line, "status", status) ||
          !ExtractString(line, "run_token", tok) || !ExtractString(line, "executable", exe) ||
          !ExtractString(line, "executable_sha256", sha)) {
        r.problems.push_back("unparsable row in " + fn);
        continue;
      }
      ++r.counts[status];
      ++seen[name];
      if (tok != token) r.problems.push_back("stale row " + name + " (token " + tok + ")");
      if (verify_digest) {
        if (!digest_cache.count(exe)) {
          const std::string bytes = ReadFile(exe, ok);
          digest_cache[exe] = ok ? Sha256Hex(bytes) : std::string("unreadable");
        }
        if (digest_cache[exe] != sha)
          r.problems.push_back("row " + name + " was produced by a different build of " + exe);
      }
      auto it = exact.find(name);
      if (it != exact.end()) {
        if (it->second.limitation) {
          // An accepted limitation is a FAIL on record.  Any other status
          // (including PASS) means the inventory no longer describes the
          // code and needs a new versioned decision.
          if (status == "FAIL")
            r.limitations.push_back(name);
          else
            r.problems.push_back("row " + name + " is an accepted limitation (recorded as FAIL) but has status " +
                                 status + "; the inventory needs a versioned decision");
        } else if (status != it->second.status) {
          r.problems.push_back("row " + name + " has status " + status + ", required " + it->second.status);
        }
        continue;
      }
      bool allowed = false;
      for (const auto& p : prefixes)
        if (name.rfind(p.first, 0) == 0) {
          allowed = true;
          if (status != "DIAGNOSTIC")
            r.problems.push_back("row " + name + " under diagnostic prefix has status " + status);
        }
      if (!allowed) r.problems.push_back("unexpected row " + name + " (" + status + ")");
    }
  }
  if (d) ::closedir(d);
  for (const auto& e : exact) {
    const int n = seen.count(e.first) ? seen[e.first] : 0;
    if (n == 0) r.problems.push_back("missing required row " + e.first);
    if (n > 1) r.problems.push_back("duplicated row " + e.first);
  }
  for (const auto& p : prefixes) {
    bool any = false;
    for (const auto& s : seen) any = any || s.first.rfind(p.first, 0) == 0;
    if (!any) r.problems.push_back("no diagnostic rows with prefix " + p.first);
  }
  return r;
}

int CheckCommand(const std::string& dir, const std::string& expected) {
  const CheckResult r = Check(dir, expected, true);
  std::ostringstream o;
  o << "receipt group_dir=" << dir << " inventory=" << expected << " rows=" << r.rows;
  for (const char* s : {"PASS", "FAIL", "ERROR", "SKIP", "DIAGNOSTIC"})
    o << ' ' << s << '=' << (r.counts.count(s) ? r.counts.at(s) : 0);
  o << " limitations=" << r.limitations.size() << " problems=" << r.problems.size() << '\n';
  for (const auto& l : r.limitations)
    o << "  LIMITATION row " << l << " has status FAIL (accepted limitation, recorded as FAIL)\n";
  for (const auto& p : r.problems) o << "  PROBLEM " << p << '\n';
  if (!r.problems.empty())
    o << "RECEIPT FAIL\n";
  else if (!r.limitations.empty())
    o << "RECEIPT PASS WITH " << r.limitations.size() << " ACCEPTED LIMITATION"
      << (r.limitations.size() == 1 ? "" : "S") << '\n';
  else
    o << "RECEIPT PASS\n";
  std::cout << o.str();
  std::ofstream(dir + "/receipt.txt") << o.str();
  return r.problems.empty() ? 0 : 1;
}

// ---------------------------------------------------------------------------
// Self-test on synthetic infrastructure fixtures (not science evidence).
// ---------------------------------------------------------------------------
int SelfTest(const std::string& scratch) {
  int failures = 0;
  auto id = ExecutableIdentity();
  if (!id.ok()) {
    std::cerr << id.error().Describe() << '\n';
    return 2;
  }
  const std::string exe = id.value().first, sha = id.value().second;
  const std::string inv = scratch + "/inventory.txt";
  std::ofstream(inv) << "# synthetic inventory\nx.PMHD01.bounded.local PASS\nx.PMHD01.deep.local PASS\n"
                        "x.history FAIL\nprefix matrix. DIAGNOSTIC\n";
  // A second inventory with one accepted limitation (class LIMITATION).
  const std::string inv_lim = scratch + "/inventory-limitation.txt";
  std::ofstream(inv_lim) << "# synthetic inventory with an accepted limitation\nx.PMHD01.bounded.local PASS\n"
                            "x.PMHD01.deep.local LIMITATION\nprefix matrix. DIAGNOSTIC\n";
  struct Case {
    const char* label;
    std::vector<std::string> names, statuses;
    bool stale = false, bad_digest = false;
    bool expect_ok = false;
    bool with_limitation = false;  // use the second inventory
    int expect_limitations = 0;    // limitations the checker must report
  };
  const std::vector<Case> cases = {
      {"complete set", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "PASS", "FAIL", "DIAGNOSTIC"}, false, false, true},
      {"omitted deep mesh", {"x.PMHD01.bounded.local", "x.history", "matrix.a"},
       {"PASS", "FAIL", "DIAGNOSTIC"}, false, false, false},
      {"stale successful receipt", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "PASS", "FAIL", "DIAGNOSTIC"}, true, false, false},
      {"rebuilt executable", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "PASS", "FAIL", "DIAGNOSTIC"}, false, true, false},
      {"failed row", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "FAIL", "FAIL", "DIAGNOSTIC"}, false, false, false},
      {"blocked row", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "SKIP", "FAIL", "DIAGNOSTIC"}, false, false, false},
      {"duplicated row", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.PMHD01.deep.local", "x.history", "matrix.a"},
       {"PASS", "PASS", "PASS", "FAIL", "DIAGNOSTIC"}, false, false, false},
      {"unexpected row", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history", "matrix.a", "other"},
       {"PASS", "PASS", "FAIL", "DIAGNOSTIC", "PASS"}, false, false, false},
      {"missing diagnostics", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "x.history"},
       {"PASS", "PASS", "FAIL"}, false, false, false},
      // Accepted limitation: accepted only while the row FAILS, and then
      // reported as a limitation (never as a plain pass).
      {"limitation fails as recorded", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "matrix.a"},
       {"PASS", "FAIL", "DIAGNOSTIC"}, false, false, true, true, 1},
      {"limitation row passes", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "matrix.a"},
       {"PASS", "PASS", "DIAGNOSTIC"}, false, false, false, true, 0},
      {"limitation row missing", {"x.PMHD01.bounded.local", "matrix.a"},
       {"PASS", "DIAGNOSTIC"}, false, false, false, true, 0},
      {"limitation row blocked", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "matrix.a"},
       {"PASS", "SKIP", "DIAGNOSTIC"}, false, false, false, true, 0},
      {"limitation row errored", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "matrix.a"},
       {"PASS", "ERROR", "DIAGNOSTIC"}, false, false, false, true, 0},
      {"limitation with another failed row", {"x.PMHD01.bounded.local", "x.PMHD01.deep.local", "matrix.a"},
       {"FAIL", "FAIL", "DIAGNOSTIC"}, false, false, false, true, 1},
  };
  int k = 0;
  for (const auto& c : cases) {
    const std::string dir = scratch + "/case" + std::to_string(k++);
    MakeDirectories(dir + "/rows");
    std::ofstream(dir + "/token") << "current-token\n";
    std::ofstream rows(dir + "/rows/synthetic.jsonl");
    for (std::size_t i = 0; i < c.names.size(); ++i) {
      ResultRow row;
      row.name = c.names[i];
      row.status = c.statuses[i];
      rows << RowToJson(row, "selftest", c.stale ? "old-token" : "current-token", exe,
                        c.bad_digest ? std::string(64, '0') : sha)
           << '\n';
    }
    rows.close();
    const CheckResult r = Check(dir, c.with_limitation ? inv_lim : inv, true);
    const bool accepted = r.problems.empty();
    const bool good =
        accepted == c.expect_ok && static_cast<int>(r.limitations.size()) == c.expect_limitations;
    failures += !good;
    std::cout << (good ? "PASS" : "FAIL") << " receipt self-test: " << c.label << " -> "
              << (accepted ? "accepted" : "rejected") << " (" << r.problems.size() << " problems, "
              << r.limitations.size() << " limitations)\n";
  }
  // A malformed LIMITATION line (extra token, or on a prefix) must be refused.
  {
    const std::string bad_inv = scratch + "/inventory-malformed.txt";
    std::ofstream(bad_inv) << "x.PMHD01.bounded.local LIMITATION extra\nprefix matrix. LIMITATION\n";
    const std::string dir = scratch + "/case" + std::to_string(k++);
    MakeDirectories(dir + "/rows");
    std::ofstream(dir + "/token") << "current-token\n";
    const CheckResult r = Check(dir, bad_inv, true);
    int malformed = 0;
    for (const auto& p : r.problems) malformed += p.rfind("malformed inventory line", 0) == 0;
    const bool good = malformed == 2;
    failures += !good;
    std::cout << (good ? "PASS" : "FAIL") << " receipt self-test: malformed limitation lines -> " << malformed
              << " of 2 refused\n";
  }
  std::cout << (failures ? "SELF-TEST FAIL\n" : "SELF-TEST PASS\n");
  return failures ? 1 : 0;
}

int Wrap(const std::string& name, const std::string& dir, const std::string& group,
         std::vector<std::string> cmd) {
  if (cmd.empty()) {
    std::cerr << "--wrap needs a command after --\n";
    return 2;
  }
  std::string token;
  {
    std::ifstream t(dir + "/token");
    t >> token;
  }
  if (token.empty()) {
    std::cerr << "missing run token in " << dir << '\n';
    return 2;
  }
  char resolved[PATH_MAX];
  const std::string exe = ::realpath(cmd[0].c_str(), resolved) ? std::string(resolved) : cmd[0];
  bool ok = false;
  const std::string bytes = ReadFile(exe, ok);
  const std::string sha = ok ? Sha256Hex(bytes) : std::string("unreadable");
  const auto t0 = std::time(nullptr);
  std::cout.flush();
  const pid_t pid = ::fork();
  if (pid == 0) {
    std::vector<char*> argv;
    for (auto& c : cmd) argv.push_back(&c[0]);
    argv.push_back(nullptr);
    ::execv(exe.c_str(), argv.data());
    std::_Exit(127);
  }
  int wstatus = 0;
  if (pid < 0 || ::waitpid(pid, &wstatus, 0) != pid) {
    std::cerr << "cannot run " << exe << '\n';
    return 2;
  }
  ResultRow row;
  row.name = name;
  row.oracle = "unit test exit status (see the test's own PASS/FAIL lines)";
  row.unit = "exit code";
  row.threshold = 0;
  row.comparison = "==";
  if (WIFEXITED(wstatus)) {
    const int code = WEXITSTATUS(wstatus);
    row.measured = code;
    row.status = code == 0 ? "PASS" : (code == 1 ? "FAIL" : "ERROR");
    row.reason = "exit status " + std::to_string(code);
  } else {
    row.status = "ERROR";
    row.reason = WIFSIGNALED(wstatus) ? "terminated by signal " + std::to_string(WTERMSIG(wstatus))
                                      : std::string("abnormal termination");
  }
  row.elapsed_s = static_cast<double>(std::time(nullptr) - t0);
  Status s = MakeDirectories(dir + "/rows");
  std::ofstream out(dir + "/rows/" + name + ".jsonl", std::ios::app);
  out << RowToJson(row, group, token, exe, sha) << '\n';
  if (!s.ok() || !out) {
    std::cerr << "cannot write row for " << name << '\n';
    return 2;
  }
  std::cout << '[' << row.status << "] " << name << " -- " << row.reason << '\n';
  return row.status == "PASS" ? 0 : (row.status == "FAIL" ? 1 : 2);
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> a(argv + 1, argv + argc);
  auto value = [&](const std::string& k) {
    for (std::size_t i = 0; i + 1 < a.size(); ++i)
      if (a[i] == k) return a[i + 1];
    return std::string();
  };
  auto has = [&](const std::string& k) {
    for (const auto& x : a)
      if (x == k) return true;
    return false;
  };
  if (has("--wrap") && !value("--wrap").empty() && !value("--group-dir").empty()) {
    std::vector<std::string> cmd;
    bool after = false;
    for (const auto& x : a) {
      if (after) cmd.push_back(x);
      else if (x == "--") after = true;
    }
    return Wrap(value("--wrap"), value("--group-dir"), value("--group"), cmd);
  }
  if (has("--begin") && !value("--group-dir").empty()) return Begin(value("--group-dir"));
  if (has("--check") && !value("--group-dir").empty() && !value("--expected").empty())
    return CheckCommand(value("--group-dir"), value("--expected"));
  if (has("--self-test") && !value("--scratch").empty()) {
    if (Begin(value("--scratch")) != 0) return 2;
    return SelfTest(value("--scratch"));
  }
  std::cerr << "usage: amhd-receipt --begin --group-dir DIR | --check --group-dir DIR --expected FILE"
               " | --self-test --scratch DIR\n";
  return 2;
}
