// tests/test_inspect.cpp -- amhd-inspect driven as a program (proposal E2:
// "amhd-inspect --series <run>/series.txt --verify-all --report <file>";
// "Inspection must return a nonzero code on missing or invalid required
// data"; C3 standalone inspection).
//
//   amhd-test-archive-inspect --scratch <directory> --inspect <amhd-inspect>
//
// Checked: exit statuses (0 verified, 1 missing or invalid data, 2 usage),
// the identity mode, the JSON report (well-formed by a small validator in
// this file, and its members), the flux-imbalance gate, and that the tool
// never changes the archive (tree digest before and after every run) and
// never overwrites a report.
#include <cctype>
#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "amps_mhd/writer.hpp"
#include "fixture_writer.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using namespace amhd_archive_test;

namespace {

// Minimal RFC 8259 validator: true when `text` is exactly one JSON value
// (surrounding whitespace allowed).  Values are not interpreted.
struct JsonValidator {
  const std::string& s;
  std::size_t i = 0;
  explicit JsonValidator(const std::string& text) : s(text) {}
  void Space() {
    while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\t' || s[i] == '\r')) ++i;
  }
  bool Literal(const char* word) {
    const std::string w = word;
    if (s.compare(i, w.size(), w) != 0) return false;
    i += w.size();
    return true;
  }
  bool String() {
    if (i >= s.size() || s[i] != '"') return false;
    ++i;
    while (i < s.size() && s[i] != '"') {
      if (static_cast<unsigned char>(s[i]) < 0x20) return false;
      if (s[i] == '\\') {
        ++i;
        if (i >= s.size()) return false;
        if (s[i] == 'u') {
          for (int k = 0; k < 4; ++k) {
            ++i;
            if (i >= s.size() || std::isxdigit(static_cast<unsigned char>(s[i])) == 0) return false;
          }
        } else if (std::string("\"\\/bfnrt").find(s[i]) == std::string::npos) {
          return false;
        }
      }
      ++i;
    }
    if (i >= s.size()) return false;
    ++i;
    return true;
  }
  bool Digits() {
    const std::size_t start = i;
    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i])) != 0) ++i;
    return i > start;
  }
  bool Number() {
    if (i < s.size() && s[i] == '-') ++i;
    if (i < s.size() && s[i] == '0') {
      ++i;
    } else if (!Digits()) {
      return false;
    }
    if (i < s.size() && s[i] == '.') {
      ++i;
      if (!Digits()) return false;
    }
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
      ++i;
      if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
      if (!Digits()) return false;
    }
    return true;
  }
  bool Value(int depth) {
    if (depth > 32) return false;
    Space();
    if (i >= s.size()) return false;
    if (s[i] == '{') {
      ++i;
      Space();
      if (i < s.size() && s[i] == '}') {
        ++i;
        return true;
      }
      for (;;) {
        Space();
        if (!String()) return false;
        Space();
        if (i >= s.size() || s[i] != ':') return false;
        ++i;
        if (!Value(depth + 1)) return false;
        Space();
        if (i < s.size() && s[i] == ',') {
          ++i;
          continue;
        }
        if (i < s.size() && s[i] == '}') {
          ++i;
          return true;
        }
        return false;
      }
    }
    if (s[i] == '[') {
      ++i;
      Space();
      if (i < s.size() && s[i] == ']') {
        ++i;
        return true;
      }
      for (;;) {
        if (!Value(depth + 1)) return false;
        Space();
        if (i < s.size() && s[i] == ',') {
          ++i;
          continue;
        }
        if (i < s.size() && s[i] == ']') {
          ++i;
          return true;
        }
        return false;
      }
    }
    if (s[i] == '"') return String();
    if (Literal("true") || Literal("false") || Literal("null")) return true;
    return Number();
  }
  bool Document() {
    if (!Value(0)) return false;
    Space();
    return i == s.size();
  }
};

bool IsJson(const std::string& text) { return JsonValidator(text).Document(); }

bool Has(const std::string& text, const std::string& needle) { return text.find(needle) != std::string::npos; }

}  // namespace

int main(int argc, char** argv) {
  const char* const program = "amhd-test-archive-inspect";
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch", "--inspect"}, &args)) return 2;
  const std::string scratch = args[0], inspect = args[1];
  if (!FreshDirectory(scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", scratch.c_str());
    return 2;
  }
  Checker check;

  // The validator itself, on known inputs.
  check.True("json_validator.accepts", IsJson("{\"a\": [1, -2.5e+3, \"x\\n\", null, true, {}], \"b\": {}}\n") &&
                                           IsJson("[]") && IsJson("0"),
             "valid documents accepted");
  check.True("json_validator.rejects", !IsJson("{\"a\": 1,}") && !IsJson("{a: 1}") && !IsJson("[1 2]") &&
                                           !IsJson("{\"a\": nan}") && !IsJson("{\"a\": 01}") && !IsJson("{} {}") &&
                                           !IsJson("\"unterminated") && !IsJson("{\"a\": inf}") && !IsJson(""),
             "malformed documents rejected");

  const FixtureSpec spec;
  const std::string dir = scratch + "/run";
  const std::string series = dir + "/series.txt";
  const Result<std::string> written = WriteFixture(dir, spec);
  if (!check.Accepted("setup.archive_written", written)) return check.Finish(program);
  const std::string identity = written.value();
  const std::string tree = TreeDigest(dir);

  // ---- identity mode -------------------------------------------------------
  {
    const ProgramResult r = RunProgram({inspect, "--series", series, "--print-identity"});
    check.Equal("identity.exit_status", std::to_string(r.status), "0");
    check.Equal("identity.stdout_is_exactly_the_identity", r.out, identity + "\n");
    check.Equal("identity.stderr_empty", r.err, "");
  }

  // ---- verify-all, pass ----------------------------------------------------
  const std::string report = scratch + "/report.json";
  {
    const ProgramResult r =
        RunProgram({inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--report", report});
    check.Equal("verify.exit_status", std::to_string(r.status), "0");
    check.True("verify.stdout_names_result", Has(r.out, "PASS") && Has(r.out, identity), "PASS line with identity");
    const std::string json = ReadFile(report);
    check.True("verify.report_is_json", IsJson(json), "well-formed JSON document");
    check.True("verify.report_members",
               Has(json, "\"tool\": \"amhd-inspect\"") && Has(json, "\"mode\": \"verify-all\"") &&
                   Has(json, "\"status\": \"PASS\"") && Has(json, "\"error\": null") &&
                   Has(json, "\"identity\": \"" + identity + "\"") &&
                   Has(json, "\"expected_digest\": \"" + identity + "\"") &&
                   Has(json, "\"schema\": \"amhd-series-1\"") && Has(json, "\"run_id\": \"fixture-a\"") &&
                   Has(json, "\"cuts\": 3") && Has(json, "\"records_verified\": 61") &&
                   Has(json, "\"nr\": 3, \"ntheta\": 2") && Has(json, "\"ordinal\": 2, \"elapsed_s\": 20") &&
                   Has(json, "\"generation\": 120"),
               "tool, mode, status PASS, identity, schema, run, cuts, records, grid, per-cut entries");
    check.True("verify.report_says_gate_not_applied",
               Has(json, "\"gate\": \"not_applied\"") && Has(json, "\"limit\": null") &&
                   Has(json, "flux imbalance gate (no --max-flux-imbalance given"),
               "the flux gate is reported as not applied and listed under not_evaluated");
    check.True("verify.report_lists_what_is_not_evaluated",
               Has(json, "\"not_evaluated\": [") && Has(json, "derived caches") && Has(json, "field sampling (C4)"),
               "not_evaluated names the deferred checks");
    // A report is never overwritten.
    const ProgramResult again =
        RunProgram({inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--report", report});
    check.True("verify.existing_report_not_overwritten", again.status == 2 && ReadFile(report) == json &&
                                                             Has(again.err, "already exists"),
               "exit 2, report unchanged");
  }
  {
    // With a caller-supplied limit the gate is applied.
    const std::string gated = scratch + "/gated.json";
    const ProgramResult r = RunProgram({inspect, "--series", series, "--expected-digest", identity, "--verify-all",
                                        "--report", gated, "--max-flux-imbalance", "0"});
    const std::string json = ReadFile(gated);
    check.True("verify.gate_applied_with_limit",
               r.status == 0 && IsJson(json) && Has(json, "\"gate\": \"applied\"") && Has(json, "\"limit\": 0") &&
                   !Has(json, "flux imbalance gate (no"),
               "exit 0, gate applied with limit 0");
    // Without --report nothing is written anywhere.
    const std::string before = TreeDigest(scratch);
    const ProgramResult quiet = RunProgram({inspect, "--series", series, "--expected-digest", identity, "--verify-all"});
    check.True("verify.without_report_writes_nothing", quiet.status == 0 && TreeDigest(scratch) == before,
               "exit 0, scratch tree unchanged");
  }

  // ---- invalid data: nonzero -----------------------------------------------
  {
    const std::string wrong = scratch + "/wrong.json";
    const ProgramResult r = RunProgram({inspect, "--series", series, "--expected-digest", std::string(64, '0'),
                                        "--verify-all", "--report", wrong});
    const std::string json = ReadFile(wrong);
    check.True("invalid.wrong_digest", r.status == 1 && IsJson(json) && Has(json, "\"status\": \"FAIL\"") &&
                                           Has(json, "\"code\": \"generation_conflict\"") && Has(r.err, "FAIL") &&
                                           !Has(json, "\"records_verified\""),
               "exit 1, report FAIL with generation_conflict");
    const ProgramResult malformed =
        RunProgram({inspect, "--series", series, "--expected-digest", "ABC", "--verify-all"});
    check.True("invalid.malformed_digest", malformed.status == 1 && Has(malformed.err, "invalid_input"),
               "exit 1, invalid_input");
  }
  {
    // One flipped byte in a cut array.
    const std::string bad = scratch + "/flipped";
    CopyTree(dir, bad);
    FlipByte(bad + "/epochs/0000000001/mass.bin", 9);
    const std::string out = scratch + "/flipped.json";
    const ProgramResult r = RunProgram({inspect, "--series", bad + "/series.txt", "--expected-digest", identity,
                                        "--verify-all", "--report", out});
    const std::string json = ReadFile(out);
    check.True("invalid.flipped_byte", r.status == 1 && IsJson(json) && Has(json, "\"status\": \"FAIL\"") &&
                                           Has(json, "\"code\": \"corrupt\"") &&
                                           Has(json, "epochs/0000000001/mass.bin"),
               "exit 1, report FAIL with corrupt naming the record");
    // The identity of a damaged archive is not handed out.
    const ProgramResult id = RunProgram({inspect, "--series", bad + "/series.txt", "--print-identity"});
    check.True("invalid.identity_of_damaged_archive_withheld", id.status == 1 && id.out.empty() && Has(id.err, "corrupt"),
               "exit 1, nothing on standard output");
    RemoveTree(bad);
  }
  {
    // Unsealed directory, missing directory, deleted cut.
    const std::string unsealed = scratch + "/unsealed";
    CopyTree(dir, unsealed);
    RemoveTree(unsealed + "/SEALED");
    const ProgramResult a = RunProgram({inspect, "--series", unsealed + "/series.txt", "--expected-digest", identity,
                                        "--verify-all"});
    const ProgramResult b = RunProgram({inspect, "--series", unsealed + "/series.txt", "--print-identity"});
    check.True("invalid.unsealed", a.status == 1 && b.status == 1 && b.out.empty() && Has(a.err, "not a published archive"),
               "exit 1 in both modes, no identity printed");
    RemoveTree(unsealed);
    const ProgramResult missing = RunProgram({inspect, "--series", scratch + "/nowhere/series.txt",
                                              "--expected-digest", identity, "--verify-all"});
    const ProgramResult missing_id = RunProgram({inspect, "--series", scratch + "/nowhere/series.txt", "--print-identity"});
    check.True("invalid.missing_archive", missing.status == 1 && missing_id.status == 1 && missing_id.out.empty(),
               "exit 1 in both modes");
    const std::string gap = scratch + "/gap";
    CopyTree(dir, gap);
    RemoveTree(gap + "/epochs/0000000001");
    const ProgramResult c = RunProgram({inspect, "--series", gap + "/series.txt", "--expected-digest", identity,
                                        "--verify-all"});
    check.True("invalid.deleted_cut", c.status == 1 && Has(c.err, "corrupt") && Has(c.err, "epochs/0000000001"),
               "exit 1, corrupt, names the cut");
    RemoveTree(gap);
  }
  {
    // Flux imbalance above the caller's limit.
    FixtureSpec broken = spec;
    broken.run_id = "fixture-broken-flux";
    broken.break_flux_cut = 1;
    broken.break_flux_Wb = 0.5;
    const std::string bdir = scratch + "/broken";
    const Result<std::string> bid = WriteFixture(bdir, broken);
    if (check.Accepted("flux.archive_written", bid)) {
      const std::string out = scratch + "/broken.json";
      const ProgramResult gated = RunProgram({inspect, "--series", bdir + "/series.txt", "--expected-digest", bid.value(),
                                              "--verify-all", "--report", out, "--max-flux-imbalance", "1e-9"});
      const std::string json = ReadFile(out);
      check.True("flux.above_limit_fails", gated.status == 1 && IsJson(json) && Has(json, "\"code\": \"nonphysical\"") &&
                                               Has(json, "exceeds the limit"),
                 "exit 1, nonphysical");
      const std::string out2 = scratch + "/broken-ungated.json";
      const ProgramResult ungated = RunProgram({inspect, "--series", bdir + "/series.txt", "--expected-digest",
                                                bid.value(), "--verify-all", "--report", out2});
      const std::string json2 = ReadFile(out2);
      check.True("flux.reported_without_limit", ungated.status == 0 && IsJson(json2) &&
                                                    Has(json2, "\"gate\": \"not_applied\"") &&
                                                    Has(json2, "\"worst\": {\"max_relative\": 0.00057504312823461") &&
                                                    Has(json2, "\"cut\": 1"),
                 "exit 0, the measured maximum of cut 1 is reported, the gate is marked not applied");
      const ProgramResult loose = RunProgram({inspect, "--series", bdir + "/series.txt", "--expected-digest", bid.value(),
                                              "--verify-all", "--max-flux-imbalance", "0.01"});
      check.Equal("flux.below_limit_passes", std::to_string(loose.status), "0");
    }
    RemoveTree(bdir);
  }

  // ---- usage errors: exit 2 ------------------------------------------------
  const struct {
    const char* name;
    std::vector<std::string> argv;
  } usage[] = {
      {"no_arguments", {inspect}},
      {"no_mode", {inspect, "--series", series}},
      {"both_modes", {inspect, "--series", series, "--print-identity", "--verify-all", "--expected-digest", identity}},
      {"verify_without_expected_digest", {inspect, "--series", series, "--verify-all"}},
      {"series_not_series_txt", {inspect, "--series", dir, "--print-identity"}},
      {"series_other_file", {inspect, "--series", dir + "/index.tsv", "--print-identity"}},
      {"unknown_option", {inspect, "--series", series, "--print-identity", "--fix"}},
      {"missing_option_value", {inspect, "--series"}},
      {"repeated_option", {inspect, "--series", series, "--series", series, "--print-identity"}},
      {"identity_with_report", {inspect, "--series", series, "--print-identity", "--report", scratch + "/x.json"}},
      {"negative_flux_limit",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--max-flux-imbalance", "-1"}},
      {"nan_flux_limit",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--max-flux-imbalance", "nan"}},
      {"flux_limit_with_trailing_text",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--max-flux-imbalance", "1x"}},
      {"report_inside_archive",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--report", dir + "/report.json"}},
      {"report_inside_archive_subdirectory",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--report",
        dir + "/epochs/report.json"}},
      {"report_directory_missing",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--report",
        scratch + "/no-such-dir/report.json"}},
  };
  for (const auto& u : usage) {
    const ProgramResult r = RunProgram(u.argv);
    check.Report(std::string("usage.") + u.name, r.status == 2 && r.out.empty() && !r.err.empty(),
                 "exit " + std::to_string(r.status) + ", stdout " + (r.out.empty() ? "empty" : "NOT empty"),
                 "exit 2, stdout empty, message on stderr");
  }
  {
    // A report path that reaches into the archive through a symbolic link.
    const std::string link = scratch + "/link-into-archive";
    std::error_code ec;
    fs::create_directory_symlink(dir + "/grid", link, ec);
    const ProgramResult r = RunProgram({inspect, "--series", series, "--expected-digest", identity, "--verify-all",
                                        "--report", link + "/report.json"});
    check.True("usage.report_through_symlink_into_archive", r.status == 2 && !fs::exists(dir + "/grid/report.json", ec),
               "exit 2, nothing written into the archive");
    fs::remove(link, ec);
  }

  // The archive was never modified by any of the runs above.
  check.Equal("archive.untouched_by_all_runs", TreeDigest(dir), tree);
  check.Accepted("archive.still_opens", Series::Open(dir, identity, kSeriesSchema));

  RemoveTree(scratch);
  return check.Finish(program);
}
