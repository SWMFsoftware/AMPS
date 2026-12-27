// amps_mhd/result_row.hpp
//
// Machine-readable verification result rows (proposal Appendix E4) and the
// per-group run directory protocol used by CTest receipts.
//
// Row fields (JSON object per line, "JSON Lines"):
//   name, status, reason, predecessor, measured, unit, threshold, comparison,
//   oracle, max_location, elapsed_s, artifacts, digests, plus run identity:
//   group, run_token, executable, executable_sha256, and optional `extra`
//   numeric metrics.
//
// Status vocabulary (kept distinct, root AGENTS.md):
//   PASS        the declared criterion was evaluated and met
//   FAIL        capability and data existed, the test ran, criterion not met
//   ERROR       build/runtime/parser/infrastructure failure
//   SKIP        a required capability, predecessor or reference was unavailable
//   DIAGNOSTIC  a recorded measurement with NO release vote (e.g. the §9.2
//               wall-heating comparison); never counted as PASS
//
// Run directory protocol (one per CTest group invocation):
//   <results>/<group>/current/token          random run token (hex)
//   <results>/<group>/current/rows/*.jsonl   one file per test executable call
//   <results>/<group>/current/artifacts/...  profiles, logs, references
// The group's setup test moves any previous `current` to `run-<old token>`
// (earlier results are never overwritten) and creates a fresh token.
#pragma once

#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

struct ResultRow {
  std::string name;
  std::string status;       // PASS | FAIL | ERROR | SKIP | DIAGNOSTIC
  std::string reason;
  std::string predecessor;  // row/gate this one depends on ("" if none)
  double measured = std::numeric_limits<double>::quiet_NaN();
  std::string unit;
  double threshold = std::numeric_limits<double>::quiet_NaN();
  std::string comparison;   // e.g. "<", "<=", "==", "within"
  std::string oracle;
  std::string max_location;
  double elapsed_s = 0.0;
  std::vector<std::string> artifacts;
  std::vector<std::pair<std::string, std::string>> digests;
  std::vector<std::pair<std::string, double>> extra;
};

// JSON encoding of one row (no trailing newline).  Non-finite numbers are
// written as null.  Strings are escaped per RFC 8259.
std::string RowToJson(const ResultRow& row, const std::string& group, const std::string& token,
                      const std::string& executable, const std::string& executable_sha256);

// Context of one test-executable invocation inside a CTest group.
class RunContext {
 public:
  // `group_dir` = <results>/<group>/current.  Reads the token; fails with
  // Code::io_failure if the setup step has not created it.
  static Result<RunContext> Open(const std::string& group_dir, const std::string& group,
                                 const std::string& test_name);
  // Append a row to rows/<test_name>.jsonl (created on first use).
  Status Write(const ResultRow& row);
  // Directory for this test's artifacts (created on demand).
  Result<std::string> ArtifactDir();
  const std::string& token() const { return token_; }
  const std::string& group_dir() const { return group_dir_; }
  // Counts of statuses written so far by this invocation.
  int count(const std::string& status) const;
  // Names of the rows written so far by this invocation with `status`, in
  // the order written.  Used by a test executable that is told which rows are
  // expected to FAIL (--expected-fail): its exit status then reports whether
  // the set of FAIL rows is exactly the expected one.
  std::vector<std::string> names(const std::string& status) const;

 private:
  std::string group_dir_, group_, test_name_, token_, exe_, exe_sha_;
  std::vector<std::string> written_status_, written_name_;
};

// Absolute path and SHA-256 of the running executable (/proc/self/exe).
Result<std::pair<std::string, std::string>> ExecutableIdentity();

// Create `path` and missing parents (mode 0755).  Existing directories are ok.
Status MakeDirectories(const std::string& path);

}  // namespace AMPS::MHD
