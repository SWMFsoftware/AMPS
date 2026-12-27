// tests/support/row_writer.hpp
//
// Row bookkeeping shared by the stage A solver tests (test_meridian_solver,
// test_meridian_runs): one object that writes result rows with the status
// vocabulary of amps_mhd/result_row.hpp and remembers which names it wrote,
// plus small helpers that turn an infrastructure failure into an exception.
//
// Status rules (root AGENTS.md; kept distinct):
//   PASS / FAIL   the declared criterion was evaluated (Judge);
//   SKIP          a required reference or capability was unavailable (Skip);
//   ERROR         build, runtime or test-infrastructure failure (Error);
//   DIAGNOSTIC    a recorded measurement with no vote (Diagnostic).
// A family of rows runs inside RunFamily: an exception thrown by the body is
// an infrastructure failure, and every row of the family that was not yet
// written is recorded as ERROR, so a row is never silently missing.
#pragma once

#include <chrono>
#include <functional>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/result_row.hpp"
#include "amps_mhd/status.hpp"
#include "support/test_support.hpp"

namespace AMPS::MHD::TestSupport {

using Extra = std::vector<std::pair<std::string, double>>;

struct Rows {
  RunContext* ctx = nullptr;
  int not_pass = 0;                 // rows that are neither PASS nor DIAGNOSTIC
  std::set<std::string> written;

  void Put(ResultRow r) {
    if (r.status != "PASS" && r.status != "DIAGNOSTIC") ++not_pass;
    written.insert(r.name);
    const Status st = Emit(*ctx, r);
    if (!st.ok()) {
      std::cerr << st.error().Describe() << '\n';
      ++not_pass;
    }
  }
  // PASS when `met`, otherwise FAIL.
  void Judge(const std::string& name, bool met, double measured, double threshold, const std::string& comparison,
             const std::string& unit, const std::string& oracle, const std::string& reason, const std::string& where,
             double elapsed, Extra extra = {}) {
    ResultRow r;
    r.name = name;
    r.status = met ? "PASS" : "FAIL";
    r.reason = reason;
    r.measured = measured;
    r.threshold = threshold;
    r.comparison = comparison;
    r.unit = unit;
    r.oracle = oracle;
    r.max_location = where;
    r.elapsed_s = elapsed;
    r.extra = std::move(extra);
    Put(std::move(r));
  }
  // A measurement without a vote.
  void Diagnostic(const std::string& name, double measured, const std::string& unit, const std::string& reason,
                  double elapsed, Extra extra = {}) {
    ResultRow r;
    r.name = name;
    r.status = "DIAGNOSTIC";
    r.reason = reason;
    r.measured = measured;
    r.unit = unit;
    r.elapsed_s = elapsed;
    r.extra = std::move(extra);
    Put(std::move(r));
  }
  // A required reference or capability was unavailable.
  void Skip(const std::string& name, const std::string& reason, const std::string& predecessor = "") {
    ResultRow r;
    r.name = name;
    r.status = "SKIP";
    r.reason = reason;
    r.predecessor = predecessor;
    Put(std::move(r));
  }
  // An infrastructure failure of the test (never a FAIL of the code).
  void Error(const std::string& name, const std::string& reason) {
    ResultRow r;
    r.name = name;
    r.status = "ERROR";
    r.reason = reason;
    Put(std::move(r));
  }
};

// Runs one family of rows; an exception writes ERROR for its unwritten names.
inline void RunFamily(Rows& rows, const std::vector<std::string>& names, const std::function<void()>& body) {
  try {
    body();
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << '\n';
    for (const std::string& n : names)
      if (!rows.written.count(n)) rows.Error(n, std::string("test infrastructure: ") + e.what());
  }
}

inline double Since(std::chrono::steady_clock::time_point t0) { return Seconds(t0); }

// The value of a result, or an exception that names what was attempted.
template <class T>
T Take(Result<T> r, const std::string& what) {
  if (!r.ok()) throw std::runtime_error(what + ": " + r.error().Describe());
  return std::move(r).value();
}
inline void Need(const Status& s, const std::string& what) {
  if (!s.ok()) throw std::runtime_error(what + ": " + s.error().Describe());
}
inline void Require(bool condition, const std::string& what) {
  if (!condition) throw std::runtime_error("fixture: " + what);
}

// Largest value with its location (a NaN counts as largest).
struct Worst {
  double value = 0.0;
  std::string where;
  long count = 0;
  void Add(double v, const std::function<std::string()>& where_fn) {
    ++count;
    if (!(v <= value)) {
      value = v;
      where = where_fn();
    }
  }
  void Merge(const Worst& o) {
    count += o.count;
    if (!(o.value <= value)) {
      value = o.value;
      where = o.where;
    }
  }
};

}  // namespace AMPS::MHD::TestSupport
