// radial_test_support.hpp -- minimal check helpers of the self-tests of the
// radial reference code (no external test framework).
//
// Convention: every check prints exactly one line,
//     PASS <name>: <measured> <= <limit> ...     or     FAIL <name>: ...
// a diagnostic without a gate prints
//     INFO <name>: <value>
// and the executable ends with summary lines that repeat the worst value of
// every recorded metric, then
//     <test>: <N> checks, <M> failures
// and returns 0 if M == 0, else 1.

#ifndef AMPS_MHD_REFERENCE_RADIAL_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_RADIAL_TEST_SUPPORT_HPP

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace amhd_radial_test {

struct State {
  int checks = 0;
  int failures = 0;
  // Worst (largest) value per metric name, in order of first appearance.
  std::vector<std::pair<std::string, long double>> worst;
};

inline State& GetState() {
  static State s;
  return s;
}

/// Scientific notation with 3 significant digits after the point (metrics).
inline std::string Sci(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.3Le", v);
  return buf;
}

/// Fixed notation with the given number of decimals (orders, radii, times).
inline std::string Fix(long double v, int decimals = 3) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.*Lf", decimals, v);
  return buf;
}

/// |got - expected| / |expected|; 0 if both are equal; infinity if only the
/// expected value is zero.
inline long double RelErr(long double got, long double expected) {
  if (got == expected) return 0.0L;
  if (expected == 0.0L) return HUGE_VALL;
  return std::fabs(got - expected) / std::fabs(expected);
}

/// Records `value` under the metric `name` for the summary (keeps the maximum).
inline void RecordWorst(const std::string& name, long double value) {
  for (auto& entry : GetState().worst) {
    if (entry.first == name) {
      if (!(value <= entry.second)) entry.second = value;  // NaN replaces
      return;
    }
  }
  GetState().worst.emplace_back(name, value);
}

/// One check line.
inline void Check(bool ok, const std::string& name, const std::string& detail = "") {
  State& s = GetState();
  ++s.checks;
  if (!ok) ++s.failures;
  std::printf("%s %s%s%s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.empty() ? "" : ": ",
              detail.c_str());
  std::fflush(stdout);
}

/// Check that a metric does not exceed its limit.  A NaN metric fails.  If
/// `summary_metric` is given, the value is also recorded under that name for
/// the summary lines (several checks may share one metric).
inline void CheckLE(const std::string& name, long double value, long double limit,
                    const std::string& summary_metric = "") {
  if (!summary_metric.empty()) RecordWorst(summary_metric, value);
  Check(value <= limit, name, Sci(value) + " <= " + Sci(limit));
}

/// Check that a value lies in [lo, hi] (measured orders of convergence).
inline void CheckBetween(const std::string& name, long double value, long double lo,
                         long double hi) {
  Check(value >= lo && value <= hi, name,
        Fix(lo, 2) + " <= " + Fix(value, 3) + " <= " + Fix(hi, 2));
}

/// A diagnostic without a gate.
inline void Info(const std::string& name, const std::string& value) {
  std::printf("INFO %s: %s\n", name.c_str(), value.c_str());
  std::fflush(stdout);
}

/// Check that `statement` throws ReferenceError of the given kind.
#define RADIAL_EXPECT_THROW(statement, expected_kind, name)                      \
  do {                                                                           \
    bool thrown_ = false;                                                        \
    bool kind_ok_ = false;                                                       \
    std::string msg_ = "no exception";                                           \
    try {                                                                        \
      statement;                                                                 \
    } catch (const ::AMPS::MHD::Reference::ReferenceError& e_) {                 \
      thrown_ = true;                                                            \
      kind_ok_ = e_.kind() == (expected_kind);                                   \
      msg_ = e_.what();                                                          \
    }                                                                            \
    ::amhd_radial_test::Check(thrown_ && kind_ok_, name, "refusal: " + msg_);    \
  } while (0)

/// Summary lines and exit status.
inline int Finish(const char* test_name) {
  const State& s = GetState();
  for (const auto& entry : s.worst) {
    std::printf("SUMMARY %s: worst %s = %s\n", test_name, entry.first.c_str(),
                Sci(entry.second).c_str());
  }
  std::printf("%s: %d checks, %d failures\n", test_name, s.checks, s.failures);
  return s.failures == 0 ? 0 : 1;
}

/// Wall-clock stopwatch for the reported run times [s].
class Stopwatch {
 public:
  Stopwatch() : start_(std::chrono::steady_clock::now()) {}
  double Seconds() const {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
  }

 private:
  std::chrono::steady_clock::time_point start_;
};

}  // namespace amhd_radial_test

#endif  // AMPS_MHD_REFERENCE_RADIAL_TEST_SUPPORT_HPP
