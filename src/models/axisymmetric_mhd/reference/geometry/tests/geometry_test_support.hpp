// geometry_test_support.hpp -- minimal check helpers of the geometry-oracle
// self-tests (no external test framework).
//
// Convention: every check prints exactly one line,
//     PASS <name>: <measured> <= <limit> ...     or     FAIL <name>: ...
// and the executable ends with summary lines that repeat the worst value of
// every recorded error metric, then
//     <test>: <N> checks, <M> failures
// and returns 0 if M == 0, else 1.

#ifndef AMPS_MHD_REFERENCE_GEOMETRY_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_GEOMETRY_TEST_SUPPORT_HPP

#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace amhd_geometry_test {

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

/// Scientific notation with 3 significant digits (error metrics).
inline std::string Sci(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.3Le", v);
  return buf;
}

/// Full long-double precision (values).
inline std::string Full(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.21Lg", v);
  return buf;
}

/// |got - expected| / |expected|; 0 if both are exactly zero; infinity if only
/// the expected value is zero.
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
}

/// Check that an error metric does not exceed its limit.  A NaN metric
/// fails.  If `summary_metric` is given, the value is also recorded under
/// that name for the summary lines (several checks may share one metric).
inline void CheckLE(const std::string& name, long double value, long double limit,
                    const std::string& summary_metric = "") {
  if (!summary_metric.empty()) RecordWorst(summary_metric, value);
  Check(value <= limit, name, Sci(value) + " <= " + Sci(limit));
}

/// Check that `statement` throws ReferenceError of the given kind.
#define GEOM_EXPECT_THROW(statement, expected_kind, name)                          \
  do {                                                                             \
    bool thrown_ = false;                                                          \
    bool kind_ok_ = false;                                                         \
    std::string msg_ = "no exception";                                             \
    try {                                                                          \
      statement;                                                                   \
    } catch (const ::AMPS::MHD::Reference::ReferenceError& e_) {                   \
      thrown_ = true;                                                              \
      kind_ok_ = e_.kind() == (expected_kind);                                     \
      msg_ = e_.what();                                                            \
    }                                                                              \
    ::amhd_geometry_test::Check(thrown_ && kind_ok_, name, "refusal: " + msg_);    \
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

/// Deterministic pseudo-random numbers for the randomised cells: the 64-bit
/// SplitMix generator (Steele, Lea and Flood 2014), fixed seed, so that every
/// run tests the same cells on every platform.
class Random {
 public:
  explicit Random(unsigned long long seed) : state_(seed) {}
  unsigned long long Next() {
    unsigned long long z = (state_ += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  /// Uniform in [0, 1) with 53 random bits.
  long double Uniform() { return static_cast<long double>(Next() >> 11) / 9007199254740992.0L; }
  /// Uniform in [lo, hi).
  long double Uniform(long double lo, long double hi) { return lo + (hi - lo) * Uniform(); }
  /// Log-uniform in [lo, hi), lo > 0.
  long double LogUniform(long double lo, long double hi) {
    return lo * std::exp(Uniform() * std::log(hi / lo));
  }

 private:
  unsigned long long state_;
};

}  // namespace amhd_geometry_test

#endif  // AMPS_MHD_REFERENCE_GEOMETRY_TEST_SUPPORT_HPP
