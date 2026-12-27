// solar_test_support.hpp -- minimal check helpers of the solar-reference
// self-tests (no external test framework).
//
// Convention: every check prints exactly one line,
//     PASS <name>: <measured> <= <limit> ...     or     FAIL <name>: ...
// lines that start with NOTE carry measured values that are not checks, and
// the executable ends with summary lines that repeat the worst value of
// every recorded error metric, then
//     <test>: <N> checks, <M> failures
// and returns 0 if M == 0, else 1.

#ifndef AMPS_MHD_REFERENCE_SOLAR_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_SOLAR_TEST_SUPPORT_HPP

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace amhd_solar_test {

// The reference quadrature of the tests has to be several orders more
// accurate than the 1e-12 gate; that is measured with the x87 extended
// format and is not claimed for any other.
static_assert(std::numeric_limits<long double>::digits == 64,
              "the solar-reference tests require x87 extended long double");

/// Qualification gate of the package: largest admissible relative difference
/// between a library value and the independent adaptive quadrature.
constexpr long double kGate = 1.0e-12L;

/// Gate of the static cell integrals against the second, independent
/// evaluation.
constexpr long double kStaticGate = 1.0e-13L;

/// Relative tolerance requested from the adaptive quadrature and the largest
/// relative error estimate accepted from it: three orders below the gate, so
/// that a measured difference is the library's and not the quadrature's.
constexpr long double kQuadratureTolerance = 1.0e-16L;
constexpr long double kQuadratureAccept = 1.0e-15L;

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

/// A measured value that is reported but is not a check.
inline void Note(const std::string& text) { std::printf("NOTE %s\n", text.c_str()); }

/// Check that `statement` throws ReferenceError of the given kind.
#define SOLAR_EXPECT_THROW(statement, expected_kind, name)                         \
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
    ::amhd_solar_test::Check(thrown_ && kind_ok_, name, "refusal: " + msg_);       \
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

/// A running maximum that also remembers where it occurred.
struct Worst {
  long double value = 0.0L;
  std::string where = "-";
  void Add(long double v, const std::string& label) {
    if (!(v <= value)) {  // NaN replaces
      value = v;
      where = label;
    }
  }
  /// Variant for hot loops: the label is built only when a new maximum occurs.
  template <class MakeLabel>
  void AddLazy(long double v, const MakeLabel& make_label) {
    if (!(v <= value)) {
      value = v;
      where = make_label();
    }
  }
};

/// Deterministic pseudo-random numbers for the randomised cases: the 64-bit
/// SplitMix generator (Steele, Lea and Flood 2014), fixed seed, so that every
/// run tests the same cases on every platform.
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

}  // namespace amhd_solar_test

#endif  // AMPS_MHD_REFERENCE_SOLAR_TEST_SUPPORT_HPP
