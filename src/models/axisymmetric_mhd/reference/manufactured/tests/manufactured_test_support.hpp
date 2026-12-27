// manufactured_test_support.hpp -- minimal check helpers of the self-tests of
// the manufactured reference field (no external test framework).
//
// Convention: every check prints exactly one line,
//     PASS <name>: <measured> <= <limit> ...     or     FAIL <name>: ...
// measured values that carry no gate are printed as
//     INFO <text>
// and the executable ends with summary lines that repeat the worst value of
// every recorded error metric, then
//     <test>: <N> checks, <M> failures
// and returns 0 if M == 0, else 1.

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_TEST_SUPPORT_HPP

#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace amhd_manufactured_test {

// ---- the meshes and cuts of the specification -----------------------------
constexpr double kSolarRadius_m = 6.957e8;      ///< R_sun [m]
constexpr double kInnerRadius_Rsun = 2.5;       ///< inner mesh boundary [R_sun]
constexpr double kOuterRadius_Rsun = 50.0;      ///< outer mesh boundary [R_sun]
constexpr double kHalfPi = 1.57079632679489661923;  ///< pi/2 rounded to double
constexpr int kCutCount = 61;                   ///< standard sequence of cuts
constexpr double kCutInterval_s = 60.0;         ///< t = 0, 60, ..., 3600 s

/// Start of the process (initialised before main), for the elapsed times.
inline const std::chrono::steady_clock::time_point kProcessStart =
    std::chrono::steady_clock::now();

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

/// Full double precision (values).
inline std::string Full(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17Lg", v);
  return buf;
}

/// printf-style text.
inline std::string Text(const char* format, ...) {
  char buf[512];
  va_list args;
  va_start(args, format);
  std::vsnprintf(buf, sizeof(buf), format, args);
  va_end(args);
  return buf;
}

/// A measured value without a gate.
inline void Info(const std::string& text) { std::printf("INFO %s\n", text.c_str()); }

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
#define MANU_EXPECT_THROW(statement, expected_kind, name)                             \
  do {                                                                                \
    bool thrown_ = false;                                                             \
    bool kind_ok_ = false;                                                            \
    std::string msg_ = "no exception";                                                \
    try {                                                                             \
      statement;                                                                      \
    } catch (const ::AMPS::MHD::Reference::ReferenceError& e_) {                      \
      thrown_ = true;                                                                 \
      kind_ok_ = e_.kind() == (expected_kind);                                        \
      msg_ = e_.what();                                                               \
    }                                                                                 \
    ::amhd_manufactured_test::Check(thrown_ && kind_ok_, name,                        \
                                    "refusal: " + msg_.substr(0, 160));               \
  } while (0)

/// Seconds since the start of the process.
inline double Elapsed_s() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - kProcessStart).count();
}

/// Summary lines and exit status.
inline int Finish(const char* test_name) {
  const State& s = GetState();
  for (const auto& entry : s.worst) {
    std::printf("SUMMARY %s: worst %s = %s\n", test_name, entry.first.c_str(),
                Sci(entry.second).c_str());
  }
  std::printf("%s: %d checks, %d failures (%.1f s)\n", test_name, s.checks, s.failures,
              Elapsed_s());
  return s.failures == 0 ? 0 : 1;
}

/// Radial faces of the specification: n + 1 values, uniform in ln r from
/// r_min to r_max (the end faces exact).
inline std::vector<double> LogarithmicFaces(double r_min_m, double r_max_m, std::size_t n) {
  std::vector<double> faces(n + 1);
  const long double step = std::log(static_cast<long double>(r_max_m) / r_min_m) / n;
  for (std::size_t i = 0; i <= n; ++i) {
    faces[i] = static_cast<double>(r_min_m * std::exp(step * static_cast<long double>(i)));
  }
  faces.front() = r_min_m;
  faces.back() = r_max_m;
  return faces;
}

/// n + 1 equidistant faces from a to b (the end faces exact).
inline std::vector<double> UniformFaces(double a, double b, std::size_t n) {
  std::vector<double> faces(n + 1);
  for (std::size_t j = 0; j <= n; ++j) {
    faces[j] = static_cast<double>(a + (static_cast<long double>(b) - a) *
                                           static_cast<long double>(j) / n);
  }
  faces.front() = a;
  faces.back() = b;
  return faces;
}

/// The radial faces of the standard meshes: 2.5 to 50 R_sun, n_r cells.
inline std::vector<double> StandardRadialFaces(std::size_t n_r) {
  return LogarithmicFaces(kInnerRadius_Rsun * kSolarRadius_m, kOuterRadius_Rsun * kSolarRadius_m,
                          n_r);
}

/// The angular faces of the standard meshes: [0, pi/2], n_theta cells.
inline std::vector<double> StandardThetaFaces(std::size_t n_theta) {
  return UniformFaces(0.0, kHalfPi, n_theta);
}

/// Deterministic pseudo-random numbers: the 64-bit SplitMix generator
/// (Steele, Lea and Flood 2014), fixed seed, so that every run tests the same
/// points on every platform.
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
  double Uniform() { return static_cast<double>(Next() >> 11) / 9007199254740992.0; }
  /// Uniform in [lo, hi).
  double Uniform(double lo, double hi) { return lo + (hi - lo) * Uniform(); }

 private:
  unsigned long long state_;
};

}  // namespace amhd_manufactured_test

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_TEST_SUPPORT_HPP
