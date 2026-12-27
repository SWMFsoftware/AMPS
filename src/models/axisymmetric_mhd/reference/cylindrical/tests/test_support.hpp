// test_support.hpp -- minimal self-contained reporting helpers for the
// self-verification programs of the cylindrical reference (no external test
// framework).  Every check prints exactly one line,
//   PASS <name>: <measured value and limit>
//   FAIL <name>: <measured value and limit>
//   NOT RUN <name>: <reason>            (reduced --quick mode only)
// and the program ends with a summary line and exit code 0 (no failure) or 1.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_SUPPORT_HPP

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

namespace amhd_cylindrical_test {

class Reporter {
 public:
  /// Generic check with a free-form detail text.
  void Check(bool ok, const std::string& name, const std::string& detail) {
    ++checks_;
    if (!ok) ++failures_;
    std::printf("%s %s: %s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.c_str());
  }
  /// value <= limit (a NaN value fails).
  void AtMost(const std::string& name, double value, double limit) {
    Check(value <= limit, name, Num(value) + " <= " + Num(limit));
  }
  /// value >= limit.
  void AtLeast(const std::string& name, double value, double limit) {
    Check(value >= limit, name, Num(value) + " >= " + Num(limit));
  }
  /// lo <= value <= hi.
  void Within(const std::string& name, double value, double lo, double hi) {
    Check(value >= lo && value <= hi, name,
          Num(value) + " in [" + Num(lo) + ", " + Num(hi) + "]");
  }
  /// A check that the reduced mode does not evaluate.
  void NotRun(const std::string& name, const std::string& reason) {
    ++not_run_;
    std::printf("NOT RUN %s: %s\n", name.c_str(), reason.c_str());
  }
  void Info(const std::string& text) { std::printf("INFO %s\n", text.c_str()); }

  int Finish(const char* test_name) {
    std::printf("%s: %d checks, %d failures, %d not run\n", test_name, checks_, failures_,
                not_run_);
    return failures_ == 0 ? 0 : 1;
  }

  static std::string Num(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.6g", v);
    return buf;
  }

 private:
  int checks_ = 0, failures_ = 0, not_run_ = 0;
};

/// True if the program was started with --quick (reduced problem sizes for
/// bounds-checked, sanitised Debug builds).
inline bool QuickMode(int argc, char** argv) {
  for (int i = 1; i < argc; ++i)
    if (std::strcmp(argv[i], "--quick") == 0) return true;
  return false;
}

}  // namespace amhd_cylindrical_test

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_SUPPORT_HPP
