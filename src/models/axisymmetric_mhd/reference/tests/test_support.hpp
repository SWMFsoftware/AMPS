// test_support.hpp -- minimal self-contained check helpers for the reference
// unit tests (no external test framework).  Each failed expectation prints
// file:line and context; the test executable returns nonzero if any failed.

#ifndef AMPS_MHD_REFERENCE_TEST_SUPPORT_HPP
#define AMPS_MHD_REFERENCE_TEST_SUPPORT_HPP

#include <cmath>
#include <cstdio>
#include <string>

#include "amps_mhd_reference/error.hpp"

namespace amhd_reference_test {

inline int& Failures() {
  static int n = 0;
  return n;
}
inline int& Checks() {
  static int n = 0;
  return n;
}

inline void Record(bool ok, const char* file, int line, const std::string& what) {
  ++Checks();
  if (!ok) {
    ++Failures();
    std::printf("FAIL %s:%d: %s\n", file, line, what.c_str());
  }
}

inline std::string Num(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

inline int Finish(const char* name) {
  std::printf("%s: %d checks, %d failures\n", name, Checks(), Failures());
  return Failures() == 0 ? 0 : 1;
}

}  // namespace amhd_reference_test

#define EXPECT_TRUE(cond, desc)                                              \
  ::amhd_reference_test::Record(static_cast<bool>(cond), __FILE__, __LINE__, \
                                std::string(#cond) + " -- " + (desc))

/// |a - b| <= tol * |b|
#define EXPECT_REL(a, b, tol, desc)                                           \
  do {                                                                        \
    const double ea_ = (a), eb_ = (b), et_ = (tol);                           \
    const double er_ = std::fabs(ea_ - eb_) / std::fabs(eb_);                 \
    ::amhd_reference_test::Record(                                            \
        er_ <= et_, __FILE__, __LINE__,                                       \
        std::string(desc) + ": got " + ::amhd_reference_test::Num(ea_) +      \
            " expected " + ::amhd_reference_test::Num(eb_) + " rel err " +    \
            ::amhd_reference_test::Num(er_) + " > " +                         \
            ::amhd_reference_test::Num(et_));                                 \
  } while (0)

/// |a - b| <= tol
#define EXPECT_ABS(a, b, tol, desc)                                           \
  do {                                                                        \
    const double ea_ = (a), eb_ = (b), et_ = (tol);                           \
    const double er_ = std::fabs(ea_ - eb_);                                  \
    ::amhd_reference_test::Record(                                            \
        er_ <= et_, __FILE__, __LINE__,                                       \
        std::string(desc) + ": got " + ::amhd_reference_test::Num(ea_) +      \
            " expected " + ::amhd_reference_test::Num(eb_) + " abs err " +    \
            ::amhd_reference_test::Num(er_) + " > " +                         \
            ::amhd_reference_test::Num(et_));                                 \
  } while (0)

/// statement must throw ReferenceError of the given kind
#define EXPECT_THROW_KIND(statement, expected_kind, desc)                      \
  do {                                                                         \
    bool thrown_ = false;                                                      \
    ::AMPS::MHD::Reference::ErrorKind got_ =                                   \
        ::AMPS::MHD::Reference::ErrorKind::kIo;                                \
    std::string msg_;                                                          \
    try {                                                                      \
      statement;                                                               \
    } catch (const ::AMPS::MHD::Reference::ReferenceError& e_) {               \
      thrown_ = true;                                                          \
      got_ = e_.kind();                                                        \
      msg_ = e_.what();                                                        \
    }                                                                          \
    ::amhd_reference_test::Record(                                             \
        thrown_ && got_ == (expected_kind), __FILE__, __LINE__,                \
        std::string(desc) + ": expected " +                                    \
            ::AMPS::MHD::Reference::ToString(expected_kind) + ", got " +       \
            (thrown_ ? std::string(::AMPS::MHD::Reference::ToString(got_)) +   \
                           " (" + msg_ + ")"                                   \
                     : std::string("no exception")));                          \
    if (thrown_ && got_ == (expected_kind))                                    \
      std::printf("  expected refusal (%s): %s\n", desc, msg_.c_str());        \
  } while (0)

#endif  // AMPS_MHD_REFERENCE_TEST_SUPPORT_HPP
