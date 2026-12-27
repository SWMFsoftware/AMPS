// amps_mhd_reference/error.hpp
//
// Error type shared by every independent reference ("oracle") in the
// AMPS::MHD::Reference namespace.
//
// Policy (applies to the whole reference library):
//   * The references never clip, floor, substitute or silently repair a state.
//     Any condition under which the requested exact/reference answer cannot be
//     produced with the documented accuracy is reported by throwing
//     ReferenceError with (a) a machine-readable ErrorKind, (b) the name of the
//     routine that detected it and (c) a human-readable message carrying the
//     numerical context (indices, times, values).
//   * Callers that score a candidate solver must treat a ReferenceError as
//     "reference unavailable" (SKIP / blocked), never as a PASS.
//
// Independence: this header and the whole reference tree are written without
// reading or including the solver under test (src/axisymmetric_mhd/include,
// src, tests, problems) or the older planar fixture in srcSEP.

#ifndef AMPS_MHD_REFERENCE_ERROR_HPP
#define AMPS_MHD_REFERENCE_ERROR_HPP

#include <stdexcept>
#include <string>

// The reference results are only meaningful with IEEE-754 semantics.
// -ffast-math / -Ofast (which define __FAST_MATH__ in GCC and Clang) permit
// reassociation, flush-to-zero and NaN/Inf assumptions that silently change
// root brackets, residual cancellations and the bitwise "undisturbed cell"
// test used by the Lagrangian reference.  Refuse to compile.
#if defined(__FAST_MATH__)
#error "amhd_reference must not be compiled with -ffast-math or -Ofast (IEEE semantics are required)"
#endif

namespace AMPS::MHD::Reference {

/// Machine-readable failure classes.
enum class ErrorKind {
  kInvalidInput,          ///< non-finite, non-positive or inconsistent argument
  kNoRoot,                ///< no admissible root inside the declared bracket
  kNonUniqueRoot,         ///< more than one root inside the declared bracket
  kNonPhysicalState,      ///< a state with rho<=0, p<=0, vacuum, etc. was produced
  kConvergenceFailure,    ///< an iteration did not reach its declared tolerance
  kNoFront,               ///< front locator: no compression above threshold
  kAmbiguousFront,        ///< front locator: more than one candidate front
  kInsufficientSupport,   ///< front locator: not enough cells for the fit
  kCausalBufferConsumed,  ///< Lagrangian reference: disturbance reached far end
  kInternalConsistency,   ///< a self-check of the reference failed
  kIo                     ///< file input/output or parse failure
};

/// Stable text name of an ErrorKind (used in logs and output metadata).
const char* ToString(ErrorKind kind) noexcept;

/// Exception thrown by every reference routine on failure.
class ReferenceError : public std::runtime_error {
 public:
  /// @param kind    failure class
  /// @param where   routine that detected the failure (e.g. "SolveFastShock")
  /// @param message context: values, indices, times; never empty
  ReferenceError(ErrorKind kind, const std::string& where,
                 const std::string& message);

  ErrorKind kind() const noexcept { return kind_; }
  const std::string& where() const noexcept { return where_; }

 private:
  ErrorKind kind_;
  std::string where_;
};

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_ERROR_HPP
