// Implementation of the reference error type (see error.hpp for the policy).

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference {

const char* ToString(ErrorKind kind) noexcept {
  switch (kind) {
    case ErrorKind::kInvalidInput: return "INVALID_INPUT";
    case ErrorKind::kNoRoot: return "NO_ROOT";
    case ErrorKind::kNonUniqueRoot: return "NON_UNIQUE_ROOT";
    case ErrorKind::kNonPhysicalState: return "NON_PHYSICAL_STATE";
    case ErrorKind::kConvergenceFailure: return "CONVERGENCE_FAILURE";
    case ErrorKind::kNoFront: return "NO_FRONT";
    case ErrorKind::kAmbiguousFront: return "AMBIGUOUS_FRONT";
    case ErrorKind::kInsufficientSupport: return "INSUFFICIENT_SUPPORT";
    case ErrorKind::kCausalBufferConsumed: return "CAUSAL_BUFFER_CONSUMED";
    case ErrorKind::kInternalConsistency: return "INTERNAL_CONSISTENCY";
    case ErrorKind::kIo: return "IO";
  }
  return "UNKNOWN";
}

ReferenceError::ReferenceError(ErrorKind kind, const std::string& where,
                               const std::string& message)
    : std::runtime_error(std::string(ToString(kind)) + " in " + where + ": " +
                         message),
      kind_(kind),
      where_(where) {}

}  // namespace AMPS::MHD::Reference
