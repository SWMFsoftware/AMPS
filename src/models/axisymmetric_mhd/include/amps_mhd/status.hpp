// amps_mhd/status.hpp
//
// Explicit status and result types for the AMPS axisymmetric ideal-MHD
// library (namespace AMPS::MHD).
//
// Design contract (proposal draft 3.1, Appendix A1):
//  * Every operation that can fail returns a Result<T> or a Status.  Physics
//    kernels never call exit(), never print, and never throw for an expected
//    physical or numerical refusal.  Exceptions are reserved for programming
//    errors detected by the C++ runtime (allocation failure, etc.).
//  * An Error carries the failing operation, a human-readable detail, the
//    accepted-step epoch (step count) and a cell/face index when one applies,
//    plus the Runge-Kutta stage.  Tests and receipts print these fields so the
//    first failed invariant can be located without a debugger.
//  * The Code enumeration mirrors A1.  Callers must distinguish a retryable
//    numerical rejection (retry_step) from invalid input (invalid_input) and
//    from capability gaps (unsupported): only retry_step may trigger the
//    timestep-halving retry loop.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <variant>

namespace AMPS::MHD {

// Failure classes.  Keep the numeric values stable: receipts store them.
enum class Code : int {
  ok = 0,
  invalid_input = 1,       // caller supplied an impossible configuration/state
  unsupported = 2,         // capability not implemented or not authorized
  missing_coverage = 3,    // requested time/space outside supported data
  corrupt = 4,             // integrity failure in stored data
  singular = 5,            // a denominator vanished beyond its documented limit
  nonphysical = 6,         // rho<=0, p<=0, non-finite value, unordered waves
  retry_step = 7,          // candidate step rejected; halve dt and retry
  exhausted = 8,           // retries exhausted; parent state preserved
  generation_conflict = 9, // stale or mismatched state generation
  io_failure = 10          // file system error
};

// Short stable token for receipts and logs.
inline const char* CodeName(Code c) {
  switch (c) {
    case Code::ok: return "ok";
    case Code::invalid_input: return "invalid_input";
    case Code::unsupported: return "unsupported";
    case Code::missing_coverage: return "missing_coverage";
    case Code::corrupt: return "corrupt";
    case Code::singular: return "singular";
    case Code::nonphysical: return "nonphysical";
    case Code::retry_step: return "retry_step";
    case Code::exhausted: return "exhausted";
    case Code::generation_conflict: return "generation_conflict";
    case Code::io_failure: return "io_failure";
  }
  return "unknown";
}

// Error record.  `epoch` is the number of accepted steps of the owning
// solution when the error occurred (0 if not applicable); `index` is the
// global cell or face index (-1 if not applicable); `stage` is the
// Runge-Kutta stage (0-based, -1 if not applicable).
struct Error {
  Code code = Code::invalid_input;
  std::string operation;
  std::string detail;
  std::uint64_t epoch = 0;
  std::int64_t index = -1;
  int stage = -1;

  std::string Describe() const {
    std::string s = std::string(CodeName(code)) + " in " + operation + ": " + detail;
    if (index >= 0) s += " [index " + std::to_string(index) + "]";
    if (stage >= 0) s += " [stage " + std::to_string(stage) + "]";
    if (epoch > 0) s += " [accepted steps " + std::to_string(epoch) + "]";
    return s;
  }
};

inline Error MakeError(Code code, std::string operation, std::string detail,
                       std::int64_t index = -1, int stage = -1) {
  Error e;
  e.code = code;
  e.operation = std::move(operation);
  e.detail = std::move(detail);
  e.index = index;
  e.stage = stage;
  return e;
}

// Result<T>: either a value or an Error.  Deliberately minimal; it never
// converts an error into a default value.
template <class T>
class Result {
 public:
  Result(T value) : data_(std::move(value)) {}          // NOLINT: implicit by design
  Result(Error error) : data_(std::move(error)) {}      // NOLINT: implicit by design
  bool ok() const { return std::holds_alternative<T>(data_); }
  const T& value() const& { return std::get<T>(data_); }
  T& value() & { return std::get<T>(data_); }
  T&& value() && { return std::get<T>(std::move(data_)); }
  const Error& error() const { return std::get<Error>(data_); }

 private:
  std::variant<T, Error> data_;
};

// Status: success or an Error, for operations without a value.
class Status {
 public:
  Status() = default;                                      // success
  Status(Error error) : ok_(false), error_(std::move(error)) {}  // NOLINT
  static Status Ok() { return Status(); }
  bool ok() const { return ok_; }
  const Error& error() const { return error_; }

 private:
  bool ok_ = true;
  Error error_;
};

}  // namespace AMPS::MHD
