#pragma once

#include "../../general/input/amps_input.h"
#include <charconv>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {

struct LinearSolverInput {
  int maxIterPerCall=0; // 0 means the runtime key was absent
  int maxRestarts=-1;  // -1 means the key was absent; explicit 0 disables refinement
};

// Parse a resolved block without touching solver state. The per-call Krylov
// dimension is shared by the initial solve A x = b and each restart solve
// A delta = b - A x. The restart budget counts only those additional calls.
inline AMPS::Input::Status ParseLinearSolverBlock(const AMPS::Input::Block& block,LinearSolverInput& options) {
  namespace In=AMPS::Input;
  if (block.Label()!="linear_solver: ecsim")
    return In::ErrorAt(block.begin,"expected #begin linear_solver: ecsim");
  auto status=In::RequireOnlyBlocks(block,{},"ECSIM linear solver");
  if (!status.ok()) return status;
  if (block.assignments.empty())
    return In::ErrorAt(block.begin,"expected max_iter_per_call or max_restarts");
  LinearSolverInput parsed;
  for (const auto& field:block.assignments) {
    const bool perCall=field.key=="max_iter_per_call";
    if (!perCall && field.key!="max_restarts")
      return In::ErrorAt(field.where,"unknown ECSIM linear solver key '"+field.key+"'",field.text);
    const char* first=field.value.data();
    const char* last=first+field.value.size();
    int value=0;
    const auto read=std::from_chars(first,last,value);
    // The backend allocates nKrylov+2 columns. The reported number of GMRES
    // calls includes the initial call as well as any restarts.
    const int upper=std::numeric_limits<int>::max()-(perCall ? 2 : 1);
    if (read.ec!=std::errc{} || read.ptr!=last || *first<'0' || *first>'9' ||
        value<(perCall ? 1 : 0) || value>upper)
      return In::ErrorAt(field.where,perCall
          ? "max_iter_per_call requires a positive decimal integer with room for two extra Krylov columns"
          : "max_restarts requires a nonnegative decimal integer with room for the initial GMRES call",field.text);
    (perCall ? parsed.maxIterPerCall : parsed.maxRestarts)=value;
  }
  options=parsed;
  return In::Status::OK();
}

// Apply the explicitly supplied values after the application has distributed
// them to all ranks. Omitted values retain the caller's current defaults.
void ApplyLinearSolverInput(const LinearSolverInput& options);
}
