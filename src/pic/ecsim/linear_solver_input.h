#pragma once

#include "../../general/input/amps_input.h"
#include "gmres/gmres.h"
#include <array>
#include <charconv>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {

struct LinearSolverInput {
  int maxIterPerCall=0; // 0 means the runtime key was absent
  int maxRestarts=-1;  // -1 means the key was absent; explicit 0 disables refinement
  AMPS::GMRES::Implementation implementation=AMPS::GMRES::Implementation::Share;
  AMPS::GMRES::Options arithmetic;
  bool explicitImplementation=false;
  bool diagnostics=false;
};

// Application adapters broadcast the complete typed selection separately
// from their own wire format. Encode each enum explicitly for portability.
void BroadcastLinearSolverInput(LinearSolverInput& options);
const LinearSolverInput& LinearSolverSelection();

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
    return In::ErrorAt(block.begin,"expected a nonempty ECSIM linear solver block");
  LinearSolverInput parsed;
  bool arithmeticSpecified=false;
  for (const auto& field:block.assignments) {
    // The document parser rejects duplicate keys. Match runtime names
    // exactly so a misspelling cannot select the ordinary SHARE solve.
    using namespace AMPS::GMRES;
    if (field.key=="gmres_implementation") {
      if (field.value=="amps") parsed.implementation=Implementation::Amps;
      else if (field.value=="share") parsed.implementation=Implementation::Share;
      else return In::ErrorAt(field.where,"gmres_implementation requires share or amps",field.text);
      parsed.explicitImplementation=true;
      continue;
    }
    if (field.key=="orthogonalization") {
      if (field.value=="mgs2") parsed.arithmetic.orthogonalization=Orthogonalization::Mgs2;
      else if (field.value=="cgs2_block4") parsed.arithmetic.orthogonalization=Orthogonalization::Cgs2Block4;
      else return In::ErrorAt(field.where,"orthogonalization requires mgs2 or cgs2_block4",field.text);
      arithmeticSpecified=true;
      continue;
    }
    if (field.key=="krylov_dot") {
      if (field.value=="original") parsed.arithmetic.dot=DotOrder::Original;
      else if (field.value=="ordered_chunks") parsed.arithmetic.dot=DotOrder::OrderedChunks;
      else if (field.value=="interleaved4") parsed.arithmetic.dot=DotOrder::Interleaved4;
      else return In::ErrorAt(field.where,"unknown krylov_dot order",field.text);
      arithmeticSpecified=true;
      continue;
    }
    if (field.key=="initial_guess") {
      if (field.value!="previous_field")
        return In::ErrorAt(field.where,"only previous_field is admitted for runtime use",field.text);
      continue;
    }
    if (field.key=="gmres_diagnostics") {
      if (field.value!="on" && field.value!="off")
        return In::ErrorAt(field.where,"gmres_diagnostics requires on or off",field.text);
      parsed.diagnostics=field.value=="on";
      continue;
    }
    if (field.key=="gmres_threads") {
      const char* first=field.value.data();
      const char* last=first+field.value.size();
      int threads=0;
      const auto read=std::from_chars(first,last,threads);
      if (read.ec!=std::errc{} || read.ptr!=last || threads<1)
        return In::ErrorAt(field.where,"gmres_threads requires a positive decimal integer",field.text);
      parsed.arithmetic.threads=threads;
      arithmeticSpecified=true;
      continue;
    }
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
  if (arithmeticSpecified && parsed.implementation!=AMPS::GMRES::Implementation::Amps)
    return In::ErrorAt(block.begin,"AMPS arithmetic keys require gmres_implementation = amps");
  if (parsed.arithmetic.orthogonalization==AMPS::GMRES::Orthogonalization::Cgs2Block4 &&
      parsed.arithmetic.dot!=AMPS::GMRES::DotOrder::Original)
    return In::ErrorAt(block.begin,"chunked dot orders require orthogonalization = mgs2");
  if (parsed.arithmetic.threads>1 &&
      parsed.arithmetic.orthogonalization!=AMPS::GMRES::Orthogonalization::Cgs2Block4)
    return In::ErrorAt(block.begin,"gmres_threads > 1 requires orthogonalization = cgs2_block4");
  options=parsed;
  return In::Status::OK();
}

// Apply the explicitly supplied values after the application has distributed
// them to all ranks. Omitted values retain the caller's current defaults.
void ApplyLinearSolverInput(const LinearSolverInput& options);
}
