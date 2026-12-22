#pragma once

#include "../../general/input/amps_input.h"
#include "gmres/gmres.h"
#include <array>
#include <charconv>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {

// Right preconditioner P of the native-constrained-amr electric solve
// (bounded wind, NativeAMR::Enable). The solve works in the volume-scaled
// unknown y = D^(1/2) e_mid, so every block below is dimensionless.
//   None             P = I (the original solve, the default).
//   BlockJacobiMass  P_cc = I + s Gamma_cc + 4 pi s K_cc: the identity, the
//                    radiation-boundary impedance and the assembled plasma
//                    response of master c with itself. Omits the curl term.
//   BlockJacobiFull  P_cc = A_cc, the complete assembled 3x3 self block,
//                    which adds s^2 (L^T V_B L)_cc to the mass block.
// GMRES applies A P^(-1); the true-residual certificate still tests the
// original equations, so P changes only the Krylov path and column count.
// The numeric values are part of the MPI wire (BroadcastLinearSolverInput).
enum class NativePreconditioner {None=0,BlockJacobiMass=1,BlockJacobiFull=2};

// First estimate of the native-constrained-amr electric solve.
//   PreviousField     e_mid = e^n, the previous full-step perturbation field
//                     (zero increment; the original behaviour, the default).
//   ZeroPerturbation  e_mid = 0 on the free rows: only the fixed background
//                     lift remains, and the first residual is the scaled RHS.
// Other solve paths admit only PreviousField and stop on any other value.
enum class NativeInitialGuess {PreviousField=0,ZeroPerturbation=1};

struct LinearSolverInput {
  int maxIterPerCall=0; // 0 means the runtime key was absent
  int maxRestarts=-1;  // -1 means the key was absent; explicit 0 disables refinement
  AMPS::GMRES::Implementation implementation=AMPS::GMRES::Implementation::Share;
  AMPS::GMRES::Options arithmetic;
  bool explicitImplementation=false;
  bool diagnostics=false;
  NativePreconditioner nativePreconditioner=NativePreconditioner::None;
  NativeInitialGuess initialGuess=NativeInitialGuess::PreviousField;
};

// Receipt spellings, identical to the runtime key values.
inline const char* Name(NativePreconditioner p) {
  switch (p) {
  case NativePreconditioner::None: return "none";
  case NativePreconditioner::BlockJacobiMass: return "block_jacobi_mass";
  case NativePreconditioner::BlockJacobiFull: return "block_jacobi_full";
  }
  return "invalid";
}
inline const char* Name(NativeInitialGuess g) {
  return g==NativeInitialGuess::PreviousField ? "previous_field" :
         g==NativeInitialGuess::ZeroPerturbation ? "zero_perturbation" : "invalid";
}
// True when the selection uses an option that only native-constrained-amr
// implements. Every other ECSIM solve path stops on such a selection.
inline bool UsesNativeAmrOnlyOptions(const LinearSolverInput& options) {
  return options.nativePreconditioner!=NativePreconditioner::None ||
         options.initialGuess!=NativeInitialGuess::PreviousField;
}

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
      // zero_perturbation is implemented only by native-constrained-amr;
      // the other solve paths stop on it (UsesNativeAmrOnlyOptions).
      if (field.value=="previous_field") parsed.initialGuess=NativeInitialGuess::PreviousField;
      else if (field.value=="zero_perturbation") parsed.initialGuess=NativeInitialGuess::ZeroPerturbation;
      else return In::ErrorAt(field.where,"initial_guess requires previous_field or zero_perturbation",field.text);
      continue;
    }
    if (field.key=="native_preconditioner") {
      if (field.value=="none") parsed.nativePreconditioner=NativePreconditioner::None;
      else if (field.value=="block_jacobi_mass") parsed.nativePreconditioner=NativePreconditioner::BlockJacobiMass;
      else if (field.value=="block_jacobi_full") parsed.nativePreconditioner=NativePreconditioner::BlockJacobiFull;
      else return In::ErrorAt(field.where,
          "native_preconditioner requires none, block_jacobi_mass or block_jacobi_full",field.text);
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
