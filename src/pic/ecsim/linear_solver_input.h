#pragma once

#include "../../general/input/amps_input.h"
#include <charconv>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {

// Parse a resolved block without touching solver state. This is the Krylov
// dimension of ONE GMRES call on A x = b (and on each A delta = b-Ax
// refinement call). The tolerance and number of refinement calls are separate.
// The Fortran backend allocates nKrylov+2 columns using integer arithmetic.
inline AMPS::Input::Status ParseLinearSolverBlock(const AMPS::Input::Block& block,int& cap) {
  namespace In=AMPS::Input;
  if (block.Label()!="linear_solver: ecsim")
    return In::ErrorAt(block.begin,"expected #begin linear_solver: ecsim");
  auto status=In::RequireOnlyBlocks(block,{},"ECSIM linear solver");
  if (!status.ok()) return status;
  for (const auto& field:block.assignments)
    if (field.key!="max_iter_per_call")
      return In::ErrorAt(field.where,"unknown ECSIM linear solver key '"+field.key+"'",field.text);
  const auto* field=block.Find("max_iter_per_call");
  if (!field) return In::ErrorAt(block.begin,"missing max_iter_per_call");
  const char* first=field->value.data();
  const char* last=first+field->value.size();
  int value=0;
  const auto read=std::from_chars(first,last,value);
  if (read.ec!=std::errc{} || read.ptr!=last || value<1 || value>std::numeric_limits<int>::max()-2)
    return In::ErrorAt(field->where,"max_iter_per_call requires a positive decimal integer with room for two extra Krylov columns",field->text);
  cap=value;
  return In::Status::OK();
}
}
