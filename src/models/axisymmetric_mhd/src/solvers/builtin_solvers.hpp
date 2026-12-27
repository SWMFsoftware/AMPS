// src/solvers/builtin_solvers.hpp -- factories of the built-in face solvers
// (private to the library; applications obtain the instances through
// BuiltinFaceSolvers(), DefaultFaceSolver() or the registry).
#pragma once

#include "amps_mhd/face_solver.hpp"

namespace AMPS::MHD::detail {

FaceSolverPtr MakeHllSolver();   // "hll"
FaceSolverPtr MakeHlldSolver();  // "hlld"

}  // namespace AMPS::MHD::detail
