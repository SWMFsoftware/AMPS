#ifndef AMPS_ECSIM_SOLVER_CONFIG_H
#define AMPS_ECSIM_SOLVER_CONFIG_H

#include <string>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {
// A study driver calls Enable() on every rank before ECSIM::Init_IC().
// Init_IC then checks the full-orbit mover, and the first real field solve
// can identify the assembled operator. The application owns run intent
// (its input manifest). This interface reports the effective operator for
// comparison with that intent, including overrides made through the API.
void Enable();
// Standalone .in containing one linear_solver: ecsim block. Call collectively
// after InitMPI and before the first field step. Rank zero reads and validates
// the input; every rank installs the same GMRES backend and worker policy
// and applies any explicit iteration/restart budgets to LinearSolverSettings.
void ConfigureLinearSolverFromFile(const std::string& path);
bool Enabled();
// ECSIM::TimeStep calls this collectively after mesh/matrix initialization
// and before preparing the current for A x = b. The solver unknown is
// x = E_conv (E^{n+theta} - E^n) for AMPS's stored field values. Rank zero
// writes the first receipt, then another when a setting or mesh epoch changes.
// All participating ranks must enter the same sequence of solves. With
// auditing disabled this call returns before any MPI operation.
void ObserveSolve();
}
#endif
