#pragma once

#include <array>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal {

enum class Current { Laboratory, Comoving };

struct Settings {
  // Gaussian NORM components in the same Cartesian frame as the particles.
  // All physical wall E values are pinned to electric. The initial E and
  // both B slots must contain these uniform backgrounds.
  std::array<double,3> electric{}, magnetic{}, exteriorDrift{};
  Current current=Current::Laboratory;
};

struct StepReport {
  unsigned long long step=0;
  long long pushed=0;
  int iterations=0;
  double relativeResidual=0., fieldDefect=0., sourceDefect=0.;
  double maxElectricPerturbation=0., maxMagneticPerturbation=0.;
  long double laboratoryWork=0., omittedWork=0.;
  std::array<long double,3> omittedCurrent{};
  long double representedCharge=0.;
};

// Call collectively once, after the fixed mesh, ECSIM fields and mover
// have been initialized and before PIC::TimeStep. Requires the scalar
// AMPS_LINKED_COCHAIN_PUSH build. The application owns loading, inflow
// and particle boundary callbacks. PIC::TimeStep owns the push and MPI
// exchange. This backend replaces the native Maxwell step and deposit.
void Enable(const Settings& settings);
const StepReport& LastStep();
}
