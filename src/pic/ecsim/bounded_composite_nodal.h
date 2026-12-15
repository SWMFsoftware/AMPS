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
  // Permit one stationary, absorbing particle surface on a full-cell
  // mesh. The sphere and its contact support must lie inside one fine
  // level. E and B still evolve inside the sphere at vacuum material
  // coefficients. The trajectory mode accounts for charge at contact.
  // Endpoint mode supplies only a collection tally. Neither mode adds a
  // retained-charge source or dielectric jump condition to the field step.
  bool fieldThroughAbsorbingSphere=false;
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
  // The constrained assembly counts physical operator actions separately
  // from Arnoldi columns and records a paired solve if requested.
  int restarts=0,actions=0;
  double shadowFieldNorm=0.,shadowResidual=0.,shadowMatrixError=0.;
};

// Call collectively once, after the fixed mesh, ECSIM fields and mover
// have been initialized and before PIC::TimeStep. Requires the scalar
// AMPS_LINKED_COCHAIN_PUSH build. The application owns loading, inflow
// and particle boundary callbacks. PIC::TimeStep owns the push and MPI
// exchange. This backend replaces the native Maxwell step and deposit.
void Enable(const Settings& settings);
const StepReport& LastStep();

// Manufactured B1 impulse in physical Gaussian NORM coordinates. This
// entry is present only in the opt-in compact linked research build.
struct PulseSpecification {
  std::array<double,3> start,finish;
  double sign;
  int coarseCount;
  const char* fault;
};
void EnablePrescribedPulse(const Settings&,bool native,const PulseSpecification&);
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR {
// Experimental fixed-mesh native assembly. The shared settings describe
// the same physical problem as the compact matrix-free reference.
void Enable(const BoundedCompositeNodal::Settings& settings,bool compareReference=false);
bool Enabled();
void PrepareNext();
void Step();
void Finish();
const BoundedCompositeNodal::StepReport& LastStep();
}
