#ifndef AMPS_ECSIM_COMOVING_CURRENT_H
#define AMPS_ECSIM_COMOVING_CURRENT_H

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent {
// The input-deck default is the ordinary laboratory current. Configure is
// an optional collective startup override, after InitMPI and before the
// first ECSIM timestep. It selects the current seen by Maxwell's equations;
// full-orbit particles always advance in the laboratory E and B.
enum class Mode { Laboratory, LocalSmoothed };
void Configure(Mode selection);
bool Enabled();

// Called once per solve, outside GMRES. Explicit returns the prepared
// Gaussian Jhat at a corner's ElectricField.RelativeOffset buffer base.
// The original deposit, mass matrix, and mover data remain accessible.
void Prepare();
double Explicit(const char* electricBase,int component);
void RecordWork();
// Signed change of particle plus field energy caused by changing the
// Maxwell current in the last step (normalized energy or erg in SI).
long double LastWork();
}
#endif
