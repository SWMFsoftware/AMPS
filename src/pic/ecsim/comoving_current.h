#ifndef AMPS_ECSIM_COMOVING_CURRENT_H
#define AMPS_ECSIM_COMOVING_CURRENT_H

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent {
// The input-deck default is the ordinary laboratory current. Configure is
// an optional collective startup override, after InitMPI and before the
// first ECSIM timestep. It selects the current seen by Maxwell's equations;
// full-orbit particles always advance in the laboratory E and B.
//
// Maxwell evaluates J(E_theta) = Jhat_used + M E_theta. Every mode uses the
// same deposited mass matrix M. The differences below are in Jhat_used:
//   Laboratory        Jhat_lab, the native deposit.
//   LocalSmoothed     S(Jhat_lab-Jshift) - M E_m, positive mass at every node.
//   ZeroFilled        the same formula with an empty-node velocity of zero.
//   SupportNormalized the same formula with U = F(chi*u)/F(chi).
//   Advective         Jhat_lab + (S-I)(Jhat_lab-Jshift), using that normalized U.
//   Solenoidal        Jhat_lab - h_min² curl* curl(Jhat_lab-Jshift)/4.
//                     The staggered curl correction has zero discrete divergence.
// F estimates bulk velocity from several binomial passes; S smooths the
// peculiar current in a single stride-one pass per axis. E_m=-U cross B_g/c.
// Jshift is a rotated particle deposit of gathered U, in current-density
// units. ZeroFilled, SupportNormalized and Advective use a laboratory row
// at zero convolved support. Solenoidal computes its curl on the entire
// periodic lattice. Multiplying the finished correction by a local occupancy
// mask would give it a divergence at the edge of the mask. Only the
// configured periodic full-orbit host path constructs
// these periodic scratch fields.
//   BoundedRelative   Jhat_lab-Jshift - M E_m on a bounded uniform mesh.
// It smooths U, with zero raw U at an empty node. It uses no extra smoothing
// on Jhat. The laboratory particle push still reads the total fields.
enum class Mode { Laboratory, LocalSmoothed, ZeroFilled, SupportNormalized, Advective, Solenoidal, BoundedRelative };
void Configure(Mode selection);
// Collective startup API for BoundedRelative. Supply the exterior reservoir
// drift in the same length/time units as ParticleBuffer velocities. The
// application separately specifies the physical electric and particle BCs.
void ConfigureBoundedRelative(const double exteriorVelocity[3]);
bool Enabled();
Mode Selection();
// Stable names for input/diagnostic receipts. Advective uses the normalized
// support estimate and smooths only the peculiar part of the current.
const char* Name(Mode selection);

// Called once per solve, outside GMRES. Explicit returns the prepared
// Gaussian Jhat at a corner's ElectricField.RelativeOffset buffer base.
// The original deposit, mass matrix, and mover data remain accessible.
void Prepare();
// Optional witness at each owned corner after all velocity publications.
// velocity is in Gaussian solver units (code speed in NORM). support is the
// dimensionless filtered occupancy F(chi); both are valid during this call.
using BulkObserver=void (*)(const char* electricBase,const double* velocity,double support);
void Prepare(BulkObserver observer);
// Number of completed collective halo constructions on this rank. A local
// topology change on any rank invalidates all peers' send/receive schedules.
unsigned long long HaloBuildCount();
// Use this value in each explicit Maxwell RHS (NEW or LEGACY). The native
// matrix still supplies M E_theta. Adding the implicit term here as well
// would give the plasma response twice. The pointer is a corner buffer
// base, and component is 0, 1 or 2 in the solver's Cartesian axes.
double Explicit(const char* electricBase,int component);
// Read the *applied* explicit current-density increment on a physical owner
// after RecordWork and before the next Prepare or any change of mesh. Supply
// the ElectricField.RelativeOffset base of its canonical lower corner. The
// work accumulator and this witness use exactly the same rounded difference
// Jhat_used - Jhat_lab. The end-of-push deposit may already have overwritten
// Jhat_lab. Subtracting that new deposit from Explicit would mix two steps.
// Only the prepared source is published to ghost corners. Call this on owners.
void LastOwnerCorrection(const char* ownerElectricBase,double correction[3]);
void RecordWork();
// Signed change of particle plus field energy caused by changing the
// Maxwell current in the last step (normalized energy or erg in SI).
long double LastWork();
}
#endif
