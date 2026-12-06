#pragma once

// Particle collection on a stationary sphere. These policies are independent
// of the Maxwell boundary condition and of the optional stationary surface
// charge used in the Gauss diagnostic. Configure before allocating the mesh.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary {
enum class Policy { Absorb, Ambipolar };
Policy Selection();
int BudgetOffset(); // byte offset of the serialized owner charge, or -1
double PublishedBaseWeight(void* block,int species); // during an ambipolar sweep, 0 if unavailable
void Select(Policy);
void BeginSweep();  // collective, after the fields and before physical pushes
void EndSweep();    // collective, once every launch rank has finished pushing
// Call at the first geometric contact while the incoming marker still exists.
// A false result asks the full-orbit mover to reflect at that contact.
bool AbsorbContact(int species,long marker,double* contact,void* contactBlock);
// Standard ParticleSphereInteraction signature. Also credits the optional
// insulating surface store on absorption. Applications can wrap this callback
// to sample incoming and reflected flux separately.
int Interaction(int species,long marker,double* contact,double* incomingVelocity,
                double& timeStep,void* contactBlock,void* sphere);
// Each owner cell stores the signed represented charge admitted at contacts
// in that cell, in solver Gaussian charge units. Inspect after EndSweep().
double OwnedCharge(void* block,int i,int j,int k);
}
