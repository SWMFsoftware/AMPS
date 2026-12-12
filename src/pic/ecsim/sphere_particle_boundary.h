#pragma once

// Physical particle boundary on one stationary registered sphere. The input
// key "particle_boundary" chooses the disposition of a marker at contact.
// Geometry comes from the registered centre and radius. Material permittivity
// belongs to the Maxwell operator. Retaining deposited free charge for Gauss's
// law requires a separate InsulatingBodyCharge registration.
//
// Application call order:
//   1. After InitMPI, call SphereMaterial::Configure(settings) or Select(policy)
//      on all ranks before centre allocation. Register the sphere and install
//      Interaction as ParticleSphereInteraction (or delegate to it from a
//      sampling callback). Return its disposition unchanged to the mover.
//   2. PIC::TimeStep brackets MoveParticles with BeginSweep and EndSweep.
//      A driver calling MoveParticles directly must provide that bracket on
//      all ranks, including ranks with no impacts. The callback executes on
//      the rank pushing the marker, possibly across a block or rank boundary.
//   3. After EndSweep the physical owners hold the updated admission budgets.
//      Exchange surviving particles. If retaining surface charge, complete
//      its density history before the constrained Gauss correction and the
//      next current deposit. Checkpoint at a completed physical step.
//
// Absorb collects every hit. Ambipolar regulates signed collected charge
// locally in the Cartesian volume cell containing the contact. It has no
// potential, temperature or incident-energy threshold parameter. Marker
// weights, grid spacing and the sequence of arrivals enter this discrete
// collection model. See the equations in Admits and the linked tests in
// test/srcGCUniformOscillation/FO_SPHERE_PARTICLES.md.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary {
enum class Policy { Absorb, Ambipolar, Reflect };
// Trajectory is the existing first-contact geometry. Endpoint combines a
// centre-selected absorbing cell with a radial endpoint for reflection.
enum class GeometryModel { Trajectory, Endpoint };
Policy Selection();
GeometryModel Geometry();
const char* PolicyName();
int BudgetOffset(); // byte offset of the serialized owner charge, or -1
double PublishedBaseWeight(void* block,int species); // during an ambipolar sweep, 0 if unavailable
void Select(Policy,GeometryModel geometry=GeometryModel::Trajectory);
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
