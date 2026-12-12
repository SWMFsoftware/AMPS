#pragma once
#include "pic.h"

// Fixed-hierarchy, single-global-step host full-orbit transport. The physical
// number represented by a marker is N = species block base * its correction.
// Select collectively before the first sweep with Enable(), or in #General
// with "define _PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_ _PIC_MODE_ON_".
// MoveParticles brackets the immutable publication for direct and normal
// timestep callers alike. No particle/checkpoint field is reserved.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::ParticleWeightTransport {
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
void Enable();
void Select(bool conservative,bool neighborExchange);
void ValidateSelection();
bool Enabled();
extern bool trackingBirths;
void RecordBirth(long marker);
bool Routable(Block* sendBlock);
void BeginAmbipolar();
void EndAmbipolar();
double PublishedBase(Block* physical,int species);
class Sweep {
  bool ownsPublication=false;
public:
  Sweep();
  ~Sweep();
  Sweep(const Sweep&)=delete;
  Sweep& operator=(const Sweep&)=delete;
};
void Finish(long marker,int species,Block* source,Block* finalDestination,bool reflected);
}
