#pragma once

#include "ecsim/gc_inlet.h"
#include "ecsim/gc_surface_loss.h"

extern double TotalParticleEnergy;

// Prescribed D26 contact test. Use the normal callback, exchange, owner
// pass and deposit. The plain sphere returns the production absorption
// result, leaving the budget and provisional-record lifetime to ECSIM.
namespace GCInletSurfaceProbe {
namespace Inlet=FS::Inlet;
namespace Loss=FS::SurfaceLoss;
inline cInternalSphericalData* sphere=nullptr;
inline bool hit=false;
inline Vec center,entry;
inline int interactions=0;
inline double mu,weight,parallel=0.125;
inline double crossingEnergy=0,endpointEnergy=0;
inline int crossings=0,accepts=0,contacts=0;

inline void Require(bool ok,const char* message) {
  if (!ok) Stop(message);
}

inline bool Close(double a,double b) {
  return std::abs(a-b)<=1e-12*std::max(std::abs(a),std::abs(b));
}

inline int Absorb(int species,long ptr,double* x,double*,double&,void* node,void* surface) {
  ++interactions;
  auto* data=PB::GetParticleDataPointer(ptr);
  auto* block=static_cast<Block*>(node);
  const double represented=block->block->GetLocalParticleWeight(species)*PB::GetIndividualStatWeightCorrection(ptr);
  Require(species==Run.electron && surface==sphere && Close(represented,weight) &&
      Close(x[0],center[0]-sphere->Radius) && x[1]==center[1] && x[2]==center[2] &&
      PB::GetI(data)==species,"GC inlet contact probe: wrong callback state");
  return _PARTICLE_DELETED_ON_THE_FACE_;
}

inline void Prepare() {
  const auto mode=Env("AMPS_GC_INLET_SURFACE_MODE","");
  if (mode.empty()) return;
  Require(PIC::nTotalThreads==1 && Run.unit=="NORM" && (mode=="hit" || mode=="miss"),
      "GC inlet contact probe: expected one NORM rank and hit or miss");
  hit=mode=="hit";
  Run.dt=16*h;
  Run.magnetic={1,0,0};
  center={Run.lower+h,Run.lower+1.5*h,Run.lower+1.5*h};
  entry={Run.lower,center[1]+(hit ? 0 : h),center[2]};
  cInternalSphericalData::SetGeneralSurfaceMeshParameters(8,16);
  PIC::BC::InternalBoundary::Sphere::Init();
  const auto descriptor=PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere();
  sphere=static_cast<cInternalSphericalData*>(descriptor.BoundaryElement);
  Require(sphere!=nullptr,"GC inlet contact probe: sphere registration failed");
  sphere->SetSphereGeometricalParameters(center.data(),h/4);
  sphere->ParticleSphereInteraction=Absorb;
  sphere->InjectionRate=nullptr;
  sphere->InjectionBoundaryCondition=nullptr;
  sphere->localResolution=nullptr;
}

inline void PoisonPreviousMagneticLevel() {
  // The static inlet validates its prescribed buffers at startup and
  // before the event. After that admission, this targeted ledger fault
  // makes the unused B^n=1/2 differ from the B^{n+1}=1 of the following
  // contact calculation (hit) or completed deposit (miss).
  ForBlocks([](Block* node) {
    for (int k=-1;k<=patchSize;++k) for (int j=-1;j<=patchSize;++j) for (int i=-1;i<=patchSize;++i) {
      auto* centerNode=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      if (!centerNode) continue;
      auto* b=reinterpret_cast<double*>(centerNode->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::PrevBOffset);
      b[FS::BxOffsetIndex]=0.5;
    }
  });
}

inline void ObserveEvent(const Inlet::Event& event) {
  Require(event.key.element==1 && event.key.step==0 && event.key.ordinal==0,
      "GC inlet contact probe: attempt key changed");
  if (event.outcome==Inlet::Outcome::Crossing) {
    ++crossings;
    crossingEnergy=event.energy;
    if (hit) PoisonPreviousMagneticLevel();
  }
  if (event.outcome==Inlet::Outcome::BodyContact) {
    ++contacts;
    endpointEnergy=event.energy;
  }
  if (event.outcome==Inlet::Outcome::Accepted) {
    ++accepts;
    endpointEnergy=event.energy;
    if (!hit) PoisonPreviousMagneticLevel();
  }
}

inline void Cross() {
  auto* node=PIC::Mesh::mesh->findTreeNode(entry.data());
  Inlet::Submit({{1,0,0},{entry[0],entry[1],entry[2]},{-1,0,0},
      Run.electron,parallel,mu,Run.dt,weight},node);
}

inline bool RunProbe() {
  if (!sphere) return false;
  double q,m;
  CodeChargeMass(Run.electron,q,m);
  mu=0.5*m*parallel*parallel;
  weight=4.0;
  Loss::BeginStep();
  Inlet::Observe=ObserveEvent;
  Inlet::Configure(Inlet::Scope::StaticMatchingFields,Cross);
  Inlet::RunBeforeParticleExchange();
  PIC::Parallel::ExchangeParticleData();
  Inlet::ResolveAfterParticleExchange();
  FS::UpdateJMassMatrix();
  const auto& budget=Loss::StepReport().stages[static_cast<unsigned>(Loss::Stage::InletPreStep)];
  const double expected=weight*(0.5*m*parallel*parallel+mu);
  Require(crossings==1 && accepts==!hit && contacts==hit && interactions==hit &&
      Close(crossingEnergy,expected) && Close(endpointEnergy,expected),"GC inlet contact probe: wrong inlet accounting");
  if (hit) {
    Require(budget.absorbed==1 && Close(budget.charge,q*weight) && Close(budget.energy,expected) &&
        Close(budget.momentum[0],weight*m*parallel) && budget.momentum[1]==0 && budget.momentum[2]==0 &&
        TotalParticleEnergy==0 && PB::GetAllPartNum()==0,"GC inlet contact probe: wrong hit budget or live marker");
  }
  else Require(budget.absorbed==0 && PB::GetAllPartNum()==1 && Close(TotalParticleEnergy,expected),
      "GC inlet contact probe: missed chamber deposit");
  std::printf("GC_INLET_SURFACE_PASS %s crossing=%.17g terminal=%.17g deposited=%.17g\n",hit ? "hit" : "miss",
      crossingEnergy,endpointEnergy,TotalParticleEnergy);
  return true;
}
}
