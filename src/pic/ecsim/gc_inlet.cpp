#include "gc_inlet.h"

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstring>
#include "Exosphere.dfn"
#include "gc_magnetization.h"
#include "gc_inlet_geometry.h"
#include "domain_bc.h"
#include <vector>
#include "gc_surface_loss.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::Inlet {
namespace {
std::atomic<bool> timeAdvanceStarted{false};

[[noreturn]] void Stop(const char* reason) {
  char message[235];
  std::snprintf(message,sizeof message,"Error: GC inlet %s, rank=%d",reason,ThisThread);
  exit(__LINE__,__FILE__,message);
  std::abort();
}

#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
long identifierOffset=-1;
std::uint64_t locationCount=0,stepCount=0,ordinalCount=0;
constexpr std::uint64_t originBit=std::uint64_t{1}<<62;
#endif

#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
static_assert(_CUDA_MODE_ == _OFF_ && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_OFF_ &&
    _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_,
    "GC inlet requires bounded host ECSIM with the S2 field pair");
static_assert(_INDIVIDUAL_PARTICLE_WEIGHT_MODE_ == _INDIVIDUAL_PARTICLE_WEIGHT_ON_ &&
    _USE_PARTICLE_V_PARALLEL_NORM_ == _PIC_MODE_ON_ && _USE_MAGNETIC_MOMENT_ == _PIC_MODE_ON_,
    "GC inlet requires represented-weight, parallel speed and magnetic moment storage");

namespace Kin=GYROKINETIC::Inlet;
namespace PB=ParticleBuffer;
namespace GCI=GYROKINETIC::Implicit;

// A zero-initialized record denotes an ordinary marker. Pending
// provenance travels with the particle payload, independently of D37.
struct Pending {
  Key key;
  double weight;
  std::uint64_t active;
};
long pendingOffset=-1;
BeforeDeposit injectionCallback=nullptr;
bool configured=false;
Scope inletScope=Scope::StaticMatchingFields;
std::array<double,3> homogeneousB{};
std::vector<double> staticReference;
long staticMeshGeneration=-1;
enum class Phase { Idle, Sampling, OwnerValidation };
Phase phase=Phase::Idle;
std::array<Tally,static_cast<unsigned>(Outcome::Count)> tallies;

Pending ReadPending(const PB::byte* data) {
  Pending pending;
  std::memcpy(&pending,data+pendingOffset,sizeof pending);
  return pending;
}

void WritePending(PB::byte* data,const Pending& pending) {
  std::memcpy(data+pendingOffset,&pending,sizeof pending);
}

void Record(const Key& key,Outcome outcome,int species,double weight,double energy,
    const double* x,Kin::Result status={}) {
  auto& tally=tallies[static_cast<unsigned>(outcome)];
  ++tally.count;
  tally.representedWeight+=weight;
  if (Observe) Observe({key,outcome,species,weight,energy,{x[0],x[1],x[2]},status});
}

[[noreturn]] void StopEvent(const char* reason,const Key& key,Kin::Result result={}) {
  char message[210];
  std::snprintf(message,sizeof message,"%s element=%llu step=%llu ordinal=%llu status=%s kernel=%d",
      reason,static_cast<unsigned long long>(key.element),static_cast<unsigned long long>(key.step),
      static_cast<unsigned long long>(key.ordinal),Kin::StatusName(result.status),static_cast<int>(result.kernelStatus));
  Stop(message);
}

const double* FieldAt(const char* store,int relative,int level) {
  return reinterpret_cast<const double*>(store+relative+level);
}

bool EqualField(const double* a,const double* b) {
  return GCI::finite3(a) && GCI::finite3(b) && std::equal(a,a+3,b);
}

template<class Node> const char* Store(Node* node) {
  const char* store=node ? node->GetAssociatedDataBufferPointer() : nullptr;
  if (!store) Stop("ReservoirFieldStorageUnavailable");
  return store;
}

void ValidateScope(bool startup) {
  if (_PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_) Stop("UnsupportedReservoirCoupler");
  if (!CPLR::DATAFILE::Offset::MagneticField.active || !CPLR::DATAFILE::Offset::ElectricField.active ||
      CurrentBOffset<0 || PrevBOffset<0 || CurrentBOffset==PrevBOffset ||
      CurrentEOffset<0 || OffsetE_HalfTimeStep<0 || CurrentEOffset==OffsetE_HalfTimeStep)
    Stop("ReservoirFieldLevelsUnavailable");
  auto* mesh=Mesh::mesh;
  const auto magnetic=CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
  const auto electric=CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  const bool isStatic=inletScope==Scope::StaticMatchingFields;
  if (isStatic) {
    if (startup) {
      staticMeshGeneration=mesh->nMeshModificationCounter;
      staticReference.clear();
    }
    else if (staticMeshGeneration!=mesh->nMeshModificationCounter) Stop("StaticReservoirMeshChanged");
  }
  else {
    const auto& policy=FieldSolver::Electromagnetic::DomainBC;
    for (int type:policy.face)
      if (type!=Mesh::BCTypeDirichlet) Stop("HomogeneousReservoirRequiresFD");
    if (!setE_curr_BC || !setE_half_BC) Stop("HomogeneousReservoirMissingBoundaryCallback");
  }

  // Compare coefficients, rather than gathered values: a level error
  // in two corners can cancel in the interpolation at one face point.
  // In the supported static prescribed case B_cur=B_prev=B_ref and
  // E_cur=E_half=E_ref throughout the owned mesh. A fixed topology
  // makes the same serialized scan valid at each configured step.
  // FD/B0 makes only the physical boundary layer constant. The coupled
  // interior, including the actual endpoint, remains free to evolve.
  std::size_t cursor=0;
  const auto staticLevel=[&](const double* current,const double* matching) {
    if (!EqualField(current,matching)) Stop("StaticReservoirLevelMismatch");
    if (startup) staticReference.insert(staticReference.end(),current,current+3);
    else if (cursor+3>staticReference.size() || !EqualField(current,staticReference.data()+cursor))
      Stop("StaticReservoirFieldChanged");
    cursor+=3;
  };
  const int* n=Magnetization::BlockCells;
  for (auto* block=mesh->ParallelNodesDistributionList[ThisThread];block;block=block->nextNodeThisThread) {
    if (!block->block || !block->IsUsedInCalculationFlag) continue;
    if (!isStatic) {
      bool outer=false;
      for (int d=0;d<3;++d) outer|=block->xmin[d]==mesh->xGlobalMin[d] || block->xmax[d]==mesh->xGlobalMax[d];
      if (!outer) continue;
    }
    const auto onBoundary=[&](int i,int j,int k,bool corner) {
      const int ijk[3]={i,j,k};
      for (int d=0;d<3;++d) {
        if (ijk[d]==0 && block->xmin[d]==mesh->xGlobalMin[d]) return true;
        if (ijk[d]==n[d]-(corner ? 0 : 1) && block->xmax[d]==mesh->xGlobalMax[d]) return true;
      }
      return false;
    };
    for (int k=0;k<n[2];++k) for (int j=0;j<n[1];++j) for (int i=0;i<n[0];++i) {
      if (!isStatic && !onBoundary(i,j,k,false)) continue;
      auto* cell=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      if (!cell && isStatic) continue;  // Cut-out cells have no prescribed coefficients.
      const auto* store=Store(cell);
      const auto* now=FieldAt(store,magnetic,CurrentBOffset);
      const auto* previous=FieldAt(store,magnetic,PrevBOffset);
      if (isStatic) staticLevel(now,previous);
      else if (cell->bc_type.type!=Mesh::BCTypeDirichlet || !EqualField(now,homogeneousB.data()) ||
          !EqualField(previous,homogeneousB.data())) Stop("HomogeneousReservoirMagneticMismatch");
    }
    for (int k=0;k<=n[2];++k) for (int j=0;j<=n[1];++j) for (int i=0;i<=n[0];++i) {
      if (!isStatic && !onBoundary(i,j,k,true)) continue;
      auto* corner=block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      if (!corner && isStatic) continue;
      const auto* store=Store(corner);
      const auto* now=FieldAt(store,electric,CurrentEOffset);
      const auto* half=FieldAt(store,electric,OffsetE_HalfTimeStep);
      constexpr double zero[3]={};
      if (isStatic) staticLevel(now,half);
      else if (corner->bc_type.type!=Mesh::BCTypeDirichlet || !EqualField(now,zero) || !EqualField(half,zero))
        Stop("HomogeneousReservoirElectricMismatch");
    }
  }
  if (isStatic && cursor!=staticReference.size()) Stop("StaticReservoirMeshChanged");
}

bool ReadFields(Face& field,double* x,Block* block,double* previousB=nullptr,
    bool checkStatic=false,bool checkHomogeneousFace=false) {
  for (int d=0;d<3;++d) if (!(block->xmin[d]<=x[d] && x[d]<=block->xmax[d])) return false;
  Magnetization::Stencil magnetic;
  if (Magnetization::TryBuildStencil(x,block,magnetic)) return false;
  if (checkStatic || checkHomogeneousFace) {
    const auto relative=CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
    for (int n=0;n<magnetic.size;++n) {
      const auto* store=Store(magnetic.center[n]);
      const auto* now=FieldAt(store,relative,CurrentBOffset);
      const auto* previous=FieldAt(store,relative,PrevBOffset);
      if (checkStatic && !EqualField(now,previous)) return false;
      if (checkHomogeneousFace && (!EqualField(now,homogeneousB.data()) ||
          !EqualField(previous,homogeneousB.data()))) Stop("HomogeneousReservoirFaceMagneticMismatch");
    }
  }
  Magnetization::Gather(magnetic,CurrentBOffset,field.B,field.gradB);
  if (previousB) Magnetization::Gather(magnetic,PrevBOffset,previousB,nullptr);

  // The production corner builder returns an empty stencil where the
  // fields are absent. The sender can report that condition and forward.
  InterpolationRoutines::CornerBased::cStencil electric;
  InterpolationRoutines::CornerBased::InitStencil(x,block,electric);
  if (electric.Length<=0) return false;
  if (checkStatic) {
    const auto relative=CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
    for (int n=0;n<electric.Length;++n) {
      const auto* store=Store(electric.cell[n]);
      if (!EqualField(FieldAt(store,relative,CurrentEOffset),FieldAt(store,relative,OffsetE_HalfTimeStep))) return false;
    }
  }
  GetGCElectricField(field.E,x,block,CurrentEOffset);
  return true;
}

Kin::Result CheckEndpoint(Face& field,double* x,Block* node,const Kin::Reservoir& plasma,
    double vParallel,double mu,bool evaluateKernel) {
  double* previous=nullptr;
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  double previousB[3];
  if (evaluateKernel) previous=previousB;
#endif
  // Only the authoritative owner decides whether the endpoint's two
  // samples support the static contract. A stale routable sender copy
  // still cannot veto forwarding (D36).
  if (!ReadFields(field,x,node,previous,evaluateKernel && inletScope==Scope::StaticMatchingFields) ||
      (previous && !GCI::finite3(previous))) return {Kin::Status::InvalidField};
  double torsion;
  const auto support=Kin::CheckTorsion(field,plasma.q,plasma.m,vParallel,torsion);
  if (!support || !evaluateKernel) return support;
  const double* rate=nullptr;
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  double directionRate[3];
  const double historyDt=GYROKINETIC::Dbdt::CheckMagneticHistory(plasma.dt);
  const auto history=GCI::ComputeTangentDirectionRate(field.B,previousB,historyDt,directionRate);
  if (history!=GCI::Status::Success) return {Kin::Status::KernelFailure,history};
  rate=directionRate;
#endif
  GCI::cResponse response;
  const auto code=GCI::ComputeImplicitResponse(field.B,field.gradB,vParallel,mu,plasma.q,plasma.m,
      plasma.dt,plasma.theta,field.E,GCI::PolarizationEnabled,response,rate);
  return code==GCI::Status::Success ? Kin::Result{} : Kin::Result{Kin::Status::KernelFailure,code};
}

Kin::Reservoir SpeciesState(int species) {
  const auto units=Units::ParticleChargeMass(species);
  Kin::Reservoir plasma{};
  plasma.q=units.qCode;
  plasma.m=units.mCode;
  plasma.dt=dtTotal;
  plasma.theta=theta;
  return plasma;
}

double AbsB(const Face& field) {
  return std::sqrt(field.B[0]*field.B[0]+field.B[1]*field.B[1]+field.B[2]*field.B[2]);
}

void ElectricDrift(const Face& field,double b,const double* unit,double* vE) {
  // Use (E × b)/|B| as in the solver energy. Forming E × B and
  // dividing by |B|^2 can overflow with representable drift components.
  vE[0]=(field.E[1]*unit[2]-field.E[2]*unit[1])/b;
  vE[1]=(field.E[2]*unit[0]-field.E[0]*unit[2])/b;
  vE[2]=(field.E[0]*unit[1]-field.E[1]*unit[0])/b;
}

double Energy(const Face& field,const Kin::Reservoir& plasma,double vParallel,double mu,double weight) {
  const double b=AbsB(field);
  double w=0.5*plasma.m*vParallel*vParallel+mu*b;
  if (GCI::PolarizationEnabled) {
    const double unit[3]={field.B[0]/b,field.B[1]/b,field.B[2]/b};
    double vE[3];
    ElectricDrift(field,b,unit,vE);
    w+=0.5*plasma.m*(vE[0]*vE[0]+vE[1]*vE[1]+vE[2]*vE[2]);
  }
  return weight*w;
}

bool Routable(Block* block) {
  if (!block || !block->block || !block->IsUsedInCalculationFlag) return false;
  const int rank=block->Thread;
  if (rank==ThisThread) return true;
  auto* mesh=Mesh::mesh;
  if (rank<0 || rank>=nTotalThreads || !mesh->ParallelSendRecvMap[ThisThread][rank]) return false;
  for (auto* peer=mesh->DomainBoundaryLayerNodesList[rank];peer;peer=peer->nextNodeThisThread) {
    if (peer==block) return true;
  }
  return false;
}

Block* FindEndpoint(double* end,Block* hint) {
  auto* mesh=Mesh::mesh;
  auto* node=mesh->findTreeNode(end,hint);
  if (node && Geometry::Contains(end,node->xmin,node->xmax)) return node;

  // Repair only rounding at the outside integer index of the mesh.
  // Keep the exact stored position for the subsequent owner and cell
  // tests. No leaf allocation or exchange-mask condition is relaxed.
  const auto* root=mesh->rootTree;
  int index[3];
  bool repaired=false;
  for (int d=0;d<3;++d) {
    index[d]=static_cast<int>(std::floor((end[d]-mesh->xGlobalMin[d])/mesh->dx_max_refinment[d]));
    const int lower=root->xMinGlobalIndex[d],upper=lower+root->NodeGeometricSizeIndex;
    if (index[d]==upper && Geometry::WithinIndexRoundoff(end[d],mesh->xGlobalMax[d],mesh->xGlobalMin[d])) {
      --index[d];
      repaired=true;
    }
    else if (index[d]==lower-1 && Geometry::WithinIndexRoundoff(end[d],mesh->xGlobalMin[d],mesh->xGlobalMax[d])) {
      ++index[d];
      repaired=true;
    }
  }
  if (!repaired) return nullptr;
  node=mesh->findTreeNode(index,hint);
  return node && Geometry::Contains(end,node->xmin,node->xmax) ? node : nullptr;
}

void Populate(PB::byte* data,const Crossing& event,const Face& face,const Kin::Reservoir& plasma,
    const double* x,const double* velocity) {
  PB::SetI(event.species,data);
  double position[3]={x[0],x[1],x[2]},transport[3]={velocity[0],velocity[1],velocity[2]};
  PB::SetX(position,data);
  PB::SetV(transport,data);
  PB::SetVParallel(event.vParallel,data);
  PB::SetMagneticMoment(event.mu,data);
  const double b=AbsB(face);
  double drift[3];
  for (int d=0;d<3;++d) drift[d]=velocity[d]-event.vParallel*face.B[d]/b;
  GYROKINETIC::SetV_drift(drift,data);
  PB::SetIndividualStatWeightCorrection(1.0,data);
  const double perpendicular=std::sqrt(2*event.mu*b/plasma.m);
  if (!GCI::finite3(drift) || !std::isfinite(perpendicular)) StopEvent("NonFiniteBirthState",event.key);
  PB::SetVNormal(perpendicular,data);
#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
  SetIdentifier(data,MakeIdentifier(Origin::Inlet,event.key.element,event.key.step,event.key.ordinal));
#endif
}

bool HandleSurfaceContact(const Crossing& event,Block* faceBlock,const Face& face,
    const Kin::Reservoir& plasma,const double* xFace,const double* endpoint,const double* velocity) {
  auto* sphere=Mover::GetRegisteredInternalSphere();
  const double* center=sphere ? sphere->OriginPosition : nullptr;
  double radius=sphere ? sphere->Radius : 0.0;
#if _TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_ && _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  static const double targetCenter[3]={0.0,0.0,0.0};
  center=targetCenter;
  radius=_RADIUS_(_TARGET_);
#endif
  if (!center) return false;
  double x[3]={endpoint[0],endpoint[1],endpoint[2]};
  if (!Mover::SphereContactPoint(xFace,x,center,radius)) return false;
  auto* node=Mesh::mesh->findTreeNode(x,faceBlock);
  if (!node || !node->block || node->Thread!=ThisThread) StopEvent("NonlocalInletSurfaceContact",event.key);
  if (!sphere || !sphere->ParticleSphereInteraction) StopEvent("MissingInletSurfaceCallback",event.key);

  Face field{};
  if (!ReadFields(field,x,node)) StopEvent("InletSurfaceFieldsUnavailable",event.key);
  const double b=AbsB(field);
  if (!(b>0) || !std::isfinite(b) || !GCI::finite3(field.E)) StopEvent("InvalidInletSurfaceFields",event.key);
  const double unit[3]={field.B[0]/b,field.B[1]/b,field.B[2]/b};
  double vE[3];
  ElectricDrift(field,b,unit,vE);
  const double base=node->block->GetLocalParticleWeight(event.species);
  const double correction=event.representedWeight/base;
  const double perpendicular=std::sqrt(2*event.mu*b/plasma.m);
  const long ptr=PB::GetNewParticle(true);
  SurfaceLoss::Contact record{ptr,event.species,SurfaceLoss::Stage::InletPreStep,
      {xFace[0],xFace[1],xFace[2]},{endpoint[0],endpoint[1],endpoint[2]},
      {velocity[0],velocity[1],velocity[2]},{x[0],x[1],x[2]}};
  auto& budget=record.budget;
  budget.charge=event.representedWeight*plasma.q;
  // W_gc = m*v_parallel^2/2 + mu*|B| (+ m*|v_E|^2/2 with polarization).
  // The inlet contact uses E^{n+1}, B^{n+1}, just like its first deposit.
  budget.energy=Energy(field,plasma,event.vParallel,event.mu,event.representedWeight);
  for (int d=0;d<3;++d) budget.momentum[d]=event.representedWeight*plasma.m*(event.vParallel*unit[d]+vE[d]);
  if (!(base>0) || !(correction>0) || !std::isfinite(correction) || !std::isfinite(perpendicular) ||
      !std::isfinite(budget.charge) || !std::isfinite(budget.energy) || !GCI::finite3(budget.momentum.data()))
    StopEvent("InvalidInletSurfaceBudget",event.key);
  if (sphere->GetTotalSurfaceElementsNumber()>0) {
    long zenith,azimuth;
    sphere->GetSurfaceElementProjectionIndex(x,zenith,azimuth);
    record.element=sphere->GetLocalSurfaceElementNumber(zenith,azimuth);
  }

  // The callback receives the same particle interface as a mover hit.
  // This record has no cell-list or tracker entry and has one disposer.
  auto* data=PB::GetParticleDataPointer(ptr);
  Populate(data,event,face,plasma,x,velocity);
  PB::SetVNormal(perpendicular,data);
  PB::SetIndividualStatWeightCorrection(correction,data);
  double age=event.age;
  if (sphere->ParticleSphereInteraction(event.species,ptr,x,PB::GetV(data),age,node,sphere)!=
      _PARTICLE_DELETED_ON_THE_FACE_) StopEvent("NonAbsorbingInletSurfaceCallback",event.key);
  record.absorbed=true;
  budget.absorbed=1;
  SurfaceLoss::Record(record);
  Record(event.key,Outcome::BodyContact,event.species,event.representedWeight,budget.energy,record.point.data());
  PB::DeleteParticle(ptr);
  return true;
}

void Accept(const Key& key,PB::byte* data,Block* node,const Face& field,const Kin::Reservoir& plasma,double weight) {
  const int species=PB::GetI(data);
  const double base=node->block->GetLocalParticleWeight(species);
  const double correction=weight/base;
  const double perpendicular=std::sqrt(2*PB::GetMagneticMoment(data)*AbsB(field)/plasma.m);
  const double energy=Energy(field,plasma,PB::GetVParallel(data),PB::GetMagneticMoment(data),weight);
  if (!(base>0) || !(correction>0) || !std::isfinite(correction) ||
      !std::isfinite(perpendicular) || !std::isfinite(energy)) StopEvent("InvalidOwnerBirthState",key);
  PB::SetIndividualStatWeightCorrection(correction,data);
  PB::SetVNormal(perpendicular,data);
  WritePending(data,Pending{});
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  GYROKINETIC::Dbdt::CommitGCVelocity(data,PB::GetV(data));
#endif
#if _PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_
  PIC::ParticleTracker::InitParticleID(data);
  PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(PB::GetX(data),PB::GetV(data),species,data,node);
#endif
  Record(key,Outcome::Accepted,species,weight,energy,PB::GetX(data));
}
#endif
}

void InitParticleExtensions() {
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
  if (pendingOffset<0) ParticleBuffer::RequestDataStorage(pendingOffset,sizeof(Pending),alignof(Pending));
#endif
#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
  if (identifierOffset<0)
    ParticleBuffer::RequestDataStorage(identifierOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
#endif
}

void MarkTimeAdvanceStarted() {
  if (!timeAdvanceStarted.load(std::memory_order_relaxed))
    timeAdvanceStarted.store(true,std::memory_order_relaxed);
}

void CheckLegacyCreation(int species) {
  if (timeAdvanceStarted.load(std::memory_order_relaxed) && GYROKINETIC::IsGuidingCenterSpecies(species))
    Stop("LateLegacyCreation");
}

bool CanCheckpoint() {
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
  return phase==Phase::Idle;
#else
  return true;
#endif
}

#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
void CheckCheckpointParticle(const ParticleBuffer::byte* data) {
  const auto pending=ReadPending(data);
  if (pending.active) StopEvent("PendingParticleInCheckpoint",pending.key);
}

void CheckDepositParticle(const ParticleBuffer::byte* data) {
  const auto pending=ReadPending(data);
  if (pending.active) StopEvent("PendingParticleReachedDeposit",pending.key);
}
#endif

std::uint64_t ParticleLayoutTag() {
  std::uint64_t pending=0,identifier=0;
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
  pending=PersistentFormat::LayoutIdentity({0x443336,1,static_cast<std::uint64_t>(pendingOffset),sizeof(Pending),
      offsetof(Pending,key),sizeof(Key),offsetof(Key,element),offsetof(Key,step),offsetof(Key,ordinal),
      offsetof(Pending,weight),sizeof(double),offsetof(Pending,active),sizeof(std::uint64_t)});
#endif
#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
  if (!locationCount) Stop("MissingIdentifierRanges");
  identifier=PersistentFormat::LayoutIdentity({0x443337,1,static_cast<std::uint64_t>(identifierOffset),
      sizeof(std::uint64_t),locationCount,stepCount,ordinalCount});
#endif
  return pending || identifier ? PersistentFormat::LayoutIdentity({pending,identifier}) : 0;
}

#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
void SetIdentifierRanges(std::uint64_t locations,std::uint64_t steps,std::uint64_t ordinals) {
  if (locationCount || !locations || !steps || !ordinals ||
      locations>originBit/steps || locations*steps>originBit/ordinals) Stop("InvalidIdentifierRanges");
  locationCount=locations; stepCount=steps; ordinalCount=ordinals;
}

std::uint64_t MakeIdentifier(Origin origin,std::uint64_t location,std::uint64_t step,std::uint64_t ordinal) {
  if ((origin!=Origin::Initial && origin!=Origin::Inlet) || (origin==Origin::Initial && step!=0) ||
      location>=locationCount || step>=stepCount || ordinal>=ordinalCount) Stop("InvalidIdentifierKey");
  // Two high bits distinguish initial particles, inlet products and
  // reserved descendants. The remaining field uses checked mixed radix.
  return static_cast<std::uint64_t>(origin)*originBit+(location*stepCount+step)*ordinalCount+ordinal;
}

void SetIdentifier(ParticleBuffer::byte* data,std::uint64_t identifier) {
  if (identifierOffset<0 || identifier==0 || Identifier(data)!=0) Stop("InvalidIdentifierAssignment");
  std::memcpy(data+identifierOffset,&identifier,sizeof identifier);
}

std::uint64_t Identifier(const ParticleBuffer::byte* data) {
  if (identifierOffset<0) Stop("IdentifierStorageUnavailable");
  std::uint64_t id;
  std::memcpy(&id,data+identifierOffset,sizeof id);
  return id;
}
#endif

#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
Observer Observe=nullptr;

const std::array<Tally,static_cast<unsigned>(Outcome::Count)>& StepTallies() {return tallies;}

void Configure(Scope scope,BeforeDeposit callback,const double* homogeneousB0) {
  if (phase!=Phase::Idle) Stop("ReconfiguredDuringInjection");
  if (scope!=Scope::StaticMatchingFields && scope!=Scope::HomogeneousFdB0) Stop("InvalidReservoirScope");
  if (scope==Scope::HomogeneousFdB0) {
    if (!homogeneousB0 || !GCI::finite3(homogeneousB0) ||
        !(std::hypot(homogeneousB0[0],homogeneousB0[1],homogeneousB0[2])>0)) Stop("InvalidHomogeneousReservoirField");
    if (configured && !EqualField(homogeneousB0,homogeneousB.data())) Stop("HomogeneousReservoirFieldChanged");
    std::copy_n(homogeneousB0,3,homogeneousB.begin());
  }
  else if (homogeneousB0) Stop("InvalidStaticReservoirField");
  if (configured && scope!=inletScope) Stop("ReservoirScopeChanged");
  inletScope=scope;
  ValidateScope(!configured);
  injectionCallback=callback;
  configured=true;
}

void RunBeforeParticleExchange() {
  if (!configured) return;
  if (phase!=Phase::Idle || pendingOffset<0 || DoDivECorrection) Stop("InvalidInjectionPhase");
  ValidateScope(false);
  tallies={};
  phase=Phase::Sampling;
  if (injectionCallback) injectionCallback();
  phase=Phase::OwnerValidation;
}

Face GatherFace(double x[3],const double outward[3],Block* block) {
  if (!configured) Stop("ReservoirScopeNotConfigured");
  if (!block || block->Thread!=ThisThread || !Routable(block)) Stop("InletFaceNotOwned");
  auto* mesh=Mesh::mesh;
  int normalAxis=-1;
  for (int d=0;d<3;++d) {
    if (!(std::isfinite(x[d]) && block->xmin[d]<=x[d] && x[d]<=block->xmax[d])) Stop("InvalidInletFacePoint");
    if (outward[d]==0) continue;
    if (normalAxis!=-1 || (outward[d]!=-1 && outward[d]!=1)) Stop("InvalidInletNormal");
    normalAxis=d;
  }
  if (normalAxis==-1) Stop("InvalidInletNormal");
  const double boundary=outward[normalAxis]<0 ? mesh->xGlobalMin[normalAxis] : mesh->xGlobalMax[normalAxis];
  if (x[normalAxis]!=boundary) Stop("InletPointNotOnDomainFace");
  Face field{};
  std::copy_n(outward,3,field.outward);
  if (!ReadFields(field,x,block,nullptr,inletScope==Scope::StaticMatchingFields,inletScope==Scope::HomogeneousFdB0))
    Stop("InletFaceFieldsUnavailable");
  if (inletScope==Scope::HomogeneousFdB0 &&
      (field.E[0]!=0 || field.E[1]!=0 || field.E[2]!=0)) Stop("NonzeroHomogeneousInletElectricField");
  return field;
}

void Submit(const Crossing& event,Block* faceBlock) {
  if (phase!=Phase::Sampling) StopEvent("CrossingOutsideInletCallback",event.key);
  if (event.species<0 || event.species>=nTotalSpecies || !GYROKINETIC::IsGuidingCenterSpecies(event.species) ||
      !(event.age>0 && event.age<=dtTotal) || !(event.representedWeight>0) ||
      !std::isfinite(event.representedWeight)) StopEvent("InvalidCrossing",event.key);
  double xFace[3]={event.face[0],event.face[1],event.face[2]},velocity[3];
  const auto face=GatherFace(xFace,event.outward,faceBlock);
  const auto plasma=SpeciesState(event.species);
  const auto transport=Kin::Transport(face,plasma,event.vParallel,event.mu,velocity);
  if (!transport) StopEvent("InvalidInletResponse",event.key,transport);
  const double vn=velocity[0]*event.outward[0]+velocity[1]*event.outward[1]+velocity[2]*event.outward[2];
  if (!(vn<0)) StopEvent("NonInflowCrossing",event.key);
  const double energy=Energy(face,plasma,event.vParallel,event.mu,event.representedWeight);
  if (!std::isfinite(energy)) StopEvent("InvalidCrossingEnergy",event.key);
  Record(event.key,Outcome::Crossing,event.species,event.representedWeight,energy,xFace);

  // Euler pre-step, X_p = X_f + age*V_D33. Classify the segment
  // against the physical domain before attempting a mesh lookup.
  auto* mesh=Mesh::mesh;
  double end[3];
  const auto where=Geometry::Advance(xFace,velocity,event.age,mesh->xGlobalMin,mesh->xGlobalMax,end);
  if (where==Geometry::Result::NonFinite) StopEvent("NonFiniteEndpoint",event.key);
  if (HandleSurfaceContact(event,faceBlock,face,plasma,xFace,end,velocity)) return;
  if (where==Geometry::Result::Exit) {
    Record(event.key,Outcome::DomainExit,event.species,event.representedWeight,energy,end);
    return;
  }
  auto* node=FindEndpoint(end,faceBlock);
  if (!Routable(node)) StopEvent("OutsideParticleExchangeLayer",event.key);
  int i,j,k;
  if (Mesh::mesh->FindCellIndex(end,i,j,k,node,false)==-1) StopEvent("MissingEndpointCell",event.key);
  const bool local=node->Thread==ThisThread;
  Face endpoint{};
  const auto status=CheckEndpoint(endpoint,end,node,plasma,event.vParallel,event.mu,local);
  if (local && !status) {
    if (status.status==Kin::Status::OutOfSupport) {
      Record(event.key,Outcome::Excluded,event.species,event.representedWeight,0,end,status);
      return;
    }
    StopEvent("InvalidLocalEndpoint",event.key,status);
  }

  // GetNewParticle(head) installs both links. Tracking is initialized
  // only after final acceptance, so a rejected record cannot emit a point.
  long& head=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
  auto* data=PB::GetParticleDataPointer(PB::GetNewParticle(head,true));
  Populate(data,event,face,plasma,end,velocity);
  if (local) Accept(event.key,data,node,endpoint,plasma,event.representedWeight);
  else {
    Record(event.key,Outcome::SenderDiagnostic,event.species,event.representedWeight,energy,end,status);
    WritePending(data,{event.key,event.representedWeight,1});
  }
}

void ResolveAfterParticleExchange() {
  if (phase!=Phase::OwnerValidation) return;
  constexpr int cellCount=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;
  for (auto* node=Mesh::mesh->ParallelNodesDistributionList[ThisThread];node;node=node->nextNodeThisThread) {
    if (!node->block) continue;
    for (int cell=0;cell<cellCount;++cell) {
      long& head=node->block->FirstCellParticleTable[cell];
      for (long ptr=head,next;ptr!=-1;ptr=next) {
        auto* data=PB::GetParticleDataPointer(ptr);
        next=PB::GetNext(data);
        const auto pending=ReadPending(data);
        if (!pending.active) continue;
        const int species=PB::GetI(data);
        const auto plasma=SpeciesState(species);
        auto* x=PB::GetX(data);
        if (!Geometry::Contains(x,Mesh::mesh->xGlobalMin,Mesh::mesh->xGlobalMax) ||
            !Geometry::Contains(x,node->xmin,node->xmax)) StopEvent("InvalidOwnerEndpointGeometry",pending.key);
        Face endpoint{};
        const auto status=CheckEndpoint(endpoint,x,node,plasma,PB::GetVParallel(data),PB::GetMagneticMoment(data),true);
        if (status) Accept(pending.key,data,node,endpoint,plasma,pending.weight);
        else if (status.status==Kin::Status::OutOfSupport) {
          Record(pending.key,Outcome::Excluded,species,pending.weight,0,x,status);
          PB::DeleteParticle(ptr,head);
        }
        else StopEvent("InvalidOwnerEndpoint",pending.key,status);
      }
    }
  }
  phase=Phase::Idle;
}
#endif

}
#endif
