#include "pic.h"
#include "Exosphere.dfn"
#include "sphere_particle_boundary.h"
#include "particle_weight_transport.h"
#include "standalone_restart.h"
#include "particle_units.h"
#if _MESH_DIMENSION_ == 3
#include "insulating_body_charge.h"
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary {
namespace {
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
Policy selected=Policy::Absorb;
GeometryModel geometryModel=GeometryModel::Trajectory;
bool configured=false,initialized=false,inSweep=false;
int offset=-1;
long meshGeneration=-1;

void Require(bool condition,const char* message) {
  if (!condition) exit(__LINE__,__FILE__,message);
}
int AllocateBudget(int first) {
  Require(offset<0 && first>=0 && first%alignof(double)==0,"sphere particle boundary: invalid charge slot");
  offset=first;
  return sizeof(double);
}

#if _MESH_DIMENSION_ == 3
// Each contact is charged to the physical Cartesian cell containing the
// first intersection with the stationary sphere. The owner may differ
// from the rank pushing the marker. Map the common leaf tree to consecutive
// offsets on each owner. Only blocks overlapping the surface need workspace.
constexpr int nx=_BLOCK_CELLS_X_,ny=_BLOCK_CELLS_Y_,nz=_BLOCK_CELLS_Z_;
constexpr int cellsPerBlock=nx*ny*nz;
std::unordered_map<Block*,int> firstSlot;
std::vector<double*> owned;
std::vector<double> localBudget;
MPI_Win window=MPI_WIN_NULL;
void IndexSurface(Block* node,cInternalSphericalData* sphere,std::vector<int>& counts) {
  if (!node) return;
  if (node->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) {
    for(auto* child:node->downNode) IndexSurface(child,sphere,counts);
    return;
  }
  if(!node->IsUsedInCalculationFlag) return;
  long double nearest=0,farthest=0;
  for(int d=0;d<3;++d) {
    const long double low=node->xmin[d]-sphere->OriginPosition[d],high=node->xmax[d]-sphere->OriginPosition[d];
    const long double near=std::max({low,-high,0.L}),far=std::max(std::abs(low),std::abs(high));
    nearest+=near*near;farthest+=far*far;
  }
  const long double radius2=static_cast<long double>(sphere->Radius)*sphere->Radius;
  // Include blocks tangent to the analytic sphere despite rounding of the
  // mover's contact point. Processing a few extra cells changes no decision.
  const long double margin=128*std::numeric_limits<double>::epsilon()*std::max({radius2,farthest,nearest});
  if(nearest>radius2+margin || farthest<radius2-margin) return;
  int& count=counts.at(node->Thread);
  Require(count<=std::numeric_limits<int>::max()-cellsPerBlock,"sphere particle boundary: too many surface-block cells");
  firstSlot.emplace(node,count);
  count+=cellsPerBlock;
  if(node->Thread!=ThisThread) return;
  Require(node->block,"sphere particle boundary: missing physical owner block");
  for(int k=0;k<nz;++k) for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
    auto* centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    Require(centre,"sphere particle boundary: requires full-cell field-through-body mesh");
    owned.push_back(reinterpret_cast<double*>(centre->GetAssociatedDataBufferPointer()+offset));
  }
}
void Initialize() {
  Require(offset>=0,"sphere particle boundary: select policy before centre allocation");
  auto* sphere=Mover::GetRegisteredInternalSphere();
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  Require(sphere && Mesh::mesh->InternalBoundaryList.size()==1,"sphere particle boundary: requires one stationary registered sphere");
#else
  Require(false,"sphere particle boundary: no internal-boundary support in this build");
#endif
  Mover::RequireECSIMFullOrbitMover();
  bool negative=false,positive=false;
  for(int s=0;s<nTotalSpecies;++s) {
    const double charge=Units::ParticleChargeMass(s).qGaussian;
    negative|=charge<0;positive|=charge>0;
  }
  Require(negative && positive,"sphere particle boundary: ambipolar collection needs both charge signs");
  std::vector<int> counts(nTotalThreads);
  IndexSurface(Mesh::mesh->rootTree,sphere,counts);
  Require(!firstSlot.empty(),"sphere particle boundary: no surface cells");
  meshGeneration=Mesh::mesh->nMeshModificationCounter;
  // StandaloneRestart restores the static centre slots before its first
  // physical push. On a fresh launch all budget cells start uncharged.
  if(StandaloneRestart::phase==StandaloneRestart::Phase::Fresh)
    for(double* slot:owned) *slot=0.;
  localBudget.resize(owned.size());
  initialized=true;
}
bool Admits(double cellCharge,double incidentCharge) {
  Require(std::isfinite(cellCharge),"sphere particle boundary: nonfinite cell budget");
  // Q_c = sum of signed represented charges previously collected in this
  // contact cell, including accepted arrivals earlier in the same sweep.
  // q = q_species * W_base(launch) * W_individual is the incoming charge.
  // Both have the same solver charge units. The thresholds apply BEFORE
  // the impact, to the entire indivisible marker:
  //   q > 0: accept for Q_c < q;       equality reflects.
  //   q < 0: accept for Q_c >= |q|/2;  equality collects.
  // On acceptance Q_c <- Q_c + q; on reflection retain Q_c. Thus at the
  // negative threshold the new budget is -|q|/2. Clamping it to zero, or
  // capping the result of a positive collection at q, loses charge. As a
  // check, successive impacts +a,+a,-2a (a>0) into an initially empty cell
  // are collected, reflected, collected, leaving -a. Neutrals bypass Admits.
  return incidentCharge>0 ? cellCharge<incidentCharge :
         static_cast<long double>(cellCharge)>=-.5L*incidentCharge;
}
void Transfer(bool put,int owner,int address,double* value,int count) {
  const int err=put ? MPI_Put(value,count,MPI_DOUBLE,owner,address,count,MPI_DOUBLE,window)
                    : MPI_Get(value,count,MPI_DOUBLE,owner,address,count,MPI_DOUBLE,window);
  Require(err==MPI_SUCCESS,"sphere particle boundary: charge transfer failed");
}
#endif
} // namespace

Policy Selection(){ return selected; }
GeometryModel Geometry(){ return geometryModel; }
const char* PolicyName() {
  switch (selected) {
  case Policy::Absorb: return "absorb";
  case Policy::Ambipolar: return "ambipolar";
  case Policy::Reflect: return "reflect";
  }
  return "invalid";
}
int BudgetOffset(){return offset;}
double PublishedBaseWeight(void* block,int species) {
  return ParticleWeightTransport::PublishedBase(static_cast<Block*>(block),species);
}
void Select(Policy policy,GeometryModel geometry) {
  int low[]{static_cast<int>(policy),static_cast<int>(geometry)};
  int high[]{low[0],low[1]};
  MPI_Allreduce(MPI_IN_PLACE,low,2,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,high,2,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Require(std::equal(low,low+2,high) &&
          (policy==Policy::Absorb || policy==Policy::Ambipolar || policy==Policy::Reflect) &&
          (geometry==GeometryModel::Trajectory || geometry==GeometryModel::Endpoint),
          "sphere particle boundary: inconsistent or invalid selection");
  Require(geometry==GeometryModel::Trajectory || policy!=Policy::Ambipolar,
          "sphere particle boundary: endpoint ambipolar needs a separate cell-budget implementation");
  Require(!configured || (policy==selected && geometry==geometryModel),
          "sphere particle boundary: conflicting startup selection");
  if(configured) return;
  if (policy==Policy::Reflect || geometry==GeometryModel::Endpoint) {
    Require(_MESH_DIMENSION_==3 && _CUDA_MODE_==_OFF_ &&
            _INTERNAL_BOUNDARY_MODE_==_INTERNAL_BOUNDARY_MODE_ON_ &&
            _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_ &&
            _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_OFF_ &&
            _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_,
            "sphere particle boundary: alternative geometry or reflection requires bounded 3D host Lapenta2017");
#if _TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_
    Require(false,"sphere particle boundary: alternative geometry or reflection requires the registered sphere path");
#endif
    Mover::RequireECSIMFullOrbitMover();
#if _MESH_DIMENSION_ == 3
    Require(geometry==GeometryModel::Trajectory || !InsulatingBodyCharge::Enabled(),
            "sphere particle boundary: endpoint geometry does not supply a surface contact for retained charge");
#endif
  }
  selected=policy;
  geometryModel=geometry;
  configured=true;
  if(policy!=Policy::Ambipolar) return;
  // MPI calls during contacts require the host mover on its MPI thread.
  // The unrestricted absorption callback is independent of this MPI path.
  Require(_MESH_DIMENSION_==3 && _CUDA_MODE_==_OFF_ && _COMPILATION_MODE_==_COMPILATION_MODE__MPI_ &&
          _PIC_MOVER__MPI_MULTITHREAD_==_PIC_MODE_OFF_ && _INTERNAL_BOUNDARY_MODE_==_INTERNAL_BOUNDARY_MODE_ON_ &&
          _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_ && _PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_OFF_ &&
          _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_OFF_ && _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_ &&
          _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_,
          "sphere particle boundary: ambipolar requires bounded standalone 3D host full-orbit ECSIM with a single MPI mover thread");
#if _TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_
  Require(false,"sphere particle boundary: ambipolar continuation requires the registered host sphere path");
#endif
  IndividualModelSampling::RequestStaticCellData.push_back(AllocateBudget);
}

void BeginSweep() {
#if _MESH_DIMENSION_ == 3
  if(selected!=Policy::Ambipolar) return;
  Require(!inSweep,"sphere particle boundary: duplicate physical sweep");
  if(!initialized) Initialize();
  Require(meshGeneration==Mesh::mesh->nMeshModificationCounter,"sphere particle boundary: remapping a live admission budget is unsupported");
  ParticleWeightTransport::BeginAmbipolar();
  for(size_t i=0;i<owned.size();++i) {
    localBudget[i]=*owned[i];Require(std::isfinite(localBudget[i]),"sphere particle boundary: corrupt stored cell charge");
  }
  if(nTotalThreads>1) {
    // A step-local passive-target window serializes concurrent admission in
    // the same cell, including arrivals pushed from another rank. Exclusive
    // lock/get/test/put/unlock makes the decision indivisible. A post-push
    // additive halo alone could admit two individually allowed charges.
    double* memory=nullptr;
    const int length=static_cast<int>(owned.size());
    MPI_Win_allocate(static_cast<MPI_Aint>(length)*sizeof(double),sizeof(double),MPI_INFO_NULL,MPI_GLOBAL_COMMUNICATOR,&memory,&window);
    MPI_Win_lock(MPI_LOCK_EXCLUSIVE,ThisThread,0,window);
    if(length) Transfer(true,ThisThread,0,localBudget.data(),length);
    MPI_Win_unlock(ThisThread,window);
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  inSweep=true;
#endif
}
bool AbsorbContact(int species,long marker,double* contact,void* contactBlock) {
  if(selected==Policy::Absorb) return true;
  if(selected==Policy::Reflect) return false;
#if _MESH_DIMENSION_ == 3
  Require(inSweep && species>=0 && species<nTotalSpecies,"sphere particle boundary: impact outside active sweep");
  const double particleCharge=Units::ParticleChargeMass(species).qGaussian;
  if(particleCharge==0) return true;
  auto* node=static_cast<Block*>(contactBlock);
  Require(node && firstSlot.count(node),"sphere particle boundary: unindexed first contact");
  auto* data=ParticleBuffer::GetParticleDataPointer(marker);
  Block* launch=Mesh::mesh->findTreeNode(ParticleBuffer::GetX(data),node);
  Require(launch && launch->block && launch->Thread==ThisThread,"sphere particle boundary: missing launch weight");
  const double weight=launch->block->GetLocalParticleWeight(species)*ParticleBuffer::GetIndividualStatWeightCorrection(data);
  const double q=particleCharge*weight;
  Require(weight>0 && std::isfinite(q) && q!=0,"sphere particle boundary: invalid represented charge");
  int i,j,k;
  Require(Mesh::mesh->FindCellIndex(contact,i,j,k,node,false)>=0 && i>=0 && i<nx && j>=0 && j<ny && k>=0 && k<nz,
          "sphere particle boundary: contact outside physical cell");
  const int address=firstSlot.at(node)+i+nx*(j+ny*k), owner=node->Thread;
  double before;
  // This is a conditional update: two ranks sending +q into a cell with
  // Q_c=0 must collectively admit exactly one. Complete the remote read
  // before using 'before', then hold the same exclusive owner lock through
  // the accepted write. MPI orders access to the target; it does not sort
  // encounters by their substep contact times. Mixed weights and signs can
  // therefore produce different per-marker outcomes for different arrival
  // orders, even though each accepted event transfers its exact signed q
  // up to floating-point roundoff.
  if(nTotalThreads==1) before=localBudget.at(address);
  else {
    MPI_Win_lock(MPI_LOCK_EXCLUSIVE,owner,0,window);
    Transfer(false,owner,address,&before,1);
    MPI_Win_flush(owner,window);
  }
  const bool absorb=Admits(before,q);
  if(absorb) {
    double after=before+q;
    Require(std::isfinite(after) && after!=before,"sphere particle boundary: charge increment unresolved");
    if(nTotalThreads==1) localBudget.at(address)=after;
    else Transfer(true,owner,address,&after,1);
    // MPI_Put's origin buffer must remain live through local completion.
    if(nTotalThreads>1) MPI_Win_flush(owner,window);
  }
  if(nTotalThreads>1) MPI_Win_unlock(owner,window);
  return absorb;
#else
  Require(false,"sphere particle boundary: three-dimensional contact required");return false;
#endif
}
int Interaction(int species,long marker,double* contact,double*,double&,void* contactBlock,void*) {
  // The mover holds the pre-impact particle data until this callback returns.
  // Returning SPECULAR leaves both the admission budget and the insulating
  // density unchanged. For an accepted charged hit, record the contact shape
  // while the launch weight is still accessible, then let the mover delete
  // the marker once. Only the ambipolar policy keeps an admission budget;
  // either policy can transfer free charge to the optional insulating store.
  if(!AbsorbContact(species,marker,contact,contactBlock))
    return _PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_;
#if _MESH_DIMENSION_ == 3
  if(InsulatingBodyCharge::Enabled() && Units::ParticleChargeMass(species).qGaussian!=0)
    InsulatingBodyCharge::RecordAbsorption(species,marker,contact,static_cast<Block*>(contactBlock));
#endif
  return _PARTICLE_DELETED_ON_THE_FACE_;
}
void EndSweep() {
#if _MESH_DIMENSION_ == 3
  if(selected!=Policy::Ambipolar) return;
  Require(inSweep,"sphere particle boundary: end without physical sweep");
  if(nTotalThreads>1) {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    MPI_Win_lock(MPI_LOCK_EXCLUSIVE,ThisThread,0,window);
    if(!owned.empty()) Transfer(false,ThisThread,0,localBudget.data(),static_cast<int>(owned.size()));
    MPI_Win_unlock(ThisThread,window);
    MPI_Win_free(&window);
  }
  for(size_t i=0;i<owned.size();++i) *owned[i]=localBudget[i];
  ParticleWeightTransport::EndAmbipolar();
  inSweep=false;
#endif
}
double OwnedCharge(void* block,int i,int j,int k) {
#if _MESH_DIMENSION_ == 3
  auto* node=static_cast<Block*>(block);
  Require(initialized && !inSweep && node && node->Thread==ThisThread && i>=0 && i<nx && j>=0 && j<ny && k>=0 && k<nz,
          "sphere particle boundary: read requires an owned cell after the sweep");
  const auto p=firstSlot.find(node);
  return p==firstSlot.end() ? 0. : *owned.at(p->second+i+nx*(j+ny*k));
#else
  Require(false,"sphere particle boundary: three dimensions required");return 0.;
#endif
}
}
