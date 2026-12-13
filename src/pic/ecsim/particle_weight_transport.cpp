#include "particle_weight_transport.h"
#include "bounded_openmp.h"
#include "sphere_particle_boundary.h"
#include <climits>
#include <cmath>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ParticleWeightTransport {
bool trackingBirths=false;
namespace {
static_assert(_PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_==_PIC_MODE_OFF_ ||
              _PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_==_PIC_MODE_ON_,
              "conservative weight transport expects _PIC_MODE_OFF_ or _PIC_MODE_ON_");
bool conservative=_PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_==_PIC_MODE_ON_;
bool neighborExchange=false;
bool active=false,planned=false,moving=false,started=false;
unsigned long generation=0;
constexpr bool localBases=_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ ||
                          _SIMULATION_PARTICLE_WEIGHT_MODE_==_SINGLE_LOCAL_PARTICLE_WEIGHT_;
std::unordered_map<Block*,Block*> images;
std::unordered_set<long> births;
std::unordered_map<Block*,size_t> slot;
std::vector<Block*> required,serve;
std::vector<int> owner,requestCount,requestStart,serveCount,serveStart;
std::vector<double> published,answers,received;
std::vector<int> receivePeers,sendPeers;
std::vector<MPI_Request> requests;
MPI_Comm publicationCommunicator=MPI_COMM_NULL;

void Require(bool ok,const char* message) { if (!ok) exit(__LINE__,__FILE__,message); }

Block* Physical(Block* b) {
  const auto image=images.find(b);
  return image==images.end() ? b : image->second;
}

// MPI counts and displacements use int, including when the count units are
// bytes of a block identity or doubles for the species vector.
int Scaled(size_t value,size_t width) {
  Require(width>0 && value<=size_t(INT_MAX)/width,"weight transport: exchange exceeds MPI count");
  return static_cast<int>(value*width);
}
std::vector<int> Scale(const std::vector<int>& values,size_t width) {
  std::vector<int> result;
  for(int n:values) result.push_back(Scaled(n,width));
  return result;
}
std::vector<int> Offsets(const std::vector<int>& count,int& total) {
  total=0;
  std::vector<int> starts;
  for(int n:count) {
    Require(n>=0 && total<=INT_MAX-n,"weight transport: too many peer blocks");
    starts.push_back(total); total+=n;
  }
  return starts;
}

void BuildPlan() {
  namespace Periodic=BC::ExternalBoundary::Periodic;
  if (_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_)
    for(int i=0;i<Periodic::BlockPairTableLength;++i) {
      auto& p=Periodic::BlockPairTable[i];
      Require(p.RealBlock && p.GhostBlock && !p.RealBlock->IsGhostNodeFlag && p.GhostBlock->IsGhostNodeFlag &&
              images.emplace(p.GhostBlock,p.RealBlock).second,
              "weight transport: invalid periodic owner association");
    }
  // The rank needs exactly the blocks on which the normal mover can finish,
  // including its own physical blocks. A periodic ghost can be reached by
  // generic particle exchange, then mapped by the periodic particle exchange.
  // Its species weights must be obtained from the physical owner in advance.
  std::vector<std::vector<Block*>> peers(nTotalThreads);
  for(int rank=0;rank<nTotalThreads;++rank) {
    if(rank!=ThisThread && !Mesh::mesh->ParallelSendRecvMap[ThisThread][rank]) continue;
    auto* first=rank==ThisThread ? Mesh::mesh->ParallelNodesDistributionList[rank] :
                                  Mesh::mesh->DomainBoundaryLayerNodesList[rank];
    for(auto* node=first;node;node=node->nextNodeThisThread) {
      if(!node->block || !node->IsUsedInCalculationFlag) continue;
      auto* real=Physical(node);
      Require(real && real->Thread>=0 && real->Thread<nTotalThreads && real->IsUsedInCalculationFlag && !real->IsGhostNodeFlag,
              "weight transport: no physical destination owner");
      if(slot.emplace(real,slot.size()).second) {
        required.push_back(real);
        owner.push_back(real->Thread);
        if(real->Thread!=ThisThread) peers[real->Thread].push_back(real);
      }
    }
  }
  std::vector<int> ask(nTotalThreads),reply(nTotalThreads);
  std::vector<cAMRnodeID> ids;
  for(int rank=0;rank<nTotalThreads;++rank) {
    ask[rank]=Scaled(peers[rank].size(),1);
    for(auto* b:peers[rank]) ids.push_back(b->AMRnodeID);
  }
  int na,nr;
  MPI_Alltoall(ask.data(),1,MPI_INT,reply.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  auto a=Offsets(ask,na),r=Offsets(reply,nr);
  Scaled(na,sizeof(cAMRnodeID));Scaled(nr,sizeof(cAMRnodeID));
  std::vector<cAMRnodeID> incoming(nr);
  MPI_Alltoallv(ids.data(),Scale(ask,sizeof(cAMRnodeID)).data(),Scale(a,sizeof(cAMRnodeID)).data(),MPI_BYTE,
                incoming.data(),Scale(reply,sizeof(cAMRnodeID)).data(),Scale(r,sizeof(cAMRnodeID)).data(),MPI_BYTE,
                MPI_GLOBAL_COMMUNICATOR);
  for(auto id:incoming) {
    auto* b=Mesh::mesh->findAMRnodeWithID(id);
    Require(b && b->Thread==ThisThread && b->block && b==Physical(b),
            "weight transport: publication requested from incorrect owner");
    serve.push_back(b);
  }
  // Map each returned vector to a stable local slot, in identical request
  // order. The homogeneous MPI exchange carries no field or particle data.
  std::vector<Block*> ordered;
  for(auto* b:required) if(b->Thread==ThisThread) ordered.push_back(b);
  for(const auto& group:peers) ordered.insert(ordered.end(),group.begin(),group.end());
  required.swap(ordered);
  for(size_t i=0;i<required.size();++i) {slot.at(required[i])=i;owner[i]=required[i]->Thread;}
  requestCount=Scale(ask,nTotalSpecies);requestStart=Scale(a,nTotalSpecies);
  serveCount=Scale(reply,nTotalSpecies);serveStart=Scale(r,nTotalSpecies);
  if(neighborExchange) {
    for(int rank=0;rank<nTotalThreads;++rank) {
      if(requestCount[rank]) receivePeers.push_back(rank);
      if(serveCount[rank]) sendPeers.push_back(rank);
    }
    requests.resize(receivePeers.size()+sendPeers.size());
    // The rank pairs and buffer slices are fixed until the hierarchy or
    // decomposition changes. A private communicator isolates their messages
    // from the field, particle and other nonblocking exchanges in a step.
    MPI_Comm_dup(MPI_GLOBAL_COMMUNICATOR,&publicationCommunicator);
  }
  published.resize(Scaled(required.size(),nTotalSpecies));
  answers.resize(Scaled(nr,nTotalSpecies));received.resize(Scaled(na,nTotalSpecies));
  generation=Mesh::mesh->nMeshModificationCounter;
  planned=true;
}
void ReadOwner(Block* b,double* dest) {
  Require(b->Thread==ThisThread && b->block && b->IsUsedInCalculationFlag && !b->IsGhostNodeFlag,
          "weight transport: owner changed after planning");
  // Some applications leave unused species unset. Preserve their sentinel.
  // Only a species that actually enters the weight formula needs a base.
  for(int s=0;s<nTotalSpecies;++s) dest[s]=b->block->GetLocalParticleWeight(s);
}
void Publish() {
  if(!planned) BuildPlan();
  Require(generation==Mesh::mesh->nMeshModificationCounter,"weight transport: stale fixed-mesh generation");
  for(size_t j=0;j<serve.size();++j) ReadOwner(serve[j],answers.data()+j*nTotalSpecies);
  if(neighborExchange) {
    size_t next=0;
    for(int peer:receivePeers)
      MPI_Irecv(received.data()+requestStart[peer],requestCount[peer],MPI_DOUBLE,peer,0,
                publicationCommunicator,&requests[next++]);
    for(int peer:sendPeers)
      MPI_Isend(answers.data()+serveStart[peer],serveCount[peer],MPI_DOUBLE,peer,0,
                publicationCommunicator,&requests[next++]);
    if(next) MPI_Waitall(Scaled(next,1),requests.data(),MPI_STATUSES_IGNORE);
  } else {
    MPI_Alltoallv(answers.data(),serveCount.data(),serveStart.data(),MPI_DOUBLE,
                  received.data(),requestCount.data(),requestStart.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);
  }
  const size_t local=required.size()-received.size()/nTotalSpecies;
  for(size_t j=0;j<local;++j) ReadOwner(required[j],published.data()+j*nTotalSpecies);
  std::copy(received.begin(),received.end(),published.begin()+local*nTotalSpecies);
}
double Base(Block* b,int species) {
  const auto it=slot.find(b);
  Require(it!=slot.end() && owner[it->second]==b->Thread,"weight transport: missing or stale owner publication");
  return published[it->second*nTotalSpecies+species];
}
void CheckConfiguration() {
  const bool hostSweep=_COMPILATION_MODE_==_COMPILATION_MODE__MPI_ ||
       (_COMPILATION_MODE_==_COMPILATION_MODE__HYBRID_ && BoundedOpenMP::Hybrid());
  Require(_MESH_DIMENSION_==3 && _SIMULATION_TIME_STEP_MODE_==_SINGLE_GLOBAL_TIME_STEP_ &&
          _SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ &&
          _INDIVIDUAL_PARTICLE_WEIGHT_MODE_==_INDIVIDUAL_PARTICLE_WEIGHT_ON_ && _CUDA_MODE_==_OFF_ &&
          hostSweep && _PIC_MOVER__MPI_MULTITHREAD_==_PIC_MODE_OFF_ &&
          _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ &&
          !Mover::UserDefinedMoverManager && nTotalSpecies>0,
          "weight transport: requires 3D host MPI full-orbit ECSIM, individual species-local weights and single global timestep");
  Mover::RequireECSIMFullOrbitMover();
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  for(int s=0;s<nTotalSpecies;++s)
    Require(!GYROKINETIC::IsGuidingCenterSpecies(s),"weight transport: guiding-centre species unsupported");
#endif
}
}

void Enable() {
  Require(!started && !active,"weight transport: select before the first particle sweep");
  CheckConfiguration();
  conservative=true;
}
void Select(bool requested,bool neighbors) {
  Require(!started && !active && !planned,"weight transport: select before the first particle sweep");
  Require(requested || !neighbors,"weight transport: neighbors requires conservative transport");
  // Input can be read before the application finishes defining species.
  // The first sweep checks the effective mover and species classification.
  conservative=requested;
  neighborExchange=neighbors;
}
void ValidateSelection() {if(conservative) CheckConfiguration();}
bool Enabled() {return conservative;}
void RecordBirth(long marker) {births.insert(marker);}
bool Routable(Block* b) {
  if(!b || !b->block || !b->IsUsedInCalculationFlag) return false;
  if (b->Thread==ThisThread) return true;
  if (b->Thread<0 || b->Thread>=nTotalThreads || !Mesh::mesh->ParallelSendRecvMap[ThisThread][b->Thread]) return false;
  for(auto* p=Mesh::mesh->DomainBoundaryLayerNodesList[b->Thread];p;p=p->nextNodeThisThread)
    if(p==b) return true;
  return false;
}
void BeginAmbipolar() {
  if(!localBases) return;
  Require(!active,"weight transport: duplicate ambipolar publication");
  Publish();
  active=true;
}
void EndAmbipolar() {
  if(!localBases) return;
  Require(active && !moving,"weight transport: invalid ambipolar sweep end");
  active=false;
}
double PublishedBase(Block* b,int species) {
  if(!active || !b || species<0 || species>=nTotalSpecies) return 0.;
  const auto it=slot.find(Physical(b));
  if(it==slot.end()) return 0.;
  const double weight=published[it->second*nTotalSpecies+species];
  return weight>0. && std::isfinite(weight) ? weight:0.;
}
Sweep::Sweep() {
  started=true;
  if(conservative) CheckConfiguration();
  Require(!BoundedOpenMP::Hybrid() || BoundedOpenMP::pushing,
          "weight transport: bounded hybrid requires the qualified timestep sweep");
  if(!conservative && !(localBases && SphereParticleBoundary::Selection()==SphereParticleBoundary::Policy::Ambipolar)) return;
  Require(!moving,"weight transport: nested particle sweep");
  ownsPublication=!active;
  if(ownsPublication) Publish();
  // The opt-in bounded hybrid path admits no in-sweep births. Its
  // allocation guard runs before changing the particle buffer, so all
  // workers can read the published owner bases without mutable birth state.
  trackingBirths=conservative && !BoundedOpenMP::Hybrid();
  active=true;moving=true;
  static bool reported=false;
  if(conservative && !reported && ThisThread==0) {
    std::printf("FO_WEIGHT_TRANSPORT_V1 policy=owner-conservative mover=%s mesh_generation=%lu timestep=global\n",
                Mover::EffectiveECSIMFullOrbitMover(),generation);
    reported=true;
  }
}
Sweep::~Sweep() {
  if(!moving) return;
  moving=false;trackingBirths=false;births.clear();
  if(ownsPublication) active=false;
}

void Finish(long marker,int species,Block* source,Block* destination,bool reflected) {
  // The legacy ambipolar path publishes before the sweep and preserves the
  // weight of every migrant (a previously reflected marker has no tag).
  // Its sphere admission guard already disallows remapping a live budget.
  if(!active && !reflected) return;
  if(source==destination || (trackingBirths && births.count(marker))) return;
  Require(Routable(destination),"sphere transport: endpoint outside allocated particle exchange layer");
  Require(source && source->block && source->Thread==ThisThread && species>=0 && species<nTotalSpecies,
          "weight transport: invalid marker source or species");
  if(active) Require(generation==Mesh::mesh->nMeshModificationCounter,"weight transport: stale fixed-mesh generation");
  auto* real=active ? Physical(destination) : destination;
  Require(active || real->Thread==ThisThread,"sphere reflection: remote block-local particle weight requires owner conversion");
  const double from=active ? Base(source,species) : source->block->GetLocalParticleWeight(species);
  const double to=active ? Base(real,species) : real->block->GetLocalParticleWeight(species);
  Require(from>0 && to>0 && std::isfinite(from) && std::isfinite(to),"weight transport: invalid owner species base");
  if(from==to) return;
  // Exactly one surviving physical push reaches this call, after reflection
  // and before insertion into the forwarding list. Preserve N=W_old*c_old
  // using the final physical owner, so qN, mN, mNv and mN|v|^2/2 do not
  // change at a numerical interface. Long double avoids spurious overflow
  // in the intermediate product for otherwise representable corrections.
  const double c=static_cast<long double>(ParticleBuffer::GetIndividualStatWeightCorrection(marker))*from/to;
  Require(_INDIVIDUAL_PARTICLE_WEIGHT_MODE_==_INDIVIDUAL_PARTICLE_WEIGHT_ON_ &&
          c>=1.e-50 && std::isfinite(c),"weight transport: unrepresentable individual correction");
  ParticleBuffer::SetIndividualStatWeightCorrection(c,marker);
}
}
