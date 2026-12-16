#pragma once

#include "pic.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// Fixed 3-D mesh full-orbit relocation transaction. A numerical displacement
// changes X alone. It must preserve q_s W_p, v, physical particle identity and
// the physical impact count. Stage all moves before relinking a single list.
// PRECONDITION: the physical push, physical transfers and outer-boundary
// processing are complete; nobody changes the mesh, weights or particles
// between Initialize, Preflight, the scratch acceptance test and Commit.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussRelocation {
using Vec=std::array<double,3>;
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
namespace PB=PIC::ParticleBuffer;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
constexpr bool periodic=_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_;

struct Sphere { Vec centre; double radius; };

inline bool ValidSphere(const Sphere& s) {
  return std::isfinite(s.radius) && s.radius>0 &&
    std::all_of(s.centre.begin(),s.centre.end(),[](double x){return std::isfinite(x);});
}

// Nearest point of the entire segment to the centre. Tangency counts as
// contact even though two exterior endpoints may contain an interior chord.
// The test concerns only a proposed numerical move and never calls absorption.
inline bool TouchesSphere(const Vec& start,const Vec& end,const Sphere& s) {
  long double length2=0,projection=0;
  for (int d=0;d<3;++d) {
    const long double v=(long double)end[d]-start[d];
    length2+=v*v; projection+=v*((long double)s.centre[d]-start[d]);
  }
  const long double t=length2>0 ? std::clamp(projection/length2,0.L,1.L) : 0;
  long double r2=0;
  for (int d=0;d<3;++d) {
    const long double r=((long double)start[d]-s.centre[d])+t*((long double)end[d]-start[d]);
    r2+=r*r;
  }
  return r2<=(long double)s.radius*s.radius;
}

// Each centre owns a trilinear CIC hat with closed support c+[-h,h]^3.
// Protect every centre inside the sphere and every support box that touches
// its surface. The squared distance of the sphere centre to the box is the
// sum of the three squared excesses. This geometry-only mask is independent
// of how many markers have hit or where they happened to land.
inline bool ProtectedCentre(const Vec& centre,const Vec& h,const Sphere& sphere) {
  long double r2=0;
  for (int d=0;d<3;++d) {
    const long double excess=std::max(0.L,std::abs((long double)centre[d]-sphere.centre[d])-h[d]);
    r2+=excess*excess;
  }
  return r2<=(long double)sphere.radius*sphere.radius;
}

inline bool Inside(const Vec& x,const double* lo,const double* hi) {
  for (int d=0;d<3;++d) if (!(x[d]>=lo[d] && x[d]<hi[d])) return false;
  return true;
}

// Geometry and particle weights are taken from physical owners. A ghost
// block's cached weight can lag its owner, and a periodic image is never the
// final owner. The independent ledger must use W_new=w_base,new*w_ind,new.
// Replicating block weights is suitable for these small verification meshes.
struct Layout {
  enum class Scope { Uniform, FixedBoundedTwoLevels };
  Vec origin{},upper{},spacing{};
  std::vector<Block*> blocks;
  std::unordered_map<Block*,size_t> index;
  std::unordered_map<Block*,Block*> imageToReal;
  std::vector<double> base;
  int meshGeneration=-1,nSpecies=0;
  bool mixed=false;

  void AddLeaves(Block* b) {
    if (b->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) {
      for (auto* child:b->downNode) if (child) AddLeaves(child);
      return;
    }
    if (!b->IsUsedInCalculationFlag || imageToReal.count(b)) return;
    index.emplace(b,blocks.size()); blocks.push_back(b);
  }

  void Initialize(int speciesCount,Scope scope=Scope::Uniform) {
    if (speciesCount!=PIC::nTotalSpecies || speciesCount<=0)
      exit(__LINE__,__FILE__,"Gauss relocation: invalid species count");
    *this=Layout{};
    meshGeneration=Mesh::mesh->nMeshModificationCounter;
    nSpecies=speciesCount;
    for (int d=0;d<3;++d) {
      origin[d]=periodic ? Periodic::xminOriginal[d] : Mesh::mesh->xGlobalMin[d];
      upper[d]=periodic ? Periodic::xmaxOriginal[d] : Mesh::mesh->xGlobalMax[d];
    }
    if (periodic) for (int j=0;j<Periodic::BlockPairTableLength;++j) {
      const auto& p=Periodic::BlockPairTable[j];
      imageToReal.emplace(p.GhostBlock,p.RealBlock);
    }
    AddLeaves(Mesh::mesh->rootTree);
    if (blocks.empty() || blocks.size()>size_t(std::numeric_limits<int>::max()/speciesCount))
      exit(__LINE__,__FILE__,"Gauss relocation: invalid verification mesh size");
    base.assign(blocks.size()*speciesCount,0.);
    const int cells[]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    for (int d=0;d<3;++d) spacing[d]=(blocks[0]->xmax[d]-blocks[0]->xmin[d])/cells[d];
    int coarsest=blocks[0]->RefinmentLevel,finest=coarsest;
    for (auto* b:blocks) {
      coarsest=std::min(coarsest,int(b->RefinmentLevel));
      finest=std::max(finest,int(b->RefinmentLevel));
    }
    mixed=coarsest!=finest;
    if (mixed && scope==Scope::Uniform)
      exit(__LINE__,__FILE__,"Gauss relocation: uniform resolution required");
    if (mixed && (periodic || finest-coarsest!=1))
      exit(__LINE__,__FILE__,"Gauss relocation: unsupported fixed hierarchy");
    for (size_t i=0;i<blocks.size();++i) {
      auto* b=blocks[i];
      if (mixed) for(int d=0;d<3;++d) {
        const double expected=std::ldexp(spacing[d],blocks[0]->RefinmentLevel-b->RefinmentLevel);
        if ((b->xmax[d]-b->xmin[d])/cells[d]!=expected)
          exit(__LINE__,__FILE__,"Gauss relocation: nonconforming fixed hierarchy");
      }
      if (b->Thread!=ThisThread) continue;
      if (!b->block) exit(__LINE__,__FILE__,"Gauss relocation: missing physical owner block");
      for (int s=0;s<nSpecies;++s) base[i*nSpecies+s]=b->block->GetLocalParticleWeight(s);
    }
    MPI_Allreduce(MPI_IN_PLACE,base.data(),static_cast<int>(base.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for (double w:base) if (!(w>0 && std::isfinite(w)))
      exit(__LINE__,__FILE__,"Gauss relocation: invalid owner weight");
  }

  // Freeze a marker when its current hat can affect any protected centre.
  // Include touching supports at an exact CIC knot before deriving movable
  // rows. Preflight repeats this check at the endpoint to prevent entries.
  bool ProtectedMarker(const Vec& x,const Sphere& s) const {
    int lo[3],hi[3];
    for (int d=0;d<3;++d) {
      const long double centreIndex=((long double)x[d]-origin[d])/spacing[d]-.5L;
      lo[d]=std::ceil(centreIndex-1); hi[d]=std::floor(centreIndex+1);
    }
    for (int k=lo[2];k<=hi[2];++k) for (int j=lo[1];j<=hi[1];++j) for (int i=lo[0];i<=hi[0];++i) {
      Vec c{origin[0]+(i+.5)*spacing[0],origin[1]+(j+.5)*spacing[1],origin[2]+(k+.5)*spacing[2]};
      if (Inside(c,origin.data(),upper.data()) && ProtectedCentre(c,spacing,s)) return true;
    }
    return false;
  }
};

struct Request { long particle; Block* origin; int originalCell; Vec endpoint; };
struct Route {
  Request move;
  Block *sendBlock,*physicalBlock;
  int sendCell;
  Vec physicalEndpoint;
  double correction;
  bool wrapped;
};
enum class Status { Ready, Outside, TouchesBody, ProtectedSupport, Unroutable, Invalid };
struct Transaction {
  Status status=Status::Invalid;
  std::vector<Route> routes;
  bool committed=false;
};

inline bool Routable(Block* b) {
  if (!b || !b->block || !b->IsUsedInCalculationFlag) return false;
  if (b->Thread==ThisThread) return true;
  if (b->Thread<0 || b->Thread>=nTotalThreads || !Mesh::mesh->ParallelSendRecvMap[ThisThread][b->Thread]) return false;
  for (auto* peer=Mesh::mesh->DomainBoundaryLayerNodesList[b->Thread];peer;peer=peer->nextNodeThisThread)
    if (peer==b) return true;
  return false;
}

inline Status PrepareRoute(const Layout& layout,const Request& request,const Sphere* sphere,Route& route,bool protectSupport=true) {
  auto* from=request.origin;
  const int cellCount=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;
  if (!from || !from->block || from->Thread!=ThisThread || !layout.index.count(from) ||
      request.originalCell<0 || request.originalCell>=cellCount || request.particle<0 ||
      request.particle>=PB::GetMaxNPart() || !PB::IsParticleAllocated(request.particle)) return Status::Invalid;
  auto* data=PB::GetParticleDataPointer(request.particle);
  Vec start; PB::GetX(start.data(),data);
  Vec end=request.endpoint;
  if (!Inside(start,from->xmin,from->xmax) ||
      !std::all_of(end.begin(),end.end(),[](double x){return std::isfinite(x);})) return Status::Invalid;
  int i,j,k;
  // FindCellIndex returns a ghost-padded centre index. Particle lists use
  // the compact interior i+Nx*(j+Ny*k) numbering, also used by both MPI paths.
  if (Mesh::mesh->FindCellIndex(start.data(),i,j,k,from,false)<0 ||
      i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)!=request.originalCell) return Status::Invalid;
  if (sphere && TouchesSphere(start,end,*sphere)) return Status::TouchesBody;
  if (!periodic && !Inside(end,layout.origin.data(),layout.upper.data())) return Status::Outside;
  if (!Inside(end,Mesh::mesh->xGlobalMin,Mesh::mesh->xGlobalMax)) return Status::Unroutable;
  auto* send=Mesh::mesh->findTreeNode(end.data());
  if (!Routable(send) || !Inside(end,send->xmin,send->xmax)) return Status::Unroutable;
  auto* real=send;
  auto image=layout.imageToReal.find(send);
  if (image!=layout.imageToReal.end()) real=image->second;
  auto owner=layout.index.find(real);
  if (owner==layout.index.end()) return Status::Unroutable;
  if (Mesh::mesh->FindCellIndex(end.data(),i,j,k,send,false)<0) return Status::Unroutable;
  const int bin=i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  const bool wrapped=send!=real;
  // Production periodic exchange shifts the position once. Score its actual
  // floating-point translation; if that would trigger its coordinate clamp,
  // refuse this unqualified endpoint before using a different scratch shape.
  Vec physical=end;
  if (wrapped) for (int d=0;d<3;++d) physical[d]+=real->xmin[d]-send->xmin[d];
  if (!Inside(physical,real->xmin,real->xmax) ||
      Mesh::mesh->FindCellIndex(physical.data(),i,j,k,real,false)<0 ||
      i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)!=bin) return Status::Unroutable;
  if (sphere && protectSupport && start!=end) {
    // The uniform centre-CIC mask depends on one global width. A caller
    // offering compatible mixed-mesh charge must apply its own scalar
    // support mask before routing. The chord veto above remains active.
    if (layout.mixed) return Status::Invalid;
    if (layout.ProtectedMarker(start,*sphere) || layout.ProtectedMarker(physical,*sphere))
      return Status::ProtectedSupport;
  }
  const int s=PB::GetI(data);
  if (s<0 || s>=layout.nSpecies) return Status::Invalid;
  const double sourceBase=layout.base[layout.index.at(from)*layout.nSpecies+s];
  const double destBase=layout.base[owner->second*layout.nSpecies+s];
  const double old=PB::GetIndividualStatWeightCorrection(data);
  const double updated=sourceBase==destBase ? old : old*sourceBase/destBase;
  if (!(std::isfinite(updated) && updated>=1.e-50)) return Status::Invalid;
  if (_INDIVIDUAL_PARTICLE_WEIGHT_MODE_!=_INDIVIDUAL_PARTICLE_WEIGHT_ON_ && updated!=old) return Status::Unroutable;
  route={request,send,real,bin,physical,updated,wrapped};
  return Status::Ready;
}

// Collective barrier between trial preparation and any particle writes.
// All ranks see the same reason. Never expose a partially populated plan on
// refusal. Multiple proposals for one marker are an invalid transaction.
// A retained-charge reservoir can switch off support protection while the
// solid-body segment exclusion remains active for every numerical move.
inline Transaction Preflight(const Layout& layout,const std::vector<Request>& moves,const Sphere* sphere=nullptr,bool protectSupport=true) {
  Transaction out;
  int reason=static_cast<int>(Status::Ready);
  const bool validContext=layout.meshGeneration==Mesh::mesh->nMeshModificationCounter &&
                          (!sphere || (!periodic && ValidSphere(*sphere)));
  if (!validContext) reason=static_cast<int>(Status::Invalid);
  // A valid handle at the right position could still belong to another
  // list. Verify actual list membership before changing prev/next links.
  // Index each touched bin only once even for a densely occupied cell.
  std::unordered_set<long> seen;
  std::unordered_map<const long*,std::unordered_set<long>> members;
  for (const auto& move:moves) {
    if (!validContext) break;
    Route route;
    Status s=seen.insert(move.particle).second ? PrepareRoute(layout,move,sphere,route,protectSupport) : Status::Invalid;
    if (s==Status::Ready) {
      const long* head=move.origin->block->FirstCellParticleTable+move.originalCell;
      auto [it,fresh]=members.try_emplace(head);
      if (fresh) for (long p=*head;p!=-1;p=PB::GetNext(p)) {
        if (p<0 || p>=PB::GetMaxNPart() || !PB::IsParticleAllocated(p) || !it->second.insert(p).second) {
          s=Status::Invalid; break;
        }
      }
      if (!it->second.count(move.particle)) s=Status::Invalid;
    }
    reason=std::max(reason,static_cast<int>(s));
    if (s==Status::Ready) out.routes.push_back(route);
  }
  MPI_Allreduce(MPI_IN_PLACE,&reason,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  out.status=static_cast<Status>(reason);
  if (out.status!=Status::Ready) out.routes.clear();
  return out;
}

// Call collectively only after accepting the endpoint charge. The production
// ordinary exchange ships the complete particle record; the periodic exchange
// then transfers from an image to the real owner and translates exactly once.
// Never use the sender's particle handle after either exchange. At this point
// the post-commit check and the next current/mass assembly can traverse the
// normal, owner-resolved cell lists. No injection, impact or mover is called.
inline void Commit(Transaction& tx) {
  if (tx.status!=Status::Ready || tx.committed) exit(__LINE__,__FILE__,"Gauss relocation: invalid commit");
  for (auto& r:tx.routes) {
    auto& m=r.move;
    auto* data=PB::GetParticleDataPointer(m.particle);
    if (PB::GetIndividualStatWeightCorrection(data)!=r.correction) PB::SetIndividualStatWeightCorrection(r.correction,data);
    PB::SetX(m.endpoint.data(),data);
    if (m.origin==r.sendBlock && m.originalCell==r.sendCell) continue;
    PB::ExcludeParticleFromList(m.particle,m.origin->block->FirstCellParticleTable[m.originalCell]);
    long& head=r.sendBlock->block->FirstCellParticleTable[r.sendCell];
    PB::SetPrev(-1,m.particle);
    PB::SetNext(head,m.particle);
    if (head!=-1) PB::SetPrev(m.particle,head);
    head=m.particle;
  }
  PIC::Parallel::ExchangeParticleData();
  if (periodic) Periodic::ExchangeParticles();
  tx.committed=true;
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussRelocation
