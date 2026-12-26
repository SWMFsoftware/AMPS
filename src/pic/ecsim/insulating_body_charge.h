#pragma once

#include "centre_charge_shape.h"
#include "sphere_particle_boundary.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <mutex>
#include <vector>

// Experimental stationary, insulating absorber on a uniform bounded lattice. A
// deleted marker transfers Q=q_s w_p to its point of first contact. On the
// full-cell ECSIM grid this is d(rho_body)_i=Q*S_i(X_contact)/V_i, with the
// same centre CIC and full Cartesian volume used by ComputeNetCharge. There
// is no tangential redistribution, emission, conductor potential or dielectric
// polarization in this storage law. It supplies a charge ledger; any surface
// field model has to demonstrate its coupling independently.
// For a fixed mixed mesh the caller can select a rectangular subregion
// tiled entirely by one level. The whole contact CIC stencil must fit
// inside it. Slots outside that region never receive retained charge.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::InsulatingBodyCharge {
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
using Centre=Mesh::cDataCenterNode;
inline int offset=-1;
inline bool requested=false,initialized=false;
inline bool regionRequested=false;
inline std::array<int,3> counts{};
inline std::array<double,3> spacing{},origin{},regionUpper{};
inline double volume=0;
inline std::vector<double> increments;
inline long meshGeneration=-1;
inline std::mutex contacts;
// Optional development witness. The indicated position is the actual
// receiving centre, including a remote centre reached through a halo.
// signedPartial is integrated charge, before dividing by cell volume.
inline void (*observeTap)(const std::array<double,3>&,double)=nullptr;
inline void Require(bool condition,const char* reason) {
  if (!condition) exit(__LINE__,__FILE__,reason);
}
inline bool Enabled() { return requested; }
inline int SlotsOffset() { return offset; }
inline int RequestSlots(int first) {
  Require(offset<0 && first>=0 && first%alignof(double)==0,"body charge: invalid static density layout");
  offset=first;
  return 2*sizeof(double);
}
inline void Register() {
  Require(!requested,"body charge: duplicate registration");
  Require(SphereParticleBoundary::Geometry()==SphereParticleBoundary::GeometryModel::Trajectory,
          "body charge: retained charge requires first-contact trajectory geometry");
  Require(_MESH_DIMENSION_==3 && _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_ &&
          _INTERNAL_BOUNDARY_MODE_==_INTERNAL_BOUNDARY_MODE_ON_,
          "body charge: requires bounded three-dimensional mesh and registered internal sphere");
  IndividualModelSampling::RequestStaticCellData.push_back(RequestSlots);
  requested=true;
}
inline void RegisterUniformRegion(const std::array<double,3>& lower,
    const std::array<double,3>& upper) {
  Require(!requested,"body charge: duplicate registration");
  for (int d=0;d<3;++d)
    Require(std::isfinite(lower[d]) && std::isfinite(upper[d]) && lower[d]<upper[d],
            "body charge: invalid uniform region");
  origin=lower;
  regionUpper=upper;
  regionRequested=true;
  Register();
}

inline bool OverlapsRegion(const Block* node) {
  for (int d=0;d<3;++d)
    if (node->xmax[d]<=origin[d] || node->xmin[d]>=regionUpper[d]) return false;
  return true;
}
inline double* Slots(Centre* cell) {
  return reinterpret_cast<double*>(cell->GetAssociatedDataBufferPointer()+offset);
}
inline double Density(Centre* cell,bool previous) {
  Require(initialized && cell,"body charge: read before initialization or absent centre");
  return Slots(cell)[previous ? 0 : 1];
}
// Reconstruct centre coordinates from the leaf geometry. GetX() on a mesh
// centre is debug storage in AMPS and is unavailable in some host builds.
inline std::array<double,3> Location(Block* node,int i,int j,int k) {
  const int index[]={i,j,k};
  const int extents[]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  std::array<double,3> x;
  for (int d=0;d<3;++d)
    x[d]=node->xmin[d]+(index[d]+.5)*((node->xmax[d]-node->xmin[d])/extents[d]);
  return x;
}
inline size_t CentreKey(const std::array<double,3>& x) {
  int index[3];
  for (int d=0;d<3;++d) {
    double u=(x[d]-origin[d])/spacing[d]-.5;
    Require(std::isfinite(u) && u>-.5 && u<counts[d]-.5,"body charge: centre outside physical grid");
    index[d]=static_cast<int>(std::round(u));
    Require(std::abs(u-index[d])<=64*std::numeric_limits<double>::epsilon()*
      (1.+std::abs(origin[d]/spacing[d])+counts[d]),"body charge: inconsistent uniform centre coordinate");
  }
  return index[0]+counts[0]*(index[1]+counts[1]*index[2]);
}

// Gather each physical centre exactly once. The dense collective is
// deliberately confined to this small uniform qualification implementation.
// Halo centres receive owner copies; old halo charge must never participate in
// an additive reduction. External ghost centres outside the physical box
// have no plasma/body density in this model.
template<class Visit> inline void ForCentres(bool ownerOnly,Visit visit) {
  for (int n=0;n<DomainBlockDecomposition::nLocalBlocks;++n) {
    Block* node=DomainBlockDecomposition::BlockTable[n];
    if (!node->block || node->Thread!=ThisThread || node->IsGhostNodeFlag) continue;
    // A coarse ghost centre can geometrically overlap a fine cell.
    // Visit only blocks that supplied the verified, equal-width tiling.
    if (regionRequested && !OverlapsRegion(node)) continue;
    const int margin=ownerOnly ? 0 : 1;
    for (int k=-margin;k<_BLOCK_CELLS_Z_+margin;++k)
      for (int j=-margin;j<_BLOCK_CELLS_Y_+margin;++j)
        for (int i=-margin;i<_BLOCK_CELLS_X_+margin;++i) {
          Centre* c=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
          const auto x=Location(node,i,j,k);
          bool inside=true;
          for (int d=0;d<3;++d) inside=inside && x[d]>origin[d] && x[d]<regionUpper[d];
          if (!inside) continue;
          if (!c) { Require(!ownerOnly,"body charge: missing owned field-through-body centre"); continue; }
          visit(c,CentreKey(x));
        }
  }
}
inline void Initialize(bool restore) {
  Require(requested && offset>=0 && !initialized,"body charge: register before centre allocation, initialize once after allocation");
  const std::array<double,7> configuration{double(regionRequested),origin[0],origin[1],origin[2],
       regionUpper[0],regionUpper[1],regionUpper[2]};
  auto agreed=configuration;
  MPI_Bcast(agreed.data(),agreed.size(),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  Require(configuration==agreed,"body charge: inconsistent uniform region across ranks");
  Require(!restore || !regionRequested,"body charge: regional store restart is unsupported");
  const int blockCells[]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  int total=1;
  volume=1.;
  const auto* root=Mesh::mesh->rootTree;
  for (int d=0;d<3;++d) {
    if (!regionRequested) {
      origin[d]=root->xmin[d];
      regionUpper[d]=root->xmax[d];
    }
    Require(origin[d]>=root->xmin[d] && regionUpper[d]<=root->xmax[d],
            "body charge: uniform region outside the physical domain");
  }
  // Use actual allocated leaf widths. The AMR maximum refinement setting
  // is not the refinement level of this field grid (even on a uniform run).
  std::array<double,3> minWidth,maxWidth{};
  minWidth.fill(std::numeric_limits<double>::infinity());
  for (int ib=0;ib<DomainBlockDecomposition::nLocalBlocks;++ib) {
    Block* node=DomainBlockDecomposition::BlockTable[ib];
    if (!node->block || node->Thread!=ThisThread || node->IsGhostNodeFlag) continue;
    if (regionRequested && !OverlapsRegion(node)) continue;
    for (int d=0;d<3;++d) {
      const double width=(node->xmax[d]-node->xmin[d])/blockCells[d];
      minWidth[d]=std::min(minWidth[d],width); maxWidth[d]=std::max(maxWidth[d],width);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,minWidth.data(),3,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,maxWidth.data(),3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  for (int d=0;d<3;++d) {
    const double h=minWidth[d],n=(regionUpper[d]-origin[d])/h;
    Require(std::isfinite(h) && h>0 && std::abs(h-maxWidth[d])<=32*std::numeric_limits<double>::epsilon()*h &&
            n>=2 && n<=std::numeric_limits<int>::max()/total &&
            std::abs(n-std::round(n))<=32*std::numeric_limits<double>::epsilon()*n,"body charge: invalid uniform extent");
    spacing[d]=h; counts[d]=static_cast<int>(std::round(n)); total*=counts[d]; volume*=h;
    if (regionRequested) {
      const double aligned=(origin[d]-root->xmin[d])/h;
      Require(std::abs(aligned-std::round(aligned))<=32*std::numeric_limits<double>::epsilon()*
              std::max(1.,std::abs(aligned)),"body charge: uniform region is off the cell lattice");
    }
  }
  Require(std::isfinite(volume) && volume>0,"body charge: invalid full cell volume");
  increments.assign(total,0.);
  meshGeneration=Mesh::mesh->nMeshModificationCounter;
  std::vector<int> owners(total);
  std::vector<double> old(total),current(total);
  ForCentres(true,[&](Centre* c,size_t key){
    ++owners[key];
    if (restore) { old[key]=Slots(c)[0]; current[key]=Slots(c)[1]; }
  });
  MPI_Allreduce(MPI_IN_PLACE,owners.data(),total,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(std::all_of(owners.begin(),owners.end(),[](int n){return n==1;}),"body charge: requires one uniform physical owner per centre");
  if (restore) for (auto* field:{&old,&current})
    MPI_Allreduce(MPI_IN_PLACE,field->data(),total,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  ForCentres(false,[&](Centre* c,size_t key){
    Require(std::isfinite(old[key]) && std::isfinite(current[key]),"body charge: corrupt restored density");
    Slots(c)[0]=old[key]; Slots(c)[1]=current[key];
  });
  initialized=true;
}
inline void InitializeFresh() { Initialize(false); }
inline void InitializeRestored() { Initialize(true); }

// Call on an accepted absorption just before the existing mover deletes its
// marker. The stored particle still has its launch coordinates; the contact
// block can be different. The represented weight belongs to the launch block.
// Positive ion charge and negative electron charge are retained with sign.
// Threaded pushers share the accumulator; collectives belong to CompleteStep.
// For an interior contact on the uniform grid, with centre coordinates X_i,
// S_i(x) = product_d max(0, 1-|x_d-X_i,d|/h_d). The production centre
// stencil below supplies the weights, including its boundary convention.
// Sum_i S_i=1 implies sum_i V_i*delta_rho_i=q even when different owners
// hold the centres. V_i is the full Cartesian cell volume, including cells
// intersecting the sphere. The stored quantity is volumetric free-charge
// density; integrating over these cells recovers the charge at the impact.
// Using one cell's admission Q_c here would give the wrong spatial shape.
// Apply the same centre-CIC scatter for an immediate serial hit and a
// deferred hit. The latter already owns the signed represented charge
// captured before deletion, and is replayed outside the worker team.
inline void DepositRepresentedCharge(double q,double* contact,Block* contactBlock) {
  Require(initialized && meshGeneration==Mesh::mesh->nMeshModificationCounter,"body charge: uninitialized or changed mesh");
  Require(contactBlock && contactBlock->block,"body charge: unavailable contact stencil");
  if (regionRequested) {
    Require(OverlapsRegion(contactBlock),"body charge: contact outside uniform region");
    // Admit only contact sites whose entire linear centre stencil lies on
    // the verified lattice. Its furthest nonzero tap is within one cell
    // spacing of the hit along each axis.
    for (int d=0;d<3;++d)
      Require(contact[d]>origin[d]+spacing[d] && contact[d]<regionUpper[d]-spacing[d],
              "body charge: contact stencil reaches the edge of the uniform region");
  }
  Require(std::isfinite(q) && q!=0.,"body charge: invalid represented charge");
  double shapeSum=0.;
  CentreChargeShape::Deposit(contact,contactBlock,q,[&](int localCell,Centre*,double signedPartial) {
    const double weight=signedPartial/q;
    Require(std::isfinite(weight) && weight>=0.,"body charge: corrupt contact weight");
    if (weight>0.) {
      int i,j,k;
      Mesh::mesh->convertCenterNodeLocalNumber2LocalCoordinates(localCell,i,j,k);
      const auto target=Location(contactBlock,i,j,k);
      increments[CentreKey(target)]+=signedPartial/volume;
      if(observeTap) observeTap(target,signedPartial);
    }
    shapeSum+=weight;
  });
  Require(std::abs(shapeSum-1.)<=32*std::numeric_limits<double>::epsilon(),"body charge: incomplete contact shape");
}
inline void RecordAbsorption(int species,long marker,double* contact,Block* contactBlock) {
  auto* data=ParticleBuffer::GetParticleDataPointer(marker);
  Block* launch=Mesh::mesh->findTreeNode(ParticleBuffer::GetX(data),contactBlock);
  Require(launch && launch->block && ParticleBuffer::GetI(data)==species,
          "body charge: missing source weight or mismatched species");
  const double represented=launch->block->GetLocalParticleWeight(species)*
                           ParticleBuffer::GetIndividualStatWeightCorrection(data);
  Require(represented>0,"body charge: invalid represented weight");
  std::lock_guard<std::mutex> lock(contacts);
  DepositRepresentedCharge(Units::ParticleChargeMass(species).qGaussian*represented,contact,contactBlock);
}
inline void CompleteStep() {
  // If b is the retained density at the preceding completed push, write
  // (b_old,b_new)=(b, b+sum_of_this_push_increments) once per step. An
  // empty push therefore produces (b,b). The Gauss residual samples
  // (1-gamma)*(rho_plasma_old+b_old)+gamma*(rho_plasma_new+b_new).
  // Keeping both levels matters for the impact step and for the first
  // residual after restart. This stationary store contributes no Jhat or
  // mass matrix to Ampere's solve; that solve still sees the mobile plasma.
  Require(initialized && meshGeneration==Mesh::mesh->nMeshModificationCounter,"body charge: uninitialized or changed mesh");
  MPI_Allreduce(MPI_IN_PLACE,increments.data(),static_cast<int>(increments.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // Obtain the new total from the old *owner* exactly once. Copying the
  // result keeps shared pointers/ghosts from repeatedly accumulating charge.
  std::vector<double> before(increments.size());
  ForCentres(true,[&](Centre* c,size_t key){ before[key]=Slots(c)[1]; });
  MPI_Allreduce(MPI_IN_PLACE,before.data(),static_cast<int>(before.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  ForCentres(false,[&](Centre* c,size_t key){
    Slots(c)[0]=before[key]; Slots(c)[1]=before[key]+increments[key];
    Require(std::isfinite(Slots(c)[1]),"body charge: nonfinite accumulated density");
  });
  std::fill(increments.begin(),increments.end(),0.);
}
}
