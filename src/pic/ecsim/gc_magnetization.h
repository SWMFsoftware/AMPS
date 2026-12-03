#ifndef AMPS_ECSIM_GC_MAGNETIZATION_H
#define AMPS_ECSIM_GC_MAGNETIZATION_H

#include "../pic.h"

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
#include "../gyro/gc_bm_stencil.h"
#include "gc_center_halo.h"
#include "spatial_filter.h"
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
#include "gc_inlet.h"
#endif
#include <memory>
#endif

namespace PIC::FieldSolver::Electromagnetic::ECSIM {

// Stack storage scoped to one worker's cell loop. Keep only node addresses.
// The mover can read multiple time levels through these addresses, and a
// new marker always evaluates its own weights and analytic derivatives.
struct GCFieldStencilCache {
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  Mesh::cDataBlockAMR* centerBlock=nullptr;
  int centerCell[3];
  Mesh::cDataCenterNode* center[27];
  InterpolationRoutines::CornerBased::CellStencilCache corner;
#endif
};

}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization {

using BlockNode=cTreeNodeAMR<Mesh::cDataBlockAMR>;

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
// Complete the bounded transport exchange after restoring exterior B.
// Prescribed-field drivers call this at the same point as ECSIM::TimeStep.
void SynchronizeBoundedTransportField();
#endif

// ECSIM matrix assembly assumes one resolution on adjacent leaves. This
// check is collective and covers empty blocks before any matrix rows are
// built. All ranks report the same first offending pair.
inline void CheckUniformResolution() {
  auto* mesh=Mesh::mesh;
  int offender=nTotalThreads;
  double pair[8]={};
  for (auto* node=mesh->ParallelNodesDistributionList[ThisThread];node && offender==nTotalThreads;
       node=node->nextNodeThisThread) {
    if (!node->IsUsedInCalculationFlag) continue;
    auto check=[&](BlockNode* neighbor) {
      if (!neighbor || node->RefinmentLevel==neighbor->RefinmentLevel || offender!=nTotalThreads) return;
      offender=ThisThread;
      for (int d=0;d<_MESH_DIMENSION_;++d) {
        pair[d]=node->xmin[d];
        pair[d+3]=neighbor->xmin[d];
      }
      pair[6]=node->RefinmentLevel;
      pair[7]=neighbor->RefinmentLevel;
    };
    for (int face=0;face<2*_MESH_DIMENSION_;++face) {
      for (int i=0;i<(_MESH_DIMENSION_>1 ? 2 : 1);++i)
        for (int j=0;j<(_MESH_DIMENSION_>2 ? 2 : 1);++j) check(node->GetNeibFace(face,i,j,mesh));
    }
#if _MESH_DIMENSION_ > 1
    for (int corner=0;corner<(1<<_MESH_DIMENSION_);++corner) check(node->GetNeibCorner(corner,mesh));
#endif
#if _MESH_DIMENSION_ == 3
    for (int edge=0;edge<12;++edge) for (int i=0;i<2;++i) check(node->GetNeibEdge(edge,i,mesh));
#endif
  }
  int first;
  MPI_Allreduce(&offender,&first,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (first==nTotalThreads) return;
  MPI_Bcast(pair,8,MPI_DOUBLE,first,MPI_GLOBAL_COMMUNICATOR);
  char msg[300];
  std::snprintf(msg,sizeof msg,"Error: GC ECSIM NonUniformResolution: rank %d block (%.17g,%.17g,%.17g) level %g, neighbor (%.17g,%.17g,%.17g) level %g",
      first,pair[0],pair[1],pair[2],pair[6],pair[3],pair[4],pair[5],pair[7]);
  exit(__LINE__,__FILE__,msg);
}

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_

static_assert(_MESH_DIMENSION_==3 && _GHOST_CELLS_X_>=1 && _GHOST_CELLS_Y_>=1 && _GHOST_CELLS_Z_>=1,
    "GC S2_CENTRE requires a three-dimensional mesh and at least one ghost centre per side");
static_assert(_PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ && _CUDA_MODE_!=_ON_,
    "GC S2_CENTRE requires the centre-B host ECSIM solver");

namespace S2=PIC::GYROKINETIC::MagneticStencil;

inline constexpr int BlockCells[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
inline constexpr int MomentComponents=6;
// The optional corner diagnostic retains its total followed by the two
// independent production scatters. Existing readers consume the first 3.
inline constexpr int CornerCurrentComponents=9;
#else
inline constexpr int MomentComponents=3;
inline constexpr int CornerCurrentComponents=3;
#endif
inline int CenterMomentOffset=-1;
inline int CornerCurrentOffset=-1;
inline bool KeepMagnetizationCurrent=false;

struct Stencil {
  S2::Entry entry[27];
  Mesh::cDataCenterNode* center[27];
  int size;
};

[[noreturn]] inline void MarkerError(const char* reason,const double* x,int species) {
  char message[240];
  std::snprintf(message,sizeof message,"Error: GC S2_CENTRE %s: species %d at x=(%.17g,%.17g,%.17g)",
      reason,species,x[0],x[1],x[2]);
  exit(__LINE__,__FILE__,message);
  std::abort();
}

inline const char* TryBuildStencil(const double* x,BlockNode* node,Stencil& stencil,
    GCFieldStencilCache* cache=nullptr) {
  if (!node || !node->block) return "MissingBlock";
  auto* mesh=Mesh::mesh;
  const auto* root=mesh->rootTree;
  S2::Axis axis[3];
  for (int d=0;d<3;++d) {
    const bool bounded=_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_;
    const bool foldLower=bounded && node->xmin[d]==root->xmin[d];
    const bool foldUpper=bounded && node->xmax[d]==root->xmax[d];
    if (!S2::BuildAxis(x[d],node->xmin[d],node->xmax[d],BlockCells[d],foldLower,foldUpper,axis[d]))
      return "InvalidStencilGeometry";
  }
  const int cell[3]={axis[0].center[1],axis[1].center[1],axis[2].center[1]};
  if (cache && (cache->centerBlock!=node->block || cache->centerCell[0]!=cell[0] ||
      cache->centerCell[1]!=cell[1] || cache->centerCell[2]!=cell[2])) {
    cache->centerBlock=node->block;
    std::copy_n(cell,3,cache->centerCell);
    std::fill_n(cache->center,27,nullptr);
  }
  stencil.size=S2::Build(axis,stencil.entry);
  for (int n=0;n<stencil.size;++n) {
    const auto& w=stencil.entry[n];
    // Weights belong to this marker even when the pointer was cached.
    if (!std::isfinite(w.weight) || !std::isfinite(w.derivative[0]) ||
        !std::isfinite(w.derivative[1]) || !std::isfinite(w.derivative[2]))
      return "NonFiniteStencil";
    const int slot=13+(w.center[0]-cell[0])+3*(w.center[1]-cell[1])+9*(w.center[2]-cell[2]);
    if (cache && cache->center[slot]) {
      stencil.center[n]=cache->center[slot];
      continue;
    }
    // A spline entry outside the leaf's real cells has the continuation
    // coordinate X_c = xmin + (i + 1/2) h on each axis, where i is the
    // stencil's centre index and h is this leaf's cell width. The S2
    // polynomial and its transpose both require those samples on one
    // lattice. A ghost pointer can exist at a refinement transition even
    // when a neighbouring leaf cannot supply that lattice's field values.
    // Resolve the geometric leaf before trusting the pointer. Bounded
    // exterior entries have already been folded, so they need no lookup.
    // Interior entries need no additional topology work, and a cell-loop
    // cache reuses only the entries confirmed in this topology.
    bool exterior=false;
    for (int d=0;d<3;++d) exterior|=w.center[d]<0 || w.center[d]>=BlockCells[d];
    if (exterior) {
      double centerPoint[3];
      for (int d=0;d<3;++d) {
        const double h=(node->xmax[d]-node->xmin[d])/BlockCells[d];
        centerPoint[d]=node->xmin[d]+(w.center[d]+0.5)*h;
      }
      const auto* support=mesh->findTreeNode(centerPoint,node);
      if (!support) return "MissingStencilCenter";
      if (support->RefinmentLevel!=node->RefinmentLevel) return "NonUniformResolution";
    }
    stencil.center[n]=node->block->GetCenterNode(_getCenterNodeLocalNumber(w.center[0],w.center[1],w.center[2]));
    if (!stencil.center[n]) return "MissingStencilCenter";
    if (cache) cache->center[slot]=stencil.center[n];
  }
  return nullptr;
}

inline void BuildStencil(const double* x,BlockNode* node,Stencil& stencil,int species=-1,
    GCFieldStencilCache* cache=nullptr) {
  if (const char* failure=TryBuildStencil(x,node,stencil,cache)) MarkerError(failure,x,species);
}

// B_h(X)=sum_c w_c(X) B_c and gradB[d][j]=sum_c (d_d w_c) B_{c,j}.
// B remains in its stored units and the derivative is per code length.
// The transpose deposit below uses the same weights and centre pointers.
inline void Gather(const Stencil& stencil,int offset,double* B,double (*gradB)[3]) {
  const int field=CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset;
  for (int j=0;j<3;++j) B[j]=0.0;
  if (gradB) for (int d=0;d<3;++d) for (int j=0;j<3;++j) gradB[d][j]=0.0;
  const int components[3]={BxOffsetIndex,ByOffsetIndex,BzOffsetIndex};
  const bool filterParticleFields=SpatialFilter::IsEnabled();
  for (int n=0;n<stencil.size;++n) {
    const char* associated=stencil.center[n]->GetAssociatedDataBufferPointer();
    const auto* data=reinterpret_cast<const double*>(associated+field);
    // Both the field and its analytic S2 derivative use the same filtered
    // centre sample. The corresponding adjoint is applied after the
    // magnetization curl, which commutes with F on the pilot mesh.
    if (filterParticleFields) data=SpatialFilter::Magnetic(associated,offset);
    const auto& w=stencil.entry[n];
    for (int j=0;j<3;++j) B[j]+=w.weight*data[components[j]];
    if (gradB) for (int d=0;d<3;++d) for (int j=0;j<3;++j) gradB[d][j]+=w.derivative[d]*data[components[j]];
  }
}

inline double* MomentSlot(Mesh::cDataCenterNode* center) {
  return reinterpret_cast<double*>(center->GetAssociatedDataBufferPointer()+CenterMomentOffset);
}

inline const CenterMagnetizationHalo& GetHalo() {
  // Mesh changes invalidate cached centre pointers. Allocation and removal
  // can advance the mesh counter on only a subset of ranks, so all ranks
  // take the same decision before entering the collective halo constructor.
  static std::unique_ptr<CenterMagnetizationHalo> halo;
  static const void* meshForHalo=nullptr;
  static unsigned long version=0;
  auto* mesh=Mesh::mesh;
  const int localStale=!halo || meshForHalo!=mesh || version!=mesh->nMeshModificationCounter;
  int stale;
  MPI_Allreduce(&localStale,&stale,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (stale) {
    CheckUniformResolution();
    halo=std::make_unique<CenterMagnetizationHalo>();
    meshForHalo=mesh;
    version=mesh->nMeshModificationCounter;
  }
  return *halo;
}

inline void DepositAndScatter(const CenterMagnetizationHalo& halo) {
  halo.Clear(CenterMomentOffset,MomentComponents);
  const double muToGaussian=Units::MuToGaussian(Units::ActiveParticleUnits());
  constexpr int nx=_BLOCK_CELLS_X_, ny=_BLOCK_CELLS_Y_, nz=_BLOCK_CELLS_Z_;
  const auto localIndex=[](int i,int j,int k) { return i+1+(nx+2)*(j+1+(ny+2)*(k+1)); };
  std::vector<std::array<double,MomentComponents>> partial((nx+2)*(ny+2)*(nz+2));
  for (auto* node:halo.PhysicalBlocks()) {
    auto* block=node->block;
    std::fill(partial.begin(),partial.end(),std::array<double,MomentComponents>{});
    double volume=1.0;
    for (int d=0;d<3;++d) volume*=(node->xmax[d]-node->xmin[d])/BlockCells[d]*length_conv;
    if (!(volume>0.0) || !std::isfinite(volume)) MarkerError("InvalidCellVolume",node->xmin,-1);
    for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
      GCFieldStencilCache cache;
      for (long p=block->FirstCellParticleTable[i+nx*(j+ny*k)];p!=-1;p=ParticleBuffer::GetNext(p)) {
        auto* data=ParticleBuffer::GetParticleDataPointer(p);
        const int species=ParticleBuffer::GetI(data);
        if (!GYROKINETIC::IsGuidingCenterSpecies(species)) continue;
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
        Inlet::CheckDepositParticle(data);
#endif
        double x[3],B[3];
        ParticleBuffer::GetX(x,data);
        Stencil stencil;
        BuildStencil(x,node,stencil,species,&cache);
        Gather(stencil,CurrentBOffset,B,nullptr);
        const double absB=std::sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
        if (!std::isfinite(absB)) MarkerError("NonFiniteMagneticField",x,species);
        if (!(absB>0.0)) MarkerError("ZeroMagneticField",x,species);
        const double weight=block->GetLocalParticleWeight(species)*ParticleBuffer::GetIndividualStatWeightCorrection(data);
        // Integrated magnetic moment m_p=-mu_G w_p b_h(X_p). Store a
        // moment density only after summing the contributions to each slot.
        // The stored physical moment is J/T in SI and a normalized moment
        // in NORM. The scalar in the scatter is -w mu_G, with mu_G =
        // (10^7 erg/J)/(10^4 G/T) mu in SI and mu_G = mu in NORM.
        const double minusMu=-ParticleBuffer::GetMagneticMoment(data);
        const double minusMuGaussian=minusMu*muToGaussian;
#ifdef AMPS_ECSIM_P15_DIAGNOSTICS
        Units::ReportUnitUse(Units::UnitUse::CentreMoment,species,Units::ParticleChargeMass(species),
            -minusMu,-minusMuGaussian);
#endif
        const double magnitude=minusMuGaussian*weight;
        if (!std::isfinite(magnitude)) MarkerError("NonFiniteMagneticMoment",x,species);
        double moment[MomentComponents]={magnitude*(B[0]/absB),magnitude*(B[1]/absB),magnitude*(B[2]/absB)};
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
        double velocity[3];
        GYROKINETIC::Dbdt::ReadCommittedGCVelocity(data,velocity);
        const double b[3]={B[0]/absB,B[1]/absB,B[2]/absB};
        const double parallel=b[0]*velocity[0]+b[1]*velocity[1]+b[2]*velocity[2];
        const double mass=Units::ParticleChargeMass(species).mCode;
        const double vParallel=ParticleBuffer::GetVParallel(data);
        // D34 moving moment at the newly deposited X:
        //   m_v = w_p (m v_parallel / |B_h|) (I-b b^T) V_gc^lag .
        // The inputs here are in mover units, so m_v has the same J/T
        // (SI) or code units as mu before the same Gaussian conversion.
        const double scale=weight*(mass*vParallel/absB)*muToGaussian;
        for (int d=0;d<3;++d) moment[3+d]=scale*(velocity[d]-parallel*b[d]);
        if (!std::isfinite(moment[3]) || !std::isfinite(moment[4]) || !std::isfinite(moment[5]))
          MarkerError("NonFiniteMovingMagnetization",x,species);
#endif
        for (int n=0;n<stencil.size;++n) {
          const auto& w=stencil.entry[n];
          auto& dst=partial[localIndex(w.center[0],w.center[1],w.center[2])];
          for (int d=0;d<MomentComponents;++d) dst[d]+=w.weight*moment[d];
        }
      }
    }
    // A neighbour can alias these slots. Flush in the same serial block
    // order used for deposition, then reduce distinct replicas to owners.
    for (int k=-1;k<=nz;++k) for (int j=-1;j<=ny;++j) for (int i=-1;i<=nx;++i) {
      const auto& m=partial[localIndex(i,j,k)];
      if (std::all_of(m.begin(),m.end(),[](double value){return value==0.0;})) continue;
      auto* dst=MomentSlot(block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k)));
      for (int d=0;d<MomentComponents;++d) dst[d]+=m[d]/volume;
    }
  }
  halo.ReduceAndForward(CenterMomentOffset,MomentComponents);
  // A spatial mask makes F_B C != C F_E. Capture the owner-reduced
  // moment before the curl so the filter can put its adjoint on centres.
  if (SpatialFilter::IsInteriorMatched()) SpatialFilter::CaptureMagnetization(CenterMomentOffset,MomentComponents);

  // J_M=c_G C_1^T M. Each real centre contributes once. Corner
  // copies get their full value from the regular current reduction.
  const int current=CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+JxOffsetIndex*sizeof(double);
  for (auto* node:halo.PhysicalBlocks()) {
    auto* block=node->block;
    double cOverFourH[3];
    for (int d=0;d<3;++d) cOverFourH[d]=LightSpeed/(4.0*((node->xmax[d]-node->xmin[d])/BlockCells[d]*length_conv));
    for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
      const double* m=MomentSlot(block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k)));
      const bool intrinsic=(m[0]!=0.0 || m[1]!=0.0 || m[2]!=0.0);
      bool moving=false;
      if constexpr (MomentComponents==6) moving=(m[3]!=0.0 || m[4]!=0.0 || m[5]!=0.0);
      if (!intrinsic && !moving) continue;
      for (int iz=0;iz<2;++iz) for (int iy=0;iy<2;++iy) for (int ix=0;ix<2;++ix) {
        char* corner=block->GetCornerNode(_getCornerNodeLocalNumber(i+ix,j+iy,k+iz))->GetAssociatedDataBufferPointer();
        auto* solverCurrent=reinterpret_cast<double*>(corner+current);
        if (intrinsic) S2::AddCellCurrent(solverCurrent,m,cOverFourH,ix,iy,iz);
        // Both moments use the transpose of the same Faraday curl. Keep
        // their centre sums separate for the I4 and W-db work checks.
        if (moving) S2::AddCellCurrent(solverCurrent,m+3,cOverFourH,ix,iy,iz);
        if (CornerCurrentOffset>=0) {
          auto* diagnosticCurrent=reinterpret_cast<double*>(corner+CornerCurrentOffset);
          if (intrinsic) S2::AddCellCurrent(diagnosticCurrent,m,cOverFourH,ix,iy,iz);
          if (moving) S2::AddCellCurrent(diagnosticCurrent,m+3,cOverFourH,ix,iy,iz);
          if constexpr (MomentComponents==6) {
            if (intrinsic) S2::AddCellCurrent(diagnosticCurrent+3,m,cOverFourH,ix,iy,iz);
            if (moving) S2::AddCellCurrent(diagnosticCurrent+6,m+3,cOverFourH,ix,iy,iz);
          }
        }
      }
    }
  }
}

#endif

}

#endif
