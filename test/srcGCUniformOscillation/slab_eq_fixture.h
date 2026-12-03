#pragma once

#include "ecsim/boundary_diagnostics.h"
#include "ecsim/particle_units.h"
#include <array>
#include <complex>
#include <mutex>
#include <sstream>

// Supporting production null evolution for SLAB-EQ. The independent
// Python Picard solution supplies the centre B. Every J, E, and particle
// advance in this driver comes from a normal ECSIM deposit or step.
namespace SlabEquilibrium {
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
constexpr int baseNx=64,baseNy=4,baseNz=4;
constexpr double baseH=1.0,a=0.1,defaultGyroRadius=baseH/64.0;
constexpr double pi=3.1415926535897932384626433832795;
inline int nx=baseNx,ny=baseNy,nz=baseNz;
inline double h=baseH;
inline std::vector<double> field;
inline std::vector<std::array<int,3>> fourierModes;
inline double Bref=1.0/1024.0,Eref=0.0;
inline double beta,pMean,numberDensity,speed,dt,electronMass,electronCharge,perturbation=0.0;
inline int electron=-1,ion=-1,finalStep=0;
inline bool fullOrbit=false,staggerOrbitLaunch=false;
inline std::uint64_t orbitSeed=0;
inline int orbitPhases=4;
inline FILE* trace=nullptr;
inline int fieldTraceStride=1;
inline int modalStride=0;
inline bool compareParallelLoads=false,fourStreamLoad=false;
inline std::vector<std::complex<long double>> modalPhase;
inline FILE* replicaTrace=nullptr;
inline FILE* orbitAudit=nullptr;
inline std::uint64_t orbitAuditDeposit=0;
inline int orbitAuditMarkers=0;
inline std::mutex orbitAuditLock;
inline bool profileTrace=false;
inline int profileStep=0;
struct ProfileWindow {
  std::string name;
  int first,last,samples=0;
  std::array<std::vector<long double>,3> sum{};
};
inline std::vector<ProfileWindow> profileWindows;
enum class ParallelControl { Off, TwoBeams, Cold };
inline ParallelControl parallelControl=ParallelControl::Off;

inline void Require(bool ok,const char* reason) {
  if (!ok) exit(__LINE__,__FILE__,reason);
}

inline double Resolution(double*) {return 1.05*std::sqrt(3.0)*h;}
inline double TimeStep(int,Block*) {return dt;}

inline int PeriodicIndex(int i) {return (i%nx+nx)%nx;}
inline int FirstXCell(const Block* node) {return std::lround(node->xmin[0]/h);}

inline void ObserveReplicas(FS::BoundaryDiagnostics::Stage stage,std::uint64_t generation) {
  using Stage=FS::BoundaryDiagnostics::Stage;
  if (stage!=Stage::BeforeAssembly && stage!=Stage::AfterAssembly && stage!=Stage::AfterSolve && stage!=Stage::AfterNewE &&
      stage!=Stage::DepositSnapshot && stage!=Stage::DepositComplete) return;
  // Inspect both copies of the transverse physical block interface that
  // first disagrees. Include the offset value for each actual field level.
  constexpr int location[3]={8,2,1};
  constexpr int cells[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  std::set<const PIC::Mesh::cDataCornerNode*> replicas;
  for (auto* node=PIC::Mesh::mesh->BranchBottomNodeList;node;node=node->nextBranchBottomNode) {
    if (!node->block || node->IsGhostNodeFlag) continue;
    if (stage==Stage::AfterAssembly) {
      // The row's E support across the y/z block edge at (8,1,2).
      const int origin[3]={FirstXCell(node),static_cast<int>(std::lround(node->xmin[1]/h)),
          static_cast<int>(std::lround(node->xmin[2]/h))};
      const int i=8-origin[0],j=1-origin[1],k=2-origin[2];
      if (i>=-1 && i<=cells[0]+1 && j>=-1 && j<=cells[1]+1 && k>=-1 && k<=cells[2]+1) {
        const auto* p=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        std::fprintf(replicaTrace,"H %llu %d %d %d %d %p\n",static_cast<unsigned long long>(generation),
            node->Thread,origin[0],origin[1],origin[2],static_cast<const void*>(p));
      }
    }
    int local[3];
    bool contains=true;
    for (int d=0;d<3;++d) {
      local[d]=location[d]-std::lround(node->xmin[d]/h);
      contains=contains && local[d]>=0 && local[d]<=cells[d];
    }
    if (!contains) continue;
    auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(local[0],local[1],local[2]));
    if (!corner) continue;
    replicas.insert(corner);
    const auto* base=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
    std::fprintf(replicaTrace,"%u %llu %d %d %d %d",static_cast<unsigned>(stage),
        static_cast<unsigned long long>(generation),node->Thread,local[0],local[1],local[2]);
    for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep,FS::OffsetE_DepositSnapshot,FS::JxOffsetIndex*static_cast<int>(sizeof(double))}) {
      const auto* value=reinterpret_cast<const double*>(base+offset);
      std::fprintf(replicaTrace," %a %a %a",value[0],value[1],value[2]);
    }
    std::fputc('\n',replicaTrace);
  }
  if (stage==Stage::AfterAssembly) {
    for (int index=0;index<FS::Solver->MatrixRowTableLength;++index) {
      auto* row=FS::Solver->MatrixRowTable[index];
      if (!replicas.count(row->CornerNode)) continue;
      const auto g=static_cast<unsigned long long>(generation);
      std::fprintf(replicaTrace,"R %llu %d %a\n",g,row->iVar,row->Rhs);
      int ordinal=0;
      for (const auto& term:row->support_corner_vector) {
        if (ordinal==102 || ordinal==156) std::fprintf(replicaTrace,"P %llu %d %d %p\n",
            g,row->iVar,ordinal,static_cast<void*>(term.corner));
        std::fprintf(replicaTrace,"Q %llu %d %d %d %a %a\n",
            g,row->iVar,ordinal++,static_cast<int>(term.quantity),term.coeff,FS::SampleRhsScalar(term));
      }
      ordinal=0;
      for (const auto& term:row->support_center_vector) std::fprintf(replicaTrace,"B %llu %d %d %d %a %a\n",
          g,row->iVar,ordinal++,static_cast<int>(term.quantity),term.coeff,FS::SampleRhsScalar(term));
      for (int term=0;term<row->nNonZeroElements;++term) std::fprintf(replicaTrace,"M %llu %d %d %a %a\n",
          g,row->iVar,term,row->Elements[term].MatrixElementParameterTable[0],row->ElementDataTable[term].MatrixElementValue);
    }
  }
}

inline void InitialFields() {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    const int first=FirstXCell(node);
    const int firstY=std::lround(node->xmin[1]/h),firstZ=std::lround(node->xmin[2]/h);
    for (int k=-1;k<=_BLOCK_CELLS_Z_+1;++k) for (int j=-1;j<=_BLOCK_CELLS_Y_+1;++j)
      for (int i=-1;i<=_BLOCK_CELLS_X_+1;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (!corner) continue;
        auto* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
          auto* e=reinterpret_cast<double*>(data+offset);
          std::fill_n(e,3,0.0);
          // A single periodic corner seeds every spatial Fourier mode.
          // The diagnostic amplitude and physical corner are rank independent.
          if (parallelControl!=ParallelControl::Off) {
            // One longitudinal wavelength along B: E_z(z)=E_0 cos(2*pi*z/L_z).
            constexpr double harmonic[baseNz]={1.0,0.0,-1.0,0.0};
            e[2]=Eref*perturbation*harmonic[((firstZ+k)%nz+nz)%nz];
          }
          else if (!fourierModes.empty()) {
            // Real Fourier seed at physical corners, including periodic
            // replicas. Opposite signs use exactly the same marker load.
            // Cosine supplies both conjugate modes, or one self-conjugate
            // mode. The same lattice index denotes the same physical wave
            // on both grids because the box lengths are held fixed.
            const int x=PeriodicIndex(first+i);
            const int y=((firstY+j)%ny+ny)%ny,z=((firstZ+k)%nz+nz)%nz;
            double value=0.0;
            for (const auto& m:fourierModes) {
              const double phase=static_cast<double>(m[0]*x)/nx+
                  static_cast<double>(m[1]*y)/ny+static_cast<double>(m[2]*z)/nz;
              value+=std::cos(2*pi*phase);
            }
            e[0]=Eref*perturbation*value;
            e[1]=-0.5*e[0];
            e[2]=0.25*e[0];
          }
          else if (perturbation!=0 && PeriodicIndex(first+i)==8 && (firstY+j-1)%ny==0 && (firstZ+k-1)%nz==0) {
            e[0]=Eref*perturbation;
            e[1]=-0.5*e[0];
            e[2]=0.25*e[0];
          }
        }
      }
    for (int k=-1;k<_BLOCK_CELLS_Z_+1;++k) for (int j=-1;j<_BLOCK_CELLS_Y_+1;++j)
      for (int i=-1;i<_BLOCK_CELLS_X_+1;++i) {
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (!center) continue;
        auto* data=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        for (int offset:{FS::CurrentBOffset,FS::PrevBOffset}) {
          auto* b=reinterpret_cast<double*>(data+offset);
          b[FS::BxOffsetIndex]=b[FS::ByOffsetIndex]=0.0;
          b[FS::BzOffsetIndex]=Bref*field[PeriodicIndex(first+i)];
        }
      }
  }
  PIC::BC::ExternalBoundary::UpdateData();
}

inline double AbsB(const Block* node,int i,int j,int k) {
  auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
  Require(center!=nullptr,"SLAB-EQ: missing centre");
  const auto* b=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
      PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
  return b[FS::BzOffsetIndex];
}

inline void ObserveOrbitPush(std::uint64_t deposit,FS::BoundaryDiagnostics::PushKind kind,long int ptr,int species,
    const double* x,const double* midpoint,const Block* block) {
  if (profileStep!=1) return;
  Require(deposit!=0 && deposit==orbitAuditDeposit && kind==FS::BoundaryDiagnostics::PushKind::FullOrbit,
      "SLAB-EQ: orbit audit push does not match its solved deposit");
  auto* data=PB::GetParticleDataPointer(ptr);
  const auto units=FS::Units::ParticleChargeMass(species);
  const double weight=block->block->GetLocalParticleWeight(species)*PB::GetIndividualStatWeightCorrection(data);
  std::lock_guard<std::mutex> lock(orbitAuditLock);
  // Positions and midpoint velocities use mover length units. The audit
  // scorer converts vbar to Gaussian length units and independently
  // assigns the contribution q_G*w*vbar_G*S_c(x)/V_G to each corner.
  std::fprintf(orbitAudit,"P %llu %d %a %a %a %a %a %a %a %a\n",static_cast<unsigned long long>(deposit),
      species,x[0],x[1],x[2],units.qGaussian,weight,midpoint[0],midpoint[1],midpoint[2]);
  ++orbitAuditMarkers;
}

using ModalValue=std::complex<long double>;

inline ModalValue ObserveParallelMarkers(int transition,double currentScale) {
  // The markers still carry (X^{n+1/2}, v_parallel^n) here. Project
  // q w v_parallel onto the corner Fourier mode with the CIC shape.
  // This is the scalar streaming moment along the equilibrium field,
  // before the electric response. It excludes drifts, the intrinsic
  // magnetization curl and the ion current that enter the solved J.
  const auto& mode=fourierModes.front();
  const int cells[3]={nx,ny,nz};
  ModalValue edge[3];
  for (int d=0;d<3;++d) edge[d]=std::polar(1.0L,-2.0L*pi*mode[d]/cells[d])-1.0L;
  long double local[6]{},total[6]{};
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block || node->Thread!=PIC::ThisThread || node->IsGhostNodeFlag) continue;
    const double baseWeight=node->block->GetLocalParticleWeight(electron);
    for (int cell=0;cell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;++cell) {
      for (long ptr=node->block->FirstCellParticleTable[cell];ptr!=-1;ptr=PB::GetNext(ptr)) {
        auto* data=PB::GetParticleDataPointer(ptr);
        if (PB::GetI(data)!=electron) continue;
        const long double w=baseWeight*PB::GetIndividualStatWeightCorrection(data);
        const long double v=PB::GetVParallel(data);
        double x[3];
        PB::GetX(x,data);
        ModalValue gather=1.0L;
        long double angle=0.0L;
        for (int d=0;d<3;++d) {
          const long double coordinate=x[d]/h;
          const long double index=std::floor(coordinate);
          angle-=2.0L*pi*mode[d]*index/cells[d];
          gather*=1.0L+(coordinate-index)*edge[d];
        }
        gather*=std::polar(1.0L,angle);
        local[0]+=w*v*gather.real();
        local[1]+=w*v*gather.imag();
        if (transition==0) {
          local[2]+=1.0L;
          local[3]+=w;
          local[4]+=w*v;
          local[5]+=w*v*v;
        }
      }
    }
  }
  MPI_Allreduce(local,total,6,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (transition==0 && PIC::ThisThread==0) {
    std::printf("SLAB_EQ_LOAD %s %.0Lf %.21Le %.21Le %.21Le\n",
        !compareParallelLoads ? "default" : fourStreamLoad ? "four-stream" : "paired-beams",
        total[2],total[3],total[4],total[5]);
  }
  const auto units=FS::Units::ParticleChargeMass(electron);
  const double hGaussian=h*FS::length_conv;
  const long double scale=units.qGaussian*FS::length_conv*currentScale/(hGaussian*hGaussian*hGaussian*nx*ny*nz);
  return scale*ModalValue(total[0],total[1]);
}

inline void ObserveSlabProfile(FS::BoundaryDiagnostics::Stage stage,std::uint64_t generation) {
  if (replicaTrace) ObserveReplicas(stage,generation);
  // E^{n+theta} is already stored on the owner after this solve. The
  // retained deposit and B^n still belong to step n, before the field
  // and particle advances. The observer uses zero-based transition n,
  // while the driver counts the first accepted solve as step 1.
  if (stage!=FS::BoundaryDiagnostics::Stage::AfterSolve) return;
  const int transition=profileStep-1;
  auto active=[&](const ProfileWindow& window) {return transition>=window.first && transition<window.last;};
  const bool audit=orbitAudit && transition==0;
  const bool modal=modalStride>0 && transition%modalStride==0;
  if (!audit && !modal && std::none_of(profileWindows.begin(),profileWindows.end(),active)) return;
  if (audit) {
    Require(generation!=0 && orbitAuditDeposit==0,"SLAB-EQ: missing or duplicate orbit audit solve");
    orbitAuditDeposit=generation;
  }
  std::vector<double> localE(3*nx*ny*nz),solvedE(localE.size());
  std::vector<int> localOwner(nx*ny*nz),ownerCount(localOwner.size());
  const auto cornerID=[](int i,int j,int k) {
    return (i%nx+nx)%nx+nx*((j%ny+ny)%ny+ny*((k%nz+nz)%nz));
  };
  const auto visit=[&](auto operation) {
    for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
      auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
      if (!node->block || node->Thread!=PIC::ThisThread || node->IsGhostNodeFlag) continue;
      const int firstX=FirstXCell(node);
      const int firstY=std::lround(node->xmin[1]/h),firstZ=std::lround(node->xmin[2]/h);
      for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
        for (int i=0;i<_BLOCK_CELLS_X_;++i) {
          auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
          const auto* base=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+
              PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
          operation(base,firstX+i,firstY+j,firstZ+k,AbsB(node,i,j,k));
        }
    }
  };
  visit([&](const double* base,int x,int y,int z,double) {
    const int id=cornerID(x,y,z);
    ++localOwner[id];
    const auto* half=base+FS::OffsetE_HalfTimeStep/sizeof(double);
    std::copy_n(half,3,localE.data()+3*id);
  });
  // Publish one solved E value per physical corner. The mass response
  // always samples that canonical value at a periodic or MPI face.
  MPI_Allreduce(localOwner.data(),ownerCount.data(),nx*ny*nz,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (int n:ownerCount) Require(n==1,"SLAB-EQ: profile corner lacks a unique owner");
  MPI_Allreduce(localE.data(),solvedE.data(),3*nx*ny*nz,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  const double currentScale=4*pi*h*FS::length_conv/(FS::LightSpeed*FS::B_conv*Bref);
  // For the modal trace record E^{n+theta}/E_ref, J_hat and the
  // solved midpoint current. Each J coefficient is normalized by
  // c_G B_ref,G/(4*pi*h_G). The transform uses physical corner indices
  // and includes each physical corner only once.
  std::array<ModalValue,9> modalLocal{};
  constexpr int shift[3]={0,-1,1};
  visit([&](const double* base,int x,int y,int z,double magnetic) {
    const auto* mass=base+FS::MassMatrixOffsetIndex;
    const double deposited[3]={base[FS::JxOffsetIndex],base[FS::JyOffsetIndex],base[FS::JzOffsetIndex]};
    long double current[3]{deposited[0],deposited[1],deposited[2]};
    // J_c = J_hat_c + sum_d M_cd E^{n+theta}_d. J_hat includes the
    // intrinsic magnetization curl for GC electrons. The mass blocks
    // act on Gaussian fields, so convert the stored corner E.
    for (int dk=0;dk<3;++dk) for (int dj=0;dj<3;++dj) for (int di=0;di<3;++di) {
      const int offset=di+3*dj+9*dk;
      const auto* electric=solvedE.data()+3*cornerID(x+shift[di],y+shift[dj],z+shift[dk]);
      for (int row=0;row<(modal ? 3 : 2);++row) for (int d=0;d<3;++d)
        current[row]+=static_cast<long double>(mass[9*offset+3*row+d])*electric[d]*FS::E_conv;
    }
    if (modal) {
      const int id=cornerID(x,y,z);
      for (int d=0;d<3;++d) {
        modalLocal[d]+=static_cast<long double>(solvedE[3*id+d]/Eref)*modalPhase[id];
        modalLocal[d+3]+=static_cast<long double>(currentScale*deposited[d])*modalPhase[id];
        modalLocal[d+6]+=currentScale*current[d]*modalPhase[id];
      }
    }
    if (audit) std::fprintf(orbitAudit,"J %llu %d %La %La\n",static_cast<unsigned long long>(generation),
        cornerID(x,y,z),current[0],current[1]);
    const int index=PeriodicIndex(x);
    for (auto& window:profileWindows) if (active(window)) {
      for (int d=0;d<2;++d) window.sum[d][index]+=current[d]*currentScale;
      // Subtract the reference before averaging to retain a small ripple.
      window.sum[2][index]+=(magnetic-Bref)/Bref;
    }
  });
  for (auto& window:profileWindows) if (active(window)) ++window.samples;
  if (modal) {
    const auto parallelCurrent=ObserveParallelMarkers(transition,currentScale);
    std::array<long double,18> local{},global{};
    for (int d=0;d<9;++d) {
      local[2*d]=modalLocal[d].real();
      local[2*d+1]=modalLocal[d].imag();
    }
    MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      std::printf("SLAB_EQ_MODAL %d",transition);
      for (auto value:global) std::printf(" %La",value/(nx*ny*nz));
      std::printf(" %La %La\n",parallelCurrent.real(),parallelCurrent.imag());
    }
  }
}

inline void WriteSlabProfile() {
  if (!profileTrace) return;
  for (const auto& window:profileWindows) {
    Require(window.samples==window.last-window.first,"SLAB-EQ: missing solved profile samples");
    std::vector<long double> total[3]={std::vector<long double>(nx),std::vector<long double>(nx),
        std::vector<long double>(nx)};
    for (int d=0;d<3;++d)
      MPI_Allreduce(window.sum[d].data(),total[d].data(),nx,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread!=0) continue;
    const auto path=window.name.empty() ? std::string("slab-profile.dat") : "slab-profile-"+window.name+".dat";
    FILE* profile=std::fopen(path.c_str(),"w");
    Require(profile!=nullptr,"SLAB-EQ: could not open the profile output");
    std::fprintf(profile,"# %d solved samples, x J_x/(c_G B_ref/4pi h_G) J_y/(c_G B_ref/4pi h_G) (B_z-B_ref)/B_ref\n",
        window.samples);
    const long double scale=static_cast<long double>(window.samples)*ny*nz;
    for (int i=0;i<nx;++i) std::fprintf(profile,"%d %.18Le %.18Le %.18Le\n",i,
        total[0][i]/scale,total[1][i]/scale,total[2][i]/scale);
    Require(std::fclose(profile)==0,"SLAB-EQ: could not write the profile output");
  }
}

inline void LoadProfileWindows() {
  if (profileTrace) profileWindows.push_back({"",static_cast<int>(9LL*finalStep/10),finalStep});
  const char* path=std::getenv("SLAB_EQ_PROFILE_WINDOWS");
  if (path) {
    Require(profileTrace,"SLAB-EQ: profile windows require SLAB_EQ_PROFILE_TRACE");
    std::ifstream input(path);
    Require(static_cast<bool>(input),"SLAB-EQ: could not open diagnostic profile windows");
    std::set<std::string> names;
    std::string name;
    while (input>>name) {
      int first,last;
      Require(name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==std::string::npos &&
          names.insert(name).second && static_cast<bool>(input>>first>>last) && 0<=first && first<last && last<=finalStep,
          "SLAB-EQ: invalid or duplicate diagnostic profile window");
      profileWindows.push_back({name,first,last});
    }
    Require(input.eof() && !names.empty(),"SLAB-EQ: no complete diagnostic profile window");
  }
  for (auto& window:profileWindows) for (auto& row:window.sum) row.resize(nx);
}

inline double RingPhase(std::uint64_t key) {
  // A test-only, layout-independent random rotation of each quiet
  // ring. Every phase is marginally uniform across the declared seeds.
  auto bits=key+0x9e3779b97f4a7c15ULL*(orbitSeed+1);
  bits=(bits^(bits>>30))*0xbf58476d1ce4e5b9ULL;
  bits=(bits^(bits>>27))*0x94d049bb133111ebULL;
  bits^=bits>>31;
  return 2*pi*static_cast<double>(bits>>11)*0x1p-53;
}

inline void LoadFullOrbitRing(Block* node,const double* center,double mu,double field,double gradient,
    std::uint64_t key,double parallel) {
  const double omega=electronCharge*field/electronMass;
  const double perpendicular=std::sqrt(2*mu*field/electronMass);
  const double drift=mu*gradient/(electronCharge*field);
  const double phase=RingPhase(key);
  for (int j=0;j<orbitPhases;++j) {
    const double phi=phase+j*(2*pi/orbitPhases);
    const double vx=perpendicular*std::cos(phi),vy=perpendicular*std::sin(phi);
    // For B along z use rho=b×v_perp/Omega. The gyrocenter depends on
    // the signed electron charge, so x = X - vy/Omega, y = Y + vx/Omega.
    double x[3]={center[0]-vy/omega,center[1]+vx/omega,center[2]};
    double velocity[3]={vx,vy+drift,parallel};
    if (staggerOrbitLaunch) {
      // Lapenta2017 commits x^{n+3/2}=x^{n+1/2}+dt*v^{n+1}.
      // If r^n=x^{n+1/2}-dt*v^n/2, the same step reads B at
      // r^n+dt*v^n/2 and advances r by dt*(v^n+v^{n+1})/2.
      // Load the same phase-space ring at integer time r^0, then
      // apply its first half drift. In uniform axial B this sets the
      // exact numerical orbit centre r^0-b x v^0/Omega. In the slab it
      // corrects the time staggering while preserving the prescribed
      // velocities, represented weights, and leading-order ring model.
      for (int d=0;d<3;++d) x[d]+=0.5*dt*velocity[d];
    }
    PB::InitiateParticle(x,velocity,nullptr,&electron,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
  }
}

inline void LoadParticles() {
  // Two quiet x samples per cell and one cold ion. At each x sample
  // the two-beam diagnostic uses two identical copies of each beam
  // to match the four-stream marker count and per-marker weights.
  // The four equal-weight speeds are ±v_t/2 and ±sqrt(7)*v_t/2.
  // Their mean is zero and <v_parallel²>=(1+7)*v_t²/8=v_t².
  // Both loads assign the same mu(X)=p_perp(X)/(n*B_cont(X)) at
  // each site, preserving the perpendicular pressure and Ampère load.
  const double scales[4]={fourStreamLoad ? -std::sqrt(7.0)/2 : -1.0,
      fourStreamLoad ? -0.5 : 1.0, fourStreamLoad ? 0.5 : -1.0,
      fourStreamLoad ? std::sqrt(7.0)/2 : 1.0};
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (node->IsGhostNodeFlag) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i) {
        double x[3]={node->xmin[0]+h*(i+0.5),node->xmin[1]+h*(j+0.5),node->xmin[2]+h*(k+0.5)};
        double velocity[3]={};
        PB::InitiateParticle(x,velocity,nullptr,&ion,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
        for (double offset:{0.25,0.75}) {
          x[0]=node->xmin[0]+h*(i+offset);
          const double s=x[0]/h;
          const double cosine=std::cos(2*pi*std::min(s,nx-s)/nx);
          const double continuous=Bref*std::sqrt(1-beta*a*cosine);
          const double mu=pMean*(1+a*cosine)/(numberDensity*continuous);
          if (fullOrbit) {
            const double kx=2*pi/(nx*h);
            const double gradient=Bref*Bref*beta*a*kx*std::sin(kx*x[0])/(2*continuous);
            const auto xc=static_cast<std::uint64_t>(std::floor(s));
            const auto yc=static_cast<std::uint64_t>(std::floor(x[1]/h));
            const auto zc=static_cast<std::uint64_t>(std::floor(x[2]/h));
            const auto key=4*(xc+nx*(yc+ny*zc))+(offset>0.5 ? 2 : 0);
            LoadFullOrbitRing(node,x,mu,continuous,gradient,key,-speed);
            LoadFullOrbitRing(node,x,mu,continuous,gradient,key+1,speed);
            continue;
          }
          double b[3],gradient[3][3];
          FS::GetGCMagneticFieldAndGradient(b,gradient,x,node,FS::CurrentBOffset);
          for (int iStream=0;iStream<(compareParallelLoads ? 4 : 2);++iStream) {
            velocity[2]=scales[iStream]*speed;
            const long ptr=PB::InitiateParticle(x,velocity,nullptr,&electron,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
            auto* data=PB::GetParticleDataPointer(ptr);
            PB::SetVParallel(velocity[2],data);
            PB::SetVNormal(std::sqrt(2*mu*b[2]/electronMass),data);
            PB::SetMagneticMoment(mu,data);
          }
        }
      }
  }
}

inline void Measure(int step) {
  // With transverse invariance, the Yee curl row is -[B_z(i)-B_z(i-1)]/h.
  // Compare it with 4*pi*J_y/c from the actual deposited corner. The
  // relative magnetic change includes both transverse components.
  double maximum[4]={};
  std::vector<double> orbitCurrent[2];
  if (fullOrbit && (step==0 || step==finalStep)) for (auto& row:orbitCurrent) row.resize(nx);
  int localCells=0;
  // A compact null-mode diagnostic can retain sparse snapshots while
  // still evaluating the same production maxima at every step. Keep
  // both endpoints even when the stride does not divide the run size.
  const bool writeTrace=trace && (step%fieldTraceStride==0 || step==finalStep);
  const int electricOffset=PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (node->IsGhostNodeFlag) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        const auto* base=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+electricOffset);
        const auto* e=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+electricOffset+FS::CurrentEOffset);
        const double curl=AbsB(node,i,j,k)-AbsB(node,i-1,j,k);
        const double source=4*pi*h*FS::length_conv*base[FS::JyOffsetIndex]/(FS::LightSpeed*FS::B_conv);
        if (fullOrbit && (step==0 || step==finalStep)) {
          const auto pos=PeriodicIndex(FirstXCell(node)+i);
          orbitCurrent[0][pos]+=4*pi*h*FS::length_conv*base[FS::JxOffsetIndex]/(FS::LightSpeed*FS::B_conv*Bref);
          orbitCurrent[1][pos]+=source/Bref;
        }
        maximum[0]=std::max(maximum[0],std::hypot(e[0],e[1],e[2])/Eref);
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        const auto* b=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
            PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
        const double change=std::hypot(b[FS::BxOffsetIndex],b[FS::ByOffsetIndex],
            b[FS::BzOffsetIndex]-Bref*field[PeriodicIndex(FirstXCell(node)+i)]);
        if (writeTrace) std::fprintf(trace,"%d %d %d %d %a %a %a %a %a %a\n",step,
            FirstXCell(node)+i,static_cast<int>(std::lround(node->xmin[1]/h))+j,
            static_cast<int>(std::lround(node->xmin[2]/h))+k,e[0]/Eref,e[1]/Eref,e[2]/Eref,
            b[FS::BxOffsetIndex]/Bref,b[FS::ByOffsetIndex]/Bref,b[FS::BzOffsetIndex]/Bref);
        maximum[1]=std::max(maximum[1],change/Bref);
        maximum[2]=std::max(maximum[2],std::abs(curl+source)/Bref);
        maximum[3]=std::max(maximum[3],std::abs(source)/Bref);
        Require(std::isfinite(change+curl+source+e[0]+e[1]+e[2]),"SLAB-EQ: nonfinite deposited state");
        ++localCells;
      }
  }
  double norms[4];
  int cells;
  MPI_Allreduce(maximum,norms,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&localCells,&cells,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(cells==nx*ny*nz,"SLAB-EQ: physical cells do not tile the declared mesh");
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_STEP %d %.17g %.17g %.17g %.17g\n",step,norms[0],norms[1],norms[2],norms[3]);
  if (fullOrbit && (step==0 || step==finalStep)) {
    for (int i=0;i<nx;++i) std::printf("SLAB_EQ_ORBIT_J %d %d %.17g %.17g\n",step,i,
        orbitCurrent[0][i]/(ny*nz),orbitCurrent[1][i]/(ny*nz));
  }
}

inline int Run() {
  static_assert(_PIC_GC_BM_PAIR_MODE_==_PIC_GC_BM_PAIR_MODE__S2_CENTRE_ && _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_,
      "SLAB-EQ supporting fixture requires periodic S2_CENTRE");
  constexpr int gridFactor=_BLOCK_CELLS_X_/32;
  static_assert((gridFactor==1 || gridFactor==2) && _BLOCK_CELLS_X_==32*gridFactor &&
      _BLOCK_CELLS_Y_==2*gridFactor && _BLOCK_CELLS_Z_==2*gridFactor,
      "SLAB-EQ requires 32x2x2 or 64x4x4 cells per block");
  PIC::InitMPI();
  PIC::Init_BeforeParser();
  // Refine all axes at fixed box size and fixed physical block boundaries.
  // The periodic mesh generator pads two physical blocks per direction
  // with the coarse fixture's two ghost blocks. Asking it for a smaller
  // h while keeping the block cell count would change the padded box.
  // Supply a separately balanced centre field and double rho_e/h on the
  // fine grid to hold the physical gyroradius fixed.
  if (const char* value=std::getenv("SLAB_EQ_GRID_FACTOR")) {
    Require(std::string(value)==std::to_string(gridFactor),"SLAB-EQ: grid factor must match the compiled block shape");
  }
  nx=gridFactor*baseNx;
  ny=gridFactor*baseNy;
  nz=gridFactor*baseNz;
  h=baseH/gridFactor;
  if (const char* value=std::getenv("SLAB_EQ_FOURIER_MODES")) {
    std::istringstream modes(value);
    while (modes>>std::ws && !modes.eof()) {
      std::array<int,3> m{};
      Require(static_cast<bool>(modes>>m[0]>>m[1]>>m[2]) &&
          -nx/2<=m[0] && m[0]<=nx/2 && -ny/2<=m[1] && m[1]<=ny/2 &&
          -nz/2<=m[2] && m[2]<=nz/2 && m!=std::array<int,3>{},
          "SLAB-EQ: Fourier modes must be nonzero resolved integer triples");
      fourierModes.push_back(m);
    }
    Require(!fourierModes.empty(),"SLAB-EQ: expected at least one Fourier mode");
  }
  int steps;
  std::ifstream seed("slab-eq.input");
  Require(static_cast<bool>(seed>>beta>>steps) && beta>0 && beta*a<1 && steps>0,"SLAB-EQ: invalid beta or steps");
  finalStep=steps;
  field.resize(nx);
  for (auto& b:field) Require(static_cast<bool>(seed>>b) && b>0 && std::isfinite(b),"SLAB-EQ: invalid centre profile");
  double omegaDt=4.0,gyroRadius=defaultGyroRadius;
  seed>>std::ws;
  if (!seed.eof()) {
    Require(static_cast<bool>(seed>>omegaDt>>perturbation) && omegaDt>0 && std::isfinite(omegaDt) &&
        (perturbation>=0 || !fourierModes.empty()) && std::isfinite(perturbation),
        "SLAB-EQ: invalid diagnostic scale or perturbation");
    seed>>std::ws;
    if (!seed.eof()) {
      // A preparation run can vary the maximum gyro radius at fixed beta.
      // With L=1/k_x this third optional value is rho_e/h, constrained by
      // the existing GCV-12 ordering rho_e/L <= 0.01. It also keeps each
      // full-orbit ring inside the x quarter-cell launch margin.
      double gyroRadiusOverH;
      Require(static_cast<bool>(seed>>gyroRadiusOverH) && gyroRadiusOverH>0.0 &&
          gyroRadiusOverH*(2*pi/nx)<=0.01,"SLAB-EQ: invalid rho_e/h or rho_e/L");
      gyroRadius=gyroRadiusOverH*h;
      seed>>std::ws;
      Require(seed.eof(),"SLAB-EQ: unexpected data after rho_e/h");
    }
  }
  if (const char* value=std::getenv("SLAB_EQ_ORBIT_SEED")) {
    char* end=nullptr;
    errno=0;
    orbitSeed=std::strtoull(value,&end,10);
    Require(errno==0 && value[0]>='0' && value[0]<='9' && end && *end=='\0' && PIC::nTotalThreads==1 &&
        omegaDt*std::sqrt(1+beta*a)<=0.2,"SLAB-EQ: invalid single-rank full-orbit seed or time step");
    fullOrbit=true;
  }
  if (const char* value=std::getenv("SLAB_EQ_ORBIT_LAUNCH")) {
    const std::string mode(value);
    Require(fullOrbit && (mode=="archived" || mode=="staggered"),
        "SLAB-EQ: choose archived or staggered launch with a full-orbit seed");
    staggerOrbitLaunch=mode=="staggered";
  }
  if (const char* value=std::getenv("SLAB_EQ_ORBIT_PHASES")) {
    const std::string count(value);
    Require(fullOrbit && (count=="4" || count=="8" || count=="16"),
        "SLAB-EQ: full-orbit phase count must be 4, 8 or 16");
    orbitPhases=std::stoi(count);
  }
  if (const char* value=std::getenv("SLAB_EQ_PARALLEL_CONTROL")) {
    const std::string mode(value);
    Require(!fullOrbit && nx==baseNx && fourierModes.empty() && perturbation>0 && (mode=="beams" || mode=="cold"),
        "SLAB-EQ: choose beams or cold for the longitudinal control");
    parallelControl=mode=="beams" ? ParallelControl::TwoBeams : ParallelControl::Cold;
  }
  if (const char* value=std::getenv("SLAB_EQ_STREAM_LOAD")) {
    const std::string load(value);
    Require(!fullOrbit && parallelControl==ParallelControl::Off && (load=="paired-beams" || load=="four-stream"),
        "SLAB-EQ: select paired-beams or four-stream for a GC diagnostic load");
    compareParallelLoads=true;
    fourStreamLoad=load=="four-stream";
  }
  if (const char* value=std::getenv("SLAB_EQ_MODAL_STRIDE")) {
    char* end=nullptr;
    errno=0;
    const unsigned long interval=std::strtoul(value,&end,10);
    Require(!fullOrbit && fourierModes.size()==1 && errno==0 && value[0]>='0' && value[0]<='9' &&
        end && *end=='\0' && interval>0 && interval<=static_cast<unsigned long>(finalStep),
        "SLAB-EQ: modal diagnostics require exactly one Fourier mode and a valid stride");
    modalStride=static_cast<int>(interval);
    const auto& mode=fourierModes.front();
    modalPhase.reserve(nx*ny*nz);
    for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
      const long double phase=static_cast<long double>(mode[0]*i)/nx+
          static_cast<long double>(mode[1]*j)/ny+static_cast<long double>(mode[2]*k)/nz;
      modalPhase.push_back(std::polar(1.0L,-2.0L*pi*phase));
    }
  }
  if (std::getenv("SLAB_EQ_FIELD_TRACE")) {
    char name[40];
    std::snprintf(name,sizeof name,"slab-field-rank%03d.txt",PIC::ThisThread);
    trace=std::fopen(name,"w");
    Require(trace!=nullptr,"SLAB-EQ: cannot open the field trace");
  }
  if (const char* value=std::getenv("SLAB_EQ_FIELD_TRACE_STRIDE")) {
    char* end=nullptr;
    errno=0;
    const unsigned long interval=std::strtoul(value,&end,10);
    Require(trace && errno==0 && value[0]>='0' && value[0]<='9' && *end=='\0' && interval>0 &&
        interval<=static_cast<unsigned long>(finalStep),"SLAB-EQ: invalid sampled field trace stride");
    fieldTraceStride=static_cast<int>(interval);
  }
  if (std::getenv("SLAB_EQ_REPLICA_TRACE")) {
    Require(nx==baseNx,"SLAB-EQ: replica trace indices refer to the coarse grid");
    char name[40];
    std::snprintf(name,sizeof name,"slab-replicas-rank%03d.txt",PIC::ThisThread);
    replicaTrace=std::fopen(name,"w");
    Require(replicaTrace!=nullptr,"SLAB-EQ: cannot open the replica trace");
  }
  profileTrace=std::getenv("SLAB_EQ_PROFILE_TRACE")!=nullptr;
  LoadProfileWindows();
  if (std::getenv("SLAB_EQ_ORBIT_AUDIT")) {
    Require(fullOrbit,"SLAB-EQ: orbit audit requires a single-rank full-orbit run");
    orbitAudit=std::fopen("slab-orbit-audit.dat","w");
    Require(orbitAudit!=nullptr,"SLAB-EQ: could not open the orbit audit");
    FS::BoundaryDiagnostics::ObservePush=ObserveOrbitPush;
  }
  if (replicaTrace || profileTrace || orbitAudit || modalStride>0) FS::BoundaryDiagnostics::ObserveField=ObserveSlabProfile;
  srand(100);
  rnd_seed(100);
  double lo[3]={},hi[3]={nx*h,ny*h,nz*h};
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  Periodic::Init(lo,hi,Resolution);
  if (PIC::ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("slab-eq.mesh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("slab-eq.mesh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  for (int s=0;s<PIC::nTotalSpecies;++s) {
    if (PIC::MolecularData::GetElectricCharge(s)<0) electron=s;
    if (PIC::MolecularData::GetElectricCharge(s)>0) ion=s;
  }
  Require(PIC::nTotalSpecies==2 && electron>=0 && ion>=0,"SLAB-EQ: expected electron and proton");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(electron,!fullOrbit);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;
  const auto units=FS::Units::ParticleChargeMass(electron);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  const auto proton=FS::Units::ParticleChargeMass(ion);
  // Match the NORM reference cyclotron rate using baseH/c to define the
  // unit, so reducing the computational cell size leaves B_ref fixed.
  Bref*=proton.mCode*FS::Units::LightSpeedSI/(std::abs(proton.qCode)*baseH);
#endif
  Eref=Bref*(FS::B_conv/FS::E_conv);
  electronMass=units.mCode;
  electronCharge=units.qCode;
  const double omega=std::abs(units.qCode)*Bref/electronMass;
  // T_parallel = p_mean/n. Set its speed by the maximum continuous
  // perpendicular gyro radius and set dt by the declared |Omega_ref|*dt.
  speed=gyroRadius*omega*std::sqrt((1-beta*a)/(2*(1+a)));
  const double gaussBref=Bref*FS::B_conv;
  // Magnetic pressure is B_G^2/(8*pi). In NORM both the field and the
  // species mass returned above are normalized already. In SI convert
  // the solver energy density in erg/cm^3 to the mover's J/m^3.
  pMean=beta*gaussBref*gaussBref/(8*pi);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  pMean*=FS::length_conv/FS::mass_conv;
#endif
  numberDensity=pMean/(electronMass*speed*speed);
  // The cold control changes the parallel distribution only. Its
  // perpendicular invariants, plasma frequency and Ampère load are fixed.
  if (parallelControl==ParallelControl::Cold) speed=0.0;
  dt=omegaDt/omega;
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  Periodic::InitBlockPairTable();
  const int electronMarkersPerCell=fullOrbit ? 4*orbitPhases : compareParallelLoads ? 8 : 4;
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(electron,numberDensity*h*h*h/electronMarkersPerCell);
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(ion,numberDensity*h*h*h);
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();
  FS::AllowExperimentalGuidingCenterCoupling=true;
  FS::theta=0.5;
  FS::SetIC=InitialFields;
  FS::Init_IC();
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  FS::LinearSolverSettings.MaxRestarts=3;
  PIC::CPLR::FLUID::EFieldTol=1e-12;
  PIC::CPLR::FLUID::EFieldIter=200;
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_SETUP beta=%.17g dt=%.17g c=%.17g vz=%.17g B=%.17g E=%.17g density=%.17g\n",
      beta,dt,FS::LightSpeed/FS::length_conv,speed,Bref,Eref,numberDensity);
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_GRID %d %d %d h=%.17g rho=%.17g\n",nx,ny,nz,h,gyroRadius);
  if (orbitAudit) {
    std::fprintf(orbitAudit,"# GCV12_ORBIT_AUDIT 1\nU %d %d %d %a %a %d\n",
        nx,ny,nz,h,FS::length_conv,nx*ny*nz*(4*orbitPhases+1));
  }
  LoadParticles();
  Periodic::ExchangeParticles();
  PIC::Parallel::UpdateGhostBlockData();
  FS::UpdateJMassMatrix();
  Measure(0);
  for (int step=1;step<=steps;++step) {
    profileStep=step;
    PIC::TimeStep();
    PIC::BC::ExternalBoundary::UpdateData();
    const auto& solve=FS::LinearSolverReport;
    if (PIC::ThisThread==0) std::printf("SLAB_EQ_SOLVE %d %.17g %.17g %.17g %s\n",step,
        solve.RhsNorm/gaussBref,solve.ResidualNorm/gaussBref,solve.RelativeResidual,FS::LinearSolverStatusName(solve.Status));
    Measure(step);
  }
  WriteSlabProfile();
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_COMPLETE %d\n",steps);
  if (trace) std::fclose(trace);
  if (replicaTrace) std::fclose(replicaTrace);
  if (orbitAudit) {
    Require(orbitAuditMarkers==nx*ny*nz*(4*orbitPhases+1),"SLAB-EQ: missing first orbit pushes");
    FS::BoundaryDiagnostics::ObservePush=nullptr;
    Require(std::fclose(orbitAudit)==0,"SLAB-EQ: could not write the orbit audit output");
  }
  MPI_Finalize();
  return EXIT_SUCCESS;
}
}
