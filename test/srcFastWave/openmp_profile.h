#ifndef FAST_WAVE_OPENMP_PROFILE_H
#define FAST_WAVE_OPENMP_PROFILE_H

#include "ecsim/periodic_openmp.h"
#include <cstdint>

namespace FastWaveOpenMP {
namespace O=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicOpenMP;
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace P=PIC::ParticleBuffer;
using Node=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
constexpr int nx=_BLOCK_CELLS_X_, ny=_BLOCK_CELLS_Y_, nz=_BLOCK_CELLS_Z_;
inline bool active=false, mesh64=false, writeSnapshot=false, witness=false;
inline bool omitDriverFields=false, omitDriverParticles=false;
inline std::string snapshotPath;
inline int snapshotRanks=0;

inline void Require(bool condition,const char* message) {
  if (!condition) exit(__LINE__,__FILE__,message);
}

inline void Parse(int argc,char** argv) {
  if (argc<=1) return;
  mesh64=std::strcmp(argv[1],"--profile-fast-wave-64")==0;
  active=mesh64 || std::strcmp(argv[1],"--profile-fast-wave")==0;
  if (!active) return;
  Require(_MESH_DIMENSION_==3 && _CUDA_MODE_==_OFF_ &&
          _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_ &&
          _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_ &&
          _PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_OFF_ &&
          _AMR_MESH_TYPE_==_AMR_MESH_TYPE__UNIFORM_ &&
          _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_,
          "fast-wave profile requires uniform periodic CPU full-orbit Lapenta2017 ECSIM");
  Require(mesh64 ? (nx==8 && ny==4 && nz==2) : (nx==16 && ny==8 && nz==4),
          "fast-wave profile block dimensions disagree with the selected fixture");
  int mpiThread=0;
  MPI_Query_thread(&mpiThread);
  Require(mpiThread>=MPI_THREAD_FUNNELED,"fast-wave profile requires MPI_THREAD_FUNNELED");
  for (int i=2;i<argc;++i) {
    const std::string option=argv[i];
    if (option=="--export" || option=="--load") {
      Require(snapshotPath.empty() && i+2<argc,"snapshot expects a path prefix and source rank count");
      snapshotPath=argv[++i];
      const std::string count=argv[++i];
      Require(count=="1" || count=="4","snapshot expects a source rank count of 1 or 4");
      snapshotRanks=std::stoi(count);
      writeSnapshot=option=="--export";
    }
    else if (option=="--witness") witness=true;
    else if (option=="--trace") O::trace=true;
    else if (option=="--planes") O::depositPlanes=1;
    else if (option=="--slabs") O::depositPlanes=2;
    else if (option=="--cap-team") O::capDepositTeam=true;
    else if (option=="--scratch-control") O::depositScratchLimit=0;
    else if (option=="--cell-mover") O::cellMover=true;
    else if (option=="--selective-fields") O::selectiveFields=true;
    else if (option=="--omit-second-b") O::omitSecondB=true;
    else if (option=="--omit-driver-fields") omitDriverFields=true;
    else if (option=="--omit-driver-particles") omitDriverParticles=true;
    else Require(false,"unknown fast-wave profile option");
  }
  // The normal MPI exchange can attach incoming lists in arrival order.
  // Freeze that independent source of roundoff across profiling arms.
  // Use the production repeatable exchange path also used by nightly runs.
  PIC::Parallel::DeterministicParticleExchangeOrder=true;
  Require(!snapshotPath.empty(),"fast-wave profile requires --export or --load");
  Require(!writeSnapshot || (!mesh64 && snapshotRanks==PIC::nTotalThreads),
          "snapshot export requires the original mesh and matching source rank count");
  Require(_COMPILATION_MODE_==_COMPILATION_MODE__HYBRID_ ||
          !(O::depositPlanes || O::capDepositTeam || O::cellMover),
          "requested OpenMP work partition needs a hybrid build");
}

inline bool Owner(Node* node) {
  return node->block && node->Thread==PIC::ThisThread && !node->IsGhostNodeFlag;
}

inline void CheckMesh() {
  PIC::Mover::RequireECSIMFullOrbitMover();
  namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
  int physical=0,adjacent=0,far=0,owned=0;
  for (auto* n=PIC::Mesh::mesh->BranchBottomNodeList;n;n=n->nextBranchBottomNode) {
    const int cells[]={nx,ny,nz};
    bool touches=true;
    for (int d=0;d<3;++d) {
      const double width=n->xmax[d]-n->xmin[d];
      Require(width==cells[d],"fast-wave profile requires unit cell width");
      touches &= n->xmax[d]>=Periodic::xminOriginal[d] && n->xmin[d]<=Periodic::xmaxOriginal[d];
    }
    if (!n->IsGhostNodeFlag) { ++physical; if (Owner(n)) ++owned; }
    else if (touches) ++adjacent;
    else ++far;
  }
  Require(physical==(mesh64 ? 64 : 8) && adjacent==(mesh64 ? 152 : 56) &&
          far==(mesh64 ? 296 : 0),"unexpected fast-wave periodic block inventory");
  Require(Periodic::BlockPairTableLength==adjacent+far,"invalid periodic image count");
  std::printf("FW_MESH rank=%d ranks=%d threads=%d compilation=%d list_mode=%d cells=%d,%d,%d "
              "physical=%d adjacent=%d far=%d owned=%d\n",
              PIC::ThisThread,PIC::nTotalThreads,PIC::nTotalThreadsOpenMP,
              _COMPILATION_MODE_,_PIC_TEMP_PARTICLE_LIST_MODE_,nx,ny,nz,physical,adjacent,far,owned);
}

// Eight doubles per record, without native-struct padding. Positions and
// velocities use the driver's NORM units. Weight is the buffer correction
// to the checked species-global weight. (File rank, record ordinal) is the
// stable launch key. Write each cell in reverse list order because the
// production InitiateParticle inserts at the head of the destination list.
inline std::string RankPath(const std::string& prefix,int rank) {
  return prefix+"."+std::to_string(rank)+".bin";
}

inline void SaveParticles(const std::string& prefix,bool forReload) {
  std::ofstream stream(RankPath(prefix,PIC::ThisThread),std::ios::binary);
  auto save=[&](long p) {
    const double* x=P::GetX(p);
    const double* v=P::GetV(p);
    double row[]{x[0],x[1],x[2],v[0],v[1],v[2],double(P::GetI(p)),
                 P::GetIndividualStatWeightCorrection(p)};
    stream.write(reinterpret_cast<const char*>(row),sizeof row);
  };
  std::vector<long> reversed;
  for (auto* n=PIC::Mesh::mesh->BranchBottomNodeList;n;n=n->nextBranchBottomNode) if (Owner(n))
    for (int c=0;c<nx*ny*nz;++c) {
      reversed.clear();
      for (long p=n->block->FirstCellParticleTable[c];p!=-1;p=P::GetNext(p)) {
        if (forReload) reversed.push_back(p);
        else save(p);
      }
      for (auto it=reversed.rbegin();it!=reversed.rend();++it) save(*it);
    }
  stream.close();
  Require(bool(stream),"could not write fast-wave snapshot");
}

inline void LoadParticles() {
  namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
  Require(PIC::nTotalSpecies==2 && PIC::ParticleWeightTimeStep::GlobalParticleWeight[0]==
          1e-2*0.0795774715459477 && PIC::ParticleWeightTimeStep::GlobalParticleWeight[1]==
          1e-2*0.0795774715459477,"fast-wave snapshot requires its original species weights");
  long expected=0,local=0,total=0;
  for (int rank=0;rank<snapshotRanks;++rank) {
    std::ifstream stream(RankPath(snapshotPath,rank),std::ios::binary);
    Require(bool(stream),"could not open fast-wave snapshot");
    double row[8];
    while (stream.read(reinterpret_cast<char*>(row),sizeof row)) {
      for (double x:row) Require(std::isfinite(x),"fast-wave snapshot contains nonfinite data");
      for (int d=0;d<3;++d) Require(row[d]>=Periodic::xminOriginal[d] &&
          row[d]<Periodic::xmaxOriginal[d],"fast-wave snapshot position is outside the physical box");
      Require((row[6]==0. || row[6]==1.) && row[7]>0.,"invalid fast-wave particle species/weight");
      int spec=static_cast<int>(row[6]);
      auto* node=PIC::Mesh::mesh->findTreeNode(row);
      Require(node && !node->IsGhostNodeFlag,"fast-wave snapshot has no physical owner");
      if (Owner(node)) {
        P::InitiateParticle(row,row+3,row+7,&spec,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
        ++local;
      }
      ++expected;
    }
    Require(stream.eof() && stream.gcount()==0,"truncated fast-wave snapshot");
  }
  MPI_Allreduce(&local,&total,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(total==expected && total>0,"fast-wave snapshot lost or duplicated markers");
}

inline void ObserveDeposit(bool afterExchange) {
  // Hash the raw binary64 words in a canonical local traversal. Shared
  // physical corners may appear on multiple leaves. Keeping every
  // occurrence makes corner-routing changes visible. Pair only runs with
  // identical MPI ownership for this bitwise comparison.
  static_assert(sizeof(double)==sizeof(std::uint64_t));
  std::uint64_t hash=14695981039346656037ULL;
  for (auto* n=PIC::Mesh::mesh->BranchBottomNodeList;n;n=n->nextBranchBottomNode) if (Owner(n))
    for (int k=0;k<=nz;++k) for (int j=0;j<=ny;++j) for (int i=0;i<=nx;++i) {
      auto* node=n->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      const auto* e=reinterpret_cast<const double*>(node->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
      for (int offset:{E::JxOffsetIndex,E::MassMatrixOffsetIndex})
        for (int c=0;c<(offset==E::JxOffsetIndex ? 3 : 243);++c) {
          std::uint64_t bits;
          std::memcpy(&bits,e+offset+c,sizeof bits);
          hash=(hash^bits)*1099511628211ULL;
        }
    }
  std::printf("FW_DEPOSIT rank=%d step=%d after=%d bits=%016llx\n",
      PIC::ThisThread,O::step,int(afterExchange),static_cast<unsigned long long>(hash));
}

inline void SaveFields() {
  // Half-open block corners and cell centres give unique physical keys.
  // Both stored time levels are written so a seam or slot error is visible.
  std::ofstream stream(RankPath("fields",PIC::ThisThread),std::ios::binary|std::ios::app);
  for (auto* n=PIC::Mesh::mesh->BranchBottomNodeList;n;n=n->nextBranchBottomNode) if (Owner(n))
    for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
      double row[16]{double(O::step),n->xmin[0]+i,n->xmin[1]+j,n->xmin[2]+k};
      auto* corner=n->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      auto* center=n->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      std::memcpy(row+4,corner->GetAssociatedDataBufferPointer()+
                  PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset,6*sizeof(double));
      std::memcpy(row+10,center->GetAssociatedDataBufferPointer()+
                  PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,6*sizeof(double));
      stream.write(reinterpret_cast<const char*>(row),sizeof row);
    }
  stream.close();
  Require(bool(stream),"could not write fast-wave field histories");
}

}
#endif
