// GCV-19 Phase 2. Follow the production ECSIM deposit, solve and mover.
// The independent Python evaluator reconstructs the currents from exported
// marker states, field time levels and the production assembly records.
#include "pic.h"
#include "ecsim/boundary_diagnostics.h"
#include "ecsim/domain_bc.h"
#include "gyro/gc_implicit_response.h"
#include "../../srcInterface/LinearSystemCornerNode.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Observe=FS::BoundaryDiagnostics;
namespace PB=PIC::ParticleBuffer;
namespace Units=PIC::Units;

namespace {

using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Corner=PIC::Mesh::cDataCornerNode;
using Center=PIC::Mesh::cDataCenterNode;
using Vec=std::array<double,3>;

constexpr int nx=8;
constexpr int patchSize=4;
constexpr int particlesPerDirection=2;

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
constexpr char magneticPair[]="s2";
constexpr char magneticPairTraceSuffix[]=" s2";
#else
constexpr char magneticPair[]="l1";
// Preserve the frozen L1 trace header and its backward compatibility.
constexpr char magneticPairTraceSuffix[]="";
#endif

struct Fixture {
  double lower,upper,dt,density,vParallel,mu,solverTol;
  double theta,driveAmplitude;
  Vec magnetic,ionVelocity,electronOffset,ionOffset;
  std::string bc,model,unit;
  int steps,electron=-1,ion=-1;
  bool polarization;
};

Fixture Run{};
double h;
int step=0;
int electricCalls=0,magneticCalls=0;
FILE *trace=nullptr;
std::mutex pushLock;
std::map<const Corner*,int> cornerIds;

void Stop(const char *message) {
  exit(__LINE__,__FILE__,message);
}

std::string Env(const char *key,const char *fallback) {
  const char *value=std::getenv(key);
  return value!=nullptr ? value : fallback;
}

double Number(const std::string &value) {
  size_t end=0;
  const double result=std::stod(value,&end);
  if (end!=value.size() || !std::isfinite(result)) throw std::runtime_error("invalid number: "+value);
  return result;
}

void ReadFixture() {
  std::ifstream file(Env("GCV19_PARAMS","gcv19.params"));
  if (!file) throw std::runtime_error("missing GCV19_PARAMS");
  std::map<std::string,std::vector<std::string>> params;
  std::string line;
  while (std::getline(file,line)) {
    std::istringstream input(line.substr(0,line.find('#')));
    std::string key,item;
    if (!(input>>key)) continue;
    if (params.count(key)) throw std::runtime_error("duplicate parameter "+key);
    auto &values=params[key];
    while (input>>item) values.push_back(item);
  }
  auto scalar=[&](const char *key){return Number(params.at(key).at(0));};
  auto vector=[&](const char *key) {
    const auto &v=params.at(key);
    if (v.size()!=3) throw std::runtime_error("invalid vector "+std::string(key));
    return Vec{Number(v[0]),Number(v[1]),Number(v[2])};
  };
  Run.lower=scalar("xmin"); Run.upper=scalar("xmax");
  Run.dt=scalar("dt"); Run.density=scalar("number_density");
  Run.vParallel=scalar("v_parallel0_electron"); Run.mu=scalar("mu_electron");
  Run.solverTol=scalar("solver_tol");
  Run.magnetic=vector("B0"); Run.ionVelocity=vector("v0_ion");
  Run.electronOffset=vector("lattice_offset_electron"); Run.ionOffset=vector("lattice_offset_ion");
  Run.unit=params.at("unit_mode").at(0);
  Run.bc=Env("GCV19_FACES","FD");
  Run.model=Env("GCV19_MODEL","B0");
  Run.theta=Number(Env("GCV19_THETA","0.5"));
  const double requestedSteps=Number(Env("GCV19_STEPS","20"));
  if (requestedSteps<1 || requestedSteps>10000 || requestedSteps!=std::floor(requestedSteps)) throw std::runtime_error("invalid transition count");
  Run.steps=static_cast<int>(requestedSteps);
  Run.driveAmplitude=Number(Env("GCV19_DRIVE_AMPLITUDE","0"));
  const auto pol=Env("GCV19_POLARIZATION","on");
  Run.polarization=(pol=="on");
  if (Run.lower>=Run.upper || Run.dt<=0 || Run.density<=0 || Run.mu<0 || Run.solverTol<=0) throw std::runtime_error("invalid plasma inputs");
  if (scalar("cells_per_dim")!=nx || scalar("particles_per_cell_dim")!=particlesPerDirection) throw std::runtime_error("fixture requires the declared mesh and lattice");
  if (Run.bc!="FD" && Run.bc!="FN" && Run.bc!="FM") throw std::runtime_error("unknown face family");
  if (Run.model!="B0" && Run.model!="B1" && Run.model!="B2" && Run.model!="N1") throw std::runtime_error("unknown field model");
  if (Run.model=="B1" && Run.driveAmplitude<=0) throw std::runtime_error("B1 requires its declared positive electric drive amplitude");
  if (pol!="on" && pol!="off") throw std::runtime_error("invalid polarization choice");
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  if (Run.unit!="NORM") throw std::runtime_error("expected NORM parameters");
#else
  if (Run.unit!="SI") throw std::runtime_error("expected SI parameters");
#endif
  h=(Run.upper-Run.lower)/nx;
}

double Length(const Vec &x) {return std::hypot(x[0],std::hypot(x[1],x[2]));}
double Resolution(double *) {return 1.05*std::sqrt(3.0)*h;}
double TimeStep(int,Block *) {return Run.dt;}

double *Electric(Corner *node,int offset) {
  return reinterpret_cast<double*>(node->GetAssociatedDataBufferPointer()
      +PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+offset);
}

double *Magnetic(Center *node,int offset) {
  return reinterpret_cast<double*>(node->GetAssociatedDataBufferPointer()
      +PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset);
}

using CornerMap=std::map<int,Corner*>;
using CenterMap=std::map<int,Center*>;

template <typename Visitor>
void ForBlocks(Visitor visit) {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto *node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (node->block!=nullptr && node->Thread==PIC::ThisThread) visit(node);
  }
}

template <typename Visitor>
void ForHaloBlocks(Visitor visit) {
  auto *mesh=PIC::Mesh::mesh;
  for (int rank=0;rank<PIC::nTotalThreads;++rank) {
    if (rank==PIC::ThisThread) continue;
    for (auto *node=mesh->DomainBoundaryLayerNodesList[rank];node!=nullptr;node=node->nextNodeThisThread) {
      if (node->block!=nullptr) visit(node);
    }
  }
}

template <typename Visitor>
void ForParticles(Visitor visit) {
  ForBlocks([&](Block *node) {
    for (int cell=0;cell<patchSize*patchSize*patchSize;++cell) {
      // Only centre field storage includes ghost indices. Particle lists
      // are packed over the real cells of this block.
      for (long int ptr=node->block->FirstCellParticleTable[cell];
          ptr>=0;ptr=PB::GetNext(ptr)) visit(ptr,node);
    }
  });
}

// Corner and centre IDs come from the declared global grid. Physical corner
// endpoints are distinct in this bounded mesh, unlike a periodic grid.
int GridId(const Block *node,int i,int j,int k,int size) {
  const long x=std::lround((node->xmin[0]-Run.lower)/h)+i;
  const long y=std::lround((node->xmin[1]-Run.lower)/h)+j;
  const long z=std::lround((node->xmin[2]-Run.lower)/h)+k;
  if (x<0 || y<0 || z<0 || x>=size || y>=size || z>=size) Stop("GCV-19: a physical node is outside the declared mesh");
  return x+size*(y+size*z);
}

template <typename Visitor>
void ForCorners(Visitor visit,bool includeHalo=false) {
  auto visitBlock=[&](Block *node){
    for (int k=0;k<=patchSize;++k) for (int j=0;j<=patchSize;++j) for (int i=0;i<=patchSize;++i) {
      auto *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      if (corner==nullptr) Stop("GCV-19: missing physical corner");
      visit(GridId(node,i,j,k,nx+1),corner);
    }
  };
  ForBlocks(visitBlock);
  if (includeHalo) ForHaloBlocks(visitBlock);
}

template <typename Visitor>
void ForCenters(Visitor visit,bool includeHalo=false) {
  auto visitBlock=[&](Block *node){
    for (int k=0;k<patchSize;++k) for (int j=0;j<patchSize;++j) for (int i=0;i<patchSize;++i) {
      auto *center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      if (center==nullptr) Stop("GCV-19: missing physical centre");
      visit(GridId(node,i,j,k,nx),center);
    }
  };
  ForBlocks(visitBlock);
  if (includeHalo) ForHaloBlocks(visitBlock);
}

void InitialFields() {
  ForCorners([](int,Corner *node) {
    for (int offset : {FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
      auto *E=Electric(node,offset);
      E[0]=0; E[1]=0; E[2]=0;
    }
  },true);
  ForCenters([](int id,Center *node) {
    Vec B=Run.magnetic;
    if (Run.model=="N1") {
      // Use the declared divergence-free spatial fixture, B = |B0| (ez
      // + 0.1 (y/Ly)^2 ex). C1/C2 supply its amplitude in code units.
      const double y=(id/nx%nx+0.5)/nx;
      const double amplitude=Length(Run.magnetic);
      B={0.1*amplitude*y*y,0.0,amplitude};
    }
    for (int offset : {FS::CurrentBOffset,FS::PrevBOffset}) {
      auto *p=Magnetic(node,offset);
      p[0]=B[0]; p[1]=B[1]; p[2]=B[2];
    }
  },true);
}

void SetBoundaryE(int offset,double timeInSteps) {
  const double applied=Run.model=="B1" ? Run.driveAmplitude*std::sin(0.1*timeInSteps) : 0.0;
  ForCorners([&](int id,Corner *node) {
    const int n=nx+1,x=id%n,y=id/n%n,z=id/(n*n);
    const bool xFace=(x==0 || x==nx);
    const bool physical=xFace || y==0 || y==nx || z==0 || z==nx;
    if (!physical) return;
    if (Run.bc=="FN" && Run.model!="B1") return;
    // B1 deliberately writes the x-face field even where the assembled
    // solve uses Neumann rows. S1 measures that split end to end.
    if ((Run.bc=="FM" || Run.bc=="FN") && !xFace) return;
    auto *E=Electric(node,offset);
    E[0]=0; E[1]=xFace ? applied : 0.0; E[2]=0;
  },std::getenv("AMPS_GCV19_OWNED_E_CALLBACKS")==nullptr);
}

void BoundaryCurrentE() {
  // ECSIM calls at t^n and t^{n+1}, in that order.
  SetBoundaryE(FS::CurrentEOffset,step+electricCalls++);
}

void BoundaryHalfE() { SetBoundaryE(FS::OffsetE_HalfTimeStep,step+Run.theta); }

// These fixtures prescribe the magnetic boundary on centres. Register the
// idempotent corner callback too so every D23-c call site is exercised.
void BoundaryCornerB() {}

void BoundaryCenterB() {
  if (Run.model!="B2" || magneticCalls++!=0) return;
  const double delta=(step%2==0 ? 0.001 : -0.001)*Length(Run.magnetic);
  ForCenters([&](int id,Center *node) {
    if (id%nx!=0 && id%nx!=nx-1) return;
    Magnetic(node,FS::CurrentBOffset)[1]=Run.magnetic[1]+delta;
  },true);
}

void CodeChargeMass(int species,double &charge,double &mass) {
  charge=PIC::MolecularData::GetElectricCharge(species);
  mass=PIC::MolecularData::GetMass(species);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  charge=picunits::si2no_q(charge,Units::Factors);
  mass=picunits::si2no_m(mass,Units::Factors);
#endif
}

int PrepareParticles() {
  int markerCount=0;
  const auto absB=Length(Run.magnetic);
  double electronCharge,electronMass;
  CodeChargeMass(Run.electron,electronCharge,electronMass);
  ForBlocks([&](Block *node) {
    for (int k=0;k<patchSize;++k) for (int j=0;j<patchSize;++j) for (int i=0;i<patchSize;++i) {
      for (int species : {Run.electron,Run.ion}) {
        const bool gc=(species==Run.electron);
        const Vec &offset=gc ? Run.electronOffset : Run.ionOffset;
        for (int sz=0;sz<particlesPerDirection;++sz) for (int sy=0;sy<particlesPerDirection;++sy) for (int sx=0;sx<particlesPerDirection;++sx) {
          double x[3]={node->xmin[0]+h*(i+(sx+offset[0])/particlesPerDirection),
              node->xmin[1]+h*(j+(sy+offset[1])/particlesPerDirection),
              node->xmin[2]+h*(k+(sz+offset[2])/particlesPerDirection)};
          double v[3];
          for (int d=0;d<3;++d) v[d]=gc ? Run.vParallel*Run.magnetic[d]/absB : Run.ionVelocity[d];
          auto ptr=PB::InitiateParticle(x,v,nullptr,&species,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
          if (gc) {
            auto *p=PB::GetParticleDataPointer(ptr);
            PB::SetVParallel(Run.vParallel,p);
            PB::SetVNormal(std::sqrt(2*Run.mu*absB/electronMass),p);
            PB::SetMagneticMoment(Run.mu,p);
          }
          ++markerCount;
        }
      }
    }
  });
  return markerCount;
}

double Weight(int species,long int ptr,const Block *node) {
  return node->block->GetLocalParticleWeight(species)*PB::GetIndividualStatWeightCorrection(ptr);
}

void WriteFields(std::uint64_t generation,Observe::Stage stage) {
  const int stageId=static_cast<int>(stage);
  CornerMap corners;
  CenterMap centers;
  ForCorners([&](int id,Corner *node){corners.emplace(id,node);});
  ForCenters([&](int id,Center *node){centers.emplace(id,node);});
  for (const auto &entry : corners) {
    auto *node=entry.second;
    const int offset=(stage==Observe::Stage::DepositSnapshot) ? FS::OffsetE_DepositSnapshot : FS::CurrentEOffset;
    const auto *e=Electric(node,offset);
    const auto *half=Electric(node,FS::OffsetE_HalfTimeStep);
#if _PIC_FIELD_SOLVER_B_MODE_ == _PIC_FIELD_SOLVER_B_CORNER_BASED_
    const auto *Bc=Electric(node,FS::OffsetB_corner+FS::CurrentBOffset);
#else
    // The trace keeps three placeholder columns for the archived format.
    // The W record marks this field unavailable and the scorer checks that
    // these columns cannot contain the current or half-step electric field.
    const double Bc[3]={0.0,0.0,0.0};
#endif
    std::fprintf(trace,"E %llu %d %d %a %a %a %a %a %a %a %a %a\n",
        static_cast<unsigned long long>(generation),stageId,entry.first,e[0],e[1],e[2],half[0],half[1],half[2],Bc[0],Bc[1],Bc[2]);
    if (stage==Observe::Stage::AfterAssembly) {
      const auto *base=Electric(node,0);
      std::fprintf(trace,"D %llu %d %a %a %a",static_cast<unsigned long long>(generation),entry.first,
          base[FS::JxOffsetIndex],base[FS::JyOffsetIndex],base[FS::JzOffsetIndex]);
      for (int index=0;index<243;++index) std::fprintf(trace," %a",base[FS::MassMatrixOffsetIndex+index]);
      std::fputc('\n',trace);
    }
  }
  for (const auto &entry : centers) {
    const auto *b=Magnetic(entry.second,FS::CurrentBOffset);
    const auto *p=Magnetic(entry.second,FS::PrevBOffset);
    std::fprintf(trace,"B %llu %d %d %a %a %a %a %a %a\n",static_cast<unsigned long long>(generation),stageId,
        entry.first,b[0],b[1],b[2],p[0],p[1],p[2]);
  }
}

using SolverType=std::remove_pointer<decltype(FS::Solver)>::type;

void WriteAssembly(std::uint64_t generation) {
  const auto g=static_cast<unsigned long long>(generation);
  for (int index=0;index<FS::Solver->MatrixRowTableLength;++index) {
    const auto *row=FS::Solver->MatrixRowTable[index];
    const int cid=cornerIds.at(row->CornerNode);
    const bool ampere=!row->support_corner_vector.empty() || !row->support_center_vector.empty()
        || row->RhsSupportLength_CornerNodes!=0 || row->RhsSupportLength_CenterNodes!=0;
    std::fprintf(trace,"R %llu %d %d %d %a\n",g,cid,row->iVar,ampere,row->Rhs);
    for (const auto &entry : row->support_corner_vector) {
      using Quantity=SolverType::cRhsSupportTable::Quantity;
      if (entry.quantity!=Quantity::J && entry.quantity!=Quantity::MassMatrix) continue;
      if (entry.corner==nullptr) Stop("GCV-19: RHS current support has no corner");
      const int nid=cornerIds.at(entry.corner);
      const int mi=entry.quantity==Quantity::MassMatrix ? entry.aux_index : -1;
      std::fprintf(trace,"Q %llu %d %d %d %u %d %a %a\n",g,cid,row->iVar,nid,
          entry.component,mi,entry.coeff,FS::SampleRhsScalar(entry));
    }
    for (int e=0;e<row->nNonZeroElements;++e) {
      const auto &element=row->Elements[e];
      const auto &assembled=row->ElementDataTable[e];
      const auto *coefficient=static_cast<const double*>(element.MatrixElementSupportTable[0]);
      if (coefficient==nullptr) continue;
      const int col=cornerIds.at(element.CornerNode);
      std::fprintf(trace,"M %llu %d %d %d %d %a %a %a\n",g,cid,row->iVar,col,assembled.iVar,
          *coefficient,element.MatrixElementParameterTable[0],assembled.MatrixElementValue);
    }
  }
}

void FieldEvent(Observe::Stage stage,std::uint64_t generation) {
  using Observe::Stage;
  std::fprintf(trace,"T %llu %d %d\n",static_cast<unsigned long long>(generation),static_cast<int>(stage),step);
  if (stage==Stage::DepositBegin) {
    cornerIds.clear();
    // The assembled local equations can reference corners held in a remote
    // block's halo copy. Match every native pointer to its physical grid ID.
    ForCorners([](int id,Corner *node) {
      const auto entry=cornerIds.emplace(node,id);
      if (entry.first->second!=id) Stop("GCV-19: corner pointer maps to two physical nodes");
    },true);
    ForParticles([&](long int ptr,Block *node) {
      const int spec=PB::GetI(ptr);
      double x[3],v[3];
      PB::GetX(x,ptr); PB::GetV(v,ptr);
      auto *data=PB::GetParticleDataPointer(ptr);
      const bool gc=spec==Run.electron;
      std::fprintf(trace,"P %llu %ld %d %a %a %a %a %a %a %a %a %a\n",static_cast<unsigned long long>(generation),
          ptr,spec,x[0],x[1],x[2],v[0],v[1],v[2],Weight(spec,ptr,node),
          gc ? PB::GetVParallel(data) : 0.0,gc ? PB::GetMagneticMoment(data) : 0.0);
    });
  }
  WriteFields(generation,stage);
  if (std::getenv("AMPS_GCV19_OWNED_E_CALLBACKS") &&
      (stage==Stage::AfterStartE || stage==Stage::AfterSolveHalfE ||
       stage==Stage::AfterAdvanceHalfE || stage==Stage::AfterNewE)) {
    const bool half=stage==Stage::AfterSolveHalfE || stage==Stage::AfterAdvanceHalfE;
    const int offset=half ? FS::OffsetE_HalfTimeStep : FS::CurrentEOffset;
    // Keep the raw per-block views, including physical upper corners on
    // ghosts. A normal GCV-19 E row deduplicates the selected corner view
    // and cannot detect a stale separate replica of that same coordinate.
    const auto writeUpperFace=[&](Block* leaf) {
      if (leaf->xmax[0]!=PIC::Mesh::mesh->rootTree->xmax[0]) return;
      const int origin=GridId(leaf,0,0,0,nx+1);
      for (int k=0;k<=patchSize;++k) for (int j=0;j<=patchSize;++j) {
        auto* corner=leaf->block->GetCornerNode(_getCornerNodeLocalNumber(patchSize,j,k));
        if (!corner) Stop("GCV-19: missing allocated upper-face corner");
        const auto* E=Electric(corner,offset);
        std::fprintf(trace,"U %llu %d %d %d %d %d %a %a %a\n",
            static_cast<unsigned long long>(generation),static_cast<int>(stage),step,origin,leaf->Thread,
            GridId(leaf,patchSize,j,k,nx+1),E[0],E[1],E[2]);
      }
    };
    ForBlocks(writeUpperFace);
    ForHaloBlocks(writeUpperFace);
  }
  if (stage==Stage::AfterAssembly) WriteAssembly(generation);
  if (stage==Stage::AfterSolve) {
    const auto &residual=FS::Solver->ControlResidual;
    if (residual.size()!=static_cast<size_t>(FS::Solver->MatrixRowTableLength)) Stop("GCV-19: missing solver residual vector");
    for (int i=0;i<FS::Solver->MatrixRowTableLength;++i) {
      const auto *row=FS::Solver->MatrixRowTable[i];
      std::fprintf(trace,"L %llu %d %d %a\n",static_cast<unsigned long long>(generation),cornerIds.at(row->CornerNode),row->iVar,residual[i]);
    }
  }
  if (stage==Stage::AfterNewE) {
    const auto &changes=Observe::GetBoundaryCallbackReport().changes;
    for (unsigned i=0;i<changes.size();++i) {
      const auto &change=changes[i];
      std::fprintf(trace,"W %llu %u %d %d %a %a %a %d\n",static_cast<unsigned long long>(generation),i,
          change.called,change.finite,change.maxChange,change.maxField,change.RelativeChange(),
          change.storageAvailable);
    }
  }
}

void ParticleEvent(std::uint64_t generation,Observe::PushKind kind,long int ptr,int species,const double *x,
    const double *vBar,const Block *block) {
  std::lock_guard<std::mutex> lock(pushLock);
  std::fprintf(trace,"V %llu %ld %d %d %a %a %a %a %a %a %a\n",
      static_cast<unsigned long long>(generation),ptr,species,static_cast<int>(kind),x[0],x[1],x[2],
      vBar[0],vBar[1],vBar[2],Weight(species,ptr,block));
}

} // namespace

#ifdef AMPS_GC_RESTART_LAYOUT_PROBE
#include "restart_layout_probe.h"
#endif
#ifdef AMPS_GC_INLET_SURFACE_PROBE
#include "inlet_surface_probe.h"
#endif

int main() {
  PIC::InitMPI();
#ifdef AMPS_GC_RESTART_LAYOUT_PROBE
  GCRestartLayoutProbe::ReserveSameSizeField(true);
#endif
  PIC::Init_BeforeParser();
#ifdef AMPS_GC_RESTART_LAYOUT_PROBE
  GCRestartLayoutProbe::ReserveSameSizeField(false);
#endif
  if (Env("GCV19_MAGNETIC_PAIR","l1")!=magneticPair)
    Stop("GCV-19: requested magnetic pair does not match the compiled driver");
  try {ReadFixture();}
  catch (const std::exception &error) {Stop(error.what());}

  rnd_seed(100);
  if (_BLOCK_CELLS_X_!=patchSize || _BLOCK_CELLS_Y_!=patchSize || _BLOCK_CELLS_Z_!=patchSize) Stop("GCV-19: wrong compiled block dimensions");
  if (PIC::nTotalThreads!=1 && PIC::nTotalThreads!=4) Stop("GCV-19: expected one or four ranks");
#ifdef AMPS_GC_INLET_SURFACE_PROBE
  GCInletSurfaceProbe::Prepare();
#endif
  double lower[3]={Run.lower,Run.lower,Run.lower},upper[3]={Run.upper,Run.upper,Run.upper};
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::Mesh::mesh->init(lower,upper,Resolution);
  if (PIC::ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    if (PIC::nTotalThreads>1) PIC::Mesh::mesh->saveMeshFile("gcv19.msh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("gcv19.msh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  const int localBlocks=PIC::DomainBlockDecomposition::nLocalBlocks;
  int blocks=0;
  MPI_Allreduce(&localBlocks,&blocks,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (blocks!=8 || localBlocks==0) Stop("GCV-19: expected eight physical blocks across nonempty ranks");
  ForBlocks([](Block *node){
    for (int d=0;d<3;++d) if (std::fabs((node->xmax[d]-node->xmin[d])/patchSize/h-1)>1e-12) Stop("GCV-19: incorrect cell size");
  });

  if (PIC::nTotalSpecies!=2) Stop("GCV-19: expected an electron and a proton");
  for (int species=0;species<2;++species) {
    const double q=PIC::MolecularData::GetElectricCharge(species);
    if (q<0) Run.electron=species;
    if (q>0) Run.ion=species;
  }
  if (Run.electron<0 || Run.ion<0) Stop("GCV-19: species signs disagree with the fixture");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(Run.electron,true);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(Run.ion,false);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=Run.polarization;
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  for (int species=0;species<2;++species) {
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(species,Run.density*h*h*h/8.0);
  }
  FS::AllowExperimentalGuidingCenterCoupling=true;
  FS::theta=Run.theta;
  auto &domain=PIC::FieldSolver::Electromagnetic::DomainBC;
  domain.SetAll(Run.bc=="FD" ? PIC::Mesh::BCTypeDirichlet : PIC::Mesh::BCTypeNeumann);
  if (Run.bc=="FM") {
    domain.SetFace(0,PIC::Mesh::BCTypeDirichlet);
    domain.SetFace(1,PIC::Mesh::BCTypeDirichlet);
  }
  domain.RecomputeBCType();
  FS::SetIC=InitialFields;
  FS::Init_IC();
  FS::setE_curr_BC=BoundaryCurrentE;
  FS::setE_half_BC=BoundaryHalfE;
  FS::setB_center_BC=BoundaryCenterB;
  FS::setB_corner_BC=BoundaryCornerB;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  FS::LinearSolverSettings.MaxRestarts=3;
  PIC::CPLR::FLUID::EFieldTol=Run.solverTol;
  PIC::CPLR::FLUID::EFieldIter=200;

#ifdef AMPS_GC_RESTART_LAYOUT_PROBE
  if (GCRestartLayoutProbe::RunProbe()) {
    MPI_Finalize();
    return EXIT_SUCCESS;
  }
#endif
#ifdef AMPS_GC_INLET_SURFACE_PROBE
  if (GCInletSurfaceProbe::RunProbe()) {
    MPI_Finalize();
    return EXIT_SUCCESS;
  }
#endif

  const int localMarkers=PrepareParticles();
  int markers=0;
  MPI_Allreduce(&localMarkers,&markers,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (markers!=2*nx*nx*nx*8) Stop("GCV-19: incorrect initial marker count");
  char traceName[64]="gcv19.trace";
  if (PIC::nTotalThreads>1) std::snprintf(traceName,sizeof(traceName),"gcv19-rank-%03d.trace",PIC::ThisThread);
  trace=std::fopen(traceName,"w");
  if (trace==nullptr) Stop("GCV-19: cannot open trace");
  std::fprintf(trace,"A %d %d 1\n",PIC::ThisThread,PIC::nTotalThreads);
  std::fprintf(trace,"H %d %d %d %d %d %a %a %a %a %a %a %a %a %a %s %s %s %d%s\n",
      nx,Run.electron,Run.ion,Run.steps,markers,Run.lower,h,Run.dt,Run.theta,FS::E_conv,FS::length_conv,
      FS::charge_conv,FS::LightSpeed,Run.driveAmplitude,Run.unit.c_str(),Run.bc.c_str(),Run.model.c_str(),Run.polarization,
      magneticPairTraceSuffix);
  for (int species=0;species<2;++species) {
    double q,m;
    CodeChargeMass(species,q,m);
    double chargeGaussian=PIC::MolecularData::GetElectricCharge(species)*FS::charge_conv;
    if (Run.unit=="NORM") chargeGaussian=q;
    std::fprintf(trace,"C %d %a %a %a\n",species,q,m,chargeGaussian);
  }
  Observe::ObserveField=FieldEvent;
  Observe::ObservePush=ParticleEvent;
  FS::UpdateJMassMatrix();

  for (step=0;step<Run.steps;++step) {
    electricCalls=0;
    magneticCalls=0;
    PIC::TimeStep();
    if (electricCalls!=2) Stop("GCV-19: lost an electric boundary callback");
  }

  Observe::ObservePush=nullptr;
  Observe::ObserveField=nullptr;
  std::fprintf(trace,"END %d\n",Run.steps);
  if (std::fclose(trace)!=0) Stop("GCV-19: could not complete the trace");
  MPI_Finalize();
  return EXIT_SUCCESS;
}
