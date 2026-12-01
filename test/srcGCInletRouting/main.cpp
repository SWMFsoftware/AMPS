// GCV-18(c) prescribed crossings. PIC::TimeStep implements the transport,
// exchange, owner validation and deposit. This driver supplies a uniform
// initial field, deliberate endpoint-copy discrepancies and read-only records.
#include "pic.h"
#include "ecsim/boundary_diagnostics.h"
#include "ecsim/domain_bc.h"
#include "ecsim/gc_inlet.h"
#include "ecsim/gc_magnetization.h"
#include "ecsim/particle_units.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Inlet=FS::Inlet;
namespace Kin=PIC::GYROKINETIC::Inlet;
namespace Observe=FS::BoundaryDiagnostics;
namespace PB=PIC::ParticleBuffer;
namespace Track=PIC::ParticleTracker;

namespace {
using Block=Inlet::Block;
using Vec=std::array<double,3>;

constexpr int cells=8, patch=4;
constexpr double boxLength=8.0, ageInCells=2.5;
constexpr bool normalized=_PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_;
constexpr double cCode=normalized ? 1.0 : FS::Units::LightSpeedSI;
constexpr double dt=100.0/cCode; // h=1 code length, so v_parallel/c=0.025.
constexpr double parallelSpeed=ageInCells/dt;
constexpr Inlet::Key key{17,0,3};

enum class CopyFault { None, Torsion, BadElectric };

std::string scenario,scopeFault;
bool adjacentEndpoint=false;
FILE* trace=nullptr;
int electron=-1, step=0, sendRank=-1, ownerRank=-1, across=-1, other=-1;
Block* inletBlock=nullptr;
Block* endpointBlock=nullptr;
Vec face{}, endpoint{}, B0{};
double mass=0, charge=0, mu=0, representedWeight=0;
bool boundaryComplete=false;
std::map<double*,double> restore;
std::array<std::array<double,249>,8> storedResponse{};
std::uint64_t responseGeneration=0;

#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
constexpr std::uint64_t identifierLocations=64, identifierSteps=16, identifierOrdinals=32;

void ScoreRestartedMarker(const char* stage);
void RestartAcceptedMarker();
#endif

[[noreturn]] void Stop(const char* reason) {
  exit(__LINE__,__FILE__,reason);
  std::abort();
}

double Resolution(double*) {
  // AMPS refines by represented cell diagonal. The same margin as
  // GCV-19 selects exactly one metre (one NORM length unit) per cell.
  return 1.05*std::sqrt(3.0);
}
double TimeStep(int,Block*) {return dt;}

template<class Action>
void ForAllocated(Action action) {
  auto* mesh=PIC::Mesh::mesh;
  for (auto* b=mesh->ParallelNodesDistributionList[PIC::ThisThread];b;b=b->nextNodeThisThread)
    if (b->block) action(b);
  for (int r=0;r<PIC::nTotalThreads;++r) if (r!=PIC::ThisThread)
    for (auto* b=mesh->DomainBoundaryLayerNodesList[r];b;b=b->nextNodeThisThread)
      if (b->block) action(b);
}

template<class Action>
void ForParticles(Action action) {
  for (auto* b=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::ThisThread];b;b=b->nextNodeThisThread) {
    if (!b->block) continue;
    for (int cell=0;cell<patch*patch*patch;++cell)
      for (long p=b->block->FirstCellParticleTable[cell];p!=-1;p=PB::GetNext(p))
        action(PB::GetParticleDataPointer(p),b);
  }
}

char* CornerData(Block* b,int i,int j,int k) {
  auto* corner=b->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
  if (!corner) Stop("GCV-18 fixture missing routed corner");
  return corner->GetAssociatedDataBufferPointer();
}

double* Electric(Block* b,int i,int j,int k,int offset) {
  return reinterpret_cast<double*>(CornerData(b,i,j,k)+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+offset);
}

double* Magnetic(PIC::Mesh::cDataCenterNode* centre,int offset) {
  if (!centre) Stop("GCV-18 fixture missing routed magnetic centre");
  return reinterpret_cast<double*>(centre->GetAssociatedDataBufferPointer()+
      PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset);
}

void SetBoundaryElectric(int offset) {
  ForAllocated([offset](Block* block) {
    for (int k=0;k<=patch;++k) for (int j=0;j<=patch;++j) for (int i=0;i<=patch;++i) {
      const int index[3]={i,j,k};
      for (int d=0;d<3;++d) {
        const double x=block->xmin[d]+index[d];
        if (x!=0 && x!=boxLength) continue;
        std::fill_n(Electric(block,i,j,k,offset),3,0.0);
        break;
      }
    }
  });
}

void SetBoundaryCurrentElectric() {SetBoundaryElectric(FS::CurrentEOffset);}
void SetBoundaryHalfElectric() {SetBoundaryElectric(FS::OffsetE_HalfTimeStep);}

void InitialFields() {
  ForAllocated([](Block* b) {
    for (int k=0;k<=patch;++k) for (int j=0;j<=patch;++j) for (int i=0;i<=patch;++i)
      for (int offset : {FS::CurrentEOffset,FS::OffsetE_HalfTimeStep})
        std::fill_n(Electric(b,i,j,k,offset),3,0.0);
    for (int k=0;k<patch;++k) for (int j=0;j<patch;++j) for (int i=0;i<patch;++i) {
      auto* centre=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      for (int offset : {FS::CurrentBOffset,FS::PrevBOffset})
        std::copy(B0.begin(),B0.end(),Magnetic(centre,offset));
    }
  });
}

void ChangeBoundaryB0() {
  ForAllocated([](Block* b) {
    if (b->Thread!=PIC::ThisThread || b->xmin[0]!=0) return;
    auto* centre=b->block->GetCenterNode(_getCenterNodeLocalNumber(0,1,1));
    Magnetic(centre,FS::CurrentBOffset)[0]=2*B0[0];
  });
}

Block* Locate(Vec x) {return PIC::Mesh::mesh->findTreeNode(x.data());}

void SelectRoute() {
  // Any nontrivial split of the connected four inlet blocks has an
  // adjacent pair on distinct ranks. Pick the first by geometry.
  for (int axis=1;axis<3 && across<0;++axis) {
    for (int slab=0;slab<2 && across<0;++slab) {
      Vec source{0.5,0,0}, target{1.5,0,0};
      source[axis]=3.25;
      target[axis]=5.25;
      source[3-axis]=target[3-axis]=adjacentEndpoint ? std::nextafter(boxLength,0.0) : 4.0*slab+2.5;
      Block* a=Locate(source);
      Block* b=Locate(target);
      if (!a || !b) Stop("GCV-18 failed to locate inlet pair");
      if (a->Thread==b->Thread && PIC::nTotalThreads>1) continue;
      across=axis;
      other=3-axis;
      face=source;
      face[0]=0;
    }
  }
  if (across<0) Stop("GCV-18 fixture lacks a transverse rank boundary");
  if (scenario=="local") face[across]=0.75;
  if (scenario=="exit") face[across]=7.25;
  endpoint=face;
  endpoint[0]+=1.5;
  endpoint[across]+=2;
  Vec inside=face;
  inside[0]=0.5;
  inletBlock=Locate(inside);
  endpointBlock=Locate(endpoint);
  if (!inletBlock) Stop("GCV-18 fixture lacks an inlet owner");
  sendRank=inletBlock->Thread;
  ownerRank=endpointBlock ? endpointBlock->Thread : -1;
  if (scenario=="exit" && endpointBlock) Stop("GCV-18 exit event has an owner");
  if (scenario=="local" && sendRank!=ownerRank) Stop("GCV-18 local event is remote");
  if (scenario!="local" && scenario!="exit" && (ownerRank<0 || ownerRank==sendRank))
    Stop("GCV-18 remote event lacks its distinct destination");
  const double fieldMagnitude=(4.0/dt)*mass/std::abs(charge);
  B0={0.6*fieldMagnitude,0,0};
  B0[across]=0.8*fieldMagnitude;
  mu=mass*parallelSpeed*parallelSpeed/(8*fieldMagnitude);
}

CopyFault FaultFor(int rank) {
  if (rank==sendRank && scenario=="sender-out") return CopyFault::Torsion;
  if (rank==ownerRank && scenario=="owner-out") return CopyFault::Torsion;
  if (rank==sendRank && scenario=="sender-nan") return CopyFault::BadElectric;
  if (rank==ownerRank && scenario=="owner-nan") return CopyFault::BadElectric;
  return CopyFault::None;
}

void Change(double& entry,double value) {
  restore.emplace(&entry,entry);
  entry=value;
}

double Magnitude(const Vec& x) {return std::hypot(x[0],x[1],x[2]);}

void ApplyEndpointFault(CopyFault fault) {
  if (fault==CopyFault::None) return;
  if (fault==CopyFault::BadElectric) {
    int i,j,k;
    if (PIC::Mesh::mesh->FindCellIndex(endpoint.data(),i,j,k,endpointBlock,false)==-1)
      Stop("GCV-18 fixture lacks NaN endpoint cell");
    // All three coordinates are inside their cells. The lower corner
    // has positive CIC weight here, and x=1 lies outside the x=0 face.
    Change(Electric(endpointBlock,i,j,k,FS::CurrentEOffset)[0],
        std::numeric_limits<double>::quiet_NaN());
    return;
  }

  const double b=Magnitude(B0);
  const double curlSign=across==1 ? -1.0 : 1.0;
  // The signed relative torsion is (m v_parallel/q) B dot curl(B)/|B|^3.
  const double gradient=0.2*(charge/mass)*b*b*b/(parallelSpeed*curlSign*B0[across]);
  FS::Magnetization::Stencil stencil;
  FS::Magnetization::BuildStencil(endpoint.data(),endpointBlock,stencil,electron);
  for (int i=0;i<stencil.size;++i) {
    const int layer=stencil.entry[i].center[0];
    // At x=1.5h the B2 weights are (1/8,3/4,1/8) and
    // dW/dx is (-1/2,0,1/2)/h. The values (0,-G h/3,2 G h)
    // leave B unchanged and produce dB_other/dx=G.
    if (layer==1 || layer==2)
      Change(Magnetic(stencil.center[i],FS::CurrentBOffset)[other],layer==1 ? -gradient/3 : 2*gradient);
  }
}

Kin::Face RecordField(const char* where,Vec x,Block* block,CopyFault fault) {
  Kin::Face field{};
  field.outward[0]=-1;
  FS::GetGCMagneticFieldAndGradient(field.B,field.gradB,x.data(),block,FS::CurrentBOffset);
  FS::GetGCElectricField(field.E,x.data(),block,FS::CurrentEOffset);
  double epsilon=0;
  const auto status=Kin::CheckTorsion(field,charge,mass,parallelSpeed,epsilon);
  const auto expected=fault==CopyFault::Torsion ? Kin::Status::OutOfSupport :
      (fault==CopyFault::BadElectric ? Kin::Status::InvalidField : Kin::Status::Success);
  std::fprintf(trace,"F %s %s %a",where,Kin::StatusName(status.status),epsilon);
  for (double value:field.E) std::fprintf(trace," %a",value);
  for (double value:field.B) std::fprintf(trace," %a",value);
  for (const auto& row:field.gradB) for (double value:row) std::fprintf(trace," %a",value);
  std::fprintf(trace,"\n");
  if (status.status!=expected ||
      (fault!=CopyFault::BadElectric && std::abs(epsilon-(fault==CopyFault::Torsion ? 0.2 : 0.0))>1e-12))
    Stop("GCV-18 fixture did not realize its declared field-copy discrepancy");
  return field;
}

void RecordEvent(const Inlet::Event& event) {
  std::fprintf(trace,"I %llu %llu %llu %u %s %a %a %a %a %a\n",
      static_cast<unsigned long long>(event.key.element),static_cast<unsigned long long>(event.key.step),
      static_cast<unsigned long long>(event.key.ordinal),static_cast<unsigned>(event.outcome),
      Kin::StatusName(event.response.status),event.representedWeight,event.energy,event.x[0],event.x[1],event.x[2]);
}

void BeforeDeposit() {
  if (step!=0) return;
  const int rank=PIC::ThisThread;
  if (endpointBlock && (rank==sendRank || rank==ownerRank)) {
    if (!endpointBlock->block) Stop("GCV-18 fixture endpoint replica is missing");
    if (rank==sendRank && rank!=ownerRank) {
      auto* mesh=PIC::Mesh::mesh;
      bool listed=false;
      for (auto* node=mesh->DomainBoundaryLayerNodesList[ownerRank];node;node=node->nextNodeThisThread)
        if (node==endpointBlock) listed=true;
      if (!listed || !mesh->ParallelSendRecvMap[rank][ownerRank]) Stop("GCV-18 fixture lacks the positive route");
    }
    const auto fault=FaultFor(rank);
    ApplyEndpointFault(fault);
    if (scenario!="missing-route") RecordField("endpoint",endpoint,endpointBlock,fault);
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (rank==sendRank) {
    RecordField("face",face,inletBlock,CopyFault::None);
    if (scenario=="missing-route") PIC::Mesh::mesh->ParallelSendRecvMap[rank][ownerRank]=false;
    Inlet::Submit({key,{face[0],face[1],face[2]},{-1,0,0},electron,
        parallelSpeed,mu,dt,representedWeight},inletBlock);
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
}

long AfterExchange() {
  // Entered after the normal owner verdict and before the ordinary deposit.
  const auto previous=Inlet::StepTallies();
  Inlet::ResolveAfterParticleExchange();
  const auto current=Inlet::StepTallies();
  for (unsigned i=0;i<current.size();++i)
    if (previous[i].count!=current[i].count || previous[i].representedWeight!=current[i].representedWeight)
      Stop("GCV-18 owner replay issued another verdict");
  for (const auto& item:restore) *item.first=item.second;
  restore.clear();
  boundaryComplete=true;
  std::fprintf(trace,"R %d",step);
  for (const auto& tally:current)
    std::fprintf(trace," %llu %a",static_cast<unsigned long long>(tally.count),tally.representedWeight);
  std::fprintf(trace,"\n");
  return 0;
}

void RecordDeposit(Observe::Stage stage,std::uint64_t generation) {
  if (stage!=Observe::Stage::DepositComplete || !boundaryComplete || step!=0) return;
  std::fprintf(trace,"T %lu %lu %lu\n",Track::SampledTrajectoryCounter[0],
      Track::SampledTrajectoryPointCounter[0],Track::TrajectoryListTable[0].CurrentPosition);
  ForParticles([generation](const PB::byte* data,Block* b) {
    auto* raw=const_cast<PB::byte*>(data);
    if (PB::GetI(raw)!=electron) Stop("GCV-18 expected only injected GC markers");
    const auto* x=PB::GetX(raw);
    const auto base=b->block->GetLocalParticleWeight(electron);
    const auto correction=PB::GetIndividualStatWeightCorrection(raw);
    const auto* particleTrack=reinterpret_cast<const Track::cParticleData*>(data+Track::ParticleDataRecordOffset);
    std::fprintf(trace,"D %a %a %a %a %a %a %a %u %lu\n",x[0],x[1],x[2],base,correction,
        PB::GetVParallel(raw),PB::GetMagneticMoment(raw),particleTrack->Trajectory.StartingThread,
        particleTrack->nSampledTrajectoryPoints);

    // Sole marker in the patch. Capture its deposited velocity current
    // and mass response on its eight CIC rows. Subtract the separately
    // stored magnetization term at the identical time level.
    int i,j,k;
    if (PIC::Mesh::mesh->FindCellIndex(const_cast<double*>(x),i,j,k,b,false)==-1)
      Stop("GCV-18 first deposit has no cell");
    for (int z=0;z<2;++z) for (int y=0;y<2;++y) for (int xIndex=0;xIndex<2;++xIndex) {
      auto* dataCorner=CornerData(b,i+xIndex,j+y,k+z);
      const auto* solver=reinterpret_cast<double*>(dataCorner+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
      const auto* magnetization=reinterpret_cast<double*>(dataCorner+FS::Magnetization::CornerCurrentOffset);
      auto& row=storedResponse[xIndex+2*(y+2*z)];
      std::copy_n(solver+FS::JxOffsetIndex,3,row.begin());
      std::copy_n(magnetization,3,row.begin()+3);
      std::copy_n(solver+FS::MassMatrixOffsetIndex,243,row.begin()+6);
    }
    if (responseGeneration!=0 || generation==0)
      Stop("GCV-18 expected one marker in a single first-deposit generation");
    responseGeneration=generation;
  });
}

void RecordPush(std::uint64_t generation,Observe::PushKind kind,long,int species,const double* x,const double* velocity,
    const Block* node) {
  if (step!=1 || kind!=Observe::PushKind::GuidingCenter || species!=electron ||
      responseGeneration==0 || generation!=responseGeneration)
    Stop("GCV-18 injected marker reached a push without its deposit record");
  auto* block=const_cast<Block*>(node);
  int i,j,k;
  if (PIC::Mesh::mesh->FindCellIndex(const_cast<double*>(x),i,j,k,block,false)==-1)
    Stop("GCV-18 push has no first-deposit cell");
  const int cell[3]={i,j,k};
  double fraction[3];
  for (int d=0;d<3;++d) fraction[d]=(x[d]-block->xmin[d])-cell[d];
  long double maxError=0,maxReference=0,maxAbsoluteTerms=0;
  const auto q=FS::Units::ParticleChargeMass(electron).qGaussian;
  const double volume=FS::length_conv*FS::length_conv*FS::length_conv;
  const double scale=q*representedWeight*FS::length_conv/volume;
  // The complete mass block stores offsets in order (0,-1,+1) on
  // each axis, with x varying fastest. E uses code units, while the
  // solver stores the derivative dJ/dE with Gaussian E units.
  constexpr std::array<int,3> neighbor{0,-1,1};
  for (int z=0;z<2;++z) for (int y=0;y<2;++y) for (int xIndex=0;xIndex<2;++xIndex) {
    const int corner[3]={xIndex,y,z};
    double weight=1;
    for (int d=0;d<3;++d) weight*=corner[d] ? fraction[d] : 1-fraction[d];
    const auto& row=storedResponse[xIndex+2*(y+2*z)];
    std::array<long double,3> current{},expected{},error{},absoluteTerms{};
    for (int a=0;a<3;++a) {
      current[a]=static_cast<long double>(row[a])-row[a+3];
      expected[a]=static_cast<long double>(scale)*weight*velocity[a];
      absoluteTerms[a]=std::abs(row[a])+std::abs(row[a+3])+std::abs(expected[a]);
    }
    int entry=0;
    for (int dz:neighbor) for (int dy:neighbor) for (int dx:neighbor) {
      const double* coefficients=row.data()+6+9*entry++;
      if (std::all_of(coefficients,coefficients+9,[](double item) {return item==0;})) continue;
      const auto* E=Electric(block,i+xIndex+dx,j+y+dy,k+z+dz,FS::OffsetE_HalfTimeStep);
      for (int a=0;a<3;++a) for (int beta=0;beta<3;++beta) {
        const long double term=static_cast<long double>(FS::E_conv)*coefficients[3*a+beta]*E[beta];
        current[a]+=term;
        absoluteTerms[a]+=std::abs(term);
      }
    }
    for (int a=0;a<3;++a) {
      if (!std::isfinite(current[a]) || !std::isfinite(expected[a]) || !std::isfinite(absoluteTerms[a]))
        Stop("GCV-18 non-finite first-push current record");
      error[a]=current[a]-expected[a];
    }
    maxError=std::max(maxError,std::hypot(error[0],error[1],error[2]));
    maxReference=std::max(maxReference,std::hypot(expected[0],expected[1],expected[2]));
    maxAbsoluteTerms=std::max(maxAbsoluteTerms,std::hypot(absoluteTerms[0],absoluteTerms[1],absoluteTerms[2]));
    std::fprintf(trace,"J %d %La %La %La %La %La %La\n",xIndex+2*(y+2*z),
        current[0],current[1],current[2],expected[0],expected[1],expected[2]);
  }
  // An absolute-term bound identifies an unresolved comparison because
  // subtraction of J_M or cancellation in the electric response could
  // otherwise hide a reference current below the round-off scale.
  constexpr long double unitRoundoff=std::numeric_limits<double>::epsilon()/2.0L;
  if (!(maxReference>0)) Stop("GCV-18 first-push reference current vanishes");
  std::fprintf(trace,"P %a %a %a %La %La %La\n",x[0],x[1],x[2],maxError/maxReference,
      maxReference,100*unitRoundoff*maxAbsoluteTerms/maxReference);
}

#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
void ScoreRestartedMarker(const char* stage) {
  int found=0;
  ForParticles([&](PB::byte* data,Block* block) {
    ++found;
    const std::uint64_t expected=(std::uint64_t{2}<<62)+
        (key.element*identifierSteps+key.step)*identifierOrdinals+key.ordinal;
    const auto id=Inlet::Identifier(data);
    const double localBase=block->block->GetLocalParticleWeight(electron);
    const double correction=PB::GetIndividualStatWeightCorrection(data);
    if (id!=expected || localBase*correction!=representedWeight ||
        PB::GetVParallel(data)!=parallelSpeed || PB::GetMagneticMoment(data)!=mu ||
        block->Thread!=ownerRank) Stop("GCV-18 restart did not preserve the accepted marker");
    std::fprintf(trace,"W %s %llu %a %a\n",stage,static_cast<unsigned long long>(id),localBase,correction);
  });
  if (found!=(PIC::ThisThread==ownerRank ? 1 : 0)) Stop("GCV-18 restart marker population changed");
}

void RestartAcceptedMarker() {
  constexpr char file[]="gcv18-particles.restart";
  if (!Inlet::CanCheckpoint()) Stop("GCV-18 owner verdict did not finish before checkpoint");
  ScoreRestartedMarker("save");
  PIC::Restart::SaveParticleData(file);
  if (PIC::Restart::GetRestartFileParticleNumber(file)!=1) Stop("GCV-18 restart count differs from one");
  PB::DeleteAllParticles();
  PIC::Restart::ReadParticleData(file);
  ScoreRestartedMarker("restore");
  // The acceptance ledger was already consumed before this same-layout
  // particle restore. The next normal timestep still pushes the marker.
}
#endif
}

int main() {
  PIC::InitMPI();
  // ECSIM reserves the separate J_M corner slot during pre-parser init.
  FS::Magnetization::KeepMagnetizationCurrent=true;
  PIC::Init_BeforeParser();
  if (FS::Magnetization::CornerCurrentOffset<0)
    Stop("GCV-18 requires the S2 magnetization current diagnostic");
  const char* mode=std::getenv("GCV18_CASE");
  scenario=mode ? mode : "synchronized";
  if (const char* supplied=std::getenv("GCV18_SCOPE_FAULT")) scopeFault=supplied;
  if (!scopeFault.empty() && scopeFault!="fd-policy" && scopeFault!="fd-field-start" && scopeFault!="fd-field-step")
    Stop("GCV-18 unknown scope guard fixture");
  adjacentEndpoint=std::getenv("GCV18_ADJACENT_ENDPOINT")!=nullptr;
  if (adjacentEndpoint && scenario!="synchronized") Stop("GCV-18 adjacent endpoint requires the synchronized route");
  const bool restart=std::getenv("GCV18_RESTART")!=nullptr;
  if (restart && (_PIC_GC_MARKER_ID_MODE_!=_PIC_MODE_ON_ || scenario!="synchronized"))
    Stop("GCV-18 restart requires the marker-ID build and synchronized route");
  if (scenario!="synchronized" && scenario!="local" && scenario!="exit" && scenario!="missing-route" &&
      scenario!="sender-out" && scenario!="owner-out" && scenario!="sender-nan" && scenario!="owner-nan")
    Stop("GCV-18 unknown routing control");
  if (PIC::nTotalThreads!=4 && !(PIC::nTotalThreads==1 && scenario=="local"))
    Stop("GCV-18 remote controls require four MPI ranks");
  char name[48];
  std::snprintf(name,sizeof(name),"gcv18-rank-%03d.trace",PIC::ThisThread);
  trace=std::fopen(name,"w");
  if (!trace) Stop("GCV-18 could not open trace");
  std::setvbuf(trace,nullptr,_IOLBF,0);
  rnd_seed(100);

  double lower[3]={0,0,0},upper[3]={boxLength,boxLength,boxLength};
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::Mesh::mesh->init(lower,upper,Resolution);
  if (PIC::ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    if (PIC::nTotalThreads>1) PIC::Mesh::mesh->saveMeshFile("gcv18.msh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("gcv18.msh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  int localBlocks=0;
  ForAllocated([&](Block* block) {
    for (int d=0;d<3;++d) if (block->xmax[d]-block->xmin[d]!=patch)
      Stop("GCV-18 fixture requires unit-cell blocks");
    if (block->Thread==PIC::ThisThread) ++localBlocks;
  });
  int totalBlocks=0;
  MPI_Allreduce(&localBlocks,&totalBlocks,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  constexpr int blocksPerAxis=cells/patch;
  if (totalBlocks!=blocksPerAxis*blocksPerAxis*blocksPerAxis || localBlocks==0)
    Stop("GCV-18 fixture requires eight owned blocks and nonempty ranks");
  for (int species=0;species<PIC::nTotalSpecies;++species)
    if (PIC::MolecularData::GetElectricCharge(species)<0) electron=species;
  if (electron<0 || _PIC_PARTICLE_TRACKER_MODE_!=_PIC_MODE_ON_ || _BLOCK_CELLS_X_!=patch ||
      _BLOCK_CELLS_Y_!=patch || _BLOCK_CELLS_Z_!=patch) Stop("GCV-18 compiled fixture mismatch");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(electron,true);
#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
  Inlet::SetIdentifierRanges(identifierLocations,identifierSteps,identifierOrdinals);
#endif
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  FS::AllowExperimentalGuidingCenterCoupling=true;
  FS::theta=0.5;
  auto& bc=PIC::FieldSolver::Electromagnetic::DomainBC;
  bc.SetAll(PIC::Mesh::BCTypeDirichlet);
  bc.RecomputeBCType();

  const auto units=FS::Units::ParticleChargeMass(electron);
  mass=units.mCode;
  charge=units.qCode;
  SelectRoute();
  FS::SetIC=InitialFields;
  FS::Init_IC();
  // Choose omega_pe^2 dt^2=0.01 for one represented marker per cell
  // to keep the second step in a resolved, weakly driven regime.
  const double volume=FS::length_conv*FS::length_conv*FS::length_conv;
  representedWeight=0.01*units.mGaussian*volume/(4*std::acos(-1.0)*units.qGaussian*units.qGaussian*dt*dt);
  ForAllocated([](Block* block) {
    const double base=std::ldexp(representedWeight,1+block->Thread);
    for (int species=0;species<PIC::nTotalSpecies;++species) block->block->SetLocalParticleWeight(base,species);
  });
  std::fprintf(trace,"C %s %s %d %d %d %a %a %a %a %a %a",scenario.c_str(),normalized ? "NORM" : "SI",
      sendRank,ownerRank,across,dt,parallelSpeed,representedWeight,mass,charge,mu);
  for (double value:face) std::fprintf(trace," %a",value);
  for (double value:endpoint) std::fprintf(trace," %a",value);
  std::fprintf(trace,"\n");

  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  FS::LinearSolverSettings.MaxRestarts=3;
  PIC::CPLR::FLUID::EFieldTol=1e-12;
  PIC::CPLR::FLUID::EFieldIter=200;
  // B0 applies homogeneous Dirichlet E at every stage, and leaves
  // both centre B buffers unmodified by application boundary callbacks.
  FS::setE_curr_BC=SetBoundaryCurrentElectric;
  FS::setE_half_BC=SetBoundaryHalfElectric;
  FS::setParticle_BC=AfterExchange;
  if (scopeFault=="fd-policy") bc.SetFace(0,PIC::Mesh::BCTypeNeumann);
  if (scopeFault=="fd-field-start") ChangeBoundaryB0();
  Inlet::Configure(Inlet::Scope::HomogeneousFdB0,BeforeDeposit,B0.data());
  if (scopeFault=="fd-field-step") FS::setB_center_BC=ChangeBoundaryB0;
  Inlet::Observe=RecordEvent;
  Observe::ObserveField=RecordDeposit;
  Observe::ObservePush=RecordPush;
  FS::UpdateJMassMatrix();

  for (step=0;step<2;++step) {
    boundaryComplete=false;
    PIC::TimeStep();
#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
    if (step==0 && restart) RestartAcceptedMarker();
#endif
  }
  std::fprintf(trace,"END\n");
  std::fclose(trace);
  MPI_Finalize();
  return EXIT_SUCCESS;
}
