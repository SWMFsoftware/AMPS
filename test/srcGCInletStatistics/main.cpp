// GCV-18(a)/(a-prime) linked static sampled development fixture.
// Geometry and the upstream reservoir are declared by the independent
// planner. This adapter invokes AMPS's host mover, inlet, owner, and
// deposit in ECSIM order with the same time-independent E and B buffers.
#include "pic.h"
#include "ecsim/boundary_diagnostics.h"
#include "ecsim/domain_bc.h"
#include "ecsim/gc_inlet.h"
#include "ecsim/particle_units.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <string>

namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Inlet=FS::Inlet;
namespace Kin=PIC::GYROKINETIC::Inlet;
namespace Diagnostics=FS::BoundaryDiagnostics;
namespace PB=PIC::ParticleBuffer;
// File-scope diagnostic from pic_field_solver_ecsim.cpp, valid on rank zero.
extern double TotalParticleEnergy;

namespace {
using Block=Inlet::Block;
using Vec=std::array<double,3>;
using Id=std::uint64_t;
using Key=Inlet::Key;
constexpr int CellsX=16, CellsY=8, CellsZ=8;
constexpr int PatchX=8, PatchY=4, PatchZ=4;
constexpr Id Ordinals=1u<<20;
constexpr Vec outward{-1,0,0};
constexpr double eps=std::numeric_limits<double>::epsilon();

struct Parameters {
  std::string scenario;
  double h=0,dt=0,m=0,q=0,B0=0,Bx=0,Bz0=0,derivative=0,Ey=0,
      density=0,Tpar=0,Tperp=0,weight=0,vmax=0,muMax=0,midplane=0;
  Vec bulk{};
  int nSteps=0;
  Id seed=0;
} cfg;

struct State { Vec x; double v,mu; };
FILE* trace=nullptr;
std::string guardCase;
int electron=-1,step=-1;
Vec box{}, boxMin{};
std::mt19937_64 generator;
std::map<Id,State> beforePush;
std::set<Id> exitsThisStep,firstDeposits,planeRecords;
const Inlet::Crossing* submitting=nullptr;
unsigned crossingRecords=0,verdictRecords=0;
double spatialEnvelope=0;
std::mutex traceMutex;

[[noreturn]] void Stop(const char* reason) {
  exit(__LINE__,__FILE__,reason);
  std::abort();
}

void Check(bool pass,const char* reason) {if (!pass) Stop(reason);}

void ReadInput(const char* file) {
  std::ifstream in(file);
  std::string schema;
  in >> schema >> cfg.scenario >> cfg.h >> cfg.dt >> cfg.m >> cfg.q >> cfg.B0 >> cfg.Bx >> cfg.Bz0
      >> cfg.derivative >> cfg.Ey >> cfg.density >> cfg.bulk[0] >> cfg.bulk[1] >> cfg.bulk[2]
      >> cfg.Tpar >> cfg.Tperp >> cfg.weight >> cfg.vmax >> cfg.muMax >> cfg.midplane >> cfg.nSteps >> cfg.seed;
  Check(in && schema=="gcv18-static-runtime-v1", "GCV-18 static: missing runtime input");
  std::string extra;
  Check(!(in >> extra), "GCV-18 static: unexpected runtime input field");
  for (double x : {cfg.h,cfg.dt,cfg.m,-cfg.q,cfg.B0,cfg.Bx,cfg.Bz0,cfg.Ey,cfg.density,
      cfg.Tpar,cfg.Tperp,cfg.weight,cfg.vmax,cfg.muMax,cfg.midplane})
    Check(std::isfinite(x) && x>0,"GCV-18 static: invalid positive input");
  for (double x : cfg.bulk) Check(std::isfinite(x),"GCV-18 static: non-finite bulk velocity");
  Check(std::isfinite(cfg.derivative) && cfg.nSteps>0 && cfg.midplane<CellsX*cfg.h &&
      ((cfg.scenario=="a" && cfg.derivative==0) || (cfg.scenario=="a-prime" && cfg.derivative>0)),
      "GCV-18 static: invalid box or field");
  box={CellsX*cfg.h,CellsY*cfg.h,CellsZ*cfg.h};
}

void CheckD3AndEnvelope() {
  // The positive S2 weights and D25 folding of boundary neighbours
  // preserve |B_h| >= B0 and 0 <= d_y B_{h,z} <= g for this linear row.
  // B* is parallel to b in the static fixture, so with the D32 cutoff
  // |V_x| <= v_max + (|E_y| + mu_max g/|q|)/[(1-eps_tau,max) B0].
  // A normalized upstream probability (even truncated without
  // renormalization) has mass at most one, which gives the rate bound.
  Check(std::abs(std::hypot(cfg.Bx,cfg.Bz0)-cfg.B0)<=16*eps*cfg.B0,
      "GCV-18 static: inconsistent field scale");
  const auto maxRho=std::sqrt(2*cfg.m*cfg.muMax/cfg.B0)/std::abs(cfg.q);
  Check(maxRho/cfg.h<=0.4 && maxRho*cfg.derivative/cfg.B0<=0.1 && cfg.Ey/cfg.B0<1,
      "GCV-18 static: candidate does not meet declared D3 bounds");
  const long double speed=cfg.vmax+(static_cast<long double>(cfg.Ey)+
      static_cast<long double>(cfg.muMax)*cfg.derivative/std::abs(cfg.q))/
      ((1.0L-Kin::MaxTorsionDefect)*cfg.B0);
  spatialEnvelope=std::nextafter(static_cast<double>(speed*cfg.density*(1+512*eps)),
      std::numeric_limits<double>::infinity());
  Check(std::isfinite(spatialEnvelope) && spatialEnvelope>0,"GCV-18 static: invalid flux envelope");
}

// 52-bit uniform bins with midpoint representatives. The callback returns
// an independently advanced on (0,1), including in production Kin::Sample.
double Uniform(void*) {
  return (static_cast<double>(generator()>>12)+0.5)*0x1.0p-52;
}

double DrawCoordinate(int cell) {
  const double lo=cfg.h*cell,hi=cfg.h*(cell+1);
  return std::min(lo+(hi-lo)*Uniform(nullptr),std::nextafter(hi,lo));
}

double Resolution(double*) {return 1.05*std::sqrt(3.0)*cfg.h;}
double StepLength(int,Block*) {return cfg.dt;}
Id Identifier(const Key& key) {return Inlet::MakeIdentifier(Inlet::Origin::Inlet,key.element,key.step,key.ordinal);}

Block* Locate(Vec x) {
  auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
  Check(b && b->block && b->Thread==PIC::ThisThread,"GCV-18 static: missing owned block");
  return b;
}

template <class Action> void ForBlocks(Action action) {
  for (auto* b=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::ThisThread];b;b=b->nextNodeThisThread)
    if (b->block) action(b);
}

template <class Action> void ForParticles(Action action) {
  ForBlocks([&](Block* b) {
    for (int cell=0;cell<PatchX*PatchY*PatchZ;++cell)
      for (long p=b->block->FirstCellParticleTable[cell];p!=-1;p=PB::GetNext(p))
        action(PB::GetParticleDataPointer(p),b);
  });
}

double* Magnetic(Block* block,int i,int j,int k,int offset) {
  auto* centre=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
  Check(centre!=nullptr,"GCV-18 static: missing physical magnetic centre");
  return reinterpret_cast<double*>(centre->GetAssociatedDataBufferPointer()+
      PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset);
}

void SetFields() {
  ForBlocks([](Block* b) {
    for (int k=0;k<=PatchZ;++k) for (int j=0;j<=PatchY;++j) for (int i=0;i<=PatchX;++i) {
      auto* corner=b->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      Check(corner!=nullptr,"GCV-18 static: missing physical electric corner");
      auto* storage=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      for (int offset : {FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
        auto* E=reinterpret_cast<double*>(storage+offset);
        E[0]=E[2]=0;
        E[1]=cfg.Ey;
      }
    }
    for (int k=0;k<PatchZ;++k) for (int j=0;j<PatchY;++j) for (int i=0;i<PatchX;++i) {
      const double y=b->xmin[1]+(j+0.5)*cfg.h;
      for (int offset : {FS::CurrentBOffset,FS::PrevBOffset}) {
        auto* B=Magnetic(b,i,j,k,offset);
        B[0]=cfg.Bx;
        B[1]=0;
        B[2]=cfg.Bz0+cfg.derivative*y;
      }
    }
  });
}

void GatherWitness() {
  for (int j=0;j<CellsY;++j) {
    Vec x{0.5*cfg.h,(j+0.5)*cfg.h,0.5*cfg.h};
    auto* b=Locate(x);
    int i,kLocal,jLocal;
    Check(PIC::Mesh::mesh->FindCellIndex(x.data(),i,jLocal,kLocal,b,false)!=-1,
        "GCV-18 static: unavailable centre row");
    const auto* B=Magnetic(b,i,jLocal,kLocal,FS::CurrentBOffset);
    std::fprintf(trace,"B %d %a %a %a\n",j,B[0],B[1],B[2]);
  }
  for (double y : {0.0,0.25,0.5,0.75,1.0,4.0,7.0,7.25,7.5,7.75,8.0}) {
    Vec x{0,cfg.h*y,0.5*cfg.h},inside=x;
    inside[0]=0.5*cfg.h;
    // Use a point inside the physical face's last owning block for the
    // search. The actual gather is evaluated at the exact wall.
    inside[1]=std::min(inside[1],std::nextafter(box[1],0.0));
    auto* b=Locate(inside);
    const auto field=Inlet::GatherFace(x.data(),outward.data(),b);
    std::fprintf(trace,"G %a %a %a %a %a %a %a %a %a\n",x[1],field.B[2],field.gradB[1][2],
        field.B[0],field.B[1],field.E[0],field.E[1],field.E[2],field.gradB[0][2]);
  }
}

void Plane(Id id,const Vec& x0,const Vec& x1,double time0,double interval) {
  // x1 is the real committed endpoint or the actual production exit
  // chord extended to the end of its step. Crop at the physical box.
  if (!(x0[0]<cfg.midplane && cfg.midplane<=x1[0])) return;
  const double fraction=(cfg.midplane-x0[0])/(x1[0]-x0[0]);
  for (int d : {1,2}) {
    const double hit=x0[d]+fraction*(x1[d]-x0[d]);
    if (!(0<=hit && hit<box[d])) return;
  }
  Check(planeRecords.insert(id).second,"GCV-18 static: duplicate plane crossing");
  std::fprintf(trace,"P %llu %a\n",static_cast<unsigned long long>(id),time0+fraction*interval);
}

int RecordExit(long slot,double* xFace,double* velocity,int face,Block*) {
  const auto id=Inlet::Identifier(PB::GetParticleDataPointer(slot));
  std::lock_guard<std::mutex> lock(traceMutex);
  const auto item=beforePush.find(id);
  Check(item!=beforePush.end() && exitsThisStep.insert(id).second,"GCV-18 static: unexpected mover exit");
  const auto& x0=item->second.x;
  Vec x1{};
  for (int d=0;d<3;++d) x1[d]=x0[d]+cfg.dt*velocity[d];
  Plane(id,x0,x1,step*cfg.dt,cfg.dt);
  std::fprintf(trace,"L %llu %d %d %a %a %a %a %a %a\n",static_cast<unsigned long long>(id),step,face,
      xFace[0],xFace[1],xFace[2],velocity[0],velocity[1],velocity[2]);
  // This is the deleting boundary of the declared characteristic.
  return _PARTICLE_DELETED_ON_THE_FACE_;
}

void RecordInlet(const Inlet::Event& event) {
  Check(submitting && event.key.element==submitting->key.element && event.key.step==submitting->key.step &&
      event.key.ordinal==submitting->key.ordinal && event.species==electron && event.representedWeight==cfg.weight,
      "GCV-18 static: event identity or represented weight changed");
  const auto id=Identifier(event.key);
  if (event.outcome==Inlet::Outcome::Crossing) {
    ++crossingRecords;
    std::fprintf(trace,"A %llu %llu %llu %llu %a %a %a %a %a %a %a\n",static_cast<unsigned long long>(id),
        static_cast<unsigned long long>(event.key.element),static_cast<unsigned long long>(event.key.step),
        static_cast<unsigned long long>(event.key.ordinal),event.x[1],event.x[2],(step+1)*cfg.dt-submitting->age,
        submitting->vParallel,submitting->mu,event.representedWeight,event.energy);
    return;
  }
  Check(event.response && (event.outcome==Inlet::Outcome::Accepted || event.outcome==Inlet::Outcome::DomainExit),
      "GCV-18 static: unexpected sampled verdict");
  ++verdictRecords;
  const Vec start{submitting->face[0],submitting->face[1],submitting->face[2]};
  const Vec end{event.x[0],event.x[1],event.x[2]};
  Plane(id,start,end,(step+1)*cfg.dt-submitting->age,submitting->age);
  std::fprintf(trace,"V %llu %u %a %a %a %a\n",static_cast<unsigned long long>(id),
      static_cast<unsigned>(event.outcome),end[0],end[1],end[2],event.energy);
}

void InjectGuard() {
  Vec x{0,2.5,7.5};
  double age=cfg.dt,v=1/cfg.dt;
  if (guardCase=="upper-in") x[2]=std::nextafter(7.5,0.0);
  if (guardCase=="upper-out") x[2]=std::nextafter(7.5,8.0);
  if (guardCase=="upper-rounded-in") age=std::nextafter(cfg.dt,0.0);
  if (guardCase=="lower-face" || guardCase=="lower-in" || guardCase=="lower-out") x[2]=0.5;
  if (guardCase=="lower-in") x[2]=std::nextafter(0.5,1.0);
  if (guardCase=="lower-out") x[2]=std::nextafter(0.5,0.0);
  if (guardCase=="upper-tangent") x[2]=8;
  if (guardCase=="lower-tangent") x[2]=0;
  if (guardCase=="edge-out") v=16/cfg.dt;
  if (guardCase=="lookup-roundoff") {
    x[2]=std::nextafter(3.5,0.0);
    double endpoint[3]={1,2.5,std::nextafter(4.0,0.0)};
    Check(!PIC::Mesh::mesh->findTreeNode(endpoint),"GCV-18 static guard: ordinary lookup did not round beyond the physical wall");
  }
  Vec inside=x;
  inside[0]=0.5;
  inside[2]=std::min(x[2],std::nextafter(box[2],0.0));
  auto* block=Locate(inside);
  Inlet::Crossing event{{0,0,0},{x[0],x[1],x[2]},{-1,0,0},electron,v,0,age,cfg.weight};
  submitting=&event;
  crossingRecords=verdictRecords=0;
  Inlet::Submit(event,block);
  submitting=nullptr;
  Check(crossingRecords==1 && verdictRecords==1,"GCV-18 static guard: invalid crossing ledger");
}

void SetGuardFixture() {
  const std::set<std::string> cases{"upper-face","upper-in","upper-out","upper-rounded-in","lower-face","lower-in",
      "lower-out","upper-tangent","lower-tangent","edge-out","lookup-roundoff","static-start","static-level-step","static-driven-step","static-b-step"};
  Check(cases.count(guardCase)==1,"GCV-18 static guard: unknown case");
  cfg.h=1;
  cfg.dt=256;
  cfg.nSteps=1;
  cfg.B0=cfg.Bx=1;
  cfg.Bz0=cfg.derivative=0;
  cfg.midplane=8;
  // B=(1,0,0) gives V_x=v_parallel and V_z=-E_y. Both half-cell
  // tangent displacements use exact binary fractions in this fixture.
  cfg.Ey=-0.5/cfg.dt;
  if (guardCase=="lower-face" || guardCase=="lower-in" || guardCase=="lower-out") cfg.Ey=-cfg.Ey;
  if (guardCase=="upper-tangent" || guardCase=="lower-tangent") cfg.Ey=0;
  box={16,8,8};
  if (guardCase=="lookup-roundoff") {
    boxMin[2]=-4;
    box[2]=4;
  }
}

void BreakStaticLevel() {
  if (guardCase=="static-b-step") {
    auto* block=Locate({0.5,0.5,0.5});
    Magnetic(block,0,0,0,FS::PrevBOffset)[0]=0.5;
    return;
  }
  auto* block=Locate({0.5,0.5,0.5});
  auto* corner=block->block->GetCornerNode(_getCornerNodeLocalNumber(1,1,1));
  auto* e=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  reinterpret_cast<double*>(e+FS::OffsetE_HalfTimeStep)[1]=2*cfg.Ey;
  if (guardCase=="static-driven-step") reinterpret_cast<double*>(e+FS::CurrentEOffset)[1]=2*cfg.Ey;
}

void Inject() {
  if (!guardCase.empty()) {
    InjectGuard();
    return;
  }
  Kin::Reservoir reservoir{cfg.density,{cfg.bulk[0],cfg.bulk[1],cfg.bulk[2]},cfg.Tpar,cfg.Tperp,cfg.q,cfg.m,cfg.dt,FS::theta};
  const Kin::Window window{-cfg.vmax,cfg.vmax,cfg.muMax};
  // Independent Poisson processes on the face cells. A uniform point
  // is kept with Gamma_h pointwise divided by the proved envelope.
  // Consequently both the cell's mean and the spatial distribution
  // of kept points use the full nonuniform Gamma_h.
  const double mean=cfg.dt*cfg.h*cfg.h/cfg.weight*spatialEnvelope;
  std::poisson_distribution<Id> proposals(mean);
  for (int z=0;z<CellsZ;++z) for (int y=0;y<CellsY;++y) {
    const Id element=y+CellsY*z;
    const Id n=proposals(generator);
    Check(n<Ordinals,"GCV-18 static: event ordinal exceeds reserved range");
    for (Id ordinal=0;ordinal<n;++ordinal) {
      Vec x{0,DrawCoordinate(y),DrawCoordinate(z)},inside=x;
      inside[0]=0.5*cfg.h;
      auto* block=Locate(inside);
      const auto field=Inlet::GatherFace(x.data(),outward.data(),block);
      double rate=0,estimate=0;
      const auto integrated=Kin::Rate(field,reservoir,window,spatialEnvelope*1e-12,1e-10,rate,estimate);
      Check(integrated && 0<=rate && rate<=spatialEnvelope,"GCV-18 static: rate integral or bound failure");
      const double draw=Uniform(nullptr);
      const bool keep=draw*spatialEnvelope<rate;
      std::fprintf(trace,"R %d %llu %llu %a %a %a %a %a %d\n",step,static_cast<unsigned long long>(element),
          static_cast<unsigned long long>(ordinal),x[1],x[2],rate,estimate,draw,keep);
      if (!keep) continue;
      Kin::SampledMarker marker{};
      const auto sampled=Kin::Sample(field,reservoir,window,Uniform,nullptr,marker);
      Check(static_cast<bool>(sampled),"GCV-18 static: sampled crossing failed at an accepted face point");
      const auto age=cfg.dt*Uniform(nullptr);
      Inlet::Crossing event{{element,static_cast<Id>(step),ordinal},{x[0],x[1],x[2]},{-1,0,0},electron,
          marker.vParallel,marker.mu,age,cfg.weight};
      submitting=&event;
      crossingRecords=verdictRecords=0;
      Inlet::Submit(event,block);
      submitting=nullptr;
      Check(crossingRecords==1 && verdictRecords==1,"GCV-18 static: crossing/outcome ledger did not close");
    }
  }
}

void RecordDeposit(Diagnostics::Stage stage,std::uint64_t generation) {
  if (stage!=Diagnostics::Stage::DepositComplete || step<0) return;
  long double massEnergy=0;
  unsigned count=0;
  ForParticles([&](PB::byte* data,Block* block) {
    const auto id=Inlet::Identifier(data);
    auto* x=PB::GetX(data);
    double B[3],gradient[3][3],E[3];
    FS::GetGCMagneticFieldAndGradient(B,gradient,x,block,FS::CurrentBOffset);
    FS::GetGCElectricField(E,x,block,FS::CurrentEOffset);
    const double mag=std::hypot(B[0],B[1],B[2]);
    const double vE_x=(E[1]*B[2]-E[2]*B[1])/(mag*mag),vE_z=(E[0]*B[1]-E[1]*B[0])/(mag*mag);
    const double weight=block->block->GetLocalParticleWeight(electron)*PB::GetIndividualStatWeightCorrection(data);
    const double v=PB::GetVParallel(data),mu=PB::GetMagneticMoment(data);
    Check(weight==cfg.weight && PB::GetI(data)==electron,"GCV-18 static: invalid deposited species or weight");
    if (firstDeposits.insert(id).second) {
      std::fprintf(trace,"D %llu %d %llu %a\n",static_cast<unsigned long long>(id),step+1,
          static_cast<unsigned long long>(generation),weight);
    }
    std::fprintf(trace,"S %d %llu %a %a %a %a %a %a %a %a %a\n",step+1,static_cast<unsigned long long>(id),
        x[0],x[1],x[2],v,mu,mag,vE_x,vE_z,weight);
    massEnergy+=static_cast<long double>(weight)*(0.5L*cfg.m*v*v+static_cast<long double>(mu)*mag);
    ++count;
  });
  // With polarization OFF in NORM the ProcessCell sum is
  // sum_p w_p [m v_parallel^2/2 + mu |B_h|]. The shared state and
  // production deposit must give the same sum to round-off.
  const double expected=static_cast<double>(massEnergy);
  const double actual=TotalParticleEnergy;
  Check(std::isfinite(actual) && std::abs(actual-expected)<=128*eps*std::max(1u,count)*expected,
      "GCV-18 static: completed deposit energy disagrees with tagged state");
  std::fprintf(trace,"W %d %u %a %a\n",step+1,count,actual,expected);
}

void Push() {
  beforePush.clear();
  exitsThisStep.clear();
  ForParticles([](PB::byte* data,Block*) {
    const auto* x=PB::GetX(data);
    Check(beforePush.emplace(Inlet::Identifier(data),State{{x[0],x[1],x[2]},PB::GetVParallel(data),
        PB::GetMagneticMoment(data)}).second,"GCV-18 static: duplicate pre-push tag");
  });
  PIC::Mover::MoveParticles();
  unsigned kept=0;
  ForParticles([&](PB::byte* data,Block*) {
    const auto id=Inlet::Identifier(data);
    const auto old=beforePush.find(id);
    const auto* x=PB::GetX(data);
    Check(old!=beforePush.end() && !exitsThisStep.count(id) && PB::GetMagneticMoment(data)==old->second.mu,
        "GCV-18 static: unexpected post-push state");
    Plane(id,old->second.x,{x[0],x[1],x[2]},step*cfg.dt,cfg.dt);
    ++kept;
  });
  Check(kept+exitsThisStep.size()==beforePush.size(),"GCV-18 static: unrecorded mover exit");
}
}

int main(int argc,char** argv) {
  PIC::InitMPI();
  PIC::Init_BeforeParser();
  const bool geometryOnly=argc==3 && std::string(argv[1])=="--gather";
  const bool guardOnly=argc==4 && std::string(argv[1])=="--guard";
  Check(PIC::nTotalThreads==1 && (argc==2 || geometryOnly || guardOnly),"GCV-18 static: use one MPI rank and a runtime file");
  Check(_PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
      _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_==_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_ &&
      _BLOCK_CELLS_X_==PatchX && _BLOCK_CELLS_Y_==PatchY && _BLOCK_CELLS_Z_==PatchZ,
      "GCV-18 static: compiled configuration mismatch");
  for (int s=0;s<PIC::nTotalSpecies;++s) if (PIC::MolecularData::GetElectricCharge(s)<0) electron=s;
  Check(electron>=0,"GCV-18 static: missing electron species");
  const auto units=FS::Units::ParticleChargeMass(electron);
  if (argc==2 && std::string(argv[1])=="--units") {
    std::printf("GCV18_UNITS NORM %a %a\n",units.mCode,units.qCode);
    MPI_Finalize();
    return EXIT_SUCCESS;
  }
  ReadInput(argv[geometryOnly || guardOnly ? 2 : 1]);
  if (guardOnly) {
    guardCase=argv[3];
    SetGuardFixture();
  }
  Check(cfg.m==units.mCode && cfg.q==units.qCode,"GCV-18 static: run input units differ from compiled species");
  CheckD3AndEnvelope();
  trace=std::fopen("gcv18-static.trace","w");
  Check(trace!=nullptr,"GCV-18 static: could not open trace");
  std::setvbuf(trace,nullptr,_IOLBF,0);
  generator.seed(cfg.seed);
  rnd_seed(100);

  PIC::Mover::ProcessOutsideDomainParticles=RecordExit;
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::Mesh::mesh->init(boxMin.data(),box.data(),Resolution);
  PIC::Mesh::mesh->buildMesh();
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  int nblocks=0;
  ForBlocks([&](Block* b) {
    const int patch[3]={PatchX,PatchY,PatchZ};
    for (int d=0;d<3;++d)
      Check(std::abs((b->xmax[d]-b->xmin[d])/cfg.h-patch[d])<=32*eps*patch[d],"GCV-18 static: cell size differs from declared mesh");
    ++nblocks;
    for (int s=0;s<PIC::nTotalSpecies;++s) b->block->SetLocalParticleWeight(2*cfg.weight,s);
  });
  Check(nblocks==8,"GCV-18 static: wrong block count");
  Inlet::SetIdentifierRanges(CellsY*CellsZ,cfg.nSteps,Ordinals);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(electron,true);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=false;
  PIC::ParticleWeightTimeStep::LocalTimeStep=StepLength;
  PIC::ParticleWeightTimeStep::initTimeStep();
  FS::AllowExperimentalGuidingCenterCoupling=true;
  FS::theta=0.5;
  auto& bc=PIC::FieldSolver::Electromagnetic::DomainBC;
  bc.SetAll(PIC::Mesh::BCTypeDirichlet);
  bc.RecomputeBCType();
  FS::SetIC=SetFields;
  FS::Init_IC();
  Check(FS::dtTotal==cfg.dt,"GCV-18 static: global time step differs from input");
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(cfg.dt);
#endif
  if (guardCase=="static-start") BreakStaticLevel();
  Inlet::Configure(Inlet::Scope::StaticMatchingFields,Inject);
  Inlet::Observe=RecordInlet;
  Diagnostics::ObserveField=RecordDeposit;
  std::fprintf(trace,"C %s NORM %llu %a %a %a %a %a %d\n",cfg.scenario.c_str(),static_cast<unsigned long long>(cfg.seed),
      cfg.h,cfg.dt,cfg.m,cfg.q,spatialEnvelope,cfg.nSteps);
  GatherWitness();
  if (geometryOnly) {
    std::fprintf(trace,"END\n");
    std::fclose(trace);
    MPI_Finalize();
    return EXIT_SUCCESS;
  }
  FS::UpdateJMassMatrix();
  for (step=0;step<cfg.nSteps;++step) {
    Push();
    if (guardCase=="static-level-step" || guardCase=="static-driven-step" || guardCase=="static-b-step") BreakStaticLevel();
    Inlet::RunBeforeParticleExchange();
    PIC::Parallel::ExchangeParticleData();
    Inlet::ResolveAfterParticleExchange();
    if (FS::setParticle_BC) FS::setParticle_BC();
    FS::UpdateJMassMatrix();
  }
  std::fprintf(trace,"END\n");
  std::fclose(trace);
  MPI_Finalize();
  return EXIT_SUCCESS;
}
