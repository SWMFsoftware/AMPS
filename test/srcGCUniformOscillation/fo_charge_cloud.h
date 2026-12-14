#pragma once
#include "fo_field_projection.h"
#include "ecsim/gauss_relocation_input.h"
#include <cerrno>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>

// Small, uniform full-orbit experiments in Gaussian NORM (c=1). Both arms
// run the actual laboratory ECSIM current, mass matrix and Lapenta2017 push.
// The intervention changes only stored integer-time E AFTER the push and
// charge deposit. It measures sensitivity to field-representable Gauss error;
// the energy it adds/removes is external work and must be reported.
namespace FullOrbitChargeCloud {
using namespace ApplicationScreen;
using FullOrbitFieldProjection::Lattice;
namespace Body=FS::InsulatingBodyCharge;
namespace Correction=FS::GaussCorrection;
inline Vec guide;
inline long idOffset=-1;
inline int cloudStep;
inline bool extraTrace;
inline bool auditHistory=false;
inline Correction::ChargeLevel lastCharge;
// This diagnostic changes only the stopping tolerance for the implicit
// electric-field solve A x = b. Running identical particle packets at two
// tolerances tests whether the measured radial electric field or the set of
// sphere impacts is sensitive to algebraic error. It leaves the timestep,
// coupling, impact geometry and the optional post-step Gauss projector fixed.
// The historical experiment used 5e-13. Explicitly specifying that value
// must reproduce the default experiment, including its particle trajectories.
inline double FieldSolverTolerance(bool selfConsistentSphere) {
  constexpr double defaultTolerance=5e-13;
  const char* setting=std::getenv("AMPS_FO_CLOUD_SOLVER_TOL");
  double value=defaultTolerance;
  if(setting) {
    Check(selfConsistentSphere,"cloud: AMPS_FO_CLOUD_SOLVER_TOL requires sphere native or project");
    char* end=nullptr;
    errno=0;
    value=std::strtod(setting,&end);
    Check(end!=setting && *end=='\0' && !std::isspace(static_cast<unsigned char>(*setting)) &&
      errno!=ERANGE && std::isfinite(value) && value>0. && value<1.,
      "cloud: AMPS_FO_CLOUD_SOLVER_TOL must be a finite relative tolerance strictly between zero and one");
  }
  // A process-local environment override has to agree across MPI ranks
  // before any rank starts GMRES with a potentially different stopping rule.
  double low,high;
  MPI_Allreduce(&value,&low,1,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&value,&high,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(low==high,"cloud: inconsistent AMPS_FO_CLOUD_SOLVER_TOL across ranks");
  return value;
}
inline std::vector<double> stepCurrent;
inline std::unique_ptr<Lattice> grid;
inline void Fields() { axis=guide; b0=.125; SetFields(); }
inline void WriteArray(const char*,const std::vector<double>&);

template<class Visitor> void VisitNodes(Visitor visit) {
  if(periodicScreen) ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x){visit(x,Corner(b,i,j,k));});
  else FullOrbitCellContinuity::VisitCorners(visit);
}
inline void Reduce(std::vector<double>& values) {
  MPI_Allreduce(MPI_IN_PLACE,values.data(),values.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
}
inline std::vector<double> Field(int offset) {
  std::vector<double> out(grid->fieldSize());
  VisitNodes([&](const Index& x,const double* node) {
    const auto key=grid->node(x[0],x[1],x[2]);
    std::copy_n(node+offset/sizeof(double),3,out.begin()+3*key);
  });
  Reduce(out);
  return out;
}
inline void CheckLaunchFields() {
  // A wrong guide direction preserves |B| and the gyrofrequency but rotates
  // the density gradient relative to the gyro-orbit. Verify both stored
  // magnetic histories at physical cell centres and both electric histories
  // at their canonical corners, before any field advance can overwrite them.
  double errB=0.,errE=0.;
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&) {
    const auto* c=Centre(b,i,j,k);
    for(int offset:{FS::CurrentBOffset,FS::PrevBOffset}) for(int d=0;d<3;++d) {
      const double v=c[offset/sizeof(double)+d];
      Check(std::isfinite(v),"cloud: invalid initial magnetic field");
      errB=std::max(errB,std::abs(v-.125*guide[d]));
    }
  });
  VisitNodes([&](const Index&,const double* c) {
    for(int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) for(int d=0;d<3;++d) {
      const double v=c[offset/sizeof(double)+d];
      Check(std::isfinite(v),"cloud: invalid initial electric field");
      errE=std::max(errE,std::abs(v));
    }
  });
  double errors[]={errB,errE};
  MPI_Allreduce(MPI_IN_PLACE,errors,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(errors[0]<=8*std::numeric_limits<double>::epsilon()*.125 && errors[1]==0.,
        "cloud: guide direction, history or electric launch differs from packet");
  if(!PIC::ThisThread) std::printf("FO_CLOUD_INITIAL_FIELDS %.17g %.17g\n",errors[0],errors[1]);
}
inline void Publish(const std::vector<double>& owner) {
  // For these tiny fixed grids each rank receives the entire canonical
  // field. Different local indices may alias the same corner object, so
  // assign the owner's *final* E rather than adding the increment twice.
  // Only the three integer-level E components are written. Pinned physical
  // values stay fixed; exterior bounded ghosts are outside the projector.
  for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
    if(!b->block) continue;
    const Index origin=BlockOrigin(b);
    for(int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
    for(int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
    for(int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
      Index x{origin[0]+i,origin[1]+j,origin[2]+k};
      if(!periodicScreen && (std::min({x[0],x[1],x[2]})<0 || std::max({x[0],x[1],x[2]})>cells[0])) continue;
      if(!b->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) continue;
      std::copy_n(owner.data()+3*grid->node(x[0],x[1],x[2]),3,Corner(b,i,j,k)+FS::CurrentEOffset/sizeof(double));
    }
  }
}
inline void ObserveSolve(bool beforeExchange) {
  // Canonical owner rows at this instant are from the solve just consumed.
  // At the end of PIC::TimeStep the next push's deposit replaces them.
  // Read the published theta-level unknown on owners and enumerate every
  // neighbouring consistent mass block; an explicit-current-only diagnostic
  // would miss the polarization response of the full-orbit particle push.
  if(!beforeExchange) return;
  const auto mid=Field(FS::OffsetE_HalfTimeStep);
  std::vector<double> current(mid.size());
  constexpr int shift[]={0,-1,1};
  VisitNodes([&](const Index& x,const double* row) {
    int key=grid->node(x[0],x[1],x[2]);
    for(int d=0;d<3;++d) {
      long double j=row[FS::JxOffsetIndex+d];
      for(int c=0;c<3;++c) for(int z=0;z<3;++z) for(int y=0;y<3;++y) for(int a=0;a<3;++a) {
        const double m=row[FS::MassMatrixOffsetIndex+FS::MassMatrixOffsetTable[d][27*c+a+3*y+9*z]];
        if(m==0.) continue;
        Index target{x[0]+shift[a],x[1]+shift[y],x[2]+shift[z]};
        if(!periodicScreen) for(int t:target) Check(t>=0 && t<=cells[0],"cloud: mass column outside pinned box");
        j+=static_cast<long double>(m)*FS::E_conv*mid[3*grid->node(target[0],target[1],target[2])+c];
      }
      current[3*key+d]=j;
    }
  });
  Reduce(current);
  // Store the complete current before taking its divergence. Continuity
  // cannot distinguish two currents that differ by a discrete solenoidal
  // current, although that difference can change the transverse field
  // and particle work. These are actual laboratory Jhat+M E_theta rows,
  // including constrained boundary rows as plasma-current records.
  WriteArray("cloud-J",current);
  stepCurrent=grid->divergence(current); // h*div J, nodal current density
}
inline int Hit(int spec,long id,double* x,double* v,double& interval,void* node,void* sphere) {
  std::uint64_t key; auto* data=PB::GetParticleDataPointer(id);
  std::memcpy(&key,data+idOffset,sizeof key);
  const double represented=static_cast<Block*>(node)->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(data);
  // Preserve the measured incident state and the physical reservoir action.
  // The registered policy books a genuine hit before AMPS deletes the marker.
  Vec contact{x[0],x[1],x[2]}, incident{v[0],v[1],v[2]};
  const int result=CollectAtSphere(spec,id,x,v,interval,node,sphere);
  std::printf("FO_CLOUD_HIT %d %llu %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n",
    cloudStep,static_cast<unsigned long long>(key),int(spec==species[1]),represented,
    contact[0],contact[1],contact[2],incident[0],incident[1],incident[2],result);
  return result;
}
inline std::vector<double> Charge(bool sphere,double& stored) {
  FS::ComputeNetCharge(false);
  std::vector<double> q(grid->cellCount());
  double local=0.;
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    auto* centre=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    double body=sphere ? Body::Density(centre,false) : 0.;
    local+=h*h*h*body;
    q[CellID(x)]=body+Centre(b,i,j,k)[FS::netChargeNewIndex];
  });
  MPI_Allreduce(&local,&stored,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Reduce(q); return q; // physical centre densities; stored is extensive
}
inline void WriteArray(const char* name,const std::vector<double>& values) {
  if(PIC::ThisThread) return;
  FILE* f=FullOrbitLedger::Open(name,cloudStep);
  Check(std::fwrite(values.data(),sizeof(double),values.size(),f)==values.size() && std::fclose(f)==0,
        "cloud: unable to write complete canonical field record");
}
inline void Markers(int last,bool beforeCorrection=false) {
  // Archive every particle at both endpoints even in compact mode. Use
  // the production centre shape to keep both species' densities on the
  // field grid. This recovers a neutral co-flow even where its signed net
  // charge is tiny. Occupied cut cells use the Cartesian field volume h^3.
  FILE* f=(extraTrace || cloudStep==0 || cloudStep==last) ?
    FullOrbitLedger::Open(beforeCorrection?"cloud-physical-particles":"cloud-particles",cloudStep) : nullptr;
  std::vector<double> density(beforeCorrection?0:2*grid->cellCount());
  std::array<double,4> inventory{};
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&) {
    const auto origin=BlockOrigin(b);
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long id=b->block->FirstCellParticleTable[bin];id!=-1;id=PB::GetNext(id)) {
      auto* p=PB::GetParticleDataPointer(id); std::uint64_t key;
      std::memcpy(&key,p+idOffset,sizeof key);
      const int sp=PB::GetI(p), s=int(sp==species[1]); double* x=PB::GetX(p);const double* v=PB::GetV(p);
      const double number=b->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(p);
      if(f) FullOrbitLedger::Write(f,std::array<double,9>{double(key),double(s),number,x[0],x[1],x[2],v[0],v[1],v[2]});
      if(beforeCorrection) {
        // Germane only to the padded development card. The outer pinned
        // layer cannot be part of an eligible marker's charge support.
        // This check precedes every trial. Include the whole h/64 trial
        // box and terminate the pilot on loss of that support clearance.
        const double margin=(1.5+1./64)*h;
        for (int d=0;d<3;++d)
          Check(x[d]>margin && x[d]<cells[d]*h-margin,"cloud: physical endpoint reached pinned charge support");
        continue;
      }
      inventory[s]+=1.; inventory[2+s]+=number;
      FS::CentreChargeShape::Deposit(x,b,number,[&](int cell,PIC::Mesh::cDataCenterNode*,double share) {
        Index at{origin[0]+cell%_TOTAL_BLOCK_CELLS_X_-ghostCells[0],
          origin[1]+cell/_TOTAL_BLOCK_CELLS_X_%_TOTAL_BLOCK_CELLS_Y_-ghostCells[1],
          origin[2]+cell/(_TOTAL_BLOCK_CELLS_X_*_TOTAL_BLOCK_CELLS_Y_)-ghostCells[2]};
        if(!periodicScreen) for(int d=0;d<3;++d)
          Check(at[d]>=0 && at[d]<cells[d],"cloud: sampled charge support outside physical box");
        density[2*CellID(at)+s]+=share/(h*h*h);
      });
    }
  });
  if(f) Check(std::fclose(f)==0,"cloud: unable to close particle record");
  if(beforeCorrection) return;
  Reduce(density);
  WriteArray("cloud-species",density);
  MPI_Allreduce(MPI_IN_PLACE,inventory.data(),4,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread) std::printf("FO_CLOUD_INVENTORY %d %.0f %.0f %.17g %.17g\n",cloudStep,
    inventory[0],inventory[1],inventory[2],inventory[3]);
}
inline void PilotRequest(std::uint64_t step,const Correction::RequestAudit& request) {
  Check(step==static_cast<std::uint64_t>(cloudStep),"cloud: correction cadence is off the physical push");
  if(!auditHistory) Markers(cloudStep,true);
  WriteArray("cloud-gauss-request",request.fullRequest);
  WriteArray("cloud-gauss-supported",std::vector<double>(request.active.begin(),request.active.end()));
}
inline void PilotHistory(std::uint64_t step,bool scheduled,const Correction::ChargeLevel& old) {
  Check(step==static_cast<std::uint64_t>(cloudStep),"cloud: charge rotated at the wrong physical push");
  auto identical=[](const auto& a,const auto& b) {
    return a.size()==b.size() && std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0;
  };
  Check(identical(old.plasma,lastCharge.plasma),"cloud: stale old plasma charge");
  Check(identical(old.retained,lastCharge.retained),"cloud: stale old retained charge");
  WriteArray("cloud-old-plasma",old.plasma);
  WriteArray("cloud-old-retained",old.retained);
  Markers(cloudStep,true);
  if(!PIC::ThisThread) std::printf("FO_CLOUD_HISTORY_V1 push=%d scheduled=%d\n",cloudStep,int(scheduled));
}
inline void PilotEvent(const Correction::Event& event) {
  if (!PIC::ThisThread)
    std::printf("FO_CLOUD_ADMISSION %d %s %.17g %.17g %.17g %lld\n",
      cloudStep,event.status.c_str(),event.fullRequestNorm,event.fullRequestError,
      event.unsupported,event.binChanges);
}

// Each rank parses its own input path so relative #include and budget paths
// resolve locally. A success flag alone cannot detect two valid decks with
// different effective settings. Compare explicit values after canonical
// parsing, avoiding struct padding, before any dependent MPI calls or push.
inline void RequireAllRanks(bool localSuccess,const char* message) {
  int failed=!localSuccess;
  MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!failed,message);
}

template <std::size_t Count>
inline void CompareRankValues(const std::array<double,Count>& local,const char* message) {
  auto rankZero=local;
  MPI_Bcast(rankZero.data(),static_cast<int>(Count),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  RequireAllRanks(rankZero==local,message);
}

inline double ReadPilotBudget(const std::filesystem::path& path) {
  // The calibration is one scalar measured in volume-weighted NORM charge
  // density. Compare the bytes as provenance and the effective value as
  // policy. Valid identical numbers with different source text are distinct
  // budget artifacts, while different paths may point to identical bytes.
  std::ifstream file(path,std::ios::binary);
  RequireAllRanks(file.is_open(),"cloud: unable to open the frozen Gauss calibration allowance");
  std::string bytes((std::istreambuf_iterator<char>(file)),std::istreambuf_iterator<char>());
  std::istringstream input(bytes);
  input.imbue(std::locale::classic());
  double value=0.;
  std::string extra;
  RequireAllRanks(bool(input>>value) && !(input>>extra) && std::isfinite(value) && value>0.
    && bytes.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max()),
    "cloud: expected one finite positive frozen domain calibration allowance");
  int length=static_cast<int>(bytes.size());
  MPI_Bcast(&length,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  RequireAllRanks(length==static_cast<int>(bytes.size()),"cloud: inconsistent Gauss budget contents across ranks");
  std::string rankZero=bytes;
  MPI_Bcast(rankZero.data(),length,MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  RequireAllRanks(rankZero==bytes,"cloud: inconsistent Gauss budget contents across ranks");
  CompareRankValues(std::array<double,1>{value},"cloud: inconsistent Gauss budget values across ranks");
  return value;
}

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  CompareRankValues(std::array<double,1>{double(argc)},"cloud: inconsistent argument count across ranks");
  Check(argc==7 || argc==8 || (argc==9 && std::string(argv[7])=="--settings"),
        "usage: --fo-charge-cloud sphere|empty|periodic native|project|prescribed|relocate|relocate-box packet.txt steps compact|trace [budget.txt | --settings FILE.in]");
  const std::string geometry=argv[2],mode=argv[3];
  const bool sphere=geometry=="sphere", projected=mode=="project", prescribed=mode=="prescribed";
  const bool boxDirection=mode=="relocate-box";
  const bool relocate=mode=="relocate" || boxDirection;
  Correction::PilotInput pilotInput;
  if(argc==9){
    namespace In=AMPS::Input;
    In::Document doc;
    auto status=In::ParseFile(argv[8],&doc);
    if(status.ok() && (doc.root.blocks.size()!=1 || !doc.root.assignments.empty()))
      status=In::Status::Error("cloud: expected one gauss_relocation: ecsim block");
    if(status.ok()) status=Correction::ParsePilotBlock(doc.root.blocks.front(),pilotInput);
    if(!status.ok()) std::fprintf(stderr,"%s\n",status.message.c_str());
    RequireAllRanks(status.ok(),"cloud: invalid runtime relocation input");
    // The only admitted level policy is uniform and the parser refuses
    // anything else. Zero in the cutoff field uniquely denotes omission.
    CompareRankValues(std::array<double,8>{double(pilotInput.enabled),
      double(static_cast<int>(pilotInput.species)),double(pilotInput.passes),pilotInput.eta,
      pilotInput.cadence,pilotInput.maxCellFraction,double(pilotInput.lastCorrectionEvent),double(boxDirection)},
      "cloud: inconsistent Gauss relocation settings across ranks");
    Check(pilotInput.enabled ? boxDirection : mode=="native",
          "cloud: runtime relocation method conflicts with the selected mode");
  }
  // The native and projected trajectories both use exactly one ECSIM field
  // solve per push. The projection on the latter trajectory runs separately
  // after the push with its own fixed least-squares stopping rule.
  // The bounded empty box uses the same A x = b and stopping rule as the
  // sphere. Publishing its achieved residual makes the two geometries
  // comparable in grid-cost studies. The tolerance override remains scoped
  // to the sphere sensitivity experiment.
  const bool selfConsistent=(mode=="native" || projected || relocate);
  const bool reportFieldSolve=selfConsistent && (sphere || geometry=="empty");
  const double solverTolerance=FieldSolverTolerance(sphere && selfConsistent);
  Check((periodicScreen && geometry=="periodic") || (!periodicScreen && (sphere || geometry=="empty")),
    "cloud: wrong build for requested domain");
  Check(mode=="native" || projected || relocate || (prescribed && periodicScreen),"cloud: invalid evolution mode");
  extraTrace=std::string(argv[6])=="trace";
  Check(extraTrace || std::string(argv[6])=="compact","cloud: invalid trace mode");
  int last=0; const char* end=argv[5]+std::strlen(argv[5]);
  auto parsed=std::from_chars(argv[5],end,last);
  Check(parsed.ec==std::errc{} && parsed.ptr==end && last>0,"cloud: invalid step count");
  std::ifstream stream(argv[4]); std::string format,kind;
  int count=0,n=0; double spacing=0.,interval=0.;
  Check(bool(stream>>format>>kind>>n>>spacing>>interval>>guide[0]>>guide[1]>>guide[2]>>count),
        "cloud: malformed particle packet header");
  const bool padded=format=="FO_CLOUD_PADDED_V1";
  const double domainWidth=padded?16.:8.;
  Check((format=="FO_CLOUD_V1" || (padded && !periodicScreen)) &&
    kind==(periodicScreen?"periodic":"bounded") && n>=8 && n<=64 &&
    spacing*n==domainWidth && (interval==.125 || interval==.0625) &&
    std::abs(Dot(guide,guide)-1.)<1e-13 && count>0,"cloud: incompatible particle packet");
  Check(relocate ? (padded && sphere && extraTrace && ((argc==8 && interval==.125) || argc==9)) :
        (argc==7 || (argc==9 && !pilotInput.enabled)),
        "cloud: relocate requires the padded traced sphere and a calibration file");
  CompareRankValues(std::array<double,5>{double(relocate),double(last),interval,spacing,double(n)},
    "cloud: inconsistent Gauss schedule or mesh across ranks");
  double absoluteBudget=0.;
  std::uint64_t stride=0,firstSuppressedPush=0;
  if(relocate){
    const double cadence=argc==9 ? pilotInput.cadence : .125;
    const double stepRatio=cadence/interval;
    Check(std::isfinite(stepRatio) && stepRatio>=1 && stepRatio<std::ldexp(1.,53) &&
      std::floor(stepRatio)==stepRatio,"cloud: cadence must be a positive integral number of pushes");
    stride=static_cast<std::uint64_t>(stepRatio);
    const auto totalEvents=static_cast<std::uint64_t>(last)/stride;
    if(pilotInput.lastCorrectionEvent>0){
      const auto limit=static_cast<std::uint64_t>(pilotInput.lastCorrectionEvent);
      Check(limit<=totalEvents,"cloud: last_correction_event exceeds the scheduled opportunities");
      if(limit<totalEvents) firstSuppressedPush=(limit+1)*stride;
    }
    auto budgetPath=std::filesystem::path(argc==9 ? pilotInput.budgetFile : argv[7]);
    if(argc==9 && budgetPath.is_relative())
      budgetPath=std::filesystem::path(argv[8]).parent_path()/budgetPath;
    absoluteBudget=ReadPilotBudget(budgetPath);
  }
  if(argc==9 && !PIC::ThisThread)
    std::printf("FO_CLOUD_CUTOFF_V1 last_correction_event=%d stride=%llu first_suppressed_push=%llu\n",
      pilotInput.lastCorrectionEvent,static_cast<unsigned long long>(stride),
      static_cast<unsigned long long>(firstSuppressedPush));
  PIC::Mover::RequireECSIMFullOrbitMover();
  PB::RequestDataStorage(idOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
  if(sphere) {
    sphereCenter={4.125,3.875,4.125};
    if(padded) for(double& x:sphereCenter) x+=4.;
    Body::Register();
  }
  const auto domain=periodicScreen ? FullOrbitSparse::DiagnosticDomain::Periodic :
    (sphere ? FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere : FullOrbitSparse::DiagnosticDomain::PinnedFace);
  FullOrbitSparse::Initialize("rest",{n,n,n},spacing,interval,domain,Fields);
  FullOrbitFaceOrbits::VerifyMesh(n,spacing);
  if(!periodicScreen) FS::BoundedFullOrbitFields::Enable();
  if(sphere) { Body::InitializeFresh(); absorbingBody->ParticleSphereInteraction=Hit; }
  Check(!FS::DoDivECorrection && !FS::GaussCorrection::Enabled() && FS::corrCoeff==0 &&
    FS::ComovingCurrent::Selection()==FS::ComovingCurrent::Mode::Laboratory,"cloud: requires native current and no particle correction");
  FS::LinearSolverSettings.Tol=solverTolerance;
  FS::LinearSolverSettings.MaxIterPerCall=200; FS::LinearSolverSettings.MaxRestarts=3;
  if(reportFieldSolve && !PIC::ThisThread)
    std::printf("FO_CLOUD_GMRES_SETTINGS_V1 %.17g %d %d\n",FS::LinearSolverSettings.Tol,
      FS::LinearSolverSettings.MaxIterPerCall,FS::LinearSolverSettings.MaxRestarts);
  grid=std::make_unique<Lattice>(n,periodicScreen);
  CheckLaunchFields();
  long long localCount=0;
  long double chargeSum=0.,absSum=0.;
  for(int i=0;i<count;++i) {
    std::uint64_t key; int s; Vec x,v; double number;
    Check(bool(stream>>key>>s>>number>>x[0]>>x[1]>>x[2]>>v[0]>>v[1]>>v[2]) &&
      key==static_cast<unsigned>(i) && (s==0 || s==1) && number>0 && std::isfinite(number) &&
      Dot(v,v)<1.,"cloud: invalid marker");
    for(double pos:x) Check(pos>=0 && pos<domainWidth,"cloud: particle outside physical box");
    auto* owner=PIC::Mesh::mesh->findTreeNode(x.data()); Check(owner,"cloud: missing owner");
    if(owner->Thread!=PIC::ThisThread) continue;
    double weight=number/owner->block->GetLocalParticleWeight(species[s]);
    const long id=PB::InitiateParticle(x.data(),v.data(),&weight,&species[s],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
    std::memcpy(PB::GetParticleDataPointer(id)+idOffset,&key,sizeof key);
    ++localCount; chargeSum+=(s==0?-number:number); absSum+=number;
  }
  std::string unexpected; Check(!(stream>>unexpected),"cloud: extra records in packet");
  MPI_Allreduce(MPI_IN_PLACE,&localCount,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  long double totals[]={chargeSum,absSum};
  MPI_Allreduce(MPI_IN_PLACE,totals,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(localCount==count && std::abs(totals[0])<1e-12L*totals[1],"cloud: incorrect count or net charge");
  if(relocate) {
    Correction::Settings cfg;
    cfg.movableSpecies=species[0];
    cfg.cadence=.125;
    cfg.protectSphere=true;
    cfg.sphereCentre=sphereCenter;
    cfg.sphereRadius=sphereRadius;
    cfg.calibratedPilot=true;
    cfg.sphereBoxDirection=boxDirection;
    // The budget comes from disjoint correction-off particle packets.
    // It is in units of volume-weighted request density, rather than E.
    if(argc==9){
      using Selection=Correction::PilotInput::Species;
      cfg.movableSpecies=species[pilotInput.species==Selection::Ions ? 1 : 0];
      if(pilotInput.species==Selection::Joint) cfg.additionalMovableSpecies=species[1];
      cfg.cadence=pilotInput.cadence;
      cfg.eta=pilotInput.eta;
      cfg.passes=pilotInput.passes;
      cfg.maxCellFraction=pilotInput.maxCellFraction;
      cfg.lastCorrectionEvent=pilotInput.lastCorrectionEvent;
      auditHistory=true;
      Correction::observeHistory=PilotHistory;
      if(!PIC::ThisThread)
        std::printf("FO_CLOUD_RELOCATION_V1 movable=%s primary=%d additional=%d passes=%d\n",
          pilotInput.species==Selection::Joint ? "electrons-and-ions" :
          pilotInput.species==Selection::Ions ? "ions" : "electrons",cfg.movableSpecies,
          cfg.additionalMovableSpecies,cfg.passes);
    }
    cfg.absoluteUnsupported=absoluteBudget;
    cfg.compatibilityTolerance=.05;
    Correction::Configure(cfg);
    Correction::observeRequest=PilotRequest;
    Correction::observeEvent=PilotEvent;
    Correction::InitializeHistory();
  }
  if(!PIC::ThisThread) std::printf("FO_CLOUD_V1 %s %s %d %.17g %.17g %d %d %d\n",geometry.c_str(),mode.c_str(),n,h,dt,count,last,PIC::nTotalThreads);
  if(!prescribed) FS::BoundedFullOrbitFields::observeAdvanceExchange=ObserveSolve;
  std::vector<double> previous,older;
  for(cloudStep=0;cloudStep<=last;++cloudStep) {
    if(cloudStep) {
      if(prescribed) {
        FS::UpdateJMassMatrix();
        if(cloudStep==1) FS::BuildMatrix();
        ObserveSolve(true);
        FullOrbitFaceOrbits::MoveInPrescribedFields();
      } else {
        stepCurrent.clear();
        PIC::TimeStep();
        // Report the actual residual of the returned solver unknown, before
        // a later step can overwrite the production report. Norms are global
        // Euclidean norms in RHS units: rho = ||b-Ax||_2 / ||b||_2 (zero for
        // two zero norms). This is the production floating-point residual,
        // not an exact-arithmetic certificate. cloudStep numbers advances
        // from 1; iSolve numbers GMRES solves from 0. The CGLS counts in
        // FO_CLOUD_STATE belong to a different, optional post-step operation.
        if(reportFieldSolve && !PIC::ThisThread) {
          const auto& report=FS::LinearSolverReport;
          std::printf("FO_CLOUD_GMRES_V1 %d %ld %.17g %.17g %.17g %.17g %d %d %s\n",
            cloudStep,report.iSolve,report.Tol,report.RhsNorm,report.ResidualNorm,report.RelativeResidual,
            report.nGmresIterations,report.nGmresCalls,FS::LinearSolverStatusName(report.Status));
          std::fflush(stdout);
        }
        Check(FS::LinearSolverReport.Status==FS::LinearSolverStatus::Converged &&
          int(stepCurrent.size())==grid->cellCount(),"cloud: failed solve or missing consumed current");
      }
    }
    double stored=0.; auto q=Charge(sphere,stored);
    auto field=Field(FS::CurrentEOffset);
    Markers(last);
    WriteArray("cloud-rho",q);
    WriteArray("cloud-E",field);
    double work=0.,normal=0.,postError=0.; int iterations=0;
    if(cloudStep) {
      // Consecutive position charges straddle the new integer field time.
      // G and surviving G_null below have units h*E/length = E. The separate
      // two-push residual uses Q^{n+3/2}-Q^{n-1/2}, divided by two. In
      // density units its current contribution is dt*(D J)/h.
      auto g=grid->divergence(field);
      for(size_t i=0;i<q.size();++i) g[i]-=4*pi*h*.5*(q[i]+previous[i]);
      WriteArray("cloud-G",g);
      WriteArray("cloud-divJ",stepCurrent); // h div_h of the consumed solve current
      if(cloudStep>1) {
        auto imbalance=stepCurrent;
        for(size_t i=0;i<q.size();++i) imbalance[i]=.5*(q[i]-older[i])+dt/h*stepCurrent[i];
        WriteArray("cloud-native-density-defect",imbalance);
      }
      if(projected) {
        auto proj=grid->solve(g);
        iterations=proj.iterations; normal=proj.normalNorm;
        for(size_t i=0;i<field.size();++i) {
          const double delta=proj.increment[i];
          work+=h*h*h*delta*(2*field[i]+delta)/(8*pi);
          field[i]+=delta;
        }
        Publish(field);
        WriteArray("cloud-deltaE",proj.increment); WriteArray("cloud-Gnull",proj.remaining);
        FS::ComputeDivE(); // Check the corners the *production* divergence sees after publication.
        ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
          const int ix=CellID(x);
          const double observed=h*(Centre(b,i,j,k)[FS::divEIndex]-2*pi*(q[ix]+previous[ix]));
          postError=std::max(postError,std::abs(observed-proj.remaining[ix]));
        });
        MPI_Allreduce(MPI_IN_PLACE,&postError,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
        double scale=1.;
        for(double e:field) scale=std::max(scale,std::abs(e));
        Check(postError<=2048*std::numeric_limits<double>::epsilon()*scale,"cloud: field projection publication failed");
      }
    }
    if(auditHistory){
      lastCharge=Correction::ReadChargeLevel(false);
      WriteArray("cloud-final-plasma",lastCharge.plasma);
      WriteArray("cloud-final-retained",lastCharge.retained);
    }
    if(!PIC::ThisThread) std::printf("FO_CLOUD_STATE %d %.17g %.17g %d %.17g %.17g\n",cloudStep,stored,work,iterations,normal,postError);
    older.swap(previous); previous.swap(q);
  }
  if(!PIC::ThisThread) std::puts("FO_CLOUD_END");
  MPI_Finalize();return 0;
}
}
