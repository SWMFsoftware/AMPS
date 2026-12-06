#pragma once
#include "ecsim/periodic_gauss_projection.h"
#include "ecsim/gauss_correction.h"

// Linked fixed-field experiment. The production density reduction, divergence,
// local statistical weights and particle lists own the state used below.
// PeriodicGauss::Solve can only propose a displacement. This adapter is the
// transaction boundary: every rank must approve before ANY marker is written.
namespace FullOrbitGaussProjection {
using namespace ApplicationScreen;
namespace PG=FS::PeriodicGauss;
using Field=PG::Field;

Field ReadCentre(int offset) {
  Field result(CellCount());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& cell) {
    result[CellID(cell)]=Centre(node,i,j,k)[offset];
  });
  MPI_Allreduce(MPI_IN_PLACE,result.data(),CellCount(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return result;
}

void FieldSeed() {
  SetFields();
  // Publish the identical analytic, wrapped value in every physical/ghost
  // corner object the divergence can read, including the upper block face.
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block) continue;
    const auto start=BlockOrigin(node);
    for (int k=0;k<=blockCells[2];++k) for (int j=0;j<=blockCells[1];++j) for (int i=0;i<=blockCells[0];++i) {
      if (!node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) continue;
      for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep})
        Corner(node,i,j,k)[offset/sizeof(double)]=std::sin(2*pi*Wrap(start[0]+i,cells[0])/cells[0])/32;
    }
  }
}

struct Marker {
  long ptr;
  int cell;
  bool active;
  double charge;
  Vec old,x,trial{};
};

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==4,"usage: --fo-gauss-projection CASE electron|ion");
  const std::string mode=argv[2],name=argv[3];
  const bool transaction=std::string(argv[1])=="--fo-gauss-transaction";
  std::vector<std::string> cases{"axial","field","oblique","mixed","capped","mean","blind","sparse","knot-cross","bin-cross","knot-start"};
  if(transaction) {
    cases.push_back("zero");
    cases.push_back("dual-correction");
    cases.push_back("rank-settings");
  }
  Check(std::find(cases.begin(),cases.end(),mode)!=cases.end() && (name=="electron" || name=="ion"),"unknown Gauss control");
  Check(periodicScreen && blockCells==Index{4,4,4},"Gauss projection requires periodic 4x4x4 blocks");
  FullOrbitSparse::Initialize("rest",{8,8,8},1.,.25,FullOrbitSparse::DiagnosticDomain::Periodic,mode=="field" ? FieldSeed : SetFields);
  Check(!FS::DoDivECorrection && FS::E_conv==1 && FS::length_conv==1,"requires standalone NORM correction-off control");
  const int active=species[name=="electron" ? 0 : 1];
  constexpr double eta=.5,gamma=.51,cap=1./64;
  std::vector<Marker> markers;
  std::vector<PG::Row> rows;
  std::vector<Vec> eligiblePositions;
  std::vector<int> ownership(CellCount());
  int invalid=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index& c) {
    ++ownership[CellID(c)];
    for (int d=0;d<3;++d)
      Check((block->xmax[d]-block->xmin[d])/blockCells[d]==h,"Gauss projection: nonuniform mesh");
    const int x=c[0];
    if (mode=="sparse" && x%4>1) return;
    double a=1./256;
    if (mode=="capped") a=.25;
    if (mode=="knot-cross" || mode=="bin-cross") a=1./32;
    double modulation=a*std::cos(2*pi*x/8);
    const double oblique=((x+c[1]+c[2])%2 ? -1.:1.)/128;
    if (mode=="oblique" || mode=="blind") modulation=oblique;
    if (mode=="mixed") modulation+=oblique+std::sin(4*pi*x/8)/256;
    if (mode=="mean") modulation=1./64;
    if (mode=="field" || mode=="zero") modulation=0;
    if (mode=="sparse") modulation=(x<4 ? 1.:-1.)/64+(x%2 ? -1.:1.)/256;
    for (int s:species) {
      const bool eligible=s==active;
      Vec end{x+.75,c[1]+.75,c[2]+.75};
      if (eligible && mode=="blind") { end[1]=c[1]; end[2]=c[2]; }
      if (eligible && mode=="knot-cross") end[0]=x+.5+1./512;
      if (eligible && mode=="bin-cross") end[0]=x+1.-1./512;
      if (eligible && mode=="knot-start") end[0]=x+.5;
      Vec old=end, v{};
      if (!eligible && mode!="zero") old[0]+=1./32;
      // A small dyadic velocity labels the physical marker after migration.
      // This prescribed-snapshot test never advances a mover. Recovering the
      // key from velocity also detects changes to this invariant on exchange.
      if (transaction) v[0]=std::ldexp(2*CellID(c)+int(eligible)+1.,-14);
      const double base=block->block->GetLocalParticleWeight(s);
      double w=(eligible ? 1. : 1.+modulation)/base;
      long p=PB::InitiateParticle(old.data(),v.data(),&w,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
      const double q=FS::Units::ParticleChargeMass(s).qGaussian*base*PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(p));
      markers.push_back({p,CellID(c),eligible,q,old,end});
      if (eligible) {
        PG::Row row{};
        const auto result=PG::BuildRow(end,{0,0,0},{h,h,h},cells,q,row);
        Check(result!=PG::RowStatus::InvalidInput,"invalid Gauss geometry or represented charge");
        if (result==PG::RowStatus::InitialKnot) ++invalid;
        eligiblePositions.push_back(end);
        rows.push_back(row);
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,ownership.data(),CellCount(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(std::all_of(ownership.begin(),ownership.end(),[](int n){return n==1;}),"missing physical centre owner");
  MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(transaction){
    FS::GaussCorrection::Settings settings;
    settings.movableSpecies=active; settings.cadence=dt;
    if(mode=="dual-correction") FS::DoDivECorrection=true;
    if(mode=="rank-settings" && PIC::ThisThread==1) settings.eta=.25;
    FS::GaussCorrection::Configure(settings);
    Check(mode!="dual-correction" && mode!="rank-settings","Gauss: unsafe configuration accepted");
    FS::GaussCorrection::InitializeHistory();
  } else FS::ComputeNetCharge(false);
  for (auto& m:markers) PB::SetX(m.x.data(),PB::GetParticleDataPointer(m.ptr));
  if(transaction) FS::GaussCorrection::AdvanceHistory();
  else FS::ComputeNetCharge(true); // rotate old charge exactly once, before correction
  FS::ComputeDivE();
  const auto old=ReadCentre(FS::netChargeOldIndex),before=ReadCentre(FS::netChargeNewIndex),div=ReadCentre(FS::divEIndex);
  Field rhs(CellCount());
  for (int i=0;i<CellCount();++i)
    rhs[i]=eta*(div[i]/(4*pi)-(1-gamma)*old[i]-gamma*before[i])/gamma;
  PG::Solution sol;
  std::string status="initial-knot";
  PG::Trial plan;
  Field finalX;
  if(transaction){
    auto event=FS::GaussCorrection::CorrectSnapshot();
    status=event.status; sol.linearChange=event.linearChange;sol.iterations=event.iterations;
    sol.relativeUnresolved=event.unsupported;plan.scale=event.scale;
    sol.normalResidual=event.normalResidual;
    plan.binChanges=event.binChanges;plan.knotChanges=event.knotChanges;
    if(sol.linearChange.empty()) sol.linearChange.assign(CellCount(),0.);
    size_t a=0;
    for(auto& m:markers) if(m.active && !event.displacement.empty()) m.trial=event.displacement[a++];
    if(PIC::ThisThread==0){
      FILE* f=std::fopen("gauss-trials.tsv","wx");Check(f,"cannot create trial trace");
      for(const auto& t:event.trials.attempts)
        std::fprintf(f,"%.17g %.20Lg %.20Lg %.20Lg %.20Lg %.20Lg %.20Lg %.20Lg %d\n",
           t.scale,t.ratio,t.work.predicted.lo,t.work.predicted.hi,t.work.actual.lo,t.work.actual.hi,t.work.full.lo,t.work.full.hi,int(t.verdict));
      Check(std::fclose(f)==0,"cannot close trial trace");
    }
    finalX.assign(6*CellCount(),0);
    std::vector<int> counts(2*CellCount());
    ForOwnedCells([&](Block* node,int i,int j,int k,const Index&){
      for(long p=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];p!=-1;p=PB::GetNext(p)){
        auto* data=PB::GetParticleDataPointer(p);Vec x,v;PB::GetX(x.data(),data);PB::GetV(v.data(),data);
        const double tag=std::ldexp(v[0],14)-1;
        Check(tag>=0 && tag<counts.size() && tag==std::floor(tag) && v[1]==0 && v[2]==0,"mutated marker velocity");
        const int id=int(tag);
        Check((id%2)==int(PB::GetI(data)==active),"mutated marker species");
        ++counts[id];
        for(int d=0;d<3;++d) finalX[id*3+d]=x[d];
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,counts.data(),counts.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,finalX.data(),finalX.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for(auto& m:markers) Check(counts[2*m.cell+int(m.active)]==1,"lost or duplicated marker");
  } else if (!invalid) {
    sol=PG::Solve(rows,rhs,MPI_GLOBAL_COMMUNICATOR,1e-14,1e-10,1024);
    Check(sol.converged,"Gauss projection failed to converge");
    plan=PG::PlanStep(sol,eligiblePositions,{0,0,0},{h,h,h},cap,MPI_GLOBAL_COMMUNICATOR);
    Check(plan.status!=PG::Disposition::Invalid,"invalid correction request");
    status=plan.status==PG::Disposition::Applied ? "applied" :
           plan.status==PG::Disposition::BinCrossing ? "bin-crossing" : "incompatible";
    size_t a=0;
    for (auto& m:markers) if (m.active) {
      m.trial=sol.displacement[a];
      if (plan.status==PG::Disposition::Applied)
        PB::SetX(plan.endpoints[a].data(),PB::GetParticleDataPointer(m.ptr));
      else Check(plan.endpoints[a]==m.x,"partial Gauss correction on refusal");
      ++a;
    }
  }
  // An atomic refusal preserves the stored charge bit for bit BEFORE another
  // MPI sum. Repeating the physical deposit is a separate test: contributions
  // at a shared node may be summed in a different floating-point order.
  if(!transaction || status!="applied") Check(before==ReadCentre(FS::netChargeNewIndex),"refusal wrote the stored charge");
  FS::ComputeNetCharge(false);
  const auto after=ReadCentre(FS::netChargeNewIndex);
  Check(old==ReadCentre(FS::netChargeOldIndex),"correction changed the old charge history");
  if (invalid) sol.linearChange.assign(CellCount(),0.);
  FILE* fp=std::fopen(("gauss-markers-"+std::to_string(PIC::ThisThread)+".tsv").c_str(),"wx");
  Check(fp,"cannot create Gauss marker receipt");
  for (const auto& m:markers) {
    Vec x,v;
    if(transaction){
      std::copy_n(finalX.begin()+3*(2*m.cell+int(m.active)),3,x.begin());
    } else {
      auto* data=PB::GetParticleDataPointer(m.ptr); PB::GetX(x.data(),data);PB::GetV(v.data(),data);
      Check(v==Vec{},"position correction changed kinetic velocity");
    }
    std::fprintf(fp,"%d %d %.17g",m.cell,int(m.active),m.charge);
    for (const Vec* vec:std::array<const Vec*,4>{&m.old,&m.x,&m.trial,&x})
      for (double value:*vec) std::fprintf(fp," %.17g",value);
    std::fputc('\n',fp);
  }
  Check(std::fclose(fp)==0,"failed to close Gauss marker receipt");
  if (!PIC::ThisThread) {
    fp=std::fopen("gauss-centres.tsv","wx"); Check(fp,"cannot create Gauss centre receipt");
    for (int i=0;i<CellCount();++i)
      std::fprintf(fp,"%d %.17g %.17g %.17g %.17g %.17g %.17g\n",i,old[i],before[i],div[i],rhs[i],sol.linearChange[i],after[i]);
    Check(std::fclose(fp)==0,"failed to close Gauss centre receipt");
    std::printf("FO_GAUSS_PROJECTION_V1 %s %s %s iterations=%d scale=%.17g unresolved=%.17g normal=%.17g bin=%lld knot=%lld invalid=%d\n",
      mode.c_str(),name.c_str(),status.c_str(),sol.iterations,plan.scale,sol.relativeUnresolved,sol.normalResidual,plan.binChanges,plan.knotChanges,invalid);
  }
  MPI_Finalize();
  return 0; // independent per-centre and per-particle scorer assigns PASS/FAIL
}
}
