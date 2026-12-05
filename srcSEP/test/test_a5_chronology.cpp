// Non-nominal SI fixtures for the assembled A5 outer transaction. They
// compare the staged maps with independent closed forms and force explicit
// cut ties, restart, clock, migration and conservation failure paths.
#include "sep_a5_chronology.h"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace E=F::A4;
namespace W=A::PW;
namespace {
void Check(bool condition,const std::string& why){if(!condition)throw std::runtime_error(why);}
void Accept(const E::Outcome& x){Check(x.status.ok(),x.status.message+" (stage "+std::to_string(static_cast<int>(x.stage))+", key "+std::to_string(x.particleKey)+")");}
void Near(long double a,long double b,long double tol,const char* why){Check(std::fabs(a-b)<=tol,why);}
E::ParticleInput Particle(std::uint64_t key,bool active) {
  E::ParticleInput p;p.key=key;p.weight=1000;p.maximumPitchStep=1./32;p.maximumHalvings=6;
  p.particle.massKg=1.67262192369e-27;p.particle.chargeC=1.602176565e-19;
  p.particle.parallelMomentumKgMPerS=active?3e-21:7e-23;
  p.particle.perpendicularMomentumKgMPerS=active?4e-21:1e-22;
  return p;
}
std::shared_ptr<const W::Snapshot> Origin(std::size_t cells,bool single=false) {
  W::Initialization in;in.grid.centersPerM={6.25e-8,1.25e-7,2.5e-7,5e-7};in.grid.logWidth=std::log(2.);
  if(single){in.grid.centersPerM={2e-7};in.grid.logWidth=std::log(4.);}
  in.plus.known=in.minus.known=true;in.plus.leftFraction=.35;in.minus.leftFraction=.55;
  in.plus.provenance=in.minus.provenance="non-nominal chronology seed";
  in.initializerProvenance=in.configurationFingerprint=in.backgroundIdentity="A5 development affine tube";
  in.geometryGeneration=1;in.vacuumPermeabilityHPerM=1.256637062e-6;
  for(std::size_t i=0;i<cells;++i) {
    W::InitialCell c;c.segment=i;c.meanMagneticFieldT=5e-9;c.volumeM3=1e6;
    c.massDensityKgM3=std::pow(c.meanMagneticFieldT/4e5,2)/in.vacuumPermeabilityHPerM;
    c.ePlusJ=2e-8*(i+1);c.eMinusJ=3e-8/(i+1);
    c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance="finite SI tests only";
    in.cells.push_back(c);
  }
  auto s=W::PrepareInitialization(in);Check(s.status.ok(),s.status.message);return s.snapshot;
}
A::ChronologyState One(A::MaterialFlow f,bool spectral,bool active=false) {
  A::ChronologyDeck d;d.tube.flow=f;d.tube.ratePerS=f==A::MaterialFlow::Static?0:0.001;
  d.tube.faceLabelsM={2e8,4e8};d.tube.spectralOnly=spectral;d.traceEvents=true;
  // Non-nominal X geometry: the libm envelope for these two exact intervals
  // is checked separately against 256-bit evaluation by the runner.
  d.escapeLibmUlps=2;
  auto s=Origin(1);A::ChronologyState state;
  Accept(A::InitializeChronology(d,s,s,7891,{{Particle(12,active),Particle(24,active)}},{},&state));return state;
}
void Stop(A::OuterTransaction& t){while(t.phase==A::OuterPhase::Collision)Accept(A::AdvanceCollision(&t));}
void BoundaryAndReplay() {
  auto s=One(A::MaterialFlow::Static,false,true);
  for(auto& p:s.engines[0].particles) {
    Check(p.totalRatePerS>0,"stationary due case has no resonant marks");
    auto clock=p.clock;clock.anchorOpticalDepth=.25L*clock.ratePerS;clock.deadlineS=.25L;
    Check(E::SetFixtureClock(&s.engines[0],p.input.key,clock),"clock tie fixture failed");
  }
  // Diagnostic forced firing uses the same observer, with one explicit mark.
  A::OuterTransaction fork;Accept(A::StartOuter(s,.25,&fork));
  auto forced=A::ForceCollision(&fork,0,12,E::Mark::PlusPlus);Accept(forced);
  Check(fork.trace.size()==1&&fork.trace[0].key==12&&fork.trace[0].mark==E::Mark::PlusPlus,"forced event observer");
  A::OuterTransaction t;Accept(A::StartOuter(s,.25,&t));Stop(t);
  Check(t.trace.empty(),"cut event entered preceding interval");
  Accept(A::FinishOuter(&t,&s));
  Check(s.snapshot->epochS==.25&&s.snapshot->revision==4&&s.account.lastSnapshotIdentity==s.snapshot->identity,
        "epoch, revision or account binding after first step");
  Check(!E::AdvanceBefore(&s.engines[0],.25).status.ok(),"event at step-end image accepted");
  Accept(A::StartOuter(s,.125,&t));auto one=A::AdvanceCollision(&t);Accept(one);
  Check(one.jumped&&one.particleKey==12&&one.timeS==.25L,"first co-due key");
  auto replay=t;auto saved=s;
  Stop(t);Stop(replay);
  Check(t.trace.size()>=2&&t.trace[1].key==24&&t.trace[1].timeS==.25L,"second co-due key");
  Check(t.trace[0].eventIndex==0&&t.trace[0].rerated.size()==1&&t.trace[0].rerated[0].key==24&&
      t.trace[0].firing.key==12&&t.endDepth.size()==2,"observer missed a waiting reader, firing stream or end depth");
  Accept(A::FinishOuter(&t,&s));Accept(A::FinishOuter(&replay,&saved));
  Check(saved.snapshot->identity==s.snapshot->identity&&saved.lastLedger.front().residualJ==s.lastLedger.front().residualJ&&
      replay.trace.size()==t.trace.size()&&replay.endDepth==t.endDepth,"private suspended restart differs");
  for(std::size_t i=0;i<s.engines.front().particles.size();++i) {
    const auto& a=s.engines[0].particles[i];const auto& b=saved.engines[0].particles[i];
    Check(a.random.integerState==b.random.integerState&&a.eventIndex==b.eventIndex&&a.clock.deadlineS==b.clock.deadlineS,"replay stream or clock differs");
  }
  std::cout<<"PASS A5 assembled half-open tied clocks, ordered observer and suspended replay\n";
}
void SingleBin() {
  W::CenteredLogGrid trial;trial.centersPerM={2e-7};trial.logWidth=std::log(4.);
  const auto grid=W::ResolveCenteredLogGrid(trial);Check(grid.status.ok(),grid.status.message);
  Check(grid.grid.edgesPerM.size()==2,"single-bin grid has wrong edge count");
  Near(grid.grid.edgesPerM[0],1e-7,4e-22,"single-bin lower edge");
  Near(grid.grid.edgesPerM[1],4e-7,2e-21,"single-bin upper edge");
  Check(!W::ResolveCenteredLogGrid(1,2e-7,2e-7).status.ok(),"inferred single-bin width accepted");
  for(double width:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN(),
                    std::numeric_limits<double>::denorm_min(),2048.}) {
    trial.logWidth=width;
    const auto refused=W::ResolveCenteredLogGrid(trial);
    Check(refused.status.code==SEP::Transport::StatusCode::InvalidArgument&&refused.grid.edgesPerM.empty(),
          "bad or unrepresentable width did not refuse without output");
  }
  A::ChronologyDeck d;d.tube.faceLabelsM={0,2e8};auto origin=Origin(1,true);A::ChronologyState s;
  Accept(A::InitializeChronology(d,origin,origin,137,{{Particle(11,false)}},{},&s));
  Accept(A::OuterStep(&s,.5));
  Check(s.snapshot->grid.edgesPerM==grid.grid.edgesPerM&&s.engines[0].spectrum.kEdgesPerM==grid.grid.edgesPerM&&
        s.snapshot->cells[0].magneticEnergyJ==origin->cells[0].magneticEnergyJ,"single-bin WKB/collision projection");
  // Re-enter on a positive-time staged image. The historical reservoir
  // keeps the original revision-1 identity. A tiny signed budget tail
  // survives exact no-op cuts, and a failed binding cannot replace state.
  A::InitialChronologyImage image;image.account=s.account;image.budgets.push_back(s.engines[0].budgets);
  const long double tail=std::ldexp(1.L,-100);
  image.budgets[0][0][0].loJ=tail;
  auto saved=s;
  Accept(A::InitializeChronology(d,origin,s.snapshot,137,{{Particle(11,false)}},{},&s,&image));
  Accept(A::OuterStep(&s,.25));
  Check(s.engines[0].budgets[0][0].loJ==tail&&s.lower.identity==saved.lower.identity&&s.lastLedger[0].discardJ==0,
        "positive-time image discarded a no-op tail or changed its original reservoir");
  image.account.lastSnapshotIdentity=origin->identity;
  auto rejected=A::InitializeChronology(d,origin,saved.snapshot,137,{{Particle(11,false)}},{},&s,&image);
  Check(!rejected.status.ok()&&s.snapshot->epochS==.75,"misbound historical account changed the restart image");
}
void Waves() {
  for(auto f:{A::MaterialFlow::PerpendicularExpansion,A::MaterialFlow::IncompressibleExtension}) {
    for(bool spectral:{false,true}) {
      if(f==A::MaterialFlow::IncompressibleExtension&&spectral)continue;
      auto s=One(f,spectral);const auto o=s.snapshot;
      A::OuterTransaction t;Accept(A::StartOuter(s,4,&t));Stop(t);Accept(A::FinishOuter(&t,&s));
      const auto& l=s.lastLedger.front();Check(std::fabs(l.residualJ)<=l.boundJ&&l.wkbBoundMagneticJ>0,"unclosed or unbounded wave ledger");
      const bool p=f==A::MaterialFlow::PerpendicularExpansion;
      Near(s.snapshot->cells[0].volumeM3,o->cells[0].volumeM3*(p?std::exp(.008):1),1e-9,"affine volume");
      Near(s.snapshot->cells[0].meanMagneticFieldT,o->cells[0].meanMagneticFieldT*(p?std::exp(-.008):1.004),2e-23,"Cauchy field");
      if(spectral) {
        for(std::size_t a=0;a<4;++a)for(std::size_t k=0;k<4;++k)
          Near(s.snapshot->cells[0].magneticEnergyJ[a][k],o->cells[0].magneticEnergyJ[a][k]*std::exp(-.004),1e-22,"P W evolves as exp(-Ht)");
        Check(l.externalJ==0&&l.compressionJ>0&&l.pressureWorkOutJ==0,"spectral-only P accounts");
      } else if(p)Check(l.compressionJ>0&&l.pressureWorkOutJ>0,"P pressure and spatial transport");
      else {
        const double eps=std::log1p(.002);
        const auto& g=*t.first.geometry[0];
        Near(g.faces[0].outwardGridSweptVolumeM3,-1e6*eps,1e-9,"X lower cap outward sweep");
        Near(g.faces[1].outwardGridSweptVolumeM3,2e6*eps,2e-9,"X upper cap outward sweep");
        Near(g.lateralSweptVolumeM3,-1e6*eps,1e-9,"X lateral sweep");
        const auto& c=o->cells[0];
        for(std::size_t k=0;k<4;++k) {
          const long double pressure=c.magneticEnergyJ[0][k]/c.volumeM3;
          Near(t.first.lowerFlux.outwardPressureWorkJ[0][k],-pressure*1e6*eps,1e-24,"X lower cap pressure");
          Near(t.first.upperFlux.outwardPressureWorkJ[0][k],pressure*2e6*eps,1e-24,"X upper cap pressure");
        }
        Check(l.compressionJ==0&&s.account.lowerMagneticJ[0]>0&&s.account.upperMagneticJ[0]==0,"X low-k escape and zero compression");
      }
    }
  }
  std::cout<<"PASS A5 assembled P spectral, P full and X full affine/WKB ledgers\n";
}
void Migration() {
  A::ChronologyDeck d;d.tube.faceLabelsM={0,2e8,4e8};d.movePositions=true;d.traceEvents=true;
  auto origin=Origin(2);A::ChronologyState s;
  // Keep these three probes outside the modeled k band so that the
  // per-cell migration ledger has a separately known zero collision term.
  auto p=Particle(1,false),m=Particle(2,false),q=Particle(3,false);
  Accept(A::InitializeChronology(d,origin,origin,892,{{p,m},{q}},{{1,4e7},{2,2e8-5e3},{3,3e8}},&s));
  A::OuterTransaction t;Accept(A::StartOuter(s,.5,&t));Check(t.first.migration.size()==1,"internal crossing absent");
  Stop(t);Accept(A::FinishOuter(&t,&s));
  const double carried=t.first.migration[0].carriedParticleEnergyJ;
  Check(carried>0&&s.lastLedger[0].migrationJ==carried&&s.lastLedger[1].migrationJ==-carried,"per-cell signed migration");
  Check(s.positionM[2]>2e8&&s.engines[0].particles.size()==1&&s.engines[1].particles.size()==2,"destination ownership");
  // The final material half crosses the upper cap, after a successful
  // collision interval. A partially processed private candidate must leave
  // every public particle coordinate, revision and external account intact.
  auto& last=s.engines.back().particles.back();const auto& particle=last.particle;
  const double v=particle.parallelMomentumKgMPerS*299792458./std::hypot(particle.massKg*299792458.,
      std::hypot(particle.parallelMomentumKgMPerS,particle.perpendicularMomentumKgMPerS));
  s.positionM[last.input.key]=4e8-.375*v;
  auto saved=s;
  Accept(A::StartOuter(s,.5,&t));Stop(t);
  const auto err=A::FinishOuter(&t,&s);
  Check(!err.status.ok()&&t.phase==A::OuterPhase::Rejected&&s.snapshot==saved.snapshot&&s.positionM==saved.positionM&&
    s.account.lastSnapshotIdentity==saved.account.lastSnapshotIdentity&&s.step==saved.step,"exterior-cap transaction did not roll back");
  q.key=m.key;
  auto dup=A::InitializeChronology(d,origin,origin,892,{{p,m},{q}},{{1,4e7},{2,2e8-5e3}},&s);
  Check(!dup.status.ok()&&s.snapshot==saved.snapshot,"duplicate key was accepted");
  // Additional active realization. The A4 projected-debit guard can
  // refuse a prospective rate after the nonuniform wave stage. Preserve
  // this development observation with its original input. At W=2.2659252471425939e-9 J
  // the intended +1.541967642749315474e-28 J change is 0.000373 binary64
  // ulps: W_before==W_after, so A4 refuses its unresolved positive debit.
  // This case is distinct from
  // the kinematically inactive migration-ledger oracle above.
  auto x=Particle(1,true),y=Particle(2,true),z=Particle(3,true);
  A::ChronologyState active;
  Accept(A::InitializeChronology(d,origin,origin,892,{{x,y},{z}},{{1,4e7},{2,2e8-1e5},{3,3e8}},&active));
  A::OuterTransaction trial;
  auto refusal=A::StartOuter(active,.5,&trial);
  if(refusal.status.ok()) {
    while(refusal.status.ok()&&trial.phase==A::OuterPhase::Collision)refusal=A::AdvanceCollision(&trial);
    if(refusal.status.ok())refusal=A::FinishOuter(&trial,&active);
  }
  if(refusal.status.ok()) {
    // Preserve the original second interval too: its rollback test relocates
    // key 3 to 3/4 of a host step from the exterior cap.
    const auto& q3=active.engines.back().particles.back();
    const auto& v3=q3.particle;
    active.positionM[q3.input.key]=4e8-.375*v3.parallelMomentumKgMPerS*299792458./
       std::hypot(v3.massKg*299792458.,std::hypot(v3.parallelMomentumKgMPerS,v3.perpendicularMomentumKgMPerS));
    refusal=A::StartOuter(active,.5,&trial);
    while(refusal.status.ok()&&trial.phase==A::OuterPhase::Collision)refusal=A::AdvanceCollision(&trial);
    if(refusal.status.ok())refusal=A::FinishOuter(&trial,&active);
  }
  Check(refusal.status.code==F::JumpCode::Unresolved&&refusal.stage==E::Stage::RebaseBranch&&refusal.particleKey==1&&
        trial.phase==A::OuterPhase::Rejected&&active.snapshot==trial.before.snapshot,
        "original powered development fixture no longer reports its projected-debit rejection");
  std::cout<<"PASS A5 assembled two-cell face flux, migration receipts and final-half cap rollback\n";
}
// Export the actual long-double operands instead of decimal text rounded to
// binary64. The independent Decimal check evaluates each libm call at 90
// decimal digits on its own exact binary input. Only this development deck
// uses the resulting envelope: A5.9 still needs its nominal ray enclosures.
void DevelopmentLibmOperands() {
  auto s=One(A::MaterialFlow::IncompressibleExtension,false);
  const auto& edges=s.origin->grid.edgesPerM;
  std::cout<<std::hexfloat;
  for(double begin:{0.,2.}) {
    const long double strain=std::log1p(s.deck.tube.ratePerS*2/(1+s.deck.tube.ratePerS*begin));
    const long double threshold=edges.front()*std::exp(strain);
    for(std::size_t k=0;k+1<edges.size();++k) {
      const long double low=edges[k],high=std::min(static_cast<long double>(edges[k+1]),threshold);
      if(high<=low)continue;
      const long double ratio=(high-low)/low,span=std::log1p(ratio),ex=std::expm1(span);
      std::cout<<"log1p "<<ratio<<' '<<span<<'\n'<<"expm1 "<<span<<' '<<ex<<'\n';
    }
  }
}

// Geometry-only readback for the independent freeze. No nominal wave,
// candidate particle, RNG, deadline or scored event is prepared here.
void DeckReadback() {
  std::size_t count=0,steps=0;double width=0,horizon=0,rate=0;
  Check(bool(std::cin>>count>>width)&&count>0&&count<=16,"invalid input readback count");
  W::CenteredLogGrid raw;raw.logWidth=width;raw.centersPerM.resize(count);
  for(auto& c:raw.centersPerM)Check(bool(std::cin>>c),"missing input readback center");
  const auto g=W::ResolveCenteredLogGrid(raw);Check(g.status.ok(),g.status.message);
  std::cout<<std::hexfloat;
  for(const auto edge:g.grid.edgesPerM)std::cout<<"edge "<<edge<<'\n';
  Check(bool(std::cin>>steps>>horizon>>rate)&&steps<=16,"invalid input readback interval");
  if(steps==0)return;
  // Geometry is independent of the spectral bins. Evaluate only F, its
  // flux-frozen field, and the public WKB strain on eight candidate cuts.
  const auto origin=Origin(1);A::TubeDeck tube;tube.flow=A::MaterialFlow::IncompressibleExtension;
  tube.ratePerS=rate;tube.faceLabelsM={2e8,4e8};double begin=0;
  const double dt=horizon/steps;
  for(std::size_t j=0;j<steps;++j) {
    const double mid=begin+dt/2,end=begin+dt;
    for(const double stop:{mid,end}) {
      W::Snapshot before=*origin;before.epochS=begin;
      before.cells[0].meanMagneticFieldT*=1+rate*begin;
      const auto geo=A::PrepareGeometry(tube,*origin,before,stop);
      Check(geo.status.ok(),geo.status.message);
      std::cout<<"cut "<<begin<<' '<<stop<<' '<<stop-begin<<' '<<geo.tube.cells[0].integratedVelocityGradient[0]<<'\n';
      begin=stop;
    }
  }
}

}
int RunChronologyL1X();
int RunChronologyX1();
int main(int argc,char** argv){try{if(argc==2&&std::string(argv[1])=="--l1x")return RunChronologyL1X();
  if(argc==2&&std::string(argv[1])=="--x1")return RunChronologyX1();
if(argc==2&&std::string(argv[1])=="--deck-operands"){DeckReadback();return 0;}
  if(argc==2&&std::string(argv[1])=="--libm-operands"){DevelopmentLibmOperands();return 0;}
  SingleBin();BoundaryAndReplay();Waves();Migration();return 0;}
  catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
