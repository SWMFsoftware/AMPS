// Read only frozen scalar inputs on stdin, and emit measured SI values.
// The Python comparator owns fixture hashes, score coordinates and limits.
// This probe has no access to reference outcome values or probability cuts.
#include "sep_a5_chronology.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace E=F::A4;
namespace W=A::PW;
namespace {
void Require(bool ok,const std::string& text) {if(!ok)throw std::runtime_error(text);}
void Setup(bool ok,const std::string& text) {if(!ok)throw std::invalid_argument(text);}
void Good(const E::Outcome& x) {Require(x.status.ok(),x.status.message+" at key "+std::to_string(x.particleKey));}
using Table=std::map<std::string,long double>;
const E::ParticleState& Find(const A::ChronologyState& s,std::uint64_t key) {
  for(const auto& cell:s.engines)for(const auto& p:cell.particles)if(p.input.key==key)return p;
  throw std::runtime_error("missing observed X1 key");
}
double Peek(const A::ChronologyState& s,std::uint64_t key) {
  const auto& p=Find(s,key);
  SEP::Transport::KeyedRandomStream rng(s.engines.front().seed,key,E::OperatorId,p.eventIndex);
  auto valid=rng.RestoreState(p.random);Require(valid.ok(),valid.message);
  return rng.UniformOpen01();
}
void CheckMigrationState(const E::ParticleState& a,const E::ParticleState& b,
                        const A::MigrationReceipt& receipt) {
  // The cut changes the waiting rate and its anchor, but never draws or
  // resets a stopped orbit. Compare the source image to the recorded
  // crossing and the first available post-Rebase destination image.
  Require(receipt.key==a.input.key&&b.input.key==a.input.key&&
      a.eventIndex==b.eventIndex&&a.streamKey==b.streamKey&&
      a.random.schema==b.random.schema&&a.random.keyIdentity==b.random.keyIdentity&&
      a.random.integerState==b.random.integerState&&a.random.hasSpareNormal==b.random.hasSpareNormal&&
      a.random.spareNormal==b.random.spareNormal,"migration changed event index or consumed a draw");
  for(unsigned branch=0;branch<2;++branch)
    Require((a.branches[branch].activity==E::BranchActivity::Stopped)==
        (b.branches[branch].activity==E::BranchActivity::Stopped),"migration changed an absorbing branch latch");
}
void Observe(const A::OuterTransaction& t,const E::Outcome& fired,Table& observed,const Table& pre) {
  const auto& row=t.trace.back();const auto& state=t.candidate;
  const auto prefix="event/"+std::to_string(t.trace.size()-1)+"/";
  observed[prefix+"key"]=row.key;observed[prefix+"index"]=row.eventIndex;observed[prefix+"mark"]=static_cast<int>(row.mark);
  observed[prefix+"cell"]=row.cell;observed[prefix+"component"]=row.component;observed[prefix+"bin"]=row.bin;
  observed[prefix+"time_s"]=row.timeS;observed[prefix+"new_depth"]=row.rearmed.anchorOpticalDepth;
  const auto who=std::to_string(fired.particleKey)+"/";
  observed[prefix+"uniform"]=pre.at(who+"uniform");
  for(int k=0;k<=4;++k)observed[prefix+"cdf/"+std::to_string(k)]=pre.at(who+std::to_string(k));
  observed[prefix+"waiting/count"]=row.rerated.size();
  for(std::size_t j=0;j<row.rerated.size();++j)observed[prefix+"waiting/"+std::to_string(j)]=row.rerated[j].key;
  for(std::size_t i=0;i<state.engines.size();++i) {
    const auto& cell=state.engines[i];
    for(std::size_t a=0;a<4;++a) {
      double projected=0;auto ok=F::ProjectSharedBudget(cell.budgets[a][0],&projected);Require(ok.ok(),ok.message);
      if(i==row.cell)Require(row.magneticJ[a][0]==projected,"event wave observer lost its immediate projection");
      if(a%2)observed[prefix+"magnetic_J/"+std::to_string(i)+"/"+std::to_string(a/2)]=projected;
      else Require(projected==0,"X1 populated the inactive helicity");
    }
    for(const auto& p:cell.particles) {
      const auto field=prefix+"reader/"+std::to_string(p.input.key)+"/";
      observed[field+"rate_per_s"]=p.totalRatePerS;
      for(std::size_t j=0;j<4;++j)observed[field+std::to_string(j)]=p.ratesPerS[j];
    }
  }
}
Table BeforeEvent(const A::ChronologyState& s) {
  Table r;
  for(const auto& cell:s.engines)for(const auto& p:cell.particles) {
    auto id=std::to_string(p.input.key)+"/";r[id+"uniform"]=Peek(s,p.input.key);r[id+"0"]=0;
    long double total=0;
    for(std::size_t j=0;j<4;++j){total+=p.ratesPerS[j];r[id+std::to_string(j+1)]=total/p.totalRatePerS;}
  }
  return r;
}
void CheckRollback(const A::ChronologyState& a,const A::ChronologyState& b) {
  Require(a.snapshot==b.snapshot&&a.origin==b.origin&&a.positionM==b.positionM&&a.step==b.step&&
      a.lower.identity==b.lower.identity&&a.upper.identity==b.upper.identity&&
      a.account.originSnapshotIdentity==b.account.originSnapshotIdentity&&a.account.lastSnapshotIdentity==b.account.lastSnapshotIdentity,
      "rejected transaction changed public snapshot, coordinate or account binding");
  for(std::size_t h=0;h<4;++h) {
    Require(a.account.lowerMagneticExact[h].words==b.account.lowerMagneticExact[h].words&&
        a.account.upperMagneticExact[h].words==b.account.upperMagneticExact[h].words&&
        a.account.lowerActionExact[h].words==b.account.lowerActionExact[h].words&&
        a.account.upperActionExact[h].words==b.account.upperActionExact[h].words,
        "rejected transaction changed an exact energy or action accumulator");
  }
  for(std::size_t i=0;i<a.engines.size();++i) {
    const auto& left=a.engines[i];const auto& right=b.engines[i];
    Require(left.nowS==right.nowS&&left.validFromS==right.validFromS&&left.validUntilS==right.validUntilS&&
      left.particles.size()==right.particles.size()&&left.readers==right.readers&&left.spectrum.identity==right.spectrum.identity&&
      left.spectrum.magneticEnergyJ==right.spectrum.magneticEnergyJ&&left.departuresSinceRebase==right.departuresSinceRebase,
      "rejected transaction changed engine cut, projected bins, ownership or reader index");
    for(std::size_t h=0;h<4;++h)for(std::size_t j=0;j<left.budgets[h].size();++j) {
      auto x=left.budgets[h][j],y=right.budgets[h][j];
      Require(x.hiJ==y.hiJ&&x.loJ==y.loJ&&x.errorJ==y.errorJ,"rejected transaction changed a budget limb");
    }
    for(std::size_t j=0;j<left.particles.size();++j) {
      const auto& x=left.particles[j];const auto& y=right.particles[j];
      const auto& c=x.clock;const auto& d=y.clock;
      Require(x.input.key==y.input.key&&x.particle.parallelMomentumKgMPerS==y.particle.parallelMomentumKgMPerS&&
        x.particle.perpendicularMomentumKgMPerS==y.particle.perpendicularMomentumKgMPerS&&
        x.ratesPerS==y.ratesPerS&&x.totalRatePerS==y.totalRatePerS&&x.eventIndex==y.eventIndex&&
        x.branchPreparations==y.branchPreparations&&x.arrivalNeedsPreparation==y.arrivalNeedsPreparation&&
        x.random.keyIdentity==y.random.keyIdentity&&x.random.integerState==y.random.integerState&&
        x.random.hasSpareNormal==y.random.hasSpareNormal&&x.random.spareNormal==y.random.spareNormal&&
        c.anchorTimeS==d.anchorTimeS&&c.anchorOpticalDepth==d.anchorOpticalDepth&&c.ratePerS==d.ratePerS&&
        c.deadlineS==d.deadlineS&&c.armed==d.armed&&c.paused==d.paused&&c.due==d.due,
        "rejected transaction changed an authoritative momentum, mark rate, random stream or clock");
      for(std::size_t branch=0;branch<2;++branch)Require(x.branches[branch].activity==y.branches[branch].activity&&
        x.branches[branch].wavePitch==y.branches[branch].wavePitch&&x.branches[branch].readBins==y.branches[branch].readBins,
        "rejected transaction changed orbital phase, stop latch or cached dependency list");
    }
  }
}
void Account(const A::MaterialReceipt& r,int step,Table& audits) {
  const auto prefix="ledger/"+std::to_string(step)+"/";
  for(int i=0;i<2;++i) {
    long double net=0;
    for(std::size_t a=0;a<4;++a)net+=2.L*(r.signedFaceMagneticJ[i+1][a][0]-r.signedFaceMagneticJ[i][a][0]);
    audits[prefix+"wave_cell_"+std::to_string(i)]=net;
  }
  long double exterior=0;
  for(const auto& w:r.wave)exterior+=2.L*(w.spatialOutgoingMagneticJ-w.spatialIncomingMagneticJ);
  audits[prefix+"exterior"]=exterior;
}
}
int RunChronologyX1(std::istream& inData,std::ostream& out,
    void (*completeRollback)(const A::ChronologyState&,const A::ChronologyState&),
    void (*fixedDestination)(const A::ChronologyState&,Table&)) {
  std::uint64_t seed;double center,width;
  Setup(bool(inData>>seed>>center>>width),"incomplete X1 grid binding");
  W::Initialization in;in.grid.centersPerM={center};in.grid.logWidth=width;
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="X1 protons positive wave-frame pitch; right helicity";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint="X1 finite-quantum two-cell validation study";
  in.vacuumPermeabilityHPerM=1.256637062e-6;in.geometryGeneration=1;
  for(int i=0;i<2;++i) {
    W::InitialCell c;c.segment=i;c.volumeM3=1e6;c.meanMagneticFieldT=5e-9;
    c.massDensityKgM3=std::pow(c.meanMagneticFieldT/4e5,2)/in.vacuumPermeabilityHPerM;
    Setup(bool(inData>>c.ePlusJ>>c.eMinusJ),"missing X1 initial branch energies");
    c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance=in.initializerProvenance;
    in.cells.push_back(c);
  }
  auto origin=W::PrepareInitialization(in);Setup(origin.status.ok(),origin.status.message);
  std::vector<std::vector<E::ParticleInput>> particles(2);
  for(unsigned key=1;key<=4;++key) {
    E::ParticleInput p;p.key=key;p.weight=1e6;p.maximumPitchStep=1./32;
    p.particle.massKg=1.67262192369e-27;p.particle.chargeC=1.602176634e-19;
    Setup(bool(inData>>p.particle.parallelMomentumKgMPerS>>p.particle.perpendicularMomentumKgMPerS),"missing X1 phase");
    particles[key==3?1:0].push_back(p);
  }
  constexpr double L=4e7;
  A::ChronologyDeck d;d.movePositions=true;d.traceEvents=true;d.tube.faceLabelsM={0,L,2*L};
  A::ChronologyState state;
  Good(A::InitializeChronology(d,origin.snapshot,origin.snapshot,seed,particles,
          {{1,.7*L},{2,.2*L},{3,1.2*L},{4,.9*L}},&state));
  for(auto& cell:state.engines)for(const auto& p:cell.particles) {
    auto c=p.clock;c.anchorOpticalDepth=1;c.deadlineS=1/c.ratePerS;
    Require(E::SetFixtureClock(&cell,p.input.key,c),"unable to set the explicit X1 unit-depth clocks");
  }
  Table measured,audits;const double initialUniform=Peek(state,1);
  if(fixedDestination)fixedDestination(state,audits);
  for(unsigned step=0;step<3;++step) {
    const auto saved=state;A::OuterTransaction t;Good(A::StartOuter(state,2,&t));
    if(step==0) {
      Account(t.first,0,audits);Require(t.first.migration.size()==1&&t.first.migration[0].key==4,"first migrant missing");
      const auto& m2=Find(t.candidate,4);
      CheckMigrationState(Find(state,4),m2,t.first.migration[0]);
      audits["migration/4/destination_rate"]=m2.totalRatePerS;audits["migration/4/deadline"]=m2.clock.deadlineS;
      for(unsigned j=0;j<4;++j)audits["migration/4/rate/"+std::to_string(j)]=m2.ratesPerS[j];
      audits["migration/4/source_rate"]=Find(state,4).totalRatePerS;
      audits["migration/4/residual"]=t.first.migration[0].residualOpticalDepth;
      audits["migration/1/source_rate"]=Find(t.candidate,1).totalRatePerS;
    }
    if(step==1) {
      // Force only on the fork. An explicit mark consumes no uniform.
      // Compare the migrant's next raw draw and next optical depth with
      // an otherwise identical keyed stream that has never left a cell.
      auto fork=t;const auto& resident=Find(state,1);
      Require(Peek(fork.candidate,1)==initialUniform&&resident.eventIndex==0,"migration advanced the RNG");
      const double old=fork.candidate.engines[1].spectrum.magneticEnergyJ[1][0];
      const auto forced=A::ForceCollision(&fork,1,1,E::Mark::PlusPlus);Good(forced);
      const auto& changed=fork.trace.back();
      SEP::Transport::KeyedRandomStream stream(seed,1,E::OperatorId,1);
      const auto depth=-std::log(static_cast<long double>(stream.UniformOpen01()));
      Require(changed.rearmed.anchorOpticalDepth==depth&&changed.magneticJ[1][0]<old&&
          fork.candidate.engines[0].spectrum.magneticEnergyJ==t.candidate.engines[0].spectrum.magneticEnergyJ,
          "forced migrant did not pay only destination bin or preserve keyed next depth");
      audits["migration/1/forced_debit"]=old-changed.magneticJ[1][0];
      const auto& mapped=Find(fork.candidate,1).particle;
      audits["migration/1/forced_parallel"]=mapped.parallelMomentumKgMPerS;
      audits["migration/1/forced_perpendicular"]=mapped.perpendicularMomentumKgMPerS;
    }
    while(t.phase==A::OuterPhase::Collision) {
      const auto pre=BeforeEvent(t.candidate);
      const auto event=A::AdvanceCollision(&t);Good(event);
      if(event.jumped){Require(step==2,"unexpected firing before four seconds");Observe(t,event,measured,pre);}
    }
    if(step<2) {
      Good(A::FinishOuter(&t,&state));
      Account(t.second,2*step+1,audits);if(step==1)Account(t.first,2*step,audits);
      if(step==0) {
        Require(t.second.migration.size()==1&&t.second.migration[0].key==1,"second migrant missing");
        const auto& m=Find(state,1);
        CheckMigrationState(Find(saved,1),m,t.second.migration[0]);
        audits["migration/1/destination_rate"]=m.totalRatePerS;audits["migration/1/deadline"]=m.clock.deadlineS;
        for(unsigned j=0;j<4;++j)audits["migration/1/rate/"+std::to_string(j)]=m.ratesPerS[j];
        audits["migration/1/residual"]=t.second.migration[0].residualOpticalDepth;
      }
      for(std::size_t i=0;i<2;++i) {
        auto l=state.lastLedger[i];
        audits["outer/"+std::to_string(step)+"/"+std::to_string(i)+"/residual"]=l.residualJ;
        audits["outer/"+std::to_string(step)+"/"+std::to_string(i)+"/bound"]=l.boundJ;
        audits["outer/"+std::to_string(step)+"/"+std::to_string(i)+"/migration"]=l.migrationJ;
      }
    } else {
      measured["count"]=t.trace.size();for(auto v:t.endDepth)measured["depth/"+std::to_string(v.first)]=v.second;
      const auto p=Find(t.candidate,4).particle;
      const auto material=A::MapMaterialHalfStep(p,A::MaterialFlow::Static,0,5,1,299792458.);
      Require(material.status.ok(),material.status.message);
      measured["m2_position_over_L"]=(t.candidate.positionM.at(4)+material.displacementM)/L;
      const auto err=A::FinishOuter(&t,&state);
      Require(err.status.code==F::JumpCode::InvalidInput&&err.particleKey==4&&t.phase==A::OuterPhase::Rejected&&
          state.step==saved.step&&state.snapshot==saved.snapshot&&state.positionM==saved.positionM&&
          state.account.lastSnapshotIdentity==saved.account.lastSnapshotIdentity,"expected X1 postcollision rollback failed");
      CheckRollback(state,saved);
      if(completeRollback)completeRollback(state,saved);
    }
  }
  out<<std::setprecision(std::numeric_limits<long double>::max_digits10);
  for(const auto& r:measured)out<<"event_trace "<<r.first<<' '<<r.second<<'\n';
  for(const auto& r:audits)out<<"audit "<<r.first<<' '<<r.second<<'\n';
  return 0;
}

int RunChronologyX1(){return RunChronologyX1(std::cin,std::cout,nullptr,nullptr);}
