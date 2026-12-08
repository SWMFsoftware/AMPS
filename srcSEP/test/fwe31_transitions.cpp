// FWE31 §§5,6,8. Static material, one positive-k bin, plasma-frame SI.
// An identity wave operator is the spectral stage with H=0, for which
// W(t+h)=W(t) exp(-Hh)=W(t). For refill we use the unsuppressed spatial
// transport; its incoming characteristic supplies v_A dt W_reservoir/L.
#include "fwe31_image.h"
#include "fwe29_supply_reference.h"
#include "sep_a5_g4_deck.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace E=F::A4;
namespace W=A::PW;
namespace S=Fwe29SupplyReference;
struct SetupError:std::runtime_error { using runtime_error::runtime_error; };
void Setup(bool ok,const std::string& why) {if(!ok)throw SetupError(why);}
void Check(bool ok,const std::string& why) {if(!ok)throw std::runtime_error(why);}
void Accept(const E::Outcome& e) { Check(e.status.ok(),e.status.message); }
void End(A::OuterTransaction& t) {
  while(t.phase==A::OuterPhase::Collision)Accept(A::AdvanceCollision(&t));
}
A::ChronologyState Fixture(std::uint64_t seed,bool supply,bool empty,bool two=true,bool narrowStop=false) {
  W::Initialization in;
  in.grid.centersPerM={std::sqrt(S::kLow*S::kHigh)};in.grid.logWidth=std::log(S::kHigh/S::kLow);
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.initializerProvenance=in.configurationFingerprint=in.backgroundIdentity="FWE31 static transition";
  in.plus.provenance=in.minus.provenance="right polarized one-branch proton slab";
  in.geometryGeneration=1;in.vacuumPermeabilityHPerM=S::permeability;
  W::InitialCell c;c.volumeM3=S::v;c.meanMagneticFieldT=S::b;
  c.massDensityKgM3=std::pow(S::b/S::va,2)/S::permeability;
  // Half a single proton-marker quantum admits a resolved depletion event;
  // the independent time/order oracle needs only its exactly cleared store.
  // An initially empty cell in (a) must re-arm *both* tied readers:
  // v_A*(2 s)/L = 0.004 of a 1024 W0 reservoir enters on the first
  // half step, leaving enough for either direction of both draws.
  c.ePlusJ=empty?1024*S::w0:(supply?S::w0/8:S::w0);
  c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance=in.initializerProvenance;
  in.cells={c};
  auto init=W::PrepareInitialization(in);
  Setup(init.status.ok(),init.status.message);
  auto start=init.snapshot;
  if(empty) {
    auto cells=start->cells;cells[0].magneticEnergyJ[1][0]=0;
    W::EvolutionMetadata m;m.geometryGeneration=1;m.backgroundIdentity=start->backgroundIdentity;
    m.operationProvenance="FWE31 empty A4 bin restored at time zero";
    auto emptyStart=W::PrepareEvolutionCandidate(*start,cells,m);
    Setup(emptyStart.status.ok(),emptyStart.status.message);start=emptyStart.snapshot;
  }
  A::ChronologyDeck d;d.tube.faceLabelsM={0,S::length};d.traceEvents=true;
  if(!supply){d.tube.flow=A::MaterialFlow::PerpendicularExpansion;d.tube.spectralOnly=true;d.exactPerpendicularParticleMap=true;}
  E::ParticleInput p;p.key=3;p.weight=1e6;p.maximumPitchStep=1./32;p.enabled[1]=false;
  p.particle.massKg=S::proton;p.particle.chargeC=S::charge;
  p.particle.parallelMomentumKgMPerS=G4Physical::Single_initial_p_parallel_perp_kg_m_s[0];
  p.particle.perpendicularMomentumKgMPerS=G4Physical::Single_initial_p_parallel_perp_kg_m_s[1];
  p.stops[0].lowerStops=true;p.stops[0].lowerWavePitch=.25;
  p.stops[0].upperStops=true;p.stops[0].upperWavePitch=.75;
  if(narrowStop) {
    // Prepare a geometrically narrow, initially dark minus-branch aperture.
    // For an interior nearest-neighbour stencil Q scales as D/(delta zeta)^2.
    // A width of 2^-34 on EACH side therefore makes the plus branch's
    // ordinary positive transition inaccessible on the combined 53-bit
    // random grid once otherwise comparable minus-branch power is admitted.
    // The two branches in isolation have well-separated positive marks.
    auto view=W::CollisionView(*start,0);
    Setup(view.status.ok(),view.status.message);
    auto orbit=E::RC::PrepareOrbit(view.spectrum,E::RC::Branch::AgainstB,p.particle);
    Setup(orbit.status.ok(),orbit.status.message);
    p.enabled[1]=true;
    const double mid=orbit.orbit.initialWavePitch, half=std::ldexp(1.,-34);
    p.stops[1].lowerStops=p.stops[1].upperStops=true;
    p.stops[1].lowerWavePitch=mid-half;p.stops[1].upperWavePitch=mid+half;
  }
  auto q=p;q.key=17;
  A::ChronologyState s;
  const std::vector<E::ParticleInput> population=two?std::vector<E::ParticleInput>{p,q}:std::vector<E::ParticleInput>{p};
  A::InitialChronologyImage initial;
  const auto account=A::WKB::BeginExternalAccount(*init.snapshot);
  Setup(account.status.ok(),account.status.message);
  initial.account=account.account;initial.account.lastSnapshotIdentity=start->identity;
  initial.budgets.resize(1);
  for(unsigned a=0;a<4;++a)initial.budgets[0][a].emplace_back(start->cells[0].magneticEnergyJ[a][0]);
  if(!supply)initial.budgets[0][1][0].loJ=S::tail;
  const auto made=A::InitializeChronology(d,init.snapshot,start,seed,{population},{},&s,&initial);
  Setup(made.status.ok(),made.status.message);
  return s;
}
void Clocks(A::ChronologyState& s,bool due,long double seconds) {
  for(auto& p:s.engines[0].particles) {
    auto c=p.clock;
    c.armed=true;c.anchorTimeS=s.engines[0].nowS;c.ratePerS=p.totalRatePerS;
    c.due=due;c.paused=c.ratePerS==0;
    c.anchorOpticalDepth=due?0:seconds*c.ratePerS;
    c.deadlineS=due?c.anchorTimeS:c.anchorTimeS+seconds;
    Setup(E::SetFixtureClock(&s.engines[0],p.input.key,c),"cannot prescribe clock");
  }
}
void OneUlp(E::RC::Spectrum&,std::vector<E::ParticleUpdate>& p) {
  p[0].parallelMomentumKgMPerS=std::nextafter(p[0].parallelMomentumKgMPerS,INFINITY);
}
void CrossStop(E::RC::Spectrum&,std::vector<E::ParticleUpdate>& p) {p.back().parallelMomentumKgMPerS=1e-19;}
void BadAuthority(E::RC::Spectrum& s,std::vector<E::ParticleUpdate>&) {s.domain.authority=E::RC::DomainAuthority::Unspecified;}
void NoSource(E::RC::Spectrum& s,std::vector<E::ParticleUpdate>&) {s.domain.provenance.clear();}
void Weak(E::RC::Spectrum& s,std::vector<E::ParticleUpdate>&) {
  s.magneticEnergyJ[3][0]=S::w0;
}
void Identity(std::uint64_t seed,std::ostream& out) {
  auto s=Fixture(seed,false,false);
  // Force a non-boundary event on the first cut. The guard below checks
  // every subsequent free deadline before using the closed A4 comparator.
  Clocks(s,false,.125L);
  auto reference=s.engines[0];reference.hasValidityInterval=false;
  unsigned events=0;
  E::Ledger total;
  for(unsigned i=1;i<=4;++i) {
    const long double cut=i*.25L;
    A::OuterTransaction t;Accept(A::StartOuter(s,.25,&t));
    if(i==1)Check(t.candidate.engines[0].budgets[1][0].loJ==S::tail&&t.first.rebase[0].discarded[1].empty(),
                  "initial no-op lost a nonzero unprojected tail");
    End(t);Accept(A::FinishOuter(&t,&s));
    Check(!t.first.rebase[0].reseeded&&!t.second.rebase[0].reseeded,"identity unexpectedly changed physics");
    const auto& handed=t.second.rebase[0].closedSubstep;
    total.particleEnergyChangeJ+=handed.particleEnergyChangeJ;
    total.totalEnergyResidualJ+=handed.totalEnergyResidualJ;
    total.energyBoundJ+=handed.energyBoundJ;
    total.particleParallelMomentumChangeKgMPerS+=handed.particleParallelMomentumChangeKgMPerS;
    total.canonicalPseudomomentumResidualKgMPerS+=handed.canonicalPseudomomentumResidualKgMPerS;
    total.backgroundParallelReceiptKgMPerS+=handed.backgroundParallelReceiptKgMPerS;
    total.pseudomomentumBoundKgMPerS+=handed.pseudomomentumBoundKgMPerS;
    for(std::size_t b=0;b<2;++b) {
      total.magneticChangeJ[b]+=handed.magneticChangeJ[b];
      total.projectedMagneticChangeJ[b]+=handed.projectedMagneticChangeJ[b];
      total.branchResidualJ[b]+=handed.branchResidualJ[b];
      total.branchBoundJ[b]+=handed.branchBoundJ[b];
    }
    std::size_t pos=0;
    while(true) {
      for(const auto& p:reference.particles)
        Setup(p.clock.paused||!p.clock.armed||p.clock.deadlineS!=cut,"closed A4 comparison has a tie exactly at the cut");
      const auto e=E::Advance(&reference,cut);Accept(e);
      if(!e.jumped)break;
      Check(pos<t.trace.size()&&t.trace[pos].key==e.particleKey&&t.trace[pos].mark==e.mark&&t.trace[pos].timeS==e.timeS,
            "identity path time, mark, or key differs from closed A4");
      ++pos;++events;
    }
    Check(pos==t.trace.size()&&s.lastLedger[0].discardJ==0,"identity booked discard or lost event");
    // The collision history is identical. Only the outer validity and
    // revision handoff envelope are added by A5, and its ledger was closed.
    auto comparison=reference;const auto& observed=s.engines[0];
    comparison.spectrum.epochS=observed.spectrum.epochS;comparison.spectrum.generation=observed.spectrum.generation;
    comparison.spectrum.identity=observed.spectrum.identity;
    comparison.hasValidityInterval=observed.hasValidityInterval;comparison.validFromS=observed.validFromS;
    comparison.validUntilS=observed.validUntilS;comparison.ledger=E::Ledger();
    Check(Fwe31CellImage(comparison)==Fwe31CellImage(observed),"identity collision image differs from uninterrupted A4");
    Check(std::fabs(total.particleEnergyChangeJ-reference.ledger.particleEnergyChangeJ)<=total.energyBoundJ&&
      std::fabs(total.totalEnergyResidualJ-reference.ledger.totalEnergyResidualJ)<=total.energyBoundJ,"cumulative collision energy differs");
    const auto& cumulative=reference.ledger;
    Check(std::fabs(total.particleParallelMomentumChangeKgMPerS-cumulative.particleParallelMomentumChangeKgMPerS)<=total.pseudomomentumBoundKgMPerS&&
        std::fabs(total.canonicalPseudomomentumResidualKgMPerS-cumulative.canonicalPseudomomentumResidualKgMPerS)<=total.pseudomomentumBoundKgMPerS&&
        std::fabs(total.backgroundParallelReceiptKgMPerS-cumulative.backgroundParallelReceiptKgMPerS)<=total.pseudomomentumBoundKgMPerS,
        "cumulative parallel impulse differs");
    for(std::size_t b=0;b<2;++b)Check(
        2*std::fabs(total.magneticChangeJ[b]-cumulative.magneticChangeJ[b])<=total.energyBoundJ&&
        2*std::fabs(total.projectedMagneticChangeJ[b]-cumulative.projectedMagneticChangeJ[b])<=total.energyBoundJ&&
        std::fabs(total.branchResidualJ[b]-cumulative.branchResidualJ[b])<=total.branchBoundJ[b],
        "cumulative branch energy differs");
    out<<"identity,"<<i<<','<<events<<','<<observed.nowS<<','<<observed.budgets[1][0].loJ<<'\n';
  }
  Check(events>0,"empty identity event history");
  auto plus=Fixture(seed,false,false);Clocks(plus,false,4);
  A::OuterTransaction t;Accept(A::StartOuter(plus,.25,&t));End(t);
  const auto old=plus.engines[0].particles.front();
  const auto finish=A::FinishOuterWithRebaseProbe(&t,&plus,nullptr,OneUlp);
  // Inspect the actual rebase receipt before any downstream ledger refusal
  // can conceal which map was taken by the one-ULP control.
  const auto& p=t.candidate.engines[0].particles.front();
  Check(t.second.rebase[0].reseeded&&p.particle.parallelMomentumKgMPerS==std::nextafter(old.particle.parallelMomentumKgMPerS,INFINITY)
        &&p.branchPreparations[0]>old.branchPreparations[0],"one-ulp momentum skipped orbit rebuild");
  Accept(finish);
  out<<"one-ulp,1,"<<old.branchPreparations[0]<<','<<p.branchPreparations[0]<<",0\n";
}
void Rollback(std::uint64_t seed,std::ostream& out) {
  const std::array<A::RebaseInputProbe,4> bad{{CrossStop,BadAuthority,NoSource,Weak}};
  const std::array<const char*,4> names{{"stop","authority","provenance","weak"}};
  for(unsigned i=0;i<bad.size();++i) {
    auto s=Fixture(seed,false,false,true,i==3);Clocks(s,false,4);
    const auto image=Fwe31StateImage(s);
    A::OuterTransaction t;Accept(A::StartOuter(s,.25,&t));End(t);
    const auto candidateBefore=Fwe31CellImage(t.candidate.engines[0]);
    const auto e=A::FinishOuterWithRebaseProbe(&t,&s,nullptr,bad[i]);
    Check(e.status.code==(i==3?F::JumpCode::Unresolved:F::JumpCode::InvalidInput)&&
      ((i==0&&e.particleKey==17)||(i==3&&e.particleKey==3)||i==1||i==2),
      std::string(names[i])+" wrong typed source: "+e.status.message+" key="+std::to_string(e.particleKey));
    if(i==3)Check(e.status.message.find("keyed RNG grid")!=std::string::npos,
      "weak mark control refused at another guard: "+e.status.message);
    // Rebase itself has a transaction contract independently of the
    // outer rollback. A partial update on a private cell can leave the
    // public state intact and would escape a public-state-only test.
    Check(Fwe31CellImage(t.candidate.engines[0])==candidateBefore,
          "rejected rebase partially committed its private cell");
    Check(t.phase==A::OuterPhase::Rejected&&image==Fwe31StateImage(s)&&image==Fwe31StateImage(t.before),
          "material refusal changed the public checkpoint");
    out<<names[i]<<",1,"<<e.particleKey<<','<<static_cast<int>(e.stage)<<','<<e.status.message<<'\n';
  }
}
void Refill(std::uint64_t seed,bool beforeFirst,std::ostream& out) {
  auto s=Fixture(seed,true,beforeFirst);
  Clocks(s,true,0);
  A::OuterTransaction t;Accept(A::StartOuter(s,4,&t));
  if(beforeFirst) {
    Check(t.candidate.engines[0].budgets[1][0].hiJ>0&&t.first.rebase[0].reseeded,"first half did not refill");
    for(const auto& p:t.candidate.engines[0].particles)
      Check(p.clock.due&&!p.clock.paused&&p.clock.anchorOpticalDepth==0&&p.clock.deadlineS==0,
            "initial refill lost an overdue clock");
  } else {
    const auto e=A::ForceCollision(&t,0,3,E::Mark::PlusPlus);Accept(e);
    const auto& waiting=t.candidate.engines[0].particles.at(1).clock;
    Check(e.transfer.depletion&&t.candidate.engines[0].budgets[1][0].hiJ==0&&waiting.paused&&waiting.due,
          "second-half fixture did not drain and pause waiting reader");
    End(t);Accept(A::FinishOuter(&t,&s));
    Check(s.engines[0].particles.at(1).clock.due&&!s.engines[0].particles.at(1).clock.paused&&
      s.engines[0].particles.at(1).clock.deadlineS==4&&t.second.rebase[0].reseeded,"final rebase failed to rearm");
    auto restored=s;
    Accept(A::StartOuter(s,4,&t));A::OuterTransaction copy;Accept(A::StartOuter(restored,4,&copy));
    const auto first=A::AdvanceCollision(&t);Accept(first);
    const auto replay=A::AdvanceCollision(&copy);Accept(replay);
    Check(first.jumped&&first.particleKey==17&&first.timeS==4&&replay.mark==first.mark,"refill due key missed the next cut");
    End(t);End(copy);Accept(A::FinishOuter(&t,&s));Accept(A::FinishOuter(&copy,&restored));
    Check(Fwe31StateImage(s)==Fwe31StateImage(restored)&&Fwe31TraceImage(t)==Fwe31TraceImage(copy),"restored second refill diverged");
    out<<"refill-final,1,"<<first.particleKey<<','<<first.timeS<<','<<static_cast<int>(first.mark)<<'\n';
    return;
  }
  auto copy=t;auto other=s;const auto first=A::AdvanceCollision(&t);Accept(first);
  Check(first.jumped&&first.particleKey==3&&first.timeS==0,"restored empty-bin reader missed the opening cut");
  const auto next=A::AdvanceCollision(&t);Accept(next);
  Check(next.jumped&&next.particleKey==17&&next.timeS==0,"second rearmed reader did not fire in key order");
  End(t);End(copy);Accept(A::FinishOuter(&t,&s));Accept(A::FinishOuter(&copy,&other));
  Check(Fwe31StateImage(s)==Fwe31StateImage(other)&&Fwe31TraceImage(t)==Fwe31TraceImage(copy),"restored first refill diverged");
  out<<"refill-first,1,"<<first.particleKey<<','<<first.timeS<<','<<static_cast<int>(first.mark)<<'\n';
}
}
int RunFwe31Transitions(std::uint64_t seed,const std::string& directory) {
  try {
    std::ofstream out(directory+"/FWE31-transitions.csv");
    Setup(bool(out),"cannot open transitions receipt");
    out<<std::hexfloat<<std::setprecision(std::numeric_limits<long double>::max_digits10)
       <<"case,cut,key_or_events,time_or_stage,detail\n";
    Identity(seed,out);Rollback(seed,out);Refill(seed,true,out);Refill(seed,false,out);
    out.close();Setup(bool(out),"cannot finish transitions receipt");return 0;
  } catch(const SetupError& e){std::cerr<<"ERROR FWE31 transitions "<<e.what()<<'\n';return 2;}
    catch(const std::exception& e){std::cerr<<"FAIL FWE31 transitions "<<e.what()<<'\n';return 1;}
}
