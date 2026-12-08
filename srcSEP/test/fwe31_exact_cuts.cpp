// FWE31 item 9: a prescribed equality on the plasma-time cut is owned by
// the next interval. All collision calls below run the normal A5/A4 path.
#include "fwe31_cases.h"
#include "fwe31_image.h"
#include "fwe29_supply_reference.h"
#include "../util/sep_finite_wave_a5_simulator.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace E=F::A4;
namespace W=A::PW;
namespace S=F::A5Simulator;
namespace R=Fwe29SupplyReference;
namespace {
constexpr double Dt=0.25; // Exactly representable host time; three steps in static S.
void Check(bool good,const char* why) {if(!good)throw std::runtime_error(std::string("FWE31 exact cuts: ")+why);}
void Good(const E::Outcome& o) {if(!o.status.ok())throw std::runtime_error("FWE31 exact cuts: "+o.status.message);}
void Close(A::OuterTransaction& t) {while(t.phase==A::OuterPhase::Collision)Good(A::AdvanceCollision(&t));}
const E::ParticleState& At(const E::Cell& cell,unsigned key) {
  for(const auto& p:cell.particles)if(p.input.key==key)return p;
  throw std::runtime_error("FWE31 expected particle missing");
}
A::ChronologyState Initial(std::uint64_t seed,bool triple) {
  W::Initialization in;in.grid.centersPerM={std::sqrt(R::kLow*R::kHigh)};
  in.grid.logWidth=std::log(R::kHigh/R::kLow);in.geometryGeneration=1;
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="positive wave-pitch protons, right-handed slab";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint="FWE31 static S deadline equality";
  in.vacuumPermeabilityHPerM=R::permeability;
  W::InitialCell c;c.volumeM3=R::v;c.meanMagneticFieldT=R::b;
  c.massDensityKgM3=std::pow(R::b/R::va,2)/R::permeability;c.ePlusJ=R::w0;
  c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance=in.initializerProvenance;
  in.cells={c};const auto init=W::PrepareInitialization(in);
  if(!init.status.ok())throw std::invalid_argument("FWE31 S initial spectrum: "+init.status.message);
  std::vector<E::ParticleInput> particles;
  // Keys 1,2,3 are resonant, while 7 and 8 have no admissible resonance.
  // Their zero rate has a physical cause. We can then install paused clocks
  // without concealing an active particle or modifying any rate table.
  for(unsigned key:{1u,2u,3u,7u,8u}) {
    if(!triple&&(key==1||key==3))continue;
    E::ParticleInput p;p.key=key;p.weight=1e6;p.maximumPitchStep=1./32;
    p.particle.massKg=R::proton;p.particle.chargeC=R::charge;
    p.particle.parallelMomentumKgMPerS=key<7?1.3410851838722331e-20:7e-23;
    p.particle.perpendicularMomentumKgMPerS=key<7?3.0728121842391393e-20:1e-22;
    particles.push_back(p);
  }
  A::ChronologyDeck deck;deck.tube.faceLabelsM={0,R::length};deck.traceEvents=true;
  A::ChronologyState s;Good(A::InitializeChronology(deck,init.snapshot,init.snapshot,seed,{particles},{},&s));
  return s;
}
void SetClock(E::Cell& cell,unsigned key,long double start,long double deadline) {
  const auto& p=At(cell,key);auto clock=p.clock;
  clock.armed=true;clock.paused=false;clock.due=false;clock.ratePerS=p.totalRatePerS;
  clock.anchorTimeS=start;clock.anchorOpticalDepth=(deadline-start)*p.totalRatePerS;
  clock.deadlineS=deadline;
  Check(clock.ratePerS>0&&E::SetFixtureClock(&cell,key,clock),"active deadline rejected");
}
void Paused(E::Cell& c,unsigned key,bool due) {
  const auto& p=At(c,key);auto clock=p.clock;
  Check(p.totalRatePerS==0,"paused fixture unexpectedly has power");
  clock.armed=true;clock.due=due;clock.paused=true;clock.ratePerS=0;clock.anchorTimeS=c.nowS;
  clock.anchorOpticalDepth=due?0:1;
  clock.deadlineS=due?c.nowS:std::numeric_limits<long double>::infinity();
  Check(E::SetFixtureClock(&c,key,clock),"zero-rate deadline rejected");
}
void VerifyPaused(const E::Cell& c) {
  for(unsigned key:{7u,8u}) {
    const auto& p=At(c,key);const auto& clock=p.clock;
    Check(p.eventIndex==0&&clock.armed&&clock.paused&&clock.due==(key==8)&&
        clock.anchorOpticalDepth==(key==8?0:1)&&clock.ratePerS==0,"paused clock fired or lost its depth");
  }
}
void StepEndGuard(A::ChronologyState& s) {
  const auto before=Fwe31StateImage(s);
  auto& cell=s.engines.at(0);
  for(auto& fail:{E::Advance(&cell,cell.nowS),E::AdvanceBefore(&cell,cell.nowS),
                  E::Force(&cell,2,E::Mark::PlusPlus)}) {
    Check(fail.status.code==F::JumpCode::InvalidInput&&!fail.jumped,"step-end guard published an event");
  }
  Check(Fwe31StateImage(s)==before,"step-end refusal modified an authoritative field");
}
struct CutResult {E::Clock due;long double rate;};
CutResult Cut(std::uint64_t seed,bool full,bool triple,std::ofstream& csv) {
  auto state=Initial(seed,triple);
  auto& first=state.engines[0];
  for(auto& p:first.particles)if(p.input.key<7)SetClock(first,p.input.key,0,1000);
  Paused(first,7,false);Paused(first,8,true);
  // Warm-up: on the full-path variant one real mark debits the interior
  // relative to the immutable exterior reservoir. Subsequent static donor
  // steps then change the wave energies; the identity arm has equal donors.
  A::OuterTransaction warm;Good(A::StartOuter(state,Dt,&warm));
  if(full)Good(A::ForceCollision(&warm,0,2,E::Mark::PlusPlus));
  Close(warm);Good(A::FinishOuter(&warm,&state));
  A::OuterTransaction prior;Good(A::StartOuter(state,Dt,&prior));
  auto& c=prior.candidate.engines[0];
  const long double cut=prior.endS;
  for(auto& p:c.particles)if(p.input.key<7)SetClock(c,p.input.key,c.nowS,p.input.key==1?1000:cut);
  const auto olderRates=At(c,2).ratesPerS;
  Close(prior);
  Check(prior.trace.empty(),"a deadline equal to the cutoff fired on the old background");
  Check(At(c,2).clock.due&&At(c,2).clock.anchorOpticalDepth==0,"half-open advance lost due normalization");
  Good(A::FinishOuter(&prior,&state));
  Check(prior.second.rebase[0].reseeded==full,"incorrect full/no-op rebase at equality");
  auto& stored=state.engines[0];
  const auto due=At(stored,2).clock;
  Check(due.armed&&due.due&&!due.paused&&due.deadlineS==cut&&due.anchorOpticalDepth==0,
        "final Rebase lost exact deadline or introduced depth");
  VerifyPaused(stored);StepEndGuard(state);
  if(triple) {
    // Item 9b explicitly constructs the third, smaller key at the boundary.
    // Its positive depth at the old anchor equals the integrated hazard to
    // the current cut. It is still non-due in the saved image. The next full
    // Rebase recognizes the equality, arms it due and merges it with keys
    // 2 and 3, whose active deadlines the preceding half-open advance kept.
    SetClock(stored,1,cut-Dt,cut);
  }
  const auto saved=state;
  const auto restartBytes=Fwe31StateImage(saved);
  std::string liveTrace,liveEnd;
  long double firstRate=0;
  for(unsigned replay=0;replay<2;++replay) {
    A::ChronologyState current;
    if(replay)current=saved;else current=state;
    Check(Fwe31StateImage(current)==restartBytes,"step-end checkpoint decode disagreement");
    A::OuterTransaction next;Good(A::StartOuter(current,Dt,&next));
    const auto& nextCell=next.candidate.engines[0];
    const auto& firing=At(nextCell,2);
    const auto& w=nextCell.spectrum;S::RateSpectrum bins;
    for(unsigned b=0;b<2;++b)bins[b]={w.kEdgesPerM[0],w.kEdgesPerM[1],w.magneticEnergyJ[2*b+1][0]};
    const auto rates=S::EvaluateRates({firing.particle.parallelMomentumKgMPerS,firing.particle.perpendicularMomentumKgMPerS},
      {w.alfvenSpeedMPerS,w.meanMagneticFieldT,w.volumeM3},bins,firing.input.weight,firing.input.maximumPitchStep);
    for(unsigned j=0;j<4;++j)
      Check(std::fabs(firing.ratesPerS[j]-rates[j].perS)<=128*std::numeric_limits<double>::epsilon()*rates[j].perS,
            "due event uses rates from the wrong interval");
    Check((firing.ratesPerS!=olderRates)==full,"equality fixture lacks the declared rate contrast");
    firstRate=firing.totalRatePerS;
    if(triple)Check(At(nextCell,1).clock.due,"first new Rebase missed third coincident key");
    const auto expected=triple?std::vector<unsigned>{1,2,3}:std::vector<unsigned>{2};
    for(auto key:expected) {
      const auto event=A::AdvanceCollision(&next);Good(event);
      Check(event.jumped&&event.timeS==cut&&event.particleKey==key,"wrong event time or order at shared cut");
    }
    Close(next);VerifyPaused(next.candidate.engines[0]);
    Good(A::FinishOuter(&next,&current));
    const auto trace=Fwe31TraceImage(next),end=Fwe31StateImage(current);
    if(!replay){liveTrace=trace;liveEnd=end;}
    else Check(trace==liveTrace&&end==liveEnd,"restart changed event mark, stream, budget or ledger");
    csv<<(full?"full":"identity")<<','<<expected.size()<<','<<replay<<','<<cut<<','<<due.deadlineS<<','
       <<due.anchorOpticalDepth<<','<<firstRate<<','<<next.trace.size()<<','<<current.step<<'\n';
  }
  return {due,firstRate};
}
}
int RunFwe31ExactCuts(std::uint64_t seed,const std::string& directory) {
  std::ofstream csv(directory+"/FWE31-exact-cuts.csv");
  csv.exceptions(std::ios::badbit|std::ios::failbit);
  csv<<std::setprecision(std::numeric_limits<long double>::max_digits10)
     <<"path,coincident_keys,restart_arm,cut_s,stored_deadline_s,depth,next_rate_per_s,interval_events,outer_steps\n";
  const auto full=Cut(seed,true,false,csv),noop=Cut(seed,false,false,csv);
  Check(full.due.due==noop.due.due&&full.due.deadlineS==noop.due.deadlineS&&
        full.due.anchorOpticalDepth==noop.due.anchorOpticalDepth&&full.rate!=noop.rate,
        "full/no-op equality normalization differs");
  Cut(seed,true,true,csv);
  csv.close();
  return 0;
}
