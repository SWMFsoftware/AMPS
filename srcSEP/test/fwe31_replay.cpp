// FWE31 items 1–4. An uninterrupted M(dt/2) C(dt) M(dt/2) trajectory is
// the deterministic oracle. Compare the scientific bytes, independently
// reconstructed clock depths, per-event marks, wave bins and final ledgers.
#include "fwe31_image.h"
#include "fwe29_p1.h"
#include "fwe29_p1_fixture.h"
#include "sep_a5_g4_deck.h"
#include "src/general/input/amps_input_digest.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace E=SEP::Validation::FiniteWaveEnergy::A4;
A::ChronologyState MakeFwe31G4Base();
namespace {
void Require(bool ok,const std::string& what){if(!ok)throw std::runtime_error("FWE31 replay "+what);}
void Accept(const E::Outcome& out){Require(out.status.ok(),out.status.message);}
A::ChronologyState Initial(const std::string& fixture,std::uint64_t seed,bool reverse) {
  const bool g4=fixture=="G4";
  auto base=g4?MakeFwe31G4Base():MakeFwe29P1State();
  auto deck=base.deck;
  deck.traceEvents=true;
  deck.exactPerpendicularParticleMap=g4;
  if(fixture=="F2") {
    // P1 and F2 share the conditioned chart Gaussian and the two magnetic
    // bins. F2 has a stationary background and zero external wave advection.
    // The spectral-only geometry accepts the zero-strain limit H=0 of
    // its perpendicular map (F=I), suppressing external cap transport.
    deck.tube.flow=A::MaterialFlow::PerpendicularExpansion;
    deck.tube.ratePerS=0;
  }
  std::vector<E::ParticleInput> particles;
  for(const auto& p:base.engines.at(0).particles)particles.push_back(p.input);
  if(reverse)std::reverse(particles.begin(),particles.end());
  A::ChronologyState state;
  auto out=A::InitializeChronology(deck,base.origin,base.origin,seed,{particles},{},&state);
  if(!out.status.ok())throw std::invalid_argument("FWE31 replay setup: "+out.status.message);
  return state;
}
void CheckCut(const E::Cell& before,const E::Cell& after,long double cut) {
  // tau(c) = tau_anchor - Q_old (c-t_anchor). FMA rounds the
  // mathematical residual once. A change of Q reanchors that SAME depth.
  // An unchanged positive rate preserves its previous absolute deadline.
  for(std::size_t i=0;i<before.particles.size();++i) {
    const auto& p=before.particles[i];
    const auto& q=after.particles.at(i);
    const auto& a=p.clock;const auto& b=q.clock;
    Require(p.input.key==q.input.key,"material cut changed stable key");
    if(!a.armed){Require(!b.armed,"unarmed clock acquired a depth");continue;}
    const bool due=a.due || a.deadlineS<=cut;
    const long double remaining=due?0:std::fma(-a.ratePerS,cut-a.anchorTimeS,a.anchorOpticalDepth);
    const long double stored=b.due?0:std::fma(-b.ratePerS,cut-b.anchorTimeS,b.anchorOpticalDepth);
    const long double deadline=due?cut:(b.ratePerS==a.ratePerS?a.deadlineS:
        (b.ratePerS==0?std::numeric_limits<long double>::infinity():cut+remaining/b.ratePerS));
    Require(remaining==stored && deadline==b.deadlineS,"material cut lost residual depth or next deadline");
    Require(a.armed==b.armed && p.random.integerState==q.random.integerState &&
            p.eventIndex==q.eventIndex,"material cut consumed a keyed draw");
  }
}
void Drain(A::OuterTransaction& t) {
  while(t.phase==A::OuterPhase::Collision)Accept(A::AdvanceCollision(&t));
}
void Commit(A::OuterTransaction& t,A::ChronologyState& s) {
  const auto old=t.candidate.engines.at(0);
  Accept(A::FinishOuter(&t,&s));
  CheckCut(old,s.engines.at(0),t.endS);
}
void Run(const std::string& fixture,std::uint64_t seed,std::ostream& csv) {
  const unsigned cuts=fixture=="P1"?2:4;
  const double dt=(fixture=="G4"?G4Physical::Single_horizon_s:Fwe29P1Deck::T)/cuts;
  auto live=Initial(fixture,seed,false);
  auto permuted=Initial(fixture,seed,true);
  const unsigned count=fixture=="G4"?1:64;
  Require(live.engines[0].particles.size()==count,"wrong preparation particle count");
  for(unsigned step=0;step<cuts;++step){
    const auto former=Fwe31StateImage(live);
    // Save a complete, private committed image. Recreate immutable snapshots
    // through their restore entry point, so replay does not depend on a
    // producer's shared_ptr identity or its current mutable engine state.
    auto restored=live;
    auto orig=A::PW::PrepareSnapshotForRestore(*live.origin);
    auto snap=A::PW::PrepareSnapshotForRestore(*live.snapshot);
    Require(orig.status.ok()&&snap.status.ok(),"snapshot restore refused");
    restored.origin=orig.snapshot;restored.snapshot=snap.snapshot;
    Require(Fwe31StateImage(restored)==former,"committed snapshot round trip");
    A::OuterTransaction nominal,repeat,other;
    Accept(A::StartOuter(live,dt,&nominal));Accept(A::StartOuter(restored,dt,&repeat));
    Accept(A::StartOuter(permuted,dt,&other));
    CheckCut(live.engines[0],nominal.candidate.engines[0],live.snapshot->epochS);
    Accept(A::AdvanceCollision(&nominal));
    // Suspend after the first accepted event (or at the end of an empty
    // collision interval). A fresh continuation inherits all pending clocks.
    auto suspended=nominal;
    auto fail=suspended;
    auto saved=live;
    Drain(nominal);Drain(suspended);Drain(repeat);Drain(other);Drain(fail);
    auto failedPublic=live;
    fail.candidate.deck.tube.faceLabelsM.clear();
    const auto refusal=A::FinishOuter(&fail,&failedPublic);
    Require(refusal.status.code==SEP::Validation::FiniteWaveEnergy::JumpCode::InvalidInput &&
        fail.phase==A::OuterPhase::Rejected && Fwe31StateImage(failedPublic)==former,
        "late material rejection published a partial candidate");
    Commit(nominal,live);Commit(suspended,saved);Commit(repeat,restored);Commit(other,permuted);
    const auto end=Fwe31StateImage(live),path=Fwe31TraceImage(nominal);
    for(auto image:{&restored,&permuted,&saved})Require(Fwe31StateImage(*image)==end,"restored or permuted state differs");
    for(auto copy:{&repeat,&other,&suspended})Require(Fwe31TraceImage(*copy)==path,"restored or permuted event history differs");
    csv<<fixture<<','<<seed<<','<<step+1<<','<<count<<','<<nominal.trace.size()<<','
       <<AMPS::InputDigest::Sha256Hex(former)<<','<<AMPS::InputDigest::Sha256Hex(path)<<','
       <<AMPS::InputDigest::Sha256Hex(end)<<",PASS\n";
  }
}
}
int RunFwe31Replay(std::uint64_t seed,const std::string& dir) {
  std::ofstream csv;
  csv.exceptions(std::ios::badbit|std::ios::failbit);
  csv.open(dir+"/FWE31-replay.csv");
  csv<<"fixture,effective_seed,step,particles,events,original_sha256,path_sha256,final_sha256,verdict\n";
  for(const char* f:{"G4","F2","P1"})Run(f,seed,csv);
  csv.close();
  return 0;
}
