// Constructed outer-cut tests for the production A4/A5 private collision
// engine. These use no nominal FWE fixture, reference-table value or random
// tolerance. The physical units are plasma seconds, particle kg m/s and
// magnetic joules. Every clock tie is deliberate and exactly representable.
#include "sep_finite_wave_a4_engine.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace F = SEP::Validation::FiniteWaveEnergy;
namespace A = F::A4;
namespace RC = A::RC;
namespace {
void Check(bool condition, const char* name) {
  if (!condition) throw std::runtime_error(name);
}
void Accepted(const A::Outcome& result) {
  if (!result.status.ok()) throw std::runtime_error(result.status.message);
}
constexpr long double Cut = 0.25L;
const long double Tail = std::ldexp(1.0L,-99);

A::Cell Populated() {
  A::Config config;
  config.seed=2317;
  auto& s=config.spectrum;
  s.kEdgesPerM={1e-9,1e-3};
  s.polarizationResolved=true;
  s.volumeM3=1e6; s.meanMagneticFieldT=5e-9; s.alfvenSpeedMPerS=4e5;
  s.vacuumPermeabilityHPerM=1.256637062e-6;
  s.generation=1; s.identity="A5.3 development slab";
  s.domain.authority=RC::DomainAuthority::ValidationStudy;
  s.domain.provenance="constructed SI cut and rollback witness";
  for (std::size_t a=0;a<4;++a) {
    s.magneticEnergyJ[a]={1e-8};
    // Both signs round to the same binary64 initial view. Only a full
    // rebase should remove the tail and return its associated error bound.
    config.budgets[a]={A::Budget(s.magneticEnergyJ[a][0],a%2 ? -Tail:Tail,2*Tail)};
  }
  A::ParticleInput p;
  p.particle.massKg=1.67262192369e-27; p.particle.chargeC=1.602176565e-19;
  p.particle.parallelMomentumKgMPerS=3e-21;
  p.particle.perpendicularMomentumKgMPerS=4e-21;
  p.weight=1000; p.maximumPitchStep=0.03125;
  p.stops[0].upperStops=true; p.stops[0].upperWavePitch=0.9;
  p.key=17;
  auto other=p; other.key=3;
  A::Cell cell;
  Accepted(A::Initialize(config,{p,other},&cell));
  Check(cell.particles[0].input.key==3 && cell.particles[0].totalRatePerS>0,"unordered or inactive fixture");
  return cell;
}

std::vector<A::ParticleUpdate> Updates(const A::Cell& cell) {
  std::vector<A::ParticleUpdate> result;
  // Reverse iteration deliberately differs from engine preparation order.
  for (auto i=cell.particles.rbegin();i!=cell.particles.rend();++i)
    result.push_back({i->input.key,i->particle.parallelMomentumKgMPerS,i->particle.perpendicularMomentumKgMPerS});
  return result;
}
void PutDeadlines(A::Cell& cell,long double time) {
  for (const auto& p:cell.particles) {
    A::Clock clock=p.clock;
    clock.anchorTimeS=0;
    clock.anchorOpticalDepth=time*clock.ratePerS;
    clock.deadlineS=time;
    Check(A::SetFixtureClock(&cell,p.input.key,clock),"cannot arm exact cut clock");
  }
}
bool SameClock(const A::Clock& a,const A::Clock& b) {
  return a.anchorTimeS==b.anchorTimeS && a.anchorOpticalDepth==b.anchorOpticalDepth &&
      a.ratePerS==b.ratePerS && a.deadlineS==b.deadlineS && a.armed==b.armed &&
      a.paused==b.paused && a.due==b.due;
}
bool SameStream(const A::ParticleState& a,const A::ParticleState& b) {
  return a.eventIndex==b.eventIndex && a.random.schema==b.random.schema &&
      a.random.keyIdentity==b.random.keyIdentity && a.random.integerState==b.random.integerState &&
      a.random.hasSpareNormal==b.random.hasSpareNormal && a.random.spareNormal==b.random.spareNormal;
}
void ClosedCutAndTie() {
  auto cell=Populated();
  PutDeadlines(cell,Cut);
  auto old=cell;
  const auto a4=A::Advance(&old,Cut);
  Accepted(a4);
  Check(a4.jumped && a4.particleKey==3 && a4.timeS==Cut,"A4 closed-cut regression");
  const auto cut=A::AdvanceBefore(&cell,Cut);
  Accepted(cut);
  Check(!cut.jumped && cell.nowS==Cut,"A5 cut fired prematurely");
  const auto background=cell.spectrum;
  for (bool full:{false,true}) {
    auto candidate=cell;
    auto next=background;
    next.epochS=0.375; next.generation=2; next.identity="next immutable midpoint";
    if (full) next.volumeM3=std::nextafter(next.volumeM3,2*next.volumeM3);
    A::RebaseReceipt receipt;
    Accepted(A::Rebase(&candidate,next,Cut,2,Updates(candidate),Cut,&receipt));
    Check(receipt.reseeded==full && candidate.nowS==Cut && candidate.spectrum.epochS==0.375,
          "full/no-op path or clock epoch");
    for (const auto& p:candidate.particles) {
      Check(p.clock.due && !p.clock.paused && p.clock.deadlineS==Cut &&
            p.eventIndex==0 && p.clock.anchorOpticalDepth==0,"did not normalize simultaneous due clocks");
    }
    const auto first=A::AdvanceBefore(&candidate,2);
    const auto second=A::AdvanceBefore(&candidate,2);
    Accepted(first); Accepted(second);
    Check(first.jumped && first.timeS==Cut && first.particleKey==3 &&
          second.jumped && second.timeS==Cut && second.particleKey==17,"tied order after rebase");
  }
}
void ReceiptsAndClocks() {
  auto cell=Populated();
  PutDeadlines(cell,2);
  Accepted(A::AdvanceBefore(&cell,Cut));
  cell.ledger.particleEnergyChangeJ=0.75L;
  const auto before=cell;
  A::RebaseReceipt result;
  auto next=cell.spectrum;
  Accepted(A::Rebase(&cell,next,Cut,2,Updates(cell),Cut,&result));
  Check(!result.reseeded && result.discarded[0].empty() && result.closedSubstep.particleEnergyChangeJ==0.75L &&
        cell.ledger.particleEnergyChangeJ==0 && cell.budgets[0][0].loJ==Tail &&
        cell.budgets[0][0].errorJ==2*Tail && cell.readers==before.readers &&
        cell.particles[0].branchPreparations==before.particles[0].branchPreparations &&
        SameClock(cell.particles[0].clock,before.particles[0].clock),"no-op discarded information");
  // On this flat, non-depleted slab both branch rates scale linearly in
  // the magnetic energy. Doubling W doubles Q at fixed orbit; the consumed
  // optical depth remains old Q*Cut and no new random draw is allowed.
  for (auto& branch:next.magneticEnergyJ) branch[0]*=2;
  Accepted(A::Rebase(&cell,next,Cut,2,Updates(cell),Cut,&result));
  Check(result.reseeded,"re-rate did not take the full path");
  for (std::size_t a=0;a<4;++a) {
    Check(result.discarded[a].size()==1 && result.discarded[a][0].magneticJ==(a%2 ? -Tail:Tail) &&
          result.discarded[a][0].priorErrorBoundJ==2*Tail && cell.budgets[a][0].loJ==0 &&
          cell.budgets[a][0].errorJ==0 && cell.budgets[a][0].hiJ==next.magneticEnergyJ[a][0],
          "incorrect signed magnetic discard or inherited uncertainty");
  }
  for (std::size_t i=0;i<cell.particles.size();++i) {
    const auto& p=cell.particles[i];
    const auto& prior=before.particles[i];
    const auto q=prior.clock.ratePerS;
    Check(std::fabs(p.totalRatePerS/(2*q)-1)<1e-12L && p.clock.anchorTimeS==Cut &&
          p.clock.anchorOpticalDepth==std::fma(-q,Cut,prior.clock.anchorOpticalDepth) &&
          std::fabs(p.clock.deadlineS-(Cut+(2-Cut)/2))<1e-12L && SameStream(prior,p),
          "stale rate, redrawn optical depth, or wrong hazard integral");
  }
  for (bool arrival:{false,true}) {
    auto migrant=cell;
    if (arrival) migrant.particles.front().arrivalNeedsPreparation=true;
    else migrant.departuresSinceRebase=1;
    Accepted(A::Rebase(&migrant,next,Cut,2,Updates(migrant),Cut,&result));
    Check(result.reseeded && !migrant.particles.front().arrivalNeedsPreparation &&
          migrant.departuresSinceRebase==0 && SameClock(migrant.particles[0].clock,cell.particles[0].clock),
          "membership must force refresh but preserve future equal-rate clock");
  }
}
void PauseRefillAndValidity() {
  auto c=Populated();
  PutDeadlines(c,Cut);
  Accepted(A::AdvanceBefore(&c,Cut));
  const auto full=c.spectrum;
  auto empty=full;
  for (auto& bins:empty.magneticEnergyJ) bins[0]=0;
  A::RebaseReceipt r;
  Accepted(A::Rebase(&c,empty,Cut,1,Updates(c),Cut,&r));
  Check(c.particles[0].clock.due && c.particles[0].clock.paused,"empty cell must preserve due depth");
  // The due clock waits in a bin of exactly zero power. Refill can occur
  // at a later outer cut, without a collision in the intervening interval.
  Accepted(A::AdvanceBefore(&c,1));
  Check(A::AdvanceBefore(&c,2).status.code==F::JumpCode::InvalidInput &&
        A::Advance(&c,2).status.code==F::JumpCode::InvalidInput,"integrator passed validity");
  Accepted(A::Rebase(&c,full,1,1,Updates(c),1,&r));
  Check(A::Force(&c,3,A::Mark::Drawn).status.code==F::JumpCode::InvalidInput &&
        A::Advance(&c,1).status.code==F::JumpCode::InvalidInput &&
        A::AdvanceBefore(&c,1).status.code==F::JumpCode::InvalidInput,"step-end image emitted a mark");
  Accepted(A::Rebase(&c,full,1,2,Updates(c),1,&r));
  const auto fired=A::AdvanceBefore(&c,2); Accepted(fired);
  Check(fired.jumped && fired.particleKey==3 && fired.timeS==1,"refilled due clock lost its cut");
}
void StoppedBranchAndMetadata() {
  auto c=Populated();
  // Reach the declared upper stop through accepted production events.
  // The other branch remains available. An outer map may subsequently
  // move the particle back into this pitch interval; its first branch
  // must remain latched and contribute neither rates nor dependencies.
  for (unsigned n=0; n<40 && c.particles.front().branches[0].activity!=A::BranchActivity::Stopped; ++n)
    Accepted(A::Force(&c,3,A::Mark::PlusPlus));
  Check(c.particles.front().branches[0].activity==A::BranchActivity::Stopped,"could not reach test stop");
  const auto before=c.particles.front();
  auto u=Updates(c);
  u.back().parallelMomentumKgMPerS=3e-21;
  u.back().perpendicularMomentumKgMPerS=4e-21;
  A::RebaseReceipt r;
  Accepted(A::Rebase(&c,c.spectrum,0,1,u,0,&r));
  const auto& p=c.particles.front();
  Check(r.reseeded && p.branches[0].activity==A::BranchActivity::Stopped &&
        p.branches[0].readBins.empty() && p.ratesPerS[0]==0 && p.ratesPerS[1]==0 &&
        p.totalRatePerS>0 && SameStream(p,before),"material rebase reopened an absorbed branch");

  // The validated study permits unused numerical limits of either signed
  // zero. They are different metadata bits, so only a *full* path may
  // adopt the new declaration. Disabling the provenance/account checks
  // would otherwise misidentify these two snapshots as equivalent.
  auto changed=c.spectrum;
  changed.domain.maximumDeltaBOverB=-0.0;
  Accepted(A::Rebase(&c,changed,0,1,Updates(c),0,&r));
  Check(r.reseeded && std::signbit(c.spectrum.domain.maximumDeltaBOverB),"domain change took the exact no-op");
}
void Rollback() {
  const auto original=Populated();
  for (int fault=0;fault<10;++fault) {
    auto c=original;
    auto s=c.spectrum;
    auto u=Updates(c);
    // Key 17 is prepared second. Its forbidden stop crossing exercises
    // rollback after the first particle and all candidate budgets changed.
    if (fault==0) { s.volumeM3*=2; u.front().parallelMomentumKgMPerS=1e-19; }
    if (fault==1) s.kEdgesPerM.front()*=2;
    if (fault==2) s.domain.provenance.clear();
    if (fault==3) u.back().key=u.front().key;
    if (fault==4) u.back().perpendicularMomentumKgMPerS=-1;
    if (fault==5) c.particles.back().clock.deadlineS=-1;
    if (fault==6) u.pop_back();
    if (fault==7) s.domain.authority=RC::DomainAuthority::Unspecified;
    if (fault==8) c.particles.front().clock.paused=true;
    if (fault==9) u.front().parallelMomentumKgMPerS=std::numeric_limits<double>::quiet_NaN();
    const auto entry=c;
    A::RebaseReceipt r; r.closedSubstep.totalEnergyResidualJ=19;
    const auto failed=A::Rebase(&c,s,0,1,u,0,&r);
    Check(failed.status.code==F::JumpCode::InvalidInput,"invalid rebase accepted");
    if (fault==0) Check(failed.particleKey==17 && failed.branch==RC::Branch::AlongB &&
                        failed.stage==A::Stage::RebaseBranch,"failing key, branch or stage lost");
    Check(r.closedSubstep.totalEnergyResidualJ==19 && !r.reseeded && r.discarded[0].empty() &&
          !c.hasValidityInterval && c.spectrum.volumeM3==entry.spectrum.volumeM3 && c.readers==entry.readers &&
          c.budgets[0][0].loJ==Tail && c.particles.front().branchPreparations==entry.particles.front().branchPreparations &&
          SameClock(c.particles.back().clock,entry.particles.back().clock) &&
          SameStream(c.particles.front(),entry.particles.front()),"rejected rebase published a candidate");
  }
}
} // namespace

int main() {
  try {
    ClosedCutAndTie();
    ReceiptsAndClocks();
    PauseRefillAndValidity();
    StoppedBranchAndMetadata();
    Rollback();
    std::cout<<"PASS A5 development cut, rebase, budget receipts and rollback\n";
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"FAIL A5 development rebase: "<<e.what()<<'\n'; return 1;
  }
}
