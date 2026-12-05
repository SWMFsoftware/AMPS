// Unscored two-cell development fixture. The independent signed energy and
// optical-depth checks use a static, plasma-frame slab, for which material
// streaming preserves p_parallel and p_perp across the shared face.
#include "sep_finite_wave_a5_migration.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A4;
namespace M=F::A5;
namespace {
constexpr long double Cut=0.25L;
const long double Tail=std::ldexp(1.0L,-99);
void Check(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }
void Success(const A::Outcome& o) { if (!o.status.ok()) throw std::runtime_error(o.status.message); }

A::Cell Cell(std::vector<std::uint64_t> keys,double power) {
  A::Config cfg; cfg.seed=9843;
  auto& s=cfg.spectrum;
  s.volumeM3=1e6; s.meanMagneticFieldT=5e-9; s.alfvenSpeedMPerS=4e5;
  s.vacuumPermeabilityHPerM=1.256637062e-6; s.epochS=0; s.generation=1;
  s.identity="migration development cell"; s.kEdgesPerM={1e-9,1e-3}; s.polarizationResolved=true;
  s.domain.authority=A::RC::DomainAuthority::ValidationStudy; s.domain.provenance="static constructed tube";
  for (std::size_t a=0;a<4;++a) {
    s.magneticEnergyJ[a]={power};
    cfg.budgets[a]={A::Budget(power,power ? Tail:0,0)};
  }
  std::vector<A::ParticleInput> inputs;
  for (auto key:keys) {
    A::ParticleInput p; p.key=key; p.weight=1000+100*key; p.maximumPitchStep=0.03125;
    p.particle.massKg=1.67262192369e-27; p.particle.chargeC=1.602176565e-19;
    p.particle.parallelMomentumKgMPerS=3e-21; p.particle.perpendicularMomentumKgMPerS=4e-21;
    p.stops[0].upperStops=true; p.stops[0].upperWavePitch=0.9;
    inputs.push_back(p);
  }
  A::Cell c; Success(A::Initialize(cfg,inputs,&c));
  for (const auto& p:c.particles) if (p.totalRatePerS>0) {
    auto clock=p.clock; clock.anchorOpticalDepth=2*clock.ratePerS; clock.deadlineS=2;
    Check(A::SetFixtureClock(&c,p.input.key,clock),"bad constructed future clock");
  }
  Success(A::AdvanceBefore(&c,Cut));
  return c;
}
std::vector<A::ParticleUpdate> Momenta(const A::Cell& c) {
  std::vector<A::ParticleUpdate> v;
  for (const auto& p:c.particles) v.push_back({p.input.key,p.particle.parallelMomentumKgMPerS,p.particle.perpendicularMomentumKgMPerS});
  return v;
}
const A::ParticleState& Get(const A::Cell& c,std::uint64_t key) {
  for (const auto& p:c.particles) if (p.input.key==key) return p;
  throw std::runtime_error("lost particle key");
}
bool SameStreamClock(const A::ParticleState& x,const A::ParticleState& y) {
  return x.random.schema==y.random.schema && x.random.keyIdentity==y.random.keyIdentity &&
      x.random.integerState==y.random.integerState && x.random.hasSpareNormal==y.random.hasSpareNormal &&
      x.random.spareNormal==y.random.spareNormal && x.eventIndex==y.eventIndex && x.streamKey==y.streamKey &&
      x.clock.armed==y.clock.armed && x.clock.paused==y.clock.paused && x.clock.due==y.clock.due &&
      x.clock.anchorTimeS==y.clock.anchorTimeS && x.clock.anchorOpticalDepth==y.clock.anchorOpticalDepth &&
      x.clock.ratePerS==y.clock.ratePerS && x.clock.deadlineS==y.clock.deadlineS;
}
void CheckIndex(const A::Cell& c) {
  // Derive the exact association by key and cached branch read-bin
  // membership. This checks surviving indices in both cells, including
  // the resident whose position shifts when the arriving key sorts lower.
  for (std::size_t a=0;a<4;++a) {
    std::vector<std::size_t> expected;
    for (std::size_t i=0;i<c.particles.size();++i) {
      const auto& b=c.particles[i].branches[a/2];
      if (static_cast<std::size_t>(b.helicity)==a%2 &&
          std::find(b.readBins.begin(),b.readBins.end(),0)!=b.readBins.end()) expected.push_back(i);
    }
    Check(c.readers[a][0]==expected,"reader index names the wrong resident after transfer");
  }
}
void RoundTripAndAccounting() {
  std::vector<A::Cell> cells={Cell({9,1},1e-8),Cell({7,3},1.25e-8)};
  const auto initial=cells;
  std::vector<M::MappedPosition> maps={{9,0,0,0},{7,1,1.2,std::nextafter(1.0,0.0)},
                                      {3,1,1.8,1.8},{1,0,0.8,1.0}};
  std::vector<M::MigrationReceipt> receipts;
  Success(M::TransferMappedParticles(&cells,{0,1,2},maps,Cut,&receipts));
  Check(receipts.size()==2 && receipts[0].key==1 && receipts[1].key==7,"transfers must be in global key order");
  for (const auto& r:receipts) {
    const auto& prior=Get(initial[r.sourceCell],r.key);
    const auto& moved=Get(cells[r.destinationCell],r.key);
    Check((r.key==1 && r.sourceCell==0 && r.destinationCell==1) ||
          (r.key==7 && r.sourceCell==1 && r.destinationCell==0),"half-open face mapped to wrong owner");
    constexpr long double speedOfLight=299792458.0L;
    const long double m=prior.particle.massKg;
    const long double p2=std::pow(static_cast<long double>(prior.particle.parallelMomentumKgMPerS),2)+
                         std::pow(static_cast<long double>(prior.particle.perpendicularMomentumKgMPerS),2);
    const long double total=prior.input.weight*m*speedOfLight*speedOfLight*std::sqrt(1+p2/(m*m*speedOfLight*speedOfLight));
    Check(std::fabs(r.carriedParticleEnergyJ/total-1)<3e-16L && r.carriedParticleEnergyJ>0,
          "migration must carry weighted total relativistic energy");
    Check(r.residualOpticalDepth==std::fma(-prior.clock.ratePerS,Cut,prior.clock.anchorOpticalDepth),
          "migration receipt did not use the source hazard");
    Check(SameStreamClock(prior,moved) && moved.particle.parallelMomentumKgMPerS==prior.particle.parallelMomentumKgMPerS &&
          moved.particle.perpendicularMomentumKgMPerS==prior.particle.perpendicularMomentumKgMPerS &&
          moved.arrivalNeedsPreparation && moved.totalRatePerS==0 && moved.ratesPerS==std::array<long double,4>{},
          "transport lost particle phase/clock or retained source rates");
    for (const auto& b:moved.branches)
      Check(b.readBins.empty() && !b.context.ready && b.state.bins.empty() && b.orbit.massKg==0 &&
            b.prepared.minus.after.massKg==0 && b.prepared.plus.after.massKg==0,"arrival retained a source target, orbit or reader");
  }
  for (std::size_t j=0;j<cells.size();++j) {
    auto& c=cells[j];
    // Unequal particle counts represented by the opposite crossers make
    // the per-cell accounting discriminating: a reversed sign still sums
    // to zero over the whole tube, but fails in both individual cells.
    auto residentEnergy=[](const A::Cell& cell) {
      long double sum=0;
      constexpr long double light=299792458.0L;
      for (const auto& particle:cell.particles) {
        const auto& p=particle.particle;
        sum+=particle.input.weight*light*std::hypot(p.massKg*light,
             std::hypot(static_cast<long double>(p.parallelMomentumKgMPerS),
                        static_cast<long double>(p.perpendicularMomentumKgMPerS)));
      }
      return sum;
    };
    const long double delta=residentEnergy(c)-residentEnergy(initial[j]);
    const long double account=static_cast<long double>(receipts[0].CellAccountJ(j))+receipts[1].CellAccountJ(j);
    Check(std::fabs(delta)>0.1L*receipts[0].carriedParticleEnergyJ &&
          std::fabs(delta+account)<1e-14L*std::fabs(delta),"per-cell migration energy ledger has wrong sign");
    CheckIndex(c);
    Check(c.departuresSinceRebase==1 && c.budgets[0][0].loJ==Tail &&
          c.spectrum.magneticEnergyJ==initial[j].spectrum.magneticEnergyJ,
          "migration modified wave budgets");
    Check(A::AdvanceBefore(&c,1).status.code==F::JumpCode::InvalidInput &&
          A::Force(&c,c.particles.front().input.key,A::Mark::Drawn).status.code==F::JumpCode::InvalidInput,
          "a partially prepared collision cell accepted an event");
    A::RebaseReceipt handover;
    Success(A::Rebase(&c,c.spectrum,Cut,2,Momenta(c),Cut,&handover));
    Check(handover.reseeded && handover.discarded[0][0].magneticJ==Tail && c.departuresSinceRebase==0,
          "membership change skipped full rebase");
    CheckIndex(c);
  }
  for (const auto& r:receipts) {
    const auto& a=Get(initial[r.sourceCell],r.key);
    const auto& b=Get(cells[r.destinationCell],r.key);
    const double factor=r.sourceCell==0 ? 1.25:0.8;
    Check(!b.arrivalNeedsPreparation && std::fabs(b.totalRatePerS/(a.totalRatePerS*factor)-1)<1e-12L &&
          b.clock.deadlineS==Cut+r.residualOpticalDepth/b.totalRatePerS &&
          b.eventIndex==a.eventIndex && b.random.integerState==a.random.integerState,
          "arrival was not re-rated against unchanged destination bins");
  }
}
void UnchangedDestination() {
  std::vector<A::Cell> cells={Cell({1,2},1e-8),Cell({3},1.25e-8)};
  const auto source=Get(cells[0],1);
  const auto destinationResident=Get(cells[1],3);
  std::vector<M::MigrationReceipt> receipts;
  Success(M::TransferMappedParticles(&cells,{0,1,2},{{1,0,.9,1.1},{2,0,.2,.3},{3,1,1.5,1.5}},Cut,&receipts));
  Check(cells[0].departuresSinceRebase==1 && cells[1].departuresSinceRebase==0 &&
        !Get(cells[0],2).arrivalNeedsPreparation && Get(cells[1],1).arrivalNeedsPreparation,
        "pure departure and pure arrival missing their distinct preparation markers");
  A::RebaseReceipt ledger;
  Success(A::Rebase(&cells[0],cells[0].spectrum,Cut,2,Momenta(cells[0]),Cut,&ledger));
  Check(ledger.reseeded && !cells[0].departuresSinceRebase,"source did not rebuild after a departure alone");
  Check(A::AdvanceBefore(&cells[1],1).status.code==F::JumpCode::InvalidInput &&
        A::Force(&cells[1],3,A::Mark::Drawn).status.code==F::JumpCode::InvalidInput,
        "destination used a resident's old index before preparing its arrival");
  Success(A::Rebase(&cells[1],cells[1].spectrum,Cut,2,Momenta(cells[1]),Cut,&ledger));
  const auto& arrival=Get(cells[1],1);
  Check(ledger.reseeded && !arrival.arrivalNeedsPreparation &&
        std::fabs(arrival.clock.ratePerS/(1.25L*source.clock.ratePerS)-1)<1e-12L &&
        arrival.clock.deadlineS==Cut+receipts.front().residualOpticalDepth/arrival.clock.ratePerS &&
        SameStreamClock(Get(cells[1],3),destinationResident),
        "unchanged destination spectrum retained the source rate or modified its resident's clock");
}
void PauseAndLatch() {
  std::vector<A::Cell> cells={Cell({1,2},1e-8),Cell({3},0)};
  // Reach an absorbing branch stop through production jumps, then remove
  // positive wave power in the destination. The other active branch must
  // pause there without drawing; a later refill only arms that other branch.
  for (unsigned i=0;i<40 && Get(cells[0],1).branches[0].activity!=A::BranchActivity::Stopped;++i)
    Success(A::Force(&cells[0],1,A::Mark::PlusPlus));
  Check(Get(cells[0],1).branches[0].activity==A::BranchActivity::Stopped,"could not construct stopped branch");
  const auto old=Get(cells[0],1);
  std::vector<M::MigrationReceipt> r;
  Success(M::TransferMappedParticles(&cells,{0,1,2},{{1,0,0.9,1.1},{2,0,.3,.4},{3,1,1.5,1.5}},Cut,&r));
  auto& destination=cells[1];
  Check(Get(destination,1).branches[0].activity==A::BranchActivity::Stopped &&
        SameStreamClock(old,Get(destination,1)),"migration lost stop or paused residual before rebase");
  A::RebaseReceipt h;
  Success(A::Rebase(&destination,destination.spectrum,Cut,2,Momenta(destination),Cut,&h));
  const auto paused=Get(destination,1);
  Check(paused.branches[0].activity==A::BranchActivity::Stopped && paused.clock.paused &&
        paused.clock.anchorOpticalDepth==r[0].residualOpticalDepth && paused.eventIndex==old.eventIndex &&
        paused.random.integerState==old.random.integerState,"migration lost stop or paused residual");
  const auto& refill=cells[0].spectrum;
  Success(A::Rebase(&destination,refill,Cut,2,Momenta(destination),Cut,&h));
  const auto& active=Get(destination,1);
  Check(!active.clock.paused && active.branches[0].activity==A::BranchActivity::Stopped &&
        active.ratesPerS[0]==0 && active.ratesPerS[1]==0 && active.totalRatePerS>0 &&
        active.clock.deadlineS==Cut+r[0].residualOpticalDepth/active.totalRatePerS,"refill mishandled stopped branch");
}
void Refusals() {
  const std::vector<A::Cell> pair={Cell({1,2},1e-8),Cell({3},1.25e-8)};
  for (int fault=0;fault<8;++fault) {
    auto c=pair;
    auto faces=std::vector<double>{0,1,2};
    std::vector<M::MappedPosition> moves={{1,0,.5,1.1},{2,0,.6,.6},{3,1,1.5,1.5}};
    if (fault==0) moves[2].newCoordinateM=2; // An earlier key would already have crossed.
    if (fault==1) moves[1].newCoordinateM=1.1; // Source would become empty.
    if (fault==2) c[1].seed++;
    if (fault==3) c[1].particles.front().input.key=1;
    if (fault==4) moves[2].sourceCell=0;
    if (fault==5) moves[2].key=2;
    if (fault==6) faces[1]=faces[2];
    if (fault==7) moves[2].newCoordinateM=-0.01;
    const auto entry=c;
    std::vector<M::MigrationReceipt> receipts={{91,0,1,1,1}};
    const auto result=M::TransferMappedParticles(&c,faces,moves,Cut,&receipts);
    Check(result.status.code==F::JumpCode::InvalidInput && receipts.size()==1 && receipts.front().key==91,
          "invalid candidate published its receipts");
    for (std::size_t j=0;j<c.size();++j) {
      Check(c[j].particles.size()==entry[j].particles.size() && c[j].departuresSinceRebase==0 &&
            c[j].readers==entry[j].readers && c[j].budgets[0][0].loJ==entry[j].budgets[0][0].loJ,
            "rejected movement partially changed cell ownership");
      for (std::size_t i=0;i<c[j].particles.size();++i)
        Check(c[j].particles[i].input.key==entry[j].particles[i].input.key &&
              SameStreamClock(c[j].particles[i],entry[j].particles[i]),"rejected movement changed a particle");
    }
  }
}
}
int main() {
  try {
    RoundTripAndAccounting(); UnchangedDestination(); PauseAndLatch(); Refusals();
    std::cout<<"PASS A5 development migration and per-cell work\n";
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"FAIL A5 development migration: "<<e.what()<<'\n'; return 1;
  }
}
