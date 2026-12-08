// FWE29 L1-S tests fixed incoming Alfvén characteristics in a static tube.
// SI units throughout. The inactive tracer satisfies the A4 populated-cell
// contract. Its short plasma momentum puts k_res beyond the single W1 bin.
#include "fwe29_handover.h"
#include "fwe29_supply_reference.h"
#include "sep_a5_chronology.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
namespace F = SEP::Validation::FiniteWaveEnergy;
namespace A = F::A5;
namespace E = F::A4;
namespace W = A::PW;
namespace K = A::WKB;
namespace R = Fwe29SupplyReference;
using Snapshot = std::shared_ptr<const W::Snapshot>;
constexpr unsigned AlongRight = 1;  // PW array order: +L,+R,-L,-R.

void Require(bool holds, const std::string& message) {
  if (!holds) throw std::runtime_error("L1-S "+message);
}
// Canonical finite long-double values have unique value bits apart from
// signed zero. Comparing those explicitly avoids x87 ABI padding bytes.
bool SameLimb(long double a,long double b) {
  return a==b && std::signbit(a)==std::signbit(b);
}
void Accept(const E::Outcome& outcome) { Require(outcome.status.ok(),outcome.status.message); }
void Close(long double value, long double reference, long double bound, const char* what) {
  Require(std::isfinite(value) && std::fabs(value-reference)<=bound,what);
}
Snapshot RevisionOne(double waveJ, double time) {
  W::Initialization in;
  in.grid.centersPerM = {std::sqrt(R::kLow*R::kHigh)};
  in.grid.logWidth = std::log(R::kHigh/R::kLow);
  in.plus.known = in.minus.known = true;
  in.plus.provenance = in.minus.provenance = "W1 right-helicity along-B branch";
  in.epochS=in.validUntilS=time;
  in.geometryGeneration=1;
  in.configurationFingerprint=in.initializerProvenance=in.backgroundIdentity="FWE29 L1-S fixed slab";
  in.vacuumPermeabilityHPerM=R::permeability;
  W::InitialCell cell;
  cell.segment=0; cell.meanMagneticFieldT=R::b; cell.volumeM3=R::v;
  cell.massDensityKgM3=(R::b/R::va)*(R::b/R::va)/R::permeability;
  cell.ePlusJ=waveJ;
  cell.domain.authority=E::RC::DomainAuthority::ValidationStudy;
  cell.domain.provenance="static S1 wave-only donor ledger";
  in.cells={cell};
  auto made=W::PrepareInitialization(in);
  Require(made.status.ok(),made.status.message);
  return made.snapshot;
}
A::ChronologyState Initialize(bool evolved) {
  auto origin=RevisionOne(R::w0,0);
  Snapshot start=origin;
  if (evolved) {
    auto bins=origin->cells;
    bins[0].magneticEnergyJ[AlongRight][0]=R::evolved;
    W::EvolutionMetadata m;
    m.epochS=m.validUntilS=R::t1; m.geometryGeneration=1;
    m.backgroundIdentity=origin->backgroundIdentity;
    m.operationProvenance="S1 historical unsplit start from the independently frozen Radau reference";
    const auto result=W::PrepareEvolutionCandidate(*origin,bins,m);
    Require(result.status.ok(),result.status.message);
    start=result.snapshot;
  }
  const auto account=K::BeginExternalAccount(*origin);
  Require(account.status.ok(),account.status.message);
  A::InitialChronologyImage seed;
  seed.account=account.account;
  // This is a *spectral* exterior account. S has no k transport during
  // the pre-roll. Spatial cap receipts are independently scored each cut.
  seed.account.lastSnapshotIdentity=start->identity;
  seed.budgets.resize(1);
  for (unsigned a=0;a<4;++a) seed.budgets[0][a].emplace_back(start->cells[0].magneticEnergyJ[a][0]);
  seed.budgets[0][AlongRight][0].loJ=R::tail;
  seed.budgets[0][AlongRight][0].errorJ=R::priorError;
  A::ChronologyDeck deck; deck.tube.faceLabelsM={0,R::length};
  E::ParticleInput tracer;
  tracer.key=1; tracer.weight=1; tracer.maximumPitchStep=1./32;
  tracer.particle.massKg=R::proton; tracer.particle.chargeC=R::charge;
  tracer.particle.parallelMomentumKgMPerS=7e-23;
  tracer.particle.perpendicularMomentumKgMPerS=1e-22;
  A::ChronologyState state;
  Accept(A::InitializeChronology(deck,origin,start,20261129,{{tracer}},{},&state,&seed));
  Require(state.engines[0].particles[0].totalRatePerS==0,"tracer has a nonzero collision rate");
  return state;
}

void CheckCut(bool evolved,unsigned cut,const E::Budgets& old,const A::MaterialReceipt& m,
              const A::ChronologyState& after,std::ofstream* audit) {
  const auto& ref=R::cuts[evolved?1:0][cut];
  const auto& ledger=m.wave[AlongRight];
  const auto& rebased=m.rebase.at(0);
  const auto& bins=after.snapshot->cells.at(0).magneticEnergyJ;
  Require(rebased.reseeded==evolved,"wrong rebase path");
  Close(ledger.magneticBeforeJ,ref[0],ref[4],"pre-cut donor energy");
  Close(ledger.spatialIncomingMagneticJ,ref[1],ref[4],"incoming energy");
  Close(ledger.spatialOutgoingMagneticJ,ref[2],ref[4],"outgoing energy");
  Close(ledger.magneticAfterJ,ref[3],ref[4],"post-cut energy");
  Close(-m.lowerFlux.outwardMagneticJ[AlongRight][0],ref[1],ref[4],"lower cap inflow");
  Close(m.upperFlux.outwardMagneticJ[AlongRight][0],ref[2],ref[4],"upper cap outflow");
  Require(after.engines[0].particles[0].totalRatePerS==0,"material stage activated the tracer");
  for (unsigned a=0;a<4;++a) {
    const auto& budget=after.engines[0].budgets[a][0];
    const auto& before=old[a][0];
    const auto& work=m.wave[a];
    Require(work.lowerSpectralOutgoingMagneticJ==0 && work.upperSpectralOutgoingMagneticJ==0 &&
            work.magneticCompressionWorkJ==0 && work.pressureWorkBoundaryOutJ==0,
            "static background produced work or k-space escape");
    if (a!=AlongRight) Require(bins[a][0]==0 && work.spatialIncomingMagneticJ==0 &&
                              work.spatialOutgoingMagneticJ==0,"empty component gained power");
    if (evolved) {
      // The expansion of hi + lo - round64(hi+lo) is exact for this fixture:
      // hi is already representable in binary64 and |lo| < half an ulp.
      Require(budget.hiJ==bins[a][0] && budget.loJ==0 && budget.errorJ==0,"full reseed lost the published bin");
      const auto& discarded=rebased.discarded[a].at(0);
      Require(discarded.magneticJ==before.loJ && discarded.priorErrorBoundJ==before.errorJ,
              "wrong discarded two-limb energy or prior allowance");
    } else {
      Require(SameLimb(budget.hiJ,before.hiJ) && SameLimb(budget.loJ,before.loJ) && SameLimb(budget.errorJ,before.errorJ) &&
              rebased.discarded[a].empty(),"no-op damaged two-limb budget");
    }
  }
  if (audit) *audit<<(evolved?'E':'N')<<','<<cut<<','<<ref[4]<<','<<ledger.magneticBeforeJ<<','
                   <<ledger.spatialIncomingMagneticJ<<','<<ledger.spatialOutgoingMagneticJ<<','
                   <<ledger.magneticAfterJ<<','<<rebased.reseeded<<','<<after.engines[0].budgets[AlongRight][0].loJ
                   <<','<<(rebased.reseeded?rebased.discarded[AlongRight][0].magneticJ:0.L)<<','
                   <<after.lower.identity<<','<<after.upper.identity<<'\n';
}

void Step(A::ChronologyState& state,bool evolved,unsigned step,std::ofstream* audit,std::ofstream* ledgers) {
  const auto lo=state.lower.identity,hi=state.upper.identity;
  A::OuterTransaction tr;
  Accept(A::StartOuter(state,R::dt,&tr));
  CheckCut(evolved,2*step,state.engines[0].budgets,tr.first,tr.candidate,audit);
  while(tr.phase==A::OuterPhase::Collision) Accept(A::AdvanceCollision(&tr));
  const auto old=tr.candidate.engines[0].budgets;
  const auto account=tr.candidate.account;
  const double u=tr.candidate.engines[0].spectrum.alfvenSpeedMPerS;
  Fwe29Handover::CheckLedgers(tr.first.rebase[0].closedSubstep,u,tr.candidate.engines[0].ledger);
  A::CollisionProjectionAudit projection;
  Accept(A::FinishOuter(&tr,&state,&projection));
  Fwe29Handover::CheckProjection(account,projection,tr);
  Fwe29Handover::CheckLedgers(tr.second.rebase[0].closedSubstep,u,state.engines[0].ledger);
  CheckCut(evolved,2*step+1,old,tr.second,state,audit);
  const auto& l=state.lastLedger.at(0);
  const auto& initial=R::cuts[evolved?1:0][2*step];
  const auto& final=R::cuts[evolved?1:0][2*step+1];
  const double budget=initial[4]+final[4];
  // The receiver stores magnetic energy; total wave energy is twice that
  // value. Positive net outward flux pays for a decrease in the one cell.
  Close(l.externalJ,2.L*(initial[2]-initial[1]+final[2]-final[1]),4*budget,"signed cap account");
  Require(l.particleChangeJ==0 && l.compressionJ==0 && l.materialReceiptJ==0 &&
          l.pressureWorkOutJ==0 && l.migrationJ==0 && std::fabs(l.residualJ)<=l.boundJ &&
          l.discardJ==(evolved && step==0?2*R::tail:0),"per-step total energy identity");
  Require(state.lower.identity==lo && state.upper.identity==hi &&
          state.lower.initialSnapshotIdentity==state.origin->identity &&
          state.upper.initialSnapshotIdentity==state.origin->identity &&
          state.account.lastSnapshotIdentity==state.snapshot->identity,"historical reservoir binding changed");
  if (ledgers) *ledgers<<(evolved?'E':'N')<<','<<step<<','<<l.totalWaveChangeJ<<','<<l.externalJ
                       <<','<<l.discardJ<<','<<l.materialReceiptJ<<','<<l.particleChangeJ<<','
                       <<l.compressionJ<<','<<l.pressureWorkOutJ<<','<<l.residualJ<<','<<l.boundJ<<'\n';
}

void HistoricalRestart(bool evolved,std::ofstream& audit,std::ofstream& ledger) {
  auto state=Initialize(evolved);
  for (unsigned i=0;i<2;++i) Step(state,evolved,i,&audit,&ledger);
  // A5 defines a private value-image restart, with native on-disk restart
  // assigned to A6. Use a physically separate restored wave snapshot and
  // retain the two-limb budgets, fixed incoming reservoirs and the clocks.
  auto resumed=state;
  auto origin=W::PrepareSnapshotForRestore(*state.origin);
  auto current=W::PrepareSnapshotForRestore(*state.snapshot);
  Require(origin.status.ok() && current.status.ok(),"invalid restart image");
  resumed.origin=origin.snapshot; resumed.snapshot=current.snapshot;
  Require(resumed.snapshot.get()!=state.snapshot.get() && resumed.origin.get()!=state.origin.get(),
          "restart did not reconstruct a separate snapshot");
  for (unsigned i=2;i<4;++i) {
    Step(state,evolved,i,&audit,&ledger);
    Step(resumed,evolved,i,nullptr,nullptr);
    Require(resumed.snapshot->identity==state.snapshot->identity && resumed.lower.identity==state.lower.identity &&
            resumed.upper.identity==state.upper.identity && resumed.account.originSnapshotIdentity==state.account.originSnapshotIdentity &&
            resumed.account.lastSnapshotIdentity==state.account.lastSnapshotIdentity &&
            resumed.lastLedger[0].residualJ==state.lastLedger[0].residualJ &&
            resumed.engines[0].particles[0].random.integerState==state.engines[0].particles[0].random.integerState,
            "restarted branch did not reproduce the uninterrupted material path");
  }
}

void RecaptureControl(std::ofstream& out) {
  auto state=Initialize(true);
  const auto historical=state.lower;
  // Direct capture from a revision>1 snapshot is refused. Relabel the
  // one-bin interior through the canonical revision-1 constructor so its
  // full identity and actual density remain self-consistent. The erroneous
  // alternative history must reach the production cap flux calculation.
  Require(!K::CaptureInitialReservoir(*state.snapshot,0,K::Side::Lower).status.ok(),
          "genuine evolved revision accepted as an initial reservoir");
  for (unsigned step=0;step<4;++step) {
    const auto& physical=state.snapshot->cells[0];
    const auto forged=RevisionOne(physical.magneticEnergyJ[AlongRight][0],state.snapshot->epochS);
    Require(forged->cells[0].magneticEnergyJ==physical.magneticEnergyJ,"K12 changed the donor when relabelling");
    const auto left=K::CaptureInitialReservoir(*forged,0,K::Side::Lower);
    const auto right=K::CaptureInitialReservoir(*forged,0,K::Side::Upper);
    Require(left.status.ok() && right.status.ok(),"K12 failed before the measured boundary step");
    state.lower=left.reservoir; state.upper=right.reservoir;
    // Supply both members of the false history: a genuinely wrong density
    // must reach WKB, not be rejected solely by the account's provenance guard.
    state.account.originSnapshotIdentity=forged->identity;
    A::OuterTransaction tr;
    Accept(A::StartOuter(state,R::dt,&tr));
    while (tr.phase==A::OuterPhase::Collision) Accept(A::AdvanceCollision(&tr));
    const auto account=tr.candidate.account;
  const double u=tr.candidate.engines[0].spectrum.alfvenSpeedMPerS;
  Fwe29Handover::CheckLedgers(tr.first.rebase[0].closedSubstep,u,tr.candidate.engines[0].ledger);
  A::CollisionProjectionAudit projection;
  Accept(A::FinishOuter(&tr,&state,&projection));
  Fwe29Handover::CheckProjection(account,projection,tr);
  Fwe29Handover::CheckLedgers(tr.second.rebase[0].closedSubstep,u,state.engines[0].ledger);
    const double densityRatio=left.reservoir.magneticDensityJPerM3[AlongRight][0]/
        historical.magneticDensityJPerM3[AlongRight][0]-1;
    Require(left.reservoir.identity!=historical.identity && densityRatio>0,"recapture control did not change its historical reservoir");
    for (unsigned i=0;i<2;++i) {
      const auto& ref=R::cuts[1][2*step+i];
      const auto& m=(i==0?tr.first:tr.second);
      const double excess=(m.wave[AlongRight].spatialIncomingMagneticJ-ref[1])/R::w0;
      // The mutant sees no other change: its own interior and inflow
      // match exactly, so all subsequent incorrectly recaptured states
      // have the same W_E. Delta F_in/W0=f(W_E/W0-1).
      Close(excess,R::k12SupplyFraction,ref[4]/R::w0,"K12 failed to reproduce the independent inflow error");
      Require(std::fabs(excess)*R::w0>ref[4],"K12 below accepted supply error");
      out<<2*step+i<<','<<densityRatio<<','<<excess<<','<<ref[4]/R::w0<<','
         <<historical.identity<<','<<left.reservoir.identity<<'\n';
    }
  }
}
} // namespace

int RunFwe29Supply(const std::string& directory) {
  std::ofstream audit,control,ledger;
  audit.exceptions(std::ios::failbit|std::ios::badbit);
  control.exceptions(std::ios::failbit|std::ios::badbit);
  ledger.exceptions(std::ios::failbit|std::ios::badbit);
  ledger.open(directory+"/FWE29-L1-S-identity.csv");
  ledger<<std::setprecision(std::numeric_limits<long double>::max_digits10)
        <<"image,step,total_wave_change_J,external_J,discard_J,material_receipt_J,particle_change_J,compression_J,pressure_work_out_J,residual_J,bound_J\n";
  audit.open(directory+"/FWE29-L1-S.csv"); control.open(directory+"/FWE29-L1-S-K12.csv");
  audit<<std::setprecision(std::numeric_limits<long double>::max_digits10)
       <<"image,half_step,reference_bound_J,magnetic_before_J,incoming_J,outgoing_J,magnetic_after_J,reseed,post_low_J,discard_J,lower_reservoir,upper_reservoir\n";
  control<<std::setprecision(std::numeric_limits<long double>::max_digits10)
         <<"half_step,relative_reservoir_error,excess_incoming_over_W0,reference_bound_over_W0,historical_id,recaptured_id\n";
  HistoricalRestart(false,audit,ledger); HistoricalRestart(true,audit,ledger); RecaptureControl(control);
  audit.close(); control.close(); ledger.close();
  std::cout<<"PASS FWE29 L1-S both initial images, 16 donor cuts, historical restart and eight K12 supply failures\n";
  return 0;
}
