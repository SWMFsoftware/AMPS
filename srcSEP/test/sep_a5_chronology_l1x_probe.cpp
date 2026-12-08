// FWE29's L1-X trajectory. Input contains only the published SI deck;
// reference answers are checked by the caller. The same assembled
// candidate supplies every field, energy, cap pressure and forced event.
#include "sep_a5_chronology.h"
#include "fwe29_handover.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace E=SEP::Validation::FiniteWaveEnergy::A4;
namespace W=A::PW;
namespace {
void Check(bool pass,const std::string& message){if(!pass)throw std::runtime_error(message);}
void Pass(const E::Outcome& s){Check(s.status.ok(),s.status.message);}
struct Readback {
std::ostream& output;
void Row(unsigned n,const std::string& field,long double value){output<<n<<' '<<field<<' '<<value<<'\n';}
// Encode the exact account words without a floating conversion. A Python
// integer sum of the separately printed binary64 increments checks these.
void Exact(unsigned n,const std::string& field,const SEP::Transport::ExactNonnegativeSum& sum) {
  output<<n<<' '<<field<<" 0x"<<std::hex<<std::setfill('0');
  for(auto w=sum.words.rbegin();w!=sum.words.rend();++w)output<<std::setw(16)<<*w;
  output<<std::dec<<std::setfill(' ')<<'\n';
}
void Observe(unsigned n,const A::ChronologyState& state,const A::MaterialReceipt& r) {
  const auto& s=*state.snapshot;const auto& g=*r.geometry.front();const auto& c=state.engines.front();
  Row(n,"epoch",s.epochS);Row(n,"volume",c.spectrum.volumeM3);Row(n,"field",c.spectrum.meanMagneticFieldT);
  Row(n,"alfven",c.spectrum.alfvenSpeedMPerS);
  Row(n,"material_ppar",c.particles.front().particle.parallelMomentumKgMPerS);
  Row(n,"material_pperp",c.particles.front().particle.perpendicularMomentumKgMPerS);
  for(unsigned k=0;k<3;++k)Row(n,"sweep/"+std::to_string(k),g.faces[k].outwardGridSweptVolumeM3);
  Check(r.rebase.size()==1&&r.rebase[0].reseeded&&c.ledger.energyBoundJ==0&&c.ledger.totalEnergyResidualJ==0&&
    state.account.lastSnapshotIdentity==s.identity&&r.afterIdentity==s.identity,"L1-X cut failed to close/reset its ledger or bind its snapshot");
  for(unsigned h=0;h<4;++h) {
    const auto prefix=std::to_string(h)+"/";const auto& l=r.wave[h];
    for(unsigned k=0;k<4;++k) {
      const auto& budget=c.budgets[h][k];
      Check(budget.loJ==0&&budget.errorJ==0&&budget.hiJ==s.cells.front().magneticEnergyJ[h][k],"L1-X did not reseed all budget limbs");
      Row(n,prefix+"W/"+std::to_string(k),budget.hiJ);
      Row(n,prefix+"Plo/"+std::to_string(k),r.lowerFlux.outwardPressureWorkJ[h][k]);
      Row(n,prefix+"Phi/"+std::to_string(k),r.upperFlux.outwardPressureWorkJ[h][k]);
    }
    Row(n,prefix+"Pside",l.lateralPressureWorkOutJ);Row(n,prefix+"Pall",l.pressureWorkBoundaryOutJ);
    Row(n,prefix+"Pcap",l.pressureWorkBoundaryOutJ-l.lateralPressureWorkOutJ);
    Row(n,prefix+"mechanical",l.totalBackgroundMechanicalReceiptJ);Row(n,prefix+"work",l.magneticCompressionWorkJ);
    // Expose both the stage residual and a fresh signed sum over the
    // public quantities. Each must meet the per-call operand-based bound.
    const long double rebuilt=static_cast<long double>(l.magneticAfterJ)-l.magneticBeforeJ-
        l.magneticCompressionWorkJ+l.lowerSpectralOutgoingMagneticJ+l.upperSpectralOutgoingMagneticJ+
        l.spatialOutgoingMagneticJ-l.spatialIncomingMagneticJ;
    Row(n,prefix+"wkbResidual",l.energyRoundoffResidualJ);
    Row(n,prefix+"wkbRebuilt",rebuilt);
    Row(n,prefix+"wkbBound",r.componentBoundsMagneticJ[h]);
    Row(n,prefix+"escapeLow",l.lowerSpectralOutgoingMagneticJ);Row(n,prefix+"escapeHigh",l.upperSpectralOutgoingMagneticJ);
    Row(n,prefix+"actionLow",l.lowerSpectralOutgoingActionJs);Row(n,prefix+"actionHigh",l.upperSpectralOutgoingActionJs);
    Exact(n,prefix+"magneticLoExact",state.account.lowerMagneticExact[h]);
    Exact(n,prefix+"magneticHiExact",state.account.upperMagneticExact[h]);
    Exact(n,prefix+"actionLoExact",state.account.lowerActionExact[h]);
    Exact(n,prefix+"actionHiExact",state.account.upperActionExact[h]);
  }
}
};
}
int RunChronologyL1X(std::istream& input,std::ostream& output) {
  Readback readback{output};
  W::Initialization in;in.grid.centersPerM.resize(4);
  for(auto& k:in.grid.centersPerM)Check(bool(input>>k),"missing L1-X center");
  double T,a0,L,V,pPlus,pMinus,ppar,pperp;
  Check(bool(input>>in.grid.logWidth>>T>>a0>>L>>V>>pPlus>>pMinus>>ppar>>pperp),"missing L1-X input");
  in.powerLawIndex=1; // Uniform logarithmic spacing: E_j proportional to k_j^(1-q)=1.
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="L1-X right helicity for the specified positive wave-frame pitch";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint="L1-X finite-quantum affine tube";
  in.vacuumPermeabilityHPerM=1.256637062e-6;in.geometryGeneration=1;
  W::InitialCell c;c.volumeM3=V;c.meanMagneticFieldT=5e-9;
  c.massDensityKgM3=std::pow(c.meanMagneticFieldT/4e5,2)/in.vacuumPermeabilityHPerM;
  c.ePlusJ=pPlus;c.eMinusJ=pMinus;c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance=in.initializerProvenance;
  in.cells={c};const auto origin=W::PrepareInitialization(in);Check(origin.status.ok(),origin.status.message);
  E::ParticleInput p;p.key=1;p.weight=1e6;p.maximumPitchStep=1./256;
  p.particle.massKg=1.67262192369e-27;p.particle.chargeC=1.602176634e-19;
  p.particle.parallelMomentumKgMPerS=ppar;p.particle.perpendicularMomentumKgMPerS=pperp;
  A::ChronologyDeck d;d.tube.faceLabelsM={L,2*L};d.tube.flow=A::MaterialFlow::IncompressibleExtension;
  d.tube.ratePerS=a0;d.traceEvents=true;d.escapeLibmUlps=2;
  A::ChronologyState state;Pass(A::InitializeChronology(d,origin.snapshot,origin.snapshot,20261129,{{p}},{},&state));
  output<<std::setprecision(std::numeric_limits<long double>::max_digits10);
  const auto lower=state.lower.identity,upper=state.upper.identity;
  for(unsigned step=0;step<4;++step) {
    const long double start=state.snapshot->epochS;
    A::OuterTransaction t;Pass(A::StartOuter(state,T/4,&t));
    readback.Observe(2*step,t.candidate,t.first);
    Fwe29Handover::CheckLedgers(t.first.rebase.at(0).closedSubstep,
        state.engines.at(0).spectrum.alfvenSpeedMPerS,t.candidate.engines.at(0).ledger);
    if(step==0) {
      const auto mark=A::ForceCollision(&t,0,1,E::Mark::PlusPlus);Pass(mark);
      Check(mark.jumped&&mark.timeS==0&&t.trace.size()==1&&t.trace.front().component==1,"L1-X forced wrong event");
      readback.Row(0,"forceIndex",t.trace.front().bin);readback.Row(0,"forceDebit",-mark.transfer.actualMagneticChangeJ);
      readback.Row(0,"forced_ppar",t.candidate.engines[0].particles[0].particle.parallelMomentumKgMPerS);
      readback.Row(0,"forced_pperp",t.candidate.engines[0].particles[0].particle.perpendicularMomentumKgMPerS);
    }
    auto& engine=t.candidate.engines[0];const auto& q=engine.particles[0];
    Check(q.totalRatePerS>0,"L1-X fixture clock cannot suppress an inactive particle");
    auto clk=q.clock;clk.anchorTimeS=start;clk.anchorOpticalDepth=2*q.totalRatePerS*(T/4);
    clk.ratePerS=q.totalRatePerS;clk.deadlineS=start+2*static_cast<long double>(T/4);
    clk.armed=true;clk.paused=clk.due=false;
    Check(E::SetFixtureClock(&engine,1,clk),"L1-X interval clock was refused");
    Pass(A::AdvanceCollision(&t));Check(t.phase==A::OuterPhase::CollisionComplete&&t.trace.size()==(step?0:1),"unexpected natural L1-X event");
    const auto account=t.candidate.account;
    const double collisionAlfven=engine.spectrum.alfvenSpeedMPerS;
    A::CollisionProjectionAudit projection;
    Pass(A::FinishOuter(&t,&state,&projection));readback.Observe(2*step+1,state,t.second);
    Fwe29Handover::CheckProjection(account,projection,t);
    Fwe29Handover::CheckLedgers(t.second.rebase.at(0).closedSubstep,collisionAlfven,state.engines.at(0).ledger);
    const auto& ledger=state.lastLedger.front();
    Check(state.lower.identity==lower&&state.upper.identity==upper&&t.first.afterIdentity!=t.collisionSnapshotIdentity&&
      t.second.beforeIdentity==t.collisionSnapshotIdentity&&std::abs(ledger.residualJ)<=ledger.boundJ,"L1-X step or reservoir identity failed");
    readback.Row(2*step+1,"outerResidual",ledger.residualJ);readback.Row(2*step+1,"outerBound",ledger.boundJ);
    // Retain the signed operands of identity 2.4 in total joules. For this
    // one-cell fixture migration is zero, while spectral escape is carried
    // by externalJ. Pressure work is reported separately from compression.
    readback.Row(2*step+1,"outerParticle_J",ledger.particleChangeJ);
    readback.Row(2*step+1,"outerWaveTotal_J",ledger.totalWaveChangeJ);
    readback.Row(2*step+1,"outerExternal_J",ledger.externalJ);
    readback.Row(2*step+1,"outerCompression_J",ledger.compressionJ);
    readback.Row(2*step+1,"outerMaterial_J",ledger.materialReceiptJ);
    readback.Row(2*step+1,"outerDiscard_J",ledger.discardJ);
    readback.Row(2*step+1,"outerMigration_J",ledger.migrationJ);
    readback.Row(2*step+1,"outerPressureOut_J",ledger.pressureWorkOutJ);
    readback.Row(2*step+1,"outerCollisionBound_J",ledger.collisionBoundJ);
    readback.Row(2*step+1,"outerMagneticWkbBound_J",ledger.wkbBoundMagneticJ);
    // This handover is the closed collision ledger in the frozen midpoint
    // background. Material work changes the following particle state and
    // does not enter either the collision energy or canonical impulse.
    const auto& collision=t.second.rebase.front().closedSubstep;
    readback.Row(2*step+1,"collisionEnergy",collision.particleEnergyChangeJ);
    readback.Row(2*step+1,"collisionMomentum",collision.particleParallelMomentumChangeKgMPerS);
    readback.Row(2*step+1,"collisionWavePlus",collision.magneticChangeJ[0]);
    readback.Row(2*step+1,"collisionWaveMinus",collision.magneticChangeJ[1]);
    readback.Row(2*step+1,"collisionEnergyBound",collision.energyBoundJ);
    readback.Row(2*step+1,"collisionMomentumBound",collision.pseudomomentumBoundKgMPerS);
  }
  return 0;
}

// Retain the standalone probe interface used by the independent Python scorer.
int RunChronologyL1X(){return RunChronologyL1X(std::cin,std::cout);}
