// FWE29 L1-P and L1-PI. One finite-energy shared-wave cell expands across
// B: F=diag(1,exp(Ht),exp(Ht)). Observe both M half-steps of the same
// M(h/2) C(h) M(h/2) transaction used for FWE27. The polarization arrays
// store magnetic joules; the external total-wave ledger uses twice those.
#include "sep_a5_chronology.h"
#include "fwe29_handover.h"
#include "sep_a5_g4_deck.h"
#include "fwe29_expansion_reference.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace {
namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace E=SEP::Validation::FiniteWaveEnergy::A4;
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace W=A::PW;
namespace D=G4Physical;
namespace R=FWE29ExpansionReference;
using Real=long double;
constexpr Real U=std::numeric_limits<double>::epsilon()/2;
constexpr double LengthM=2e8;

// Keep a row even for the first numerical failure. Resolution is expressed
// in units of the *operands*, so a cancelling energy difference near zero
// need not pass a relative check on an arbitrarily small denominator.
class Table {
  std::ofstream stream_;
 public:
  explicit Table(const std::string& path) {
    stream_.exceptions(std::ios::badbit|std::ios::failbit);
    stream_.open(path);
    stream_<<std::setprecision(std::numeric_limits<Real>::max_digits10)
           <<"half,component,quantity,observed,reference,absolute_allowance,verdict\n";
  }
  void Check(unsigned j,int a,const std::string& name,Real value,Real reference,Real allowance=0) {
    const bool ok=std::isfinite(value)&&std::isfinite(reference)&&std::isfinite(allowance)
                  &&allowance>=0&&std::fabs(value-reference)<=allowance;
    stream_<<j<<','<<a<<','<<name<<','<<value<<','<<reference<<','<<allowance<<','<<(ok?"PASS":"FAIL")<<'\n';
    if(!ok) throw std::runtime_error("FWE29 expansion missed "+name+" at half "+std::to_string(j));
  }
  void Record(unsigned j,const std::string& name,Real value) {
    if(!std::isfinite(value))throw std::runtime_error("nonfinite FWE29 ledger operand "+name);
    stream_<<j<<",-1,"<<name<<','<<value<<",,,READBACK\n";
  }
};
void Accepted(const E::Outcome& result) {
  if(!result.status.ok()) throw std::runtime_error("FWE29 expansion transaction refused: "+result.status.message);
}
E::ParticleInput Proton() {
  E::ParticleInput p;p.key=1;p.weight=D::represented_protons;p.maximumPitchStep=D::Single_pitch_step;
  p.particle.massKg=D::mass_kg;p.particle.chargeC=D::charge_C;
  p.particle.parallelMomentumKgMPerS=D::Single_initial_p_parallel_perp_kg_m_s[0];
  p.particle.perpendicularMomentumKgMPerS=D::Single_initial_p_parallel_perp_kg_m_s[1];
  return p;
}
A::ChronologyState Initial(bool tube) {
  W::Initialization in;
  const auto* edges=D::Single_k_edges_per_m;
  in.grid.centersPerM={std::sqrt(edges[0]*edges[1])};in.grid.logWidth=std::log(edges[1]/edges[0]);
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="L1-P positive wave-frame pitch in G4";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint=D::Sha256;
  in.vacuumPermeabilityHPerM=D::permeability_H_m;in.geometryGeneration=1;
  W::InitialCell c;c.volumeM3=D::volume0_m3;c.meanMagneticFieldT=D::B0_T;
  c.massDensityKgM3=std::pow(c.meanMagneticFieldT/D::alfven0_m_s,2)/in.vacuumPermeabilityHPerM;
  c.ePlusJ=D::Single_initial_plus_minus_magnetic_J[0];c.eMinusJ=D::Single_initial_plus_minus_magnetic_J[1];
  c.domain.authority=E::RC::DomainAuthority::ValidationStudy;c.domain.provenance=D::Sha256;
  in.cells={c};
  auto origin=W::PrepareInitialization(in);
  if(!origin.status.ok())throw std::runtime_error("FWE29 G4 initializer: "+origin.status.message);
  A::ChronologyDeck d;d.traceEvents=true;
  d.tube.faceLabelsM={0,LengthM};d.tube.spectralOnly=!tube;
  d.tube.flow=A::MaterialFlow::PerpendicularExpansion;d.tube.ratePerS=D::Single_expansion_per_s;
  // Leave exactPerpendicularParticleMap disabled: the assembled L1 case
  // must actually run the production zero-scattering, full-gyrotropic core.
  A::ChronologyState state;Accepted(A::InitializeChronology(d,origin.snapshot,origin.snapshot,20261129,{{Proton()}},{},&state));
  return state;
}
void MapStudy(Table& csv) {
  const auto initial=Proton().particle;
  const Real p0=initial.parallelMomentumKgMPerS,v0=initial.perpendicularMomentumKgMPerS;
  Real previousPar=0,previousPerp=0;
  for(unsigned i=0;i<4;++i) {
    unsigned k=4U<<i;double dt=D::Single_horizon_s/(2*k);
    auto step=A::MapMaterialHalfStep(initial,A::MaterialFlow::PerpendicularExpansion,D::Single_expansion_per_s,0,dt,D::light_m_s);
    if(!step.status.ok())throw std::runtime_error("FWE29 zero-scattering map refused");
    csv.Check(k,-1,"map_random_draws",step.randomDraws,0);
    csv.Check(k,-1,"map_zero_provider_calls",step.providerEvaluations,1);
    const Real exactPerp=v0*std::exp(-static_cast<Real>(D::Single_expansion_per_s)*dt);
    const Real par=std::fabs(step.particle.parallelMomentumKgMPerS/p0-1);
    const Real perp=std::fabs(step.particle.perpendicularMomentumKgMPerS/exactPerp-1);
    // For the two midpoint half-advances, component encoding and final
    // ratio, 64 unit roundoffs in a normalized component bound binary64
    // arithmetic. It is not a percentage of the small truncation error.
    csv.Check(k,-1,"map_par_relative_error",par,R::mapError[i][0],64*U);
    csv.Check(k,-1,"map_perp_relative_error",perp,R::mapError[i][1],64*U);
    if(i) {
      csv.Check(k,-1,"map_par_local_order",std::log2(previousPar/par),std::log2(R::mapError[i-1][0]/R::mapError[i][0]),0.01L);
      // S9's tabulated 3.010, 3.005, 3.003 are the transverse errors.
      // A sign or chart error can affect these differently from p_parallel.
      csv.Check(k,-1,"map_perp_local_order",std::log2(previousPerp/perp),std::log2(R::mapError[i-1][1]/R::mapError[i][1]),0.01L);
    }
    previousPar=par;
    previousPerp=perp;
  }
}
void Half(unsigned j,bool tube,const E::Budgets& old,const A::ChronologyState& after,
          const A::MaterialReceipt& receipt,Table& csv) {
  const auto& ref=R::cuts[j];const auto& engine=after.engines.at(0);
  const auto& phy=after.snapshot->cells.at(0);
  const auto& rb=receipt.rebase.at(0);
  // P's mass and magnetic flux are conserved: V=V0 e^(2Ht),
  // B=B0 e^(-2Ht), vA=u0 e^(-Ht). Audit the *actual collision view*,
  // not just metadata on the wave snapshot.
  csv.Check(j,-1,"epoch_s",after.snapshot->epochS,ref.epochS,2*U*ref.epochS);
  csv.Check(j,-1,"magnetic_T",engine.spectrum.meanMagneticFieldT,ref.field,16*U*ref.field);
  csv.Check(j,-1,"volume_m3",engine.spectrum.volumeM3,ref.volume,16*U*ref.volume);
  csv.Check(j,-1,"alfven_m_per_s",engine.spectrum.alfvenSpeedMPerS,ref.alfven,16*U*ref.alfven);
  csv.Check(j,-1,"full_reseed",rb.reseeded,1);
  csv.Check(j,-1,"snapshot_account_bound",after.account.lastSnapshotIdentity==after.snapshot->identity&&
          receipt.afterIdentity==after.snapshot->identity,1);
  const auto& ledger=rb.closedSubstep;
  csv.Check(j,-1,"collision_energy_residual_J",ledger.totalEnergyResidualJ,0,ledger.energyBoundJ);
  csv.Check(j,-1,"collision_impulse_residual_kg_m_per_s",ledger.canonicalPseudomomentumResidualKgMPerS,0,ledger.pseudomomentumBoundKgMPerS);
  csv.Check(j,-1,"closed_collision_impulse_finite",std::isfinite(ledger.particleParallelMomentumChangeKgMPerS),1);
  csv.Record(j,"substep_particle_impulse_kg_m_per_s",ledger.particleParallelMomentumChangeKgMPerS);
  csv.Record(j,"substep_background_impulse_kg_m_per_s",ledger.backgroundParallelReceiptKgMPerS);
  csv.Record(j,"substep_impulse_allowance_kg_m_per_s",ledger.pseudomomentumBoundKgMPerS);
  csv.Check(j,-1,"reset_energy_bound_J",engine.ledger.energyBoundJ,0);
  csv.Check(j,-1,"reset_impulse_bound",engine.ledger.pseudomomentumBoundKgMPerS,0);
  for(unsigned a=0;a<4;++a) {
    const auto& pre=old.at(a).at(0);
    double stored=0;
    if(!F::ProjectSharedBudget(pre,&stored).ok())throw std::runtime_error("FWE29 unrepresentable incoming budget");
    const Real w=stored;
    const Real w0=after.origin->cells[0].magneticEnergyJ[a][0];
    const Real in=tube?ref.incoming*w0:0,out=tube?ref.outgoing*w:0;
    const Real pressure=tube?ref.lateral*w:0;
    const Real transported=w+in-out;
    const Real predicted=ref.compression*transported;
    const auto& l=receipt.wave[a];const auto& b=engine.budgets[a][0];
    // Forty-eight unit roundoffs cover endpoint exponentials, the affine
    // geometry, density conversions, characteristic face integrals, the two
    // donor operations and final compression. P alone has one exp and one store.
    const Real oper=48*U*(w+in+out);
    csv.Check(j,a,"wave_after_J",phy.magneticEnergyJ[a][0],predicted,tube?oper:4*U*w);
    csv.Check(j,a,"wave_before_J",l.magneticBeforeJ,w);
    csv.Check(j,a,"donor_in_J",l.spatialIncomingMagneticJ,in,48*U*in);
    csv.Check(j,a,"donor_out_J",l.spatialOutgoingMagneticJ,out,48*U*out);
    csv.Check(j,a,"lateral_pressure_J",l.lateralPressureWorkOutJ,pressure,oper);
    csv.Check(j,a,"all_pressure_J",l.pressureWorkBoundaryOutJ,pressure,oper);
    const Real work=(ref.compression-1)*transported;
    csv.Check(j,a,"magnetic_work_J",l.magneticCompressionWorkJ,work,oper);
    csv.Check(j,a,"compression_receipt_J",l.totalBackgroundCompressionReceiptJ,-2*work,2*oper);
    csv.Check(j,a,"mechanical_receipt_J",l.totalBackgroundMechanicalReceiptJ,-2*work-pressure,3*oper);
    csv.Check(j,a,"lower_spectral_escape_J",l.lowerSpectralOutgoingMagneticJ,0);
    csv.Check(j,a,"upper_spectral_escape_J",l.upperSpectralOutgoingMagneticJ,0);
    csv.Check(j,a,"wkb_reported_residual_J",l.energyRoundoffResidualJ,0,receipt.componentBoundsMagneticJ[a]);
    csv.Check(j,a,"wkb_reconstructed_J",Real(l.magneticAfterJ)-l.magneticBeforeJ-l.magneticCompressionWorkJ+
              l.spatialOutgoingMagneticJ-l.spatialIncomingMagneticJ,0,receipt.componentBoundsMagneticJ[a]);
    csv.Check(j,a,"reset_hi_J",b.hiJ,phy.magneticEnergyJ[a][0]);
    csv.Check(j,a,"reset_lo_J",b.loJ,0);csv.Check(j,a,"reset_error_J",b.errorJ,0);
    // The old and rounded high words are neighboring positive values;
    // subtract those first (exact by Sterbenz), *then* add its low word.
    csv.Check(j,a,"discard_J",rb.discarded[a].at(0).magneticJ,(pre.hiJ-w)+pre.loJ);
    csv.Check(j,a,"discard_prior_bound_J",rb.discarded[a].at(0).priorErrorBoundJ,pre.errorJ);
  }
}
void Run(bool tube,Table& csv) {
  auto state=Initial(tube);
  const std::string lower=state.lower.identity,upper=state.upper.identity;
  const double dt=D::Single_horizon_s/4;
  for(unsigned j=0;j<4;++j) {
    A::OuterTransaction tx;Accepted(A::StartOuter(state,dt,&tx));
    Half(2*j,tube,state.engines[0].budgets,tx.candidate,tx.first,csv);
    Fwe29Handover::CheckLedgers(tx.first.rebase.at(0).closedSubstep,
        state.engines.at(0).spectrum.alfvenSpeedMPerS,tx.candidate.engines.at(0).ledger);
    if(!j) {
      auto mark=A::ForceCollision(&tx,0,1,E::Mark::PlusPlus);
      Accepted(mark);csv.Check(2*j,-1,"forced_G4_plus_plus",mark.jumped&&mark.timeS==0&&tx.trace.size()==1&&
          tx.trace.front().component==1&&mark.transfer.actualMagneticChangeJ!=0,1);
    }
    // The prescribed first PlusPlus mark supplies a measurable C transfer.
    // Subsequent depths are placed beyond the half-open end. No unspecified
    // random trajectory enters these deterministic WKB ledger checks.
    auto& engine=tx.candidate.engines[0];const auto& p=engine.particles.at(0);
    auto clk=p.clock;clk.anchorTimeS=state.snapshot->epochS;clk.ratePerS=p.totalRatePerS;
    clk.anchorOpticalDepth=2*clk.ratePerS*dt;clk.deadlineS=clk.anchorTimeS+2*Real(dt);
    clk.armed=true;clk.paused=clk.due=false;
    csv.Check(2*j,-1,"fixture_clock",p.totalRatePerS>0&&E::SetFixtureClock(&engine,1,clk),1);
    Accepted(A::AdvanceCollision(&tx));csv.Check(2*j,-1,"no_natural_marks",tx.trace.size(),j==0?1:0);
    const auto mid=engine.budgets;
    const auto account=tx.candidate.account;
    const double collisionAlfven=engine.spectrum.alfvenSpeedMPerS;
    A::CollisionProjectionAudit projection;
    Accepted(A::FinishOuter(&tx,&state,&projection));
    Fwe29Handover::CheckProjection(account,projection,tx);
    Fwe29Handover::CheckLedgers(tx.second.rebase.at(0).closedSubstep,collisionAlfven,state.engines.at(0).ledger);
    Half(2*j+1,tube,mid,state,tx.second,csv);
    csv.Check(2*j+1,-1,"collision_snapshot_chain",tx.first.afterIdentity!=tx.collisionSnapshotIdentity&&
        tx.second.beforeIdentity==tx.collisionSnapshotIdentity,1);
    csv.Check(2*j+1,-1,"unchanged_reservoir",state.lower.identity==lower&&state.upper.identity==upper,1);
    const auto& l=state.lastLedger[0];
    // Each term is total joules, outward or received by the named account.
    // dK + 2 dW + R_ext + R_compression + R_material + R_discard=0.
    // K13 adds pressure a second time. Its effect must exceed the actual
    // independently operand-bounded allowable roundoff on every PI step.
    csv.Check(j,-1,"outer_total_energy_J",l.residualJ,0,l.boundJ);
    csv.Record(j,"outer_particle_change_J",l.particleChangeJ);
    csv.Record(j,"outer_total_wave_change_J",l.totalWaveChangeJ);
    csv.Record(j,"outer_external_J",l.externalJ);
    csv.Record(j,"outer_compression_J",l.compressionJ);
    csv.Record(j,"outer_material_J",l.materialReceiptJ);
    csv.Record(j,"outer_discard_J",l.discardJ);
    csv.Record(j,"outer_migration_J",l.migrationJ);
    csv.Record(j,"outer_collision_bound_J",l.collisionBoundJ);
    csv.Record(j,"outer_magnetic_wkb_bound_J",l.wkbBoundMagneticJ);
    csv.Record(j,"outer_energy_bound_J",l.boundJ);
    const auto& before=tx.before.engines[0].particles.at(0).particle;
    const auto& end=state.engines[0].particles.at(0).particle;
    const Real x=before.parallelMomentumKgMPerS,y=before.perpendicularMomentumKgMPerS;
    const Real X=end.parallelMomentumKgMPerS,Y=end.perpendicularMomentumKgMPerS;
    const Real pc=Real(D::mass_kg)*D::light_m_s;
    // Independent derivation from the encoded particle endpoints:
    // w ΔK = w c [(X-x)(X+x)+(Y-y)(Y+y)] / [sqrt((mc)^2+p1²)+sqrt((mc)^2+p0²)].
    // It retains a small work increment when the rest energy dominates.
    const Real dK=D::represented_protons*D::light_m_s*((X-x)*(X+x)+(Y-y)*(Y+y))/
      (std::sqrt(pc*pc+X*X+Y*Y)+std::sqrt(pc*pc+x*x+y*y));
    csv.Record(j,"outer_particle_parallel_impulse_kg_m_per_s",D::represented_protons*(X-x));
    Real dW=0,external=0,compression=0,discard=0;
    for(unsigned a=0;a<4;++a) {
      const auto& old=tx.before.engines[0].budgets[a][0];const auto& next=state.engines[0].budgets[a][0];
      dW+=2*((next.hiJ-old.hiJ)+(next.loJ-old.loJ));
      for(const auto* cut:{&tx.first,&tx.second}) {
        const auto& w=cut->wave[a];
        external+=2*(Real(w.spatialOutgoingMagneticJ)-w.spatialIncomingMagneticJ+
                     w.lowerSpectralOutgoingMagneticJ+w.upperSpectralOutgoingMagneticJ);
        compression-=2*Real(w.magneticCompressionWorkJ);
        discard+=2*cut->rebase[0].discarded[a][0].magneticJ;
      }
    }
    const Real material=tx.first.materialReceiptJ[0]+tx.second.materialReceiptJ[0];
    csv.Check(j,-1,"outer_recomputed_energy_J",dK+dW+external+compression+material+discard,0,l.boundJ);
    csv.Check(j,-1,"no_migration_J",l.migrationJ,0);
    if(tube)csv.Check(j,-1,"K13_would_break_ledger",std::fabs(l.residualJ+l.pressureWorkOutJ)>l.boundJ,1);
  }
}
} // namespace

int RunFwe29ExpansionCase(bool spatial,const std::string& directory) {
  Table csv(directory+(spatial?"/FWE29-L1-PI.csv":"/FWE29-L1-P.csv"));
  if(!spatial)MapStudy(csv);
  Run(spatial,csv);
  return 0;
}

// FWE31 starts from the identical one-particle G4 spectrum. Its restart
// test then selects G4's exact perpendicular material map before the run.
A::ChronologyState MakeFwe31G4Base() {return Initial(false);}
