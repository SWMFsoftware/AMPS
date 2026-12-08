// FWE29 item 1, bounded P1. This case scores conservation on each of two
// genuine M/2-C-M/2 steps with 64 protons sharing both right-handed bins.
// FWE30 separately tests the ensemble law; no expectation of a particular
// final energy, event count, or event mark is used here.
#include "fwe29_handover.h"
#include "fwe29_p1.h"
#include "fwe29_p1_fixture.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace E=SEP::Validation::FiniteWaveEnergy::A4;
namespace W=A::PW;
namespace D=Fwe29P1Deck;
namespace {
constexpr long double C=299792458.0L;
constexpr long double Unit=std::numeric_limits<long double>::epsilon()/2;
void Require(bool success,const char* message) {
  if(!success)throw std::runtime_error(message);
}
void Accepted(const E::Outcome& out) {
  if(!out.status.ok())throw std::runtime_error(out.status.message);
}
long double Kinetic(const E::ParticleState& p) {
  // Evaluate the absolute kinetic energy independently of the driver's
  // difference of squared momenta. K=p²/[m(1+gamma)] avoids cancellation
  // of mc². Units are joules per physical proton in the plasma frame.
  const long double x=p.particle.parallelMomentumKgMPerS,y=p.particle.perpendicularMomentumKgMPerS;
  const long double mass=p.particle.massKg,p2=x*x+y*y;
  return p2/(mass*(1+std::sqrt(1+p2/(mass*mass*C*C))));
}
struct KineticStep { long double change=0,readbackRoundoff=0; };
KineticStep Difference(const E::Cell& before,const E::Cell& after) {
  Require(before.particles.size()==D::Particles&&after.particles.size()==D::Particles,"P1 lost a particle");
  KineticStep result;
  long double absoluteOperandSum=0;
  for(std::size_t i=0;i<D::Particles;++i) {
    const auto& a=before.particles[i];
    const auto& b=after.particles[i];
    Require(a.input.key==b.input.key&&a.input.weight==D::Weight&&b.input.weight==D::Weight,
            "P1 key or represented count changed");
    const long double k0=Kinetic(a),k1=Kinetic(b);
    result.change+=D::Weight*(k1-k0);
    absoluteOperandSum+=D::Weight*(k1+k0);
  }
  // The separate absolute K evaluations, subtraction, weighting and
  // reduction take at most 16+N rounded operations on a contributing
  // magnitude. gamma_n is diagnostic evaluation uncertainty only; the
  // primary driver residual retains its unmodified §3.6 bound.
  const long double n=16+D::Particles;
  result.readbackRoundoff=(n*Unit)/(1-n*Unit)*absoluteOperandSum;
  return result;
}
long double MagneticChange(const E::Cell& a,const E::Cell& b) {
  long double delta=0;
  for(unsigned j=0;j<4;++j) {
    const auto& x=a.budgets[j].at(0);
    const auto& y=b.budgets[j].at(0);
    delta+=(y.hiJ-x.hiJ)+(y.loJ-x.loJ);
  }
  return delta;
}
long double Discard(const E::Cell& before,const A::MaterialReceipt& stage) {
  Require(stage.rebase.size()==1&&stage.rebase.front().reseeded,"P1 expected a full material reseed");
  long double discarded=0;
  for(unsigned j=0;j<4;++j) {
    const auto& b=before.budgets[j].at(0);
    double encoded=0;
    const auto status=SEP::Validation::FiniteWaveEnergy::ProjectSharedBudget(b,&encoded);
    Require(status.ok(),"P1 projected budget was invalid");
    // Both limbs precede the projection; subtract the stored binary64 from
    // the large limb before restoring the residual low limb.
    const long double tail=(b.hiJ-encoded)+b.loJ;
    Require(tail==stage.rebase[0].discarded[j].at(0).magneticJ,"P1 projection discard disagrees with limbs");
    discarded+=2*tail;
  }
  return discarded;
}
long double Compression(const E::Cell& before) {
  // P's flux tube expands transversely: J=e^(2 H tau), v_A~e^(-H tau)
  // and every bin's magnetic content satisfies dW/dt=-H W. Pressure work
  // plus mechanical exchange with the background receive two times the
  // magnetic debit, in total joules. There is no spectral drift or flux.
  long double deposited=0;
  const long double lostFraction=-std::expm1(-static_cast<long double>(D::H)*(D::T/4));
  for(unsigned j=0;j<4;++j) {
    double projected=0;
    Require(SEP::Validation::FiniteWaveEnergy::ProjectSharedBudget(before.budgets[j].at(0),&projected).ok(),
            "P1 could not read material input spectrum");
    deposited+=2*projected*lostFraction;
  }
  return deposited;
}
}

A::ChronologyState MakeFwe29P1State(const std::vector<E::ParticleInput>& particles,
    std::uint64_t seed) {
  W::Initialization in;
  in.grid.centersPerM={std::sqrt(D::Klo*D::Khi)};
  in.grid.logWidth=std::log(D::Khi/D::Klo);
  in.plus.known=in.minus.known=true;
  in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="F2 Gaussians conditioned on the common right-hand resonance";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint=
      "P1-S8-615d908cd89419a1b3579933c03cea411410f9b3685f4099ca6897f3fb1c49d6";
  in.vacuumPermeabilityHPerM=1.256637062e-6;in.geometryGeneration=1;
  W::InitialCell cell;cell.volumeM3=1e6;cell.meanMagneticFieldT=5e-9;
  cell.massDensityKgM3=std::pow(cell.meanMagneticFieldT/4e5,2)/in.vacuumPermeabilityHPerM;
  cell.ePlusJ=D::Wplus;cell.eMinusJ=D::Wminus;
  cell.domain.authority=E::RC::DomainAuthority::ValidationStudy;cell.domain.provenance=in.initializerProvenance;
  in.cells={cell};
  auto initial=W::PrepareInitialization(in);
  if(!initial.status.ok())throw std::runtime_error(initial.status.message);
  A::ChronologyDeck deck;deck.tube.flow=A::MaterialFlow::PerpendicularExpansion;
  deck.tube.spectralOnly=true;deck.tube.ratePerS=D::H;deck.tube.faceLabelsM={0,2e8};
  deck.exactPerpendicularParticleMap=false;
  A::ChronologyState state;
  Accepted(A::InitializeChronology(deck,initial.snapshot,initial.snapshot,seed,{particles},{},&state));
  return state;
}

A::ChronologyState MakeFwe29P1State() {
  std::vector<E::ParticleInput> particles;
  for(unsigned i=0;i<D::Particles;++i) {
    E::ParticleInput p;p.key=i+1;p.weight=D::Weight;p.maximumPitchStep=1./256;
    p.particle.massKg=1.67262192369e-27;p.particle.chargeC=1.602176634e-19;
    p.particle.parallelMomentumKgMPerS=D::Momentum[i][0];
    p.particle.perpendicularMomentumKgMPerS=D::Momentum[i][1];
    particles.push_back(p);
  }
  return MakeFwe29P1State(particles,D::Seed);
}
int RunFwe29P1(const std::string& out) {
  try {
    std::ofstream csv(out+"/FWE29-P1.csv");
    if(!csv)throw std::ios_base::failure("cannot write P1 ledger");
    csv.exceptions(std::ios::failbit|std::ios::badbit);
    csv<<std::setprecision(std::numeric_limits<long double>::max_digits10)
       <<"step,particles,events,particle_J,wave_total_J,material_J,compression_J,discard_J,external_J,"
         "migration_J,driver_residual_J,section_3_6_bound_J,independent_residual_J,"
         "kinetic_readback_roundoff_J,collision_bound_J,wkb_magnetic_bound_J\n";
    auto state=MakeFwe29P1State();
    for(unsigned step=1;step<=2;++step) {
      A::OuterTransaction tr;Accepted(A::StartOuter(state,D::T/2,&tr));
      const auto afterFirst=tr.candidate.engines.at(0);
      // AdvanceCollision returns after each actual mark. Complete the
      // half-open interval before publishing its projected spectrum.
      while(tr.phase==A::OuterPhase::Collision)Accepted(A::AdvanceCollision(&tr));
      const auto afterCollision=tr.candidate.engines.at(0);
      const auto account=tr.candidate.account;
      A::CollisionProjectionAudit projection;
      Accepted(A::FinishOuter(&tr,&state,&projection));
      Fwe29Handover::CheckProjection(account,projection,tr);
      Fwe29Handover::CheckLedgers(tr.first.rebase.at(0).closedSubstep,
          tr.before.engines.at(0).spectrum.alfvenSpeedMPerS,afterFirst.ledger);
      Fwe29Handover::CheckLedgers(tr.second.rebase.at(0).closedSubstep,
          afterCollision.spectrum.alfvenSpeedMPerS,state.engines.at(0).ledger);
      const auto& initial=tr.before.engines.at(0);
      const auto& final=state.engines.at(0);
      const auto& l=state.lastLedger.at(0);
      const auto net=Difference(initial,final),material1=Difference(initial,afterFirst),
                 material2=Difference(afterCollision,final);
      const long double material=-material1.change-material2.change;
      const long double wave=2*MagneticChange(initial,final);
      const long double discard=Discard(initial,tr.first)+Discard(afterCollision,tr.second);
      const long double compression=Compression(initial)+Compression(afterCollision);
      const long double independent=net.change+wave+discard+compression+material;
      const long double readback=net.readbackRoundoff+material1.readbackRoundoff+material2.readbackRoundoff;
      unsigned long long events=0;
      for(unsigned p=0;p<D::Particles;++p)events+=final.particles[p].eventIndex-initial.particles[p].eventIndex;
      csv<<step<<','<<D::Particles<<','<<events<<','<<net.change<<','<<wave<<','<<material<<','<<compression<<','
         <<discard<<','<<l.externalJ<<','<<l.migrationJ<<','<<l.residualJ<<','<<l.boundJ<<','<<independent<<','
         <<readback<<','<<l.collisionBoundJ<<','<<l.wkbBoundMagneticJ<<'\n';
      csv.flush();
      Require(events>0&&state.step==step&&l.collisionBoundJ>0,"P1 interval lacks a coupled collision history");
      Require(l.externalJ==0&&l.migrationJ==0&&std::isfinite(l.boundJ)&&l.boundJ>0,
              "P1 closed spectral-only cell has an unexpected account or invalid bound");
      Require(std::fabs(l.residualJ)<=l.boundJ,"P1 committed ledger exceeds the independent section 3.6 bound");
      Require(std::fabs(net.change-l.particleChangeJ)<=net.readbackRoundoff&&
              std::fabs(material-l.materialReceiptJ)<=material1.readbackRoundoff+material2.readbackRoundoff,
              "P1 kinetic readbacks disagree with the committed ledger");
      Require(std::fabs(compression-l.compressionJ)<=2*l.wkbBoundMagneticJ,
              "P1 background receipt disagrees with the analytic compression work");
      Require(std::fabs(independent)<=l.boundJ+readback,"P1 independently reconstructed energy balance failed");
    }
    csv.close();
    return 0;
  } catch(const std::ios_base::failure&) {
    throw; // Preserve artifact I/O failure as ERROR at the runner boundary.
  } catch(const std::exception& e) {
    std::cerr<<"FWE29 P1: "<<e.what()<<'\n';
    return 1;
  }
}
