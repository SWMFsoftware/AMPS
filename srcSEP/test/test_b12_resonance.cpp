#include "sep_resonant_collision.h"

#include <cmath>
#include <cstdio>
#include <limits>

namespace {
namespace RC=SEP::Transport::ResonantCollision;

bool Probe(int branchSign,int lineToField) {
  // Manufactured positive proton in a stationary plasma. Independent
  // inverse boost encodes the parallel momentum in the native line
  // orientation. The round trip retrieves the same field-aligned orbit.
  const double c=299792458., mass=1.67262192369e-27, charge=1.602176565e-19;
  const double pWave=mass*2e6, va=49819.075108395096, B=5e-9;
  const double gammaA=1/std::sqrt(1-(va/c)*(va/c));
  const double eWave=std::hypot(mass*c,pWave)*c;
  const double lineMomentum=lineToField*gammaA*(pWave*.625+branchSign*va*eWave/(c*c));
  RC::Particle proton;
  proton.massKg=mass;proton.chargeC=charge;
  proton.parallelMomentumKgMPerS=lineToField*lineMomentum;
  proton.perpendicularMomentumKgMPerS=pWave*std::sqrt(1-.625*.625);

  RC::Spectrum waves;
  waves.kEdgesPerM={1e-8,2e-8,4e-8};
  waves.volumeM3=1e15;waves.meanMagneticFieldT=B;waves.alfvenSpeedMPerS=va;
  waves.vacuumPermeabilityHPerM=1.256637062e-6;
  waves.magneticEnergyJ={{{.03,.05},{.09,.15},{.06,.10},{.18,.30}}};
  waves.polarizationResolved=true;waves.identity="B12:controlled-helicity";
  waves.generation=1;
  waves.domain.authority=RC::DomainAuthority::ValidationStudy;
  waves.domain.provenance="B12 discrete sign and coefficient probe";
  const auto branch=branchSign==1?RC::Branch::AlongB:RC::Branch::AgainstB;
  const auto prepared=RC::PrepareOrbit(waves,branch,proton);
  if(!prepared.status.ok()||std::abs(prepared.orbit.initialWavePitch-.625)>1e-14)return false;
  // Exact binary-scaled edges on this represented orbit. k=(qB Gamma_A/p')/|zeta|.
  // zeta=1/2 is the shared edge, and zeta=1/4 owns the terminal edge.
  const auto& orbit=prepared.orbit;
  const double scale=(charge*B)*orbit.waveGamma/orbit.momentumInWaveFrameKgMPerS;
  waves.kEdgesPerM={scale,2*scale,4*scale};
  const double guard=8*std::numeric_limits<double>::epsilon();
  const int branchOffset=branchSign==1?0:2;
  const double absPitch[]={1.,.75,.5+guard,.5,.5-guard,.25,.25-guard,.125,0.};
  const int bin[]={0,0,0,1,1,1,-1,-1,-1};
  bool ok=true;
  for(int muSign:{-1,1}) {
    // The signed pitch in the common comparison is oriented along the
    // wave branch, while RC's zeta is oriented along B in either frame.
    const int fieldPitchSign=muSign*branchSign;
    const bool right=fieldPitchSign>0;
    const auto helicity=right?RC::Helicity::Right:RC::Helicity::Left;
    for(unsigned i=0;i<sizeof(bin)/sizeof(*bin);++i) {
      const auto got=RC::EvaluateResonance(waves,orbit,fieldPitchSign*absPitch[i]);
      ok=ok&&got.status.ok();
      if(bin[i]<0) {
        ok=ok&&!got.active&&got.frequencyPerS==0;
      } else {
        // For one real helicity, P_h = 2 mu0 E_h/(V delta k) [T² m].
        const auto j=static_cast<unsigned>(bin[i]);
        const double expected=2*waves.vacuumPermeabilityHPerM*
            waves.magneticEnergyJ[branchOffset+(right?1:0)][j]/
            (waves.volumeM3*(waves.kEdgesPerM[j+1]-waves.kEdgesPerM[j]));
        ok=ok&&got.active&&got.helicity==helicity&&got.bin==j&&
            std::abs(got.magneticPowerT2M/expected-1)<1e-13;
      }
    }
    const auto g=RC::BuildGenerator(waves,orbit,16);
    if(!g.status.ok())return false;
    const auto move=RC::ProposeJump(g.generator,fieldPitchSign*.625,fieldPitchSign*.6875,2.);
    if(!move.status.ok()||move.exchange.size()!=1)return false;
    const auto& payment=move.exchange.front();
    // Both pitches are in bin zero. An independently fixed sign and bin
    // expose a wrong owner even when the energy balance still closes.
    ok=ok&&payment.branch==branch&&payment.helicity==helicity&&payment.bin==0&&
        payment.magneticEnergyChangeJ==-0.5*move.particleEnergyChangeJ;
    const auto gap=RC::ProposeJump(g.generator,fieldPitchSign*.18,fieldPitchSign*.20,2.);
    ok=ok&&!gap.status.ok()&&gap.exchange.empty();
  }
  return ok;
}
}

int main() {
  bool pass=true;
  for(int branch:{-1,1}) {
    const bool aligned=Probe(branch,1);
    const bool reversed=Probe(branch,-1);
    const bool row=aligned&&reversed;
    std::printf("%s branch=%d\n",row?"PASS":"FAIL",branch);
    pass=pass&&row;
  }
  return pass?0:1;
}
