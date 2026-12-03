#include "sep_resonant_collision.h"
#include "sep_b9_legacy_exchange.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace {
namespace RC=SEP::Transport::ResonantCollision;
namespace Legacy=SEP::Turbulence::LegacyExchange;
namespace Rates=SEP::Turbulence::LegacyRates;

bool ProbeHelicity(int branchSign) {
  // RC receives momentum along B. Boost a manufactured proton out of the
  // wave frame without assuming any native line-to-field conversion.
  const double c=299792458., mass=1.67262192369e-27, charge=1.602176565e-19;
  const double pWave=mass*2e6, va=49819.075108395096, B=5e-9;
  const double gammaA=1/std::sqrt(1-(va/c)*(va/c));
  const double eWave=std::hypot(mass*c,pWave)*c;
  RC::Particle proton;
  proton.massKg=mass;proton.chargeC=charge;
  proton.parallelMomentumKgMPerS=gammaA*(pWave*.625+branchSign*va*eWave/(c*c));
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

long double Slab(long double k) {
  const long double x=1e7L*k;
  return std::pow(1+x*x,-5.L/6);
}

long double SlabIntegral(long double lo,long double hi) {
  // Reference seed only. Composite Simpson in dk [1/m] is independent
  // of the legacy bin-moment quadrature.
  const int panels=4096;
  const long double step=(hi-lo)/panels;
  long double sum=Slab(lo)+Slab(hi);
  for(int i=1;i<panels;++i)sum+=(i%2?4:2)*Slab(lo+i*step);
  return step*sum/3;
}

bool ProbeCoefficient(int branchSign) {
  constexpr long double pi=3.141592653589793238462643383279502884L;
  Rates::Background plasma;
  plasma.magneticFieldT=5e-9;
  plasma.protonMassKg=1.67262192369e-27;
  plasma.protonChargeC=1.602176565e-19;
  plasma.massDensityKgPerM3=4.792267349250855e6*plasma.protonMassKg;
  plasma.permeability=1.256637062e-6;
  plasma.lightSpeedMPerS=299792458.;
  const long double c=plasma.lightSpeedMPerS, p=plasma.protonMassKg*2e6L;
  const long double va=plasma.magneticFieldT/std::sqrt(
      static_cast<long double>(plasma.permeability)*plasma.massDensityKgPerM3);
  const long double gamma=1/std::sqrt(1-(va/c)*(va/c));
  const long double eprime=std::hypot(plasma.protonMassKg*c,p)*c;
  const long double scale=gamma*plasma.protonChargeC*plasma.magneticFieldT/p;
  constexpr long double variance=3e-16L; // T² m in one real helicity
  constexpr double volume=1e15; // m³
  const auto branch=branchSign==1?RC::Branch::AlongB:RC::Branch::AgainstB;
  RC::Spectrum waves;
  waves.kEdgesPerM={2e-8,8e-7};
  waves.volumeM3=volume;waves.meanMagneticFieldT=plasma.magneticFieldT;
  waves.alfvenSpeedMPerS=va;waves.vacuumPermeabilityHPerM=plasma.permeability;
  waves.polarizationResolved=true;
  waves.generation=1;waves.identity="B12:matched-local-power";
  waves.domain.authority=RC::DomainAuthority::ValidationStudy;
  waves.domain.provenance="B12 matched local power probe";
  for(auto& spectrum:waves.magneticEnergyJ)
    spectrum={static_cast<double>(variance*volume*
        (waves.kEdgesPerM[1]-waves.kEdgesPerM[0])/(2*plasma.permeability))};

  Legacy::Frame frame;
  if(!Legacy::PrepareFrame(plasma,branchSign,1,&frame).ok())return false;
  bool ok=true;
  long double maxError=0;
  for(long double mu:{-.625L,.625L}) {
    const long double zeta=branchSign*mu;
    auto hostEnergy=[&](long double q){return gamma*(eprime+va*p*q);};
    RC::Particle proton;
    proton.massKg=plasma.protonMassKg;proton.chargeC=plasma.protonChargeC;
    proton.parallelMomentumKgMPerS=gamma*(p*zeta+branchSign*va*eprime/(c*c));
    proton.perpendicularMomentumKgMPerS=p*std::sqrt(1-mu*mu);
    const auto orbit=RC::PrepareOrbit(waves,branch,proton);
    if(!orbit.status.ok())return false;
    const auto rc=RC::EvaluateResonance(waves,orbit.orbit,zeta);
    if(!rc.status.ok()||!rc.active)return false;
    // Independent host-time D_zeta_zeta [s^-1] for one helicity. In RC,
    // nu is converted by (1-zeta²)/(2 Gamma²) in the wave-pitch chart.
    const long double expected=pi*plasma.protonChargeC*plasma.protonChargeC*c*c*
        (1-zeta*zeta)*variance/(2*gamma*hostEnergy(mu)*p*std::abs(zeta));
    const long double a=(1-zeta*zeta)*rc.frequencyPerS/
        (2*orbit.orbit.waveGamma*orbit.orbit.waveGamma);
    maxError=std::max(maxError,std::abs(a/expected-1));

    const long double k=scale/std::abs(mu);
    const long double logStep=std::log(1e6L)/127;
    const int bin=static_cast<int>(std::floor(std::log(k/1e-8L)/logStep+.5L));
    for(bool resolved:{false,true}) {
      const long double lo=resolved?std::max(2e-8L,1e-8L*std::exp((bin-.5L)*logStep)):2e-8L;
      const long double hi=resolved?std::min(8e-7L,1e-8L*std::exp((bin+.5L)*logStep)):8e-7L;
      Legacy::FrozenWaves legacy;
      legacy.resolved=resolved;legacy.volumeM3=volume;
      // B9 retains its slab shape. Choose its energy so the density in
      // either real helicity equals the flat A density at this midpoint.
      legacy.magneticJ[resolved?bin:0]=variance*volume*SlabIntegral(lo,hi)/
          (plasma.permeability*Slab(k));
      Legacy::PitchMesh mesh;
      mesh.momentum=p;mesh.pitch={mu-1.L/128,mu+1.L/128};mesh.linkBin={bin};
      std::vector<Legacy::LinkRates> links;
      if(!Legacy::RateTable(frame,mesh,legacy,&links).ok())return false;
      const long double width=mesh.pitch[1]-mesh.pitch[0];
      // Rate = D' * a(node)/(link width * dual width). Reconstruct
      // host midpoint D from both endpoints using a=E'/E_host.
      const long double left=links[0].rightPerS*width*width/2*
          hostEnergy(mesh.pitch[0])/hostEnergy(mu);
      const long double right=links[1].leftPerS*width*width/2*
          hostEnergy(mesh.pitch[1])/hostEnergy(mu);
      maxError=std::max({maxError,std::abs(left/expected-1),std::abs(right/expected-1)});
      ok=ok&&left>0&&right>0;
    }
  }
  std::printf("coefficient max relative error branch=%d %.9Le\n",branchSign,maxError);
  return ok&&maxError<=1e-12L;
}

bool WriteCellOnset(const char* filename) {
  // The Python oracle supplies identical binary64 spectrum and speed
  // ordinates. This route calls RC's actual cell generator and its forward
  // equation. No numerical wave or particle update is published.
  std::ifstream in(filename);
  std::size_t bins=0, speedNodes=0, levels=0;
  double mass=0, charge=0, epsilon=0;
  RC::Spectrum waves;
  if(!(in>>bins>>speedNodes>>levels>>waves.meanMagneticFieldT>>waves.alfvenSpeedMPerS
       >>waves.volumeM3>>waves.vacuumPermeabilityHPerM>>mass>>charge>>epsilon)||
      bins==0||speedNodes==0||levels==0)return false;
  waves.kEdgesPerM.resize(bins+1);
  std::vector<double> energy(bins);
  for(double& edge:waves.kEdgesPerM)if(!(in>>edge))return false;
  for(double& joules:energy)if(!(in>>joules))return false;
  for(auto& helicity:waves.magneticEnergyJ)helicity=energy;
  waves.polarizationResolved=true;
  waves.generation=1;waves.identity="B12:cell-centred-onset";
  waves.domain.authority=RC::DomainAuthority::ValidationStudy;
  waves.domain.provenance="B12 cell-centred onset comparison";
  std::vector<double> momentum(speedNodes), density(speedNodes);
  for(std::size_t i=0;i<speedNodes;++i)
    if(!(in>>momentum[i]>>density[i]))return false;
  constexpr double c=299792458.;
  std::cout<<std::setprecision(17);
  for(std::size_t level=0;level<levels;++level) {
    std::size_t requested=0;
    if(!(in>>requested))return false;
    for(int branch:{-1,1}) {
      long double power=0;
      for(std::size_t i=0;i<speedNodes;++i) {
        RC::Orbit orbit;
        orbit.branch=branch==1?RC::Branch::AlongB:RC::Branch::AgainstB;
        orbit.massKg=mass;orbit.chargeC=charge;
        orbit.waveSpeedMPerS=branch*waves.alfvenSpeedMPerS;
        const double beta=orbit.waveSpeedMPerS/c;
        orbit.waveGamma=1/std::sqrt((1-beta)*(1+beta));
        orbit.momentumInWaveFrameKgMPerS=momentum[i];
        orbit.energyInWaveFrameJ=std::hypot(mass*c,momentum[i])*c;
        orbit.invariantJ=orbit.energyInWaveFrameJ/orbit.waveGamma;
        const auto built=RC::BuildGenerator(waves,orbit,requested);
        if(!built.status.ok()) {
          std::cerr<<built.status.message<<"\n";
          return false;
        }
        const auto& g=built.generator;
        const long double alpha=orbit.waveSpeedMPerS*momentum[i]/orbit.energyInWaveFrameJ;
        const long double slope=branch*epsilon;
        std::vector<double> counts(g.centers.size()), derivative;
        for(std::size_t j=0;j<counts.size();++j) {
          const long double q=g.centers[j], h=g.edges[j+1]-g.edges[j];
          // Cell-integrated host density [m^-3]: F/a, a^{-1} =
          // Gamma (1+alpha*zeta). Integrate the resulting quadratic.
          counts[j]=density[i]*orbit.waveGamma*h/2*
              (1+(alpha+slope)*q+alpha*slope*(q*q+h*h/12));
        }
        if(!RC::ProbabilityDerivative(g,counts,&derivative).ok())return false;
        long double moment=0;
        for(std::size_t j=0;j<derivative.size();++j)
          moment+=static_cast<long double>(g.centers[j])*derivative[j];
        // p' and E' are invariant; dK/dzeta=Gamma u p'. Magnetic
        // energy receives the negative half of this kinetic moment.
        power-=waves.volumeM3*orbit.waveGamma*orbit.waveSpeedMPerS*
            momentum[i]*moment/2;
      }
      std::cout<<requested<<" "<<branch<<" "<<power<<"\n";
    }
  }
  return true;
}
}

int main(int argc,char** argv) {
  if(argc==3&&std::string(argv[1])=="--cell-onset")
    return WriteCellOnset(argv[2])?0:2;
  if(argc!=1)return 2;
  bool pass=true;
  for(int branch:{-1,1}) {
    const bool helicity=ProbeHelicity(branch);
    const bool coefficient=ProbeCoefficient(branch);
    std::printf("%s helicity branch=%d\n",helicity?"PASS":"FAIL",branch);
    std::printf("%s coefficient branch=%d\n",coefficient?"PASS":"FAIL",branch);
    pass=pass&&helicity&&coefficient;
  }
  return pass?0:1;
}
