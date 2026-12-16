// Cost/physics sizing companion to BASTILLE_TIME_DEPENDENT_SHOCK_PROPOSAL.md.
// This is a local parameter sweep, with no scored criterion or particle run.
// It reads the actual reduced-front MHD classifier, compression spectrum and
// mean-field Bohm coefficient. No GOES flux enters any source calculation.
#include "shock_front/provider.h"
#include "sep_coronal_cme/constants.h"
#include "sep_coronal_cme/particle_source.h"
#include "parallel_diffusion.h"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
namespace CME = SEP::CoronalCME;
namespace SF = SEP::CoronaSwcme::ShockFront;
namespace PD = SEP::ParallelDiffusion;
namespace K = SEP::CoronalCME::Constants;
constexpr double c = K::kSpeedOfLightMPerS;
constexpr double mevJ = 1.e6*K::kElementaryChargeC;
constexpr double restJ = K::kProtonMassKg*c*c;
constexpr double startJ = 0.1*mevJ;
constexpr double targetJ = 100.*mevJ;
constexpr double auM = 149597870700.;

// These momenta are in the local plasma frame. The configured spectral
// support limit (3 GeV in the original pilot) does not set the shock age.
double momentum(double kineticJ) {
  return std::sqrt(kineticJ*(kineticJ+2*restJ))/c;
}

double bohm(const CME::Vec3& fieldT,double multiplier) {
  PD::ModelConfiguration model;
  model.model=PD::ModelId::Bohm;
  model.bohm.fieldDefinition=PD::BohmFieldDefinition::MeanField;
  model.bohm.etaB=multiplier;
  PD::LocalState state;
  state.meanFieldT=std::array<double,3>{{fieldT.x,fieldT.y,fieldT.z}};
  PD::ParticleState proton;
  proton.massKg=K::kProtonMassKg;
  proton.chargeC=K::kElementaryChargeC;
  proton.momentumKgMPerS=momentum(targetJ);
  const auto result=PD::Evaluate(proton,state,model);
  if(!result.status.ok()||!result.kappaParallelM2PerS||
      !std::isfinite(*result.kappaParallelM2PerS)||*result.kappaParallelM2PerS<=0)
    throw std::runtime_error("unavailable mean-field Bohm coefficient");
  return *result.kappaParallelM2PerS;
}

// Reuse the July 15 near-exposure geometry as a single local scale. These
// are the review-11 boundary medians and direction of the vector mean in
// GSE. Each sweep holds the plasma fixed to isolate the effect of changing
// V_n. None of these points is a coronal observation or trajectory.
void sweep(std::ostream& out,double protonK) {
  const auto normal=CME::Unit({-.93,.26,.26});
  const auto b=CME::Unit({8.69601479289941,2.9890325443787,-3.6721834319526603});
  constexpr double densityM3=3.77e6, electronK=2.e5;
  CME::MhdPrimitiveState up;
  up.velocityMPerS={-582500.,0.,0.};
  up.magneticFieldT=9.8618368708738e-9*b;
  up.massDensityKgM3=K::kProtonMassKg*densityM3;
  up.pressurePa=densityM3*K::kBoltzmannJPerK*(protonK+electronK);
  const double p=momentum(targetJ);
  const double v=p*c*c/(restJ+targetJ);
  for(double speed:{900.e3,1150.e3,1600.e3}) {
    const auto result=SF::EvaluateLocalJump(up,normal,speed,5./3.,1.e-6,1.e-8,1.e-15);
    if(!result.ok())throw std::runtime_error(result.status.message);
    const auto& front=result.value;
    if(front.status!=SF::FrontStatus::SolvedFastShock||!front.downstreamValid)
      throw std::runtime_error("no usable fast jump for local sizing: "+front.reason);
    const auto& down=front.jump.downstream;
    const double u1=front.inflowMPerS;
    const double u2=speed-CME::Dot(down.velocityMPerS,normal);
    if(!(u1>u2&&u2>0))throw std::runtime_error("invalid normal inflows");
    const auto law=CME::MomentumSpectrum::LocalCompressionDsa(
        momentum(startJ),momentum(3000.*mevJ),front.jump.compressionRatio);
    if(!law.ok())throw std::runtime_error(law.status.message);
    const double q=2-law.value.NumberExponent();
    for(double eta:{1.,3.}) {
      // Isotropic accelerator diffusion only. The field-line transport law
      // outside the release surface remains independent of these choices.
      const double k1=bohm(up.magneticFieldT,eta), k2=bohm(down.magneticFieldT,eta);
      const double tLogP=3.*(k1/u1+k2/u2)/(u1-u2);
      // dT/dt=p v/t_logp is constant at fixed front state because both
      // coefficients are proportional to p v. The age ignores escape.
      const double age=(targetJ-startJ)*tLogP/(p*v);
      for(double length:{5.e7,1.e8,2.e8,0.01*auM}) {
        // Solve kappa_1/u_1=L by scaling the actual coefficient at 100 MeV.
        // For H=pv, the positive kinetic energy root is
        // (H-2mc^2+sqrt(H^2+4m^2c^4))/2. Rationalize to avoid cancellation.
        const double H=p*v*(length*u1/k1);
        const double escape=.5*H*(1.+H/(std::hypot(H,2.*restJ)+2.*restJ));
        out<<speed/1000<<','<<u1/1000<<','<<front.fastMach<<','
           <<front.jump.compressionRatio<<','<<q<<','<<eta<<','
           <<CME::Norm(down.magneticFieldT)*1.e9<<','<<tLogP/3600<<','
           <<age/3600<<','<<k1/u1/auM<<','<<length<<','<<escape/mevJ<<','
           <<front.jump.residuals.maximum<<','<<protonK<<','<<electronK<<'\n';
      }
    }
  }
}
} // namespace

int main() {
  try {
    std::ostringstream rows;
    rows<<std::setprecision(12)
        <<"normal_speed_km_s,inflow_km_s,fast_mach,compression,q,eta_B,"
          "downstream_B_nT,t_logp_100MeV_h,age_0p1_to_100MeV_h,"
          "upstream_diffusion_length_100MeV_AU,escape_distance_m,"
          "escape_energy_MeV,RH_residual,proton_K,electron_K\n";
    // Preserve the review's original illustrative temperature first.
    // SOHO/CELIAS PM Vth_p is the MOST PROBABLE speed, sqrt(2 k_B T_p/m_p).
    // Use its near-window median for a second sweep with T_e held fixed.
    // No assumption about the electron or coronal temperature follows from PM.
    sweep(rows,2.e5);
    constexpr double mostProbableMPerS=92.e3;
    sweep(rows,K::kProtonMassKg*mostProbableMPerS*mostProbableMPerS/
        (2*K::kBoltzmannJPerK));
    std::cout<<rows.str();
    return std::cout ? 0 : 1;
  } catch(const std::exception& e) {
    std::cerr<<"Bastille shock sizing stopped. "<<e.what()<<'\n';
    return 1;
  }
}
