#ifndef SRCSEP_B9_LEGACY_EXCHANGE_ORACLE_H
#define SRCSEP_B9_LEGACY_EXCHANGE_ORACLE_H

#include "../../util/sep_b9_legacy_exchange.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace B9Oracle {

inline long double Shape(long double hostK) {
  // The reviewed B6 slab has bendover length 10^7 m. S is dimensionless.
  const long double x=1e7L*hostK;
  return std::pow(1+x*x,-5.0L/6);
}

inline long double ShapeIntegral(long double low,long double high) {
  if (high<=low) return 0;
  // Independently integrate S(k) dk in log k. The Jacobian is k, so
  // the result is in m^-1. The production evaluator uses different quadrature.
  constexpr int panels=4096;
  const long double step=std::log(high/low)/panels;
  long double sum=low*Shape(low)+high*Shape(high);
  for (int i=1;i<panels;++i) {
    const long double k=low*std::exp(i*step);
    sum+=(i%2==0 ? 2 : 4)*k*Shape(k);
  }
  return step*sum/3;
}

inline SEP::Turbulence::LegacyExchange::LinkRates ExpectedRates(
    const SEP::Turbulence::LegacyRates::Background& plasma,
    const SEP::Turbulence::LegacyExchange::PitchMesh& mesh,
    const SEP::Turbulence::LegacyExchange::FrozenWaves& wave,std::size_t state) {
  using namespace SEP::Turbulence;
  using LegacyRates::SpectralBins;
  // Share the declared grid coordinates. Integrate the reference shape
  // over the intersection with the independently declared physical band.
  static const auto integrals=[] {
    const auto edges=LegacyRates::SpectralEdgesPerM();
    std::array<long double,SpectralBins+1> result{};
    for (std::size_t i=0;i<SpectralBins;++i)
      result[i]=ShapeIntegral(std::max(2e-8L,static_cast<long double>(edges[i])),
                             std::min(8e-7L,static_cast<long double>(edges[i+1])));
    result.back()=ShapeIntegral(2e-8L,8e-7L);
    return result;
  }();
  const long double mu=mesh.pitch[state];
  const bool left=state>0 && mesh.linkBin[state-1]>=0;
  const bool right=state<mesh.linkBin.size() && mesh.linkBin[state]>=0;
  const long double dl=left ? mu-mesh.pitch[state-1] : 0;
  const long double dr=right ? mesh.pitch[state+1]-mu : 0;
  LegacyExchange::LinkRates expected;
  if (dl+dr==0) return expected;

  // D' = pi Omega/(2 gamma' rho v_A^2) (1-mu_face^2) k' W'_eta.
  // k'=|q|B/(p'|mu_face|), k=gamma_A k', and W'_eta=(E_B/V) S(k) /
  // (gamma_A integral S dk) in J m^-2 for the equal-harmonic closure.
  // Convert the pitch-link rate from s'^-1 to host s^-1 with E'/E.
  const long double c=plasma.lightSpeedMPerS;
  const long double mass=plasma.protonMassKg;
  const long double vA=plasma.magneticFieldT/std::sqrt(
      static_cast<long double>(plasma.permeability)*plasma.massDensityKgPerM3);
  const long double gammaA=1/std::sqrt(1-vA*vA/(c*c));
  const long double mcsq=mass*c*c;
  const long double ePrime=std::hypot(mcsq,mesh.momentum*c);
  const long double eHost=gammaA*(ePrime+vA*mesh.momentum*mu);
  const long double qB=plasma.protonChargeC*static_cast<long double>(plasma.magneticFieldT);
  constexpr long double pi=3.141592653589793238462643383279502884L;
  const long double prefactor=(pi/2)*(qB/mass)*(mcsq/ePrime)/
      (plasma.massDensityKgPerM3*vA*vA);
  auto rate=[&](long double face,long double distance,std::size_t bin) {
    const long double primedK=qB/(mesh.momentum*std::abs(face));
    const long double density=wave.magneticJ[wave.resolved ? bin : 0]/wave.volumeM3;
    const long double power=density*Shape(gammaA*primedK)/
        (gammaA*integrals[wave.resolved ? bin : SpectralBins]);
    return (ePrime/eHost)*prefactor*(1-face*face)*primedK*power/(distance*((dl+dr)/2));
  };
  if (left) expected.leftPerS=rate(mu-dl/2,dl,mesh.linkBin[state-1]);
  if (right) expected.rightPerS=rate(mu+dr/2,dr,mesh.linkBin[state]);
  return expected;
}

// This arithmetic-only relative allowance is well below the smallest B6
// clock omission (~1.4e-8). For a forbidden link it requires exact zero.
constexpr long double RateRelativeTolerance=1e-13L;

}  // namespace B9Oracle

#endif
