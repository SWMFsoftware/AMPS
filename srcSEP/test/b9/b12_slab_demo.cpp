// Deterministic mean-field driver for the compiled Track A and B collision
// kernels on the same isolated slab. This executable has no PIC host,
// macroparticle noise, advection, focusing, cascade or boundary injection.
#include "sep_resonant_collision.h"
#include "sep_b9_legacy_exchange.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
namespace RC = SEP::Transport::ResonantCollision;
namespace B = SEP::Turbulence::LegacyExchange;
namespace Rates = SEP::Turbulence::LegacyRates;
using Real = long double;
using Vector = std::vector<Real>;
using Payment = std::vector<std::pair<std::size_t, Real>>;

void Require(const SEP::Transport::Status& status) {
  if (!status.ok()) throw std::runtime_error(status.message);
}

struct Panel {
  Vector pitch, counts, hostVelocity, kinetic;
  std::vector<Payment> magneticPayment;
  RC::Orbit aOrbit;
  B::PitchMesh bMesh;
};

// This primitive integrates F/a in pitch exactly. The controlled wave-frame
// F is proportional to 1 + dipole*mu + quadrupole*(mu²-1/3). The boost from
// a wave-frame to a common host time introduces 1/a = Gamma_A(1+alpha*mu).
// Normalize the host count explicitly so both meshes start at the same nV.
Real HostPrimitive(Real mu, Real alpha, Real dipole, Real quadrupole) {
  const Real a = 1-quadrupole/3, b = dipole, c = quadrupole;
  return mu*(a+mu*((b+alpha*a)/2+mu*((c+alpha*b)/3+mu*(alpha*c/4))));
}

Vector Advance(const Vector& left, const Vector& right, const Vector& counts, Real dt) {
  // Backward Euler on dN/dt=Q^T N with reflecting zero-rate faces. This
  // tridiagonal M-matrix preserves nonnegative cell populations on the very
  // uneven pitch mesh at mapped resonance edges. The implicit face flux
  // integrated over dt is used unchanged in the wave payment below.
  Vector upper(counts.size()), result(counts.size());
  Real previousUpper = 0, previousCount = 0;
  for (std::size_t i=0; i<counts.size(); ++i) {
    const Real lower = i ? -dt*right[i-1] : 0;
    const Real diagonal = 1+dt*(left[i]+right[i])-lower*previousUpper;
    if (!(diagonal>0)) throw std::runtime_error("nonpositive implicit pivot");
    upper[i] = i+1<counts.size() ? -dt*left[i+1]/diagonal : 0;
    result[i] = (counts[i]-lower*previousCount)/diagonal;
    previousUpper = upper[i];
    previousCount = result[i];
  }
  for (std::size_t i=counts.size()-1; i>0; --i) result[i-1]-=upper[i-1]*result[i];
  return result;
}

struct Demo {
  B::Frame frame;
  RC::Spectrum spectrum;
  B::FrozenWaves legacy;
  Vector aSeed, bSeed, momentum, density;
  Real volume = 0, dipole = 0, quadrupole = 0;
  int cells = 0, hostStep = 0, duration = 0;
  Real KinematicSlope(std::size_t i) const {return frame.gamma*frame.alfven*momentum[i];}

  explicit Demo(std::istream& in) {
    Rates::Background plasma;
    std::size_t bins, speeds;
    if (!(in>>cells>>hostStep>>duration>>bins>>speeds>>plasma.magneticFieldT>>
          plasma.massDensityKgPerM3>>plasma.protonMassKg>>plasma.protonChargeC>>
          plasma.lightSpeedMPerS>>plasma.permeability>>volume>>dipole>>quadrupole) ||
        bins<2 || speeds<2 || cells<2 || hostStep<1 || duration%hostStep)
      throw std::runtime_error("invalid common slab deck");
    Require(B::PrepareFrame(plasma,1,1,&frame));
    spectrum.volumeM3=legacy.volumeM3=volume;
    spectrum.meanMagneticFieldT=plasma.magneticFieldT;
    spectrum.alfvenSpeedMPerS=frame.alfven;
    spectrum.vacuumPermeabilityHPerM=plasma.permeability;
    spectrum.polarizationResolved=true;
    spectrum.identity="B12 controlled stationary demonstrator";
    spectrum.generation=1;
    spectrum.domain.authority=RC::DomainAuthority::ValidationStudy;
    spectrum.domain.provenance="stationary one-branch proton slab";
    spectrum.kEdgesPerM.resize(bins+1);
    for (auto& edge:spectrum.kEdgesPerM) in>>edge;
    aSeed.resize(bins);
    bSeed.resize(Rates::SpectralBins);
    for (auto& energy:aSeed) in>>energy;
    for (auto& energy:bSeed) in>>energy;
    momentum.resize(speeds);
    density.resize(speeds);
    for (std::size_t i=0; i<speeds; ++i) in>>momentum[i]>>density[i];
    if (!in) throw std::runtime_error("incomplete common slab deck");
  }

  void ReadRates(Panel& panel, bool a, Vector& left, Vector& right) const {
    if (a) {
      const auto built=RC::BuildGenerator(spectrum,panel.aOrbit,cells);
      Require(built.status);
      const auto& g=built.generator;
      if (g.centers.size()!=panel.pitch.size() ||
          !std::equal(g.centers.begin(),g.centers.end(),panel.pitch.begin()))
        throw std::runtime_error("A pitch mesh changed when only wave energies changed");
      left.assign(g.leftRatePerS.begin(),g.leftRatePerS.end());
      right.assign(g.rightRatePerS.begin(),g.rightRatePerS.end());
    } else {
      std::vector<B::LinkRates> rates;
      Require(B::RateTable(frame,panel.bMesh,legacy,&rates));
      for (const auto& rate:rates) {
        left.push_back(rate.leftPerS);
        right.push_back(rate.rightPerS);
      }
    }
  }

  Panel InitPanel(std::size_t i, bool a) const {
    Panel panel;
    const auto& plasma=frame.plasma;
    const Real c=plasma.lightSpeedMPerS;
    const Real mc=plasma.protonMassKg*c;
    const Real energy=std::hypot(mc,momentum[i])*c;
    const Real alpha=frame.alfven*momentum[i]/energy;
    if (a) {
      auto& orbit=panel.aOrbit;
      orbit.massKg=plasma.protonMassKg;
      orbit.chargeC=plasma.protonChargeC;
      orbit.waveSpeedMPerS=frame.alfven;
      orbit.waveGamma=frame.gamma;
      orbit.energyInWaveFrameJ=energy;
      orbit.momentumInWaveFrameKgMPerS=momentum[i];
      orbit.invariantJ=orbit.energyInWaveFrameJ/orbit.waveGamma;
      const auto built=RC::BuildGenerator(spectrum,orbit,cells);
      Require(built.status);
      const auto& g=built.generator;
      panel.pitch.assign(g.centers.begin(),g.centers.end());
      panel.magneticPayment.resize(g.conductance.size());
      for (std::size_t j=0; j<panel.pitch.size(); ++j) {
        panel.counts.push_back(HostPrimitive(g.edges[j+1],alpha,dipole,quadrupole)-
                               HostPrimitive(g.edges[j],alpha,dipole,quadrupole));
        if (j==g.conductance.size() || g.conductance[j]==0) continue;
        // A's elastic proposal splits a move at the exact physical bin
        // edges. Retain that kernel's SI debit per physical proton.
        const auto jump=RC::ProposeJump(g,g.centers[j],g.centers[j+1],1);
        Require(jump.status);
        for (const auto& entry:jump.exchange) {
          const std::size_t channel=static_cast<std::size_t>(entry.helicity)*aSeed.size()+entry.bin;
          panel.magneticPayment[j].emplace_back(channel,entry.magneticEnergyChangeJ);
        }
      }
    } else {
      Require(B::BuildPitchMesh(frame,momentum[i],2.0/cells,&panel.bMesh));
      const auto& mesh=panel.bMesh;
      panel.pitch=mesh.pitch;
      panel.magneticPayment.resize(mesh.linkBin.size());
      for (std::size_t j=0; j<panel.pitch.size(); ++j) {
        const Real mu=panel.pitch[j];
        const Real lo=j && mesh.linkBin[j-1]>=0 ? (mu+panel.pitch[j-1])/2 : mu;
        const Real hi=j<mesh.linkBin.size() && mesh.linkBin[j]>=0 ? (mu+panel.pitch[j+1])/2 : mu;
        panel.counts.push_back(HostPrimitive(hi,alpha,dipole,quadrupole)-
                               HostPrimitive(lo,alpha,dipole,quadrupole));
        if (j==mesh.linkBin.size() || mesh.linkBin[j]<0) continue;
        // The B9 wall-bounded jump is at constant p' and pays its marked
        // midpoint owner. Total wave work is twice the magnetic debit.
        const Real payment=-KinematicSlope(i)*(panel.pitch[j+1]-mu)/2;
        panel.magneticPayment[j].emplace_back(legacy.resolved?mesh.linkBin[j]:0,payment);
      }
      // Keep the physical gap population. Its modes have zero rate and
      // enter the reported streaming and particle count at quadrature nodes.
      for (std::size_t j=0; j<mesh.linkBin.size(); ++j) {
        if (mesh.linkBin[j]>=0) continue;
        const Real lo=mesh.pitch[j], hi=mesh.pitch[j+1], half=(hi-lo)/2;
        for (Real sign:{-1.L,1.L}) {
          const Real mu=(lo+hi)/2+sign*half/std::sqrt(3.L);
          panel.pitch.push_back(mu);
          panel.counts.push_back(half*(1+alpha*mu)*(1+dipole*mu+quadrupole*(mu*mu-1.L/3)));
        }
      }
    }
    const Real norm=std::accumulate(panel.counts.begin(),panel.counts.end(),0.L);
    for (Real& count:panel.counts) count*=density[i]*volume/norm;
    for (Real mu:panel.pitch) {
      const auto v=B::Encode(frame,momentum[i],mu);
      B::Orbit point;
      Require(B::Decode(frame,v,&point));
      panel.hostVelocity.push_back(v.parallel);
      // Constant-p' kinetic energy changes exactly as Gamma_A v_A p' dmu.
      // Evaluate K independently from the decoded physical momentum as a
      // cross-check of the face debit, not from accumulated wave changes.
      panel.kinetic.push_back(point.kinetic);
    }
    return panel;
  }

  void Run(int model, bool frozen) {
    const bool a=model==0;
    legacy.resolved=model==1;
    Vector waves;
    if (a) {
      for (auto& branch:spectrum.magneticEnergyJ) branch.assign(aSeed.size(),0);
      for (std::size_t h=0; h<2; ++h) for (Real seed:aSeed) waves.push_back(seed/2);
    } else if (legacy.resolved) {
      waves=bSeed;
    } else {
      waves={std::accumulate(bSeed.begin(),bSeed.end(),0.L)};
    }
    const Vector seed=waves;
    auto publish=[&]() {
      for (Real energy:waves)
        if (!std::isfinite(energy) || energy<0) throw std::runtime_error("unpayable magnetic reservoir");
      if (a) for (std::size_t h=0; h<2; ++h) for (std::size_t j=0; j<aSeed.size(); ++j)
        spectrum.magneticEnergyJ[h][j]=waves[h*aSeed.size()+j];
      else std::copy(waves.begin(),waves.end(),legacy.magneticJ.begin());
    };
    publish();
    std::vector<Panel> panels;
    for (std::size_t i=0; i<momentum.size(); ++i) panels.push_back(InitPanel(i,a));
    const auto base=panels;
    Real holding=0;
    for (int time=0; time<=duration; time+=hostStep) {
      if (time==0 || time==100 || time==400 || time==1200 || time==duration) {
        Real work=0, stream=0, particles=0;
        for (std::size_t i=0; i<panels.size(); ++i) {
          const auto& panel=panels[i];
          for (std::size_t j=0; j<panel.counts.size(); ++j) {
            particles+=panel.counts[j];
            stream+=panel.hostVelocity[j]*panel.counts[j]/volume;
            work+=panel.kinetic[j]*(panel.counts[j]-base[i].counts[j]);
          }
        }
        Real change=0;
        for (std::size_t j=0; j<waves.size(); ++j) change+=waves[j]-seed[j];
        const Real residual=work+2*change-holding;
        std::cout<<model<<' '<<frozen<<' '<<time<<' '<<work<<' '<<change<<' '
                 <<stream<<' '<<particles<<' '<<holding<<' '<<residual;
        for (Real energy:waves) std::cout<<' '<<energy;
        std::cout<<'\n';
      }
      if (time==duration) break;
      Vector debit(waves.size(),0);
      for (auto& panel:panels) {
        Vector left,right;
        ReadRates(panel,a,left,right);
        const std::size_t active=left.size();
        const auto next=Advance(left,right,Vector(panel.counts.begin(),panel.counts.begin()+active),hostStep);
        for (std::size_t j=0; j+1<active; ++j) {
          const Real crossings=hostStep*(right[j]*next[j]-left[j+1]*next[j+1]);
          for (const auto& payment:panel.magneticPayment[j])
            debit[payment.first]+=crossings*payment.second;
        }
        std::copy(next.begin(),next.end(),panel.counts.begin());
      }
      if (frozen) {
        holding-=2*std::accumulate(debit.begin(),debit.end(),0.L);
      } else {
        for (std::size_t j=0; j<waves.size(); ++j) waves[j]+=debit[j];
        publish();
      }
    }
  }
};
}  // namespace

int main(int argc,char** argv) {
  if (argc!=2) return 2;
  try {
    std::ifstream input(argv[1]);
    Demo demo(input);
    std::cout<<std::setprecision(18);
    for (int model=0; model<3; ++model) for (bool frozen:{false,true}) demo.Run(model,frozen);
  } catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
