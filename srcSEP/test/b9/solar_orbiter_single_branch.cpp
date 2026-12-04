// Emit a deterministic one-branch host-time preparation, its native pitch
// grid, and the compiled generator. Both +/- pitch hemispheres on the active
// + wave branch are retained. This fixture does not change the two-branch
// initialization or any production scattering, stepping or acceptance law.
#include "sep_b9_legacy_exchange.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace E=SEP::Turbulence::LegacyExchange;
namespace R=SEP::Turbulence::LegacyRates;

namespace {
void Check(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }

// Exact integral of H(mu)=(1+eps*mu) E_pl/E' across one clipped dual
// volume [l,r], divided by 2 for unit pitch probability. Both the initial
// wave-frame law and E_pl/E'=gamma_A(1+u*mu) are linear in mu. Integrating
// the product in midpoint coordinates avoids subtracting close cube terms.
long double Mass(long double l,long double r,long double u,long double ga,long double eps) {
  const long double mid=(l+r)/2,width=r-l;
  return ga*width/2*((1+eps*mid)*(1+u*mid)+eps*u*width*width/12);
}
}

int main() {
  try {
    R::Background b;
    double volume,spacing;
    unsigned requests;
    Check(bool(std::cin>>b.magneticFieldT>>b.massDensityKgPerM3>>b.protonMassKg>>
               b.protonChargeC>>b.permeability>>b.lightSpeedMPerS>>volume>>spacing>>requests),
          "invalid one-branch slab packet");
    E::Frame frame;
    Check(E::PrepareFrame(b,1,1,&frame).ok(),"one-branch frame");
    E::FrozenWaves waves;
    waves.resolved=true;
    waves.volumeM3=volume;
    const auto total=R::SupportedSlabBand(-1).shapeIntegralPerM;
    for (std::size_t i=0;i<R::SpectralBins;++i)
      waves.magneticJ[i]=R::SupportedSlabBand(i).shapeIntegralPerM/total; // 1 magnetic J
    std::cout<<std::setprecision(20);
    for (unsigned id=0;id<requests;++id) {
      int branch,wall;
      long double p,x;
      Check(bool(std::cin>>branch>>p>>x>>wall),"missing orbit");
      // For the old sparse control, recover its explicitly declared wall
      // BEFORE transforming the inactive-frame phase to the active frame.
      // A tagged canonical wall is resolved from its own speed-dependent
      // mesh. Its unencoded pitch cannot be silently rounded onto another.
      if (wall) {
        E::PitchMesh original;
        Check(E::BuildPitchMesh(frame,p,spacing,&original).ok(),"sparse wall mesh");
        bool found=false;
        for (std::size_t i=1;i<original.linkBin.size();++i) {
          const auto inside=original.linkBin[wall==1 ? i : i-1];
          const auto outside=original.linkBin[wall==1 ? i-1 : i];
          if (wall*original.pitch[i]>0 && inside>=0 && outside<0) {
            Check(!found,"ambiguous sparse wall");
            found=true;
            x=original.pitch[i];
          }
        }
        Check(found,"missing sparse wall");
      }
      const long double c=b.lightSpeedMPerS;
      if (branch<0) {
        const auto energy=std::hypot(b.protonMassKg*c*c,p*c);
        const auto ga2=frame.gamma*frame.gamma;
        const auto parallel=-((2*ga2-1)*p*x+2*ga2*frame.alfven*energy/(c*c));
        p=std::hypot(parallel,p*std::sqrt((1-x)*(1+x)));
        x=parallel/p;
      }
      E::PitchMesh mesh;
      std::vector<E::LinkRates> rates;
      Check(E::BuildPitchMesh(frame,p,spacing,&mesh).ok(),"canonical pitch grid");
      Check(E::RateTable(frame,mesh,waves,&rates).ok(),"canonical rates");
      E::BranchJumps tagged;
      Check(E::OutgoingSlabJumps(frame,p,x,spacing,waves,&tagged).ok(),"tagged outgoing rates");
      const auto index=[&](long double mu) {
        return std::lower_bound(mesh.pitch.begin(),mesh.pitch.end(),mu)-mesh.pitch.begin();
      };
      std::cout<<"G "<<id<<" "<<p<<" "<<x<<" "<<index(tagged.left.destinationPitch)
               <<" "<<tagged.left.hostRatePerS<<" "<<index(tagged.right.destinationPitch)
               <<" "<<tagged.right.hostRatePerS<<" "<<mesh.pitch.size()<<"\n";
      const auto energy=std::hypot(b.protonMassKg*c*c,p*c);
      const auto u=frame.alfven*p/energy; // v_A v'/c^2
      for (std::size_t i=0;i<mesh.pitch.size();++i) {
        const auto mu=mesh.pitch[i];
        const bool left=i>0 && mesh.linkBin[i-1]>=0;
        const bool right=i<mesh.linkBin.size() && mesh.linkBin[i]>=0;
        // Interior dual edges bisect neighboring nodes. At a reflecting
        // spectral wall the passive side contributes no mass to the wall.
        // Here k_min falls beyond |mu|=1: the single disconnected state
        // at zero represents the entire inactive gap, with zero rates.
        const auto l=left ? (mu+mesh.pitch[i-1])/2 : mu;
        const auto r=right ? (mu+mesh.pitch[i+1])/2 : mu;
        long double lo=l,hi=r;
        if (!left && !right) {
          Check(mu==0 && i>0 && i+1<mesh.pitch.size(),"uncertified passive component");
          lo=mesh.pitch[i-1]; hi=mesh.pitch[i+1];
        }
        const auto invariant=(hi-lo)*frame.gamma*(1+u*mu)/2;
        std::cout<<"N "<<mu<<" "<<rates[i].leftPerS<<" "<<rates[i].rightPerS<<" "
                 <<invariant<<" "<<Mass(lo,hi,u,frame.gamma,0)<<" "
                 <<Mass(lo,hi,u,frame.gamma,.2L)<<"\n";
      }
    }
  } catch (const std::exception& e) {std::cerr<<e.what()<<"\n"; return 1;}
}
