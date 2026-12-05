#include "a5_shared_orbit_input.h"
#include "sep_finite_wave_a5_reference.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>

namespace R=SEP::Validation::FiniteWaveEnergy::A5Reference;
using R::Real;
using R::State;

namespace {
struct Direction {
  std::size_t node,target,paid;
  std::array<Real,2> perJ;
  Real representedWorkJ;
};

// Closed-form one-branch lattice for the reference-side temporal error
// study. This program links no A2/A3 kernel. For s=-1,+1, the signed rate
// is D_s(1+s h beta/2)/h^2. At the common E1 node each direction reads
// its traversed bin separately. Under C1 the arithmetic mean of both
// diffusivities replaces D_s, while the same traversed bin still pays.
std::vector<Direction> AnalyticLinks(const A5OrbitInput::Deck& d,const R::Orbit& orbit,
                                     const State& nodes,const State& a0,
                                     const std::vector<std::size_t>& faceBin,bool mean) {
  std::vector<Direction> links;
  const Real h=nodes[1]-nodes[0];
  for (std::size_t i=1;i+1<nodes.size();++i) {
    const Real z=nodes[i];
    const Real energy=orbit.gamma*(orbit.waveEnergyJ+orbit.waveSpeed*orbit.waveMomentum*z);
    const Real jac=orbit.gamma*energy*orbit.waveMomentum/(Real(d.light)*d.light);
    const Real beta=-2*z/(1-z*z)-1/z;
    for (int sign:{-1,1}) {
      const auto j=sign<0?i-1:i+1;
      const auto paid=faceBin[std::min(i,j)];
      Direction link{i,j,paid,{},d.weight*orbit.gamma*orbit.waveSpeed*orbit.waveMomentum*sign*h};
      for (std::size_t b=0;b<a0.size();++b) {
        Real share=b==paid?1:0;
        if (mean && faceBin[i-1]!=faceBin[i]) share=0.5L;
        link.perJ[b]=share*a0[b]*(1-z*z)/(z*jac)*(1+sign*h*beta/2)/(h*h);
      }
      links.push_back(link);
    }
  }
  return links;
}

void Study(const A5OrbitInput::Deck& d,const std::string& scheme,unsigned level,const char* output) {
  if (scheme!="FV" && scheme!="lattice" && scheme!="C1") throw std::invalid_argument("unknown operator");
  if (scheme=="C1" && d.waves.size()!=2) throw std::invalid_argument("C1 requires E1");
  const auto orbit=R::MakeOrbit(d.parallel,d.perpendicular,d.mass,d.light,d.alfven);
  const Real h=1/Real(level);
  const auto faces=static_cast<std::size_t>((d.upper-d.lower)*level);
  const auto n=faces+1, bins=d.waves.size();
  State nodes(n),a0(bins);
  std::vector<std::size_t> faceBin(faces);
  const Real pi=std::acos(-1.0L);
  for (std::size_t b=0;b<bins;++b)
    a0[b]=pi*d.permeability*d.charge*d.charge/(d.volume*(Real(d.edges[b+1])-d.edges[b]));
  for (std::size_t i=0;i<n;++i) nodes[i]=d.lower+i*h;
  for (std::size_t i=0;i<faces;++i)
    faceBin[i]=bins==2 && (nodes[i]+nodes[i+1])/2<0.625L?1:0;
  const auto mesh=R::MakeOrbitMesh(orbit,d.light,nodes,faceBin,a0,true,true);
  const auto links=AnalyticLinks(d,orbit,nodes,a0,faceBin,scheme=="C1");
  // Sum a signed flux into its destination, remove it at its origin, and
  // pay the traversed cell half the represented proton work (2W is total
  // wave energy). The stored absorbing endpoints have no outgoing links.
  R::EvolutionRates rates=[&](const State& y,State& dy){
    std::fill(dy.begin(),dy.end(),0);
    for(const auto& link:links) {
      Real hazard=0;
      for (std::size_t b=0;b<bins;++b) hazard+=link.perJ[b]*y[n+b];
      const Real flux=y[link.node]*hazard;
      dy[link.node]-=flux; dy[link.target]+=flux;
      dy[n+link.paid]-=link.representedWorkJ*flux/2;
    }
  };
  const auto integrate=[&](const State& y,Real t,const R::ErrorControl& control,std::vector<Real>* steps) {
    return scheme=="FV"?R::Integrate(mesh,y,t,d.weight,control,steps):
                         R::IntegrateRates(y,n,t,control,rates,steps);
  };
  const R::ErrorControl tol{1e-12L,1e-16L,1e-15L*32*d.quantum,5};
  State coarse(n+bins);
  coarse[static_cast<std::size_t>((d.start-d.lower)*level)]=1;
  std::copy(d.waves.begin(),d.waves.end(),coarse.begin()+n);
  State fine=coarse;
  Real elapsed=0;
  std::ofstream csv(output);
  csv<<std::setprecision(std::numeric_limits<Real>::max_digits10)
     <<"cut,quantity,coarse,refined,absolute_step_change,coarse_steps,fine_steps,max_fraction\n";
  for(std::size_t cut=0;cut<d.times.size();++cut) {
    std::vector<Real> grid;
    coarse=integrate(coarse,d.times[cut]-elapsed,tol,&grid);
    elapsed=d.times[cut];
    std::size_t nFine=0;
    Real maxFraction=0;
    // Retain the independent refined state across cuts. Each accepted
    // coarse step is replayed over two half-duration intervals; any extra
    // safe adaptive subdivisions are counted and recorded.
    for (const Real dt:grid) {
      auto split=tol; split.maximumStepS=dt/2;
      std::vector<Real> substeps;
      for(unsigned half=0;half<2;++half) fine=integrate(fine,dt/2,split,&substeps);
      nFine+=substeps.size();
      maxFraction=std::max(maxFraction,*std::max_element(substeps.begin(),substeps.end())/dt);
    }
    if (grid.empty() || nFine<2*grid.size() || maxFraction>0.5L)
      throw std::runtime_error("accepted-step bisection failed");
    for (const auto& y:{&coarse,&fine})
      if (std::abs(std::accumulate(y->begin(),y->begin()+n,0.0L)-1)>1e-13L)
        throw std::runtime_error("probability mass check failed");
    const auto emit=[&](const std::string& observable,Real x,Real y) {
      csv<<cut+1<<','<<observable<<','<<x<<','<<y<<','<<std::abs(x-y)<<','
         <<grid.size()<<','<<nFine<<','<<maxFraction<<'\n';
    };
    emit("stopped",coarse[0]+coarse[n-1],fine[0]+fine[n-1]);
    for(std::size_t b=0;b<bins;++b)
      emit("omega"+std::to_string(bins-1-b),coarse[n+b]/d.quantum,fine[n+b]/d.quantum);
  }
  csv.close();
  if (!csv) throw std::runtime_error("could not write temporal study");
}
}

int main(int argc,char** argv) {
  try {
    if(argc!=5) throw std::invalid_argument("usage: a5-orbit-time DECK SCHEME INVERSE_H OUTPUT.csv");
    const std::string level=argv[3];
    for(unsigned h:{32U,64U,128U,256U,512U,1024U}) if(level==std::to_string(h)) {
      Study(A5OrbitInput::Read(argv[1]),argv[2],h,argv[4]); return 0;
    }
    throw std::invalid_argument("unknown A5 pitch mesh");
  } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
