#include "sep_coronal_cme/constants.h"
#include "sep_coronal_cme/matched_shock_transport.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace CME=SEP::CoronalCME;
namespace K=SEP::CoronalCME::Constants;
constexpr double initialSeedMeV=.1, seedFraction=1e-6;
constexpr double restJ=K::kProtonMassKg*K::kSpeedOfLightMPerS*K::kSpeedOfLightMPerS;
constexpr double eMeV=1e6*K::kElementaryChargeC;
constexpr double precursorM=1e8, transitionM=1e8;
constexpr double energyLimit=.01;

void Require(bool condition,const std::string& message) {
  if(!condition)throw std::runtime_error(message);
}
double Momentum(double energyJ) {
  return std::sqrt(energyJ*(energyJ+2*restJ))/K::kSpeedOfLightMPerS;
}
double Energy(double momentum) {
  const double pc=momentum*K::kSpeedOfLightMPerS;
  return pc*pc/(std::hypot(pc,restJ)+restJ);
}
double Blend(double left,double right,double phase) {return left+(right-left)*phase;}

struct Node { double radius,u,b; };
struct Frame {
  double time,contact,shock,outer,nProton,rho;
  std::array<std::vector<Node>,2> side;  // downstream, upstream
};

Node Sample(const std::vector<Node>& profile,double fraction) {
  const double r=Blend(profile.front().radius,profile.back().radius,fraction);
  if(r<=profile.front().radius)return profile.front();
  if(r>=profile.back().radius)return profile.back();
  const auto it=std::upper_bound(profile.begin(),profile.end(),r,
      [](double x,const Node& n){return x<n.radius;});
  const auto& a=*(it-1);const auto& b=*it;
  const double z=(r-a.radius)/(b.radius-a.radius);
  return {r,Blend(a.u,b.u,z),Blend(a.b,b.b,z)};
}

// Interpolate a prescribed radial side on its own moving domain. Normalized
// side coordinates prevent temporal interpolation across the moving shock.
struct Slice {
  const Frame& a;const Frame& b;double z;
  double radius() const {return Blend(a.shock,b.shock,z);}
  double contact() const {return Blend(a.contact,b.contact,z);}
  double outer() const {return Blend(a.outer,b.outer,z);}
  Node At(double x,bool upstream) const {
    const auto i=static_cast<std::size_t>(upstream);
    const double width=upstream?outer()-radius():radius()-contact();
    const double fraction=upstream?-x/width:1.-x/width;
    Require(fraction>=-1e-12&&fraction<=1.+1e-12,"sample outside the moving piston side");
    // Allow endpoint roundoff only. Positions and speeds remain in the
    // solar radial frame, with the Transport coordinate increasing inward.
    const auto left=Sample(a.side[i],fraction),right=Sample(b.side[i],fraction);
    return {radius()-x,Blend(left.u,right.u,z),Blend(left.b,right.b,z)};
  }
};

std::vector<double> Grid(const Slice& s,int n,double half) {
  // A single narrow cell is centered on the selected compression. Graded
  // spacing resolves the imposed scattering transition while keeping both
  // piston material boundaries in the same finite-volume solve.
  constexpr double grade=8.;
  Require(s.radius()-s.contact()>2*half&&s.outer()-s.radius()>precursorM+transitionM&&
          half<precursorM,
          "radial domain has insufficient plasma on one side");
  auto distance=[&](int i,double span) {
    return half+(span-half)*std::expm1(grade*i/n)/std::expm1(grade);
  };
  std::vector<double> face;
  for(int i=n;i>=0;--i)face.push_back(-distance(i,s.outer()-s.radius()));
  for(int i=0;i<=n;++i)face.push_back(distance(i,s.radius()-s.contact()));
  return face;
}

double Area(double r,double omega) {return omega*r*r;}
double Volume(double lo,double hi,double omega) {
  return omega*(hi-lo)*(hi*hi+hi*lo+lo*lo)/3.;
}

CME::ShockTubeMetric Metric(const Slice& mid,const std::vector<double>& first,
    const std::vector<double>& last,const std::vector<double>& middle,
    double r0,double r1,double dt,double omega,const std::vector<double>& momentum,
    std::size_t shock,bool active) {
  CME::ShockTubeMetric m;
  const auto count=middle.size()-1;
  m.shockNormalAreaM2=Area(mid.radius(),omega);m.emptyDownstreamInflow=true;
  std::vector<double> flux,center;
  for(std::size_t i=0;i<middle.size();++i) {
    const auto node=mid.At(middle[i],middle[i]<0);
    const double meshU=((r1-r0)-(last[i]-first[i]))/dt;
    m.faceAreaM2.push_back(Area(node.radius,omega));
    // At the piston and far wind face the gas and surface are comoving.
    // Their imposed relative advection is exactly zero. The upstream
    // particle boundary still has absorbing diffusion.
    const bool boundary=i==0||i==count;
    m.faceRelativeVelocityMPerS.push_back(boundary?0.:meshU-node.u);
    flux.push_back(node.u*m.faceAreaM2.back());
    if(i==count)continue;
    m.beginVolumeM3.push_back(Volume(r0-first[i+1],r0-first[i],omega));
    m.endVolumeM3.push_back(Volume(r1-last[i+1],r1-last[i],omega));
    center.push_back(active&&i==shock?0.:(middle[i]+middle[i+1])/2.);
  }
  for(std::size_t i=0;i<count;++i) {
    double expansion=flux[i]-flux[i+1];
    // Subtract the selected discontinuity from the smooth momentum
    // operator for every arm. R1/R2 charge it in AdvanceTubeShock.
    // R0 suppresses that work, with all other flow coefficients shared.
    if(i==shock)expansion-=m.shockNormalAreaM2*(mid.At(0.,true).u-mid.At(0.,false).u);
    m.smoothDivergencePerS.push_back(expansion/
        Volume(mid.radius()-middle[i+1],mid.radius()-middle[i],omega));
  }
  for(std::size_t j=0;j+1<momentum.size();++j) {
    const double p=std::sqrt(momentum[j]*momentum[j+1]);
    const double v=K::kSpeedOfLightMPerS*(p*K::kSpeedOfLightMPerS)/
        std::hypot(restJ,p*K::kSpeedOfLightMPerS);
    auto inverseKappa=[&](double x) {
      const auto node=mid.At(x,x<0);
      const double exterior=v*.06892*node.radius*
          std::cbrt(p/Momentum(.48*eMeV))/3.;
      if(!active || x<=-(precursorM+transitionM))return 1./exterior;
      const double bohm=p*v/(3*K::kElementaryChargeC*node.b);
      if(x>=-precursorM)return 1./bohm;
      const double h=(-x-precursorM)/transitionM;
      return std::exp(-Blend(std::log(bohm),std::log(exterior),h*h*(3.-2.*h)));
    };
    for(std::size_t i=0;i<count;++i) {
      const double left=i?center[i-1]:middle.front(),right=center[i];
      // Integrate resistance with positive midpoint subsegments and
      // split explicitly at the scattering interfaces. SI ds/kappa [s/m].
      double resistance=0.,start=left;
      for(double end:{-(precursorM+transitionM),-precursorM,0.,right}) {
        if(end<=start || end>right)continue;
        constexpr int pieces=8;
        const double dx=(end-start)/pieces;
        for(int k=0;k<pieces;++k)resistance+=dx*inverseKappa(start+(k+.5)*dx);
        start=end;
      }
      m.diffusionResistanceSPerM.push_back(resistance);
    }
  }
  return m;
}

struct State {
  std::vector<double> n;
  long double seed=0,seedJ=0,shockJ=0,smoothJ=0,exit=0,exitJ=0,incidentJ=0;
  double maxResidual=0.;
};

void Update(State& s,const CME::PlanarShockGrid& grid,CME::PlanarShockStep step,
            const CME::ShockTubeMetric& metric,long double incident,bool active,double epoch) {
  auto result=active?CME::AdvanceTubeShock(grid,step,metric,s.n):
      CME::AdvanceSmoothTube(grid,step.durationS,metric,s.n);
  Require(result.ok(),"Parker step at "+std::to_string(epoch)+": "+result.status.message);
  const auto& l=result.value.balance;
  s.n=std::move(result.value.numberPerM3);
  s.seed+=l.seeds;s.seedJ+=l.seedEnergyJ;s.shockJ+=l.shockWorkJ;s.smoothJ+=l.smoothWorkJ;
  s.exit+=l.upstreamExit+l.downstreamExit+l.momentumExit+l.smoothLowerExit+l.smoothUpperExit;
  s.exitJ+=l.upstreamEnergyJ+l.downstreamEnergyJ+l.momentumExitEnergyJ+l.smoothExitEnergyJ;
  s.incidentJ+=incident;
  Require(l.seedEnergyJ+std::max(0.,l.shockWorkJ)<=energyLimit*incident &&
          s.seedJ+std::max(0.L,s.shockJ)<=energyLimit*s.incidentJ,"test particle energy limit exceeded");
  s.maxResidual=std::max({s.maxResidual,l.numberBalanceRelative,l.energyBalanceRelative});
}

void Run(std::istream& input,std::ostream& output,int n,double maxStep,
         double shockHalfWidth,bool sharedScattering) {
  double omega,join;
  int frames;
  input>>omega>>join>>frames;
  Require(input&&omega>0&&frames>=3&&n>=4&&maxStep>0.&&
          std::isfinite(shockHalfWidth)&&shockHalfWidth>0.,"invalid piston transport metadata");
  std::vector<Frame> history(static_cast<std::size_t>(frames));
  for(auto& f:history) {
    input>>f.time>>f.contact>>f.shock>>f.outer>>f.nProton>>f.rho;
    Require(input&&std::isfinite(f.time)&&f.contact>0.&&f.contact<f.shock&&
            f.shock<f.outer&&f.nProton>0.&&f.rho>0.,"invalid radial piston snapshot");
    for(auto& side:f.side) {
      int nodes;input>>nodes;
      Require(input&&nodes>=2,"missing side of piston profile");
      side.resize(static_cast<std::size_t>(nodes));
      for(auto& x:side) {
        input>>x.radius>>x.u>>x.b;
        Require(input&&x.radius>0.&&std::isfinite(x.u)&&x.b>0.,"invalid primitive profile");
      }
      for(std::size_t i=1;i<side.size();++i)
        Require(side[i].radius>side[i-1].radius,"piston cells reverse");
    }
    Require(f.side[0].front().radius==f.contact&&f.side[0].back().radius==f.shock&&
            f.side[1].front().radius==f.shock&&f.side[1].back().radius==f.outer,
            "piston side profiles do not cover their domains");
  }
  Require(history.front().time<join&&join<history.back().time,"piston trajectory lacks a common prefix");

  constexpr std::size_t bins=64,tenMeVFace=38;
  std::array<double,bins> energy{};
  CME::PlanarShockGrid grid;
  // Place 10 MeV exactly on a storage face so the integral count needs
  // neither a partial-bin convention nor a representative-energy cut.
  for(std::size_t j=0;j<=bins;++j) {
    const double e=j<tenMeVFace?.01*std::pow(1e3,static_cast<double>(j)/tenMeVFace):
        10.*std::pow(100.,static_cast<double>(j-tenMeVFace)/(bins-tenMeVFace));
    grid.momentumFacesSI.push_back(Momentum(e*eMeV));
  }
  for(std::size_t j=0;j<bins;++j)
    energy[j]=Energy(std::sqrt(grid.momentumFacesSI[j]*grid.momentumFacesSI[j+1]));
  const auto seedBin=std::upper_bound(energy.begin(),energy.end(),initialSeedMeV*eMeV)-energy.begin()-1;
  const double upper=(initialSeedMeV*eMeV-energy[seedBin])/(energy[seedBin+1]-energy[seedBin]);
  const auto shock=static_cast<std::size_t>(n),size=bins*(2*shock+1);
  std::array<State,4> state;
  for(auto& s:state)s.n.assign(size,0.);
  constexpr std::array<const char*,4> label{"R0","R1","R2","fresh"};
  bool branched=false;
  output<<std::setprecision(17)<<"epoch_s,arm,seed_count,seed_J,shock_J,smooth_J,"
      "escaped_count,escaped_J,inventory_count,inventory_J,above10_count,incident_J,"
      "max_step_relative,number_relative,energy_relative,additivity_relative,"
      "speed_m_s,u1_m_s,u2_m_s\n";
  std::vector<double> finalVolumes;
  // R2 is the sole owner during the prefix. At the exact archived join
  // clone the same accepted inventory and ledger to R0/R1. The fresh cohort
  // starts empty and uses the same linear operator as R2 thereafter.
  for(std::size_t i=1;i<history.size();++i) {
    const auto& a=history[i-1];const auto& b=history[i];
    const double duration=b.time-a.time;
    Require(duration>0.&&!(a.time<join&&b.time>join),"missing exact join or invalid piston clock");
    if(a.time==join) {
      state[0]=state[2];state[1]=state[2];branched=true;
    }
    const auto cuts=static_cast<int>(std::ceil(duration/maxStep));
    const double dt=duration/cuts,speed=(b.shock-a.shock)/duration;
    Require(speed>0.,"outer compression fails outward continuation");
    CME::PlanarShockStep step;
    for(int k=0;k<cuts;++k) {
      const Slice begin{a,b,static_cast<double>(k)/cuts};
      const Slice end{a,b,static_cast<double>(k+1)/cuts};
      const Slice mid{a,b,(k+.5)/cuts};
      const auto first=Grid(begin,n,shockHalfWidth),last=Grid(end,n,shockHalfWidth);
      grid.positionFacesM=Grid(mid,n,shockHalfWidth);
      const auto& middle=grid.positionFacesM;
      step.durationS=dt;step.precursorM=precursorM;step.transitionM=transitionM;
      step.u1MPerS=speed-mid.At(0,true).u;step.u2MPerS=speed-mid.At(0,false).u;
      const double epoch=Blend(a.time,b.time,mid.z);
      Require(step.u1MPerS>step.u2MPerS&&step.u2MPerS>0.,
              "noncompressive outer trajectory or downstream outruns front at "+std::to_string(epoch));
      // Sweep n_p u_1 A and ρ u_1³ A/2 over the accepted interval before
      // applying the constant mean source. Four Gauss nodes integrate
      // both polynomial fluxes exactly for linearly interpolated radial
      // inputs. The frozen transport coefficients still use the midpoint.
      constexpr double nodes[]={-.8611363115940526,-.3399810435848563,
                                 .3399810435848563,.8611363115940526};
      constexpr double weights[]={.3478548451374539,.6521451548625461,
                                   .6521451548625461,.3478548451374539};
      double rate=0.;
      long double incident=0.;
      for(int q=0;q<4;++q) {
        const Slice point{a,b,(k+(1.+nodes[q])/2.)/cuts};
        const double u=speed-point.At(0.,true).u;
        const auto radialArea=Area(point.radius(),omega)*weights[q]/2.;
        Require(u>speed-point.At(0.,false).u&&speed-point.At(0.,false).u>0.,
                "noncompressive quadrature interval");
        rate+=seedFraction*Blend(a.nProton,b.nProton,point.z)*u*radialArea;
        incident+=.5*Blend(a.rho,b.rho,point.z)*u*u*u*radialArea*dt;
      }
      step.seedBin=static_cast<std::size_t>(seedBin);step.upperSeedFraction=upper;
      const auto metric=Metric(mid,first,last,middle,begin.radius(),end.radius(),dt,omega,
                               grid.momentumFacesSI,shock,true);
      finalVolumes=metric.endVolumeM3;
      step.seedProtonsPerS=rate;
      Update(state[2],grid,step,metric,incident,true,epoch);
      if(branched) {
        Update(state[3],grid,step,metric,incident,true,epoch);
        step.seedProtonsPerS=0.;
        Update(state[1],grid,step,metric,incident,true,epoch);
        // The optional work-only intervention keeps the exact diffusion
        // resistance, geometry and smooth remap of R1. The symmetric
        // shock cell has its center at x=0 for either kernel. The legacy
        // R0 arm deliberately replaces the diffusivity as well as work.
        if(sharedScattering) {
          Update(state[0],grid,step,metric,incident,false,epoch);
        } else {
          const auto passive=Metric(mid,first,last,middle,begin.radius(),end.radius(),dt,omega,
                                    grid.momentumFacesSI,shock,false);
          Update(state[0],grid,step,passive,incident,false,epoch);
        }
      }
    }

    double relative=0.;
    if(branched) {
      long double delta=0,total=0;
      for(std::size_t j=0;j<size;++j) {
        const auto volume=finalVolumes[j%finalVolumes.size()];
        delta+=volume*std::abs(state[2].n[j]-state[1].n[j]-state[3].n[j]);
        total+=volume*state[2].n[j];
      }
      relative=total>0.?delta/total:0.;
    }
    for(std::size_t arm=0;arm<state.size();++arm) {
      if(!branched&&arm!=2)continue;
      const auto& s=state[arm];
      long double count=0,kinetic=0,high=0;
      for(std::size_t j=0;j<size;++j) {
        const auto amount=s.n[j]*finalVolumes[j%finalVolumes.size()];
        const double e=energy[j/finalVolumes.size()];
        count+=amount;kinetic+=amount*e;
        if(j/finalVolumes.size()>=tenMeVFace)high+=amount;
      }
      const double nError=std::abs(s.seed-count-s.exit)/std::max(1.L,s.seed);
      const long double inputJ=s.seedJ+s.shockJ+std::max(0.L,s.smoothJ);
      const double eError=std::abs(inputJ-kinetic-s.exitJ-std::max(0.L,-s.smoothJ))/
          std::max(inputJ,1e-20L);
      Require(std::max({relative,nError,eError})<=1e-8,"cumulative particle budget failed");
      output<<b.time<<','<<label[arm]<<','<<s.seed<<','<<s.seedJ<<','<<s.shockJ<<','<<s.smoothJ
            <<','<<s.exit<<','<<s.exitJ<<','<<count<<','<<kinetic<<','<<high<<','<<s.incidentJ<<','
            <<s.maxResidual<<','<<nError<<','<<eError<<','<<relative<<','<<speed<<','
            <<step.u1MPerS<<','<<step.u2MPerS<<'\n';
    }
  }
  Require(branched&&output.good(),"incomplete piston continuation");
}
}  // namespace

int main(int argc,char** argv) {
  try {
    // Optional controls are confined to this stand-alone diagnostic.
    // Keep historical CLI and mesh spacing as the replay defaults.
    Require(argc>=5&&argc<=7,
            "usage: piston-sep-case INPUT OUTPUT SIDE_CELLS MAX_STEP_S [SHOCK_HALF_WIDTH_M [shared-scattering]]");
    Require(argc<7||std::string(argv[6])=="shared-scattering","unrecognized R0 control");
    std::ifstream input(argv[1]);
    std::ofstream output(argv[2]);
    Require(input.good()&&output.good(),"cannot open piston SEP input or output");
    Run(input,output,std::stoi(argv[3]),std::stod(argv[4]),argc>=6?std::stod(argv[5]):5e5,argc==7);
    return 0;
  } catch(const std::exception& err) {
    std::cerr<<err.what()<<'\n';
    return 1;
  }
}
