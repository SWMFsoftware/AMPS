#include "ecsim/bounded_radiation.h"
#include "ecsim/rectangular_reservoir.h"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Nodal=ECSIM::CompositeNodal;
namespace Radiation=ECSIM::BoundedRadiation;
namespace Reservoir=ECSIM::RectangularReservoir;

void Require(bool pass,const char* message) {
  if(!pass) throw std::runtime_error(message);
}

void Trace() {
  using Nodal::Leaf;
  using Nodal::Values;
  // An independent octant enumeration supplies exact area on both levels.
  // The plane test field has only an x component, so the two x ports
  // cannot contribute any work. Each other port contributes its own area.
  const double tick=.25;
  for(bool mixed:{false,true}) {
    std::vector<Leaf> leaves;
    for(int z=0;z<4;z+=2) for(int y=0;y<4;y+=2) for(int x=0;x<4;x+=2) {
      if(mixed && x==2 && y==0 && z==0) {
        for(int k=0;k<2;++k) for(int j=0;j<2;++j) for(int i=0;i<2;++i)
          leaves.push_back({{x+i,y+j,z+k},1});
      } else leaves.push_back({{x,y,z},2});
    }
    Nodal::Operator op(leaves,tick,2);
    Radiation::Plan plan(op,leaves,4,tick);
    for(int face=0;face<6;++face)
      Require(plan.FaceArea(face)==1.,"physical surface coverage");
    Values e(op.volume.size());
    for(std::size_t n=0;n<op.nodes.size();++n) e[3*n]=1.;
    const auto work=plan.Work(e,1.);
    for(int face=0;face<6;++face)
      Require(work[face]==(face<2 ? 0. : 1.),"tangential constant trace");
    long double assembled=0., boundary=0.;
    for(std::size_t i=0;i<e.size();++i) {
      e[i]=std::sin(i+1.);
      Require(plan.Diagonal()[i]>=0.,"positive boundary mass");
      assembled+=plan.Diagonal()[i]*e[i]*e[i];
    }
    for(auto face:plan.Work(e,1.)) boundary+=face;
    Require(std::abs(assembled-boundary)<8.e-15,"face work agrees with impedance term");
  }
  std::cout<<"PASS uniform and mixed outer trace, including a refined outer octant\n";
}

void ParticleBoundary() {
  const double pi=std::acos(-1.);
  Reservoir::IncomingNormal still(0.,.3);
  Require(std::abs(still.FluxSpeed()-.3/std::sqrt(2.*pi))<1.e-16,
          "stationary thermal reservoir flux");
  for(double p:{.04,.25,.5,.91,.9999}) {
    // For a stationary bath the crossing speed has a Rayleigh CDF.
    Require(std::abs(still.Sample(p)-.3*std::sqrt(-2*std::log1p(-p)))<2.e-15,
            "stationary thermal reservoir quantile");
  }
  for(double mean:{-.8,-.15,.15,.8}) {
    constexpr int n=16384;
    const double dx=4./n;
    const auto integral=[&](double upper) {
      const double spacing=upper/n;
      long double sum=0.;
      for(int i=1;i<n;++i) {
        const double a=i*spacing, z=(a-mean)/.25;
        sum+=(i%2 ? 4. : 2.)*a*std::exp(-z*z/2)/(.25*std::sqrt(2*pi));
      }
      const double z=(upper-mean)/.25;
      return spacing/3*(sum+upper*std::exp(-z*z/2)/(.25*std::sqrt(2*pi)));
    };
    const Reservoir::IncomingNormal drifting(mean,.25);
    const auto flux=integral(n*dx);
    Require(std::abs(drifting.FluxSpeed()-flux)<2.e-14,"drifting reservoir flux");
    for(double p:{.01,.25,.75,.99})
      Require(std::abs(integral(drifting.Sample(p))/flux-p)<1.e-11,
              "drifting reservoir quantile");
  }
  const Reservoir::IncomingNormal coldIn(.2,0.), coldOut(-.2,0.);
  Require(coldIn.FluxSpeed()==.2 && coldIn.Sample(.5)==.2 && coldOut.FluxSpeed()==0.,
          "cold reservoir has zero opposing flux");
  const std::array<double,3> lower{0.,0.,0.}, upper{1.,1.,1.}, start{.8,.8,.4};
  const std::array<double,3> beyond{1.01,1.02,.6}, rimStart{1.,.03,.4}, rimEnd{.8,-.03,.6};
  Require(Reservoir::ExitFace(start.data(),beyond.data(),lower.data(),upper.data())==3,
          "first of multiple candidate exit planes");
  Require(Reservoir::ExitFace(rimStart.data(),rimEnd.data(),lower.data(),upper.data())==2,
          "substep arrival and departure at a lateral face");
  Require(Reservoir::ExitFace(start.data(),start.data(),lower.data(),upper.data())==-1,
          "interior segment without a crossing");
  std::cout<<"PASS signed thermal flux, velocity quantiles, cold beam and first face\n";
}

// This one-dimensional screen has a vacuum pulse and represents normally
// incident transverse characteristics without the other four faces.
// Use cell-centred B and the lumped electric volumes on nodes like the
// production operator. The centred step permits an independent tridiagonal
// solve of M+sΓ+s² C^T V C. The pinned comparator eliminates the end rows.
template<int n>
double Pulse(bool radiation) {
  constexpr int steps=2*n;
  const double h=1./n, dt=.75*h, s=dt/2.;
  std::array<double,n+1> e{}, next{}, diagonal{}, rhs{}, midpoint{};
  std::array<double,n> b{};
  const auto profile=[](double x) {
    const double y=(x-.3)/.08;
    return std::exp(-y*y)*std::cos(8.*std::acos(-1.)*y);
  };
  for(int i=0;i<=n;++i) e[i]=profile(i*h);
  for(int i=0;i<n;++i) b[i]=profile((i+.5)*h);
  const int first=radiation ? 0 : 1, last=radiation ? n : n-1;
  if(!radiation) e.front()=e.back()=0.;
  const auto energy=[&] {
    long double sum=.5L*h*(e.front()*e.front()+e.back()*e.back());
    for(int i=1;i<n;++i) sum+=h*e[i]*e[i];
    for(double value:b) sum+=h*value*value;
    return sum/2.;
  };
  const long double initial=energy();
  long double escaped=0.;
  const double off=-s*s/h;
  for(int step=0;step<steps;++step) {
    for(int i=first;i<=last;++i) {
      const bool wall=i==0 || i==n;
      const double mass=wall ? h/2 : h;
      diagonal[i]=mass-(wall ? off : 2*off)+(wall ? s : 0.);
      rhs[i]=mass*e[i]+s*((i ? b[i-1] : 0.)-(i<n ? b[i] : 0.));
      if(i>first) {
        const double multiplier=off/diagonal[i-1];
        diagonal[i]-=multiplier*off;
        rhs[i]-=multiplier*rhs[i-1];
      }
    }
    midpoint[last]=rhs[last]/diagonal[last];
    for(int i=last-1;i>=first;--i) midpoint[i]=(rhs[i]-off*midpoint[i+1])/diagonal[i];
    for(int i=0;i<n;++i) b[i]-=(dt/h)*(midpoint[i+1]-midpoint[i]);
    for(int i=first;i<=last;++i) next[i]=2*midpoint[i]-e[i];
    e=next;
    if(radiation) escaped+=dt*(midpoint.front()*midpoint.front()+midpoint.back()*midpoint.back());
  }
  const long double remaining=energy();
  Require(std::abs((remaining+escaped)/initial-1.)<2.e-13,"discrete pulse energy balance");
  return remaining/initial;
}

int main() {
  Trace();
  ParticleBoundary();
  const double coarse=Pulse<256>(true), refined=Pulse<512>(true), pinned=Pulse<512>(false);
  std::cout<<"normal-incidence vacuum pulse remaining energy fraction"
           <<" characteristic coarse="<<coarse<<" refined="<<refined<<" pinned="<<pinned<<std::endl;
  Require(refined<.002 && pinned>.99 && coarse>6.*refined,"vacuum radiation vs pinned reflection");
  std::cout<<"PASS normal-incidence pulse and boundary energy ledger\n";
}
