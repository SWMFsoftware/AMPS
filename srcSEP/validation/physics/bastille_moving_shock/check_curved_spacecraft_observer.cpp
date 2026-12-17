#include "curved_spacecraft_observer.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Bastille::CurvedSpacecraftStep;
using Position = CurvedSpacecraftStep::Position;
using Line = std::vector<Position>;

void Check(bool condition,const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

// Two analytic straight legs form a bent tube. Each leg uses a different
// along-line slope direction in HCI, and the translating detector and
// material faces cross several of the mesh's ordinary faces. An affine
// spectrum integrates analytically on each leg, independently of mesh.
double Bend(const std::vector<double>& arcs,double shift) {
  const Position origin{10.,0.,0.}, corner{14.,0.,0.};
  auto x0=[&](double s) -> Position {
    return s<=4 ? Position{origin[0]+s,0,0} :
                  Position{corner[0]+.6*(s-4),.8*(s-4),0};
  };
  Line faces;
  std::vector<double> field;
  for (const auto s : arcs) faces.push_back(x0(s));
  for (std::size_t i=1; i<arcs.size(); ++i) field.push_back(6+arcs[i-1]+arcs[i]);
  // x0(s) is unit-speed along either chord. Uniform cell area makes the
  // mean of J=6+2*s equal its value at the chord midpoint.
  double sum=0.;
  for (const auto& leg : {std::pair<double,double>{1.+shift,4.},
                         std::pair<double,double>{4.,7.-shift}}) {
    auto end=faces;
    for (auto& p : end) p[2]+=1; // Material motion in a common HCI frame.
    auto arrive=x0(leg.second);
    ++arrive[2];
    const CurvedSpacecraftStep observer(faces,end,x0(leg.first),arrive,0.25);
    const auto record=observer.Integrate(0,1,10,field,field,1);
    Check(record.Complete() && std::abs(record.coveredSeconds-10)<1.e-12,
        "an on-tube bent trajectory lost exposure");
    sum+=record.lowerFluence[0]+record.upperFluence[0];
  }
  return sum;
}

void MovingBend() {
  // Each arm sweeps a different set of face radii. A change of detector
  // offset here alters both traversed lengths without tuning the oracle.
  double worst=0.;
  for (const auto shift : {0.,.19}) {
    const auto a=Bend({0.,.5,2.,3.,4.,5.,6.,7.5,8.},shift);
    const auto b=Bend({0.,.25,1.5,2.75,4.,4.7,5.2,6.4,7.3,8.},shift);
    // The first leg has mean 11+shift; the second 17-shift. Each is 10 s.
    worst=std::max({worst,std::abs(a-280.),std::abs(b-280.),std::abs(a-b)});
  }
  Check(worst<1.e-10,"curved observer failed non-nested affine fluence oracle");
  std::cout<<"[BDAY-ABCD-D301] PASS fluence_abs_error="<<worst<<" tolerance=1e-10\n";
}

void TwoCrossings() {
  // A radial chord with an off-axis crossing trajectory has two roots.
  // r^2(t)=11^2+(4t-2)^2. Set barrier radius sqrt(122) so both events
  // occur within the same accepted step, at 1/4 and 3/4. A single sign
  // check at the step endpoints would find neither.
  const Line tube{{10,0,0},{11.,0,0},{std::sqrt(122.),0,0},{12.,0,0}};
  const std::vector<double> profile{2.,2.,8.};
  const CurvedSpacecraftStep observer(tube,tube,{11,-2,0},{11,2,0},2.1,2);
  const auto out=observer.Integrate(0,1,20,profile,profile,1);
  const auto error=std::max({std::abs(out.lowerSeconds-10),std::abs(out.upperSeconds-10),
       std::abs(out.lowerFluence[0]-20),std::abs(out.upperFluence[0]-80)});
  Check(out.Complete()&&error<1.e-10,"missed one-sided fluence or second root");
  std::cout<<"[BDAY-ABCD-D302] PASS side_partition_error="<<error<<" tolerance=1e-10\n";
}

void UnsupportedTrack() {
  const Line tube{{10,0,0},{11.5,0,0},{13,0,0},{15,0,0}};
  const std::vector<double> constant(3,4.);
  // The trajectory exits the outer cap at t=1/2 exactly. Missing time
  // stays missing even when all covered samples have a constant signal.
  const CurvedSpacecraftStep partial(tube,tube,{14,0,0},{16,0,0},1.e-3);
  const auto clip=partial.Integrate(0,1,8,constant,constant,1);
  const CurvedSpacecraftStep wrongLine(tube,tube,{12,1,0},{12,1,0},0.1);
  const auto missed=wrongLine.Integrate(0,1,8,constant,constant,1);
  bool refusal=false;
  try {
    // A detector dwelling on an assigned physical jump needs an
    // explicit one-sided convention from its owning ephemeris interval.
    CurvedSpacecraftStep stuck(tube,tube,{13,0,0},{13,0,0},.1,2);
  } catch (const std::invalid_argument&) { refusal=true; }
  Check(!clip.Complete()&&std::abs(clip.coveredSeconds-4)<1.e-11&&
      std::abs(clip.lowerFluence[0]-16)<1.e-10&&!missed.Complete()&&
      missed.coveredSeconds==0&&missed.lowerFluence[0]==0&&refusal,
      "unsupported exposure became a complete or extrapolated measurement");
  std::cout<<"[BDAY-ABCD-D303] PASS covered_s="<<clip.coveredSeconds
           <<" unsupported_covered_s="<<missed.coveredSeconds<<" dwell_refused="<<refusal<<"\n";
}
}

int main() {
  try {
    std::cout << std::setprecision(17);
    MovingBend();
    TwoCrossings();
    UnsupportedTrack();
    return 0;
  } catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
