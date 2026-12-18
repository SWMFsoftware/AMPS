#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::RectangularReservoir {

// One Cartesian component of the thermal bath is needed for the rate.
// For inward velocity a > 0 the distribution of crossings is proportional
// to a times the normal velocity density. The bath mean u is signed toward
// the domain and may be negative on an exit face. Merely drawing inward
// Maxwellian particles would underrepresent faster incoming particles.
class IncomingNormal {
  const long double mean, sigma, z0;
  static long double Tail(long double z) {return .5L*std::erfc(z/std::sqrt(2.L));}
  static long double Phi(long double z) {
    return std::exp(-z*z/2.L)/std::sqrt(2.L*std::acos(-1.L));
  }

public:
  IncomingNormal(double inwardMean,double thermalWidth)
      :mean(inwardMean),sigma(thermalWidth),z0(sigma>0.L ? -mean/sigma : 0.L) {}

  long double FluxSpeed() const {
    if(sigma==0.L) return std::max(0.L,mean);
    return std::max(0.L,mean*Tail(z0)+sigma*Phi(z0));
  }

  double Sample(double unitInterval) const {
    if(sigma==0.L) return static_cast<double>(std::max(0.L,mean));
    const long double target=unitInterval*FluxSpeed();
    long double lower=0.L, upper=std::max(mean,0.L)+12.L*sigma;
    for(int i=0;i<64;++i) {
      const long double mid=(lower+upper)/2.L, z=(mid-mean)/sigma;
      // Evaluate the probability difference with survival differences
      // in the positive tail to avoid subtracting two values near one.
      const long double probability=z0>=0.L ? Tail(z0)-Tail(z) : Tail(-z)-Tail(-z0);
      const long double crossing=mean*probability+sigma*(Phi(z0)-Phi(z));
      if(crossing<target) lower=mid;
      else upper=mid;
    }
    return static_cast<double>((lower+upper)/2.L);
  }
};

// Find a straight drift's first crossing of a half-open Cartesian box.
// Initial points lie inside or on the entering wall. At a tie, use the
// first Cartesian axis in order, which counts the event only once.
// The caller uses the reported endpoint velocity for budgets, regardless
// of fractional flight length. A negative result means no exit.
inline int ExitFace(const double* start,const double* end,const double* lower,const double* upper) {
  double fraction=std::numeric_limits<double>::infinity();
  int face=-1;
  for(int d=0;d<3;++d) {
    const bool high=end[d]>=upper[d] && end[d]>start[d];
    const bool low=end[d]<lower[d] && end[d]<start[d];
    if(!high && !low) continue;
    const double boundary=high ? upper[d] : lower[d];
    const double hit=(boundary-start[d])/(end[d]-start[d]);
    if(hit>=0. && hit<=1. && hit<fraction) {
      fraction=hit;
      face=2*d+high;
    }
  }
  return face;
}

}
