#ifndef SEP_B7_TRANSPORT_REFERENCE_H
#define SEP_B7_TRANSPORT_REFERENCE_H

#include <algorithm>
#include <cmath>

namespace SEP { namespace Testing { namespace B7 {

// The manufactured profiles store q=A W_B in J/m.  This normalized
// primitive divides out the spatial scale L so integrating
// (E0/L)(1-((s-s0)/d)^2)^3 ds returns energy in magnetic joules.
inline double PulsePrimitive(double x, double center = 0.5, double width = 0.2) {
  const double y = std::max(-1.0, std::min(1.0, (x-center)/width));
  const double y2 = y*y;
  return width*y*(1.0-y2*(1.0-y2*(0.6-y2/7.0)));
}

// The stationary, affine-speed characteristic solves dx/dtau = direction
// (1+x/4), x=s/L and tau=v0*t/L.  Its preimage gives the transported
// line-integrated magnetic energy without using a finite-volume update.
inline double BackTrace(double x, double tau, int direction, bool varying) {
  if (!varying) return x-direction*tau;
  return x+(4.0+x)*std::expm1(-direction*tau/4.0);
}

inline double PulseCellJ(double left, double right, double tau, int direction,
                         bool varying, double scale, double center = 0.5,
                         double width = 0.2) {
  return scale*(PulsePrimitive(BackTrace(right,tau,direction,varying),center,width)
              - PulsePrimitive(BackTrace(left,tau,direction,varying),center,width));
}

// Constant Delta ln(k) on the full-width centered legacy grid means
// integrated k^-5/3 energy fractions are the geometric series r^j.  Compute
// its finite sum in closed form, independent of the production projection.
inline double LegacyFraction(int bin, int bins) {
  if (bins == 1) return 1.0;
  const double logRatio = -2.0*std::log(1.0e6)/(3.0*(bins-1));
  return std::exp(bin*logRatio)*std::expm1(logRatio)/std::expm1(bins*logRatio);
}

} } }

#endif
