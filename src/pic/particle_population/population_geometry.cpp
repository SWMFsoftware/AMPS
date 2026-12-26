#include "population_geometry.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace PIC::ParticlePopulation {
namespace {
using Real=long double;
constexpr Real infinity=std::numeric_limits<Real>::infinity();
Real Lower(Real x) { return std::nextafter(x,-infinity); }
Real Upper(Real x) { return std::nextafter(x, infinity); }
bool FiniteBox(const Vec& low,const Vec& high) {
  for (int d=0;d<3;++d)
    if (!std::isfinite(low[d]) || !std::isfinite(high[d]) || !(high[d]>low[d])) return false;
  return true;
}
}

RegionMask CoarseRegions(const Vec& low,const Vec& high,double a,double h) {
  // x points upstream. Preserve two full coarse layers outside the patch.
  // The caller has already selected a mixed mesh, coarse leaves and Ux<0.
  const double b=a+2*h;
  if (!FiniteBox(low,high) || !(a>0 && h>0) || !std::isfinite(b))
    throw std::invalid_argument("invalid Moon-centred patch or cell bounds");
  const bool outside=high[1]<=-b || low[1]>=b || high[2]<=-b || low[2]>=b;
  return {high[0]<=-b,high[0]<=a && outside};
}

LineTest BufferedLine(const Vec& centre,const Vec& widths,double b,const Vec& field) noexcept {
  // Intersect the infinite line c+tB with the closed, expanded box. An
  // axis with B_d=0 imposes no restriction on t if the centre lies in the
  // slab. Outward rounding is applied to the extent, subtraction and
  // division. Reflect c for a negative direction so division is monotone.
  if (!(b>0) || !std::isfinite(b)) return LineTest::Invalid;
  Real enter=-infinity,leave=infinity;
  bool nonzero=false;
  for (int d=0;d<3;++d) {
    if (!(widths[d]>0) || !std::isfinite(widths[d]) ||
        !std::isfinite(centre[d]) || !std::isfinite(field[d])) return LineTest::Invalid;
    const Real extent=Upper(Real(b)+Upper(Real(widths[d])/2));
    if (!std::isfinite(extent)) return LineTest::Invalid;
    const Real c=field[d]<0 ? -Real(centre[d]) : Real(centre[d]);
    const Real speed=std::abs(Real(field[d]));
    if (!speed) {
      // Do not return early. A later nonfinite component or an all-zero
      // vector always vetoes, even when this parallel slab is disjoint.
      if (std::abs(c)>extent) enter=infinity;
      continue;
    }
    nonzero=true;
    const Real first=Lower(Lower(-extent-c)/speed);
    const Real last=Upper(Upper(extent-c)/speed);
    if (!std::isfinite(first) || !std::isfinite(last)) return LineTest::Invalid;
    enter=std::max(enter,first);
    leave=std::min(leave,last);
  }
  if (!nonzero) return LineTest::Invalid;
  return enter>leave ? LineTest::Clear : LineTest::Contact;
}

bool ClosedSphereCell(const Vec& low,const Vec& high,double radius) noexcept {
  // Project the origin onto the closed rectangular leaf, then bound the
  // squared distance from below. Ambiguous or invalid geometry is vetoed.
  if (!FiniteBox(low,high) || !(radius>0) || !std::isfinite(radius)) return true;
  Real squared=0;
  for (int d=0;d<3;++d) {
    const Real x=std::clamp(0.,low[d],high[d]);
    squared=Lower(squared+Lower(x*x));
  }
  return !std::isfinite(squared) || squared<=Upper(Real(radius)*radius);
}

bool ClosedSphereSegment(const Vec& start,const Vec& end,double radius) noexcept {
  if (!(radius>0) || !std::isfinite(radius)) return true;
  // t*=clamp(-x0 dot delta / |delta|^2,0,1) minimizes the quadratic
  // separation on the numerical displacement, including the zero step.
  // Bound roundoff using the endpoint scale, since a near-central passage
  // can subtract much larger quantities than the final impact parameter.
  Real dot=0,norm=0,scale=radius;
  std::array<Real,3> delta{};
  for (int d=0;d<3;++d) {
    if (!std::isfinite(start[d]) || !std::isfinite(end[d])) return true;
    delta[d]=Real(end[d])-start[d];
    dot+=start[d]*delta[d];
    norm+=delta[d]*delta[d];
    scale=std::max({scale,std::abs(Real(start[d])),std::abs(Real(end[d]))});
  }
  if (!std::isfinite(dot) || !std::isfinite(norm)) return true;
  const Real t=norm ? std::clamp(-dot/norm,Real(0),Real(1)) : 0;
  Real squared=0;
  for (int d=0;d<3;++d) {
    const Real x=std::fma(t,delta[d],Real(start[d]));
    squared+=x*x;
  }
  const Real guarded=radius+64*std::numeric_limits<Real>::epsilon()*scale;
  return !std::isfinite(squared) || squared<=guarded*guarded;
}
}
