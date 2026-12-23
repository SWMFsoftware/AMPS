#ifndef AMPS_GOCE_TRANSPORT_GEOMETRY_H
#define AMPS_GOCE_TRANSPORT_GEOMETRY_H

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace GoceTransportGeometry {

// The production mover uses block-local cut-face lists and a watertight
// primitive. This diagnostic bypasses both with a direct, extended-precision
// plane solve and area coordinates. Near-edge and grazing cases are tracked
// separately. Positions and distances are expressed in mesh-frame metres.
using Vec = std::array<long double,3>;
inline Vec add(const Vec& a,const Vec& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
inline Vec sub(const Vec& a,const Vec& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline Vec scale(const Vec& a,long double t) { return {a[0]*t,a[1]*t,a[2]*t}; }
inline long double dot(const Vec& a,const Vec& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline Vec cross(const Vec& a,const Vec& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline long double norm(const Vec& a) { return std::sqrt(dot(a,a)); }
inline Vec position(const double* p) { return {p[0],p[1],p[2]}; }

constexpr long double distanceMargin=1.0e-9L;
constexpr long double barycentricMargin=1.0e-8L;
constexpr long double angularMargin=1.0e-10L;

struct Triangle {
  Vec a,b,c,n,lower,upper;
  long double normalLength;

  Triangle(const Vec& v0,const Vec& v1,const Vec& v2)
      : a(v0),b(v1),c(v2),n(cross(sub(b,a),sub(c,a))),normalLength(norm(n)) {
    for (int i=0;i<3;++i) {
      lower[i]=std::min({a[i],b[i],c[i]});
      upper[i]=std::max({a[i],b[i],c[i]});
    }
  }

  long double minimumAreaCoordinate(const Vec& p) const {
    // The signed subtriangle areas are well defined on the plane and
    // accept the orthogonal projection for a point close to that plane.
    const auto ab=sub(b,a),bc=sub(c,b),ca=sub(a,c);
    const auto coordinateA=dot(cross(bc,sub(p,b)),n);
    const auto coordinateB=dot(cross(ca,sub(p,c)),n);
    const auto coordinateC=dot(cross(ab,sub(p,a)),n);
    return std::min({coordinateA,coordinateB,coordinateC})/dot(n,n);
  }
};

constexpr long double none=std::numeric_limits<long double>::infinity();
struct Crossing {
  long double clear=none,ambiguous=none;
};

enum class Occupancy { outside, inside, ambiguous };

struct Surface {
  std::vector<Triangle> faces;
  Vec lower{none,none,none},upper{-none,-none,-none};

  void append(const Vec& a,const Vec& b,const Vec& c) {
    faces.emplace_back(a,b,c);
    for (int i=0;i<3;++i) {
      lower[i]=std::min(lower[i],faces.back().lower[i]);
      upper[i]=std::max(upper[i],faces.back().upper[i]);
    }
  }

  Crossing firstInward(const Vec& origin,const Vec& delta) const {
    Crossing match;
    const auto end=add(origin,delta);
    const auto length=norm(delta);
    if (!(length>0.0L)) return match;
    // Segment box rejection is independent of the mover's block traversal.
    Vec low,high;
    for (int i=0;i<3;++i) {
      low[i]=std::min(origin[i],end[i])-distanceMargin;
      high[i]=std::max(origin[i],end[i])+distanceMargin;
      if (high[i]<lower[i]||low[i]>upper[i]) return match;
    }
    for (const auto& face:faces) {
      bool overlap=true;
      for (int i=0;i<3;++i) overlap&=(high[i]>=face.lower[i]&&low[i]<=face.upper[i]);
      if (!overlap) continue;
      const auto plane=dot(sub(face.a,origin),face.n);
      const auto incoming=dot(delta,face.n);
      if (std::abs(incoming)<=angularMargin*length*face.normalLength) {
        // Almost-coplanar trajectories are outside the decisive set.
        if (std::abs(plane)<=distanceMargin*face.normalLength+std::abs(incoming))
          match.ambiguous=0.0L;
        continue;
      }
      if (incoming>=0.0L) continue;
      const auto t=plane/incoming;
      const auto distance=t*length;
      if (distance < -distanceMargin || distance > length+distanceMargin) continue;
      const auto bary=face.minimumAreaCoordinate(add(origin,scale(delta,t)));
      if (bary < -barycentricMargin) continue;
      if (bary<=barycentricMargin||distance<=distanceMargin||distance>=length-distanceMargin) {
        match.ambiguous=std::min(match.ambiguous,std::max(0.0L,distance));
        continue;
      }
      match.clear=std::min(match.clear,distance);
    }
    return match;
  }

  Occupancy occupancy(const Vec& p) const {
    for (int i=0;i<3;++i)
      if (p[i]<lower[i]-distanceMargin||p[i]>upper[i]+distanceMargin) return Occupancy::outside;
    // For a closed consistently oriented surface, the total signed solid
    // angle is 0 outside and 4*pi inside. Plane proximity alone is
    // insufficient for an on-facet classification. Use its area coordinates.
    long double sum=0.0L;
    for (const auto& face:faces) {
      const auto a=sub(face.a,p),b=sub(face.b,p),c=sub(face.c,p);
      if (std::abs(dot(a,face.n))<=distanceMargin*face.normalLength &&
          face.minimumAreaCoordinate(p)>=-barycentricMargin) return Occupancy::ambiguous;
      const auto ra=norm(a),rb=norm(b),rc=norm(c);
      const auto denominator=ra*rb*rc+dot(a,b)*rc+dot(b,c)*ra+dot(c,a)*rb;
      sum+=2.0L*std::atan2(dot(a,cross(b,c)),denominator);
    }
    const auto winding=std::abs(sum)/(4.0L*std::acos(-1.0L));
    if (winding<1.0e-7L) return Occupancy::outside;
    if (std::abs(winding-1.0L)<1.0e-7L) return Occupancy::inside;
    return Occupancy::ambiguous;
  }
};
}
#endif
