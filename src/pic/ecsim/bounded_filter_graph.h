// Geometry of the bounded, matched ECSIM particle-field filter. This graph
// describes smoothing on a filled Maxwell mesh. A sphere is an obstacle for
// filter links and for the particle mover; it does not prescribe a material
// permittivity, an electrical potential or a Maxwell condition on the sphere.
#ifndef AMPS_ECSIM_BOUNDED_FILTER_GRAPH_H
#define AMPS_ECSIM_BOUNDED_FILTER_GRAPH_H

#include "filter_library.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter::Library {
// Decide visibility of the whole closed segment, including a tangent and
// the degenerate point a=b. Endpoint tests alone admit diagonal shortcuts
// between two exterior sites on opposite sides of the surface. Work in
// body-relative coordinates. The conservative roundoff band scales with
// the precision of the input coordinates and is not a physical guard layer.
inline bool TouchesSphere(const Position& a,const Position& b,const Sphere& body) {
  if (body.radius==0) return false;
  long double v[3],p[3],length2=0,pv=0;
  double scale=body.radius;
  for (int d=0;d<3;++d) {
    v[d]=static_cast<long double>(b[d])-a[d];
    p[d]=static_cast<long double>(a[d])-body.center[d];
    length2+=v[d]*v[d];
    pv+=p[d]*v[d];
    scale=std::max({scale,std::abs(a[d]),std::abs(b[d]),std::abs(body.center[d])});
  }
  const long double t=length2==0 ? 0 : std::clamp(-pv/length2,0.L,1.L);
  long double distance2=0;
  for (int d=0;d<3;++d) distance2+=(p[d]+t*v[d])*(p[d]+t*v[d]);
  const long double radius=body.radius+16*std::numeric_limits<double>::epsilon()*scale;
  return distance2<=radius*radius;
}

// Each incident dual cube contributes 1/8 of a site's volume, shared
// equally among its free vertices. A free subset of size m contributes
// 11^T/(8m), hence S is positive semidefinite. Removing a blocked pair
// and returning its weight to both diagonals adds a positive semidefinite
// edge Laplacian. Rows are nonnegative and sum to one, so 0 <= S <= I.
// The caller applies F=2S-S² independently on corners and centres. Each
// path of F therefore consists of at most two visible exterior segments.
inline Graph MakeBoundedGraph(const Shape& n,const Position& lower,const Position& h,
                              double stagger,const Sphere& sphere) {
  const int sites=n[0]*n[1]*n[2];
  std::vector<Position> position(sites);
  std::vector<unsigned char> free(sites);
  std::vector<std::array<double,27>> weights(sites);
  auto index=[&](int i,int j,int k) { return i+n[0]*(j+n[1]*k); };
  for (int k=0;k<n[2];++k) for (int j=0;j<n[1];++j) for (int i=0;i<n[0];++i) {
    const Shape p{i,j,k};
    const int id=index(i,j,k);
    bool interior=true;
    for (int d=0;d<3;++d) {
      const double x=p[d]+stagger;
      position[id][d]=lower[d]+h[d]*x;
      // The native constrained E rows have a one-cell mass stencil.
      // Protect their incident corner layer and the first/last B centres
      // used by the transpose curl. High-face prescribed columns stay raw.
      interior=interior && x>1 && x<n[d]-1;
    }
    free[id]=interior && !TouchesSphere(position[id],position[id],sphere);
  }
  // Every free site has all eight incident cubes within this box. Iterate
  // cubes once and give both ends of a link exactly the same stored weight.
  for (int k=0;k<n[2]-1;++k) for (int j=0;j<n[1]-1;++j) for (int i=0;i<n[0]-1;++i) {
    int ids[8],count=0;
    for (int v=0;v<8;++v) {
      ids[v]=index(i+(v&1),j+((v>>1)&1),k+(v>>2));
      count+=free[ids[v]];
    }
    if (count<2) continue;
    const double share=1.0/(8*count);
    for (int a=0;a<8;++a) for (int b=a+1;b<8;++b) {
      if (!free[ids[a]] || !free[ids[b]] || TouchesSphere(position[ids[a]],position[ids[b]],sphere)) continue;
      const int delta=(b&1)-(a&1)+3*(((b>>1)&1)-((a>>1)&1))+9*((b>>2)-(a>>2));
      weights[ids[a]][13+delta]+=share;
      weights[ids[b]][13-delta]+=share;
    }
  }
  Graph rows(sites);
  for (int i=0;i<sites;++i) for (int tap=0;tap<27;++tap) {
    if (weights[i][tap]==0) continue;
    const int offset=tap%3-1+n[0]*((tap/3)%3-1+n[1]*(tap/9-1));
    rows[i].push_back({i+offset,weights[i][tap]});
  }
  return rows;
}
}
#endif
