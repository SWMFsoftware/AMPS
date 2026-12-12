#pragma once

#include <cmath>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereEndpointGeometry {

// Cartesian cell centres or particle positions in the same physical frame
// as the body centre. A point on the radius is exterior. Using the host
// cell centre here gives a union of Cartesian cells for pure absorption.
// Using the endpoint itself gives the analytic-radius test for reflection.
inline bool Inside(const double* point,const double* centre,double radius) {
  return std::hypot(point[0]-centre[0],point[1]-centre[1],point[2]-centre[2])<radius;
}

// End-of-push reflection model. Reflect the endpoint radially to 2R-r
// and apply v' = v - 2(v.n)n only when v.n is negative. The velocity
// operation preserves the tangential velocity and speed. The position
// update has no inferred impact time and can differ from continuing an
// oblique drift from its first contact. The previous point has no role.
// The radial normal is undefined at r=0. Leave that case at its endpoint.
inline void Reflect(double* point,double* velocity,const double* centre,double radius) {
  double normal[]{point[0]-centre[0],point[1]-centre[1],point[2]-centre[2]};
  const double r=std::hypot(normal[0],normal[1],normal[2]);
  if (r==0.) return;
  double vn=0.;
  for (int d=0;d<3;++d) {
    normal[d]/=r;
    vn+=velocity[d]*normal[d];
  }
  for (int d=0;d<3;++d) {
    point[d]=centre[d]+(2.*radius-r)*normal[d];
    if (vn<0.) velocity[d]-=2.*vn*normal[d];
  }
}

}
