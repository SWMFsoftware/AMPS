#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
// Experimental axial face sensor for a nonnegative, frozen midpoint
// coefficient. Each argument holds BOTH transverse B increments at one of
// three consecutive faces. A rotation about the propagation axis must not
// change the coefficient; limiting each field component independently breaks
// this symmetry. A constant contribution to B cancels before this operation.
// The ratio is invariant to the common scale, so normalize before forming
// the third difference; even finite values near DBL_MAX then have finite
// intermediates. This kernel is available for comparison experiments.
inline double ThirdDifferenceSensor(const std::array<double,2>& u,const std::array<double,2>& v,
                                    const std::array<double,2>& w) {
  double scale=0.;
  for (const auto* pair:{&u,&v,&w}) for (double x:*pair) {
    if (!std::isfinite(x)) return std::numeric_limits<double>::quiet_NaN();
    scale=std::max(scale,std::abs(x));
  }
  if (scale==0.) return 0.;
  const auto norm=[scale](const std::array<double,2>& z) {
    return std::hypot(z[0]/scale,z[1]/scale);
  };
  const double y=w[0]/scale-2*(v[0]/scale)+u[0]/scale;
  const double z=w[1]/scale-2*(v[1]/scale)+u[1]/scale;
  return std::min(1.,std::hypot(y,z)/(norm(w)+2*norm(v)+norm(u)));
}
}
