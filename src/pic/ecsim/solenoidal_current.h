// Periodic corner-to-centre curl and its volume adjoint. Pass scale[d]=1/h_d
// for the dimensional magnetic midpoint operator, or h_min/h_d to obtain
// h_min times the curl for the dimensionless full-orbit current correction.
// Applying this routine twice maps corner -> centre -> corner, using the
// same transverse averages as the ECSIM second-order staggered curls.
#pragma once
#include <array>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent {
template<class Sample>
inline std::array<double,3> ScaledStaggeredCurl(const std::array<double,3>& scale,
                                                bool toCenter,Sample sample) {
  std::array<double,3> result{};
  // The eight corners of one centre are [0,1]^3 relative to its lower
  // corner. The eight centres about a corner are [-1,0]^3. In either
  // case subtract the lower face from the upper and average its four
  // values. Accumulating differences first annihilates a constant field.
  const int origin=toCenter ? 0 : -1;
  for (int d=0;d<3;++d) {
    const int a=(d+1)%3,b=(d+2)%3;
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
      std::array<int,3> lo{origin,origin,origin};
      lo[a]+=i; lo[b]+=j;
      auto hi=lo; ++hi[d];
      const auto& lower=sample(lo);
      const auto& upper=sample(hi);
      result[b]+=0.25*scale[d]*(upper[a]-lower[a]);
      result[a]-=0.25*scale[d]*(upper[b]-lower[b]);
    }
  }
  return result;
}
}
