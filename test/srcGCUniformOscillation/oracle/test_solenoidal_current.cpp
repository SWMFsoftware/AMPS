// Independent modal oracle for the actual production two-curl stencil.
// Use a rectangular periodic lattice: incorrect face offsets, swapped
// derivatives, missing transverse average or an isotropic h are observable.
#include "../../../src/pic/ecsim/solenoidal_current.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

using Vec=std::array<double,3>;
using Index=std::array<int,3>;
using PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent::ScaledStaggeredCurl;

int main() {
  constexpr int N=8;
  const Vec scale{1.,.75,.5};
  const double unit=2*std::acos(-1.)/N;
  double worstSymbol=0.,worstDiv=0.,strongest=0.;
  const auto offset=[](Index i,const Index& j) {
    for (int d=0;d<3;++d) i[d]+=j[d];
    return i;
  };
  for (Index mode : {Index{0,0,0},Index{1,0,0},Index{3,2,1},Index{4,0,0},Index{4,4,2}}) {
    Vec a{};
    for (int d=0;d<3;++d)
      a[d]=2*scale[d]*std::sin(.5*unit*mode[d])*std::cos(.5*unit*mode[(d+1)%3])*std::cos(.5*unit*mode[(d+2)%3]);
    // Basis polarizations test the full 3-by-3 symbol, including the
    // longitudinal null and the sign of the nonzero transverse response.
    for (int p=0;p<3;++p) {
      auto wave=[&](Index i) {return std::cos(unit*(i[0]*mode[0]+i[1]*mode[1]+i[2]*mode[2])+.2);};
      auto corner=[&](Index i) {Vec v{}; v[p]=wave(i); return v;};
      auto center=[&](Index i) {
        return ScaledStaggeredCurl(scale,true,[&](Index j){return corner(offset(i,j));});
      };
      auto correction=[&](Index i) {
        auto v=ScaledStaggeredCurl(scale,false,[&](Index j){return center(offset(i,j));});
        for (auto& x:v) x*=-.25;
        return v;
      };
      for (int k=0;k<N;++k) for (int j=0;j<N;++j) for (int i=0;i<N;++i) {
        const Index pos{i,j,k};
        auto measured=correction(pos);
        const double norm=a[0]*a[0]+a[1]*a[1]+a[2]*a[2];
        double div=0;
        for (int d=0;d<3;++d) {
          const double target=-.25*((d==p?norm:0.)-a[d]*a[p])*wave(pos);
          worstSymbol=std::max(worstSymbol,std::abs(target-measured[d]));
          strongest=std::max(strongest,std::abs(measured[d]));
          // Direct face difference on the correction, independent of the
          // analytic orthogonality a dot [(a dot a)I-aa^T]P = 0.
          for (int u=0;u<2;++u) for (int v=0;v<2;++v) {
            auto lo=pos;
            lo[(d+1)%3]+=u; lo[(d+2)%3]+=v;
            auto hi=lo; ++hi[d];
            div+=.25*scale[d]*(correction(hi)[d]-correction(lo)[d]);
          }
        }
        worstDiv=std::max(worstDiv,std::abs(div));
      }
    }
  }
  std::printf("max_symbol_error=%.4g max_divergence=%.4g max_response=%.4g\n",worstSymbol,worstDiv,strongest);
  return !(worstSymbol<1e-13 && worstDiv<1e-13 && strongest>.5);
}
