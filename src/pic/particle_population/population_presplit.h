#pragma once
#include "population_types.h"
#include <algorithm>
#include <cmath>

namespace PIC::ParticlePopulation {
// Legacy same-piece arithmetic is separate from the adaptive spatial
// method. This branch uses a *relative* correction in one owner block.
// On failure the caller must discard both proposed coordinates.
inline bool SamePieceSplit(const Vec& low,const Vec& high,const Vec& position,
                           const Vec& velocity,double weight,Vec& minus,Vec& plus) {
  // x_± = x ± δ e_d, v_± = v, and w_± = w/2. Both children remain
  // in the same AMPS block, so their represented numbers W_block*w/2
  // add to W_block*w. Charge, momentum, kinetic energy and the first
  // position moment are identical in exact arithmetic. Displacing along
  // only one coordinate also preserves every shape affine in that
  // coordinate on the containing piece: [S(x_+) + S(x_-)]/2 = S(x).
  // Pick the axis of largest |v| first. Bound δ by half the distance to
  // a cell face or centre knot, with an additional h/16 spatial cap.
  // Staying inside the piece is essential for the identity; clipping two
  // children independently would also lose the first position moment.
  const double half=weight/2;
  if (!(half>0) || half+half!=weight) return false;
  std::array<int,3> axes{0,1,2};
  std::stable_sort(axes.begin(),axes.end(),[&](int a,int b){return std::abs(velocity[a])>std::abs(velocity[b]);});
  for(int d:axes) {
    const double width=high[d]-low[d];
    const double centre=low[d]+width/2;
    const double clearance=std::min({position[d]-low[d],high[d]-position[d],std::abs(position[d]-centre)});
    const double distance=std::min(width/16,clearance/2);
    minus=plus=position;
    minus[d]-=distance;
    plus[d]+=distance;
    if (minus[d]<position[d] && position[d]<plus[d] &&
        low[d]<minus[d] && plus[d]<high[d] &&
        (plus[d]<centre || minus[d]>centre)) return true;
  }
  return false;
}
}
