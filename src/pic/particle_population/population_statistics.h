#pragma once

// Read-only, single-species diagnostics for a Cartesian trilinear cell.
// These quantities measure the distortion caused by a particle-number
// transaction. They never enter the mover, the implicit solve or the
// decision on whether to accept an individual tuple.
//
// This is the eight-vertex, *unconstrained* shape product. A hanging node
// can contribute to several master rows. The full field check also needs
// the master transformation, the old-B rotation and the relative source.
// This local diagnostic deliberately keeps the spatial factor separate.
#include "population_types.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>

namespace PIC::ParticlePopulation::Statistics {
using Wide=long double;
using Shape=std::array<Wide,8>;
using Matrix=std::array<Shape,8>;
struct Beam {
  // Separate the signed halves of the measured distribution along y.
  // This describes peaks after an intervention without assuming that a
  // reconstructed marker has a unique parent beam. The peak position is
  // the centre of the most populated 0.25-sigma bin. Chart units are
  // specified by the caller, and the last bin contains the tail |y|>=8.
  static constexpr Wide width=.25L;
  std::array<Wide,33> bins{};
  Wide weight=0,mean=0,m2=0;
  void add(Wide v,Wide w) {
    const Wide delta=v-mean;
    weight+=w;
    mean+=(w/weight)*delta;
    m2+=w*delta*(v-mean);
    bins[std::size_t(std::min(32.L,std::abs(v)/width))]+=w;
  }
  Wide peak(int sign) const {
    if(weight==0) return std::numeric_limits<Wide>::quiet_NaN();
    return sign*width*(.5L+std::distance(bins.begin(),std::max_element(bins.begin(),bins.end())));
  }
  Wide spread() const {
    return weight ? std::sqrt(std::max(0.L,m2/weight)):std::numeric_limits<Wide>::quiet_NaN();
  }
};

struct Moments {
  Wide W=0, W2=0;
  std::size_t count=0, coincident=0;
  Matrix G{};
  Shape number{};                        // per vertex in represented-particle units
  std::array<Shape,3> flux{};             // per vertex in weight x speed
  std::array<Wide,3> bulk{};
  std::array<std::array<Wide,3>,3> covariance{};
  std::array<Beam,2> beam{};

  Wide effective() const { return W2 ? W*W/W2 : 0; }
  Wide anisotropy(unsigned axis) const {
    // P/(mn) is the weighted velocity covariance. The common mass and
    // density cancel from T_parallel / T_perpendicular for one species.
    if(axis>=3) throw std::invalid_argument("invalid anisotropy axis");
    const Wide perpendicular=(covariance[(axis+1)%3][(axis+1)%3]+
                              covariance[(axis+2)%3][(axis+2)%3])/2;
    return perpendicular ? covariance[axis][axis]/perpendicular-1 :
                           std::numeric_limits<Wide>::quiet_NaN();
  }
  Wide response(unsigned mask) const {
    // z_i=(-1)^popcount(i & mask), where vertex i has the x, y and z
    // corner bits in that order. z^T G z/W probes an alternating electric
    // field in one or more directions. Zero weight leaves it undefined.
    if(mask>7) throw std::invalid_argument("invalid alternating mask");
    if(!W) return std::numeric_limits<Wide>::quiet_NaN();
    Wide sum=0;
    for(unsigned i=0;i<8;++i) for(unsigned j=0;j<8;++j) {
      unsigned m=(i^j)&mask;
      sum+=(m^(m>>1)^(m>>2))&1 ? -G[i][j] : G[i][j];
    }
    return sum/W;
  }
};

inline Moments measure(const CellView& cell) {
  Moments result;
  std::vector<Vec> sites;
  sites.reserve(cell.size);
  if(!cell.records && cell.size) throw std::invalid_argument("null statistical population");
  for(int d=0;d<3;++d) if(!(cell.high[d]>cell.low[d]) || !std::isfinite(cell.high[d]-cell.low[d]))
    throw std::invalid_argument("invalid statistical cell");
  for(std::size_t p=0;p<cell.size;++p) {
    const auto& r=cell.records[p];
    if(!(r.w>0) || !std::isfinite(r.w) || r.species!=cell.records[0].species)
      throw std::invalid_argument("invalid statistical weight or pooled species");
    const Wide w=r.w;
    result.W+=w;
    result.W2+=w*w;
    ++result.count;
    sites.push_back(r.x);
    std::array<Wide,3> u{};
    for(unsigned d=0;d<3;++d) {
      if(!(r.x[d]>=cell.low[d] && r.x[d]<cell.high[d]) || !std::isfinite(r.v[d]))
        throw std::invalid_argument("invalid statistical tuple");
      u[d]=(Wide(r.x[d])-cell.low[d])/(Wide(cell.high[d])-cell.low[d]);
      result.bulk[d]+=w*r.v[d];
    }
    result.beam[r.v[1]>=0].add(r.v[1],w);
    Shape h{};
    for(unsigned i=0;i<8;++i) {
      h[i]=1;
      for(unsigned d=0;d<3;++d) h[i]*=(i>>d)&1 ? u[d] : 1-u[d];
      result.number[i]+=w*h[i];
      for(unsigned d=0;d<3;++d) result.flux[d][i]+=w*h[i]*r.v[d];
      for(unsigned j=0;j<=i;++j) result.G[i][j]+=w*h[i]*h[j];
    }
  }
  if(result.count==0) return result;
  for(unsigned i=0;i<8;++i) for(unsigned j=0;j<i;++j) result.G[j][i]=result.G[i][j];
  for(auto& u:result.bulk) u/=result.W;
  // Centre before multiplication. Subtracting two raw second moments
  // would lose the thermal spread in a cold, translating population.
  for(std::size_t p=0;p<cell.size;++p) {
    const auto& r=cell.records[p];
    for(unsigned i=0;i<3;++i) for(unsigned j=0;j<3;++j)
      result.covariance[i][j]+=r.w*(r.v[i]-result.bulk[i])*(r.v[j]-result.bulk[j])/result.W;
  }
  std::sort(sites.begin(),sites.end());
  for(std::size_t i=0;i<sites.size();) {
    std::size_t j=i+1;
    while(j<sites.size() && sites[j]==sites[i]) ++j;
    if(j>i+1) result.coincident+=j-i;  // include all members, including the first
    i=j;
  }
  return result;
}

inline Wide relativeChange(const Moments& before,const Moments& after) {
  Wide numerator=0,denominator=0;
  for(unsigned i=0;i<8;++i) for(unsigned j=0;j<8;++j) {
    const auto delta=after.G[i][j]-before.G[i][j];
    numerator+=delta*delta;
    denominator+=before.G[i][j]*before.G[i][j];
  }
  if(!denominator) return numerator ? std::numeric_limits<Wide>::infinity() : 0;
  return std::sqrt(numerator/denominator);
}
} // namespace PIC::ParticlePopulation::Statistics
