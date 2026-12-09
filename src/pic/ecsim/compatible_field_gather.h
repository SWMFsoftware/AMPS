#pragma once

#include "compatible_field.h"

namespace LinkedCochainParticleWork {
namespace Cochain=LinkedCochainAMR;
using Cochain::Index;
using Cochain::Values;
using Vector=std::array<double,3>;

inline double Inner(const Vector& a,const Vector& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

inline Vector Cross(const Vector& a,const Vector& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

inline Vector Rotate(const Vector& source,const Vector& t) {
  // Solve (I - (v -> v × t)) u = source. The skew magnetic part changes
  // direction and supplies zero kinetic work, for either charge sign.
  const Vector cross=Cross(source,t);
  const double along=Inner(source,t),norm=1.+Inner(t,t);
  Vector u{};
  for(int d=0;d<3;++d) u[d]=(source[d]+cross[d]+t[d]*along)/norm;
  return u;
}

struct BasisValue {
  int component;
  bool master;
  double shape;
};

inline std::vector<BasisValue> VectorBasis(const Cochain::Complex& mesh,size_t l,int k,
                                   const Vector& position,bool flipY) {
  const Cochain::Leaf& leaf=mesh.leaves[l];
  const double h=leaf.width*mesh.physicalTick;
  Vector point{};
  for(int d=0;d<3;++d) point[d]=(position[d]-leaf.lower[d]*mesh.physicalTick)/h;
  std::vector<BasisValue> result;
  for(const Cochain::Entity& entity:leaf.keys[k]) {
    // The basis has a unit moment on its own half interval in each
    // oriented direction and a unit point value at its own node in the
    // transverse direction. Convert a line integral to E with h^-1 and
    // a face flux to B with h^-2. For ascending face axes the normal
    // component is (-1)^normal, including a negative xz orientation.
    // A particle in the last cell of a periodic interval still uses
    // that cell's unwrapped coordinates. Only the indices of masters
    // in the stored trace have been wrapped. Wrapping the reference
    // coordinate here would evaluate the wrong polynomial.
    int component=0;
    while(bool(entity.axes&(1u<<component))!=(k==1)) ++component;
    double value=(k==1 ? 1./h : 1./(h*h));
    if(k==2 && component==1 && !flipY) value=-value;
    const Index local=Cochain::LocalBasisIndex(leaf,entity);
    for(int d=0;d<3;++d) {
      if(entity.axes&(1u<<d)) value*=local[d] ? 4*point[d]-1 : 3-4*point[d];
      else value*=Cochain::Nodal(point[d])[local[d]];
    }
    result.push_back({component,mesh.degrees[k].index.count(mesh.Canonical(entity))!=0,value});
  }
  return result;
}

inline Vector Gather(const std::vector<BasisValue>& basis,const std::vector<Cochain::SparseRow>& trace,
              const Values& values,bool dropHanging=false) {
  Vector result{};
  for(size_t i=0;i<basis.size();++i) {
    const auto& b=basis[i];
    if(dropHanging && !b.master) continue;
    result[b.component]+=b.shape*Cochain::Complex::RowValue(trace[i],values);
  }
  return result;
}

inline void Scatter(const std::vector<BasisValue>& basis,const std::vector<Cochain::SparseRow>& trace,
             const Vector& value,double charge,Values& result,bool dropHanging=false) {
  // S^T forms the dual current on this leaf. The P^T sum sends every
  // constrained contribution to its masters, possibly on another rank.
  // No volume factor belongs here. The Maxwell equation's metric inverse
  // converts the final dual into physical field degrees.
  // In particular e^T j = sum_p (H_p e) . q_p W_p vbar_p. This algebra
  // fixes the gather and scatter as transposes, including constraints,
  // and therefore transfers equal energy between fields and particles.
  // The sampled midpoint current used here differs from a current
  // integrated along the entire trajectory for charge continuity.
  for(size_t i=0;i<basis.size();++i) {
    const auto& b=basis[i];
    if(dropHanging && !b.master) continue;
    const double local=charge*b.shape*value[b.component];
    for(const auto& [key,amount]:trace[i]) result[key]+=amount*local;
  }
}

} // namespace LinkedCochainParticleWork
