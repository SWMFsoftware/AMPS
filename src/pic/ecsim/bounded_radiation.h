#pragma once

#include "composite_nodal.h"

#include <array>
#include <cstddef>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedRadiation {

// E=e+E0 and B=b+B0 are split around constant incident fields. For
// outward unit normal n, the incoming Maxwell characteristic of the
// perturbation is e_t+n×b. Setting it to zero gives n×b=-e_t on the
// exterior trace. The integrated Ampère equation then gains +Γ e on
// its left, where Γ represents ∫ v_t·e_t over the six outer faces.
// This vacuum impedance matches normally incident Maxwell waves.
// Oblique waves and plasma modes can still reflect.
//
// Lump the trace mass in master-node space using the integral of each
// constrained trilinear shape on the face. Each leaf face contributes
// A/4 at each corner, then each corner distributes its weight by P^T.
// This is the row sum of the trace mass (the shapes sum to one), so
// constant tangential traces are exact and the weights are positive.
// An edge or corner receives each incident face's term, counting each
// physical face once. The enclosed sphere has no outer-face terms.
//
// faces selects the outer faces that carry the impedance term (bit
// 2*axis+high: x-min 1, x-max 2, y-min 4, y-max 8, z-min 16, z-max 32;
// the layout of BoundedMagnetic::Settings::prescribedFaces). The default
// is all six. A face that is not selected has zero face mass, zero
// diagonal contribution and zero work: the caller fixes the electric
// field of its nodes to the background instead (mixed closure).
class Plan {
  using Values=CompositeNodal::Values;
  std::array<Values,6> faceMass;
  Values diagonal;

public:
  Plan(const CompositeNodal::Operator& mesh,const std::vector<CompositeNodal::Leaf>& leaves,
       int wallTick,double tick,unsigned faces=63u):diagonal(mesh.volume.size()) {
    for(auto& weights:faceMass) weights.resize(mesh.nodes.size());
    for(std::size_t l=0;l<leaves.size();++l) {
      const auto& leaf=leaves[l];
      const double width=tick*leaf.width;
      for(int axis=0;axis<3;++axis) for(unsigned high=0;high<2;++high) {
        const int plane=leaf.lower[axis]+high*leaf.width;
        if(plane!=(high ? wallTick : 0)) continue;
        if(!((faces>>(2*axis+high))&1u)) continue;
        auto& weights=faceMass[2*axis+high];
        const auto& corners=mesh.CornerTrace(l);
        for(unsigned c=0;c<8;++c) if(((c>>axis)&1u)==high)
          for(const auto& [master,p]:corners[c]) weights[master]+=(width*width/4)*p;
      }
    }
    for(int face=0;face<6;++face)
      for(std::size_t node=0;node<mesh.nodes.size();++node)
        for(int component=0;component<3;++component) if(component!=face/2)
          diagonal[3*node+component]+=faceMass[face][node];
  }

  const Values& Diagonal() const {return diagonal;}
  double FaceArea(int face) const {
    double total=0.;
    for(double weight:faceMass[face]) total+=weight;
    return total;
  }

  // At midpoint, Δt/(4π) e_m^T Γ e_m is the signed work flowing out.
  // Compute it from individual face weights so the energy check tests
  // the contribution that was folded into the actual assembled rows.
  std::array<long double,6> Work(const Values& e,double dtOverFourPi) const {
    std::array<long double,6> result{};
    for(int face=0;face<6;++face)
      for(std::size_t n=0;n<faceMass[face].size();++n)
        for(int d=0;d<3;++d) if(d!=face/2) {
          const long double tangent=e[3*n+d];
          result[face]+=faceMass[face][n]*tangent*tangent;
        }
    for(auto& work:result) work*=dtOverFourPi;
    return result;
  }

  // The sums of Work over the listed nodes only (ascending), before the
  // factor dt/4pi: the same term expression and, within each face, the
  // same node and component order. field_sums = owner adds these partials
  // over the ranks in rank order and then applies the factor.
  std::array<long double,6> WorkPartial(const Values& e,const std::vector<std::size_t>& nodes) const {
    std::array<long double,6> result{};
    for(int face=0;face<6;++face)
      for(auto n:nodes)
        for(int d=0;d<3;++d) if(d!=face/2) {
          const long double tangent=e[3*n+d];
          result[face]+=faceMass[face][n]*tangent*tangent;
        }
    return result;
  }

  // For the rounding bound of the owner-sum self-tests: the sum of |term| of
  // Work over all nodes before the factor dt/4pi, and the number of terms
  // on each face.
  std::array<long double,6> WorkAbsolute(const Values& e) const {
    std::array<long double,6> result{};
    for(int face=0;face<6;++face)
      for(std::size_t n=0;n<faceMass[face].size();++n)
        for(int d=0;d<3;++d) if(d!=face/2) {
          const long double tangent=e[3*n+d];
          result[face]+=std::abs(faceMass[face][n]*tangent*tangent);
        }
    return result;
  }
  std::size_t TermsPerFace() const {return 2*faceMass[0].size();}
};

}
