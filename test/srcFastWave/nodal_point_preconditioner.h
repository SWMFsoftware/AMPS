// Fixed right preconditioners for the composite-nodal verification driver.
// They approximate the field solve only. The physical current, energy
// ledger, Faraday update, force gather and GMRES acceptance still use the
// original particle-loaded operator.
#pragma once
#include "ecsim/composite_nodal.h"
#include <cmath>
#include <string_view>

namespace NodalStudy {
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
using Block=std::array<std::array<double,3>,3>;
enum class Arm { Archived, Identity, Volume, VacuumDiagonal, Scalar, Point };
inline constexpr std::array<std::string_view,6> names{
    "archived","identity","volume","vacuum-diagonal","scalar-jacobi","point-jacobi"};
inline Arm Parse(std::string_view name) {
  for (unsigned i=0;i<names.size();++i) if (names[i]==name) return static_cast<Arm>(i);
  throw std::invalid_argument("unknown composite-nodal preconditioner");
}

class PointInverse {
  Arm arm;
  std::vector<Block> factors;
public:
  // The species moments in plasma[l] are *integrated over the leaf*:
  // sum_s 4 pi (dt/2)^2 W_s q_s^2/m_s (I+t_s t_s^T)/(1+t_s^2).
  // t_s=(dt/2) q_s Bguide/m_s. The symmetric part gives a positive
  // surrogate even in a magnetized plasma. Empty leaves contribute zero
  // plasma response. Dropping the skew rotation here does not remove it
  // from the true operator. The reference density is uniform within a
  // leaf; displaced marker shapes remain in the physical action.
  PointInverse(Arm choice,const N::Operator& mesh,std::size_t leaves,double half,
               const std::vector<Block>& plasma):arm(choice),factors(mesh.nodes.size()) {
    if (choice==Arm::Archived) throw std::invalid_argument("archived inverse has its own dispatch");
    const bool maxwell=choice>=Arm::VacuumDiagonal;
    const bool loaded=choice==Arm::Scalar || choice==Arm::Point;
    if (loaded && plasma.size()!=leaves) throw std::invalid_argument("missing leaf plasma moments");
    for(std::size_t i=0;i<factors.size();++i) for(int d=0;d<3;++d)
      factors[i][d][d]=choice==Arm::Identity ? 1. : mesh.volume[3*i+d];
    for(std::size_t l=0;maxwell && l<leaves;++l) {
      for(const auto& row:mesh.CurlRows(l)) for(auto it=row.begin();it!=row.end();++it) {
        const auto [index,w]=*it;
        for(auto jt=row.lower_bound(index-index%3);jt!=row.end() && jt->first/3==index/3;++jt)
          factors[index/3][index%3][jt->first%3]+=half*half*mesh.CellVolume(l)*w*jt->second;
      }
      if(!loaded) continue;
      // Integral of N_a N_b / V on a trilinear cell is a tensor product
      // of the one-dimensional integrals 1/3 (same end) and 1/6 (other).
      // For master i form sum_ab P_ai M_ab P_bi. This retains cross terms
      // from fine corners constrained to the same coarse master.
      const auto& trace=mesh.CornerTrace(l);
      for(unsigned a=0;a<8;++a) for(auto [i,pa]:trace[a]) {
        double integral=0.;
        for(unsigned b=0;b<8;++b) {
          const auto it=trace[b].find(i);
          if(it==trace[b].end()) continue;
          double w=1.;
          for(int d=0;d<3;++d) w*=((a^b)&(1u<<d)) ? 1./6 : 1./3;
          integral+=pa*it->second*w;
        }
        for(int d=0;d<3;++d) for(int e=0;e<3;++e) factors[i][d][e]+=integral*plasma[l][d][e];
      }
    }
    // Use the archived division order for the explicit volume control.
    // Two divisions by sqrt(V) can round differently from one by V.
    if(arm==Arm::Volume || arm==Arm::Identity) return;
    // Store lower Cholesky factors once. Scalar controls discard off-node
    // AND off-component entries. Inverses use triangular substitution.
    for(auto& b:factors) for(int i=0;i<3;++i) for(int j=0;j<=i;++j) {
      double v=(arm==Arm::Point || i==j) ? b[i][j] : 0.;
      for(int k=0;k<j;++k) v-=b[i][k]*b[j][k];
      if(i==j && (!(v>0.) || !std::isfinite(v))) throw std::runtime_error("invalid nodal preconditioner pivot");
      b[i][j]=i==j ? std::sqrt(v) : v/b[j][j];
    }
  }

  N::Values Apply(N::Values x) const {
    if(x.size()!=3*factors.size()) throw std::invalid_argument("nodal preconditioner size mismatch");
    if(arm==Arm::Identity) return x;
    if(arm==Arm::Volume) {
      for(std::size_t i=0;i<x.size();++i) x[i]/=factors[i/3][i%3][i%3];
      return x;
    }
    for(std::size_t n=0;n<factors.size();++n) {
      const auto& b=factors[n];
      auto* z=x.data()+3*n;
      for(int i=0;i<3;++i) {
        for(int j=0;j<i;++j) z[i]-=b[i][j]*z[j];
        z[i]/=b[i][i];
      }
      for(int i=2;i>=0;--i) {
        for(int j=i+1;j<3;++j) z[i]-=b[j][i]*z[j];
        z[i]/=b[i][i];
      }
    }
    return x;
  }
};
} // namespace NodalStudy
