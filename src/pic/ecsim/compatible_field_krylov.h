#pragma once

#include "compatible_field_metric.h"

namespace LinkedCochainCrossing {
namespace C=LinkedCochainAMR;
namespace V=C::LinkedVacuum;
using C::Require;
using C::Values;
inline constexpr double tolerance=5e-13;

inline double Norm(const Values& v) { return std::sqrt(C::Dot(v,v)); }
struct KrylovResult { Values midpoint; double residual; int iterations; int restarts; };

// Restarted right-preconditioned GMRES. Arnoldi uses the action of the
// system in the caller's Krylov coordinates. The residual callback supplies
// f-Ax in those same coordinates for restart and acceptance. This lets the
// vacuum nodal wrapper evaluate the physical equation after undoing its
// change of variables, including rounding from recovering the midpoint.
// Count each Arnoldi column against the budget. A restart is counted only
// when another cycle actually begins, rather than on the final check.
template<class Action,class Residual,class Preconditioner,class DotProduct>
KrylovResult SolveWithDot(const Action& apply,Values x,
                          int length,int budget,int maxCalls,double target,double scale,
                          const Residual& residual,const Preconditioner& precondition,
                          const DotProduct& dot) {
  int steps=0, cycles=0;
  while(true) {
    auto r=residual(x);
    const double beta=std::sqrt(dot(r,r)),relative=scale==0. ? beta : beta/scale;
    Require(std::isfinite(relative),"coupled AMR: nonfinite GMRES residual");
    if(relative<=target) return {std::move(x),relative,steps,std::max(0,cycles-1)};
    if (steps>=budget || cycles>=maxCalls) {
      if (!PIC::ThisThread)
        std::fprintf(stderr,"ECSIM GMRES exhausted: iterations=%d restart_length=%d residual=%.17g target=%.17g\n",
                     steps,length,relative,target);
      Require(false,"coupled AMR: GMRES exhausted above true residual tolerance");
    }
    for(auto& v:r) v/=beta;
    const int cycle=std::min(length,budget-steps);
    std::vector<Values> basis,preconditioned;
    basis.push_back(std::move(r));
    std::vector<Values> h(cycle,Values(cycle+1));
    Values cs(cycle),sn(cycle),g(cycle+1);
    g[0]=beta;
    int used=0;
    for(int j=0;j<cycle;++j) {
      auto z=precondition(basis[j]);
      auto w=apply(z);
      preconditioned.push_back(std::move(z));
      // Twice-orthogonalized Arnoldi on A M_E(diag)^(-1). Rotation of
      // the Hessenberg columns supplies the least-squares residual, used
      // only to decide when to recompute the original residual.
      for(int pass=0;pass<2;++pass) for(int i=0;i<=j;++i) {
        const double c=dot(basis[i],w);
        h[j][i]+=c;
        w=V::Axpy(std::move(w),-c,basis[i]);
      }
      const double next=std::sqrt(dot(w,w));
      h[j][j+1]=next;
      for(int i=0;i<j;++i) {
        const double a=h[j][i],b=h[j][i+1];
        h[j][i]=cs[i]*a+sn[i]*b;
        h[j][i+1]=-sn[i]*a+cs[i]*b;
      }
      const double norm=std::hypot(h[j][j],next);
      Require(norm>0. && std::isfinite(norm),"coupled AMR: GMRES breakdown");
      cs[j]=h[j][j]/norm;
      sn[j]=next/norm;
      h[j][j]=norm;
      g[j+1]=-sn[j]*g[j];
      g[j]*=cs[j];
      used=j+1;
      if(std::abs(g[j+1])<=.5*target*(scale==0. ? 1. : scale) || next==0.) break;
      for(auto& v:w) v/=next;
      basis.push_back(std::move(w));
    }
    for(int j=used-1;j>=0;--j) {
      for(int i=j+1;i<used;++i) g[j]-=h[i][j]*g[i];
      g[j]/=h[j][j];
      x=V::Axpy(std::move(x),g[j],preconditioned[j]);
    }
    steps+=used;
    ++cycles;
  }
}

template<class Action,class Residual,class Preconditioner>
KrylovResult Solve(const Action& apply,const Values& rhs,Values x,
                   int length,int budget,double target,
                   const Residual& residual,const Preconditioner& precondition) {
  return SolveWithDot(apply,std::move(x),length,budget,budget,target,Norm(rhs),
                      residual,precondition,C::Dot);
}

template<class Action,class Residual>
KrylovResult Solve(const Action& apply,const Values& rhs,Values x,
                   const Values& diagonal,int length,int budget,double target,
                   const Residual& residual) {
  return Solve(apply,rhs,std::move(x),length,budget,target,residual,
      [&](Values z) {
        for (std::size_t i=0;i<z.size();++i) z[i]/=diagonal[i];
        return z;
      });
}

template<class Action>
KrylovResult Solve(const Action& apply,const Values& rhs,Values x,
                   const Values& diagonal,int length,int budget,double target=tolerance) {
  // Edge/face and loaded nodal verification use the original Euclidean
  // residual and diagonal right preconditioner in physical coordinates.
  return Solve(apply,rhs,std::move(x),diagonal,length,budget,target,
               [&](const Values& value) {return C::Diff(rhs,apply(value));});
}

} // namespace LinkedCochainCrossing
