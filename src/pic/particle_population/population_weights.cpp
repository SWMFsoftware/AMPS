#include "population_weights.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace PIC::ParticlePopulation {
namespace {
using Real=long double;
constexpr int equations=5;
using Column=std::array<Real,equations>;
constexpr Real momentLimit=2.e-13L;
constexpr double correctionFloor=1.e-50; // individual AMPS storage contract

// All members of a tuple must carry the *same* mass and signed charge.
// Then conservation of represented number, momentum and kinetic energy
// reduces to the five sums below. Neither the assumed flow velocity nor
// the magnetic field belongs in these five laboratory-frame checks.
Column moments(const Record& r,const Vec& origin) {
  const Real x=Real(r.v[0])-origin[0], y=Real(r.v[1])-origin[1], z=Real(r.v[2])-origin[2];
  return {1,x,y,z,(x*x+y*y+z*z)/2};
}
bool valid(const Record& r,int species) {
  if(r.species!=species || !std::isfinite(r.w) || !(r.w>0)) return false;
  for (int d=0;d<3;++d) if(!std::isfinite(r.x[d]) || !std::isfinite(r.v[d])) return false;
  return true;
}

std::string check(const Work& before,const Work& after,double base,Real& residual) {
  if(before.empty() || after.empty() || !std::isfinite(base) || base<=0) return "invalid tuple or base";
  const int species=before.front().species;
  Column difference{},gross{};
  for(int pass=0;pass<2;++pass) {
    for(const auto& r:(pass ? after:before)) {
      if(!valid(r,species)) return "invalid tuple member";
      const double correction=r.w/base;
      if(!std::isfinite(correction) || correction<correctionFloor) return "unrepresentable weight";
      // The owner records a relative weight. Certify what a subsequent
      // deposit actually reads, including both binary64 roundings. The
      // pre-operation records already came from that deposit convention.
      const double w=pass ? correction*base : r.w;
      if(!std::isfinite(w) || !(w>0)) return "unrepresentable weight";
      auto a=moments(r,{});
      for(int j=0;j<equations;++j) {
        const Real value=w*a[j];
        difference[j]+=pass ? value:-value;
        gross[j]+=std::abs(value);
      }
    }
  }
  residual=0;
  for(int j=0;j<equations;++j) {
    if(!std::isfinite(difference[j]) || !std::isfinite(gross[j])) return "nonfinite moment";
    if(gross[j]==0 && difference[j]!=0) return "zero-scale moment";
    if(gross[j]>0) residual=std::max(residual,std::abs(difference[j])/gross[j]);
  }
  return residual<=momentLimit ? "" : "stored moment residual";
}
}

std::string CheckTuple(const Work& before,const Work& after,double base) {
  Real residual=0;
  return check(before,after,base,residual);
}

WeightResult SolveWeights(const Work& group,int p,double ratioLimit,double base) {
  WeightResult result;
  auto fail=[&](const char* error) {
    result.weights.clear();
    result.error=error;
    return result;
  };
  if(p<5 || p>16 || group.size()<=std::size_t(p) || !std::isfinite(base) || base<=0 ||
     !std::isfinite(ratioLimit) || (ratioLimit!=0 && ratioLimit<1)) return fail("invalid weight solve");
  for(const Record& r:group)
    if(!valid(r,group[0].species)) return fail("invalid weight input");

  // Let A consist of the first p survivor columns (1,v,|v|^2/2).
  // Only deleted particles contribute to d, the right hand side for
  // the *increment*.  Solve
  //    B y = d,    B = A diag(sqrt(w)),    w' = w + sqrt(w) y.
  // The minimum-Euclidean-norm y uniquely minimizes sum (w'-w)^2/w.
  // For p=5 the constraints alone determine the result. Translating all
  // velocities by the first survivor is an invertible row transformation
  // of these same five equations. It avoids subtraction of two large bulk
  // energies in a cold stream. No weight normalization by total charge is
  // used, so the calculation is independent of the sign of the species.
  constexpr int maxSurvivors=16;
  using Vector=std::array<Real,maxSurvivors>;
  std::array<Vector,equations> v{},reflector{};
  Column rhs{};
  Vector root{};
  const auto origin=group.front().v;
  for(std::size_t i=0;i<group.size();++i) {
    const auto a=moments(group[i],origin);
    if(i<std::size_t(p)) {
      root[i]=std::sqrt(Real(group[i].w));
      for(int j=0;j<equations;++j) v[j][i]=a[j]*root[i];
    } else {
      for(int j=0;j<equations;++j) rhs[j]+=group[i].w*a[j];
    }
  }

  // Column-pivoted Householder QR of B^T. Each constraint is divided by
  // its survivor norm, including the RHS. Recompute the tiny trailing
  // norms at each pivot instead of downdating near the rank cutoff.
  // Avoid the Gram matrix, whose conditioning squares the spread in B.
  auto norm=[p](const Vector& x,int first) {
    Real s=0;
    for(int i=first;i<p;++i) s+=x[i]*x[i];
    return std::sqrt(s);
  };
  auto apply=[p](Vector& x,const Vector& h,int first) {
    Real dot=0;
    for(int i=first;i<p;++i) dot+=h[i]*x[i];
    for(int i=first;i<p;++i) x[i]-=2*dot*h[i];
  };
  for(int j=0;j<equations;++j) {
    const Real scale=norm(v[j],0);
    if(!std::isfinite(scale) || !(scale>0)) return fail("singular constraint");
    result.scales[j]=scale;
    result.permutation[j]=j;
    rhs[j]/=scale;
    for(int i=0;i<p;++i) v[j][i]/=scale;
  }
  // Input and stored weights are binary64 even where long double has
  // extra bits. Treat a trailing direction within 64*p input epsilons
  // of the unit-norm columns as unresolved. Never drop an equation.
  const Real rankFloor=64*p*std::numeric_limits<double>::epsilon();
  Real largest=0,smallest=1;
  for(int k=0;k<equations;++k) {
    int pivot=k;
    for(int j=k+1;j<equations;++j)
      if(norm(v[j],k)>norm(v[pivot],k)) pivot=j;
    std::swap(v[k],v[pivot]);
    std::swap(rhs[k],rhs[pivot]);
    std::swap(result.permutation[k],result.permutation[pivot]);
    const Real diag=norm(v[k],k);
    if(!std::isfinite(diag) || !(diag>rankFloor)) return fail("rank deficient");
    result.pivots[k]=diag;
    largest=std::max(largest,diag);
    smallest=std::min(smallest,diag);
    ++result.rank;
    auto& h=reflector[k];
    h=v[k];
    h[k]+=std::copysign(diag,h[k]);
    const Real length=norm(h,k);
    for(int i=k;i<p;++i) h[i]/=length;
    for(int j=k;j<equations;++j) apply(v[j],h,k);
  }
  result.condition=largest/smallest; // pivot spread, not the spectral condition number

  // B^T P = Q R. Forward solve R^T z=P^T d using the permuted,
  // equilibrated RHS. Set the null coordinates to zero before applying
  // Q in reverse reflector order. This last choice enforces minimality.
  Vector y{};
  for(int i=0;i<equations;++i) {
    Real value=rhs[i];
    for(int j=0;j<i;++j) value-=v[i][j]*y[j];
    y[i]=value/v[i][i];
  }
  for(int j=equations-1;j>=0;--j) apply(y,reflector[j],j);
  Work survivors(group.begin(),group.begin()+p);
  for(int i=0;i<p;++i) {
    const double w=double(group[i].w+root[i]*y[i]);
    const double stored=(w/base)*base;
    if(!(w>0) || !std::isfinite(w) || !(stored>0) || !std::isfinite(stored))
      return fail("nonpositive solution");
    const Real ratio=Real(stored)/group[i].w;
    result.maxRatio=std::max(result.maxRatio,std::max(ratio,1/ratio));
    const Real delta=Real(stored)-group[i].w;
    result.objective+=delta*delta/group[i].w;
    survivors[i].w=w;
    result.weights.push_back(w);
  }
  // Positivity takes precedence across the entire tuple. A premature
  // ratio return could conceal a negative weight later in the group and
  // misclassify a physically impossible solution as a tuning rejection.
  if(ratioLimit>0 && result.maxRatio>ratioLimit) return fail("weight ratio");
  result.error=check(group,survivors,base,result.residual);
  if(!result.error.empty()) result.weights.clear();
  return result;
}
}
