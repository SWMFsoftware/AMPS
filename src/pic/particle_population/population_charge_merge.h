#pragma once

#include "population_weights.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace PIC::ParticlePopulation {
namespace ChargeMergeDetail {

// A weight-only resampler for ONE species in ONE physical leaf. The returned
// vector has one entry per original, with one exact zero marking the slot to
// delete. Never store that zero as an AMPS individual weight correction.
// Positions, velocities and magnetic rotation parameters are never modified.
// The caller supplies a keyed uniform draw independent of the chosen group.
// The optional extra rows protect the Cartesian pressure diagonal under
// repeated thinning. No direction along B is assumed by either kernel.
template<bool diagonal>
inline WeightResult Solve(const Work& old,const CellView& cell,double ratio,double draw) {
  using Real=long double;
  constexpr int n=16, rows=diagonal ? 14 : 12, freedom=n-rows;
  constexpr Real tolerance=2.e-13L; // relative to gross contributions, as in CheckTuple
  constexpr Real rankFloor=64*n*std::numeric_limits<double>::epsilon();
  constexpr double correctionFloor=1.e-50;
  using Vector=std::array<Real,n>;
  using Matrix=std::array<Vector,rows>;
  WeightResult result;
  auto fail=[&](const char* error) {
    result.error=error;
    result.weights.clear();
    return result;
  };
  if(old.size()!=n || !(draw>=0 && draw<1) || !std::isfinite(ratio) || ratio<1 ||
     !std::isfinite(cell.base) || !(cell.base>0)) return fail("invalid charge merge input");
  for(int d=0;d<3;++d)
    if(!(cell.high[d]>cell.low[d]) || !std::isfinite(cell.high[d]-cell.low[d]))
      return fail("invalid charge merge geometry");

  // With x in the half-open leaf let xi=(x-low)/h. The local corner row
  // H_c is the product of xi_d or 1-xi_d selected by the three corner bits.
  // A constrained master gathers via H P, so the corresponding deposit is
  // P^T H^T w. Preserving all eight local numbers H^T w preserves that
  // deposit even if a hanging corner expands into several coarse masters.
  // Sum_c H_c=1 already includes represented number. The species charge
  // and mass are common factors and cancel in these homogeneous equations.
  // The other rows preserve momentum and either scalar kinetic energy or
  // each of its three Cartesian components. The latter also preserves
  // every diagonal pressure component since the bulk velocity is fixed,
  // but the three off-diagonal moments may still change. We
  // translate v by one original velocity to avoid losing thermal energy
  // in a cold drifting population, an invertible change of the row space.
  Matrix physical{};
  Vector root{};
  for(int i=0;i<n;++i) {
    const auto& p=old[i];
    if(p.species<0 || p.species!=old.front().species || p.arrival || !std::isfinite(p.w) ||
       !std::isfinite(p.w/cell.base) || p.w/cell.base<correctionFloor)
      return fail("invalid charge merge member");
    Real xi[3]{};
    for(int d=0;d<3;++d) {
      if(!(cell.low[d]<=p.x[d] && p.x[d]<cell.high[d]) || !std::isfinite(p.v[d]))
        return fail("invalid charge merge point");
      xi[d]=(Real(p.x[d])-cell.low[d])/(Real(cell.high[d])-cell.low[d]);
      const Real v=Real(p.v[d])-old.front().v[d];
      physical[8+d][i]=v;
      physical[diagonal ? 11+d : 11][i]+=v*v/2;
    }
    for(int c=0;c<8;++c)
      physical[c][i]=(c&1 ? xi[0] : 1-xi[0])*(c&2 ? xi[1] : 1-xi[1])*(c&4 ? xi[2] : 1-xi[2]);
    root[i]=std::sqrt(Real(p.w));
  }

  if constexpr(diagonal) {
    // A cold drifting beam can pick up last-bit velocity differences
    // in a field solve. Normalizing a momentum row proportional to these
    // differences, and its square, would give both rows unit norm.
    // QR can then report full numerical rank for a thermally unresolved
    // population. Replacing one marker in such a group has no sampling
    // justification and the rounding of its new weights can dominate
    // the tiny signed continuity defect of two co-drifting species.
    //
    // Compare twice the peculiar and raw kinetic energies per unit mass
    // in the solver frame, using the original represented weights.
    // Refuse the entire tuple if the thermal trace lies within one
    // relative binary64 spacing of the raw second moment. This test is
    // deliberately relative to the observed beam, with no absolute
    // velocity cutoff. Scaling all velocities or weights by a common
    // positive factor leaves the decision unchanged. A slow distribution
    // centered near zero can still have well resolved thermal structure.
    // The routine retains the separate pivot tests for cold individual
    // axes and correlated positions even when the trace is resolved.
    //
    // Never form thermal energy as raw energy minus bulk energy. That
    // subtraction loses precisely the information used in this test.
    // The shifted momentum rows above already hold v_i - v_first.
    Real sumW=0,raw=0,thermal=0;
    std::array<Real,3> mean{};
    for(int i=0;i<n;++i) {
      const Real w=old[i].w;
      sumW+=w;
      for(int d=0;d<3;++d) {
        const Real v=old[i].v[d];
        raw+=w*v*v;
        mean[d]+=w*physical[8+d][i];
      }
    }
    for(auto& value:mean) value/=sumW;
    for(int i=0;i<n;++i) for(int d=0;d<3;++d) {
      const Real peculiar=physical[8+d][i]-mean[d];
      thermal+=old[i].w*peculiar*peculiar;
    }
    constexpr Real energyResolution=std::numeric_limits<double>::epsilon();
    if(!std::isfinite(raw) || !std::isfinite(thermal) || thermal<=energyResolution*raw)
      return fail("unresolved thermal energy");
  }

  // Write delta_w = diag(sqrt(w)) y. The Euclidean norm of y measures
  // sum(delta_w^2 / w), the same metric used in the fast five-row solve.
  // Column-pivoted QR of [A diag(sqrt(w))]^T gives a 4- or 2-column orthonormal
  // kernel Z in the last columns of Q. Normalize rows first so length and
  // velocity units cannot decide rank. Never drop an unresolved constraint
  // or form normal equations. The pivot spread is a diagnostic only.
  Matrix qr=physical;
  auto norm=[](const Vector& u,int first) {
    Real sum=0;
    for(int i=first;i<n;++i) sum+=u[i]*u[i];
    return std::sqrt(sum);
  };
  auto reflect=[](const Vector& h,Vector& x,int first) {
    Real dot=0;
    for(int i=first;i<n;++i) dot+=h[i]*x[i];
    for(int i=first;i<n;++i) x[i]-=2*dot*h[i];
  };
  for(auto& col:qr) {
    for(int i=0;i<n;++i) col[i]*=root[i];
    const Real length=norm(col,0);
    if(!std::isfinite(length) || !(length>0)) return fail("singular charge constraint");
    for(auto& a:col) a/=length;
  }
  Real largest=0,smallest=1;
  for(int k=0;k<rows;++k) {
    int pivot=k;
    Real best=0;
    for(int j=k;j<rows;++j) {
      const Real length=norm(qr[j],k);
      if(length>best) {best=length; pivot=j;}
    }
    if(!std::isfinite(best) || !(best>rankFloor)) return fail("rank deficient charge constraints");
    std::swap(qr[k],qr[pivot]);
    ++result.rank;
    smallest=std::min(smallest,best);
    largest=std::max(largest,best);
    auto& h=qr[k]; // overwrite the eliminated column with its reflector
    h[k]+=std::copysign(best,h[k]);
    const Real length=norm(h,k);
    for(int i=k;i<n;++i) h[i]/=length;
    for(int j=k+1;j<rows;++j) reflect(h,qr[j],k);
  }
  result.condition=largest/smallest;
  using Point=std::array<Real,freedom>;
  std::array<Point,n> relative{};
  for(int j=0;j<freedom;++j) {
    Vector z{};
    z[rows+j]=1;
    for(int k=rows-1;k>=0;--k) reflect(qr[k],z,k);
    for(int i=0;i<n;++i) relative[i][j]=z[i]/root[i];
  }

  // For a unit direction u, relative changes along the line are t*r_i.u
  // where r_i=Z_i/sqrt(w_i). The farthest pair maximizes their separation
  // over directions. Search shorter chords only if both possible endpoints
  // are not admissible. A pair is eligible only when its two members are
  // the unique deletion endpoints and ALL other weights remain in bounds.
  // The maximum distance search below retains the first exact tie. No
  // endpoint is favored on the basis of its effect on a measured field.
  Vector direction{};
  Real positive=0,negative=0,bestDistance=0;
  int dropPlus=-1,dropMinus=-1;
  const Real minimum=1/Real(ratio);
  for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
    Point u{};
    Real distance=0;
    for(int k=0;k<freedom;++k) {
      u[k]=relative[i][k]-relative[j][k];
      distance+=u[k]*u[k];
    }
    if(!(distance>bestDistance) || !std::isfinite(distance)) continue;
    auto project=[&](int l) {
      Real dot=0;
      for(int k=0;k<freedom;++k) dot+=relative[l][k]*u[k];
      return dot;
    };
    const Real hi=project(i),lo=project(j);
    if(!(hi>0 && lo<0)) continue;
    const Real plus=-1/lo,minus=1/hi;
    Vector candidate{};
    bool ok=true;
    for(int l=0;l<n;++l) {
      candidate[l]=project(l);
      const Real a=1+plus*candidate[l],b=1-minus*candidate[l];
      if((l!=j && !(a>=minimum && a<=ratio)) || (l!=i && !(b>=minimum && b<=ratio))) {
        ok=false;
        break;
      }
    }
    if(ok) {
      bestDistance=distance;
      direction=candidate;
      positive=plus; negative=minus;
      dropPlus=j; dropMinus=i;
    }
  }
  if(dropPlus<0) return fail("no feasible charge chord");

  // Re-evaluate thermal energy about the original mean independently of
  // the translated solve row. Keep the mean relative to v_0 so the small
  // velocity deviations never have to be added back to a large drift.
  constexpr int heatRows=diagonal ? 3 : 1;
  std::array<Vector,heatRows> thermal{};
  for(int d=0;d<3;++d) {
    Real mass=0,momentum=0;
    for(int i=0;i<n;++i) {
      mass+=old[i].w;
      momentum+=physical[8+d][i]*old[i].w;
    }
    const Real mean=momentum/mass;
    for(int i=0;i<n;++i) {
      const Real v=physical[8+d][i]-mean;
      thermal[diagonal ? d : 0][i]+=v*v/2;
    }
  }

  // Two-sided stochastic rounding. The first and last feasible points are
  // w+positive*d and w-negative*d, d_i=w_i*direction_i. Select the former
  // with probability negative/(positive+negative) so E[delta_w | group]=0.
  // This cancels conditional bias in any fixed linear deposition in exact
  // arithmetic. A one-sided rejection AFTER the draw would destroy that
  // property. Certify both alternatives, including binary64 conversion to
  // w_block * correction. Report only the selected endpoint's diagnostics.
  const int selected=Real(draw)<negative/(positive+negative) ? 0 : 1;
  for(int end=0;end<2;++end) {
    const int drop=end ? dropMinus : dropPlus;
    const Real step=end ? -negative : positive;
    Vector stored{};
    Real maxRatio=0,objective=0,residual=0;
    Work after;
    after.reserve(n-1);
    for(int i=0;i<n;++i) {
      if(i!=drop) {
        const double correction=double(old[i].w*(1+step*direction[i]))/cell.base;
        const double w=correction*cell.base;
        if(!(correction>=correctionFloor) || !std::isfinite(w) || !(w>0) ||
           (w/cell.base)*cell.base!=w) return fail("unrepresentable charge weight");
        stored[i]=w;
        const Real change=stored[i]/old[i].w;
        maxRatio=std::max(maxRatio,std::max(change,1/change));
        if(maxRatio>ratio) return fail("stored charge ratio");
        after.push_back(old[i]);
        after.back().w=w;
      }
      const Real delta=stored[i]-old[i].w;
      objective+=delta*delta/old[i].w;
    }
    if(const auto error=CheckTuple(old,after,cell.base); !error.empty()) return fail("stored charge moments");
    for(int k=0;k<rows+heatRows;++k) {
      const auto& row=k<rows ? physical[k] : thermal[k-rows];
      Real delta=0,gross=0;
      for(int i=0;i<n;++i) {
        delta+=(stored[i]-old[i].w)*row[i];
        gross+=(stored[i]+old[i].w)*std::abs(row[i]);
      }
      if(!std::isfinite(delta) || !std::isfinite(gross) || std::abs(delta)>tolerance*gross)
        return fail("stored charge row");
      if(gross>0) residual=std::max(residual,std::abs(delta)/gross);
    }
    if(end==selected) {
      result.weights.assign(stored.begin(),stored.end());
      result.objective=objective;
      result.maxRatio=maxRatio;
      result.residual=residual;
    }
  }
  return result;
}
} // namespace ChargeMergeDetail

// Production calls pass an independent uniform draw explicitly. The default
// is a deterministic choice for inspecting a single admissible tuple.
inline WeightResult SolveChargeWeights(const Work& old,const CellView& cell,
                                       double ratio,double draw=0.5) {
  return ChargeMergeDetail::Solve<false>(old,cell,ratio,draw);
}
inline WeightResult SolveChargeDiagonalWeights(const Work& old,const CellView& cell,
                                               double ratio,double draw=0.5) {
  return ChargeMergeDetail::Solve<true>(old,cell,ratio,draw);
}
}
