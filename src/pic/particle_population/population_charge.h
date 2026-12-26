#pragma once

// Charge budget for read-only, fixed-mesh population replay. No MPI, no
// solver state, no global field gather. Inputs are local recorded tuples,
// local laboratory moments and the actual corner-to-master traces. A caller
// assembling several ranks must SUM all contributions to a shared master
// before asking for a prefix maximum. Taking maxima on rank-local partial
// sums would miss coherent changes or falsely count canceling increments.
//
// This is a weak continuity diagnostic for constrained trilinear test
// functions. It does not replace the centre charge deposit or impose a
// discrete mixed-mesh Gauss law on either field solver.
#include "population_types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace PIC::ParticlePopulation::Charge {

using Real=long double;

inline void Require(bool condition,const char* why) {
  if(!condition) throw std::invalid_argument(why);
}

// Independently enclose the arithmetic on the STORED inputs. The middle
// estimate uses the ordinary rounding mode. The two outer endpoints move
// one representable number outward after each elementary operation. This
// is at least as conservative as directed rounding. Exact structural zeros
// (e.g. a region untouched by population control) and unit multipliers are
// preserved, avoiding a spurious floor in cells with no exposure. Compile
// without unsafe reassociation, fast-math, contraction or flush-to-zero.
// The derived intervals do not cover errors already present in the stored
// laboratory current or trajectory. Those need independent solver tests.
struct Bound {
  Real x=0,lo=0,hi=0;
  Bound()=default;
  explicit Bound(Real value): x(value),lo(value),hi(value) {
    Require(std::isfinite(x),"nonfinite charge input");
  }
  Bound(Real value,Real lower,Real upper): x(value),lo(lower),hi(upper) {
    Require(std::isfinite(lo) && std::isfinite(hi) && lo<=x && x<=hi,
            "unresolved charge interval");
  }
  static Real Down(Real x) {return std::nextafter(x,-std::numeric_limits<Real>::infinity());}
  static Real Up(Real x) {return std::nextafter(x,std::numeric_limits<Real>::infinity());}
  bool zero() const {return lo==0 && hi==0;}
  Real error() const {
    if(lo==hi) return 0;
    return Up(std::max(x-lo,hi-x));
  }
  Bound operator-() const {return Bound(-x,-hi,-lo);}
  Bound& operator+=(const Bound& b) {
    if(b.zero()) return *this;
    if(zero()) return *this=b;
    return *this=Bound(x+b.x,Down(lo+b.lo),Up(hi+b.hi));
  }
  friend Bound operator+(Bound a,const Bound& b) {return a+=b;}
  friend Bound operator-(Bound a,const Bound& b) {return a+=-b;}
  friend Bound operator*(const Bound& a,const Bound& b) {
    if(a.zero() || b.zero()) return Bound();
    if(a.lo==1 && a.hi==1) return b;
    if(b.lo==1 && b.hi==1) return a;
    const Real products[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
    auto ends=std::minmax_element(products,products+4);
    return Bound(a.x*b.x,Down(*ends.first),Up(*ends.second));
  }
  // Only a strictly positive, exact stored leaf width or integer is
  // accepted. Negative widths and zero denominators are record errors.
  Bound divided(Real width) const {
    Require(width>0 && std::isfinite(width),"invalid charge scale");
    if(width==1 || zero()) return *this;
    return Bound(x/width,Down(lo/width),Up(hi/width));
  }
  Bound magnitude() const {
    return Bound(std::abs(x),std::max({Real(0),lo,-hi}),std::max(hi,-lo));
  }
};

// Component order is explicit in the lunar adapter. The two species are
// kept separate throughout assembly. Build their signed total only on the
// assembled master and *before* any absolute value or maximum.
using Pair=std::array<Bound,2>;
using Field=std::vector<Pair>;
using Corners=std::array<Bound,8>;
using Current=std::array<std::array<Real,3>,8>;
using Trace=std::array<std::vector<std::pair<std::size_t,double>>,8>;
struct Leaf {
  Vec low{};
  double width=0;
  Trace trace;
  // Hanging corners contribute through their coarse trace parents. The
  // returned support includes those parents once, also when many local
  // corners couple to the same independent master.
  std::vector<std::size_t> Support(std::size_t size) const {
    Require(width>0 && std::isfinite(width),"invalid leaf width");
    std::vector<std::size_t> keys;
    for(const auto& row:trace) {
      Real sum=0;
      const auto begin=keys.size();
      for(const auto& [master,weight]:row) {
        Require(master<size && weight>0 && std::isfinite(weight),"invalid trace");
        Require(std::find(keys.begin()+begin,keys.end(),master)==keys.end(),"duplicate trace");
        keys.push_back(master);
        sum+=weight;
      }
      // Both regular corners and the fixed 2:1 dyadic traces of this
      // experiment reproduce a constant exactly, including on walls.
      Require(sum==1,"missing or incomplete trace");
    }
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    return keys;
  }
  // Accumulate Q_i = sum_p q_s W_p S_i(x_p). A boundary event has a
  // signed impulse q_s W times +1 for injection and -1 for exit or hit.
  // Corner bits 0,1,2 select the high side of x,y,z. Coordinates at the
  // upper physical face are allowed for events even on half-open lists.
  void Deposit(Corners& q,const Vec& position,const Bound& charge) const {
    std::array<std::array<Bound,2>,3> h;
    for(int d=0;d<3;++d) {
      Require(position[d]>=low[d] && position[d]<=low[d]+width,"outside charge leaf");
      h[d][1]=(Bound(position[d])-Bound(low[d])).divided(width);
      h[d][0]=Bound(1)-h[d][1];
    }
    for(unsigned z=0;z<2;++z) for(unsigned y=0;y<2;++y) {
      const auto yz=charge*h[1][y]*h[2][z];
      for(unsigned x=0;x<2;++x) q[x+2*y+4*z]+=yz*h[0][x];
    }
  }
  // The corner record is L_{c,d}=sum_p q_s w_p S_c(x_p) v^{lab}_{p,d,mid}
  // in solver units. Include the drift omitted in a relative source.
  // Do NOT deposit a second time on top of this already weighted moment.
  //
  // For corners i,j differing in bit d (low i, high j),
  //   d_d S_j = (S_i + S_j)/h = -d_d S_i .
  // Testing the laboratory deposit against the leaf shape gradients
  // therefore needs only L_i+L_j. This identity is exact at every particle,
  // without reconstructing a density by dividing by arbitrary dual volumes.
  // Perform this operation locally before P^T scatter. Substituting a
  // gradient of an assembled global current loses the incident-leaf trace.
  // Normalized c=1 means dt_solver * v_solver / h_solver is dimensionless.
  // Multiplying by chargeUnit (C per solver q*w) leaves integrated C.
  Corners WeakTransport(const Current& j,const Bound& dtChargeUnit) const {
    Corners out{};
    const auto scale=dtChargeUnit.divided(width);
    for(unsigned d=0;d<3;++d) for(unsigned lowCorner=0;lowCorner<8;++lowCorner) {
      const unsigned high=lowCorner|(1u<<d);
      if(lowCorner==high) continue;
      const Bound pair=scale*(Bound(j[lowCorner][d])+Bound(j[high][d]));
      out[lowCorner]+=-pair;
      out[high]+=pair;
    }
    return out;
  }
  void Scatter(Field& assembled,unsigned s,const Corners& q) const {
    Require(s<2,"unmapped species");
    for(unsigned c=0;c<8;++c) if(!q[c].zero()) {
      for(const auto& [master,factor]:trace[c]) assembled.at(master)[s]+=q[c]*Bound(factor);
    }
  }
};

// Baseline charge uses physical transport only. In particular the denominator
// must not include charge jumps from either reset or evolving trial edits.
inline Field Defect(const Field& previous,const Field& next,const Field& lab,const Field& flux) {
  const auto count=previous.size();
  Require(count && next.size()==count && lab.size()==count && flux.size()==count,
          "missing or inconsistent continuity inputs");
  Field result(count);
  for(std::size_t i=0;i<count;++i) for(unsigned s=0;s<2;++s)
    result[i][s]=next[i][s]-previous[i][s]-lab[i][s]-flux[i][s];
  return result;
}

struct Excursion {
  Bound peak{};
  std::size_t master=0;
  std::uint64_t push=0;
  // Compute an interval for the maximum itself. An almost-tied competitor
  // may set the upper endpoint even when the central estimate loses.
  void Include(const Excursion& b) {
    if(!push || b.peak.x>peak.x || (b.peak.x==peak.x &&
       (b.push<push || (b.push==push && b.master<master)))) {
      master=b.master;
      push=b.push;
    }
    peak=Bound(std::max(peak.x,b.peak.x),std::max(peak.lo,b.peak.lo),std::max(peak.hi,b.peak.hi));
  }
};
struct Prefix {
  Bound signedSum{},absoluteSum{};
  Excursion largest{};
  void Advance(Bound increment,std::size_t master,std::uint64_t push) {
    signedSum+=increment;
    absoluteSum+=increment.magnitude();
    largest.Include({signedSum.magnitude(),master,push});
  }
};

// One prefix object per release window and per forecast. Absolute sums
// are per master, not sums across neighboring cells (which overlap).
// A late cancellation cannot reduce the historical peak. Electrons and
// ions can cancel, so max |e+p| is *not* max |e| + max |p|.
class History {
  std::uint64_t next;
  std::vector<std::array<Prefix,3>> records;
public:
  History(std::size_t size,std::uint64_t first):next(first),records(size) {
    Require(size && first,"empty charge history");
  }
  void Advance(std::uint64_t k,const Field& increments) {
    Require(k==next && increments.size()==records.size(),"charge history discontinuity");
    for(std::size_t i=0;i<records.size();++i) {
      const auto& pair=increments[i];
      for(int s=0;s<3;++s) records[i][s].Advance(s<2?pair[s]:pair[0]+pair[1],i,k);
    }
    ++next;
  }
  const Prefix& At(std::size_t master,unsigned s) const {return records.at(master).at(s);}
  Excursion Maximum(const std::vector<std::size_t>& support,unsigned s) const {
    Require(!support.empty(),"empty master support");
    Excursion result{};
    for(auto key:support) result.Include(At(key,s).largest);
    Require(result.push!=0,"missing charge history");
    return result;
  }
};

enum class Outcome { Within,Excess,Unresolved };
// The 1/10 allocation is a provisional diagnostic ceiling, never a release
// approval. Bound both the frozen denominator and the population numerator.
// A one-sided lower ratio exceeding the ceiling proves excess. Intersecting
// the decision boundary without resolving the sign requires greater
// precision, except for an exact structural no-op.
struct Comparison {
  Real u=0;
  Real required=0;
  Outcome outcome=Outcome::Unresolved;
};
inline Comparison Forecast(const Bound& p,const Bound& d) {
  Require(p.lo>=0 && d.lo>=0,"negative charge maximum");
  const auto budget=d.divided(10);
  Comparison result;
  result.u=Bound::Up(p.error()+budget.error());
  if(p.zero() && d.zero()) result.u=0;
  result.required=d.x>0 ? std::max(Real(0),p.x-result.u)/d.x :
                    (p.x>result.u ? std::numeric_limits<Real>::infinity() : 0);
  if(p.zero() || p.hi<=budget.lo) result.outcome=Outcome::Within;
  else if(p.x>Bound::Up(budget.x+result.u)) result.outcome=Outcome::Excess;
  return result;
}
} // namespace PIC::ParticlePopulation::Charge
