#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The line search runs on one copy of each physical centre. Fields, old
// charge, the requested residual R* and row membership remain fixed from
// the first evaluation until commit. The evaluator only reads particles.
// Keeping commit outside Search makes all seven unsuccessful trials atomic.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussTrial {
using Real=long double;

// Closed enclosures with outward rounding at *each* operation. The endpoints
// also cover cancellation in H-P/4. Inputs in binary64 are exactly
// representable as long doubles. This code requires ordinary IEEE semantics.
struct Interval {
  Real lo,hi;
  Interval(Real value=0):lo(value),hi(value) {}
  Interval(Real lower,Real upper):lo(lower),hi(upper) {}
  bool valid() const {return std::isfinite(lo) && std::isfinite(hi) && lo<=hi;}
  Real mid() const {return lo/2+hi/2;}
};
inline Real Down(Real x) {return std::nextafter(x,-std::numeric_limits<Real>::infinity());}
inline Real Up(Real x) {return std::nextafter(x,std::numeric_limits<Real>::infinity());}
inline Interval operator+(Interval a,Interval b) {return {Down(a.lo+b.lo),Up(a.hi+b.hi)};}
inline Interval operator-(Interval a,Interval b) {return {Down(a.lo-b.hi),Up(a.hi-b.lo)};}
inline Interval operator*(Interval a,Interval b) {
  const Real p[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
  return {Down(*std::min_element(p,p+4)),Up(*std::max_element(p,p+4))};
}
inline Interval operator/(Interval a,Interval b) {
  if (!(b.lo>0)) throw std::domain_error("Gauss interval divisor must be positive");
  return a*Interval{Down(1/b.hi),Up(1/b.lo)};
}
inline Interval Square(Interval x) {
  Real low=(x.lo<=0 && x.hi>=0) ? 0 : std::min(std::abs(x.lo),std::abs(x.hi));
  Real high=std::max(std::abs(x.lo),std::abs(x.hi));
  return {std::max(Real(0),Down(low*low)),Up(high*high)};
}

struct Decreases {
  Interval predicted,actual,full;
  bool geometry=true,material=true;
};
// ΔF=V(e_before²-e_after²)/2, evaluated as a product to avoid subtracting
// two almost equal rounded squared norms. The full norm uses R itself,
// including inactive centres; the optimization norm uses R-R* on active rows.
inline Interval Decrease(Interval before,Interval after,Interval volume) {
  return (before-after)*(before+after)*volume*Interval(.5L);
}
enum class Verdict { Accepted,Geometry,UnresolvedPrediction,InsufficientDecrease,FullNormIncrease,MaterialBudget };
struct Attempt {
  double scale;
  Decreases work;
  Verdict verdict;
  Real ratio; // NaN if the predicted improvement is indistinguishable from zero
};
struct Result {
  std::vector<Attempt> attempts;
  bool accepted() const {return !attempts.empty() && attempts.back().verdict==Verdict::Accepted;}
};
template<class Evaluate> Result Search(double initialScale,double minRatio,int halvings,Evaluate evaluate) {
  if (!(std::isfinite(initialScale) && initialScale>0 && initialScale<=1 &&
        minRatio>0 && minRatio<=1) || halvings<0 || halvings>std::numeric_limits<double>::digits)
    throw std::domain_error("invalid Gauss trial settings");
  Result result;
  for (int j=0;j<=halvings;++j) {
    const double s=std::ldexp(initialScale,-j);
    if (!(s>0)) throw std::domain_error("underflow in Gauss trial length");
    const Decreases w=evaluate(s);
    if (!w.predicted.valid() || !w.actual.valid() || !w.full.valid())
      throw std::domain_error("nonfinite Gauss trial enclosure");
    const Real ratio=w.geometry && w.predicted.lo>0 ? w.actual.mid()/w.predicted.mid() :
        std::numeric_limits<Real>::quiet_NaN();
    Verdict v=Verdict::Accepted;
    if (!w.geometry) v=Verdict::Geometry;
    else if (!w.material) v=Verdict::MaterialBudget;
    else if (w.predicted.lo<=0) v=Verdict::UnresolvedPrediction;
    else if ((w.actual-Interval(minRatio)*w.predicted).lo<0) v=Verdict::InsufficientDecrease;
    else if (w.full.hi<0) v=Verdict::FullNormIncrease;
    result.attempts.push_back({s,w,v,ratio});
    if (v==Verdict::Accepted) break;
  }
  return result;
}
}
