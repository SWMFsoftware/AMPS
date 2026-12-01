#ifndef AMPS_ECSIM_GC_INLET_GEOMETRY_H
#define AMPS_ECSIM_GC_INLET_GEOMETRY_H

#include <cmath>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::Geometry {

enum class Result { Inside, Exit, NonFinite };

// Sign of X_f + age*velocity - wall when the rounded endpoint lies on
// the wall. Compare the rounded heads of the exact product and exact
// gap first. They preserve order unless they coincide. In that case
// recover the gap's error by TwoDiff and the product's by FMA.
inline int WallSide(double x,double age,double velocity,double wall) {
  const double product=age*velocity;
  const double gap=wall-x;
  if (product<gap) return -1;
  if (product>gap) return 1;
  if (!std::isfinite(gap)) {
    const long double residual=std::fma(static_cast<long double>(age),velocity,
        static_cast<long double>(x)-wall);
    return (residual>0)-(residual<0);
  }
  const double part=wall-gap;
  const double gapTail=(wall-(gap+part))+(part-x);
  const long double productTail=std::fma(static_cast<long double>(age),velocity,-static_cast<long double>(product));
  return (productTail>gapTail)-(productTail<gapTail);
}

inline Result Advance(const double* start,const double* velocity,double age,
    const double* lo,const double* hi,double* end) {
  bool exits=false;
  for (int d=0;d<3;++d) {
    end[d]=std::fma(age,velocity[d],start[d]);
    if (!std::isfinite(end[d])) return Result::NonFinite;
    if (end[d]<lo[d] || end[d]>hi[d]) exits=true;
    else if (end[d]==lo[d]) {
      const int side=WallSide(start[d],age,velocity[d],lo[d]);
      // Lower equality belongs to the half-open owner if the segment
      // stays on it or enters. An actual outward wall hit is a loss.
      if (side<0 || (side==0 && velocity[d]<0)) exits=true;
    }
    else if (end[d]==hi[d]) {
      // An upper tangent has no in-domain point on this axis. A true
      // outward tie exits. A provably interior value rounded onto the
      // unowned wall is less than half a local spacing away: encode it
      // with the adjacent representable interior coordinate.
      if (WallSide(start[d],age,velocity[d],hi[d])>=0) exits=true;
      else end[d]=std::nextafter(hi[d],lo[d]);
    }
  }
  return exits ? Result::Exit : Result::Inside;
}

inline bool Contains(const double* x,const double* lo,const double* hi) {
  for (int d=0;d<3;++d) if (!(lo[d]<=x[d] && x[d]<hi[d])) return false;
  return true;
}

// The usual mesh map forms (x-x_min)/h_index, then floors it. The
// width used to build h_index also has a rounded subtraction. At a
// physical wall these three operations can move an otherwise interior
// coordinate across the final integer. Allow only that one index to
// be repaired within gamma_3 times the physical span. The recovered
// leaf must still contain the original half-open endpoint.
inline bool WithinIndexRoundoff(double x,double wall,double opposite) {
  constexpr long double u=0.5L*std::numeric_limits<double>::epsilon();
  constexpr long double gamma3=3*u/(1-3*u);
  return std::abs(static_cast<long double>(x)-wall)<=gamma3*std::abs(static_cast<long double>(wall)-opposite);
}

}
#endif
