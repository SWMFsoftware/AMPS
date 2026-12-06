#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussAdmission {
// Apply this policy separately to the full active domain and every claimed
// physical stratum. Inputs are volume norms of the density request b and
// the incompatible remainder b-Q' d (charge density times sqrt(volume)).
// A maximum allowed relative fraction is insufficient in a strong wake:
// the independent absolute budget can be tighter even when that fraction is
// small. Its value must come from correction-off calibration and the
// application's allocation, never from the observed correction-on residual.
struct Limits {
  double relative=0.05;
  double absolute=std::numeric_limits<double>::quiet_NaN();
};
enum class Decision { Admit, NoRequest, Refuse, Unresolved, Invalid };
inline Decision Review(double request,double unsupported,double requestError,double unsupportedError,const Limits& limits) {
  for (double x:{request,unsupported,requestError,unsupportedError,limits.relative,limits.absolute})
    if (!std::isfinite(x) || x<0.) return Decision::Invalid;
  if (limits.relative>.05) return Decision::Invalid;
  if (request==0. && requestError==0. && unsupported==0. && unsupportedError==0.) return Decision::NoRequest;
  // Round interval endpoints outwards even when extended precision has the
  // same width as double. Grossly incompatible cases are refused; overlap
  // between a bound and a threshold is unresolved and cannot admit a move.
  using Real=long double;
  const Real inf=std::numeric_limits<Real>::infinity();
  // The sum of a norm and an exactly zero error is already exact. Preserve
  // this case so an unsupported norm exactly equal to an absolute ceiling
  // is accepted. Widen derived endpoints for nonzero uncertainties.
  auto upper=[&](Real v,Real err){return err==0 ? v : std::nextafter(v+err,inf);};
  auto lower=[&](Real v,Real err){return err==0 ? v : std::max(Real(0),std::nextafter(v-err,-inf));};
  auto productBound=[&](Real a, Real b, bool upperEndpoint){
    const Real product=a*b, error=std::fma(a,b,-product);
    if ((upperEndpoint && error>0) || (!upperEndpoint && error<0))
      return std::nextafter(product,upperEndpoint ? inf : -inf);
    return product;
  };
  const Real requestLo=lower(request,requestError),requestHi=upper(request,requestError);
  const Real remainderLo=lower(unsupported,unsupportedError),remainderHi=upper(unsupported,unsupportedError);
  const Real allowedLo=std::min(Real(limits.absolute),productBound(limits.relative,requestLo,false));
  const Real allowedHi=std::min(Real(limits.absolute),productBound(limits.relative,requestHi,true));
  if (remainderLo>allowedHi) return Decision::Refuse;
  if (requestLo>0 && ((unsupported==0. && unsupportedError==0.) || remainderHi<=allowedLo)) return Decision::Admit;
  return Decision::Unresolved;
}

// One record per scheduled physical event, including empty active sets.
// A resolved full-domain request with no movable particle still belongs in
// the denominator. A committed trial counts only when the measured decrease
// exceeds the independently propagated deposit uncertainty. Independently
// collect this record for each application-critical spatial stratum.
struct Pilot {
  size_t scheduled=0,requested=0,accepted=0;
  bool invalid=false;
  void Record(bool resolvedPhysicalRequest,bool resolvableCommit) {
    ++scheduled;
    requested+=resolvedPhysicalRequest;
    accepted+=resolvableCommit;
    invalid|=resolvableCommit && !resolvedPhysicalRequest;
  }
  bool Qualified() const {
    return !invalid && scheduled==128 && requested>=32 && accepted>=(requested+1)/2;
  }
};
}
