#include "gc_inlet_sampler.h"
#include "quadrature.h"

#include <algorithm>
#include <limits>
#include <vector>

namespace PIC::GYROKINETIC::Inlet {
namespace {

constexpr long double InvSqrtTwoPi=0.398942280401432677939946059934381868L;
constexpr long double InvSqrtTwo=0.707106781186547524400844362104849039L;
constexpr long double TwoPi=6.28318530717958647692528676655900577L;
constexpr unsigned QuadratureDepth=22;
constexpr unsigned MaxRateEvaluations=1u<<18;
constexpr unsigned MaxGaussianTrials=128;
constexpr unsigned MaxFluxTrials=1u<<16;

long double Dot(const double* a,const double* b) {
  return static_cast<long double>(a[0])*b[0]+static_cast<long double>(a[1])*b[1]
      +static_cast<long double>(a[2])*b[2];
}

long double NormalCross(const double* normal,const double* a,const double* b) {
  long double result=0;
  for (int i=0;i<3;++i) {
    const int j=(i+1)%3,k=(i+2)%3;
    result+=normal[i]*(static_cast<long double>(a[j])*b[k]-static_cast<long double>(a[k])*b[j]);
  }
  return result;
}

Result Geometry(const Face& face,Implicit::cLocalGeometry& geo) {
  if (!Implicit::finite3(face.E)) return {Status::InvalidField,Implicit::Status::NonFiniteInput};
  const auto status=Implicit::ComputeLocalGeometry(face.B,face.gradB,geo);
  return status==Implicit::Status::Success ? Result{} : Result{Status::InvalidField,status};
}

bool DynamicsValid(const Reservoir& plasma) {
  return std::isfinite(plasma.q) && plasma.q!=0 && std::isfinite(plasma.m) && plasma.m>0 &&
      std::isfinite(plasma.dt) && plasma.dt>0 && plasma.theta>=0.5 && plasma.theta<=1.0;
}

long double TorsionPerVelocity(const Implicit::cLocalGeometry& geo,double q,double m) {
  return (static_cast<long double>(m)/q)*Dot(geo.b,geo.curl_b)/geo.absB;
}

// Positive B*parallel is guaranteed by D32 before calling this adapter.
// Compose exactly the production R1 velocity, cancelling its parallel
// midpoint acceleration so vParallel and mu remain the sampled state.
Result TransportInSupport(const Face& face,const Reservoir& plasma,double vParallel,double mu,double (&velocity)[3]) {
  Implicit::cResponse response;
  const auto status=Implicit::ComputeImplicitResponse(face.B,face.gradB,vParallel,mu,plasma.q,plasma.m,
      plasma.dt,plasma.theta,nullptr,false,response);
  if (status!=Implicit::Status::Success) return {Status::KernelFailure,status};
  double midpointParallel,midpoint[3];
  Implicit::Evaluate(response,face.E,midpointParallel,midpoint);
  for (int i=0;i<3;++i)
    velocity[i]=midpoint[i]+(vParallel-midpointParallel)*response.Bstar[i]/response.Bstar_par;
  return Implicit::finite3(velocity) ? Result{} : Result{Status::KernelFailure,Implicit::Status::NonFiniteOutput};
}

struct Distribution {
  long double mean,sigma,lambda,muDepth,zMin,zMax;
  // The inward numerator N=-(V dot n)*B*parallel. Its quadratic
  // coefficients locate changes of support and bound the rejection
  // probability. The kernel evaluates every flux integrand and draw.
  long double n0,n1,n2,nMu,bound,maxInwardNumerator;
};

long double Polynomial(const Distribution& d,long double v) {
  return std::fma(v,std::fma(v,d.n2,d.n1),d.n0);
}

Result Prepare(const Face& face,const Reservoir& plasma,const Window& window,Distribution& d) {
  if (!DynamicsValid(plasma) || !std::isfinite(plasma.density) || plasma.density<0 ||
      !Implicit::finite3(plasma.bulk) || !std::isfinite(plasma.temperatureParallel) ||
      !(plasma.temperatureParallel>0) || !std::isfinite(plasma.temperaturePerpendicular) ||
      !(plasma.temperaturePerpendicular>0) || !std::isfinite(window.vMin) ||
      !std::isfinite(window.vMax) || !(window.vMin<window.vMax) ||
      !std::isfinite(window.muMax) || !(window.muMax>0) || !Implicit::finite3(face.outward) ||
      std::abs(Dot(face.outward,face.outward)-1)>64*std::numeric_limits<double>::epsilon())
    return {Status::InvalidInput};
  Implicit::cLocalGeometry geo;
  const auto geometry=Geometry(face,geo);
  if (!geometry) return geometry;
  const long double torsion=TorsionPerVelocity(geo,plasma.q,plasma.m);
  const long double absV=std::max(std::abs(window.vMin),std::abs(window.vMax));
  if (!std::isfinite(torsion)) return {Status::NumericalFailure};
  if (std::abs(torsion)*absV>MaxTorsionDefect) return {Status::OutOfSupport};

  d.mean=Dot(plasma.bulk,geo.b);
  d.sigma=std::sqrt(static_cast<long double>(plasma.temperatureParallel)/plasma.m);
  d.lambda=static_cast<long double>(geo.absB)/plasma.temperaturePerpendicular;
  d.muDepth=d.lambda*window.muMax;
  d.zMin=(window.vMin-d.mean)/d.sigma;
  d.zMax=(window.vMax-d.mean)/d.sigma;
  d.n0=-NormalCross(face.outward,face.E,geo.b);
  d.n1=-Dot(face.outward,face.B);
  d.n2=-(static_cast<long double>(plasma.m)/plasma.q)*Dot(face.outward,geo.curl_b);
  d.nMu=NormalCross(face.outward,geo.grad_absB,geo.b)/plasma.q;
  long double maxParallel=std::max(Polynomial(d,window.vMin),Polynomial(d,window.vMax));
  if (d.n2<0) {
    const long double vertex=-d.n1/(2*d.n2);
    if (window.vMin<vertex && vertex<window.vMax) maxParallel=std::max(maxParallel,Polynomial(d,vertex));
  }
  d.maxInwardNumerator=maxParallel+std::max(0.0L,d.nMu*window.muMax);
  // D32 gives B*parallel >= (1-eps)B everywhere on the sample window.
  // A guard margin covers evaluation round-off. A larger discrepancy
  // in the real kernel is a typed failure, never a clipped probability.
  const long double magnitude=std::abs(d.n0)+std::abs(d.n1)*absV+std::abs(d.n2)*absV*absV+
      std::abs(d.nMu)*window.muMax;
  d.bound=(std::max(0.0L,d.maxInwardNumerator)+256*std::numeric_limits<double>::epsilon()*magnitude)/
      ((1.0L-MaxTorsionDefect)*geo.absB);
  if (!std::isfinite(d.zMin) || !std::isfinite(d.zMax) || !(d.zMin<d.zMax) ||
      !std::isfinite(d.lambda) || !(d.lambda>0) || !std::isfinite(d.muDepth) ||
      !(d.muDepth>0) || !std::isfinite(d.bound))
    return {Status::NumericalFailure};
  return {};
}

double VelocityAt(const Distribution& d,const Window& window,long double z) {
  // Rounding the physical sample to a binary64 boundary preserves the
  // declared inclusive window. Compute the affine form in extended precision.
  const long double v=std::fma(d.sigma,z,d.mean);
  return static_cast<double>(std::clamp(v,static_cast<long double>(window.vMin),
      static_cast<long double>(window.vMax)));
}

long double IntegratedInward(long double a,long double b,long double depth) {
  // As a function of u=mu/muMax, the inward speed a+(b-a)u is affine.
  // Clip its single zero, then integrate its two endpoint hat functions
  // against depth*exp(-depth*u). This retains the omitted window mass.
  if (a<=0 && b<=0) return 0;
  long double shift=0,span=1,first=a,last=b;
  if (a<0) {
    span=b/(b-a);
    shift=1-span;
    first=0;
  }
  if (b<0) {
    span=a/(a-b);
    last=0;
  }
  if (!(span>0)) return 0;
  const long double z=depth*span;
  const long double mass=-std::expm1(-z);
  // right = integral_0^z (s/z) exp(-s) ds. Direct subtraction loses
  // relative precision when z is small.
  const long double right=z<1e-3L
      ? z*(0.5L+z*(-1.0L/3+z*(0.125L+z*(-1.0L/30+z*(1.0L/144-z/840)))))
      : mass/z-std::exp(-z);
  return std::exp(-depth*shift)*(first*(mass-right)+last*right);
}

void AddRoots(const Distribution& d,long double constant,long double a,long double b,std::vector<long double>& cuts) {
  const auto add=[&](long double v) {
    const long double z=(v-d.mean)/d.sigma;
    if (a<z && z<b) cuts.push_back(z);
  };
  if (d.n2==0) {
    if (d.n1!=0) add(-constant/d.n1);
    return;
  }
  const long double scale=std::max({std::abs(d.n1),std::abs(d.n2),std::abs(constant)});
  const long double p=d.n2/scale,q=d.n1/scale,r=constant/scale;
  const long double discriminant=std::fma(q,q,-4*p*r);
  if (discriminant<0) return;
  const long double u=-0.5L*(q+std::copysign(std::sqrt(discriminant),q));
  if (u==0) add(-q/(2*p));
  else {
    add(u/p);
    add(r/u);
  }
}

template <typename F,std::size_t N>
long double Gauss(F& f,long double a,long double b,const double (&x)[N],const double (&w)[N]) {
  const long double mid=0.5L*(a+b),half=0.5L*(b-a);
  long double sum=0;
  for (std::size_t i=0;i<N;++i) sum+=w[i]*(f(mid-half*x[i])+f(mid+half*x[i]));
  return half*sum;
}

template <typename F>
bool Integrate(F& f,long double a,long double b,long double absolute,long double relative,
    unsigned depth,long double& sum,long double& error) {
  using namespace Quadrature::Gauss::Cube;
  const long double coarse=Gauss(f,a,b,x8,w8);
  const long double fine=Gauss(f,a,b,x16,w16);
  const long double estimate=std::abs(fine-coarse);
  if (estimate<=absolute+relative*std::abs(fine)) {
    sum+=fine;
    error+=estimate;
    return true;
  }
  if (depth==QuadratureDepth) return false;
  const long double mid=0.5L*(a+b);
  return Integrate(f,a,mid,0.5L*absolute,relative,depth+1,sum,error) &&
      Integrate(f,mid,b,0.5L*absolute,relative,depth+1,sum,error);
}

struct Random {
  Uniform uniform;
  void* context;
  bool valid=true;
  long double Next() {
    const double value=uniform(context);
    valid=valid && std::isfinite(value) && value>=0 && value<1;
    return valid ? value : 0.0;
  }
};

bool Gaussian(Random& rng,long double low,long double high,long double& sample) {
  for (unsigned trial=0;trial<MaxGaussianTrials && rng.valid;++trial) {
    if (low>=0 || high<=0) {
      // Shifted exponential envelope in a one-sided tail. Restrict its
      // analytic inverse to the window before applying rejection.
      const long double sign=low>=0 ? 1 : -1;
      const long double l=sign>0 ? low : -high,h=sign>0 ? high : -low;
      const long double rate=0.5L*l+std::hypot(0.5L*l,1.0L);
      const long double mass=-std::expm1(-rate*(h-l));
      const long double z=l-std::log1p(-rng.Next()*mass)/rate;
      const long double best=std::clamp(rate,l,h);
      const long double detect=0.5L*(z-best)*((z-rate)+(best-rate));
      if (rng.Next()<std::exp(-detect)) {
        sample=sign*z;
        return rng.valid;
      }
    }
    else if (high-low<2) {
      const long double z=low+(high-low)*rng.Next();
      if (rng.Next()<std::exp(-0.5L*z*z)) {
        sample=z;
        return rng.valid;
      }
    }
    else {
      const long double radial=std::sqrt(-2*std::log1p(-rng.Next()));
      const long double z=radial*std::cos(TwoPi*rng.Next());
      if (low<=z && z<=high) {
        sample=z;
        return rng.valid;
      }
    }
  }
  return false;
}

}

const char* StatusName(Status status) {
  switch (status) {
    case Status::Success: return "Success";
    case Status::InvalidInput: return "InvalidInput";
    case Status::InvalidField: return "InvalidField";
    case Status::OutOfSupport: return "OutOfSupport";
    case Status::KernelFailure: return "KernelFailure";
    case Status::NumericalFailure: return "NumericalFailure";
    case Status::NoInflux: return "NoInflux";
    case Status::RateUnresolved: return "RateUnresolved";
    case Status::InvalidRandom: return "InvalidRandom";
    case Status::BoundViolation: return "BoundViolation";
    case Status::SamplingExhausted: return "SamplingExhausted";
  }
  return "Unknown";
}

Result CheckTorsion(const Face& face,double q,double m,double vParallel,double& signedEpsilon) {
  if (q==0 || !std::isfinite(q) || !(m>0) || !std::isfinite(m) || !std::isfinite(vParallel))
    return {Status::InvalidInput};
  Implicit::cLocalGeometry geo;
  const auto status=Geometry(face,geo);
  if (!status) return status;
  const long double defect=TorsionPerVelocity(geo,q,m)*vParallel;
  signedEpsilon=static_cast<double>(defect);
  if (!std::isfinite(signedEpsilon)) return {Status::NumericalFailure};
  return std::abs(defect)<=MaxTorsionDefect ? Result{} : Result{Status::OutOfSupport};
}

Result Transport(const Face& face,const Reservoir& plasma,double vParallel,double mu,double (&velocity)[3]) {
  if (!DynamicsValid(plasma) || !std::isfinite(mu) || mu<0) return {Status::InvalidInput};
  double torsion;
  const auto support=CheckTorsion(face,plasma.q,plasma.m,vParallel,torsion);
  return support ? TransportInSupport(face,plasma,vParallel,mu,velocity) : support;
}

Result Rate(const Face& face,const Reservoir& plasma,const Window& window,
    double absoluteTolerance,double relativeTolerance,double& flux,double& estimatedError) {
  flux=estimatedError=0;
  if (!(absoluteTolerance>0) || !std::isfinite(absoluteTolerance) ||
      !(relativeTolerance>=0) || !std::isfinite(relativeTolerance))
    return {Status::InvalidInput};
  Distribution d;
  const auto prepared=Prepare(face,plasma,window,d);
  if (!prepared) return prepared;
  if (plasma.density==0 || d.maxInwardNumerator<=0) return {};

  // Integrate in thermal-speed coordinates. The complementary Gaussian
  // probability times the speed envelope bounds any omitted extreme tail.
  long double zCut=8,tail=0;
  while (d.zMin<-zCut || zCut<d.zMax) {
    tail=plasma.density*d.bound*std::erfc(zCut*InvSqrtTwo);
    if (tail<=0.25L*absoluteTolerance) break;
    zCut*=2;
    tail=0;
  }
  const long double a=std::max(d.zMin,-zCut),b=std::min(d.zMax,zCut);
  if (!(a<b)) {
    estimatedError=static_cast<double>(tail);
    return {};
  }
  std::vector<long double> cuts{a,b};
  for (long double cut : {0,1,2,4,8,16,32,64,128,256}) {
    if (a<cut && cut<b) cuts.push_back(cut);
    if (cut>0 && a<-cut && -cut<b) cuts.push_back(-cut);
  }
  AddRoots(d,d.n0,a,b,cuts);
  AddRoots(d,d.n0+d.nMu*window.muMax,a,b,cuts);
  std::sort(cuts.begin(),cuts.end());
  cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
  const long double budget=(absoluteTolerance-tail)/(cuts.size()-1);
  Result failure;
  unsigned evaluations=0;
  auto integrand=[&](long double z) -> long double {
    if (!failure) return 0;
    if (++evaluations>MaxRateEvaluations) {
      failure={Status::RateUnresolved};
      return 0;
    }
    const double v=VelocityAt(d,window,z);
    double v0[3],v1[3];
    failure=TransportInSupport(face,plasma,v,0,v0);
    if (!failure) return 0;
    failure=TransportInSupport(face,plasma,v,window.muMax,v1);
    if (!failure) return 0;
    return plasma.density*InvSqrtTwoPi*std::exp(-0.5L*z*z)*
        IntegratedInward(-Dot(face.outward,v0),-Dot(face.outward,v1),d.muDepth);
  };
  long double sum=0,error=tail;
  for (std::size_t i=1;i<cuts.size();++i) {
    const bool converged=Integrate(integrand,cuts[i-1],cuts[i],budget,relativeTolerance,0,sum,error);
    if (!failure) return failure;
    if (!converged) return {Status::RateUnresolved};
  }
  flux=static_cast<double>(sum);
  estimatedError=static_cast<double>(error);
  if (!std::isfinite(flux) || !std::isfinite(estimatedError) || flux<0)
    return {Status::NumericalFailure};
  return {};
}

Result Sample(const Face& face,const Reservoir& plasma,const Window& window,
    Uniform uniform,void* context,SampledMarker& marker) {
  if (!uniform) return {Status::InvalidInput};
  Distribution d;
  const auto prepared=Prepare(face,plasma,window,d);
  if (!prepared) return prepared;
  if (plasma.density==0 || d.maxInwardNumerator<=0) return {Status::NoInflux};
  const long double muMass=-std::expm1(-d.muDepth);
  Random rng{uniform,context};
  for (unsigned trial=0;trial<MaxFluxTrials;++trial) {
    long double z=0;
    if (!Gaussian(rng,d.zMin,d.zMax,z))
      return {rng.valid ? Status::SamplingExhausted : Status::InvalidRandom};
    SampledMarker candidate;
    candidate.vParallel=VelocityAt(d,window,z);
    const long double mu=-std::log1p(-rng.Next()*muMass)/d.lambda;
    if (!rng.valid) return {Status::InvalidRandom};
    candidate.mu=static_cast<double>(std::min(mu,static_cast<long double>(window.muMax)));
    const auto transport=TransportInSupport(face,plasma,candidate.vParallel,candidate.mu,candidate.velocity);
    if (!transport) return transport;
    const long double inward=-Dot(face.outward,candidate.velocity);
    if (inward>d.bound) return {Status::BoundViolation};
    const bool accept=rng.Next()*d.bound<inward;
    if (!rng.valid) return {Status::InvalidRandom};
    if (accept) {
      marker=candidate;
      return {};
    }
  }
  return {Status::SamplingExhausted};
}

}
