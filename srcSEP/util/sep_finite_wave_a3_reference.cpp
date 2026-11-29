#include "sep_finite_wave_a3_reference.h"

#include "sep_finite_wave_a3_frozen.h"
#include "sep_finite_wave_reference.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy {

const A3ReferenceFixture& A3Fixture(int fixture) {
  if (fixture<1 || fixture>7) throw std::out_of_range("A3 reference fixture");
  return A3Frozen::Fixtures[fixture-1];
}

const A3ReferenceValues& A3Reference(int fixture) {
  if (fixture<1 || fixture>7) throw std::out_of_range("A3 reference fixture");
  return A3Frozen::Values[fixture-1];
}

bool A3OneUlpExpected(bool againstB, bool above) {
  return A3Frozen::OneUlpAdmissible[againstB][above];
}

}}}

namespace SEP { namespace Testing {
namespace {
namespace FWE=Validation::FiniteWaveEnergy;
namespace Frozen=FWE::A3Frozen;

constexpr long double Pi=3.141592653589793238462643383279502884L;
constexpr long double SpeedOfLight=299792458.0L;
constexpr long double Gamma=Frozen::Gamma;
constexpr long double Momentum=Frozen::MomentumKgMPerS;
constexpr long double Energy=Frozen::EnergyJ;
constexpr long double Speed=400000.0L;
constexpr long double Constraint=500000*Gamma*Speed*Momentum;
constexpr long double Roundoff=64*std::numeric_limits<long double>::epsilon();

long double Jacobian(long double pitch) {
  // J = Gamma^2 p' (E'+u p' zeta)/c^2 in the plasma chart.
  return Gamma*Gamma*Momentum*(Energy+Speed*Momentum*pitch)/
      (SpeedOfLight*SpeedOfLight);
}

long double InverseF(long double pitch) {
  return std::fabs(pitch)/((1-pitch)*(1+pitch));
}

long double SigmaSpan(long double lower, long double upper) {
  // Integral of |zeta|/(1-zeta^2). Use log1p of the factored difference
  // to preserve adjacent-pitch distances and the sign on either support.
  const long double q=(upper-lower)*(upper+lower)/((1-lower)*(1+lower));
  return (lower<0 ? .5L : -.5L)*std::log1p(-q);
}

struct Segment {
  long double lo, hi, a0, anchorPitch, anchorJ;
  long double scaleFactor=0;

  long double Wave(long double pitch) const {
    return std::fma(-Constraint,pitch-anchorPitch,anchorJ);
  }

  Segment(long double lower, long double upper, long double normalization,
          long double anchor, long double energy) :
      lo(lower),hi(upper),a0(normalization),anchorPitch(anchor),anchorJ(energy) {}
};

std::vector<Segment> Piecewise(const FWE::A3ReferenceFixture& fixture) {
  const long double charge=static_cast<double>(1.602176634e-19L);
  const long double permeability=static_cast<double>(1.256637062e-6L);
  std::vector<Segment> result;
  for (std::size_t index=0; index<fixture.anchorPitch.size(); ++index) {
    const long double lo=std::max(fixture.pitchEdges[index],fixture.lowerPitch);
    const long double hi=std::min(fixture.pitchEdges[index+1],fixture.upperPitch);
    if (!(lo<hi)) continue;
    const auto kBin=lo>0 ? fixture.anchorPitch.size()-1-index : index;
    const long double width=static_cast<long double>(fixture.waveNumberEdges[kBin+1])-
        fixture.waveNumberEdges[kBin];
    result.emplace_back(lo,hi,Pi*permeability*charge*charge/(1000000*width),
        fixture.anchorPitch[index],Constraint*fixture.anchorEnergyPerConstraint[index]);
  }
  if (result.empty()) throw std::runtime_error("A3 fixture has no stopped support");
  result[0].scaleFactor=result[0].a0;
  for (std::size_t i=1; i<result.size(); ++i) {
    auto& right=result[i];
    const auto& left=result[i-1];
    // Eq. 3.1 requires D P' continuous. The common pitch factor and J
    // cancel; the ratio of scale weights is the ratio of W_i A0_i at e.
    right.scaleFactor=left.scaleFactor*(right.a0*right.Wave(right.lo))/
        (left.a0*left.Wave(left.hi));
  }
  return result;
}

long double ScaleSpan(const std::vector<Segment>& pieces, long double lo, long double hi) {
  long double sum=0;
  for (const auto& piece:pieces) {
    const long double begin=std::max(lo,piece.lo),end=std::min(hi,piece.hi);
    if (begin<end) sum+=SigmaSpan(begin,end)/piece.scaleFactor;
  }
  return sum;
}

FWE::Quadrature Combine(FWE::Quadrature left, const FWE::Quadrature& right) {
  left.absoluteError+=right.absoluteError+Roundoff*(std::fabs(left.value)+std::fabs(right.value));
  left.value+=right.value;
  left.converged=left.converged && right.converged;
  return left;
}

struct ContinuumResult {
  long double upperProbability=0;
  long double endpointLimit=0;
  FWE::Quadrature gaussKronrod, tanhSinh;
};

ContinuumResult Continuum(const FWE::A3ReferenceFixture& fixture,
                          const std::vector<Segment>& pieces) {
  const long double lower=fixture.lowerPitch,upper=fixture.upperPitch,x=fixture.initialPitch;
  const long double scale=ScaleSpan(pieces,lower,upper);
  const long double fromLower=ScaleSpan(pieces,lower,x);
  ContinuumResult result;
  result.upperProbability=fixture.reflectLower || fixture.reflectUpper ? 1 : fromLower/scale;
  result.gaussKronrod.converged=result.tanhSinh.converged=true;
  for (const auto& piece:pieces) {
    const bool depletes=piece.hi==upper && piece.Wave(upper)==0;
    auto green=[&](long double y) {
      if (depletes && y>=x) {
        // With W=a(r-y), cancel the pole against the missing scale
        // integral. InverseF supplies the exact one-sided value at r,
        // which the tanh-sinh tail may sample after rounding.
        const long double average=y==upper ? InverseF(upper) :
            SigmaSpan(y,upper)/(upper-y);
        return (fixture.reflectLower ? 1 : fromLower/scale)*
            Jacobian(y)*average/(piece.a0*Constraint);
      }
      const auto left=ScaleSpan(pieces,lower,std::min(x,y));
      const auto right=ScaleSpan(pieces,std::max(x,y),upper);
      const long double g=fixture.reflectUpper ? left : fixture.reflectLower ?
          right : left*right/scale;
      return g*piece.scaleFactor*Jacobian(y)/(piece.a0*piece.Wave(y));
    };
    const long double maxJacobian=std::max(Jacobian(piece.lo),Jacobian(piece.hi));
    // Bound each tail with G <= S(r)-S(l) or with the average of 1/f
    // after cancellation at the depletion endpoint. On a part below x
    // the affine magnetic energy is bounded below by W(x)>0.
    auto integrate=[&](long double a, long double b) {
      if (!(a<b)) return;
      const long double bound=depletes && a>=x ?
          maxJacobian*std::max(InverseF(a),InverseF(b))/(piece.a0*Constraint) :
          scale*piece.scaleFactor*maxJacobian/(piece.a0*piece.Wave(b));
      result.gaussKronrod=Combine(result.gaussKronrod,
          FWE::IntegrateGaussKronrod(green,a,b));
      result.tanhSinh=Combine(result.tanhSinh,
          FWE::IntegrateTanhSinh(green,a,b,bound));
    };
    integrate(piece.lo,std::min(piece.hi,x));
    integrate(std::max(piece.lo,x),piece.hi);
    if (depletes) result.endpointLimit=green(upper);
  }
  return result;
}

long double RegularizedProbability(const std::vector<Segment>& pieces, long double eps) {
  const auto& left=pieces[0];
  const auto& right=pieces[1];
  const auto edge=left.hi;
  const long double wl=left.Wave(edge),wr=right.Wave(edge);
  // Use the C2 transition chi_R(s)=s^3(10-15s+6s^2) on s in [0,1].
  // Eq. 3.3 keeps exact per-bin partition W'_i=-a chi_i while
  // regularizing. The extra integral is only over this compact region.
  const auto signedIntegral=[&](long double s) {
    if (s==.5L) return 0.0L;
    auto function=[&](long double x) {
      const long double cr=x*x*x*(10+x*(-15+6*x)), cl=1-cr;
      const long double primitive=x*x*x*x*(2.5L+x*(-3+x));
      const long double ir=2*eps*(primitive-.078125L);
      const long double z=eps*(2*x-1);
      const long double yw=left.a0*(wl-Constraint*(z-ir))*cl+
          right.a0*(wr-Constraint*ir)*cr;
      return 2*eps*Constraint*(left.a0*cl*cl+right.a0*cr*cr)/yw;
    };
    const auto v=FWE::IntegrateGaussKronrod(function,std::min(s,.5L),std::max(s,.5L));
    if (!v.converged) throw std::runtime_error("A3 regularized forcing quadrature");
    return s>.5L ? v.value : -v.value;
  };
  auto integrand=[&](long double s) {
    const long double cr=s*s*s*(10+s*(-15+6*s)),cl=1-cr;
    const long double ir=2*eps*(s*s*s*s*(2.5L+s*(-3+s))-.078125L);
    const long double z=eps*(2*s-1);
    const long double yw=left.a0*(wl-Constraint*(z-ir))*cl+
        right.a0*(wr-Constraint*ir)*cr;
    return 2*eps*std::exp(-signedIntegral(s))*InverseF(edge+z)/yw;
  };
  // In each pure bin exp(-Phi) is proportional to W_i, leaving the
  // closed-form signed resistance normalized at the transition endpoint.
  const long double outerLeft=std::exp(-signedIntegral(0))*SigmaSpan(left.lo,edge-eps)/
      (left.a0*(wl+Constraint*eps*.84375L));
  const long double outerRight=std::exp(-signedIntegral(1))*SigmaSpan(edge+eps,right.hi)/
      (right.a0*(wr-Constraint*eps*.84375L));
  const auto innerLeft=FWE::IntegrateGaussKronrod(integrand,0,.5L);
  const auto innerRight=FWE::IntegrateGaussKronrod(integrand,.5L,1);
  if (!innerLeft.converged || !innerRight.converged)
    throw std::runtime_error("A3 regularized scale quadrature");
  const long double l=outerLeft+innerLeft.value,r=outerRight+innerRight.value;
  return l/(l+r);
}

void Gate(Result& out, const std::string& name, long double value,
          long double threshold, const char* units="1") {
  out.metrics.push_back({name,static_cast<double>(value),static_cast<double>(threshold),"<=",units});
  if (!std::isfinite(value) || value>threshold) out.status=Status::Fail;
}

void WriteCsv(Result& out, const char* name, const std::ostringstream& contents) {
  const auto directory=GetExecutionContext().artifactDirectory;
  if (directory.empty()) throw std::runtime_error("FWE10 artifact directory was not provided");
  const auto target=directory+"/"+name, temporary=target+".tmp";
  std::ofstream file(temporary);
  file << contents.str();
  file.close();
  if (file.fail() || std::rename(temporary.c_str(),target.c_str())!=0)
    throw std::runtime_error("could not publish FWE10 artifact "+target);
  out.artifacts.push_back(target);
}

long double Relative(long double x, long double y) {
  return std::fabs(x-y)/std::fabs(y);
}

Result IndependentReference() {
  Result result;
  result.status=Status::Pass;
  result.message="A3 signed scale, backward time and sharp-interface limit";
  result.configuration={"model=one-particle stopped magnetic wave bins",
      "quadrature=independent Gauss-Kronrod 7/15 and tanh-sinh",
      "pre_run_oracle=70 digit backward ODE; approved binary64 geometry",
      "time=plasma-frame seconds","wave_energy=magnetic J"};
  std::ostringstream csv;
  csv.imbue(std::locale::classic());
  csv << std::setprecision(std::numeric_limits<long double>::max_digits10)
      << "fixture,probability,backward_ode_s,gk_s,gk_error_s,tanh_sinh_s,tanh_sinh_error_s,depletion_integrand_s\n";
  long double f1Probability=0;
  for (int id=1; id<=7; ++id) {
    const auto& fixture=FWE::A3Fixture(id);
    const auto& frozen=FWE::A3Reference(id);
    const auto pieces=Piecewise(fixture);
    const auto evaluated=Continuum(fixture,pieces);
    const auto label="F"+std::to_string(id);
    const auto& gk=evaluated.gaussKronrod;
    const auto& ts=evaluated.tanhSinh;
    const long double delta=std::fabs(gk.value-ts.value);
    Gate(result,label+"_quadratures_converged",gk.converged && ts.converged ? 0 : 1,0);
    Gate(result,label+"_time_quadrature_agreement",Relative(gk.value,ts.value),1e-12L);
    Gate(result,label+"_within_gk_estimate_s",delta,gk.absoluteError,"s");
    Gate(result,label+"_within_tanh_sinh_estimate_s",delta,ts.absoluteError,"s");
    Gate(result,label+"_gk_backward_ode",Relative(gk.value,frozen.exitTimeS),1e-12L);
    Gate(result,label+"_tanh_sinh_backward_ode",Relative(ts.value,frozen.exitTimeS),1e-12L);
    Gate(result,label+"_probability_relative",Relative(evaluated.upperProbability,frozen.probability),1e-13L);
    if (id!=7) Gate(result,label+"_finite_positive_depletion_integrand",
        evaluated.endpointLimit>0 && std::isfinite(evaluated.endpointLimit) ? 0 : 1,0);
    csv << label << ',' << evaluated.upperProbability << ',' << frozen.exitTimeS << ',' <<
        gk.value << ',' << gk.absoluteError << ',' << ts.value << ',' << ts.absoluteError << ',' <<
        evaluated.endpointLimit << '\n';

    long double fluxError=0;
    for (std::size_t i=1; i<pieces.size(); ++i) {
      const auto& left=pieces[i-1];
      const auto& right=pieces[i];
      // D S' = (W A0 / J) / g at an edge. Compare equal one-sided
      // fluxes to verify the reference uses the selected interface law.
      fluxError=std::max(fluxError,Relative(left.Wave(left.hi)*left.a0/left.scaleFactor,
          right.Wave(right.lo)*right.a0/right.scaleFactor));
    }
    if (pieces.size()>1) Gate(result,label+"_flux_identity",fluxError,1e-13L);

    if (id==1 || id==6) {
      long double maxScaleError=0;
      for (const auto& p:pieces) for (int i=1; i<=33; ++i) {
        const long double point=p.lo+(p.hi-p.lo)*i/33;
        const auto integrated=FWE::IntegrateGaussKronrod(
            [&](long double y) { return InverseF(y)/p.scaleFactor; },p.lo,point);
        if (!integrated.converged) throw std::runtime_error("FWE10 signed scale quadrature");
        maxScaleError=std::max(maxScaleError,Relative(
            SigmaSpan(p.lo,point)/p.scaleFactor,integrated.value));
      }
      Gate(result,label+"_signed_scale_quadrature",maxScaleError,1e-13L);
    }
    if (id==1) {
      f1Probability=evaluated.upperProbability;
      auto continuous=fixture;
      // The lower-pitch bin is six times as wide in k. Give it six
      // times the upper bin's W(e)=a/4, so W/Delta k is continuous.
      continuous.anchorEnergyPerConstraint[0]=1.5L;
      const auto smooth=Piecewise(continuous);
      const long double p=ScaleSpan(smooth,fixture.lowerPitch,fixture.initialPitch)/
          ScaleSpan(smooth,fixture.lowerPitch,fixture.upperPitch);
      // When D has no jump, the normalized scale loses the per-bin
      // multipliers and recovers the independently reviewed A2 hit law.
      Gate(result,"continuity_limit_FWE03",Relative(p,.2927854935781265888408L),1e-14L);
      auto wrong=pieces;
      for (auto& piece:wrong) piece.scaleFactor=piece.a0;
      const long double unweighted=ScaleSpan(wrong,fixture.lowerPitch,fixture.initialPitch)/
          ScaleSpan(wrong,fixture.lowerPitch,fixture.upperPitch);
      long double previous=0;
      for (const int step:{64,256,1024}) {
        const long double regularized=RegularizedProbability(pieces,1.0L/step);
        const long double error=std::fabs(regularized-f1Probability);
        if (previous>0)
          Gate(result,"regularized_order_distance_"+std::to_string(step),
              std::fabs(1-std::log(previous/error)/std::log(4.0L)),.1L);
        if (step==1024)
          Gate(result,"regularized_finest_distinguishes_laws",
              error/std::fabs(regularized-unweighted),.01L);
        previous=error;
      }
    }
    if (id==6) Gate(result,"mirrored_probability",
        std::fabs(f1Probability+evaluated.upperProbability-1),1e-14L);
  }
  WriteCsv(result,"FWE10-reference.csv",csv);
  return result;
}

} // namespace

std::vector<Descriptor> FiniteWaveA3ReferenceDescriptors() {
  Descriptor descriptor;
  descriptor.id="FWE10";
  descriptor.name="Independent finite-wave interface references";
  descriptor.group="FWE";
  descriptor.description="Compare signed stopped scale and independent exit-time oracles, including the regularized interface limit.";
  descriptor.initialization=InitializationLevel::None;
  descriptor.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  descriptor.runtime=RuntimeClass::Routine;
  descriptor.seedPolicy="deterministic independent reference; no random draws";
  descriptor.seedCapability=SeedCapability::Deterministic;
  descriptor.repeatSupported=true;
  descriptor.stateIsolation="private reference fixtures and rank-local evidence";
  descriptor.tags={"finite-wave-energy","controlled-verification"};
  descriptor.callback=IndependentReference;
  return {descriptor};
}

}}
