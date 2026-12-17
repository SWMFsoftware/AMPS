#include "sep_reduced_source.h"
// The generated AMPS tree's generic native recipe includes the repository
// root. Standalone adapter builds include the coronal library directly.
#if __has_include(<src/models/sep_coronal_cme/include/sep_coronal_cme/constants.h>)
#include <src/models/sep_coronal_cme/include/sep_coronal_cme/constants.h>
#else
#include <sep_coronal_cme/constants.h>
#endif
#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace ReducedParticles {
namespace {
using ReducedShock::Position;
double Dot(const Position& a,const Position& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Position Minus(const Position& a,const Position& b) {return {{a[0]-b[0],a[1]-b[1],a[2]-b[2]}};}
bool Finite(const Position& x){return std::isfinite(x[0])&&std::isfinite(x[1])&&std::isfinite(x[2]);}
// Compute the rate with the caller's declared number fraction. Preserve the
// numerical order of the historical net source while making the unfractioned
// upstream supply available to the matched accelerator.
Core::Result<double> FractionalProtonRate(const ReducedShock::FrontSample& front,
    double flux,double fraction) {
  using R=Core::Result<double>;
  if(!std::isfinite(flux)||flux<=0||!std::isfinite(fraction)||fraction<0||fraction>1)
    return R::Failure(Core::StatusCode::InvalidConfiguration,"net source requires positive tube magnetic flux [T m^2] and fraction in [0,1]");
  if(!front.acceptedShock)return R::Success(0);
  const auto& up=front.upstream;
  if(!front.upstreamValid||!Finite(up.magneticFieldT)||!Finite(front.outwardNormal)||
      !std::isfinite(up.protonNumberDensityM3)||up.protonNumberDensityM3<=0||
      !std::isfinite(front.inflowMPerS)||front.inflowMPerS<=0)
    return R::Failure(Core::StatusCode::InvalidState,"accepted source front lacks physical upstream proton state");
  const double b=std::sqrt(Dot(up.magneticFieldT,up.magneticFieldT));
  const double bn=std::abs(Dot(up.magneticFieldT,front.outwardNormal));
  const double normalNorm=std::sqrt(Dot(front.outwardNormal,front.outwardNormal));
  if(!std::isfinite(b)||std::abs(normalNorm-1)>64*std::numeric_limits<double>::epsilon())
    return R::Failure(Core::StatusCode::InvalidState,"source magnetic magnitude/unit normal is not finite normalized SI geometry");
  if(front.epochS!=up.epochS||front.generation!=up.generation||front.eventIdentity!=up.eventIdentity)
    return R::Failure(Core::StatusCode::DataIntegrityFailure,"source front and proton state belong to different core realizations");
  if(!(b>0)||!(bn>0))return R::Failure(Core::StatusCode::UnsupportedCapability,
      "tangent/zero-field tube has no finite shock source patch; no obliquity floor is permitted");
  // The tube's conserved flux [Wb] divided by |B dot n| [T] gives the
  // intercepted area on the shock [m^2]. Use upstream proton number
  // density and the shock-frame normal inflow so the product has units
  // protons/s. Any efficiency is applied exactly once by choosing fraction.
  const double rate=fraction*up.protonNumberDensityM3*front.inflowMPerS*flux/bn;
  if(!std::isfinite(rate))return R::Failure(Core::StatusCode::InvalidState,"net proton source rate is not representable");
  return R::Success(rate);
}
}
Core::Result<double> SweptProtonRate(const ReducedShock::FrontSample& front,double flux) {
  if (!front.acceptedShock)
    return Core::Result<double>::Failure(Core::StatusCode::InvalidState,
        "swept proton rate requires an admitted fast shock");
  return FractionalProtonRate(front,flux,1.0);
}
Core::Result<MonoenergeticSeedWindow> EvaluateMonoenergeticSeedWindow(
    const ReducedShock::FrontSample& front,double begin,double end,double flux,
    double fraction,double kineticEnergy,double minimumCosine) {
  using R=Core::Result<MonoenergeticSeedWindow>;
  const double duration=end-begin;
  if(!std::isfinite(begin)||!std::isfinite(end)||!std::isfinite(duration)||duration<=0||
      !(fraction>=0&&fraction<=1)||!(std::isfinite(kineticEnergy)&&kineticEnergy>0)||
      !(minimumCosine>0&&minimumCosine<=1))
    return R::Failure(Core::StatusCode::InvalidConfiguration,
        "seed window requires a positive duration, fraction in [0,1], kinetic energy [J] and a declared transverse cosine limit in (0,1]");
  if(front.epochS!=begin+duration/2)
    return R::Failure(Core::StatusCode::InvalidState,
        "seed state epoch differs from source quadrature midpoint [s]");
  const auto rate=SweptProtonRate(front,flux);
  if(!rate.ok())return R::Failure(rate.status.code,rate.status.message);
  const auto& magneticField=front.upstream.magneticFieldT;
  const double normalField=std::abs(Dot(magneticField,front.outwardNormal));
  const double cosine=normalField/std::sqrt(Dot(magneticField,magneticField));
  if(front.supportEdge||!(cosine>=minimumCosine))
    return R::Failure(Core::StatusCode::UnsupportedCapability,
        "matched source needs a finite overlap calculation at grazing incidence or a front support edge");
  const double massDensity=front.upstream.massDensityKgM3;
  if(!(std::isfinite(massDensity)&&massDensity>0))
    return R::Failure(Core::StatusCode::InvalidState,
        "matched source needs positive upstream bulk mass density [kg/m^3]");

  // The shock-normal projected area is Φ/|B.n|. The incident energy uses
  // the provider's full mass density in the shock frame. Only the physical
  // seed count uses the swept proton density.
  MonoenergeticSeedWindow result;
  result.beginS=begin;
  result.endS=end;
  result.areaM2=flux/normalField;
  result.sweptProtons=rate.value*duration;
  result.seedProtons=fraction*result.sweptProtons;
  result.expectedSeedEnergyJ=kineticEnergy*result.seedProtons;
  const double u=front.inflowMPerS;
  result.incidentEnergyJ=0.5*massDensity*u*u*u*result.areaM2*duration;
  // Relativistic beta² = (1-1/gamma)(1+1/gamma). Evaluate the small first
  // factor as (T/mc²)/(1+T/mc²) to avoid subtractive cancellation at the
  // cold limit. This diagnostic alone does not qualify diffusion here.
  namespace K=SEP::CoronalCME::Constants;
  const double c=K::kSpeedOfLightMPerS;
  const double scaledEnergy=kineticEnergy/(K::kProtonMassKg*c*c);
  const double gamma=1+scaledEnergy;
  const double speed=c*std::sqrt((scaledEnergy/gamma)*(1+1/gamma));
  result.firstHarmonicScale=3*u/(speed*cosine);
  if(!(std::isfinite(result.areaM2)&&result.areaM2>0&&
       std::isfinite(result.sweptProtons)&&result.sweptProtons>0&&
       std::isfinite(result.expectedSeedEnergyJ)&&
       std::isfinite(result.incidentEnergyJ)&&result.incidentEnergyJ>0&&
       std::isfinite(result.firstHarmonicScale)&&result.firstHarmonicScale>0))
    return R::Failure(Core::StatusCode::InvalidState,
        "matched seed count, kinetic energy, incident energy or anisotropy diagnostic is not representable");
  return R::Success(result);
}

Core::Result<SeedEnergyBudget> AdvanceSeedEnergyBudget(
    const SeedEnergyBudget& committed,const MonoenergeticSeedWindow& window,
    double deposited,double positiveWork) {
  using R=Core::Result<SeedEnergyBudget>;
  // A pure candidate update is safe to discard if another operator or rank
  // rejects the step. An initialized ledger consumes only the next half-open
  // window. It may never be rewound to charge the same swept material twice.
  if(!(std::isfinite(window.beginS)&&std::isfinite(window.endS)&&window.endS>window.beginS)||
      (committed.started&&window.beginS!=committed.endS))
    return R::Failure(Core::StatusCode::InvalidState,
        "seed budget window is empty, duplicated or leaves an unaccounted interval");
  for(const double term : {window.incidentEnergyJ,window.expectedSeedEnergyJ,deposited,positiveWork,
                           committed.incidentEnergyJ,committed.depositedSeedEnergyJ,
                           committed.positiveShockWorkJ})
    if(!std::isfinite(term)||term<0)
      return R::Failure(Core::StatusCode::InvalidState,
          "seed budget inputs must be finite, nonnegative energies [J]");
  // Meter the actual deposited energy rather than crediting planned seeds.
  // Match the release plan's native conservation tolerance, with no numerical
  // floor at a zero source where the actual deposit must also be exact zero.
  constexpr double relativeLedgerTolerance=1e-10;
  if(std::abs(deposited-window.expectedSeedEnergyJ)>
       relativeLedgerTolerance*window.expectedSeedEnergyJ)
    return R::Failure(Core::StatusCode::InvalidState,
        "deposited monoenergetic seed energy does not match the declared source");
  constexpr double testParticleFraction=0.01;
  if(committed.depositedSeedEnergyJ+committed.positiveShockWorkJ>
       testParticleFraction*committed.incidentEnergyJ||
      deposited+positiveWork>testParticleFraction*window.incidentEnergyJ)
    return R::Failure(Core::StatusCode::UnsupportedCapability,
        "seed and shock work exceed 1% of the available incident kinetic energy");
  const SeedEnergyBudget candidate{true,window.endS,
      committed.incidentEnergyJ+window.incidentEnergyJ,
      committed.depositedSeedEnergyJ+deposited,committed.positiveShockWorkJ+positiveWork};
  if(!std::isfinite(candidate.incidentEnergyJ)||
     candidate.depositedSeedEnergyJ+candidate.positiveShockWorkJ>
       testParticleFraction*candidate.incidentEnergyJ)
    return R::Failure(Core::StatusCode::UnsupportedCapability,
        "cumulative seed and shock energy screen exceeded or not representable");
  return R::Success(candidate);
}

Core::Result<double> NetProtonRate(const ReducedShock::FrontSample& front,
    double flux,double fraction) {
  return FractionalProtonRate(front,flux,fraction);
}
Core::Result<std::vector<ReleasePoint>> ReferenceIntersections(
    const ReducedShock::IntervalView& view,const std::vector<Position>& vertices,
    double epoch,double distance,double tolerance,std::size_t firstIndex,std::size_t lineVertexCount) {
  using R=Core::Result<std::vector<ReleasePoint>>;
  const std::size_t total=lineVertexCount?lineVertexCount:vertices.size();
  if(vertices.size()<2||!std::isfinite(distance)||distance<=0||!std::isfinite(tolerance)||tolerance<=0)
    return R::Failure(Core::StatusCode::InvalidConfiguration,"reference surface requires a material line, positive L_ref and SI tolerance");
  const auto sphere=view.SphereAt(epoch);if(!sphere.ok())return R::Failure(sphere.status.code,sphere.status.message);
  const double radius=sphere.value.radiusM+distance;
  if(!std::isfinite(radius))return R::Failure(Core::StatusCode::InvalidState,"offset radius is not representable");
  std::vector<ReleasePoint> out;
  for(std::size_t i=0;i+1<vertices.size();++i) {
    if(!Finite(vertices[i])||!Finite(vertices[i+1]))return R::Failure(Core::StatusCode::InvalidState,"nonfinite material chord in reference placement");
    const Position v=Minus(vertices[i+1],vertices[i]),r=Minus(vertices[i],sphere.value.centerM);
    const double a=Dot(v,v),b=Dot(r,v),c=Dot(r,r)-radius*radius;
    if(!(a>0))return R::Failure(Core::StatusCode::InvalidState,"zero material chord in reference placement");
    const double discriminant=b*b-a*c;
    if(discriminant<0)continue;
    // Rationalized quadratic roots avoid cancellation for a surface near a
    // vertex. An exact double root is retained once; an interior shared vertex
    // belongs to the next segment, consistently with floor(S) in native PIC.
    const double q=-b-std::copysign(std::sqrt(discriminant),b);
    double roots[2]={q/a,q==0?-b/a:c/q};
    if(roots[1]<roots[0])std::swap(roots[0],roots[1]);
    for(int j=0;j<2;++j) {
      const double f=roots[j];
      if(f<0||f>1||(j==1&&roots[0]==roots[1])||(f==1&&firstIndex+i+2<total))continue;
      ReleasePoint p;p.segment=firstIndex+i;p.fraction=f;
      Position foot{};
      for(int d=0;d<3;++d){p.xM[d]=vertices[i][d]+f*v[d];p.normal[d]=(p.xM[d]-sphere.value.centerM[d])/radius;
        foot[d]=sphere.value.centerM[d]+sphere.value.radiusM*p.normal[d];}
      if(std::abs(std::sqrt(Dot(Minus(p.xM,sphere.value.centerM),Minus(p.xM,sphere.value.centerM)))-radius)>tolerance)
        return R::Failure(Core::StatusCode::InvalidState,"reference intersection exceeds its absolute surface residual tolerance");
      // Query the normal foot through the core support classifier. The rear
      // sphere or an unsupported SSE flank is not an upstream release site.
      const auto front=view.FrontAt(foot,epoch);
      if(!front.ok()) {
        if(front.status.code==Core::StatusCode::OutOfDomain)continue;
        return R::Failure(front.status.code,front.status.message);
      }
      p.normalFoot=front.value;
      if(front.value.supportEdge)return R::Failure(Core::StatusCode::UnsupportedCapability,
          "release touches finite-front support edge; no endpoint extrapolation is permitted");
      out.push_back(p);
    }
  }
  return R::Success(std::move(out));
}
} }
