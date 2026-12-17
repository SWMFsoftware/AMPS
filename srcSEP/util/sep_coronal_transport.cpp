#include "sep_coronal_transport.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SEP { namespace ReducedShock {
namespace {
using Core::StatusCode;
using Core::Result;
namespace CME=CoronalCME;

double Norm(const Position& x) { return std::hypot(x[0],x[1],x[2]); }
Position Difference(const Position& a,const Position& b) {
  return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
double Dot(const Position& a,const Position& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Position Interpolate(const Position& a,const Position& b,double t) {
  return {a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1]),a[2]+t*(b[2]-a[2])};
}
bool Positive(double x) { return std::isfinite(x)&&x>0; }
bool Nonnegative(double x) { return std::isfinite(x)&&x>=0; }

template<class T,class S>
Result<T> Propagate(const Result<S>& sample) {
  return Result<T>::Failure(sample.status.code,sample.status.message);
}
Result<AmbientSample> Wind(const IntervalView& view,const Position& x,double t) {
  auto sample=view.PrimitiveAt(x,t);
  if(sample.ok()&&(!sample.value.materialQualified||sample.value.magneticSector==0||
      !Positive(Norm(sample.value.magneticFieldT))))
    return Result<AmbientSample>::Failure(StatusCode::UnsupportedCapability,
        "coronal transport requires a supported, non-null open material field");
  return sample;
}

// Locate a sphere crossing on an already validated outward chord.
double ChordFractionAtRadius(const Position& a,const Position& b,double radius) {
  double lower=0,upper=1;
  for(int i=0;i<52;++i) {
    const double m=(lower+upper)/2;
    if(Norm(Interpolate(a,b,m))<radius) lower=m;
    else upper=m;
  }
  return (lower+upper)/2;
}

// Trace on the actual ambient field to an end sphere. A material interior
// face is the seed at this epoch. Projection in the radial direction would
// change the field line in the exterior Parker spiral.
Result<Position> CapPoint(const IntervalView& view,Position x,double radius,double t,
                          const GeometryControls& controls,double sign) {
  double remaining=sign*(radius-Norm(x));
  if(!Positive(remaining))return Result<Position>::Failure(StatusCode::OutOfDomain,
      "material interior reached a fixed-radius cap; shorten step or rezone");
  for(std::size_t i=0;i<controls.maximumAttempts;++i) {
    if(remaining<=controls.positionToleranceM)return Result<Position>::Success(x);
    const auto bg=Wind(view,x,t);
    if(!bg.ok())return Propagate<Position>(bg);
    auto opposite=bg.value.magneticFieldT;
    for(auto& v:opposite)v*=-sign*bg.value.magneticSector;
    auto next=TraceMagnetic(view,x,opposite,remaining,t,controls);
    if(!next.ok())return next;
    const double updated=sign*(radius-Norm(next.value));
    if(!(updated<remaining)||updated < -controls.positionToleranceM)
      return Result<Position>::Failure(StatusCode::NumericalFailure,
          "unable to trace the material tube to its fixed-radius cap");
    x=next.value;
    remaining=updated;
  }
  return Result<Position>::Failure(StatusCode::NumericalFailure,
      "fixed-radius cap trace exceeded its step budget");
}

// Chord quadrature is an approximation to the curved line. Refine the
// traced faces to check both errors. Split geometrically at the spherical
// join so no smooth quadrature rule straddles a change in plasma branch.
template<class Deposit>
Core::Status Integrate(const IntervalView& view,const Position& a,const Position& b,
                       double t,double sourceSurfaceM,Deposit deposit) {
  const auto chord=Difference(b,a);
  const double ds=Norm(chord);
  const double ra=Norm(a),rb=Norm(b);
  if(!Positive(ds)||!Positive(ra)||!Positive(rb)||rb<=ra||Dot(a,chord)<0)
    return Core::Status::Failure(StatusCode::UnsupportedCapability,
        "coronal tube requires an outward monotone chord");
  std::vector<double> edges{0};
  if(ra<sourceSurfaceM&&rb>sourceSurfaceM)
    edges.push_back(ChordFractionAtRadius(a,b,sourceSurfaceM));
  edges.push_back(1);
  constexpr double leg=0.57735026918962576451;  // Two Gauss-Legendre nodes.
  for(std::size_t i=1;i<edges.size();++i) {
    const double mid=(edges[i-1]+edges[i])/2;
    const double half=(edges[i]-edges[i-1])/2;
    for(double sign:{-1.,1.}) {
      const auto x=Interpolate(a,b,mid+sign*leg*half);
      const auto bg=Wind(view,x,t);
      if(!bg.ok()) return bg.status;
      const auto status=deposit(x,bg.value,half*ds);
      if(!status.ok()) return status;
    }
  }
  return Core::Status::Success();
}

Result<double> ChordVolume(const IntervalView& view,const Position& a,const Position& b,
    double epoch,double surface,double flux) {
  double volume=0;
  const auto status=Integrate(view,a,b,epoch,surface,
      [&](const Position&,const AmbientSample& bg,double ds) {
        // Tube volume [m^3] uses area perpendicular to the field [m^2].
        volume+=ds*flux/Norm(bg.magneticFieldT);
        return Core::Status::Success();
      });
  if(!status.ok())return Result<double>::Failure(status.code,status.message);
  if(!Positive(volume))return Result<double>::Failure(StatusCode::NumericalFailure,
      "invalid open tube volume");
  return Result<double>::Success(volume);
}

Result<CoronalTubeGeometry> Measure(const IntervalView& view,
    const std::vector<Position>& positions,double epoch,double surface,double flux) {
  using Return=Result<CoronalTubeGeometry>;
  CoronalTubeGeometry geo;
  geo.facesM=positions;
  geo.arcM.push_back(0);
  for(std::size_t i=0;i<positions.size();++i) {
    const auto s=Wind(view,positions[i],epoch);
    if(!s.ok())return Propagate<CoronalTubeGeometry>(s);
    geo.areaM2.push_back(flux/Norm(s.value.magneticFieldT));
    if(i==0)continue;
    const auto volume=ChordVolume(view,positions[i-1],positions[i],epoch,surface,flux);
    if(!volume.ok())return Propagate<CoronalTubeGeometry>(volume);
    geo.volumeM3.push_back(volume.value);
    geo.arcM.push_back(geo.arcM.back()+Norm(Difference(positions[i],positions[i-1])));
  }
  return Return::Success(std::move(geo));
}

struct PreparedRezone {
  CoronalTubeGeometry geometry;
  std::vector<double> density;
  CoronalRezoneLedger ledger;
};

bool ClearsCaps(double firstInterior,double lastInterior,const FixedCoronalCaps& caps,
    double guardM) {
  return firstInterior-caps.solarRadiusM>guardM&&caps.outerRadiusM-lastInterior>guardM;
}

Result<PreparedRezone> PrepareRezone(const IntervalView& view,const CoronalTubeGeometry& old,
    const std::vector<double>& state,const GeometryControls& controls,
    const FixedCoronalRezone& policy,double epoch,double surface,double flux) {
  using Return=Result<PreparedRezone>;
  const auto oldCount=old.volumeM3.size();
  const auto newCount=policy.referenceFaceRadiiM.size()-1;
  const auto bins=state.size()/oldCount;
  std::vector<double> radii,oldVolume{0},overlapVolume{0};
  radii.reserve(old.facesM.size());
  for(const auto& x:old.facesM)radii.push_back(Norm(x));
  long double volume=0;
  for(double cell:old.volumeM3) {
    volume+=cell;
    oldVolume.push_back(static_cast<double>(volume));
    if(!Positive(oldVolume.back())||oldVolume.back()<=oldVolume[oldVolume.size()-2])
      return Return::Failure(StatusCode::NumericalFailure,"unrepresentable cumulative tube volume");
  }

  std::vector<Position> faces{old.facesM.front()};
  for(std::size_t i=1;i<newCount;++i) {
    const auto target=policy.referenceFaceRadiiM[i];
    const auto found=std::lower_bound(radii.begin(),radii.end(),target);
    if(found==radii.begin()||found==radii.end())
      return Return::Failure(StatusCode::InvalidState,"rezone target outside accepted tube");
    const auto right=static_cast<std::size_t>(found-radii.begin());
    if(*found==target) {
      faces.push_back(old.facesM[right]);
      overlapVolume.push_back(oldVolume[right]);
      continue;
    }
    const auto left=right-1;
    // Follow B from the adjacent accepted face. Retain the original
    // endpoints so that rezoning never changes the physical cap flux.
    const auto traced=CapPoint(view,old.facesM[left],target,epoch,controls,1);
    if(!traced.ok())return Propagate<PreparedRezone>(traced);
    const auto radius=Norm(traced.value);
    if(radius==radii[left]) {
      faces.push_back(old.facesM[left]);
      overlapVolume.push_back(oldVolume[left]);
      continue;
    }
    if(!(radii[left]<radius&&radius<radii[right]))
      return Return::Failure(StatusCode::NumericalFailure,
          "rezone trace left its ordered radial cell; refine trace tolerance");
    faces.push_back(traced.value);

    // Evaluate overlap on the old chord by radial position. Normalize
    // independently quadratured halves to their old full-cell volume,
    // so repartitioning neither creates nor drops physical inventory.
    const auto cut=Interpolate(old.facesM[left],old.facesM[right],
        ChordFractionAtRadius(old.facesM[left],old.facesM[right],radius));
    const auto a=ChordVolume(view,old.facesM[left],cut,epoch,surface,flux);
    if(!a.ok())return Propagate<PreparedRezone>(a);
    const auto b=ChordVolume(view,cut,old.facesM[right],epoch,surface,flux);
    if(!b.ok())return Propagate<PreparedRezone>(b);
    const auto fraction=a.value/(static_cast<long double>(a.value)+b.value);
    overlapVolume.push_back(static_cast<double>(oldVolume[left]+
        (static_cast<long double>(oldVolume[right])-oldVolume[left])*fraction));
  }
  faces.push_back(old.facesM.back());
  overlapVolume.push_back(oldVolume.back());
  auto measured=Measure(view,faces,epoch,surface,flux);
  if(!measured.ok())return Propagate<PreparedRezone>(measured);
  auto remapped=CME::RemapShockTubeVolumes(oldVolume,overlapVolume,state);
  if(!remapped.ok())return Propagate<PreparedRezone>(remapped);

  CoronalRezoneLedger ledger{epoch,oldCount,newCount};
  for(std::size_t i=0;i<newCount;++i) {
    // Convert the overlap inventory to density on the new discrete chord.
    // This corrects a spatial quadrature change only. The map is at zero
    // elapsed time and incurs no adiabatic momentum shift or escape.
    const auto overlap=overlapVolume[i+1]-overlapVolume[i];
    const auto ratio=measured.value.volumeM3[i]/overlap;
    if(!Positive(ratio)||std::abs(ratio-1)>policy.maximumCellVolumeChangeRelative)
      return Return::Failure(StatusCode::NumericalFailure,
          "coronal rezone chord-volume change exceeds the declared error bound");
    ledger.maximumCellVolumeChangeRelative=std::max(
        ledger.maximumCellVolumeChangeRelative,std::abs(ratio-1));
    for(std::size_t j=0;j<bins;++j)remapped.value[j*newCount+i]/=ratio;
  }
  for(std::size_t j=0;j<bins;++j) {
    long double before=0,after=0;
    for(std::size_t i=0;i<oldCount;++i)
      before+=static_cast<long double>(state[j*oldCount+i])*old.volumeM3[i];
    for(std::size_t i=0;i<newCount;++i)
      after+=static_cast<long double>(remapped.value[j*newCount+i])*measured.value.volumeM3[i];
    // Audit the actual input and output chord volumes, independent of
    // the rounded cumulative coordinates used by the overlap kernel.
    const auto discrepancy=std::abs(after-before);
    if(!std::isfinite(before)||!std::isfinite(after)||discrepancy>1e-12L*before)
      return Return::Failure(StatusCode::NumericalFailure,
          "coronal rezone changed represented momentum-bin inventory");
    if(before>0)ledger.numberBalanceRelative=std::max(ledger.numberBalanceRelative,
        static_cast<double>(discrepancy/before));
  }
  return Return::Success({std::move(measured.value),std::move(remapped.value),ledger});
}
}

Core::Result<std::vector<Position>> TraceCoronalTube(
    const IntervalView& view,const Position& observer,double inner,double outer,
    double epoch,const GeometryControls& controls,double maxFraction,
    double tolerance,std::size_t maxVertices) {
  using Return=Result<std::vector<Position>>;
  const double anchorRadius=Norm(observer);
  if(!Positive(inner)||!Positive(outer)||!(inner<anchorRadius&&anchorRadius<outer)||
     !Positive(tolerance)||!Positive(maxFraction)||maxFraction>1||maxVertices<3||
     tolerance>=std::min(anchorRadius-inner,outer-anchorRadius))
    return Return::Failure(StatusCode::InvalidConfiguration,"invalid coronal tube caps or trace budget");
  std::vector<Position> faces{observer};
  for(double sign:{-1.,1.}) {
    const double target=sign<0?inner:outer;
    while(sign*(target-Norm(faces.back()))>tolerance) {
      if(faces.size()>=maxVertices)return Return::Failure(StatusCode::NumericalFailure,
          "open magnetic trace exhausted its vertex budget");
      const auto& old=faces.back();
      const auto bg=Wind(view,old,epoch);
      if(!bg.ok())return Propagate<std::vector<Position>>(bg);
      // TraceMagnetic follows the opposite of its supplied outward chord.
      // The field's sector determines the outward orientation in either polarity.
      auto opposite=bg.value.magneticFieldT;
      for(auto& x:opposite)x*=-sign*bg.value.magneticSector;
      const double radius=Norm(old);
      // |dr/ds| <= 1, so an arc no larger than the remaining radius
      // keeps the trace on the supported side of the cap up to tolerance.
      const double arc=std::min(maxFraction*radius,sign*(target-radius));
      const auto next=TraceMagnetic(view,old,opposite,arc,epoch,controls);
      if(!next.ok())return Propagate<std::vector<Position>>(next);
      const double remaining=sign*(target-Norm(next.value));
      if(!(sign*(Norm(next.value)-radius)>0)||remaining<-tolerance)
        return Return::Failure(StatusCode::NumericalFailure,
            "open magnetic trace failed to approach the cap");
      faces.push_back(next.value);
    }
    if(sign<0) std::reverse(faces.begin(),faces.end());
  }
  return Return::Success(std::move(faces));
}

Core::Result<CoronalConnection> InspectCoronalConnection(
    const IntervalView& view,const std::vector<Position>& faces,double epoch,
    double tolerance,const GeometryControls& controls) {
  using Return=Result<CoronalConnection>;
  const auto active=view.HasSurfaceAt(epoch);
  if(!active.ok())return Propagate<CoronalConnection>(active);
  auto hits=ConnectMaterialLine(view,faces,epoch,tolerance,controls);
  if(!hits.ok())return Propagate<CoronalConnection>(hits);
  using Kind=CoronalConnectionKind;
  if(!active.value)return Return::Success({Kind::NoSurface,{}});
  if(hits.value.empty())return Return::Success({Kind::NoIntersection,{}});
  // A tangency, support edge or multiple roots needs an explicit patch
  // decision. Choosing the strongest compression would put source on a
  // different magnetic footprint as the time resolution changes.
  auto kind=Kind::Unresolved;
  if(hits.value.size()==1&&!hits.value.front().tangent&&
     !hits.value.front().front.supportEdge) {
    const auto& f=hits.value.front().front;
    if(f.acceptedShock&&f.downstreamValid)kind=Kind::Fast;
    else if(f.upstreamValid&&f.classification=="subfast-front")kind=Kind::Subfast;
  }
  return Return::Success({kind,std::move(hits.value)});
}

Core::Result<CoronalTubeAdvance> AdvanceSmoothCoronalTube(
    const IntervalView& view,const std::vector<Position>& departure,
    const GeometryControls& controls,double flux,const std::vector<double>& momentum,
    const std::vector<double>& state,const ParallelDiffusion& diffusion,OuterTubeEnd outer,
    FixedCoronalCaps caps,const FixedCoronalRezone* rezone) {
  using Return=Result<CoronalTubeAdvance>;
  const double start=view.DepartureS(),stop=view.ArrivalS(),dt=stop-start;
  const double mid=start+dt/2;
  const bool fixed=caps.solarRadiusM!=0||caps.outerRadiusM!=0;
  if(!Positive(dt)||!(mid>start&&mid<stop)||!Positive(flux)||!diffusion||
     departure.size()<2||momentum.size()<2||
     (fixed&&(departure.size()<3||!Positive(caps.solarRadiusM)||!Positive(caps.outerRadiusM)||
       !(caps.outerRadiusM>caps.solarRadiusM)||
       std::abs(Norm(departure.front())-caps.solarRadiusM)>controls.positionToleranceM||
       std::abs(Norm(departure.back())-caps.outerRadiusM)>controls.positionToleranceM))||
     (outer!=OuterTubeEnd::Absorbing&&outer!=OuterTubeEnd::ZeroGradient)||
     !std::all_of(momentum.begin(),momentum.end(),Positive)||
     std::adjacent_find(momentum.begin(),momentum.end(),std::greater_equal<double>())!=momentum.end())
    return Return::Failure(StatusCode::InvalidConfiguration,"invalid smooth coronal transport step");
  const auto oldCount=departure.size()-1,np=momentum.size()-1;
  if(np>std::numeric_limits<std::size_t>::max()/oldCount||state.size()!=oldCount*np||
     !std::all_of(state.begin(),state.end(),Nonnegative))
    return Return::Failure(StatusCode::InvalidConfiguration,"coronal density layout differs from mesh");

  const auto join=view.SourceSurfaceRadiusM();
  if(!join.ok())return Propagate<CoronalTubeAdvance>(join);
  auto initial=Measure(view,departure,start,join.value,flux);
  if(!initial.ok())return Propagate<CoronalTubeAdvance>(initial);
  std::optional<CoronalRezoneLedger> rezoneLedger;
  std::vector<double> rezonedDensity;
  if(rezone) {
    const auto& radii=rezone->referenceFaceRadiiM;
    if(!fixed||radii.size()<3||radii.front()!=caps.solarRadiusM||radii.back()!=caps.outerRadiusM||
        !Positive(controls.positionToleranceM)||
        !Positive(rezone->maximumCellVolumeChangeRelative)||rezone->maximumCellVolumeChangeRelative>=1||
        !std::all_of(radii.begin(),radii.end(),Positive)||
        std::adjacent_find(radii.begin(),radii.end(),[&](double a,double b) {
          return b-a<=2*controls.positionToleranceM;
        })!=radii.end())
      return Return::Failure(StatusCode::InvalidConfiguration,"invalid fixed-cap rezone policy");
    // Starting farther than dt*|U|_max from each spherical cap guarantees
    // clearance for every material face over this step. Include the
    // trajectory error budget and test the reached (not target) radii.
    // The physical step and provider interval never change on this path.
    const auto guard=view.SpeedBoundMPerS()*dt+controls.positionToleranceM;
    if(!Positive(guard)||!ClearsCaps(radii[1],radii[radii.size()-2],caps,
        guard+controls.positionToleranceM))
      return Return::Failure(StatusCode::InvalidConfiguration,
          "fixed-cap reference cells need larger clearance or a smaller physical step");
    if(!ClearsCaps(Norm(departure[1]),Norm(departure[departure.size()-2]),caps,guard)) {
      auto prepared=PrepareRezone(view,initial.value,state,controls,*rezone,start,join.value,flux);
      if(!prepared.ok())return Propagate<CoronalTubeAdvance>(prepared);
      const auto& faces=prepared.value.geometry.facesM;
      if(!ClearsCaps(Norm(faces[1]),Norm(faces[faces.size()-2]),caps,guard))
        return Return::Failure(StatusCode::NumericalFailure,"rezoned faces did not clear the fixed caps");
      rezoneLedger=prepared.value.ledger;
      rezonedDensity=std::move(prepared.value.density);
      initial.value=std::move(prepared.value.geometry);
    }
  }
  const auto& startFaces=initial.value.facesM;
  const auto nx=initial.value.volumeM3.size();
  const double lowerRadius=caps.solarRadiusM,upperRadius=caps.outerRadiusM;
  auto candidateGeometry=[&](double epoch)->Result<CoronalTubeGeometry> {
    std::vector<Position> advanced;
    advanced.reserve(startFaces.size());
    if(fixed)advanced.push_back(startFaces.front());
    for(std::size_t i=fixed?1:0;i<startFaces.size()-(fixed?1:0);++i) {
      // Use the native trajectory integrator with the same immutable
      // background for every RK stage. Reject a stage in an unsupported
      // region even if its endpoints would lie on qualified field.
      const auto moved=IntegrateTrajectory([&](const Position& y,double t) {
        const auto r=Norm(y);
        if(fixed&&!(lowerRadius<r&&r<upperRadius))
          return Result<Position>::Failure(StatusCode::OutOfDomain,
              "material interior reached a fixed-radius cap; shorten step or rezone");
        const auto bg=Wind(view,y,t);
        if(!bg.ok())return Propagate<Position>(bg);
        return Result<Position>::Success(bg.value.velocityMPerS);
      },startFaces[i],start,epoch,controls);
      if(!moved.ok())return Propagate<CoronalTubeGeometry>(moved);
      advanced.push_back(moved.value);
    }
    if(fixed) {
      const auto lo=CapPoint(view,advanced[1],lowerRadius,epoch,controls,-1);
      if(!lo.ok())return Propagate<CoronalTubeGeometry>(lo);
      const auto hi=CapPoint(view,advanced.back(),upperRadius,epoch,controls,1);
      if(!hi.ok())return Propagate<CoronalTubeGeometry>(hi);
      advanced.front()=lo.value;
      advanced.push_back(hi.value);
    }
    return Measure(view,advanced,epoch,join.value,flux);
  };
  auto middle=candidateGeometry(mid);
  if(!middle.ok())return Propagate<CoronalTubeAdvance>(middle);
  auto end=candidateGeometry(stop);
  if(!end.ok())return Propagate<CoronalTubeAdvance>(end);

  CME::ShockTubeMetric metric;
  metric.beginVolumeM3=initial.value.volumeM3;
  metric.endVolumeM3=end.value.volumeM3;
  metric.faceAreaM2=middle.value.areaM2;
  metric.faceRelativeVelocityMPerS.assign(nx+1,0.);
  for(std::size_t i=0;i<nx;++i) {
    if(fixed&&(i==0||i==nx-1)) {
      // End cells change which plasma they enclose. Their volume changes
      // include boundary sweeping and cannot be used as particle work.
      // Use the actual divergence at the accepted time node averaged in
      // physical volume. Midpoint quadrature converges with the timestep.
      double integral=0;
      const auto status=Integrate(view,middle.value.facesM[i],middle.value.facesM[i+1],
          mid,join.value,[&](const Position& x,const AmbientSample& sample,double ds) {
            const auto ambient=view.AmbientAt(x,mid);
            if(!ambient.ok())return ambient.status;
            const auto& g=ambient.value.velocityGradientPerS;
            integral+=ds*(flux/Norm(sample.magneticFieldT))*(g[0]+g[4]+g[8]);
            return Core::Status::Success();
          });
      if(!status.ok())return Return::Failure(status.code,status.message);
      metric.smoothDivergencePerS.push_back(integral/middle.value.volumeM3[i]);
    } else {
      // A material face has zero relative plasma velocity. For these same
      // material labels integral div(U) dt equals log(V_end/V_start).
      // The momentum remap supplies the p~V^{-1/3} log displacement.
      metric.smoothDivergencePerS.push_back(
          std::log(metric.endVolumeM3[i]/metric.beginVolumeM3[i])/dt);
    }
  }
  if(fixed)for(const std::size_t i:{std::size_t{0},nx}) {
    const auto& x=middle.value.facesM[i];
    const auto bg=Wind(view,x,mid);
    if(!bg.ok())return Propagate<CoronalTubeAdvance>(bg);
    // A cap footpoint slides along the moving field line to enforce
    // dr/dt=0 in HCI. If w denotes grid velocity, (U-w)=a*b_out, so
    // a=(U dot r_hat)/(b_out dot r_hat). A tangent fixed-radius cap is
    // singular and is outside this radially monotone geometry.
    const double tangent=bg.value.magneticSector*Dot(bg.value.magneticFieldT,x)/
        (Norm(bg.value.magneticFieldT)*Norm(x));
    if(!Positive(tangent))return Return::Failure(StatusCode::UnsupportedCapability,
        "fixed-radius cap has no transverse outward B");
    metric.faceRelativeVelocityMPerS[i]=Dot(bg.value.velocityMPerS,x)/(Norm(x)*tangent);
  }
  metric.diffusionResistanceSPerM.resize(nx*np);
  if(outer==OuterTubeEnd::Absorbing)metric.absorbingEndResistanceSPerM.resize(np);
  const auto& vertices=middle.value.facesM;
  for(std::size_t face=0;face<=nx;++face) {
    if(face==nx&&outer==OuterTubeEnd::ZeroGradient)break;
    std::vector<double> resistance(np,0.);
    auto half=[&](const Position& a,const Position& b) {
      return Integrate(view,a,b,mid,join.value,
          [&](const Position& x,const AmbientSample& sample,double ds) {
            for(std::size_t j=0;j<np;++j) {
              const auto kappa=diffusion(x,sample,j);
              if(!kappa.ok())return kappa.status;
              if(!Positive(kappa.value))return Core::Status::Failure(
                  StatusCode::InvalidConfiguration,"coronal parallel diffusivity must be finite and positive");
              // Integrate diffusion resistance ds/(A*kappa), weighted by
              // face area so that the fitted flux tends to 1/integral(ds/(A*kappa))
              // as a->0. For nonzero a at the caps the fit approximates
              // the drift current and area as constant across each end half-cell.
              resistance[j]+=ds*metric.faceAreaM2[face]*(Norm(sample.magneticFieldT)/flux)/kappa.value;
            }
            return Core::Status::Success();
          });
    };
    if(face>0) {
      const auto status=half(Interpolate(vertices[face-1],vertices[face],.5),vertices[face]);
      if(!status.ok())return Return::Failure(status.code,status.message);
    }
    if(face<nx) {
      const auto status=half(vertices[face],Interpolate(vertices[face],vertices[face+1],.5));
      if(!status.ok())return Return::Failure(status.code,status.message);
    }
    for(std::size_t j=0;j<np;++j) {
      if(face==nx)metric.absorbingEndResistanceSPerM[j]=resistance[j];
      else metric.diffusionResistanceSPerM[j*nx+face]=resistance[j];
    }
  }
  auto updated=CME::AdvanceSmoothTube({middle.value.arcM,momentum},dt,metric,
      rezoneLedger?rezonedDensity:state);
  if(!updated.ok())return Propagate<CoronalTubeAdvance>(updated);
  return Return::Success({std::move(initial.value),std::move(end.value),std::move(metric),
      std::move(updated.value),rezoneLedger,std::move(rezonedDensity)});
}

Core::Result<PassiveCoronalCandidate> StagePassiveCoronalStep(
    const IntervalView& view,const PassiveCoronalState& start,
    const GeometryControls& controls,const ParallelDiffusion& diffusion,
    OuterTubeEnd outer,FixedCoronalCaps caps,const FixedCoronalRezone* rezone) {
  using Return=Result<PassiveCoronalCandidate>;
  if(start.eventIdentity.empty()||start.eventIdentity!=view.EventIdentity()||
     start.epochS!=view.DepartureS())
    return Return::Failure(StatusCode::InvalidState,
        "passive checkpoint does not identify the captured physical departure");
  auto step=AdvanceSmoothCoronalTube(view,start.facesM,controls,start.fluxWb,
      start.momentumFacesSI,start.densityPerM3,diffusion,outer,caps,rezone);
  if(!step.ok())return Propagate<PassiveCoronalCandidate>(step);
  // All allocations and physics run on a detached candidate. No time,
  // faces, inventory or diagnostic increments can escape on failure.
  PassiveCoronalState arrival{start.eventIdentity,view.ArrivalS(),start.fluxWb,
      std::move(step.value.arrival.facesM),start.momentumFacesSI,
      std::move(step.value.particles.numberPerM3)};
  return Return::Success({std::move(arrival),step.value.particles.balance,step.value.rezone});
}

} }  // namespace SEP::ReducedShock
