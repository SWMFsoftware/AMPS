// Conditional C3 verification. All tracks and fields below are prescribed
// manufactured inputs; no Bastille Day data enter these acceptance gates.
#include "diagnostics.h"
#include "sep_reduced_geometry.h"
#include "sep_coronal_cme/constants.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>

namespace C=SEP::CoronalCME;
namespace R=SEP::ReducedShock;
namespace S=SEP::CoronaSwcme::ShockFront;
namespace fs=std::filesystem;

namespace {
constexpr double activationS=200.0;
constexpr double finalS=62200.0;
constexpr double firstApexM=60e9;
constexpr double speedMPerS=1.3e6;
constexpr double testTimeS=30200.0;
constexpr double pi=3.14159265358979323846;
constexpr double halfWidth=pi/6.0;
constexpr double observerAngle=pi/9.0;
constexpr double observerRadiusM=1e11;
constexpr double positionToleranceM=0.01;

class CheckFailure : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};
void Require(bool ok,const std::string& message) {
  if(!ok)throw CheckFailure(message);
}
template<class T>T Get(SEP::Core::Result<T> result) {
  Require(result.ok(),result.status.message);
  return std::move(result.value);
}
std::string Read(const fs::path& path) {
  std::ifstream file(path,std::ios::binary);
  if(!file.good())throw std::ios_base::failure("cannot read "+path.string());
  return {std::istreambuf_iterator<char>(file),{}};
}
void Write(const fs::path& path,const std::string& content) {
  std::ofstream file(path);
  file<<content;
  file.close();
  if(!file.good())throw std::ios_base::failure("cannot write "+path.string());
}
std::string Change(std::string deck,const std::string& key,const std::string& value) {
  const std::string prefix="  "+key+" = ";
  const auto begin=deck.find(prefix);
  Require(begin!=std::string::npos,"fixture control key is missing: "+key);
  const auto old=begin+prefix.size();
  deck.replace(old,deck.find('\n',old)-old,value);
  return deck;
}

double Apex(double timeS) {return firstApexM+speedMPerS*(timeS-activationS);}
C::Vec3 Ray(double angle) {return {std::sin(angle),0,std::cos(angle)};}
// Closed-form leading radius as a fraction of the apex in this fixed cap.
double RadialFactor(double angle) {
  return (std::cos(angle)+std::sqrt(0.25-std::pow(std::sin(angle),2)))/1.5;
}
double Fast(const C::MhdPrimitiveState& state,C::Vec3 normal,double gamma) {
  // Independent magnetosonic characteristic from local primitives in SI.
  const double muRho=C::Constants::kVacuumPermeabilityHPerM*state.massDensityKgM3;
  const double bn=C::Dot(state.magneticFieldT,normal);
  const double va2=C::Dot(state.magneticFieldT,state.magneticFieldT)/muRho;
  const double sound2=gamma*state.pressurePa/state.massDensityKgM3;
  const double sum=sound2+va2;
  return std::sqrt(0.5*(sum+std::sqrt(sum*sum-4*sound2*bn*bn/muRho)));
}
double EnergyFlux(const C::MhdPrimitiveState& state,C::Vec3 normal,
    double normalSpeed,double gamma) {
  // Ideal MHD total energy flux through the shock in the shock normal frame.
  const double invMu=1.0/C::Constants::kVacuumPermeabilityHPerM;
  const auto u=state.velocityMPerS-normalSpeed*normal;
  const auto b=state.magneticFieldT;
  const double enthalpyDensity=gamma*state.pressurePa/(gamma-1)+
      0.5*state.massDensityKgM3*C::Dot(u,u)+invMu*C::Dot(b,b);
  return C::Dot(u,normal)*enthalpyDensity-invMu*C::Dot(b,normal)*C::Dot(u,b);
}

void CheckContinuation(const S::Provider& prefix,const fs::path& path,const std::string& bytes) {
  using SEP::Core::StatusCode;
  // Retain the linear 1300 km/s prefix. In the next 10,000 s the apex
  // advances 5 Gm, with a 500 km/s terminal slope. Freezing the 1300 km/s
  // join slope is essential: refitting the combined table changes the
  // old terminal derivative and the earlier trajectory.
  const double last=finalS+10000.0;
  const auto insert=[](std::string deck,const std::string& tail) {
    deck.insert(deck.find("#end physics"),tail);
    return deck;
  };
  const auto resolve=[&](const std::string& deck) {
    return S::ResolveConfiguration(deck,[&](const std::string& name) {
      return SEP::Core::Result<std::string>::Success(
          Read(path.parent_path()/name));
    },"continuation.event");
  };
  // Asset lookup uses the exact bytes that the parent resolution checked.
  const auto eventText=Change(bytes,"run.end_s","72200");
  const std::string times="  history.continuation_times_s = 72200\n";
  const std::string radii="  history.continuation_radii_m = 145600000000\n";
  const auto event=Get(resolve(insert(eventText,times+radii)));
  const auto continued=Get(S::Provider::Create(event));
  const auto& config=prefix.Event();
  Require(event->knotTimesS==config.knotTimesS&&event->knotRadiiM==config.knotRadiiM&&
      event->knotSlopesMPerS==config.knotSlopesMPerS&&
      event->physicsFingerprint!=config.physicsFingerprint,
      "adding a continuation refit or failed to distinguish the prefix");
  for(double t:{activationS,3200.0,testTimeS,std::nextafter(finalS,0.0),finalS}) {
    const auto old=Get(prefix.Trajectory(t)),now=Get(continued->Trajectory(t));
    Require(now.apexRadiusM==old.apexRadiusM&&now.apexSpeedMPerS==old.apexSpeedMPerS&&
        now.apexAccelerationMPerS2==old.apexAccelerationMPerS2,
        "continuation changed the prefix or took the right acceleration at the join");
    const auto g0=Get(prefix.EvaluateRay(Ray(observerAngle),t));
    const auto g1=Get(continued->EvaluateRay(Ray(observerAngle),t));
    Require(C::Norm(g1.positionM-g0.positionM)==0&&g1.normalSpeedMPerS==g0.normalSpeedMPerS,
        "continued provider changed the leading geometry before the branch");
  }
  const auto edge=Get(continued->Trajectory(std::nextafter(finalS,last)));
  const auto midpoint=Get(continued->Trajectory(finalS+5000.0));
  const auto endpoint=Get(continued->Trajectory(last));
  const auto handoff=Get(continued->Handoff());
  // At q=1/2 the frozen slope excess raises the linear radius by
  // (1/8)*dt*800 km/s, and lowers the speed by (1/4)*800 km/s.
  Require(std::abs(midpoint.apexRadiusM-144.1e9)<1e-4&&
      std::abs(midpoint.apexSpeedMPerS-300000.0)<1e-7&&
      endpoint.apexRadiusM==145.6e9&&endpoint.apexSpeedMPerS==500000.0&&
      std::abs(edge.apexSpeedMPerS-speedMPerS)<1e-6&&
      handoff.timeS==finalS&&handoff.c1Matched&&!handoff.c2Matched&&
      !continued->Trajectory(std::nextafter(last,std::numeric_limits<double>::infinity())).ok(),
      "wrong Hermite continuation, join or supported interval");
  const auto rejected=[&](const std::string& data,const std::string& reason) {
    const auto result=resolve(data);
    Require(!result.ok()&&result.status.code==StatusCode::InvalidConfiguration&&
        result.status.message.find(reason)!=std::string::npos,
        "continuation failed to reject "+reason);
  };
  rejected(insert(eventText,times),"paired continuation");
  // Keep coverage valid in this control so it isolates an invalid join
  // knot from the separate missing end coverage check.
  rejected(insert(eventText,"  history.continuation_times_s = 62200,72200\n"
           "  history.continuation_radii_m = 142000000000,145600000000\n"),
           "strictly later");
  rejected(insert(eventText,"  history.continuation_times_s = 70200\n"+radii),
           "bracket run.end_s");
  // Increasing radii and positive endpoint speeds alone are insufficient.
  // A 5 km/s secant here forces a negative quadratic speed inside the
  // interval if the 1300 km/s incoming slope is preserved.
  rejected(insert(eventText,times+"  history.continuation_radii_m = 140650000000\n"),
           "interior speed");
  rejected(insert(eventText,times+"  history.continuation_radii_m = 4e11\n"),
           "ambient domain");
  Require(!continued->RequireCapability(S::VolumeCapability::PhysicalDownstreamVolume).ok(),
      "adding kinematics incorrectly admitted a sheath");
  // Exercise the same publication entry point used by the ambient adapter.
  // A supported suffix epoch can publish surface geometry. A trial beyond
  // the declared interval must leave that accepted state and generation.
  const auto epoch=Get(continued->Prepare(midpoint.timeS,41));
  const auto invalid=continued->Prepare(
      std::nextafter(last,std::numeric_limits<double>::infinity()),42);
  Require(epoch->trajectory.apexRadiusM==midpoint.apexRadiusM&&
      epoch->triangles.size()>0&&!invalid.ok()&&continued->Current()==epoch,
      "suffix publication failed to retain the last accepted geometry");
  std::cout<<"[BDAY-ABCD-A101] PASS prefix_max_difference=0 midpoint_speed_m_s="
      <<midpoint.apexSpeedMPerS<<" join_speed_m_s="<<handoff.apexSpeedMPerS
      <<" join_c1="<<handoff.c1Matched<<" invalid_suffixes_rejected=5\n";
}
} // namespace

int main(int argc,char** argv) {
  try {
    Require(argc==3,"usage: finite-cap-case prescribed.event evidence-directory");
    const fs::path deck=argv[1],out=argv[2];
    const auto bytes=Read(deck);
    const auto resolve=[&](const std::string& text) {
      return S::ResolveConfiguration(text,[&](const std::string& name) {
        return SEP::Core::Result<std::string>::Success(Read(deck.parent_path()/name));
      },deck.string());
    };
    const auto event=Get(resolve(bytes));
    const auto provider=Get(S::Provider::Create(event));
    const auto initially=Get(provider->Prepare(0.0,1));
    Require(initially->trajectory.phase==S::Phase::BeforeFirstSurface&&
        initially->records.empty()&&initially->triangles.empty()&&
        initially->area.geometricSupportM2==0&&
        provider->Ambient().Evaluate(event->observerPositionM,0.0).ok()&&
        !provider->Trajectory(0.0).ok()&&!provider->HasSurfaceAt(-1.0).ok(),
        "covered ambient and absent pre-activation front were conflated");
    Require(Get(provider->HasSurfaceAt(activationS))&&
        Get(provider->Trajectory(activationS)).apexRadiusM==firstApexM,
        "cap must activate at the exact first knot");
    const auto predicted=Get(provider->FixedObserverPassage());
    const double geometryFactor=RadialFactor(observerAngle);
    const double expectedPassageS=activationS+
        (observerRadiusM/geometryFactor-firstApexM)/speedMPerS;
    const auto cuts=Get(S::FindObserverPassages(*provider,event->observerPositionM,{},
        0,0,finalS,73.0,1e-7,1.0));
    Require(predicted.status==S::FixedObserverInterceptStatus::Intercepted&&
        std::abs(predicted.timeS-expectedPassageS)<1e-7&&
        cuts.size()==1&&std::abs(cuts.front().timeS-expectedPassageS)<1e-7&&
        std::abs(predicted.timeS-Get(provider->EndpointTimeS()))>1000,
        "fixed observer time must match the independent leading radius, after apex endpoint");
    const auto outside=Change(bytes,"endpoint.observer_position_hci_m","0,0,-1e11");
    const auto outsideProvider=Get(S::Provider::Create(Get(resolve(outside))));
    const auto beyond=Get(S::Provider::Create(Get(resolve(
        Change(bytes,"endpoint.observer_position_hci_m","0,0,2e11")))));
    const auto rim=Get(provider->EvaluateRay(Ray(halfWidth),testTimeS));
    Require(Get(outsideProvider->FixedObserverPassage()).status==
        S::FixedObserverInterceptStatus::OutsideCap&&
        Get(beyond->FixedObserverPassage()).status==S::FixedObserverInterceptStatus::OutsideActiveInterval&&
        rim.supportEdge&&std::abs(rim.normalSpeedMPerS)<1e-8&&
        !S::Provider::Create(Get(resolve(Change(Change(outside,
            "history.validity_policy","require-declared-shock-coverage"),
            "endpoint.require_fast_shock_at_observer","true")))).ok()&&
        !resolve(Change(bytes,"geometry.half_width_rad","1.57e1")).ok()&&
        !resolve(Change(bytes,"geometry.direction_hci","0,0,2")).ok()&&
        !resolve(Change(bytes,"geometry.model","heliocentric-sphere")).ok(),
        "invalid geometry or an obligatory observer outside support was accepted");
    const auto surface=Get(provider->EvaluateEpoch(testTimeS,2));
    const double expectedArea=2*pi*std::pow(Apex(testTimeS)/3.0,2)*1.5;
    Require(std::abs(surface->area.geometricSupportM2/expectedArea-1)<1e-13&&
        surface->vertices.size()==49&&surface->triangles.size()==84&&
        surface->area.acceptedShockM2>0&&surface->area.acceptedShockM2<expectedArea,
        "finite-cap area ledger did not preserve all supported faces");
    Write(out/"preactivation.json",S::SerializeEpochJson(*initially));
    Write(out/"surface.json",S::SerializeEpochJson(*surface));
    Write(out/"surface.csv",S::SerializeSurfaceCsv(*surface));
    std::cout<<std::setprecision(12)<<"[BDAY-C301] PASS observer_s="<<predicted.timeS
        <<" apex_endpoint_s="<<Get(provider->EndpointTimeS())<<" support_area_m2="<<expectedArea<<'\n';

    const auto& x=predicted.geometry.positionM;
    const auto n=predicted.geometry.outwardNormal;
    const double t=predicted.timeS;
    const auto center=C::Vec3{0,0,Apex(t)/1.5};
    // A symmetric finite difference of the implicit sphere signed distance
    // at this fixed HCI position measures -F_t with |grad F| equal to one.
    const auto signedDistance=[&](double time) {
      return C::Norm(x-C::Vec3{0,0,Apex(time)/1.5})-Apex(time)/3.0;
    };
    const double vn=-(signedDistance(t+1.0)-signedDistance(t-1.0))/2.0;
    const auto jump=Get(provider->EvaluateFrontPoint(x,t));
    const C::MhdPrimitiveState upstream={jump.upstream.plasma.massDensityKgM3,
        jump.upstream.plasma.pressurePa,jump.upstream.velocityMPerS,jump.upstream.magneticFieldT};
    const auto& downstream=jump.jump.downstream;
    const double gamma=event->ambient.composition.gammaAdiabatic;
    const double inflow=jump.geometry.normalSpeedMPerS-C::Dot(upstream.velocityMPerS,n);
    const double cf=Fast(upstream,n,gamma);
    const double u2=jump.geometry.normalSpeedMPerS-C::Dot(downstream.velocityMPerS,n);
    const double van2=std::abs(C::Dot(downstream.magneticFieldT,n))/
        std::sqrt(C::Constants::kVacuumPermeabilityHPerM*downstream.massDensityKgM3);
    const auto e1=EnergyFlux(upstream,n,jump.geometry.normalSpeedMPerS,gamma);
    const auto e2=EnergyFlux(downstream,n,jump.geometry.normalSpeedMPerS,gamma);
    const double energyResidual=std::abs((e2-e1)/e1);
    Require(C::Norm(n-C::Unit(x-center))<1e-12&&
        std::abs(vn-jump.geometry.normalSpeedMPerS)<1e-3&&
        std::abs(jump.fastMach-inflow/cf)<1e-11&&inflow>cf&&
        jump.status==S::FrontStatus::SolvedFastShock&&jump.downstreamValid&&
        jump.jump.compressionRatio>1.0&&jump.jump.entropyLogIncrement>0&&
        u2>van2&&u2<Fast(downstream,n,gamma)&&
        std::abs(downstream.massDensityKgM3*u2/(upstream.massDensityKgM3*inflow)-1.0)<1e-11&&
        energyResidual<1e-9,
        "finite-cap normal, plasma-frame characteristic or conservative fast jump disagrees with oracle");
    Require(!provider->RequireCapability(S::VolumeCapability::PhysicalDownstreamVolume).ok(),
        "surface jump was incorrectly advertised as a downstream volume");
    std::cout<<"[BDAY-C302] PASS normal_m_s="<<vn<<" inflow_m_s="<<inflow
        <<" fast_mach="<<jump.fastMach<<" compression="<<jump.jump.compressionRatio
        <<" energy_flux_residual="<<energyResidual<<'\n';

    std::string error;
    Require(R::Configure(deck.string(),&error),error);
    Require(!R::RequireNativeParticleFront().ok(),
        "legacy native particle driver must refuse an unqualified v1.4 injection/boundary");
    Require(R::Prepare(0,&error),error);
    const auto interval=Get(R::CapturePhysicalStep(0,finalS,R::EventIdentity()));
    const double apex=Apex(testTimeS),a=apex/3.0,c=2*a;
    const double z=c+std::sqrt(0.91)*a;
    const auto pair=Get(R::ConnectLine(interval,{{{-0.7*a,0,z}},{{0.7*a,0,z}}},
        testTimeS,positionToleranceM));
    const auto tangent=Get(R::ConnectLine(interval,{{{-0.3*a,0,apex}},{{0.3*a,0,apex}}},
        testTimeS,positionToleranceM));
    const auto leadingOnly=Get(R::ConnectLine(interval,{{{0,0,0.2*apex}},{{0,0,1.05*apex}}},
        testTimeS,positionToleranceM));
    const auto outsideCap=Get(R::ConnectLine(interval,{{{-apex,0,-apex}},{{apex,0,-apex}}},
        testTimeS,positionToleranceM));
    Require(pair.size()==2&&std::abs(pair[0].front.positionM[0]+0.3*a)<positionToleranceM&&
        std::abs(pair[1].front.positionM[0]-0.3*a)<positionToleranceM&&
        tangent.size()==1&&tangent[0].tangent&&leadingOnly.size()==1&&
        std::abs(leadingOnly[0].front.positionM[2]-apex)<positionToleranceM&&outsideCap.empty(),
        "supported segment roots lost a branch or admitted the rear generating sphere");
    const R::GeometryControls controls{0.1,500.0,5e8,30000};
    const auto line=Get(R::BuildInitialLine(interval,{{0,0,65e9}},30e9,31,0,controls));
    const auto early=Get(R::ConnectMaterialLine(interval,line,0,positionToleranceM,controls));
    const auto connected=Get(R::ConnectMaterialLine(interval,line,testTimeS,positionToleranceM,controls));
    const auto late=Get(R::ConnectMaterialLine(interval,line,finalS,positionToleranceM,controls));
    auto moved=line;
    for(auto& point:moved)point=Get(R::MoveVertex(interval,point,0,testTimeS,controls));
    const auto full=Get(R::ConnectLine(interval,moved,testTimeS,positionToleranceM));
    Require(early.empty()&&connected.size()==1&&full.size()==1&&late.empty()&&
        connected[0].front.acceptedShock&&
        connected[0].segment==full[0].segment&&connected[0].fraction==full[0].fraction&&
        std::abs(connected[0].front.positionM[2]-apex)<positionToleranceM&&
        !R::ConnectMaterialLine(interval,line,finalS+1.0,positionToleranceM,controls).ok(),
        "moving-line optimization changed the root or confused connectivity with missing support");
    std::cout<<"[BDAY-C303] PASS branches="<<pair.size()<<" tangent="<<tangent.size()
        <<" material_roots="<<early.size()<<','<<connected.size()<<','<<late.size()
        <<" material_root_m="<<connected[0].arcLengthM<<'\n';
    CheckContinuation(*provider,deck,bytes);
    return 0;
  }catch(const CheckFailure& error) {
    std::cerr<<"finite-cap criterion failed: "<<error.what()<<'\n';
    return 1;
  }catch(const std::exception& error) {
    std::cerr<<"finite-cap infrastructure error: "<<error.what()<<'\n';
    return 2;
  }
}
