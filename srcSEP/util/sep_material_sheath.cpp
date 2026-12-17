#include "sep_material_sheath.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace ReducedShock {
namespace {
using Core::StatusCode;
double Dot(const Position& a,const Position& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
double Norm(const Position& a) {return std::hypot(a[0],a[1],a[2]);}
Position Subtract(const Position& a,const Position& b) {
  return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
bool Finite(const Position& a) {
  return std::all_of(a.begin(),a.end(),[](double v){return std::isfinite(v);});
}
bool Positive(double x) {return std::isfinite(x)&&x>0;}
}

Core::Result<MaterialSheathParcel> MaterialSheathParcel::Admit(
    const FrontSample& birth,const SheathExpansion& expansion,double volume,double flux) {
  using Return=Core::Result<MaterialSheathParcel>;
  // A failed, grazing or unsupported RH evaluation cannot supply birth
  // primitives. Mixing another provider's upstream state would invalidate
  // both conserved normal fluxes at the admission surface.
  if(!birth.acceptedShock||!birth.downstreamValid||!birth.upstreamValid||birth.supportEdge||
     birth.eventIdentity.empty()||birth.upstream.eventIdentity!=birth.eventIdentity||
     birth.upstream.epochS!=birth.epochS||birth.upstream.generation!=birth.generation)
    return Return::Failure(StatusCode::UnsupportedCapability,"sheath birth requires a supported fast jump");
  if(!std::isfinite(birth.epochS)||!std::isfinite(expansion.validThroughS)||
     !(expansion.validThroughS>birth.epochS)||expansion.inputIdentity.empty()||
     !std::isfinite(expansion.gamma)||expansion.gamma<=1||
     !Positive(expansion.jumpRelativeTolerance)||expansion.jumpRelativeTolerance>=1||
     !Positive(volume)||!Positive(flux))
    return Return::Failure(StatusCode::InvalidConfiguration,"invalid sheath expansion or parcel measure");

  const double age=expansion.validThroughS-birth.epochS;
  // Stretch ratios are linear in age and start at 1. Positivity at
  // the support end therefore excludes an earlier fold or singularity.
  if(!Positive(1+age*expansion.normalRatePerS)||!Positive(1+age*expansion.transverseRatePerS))
    return Return::Failure(StatusCode::OutOfDomain,"sheath stretch folds over its declared support");
  const auto& n=birth.outwardNormal;
  const auto& u=birth.upstream;
  if(!Positive(Norm(birth.positionM))||std::abs(Norm(n)-1)>1e-12||!Finite(n)||
     !Finite(u.velocityMPerS)||!Finite(birth.downstreamVelocityMPerS)||
     !Positive(birth.normalSpeedMPerS)||!Positive(Norm(u.magneticFieldT))||
     !Positive(Norm(birth.downstreamMagneticFieldT))||
     !Positive(u.massDensityKgM3)||!Positive(u.protonNumberDensityM3)||
     !Positive(birth.downstreamMassDensityKgM3)||!Positive(birth.downstreamPressurePa)||
     !std::isfinite(birth.compressionRatio)||birth.compressionRatio<=1)
    return Return::Failure(StatusCode::InvalidState,"invalid sheath birth primitives");

  // In the frame of the advancing surface, inflows are positive when
  // plasma travels toward the interior. Compare mass flux [kg/m^2/s] and
  // normal field [T]. Scale the latter by total field for perpendicular
  // shocks where its exact normal component may vanish on both sides.
  const double w1=birth.normalSpeedMPerS-Dot(u.velocityMPerS,n);
  const double w2=birth.normalSpeedMPerS-Dot(birth.downstreamVelocityMPerS,n);
  const double m1=w1*u.massDensityKgM3,m2=w2*birth.downstreamMassDensityKgM3;
  const double tol=expansion.jumpRelativeTolerance;
  if(!Positive(m1)||!Positive(m2)||std::abs(m1-m2)>tol*std::max(m1,m2)||
     std::abs(Dot(Subtract(u.magneticFieldT,birth.downstreamMagneticFieldT),n))>
        tol*std::max(Norm(u.magneticFieldT),Norm(birth.downstreamMagneticFieldT))||
     std::abs(birth.downstreamMassDensityKgM3/u.massDensityKgM3-birth.compressionRatio)>
        tol*birth.compressionRatio)
    return Return::Failure(StatusCode::InvalidState,"sheath birth violates the jump flux contract");
  MaterialSheathParcel parcel;
  parcel.birth_=birth;
  parcel.expansion_=expansion;
  parcel.volumeM3_=volume;
  parcel.fluxWb_=flux;
  return Return::Success(std::move(parcel));
}

Core::Result<SheathParcelState> MaterialSheathParcel::Evaluate(const SheathSupport& s) const {
  using Return=Core::Result<SheathParcelState>;
  const double age=s.epochS-birth_.epochS;
  if(!Positive(volumeM3_)||s.eventIdentity!=birth_.eventIdentity||s.inputIdentity.empty()||
     !std::isfinite(age)||age<0||s.epochS>expansion_.validThroughS||
     !Positive(s.lateralRadiusM)||!Positive(s.innerRadiusM)||
     !Positive(s.outerRadiusM)||s.outerRadiusM<=s.innerRadiusM||
     !Positive(Norm(s.frontM))||!Positive(Norm(s.contactM)))
    return Return::Failure(StatusCode::OutOfDomain,"sheath state lacks supported contact, epoch or event identity");
  const auto& n=birth_.outwardNormal;
  const double depth=Dot(Subtract(s.frontM,s.contactM),n);
  SheathParcelState state;
  state.epochS=s.epochS;
  state.velocityMPerS=birth_.downstreamVelocityMPerS;
  for(int i=0;i<3;++i)state.centerM[i]=birth_.positionM[i]+age*state.velocityMPerS[i];
  const double r=Norm(state.centerM);
  auto delta=Subtract(s.frontM,state.centerM);
  const double x=Dot(delta,n);
  for(int i=0;i<3;++i)delta[i]-=x*n[i];
  // Allow only floating-point position roundoff at the shock plane
  // (newborn parcels). Contact and unsupported exterior are explicit.
  const double roundoff=32*std::numeric_limits<double>::epsilon()*Norm(s.frontM);
  if(!Positive(depth)||!std::isfinite(r)||r<s.innerRadiusM||r>s.outerRadiusM||
     !std::isfinite(x)||x<-roundoff||x>=depth||!(Norm(delta)<=s.lateralRadiusM))
    return Return::Failure(StatusCode::OutOfDomain,"parcel centre left the independently supported sheath");

  const double a=1+age*expansion_.normalRatePerS;
  const double b=1+age*expansion_.transverseRatePerS;
  const double J=a*b*b;
  if(!Positive(J))return Return::Failure(StatusCode::NumericalFailure,"unrepresentable material Jacobian");
  // F = a nn^T + b (I-nn^T). The Cauchy solution B=F B_birth/J
  // conserves flux through the deformed material surface. Mass and
  // adiabatic gas entropy are invariants of the same physical volume.
  // The pressure is total thermal pressure and takes no shock heating
  // after birth. div(U)=d(log J)/dt excludes the discontinuous jump.
  const auto& B=birth_.downstreamMagneticFieldT;
  const double Bn=Dot(B,n);
  for(int i=0;i<3;++i)state.magneticFieldT[i]=(b*B[i]+(a-b)*Bn*n[i])/J;
  state.jacobian=J;
  state.volumeM3=volumeM3_*J;
  state.massDensityKgM3=birth_.downstreamMassDensityKgM3/J;
  // The single-fluid jump compresses all advected species by the same
  // ratio. This parcel carries proton number without ion fractionation.
  state.protonDensityPerM3=birth_.upstream.protonNumberDensityM3*birth_.compressionRatio/J;
  state.pressurePa=birth_.downstreamPressurePa*std::pow(J,-expansion_.gamma);
  state.perpendicularAreaM2=fluxWb_/Norm(state.magneticFieldT);
  state.divergencePerS=expansion_.normalRatePerS/a+2*expansion_.transverseRatePerS/b;
  if(!Positive(state.volumeM3)||!Positive(state.massDensityKgM3)||
     !Positive(state.protonDensityPerM3)||!Positive(state.pressurePa)||
     !Positive(Norm(state.magneticFieldT))||!Positive(state.perpendicularAreaM2)||
     !std::isfinite(state.divergencePerS))
    return Return::Failure(StatusCode::NumericalFailure,"unrepresentable material sheath state");
  return Return::Success(state);
}

} }  // namespace SEP::ReducedShock
