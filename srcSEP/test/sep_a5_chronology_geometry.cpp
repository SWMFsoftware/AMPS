#include "sep_a5_chronology_geometry.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
using Transport::Status;
Status Bad(const char* reason) { return Status::Error(Transport::StatusCode::InvalidArgument,reason); }
bool Near(long double x,long double y) {
  return std::fabs(x-y)<=64*std::numeric_limits<double>::epsilon()*(std::fabs(x)+std::fabs(y));
}
MT::AffineSample Sample(const TubeDeck& d,double t) {
  MT::AffineSample s; s.timeS=t;
  auto& f=s.deformation.gradient;
  auto& v=s.deformation.ratePerS;
  f[0]=f[4]=f[8]=1; s.deformation.declaredJacobian=1;
  if (d.flow==MaterialFlow::PerpendicularExpansion) {
    f[4]=f[8]=std::exp(d.ratePerS*t);
    v[4]=v[8]=d.ratePerS*f[4];
    s.deformation.declaredJacobian=std::exp(2*d.ratePerS*t);
  } else if (d.flow==MaterialFlow::IncompressibleExtension) {
    f[0]=1+d.ratePerS*t; f[4]=1/f[0];
    v[0]=d.ratePerS; v[4]=-d.ratePerS*f[4]*f[4];
  }
  return s;
}
MT::IntervalInput Quadrature(const TubeDeck& d,double t,double end,double referenceVolume) {
  MT::IntervalInput in; in.capability=MT::MapCapability::GlobalAffine;
  in.initial=Sample(d,t); in.final=Sample(d,end);
  in.operationProvenance="A5 material fixture: fixed-origin affine F, plasma seconds";
  in.budget.declared=true; in.budget.provenance="four-node Gauss remainder plus 16 binary64 ulps; static map exact";
  const double dt=end-t,mid=t+dt/2;
  if(d.flow==MaterialFlow::Static) {
    MT::TimeQuadraturePoint q; q.weightS=dt; q.sample=Sample(d,mid); in.quadrature.push_back(q);
    return in;
  }
  const double nodes[]={-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526};
  const double weights[]={0.34785484513745385,0.6521451548625461,0.6521451548625461,0.34785484513745385};
  for (int i=0;i<4;++i) {
    MT::TimeQuadraturePoint q; q.weightS=dt*weights[i]/2; q.sample=Sample(d,mid+dt*nodes[i]/2); in.quadrature.push_back(q);
  }
  // GL4: |integral f-Q4| <= dt^9 (4!)^4/(9 (8!)^3) max |f^(8)|.
  // For P, f = H exp(Ht) or V0*2H exp(2Ht). For X the only
  // non-polynomial Fdot is -a/(1+at)^2; total volume is exactly fixed.
  const long double g=std::pow(static_cast<long double>(dt),9)*std::pow(24.L,4)/(9*std::pow(40320.L,3));
  const long double h=std::fabs(d.ratePerS);
  const long double eps=std::numeric_limits<double>::epsilon();
  if(d.flow==MaterialFlow::PerpendicularExpansion) {
    const long double e=std::max(in.initial.deformation.gradient[4],in.final.deformation.gradient[4]);
    in.budget.deformation=static_cast<double>(g*std::pow(h,9)*e+16*eps*e);
    in.budget.volumeM3=static_cast<double>(referenceVolume*e*e*(g*std::pow(2*h,9)+16*eps));
  } else {
    const long double low=std::min(in.initial.deformation.gradient[0],in.final.deformation.gradient[0]);
    in.budget.deformation=static_cast<double>(g*362880*std::pow(h,9)/std::pow(low,10)+16*eps/low);
    in.budget.volumeM3=static_cast<double>(16*eps*referenceVolume);
  }
  return in;
}
MT::ReferenceCell Reference(const PW::Cell& cell,double left,double right) {
  MT::ReferenceCell r;
  r.fieldLine=cell.fieldLine; r.segment=cell.segment; r.volumeM3=cell.volumeM3;
  r.materialMassKg=cell.massDensityKgM3*cell.volumeM3;
  r.identity="A5 affine reference "+std::to_string(cell.segment);
  r.provenance="Declared cap positions and transverse face moments at zero epoch";
  const double area=cell.volumeM3/(right-left);
  MT::ReferenceFace a,b,c; a.id=0; b.id=1; c.id=2;
  a.role=MT::FaceRole::LowerCap; b.role=MT::FaceRole::UpperCap; c.role=MT::FaceRole::Lateral;
  a.orientedAreaM2[0]=-area; b.orientedAreaM2[0]=area;
  a.firstMomentM3[0]=-left*area; b.firstMomentM3[0]=right*area;
  c.firstMomentM3[4]=c.firstMomentM3[8]=cell.volumeM3;
  a.magneticFluxWb=-cell.meanMagneticFieldT*area; b.magneticFluxWb=-a.magneticFluxWb;
  r.faces={a,b,c}; return r;
}
}
GeometryStage PrepareGeometry(const TubeDeck& d,const PW::Snapshot& origin,const PW::Snapshot& before,double end) {
  GeometryStage r; const double t=before.epochS,dt=end-t;
  if(origin.epochS!=0||before.cells.empty()||before.cells.size()!=origin.cells.size()||
     d.faceLabelsM.size()!=before.cells.size()+1||!(dt>0)||!std::isfinite(end)||!std::isfinite(d.ratePerS)||
     (d.flow==MaterialFlow::Static&&d.ratePerS!=0)||(d.spectralOnly&&d.flow!=MaterialFlow::PerpendicularExpansion)||
     (d.flow!=MaterialFlow::Static&&d.flow!=MaterialFlow::PerpendicularExpansion&&d.flow!=MaterialFlow::IncompressibleExtension)||
     (d.flow==MaterialFlow::IncompressibleExtension&&std::min(1+d.ratePerS*t,1+d.ratePerS*end)<=0)) {
    r.status=Bad("invalid A5 origin, interval, material flow or face count");return r;
  }
  r.tube.fieldLine=before.cells.front().fieldLine;
  for(std::size_t j=0;j<before.cells.size();++j) {
    const auto& c=origin.cells[j]; const auto& b=before.cells[j];
    const double x0=d.faceLabelsM[j],x1=d.faceLabelsM[j+1];
    if(!std::isfinite(x0)||!std::isfinite(x1)||!(x1>x0)||c.fieldLine!=r.tube.fieldLine||
       b.fieldLine!=c.fieldLine||c.segment!=j||b.segment!=j) {
      r.status=Bad("A5 reference requires one contiguous ordered tube");return r;
    }
    const auto ref=Reference(c,x0,x1);
    const auto quadrature=Quadrature(d,t,end,c.volumeM3);
    const auto map=MT::PrepareAffineInterval(ref,quadrature);
    if(!map.status.ok()){r.status=map.status;return r;}
    r.geometry.push_back(map.candidate);
    const auto& g=*map.candidate;
    const auto& fi=quadrature.initial.deformation; const auto& ff=quadrature.final.deformation;
    // Cauchy: Bx=Bx0 Fxx/J. Mass: rho=rho0/J. Flux: B A=B0 A0.
    const double area0=ref.faces[1].orientedAreaM2[0],bi=c.meanMagneticFieldT*fi.gradient[0]/fi.declaredJacobian;
    const double bf=c.meanMagneticFieldT*ff.gradient[0]/ff.declaredJacobian;
    if(!Near(b.meanMagneticFieldT,bi)||!Near(b.volumeM3,g.initialVolumeM3)||
       !Near(b.massDensityKgM3,g.initialMeanDensityKgM3)||
       !Near(g.finalVolumeM3*g.finalMeanDensityKgM3,ref.materialMassKg)||
       !Near(bf*g.faces[1].finalAreaM2[0],c.meanMagneticFieldT*area0)) {
      r.status=Bad("affine endpoint does not match the staged background/flux/mass");return r;
    }
    const bool p=d.flow==MaterialFlow::PerpendicularExpansion;
    const bool x=d.flow==MaterialFlow::IncompressibleExtension;
    const double strain=x?std::log1p(d.ratePerS*dt/fi.gradient[0]):0;
    WKB::CellInterval ci;ci.initialMagneticFieldT[0]=bi;ci.finalMagneticFieldT[0]=bf;
    ci.finalVolumeM3=g.finalVolumeM3;ci.finalMassDensityKgM3=g.finalMeanDensityKgM3;
    ci.initialCellMassKg=ci.finalCellMassKg=g.materialMassKg;
    ci.integratedVelocityGradient[0]=strain;ci.integratedVelocityGradient[4]=p?d.ratePerS*dt:-strain;
    ci.integratedVelocityGradient[8]=p?d.ratePerS*dt:0;
    ci.lateralGridSweptVolumeM3=g.lateralSweptVolumeM3;ci.finalDomain=b.domain;
    ci.inputsKnown=ci.fixedFieldDirectionKnown=ci.lateralTubeMaterialKnown=true;
    r.tube.cells.push_back(ci);
    for(int s=0;s<2;++s) {
      const double label=s?x1:x0;
      WKB::FaceInterval face;
      face.initialNormal[0]=face.finalNormal[0]=1;
      face.initialAreaM2=std::fabs(g.faces[s].initialAreaM2[0]);face.finalAreaM2=std::fabs(g.faces[s].finalAreaM2[0]);
      face.initialMagneticFieldT[0]=bi;face.finalMagneticFieldT[0]=bf;
      face.initialMassDensityKgM3=g.initialMeanDensityKgM3;face.finalMassDensityKgM3=g.finalMeanDensityKgM3;
      face.initialPlasmaVelocityMPerS[0]=face.initialGridVelocityMPerS[0]=fi.ratePerS[0]*label;
      face.finalPlasmaVelocityMPerS[0]=face.finalGridVelocityMPerS[0]=ff.ratePerS[0]*label;
      face.plasmaSweptVolumeM3=face.gridSweptVolumeM3=(s?1:-1)*g.faces[s].outwardGridSweptVolumeM3;
      // A*vA is A0*vA0 exp(Ht) for P, and constant for X/S.
      // Integrate A(t) against elapsed time independently of cap/grid sweeps.
      const double h=d.ratePerS;
      face.alfvenSweptVolumeM3=area0*c.alfvenSpeedMPerS*(p&&h!=0?fi.gradient[4]*std::expm1(h*dt)/h:dt);
      face.signedAreaTimeM2S=area0*(p&&h!=0?fi.declaredJacobian*std::expm1(2*h*dt)/(2*h):
                                   x&&h!=0?strain/h:dt);
      face.integralsKnown=face.noCharacteristicReversalKnown=true;
      if(j>0&&s==0) {
        const auto& shared=r.tube.faces.back();
        if(!Near(shared.initialAreaM2,face.initialAreaM2)||!Near(shared.finalAreaM2,face.finalAreaM2)||
           !Near(shared.initialMagneticFieldT[0],bi)||!Near(shared.initialMassDensityKgM3,face.initialMassDensityKgM3)) {
          r.status=Bad("the A5 analytic tube requires continuous face area and background");return r;
        }
      } else r.tube.faces.push_back(face);
    }
  }
  r.status=Status::Ok();return r;
}
} } } }
