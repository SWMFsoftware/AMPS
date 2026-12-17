#include "sep_sheath_inventory.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace ReducedShock {
namespace {
using Core::StatusCode;

bool Positive(double value) { return std::isfinite(value)&&value>0; }

double Dot(const Position& left,const Position& right) {
  return left[0]*right[0]+left[1]*right[1]+left[2]*right[2];
}

double Magnitude(const Position& vector) {
  return std::hypot(vector[0],vector[1],vector[2]);
}

bool SameTube(const SheathTubeIdentity& left,const SheathTubeIdentity& right) {
  return left.event==right.event&&left.label==right.label&&left.fluxWb==right.fluxWb;
}
}  // namespace

Core::Result<SheathMassAudit> AuditSheathMass(
    const SheathMassAnchor& anchor,const SheathSweep& sweep,
    const SheathMassBoundary& boundary,const SheathMassProfile& volume,
    double minimumNormalCosine,double relativeTolerance) {
  using Result=Core::Result<SheathMassAudit>;
  const auto& tube=sweep.tube;
  if(tube.event.empty()||tube.label.empty()||!Positive(tube.fluxWb)||
     !SameTube(tube,anchor.tube)||!SameTube(tube,boundary.tube)||!SameTube(tube,volume.tube))
    return Result::Failure(StatusCode::DataIntegrityFailure,
        "sheath audit operands disagree on event or conserved magnetic tube");
  if(anchor.provenance.empty()||sweep.provenance.empty()||boundary.provenance.empty()||
     volume.provenance.empty()||!anchor.massKgPerWb||!boundary.outwardKgPerWb)
    return Result::Failure(StatusCode::UnsupportedCapability,
        "sheath audit requires explicit initial mass, moving-cut losses and provenance");
  const double duration=sweep.endS-sweep.beginS;
  if(!std::isfinite(sweep.beginS)||!std::isfinite(sweep.endS)||!Positive(duration)||
     anchor.epochS!=sweep.beginS||boundary.beginS!=sweep.beginS||boundary.endS!=sweep.endS||
     volume.epochS!=sweep.endS||!std::isfinite(*anchor.massKgPerWb)||*anchor.massKgPerWb<0||
     !std::isfinite(*boundary.outwardKgPerWb)||!(minimumNormalCosine>0&&minimumNormalCosine<=1)||
     !(relativeTolerance>0&&relativeTolerance<1))
    return Result::Failure(StatusCode::InvalidConfiguration,
        "invalid sheath audit units, tolerance or interval binding");

  long double swept=0,totalWeight=0;
  double previousEpoch=sweep.beginS, minimumMeasuredCosine=1;
  for(const auto& point:sweep.points) {
    const auto& shock=point.shock;
    const auto& plasma=shock.upstream;
    if(!Positive(point.weightS)||!std::isfinite(shock.epochS)||
       shock.epochS<previousEpoch||shock.epochS>sweep.endS)
      return Result::Failure(StatusCode::InvalidConfiguration,
          "shock sweep has invalid or unordered time nodes or weights");
    if(!shock.acceptedShock||!shock.upstreamValid||!shock.downstreamValid||
       shock.supportEdge||point.connectedFastCuts!=1)
      return Result::Failure(StatusCode::UnsupportedCapability,
          "shock sweep requires one supported regular fast intersection");
    if(shock.eventIdentity!=tube.event||plasma.eventIdentity!=tube.event||
       plasma.epochS!=shock.epochS||plasma.generation!=shock.generation)
      return Result::Failure(StatusCode::DataIntegrityFailure,
          "shock sweep mixed provider epochs, events or generations");
    const double normalNorm=Magnitude(shock.outwardNormal);
    const double field=Magnitude(plasma.magneticFieldT);
    const double normalField=std::abs(Dot(plasma.magneticFieldT,shock.outwardNormal));
    const double w1=shock.normalSpeedMPerS-Dot(plasma.velocityMPerS,shock.outwardNormal);
    if(!std::isfinite(normalNorm)||std::abs(normalNorm-1)>1e-12||
       !Positive(field)||!Positive(w1)||!Positive(plasma.massDensityKgM3))
      return Result::Failure(StatusCode::InvalidState,
          "shock sweep requires a unit normal, incoming flow, mass density and IMF");
    const double cosine=normalField/field;
    if(!(cosine>=minimumNormalCosine))
      return Result::Failure(StatusCode::UnsupportedCapability,
          "grazing shock needs an independently resolved finite overlap");
    minimumMeasuredCosine=std::min(minimumMeasuredCosine,cosine);
    // Positive upstream inflow through Phi/|B_n|, divided by Phi.
    // Using shock-frame inflow is essential when the ambient flow moves.
    swept+=static_cast<long double>(plasma.massDensityKgM3)*w1*point.weightS/normalField;
    totalWeight+=point.weightS;
    previousEpoch=shock.epochS;
  }
  // This checks numerical normalization of the quadrature, alongside the
  // caller's independent continuity of the shock and volume support.
  const double weightTolerance=32*std::numeric_limits<double>::epsilon()*duration;
  if(sweep.points.empty()||std::abs(totalWeight-duration)>weightTolerance)
    return Result::Failure(StatusCode::UnsupportedCapability,
        "shock sweep weights do not cover the full interval");

  long double integrated=0;
  double arc=volume.contactArcM;
  if(!std::isfinite(arc)||!std::isfinite(volume.shockArcM)||!(volume.shockArcM>arc))
    return Result::Failure(StatusCode::InvalidConfiguration,
        "sheath volume needs distinct ordered contact and shock cuts");
  for(const auto& cell:volume.cells) {
    if(cell.leftArcM!=arc||!std::isfinite(cell.rightArcM)||
       !(cell.rightArcM>cell.leftArcM)||cell.rightArcM>volume.shockArcM||
       !Positive(cell.massDensityKgM3)||!Positive(cell.fieldMagnitudeT))
      return Result::Failure(StatusCode::UnsupportedCapability,
          "sheath volume has a gap, overlapping cell or missing plasma");
    // A_perp=Phi/|B|, so each constant-state cell represents rho*dell/|B|.
    integrated+=static_cast<long double>(cell.massDensityKgM3)*
        (static_cast<long double>(cell.rightArcM)-cell.leftArcM)/cell.fieldMagnitudeT;
    arc=cell.rightArcM;
  }
  if(arc!=volume.shockArcM)
    return Result::Failure(StatusCode::UnsupportedCapability,
        "sheath volume does not reach its independently prescribed shock cut");

  const long double predicted=*anchor.massKgPerWb+swept-*boundary.outwardKgPerWb;
  const long double residual=integrated-predicted;
  SheathMassAudit result;
  result.initialKgPerWb=*anchor.massKgPerWb;
  result.sweptKgPerWb=static_cast<double>(swept);
  result.outwardKgPerWb=*boundary.outwardKgPerWb;
  result.expectedKgPerWb=static_cast<double>(predicted);
  result.volumeKgPerWb=static_cast<double>(integrated);
  result.residualKgPerWb=static_cast<double>(residual);
  if(!Positive(result.volumeKgPerWb)||!std::isfinite(result.expectedKgPerWb)||
     !std::isfinite(result.sweptKgPerWb)||!std::isfinite(result.residualKgPerWb))
    return Result::Failure(StatusCode::NumericalFailure,
        "sheath mass inventory is not representable [kg/Wb]");
  // Both inventories enter the symmetric relative reporting scale. A
  // nonpositive prediction from excessive assigned losses cannot pass.
  result.relativeResidual=static_cast<double>(std::abs(residual)/
      std::max(integrated,std::abs(predicted)));
  result.minimumMeasuredNormalCosine=minimumMeasuredCosine;
  result.withinTolerance=predicted>0&&result.relativeResidual<=relativeTolerance;
  return Result::Success(result);
}

} }  // namespace SEP::ReducedShock
