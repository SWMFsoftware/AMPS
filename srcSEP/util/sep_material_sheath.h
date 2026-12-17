#ifndef SRCSEP_UTIL_SEP_MATERIAL_SHEATH_H
#define SRCSEP_UTIL_SEP_MATERIAL_SHEATH_H

#include "../adapters/reduced_shock_background_adapter.h"

namespace SEP { namespace ReducedShock {

// Prescribed affine deformation in HCI around a ballistic downstream
// parcel. The stretching axes are the birth shock normal and its transverse
// plane. Rates [1/s] and their time support are external modelling inputs.
// This is a local kinematic closure, with no force balance or ejecta model.
struct SheathExpansion {
  double normalRatePerS=0, transverseRatePerS=0, validThroughS=0;
  double gamma=0, jumpRelativeTolerance=0;
  std::string inputIdentity;
};

// Independent local contact and outer surface constraints, with no
// scaling of the contact distance from the current shock radius. Both
// HCI planes have the same oriented normal as the admitted parcel. Only
// centres inside their slab, the radial range and the finite lateral patch
// are supported. This contract grades a point state, not cell coverage.
struct SheathSupport {
  std::string eventIdentity, inputIdentity;
  double epochS=0;
  Position frontM{},contactM{};
  double lateralRadiusM=0, innerRadiusM=0, outerRadiusM=0;
};

struct SheathParcelState {
  Position centerM{}, velocityMPerS{}, magneticFieldT{};
  double protonDensityPerM3=0, massDensityKgM3=0, pressurePa=0;
  double volumeM3=0, perpendicularAreaM2=0, divergencePerS=0;
  double jacobian=0, epochS=0;
};

// Birth label is the event, HCI crossing position and elapsed epoch of the
// supplied jump. An independently assigned reference volume [m^3] and tube
// flux [Wb] stay attached to that parcel. The evaluator neither creates
// new parcels nor fills gaps in downstream support.
class MaterialSheathParcel {
 public:
  static Core::Result<MaterialSheathParcel> Admit(
      const FrontSample& birth, const SheathExpansion&, double birthVolumeM3,
      double tubeFluxWb);
  Core::Result<SheathParcelState> Evaluate(const SheathSupport&) const;

 private:
  FrontSample birth_;
  SheathExpansion expansion_;
  double volumeM3_=0, fluxWb_=0;
};

} }  // namespace SEP::ReducedShock
#endif
