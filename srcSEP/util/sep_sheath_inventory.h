#ifndef SRCSEP_UTIL_SEP_SHEATH_INVENTORY_H
#define SRCSEP_UTIL_SEP_SHEATH_INVENTORY_H

#include "../adapters/reduced_shock_background_adapter.h"
#include <optional>
#include <vector>

namespace SEP { namespace ReducedShock {

// Permanent narrow, frozen-in tube label at one event. Surfaces and volume
// must refer to the same tube even when it is disconnected from an observer.
// Conservation of the flux magnitude is an assumption of this audit.
struct SheathTubeIdentity {
  std::string event, label;
  double fluxWb=0;
};

struct SheathSweepPoint {
  // Quadrature weights [s] cover one continuous, supported time interval.
  // The caller must classify topology on the tube before supplying a point.
  FrontSample shock;
  double weightS=0;
  unsigned connectedFastCuts=0;
};

struct SheathSweep {
  SheathTubeIdentity tube;
  std::string provenance;
  double beginS=0,endS=0;
  std::vector<SheathSweepPoint> points;
};

struct SheathMassCell {
  // Positive field-line arclength [m] from contact toward shock. Density
  // and absolute field are the declared constant cell reconstruction, not
  // interpolated from another owner by the controller.
  double leftArcM=0,rightArcM=0,massDensityKgM3=0,fieldMagnitudeT=0;
};

struct SheathMassProfile {
  SheathTubeIdentity tube;
  std::string provenance;
  double epochS=0,contactArcM=0,shockArcM=0;
  // Complete contiguous partition of the in-volume path, including end
  // pieces when a physical surface cuts an existing reconstruction cell.
  std::vector<SheathMassCell> cells;
};

struct SheathMassAnchor {
  SheathTubeIdentity tube;
  std::string provenance;
  double epochS=0;
  // An absent prehistory differs from known zero at shock formation.
  std::optional<double> massKgPerWb;
};

struct SheathMassBoundary {
  SheathTubeIdentity tube;
  std::string provenance;
  double beginS=0,endS=0;
  // Positive out of sheath, negative into sheath. Includes flux relative
  // to any moving cut not accounted by the shock sweep.
  std::optional<double> outwardKgPerWb;
};

struct SheathMassAudit {
  double initialKgPerWb=0,sweptKgPerWb=0,outwardKgPerWb=0;
  double expectedKgPerWb=0,volumeKgPerWb=0,residualKgPerWb=0;
  double relativeResidual=0,minimumMeasuredNormalCosine=0;
  bool withinTolerance=false;
};

// Diagnostic only. Reject malformed or unsupported operands. An evaluated
// physical mismatch remains visible as a successful calculation with
// withinTolerance=false. This routine never fits a depth or a density, and
// a closed mass ledger does not supply downstream momentum or energy closure.
Core::Result<SheathMassAudit> AuditSheathMass(
    const SheathMassAnchor&,const SheathSweep&,const SheathMassBoundary&,
    const SheathMassProfile&,double minimumNormalCosine,double relativeTolerance);

} }  // namespace SEP::ReducedShock
#endif
