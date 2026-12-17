#ifndef SRCSEP_UTIL_SEP_CORONAL_TRANSPORT_H
#define SRCSEP_UTIL_SEP_CORONAL_TRANSPORT_H

#include "sep_reduced_geometry.h"
#include "sep_coronal_cme/matched_shock_transport.h"
#include <optional>

namespace SEP { namespace ReducedShock {

// Physical HCI face positions [m], in solar-to-exterior order. The two end
// vertices start at the requested caps (within radialToleranceM) and are
// material surfaces after the first advance.
Core::Result<std::vector<Position>> TraceCoronalTube(
    const IntervalView&, const Position& observerM, double innerRadiusM,
    double outerRadiusM, double epochS, const GeometryControls&,
    double maxFractionalArc, double radialToleranceM, std::size_t maxVertices);

struct CoronalTubeGeometry {
  std::vector<Position> facesM;
  std::vector<double> arcM, areaM2, volumeM3;
};

// This consumer is for smooth, prescribed, open wind. The caller owns
// admitting a smooth interval, binding the tube [Wb] to its field line
// and supplying a positive kappa_parallel [m^2/s] per momentum bin.
// Use the same coefficient closure on each side of the source surface.
// There is no interpolation of imported gaps or inactive/active jumps.
using ParallelDiffusion = std::function<Core::Result<double>(
    const Position&, const AmbientSample&, std::size_t momentumBin)>;
struct CoronalRezoneLedger {
  double epochS=0;
  std::size_t oldCells=0,newCells=0;
  // Each new chord volume versus its old-volume overlap on the same tube.
  // Momentum bins are fixed at the rezone, so conserving number in each
  // bin also conserves its represented kinetic energy.
  double maximumCellVolumeChangeRelative=0;
  double numberBalanceRelative=0;
};
struct CoronalTubeAdvance {
  CoronalTubeGeometry departure, arrival;
  CoronalCME::ShockTubeMetric metric;
  CoronalCME::TubeShockUpdate particles;
  std::optional<CoronalRezoneLedger> rezone;
  // When the input mesh changed, this is the accepted bin-integrated
  // density [m^-3] on the returned departure mesh. It supplies the state
  // for subsequent spatial or observer reconstruction at that epoch.
  std::vector<double> rezonedDepartureDensityPerM3;
};
enum class OuterTubeEnd { Absorbing, ZeroGradient };
enum class CoronalConnectionKind { NoSurface, NoIntersection, Unresolved, Subfast, Fast };
struct CoronalConnection {
  CoronalConnectionKind kind=CoronalConnectionKind::Unresolved;
  std::vector<Connection> hits;
};

// Inspect the named material line, not the line most recently traced through
// a spacecraft. This is an instantaneous classification on the captured HCI
// geometry. The caller still locates and splits any time at which it changes.
// Provider/numerical errors propagate and never become a physical no-hit.
Core::Result<CoronalConnection> InspectCoronalConnection(
    const IntervalView&, const std::vector<Position>& departureFacesM,
    double epochS, double intersectionToleranceM, const GeometryControls&);

// Both radii zero selects material ends. Positive radii anchor the ends
// throughout a sequence of steps. Departure and new end positions must
// match these same declared radii to the geometry position tolerance.
struct FixedCoronalCaps { double solarRadiusM=0,outerRadiusM=0; };
// Rebuild a fixed-cap mesh on its original magnetic tube at the departure
// epoch when the wind displacement bound can place a face at a cap.
// Supply ordered radial targets [m] including both exact declared radii.
// The explicit relative limit bounds changes in numerical volume caused
// by retracing the curved path and using new chords. A failed rezone or
// physical advance leaves the caller's accepted state unchanged.
struct FixedCoronalRezone {
  std::vector<double> referenceFaceRadiiM;
  double maximumCellVolumeChangeRelative=0;
};
Core::Result<CoronalTubeAdvance> AdvanceSmoothCoronalTube(
    const IntervalView&, const std::vector<Position>& departureFacesM,
    const GeometryControls&, double fluxWb, const std::vector<double>& momentumFacesSI,
    const std::vector<double>& densitiesPerM3, const ParallelDiffusion&,
    OuterTubeEnd outerEnd, FixedCoronalCaps caps={}, const FixedCoronalRezone* rezone=nullptr);

// Common-prefix state for the source-free finite-volume branch. The faces
// retain the material tube's identity and density in the stored momentum
// bins. Times are in the captured event's physical clock. This small record
// does not own a native particle buffer or a detector's exposure accumulator.
struct PassiveCoronalState {
  std::string eventIdentity;
  double epochS=0, fluxWb=0;
  std::vector<Position> facesM;
  std::vector<double> momentumFacesSI, densityPerM3;
};
struct PassiveCoronalCandidate {
  PassiveCoronalState arrival;
  CoronalCME::PlanarShockBalance balance;
  std::optional<CoronalRezoneLedger> rezone;
};

// Explicit passive intervention. The shared smooth Parker operator omits
// shock work, sources and the shock scattering layer. Bind the checkpoint
// to the captured provider before doing any coefficient queries. The caller
// can publish the detached candidate after its own ledger and MPI agreement.
Core::Result<PassiveCoronalCandidate> StagePassiveCoronalStep(
    const IntervalView&, const PassiveCoronalState&, const GeometryControls&,
    const ParallelDiffusion&, OuterTubeEnd, FixedCoronalCaps caps={},
    const FixedCoronalRezone* rezone=nullptr);

} }  // namespace SEP::ReducedShock
#endif
