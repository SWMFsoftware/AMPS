#ifndef SEP_CORONAL_CME_MATCHED_SHOCK_TRANSPORT_H
#define SEP_CORONAL_CME_MATCHED_SHOCK_TRANSPORT_H

#include "sep_status.h"

#include <cstddef>
#include <vector>

namespace SEP { namespace CoronalCME {

// Finite-volume transport of pitch-averaged protons in a planar flux tube.
// Positive x points downstream in the shock frame, with the jump at x=0.
// The patch area is constant. Momentum is measured in the local plasma frame.
// Faces are strictly ordered, with x=0 in the interior of one control volume.
struct PlanarShockGrid {
  std::vector<double> positionFacesM;
  std::vector<double> momentumFacesSI;  // kg m/s, positive
};

// Coefficients remain frozen during one accepted step. These are normal
// inflow speeds and diffusion coefficients, not along-field components.
// The normal transition ends upstream of both sides of any numerical split.
// An equal-flow slice propagates the existing population without injection
// or shock work. This represents a prescribed cessation in a control.
struct PlanarShockStep {
  double durationS = 0.0;
  double u1MPerS = 0.0;
  double u2MPerS = 0.0;
  double precursorM = 0.0;
  double transitionM = 0.0;
  double bohmUpstreamPerJ = 0.0;    // kappa/(p v), m^2 / (s J)
  double bohmDownstreamPerJ = 0.0;  // kappa/(p v), m^2 / (s J)
  double exteriorKappaAtPivotM2PerS = 0.0;
  double exteriorPivotMomentumSI = 0.0;
  double seedProtonsPerS = 0.0;
  std::size_t seedBin = 0;  // Inject at the representative momentum of this bin.
  // Fraction of the seed rate deposited in seedBin+1. Using kinetic energy
  // interpolation between the two centres conserves seed number and energy.
  double upperSeedFraction = 0.0;

  // Numerical interface on an existing face. Zero uses one tridiagonal
  // sweep. Any admitted interior face uses elimination from both sides
  // and a common flux across the face. Changing it does not move the grid.
  std::size_t splitFace = 0;

  // Optional diagnostic on a separate copy of the population. Remove
  // each proton at its first upward shock crossing of this momentum face.
  // Index zero disables the mark. A smooth-flow crossing does not trigger it.
  std::size_t markedShockMomentumFace = 0;
};

struct PlanarShockBalance {
  double seeds = 0.0;
  double upstreamExit = 0.0;
  double downstreamExit = 0.0;
  double momentumExit = 0.0;
  double seedEnergyJ = 0.0;
  double shockWorkJ = 0.0;
  double upstreamEnergyJ = 0.0;
  double downstreamEnergyJ = 0.0;
  double momentumExitEnergyJ = 0.0;
  double smoothWorkJ = 0.0;  // Signed kinetic work from smooth plasma divergence.
  double smoothLowerExit = 0.0;
  double smoothUpperExit = 0.0;
  double smoothExitEnergyJ = 0.0;
  double markedShockExit = 0.0;
  double markedShockExitEnergyJ = 0.0;
  double splitUpstreamNet = 0.0;    // Signed number moving toward negative x
  double splitUpstreamNetJ = 0.0;
  double numberBalanceRelative = 0.0;
  double energyBalanceRelative = 0.0;
};

struct PlanarInterfaceExchange {
  // The two fitted contributions at one face over this time step, for one
  // momentum bin. These are numerical flux terms and have units of proton
  // number. They do not supply a physical pitch distribution or passage
  // count for a kinetic mover.
  double towardUpstream = 0.0;
  double towardDownstream = 0.0;
};

struct PlanarShockUpdate {
  // Momentum-major order. Each entry integrates over its momentum bin and
  // tube area, and is a number per metre in x, averaged over a cell.
  std::vector<double> numberPerM;
  PlanarShockBalance balance;
  std::vector<PlanarInterfaceExchange> interfaceByMomentum;  // Empty without a split.
};

// Fitted finite-volume flux across an interval at constant u>0 and optical
// depth X = integral(u/kappa dx). Return the *upstream* current, with units
// of u times the units of n. The same current is seen by both neighbours.
Core::Result<double> PlanarUpstreamCurrent(double uMPerS, double opticalDepth,
                                            double upstream, double downstream);

// Backward Euler in time, fitted spatial fluxes, upwind compression in ln(p).
// The free boundary is at the remote upstream face. Downstream outflow uses
// zero diffusive gradient. Interior circulation is permitted on both sides.
// The returned state is a candidate. An invalid step leaves the input intact.
Core::Result<PlanarShockUpdate> AdvancePlanarShock(
    const PlanarShockGrid& grid, const PlanarShockStep& step,
    const std::vector<double>& numberPerM);

// Geometry for a shock-attached tube grid. Grid positions label arclength
// with positive x downstream. The beginning and ending cell volumes refer
// to the same material grid indices. Face areas and relative advection are
// evaluated over this accepted interval. Relative velocity is positive
// toward downstream and includes the chosen motion of each face.
//
// shockNormalAreaM2 is the area on the shock surface, used with the two
// normal inflows for compression work. faceAreaM2 is perpendicular to the
// tube. Supply the projection explicitly even for an oblique shock.
// smoothDivergencePerS excludes the shock jump. The caller owns the tube
// metric, validity of the swept geometry and time quadrature of the data.
struct ShockTubeMetric {
  std::vector<double> beginVolumeM3;
  std::vector<double> endVolumeM3;
  std::vector<double> faceAreaM2;
  std::vector<double> faceRelativeVelocityMPerS;
  std::vector<double> smoothDivergencePerS;
  double shockNormalAreaM2 = 0.0;
  // Alternative closure at the far downstream end of the tube. If absent,
  // impose zero diffusive gradient. Otherwise impose zero particle density
  // with the supplied centre-to-end resistance per momentum bin [s/m].
  // Both closures account for the end face's displacement in the ALE flux.
  std::vector<double> absorbingEndResistanceSPerM;
  // A stationary inner cap can have inflow toward the shock. An admitted
  // empty exterior supplies no SEPs there. With a zero-gradient closure
  // suppress incoming advection, and with an absorbing closure use the
  // signed fitted flux against zero exterior density.
  bool emptyDownstreamInflow = false;

  // Optional spatial diffusion resistance [s/m] for the accepted geometry
  // and each representative momentum. Supply integral(ds/kappa_parallel)
  // between adjacent transport centers, with the shock center placed at
  // x=0 as in AdvanceTubeShock. At the upstream cap integrate from the
  // boundary to the nearest center. There is no diffusive flux at the
  // downstream cap. The layout is momentum-major with nx entries per
  // momentum, for faces 0 through nx-1. The caller constructs this from
  // the same coefficient profile as the exterior mover. An empty array
  // retains the constant-coefficient Bohm/transition/pivot model.
  std::vector<double> diffusionResistanceSPerM;
};

struct TubeShockUpdate {
  std::vector<double> numberPerM3;  // Momentum-major, one bin-integrated density per cell.
  PlanarShockBalance balance;
  std::vector<PlanarInterfaceExchange> interfaceByMomentum;
  // Gross upward shock crossings through each bin's upper momentum face
  // during the step [protons]. A cooled proton can cross the same face again.
  std::vector<double> shockUpwardNumber;
};

// Same compressed finite-volume operator with tube areas, swept volumes,
// and conservative smooth-flow momentum remap. Diffusion coefficients
// and transition widths in step are supplied along the tube for this
// call. Normal velocities in step are still used at the shock jump.
// Smooth work is split after spatial transport and acceleration, so
// change the step size to check the first-order time error.
Core::Result<TubeShockUpdate> AdvanceTubeShock(
    const PlanarShockGrid& grid, const PlanarShockStep& step,
    const ShockTubeMetric& metric, const std::vector<double>& numberPerM3);

// Source-free Parker transport on an ALE tube without a discontinuity.
// Coordinates are any ordered arclengths, with no distinguished x=0 cell.
// The metric must supply the complete diffusion resistance table. Shock
// area is unused. Both ends have an empty exterior and the lower end is
// absorbing. At the upper end an optional resistance selects an absorber
// in place of the default zero-gradient outflow. Ledger upstream/downstream
// entries refer to the lower/upper coordinate ends in this mode.
Core::Result<TubeShockUpdate> AdvanceSmoothTube(
    const PlanarShockGrid& grid, double durationS,
    const ShockTubeMetric& metric, const std::vector<double>& numberPerM3);

// Rezone an accepted tube without changing its physical domain or epoch.
// Supply cumulative volume edges [m^3], increasing from zero to the same
// total volume, from the same field and flux. Each old cell is piecewise
// constant in physical volume. Momentum bins and representative energies
// remain fixed. Physical boundary motion belongs in AdvanceTubeShock.
Core::Result<std::vector<double>> RemapShockTubeVolumes(
    const std::vector<double>& oldVolumeEdgesM3,
    const std::vector<double>& newVolumeEdgesM3,
    const std::vector<double>& numberPerM3);

} }  // namespace SEP::CoronalCME

#endif  // SEP_CORONAL_CME_MATCHED_SHOCK_TRANSPORT_H
