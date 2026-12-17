#ifndef SRCSEP_REDUCED_SOURCE_H
#define SRCSEP_REDUCED_SOURCE_H
#include "sep_reduced_geometry.h"
#include "sep_reduced_particle_options.h"
#include <vector>

namespace SEP { namespace ReducedParticles {
// A particle is located by its segment/fraction at its own birth epoch. The
// fraction labels the same material chord in the frozen departure mesh; xM
// is its physical position on that chord at birth, not an off-line normal
// displacement of the shock intersection. No native storage is mutated.
struct ReleasePoint {
  std::size_t segment=0;
  double fraction=0;
  ReducedShock::Position xM{},normal{};
  ReducedShock::FrontSample normalFoot;
};
// verticesAtBirth may be the contiguous range [firstIndex, firstIndex+size)
// of a line with lineVertexCount vertices (0: the whole line); segments are
// then whole-line indices, as in ReducedShock::ConnectLine.
Core::Result<std::vector<ReleasePoint>> ReferenceIntersections(
    const ReducedShock::IntervalView&,const std::vector<ReducedShock::Position>&
    verticesAtBirth,double birthEpochS,double normalDistanceM,double toleranceM,
    std::size_t firstIndex=0,std::size_t lineVertexCount=0);

// Upstream protons swept by an admitted fast shock per second. This has
// no injection or escape efficiency. An unqualified shock is refused;
// the caller owns the distinction between physical absence and bad data.
Core::Result<double> SweptProtonRate(const ReducedShock::FrontSample&,
    double conservedTubeFluxTm2);

// One source quadrature interval on a transverse proton tube. The caller
// splits intervals at changes of shock/activity state and samples the
// admitted fast jump at beginS+(endS-beginS)/2 in binary64. This record forms
// the constant-coefficient contribution to a later conservative step.
struct MonoenergeticSeedWindow {
  double beginS=0,endS=0;     // Half-open window on the source clock [s].
  double areaM2=0;           // Shock-normal projected patch [m^2].
  double sweptProtons=0;
  double seedProtons=0;
  double expectedSeedEnergyJ=0;  // Upstream plasma frame kinetic energy.
  double incidentEnergyJ=0;      // Shock-frame incoming bulk kinetic energy.
  double firstHarmonicScale=0;   // 3 u_1/(v |Bhat dot n|), diagnostic only.
};
Core::Result<MonoenergeticSeedWindow> EvaluateMonoenergeticSeedWindow(
    const ReducedShock::FrontSample& midpointFront,
    double beginS,double endS,double conservedTubeFluxWb,
    double seedFraction,double seedKineticEnergyJ,double minimumNormalCosine);

// A per-tube ledger stores exact interval boundaries so a caller cannot
// charge an accepted window twice. Source-free gaps must be explicit windows
// with zero source and work. All terms are extensive [J]. Work is the sum
// of nonnegative shock payments into particles, excluding smooth adiabatic
// work. Positive payments must never be canceled by losses in this screen.
struct SeedEnergyBudget {
  bool started=false;
  double endS=0,incidentEnergyJ=0,depositedSeedEnergyJ=0,positiveShockWorkJ=0;
};
Core::Result<SeedEnergyBudget> AdvanceSeedEnergyBudget(
    const SeedEnergyBudget& committed,const MonoenergeticSeedWindow& window,
    double depositedSeedEnergyJ,double positiveShockWorkJ);

// eta is an explicitly prescribed NET first-passage number fraction. Phi is
// the conserved tube flux [T m^2], so A=Phi/|B| and A/|b.n| is the shock patch
// intersecting that tube. This returns a rate [physical protons/s], never an
// entire-front rate, macro count, electron flux, or gross-to-net conversion.
Core::Result<double> NetProtonRate(const ReducedShock::FrontSample&,
    double conservedTubeFluxTm2,double netFraction);
} }
#endif
