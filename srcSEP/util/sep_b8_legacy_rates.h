#ifndef SEP_B8_LEGACY_RATES_H
#define SEP_B8_LEGACY_RATES_H

#include "sep_common_header_path.h"
#include SRCSEP_SEP_COMMON_HEADER(sep_transport_common.h)

#include <array>
#include <vector>

namespace SEP {
namespace Turbulence {
namespace LegacyRates {

constexpr std::size_t SpeedPanels = 64;
constexpr std::size_t SpectralBins = 128;

// Uniform stationary proton plasma. All quantities use SI and the proton
// constants must describe the native particle species and background mass.
struct Background {
  double magneticFieldT = 0.0;
  double massDensityKgPerM3 = 0.0;
  double protonMassKg = 0.0;
  double protonChargeC = 0.0;
  double permeability = 0.0;
  double lightSpeedMPerS = 0.0;
};

// An accepted constant-velocity piece within one cell. "Parallel" and the
// displacement are relative to the mean field, independently of line order.
struct PathPiece {
  double hostParallelMPerS = 0.0;
  double hostNormalMPerS = 0.0;
  double signedFieldDisplacementM = 0.0;
  double hostDurationS = 0.0;
  double representedCount = 0.0;
};

// Additive represented occupancy in seconds. Reduce both values over all
// contributors before normalization by the host exposure or cell volume.
// This representation supports a component-wise MPI_LONG_DOUBLE sum.
struct PanelMoment {
  long double countSeconds = 0.0L;
  long double pitchCountSeconds = 0.0L;
};
using PanelMoments = std::array<PanelMoment, SpeedPanels>;

enum class PopulationDomain {
  Uncertified,
  ControlledLinearPitch
};

struct RateResult {
  Transport::Status status;
  std::array<double, SpectralBins> binFraction{};
  std::array<double, SpectralBins> binRatePerS{};
  double integratedRatePerS = 0.0;
  double waveClock = 0.0;
};

// Branch sigma is +1 or -1 with respect to the mean field. This function is
// atomic on failure. Supply only the accepted distance and duration portion.
Transport::Status AddPathPiece(const Background& background, int branch,
                              const PathPiece& piece, PanelMoments* moments);
std::array<double, SpeedPanels + 1> SpeedPanelEdges();
std::array<double, SpectralBins + 1> SpectralEdgesPerM();
// Physical slab clipped to a native bin, or the entire support for bin -1.
struct SlabBand {
  double lowPerM = 0.0, highPerM = 0.0;
  bool upperIncluded = false;
  long double shapeIntegralPerM = 0.0L;
};
SlabBand SupportedSlabBand(int bin);
long double PhysicalSlabShape(long double kPerM);
// Inclusive physical cutoffs and right-open internal bins. -1 is exterior.
int FindSupportedBin(double hostKPerM);

// Return physical support/zero masks via bin fractions and bin rates. For
// nonempty input the caller must certify the linear in pitch population
// independently of these moments, since first moments cannot establish it.
RateResult Evaluate(const Background& background, double volumeM3,
                    double exposureS, const PanelMoments& moments,
                    PopulationDomain domain);

// This deterministic quadrature initializes only the controlled B8 smooth
// shell. The host-slice weights include the Lorentz phase-space Jacobian.
// Multiply the density of a node by cell volume to get represented count.
struct PopulationNode {
  double hostParallelMPerS = 0.0;
  double hostNormalMPerS = 0.0;
  double representedDensityPerM3 = 0.0;
};
struct PopulationResult {
  Transport::Status status;
  std::vector<PopulationNode> nodes;
};
PopulationResult MakeSmoothShell(const Background& background, int branch,
                                 double densityPerM3, double pitchSlope);

}  // namespace LegacyRates
}  // namespace Turbulence
}  // namespace SEP

#endif
