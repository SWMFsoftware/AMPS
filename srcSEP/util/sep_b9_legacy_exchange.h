#ifndef SRCSEP_UTIL_SEP_B9_LEGACY_EXCHANGE_H
#define SRCSEP_UTIL_SEP_B9_LEGACY_EXCHANGE_H

#include "sep_b8_legacy_rates.h"
#include <array>

namespace SEP { namespace Turbulence { namespace LegacyExchange {

// Plasma-frame velocities in m/s. The signed component is along the native
// line. Frame::orientation converts it to the field direction.
struct Velocity {
  double parallel = 0;
  double normal = 0;
  Velocity() = default;
  Velocity(double alongLine, double transverse) : parallel(alongLine), normal(transverse) {}
};

struct Frame {
  LegacyRates::Background plasma;
  int branch = 0, orientation = 0;
  long double alfven = 0, gamma = 0;
};
Transport::Status PrepareFrame(const LegacyRates::Background& plasma, int branch,
                              int orientation, Frame* frame);

struct Orbit {
  long double momentum = 0; // wave-frame magnitude [kg m/s]
  long double pitch = 0;    // cosine along the propagation branch
  long double kinetic = 0; // plasma-frame kinetic energy per proton [J]
  long double parallelMomentum = 0; // field-relative plasma momentum [kg m/s]
};
Transport::Status Decode(const Frame& frame, Velocity velocity, Orbit* orbit);
Velocity Encode(const Frame& frame, long double momentum, long double pitch);

// Non-numerical physical outcomes travel separately from invalid inputs.
// The original state is returned for a refusal or zero request.
enum class Outcome { Zero, Applied, Unresolved, Resolution };
struct Exchange {
  Transport::Status status;
  Outcome outcome = Outcome::Zero;
  Velocity velocity;
  double magneticJ = 0;
  long double requestTotalJ = 0, growthCapacityJ = 0, dampingCapacityJ = 0;
  long double lowerPitch = 0, upperPitch = 0, residualJ = 0, toleranceJ = 0;
};

// bin=-1 uses the connected component of the whole physical slab.
// floorJ is kinetic energy per physical proton. requestTotalJ is positive
// for wave growth and twice the change in the stored magnetic energy.
Exchange Propose(const Frame& frame, Velocity before, double weight,
                 int bin, double waveJ, long double requestTotalJ, double floorJ = 0);
long double ReadbackAllowance(double weight, const Orbit& before, const Orbit& after,
                              long double summedMagneticOperandsJ);

struct PitchMesh {
  long double momentum = 0;
  std::vector<long double> pitch;
  std::vector<int> linkBin; // native supported bin, or -1 for a physical gap
};
Transport::Status BuildPitchMesh(const Frame& frame, long double momentum,
                                double maximumSpacing, PitchMesh* mesh);

// Frozen host-interval spectrum, in magnetic J. Bin energy is reconstructed
// with the approved within-bin slab shape. Integrated energy uses the same
// physical shape normalized over the whole support.
struct FrozenWaves {
  bool resolved = false;
  double volumeM3 = 0;
  std::array<double, LegacyRates::SpectralBins> magneticJ{};
};
using WorkByBin = std::array<long double, LegacyRates::SpectralBins>;

struct LinkRates {
  long double leftPerS = 0, rightPerS = 0;
};
Transport::Status RateTable(const Frame& frame, const PitchMesh& mesh, const FrozenWaves& waves,
                            std::vector<LinkRates>* rates);

struct ScatterStep {
  Transport::Status status;
  std::size_t state = 0;
  std::uint64_t events = 0;
  long double displacementM = 0;
  long double minimumDisplacementM = 0, maximumDisplacementM = 0;
  long double remainingOpticalDepth = 0;
  WorkByBin magneticChangeJ{};
};
struct ScatterEvent {
  long double elapsedS; // elapsed host time since the start of this interval
  std::size_t from,to;   // exact wave-frame pitch nodes
  int bin;
};
// A piecewise constant-velocity trajectory under a frozen wave snapshot.
// The random stream is caller-owned scratch until the native batch commits.
ScatterStep Scatter(const Frame& frame, const PitchMesh& mesh, const std::vector<LinkRates>& rates,
                    std::size_t state, double weight, double hostDurationS,
                    Transport::RandomStream& random, long double opticalDepth = 0,
                    std::vector<ScatterEvent>* events = nullptr);

} } }
#endif
