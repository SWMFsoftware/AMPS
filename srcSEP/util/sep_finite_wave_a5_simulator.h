#ifndef SRCSEP_FINITE_WAVE_A5_SIMULATOR_H
#define SRCSEP_FINITE_WAVE_A5_SIMULATOR_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A5Simulator {

// Controlled A5.7 fixtures only, with one positive-pitch bin per branch.
enum class Fixture { G4, G4Pair, G4Depletion, F2, P1 };

// Independent single-bin proton oracle for FWE27 and X1. Momentums are
// plasma-frame kg m/s. Each bin owns magnetic J, with k edges in 1/m.
struct Phase { double parallel, perpendicular; };
struct RateBin { double kLow, kHigh, magneticJ; };
using RateSpectrum = std::array<RateBin, 2>;
struct RateBackground { double alfvenMps, fieldT, volumeM3; };
struct MarkRate {
  double perS;
  Phase target;
  double magneticAfterJ;
};
using MarkRates = std::array<MarkRate, 4>; // (+,-h), (+,+h), (-,-h), (-,+h)
MarkRates EvaluateRates(Phase phase, const RateBackground& background,
                        const RateSpectrum& spectrum, double weight, double pitchStep);

struct X1Event {
  double timeS, uniform, newDepth;
  std::uint64_t key, index;
  // branchSlot indexes the two scalar branch budgets. component indexes
  // the four polarized arrays (+L,+R,-L,-R). Each X1 branch has one k bin.
  std::size_t cell, mark, branchSlot, component, bin;
  std::array<double, 5> boundaries;
  std::array<std::array<double, 2>, 2> magneticJ;
  std::vector<std::uint64_t> waitingKeys;
  std::array<std::array<double, 4>, 4> ratesByKey;
  std::array<double, 4> totalByKey;
};
struct X1Sequence {
  // Canonical binary64 inputs to the six-second replay. The independent
  // precision audit first verifies their derivation from the SI deck and
  // then propagates these same stored inputs, including both reservoirs.
  std::array<Phase, 4> initialPhases;
  std::array<RateSpectrum, 2> initialSpectra;
  std::vector<X1Event> events;
  std::array<double, 4> residualByKey; // keys 1 through 4
  double m2PositionOverL;
};
// Caller supplies the ordered uniforms for (effective seed,key,event).
// Slot 0 is the waiting-time uniform, slot 1 the mark uniform. The
// reference never reads the engine's state or its selected marks.
using X1Draw = std::function<std::array<double, 2>(std::uint64_t, std::uint64_t, std::uint64_t)>;
X1Sequence ReplayX1(std::uint64_t seed, const X1Draw& draw);

struct Trial {
  // Magnetic bin energies normalized by their initial values, at T and 2T
  // for F2 and at T for the chronology fixtures.
  std::array<double, 2> waveT, wave2T;
  double deltaVarianceT, deltaVariance2T; // plasma-frame total energy, J^2
  double meanEnergyJ;
  // Optional F2/P1 diagnostic in physical J per represented proton. A
  // change in mean energy is tiny compared with its rest-energy offset.
  std::array<double, 2> deltaMeanJ{}; // T and (F2 only) 2T.
  std::uint64_t events = 0, plusEvents = 0, fallback = 0, depletions = 0, redraws = 0;
};
Trial Simulate(Fixture fixture, std::size_t particles, unsigned cuts, double pitchStep,
               std::uint64_t seed, std::uint64_t replica,
               bool cachedRateControl = false, bool startBackground = false,
               bool recordEnergyChange = false);
// Relative error to the analytic nonzero draining-rate limit on each
// branch and exact positive-zero rates at W=0 (plan §5.6).
std::array<double, 2> CheckDepletionLimit();

} // namespace A5Simulator
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
