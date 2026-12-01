#ifndef SRCSEP_FINITE_WAVE_HARNESS_H
#define SRCSEP_FINITE_WAVE_HARNESS_H

#include "sep_common_header_path.h"
#include SRCSEP_SEP_COMMON_HEADER(sep_transport_common.h)

#include <cstddef>
#include <functional>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {

struct GeneratorCoefficients {
  long double diffusion; // Coordinate squared per plasma-frame second.
  long double drift;     // Coordinate per plasma-frame second.
};

struct JumpRates {
  long double minusPerS = 0;
  long double plusPerS = 0;
};

// A positive nearest-neighbor rate must be selectable by the keyed mark
// U < q_plus/(q_minus+q_plus), including at the two ends of its grid.
bool JumpMarkIsRepresentable(const JumpRates& rates);

struct StoppedChain {
  std::vector<long double> nodes;
  std::vector<JumpRates> rates;
};

// Match the first two moments of L f = D f'' + b f' on declared neighbors.
// An unrepresentable or negative rate fails before any stochastic work.
Transport::Status MatchMoments(long double hMinus, long double hPlus,
                               GeneratorCoefficients coefficients,
                               JumpRates* output);

// The two endpoints are stopped, regardless of the interior generator.
// The interior callback returns coefficients in the units of the mesh.
Transport::Status BuildUniformChain(
    long double lower, long double upper, std::size_t intervals,
    const std::function<GeneratorCoefficients(long double)>& coefficients,
    StoppedChain* output);

struct StoppedSolution {
  std::vector<long double> lowerHitProbability;
  std::vector<long double> meanExitTimeS;
};

// Independent deterministic evaluation of the same nearest-neighbor
// generator used by the sampler. Singular/nonexiting chains fail.
Transport::Status SolveStopped(const StoppedChain& chain,
                               StoppedSolution* output);

struct StoppedState {
  std::size_t node = 0;
  long double opticalDepth = 0; // Dimensionless remaining integrated hazard.
  bool armed = false;
};

struct StoppedStep {
  Transport::Status status;
  long double elapsedS = 0;
  bool jumped = false;
};

// Advance over at most one event or durationS of plasma-frame time. A
// positive infinity requests a complete event. A stopped endpoint consumes
// neither time nor randomness. The state and keyed stream are unchanged on
// error. Checkpoint/resume carries StoppedState and KeyedRandomStreamState.
StoppedStep AdvanceStopped(const StoppedChain& chain, long double durationS,
                           StoppedState* state,
                           Transport::KeyedRandomStream* random);

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
