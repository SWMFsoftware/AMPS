#ifndef SRCSEP_UTIL_SEP_FINITE_WAVE_VALIDATION_H
#define SRCSEP_UTIL_SEP_FINITE_WAVE_VALIDATION_H

#include "sep_common_header_path.h"
#include "sep_finite_wave_harness.h"
#include "sep_finite_wave_reference.h"
#include SRCSEP_SEP_COMMON_HEADER(sep_test_registry.h)

namespace SEP { namespace Testing {
// Shared by the linked AMPS catalog and the dependency-light runner. These
// callbacks own private stopped chains and require no live particle or wave state.
std::vector<Descriptor> FiniteWaveEnergyDescriptors();

namespace FiniteWaveFixture {
struct ApprovedProtonOrbit {
  Validation::FiniteWaveEnergy::OneBinInput reference;
  long double sourceParallelMomentumKgMPerS;
  long double sourcePerpendicularMomentumKgMPerS;
};

// Independent Lorentz-transformed SI pilot values shared by the reference
// and candidate checks. The original plasma-frame source anchors the RC
// orbit while the reference uses the independently derived p' [kg m/s].
ApprovedProtonOrbit ApprovedOneBinSource();
inline Validation::FiniteWaveEnergy::OneBinInput ApprovedOneBinFixture() {
  return ApprovedOneBinSource().reference;
}

struct StoppedSample {
  std::size_t lowerHits=0;
  std::size_t completed=0;
  std::size_t invalidPaths=0;
  long double meanExitTimeS=0;
  long double timeSumSquaresS2=0;
};

// Sample a declared nearest-neighbor generator using independent path keys.
// The sum of squared deviations supplies the sample time standard error.
StoppedSample SampleStoppedChain(const Validation::FiniteWaveEnergy::StoppedChain& chain,
    std::size_t initialNode, std::size_t pathCount, std::uint64_t seed,
    std::uint64_t operatorId);
}
} }

#endif
