#ifndef SRCSEP_FINITE_WAVE_A3_REFERENCE_H
#define SRCSEP_FINITE_WAVE_A3_REFERENCE_H

#include "sep_common_header_path.h"
#include SRCSEP_SEP_COMMON_HEADER(sep_test_registry.h)

#include <array>
#include <cstddef>
#include <vector>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy {

// The physical wave-number edges [m^-1] are stored in increasing order.
// The signed pitch edges and per-bin anchors are in increasing pitch order;
// that is reversed relative to wave-number bin order at positive pitch.
struct A3ReferenceFixture {
  std::vector<double> waveNumberEdges, pitchEdges;
  double lowerPitch, upperPitch, initialPitch;
  bool reflectLower, reflectUpper;
  // Each anchor energy is this dimensionless ratio times the orbit's
  // magnetic-energy constraint a=w Gamma u p'/2 [J]. Empty bins use zero
  // at the adjacent clamped edge so they stay unchanged on the component.
  std::vector<long double> anchorPitch, anchorEnergyPerConstraint;
};

struct A3ReferenceValues {
  long double probability, exitTimeS;
  // Backward-chain values in mesh order h=1/64,1/128,1/256. For a
  // reflecting fixture probability is the probability of its sole stop.
  std::array<long double,3> discreteProbability, discreteExitTimeS;
};

// Fixture numbers are 1 through 7. An unregistered number is a setup error.
const A3ReferenceFixture& A3Fixture(int fixture);
const A3ReferenceValues& A3Reference(int fixture);

// Independent pre-run classification of the controlled one-ULP stencil.
// The mark and both positive-rate transfers must be representable.
bool A3OneUlpExpected(bool againstB, bool above);

constexpr std::size_t A3MonteCarloPaths=16384;

}}}

namespace SEP { namespace Testing {
std::vector<Descriptor> FiniteWaveA3ReferenceDescriptors();
}}

#endif
