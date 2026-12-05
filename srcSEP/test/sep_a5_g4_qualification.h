#ifndef SRCSEP_TEST_A5_G4_QUALIFICATION_H
#define SRCSEP_TEST_A5_G4_QUALIFICATION_H

#include "sep_a5_g4_ensemble.h"
#include "../util/sep_finite_wave_a5_g4_score.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
struct G4Qualification {
  A5G4::Verdict statistics;
  double maximumRateRelative = 0.0, maximumCompressionBoundFraction = 0.0;
  std::uint64_t paths = 0, rateChecks = 0, compressionChecks = 0;
  bool ratesPass = true, compressionPass = true;
  bool Passed() const;
};

// Each stochastic arm uses plasma-frame seconds, wave-frame pitch and
// magnetic joules. The source executable and native MPI ranks call this
// same function with the same effective seed and candidate fault mode.
G4Qualification RunG4Qualification(const std::string& sourceRoot, const std::string& artifactDirectory,
                                   std::uint64_t seed, G4Control control);
// From the same keyed particle, compare a nominal and a faulty material
// step on each deck/subdivision. K15 must violate the independently
// reconstructed cut rate only; doubled compression must violate only
// W_end = exp(-H tau) W_start. Preserve all paired operand maxima in
// FWE27-cut-control.csv for source and native layout replay.
bool G4CutProbe(const std::string& sourceRoot, const std::string& artifactDirectory,
                G4Control control, std::uint64_t seed);
} } } }
#endif
