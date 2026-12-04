#ifndef SRCSEP_UTIL_SEP_FINITE_WAVE_A4_VALIDATION_H
#define SRCSEP_UTIL_SEP_FINITE_WAVE_A4_VALIDATION_H

#include "sep_finite_wave_validation.h"
#include <iosfwd>

namespace SEP { namespace Testing {

// The native and standalone registries use the same cell-local A4 tests.
// FWE22 deliberately stays Extended because it runs the frozen W1 ensemble.
std::vector<Descriptor> FiniteWaveA4Descriptors();

// The FWE18 kernel regression can be run before the A4.8 ensemble freeze.
// It prepares prospective stencils only and never enters the event engine.
bool CheckSharedTargetHalving(std::ostream& evidence);

#ifdef SRCSEP_FWE22_SOURCE_WORKERS
// Compare individual omega(t) samples from serial and parallel source runs.
bool CheckWeightReplicaReplay(std::ostream& evidence);
#endif

} }
#endif
