#ifndef SRCSEP_UTIL_SEP_FINITE_WAVE_A3_VALIDATION_H
#define SRCSEP_UTIL_SEP_FINITE_WAVE_A3_VALIDATION_H

#include "sep_finite_wave_validation.h"

namespace SEP { namespace Testing {
// The linked and standalone A3 callbacks use the same private kernel. FWE10
// has its own reference-only descriptor and can run without RC or this layer.
std::vector<Descriptor> FiniteWaveA3Descriptors();
} }
#endif
