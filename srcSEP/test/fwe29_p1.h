#ifndef SRCSEP_TEST_FWE29_P1_H
#define SRCSEP_TEST_FWE29_P1_H
#include "sep_a5_chronology.h"
// Reusable setup for FWE31's replay of precisely this P1 realization.
SEP::Validation::FiniteWaveEnergy::A5::ChronologyState MakeFwe29P1State();
// The ensemble uses the same deck and driver, with independently keyed draws.
SEP::Validation::FiniteWaveEnergy::A5::ChronologyState MakeFwe29P1State(
    const std::vector<SEP::Validation::FiniteWaveEnergy::A4::ParticleInput>& particles,
    std::uint64_t seed);
int RunFwe29P1(const std::string& out);
#endif
