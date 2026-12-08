// Canonical science images used to compare independent private continuations.
#ifndef SRCSEP_TEST_FWE31_IMAGE_H
#define SRCSEP_TEST_FWE31_IMAGE_H
#include "sep_a5_chronology.h"
std::string Fwe31StateImage(const SEP::Validation::FiniteWaveEnergy::A5::ChronologyState&);
std::string Fwe31CellImage(const SEP::Validation::FiniteWaveEnergy::A4::Cell&);
std::string Fwe31TraceImage(const SEP::Validation::FiniteWaveEnergy::A5::OuterTransaction&);
#endif
