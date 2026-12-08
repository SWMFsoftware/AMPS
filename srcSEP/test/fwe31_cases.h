// The standalone and MPI entry points invoke these same four groups. Each
// uses the campaign seed after TestSeed has mixed the optional user seed
// and replicate index; no part of the particle stream depends on MPI rank.
#ifndef SRCSEP_TEST_FWE31_CASES_H
#define SRCSEP_TEST_FWE31_CASES_H
#include <cstdint>
#include <string>

int RunFwe31Replay(std::uint64_t effectiveSeed,const std::string& directory);
int RunFwe31Transitions(std::uint64_t effectiveSeed,const std::string& directory);
int RunFwe31X1(std::uint64_t effectiveSeed,const std::string& directory);
int RunFwe31ExactCuts(std::uint64_t effectiveSeed,const std::string& directory);
#endif
