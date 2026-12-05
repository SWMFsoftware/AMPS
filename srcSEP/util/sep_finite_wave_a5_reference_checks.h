#ifndef SEP_FINITE_WAVE_A5_REFERENCE_CHECKS_H
#define SEP_FINITE_WAVE_A5_REFERENCE_CHECKS_H

#include <string>
#include <vector>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Reference {
// The deterministic SI reference uses reflecting or absorbing pitch boundaries
// and plasma-frame time. Each path identifies one rank-local CSV suitable for
// comparison across compiler, sanitizer and MPI layouts.
std::vector<std::string> RunFWE24Checks(const std::string& srcSepRoot,
                                       const std::string& artifactDirectory);
// Development retains the stopped/shared orbit and chart CSV formats consumed
// by the independent Python implementation and historical refinement drivers.
void RunCombinedFWE24(const std::string& srcSepRoot,const std::string& directory);
void RunDevelopmentReference(const char* directory);
void RunDevelopmentOrbit(unsigned faces, const char* directory);
}}}}
#endif
