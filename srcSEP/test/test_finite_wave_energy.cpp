#include "sep_finite_wave_a3_reference.h"
#include "sep_finite_wave_validation.h"
#ifdef SRCSEP_FWE_KERNEL_TESTS
#include "sep_finite_wave_a3_validation.h"
#include "sep_finite_wave_jump_validation.h"
#endif

#include <iostream>
#include <string>

int main(int argc, char** argv) {
  namespace T=SEP::Testing;
  // The source runner creates a private report directory for each build. The
  // linked executable supplies the same context through its existing test CLI.
  if (argc<2 || std::string(argv[1]).empty()) {
    std::cerr << "usage: test_finite_wave_energy REPORT_DIRECTORY [TEST_ID ...]\n";
    return 2;
  }
  T::ExecutionContext context;
  context.artifactDirectory=argv[1];
  T::SetExecutionContext(context);
  // The reference executable has no RC/kernel link. The linked-kernel
  // executable can also select an individual case for a planted-bug probe.
#ifdef SRCSEP_FWE_KERNEL_TESTS
  auto descriptors=T::FiniteWaveJumpDescriptors();
  const auto a3=T::FiniteWaveA3Descriptors();
#else
  auto descriptors=T::FiniteWaveEnergyDescriptors();
  const auto a3=T::FiniteWaveA3ReferenceDescriptors();
#endif
  descriptors.insert(descriptors.end(),a3.begin(),a3.end());
  const T::Registry registry(descriptors);
  std::vector<std::string> ids(argv+2,argv+argc);
  const T::Summary results=registry.Run(registry.Select(ids,{},ids.empty()),std::cout);
  std::string error;
  if (!T::WriteJsonSummary(results,context.artifactDirectory+"/results.json",&error) ||
      !T::WriteJUnitSummary(results,context.artifactDirectory+"/results.xml",&error)) {
    std::cerr << "ERROR: " << error << '\n';
    return 2;
  }
  return results.ExitCode();
}
