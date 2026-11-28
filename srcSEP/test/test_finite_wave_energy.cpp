#include "sep_finite_wave_validation.h"
#ifdef SRCSEP_FWE_ONE_BIN_TESTS
#include "sep_finite_wave_jump_validation.h"
#endif

#include <iostream>
#include <string>

int main(int argc, char** argv) {
  namespace T=SEP::Testing;
  // The source runner creates a private report directory for each build. The
  // linked executable supplies the same context through its existing test CLI.
  if (argc!=2 || std::string(argv[1]).empty()) {
    std::cerr << "usage: test_finite_wave_energy REPORT_DIRECTORY\n";
    return 2;
  }
  T::ExecutionContext context;
  context.artifactDirectory=argv[1];
  T::SetExecutionContext(context);
  // Separate binaries prove the A1 oracle and harness do not link RC or the
  // candidate kernel. The A2 build selects only its own linked callbacks.
#ifdef SRCSEP_FWE_ONE_BIN_TESTS
  const T::Registry registry(T::FiniteWaveJumpDescriptors());
#else
  const T::Registry registry(T::FiniteWaveEnergyDescriptors());
#endif
  const T::Summary results=registry.Run(registry.Select({}, {}, true),std::cout);
  std::string error;
  if (!T::WriteJsonSummary(results,context.artifactDirectory+"/results.json",&error) ||
      !T::WriteJUnitSummary(results,context.artifactDirectory+"/results.xml",&error)) {
    std::cerr << "ERROR: " << error << '\n';
    return 2;
  }
  return results.ExitCode();
}
