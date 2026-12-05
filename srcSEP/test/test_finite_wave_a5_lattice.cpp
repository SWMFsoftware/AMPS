#include "sep_finite_wave_a5_lattice_case.h"
#ifdef SRCSEP_A5_REVIEWED_LATTICE
#include "sep_finite_wave_a5_validation.h"
#endif
#ifdef SRCSEP_A5_SPLIT_PROBE
#include "sep_a5_split_probe.h"
#include "sep_polarized_wkb_validation.h"
#include "sep_finite_wave_a5_split_validation.h"
#endif

#include <iostream>

namespace A = SEP::Validation::FiniteWaveEnergy::A5Lattice;

int main(int argc,char** argv) {
  try {
#ifdef SRCSEP_A5_REVIEWED_LATTICE
    if (argc==3 && std::string(argv[1])=="--component") {
      namespace T=SEP::Testing;
      T::ExecutionContext context;
      context.artifactDirectory=argv[2];
      T::SetExecutionContext(context);
      const T::Registry registry({T::FiniteWave25Descriptor()});
      const auto result=registry.Run(registry.Select({"FWE25"},{},false),std::cout);
      std::string error;
      if (!T::WriteJsonSummary(result,context.artifactDirectory+"/results.json",&error))
        throw std::runtime_error(error);
      return result.ExitCode();
    }
#endif
#ifdef SRCSEP_A5_SPLIT_PROBE
    // Use one executable for FWE25, all eight WKB predecessors, and S1.
    if (argc==3 && std::string(argv[1])=="--split-component") {
      namespace T=SEP::Testing;
      T::ExecutionContext ctx;
      ctx.artifactDirectory=argv[2];
      T::SetExecutionContext(ctx);
      const T::Registry registry({T::FiniteWave28Descriptor()});
      const auto report=registry.Run(registry.Select({"FWE28"},{},false),std::cout);
      std::string error;
      if (!T::WriteJsonSummary(report,ctx.artifactDirectory+"/results.json",&error))
        throw std::runtime_error(error);
      return report.ExitCode();
    }
    if (argc==2 && std::string(argv[1])=="--wkb-predecessors") {
      SEP::Testing::Registry registry(SEP::Testing::PolarizedWkbDescriptors());
      return registry.Run(registry.Select({}, {}, true),std::cout).ExitCode();
    }
    if (argc==5 && std::string(argv[1])=="--s1-reviewed") {
      RunA5SplitProbe(argv[2],argv[3],argv[4]); return 0;
    }
#endif
#ifdef SRCSEP_A5_REVIEWED_LATTICE
    // Only the receipt-checking wrapper builds this interface. Accept
    // input values from its pinned deck and emit raw readbacks for all
    // registered mesh spacings, including the ordinary E1 negative arm.
    if (argc==5 && std::string(argv[1])=="--reviewed-input") {
      const std::string name=argv[2];
      const auto deck=A5OrbitInput::Read(argv[3]);
      if ((name!="W1" && name!="E1" && name!="E1-C1") || (name=="W1")!=(deck.waves.size()==1))
        throw std::invalid_argument("case disagrees with the reviewed spectral layout");
      for (unsigned faces:{16U,32U,64U,128U}) A::RunOrbitCase(argv[4],name,faces,&deck);
      return 0;
    }
#endif
    if (argc!=3 || std::string(argv[1])!="--development")
      throw std::invalid_argument("use --development OUTPUT_DIRECTORY; nominal fixtures need their reviewed A5.9 reference");
    for (unsigned faces : {8U,256U})
      for (const auto name : {"dev-one","dev-two","dev-mean"}) A::RunOrbitCase(argv[2],name,faces);
    std::cout << "A5.2 development lattice assembly PASS\n";
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
