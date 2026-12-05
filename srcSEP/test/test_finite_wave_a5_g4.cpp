#include "sep_a5_g4_qualification.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
namespace A5 = SEP::Validation::FiniteWaveEnergy::A5;

int main(int argc, char** argv) {
  try {
    // --seed supplies an already derived context seed. With no campaign
    // override, TestSeed(20261129,27) returns 20261129 in native AMPS.
    if (argc < 3) throw std::invalid_argument("usage: g4 SRCSEP ARTIFACT_DIR [--seed INTEGER] [--control NAME | --cut-probe K15|double-compression]");
    std::uint64_t seed = 20261129;
    auto mode = A5::G4Control::Nominal;
    bool cutProbe=false;
    const std::map<std::string,A5::G4Control> controls = {
      {"K8",A5::G4Control::K8}, {"K10",A5::G4Control::K10}, {"K14",A5::G4Control::K14},
      {"K15",A5::G4Control::K15}, {"double-compression",A5::G4Control::DoubleCompression}};
    for (int i=3; i<argc; i+=2) {
      if (i+1==argc) throw std::invalid_argument("missing option value");
      const std::string opt(argv[i]), value(argv[i+1]);
      if ((opt=="--control"||opt=="--cut-probe") && controls.count(value) && mode==A5::G4Control::Nominal) {
        mode=controls.at(value);cutProbe=opt=="--cut-probe";
      }
      else if (opt=="--seed" && !value.empty() && value.find_first_not_of("0123456789")==std::string::npos)
        seed=std::stoull(value);
      else throw std::invalid_argument("unknown option or value: "+opt+" "+value);
    }
    if(cutProbe) {
      const bool detected=A5::G4CutProbe(argv[1],argv[2],mode,seed);
      if(detected)
        std::cout<<"PASS FWE27 deterministic fault caught by "
                 <<(mode==A5::G4Control::K15?"rate identity":"compression identity")<<" in all four cases\n";
      return detected?0:1;
    }
    const auto r=A5::RunG4Qualification(argv[1],argv[2],seed,mode);
    std::cout << std::setprecision(17) << "FWE27 classes=" << r.statistics.passedClasses << "/82 moments="
              << r.statistics.passedMoments << "/8 cut_rates=" << r.rateChecks
              << " max_rate_relative=" << r.maximumRateRelative << " compression_checks=" << r.compressionChecks
              << " max_compression_bound_fraction=" << r.maximumCompressionBoundFraction << '\n';
    for (auto count : r.statistics.failedClasses) std::cout << "failed_classes=" << count << '\n';
    std::cout << (r.Passed() ? "PASS" : "FAIL") << " FWE27 exact chronology\n";
    return r.Passed() ? 0 : 1;
  } catch (const std::ios_base::failure& e) {
    std::cerr << "ERROR FWE27: " << e.what() << '\n';return 2;
  } catch (const std::exception& e) {
    std::cerr << "FWE27: " << e.what() << '\n';return 1;
  }
}
