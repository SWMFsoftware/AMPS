#include "sep_finite_wave_a5_reference_checks.h"
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace R = SEP::Validation::FiniteWaveEnergy::A5Reference;

int main(int argc, char** argv) {
  std::cout << std::scientific << std::setprecision(12);
  try {
    // The bounded nightly uses the two coarsest W1/E1 meshes. A reference
    // campaign can request each section 5 mesh independently, splitting
    // the fine explicit finite-volume integrations across available jobs.
    // Mesh counts refer to faces on [1/4,3/4], hence h=1/(2*faces).
    if (argc == 4 && std::string(argv[1]) == "--orbit-faces") {
      const std::string requested = argv[2];
      for (unsigned faces : {16U, 32U, 64U, 128U, 256U, 512U}) {
        if (requested == std::to_string(faces)) {
          R::RunDevelopmentOrbit(faces, argv[3]);
          std::cout << "A5.1 shared-orbit resolution PASS\n";
          return 0;
        }
      }
      throw std::invalid_argument("W1/E1 require 16, 32, 64, 128, 256 or 512 faces");
    }
    if (argc==4 && std::string(argv[1])=="--fwe24-with-development") {
      R::RunCombinedFWE24(argv[2],argv[3]);
      std::cout << "FWE24 continuum reference PASS\nA5.1 development checks PASS\n";
      return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--fwe24") {
      R::RunFWE24Checks(argv[2], argv[3]);
      std::cout << "FWE24 continuum reference PASS\n";
      return 0;
    }
    if (argc > 2) throw std::invalid_argument("usage: continuum [output-directory] | --orbit-faces FACES output-directory | --fwe24 srcSEP output-directory");
    R::RunDevelopmentReference(argc == 2 ? argv[1] : nullptr);
  } catch (const std::exception& e) {
    std::cerr << "A5.1 development check: " << e.what() << '\n';
    return 1;
  }
  std::cout << "A5.1 development checks PASS\n";
}
