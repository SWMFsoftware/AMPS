// Feed the independent simulator's exported SI path records through the
// *same* deterministic accumulator used by the nominal chronology. The
// numerical simulator and the production driver are separate executables.
#include "../util/sep_finite_wave_a5_g4_score.h"
#include <exception>
#include <iostream>

int main(int argc, char** argv) {
  if (argc!=3) return 2;
  namespace G4=SEP::Validation::FiniteWaveEnergy::A5G4;
  try {
    G4::Score score(argv[1]);
    unsigned family,cuts,replica;
    G4::Sample sample;
    while (std::cin>>family>>cuts>>replica>>sample.events>>sample.plusEvents>>sample.plusJ>>sample.minusJ) {
      if (family>1) return 2;
      score.Add(family!=0,cuts,replica,sample);
    }
    if (!std::cin.eof()) return 2;
    const auto verdict=score.Write(argv[2]);
    std::cout << verdict.passedClasses << '/' << verdict.totalClasses << " class and "
              << verdict.passedMoments << '/' << verdict.totalMoments << " moment checks\n";
    return (verdict.passedClasses==82 && verdict.passedMoments==8)?0:1;
  } catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 2;
  }
}
