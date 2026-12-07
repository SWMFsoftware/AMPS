// Read-only adapter for the same acceptance order used by the linked
// Gauss stage. The independent oracle supplies enclosed work and the
// decisions from the GaussAdmission adapter. No live particle is moved.
#include "gauss_trial.h"
#include <array>
#include <iomanip>
#include <iostream>

int main() {
  namespace Trial=PIC::FieldSolver::Electromagnetic::ECSIM::GaussTrial;
  double initial=0;
  while (std::cin>>initial) {
    std::array<Trial::Decreases,7> work;
    for (auto& w:work)
      if (!(std::cin>>w.predicted.lo>>w.predicted.hi>>w.actual.lo>>w.actual.hi
              >>w.full.lo>>w.full.hi>>w.geometry>>w.material)) return 2;
    size_t i=0;
    // Replay the pilot's default 1/4 decrease ratio and six halvings.
    auto result=Trial::Search(initial,.25,6,[&](double){return work.at(i++);});
    for (const auto& a:result.attempts)
      std::cout<<static_cast<int>(a.verdict)<<' ';
    std::cout<<'\n';
  }
  return std::cin.eof() ? 0 : 2;
}
