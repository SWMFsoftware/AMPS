// A5 D12 cost-only probe. Input momenta are draws from the conditioned F2
// Gaussian in the two wave-frame invariants, expressed in plasma-frame SI.
// Reuse the common F2/P1 initial spectrum, but advance the A4 cell directly:
// the F2 field, volume and Alfven speed are fixed; only collision payments
// change W. No wave or particle observable is emitted for this timing seed.
#include "fwe29_p1.h"
#include "fwe29_p1_fixture.h"
#include <chrono>
#include <iostream>
#include <stdexcept>
namespace E = SEP::Validation::FiniteWaveEnergy::A4;
int main() {
  try {
    unsigned n = 0;
    if (!(std::cin >> n) || (n != 64 && n != 256))
      throw std::invalid_argument("expected the F2 population size");
    const auto deck = MakeFwe29P1State();
    E::Config cfg;
    cfg.seed = UINT64_C(0x4657452601000000) + n;
    cfg.spectrum = deck.engines.at(0).spectrum;
    std::vector<E::ParticleInput> inputs;
    for (unsigned i = 0; i < n; ++i) {
      auto p = deck.engines[0].particles[0].input;
      p.key = i;
      p.weight = 4e6 / n;
      if (!(std::cin >> p.particle.parallelMomentumKgMPerS >> p.particle.perpendicularMomentumKgMPerS))
        throw std::runtime_error("incomplete F2 plasma-frame input");
      inputs.push_back(p);
    }
    E::Cell cell;
    const auto start = std::chrono::steady_clock::now();
    auto result = E::Initialize(cfg, inputs, &cell);
    if (!result.status.ok()) throw std::runtime_error(result.status.message);
    for (int cut = 1; cut <= 2; ++cut) {
      do {
        result = E::Advance(&cell, cut * Fwe29P1Deck::T);
        if (!result.status.ok()) throw std::runtime_error(result.status.message);
      } while (result.jumped);
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now()-start;
    std::cout << "particles,replica_seconds\n" << n << ',' << elapsed.count() << '\n';
  } catch (const std::exception& e) {std::cerr << e.what() << '\n'; return 1;}
}
