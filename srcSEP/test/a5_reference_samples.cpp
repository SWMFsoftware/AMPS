#include "sep_finite_wave_a5_simulator.h"

#include <chrono>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace S = SEP::Validation::FiniteWaveEnergy::A5Simulator;

namespace {

void Row(const S::Trial& x) {
  std::cout << x.waveT[0] << ',' << x.waveT[1] << ',' << x.deltaVarianceT << ','
            << x.wave2T[0] << ',' << x.wave2T[1] << ',' << x.deltaVariance2T << ','
            << x.meanEnergyJ << ',' << x.events << ',' << x.plusEvents << ',' << x.fallback
            << ',' << x.depletions << ',' << x.redraws;
}

} // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 4) throw std::invalid_argument("usage: a5-reference-samples MODE BEGIN COUNT");
    const std::string mode = argv[1];
    const auto begin = std::stoull(argv[2]), count = std::stoull(argv[3]);
    const auto start = std::chrono::steady_clock::now();
    std::cout << std::scientific << std::setprecision(17);
    if (mode == "limits") {
      const auto error = S::CheckDepletionLimit();
      std::cout << error[0] << ',' << error[1] << '\n';
      return error[0] <= 2e-6 && error[1] <= 2e-6 ? 0 : 1;
    }

    // Effective seeds are reserved here before sampling, with no overlap
    // between pilots, validation, or the engine. The K10/cached controls
    // deliberately use the same seed and replica IDs as their paired trial.
    const bool f2 = mode == "f2-64" || mode == "f2-256";
    const bool p1 = mode == "p1";
    const bool pair = mode == "pair-2" || mode == "pair-4";
    const bool depletion = mode == "depletion-2" || mode == "depletion-4";
    if (!f2 && !p1 && !pair && !depletion && mode != "g4-1" && mode != "g4-2" && mode != "g4-4")
      throw std::invalid_argument("unknown simulator fixture");
    const auto fixture = f2 ? S::Fixture::F2 : p1 ? S::Fixture::P1 : pair ? S::Fixture::G4Pair :
                         depletion ? S::Fixture::G4Depletion : S::Fixture::G4;
    const std::size_t n = mode == "f2-256" ? 256 : f2 || p1 ? 64 : pair ? 2 : 1;
    const unsigned cuts = f2 || p1 ? (f2 ? 1 : 2) : unsigned(mode.back() - '0');
    const double h = f2 || p1 ? 1.0 / 256 : 1.0 / 32;
    constexpr std::uint64_t PilotF2Seed = UINT64_C(0x6bf7c210a5000000);
    constexpr std::uint64_t PilotP1Seed = UINT64_C(0x6bf7c210a5100040);
    constexpr std::uint64_t TreeSeed = UINT64_C(0xf18810b5a5200000);
    const std::uint64_t seed = f2 ? PilotF2Seed + n : p1 ? PilotP1Seed :
        TreeSeed + static_cast<std::uint64_t>(fixture) * 16 + cuts;

    std::cout << "id,plus_T,minus_T,dvar_T,plus_2T,minus_2T,dvar_2T,mean_E,events,plus_events,fallback,depletions,redraws";
    if (p1 || depletion) {
      std::cout << ",control_plus_T,control_minus_T,control_dvar_T,control_plus_2T,control_minus_2T,"
                   "control_dvar_2T,control_mean_E,control_events,control_plus_events,control_fallback,"
                   "control_depletions,control_redraws";
    }
    std::cout << '\n';
    std::uint64_t events = 0;
    for (std::uint64_t i = 0; i < count; ++i) {
      const auto trial = S::Simulate(fixture, n, cuts, h, seed, begin + i);
      std::cout << begin + i << ',';
      Row(trial);
      events += trial.events;
      if (p1 || depletion) {
        const auto control = S::Simulate(fixture, n, cuts, h, seed, begin + i, depletion, p1);
        std::cout << ',';
        Row(control);
        events += control.events;
      }
      std::cout << '\n';
    }
    if (!std::cout) throw std::runtime_error("cannot write replica output");
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cerr << mode << " seed=" << seed << " begin=" << begin << " count=" << count
              << " elapsed_s=" << seconds << " events=" << events << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "A5.7 simulator: " << e.what() << '\n';
    return 1;
  }
}
