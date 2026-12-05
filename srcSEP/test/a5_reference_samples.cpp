#include "sep_finite_wave_a5_simulator.h"

#include <chrono>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace S = SEP::Validation::FiniteWaveEnergy::A5Simulator;

namespace {

// Inputs are identifiers, not signed counters. std::stoull alone accepts
// "-1" and a numeric prefix of a malformed string, which could silently
// change the replica interval or select a different random stream.
std::uint64_t Unsigned(const std::string& input) {
  const bool hex = input.size() > 2 && input.substr(0, 2) == "0x";
  const std::size_t start = hex ? 2 : 0;
  const char* digits = hex ? "0123456789abcdefABCDEF" : "0123456789";
  if (input.empty() || input.find_first_not_of(digits, start) != std::string::npos)
    throw std::invalid_argument("expected an unsigned integer");
  return std::stoull(input, nullptr, hex ? 16 : 10);
}

void Row(const S::Trial& x) {
  std::cout << x.waveT[0] << ',' << x.waveT[1] << ',' << x.deltaVarianceT << ','
            << x.wave2T[0] << ',' << x.wave2T[1] << ',' << x.deltaVariance2T << ','
            << x.meanEnergyJ << ',' << x.events << ',' << x.plusEvents << ',' << x.fallback
            << ',' << x.depletions << ',' << x.redraws;
}

} // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 4 && argc != 7)
      throw std::invalid_argument("usage: a5-reference-samples MODE BEGIN COUNT [N INVERSE_H SEED]");
    const std::string mode = argv[1];
    const auto begin = Unsigned(argv[2]), count = Unsigned(argv[3]);
    if (count && count - 1 > std::numeric_limits<std::uint64_t>::max() - begin)
      throw std::invalid_argument("replica interval wraps");
    const bool explicitDeck = mode == "f2-reference" || mode == "p1-reference";
    if (explicitDeck != (argc == 7))
      throw std::invalid_argument("explicit F2/P1 reference requires N, inverse pitch step and seed");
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
    const bool f2 = mode == "f2-64" || mode == "f2-256" || mode == "f2-reference";
    const bool p1 = mode == "p1" || mode == "p1-reference";
    const bool pair = mode == "pair-2" || mode == "pair-4";
    const bool depletion = mode == "depletion-2" || mode == "depletion-4";
    if (!f2 && !p1 && !pair && !depletion && mode != "g4-1" && mode != "g4-2" && mode != "g4-4")
      throw std::invalid_argument("unknown simulator fixture");
    const auto fixture = f2 ? S::Fixture::F2 : p1 ? S::Fixture::P1 : pair ? S::Fixture::G4Pair :
                         depletion ? S::Fixture::G4Depletion : S::Fixture::G4;
    const auto n = explicitDeck ? Unsigned(argv[4]) :
                   mode == "f2-256" ? 256 : f2 || p1 ? 64 : pair ? 2 : 1;
    const unsigned cuts = f2 || p1 ? (f2 ? 1 : 2) : unsigned(mode.back() - '0');
    const auto inverseH = explicitDeck ? Unsigned(argv[5]) : f2 || p1 ? 256 : 32;
    // §3.3 changes N at fixed physical represented population, W and
    // horizon; h changes only the local moment-matched stencil. Retain
    // P1's accepted 64 particles and h=1/256 for the material comparison.
    if (explicitDeck && ((p1 && (n != 64 || inverseH != 256)) ||
        (f2 && ((n != 16 && n != 64 && n != 256 && n != 1024) ||
                (inverseH != 128 && inverseH != 256)))))
      throw std::invalid_argument("unsupported A5 reference N or inverse pitch step");
    const double h = 1.0 / static_cast<double>(inverseH);
    constexpr std::uint64_t PilotF2Seed = UINT64_C(0x6bf7c210a5000000);
    constexpr std::uint64_t PilotP1Seed = UINT64_C(0x6bf7c210a5100040);
    constexpr std::uint64_t TreeSeed = UINT64_C(0xf18810b5a5200000);
    const std::uint64_t seed = explicitDeck ? Unsigned(argv[6]) : f2 ? PilotF2Seed + n : p1 ? PilotP1Seed :
        TreeSeed + static_cast<std::uint64_t>(fixture) * 16 + cuts;

    std::cout << "id,plus_T,minus_T,dvar_T,plus_2T,minus_2T,dvar_2T,mean_E,events,plus_events,fallback,depletions,redraws";
    if (p1 || depletion) {
      std::cout << ",control_plus_T,control_minus_T,control_dvar_T,control_plus_2T,control_minus_2T,"
                   "control_dvar_2T,control_mean_E,control_events,control_plus_events,control_fallback,"
                   "control_depletions,control_redraws";
    }
    if (explicitDeck) {
      std::cout << ",delta_mean_T_J";
      if (f2) std::cout << ",delta_mean_2T_J";
    }
    std::cout << '\n';
    std::uint64_t events = 0;
    for (std::uint64_t i = 0; i < count; ++i) {
      const auto trial = S::Simulate(fixture, n, cuts, h, seed, begin + i, false, false, explicitDeck);
      std::cout << begin + i << ',';
      Row(trial);
      events += trial.events;
      if (p1 || depletion) {
        const auto control = S::Simulate(fixture, n, cuts, h, seed, begin + i, depletion, p1);
        std::cout << ',';
        Row(control);
        events += control.events;
      }
      if (explicitDeck) {
        std::cout << ',' << trial.deltaMeanJ[0];
        if (f2) std::cout << ',' << trial.deltaMeanJ[1];
      }
      std::cout << '\n';
    }
    if (!std::cout) throw std::runtime_error("cannot write replica output");
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cerr << mode << " seed=" << seed << " begin=" << begin << " count=" << count
              << " particles=" << n << " inverse_h=" << inverseH
              << " elapsed_s=" << seconds << " events=" << events << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "A5.7 simulator: " << e.what() << '\n';
    return 1;
  }
}
