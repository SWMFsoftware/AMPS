#include "sep_a5_g4_qualification.h"
#include "sep_a5_g4_deck.h"
#include "src/general/input/amps_input_digest.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
constexpr unsigned Replicas = 65536;
constexpr double RelativeRateLimit = 128.0 * std::numeric_limits<double>::epsilon();

void CheckPhysicalFixture(const std::string& sourceRoot) {
  // Both the full ensemble and the bounded detector must use the reviewed
  // physical inputs. Reading a stale deck must fail before any path runs.
  std::ifstream deck(sourceRoot + "/validation/physics/a5_g4_fixture.json", std::ios::binary);
  const std::string bytes((std::istreambuf_iterator<char>(deck)), {});
  if (!deck.is_open() || deck.bad() || AMPS::InputDigest::Sha256Hex(bytes) != G4Physical::Sha256)
    throw std::ios_base::failure("missing or stale G4 physical fixture");
}

// A class count and a summed magnetic moment can stay unchanged when two
// replica histories are exchanged. Store the physical terminal summary in
// replica-index order for the per-case SHA. Integer words and IEEE binary64
// joules use big-endian bytes, independent of the machine's storage order.
void AppendWord(std::string& bytes, std::uint64_t word) {
  for (int bits=56; bits>=0; bits-=8)
    bytes.push_back(static_cast<char>((word >> bits) & 0xff));
}
void AppendJoules(std::string& bytes, double energy) {
  static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t),
                "FWE27 terminal-state fingerprint requires IEEE binary64");
  std::uint64_t word;
  std::memcpy(&word, &energy, sizeof(word));
  AppendWord(bytes, word);
}
}

bool G4Qualification::Passed() const {
  return paths == 4u*Replicas && ratesPass && compressionPass &&
         statistics.totalClasses == 82 && statistics.passedClasses == 82 &&
         statistics.totalMoments == 8 && statistics.passedMoments == 8;
}

G4Qualification RunG4Qualification(const std::string& sourceRoot, const std::string& artifactDirectory,
                                   std::uint64_t seed, G4Control control) {
  // Verify the independent class probabilities and truncated E[Y], E[Y²]
  // before drawing any native event. The deterministic denominator witness
  // exercises exactly the implementation that subsequently scores each arm.
  CheckPhysicalFixture(sourceRoot);
  A5G4::Score score(sourceRoot);
  A5G4::Score::CheckDenominator();
  G4Qualification result;
  const std::string path = artifactDirectory + "/FWE27-cut-audits.csv";
  std::ofstream audit;
  audit.exceptions(std::ios::failbit | std::ios::badbit);
  audit.open(path);
  audit << "fixture,K,seed,paths,rate_checks,wave_checks,maximum_relative_rate_difference,"
           "relative_rate_limit,maximum_wave_difference_over_operand_allowance,ordered_replica_sha256\n";
  audit << std::setprecision(std::numeric_limits<double>::max_digits10);
  for (bool pair : {false, true}) {
    for (unsigned cuts : {2u, 4u}) {
      const G4Ensemble ensemble(pair, cuts, control);
      double maxRate = 0.0, maxCompression = 0.0;
      std::uint64_t rateChecks = 0, waveChecks = 0;
      // Every material half-step reads all four channels per particle and
      // all four wave components, including zeros. K14 deliberately has
      // just one full material stage per cut instead of two halves.
      const unsigned expectedWaves = 4*cuts*(control == G4Control::K14 ? 1 : 2);
      const unsigned expectedRates = expectedWaves*(pair ? 2 : 1);
      std::string summaries;
      summaries.reserve(5*sizeof(std::uint64_t)*Replicas);
      for (unsigned replica = 0; replica < Replicas; ++replica) {
        // Add one independent path even if n > d: the scored variable is
        // Y_b=W_b 1(n<=d), not a conditional energy of retained paths.
        // Number of plus marks n+ distinguishes how the two branches paid.
        const auto x = ensemble.Run(seed, replica);
        score.Add(pair, cuts, replica, {x.events, x.plusEvents, x.plusJ, x.minusJ});
        AppendWord(summaries, replica);
        AppendWord(summaries, x.events);
        AppendWord(summaries, x.plusEvents);
        AppendJoules(summaries, x.plusJ);
        AppendJoules(summaries, x.minusJ);
        // Independent cut rates must match lambda from A2/A3 at 128 eps.
        // The compression check tests W' = exp(-H dt/2) W in joules,
        // using the arithmetic bound computed from each spectral-work map.
        if (!std::isfinite(x.maximumRateRelative) || x.maximumRateRelative > RelativeRateLimit ||
            x.rateChecks != expectedRates) result.ratesPass = false;
        if (!std::isfinite(x.maximumCompressionBoundFraction) || x.maximumCompressionBoundFraction > 1.0 ||
            x.compressionChecks != expectedWaves) result.compressionPass = false;
        maxRate = std::max(maxRate, x.maximumRateRelative);
        maxCompression = std::max(maxCompression, x.maximumCompressionBoundFraction);
        rateChecks += x.rateChecks;
        waveChecks += x.compressionChecks;
      }
      audit << (pair ? "G4-2" : "G4") << ',' << cuts << ',' << seed << ',' << Replicas << ','
            << rateChecks << ',' << waveChecks << ',' << maxRate << ',' << RelativeRateLimit << ','
            << maxCompression << ',' << AMPS::InputDigest::Sha256Hex(summaries) << '\n';
      result.maximumRateRelative = std::max(result.maximumRateRelative, maxRate);
      result.maximumCompressionBoundFraction = std::max(result.maximumCompressionBoundFraction, maxCompression);
      result.paths += Replicas;
      result.rateChecks += rateChecks;
      result.compressionChecks += waveChecks;
    }
  }
  audit.close();
  result.statistics = score.Write(artifactDirectory);
  result.statistics.artifacts.push_back(path);
  return result;
}

bool G4CutProbe(const std::string& sourceRoot, const std::string& directory,
                G4Control mode, std::uint64_t seed) {
  if (mode != G4Control::K15 && mode != G4Control::DoubleCompression)
    throw std::invalid_argument("the deterministic probe accepts K15 or double-compression");
  // Even this one-replica comparison uses the reviewed fixture and law.
  CheckPhysicalFixture(sourceRoot);
  A5G4::Score references(sourceRoot);
  A5G4::Score::CheckDenominator();
  std::ofstream out;
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out.open(directory + "/FWE27-cut-control.csv");
  out << "pair,K,seed,replica,nominal_rate_rel,control_rate_rel,"
         "nominal_compression_bound_fraction,control_compression_bound_fraction\n"
      << std::setprecision(std::numeric_limits<double>::max_digits10);
  bool detectedEverywhere = true;
  for (bool pair : {false, true}) {
    for (unsigned cuts : {2u, 4u}) {
      // Identical keyed clocks isolate the altered rule. EvaluateRates
      // independently reconstructs each signed channel hazard per second.
      // The other identity propagates the magnetic energy in joules as
      // W_end = exp(-H*tau) W_start over one material half-step.
      const auto nominal = G4Ensemble(pair, cuts, G4Control::Nominal).Run(seed, 0);
      const auto fault = G4Ensemble(pair, cuts, mode).Run(seed, 0);
      if (!(nominal.maximumRateRelative <= RelativeRateLimit && nominal.maximumCompressionBoundFraction <= 1 &&
            nominal.rateChecks == 8*(pair ? 2u : 1u)*cuts && nominal.compressionChecks == 8*cuts &&
            fault.rateChecks == nominal.rateChecks && fault.compressionChecks == nominal.compressionChecks))
        throw std::runtime_error("invalid paired baseline or deterministic cut coverage");
      const bool struckRate = fault.maximumRateRelative > RelativeRateLimit;
      const bool struckCompression = fault.maximumCompressionBoundFraction > 1;
      const bool detected = mode == G4Control::K15 ? struckRate && !struckCompression :
                                                      struckCompression && !struckRate;
      detectedEverywhere = detectedEverywhere && detected;
      out << pair << ',' << cuts << ',' << seed << ",0," << nominal.maximumRateRelative << ','
          << fault.maximumRateRelative << ',' << nominal.maximumCompressionBoundFraction << ','
          << fault.maximumCompressionBoundFraction << '\n';
    }
  }
  out.close();
  return detectedEverywhere;
}
} } } }
