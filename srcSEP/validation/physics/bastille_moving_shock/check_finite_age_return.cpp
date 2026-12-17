// BDAY-ABCD-C301 grades the constant-coefficient part of the proposed
// return path. The thin test driver uses the production Parker endpoint
// and absorbing bridge. It does not evolve or inject a sheath population.
#include "sep_absorbing_bridge.h"
#include "sep_parker_core.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {

namespace Transport = SEP::Transport;

constexpr double driftMPerS = 4.e5;
constexpr double diffusionM2PerS = 1.6e14;
constexpr double speedMPerS = 2.4e7;
constexpr double momentumKgMPerS = 4.e-20;
constexpr double distanceUnitM = diffusionM2PerS / driftMPerS;
constexpr double timeUnitS = diffusionM2PerS / (driftMPerS * driftMPerS);
constexpr std::array<double, 3> stopS{{0.25 * timeUnitS, timeUnitS, 4. * timeUnitS}};
constexpr std::uint64_t seed = 2026121703;
constexpr std::uint64_t trials = 131072;
constexpr double acceptance = 0.01;
constexpr double familyAlpha = 0.05;
constexpr unsigned familySize = 2 * 2 * 3 * 3 + 1;

class UniformDiffusion final : public Transport::SpatialDiffusionProvider {
 public:
  Transport::SpatialDiffusionSample Evaluate(double, double) const override {
    Transport::SpatialDiffusionSample sample;
    sample.status = Transport::Status::Ok();
    sample.valueState = Transport::CoefficientPhysics::ValueState::Finite;
    sample.kappaParallelM2PerS = diffusionM2PerS;
    sample.provenance = "uniform shock-frame return fixture";
    return sample;
  }
};

// Reflection principle for a drifted Brownian particle a distance x from
// a fixed absorbing shock. Both arguments of the Gaussian CDF and the signed
// image weight are dimensionless. The image term accounts for collisions
// that a check of the final position alone misses. The reference uses no
// bridge, time discretization or pseudo-random draws.
double FiniteAgeReturn(double x, double drift, double t) {
  const double width = std::sqrt(4. * diffusionM2PerS * t);
  return 0.5 * std::erfc((x + drift * t) / width) +
         0.5 * std::exp(-drift * x / diffusionM2PerS) *
             std::erfc((x - drift * t) / width);
}

void Require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

struct PulseCounts {
  std::array<std::uint64_t, stopS.size()> firstHitByCut{};
  std::uint64_t endpointOnly = 0;
  std::uint64_t escapedThroughAbsorber = 0;
  std::uint64_t surviving = 0;
};

PulseCounts PropagatePulse(double distanceM, double drift, unsigned steps,
                          unsigned group) {
  const UniformDiffusion provider;
  // Arc length increases away from the shock. Reversing drift tests the
  // convention without changing the coordinate or diffusion coefficient.
  const Transport::ParkerBackground background(drift, 0., 0.);
  const double dtS = stopS.back() / steps;
  PulseCounts counts;
  for (std::uint64_t i = 0; i < trials; ++i) {
    const std::uint64_t label = group * trials + i + 1;
    Transport::ParkerState particle(distanceM, momentumKgMPerS);
    double firstHitS = stopS.back() + dtS;
    for (unsigned step = 0; step < steps; ++step) {
      // A marker key depends on its identity and interval, never on rank,
      // iteration order or the variable RNG consumption of the bridge.
      Transport::KeyedRandomStream endpoint(seed, label, 111, step);
      Transport::KeyedRandomStream bridge(seed, label, 112, step);
      const auto proposed = Transport::AdvanceParker(particle, background,
          speedMPerS, dtS, provider, endpoint);
      if (!proposed.status.ok()) throw std::runtime_error(proposed.status.message);
      if (steps == 1 && proposed.state.arcLengthM <= 0.) ++counts.endpointOnly;
      const auto passage = Transport::AbsorbingLinearBridge(particle.arcLengthM,
          proposed.state.arcLengthM, diffusionM2PerS * dtS, bridge);
      if (!passage.status.ok()) throw std::runtime_error(passage.status.message);
      if (passage.hit) {
        firstHitS = (step + passage.fraction) * dtS;
        ++counts.escapedThroughAbsorber;
        // Ownership terminates at the first crossing for the absorbing
        // fixture. The unconsumed interval never enters the downstream tally.
        break;
      }
      // Falsify any unhandled crossing that would move a retained marker
      // into the initially empty side of the absorber.
      Require(proposed.state.arcLengthM > 0., "nonabsorbed marker reached the other side");
      Require(proposed.state.momentumKgMPerS == momentumKgMPerS,
              "uniform divergence-free section changed momentum");
      particle = proposed.state;
    }
    if (firstHitS > stopS.back()) ++counts.surviving;
    for (std::size_t cut = 0; cut < stopS.size(); ++cut)
      if (firstHitS <= stopS[cut]) ++counts.firstHitByCut[cut];
  }
  Require(counts.escapedThroughAbsorber == counts.firstHitByCut.back() &&
          counts.surviving + counts.escapedThroughAbsorber == trials,
          "absorbed and surviving marker counts do not close");
  return counts;
}

} // namespace

int main() {
  const auto start = std::chrono::steady_clock::now();
  std::cout << std::setprecision(17);
  try {
    // A Hoeffding interval per Bernoulli mean is valid even for a sparse
    // cell. The union bound permits shared markers across time cuts. One
    // extra coordinate covers the endpoint-only control. The gate checks
    // the entire simultaneous interval against the absolute margin.
    const double halfWidth = std::sqrt(std::log(2. * familySize / familyAlpha) /
                                      (2. * trials));
    double worst = 0.;
    unsigned group = 0;
    unsigned controls = 0;
    for (unsigned steps : {1U, 8U}) {
      for (double drift : {driftMPerS, -driftMPerS}) {
        for (double distanceRatio : {0.25, 1., 3.}) {
          const double distanceM = distanceRatio * distanceUnitM;
          const auto counts = PropagatePulse(distanceM, drift, steps, group++);
          for (std::size_t cut = 0; cut < stopS.size(); ++cut) {
            const double observed = double(counts.firstHitByCut[cut]) / trials;
            const double reference = FiniteAgeReturn(distanceM, drift, stopS[cut]);
            const double side = std::abs(observed - reference) + halfWidth;
            worst = std::max(worst, side);
            std::cout << "METRIC BDAY-ABCD-C301 steps=" << steps
                      << " drift_m_s=" << drift << " distance_m=" << distanceM
                      << " age_s=" << stopS[cut] << " first_hits=" << counts.firstHitByCut[cut]
                      << " N=" << trials << " estimate=" << observed
                      << " reference=" << reference << " family_half_width=" << halfWidth
                      << " error_upper=" << side << " margin=" << acceptance << '\n';
          }
          if (steps == 1 && drift == driftMPerS && distanceRatio == 1.) {
            // The synthetic pulse must distinguish three plausible but
            // incorrect treatments at preselected cuts. Test interval
            // exclusion, including sampling error, rather than point signs.
            const double early = double(counts.firstHitByCut.front()) / trials;
            const double middle = double(counts.firstHitByCut[1]) / trials;
            const double endpoint = double(counts.endpointOnly) / trials;
            const std::array<double, 3> distanceToWrongLaw{{
                std::abs(early - std::exp(-distanceRatio)) - halfWidth,
                std::abs(middle - FiniteAgeReturn(distanceM, -drift, stopS[1])) - halfWidth,
                std::abs(endpoint - FiniteAgeReturn(distanceM, drift, stopS.back())) -
                    halfWidth}};
            std::cout << "METRIC BDAY-ABCD-C301 infinite_age_error_lower="
                      << distanceToWrongLaw[0] << " wrong_sign_error_lower="
                      << distanceToWrongLaw[1] << " endpoint_only_error_lower="
                      << distanceToWrongLaw[2] << '\n';
            controls = std::count_if(distanceToWrongLaw.begin(), distanceToWrongLaw.end(),
                                     [](double lower) { return lower > acceptance; });
          }
        }
      }
    }
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    const bool pass = worst <= acceptance && controls == 3;
    std::cout << "[BDAY-ABCD-C301] " << (pass ? "PASS" : "FAIL")
              << " finite-age Parker return, seed=" << seed
              << " coordinates=" << familySize - 1
              << " family_alpha=" << familyAlpha << " max_error_upper=" << worst
              << " margin=" << acceptance << " controls_excluded=" << controls
              << " wall_s=" << seconds << '\n';
    return pass ? 0 : 1;
  } catch (const std::exception& error) {
    std::cerr << "[BDAY-ABCD-C301] ERROR " << error.what() << '\n';
    return 2;
  }
}
