#include "sep_b8_legacy_rates.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace Rates = SEP::Turbulence::LegacyRates;
using SEP::Transport::StatusCode;

namespace {

struct ExpectedBin {
  double fraction = 0.0;
  double reconstructedPerS = 0.0;
  double continuumPerS = 0.0;
  double errorPerS = 0.0;
};

struct Reference {
  Rates::Background background;
  std::array<ExpectedBin, Rates::SpectralBins> bins;
  Rates::PanelMoments moments;
  double clock = 0.0;
  double integrated = 0.0;
  double continuumIntegrated = 0.0;
  double arithmeticTolerance = 0.0;
};

void Require(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

bool Close(long double actual, long double expected, long double relative) {
  return std::abs(actual - expected) <= relative * std::abs(expected);
}

Reference ReadReference() {
  // Packet values come from the frozen B6/B8 independent references. Their
  // pitch-space inner integral is separate from the production k integral.
  Reference reference;
  auto& bg = reference.background;
  Require(static_cast<bool>(std::cin >>
      bg.magneticFieldT >> bg.massDensityKgPerM3 >> bg.protonMassKg >>
      bg.protonChargeC >> bg.permeability >> bg.lightSpeedMPerS >>
      reference.clock >> reference.integrated >> reference.continuumIntegrated >>
      reference.arithmeticTolerance), "could not decode B8 reference header");
  for (auto& row : reference.bins) {
    Require(static_cast<bool>(std::cin >> row.fraction >> row.reconstructedPerS >>
        row.continuumPerS >> row.errorPerS), "could not decode B8 reference bins");
  }
  for (auto& panel : reference.moments) {
    Require(static_cast<bool>(std::cin >> panel.countSeconds >> panel.pitchCountSeconds),
            "could not decode B8 reference moments");
  }
  return reference;
}

Rates::PanelMoments PopulationMoments(const Reference& reference, int branch,
                                      double slope, bool split) {
  const auto population = Rates::MakeSmoothShell(reference.background, branch, 1.0, slope);
  Require(population.status.ok() && population.nodes.size() == 12 * Rates::SpeedPanels,
          "B8 weighted smooth shell does not fit the declared quadrature");
  Rates::PanelMoments moments{};
  for (const auto& node : population.nodes) {
    Rates::PathPiece piece;
    piece.hostParallelMPerS = node.hostParallelMPerS;
    piece.hostNormalMPerS = node.hostNormalMPerS;
    const double fractions[] = {0.3125, 0.6875};
    for (double duration : fractions) {
      piece.hostDurationS = split ? duration : 1.0;
      piece.signedFieldDisplacementM = piece.hostDurationS * node.hostParallelMPerS;
      piece.representedCount = node.representedDensityPerM3;
      Require(Rates::AddPathPiece(reference.background, branch, piece, &moments).ok(),
              "valid B8 path piece rejected");
      if (!split) break;
    }
  }
  return moments;
}

void ScoreSignedRates(const Reference& reference) {
  const auto edges = Rates::SpeedPanelEdges();
  for (std::size_t l = 0; l < edges.size(); ++l)
    Require(edges[l] == 1800000.0 + 6250.0 * l, "wrong B8 frozen speed panel");

  for (int branch : {-1, 1}) {
    for (double sign : {-1.0, 0.0, 1.0}) {
      const auto moments = PopulationMoments(reference, branch, sign * 0.2, false);
      for (std::size_t l = 0; l < moments.size(); ++l) {
        const auto& want = reference.moments[l];
        Require(Close(moments[l].countSeconds, want.countSeconds, 2e-12L),
                "B8 count does not cancel the host-slice and orbit-clock factors");
        Require(std::abs(moments[l].pitchCountSeconds - sign * want.pitchCountSeconds) <
                    2e-12L * want.countSeconds,
                "B8 first pitch moment disagrees with the prescribed population");
      }
      const auto rate = Rates::Evaluate(reference.background, 1.0, 1.0, moments,
                                        Rates::PopulationDomain::ControlledLinearPitch);
      Require(rate.status.ok(), "B8 controlled shell rate failed: " + rate.status.message);
      Require(Close(rate.waveClock, reference.clock, reference.arithmeticTolerance),
              "B8 branch clock disagrees with the explicit Lorentz factor");
      for (std::size_t j = 0; j < rate.binRatePerS.size(); ++j) {
        const auto& want = reference.bins[j];
        Require(Close(rate.binFraction[j], want.fraction, reference.arithmeticTolerance),
                "B8 clipped slab fraction mismatch at bin " + std::to_string(j));
        if (sign == 0.0) {
          Require(std::abs(rate.binRatePerS[j]) <= 3e-21, "B8 isotropic null is not resolved");
          continue;
        }
        Require(Close(rate.binRatePerS[j], sign * want.reconstructedPerS,
                      reference.arithmeticTolerance),
                "B8 same-panel replay mismatch before energy write at bin " + std::to_string(j));
        Require(std::abs(rate.binRatePerS[j] - sign * want.continuumPerS) <=
                    want.errorPerS + reference.arithmeticTolerance * std::abs(want.reconstructedPerS),
                "B8 finite-speed reconstruction exceeded the local continuum bound");
      }
      if (sign != 0.0) {
        long double continuumBound = 0.0L;
        for (const auto& bin : reference.bins)
          continuumBound += static_cast<long double>(bin.fraction) * bin.errorPerS;
        Require(Close(rate.integratedRatePerS, sign * reference.integrated,
                      reference.arithmeticTolerance), "B8 integrated same-panel replay failed");
        Require(std::abs(rate.integratedRatePerS - sign * reference.continuumIntegrated) <=
                    continuumBound + reference.arithmeticTolerance * std::abs(reference.integrated),
                "B8 integrated finite-speed error exceeds the spectrum-weighted local bound");
        Require(reference.bins[28].errorPerS < reference.bins[28].continuumPerS &&
                    sign * rate.binRatePerS[28] > 0.0, "B8 bin 28 sign is uncertified");
      }
    }
  }
  std::cout << "PASS B8 signs, null, support, 13 bin certificates and same-panel clock replay\n";
}

void ScoreResidence(const Reference& reference) {
  const auto total = PopulationMoments(reference, 1, 0.2, false);
  const auto split = PopulationMoments(reference, 1, 0.2, true);
  for (std::size_t l = 0; l < total.size(); ++l) {
    Require(Close(split[l].countSeconds, total[l].countSeconds, 1e-15L) &&
                Close(split[l].pitchCountSeconds, total[l].pitchCountSeconds, 1e-15L),
            "B8 uneven temporal subdivision changed residence");
  }

  // Stationary line coordinate with nonzero perpendicular velocity has
  // nonzero exposure. Its trajectory clock is gamma_A since dz_B=0.
  Rates::PathPiece piece;
  piece.hostNormalMPerS = 2008000.0;
  piece.hostDurationS = 0.5;
  piece.representedCount = 7.0;
  Rates::PanelMoments stationary{};
  Require(Rates::AddPathPiece(reference.background, 1, piece, &stationary).ok(),
          "stationary orbit outside the prepared speed panel");
  long double occupancySeconds = 0.0L;
  for (const auto& panel : stationary) occupancySeconds += panel.countSeconds;
  Require(Close(occupancySeconds, piece.representedCount * piece.hostDurationS / reference.clock, 1e-15L),
          "B8 lost a stationary, finite-duration path");

  // Coincident representatives with unequal weights must give the same
  // physical count and first pitch moments as the undivided orbit. Keep
  // the accepted time once per representative and split the count only.
  Rates::PanelMoments splitCount{};
  for (double weight : {2.25, 4.75}) {
    piece.representedCount = weight;
    Require(Rates::AddPathPiece(reference.background, 1, piece, &splitCount).ok(),
            "B8 coincident weight split rejected a prepared orbit");
  }
  for (std::size_t l = 0; l < splitCount.size(); ++l) {
    Require(Close(splitCount[l].countSeconds, stationary[l].countSeconds, 1e-15L) &&
                Close(splitCount[l].pitchCountSeconds, stationary[l].pitchCountSeconds, 1e-15L),
            "B8 splitting one represented count changed the reduced occupancy");
  }

  // Volume acts once on the reduced occupancy. Counting extra particles
  // and increasing volume by the same factor must leave both rates intact.
  auto doubled = total;
  for (auto& panel : doubled) {
    panel.countSeconds *= 2;
    panel.pitchCountSeconds *= 2;
  }
  for (const auto& pair : {std::make_pair(2.0, total), std::make_pair(4.0, doubled)}) {
    const auto rate = Rates::Evaluate(reference.background, pair.first, 1.0, pair.second,
                                      Rates::PopulationDomain::ControlledLinearPitch);
    Require(rate.status.ok() && Close(rate.integratedRatePerS, reference.integrated / 2,
                                      reference.arithmeticTolerance), "B8 density-volume scaling failed");
  }
  std::cout << "PASS B8 residence clock, unequal path subdivisions, coincident count split and fixed-density scaling\n";
}

struct PopulationReference {
  double integrated = 0.0;
  Rates::PanelMoments moments{};
  std::array<double, Rates::SpectralBins> perBin{};
};

PopulationReference ReadPopulationReference() {
  PopulationReference result;
  Require(static_cast<bool>(std::cin >> result.integrated),
          "could not decode B8 population integrated rate");
  for (auto& panel : result.moments)
    Require(static_cast<bool>(std::cin >> panel.countSeconds >> panel.pitchCountSeconds),
            "could not decode B8 population moments");
  for (double& bin : result.perBin)
    Require(static_cast<bool>(std::cin >> bin), "could not decode B8 population bin rate");
  return result;
}

void ScorePopulationConvergence(const Reference& reference) {
  double density = 0.0;
  Require(static_cast<bool>(std::cin >> density) && density == 1.0,
          "could not decode B8 fixed-density convergence target");
  const auto limiting = ReadPopulationReference();
  long double previousMoment = std::numeric_limits<long double>::infinity();
  long double previousRate = previousMoment, previousIntegrated = previousMoment;
  for (int speedNodes : {2, 4, 6}) {
    std::size_t particles = 0;
    Require(static_cast<bool>(std::cin >> particles) &&
        particles == 2 * speedNodes * Rates::SpeedPanels,
        "wrong B8 particle population size for the prescribed quadrature");
    const auto expected = ReadPopulationReference();
    Rates::PanelMoments measured{};
    for (std::size_t i = 0; i < particles; ++i) {
      // Every independent particle row represents the full duration of a
      // one-second piece in a unit volume. Thus the reduced count-seconds
      // also read the represented wave-frame density numerically.
      Rates::PathPiece path;
      Require(static_cast<bool>(std::cin >> path.hostParallelMPerS >>
                                path.hostNormalMPerS >> path.representedCount),
              "could not decode B8 independent quadrature particle");
      path.hostDurationS = 1.0;
      path.signedFieldDisplacementM = path.hostParallelMPerS;
      Require(Rates::AddPathPiece(reference.background, 1, path, &measured).ok(),
              "B8 rejected a particle from the fixed-density convergence packet");
    }
    long double count = 0.0L, errorMoment = 0.0L;
    for (std::size_t l = 0; l < measured.size(); ++l) {
      const auto& actual = measured[l];
      const auto& wanted = expected.moments[l];
      const auto& exact = limiting.moments[l];
      Require(Close(actual.countSeconds, wanted.countSeconds, 2e-12L) &&
                  Close(actual.pitchCountSeconds, wanted.pitchCountSeconds, 2e-12L),
              "B8 population count or pitch occupancy disagrees with the independent packet");
      count += actual.countSeconds;
      errorMoment = std::max(errorMoment, std::abs(actual.countSeconds - exact.countSeconds));
      errorMoment = std::max(errorMoment,
                             std::abs(actual.pitchCountSeconds - exact.pitchCountSeconds));
    }
    Require(Close(count, density, 2e-15L),
            "B8 increasing particle count changed the represented density");
    const auto rates = Rates::Evaluate(reference.background, 1.0, 1.0, measured,
                                       Rates::PopulationDomain::ControlledLinearPitch);
    Require(rates.status.ok() && Close(rates.integratedRatePerS, expected.integrated,
                                       reference.arithmeticTolerance),
            "B8 population integrated rate disagrees with its independent same-panel replay");
    long double errorRate = 0.0L;
    for (std::size_t j = 0; j < rates.binRatePerS.size(); ++j) {
      Require(Close(rates.binRatePerS[j], expected.perBin[j], reference.arithmeticTolerance),
              "B8 population bin rate disagrees with its independent same-panel replay");
      if (limiting.perBin[j] != 0.0)
        errorRate = std::max(errorRate, std::abs(static_cast<long double>(rates.binRatePerS[j]) /
                                                limiting.perBin[j] - 1.0L));
    }
    const long double errorIntegrated = std::abs(static_cast<long double>(rates.integratedRatePerS) /
                                                 limiting.integrated - 1.0L);
    // Only the speed population is refined here. Compare to the exact
    // speed-panel mean, with no change in panel width or scattering law.
    Require(errorMoment < previousMoment && errorRate < previousRate &&
                errorIntegrated < previousIntegrated,
            "B8 fixed-density moments and rates do not converge as particle quadrature increases");
    previousMoment = errorMoment;
    previousRate = errorRate;
    previousIntegrated = errorIntegrated;
    std::cout << "PASS B8 " << particles << " particles at fixed density"
              << std::scientific << std::setprecision(6)
              << " max moment error " << errorMoment
              << " max bin relative rate error " << errorRate
              << " integrated relative rate error " << errorIntegrated << '\n';
  }
}

template<class PitchLaw>
Rates::PanelMoments AngularMoments(const Reference& reference, double speed, PitchLaw law) {
  // The four-node angular rule integrates moments of these degree-two
  // and degree-three wave-frame distributions exactly. Convert the nodes
  // to host velocities and host-slice counts before the native-rate kernel
  // applies its particle clock and recovers the wave-frame measure.
  constexpr double nodes[] = {0.3399810435848563, 0.8611363115940526};
  constexpr double weights[] = {0.6521451548625461, 0.3478548451374538};
  constexpr int branch = -1;
  const auto& b = reference.background;
  const double c = b.lightSpeedMPerS;
  const double boost = branch * b.magneticFieldT / std::sqrt(b.permeability * b.massDensityKgPerM3);
  Rates::PanelMoments out{};
  for (int i = 0; i < 2; ++i) {
    for (int sign : {-1, 1}) {
      const double mu = sign * nodes[i];
      const double parallel = branch * speed * mu;
      const double denominator = 1.0 + boost * parallel / (c * c);
      Rates::PathPiece piece;
      piece.hostParallelMPerS = (parallel + boost) / denominator;
      piece.hostNormalMPerS = reference.clock * speed *
          std::sqrt(1.0 - mu * mu) / denominator;
      piece.signedFieldDisplacementM = piece.hostParallelMPerS;
      piece.hostDurationS = 1.0;
      piece.representedCount = weights[i] * law(mu) * denominator / (2 * reference.clock);
      Require(Rates::AddPathPiece(b, branch, piece, &out).ok(),
              "B8 angular-control particles do not reside in the speed shell");
    }
  }
  return out;
}

void ScoreDomain(const Reference& reference) {
  constexpr double low = 2e-8, high = 8e-7;
  const double inf = std::numeric_limits<double>::infinity();
  const auto edge = Rates::SpectralEdgesPerM()[29];
  Require(Rates::FindSupportedBin(std::nextafter(low, 0.0)) == -1 &&
              Rates::FindSupportedBin(low) == 6 &&
              Rates::FindSupportedBin(std::nextafter(low, inf)) == 6 &&
              Rates::FindSupportedBin(std::nextafter(high, 0.0)) == 40 &&
              Rates::FindSupportedBin(high) == 40 &&
              Rates::FindSupportedBin(std::nextafter(high, inf)) == -1 &&
              Rates::FindSupportedBin(std::nextafter(edge, 0.0)) == 28 &&
              Rates::FindSupportedBin(edge) == 29 &&
              Rates::FindSupportedBin(std::nextafter(edge, inf)) == 29,
          "B8 physical cutoff or shared edge misclassified its binary64 neighbors");

  // The two angular laws 1+0.1*mu and 1+0.1*mu-0.3*P3(mu) have
  // identical count and first moments. Admission cannot be inferred from
  // convergence, positivity or comparison of those two moments.
  const auto linear = AngularMoments(reference, 2001000.0, [](double mu) {
    return 1 + 0.1 * mu;
  });
  const auto nonlinear = AngularMoments(reference, 2001000.0, [](double mu) {
    return 1 + 0.1 * mu - 0.3 * (5 * mu * mu - 3) * mu / 2;
  });
  for (std::size_t l = 0; l < linear.size(); ++l)
    Require(std::abs(linear[l].countSeconds - nonlinear[l].countSeconds) < 1e-15L &&
                std::abs(linear[l].pitchCountSeconds - nonlinear[l].pitchCountSeconds) < 1e-15L,
            "B8 matched-moment control has unequal first two moments");
  const auto admitted = Rates::Evaluate(reference.background, 1.0, 1.0, linear,
                                        Rates::PopulationDomain::ControlledLinearPitch);
  Require(admitted.status.ok() && admitted.integratedRatePerS > 0.0,
          "B8 rejected the linear-pitch member of the control pair");
  auto rejected = Rates::Evaluate(reference.background, 1.0, 1.0, nonlinear,
                                  Rates::PopulationDomain::Uncertified);
  Require(rejected.status.code == StatusCode::UnsupportedConfiguration,
          "B8 admitted nonempty input solely by nonnegative reconstructed distribution");

  const Rates::PanelMoments empty{};
  auto emptyResult = Rates::Evaluate(reference.background, 1.0, 1.0, empty,
                                     Rates::PopulationDomain::Uncertified);
  Require(emptyResult.status.ok() && emptyResult.integratedRatePerS == 0.0 &&
              std::all_of(emptyResult.binRatePerS.begin(), emptyResult.binRatePerS.end(),
                          [](double rate) { return rate == 0.0; }),
          "B8 empty interval was rejected or generated residual source");
  std::cout << "PASS B8 support and internal-edge neighbors, domain guard and empty source\n";
}

void ScoreHarmonicDomain(const Reference& reference) {
  // These are the controlled monoenergetic B6 slab probes, at k=3a in
  // the leading-order B6 frame convention. They use a fractional energy
  // rate, with no amplitude factor of two. The smooth B8 source scores
  // host rates separately with the exact wave-clock factor.
  constexpr double speed = 2e6, beta = 0.3, pitch = 1.0/3;
  constexpr double exposureS = 183074.08136699092;
  constexpr double frozenHalfDifferencePerS = 1.6975763097575274e-7;
  constexpr double frozenGap = 4.829668232438982e-4;
  const auto& b = reference.background;
  const double va = b.magneticFieldT / std::sqrt(b.permeability * b.massDensityKgPerM3);
  // The reconstructed shape has legitimate nonnegative first moments.
  // A certificate based only on those moments would miss the quadratic
  // term, which changes the Eq. (10) derivative at the two resonances.
  for (double dipole : {0.0, 0.2}) {
    // The B6 shell speed lies exactly on a B8 panel edge. Use an
    // interior speed for the admission test so rounding the Lorentz
    // transformation cannot split opposite pitches across panels.
    // The independent history below still uses the exact B6 shell.
    const auto moments = AngularMoments(reference, speed+1.0, [dipole](double mu) {
      return (1 + dipole*mu + beta*mu*mu) / (1 + beta/3);
    });
    int occupied = 0;
    for (const auto& panel : moments) {
      if (panel.countSeconds == 0) continue;
      ++occupied;
      Require(Close(panel.countSeconds, 1, 1e-14) &&
              std::abs(panel.pitchCountSeconds-dipole/(3*(1+beta/3))) < 1e-14,
              "B8 harmonic-control quadrature lost its normalized count or pitch moment");
    }
    Require(occupied == 1, "B8 harmonic-control admission must exercise one interior panel");
    const auto refusal = Rates::Evaluate(b, 1.0, 1.0, moments,
                                         Rates::PopulationDomain::Uncertified);
    Require(refusal.status.code == StatusCode::UnsupportedConfiguration,
            "B8 admitted a non-linear harmonic-control population");

    // n_SEP=1 m^-3 and dF/dmu=(dipole+2 beta mu)/(1+beta/3)
    // times the normalized shell. Evaluate the two independent resonant
    // rates at mu=+/-1/3. Half the initial branch energy is in each mode.
    const double prefactor = std::acos(-1.0)*b.protonChargeC*b.magneticFieldT*speed /
        (4*b.massDensityKgPerM3*va) * pitch*(1-pitch*pitch)/(1+beta/3);
    const double gLower = prefactor*(dipole-2*beta*pitch);
    const double gUpper = prefactor*(dipole+2*beta*pitch);
    const double halfDifference = (gUpper-gLower)/2;
    Require(Close(halfDifference, frozenHalfDifferencePerS, 1e-13),
            "B8 harmonic splitting disagrees with frozen B6 rates");
    Require(dipole == 0 ? gLower == -gUpper : std::abs(gLower) < 1e-21,
            "B8 even or mixed control has the wrong harmonic signs");

    // Integrate dE_h/dt=g_h E_h independently for the two modes (RK4
    // stability polynomial). Compare their sum to the equal-rate
    // branch prediction and to the analytic cosh and frozen B6 gap.
    constexpr int steps = 256;
    const auto evolve = [steps, exposureS](double rate) {
      const double z = rate*exposureS/steps;
      const double rk4 = 1 + z*(1 + z*(0.5 + z*(1.0/6 + z/24)));
      return 0.5*std::pow(rk4,steps);
    };
    const double meanHistory = std::exp((gUpper+gLower)*exposureS/2);
    const double measuredGap = (evolve(gLower)+evolve(gUpper))/meanHistory - 1;
    const double identityGap = std::cosh(halfDifference*exposureS) - 1;
    Require(Close(identityGap, frozenGap, 2e-12) &&
            std::abs(measuredGap-identityGap) <= 2e-13,
            "B8 separate two-harmonic evolution lost the cosh gap");
    std::cout << "PASS B8 " << (dipole == 0 ? "even" : "mixed")
              << " harmonic rejection, rates " << gLower << ' ' << gUpper
              << " s^-1 and relative history gap " << measuredGap << '\n';
  }
}

void ScoreHistories(const Reference& reference) {
  const auto moments = PopulationMoments(reference, 1, 0.2, false);
  const auto rates = Rates::Evaluate(reference.background, 1.0, 1.0, moments,
                                     Rates::PopulationDomain::ControlledLinearPitch);
  Require(rates.status.ok(), "B8 frozen smooth-shell source failed");
  const double t = 0.01 / reference.continuumIntegrated;
  for (int sign : {-1, 1}) {
    long double predictedResolved = 0.0L, resolved = 0.0L;
    for (std::size_t j = 0; j < rates.binRatePerS.size(); ++j) {
      const auto& want = reference.bins[j];
      predictedResolved += want.fraction * std::exp(sign * want.reconstructedPerS * t);
      resolved += rates.binFraction[j] * std::exp(sign * rates.binRatePerS[j] * t);
    }
    const double predictedIntegrated = std::exp(sign * reference.integrated * t);
    const double integrated = std::exp(sign * rates.integratedRatePerS * t);
    const long double gap = resolved / integrated - 1;
    Require(std::abs(gap - (predictedResolved / predictedIntegrated - 1)) < 1e-13L &&
                gap > 1.0e-4L, "B8 frozen source lost its resolved/integrated history difference");
  }
  std::cout << "PASS B8 frozen-distribution growth and damping histories\n";
}

}  // namespace

int main() {
  try {
    const auto reference = ReadReference();
    ScoreSignedRates(reference);
    ScoreResidence(reference);
    ScoreDomain(reference);
    ScoreHarmonicDomain(reference);
    ScoreHistories(reference);
    ScorePopulationConvergence(reference);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "FAIL B8 standalone: " << error.what() << '\n';
    return 1;
  }
}
