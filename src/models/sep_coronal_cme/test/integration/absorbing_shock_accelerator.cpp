#include "sep_coronal_cme/absorbing_shock_accelerator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace C = SEP::CoronalCME;
namespace {
using Real = long double;
constexpr Real MeV = 1.602176634e-13L;
constexpr Real Mass = 1.67262192369e-27L;
constexpr Real LightSpeed = 299792458.0L;
constexpr Real Rest = Mass * LightSpeed * LightSpeed;

void Require(bool good, const std::string& message) {
  if (!good)
    throw std::runtime_error(message);
}

void Match(Real actual, Real expected, Real tolerance, const std::string& label) {
  if (!std::isfinite(actual) || !std::isfinite(expected) ||
      std::abs(actual - expected) > tolerance) {
    std::cerr << std::setprecision(18) << label << " actual=" << actual
              << " expected=" << expected << " tolerance=" << tolerance << '\n';
    throw std::runtime_error(label);
  }
}

C::AbsorbingShockAdvance Step(C::ShockProtonCohort cohort,
                              C::AbsorbingShockSlice slice, double dt,
                              double maximumFraction = 0.001) {
  auto advanced = C::AdvanceAbsorbingShockCohort(cohort, slice, dt,
                                                maximumFraction, 200000);
  Require(advanced.ok(), advanced.status.message);
  return std::move(advanced.value);
}

void SteadyPlane() {
  // Verify the absorbing boundary conditions, numerical tails and the
  // shock jump across the full proposed compression/optical-depth grid.
  // Long-double reference directly exponentiates the positive optical
  // depths and independently evaluates the steady shock-current slope.
  for (double r : {1.05, 1.5, 2.0, 3.0, 4.0}) {
    for (double x : {0.01, 0.1, 1.0, 10.0, 100.0, 1000.0}) {
      const Real X = x;
      // Where long double has the same exponent range as double, the
      // X=1000 oracle needs asymptotic bounds. Its log-current correction
      // is < exp(-1000)/(1-exp(-1000)), and all three interior densities
      // are bounded by 2*exp(-250). Either bound is far below the test
      // tolerance. On platforms with wider exponents keep the exact form.
      const bool exact = X < std::log(std::numeric_limits<Real>::max()) - 1;
      const Real scale = exact ? std::expm1(X) : 0;
      const Real exponent = (3 * r / (Real(r) - 1)) / (-std::expm1(-X));
      for (double xi : {0.0, 0.25, 0.5, 0.75, 1.0}) {
        const auto at = C::EvaluatePlanarAbsorbingPrecursor(x, xi, r);
        Require(at.ok(), at.status.message);
        const Real density = exact ? std::expm1(X * xi) / scale : (xi == 1 ? 1 : 0);
        Match(at.value.phaseDensityRatio, density, 1e-9L,
              "steady phase-density profile");
        Match(at.value.logEscapeFactor, exact ? -std::log(scale) : -X, 1e-8L,
              "log current in the suppressed tail");
        if (x <= 100)
          Match(at.value.escapeFactor, 1 / scale, 1e-8L / scale,
                "relative escape factor");
        Match(at.value.shockPhaseDensityIndex, exponent, 1e-10L * exponent,
              "shock jump slope");
      }
      const double densityAtZeroFlux = std::exp(-x);
      for (double imposedDensity : {0.0, 0.5 * densityAtZeroFlux,
                                    densityAtZeroFlux, 2 * densityAtZeroFlux, 1.0}) {
        const auto actual = C::PlanarPrecursorOutwardCurrent(x, 1.0, 1.0,
                                                            imposedDensity);
        Require(actual.ok(), actual.status.message);
        const Real expected = exact ? (1 - std::exp(X) * Real(imposedDensity)) / scale
                                    : -Real(imposedDensity);
        Match(actual.value, expected, 1e-8L, "finite-boundary signed current");
      }
    }
  }
}

// Independent higher-resolution ODE reference for time-dependent retained
// number and accumulated number/energy at both exits. The number and
// energy deficits of the reduced equation emerge from integrating these
// rates directly. The reference does not use the production hazard split,
// the analytic substep moment or the equivalent energy-only pv expression.
// Energies are in joules externally. Rescale moments to MeV during
// integration so all reported tolerances apply to comparable magnitudes.
enum Moment { Retained, Upstream, Downstream, UpEnergy, DownEnergy, Work, Size };
using Moments = std::array<Real, Size>;

Real EnergyRate(const C::AbsorbingShockSlice& s) {
  const Real u1 = s.upstreamInflowMPerS;
  const Real u2 = s.downstreamInflowMPerS;
  return (u1 - u2) /
         (3 * (Real(s.upstreamBohmFactorM2PerSJ)/u1 +
               Real(s.downstreamBohmFactorM2PerSJ)/u2));
}

Moments Rate(C::AbsorbingShockSlice s, Real energyJ, Real number) {
  const Real momentum = std::sqrt(energyJ * (energyJ + 2 * Rest)) / LightSpeed;
  const Real v = momentum * LightSpeed * LightSpeed / (energyJ + Rest);
  const Real k1 = s.upstreamBohmFactorM2PerSJ * momentum * v;
  const Real k2 = s.downstreamBohmFactorM2PerSJ * momentum * v;
  const Real u1 = s.upstreamInflowMPerS;
  const Real u2 = s.downstreamInflowMPerS;
  const Real residenceS = 3 * (k1/u1 + k2/u2) / (u1 - u2);
  const Real X = u1 * s.upstreamBoundaryDistanceM / k1;
  const Real upstream = number * (3 * u1 / (u1-u2)) /
                        (std::expm1(X) * residenceS);
  const Real downstream = number * (3 * u2 / (u1-u2)) / residenceS;
  return {-upstream - downstream, upstream, downstream,
          upstream * energyJ / MeV, downstream * energyJ / MeV,
          number * momentum * v / residenceS / MeV};
}

Moments Reference(C::ShockProtonCohort cohort, C::AbsorbingShockSlice slice,
                  Real durationS, unsigned subdivisions) {
  Moments state{cohort.number, 0, 0, 0, 0, 0};
  const Real h = durationS / subdivisions;
  const Real energyGain = EnergyRate(slice);
  const auto rate = [&](Real t, Real number) {
    return Rate(slice, cohort.kineticEnergyPerProtonJ + t * energyGain, number);
  };
  for (unsigned i = 0; i < subdivisions; ++i) {
    const Real t = i * h;
    const Moments a = rate(t, state[Retained]);
    const Moments b = rate(t + h/2, state[Retained] + h*a[Retained]/2);
    const Moments c = rate(t + h/2, state[Retained] + h*b[Retained]/2);
    const Moments d = rate(t + h, state[Retained] + h*c[Retained]);
    for (std::size_t j = 0; j < state.size(); ++j)
      state[j] += (h/6) * (a[j] + 2*b[j] + 2*c[j] + d[j]);
  }
  return state;
}

Moments Measure(const C::AbsorbingShockAdvance& result, double durationS) {
  Moments sums{result.retained.number, 0, 0, 0, 0, result.accelerationWorkJ / MeV};
  double previousEpoch = 0;
  for (const auto& loss : result.losses) {
    Require(loss.elapsedTimeS >= previousEpoch && loss.elapsedTimeS <= durationS,
            "nonmonotone or out-of-bounds loss epoch");
    Require(loss.upstreamProtonNumber >= 0.0 && loss.downstreamProtonNumber >= 0.0,
            "negative loss weight");
    previousEpoch = loss.elapsedTimeS;
    sums[Upstream] += loss.upstreamProtonNumber;
    sums[Downstream] += loss.downstreamProtonNumber;
    sums[UpEnergy] += loss.upstreamProtonNumber * (loss.kineticEnergyPerProtonJ / MeV);
    sums[DownEnergy] += loss.downstreamProtonNumber * (loss.kineticEnergyPerProtonJ / MeV);
  }
  return sums;
}

void Balance(C::ShockProtonCohort initial, C::AbsorbingShockAdvance result,
             double dt, const std::string& label) {
  const Moments m = Measure(result, dt);
  Match(initial.number, m[Retained] + m[Upstream] + m[Downstream],
        1e-10L * initial.number, label + " number balance");
  const Real incoming = initial.number * (initial.kineticEnergyPerProtonJ / MeV) + m[Work];
  Match(incoming, result.retained.number * (result.retained.kineticEnergyPerProtonJ / MeV) +
                  m[UpEnergy] + m[DownEnergy], 1e-10L * incoming,
        label + " kinetic energy balance");
}

C::AbsorbingShockSlice Nominal() {
  // Fixed near-Earth illustrative scales in SI, without any event fit.
  return {608300.0, 166700.0, 2.11e26, 9.17e25, 1e8};
}

void AgeBudgetAndSpectrum() {
  // A steady population crossing a diagnostic momentum level has
  // flux F/S equal to survival of a cohort taken to that level. Its
  // accumulated losses are therefore the integrated release spectrum.
  // Compare ordinary moments and truncated CDFs on both sides.
  for (double compression : {1.05, 1.5, 2.0, 3.0, 4.0}) {
    auto slice = Nominal();
    slice.downstreamInflowMPerS = slice.upstreamInflowMPerS / compression;
    const C::ShockProtonCohort seed{4.0, double(0.1L * MeV)};
    const Real gain = EnergyRate(slice);
    Moments productionTotal{}, referenceTotal{};
    for (const Real target : {0.35L, 0.7L, 1.4L, 3.0L}) {
      const double duration = (target * MeV - seed.kineticEnergyPerProtonJ) / gain;
      const auto advanced = Step(seed, slice, duration);
      Balance(seed, advanced, duration, "constant slice");
      Match(advanced.retained.kineticEnergyPerProtonJ / MeV, target, 1e-10L * target,
            "constant-state age characteristic");
      const Moments actual = Measure(advanced, duration);
      const Moments reference = Reference(seed, slice, duration, 9000);
      for (std::size_t j = 0; j < actual.size(); ++j)
        Match(actual[j], reference[j], 4e-5L * std::abs(reference[j]) + 1e-10L,
              "steady spectrum and independent forward quadrature");
      if (target == 0.7L) {
        productionTotal = actual;
        referenceTotal = reference;
      } else if (target == 3.0L) {
        // Ignore numerical tails only when the denominator is unresolved.
        for (auto j : {Upstream, Downstream})
          if (reference[j] > 1e-8L)
            Match(productionTotal[j] / actual[j], referenceTotal[j] / reference[j],
                  4e-5L, "truncated release spectrum CDF");
      }
    }
  }
}

void TimeHistoryAndRefinement() {
  auto a = Nominal();
  auto b = a;
  b.upstreamBoundaryDistanceM /= 6.0;
  b.upstreamInflowMPerS *= 0.8;
  auto c = b;
  c.upstreamBohmFactorM2PerSJ *= 1.5;
  c.downstreamBohmFactorM2PerSJ *= 1.5;
  const C::ShockProtonCohort early{1.0, double(0.1L * MeV)};
  const double firstS = 2500.0, secondS = 3000.0, thirdS = 1500.0;

  const auto first = Step(early, a, firstS);
  const auto second = Step(first.retained, b, secondS);
  const auto third = Step(second.retained, c, thirdS);
  Balance(early, first, firstS, "first window");
  Balance(first.retained, second, secondS, "changed confinement");
  Balance(second.retained, third, thirdS, "after seed source stops");
  Require(third.retained.number > 0.0 && third.retained.number < first.retained.number,
          "later source-off interval must leave a consistent retained population");

  // A second injected cohort starts at the seed energy at the second
  // epoch, while the earlier cohort has reached higher momentum. This
  // independent reference exposes a reset or instantaneous new slope.
  const C::ShockProtonCohort late{3.0, early.kineticEnergyPerProtonJ};
  const auto later = Step(late, b, secondS);
  Require(later.retained.kineticEnergyPerProtonJ < second.retained.kineticEnergyPerProtonJ,
          "cohorts with different birth times cannot share an age");
  Match(third.retained.kineticEnergyPerProtonJ / MeV,
        (early.kineticEnergyPerProtonJ +
         firstS * EnergyRate(a) + secondS * EnergyRate(b) + thirdS * EnergyRate(c)) / MeV,
        1e-10L, "cumulative time-dependent age");

  const Moments reference = Reference(first.retained, b, secondS, 5000);
  const auto coarse = Measure(Step(first.retained, b, secondS, 0.03), secondS);
  const auto finer = Measure(Step(first.retained, b, secondS, 0.008), secondS);
  const auto final = Measure(second, secondS);
  for (auto j : {Retained, Upstream, Downstream, UpEnergy, DownEnergy, Work}) {
    const Real coarseError = std::abs(coarse[j] - reference[j]);
    const Real fineError = std::abs(finer[j] - reference[j]);
    const Real finalError = std::abs(final[j] - reference[j]);
    Require(fineError <= 0.25L * coarseError + 1e-13L &&
                finalError <= 0.25L * fineError + 1e-13L,
            "midpoint hazards must converge with the energy substep");
    Match(final[j], reference[j], 1e-5L * std::abs(reference[j]) + 1e-11L,
          "varying shock chronology and energy budget");
  }
}

void FailureAndZeroInterval() {
  const auto slice = Nominal();
  const C::ShockProtonCohort seed{2.0, double(0.1L * MeV)};
  const auto zero = Step(seed, slice, 0.0);
  Require(zero.retained.number == seed.number &&
              zero.retained.kineticEnergyPerProtonJ == seed.kineticEnergyPerProtonJ &&
              zero.losses.empty() && zero.accelerationWorkJ == 0.0,
          "zero interval must be an exact no-op");
  auto invalid = slice;
  invalid.downstreamInflowMPerS = invalid.upstreamInflowMPerS;
  Require(!C::AdvanceAbsorbingShockCohort(seed, invalid, 1.0, 0.01, 100).ok(),
          "noncompressive jump must refuse");
  const auto unfinished = C::AdvanceAbsorbingShockCohort(seed, slice, 1000.0, 1e-6, 1);
  Require(!unfinished.ok() && unfinished.value.retained.number == 0.0 &&
              unfinished.value.losses.empty(),
          "work exhaustion must leave an unpublished candidate");
  Require(!C::EvaluatePlanarAbsorbingPrecursor(0.0, 0.5, 3.0).ok(),
          "zero optical depth must refuse");
}

}  // namespace

int main() {
  unsigned failed = 0;
  for (const auto& test : {std::pair{"absorbing-shock-plane", &SteadyPlane},
                         std::pair{"absorbing-shock-age-budget", &AgeBudgetAndSpectrum},
                         std::pair{"absorbing-shock-history", &TimeHistoryAndRefinement},
                         std::pair{"absorbing-shock-refusal", &FailureAndZeroInterval}}) {
    try {
      test.second();
      std::cout << "PASS " << test.first << '\n';
    } catch (const std::exception& error) {
      ++failed;
      std::cerr << "FAIL " << test.first << ": " << error.what() << '\n';
    }
  }
  return failed ? 1 : 0;
}
