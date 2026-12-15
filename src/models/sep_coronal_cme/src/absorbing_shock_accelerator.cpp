#include "sep_coronal_cme/absorbing_shock_accelerator.h"

#include "sep_coronal_cme/constants.h"

#include <algorithm>
#include <cmath>

namespace SEP { namespace CoronalCME {
namespace {

constexpr double ProtonRestEnergyJ = Constants::kProtonMassKg *
    Constants::kSpeedOfLightMPerS * Constants::kSpeedOfLightMPerS;

bool PositiveFinite(double x) {
  return x > 0.0 && std::isfinite(x);
}

bool NonnegativeFinite(double x) {
  return x >= 0.0 && std::isfinite(x);
}

// Factor for outward escape through an absorber. The logarithmic form
// avoids overflow of exp(X) and preserves the strongly suppressed tail.
double LogEscapeFactor(double opticalDepth) {
  return -opticalDepth - std::log(-std::expm1(-opticalDepth));
}

double MomentumTimesSpeedJ(double kineticEnergyJ) {
  return kineticEnergyJ *
      (1.0 + ProtonRestEnergyJ / (kineticEnergyJ + ProtonRestEnergyJ));
}

// Mean elapsed fraction for an exponential removal process, conditional on
// removal within the substep. Near zero the exact expression subtracts
// diverging terms. Use its expansion and keep terms through cubic order.
double ConditionalRemovalTime(double opticalDepth) {
  if (opticalDepth < 1e-3)
    return 0.5 - opticalDepth * (1.0 / 12.0 -
                                 opticalDepth * opticalDepth / 720.0);
  // expm1(700) is representable. Above it the subtracted term is below
  // double precision relative to the first.
  if (opticalDepth > 700.0)
    return 1.0 / opticalDepth;
  return 1.0 / opticalDepth - 1.0 / std::expm1(opticalDepth);
}

}  // namespace

Core::Result<PlanarPrecursor> EvaluatePlanarAbsorbingPrecursor(
    double opticalDepth, double opticalDepthFraction, double compression) {
  using Result = Core::Result<PlanarPrecursor>;
  if (!(PositiveFinite(opticalDepth) && opticalDepthFraction >= 0.0 &&
        opticalDepthFraction <= 1.0 && std::isfinite(compression) &&
        compression > 1.0))
    return Result::Failure(Core::StatusCode::InvalidConfiguration,
        "absorbing precursor requires finite X>0, depth fraction in [0,1], and r>1");

  // For a constant shock-frame inflow solve u*f_x = (kappa*f_x)_x in
  // optical-depth coordinates. Scaled negative exponentials keep ratios
  // finite when both conventional positive exponentials overflow.
  const double fraction = opticalDepthFraction;
  const double phaseDensityRatio = std::exp(-opticalDepth * (1.0 - fraction)) *
      (std::expm1(-opticalDepth * fraction) / std::expm1(-opticalDepth));
  const double logEscape = LogEscapeFactor(opticalDepth);
  const double escapeFactor = std::exp(logEscape);
  const double q = 3.0 + 3.0 / (compression - 1.0);
  const double index = q * (1.0 + escapeFactor);
  if (!(NonnegativeFinite(phaseDensityRatio) && NonnegativeFinite(escapeFactor) &&
        std::isfinite(logEscape) && PositiveFinite(index)))
    return Result::Failure(Core::StatusCode::NumericalFailure,
                           "absorbing precursor exceeds arithmetic range");
  return Result::Success({phaseDensityRatio, escapeFactor, logEscape, index});
}

Core::Result<double> PlanarPrecursorOutwardCurrent(
    double opticalDepth, double inflowMPerS, double shockPhaseDensity,
    double boundaryPhaseDensity) {
  using Result = Core::Result<double>;
  if (!(PositiveFinite(opticalDepth) && PositiveFinite(inflowMPerS) &&
        NonnegativeFinite(shockPhaseDensity) &&
        NonnegativeFinite(boundaryPhaseDensity)))
    return Result::Failure(Core::StatusCode::InvalidConfiguration,
        "planar precursor current requires X>0, u1>0, and finite nonnegative densities");
  // Integrating the steady first-order equation gives outward current
  // u1*(f0-exp(X)*fD)/(exp(X)-1). Use an equivalent form evaluated
  // without a positive exponential, including when the current changes sign.
  const double difference = shockPhaseDensity - boundaryPhaseDensity;
  const double logEscape = LogEscapeFactor(opticalDepth);
  // Evaluate u1*|f0-fD|*G together to preserve a representable current even
  // when G underflows on its own. The exp and log arguments are
  // dimensionless numerical values in the caller's chosen consistent units.
  const double current = difference == 0.0 ?
      -inflowMPerS * boundaryPhaseDensity :
      std::fma(-inflowMPerS, boundaryPhaseDensity,
          std::copysign(std::exp(std::log(inflowMPerS) +
                                 std::log(std::abs(difference)) + logEscape),
                        difference));
  if (!std::isfinite(current))
    return Result::Failure(Core::StatusCode::NumericalFailure,
                           "planar precursor current exceeds arithmetic range");
  return Result::Success(current);
}

Core::Result<AbsorbingShockAdvance> AdvanceAbsorbingShockCohort(
    const ShockProtonCohort& initial, const AbsorbingShockSlice& slice,
    double durationS, double maximumFractionalEnergyStep,
    std::size_t maximumSubsteps) {
  using Result = Core::Result<AbsorbingShockAdvance>;
  if (!(NonnegativeFinite(initial.number) &&
        PositiveFinite(initial.kineticEnergyPerProtonJ) &&
        NonnegativeFinite(durationS) && PositiveFinite(maximumFractionalEnergyStep) &&
        maximumFractionalEnergyStep <= 1.0 && maximumSubsteps > 0 &&
        PositiveFinite(slice.upstreamInflowMPerS) &&
        PositiveFinite(slice.downstreamInflowMPerS) &&
        slice.upstreamInflowMPerS > slice.downstreamInflowMPerS &&
        PositiveFinite(slice.upstreamBohmFactorM2PerSJ) &&
        PositiveFinite(slice.downstreamBohmFactorM2PerSJ) &&
        PositiveFinite(slice.upstreamBoundaryDistanceM)))
    return Result::Failure(Core::StatusCode::InvalidConfiguration,
                           "invalid absorbing shock slice, cohort, or timestep");

  const double u1 = slice.upstreamInflowMPerS;
  const double u2 = slice.downstreamInflowMPerS;
  const double qMinusThree = 3.0 * (u2 / (u1 - u2));
  const double q = 3.0 + qMinusThree;
  const double a1 = slice.upstreamBohmFactorM2PerSJ;
  const double a2 = slice.downstreamBohmFactorM2PerSJ;
  // With kappa_i = a_i p v on each side, the residence e-folding time
  // is proportional to p v and dT/dt = p v/tau is constant on the slice.
  const double energyRateJPerS = (u1 - u2) / (3.0 * (a1/u1 + a2/u2));
  const double confinementJ = (u1 / a1) * slice.upstreamBoundaryDistanceM;
  if (!(PositiveFinite(energyRateJPerS) && PositiveFinite(confinementJ) &&
        PositiveFinite(qMinusThree) && PositiveFinite(q)))
    return Result::Failure(Core::StatusCode::NumericalFailure,
                           "shock slice rates exceed arithmetic range");

  AbsorbingShockAdvance result;
  result.retained = initial;
  // The initial energy of this interval depends on previous intervals.
  // Do not reset it in response to a new wave or compression state.
  result.retained.kineticEnergyPerProtonJ =
      std::fma(energyRateJPerS, durationS, initial.kineticEnergyPerProtonJ);
  if (!PositiveFinite(result.retained.kineticEnergyPerProtonJ))
    return Result::Failure(Core::StatusCode::NumericalFailure,
                           "shock age characteristic exceeds arithmetic range");

  long double workJ = 0.0L;
  double elapsed = 0.0;
  for (std::size_t step = 0; elapsed < durationS && result.retained.number > 0.0; ++step) {
    if (step >= maximumSubsteps)
      return Result::Failure(Core::StatusCode::NumericalFailure,
                             "absorbing shock substep limit reached");
    const double startJ = std::fma(energyRateJPerS, elapsed,
                                  initial.kineticEnergyPerProtonJ);
    const double remainingS = durationS - elapsed;
    const double dt = std::min(remainingS, maximumFractionalEnergyStep *
                                         (startJ / energyRateJPerS));
    const double next = dt == remainingS ? durationS : elapsed + dt;
    if (!(PositiveFinite(dt) && next > elapsed && next <= durationS))
      return Result::Failure(Core::StatusCode::NumericalFailure,
                             "shock substep is not representable");
    const double energyGainJ = energyRateJPerS * dt;
    const double pvJ = MomentumTimesSpeedJ(startJ + 0.5 * energyGainJ);
    const double X = confinementJ / pvJ;
    if (!PositiveFinite(X))
      return Result::Failure(Core::StatusCode::NumericalFailure,
                             "shock optical depth is not representable");

    // The exact coupled survival map with frozen midpoint hazards is
    // positive for all finite hazards. Separate the rates of removal to
    // the upstream absorber and downstream advection. These two losses
    // partition a single reduction of the cohort number.
    const double upstream = std::exp(std::log(q) + LogEscapeFactor(X));
    const double downstream = qMinusThree;
    const double total = upstream + downstream;
    const double attenuation = total * (energyGainJ / pvJ);
    if (!NonnegativeFinite(attenuation) || !PositiveFinite(total))
      return Result::Failure(Core::StatusCode::NumericalFailure,
                             "shock substep hazards exceed arithmetic range");
    const double removedFraction = -std::expm1(-attenuation);
    const double removedNumber = result.retained.number * removedFraction;
    const double dtMeanFraction = ConditionalRemovalTime(attenuation);
    const double upstreamNumber = removedNumber * (upstream / total);
    const double downstreamNumber = removedNumber * (downstream / total);
    if (removedNumber > 0.0)
      result.losses.push_back({std::fma(dtMeanFraction, dt, elapsed),
                               std::fma(dtMeanFraction, energyGainJ, startJ),
                               upstreamNumber, downstreamNumber});

    // Work is integrated against the changing population. The removal
    // energy above uses the *same* resolved exponential clock, so the
    // seed energy plus work balances retained and both loss energies.
    const double meanSurvival = attenuation > 0.0 ?
        removedFraction / attenuation : 1.0;
    workJ += static_cast<long double>(result.retained.number) * energyGainJ * meanSurvival;
    result.retained.number *= std::exp(-attenuation);
    elapsed = next;
  }
  result.accelerationWorkJ = static_cast<double>(workJ);
  if (!NonnegativeFinite(result.accelerationWorkJ))
    return Result::Failure(Core::StatusCode::NumericalFailure,
                           "shock acceleration work exceeds arithmetic range");
  return Result::Success(std::move(result));
}

} }  // namespace SEP::CoronalCME
