#include "sep_finite_wave_harness.h"

#include <cmath>
#include <limits>
#include <utility>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace {

using Transport::Status;
using Transport::StatusCode;

bool Positive(long double value) {
  return value > 0 && std::isfinite(value);
}

bool Nonnegative(long double value) {
  return value >= 0 && std::isfinite(value);
}

bool ValidRates(const JumpRates& rates) {
  return Nonnegative(rates.minusPerS) && Nonnegative(rates.plusPerS) &&
      std::isfinite(rates.minusPerS + rates.plusPerS);
}

bool StoppedNode(std::size_t node, std::size_t nodeCount) {
  return node == 0 || node == nodeCount - 1;
}

StoppedStep FailedStep(StatusCode code, const char* message) {
  StoppedStep result;
  result.status = Status::Error(code, message);
  return result;
}

} // namespace

bool JumpMarkIsRepresentable(const JumpRates& rates) {
  const long double total = rates.minusPerS + rates.plusPerS;
  if (!ValidRates(rates) || total == 0) return false;
  if (rates.minusPerS == 0 || rates.plusPerS == 0) return true;
  // KeyedRandomStream uses the open grid U=k*2^-53, for
  // 1<=k<=2^53-1. With U<pPlus, the first grid point must allow a plus
  // mark and the last point must allow a minus mark.
  constexpr long double minimumDraw = std::numeric_limits<double>::epsilon() / 2.0L;
  const long double pPlus = rates.plusPerS / total;
  return pPlus > minimumDraw && pPlus <= 1 - minimumDraw;
}

Status MatchMoments(long double hMinus, long double hPlus,
                    GeneratorCoefficients coefficients, JumpRates* output) {
  if (!output || !Positive(hMinus) || !Positive(hPlus) ||
      !Nonnegative(coefficients.diffusion) ||
      !std::isfinite(coefficients.drift)) {
    return Status::Error(StatusCode::InvalidArgument,
                         "invalid stopped jump lengths or generator");
  }
  const long double width = hMinus + hPlus;
  // Match q+ h+ - q- h- = b and q+ h+^2 + q- h-^2 = 2D.
  // Steps have coordinate units, so both rates are inverse seconds. The
  // finite-product checks reject a mesh whose moments cannot be resolved.
  const long double plusDenominator = hPlus * width;
  const long double minusDenominator = hMinus * width;
  const long double twiceDiffusion = 2 * coefficients.diffusion;
  const long double plusNumerator =
      std::fma(coefficients.drift, hMinus, twiceDiffusion);
  const long double minusNumerator =
      std::fma(-coefficients.drift, hPlus, twiceDiffusion);
  if (!Positive(plusDenominator) || !Positive(minusDenominator) ||
      !Nonnegative(plusNumerator) || !Nonnegative(minusNumerator)) {
    return Status::Error(StatusCode::UnresolvedCoefficient,
                         "infeasible rates on the declared stopped mesh");
  }
  JumpRates rates;
  rates.plusPerS = plusNumerator / plusDenominator;
  rates.minusPerS = minusNumerator / minusDenominator;
  if (!ValidRates(rates) ||
      (plusNumerator > 0 && rates.plusPerS == 0) ||
      (minusNumerator > 0 && rates.minusPerS == 0)) {
    return Status::Error(StatusCode::UnresolvedCoefficient,
                         "stopped jump rates cannot be represented");
  }
  *output = rates;
  return Status::Ok();
}

Status BuildUniformChain(
    long double lower, long double upper, std::size_t intervals,
    const std::function<GeneratorCoefficients(long double)>& coefficients,
    StoppedChain* output) {
  if (!output || !coefficients || intervals < 2 ||
      intervals == std::numeric_limits<std::size_t>::max() ||
      !std::isfinite(lower) || !std::isfinite(upper) || !(upper > lower)) {
    return Status::Error(StatusCode::InvalidArgument, "invalid stopped mesh");
  }
  StoppedChain result;
  result.nodes.resize(intervals + 1);
  result.rates.resize(intervals + 1);
  result.nodes.front() = lower;
  result.nodes.back() = upper;
  for (std::size_t index = 1; index < intervals; ++index) {
    // Evaluate each coordinate from its index to avoid accumulating an
    // endpoint drift under repeated addition of the nominal spacing.
    result.nodes[index] = lower + (upper - lower) *
        (static_cast<long double>(index) / intervals);
  }
  for (std::size_t index = 1; index < intervals; ++index) {
    const long double coordinate = result.nodes[index];
    const long double hMinus = coordinate - result.nodes[index - 1];
    const long double hPlus = result.nodes[index + 1] - coordinate;
    const auto status = MatchMoments(hMinus, hPlus, coefficients(coordinate),
                                     &result.rates[index]);
    if (!status.ok()) {
      return status;
    }
  }
  // The endpoint rates stay exactly zero. The physical coefficients of an
  // interior generator may have a nonzero endpoint limit, as in FWE02.
  *output = std::move(result);
  return Status::Ok();
}

Status SolveStopped(const StoppedChain& chain, StoppedSolution* output) {
  const std::size_t count = chain.nodes.size();
  if (!output || count < 2 || count != chain.rates.size()) {
    return Status::Error(StatusCode::InvalidArgument,
                         "invalid stopped-chain solve input");
  }
  for (std::size_t index = 0; index < count; ++index) {
    if (!std::isfinite(chain.nodes[index]) || !ValidRates(chain.rates[index]) ||
        (index > 0 && !(chain.nodes[index] > chain.nodes[index - 1]))) {
      return Status::Error(StatusCode::InvalidArgument,
                           "invalid node or rates in stopped chain");
    }
    const auto& rate = chain.rates[index];
    if (StoppedNode(index, count) && (rate.plusPerS != 0 || rate.minusPerS != 0)) {
      return Status::Error(StatusCode::InvalidArgument,
                           "a stopped-chain endpoint has outgoing rates");
    }
  }
  // A nearest-neighbor node can reach an endpoint only along a sequence
  // of nonzero links pointing toward it. Check this graph property before
  // factorization so floating-point roundoff cannot give a spurious
  // positive pivot for a closed communicating class.
  std::size_t rightmostLowerReachable = 0;
  while (rightmostLowerReachable < count - 2 &&
         chain.rates[rightmostLowerReachable + 1].minusPerS > 0) {
    ++rightmostLowerReachable;
  }
  std::size_t leftmostUpperReachable = count - 1;
  while (leftmostUpperReachable > 1 &&
         chain.rates[leftmostUpperReachable - 1].plusPerS > 0) {
    --leftmostUpperReachable;
  }
  if (leftmostUpperReachable > rightmostLowerReachable + 1) {
    return Status::Error(StatusCode::UnresolvedCoefficient,
                         "stopped chain has a closed interior class");
  }
  StoppedSolution result;
  result.lowerHitProbability.assign(count, 0);
  result.meanExitTimeS.assign(count, 0);
  result.lowerHitProbability.front() = 1;
  std::vector<long double> upperFactor(count, 0);
  for (std::size_t index = 1; index < count - 1; ++index) {
    // For Q=q-+q+, the backward systems at an interior node are
    // P_i - (q-/Q)P_{i-1} - (q+/Q)P_{i+1}=0 and the same LHS for
    // T_i with 1/Q [s] on the RHS. Eliminate the lower diagonal once
    // for both RHSs. T=0 at both endpoints and P=1,0 respectively.
    const auto& rate = chain.rates[index];
    const long double total = rate.minusPerS + rate.plusPerS;
    if (!Positive(total)) {
      return Status::Error(StatusCode::UnresolvedCoefficient,
                           "stopped chain cannot exit an interior node");
    }
    const long double lower = rate.minusPerS / total;
    const long double upper = rate.plusPerS / total;
    const long double pivot = std::fma(-lower, upperFactor[index - 1], 1.0L);
    if (!Positive(pivot)) {
      return Status::Error(StatusCode::UnresolvedCoefficient,
                           "nonpositive pivot in stopped-chain solve");
    }
    upperFactor[index] = upper / pivot;
    result.lowerHitProbability[index] =
        (lower * result.lowerHitProbability[index - 1]) / pivot;
    result.meanExitTimeS[index] = (1 / total +
        lower * result.meanExitTimeS[index - 1]) / pivot;
  }
  for (std::size_t index = count - 2; index > 0; --index) {
    const auto upper = upperFactor[index];
    result.lowerHitProbability[index] +=
        upper * result.lowerHitProbability[index + 1];
    result.meanExitTimeS[index] += upper * result.meanExitTimeS[index + 1];
    const auto probability = result.lowerHitProbability[index];
    if (!Nonnegative(probability) || probability > 1 ||
        !Positive(result.meanExitTimeS[index])) {
      return Status::Error(StatusCode::UnresolvedCoefficient,
                           "stopped-chain solution cannot be represented");
    }
  }
  *output = std::move(result);
  return Status::Ok();
}

StoppedStep AdvanceStopped(const StoppedChain& chain, long double durationS,
                           StoppedState* state,
                           Transport::KeyedRandomStream* random) {
  const std::size_t count = chain.nodes.size();
  if (!state || !random || count < 2 || chain.rates.size() != count ||
      state->node >= count || !(durationS >= 0) ||
      (state->armed && !Positive(state->opticalDepth))) {
    return FailedStep(StatusCode::InvalidArgument,
                      "invalid stopped flight state or duration");
  }
  StoppedStep result;
  if (durationS == 0 || StoppedNode(state->node, count)) {
    return result;
  }
  const auto& rate = chain.rates[state->node];
  if (!ValidRates(rate)) {
    return FailedStep(StatusCode::InvalidCoefficient,
                      "invalid rates at stopped flight node");
  }
  const long double total = rate.minusPerS + rate.plusPerS;
  if (total == 0) {
    // A zero hazard consumes elapsed time without changing optical depth
    // or the stream. A full-event request cannot complete at such a node.
    if (!std::isfinite(durationS)) {
      return FailedStep(StatusCode::UnresolvedCoefficient,
                        "zero rate cannot produce a stopped event");
    }
    result.elapsedS = durationS;
    return result;
  }
  if (!JumpMarkIsRepresentable(rate)) {
    return FailedStep(StatusCode::UnresolvedCoefficient,
                      "positive stopped mark is outside RNG resolution");
  }

  // Work on local copies so an unrepresentable elapsed time or residual
  // cannot partially consume either the clock or the keyed stream.
  StoppedState candidate = *state;
  auto nextRandom = *random;
  if (!candidate.armed) {
    candidate.opticalDepth =
        -std::log(static_cast<long double>(nextRandom.UniformOpen01()));
    candidate.armed = true;
  }
  const long double waitingS = candidate.opticalDepth / total;
  if (std::isfinite(durationS) && durationS < waitingS) {
    // Integrate constant Q only over this accepted cut: tau <- tau-Q*dt.
    // In particular, leave the event mark in the unread keyed stream.
    // The positive cut must reduce the stored residual. If Q*dt falls
    // below its resolution, accepting the cut would silently lose hazard.
    const long double residual = std::fma(-total, durationS, candidate.opticalDepth);
    if (!Positive(residual) || residual >= candidate.opticalDepth) {
      return FailedStep(StatusCode::UnresolvedCoefficient,
                        "unrepresentable stopped-flight optical depth");
    }
    candidate.opticalDepth = residual;
    result.elapsedS = durationS;
  } else {
    if (!Positive(waitingS)) {
      return FailedStep(StatusCode::UnresolvedCoefficient,
                        "unrepresentable stopped-flight waiting time");
    }
    // Only an expired optical depth selects an event mark. The mark is
    // + with probability q+/Q and otherwise is -. Applied at an interior
    // node, its index step can only reach a declared neighboring node.
    const bool movePlus =
        static_cast<long double>(nextRandom.UniformOpen01()) <
        rate.plusPerS / total;
    candidate.node = movePlus ? candidate.node + 1 : candidate.node - 1;
    candidate.armed = !StoppedNode(candidate.node, count);
    candidate.opticalDepth = candidate.armed
        ? -std::log(static_cast<long double>(nextRandom.UniformOpen01())) : 0;
    result.elapsedS = waitingS;
    result.jumped = true;
  }
  *state = candidate;
  *random = nextRandom;
  return result;
}

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
