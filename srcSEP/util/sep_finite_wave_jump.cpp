#include "sep_finite_wave_jump.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace {

namespace RC = Transport::ResonantCollision;
using Transport::StatusCode;
constexpr long double SpeedOfLightMPerS = 299792458.0L;
constexpr long double Pi = 3.141592653589793238462643383279502884L;
constexpr long double Binary64Epsilon = std::numeric_limits<double>::epsilon();
constexpr long double WorkEpsilon = std::numeric_limits<long double>::epsilon();
constexpr long double NoDeadline = std::numeric_limits<long double>::infinity();

JumpStatus Result(JumpCode code, const std::string& message) {
  JumpStatus result;
  result.code = code;
  result.message = message;
  return result;
}

JumpStatus FromTransport(const Transport::Status& status) {
  return Result(status.code == StatusCode::UnresolvedCoefficient
                    ? JumpCode::Unresolved : JumpCode::InvalidInput,
                status.message);
}

bool Positive(long double value) {
  return value > 0 && std::isfinite(value);
}

bool Nonnegative(long double value) {
  return value >= 0 && std::isfinite(value);
}

bool PhysicalPitch(double pitch) {
  return pitch >= -1 && pitch <= 1 && std::isfinite(pitch);
}

bool Inside(const OneBinContext& context, double pitch) {
  return pitch >= context.lowerWavePitch && pitch <= context.upperWavePitch;
}

long double AnchoredMagneticEnergy(const OneBinContext& context,
                                   const OneBinState& state, double wavePitch) {
  // Frozen-orbit invariant W+a zeta=constant. Evaluate it from its original
  // anchor to avoid a sum of rounded binary64 wave increments. Only the
  // proposed storage value is cast to binary64.
  return std::fma(-context.constraintJ,
                  static_cast<long double>(wavePitch) - state.anchorWavePitch,
                  state.anchorMagneticJ);
}

JumpStatus CheckState(const OneBinContext& context, const OneBinState& state,
                      long double* exactMagneticJ) {
  if (!context.ready || !Positive(std::fabs(context.constraintJ)) ||
      !Positive(context.normalization) || !PhysicalPitch(state.wavePitch) ||
      !PhysicalPitch(state.anchorWavePitch) || !Inside(context, state.wavePitch) ||
      state.wavePitch == 0 || !Nonnegative(state.magneticEnergyJ) ||
      !Nonnegative(state.anchorMagneticJ)) {
    return Result(JumpCode::InvalidInput,
                  "one-bin state is outside its prepared support or energy domain");
  }
  *exactMagneticJ = AnchoredMagneticEnergy(context, state, state.wavePitch);
  if (!Nonnegative(*exactMagneticJ) ||
      *exactMagneticJ > std::numeric_limits<double>::max() ||
      static_cast<double>(*exactMagneticJ) != state.magneticEnergyJ) {
    return Result(JumpCode::InvalidInput,
                  "stored magnetic bin disagrees with the frozen affine orbit");
  }
  if (*exactMagneticJ > 0 && state.magneticEnergyJ == 0) {
    return Result(JumpCode::Unresolved,
                  "nonzero orbit magnetic energy underflows binary64 storage");
  }
  if (state.magneticEnergyJ == 0 ||
      (context.lowerStops && state.wavePitch == context.lowerWavePitch) ||
      (context.upperStops && state.wavePitch == context.upperWavePitch)) {
    return Result(JumpCode::Absorbing, "stopped or depleted one-bin state");
  }
  if (state.wavePitch == context.lowerWavePitch ||
      state.wavePitch == context.upperWavePitch) {
    return Result(JumpCode::Unresolved,
                  "transmission at this physical support edge requires the interface model");
  }
  return JumpStatus();
}

JumpStatus ComputeCoefficients(const OneBinContext& context,
                                const OneBinState& state,
                                OneBinCoefficients* output) {
  const auto& orbit = context.orbit;
  const long double pitch = state.wavePitch;
  const long double gamma = orbit.waveGamma;
  const long double p = orbit.momentumInWaveFrameKgMPerS;
  const long double up = static_cast<long double>(orbit.waveSpeedMPerS) * p;
  const long double c = SpeedOfLightMPerS;
  const long double jacobianFactor = gamma * gamma * p / (c * c);
  const long double pitchAbs = std::fabs(pitch);
  // J=Gamma E p'/c², E=Gamma(E'+u p' zeta). The adopted real-wave QLT
  // normalization yields J d=A0 f, f=(1-zeta²)/|zeta|. Use the exact
  // derivative f'=-sgn(zeta)(1+zeta²)/zeta² on either open pitch sign.
  const long double f = (1 - pitch) * (1 + pitch) / pitchAbs;
  const long double fPrime =
      -std::copysign(1.0L, pitch) * (1 + pitch * pitch) / (pitchAbs * pitchAbs);
  OneBinCoefficients result;
  result.jacobian = jacobianFactor * (orbit.energyInWaveFrameJ + up * pitch);
  result.jacobianPrime = jacobianFactor * up;
  if (!Positive(result.jacobian) || !std::isfinite(result.jacobianPrime)) {
    return Result(JumpCode::Unresolved, "wave-frame phase measure is not representable");
  }
  result.d = context.normalization * f / result.jacobian;
  result.dPrime = (context.normalization * fPrime -
                   result.d * result.jacobianPrime) / result.jacobian;
  result.diffusion = state.magneticEnergyJ * result.d;
  // b=(J^-1) partial_zeta|W(J W d). Cancelling the two J' terms gives
  // W A0 f'/J directly and avoids differentiating the finite-energy
  // constraint. Only the explicit FWE07 control adds the spurious -a d.
  result.drift = state.magneticEnergyJ * context.normalization *
      fPrime / result.jacobian;
  if (context.settings.wrongDriftControl) {
    result.drift -= context.constraintJ * result.d;
  }
  if (!Positive(result.d) || !Positive(result.diffusion) ||
      !std::isfinite(result.dPrime) || !std::isfinite(result.drift)) {
    return Result(JumpCode::Unresolved,
                  "nonzero one-bin diffusion or its analytic derivative is unresolved");
  }
  *output = result;
  return JumpStatus();
}

struct TargetGeometry {
  double pitch = 0;
  long double distance = 0;
  long double depletionPitch = 0;
  bool depletion = false;
};

JumpStatus ChooseTarget(const OneBinContext& context, const OneBinState& state,
                        long double exactMagneticJ, long double h, bool plus,
                        TargetGeometry* output) {
  const double end = plus ? context.upperWavePitch : context.lowerWavePitch;
  const long double current = state.wavePitch;
  const long double available = std::fabs(static_cast<long double>(end) - current);
  const long double distance = std::min(available, h);
  const long double nominal = plus ? current + distance : current - distance;
  TargetGeometry target;
  const bool drains = (context.constraintJ > 0) == plus;
  // Tighten a draining target to the exact affine depletion point,
  // zeta_dep=zeta+W/a. The verified affine value differs from binary64 W
  // by only its storage rounding, audited independently below. In the
  // special W_anchor=0 case its declared pitch is the exact root.
  const long double root = state.anchorMagneticJ == 0
      ? state.anchorWavePitch : current + exactMagneticJ / context.constraintJ;
  const long double toRoot = std::fabs(root - current);
  if (drains && std::isfinite(root) && toRoot <= distance) {
    target.depletion = true;
    target.depletionPitch = root;
    target.pitch = static_cast<double>(root);
  } else {
    target.pitch = distance == available ? end : static_cast<double>(nominal);
  }
  target.distance = plus ? target.pitch - current : current - target.pitch;
  if (!Inside(context, target.pitch) || !Positive(target.distance)) {
    return Result(JumpCode::Unresolved,
                  "prospective one-bin target is outside floating-point pitch resolution");
  }
  *output = target;
  return JumpStatus();
}

bool SameNonzeroSign(long double actual, long double reference) {
  return std::isfinite(actual) && std::isfinite(reference) &&
      ((actual > 0 && reference > 0) || (actual < 0 && reference < 0));
}

JumpStatus StageTarget(const OneBinContext& context, const OneBinState& state,
                        const TargetGeometry& geometry, const RC::Particle& before,
                        OneBinTarget* output) {
  OneBinTarget target;
  target.before = before;
  target.depletion = geometry.depletion;
  target.state = state;
  target.state.wavePitch = geometry.pitch;
  // A depletion node is prospectively assigned exactly zero [J], with
  // its pitch rounded only once. An ordinary target retains the old affine
  // anchor. A positive state may not underflow to a depletion node.
  if (target.depletion) {
    target.state = MakeOneBinState(geometry.pitch, 0);
  } else {
    const long double exact = AnchoredMagneticEnergy(context, state, geometry.pitch);
    if (!Positive(exact) || exact > std::numeric_limits<double>::max()) {
      return Result(JumpCode::Unresolved,
                    "prospective bin energy is outside the positive representable domain");
    }
    target.state.magneticEnergyJ = static_cast<double>(exact);
    if (!Positive(target.state.magneticEnergyJ)) {
      return Result(JumpCode::Unresolved,
                    "prospective positive bin energy underflows binary64 storage");
    }
  }
  const auto encoded = RC::ToPlasmaFrame(context.orbit, geometry.pitch);
  if (!encoded.status.ok()) {
    return FromTransport(encoded.status);
  }
  target.after = encoded.particle;

  const long double c = SpeedOfLightMPerS;
  const long double weight = context.settings.particleWeight;
  const long double gamma = context.orbit.waveGamma;
  const long double p = context.orbit.momentumInWaveFrameKgMPerS;
  const long double u = context.orbit.waveSpeedMPerS;
  const long double deltaPitch = static_cast<long double>(geometry.pitch) -
      state.wavePitch;
  // An exact wave-frame elastic step has Delta K=u Delta p_parallel.
  // These ledgers are represented-particle quantities: weight enters once
  // and magnetic energy takes minus half the represented energy transfer.
  target.canonicalParallelMomentumChangeKgMPerS = weight * gamma * p * deltaPitch;
  target.canonicalEnergyChangeJ = u * target.canonicalParallelMomentumChangeKgMPerS;
  const long double canonicalMagnetic = -target.canonicalEnergyChangeJ / 2;
  target.exchange.branch = context.orbit.branch;
  target.exchange.helicity = context.settings.helicity;
  target.exchange.bin = context.settings.bin;
  if (std::fabs(target.canonicalEnergyChangeJ) > std::numeric_limits<double>::max()) {
    return Result(JumpCode::Unresolved, "canonical one-bin energy transfer overflows");
  }
  target.exchange.particleEnergyChangeJ =
      static_cast<double>(target.canonicalEnergyChangeJ);
  target.exchange.magneticEnergyChangeJ = static_cast<double>(canonicalMagnetic);

  // Recover particle kinetic-energy change from stored p_parallel and
  // p_perp via c Delta(p^2)/(sqrt(m²c²+p_after²)+sqrt(m²c²+p_before²)).
  // Factoring square differences avoids subtracting rest-energy-scale E.
  const long double beforeParallel = target.before.parallelMomentumKgMPerS;
  const long double afterParallel = target.after.parallelMomentumKgMPerS;
  const long double beforePerp = target.before.perpendicularMomentumKgMPerS;
  const long double afterPerp = target.after.perpendicularMomentumKgMPerS;
  const long double mc = target.before.massKg * c;
  const long double normBefore = std::hypot(mc, std::hypot(beforeParallel, beforePerp));
  const long double normAfter = std::hypot(mc, std::hypot(afterParallel, afterPerp));
  const long double denominator = normAfter + normBefore;
  const long double squares =
      (afterParallel - beforeParallel) * (afterParallel + beforeParallel) +
      (afterPerp - beforePerp) * (afterPerp + beforePerp);
  target.encodedEnergyChangeJ = (weight * c / denominator) * squares;
  target.encodedParallelMomentumChangeKgMPerS = weight * (afterParallel - beforeParallel);
  target.actualMagneticChangeJ =
      static_cast<long double>(target.state.magneticEnergyJ) - state.magneticEnergyJ;

  // A nonzero transfer must be independently visible, with its correct
  // sign, in stored particle momentum and on the particle exchange wire.
  // The magnetic energy audit below applies the same representability rule.
  if (!SameNonzeroSign(target.exchange.particleEnergyChangeJ,
                       target.canonicalEnergyChangeJ) ||
      !SameNonzeroSign(target.encodedEnergyChangeJ, target.canonicalEnergyChangeJ) ||
      !SameNonzeroSign(target.encodedParallelMomentumChangeKgMPerS,
                       target.canonicalParallelMomentumChangeKgMPerS)) {
    return Result(JumpCode::Unresolved,
                  "nonzero prospective transfer is erased or changes sign at storage precision");
  }

  // Bound encoded differences using the Lorentz-input operands. The parallel
  // boost adds two signed terms, so |p_parallel| alone misses cancellation.
  // 64 binary64 eps covers the two transforms, including the sqrt and
  // products, and the induced first-order square changes in both endpoints.
  // Long-double wire arithmetic has a separate allowance below.
  const long double boostedScale = gamma *
      (p + std::fabs(u) * context.orbit.energyInWaveFrameJ / (c * c));
  const long double parallelOperands =
      std::fabs(beforeParallel) + std::fabs(afterParallel) + boostedScale;
  const long double perpOperands =
      std::fabs(beforePerp) + std::fabs(afterPerp) + p;
  target.particleEnergyRoundoffBoundJ = 64 * Binary64Epsilon *
      (weight * c / denominator) *
      (parallelOperands * boostedScale + perpOperands * p);
  target.parallelMomentumRoundoffBoundKgMPerS =
      64 * Binary64Epsilon * weight * boostedScale;
  // Two binary64 magnetic stores, an affine evaluation and the subtraction
  // contribute in their own units. Depletion sets W=0 before selection; add
  // the measured allowed conversion of its exact root to the stored pitch.
  const long double exactDepletionError = target.depletion
      ? std::fabs((static_cast<long double>(geometry.pitch) -
                   geometry.depletionPitch) * context.constraintJ)
      : 0;
  target.magneticRoundoffBoundJ =
      2 * Binary64Epsilon * (state.magneticEnergyJ +
                             static_cast<long double>(target.state.magneticEnergyJ)) +
      8 * WorkEpsilon * (state.anchorMagneticJ +
                         std::fabs(context.constraintJ * deltaPitch) +
                         state.magneticEnergyJ) +
      exactDepletionError;
  const auto magneticAudit = AuditOneBinMagneticTransfer(
      state.magneticEnergyJ, target.state.magneticEnergyJ, target.canonicalEnergyChangeJ,
      target.exchange.magneticEnergyChangeJ, target.magneticRoundoffBoundJ);
  if (!magneticAudit.ok()) return magneticAudit;
  target.particleEnergyRoundoffJ =
      target.encodedEnergyChangeJ - target.canonicalEnergyChangeJ;
  target.particleMomentumRoundoffKgMPerS = target.encodedParallelMomentumChangeKgMPerS -
      target.canonicalParallelMomentumChangeKgMPerS;
  target.magneticRoundoffJ = target.actualMagneticChangeJ - canonicalMagnetic;
  target.totalEnergyResidualJ =
      target.encodedEnergyChangeJ + 2 * target.actualMagneticChangeJ;
  target.canonicalPseudomomentumResidualKgMPerS =
      target.encodedParallelMomentumChangeKgMPerS + 2 * target.actualMagneticChangeJ / u;
  target.totalEnergyRoundoffBoundJ = target.particleEnergyRoundoffBoundJ +
      2 * target.magneticRoundoffBoundJ +
      8 * WorkEpsilon * std::fabs(target.canonicalEnergyChangeJ);
  target.canonicalPseudomomentumRoundoffBoundKgMPerS =
      target.parallelMomentumRoundoffBoundKgMPerS +
      2 * target.magneticRoundoffBoundJ / std::fabs(u) +
      8 * WorkEpsilon * std::fabs(target.canonicalParallelMomentumChangeKgMPerS);
  if (!Positive(target.totalEnergyRoundoffBoundJ) ||
      !Positive(target.canonicalPseudomomentumRoundoffBoundKgMPerS) ||
      std::fabs(target.particleEnergyRoundoffJ) > target.particleEnergyRoundoffBoundJ ||
      std::fabs(target.particleMomentumRoundoffKgMPerS) > target.parallelMomentumRoundoffBoundKgMPerS ||
      std::fabs(target.totalEnergyResidualJ) > target.totalEnergyRoundoffBoundJ ||
      std::fabs(target.canonicalPseudomomentumResidualKgMPerS) >
          target.canonicalPseudomomentumRoundoffBoundKgMPerS) {
    return Result(JumpCode::Unresolved,
                  "stored one-bin transfer exceeds its operand-based precision bound");
  }
  *output = target;
  return JumpStatus();
}

bool ValidClock(const OneBinClock& clock) {
  if (!Nonnegative(clock.nowS) || !Nonnegative(clock.anchorTimeS) ||
      clock.anchorTimeS > clock.nowS || !Nonnegative(clock.ratePerS)) {
    return false;
  }
  if (!clock.armed) {
    return clock.anchorOpticalDepth == 0 && clock.ratePerS == 0 &&
        clock.deadlineS == NoDeadline;
  }
  if (!Positive(clock.anchorOpticalDepth)) {
    return false;
  }
  if (clock.ratePerS == 0) {
    return clock.deadlineS == NoDeadline;
  }
  // The stored deadline and anchor must describe the same piece of exact
  // integrated hazard. This also catches a corrupt restored checkpoint.
  return std::isfinite(clock.deadlineS) && clock.deadlineS > clock.nowS &&
      clock.deadlineS == clock.anchorTimeS + clock.anchorOpticalDepth / clock.ratePerS;
}

OneBinClock UnscheduledClock(long double nowS, long double opticalDepth) {
  OneBinClock clock;
  clock.nowS = nowS;
  clock.anchorTimeS = nowS;
  clock.anchorOpticalDepth = opticalDepth;
  clock.armed = opticalDepth > 0;
  return clock;
}

long double DrawDepth(Transport::KeyedRandomStream* random) {
  return -std::log(static_cast<long double>(random->UniformOpen01()));
}

} // namespace

JumpStatus AuditOneBinMagneticTransfer(double beforeJ, double afterJ,
                                       long double representedEnergyChangeJ,
                                       double exchangeMagneticChangeJ,
                                       long double roundoffBoundJ) {
  // A shear Alfvén wave's total energy is 2 W. The canonical particle
  // increment already includes the statistical weight, so its one debit
  // is Delta W=-Delta K_rep/2. The exchange directly rounds that debit,
  // while actual storage uses the difference of two rounded bin energies.
  const long double expectedJ = -representedEnergyChangeJ / 2;
  const long double actualJ = static_cast<long double>(afterJ) - beforeJ;
  if (!Nonnegative(beforeJ) || !Nonnegative(afterJ) || !Nonnegative(roundoffBoundJ) ||
      !SameNonzeroSign(actualJ, expectedJ) || !SameNonzeroSign(exchangeMagneticChangeJ, expectedJ) ||
      std::fabs(expectedJ) > std::numeric_limits<double>::max() ||
      exchangeMagneticChangeJ != static_cast<double>(expectedJ) ||
      std::fabs(actualJ - expectedJ) > roundoffBoundJ) {
    return Result(JumpCode::Unresolved,
                  "prospective magnetic transfer does not store or encode the one-bin debit");
  }
  return JumpStatus();
}

PreparedOneBin PrepareOneBin(const RC::Spectrum& spectrum, RC::Branch branch,
                              const RC::Particle& orbitSource,
                              const OneBinOptions& options) {
  PreparedOneBin result;
  if (!Positive(options.particleWeight) || !Positive(options.maximumPitchStep) ||
      !PhysicalPitch(options.lowerWavePitch) || !PhysicalPitch(options.upperWavePitch) ||
      !(options.lowerWavePitch < options.upperWavePitch) ||
      (options.wrongDriftControl &&
       spectrum.domain.authority != RC::DomainAuthority::ValidationStudy)) {
    result.status = Result(JumpCode::InvalidInput,
                          "one-bin preparation requires explicit valid weight, mesh and bounds");
    return result;
  }
  const auto orbit = RC::PrepareOrbit(spectrum, branch, orbitSource);
  if (!orbit.status.ok()) {
    result.status = FromTransport(orbit.status);
    return result;
  }
  const auto support = RC::MapResonancePitchInterval(spectrum, orbit.orbit,
                                                     options.helicity, options.bin);
  if (!support.status.ok()) {
    result.status = FromTransport(support.status);
    return result;
  }
  const double lower = std::max(support.lowerWavePitch, options.lowerWavePitch);
  const double upper = std::min(support.upperWavePitch, options.upperWavePitch);
  if (!(lower < upper) ||
      (options.stopped && (lower != options.lowerWavePitch ||
                           upper != options.upperWavePitch))) {
    result.status = Result(JumpCode::InvalidInput,
                          "declared one-bin pitch interval has no matching connected support");
    return result;
  }
  const double midpoint = lower + (upper - lower) / 2;
  if (!(lower < midpoint && midpoint < upper)) {
    result.status = Result(JumpCode::Unresolved,
                          "connected resonance interval has no representable interior witness");
    return result;
  }
  // Use RC's authoritative bin/helicity mapper on an interior witness.
  // An empty reference bin is a disconnected interval; a valid occupied
  // bin can later be exactly depleted by a private jump or state.
  const auto witness = RC::EvaluateResonance(spectrum, orbit.orbit, midpoint);
  if (!witness.status.ok()) {
    result.status = FromTransport(witness.status);
    return result;
  }
  if (!witness.active || witness.helicity != options.helicity ||
      witness.bin != options.bin) {
    result.status = Result(JumpCode::InvalidInput,
                          "declared resonance bin/helicity has no occupied connected support");
    return result;
  }
  const long double q = orbit.orbit.chargeC;
  const long double width = static_cast<long double>(spectrum.kEdgesPerM[options.bin + 1]) -
      spectrum.kEdgesPerM[options.bin];
  const long double a = (static_cast<long double>(options.particleWeight) / 2) *
      orbit.orbit.waveGamma * orbit.orbit.waveSpeedMPerS *
      orbit.orbit.momentumInWaveFrameKgMPerS;
  const long double normalization = Pi * spectrum.vacuumPermeabilityHPerM * q * q /
      (spectrum.volumeM3 * width);
  if (!Positive(std::fabs(a)) || !Positive(normalization)) {
    result.status = Result(JumpCode::InvalidInput,
                          "one-bin orbit needs nonzero wave speed, weight and resolved normalization");
    return result;
  }
  result.context.orbit = orbit.orbit;
  result.context.settings = options;
  result.context.constraintJ = a;
  result.context.normalization = normalization;
  result.context.lowerWavePitch = lower;
  result.context.upperWavePitch = upper;
  result.context.lowerStops = options.stopped;
  result.context.upperStops = options.stopped;
  result.context.ready = true;
  return result;
}

OneBinState MakeOneBinState(double wavePitch, double magneticEnergyJ) {
  OneBinState state;
  state.wavePitch = wavePitch;
  state.magneticEnergyJ = magneticEnergyJ;
  state.anchorWavePitch = wavePitch;
  state.anchorMagneticJ = magneticEnergyJ;
  return state;
}

OneBinState MakeOneBinAnchoredState(const OneBinContext& context, double wavePitch,
                                   double anchorWavePitch, long double anchorMagneticJ) {
  OneBinState state;
  state.wavePitch = wavePitch;
  state.anchorWavePitch = anchorWavePitch;
  state.anchorMagneticJ = anchorMagneticJ;
  const long double exact = AnchoredMagneticEnergy(context, state, wavePitch);
  // Retain invalid arithmetic explicitly. CheckState rejects this candidate
  // before any clock or random stream can consume it.
  state.magneticEnergyJ = !std::isfinite(exact) ||
      std::fabs(exact) > std::numeric_limits<double>::max()
      ? std::numeric_limits<double>::quiet_NaN() : static_cast<double>(exact);
  return state;
}

PreparedFiniteWaveStep PrepareFiniteWaveStep(const OneBinContext& context,
                                             const OneBinState& state) {
  PreparedFiniteWaveStep result;
  long double exactMagneticJ = 0;
  result.status = CheckState(context, state, &exactMagneticJ);
  if (result.status.code != JumpCode::Ok) {
    return result;
  }
  result.status = ComputeCoefficients(context, state, &result.coefficients);
  if (!result.status.ok()) {
    return result;
  }
  const auto& coeff = result.coefficients;
  TargetGeometry minus;
  TargetGeometry plus;
  long double h = context.settings.maximumPitchStep;
  for (unsigned halvings = 0; ; ++halvings) {
    result.status = ChooseTarget(context, state, exactMagneticJ, h, false, &minus);
    if (!result.status.ok()) {
      return result;
    }
    result.status = ChooseTarget(context, state, exactMagneticJ, h, true, &plus);
    if (!result.status.ok()) {
      return result;
    }
    // Matching first and second local moments requires both numerators
    // 2D+b h_- and 2D-b h_+ to be nonnegative. Halve prospectively if
    // necessary. Rates use the actual represented neighbor distances.
    const long double plusNumerator = std::fma(coeff.drift, minus.distance,
                                              2 * coeff.diffusion);
    const long double minusNumerator = std::fma(-coeff.drift, plus.distance,
                                               2 * coeff.diffusion);
    if (plusNumerator >= 0 && minusNumerator >= 0) {
      const auto matched = MatchMoments(minus.distance, plus.distance,
          {coeff.diffusion, coeff.drift}, &result.rates);
      if (!matched.ok()) {
        result.status = FromTransport(matched);
      }
      break;
    }
    if (halvings == context.settings.maximumHalvings ||
        !std::isfinite(plusNumerator) || !std::isfinite(minusNumerator)) {
      result.status = Result(JumpCode::Unresolved,
                            "nonnegative prospective rates require more than the declared halvings");
      return result;
    }
    h /= 2;
  }
  if (!result.status.ok()) {
    return result;
  }
  // Check mark resolution before any prospective transfer or clock draw.
  if (!JumpMarkIsRepresentable(result.rates)) {
    PreparedFiniteWaveStep rejected;
    rejected.status = Result(JumpCode::Unresolved,
                             "positive one-bin mark is outside RNG resolution");
    return rejected;
  }
  const auto before = RC::ToPlasmaFrame(context.orbit, state.wavePitch);
  if (!before.status.ok()) {
    result.status = FromTransport(before.status);
    return result;
  }
  // Every selectable transfer is staged before the rate is usable. A
  // zero-rate target defines the moment-matched neighbor geometry and
  // cannot be selected, so it needs no stored transfer proposal.
  if (result.rates.minusPerS > 0) {
    result.status = StageTarget(context, state, minus, before.particle, &result.minus);
  }
  if (result.status.ok() && result.rates.plusPerS > 0) {
    result.status = StageTarget(context, state, plus, before.particle, &result.plus);
  }
  if (!result.status.ok()) {
    PreparedFiniteWaveStep rejected;
    rejected.status = std::move(result.status);
    return rejected;
  }
  return result;
}

long double ResidualOpticalDepth(const OneBinClock& clock) {
  if (!clock.armed) {
    return 0;
  }
  // Do not repeatedly subtract Q dt from the stored residual at cuts.
  // The anchor is retained while Q is unchanged; the residual only needs
  // reevaluation when Q changes or a caller inspects it.
  return std::fma(-clock.ratePerS, clock.nowS - clock.anchorTimeS,
                  clock.anchorOpticalDepth);
}

OneBinStep AdvanceOneBin(const OneBinContext& context, const OneBinState& state,
                        const OneBinClock& clock,
                        const Transport::KeyedRandomStream& random,
                        long double cutoffS) {
  OneBinStep result;
  result.state = state;
  result.clock = clock;
  result.random = random.SaveState();
  if (!ValidClock(clock) || !(cutoffS >= clock.nowS)) {
    result.status = Result(JumpCode::InvalidInput,
                          "invalid one-bin clock, restored anchor or absolute cutoff");
    return result;
  }
  const auto prepared = PrepareFiniteWaveStep(context, state);
  result.status = prepared.status;
  if (prepared.status.code == JumpCode::Absorbing) {
    // Stimulation vanishes at W=0. An outer/snapshot cut may advance
    // time without drawing or consuming any remaining optical depth.
    const long double residual = ResidualOpticalDepth(clock);
    if (clock.armed && !Positive(residual)) {
      result.status = Result(JumpCode::Unresolved,
                            "paused clock has an unrepresentable remaining optical depth");
    } else if (std::isfinite(cutoffS)) {
      result.clock = UnscheduledClock(cutoffS, residual);
    }
    return result;
  }
  if (!result.status.ok() || cutoffS == clock.nowS) {
    return result;
  }
  const long double rate = prepared.rates.plusPerS + prepared.rates.minusPerS;
  if (!Positive(rate)) {
    result.status = Result(JumpCode::Unresolved, "one-bin total event rate is unresolved");
    return result;
  }
  auto candidateRandom = random;
  OneBinClock candidateClock = clock;
  if (!clock.armed || clock.ratePerS != rate) {
    // At a real rate change, re-anchor exactly once from the old
    // integrated hazard. An unchanged rate keeps the existing deadline
    // so inserting cuts never changes the reported physical event time.
    const long double depth = clock.armed
        ? ResidualOpticalDepth(clock) : DrawDepth(&candidateRandom);
    const long double interval = depth / rate;
    const long double deadline = clock.nowS + interval;
    if (!Positive(depth) || !Positive(interval) || !std::isfinite(deadline) ||
        !(deadline > clock.nowS)) {
      result.status = Result(JumpCode::Unresolved,
                            "one-bin collision deadline is outside time resolution");
      return result;
    }
    candidateClock = UnscheduledClock(clock.nowS, depth);
    candidateClock.ratePerS = rate;
    candidateClock.deadlineS = deadline;
  }
  if (cutoffS < candidateClock.deadlineS) {
    // Accept only elapsed plasma-frame time. The future event mark stays
    // unread and the original hazard integration anchor is preserved.
    candidateClock.nowS = cutoffS;
    result.clock = candidateClock;
    result.random = candidateRandom.SaveState();
    return result;
  }
  // Event mark is drawn only when the deadline has been reached. The
  // post-event optical depth belongs to the next constant-rate segment.
  const bool plus = candidateRandom.UniformOpen01() < prepared.rates.plusPerS / rate;
  result.event = plus ? prepared.plus : prepared.minus;
  result.state = result.event.state;
  const bool stopped = result.state.magneticEnergyJ == 0 ||
      (context.lowerStops && result.state.wavePitch == context.lowerWavePitch) ||
      (context.upperStops && result.state.wavePitch == context.upperWavePitch);
  result.clock = UnscheduledClock(candidateClock.deadlineS,
      stopped ? 0 : DrawDepth(&candidateRandom));
  result.random = candidateRandom.SaveState();
  result.jumped = true;
  return result;
}

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
