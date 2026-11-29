#ifndef SRCSEP_FINITE_WAVE_JUMP_H
#define SRCSEP_FINITE_WAVE_JUMP_H

#include "sep_finite_wave_harness.h"
#include "sep_resonant_collision.h"

#include <cstddef>
#include <limits>
#include <string>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {

// The A2 one-bin kernel stages private candidates. It has no permission to
// mutate a PIC particle, a wave owner, or an external random stream.
enum class JumpCode { Ok, Absorbing, Unresolved, InvalidInput };

struct JumpStatus {
  JumpCode code = JumpCode::Ok;
  std::string message;
  bool ok() const { return code == JumpCode::Ok || code == JumpCode::Absorbing; }
};

struct OneBinOptions {
  Transport::ResonantCollision::Helicity helicity =
      Transport::ResonantCollision::Helicity::Right;
  std::size_t bin = 0;
  double lowerWavePitch = -1;
  double upperWavePitch = 1;
  double maximumPitchStep = 0;
  double particleWeight = 0; // Number of represented physical particles.
  unsigned maximumHalvings = 0;
  bool stopped = false;
  bool wrongDriftControl = false; // Explicit FWE07 negative control.
};

// Prepared immutable inputs for a single orbit and occupied bin in a
// frozen cell. Both pitch bounds are dimensionless wave-frame cosines.
struct OneBinContext {
  Transport::ResonantCollision::Orbit orbit;
  OneBinOptions settings;
  long double constraintJ = 0; // a=w Gamma u p'/2, signed magnetic J/pitch.
  long double normalization = 0; // A0=pi mu0 q^2/(V Delta k), kg/m.
  double lowerWavePitch = 0;
  double upperWavePitch = 0;
  bool lowerStops = false;
  bool upperStops = false;
  bool ready = false;
};

struct PreparedOneBin {
  JumpStatus status;
  OneBinContext context;
};

PreparedOneBin PrepareOneBin(
    const Transport::ResonantCollision::Spectrum& spectrum,
    Transport::ResonantCollision::Branch branch,
    const Transport::ResonantCollision::Particle& orbitSource,
    const OneBinOptions& options);

struct OneBinState {
  double wavePitch = 0;
  double magneticEnergyJ = 0; // Actual binary64 bin value, magnetic joules.
  // Frozen orbit representation W(zeta)=W_anchor-a(zeta-zeta_anchor).
  // Retaining the anchor avoids accumulation of storage rounding along
  // a trajectory. Each staged bin is independently rounded to binary64.
  double anchorWavePitch = 0;
  long double anchorMagneticJ = 0;
};

OneBinState MakeOneBinState(double wavePitch, double magneticEnergyJ);
OneBinState MakeOneBinAnchoredState(const OneBinContext& context,
                                   double wavePitch, double anchorWavePitch,
                                   long double anchorMagneticJ);

struct OneBinCoefficients {
  long double d = 0, dPrime = 0; // (J s)^-1, per dimensionless pitch.
  long double jacobian = 0, jacobianPrime = 0; // kg^2 m/s.
  long double diffusion = 0, drift = 0; // Per plasma-frame second.
};

struct OneBinTarget {
  OneBinState state;
  Transport::ResonantCollision::Particle before, after;
  // The exchange fields store the intended transfer; the separate audit
  // uses actual stored momentum components and magnetic bin energies.
  Transport::ResonantCollision::BinExchange exchange;
  long double canonicalEnergyChangeJ = 0;
  long double canonicalParallelMomentumChangeKgMPerS = 0;
  long double encodedEnergyChangeJ = 0;
  long double encodedParallelMomentumChangeKgMPerS = 0;
  long double actualMagneticChangeJ = 0;
  long double particleEnergyRoundoffJ = 0;
  long double particleMomentumRoundoffKgMPerS = 0;
  long double magneticRoundoffJ = 0;
  long double totalEnergyResidualJ = 0;
  long double canonicalPseudomomentumResidualKgMPerS = 0;
  long double particleEnergyRoundoffBoundJ = 0;
  long double parallelMomentumRoundoffBoundKgMPerS = 0;
  long double magneticRoundoffBoundJ = 0;
  long double totalEnergyRoundoffBoundJ = 0;
  long double canonicalPseudomomentumRoundoffBoundKgMPerS = 0;
  bool depletion = false;
};

struct PreparedFiniteWaveStep {
  JumpStatus status;
  OneBinCoefficients coefficients;
  JumpRates rates;
  OneBinTarget minus, plus;
};

// Audit the prospective magnetic stores and exchange wire against
// Delta W=-Delta K_rep/2, in joules. The bound covers storage rounding.
JumpStatus AuditOneBinMagneticTransfer(double beforeJ, double afterJ,
                                       long double representedEnergyChangeJ,
                                       double exchangeMagneticChangeJ,
                                       long double roundoffBoundJ);

// Both neighbor geometries define the generator. Only positive-rate
// transfers are staged, before any optical-depth or event-mark draw.
PreparedFiniteWaveStep PrepareFiniteWaveStep(const OneBinContext& context,
                                             const OneBinState& state);

struct OneBinClock {
  long double nowS = 0;
  long double anchorTimeS = 0;
  long double anchorOpticalDepth = 0;
  long double ratePerS = 0;
  long double deadlineS = std::numeric_limits<long double>::infinity();
  bool armed = false;
};

long double ResidualOpticalDepth(const OneBinClock& clock);

struct OneBinStep {
  JumpStatus status;
  OneBinState state;
  OneBinClock clock;
  Transport::KeyedRandomStreamState random;
  OneBinTarget event;
  bool jumped = false;
};

// Advance to at most one event before the absolute plasma-frame cutoff
// from the declared clock epoch. +infinity requests a complete event.
// The complete clock and keyed stream state persist across outer cuts.
OneBinStep AdvanceOneBin(const OneBinContext& context, const OneBinState& state,
                        const OneBinClock& clock,
                        const Transport::KeyedRandomStream& random,
                        long double cutoffS);

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
