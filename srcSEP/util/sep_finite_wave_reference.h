#ifndef SRCSEP_FINITE_WAVE_REFERENCE_H
#define SRCSEP_FINITE_WAVE_REFERENCE_H

#include <cstddef>
#include <functional>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {

struct NormalFormReference {
  long double lowerHitProbability = 0;
  long double meanExitTimeS = 0;
  long double discreteMeanExitTimeS = 0;
};

// Independent stopped reference for L f = q W f'' on [0, M], with magnetic
// energy W and M in joules and q in J/s. The initial node is W_i = i M/N.
// Returns false for invalid inputs or an unrepresentable time.
bool EvaluateNormalForm(long double maximumJ, long double qJPerS,
                        std::size_t initialNode, std::size_t intervals,
                        NormalFormReference* output);

constexpr long double OneBinLowerPitch = 0.25L;
constexpr long double OneBinInitialPitch = 0.5L;
constexpr long double OneBinUpperPitch = 0.75L;
constexpr std::size_t OneBinScalePoints = 33;

// Section 3.3 of the validation plan fixes the along-B branch, pitch
// interval, and [k_star, 8 k_star] bin. The independent oracle consumes
// declared SI fixture values with p' measured in the wave frame.
struct OneBinInput {
  long double massKg;
  long double chargeC;
  long double vacuumPermeabilityHPerM;
  long double fieldT;
  long double volumeM3;
  long double waveSpeedMPerS;
  long double waveMomentumKgMPerS;
  long double particleWeight;
};

struct Quadrature {
  long double value = 0;
  long double absoluteError = 0;
  bool converged = false;
};

// Shared numerical integration for independent stopped references. The
// tanh-sinh caller supplies a true bound for the finite endpoint tails.
Quadrature IntegrateGaussKronrod(const std::function<long double(long double)>& function,
                                long double lower, long double upper);
Quadrature IntegrateTanhSinh(const std::function<long double(long double)>& function,
                            long double lower, long double upper, long double functionBound);

struct OneBinReference {
  long double kStarPerM = 0;
  long double normalization = 0; // A0 in kg/m for the stated phase measure.
  long double constraintJ = 0;  // a = -dW/dzeta, with dimensionless pitch.
  long double upperHitProbability = 0;
  long double upperIntegrandLimitS = 0;
  long double maxEndpointRelativeError = 0;
  Quadrature gaussKronrod;
  Quadrature tanhSinh;
  std::vector<long double> pitch;
  std::vector<long double> scale;           // s(zeta) - s(l), in m/kg.
  std::vector<long double> integratedScale; // Independent integration of s'.
  std::vector<long double> endpointDistance;
  std::vector<long double> endpointRelativeError;
  std::vector<long double> endpointRelativeBound;
};

// Evaluate the two independent plasma-frame exit-time quadratures, the
// anchored scale function, and the depletion-endpoint evidence. This module
// is independent of the collision kernel and finite-wave jump harness.
// Invalid inputs or unresolved quadrature leave output unchanged.
bool EvaluateOneBin(const OneBinInput& input, OneBinReference* output);

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
