#ifndef AMPS_ORBITER_NORMAL_FLUX_H
#define AMPS_ORBITER_NORMAL_FLUX_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace Orbiter::NormalFlux {

inline constexpr double ThermalProposalLimit = 10.0;
inline constexpr long double InverseSqrtPi =
    0.56418958354775628694807945156077258584L;

// First incoming moment in units of sqrt(2 k_B T/m). The thermal
// coordinate t has density exp(-t^2)/sqrt(pi) before crossing the
// face. The inward molecular speed in these units is t+a, where
// a = -beta * dot(U,n_outward). Integrate only the support of
// PIC::Distribution::InjectMaxwellianDistribution. The probability
// density of the original reservoir is not renormalized at +/-10.
inline long double IncomingMoment(double inwardDrift) {
  constexpr long double limit = ThermalProposalLimit;
  const long double a = inwardDrift;
  if (a <= -limit) return 0.0L;

  // Close to the outward cutoff the closed form subtracts two
  // nearly equal terms. For b = -a and d = limit-b, change variables
  // to t=b+d*x and integrate x*exp(-2*b*d*x-d^2*x^2) by its Taylor
  // series on x in [0,1]. In this branch 2*b*d+d^2 < 1.
  if (a < -9.95L) {
    const long double b = -a, d = limit - b;
    long double previous = 1.0L, beforePrevious = 0.0L;
    long double integral = 0.5L;
    for (int order = 1; order <= 24; ++order) {
      const long double coefficient =
          -(2.0L*b*d*previous + 2.0L*d*d*beforePrevious)/order;
      integral += coefficient/(order + 2);
      beforePrevious = previous;
      previous = coefficient;
    }
    return InverseSqrtPi*std::exp(-b*b)*d*d*integral;
  }

  const long double lower = std::max(-a, -limit);
  const long double thermal = 0.5L*InverseSqrtPi*
      (std::exp(-lower*lower) - std::exp(-limit*limit));
  // Use erfc on the outward side to retain clipped positive Gaussian
  // tails. Near the cutoff the series above avoids cancellation.
  const long double probability = 0.5L*(lower >= 0.0L
      ? std::erfc(lower) - std::erfc(limit)
      : std::erf(limit) - std::erf(lower));
  return thermal + a*probability;
}

// Number flux across one rectangular boundary face, in molecules/m^2/s.
// Inputs are density [m^-3], temperature [K], molecular mass [kg],
// Boltzmann constant [J/K], bulk velocity [m/s] and outward unit normal
// in the same Cartesian frame. Return false on invalid input or overflow.
inline bool FaceNumberFlux(double density, double temperature, double mass,
                          double boltzmann, const double* velocity,
                          const double* outwardNormal, double& flux) {
  flux = 0.0;
  if (!std::isfinite(density) || density < 0.0 ||
      !std::isfinite(temperature) || temperature <= 0.0 ||
      !std::isfinite(mass) || mass <= 0.0 ||
      !std::isfinite(boltzmann) || boltzmann <= 0.0) return false;

  double normalSquare = 0.0, normalSpeed = 0.0;
  for (int axis = 0; axis < 3; ++axis) {
    if (!std::isfinite(velocity[axis]) || !std::isfinite(outwardNormal[axis])) return false;
    normalSquare += outwardNormal[axis]*outwardNormal[axis];
    normalSpeed += velocity[axis]*outwardNormal[axis];
  }
  if (std::abs(normalSquare - 1.0) > 1.0e-12) return false;

  // Match the native sampler's arithmetic, including the support test
  // at an outward beta*normalSpeed of exactly ThermalProposalLimit.
  const double beta = std::sqrt(mass/(2.0*boltzmann*temperature));
  const double inwardDrift = -beta*normalSpeed;
  if (!std::isfinite(beta) || beta <= 0.0 || !std::isfinite(inwardDrift)) return false;
  if (density == 0.0 || inwardDrift <= -ThermalProposalLimit) return true;

  const long double rate = static_cast<long double>(density)*IncomingMoment(inwardDrift)/beta;
  if (!(rate >= 0.0L) || rate > std::numeric_limits<double>::max()) return false;
  flux = static_cast<double>(rate);
  return true;
}

template<class EvaluateFlux>
inline bool AnySpeciesEnters(int speciesCount, EvaluateFlux evaluateFlux) {
  for (int species = 0; species < speciesCount; ++species) {
    if (evaluateFlux(species) > 0.0) return true;
  }
  return false;
}

}  // namespace Orbiter::NormalFlux

#endif
