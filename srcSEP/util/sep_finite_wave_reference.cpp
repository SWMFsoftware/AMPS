#include "sep_finite_wave_reference.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace {

constexpr long double Pi = 3.141592653589793238462643383279502884L;
constexpr long double SpeedOfLightMPerS = 299792458.0L;
constexpr long double Roundoff =
    64 * std::numeric_limits<long double>::epsilon();

// Numerical integration aims more than two orders below the 1e-12 exit
// time gate on an extended-precision host. The roundoff term also permits
// hosts whose long double uses binary64, while preserving the gate.
constexpr long double QuadratureGoal =
    1e-16L + 4 * Roundoff;

using Integrand = std::function<long double(long double)>;

bool Positive(long double value) {
  return value > 0 && std::isfinite(value);
}

Quadrature Add(const Quadrature& left, const Quadrature& right) {
  Quadrature result;
  result.value = left.value + right.value;
  result.absoluteError = left.absoluteError + right.absoluteError +
      Roundoff * (std::fabs(left.value) + std::fabs(right.value));
  result.converged = left.converged && right.converged &&
      std::isfinite(result.value) && std::isfinite(result.absoluteError);
  return result;
}

Quadrature KronrodPanel(const Integrand& function, long double lower,
                        long double upper) {
  // The standard nested 7-point Gauss and 15-point Kronrod abscissas
  // and weights on [-1,1], listed from the center outward. The 7-point
  // real-axis rule shares alternate positive nodes and the central one.
  const long double nodes[] = {
      0.0L,
      0.207784955007898467600689403773245L,
      0.405845151377397166906606412076961L,
      0.586087235467691130294144838258730L,
      0.741531185599394439863864773280788L,
      0.864864423359769072789712788640926L,
      0.949107912342758524526189684047851L,
      0.991455371120812639206854697526329L,
  };
  const long double kronrodWeights[] = {
      0.209482141084727828012999174891714L,
      0.204432940075298892414161999234649L,
      0.190350578064785409913256402421014L,
      0.169004726639267902826583426598550L,
      0.140653259715525918745189590510238L,
      0.104790010322250183839876322541518L,
      0.063092092629978553290700663189204L,
      0.022935322010529224963732008058970L,
  };
  const long double gaussWeights[] = {
      0.417959183673469387755102040816327L,
      0.381830050505118944950369775488975L,
      0.279705391489276667901467771423780L,
      0.129484966168869693270611432679082L,
  };
  const long double halfWidth = (upper - lower) / 2;
  const long double midpoint = lower + halfWidth;
  const long double center = function(midpoint);
  long double gaussSum = gaussWeights[0] * center;
  long double kronrodSum = kronrodWeights[0] * center;
  long double absoluteSum = kronrodWeights[0] * std::fabs(center);
  for (std::size_t index = 1; index < sizeof(nodes) / sizeof(*nodes); ++index) {
    const long double offset = halfWidth * nodes[index];
    const long double left = function(midpoint - offset);
    const long double right = function(midpoint + offset);
    kronrodSum += kronrodWeights[index] * (left + right);
    absoluteSum += kronrodWeights[index] *
        (std::fabs(left) + std::fabs(right));
    if (index % 2 == 0) {
      gaussSum += gaussWeights[index / 2] * (left + right);
    }
  }
  Quadrature result;
  result.value = halfWidth * kronrodSum;
  // Difference of the two nested formulas estimates the resolved error.
  // The roundoff allowance uses the absolute integral scale of this panel.
  result.absoluteError = halfWidth *
      (std::fabs(kronrodSum - gaussSum) + Roundoff * absoluteSum);
  result.converged =
      std::isfinite(result.value) && std::isfinite(result.absoluteError);
  return result;
}

Quadrature RefineKronrod(const Integrand& function, long double lower,
                         long double upper, const Quadrature& estimate,
                         long double tolerance, unsigned remainingDepth) {
  if (!estimate.converged || estimate.absoluteError <= tolerance) {
    return estimate;
  }
  // Allocation of an absolute budget to each child gives an aggregate
  // integration criterion. At the depth or representability limit the
  // caller receives an unresolved quadrature.
  const long double midpoint = lower + (upper - lower) / 2;
  if (remainingDepth == 0 || !(lower < midpoint && midpoint < upper)) {
    Quadrature result = estimate;
    result.converged = false;
    return result;
  }
  const auto left = RefineKronrod(function, lower, midpoint,
      KronrodPanel(function, lower, midpoint), tolerance / 2,
      remainingDepth - 1);
  if (!left.converged) {
    return left;
  }
  const auto right = RefineKronrod(function, midpoint, upper,
      KronrodPanel(function, midpoint, upper), tolerance / 2,
      remainingDepth - 1);
  return Add(left, right);
}

Quadrature GaussKronrod(const Integrand& function, long double lower,
                        long double upper) {
  if (lower == upper) {
    Quadrature result;
    result.converged = true;
    return result;
  }
  constexpr unsigned MaximumSubdivisionDepth = 24;
  const auto whole = KronrodPanel(function, lower, upper);
  return RefineKronrod(function, lower, upper, whole,
      QuadratureGoal * std::fabs(whole.value), MaximumSubdivisionDepth);
}

long double TanhSinhPanel(const Integrand& function, long double lower,
                         long double upper, long double extent,
                         std::size_t halfPanels) {
  const long double width = upper - lower;
  const long double step = extent / static_cast<long double>(halfPanels);
  long double sum = width * (Pi / 4) * function(lower + width / 2);
  for (std::size_t index = 1; index <= halfPanels; ++index) {
    const long double t = step * static_cast<long double>(index);
    // x(t) = m + (b-a)/2 tanh((pi/2) sinh(t)); use exp(-2u) to
    // place symmetric samples without subtracting tanh(u) from one.
    const long double tail = std::exp(-Pi * std::sinh(t));
    const long double factor = 1 + tail;
    const long double offset = width * tail / factor;
    const long double derivative = width * Pi * std::cosh(t) *
        tail / (factor * factor);
    const long double weight =
        index == halfPanels ? derivative / 2 : derivative;
    sum += weight * (function(lower + offset) + function(upper - offset));
  }
  return step * sum;
}

Quadrature TanhSinh(const Integrand& function, long double lower,
                    long double upper, long double functionBound) {
  // The double-exponential transform maps the omitted two real-axis tails
  // to two intervals of known length. Their possible integral is bounded
  // using the analytically bounded Green-function integrand in this case.
  constexpr long double Extent = 4;
  constexpr std::size_t InitialHalfPanels = 4;
  constexpr std::size_t MaximumHalfPanels = 4096;
  const long double tail = std::exp(-Pi * std::sinh(Extent));
  const long double tailBound =
      2 * functionBound * (upper - lower) * tail / (1 + tail);
  long double previous =
      TanhSinhPanel(function, lower, upper, Extent, InitialHalfPanels);
  Quadrature result;
  for (std::size_t panels = 2 * InitialHalfPanels; panels <= MaximumHalfPanels;
       panels *= 2) {
    result.value = TanhSinhPanel(function, lower, upper, Extent, panels);
    // Nested trapezoid differences estimate quadrature error independently
    // of the Gauss/Kronrod rule. Include the known tail and accumulation
    // allowance before checking the requested resolution.
    result.absoluteError = 2 * std::fabs(result.value - previous) +
        Roundoff * std::fabs(result.value) + tailBound;
    if (!std::isfinite(result.absoluteError)) {
      return result;
    }
    if (result.absoluteError <= QuadratureGoal * std::fabs(result.value)) {
      result.converged = true;
      return result;
    }
    previous = result.value;
  }
  return result;
}

struct StoppedOrbit {
  long double normalization; // A0 [kg/m].
  long double energyInterceptJ; // E' [J].
  long double energySlopeJ;     // u p' [J].
  long double jacobianFactor;   // Gamma^2 p'/c^2 [kg s/m].
  long double constraintJ;      // a = w Gamma u p'/2 [J].

  long double Jacobian(long double pitch) const {
    // J(zeta)=Gamma E(zeta) p'/c^2, with E=Gamma(E'+u p' zeta).
    return jacobianFactor * (energyInterceptJ + energySlopeJ * pitch);
  }

  long double ScaleDerivative(long double pitch) const {
    // s'=1/(J d), where J d=A0 (1-zeta^2)/zeta on the positive-pitch bin.
    return pitch / (normalization * (1 - pitch * pitch));
  }

  long double ScaleDifference(long double lower, long double upper) const {
    // s(upper)-s(lower) = -log[(1-upper^2)/(1-lower^2)]/(2 A0).
    // Factor the product and use log1p to maintain small endpoint distances.
    const long double fraction =
        (upper - lower) * (upper + lower) / (1 - lower * lower);
    return -std::log1p(-fraction) / (2 * normalization);
  }

  long double RightScaleSlope(long double pitch) const {
    // Difference quotient [s(r)-s(y)]/(r-y), continued to the exact
    // depletion endpoint with s'(r). Factoring (r-y) avoids 0/0 in
    // tanh-sinh abscissas rounded to the endpoint.
    const long double delta = OneBinUpperPitch - pitch;
    const long double slope =
        (OneBinUpperPitch + pitch) / (1 - pitch * pitch);
    const long double fraction = delta * slope;
    const long double factor =
        fraction == 0 ? 1 : -std::log1p(-fraction) / fraction;
    return slope * factor / (2 * normalization);
  }
};

} // namespace

Quadrature IntegrateGaussKronrod(const std::function<long double(long double)>& function,
                                long double lower, long double upper) {
  return GaussKronrod(function, lower, upper);
}

Quadrature IntegrateTanhSinh(const std::function<long double(long double)>& function,
                            long double lower, long double upper, long double functionBound) {
  return TanhSinh(function, lower, upper, functionBound);
}

bool EvaluateNormalForm(long double maximumJ, long double qJPerS,
                        std::size_t initialNode, std::size_t intervals,
                        NormalFormReference* output) {
  if (!output || intervals == 0 || initialNode > intervals ||
      !Positive(maximumJ) || !Positive(qJPerS)) {
    return false;
  }
  NormalFormReference result;
  result.lowerHitProbability =
      static_cast<long double>(intervals - initialNode) / intervals;
  if (initialNode != 0 && initialNode != intervals) {
    const long double initialJ =
        maximumJ * (static_cast<long double>(initialNode) / intervals);
    // The boundary-value ODE q W T''=-1 with zero values at 0 and M
    // has solution T(W)=W log(M/W)/q. Use the exact mesh index ratio
    // inside the logarithm when forming the continuum reference.
    result.meanExitTimeS = (initialJ / qJPerS) *
        std::log1p(static_cast<long double>(intervals - initialNode) /
                   initialNode);
    // For the uniform stopped chain, Δ²T_i=-h/(q i). Summing the first
    // differences and imposing T_0=T_N=0 gives T_i=(W_i/q)(H_N-H_i).
    long double harmonicDifference = 0;
    std::size_t index = initialNode;
    while (index < intervals) {
      ++index;
      harmonicDifference += 1.0L / index;
    }
    result.discreteMeanExitTimeS = (initialJ / qJPerS) * harmonicDifference;
    if (!Positive(result.meanExitTimeS) ||
        !Positive(result.discreteMeanExitTimeS)) {
      return false;
    }
  }
  *output = result;
  return true;
}

bool EvaluateOneBin(const OneBinInput& input, OneBinReference* output) {
  if (!output || !Positive(input.massKg) ||
      !Positive(std::fabs(input.chargeC)) ||
      !Positive(input.vacuumPermeabilityHPerM) || !Positive(input.fieldT) ||
      !Positive(input.volumeM3) || !Positive(input.waveSpeedMPerS) ||
      input.waveSpeedMPerS >= SpeedOfLightMPerS ||
      !Positive(input.waveMomentumKgMPerS) || !Positive(input.particleWeight)) {
    return false;
  }
  const long double c = SpeedOfLightMPerS;
  const long double u = input.waveSpeedMPerS;
  const long double momentum = input.waveMomentumKgMPerS;
  const long double beta = u / c;
  const long double gamma = 1 / std::sqrt((1 - beta) * (1 + beta));
  const long double restEnergy = input.massKg * c * c;
  OneBinReference result;
  // k_res=k_star/zeta for this branch. With edges [k_star,8 k_star],
  // 1/8 <= zeta <= 1 is resonant. The planned stopping interval lies
  // strictly inside it. A0 normalizes the real single-helicity magnetic
  // spectral variance and the stored reservoir is magnetic energy W.
  result.kStarPerM = std::fabs(input.chargeC) * input.fieldT * gamma /
      momentum;
  const long double binWidth = 7 * result.kStarPerM;
  const StoppedOrbit orbit = {
      Pi * input.vacuumPermeabilityHPerM * input.chargeC * input.chargeC /
          (input.volumeM3 * binWidth),
      std::hypot(restEnergy, c * momentum),
      u * momentum,
      gamma * gamma * momentum / (c * c),
      (input.particleWeight / 2) * gamma * u * momentum,
  };
  if (!Positive(result.kStarPerM) || !Positive(orbit.normalization) ||
      !Positive(orbit.energyInterceptJ) || !Positive(orbit.energySlopeJ) ||
      !Positive(orbit.jacobianFactor) || !Positive(orbit.constraintJ)) {
    return false;
  }
  result.normalization = orbit.normalization;
  result.constraintJ = orbit.constraintJ;
  const long double lower = OneBinLowerPitch;
  const long double initial = OneBinInitialPitch;
  const long double upper = OneBinUpperPitch;
  const long double initialScale = orbit.ScaleDifference(lower, initial);
  const long double upperScale = orbit.ScaleDifference(lower, upper);
  const long double upperHit = initialScale / upperScale;
  if (!(upperHit > 0 && upperHit < 1)) {
    return false;
  }
  result.upperHitProbability = upperHit;

  // Compare the analytic scale to integration of the derivative at the
  // declared points. s(l)=0 is exact in both evaluations.
  const Integrand scaleDerivative = [&orbit](long double pitch) {
    return orbit.ScaleDerivative(pitch);
  };
  for (std::size_t index = 0; index < OneBinScalePoints; ++index) {
    const long double pitch = lower + (upper - lower) *
        (static_cast<long double>(index) / (OneBinScalePoints - 1));
    const auto integrated = GaussKronrod(scaleDerivative, lower, pitch);
    const long double analytic = orbit.ScaleDifference(lower, pitch);
    if (!integrated.converged || !std::isfinite(analytic)) {
      return false;
    }
    result.pitch.push_back(pitch);
    result.scale.push_back(analytic);
    result.integratedScale.push_back(integrated.value);
  }

  // Speed density is m=J/W with W=a(r-y), which diverges as 1/(r-y).
  // Evaluate the Green kernel on each smooth side of its cusp at zeta0:
  // G=(1-P_r)(s(y)-s(l)) below zeta0 and G=P_r(s(r)-s(y)) above.
  const Integrand leftGreen = [&](long double pitch) {
    const long double density = orbit.Jacobian(pitch) /
        (orbit.constraintJ * (upper - pitch));
    return (1 - upperHit) * orbit.ScaleDifference(lower, pitch) * density;
  };
  const Integrand rightGreen = [&](long double pitch) {
    return upperHit * orbit.RightScaleSlope(pitch) *
        (orbit.Jacobian(pitch) / orbit.constraintJ);
  };
  // The scale and J increase on this positive interval. The upper
  // Green factor cancels the singular speed density, so that
  // lim_{y -> r} G J/W = P_r s'(r) J(r)/a [s]. A finite scale endpoint
  // and finite speed-weighted scale difference make the stopped upper
  // boundary accessible. The lower endpoint is regular since W(l)>0.
  const long double upperJacobian = orbit.Jacobian(upper);
  result.upperIntegrandLimitS =
      upperHit * orbit.ScaleDerivative(upper) *
      (upperJacobian / orbit.constraintJ);
  const long double leftBound = (1 - upperHit) * initialScale *
      (upperJacobian / (orbit.constraintJ * (upper - initial)));
  if (!Positive(leftBound) || !Positive(result.upperIntegrandLimitS)) {
    return false;
  }

  // The relative difference between F(r-delta) and the positive F(r) for
  // F=GJ/W is bounded by delta*(J'(r)/J(r)+s''(r)/s'(r)). This follows
  // from the linear J and from s'(r-delta) <= [s(r)-s(r-delta)]/delta
  // <= s'(r), with 0 < s''(y) <= s''(r). Report sampled approach and
  // the analytical bound including long-double roundoff.
  const long double jacobianRelativeSlope = orbit.energySlopeJ /
      (orbit.energyInterceptJ + orbit.energySlopeJ * upper);
  const long double scaleRelativeSlope =
      (1 + upper * upper) / (upper * (1 - upper * upper));
  for (int exponent : {8, 12, 16, 20}) {
    const long double delta = std::ldexp(1.0L, -exponent);
    const long double sample = rightGreen(upper - delta);
    if (!Positive(sample)) {
      return false;
    }
    const long double relativeDifference =
        std::fabs(sample / result.upperIntegrandLimitS - 1);
    result.endpointDistance.push_back(delta);
    result.endpointRelativeError.push_back(relativeDifference);
    result.endpointRelativeBound.push_back(
        delta * (jacobianRelativeSlope + scaleRelativeSlope) + Roundoff);
    result.maxEndpointRelativeError =
        std::max(result.maxEndpointRelativeError, relativeDifference);
  }

  result.gaussKronrod = Add(GaussKronrod(leftGreen, lower, initial),
                            GaussKronrod(rightGreen, initial, upper));
  result.tanhSinh = Add(TanhSinh(leftGreen, lower, initial, leftBound),
                        TanhSinh(rightGreen, initial, upper,
                                 result.upperIntegrandLimitS));
  if (!result.gaussKronrod.converged || !result.tanhSinh.converged ||
      !Positive(result.gaussKronrod.value) || !Positive(result.tanhSinh.value)) {
    return false;
  }
  *output = std::move(result);
  return true;
}

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
