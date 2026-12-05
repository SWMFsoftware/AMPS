#include "sep_a5_material_map.h"
#include "../util/sep_focused_transport_core.h"

#include <cmath>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
namespace T = Transport;

// During the material operator all scattering is reserved for the separate
// resonant collision operator. A zero coefficient *and derivative* remove
// the Gaussian kick, Ito drift and Milstein correction. Keep a named sample
// and count calls so the test checks the normal mover interface was exercised.
class MaterialOnlyDiffusion : public T::PitchAngleDiffusionProvider {
 public:
  mutable unsigned evaluations = 0;
  T::PitchAngleDiffusionSample Evaluate(double, double, double) const override {
    ++evaluations;
    T::PitchAngleDiffusionSample s;
    s.status = T::Status::Ok();
    s.valueState = T::CoefficientPhysics::ValueState::Finite;
    s.dMuMuPerS = 0;
    s.dDmuMuDmuPerS = 0;
    s.provenance = "A5.4 material operator; resonant scattering is a separate step";
    s.turbulenceStateIdentity = "A5.4 zero material diffusion";
    return s;
  }
};

// The collision stream is inaccessible to this adapter. Both RNG calls are
// intercepted: an incidental draw (even one multiplied by zero) invalidates
// the candidate, since it would change all subsequent seeded collisions.
class MaterialDrawAudit : public T::RandomStream {
 public:
  unsigned calls = 0;
  double UniformOpen01() override { ++calls; return 0.5; }
  double Normal01() override { ++calls; return 0; }
};
}

MaterialMapResult MapMaterialHalfStep(const T::ResonantCollision::Particle& initial,
    MaterialFlow flow, double ratePerS, double beginS, double durationS, double cMPerS) {
  MaterialMapResult result;
  result.particle = initial;
  const double endS = beginS + durationS;
  if (!std::isfinite(ratePerS) || !std::isfinite(beginS) || !std::isfinite(endS) ||
      !(durationS > 0 && endS > beginS) || !(std::isfinite(cMPerS) && cMPerS > 0)) {
    result.status = T::Status::Error(T::StatusCode::InvalidArgument, "invalid material interval or light speed");
    return result;
  }
  const double pPar = initial.parallelMomentumKgMPerS, pPerp = initial.perpendicularMomentumKgMPerS;
  const double p = std::hypot(pPar, pPerp);
  if (!(std::isfinite(p) && p > 0 && pPerp >= 0 && std::isfinite(initial.massKg) && initial.massKg > 0)) {
    result.status = T::Status::Error(T::StatusCode::InvalidParticleState, "material particle needs a defined pitch and mass");
    return result;
  }
  const double mu = pPar/p;
  // A truly static map copies its incoming vector exactly. A deforming
  // interval needs a resolvable pitch to evolve both components.
  if (flow != MaterialFlow::Static && ratePerS != 0 && pPerp > 0 && std::abs(mu) == 1) {
    result.status = T::Status::Error(T::StatusCode::UnresolvedCoefficient, "binary64 pitch lost the transverse momentum");
    return result;
  }

  // On the axis d_s ln|B|=0, there is no motion of the plasma relative to
  // the material line, and the full gyrotropic equations in the core are
  // dmu/dt = mu(1-mu²)(theta-3S)/2,
  // d ln p/dt = -[(1-mu²)theta+(3mu²-1)S]/2.
  // P sets theta=2H, S=0. X sets theta=0, S=a(t_mid). The analytic
  // endpoints require 1+a0*t>0 throughout X; the denominator is affine,
  // so checking both ends suffices. Hold this one midpoint snapshot fixed
  // for both deterministic midpoint half-advances inside the single call.
  T::FocusedTransportBackground bg;
  bg.equationMode = T::FocusedEquationMode::FullGyrotropic;
  switch (flow) {
    case MaterialFlow::Static:
      if (ratePerS != 0) {
        result.status = T::Status::Error(T::StatusCode::InvalidArgument, "static material flow requires zero rate");
        return result;
      }
      break;
    case MaterialFlow::PerpendicularExpansion:
      bg.velocityDivergencePerS = 2*ratePerS;
      break;
    case MaterialFlow::IncompressibleExtension: {
      const double beginFactor = 1+ratePerS*beginS, endFactor = 1+ratePerS*endS;
      const double midFactor = 1+ratePerS*(beginS+durationS/2);
      if (!(beginFactor > 0 && endFactor > 0 && midFactor > 0 &&
            std::isfinite(beginFactor) && std::isfinite(endFactor) && std::isfinite(midFactor))) {
        result.status = T::Status::Error(T::StatusCode::OutOfDomain, "X material deformation is singular");
        return result;
      }
      bg.fieldAlignedStrainPerS = ratePerS/midFactor;
      break;
    }
    default:
      result.status = T::Status::Error(T::StatusCode::InvalidArgument, "unknown A5 material background");
      return result;
  }

  MaterialOnlyDiffusion diffusion;
  MaterialDrawAudit rng;
  // A homogeneous material half step needs no absolute native line coordinate.
  // The core returns the trapezoid of v_parallel at its plasma-frame endpoints,
  // in metres. No wave accumulator exists in this operator.
  const auto advanced = T::AdvanceFocusedTransportDmumu(
      T::FocusedTransportState(0, p, mu), bg, initial.massKg, cMPerS, durationS, diffusion, rng, nullptr);
  result.providerEvaluations = diffusion.evaluations;
  result.randomDraws = rng.calls;
  result.status = advanced.status;
  if (!result.status.ok()) return result;
  if (rng.calls != 0 || diffusion.evaluations != 1 || advanced.stochasticMuIncrement != 0 ||
      advanced.deterministicMuIncrement != 0 || advanced.pitchAngleReflections != 0) {
    result.status = T::Status::Error(T::StatusCode::InvalidCoefficient, "material step changed the zero-diffusion operator");
    return result;
  }
  const double p1 = advanced.state.momentumKgMPerS, mu1 = advanced.state.mu;
  // Copy exactly unchanged components from the input pair on an identity map.
  // A needless (p_parallel,p_perp)->(p,mu)->(p_parallel,p_perp) round trip
  // would spuriously change the A4 no-op rebase branch in the static fixture.
  // Otherwise recover p_perp via (1-mu)(1+mu) to avoid subtracting mu² from 1.
  if (p1 != p || mu1 != mu) {
    const double newPar = p1*mu1, newPerp = p1*std::sqrt((1-mu1)*(1+mu1));
    if (!(std::isfinite(newPar) && std::isfinite(newPerp)) || (pPerp > 0 && newPerp == 0)) {
      result.status = T::Status::Error(T::StatusCode::InvalidParticleState, "unrepresentable mapped momentum");
      return result;
    }
    result.particle.parallelMomentumKgMPerS = newPar;
    result.particle.perpendicularMomentumKgMPerS = newPerp;
  }
  result.displacementM = advanced.displacementM;
  return result;
}
} } } }
