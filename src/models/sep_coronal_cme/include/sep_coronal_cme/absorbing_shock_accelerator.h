#ifndef SEP_CORONAL_CME_ABSORBING_SHOCK_ACCELERATOR_H
#define SEP_CORONAL_CME_ABSORBING_SHOCK_ACCELERATOR_H

#include "sep_status.h"

#include <cstddef>
#include <vector>

namespace SEP { namespace CoronalCME {

struct PlanarPrecursor {
  // Density normalized by its value at the shock. Fraction 0 is the
  // absorber and fraction 1 the shock.
  double phaseDensityRatio = 0.0;
  double escapeFactor = 0.0;
  // log(G) is retained when exp(log(G)) underflows in a suppressed tail.
  double logEscapeFactor = 0.0;
  double shockPhaseDensityIndex = 0.0;
};

// Analytic, steady absorbing-plane reference. X = integral(u1/kappa_n dx)
// is dimensionless and fraction is the fraction of that optical depth
// measured from the absorbing boundary.
Core::Result<PlanarPrecursor> EvaluatePlanarAbsorbingPrecursor(
    double opticalDepth, double opticalDepthFraction, double compression);

// For the same geometry with a finite far-boundary density, return the
// signed outward phase-density current per unit area. Both phase-density
// operands must use the same units. u1 is the positive shock-frame inflow.
Core::Result<double> PlanarPrecursorOutwardCurrent(
    double opticalDepth, double inflowMPerS, double shockPhaseDensity,
    double boundaryPhaseDensity);

struct AbsorbingShockSlice {
  double upstreamInflowMPerS = 0.0;
  double downstreamInflowMPerS = 0.0;
  double upstreamBohmFactorM2PerSJ = 0.0;  // kappa_1n/(p*v)
  double downstreamBohmFactorM2PerSJ = 0.0;  // kappa_2n/(p*v)
  double upstreamBoundaryDistanceM = 0.0;
};

struct ShockProtonCohort {
  double number = 0.0;
  double kineticEnergyPerProtonJ = 0.0;  // local plasma-frame kinetic energy
};

struct AbsorbingShockLoss {
  // First moments within one accepted substep. The loss epoch is relative
  // to the start of that call. Each side shares the same conditional
  // mean when its competing rates are frozen over a substep.
  double elapsedTimeS = 0.0;
  double kineticEnergyPerProtonJ = 0.0;
  double upstreamProtonNumber = 0.0;
  double downstreamProtonNumber = 0.0;
};

struct AbsorbingShockAdvance {
  ShockProtonCohort retained;
  std::vector<AbsorbingShockLoss> losses;
  double accelerationWorkJ = 0.0;
};

// Advance one injected or retained proton cohort over one frozen shock
// interval. A caller owns cohort birth times, interval splitting at changes
// of conditions, and the unresolved inventory after disconnection. This is
// the reduced absorbing benchmark with one-way losses. A transmitting
// interface needs its own coupled spatial solve.
//
// The characteristic integrates kinetic energy exactly for Bohm diffusion.
// The maximum fractional energy step controls midpoint integration of the
// loss hazards. Refuse an unfinished interval if the work limit is reached.
// Returns a complete candidate and never mutates the input.
Core::Result<AbsorbingShockAdvance> AdvanceAbsorbingShockCohort(
    const ShockProtonCohort& initial, const AbsorbingShockSlice& slice,
    double durationS, double maximumFractionalEnergyStep,
    std::size_t maximumSubsteps);

} }  // namespace SEP::CoronalCME

#endif  // SEP_CORONAL_CME_ABSORBING_SHOCK_ACCELERATOR_H
