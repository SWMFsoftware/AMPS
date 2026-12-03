#include "sep_b9_legacy_exchange.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace Turbulence { namespace LegacyExchange {
namespace {

using Transport::Status;
using Transport::StatusCode;

Status Invalid(const char* reason) { return Status::Error(StatusCode::InvalidArgument, reason); }
bool Positive(long double x) { return std::isfinite(x) && x > 0; }
bool Nonnegative(long double x) { return std::isfinite(x) && x >= 0; }

long double RestEnergy(const Frame& frame) {
  const long double c = frame.plasma.lightSpeedMPerS;
  return frame.plasma.protonMassKg * c * c;
}

long double ResonanceScale(const Frame& frame, long double momentum) {
  return frame.gamma * frame.plasma.protonChargeC * frame.plasma.magneticFieldT / momentum;
}

long double WaveEnergy(const Frame& frame, long double momentum) {
  return std::hypot(RestEnergy(frame), momentum * frame.plasma.lightSpeedMPerS);
}

struct Interval { long double lo, hi; bool loClosed, hiClosed; };

Interval AccessiblePitch(const Frame& frame, const Orbit& orbit, const LegacyRates::SlabBand& band,
                         double floorJ) {
  const long double scale = ResonanceScale(frame, orbit.momentum);
  const long double nearGap = scale / band.highPerM;
  const long double farGap = std::min(1.0L, scale / band.lowPerM);
  Interval bounds = orbit.pitch > 0 ?
      Interval{nearGap, farGap, band.upperIncluded, true} :
      Interval{-farGap, -nearGap, true, band.upperIncluded};
  // K is affine in branch pitch at fixed p'. Measure the floor from the
  // decoded incoming kinetic energy to avoid subtracting rest energies.
  if (floorJ > 0) {
    const long double limit = orbit.pitch + (floorJ - orbit.kinetic) /
        (frame.gamma * frame.alfven * orbit.momentum);
    if (limit > bounds.lo) {
      bounds.lo = limit;
      bounds.loClosed = true;
    }
  }
  return bounds;
}

bool Contains(const Interval& x, long double pitch) {
  return (pitch > x.lo || (x.loClosed && pitch == x.lo)) &&
         (pitch < x.hi || (x.hiClosed && pitch == x.hi));
}

}  // namespace

Status PrepareFrame(const LegacyRates::Background& plasma, int branch, int orientation, Frame* frame) {
  if (!frame || (branch != 1 && branch != -1) || (orientation != 1 && orientation != -1) ||
      !Positive(plasma.magneticFieldT) || !Positive(plasma.massDensityKgPerM3) ||
      !Positive(plasma.protonMassKg) || !Positive(plasma.protonChargeC) ||
      !Positive(plasma.permeability) || !Positive(plasma.lightSpeedMPerS)) {
    return Invalid("B9 requires signed branch/line and finite positive SI plasma");
  }
  const long double speed = plasma.magneticFieldT /
      std::sqrt(static_cast<long double>(plasma.permeability) * plasma.massDensityKgPerM3);
  const long double beta = speed / plasma.lightSpeedMPerS;
  if (!(beta > 0 && beta < 1)) return Invalid("B9 requires subluminal Alfven speed");
  frame->plasma = plasma;
  frame->branch = branch;
  frame->orientation = orientation;
  frame->alfven = speed;
  frame->gamma = 1 / std::sqrt((1 - beta) * (1 + beta));
  return Status::Ok();
}

Status Decode(const Frame& frame, Velocity velocity, Orbit* orbit) {
  const long double c = frame.plasma.lightSpeedMPerS;
  const long double fieldParallel = frame.orientation * static_cast<long double>(velocity.parallel);
  const long double beta = std::hypot(fieldParallel, static_cast<long double>(velocity.normal)) / c;
  if (!orbit || !Nonnegative(velocity.normal) || !(beta >= 0 && beta < 1) || !Positive(frame.alfven))
    return Status::Error(StatusCode::InvalidParticleState, "invalid B9 incoming velocity or frame");

  const long double gamma = 1 / std::sqrt((1 - beta) * (1 + beta));
  const long double gammaMass = gamma * frame.plasma.protonMassKg;
  const long double alongWave = frame.gamma * gammaMass *
      (frame.branch * fieldParallel - frame.alfven);
  Orbit staged;
  staged.momentum = std::hypot(alongWave, gammaMass * velocity.normal);
  staged.pitch = staged.momentum == 0 ? 0 : alongWave / staged.momentum;
  // K=mc² gamma² beta²/(gamma+1) stays accurate at nonrelativistic speeds.
  staged.kinetic = RestEnergy(frame) * (gamma * beta) * (gamma * beta) / (gamma + 1);
  staged.parallelMomentum = gammaMass * fieldParallel;
  if (!Nonnegative(staged.kinetic) || !Nonnegative(staged.momentum))
    return Status::Error(StatusCode::InvalidParticleState, "B9 velocity decoding overflowed");
  *orbit = staged;
  return Status::Ok();
}

Velocity Encode(const Frame& frame, long double momentum, long double pitch) {
  const long double c = frame.plasma.lightSpeedMPerS;
  const long double primedEnergy = WaveEnergy(frame, momentum);
  const long double energy = frame.gamma * (primedEnergy + frame.alfven * momentum * pitch);
  const long double parallel = frame.gamma * (momentum * pitch + (frame.alfven / c) * (primedEnergy / c));
  const long double normal = momentum * std::sqrt((1 - pitch) * (1 + pitch));
  return Velocity(static_cast<double>(frame.orientation * frame.branch * (parallel * c) * c / energy),
                  static_cast<double>((normal * c) * c / energy));
}

long double ReadbackAllowance(double weight, const Orbit& before, const Orbit& after,
                              long double summedMagneticOperandsJ) {
  // Binary64 velocity encodings perturb K, whose leading operand is mv²/2.
  // Scale the budget by those kinetic operands and the rounded magnetic
  // owner operands. The rest mass does not mask a small transfer.
  return 64 * std::numeric_limits<double>::epsilon() *
      (weight * (before.kinetic + after.kinetic) + 2 * summedMagneticOperandsJ);
}

Exchange Propose(const Frame& frame, Velocity before, double weight, int bin, double waveJ,
                 long double requestTotalJ, double floorJ) {
  Exchange result;
  result.velocity = before;
  result.magneticJ = waveJ;
  result.requestTotalJ = requestTotalJ;
  if (!Positive(weight) || !Nonnegative(waveJ) || !Nonnegative(floorJ) ||
      !std::isfinite(requestTotalJ) || bin < -1 || bin >= int(LegacyRates::SpectralBins)) {
    result.status = Invalid("invalid B9 exchange weight, request, bin or energy");
    return result;
  }
  Orbit orbit;
  result.status = Decode(frame, before, &orbit);
  if (!result.status.ok() || requestTotalJ == 0) return result;

  result.outcome = Outcome::Unresolved;
  const auto band = LegacyRates::SupportedSlabBand(bin);
  if (waveJ == 0 || orbit.pitch == 0 || band.shapeIntegralPerM == 0) return result;
  const auto bounds = AccessiblePitch(frame, orbit, band, floorJ);
  result.lowerPitch = bounds.lo;
  result.upperPitch = bounds.hi;
  if (!Contains(bounds, orbit.pitch) || orbit.kinetic < floorJ) return result;

  const long double slope = weight * frame.gamma * frame.alfven * orbit.momentum;
  result.growthCapacityJ = slope * (orbit.pitch - bounds.lo);
  const long double upward = slope * (bounds.hi - orbit.pitch);
  result.dampingCapacityJ = std::min(2.0L * waveJ, upward);
  if (requestTotalJ > result.growthCapacityJ || -requestTotalJ > result.dampingCapacityJ ||
      (requestTotalJ == result.growthCapacityJ && !bounds.loClosed) ||
      (-requestTotalJ == upward && !bounds.hiClosed)) return result;

  // Clamp arithmetic only by using the exact declared endpoint on equality.
  // An encoded orbit which crosses an edge is an explicit resolution failure.
  const long double pitch = requestTotalJ == result.growthCapacityJ ? bounds.lo :
      -requestTotalJ == upward ? bounds.hi : orbit.pitch - requestTotalJ / slope;
  const double nextWave = static_cast<double>(waveJ + requestTotalJ / 2);
  const Velocity next = Encode(frame, orbit.momentum, pitch);
  Orbit readback;
  result.outcome = Outcome::Resolution;
  if (!Nonnegative(nextWave) || nextWave == waveJ ||
      !Decode(frame, next, &readback).ok()) return result;
  const auto encodedBounds = AccessiblePitch(frame, readback, band, floorJ);
  if (!Contains(encodedBounds, readback.pitch) || readback.kinetic < floorJ) return result;

  const long double particleJ = weight * (readback.kinetic - orbit.kinetic);
  const long double waveChangeJ = 2 * (static_cast<long double>(nextWave) - waveJ);
  result.residualJ = particleJ + waveChangeJ;
  result.toleranceJ = ReadbackAllowance(weight, orbit, readback, static_cast<long double>(waveJ)+nextWave);
  const long double epsilon=64*std::numeric_limits<double>::epsilon();
  const long double momentumWork=weight*frame.branch*frame.alfven*
      (readback.parallelMomentum-orbit.parallelMomentum);
  if (std::abs(requestTotalJ) <= 8 * result.toleranceJ ||
      std::abs(particleJ + requestTotalJ) > result.toleranceJ ||
      std::abs(momentumWork + requestTotalJ) > result.toleranceJ ||
      std::abs(readback.momentum-orbit.momentum)>epsilon*orbit.momentum ||
      std::abs(result.residualJ) > result.toleranceJ) return result;
  result.velocity = next;
  result.magneticJ = nextWave;
  result.outcome = Outcome::Applied;
  return result;
}

Status BuildPitchMesh(const Frame& frame, long double momentum, double maximumSpacing, PitchMesh* mesh) {
  if (!mesh || !Positive(momentum) || !(maximumSpacing >= 1e-4 && maximumSpacing <= 1))
    return Invalid("B9 needs finite primed momentum and supported pitch spacing");
  // Every supported k-edge maps to a node on each pitch side. A link stays
  // within one bin even when its endpoint is shared with an adjacent bin.
  std::vector<long double> cuts{-1, 0, 1};
  const auto slab = LegacyRates::SupportedSlabBand(-1);
  auto edges = LegacyRates::SpectralEdgesPerM();
  const long double scale = ResonanceScale(frame, momentum);
  auto add = [&](double k) {
    const long double p = scale / k;
    if (p > 0 && p < 1) { cuts.push_back(-p); cuts.push_back(p); }
  };
  add(slab.lowPerM);
  add(slab.highPerM);
  for (double k : edges)
    if (k > slab.lowPerM && k < slab.highPerM) add(k);
  std::sort(cuts.begin(), cuts.end());
  PitchMesh result;
  result.momentum = momentum;
  result.pitch.push_back(cuts.front());
  for (std::size_t j = 1; j < cuts.size(); ++j) {
    const long double left = cuts[j-1], right = cuts[j];
    if (right == left) continue;
    const int bin = LegacyRates::FindSupportedBin(static_cast<double>(scale / std::abs((left+right)/2)));
    // Only accessible intervals need refinement. The unused gap states
    // allow native readback of an initially nonresonant orbit.
    const int links = bin < 0 ? 1 : static_cast<int>(std::ceil((right-left)/maximumSpacing));
    for (int k = 1; k <= links; ++k) {
      result.pitch.push_back(k == links ? right : left + (right-left)*k/links);
      result.linkBin.push_back(bin);
    }
  }
  *mesh = std::move(result);
  return Status::Ok();
}

Status RateTable(const Frame& frame, const PitchMesh& mesh, const FrozenWaves& waves,
                 std::vector<LinkRates>* rates) {
  if (!rates || !Positive(waves.volumeM3) || !Positive(mesh.momentum) ||
      mesh.pitch.size() < 2 || mesh.pitch.size() != mesh.linkBin.size()+1)
    return Invalid("invalid B9 frozen-wave or pitch-mesh state");
  const auto& plasma = frame.plasma;
  const long double eprime = WaveEnergy(frame, mesh.momentum);
  const long double gammaPrime = eprime / RestEnergy(frame);
  const long double scale = ResonanceScale(frame, mesh.momentum);
  const long double omega = plasma.protonChargeC * static_cast<long double>(plasma.magneticFieldT) /
      plasma.protonMassKg;
  constexpr long double pi = 3.141592653589793238462643383279502884L;
  const long double coefficient = pi * omega /
      (2 * gammaPrime * plasma.massDensityKgPerM3 * frame.alfven * frame.alfven);
  static const auto bands = [] {
    std::array<LegacyRates::SlabBand, LegacyRates::SpectralBins> bins{};
    for (std::size_t j=0; j<bins.size(); ++j) bins[j]=LegacyRates::SupportedSlabBand(static_cast<int>(j));
    return bins;
  }();
  static const auto full = LegacyRates::SupportedSlabBand(-1);
  std::vector<LinkRates> proposed(mesh.pitch.size());
  for (std::size_t j = 0; j < mesh.linkBin.size(); ++j) {
    const int bin = mesh.linkBin[j];
    if (bin < 0) continue;
    if (bin >= int(bands.size())) return Invalid("invalid B9 link bin");
    const long double wave = waves.magneticJ[waves.resolved ? bin : 0];
    if (!Nonnegative(wave)) return Invalid("negative or nonfinite B9 magnetic energy");
    if (wave == 0) continue;

    const long double lo = mesh.pitch[j], hi = mesh.pitch[j+1], pitch = (lo+hi)/2;
    const long double hostK = scale / std::abs(pitch);
    const auto& band = waves.resolved ? bands[bin] : full;
    // Each side resonates with one harmonic. For equal harmonic energies its
    // total energy is E_B, so W'_eta = (E_B/V) S/∫S dk / gamma_A.
    const long double power = wave / waves.volumeM3 *
        LegacyRates::PhysicalSlabShape(hostK) / band.shapeIntegralPerM / frame.gamma;
    const long double diffusion = coefficient * (1-pitch*pitch) * hostK / frame.gamma * power;
    const long double conductance = diffusion / (hi-lo);
    auto clock = [&](long double mu) {
      return eprime / (frame.gamma * (eprime + frame.alfven * mesh.momentum * mu));
    };
    // Dual widths include only kinematically accessible faces. An energy
    // depletion removes a conducting link but does not change the measure
    // of its bordering pitch states. The half width at a slab endpoint
    // enforces a single zero flux wall without occupation in the gap.
    const long double widthLo = (hi-lo + (j > 0 && mesh.linkBin[j-1] >= 0 ? lo-mesh.pitch[j-1] : 0))/2;
    const long double widthHi = (hi-lo + (j+1 < mesh.linkBin.size() && mesh.linkBin[j+1] >= 0 ?
                                   mesh.pitch[j+2]-hi : 0))/2;
    proposed[j].rightPerS = conductance * clock(lo) / widthLo;
    proposed[j+1].leftPerS = conductance * clock(hi) / widthHi;
    if (!Positive(proposed[j].rightPerS) || !Positive(proposed[j+1].leftPerS))
      return Status::Error(StatusCode::UnresolvedCoefficient, "B9 positive pitch conductance is unresolved");
  }
  *rates = std::move(proposed);
  return Status::Ok();
}

ScatterStep Scatter(const Frame& frame, const PitchMesh& mesh, const std::vector<LinkRates>& rates,
                    std::size_t state, double weight, double durationS, Transport::RandomStream& random,
                    long double opticalDepth,std::vector<ScatterEvent>* events) {
  ScatterStep result;
  result.state = state;
  if (!Positive(weight) || !Nonnegative(durationS) || state >= mesh.pitch.size() ||
      rates.size() != mesh.pitch.size() || !Nonnegative(opticalDepth)) {
    result.status = Invalid("invalid B9 scattering input");
    return result;
  }
  // Local event progression reads frozen wave coefficients. Residence
  // contributes exact straight-line streaming for each accepted waiting
  // interval. No global owner is accessible from this value function.
  long double remaining = durationS;
  const long double slope = weight * frame.gamma * frame.alfven * mesh.momentum;
  while (remaining > 0) {
    const auto i = result.state;
    const auto rate = rates[i];
    const long double hazard = rate.leftPerS + rate.rightPerS;
    if (hazard>0 && opticalDepth==0)
      opticalDepth=-std::log(static_cast<long double>(random.UniformOpen01()));
    const long double wait = hazard > 0 ? opticalDepth/hazard :
        std::numeric_limits<long double>::infinity();
    const Velocity velocity = Encode(frame, mesh.momentum, mesh.pitch[i]);
    result.displacementM += velocity.parallel * std::min(wait, remaining);
    result.minimumDisplacementM=std::min(result.minimumDisplacementM,result.displacementM);
    result.maximumDisplacementM=std::max(result.maximumDisplacementM,result.displacementM);
    if (wait > remaining) {
      // A host step cuts the integrated hazard, not the random clock.
      // The unused optical depth survives a frozen-state publication.
      opticalDepth = hazard > 0 ? std::max(0.0L,opticalDepth-remaining*hazard) : opticalDepth;
      break;
    }
    if (!(remaining-wait < remaining)) {
      result.status = Status::Error(StatusCode::StepUnderflow, "B9 event waiting time cannot advance the clock");
      return result;
    }
    remaining -= wait;
    opticalDepth=0;
    const bool right = random.UniformOpen01() * hazard >= rate.leftPerS;
    const std::size_t next = right ? i+1 : i-1;
    const std::size_t link = std::min(i, next);
    if (next >= mesh.pitch.size() || mesh.linkBin[link] < 0 ||
        result.events == std::numeric_limits<std::uint64_t>::max()) {
      result.status = Invalid("B9 event attempted to cross a pitch wall");
      return result;
    }
    result.magneticChangeJ[mesh.linkBin[link]] -= slope * (mesh.pitch[next]-mesh.pitch[i])/2;
    if(events)events->push_back({durationS-remaining,i,next,mesh.linkBin[link]});
    result.state = next;
    ++result.events;
  }
  result.remainingOpticalDepth=opticalDepth;
  return result;
}

} } }
