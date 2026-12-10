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

Status ResolvedShape::Prepare(const Edges& edges,const std::vector<double>& knots,
                              const std::vector<double>& values,
                              std::shared_ptr<const ResolvedShape>* result) {
  if (!result || knots.size()<2 || values.size()!=knots.size())
    return Invalid("invalid spectral shape dimensions");
  for (std::size_t j=0;j<edges.size();++j)
    if (!Positive(edges[j]) || (j && edges[j]<=edges[j-1]))
      return Invalid("spectral edges must increase strictly");
  for (std::size_t j=0;j<knots.size();++j)
    if (!Positive(knots[j]) || !Nonnegative(values[j]) || (j && knots[j]<=knots[j-1]))
      return Invalid("invalid spectral shape knot or ordinate");
  for (std::size_t j=1;j+1<values.size();++j)
    if (values[j]==0) return Invalid("interior zero splits connected wave support");
  if (knots.size()==2 && values[0]==0 && values[1]==0)
    return Invalid("empty physical wave shape");
  if (knots.front()<edges.front() || knots.back()>edges.back())
    return Invalid("resolved grid does not contain physical wave support");
  std::shared_ptr<ResolvedShape> shape(new ResolvedShape);
  shape->edges_=edges;
  shape->knots_=knots;
  shape->values_=values;
  // Integrate S exactly in its declared representation. On each overlap
  // [l,r] between a spectral cell and a linear segment the physical area
  // is (r-l)(S(l)+S(r))/2. No extrapolated tails or numerical quadrature.
  for (std::size_t j=0;j<shape->integrals_.size();++j) {
    for (std::size_t k=1;k<knots.size();++k) {
      const long double l=std::max(edges[j],knots[k-1]);
      const long double r=std::min(edges[j+1],knots[k]);
      if (r>l) shape->integrals_[j]+=(r-l)*(shape->Value(l)+shape->Value(r))/2;
    }
    if (!Nonnegative(shape->integrals_[j])) return Invalid("spectral normalization overflow");
  }
  *result=shape;
  return Status::Ok();
}

long double ResolvedShape::Value(long double k) const {
  if (!(low()<=k && k<=high())) return 0;
  const auto upper=std::upper_bound(knots_.begin(),knots_.end(),k);
  if (upper==knots_.end()) return values_.back();
  const std::size_t j=static_cast<std::size_t>(upper-knots_.begin());
  const long double h=static_cast<long double>(knots_[j])-knots_[j-1];
  return ((knots_[j]-k)*values_[j-1]+(k-knots_[j-1])*values_[j])/h;
}

int ResolvedShape::Bin(long double k) const {
  if (!(low()<=k && k<=high())) return -1;
  // Search mid-link k, with upper-inclusive global support if queried
  // exactly at the last edge. The mesh owns both sides of an interior cut.
  const auto upper=std::upper_bound(edges_.begin(),edges_.end(),k);
  if (upper==edges_.end()) return static_cast<int>(integrals_.size())-1;
  return static_cast<int>(upper-edges_.begin())-1;
}

Status BuildPitchMesh(const Frame& frame, long double momentum, double maximumSpacing, PitchMesh* mesh,
                      const ResolvedShape* shape) {
  if (!mesh || !Positive(momentum) || !(maximumSpacing >= 1e-4 && maximumSpacing <= 1))
    return Invalid("B9 needs finite primed momentum and supported pitch spacing");
  // Every supported k-edge maps to a node on each pitch side. A link stays
  // within one bin even when its endpoint is shared with an adjacent bin.
  std::vector<long double> cuts{-1, 0, 1};
  const auto slab = LegacyRates::SupportedSlabBand(-1);
  const double low=shape ? shape->low() : slab.lowPerM;
  const double high=shape ? shape->high() : slab.highPerM;
  const auto edges=shape ? shape->edges() : LegacyRates::SpectralEdgesPerM();
  const long double scale = ResonanceScale(frame, momentum);
  auto add = [&](double k) {
    const long double p = scale / k;
    if (p > 0 && p < 1) { cuts.push_back(-p); cuts.push_back(p); }
  };
  add(low);
  add(high);
  for (double k : edges)
    if (k > low && k < high) add(k);
  std::sort(cuts.begin(), cuts.end());
  PitchMesh result;
  result.momentum = momentum;
  result.pitch.push_back(cuts.front());
  for (std::size_t j = 1; j < cuts.size(); ++j) {
    const long double left = cuts[j-1], right = cuts[j];
    if (right == left) continue;
    const long double kMid=scale/std::abs((left+right)/2);
    const int bin=shape ? shape->Bin(kMid) : LegacyRates::FindSupportedBin(static_cast<double>(kMid));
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
  if (waves.shape) {
    if (!waves.resolved) return Invalid("custom spectrum requires resolved storage");
    // Diagnose positive energy with zero within-bin normalization even if
    // no particle happens to resonate with that bin during this call.
    for (std::size_t j=0;j<waves.magneticJ.size();++j)
      if (!Nonnegative(waves.magneticJ[j]) ||
          (waves.magneticJ[j]>0 && !(waves.shape->integral(j)>0)))
        return Invalid("unrepresentable resolved spectral energy");
  }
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
    const long double power = waves.shape ?
        wave / waves.volumeM3 * waves.shape->Value(hostK)/waves.shape->integral(bin)/frame.gamma :
        wave / waves.volumeM3 *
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

namespace {
Status ValidateSlabWaves(const FrozenWaves& waves) {
  if (!waves.resolved || !Positive(waves.volumeM3))
    return Invalid("two-frame exchange requires resolved magnetic joules and positive volume");
  // A bin outside the supplied physical support has zero normalization.
  // A positive store there has no defined density W(k), even on an empty
  // cell or on a particle that never accesses that bin. The legacy shape
  // is immutable, so its support need only be integrated once.
  static const auto supported=[]() {
    std::array<bool,LegacyRates::SpectralBins> result{};
    for (std::size_t j=0;j<result.size();++j)
      result[j]=LegacyRates::SupportedSlabBand(static_cast<int>(j)).shapeIntegralPerM>0;
    return result;
  }();
  for (std::size_t j=0;j<waves.magneticJ.size();++j) {
    const bool hasShape=waves.shape ? waves.shape->integral(j)>0 : supported[j];
    if (!Nonnegative(waves.magneticJ[j]) || (waves.magneticJ[j]>0 && !hasShape))
      return Invalid("invalid slab bin energy or zero spectral normalization");
  }
  return Status::Ok();
}
} // namespace

Status OutgoingSlabJumps(const Frame& frame, long double momentum,
                         long double pitch, double maximumSpacing,
                         const FrozenWaves& waves, BranchJumps* result,
                         long double boostPitchError) {
  if (!result || !Nonnegative(boostPitchError) || !std::isfinite(pitch) || std::abs(pitch)>1)
    return Invalid("invalid branch-frame pitch or missing jump output");
  PitchMesh mesh;
  Status status=BuildPitchMesh(frame,momentum,maximumSpacing,&mesh,waves.shape.get());
  if (!status.ok()) return status;

  // A kick in the opposite Alfven frame changes this orbit's p' and pitch.
  // Evaluate its outgoing generator at x itself. On a native node the
  // two adjacent edges retain their own bin IDs and the old wall rule.
  // In an open interval both pieces belong to the original undivided
  // edge, including linkBin=-1 throughout a resonance gap.
  const auto found=std::lower_bound(mesh.pitch.begin(),mesh.pitch.end(),pitch);
  const std::size_t i=static_cast<std::size_t>(found-mesh.pitch.begin());
  if (found==mesh.pitch.end()) return Invalid("pitch beyond slab mesh");
  // A foreign orbit lacks this branch's authoritative node identity.
  // At physical bin/gap edges, uncertainty in the boost can change the
  // recipient or turn a forbidden jump on. At a powered subdivision
  // inside one bin, the near-link rate still behaves as D/(m*|x-x_j|).
  // If the input interval straddles x_j, even the direction of that
  // rapidly firing mark is unresolved. Refuse before staging a kick.
  // A known firing node has zero boost uncertainty and retains its exact
  // native rates. A knot internal to a powerless bin has zero rates on
  // both sides. Neither case requires a change to the represented phase.
  if (boostPitchError>0) {
    const std::size_t first=i==0 ? 0 : i-1;
    for (std::size_t j=first;j<=i;++j) {
      if (j==0 || j>=mesh.linkBin.size() ||
          std::abs(pitch-mesh.pitch[j])>boostPitchError) continue;
      const int left=mesh.linkBin[j-1], right=mesh.linkBin[j];
      if (left!=right)
        return Status::Error(StatusCode::UnresolvedCoefficient,"ambiguous boosted slab edge");
      if (left>=0 && waves.magneticJ[ waves.resolved ? left : 0 ]>0)
        return Status::Error(StatusCode::UnresolvedCoefficient,"ambiguous boosted pitch subdivision");
    }
  }
  if (*found!=pitch) {
    if (i==0) return Invalid("pitch below slab mesh");
    const int bin=mesh.linkBin[i-1];
    mesh.pitch.insert(found,pitch);
    mesh.linkBin.insert(mesh.linkBin.begin()+i,bin);
  }

  // RateTable evaluates g(x) D'(face)/(m h) in plasma seconds, where h
  // is the link length, m is half the sum of accessible adjacent lengths
  // and g=E'/E. Only row i belongs to this particle: inserting x must
  // never alter another particle's grid. Retain the original orbit and
  // restart its native grid lookup at each actual (possibly foreign) kick.
  std::vector<LinkRates> rates;
  status=RateTable(frame,mesh,waves,&rates);
  if (!status.ok()) return status;
  BranchJumps staged;
  if (i>0) {
    staged.left.destinationPitch=mesh.pitch[i-1];
    staged.left.magneticBin=mesh.linkBin[i-1];
    staged.left.hostRatePerS=rates[i].leftPerS;
  }
  if (i+1<mesh.pitch.size()) {
    staged.right.destinationPitch=mesh.pitch[i+1];
    staged.right.magneticBin=mesh.linkBin[i];
    staged.right.hostRatePerS=rates[i].rightPerS;
  }
  *result=staged;
  return Status::Ok();
}

Status BuildSlabGenerator(const Frame& last, long double momentum, long double pitch,
                          double weight, double spacing, const std::array<FrozenWaves,2>& waves,
                          SlabGenerator* result) {
  if (!result || (last.branch!=1 && last.branch!=-1) || !(spacing>=1e-4 && spacing<=1) ||
      !Positive(momentum) || !Positive(weight) || !std::isfinite(pitch) ||
      std::abs(pitch)>1 || waves[0].volumeM3!=waves[1].volumeM3)
    return Invalid("invalid common particle or slab volume");

  // Both generators act on ONE phase point. Transform directly between
  // the wave frames to avoid an intermediate binary64 PIC velocity.
  // For opposite branch-oriented axes the longitudinal component is
  // -(gamma_rel p' x + gamma_rel v_rel E'/c^2), where gamma_rel =
  // 2 gamma_A^2 - 1 and gamma_rel v_rel = 2 gamma_A^2 v_A.
  const long double c=last.plasma.lightSpeedMPerS;
  const long double gamma2=last.gamma*last.gamma;
  const long double transverse=momentum*std::sqrt((1-pitch)*(1+pitch));
  SlabGenerator candidate;
  for (int k=0;k<2;++k) {
    Frame frame=last;
    frame.branch=k==0 ? 1 : -1;
    const auto valid=ValidateSlabWaves(waves[k]);
    if (!valid.ok()) return valid;
    if (std::none_of(waves[k].magneticJ.begin(),waves[k].magneticJ.end(),
                     [](double joules) {return joules>0;})) continue;
    long double p=momentum,x=pitch,boostError=0;
    if (frame.branch!=last.branch) {
      const long double parallel=-((2*gamma2-1)*momentum*pitch+
          2*gamma2*last.alfven*WaveEnergy(last,momentum)/(c*c));
      p=std::hypot(parallel,transverse);
      if (p==0) continue; // k_res = gamma_A |q|B / |p_parallel'| is outside the slab
      if (!Positive(p)) return Invalid("nonfinite boosted slab momentum");
      x=parallel/p;
      // Bound forward arithmetic relative to the *unsummed* momentum
      // operands, since they may nearly cancel. Division by p converts
      // momentum error into a conservative absolute pitch/edge allowance.
      boostError=64*std::numeric_limits<long double>::epsilon()*
          (1+((2*gamma2-1)*momentum+2*gamma2*last.alfven*WaveEnergy(last,momentum)/(c*c))/p);
    }
    BranchJumps links;
    const Status status=OutgoingSlabJumps(frame,p,x,spacing,waves[k],&links,boostError);
    if (!status.ok()) return status;
    for (int d=0;d<2;++d) {
      auto& mark=candidate.marks[2*k+d];
      mark.branch=frame.branch;
      mark.momentum=p;
      mark.link=d==0 ? links.left : links.right;
      if (mark.link.hostRatePerS==0) continue;
      // In the firing frame p' is unchanged. In plasma coordinates
      // delta K = gamma_A v_A p' delta x because x is branch-oriented.
      // Magnetic energy is half the total wave energy. Only this bin
      // is payable if this mark fires. Construction never debits a bin.
      mark.magneticJ=-weight*frame.gamma*frame.alfven*p*(mark.link.destinationPitch-x)/2;
      candidate.totalPerS+=mark.link.hostRatePerS;
      if (!std::isfinite(mark.magneticJ) || !std::isfinite(candidate.totalPerS))
        return Invalid("two-frame jump overflow");
    }
  }
  *result=candidate;
  return Status::Ok();
}

Status AdvanceSlabBatch(const LegacyRates::Background& plasma,int orientation,
                        double spacing,long double durationS,bool frozen,SlabBatch* state,
                        SlabDebitFailure* debitFailure, std::array<long double,2>* predictableMagneticJ) {
  if (debitFailure) *debitFailure=SlabDebitFailure{};
  if (!state || !Nonnegative(durationS) || !(spacing>=1e-4 && spacing<=1))
    return Invalid("invalid slab batch interval or mesh");
  std::array<Frame,2> frames;
  for (int k=0;k<2;++k) {
    auto status=PrepareFrame(plasma,k==0?1:-1,orientation,&frames[k]);
    if (!status.ok()) return status;
    const auto& wave=state->waves[k];
    if (wave.volumeM3!=state->waves[0].volumeM3) return Invalid("inconsistent slab volume");
    status=ValidateSlabWaves(wave);
    if (!status.ok()) return status;
  }
  // Keep the accepted spectrum immutable for the entire host interval.
  // Copy the particle clocks and random streams too: an infeasible owner
  // reduction must be retryable from exactly the original generation.
  SlabBatch staged=*state;
  staged.events=0;
  staged.magneticChangeJ={};
  staged.particleChangeJ=staged.actualMagneticChangeJ=staged.externalHoldingJ=0;
  staged.allowanceJ=staged.residualJ=0;
  std::array<long double,2> predictable{};
  std::array<long double,2> lost{};
  const auto integrateWork=[&](const SlabGenerator& generator,long double residenceS) {
    if (!predictableMagneticJ || residenceS==0) return;
    // Between jumps both the particle and the frozen wave rates are
    // constant. Integrate the marked process compensator exactly on that
    // holding interval, A_sigma = int sum_m r_m deltaE_B,m dt. Form the
    // dimensionless expected number of each mark before multiplying by its
    // signed joules. Compensated addition retains small contributions when
    // left/right work or successive particles nearly cancel. In particular,
    // a no-jump final interval contributes and an already-due jump has zero
    // residence. A_sigma is never a particle payment or an input to rates.
    for (std::size_t m=0;m<generator.marks.size();++m) {
      const auto& mark=generator.marks[m];
      const std::size_t side=m/2;
      const long double expectedMarks=residenceS*mark.link.hostRatePerS;
      const long double term=expectedMarks*mark.magneticJ-lost[side];
      const long double next=predictable[side]+term;
      lost[side]=(next-predictable[side])-term;
      predictable[side]=next;
    }
  };
  for (auto& item:staged.particles) {
    if ((item.branch!=1 && item.branch!=-1) || !Positive(item.weight) ||
        !Positive(item.momentum) || !(std::abs(item.pitch)<=1) ||
        !Nonnegative(item.opticalDepth) || (item.due && item.opticalDepth!=0))
      return Invalid("invalid persisted two-frame particle");
    const auto& initialFrame=frames[item.branch==1?0:1];
    Orbit before;
    auto decoded=Decode(initialFrame,Encode(initialFrame,item.momentum,item.pitch),&before);
    if (!decoded.ok()) return decoded;
    long double remaining=durationS;
    while (remaining>0) {
      SlabGenerator generator;
      const auto status=BuildSlabGenerator(frames[item.branch==1?0:1],item.momentum,
          item.pitch,item.weight,spacing,state->waves,&generator);
      if (!status.ok()) return status;
      if (generator.totalPerS==0) break; // a paused optical clock consumes no RNG
      if (!item.due && item.opticalDepth==0)
        item.opticalDepth=-std::log(static_cast<long double>(item.random.UniformOpen01()));
      const long double exposure=generator.totalPerS*remaining;
      if (item.opticalDepth>=exposure && exposure>0) {
        integrateWork(generator,remaining);
        item.opticalDepth-=exposure;
        item.due=item.opticalDepth==0;
        break; // [t_n,t_n+dt): exact endpoint belongs to the next batch
      }
      if (exposure==0 && !item.due)
        return Status::Error(StatusCode::StepUnderflow,"unrepresentable slab hazard exposure");
      const long double wait=item.opticalDepth/generator.totalPerS;
      if (!item.due && (!(remaining-wait<remaining) || wait>=remaining))
        return Status::Error(StatusCode::StepUnderflow,"unresolved slab event time");

      integrateWork(generator,wait);
      // One uniform variate selects among ALL marked outgoing links. A
      // branch chosen independently of its rate biases asymmetric spectra.
      const long double target=item.random.UniformOpen01()*generator.totalPerS;
      long double cumulative=0;
      const SlabMark* selected=nullptr;
      for (const auto& mark:generator.marks) {
        cumulative+=mark.link.hostRatePerS;
        if (target<cumulative) { selected=&mark; break; }
      }
      if (!selected || selected->link.magneticBin<0)
        return Status::Error(StatusCode::UnresolvedCoefficient,"unresolved slab branch mark");
      item.branch=selected->branch;
      item.momentum=selected->momentum;
      item.pitch=selected->link.destinationPitch;
      item.opticalDepth=0;
      item.due=false;
      staged.magneticChangeJ[item.branch==1?0:1][selected->link.magneticBin]+=selected->magneticJ;
      if (staged.events==std::numeric_limits<std::uint64_t>::max())
        return Invalid("slab event counter overflow");
      ++staged.events;
      remaining-=wait;
    }
    // Decode the physical before/after PIC velocities independently of
    // the accumulated marks. An intermediate change of firing branch
    // changes p' but must leave the same plasma-frame energy account.
    const auto& finalFrame=frames[item.branch==1?0:1];
    Orbit after;
    decoded=Decode(finalFrame,Encode(finalFrame,item.momentum,item.pitch),&after);
    if (!decoded.ok()) return decoded;
    staged.particleChangeJ+=item.weight*(after.kinetic-before.kinetic);
    staged.allowanceJ+=ReadbackAllowance(item.weight,before,after,0);
  }
  // E_B is magnetic joules; each mark above pays -w delta K / 2.
  // Frozen controls expose the identical signed request as external work
  // without changing the scattering reservoir. Live batches publish only
  // representable, nonnegative results, after EVERY bin passes.
  for (int k=0;k<2;++k) for (std::size_t j=0;j<LegacyRates::SpectralBins;++j) {
    const auto change=staged.magneticChangeJ[k][j];
    if (!std::isfinite(change)) return Invalid("nonfinite slab exchange");
    if (frozen) {
      // Holding the field fixed supplies the energy that *would* have
      // been removed from it. Obtain this from the marks, independently
      // of the decoded particle work (assigning the latter is tautological).
      staged.externalHoldingJ-=2*change;
      continue;
    }
    if (change==0) continue;
    const double old=state->waves[k].magneticJ[j];
    const long double next=old+change;
    const bool representableRange=next>=0 && next<=std::numeric_limits<double>::max();
    const double encoded=representableRange ? static_cast<double>(next) : 0;
    if (!representableRange || encoded==old || (encoded==0 && next!=0)) {
      // Distinguish a physical overdraw from a positive change too small
      // to publish in binary64. Retain the signed request from this host
      // interval even though the private candidate will be discarded.
      if (debitFailure) {
        debitFailure->branch=k==0 ? 1 : -1;
        debitFailure->bin=static_cast<int>(j);
        debitFailure->beforeJ=old;
        debitFailure->requestedChangeJ=change;
      }
      if (next<0) return Status::Error(StatusCode::OutOfDomain,"infeasible slab batch");
      return Status::Error(StatusCode::UnresolvedCoefficient,"unrepresentable slab debit");
    }
    staged.waves[k].magneticJ[j]=encoded;
    staged.actualMagneticChangeJ+=static_cast<long double>(encoded)-old;
    staged.allowanceJ+=128*std::numeric_limits<double>::epsilon()*(static_cast<long double>(old)+encoded);
  }
  staged.residualJ=staged.particleChangeJ+2*staged.actualMagneticChangeJ-staged.externalHoldingJ;
  if (!Nonnegative(staged.allowanceJ) || !std::isfinite(staged.residualJ) ||
      std::abs(staged.residualJ)>staged.allowanceJ)
    return Status::Error(StatusCode::UnresolvedCoefficient,"unresolved decoded slab work balance");
  if (predictableMagneticJ) {
    for (auto& joules:predictable)
      if (!std::isfinite(joules)) joules=std::numeric_limits<long double>::quiet_NaN();
    *predictableMagneticJ=predictable;
  }
  *state=std::move(staged);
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
    // Keep the exact operand paid to the bin alongside the two input rates.
    // A sequence of opposite marks can otherwise hide a wrong first payment.
    const long double paymentJ=-slope * (mesh.pitch[next]-mesh.pitch[i])/2;
    result.magneticChangeJ[mesh.linkBin[link]] += paymentJ;
    if(events)events->push_back({durationS-remaining,i,next,mesh.linkBin[link],
                                 rate.leftPerS,rate.rightPerS,paymentJ});
    result.state = next;
    ++result.events;
  }
  result.remainingOpticalDepth=opticalDepth;
  return result;
}

} } }
