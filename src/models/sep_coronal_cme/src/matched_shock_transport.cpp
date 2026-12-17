#include "sep_coronal_cme/matched_shock_transport.h"

#include "sep_coronal_cme/constants.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SEP { namespace CoronalCME {
namespace {

using Core::StatusCode;
using Update = Core::Result<PlanarShockUpdate>;

bool Positive(double value) { return std::isfinite(value) && value > 0; }
bool Nonnegative(double value) { return std::isfinite(value) && value >= 0; }

// Flux to positive x is rightward*n_left - leftward*n_right.
// Both coefficients are positive. Integrating the stationary advection and
// diffusion equation for constant u gives this formula even for varying
// kappa provided opticalDepth integrates u/kappa. Use expm1 near zero and
// only decaying exponentials in the advection-dominated regime.
struct FaceFlux {
  long double rightward = 0;
  long double leftward = 0;
};

FaceFlux FitFlux(long double u, long double opticalDepth) {
  const auto forward = u / -std::expm1(-opticalDepth);
  return {forward, forward * std::exp(-opticalDepth)};
}

// Signed ALE advection and diffusion at a tube face. Approximate A by its
// face value in the resistance across the two half cells. This gives the
// consistent finite-volume flux A*(a*g-kappa*g_x). For zero relative flow
// the fitted expression tends to A / integral(dx/kappa) from either side.
FaceFlux TubeFaceFlux(long double velocity, long double area, long double resistance) {
  if (velocity == 0) return {area/resistance, area/resistance};
  const auto magnitude = std::abs(velocity);
  auto flux = FitFlux(magnitude,magnitude*resistance);
  if (velocity < 0) std::swap(flux.leftward,flux.rightward);
  return {area*flux.rightward,area*flux.leftward};
}

struct Momentum {
  long double speed;
  long double energy;
};

Momentum Relativistic(long double p) {
  const long double c = Constants::kSpeedOfLightMPerS;
  const long double rest = Constants::kProtonMassKg * c * c;
  const auto total = std::hypot(p*c, rest);
  // Rationalize E-rest to retain energy at nonrelativistic momenta.
  return {p*c*c/total, (p*c)*(p*c)/(total + rest)};
}

// Each half-cell contributes a diffusion resistance integral in s/m. Use
// Gaussian quadrature for the log interpolation and split at both of its
// endpoints so a partly covered transition is never sampled as a jump.
long double Resistance(long double left, long double right, long double bohm,
                       long double exterior, const PlanarShockStep& step) {
  if (left >= 0) return (right-left)/bohm;
  const long double end = -step.precursorM;
  const long double start = end - step.transitionM;
  long double result = std::max(0.L, std::min(right, start)-left)/exterior
                     + std::max(0.L, right-std::max(left, end))/bohm;
  const auto a = std::max(left, start);
  const auto b = std::min(right, end);
  if (a >= b) return result;
  constexpr long double nodes[] = {-0.8611363115940525752L, -0.3399810435848562648L,
                                   0.3399810435848562648L, 0.8611363115940525752L};
  constexpr long double weights[] = {0.3478548451374538574L, 0.6521451548625461426L,
                                     0.6521451548625461426L, 0.3478548451374538574L};
  const auto mid = (a+b)/2;
  const auto half = (b-a)/2;
  for (std::size_t k=0; k<4; ++k) {
    const auto w = (end - (mid+half*nodes[k]))/step.transitionM;
    const auto smooth = w*w*(3-2*w);
    const auto logKappa = (1-smooth)*std::log(bohm) + smooth*std::log(exterior);
    result += half*weights[k]*std::exp(-logKappa);
  }
  return result;
}

struct Row {
  long double lower = 0;
  long double pivot = 0;
  long double upper = 0;
  long double rhs = 0;
};

bool Eliminate(Row& dest, const Row& source, bool fromLeft) {
  if (!(source.pivot > 0) || !std::isfinite(source.pivot)) return false;
  const auto factor = (fromLeft ? dest.lower : dest.upper)/source.pivot;
  dest.pivot -= factor*(fromLeft ? source.upper : source.lower);
  dest.rhs -= factor*source.rhs;
  return dest.pivot > 0 && std::isfinite(dest.pivot) && std::isfinite(dest.rhs);
}

bool Solve(std::vector<Row>& rows, std::size_t split, std::vector<double>& state,
           std::size_t base) {
  const auto n = rows.size();
  const auto lastLeft = split == 0 ? n-1 : split-1;
  for (std::size_t i=1; i<=lastLeft; ++i) {
    if (!Eliminate(rows[i], rows[i-1], true)) return false;
  }
  for (std::size_t i=n-1; split != 0 && i>split; --i) {
    if (!Eliminate(rows[i-1], rows[i], false)) return false;
  }
  if (split != 0 && !Eliminate(rows[lastLeft], rows[split], false)) return false;
  auto store = [&](std::size_t i, long double rhs) {
    const auto x = rhs/rows[i].pivot;
    state[base+i] = static_cast<double>(x);
    return Nonnegative(state[base+i]);
  };
  if (!store(lastLeft, rows[lastLeft].rhs)) return false;
  for (std::size_t i=lastLeft; i>0; --i) {
    if (!store(i-1, rows[i-1].rhs-rows[i-1].upper*state[base+i])) return false;
  }
  // Recover the right subdomain beginning at the shared face. The common
  // Schur solve uses both subdomains' state in this step and supplies the
  // same net current to each, including a current back toward the shock.
  for (std::size_t i=lastLeft+1; i<n; ++i) {
    if (!store(i, rows[i].rhs-rows[i].lower*state[base+i-1])) return false;
  }
  return true;
}

bool Increasing(const std::vector<double>& values) {
  return std::all_of(values.begin(), values.end(), [](double v){return std::isfinite(v);})
      && std::adjacent_find(values.begin(), values.end(),
                             [](double a, double b){return a >= b;}) == values.end();
}

bool ValidMetric(const ShockTubeMetric& m, std::size_t cells, bool smoothOnly) {
  const auto finite = [](double v){return std::isfinite(v);};
  return m.beginVolumeM3.size() == cells && m.endVolumeM3.size() == cells &&
      m.faceAreaM2.size() == cells+1 && m.faceRelativeVelocityMPerS.size() == cells+1 &&
      m.smoothDivergencePerS.size() == cells && (smoothOnly || Positive(m.shockNormalAreaM2)) &&
      std::all_of(m.beginVolumeM3.begin(),m.beginVolumeM3.end(),Positive) &&
      std::all_of(m.endVolumeM3.begin(),m.endVolumeM3.end(),Positive) &&
      std::all_of(m.faceAreaM2.begin(),m.faceAreaM2.end(),Positive) &&
      std::all_of(m.faceRelativeVelocityMPerS.begin(),m.faceRelativeVelocityMPerS.end(),finite) &&
      (smoothOnly || m.faceRelativeVelocityMPerS.back() >= 0 || m.emptyDownstreamInflow) &&
      std::all_of(m.smoothDivergencePerS.begin(),m.smoothDivergencePerS.end(),finite);
}

// In each cell shift log(p) by -div(U)*dt/3 on the smooth-flow operator.
// A piecewise constant representation of bin-integrated density gives
// conservative, positive deposits proportional to the overlap fractions.
// Open momentum boundaries store the missing number and its edge energy
// explicitly. Shock compression has already been applied separately.
bool ApplySmoothWork(const PlanarShockGrid& grid, const ShockTubeMetric& metric,
                     long double dt, const std::vector<long double>& energy,
                     PlanarShockUpdate& candidate) {
  const auto nx = metric.endVolumeM3.size();
  const auto np = grid.momentumFacesSI.size()-1;
  std::vector<long double> edges(np+1), accumulated(np);
  for (std::size_t j=0; j<=np; ++j) edges[j] = std::log(static_cast<long double>(grid.momentumFacesSI[j]));
  const auto lowEnergy = Relativistic(grid.momentumFacesSI.front()).energy;
  auto& balance = candidate.balance;
  for (std::size_t i=0; i<nx; ++i) {
    const long double shift = -dt*metric.smoothDivergencePerS[i]/3;
    if (shift == 0) continue;
    if (!std::isfinite(shift)) return false;
    std::fill(accumulated.begin(),accumulated.end(),0.L);
    const auto volume = metric.endVolumeM3[i];
    for (std::size_t source=0; source<np; ++source) {
      const auto n = candidate.numberPerM[source*nx+i];
      if (n == 0) continue;
      const auto low = edges[source]+shift;
      const auto high = edges[source+1]+shift;
      const auto width = edges[source+1]-edges[source];
      const auto densityPerLogP = n/width;
      const auto toLow = std::min(width,std::max(0.L,edges.front()-low))*densityPerLogP;
      const auto toHigh = std::min(width,std::max(0.L,high-edges.back()))*densityPerLogP;
      balance.smoothLowerExit += static_cast<double>(volume*toLow);
      balance.smoothUpperExit += static_cast<double>(volume*toHigh);
      const auto exitEnergy = volume*(toLow*lowEnergy+toHigh*energy.back());
      balance.smoothExitEnergyJ += static_cast<double>(exitEnergy);
      long double depositedEnergy = exitEnergy;
      auto dest = std::upper_bound(edges.begin()+1,edges.end(),low)-edges.begin()-1;
      for (; dest < static_cast<decltype(dest)>(np) && edges[dest]<high; ++dest) {
        const auto overlap = std::max(0.L,std::min(high,edges[dest+1])-std::max(low,edges[dest]));
        const auto deposit = densityPerLogP*overlap;
        accumulated[dest] += deposit;
        depositedEnergy += volume*deposit*energy[dest];
      }
      // Green's-function tests check convergence of this discrete energy
      // change against dT/dt = -(div U) p v/3 at fixed physical history.
      balance.smoothWorkJ += static_cast<double>(depositedEnergy-volume*n*energy[source]);
    }
    for (std::size_t j=0; j<np; ++j) {
      candidate.numberPerM[j*nx+i] = static_cast<double>(accumulated[j]);
      if (!Nonnegative(candidate.numberPerM[j*nx+i])) return false;
    }
  }
  return true;
}

}  // namespace

Core::Result<double> PlanarUpstreamCurrent(double u, double x, double left, double right) {
  using Result = Core::Result<double>;
  if (!Positive(u) || !Positive(x) || !Nonnegative(left) || !Nonnegative(right))
    return Result::Failure(StatusCode::InvalidConfiguration, "invalid plane current operands");
  // Isolate the advective part to avoid subtracting two large currents
  // when the neighbouring densities are equal and X is small.
  const auto fit = FitFlux(u, x);
  const auto result = static_cast<double>(fit.leftward*(right-left) -
                                          static_cast<long double>(u)*left);
  if (!std::isfinite(result))
    return Result::Failure(StatusCode::NumericalFailure, "plane current is unrepresentable");
  return Result::Success(result);
}

namespace {

Update Advance(const PlanarShockGrid& grid, const PlanarShockStep& step,
               const ShockTubeMetric* metric, const std::vector<double>& initial,
               std::vector<double>* shockUpwardNumber=nullptr, bool smoothOnly=false) {
  const auto& x = grid.positionFacesM;
  const auto& p = grid.momentumFacesSI;
  const bool tabulatedDiffusion = metric && !metric->diffusionResistanceSPerM.empty();
  if (x.size()<(smoothOnly?2:4) || p.size()<2 || !Increasing(x) || !Increasing(p) ||
      !Positive(p.front()) || !Positive(step.durationS) ||
      (smoothOnly && !tabulatedDiffusion))
    return Update::Failure(StatusCode::InvalidConfiguration, "invalid transport grid or step");
  if (!smoothOnly && (x.front() >= 0 || x.back() <= 0 ||
      std::binary_search(x.begin(), x.end(), 0.0) ||
      !Positive(step.u2MPerS) ||
      !Positive(step.u1MPerS) || step.u1MPerS < step.u2MPerS ||
      (step.u1MPerS == step.u2MPerS && step.seedProtonsPerS != 0) ||
      !Positive(step.precursorM) || !Positive(step.transitionM) ||
      (!tabulatedDiffusion &&
       (!Positive(step.bohmUpstreamPerJ) || !Positive(step.bohmDownstreamPerJ) ||
        !Positive(step.exteriorKappaAtPivotM2PerS) || !Positive(step.exteriorPivotMomentumSI))) ||
      !Nonnegative(step.seedProtonsPerS) ||
      !Nonnegative(step.upperSeedFraction) || step.upperSeedFraction > 1))
    return Update::Failure(StatusCode::InvalidConfiguration, "invalid planar shock grid or step");
  const auto nx = x.size()-1;
  const auto np = p.size()-1;
  const auto shock = smoothOnly ? 0 :
      static_cast<std::size_t>(std::upper_bound(x.begin(), x.end(),0.0)-x.begin()-1);
  const long double transitionEnd = -static_cast<long double>(step.precursorM)-step.transitionM;
  if ((!smoothOnly && (shock == 0 || shock+1 == nx || x.front() >= transitionEnd)) ||
      step.seedBin >= np || (step.upperSeedFraction > 0 && step.seedBin >= np-1) ||
      step.splitFace >= nx || step.markedShockMomentumFace >= np ||
      (step.splitFace != 0 && x[step.splitFace+1] > transitionEnd) ||
      np > std::numeric_limits<std::size_t>::max()/nx || initial.size() != nx*np ||
      !std::all_of(initial.begin(), initial.end(), Nonnegative) ||
      (metric != nullptr && !ValidMetric(*metric,nx,smoothOnly)))
    return Update::Failure(StatusCode::InvalidConfiguration, "unsupported shock domain or state shape");
  if (tabulatedDiffusion &&
      (metric->diffusionResistanceSPerM.size() != nx*np ||
       !std::all_of(metric->diffusionResistanceSPerM.begin(),
                    metric->diffusionResistanceSPerM.end(), Positive)))
    return Update::Failure(StatusCode::InvalidConfiguration,
                           "tube diffusion requires one positive resistance per face and momentum");
  if (metric && !metric->absorbingEndResistanceSPerM.empty() &&
      (metric->absorbingEndResistanceSPerM.size()!=np ||
       !std::all_of(metric->absorbingEndResistanceSPerM.begin(),
                    metric->absorbingEndResistanceSPerM.end(),Positive)))
    return Update::Failure(StatusCode::InvalidConfiguration,
                           "absorbing tube end requires a positive resistance per momentum");
  const auto failed = [] {
    return Update::Failure(StatusCode::NumericalFailure, "unrepresentable shock transport step");
  };

  const long double dt = step.durationS;
  const long double compression = smoothOnly ? 0 : (step.u1MPerS-step.u2MPerS)/3.L*
      (metric ? metric->shockNormalAreaM2 : 1.L);
  const auto pivotV = tabulatedDiffusion ? 0.L : Relativistic(step.exteriorPivotMomentumSI).speed;
  std::vector<long double> centers(nx), beginVolume(nx), endVolume(nx), momentum(np), energy(np+1);
  for (std::size_t i=0; i<nx; ++i) {
    centers[i] = (static_cast<long double>(x[i])+x[i+1])/2;
    const auto width = static_cast<long double>(x[i+1])-x[i];
    beginVolume[i] = metric ? metric->beginVolumeM3[i] : width;
    endVolume[i] = metric ? metric->endVolumeM3[i] : width;
  }
  // The shock-cell flux unknown approximates the continuous trace at x=0.
  // Its cell-integrated storage is retained, including the two half-cells.
  if (!smoothOnly) centers[shock] = 0;
  for (std::size_t j=0; j<np; ++j) {
    momentum[j] = std::sqrt(static_cast<long double>(p[j])*p[j+1]);
    energy[j] = Relativistic(momentum[j]).energy;
  }
  energy[np] = Relativistic(p.back()).energy;

  PlanarShockUpdate update;
  update.numberPerM.resize(initial.size());
  if (step.splitFace != 0) update.interfaceByMomentum.resize(np);
  auto& b = update.balance;
  b.seeds = step.seedProtonsPerS*step.durationS;
  const long double fraction = step.upperSeedFraction;
  b.seedEnergyJ = static_cast<double>(b.seeds*((1-fraction)*energy[step.seedBin]
                       + fraction*energy[step.seedBin+1]));
  if (shockUpwardNumber) shockUpwardNumber->resize(np);
  std::vector<Row> rows(nx);
  std::vector<FaceFlux> flux(nx+1);
  long double fromLowerBin = 0;
  long double initialNumber = 0, finalNumber = 0, initialEnergy = 0, finalEnergy = 0;
  for (std::size_t j=0; j<np; ++j) {
    const auto logWidth = std::log1p((static_cast<long double>(p[j+1])-p[j])/p[j]);
    const auto v = Relativistic(momentum[j]).speed;
    const auto bohmUp = step.bohmUpstreamPerJ*momentum[j]*v;
    const auto bohmDown = step.bohmDownstreamPerJ*momentum[j]*v;
    const auto exterior = tabulatedDiffusion ? 0.L
        : step.exteriorKappaAtPivotM2PerS*(v/pivotV)*
            std::cbrt(momentum[j]/step.exteriorPivotMomentumSI);
    if (!tabulatedDiffusion &&
        (!(bohmUp > 0 && bohmDown > 0 && exterior > 0) ||
         !std::isfinite(bohmUp) || !std::isfinite(bohmDown) || !std::isfinite(exterior)))
      return failed();
    // The remote upstream Dirichlet absorber uses f=0. Move it farther
    // out to assess returns suppressed by this condition. Far downstream
    // the gradient vanishes and advection carries the terminal weight.
    const auto faceFlux = [&](std::size_t i, long double nominal, long double resistance) {
      if (metric)
        return TubeFaceFlux(metric->faceRelativeVelocityMPerS[i],metric->faceAreaM2[i],resistance);
      return FitFlux(nominal,nominal*resistance);
    };
    const auto base = j*nx;
    // Use the same face integral for each of its two neighbors. With a
    // spatial profile the caller supplies that integral over both half
    // cells. The old frozen-coefficient path remains available unchanged.
    const auto resistance = [&](std::size_t i, long double from, long double to,
                                long double bohm) {
      return tabulatedDiffusion
          ? static_cast<long double>(metric->diffusionResistanceSPerM[base+i])
          : Resistance(from,to,bohm,exterior,step);
    };
    flux[0] = faceFlux(0,step.u1MPerS,resistance(0,x.front(),centers[0],bohmUp));
    flux[nx] = {metric ? static_cast<long double>(metric->faceAreaM2.back())*
                        std::max(0.,metric->faceRelativeVelocityMPerS.back()) : step.u2MPerS,0};
    if (metric && !metric->absorbingEndResistanceSPerM.empty()) {
      // The exterior density is prescribed zero, so only the fitted
      // outward coefficient enters the last row and the terminal ledger.
      flux[nx] = faceFlux(nx, step.u2MPerS, metric->absorbingEndResistanceSPerM[j]);
    }
    for (std::size_t i=1; i<nx; ++i) {
      const auto upstream = i <= shock;
      const auto u = upstream ? step.u1MPerS : step.u2MPerS;
      flux[i] = faceFlux(i,u,resistance(i,centers[i-1],centers[i],
                                      upstream ? bohmUp : bohmDown));
    }
    for (std::size_t i=0; i<nx; ++i) {
      rows[i] = {-flux[i].rightward, endVolume[i]/dt+flux[i+1].rightward+flux[i].leftward,
                 -flux[i+1].leftward, beginVolume[i]/dt*initial[base+i]};
    }
    // For number density per dln(p), integrate -(du/dx)*g/3 across the
    // jump and use its normal area and an upwind logarithmic momentum face.
    // Gains into j come from j-1 at the same accepted time level.
    const auto momentumRate = compression/logWidth;
    if (!smoothOnly) {
      rows[shock].pivot += momentumRate;
      rows[shock].rhs += fromLowerBin;
      if (j == step.seedBin) rows[shock].rhs += (1-fraction)*step.seedProtonsPerS;
      if (j == step.seedBin+1) rows[shock].rhs += fraction*step.seedProtonsPerS;
    }
    if (!Solve(rows, step.splitFace, update.numberPerM, base)) return failed();
    fromLowerBin = momentumRate*update.numberPerM[base+shock];
    if (shockUpwardNumber)
      (*shockUpwardNumber)[j] = static_cast<double>(dt*fromLowerBin);
    const auto work = dt*fromLowerBin*(energy[j+1]-energy[j]);
    if (step.markedShockMomentumFace == j+1) {
      // The observer branch is unchanged. On this diagnostic copy, a
      // captured proton leaves at the destination representative energy.
      // Keep its shock work and number in the ledger before stopping it.
      b.markedShockExit = static_cast<double>(dt*fromLowerBin);
      b.markedShockExitEnergyJ = static_cast<double>(dt*fromLowerBin*energy[j+1]);
      fromLowerBin = 0;
    }
    const auto up = dt*flux[0].leftward*update.numberPerM[base];
    const auto down = dt*flux[nx].rightward*update.numberPerM[base+nx-1];
    b.upstreamExit += static_cast<double>(up);
    b.downstreamExit += static_cast<double>(down);
    b.upstreamEnergyJ += static_cast<double>(up*energy[j]);
    b.downstreamEnergyJ += static_cast<double>(down*energy[j]);
    b.shockWorkJ += static_cast<double>(work);
    if (step.splitFace != 0) {
      const auto i = step.splitFace;
      const auto towardUp = dt*flux[i].leftward*update.numberPerM[base+i];
      const auto towardDown = dt*flux[i].rightward*update.numberPerM[base+i-1];
      auto& exchange = update.interfaceByMomentum[j];
      exchange = {static_cast<double>(towardUp), static_cast<double>(towardDown)};
      if (!Nonnegative(exchange.towardUpstream) || !Nonnegative(exchange.towardDownstream))
        return failed();
      const auto net = towardUp-towardDown;
      b.splitUpstreamNet += static_cast<double>(net);
      b.splitUpstreamNetJ += static_cast<double>(net*energy[j]);
    }
  }
  b.momentumExit = static_cast<double>(dt*fromLowerBin);
  b.momentumExitEnergyJ = static_cast<double>(dt*fromLowerBin*energy.back());
  if (metric && !ApplySmoothWork(grid,*metric,dt,energy,update)) return failed();
  for (std::size_t j=0; j<np; ++j) {
    for (std::size_t i=0; i<nx; ++i) {
      const auto oldWeight = beginVolume[i]*initial[j*nx+i];
      const auto newWeight = endVolume[i]*update.numberPerM[j*nx+i];
      initialNumber += oldWeight;
      finalNumber += newWeight;
      initialEnergy += oldWeight*energy[j];
      finalEnergy += newWeight*energy[j];
    }
  }
  for (auto v : {b.seeds,b.upstreamExit,b.downstreamExit,b.momentumExit,b.seedEnergyJ,
                 b.upstreamEnergyJ,b.downstreamEnergyJ,b.momentumExitEnergyJ,b.shockWorkJ,
                 b.splitUpstreamNet,b.splitUpstreamNetJ,b.smoothWorkJ,
                 b.smoothLowerExit,b.smoothUpperExit,b.smoothExitEnergyJ,
                 b.markedShockExit,b.markedShockExitEnergyJ}) {
    if (!std::isfinite(v)) return failed();
  }
  // Local solvability and nonnegative concentrations do not guarantee a
  // well-conditioned elimination. Recount the represented inventories
  // and terminal losses before publishing. The tolerance is the refined
  // deterministic ledger allocation in the Bastille proposal.
  const auto discrepancy = [](long double in, long double out) {
    const auto denominator = std::max(std::abs(in),std::abs(out));
    return denominator == 0 ? 0. : static_cast<double>(std::abs(in-out)/denominator);
  };
  b.numberBalanceRelative = discrepancy(initialNumber+b.seeds,
      finalNumber+b.upstreamExit+b.downstreamExit+b.momentumExit+b.smoothLowerExit+b.smoothUpperExit+
      b.markedShockExit);
  b.energyBalanceRelative = discrepancy(initialEnergy+b.seedEnergyJ+b.shockWorkJ+std::max(0.,b.smoothWorkJ),
      finalEnergy+b.upstreamEnergyJ+b.downstreamEnergyJ+b.momentumExitEnergyJ+
      b.smoothExitEnergyJ+b.markedShockExitEnergyJ+std::max(0.,-b.smoothWorkJ));
  if (!Nonnegative(b.numberBalanceRelative) || b.numberBalanceRelative > 1e-8 ||
      !Nonnegative(b.energyBalanceRelative) || b.energyBalanceRelative > 1e-8)
    return Update::Failure(StatusCode::NumericalFailure, "shock transport candidate did not conserve");
  return Update::Success(std::move(update));
}

}  // namespace

Update AdvancePlanarShock(const PlanarShockGrid& grid, const PlanarShockStep& step,
                          const std::vector<double>& initial) {
  return Advance(grid,step,nullptr,initial);
}

Core::Result<TubeShockUpdate> AdvanceTubeShock(
    const PlanarShockGrid& grid, const PlanarShockStep& step,
    const ShockTubeMetric& metric, const std::vector<double>& initial) {
  std::vector<double> upward;
  auto wrapped = Advance(grid,step,&metric,initial,&upward);
  using Result = Core::Result<TubeShockUpdate>;
  if (!wrapped.ok()) return Result::Failure(wrapped.status.code,wrapped.status.message);
  // The internal unknown is shared with the planar operator. With explicit
  // geometry its storage is volume, so the unknown has density units.
  return Result::Success({std::move(wrapped.value.numberPerM),wrapped.value.balance,
                          std::move(wrapped.value.interfaceByMomentum),std::move(upward)});
}

Core::Result<TubeShockUpdate> AdvanceSmoothTube(
    const PlanarShockGrid& grid, double durationS,
    const ShockTubeMetric& metric, const std::vector<double>& initial) {
  using Result = Core::Result<TubeShockUpdate>;
  PlanarShockStep step;
  step.durationS = durationS;
  // Share the conservative volume and momentum operators. This mode has
  // regular arclength centres and no compression jump, seeds or shock work.
  auto candidate = Advance(grid,step,&metric,initial,nullptr,true);
  if (!candidate.ok()) return Result::Failure(candidate.status.code,candidate.status.message);
  return Result::Success({std::move(candidate.value.numberPerM),candidate.value.balance,{},{}});
}

Core::Result<std::vector<double>> RemapShockTubeVolumes(
    const std::vector<double>& oldEdges,const std::vector<double>& newEdges,
    const std::vector<double>& state) {
  using Result = Core::Result<std::vector<double>>;
  if (oldEdges.size()<2 || newEdges.size()<2 ||
      !Increasing(oldEdges) || !Increasing(newEdges) ||
      oldEdges.front()!=0 || newEdges.front()!=0 || oldEdges.back()!=newEdges.back() ||
      state.empty() || !std::all_of(state.begin(),state.end(),Nonnegative))
    return Result::Failure(StatusCode::InvalidConfiguration,
                           "tube rezone requires positive cells and an identical physical volume");
  const std::size_t oldCells = oldEdges.size()-1, newCells = newEdges.size()-1;
  const std::size_t momenta = state.size()/oldCells;
  if (state.size()%oldCells || momenta > std::numeric_limits<std::size_t>::max()/newCells)
    return Result::Failure(StatusCode::InvalidConfiguration, "invalid tube rezone state shape");
  std::vector<double> remapped(momenta*newCells);
  for (std::size_t j=0; j<momenta; ++j) {
    // Integrate positive overlap volumes from one common partition. A
    // weight crossing an index boundary retains its momentum. Per-bin
    // number conservation therefore also preserves the kinetic ledger.
    std::size_t old = 0;
    long double before = 0, after = 0;
    for (std::size_t i=0; i<oldCells; ++i)
      before += state[j*oldCells+i]*(static_cast<long double>(oldEdges[i+1])-oldEdges[i]);
    for (std::size_t i=0; i<newCells; ++i) {
      const long double width = static_cast<long double>(newEdges[i+1])-newEdges[i];
      long double position = newEdges[i], weight = 0;
      while (position < newEdges[i+1]) {
        const long double right = std::min(oldEdges[old+1],newEdges[i+1]);
        weight += (right-position)*state[j*oldCells+old];
        position = right;
        if (right == oldEdges[old+1]) ++old;
      }
      auto& density = remapped[j*newCells+i];
      density = static_cast<double>(weight/width);
      if (!Nonnegative(density))
        return Result::Failure(StatusCode::NumericalFailure,"unrepresentable rezoned density");
      after += density*width;
    }
    if (!std::isfinite(before) || !std::isfinite(after) ||
        std::abs(before-after) > 1e-12L*before)
      return Result::Failure(StatusCode::NumericalFailure,"tube rezone lost represented proton number");
  }
  return Result::Success(std::move(remapped));
}

} }  // namespace SEP::CoronalCME
