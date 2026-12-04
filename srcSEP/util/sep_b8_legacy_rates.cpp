#include "sep_b8_legacy_rates.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP {
namespace Turbulence {
namespace LegacyRates {
namespace {

using Transport::Status;
using Transport::StatusCode;

constexpr long double Pi = 3.141592653589793238462643383279502884L;
constexpr long double ShellSpeedMPerS = 2.0e6L;
constexpr long double ShellWidthMPerS = ShellSpeedMPerS / 10.0L;
constexpr double PhysicalKMinPerM = 2.0e-8;
constexpr double PhysicalKMaxPerM = 8.0e-7;
constexpr long double BendoverM = 1.0e7L;

struct BranchFrame {
  long double alfvenSpeedMPerS = 0.0L;
  long double waveClock = 0.0L;
  long double cyclotronPerS = 0.0L;
};

Status GetBranchFrame(const Background& background, BranchFrame* frame) {
  const double constants[] = {background.magneticFieldT,
                              background.massDensityKgPerM3,
                              background.protonMassKg, background.protonChargeC,
                              background.permeability, background.lightSpeedMPerS};
  for (double value : constants) {
    if (!(std::isfinite(value) && value > 0.0))
      return Status::Error(StatusCode::InvalidArgument,
                           "B8 requires finite positive SI proton background constants");
  }

  // v_A=B/sqrt(mu0*rho), Omega_p=q_p B/m_p. The nondispersive wave clock
  // dt'/dt=1/gamma_A also gives k'/k. Particle clocks are orbit dependent.
  frame->alfvenSpeedMPerS = background.magneticFieldT /
      std::sqrt(static_cast<long double>(background.permeability) *
                background.massDensityKgPerM3);
  const long double beta = frame->alfvenSpeedMPerS / background.lightSpeedMPerS;
  // The B6 deck is a nonrelativistic, nondispersive plasma. Its host
  // adapter admits the reviewed inputs. Evaluate the actual clock here
  // without a beta expansion and reject invalid boost/shell combinations.
  if (!(beta > 0.0L && beta < 1.0L &&
        background.lightSpeedMPerS > ShellSpeedMPerS + ShellWidthMPerS))
    return Status::Error(StatusCode::UnsupportedConfiguration,
                         "B8 requires a subluminal Alfvén speed and speed shell");
  frame->waveClock = std::sqrt((1.0L - beta) * (1.0L + beta));
  frame->cyclotronPerS = static_cast<long double>(background.protonChargeC) *
      background.magneticFieldT / background.protonMassKg;
  if (!(std::isfinite(frame->cyclotronPerS) && frame->cyclotronPerS > 0.0L))
    return Status::Error(StatusCode::InvalidCoefficient,
                         "B8 proton cyclotron frequency is not representable");
  return Status::Ok();
}

struct GaussNode {
  long double x;
  long double weight;
};

// Tabulate the positive abscissas of a symmetric Legendre rule. The
// production integral uses smooth intervals split at every resonance onset.
// The independent scoring calculation uses a separately generated rule and
// the complementary pitch-space change of variable.
constexpr GaussNode Rule16[] = {
    {0.095012509837637440185319335424958L, 0.189450610455068496285396723208283L},
    {0.281603550779258913230460501460496L, 0.182603415044923588866763667969219L},
    {0.458016777657227386342419442983578L, 0.169156519395002538189312079030359L},
    {0.617876244402643748446671764048791L, 0.149595988816576732081501730547479L},
    {0.755404408355003033895101194847442L, 0.124628971255533872052476282192016L},
    {0.865631202387831743880467897712393L, 0.095158511682492784809925107602246L},
    {0.944575023073232576077988415534608L, 0.062253523938647892862843836994378L},
    {0.989400934991649932596154173450333L, 0.027152459411754094851780572456018L}
};

template<typename Function>
long double Integrate(long double low, long double high, const Function& f) {
  if (high <= low) return 0.0L;
  const long double middle = (high + low) / 2.0L;
  const long double half = (high - low) / 2.0L;
  long double sum = 0.0L;
  for (const auto& node : Rule16)
    sum += node.weight * (f(middle - half * node.x) + f(middle + half * node.x));
  return half * sum;
}

long double SlabShape(long double hostKPerM) {
  const long double x = BendoverM * hostKPerM;
  return std::pow(1.0L + x * x, -5.0L / 6.0L);
}

// Invert a(v')=k where a=gamma_A*Omega_p/(gamma(v')*v'). This
// partitions velocity panels where the resonant harmonic enters the bin.
long double SpeedAtResonanceThreshold(long double gyroHostPerS,
                                     long double hostKPerM,
                                     long double lightSpeedMPerS) {
  const long double properSpeed = gyroHostPerS / hostKPerM;
  return properSpeed / std::hypot(1.0L, properSpeed / lightSpeedMPerS);
}

long double PitchKernel(long double speed, long double lowK, long double highK,
                        long double gyroHostPerS, long double lightSpeedMPerS) {
  const long double beta = speed / lightSpeedMPerS;
  const long double a = gyroHostPerS * std::sqrt((1.0L - beta) * (1.0L + beta)) / speed;
  return Integrate(std::max(lowK, a), highK, [a](long double k) {
    // |mu*|=a/k. The factorization keeps the nonnegative kernel
    // |mu*|(1-|mu*|^2) accurate when a and k nearly coincide.
    const long double absPitch = a / k;
    return SlabShape(k) * absPitch * ((k - a) / k) * (1.0L + absPitch);
  });
}

bool Binary64(long double value) {
  return std::isfinite(value) &&
      std::abs(value) <= std::numeric_limits<double>::max() &&
      (value == 0.0L || static_cast<double>(value) != 0.0);
}

}  // namespace

std::array<double, SpeedPanels + 1> SpeedPanelEdges() {
  std::array<double, SpeedPanels + 1> edges{};
  // All 65 edges, in m/s, are exact in binary64 for the reviewed shell.
  const long double width = 2.0L * ShellWidthMPerS / SpeedPanels;
  for (std::size_t l = 0; l <= SpeedPanels; ++l)
    edges[l] = static_cast<double>(ShellSpeedMPerS - ShellWidthMPerS + l * width);
  return edges;
}

std::array<double, SpectralBins + 1> SpectralEdgesPerM() {
  std::array<double, SpectralBins + 1> edges{};
  constexpr long double firstCenter = 1.0e-8L;
  constexpr long double lastCenter = 1.0e-2L;
  const long double logWidth = std::log(lastCenter / firstCenter) / (SpectralBins - 1);
  for (std::size_t j = 0; j <= SpectralBins; ++j) {
    // These are the full native centered bins. Physical support is the
    // independently declared slab interval inside the grid.
    edges[j] = static_cast<double>(firstCenter *
        std::exp((static_cast<long double>(j) - 0.5L) * logWidth));
  }
  return edges;
}

int FindSupportedBin(double hostKPerM) {
  if (!(hostKPerM >= PhysicalKMinPerM && hostKPerM <= PhysicalKMaxPerM)) return -1;
  // Each finite-time pitch jump locates k_res on both branch orbits.
  // The legacy grid k_(j-1/2) = k_0 exp[(j-1/2) Δln k] is fixed by the
  // compiled center range. Its 129 edges are identical for all particles,
  // even as the two magnetic energy spectra evolve. Initialize once using
  // the original binary64 edge construction; upper_bound still assigns
  // equality at an interior edge to the higher bin. Custom event spectra
  // have their own edges and are looked up through ResolvedShape::Bin.
  static const auto edges = SpectralEdgesPerM();
  return static_cast<int>(std::upper_bound(edges.begin(), edges.end(), hostKPerM) -
                          edges.begin()) - 1;
}

SlabBand SupportedSlabBand(int bin) {
  SlabBand band;
  if (bin < -1 || bin >= static_cast<int>(SpectralBins)) return band;
  band.lowPerM = PhysicalKMinPerM;
  band.highPerM = PhysicalKMaxPerM;
  if (bin >= 0) {
    const auto edges = SpectralEdgesPerM();
    band.lowPerM = std::max(band.lowPerM, edges[bin]);
    band.highPerM = std::min(band.highPerM, edges[bin + 1]);
    band.shapeIntegralPerM = Integrate(band.lowPerM, band.highPerM, SlabShape);
  } else {
    // The integrated slab uses the same physical measure as the union
    // of its resolved bands, integral S(k) dk [m^-1]. A single Gauss
    // panel across the bendover is inaccurate at the B9 clock scale.
    static const long double allBands = [] {
      const auto edges = SpectralEdgesPerM();
      long double total = 0;
      for (std::size_t j = 0; j < SpectralBins; ++j)
        total += Integrate(std::max(edges[j], PhysicalKMinPerM),
                           std::min(edges[j + 1], PhysicalKMaxPerM), SlabShape);
      return total;
    }();
    band.shapeIntegralPerM = allBands;
  }
  band.upperIncluded = band.highPerM == PhysicalKMaxPerM;
  return band;
}

long double PhysicalSlabShape(long double kPerM) {
  return kPerM >= PhysicalKMinPerM && kPerM <= PhysicalKMaxPerM ? SlabShape(kPerM) : 0.0L;
}

Transport::Status AddPathPiece(const Background& background, int branch,
                              const PathPiece& piece, PanelMoments* moments) {
  if (!moments || (branch != 1 && branch != -1) ||
      !(std::isfinite(piece.hostDurationS) && piece.hostDurationS > 0.0) ||
      !(std::isfinite(piece.representedCount) && piece.representedCount > 0.0) ||
      !(std::isfinite(piece.hostNormalMPerS) && piece.hostNormalMPerS >= 0.0) ||
      !std::isfinite(piece.hostParallelMPerS) ||
      !std::isfinite(piece.signedFieldDisplacementM))
    return Status::Error(StatusCode::InvalidArgument, "B8 received an invalid path piece");

  BranchFrame frame;
  const auto status = GetBranchFrame(background, &frame);
  if (!status.ok()) return status;
  const long double c = background.lightSpeedMPerS;
  const long double parallel = piece.hostParallelMPerS;
  const long double normal = piece.hostNormalMPerS;
  const long double U = branch * frame.alfvenSpeedMPerS;
  const long double pathSpeed = piece.signedFieldDisplacementM /
      static_cast<long double>(piece.hostDurationS);
  if (!(std::hypot(parallel, normal) < c && std::abs(pathSpeed) < c))
    return Status::Error(StatusCode::InvalidParticleState, "B8 path is not subluminal");

  // Lorentz velocity addition along the mean field. mu_sigma is measured
  // along the chosen wave, so its sign is independent of line orientation.
  const long double denominator = 1.0L - (U / c) * (parallel / c);
  const long double primedParallel = (parallel - U) / denominator;
  const long double primedNormal = normal * frame.waveClock / denominator;
  const long double speed = std::hypot(primedParallel, primedNormal);
  const auto edges = SpeedPanelEdges();
  if (!(speed >= edges.front() && speed <= edges.back()))
    return Status::Error(StatusCode::UnsupportedConfiguration,
                         "B8 path piece lies outside the frozen primed speed shell");
  const auto upper = std::upper_bound(edges.begin(), edges.end(), speed);
  const auto panel = upper == edges.end() ? SpeedPanels - 1 :
      static_cast<std::size_t>(upper - edges.begin() - 1);
  const long double pitch = branch * primedParallel / speed;

  // Each piece carries its accepted host duration and actual signed
  // displacement. dt'=gamma_A(dt-U dz_B/c²). This trajectory clock
  // cancels the Jacobian of the initial host-slice count measure once.
  // In particular, a finite-duration stationary piece is still counted.
  const long double primedDuration = (1.0L - (U / c) * (pathSpeed / c)) *
      piece.hostDurationS / frame.waveClock;
  const long double weightedDuration = piece.representedCount * primedDuration;
  const auto& previous = (*moments)[panel];
  const long double countSeconds = previous.countSeconds + weightedDuration;
  const long double pitchCountSeconds = previous.pitchCountSeconds + pitch * weightedDuration;
  if (!(weightedDuration > 0.0L && std::isfinite(countSeconds) &&
        std::isfinite(pitchCountSeconds)))
    return Status::Error(StatusCode::InvalidParticleState,
                         "B8 represented residence is not finite and positive");
  (*moments)[panel].countSeconds = countSeconds;
  (*moments)[panel].pitchCountSeconds = pitchCountSeconds;
  return Status::Ok();
}

RateResult Evaluate(const Background& background, double volumeM3,
                    double exposureS, const PanelMoments& moments,
                    PopulationDomain domain) {
  RateResult result;
  BranchFrame frame;
  result.status = GetBranchFrame(background, &frame);
  if (!result.status.ok()) return result;
  if (!(std::isfinite(volumeM3) && volumeM3 > 0.0 &&
        std::isfinite(exposureS) && exposureS > 0.0)) {
    result.status = Status::Error(StatusCode::InvalidArgument,
                                  "B8 requires positive finite volume and host exposure");
    return result;
  }

  const auto speedEdges = SpeedPanelEdges();
  std::array<long double, SpeedPanels> slope{};
  for (std::size_t l = 0; l < SpeedPanels; ++l) {
    const auto& panel = moments[l];
    if (!(std::isfinite(panel.countSeconds) && std::isfinite(panel.pitchCountSeconds) &&
          panel.countSeconds >= 0.0L &&
          std::abs(panel.pitchCountSeconds) <= panel.countSeconds / 3.0L)) {
      result.status = Status::Error(StatusCode::InvalidParticleState,
                                    "B8 moments do not define a nonnegative linear distribution");
      return result;
    }
    if (panel.countSeconds == 0.0L) continue;
    if (domain != PopulationDomain::ControlledLinearPitch) {
      result.status = Status::Error(StatusCode::UnsupportedConfiguration,
                                    "B8 requires independent linear-pitch population admission");
      return result;
    }
    const long double lo = speedEdges[l];
    const long double hi = speedEdges[l + 1];
    const long double shellMeasure =
        (4.0L * Pi / 3.0L) * (hi - lo) * (hi * hi + hi * lo + lo * lo);
    // dF/dmu=3M/(V*velocity-volume), where M is the represented first
    // pitch moment / host time. The constant term C sets the density.
    // The multiplication order avoids loss of small native occupancy.
    slope[l] = 3.0L * panel.pitchCountSeconds / exposureS / volumeM3 / shellMeasure;
  }

  result.waveClock = static_cast<double>(frame.waveClock);
  const long double gyroHostPerS = frame.cyclotronPerS / frame.waveClock;
  const long double lightSpeedMPerS = background.lightSpeedMPerS;
  // Fractional energy rate per host second from B6 Eq. (10). On a
  // linear-pitch panel the two opposite resonant roots give equal
  // derivatives and an equal-energy harmonic mixture contributes once.
  const long double normalization = Pi * Pi * background.protonChargeC *
      background.magneticFieldT * frame.waveClock /
      (background.massDensityKgPerM3 * frame.alfvenSpeedMPerS);
  const auto kEdges = SpectralEdgesPerM();
  std::array<long double, SpectralBins> waveWeight{};
  long double totalWeight = 0.0L;
  long double integratedNumerator = 0.0L;
  for (std::size_t j = 0; j < SpectralBins; ++j) {
    const long double lowK = std::max(kEdges[j], PhysicalKMinPerM);
    const long double highK = std::min(kEdges[j + 1], PhysicalKMaxPerM);
    if (lowK >= highK) continue;
    waveWeight[j] = Integrate(lowK, highK, SlabShape);
    totalWeight += waveWeight[j];
    const long double onset = SpeedAtResonanceThreshold(gyroHostPerS, highK, lightSpeedMPerS);
    const long double fullyResonant =
        SpeedAtResonanceThreshold(gyroHostPerS, lowK, lightSpeedMPerS);
    long double binNumerator = 0.0L;
    for (std::size_t l = 0; l < SpeedPanels; ++l) {
      if (slope[l] == 0.0L) continue;
      const long double lo = std::max(static_cast<long double>(speedEdges[l]), onset);
      const long double hi = speedEdges[l + 1];
      if (lo >= hi) continue;
      const long double split = std::min(hi, std::max(lo, fullyResonant));
      const auto kernel = [&](long double speed) {
        return speed * speed * speed *
            PitchKernel(speed, lowK, highK, gyroHostPerS, lightSpeedMPerS);
      };
      binNumerator += slope[l] * (Integrate(lo, split, kernel) + Integrate(split, hi, kernel));
    }
    const long double fractionalRate = normalization * binNumerator / waveWeight[j];
    if (!Binary64(fractionalRate)) {
      result.status = Status::Error(StatusCode::InvalidCoefficient,
                                    "B8 bin rate is not representable in native precision");
      return result;
    }
    result.binRatePerS[j] = static_cast<double>(fractionalRate);
    integratedNumerator += binNumerator;
  }
  const long double integratedRate = normalization * integratedNumerator / totalWeight;
  if (!Binary64(integratedRate)) {
    result.status = Status::Error(StatusCode::InvalidCoefficient,
                                  "B8 integrated rate is not representable in native precision");
    return result;
  }
  for (std::size_t j = 0; j < SpectralBins; ++j)
    result.binFraction[j] = static_cast<double>(waveWeight[j] / totalWeight);
  result.integratedRatePerS = static_cast<double>(integratedRate);
  return result;
}

PopulationResult MakeSmoothShell(const Background& background, int branch,
                                 double densityPerM3, double pitchSlope) {
  PopulationResult result;
  BranchFrame frame;
  result.status = GetBranchFrame(background, &frame);
  if (!result.status.ok()) return result;
  if ((branch != -1 && branch != 1) ||
      !(std::isfinite(densityPerM3) && densityPerM3 > 0.0) ||
      !(std::isfinite(pitchSlope) && std::abs(pitchSlope) <= 1.0)) {
    result.status = Status::Error(StatusCode::InvalidArgument, "B8 smooth shell input is invalid");
    return result;
  }

  // The six-node rule samples each panel with positive represented counts.
  // The nodes are interior to all panel edges and the endpoint-panel
  // weights are representable in binary64. A two-node symmetric angular
  // rule integrates the zeroth and first moments of a linear pitch law.
  constexpr GaussNode rule[] = {
      {0.238619186083196908630501721680712L, 0.467913934572691047389870343989551L},
      {0.661209386466264513661399595019906L, 0.360761573048138607569833513837716L},
      {0.932469514203152027812301554493994L, 0.171324492379170345040296142172733L}
  };
  struct SpeedNode {
    long double speed;
    long double weight;
  };
  const auto edges = SpeedPanelEdges();
  std::vector<SpeedNode> speedNodes;
  speedNodes.reserve(6 * SpeedPanels);
  long double weightSum = 0.0L;
  for (std::size_t l = 0; l < SpeedPanels; ++l) {
    const long double middle = (edges[l + 1] + edges[l]) / 2.0L;
    const long double half = (edges[l + 1] - edges[l]) / 2.0L;
    for (const auto& node : rule) {
      for (int sign : {-1, 1}) {
        const long double speed = middle + sign * half * node.x;
        const long double x = (speed - ShellSpeedMPerS) / ShellWidthMPerS;
        const long double weight = speed * speed * half * node.weight *
            std::exp(-1.0L / (1.0L - x * x));
        speedNodes.push_back({speed, weight});
        weightSum += weight;
      }
    }
  }
  result.nodes.reserve(2 * speedNodes.size());
  const long double U = branch * frame.alfvenSpeedMPerS;
  const long double c = background.lightSpeedMPerS;
  for (const auto& node : speedNodes) {
    for (int sign : {-1, 1}) {
      const long double pitch = sign / std::sqrt(3.0L);
      const long double primedParallel = branch * node.speed * pitch;
      const long double primedNormal = node.speed * std::sqrt(1.0L - pitch * pitch);
      const long double denominator = 1.0L + (U / c) * (primedParallel / c);
      PopulationNode out;
      out.hostParallelMPerS = static_cast<double>((primedParallel + U) / denominator);
      out.hostNormalMPerS = static_cast<double>(primedNormal * frame.waveClock / denominator);
      // d³p/d³p'=E/E'=gamma_A*(1+U*v'_parallel/c²). These are
      // counts per host volume, with the measure applied only here.
      const long double countDensity = densityPerM3 * (node.weight / weightSum) *
          (1.0L + pitchSlope * pitch) / 2.0L * denominator / frame.waveClock;
      out.representedDensityPerM3 = static_cast<double>(countDensity);
      if (!(std::isfinite(out.representedDensityPerM3) &&
            out.representedDensityPerM3 > 0.0)) {
        result.nodes.clear();
        result.status = Status::Error(StatusCode::InvalidParticleState,
                                      "B8 smooth shell weight is not representable");
        return result;
      }
      result.nodes.push_back(out);
    }
  }
  return result;
}

}  // namespace LegacyRates
}  // namespace Turbulence
}  // namespace SEP
