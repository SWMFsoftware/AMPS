#include "sep_finite_wave_a5_reference.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A5Reference {
namespace {

const Real Pi = std::acos(-1.0L);

void Require(bool valid, const char* message) {
  if (!valid) throw std::invalid_argument(message);
}

bool Positive(Real x) { return x > 0 && std::isfinite(x); }

Real Gamma(Real speed, Real lightSpeed) {
  Require(Positive(lightSpeed) && std::abs(speed) < lightSpeed, "invalid wave speed");
  const Real ratio = speed / lightSpeed;
  return 1 / std::sqrt(1 - ratio * ratio);
}

Real Coefficient(const Chart& c) {
  Require(Positive(c.alfvenSpeed) && Positive(c.magneticFieldT) &&
          Positive(c.volumeM3) && Positive(c.kLow) && c.kHigh > c.kLow,
          "invalid chart background");
  return Pi * c.permeability * c.chargeC * c.chargeC / (c.volumeM3 * (c.kHigh - c.kLow));
}

struct ChartPoint {
  Real energy, offset, parallel, perpSquared;
  std::array<Real, 2> pitch, waveMomentum;
  unsigned char support = 0;
};

// C+/- offsets around the source encode E and p_parallel by (2.2).
// Recover p_perp^2 using differences around the known source mass shell.
ChartPoint Point(const Chart& c, Real energy0, Real gamma, Real dcPlus, Real dcMinus,
                 Real supportShift) {
  const Real c2 = c.lightSpeed * c.lightSpeed;
  ChartPoint point{};
  point.offset = (dcPlus + dcMinus) / 2;
  point.energy = energy0 + point.offset;
  const Real dp = (dcMinus - dcPlus) / (2 * c.alfvenSpeed);
  point.parallel = c.sourceParallel + dp;
  point.perpSquared = c.sourcePerpendicular * c.sourcePerpendicular +
      point.offset * (energy0 + point.energy) / c2 -
      dp * (c.sourceParallel + point.parallel);
  if (point.perpSquared <= 0 || point.energy <= 0) return point;

  for (std::size_t branch = 0; branch < 2; ++branch) {
    const Real u = branch == 0 ? c.alfvenSpeed : -c.alfvenSpeed;
    const Real parallelWave = gamma * (point.parallel - u * point.energy / c2);
    const Real momentumWave = std::sqrt(parallelWave * parallelWave + point.perpSquared);
    const Real zeta = parallelWave / momentumWave;
    point.pitch[branch] = zeta;
    point.waveMomentum[branch] = momentumWave;
    const Real kStar = std::abs(c.chargeC) * c.magneticFieldT * gamma / momentumWave;
    if (zeta >= kStar / c.kHigh + supportShift && zeta <= kStar / c.kLow - supportShift &&
        zeta > 0 && zeta < 1) {
      point.support |= static_cast<unsigned char>(1U << branch);
    }
  }
  return point;
}

// Each face contributes once with opposite signs to its two nodes. Use
// dE=u dp_parallel on the strip-centre orbit for the magnetic debit, so the
// semidiscrete equations conserve both I2 and I3. Stopped populations are
// stored as receipts and have zero active density. W multiplies the debit
// and the flux, leaving an initially empty bin exactly empty.
void Evaluate(const Mesh& mesh, const State& state, Real weight, State& density, State& rhs) {
  const auto n = mesh.nodes.size();
  std::fill(rhs.begin(), rhs.end(), 0);
  // Reuse n_i/m_i on every face meeting node i. The density is scratch
  // storage shared by the RK stages and carries no state across steps.
  for (std::size_t i = 0; i < n; ++i)
    density[i] = mesh.nodes[i].stop ? 0 : state[i] / mesh.nodes[i].measure;
  for (const Face& face : mesh.faces) {
    const std::size_t w = n + face.bin;
    const Real flux = state[w] * face.conductancePerJ * (density[face.left] - density[face.right]);
    rhs[face.left] -= flux;
    rhs[face.right] += flux;
    rhs[w] -= (weight / 2) * face.deltaEnergyJ * flux;
  }
}

void CheckState(const Mesh& mesh, const State& state) {
  Require(!mesh.nodes.empty() && state.size() == mesh.nodes.size() + mesh.waveSpeeds.size(),
          "invalid reference state size");
  Require(std::all_of(state.begin(), state.end(), [](Real value) { return std::isfinite(value); }),
          "nonfinite reference state");
}

void CheckStoppedChain(const Mesh& mesh, Real wave, std::size_t start) {
  Require(Positive(wave) && mesh.nodes.size() > 2 && start < mesh.nodes.size() &&
          mesh.nodes.front().stop && mesh.nodes.back().stop &&
          mesh.faces.size() + 1 == mesh.nodes.size(), "expected a connected stopped chain");
  for (std::size_t i = 0; i < mesh.faces.size(); ++i)
    Require(mesh.faces[i].left == i && mesh.faces[i].right == i + 1 &&
            mesh.faces[i].bin == 0 && (i == 0 || !mesh.nodes[i].stop),
            "expected one bin and two endpoint stops");
}

} // namespace

Real TotalEnergy(Real parallel, Real perpendicular, Real massKg, Real lightSpeed) {
  Require(Positive(massKg) && Positive(lightSpeed), "invalid particle constants");
  return lightSpeed * std::hypot(massKg * lightSpeed, std::hypot(parallel, perpendicular));
}

Orbit MakeOrbit(Real parallel, Real perpendicular, Real mass, Real lightSpeed, Real u) {
  // Lorentz boost of energy and parallel momentum, with transverse momentum fixed.
  const Real energy = TotalEnergy(parallel, perpendicular, mass, lightSpeed);
  const Real gamma = Gamma(u, lightSpeed);
  return {gamma * (energy - u * parallel),
          std::hypot(gamma * (parallel - u * energy / (lightSpeed * lightSpeed)), perpendicular),
          u, gamma};
}

Real PitchConductance(Real lower, Real upper, Real a0) {
  Require(Positive(a0) && lower > -1 && upper < 1 && lower < upper &&
          (lower > 0 || upper < 0), "face crosses pitch singularity or reverses order");
  // Exact resistance: |ln[(1-l^2)/(1-r^2)]|/(2 A0). Factor r^2-l^2
  // before log1p to retain narrow faces. Order the pitch magnitudes so
  // the argument is positive even close to the negative-pitch pole.
  const Real lo = std::min(std::abs(lower), std::abs(upper));
  const Real hi = std::max(std::abs(lower), std::abs(upper));
  const Real logRatio = std::log1p((hi - lo) * (hi + lo) / ((1 - hi) * (1 + hi)));
  return 2 * a0 / logRatio;
}

Mesh MakeOrbitMesh(const Orbit& orbit, Real lightSpeed, const State& pitch,
                   const std::vector<std::size_t>& bins, const State& coefficients,
                   bool lowerStop, bool upperStop) {
  Require(pitch.size() > 1 && bins.size() == pitch.size() - 1 && !coefficients.empty() &&
          Positive(lightSpeed) && Positive(orbit.waveMomentum) && Positive(orbit.waveEnergyJ) &&
          Positive(orbit.gamma) && std::abs(orbit.waveSpeed) < lightSpeed, "invalid orbit mesh");
  Mesh mesh;
  mesh.waveSpeeds.assign(coefficients.size(), orbit.waveSpeed);
  const Real c2 = lightSpeed * lightSpeed;
  const Real pSlope = orbit.gamma * orbit.waveMomentum;
  const Real eSlope = orbit.waveSpeed * pSlope;
  for (std::size_t i = 0; i < pitch.size(); ++i) {
    if (i < bins.size()) {
      const auto bin = bins[i];
      Require(bin < coefficients.size(), "face bin out of range");
      const Real kappa = PitchConductance(pitch[i], pitch[i + 1], coefficients[bin]);
      mesh.faces.push_back({i, i + 1, bin, kappa, eSlope * (pitch[i + 1] - pitch[i])});
    }
    // The dual-cell integral of J is exact at its midpoint since E is affine.
    const Real lo = i == 0 ? pitch[i] : (pitch[i - 1] + pitch[i]) / 2;
    const Real hi = i + 1 == pitch.size() ? pitch[i] : (pitch[i] + pitch[i + 1]) / 2;
    const Real eMid = orbit.gamma * orbit.waveEnergyJ + eSlope * (lo + hi) / 2;
    mesh.nodes.push_back({(hi - lo) * pSlope * eMid / c2, eSlope * pitch[i],
        pSlope * pitch[i] + orbit.gamma * orbit.waveSpeed * orbit.waveEnergyJ / c2,
        (i == 0 && lowerStop) || (i + 1 == pitch.size() && upperStop)});
  }
  return mesh;
}

TensorMesh MakeChartMesh(const Chart& c, Real step, std::size_t radius, bool moveSupportInward) {
  Require(Positive(step) && radius > 0 && radius <= (std::numeric_limits<std::size_t>::max() - 1) / 2,
          "invalid tensor mesh size");
  TensorMesh tensor;
  tensor.side = 2 * radius + 1;
  const auto side = tensor.side;
  Require(side <= std::numeric_limits<std::size_t>::max() / side, "tensor size overflows");
  Mesh& mesh = tensor.mesh;
  const Real a0 = Coefficient(c);
  const Real va = c.alfvenSpeed;
  const Real gamma = Gamma(va, c.lightSpeed);
  const Real energy0 = TotalEnergy(c.sourceParallel, c.sourcePerpendicular, c.massKg, c.lightSpeed);
  const auto source = Point(c, energy0, gamma, 0, 0, 0);
  Require(Positive(a0) && source.support == 3, "source outside common chart support");
  const Real dx = 2 * va * gamma * source.waveMomentum[1] * step;
  const Real dy = 2 * va * gamma * source.waveMomentum[0] * step;
  tensor.energyStepJ = {{dx, dy}};
  mesh.waveSpeeds = {va, -va};
  std::vector<ChartPoint> points;
  points.reserve(side * side);
  const Real phaseFactor = Pi * dx * dy / (va * c.lightSpeed * c.lightSpeed);
  for (std::size_t a = 0; a < side; ++a) {
    for (std::size_t b = 0; b < side; ++b) {
      const auto p = Point(c, energy0, gamma, (Real(a) - radius) * dx, (Real(b) - radius) * dy,
                           moveSupportInward ? step : 0);
      Require(Positive(p.energy), "chart extends outside the positive-energy sheet");
      points.push_back(p);
      tensor.support.push_back(p.support);
      mesh.nodes.push_back({phaseFactor * p.energy, p.offset, p.parallel, false});
    }
  }
  // Plus follows C- on a fixed-C+ strip and vice versa. Support walls
  // deactivate whole faces. The one-bin-per-branch restriction of (2.2)
  // avoids silently turning a populated k interface into such a wall.
  for (std::size_t a = 0; a < side; ++a) {
    for (std::size_t b = 0; b < side; ++b) {
      const std::size_t i = a * side + b;
      for (std::size_t branch = 0; branch < 2; ++branch) {
        if ((branch == 0 ? b : a) + 1 == side) continue;
        const std::size_t j = i + (branch == 0 ? 1 : side);
        if ((points[i].support & points[j].support & (1U << branch)) == 0) continue;
        // The minus pitch falls as C+ increases, so sort the two pitches.
        const auto pair = std::minmax(points[i].pitch[branch], points[j].pitch[branch]);
        const Real kappa = PitchConductance(pair.first, pair.second, a0);
        mesh.faces.push_back({i, j, branch, 2 * Pi * tensor.energyStepJ[branch] * kappa,
                              tensor.energyStepJ[1 - branch] / 2});
      }
    }
  }
  return tensor;
}

State InitialGaussian(const TensorMesh& tensor, Real step, Real sigma,
                      const std::array<Real, 2>& magneticJ) {
  const auto side = tensor.side;
  Require(Positive(step) && Positive(sigma) && magneticJ[0] >= 0 && magneticJ[1] >= 0 &&
          std::isfinite(magneticJ[0]) && std::isfinite(magneticJ[1]), "invalid Gaussian data");
  State result(side * side + 2);
  const Real centre = Real(side - 1) / 2;
  Real mass = 0;
  for (std::size_t a = 0; a < side; ++a) {
    for (std::size_t b = 0; b < side; ++b) {
      const auto i = a * side + b;
      if (tensor.support[i] != 3) continue;
      const Real x = (Real(a) - centre) * step / sigma;
      const Real y = (Real(b) - centre) * step / sigma;
      // Condition the Gaussian per dC+ dC- on the common support. The
      // Gaussian describes population, so no additional factor of E enters.
      mass += result[i] = std::exp(-(x * x + y * y) / 2);
    }
  }
  Require(Positive(mass), "Gaussian has no population on the chart");
  for (std::size_t i = 0; i < side * side; ++i) result[i] /= mass;
  result[side * side] = magneticJ[0];
  result[side * side + 1] = magneticJ[1];
  return result;
}

Real DirectPhaseMeasure(Real e, Real c, Real va, Real dx, Real dy) {
  Require(Positive(e) && Positive(c) && Positive(va) && Positive(dx) && Positive(dy),
          "invalid direct phase integral");
  // At fixed p_parallel, intersect the two chart energy intervals.
  // Integrate 2 pi E/c^2 dE dp_parallel on the three segments where those
  // bounds are affine. Their integrated inner function is quadratic, so
  // Simpson is exact. Use offsets about the centre to resolve the width.
  const Real outside = (dx + dy) / (4 * va);
  const Real inside = std::abs(dx - dy) / (4 * va);
  const std::array<Real, 4> knots{{-outside, -inside, inside, outside}};
  const auto integrand = [=](Real p) {
    const Real hi = std::min(dx / 2 + va * p, dy / 2 - va * p);
    const Real lo = std::max(-dx / 2 + va * p, -dy / 2 - va * p);
    return Pi * (hi - lo) * (2 * e + hi + lo) / (c * c);
  };
  Real value = 0;
  for (std::size_t i = 1; i < knots.size(); ++i) {
    const Real a = knots[i - 1], b = knots[i];
    value += (b - a) * (integrand(a) + 4 * integrand((a + b) / 2) + integrand(b)) / 6;
  }
  return value;
}

std::array<Real, 2> GaussianMomentRates(const Chart& c, Real sigma,
                                      const std::array<Real, 2>& waves, Real span,
                                      std::size_t intervals) {
  Require(Positive(sigma) && Positive(span) && intervals > 0, "invalid Gaussian quadrature");
  const Real gamma = Gamma(c.alfvenSpeed, c.lightSpeed);
  const Real energy = TotalEnergy(c.sourceParallel, c.sourcePerpendicular, c.massKg, c.lightSpeed);
  const auto centre = Point(c, energy, gamma, 0, 0, 0);
  const Real a0 = Coefficient(c);
  const Real scale = 2 * c.alfvenSpeed * gamma;
  const std::array<Real, 2> sd{{scale * centre.waveMomentum[1] * sigma,
                               scale * centre.waveMomentum[0] * sigma}};
  const Real c2 = c.lightSpeed * c.lightSpeed;
  std::array<Real, 2> rates{{0, 0}};
  Real norm = 0, energyCentroid = 0;
  for (std::size_t a = 0; a <= intervals; ++a) {
    for (std::size_t b = 0; b <= intervals; ++b) {
      const Real x = (2 * Real(a) / intervals - 1) * span / sigma;
      const Real y = (2 * Real(b) / intervals - 1) * span / sigma;
      const std::array<Real, 2> offsets{{x * sd[0], y * sd[1]}};
      const auto p = Point(c, energy, gamma, offsets[0], offsets[1], 0);
      if (p.support != 3) continue;
      const int divisor = (a == 0 || a == intervals ? 2 : 1) * (b == 0 || b == intervals ? 2 : 1);
      const Real density = std::exp(-(x * x + y * y) / 2) / divisor;
      norm += density;
      energyCentroid += density * p.offset;
      for (std::size_t branch = 0; branch < 2; ++branch) {
        const auto axis = 1 - branch;
        const Real z = p.pitch[branch], pw = p.waveMomentum[branch];
        const Real jacobian = gamma * p.energy * pw / c2;
        const Real diffusivityC = scale * scale * pw * pw * waves[branch] *
                                  a0 * (1 - z * z) / (z * jacobian);
        // Equation (3.1), using rho'_C/rho=-offset/sd^2 and
        // rho_m'/rho_m=1/(2 E). Accumulate the rate of the raw central
        // moment about the source energy first.
        const Real flux = diffusivityC * density *
                          (offsets[axis] / (sd[axis] * sd[axis]) + 1 / (2 * p.energy));
        rates[0] += flux / 2;
        rates[1] += flux * p.offset;
      }
    }
  }
  Require(Positive(norm), "empty moment quadrature");
  for (Real& rate : rates) rate /= norm;
  // Conditioning on the common support can move the population centroid
  // off the source energy. Convert the raw second-moment rate to d Var/dt.
  rates[1] -= 2 * (energyCentroid / norm) * rates[0];
  return rates;
}

Real HitProbability(const Mesh& mesh, Real wave, std::size_t start) {
  CheckStoppedChain(mesh, wave, start);
  // Zero backward flux divergence gives a linear function of scale. The
  // scale increments are the exact face resistances divided by W.
  Real prefix = 0, total = 0;
  for (std::size_t i = 0; i < mesh.faces.size(); ++i) {
    total += 1 / (wave * mesh.faces[i].conductancePerJ);
    if (i + 1 == start) prefix = total;
  }
  return prefix / total;
}

Real MeanExitTime(const Mesh& mesh, Real wave, std::size_t start) {
  CheckStoppedChain(mesh, wave, start);
  // Discrete Green function of the stopped backward equation L T=-1.
  // For scaled position s, G(s,t)=min(s,t)[s_R-max(s,t)]/s_R.
  State scale(mesh.nodes.size());
  for (std::size_t i = 0; i < mesh.faces.size(); ++i)
    scale[i + 1] = scale[i] + 1 / (wave * mesh.faces[i].conductancePerJ);
  Real mean = 0;
  for (std::size_t i = 1; i + 1 < scale.size(); ++i)
    mean += mesh.nodes[i].measure * std::min(scale[i], scale[start]) *
            ((scale.back() - std::max(scale[i], scale[start])) / scale.back());
  return mean;
}

Moments PopulationMoments(const Mesh& mesh, const State& state) {
  CheckState(mesh, state);
  Moments m{};
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    m.mass += state[i];
    m.meanEnergyOffsetJ += state[i] * mesh.nodes[i].energyOffsetJ;
  }
  Require(Positive(m.mass), "invalid represented population");
  m.meanEnergyOffsetJ /= m.mass;
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const Real d = mesh.nodes[i].energyOffsetJ - m.meanEnergyOffsetJ;
    m.varianceEnergyJ2 += state[i] * d * d;
  }
  m.varianceEnergyJ2 /= m.mass;
  return m;
}

State Derivative(const Mesh& mesh, const State& state, Real representedWeight) {
  CheckState(mesh, state);
  Require(representedWeight >= 0 && std::isfinite(representedWeight), "invalid statistical weight");
  State density(mesh.nodes.size()), rhs(state.size());
  Evaluate(mesh, state, representedWeight, density, rhs);
  return rhs;
}

State Integrate(const Mesh& mesh, const State& state, Real duration, Real weight,
                const ErrorControl& tol,std::vector<Real>* acceptedSteps) {
  CheckState(mesh, state);
  Require(weight >= 0 && std::isfinite(weight), "invalid represented weight");
  State density(mesh.nodes.size());
  return IntegrateRates(state, mesh.nodes.size(), duration, tol,
      [&](const State& s, State& dsdt) { Evaluate(mesh, s, weight, density, dsdt); },acceptedSteps);
}

State IntegrateRates(const State& state, std::size_t populations, Real duration,
                     const ErrorControl& tol, const EvolutionRates& rates,
                     std::vector<Real>* acceptedSteps) {
  Require(populations > 0 && populations <= state.size() && bool(rates) &&
          std::all_of(state.begin(), state.end(), [](Real x) { return std::isfinite(x); }),
          "invalid population and bin state");
  Require(duration >= 0 && std::isfinite(duration) &&
          tol.relative >= 0 && std::isfinite(tol.relative) && Positive(tol.populationAbsolute) &&
          Positive(tol.magneticAbsoluteJ) && Positive(tol.maximumStepS), "invalid RK tolerances");
  // Dormand-Prince embedded 5(4). The fifth-order result advances the
  // accepted state. The difference with order four estimates local error.
  // Separate absolute scales are needed for populations and magnetic J.
  // Never clip negative stages: clipping the flux would change I1-I3.
  const Real a[7][6] = {
      {}, {1.0L/5}, {3.0L/40, 9.0L/40}, {44.0L/45, -56.0L/15, 32.0L/9},
      {19372.0L/6561, -25360.0L/2187, 64448.0L/6561, -212.0L/729},
      {9017.0L/3168, -355.0L/33, 46732.0L/5247, 49.0L/176, -5103.0L/18656},
      {35.0L/384, 0, 500.0L/1113, 125.0L/192, -2187.0L/6784, 11.0L/84}};
  const Real fourth[7] = {5179.0L/57600, 0, 7571.0L/16695, 393.0L/640,
                         -92097.0L/339200, 187.0L/2100, 1.0L/40};
  Real errorWeights[7];
  for (std::size_t j = 0; j < 6; ++j) errorWeights[j] = a[6][j] - fourth[j];
  errorWeights[6] = -fourth[6];
  State accepted = state, candidate(state.size());
  std::array<State, 7> k;
  for (auto& stage : k) stage.resize(state.size());
  Real time = 0, step = tol.maximumStepS;
  while (time < duration) {
    step = std::min(step, duration - time);
    if (!(time + step > time)) throw std::runtime_error("RK step is too small to advance");
    rates(accepted, k[0]);
    Require(k[0].size() == state.size(), "rate evaluator changed state dimension");
    for (std::size_t s = 1; s < k.size(); ++s) {
      for (std::size_t i = 0; i < state.size(); ++i) {
        Real increment = 0;
        for (std::size_t j = 0; j < s; ++j) increment += a[s][j] * k[j][i];
        candidate[i] = accepted[i] + step * increment;
      }
      rates(candidate, k[s]);
      Require(k[s].size() == state.size(), "rate evaluator changed state dimension");
    }
    Real error = 0;
    for (std::size_t i = 0; i < state.size(); ++i) {
      Real defect = 0;
      for (std::size_t j = 0; j < k.size(); ++j) defect += errorWeights[j] * k[j][i];
      if (!std::isfinite(candidate[i]) || !std::isfinite(defect)) {
        error = std::numeric_limits<Real>::infinity();
        break;
      }
      const Real absolute = i < populations ? tol.populationAbsolute : tol.magneticAbsoluteJ;
      const Real scale = absolute + tol.relative * std::max(std::abs(accepted[i]), std::abs(candidate[i]));
      error = std::max(error, step * std::abs(defect) / scale);
    }
    if (error <= 1) {
      // Record only accepted physical durations. The independent time study
      // bisects this grid, including adaptive steps too short to be affected
      // by a change in the controller's maximum allowed step.
      if (acceptedSteps) acceptedSteps->push_back(step);
      time += step;
      std::swap(accepted, candidate);
    }
    const Real factor = error == 0 ? 5 : std::max(0.1L, std::min(5.0L, 0.9L * std::pow(error, -0.2L)));
    step = std::min(tol.maximumStepS, step * factor);
  }
  return accepted;
}

State Uniformize(const Mesh& mesh, const State& initial, Real duration, Real tolerance) {
  CheckState(mesh, initial);
  Require(duration >= 0 && std::isfinite(duration) && tolerance > 0 && tolerance < 1 &&
          std::all_of(initial.begin(), initial.end(), [](Real x) { return x >= 0; }),
          "invalid uniformization data");
  const auto n = mesh.nodes.size();
  State exit(n, 0);
  for (const auto& f : mesh.faces) {
    const Real rate = f.conductancePerJ * initial[n + f.bin];
    if (!mesh.nodes[f.left].stop) exit[f.left] += rate / mesh.nodes[f.left].measure;
    if (!mesh.nodes[f.right].stop) exit[f.right] += rate / mesh.nodes[f.right].measure;
  }
  const Real lambda = *std::max_element(exit.begin(), exit.end());
  if (lambda == 0 || duration == 0) return initial;
  // exp(tA) = sum Pois(k;lambda*t) (I + A/lambda)^k. Split so that
  // the Poisson weights start away from underflow. Bound the unsummed
  // terms by a geometric series once the weights are decreasing.
  const Real windows = std::ceil(lambda * duration / 32);
  Require(Positive(windows) && windows < std::numeric_limits<std::size_t>::max(),
          "uniformization interval too large");
  const Real mean = (lambda * duration) / windows;
  State result = initial, power(n), next(n), sum(n);
  for (std::size_t window = 0; window < static_cast<std::size_t>(windows); ++window) {
    std::copy_n(result.begin(), n, power.begin());
    Real poisson = std::exp(-mean);
    for (std::size_t i = 0; i < n; ++i) sum[i] = poisson * power[i];
    for (std::size_t order = 1; ; ++order) {
      const Real ratio = mean / order;
      if (ratio < 1 && poisson * ratio / (1 - ratio) <= tolerance / windows) break;
      for (std::size_t i = 0; i < n; ++i) next[i] = (1 - exit[i] / lambda) * power[i];
      for (const auto& f : mesh.faces) {
        const Real fraction = (f.conductancePerJ * initial[n + f.bin]) / lambda;
        if (!mesh.nodes[f.left].stop) next[f.right] += fraction * power[f.left] / mesh.nodes[f.left].measure;
        if (!mesh.nodes[f.right].stop) next[f.left] += fraction * power[f.right] / mesh.nodes[f.right].measure;
      }
      poisson *= ratio;
      for (std::size_t i = 0; i < n; ++i) sum[i] += poisson * next[i];
      std::swap(power, next);
    }
    std::copy(sum.begin(), sum.end(), result.begin());
  }
  return result;
}

Real RichardsonSecondOrder(Real coarse, Real fine) {
  // Cancel a leading O(h^2) discretization error with a 2:1 mesh pair.
  return fine + (fine - coarse) / 3;
}

} // namespace A5Reference
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
