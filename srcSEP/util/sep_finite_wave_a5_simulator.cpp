#include "sep_finite_wave_a5_simulator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A5Simulator {
namespace {

constexpr double C = 299792458, C2 = C * C, M = 1.67262192369e-27, Q = 1.602176634e-19;
constexpr double Mu0 = 1.256637062e-6, VA = 4e5, B0 = 5e-9, V0 = 1e6;
constexpr double Pi = 3.14159265358979323846, SourceWeight = 1e6, Sigma = 0.02;
constexpr double Rest = M * C2, RestSquared = Rest * Rest;

struct Momentum { double parallel, perpendicular; };
struct Orbit { double energy, momentum, pitch, kStar, slope; };
using Pair = std::array<double, 2>;
struct Background { double va, magnetic, volume; };
struct Bin { double lo, hi; };
struct Geometry {
  Orbit orbit{};
  Pair distance{}, perJ{};
  double magneticSlope = 0;
  double cost = 0;
  double edgeDown = 0, edgeUp = 0;
  double d = 0, beta = 0;
};
struct Reader { std::array<Geometry, 2> g; };

void Check(bool ok, const char* reason) {
  if (!ok) throw std::runtime_error(reason);
}

double Energy(Momentum p) {
  return std::sqrt(RestSquared + C2 * (p.parallel * p.parallel + p.perpendicular * p.perpendicular));
}

Momentum Source(double pitch) {
  const double p = M * 2e7 / std::sqrt(1 - (2e7 / C) * (2e7 / C));
  return {p * pitch, p * std::sqrt(1 - pitch * pitch)};
}

Orbit ToWave(Momentum p, double e, double u, double gamma, double magnetic) {
  // E'=Gamma(E-u p_parallel), p'_parallel=Gamma(p_parallel-u E/c^2).
  const double pp = gamma * (p.parallel - u * e / C2);
  const double pw = std::sqrt(pp * pp + p.perpendicular * p.perpendicular);
  return {gamma * (e - u * p.parallel), pw, pp / pw, Q * magnetic * gamma / pw, gamma * u * pw};
}

Pair Rates(double d, double beta, Pair h) {
  // Marks are ordered toward decreasing and increasing pitch. Use actual
  // distances in A3 (4.1). A missing side gives the Neumann half cell.
  const double sum = h[0] + h[1];
  return {{h[0] == 0 ? 0 : d * (2 - beta * h[1]) / (h[0] * sum),
           h[1] == 0 ? 0 : d * (2 + beta * h[0]) / (h[1] * sum)}};
}

Geometry Prepare(Orbit orbit, double e, double gamma, double a0, Bin bin, double weight,
                 double step, double pinned) {
  Geometry g;
  g.orbit = orbit;
  g.edgeDown = orbit.kStar / bin.hi;
  g.edgeUp = orbit.kStar / bin.lo;
  if (pinned != 0) g.orbit.pitch = pinned;
  const double z = g.orbit.pitch;
  if (!(z >= g.edgeDown && z <= g.edgeUp && z > 0 && z < 1)) return g;

  g.d = a0 * (1 - z * z) * C2 / (z * gamma * e * orbit.momentum);
  g.beta = -2 * z / (1 - z * z) - 1 / z;
  g.magneticSlope = weight * orbit.slope / 2;
  // Controlled fixtures impose strictly positive pitch targets below one.
  // A stiff target outside the declared rate domain is a fixture error.
  g.distance = {{std::min(step, z - g.edgeDown), std::min(step, g.edgeUp - z)}};
  Check(z + g.distance[1] < 1, "simulation target exceeds the wave-frame pitch domain");
  g.perJ = Rates(g.d, g.beta, g.distance);
  Check(g.perJ[0] >= 0 && g.perJ[1] >= 0, "simulation requires a positivity halving");
  g.cost = std::abs(g.magneticSlope) * g.distance[g.magneticSlope > 0 ? 1 : 0];
  return g;
}

Pair ActualDistances(const Geometry& g, double wave) {
  Pair h = g.distance;
  if (wave > 0 && wave <= g.cost) h[g.magneticSlope > 0 ? 1 : 0] = wave / std::abs(g.magneticSlope);
  return h;
}

Pair ActualRates(const Geometry& g, double wave, bool stale) {
  if (wave == 0) return {{0, 0}};
  return Rates(wave * g.d, g.beta, stale ? g.distance : ActualDistances(g, wave));
}

struct Transfer {
  Momentum phase;
  double pitch, magneticAfterJ;
  bool depleted;
};

Transfer Target(const Geometry& g, double wave, double step, double u, double gamma, std::size_t dir) {
  const auto distance = ActualDistances(g, wave);
  const double dz = dir == 0 ? -distance[0] : distance[1];
  const bool drains = (dir == 1) == (g.magneticSlope > 0);
  const bool depleted = drains && wave <= g.cost;
  // Snap to an actual support edge, or shorten the drain to its depletion
  // root. Invert the elastic orbit, with total wave energy equal to 2 W.
  const double z = !depleted && distance[dir] < step
                       ? (dir == 0 ? g.edgeDown : g.edgeUp) : g.orbit.pitch + dz;
  return {{gamma * (g.orbit.momentum * z + u * g.orbit.energy / C2),
           g.orbit.momentum * std::sqrt((1 - z) * (1 + z))},
          z, depleted ? 0 : wave - g.magneticSlope * dz, depleted};
}

std::uint64_t Mix(std::uint64_t bits) {
  bits = (bits ^ (bits >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  bits = (bits ^ (bits >> 27)) * UINT64_C(0x94d049bb133111eb);
  return bits ^ (bits >> 31);
}

struct Random {
  std::uint64_t seed, replica;
  // Simulator-specific streams. The upper 52 bits map exactly to an open
  // binary64 uniform. Use the same key in the paired P1/K10 runs.
  double Uniform(std::uint64_t key, std::uint64_t counter, std::uint64_t slot) const {
    const auto bits = Mix(Mix(seed) ^ Mix(replica + UINT64_C(0xd1b54a32d192ed03)) ^
                          Mix(key + UINT64_C(0x9e3779b97f4a7c15)) ^
                          Mix(counter + UINT64_C(0x632be59bd9b4e019)) ^
                          Mix(slot + UINT64_C(0x8cb92ba72f3d8dd7)));
    return std::ldexp(double(bits >> 12) + 0.5, -52);
  }
};

struct Aggregate {
  double rate = 0, cost = 0;
  Aggregate() = default;
  Aggregate(double q, double w) : rate(q), cost(w) {}
};

// A binary segment tree maintains sum(q_i/W) and max draining cost for a
// branch in O(log N). Selecting a firing key by its rate uses the same
// tree. Changing W alone scales the whole branch and leaves its tree intact.
class RateTree {
 public:
  explicit RateTree(std::size_t n) : base(1) {
    while (base < n) base *= 2;
    tree.resize(2 * base);
  }

  void Update(std::size_t index, const Geometry& g) {
    index += base;
    tree[index] = {g.perJ[0] + g.perJ[1], g.cost};
    while (index > 1) {
      index /= 2;
      const auto a = tree[2 * index], b = tree[2 * index + 1];
      tree[index] = {a.rate + b.rate, std::max(a.cost, b.cost)};
    }
  }

  Aggregate Root() const { return tree[1]; }
  std::size_t Select(double x) const {
    std::size_t node = 1;
    while (node < base) {
      node *= 2;
      if (x >= tree[node].rate && tree[node + 1].rate > 0) {
        x -= tree[node].rate;
        ++node;
      }
    }
    return node - base;
  }

 private:
  std::size_t base;
  std::vector<Aggregate> tree;
};

struct Setup {
  Bin bin;
  Pair initial;
  double horizon, expansion, weight;
  Momentum source;
  std::array<Orbit, 2> orbits;
};

Setup MakeSetup(Fixture kind, std::size_t n, double step) {
  const bool gaussian = kind == Fixture::F2 || kind == Fixture::P1;
  const double gamma = 1 / std::sqrt(1 - VA * VA / C2);
  Setup s{};
  s.source = Source(0.4);
  const double e = Energy(s.source);
  s.orbits = {{ToWave(s.source, e, VA, gamma, B0), ToWave(s.source, e, -VA, gamma, B0)}};
  const double minK = std::min(s.orbits[0].kStar, s.orbits[1].kStar);
  const double maxK = std::max(s.orbits[0].kStar, s.orbits[1].kStar);
  s.bin = gaussian ? Bin{maxK / 0.85, 20 * maxK} : Bin{minK / 2, 16 * maxK};
  const double a0 = Pi * Mu0 * Q * Q / (V0 * (s.bin.hi - s.bin.lo));
  const double quanta = kind == Fixture::G4Depletion ? 1.5 : 8;
  for (std::size_t k = 0; k < 2; ++k)
    s.initial[k] = quanta * SourceWeight * std::abs(s.orbits[k].slope) / (2 * 32);
  s.weight = gaussian ? 4 * SourceWeight / n : SourceWeight;
  if (gaussian) {
    const double d = Prepare(s.orbits[0], e, gamma, a0, s.bin, s.weight, step, 0).d;
    s.horizon = Sigma * Sigma / (2 * d * s.initial[0]);
  } else {
    double rate = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const auto p = i == 0 ? s.source : Source(0.5);
      const double ep = Energy(p);
      for (std::size_t k = 0; k < 2; ++k) {
        const double u = k == 0 ? VA : -VA;
        const auto g = Prepare(ToWave(p, ep, u, gamma, B0), ep, gamma, a0, s.bin, s.weight, step, 0);
        const auto q = ActualRates(g, s.initial[k], false);
        rate += q[0] + q[1];
      }
    }
    s.horizon = 2 / rate;
  }
  s.expansion = kind == Fixture::F2 ? 0 : 0.2 / s.horizon;
  return s;
}

Background At(double strain) {
  return {VA * std::exp(-strain), B0 * std::exp(-2 * strain), V0 * std::exp(2 * strain)};
}

Momentum Draw(const Setup& s, const Random& random, std::size_t i, Trial& trial) {
  const double e0 = Energy(s.source);
  const double gamma = 1 / std::sqrt(1 - VA * VA / C2);
  const auto normal = [&random, i](std::uint64_t attempt, std::uint64_t slot) {
    return std::sqrt(-2 * std::log(random.Uniform(i, attempt, slot))) *
           std::cos(2 * Pi * random.Uniform(i, attempt, slot + 1));
  };
  // Gaussian per dC+ dC- conditioned on overlap of both populations.
  for (std::uint64_t attempt = 0; ; ++attempt) {
    const double cp = 2 * VA * gamma * s.orbits[1].momentum * Sigma * normal(attempt, 101);
    const double cm = 2 * VA * gamma * s.orbits[0].momentum * Sigma * normal(attempt, 103);
    const double de = (cp + cm) / 2;
    const double dp = (cm - cp) / (2 * VA);
    const double perp2 = s.source.perpendicular * s.source.perpendicular +
                         de * (2 * e0 + de) / C2 - dp * (2 * s.source.parallel + dp);
    if (perp2 > 0) {
      Momentum p{s.source.parallel + dp, std::sqrt(perp2)};
      const auto plus = ToWave(p, e0 + de, VA, gamma, B0);
      const auto minus = ToWave(p, e0 + de, -VA, gamma, B0);
      if (plus.pitch > 0 && minus.pitch > 0 &&
          s.bin.lo <= plus.kStar / plus.pitch && plus.kStar / plus.pitch <= s.bin.hi &&
          s.bin.lo <= minus.kStar / minus.pitch && minus.kStar / minus.pitch <= s.bin.hi)
        return p;
    }
    ++trial.redraws;
  }
}

void Compress(std::vector<Momentum>& p, Pair& w, double strain, bool useMidpoint) {
  const double factor = std::exp(-strain);
  for (double& wave : w) wave *= factor; // exact WKB compression for P
  for (auto& v : p) {
    if (!useMidpoint) {
      v.perpendicular *= factor; // exact test map, since p_parallel is constant
      continue;
    }
    // P1 applies two explicit midpoint steps of length tau/2 to
    // d ln(p)/dt=-H(1-mu^2) and d mu/dt=H mu(1-mu^2).
    double magnitude = std::sqrt(v.parallel * v.parallel + v.perpendicular * v.perpendicular);
    double mu = v.parallel / magnitude;
    const double half = strain / 2;
    for (int i = 0; i < 2; ++i) {
      const double mid = mu + (half / 2) * mu * (1 - mu * mu);
      const double pitchFactor = 1 - mid * mid;
      magnitude *= std::exp(-half * pitchFactor);
      mu += half * mid * pitchFactor;
    }
    v = {magnitude * mu, magnitude * std::sqrt(1 - mu * mu)};
  }
}

Pair MeanVariance(const std::vector<Momentum>& p, double centre) {
  // Center before summing to resolve the kinetic-energy variance [J^2].
  double mean = 0, square = 0;
  for (auto v : p) {
    const double x = Energy(v) - centre;
    mean += x;
    square += x * x;
  }
  mean /= p.size();
  const double variance = p.size() < 2 ? 0 : (square - p.size() * mean * mean) / (p.size() - 1);
  return {{centre + mean, variance}};
}

double MeanEnergyChange(const std::vector<Momentum>& initial, const std::vector<Momentum>& final) {
  // Rationalize the relativistic energy difference before summing over
  // the *same* representatives. From E²=m²c⁴+c²|p|² we obtain
  // ΔE=c²(p_after-p_before)·(p_after+p_before)/(E_after+E_before).
  // Subtracting output mean total energies instead would cancel almost
  // all digits, especially when two signed wave receipts nearly cancel.
  long double sumJ = 0;
  for (std::size_t i = 0; i < initial.size(); ++i) {
    const long double a = initial[i].parallel, b = initial[i].perpendicular;
    const long double x = final[i].parallel, y = final[i].perpendicular;
    sumJ += static_cast<long double>(C) * C * ((x-a)*(x+a) + (y-b)*(y+b)) /
            (static_cast<long double>(Energy(initial[i])) + Energy(final[i]));
  }
  return static_cast<double>(sumJ / initial.size());
}

} // namespace

MarkRates EvaluateRates(Phase phase, const RateBackground& background,
                        const RateSpectrum& spectrum, double weight, double step) {
  Check(std::isfinite(phase.parallel) && phase.perpendicular > 0 &&
        std::isfinite(phase.perpendicular) && background.alfvenMps > 0 &&
        background.alfvenMps < C && background.fieldT > 0 && std::isfinite(background.fieldT) &&
        background.volumeM3 > 0 && std::isfinite(background.volumeM3) &&
        weight > 0 && std::isfinite(weight) && step > 0 && step <= 1.0 / 32,
        "invalid independent rate input");
  const double e = Energy({phase.parallel, phase.perpendicular});
  const double va = background.alfvenMps;
  const double gamma = 1 / std::sqrt(1 - va * va / C2);
  MarkRates result{};
  for (std::size_t branch = 0; branch < spectrum.size(); ++branch) {
    const auto& b = spectrum[branch];
    Check(b.kLow > 0 && b.kHigh > b.kLow && std::isfinite(b.kHigh) &&
          b.magneticJ >= 0 && std::isfinite(b.magneticJ), "invalid independent rate bin");
    const double u = branch == 0 ? va : -va;
    const double a0 = Pi * Mu0 * Q * Q / (background.volumeM3 * (b.kHigh - b.kLow));
    const auto orbit = ToWave({phase.parallel, phase.perpendicular}, e, u, gamma, background.fieldT);
    const auto g = Prepare(orbit, e, gamma, a0, {b.kLow, b.kHigh}, weight, step, 0);
    const auto q = ActualRates(g, b.magneticJ, false);
    for (std::size_t dir = 0; dir < 2; ++dir) {
      auto& mark = result[2 * branch + dir];
      mark = {q[dir], phase, b.magneticJ};
      if (mark.perS == 0) continue;
      const auto transfer = Target(g, b.magneticJ, step, u, gamma, dir);
      mark.target = {transfer.phase.parallel, transfer.phase.perpendicular};
      mark.magneticAfterJ = transfer.magneticAfterJ;
    }
  }
  return result;
}

X1Sequence ReplayX1(std::uint64_t seed, const X1Draw& draw) {
  Check(bool(draw), "X1 requires the ordered uniform source");
  struct Particle {
    Phase phase;
    double sOverL;
    long double depth;
    std::uint64_t index;
  };
  const auto migrant = Source(0.4);
  const auto resident = Source(0.2);
  std::array<Particle, 4> particles{{
      {{migrant.parallel, migrant.perpendicular}, 0.7, 1, 0},
      {{resident.parallel, resident.perpendicular}, 0.2, 1, 0},
      {{resident.parallel, resident.perpendicular}, 1.2, 1, 0},
      {{migrant.parallel, migrant.perpendicular}, 0.9, 1, 0}}};
  constexpr double step = 1.0 / 32, length = 4e7, halfS = 1, fraction = VA * halfS / length;
  constexpr double margin = 1e-12; // FWE31 item 7's agreed relative bound
  const auto setup = MakeSetup(Fixture::G4, 1, step);
  // X1's material WKB grid is configured by its sole center and an
  // independently supplied positive Delta ln k. Encode its actual edges
  // independently of the native grid implementation before evaluating the
  // rates. Its analytic physical endpoints differ by a few binary64 ulps.
  const double first=std::sqrt(setup.bin.lo*setup.bin.hi);
  const double logWidth=std::log(setup.bin.hi/setup.bin.lo);
  const double lowerEdge=std::exp(std::log(first)-0.5*logWidth);
  const double upperEdge=std::exp(std::log(first)+0.5*logWidth);
  const RateSpectrum lower{{{lowerEdge, upperEdge, setup.initial[0]},
                            {lowerEdge, upperEdge, setup.initial[1]}}};
  auto upper = lower;
  for (auto& b : upper) b.magneticJ *= 1.25;
  std::array<RateSpectrum, 2> cells{{lower, upper}};
  const auto drift = [](Particle& p) {
    // Fixture S is static. In the plasma frame v_parallel=c^2 p_parallel/E.
    p.sOverL += C2 * p.phase.parallel / Energy({p.phase.parallel, p.phase.perpendicular}) *
                halfS / length;
  };
  const auto cell = [&particles](std::size_t i) { return particles[i].sOverL < 1 ? 0U : 1U; };
  const auto advect = [&] {
    // Signed donor flux v_A tau/L times magnetic J, with the two fixed
    // reservoir images. Each shared face reuses one donor on both sides.
    const auto a = cells[0], b = cells[1];
    cells[0][0].magneticJ += fraction * (lower[0].magneticJ - a[0].magneticJ);
    cells[1][0].magneticJ += fraction * (a[0].magneticJ - b[0].magneticJ);
    cells[0][1].magneticJ += fraction * (b[1].magneticJ - a[1].magneticJ);
    cells[1][1].magneticJ += fraction * (upper[1].magneticJ - b[1].magneticJ);
  };
  const auto near = [](long double a, long double b) {
    return std::abs(a - b) <= margin * std::max(std::abs(a), std::abs(b));
  };
  X1Sequence trace{};
  trace.initialSpectra = cells;
  for (std::size_t i = 0; i < particles.size(); ++i)
    trace.initialPhases[i] = particles[i].phase;
  for (int stepIndex = 0; stepIndex < 3; ++stepIndex) {
    for (auto& p : particles) {
      drift(p);
      Check(p.sOverL >= 0 && p.sOverL < 2, "X1 crossed an exterior cap before the collision");
    }
    advect();
    long double time = stepIndex * 2;
    const long double until = time + 2;
    const auto rates = [&](std::size_t index) {
      return EvaluateRates(particles[index].phase, {VA, B0, V0}, cells[cell(index)], SourceWeight, step);
    };
    const auto totalRate = [](const MarkRates& marks) {
      // Public mark rates and trace fields are binary64. Retain guard
      // digits when summing the four rates and integrating optical depth
      // tau_new = tau_old - (sum q) Delta t. A near-cut event leaves a
      // small depth after subtracting two quantities of comparable size.
      return ((static_cast<long double>(marks[0].perS) + marks[1].perS)
              + marks[2].perS) + marks[3].perS;
    };
    std::array<MarkRates, 4> table;
    for (std::size_t i = 0; i < particles.size(); ++i) table[i] = rates(i);
    for (;;) {
      std::array<long double, 4> totals, deadlines;
      for (std::size_t i = 0; i < particles.size(); ++i) {
        totals[i] = totalRate(table[i]);
        deadlines[i] = totals[i] > 0 ? time + particles[i].depth / totals[i] :
            std::numeric_limits<double>::infinity();
      }
      const auto first = std::min_element(deadlines.begin(), deadlines.end());
      const std::size_t i = static_cast<std::size_t>(first - deadlines.begin());
      if (std::isfinite(*first)) Check(!near(*first, until), "X1 deadline too close to a cut");
      const long double next = std::min(until, *first);
      // Each old rate integrates only to the next marked event or the cut.
      // Waiting clocks keep their residual optical depth under the new rates.
      for (std::size_t j = 0; j < particles.size(); ++j)
        particles[j].depth -= totals[j] * (next - time);
      time = next;
      if (time == until) break;
      Check(stepIndex == 2 && (!trace.events.empty() || i == 2), "X1 first event is not RB in step three");
      for (std::size_t j = 0; j < particles.size(); ++j)
        if (j != i && std::isfinite(deadlines[j]))
          Check(!near(time, deadlines[j]), "X1 event deadlines too close");
      auto& p = particles[i];
      X1Event event{};
      event.key = i + 1;
      event.index = p.index;
      event.timeS = time;
      event.cell = cell(i);
      event.uniform = draw(seed, event.key, event.index)[1];
      Check(event.uniform > 0 && event.uniform < 1, "invalid X1 mark uniform");
      long double prefix = 0;
      for (std::size_t mark = 0; mark < table[i].size(); ++mark) {
        prefix += table[i][mark].perS;
        event.boundaries[mark + 1] = prefix / totals[i];
        Check(!near(event.uniform, event.boundaries[mark + 1]), "X1 uniform too close to a mark boundary");
      }
      event.mark = static_cast<std::size_t>(std::upper_bound(event.boundaries.begin(),
          event.boundaries.end(), event.uniform) - event.boundaries.begin() - 1);
      Check(event.mark < table[i].size(), "X1 uniform did not select a mark");
      event.branchSlot = event.mark / 2;
      event.component = 2 * event.branchSlot + 1; // both X1 resonances have positive proton pitch
      event.bin = 0;
      const auto target = table[i][event.mark];
      p.phase = target.target;
      cells[event.cell][event.branchSlot].magneticJ = target.magneticAfterJ;
      const double wait = draw(seed, event.key, ++p.index)[0];
      Check(wait > 0 && wait < 1, "invalid X1 waiting uniform");
      p.depth = event.newDepth = -std::log(wait);
      // The fixture has one bin per branch. For each resident in the
      // changed cell the evaluator supplies all four post-event rates.
      for (std::size_t j = 0; j < particles.size(); ++j) {
        if (cell(j) == event.cell) {
          const bool read = table[j][2 * event.branchSlot].perS > 0 || table[j][2 * event.branchSlot + 1].perS > 0;
          if (j != i && read) event.waitingKeys.push_back(j + 1);
          table[j] = rates(j);
        }
        for (std::size_t mark = 0; mark < table[j].size(); ++mark)
          event.ratesByKey[j][mark] = table[j][mark].perS;
        event.totalByKey[j] = totalRate(table[j]);
      }
      for (std::size_t c = 0; c < cells.size(); ++c)
        for (std::size_t b = 0; b < cells[c].size(); ++b)
          event.magneticJ[c][b] = cells[c][b].magneticJ;
      trace.events.push_back(event);
    }
    for (auto& p : particles) drift(p);
    if (stepIndex < 2) advect();
  }
  Check(!trace.events.empty(), "X1 candidate had no staged collision");
  trace.m2PositionOverL = particles[3].sOverL;
  Check(trace.m2PositionOverL > 2, "X1 M2 missed the outer cap");
  for (std::size_t i = 0; i < particles.size(); ++i) trace.residualByKey[i] = particles[i].depth;
  return trace;
}

Trial Simulate(Fixture kind, std::size_t n, unsigned cuts, double step,
               std::uint64_t seed, std::uint64_t replica, bool stale, bool startBackground,
               bool recordEnergyChange) {
  const bool f2 = kind == Fixture::F2, p1 = kind == Fixture::P1, pair = kind == Fixture::G4Pair;
  Check(n > 0 && n <= 1024 && cuts > 0 && step > 0 && step <= 1.0 / 32 &&
        (f2 || p1 || n == (pair ? 2U : 1U)), "invalid simulator fixture");
  const auto s = MakeSetup(kind, n, step);
  const Random random{seed, replica};
  const double centre = Energy(s.source);
  Trial trial{};
  std::vector<Momentum> particles(n, s.source);
  if (pair) particles[1] = Source(0.5);
  if (f2 || p1) for (std::size_t i = 0; i < n; ++i) particles[i] = Draw(s, random, i, trial);
  const auto initialPhases = recordEnergyChange ? particles : std::vector<Momentum>{};
  const auto initial = MeanVariance(particles, centre);
  std::vector<Reader> geometry(n);
  std::array<RateTree, 2> trees{{RateTree(n), RateTree(n)}};
  std::array<std::vector<Pair>, 2> fallback{{std::vector<Pair>(n), std::vector<Pair>(n)}};
  Pair wave = s.initial;
  const auto drawDepth = [&] { return -std::log(random.Uniform(UINT64_MAX, trial.events, 1)); };
  double depth = drawDepth();
  const double dt = s.horizon / cuts;
  for (unsigned cut = 0; cut < (f2 ? 2 * cuts : cuts); ++cut) {
    Compress(particles, wave, s.expansion * dt / 2, p1);
    const auto b = At(s.expansion * dt * (cut + (startBackground ? 0 : 0.5)));
    const double gamma = 1 / std::sqrt(1 - b.va * b.va / C2);
    const double a0 = Pi * Mu0 * Q * Q / (b.volume * (s.bin.hi - s.bin.lo));
    const auto prepare = [&](std::size_t i, std::size_t pinnedBranch, double pinned) {
      const double e = Energy(particles[i]);
      for (std::size_t k = 0; k < 2; ++k) {
        const double u = k == 0 ? b.va : -b.va;
        const auto old = geometry[i].g[k].orbit;
        // Preserve the firing orbit, including its canonical edge pitch.
        // Rebuild the other branch from the accepted plasma-frame momenta.
        geometry[i].g[k] = Prepare(k == pinnedBranch ? old : ToWave(particles[i], e, u, gamma, b.magnetic),
                                   e, gamma, a0, s.bin, s.weight, step, k == pinnedBranch ? pinned : 0);
        trees[k].Update(i, geometry[i].g[k]);
      }
    };
    // F2 has one frozen collision environment. Its diagnostic checkpoint
    // at T neither changes geometry nor rebuilds the pinned firing orbits.
    if (!f2 || cut == 0) {
      for (std::size_t i = 0; i < n; ++i) prepare(i, 2, 0);
    }
    double remaining = dt;
    while (remaining > 0) {
      Pair total{};
      std::array<bool, 2> recalculate{};
      for (std::size_t k = 0; k < 2; ++k) {
        const auto root = trees[k].Root();
        // A single reader nearer the root changes the mark geometry for
        // that bin. Recompute every rate while the guard is active.
        recalculate[k] = !stale && wave[k] > 0 && wave[k] <= root.cost * (1 + std::ldexp(1.0, -40));
        if (recalculate[k]) {
          for (std::size_t i = 0; i < n; ++i) {
            fallback[k][i] = ActualRates(geometry[i].g[k], wave[k], false);
            total[k] += fallback[k][i][0] + fallback[k][i][1];
          }
          trial.fallback += n;
        } else {
          total[k] = wave[k] * root.rate;
        }
      }
      const double rate = total[0] + total[1];
      Check(std::isfinite(rate) && rate >= 0, "invalid total simulator rate");
      if (rate == 0 || depth >= remaining * rate) {
        depth -= remaining * rate;
        break;
      }
      // The superposition of the independent exponential hazards has rate
      // sum_i Q_i. Its mark is proportional to the current rate. Carry the
      // total residual hazard across half-open cuts; it has the same law by
      // memorylessness without reproducing the engine's clock algorithm.
      remaining -= depth / rate;
      const std::size_t k = random.Uniform(UINT64_MAX, trial.events, 2) * rate < total[0] ? 0 : 1;
      const double fraction = random.Uniform(UINT64_MAX, trial.events, 3);
      std::size_t i = 0;
      if (recalculate[k]) {
        double target = fraction * total[k];
        for (; i + 1 < n; ++i) {
          const double sum = fallback[k][i][0] + fallback[k][i][1];
          if (target < sum) break;
          target -= sum;
        }
      } else {
        i = trees[k].Select(fraction * trees[k].Root().rate);
      }
      Check(i < n, "simulator selected an empty reader");
      const auto& g = geometry[i].g[k];
      const auto q = recalculate[k] ? fallback[k][i] : g.perJ;
      Check(q[0] + q[1] > 0, "simulator selected a zero-rate reader");
      const std::size_t dir = random.Uniform(UINT64_MAX, trial.events, 4) * (q[0] + q[1]) < q[0] ? 0 : 1;
      const double u = k == 0 ? b.va : -b.va;
      const auto transfer = Target(g, wave[k], step, u, gamma, dir);
      particles[i] = transfer.phase;
      wave[k] = transfer.magneticAfterJ;
      trial.depletions += transfer.depleted;
      prepare(i, k, transfer.pitch);
      ++trial.events;
      trial.plusEvents += k == 0;
      // An exact tree puts the first excess event into its overflow sink.
      // Stop there for the same classification and avoid extending the
      // controlled tree fixtures beyond their declared phase domain.
      if (!f2 && !p1 && trial.events > (pair ? 4U : 6U)) return trial;
      depth = drawDepth();
    }
    Compress(particles, wave, s.expansion * dt / 2, p1);
    if (cut + 1 == cuts || cut + 1 == 2 * cuts) {
      const auto result = MeanVariance(particles, centre);
      const Pair ratios{{wave[0] / s.initial[0], wave[1] / s.initial[1]}};
      if (cut + 1 == cuts) {
        trial.waveT = ratios;
        trial.deltaVarianceT = result[1] - initial[1];
      } else {
        trial.wave2T = ratios;
        trial.deltaVariance2T = result[1] - initial[1];
      }
      trial.meanEnergyJ = result[0];
      if (recordEnergyChange)
        trial.deltaMeanJ[cut + 1 == cuts ? 0 : 1] = MeanEnergyChange(initialPhases, particles);
    }
  }
  return trial;
}

std::array<double, 2> CheckDepletionLimit() {
  constexpr double h = 1.0 / 32;
  const auto s = MakeSetup(Fixture::G4Depletion, 1, h);
  const double gamma = 1 / std::sqrt(1 - VA * VA / C2);
  const double a0 = Pi * Mu0 * Q * Q / (V0 * (s.bin.hi - s.bin.lo));
  Pair error{};
  for (std::size_t k = 0; k < 2; ++k) {
    const auto g = Prepare(s.orbits[k], Energy(s.source), gamma, a0, s.bin, s.weight, h, 0);
    const std::size_t dir = k == 0 ? 1 : 0;
    const double a = std::abs(g.magneticSlope);
    const auto q = ActualRates(g, a * h * 1e-6, false);
    const auto zero = ActualRates(g, 0, false);
    Check(zero[0] == 0 && zero[1] == 0, "empty simulated wave bin has nonzero rate");
    const double limit = g.d * a * (2 / h + (k == 0 ? g.beta : -g.beta));
    error[k] = std::abs(q[dir] / limit - 1);
  }
  return error;
}

} // namespace A5Simulator
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
