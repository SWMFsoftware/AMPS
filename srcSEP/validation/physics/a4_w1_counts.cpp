// Independent occupation-count Gillespie solver for the W1 FWE22 oracle.
// This solves the declared discrete generator without the A4 scheduler,
// particle records, optical clocks, RC routines, or rounded wave storage.
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
constexpr unsigned Nodes = 17;
constexpr unsigned LeafBase = Nodes - 1;
constexpr unsigned Checkpoints = 3;
constexpr std::array<double, Checkpoints> Times{{5., 20., 80.}};

// A bijection of a replica key, after the caller assigns nonoverlapping
// key intervals to the scoring, sizing and qualification stages. The
// permutation spreads sequential keys over the standard MT19937-64 seed
// space, leaving the replica's stream independent of loop partitioning.
std::uint64_t PermuteSeed(std::uint64_t x) {
  x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
  return x ^ (x >> 31);
}

double OpenUniform(std::mt19937_64& rng) {
  // Take exact midpoints of 2^52 equal intervals, with neither endpoint.
  return std::ldexp(static_cast<double>(rng() >> 12) + 0.5, -52);
}

class Occupation {
 public:
  Occupation(unsigned particles, const double* up, const double* down)
      : n_(particles), active_(particles), quanta_(4 * static_cast<int>(particles)),
        up_(up), down_(down) {
    count_[8] = particles;
    update(8);
  }

  unsigned quanta() const { return static_cast<unsigned>(quanta_); }

  double holdingTime(std::mt19937_64& rng) const {
    if (active_ == 0 || quanta_ == 0) return INFINITY;
    // If q = 4N - sum_j (j-8)c_j is the integer reservoir, omega=q/N.
    // A move from node j has rate c_j (q/N) K_{j,+/-}; K is the
    // wave-energy factor scaled by a_tot h times one holding time.
    // Thus the total hazard is omega times the sum of node weights.
    const double hazard = (static_cast<double>(quanta_) / n_) * mass_[1];
    return -std::log(OpenUniform(rng)) / hazard;
  }

  bool jump(std::mt19937_64& rng) {
    // Conditional on a jump, the factor omega cancels. Select a node
    // from the cumulative weights c_j(K_+ + K_-), then use that same
    // residual coordinate to select a direction within the node.
    double mark = OpenUniform(rng) * mass_[1];
    unsigned position = 1;
    while (position < LeafBase) {
      position *= 2;
      if (mark >= mass_[position]) {
        mark -= mass_[position];
        ++position;
      }
    }
    const unsigned node = position - LeafBase;
    if (node == 0 || count_[node] == 0) return false;
    const int direction = mark < count_[node] * up_[node] ? 1 : -1;
    const unsigned destination = static_cast<unsigned>(static_cast<int>(node) + direction);
    --count_[node];
    ++count_[destination];
    quanta_ -= direction;
    if (quanta_ < 0 || quanta_ > static_cast<int>(12 * n_)) return false;
    update(node);
    if (destination == 0 || destination == Nodes - 1) {
      --active_;
    } else {
      update(destination);
    }
    return true;
  }

 private:
  unsigned n_, active_;
  int quanta_;
  const double *up_, *down_;
  std::array<unsigned, Nodes> count_{};
  std::array<double, 2 * LeafBase> mass_{};

  void update(unsigned node) {
    // Recompute parents from exact leaf counts, so updates do not
    // accumulate rate drift or leave a spurious active node after a stop.
    unsigned position = LeafBase + node;
    mass_[position] = count_[node] * (up_[node] + down_[node]);
    while (position > 1) {
      position /= 2;
      mass_[position] = mass_[2 * position] + mass_[2 * position + 1];
    }
  }
};
} // namespace

extern "C" int a4_w1_histogram(unsigned particles, std::uint64_t replicas, std::uint64_t key,
                                const double* plus, const double* minus, std::uint64_t* result) {
  // Each row is a histogram of q in 0..12N at a fixed physical checkpoint.
  // Exact integer accumulation yields a reproducible result for any team
  // size and supports every moment in the empirical Bernstein bound.
  if (particles == 0 || particles > 128 || replicas == 0) return 1;
  const unsigned bins = 12 * particles + 1;
  const unsigned cells = Checkpoints * bins;
  unsigned invalid = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(| : invalid)
#endif
  {
    std::vector<std::uint64_t> counts(cells, 0);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (std::uint64_t replica = 0; replica < replicas; ++replica) {
      std::mt19937_64 rng(PermuteSeed(key + replica));
      Occupation state(particles, plus, minus);
      double time = 0.;
      unsigned sample = 0;
      while (sample < Times.size()) {
        const double event = time + state.holdingTime(rng);
        // Observations do not reset the holding clock. The next scheduled
        // time can contribute the same pre-event state to several rows.
        while (sample < Times.size() && event > Times[sample]) {
          ++counts[sample * bins + state.quanta()];
          ++sample;
        }
        if (sample == Times.size()) break;
        if (!(event > time) || !state.jump(rng)) {
          invalid |= 1;
          break;
        }
        time = event;
      }
    }
#ifdef _OPENMP
#pragma omp critical
#endif
    {
      for (unsigned i = 0; i < cells; ++i) result[i] += counts[i];
    }
  }
  return invalid ? 2 : 0;
}
