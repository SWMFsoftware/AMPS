#include "sep_finite_wave_a5_simulator.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace S = SEP::Validation::FiniteWaveEnergy::A5Simulator;

namespace {

std::uint64_t Mix(std::uint64_t x) {
  x += UINT64_C(0x9e3779b97f4a7c15);
  x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
  return x ^ (x >> 31);
}

std::array<double, 2> Draw(std::uint64_t seed, std::uint64_t key, std::uint64_t event) {
  // Recompute the specified binary64 input stream without linking engine
  // code. Ordered fields and endpoint rejection are part of the X1 input.
  const std::array<std::uint64_t, 4> fields{{seed, key, UINT64_C(0x4657454134), event}};
  auto state = Mix(UINT64_C(0x534550524e474b59));
  for (std::size_t i = 0; i < fields.size(); ++i)
    state = Mix(state ^ Mix(i + 1) ^ Mix(fields[i]));
  std::array<double, 2> result;
  for (double& u : result) {
    std::uint64_t mantissa;
    do {
      state += UINT64_C(0x9e3779b97f4a7c15);
      mantissa = Mix(state) >> 11;
    } while (mantissa == 0);
    u = std::ldexp(static_cast<double>(mantissa), -53);
  }
  return result;
}

void Check(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

// Export individual public observables. The independent 256-bit comparison
// must see all four mark rates after every firing, even when two transfers
// cancel and the final bin energy returns to its pre-event value. Keep all
// binary64 digits so writing the receipt cannot mask a roundoff discrepancy.
void WriteTrace(std::ostream& out, std::uint64_t seed, const S::X1Sequence& trace) {
  const auto record = [&](const std::string& path, double value) {
    out << seed << ',' << path << ',' << value << '\n';
  };
  for (std::size_t i = 0; i < trace.initialPhases.size(); ++i) {
    const std::string path = "input/phase/" + std::to_string(i + 1) + "/";
    record(path + "parallel", trace.initialPhases[i].parallel);
    record(path + "perpendicular", trace.initialPhases[i].perpendicular);
  }
  for (std::size_t cell = 0; cell < trace.initialSpectra.size(); ++cell) {
    for (std::size_t branch = 0; branch < trace.initialSpectra[cell].size(); ++branch) {
      const auto& bin = trace.initialSpectra[cell][branch];
      const std::string path = "input/spectrum/" + std::to_string(cell) + "/" +
                               std::to_string(branch) + "/";
      record(path + "k_lo", bin.kLow);
      record(path + "k_hi", bin.kHigh);
      record(path + "magnetic_J", bin.magneticJ);
    }
  }
  record("count", trace.events.size());
  for (std::size_t n = 0; n < trace.events.size(); ++n) {
    const auto& e = trace.events[n];
    const std::string prefix = "event/" + std::to_string(n) + "/";
    record(prefix + "key", e.key);
    record(prefix + "index", e.index);
    record(prefix + "mark", e.mark);
    record(prefix + "cell", e.cell);
    record(prefix + "component", e.component);
    record(prefix + "bin", e.bin);
    record(prefix + "time_s", e.timeS);
    record(prefix + "uniform", e.uniform);
    record(prefix + "new_depth", e.newDepth);
    for (std::size_t k = 0; k < e.boundaries.size(); ++k)
      record(prefix + "cdf/" + std::to_string(k), e.boundaries[k]);
    for (std::size_t i = 0; i < e.magneticJ.size(); ++i)
      for (std::size_t j = 0; j < e.magneticJ[i].size(); ++j)
        record(prefix + "magnetic_J/" + std::to_string(i) + "/" + std::to_string(j),
               e.magneticJ[i][j]);
    record(prefix + "waiting/count", e.waitingKeys.size());
    for (std::size_t j = 0; j < e.waitingKeys.size(); ++j)
      record(prefix + "waiting/" + std::to_string(j), e.waitingKeys[j]);
    for (std::size_t j = 0; j < e.ratesByKey.size(); ++j) {
      const std::string reader = prefix + "reader/" + std::to_string(j + 1) + "/";
      record(reader + "rate_per_s", e.totalByKey[j]);
      for (std::size_t k = 0; k < e.ratesByKey[j].size(); ++k)
        record(reader + std::to_string(k), e.ratesByKey[j][k]);
    }
  }
  for (std::size_t j = 0; j < trace.residualByKey.size(); ++j)
    record("depth/" + std::to_string(j + 1), trace.residualByKey[j]);
  record("m2_position_over_L", trace.m2PositionOverL);
}

} // namespace

int main(int argc, char** argv) {
  try {
    Check(argc <= 3, "usage: x1 [trace.csv [effective-seed-in-decimal]]");
    // The documented seed-64 sensitivity witness contains opposite plus
    // marks. An incorrect rate after either event changes the waiting depth,
    // although the second debit cancels the first.
    const auto a = S::ReplayX1(64, Draw);
    Check(a.events.size() == 2, "seed 64 event count");
    Check(a.events[0].key == 3 && a.events[0].index == 0 && a.events[0].mark == 0 &&
          a.events[1].key == 3 && a.events[1].index == 1 && a.events[1].mark == 1,
          "seed 64 event order, key and mark");
    Check(std::abs(a.events[0].timeS - 4.992526962) < 5.1e-10 &&
          std::abs(a.events[1].timeS - 5.320020353) < 5.1e-10, "seed 64 event times");
    Check(a.events[0].waitingKeys == std::vector<std::uint64_t>({1, 4}) &&
          a.events[1].waitingKeys == a.events[0].waitingKeys, "seed 64 waiting readers");
    Check(std::abs(a.events[0].totalByKey[0] - 0.0914465848) < 5.1e-11 &&
          std::abs(a.events[1].totalByKey[0] - 0.0868117037) < 5.1e-11,
          "seed 64 immediate post-event rates");
    Check(std::abs(a.residualByKey[0] - 0.511091662) < 5.1e-10 &&
          std::abs(a.m2PositionOverL - 2.1) < 1e-14, "seed 64 terminal depth and rejection position");

    const auto b = S::ReplayX1(0, Draw);
    Check(!b.events.empty() && b.events[0].timeS == a.events[0].timeS &&
          b.events[0].uniform != a.events[0].uniform, "alternate seed uses its own mark uniform");
    Check(b.events[0].mark != a.events[0].mark && b.residualByKey[0] != a.residualByKey[0],
          "alternate-seed reference reused the seed-64 mark or depth");

    // The bound in §5.9 is a fixture precondition. Deliberately feed the
    // first exact boundary to verify it is rejected before choosing a mark.
    bool rejected = false;
    try {
      S::ReplayX1(64, [&a](std::uint64_t, std::uint64_t, std::uint64_t) {
        return std::array<double, 2>{{0.5, a.events[0].boundaries[1]}};
      });
    } catch (const std::runtime_error& e) {
      rejected = std::string(e.what()) == "X1 uniform too close to a mark boundary";
    }
    Check(rejected, "X1 accepted an ambiguous mark");
    if (argc >= 2) {
      std::ofstream out(argv[1]);
      out << "seed,coordinate,value\n"
          << std::setprecision(std::numeric_limits<double>::max_digits10);
      if (argc == 3) {
        // FWE31 runs ReplayX1 at the caller's full 64-bit effective seed.
        // Preserve it as a decimal integer in the trace, never as a double
        // (which would discard integer positions above 2^53).
        const std::string arg = argv[2];
        Check(!arg.empty() && arg.find_first_not_of("0123456789") == std::string::npos,
              "expected an unsigned decimal effective seed");
        const std::uint64_t seed = std::stoull(arg);
        WriteTrace(out, seed, S::ReplayX1(seed, Draw));
      } else {
        WriteTrace(out, 64, a);
        // Include the entire fixed key interval rather than selecting an
        // observed event sequence. Its first events exercise both signs of
        // the magnetic payment on both propagation branches.
        std::array<bool, 4> firstMarks{};
        for (unsigned seed = 0; seed < 8; ++seed) {
          const auto trace = seed == 0 ? b : S::ReplayX1(seed, Draw);
          Check(!trace.events.empty(), "X1 trace has no first event");
          firstMarks[trace.events.front().mark] = true;
          WriteTrace(out, seed, trace);
        }
        for (bool covered : firstMarks) Check(covered, "X1 trace lacks a first mark");
      }
      out.close();
      Check(bool(out), "could not write X1 trace");
    }
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
  std::cout << "A5.7 X1 standalone replay PASS\n";
}
