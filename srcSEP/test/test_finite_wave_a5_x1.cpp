#include "sep_finite_wave_a5_simulator.h"

#include <cmath>
#include <iostream>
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

} // namespace

int main() {
  try {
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
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
  std::cout << "A5.7 X1 standalone replay PASS\n";
}
