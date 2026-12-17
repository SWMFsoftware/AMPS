#include "planar_mhd.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace M = SEP::Bastille::PlanarMhd;
using M::State;
using M::Primitive;
using V3 = std::array<double, 3>;

// These SI scales set floating-point magnitudes, independent of the event.
// In the dimensionless oracle magnetic pressure is |b|²/2 because
// B_unit² = mu0 * rho_unit * velocity_unit².
constexpr double kRho = 1e-17;
constexpr double kVelocity = 1e6;
constexpr double kPressure = kRho * kVelocity * kVelocity;
constexpr double kLength = 1e9;
constexpr double kEnd = 0.18 * kLength / kVelocity;
constexpr double kInitialJump = 0.7 * kLength;
constexpr double kGamma = 5. / 3.;
const double kField = std::sqrt(M::kMu0 * kPressure);

struct Exact {
  Primitive left;
  Primitive right;
  double bnT;
  double speedMPerS;
};

void Require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

Primitive Scaled(double density, double pressure, const V3& velocity, double by, double bz) {
  return {density * kRho, pressure * kPressure,
          {velocity[0] * kVelocity, velocity[1] * kVelocity, velocity[2] * kVelocity},
          {by * kField, bz * kField}};
}

Exact FastShock(double bn) {
  // The oracle uses primitive shock-rest-frame fluxes and eliminates five
  // jump equations algebraically. The finite-volume scheme never uses this
  // root or the analytic shock speed to compute a face flux.
  constexpr double upstreamPressure = 0.18;
  constexpr double speed = 2.6;
  constexpr double m = -speed; // upstream density = 1, incoming from the right
  constexpr double b1y = 0.8, b1z = 0.4, v1y = 0.1, v1z = -0.05;
  const auto enthalpyFlux = [&](double rho, double p, double u, double vy,
                                double vz, double by, double bz) {
    return m * (kGamma * p / ((kGamma - 1.) * rho) +
                0.5 * (u * u + vy * vy + vz * vz)) +
        u * (by * by + bz * bz) - bn * (vy * by + vz * bz);
  };
  const double upstreamEnergy = enthalpyFlux(1., upstreamPressure, m, v1y, v1z, b1y, b1z);
  const auto downstream = [&](double r, double& residual) {
    // Eliminate the tangential electric-field and momentum jumps at fixed
    // mass and normal magnetic flux. Both brackets lie below the pole
    // r = m²/bn², where normal downstream flow would be Alfvénic.
    const double amplification = (m * m - bn * bn) / (m * m / r - bn * bn);
    const double by = b1y * amplification, bz = b1z * amplification;
    const double vy = v1y + bn * (by - b1y) / m, vz = v1z + bn * (bz - b1z) / m;
    const double p = upstreamPressure + m * m * (1. - 1. / r) +
        0.5 * (b1y * b1y + b1z * b1z - by * by - bz * bz);
    residual = enthalpyFlux(r, p, m / r, vy, vz, by, bz) - upstreamEnergy;
    return Scaled(r, p, {speed + m / r, vy, vz}, by, bz);
  };
  double lo = 2.2, hi = 2.8, residual = 0.;
  downstream(lo, residual);
  Require(residual < 0., "wrong lower energy-flux bracket");
  downstream(hi, residual);
  Require(residual > 0., "wrong upper energy-flux bracket");
  for (int i = 0; i < 60; ++i) {
    const double mid = 0.5 * (lo + hi);
    downstream(mid, residual);
    if (residual < 0.) lo = mid;
    else hi = mid;
  }
  const auto left = downstream(0.5 * (lo + hi), residual);
  Require(std::abs(residual) < 1e-13 * std::abs(upstreamEnergy),
          "energy-flux root failed");
  Require(left.pressurePa > upstreamPressure * kPressure *
          std::pow(left.densityKgM3 / kRho, kGamma), "shock entropy must increase");
  // Compute the independent characteristic discriminant via the product of
  // magnetosonic eigenvalues. This verifies the selected compressive root:
  // superfast ahead, subfast and strictly super-Alfvénic behind.
  const auto fastNormalized = [bn](const Primitive& q) {
    const double rho = q.densityKgM3 / kRho;
    const double cs2 = kGamma * (q.pressurePa / kPressure) / rho;
    const double bt = std::hypot(q.tangentialFieldT[0], q.tangentialFieldT[1]) / kField;
    const double trace = cs2 + (bn * bn + bt * bt) / rho;
    return std::sqrt((trace + std::sqrt(trace * trace - 4. * cs2 * bn * bn / rho)) / 2.);
  };
  const auto right = Scaled(1., upstreamPressure, {0., v1y, v1z}, b1y, b1z);
  const double downstreamNormal = speed - left.velocityMPerS[0] / kVelocity;
  Require(speed > fastNormalized(right) && downstreamNormal < fastNormalized(left) &&
          downstreamNormal > std::abs(bn) / std::sqrt(left.densityKgM3 / kRho),
          "fixture is outside regular fast-shock ordering");
  return {left, right, bn * kField, speed * kVelocity};
}

Exact Contact() {
  // Uniform gas pressure, velocity and field permit a pure material
  // discontinuity. Its exact translation must produce zero shock work.
  constexpr V3 v = {0.55, 0.1, -0.05};
  return {Scaled(2.4, 0.18, v, 0.8, 0.4), Scaled(1., 0.18, v, 0.8, 0.4),
          0.57 * kField, v[0] * kVelocity};
}

State Mixed(double fraction, const State& left, const State& right) {
  State q{};
  for (std::size_t j = 0; j < q.size(); ++j)
    q[j] = fraction * left[j] + (1. - fraction) * right[j];
  return q;
}

struct Metrics {
  double profileError;
  double positionCells;
  double conservationResidual;
  double exactBoundaryError;
  double plateauError;
  double contactPressure;
  int steps;
};

State ConservedReference(const Primitive& q, double normal) {
  // Independent energy reconstruction in fixture units. This does not
  // call the tested state conversion to manufacture expected cell values.
  const double rho = q.densityKgM3 / kRho;
  V3 v = q.velocityMPerS;
  double v2 = 0.;
  for (auto& component : v) {
    component /= kVelocity;
    v2 += component * component;
  }
  const double magnitudeB = std::hypot(normal, std::hypot(q.tangentialFieldT[0],
                                                            q.tangentialFieldT[1])) / kField;
  const double energy = q.pressurePa / (kGamma - 1.) +
      0.5 * kPressure * (rho * v2 + magnitudeB * magnitudeB);
  return {q.densityKgM3, kRho * kVelocity * rho * v[0], kRho * kVelocity * rho * v[1],
          kRho * kVelocity * rho * v[2], q.tangentialFieldT[0], q.tangentialFieldT[1], energy};
}

Metrics Evolve(const Exact& exact, int count) {
  constexpr double length = 2. * kLength;
  const double dx = length / count;
  const State left = ConservedReference(exact.left, exact.bnT);
  const State right = ConservedReference(exact.right, exact.bnT);
  std::vector<State> initial;
  for (int i = 0; i < count; ++i)
    initial.push_back(Mixed(std::clamp(kInitialJump / dx - i, 0., 1.), left, right));
  M::Column solver(dx, exact.bnT, kGamma, std::move(initial), exact.left, exact.right);
  const int steps = solver.AdvanceTo(kEnd, 0.35);

  // Compare to integral cell averages of the exact traveling step in the
  // laboratory frame. The dimensional scales avoid division by zero when a
  // component has no jump, so this also detects spurious magnetic/flow waves.
  const State scales = {kRho, kRho * kVelocity, kRho * kVelocity, kRho * kVelocity,
                        kField, kField, kPressure};
  State ledgerScale{};
  std::array<long double, M::kStateSize> stableSum{}, stableInitialSum{};
  double error = 0., plateauError = 0., pressureDefect = 0.;
  const double jumpPosition = kInitialJump + exact.speedMPerS * kEnd;
  const double densityThreshold = 0.5 * (left[0] + right[0]);
  double previousDensity = left[0], numericalPosition = -1.;
  for (int i = 0; i < count; ++i) {
    const auto& q = solver.Cells()[i];
    const auto expected = Mixed(std::clamp(jumpPosition / dx - i, 0., 1.), left, right);
    const auto initialCell = Mixed(std::clamp(kInitialJump / dx - i, 0., 1.), left, right);
    const double center = (i + 0.5) * dx;
    for (std::size_t j = 0; j < q.size(); ++j) {
      const double delta = std::abs(q[j] - expected[j]) / scales[j];
      error += delta * dx / length;
      if (std::abs(center - jumpPosition) > 0.16 * kLength)
        plateauError = std::max(plateauError, delta);
      stableInitialSum[j] += static_cast<long double>(initialCell[j]) * dx;
      stableSum[j] += static_cast<long double>(q[j]) * dx;
      ledgerScale[j] += (std::abs(initialCell[j]) + std::abs(q[j])) * dx;
    }
    pressureDefect = std::max(pressureDefect,
        std::abs(M::Unpack(q, exact.bnT, kGamma).pressurePa - exact.right.pressurePa) / kPressure);
    if (previousDensity >= densityThreshold && q[0] < densityThreshold) {
      Require(numericalPosition < 0., "more than one density midpoint crossing");
      numericalPosition = center - dx + dx * (previousDensity - densityThreshold) /
          (previousDensity - q[0]);
    }
    previousDensity = q[0];
  }
  Require(numericalPosition > 0., "density midpoint crossing disappeared");
  double closure = 0.;
  double boundaryError = 0.;
  for (std::size_t j = 0; j < ledgerScale.size(); ++j) {
    const long double receipt = solver.NetBoundaryIntegral()[j];
    // Integrating the exact step over the fixed domain gives its boundary
    // receipt directly, even when the individual flux operands are large.
    const double exactReceipt = exact.speedMPerS * kEnd * (left[j] - right[j]);
    boundaryError = std::max(boundaryError,
        static_cast<double>(std::abs(receipt - exactReceipt) / (length * scales[j])));
    const long double referenceScale = ledgerScale[j] + std::abs(receipt);
    if (referenceScale > 0.)
      closure = std::max(closure,
          static_cast<double>(std::abs(stableSum[j] - stableInitialSum[j] - receipt) /
                              referenceScale));
  }
  return {error, std::abs(numericalPosition - jumpPosition) / dx, closure, boundaryError,
          plateauError, pressureDefect, steps};
}

bool Check(const std::string& id, const Exact& exact, bool contact, bool deep) {
  const auto start = std::chrono::steady_clock::now();
  // Freeze these tolerances before running this first-order method. A
  // travelling sharp wave is O(dx) in integral error once resolved. The
  // advected contact is O(sqrt(dx)) because the HLL flux diffuses it.
  const std::array<int, 3> resolutions = deep ? std::array<int, 3>{1600, 3200, 6400}
                                             : std::array<int, 3>{400, 800, 1600};
  std::array<Metrics, resolutions.size()> result{};
  std::cout << std::setprecision(17);
  for (std::size_t run = 0; run < resolutions.size(); ++run) {
    const Metrics q = result[run] = Evolve(exact, resolutions[run]);
    std::cout << "EVIDENCE " << id << ' ' << resolutions[run] << ' '
              << q.profileError << ' ' << q.positionCells << ' '
              << q.conservationResidual << ' ' << q.exactBoundaryError << ' ' << q.plateauError << ' '
              << q.contactPressure << ' ' << q.steps << '\n';
  }
  const auto& finest = result.back();
  const bool passed =
      std::all_of(result.begin(), result.end(), [](const Metrics& q) {
        return q.conservationResidual <= 3e-12 && q.positionCells <= 4. &&
            q.exactBoundaryError <= 3e-9;
      }) &&
      result[1].profileError < 0.95 * result[0].profileError &&
      finest.profileError < 0.95 * result[1].profileError &&
      finest.profileError < 0.025 &&
      (!contact || finest.contactPressure <= 5e-13);
  // A separate pointwise requirement protects consumers that read local
  // one-sided states. Retain the preliminary bound even when integral
  // convergence passes and still shows appreciable startup waves.
  const bool plateau = finest.plateauError < 0.015;
  const bool scored = passed && (!deep || plateau);
  std::cout << '[' << id << "] " << (scored ? "PASS" : "FAIL")
            << " reference_speed_m_s=" << exact.speedMPerS
            << " reference_compression=" << exact.left.densityKgM3 / exact.right.densityKgM3
            << " reference_pressure_ratio=" << exact.left.pressurePa / exact.right.pressurePa
            << " integral_gate=" << (passed ? "met" : "exceeded")
            << " plateau_probe=" << (plateau ? "met" : "exceeded")
            << " process_wall_s="
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
  return scored;
}

bool CheckRefusal() {
  const auto start = std::chrono::steady_clock::now();
  const auto q = Scaled(1.2, 0.31, {0.3, 0.2, -0.7}, -0.4, 0.6);
  const double bn = -0.3 * kField;
  const auto state = M::Pack(q, bn, kGamma);
  // Uniform fields with matching ghosts give exactly zero net update.
  // Check the negative path after an actual step so stale/corrupted clock,
  // field or ledger state would be detectable.
  M::Column column(0.1 * kLength, bn, kGamma, std::vector<State>(16, state), q, q);
  const int steps = column.AdvanceTo(kEnd, 0.35);
  const auto original = column.Cells();
  const auto ledger = column.NetBoundaryIntegral();
  const bool held = steps > 0 && original == std::vector<State>(16, state) &&
      std::all_of(ledger.begin(), ledger.end(), [](long double d) { return d == 0.; });
  bool oldTimeRejected = false, invalidStateRejected = false;
  try {
    column.AdvanceTo(0., 0.35);
  } catch (const std::invalid_argument&) {
    oldTimeRejected = true;
  }
  try {
    auto cold = state;
    cold[M::Energy] = 0.;
    M::Column rejected(0.1 * kLength, bn, kGamma, std::vector<State>(16, cold), q, q);
  } catch (const std::domain_error&) {
    invalidStateRejected = true;
  }
  const bool passed = held && oldTimeRejected && invalidStateRejected &&
      column.EpochS() == kEnd && column.Cells() == original && column.NetBoundaryIntegral() == ledger;
  std::cout << "[BDAY-PMHD04] " << (passed ? "PASS" : "FAIL") << " uniform_steps=" << steps
            << " old_time_rejected=" << oldTimeRejected
            << " invalid_state_rejected=" << invalidStateRejected << " process_wall_s="
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
  return passed;
}
} // namespace

int main(int argc, char** argv) {
  try {
    const bool deep = argc == 2 && std::string(argv[1]) == "--plateau-probe";
    if (argc != 1 && !deep)
      throw std::invalid_argument("usage: check_planar_mhd [--plateau-probe]");
    int failed = 0;
    failed += !Check("BDAY-PMHD01", FastShock(0.57), false, deep);
    failed += !Check("BDAY-PMHD02", FastShock(0.), false, deep);
    failed += !Check("BDAY-PMHD03", Contact(), true, deep);
    failed += !CheckRefusal();
    return failed ? 1 : 0;
  } catch (const std::exception& error) {
    std::cerr << "planar MHD verification error: " << error.what() << '\n';
    return 2;
  }
}
