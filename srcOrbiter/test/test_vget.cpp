// Standalone checks of the sampler used by the production VGET boundary.
// g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror test_vget.cpp -o test_vget
#include "../../src/models/surface/SurfaceVGET.h"

#include <array>
#include <cstdlib>
#include <iostream>
#include <random>

namespace {
constexpr double Pi = 3.1415926535897932384626433832795;
constexpr double kB = 1.380649e-23; // J/K, exact SI value
constexpr double AtomicMassUnit = 1.66053906892e-27; // kg
constexpr double MassAr = 39.948 * AtomicMassUnit;
constexpr int EventsPerAngle = 100000;

void Require(bool yes, const char* fail) {
  if (!yes) {
    std::cerr << "FAIL " << fail << '\n';
    std::exit(1);
  }
}

// Evaluate the energy loss expression as printed in Endo et al., Eq. (6).
// The production sampler instead uses the solution of the conservation
// quadratic. This checks the same physical branch by different algebra.
double ReferenceOutgoingFraction(double mu, double loss, double chi) {
  const double sinChiSquared = std::pow(std::sin(chi), 2);
  const double discriminant = 1 - mu * mu * sinChiSquared - loss * (mu + 1);
  return 1 - 2 * mu / std::pow(1 + mu, 2) *
    (1 + mu * sinChiSquared + loss * (mu + 1) / (2 * mu) -
     std::cos(chi) * std::sqrt(discriminant));
}

double EnergyRatio(const double* speed, double incident) {
  return (speed[0]*speed[0]+speed[1]*speed[1]+speed[2]*speed[2])/(incident*incident);
}
}

int main() {
  // Endo et al. Table 1 and Eqs. (6)–(7). 371 K is the midpoint of
  // the reported sample interval 368–374 K, used here for the analytic
  // thermal-flux comparison. This test does not compare with their TOF.
  const SurfaceVGET::Parameters p{0.3195, -0.0026, 0.44, 0.20, 0.0, 60.0};
  std::string reason;
  Require(SurfaceVGET::Check(p, &reason), "published parameters valid");
  const double thermalSpeed = std::sqrt(2 * kB * 371.0 / MassAr);

  for (auto invalid : {SurfaceVGET::Parameters{},
                       SurfaceVGET::Parameters{0.1, -0.01, 0.44, 0.2, 0, 60},
                       SurfaceVGET::Parameters{0.3, 0.0, 0.9, 0.2, 0, 60},
                       SurfaceVGET::Parameters{0.3, 0.0, 1.2, 0.1, 40, 80},
                       SurfaceVGET::Parameters{0.3, 0.0, 0.44, 0.2, 70, 60}}) {
    Require(!SurfaceVGET::Check(invalid, &reason) && !reason.empty(), "invalid fit rejection");
  }

  const double normal[] = {0.0, 0.0, 1.0};
  double outside[] = {7500.0, 0.0, -2000.0};
  int draws = 0;
  Require(!SurfaceVGET::Sample(outside, normal, p, thermalSpeed,
    [&draws]() { ++draws; return 0.9; }), "angle outside experiment");
  Require(draws == 0 && outside[0] == 7500 && outside[2] == -2000, "rejected particle unchanged");

  unsigned int tests = 0;
  std::mt19937_64 generator(41121);
  std::uniform_real_distribution<double> uniform(0, 1);
  const std::array<double, 4> angles{0, 30, 45, 60};
  const std::array<double, 4> speeds{7545, 6750, 7545, 6750};
  for (std::size_t j = 0; j < angles.size(); ++j) {
    const double theta = angles[j] * Pi / 180;
    const double gamma = 0.3195 - 0.0026 * angles[j];
    const double vIn = speeds[j];
    const double eRef = ReferenceOutgoingFraction(0.44, 0.20, Pi - 2*theta);

    // Rotate the unit normal away from the mesh coordinate axes.
    const double n[] = {0.36, 0.48, 0.80};
    const double tangent[] = {0.8, -0.6, 0.0};
    const double second[] = {0.48, 0.64, -0.60};
    double thermalE = 0, thermalNormal = 0, thermalTangent = 0, thermalCos2 = 0;
    int thermalCount = 0;
    for (int i = 0; i < EventsPerAngle; ++i) {
      double v[3], vInitial[3];
      for (int k = 0; k < 3; ++k)
        v[k] = vInitial[k] = vIn * (std::sin(theta)*tangent[k] - std::cos(theta)*n[k]);
      double branchDraw = 1;
      int calls = 0;
      auto rng = [&]() {
        const double value = uniform(generator);
        if (++calls == 1) branchDraw = value;
        return value;
      };
      Require(SurfaceVGET::Sample(v, n, p, thermalSpeed, rng), "beam collision accepted");
      const double vn = v[0]*n[0] + v[1]*n[1] + v[2]*n[2];
      Require(vn > 0, "outgoing hemisphere");
      const double ratio = EnergyRatio(v, vIn);
      if (branchDraw >= gamma) {
        Require(calls == 1, "one draw in impulsive branch");
        Require(std::abs(ratio - eRef) < 2e-14, "Eq. (6) outgoing energy");
        const double tangential = v[0]*tangent[0] + v[1]*tangent[1] + v[2]*tangent[2];
        const double outsidePlane = v[0]*second[0] + v[1]*second[1] + v[2]*second[2];
        Require(std::abs(tangential / vIn - std::sqrt(eRef)*std::sin(theta)) < 2e-14 &&
                std::abs(vn / vIn - std::sqrt(eRef)*std::cos(theta)) < 2e-14 &&
                std::abs(outsidePlane / vIn) < 2e-14, "specular direction");
        const double delta[] = {(vInitial[0] - v[0]) / vIn, (vInitial[1] - v[1]) / vIn,
                                (vInitial[2] - v[2]) / vIn};
        const double recoil = 0.44 * (delta[0]*delta[0]+delta[1]*delta[1]+delta[2]*delta[2]);
        Require(std::abs(1 - ratio - recoil - 0.20) < 2e-14, "two-body energy balance");
      } else {
        ++thermalCount;
        const double speed2 = ratio * vIn * vIn;
        thermalE += speed2 / (thermalSpeed * thermalSpeed);
        thermalNormal += vn / thermalSpeed;
        thermalTangent += (v[0]*tangent[0] + v[1]*tangent[1] + v[2]*tangent[2]) / thermalSpeed;
        thermalCos2 += vn * vn / speed2;
      }
      ++tests;
    }
    // Six standard errors at each known flux moment. The distribution of
    // squared speed is Gamma(2,1), while cos(theta)^2 is uniform in [0,1].
    const double nTD = thermalCount;
    Require(std::abs(nTD / EventsPerAngle - gamma) < 6 * std::sqrt(gamma*(1-gamma)/EventsPerAngle),
            "thermal desorption branch frequency");
    Require(std::abs(thermalE/nTD - 2) < 6 * std::sqrt(2/nTD), "thermal flux energy");
    Require(std::abs(thermalNormal/nTD - std::sqrt(Pi)/2) < 6 * std::sqrt((1-Pi/4)/nTD), "Rayleigh normal speed");
    Require(std::abs(thermalTangent/nTD) < 6 * std::sqrt(0.5/nTD), "zero mean tangential velocity");
    Require(std::abs(thermalCos2/nTD - 0.5) < 6 * std::sqrt(1/(12*nTD)), "cosine angular law");
    std::cout << angles[j] << " deg, reference outgoing impulsive E/Ei " << eRef
              << ", TD fraction " << nTD / EventsPerAngle << " (expected " << gamma << ")\n";
  }
  std::cout << "PASS VGET, " << tests << " sampled collisions and deterministic checks\n";
}
