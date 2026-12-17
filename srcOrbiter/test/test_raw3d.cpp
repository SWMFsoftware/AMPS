// Independent moment and limit checks for the 3D-RAW microscopic sampler.
// Build from the AMPS root with c++ -std=c++17 -O2 -Wall -Wextra -Werror
// -pedantic -Isrc/models/surface srcOrbiter/test/test_raw3d.cpp -o /tmp/test_raw3d
#include "SurfaceRaw3D.h"

#include <cstdlib>
#include <iostream>
#include <random>

namespace {
using Surface::Raw3D::Parameters;
using Surface::Raw3D::Status;
using Surface::Raw3D::Vector;

constexpr double AtomicMass = 1.66053906660e-27; // kg
constexpr double OxygenMass = 15.999 * AtomicMass; // kg
constexpr double WallT = 373.15; // K, Jorge et al., Section 3.1
constexpr double ThermalVariance = Surface::Raw3D::Boltzmann * WallT / OxygenMass;

class Random {
  std::mt19937_64 engine{615944213};
public:
  double operator()() {
    // Midpoints of the 52-bit grid keep both endpoints open.
    return (static_cast<double>(engine() >> 12) + 0.5) * 0x1p-52;
  }
};

void Require(bool result, const char* name) {
  if (!result) {
    std::cerr << "FAIL " << name << '\n';
    std::exit(EXIT_FAILURE);
  }
}

void Within(double value, double expected, double tolerance, const char* name) {
  if (!(std::abs(value - expected) <= tolerance)) {
    std::cerr << "FAIL " << name << " observed " << value << " expected " << expected
              << " tolerance " << tolerance << '\n';
    std::exit(EXIT_FAILURE);
  }
}

struct Moments {
  double sum = 0.0;
  double squares = 0.0;
  int count = 0;
  void Add(double x) {
    sum += x;
    squares += x * x;
    ++count;
  }
  void Check(double expected, const char* name) const {
    // Six standard errors plus a small numerical integration allowance.
    const double mean = sum / count;
    const double var = (squares - sum * mean) / (count - 1);
    Within(mean, expected, 6.0 * std::sqrt(var / count) + 2e-6, name);
  }
};

Parameters Make(double A, double B, double alpha, double well_kj_mol) {
  Parameters p;
  Require(Surface::Raw3D::MakeParameters(A, B, alpha, well_kj_mol, p), "resolve parameters");
  return p;
}

void CheckSlopes(Random& rng) {
  // Normal incidence illuminates all local slope directions with equal
  // weighting. Projectile direction therefore leaves the Gaussian intact.
  for (double B : {0.6, 1.0, 1.2}) {
    const double A = 0.8;
    const Parameters p = Make(A, B, 0.0, 0.0);
    Moments magnitude, x_variance, y_variance;
    const double r = std::pow(B, 1.5);
    for (int i = 0; i < 50000; ++i) {
      Vector n{};
      Require(Surface::Raw3D::Detail::SampleCollisionNormal({0.0, 0.0, -1.0}, p, rng, n),
          "normal-incidence microscopic normal");
      const double sx = n[0] / n[2];
      const double sy = n[1] / n[2];
      magnitude.Add(std::hypot(sx, sy));
      x_variance.Add(sx * sx);
      y_variance.Add(sy * sy / (r * r));
    }
    magnitude.Check(A, "Jorge A = mean slope magnitude");
    // Independent quadrature of E[sqrt(cos^2(phi)+r^2*sin^2(phi))].
    // Derive sigma_x without the elliptic integral used by production.
    double angular_integral = 0.0;
    const int points = 10000;
    for (int i = 0; i < points; ++i) {
      const double phi = (i + 0.5) / points * Surface::Raw3D::PiValue / 2.0;
      angular_integral += std::hypot(std::cos(phi), r * std::sin(phi)) / points;
    }
    const double sigma_x = A / (std::sqrt(Surface::Raw3D::PiValue / 2.0) * angular_integral);
    x_variance.Check(sigma_x * sigma_x, "Jorge x slope second moment");
    y_variance.Check(sigma_x * sigma_x, "Jorge B gives the y/x standard deviation ratio");
  }
}

void CheckFluxWeight(Random& rng) {
  const Parameters p = Make(0.65, 0.6, 0.78, 45.0);
  // Test grazing incidence and both directions of macroscopic normal
  // motion. Positive v_z only occurs after a microscopic reflection.
  for (double vz : {-1.0, 0.0, 0.2, 1.5}) {
    const Vector v = {1.5, 0.0, vz};
    double flux = 0.0;
    double first = 0.0;
    double second = 0.0;
    constexpr int Points = 200000;
    // Independently integrate the projected Gaussian over x slopes.
    // The constant Gaussian normalization cancels in the ratios.
    for (int i = 0; i < Points; ++i) {
      const double z = -14.0 + 28.0 * (i + 0.5) / Points;
      const double sx = z * p.slope_std_x;
      const double weight = std::max(0.0, -vz - v[0] * sx) * std::exp(-z * z / 2.0);
      flux += weight;
      first += sx * weight;
      second += sx * sx * weight;
    }
    Moments mean_x, mean_x2, mean_y;
    for (int i = 0; i < 50000; ++i) {
      Vector n{};
      Require(Surface::Raw3D::Detail::SampleCollisionNormal(v, p, rng, n),
          "illuminated microscopic normal");
      Require(v[0] * n[0] + v[2] * n[2] < 0.0, "microscopic incident hemisphere");
      const double sx = n[0] / n[2];
      mean_x.Add(sx);
      mean_x2.Add(sx * sx);
      mean_y.Add(n[1] / n[2]);
    }
    mean_x.Check(first / flux, "flux-weighted slope mean");
    mean_x2.Check(second / flux, "flux-weighted slope second moment");
    mean_y.Check(0.0, "orthogonal slope mean");
    if (vz > 0.0) {
      const double extra_flux = flux * (28.0 / Points) / std::sqrt(2.0 * Surface::Raw3D::PiValue);
      // Positive minus negative projected flux equals v_z. Thus the
      // outward partial first moment is v_z plus the integrated extra flux.
      Within(Surface::Raw3D::Detail::AvoidRecollision(v, p),
          vz / (vz + extra_flux), 2e-8, "probability of reaching well boundary");
    }
  }
}

void CheckSmoothLimit(Random& rng) {
  const Vector incident = {400.0, -90.0, -35.0};
  const auto specular = Surface::Raw3D::ScatterInMaterialFrame(
      incident, Make(0.0, 1.0, 0.0, 45.0), OxygenMass, WallT, 1, rng);
  Require(specular.status == Status::Escaped && specular.collisions == 1 &&
      specular.well_reflections == 0, "specular smooth result");
  Within(specular.velocity[0], incident[0], 0.0, "smooth tangential x");
  Within(specular.velocity[1], incident[1], 0.0, "smooth tangential y");
  Within(specular.velocity[2], -incident[2], 2e-11, "conservative entry and exit well steps");

  // For a smooth local CL wall with full normal accommodation, sampled
  // normal energies inside the well are exponentially distributed. The
  // probability of a single-event escape is exp(-W/kT). Conditional on
  // escape, the outside energy is again exponential by memorylessness.
  const double kT_in_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 1.0, 2.0 * kT_in_kj_mol);
  Moments single_escape, normal_energy;
  for (int i = 0; i < 300000; ++i) {
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 1, rng);
    if (r.status == Status::Escaped) {
      Require(r.well_reflections == 0 && r.velocity[2] > 0.0, "well escape status");
      normal_energy.Add(r.velocity[2] * r.velocity[2] / (2.0 * ThermalVariance));
      single_escape.Add(1.0);
    } else {
      Require(r.status == Status::CollisionLimit && r.well_reflections == 1,
          "well limit is reported without a replacement velocity");
      single_escape.Add(0.0);
    }
  }
  single_escape.Check(std::exp(-2.0), "smooth-wall escape probability");
  normal_energy.Check(1.0, "smooth-wall conditional normal energy after escape");
}

void CheckEquilibrium(Random& rng, const Parameters& p, bool elastic) {
  Moments x, y, z_square, x_square, y_square, polar, speed_square;
  std::size_t multiple = 0;
  const double sigma = std::sqrt(ThermalVariance);
  for (int i = 0; i < 180000; ++i) {
    // Sample a Maxwellian incident flux using an independent Box-Muller
    // representation for the tangent pair and an exponential normal energy.
    const double tangent_speed = sigma * std::sqrt(-2.0 * std::log(rng()));
    const double azimuth = 2.0 * Surface::Raw3D::PiValue * rng();
    const Vector incident = {tangent_speed * std::cos(azimuth), tangent_speed * std::sin(azimuth),
        -sigma * std::sqrt(-2.0 * std::log(rng()))};
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 5000, rng);
    if (r.status != Status::Escaped || !(r.velocity[2] > 0.0)) {
      std::cerr << "Equilibrium trajectory " << i << " status=" << static_cast<int>(r.status)
                << " initial=(" << incident[0] << ',' << incident[1] << ',' << incident[2] << ")"
                << " collisions=" << r.collisions << " returns=" << r.well_reflections << '\n';
      Require(false, "equilibrium trajectory escapes");
    }
    const auto& v = r.velocity;
    const double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    multiple += r.collisions > 1;
    if (elastic) {
      const double vi2 = tangent_speed * tangent_speed + incident[2] * incident[2];
      Within(v2, vi2, 4e-12 * vi2, "elastic microscopic chain energy");
    }
    x.Add(v[0] / sigma);
    y.Add(v[1] / sigma);
    z_square.Add(v[2] * v[2] / ThermalVariance);
    x_square.Add(v[0] * v[0] / ThermalVariance);
    y_square.Add(v[1] * v[1] / ThermalVariance);
    polar.Add(v[2] / std::sqrt(v2));
    speed_square.Add(v2 / ThermalVariance);
  }
  Require(multiple > 0, "equilibrium test exercises microscopic recollisions");
  x.Check(0.0, "equilibrium tangential x mean");
  y.Check(0.0, "equilibrium tangential y mean");
  z_square.Check(2.0, "equilibrium normal second moment");
  x_square.Check(1.0, "equilibrium tangential x second moment");
  y_square.Check(1.0, "equilibrium tangential y second moment");
  polar.Check(2.0 / 3.0, "Jorge Fig. 12 equilibrium mean polar cosine");
  speed_square.Check(4.0, "equilibrium total reflected energy");
}

void CheckRotation(Random& rng) {
  const Parameters p = Make(0.6, 0.5, 0.78, 4.0);
  const Parameters rotated = Make(0.6, 2.0, 0.78, 4.0);
  const Vector incident = {300.0, -150.0, -800.0};
  const Vector rotated_incident = {-incident[1], incident[0], incident[2]};
  for (int i = 0; i < 1000; ++i) {
    // A 90 degree azimuthal rotation exchanges the two Gaussian scales.
    // With identical draws it rotates the whole microscopic trajectory.
    Random rotated_rng = rng;
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 5000, rng);
    const auto rotated_r = Surface::Raw3D::ScatterInMaterialFrame(
        rotated_incident, rotated, OxygenMass, WallT, 5000, rotated_rng);
    Require(r.status == Status::Escaped && rotated_r.status == Status::Escaped &&
        r.collisions == rotated_r.collisions && r.well_reflections == rotated_r.well_reflections,
        "rotation preserves event counts");
    Within(rotated_r.velocity[0], -r.velocity[1], 1e-9, "rotation changes tangent x");
    Within(rotated_r.velocity[1], r.velocity[0], 1e-9, "rotation changes tangent y");
    Within(rotated_r.velocity[2], r.velocity[2], 1e-9, "rotation preserves normal velocity");
  }
}
}  // namespace

int main() {
  Random rng;
  Parameters invalid;
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.0, 0.2, 45.0, invalid), "reject empty anisotropy");
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.6, 1.1, 45.0, invalid), "reject invalid alpha");
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.6, 0.2, -1.0, invalid), "reject repulsive well");
  const Parameters p = Make(0.6, 0.5, 0.0, 0.0);
  const auto bad = Surface::Raw3D::ScatterInMaterialFrame(
      {0.0, 0.0, 400.0}, p, OxygenMass, WallT, 1, rng);
  Require(bad.status == Status::InvalidInput, "reject outward initial velocity");
  CheckSlopes(rng);
  CheckFluxWeight(rng);
  CheckSmoothLimit(rng);
  CheckEquilibrium(rng, p, true);
  CheckEquilibrium(rng, Make(0.6, 1.2, 0.82, 5.0), false);
  CheckRotation(rng);
  std::cout << "PASS 3D-RAW slope, projected flux, potential step, equilibrium and material rotation checks\n";
}
