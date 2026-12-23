// Apply detailed-balance diagnostics to the same 3D-RAW sampler used by
// the standalone beam studies. This is an equilibrium verifier, not an
// alternative roughness/interaction implementation or a beam fit.
#include "SurfaceRaw3D.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string_view>

namespace {
using Surface::Raw3D::Vector;
using Surface::Raw3D::Parameters;

constexpr auto kb = Surface::Raw3D::Boltzmann;
constexpr auto avogadro = Surface::Raw3D::Avogadro;
constexpr double temperature = 373.15; // K, the Figure 14 wall temperature
constexpr double oxygen_mass = .015999 / avogadro; // kg/atom
constexpr std::size_t samples = 240000;
constexpr std::size_t max_collisions = 65536;
constexpr int bins = 8;
constexpr std::uint64_t seed_base = 2026122101;
constexpr double standard_error_limit = 6;
constexpr double probability_roundoff = 2e-6;
constexpr std::uint64_t min_paired_events = 100;
constexpr std::size_t deep_horizon = 512;

struct Material {
  std::string_view name;
  double a;
  double b;
  double alpha;
  double published_well_kj_mol;
};
constexpr std::array<Material, 2> materials{{
    {"FEP", .65, .6, .78, 45.0}, {"Alodine", 1.15, 1.2, .82, 32.5}}};

struct Uniform {
  std::mt19937_64 engine;
  double operator()() {
    // Use 52 high bits and the midpoint of each bucket so both endpoints
    // are excluded even in binary64. The engine belongs to this case.
    return (static_cast<double>(engine() >> 12) + .5) * 0x1p-52;
  }
};

Vector outward_flux(Uniform& draw, double sigma) {
  const double radius = sigma * std::sqrt(-2 * std::log(draw()));
  const double angle = 2 * Surface::Raw3D::PiValue * draw();
  return {radius * std::cos(angle), radius * std::sin(angle),
          sigma * std::sqrt(-2 * std::log(draw()))};
}

int cell(const Vector& outward, double sigma) {
  // At a stationary wall, the two tangential signs are fair independent
  // Bernoulli variables, and the normal kinetic energy in kT units is
  // exponential. Binning at its median ln(2) gives 8 equal-mass cells.
  return 4 * (outward[2] > sigma * std::sqrt(2 * std::log(2.0)))
      + 2 * (outward[1] > 0) + (outward[0] > 0);
}

bool compare(const Material& material, double well_kbt, std::uint64_t seed, bool incident_aligned,
             bool path_prefix = false) {
  Parameters p;
  const double depth_kj_mol = path_prefix ? material.published_well_kj_mol :
      well_kbt * kb * temperature * avogadro / 1000;
  if (!Surface::Raw3D::MakeParameters(material.a, material.b, material.alpha,
      depth_kj_mol, p)) {
    throw std::runtime_error("Cannot resolve the prescribed RAW parameters");
  }
  const double sigma = std::sqrt(kb * temperature / oxygen_mass);
  std::array<std::array<std::uint64_t, bins>, bins> transition{};
  std::uint64_t collisions = 0, well_returns = 0, unresolved = 0;
  // Use separate engines for the wall and inflow. The prescribed incident
  // sample then does not depend on how many collisions the preceding wall
  // trajectory took. The same two streams are initialized for every test.
  Uniform incoming{std::mt19937_64(seed)};
  Uniform wall{std::mt19937_64(seed + 1000)};
  for (std::size_t i = 0; i < samples; ++i) {
    const Vector u = outward_flux(incoming, sigma);
    // Velocity in the reverse of the incident direction has positive z.
    // Under microscopic reversibility the joint (u,outgoing) law is
    // symmetric, including the signs of BOTH material tangents.
    Vector incident{-u[0], -u[1], -u[2]};
    double cos_azimuth = 1.0, sin_azimuth = 0.0;
    if (incident_aligned) {
      // Negative control based on Jorge's incident-aligned frame. Reassign
      // the specimen's principal direction to each incident tangent, then
      // transform the result back for binning in one common frame.
      const double tangent_speed = std::hypot(incident[0], incident[1]);
      cos_azimuth = incident[0] / tangent_speed;
      sin_azimuth = incident[1] / tangent_speed;
      incident = {tangent_speed, 0.0, incident[2]};
    }
    const auto result = Surface::Raw3D::ScatterInMaterialFrame(incident, p,
        oxygen_mass, temperature, path_prefix ? deep_horizon : max_collisions, wall);
    if (result.status == Surface::Raw3D::Status::CollisionLimit) {
      ++unresolved;
      continue;
    }
    if (result.status != Surface::Raw3D::Status::Escaped ||
        !(std::isfinite(result.velocity[0]) && std::isfinite(result.velocity[1]) &&
          std::isfinite(result.velocity[2]) && result.velocity[2] > 0)) {
      throw std::runtime_error("Invalid equilibrium scattering trajectory");
    }
    const auto& v = result.velocity;
    const Vector outward{cos_azimuth * v[0] - sin_azimuth * v[1],
                         sin_azimuth * v[0] + cos_azimuth * v[1], v[2]};
    ++transition[cell(u, sigma)][cell(outward, sigma)];
    collisions += result.collisions;
    well_returns += result.well_reflections;
  }
  // The full stochastic kernel has an exact equilibrium marginal. The
  // subprobability for paths escaping by the same collision count in
  // either direction is symmetric under reversal, but its marginal need
  // not equal the equilibrium flux. For the deep well check only paired
  // counts of completed paths and retain all incidents in the denominator.
  if (unresolved != 0 && !path_prefix) {
    std::cerr << material.name << " unresolved=" << unresolved << ", W/kT=" << well_kbt << '\n';
    return false;
  }
  if (path_prefix) {
    std::cerr << material.name << " W=" << depth_kj_mol << " kJ/mol"
              << " horizon=" << deep_horizon << " incidents=" << samples
              << " escaped=" << samples-unresolved << " censored=" << unresolved << '\n';
  }
  bool pass = true;
  for (int i = 0; i < bins; ++i) {
    std::uint64_t outgoing_count = 0;
    for (int j = 0; j < bins; ++j) outgoing_count += transition[j][i];
    constexpr double expected = 1.0 / bins;
    const double equilibrium_se = std::sqrt(expected * (1 - expected) / samples);
    const double residual = static_cast<double>(outgoing_count) / samples - expected;
    const bool passed = std::abs(residual) <= standard_error_limit * equilibrium_se + probability_roundoff;
    if (!path_prefix) {
      pass &= passed;
      std::cout << material.name << ',' << well_kbt << ',' << seed << ",marginal," << i << ",-1,"
                << outgoing_count << ",0," << residual << ',' << equilibrium_se << ',' << passed << ','
                << samples << ',' << collisions << ',' << well_returns << '\n';
    }
    for (int j = i + 1; j < bins; ++j) {
      const auto forward = transition[i][j];
      const auto reverse = transition[j][i];
      const double difference = (static_cast<double>(forward) - reverse) / samples;
      // The signed mark of one trajectory is +1, -1 or zero. Its second
      // moment is P(i->j)+P(j->i), so the difference uses paired sampling.
      const double se = std::sqrt((static_cast<double>(forward + reverse) / samples - difference * difference)
                                  / (samples - 1));
      const bool enough = forward + reverse >= min_paired_events;
      const bool balanced = enough && std::abs(difference) <= standard_error_limit * se + probability_roundoff;
      pass &= balanced || (path_prefix && !enough);
      std::cout << material.name << ',' << well_kbt << ',' << seed << ",reciprocal," << i << ',' << j << ','
                << forward << ',' << reverse << ',' << difference << ',' << se << ',';
      if (path_prefix) std::cout << (enough ? (balanced ? "PASS" : "FAIL") : "SKIPPED");
      else std::cout << balanced;
      std::cout << ',' << samples << ',' << collisions << ',' << well_returns << '\n';
    }
  }
  return pass;
}
}

int main(int argc, char** argv) {
  try {
    const bool incident_aligned = argc == 2 && std::string_view(argv[1]) == "--incident-aligned";
    const bool path_prefix = argc == 2 && std::string_view(argv[1]) == "--fig14-path-prefix";
    if (argc != 1 && !incident_aligned && !path_prefix) {
      throw std::runtime_error("Expected optional --incident-aligned or --fig14-path-prefix");
    }
    std::cout << std::setprecision(17)
              << "material,well_kbt,seed,statistic,in_bin,out_bin,count_forward,count_reverse,"
                 "probability_residual,standard_error,"
              << (path_prefix ? "status" : "pass") << ",incidents,collisions,well_returns\n";
    bool pass = true;
    auto seed = seed_base;
    for (const auto& material : materials) {
      if (path_prefix) {
        const double well_kbt = material.published_well_kj_mol * 1000 / (avogadro * kb * temperature);
        pass &= compare(material, well_kbt, seed++ + 10000, false, true);
      } else {
        for (const double well_kbt : {0.0, 2.0}) pass &= compare(material, well_kbt, seed++, incident_aligned);
      }
    }
    return pass ? 0 : 1;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
  }
}
