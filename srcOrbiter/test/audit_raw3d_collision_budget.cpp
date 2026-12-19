// Stand-alone 3D-RAW censoring diagnostic. All input physics comes from
// the command line. By default it measures the explicit microscopic chain.
// The optional PANTERA threshold enables a separate sensitivity control.
#include "SurfaceRaw3D.h"

#include <charconv>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
double ReadNumber(const char* text) {
  std::size_t length = 0;
  const double value = std::stod(text, &length);
  if (text[length] != '\0' || !std::isfinite(value)) {
    throw std::invalid_argument("Expected a finite number");
  }
  return value;
}

std::uint64_t ReadInteger(const char* text) {
  const std::string field(text);
  std::uint64_t value = 0;
  const char* end = field.data() + field.size();
  const auto parsed = std::from_chars(field.data(), end, value);
  if (parsed.ec != std::errc{} || parsed.ptr != end) {
    throw std::invalid_argument("Expected an unsigned integer");
  }
  return value;
}
}  // namespace

int main(int argc, char** argv) {
  using namespace Surface::Raw3D;
  try {
    int first = 1;
    std::optional<PanteraThermalization> policy;
    std::ofstream samples;
    while (first + 1 < argc && std::string_view(argv[first]).substr(0, 2) == "--") {
      const std::string_view flag(argv[first]);
      if (flag == "--pantera-threshold" && !policy) {
        const auto count = ReadInteger(argv[first + 1]);
        if (count > SIZE_MAX) throw std::invalid_argument("PANTERA threshold exceeds size_t");
        policy = PanteraThermalization{static_cast<std::size_t>(count)};
      } else if (flag == "--samples" && !samples.is_open()) {
        samples.open(argv[first + 1]);
        if (!samples) throw std::runtime_error("Cannot write sample CSV");
        samples << std::setprecision(17) <<
            "status,collisions,well_reflections,outgoing_x_m_s,outgoing_y_m_s,outgoing_z_m_s\n";
      } else {
        throw std::invalid_argument("Unexpected or repeated option");
      }
      first += 2;
    }
    if (argc - first < 12) {
      throw std::invalid_argument(
          "Usage: audit_raw3d_collision_budget [--pantera-threshold N] [--samples FILE] "
          "A B alpha_normal W_kJ_per_mol "
          "mass_kg wall_K energy_kJ_per_mol incidence_deg azimuth_deg "
          "shots seed cap [larger_caps...]");
    }
    // A and B specify fixed material-frame slopes. Azimuth is measured from
    // the material +x axis and must be supplied even at normal incidence.
    Parameters p{};
    if (!MakeParameters(ReadNumber(argv[first]), ReadNumber(argv[first + 1]),
                        ReadNumber(argv[first + 2]), ReadNumber(argv[first + 3]), p)) {
      throw std::invalid_argument("Invalid wall parameters");
    }
    const double mass = ReadNumber(argv[first + 4]);
    const double temperature = ReadNumber(argv[first + 5]);
    const double energy = ReadNumber(argv[first + 6]);
    const double incidence = ReadNumber(argv[first + 7]);
    const double azimuth = ReadNumber(argv[first + 8]);
    const auto shots = ReadInteger(argv[first + 9]);
    const auto seed = ReadInteger(argv[first + 10]);
    if (mass <= 0.0 || temperature <= 0.0 || energy <= 0.0 ||
        incidence < 0.0 || incidence >= 90.0 || azimuth < 0.0 || azimuth >= 360.0 ||
        shots == 0) {
      throw std::invalid_argument("Invalid incident beam configuration");
    }
    std::vector<std::size_t> budgets;
    for (int i = first + 11; i < argc; ++i) {
      const auto cap = ReadInteger(argv[i]);
      if (cap == 0 || cap > SIZE_MAX || (!budgets.empty() && cap <= budgets.back())) {
        throw std::invalid_argument("Collision budgets must be strictly increasing positive sizes");
      }
      budgets.push_back(static_cast<std::size_t>(cap));
    }
    const double speed = std::sqrt(2.0 * (energy * (1000.0 / Avogadro)) / mass);
    const double theta = incidence * (PiValue / 180.0);
    const double phi = azimuth * (PiValue / 180.0);
    const Vector incident = {speed * std::sin(theta) * std::cos(phi),
        speed * std::sin(theta) * std::sin(phi), -speed * std::cos(theta)};

    std::mt19937_64 engine(seed);
    auto uniform = [&]() { return (static_cast<double>(engine() >> 12) + 0.5) * 0x1p-52; };
    std::vector<std::uint64_t> unresolved(budgets.size(), 0);
    std::vector<std::uint64_t> thermalized(budgets.size(), 0);
    std::uint64_t failures = 0;
    // Sample each history once at the largest budget. Count an escape
    // beyond a smaller budget as censored at that smaller budget. This
    // gives nested budgets for exactly the same sampled paths.
    for (std::uint64_t i = 0; i < shots; ++i) {
      const auto result = ScatterInMaterialFrame(incident, p, mass, temperature,
                                                 budgets.back(), uniform, policy);
      if (samples.is_open()) {
        if (result.status == Status::Escaped) {
          samples << (result.thermalized ? "thermalized" : "escaped") << ','
                  << result.collisions << ',' << result.well_reflections << ','
                  << result.velocity[0] << ',' << result.velocity[1] << ',' << result.velocity[2]
                  << '\n';
        } else {
          samples << (result.status == Status::CollisionLimit ? "censored" : "failure") << ','
                  << result.collisions << ',' << result.well_reflections << ",,,\n";
        }
      }
      if (result.status != Status::Escaped && result.status != Status::CollisionLimit) {
        ++failures;
        continue;
      }
      for (std::size_t j = 0; j < budgets.size(); ++j) {
        if (result.status == Status::CollisionLimit || result.collisions > budgets[j]) {
          ++unresolved[j];
        } else if (result.thermalized) {
          ++thermalized[j];
        }
      }
    }
    // A failure has unknown status at every horizon. Preserve its count
    // separately, reject the diagnostic and omit any conditional force.
    if (samples.is_open()) {
      samples.close();
      if (!samples) throw std::runtime_error("Incomplete sample CSV");
    }
    std::cout << "collision_budget,incidents,escaped,censored,sampling_failures,censored_fraction";
    if (policy) std::cout << ",thermalized_subset";
    std::cout << '\n';
    for (std::size_t j = 0; j < budgets.size(); ++j) {
      std::cout << budgets[j] << ',' << shots << ',' << shots - unresolved[j] - failures
                << ',' << unresolved[j] << ',' << failures << ',' << std::setprecision(12)
                << static_cast<double>(unresolved[j]) / static_cast<double>(shots);
      if (policy) std::cout << ',' << thermalized[j];
      std::cout << '\n';
    }
    return failures == 0 ? 0 : 1;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
  }
}
