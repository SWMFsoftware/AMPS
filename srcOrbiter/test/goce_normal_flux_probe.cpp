// Read face states supplied by the independent Python quadrature audit.
#include "../NormalFlux.h"

#include <array>
#include <iomanip>
#include <iostream>

int main() {
  constexpr double boltzmann = 1.3806503e-23;  // AMPS constants.h [J/K].
  const std::array<double, 3> rates{0.0, 19.0, 0.0};
  const auto evaluate = [&](int species) { return rates[species]; };
  if (Orbiter::NormalFlux::AnySpeciesEnters(1, evaluate) ||
      !Orbiter::NormalFlux::AnySpeciesEnters(rates.size(), evaluate)) return 1;

  double density, temperature, mass, velocity[3], normal[3];
  while (std::cin >> density >> temperature >> mass >> velocity[0] >> velocity[1] >> velocity[2]
                  >> normal[0] >> normal[1] >> normal[2]) {
    double rate;
    const bool valid = Orbiter::NormalFlux::FaceNumberFlux(
        density, temperature, mass, boltzmann, velocity, normal, rate);
    std::cout << (valid ? 1 : 0) << ',' << std::setprecision(17) << rate << '\n';
  }
  return std::cin.eof() ? 0 : 1;
}
