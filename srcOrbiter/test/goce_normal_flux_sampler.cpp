// Probe the production velocity sampler object from a generated CPU/MT build.
#include "pic.h"

#include <cstdio>
#include <cstdlib>

MPI_Comm MPI_GLOBAL_COMMUNICATOR = MPI_COMM_NULL;
double PIC::MolecularData::MolMass[_TOTAL_SPECIES_NUMBER_];

void exit(long line, const char* filename, const char* message) {
  std::fprintf(stderr, "%s:%ld: %s\n", filename, line, message);
  std::abort();
}

int main() {
  constexpr long count = 250000;
  double temperature, mass, drift;
  int seed;
  while (std::scanf("%d%lf%lf%lf", &seed, &temperature, &mass, &drift) == 4) {
    PIC::MolecularData::SetMass(mass, 0);
    RandomNumberGenerator::gen.seed(seed);
    RandomNumberGenerator::dist.reset();
    const double beta = std::sqrt(mass/(2.0*Kbol*temperature));
    // The state includes substantial tangential drift. Moments below
    // concern the inward normal and use dimensionless thermal units.
    const double velocity[3] = {-drift/beta, 12.0/beta, 0.0};
    double normal[3] = {1.0, 0.0, 0.0};
    double sums[4] = {};
    for (long i = 0; i < count; ++i) {
      double result[3];
      PIC::Distribution::InjectMaxwellianDistribution(result, velocity, temperature, normal, 0, -1);
      const double inward = -beta*result[0];
      if (!(inward > 0.0) || std::abs(inward - drift) > 10.0) return EXIT_FAILURE;
      for (int moment = 0; moment < 4; ++moment)
        sums[moment] += std::pow(inward, moment + 1);
    }
    std::printf("%d,%ld,%.17g,%.17g,%.17g,%.17g\n", seed, count, sums[0]/count,
                sums[1]/count, sums[2]/count, sums[3]/count);
  }
  return EXIT_SUCCESS;
}
