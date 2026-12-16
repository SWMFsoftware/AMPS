#include "post_passage_scattering.h"
#include <cmath>
#include <iostream>
#include <vector>

namespace {

// Direct midpoint integration in mu over just the finite affected
// pitch interval. Use the published exponential form rather than the
// production expression and analytic integration of the rest.
double Reference(double kAtParallel, double z) {
  const double lo = kAtParallel / 2.;
  const double hi = std::min(1., 2. * kAtParallel);
  if (lo >= hi) return 1.;
  const int intervals = 16384;
  const double step = (hi - lo) / intervals;
  double difference = 0.;
  for (int i = 0; i < intervals; ++i) {
    const double mu = lo + (i + .5) * step;
    const double x = kAtParallel / mu;
    const double g = 7.5 * std::pow(x, 4.9 - 13. / 3.);
    const double h = 1.65 * std::pow(x, 4. / 3.);
    const double ratio = 1. + g / ((1. + g) * std::exp(h * z) - g);
    difference += (1. - mu * mu) * std::pow(mu, -2. / 3.) * (1. / ratio - 1.);
  }
  return 1. + difference * step / (18. / 7.);
}

}  // namespace

int main() {
  const std::vector<double> momenta{.1, .49, .51, 1., 2., 4., 10., 100., 400.};
  Bastille::PostPassageScattering table;
  table.Build(1., momenta);
  double error = 0.;
  bool valid = true;
  for (std::size_t i = 0; i < momenta.size(); ++i) {
    double prior = 0.;
    for (double z : {0., .00125, .015, .119, .601, 1.2, 2.4, 7.}){
      const double integrated = table.Interpolate(i, table.Index(z));
      const double expected = Reference(1. / momenta[i], z);
      error = std::max(error, std::abs(integrated - expected));
      valid = valid && integrated > 0. && integrated <= 1. && integrated >= prior;
      if (momenta[i] <= .5) valid = valid && integrated == 1.;
      prior = integrated;
    }
  }
  try {
    table.Index(10.);
    valid = false;
  } catch (const std::runtime_error&) {
    // A request outside the tabulated geometry must fail explicitly.
  }
  valid = valid && error <= 3.e-4;
  std::cout << "[BDAY-T05] " << (valid ? "PASS" : "FAIL")
            << " resonant precursor QLT integral and interpolation; max abs error " << error << '\n';
  return valid ? 0 : 1;
}
