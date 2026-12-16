#ifndef AMPS_BASTILLE_POST_PASSAGE_SCATTERING_H
#define AMPS_BASTILLE_POST_PASSAGE_SCATTERING_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace Bastille {

// Conditional transfer of the local precursor fit in Bamert et al. (2008),
// DOI 10.1086/529491, Eqs. 3 and 6. x=k/k_1 MeV is defined using the local
// magnetic field and parallel 1 MeV proton resonance, in the magnetostatic
// approximation. z is the distance along the upstream tube in AU.
inline double FittedPowerRatio(double x, double z) {
  const double g = 7.5 * std::pow(x, 4.9 - 13. / 3.);
  const double a = 1.65 * std::pow(x, 4. / 3.) * z;
  return 1. + g * std::exp(-a) / (1. + g * -std::expm1(-a));
}

// The absolute normalization is the inherited Parker lambda_parallel.
// Multiply it by the ratio of the QLT pitch integrals with and without
// the spectral excess. For a k^(-5/3) ambient spectrum and k_res~1/|mu|,
// the weight is (1-mu^2)*mu^(-2/3). On setting y=mu^(1/3), the measure is
// 3*(1-y^6)dy, which integrates to 18/7 over the positive hemisphere.
// Refer to the ambient continuation outside the declared 0.5--2 k_1 band.
// This is a controlled slab sensitivity, with equal pitch hemispheres.
inline double MeanFreePathRatio(double oneMeVMomentumOverP, double distanceAU) {
  const double muLo = oneMeVMomentumOverP / 2.;
  if (muLo >= 1.) return 1.;
  const double lo = std::cbrt(muLo);
  const double hi = std::cbrt(std::min(1., oneMeVMomentumOverP / .5));
  constexpr std::array<double, 4> nodes{.1834346424956498, .5255324099163290,
      .7966664774136267, .9602898564975363};
  constexpr std::array<double, 4> weights{.3626837833783620, .3137066458778873,
      .2223810344533745, .1012285362903763};
  const double midpoint = (hi + lo) / 2.;
  const double halfwidth = (hi - lo) / 2.;
  double suppression = 0.;
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    for (const double sign : {-1., 1.}) {
      const double y = midpoint + sign * halfwidth * nodes[i];
      const double mu = y * y * y;
      const double power = FittedPowerRatio(oneMeVMomentumOverP / mu, distanceAU);
      suppression += weights[i] * (1. - mu * mu) * ((power - 1.) / power);
    }
  }
  return 1. - (7. / 6.) * halfwidth * suppression;
}

class PostPassageScattering {
 public:
  // Momentum centers are fixed. Tabulate the relative MFP once on a
  // distance grid and interpolate inside the resistance quadrature.
  void Build(double pOneMeV, const std::vector<double>& momenta) {
    values_.resize(momenta.size() * nodes_);
    for (std::size_t j = 0; j < momenta.size(); ++j)
      for (std::size_t i = 0; i < nodes_; ++i)
        values_[j * nodes_ + i] = MeanFreePathRatio(pOneMeV / momenta[j], i * spacingAU_);
  }

  double Index(double distanceAU) const {
    const double index = distanceAU / spacingAU_;
    if (!(index >= 0. && index < nodes_ - 1))
      throw std::runtime_error("upstream precursor distance exceeds interpolation support");
    return index;
  }

  double Interpolate(std::size_t momentum, double index) const {
    const auto cell = static_cast<std::size_t>(index);
    const std::size_t offset = momentum * nodes_ + cell;
    return values_[offset] + (index - cell) * (values_[offset + 1] - values_[offset]);
  }

 private:
  static constexpr double spacingAU_ = .0025;
  static constexpr std::size_t nodes_ = 4001;
  std::vector<double> values_;
};

}  // namespace Bastille
#endif
