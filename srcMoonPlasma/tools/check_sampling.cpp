#include "../lunar_wind_sampling.h"

#include <cstdlib>
#include <iostream>

namespace {
void Require(bool condition, const char* message) {
  if (!condition) {
    std::cerr << "FAIL " << message << '\n';
    std::exit(EXIT_FAILURE);
  }
}
}

int main() {
  using namespace MoonPlasma::Sampling;
  const Vector magnetic{0., 4., 0.};
  const Vector parallel = Direction(magnetic);
  Require(parallel == Vector{0., 1., 0.}, "magnetic direction normalization");
  Require(Direction({}) == Vector{}, "zero magnetic field");

  // Analytic two-stream moments with represented weights 1 and 3.
  // The weighted, unnormalized variances are (3, 12, 3). The large
  // common drift also checks that temperature is accumulated from
  // velocity differences without subtracting large raw moments.
  const Vector a{0x1p40 + 1., -3., 0.};
  const Vector b{0x1p40 + 3., 1., 2.};
  Moments moments;
  moments.Add(1., a.data(), parallel);
  moments.Add(3., b.data(), parallel);
  Require(moments.count == 2 && moments.weight == 4. &&
              moments.mean == std::array<long double,3>{0x1p40L + 2.5L, 0., 1.5L},
          "weighted bulk moment");
  Require(moments.trace == 18. && moments.alongVariance == 12.,
          "weighted thermal variance under bulk offset");

  // Independent energy reference directly sums the two kinetic
  // contributions. One code unit of weight represents 5 * 2^3
  // particles. Their velocities are scaled by 3 m/s.
  const Scales scales{2., 3., 7., 21., 5., {0.25, 4.}};
  const Vector restA{1., -3., 0.}, restB{3., 1., 2.};
  Moments rest;
  rest.Add(1., restA.data(), parallel);
  rest.Add(3., restB.data(), parallel);
  const long double energy = 0.5L * 4.L * 9.L * 40.L * (10.L + 3.L * 14.L);
  Require(rest.KineticEnergy(scales, 1) == energy, "represented kinetic energy in joules");

  Surface contact;
  const Vector centre{4., 5., 6.}, hit{7., 5., 6.};
  contact.Add(1, 3., hit.data(), centre);
  Require(contact.weights[(Surface::verticalBins + 6) * Surface::longitudeBins + 12] == 3.,
          "equal area contact bin uses sphere-relative position");

  Spectrum spectrum;
  spectrum.Add(0, 2., -20., 10.);
  spectrum.Add(0, 3., -10., 10.);
  spectrum.Add(1, 5., 10., 10.);
  Require(spectrum.weights[0] == 2. && spectrum.weights[1] == 3. &&
              spectrum.weights[2 * (Spectrum::bins + 2) - 1] == 5.,
          "histogram interval and explicit underflow/overflow");

  const std::vector<TrackPoint> track{{2., {2., 4., 6.}}, {4., {4., 8., 2.}}};
  Vector position{};
  Require(Position(track, 3., position) && position == Vector{3., 6., 4.},
          "virtual track linear interpolation");
  Require(Position(track, 4., position) && position == track.back().metres,
          "virtual track includes last supplied point");
  Require(!Position(track, 1., position) && !Position(track, 5., position),
          "virtual track rejects extrapolation");
  std::cout << "PASS weighted moments, energy, surface bins, spectrum, virtual track\n";
}
