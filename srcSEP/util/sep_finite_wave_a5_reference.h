#ifndef SRCSEP_FINITE_WAVE_A5_REFERENCE_H
#define SRCSEP_FINITE_WAVE_A5_REFERENCE_H

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A5Reference {

// A5 equations (2.1)-(2.3). SI throughout. No production transport headers
// enter this reference. A state stores node populations followed by magnetic
// bin energies in J. Populations may be fractions if representedWeight is
// the number of physical particles represented by unit population.
using Real = long double;
using State = std::vector<Real>;

struct Orbit {
  Real waveEnergyJ, waveMomentum, waveSpeed, gamma;
};

struct Node {
  Real measure;
  // Store E relative to a common origin to avoid subtracting rest energies.
  Real energyOffsetJ, parallelMomentum;
  bool stop;
};

struct Face {
  std::size_t left, right, bin;
  Real conductancePerJ, deltaEnergyJ;
};

struct Mesh {
  std::vector<Node> nodes;
  std::vector<Face> faces;
  std::vector<Real> waveSpeeds;
};

struct Chart {
  Real massKg, lightSpeed, alfvenSpeed, magneticFieldT, volumeM3;
  Real chargeC, permeability;
  Real sourceParallel, sourcePerpendicular;
  Real kLow, kHigh;
};

struct TensorMesh {
  Mesh mesh;
  std::vector<unsigned char> support; // Bit 0 plus, bit 1 minus.
  std::array<Real, 2> energyStepJ;    // Along C+, C-, respectively.
  std::size_t side;
};

struct Moments {
  Real mass, meanEnergyOffsetJ, varianceEnergyJ2;
};

struct ErrorControl {
  Real relative, populationAbsolute, magneticAbsoluteJ, maximumStepS;
};

Real TotalEnergy(Real parallel, Real perpendicular, Real massKg, Real lightSpeed);
Orbit MakeOrbit(Real parallel, Real perpendicular, Real massKg, Real lightSpeed, Real waveSpeed);
Real PitchConductance(Real lowerPitch, Real upperPitch, Real coefficient);
Mesh MakeOrbitMesh(const Orbit& orbit, Real lightSpeed, const State& pitches,
                   const std::vector<std::size_t>& bins, const State& coefficients,
                   bool lowerStop, bool upperStop);
TensorMesh MakeChartMesh(const Chart& chart, Real pitchStep, std::size_t radius,
                         bool moveSupportInward = false);
State InitialGaussian(const TensorMesh& tensor, Real pitchStep, Real sigma,
                      const std::array<Real, 2>& magneticJ);
Real DirectPhaseMeasure(Real energyJ, Real lightSpeed, Real alfvenSpeed,
                        Real widthPlusJ, Real widthMinusJ);
std::array<Real, 2> GaussianMomentRates(const Chart& chart, Real pitchSigma,
                                      const std::array<Real, 2>& magneticJ,
                                      Real pitchHalfWidth, std::size_t intervals);
Real HitProbability(const Mesh& mesh, Real magneticJ, std::size_t start);
Real MeanExitTime(const Mesh& mesh, Real magneticJ, std::size_t start);
Moments PopulationMoments(const Mesh& mesh, const State& state);
State Derivative(const Mesh& mesh, const State& state, Real representedWeight);
// Integrate dn/dt and dW/dt in plasma seconds. The first populationCount
// entries are probabilities, the remaining entries magnetic energy [J].
// The caller fills the complete derivative in the preallocated buffer.
// Keeping the stepper independent of how the fluxes are obtained lets
// different spatial discretizations share one temporal-error contract.
using EvolutionRates = std::function<void(const State&, State&)>;
State IntegrateRates(const State& initial, std::size_t populationCount, Real durationS,
                     const ErrorControl& control, const EvolutionRates& rates,
                     std::vector<Real>* acceptedStepsS = nullptr);
State Integrate(const Mesh& mesh, const State& initial, Real durationS,
                Real representedWeight, const ErrorControl& control,
                std::vector<Real>* acceptedStepsS = nullptr);
State Uniformize(const Mesh& mesh, const State& initial, Real durationS, Real tailTolerance);
Real RichardsonSecondOrder(Real coarse, Real fine);

} // namespace A5Reference
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
