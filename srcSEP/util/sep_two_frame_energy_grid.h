#ifndef SRCSEP_TWO_FRAME_ENERGY_GRID_H
#define SRCSEP_TWO_FRAME_ENERGY_GRID_H

#include "sep_b8_legacy_rates.h"

namespace SEP { namespace Turbulence { namespace EnergyGrid {

// Stationary finite-volume candidate for review. Coordinates are the two
// wave-frame kinetic energies divided by m_p v0². Every node has one exact
// integer identity throughout the host batch. The initial represented pair
// is an actual node; no velocity lookup or post-jump grid insertion occurs.
struct Node {
  int i, j;
  long double plus, minus, measure; // Y+, Y−, common positive volume factor γ_pl
  bool boxFace; // artificial truncation; a sampled path reaching it refuses
};
struct Link {
  std::size_t left, right;
  int branch, bin;
  int firstTraversed, lastTraversed; // k bins intersecting the actual open jump
  long double conductancePerJ; // forward rate = κ W_branch,bin / J_left [1/s]
  long double magneticJ, impulse; // one proton left→right, J and kg m/s along B
};
using Waves = std::array<std::array<double,LegacyRates::SpectralBins>,2>;
struct Graph {
  int resolution=0;
  long double width=0, v0=0, unitRateCeiling=0, gammaA=0, alfven=0, protonMass=0;
  std::size_t anchor=0;
  std::vector<Node> nodes;
  std::vector<Link> links;
  std::vector<std::vector<std::size_t>> incident;
};
// The box [0.20,0.85]² contains the signed B6 shell and is a numerical
// domain for the independent homogeneous experiment. volumeM3 is the
// material-cell volume. Initialization outside the box is an explicit refusal.
Transport::Status Build(const LegacyRates::Background& plasma, double volumeM3,
    int resolution,long double plusAnchor,long double minusAnchor,Graph* output);

struct Particle {
  std::size_t node=0;
  double weight=1;
  long double depth=0;
  bool due=false;
  Transport::KeyedRandomStream stream;
  explicit Particle(const Transport::KeyedRandomStream& rng) : stream(rng) {}
};
struct Batch {
  std::vector<Particle> particles; // each uses this graph (same lattice anchors)
  Waves waves{}; // resolved magnetic J on two branches
  std::array<std::array<long double,LegacyRates::SpectralBins>,2> magnetic{};
  // Time-integrated conditional magnetic power [J] on the realized path of
  // each branch. This diagnostic uses all residence intervals, including the
  // final censored wait. Only actual marked exchanges change the reservoirs.
  std::array<long double,2> expectedMagneticGivenResidence{};
  long double kineticJ=0, parallelImpulse=0, rateBoundPerS=0;
  std::uint64_t events=0;
};
// Advance [t,t+dt) in plasma seconds on an immutable graph from Build.
// The centered mass and terminal strip weak form use the controlled B6
// smooth within-bin shape. If a powered link would traverse a bin with
// exactly zero energy, this discretization cannot transmit across that
// barrier and rejects the snapshot. A fully dormant branch is admitted.
// Arbitrary independent particle anchors require separate translated
// graphs; all members of one Batch already reside on the same graph.
// Rates use the incoming snapshot;
// each realized jump pays its own bin. Refuse an overdraw, ambiguous time,
// numerical boundary visit or unresolved storage change atomically.
Transport::Status Advance(const Graph& graph,long double dt,bool frozen,Batch* state);
} } }
#endif
