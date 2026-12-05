#ifndef SRCSEP_FINITE_WAVE_A5_LATTICE_H
#define SRCSEP_FINITE_WAVE_A5_LATTICE_H

#include "sep_finite_wave_a5_reference.h"
#include "sep_finite_wave_jump.h"

#include <array>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Lattice {

using A5Reference::Real;
using A5Reference::State;
namespace RC = Transport::ResonantCollision;

// Directed links connect adjacent wave-frame pitch nodes on one elastic
// orbit. k bins retain the original ascending wavenumber order. A marked
// jump changes only its traversed bin, even for the incorrect interface
// control whose *rate* reads both bins. Energy gain is per physical proton.
struct Link {
  std::size_t source, target, paymentBin;
  State ratePerJ; // q = sum_b ratePerJ[b] W_b [1/s] at frozen phase
  Real particleGainJ;
};

// Actual preparations, retained separately from the fitted linear operator
// for inspection against a separately calculated SI oracle at every node.
struct RateProbe {
  std::size_t node;
  double pitch;
  std::vector<double> energiesJ;
  std::array<Real, 2> ratesPerS;
  std::array<std::size_t, 2> paymentBin; // Empty at either stop (ignored).
  bool atInterface, stopped;
};

struct Lattice {
  std::size_t nodes, bins;
  std::vector<Link> links;
  std::vector<RateProbe> probes;
};

// The fibre's stops coincide with the end nodes. No source, reflection,
// depletion or adaptive shortening is admitted in this mean-field limit.
// The probe weight must keep a full mesh jump feasible at every strength.
Lattice Assemble(const RC::Spectrum& spectrum, RC::Branch branch,
                 const RC::Particle& orbitSource, const MultiBinOptions& options,
                 const std::vector<double>& pitchNodes);

// State = [population fractions n_i..., magnetic energies W_b in J...].
// The total represented population sets the magnetic work. It is separate
// from the small particle weight used only while preparing the kernel rates.
State Advance(const Lattice& lattice, const State& initial, Real durationS,
              Real representedPopulation, const A5Reference::ErrorControl& tolerance);

}}}} // namespace SEP::Validation::FiniteWaveEnergy::A5Lattice
#endif
