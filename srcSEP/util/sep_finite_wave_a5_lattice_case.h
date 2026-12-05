#ifndef SRCSEP_FINITE_WAVE_A5_LATTICE_CASE_H
#define SRCSEP_FINITE_WAVE_A5_LATTICE_CASE_H

#include "sep_finite_wave_a5_lattice.h"
#include "../test/a5_shared_orbit_input.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Lattice {

// Plasma-frame times, stopped probability, and omega=32W/a in increasing
// pitch order. Returned together with actual A3 preparations so native
// callbacks and source scorers observe the same production-generated ODE.
struct OrbitCut {
  Real timeS, stopped;
  State omega;
};
struct OrbitReadback {
  Lattice lattice;
  std::vector<OrbitCut> cuts;
};
OrbitReadback RunOrbitCase(const std::string& output,const std::string& label,unsigned faces,
                           const A5OrbitInput::Deck* deck=nullptr);
}}}}
#endif
