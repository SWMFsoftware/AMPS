#pragma once

#include "population_types.h"

#include <functional>

namespace PIC::ParticlePopulation {

// Host-only AMPS tuple search and reconstruction. The sweep works on a
// caller-owned scratch array for a single species. It does not own any
// particle-buffer slot, invoke MPI, or access mesh or field state.
struct AmpsTuple {
  std::array<Record,3> records{};
  std::size_t size=0;
};

enum class AmpsSearch {
  Pair,
  LegacyTriplet,
  LocalTriplet,
  VelocityFloorTriplet // Offline control for the effect of spatial octants.
};

struct AmpsSweep {
  AmpsSearch search=AmpsSearch::Pair;
  int goal=1;
  Vec midplane{};
  bool fieldLine=false;       // Legacy merge stores only two velocity coordinates.
  bool legacyZeroSpeed=false; // Legacy split accepts the undefined 0/0 comparison.
};

// Return true to accept a tuple. Adapters may replace output keys, for
// example with a newly allocated legacy slot or a unique planned version.
// Returning false must have no owner side effects.
using AmpsAccept=std::function<bool(const AmpsTuple&,AmpsTuple&)>;
using AmpsDraw=std::function<std::array<double,2>(std::uint64_t,std::uint64_t)>;

// Sum w*x and divide by sum w in the passed tuple order. Legacy callers may
// assemble this tuple from the particle buffer at the point of mutation.
Vec AmpsMeanPosition(const AmpsTuple& tuple);

// Update scratch in the original discovery order, with new pair children
// appended, and return a structural error if velocity bins cannot be
// constructed. Merge draws are (polar, azimuthal), two per attempt.
std::string SweepAmps(Work& work,const AmpsSweep& sweep,const AmpsAccept& accept,
    const AmpsDraw& draw={},std::map<std::string,std::size_t>* refusals=nullptr);

}
