#pragma once

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace P3WindNulls {

using Vector = std::array<double,3>;

// A draw is captured before free flight. Position is on the inlet face, so
// altering the velocity changes the tangential endpoint as well as its flight
// depth. The unperturbed position, age, weight and sample key are immutable.
struct InletDraw {
  std::uint64_t tile, sample;
  int species;
  Vector position, velocity;
  double age, weight;
};

inline bool Finite(const Vector& v) {
  return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});
}

struct LaunchDraw {
  int octant, species;
  Vector position, velocity;
  double weight;
};

// Each independently loaded leaf or fine-tile group has eight named octants
// and uses identical statistical weights within a species. Exchanging the
// entire velocities preserves represented number, momentum and energy, and
// the joint sampling law. It changes the spatial first-moment scatter because
// velocity is now paired with a different position in the same physical cell.
// Never apply to a partially clipped group, unequal weights or a prescribed
// velocity profile. Copy only the velocity back into existing load order.
inline void PermuteLaunch(std::array<LaunchDraw,8>& octets) {
  std::array<int,8> indexes;
  indexes.fill(-1);
  const int species=octets.front().species;
  const double weight=octets.front().weight;
  if (species<0 || weight<=0. || !std::isfinite(weight))
    throw std::invalid_argument("P3 wind launch null: invalid species or weight");
  for(std::size_t i=0;i<octets.size();++i) {
    const auto& draw=octets[i];
    if (draw.octant<0 || draw.octant>=8 || indexes[draw.octant]>=0 ||
        draw.species!=species || draw.weight!=weight ||
        !Finite(draw.position) || !Finite(draw.velocity))
      throw std::invalid_argument("P3 wind launch null: incomplete or nonuniform octants");
    indexes[draw.octant]=static_cast<int>(i);
  }
  std::swap(octets[indexes[0]].velocity,octets[indexes[7]].velocity);
}

inline auto InletKey(const InletDraw& draw) {
  return std::tie(draw.species, draw.tile, draw.sample);
}

// Change pairing only, never the Poisson counts or consumed RNG stream.
// Pair the entire face by physical tile and sample within each species. A
// rank-local permutation would rarely act on some tiles and would yield
// layout-dependent perturbations. In this diagnostic case each rank sees
// only the current inlet draws, not a copy of the plasma or field arrays.
// Gather raw draws collectively first so validation gives the same outcome
// on each rank before any velocity changes are written.
inline std::size_t PermuteInlet(MPI_Comm comm, std::vector<InletDraw>& local) {
  static_assert(std::is_trivially_copyable_v<InletDraw>);
  int rank=0, ranks=0;
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&ranks);
  const auto capacity=static_cast<std::size_t>(std::numeric_limits<int>::max())/
    sizeof(InletDraw);
  int invalid=local.size()>capacity;
  MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,comm);
  if (invalid)
    throw std::invalid_argument("P3 wind inlet null: rank-local draw payload exceeds MPI count");
  const int bytes=static_cast<int>(local.size()*sizeof(InletDraw));
  std::vector<int> sizes(ranks), offsets(ranks);
  MPI_Allgather(&bytes,1,MPI_INT,sizes.data(),1,MPI_INT,comm);
  int total=0;
  for (int r=0;r<ranks;++r) {
    offsets[r]=total;
    if (sizes[r]>std::numeric_limits<int>::max()-total)
      throw std::invalid_argument("P3 wind inlet null: face draw payload exceeds MPI count");
    total+=sizes[r];
  }
  std::vector<InletDraw> raw(static_cast<std::size_t>(total)/sizeof(InletDraw));
  MPI_Allgatherv(local.data(),bytes,MPI_BYTE,raw.data(),sizes.data(),offsets.data(),MPI_BYTE,comm);
  std::vector<std::size_t> sorted(raw.size());
  std::iota(sorted.begin(),sorted.end(),0);
  std::sort(sorted.begin(),sorted.end(),[&](std::size_t a,std::size_t b){
    return InletKey(raw[a])<InletKey(raw[b]);
  });
  for (std::size_t i=0;i<raw.size();++i) {
    const auto& draw=raw[sorted[i]];
    if (draw.species<0 || draw.weight<=0. || draw.age<=0. ||
        draw.velocity[0]>=0. || !std::isfinite(draw.weight) || !std::isfinite(draw.age) ||
        !Finite(draw.position) || !Finite(draw.velocity) ||
        (i && InletKey(draw)==InletKey(raw[sorted[i-1]])))
      throw std::invalid_argument("P3 wind inlet null: duplicate key or invalid raw inlet draw");
    if (i && draw.species==raw[sorted[i-1]].species &&
        draw.weight!=raw[sorted[i-1]].weight)
      throw std::invalid_argument("P3 wind inlet null: unequal represented number for species");
  }

  std::size_t paired=0;
  std::size_t begin=0;
  while (begin<sorted.size()) {
    std::size_t end=begin+1;
    const int species=raw[sorted[begin]].species;
    while (end<sorted.size() && raw[sorted[end]].species==species) ++end;
    // An odd unpaired draw is always the final canonical key for its
    // species; this makes the control independent of MPI ownership.
    for (std::size_t i=begin;i+1<end;i+=2) {
      std::swap(raw[sorted[i]].velocity,raw[sorted[i+1]].velocity);
      paired+=2;
    }
    begin=end;
  }
  const std::size_t localStart=static_cast<std::size_t>(offsets[rank])/sizeof(InletDraw);
  for (std::size_t i=0;i<local.size();++i)
    local[i].velocity=raw[localStart+i].velocity;
  return paired;
}

enum class Disposition { Inlet, Rim, Invalid };

struct InletArrival {
  Vector endpoint{};
  int owner=-1;
  Disposition disposition=Disposition::Invalid;
};

// Re-evaluate the entire trajectory segment with the permuted velocity.
// For the wind benchmark this free-flight interval supplies open inlet
// particles. The ordinary mover begins on the next push. An overshot
// tangential point leaves through the rim and must never reach the owner
// lookup or particle buffer. A deep overshoot beyond the opposite wall,
// a missing interior owner or an invalid raw draw is a source error.
template<class Owner>
InletArrival InletFlight(const InletDraw& draw, const Vector& lower,
                         const Vector& upper, Owner&& ownerLookup) {
  InletArrival arrival;
  if (!Finite(draw.position) || !Finite(draw.velocity) ||
      !std::isfinite(draw.age) || draw.age<=0. || draw.position[0]!=upper[0] ||
      draw.velocity[0]>=0.) return arrival;
  for (int d=0;d<3;++d)
    arrival.endpoint[d]=draw.position[d]+draw.age*draw.velocity[d];
  if (!Finite(arrival.endpoint)) return arrival;
  for (int d=1;d<3;++d) {
    if (arrival.endpoint[d]<lower[d] || arrival.endpoint[d]>=upper[d]) {
      arrival.disposition=Disposition::Rim;
      return arrival;
    }
  }
  if (arrival.endpoint[0]<lower[0] || arrival.endpoint[0]>upper[0]) return arrival;
  arrival.owner=ownerLookup(arrival.endpoint);
  if (arrival.owner>=0) arrival.disposition=Disposition::Inlet;
  return arrival;
}

} // namespace P3WindNulls
