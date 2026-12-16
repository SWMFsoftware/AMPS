#include "p3_wind_null.h"

#include <cassert>
#include <cstdio>

namespace {
using namespace P3WindNulls;

InletDraw Make(std::uint64_t tile,int species,Vector v,double y=1.) {
  return {tile,0,species,{4.,y,2.},v,.5,.125};
}

template<class F>
void RequireRefusal(F&& action) {
  bool refused=false;
  try { action(); }
  catch (const std::invalid_argument&) { refused=true; }
  assert(refused);
}
} // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0,ranks=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  assert(ranks>=1);

  // Globally there is an odd draw count of species zero. Key order is
  // unrelated to the submitter's list order. The first two source tiles
  // lie on different ownership ranks when run on four ranks.
  const std::array<InletDraw,5> raw{Make(33,0,{-3.,0.,0.}),
    Make(11,0,{-1.,.25,0.},.0625),Make(22,0,{-2.,-.25,0.}),
    Make(22,1,{-2.,.5,-.25}),Make(11,1,{-1.,.125,0.})};
  const std::array<std::size_t,5> donor{0,2,1,4,3};
  std::vector<std::size_t> order;
  std::vector<InletDraw> local;
  for (std::size_t i=0;i<raw.size();++i) if (static_cast<int>(i)%ranks==rank) {
    local.push_back(raw[i]);
    order.push_back(i);
  }
  assert(PermuteInlet(MPI_COMM_WORLD,local)==4);
  int rim=0,checked=0,changed=0;
  for (std::size_t j=0;j<local.size();++j) {
    const auto& actual=local[j];
    const auto i=order[j];
    assert(InletKey(actual)==InletKey(raw[i]) && actual.position==raw[i].position &&
           actual.age==raw[i].age && actual.weight==raw[i].weight &&
           actual.velocity==raw[donor[i]].velocity);
    changed+=actual.velocity!=raw[i].velocity;
    int lookups=0;
    const auto lookup=[&](const Vector& x){++lookups;return x[0]<3.25? 0 : ranks-1;};
    const auto arrival=InletFlight(actual,{0.,0.,0.},{4.,4.,4.},lookup);
    assert(lookups==(i==1 ? 0 : 1));
    if(i==1) {
      assert(arrival.disposition==Disposition::Rim && arrival.endpoint[1]==-.0625);
      // A stale rim classification would admit the old endpoint y=.1875
      // even though the permuted particle crossed the tangential wall.
      assert(InletFlight(raw[i],{0.,0.,0.},{4.,4.,4.},lookup).disposition==Disposition::Inlet);
      ++rim;
    } else {
      assert(arrival.disposition==Disposition::Inlet);
      Vector expected{};
      for (int d=0;d<3;++d) expected[d]=raw[i].position[d]+raw[i].age*raw[donor[i]].velocity[d];
      assert(arrival.endpoint==expected && arrival.owner==(expected[0]<3.25?0:ranks-1));
    }
    ++checked;
  }
  std::array<int,3> totals{rim,checked,changed};
  MPI_Allreduce(MPI_IN_PLACE,totals.data(),totals.size(),MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  const std::array<int,3> expectedTotals{1,5,4};
  assert(totals==expectedTotals);

  auto invalid=local;
  for (auto& d:invalid) if (d.species==0 && d.tile==22) d.weight*=2;
  RequireRefusal([&]{PermuteInlet(MPI_COMM_WORLD,invalid);});
  invalid=local;
  for (auto& d:invalid) if (d.species==0 && d.tile==22) d.tile=11;
  RequireRefusal([&]{PermuteInlet(MPI_COMM_WORLD,invalid);});
  std::vector<InletDraw> none;
  assert(PermuteInlet(MPI_COMM_WORLD,none)==0 && none.empty());

  // Each species chooses a different complete octant load, and local order
  // is reversed. The control retains even the two original list positions.
  std::array<LaunchDraw,8> octets{};
  for (int i=0;i<8;++i) {
    const int octant=7-i;
    octets[i]={octant,0,{.125*(octant&1),.125*(octant>>1&1),.125*(octant>>2)},
              {double(octant),.25*octant,-.5*octant},.125};
  }
  auto original=octets;
  PermuteLaunch(octets);
  assert(octets.front().velocity==original.back().velocity &&
         octets.back().velocity==original.front().velocity);
  for (int i=0;i<8;++i) {
    assert(octets[i].octant==original[i].octant && octets[i].position==original[i].position);
    if (i>0 && i<7) assert(octets[i].velocity==original[i].velocity);
  }
  // Both launch weights and species must be identical within the eight.
  octets[3].species=1;
  RequireRefusal([&]{PermuteLaunch(octets);});
  octets=original;
  octets[3].weight*=2;
  RequireRefusal([&]{PermuteLaunch(octets);});
  octets=original;
  octets[3].octant=0;
  RequireRefusal([&]{PermuteLaunch(octets);});
  if(rank==0)
    std::printf("P3 wind null PASS ranks=%d checked_draws=%d changed_draws=%d rim_losses=%d\n",
                ranks,totals[1],totals[2],totals[0]);
  MPI_Finalize();
}
