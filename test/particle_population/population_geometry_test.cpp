// Independent discrete geometry controls. Half-coarse-cell integer units
// make tangencies exact. For imposed B=(dx,dy,0) the line invariants are z
// and dy*x-dx*y. The latter has extrema +/-H*(|dx|+|dy|) on the square.
// This oracle does not use the production slab/interval algorithm.
#include "population_geometry.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace P=PIC::ParticlePopulation;
void Check(bool condition,const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

void Forecast(int n,int dx,int dy,std::array<int,4> expected) {
  int a=n/2,b=a+4,H=b+1;
  std::array<int,4> total{};
  for (int x=1-n;x<n;x+=2) for (int y=1-n;y<n;y+=2) for (int z=1-n;z<n;z+=2) {
    auto mask=P::CoarseRegions({x-1.,y-1.,z-1.},{x+1.,y+1.,z+1.},a,2);
    const bool down=x+1<=-b,side=x+1<=a && std::max(std::abs(y),std::abs(z))-1>=b;
    Check(mask.downstream==down && mask.lateral==side,"coarse region mismatch");
    if (!mask.combined()) continue;
    const bool clear=std::abs(z)>H || std::abs(dy*x-dx*y)>H*(std::abs(dx)+std::abs(dy));
    for (int sign:{1,-1}) {
      const auto result=P::BufferedLine({double(x),double(y),double(z)},{2,2,2},b,
                                       {double(sign*dx),double(sign*dy),0});
      Check(result==(clear ? P::LineTest::Clear : P::LineTest::Contact),"imposed line mismatch");
    }
    total[0]+=mask.downstream;
    total[1]+=mask.downstream && clear;
    ++total[2];
    total[3]+=clear;
  }
  Check(total==expected,"revision 3 geometry total");
  std::printf("C%d downstream=%d imposed_clear=%d combined=%d imposed_clear=%d\n",
              n,total[0],total[1],total[2],total[3]);
}

int main() {
  Forecast(16,0,1,{512,288,1632,608});
  Forecast(64,639,233,{57344,31732,152544,105674});
  // A central [4,12)^3 patch in a sixteen-cell cube. The direct oracle
  // dilates its integer intervals by d, including corners and edge layers.
  for (int depth:{1,2}) {
    int collar=0;
    auto covered=[](P::CellKey p) {
      return std::min({p.i,p.j,p.k})>=4 && std::max({p.i,p.j,p.k})<12;
    };
    for (unsigned i=0;i<16;++i) for (unsigned j=0;j<16;++j) for (unsigned k=0;k<16;++k) {
      P::CellKey p{0,i,j,k};
      if (covered(p)) continue;
      const bool chosen=P::InCoarseCollar(p,{16,16,16},depth,covered);
      const bool expected=int(std::min({i,j,k}))>=4-depth && int(std::max({i,j,k}))<12+depth;
      Check(chosen==expected,"coarse edge or corner collar");
      collar+=chosen;
    }
    Check(collar==(depth==1 ? 488 : 1216),"collar volume mismatch");
    Check(!P::InCoarseCollar({1,4,4,4},{16,16,16},depth,covered),"fine cell selected");
    Check(!P::InCoarseCollar({0,0,0,0},{8,8,8},depth,[](auto){return false;}),"uniform collar");
  }
  auto line=[](P::Vec c,P::Vec field){return P::BufferedLine(c,{2,2,2},1,field);};
  using Test=P::LineTest;
  const auto nan=std::numeric_limits<double>::quiet_NaN();
  Check(line({2,0,0},{0,0,1})==Test::Contact,"line in face");
  Check(line({2,2,0},{0,0,1})==Test::Contact,"line in edge");
  Check(line({0,4,2},{1,-1,0})==Test::Contact,"line touching one point");
  Check(line({0,std::nextafter(4.,5.),2},{1,-1,0})==Test::Clear,"just outside");
  Check(line({0,std::nextafter(4.,3.),2},{1,-1,0})==Test::Contact,"just inside");
  Check(line({3,0,0},{0,0,1})==Test::Clear && line({3,0,0},{1,0,0})==Test::Contact,
        "local field veto independent of imposed field");
  Check(line({3,0,0},{0,0,0})==Test::Invalid && line({3,0,0},{0,nan,0})==Test::Invalid,
        "invalid field did not veto");
  Check(P::ClosedSphereCell({1,-1,-1},{2,1,1},1),"tangent cell");
  Check(P::ClosedSphereCell({1,2,2},{2,3,3},3),"touching corner");
  Check(!P::ClosedSphereCell({1,2,2},{2,3,3},2.99),"exterior cell");
  Check(P::ClosedSphereSegment({-2,0,0},{2,0,0},1),"diametric crossing");
  Check(P::ClosedSphereSegment({-2,1,0},{2,1,0},1),"tangent crossing");
  Check(!P::ClosedSphereSegment({1.01,0,0},{2,0,0},1),"contact behind segment");
  Check(!P::ClosedSphereSegment({2,0,0},{2,0,0},1),"exterior zero segment");
  Check(P::ClosedSphereSegment({0,0,0},{0,0,0},1),"interior zero segment");
  std::puts("POPULATION_GEOMETRY_PASS");
}
