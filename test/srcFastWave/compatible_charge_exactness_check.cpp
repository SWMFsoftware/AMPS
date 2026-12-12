// Stand-alone compact export of the same AMPS compatible-gradient and
// curl assembly used by the linked charged-cavity control. No mass or
// field solver is invoked here: the independent scorer takes these
// coefficient rows and measures the homogeneous Dirichlet ranks.
#include <mpi.h>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace PIC { const int ThisThread=0; }
#define MPI_GLOBAL_COMMUNICATOR MPI_COMM_WORLD
[[noreturn]] void exit(int,const char*,const char* reason) { throw std::runtime_error(reason); }

#include "ecsim/compatible_electrostatics.h"

int main(int argc,char** argv) {
  namespace C=LinkedCochainAMR;
  namespace Q=C::CompatibleElectrostatics;
  if (argc!=2) return 2;
  const std::string_view kind=argv[1];
  if (kind!="uniform" && kind!="central" && kind!="wall") return 2;
  constexpr int size=12;
  std::vector<C::Leaf> leaves;
  for (int x=0;x<size;x+=4) for (int y=0;y<size;y+=4) for (int z=0;z<size;z+=4) {
    // One coarse block is split into all eight fine leaves. The interior
    // and wall cases have identical counts but different intersections
    // between the nonconforming trace and the Dirichlet boundary.
    const bool refine=(kind=="central" && x==4 && y==4 && z==4) ||
        (kind=="wall" && x==0 && y==4 && z==4);
    const int width=refine ? 2 : 4;
    for (int a=0;a<4;a+=width) for (int b=0;b<4;b+=width) for (int c=0;c<4;c+=width)
      leaves.push_back({{x+a,y+b,z+c},width,0,{}});
  }
  const C::Complex complex(std::move(leaves));
  const Q::Box box{{0,0,0},{size,size,size}};
  std::cout.precision(17);
  std::cout<<"shape";
  for (int d=0;d<3;++d) std::cout<<' '<<complex.degrees[d].keys.size();
  std::cout<<'\n';
  for (int d=0;d<2;++d) {
    for (std::size_t i=0;i<complex.degrees[d].keys.size();++i)
      if (box.Prescribed(complex.degrees[d].keys[i])) std::cout<<"fixed "<<d<<' '<<i<<'\n';
    for (std::size_t i=0;i<complex.global[d].size();++i)
      for (const auto& [j,a]:complex.global[d][i])
        std::cout<<"entry "<<d<<' '<<i<<' '<<j<<' '<<a<<'\n';
  }
}
