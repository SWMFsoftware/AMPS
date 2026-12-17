// Export the production periodic corner trace and curl for the WK
// enriched-space preflight. The oracle constructs all constraint and
// scalar-potential rows independently from this physical-leaf chart.
#include "composite_nodal.h"

#include <fstream>
#include <iomanip>

namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace N=ECSIM::CompositeNodal;

int main(int argc,char** argv) {
  if(argc!=2) return 2;
  std::ofstream output(argv[1]);
  if(!output) return 2;
  output<<std::setprecision(17);
  for(int fixture=0;fixture<4;++fixture) {
    const bool mixed=fixture==3;
    const int side=4+fixture+int(mixed);
    const int base=mixed ? 2 : 1;
    std::vector<N::Leaf> leaves;
    for(int i=0;i<side;i+=base) for(int j=0;j<side;j+=base)
      for(int k=0;k<side;k+=base) {
        // Put a refined patch against all three lower seams. The AMR
        // operator receives real leaves only and identifies image keys.
        if(mixed && i<4 && j<4 && k<4) {
          for(int a=0;a<2;++a) for(int b=0;b<2;++b) for(int c=0;c<2;++c)
            leaves.push_back({{i+a,j+b,k+c},1});
        } else leaves.push_back({{i,j,k},base});
      }
    const N::Operator op(leaves,1.,base,{{side,side,side},{}});
    output<<"CHART "<<side<<' '<<base<<'\n';
    for(std::size_t i=0;i<op.nodes.size();++i) {
      const auto& x=op.nodes[i];
      output<<"N "<<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<op.volume[3*i]<<'\n';
    }
    for(std::size_t l=0;l<leaves.size();++l) {
      const auto& cell=leaves[l];
      output<<"L "<<cell.lower[0]<<' '<<cell.lower[1]<<' '<<cell.lower[2]<<' '<<cell.width<<'\n';
      for(unsigned c=0;c<8;++c)
        for(const auto& [i,w]:op.CornerTrace(l)[c])
          output<<"P "<<8*l+c<<' '<<i<<' '<<w<<'\n';
      for(int d=0;d<3;++d)
        for(const auto& [i,w]:op.CurlRows(l)[d])
          if(w!=0.) output<<"C "<<3*l+d<<' '<<i<<' '<<w<<'\n';
    }
    output<<"END\n";
  }
  return output ? 0 : 2;
}
