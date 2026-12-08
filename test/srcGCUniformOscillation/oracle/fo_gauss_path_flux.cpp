// Standalone adapter for the existing direct-centre CIC transport kernel.
// Positional paths come from the linked periodic mover trace. The transfer
// binary holds species x physical cell x positive coordinate direction,
// with the face at the low end of that cell. Values are signed NORM charge.
#include "centre_charge_transport.h"
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeTransport::Grid;
using PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeTransport::Point;
using PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeTransport::Index;

int main(int argc,char** argv) {
  if(argc!=3) return 2;
  try {
    constexpr int side=16, cells=side*side*side, markers=2*(side-2)*side*side;
    const Grid mesh({0.,0.,0.},{.5,.5,.5},{side,side,side},{true,true,true});
    std::ifstream input(argv[1],std::ios::binary);
    std::ofstream output(argv[2],std::ios::binary);
    if(!input || !output) throw std::runtime_error("cannot open taper flux stream");
    for(int step=0;step<128;++step) {
      std::vector<double> transfer(2*cells*3);
      for(int p=0;p<markers;++p) {
        // Keep the image-consistent endpoint for a wrapped trajectory.
        // Species and charge are explicit so swapping an ID cannot silently
        // assign one sign to the other species' current.
        std::array<double,8> record{};
        input.read(reinterpret_cast<char*>(record.data()),sizeof(record));
        if(!input || !(record[0]==0. || record[0]==1.) ||
            !((record[0]==0. && record[1]<0.) || (record[0]==1. && record[1]>0.)))
          throw std::runtime_error("invalid or truncated taper path");
        const int sp=static_cast<int>(record[0]);
        mesh.Segment(Point{record[2],record[3],record[4]},Point{record[5],record[6],record[7]},record[1],
            [&](int d,const Index& face,double value) {
          const int index=face[0]+side*(face[1]+side*face[2]);
          transfer[3*(sp*cells+index)+d]+=value;
        });
      }
      output.write(reinterpret_cast<const char*>(transfer.data()),transfer.size()*sizeof(double));
      if(!output) throw std::runtime_error("incomplete taper face transfer");
    }
    if(input.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("extended taper path stream");
    output.close();
    if(!output) throw std::runtime_error("failed to close taper face transfer");
  } catch(const std::exception& e) {
    std::cerr<<"taper path flux: "<<e.what()<<'\n';
    return 2;
  }
}
