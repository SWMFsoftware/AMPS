// Link against the real configured AMPS archive and allocator. The
// rank-setting faults deliberately end through the ordinary fatal path.
// A successful exit in one of those modes is a test failure.
#include "pic.h"
#include "ecsim/amr_policy_input.h"
#include <iostream>

namespace A=PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies;
namespace I=AMPS::Input;
int main(int argc,char** argv) {
  PIC::InitMPI();
  if(argc!=3) return 2;
  const std::string mode=argv[1];
  A::Settings cfg;
  int bad=0;
  if(!PIC::ThisThread) {
    I::Document doc;
    auto status=I::ParseFile(argv[2],&doc);
    if(status.ok() && doc.root.blocks.size()==1) status=A::ParseBlock(doc.root.blocks[0],cfg);
    bad=!status.ok() || cfg.population!=A::Population::Adaptive;
  }
  MPI_Bcast(&bad,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if(bad) return 3;
  A::BroadcastSettings(cfg);
  if(mode=="roundtrip") {
    A::Settings local;
    I::Document doc;
    if(!I::ParseFile(argv[2],&doc).ok() || !A::ParseBlock(doc.root.blocks.at(0),local).ok() ||
       A::PopulationDigest(cfg)!=A::PopulationDigest(local)) bad=1;
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if(!bad && !PIC::ThisThread) std::cout<<"POPULATION_WIRE_PASS "<<A::PopulationReceipt(cfg)<<std::endl;
  } else if(mode=="twice") {
    A::Configure({});
    A::Configure({});
    return 4;
  } else {
    // Change a trailing binary64 field without touching the original five
    // settings. This must fail consensus even on a rank with no particles.
    if(mode=="different" && PIC::ThisThread==1) cfg.adaptive.mergeRatioMax+=.125;
    A::Configure(cfg);
    return 5;
  }
  MPI_Finalize();
  return bad;
}
