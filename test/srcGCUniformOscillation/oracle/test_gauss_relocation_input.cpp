#include "gauss_relocation_input.h"

#include <iostream>
#include <stdexcept>

namespace In=AMPS::Input;
namespace Gauss=PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection;

// This test runs without mesh construction or MPI. Range checks involving
// the packet timestep and cross-rank agreement belong to the linked driver.
namespace {
In::Status Parse(const std::string& body,Gauss::PilotInput& config) {
  In::Document doc;
  auto status=In::ParseText("#begin gauss_relocation: ecsim\n"+body+"#end gauss_relocation\n",
                            "cutoff-test.in",".",&doc);
  if(!status.ok()) return status;
  return Gauss::ParsePilotBlock(doc.root.blocks.at(0),config);
}

void Require(bool pass,const std::string& reason) {
  if(!pass) throw std::runtime_error(reason);
}
}

int main() {
  try {
    const std::string enabled="method = bounded-fit\n"
      "movable_species = electrons-and-ions\n"
      "cadence = 0.125\n"
      "budget_file = budget.txt\n";
    Gauss::PilotInput config;
    Require(Parse(enabled,config).ok() && config.enabled && config.lastCorrectionEvent==0,
            "omitting the cutoff must preserve the unlimited schedule");
    Require(Parse(enabled+"last_correction_event = 06\n",config).ok() && config.lastCorrectionEvent==6,
            "a positive integer must be normalized as an opportunity index");
    for(const std::string invalid:{"0","-1","6.0","1e1","2147483648","6 7"}) {
      Require(!Parse(enabled+"last_correction_event = "+invalid+"\n",config).ok(),
              "accepted invalid cutoff "+invalid);
      Require(config.lastCorrectionEvent==6,"a failed parse overwrote the previous settings");
    }
    Require(!Parse(enabled+"last_correction_event = 1\nlast_correction_event = 2\n",config).ok(),
            "accepted two cutoffs");
    Require(!Parse("method = off\nlast_correction_event = 2\n",config).ok(),
            "accepted a cutoff in OFF mode");
    Require(!Parse(enabled+"last_correction_step = 2\n",config).ok(),
            "accepted an unknown key");
    Require(Parse("method = off\n",config).ok() && !config.enabled && config.lastCorrectionEvent==0,
            "OFF mode inherited the earlier cutoff");
    std::cout<<"Gauss relocation cutoff parser controls passed\n";
  }
  catch(const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
