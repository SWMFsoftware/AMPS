#pragma once

#include "../../general/input/amps_input.h"
#include "bounded_composite_nodal.h"
#include <sstream>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedMagnetic {

// The external boundary is a property of the physical box. In particular,
// "downstream" is x-min only for the wind travelling in the -x direction.
// Explicit Cartesian faces also support oblique flow and translated boxes.
inline AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& output) {
  namespace In=AMPS::Input;
  if(block.Label()!="bounded_magnetic: ecsim")
    return In::ErrorAt(block.begin,"expected #begin bounded_magnetic: ecsim");
  auto status=In::RequireOnlyBlocks(block,{},"bounded magnetic gather");
  if(!status.ok()) return status;
  if(block.assignments.empty())
    return In::ErrorAt(block.begin,"bounded_magnetic requires boundary or reconstruction");

  // Parse into a fresh value. One omitted key takes its historical
  // default, and a syntax error cannot partially change a running policy.
  Settings requested;
  for(const auto& item:block.assignments) {
    if(item.key=="boundary") {
      if(item.value=="interior-average") continue;
      if(item.value=="prescribed") {
        requested.prescribedFaces=AllFaces;
        continue;
      }
      std::istringstream words(item.value);
      std::string face;
      constexpr const char* names[]={"x-min","x-max","y-min","y-max","z-min","z-max"};
      while(words>>face) {
        unsigned bit=0;
        for(unsigned i=0;i<6;++i) if(face==names[i]) bit=1u<<i;
        if(!bit || (requested.prescribedFaces&bit))
          return In::ErrorAt(item.where,"unknown or duplicate bounded magnetic face",item.text);
        requested.prescribedFaces|=bit;
      }
      if(!requested.prescribedFaces)
        return In::ErrorAt(item.where,"missing bounded magnetic boundary",item.text);
    } else if(item.key=="reconstruction") {
      if(item.value=="constrained") requested.reconstruction=Reconstruction::Constrained;
      else if(item.value=="level-local") requested.reconstruction=Reconstruction::LevelLocal;
      else return In::ErrorAt(item.where,"expected constrained or level-local",item.text);
    } else return In::ErrorAt(item.where,"unknown bounded_magnetic key",item.text);
  }
  output=requested;
  return In::Status::OK();
}
}
