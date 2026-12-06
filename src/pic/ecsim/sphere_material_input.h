#pragma once
#include "../../general/input/amps_input.h"
#include "sphere_material.h"
#include <cmath>
#include <locale>
#include <sstream>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereMaterial {
// Own a resolved block of the normal AMPS .in grammar. Validate syntax and
// the physical parameter domain independently of any solver's capabilities.
// The homogeneous full Maxwell solver and an electrostatic material model
// need different constitutive/interface operators for the same input.
inline AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& value) {
  namespace In=AMPS::Input;
  if (block.Label()!="material: sphere") return In::ErrorAt(block.begin,"expected #begin material: sphere");
  auto status=In::RequireOnlyBlocks(block,{},"sphere material");
  if (!status.ok()) return status;
  Settings requested;
  for (const auto& item:block.assignments) {
    if (item.key=="particle_boundary") {
      if (item.value=="absorb") requested.particleBoundary=SphereParticleBoundary::Policy::Absorb;
      else if (item.value=="ambipolar") requested.particleBoundary=SphereParticleBoundary::Policy::Ambipolar;
      else return In::ErrorAt(item.where,"particle_boundary must be absorb or ambipolar",item.text);
      continue;
    }
    if (item.key!="relative_permittivity")
      return In::ErrorAt(item.where,"unknown sphere material key '"+item.key+"'",item.text);
    std::istringstream number(item.value);
    number.imbue(std::locale::classic());
    std::string extra;
    if (!(number>>requested.relativePermittivity) || (number>>extra) || !std::isfinite(requested.relativePermittivity) || requested.relativePermittivity<=0)
      return In::ErrorAt(item.where,"relative_permittivity must be one positive finite dimensionless number",item.text);
  }
  value=requested;
  return In::Status::OK();
}
}
