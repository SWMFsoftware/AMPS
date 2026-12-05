#pragma once
#include "../../general/input/amps_input.h"
#include "magnetic_reconstruction.h"
#include <locale>
#include <sstream>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
// This owner consumes a resolved block from the normal runtime grammar.
// Required keys make the time level, spatial policy and the three fixed
// dimensionless speeds explicit. Validation is shared with the direct API.
inline AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& out) {
  namespace In=AMPS::Input;
  if (block.kind!="magnetic_diffusion" || !block.name.empty())
    return In::ErrorAt(block.begin,"expected an unnamed magnetic_diffusion block");
  auto status=In::RequireOnlyBlocks(block,{},"magnetic_diffusion");
  if (!status.ok()) return status;
  Settings candidate;
  for (const auto& item:block.assignments) {
    if (item.key=="time") {
      if (item.value=="off") candidate.time=TimeTreatment::Off;
      else if (item.value=="lagged") candidate.time=TimeTreatment::Lagged;
      else if (item.value=="midpoint") candidate.time=TimeTreatment::Midpoint;
      else return In::ErrorAt(item.where,"unknown magnetic time treatment",item.text);
    } else if (item.key=="space") {
      if (item.value=="constant") candidate.space=Spatial::Constant;
      else if (item.value=="minmod") candidate.space=Spatial::Minmod;
      else if (item.value=="mc") candidate.space=Spatial::MC;
      else return In::ErrorAt(item.where,"unknown magnetic reconstruction",item.text);
    } else if (item.key=="fixed_speed_over_c") {
      std::istringstream input(item.value);
      input.imbue(std::locale::classic());
      auto& a=candidate.speedOverC;
      std::string extra;
      if (!(input>>a[0]>>a[1]>>a[2]) || (input>>extra))
        return In::ErrorAt(item.where,"expected three space-separated fixed speeds a_d/c",item.text);
    } else return In::ErrorAt(item.where,"unknown magnetic_diffusion key",item.text);
  }
  if (!block.Find("time") || !block.Find("space") || !block.Find("fixed_speed_over_c"))
    return In::ErrorAt(block.begin,"magnetic_diffusion requires time, space and fixed_speed_over_c");
  if (const char* error=Validate(candidate)) return In::ErrorAt(block.begin,error);
  out=candidate;
  return In::Status::OK();
}
}
