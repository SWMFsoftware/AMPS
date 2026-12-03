#ifndef AMPS_ECSIM_FILTER_INPUT_H
#define AMPS_ECSIM_FILTER_INPUT_H

#include "../../general/input/amps_input.h"
#include "filter_library.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter {

// Owner of a resolved #begin field_solver: ecsim block in a general AMPS
// document. An application can dispatch its other blocks independently.
// Parse into a candidate so a typo or an invalid combination never leaves
// a half-applied selection. Locations include the original include file.
inline AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& output) {
  namespace In=AMPS::Input;
  if (block.kind!="field_solver" || block.name!="ecsim")
    return In::ErrorAt(block.begin,"expected #begin field_solver: ecsim");
  auto status=In::RequireOnlyBlocks(block,{},"ECSIM spatial filter");
  if (!status.ok()) return status;
  Settings settings;
  for (const auto& item:block.assignments) {
    if (item.key=="filter") {
      const auto* entry=Library::Find(item.value);
      if (!entry) return In::ErrorAt(item.where,"unknown ECSIM spatial filter '"+item.value+"'",item.text);
      settings.kind=entry->kind;
    }
    else if (item.key=="seam_axis") {
      if (item.value=="x") settings.axis=Axis::X;
      else if (item.value=="y") settings.axis=Axis::Y;
      else if (item.value=="z") settings.axis=Axis::Z;
      else return In::ErrorAt(item.where,"expected seam_axis = x, y or z",item.text);
    }
    else return In::ErrorAt(item.where,"unknown ECSIM field_solver key '"+item.key+"'",item.text);
  }
  if (!block.Find("filter")) return In::ErrorAt(block.begin,"missing required filter assignment");
  if (const char* error=Library::Validate(settings)) {
    const auto* axis=block.Find("seam_axis");
    return In::ErrorAt(axis ? axis->where : block.begin,error);
  }
  output=settings;
  return In::Status::OK();
}
}
#endif
