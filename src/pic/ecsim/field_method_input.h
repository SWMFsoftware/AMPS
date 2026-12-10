#pragma once

#include "../../general/input/amps_input.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM {
enum class FieldMethod { Native, EdgeFace, CompositeNodal, ReconstructedSlab, Reconstructed3D };

inline const char* FieldMethodName(FieldMethod method) {
  switch (method) {
    case FieldMethod::Native: return "native";
    case FieldMethod::EdgeFace: return "edge-face";
    case FieldMethod::CompositeNodal: return "composite-nodal";
    case FieldMethod::Reconstructed3D: return "whole-edge-reconstructed";
    case FieldMethod::ReconstructedSlab: return "whole-edge-reconstructed-slab";
  }
  return "unknown";
}

// This block selects the spatial discretization. The existing field_solver
// block owns filter settings and linear_solver owns the iteration budget.
inline AMPS::Input::Status ParseFieldMethod(const AMPS::Input::Block& block, FieldMethod& method,
                                            bool allowSlabPrototype=false) {
  namespace In = AMPS::Input;
  if (block.Label() != "ecsim_method: full_orbit")
    return In::ErrorAt(block.begin, "expected #begin ecsim_method: full_orbit");
  auto status = In::RequireOnlyBlocks(block, {}, "ECSIM method");
  if (!status.ok()) return status;
  const auto* setting = block.Find("method");
  if (block.assignments.size() != 1 || !setting)
    return In::ErrorAt(block.begin, "expected one ECSIM method assignment");
  for (const auto value : {FieldMethod::Native, FieldMethod::EdgeFace, FieldMethod::CompositeNodal}) {
    if (setting->value == FieldMethodName(value)) {
      method = value;
      return In::Status::OK();
    }
  }
  for (auto candidate:{FieldMethod::ReconstructedSlab,FieldMethod::Reconstructed3D}) if (allowSlabPrototype && setting->value==FieldMethodName(candidate)) {
    method=candidate;
    return In::Status::OK();
  }
  return In::ErrorAt(setting->where, "unknown ECSIM method '" + setting->value + "'", setting->text);
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM
