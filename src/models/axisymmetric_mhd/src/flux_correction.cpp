// flux_correction.cpp -- registry of stage-flux corrections and the shared
// counters.  The built-in correction itself is in corrections/shock_layer.cpp.
#include "amps_mhd/flux_correction.hpp"

#include <algorithm>
#include <utility>

#include "amps_mhd/face_solver.hpp"
#include "corrections/builtin_corrections.hpp"

namespace AMPS::MHD {

namespace {
const char* const kNone = "none";
const char* const kShockLayer = "shock-layer";
}  // namespace

void FluxCorrectionStats::Add(const FluxCorrectionStats& o) {
  calls += o.calls;
  seed_faces += o.seed_faces;
  layers_found += o.layers_found;
  layers_corrected += o.layers_corrected;
  faces_corrected += o.faces_corrected;
  rejected_length += o.rejected_length;
  rejected_at_line_end += o.rejected_at_line_end;
  rejected_jump_conditions += o.rejected_jump_conditions;
  rejected_wave_family += o.rejected_wave_family;
  rejected_weak += o.rejected_weak;
  rejected_slow_in_grid += o.rejected_slow_in_grid;
  rejected_degenerate += o.rejected_degenerate;
  max_weight = std::max(max_weight, o.max_weight);
  max_accepted_residual = std::max(max_accepted_residual, o.max_accepted_residual);
  longest_layer_faces = std::max(longest_layer_faces, o.longest_layer_faces);
}

std::string ShockLayerParameters::Validate() const {
  if (!(seed_compression > 0.0 && std::isfinite(seed_compression)))
    return "seed_compression must be finite and positive";
  if (half_width_faces < 1 || half_width_faces > 8) return "half_width_faces must lie in [1, 8]";
  if (neighbourhood_faces < 2 * half_width_faces + 1 || neighbourhood_faces > 64)
    return "neighbourhood_faces must lie in [2 half_width_faces + 1, 64]";
  if (!(outside_full > 0.0 && outside_zero > outside_full && std::isfinite(outside_zero)))
    return "need 0 < outside_full < outside_zero";
  if (pad_cells < 0 || pad_cells > 8) return "pad_cells must lie in [0, 8]";
  if (!(residual_full > 0.0 && residual_zero > residual_full && std::isfinite(residual_zero)))
    return "need 0 < residual_full < residual_zero";
  if (!(min_grid_speed >= 0.0 && std::isfinite(min_grid_speed)))
    return "min_grid_speed must be finite and non-negative";
  return std::string();
}

Result<FluxCorrectionPtr> MakeShockLayerCorrection(const std::string& name,
                                                   const ShockLayerParameters& parameters) {
  const char* op = "MakeShockLayerCorrection";
  if (!IsValidFluxCorrectionName(name))
    return MakeError(Code::invalid_input, op, "invalid or reserved correction name '" + name + "'");
  if (name == kShockLayer)
    return MakeError(Code::invalid_input, op,
                     "'shock-layer' names the built-in correction with frozen parameters");
  const std::string why = parameters.Validate();
  if (!why.empty()) return MakeError(Code::invalid_input, op, why);
  return detail::MakeShockLayer(name, parameters);
}

std::vector<FluxCorrectionPtr> BuiltinFluxCorrections() {
  // Function-local static: created on first use, shared thereafter.
  static const FluxCorrectionPtr shock_layer = detail::MakeShockLayer(kShockLayer, ShockLayerParameters());
  return {shock_layer};
}

bool IsValidFluxCorrectionName(const std::string& name) {
  return name != kNone && IsValidFaceSolverName(name);  // same key rule; "none" is reserved
}

FluxCorrectionRegistry::FluxCorrectionRegistry() {
  for (const FluxCorrectionPtr& c : BuiltinFluxCorrections()) corrections_[c->Name()] = c;
}

FluxCorrectionRegistry& FluxCorrectionRegistry::Global() {
  static FluxCorrectionRegistry registry;
  return registry;
}

Status FluxCorrectionRegistry::Register(FluxCorrectionPtr correction) {
  const char* op = "FluxCorrectionRegistry::Register";
  if (!correction) return MakeError(Code::invalid_input, op, "null correction");
  const std::string name = correction->Name();
  if (!IsValidFluxCorrectionName(name))
    return MakeError(Code::invalid_input, op,
                     "invalid or reserved correction name '" + name +
                         "' (1-64 characters: a lower-case letter, then lower-case letters, digits, "
                         "'_', '-' or '.'; 'none' is reserved)");
  std::lock_guard<std::mutex> lock(mutex_);
  if (corrections_.count(name) != 0)
    return MakeError(Code::invalid_input, op, "a correction named '" + name + "' is already registered");
  corrections_[name] = std::move(correction);
  return Status();
}

Result<FluxCorrectionPtr> FluxCorrectionRegistry::Find(const std::string& name) const {
  if (name == kNone) return FluxCorrectionPtr();  // no correction
  std::lock_guard<std::mutex> lock(mutex_);
  const auto it = corrections_.find(name);
  if (it != corrections_.end()) return it->second;
  std::string known = kNone;
  for (const auto& kv : corrections_) known += ", " + kv.first;
  return MakeError(Code::invalid_input, "FluxCorrectionRegistry::Find",
                   "unknown flux correction '" + name + "'; registered: " + known);
}

std::vector<std::string> FluxCorrectionRegistry::Names() const {
  std::lock_guard<std::mutex> lock(mutex_);
  std::vector<std::string> out{kNone};
  for (const auto& kv : corrections_) out.push_back(kv.first);
  return out;
}

Result<FluxCorrectionPtr> FindFluxCorrection(const std::string& name) {
  return FluxCorrectionRegistry::Global().Find(name);
}

}  // namespace AMPS::MHD
