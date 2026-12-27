// src/corrections/builtin_corrections.hpp -- factories of the built-in flux
// corrections (private to the library; applications obtain the instances
// through BuiltinFluxCorrections() or the registry).
#pragma once

#include <string>

#include "amps_mhd/flux_correction.hpp"

namespace AMPS::MHD::detail {

// The shock-layer correction under `name` with the given parameters.  No
// validation: callers are BuiltinFluxCorrections() (frozen defaults) and
// MakeShockLayerCorrection (validated).
FluxCorrectionPtr MakeShockLayer(const std::string& name, const ShockLayerParameters& parameters);

}  // namespace AMPS::MHD::detail
