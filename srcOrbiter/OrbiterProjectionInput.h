#ifndef AMPS_ORBITER_PROJECTION_INPUT_H
#define AMPS_ORBITER_PROJECTION_INPUT_H

#include <charconv>
#include <string>

#include "ProjectionRaster.h"
#include "src/general/input/amps_input.h"

namespace Orbiter {
namespace Projection {

// Projection only determines the area used to normalize drag. Keep its
// input separate from the inflow and wall selections so a comparison can
// change the raster without changing particle transport or random seeds.
struct InputSettings {
  bool Configured = false;
  bool PixelCenter = false;
  int Pixels = DefaultPixels;
  bool WriteMap = true;
};

// The resolver retains the optional common block in the canonical input
// used for MPI agreement. Parsing is side-effect free, including during
// --check-input and --check-all. Installation occurs only after collective
// validation of the resolved selection.
inline AMPS::Input::Status ParseInput(const AMPS::Input::Block* block,
                                     InputSettings* settings) {
  namespace In = AMPS::Input;
  InputSettings parsed;
  if (block == nullptr) {
    *settings = parsed;
    return In::Status::OK();
  }
  if (!block->name.empty()) {
    return In::ErrorAt(block->begin, "the projection block must be unnamed");
  }
  const auto structure = In::RequireOnlyBlocks(*block, {}, "the Orbiter projection settings");
  if (!structure.ok()) return structure;

  parsed.Configured = true;
  for (const auto& field : block->assignments) {
    if (field.key == "method") {
      if (field.value != "legacy" && field.value != "pixel_center") {
        return In::ErrorAt(field.where, "projection.method must be legacy or pixel_center", field.text);
      }
      parsed.PixelCenter = field.value == "pixel_center";
    }
    else if (field.key == "pixels") {
      // A grid dimension is a bounded decimal integer. from_chars rejects
      // fractional and nonfinite values without conversion or rounding.
      const char* end = field.value.data() + field.value.size();
      const auto result = std::from_chars(field.value.data(), end, parsed.Pixels);
      if (result.ec != std::errc{} || result.ptr != end ||
          parsed.Pixels < MinPixels || parsed.Pixels > MaxPixels) {
        return In::ErrorAt(field.where, "projection.pixels must be an integer in [" +
            std::to_string(MinPixels) + ", " + std::to_string(MaxPixels) + "]", field.text);
      }
    }
    else if (field.key == "write_map") {
      if (field.value != "true" && field.value != "false") {
        return In::ErrorAt(field.where, "projection.write_map must be true or false", field.text);
      }
      parsed.WriteMap = field.value == "true";
    }
    else {
      return In::ErrorAt(field.where, "unknown projection key '" + field.key + "'", field.text);
    }
  }
  // Old reference runs used a fixed resolution. Alternate dimensions
  // are supported by the center-sampled method and its bounded indexing.
  const auto* pixels = block->Find("pixels");
  if (parsed.PixelCenter && pixels == nullptr) {
    parsed.Pixels = DefaultPixelCenterPixels;
  }
  if (!parsed.PixelCenter && pixels != nullptr && parsed.Pixels != DefaultPixels) {
    return In::ErrorAt(pixels->where, "legacy projection requires pixels = " +
                       std::to_string(DefaultPixels), pixels->text);
  }

  *settings = parsed;
  return In::Status::OK();
}

inline void ApplyInput(const InputSettings& settings) {
  Configured = settings.Configured;
  PixelCenter = settings.PixelCenter;
  Pixels = settings.Pixels;
  WriteMap = settings.WriteMap;
}

}  // namespace Projection
}  // namespace Orbiter

#endif
