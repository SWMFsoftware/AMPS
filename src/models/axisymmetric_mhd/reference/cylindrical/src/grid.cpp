// grid.cpp -- mesh validation and the bounds-aware 2-D array (see grid.hpp).

#include "amps_mhd_reference_cylindrical/grid.hpp"

#include <cmath>
#include <string>

namespace AMPS::MHD::Reference::Cylindrical {

void ValidateGrid(const GridSpec& g) {
  const char* where = "Cylindrical::ValidateGrid";
  if (!std::isfinite(g.r_min_m) || !std::isfinite(g.r_max_m) ||
      !std::isfinite(g.z_min_m) || !std::isfinite(g.z_max_m))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "domain bounds must be finite");
  if (!(g.r_max_m > g.r_min_m) || !(g.z_max_m > g.z_min_m))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "domain must have r_max > r_min and z_max > z_min");
  // The widest stencil of an interior update spans 2*kGhostLayers + 1 cells;
  // fewer interior cells would make opposite exterior layers overlap it.
  if (g.nr < 2 * kGhostLayers || g.nz < 2 * kGhostLayers)
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need at least " + std::to_string(2 * kGhostLayers) +
                             " cells per direction, got nr=" +
                             std::to_string(g.nr) + " nz=" + std::to_string(g.nz));
  // The scheme divides by the radius of every exterior node and cell centre.
  if (!(g.r_node_m(-kGhostLayers) > 0.0))
    throw ReferenceError(
        ErrorKind::kInvalidInput, where,
        "the axis R = 0 must lie outside the exterior layers: r_min - " +
            std::to_string(kGhostLayers) + "*dr = " +
            std::to_string(g.r_node_m(-kGhostLayers)) + " m is not positive");
}

Array2D::Array2D(int ilo, int ihi, int jlo, int jhi)
    : ilo_(ilo), ihi_(ihi), jlo_(jlo), jhi_(jhi) {
  if (ihi < ilo || jhi < jlo)
    throw ReferenceError(ErrorKind::kInternalConsistency, "Cylindrical::Array2D",
                         "negative extent");
  nj_ = static_cast<std::size_t>(jhi - jlo);
  data_.assign(static_cast<std::size_t>(ihi - ilo) * nj_, 0.0);
}

void Array2D::Fill(double value) { data_.assign(data_.size(), value); }

void Array2D::Check(int i, int j) const {
  if (i < ilo_ || i >= ihi_ || j < jlo_ || j >= jhi_)
    throw ReferenceError(
        ErrorKind::kInternalConsistency, "Cylindrical::Array2D",
        "index (" + std::to_string(i) + ", " + std::to_string(j) +
            ") outside [" + std::to_string(ilo_) + ", " + std::to_string(ihi_) +
            ") x [" + std::to_string(jlo_) + ", " + std::to_string(jhi_) + ")");
}

}  // namespace AMPS::MHD::Reference::Cylindrical
