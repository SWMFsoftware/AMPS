// amps_mhd_reference_cylindrical/grid.hpp
//
// Uniform (R, z) mesh description and the bounds-aware 2-D array used by the
// independent cylindrical ideal-MHD reference (proposal v3, Section 12 item 2
// and Appendix B2).
//
// Geometry and units
//   * Cylindrical coordinates (R, phi, z), right-handed, axisymmetric
//     (d/dphi = 0).  R and z are in metres, laboratory (inertial) frame.
//   * Cell (i, j) spans [r_min + i dr, r_min + (i+1) dr] x
//     [z_min + j dz, z_min + (j+1) dz], i = 0..nr-1, j = 0..nz-1.
//   * Node (f, m) is the cell corner (r_min + f dr, z_min + m dz); cell (i, j)
//     has the corners (i, j), (i+1, j), (i, j+1), (i+1, j+1).  An "R-face" f
//     is the cylinder R = r_min + f dr between the cells f-1 and f; a
//     "z-face" m is the plane z = z_min + m dz between the cells m-1 and m.
//   * kGhostLayers layers of exterior cells surround the domain; indices of
//     exterior cells are negative or >= nr (nz).  The axis R = 0 is never part
//     of the mesh: the innermost exterior node must have R > 0.
//
// Independence: written without reading or including the solver under test.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_GRID_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_GRID_HPP

#include <cstddef>
#include <string>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

/// Number of exterior ("ghost") cell layers on every side.  Three layers are
/// exactly what the widest stencils need: the fifth-order face reconstruction
/// reaches three cells across a boundary face, and the sixth-order nodal
/// derivative of the flux function reaches three nodes beyond a boundary node
/// (see solver.cpp for the per-operator index ranges).
inline constexpr int kGhostLayers = 3;

/// Uniform axisymmetric mesh.  All lengths in metres.
struct GridSpec {
  double r_min_m = 0.0;  ///< inner domain radius, > kGhostLayers * dr
  double r_max_m = 0.0;  ///< outer domain radius
  double z_min_m = 0.0;  ///< lower axial bound
  double z_max_m = 0.0;  ///< upper axial bound
  int nr = 0;            ///< interior cells along R
  int nz = 0;            ///< interior cells along z

  double dr_m() const { return (r_max_m - r_min_m) / nr; }
  double dz_m() const { return (z_max_m - z_min_m) / nz; }
  /// Radius of node / R-face f (f may address exterior nodes).
  double r_node_m(int f) const { return r_min_m + f * dr_m(); }
  /// Axial position of node / z-face m.
  double z_node_m(int m) const { return z_min_m + m * dz_m(); }
  /// Radius of the centre of cell column i.
  double r_center_m(int i) const { return r_min_m + (i + 0.5) * dr_m(); }
  /// Axial position of the centre of cell row j.
  double z_center_m(int j) const { return z_min_m + (j + 0.5) * dz_m(); }
};

/// Throws ReferenceError(kInvalidInput) unless the mesh is finite, has at
/// least 2*kGhostLayers interior cells per direction and keeps every exterior
/// node at R > 0.
void ValidateGrid(const GridSpec& grid);

/// Dense 2-D array of doubles addressed by signed (i, j) on the half-open
/// index box [ilo, ihi) x [jlo, jhi).  Storage is row-major with j fastest.
/// When AMHD_CYLINDRICAL_BOUNDS_CHECK is defined (Debug builds) every access
/// is range checked and a violation throws ReferenceError(kInternalConsistency);
/// otherwise the accessor is unchecked.
class Array2D {
 public:
  Array2D() = default;
  Array2D(int ilo, int ihi, int jlo, int jhi);

  double& operator()(int i, int j) {
#ifdef AMHD_CYLINDRICAL_BOUNDS_CHECK
    Check(i, j);
#endif
    return data_[static_cast<std::size_t>(i - ilo_) * nj_ +
                 static_cast<std::size_t>(j - jlo_)];
  }
  const double& operator()(int i, int j) const {
#ifdef AMHD_CYLINDRICAL_BOUNDS_CHECK
    Check(i, j);
#endif
    return data_[static_cast<std::size_t>(i - ilo_) * nj_ +
                 static_cast<std::size_t>(j - jlo_)];
  }

  int ilo() const { return ilo_; }
  int ihi() const { return ihi_; }
  int jlo() const { return jlo_; }
  int jhi() const { return jhi_; }
  void Fill(double value);
  std::vector<double>& raw() { return data_; }
  const std::vector<double>& raw() const { return data_; }

 private:
  void Check(int i, int j) const;

  int ilo_ = 0, ihi_ = 0, jlo_ = 0, jhi_ = 0;
  std::size_t nj_ = 0;
  std::vector<double> data_;
};

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_GRID_HPP
