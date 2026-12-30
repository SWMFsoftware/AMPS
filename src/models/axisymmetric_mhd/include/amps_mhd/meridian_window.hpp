// amps_mhd/meridian_window.hpp -- a rectangle of cells of a meridian mesh,
// addressed by its own indices.
//
// What it is
// ----------
// A MeridianWindow names the cells
//     [i0, i0 + nr) x [j0, j0 + ntheta)
// of a MeridianMesh.  Its cell (i, j) is the cell (i0 + i, j0 + j) of the
// mesh; its radial face i_face is the face i0 + i_face of the mesh, and the
// same holds for conical faces and edges.  The window with i0 = j0 = 0 and
// the sizes of the mesh is the mesh itself (MeridianWindow::Whole).
//
// Why it exists
// -------------
// The two-dimensional solver works on pieces of a mesh
// (PARALLELIZATION_PROPOSAL_v1.md, Sections 4.2 and 4.10; DECISIONS.md items
// 67 and 71).  A piece stores its arrays by its own indices and reads the
// geometry of the whole mesh through a window.  With one piece the window is
// the whole mesh.
//
// Two rules
// ---------
// 1. Storage is local.  cells(), radial_faces(), conical_faces(), edges() and
//    the index functions cell(i, j), radial_face(i_face, j),
//    conical_face(i, j_face), edge(i_face, j_face) are those of a mesh with
//    nr() by ntheta() cells: radial-major, the formulas of
//    amps_mhd/meridian_mesh.hpp with the window's own counts.
// 2. Geometry is global.  Every measure, centroid, lever arm and coordinate
//    is the number that the mesh stores for the shifted index.  Nothing is
//    recomputed, so a window and the mesh, and two windows that overlap,
//    return the same bits for the same cell, face or edge.
//
// Indices outside the window
// --------------------------
// A geometric accessor takes any window index whose mesh index exists: a
// piece reads the true geometry of its neighbour's cells that way (negative
// indices, and indices at or beyond nr() or ntheta()).  The index functions
// of rule 1 are for the window's own cells, faces and edges.  As in the mesh,
// no accessor checks its indices.
//
// Lifetime
// --------
// The window keeps a pointer to the mesh and copies nothing.  The mesh must
// outlive the window and must not be moved while the window is used.
//
// Units are those of amps_mhd/meridian_mesh.hpp (SI; radians).
#pragma once

#include <cstddef>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

class MeridianWindow {
 public:
  // An empty window without a mesh; only assignment makes it usable.
  MeridianWindow() = default;

  // The whole mesh as a window.
  static MeridianWindow Whole(const MeridianMesh& mesh) { return MeridianWindow(&mesh, 0, mesh.nr(), 0, mesh.ntheta()); }

  // The cells [i0, i0 + nr) x [j0, j0 + ntheta) of the mesh.  Returns
  // Code::invalid_input when the rectangle is empty or does not lie inside
  // the mesh.
  static Result<MeridianWindow> Create(const MeridianMesh& mesh, int i0, int nr, int j0, int ntheta) {
    if (nr < 1 || ntheta < 1 || i0 < 0 || j0 < 0 || nr > mesh.nr() - i0 || ntheta > mesh.ntheta() - j0)
      return MakeError(Code::invalid_input, "MeridianWindow::Create", "the window is empty or does not lie inside the mesh");
    return MeridianWindow(&mesh, i0, nr, j0, ntheta);
  }

  // The mesh, and the position of the window in it.
  const MeridianMesh& mesh() const { return *mesh_; }
  int i0() const { return i0_; }
  int j0() const { return j0_; }
  bool spherical() const { return mesh_->spherical(); }

  // ---- sizes and indices of the window's own storage (rule 1) ---------------
  int nr() const { return nr_; }
  int ntheta() const { return ntheta_; }
  std::size_t cells() const { return static_cast<std::size_t>(nr_) * ntheta_; }
  std::size_t radial_faces() const { return static_cast<std::size_t>(nr_ + 1) * ntheta_; }
  std::size_t conical_faces() const { return static_cast<std::size_t>(nr_) * (ntheta_ + 1); }
  std::size_t edges() const { return static_cast<std::size_t>(nr_ + 1) * (ntheta_ + 1); }
  std::size_t cell(int i, int j) const { return static_cast<std::size_t>(i) * ntheta_ + j; }
  std::size_t radial_face(int i_face, int j) const { return static_cast<std::size_t>(i_face) * ntheta_ + j; }
  std::size_t conical_face(int i, int j_face) const { return static_cast<std::size_t>(i) * (ntheta_ + 1) + j_face; }
  std::size_t edge(int i_face, int j_face) const { return static_cast<std::size_t>(i_face) * (ntheta_ + 1) + j_face; }

  // ---- the same cell, face or edge in the mesh --------------------------------
  // The index the mesh gives to it: for errors, for options that name an index
  // and for collecting the arrays of several windows into those of the mesh.
  std::size_t mesh_cell(int i, int j) const { return mesh_->cell(i + i0_, j + j0_); }
  std::size_t mesh_radial_face(int i_face, int j) const { return mesh_->radial_face(i_face + i0_, j + j0_); }
  std::size_t mesh_conical_face(int i, int j_face) const { return mesh_->conical_face(i + i0_, j_face + j0_); }
  std::size_t mesh_edge(int i_face, int j_face) const { return mesh_->edge(i_face + i0_, j_face + j0_); }
  // Whether a side of the window lies on that side of the mesh.
  bool touches_inner() const { return i0_ == 0; }
  bool touches_outer() const { return i0_ + nr_ == mesh_->nr(); }
  bool touches_lower() const { return j0_ == 0; }
  bool touches_upper() const { return j0_ + ntheta_ == mesh_->ntheta(); }

  // ---- coordinates (rule 2) ---------------------------------------------------
  // The face coordinates as arrays indexed by the window's face index:
  // r_face_m()[i_face] is the radius [m] of the window's radial face i_face,
  // theta_face_rad()[j_face] the angle [rad] of its conical face j_face.  The
  // arrays are those of the mesh, so an index outside the window is valid as
  // long as the mesh has that face.
  const double* r_face_m() const { return mesh_->r_face_m().data() + i0_; }
  const double* theta_face_rad() const { return mesh_->theta_face_rad().data() + j0_; }
  double sin_face(int j_face) const { return mesh_->sin_face(j_face + j0_); }
  double cos_face(int j_face) const { return mesh_->cos_face(j_face + j0_); }
  bool axis_face(int j_face) const { return mesh_->axis_face(j_face + j0_); }

  // ---- exact measures (rule 2) ------------------------------------------------
  double volume_m3(int i, int j) const { return mesh_->volume_m3(i + i0_, j + j0_); }
  double area_r_m2(int i_face, int j) const { return mesh_->area_r_m2(i_face + i0_, j + j0_); }
  double area_theta_m2(int i, int j_face) const { return mesh_->area_theta_m2(i + i0_, j_face + j0_); }
  double ring_length_m(int i_face, int j_face) const { return mesh_->ring_length_m(i_face + i0_, j_face + j0_); }
  double lever_section_m3(int i, int j) const { return mesh_->lever_section_m3(i + i0_, j + j0_); }
  double meridian_length_r_m(int i_face, int j) const { return mesh_->meridian_length_r_m(i_face + i0_, j + j0_); }
  double meridian_length_theta_m(int i) const { return mesh_->meridian_length_theta_m(i + i0_); }
  double eta_width(int j) const { return mesh_->eta_width(j + j0_); }

  // ---- integrals of the geometric source weights ------------------------------
  double inv_r_integral_m2(int i, int j) const { return mesh_->inv_r_integral_m2(i + i0_, j + j0_); }
  double cot_over_r_integral_m2(int i, int j) const { return mesh_->cot_over_r_integral_m2(i + i0_, j + j0_); }

  // ---- cell means of the poloidal field from the face fluxes ------------------
  double cell_Br_T(int i, int j, double flux_r_minus_Wb, double flux_r_plus_Wb) const {
    return mesh_->cell_Br_T(i + i0_, j + j0_, flux_r_minus_Wb, flux_r_plus_Wb);
  }
  double cell_Btheta_T(int i, int j, double flux_theta_minus_Wb, double flux_theta_plus_Wb) const {
    return mesh_->cell_Btheta_T(i + i0_, j + j0_, flux_theta_minus_Wb, flux_theta_plus_Wb);
  }

  // ---- centroids used by the reconstruction -----------------------------------
  double centroid_r_m(int i) const { return mesh_->centroid_r_m(i + i0_); }
  double centroid_theta_rad(int j) const { return mesh_->centroid_theta_rad(j + j0_); }
  double conical_face_centroid_r_m(int i) const { return mesh_->conical_face_centroid_r_m(i + i0_); }

  // ---- lever arms ---------------------------------------------------------------
  double mean_lever_arm2_m2(int i, int j) const { return mesh_->mean_lever_arm2_m2(i + i0_, j + j0_); }
  double radial_face_rms_lever_arm_m(int i_face, int j) const { return mesh_->radial_face_rms_lever_arm_m(i_face + i0_, j + j0_); }
  double radial_face_line_lever_arm_m(int i_face, int j) const { return mesh_->radial_face_line_lever_arm_m(i_face + i0_, j + j0_); }
  double conical_face_rms_lever_arm_m(int i, int j_face) const { return mesh_->conical_face_rms_lever_arm_m(i + i0_, j_face + j0_); }
  double conical_face_line_lever_arm_m(int i, int j_face) const { return mesh_->conical_face_line_lever_arm_m(i + i0_, j_face + j0_); }

 private:
  MeridianWindow(const MeridianMesh* mesh, int i0, int nr, int j0, int ntheta)
      : mesh_(mesh), i0_(i0), j0_(j0), nr_(nr), ntheta_(ntheta) {}

  const MeridianMesh* mesh_ = nullptr;
  int i0_ = 0, j0_ = 0;      // position of the window's cell (0, 0) in the mesh
  int nr_ = 0, ntheta_ = 0;  // cells of the window in each direction
};

}  // namespace AMPS::MHD
