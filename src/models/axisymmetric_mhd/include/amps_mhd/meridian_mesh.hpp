// amps_mhd/meridian_mesh.hpp
//
// Static finite-volume mesh of a spherical meridian (proposal draft 3.1, §5
// and Appendix A2; owner decision DECISIONS.md item 20, stage A).
//
// Geometry and frame
// ------------------
// Spherical coordinates about a chosen origin and axis: radius r [m],
// colatitude theta [rad] measured from the axis (0 <= theta <= pi), azimuth
// phi, right-handed (r, theta, phi).  Axisymmetry: nothing depends on phi, so
// a cell is the RING  r_i <= r <= r_{i+1},  theta_j <= theta <= theta_{j+1},
// 0 <= phi < 2 pi.  Cylindrical radius R = r sin(theta), axial coordinate
// z = r cos(theta).  All quantities are SI.
//
// Index conventions (A2)
// ----------------------
// Zero-based.  Physical cells 0 <= i < nr (radial), 0 <= j < ntheta
// (angular); the ANGULAR index varies fastest.
//   cell (i, j)                      k = i * ntheta + j            nr x ntheta
//   radial face (i_f, j)             i_f * ntheta + j              (nr+1) x ntheta
//       the face at r = r_face[i_f], oriented toward increasing r
//   conical face (i, j_f)            i * (ntheta+1) + j_f          nr x (ntheta+1)
//       the face at theta = theta_face[j_f], oriented toward increasing theta
//   edge / corner ring (i_f, j_f)    i_f * (ntheta+1) + j_f        (nr+1) x (ntheta+1)
//       the ring r = r_face[i_f], theta = theta_face[j_f], oriented along +phi
//
// Exact measures (§5)
// -------------------
//   volume            V       = (2 pi / 3) D(r^3) (cos theta_- - cos theta_+)
//   radial face       A_r     = 2 pi r_f^2 (cos theta_- - cos theta_+)
//   conical face      A_theta = pi D(r^2) sin theta_f
//   ring length       l_phi   = 2 pi r_f sin theta_f
//   meridian section  A_phi   = (1/2) D(r^2) D(theta)
// with D(f) = f_+ - f_-.  They are evaluated from factored differences and
// half-angle identities, so that thin cells and cells next to the axis keep
// full relative accuracy (the release gate is a relative error of 1e-12
// against independent quadrature, DECISIONS.md item 21).
//
// The axis
// --------
// A theta face that lies on the axis (theta_face equal to 0 or to the
// binary64 value nearest pi) is a COLLAPSED face: its sine is exactly 0, its
// area and the ring lengths on it are exactly 0.  No tolerance is used: a
// face is on the axis only if its coordinate is exactly one of those two
// values.
//
// The Cartesian slab (a verification device)
// ------------------------------------------
// The same class also describes a plane Cartesian mesh of unit depth:
// coordinates (x, y) in place of (r, theta), z in place of phi, every lever
// arm equal to 1 and no geometric source.  A "radial" face is then a face of
// constant x with area dy (times the unit depth), a "conical" face a face of
// constant y with area dx, an edge has length 1 and no face is on an axis.
// The two-dimensional update is written once against this class, so that it
// can be compared, on the slab, with the qualified planar column in each
// coordinate direction (the one-dimensional limits required by A4), and so
// that other AMPS applications can use it in plane geometry.
//
// Failure behaviour
// -----------------
// Construction returns an Error (Code::invalid_input) for non-finite or
// non-monotone faces, a non-positive inner radius, an angular range outside
// [0, pi], fewer than one cell in a direction, or a size whose index products
// would overflow.  Accessors take indices in range; they do not check them.
#pragma once

#include <cstddef>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// pi to more digits than binary64 holds; the compiler rounds it to nearest.
constexpr double kPi = 3.14159265358979323846264338327950288;

// Largest number of cells accepted in one direction.  It keeps every index
// product, including (n+1)(m+1), far below the range of std::size_t and of a
// 32-bit shape field of the archive (C1).
constexpr int kMeridianMaxCellsPerDirection = 1 << 20;

enum class MeridianGeometry {
  spherical,  // (r, theta) rings about an axis; the geometry of the proposal
  cartesian   // (x, y) slab of unit depth; verification device, see above
};

enum class RadialSpacing {
  uniform,      // r_i = r_min + (r_max - r_min) i / nr
  logarithmic   // r_i = r_min (r_max / r_min)^(i / nr): constant ratio r_{i+1}/r_i
};

// Parameters of a tensor-product mesh with uniform angular faces.
struct MeridianMeshSpec {
  double r_min_m = 0.0;          // inner radius [m], > 0
  double r_max_m = 0.0;          // outer radius [m], > r_min_m
  double theta_min_rad = 0.0;    // first angular face [rad], >= 0
  double theta_max_rad = kPi;    // last angular face [rad], <= pi
  int nr = 0;                    // radial cells, >= 1
  int ntheta = 0;                // angular cells, >= 1
  RadialSpacing spacing = RadialSpacing::uniform;
};

class MeridianMesh {
 public:
  // Build the faces from a specification.  The first and last face of each
  // direction are stored exactly as given (so an axis stays an axis).
  static Result<MeridianMesh> Create(const MeridianMeshSpec& spec);
  // Build from explicit, strictly increasing face coordinates (for example
  // faces read back from an archive, or a mesh with shifted face phases).
  static Result<MeridianMesh> FromFaces(std::vector<double> r_face_m, std::vector<double> theta_face_rad);
  // Cartesian slab from explicit, strictly increasing x and y faces [m].
  static Result<MeridianMesh> CartesianFromFaces(std::vector<double> x_face_m, std::vector<double> y_face_m);
  // Uniform Cartesian slab [x_min, x_max] x [y_min, y_max] with nx by ny cells.
  static Result<MeridianMesh> CreateCartesian(double x_min_m, double x_max_m, int nx, double y_min_m, double y_max_m,
                                              int ny);

  MeridianGeometry geometry() const { return geometry_; }
  bool spherical() const { return geometry_ == MeridianGeometry::spherical; }

  // ---- sizes and indices --------------------------------------------------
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

  // ---- coordinates --------------------------------------------------------
  const std::vector<double>& r_face_m() const { return r_; }            // nr + 1 values [m]
  const std::vector<double>& theta_face_rad() const { return theta_; }  // ntheta + 1 values [rad]
  // Sine and cosine of an angular face; exactly (0, +1) and (0, -1) on the axis.
  double sin_face(int j_face) const { return sin_[j_face]; }
  double cos_face(int j_face) const { return cos_[j_face]; }
  bool axis_face(int j_face) const { return axis_[j_face] != 0; }

  // ---- exact measures (SI) ------------------------------------------------
  // Every measure is a product of one radial and one angular factor.  The
  // spherical factors are those of the header comment; the Cartesian ones
  // are dx, dy and 1.
  double volume_m3(int i, int j) const { return vol_r_[i] * vol_t_[j]; }
  double area_r_m2(int i_face, int j) const { return ar_r_[i_face] * vol_t_[j]; }
  double area_theta_m2(int i, int j_face) const { return at_r_[i] * sin_[j_face]; }
  double ring_length_m(int i_face, int j_face) const { return el_r_[i_face] * sin_[j_face]; }
  double area_phi_m2(int i, int j) const { return sec_r_[i] * dth_[j]; }
  // Integral of the lever arm over the meridian section, int R dA_phi [m^3]:
  // V / (2 pi) for a ring, dx dy for the slab.  A toroidal field B_phi = beta R
  // has the toroidal flux beta times this.
  double lever_section_m3(int i, int j) const { return lsec_r_[i] * vol_t_[j]; }
  // Lengths of the two kinds of face in the meridian plane [m]: the arc
  // r_f dtheta (dy) of a radial face and the segment dr (dx) of a conical face.
  double meridian_length_r_m(int i_face, int j) const { return mer_r_[i_face] * dth_[j]; }
  double meridian_length_theta_m(int i) const { return dr_[i]; }
  double dr_m(int i) const { return dr_[i]; }
  double dtheta_rad(int j) const { return dth_[j]; }

  // ---- integrals of the geometric source weights (§5) -----------------------
  // integral of (1/r) dV          = pi D(r^2) (cos theta_- - cos theta_+)   [m^2]
  // integral of (cot theta/r) dV  = pi D(r^2) (sin theta_+ - sin theta_-)   [m^2]
  // For a constant isotropic pressure p the radial and the angular momentum
  // sources are then exactly p (A_r+ - A_r-) and p (A_theta+ - A_theta-).
  // Both are zero on the slab.
  double inv_r_integral_m2(int i, int j) const { return src_r_[i] * vol_t_[j]; }
  double cot_over_r_integral_m2(int i, int j) const { return src_r_[i] * dsin_[j]; }

  // ---- cell means of the poloidal field from the face fluxes ----------------
  // B_r (B_x): the moment r^2 B_r is taken linear in r between the two radial
  // faces, which gives the volume mean  dr (F_minus + F_plus) / (2 V)  for
  // face fluxes F [Wb].
  double cell_Br_T(int i, int j, double flux_r_minus_Wb, double flux_r_plus_Wb) const {
    return dr_[i] * (flux_r_minus_Wb + flux_r_plus_Wb) / (2.0 * volume_m3(i, j));
  }
  // B_theta (B_y): the moment H = sin(theta) B_theta = F_theta / (pi D(r^2))
  // is taken linear in -cos(theta) between the two conical faces (it is
  // proportional to sin^2(theta) near an axis for a regular field), which
  // gives the volume mean  (w_minus F_minus + w_plus F_plus) / (pi D(r^2))
  // with the weights of meridian_mesh.cpp.  On the slab both weights are 1/2
  // and the divisor is dx.
  double cell_Btheta_T(int i, int j, double flux_theta_minus_Wb, double flux_theta_plus_Wb) const {
    return (bt_wm_[j] * flux_theta_minus_Wb + bt_wp_[j] * flux_theta_plus_Wb) / at_r_[i];
  }

  // ---- centroids used by the reconstruction ---------------------------------
  // Volume centroid of a cell: <r> and <theta> (midpoints on the slab).  A
  // linear function of (r, theta) about this point has the right cell mean.
  double centroid_r_m(int i) const { return rbar_[i]; }
  double centroid_theta_rad(int j) const { return tbar_[j]; }
  // Area centroid of a conical face in r, (2/3) D(r^3)/D(r^2) (midpoint on the
  // slab).  The area centroid of a radial face in theta equals the cell's.
  double conical_face_centroid_r_m(int i) const { return rface_bar_[i]; }

  // ---- lever arms (all equal to 1 on the slab) ------------------------------
  double mean_lever_arm_m(int i, int j) const { return lev_r_[i] * sbar_[j]; }       // <R> over the cell
  double mean_lever_arm2_m2(int i, int j) const { return lev2_r_[i] * s2bar_[j]; }   // <R^2> over the cell
  double radial_face_lever_arm_m(int i_face, int j) const { return lev_f_[i_face] * sbar_[j]; }   // <R> over a radial face
  double conical_face_lever_arm_m(int i, int j_face) const { return lev_c_[i] * sin_[j_face]; }   // <R> over a conical face
  // Two further moments of the lever arm on a face (DECISIONS.md item 27):
  //   rms   sqrt(<R^2>) with the face-area weight [m];
  //   line  <R> along the meridian trace of the face [m]: the weight is
  //         d(theta) on a radial face and dr on a conical face.
  // Why the solver needs them.  The toroidal components of a face state are
  // the regular variables Omega = v_phi / R and beta = B_phi / R times ONE
  // lever arm.  With the rms lever arm every flux that is quadratic in the
  // toroidal components (pressure, energy) and the angular-momentum flux
  // int R (..) dA are exact for face-constant Omega and beta.  The toroidal
  // induction flux is the line integral of the poloidal electric field along
  // the meridian trace and is exact with the factor line / rms.
  // The three moments (area mean, rms, line mean) agree to
  // O((cell width / R)^2).  That is second order everywhere except in the
  // cell columns next to the polar axis, where the cell width IS the lever
  // arm: there the area mean alone gives relative errors of order one that
  // do not decrease with the mesh (first column: 8/9 on the angular-momentum
  // flux, 4/3 on the induction flux, so a torsional wave 8.9 per cent too
  // fast).  Both are exactly 0 on an axis face.
  double radial_face_rms_lever_arm_m(int i_face, int j) const { return lev_f_[i_face] * srms_[j]; }
  double radial_face_line_lever_arm_m(int i_face, int j) const { return lev_f_[i_face] * sline_[j]; }
  double conical_face_rms_lever_arm_m(int i, int j_face) const { return lev_rms_c_[i] * sin_[j_face]; }
  double conical_face_line_lever_arm_m(int i, int j_face) const { return lev_line_c_[i] * sin_[j_face]; }

  // ---- further volume means (spherical meaning; used by tests and analysis) --
  double mean_r_m(int i) const { return rbar_[i]; }           // <r>
  double mean_cos(int j) const { return cbar_[j]; }           // <cos theta>
  double mean_sin(int j) const { return sbar_[j]; }           // <sin theta>
  double mean_sin2(int j) const { return s2bar_[j]; }         // <sin^2 theta>
  double mean_axial_m(int i, int j) const { return rbar_[i] * cbar_[j]; }   // <z>
  double conical_face_mean_r_m(int i) const { return rface_bar_[i]; }
  // Separable factors of the volume element 2 pi d(r^3/3) d(-cos theta).
  double xi_width_m3(int i) const { return xi_[i]; }    // D(r^3)/3 (dx on the slab)
  double eta_width(int j) const { return vol_t_[j]; }   // cos theta_- - cos theta_+ (dy on the slab)
  double r2_width_m2(int i) const { return dr2_[i]; }   // D(r^2) (2 dx on the slab; not a measure there)

 private:
  MeridianMesh() = default;
  Status Build();  // validates the faces and fills every derived table

  MeridianGeometry geometry_ = MeridianGeometry::spherical;
  int nr_ = 0, ntheta_ = 0;
  std::vector<double> r_, theta_;             // face coordinates
  std::vector<double> sin_, cos_;             // per angular face (exact on the axis; 1 and 0 on the slab)
  std::vector<unsigned char> axis_;           // per angular face: 1 if on the axis
  // Per radial face.
  std::vector<double> ar_r_, el_r_, mer_r_, lev_f_;
  // Per radial cell.
  std::vector<double> vol_r_, at_r_, sec_r_, lsec_r_, src_r_, dr_, xi_, dr2_, rbar_, rface_bar_, lev_r_, lev2_r_, lev_c_;
  std::vector<double> lev_rms_c_, lev_line_c_;  // conical face: sqrt(<r^2>) with weight r dr; <r> with weight dr
  // Per angular cell.
  std::vector<double> vol_t_, dth_, dsin_, cbar_, sbar_, s2bar_, tbar_, bt_wm_, bt_wp_;
  std::vector<double> srms_, sline_;  // radial face: sqrt(<sin^2>) with weight sin d(theta); <sin> with weight d(theta)
};

}  // namespace AMPS::MHD
