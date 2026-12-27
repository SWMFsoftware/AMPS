// amps_mhd_reference_manufactured/cell_means.hpp
//
// Volume-weighted cell means of the smeared manufactured field over ring
// cells, single cells and whole meshes, and the sharp classification of cell
// centres.  The field is manufactured, not a solution; see parameters.hpp.
//
// Cell mean of component q over r in [a, b], theta in [t1, t2] (weight
// r^2 sin theta, the ring volume element without its factor 2 pi):
//
//   <q> = Int_a^b Int_t1^t2 q(r, theta) r^2 sin(theta) dtheta dr / W,
//   W   = (b^3 - a^3)/3 * (cos t1 - cos t2).
//
// Quadrature with error control.  The smeared profile is analytic (a tanh of
// half-width n_w cells), so tensor Gauss-Legendre rules converge
// geometrically with the order.  Every cell is integrated with two
// independent tensor rules of n_low^2 and n_high^2 points; the mean of the
// higher rule is returned and
//
//   error estimate_k = | <q_k>_high - <q_k>_low |
//
// is the measured error of the LOWER rule, a conservative estimate for the
// higher one.  A cell is accepted when estimate_k <= relative_tolerance *
// scale_k for every component, where scale_k is the local scale: the largest
// of the absolute values of the three sharp states of component k at the
// cell centre ((a+b)/2, (t1+t2)/2).  A component whose scale is exactly zero
// must have an exactly zero estimate (v_phi and B_phi always do).  A cell
// that is not accepted is split into four (midpoints of r and theta) and the
// test is repeated on the parts with the same scale, down to
// max_subdivision_depth; then ReferenceError(kConvergenceFailure).
//
// Limits of the estimate (it is an estimate, not a bound): both rules sample
// only interior points, so a feature much narrower than the node spacing
// (n_w far below one cell) that touches only a corner of a cell could escape
// both.  With the specified half-width of 1.5 cells every layer is resolved;
// see the convergence table in the README.

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_CELL_MEANS_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_CELL_MEANS_HPP

#include <array>
#include <cstddef>
#include <vector>

#include "amps_mhd_reference_manufactured/field.hpp"
#include "amps_mhd_reference_manufactured/parameters.hpp"

namespace AMPS::MHD::Reference::Manufactured {

/// Smallest and largest Gauss-Legendre order accepted by the package.
constexpr int kMinQuadratureOrder = 1;
constexpr int kMaxQuadratureOrder = 64;

/// Controls of the cell-mean quadrature.
struct QuadratureControl {
  /// Order (points per direction) of the lower tensor Gauss-Legendre rule.
  /// Default 8, read off the measured convergence table (README, test
  /// "quadrature"): on the 512 x 128 and 1024 x 256 meshes of the
  /// specification the error falls by a factor of about 100 per order;
  /// order 6 misses the 1e-12 gate (2.0e-12 of the local scale), order 7 is
  /// the first below it (2.1e-14) and order 8 reaches the rounding level of
  /// the double results (3.4e-16).
  int order_low = 8;
  /// Order of the higher rule, whose mean is returned.  Default 12 (at the
  /// rounding level in the same table).
  int order_high = 12;
  /// Acceptance: estimate_k <= relative_tolerance * scale_k.  Default 1e-12,
  /// the gate of the specification.
  double relative_tolerance = 1.0e-12;
  /// Largest number of successive 2 x 2 splits of one cell.  Default 6.
  int max_subdivision_depth = 6;
  /// Sheared variant only (kappa != 0), whole-mesh routines only.  There the
  /// states depend on theta' = theta - kappa ln(r/r_ref), which differs at
  /// every quadrature point, and one jump solution per point (about 0.1 ms,
  /// 13.6 million points on a 512 x 128 mesh) makes a mesh take tens of
  /// minutes.  With a positive value the states are instead read from
  /// a table of that many equidistant nodes over one period pi of theta',
  /// interpolated with a 12-point Lagrange stencil; the table is verified
  /// against direct jump solutions at every interval midpoint and must agree
  /// to 1e-14 of the largest table value of each component, otherwise the
  /// node count is doubled (up to 16 times the request) and finally
  /// ReferenceError(kConvergenceFailure) is thrown.  0: direct solutions at
  /// every point.  Ignored for kappa = 0, where every state is a direct
  /// solution.  Default 256.
  int sheared_state_table_nodes = 256;
};

/// Mean of the smeared field over one ring cell.
struct CellMean {
  Primitive mean{};            ///< volume-weighted mean (higher rule)
  Primitive scale{};           ///< local scale of each component (cell centre)
  Primitive error_estimate{};  ///< |mean_high - mean_low|, same unit as mean
  /// max over components of error_estimate_k / scale_k (0 for a 0/0 component).
  double max_normalized_error = 0.0;
  int leaves = 1;              ///< 1: accepted without subdivision
  long long evaluations = 0;   ///< field evaluations (both rules)
};

/// Mean over r in [r_lo_m, r_hi_m], theta in [theta_lo_rad, theta_hi_rad] at
/// time time_s for the logarithmic mesh step h (see the header comment).
/// Every state is a direct jump solution (no table).
/// Throws kInvalidInput (0 < r_lo < r_hi, 0 <= theta_lo < theta_hi <= pi,
/// h > 0, control), kConvergenceFailure, kNonPhysicalState (rho <= 0 or
/// p <= 0 or a non-finite mean), and everything ComputeFrontData throws.
CellMean ComputeCellMean(const Parameters& parameters, double h, double r_lo_m, double r_hi_m,
                         double theta_lo_rad, double theta_hi_rad, double time_s,
                         const QuadratureControl& control = QuadratureControl());

/// Mean by ONE tensor Gauss-Legendre rule of the given order, no error
/// control: for convergence studies only.
Primitive ComputeCellMeanFixedOrder(const Parameters& parameters, double h, double r_lo_m,
                                    double r_hi_m, double theta_lo_rad, double theta_hi_rad,
                                    double time_s, int order);

/// Logarithmic step h = ln(r_N / r_0) / N of the radial faces (N + 1 values,
/// strictly increasing, > 0).  The mesh must be uniform in ln r: every
/// |ln(r_{i+1}/r_i) - h| <= 1e-12 h, otherwise kInvalidInput naming the first
/// offending cell.
double LogarithmicStep(const std::vector<double>& radial_faces_m);

/// Cell means of a whole mesh.  Cell (i, j), i radial and j angular, is
/// stored at index i * n_theta + j.
struct MeshCellMeans {
  std::size_t n_r = 0;
  std::size_t n_theta = 0;
  double h = 0.0;        ///< logarithmic step of the radial faces
  double time_s = 0.0;
  int order_low = 0;     ///< 0 for a fixed-order result
  int order_high = 0;    ///< order of the rule that produced the means
  /// mean[component][i * n_theta + j].
  std::array<std::vector<double>, kComponentCount> mean;
  /// Per cell: max over components of |mean_high - mean_low| / scale (empty
  /// for a fixed-order result).
  std::vector<double> normalized_error;
  double max_normalized_error = 0.0;  ///< largest entry of normalized_error
  std::size_t worst_cell = 0;         ///< its index
  std::size_t subdivided_cells = 0;   ///< cells that needed a split
  long long evaluations = 0;          ///< field evaluations
  long long jump_solutions = 0;       ///< calls of the jump roots
  /// kappa != 0 with a state table: nodes used and the measured
  /// interpolation error (fraction of the largest table value); else 0.
  int state_table_nodes = 0;
  double state_table_error = 0.0;
};

/// Fills the nine cell-mean arrays of the mesh with radial faces
/// radial_faces_m (n_r + 1 values, uniform in ln r, checked) and angular
/// faces theta_faces_rad (n_theta + 1 values, strictly increasing in
/// [0, pi]) at time time_s.  h is computed from the radial faces
/// (LogarithmicStep).  Every cell passes the error control of
/// ComputeCellMean or the call throws.
MeshCellMeans ComputeMeshCellMeans(const Parameters& parameters,
                                   const std::vector<double>& radial_faces_m,
                                   const std::vector<double>& theta_faces_rad, double time_s,
                                   const QuadratureControl& control = QuadratureControl());

/// As ComputeMeshCellMeans with ONE tensor rule of the given order and no
/// error control (convergence studies).  sheared_state_table_nodes has the
/// meaning of QuadratureControl.
MeshCellMeans ComputeMeshCellMeansFixedOrder(const Parameters& parameters,
                                             const std::vector<double>& radial_faces_m,
                                             const std::vector<double>& theta_faces_rad,
                                             double time_s, int order,
                                             int sheared_state_table_nodes = 256);

/// Sharp classification of every cell centre ((r_i + r_{i+1})/2,
/// (theta_j + theta_{j+1})/2), index i * n_theta + j, for diagnostics.
/// Needs no jump solution.  The radial faces need not be logarithmic here.
std::vector<Region> ClassifyMeshCellCentres(const Parameters& parameters,
                                            const std::vector<double>& radial_faces_m,
                                            const std::vector<double>& theta_faces_rad,
                                            double time_s);

}  // namespace AMPS::MHD::Reference::Manufactured

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_CELL_MEANS_HPP
