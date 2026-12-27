// amps_mhd/analysis/meridian_tracker.hpp
//
// Identification of compression layers, of the shock front and of the
// material boundary in cell data on a spherical-meridian mesh (proposal
// section 13; DECISIONS.md item 30, definitions 6, 7 and 9; item 31, reading
// t).  A read-only scoring operator: it takes a mesh and cell primitives and
// calls no solver code and no reference code.  Part 2, stage B; STATUS: in
// progress, nothing verified.
//
// Generic: nothing here knows the solar wind.  The mesh must be spherical;
// the surfaces are followed along radial columns, so a surface that a radial
// ray crosses more than once (a folded front) is flagged unresolved, as
// section 13 allows ("A folded front requires a parametric representation or
// an unresolved flag").
//
// Units SI.  Cell arrays are indexed mesh.cell(i, j) (i radial, j angular);
// vector components are physical components along (e_r, e_theta, e_phi).
// Times in seconds.  Angles in radians.
//
// ---------------------------------------------------------------------------
// What is tracked (section 13, "Track three different objects")
// ---------------------------------------------------------------------------
// COMPRESSION.  The indicator is -div v by centred differences across the
// detection width w (w/2 cells to each side, in r and in theta, with the
// parity of an axis or mirror boundary):
//   -div v = -[r_b^2 v_r(b) - r_a^2 v_r(a)] / [r_i^2 (r_b - r_a)]
//            -[sin(th_d) v_th(d) - sin(th_c) v_th(c)] / [r_i sin(th_j) (th_d - th_c)]
// with a = i - w/2, b = i + w/2, c = j - w/2, d = j + w/2 and centroid
// coordinates.  A CANDIDATE is a local maximum of the indicator along a
// radial column where the velocity drop across the stencil, indicator times
// (r_b - r_a), is at least `seed_speed_fraction` of the local fast speed and
// the total pressure p + |B|^2/(2 mu0) differs across the stencil; the
// low-pressure side is upstream.  All candidates are retained.  The LAYER of
// a candidate is the contiguous run of cells of the column around the
// maximum where the indicator is at least `layer_edge_fraction` of the
// maximum; that value is the layer's edge value.  A weaker maximum that lies
// inside the layer of a stronger candidate of the same column is retained as
// a candidate and is part of that layer.  Two positions are tracked: the
// gradient-weighted centre (mean centroid radius of the layer's cells,
// weighted by the excess of the indicator over the edge value times the
// radial width, so that a cell enters the layer with zero weight and the
// centre moves continuously with the layer) and, apart, the pressure
// midpoint (where the total pressure crosses the mean of the two plateau
// values).
//
// RIDGE.  Layers of neighbouring columns belong to one ridge when they
// overlap in radial index or touch.  A ridge with two layers in one column is
// FOLDED: every point of it is flagged and carries no state.
//
// SHOCK FRONT.  In each column the outermost candidate whose upstream side
// lies outward.  Its normal is proportional to e_r - (d ln r_s/d theta)
// e_theta, with the slope from a quadratic least-squares fit of ln r_s over
// the columns within `surface_fit_half_width` of the column (mirrored across
// a symmetric angular boundary).  Its normal speed is (dr_s/dt) n_r.  The
// rate dr_s/dt comes from time fits of the tracked radius (section 13,
// "centered and one-sided time fits"): a least-squares parabola in time
// through the cuts used, differentiated at the cut.
//   centred    the cut and the same number of cuts before and after it, up to
//              `speed_fit_half_width` on each side, as many as exist in an
//              unbroken run (at least one);
//   one-sided  the cut and up to twice `speed_fit_half_width` cuts on one
//              side in an unbroken run: the side that offers more cuts, the
//              earlier side on a tie.  With one cut on that side it is the
//              two-point difference.
// The reported speed is the centred one where it exists, else the one-sided
// one.  Apart from both, the speed from the mass jump is recorded.  A
// two-point difference turns an error e of the radius into 2e over the
// distance travelled between two cuts; the fits spread it over the window.
//
// SIDES.  Along the radial column.  The indicator of a layer cell is a
// difference that reaches half the detection width beyond the cell, so the
// cells within that margin of the layer still belong to the differences that
// define it: "outside the layer" starts beyond the margin.  On each side:
// the margin, then `quiet_cells` cells, then `gap_cells`, then `fit_cells`
// cells.  Each set is fitted by a straight line in ln r and evaluated at the
// tracked radius; density and pressure are fitted in their logarithms, the
// radial field as r^2 B_r, the other components as they are.  The quiet-cell
// fit is the reported state, the other the independent one.  A set that
// leaves the mesh is a missing side.  When the layer of another candidate or
// the band of the material boundary lies anywhere between the far end of the
// downstream sets and the far end of the upstream sets, a fit crosses
// another layer.  In both cases the point is blocked and carries no state.
// Side identity: both sets of a side lie outside the layer and its margin on
// that side, and the total pressure of the downstream state exceeds that of
// the upstream state.
//
// SECOND READING OF THE FRONT (DECISIONS.md item 40; item 31, reading ae).
// Computed only when `surface_fit_half_angle_rad` is positive, and then
// BESIDE everything above: no number, status or state of the first reading
// is changed by it.  Its purpose is a reading that means the same on two
// meshes of different width.
//   second normal   the same quadratic least-squares fit of ln r_s against
//                   theta, over the columns of the ridge whose centroid
//                   angle lies within the half-angle of the column's own
//                   (times 1 + 1e-9, so that a column exactly at the
//                   half-angle is taken), mirrored across a symmetric
//                   boundary.  The first normal takes a fixed NUMBER of
//                   columns, which is half the angle on a mesh of half the
//                   width; a least-squares slope over a half-width W differs
//                   from the true slope by W^2/10 times the third derivative
//                   of ln r_s, so two such meshes fit two different
//                   quantities where the shape of the front changes fast.
//                   The price: the second normal is that of the front
//                   smoothed over the half-angle, on every mesh.
//                   Next to the axis the centroid angle of a column lies
//                   beyond its mid-angle (two thirds of the width in the
//                   first column), so that a mirrored column can fall
//                   outside the half-angle: with a half-angle of k column
//                   widths the first k columns have 2k samples, every
//                   other column away from an open boundary 2k + 1.
//   second speed    (dr_s/dt) n_r with the SAME rate dr_s/dt as the first
//                   reading and the radial part of the second normal.
//   upstream state  of the two numbers below: the FAR upstream fit (the
//                   independent set, `fit_cells` cells beyond the quiet cells
//                   and the gap), by the owner's decision of 24 December
//                   2026 (DECISIONS.md item 41).  The ideal jump needs the
//                   upstream pressure itself.  The quiet cells start two
//                   cells beyond the layer; where the layer has a tail they
//                   still hold a remainder of the downstream pressure, and
//                   across a strong shock that remainder can exceed the
//                   upstream pressure many times (a known-answer run with
//                   the quiet-cell fit gave an ideal jump 19% off).  The
//                   price: the far cells reach `quiet_cells + gap_cells +
//                   fit_cells` cells beyond the margin, and the reading
//                   assumes a smooth upstream that far.
//   second obliquity  theta_Bn of that upstream state in the frame of the
//                   second normal.
//   compression from the jump conditions
//                   X of SolveFastJump (ideal_jump.hpp) for that upstream
//                   state in the frame of the second normal and
//                   the second speed: the density ratio of the ideal fast
//                   shock that moves with the tracked speed into the tracked
//                   upstream state.  IT IS NOT A MEASUREMENT OF THE PLASMA
//                   BEHIND THE FRONT.  The downstream state of a point stays
//                   the fitted one everywhere (section 13: "Never replace the
//                   simulated downstream plasma with a jump reconstruction").
//                   For a gas shock X = (g+1) M^2 / ((g-1) M^2 + 2), so that
//                   d ln X / d ln M = 6/(M^2 + 3) for g = 5/3: an error of
//                   the speed enters X half as strongly at Mach 3.
// What is missing is reported by `second` (SecondReading), the first reason
// that applies; a missing number is NaN and nothing is substituted.
//
// MATERIAL BOUNDARY.  The outermost crossing of the tag fraction through 1/2
// (linear interpolation between cell centroids), bracketed by the 0.9
// crossing inside it and the 0.1 crossing outside it.  Normal and speed as
// for the front; the material normal velocity is v.n interpolated to the
// crossing.  A tracer edge alone does not certify a contact (section 13): the
// jumps across it are recorded for the caller to judge.
//
// ---------------------------------------------------------------------------
// Use
// ---------------------------------------------------------------------------
//   MeridianTracker tracker = MeridianTracker::Create(mesh, options).value();
//   std::vector<TrackedCut> cuts;
//   for (each output) cuts.push_back(tracker.Detect(field).value());
//   tracker.Complete(&cuts);   // speeds, rotated states, jump tests
// Detect works on one cut and needs no other; Complete needs the cuts in
// ascending time and fills what needs a time difference.  Detect can be
// repeated with another detection width (section 13: "Repeat detection with
// half and double the predeclared width").
//
// Failure behaviour: wrong array sizes, non-finite values, rho <= 0 or
// p <= 0 are refused (Code::invalid_input / Code::nonphysical).  Everything
// that concerns a surface is reported in the point's status; a point that is
// not `resolved` carries NaN in every state it could not establish, and no
// value is ever substituted.
#pragma once

#include <array>
#include <limits>
#include <vector>

#include "amps_mhd/analysis/ideal_jump.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Analysis {

// Cell primitives of one cut.
struct TrackerField {
  double time_s = 0.0;
  std::vector<double> rho, p;               // [kg m^-3], [Pa]
  std::vector<double> v_r, v_theta, v_phi;  // [m s^-1]
  std::vector<double> B_r, B_theta, B_phi;  // [T]
  std::vector<double> tag;                  // tag fraction per cell; empty: no material boundary is tracked
};

// Symmetry of an angular boundary of the mesh, for stencils that reach
// across it: `symmetric` for a polar axis or a mirror boundary (scalars and
// radial components even, theta components odd), `open` for any other
// boundary (no data beyond it: stencils are shortened).
enum class AngularEdge { symmetric, open };

// TEST FIXTURE HOOKS (fault controls of proposal E4; `none` in every
// production use).  fit_through_jump: the side sets start at the peak of the
// layer instead of outside it.  same_plateau: the downstream sets are taken
// on the upstream side, beyond the upstream sets.
enum class TrackerFault { none, fit_through_jump, same_plateau };

struct TrackerOptions {
  double gamma = 5.0 / 3.0;  // ratio of specific heats
  double mu0 = kMu0;         // vacuum permeability [H m^-1]
  // Widths of DECISIONS.md item 30, definition 9 [cells].
  int detection_width = 4;   // even, >= 2
  int quiet_cells = 4;       // >= 2
  int gap_cells = 1;         // >= 0
  int fit_cells = 6;         // >= 2
  // Reading t.
  double layer_edge_fraction = 0.01;   // layer: indicator >= this fraction of the candidate's maximum
  double seed_speed_fraction = 1e-3;   // candidate: velocity drop >= this fraction of the fast speed
  int surface_fit_half_width = 6;      // columns to each side in the fit of ln r_s(theta)
  // Half-angle of the SECOND fit of ln r_s(theta) of the front [rad]; 0: no
  // second reading (header, SECOND READING).  Finite and >= 0.
  double surface_fit_half_angle_rad = 0.0;
  int speed_fit_half_width = 3;        // cuts to each side in the centred time fit of r_s (header)
  double equality_tolerance = 1e-9;    // limiting cases of the admission (ideal_jump.hpp)
  AngularEdge lower = AngularEdge::symmetric;  // theta = theta_min
  AngularEdge upper = AngularEdge::symmetric;  // theta = theta_max
  TrackerFault fault = TrackerFault::none;
};

// Why a point of a surface is not resolved.  The first reason that applies,
// in this order, is reported.
enum class TrackStatus {
  resolved,
  no_candidate,        // nothing to track in this column
  folded,              // the ridge is crossed more than once by a radial ray
  side_missing,        // a side set leaves the mesh, or the layer reaches the edge of the stencil range
  crosses_layer,       // a side set touches another layer
  sides_not_distinct,  // side identity fails
  normal_unresolved,   // fewer than three points for the surface fit
  speed_unresolved,    // no neighbouring cut (set by Complete)
  bracket_missing      // material boundary: no 0.9 or no 0.1 crossing
};
const char* TrackStatusName(TrackStatus s);

// State of the second reading of a front point (header, SECOND READING): the
// first that applies, in this order.
enum class SecondReading {
  off,        // surface_fit_half_angle_rad is zero
  no_normal,  // fewer than three columns within the half-angle, or a singular fit
  no_speed,   // no fit in time (set by Complete; also the state after Detect alone)
  no_sides,   // the side states of the point do not exist
  no_root,    // SolveFastJump returns no single fast root for the far upstream fit and the second speed
  ok          // every number of the second reading exists
};
const char* SecondReadingName(SecondReading s);

// Order of the components of a side state.
enum TrackComponent : int { kTrackRho = 0, kTrackP, kTrackVr, kTrackVtheta, kTrackVphi, kTrackBr, kTrackBtheta, kTrackBphi, kTrackComponents };

// One compression candidate of one column.
struct CompressionCandidate {
  int column = 0;
  int i_peak = 0, i_inner = 0, i_outer = 0;  // maximum and layer (cells, inclusive)
  bool upstream_outward = true;              // the low-pressure side is at larger r
  bool layer_clipped = false;                // the layer reaches the edge of the range where the indicator exists
  double peak_indicator_s = 0.0;             // -div v at the maximum [s^-1]
  double velocity_drop_m_s = 0.0;            // indicator times the stencil length
  double centre_m = 0.0;                     // gradient-weighted centre [m]
  int ridge = -1;                            // ridge number within the cut
};

// A point of the shock front: one column at one cut.
struct ShockPoint {
  TrackStatus status = TrackStatus::no_candidate;
  int column = 0;
  double theta_rad = 0.0;   // centroid angle of the column
  int ridge = -1;
  int i_peak = -1, i_inner = -1, i_outer = -1;
  // ---- position [m] --------------------------------------------------------------
  double radius_m = 0.0;              // gradient-weighted centre (the tracked radius)
  double pressure_midpoint_m = 0.0;   // NaN when the sides are not established
  // ---- normal ----------------------------------------------------------------------
  bool normal_available = false;
  double slope = 0.0;                 // d ln r_s / d theta
  double normal_r = 0.0, normal_theta = 0.0;
  // ---- sides: (rho, p, v_r, v_theta, v_phi, B_r, B_theta, B_phi) at the tracked radius
  bool sides_available = false;
  bool side_identity = false;
  std::array<double, kTrackComponents> upstream{}, downstream{};              // quiet-cell fits
  std::array<double, kTrackComponents> upstream_far{}, downstream_far{};      // independent fits
  // ---- filled by MeridianTracker::Complete ------------------------------------------
  bool has_centered_speed = false, has_one_sided_speed = false;
  int centered_cuts = 0, one_sided_cuts = 0;  // cuts in each time fit, the cut itself included
  double radial_speed_centered_m_s = 0.0;   // dr_s/dt from the centred time fit
  double radial_speed_one_sided_m_s = 0.0;  // dr_s/dt from the one-sided time fit
  double normal_speed_m_s = 0.0;            // (dr_s/dt) n_r: centred where it exists, else one-sided
  bool jump_available = false;              // states, normal and speed are all established
  JumpState upstream_n, downstream_n;           // quiet-cell states in the frame of the normal
  JumpState upstream_far_n, downstream_far_n;   // independent states in the same frame
  double compression = 0.0;                 // rho_2 / rho_1
  double obliquity_rad = 0.0;               // theta_Bn of the upstream field
  double mass_jump_speed_m_s = 0.0;         // speed from the mass jump alone
  Admission admission;                      // with the quiet-cell states
  JumpResidual residual, residual_far;      // full jump with the quiet-cell and with the independent states
  FrameResidual frame_residual, frame_residual_far;  // the same in the frame of the surface (reported)
  bool ideal_available = false;             // the ideal fast jump exists for the upstream state and speed
  JumpState ideal_downstream_n;             // reported beside the measured state, never in its place
  // ---- second reading (header, SECOND READING); NaN where a number does not exist ----
  SecondReading second = SecondReading::off;
  int normal2_points = 0;                   // columns within the half-angle that entered the fit (Detect)
  bool normal2_available = false;           // (Detect)
  double slope2 = std::numeric_limits<double>::quiet_NaN();           // d ln r_s / d theta of the second fit
  double normal2_r = std::numeric_limits<double>::quiet_NaN();        // second unit normal
  double normal2_theta = std::numeric_limits<double>::quiet_NaN();
  double normal_speed2_m_s = std::numeric_limits<double>::quiet_NaN();  // (dr_s/dt) normal2_r        (Complete)
  double obliquity2_rad = std::numeric_limits<double>::quiet_NaN();     // theta_Bn of the far upstream fit with the second normal (Complete)
  double compression_jump = std::numeric_limits<double>::quiet_NaN();   // X of the ideal fast jump for the far upstream fit (Complete)
};

// A point of the material boundary.
struct ContactPoint {
  TrackStatus status = TrackStatus::no_candidate;
  int column = 0;
  double theta_rad = 0.0;
  int i_cross = -1;                 // the crossing lies between the centroids of i_cross and i_cross + 1
  double radius_m = 0.0;            // tag = 1/2
  double radius_09_m = 0.0, radius_01_m = 0.0;  // the bracket
  int i_band_inner = -1, i_band_outer = -1;      // cells of the band between the 0.9 and the 0.1 crossing
  double mixing_width_m = 0.0;      // radius_01 - radius_09
  bool normal_available = false;
  double slope = 0.0, normal_r = 0.0, normal_theta = 0.0;
  // Material velocity interpolated to the crossing [m s^-1].
  double v_r_m_s = 0.0, v_theta_m_s = 0.0;
  // Jumps across the band from quiet-cell fits on its two sides (NaN when a
  // side is not available; recorded, not judged here).
  bool sides_available = false;
  std::array<double, kTrackComponents> inside{}, outside{};
  // ---- filled by MeridianTracker::Complete ------------------------------------------
  bool has_centered_speed = false, has_one_sided_speed = false;
  int centered_cuts = 0, one_sided_cuts = 0;
  double radial_speed_centered_m_s = 0.0, radial_speed_one_sided_m_s = 0.0;
  double normal_speed_m_s = 0.0;            // of the surface
  double material_normal_velocity_m_s = 0.0;  // v.n at the crossing
};

// Everything found in one cut.
struct TrackedCut {
  double time_s = 0.0;
  int detection_width = 0;
  int margin_cells = 0;                          // half the detection width (header, SIDES)
  std::vector<CompressionCandidate> candidates;  // all of them, by column then radius
  int ridges = 0;
  std::vector<bool> ridge_folded;                // per ridge
  std::vector<ShockPoint> front;                 // one per column
  std::vector<ContactPoint> contact;             // one per column (status no_candidate without a tag)
};

class MeridianTracker {
 public:
  // Code::invalid_input for a mesh that is not spherical or options outside
  // their ranges.
  static Result<MeridianTracker> Create(MeridianMesh mesh, TrackerOptions options);

  // Finds the candidates, the ridges, the front and the material boundary of
  // one cut with the detection width of the options, or with another even
  // width >= 2.
  Result<TrackedCut> Detect(const TrackerField& field) const;
  Result<TrackedCut> Detect(const TrackerField& field, int detection_width) const;

  // Fills the speeds, the states in the frame of the normal, the admission
  // and the jump tests of every cut.  The cuts must be in strictly ascending
  // time and come from Detect of this tracker (Code::invalid_input otherwise).
  Status Complete(std::vector<TrackedCut>* cuts) const;

  const MeridianMesh& mesh() const { return mesh_; }
  const TrackerOptions& options() const { return options_; }

 private:
  MeridianTracker(MeridianMesh mesh, TrackerOptions options) : mesh_(std::move(mesh)), options_(options) {}
  MeridianMesh mesh_;
  TrackerOptions options_;
};

// Value of a per-column quantity at a fixed angle (DECISIONS.md item 30,
// definition 6): linear interpolation between the two nearest cell-centroid
// angles; below the first centroid or above the last one the nearest
// column's value is used, without extrapolation.  `available[j]` says which
// columns have a value; NaN is returned unless both columns used have one.
double AtFixedAngle(const MeridianMesh& mesh, const std::vector<double>& per_column, const std::vector<bool>& available,
                    double theta_rad);

}  // namespace AMPS::MHD::Analysis
