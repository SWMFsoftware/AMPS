// amps_mhd/analysis/cap_metrics.hpp -- measures of a driven cap from tracked
// surfaces and cell arrays: values at fixed polar angles, the inventories of
// the sheath between the material boundary and the front, the difference of
// two runs, and the mass balance of the moving sheath volume (proposal
// section 16; DECISIONS.md item 30, definitions 6 to 8, and item 31, reading
// y with its addition).  Part 2, stage B; STATUS: in progress, nothing
// verified.
//
// Read-only arithmetic on plain inputs.  It knows nothing of the solver, of
// the archive or of any problem pack: a caller fills the structures below
// from wherever its surfaces and arrays come (the campaign scorer fills them
// from a series archive through the standalone reader).  No gate lives here;
// the functions return measured values and the caller judges them.
//
// GEOMETRY.  A spherical-meridian mesh: radial faces r_face_m (Nr + 1,
// ascending, [m]) and polar faces theta_face_rad (Ntheta + 1, ascending,
// [rad]).  A cell array holds one value per cell, k = i * Ntheta + j with i
// the radial and j the polar index.  A COLUMN is the set of cells of one j.
// The stored cell arrays (mass [kg], radial momentum [kg m s^-1], stored
// energy [J]) are cell TOTALS, so an inventory is a plain sum.
//
// FIXED ANGLE (definition 6).  The centre angle of a column is the mean of
// its two face angles.  A quantity is evaluated at a fixed angle by linear
// interpolation between the two centre angles that bracket it; an angle
// below the first centre or above the last takes that centre alone, without
// extrapolation (0 degrees takes the first column).  An angle that coincides
// with a centre to within kCapCentreTolerance of the column width takes that
// column alone, so that a sample never depends on a neighbour without weight.
//
// SHEATH (definition 8).  The volume of a column between the tracked
// material boundary r_c and the tracked front r_s.  A cell [a, b] counts
// with the fraction of its volume that lies between the two radii,
//   f = (min(b, r_s)^3 - max(a, r_c)^3) / (b^3 - a^3),   0 where negative.
// At a fixed angle an inventory is per unit solid angle [quantity sr^-1]: the
// column sum over the solid angle of the column,
//   dOmega_j = 2 pi (cos theta_j - cos theta_{j+1}),
// interpolated as above.  For a sector of leading columns it is the sum over
// those columns [quantity], and exists when every one of them has both
// surfaces valid.  The LAYER variants leave out the part of the sheath that
// lies within 5%, 10% and 20% of the local thickness from the material
// boundary (item 30, pre-declared layer diagnostics); the local thickness is
// r_s - r_c of the column itself.
//
// SCORED SAMPLE (definition 7; reading y).  A fixed angle of one cut is
// scored when front and material boundary are valid in both columns of the
// stencil, the limits of both sides of both surfaces exist, the front has
// its normal speed, compression and obliquity, and the thickness exceeds the
// combined widths: the two extraction widths plus the two location errors,
// each interpolated to the angle.
//
// MOVING VOLUME (reading y and its addition).  Mass balance of the sheath of
// a sector, whose boundaries move.  With n the unit normal of a surface
// (n_r > 0), the area of the surface inside a column is r^2 dOmega / n_r.
//   front:    mass enters at  rho_u (V_n - v_u.n)  per area, V_n the normal
//             speed of the front and (rho_u, v_u) the upstream quiet limit;
//   boundary: mass enters at  rho_o (v_o.n - W_n)  per area, W_n the normal
//             speed of the material boundary and (rho_o, v_o) the quiet
//             limit on its outer side;
//   cone:     mass leaves through the conical face that bounds the sector
//             at the mean density of the two cells beside the face times
//             their mean polar velocity (the product of the two means),
//             over the part of the face between the two radii (each the
//             mean of the two columns beside the face); a face of the radial
//             interval [a, b] counts with (min(b, r_s)^2 - max(a, r_c)^2) /
//             (b^2 - a^2) of its area, and the area of a conical face is
//             pi (b^2 - a^2) sin(theta_face).
// The balance of an interval is the change of the remapped sheath mass less
// the three rates integrated by the trapezoid rule, over the sum of the
// absolute values of the two inventories and of the three transfers.
//
// FAILURE BEHAVIOUR.  Code::invalid_input for
//   * inputs that do not describe a mesh: fewer than two faces, faces that do
//     not ascend, a first radius that is not positive, polar faces outside
//     [0, pi];
//   * arrays or surface lists of the wrong length, and a missing mass array
//     where the moving volume needs it;
//   * a sector that is empty or not inside the mesh;
//   * a valid surface whose radius is not positive and finite, and a surface
//     with limits whose extraction width or location error is not finite or
//     is negative;
//   * a stencil that is not one column with weight one or two neighbouring
//     columns with non-negative weights that add up to one.
// What is merely absent is not an error.  A sample that cannot be scored is
// returned with the reason in `status` and NaN in what does not exist (a
// front that is valid but has no normal speed, compression or obliquity is
// the status front_incomplete).  Rates of the moving volume that cannot be
// formed, for instance because a normal has no positive radial component,
// are returned with `exists` false.
#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Analysis {

// Fractions of the local thickness left out next to the material boundary in
// the layer variants (item 30, pre-declared layer diagnostics).
inline constexpr std::array<double, 3> kCapLayerFractions = {0.05, 0.10, 0.20};

// An angle within this fraction of the column width of a centre angle takes
// that column alone (FIXED ANGLE above).
inline constexpr double kCapCentreTolerance = 1e-12;

// "Does not exist": the default of every number below.
inline constexpr double kCapNaN = std::numeric_limits<double>::quiet_NaN();
inline constexpr std::array<double, 3> kCapNaN3 = {kCapNaN, kCapNaN, kCapNaN};
inline constexpr std::array<std::array<double, 3>, 3> kCapNaN33 = {kCapNaN3, kCapNaN3, kCapNaN3};

// Order of the three sheath inventories.
enum CapInventory : int { kCapMass = 0, kCapRadialMomentum = 1, kCapStoredEnergy = 2, kCapInventories = 3 };

struct CapGrid {
  std::vector<double> r_face_m;        // Nr + 1, ascending, > 0 [m]
  std::vector<double> theta_face_rad;  // Ntheta + 1, ascending [rad]
  std::size_t nr() const { return r_face_m.empty() ? 0 : r_face_m.size() - 1; }
  std::size_t ntheta() const { return theta_face_rad.empty() ? 0 : theta_face_rad.size() - 1; }
};

// One tracked surface in one column of one cut.  Numbers that do not exist
// are NaN.  Of the last block the front uses the upstream quiet limit and
// the material boundary the quiet limit on its outer side.
struct CapSurface {
  bool valid = false;   // the surface is tracked and resolved in this column
  bool limits = false;  // the limits of both of its sides exist
  double radius_m = std::numeric_limits<double>::quiet_NaN();            // tracked radius [m]
  double extraction_width_m = std::numeric_limits<double>::quiet_NaN();  // reading y [m]
  double location_error_m = std::numeric_limits<double>::quiet_NaN();    // reading y [m]
  double normal_r = std::numeric_limits<double>::quiet_NaN();            // unit normal, n_r > 0
  double normal_theta = std::numeric_limits<double>::quiet_NaN();
  double normal_speed_m_s = std::numeric_limits<double>::quiet_NaN();    // of the surface along n [m s^-1]
  double compression = std::numeric_limits<double>::quiet_NaN();         // front: rho_2 / rho_1
  double obliquity_rad = std::numeric_limits<double>::quiet_NaN();       // front: theta_Bn upstream [rad]
  double side_rho_kg_m3 = std::numeric_limits<double>::quiet_NaN();      // limit state used by the moving volume
  double side_v_r_m_s = std::numeric_limits<double>::quiet_NaN();
  double side_v_theta_m_s = std::numeric_limits<double>::quiet_NaN();
};

// One cut: the two surfaces of every column and the three stored arrays.
struct CapCut {
  // Time of the cut [s], for the caller's records.  SheathMassBalance takes
  // its two times as arguments and does not read this.
  double time_s = 0.0;
  std::vector<CapSurface> front;    // Ntheta
  std::vector<CapSurface> contact;  // Ntheta: the material boundary
  // Cell totals, k = i * Ntheta + j: mass [kg], radial momentum [kg m s^-1],
  // stored energy [J], in the order of CapInventory.  A null pointer is
  // allowed where the inventories are not wanted; they are then NaN.
  std::array<const std::vector<double>*, kCapInventories> arrays{{nullptr, nullptr, nullptr}};
};

// The two columns and weights of a fixed angle.  j_low == j_high with
// weights 1 and 0 when one centre is used alone; otherwise j_high is
// j_low + 1 and the two weights are not negative and add up to one.
struct AngleStencil {
  std::size_t j_low = 0, j_high = 0;
  double w_low = 1.0, w_high = 0.0;
  double angle_rad = 0.0;
};

// Centre angle [rad] of column j (mean of its two face angles); j < Ntheta.
double CapCentreAngle(const CapGrid& grid, std::size_t j);

// Solid angle [sr] of column j around the axis.
double CapColumnSolidAngle(const CapGrid& grid, std::size_t j);

// Fraction of the volume of the radial cell [a, b] between r_inner and
// r_outer (0 when the interval is empty or reversed).
double CapShellFraction(double a_m, double b_m, double r_inner_m, double r_outer_m);

// The stencil of definition 6.  Code::invalid_input for a grid that is not a
// mesh or an angle that is not finite.
Result<AngleStencil> FixedAngleStencil(const CapGrid& grid, double angle_rad);

// Sum over column j of values * fraction between the two radii [unit of the
// array].  Code::invalid_input for an array of the wrong length, j outside
// the mesh or radii that are not finite.
Result<double> CapColumnInventory(const CapGrid& grid, const std::vector<double>& values, std::size_t j, double r_inner_m,
                                  double r_outer_m);

// Why a sample is or is not scored, in the order in which the conditions are
// examined.
enum class CapSampleStatus {
  scored,
  no_contact,     // the material boundary is not valid in a column of the stencil
  no_front,       // the front is not valid in a column of the stencil
  no_limits,      // a limit of a side of a surface is missing
  front_incomplete,  // the front is valid but its normal speed, compression or obliquity does not exist
  not_separated   // the thickness does not exceed the combined widths
};
const char* CapSampleStatusName(CapSampleStatus s);

// The values of one fixed angle of one cut.
struct CapSample {
  CapSampleStatus status = CapSampleStatus::no_contact;
  double front_radius_m = std::numeric_limits<double>::quiet_NaN();
  double contact_radius_m = std::numeric_limits<double>::quiet_NaN();
  double normal_speed_m_s = std::numeric_limits<double>::quiet_NaN();  // of the front
  double compression = std::numeric_limits<double>::quiet_NaN();
  double obliquity_rad = std::numeric_limits<double>::quiet_NaN();
  double thickness_m = std::numeric_limits<double>::quiet_NaN();       // r_s - r_c
  double combined_width_m = std::numeric_limits<double>::quiet_NaN();  // widths and location errors of both surfaces
  // Thickness over combined width.  With a combined width of zero: infinite
  // when the thickness is positive, 0 otherwise.
  double separation_ratio = std::numeric_limits<double>::quiet_NaN();
  // Per unit solid angle, in the order of CapInventory.
  std::array<double, kCapInventories> inventory = kCapNaN3;
  // layer[f][q]: inventory q with the fraction kCapLayerFractions[f] left out.
  std::array<std::array<double, kCapInventories>, 3> layer = kCapNaN33;
};

// Evaluates one fixed angle.  The radii, the thickness and the inventories
// exist as soon as both surfaces are valid in both columns; speed,
// compression and obliquity as soon as the front is.
Result<CapSample> EvaluateFixedAngle(const CapGrid& grid, const CapCut& cut, const AngleStencil& stencil);

// The inventories of the sector of the columns j < sector_cells.
struct CapSector {
  bool exists = false;  // every column of the sector has both surfaces valid
  std::array<double, kCapInventories> inventory = kCapNaN3;
  std::array<std::array<double, kCapInventories>, 3> layer = kCapNaN33;
};
Result<CapSector> EvaluateSector(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells);

// Differences of a sample against a reference sample: relative to the
// reference value, |x - x_ref| / |x_ref|, except the obliquity, which is
// |x - x_ref| in radians.  A difference whose operands do not both exist is
// NaN; a relative difference whose reference is zero is 0 when the values
// agree and infinite when they do not.
struct CapDifference {
  double front_radius = std::numeric_limits<double>::quiet_NaN();
  double contact_radius = std::numeric_limits<double>::quiet_NaN();
  double normal_speed = std::numeric_limits<double>::quiet_NaN();
  double compression = std::numeric_limits<double>::quiet_NaN();
  double obliquity_rad = std::numeric_limits<double>::quiet_NaN();
  double thickness = std::numeric_limits<double>::quiet_NaN();
  std::array<double, kCapInventories> inventory = kCapNaN3;
  std::array<std::array<double, kCapInventories>, 3> layer = kCapNaN33;
};
double CapRelativeDifference(double value, double reference);
CapDifference CompareSamples(const CapSample& sample, const CapSample& reference);

// Sheath mass of a sector and the three rates of the moving-volume balance
// in one cut.
struct CapSheathRates {
  // Every column of the sector has both surfaces valid with limits, a normal
  // whose radial component is positive, a normal speed and a limit state;
  // and the column beyond the conical face has both surfaces valid (only its
  // two radii are used).
  bool exists = false;
  double mass_kg = std::numeric_limits<double>::quiet_NaN();        // remapped sheath mass
  double front_kg_s = std::numeric_limits<double>::quiet_NaN();     // entering through the moving front
  double contact_kg_s = std::numeric_limits<double>::quiet_NaN();   // entering through the material boundary
  double cone_kg_s = std::numeric_limits<double>::quiet_NaN();      // leaving through the conical face
};
// `rho` [kg m^-3] and `v_theta` [m s^-1] are cell arrays of the same cut.
// The sector must leave one column beyond its conical face
// (sector_cells < Ntheta).
Result<CapSheathRates> SheathMassRates(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells,
                                       const std::vector<double>& rho, const std::vector<double>& v_theta);

// Balance of the interval between two cuts in which the rates exist.
struct CapMassBalance {
  double change_kg = 0.0;    // later mass less earlier mass
  double front_kg = 0.0;     // integrated rates (trapezoid rule)
  double contact_kg = 0.0;
  double cone_kg = 0.0;
  double residual_kg = 0.0;  // change - front - contact + cone
  double scale_kg = 0.0;     // |M_0| + |M_1| + |front| + |contact| + |cone|
  double relative = 0.0;     // |residual| / scale (0 when the scale is 0)
};
// Code::invalid_input unless both sets of rates exist and the later time is
// larger than the earlier one.
Result<CapMassBalance> SheathMassBalance(const CapSheathRates& earlier, double earlier_s, const CapSheathRates& later,
                                         double later_s);

}  // namespace AMPS::MHD::Analysis
