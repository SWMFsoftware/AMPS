// tests/test_cap_metrics.cpp -- verification of the measures of a driven cap
// (amps_mhd/analysis/cap_metrics.hpp, analysis/cap_metrics.cpp): centre
// angles, solid angles and shell fractions of a spherical-meridian mesh, the
// fixed-angle stencil of definition 6, the column and sector inventories of
// the sheath (definition 8), the sample of definition 7 with its status, the
// differences of two samples, and the rates and balance of the moving sheath
// volume (DECISIONS.md item 31, reading y and its three additions).
// Part 2, stage B.  STATUS: EXPERIMENTAL; a stand-alone counted-check program
// without rows, outside every receipt group.  No command-line arguments.
// Registered with CTest as analysis.cap_metrics (label analysis, target
// amhd-test-cap-metrics, cmake/AmhdTests.cmake); it can also be built by hand
// from the library root with
//   g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -fno-fast-math
//       -ffp-contract=off -I include -I analysis/include -I tests
//       tests/test_cap_metrics.cpp analysis/cap_metrics.cpp -o test_cap_metrics
//
// Oracle (none is the code under test)
//   The header comment and the declaration comments of
//   amps_mhd/analysis/cap_metrics.hpp are the contract, read together with
//   DECISIONS.md item 30 (definitions 6 to 8) and item 31 (reading y and its
//   three additions).  Every expected value of this file is
//   derived from those rules and from first principles, never by calling the
//   function under test (outside the call being judged) or by repeating its
//   loops:
//     * closed forms of spherical geometry: the volume of a shell sector
//       (r_2^3 - r_1^3) dOmega / 3; the solid angle of the polar band
//       [t0, t1] in the product form 4 pi sin((t0 + t1) / 2) sin((t1 - t0) / 2)
//       (equal to 2 pi (cos t0 - cos t1), written so that a slip in a
//       difference of cosines is not repeated here); the area pi (b^2 - a^2)
//       sin(theta) of a conical face; the area pi Z^2 tan^2(theta) of the
//       plane z = Z inside the cone of half-angle theta;
//     * hand-computed dyadic numbers wherever interpolation, the status rules
//       and the trapezoid rule are judged, so that the expected value is
//       exact in binary64 and is compared with ==;
//     * long double evaluation of closed forms elsewhere, compared with a
//       tolerance whose justification is written at its definition;
//     * mass conservation of a moving control volume (Reynolds transport):
//       for the sheath between a moving material boundary and a moving front,
//       bounded laterally by a fixed cone, dM/dt = front + contact - cone holds
//       exactly.  When the transfers are exact, the balance of two cuts leaves
//       only the truncation of the trapezoid rule.  For a surface whose radius
//       moves linearly, r(t) = r_0 + rdot t, in a still gas of density rho the
//       transfer per steradian is rho r^2 rdot, its exact integral over the
//       interval rho (r_1^3 - r_0^3) / 3, and the trapezoid rule exceeds it by
//       rho (r_1 - r_0)^3 / 6 (since (r_1^3 - r_0^3) / 3 - (r_1 - r_0)
//       (r_0^2 + r_1^2) / 2 = -(r_1 - r_0)^3 / 6).  Hence the residual of an
//       expanding shell is rho dOmega (dr_c^3 - dr_s^3) / 6, in closed form.
//
// Units and conventions
//   Radii [m], angles [rad], densities [kg m^-3], velocities [m s^-1], masses
//   [kg], rates [kg s^-1], times [s].  Momentum and energy arrays are cell
//   totals [kg m s^-1] and [J]; their "densities" below are per unit volume.
//   A cell array holds k = i * Ntheta + j (i radial, j polar), as the header
//   states.  Every tracked radius lies inside the mesh.
//
// Coverage (prefixes of the check names)
//   geometry.*  CapCentreAngle; CapColumnSolidAngle, including the sums over a
//               hemisphere (2 pi) and a sphere (4 pi) on uniform and
//               non-uniform polar faces
//   fraction.*  CapShellFraction: whole cell, empty, lower, upper and middle
//               parts, reversed and outside intervals, a cell of non-dyadic
//               radii, and pieces that tile a cell and a column
//   stencil.*   FixedAngleStencil: 0 rad, below the first centre, between two
//               centres, at a centre, above the last centre, uniform and
//               non-uniform faces, one column, a sweep of interpolation
//               identities, refusals
//   column.*    CapColumnInventory: a constant density (exact) and a density
//               proportional to r^-2 (the approximation of the fraction rule,
//               with its error derived in closed form and bounded), refusals
//   sample.*    EvaluateFixedAngle: interpolation of every number, each status
//               in the order of examination, one- and two-column stencils,
//               what exists when only one surface is valid, the separation
//               boundary, inventories per unit solid angle with each column on
//               its own radii, the three layer variants, null arrays, refusals
//   sector.*    EvaluateSector: existence, plain column sums, the whole mesh
//               as sector (hemisphere and sphere), layers, null arrays,
//               refusals
//   compare.*   CapRelativeDifference and CompareSamples
//   rates.*     SheathMassRates: an expanding shell in a uniform flow (all
//               three transfers non-zero), a steady wind with surfaces on
//               faces, a front at rest in a uniform flow, material boundaries
//               that move with the gas (radial and tilted), a polar flow
//               through the conical face, tilted plane surfaces (area factor
//               r^2 dOmega / n_r, its convergence to the area of the plane),
//               sign conventions, the conditions of `exists`, refusals
//   balance.*   SheathMassBalance on the fixtures above and on numbers chosen
//               here (trapezoid rule, scale, relative), refusals
//
// Readings of the header that this file relies on (the header leaves them
// open; each is the reading of this file)
//   (a) Exactly at a centre angle the column of that centre has weight 1 and
//       every other column weight 0.  Whether the stencil also names a second
//       column with weight 0 ("the two centre angles that bracket it") is not
//       judged at the first, an interior or the last centre.
//   (b) When a surface is not valid in a column of the stencil, the thickness,
//       the combined width, the separation ratio, the inventories and their
//       layers do not exist (NaN), and when the front is not valid, neither do
//       its speed, compression and obliquity (reading y: "a value exists at an
//       angle only when both columns used have one").  The header gives only
//       a sufficient condition for the radius of the valid surface ("the
//       radii ... exist as soon as both surfaces are valid"), so that radius
//       may be NaN or its interpolated value.
//   (c) "The local thickness" of the layer variants is the thickness of each
//       column, each column with its own radii.
//   (d) "rho v_theta with the mean of the two cells beside the face" is read
//       with the addition to reading y: "density and polar velocity are the
//       means of the two cells beside it", i.e. mean density times mean polar
//       velocity (checked on a fixture where the two readings differ).
//   (e) The failure sentence "a valid surface whose numbers are not finite" is
//       applied only to the radius of a valid surface and to the extraction
//       width and location error of a valid surface with limits.  It cannot
//       apply to speed, compression, obliquity, normal or limit state, whose
//       absence the header answers with a status (front_incomplete) or with
//       `exists` false; a material boundary has no compression at all.
//   (f) A stencil column outside the mesh, or a weight that is not finite, is
//       refused like "a sector ... not inside the mesh".
//   (g) A null mass array in SheathMassRates may be refused or give a mass that
//       does not exist; the header says neither.  A normal with n_r <= 0
//       breaks the stated convention n_r > 0 and may be refused or make
//       `exists` false.
//
// History
//   The first run of this file (PASS=420 FAIL=2) found a wrong sentence of
//   the header: it asked for limits, normal and speed in the column beyond
//   the conical face, while reading y and the module use only its two radii.
//   The header was corrected and the open places this file had listed were
//   closed (DECISIONS.md item 31, third addition to reading y): an angle on a
//   centre takes that column alone; a negative extraction width or location
//   error, a stencil that is not one column or two weighted neighbours, and
//   polar faces outside [0, pi] are refused; the layer variants of a sample
//   that does not exist are NaN.  The checks below follow the corrected
//   header.
//
// Report
//   Every check prints one line
//     PASS|FAIL <name> | measured: <...> | expected: <...>
//   and at the end one line
//     SUMMARY test_cap_metrics: PASS=<n> FAIL=<n> SKIP=0
//   Nothing is skipped.  Exit status 0 when every check passed, 1 when any
//   check FAILed.  An unexpected exception of the standard library makes the
//   program print one line `ERROR ...` and return 3; the checks after that
//   point were not run.  Deterministic, one thread.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/analysis/cap_metrics.hpp"
#include "amps_mhd/status.hpp"

using namespace AMPS::MHD;
using Analysis::AngleStencil;
using Analysis::CapCentreAngle;
using Analysis::CapColumnInventory;
using Analysis::CapColumnSolidAngle;
using Analysis::CapCut;
using Analysis::CapDifference;
using Analysis::CapGrid;
using Analysis::CapMassBalance;
using Analysis::CapRelativeDifference;
using Analysis::CapSample;
using Analysis::CapSampleStatus;
using Analysis::CapSampleStatusName;
using Analysis::CapSector;
using Analysis::CapShellFraction;
using Analysis::CapSheathRates;
using Analysis::CapSurface;
using Analysis::CompareSamples;
using Analysis::EvaluateFixedAngle;
using Analysis::EvaluateSector;
using Analysis::FixedAngleStencil;
using Analysis::kCapCentreTolerance;
using Analysis::kCapInventories;
using Analysis::SheathMassBalance;
using Analysis::SheathMassRates;

namespace {

// Exit status of this program when it fails itself (status ERROR), as
// distinct from 1 (a check FAILed).
constexpr int kExitTestError = 3;

constexpr long double kPiL = 3.141592653589793238462643383279502884L;
constexpr double kPiD = 3.14159265358979323846;  // the binary64 value nearest pi
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kInf = std::numeric_limits<double>::infinity();

// ---------------------------------------------------------------------------
// Tolerances (each with its justification)
// ---------------------------------------------------------------------------
// Solid angle of one column [sr]: 2 pi (cos a - cos b) in binary64 carries
// each cosine within half an ulp of 1 (1.1e-16), the difference and the
// product with 2 pi two more roundings: below 2.1e-15 sr.  1e-14 sr.
constexpr long double kSolidAngleTolSr = 1e-14L;
// A fraction (at most 1) from dyadic radii below 8: every cube is exact and
// one division is rounded (half an ulp of 1); a module that forms it in
// another order adds a few roundings.  1e-15.
constexpr long double kFractionTol = 1e-15L;
// A fraction or a sum of fractions from non-dyadic radii near 1 to 3: each
// cube within half an ulp of 27 (1.8e-15) against differences of at least
// 0.1, a few such terms.  1e-14.
constexpr long double kFractionNonDyadicTol = 1e-14L;
// Weights of a stencil from a non-dyadic angle: one subtraction and one
// division of numbers below 2, each within half an ulp: below 5e-16.  1e-15.
constexpr long double kWeightTol = 1e-15L;
// Relative tolerance of sums of positive terms (column and sector inventories,
// rates of one sign): each term within a few ulp, at most 12 x 6 terms, plus
// the difference between the module's solid angle and the product form used
// here to build the cell totals (kSolidAngleTolSr against columns of at least
// 0.03 sr where it multiplies, 0.28 sr where it divides: below 4e-14).  1e-13.
constexpr long double kSumRel = 1e-13L;
// Balance of an interval: each of the five numbers is a sum of at most 72
// terms no larger than the scale; the module's rounding stays below
// 100 x 2.2e-16 x scale = 2.2e-14 x scale.  1e-12 x scale, still 1e-9 of the
// trapezoid truncation that the moving-shell fixtures predict.
constexpr long double kBalanceRel = 1e-12L;

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------
std::string Num(double x) {
  char buffer[64];
  std::snprintf(buffer, sizeof buffer, "%.17g", x);
  return buffer;
}
std::string NumL(long double x) { return Num(static_cast<double>(x)); }

struct Checks {
  int pass = 0, fail = 0;
  void Report(const std::string& name, bool ok, const std::string& measured, const std::string& expected) {
    std::printf("%s %s | measured: %s | expected: %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(),
                expected.c_str());
    std::fflush(stdout);
    ++(ok ? pass : fail);
  }
  // Exact comparison (the arithmetic of the expectation is exact in binary64).
  void Equal(const std::string& name, double measured, double expected) {
    Report(name, measured == expected, Num(measured), Num(expected) + " exactly");
  }
  // |measured - expected| <= tolerance; NaN never passes.
  void Near(const std::string& name, double measured, long double expected, long double tolerance) {
    const bool ok = std::fabs(static_cast<long double>(measured) - expected) <= tolerance;
    Report(name, ok, Num(measured), NumL(expected) + " within " + NumL(tolerance));
  }
  // Relative tolerance against a non-zero expected value.
  void Relative(const std::string& name, double measured, long double expected, long double relative) {
    Near(name, measured, expected, relative * std::fabs(expected));
  }
  void IsNaN(const std::string& name, double measured) { Report(name, std::isnan(measured), Num(measured), "nan"); }
  void Truth(const std::string& name, bool measured, bool expected) {
    Report(name, measured == expected, measured ? "true" : "false", expected ? "true" : "false");
  }
};

template <class T>
std::string Outcome(const Result<T>& r) {
  return r.ok() ? std::string("accepted")
                : "refused " + std::string(CodeName(r.error().code)) + " (" + r.error().detail + ")";
}

// A call the header requires to be refused with Code::invalid_input.
template <class T>
void Refused(Checks& c, const std::string& name, const Result<T>& r) {
  c.Report(name, !r.ok() && r.error().code == Code::invalid_input, Outcome(r), "refused invalid_input");
}

// A call this file expects to be accepted.  A refusal is one FAILed check
// `<name>.accepted`, and the checks that need the value are then not run.
template <class T>
bool Accepted(Checks& c, const std::string& name, const Result<T>& r) {
  if (r.ok()) return true;
  c.Report(name + ".accepted", false, Outcome(r), "accepted");
  return false;
}

// The same as a counted check (controls of the refusal groups).
template <class T>
void AcceptedCheck(Checks& c, const std::string& name, const Result<T>& r) {
  c.Report(name, r.ok(), Outcome(r), "accepted");
}

const char* StatusText(CapSampleStatus s) {
  switch (s) {
    case CapSampleStatus::scored: return "scored";
    case CapSampleStatus::no_contact: return "no_contact";
    case CapSampleStatus::no_front: return "no_front";
    case CapSampleStatus::no_limits: return "no_limits";
    case CapSampleStatus::front_incomplete: return "front_incomplete";
    case CapSampleStatus::not_separated: return "not_separated";
  }
  return "out_of_range";
}

void StatusIs(Checks& c, const std::string& name, CapSampleStatus measured, CapSampleStatus expected) {
  c.Report(name, measured == expected, StatusText(measured), StatusText(expected));
}

// ---------------------------------------------------------------------------
// Geometry, written independently of the module
// ---------------------------------------------------------------------------
CapGrid Grid(std::vector<double> r_faces_m, std::vector<double> theta_faces_rad) {
  CapGrid g;
  g.r_face_m = std::move(r_faces_m);
  g.theta_face_rad = std::move(theta_faces_rad);
  return g;
}

std::size_t Nr(const CapGrid& g) { return g.r_face_m.size() - 1; }
std::size_t Nt(const CapGrid& g) { return g.theta_face_rad.size() - 1; }

long double Cube(long double x) { return x * x * x; }

// Solid angle [sr] of the polar band [t0, t1] around the axis, in the product
// form 4 pi sin((t0 + t1) / 2) sin((t1 - t0) / 2) = 2 pi (cos t0 - cos t1).
long double Band(double t0, double t1) {
  const long double a = t0, b = t1;
  return 4.0L * kPiL * std::sin(0.5L * (a + b)) * std::sin(0.5L * (b - a));
}
long double BandOfColumn(const CapGrid& g, std::size_t j) { return Band(g.theta_face_rad[j], g.theta_face_rad[j + 1]); }

// Volume per steradian [m^3 sr^-1] of the shell between r1 and r2.
long double ShellPerSr(long double r1, long double r2) { return (Cube(r2) - Cube(r1)) / 3.0L; }

// Cell totals on grid g, k = i * Ntheta + j: per_cell(i, j, a, b, dOmega) for
// the cell [a, b] of the column with solid angle dOmega (product form).
template <class PerCell>
std::vector<double> Totals(const CapGrid& g, PerCell per_cell) {
  std::vector<double> v(Nr(g) * Nt(g));
  for (std::size_t i = 0; i < Nr(g); ++i)
    for (std::size_t j = 0; j < Nt(g); ++j)
      v[i * Nt(g) + j] = static_cast<double>(per_cell(i, j, g.r_face_m[i], g.r_face_m[i + 1], BandOfColumn(g, j)));
  return v;
}

// Cell totals of a uniform density q [unit m^-3]: q (b^3 - a^3) dOmega / 3.
std::vector<double> UniformTotals(const CapGrid& g, long double q) {
  return Totals(g, [q](std::size_t, std::size_t, double a, double b, long double omega) {
    return q * ShellPerSr(a, b) * omega;
  });
}

// A cell field (not a total), value(i, j).
template <class PerCell>
std::vector<double> Field(const CapGrid& g, PerCell value) {
  std::vector<double> v(Nr(g) * Nt(g));
  for (std::size_t i = 0; i < Nr(g); ++i)
    for (std::size_t j = 0; j < Nt(g); ++j) v[i * Nt(g) + j] = value(i, j);
  return v;
}

// ---------------------------------------------------------------------------
// Surfaces and cuts
// ---------------------------------------------------------------------------
// A surface that is valid with limits and every number finite: radius
// `radius_m`, radial unit normal, at rest, zero widths, still gas of unit
// density on its side, compression 2 and obliquity 0.5 rad.
CapSurface Valid(double radius_m) {
  CapSurface s;
  s.valid = true;
  s.limits = true;
  s.radius_m = radius_m;
  s.extraction_width_m = 0.0;
  s.location_error_m = 0.0;
  s.normal_r = 1.0;
  s.normal_theta = 0.0;
  s.normal_speed_m_s = 0.0;
  s.compression = 2.0;
  s.obliquity_rad = 0.5;
  s.side_rho_kg_m3 = 1.0;
  s.side_v_r_m_s = 0.0;
  s.side_v_theta_m_s = 0.0;
  return s;
}

// A valid surface with the unit normal (n_r, n_theta), the normal speed
// `speed` along it, and the limit state (rho, v_r, v_theta) used by the
// moving-volume balance.
CapSurface Moving(double radius_m, double n_r, double n_theta, double speed, double rho, double v_r, double v_theta) {
  CapSurface s = Valid(radius_m);
  s.normal_r = n_r;
  s.normal_theta = n_theta;
  s.normal_speed_m_s = speed;
  s.side_rho_kg_m3 = rho;
  s.side_v_r_m_s = v_r;
  s.side_v_theta_m_s = v_theta;
  return s;
}

// A cut of nt columns in which no surface is valid (every number NaN).
CapCut EmptyCut(std::size_t nt) {
  CapCut cut;
  cut.front.assign(nt, CapSurface());
  cut.contact.assign(nt, CapSurface());
  return cut;
}

AngleStencil Stencil(std::size_t j_low, std::size_t j_high, double w_low, double w_high) {
  AngleStencil s;
  s.j_low = j_low;
  s.j_high = j_high;
  s.w_low = w_low;
  s.w_high = w_high;
  return s;
}

std::string StencilText(std::size_t j_low, std::size_t j_high, double w_low, double w_high) {
  return "(j_low " + std::to_string(j_low) + ", j_high " + std::to_string(j_high) + ", w_low " + Num(w_low) +
         ", w_high " + Num(w_high) + ")";
}
std::string StencilText(const AngleStencil& s) { return StencilText(s.j_low, s.j_high, s.w_low, s.w_high); }

// ===========================================================================
// 1. Centre angle, solid angle, shell fraction
// ===========================================================================
void GeometryCases(Checks& c) {
  // Centre angles (definition 6; addition (1) to reading y: the mean of the
  // two face angles).  Faces 0, 0.25, 0.5 and 1 rad: the means 0.125, 0.375
  // and 0.75 are exact in binary64, as are 0 and 1.5 for faces -0.5, 0.5, 2.5.
  const CapGrid g = Grid({1.0, 2.0}, {0.0, 0.25, 0.5, 1.0});
  c.Equal("geometry.centre.first_column", CapCentreAngle(g, 0), 0.125);
  c.Equal("geometry.centre.second_column", CapCentreAngle(g, 1), 0.375);
  c.Equal("geometry.centre.wider_last_column", CapCentreAngle(g, 2), 0.75);
  const CapGrid h = Grid({1.0, 2.0}, {-0.5, 0.5, 2.5});
  c.Equal("geometry.centre.across_zero", CapCentreAngle(h, 0), 0.0);
  c.Equal("geometry.centre.two_rad_wide", CapCentreAngle(h, 1), 1.5);

  // [0, pi/3]: 2 pi (1 - 1/2) = pi; [pi/3, pi/2]: 2 pi (1/2 - 0) = pi.
  const CapGrid sixty = Grid({1.0, 2.0}, {0.0, kPiD / 3.0, kPiD / 2.0});
  c.Near("geometry.solid_angle.cap_0_60deg_is_pi", CapColumnSolidAngle(sixty, 0), kPiL, kSolidAngleTolSr);
  c.Near("geometry.solid_angle.band_60_90deg_is_pi", CapColumnSolidAngle(sixty, 1), kPiL, kSolidAngleTolSr);
  // A band away from the axis, against the product form.
  const CapGrid off_axis = Grid({1.0, 2.0}, {0.5, 0.75});
  c.Near("geometry.solid_angle.band_0.5_0.75rad", CapColumnSolidAngle(off_axis, 0), Band(0.5, 0.75), kSolidAngleTolSr);

  // Sums over the columns of a hemisphere (2 pi) and of a sphere (4 pi),
  // uniform and non-uniform faces; the tolerance is that of one column times
  // the number of columns.
  struct SumCase {
    const char* name;
    std::vector<double> faces;
    long double expected;
  };
  std::vector<double> uniform_north;
  for (int k = 0; k <= 12; ++k) uniform_north.push_back(k == 12 ? kPiD / 2.0 : kPiD / 24.0 * k);
  const SumCase sums[] = {
      {"geometry.solid_angle.sum_north_hemisphere_uniform_12", uniform_north, 2.0L * kPiL},
      {"geometry.solid_angle.sum_north_hemisphere_nonuniform_6", {0.0, 0.05, 0.3, 0.31, 0.9, 1.4, kPiD / 2.0}, 2.0L * kPiL},
      {"geometry.solid_angle.sum_south_hemisphere_nonuniform_3", {kPiD / 2.0, 2.0, 2.9, kPiD}, 2.0L * kPiL},
      {"geometry.solid_angle.sum_sphere_nonuniform_7", {0.0, 0.2, 0.7, 1.1, 1.6, 2.0, 2.9, kPiD}, 4.0L * kPiL}};
  for (const SumCase& s : sums) {
    const CapGrid grid = Grid({1.0, 2.0}, s.faces);
    long double sum = 0.0L;
    for (std::size_t j = 0; j < Nt(grid); ++j) sum += CapColumnSolidAngle(grid, j);
    c.Near(s.name, static_cast<double>(sum), s.expected, kSolidAngleTolSr * static_cast<long double>(Nt(grid)));
  }
  // Every column of the non-uniform sphere against the product form; the
  // largest deviation is reported.
  {
    const CapGrid grid = Grid({1.0, 2.0}, {0.0, 0.2, 0.7, 1.1, 1.6, 2.0, 2.9, kPiD});
    long double worst = 0.0L;
    std::size_t at = 0;
    for (std::size_t j = 0; j < Nt(grid); ++j) {
      const long double d = std::fabs(CapColumnSolidAngle(grid, j) - BandOfColumn(grid, j));
      if (!(d <= worst)) {
        worst = d;
        at = j;
      }
    }
    c.Report("geometry.solid_angle.each_column_of_sphere_product_form", worst <= kSolidAngleTolSr,
             "largest deviation " + NumL(worst) + " sr at column " + std::to_string(at), "at most " + NumL(kSolidAngleTolSr));
  }
}

void FractionCases(Checks& c) {
  // Cell [1, 2] m, b^3 - a^3 = 7 m^3.  The radii are dyadic, so every cube is
  // exact; the empty cases and the whole cell are exact results.
  c.Equal("fraction.whole_cell_in_wider_interval", CapShellFraction(1.0, 2.0, 0.5, 3.0), 1.0);
  c.Equal("fraction.interval_equal_to_cell", CapShellFraction(1.0, 2.0, 1.0, 2.0), 1.0);
  c.Equal("fraction.interval_above_cell", CapShellFraction(1.0, 2.0, 3.0, 4.0), 0.0);
  c.Equal("fraction.interval_below_cell", CapShellFraction(1.0, 2.0, 0.25, 0.75), 0.0);
  c.Equal("fraction.interval_touching_outer_face", CapShellFraction(1.0, 2.0, 2.0, 3.0), 0.0);
  c.Equal("fraction.interval_touching_inner_face", CapShellFraction(1.0, 2.0, 0.5, 1.0), 0.0);
  c.Equal("fraction.zero_width_interval", CapShellFraction(1.0, 2.0, 1.5, 1.5), 0.0);
  c.Equal("fraction.reversed_inside_cell", CapShellFraction(1.0, 2.0, 1.75, 1.25), 0.0);
  c.Equal("fraction.reversed_spanning_cell", CapShellFraction(1.0, 2.0, 3.0, 0.5), 0.0);
  // Inner radius below the cell, outer inside: [1, 1.5] counts,
  // (1.5^3 - 1^3) / 7 = (3.375 - 1) / 7 = 2.375 / 7.
  c.Near("fraction.from_below_lower_part", CapShellFraction(1.0, 2.0, 0.5, 1.5), 2.375L / 7.0L, kFractionTol);
  // Inner radius inside, outer above: [1.5, 2] counts, (8 - 3.375) / 7.
  c.Near("fraction.from_above_upper_part", CapShellFraction(1.0, 2.0, 1.5, 3.0), 4.625L / 7.0L, kFractionTol);
  // Both inside: [1.25, 1.75], (1.75^3 - 1.25^3) / 7 = (5.359375 - 1.953125) / 7.
  c.Near("fraction.both_inside_middle_part", CapShellFraction(1.0, 2.0, 1.25, 1.75), 3.40625L / 7.0L, kFractionTol);
  // A thin cell far from the origin, [10, 10.5] with [10.2, 11]: the fraction
  // in the factorised form (b - r)(b^2 + b r + r^2) / ((b - a)(b^2 + a b + a^2))
  // in long double.  Cubes near 1158 lose 1.3e-13 each against differences
  // of 96 and 158: kFractionNonDyadicTol.
  {
    const long double a = 10.0L, b = 10.5L, r = static_cast<long double>(10.2);
    const long double expected = (b - r) * (b * b + b * r + r * r) / ((b - a) * (b * b + a * b + a * a));
    c.Near("fraction.thin_cell_far_out", CapShellFraction(10.0, 10.5, 10.2, 11.0), expected, kFractionNonDyadicTol);
  }
  // Pieces that tile the cell [1, 2] add up to 1.
  {
    const double cuts[] = {1.0, 1.1, 1.37, 1.6, 1.95, 2.0};
    long double sum = 0.0L;
    for (std::size_t k = 0; k + 1 < sizeof cuts / sizeof cuts[0]; ++k) sum += CapShellFraction(1.0, 2.0, cuts[k], cuts[k + 1]);
    c.Near("fraction.pieces_tile_one_cell", static_cast<double>(sum), 1.0L, kFractionNonDyadicTol);
  }
  // Layers [1.1, 1.45], [1.45, 2.05], [2.05, 2.7] of a sheath in a column with
  // faces 1, 1.2, 1.5, 1.9, 2.4, 3: the fractions weighted with the cell
  // volumes add up to the volume of the shell [1.1, 2.7] over that of the
  // column, (2.7^3 - 1.1^3) / (3^3 - 1^3).
  {
    const double faces[] = {1.0, 1.2, 1.5, 1.9, 2.4, 3.0};
    const double layers[] = {1.1, 1.45, 2.05, 2.7};
    long double weighted = 0.0L;
    for (std::size_t i = 0; i + 1 < sizeof faces / sizeof faces[0]; ++i)
      for (std::size_t k = 0; k + 1 < sizeof layers / sizeof layers[0]; ++k)
        weighted += CapShellFraction(faces[i], faces[i + 1], layers[k], layers[k + 1]) *
                    (Cube(faces[i + 1]) - Cube(faces[i]));
    const long double expected = (Cube(2.7L) - Cube(1.1L)) / (Cube(3.0L) - Cube(1.0L));
    c.Near("fraction.layers_tile_sheath_volume_ratio", static_cast<double>(weighted / 26.0L), expected,
           kFractionNonDyadicTol);
  }
}

// ===========================================================================
// 2. FixedAngleStencil (definition 6; addition (1) to reading y)
// ===========================================================================
void StencilCases(Checks& c) {
  // Uniform faces 0, 0.25, 0.5, 0.75, 1 rad: centres 0.125, 0.375, 0.625,
  // 0.875 (exact).  The radial faces only make the grid a mesh.
  const CapGrid u = Grid({1.0, 2.0}, {0.0, 0.25, 0.5, 0.75, 1.0});

  // Exact stencils: below the first centre the first column alone (weights 1
  // and 0, j_low == j_high, as the declaration of AngleStencil states),
  // between two centres the linear weights (dyadic here), above the last
  // centre the last column alone.
  const auto exact = [&](const std::string& name, const CapGrid& g, double angle, std::size_t jl, std::size_t jh,
                         double wl, double wh) {
    const Result<AngleStencil> r = FixedAngleStencil(g, angle);
    if (!Accepted(c, name, r)) return;
    const AngleStencil& s = r.value();
    const bool ok = s.j_low == jl && s.j_high == jh && s.w_low == wl && s.w_high == wh;
    c.Report(name, ok, StencilText(s), StencilText(jl, jh, wl, wh) + " exactly");
  };
  exact("stencil.uniform.zero_angle_first_column", u, 0.0, 0, 0, 1.0, 0.0);
  exact("stencil.uniform.below_first_centre", u, 0.0625, 0, 0, 1.0, 0.0);
  exact("stencil.uniform.negative_angle", u, -0.3, 0, 0, 1.0, 0.0);
  // 0.25 = midway between 0.125 and 0.375: weights 1/2, 1/2.
  exact("stencil.uniform.midway_0_1", u, 0.25, 0, 1, 0.5, 0.5);
  // 0.4375 = 0.375 + 0.0625, a quarter of the way from centre 1 to centre 2.
  exact("stencil.uniform.quarter_1_2", u, 0.4375, 1, 2, 0.75, 0.25);
  exact("stencil.uniform.midway_2_3", u, 0.75, 2, 3, 0.5, 0.5);
  exact("stencil.uniform.above_last_centre", u, 0.9375, 3, 3, 1.0, 0.0);
  exact("stencil.uniform.far_above_last_face", u, 7.0, 3, 3, 1.0, 0.0);
  {
    const Result<AngleStencil> r = FixedAngleStencil(u, 0.4375);
    if (Accepted(c, "stencil.angle_recorded", r)) c.Equal("stencil.angle_recorded", r.value().angle_rad, 0.4375);
  }

  // Exactly at a centre (reading (a)): weight 1 on that column, 0 elsewhere.
  const auto at_centre = [&](const std::string& name, const CapGrid& g, double angle, std::size_t j) {
    const Result<AngleStencil> r = FixedAngleStencil(g, angle);
    if (!Accepted(c, name, r)) return;
    const AngleStencil& s = r.value();
    // The header: an angle on a centre takes that column alone, so that the
    // sample never depends on a neighbour without weight.
    c.Report(name, s.j_low == j && s.j_high == j && s.w_low == 1.0 && s.w_high == 0.0, StencilText(s),
             StencilText(j, j, 1.0, 0.0));
  };
  at_centre("stencil.uniform.at_first_centre", u, 0.125, 0);
  at_centre("stencil.uniform.at_interior_centre_1", u, 0.375, 1);
  at_centre("stencil.uniform.at_interior_centre_2", u, 0.625, 2);
  at_centre("stencil.uniform.at_last_centre", u, 0.875, 3);

  // A non-dyadic angle: 0.3 lies (0.3 - 0.125) / 0.25 = 0.7 of the way from
  // centre 0 to centre 1.
  const auto near = [&](const std::string& name, const CapGrid& g, double angle, std::size_t jl, std::size_t jh,
                        long double wl, long double wh) {
    const Result<AngleStencil> r = FixedAngleStencil(g, angle);
    if (!Accepted(c, name, r)) return;
    const AngleStencil& s = r.value();
    const bool ok = s.j_low == jl && s.j_high == jh && std::fabs(s.w_low - wl) <= kWeightTol &&
                    std::fabs(s.w_high - wh) <= kWeightTol;
    c.Report(name, ok, StencilText(s),
             StencilText(jl, jh, static_cast<double>(wl), static_cast<double>(wh)) + " weights within " + NumL(kWeightTol));
  };
  near("stencil.uniform.non_dyadic_0.3", u, 0.3, 0, 1, 0.3L, 0.7L);

  // Non-uniform faces 0, 0.1, 0.4, 0.5, 1.2 rad: centres 0.05, 0.25, 0.45,
  // 0.85.  0.3 is 0.05 / 0.2 = 1/4 of the way from centre 1 to centre 2;
  // 0.7 is 0.25 / 0.4 = 5/8 of the way from centre 2 to centre 3.
  const CapGrid n = Grid({1.0, 2.0}, {0.0, 0.1, 0.4, 0.5, 1.2});
  near("stencil.nonuniform.between_1_2", n, 0.3, 1, 2, 0.75L, 0.25L);
  near("stencil.nonuniform.between_2_3", n, 0.7, 2, 3, 0.375L, 0.625L);
  exact("stencil.nonuniform.below_first_centre", n, 0.02, 0, 0, 1.0, 0.0);
  exact("stencil.nonuniform.above_last_centre", n, 1.0, 3, 3, 1.0, 0.0);
  at_centre("stencil.nonuniform.at_centre_2", n, 0.45, 2);

  // Sweep over 63 angles strictly between the first and the last centre of
  // the non-uniform grid: the stencil names two neighbouring columns whose
  // centres bracket the angle, the weights lie in [0, 1], add up to 1, and
  // reproduce the angle itself (linear interpolation is exact for a linear
  // function).  These identities fix the weights without the formula.  An
  // angle within kCapCentreTolerance of the column width of a centre (two of
  // the 63: the centres 0.25 and 0.45) takes that column alone.
  {
    const double centres[] = {0.05, 0.25, 0.45, 0.85};  // (theta_j + theta_{j+1}) / 2 of the faces above
    const double widths[] = {0.1, 0.3, 0.1, 0.7};       // theta_{j+1} - theta_j of the faces above
    int bracket = 0, range = 0, partition = 0, reproduce = 0, on_centre = 0, alone = 0;
    long double worst_partition = 0.0L, worst_reproduce = 0.0L;
    for (int k = 1; k < 64; ++k) {
      const double angle = 0.05 + 0.8 * k / 64.0;
      const Result<AngleStencil> r = FixedAngleStencil(n, angle);
      if (!r.ok()) {
        ++bracket;
        continue;
      }
      const AngleStencil& s = r.value();
      int centre = -1;
      for (int m = 0; m < 4; ++m)
        if (std::fabs(angle - centres[m]) <= kCapCentreTolerance * widths[m]) centre = m;
      if (centre >= 0) {
        ++on_centre;
        if (s.j_low == static_cast<std::size_t>(centre) && s.j_high == s.j_low && s.w_low == 1.0 && s.w_high == 0.0) ++alone;
        continue;
      }
      if (s.j_high != s.j_low + 1 || s.j_high > 3 || !(centres[s.j_low] <= angle && angle <= centres[s.j_high])) {
        ++bracket;
        continue;
      }
      if (!(s.w_low >= 0.0 && s.w_low <= 1.0 && s.w_high >= 0.0 && s.w_high <= 1.0)) ++range;
      const long double sum = static_cast<long double>(s.w_low) + s.w_high;
      const long double rep = static_cast<long double>(s.w_low) * centres[s.j_low] +
                              static_cast<long double>(s.w_high) * centres[s.j_high];
      const long double dp = std::fabs(sum - 1.0L), dr = std::fabs(rep - angle);
      if (!(dp <= kWeightTol)) ++partition;
      if (!(dr <= kWeightTol)) ++reproduce;
      if (dp > worst_partition) worst_partition = dp;
      if (dr > worst_reproduce) worst_reproduce = dr;
    }
    c.Report("stencil.sweep.neighbouring_columns_bracket_angle", bracket == 0, std::to_string(bracket) + " of 63 violate",
             "0 violate");
    c.Report("stencil.sweep.angle_on_a_centre_takes_it_alone", on_centre == 2 && alone == 2,
             std::to_string(alone) + " of " + std::to_string(on_centre) + " angles on a centre take it alone",
             "2 of 2 (the centres 0.25 and 0.45)");
    c.Report("stencil.sweep.weights_in_unit_interval", range == 0, std::to_string(range) + " of 63 violate", "0 violate");
    c.Report("stencil.sweep.weights_add_to_one", partition == 0,
             std::to_string(partition) + " of 63 violate; largest |w_low + w_high - 1| " + NumL(worst_partition),
             "0 violate within " + NumL(kWeightTol));
    c.Report("stencil.sweep.weights_reproduce_angle", reproduce == 0,
             std::to_string(reproduce) + " of 63 violate; largest |sum w c - angle| " + NumL(worst_reproduce),
             "0 violate within " + NumL(kWeightTol));
  }

  // One column: every angle takes it alone.
  const CapGrid one = Grid({1.0, 2.0}, {0.2, 0.6});
  exact("stencil.one_column.zero_angle", one, 0.0, 0, 0, 1.0, 0.0);
  exact("stencil.one_column.at_centre", one, 0.4, 0, 0, 1.0, 0.0);
  exact("stencil.one_column.above_centre", one, 0.5, 0, 0, 1.0, 0.0);
  exact("stencil.one_column.far_above", one, 9.0, 0, 0, 1.0, 0.0);

  // Refusals: an angle that is not finite, a grid that is not a mesh.
  AcceptedCheck(c, "stencil.refuse.control_accepted", FixedAngleStencil(u, 0.3));
  Refused(c, "stencil.refuse.angle_nan", FixedAngleStencil(u, kNaN));
  Refused(c, "stencil.refuse.angle_plus_inf", FixedAngleStencil(u, kInf));
  Refused(c, "stencil.refuse.angle_minus_inf", FixedAngleStencil(u, -kInf));
  const struct {
    const char* name;
    std::vector<double> r, t;
  } bad[] = {{"stencil.refuse.one_radial_face", {1.0}, {0.0, 0.5}},
             {"stencil.refuse.no_radial_face", {}, {0.0, 0.5}},
             {"stencil.refuse.one_polar_face", {1.0, 2.0}, {0.5}},
             {"stencil.refuse.no_polar_face", {1.0, 2.0}, {}},
             {"stencil.refuse.first_radius_zero", {0.0, 1.0}, {0.0, 0.5}},
             {"stencil.refuse.first_radius_negative", {-1.0, 1.0}, {0.0, 0.5}},
             {"stencil.refuse.radial_faces_descending", {2.0, 1.0}, {0.0, 0.5}},
             {"stencil.refuse.radial_faces_equal", {1.0, 2.0, 2.0}, {0.0, 0.5}},
             {"stencil.refuse.radial_faces_not_monotone", {1.0, 2.0, 1.5}, {0.0, 0.5}},
             {"stencil.refuse.radial_face_nan", {1.0, kNaN}, {0.0, 0.5}},
             {"stencil.refuse.polar_faces_descending", {1.0, 2.0}, {0.5, 0.25}},
             {"stencil.refuse.polar_faces_equal", {1.0, 2.0}, {0.0, 0.25, 0.25}},
             {"stencil.refuse.polar_face_nan", {1.0, 2.0}, {0.0, kNaN}},
             {"stencil.refuse.first_polar_face_nan", {1.0, 2.0}, {kNaN, 1.0}},
             {"stencil.refuse.first_polar_face_negative", {1.0, 2.0}, {-0.125, 0.5}},
             {"stencil.refuse.last_polar_face_past_pi", {1.0, 2.0}, {0.5, 3.25}}};
  for (const auto& b : bad) Refused(c, b.name, FixedAngleStencil(Grid(b.r, b.t), 0.1));
}

// ===========================================================================
// 3. CapColumnInventory
// ===========================================================================
// Radial faces 1, 1.2, 1.5, 1.9, 2.4, 3, 3.7 m (6 cells); polar faces 0, 0.3,
// 0.7, 1.2 rad (3 columns).
CapGrid InventoryGrid() { return Grid({1.0, 1.2, 1.5, 1.9, 2.4, 3.0, 3.7}, {0.0, 0.3, 0.7, 1.2}); }

void ColumnInventoryCases(Checks& c) {
  const CapGrid g = InventoryGrid();

  // (i) Constant density rho_0 = 2.5 kg m^-3: cell totals rho_0 (b^3 - a^3)
  // dOmega_j / 3.  A density that is constant within each cell is the case in
  // which the volume-fraction rule is EXACT: the inventory between r_1 and r_2
  // is the integral rho_0 dOmega_j (r_2^3 - r_1^3) / 3 of the continuous
  // definition, whether the radii cut cells or not.
  {
    const long double rho0 = 2.5L;
    const std::vector<double> mass = UniformTotals(g, rho0);
    const long double om1 = BandOfColumn(g, 1), om0 = BandOfColumn(g, 0);
    const auto check = [&](const std::string& name, std::size_t j, double r1, double r2, long double expected) {
      const Result<double> r = CapColumnInventory(g, mass, j, r1, r2);
      if (!Accepted(c, name, r)) return;
      if (expected == 0.0L)
        c.Equal(name, r.value(), 0.0);
      else
        c.Relative(name, r.value(), expected, kSumRel);
    };
    check("column.constant.cuts_two_cells", 1, 1.35, 2.75, rho0 * om1 * ShellPerSr(1.35L, 2.75L));
    check("column.constant.radii_on_faces", 1, 1.5, 2.4, rho0 * om1 * ShellPerSr(1.5L, 2.4L));
    check("column.constant.inside_one_cell", 1, 1.55, 1.8, rho0 * om1 * ShellPerSr(1.55L, 1.8L));
    check("column.constant.beyond_both_ends_whole_column", 0, 0.5, 10.0, rho0 * om0 * ShellPerSr(1.0L, 3.7L));
    check("column.constant.reversed_radii_zero", 2, 2.75, 1.35, 0.0L);
    check("column.constant.equal_radii_zero", 0, 2.0, 2.0, 0.0L);
    check("column.constant.interval_above_mesh_zero", 2, 4.0, 5.0, 0.0L);
    check("column.constant.interval_below_mesh_zero", 2, 0.2, 0.9, 0.0L);
  }

  // (ii) rho = A r^-2 with A = 4 kg m^-1: the mass per unit radius is A dOmega
  // in every cell, the cell total A dOmega (b - a), and the exact inventory
  // between r_1 and r_2 is E = A dOmega (r_2 - r_1).
  // The fraction rule assumes the density constant within a cell.  It is
  // still exact for every whole cell (fraction 1) and every cell left out
  // (fraction 0); only the two cut cells carry an error.  For a cell [a, b]
  // of which [r, b] counts (inner cut), the rule gives
  //   A dOmega (b - a)(b^3 - r^3) / (b^3 - a^3) = A dOmega (b^3 - r^3) / (a^2 + a b + b^2)
  // against A dOmega (b - r), an excess of
  //   A dOmega (b - r)(r - a)(a + b + r) / (a^2 + a b + b^2)  >= 0;
  // for [a, r] (outer cut) the deficit is
  //   A dOmega (r - a)(b - r)(a + b + r) / (a^2 + a b + b^2)  >= 0.
  // With (b - r)(r - a) <= (b - a)^2 / 4, a + b + r <= a + 2 b and
  // a^2 + a b + b^2 >= 3 a^2, either error is at most
  //   A dOmega (b - a)^2 (a + 2 b) / (12 a^2),
  // second order in the cell width: that is the derived tolerance.
  {
    const long double A = 4.0L;
    const std::size_t j = 2;
    const long double om = BandOfColumn(g, j);
    const std::vector<double> mass = Totals(g, [A](std::size_t, std::size_t, double a, double b, long double omega) {
      return A * omega * (static_cast<long double>(b) - a);
    });
    const auto bound = [&](long double a, long double b) { return A * om * (b - a) * (b - a) * (a + 2.0L * b) / (12.0L * a * a); };
    const auto denom = [](long double a, long double b) { return a * a + a * b + b * b; };
    const long double r1 = static_cast<long double>(1.35), r2 = static_cast<long double>(2.75);
    const long double c12 = static_cast<long double>(1.2), c15 = static_cast<long double>(1.5);
    const long double c19 = static_cast<long double>(1.9), c24 = static_cast<long double>(2.4);
    const long double c30 = static_cast<long double>(3.0);
    // [1.35, 2.75]: inner cut cell [1.2, 1.5], whole cells [1.5, 1.9] and
    // [1.9, 2.4], outer cut cell [2.4, 3.0].  The rule value in the form above.
    const long double rule_both = A * om * ((Cube(c15) - Cube(r1)) / denom(c12, c15) + (c19 - c15) + (c24 - c19) +
                                            (Cube(r2) - Cube(c24)) / denom(c24, c30));
    const long double exact_both = A * om * (r2 - r1);
    const Result<double> both = CapColumnInventory(g, mass, j, 1.35, 2.75);
    if (Accepted(c, "column.r_minus_2.cuts_two_cells", both)) {
      c.Relative("column.r_minus_2.cuts_two_cells.equals_fraction_rule", both.value(), rule_both, kSumRel);
      const long double tol = bound(c12, c15) + bound(c24, c30);
      c.Report("column.r_minus_2.cuts_two_cells.within_derived_bound_of_exact",
               std::fabs(both.value() - exact_both) <= tol,
               "|inventory - exact| = " + NumL(std::fabs(both.value() - exact_both)), "at most " + NumL(tol));
    }
    // [1.35, 2.4]: only the inner cut; the rule over-counts.
    const long double rule_in = A * om * ((Cube(c15) - Cube(r1)) / denom(c12, c15) + (c19 - c15) + (c24 - c19));
    const long double exact_in = A * om * (c24 - r1);
    const Result<double> in = CapColumnInventory(g, mass, j, 1.35, 2.4);
    if (Accepted(c, "column.r_minus_2.inner_cut_only", in)) {
      c.Relative("column.r_minus_2.inner_cut_only.equals_fraction_rule", in.value(), rule_in, kSumRel);
      const long double excess = in.value() - exact_in;
      c.Report("column.r_minus_2.inner_cut_only.excess_positive_within_bound",
               excess > 0.0L && excess <= bound(c12, c15), "inventory - exact = " + NumL(excess),
               "in (0, " + NumL(bound(c12, c15)) + "]");
    }
    // [1.5, 2.75]: only the outer cut; the rule under-counts.
    const long double rule_out = A * om * ((c19 - c15) + (c24 - c19) + (Cube(r2) - Cube(c24)) / denom(c24, c30));
    const long double exact_out = A * om * (r2 - c15);
    const Result<double> out = CapColumnInventory(g, mass, j, 1.5, 2.75);
    if (Accepted(c, "column.r_minus_2.outer_cut_only", out)) {
      c.Relative("column.r_minus_2.outer_cut_only.equals_fraction_rule", out.value(), rule_out, kSumRel);
      const long double deficit = exact_out - out.value();
      c.Report("column.r_minus_2.outer_cut_only.deficit_positive_within_bound",
               deficit > 0.0L && deficit <= bound(c24, c30), "exact - inventory = " + NumL(deficit),
               "in (0, " + NumL(bound(c24, c30)) + "]");
    }
    // Radii on faces: no cut cell, exact.
    const Result<double> faces = CapColumnInventory(g, mass, j, 1.5, 3.0);
    if (Accepted(c, "column.r_minus_2.radii_on_faces_exact", faces))
      c.Relative("column.r_minus_2.radii_on_faces_exact", faces.value(), A * om * (c30 - c15), kSumRel);
  }

  // Refusals.
  const std::vector<double> ok_values(Nr(g) * Nt(g), 1.0);
  AcceptedCheck(c, "column.refuse.control_accepted", CapColumnInventory(g, ok_values, 2, 1.3, 2.0));
  Refused(c, "column.refuse.array_one_short", CapColumnInventory(g, std::vector<double>(Nr(g) * Nt(g) - 1, 1.0), 0, 1.3, 2.0));
  Refused(c, "column.refuse.array_one_long", CapColumnInventory(g, std::vector<double>(Nr(g) * Nt(g) + 1, 1.0), 0, 1.3, 2.0));
  Refused(c, "column.refuse.column_past_last", CapColumnInventory(g, ok_values, 3, 1.3, 2.0));
  Refused(c, "column.refuse.column_far_out", CapColumnInventory(g, ok_values, 1000, 1.3, 2.0));
  Refused(c, "column.refuse.inner_radius_nan", CapColumnInventory(g, ok_values, 0, kNaN, 2.0));
  Refused(c, "column.refuse.outer_radius_nan", CapColumnInventory(g, ok_values, 0, 1.3, kNaN));
  Refused(c, "column.refuse.outer_radius_inf", CapColumnInventory(g, ok_values, 0, 1.3, kInf));
  Refused(c, "column.refuse.inner_radius_minus_inf", CapColumnInventory(g, ok_values, 0, -kInf, 2.0));
  Refused(c, "column.refuse.grid_not_a_mesh",
          CapColumnInventory(Grid({1.0, 1.2, 1.5, 1.9, 2.4, 3.0, 3.7}, {0.0, 0.7, 0.3, 1.2}), ok_values, 0, 1.3, 2.0));
}

// ===========================================================================
// 4. EvaluateFixedAngle
// ===========================================================================
// Radial faces 1, 1.5, ..., 5 m (8 cells); polar faces 0, 0.25, 0.5, 0.75,
// 1 rad (4 columns).
CapGrid StatusGrid() { return Grid({1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0}, {0.0, 0.25, 0.5, 0.75, 1.0}); }

// The cut of the status cases on StatusGrid.  Column j = 0..3:
//   front:    radius 3 + j/4 m, extraction width 1/16 + j/32 m, location
//             error 1/32 m, normal speed 800 - 64 j m/s, compression
//             2.5 + j/2, obliquity 0.5 + j/8 rad;
//   contact:  radius 2 + j/8 m, extraction width 1/8 m, location error
//             1/16 + j/16 m, no compression or obliquity (NaN).
// Every number is dyadic with few bits, so interpolation with the weights
// 0, 1/4, 1/2, 3/4, 1 and the sums of widths are exact in binary64.  No
// arrays: the inventories do not exist.
// Columns 1 and 2, used by the stencil T = (1, 2, 3/4, 1/4):
//   j = 1: front 3.25, speed 736, compression 3, obliquity 0.625; contact
//          2.125; combined width 0.09375 + 0.03125 + 0.125 + 0.125 = 0.375;
//   j = 2: front 3.5, speed 672, compression 3.5, obliquity 0.75; contact
//          2.25; combined width 0.125 + 0.03125 + 0.125 + 0.1875 = 0.46875.
CapCut StatusCut() {
  CapCut cut = EmptyCut(4);
  for (std::size_t j = 0; j < 4; ++j) {
    const double x = static_cast<double>(j);
    CapSurface& f = cut.front[j];
    f = Valid(3.0 + 0.25 * x);
    f.extraction_width_m = 0.0625 + 0.03125 * x;
    f.location_error_m = 0.03125;
    f.normal_speed_m_s = 800.0 - 64.0 * x;
    f.compression = 2.5 + 0.5 * x;
    f.obliquity_rad = 0.5 + 0.125 * x;
    CapSurface& m = cut.contact[j];
    m = Valid(2.0 + 0.125 * x);
    m.extraction_width_m = 0.125;
    m.location_error_m = 0.0625 + 0.0625 * x;
    m.compression = kNaN;
    m.obliquity_rad = kNaN;
  }
  return cut;
}

// All inventories and layers of a sample are NaN.
bool AllInventoriesNaN(const CapSample& s) {
  for (std::size_t q = 0; q < 3; ++q) {
    if (!std::isnan(s.inventory[q])) return false;
    for (std::size_t f = 0; f < 3; ++f)
      if (!std::isnan(s.layer[f][q])) return false;
  }
  return true;
}
std::string InventoriesText(const CapSample& s) {
  std::string t = "inventory {" + Num(s.inventory[0]) + ", " + Num(s.inventory[1]) + ", " + Num(s.inventory[2]) + "}";
  for (std::size_t f = 0; f < 3; ++f)
    t += " layer" + std::to_string(f) + " {" + Num(s.layer[f][0]) + ", " + Num(s.layer[f][1]) + ", " + Num(s.layer[f][2]) + "}";
  return t;
}

void SampleInterpolationCases(Checks& c) {
  const CapGrid g = StatusGrid();
  const CapCut cut = StatusCut();

  // Stencil T = (1, 2, 3/4, 1/4).  Interpolated (exact):
  //   front 0.75 * 3.25 + 0.25 * 3.5 = 3.3125; contact 0.75 * 2.125 + 0.25 *
  //   2.25 = 2.15625; thickness 1.15625; speed 552 + 168 = 720; compression
  //   2.25 + 0.875 = 3.125; obliquity 0.46875 + 0.1875 = 0.65625; combined
  //   width 0.28125 + 0.1171875 = 0.3984375; ratio 1.15625 / 0.3984375 (one
  //   correctly rounded division of exact operands).
  {
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, Stencil(1, 2, 0.75, 0.25));
    if (Accepted(c, "sample.two_columns", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.two_columns.status_scored", s.status, CapSampleStatus::scored);
      c.Equal("sample.two_columns.front_radius", s.front_radius_m, 3.3125);
      c.Equal("sample.two_columns.contact_radius", s.contact_radius_m, 2.15625);
      c.Equal("sample.two_columns.thickness", s.thickness_m, 1.15625);
      c.Equal("sample.two_columns.normal_speed", s.normal_speed_m_s, 720.0);
      c.Equal("sample.two_columns.compression", s.compression, 3.125);
      c.Equal("sample.two_columns.obliquity", s.obliquity_rad, 0.65625);
      c.Equal("sample.two_columns.combined_width", s.combined_width_m, 0.3984375);
      c.Equal("sample.two_columns.separation_ratio", s.separation_ratio, 1.15625 / 0.3984375);
      c.Report("sample.null_arrays.inventories_and_layers_nan", AllInventoriesNaN(s), InventoriesText(s), "all nan");
    }
  }
  // Stencil (1, 2, 1/2, 1/2): front 3.375, contact 2.1875, speed 704,
  // compression 3.25, obliquity 0.6875.
  {
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, Stencil(1, 2, 0.5, 0.5));
    if (Accepted(c, "sample.midway", r)) {
      const CapSample& s = r.value();
      c.Equal("sample.midway.front_radius", s.front_radius_m, 3.375);
      c.Equal("sample.midway.contact_radius", s.contact_radius_m, 2.1875);
      c.Equal("sample.midway.normal_speed", s.normal_speed_m_s, 704.0);
      c.Equal("sample.midway.compression", s.compression, 3.25);
      c.Equal("sample.midway.obliquity", s.obliquity_rad, 0.6875);
    }
  }
  // Stencil (1, 2, 0, 1): the values of column 2.
  {
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, Stencil(1, 2, 0.0, 1.0));
    if (Accepted(c, "sample.weight_one_on_high", r)) {
      c.Equal("sample.weight_one_on_high.front_radius", r.value().front_radius_m, 3.5);
      c.Equal("sample.weight_one_on_high.normal_speed", r.value().normal_speed_m_s, 672.0);
    }
  }
  // One column, stencil (2, 2, 1, 0): the numbers of column 2 alone; ratio
  // 1.25 / 0.46875.
  {
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, Stencil(2, 2, 1.0, 0.0));
    if (Accepted(c, "sample.one_column", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.one_column.status_scored", s.status, CapSampleStatus::scored);
      c.Equal("sample.one_column.front_radius", s.front_radius_m, 3.5);
      c.Equal("sample.one_column.contact_radius", s.contact_radius_m, 2.25);
      c.Equal("sample.one_column.thickness", s.thickness_m, 1.25);
      c.Equal("sample.one_column.normal_speed", s.normal_speed_m_s, 672.0);
      c.Equal("sample.one_column.compression", s.compression, 3.5);
      c.Equal("sample.one_column.obliquity", s.obliquity_rad, 0.75);
      c.Equal("sample.one_column.combined_width", s.combined_width_m, 0.46875);
      c.Equal("sample.one_column.separation_ratio", s.separation_ratio, 1.25 / 0.46875);
    }
  }
  // Through FixedAngleStencil: 0 rad takes column 0 alone (front 3, contact
  // 2, speed 800).
  {
    const Result<AngleStencil> st = FixedAngleStencil(g, 0.0);
    if (Accepted(c, "sample.zero_angle_stencil", st)) {
      const Result<CapSample> r = EvaluateFixedAngle(g, cut, st.value());
      if (Accepted(c, "sample.zero_angle", r)) {
        c.Equal("sample.zero_angle.front_radius_of_first_column", r.value().front_radius_m, 3.0);
        c.Equal("sample.zero_angle.contact_radius_of_first_column", r.value().contact_radius_m, 2.0);
        c.Equal("sample.zero_angle.normal_speed_of_first_column", r.value().normal_speed_m_s, 800.0);
      }
    }
  }
}

void SampleStatusCases(Checks& c) {
  const CapGrid g = StatusGrid();
  const AngleStencil t = Stencil(1, 2, 0.75, 0.25);
  // The status of the cut after `change`, with stencil `s`.
  const auto status = [&](const std::string& name, const AngleStencil& s, auto change, CapSampleStatus expected) {
    CapCut cut = StatusCut();
    change(cut);
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, s);
    if (Accepted(c, name, r)) StatusIs(c, name, r.value().status, expected);
  };
  // Pushing the contact radii of columns 1 and 2 to 3.2 and 3.4 m makes the
  // thicknesses 0.05 and 0.1 m, below the combined widths 0.375 and 0.46875.
  const auto crowd = [](CapCut& cut) {
    cut.contact[1].radius_m = 3.2;
    cut.contact[2].radius_m = 3.4;
  };
  // Order of examination: no_contact, no_front, no_limits, front_incomplete,
  // not_separated, scored.  Each case also breaks every later condition, so
  // that only the order decides.
  status("sample.status.base_scored", t, [](CapCut&) {}, CapSampleStatus::scored);
  status("sample.status.no_contact_before_everything", t, [&](CapCut& cut) {
    cut.contact[2].valid = false;
    cut.contact[2].radius_m = 9.0;
    cut.front[2].valid = false;
    cut.front[1].limits = false;
    cut.front[1].compression = kNaN;
    crowd(cut);
  }, CapSampleStatus::no_contact);
  status("sample.status.no_contact_low_column", t, [](CapCut& cut) { cut.contact[1].valid = false; },
         CapSampleStatus::no_contact);
  status("sample.status.no_front_before_limits", t, [&](CapCut& cut) {
    cut.front[2].valid = false;
    cut.contact[1].limits = false;
    cut.front[1].compression = kNaN;
    crowd(cut);
  }, CapSampleStatus::no_front);
  status("sample.status.no_front_low_column", t, [](CapCut& cut) { cut.front[1].valid = false; },
         CapSampleStatus::no_front);
  status("sample.status.no_limits_front_before_incomplete", t, [&](CapCut& cut) {
    cut.front[1].limits = false;
    cut.front[2].normal_speed_m_s = kNaN;
    crowd(cut);
  }, CapSampleStatus::no_limits);
  status("sample.status.no_limits_contact_high_column", t, [](CapCut& cut) { cut.contact[2].limits = false; },
         CapSampleStatus::no_limits);
  status("sample.status.front_incomplete_speed_before_separation", t, [&](CapCut& cut) {
    cut.front[2].normal_speed_m_s = kNaN;
    crowd(cut);
  }, CapSampleStatus::front_incomplete);
  status("sample.status.front_incomplete_compression", t, [](CapCut& cut) { cut.front[1].compression = kNaN; },
         CapSampleStatus::front_incomplete);
  status("sample.status.front_incomplete_obliquity", t, [](CapCut& cut) { cut.front[2].obliquity_rad = kNaN; },
         CapSampleStatus::front_incomplete);
  status("sample.status.not_separated", t, crowd, CapSampleStatus::not_separated);
  // Columns outside the stencil do not matter.
  status("sample.status.columns_outside_stencil_ignored", t, [](CapCut& cut) {
    for (std::size_t j : {std::size_t(0), std::size_t(3)}) {
      cut.front[j] = CapSurface();
      cut.contact[j] = CapSurface();
    }
  }, CapSampleStatus::scored);
  // A one-column stencil looks at its column only.
  status("sample.status.one_column_ignores_neighbour", Stencil(2, 2, 1.0, 0.0),
         [](CapCut& cut) { cut.contact[1].valid = false; }, CapSampleStatus::scored);
  status("sample.status.one_column_own_contact_missing", Stencil(2, 2, 1.0, 0.0),
         [](CapCut& cut) { cut.contact[2].valid = false; }, CapSampleStatus::no_contact);
  // Both columns of a two-column stencil must be valid, even the one whose
  // weight is 0 ("valid in both columns of the stencil").
  status("sample.status.zero_weight_column_still_required", Stencil(1, 2, 1.0, 0.0),
         [](CapCut& cut) { cut.contact[2].valid = false; }, CapSampleStatus::no_contact);
  // Through FixedAngleStencil an angle on the interior centre 0.375 rad of
  // column 1 takes that column alone: a sample there is scored whatever the
  // state of both neighbours, and it is the column's own value.
  {
    CapCut cut = StatusCut();
    for (std::size_t j : {std::size_t(0), std::size_t(2)}) {
      cut.front[j] = CapSurface();
      cut.contact[j] = CapSurface();
    }
    const Result<AngleStencil> st = FixedAngleStencil(g, 0.375);
    if (Accepted(c, "sample.status.on_centre_stencil", st)) {
      const Result<CapSample> r = EvaluateFixedAngle(g, cut, st.value());
      if (Accepted(c, "sample.status.on_centre_ignores_both_neighbours", r)) {
        StatusIs(c, "sample.status.on_centre_ignores_both_neighbours", r.value().status, CapSampleStatus::scored);
        c.Equal("sample.status.on_centre_front_radius_of_its_column", r.value().front_radius_m, 3.25);
        c.Equal("sample.status.on_centre_contact_radius_of_its_column", r.value().contact_radius_m, 2.125);
      }
    }
  }
}

void SampleSeparationCases(Checks& c) {
  const CapGrid g = StatusGrid();
  const auto run = [&](const std::string& name, const AngleStencil& s, auto change, CapSampleStatus expected,
                       double ratio, bool check_ratio) {
    CapCut cut = StatusCut();
    change(cut);
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, s);
    if (!Accepted(c, name, r)) return;
    StatusIs(c, name + ".status", r.value().status, expected);
    if (check_ratio) c.Equal(name + ".ratio", r.value().separation_ratio, ratio);
  };
  // Column 2 alone: thickness 3.5 - 2.25 = 1.25 m.  Widths 0.25 + 0.25 + 0.5 +
  // 0.25 = 1.25 m: the ratio is exactly 1, which does not exceed 1.
  const auto widths_equal = [](CapCut& cut) {
    cut.front[2].extraction_width_m = 0.25;
    cut.front[2].location_error_m = 0.25;
    cut.contact[2].extraction_width_m = 0.5;
    cut.contact[2].location_error_m = 0.25;
  };
  run("sample.separation.ratio_exactly_one_not_scored", Stencil(2, 2, 1.0, 0.0), widths_equal,
      CapSampleStatus::not_separated, 1.0, true);
  // The front 2^-30 m further out: thickness 1.25 + 2^-30 (exact) exceeds 1.25.
  run("sample.separation.just_above_one_scored", Stencil(2, 2, 1.0, 0.0), [&](CapCut& cut) {
    widths_equal(cut);
    cut.front[2].radius_m = 3.5 + std::ldexp(1.0, -30);
  }, CapSampleStatus::scored, (1.25 + std::ldexp(1.0, -30)) / 1.25, true);
  // A location error 2^-30 m larger: the thickness falls short.
  run("sample.separation.just_below_one_not_scored", Stencil(2, 2, 1.0, 0.0), [&](CapCut& cut) {
    widths_equal(cut);
    cut.contact[2].location_error_m = 0.25 + std::ldexp(1.0, -30);
  }, CapSampleStatus::not_separated, 0.0, false);
  // Two columns at weights 1/2: column 1 thickness 3.25 - 2.125 = 1.125 with
  // widths 0.5 + 0.125 + 0.25 + 0.25 = 1.125; column 2 as above.  Both
  // interpolate to 1.1875: ratio exactly 1, not scored.
  run("sample.separation.interpolated_ratio_exactly_one", Stencil(1, 2, 0.5, 0.5), [&](CapCut& cut) {
    widths_equal(cut);
    cut.front[1].extraction_width_m = 0.5;
    cut.front[1].location_error_m = 0.125;
    cut.contact[1].extraction_width_m = 0.25;
    cut.contact[1].location_error_m = 0.25;
  }, CapSampleStatus::not_separated, 1.0, true);
  // Zero widths: any positive thickness exceeds them (1.25 / 0 = +inf).
  run("sample.separation.zero_widths_scored", Stencil(2, 2, 1.0, 0.0), [](CapCut& cut) {
    cut.front[2].extraction_width_m = 0.0;
    cut.front[2].location_error_m = 0.0;
    cut.contact[2].extraction_width_m = 0.0;
    cut.contact[2].location_error_m = 0.0;
  }, CapSampleStatus::scored, kInf, true);
  // Zero widths and zero thickness: 0 does not exceed 0.
  run("sample.separation.zero_widths_zero_thickness_not_scored", Stencil(2, 2, 1.0, 0.0), [](CapCut& cut) {
    cut.front[2].extraction_width_m = 0.0;
    cut.front[2].location_error_m = 0.0;
    cut.contact[2].extraction_width_m = 0.0;
    cut.contact[2].location_error_m = 0.0;
    cut.front[2].radius_m = 2.25;
  }, CapSampleStatus::not_separated, 0.0, false);
}

void SampleExistenceCases(Checks& c) {
  const CapGrid g = StatusGrid();
  // Uniform densities 1, 2 and 3 per m^3 for the three arrays, so that the
  // inventories would exist if both surfaces were valid.
  const std::vector<double> mass = UniformTotals(g, 1.0L), mom = UniformTotals(g, 2.0L), energy = UniformTotals(g, 3.0L);
  const auto with_arrays = [&]() {
    CapCut cut = StatusCut();
    cut.arrays = {{&mass, &mom, &energy}};
    return cut;
  };
  const AngleStencil t = Stencil(1, 2, 0.75, 0.25);

  // Only the front valid: the material boundary of column 2 is not valid (its
  // radius left at 9 m to see that it is not used).  The front's speed,
  // compression and obliquity exist; thickness, combined width, ratio,
  // inventories and layers do not; the contact radius does not exist at the
  // angle; the front radius may (reading (b)).
  {
    CapCut cut = with_arrays();
    cut.contact[2].valid = false;
    cut.contact[2].radius_m = 9.0;
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, t);
    if (Accepted(c, "sample.only_front", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.only_front.status", s.status, CapSampleStatus::no_contact);
      c.Equal("sample.only_front.normal_speed_exists", s.normal_speed_m_s, 720.0);
      c.Equal("sample.only_front.compression_exists", s.compression, 3.125);
      c.Equal("sample.only_front.obliquity_exists", s.obliquity_rad, 0.65625);
      c.Report("sample.only_front.front_radius_nan_or_interpolated",
               std::isnan(s.front_radius_m) || s.front_radius_m == 3.3125, Num(s.front_radius_m), "nan or 3.3125");
      c.IsNaN("sample.only_front.contact_radius", s.contact_radius_m);
      c.IsNaN("sample.only_front.thickness", s.thickness_m);
      c.IsNaN("sample.only_front.combined_width", s.combined_width_m);
      c.IsNaN("sample.only_front.separation_ratio", s.separation_ratio);
      c.Report("sample.only_front.inventories_and_layers_nan", AllInventoriesNaN(s), InventoriesText(s), "all nan");
    }
  }
  // Only the material boundary valid: the front of column 1 is not valid (its
  // numbers left finite: radius 9 m, speed 999 m/s).
  {
    CapCut cut = with_arrays();
    cut.front[1].valid = false;
    cut.front[1].radius_m = 9.0;
    cut.front[1].normal_speed_m_s = 999.0;
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, t);
    if (Accepted(c, "sample.only_contact", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.only_contact.status", s.status, CapSampleStatus::no_front);
      c.Report("sample.only_contact.contact_radius_nan_or_interpolated",
               std::isnan(s.contact_radius_m) || s.contact_radius_m == 2.15625, Num(s.contact_radius_m),
               "nan or 2.15625");
      c.IsNaN("sample.only_contact.front_radius", s.front_radius_m);
      c.IsNaN("sample.only_contact.normal_speed", s.normal_speed_m_s);
      c.IsNaN("sample.only_contact.compression", s.compression);
      c.IsNaN("sample.only_contact.obliquity", s.obliquity_rad);
      c.IsNaN("sample.only_contact.thickness", s.thickness_m);
      c.IsNaN("sample.only_contact.separation_ratio", s.separation_ratio);
      c.Report("sample.only_contact.inventories_and_layers_nan", AllInventoriesNaN(s), InventoriesText(s), "all nan");
    }
  }
  // Both valid, a limit missing: radii, thickness and inventories exist
  // ("as soon as both surfaces are valid in both columns").
  {
    CapCut cut = with_arrays();
    cut.contact[1].limits = false;
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, t);
    if (Accepted(c, "sample.no_limits", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.no_limits.status", s.status, CapSampleStatus::no_limits);
      c.Equal("sample.no_limits.front_radius_exists", s.front_radius_m, 3.3125);
      c.Equal("sample.no_limits.contact_radius_exists", s.contact_radius_m, 2.15625);
      c.Equal("sample.no_limits.thickness_exists", s.thickness_m, 1.15625);
      c.Report("sample.no_limits.mass_inventory_exists", std::isfinite(s.inventory[0]) && s.inventory[0] > 0.0,
               Num(s.inventory[0]), "finite and positive");
    }
  }
  // The front valid without normal speed in column 2: the speed does not
  // exist at the angle, the compression does (3.125), radii and thickness do.
  {
    CapCut cut = with_arrays();
    cut.front[2].normal_speed_m_s = kNaN;
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, t);
    if (Accepted(c, "sample.front_incomplete", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.front_incomplete.status", s.status, CapSampleStatus::front_incomplete);
      c.IsNaN("sample.front_incomplete.normal_speed", s.normal_speed_m_s);
      c.Equal("sample.front_incomplete.compression_exists", s.compression, 3.125);
      c.Equal("sample.front_incomplete.thickness_exists", s.thickness_m, 1.15625);
    }
  }
  // Crossed surfaces (front below the material boundary in column 2): the
  // thickness is negative, the sample not separated, and the sheath empty, so
  // every inventory and layer is 0 (the fraction "0 where negative").
  {
    CapCut cut = with_arrays();
    cut.front[2].radius_m = 2.0;
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, Stencil(2, 2, 1.0, 0.0));
    if (Accepted(c, "sample.crossed", r)) {
      const CapSample& s = r.value();
      StatusIs(c, "sample.crossed.status", s.status, CapSampleStatus::not_separated);
      c.Equal("sample.crossed.thickness_negative", s.thickness_m, -0.25);
      bool zero = true;
      for (std::size_t q = 0; q < 3; ++q) {
        zero = zero && s.inventory[q] == 0.0;
        for (std::size_t f = 0; f < 3; ++f) zero = zero && s.layer[f][q] == 0.0;
      }
      c.Report("sample.crossed.inventories_and_layers_zero", zero, InventoriesText(s), "all 0");
    }
  }
}

// Inventories at a fixed angle on InventoryGrid.  Column j has the material
// boundary at kInvContact[j] and the front at kInvFront[j]; both cut cells.
const double kInvContact[3] = {1.3, 1.45, 1.55};
const double kInvFront[3] = {2.6, 2.95, 3.3};

void SampleInventoryCases(Checks& c) {
  const CapGrid g = InventoryGrid();
  // Uniform densities: mass 2.5 kg m^-3, radial momentum 2.5 * (-1.5) kg m^-2
  // s^-1 (gas falling inward at 1.5 m/s), stored energy 6 J m^-3.
  const long double q_density[3] = {2.5L, 2.5L * -1.5L, 6.0L};
  const std::vector<double> mass = UniformTotals(g, q_density[0]), mom = UniformTotals(g, q_density[1]),
                            energy = UniformTotals(g, q_density[2]);
  CapCut cut = EmptyCut(3);
  for (std::size_t j = 0; j < 3; ++j) {
    cut.front[j] = Valid(kInvFront[j]);
    cut.front[j].extraction_width_m = 0.01;
    cut.contact[j] = Valid(kInvContact[j]);
    cut.contact[j].extraction_width_m = 0.01;
  }
  cut.arrays = {{&mass, &mom, &energy}};
  const long double fractions[3] = {0.05L, 0.10L, 0.20L};  // item 30, pre-declared layer diagnostics

  // Per unit solid angle, a uniform density q gives q (r_s^3 - r^3) / 3 for the
  // sheath from r to r_s of a column; the layer f starts at
  // r = r_c + f (r_s - r_c) of that column.  At a two-column angle each column
  // with its own radii, weighted.
  const auto per_sr = [&](std::size_t j, long double q, long double f) {
    const long double rc = kInvContact[j], rs = kInvFront[j];
    return q * ShellPerSr(rc + f * (rs - rc), rs);
  };
  struct Case {
    const char* name;
    AngleStencil stencil;
  };
  const Case cases[] = {{"sample.inventory.two_columns_own_radii", Stencil(1, 2, 0.75, 0.25)},
                        {"sample.inventory.one_column", Stencil(0, 0, 1.0, 0.0)}};
  const char* qname[3] = {"mass", "radial_momentum", "stored_energy"};
  for (const Case& k : cases) {
    const Result<CapSample> r = EvaluateFixedAngle(g, cut, k.stencil);
    if (!Accepted(c, k.name, r)) continue;
    const CapSample& s = r.value();
    StatusIs(c, std::string(k.name) + ".status", s.status, CapSampleStatus::scored);
    const bool one = k.stencil.j_low == k.stencil.j_high;
    for (std::size_t q = 0; q < 3; ++q) {
      const auto at_angle = [&](long double f) {
        return one ? per_sr(k.stencil.j_low, q_density[q], f)
                   : k.stencil.w_low * per_sr(k.stencil.j_low, q_density[q], f) +
                         k.stencil.w_high * per_sr(k.stencil.j_high, q_density[q], f);
      };
      c.Relative(std::string(k.name) + "." + qname[q], s.inventory[q], at_angle(0.0L), kSumRel);
      for (std::size_t f = 0; f < 3; ++f)
        c.Relative(std::string(k.name) + ".layer" + std::to_string(f) + "." + qname[q], s.layer[f][q], at_angle(fractions[f]),
                   kSumRel);
    }
  }
  // The layer fractions themselves.
  c.Report("sample.layer_fractions_declared",
           Analysis::kCapLayerFractions[0] == 0.05 && Analysis::kCapLayerFractions[1] == 0.10 &&
               Analysis::kCapLayerFractions[2] == 0.20,
           Num(Analysis::kCapLayerFractions[0]) + ", " + Num(Analysis::kCapLayerFractions[1]) + ", " +
               Num(Analysis::kCapLayerFractions[2]),
           "0.05, 0.1, 0.2");

  // A density that is constant in each cell but differs between cells,
  // rho_i = 1 + i/2 kg m^-3 for the radial index i: exact by the rule.  Column
  // 1 (sheath [1.45, 2.95]) alone, written cell by cell:
  //   [1.45, 1.5] of cell 1 (rho 1.5), cells 2 and 3 whole (rho 2, 2.5),
  //   [2.4, 2.95] of cell 4 (rho 3);
  // the 20% layer starts at 1.45 + 0.2 * 1.5 = 1.75 in cell 2.
  {
    const std::vector<double> stepped = Totals(g, [](std::size_t i, std::size_t, double a, double b, long double omega) {
      return (1.0L + 0.5L * i) * ShellPerSr(a, b) * omega;
    });
    CapCut sc = cut;
    sc.arrays = {{&stepped, nullptr, nullptr}};
    const Result<CapSample> r = EvaluateFixedAngle(g, sc, Stencil(1, 1, 1.0, 0.0));
    if (Accepted(c, "sample.inventory.stepped_density", r)) {
      const CapSample& s = r.value();
      const long double whole = 1.5L * ShellPerSr(1.45L, 1.5L) + 2.0L * ShellPerSr(1.5L, 1.9L) + 2.5L * ShellPerSr(1.9L, 2.4L) +
                                3.0L * ShellPerSr(2.4L, 2.95L);
      const long double layer20 = 2.0L * ShellPerSr(1.75L, 1.9L) + 2.5L * ShellPerSr(1.9L, 2.4L) + 3.0L * ShellPerSr(2.4L, 2.95L);
      c.Relative("sample.inventory.stepped_density.mass", s.inventory[0], whole, kSumRel);
      c.Relative("sample.inventory.stepped_density.layer2.mass", s.layer[2][0], layer20, kSumRel);
      c.IsNaN("sample.inventory.stepped_density.null_momentum_nan", s.inventory[1]);
      c.IsNaN("sample.inventory.stepped_density.null_energy_layer_nan", s.layer[1][2]);
    }
  }
}

void SampleRefusalCases(Checks& c) {
  const CapGrid g = StatusGrid();
  const std::vector<double> good(Nr(g) * Nt(g), 1.0), short_array(Nr(g) * Nt(g) - 1, 1.0),
      long_array(Nr(g) * Nt(g) + 1, 1.0);
  const AngleStencil t = Stencil(1, 2, 0.75, 0.25);
  const auto refused_after = [&](const std::string& name, auto change, const AngleStencil& s) {
    CapCut cut = StatusCut();
    cut.arrays = {{&good, &good, &good}};
    change(cut);
    Refused(c, name, EvaluateFixedAngle(g, cut, s));
  };
  {
    CapCut cut = StatusCut();
    cut.arrays = {{&good, &good, &good}};
    cut.front[0] = CapSurface();  // an invalid surface whose numbers are NaN is not an error
    AcceptedCheck(c, "sample.refuse.control_accepted", EvaluateFixedAngle(g, cut, t));
  }
  refused_after("sample.refuse.front_list_short", [](CapCut& cut) { cut.front.pop_back(); }, t);
  refused_after("sample.refuse.contact_list_long", [](CapCut& cut) { cut.contact.push_back(Valid(2.0)); }, t);
  refused_after("sample.refuse.both_lists_empty", [](CapCut& cut) {
    cut.front.clear();
    cut.contact.clear();
  }, t);
  refused_after("sample.refuse.mass_array_short", [&](CapCut& cut) { cut.arrays[0] = &short_array; }, t);
  refused_after("sample.refuse.energy_array_long", [&](CapCut& cut) { cut.arrays[2] = &long_array; }, t);
  refused_after("sample.refuse.stencil_low_past_last", [](CapCut&) {}, Stencil(4, 3, 0.5, 0.5));
  refused_after("sample.refuse.stencil_high_past_last", [](CapCut&) {}, Stencil(3, 4, 0.5, 0.5));
  refused_after("sample.refuse.stencil_weight_nan", [](CapCut&) {}, Stencil(1, 2, kNaN, 0.5));
  refused_after("sample.refuse.stencil_weight_inf", [](CapCut&) {}, Stencil(1, 2, 0.5, kInf));
  // A valid surface whose radius is not finite, also outside the stencil.
  refused_after("sample.refuse.valid_front_radius_nan_outside_stencil", [](CapCut& cut) { cut.front[3].radius_m = kNaN; }, t);
  refused_after("sample.refuse.valid_contact_radius_inf", [](CapCut& cut) { cut.contact[1].radius_m = kInf; }, t);
  // A valid surface with limits whose extraction width or location error is
  // not finite.
  refused_after("sample.refuse.front_with_limits_width_nan", [](CapCut& cut) { cut.front[1].extraction_width_m = kNaN; }, t);
  refused_after("sample.refuse.contact_with_limits_location_error_inf",
                [](CapCut& cut) { cut.contact[2].location_error_m = kInf; }, t);
  // ... or is negative (a width and an error are lengths).
  refused_after("sample.refuse.front_with_limits_width_negative",
                [](CapCut& cut) { cut.front[1].extraction_width_m = -0.0625; }, t);
  refused_after("sample.refuse.contact_with_limits_location_error_negative",
                [](CapCut& cut) { cut.contact[2].location_error_m = -0.03125; }, t);
  // Without limits the two numbers do not exist and are not looked at.
  {
    CapCut cut = StatusCut();
    cut.arrays = {{&good, &good, &good}};
    cut.front[1].limits = false;
    cut.front[1].extraction_width_m = -1.0;
    cut.front[1].location_error_m = kNaN;
    AcceptedCheck(c, "sample.refuse.width_without_limits_not_examined", EvaluateFixedAngle(g, cut, t));
  }
  // A stencil is one column with the weights 1 and 0, or two neighbouring
  // columns whose weights are not negative and add up to one.
  refused_after("sample.refuse.stencil_weights_add_to_less_than_one", [](CapCut&) {}, Stencil(1, 2, 0.5, 0.25));
  refused_after("sample.refuse.stencil_weights_add_to_more_than_one", [](CapCut&) {}, Stencil(1, 2, 0.75, 0.5));
  refused_after("sample.refuse.stencil_weight_negative", [](CapCut&) {}, Stencil(1, 2, 1.25, -0.25));
  refused_after("sample.refuse.stencil_columns_not_neighbours", [](CapCut&) {}, Stencil(0, 2, 0.5, 0.5));
  refused_after("sample.refuse.stencil_columns_reversed", [](CapCut&) {}, Stencil(2, 1, 0.5, 0.5));
  refused_after("sample.refuse.stencil_one_column_with_two_weights", [](CapCut&) {}, Stencil(2, 2, 0.5, 0.5));
  // A grid that is not a mesh (same numbers of faces, polar faces out of order).
  {
    CapCut cut = StatusCut();
    Refused(c, "sample.refuse.grid_not_a_mesh",
            EvaluateFixedAngle(Grid({1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0}, {0.0, 0.5, 0.25, 0.75, 1.0}), cut, t));
  }
}

// ===========================================================================
// 5. EvaluateSector
// ===========================================================================
// Radial faces as InventoryGrid; polar faces 0, 0.2, 0.5, 0.9, 1.3, pi/2 rad
// (5 columns, a hemisphere).  Column j: material boundary 1.3 + 0.05 j m,
// front 2.6 + 0.15 j m.
CapGrid SectorGrid() { return Grid({1.0, 1.2, 1.5, 1.9, 2.4, 3.0, 3.7}, {0.0, 0.2, 0.5, 0.9, 1.3, kPiD / 2.0}); }

void SectorCases(Checks& c) {
  const CapGrid g = SectorGrid();
  const long double q_density[3] = {2.5L, 2.5L * -1.5L, 6.0L};  // as in SampleInventoryCases
  const std::vector<double> mass = UniformTotals(g, q_density[0]), mom = UniformTotals(g, q_density[1]),
                            energy = UniformTotals(g, q_density[2]);
  const auto rc = [](std::size_t j) { return 1.3 + 0.05 * static_cast<double>(j); };
  const auto rs = [](std::size_t j) { return 2.6 + 0.15 * static_cast<double>(j); };
  const auto make = [&]() {
    CapCut cut = EmptyCut(5);
    for (std::size_t j = 0; j < 5; ++j) {
      cut.front[j] = Valid(rs(j));
      cut.contact[j] = Valid(rc(j));
    }
    cut.arrays = {{&mass, &mom, &energy}};
    return cut;
  };
  const long double fractions[3] = {0.05L, 0.10L, 0.20L};
  // A plain sum over the columns j < n of the column inventory q dOmega_j
  // (r_s^3 - r^3) / 3, r the start of the layer f of that column.
  const auto expected = [&](std::size_t n, long double q, long double f) {
    long double sum = 0.0L;
    for (std::size_t j = 0; j < n; ++j) {
      const long double a = rc(j), b = rs(j);
      sum += q * BandOfColumn(g, j) * ShellPerSr(a + f * (b - a), b);
    }
    return sum;
  };
  const char* qname[3] = {"mass", "radial_momentum", "stored_energy"};
  for (std::size_t n : {std::size_t(1), std::size_t(3)}) {
    const std::string name = "sector.columns_" + std::to_string(n);
    const Result<CapSector> r = EvaluateSector(g, make(), n);
    if (!Accepted(c, name, r)) continue;
    c.Truth(name + ".exists", r.value().exists, true);
    for (std::size_t q = 0; q < 3; ++q) {
      c.Relative(name + "." + qname[q], r.value().inventory[q], expected(n, q_density[q], 0.0L), kSumRel);
      for (std::size_t f = 0; f < 3; ++f)
        c.Relative(name + ".layer" + std::to_string(f) + "." + qname[q], r.value().layer[f][q],
                   expected(n, q_density[q], fractions[f]), kSumRel);
    }
  }
  // The whole hemisphere as sector with spherical surfaces at 1.35 and 3.1 m:
  // 2 pi rho_0 (3.1^3 - 1.35^3) / 3.
  {
    CapCut cut = make();
    for (std::size_t j = 0; j < 5; ++j) {
      cut.front[j].radius_m = 3.1;
      cut.contact[j].radius_m = 1.35;
    }
    const Result<CapSector> r = EvaluateSector(g, cut, 5);
    if (Accepted(c, "sector.whole_hemisphere", r))
      c.Relative("sector.whole_hemisphere.mass", r.value().inventory[0], 2.0L * kPiL * 2.5L * ShellPerSr(1.35L, 3.1L), kSumRel);
  }
  // The whole sphere (faces 0, 0.4, 1, 1.6, 2.3, pi): 4 pi rho_0 (...) / 3.
  {
    const CapGrid sphere = Grid({1.0, 1.2, 1.5, 1.9, 2.4, 3.0, 3.7}, {0.0, 0.4, 1.0, 1.6, 2.3, kPiD});
    const std::vector<double> m = UniformTotals(sphere, 2.5L);
    CapCut cut = EmptyCut(5);
    for (std::size_t j = 0; j < 5; ++j) {
      cut.front[j] = Valid(3.1);
      cut.contact[j] = Valid(1.35);
    }
    cut.arrays = {{&m, nullptr, nullptr}};
    const Result<CapSector> r = EvaluateSector(sphere, cut, 5);
    if (Accepted(c, "sector.whole_sphere", r)) {
      c.Relative("sector.whole_sphere.mass", r.value().inventory[0], 4.0L * kPiL * 2.5L * ShellPerSr(1.35L, 3.1L), kSumRel);
      c.IsNaN("sector.whole_sphere.null_momentum_nan", r.value().inventory[1]);
      c.IsNaN("sector.whole_sphere.null_energy_layer_nan", r.value().layer[2][2]);
      c.Relative("sector.whole_sphere.layer1.mass", r.value().layer[1][0],
                 4.0L * kPiL * 2.5L * ShellPerSr(1.35L + 0.1L * (3.1L - 1.35L), 3.1L), kSumRel);
    }
  }
  // Existence: every column of the sector needs both surfaces valid; limits
  // are not required; a column beyond the sector does not matter.
  const auto exists_after = [&](const std::string& name, std::size_t n, auto change, bool expected_exists) {
    CapCut cut = make();
    change(cut);
    const Result<CapSector> r = EvaluateSector(g, cut, n);
    if (!Accepted(c, name, r)) return;
    c.Truth(name, r.value().exists, expected_exists);
    if (!expected_exists) {
      bool nan = true;
      for (std::size_t q = 0; q < 3; ++q) {
        nan = nan && std::isnan(r.value().inventory[q]);
        for (std::size_t f = 0; f < 3; ++f) nan = nan && std::isnan(r.value().layer[f][q]);
      }
      c.Report(name + ".inventories_nan", nan, nan ? "all nan" : "a number exists", "all nan");
    }
  };
  exists_after("sector.exists.front_missing_in_sector", 3, [](CapCut& cut) { cut.front[1].valid = false; }, false);
  exists_after("sector.exists.contact_missing_in_sector", 3, [](CapCut& cut) { cut.contact[2].valid = false; }, false);
  exists_after("sector.exists.column_beyond_sector_ignored", 3, [](CapCut& cut) {
    cut.front[3] = CapSurface();
    cut.contact[4] = CapSurface();
  }, true);
  exists_after("sector.exists.limits_not_required", 3, [](CapCut& cut) {
    for (std::size_t j = 0; j < 5; ++j) cut.front[j].limits = cut.contact[j].limits = false;
  }, true);

  // Refusals.
  AcceptedCheck(c, "sector.refuse.control_accepted", EvaluateSector(g, make(), 5));
  Refused(c, "sector.refuse.empty_sector", EvaluateSector(g, make(), 0));
  Refused(c, "sector.refuse.sector_past_mesh", EvaluateSector(g, make(), 6));
  Refused(c, "sector.refuse.sector_far_past_mesh", EvaluateSector(g, make(), 1000));
  {
    CapCut cut = make();
    cut.front.pop_back();
    Refused(c, "sector.refuse.front_list_short", EvaluateSector(g, cut, 3));
  }
  {
    CapCut cut = make();
    const std::vector<double> wrong(Nr(g) * Nt(g) + 1, 1.0);
    cut.arrays[1] = &wrong;
    Refused(c, "sector.refuse.momentum_array_long", EvaluateSector(g, cut, 3));
  }
  {
    CapCut cut = make();
    cut.contact[4].radius_m = kNaN;
    Refused(c, "sector.refuse.valid_contact_radius_nan_beyond_sector", EvaluateSector(g, cut, 3));
  }
  Refused(c, "sector.refuse.grid_not_a_mesh",
          EvaluateSector(Grid({1.0, 1.2, 1.5, 1.9, 2.4, 3.0, 3.7}, {0.0, 0.2, 0.5, 0.5, 1.3, kPiD / 2.0}), make(), 3));
}

// ===========================================================================
// 6. CapRelativeDifference, CompareSamples
// ===========================================================================
void CompareCases(Checks& c) {
  // |x - x_ref| / |x_ref|; dyadic operands, exact.
  c.Equal("compare.relative.larger", CapRelativeDifference(3.0, 2.0), 0.5);
  c.Equal("compare.relative.smaller", CapRelativeDifference(1.5, 2.0), 0.25);
  c.Equal("compare.relative.negative_reference", CapRelativeDifference(-3.0, -2.0), 0.5);
  c.Equal("compare.relative.opposite_signs", CapRelativeDifference(2.0, -2.0), 2.0);
  c.Equal("compare.relative.equal", CapRelativeDifference(2.0, 2.0), 0.0);
  // 1.1 - 1.0 = 0.10000000000000009 in binary64: within 1e-15 of 0.1.
  c.Near("compare.relative.non_dyadic", CapRelativeDifference(1.1, 1.0), 0.1L, 1e-15L);
  // A zero reference: 0 when the values agree, +inf when they do not.
  c.Equal("compare.relative.zero_reference_agree", CapRelativeDifference(0.0, 0.0), 0.0);
  c.Equal("compare.relative.zero_reference_positive", CapRelativeDifference(1.0, 0.0), kInf);
  c.Equal("compare.relative.zero_reference_negative", CapRelativeDifference(-1.0, 0.0), kInf);
  // A difference whose operands do not both exist is NaN.
  c.IsNaN("compare.relative.value_nan", CapRelativeDifference(kNaN, 1.0));
  c.IsNaN("compare.relative.reference_nan", CapRelativeDifference(1.0, kNaN));
  c.IsNaN("compare.relative.both_nan", CapRelativeDifference(kNaN, kNaN));
  c.IsNaN("compare.relative.value_nan_reference_zero", CapRelativeDifference(kNaN, 0.0));

  CapSample s, r;
  s.front_radius_m = 3.0;     r.front_radius_m = 2.0;     // 0.5
  s.contact_radius_m = 1.5;   r.contact_radius_m = 2.0;   // 0.25
  s.normal_speed_m_s = -750;  r.normal_speed_m_s = -1000; // 250 / 1000 = 0.25
  s.compression = 3.0;        r.compression = 4.0;        // 0.25
  s.obliquity_rad = 0.25;     r.obliquity_rad = 0.75;     // |0.25 - 0.75| = 0.5 rad, absolute
  s.thickness_m = 0.5;        r.thickness_m = 0.0;        // +inf
  s.inventory = {{12.0, -6.0, 0.0}};
  r.inventory = {{8.0, -8.0, 0.0}};                       // 0.5, 0.25, 0
  s.layer[0] = {{kNaN, 1.0, 1.0}};
  r.layer[0] = {{1.0, kNaN, 1.0}};                        // nan, nan, 0
  s.layer[1] = {{2.0, 2.0, 2.0}};
  r.layer[1] = {{1.0, 4.0, -2.0}};                        // 1, 0.5, 2
  s.layer[2] = {{0.0, 5.0, 1.0}};
  r.layer[2] = {{0.0, 0.0, 1.0}};                         // 0, +inf, 0
  const CapDifference d = CompareSamples(s, r);
  c.Equal("compare.samples.front_radius", d.front_radius, 0.5);
  c.Equal("compare.samples.contact_radius", d.contact_radius, 0.25);
  c.Equal("compare.samples.normal_speed_negative_values", d.normal_speed, 0.25);
  c.Equal("compare.samples.compression", d.compression, 0.25);
  c.Equal("compare.samples.obliquity_absolute_radians", d.obliquity_rad, 0.5);
  c.Equal("compare.samples.thickness_zero_reference", d.thickness, kInf);
  c.Equal("compare.samples.inventory_mass", d.inventory[0], 0.5);
  c.Equal("compare.samples.inventory_momentum_negative", d.inventory[1], 0.25);
  c.Equal("compare.samples.inventory_energy_zero_both", d.inventory[2], 0.0);
  c.IsNaN("compare.samples.layer0_value_nan", d.layer[0][0]);
  c.IsNaN("compare.samples.layer0_reference_nan", d.layer[0][1]);
  c.Equal("compare.samples.layer0_equal", d.layer[0][2], 0.0);
  c.Equal("compare.samples.layer1_mass", d.layer[1][0], 1.0);
  c.Equal("compare.samples.layer1_momentum", d.layer[1][1], 0.5);
  c.Equal("compare.samples.layer1_energy_negative_reference", d.layer[1][2], 2.0);
  c.Equal("compare.samples.layer2_zero_agree", d.layer[2][0], 0.0);
  c.Equal("compare.samples.layer2_zero_reference_differs", d.layer[2][1], kInf);
  c.Equal("compare.samples.layer2_equal", d.layer[2][2], 0.0);
  // The obliquity against a zero reference is |x| (absolute), not infinite;
  // a missing obliquity gives NaN.
  CapSample a, b;
  a.obliquity_rad = 0.25;
  b.obliquity_rad = 0.0;
  c.Equal("compare.samples.obliquity_zero_reference_absolute", CompareSamples(a, b).obliquity_rad, 0.25);
  a.obliquity_rad = kNaN;
  c.IsNaN("compare.samples.obliquity_missing", CompareSamples(a, b).obliquity_rad);
  c.IsNaN("compare.samples.front_radius_missing_in_both", CompareSamples(a, b).front_radius);
}

// ===========================================================================
// 7. SheathMassRates and SheathMassBalance
// ===========================================================================
// Radial faces 1, 1.3, 1.7, 2, 2.2, 2.5, 2.9, 3.1, 3.4, 3.8, 4.1, 4.5, 5 m (12
// cells); polar faces 0, 0.1, 0.25, 0.4, 0.55, 0.61, 0.8 rad (6 columns).  The
// sector is the columns 0..3; its conical face is at 0.55 rad, column 4 lies
// beyond it.
CapGrid RatesGrid() {
  return Grid({1.0, 1.3, 1.7, 2.0, 2.2, 2.5, 2.9, 3.1, 3.4, 3.8, 4.1, 4.5, 5.0}, {0.0, 0.1, 0.25, 0.4, 0.55, 0.61, 0.8});
}
constexpr std::size_t kSector = 4;

// SheathMassRates with `mass` as the mass array of `cut`, set here so that no
// pointer outlives its array.
Result<CapSheathRates> Rates(const CapGrid& g, CapCut cut, const std::vector<double>& mass, std::size_t sector,
                             const std::vector<double>& rho, const std::vector<double>& v_theta) {
  cut.arrays = {{&mass, nullptr, nullptr}};
  return SheathMassRates(g, cut, sector, rho, v_theta);
}

// Mean of cos(theta) over the solid angle of the band [t0, t1]:
//   int cos sin dtheta / int sin dtheta = (sin^2 t1 - sin^2 t0) / (2 (cos t0 - cos t1))
//   = sin(t0 + t1) sin(t1 - t0) / (4 sin((t0 + t1) / 2) sin((t1 - t0) / 2))
//   = cos((t0 + t1) / 2) cos((t1 - t0) / 2).
// The radial velocity U cos(theta) of a uniform flow along the axis, averaged
// over a column, is U times this; summed with the solid angles of the columns
// of a cap [0, theta_f] it gives U pi sin^2(theta_f), the exact flux factor.
long double MeanCos(double t0, double t1) {
  const long double a = t0, b = t1;
  return std::cos(0.5L * (a + b)) * std::cos(0.5L * (b - a));
}

std::string RatesText(const CapSheathRates& r) {
  return std::string(r.exists ? "exists" : "does not exist") + ", mass " + Num(r.mass_kg) + ", front " + Num(r.front_kg_s) +
         ", contact " + Num(r.contact_kg_s) + ", cone " + Num(r.cone_kg_s);
}

// Fixture A: an expanding spherical shell in a uniform flow along the axis.
// Gas of uniform density rho_0 = 1.7 kg m^-3 moves with v = U e_z, U = 0.8 m/s
// (v_r = U cos theta, v_theta = -U sin theta): a steady solution of the
// continuity equation.  The front is the sphere r_s(t) moving outward at V,
// the material boundary the sphere r_c(t) moving at W (radial normals).  The
// limit states are the exact gas: density rho_0 and the column mean of v_r
// (MeanCos), so each column's surface transfer is the exact integral over the
// column.  Beside the conical face the two cells carry v_theta = -U sin(theta_f)
// times 1.3 and 0.7, whose mean is the exact face value; the density there is
// rho_0 on both sides, so both readings of "the mean of the two cells" agree.
// With Omega = 2 pi (1 - cos theta_f) = 4 pi sin^2(theta_f / 2) and
// P = pi sin^2(theta_f) (the integral of cos theta over the cap):
//   M       = rho_0 Omega (r_s^3 - r_c^3) / 3
//   front   = rho_0 r_s^2 (V Omega - U P)           (rho (V_n - v.n) over the sphere)
//   contact = rho_0 r_c^2 (U P - W Omega)           (rho (v.n - W_n) over the sphere)
//   cone    = -rho_0 U P (r_s^2 - r_c^2)            (rho v_theta pi (r_s^2 - r_c^2) sin theta_f)
// and front + contact - cone = rho_0 Omega (V r_s^2 - W r_c^2) = dM/dt exactly.
constexpr double kRho0 = 1.7, kU = 0.8;

CapCut UniformFlowCut(const CapGrid& g, double r_c, double r_s, double w, double v) {
  CapCut cut = EmptyCut(Nt(g));
  for (std::size_t j = 0; j < Nt(g); ++j) {
    const double t0 = g.theta_face_rad[j], t1 = g.theta_face_rad[j + 1];
    const double v_r = static_cast<double>(kU * MeanCos(t0, t1));
    // The polar component of the limit state is multiplied by n_theta = 0.
    const double v_t = -kU * std::sin(0.5 * (t0 + t1));
    cut.front[j] = Moving(r_s, 1.0, 0.0, v, kRho0, v_r, v_t);
    cut.contact[j] = Moving(r_c, 1.0, 0.0, w, kRho0, v_r, v_t);
  }
  return cut;
}

std::vector<double> UniformFlowVTheta(const CapGrid& g) {
  const double tf = g.theta_face_rad[kSector];
  return Field(g, [&](std::size_t, std::size_t j) {
    if (j == kSector - 1) return -kU * std::sin(tf) * 1.3;
    if (j == kSector) return -kU * std::sin(tf) * 0.7;
    return -kU * std::sin(0.5 * (g.theta_face_rad[j] + g.theta_face_rad[j + 1]));
  });
}

void RatesExpandingShellCase(Checks& c) {
  const CapGrid g = RatesGrid();
  const std::vector<double> mass = UniformTotals(g, kRho0);
  const std::vector<double> rho = Field(g, [](std::size_t, std::size_t) { return kRho0; });
  const std::vector<double> v_theta = UniformFlowVTheta(g);
  // Interval [2, 2.5] s; the front from 3.25 to 3.875 m (V = 1.25 m/s), the
  // material boundary from 2.125 to 2.375 m (W = 0.5 m/s).  All dyadic, none
  // on a face (each cuts a cell).
  const double t0 = 2.0, t1 = 2.5, V = 1.25, W = 0.5;
  const double rs0 = 3.25, rs1 = 3.875, rc0 = 2.125, rc1 = 2.375;
  const Result<CapSheathRates> a0 = Rates(g, UniformFlowCut(g, rc0, rs0, W, V), mass, kSector, rho, v_theta);
  const Result<CapSheathRates> a1 = Rates(g, UniformFlowCut(g, rc1, rs1, W, V), mass, kSector, rho, v_theta);
  if (!Accepted(c, "rates.shell_in_flow.cut0", a0) || !Accepted(c, "rates.shell_in_flow.cut1", a1)) return;

  const long double tf = g.theta_face_rad[kSector];
  const long double omega = 4.0L * kPiL * std::sin(0.5L * tf) * std::sin(0.5L * tf);
  const long double p = kPiL * std::sin(tf) * std::sin(tf);
  const long double rho0 = kRho0, u = kU;
  const auto mass_of = [&](long double rc, long double rs) { return rho0 * omega * ShellPerSr(rc, rs); };
  const auto front_of = [&](long double rs) { return rho0 * rs * rs * (V * omega - u * p); };
  const auto contact_of = [&](long double rc) { return rho0 * rc * rc * (u * p - W * omega); };
  const auto cone_of = [&](long double rc, long double rs) { return -rho0 * u * p * (rs * rs - rc * rc); };
  const CapSheathRates& r0 = a0.value();
  const CapSheathRates& r1 = a1.value();
  c.Truth("rates.shell_in_flow.cut0.exists", r0.exists, true);
  c.Relative("rates.shell_in_flow.cut0.mass", r0.mass_kg, mass_of(rc0, rs0), kSumRel);
  c.Relative("rates.shell_in_flow.cut0.front", r0.front_kg_s, front_of(rs0), kSumRel);
  c.Relative("rates.shell_in_flow.cut0.contact", r0.contact_kg_s, contact_of(rc0), kSumRel);
  c.Relative("rates.shell_in_flow.cut0.cone", r0.cone_kg_s, cone_of(rc0, rs0), kSumRel);
  c.Relative("rates.shell_in_flow.cut1.mass", r1.mass_kg, mass_of(rc1, rs1), kSumRel);
  c.Relative("rates.shell_in_flow.cut1.front", r1.front_kg_s, front_of(rs1), kSumRel);
  c.Relative("rates.shell_in_flow.cut1.contact", r1.contact_kg_s, contact_of(rc1), kSumRel);
  c.Relative("rates.shell_in_flow.cut1.cone", r1.cone_kg_s, cone_of(rc1, rs1), kSumRel);

  // Balance, from calculus rather than the trapezoid formula: for r linear in
  // t, int r^2 dt = (r_1^3 - r_0^3) / (3 rdot) and the trapezoid rule exceeds
  // it by rdot^2 dt^3 / 6 (f = r^2 has f'' = 2 rdot^2, error dt^3 f'' / 12).
  const Result<CapMassBalance> bal = SheathMassBalance(r0, t0, r1, t1);
  if (!Accepted(c, "balance.shell_in_flow", bal)) return;
  const CapMassBalance& b = bal.value();
  const long double dt = t1 - t0;
  const long double trap_rs2 = (Cube(rs1) - Cube(rs0)) / (3.0L * V) + static_cast<long double>(V) * V * dt * dt * dt / 6.0L;
  const long double trap_rc2 = (Cube(rc1) - Cube(rc0)) / (3.0L * W) + static_cast<long double>(W) * W * dt * dt * dt / 6.0L;
  const long double change = mass_of(rc1, rs1) - mass_of(rc0, rs0);
  const long double front = rho0 * (V * omega - u * p) * trap_rs2;
  const long double contact = rho0 * (u * p - W * omega) * trap_rc2;
  const long double cone = -rho0 * u * p * (trap_rs2 - trap_rc2);
  // The residual is the truncation of the trapezoid rule alone,
  // rho_0 Omega (dr_c^3 - dr_s^3) / 6 with dr = rdot dt; the flow terms cancel
  // exactly at each time and therefore in the trapezoid rule as well.
  const long double drs = V * dt, drc = W * dt;
  const long double residual = rho0 * omega * (Cube(drc) - Cube(drs)) / 6.0L;
  const long double scale = std::fabs(mass_of(rc0, rs0)) + std::fabs(mass_of(rc1, rs1)) + std::fabs(front) +
                            std::fabs(contact) + std::fabs(cone);
  const long double tol = kBalanceRel * scale;
  c.Near("balance.shell_in_flow.change", b.change_kg, change, tol);
  c.Near("balance.shell_in_flow.front", b.front_kg, front, tol);
  c.Near("balance.shell_in_flow.contact", b.contact_kg, contact, tol);
  c.Near("balance.shell_in_flow.cone", b.cone_kg, cone, tol);
  c.Near("balance.shell_in_flow.residual_is_trapezoid_truncation", b.residual_kg, residual, tol);
  c.Near("balance.shell_in_flow.scale", b.scale_kg, scale, tol);
  c.Near("balance.shell_in_flow.relative", b.relative, std::fabs(residual) / scale, kBalanceRel);
}

void RatesWindCases(Checks& c) {
  const CapGrid g = RatesGrid();
  // A steady spherical wind rho = A / r^2, v_r = U (rho v_r r^2 constant):
  // cell totals A dOmega (b - a); the sheath mass A Omega (r_s - r_c) when both
  // radii lie on faces (no cut cell: exact).  The limit densities differ at
  // the two surfaces (A / r_s^2 upstream of the front, A / r_c^2 outside the
  // material boundary), and rho (V - U) r_s^2 Omega = A Omega (V - U).
  const long double A = 3.0L;
  const long double omega = 4.0L * kPiL * std::sin(0.5L * 0.55L) * std::sin(0.5L * 0.55L);
  const std::vector<double> mass = Totals(g, [A](std::size_t, std::size_t, double a, double b, long double om) {
    return A * om * (static_cast<long double>(b) - a);
  });
  const std::vector<double> rho = Field(g, [&](std::size_t i, std::size_t) {
    const long double a = g.r_face_m[i], b = g.r_face_m[i + 1];
    return static_cast<double>(A * (b - a) / ShellPerSr(a, b));  // the cell mean of A / r^2
  });
  const std::vector<double> still(Nr(g) * Nt(g), 0.0);
  const auto wind_cut = [&](double r_c, double r_s, double w, double v, double u) {
    CapCut cut = EmptyCut(Nt(g));
    for (std::size_t j = 0; j < Nt(g); ++j) {
      cut.front[j] = Moving(r_s, 1.0, 0.0, v, static_cast<double>(A / (static_cast<long double>(r_s) * r_s)), u, 0.0);
      cut.contact[j] = Moving(r_c, 1.0, 0.0, w, static_cast<double>(A / (static_cast<long double>(r_c) * r_c)), u, 0.0);
    }
    return cut;
  };

  // (A2) Surfaces on faces moving through the wind, U = 0.6 m/s: the material
  // boundary 2 -> 2.5 m (W = 1 m/s), the front 3.4 -> 4.1 m (V = 1.4 m/s) over
  // [10, 10.5] s.  M_0 = 1.4 A Omega, M_1 = 1.6 A Omega; front A Omega (1.4 -
  // 0.6) = 0.8 A Omega and contact A Omega (0.6 - 1) = -0.4 A Omega at both
  // times, so the trapezoid rule is exact and the residual vanishes.
  {
    const Result<CapSheathRates> a0 = Rates(g, wind_cut(2.0, 3.4, 1.0, 1.4, 0.6), mass, kSector, rho, still);
    const Result<CapSheathRates> a1 = Rates(g, wind_cut(2.5, 4.1, 1.0, 1.4, 0.6), mass, kSector, rho, still);
    if (Accepted(c, "rates.wind_on_faces.cut0", a0) && Accepted(c, "rates.wind_on_faces.cut1", a1)) {
      const CapSheathRates& r0 = a0.value();
      const CapSheathRates& r1 = a1.value();
      c.Relative("rates.wind_on_faces.cut0.mass", r0.mass_kg, 1.4L * A * omega, kSumRel);
      c.Relative("rates.wind_on_faces.cut1.mass", r1.mass_kg, 1.6L * A * omega, kSumRel);
      c.Relative("rates.wind_on_faces.cut0.front", r0.front_kg_s, 0.8L * A * omega, kSumRel);
      c.Relative("rates.wind_on_faces.cut1.front", r1.front_kg_s, 0.8L * A * omega, kSumRel);
      c.Relative("rates.wind_on_faces.cut0.contact", r0.contact_kg_s, -0.4L * A * omega, kSumRel);
      c.Equal("rates.wind_on_faces.cut0.cone_zero_without_polar_flow", r0.cone_kg_s, 0.0);
      const Result<CapMassBalance> bal = SheathMassBalance(r0, 10.0, r1, 10.5);
      if (Accepted(c, "balance.wind_on_faces", bal)) {
        const long double scale = (1.4L + 1.6L + 0.4L + 0.2L) * A * omega;
        c.Near("balance.wind_on_faces.residual_zero", bal.value().residual_kg, 0.0L, kBalanceRel * scale);
        c.Near("balance.wind_on_faces.scale", bal.value().scale_kg, scale, kBalanceRel * scale);
      }
    }
  }
  // (B) A front and a material boundary at rest (3.3 and 2.1 m, cutting
  // cells) in the same wind: the mass leaves through the front at A Omega U
  // and enters through the material boundary at the same rate; two identical
  // cuts give a change of exactly 0 and a residual at rounding level.
  {
    const Result<CapSheathRates> a = Rates(g, wind_cut(2.1, 3.3, 0.0, 0.0, 0.6), mass, kSector, rho, still);
    if (Accepted(c, "rates.front_at_rest_outflow", a)) {
      const CapSheathRates& r = a.value();
      c.Relative("rates.front_at_rest_outflow.front_leaves", r.front_kg_s, -0.6L * A * omega, kSumRel);
      c.Relative("rates.front_at_rest_outflow.contact_enters", r.contact_kg_s, 0.6L * A * omega, kSumRel);
      const Result<CapMassBalance> bal = SheathMassBalance(r, 1.0, r, 3.0);
      if (Accepted(c, "balance.front_at_rest", bal)) {
        c.Equal("balance.front_at_rest.change_exactly_zero", bal.value().change_kg, 0.0);
        c.Near("balance.front_at_rest.residual_zero", bal.value().residual_kg, 0.0L, kBalanceRel * bal.value().scale_kg);
        c.Near("balance.front_at_rest.relative_zero", bal.value().relative, 0.0L, kBalanceRel);
      }
    }
    // Inflow (U = -0.6 m/s, gas falling through a standing front): mass enters
    // through the front.
    const Result<CapSheathRates> in = Rates(g, wind_cut(2.1, 3.3, 0.0, 0.0, -0.6), mass, kSector, rho, still);
    if (Accepted(c, "rates.front_at_rest_inflow", in))
      c.Relative("rates.front_at_rest_inflow.front_enters", in.value().front_kg_s, 0.6L * A * omega, kSumRel);
  }
}

void RatesComovingCases(Checks& c) {
  const CapGrid g = RatesGrid();
  const std::vector<double> mass = UniformTotals(g, kRho0);
  const std::vector<double> rho = Field(g, [](std::size_t, std::size_t) { return kRho0; });
  const std::vector<double> still(Nr(g) * Nt(g), 0.0);
  // (C1) A spherical material boundary moving with the gas: W_n = 0.7 m/s and
  // the outer gas (v_r, v_theta) = (0.7, 0.3) m/s with n = (1, 0): v.n - W_n = 0
  // exactly, no transfer.
  {
    CapCut cut = EmptyCut(Nt(g));
    for (std::size_t j = 0; j < Nt(g); ++j) {
      cut.front[j] = Moving(3.3, 1.0, 0.0, 0.0, kRho0, 0.0, 0.0);
      cut.contact[j] = Moving(2.1, 1.0, 0.0, 0.7, kRho0, 0.7, 0.3);
    }
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, still);
    if (Accepted(c, "rates.comoving_sphere", r)) c.Equal("rates.comoving_sphere.contact_zero", r.value().contact_kg_s, 0.0);
  }
  // (C2) A tilted material boundary moving with a uniform flow along the axis:
  // the plane z = 1.8 m, tracked at each column centre theta_c (r = 1.8 /
  // cos theta_c, n = (cos theta_c, -sin theta_c) = e_z), W_n = U = 0.9 m/s, the
  // outer gas v = U e_z = (U cos theta_c, -U sin theta_c).  v.n = U (cos^2 +
  // sin^2) = U up to a few roundings, so the transfer vanishes up to 1e-14 of
  // rho U times the area of the boundary inside the sector.
  {
    const double u = 0.9;
    CapCut cut = EmptyCut(Nt(g));
    long double area = 0.0L;
    for (std::size_t j = 0; j < Nt(g); ++j) {
      const double tc = 0.5 * (g.theta_face_rad[j] + g.theta_face_rad[j + 1]);
      const double ct = std::cos(tc), st = std::sin(tc);
      cut.front[j] = Moving(3.0 / ct, ct, -st, 0.0, kRho0, 0.0, 0.0);
      cut.contact[j] = Moving(1.8 / ct, ct, -st, u, kRho0, u * ct, -u * st);
      if (j < kSector) area += BandOfColumn(g, j) * (1.8L / ct) * (1.8L / ct) / ct;
    }
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, still);
    if (Accepted(c, "rates.comoving_tilted", r))
      c.Near("rates.comoving_tilted.contact_zero", r.value().contact_kg_s, 0.0L, 1e-14L * kRho0 * u * area);
  }
}

void RatesConeCases(Checks& c) {
  const CapGrid g = RatesGrid();
  const std::vector<double> mass = UniformTotals(g, kRho0);
  // (D) Surfaces at rest, gas at rest in the limit states, a polar flow in
  // the cells.  Column 3 (inside): material boundary 2.05 m, front 3.2 m;
  // column 4 (beyond): 2.25 m and 3.5 m.  The face radii are the means, 2.15
  // and 3.35 m.  With the faces 2, 2.2, 2.5, 2.9, 3.1, 3.4 the part of the cone
  // between them is [2.15, 2.2] of cell 3, cells 4, 5, 6 whole and [3.1, 3.35]
  // of cell 7.  The area of the cone between r_1 and r_2 is
  // pi (r_2^2 - r_1^2) sin(theta_f), theta_f = 0.55 rad.
  const auto cut_d = [&]() {
    CapCut cut = EmptyCut(Nt(g));
    for (std::size_t j = 0; j < Nt(g); ++j) {
      const bool beyond = j >= kSector;
      cut.front[j] = Moving(beyond ? 3.5 : 3.2, 1.0, 0.0, 0.0, kRho0, 0.0, 0.0);
      cut.contact[j] = Moving(beyond ? 2.25 : 2.05, 1.0, 0.0, 0.0, kRho0, 0.0, 0.0);
    }
    return cut;
  };
  const long double sin_f = std::sin(static_cast<long double>(0.55));
  const auto ring = [&](long double r1, long double r2) { return kPiL * (r2 * r2 - r1 * r1) * sin_f; };
  const std::vector<double> rho_uniform = Field(g, [](std::size_t, std::size_t) { return kRho0; });
  // (D1) Uniform density 1.7 and polar velocity 0.9 m/s: 1.7 * 0.9 * area.
  {
    const std::vector<double> w = Field(g, [](std::size_t, std::size_t) { return 0.9; });
    const Result<CapSheathRates> r = Rates(g, cut_d(), mass, kSector, rho_uniform, w);
    if (Accepted(c, "rates.polar_flow.uniform", r)) {
      c.Relative("rates.polar_flow.uniform.cone", r.value().cone_kg_s, kRho0 * 0.9L * ring(2.15L, 3.35L), kSumRel);
      c.Equal("rates.polar_flow.uniform.front_zero", r.value().front_kg_s, 0.0);
      c.Equal("rates.polar_flow.uniform.contact_zero", r.value().contact_kg_s, 0.0);
    }
    const std::vector<double> back = Field(g, [](std::size_t, std::size_t) { return -0.9; });
    const Result<CapSheathRates> rb = Rates(g, cut_d(), mass, kSector, rho_uniform, back);
    if (Accepted(c, "rates.polar_flow.inward", rb))
      c.Relative("rates.polar_flow.inward.cone_negative", rb.value().cone_kg_s, -kRho0 * 0.9L * ring(2.15L, 3.35L), kSumRel);
  }
  // (D2) Density 1 + i/10 in column 3 and 2 + i/10 in column 4 (radial index
  // i), polar velocity 0.9: the face density 1.5 + i/10, cell by cell.
  {
    const std::vector<double> rho = Field(g, [](std::size_t i, std::size_t j) {
      return (j == kSector ? 2.0 : 1.0) + 0.1 * static_cast<double>(i);
    });
    const std::vector<double> w = Field(g, [](std::size_t, std::size_t) { return 0.9; });
    const Result<CapSheathRates> r = Rates(g, cut_d(), mass, kSector, rho, w);
    const long double expected = 0.9L * (1.8L * ring(2.15L, 2.2L) + 1.9L * ring(2.2L, 2.5L) + 2.0L * ring(2.5L, 2.9L) +
                                         2.1L * ring(2.9L, 3.1L) + 2.2L * ring(3.1L, 3.35L));
    if (Accepted(c, "rates.polar_flow.stepped_density", r))
      c.Relative("rates.polar_flow.stepped_density.cone", r.value().cone_kg_s, expected, kSumRel);
  }
  // (D3) Reading (d): density 1 inside and 3 beyond, polar velocity 2 inside
  // and 0 beyond.  Mean density 2 times mean velocity 1 gives 2 per unit area;
  // the mean of the products would give 1.
  {
    const std::vector<double> rho = Field(g, [](std::size_t, std::size_t j) { return j == kSector ? 3.0 : 1.0; });
    const std::vector<double> w = Field(g, [](std::size_t, std::size_t j) { return j == kSector ? 0.0 : 2.0; });
    const Result<CapSheathRates> r = Rates(g, cut_d(), mass, kSector, rho, w);
    if (Accepted(c, "rates.polar_flow.mean_density_times_mean_velocity", r))
      c.Relative("rates.polar_flow.mean_density_times_mean_velocity.cone", r.value().cone_kg_s, 2.0L * ring(2.15L, 3.35L),
                 kSumRel);
  }
}

void RatesTiltedCases(Checks& c) {
  // (E1) One column with a 3-4-5 normal.  Grid: radial faces 1, 2, 3, 4 m;
  // polar faces 0, pi/3, pi/2 (column 0 has dOmega = pi); sector 1.
  //   front:   r = 2.5 m, n = (0.6, 0.8), V_n = 3 m/s, upstream rho 1.5,
  //            v = (1, 0.5): v.n = 0.6 + 0.4 = 1, area 2.5^2 pi / 0.6,
  //            rate 1.5 (3 - 1) 6.25 pi / 0.6 = 31.25 pi;
  //   contact: r = 1.5 m, n = (0.8, -0.6), W_n = 0.5 m/s, outer rho 2,
  //            v = (2, 1): v.n = 1.6 - 0.6 = 1, area 2.25 pi / 0.8,
  //            rate 2 (1 - 0.5) 2.25 pi / 0.8 = 2.8125 pi;
  //   mass:    uniform 1 kg m^-3, pi (2.5^3 - 1.5^3) / 3 = 12.25 pi / 3.
  // The inputs 0.6, 0.8 and pi/3 carry relative errors below 1e-16; with the
  // module's few roundings: relative 1e-14.
  {
    const CapGrid g = Grid({1.0, 2.0, 3.0, 4.0}, {0.0, kPiD / 3.0, kPiD / 2.0});
    const std::vector<double> mass = UniformTotals(g, 1.0L);
    const std::vector<double> rho(Nr(g) * Nt(g), 1.0), zero(Nr(g) * Nt(g), 0.0);
    CapCut cut = EmptyCut(2);
    cut.front[0] = Moving(2.5, 0.6, 0.8, 3.0, 1.5, 1.0, 0.5);
    cut.contact[0] = Moving(1.5, 0.8, -0.6, 0.5, 2.0, 2.0, 1.0);
    cut.front[1] = Valid(2.5);
    cut.contact[1] = Valid(1.5);
    const Result<CapSheathRates> r = Rates(g, cut, mass, 1, rho, zero);
    if (Accepted(c, "rates.tilted_single", r)) {
      c.Relative("rates.tilted_single.front_area_r2_dOmega_over_nr", r.value().front_kg_s, 31.25L * kPiL, 1e-14L);
      c.Relative("rates.tilted_single.contact_area_r2_dOmega_over_nr", r.value().contact_kg_s, 2.8125L * kPiL, 1e-14L);
      c.Relative("rates.tilted_single.mass", r.value().mass_kg, 12.25L * kPiL / 3.0L, 1e-14L);
    }
  }

  // (E2) Tilted plane surfaces in still gas: the front is the plane z = Z(t)
  // moving along the axis at V = 1 m/s, the material boundary the plane
  // z = C(t) at W = 0.25 m/s, over [0, 0.5] s with Z: 2.5 -> 3, C: 1.5 ->
  // 1.625 m.  In column j the surfaces are tracked at the centre theta_c: r =
  // Z / cos theta_c, n = e_z = (cos theta_c, -sin theta_c), V_n = V.  Along the
  // ray theta_c the tracked radius moves at rdot = V / cos theta_c, and the
  // remapped mass of the column, rho dOmega (r_s^3 - r_c^3) / 3 (uniform
  // density: exact), changes at rho dOmega (r_s^2 rdot_s - r_c^2 rdot_c).  The
  // transfer rho V_n r^2 dOmega / n_r equals rho dOmega r^2 rdot because
  // V_n = rdot n_r: the area factor 1 / n_r is what makes the balance close.
  // With radii linear in time the residual is the trapezoid truncation
  //   sum_j rho dOmega_j (dr_c,j^3 - dr_s,j^3) / 6,  dr = rdot dt.
  // Without the factor 1 / n_r the front transfer would be short by up to
  // 1 - cos(0.475) = 11%.
  {
    const CapGrid g = RatesGrid();
    const std::vector<double> mass = UniformTotals(g, kRho0);
    const std::vector<double> rho = Field(g, [](std::size_t, std::size_t) { return kRho0; });
    const std::vector<double> still(Nr(g) * Nt(g), 0.0);
    const double V = 1.0, W = 0.25, t0 = 0.0, t1 = 0.5;
    const auto planes = [&](double z_front, double z_contact) {
      CapCut cut = EmptyCut(Nt(g));
      for (std::size_t j = 0; j < Nt(g); ++j) {
        const double tc = 0.5 * (g.theta_face_rad[j] + g.theta_face_rad[j + 1]);
        const double ct = std::cos(tc), st = std::sin(tc);
        cut.front[j] = Moving(z_front / ct, ct, -st, V, kRho0, 0.0, 0.0);
        cut.contact[j] = Moving(z_contact / ct, ct, -st, W, kRho0, 0.0, 0.0);
      }
      return cut;
    };
    const Result<CapSheathRates> a0 = Rates(g, planes(2.5, 1.5), mass, kSector, rho, still);
    const Result<CapSheathRates> a1 = Rates(g, planes(3.0, 1.625), mass, kSector, rho, still);
    if (Accepted(c, "rates.tilted_planes.cut0", a0) && Accepted(c, "rates.tilted_planes.cut1", a1)) {
      long double front0 = 0.0L, contact0 = 0.0L, residual = 0.0L;
      for (std::size_t j = 0; j < kSector; ++j) {
        const long double tc = 0.5L * (static_cast<long double>(g.theta_face_rad[j]) + g.theta_face_rad[j + 1]);
        const long double om = BandOfColumn(g, j), ct = std::cos(tc);
        const long double rs = 2.5L / ct, rc = 1.5L / ct, rdot_s = V / ct, rdot_c = W / ct;
        front0 += kRho0 * om * rs * rs * rdot_s;
        contact0 -= kRho0 * om * rc * rc * rdot_c;
        residual += kRho0 * om * (Cube(rdot_c * (t1 - t0)) - Cube(rdot_s * (t1 - t0))) / 6.0L;
      }
      c.Relative("rates.tilted_planes.cut0.front_equals_volume_growth", a0.value().front_kg_s, front0, kSumRel);
      c.Relative("rates.tilted_planes.cut0.contact_equals_volume_loss", a0.value().contact_kg_s, contact0, kSumRel);
      c.Equal("rates.tilted_planes.cut0.cone_zero_in_still_gas", a0.value().cone_kg_s, 0.0);
      const Result<CapMassBalance> bal = SheathMassBalance(a0.value(), t0, a1.value(), t1);
      if (Accepted(c, "balance.tilted_planes", bal))
        c.Near("balance.tilted_planes.residual_is_trapezoid_truncation", bal.value().residual_kg, residual,
               kBalanceRel * bal.value().scale_kg);
    }
  }

  // (E3) The area rule against the true area of a tilted surface.  The plane
  // z = Z = 2 m moves at V = 1 m/s into still gas of unit density; the sector
  // is [0, theta_f], theta_f = 0.6 rad, in N equal columns, with one column
  // [0.6, 0.7] beyond.  The exact transfer is rho V times the area of the
  // plane inside the cone, pi Z^2 tan^2(theta_f).  Per column the rule
  // evaluates h(theta) = Z^2 / cos^3(theta) at the centre against the exact
  // 2 pi int h sin dtheta; with half-width d = theta_f / (2 N) the column error
  // is at most 2 pi d^3 (2 H1 + H2) / 3 (first-order term: int (theta -
  // theta_c) sin dtheta = 2 cos theta_c (sin d - d cos d) <= 2 d^3 / 3;
  // second-order term: H2 / 2 times int (theta - theta_c)^2 sin dtheta <=
  // 2 d^3 / 3), where on [0, theta_f]
  //   H1 = max |h'|  = 3 Z^2 sec^3 tan,  H2 = max |h''| = 3 Z^2 (3 sec^3 tan^2 + sec^5),
  // both at theta_f.  Summed: N 2 pi d^3 (2 H1 + H2) / 3, of order 1 / N^2.
  {
    const long double Z = 2.0L, tf = static_cast<long double>(0.6);
    const long double sec = 1.0L / std::cos(tf), tn = std::tan(tf);
    const long double h1 = 3.0L * Z * Z * sec * sec * sec * tn;
    const long double h2 = 3.0L * Z * Z * (3.0L * sec * sec * sec * tn * tn + sec * sec * sec * sec * sec);
    const long double exact = kPiL * Z * Z * tn * tn;
    long double previous = -1.0L;
    for (std::size_t n : {std::size_t(8), std::size_t(16), std::size_t(32)}) {
      std::vector<double> faces;
      for (std::size_t k = 0; k <= n; ++k) faces.push_back(0.6 * static_cast<double>(k) / static_cast<double>(n));
      faces.push_back(0.7);
      std::vector<double> rfaces;
      for (int k = 0; k <= 8; ++k) rfaces.push_back(1.0 + 0.25 * k);
      const CapGrid g = Grid(rfaces, faces);
      const std::vector<double> mass = UniformTotals(g, 1.0L);
      const std::vector<double> rho(Nr(g) * Nt(g), 1.0), zero(Nr(g) * Nt(g), 0.0);
      CapCut cut = EmptyCut(Nt(g));
      for (std::size_t j = 0; j < Nt(g); ++j) {
        const double tc = 0.5 * (faces[j] + faces[j + 1]);
        cut.front[j] = Moving(2.0 / std::cos(tc), std::cos(tc), -std::sin(tc), 1.0, 1.0, 0.0, 0.0);
        cut.contact[j] = Moving(1.2, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0);
      }
      const std::string name = "rates.tilted_plane_area.columns_" + std::to_string(n);
      const Result<CapSheathRates> r = Rates(g, cut, mass, n, rho, zero);
      if (!Accepted(c, name, r)) continue;
      const long double d = tf / (2.0L * n);
      const long double bound = n * 2.0L * kPiL * d * d * d * (2.0L * h1 + h2) / 3.0L;
      const long double error = std::fabs(r.value().front_kg_s - exact);
      c.Report(name + ".within_quadrature_bound", error <= bound,
               "|front - rho V pi Z^2 tan^2| = " + NumL(error) + " (relative " + NumL(error / exact) + ")",
               "at most " + NumL(bound));
      if (previous >= 0.0L)
        c.Report(name + ".error_decreases", error < previous, NumL(error), "below " + NumL(previous));
      previous = error;
    }
  }
}

void RatesSignCases(Checks& c) {
  // Still gas of unit density, spherical surfaces at 2.1 and 3.3 m.  Each case
  // sets one motion and checks only the sign of the transfer it causes.
  const CapGrid g = RatesGrid();
  const std::vector<double> mass = UniformTotals(g, 1.0L);
  const std::vector<double> rho(Nr(g) * Nt(g), 1.0);
  const auto run = [&](const std::string& name, double v_front, double w_contact, double u_up, double u_out,
                       double v_theta_cells, int which, int sign) {
    CapCut cut = EmptyCut(Nt(g));
    for (std::size_t j = 0; j < Nt(g); ++j) {
      cut.front[j] = Moving(3.3, 1.0, 0.0, v_front, 1.0, u_up, 0.0);
      cut.contact[j] = Moving(2.1, 1.0, 0.0, w_contact, 1.0, u_out, 0.0);
    }
    const std::vector<double> vt(Nr(g) * Nt(g), v_theta_cells);
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, vt);
    if (!Accepted(c, name, r)) return;
    const double x = which == 0 ? r.value().front_kg_s : which == 1 ? r.value().contact_kg_s : r.value().cone_kg_s;
    c.Report(name, sign > 0 ? x > 0.0 : x < 0.0, Num(x), sign > 0 ? "positive" : "negative");
  };
  run("rates.sign.front_advancing_into_still_gas_adds", 1.0, 0.0, 0.0, 0.0, 0.0, 0, +1);
  run("rates.sign.front_receding_removes", -1.0, 0.0, 0.0, 0.0, 0.0, 0, -1);
  run("rates.sign.front_at_rest_gas_flowing_out_removes", 0.0, 0.0, 1.0, 0.0, 0.0, 0, -1);
  run("rates.sign.contact_advancing_into_sheath_removes", 0.0, 1.0, 0.0, 0.0, 0.0, 1, -1);
  run("rates.sign.contact_at_rest_gas_crossing_outward_adds", 0.0, 0.0, 0.0, 1.0, 0.0, 1, +1);
  run("rates.sign.cone_positive_polar_flow_leaves", 0.0, 0.0, 0.0, 0.0, 1.0, 2, +1);
  run("rates.sign.cone_negative_polar_flow_enters", 0.0, 0.0, 0.0, 0.0, -1.0, 2, -1);
}

void RatesExistsCases(Checks& c) {
  // From fixture A at its first time (exists), one change at a time.
  const CapGrid g = RatesGrid();
  const std::vector<double> mass = UniformTotals(g, kRho0);
  const std::vector<double> rho = Field(g, [](std::size_t, std::size_t) { return kRho0; });
  const std::vector<double> v_theta = UniformFlowVTheta(g);
  const auto exists_after = [&](const std::string& name, auto change, bool expected) {
    CapCut cut = UniformFlowCut(g, 2.125, 3.25, 0.5, 1.25);
    change(cut);
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, v_theta);
    if (!Accepted(c, name, r)) return;
    c.Report(name, r.value().exists == expected, RatesText(r.value()), expected ? "exists" : "does not exist");
  };
  // Reading (g): refused or not existing.
  const auto refused_or_absent = [&](const std::string& name, auto change) {
    CapCut cut = UniformFlowCut(g, 2.125, 3.25, 0.5, 1.25);
    change(cut);
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, v_theta);
    const bool ok = !r.ok() ? r.error().code == Code::invalid_input : !r.value().exists;
    c.Report(name, ok, r.ok() ? RatesText(r.value()) : Outcome(r), "refused invalid_input or does not exist");
  };
  exists_after("rates.exists.base", [](CapCut&) {}, true);
  {
    CapCut cut = UniformFlowCut(g, 2.125, 3.25, 0.5, 1.25);
    cut.front[2].valid = false;
    const Result<CapSheathRates> r = Rates(g, cut, mass, kSector, rho, v_theta);
    if (Accepted(c, "rates.exists.front_missing_in_sector", r)) {
      const CapSheathRates& x = r.value();
      c.Report("rates.exists.front_missing_in_sector", !x.exists, RatesText(x), "does not exist");
      c.Report("rates.exists.front_missing_in_sector.numbers_nan",
               std::isnan(x.mass_kg) && std::isnan(x.front_kg_s) && std::isnan(x.contact_kg_s) && std::isnan(x.cone_kg_s),
               RatesText(x), "mass and rates nan");
    }
  }
  exists_after("rates.exists.contact_missing_in_sector", [](CapCut& cut) { cut.contact[0].valid = false; }, false);
  exists_after("rates.exists.front_missing_beyond_face", [](CapCut& cut) { cut.front[kSector].valid = false; }, false);
  exists_after("rates.exists.contact_missing_beyond_face", [](CapCut& cut) { cut.contact[kSector].valid = false; }, false);
  exists_after("rates.exists.front_limits_missing", [](CapCut& cut) { cut.front[1].limits = false; }, false);
  exists_after("rates.exists.contact_limits_missing", [](CapCut& cut) { cut.contact[3].limits = false; }, false);
  exists_after("rates.exists.normal_theta_missing", [](CapCut& cut) { cut.front[0].normal_theta = kNaN; }, false);
  exists_after("rates.exists.normal_r_missing", [](CapCut& cut) { cut.contact[2].normal_r = kNaN; }, false);
  exists_after("rates.exists.front_normal_speed_missing", [](CapCut& cut) { cut.front[3].normal_speed_m_s = kNaN; }, false);
  exists_after("rates.exists.contact_normal_speed_missing", [](CapCut& cut) { cut.contact[2].normal_speed_m_s = kNaN; },
               false);
  exists_after("rates.exists.upstream_density_missing", [](CapCut& cut) { cut.front[1].side_rho_kg_m3 = kNaN; }, false);
  exists_after("rates.exists.outer_v_r_missing", [](CapCut& cut) { cut.contact[0].side_v_r_m_s = kNaN; }, false);
  exists_after("rates.exists.upstream_v_theta_missing", [](CapCut& cut) { cut.front[2].side_v_theta_m_s = kNaN; }, false);
  refused_or_absent("rates.exists.normal_r_zero", [](CapCut& cut) { cut.front[2].normal_r = 0.0; });
  refused_or_absent("rates.exists.normal_r_negative", [](CapCut& cut) { cut.contact[1].normal_r = -0.5; });
  // A column after the one beyond the face does not matter.
  exists_after("rates.exists.column_after_beyond_ignored", [](CapCut& cut) {
    cut.front[kSector + 1] = CapSurface();
    cut.contact[kSector + 1] = CapSurface();
  }, true);
  // The header: the column beyond the conical face "has both surfaces valid
  // (only its two radii are used)".  Without limits, normal, speed and limit
  // state there the rates exist and are the same four numbers; without one
  // of its two surfaces they do not exist.
  const auto unchanged_after = [&](const std::string& name, auto change) {
    const CapCut base = UniformFlowCut(g, 2.125, 3.25, 0.5, 1.25);
    CapCut cut = base;
    change(cut);
    const Result<CapSheathRates> r0 = Rates(g, base, mass, kSector, rho, v_theta);
    const Result<CapSheathRates> r1 = Rates(g, cut, mass, kSector, rho, v_theta);
    if (!Accepted(c, name + ".base", r0) || !Accepted(c, name, r1)) return;
    const CapSheathRates &a = r0.value(), &b = r1.value();
    c.Report(name, a.exists && b.exists && a.mass_kg == b.mass_kg && a.front_kg_s == b.front_kg_s &&
                       a.contact_kg_s == b.contact_kg_s && a.cone_kg_s == b.cone_kg_s,
             RatesText(b), "exists, with the four numbers of the unchanged cut: " + RatesText(a));
  };
  unchanged_after("rates.exists.beyond_column_limits_not_needed", [](CapCut& cut) {
    cut.front[kSector].limits = false;
    cut.contact[kSector].limits = false;
  });
  unchanged_after("rates.exists.beyond_column_normal_speed_and_state_not_needed", [](CapCut& cut) {
    for (CapSurface* s : {&cut.front[kSector], &cut.contact[kSector]}) {
      s->normal_r = kNaN;
      s->normal_theta = kNaN;
      s->normal_speed_m_s = kNaN;
      s->side_rho_kg_m3 = kNaN;
      s->side_v_r_m_s = kNaN;
      s->side_v_theta_m_s = kNaN;
    }
  });
  exists_after("rates.exists.beyond_column_front_invalid", [](CapCut& cut) { cut.front[kSector].valid = false; }, false);
  exists_after("rates.exists.beyond_column_contact_invalid", [](CapCut& cut) { cut.contact[kSector].valid = false; }, false);
}

void RatesRefusalCases(Checks& c) {
  const CapGrid g = RatesGrid();
  const std::size_t n = Nr(g) * Nt(g);
  const std::vector<double> mass = UniformTotals(g, kRho0);
  const std::vector<double> rho(n, kRho0), v_theta(n, 0.0);
  const CapCut base = UniformFlowCut(g, 2.125, 3.25, 0.5, 1.25);
  AcceptedCheck(c, "rates.refuse.control_accepted", Rates(g, base, mass, kSector, rho, v_theta));
  Refused(c, "rates.refuse.grid_not_a_mesh",
          Rates(Grid({1.0, 1.3, 1.7, 2.0, 2.2, 2.5, 2.9, 3.1, 3.4, 3.8, 4.1, 5.0, 4.5}, g.theta_face_rad), base, mass, kSector,
                rho, v_theta));
  {
    CapCut cut = base;
    cut.front.pop_back();
    Refused(c, "rates.refuse.front_list_short", Rates(g, cut, mass, kSector, rho, v_theta));
  }
  {
    CapCut cut = base;
    cut.contact.push_back(Valid(2.0));
    Refused(c, "rates.refuse.contact_list_long", Rates(g, cut, mass, kSector, rho, v_theta));
  }
  Refused(c, "rates.refuse.empty_sector", Rates(g, base, mass, 0, rho, v_theta));
  Refused(c, "rates.refuse.sector_leaves_no_column_beyond", Rates(g, base, mass, Nt(g), rho, v_theta));
  Refused(c, "rates.refuse.sector_past_mesh", Rates(g, base, mass, Nt(g) + 1, rho, v_theta));
  Refused(c, "rates.refuse.rho_short", Rates(g, base, mass, kSector, std::vector<double>(n - 1, kRho0), v_theta));
  Refused(c, "rates.refuse.v_theta_long", Rates(g, base, mass, kSector, rho, std::vector<double>(n + 1, 0.0)));
  Refused(c, "rates.refuse.mass_array_short", Rates(g, base, std::vector<double>(n - 1, 1.0), kSector, rho, v_theta));
  {
    CapCut cut = base;
    cut.front[5].radius_m = kNaN;
    Refused(c, "rates.refuse.valid_front_radius_nan", Rates(g, cut, mass, kSector, rho, v_theta));
  }
  {
    CapCut cut = base;
    cut.contact[1].location_error_m = kNaN;
    Refused(c, "rates.refuse.contact_with_limits_location_error_nan", Rates(g, cut, mass, kSector, rho, v_theta));
  }
  // Reading (g): no mass array.
  {
    const Result<CapSheathRates> r = SheathMassRates(g, base, kSector, rho, v_theta);  // base carries no arrays
    const bool ok = !r.ok() ? r.error().code == Code::invalid_input : !std::isfinite(r.value().mass_kg);
    c.Report("rates.refuse.no_mass_array_refused_or_no_mass", ok, r.ok() ? RatesText(r.value()) : Outcome(r),
             "refused invalid_input or mass nan");
  }
}

void BalanceCases(Checks& c) {
  const auto rates = [](double m, double front, double contact, double cone) {
    CapSheathRates r;
    r.exists = true;
    r.mass_kg = m;
    r.front_kg_s = front;
    r.contact_kg_s = contact;
    r.cone_kg_s = cone;
    return r;
  };
  // Numbers chosen here, dyadic results.  Earlier (t = 1 s): mass 10 kg,
  // front 2, contact -1, cone 0.5 kg/s; later (t = 1.5 s): 12 kg, 4, -3, 1.5.
  // Trapezoid over 0.5 s: front (2 + 4) / 2 * 0.5 = 1.5, contact -1, cone 0.5;
  // change 2; residual 2 - 1.5 + 1 + 0.5 = 2; scale 10 + 12 + 1.5 + 1 + 0.5 =
  // 25; relative 2 / 25 = 0.08 (one correctly rounded division).
  {
    const Result<CapMassBalance> r = SheathMassBalance(rates(10, 2, -1, 0.5), 1.0, rates(12, 4, -3, 1.5), 1.5);
    if (Accepted(c, "balance.chosen", r)) {
      const CapMassBalance& b = r.value();
      c.Equal("balance.chosen.change", b.change_kg, 2.0);
      c.Equal("balance.chosen.front_trapezoid", b.front_kg, 1.5);
      c.Equal("balance.chosen.contact_trapezoid", b.contact_kg, -1.0);
      c.Equal("balance.chosen.cone_trapezoid", b.cone_kg, 0.5);
      c.Equal("balance.chosen.residual_change_less_front_contact_plus_cone", b.residual_kg, 2.0);
      c.Equal("balance.chosen.scale_sum_of_absolute_values", b.scale_kg, 25.0);
      c.Equal("balance.chosen.relative", b.relative, 0.08);
    }
  }
  // A closed balance: constant rates 3, 1, 2 kg/s over 2 s move the mass from
  // 5 to 5 + (3 + 1 - 2) * 2 = 9 kg.  Residual 0; scale 5 + 9 + 6 + 2 + 4 = 26.
  {
    const Result<CapMassBalance> r = SheathMassBalance(rates(5, 3, 1, 2), 0.0, rates(9, 3, 1, 2), 2.0);
    if (Accepted(c, "balance.closed", r)) {
      c.Equal("balance.closed.residual", r.value().residual_kg, 0.0);
      c.Equal("balance.closed.scale", r.value().scale_kg, 26.0);
      c.Equal("balance.closed.relative", r.value().relative, 0.0);
    }
  }
  // A transfer linear in time is integrated exactly: f(t) = 2 + 4 t kg/s from
  // 0.5 to 2 s has the integral 2 * 1.5 + 2 (2^2 - 0.5^2) = 10.5 kg.
  {
    const Result<CapMassBalance> r = SheathMassBalance(rates(0, 4, 0, 0), 0.5, rates(10.5, 10, 0, 0), 2.0);
    if (Accepted(c, "balance.linear_rate", r)) {
      c.Equal("balance.linear_rate.front_integral", r.value().front_kg, 10.5);
      c.Equal("balance.linear_rate.residual", r.value().residual_kg, 0.0);
    }
  }
  // Inventories enter the scale with their absolute values: mass -4 -> 6 kg,
  // no transfer: change 10, residual 10, scale 4 + 6 = 10, relative 1.
  {
    const Result<CapMassBalance> r = SheathMassBalance(rates(-4, 0, 0, 0), 0.0, rates(6, 0, 0, 0), 1.0);
    if (Accepted(c, "balance.negative_inventory", r)) {
      c.Equal("balance.negative_inventory.scale", r.value().scale_kg, 10.0);
      c.Equal("balance.negative_inventory.relative", r.value().relative, 1.0);
    }
  }
  // Scale 0: relative 0.
  {
    const Result<CapMassBalance> r = SheathMassBalance(rates(0, 0, 0, 0), 0.0, rates(0, 0, 0, 0), 1.0);
    if (Accepted(c, "balance.zero_scale", r)) {
      c.Equal("balance.zero_scale.scale", r.value().scale_kg, 0.0);
      c.Equal("balance.zero_scale.relative", r.value().relative, 0.0);
    }
  }
  // Refusals: rates that do not exist, times that do not ascend or are not
  // finite.
  CapSheathRates absent = rates(1, 1, 1, 1);
  absent.exists = false;
  const CapSheathRates present = rates(1, 1, 1, 1);
  Refused(c, "balance.refuse.earlier_rates_absent", SheathMassBalance(absent, 0.0, present, 1.0));
  Refused(c, "balance.refuse.later_rates_absent", SheathMassBalance(present, 0.0, absent, 1.0));
  Refused(c, "balance.refuse.equal_times", SheathMassBalance(present, 1.0, present, 1.0));
  Refused(c, "balance.refuse.reversed_times", SheathMassBalance(present, 2.0, present, 1.0));
  Refused(c, "balance.refuse.earlier_time_nan", SheathMassBalance(present, kNaN, present, 1.0));
  Refused(c, "balance.refuse.later_time_inf", SheathMassBalance(present, 0.0, present, kInf));
  Refused(c, "balance.refuse.earlier_time_minus_inf", SheathMassBalance(present, -kInf, present, 1.0));
}

void StatusNameCases(Checks& c) {
  // The names are not stated by the header; they must exist and differ.
  const CapSampleStatus all[] = {CapSampleStatus::scored,    CapSampleStatus::no_contact,       CapSampleStatus::no_front,
                                 CapSampleStatus::no_limits, CapSampleStatus::front_incomplete, CapSampleStatus::not_separated};
  std::vector<std::string> names;
  bool ok = true;
  for (CapSampleStatus s : all) {
    const char* n = CapSampleStatusName(s);
    if (n == nullptr || std::string(n).empty()) {
      ok = false;
      continue;
    }
    for (const std::string& seen : names) ok = ok && seen != n;
    names.push_back(n);
  }
  std::string text;
  for (const std::string& n : names) text += (text.empty() ? "" : ", ") + n;
  c.Report("sample.status_names_distinct", ok && names.size() == 6, text, "six distinct non-empty names");
}

// A structure that was never filled says "does not exist" in every number:
// a default sample used as "no sample" must not compare as agreement.
void DefaultCases(Checks& c) {
  const auto all_nan = [](const std::array<double, kCapInventories>& whole,
                          const std::array<std::array<double, kCapInventories>, 3>& layer) {
    bool nan = true;
    for (double v : whole) nan = nan && std::isnan(v);
    for (const auto& row : layer)
      for (double v : row) nan = nan && std::isnan(v);
    return nan;
  };
  const CapSample sample;
  c.Report("defaults.sample_inventories_and_layers_nan", all_nan(sample.inventory, sample.layer), InventoriesText(sample), "all nan");
  const CapSector sector;
  c.Report("defaults.sector_inventories_and_layers_nan", all_nan(sector.inventory, sector.layer),
           Num(sector.inventory[0]) + ", layer " + Num(sector.layer[0][0]), "all nan");
  const CapDifference difference;
  c.Report("defaults.difference_inventories_and_layers_nan", all_nan(difference.inventory, difference.layer),
           Num(difference.inventory[0]) + ", layer " + Num(difference.layer[0][0]), "all nan");
}

}  // namespace

int main() {
  Checks checks;
  // A failure of this program itself (an exception of the standard library)
  // is status ERROR with exit status kExitTestError; the checks after the last
  // line printed were not run, and no SUMMARY line is printed.
  try {
    GeometryCases(checks);
    FractionCases(checks);
    StencilCases(checks);
    ColumnInventoryCases(checks);
    SampleInterpolationCases(checks);
    SampleStatusCases(checks);
    SampleSeparationCases(checks);
    SampleExistenceCases(checks);
    SampleInventoryCases(checks);
    SampleRefusalCases(checks);
    StatusNameCases(checks);
    DefaultCases(checks);
    SectorCases(checks);
    CompareCases(checks);
    RatesExpandingShellCase(checks);
    RatesWindCases(checks);
    RatesComovingCases(checks);
    RatesConeCases(checks);
    RatesTiltedCases(checks);
    RatesSignCases(checks);
    RatesExistsCases(checks);
    RatesRefusalCases(checks);
    BalanceCases(checks);
  } catch (const std::exception& e) {
    std::printf("ERROR test_cap_metrics: exception after PASS=%d FAIL=%d, the remaining checks were not run: %s\n",
                checks.pass, checks.fail, e.what());
    return kExitTestError;
  }
  std::printf("SUMMARY test_cap_metrics: PASS=%d FAIL=%d SKIP=0\n", checks.pass, checks.fail);
  return checks.fail == 0 ? 0 : 1;
}
