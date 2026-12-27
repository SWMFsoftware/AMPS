// amps_mhd/problems/solar_deck.hpp -- the deck of the versioned solar profile
// `solar-cap-1` (proposal Appendix B1): its key schema and its resolution into
// a mesh, a problem of the solar pack and the options of MeridianSolver.
// Part 2, stage B; STATUS: in progress, nothing verified.
//
// The run program (amhd-run) and the tests use this one piece of code, so the
// run that a deck describes is the run that the tests check.
//
// The card.  Appendix B1 lists 40 keys and says "Implement the listed keys
// exactly".  An unknown key, a duplicate, a unit mismatch and a value outside
// its range are refused by the strict parser of amps_mhd/config.hpp; that
// includes every earlier spelling of a density-only gain, which the proposal
// asks to refuse.  A key of the first list below that is missing is refused
// as well.  A key that problem version 1 fixes (second list) may be left
// out: the resolved deck then lists it with its fixed value.
//
// Keys a deck states (DECISIONS.md item 31, reading s; no default exists):
//   drive                none | uniform | localized
//   balance              steady-wind-1 | none: equilibrium subtraction on / off
//   transport            full | columns (matched radial columns, section 2)
//   solver               a registered face solver
//   induction            uct-<solver>: the solver has one edge-voltage rule,
//                        which takes its weights from the face solver, so the
//                        two keys are paired and a mismatch is refused
//   reconstruction       mc | constant: order 2 or 1
//   nr, ntheta           cells along r and theta
//   r_max_m              outer radius [m]: 50 solar radii, or that range
//                        extended by whole cells of the same ratio (below)
//   cfl                  (0, 1]
//   max_halvings         0 .. 30
//   stop_s               stop time [s], > 0
//   output_stride_s      output stride [s], > 0
//   checkpoint_stride_s  checkpoint stride [s], > 0
//
// Keys fixed by problem version 1 ("Problem version 1 fixes the formulas,
// constants and profiles in sections 7-9").  Each is listed in the resolved
// deck with the value below, and a deck that states another value is refused:
//   schema=amhd-run-1  problem=solar-cap-1  geometry=spherical-axisymmetric
//   frame=controlled-inertial  r_spacing=log  integrator=ssprk2
//   r_min_m=1739250000 (2.5 solar radii)  theta_min_rad=0
//   theta_max_rad=1.5707963267948966 (the equator)
//   gamma=1.6666666666666667  gravity=point-mass  gm_m3_s2=1.3271244e20
//   heating=steady-wind-1  rho0_kg_m3=1e-14  u0_m_s=600000  alfven0_m_s=200000
//   inner=driven-superfast  outer=outgoing-superfast  lower_angle=axis
//   upper_angle=equator-reflect  start_s=0
//   pulse_duration_s=3600  pulse_delta_u_m_s=1400000  pulse_gain=2
//   core_angle_rad=0.4363323129985824  edge_angle_rad=0.7853981633974483
// Other values of these constants stay available to code through
// WindParameters and DriverParameters (amps_mhd/problems/solar.hpp).
//
// Two keys beside the 40 of the card: the shock-front switch (DECISIONS.md
// item 35, departure 3; MeridianOptions::shock_switch).  Both may be left
// out, and a deck without them is the card as printed and runs without the
// switch:
//   shock_switch            none | pressure-jump-1; default none.  The
//                           resolved deck always lists it.
//   shock_switch_threshold  threshold of the sensor (dimensionless, finite,
//                           > 0).  With pressure-jump-1 the deck must STATE
//                           it: the key has no usable default.  With none a
//                           deck that states it at all is refused.  The
//                           configuration layer has no optional key without
//                           a default, so the schema carries the value
//                           kCapShockThresholdNotStated (0), which is not a
//                           threshold: the resolved deck of a run without the
//                           switch lists shock_switch_threshold=0 (item 31,
//                           reading aa).
// Refused as well: pressure-jump-1 with solver=hll, because the switch
// replaces the face solver by `hll` at marked cells.
//
// What the deck cannot choose (derived here, recorded by the run program):
//   * boundary kinds: inflow at the base, outflow at the outer radius, axis,
//     mirror equator (MeridianBoundary::inflow, ::outflow, ::axis, ::reflect);
//   * five Gauss points per direction for the initial integrals and the polar
//     geometric source at the centroid of the conical faces (DECISIONS.md
//     item 31, readings i and k);
//   * one passive tag when the drive is on, none for drive=none (section 9.4:
//     "For zero drive explicitly disable the tracer");
//   * mu0 is kMu0.
//
// The outer radius.  With N cells between 2.5 and 50 solar radii the cell
// ratio is 20^(1/N).  A deck with nr = N + k cells and
//   r_max_m = r_min_m 20^((N + k)/N)
// describes the same mesh with k whole cells of the same ratio appended.  N
// is recovered as nr ln(20) / ln(r_max_m / r_min_m) and must be a whole
// number to kCapCellCountTolerance (relative); k = 0 is the card.  Any other
// radius is refused.  The first N + 1 radial faces are those of the
// unextended mesh bit for bit, and the appended ones are
// r_min 20^((N + k)/N) (B1: "Preserve the original interior radial faces on
// extension by appending full cells with the same ratio").  The outer face of
// an extended mesh is therefore the computed radius, which agrees with the
// deck's r_max_m to the tolerance and not necessarily to the last bit; the
// mesh's own faces are the authority.
//
// Units SI; angles in radians; times in seconds since the start of the run.
// Failure behaviour: every refusal is a Status / Result with
// Code::invalid_input (Code::unsupported for a face solver that is not
// registered); nothing is clamped or repaired.  No state is held.
#pragma once

#include <string>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Solar {

// Deck token of the profile.
inline constexpr char kCapProblem[] = "solar-cap-1";

// The radial range of problem version 1 [m]: 2.5 and 50 solar radii, with the
// digits of the card.
inline constexpr double kCapInnerRadius_m = 1739250000.0;
inline constexpr double kCapOuterRadius_m = 34785000000.0;
// The equator [rad], with the digits of the card.
inline constexpr double kCapEquator_rad = 1.5707963267948966;
// Relative tolerance on the whole number N of cells to 50 solar radii that
// is recovered from nr and r_max_m (header).
inline constexpr double kCapCellCountTolerance = 1e-9;
// Schema value of the key shock_switch_threshold that means "the deck does
// not state the key" (header).  It is not a threshold.
inline constexpr double kCapShockThresholdNotStated = 0.0;
// Colatitude [rad] that bounds the fixed sector of proposal section 16 ("the
// fixed 35 degree sector"): 35 degrees.  See CapSectorCells.
inline constexpr double kCapSectorAngle_rad = 0.6108652381980153;

// The key schema of the card.  Code::invalid_input if the schema cannot be
// built (a programming error; reported, not asserted).
Result<ConfigSchema> CapDeckSchema();

// A resolved deck.
struct CapDeck {
  // ---- mesh ---------------------------------------------------------------------
  int nr = 0, ntheta = 0;  // cells along r and theta
  // Cells between 2.5 and 50 solar radii (N of the header); nr - base_nr
  // whole cells are appended beyond 50 solar radii.
  int base_nr = 0;
  std::vector<double> r_face_m;        // nr + 1 radial faces [m], ascending
  std::vector<double> theta_face_rad;  // ntheta + 1 angular faces [rad], ascending
  // ---- problem and method ---------------------------------------------------------
  WindSetup setup;          // wind, no pressure pulse, the driver of the deck
  MeridianOptions options;  // complete options of MeridianSolver for this run
  // ---- schedule [s] ---------------------------------------------------------------
  double start_s = 0.0, stop_s = 0.0, output_stride_s = 0.0, checkpoint_stride_s = 0.0;
};

// Resolves a deck parsed with CapDeckSchema().
Result<CapDeck> ResolveCapDeck(const ParsedConfig& deck);

// The mesh of a resolved deck (MeridianMesh::FromFaces of its faces).
Result<MeridianMesh> MakeCapMesh(const CapDeck& deck);

// The problem of a resolved deck (MakeWind of its setup).
Result<ProblemPtr> MakeCapProblem(const CapDeck& deck);

// Number of leading angular cells that make the fixed 35 degree sector of
// section 16 on the mesh of a resolved deck: the whole cells, counted from
// the polar axis, whose angular midpoint lies below kCapSectorAngle_rad
// (DECISIONS.md item 31, reading b).  The upper boundary of the sector is
// then a cell face: 35.16 degrees with 64, 128 or 256 angular cells and 34.97
// degrees with 193.  A run that wants the sector ledger sets
// MeridianOptions::sector_cells to this number; ResolveCapDeck leaves that
// option at 0, because the card does not name it.  At least 1 and at most
// ntheta for every deck that ResolveCapDeck accepts.
int CapSectorCells(const CapDeck& deck);

// Outer radius [m] of the mesh with `base_nr` cells to 50 solar radii and
// `appended` whole cells of the same ratio beyond: the value a deck states as
// r_max_m together with nr = base_nr + appended.  Code::invalid_input unless
// base_nr >= 2 and appended >= 0.
Result<double> CapOuterRadius(int base_nr, int appended);

}  // namespace AMPS::MHD::Solar
