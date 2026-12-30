// amps_mhd/meridian_series.hpp -- the series archive `amhd-series-1` written
// from a running meridian solver (proposal Appendix C2 and section 14;
// DECISIONS.md item 30, choice f, and item 31, reading w).  Part 2, stage B;
// STATUS: in progress, nothing verified.
//
// Glue between three things that do not know one another: the solver
// (meridian_solver.hpp), the tracker and region classifier of the analysis
// library, and the transactional writer of the archive package.  Generic: it
// names no problem pack; what a run is called is given by the caller.
//
// One MeridianSeriesRecorder writes one series.  Each call of Append turns
// the ACCEPTED state of a solver into one cut:
//
//   sources of truth   the solver's own arrays, bit for bit: mass [kg],
//                      pr, ptheta [kg m/s], lz [kg m^2/s], etot [J],
//                      flux_r, flux_theta, flux_phi [Wb] and tag_mass_N [kg].
//                      `etot` is the STORED energy: with gravity it contains
//                      the mass times the cell mean of the potential (the
//                      series root key `potential` says so, PotentialToken).
//   caches             rho [kg/m^3], p [Pa], v [m/s], B [T] from the solver's
//                      own recovery, components (r, theta, phi) with the
//                      azimuthal one taken at the mean lever arm of the cell
//                      (omega <R>, beta <R>); div_v [1/s], the surface sum of
//                      the normal velocity over the cell volume, where a face
//                      velocity is the mean of the two neighbouring cells and
//                      the cell's own value on a boundary face; div_B [T/m],
//                      the radial difference of the face fluxes plus their
//                      angular difference, each formed first, over the cell
//                      volume (the four terms cancel to rounding, so the
//                      order is part of the definition; CellFluxSum); heat
//                      [W/m^3], the prescribed heating of the cell over its
//                      volume (zero when heating is off).
//   region/valid/flags amps_mhd/analysis/region_map.hpp, from the tracker's
//                      detection on the caches of the cut.  With tracking
//                      switched off every cell is smooth ambient and valid,
//                      and only the axis and fallback flags are set.  In
//                      both cases flag bit 5 (kFlagShockSwitch) marks the
//                      cells with a face that the shock-front switch gave the
//                      two-wave flux in the evaluation of the accepted state
//                      of the cut (MeridianOptions::shock_switch).
//   epoch header       elapsed time, accepted steps and generation of the
//                      state; the last accepted time step and its Courant
//                      number MEASURED on the state of the cut (configured
//                      number times that step over the step bound of this
//                      state; zero when no step was taken); the minima of
//                      density and pressure of the cut; the solver's
//                      instantaneous relative flux imbalance; the cumulative
//                      counts of face fallbacks and rejected attempts.
//   ledger.tsv         revision `amhd-ledger-1`, below.
//
// Publish completes the tracks over all cuts (speeds and jump tests need
// neighbouring cuts), writes the two surface tables, seals the series and
// renames it into place.  Until then only the archive writer's partial
// directory exists, which no reader accepts.
//
// ---------------------------------------------------------------------------
// ledger.tsv, revision `amhd-ledger-1` (C2: "Rows per conserved integral,
// sector and interval")
// ---------------------------------------------------------------------------
// Long form, one value per row, TAB separated, with the header
//   revision ledger region quantity unit t_start_s t_finish_s term value
// The interval runs from the previous cut to this one; for cut 0 it has zero
// length, start equals finish and every transfer is zero.
//   ledger     `effective` (what the update applied) or `raw` (the fluxes and
//              sources of the live state, with the correction of the
//              equilibrium-preserving mode as its third term)
//   region     `domain` (all cells) or `sector` (the cells whose angular
//              index is below MeridianOptions::sector_cells; effective only,
//              and only when the solver keeps a sector)
//   quantity   mass [kg], pr, ptheta [kg.m/s], lz [kg.m2/s], etot [J],
//              flux_phi [Wb], tag_N [kg] (effective only: a tag has no raw
//              form), each the sum of the stored array of the same name
//              (tag_mass_N for a tag) over the region
//   term       start, finish        the solver's compensated sums
//              inflow_inner, inflow_outer, inflow_lower, inflow_upper
//                                   domain: signed inflow through r_min,
//                                   r_max, theta_min, theta_max
//              boundary             sector: signed inflow through all of its
//                                   boundaries, the internal conical face
//                                   included
//              source               what the solver books as sources: the
//                                   geometric sources and the gravitational
//                                   force together (it does not book them
//                                   apart), and the applied heating
//              equilibrium          the third term of the solver's identity
//              residual             finish - start - inflows - source -
//                                   equilibrium, formed here from the
//                                   differences of the solver's cumulative
//                                   values at the two cuts
//              cumulative_residual, cumulative_scale
//                                   the solver's own ledger line since the
//                                   start of ITS run (not of the series)
// Two further quantities, with ledger `effective` and region `domain`:
//   heating                  [J]  term `booked`: the prescribed heating
//                                 integrated over the interval, whether or
//                                 not it was applied
//   magnetic_flux_imbalance  [1]  terms `max_relative` and `max_drift`: the
//                                 solver's largest values after any step so
//                                 far (MeridianCounters)
//
// ---------------------------------------------------------------------------
// tracks/surfaces.tsv (`amhd-surfaces-1`) and tracks/limits.tsv
// (`amhd-limits-1`)
// ---------------------------------------------------------------------------
// Track 1 is the shock front, track 2 the material boundary; neither has a
// parent.  `surfaces` has one row per cut and column in which the surface was
// found, resolved or not (columns: see kSurfacesHeader in the source file).
// `limits` has one row per side and stencil of a sample whose side states
// exist: the quiet-cell fit (`quiet`) and the independent fit (`far`) of the
// tracker, the first and last cell of the stencil counted outward from the
// layer or band, the eight primitive components at the tracked radius and the
// relative difference of the two fits of that side as the extrapolation
// uncertainty.  A number that does not exist is written `NaN`; nothing is
// filled in for a missing side (C2: "Never fabricate a plateau for a missing
// side").  Every jump residual is reported by all three measures the tracker
// computes (the recorded one, the either-side one and the one in the frame of
// the surface); the table judges nothing.
//
// The last seven columns of `surfaces` are the second reading of the front
// (DECISIONS.md item 40; meridian_tracker.hpp, SECOND READING): normal2_r,
// normal2_theta, normal2_points, normal_speed2_m_s, obliquity2_rad,
// compression_jump and second_reading (`off` when the recorder's tracker has
// no second fit, else `ok` or the reason why a number is missing; `none` in
// a row of the material boundary).  They were appended on 24 December 2026;
// the revision token stays `amhd-surfaces-1` because every earlier column
// keeps its name, place and value and readers address columns by name
// (item 31, reading ae).  obliquity2_rad and compression_jump take the far
// upstream fit (item 41).  compression_jump is the compression of an ideal
// jump and not a measurement of the plasma behind the front.
//
// Failure behaviour: every refusal is an Error with a code; nothing is
// clamped or filled in.  Append refuses, with Code::generation_conflict and
// WITHOUT spoiling the series, a state whose generation does not exceed that
// of the last cut (a state that no accepted step produced: E4 "Write
// diagnostics from a rejected state").  Any other failure of Append or
// Publish abandons the series: the partial directory is removed and nothing
// is published.
//
// Several processes (a solver with a ProcessGroup; EXPERIMENTAL, DECISIONS.md
// item 79).  Create, Append and Publish are then collective: every process has
// a recorder and calls them in the same order with the same arguments.  The
// root process receives the arrays of the whole mesh, tracks the surfaces and
// writes the files; the others write nothing and need no access to the
// directory.  Every call returns the same outcome on every process, and
// Publish the same identity.  The archive is the one that the solver in one
// piece writes, but for the scope that the caller states and the last digits
// of the ledger's transfers.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/analysis/meridian_tracker.hpp"
#include "amps_mhd/analysis/region_map.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// Table revisions (first column of every row).
inline constexpr char kLedgerRevision[] = "amhd-ledger-1";
inline constexpr char kSurfacesRevision[] = "amhd-surfaces-1";
inline constexpr char kLimitsRevision[] = "amhd-limits-1";

// Stored-energy convention of the series root key `potential`.
//   kPotentialNone      no gravity: etot is the fluid and magnetic energy.
//   kPotentialCellMean  point-mass gravity: etot additionally holds the mass
//                       of the cell times the exact volume mean of -GM/r over
//                       the cell; the token is followed by ":" and GM in
//                       m^3 s^-2 (17 significant digits).
inline constexpr char kPotentialNone[] = "none";
inline constexpr char kPotentialCellMean[] = "point-mass-cell-mean-1";
// The token for a solver with these options.
std::string PotentialToken(const MeridianOptions& options);

// What the caller knows about the run and the solver does not.
struct SeriesRunInfo {
  // Identifier tokens ([A-Za-z0-9_.+/:@,-], at most 128 bytes).
  std::string run_id;
  std::string code_revision;     // e.g. kSourceRevision of the build
  std::string code_tree_digest;  // 64 lowercase hex, e.g. kSourceTreeDigest
  std::string compiler;          // free text, e.g. kCompilerIdentity
  std::string frame;             // name of the frame of the vectors
  std::string origin;            // physical origin of the clock
  std::string clock;             // name of the clock
  std::string eos;               // equation of state
  std::string composition;       // composition of the gas
  std::vector<std::string> tag_names;     // one per passive tag of the solver
  std::vector<std::string> capabilities;  // bit i of the mask is entry i
  std::uint64_t capability_mask = 0;      // of every cut
  std::string scope;                      // scope token of every cut
  // The resolved configuration stored as config.txt: strict `key=value` text
  // in ascending key order with a `schema` key (archive metadata rules).
  std::string config_text;
  // Tracking.  When false no surface is looked for (header).
  bool track = true;
  Analysis::TrackerOptions tracker;
  Analysis::RegionOptions regions;
};

class MeridianSeriesRecorder {
 public:
  // Starts the series for `target_directory`, which must not exist; its
  // parent must.  The mesh must be spherical and `info.tag_names` must have
  // one name per tag of the solver.  Nothing is appended yet.
  static Result<MeridianSeriesRecorder> Create(const std::string& target_directory, const MeridianSolver& solver,
                                               const SeriesRunInfo& info);
  MeridianSeriesRecorder(MeridianSeriesRecorder&&) noexcept;
  MeridianSeriesRecorder& operator=(MeridianSeriesRecorder&&) noexcept;
  ~MeridianSeriesRecorder();  // an unpublished series is abandoned

  // Appends the accepted state of `solver` as the next cut.  The solver must
  // be the one the recorder was created with, or one restored from it: same
  // mesh, same number of tags.  See the header for the refusal of a state
  // that no accepted step produced.
  Status Append(const MeridianSolver& solver);

  // Completes the tracks, writes the surface tables, seals and publishes.
  // Returns the identity of the series (to be recorded out of band).  Needs
  // at least one cut.
  Result<std::string> Publish();
  // Removes the partial directory; nothing is published.
  void Abandon();

  std::uint64_t cuts() const;
  bool published() const;
  // The tracked cuts so far (speeds are filled by Publish); empty when
  // tracking is off.  This and the next are kept by the root process alone.
  const std::vector<Analysis::TrackedCut>& tracked() const;
  // Number of cells of each region code, summed over the cuts so far.
  const std::array<std::uint64_t, Analysis::kRegionCodes>& cells_by_region() const;

  struct Impl;  // defined in src/meridian_series.cpp

 private:
  explicit MeridianSeriesRecorder(std::unique_ptr<Impl> impl);
  std::unique_ptr<Impl> impl_;
};

}  // namespace AMPS::MHD
