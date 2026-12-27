// amps_mhd/analysis/region_map.hpp -- region code, validity and flags of
// every cell of one cut, from what the tracker found in it (proposal Appendix
// C2, records `region`, `valid` and `flags`; DECISIONS.md item 31, reading w).
// Part 2, stage B; STATUS: in progress, nothing verified.  Read-only analysis:
// it needs a mesh, a TrackedCut of amps_mhd/analysis/meridian_tracker.hpp and
// plain arrays, and knows nothing of any problem pack.
//
// Region codes (C2): 0 unknown, 1 smooth ambient, 2 compressed sheath,
// 3 tagged ejecta, 4 transition, 5 unresolved.  A cell (i, j) of column j is
// classed by the FIRST rule that applies:
//   1. transition (4): the cell lies in a compression layer of its column
//      widened by the tracker's margin on both sides, or in the band of the
//      material boundary (between its 0.9 and 0.1 crossings), or its tag
//      fraction lies strictly between RegionOptions::tag_ambient and
//      RegionOptions::tag_ejecta;
//   2. tagged ejecta (3): its tag fraction is at least tag_ejecta;
//   3. in a column whose shock front is resolved: compressed sheath (2)
//      inside the front (smaller radius than its layer), smooth ambient (1)
//      outside it;
//   4. in a column without any compression candidate: smooth ambient (1);
//   5. in a column with candidates but without a resolved front: smooth
//      ambient (1) outside the outermost widened layer, unresolved (5) inside.
// Code 0 is never produced.  Validity is 1 for the codes 1, 2 and 3 and 0
// otherwise: a valid cell holds a smooth state of a named region.
//
// The front of a column is the tracker's: the outermost layer whose upstream
// side lies outward.  "Resolved" means resolved in space: the tracker's
// status `resolved`, or `speed_unresolved`, which MeridianTracker::Complete
// gives a point that is resolved in its cut and only lacks a neighbouring cut
// for its speed.  The map of a cut is therefore the same before and after
// Complete.
//
// Flags (u32; C2: "Flags record cut cells, fallbacks, axis limits and missing
// one-sided support"):
//   kFlagCutByFront      the tracked radius of a resolved front lies in the cell
//   kFlagCutByContact    the tracked radius of a resolved material boundary
//                        lies in the cell
//   kFlagAxisLimit       the cell touches the polar axis (its first angular
//                        face is at 0 or its last one at pi): analytic polar
//                        limits apply there
//   kFlagMissingSupport  a transition cell of a column that has a
//                        compression layer but no resolved front, or a
//                        material boundary that was found but is not
//                        resolved, WHATEVER the reason (a side set is
//                        missing, the layer is folded or crossed, the sides
//                        are not distinct, the normal has too few points, the
//                        bracket is missing, or every layer of the column
//                        faces inward so that none is a front): no one-sided
//                        state of a resolved surface exists for the cell
//   kFlagSolverFallback  at least one of the four faces of the cell is marked
//                        in a fallback array the caller passes
//   kFlagShockSwitch     at least one of the four faces of the cell is marked
//                        in a switch array passed to MarkShockSwitch: a face
//                        to which the shock-front switch of the solver gave
//                        the two-wave flux (MeridianOptions::shock_switch;
//                        DECISIONS.md item 35).  C2 does not list this flag;
//                        it is the sixth bit that item 35 adds.
//
// Units: radii in metres, angles in radians.  Failure behaviour:
// Code::invalid_input for arrays whose size does not fit the mesh, a tracked
// cut of another mesh (a number of columns, a candidate, the layer of a
// resolved front or the band of a material boundary that does not lie on
// this mesh), or thresholds outside 0 < tag_ambient < tag_ejecta < 1; nothing
// is clamped or dropped.  No state is held.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "amps_mhd/analysis/meridian_tracker.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Analysis {

// Region codes of Appendix C2.
inline constexpr std::uint8_t kRegionUnknown = 0;
inline constexpr std::uint8_t kRegionAmbient = 1;
inline constexpr std::uint8_t kRegionSheath = 2;
inline constexpr std::uint8_t kRegionEjecta = 3;
inline constexpr std::uint8_t kRegionTransition = 4;
inline constexpr std::uint8_t kRegionUnresolved = 5;
inline constexpr int kRegionCodes = 6;

// Flag bits (header).
inline constexpr std::uint32_t kFlagCutByFront = 1u << 0;
inline constexpr std::uint32_t kFlagCutByContact = 1u << 1;
inline constexpr std::uint32_t kFlagAxisLimit = 1u << 2;
inline constexpr std::uint32_t kFlagMissingSupport = 1u << 3;
inline constexpr std::uint32_t kFlagSolverFallback = 1u << 4;
inline constexpr std::uint32_t kFlagShockSwitch = 1u << 5;

struct RegionOptions {
  // Tag fractions that bound the transition between tagged and untagged gas.
  // The defaults are the bracket of the material boundary (DECISIONS.md item
  // 30, definition 9: the 0.9 and the 0.1 crossing).
  double tag_ejecta = 0.9;   // at or above: tagged ejecta
  double tag_ambient = 0.1;  // at or below: untagged
};

// The three records of one cut, per cell with index mesh.cell(i, j).
struct RegionMap {
  std::vector<std::uint8_t> region, valid;
  std::vector<std::uint32_t> flags;
  // Number of cells of each region code.
  std::array<std::uint64_t, kRegionCodes> cells_by_region{};
};

// Classifies every cell of `mesh` for the cut `cut` (from
// MeridianTracker::Detect on the same mesh).
//   tag               tag fraction per cell; empty when the run has no tag
//                     (every cell then counts as untagged)
//   radial_fallback   per radial face (mesh.radial_face), nonzero where the
//   conical_fallback  face solver took its flagged substitute; per conical
//                     face (mesh.conical_face) likewise.  Either may be empty
//                     and then marks no face; with both empty
//                     kFlagSolverFallback is never set.
Result<RegionMap> ClassifyRegions(const MeridianMesh& mesh, const TrackedCut& cut, const std::vector<double>& tag,
                                  const std::vector<std::uint8_t>& radial_fallback,
                                  const std::vector<std::uint8_t>& conical_fallback,
                                  const RegionOptions& options = RegionOptions());

// Sets kFlagShockSwitch in `map->flags` for every cell of `mesh` that has a
// marked face, and changes nothing else of the map.
//   radial_switched   per radial face (mesh.radial_face), nonzero where the
//   conical_switched  face was switched; per conical face (mesh.conical_face)
//                     likewise.  Either may be empty and then marks no face.
// Code::invalid_input when `map` is null, when its flags do not have one
// entry per cell, or when a non-empty array does not fit the mesh; the map
// is then unchanged.
Status MarkShockSwitch(const MeridianMesh& mesh, const std::vector<std::uint8_t>& radial_switched,
                       const std::vector<std::uint8_t>& conical_switched, RegionMap* map);

}  // namespace AMPS::MHD::Analysis
