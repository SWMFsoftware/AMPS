// analysis/region_map.cpp -- see amps_mhd/analysis/region_map.hpp.
#include "amps_mhd/analysis/region_map.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

namespace AMPS::MHD::Analysis {

namespace {

Error Invalid(const std::string& what) { return MakeError(Code::invalid_input, "ClassifyRegions", what); }

// True when `radius_m` lies in radial cell i of the mesh, [r_i, r_{i+1}).
bool InCell(const std::vector<double>& r_face_m, int i, double radius_m) {
  return radius_m >= r_face_m[static_cast<std::size_t>(i)] && radius_m < r_face_m[static_cast<std::size_t>(i) + 1];
}

// Resolved in its own cut: the speed, which needs several cuts, plays no part
// in the region map (header).
bool ResolvedInSpace(TrackStatus status) {
  return status == TrackStatus::resolved || status == TrackStatus::speed_unresolved;
}

}  // namespace

Result<RegionMap> ClassifyRegions(const MeridianMesh& mesh, const TrackedCut& cut, const std::vector<double>& tag,
                                  const std::vector<std::uint8_t>& radial_fallback,
                                  const std::vector<std::uint8_t>& conical_fallback, const RegionOptions& options) {
  const int nr = mesh.nr(), nt = mesh.ntheta();
  const std::size_t cells = mesh.cells();
  if (!(options.tag_ambient > 0.0 && options.tag_ambient < options.tag_ejecta && options.tag_ejecta < 1.0))
    return Invalid("needs 0 < tag_ambient < tag_ejecta < 1");
  if (!tag.empty() && tag.size() != cells) return Invalid("the tag array does not have one value per cell");
  if (cut.front.size() != static_cast<std::size_t>(nt) || cut.contact.size() != static_cast<std::size_t>(nt))
    return Invalid("the tracked cut does not have one front point and one contact point per column of this mesh");
  if (cut.margin_cells < 0) return Invalid("the tracked cut has a negative margin");
  const std::size_t radial_faces = static_cast<std::size_t>(nr + 1) * static_cast<std::size_t>(nt);
  const std::size_t conical_faces = static_cast<std::size_t>(nr) * static_cast<std::size_t>(nt + 1);
  if (!radial_fallback.empty() && radial_fallback.size() != radial_faces)
    return Invalid("the radial fallback array does not have one value per radial face");
  if (!conical_fallback.empty() && conical_fallback.size() != conical_faces)
    return Invalid("the conical fallback array does not have one value per conical face");

  // Layers of every column, widened by the margin: lowest and highest cell.
  struct Layer {
    int inner = 0, outer = 0;
  };
  std::vector<std::vector<Layer>> layers(static_cast<std::size_t>(nt));
  for (const CompressionCandidate& c : cut.candidates) {
    if (c.column < 0 || c.column >= nt || c.i_inner < 0 || c.i_outer >= nr || c.i_inner > c.i_outer)
      return Invalid("a compression candidate of the tracked cut lies outside this mesh");
    layers[static_cast<std::size_t>(c.column)].push_back(
        {std::max(0, c.i_inner - cut.margin_cells), std::min(nr - 1, c.i_outer + cut.margin_cells)});
  }

  const std::vector<double>& r_face = mesh.r_face_m();
  const std::vector<double>& theta_face = mesh.theta_face_rad();
  RegionMap map;
  map.region.assign(cells, kRegionUnknown);
  map.valid.assign(cells, 0);
  map.flags.assign(cells, 0);
  std::vector<char> in_transition(static_cast<std::size_t>(nr));
  for (int j = 0; j < nt; ++j) {
    const ShockPoint& front = cut.front[static_cast<std::size_t>(j)];
    const ContactPoint& contact = cut.contact[static_cast<std::size_t>(j)];
    const std::vector<Layer>& column_layers = layers[static_cast<std::size_t>(j)];
    const bool front_resolved = ResolvedInSpace(front.status);
    const bool contact_resolved = ResolvedInSpace(contact.status);
    if (front_resolved && (front.i_inner < 0 || front.i_outer >= nr || front.i_inner > front.i_outer))
      return Invalid("a resolved front point of the tracked cut has no layer on this mesh");

    // Rule 1, the geometric part: layers and the band of the material boundary.
    std::fill(in_transition.begin(), in_transition.end(), 0);
    int outermost = -1;  // highest cell of any widened layer of the column
    for (const Layer& layer : column_layers) {
      for (int i = layer.inner; i <= layer.outer; ++i) in_transition[static_cast<std::size_t>(i)] = 1;
      outermost = std::max(outermost, layer.outer);
    }
    // A band is given by both of its cells or by neither; one that does not
    // lie on this mesh belongs to another mesh and is refused, not dropped.
    const bool has_band = contact.i_band_inner >= 0 || contact.i_band_outer >= 0;
    if (has_band && (contact.i_band_inner < 0 || contact.i_band_outer < contact.i_band_inner || contact.i_band_outer >= nr))
      return Invalid("the band of a material boundary of the tracked cut lies outside this mesh");
    if (has_band)
      for (int i = contact.i_band_inner; i <= contact.i_band_outer; ++i) in_transition[static_cast<std::size_t>(i)] = 1;

    // A surface that was found in the column and has no one-sided support.
    const bool front_unsupported = !front_resolved && !column_layers.empty();
    const bool contact_unsupported = !contact_resolved && contact.status != TrackStatus::no_candidate;
    const bool on_axis_low = j == 0 && theta_face.front() == 0.0;
    const bool on_axis_high = j == nt - 1 && theta_face.back() == kPi;

    for (int i = 0; i < nr; ++i) {
      const std::size_t c = mesh.cell(i, j);
      const double fraction = tag.empty() ? 0.0 : tag[c];
      std::uint8_t code;
      if (in_transition[static_cast<std::size_t>(i)] || (fraction > options.tag_ambient && fraction < options.tag_ejecta)) {
        code = kRegionTransition;  // rule 1
      } else if (fraction >= options.tag_ejecta) {
        code = kRegionEjecta;  // rule 2
      } else if (front_resolved) {
        code = i < front.i_inner ? kRegionSheath : kRegionAmbient;  // rule 3 (cells of the layer were taken by rule 1)
      } else if (column_layers.empty()) {
        code = kRegionAmbient;  // rule 4
      } else {
        code = i > outermost ? kRegionAmbient : kRegionUnresolved;  // rule 5
      }
      map.region[c] = code;
      map.valid[c] = (code == kRegionAmbient || code == kRegionSheath || code == kRegionEjecta) ? 1 : 0;
      ++map.cells_by_region[code];

      std::uint32_t flags = 0;
      if (front_resolved && InCell(r_face, i, front.radius_m)) flags |= kFlagCutByFront;
      if (contact_resolved && InCell(r_face, i, contact.radius_m)) flags |= kFlagCutByContact;
      if (on_axis_low || on_axis_high) flags |= kFlagAxisLimit;
      if (code == kRegionTransition && (front_unsupported || contact_unsupported)) flags |= kFlagMissingSupport;
      // Each array marks its own faces; an empty one marks none.
      if (!radial_fallback.empty() && (radial_fallback[mesh.radial_face(i, j)] != 0 || radial_fallback[mesh.radial_face(i + 1, j)] != 0))
        flags |= kFlagSolverFallback;
      if (!conical_fallback.empty() &&
          (conical_fallback[mesh.conical_face(i, j)] != 0 || conical_fallback[mesh.conical_face(i, j + 1)] != 0))
        flags |= kFlagSolverFallback;
      map.flags[c] = flags;
    }
  }
  return map;
}

Status MarkShockSwitch(const MeridianMesh& mesh, const std::vector<std::uint8_t>& radial_switched,
                       const std::vector<std::uint8_t>& conical_switched, RegionMap* map) {
  const char* op = "Analysis::MarkShockSwitch";
  if (!map) return MakeError(Code::invalid_input, op, "no region map");
  if (map->flags.size() != mesh.cells()) return MakeError(Code::invalid_input, op, "the flags do not have one entry per cell of the mesh");
  if (!radial_switched.empty() && radial_switched.size() != mesh.radial_faces())
    return MakeError(Code::invalid_input, op, "the radial switch array does not have one entry per radial face");
  if (!conical_switched.empty() && conical_switched.size() != mesh.conical_faces())
    return MakeError(Code::invalid_input, op, "the conical switch array does not have one entry per conical face");
  for (int i = 0; i < mesh.nr(); ++i)
    for (int j = 0; j < mesh.ntheta(); ++j) {
      // The four faces of the cell: radial faces i and i + 1 of column j,
      // conical faces j and j + 1 of row i.  Each array marks its own faces.
      const bool radial = !radial_switched.empty() &&
                          (radial_switched[mesh.radial_face(i, j)] != 0 || radial_switched[mesh.radial_face(i + 1, j)] != 0);
      const bool conical = !conical_switched.empty() &&
                           (conical_switched[mesh.conical_face(i, j)] != 0 || conical_switched[mesh.conical_face(i, j + 1)] != 0);
      if (radial || conical) map->flags[mesh.cell(i, j)] |= kFlagShockSwitch;
    }
  return Status::Ok();
}

}  // namespace AMPS::MHD::Analysis
